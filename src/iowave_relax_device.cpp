/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs

This file is part of REEF3D.

REEF3D is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"iowave.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"cfd_device.h"
#include"cfd_device_kernels.h"
#include"idiff2_FS_device.h"
#include<climits>
#include<string>

// The relaxation of the velocities after the projection (u_relax, v_relax, w_relax) on the device, for
// velocities the diffusion holds there (idiff2_FS_device::hold; momentum_rk::amr_project_after): the
// kernel cfk_vrelax works on the held arrays, so the velocities come to the host once, relaxed.
//
// What the host sends at every call: the level set, the relaxation factors of the columns (six slices) and
// the velocities of the wave theory in the cells of the generation zone (uval, vval, wval of the precalc,
// in the order of the loops of u_relax, v_relax, w_relax). The zone of every cell of the three loops is a
// byte, made again when the loops of the diffusion change (idiff2_FS_device::mask_gen).
//
// false: nothing is changed, the host relaxes (no device, the offsets do not fit).
// REEF3D_CFD_DEVICE_RELAX=0: the host.
struct iowave_relax_dev
{
    cfd_device *dev = nullptr;
    bool failed = false;
    long ncell = 0, nsl = 0;
    long oPHI = 0, oUV[3] = {0,0,0}, oRW[3] = {0,0,0}, oRN[3] = {0,0,0};
    long gen = -1;
    std::vector<int> list[3];           // the cells of the generation zone of a component, in the order of its loop
    std::vector<double> val;            // the velocities of the wave theory, by cell
};

bool iowave::vel_relax_device(lexer *p, fdm *a, ghostcell *pgc, idiff2_FS_device *hd)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_RELAX"); return !(e!=nullptr && e[0]=='0');}();

    if(!on || hd==nullptr || hd->held_root()==nullptr)
    return false;

    if(rdv==nullptr)
    rdv = new iowave_relax_dev;

    iowave_relax_dev &R = *rdv;

    if(R.failed)
    return false;

    if(R.dev==nullptr)
    {
        R.ncell = long(p->imax)*p->jmax*p->kmax;
        R.nsl = long(p->imax)*p->jmax;

        long o = 0;
        R.oPHI = o; o += R.ncell;
        for(int c=0; c<3; ++c)
        {
        R.oUV[c] = o; o += R.ncell;
        R.oRW[c] = o; o += R.nsl;
        R.oRN[c] = o; o += R.nsl;
        }

        std::string err;
        R.dev = cfd_device::shared(p->N60,err);

        if(R.dev==nullptr || R.dev->root()==R.dev)
        {
        R.failed = true;
        return false;
        }

        R.dev->build(o,3*R.ncell);
        R.val.assign(size_t(R.ncell),0.0);

        if(p->mpirank==0)
        cout<<"N 60 "<<p->N60<<": the relaxation zones of the velocities after the projection on the device"<<endl;
    }

    if(R.dev->root()!=hd->held_root() || R.dev->view_base()+R.oRN[2]+R.nsl>=long(INT_MAX)
       || R.dev->view_bytes()+3*R.ncell>=long(INT_MAX))
    return false;

    if(!zc_built)
    zonecol_build(p);

    const bool beach = (p->B99==1 || p->B99==2 || beach_relax==1);

    // the zone of the cells of the three loops, and the cells of the generation zone in the order of the loops
    if(R.gen!=hd->mask_gen())
    {
        unsigned char *fb = R.dev->bytes();
        memset(fb,0,size_t(3*R.ncell));

        for(int c=0; c<3; ++c)
        R.list[c].clear();

        ZULOOP
        {
            int m = 0;
            if(p->B98==2 && u_switch==1 && distgen(p)<1.0e20) {m |= 1; R.list[0].push_back(IJK);}
            if(beach && distbeach(p)<1.0e19) m |= 2;
            fb[IJK] = (unsigned char)m;
        }

        ZVLOOP
        {
            int m = 0;
            if(p->B98==2 && v_switch==1 && distgen(p)<1.0e20) {m |= 1; R.list[1].push_back(IJK);}
            if(beach && distbeach(p)<1.0e20) m |= 2;
            fb[R.ncell + IJK] = (unsigned char)m;
        }

        ZWLOOP
        {
            int m = 0;
            if(p->B98==2 && w_switch==1 && distgen(p)<1.0e20) {m |= 1; R.list[2].push_back(IJK);}
            if(beach && distbeach(p)<1.0e20) m |= 2;
            fb[2*R.ncell + IJK] = (unsigned char)m;
        }

        R.gen = hd->mask_gen();
    }

    R.dev->put(R.oPHI,a->phi.V,R.ncell);
    R.dev->put(R.oRW[0],relax1_wg.V,R.nsl); R.dev->put(R.oRN[0],relax1_nb.V,R.nsl);
    R.dev->put(R.oRW[1],relax2_wg.V,R.nsl); R.dev->put(R.oRN[1],relax2_nb.V,R.nsl);
    R.dev->put(R.oRW[2],relax4_wg.V,R.nsl); R.dev->put(R.oRN[2],relax4_nb.V,R.nsl);

    const long b = R.dev->view_base();
    const double *wv[3] = {uval, vval, wval};

    for(int c=0; c<3; ++c)
    {
        const long ng = long(R.list[c].size());

        for(long q=0; q<ng; ++q)
        R.val[R.list[c][q]] = wv[c][q];

        if(ng>0)
        R.dev->put_list(R.oUV[c],R.list[c].data(),ng,R.val.data());
    }

    // the three kernels in one queue (a put waits for what is queued)
    for(int c=0; c<3; ++c)
    {
        cfd_host_par H;
        H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
        H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
        H.si=p->jmax*p->kmax; H.sj=p->kmax;
        H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
        H.ulast=p->ulast; H.vlast=p->vlast; H.wlast=p->wlast;
        H.jdir=p->j_dir; H.mg=marge;
        H.pi=PI;

        H.ipol=c+1;
        H.aU=int(hd->held_at(c));
        H.aPHI=int(b+R.oPHI);
        H.aF=int(b+R.oUV[c]);
        H.aPG=int(b+R.oRW[c]);
        H.aPGR=int(b+R.oRN[c]);
        H.bM=int(R.dev->view_bytes()+long(c)*R.ncell);

        H.q0=psi;
        H.q1=epsi;
        H.q2=ramp(p);
        H.q3=p->W50;
        H.q4=p->Ui;
        H.pgr=(c==0) ? 1 : 0;
        H.first=(c==0 && p->B97==1) ? 1 : 0;

        R.dev->root()->launch(CFK_vrelax,H);
    }

    return true;
}
