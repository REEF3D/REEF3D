/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
#include"cfd_share.h"
#include"wave_lib.h"
#include<climits>
#include<string>

// The relaxation zones of the velocities (u_relax, v_relax, w_relax) on the device, with the kernel cfk_vrelax:
//
//   vel_relax_device        after the projection, for velocities the diffusion holds on the device
//                           (idiff2_FS_device::hold; momentum_rk::amr_project_after): the kernel works on the
//                           held arrays, so the velocities come to the host once, relaxed
//   vel_relax_start_device  at the start of the step (driver_loop_cfd), on the velocities of the host: the cells
//                           of the zones go to the device and come back relaxed. Only in a step after one in
//                           which vel_relax_device ran: there the velocities of the host are those of the device
//                           already, rounded as the device has them
//   relax_dev_wave          from wavegen_precalc_relax: true when the kernel evaluates the wave theory itself in
//                           this step, as harmonics (wave_harm: linear, Stokes 2nd and 5th order waves), so that
//                           the host does not fill uval, vval, wval. Only in a step after one in which
//                           vel_relax_device ran; should the host relax in this step after all, u_relax,
//                           v_relax, w_relax fill the arrays first (velpre_valid)
//
// What the host sends: once per step the level set, the relaxation factors of the columns (six slices) and eta
// of the wave in the columns; without the theory on the device the velocities of the wave theory in the cells of
// the generation zone (uval, vval, wval of the precalc, in the order of the loops of u_relax, v_relax, w_relax).
// The zone of every cell of the three loops is a byte, made again when the loops of the diffusion change
// (idiff2_FS_device::mask_gen).
//
// false: nothing is changed, the host relaxes (no device, the offsets do not fit).
// REEF3D_CFD_DEVICE_RELAX=0: the host.  REEF3D_CFD_DEVICE_WAVE=0: the wave theory and the relaxation at the
// start of the step on the host, the relaxation after the projection on the device.
struct iowave_relax_dev
{
    cfd_device *dev = nullptr;
    idiff2_FS_device *hd = nullptr;
    bool failed = false;
    long ncell = 0, nsl = 0;
    long oPHI = 0, oUV[3] = {0,0,0}, oRW[3] = {0,0,0}, oRN[3] = {0,0,0};
    long oVEL[3] = {0,0,0}, oKX[3] = {0,0,0}, oETA = 0, oWC = 0, oZC[2] = {0,0};
    long gen = -1;
    std::vector<int> list[3];           // the cells of the generation zone of a component, in the order of its loop
    std::vector<int> zone[3];           // the cells of the zones of a component
    std::vector<double> val;            // the velocities of the wave theory, by cell
    bool ran = false, ran_prev = false; // vel_relax_device ran in this step, in the step before
    int harm = -1;                      // the wave theory as harmonics: -1 not asked yet, 0 no, 1 yes
    bool wave_step = false;             // the kernel evaluates the wave theory in this step
    double phase = 0.0;
    int won = 0;
    long sent = -1;                     // the step the level set and the slices were sent in
};

static bool iowave_relax_env(const char *name)
{
    const char *e = getenv(name);
    return !(e!=nullptr && e[0]=='0');
}

// the device and its arrays
bool iowave::relax_dev_open(lexer *p)
{
    if(rdv==nullptr)
    rdv = new iowave_relax_dev;

    iowave_relax_dev &R = *rdv;

    if(R.failed)
    return false;

    if(R.dev!=nullptr)
    return true;

    R.ncell = long(p->imax)*p->jmax*p->kmax;
    R.nsl = long(p->imax)*p->jmax;

    long o = 0;
    R.oPHI = o; o += R.ncell;
    for(int c=0; c<3; ++c)
    {
    R.oUV[c] = o; o += R.ncell;
    R.oRW[c] = o; o += R.nsl;
    R.oRN[c] = o; o += R.nsl;
    R.oVEL[c] = o; o += R.ncell;
    R.oKX[c] = o; o += R.nsl;
    }
    R.oETA = o; o += R.nsl;
    R.oWC = o; o += 32;
    R.oZC[0] = o; o += p->kmax;
    R.oZC[1] = o; o += p->kmax;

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
    cout<<"N 60 "<<p->N60<<": the relaxation zones of the velocities on the device"<<endl;

    return true;
}

// one launch of cfk_vrelax for component c on the velocities at the offset au of the root
void iowave::relax_dev_launch(lexer *p, int c, long au, long)
{
    iowave_relax_dev &R = *rdv;
    const long b = R.dev->view_base();

    cfd_host_par H;
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.ulast=p->ulast; H.vlast=p->vlast; H.wlast=p->wlast;
    H.jdir=p->j_dir; H.mg=marge;
    H.pi=PI;

    H.ipol=c+1;
    H.aU=int(au);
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

    if(R.wave_step)
    {
    H.dapp = 1 | (R.won ? 2 : 0);
    H.ak = R.phase;
    H.aX0 = int(b+R.oWC);
    H.aXI = int(b+R.oKX[c]);
    H.aYO = int(b+R.oETA);
    H.aZP = int(b+R.oZC[c==2 ? 1 : 0]);
    }

    R.dev->root()->launch(CFK_vrelax,H);
}

// from wavegen_precalc_relax, every step: the kernel evaluates the wave theory in this step
bool iowave::relax_dev_wave(lexer *p, ghostcell *pgc)
{
    if(rdv==nullptr)
    return false;

    iowave_relax_dev &R = *rdv;

    R.ran_prev = R.ran;
    R.ran = false;
    R.wave_step = false;

    static const bool on = iowave_relax_env("REEF3D_CFD_DEVICE_WAVE");

    if(!on || !R.ran_prev || R.failed || R.dev==nullptr || bal==1)
    return false;

    wave_harm h;
    double wdepth = 0.0;

    if(R.harm<0)
    {
        R.harm = 0;

        if(p->B98==2 && p->B89==0 && p->B95==0.0 && p->B97==0 && p->B530==0 && p->G502==0 && !gen_lp && !beach_lp
           && !zones.has_sources() && !bg_on && wave_harmonics_c(h,wdepth) && h.nh>=1 && h.nh<=5)
        {
            R.harm = 1;

            const double tpi = 2.0*PI;
            std::vector<double> c(32,0.0), kx[3], zc[2];

            c[0] = h.k;
            c[1] = wdepth;
            c[2] = p->phimean;
            c[3] = h.cosg;
            c[4] = h.sing;
            c[5] = PI;
            c[6] = tpi;
            c[7] = h.nh;
            for(int m=0; m<5; ++m)
            {
            c[8+m]  = h.E[m];
            c[13+m] = h.A[m];
            c[18+m] = 1.0/(1.0 + exp(-2.0*double(m+1)*h.k*h.depth));
            }
            c[23] = h.depth;
            R.dev->put(R.oWC,c.data(),32);

            // k x of the three points of the columns of the generation zone (cfd_genzone_build: the cell
            // centre, the u point, the v point)
            for(int q=0; q<3; ++q)
            kx[q].assign(size_t(R.nsl),0.0);

            ILOOP
            JLOOP
            if(distgen(p)<1.0e20)
            {
                const double x[3] = {xgen(p), xgen1(p), xgen2(p)};

                // u at the u point, v at the v point, w at the cell centre
                const double xs[3] = {x[1], x[2], x[0]};

                for(int q=0; q<3; ++q)
                {
                double v = fmod(h.k*xs[q],tpi);
                if(v<0.0)
                v += tpi;
                kx[q][IJ] = v;
                }
            }

            for(int q=0; q<3; ++q)
            R.dev->put(R.oKX[q],kx[q].data(),R.nsl);

            // z of the points: pos1_z and pos2_z, pos3_z
            zc[0].assign(size_t(p->kmax),0.0);
            zc[1].assign(size_t(p->kmax),0.0);

            for(int kk=0; kk<p->knoz; ++kk)
            {
            zc[0][kk+marge] = p->ZP[kk+marge];
            zc[1][kk+marge] = p->ZN[kk+marge+1];
            }

            R.dev->put(R.oZC[0],zc[0].data(),p->kmax);
            R.dev->put(R.oZC[1],zc[1].data(),p->kmax);

            if(p->mpirank==0)
            cout<<"N 60 "<<p->N60<<": the wave theory of the generation zone on the device ("<<h.nh<<" harmonics)"<<endl;
        }
    }

    if(R.harm!=1)
    return false;

    wave_harmonics_c(h,wdepth);

    const double tpi = 2.0*PI;

    R.phase = fmod(h.phase0 - h.omega*p->wavetime,tpi);
    if(R.phase<0.0)
    R.phase += tpi;

    R.won = (p->simtime>=p->wts && p->simtime<=p->wte) ? 1 : 0;
    R.wave_step = true;

    return true;
}

// the level set, the relaxation factors and eta of the wave: once per step (the level set does not change
// between the relaxation at the start of the step and the one after the projection)
static void iowave_relax_send(iowave_relax_dev &R, lexer *p, fdm *a, slice &w1, slice &n1, slice &w2, slice &n2,
                              slice &w4, slice &n4, slice &eta)
{
    if(R.sent==long(p->count))
    return;

    R.dev->put(R.oPHI,a->phi.V,R.ncell);
    R.dev->put(R.oRW[0],w1.V,R.nsl); R.dev->put(R.oRN[0],n1.V,R.nsl);
    R.dev->put(R.oRW[1],w2.V,R.nsl); R.dev->put(R.oRN[1],n2.V,R.nsl);
    R.dev->put(R.oRW[2],w4.V,R.nsl); R.dev->put(R.oRN[2],n4.V,R.nsl);

    if(R.wave_step)
    R.dev->put(R.oETA,eta.V,R.nsl);

    R.sent = long(p->count);
}

bool iowave::vel_relax_start_device(lexer *p, fdm *a, ghostcell *pgc)
{
    static const bool on = iowave_relax_env("REEF3D_CFD_DEVICE_RELAX") && iowave_relax_env("REEF3D_CFD_DEVICE_WAVE");

    if(!on || rdv==nullptr)
    return false;

    iowave_relax_dev &R = *rdv;

    if(R.failed || R.dev==nullptr || !R.ran_prev || R.hd==nullptr || R.gen!=R.hd->mask_gen()
       || R.ncell!=long(p->imax)*p->jmax*p->kmax)
    return false;

    if(R.dev->view_base()+R.oZC[1]+p->kmax>=long(INT_MAX) || R.dev->view_bytes()+3*R.ncell>=long(INT_MAX))
    return false;

    starttime=pgc->timer();

    // REEF3D_CFD_DEVICE_TIME=1: line 'N 60 time relaxation zones'
    static double tr[3] = {0.0,0.0,0.0};
    static long nr = 0, nthere = 0;
    const bool tm = cfd_device_clock::on();
    double t0 = tm ? cfd_device_clock::now() : 0.0;
    auto lap = [&](int q){if(tm){const double t=cfd_device_clock::now(); tr[q]+=t-t0; t0=t;}};

    iowave_relax_send(R,p,a,relax1_wg,relax1_nb,relax2_wg,relax2_nb,relax4_wg,relax4_nb,eta);
    lap(0);

    // the level set of the step for the convection and the projection too (one step per time step: it stays as it is
    // until its transport)
    if(p->N40==5)
    cfd_share::give(cfd_share::PHI,a->phi.V,R.dev,R.oPHI,p->count);

    const long b = R.dev->view_base();
    const double *wv[3] = {uval, vval, wval};
    double *vel[3] = {a->u.V, a->v.V, a->w.V};

    // the velocities the last flush brought to the host are on the device still (idiff2_FS_device::mirror): relaxed
    // there, so that the next step can take them from there; else the cells of the zones are sent
    long at[3] = {b+R.oVEL[0], b+R.oVEL[1], b+R.oVEL[2]};
    const bool there = idiff2_FS_device::mirror(p,a->u.V,a->v.V,a->w.V,R.dev->root(),at,p->count-1);

    if(!there)
    {
    idiff2_FS_device::mirror_end();

    for(int c=0; c<3; ++c)
    at[c] = b+R.oVEL[c];
    }

    for(int c=0; c<3; ++c)
    {
        const long ng = long(R.list[c].size());

        if(!R.wave_step && ng>0)
        {
        for(long q=0; q<ng; ++q)
        R.val[R.list[c][q]] = wv[c][q];

        R.dev->put_list(R.oUV[c],R.list[c].data(),ng,R.val.data());
        }

        if(!there && !R.zone[c].empty())
        R.dev->put_list(R.oVEL[c],R.zone[c].data(),long(R.zone[c].size()),vel[c]);
    }

    lap(1);

    for(int c=0; c<3; ++c)
    if(!R.zone[c].empty())
    relax_dev_launch(p,c,at[c],0);

    // REEF3D_CFD_DEVICE_WAVE_CHECK=1: the host relaxes too (u_relax, v_relax, w_relax with the wave theory of
    // the precalc), the largest difference to the device is printed; the velocities of the device are kept
    static const bool check = [](){const char *e=getenv("REEF3D_CFD_DEVICE_WAVE_CHECK"); return e!=nullptr && e[0]=='1';}();

    if(check)
    {
        std::vector<double> dv[3];
        double dmax[3] = {0.0,0.0,0.0}, vmax[3] = {0.0,0.0,0.0};

        for(int c=0; c<3; ++c)
        {
        dv[c].assign(size_t(R.ncell),0.0);
        if(!R.zone[c].empty())
        R.dev->root()->get_list(at[c],R.zone[c].data(),long(R.zone[c].size()),dv[c].data());
        }

        u_relax(p,a,pgc,a->u);
        v_relax(p,a,pgc,a->v);
        w_relax(p,a,pgc,a->w);

        for(int c=0; c<3; ++c)
        for(int n : R.zone[c])
        {
        dmax[c] = MAX(dmax[c],fabs(vel[c][n]-dv[c][n]));
        vmax[c] = MAX(vmax[c],fabs(vel[c][n]));
        vel[c][n] = dv[c][n];
        }

        cout<<"N 60 wave check (rank "<<p->mpirank<<", step "<<p->count<<"): device - host u "<<dmax[0]<<" of "<<vmax[0]
            <<", v "<<dmax[1]<<" of "<<vmax[1]<<", w "<<dmax[2]<<" of "<<vmax[2]<<(R.wave_step ? " (theory on the device)" : "")<<endl;

        return true;
    }

    for(int c=0; c<3; ++c)
    if(!R.zone[c].empty())
    R.dev->root()->get_list(at[c],R.zone[c].data(),long(R.zone[c].size()),vel[c]);
    lap(2);

    if(tm)
    {
        ++nr;
        nthere += there ? 1 : 0;

        if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
        {
            const double n = double(nr);

            cout<<"N 60 time relaxation zones: per step level set and factors sent "<<tr[0]/n<<" + velocities sent "<<tr[1]/n
                <<" + kernels and read "<<tr[2]/n<<" s; velocities on the device already in "<<nthere<<" of "<<nr<<" steps"<<endl;

            tr[0] = tr[1] = tr[2] = 0.0;
            nr = nthere = 0;
        }
    }

    p->wavecalctime+=pgc->timer()-starttime;

    return true;
}

bool iowave::vel_relax_device(lexer *p, fdm *a, ghostcell *pgc, idiff2_FS_device *hd)
{
    static const bool on = iowave_relax_env("REEF3D_CFD_DEVICE_RELAX");

    if(!on || hd==nullptr || hd->held_root()==nullptr)
    return false;

    if(!relax_dev_open(p))
    return false;

    iowave_relax_dev &R = *rdv;

    if(R.dev->root()!=hd->held_root() || R.dev->view_base()+R.oZC[1]+p->kmax>=long(INT_MAX)
       || R.dev->view_bytes()+3*R.ncell>=long(INT_MAX) || R.ncell!=long(p->imax)*p->jmax*p->kmax)
    return false;

    if(!zc_built)
    zonecol_build(p);

    const bool beach = (p->B99==1 || p->B99==2 || beach_relax==1);

    // the zone of the cells of the three loops, and the cells of the generation zone in the order of the loops
    if(R.gen!=hd->mask_gen() || R.hd!=hd)
    {
        unsigned char *fb = R.dev->bytes();
        memset(fb,0,size_t(3*R.ncell));

        for(int c=0; c<3; ++c)
        {
        R.list[c].clear();
        R.zone[c].clear();
        }

        ZULOOP
        {
            int m = 0;
            if(p->B98==2 && u_switch==1 && distgen(p)<1.0e20) {m |= 1; R.list[0].push_back(IJK);}
            if(beach && distbeach(p)<1.0e19) m |= 2;
            fb[IJK] = (unsigned char)m;
            if(m!=0) R.zone[0].push_back(IJK);
        }

        ZVLOOP
        {
            int m = 0;
            if(p->B98==2 && v_switch==1 && distgen(p)<1.0e20) {m |= 1; R.list[1].push_back(IJK);}
            if(beach && distbeach(p)<1.0e20) m |= 2;
            fb[R.ncell + IJK] = (unsigned char)m;
            if(m!=0) R.zone[1].push_back(IJK);
        }

        ZWLOOP
        {
            int m = 0;
            if(p->B98==2 && w_switch==1 && distgen(p)<1.0e20) {m |= 1; R.list[2].push_back(IJK);}
            if(beach && distbeach(p)<1.0e20) m |= 2;
            fb[2*R.ncell + IJK] = (unsigned char)m;
            if(m!=0) R.zone[2].push_back(IJK);
        }

        R.gen = hd->mask_gen();
        R.hd = hd;
    }

    iowave_relax_send(R,p,a,relax1_wg,relax1_nb,relax2_wg,relax2_nb,relax4_wg,relax4_nb,eta);

    const double *wv[3] = {uval, vval, wval};

    if(!R.wave_step)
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
    relax_dev_launch(p,c,hd->held_at(c),0);

    R.ran = true;

    return true;
}
