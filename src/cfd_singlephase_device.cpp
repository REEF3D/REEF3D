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

#include"cfd_singlephase_device.h"
#include"cfd_device_kernels.h"
#include"idiff2_FS_device.h"
#include"pjm_corr_device.h"
#include"pic_gfm.h"
#include"cell_index.h"
#include"lexer.h"
#include"fdm.h"
#include<climits>
#include<cstdlib>
#include<cstring>
#include<iostream>
#include<string>
#include<algorithm>

using namespace std;

// the arrays, once
bool cfd_singlephase_device::open(lexer *p)
{
    if(failed)
    return false;

    if(dev!=nullptr)
    return true;

    ncell = long(p->imax)*p->jmax*p->kmax;
    const long ncol = long(p->knox)*p->knoy;
    const long len[3] = {p->knox+2L*p->margin, p->knoy+2L*p->margin, p->knoz+2L*p->margin};

    long o = 0;
    oQ = o;  o += ncell;
    oLO = o; o += ncol;
    oHI = o; o += ncol;
    oS = o;  o += ncol;
    oR = o;  o += p->knox;
    oST = o; o += STATE;
    for(int d=0; d<3; ++d)
    {
    oN[d] = o; o += len[d];
    oP[d] = o; o += len[d];
    }

    std::string err;
    dev = cfd_device::shared(p->N60,err);

    if(dev==nullptr || dev->root()==dev)
    {
    delete dev;
    dev = nullptr;
    failed = true;
    return false;
    }

    dev->build(o,5*ncell);

    const double *DN[3] = {p->DXN, p->DYN, p->DZN};
    const double *DP[3] = {p->DXP, p->DYP, p->DZP};

    for(int d=0; d<3; ++d)
    {
    dev->put(oN[d],DN[d],len[d]);
    dev->put(oP[d],DP[d],len[d]);
    }

    if(p->mpirank==0)
    cout<<"N 60 "<<p->N60<<": the velocity into the air of the single phase on the device"<<endl;

    return true;
}

// the fluid cells, and the cells inside solids, which no loop has: made again when the loops change
bool cfd_singlephase_device::cells(lexer *p, idiff2_FS_device *hd)
{
    if(gen==hd->mask_gen())
    return fluid_ok;

    gen = hd->mask_gen();
    fluid_ok = true;

    unsigned char *b = dev->bytes();
    unsigned char *fl = b + 3*ncell;
    memset(b,0,size_t(5*ncell));

    const int m = p->margin;
    const int jm = p->j_dir==1 ? m : 0;

    for(int i=-m; i<p->knox+m; ++i)
    for(int j=-jm; j<p->knoy+jm; ++j)
    for(int k=-m; k<p->knoz+m; ++k)
    if(pic_gfm_fluid(p,i,j,k))
    {
        // a fluid cell outside of the grid: a periodic side
        if(i<0 || i>=p->knox || j<0 || j>=p->knoy || k<0 || k>=p->knoz)
        fluid_ok = false;

        fl[cell_index(p,i,j,k)] = 1;
    }

    for(int c=0; c<3; ++c)
    {
        outside[c].clear();

        for(int i=0; i<p->knox; ++i)
        for(int j=0; j<p->knoy; ++j)
        for(int k=0; k<p->knoz; ++k)
        if(!hd->back_has(c,cell_index(p,i,j,k)))
        outside[c].push_back(cell_index(p,i,j,k));
    }

    return fluid_ok;
}

// the largest of the numbers of the columns into the state
void cfd_singlephase_device::reduce(cfd_host_par &H, int stage)
{
    dev->root()->launch(CFK_srow,H);
    H.first = stage;
    dev->root()->launch(CFK_sstate,H);
}

bool cfd_singlephase_device::air_velocity(lexer *p, fdm *a, idiff2_FS_device *hd, double wl)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_AIR"); return !(e!=nullptr && e[0]=='0');}();

    if(!on || failed || hd==nullptr || !hd->device_ghosts() || p->M10!=1 || p->amr_patch!=0
       || p->periodic1!=0 || p->periodic2!=0 || p->periodic3!=0 || p->F67>2)
    return false;

    if(!open(p) || dev->root()!=hd->held_root())
    return false;

    const long ph = pjm_corr_device::phi_at(p,dev->root());
    const long at = dev->view_base();
    const long by = dev->view_bytes();

    if(ph<0 || at+oP[2]+p->knoz+2*p->margin>=long(INT_MAX) || by+5*ncell>=long(INT_MAX) || !cells(p,hd))
    return false;

    const bool tm = cfd_device_clock::on();
    const double t0 = tm ? cfd_device_clock::now() : 0.0;

    for(int c=0; c<3; ++c)
    hd->held_cells(c,outside[c],true);

    cfd_device *r = dev->root();
    const bool y = p->j_dir==1;

    cfd_host_par H;
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.jdir=p->j_dir; H.mg=p->margin;
    H.pi=PI;
    H.aU=int(hd->held_at(0)); H.aV=int(hd->held_at(1)); H.aW=int(hd->held_at(2));
    H.aPHI=int(ph);
    H.bM=int(by);
    H.aYO=int(at+oQ); H.aX0=int(at+oLO); H.aXI=int(at+oHI); H.aOUT=int(at+oS); H.aED=int(at+oR); H.aF=int(at+oST);
    H.aN0=int(at+oN[0]); H.aN1=int(at+oN[1]); H.aN2=int(at+oN[2]);
    H.aP0=int(at+oP[0]); H.aP1=int(at+oP[1]); H.aP2=int(at+oP[2]);
    H.n56=p->F67;
    H.q2=double(ITMAX);
    H.q3=1.6;

    // the ghost cells of the projected velocities: a face at a boundary next to the water is a known one
    for(int c=0; c<3; ++c)
    hd->held_ghost_end(p,c);

    // the marks, the three layers
    H.i0=-1; H.j0=y ? -1 : 0; H.k0=-1;
    H.ni=p->knox+1; H.nj=p->knoy+(y ? 1 : 0); H.nk=p->knoz+1;
    H.q0=wl;
    r->launch(CFK_smark,H);

    for(int L=0; L<3; ++L)
    {
    H.first=L;
    r->launch(CFK_slayer,H);
    }

    for(int c=0; c<3; ++c)
    hd->held_ghost_end(p,c);

    // F 67: the band
    double S[8] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0};
    std::string err;
    double t1 = 0.0;

    if(p->F67>0)
    {
        // the colour of a cell by its global index, as on the host
        H.i0 = ((p->origin_i+p->origin_j+p->origin_k)%2 + 2)%2;
        H.q0 = dev->precision()==2 ? 1.0e-7 : 1.0e-6;
        H.q1 = 1.0e-12;

        H.first=0;
        r->launch(CFK_sstate,H);
        r->launch(CFK_scol,H);

        int nc = planc, ni = plani;

        for(;;)
        {
            for(int m=0; m<nc; ++m)
            {
            r->launch(CFK_scon,H);
            reduce(H,1);
            }

            r->launch(CFK_sumax,H);
            reduce(H,2);

            for(int m=0; m<ni; ++m)
            {
            H.first=0; r->launch(CFK_ssor,H);
            H.first=1; r->launch(CFK_ssor,H);
            reduce(H,3);
            }

            H.first=0; r->launch(CFK_sgrad,H);
            reduce(H,4);
            H.first=1; r->launch(CFK_sgrad,H);

            if(tm && t1==0.0)
            t1 = cfd_device_clock::now();

            if(!dev->sync(err))
            break;

            dev->get(oST,S,8);

            // solved, or not to be solved (a part of the band without a way to the air beyond), or no numbers
            if(S[5]>0.0 || S[3]>=double(ITMAX) || !(S[4]<1.0e30))
            break;

            nc = S[0]>0.0 ? 0 : 2*nc;
            ni = 40;
        }

        planc = std::max(2,int(S[7])+1);
        plani = std::min(int(ITMAX),int(S[3])+4);

        for(int c=0; c<3; ++c)
        hd->held_ghost_end(p,c);
    }

    for(int c=0; c<3; ++c)
    hd->held_cells(c,outside[c],false);

    if(tm)
    {
        const double t2 = cfd_device_clock::now();
        if(t1==0.0)
        t1 = t2;
        tlaunch += t1-t0;
        twait += t2-t1;
        nits += long(S[3]);
        ++nt;

        if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
        {
            cout<<"N 60 time velocity into the air: per step "<<(tlaunch+twait)/double(nt)<<" = launch "<<tlaunch/double(nt)
                <<" + wait "<<twait/double(nt)<<" s, iterations "<<double(nits)/double(nt)<<", passes "<<S[7]<<", residual "<<S[4]
                <<" of the velocity "<<S[1]<<", largest correction taken "<<(S[6]>0.0 ? "yes" : "no")<<endl;
            tlaunch = twait = 0.0;
            nt = nits = 0;
        }
    }

    return true;
}
