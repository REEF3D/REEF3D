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

#include"idiff2_FS_device.h"
#include"pic_gfm.h"
#include"host_threads.h"
#include"cfd_share.h"
#include"godunov_device.h"
#include"idiff2_FS.h"
#include"diff_forced.h"
#include"cfd_device_kernels.h"
#include"cfd_ghost_device.h"
#include"diff_walllaw.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"solver.h"
#include<climits>
#include<cstdlib>
#include<cstring>
#include<cmath>
#include<iomanip>
#include<iostream>

idiff2_FS_device::idiff2_FS_device(lexer *p)
{
    cpu = new idiff2_FS(p);

    if(const char *e=getenv("REEF3D_CFD_DEVICE_APPLY"))
    applyon = (atoi(e)!=0);
    if(const char *e=getenv("REEF3D_CFD_DEVICE_VELSHARE"))
    velshare = (atoi(e)!=0);
    if(const char *e=getenv("REEF3D_CFD_DEVICE_PGRAD"))
    pgon = (atoi(e)!=0);
}

idiff2_FS_device::~idiff2_FS_device()
{
    delete dev;
    delete cpu;
}

bool idiff2_FS_device::use(lexer *p)
{
    if(p->N60<=0 || p->D20!=2 || p->j_dir==0 || p->F80==4)
    return false;

    // REEF3D_CFD_DEVICE_DIFFUSION=0: the diffusion of the host (the cases that compare the other kernels bit for bit)
    if(const char *e=getenv("REEF3D_CFD_DEVICE_DIFFUSION"))
    if(e[0]=='0')
    return false;

    const char *why = nullptr;

    if(p->D22!=1 && p->D22!=2)
    why = "the wall treatment D 22 other than 1 and 2 is not on the device";
    else if(p->D22==2 && p->B10!=0 && diff_forced::active(p))
    why = "the wall law (B 10) with D 22 2 and solids or a bed that do not move is not on the device";
    else if(p->D24>0)
    why = "the dynamic form D 24 is not on the device";
    else if(p->G1>0)
    why = "the mesh refinement (G 1) is not on the device";

    if(why!=nullptr)
    {
        static bool said = false;
        if(!said && p->mpirank==0)
        cout<<"N 60: "<<why<<" - the diffusion of the momentum runs on the CPU"<<endl;
        said = true;
        return false;
    }

    return true;
}

// the scalars and the explicit evaluation: idiff2_FS
void idiff2_FS_device::diff_scalar(lexer *p, fdm *a, ghostcell *pgc, solver *psolv, field &f1, field &f2, field &f3, double d1, double d2)
{
    cpu->diff_scalar(p,a,pgc,psolv,f1,f2,f3,d1,d2);
}

void idiff2_FS_device::diff_scalar(lexer *p, fdm *a, ghostcell *pgc, solver *psolv, field &f1, field &f2, field &f3, field &f4, double d1, double d2)
{
    cpu->diff_scalar(p,a,pgc,psolv,f1,f2,f3,f4,d1,d2);
}

void idiff2_FS_device::idiff_scalar(lexer *p, fdm *a, ghostcell *pgc, solver *psolv, field &f1, field &f2, double d1, double d2)
{
    cpu->idiff_scalar(p,a,pgc,psolv,f1,f2,d1,d2);
}

void idiff2_FS_device::apply_u(lexer *p, fdm *a, ghostcell *pgc, field &D, field &u, field &v, field &w)
{
    if(!apply(p,a,pgc,0,D,u,v,w))
    cpu->apply_u(p,a,pgc,D,u,v,w);
}

void idiff2_FS_device::apply_v(lexer *p, fdm *a, ghostcell *pgc, field &D, field &u, field &v, field &w)
{
    if(!apply(p,a,pgc,1,D,u,v,w))
    cpu->apply_v(p,a,pgc,D,u,v,w);
}

void idiff2_FS_device::apply_w(lexer *p, fdm *a, ghostcell *pgc, field &D, field &u, field &v, field &w)
{
    if(!apply(p,a,pgc,2,D,u,v,w))
    cpu->apply_w(p,a,pgc,D,u,v,w);
}

// the operator at the velocities u, v, w for component c (idiff2_FS::apply_u, _v, _w; the explicit
// part of D 23 2 at the end of a step): the kernel of the sweeps with dapp 1, the component read where
// it lies among the velocities of the cross terms. The velocities and the viscosities go out with the
// first component (they are those after the projection and the update of the density and viscosity),
// the result comes back per component. The ghost cells are those the host has set, as for idiff2_FS.
bool idiff2_FS_device::apply_hold(lexer *p, fdm *a, ghostcell *pgc, int c, field &D, double weight, field &u, field &v, field &w)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_DHOLD"); return !(e!=nullptr && e[0]=='0');}();

    if(!on || p->mpi_size!=1 || dev==nullptr || dev->root()==dev || !cfd_device::nowait())
    return false;

    // the cells that left the loop
    if(dgen[c]!=cgen[c])
    {
    const std::vector<double> z(size_t(ncell),0.0);
    dev->put(oDD[c],z.data(),ncell);
    dgen[c] = cgen[c];
    }

    dkeep = true;
    const bool ok = apply(p,a,pgc,c,D,u,v,w);
    dkeep = false;

    if(!ok)
    return false;

    dheld[c] = &D;
    dweight[c] = weight;
    dholder = this;
    return true;
}

// the viscosities where another scheme has them on the device of the rank, or sent and given to the others
void idiff2_FS_device::viscosities(lexer *p, fdm *a)
{
    if(!cfd_share::take(cfd_share::VISC,a->visc.V,dev,ncell,p->count,lVI))
    {
    dev->put(oVI,a->visc.V,ncell);
    cfd_share::give(cfd_share::VISC,a->visc.V,dev,oVI);
    lVI = oVI;
    }

    if(!cfd_share::take(cfd_share::EDDY,a->eddyv.V,dev,ncell,p->count,lED))
    {
    dev->put(oED,a->eddyv.V,ncell);
    cfd_share::give(cfd_share::EDDY,a->eddyv.V,dev,oED);
    lED = oED;
    }
}

// the explicit part that is on the device to its fields: its cells there are 0
void idiff2_FS_device::explicit_flush()
{
    idiff2_FS_device *d = dholder;

    if(d==nullptr)
    return;

    for(int c=0; c<3; ++c)
    if(d->dheld[c]!=nullptr)
    {
        double *V = d->dheld[c]->V;
        d->dev->get_where(d->oDD[c],d->in[c].data(),d->ncell,V);

        for(long n=0; n<d->ncell; ++n)
        if(d->in[c][size_t(n)])
        V[n] = d->dweight[c]*V[n];

        d->dheld[c] = nullptr;
    }

    dholder = nullptr;
}

bool idiff2_FS_device::apply(lexer *p, fdm *a, ghostcell *pgc, int c, field &D, field &u, field &v, field &w)
{
    if(failed || !applyon)
    return false;

    if(dev==nullptr)
    {
        build(p,a,pgc);

        if(failed)
        return false;
    }

    const bool tm = cfd_device_clock::on();
    double t0 = tm ? cfd_device_clock::now() : 0.0;
    auto lap = [&](double &acc){if(tm){const double t=cfd_device_clock::now(); acc+=t-t0; t0=t;}};

    refresh(p,a,c);

    // the velocities where the last solve left them, if the kernel writes elsewhere
    long at[3] = {0,0,0};
    const bool there = dkeep && mirror(p,u.V,v.V,w.V,dev->root(),at) && dev->view_base()+oRS<long(INT_MAX);

    if(c==0 || !appsent || sU!=u.V || sV!=v.V || sW!=w.V)
    {
    if(!there)
    {
    dev->put(oU,u.V,ncell);
    dev->put(oV,v.V,ncell);
    dev->put(oW,w.V,ncell);
    }
    viscosities(p,a);
    sU = u.V; sV = v.V; sW = w.V;
    appsent = true;
    velown = -1;
    }

    // the sweeps of the next solve send their own velocities
    sentcount = -1;

    cfd_host_par H;
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.jdir=p->j_dir; H.mg=marge; H.ipol=c+1;
    H.aU=int(oU); H.aV=int(oV); H.aW=int(oW); H.aVI=int(lVI); H.aED=int(lED);
    H.aX0=int(oX0); H.aOUT=int(oOUT); H.bM=int(long(c)*ncell);
    H.aN0=int(oDN[0]); H.aN1=int(oDN[1]); H.aN2=int(oDN[2]);
    H.aP0=int(oDP[0]); H.aP1=int(oDP[1]); H.aP2=int(oDP[2]);
    H.aXI=int(c==0 ? oU : (c==1 ? oV : oW)); H.aYO=int(dkeep ? oDD[c] : oXA[c]);
    H.dapp=1;
    H.first=wphi ? 1 : 0; H.aPHI=int(oWP[c]);
    H.rdt=0.0;

    if(there)
    {
    // on the device of the rank, all arrays from its start
    const int b = int(dev->view_base());

    for(int *e : {&H.aVI, &H.aED, &H.aX0, &H.aOUT, &H.aN0, &H.aN1, &H.aN2, &H.aP0, &H.aP1, &H.aP2, &H.aYO, &H.aPHI})
    *e += b;

    H.aU=int(at[0]); H.aV=int(at[1]); H.aW=int(at[2]);
    H.aXI=int(at[c]);
    H.bM+=int(dev->view_bytes());
    }

    lap(aput);

    (there ? dev->root() : dev)->launch(CFK_djac,H);

    std::string err;
    bool ok = dkeep ? true : dev->sync(err);
    lap(arun);

    // all ranks take the result of the device or none does
    ok = pgc->globalsum(ok ? 0.0 : 1.0)<0.5;
    lap(await);

    if(!ok)
    {
        if(p->mpirank==0)
        cout<<"N 60: "<<(err.empty() ? std::string("the device of another rank failed") : err)<<" - the diffusion of the momentum runs on the CPU"<<endl;

        failed = true;
        return false;
    }

    if(!dkeep)
    dev->get_where(oXA[c],in[c].data(),ncell,D.V);

    lap(aget);

    if(tm && c==2)
    {
        ++asteps;

        if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
        {
            cout<<"N 60 time explicit diffusion: per step "<<(aput+arun+aget+await)/double(asteps)<<" = send "<<aput/double(asteps)
                <<" + kernels "<<arun/double(asteps)<<" + read "<<aget/double(asteps)<<" + sums over the ranks "<<await/double(asteps)<<" s"<<endl;
            aput = arun = aget = await = 0.0;
            asteps = 0;
        }
    }

    return true;
}

void idiff2_FS_device::diff_u(lexer *p, fdm *a, ghostcell *pgc, solver *psolv, field &diff, field &u_in, field &u, field &v, field &w, double alpha)
{
    if(diff.V!=u_in.V || !solve(p,a,pgc,0,diff,u,v,w,alpha))
    cpu->diff_u(p,a,pgc,psolv,diff,u_in,u,v,w,alpha);
}

void idiff2_FS_device::diff_v(lexer *p, fdm *a, ghostcell *pgc, solver *psolv, field &diff, field &v_in, field &u, field &v, field &w, double alpha)
{
    if(diff.V!=v_in.V || !solve(p,a,pgc,1,diff,u,v,w,alpha))
    cpu->diff_v(p,a,pgc,psolv,diff,v_in,u,v,w,alpha);
}

void idiff2_FS_device::diff_w(lexer *p, fdm *a, ghostcell *pgc, solver *psolv, field &diff, field &w_in, field &u, field &v, field &w, double alpha)
{
    if(diff.V!=w_in.V || !solve(p,a,pgc,2,diff,u,v,w,alpha))
    cpu->diff_w(p,a,pgc,psolv,diff,w_in,u,v,w,alpha);
}

// the device of the rank, its arrays and the spacings. All ranks take the device or none does: the
// solver is one for the whole grid.
void idiff2_FS_device::build(lexer *p, fdm *a, ghostcell *pgc)
{
    ncell = long(p->imax)*p->jmax*p->kmax;

    const int kno[3] = {p->knox, p->knoy, p->knoz};
    long len[3];
    for(int d=0; d<3; ++d)
    len[d] = kno[d] + 2*marge;

    long o = 0;
    oX0 = o; o += ncell;
    for(int d=0; d<3; ++d)
    {
    oXA[d] = o; o += ncell;
    oXB[d] = o; o += ncell;
    }
    oU = o;  o += ncell;
    oV = o;  o += ncell;
    oW = o;  o += ncell;
    oVI = o; o += ncell;
    oED = o; o += ncell;
    oOUT = o; o += ncell;
    oFH = o; o += ncell;
    for(int d=0; d<3; ++d)
    {
    oDD[d] = o; o += ncell;
    }
    oPR = o; o += ncell;
    for(int d=0; d<3; ++d)
    {
    oRF[d] = o; o += ncell;
    }
    for(int d=0; d<3; ++d)
    {
    oDN[d] = o; o += len[d];
    oDP[d] = o; o += len[d];
    }
    // the level set of the face densities of the pressure gradient (pgrad_send with a level set) and
    // the sums of the spacings of interface_width.h
    oPH = o; o += ncell;
    for(int d=0; d<3; ++d)
    {
    oSP[d] = o; o += len[d];
    }

    wphi = diff_forced::active(p);
    for(int d=0; d<3 && wphi; ++d)
    {
    oWP[d] = o; o += ncell;
    }

    // the ghost cells and the wall law by kernels, on one rank: the lists of the faces behind the masks
    long nb = 3*ncell;
    {
        const int cnt[3] = {p->gcb1_count, p->gcb2_count, p->gcb3_count};

        for(int d=0; d<3; ++d)
        {
            capg[d] = (p->mpi_size==1) ? cnt[d]+64 : 0;
            capw[d] = (p->mpi_size==1) ? 2*long(cnt[d])+1024 : 0;

            for(int m=0; m<2 && capg[d]>0; ++m)
            {
            gm[m][d].b = nb; nb += 6*capg[d];
            gm[m][d].t = o;  o += cfd_ghost_map::TYPE*cfd_ghost_map::TMAX;
            }

            if(capw[d]>0)
            {
            wm[d].b = nb; nb += 6*capw[d];
            wm[d].t = o;  o += cfd_wall_list::TYPE*cfd_wall_list::TMAX;
            }
        }

        // the direct forcing of a body that moves: the cells in and next to it, with room for a hull that goes under
        if(p->mpi_size==1 && p->X10>0 && p->solidread==0 && p->toporead==0)
        {
            long nf = 0;

            LOOP
            if(a->fb(i,j,k)<2.0*MAX3(p->DXN[IP],p->DYN[JP],p->DZN[KP]))
            ++nf;

            const long cnt[3] = {p->gcdf1_count, p->gcdf2_count, p->gcdf3_count};

            for(int d=0; d<3; ++d)
            {
            capb[d] = 4*cnt[d] + 4096;

                for(int m=0; m<2; ++m)
                {
                wb[d][m].b = nb; nb += 6*capb[d];
                wb[d][m].t = o;  o += cfd_wall_list::TYPE*cfd_wall_list::TMAX;
                }
            }

            for(int d=0; d<3; ++d)
            {
            capf[d] = nf + nf/2 + 4096;
            fm[d].b = nb; nb += 4*capf[d];
            fm[d].t = o;  o += 3*capf[d];
            }
        }

        // the direct forcing of solids and the bed: the cells within their band (Hsolidface: X 41)
        if(p->mpi_size==1 && (p->solidread>0 || p->toporead>0))
        {
            long nf = 0;

            LOOP
            {
            const double band = -(p->X41+2.0)*MAX3(p->DXN[IP],p->DYN[JP],p->DZN[KP]);

            if((p->solidread>0 && a->solid(i,j,k)<-band) || (p->toporead>0 && a->topo(i,j,k)<-band))
            ++nf;
            }

            for(int d=0; d<3; ++d)
            {
            capf[d] = nf + 64;
            fm[d].b = nb; nb += 4*capf[d];
            fm[d].t = o;  o += 2*capf[d];
            }
        }

        nbyte = nb;

        if(p->mpi_size==1)
        {
        oRS = o;
        o += long(PLAN)*p->knox*p->knoy;
        }
    }

    std::string err;

    // a porous medium (the factor CPOR of the system) is not in the kernel
    double por = 0.0;
    LOOP
    if(a->porosity(i,j,k)<1.0)
    por += 1.0;

    if(o>=long(INT_MAX))
    err = "the grid of the rank is too large for the offsets of the kernels";
    else if(por>0.0)
    err = "a porous medium is not on the device";
    else
    dev = cfd_device::shared(p->N60,err);

    const double bad = pgc->globalsum(dev==nullptr ? 1.0 : 0.0);

    if(bad>0.5)
    {
        if(p->mpirank==0)
        cout<<"N 60: "<<(err.empty() ? std::string("another rank has no device") : err)<<" - the diffusion of the momentum runs on the CPU"<<endl;

        delete dev;
        dev = nullptr;
        failed = true;
        return;
    }

    dev->build(o,nb);

    double *DN[3] = {p->DXN, p->DYN, p->DZN};
    double *DP[3] = {p->DXP, p->DYP, p->DZP};

    for(int d=0; d<3; ++d)
    {
    dev->put(oDN[d],DN[d],len[d]);
    dev->put(oDP[d],DP[d],len[d]);
    }

    // DXP[IP] + DXP[IM1], entry idx + marge
    {
        const int kno[3] = {p->knox, p->knoy, p->knoz};

        for(int d=0; d<3; ++d)
        {
            std::vector<double> sp(len[d],0.0);

            for(int idx=-marge+1; idx<kno[d]+marge; ++idx)
            sp[idx+marge] = DP[d][idx+marge] + DP[d][idx-1+marge];

            dev->put(oSP[d],sp.data(),len[d]);
        }
    }

    if(p->mpirank==0)
    cout<<"N 60 "<<p->N60<<": the implicit diffusion of the momentum on the device: "<<dev->name()
        <<" - Jacobi sweeps of the system of idiff2_FS to the tolerance N 43"<<endl;
}

// the byte of the kernel for the cells of component c: 128 a cell of the loop, 64 a cell inside a body
// (DF < 0), 1 .. 32 the faces to x-, x+, y-, y+, z-, z+ that a wall or a body cuts (D 22 1, as
// idiff2_FS::assemble_u, _v, _w; D 22 2: that the surface of a solid or the bed cuts, as diff_forced); the lists of the cells that go back and forth
void idiff2_FS_device::masks(lexer *p, fdm *a, int c)
{
    int *fl = (c==0) ? p->flag1 : ((c==1) ? p->flag2 : p->flag3);
    int *DF = (c==0) ? p->DF1 : ((c==1) ? p->DF2 : p->DF3);

    std::vector<unsigned char> &m = mask[c];
    m.assign(size_t(ncell),0);

    // D 22 2: the walls of the domain through their ghost cells, which are set between the sweeps; the solids and the
    // bed: the 0 at the surface (diff_forced), the part of the distance from the level set in the kernel
    diff_forced fc;
    std::vector<double> ph;

    if(wphi)
    {
    ph.assign(size_t(ncell),1.0e20);
    fc.nodes(p,a,c,ph.data());
    }

    auto cell2 = [&]()
    {
        unsigned char b = 128;

        if(wphi)
        {
            if(fc.closed(p,a,c,i,j,k))
            b += 64;

            else
            {
            // a node of the velocity, or the image of one: not the ghost cells of the walls (flag<0)
            if(ph[Im1JK]<0.0 && fl[Im1JK]>0)
            b += 1;
            if(ph[Ip1JK]<0.0 && fl[Ip1JK]>0)
            b += 2;
            if(p->j_dir==1 && ph[IJm1K]<0.0 && fl[IJm1K]>0)
            b += 4;
            if(p->j_dir==1 && ph[IJp1K]<0.0 && fl[IJp1K]>0)
            b += 8;
            if(ph[IJKm1]<0.0 && fl[IJKm1]>0)
            b += 16;
            if(ph[IJKp1]<0.0 && fl[IJKp1]>0)
            b += 32;
            }
        }

        m[IJK] = b;
    };

    auto cell = [&]()
    {
        if(p->D22==2)
        {
        cell2();
        return;
        }

        unsigned char b = 128;

        if(DF[IJK]<0)
        b += 64;
        else
        {
        if((fl[Im1JK]<0 && (i+p->origin_i>0 || p->periodic1==0)) || DF[Im1JK]<0)
        b += 1;
        if((fl[Ip1JK]<0 && (i+p->origin_i<p->gknox-1 || p->periodic1==0)) || DF[Ip1JK]<0)
        b += 2;
        if((fl[IJm1K]<0 && (j+p->origin_j>0 || p->periodic2==0)) || DF[IJm1K]<0)
        b += 4;
        if((fl[IJp1K]<0 && (j+p->origin_j<p->gknoy-1 || p->periodic2==0)) || DF[IJp1K]<0)
        b += 8;
        if((fl[IJKm1]<0 && (k+p->origin_k>0 || p->periodic3==0)) || DF[IJKm1]<0)
        b += 16;
        if((fl[IJKp1]<0 && (k+p->origin_k<p->gknoz-1 || p->periodic3==0)) || DF[IJKp1]<0)
        b += 32;
        }

        m[IJK] = b;
    };

    if(c==0)
    ULOOP
    cell();

    if(c==1)
    VLOOP
    cell();

    if(c==2)
    WLOOP
    cell();

    if(wphi)
    dev->put(oWP[c],ph.data(),ncell);
}

// the cells of the loop with their cut faces and the lists that follow them: made again only when
// the flags they come from have changed (a moving body, the bed; the flags DF after the first step)
void idiff2_FS_device::refresh(lexer *p, fdm *a, int c)
{
    const int *fl = (c==0) ? p->flag1 : ((c==1) ? p->flag2 : p->flag3);
    const int *DF = (c==0) ? p->DF1 : ((c==1) ? p->DF2 : p->DF3);
    const size_t nb = size_t(ncell)*sizeof(int);

    // D 22 2: the solids or the bed have changed
    if(wphi)
    {
        const size_t nd = size_t(ncell)*sizeof(double);

        if(long(ssol.size())!=ncell || (cfd_geometry_fixed(p) && cfd_share_mode()==1 ? false : !host_same(ssol.data(),a->solid.V,nd) || !host_same(stop.data(),a->topo.V,nd)))
        {
        ssol.assign(a->solid.V,a->solid.V+ncell);
        stop.assign(a->topo.V,a->topo.V+ncell);
        ++solgen;
        }
    }

    // (D 22 2 without solids and bed: the byte does not depend on DF, the cells inside the bodies)
    const bool usedf = (p->D22!=2 || wphi);

    if(!cfd_flags_same(sfl[c],fl,size_t(ncell),flgen[c],!usedf) || (usedf && !cfd_flags_same(sdf[c],DF,size_t(ncell),flgen[c])) || solof[c]!=solgen)
    {
    wlgen[c] = -1;
    solof[c] = solgen;
    sfl[c].assign(fl,fl+ncell);
    sdf[c].assign(DF,DF+ncell);
    ++maskgen;
    ++cgen[c];

    masks(p,a,c);

    in[c].assign(size_t(ncell),0);
    for(long n=0; n<ncell; ++n)
    in[c][n] = mask[c][n]>=128 ? 1 : 0;

    cfd_shell_lists(in[c],p->imax,p->jmax,p->kmax,-1,4,3,pull[c],push[c]);

    unsigned char *fb = dev->bytes() + long(c)*ncell;
    for(long n=0; n<ncell; ++n)
    fb[n] = mask[c][n];
    }

    if(p->D22==2 && p->B10!=0 && !wphi)
    wall_faces(p,c);
}

// counts the changes of the direct-forcing faces gcdf of a component (a floating body)
long idiff2_FS_device::faces_gen(lexer *p, int c)
{
    int **g = (c==0) ? p->gcdf1 : ((c==1) ? p->gcdf2 : p->gcdf3);
    const int num = (c==0) ? p->gcdf1_count : ((c==1) ? p->gcdf2_count : p->gcdf3_count);
    std::vector<int> &s = sgcdf[c];
    bool same = (dfgen[c]>0 && s.size()==4*size_t(num));

    for(int q=0; q<num && same; ++q)
    for(int e=0; e<4; ++e)
    same = same && s[4*size_t(q)+e]==g[q][e];

    if(!same)
    {
        s.resize(4*size_t(num));

        for(int q=0; q<num; ++q)
        for(int e=0; e<4; ++e)
        s[4*size_t(q)+e] = g[q][e];

        ++dfgen[c];
    }

    return dfgen[c];
}

// D 22 2 with the wall law (B 10): zero gradient through the faces that carry it, tangential to the component
// (diff_walllaw::rows): a cut face of the kernel. The faces of the bodies move, the bytes of the other cells stay
void idiff2_FS_device::wall_faces(lexer *p, int c)
{
    const long gen = faces_gen(p,c);

    if(wlgen[c]==gen)
    return;

    // nothing of the device is at work on the bytes
    std::string err;
    dev->root()->sync(err);

    unsigned char *fb = dev->bytes() + long(c)*ncell;

    for(const int q : wlcell[c])
    {
    mask[c][size_t(q)] &= (128+64);
    fb[q] = mask[c][size_t(q)];
    }
    wlcell[c].clear();

    diff_walllaw W;
    W.update(p,c);

    // the bits of the kernel (x-, x+, y-, y+, z-, z+) of the sides 1 x-, 2 y+, 3 y-, 4 x+, 5 z-, 6 z+
    static const int bit[7] = {0,1,8,4,2,16,32};

    auto cell = [&](int **g, int num)
    {
        for(int q=0; q<num; ++q)
        {
            const long m = (long(g[q][0]-p->imin)*p->jmax + g[q][1]-p->jmin)*p->kmax + g[q][2]-p->kmin;

            if(g[q][3]<1 || g[q][3]>6 || m<0 || m>=ncell || mask[c][size_t(m)]<128 || !W.face(p,g[q][0],g[q][1],g[q][2],g[q][3]))
            continue;

            mask[c][size_t(m)] |= bit[g[q][3]];
            fb[m] = mask[c][size_t(m)];
            wlcell[c].push_back(int(m));
        }
    };

    cell((c==0) ? p->gcb1 : ((c==1) ? p->gcb2 : p->gcb3),(c==0) ? p->gcb1_count : ((c==1) ? p->gcb2_count : p->gcb3_count));
    cell((c==0) ? p->gcdf1 : ((c==1) ? p->gcdf2 : p->gcdf3),(c==0) ? p->gcdf1_count : ((c==1) ? p->gcdf2_count : p->gcdf3_count));

    wlgen[c] = gen;
}

bool idiff2_FS_device::pgrad_send(lexer *p, fdm *a, ghostcell *pgc, int c, const double *press, const double *rx, const double *ry, const double *rz,
                                  const double *phi)
{
    pgdev[c] = false;

    if(failed || !pgon || !cfd_device::nowait())
    return false;

    if(dev==nullptr)
    {
        build(p,a,pgc);

        if(failed)
        return false;
    }

    // only on the device of the rank, where predict() runs
    if(dev->root()==dev || dev->view_base()+oSP[2]+ncell>=long(INT_MAX))
    return false;

    // every cell of the loop of the component is a cell of the level set loop
    refresh(p,a,c);

    // the solve of the component follows with no change of the flags in between
    fresh[c] = p->count;

    // the flags of the cells: once per step, with component 0
    const size_t nb = size_t(ncell)*sizeof(int);
    if(long(sf4.size())!=ncell || ((c==0 || pgcount!=p->count) && !cfd_flags_same(sf4,p->flag4,size_t(ncell),fl4gen)))
    {
    sf4.assign(p->flag4,p->flag4+ncell);
    allhas[0] = allhas[1] = allhas[2] = -1;
    }

    if(allhas[c]<0 || long(in[c].size())!=ncell)
    {
        allhas[c] = 1;
        const long sj = p->kmax, si = long(p->jmax)*p->kmax;

        for(long n=0; n<ncell && allhas[c]==1; ++n)
        if(in[c][n])
        {
        const long ii = n/si + p->imin, jj = (n/sj)%p->jmax + p->jmin, kk = n%p->kmax + p->kmin;

        if(!(ii>=0 && ii<p->knox && jj>=0 && jj<p->knoy && kk>=0 && kk<p->knoz && p->flag4[n]>0))
        allhas[c] = 0;
        }
    }

    // refresh() of another component may have made the lists again: found once more then
    if(allhas[c]!=1)
    return false;

    if(pgcount!=p->count || c==0)
    {
    dev->put(oPR,press,ncell);
    cfd_share::give(cfd_share::PRESS,press,dev,oPR,p->count);

    if(phi!=nullptr)
    {
    // the current level set or the one before its last transport: where another scheme has sent it already
    const int what = (phi==a->phi.V) ? cfd_share::PHI : cfd_share::PHIN;

    if(!cfd_share::take(what,phi,dev,ncell,p->count,lPH))
    {
    dev->put(oPH,phi,ncell);
    cfd_share::give(what,phi,dev,oPH,p->count);
    lPH = oPH;
    }
    }
    else
    {
    dev->put(oRF[0],rx,ncell);
    dev->put(oRF[1],ry,ncell);
    dev->put(oRF[2],rz,ncell);
    }
    pgls = (phi!=nullptr);
    pgcount = p->count;
    }

    static bool said = false;
    if(p->mpirank==0 && !said)
    cout<<"N 60 "<<p->N60<<": the pressure gradient of the momentum in the predictor of the device"
        <<(pgls ? ", the density of the faces from the level set in the kernel" : "")<<endl;
    said = true;

    pgdev[c] = true;
    return true;
}

void idiff2_FS_device::predict_send(lexer *p, fdm *a, ghostcell *pgc, int c, field *F, field *D, field &out)
{
    fsent[c] = false;

    if(failed || !cfd_device::nowait())
    return;

    if(dev==nullptr)
    {
        build(p,a,pgc);

        if(failed)
        return;
    }

    // only on the device of the rank, where predict() can read the convection
    if(dev->root()==dev)
    return;

    const bool tm = cfd_device_clock::on();
    const double t0 = tm ? cfd_device_clock::now() : 0.0;

    if(F!=nullptr)
    {
    dev->put(oFH,F->V,ncell);
    fzero = false;
    }

    else if(!fzero)
    {
    const std::vector<double> z(size_t(ncell),0.0);
    dev->put(oFH,z.data(),ncell);
    fzero = true;
    }

    // held velocities whose ghost cells the kernel sets: the others from the host, for all iterates
    if(holdon && ghosts(p,pgc,c))
    {
    const long nr = long(rest[c].size());

    if(nr>0)
    {
    dev->put_list(oX0,rest[c].data(),nr,out.V);
    dev->put_list(oXA[c],rest[c].data(),nr,out.V);
    dev->put_list(oXB[c],rest[c].data(),nr,out.V);
    }

    rsent[c] = p->count;
    }

    if(D!=nullptr && dheld[c]!=D)
    dev->put(oDD[c],D->V,ncell);

    fsent[c] = true;

    if(tm)
    ppred += cfd_device_clock::now()-t0;
}

bool idiff2_FS_device::predict(lexer *p, fdm *a, ghostcell *pgc, int c, godunov_device *g, field &F, field *D, double dt, bool walls)
{
    const bool sent = fsent[c];
    fsent[c] = false;
    const bool pg = pgdev[c];
    pgdev[c] = false;
    const double gc = gacc[c];
    gacc[c] = 0.0;

    if(failed || g==nullptr)
    return false;

    if(dev==nullptr)
    {
        build(p,a,pgc);

        if(failed)
        return false;
    }

    cfd_device *gv = nullptr;
    long gun=0, gconv=0, gfl=0;

    // the convection kept on the device of the rank, the same one (REEF3D_CFD_DEVICE_SHARED). Each
    // rank on its own: the solve that follows makes the same calls between the ranks either way
    const bool here = g->arrays(c,gv,gun,gconv,gfl) && gv!=nullptr && gv->root()==dev->root() && dev->root()!=dev;
    long gvel[3] = {0,0,0};

    if(here)
    for(int d=0; d<3; ++d)
    {
    cfd_device *vd = nullptr;
    long ad=0, bd=0;
    g->arrays(d,vd,gvel[d],ad,bd);
    }

    if(!here)
    return false;

    const bool tm = cfd_device_clock::on();
    double t0 = tm ? cfd_device_clock::now() : 0.0;

    if(!sent)
    {
    dev->put(oFH,F.V,ncell);
    fzero = false;

    if(D!=nullptr && dheld[c]!=D)
    dev->put(oDD[c],D->V,ncell);
    }

    const double t1 = tm ? cfd_device_clock::now() : 0.0;

    // the offsets from the start of the device of the rank: the arrays of two views
    const long gb = gv->view_base(), db = dev->view_base();

    cfd_host_par H;
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.ulast=p->ulast; H.vlast=p->vlast; H.wlast=p->wlast;
    H.jdir=p->j_dir; H.mg=marge; H.ipol=c+1;
    H.aU=int(gb+gun); H.aOUT=int(gb+gconv); H.bFLAG=int(gv->view_bytes()+gfl);
    H.aF=int(db+oFH); H.aRK=int(db+oDD[c]); H.aX0=int(db+oX0);
    if(pg)
    {
    H.pgr=pgls ? 2 : 1;

    // the single phase: the gradient with p = 0 at the free surface (pic_gfm_grad)
    if(pgls && gfm_single(p))
    {
    H.pgr = 3;
    H.q0 = pic_gfm_wet_level(p);
    H.q1 = pic_gfm_theta(p,0.0,-1.0);
    }
    H.aPG=int(db+oPR); H.aPGR=int(db+oRF[c]);
    H.aP0=int(db+oDP[0]); H.aP1=int(db+oDP[1]); H.aP2=int(db+oDP[2]);

    // the density of the face from the level set (cfk_pfr)
    if(pgls)
    {
    H.aPHI=int(db+lPH);
    H.aNX=int(db+oDN[0]); H.aNY=int(db+oDN[1]); H.aNZ=int(db+oDN[2]);
    H.aPX=int(db+oSP[0]); H.aPY=int(db+oSP[1]); H.aPZ=int(db+oSP[2]);
    H.psirho=p->psi_rho;
    H.f45=p->F45;
    H.w1=p->W1;
    H.w3=p->W3;
    H.pi=PI;
    }
    }
    H.first=(D!=nullptr) ? 1 : 0;
    H.ak=(D!=nullptr && dheld[c]==D) ? dweight[c] : 1.0;
    dheld[c] = nullptr;
    H.dtu=dt;
    H.gacc=gc;

    // no wait here: the first sweep of the solve follows on the same device, and its wait for the
    // device and the sum over the ranks see a failure of this kernel too
    cfd_device *r = dev->root();
    r->launch(CFK_mpred,H);

    // the wall law, where F of the host is without it
    if(walls)
    {
        H.aYO=int(db+oX0);
        // the three velocities of the stage: the other component along the wall
        H.aF=int(gb+gvel[0]); H.aV=int(gb+gvel[1]); H.aW=int(gb+gvel[2]);

        // the faces of the grid, then those of a floating body
        for(int s=0; s<2; ++s)
        {
            const ghost_place &g = (s==0) ? wm[c] : wb[c][wbat[c]];
            const std::vector<long> &pass = (s==0) ? wpass[c] : bpass[c];
            H.aX0 = int(db+g.t);
            H.bM = int(dev->view_bytes()+g.b);

            for(size_t l=0; l+1<pass.size(); ++l)
            {
            H.i0 = int(pass[l]);
            H.ni = int(pass[l+1]-pass[l]);
            r->launch(CFK_gwall,H);
            }
        }

        bpass[c].clear();
    }

    x0dev[c] = true;

    if(tm)
    {
        const double t2 = cfd_device_clock::now();
        ppred += t1-t0;
        rpred += t2-t1;

        if(c==2)
        {
            ++npred;

            if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
            {
                cout<<"N 60 time predictor: per step "<<(ppred+rpred)/double(npred)<<" = send "<<ppred/double(npred)
                    <<" + kernels "<<rpred/double(npred)<<" s (launch only: the kernels run with the sweeps)"<<endl;
                ppred = rpred = 0.0;
                npred = 0;
            }
        }
    }

    return true;
}

// the ghost cells of the host, and the cells of its field that are no cells of the loop, into the held solution
void idiff2_FS_device::held_ghost(lexer *p, int c)
{
    // by the kernel, as pjm_corr::vel_setup sets them (gcv 7, 8, 9)
    if(hgc[c])
    {
    ghost_launch(p,c,1,hoff[c]);
    return;
    }

    dev->put_list(hoff[c],push[c].data(),long(push[c].size()),hfld[c]);
}

void idiff2_FS_device::held_cells(int c, const std::vector<int> &l, bool put)
{
    if(l.empty())
    return;

    if(put)
    dev->put_list(hoff[c],l.data(),long(l.size()),hfld[c]);
    else
    dev->get_list(hoff[c],l.data(),long(l.size()),hfld[c]);
}

void idiff2_FS_device::held_read(int c)
{
    dev->get_where(hoff[c],in[c].data(),ncell,hfld[c]);
}

void idiff2_FS_device::held_done()
{
    for(int c=0; c<3; ++c)
    {
    hoff[c] = -1;
    hgc[c] = false;
    }

    if(holder==this)
    holder = nullptr;
}

bool idiff2_FS_device::flush()
{
    bool all = true;

    // the ghost cells of what is held: on the arrays as they are now
    for(int c=0; c<3; ++c)
    {
    all = all && hoff[c]>=0 && hgc[c];

    if(hoff[c]>=0 && dev!=nullptr && hgc[c])
    ghost_launch(hp,c,0,hoff[c]);
    }

    for(int c=0; c<3; ++c)
    if(hoff[c]>=0 && dev!=nullptr)
    dev->get_where(hoff[c],hgc[c] ? back[c].data() : in[c].data(),ncell,hfld[c]);

    // the edges between two sides, from the ghost cells (ghostcell::start1, 2, 3)
    if(all && (hp->Y40==1 || hp->Y40==3))
    {
    hpgc->dgcpol(hp,*hfp[0],hp->dgc1,hp->dgc1_count);
    hpgc->dgcpol(hp,*hfp[1],hp->dgc2,hp->dgc2_count);
    hpgc->dgcpol(hp,*hfp[2],hp->dgc3,hp->dgc3_count);
    }

    if(all)
    {
        for(int c=0; c<3; ++c)
        {
        moff[c] = hoff[c];
        mfld[c] = hfld[c];
        }

        mcount = hp->count;
        mholder = this;
        mrest = true;
    }

    force_max();
    held_done();

    return all;
}

bool idiff2_FS_device::force(lexer *p, fdm *a, const std::vector<int>* const l[3], const double* const w[3], long gen)
{
    if(dev==nullptr || failed || !device_ghosts())
    return false;

    if(fgen!=gen)
    {
        fgen = -1;

        for(int c=0; c<3; ++c)
        if(long(l[c]->size())>capf[c])
        {
            static bool said = false;
            if(!said && p->mpirank==0)
            cout<<"N 60 "<<p->N60<<": the direct forcing of the solids stays on the host (more cells than the band of the level sets has)"<<endl;
            said = true;

            return false;
        }

        std::vector<double> v;

        for(int c=0; c<3; ++c)
        {
            const std::vector<int> &q = *l[c];
            fm[c].n = long(q.size());

            v.resize(q.size());
            for(size_t m=0; m<q.size(); ++m)
            v[m] = w[c][q[m]];

            // (the numbers first: sending waits for the kernels in the queue)
            if(fm[c].n>0)
            dev->put(fm[c].t,v.data(),fm[c].n);

            unsigned char *b = dev->bytes() + fm[c].b;
            for(size_t m=0; m<q.size(); ++m)
            for(int r=0; r<4; ++r)
            b[4*m+r] = (unsigned char)((q[m]>>(8*r))&255);
        }

        fgen = gen;

        static bool said = false;
        if(!said && p->mpirank==0)
        cout<<"N 60 "<<p->N60<<": the direct forcing of the solids on the device, "<<fm[0].n<<" + "<<fm[1].n<<" + "<<fm[2].n<<" cells"<<endl;
        said = true;
    }

    force_run(p,a,false);

    return true;
}

bool idiff2_FS_device::force_body(lexer *p, fdm *a, const std::vector<int>* const l[3], const std::vector<double>* const w[3], const std::vector<double>* const ub[3])
{
    if(dev==nullptr || failed || !device_ghosts())
    return false;

    for(int c=0; c<3; ++c)
    if(long(l[c]->size())>capf[c])
    {
        static bool said = false;
        if(!said && p->mpirank==0)
        cout<<"N 60 "<<p->N60<<": the direct forcing of the body on the host (more cells than at the start)"<<endl;
        said = true;

        return false;
    }

    fgen = -1;

    for(int c=0; c<3; ++c)
    {
        const std::vector<int> &q = *l[c];
        fm[c].n = long(q.size());

        if(fm[c].n==0)
        continue;

        dev->put(fm[c].t,w[c]->data(),fm[c].n);
        dev->put(fm[c].t+2*capf[c],ub[c]->data(),fm[c].n);

        unsigned char *b = dev->bytes() + fm[c].b;
        host_range(fm[c].n,[&](long m0, long m1)
        {
            for(long m=m0; m<m1; ++m)
            for(int r=0; r<4; ++r)
            b[4*m+r] = (unsigned char)((q[size_t(m)]>>(8*r))&255);
        });
    }

    static bool said = false;
    if(!said && p->mpirank==0)
    cout<<"N 60 "<<p->N60<<": the direct forcing of the body on the device, "<<fm[0].n<<" + "<<fm[1].n<<" + "<<fm[2].n<<" cells"<<endl;
    said = true;

    force_run(p,a,true);

    return true;
}

void idiff2_FS_device::held_list(const std::vector<int> &l, field &u, field &v, field &w)
{
    field *f[3] = {&u,&v,&w};

    if(l.empty())
    return;

    // (with their ghost cells, which the solve leaves to who needs them)
    for(int c=0; c<3; ++c)
    if(hgc[c])
    ghost_launch(hp,c,0,hoff[c]);

    // as flush(): only what the solve and the ghost kernel make, a face on a wall is that of the host
    std::vector<int> t;

    for(int c=0; c<3; ++c)
    {
        const unsigned char *ok = hgc[c] ? back[c].data() : in[c].data();
        t.clear();

        for(const int q : l)
        if(ok[q])
        t.push_back(q);

        if(!t.empty())
        dev->get_list(hoff[c],t.data(),long(t.size()),f[c]->V);
    }

    if(device_ghosts() && (hp->Y40==1 || hp->Y40==3))
    {
    hpgc->dgcpol(hp,u,hp->dgc1,hp->dgc1_count);
    hpgc->dgcpol(hp,v,hp->dgc2,hp->dgc2_count);
    hpgc->dgcpol(hp,w,hp->dgc3,hp->dgc3_count);
    }
}

void idiff2_FS_device::force_run(lexer *p, fdm *a, bool body)
{
    const long db = dev->view_base();

    for(int c=0; c<3; ++c)
    if(fm[c].n>0)
    {
        cfd_host_par H;
        H.pi=PI;
        H.first=body ? 1 : 0;
        H.aF=int(db+fm[c].t+(body ? 2*capf[c] : 0));
        H.ni=int(fm[c].n);
        H.aU=int(db+hoff[c]);
        H.aX0=int(db+fm[c].t);
        H.aYO=int(db+fm[c].t+capf[c]);
        H.bM=int(dev->view_bytes()+fm[c].b);

        dev->root()->launch(CFK_force,H);

        ghost_launch(p,c,0,hoff[c]);
    }

    fforced = a;
}

// the largest force |w u|/dt of force() for the time step, as momentum_forcing_start takes it on the host
void idiff2_FS_device::force_max()
{
    if(fforced==nullptr)
    return;

    std::vector<double> r;
    double *mx[3] = {&fforced->maxF, &fforced->maxG, &fforced->maxH};

    for(int c=0; c<3; ++c)
    if(fm[c].n>0)
    {
        r.resize(size_t(fm[c].n));
        dev->get(fm[c].t+capf[c],r.data(),fm[c].n);

        double m = 0.0;
        for(const double x : r)
        m = MAX(m,fabs(x));

        m /= hp->dt;

        if(hp->count<10)
        *mx[c] = MAX(m,*mx[c]);

        hp->fbmax = MAX(m,hp->fbmax);
    }

    fforced = nullptr;
}

void idiff2_FS_device::flush_held()
{
    if(holder!=nullptr)
    holder->flush();
}

bool idiff2_FS_device::solve(lexer *p, fdm *a, ghostcell *pgc, int c, field &diff, field &u, field &v, field &w, double alpha)
{
    if(failed)
    return false;

    if(dev==nullptr)
    {
        build(p,a,pgc);

        if(failed)
        return false;
    }

    const bool tm = cfd_device_clock::on();
    double tput=0.0, trun=0.0, tgc=0.0, tget=0.0, twait=0.0;
    double t0 = tm ? cfd_device_clock::now() : 0.0;
    auto lap = [&](double &acc){if(tm){const double t=cfd_device_clock::now(); acc+=t-t0; t0=t;}};

    mholder = nullptr;

    // a solution of this component still held: to its field first
    if(hoff[c]>=0)
    {
    if(hgc[c])
    ghost_launch(p,c,0,hoff[c]);

    dev->get_where(hoff[c],hgc[c] ? back[c].data() : in[c].data(),ncell,hfld[c]);
    hoff[c] = -1;
    hgc[c] = false;
    }

    const int gcv = 10 + c;
    auto ghost = [&]()
    {
        if(c==0) pgc->start1(p,diff,gcv);
        if(c==1) pgc->start2(p,diff,gcv);
        if(c==2) pgc->start3(p,diff,gcv);
    };

    if(fresh[c]!=p->count)
    refresh(p,a,c);
    fresh[c] = -1;

    // the first iterate: from predict() on the device, its ghost cells from the host; else from the
    // host, with its ghost cells, as idiff2_FS
    const bool xdev = x0dev[c];
    x0dev[c] = false;

    // held, with the ghost cells by the kernel: nothing of the iterates comes to the host. predict_send() has
    // sent the ghost cells that no wall sets
    const bool dgc = xdev && holdon && rsent[c]==p->count && ghosts(p,pgc,c);

    if(dgc)
    {
    ghost_launch(p,c,0,oX0);
    lap(tput);
    }
    else if(xdev)
    {
    dev->get_list(oX0,pull[c].data(),long(pull[c].size()),diff.V);
    lap(tget);
    ghost();
    lap(tgc);
    dev->put_list(oX0,push[c].data(),long(push[c].size()),diff.V);
    lap(tput);
    }
    else
    {
    ghost();
    lap(tgc);
    }

    // the velocities of the cross terms: those the Godunov convection holds on the device of the rank
    // for this step, if they are these fields; else the copy of this scheme, sent once per step
    cfd_device *gv = nullptr;
    long gu=0, gvv=0, gw=0;
    const bool shared = velshare && gpart!=nullptr && dev->root()!=dev && gpart->velocities(u.V,v.V,w.V,gv,gu,gvv,gw)
                        && gv!=nullptr && gv->root()==dev->root()
                        && dev->view_base()+oDP[2]+ncell<long(INT_MAX) && gv->view_base()+gw+ncell<long(INT_MAX)
                        && dev->view_bytes()+3*ncell<long(INT_MAX);

    if(shared)
    {
        static bool said = false;
        if(p->mpirank==0 && !said)
        cout<<"N 60 "<<p->N60<<": the diffusion reads the velocities of its cross terms where the Godunov convection holds them on the device"<<endl;
        said = true;
    }

    if(!shared && (velown!=p->count || sU!=u.V || sV!=v.V || sW!=w.V))
    {
    dev->put(oU,u.V,ncell);
    dev->put(oV,v.V,ncell);
    dev->put(oW,w.V,ncell);
    velown = p->count;
    }

    // the viscosities: once per step
    if(sentcount!=p->count || sU!=u.V || sV!=v.V || sW!=w.V)
    {
    viscosities(p,a);
    sentcount = p->count;
    sU = u.V; sV = v.V; sW = w.V;
    }

    if(!xdev)
    dev->put(oX0,diff.V,ncell);

    // the values the sweeps overwrite on the host, for the solver of the host if the sweeps fail
    if(!dgc)
    {
    keep.resize(pull[c].size());
    for(size_t n=0; n<pull[c].size(); ++n)
    keep[n] = diff.V[pull[c][n]];
    }

    cfd_host_par H;
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.jdir=p->j_dir; H.mg=marge; H.ipol=c+1;
    H.aU=int(oU); H.aV=int(oV); H.aW=int(oW); H.aVI=int(lVI); H.aED=int(lED);
    H.aX0=int(oX0); H.aOUT=int(oOUT); H.bM=int(long(c)*ncell);
    H.aN0=int(oDN[0]); H.aN1=int(oDN[1]); H.aN2=int(oDN[2]);
    H.aP0=int(oDP[0]); H.aP1=int(oDP[1]); H.aP2=int(oDP[2]);
    H.rdt=1.0/(alpha*p->dt);
    H.first=wphi ? 1 : 0; H.aPHI=int(oWP[c]);

    // with the velocities of the other scheme the kernel runs on the device of the rank, all its
    // arrays counted from the start of that device
    const long db = shared ? dev->view_base() : 0;
    cfd_device *ldev = shared ? dev->root() : dev;

    if(shared)
    {
    const long gb = gv->view_base();
    H.aU=int(gb+gu); H.aV=int(gb+gvv); H.aW=int(gb+gw);
    H.aVI+=int(db); H.aED+=int(db); H.aX0+=int(db); H.aOUT+=int(db);
    H.aN0+=int(db); H.aN1+=int(db); H.aN2+=int(db);
    H.aP0+=int(db); H.aP1+=int(db); H.aP2+=int(db);
    H.bM+=int(dev->view_bytes());
    H.aPHI+=int(db);
    }

    lap(tput);

    // the first sweep starts from x0 where it lies
    long oi = oX0, oo = oXA[c];
    int sweeps = 0;
    bool done = false, devfail = false;
    std::string err;

    if(dgc)
    {
    done = sweeps_queued(p,pgc,c,ldev,H,db,oi,sweeps,err,devfail);
    lap(trun);
    }

    while(!dgc && sweeps<SWEEPMAX)
    {
        H.aXI=int(db+oi); H.aYO=int(db+oo);
        ldev->launch(CFK_djac,H);
        ++sweeps;

        const bool ok = dev->sync(err);
        lap(trun);

        // the residual of the iterate the sweep started from; a rank whose device failed stops all
        double res = ok ? dev->sum(oOUT,ncell) : 1.0e300;
        res = pgc->globalsum(res);
        lap(twait);

        if(!(res<1.0e250))
        {
        devfail = true;
        break;
        }

        res = sqrt(res)/double(p->cellnumtot);

        // the iterate the sweep started from solved the system to N 43: the new one is the solution
        if(res<=p->N43)
        {
        oi = oo;
        done = true;
        break;
        }

        // the new iterate with the ghost cells of the host, for the next sweep
        dev->get_list(oo,pull[c].data(),long(pull[c].size()),diff.V);
        lap(tput);
        ghost();
        lap(tgc);
        dev->put_list(oo,push[c].data(),long(push[c].size()),diff.V);
        lap(tput);

        // the next sweep reads this iterate and writes the other array, never x0
        oi = oo;
        oo = (oi==oXA[c]) ? oXB[c] : oXA[c];
    }

    if(!done)
    {
        static bool said = false;
        if(p->mpirank==0 && !said)
        cout<<"N 60: "<<(devfail ? (err.empty() ? std::string("the device of another rank failed") : err) : std::string("the Jacobi sweeps of the diffusion did not reach N 43"))
            <<" - the solver of the host takes this system"<<(devfail ? " and those after it" : "")<<endl;
        said = true;

        if(devfail)
        failed = true;

        if(!dgc)
        for(size_t n=0; n<pull[c].size(); ++n)
        diff.V[pull[c][n]] = keep[n];

        // x0 of predict(): the solver of the host needs it in all cells; a device that failed
        // returns no values, and the host makes the predictor no more
        if(xdev)
        {
            if(devfail && p->mpirank==0)
            cout<<"N 60: the predictor of this step stayed on the failed device - component "<<c+1<<" starts from u(n)"<<endl;

            if(!devfail)
            {
            dev->get_where(oX0,in[c].data(),ncell,diff.V);

            ghost();
            }
        }

        return false;
    }

    // hold: the solution stays on the device, the host gets the cells its ghost cell routines read
    if(holdon)
    {
    if(!dgc)
    dev->get_list(oi,pull[c].data(),long(pull[c].size()),diff.V);
    hgc[c] = dgc;
    hp = p;
    hpgc = pgc;
    hfp[c] = &diff;
    hoff[c] = oi;
    hfld[c] = diff.V;
    holder = this;
    }

    // the solution in the cells of the loop; the ghost cells as idiff2_FS sets them
    else
    dev->get_where(oi,in[c].data(),ncell,diff.V);

    lap(tget);
    if(!dgc)
    ghost();
    lap(tgc);

    p->solveriter = sweeps;
    if(c==0) p->uiter = sweeps;
    if(c==1) p->viter = sweeps;
    if(c==2) p->witer = sweeps;

    if(p->mpirank==0 && p->D21==1 && (p->count%p->P12==0))
    cout<<(c==0 ? "u" : (c==1 ? "v" : "w"))<<"diffiter: "<<sweeps<<"  (Jacobi sweeps on the device)"<<endl;

    if(tm)
    {
    clock.put += tput;
    clock.run += trun;
    clock.gc += tgc;
    clock.get += tget;
    clock.wait += twait;
    if(c==2)
    clock.step(p,"implicit diffusion",dev);
    }

    return true;
}

// the maps of the ghost cells of component c for the loops as they are now; false: the ghost cells of the host
bool idiff2_FS_device::ghosts(lexer *p, ghostcell *pgc, int c)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_GHOST"); return !(e!=nullptr && e[0]=='0');}();

    if(!on || capg[c]<=0 || dev==nullptr || dev->root()==dev || !cfd_device::nowait()
       || dev->view_base()+oRS+long(PLAN)*p->knox*p->knoy>=long(INT_MAX)
       || dev->view_bytes()+nbyte>=long(INT_MAX))
    return false;

    const int cnt = (c==0) ? p->gcb1_count : ((c==1) ? p->gcb2_count : p->gcb3_count);

    if(ggen[c]==cgen[c] && gcount[c]==cnt)
    return gok[c];

    ggen[c] = cgen[c];
    gcount[c] = cnt;
    gok[c] = false;

    back[c] = in[c];
    std::vector<unsigned char> set0(size_t(ncell),0);

    for(int m=0; m<2; ++m)
    {
        cfd_ghost_map M;

        if(!M.build(p,pgc,c,(m==0 ? 10 : 7)+c) || M.n>capg[c])
        {
            static bool said = false;
            if(p->mpirank==0 && !said)
            cout<<"N 60 "<<p->N60<<": the ghost cells of the velocities stay on the host (their boundary conditions are no fixed map of the cells next to them)"<<endl;
            said = true;

            return false;
        }

        gm[m][c].n = M.n;

        if(M.n>0)
        {
        memcpy(dev->bytes()+gm[m][c].b,M.item.data(),M.item.size());
        dev->put(gm[m][c].t,M.table.data(),long(M.table.size()));
        }

        // a cell of the loop is none of the ghost cells
        for(int q : M.set)
        {
        if(in[c][size_t(q)])
        return false;

        back[c][size_t(q)] = 1;

        if(m==0)
        set0[size_t(q)] = 1;
        }
    }

    rest[c].clear();
    for(int q : push[c])
    if(!set0[size_t(q)])
    rest[c].push_back(q);

    gok[c] = true;

    static bool said = false;
    if(p->mpirank==0 && !said)
    cout<<"N 60 "<<p->N60<<": the ghost cells of the velocities on the device from the diffusion to the end of the projection"<<endl;
    said = true;

    return true;
}

// the ghost cells of the array at off for component c, queued
void idiff2_FS_device::ghost_launch(lexer *p, int c, int set, long off)
{
    const long db = dev->view_base();

    cfd_host_par H;
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.pi=PI;
    H.ni=int(gm[set][c].n);
    H.aU=int(db+off);
    H.aX0=int(db+gm[set][c].t);
    H.bM=int(dev->view_bytes()+gm[set][c].b);

    dev->root()->launch(CFK_gface,H);
}

// The sweeps of solve() with the ghost cells by the kernel: as many as the system took in the step before are
// queued at once, each with the sum of its residual, and one wait for all. The residual is that of the iterate a
// sweep starts from: the system is solved when the first one is within N 43, by the last sweep of the queue.
bool idiff2_FS_device::sweeps_queued(lexer *p, ghostcell *pgc, int c, cfd_device *ldev, cfd_host_par &H, long db, long &oi, int &sweeps,
                                     std::string &err, bool &devfail)
{
    const long ncol = long(p->knox)*p->knoy;
    long oo = oXA[c];
    int plan = MAX(1,MIN(dplan[c],int(PLAN)));

    while(sweeps<SWEEPMAX)
    {
        for(int m=0; m<plan; ++m)
        {
        H.aXI=int(db+oi); H.aYO=int(db+oo);
        ldev->launch(CFK_djac,H);

        H.aF=int(db+oRS+m*ncol);
        ldev->launch(CFK_rsum,H);

        ghost_launch(p,c,0,oo);

        oi = oo;
        oo = (oi==oXA[c]) ? oXB[c] : oXA[c];
        }

        const bool ok = dev->sync(err);

        for(int m=0; m<plan; ++m)
        {
            double res = ok ? dev->sum(oRS+m*ncol,ncol) : 1.0e300;
            res = pgc->globalsum(res);

            if(!(res<1.0e250))
            {
            devfail = true;
            return false;
            }

            if(sqrt(res)/double(p->cellnumtot)<=p->N43)
            {
            dplan[c] = MIN(sweeps+m+1,int(PLAN));
            sweeps += plan;
            return true;
            }
        }

        sweeps += plan;
        plan = 1;
    }

    return false;
}

long idiff2_FS_device::walls_key(lexer *p, int c)
{
    const long nb = (c==0) ? p->gcb1_count : ((c==1) ? p->gcb2_count : p->gcb3_count);
    const long nd = p->X10>0 ? 0 : faces_gen(p,c);      // (the faces of a body: walls_body)

    return (nb*1000003L + nd)*1000003L + cgen[c];
}

bool idiff2_FS_device::walls_set(int c, long key, cfd_wall_list &L)
{
    wkey[c] = key;
    wok[c] = false;

    if(dev==nullptr || failed || L.n>capw[c])
    return false;

    if(L.n>0)
    {
    memcpy(dev->bytes()+wm[c].b,L.item.data(),L.item.size());
    dev->put(wm[c].t,L.table.data(),long(L.table.size()));
    }

    wpass[c] = L.pass;
    wok[c] = true;
    return true;
}

bool idiff2_FS_device::walls_body(int c, cfd_wall_list &L)
{
    bpass[c].clear();

    if(dev==nullptr || failed || L.n>capb[c])
    return false;

    if(L.n>0)
    {
    wbat[c] = 1-wbat[c];
    memcpy(dev->bytes()+wb[c][wbat[c]].b,L.item.data(),L.item.size());
    dev->put(wb[c][wbat[c]].t,L.table.data(),long(L.table.size()));
    bpass[c] = L.pass;
    }

    return true;
}

void idiff2_FS_device::mirror_start(lexer *p, const double *u, const double *v, const double *w,
                                    const double *us, const double *vs, const double *ws)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_MIRROR_START"); return !(e!=nullptr && e[0]=='0');}();
    idiff2_FS_device *d = mholder;

    scount = -1;

    // not where something else writes velocities between two steps
    if(!on || cfd_share_mode()==0 || d==nullptr || d->mcount!=p->count-1 || d->mfld[0]!=u || d->mfld[1]!=v || d->mfld[2]!=w
       || p->N40!=5 || p->M10>1 || p->G1>0 || p->amr_patch!=0 || p->S10>0 || p->Z10>0 || p->Z30>0 || p->Z40>0 || p->W140>0
       || p->S200>0 || p->E10>0 || p->A380>0 || p->F81>0)
    return;

    sfld[0] = us; sfld[1] = vs; sfld[2] = ws;
    scount = p->count;

    // the ghost cells of the host once more: those of an inflow are new
    d->mrest = true;
}

bool idiff2_FS_device::mirror_take(lexer *p, const double *us, const double *vs, const double *ws, cfd_device *r, long at[3])
{
    if(scount!=p->count || sfld[0]!=us || sfld[1]!=vs || sfld[2]!=ws || mholder==nullptr)
    return false;

    scount = -1;

    return mirror(p,mholder->mfld[0],mholder->mfld[1],mholder->mfld[2],r,at,p->count-1);
}

bool idiff2_FS_device::mirror(lexer *p, const double *u, const double *v, const double *w, cfd_device *r, long at[3], int step)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_MIRROR"); return !(e!=nullptr && e[0]=='0');}();
    idiff2_FS_device *d = mholder;

    if(!on || d==nullptr || d->mcount!=(step>=0 ? step : p->count) || d->mfld[0]!=u || d->mfld[1]!=v || d->mfld[2]!=w || d->dev==nullptr
       || d->dev->root()!=r || d->dev->view_base()+d->oRS>=long(INT_MAX))
    return false;

    for(int c=0; c<3; ++c)
    {
        // once per flush: the edges the host set after it
        if(d->mrest)
        d->dev->put_list(d->moff[c],d->rest[c].data(),long(d->rest[c].size()),d->mfld[c]);

        at[c] = d->dev->view_base()+d->moff[c];
    }

    d->mrest = false;

    if(cfd_share_mode()==2)
    {
        const double *V[3] = {u,v,w};
        for(int c=0; c<3; ++c)
        cfd_share::compare("velocity",V[c],r,at[c],d->ncell,p->count);
    }

    return true;
}
