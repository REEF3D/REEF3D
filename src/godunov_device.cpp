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


#include"godunov_device.h"
#include"host_threads.h"
#include"cfd_share.h"
#include"idiff2_FS_device.h"
#include"godunov.h"
#include"cfd_device.h"
#include"cfd_device_kernels.h"
#include"lexer.h"
#include"fdm.h"
#include<climits>
#include<cstring>
#include<algorithm>
#include<iostream>

godunov_device::godunov_device(lexer *p)
{
}

godunov_device::~godunov_device()
{
    delete dev;
    delete cpu;
}

void godunov_device::consistent_set(field *phi, double dtu, bool mid)
{
    cphi = phi;
    cdt = dtu;
    cmid = mid;

    if(cpu!=nullptr)
    cpu->consistent_set(phi,dtu,mid);
}

void godunov_device::hold(bool on)
{
    // the end of the three components of a step
    if(!on && holding && held && cfd_device_clock::on() && plex!=nullptr)
    clock.step(plex,"Godunov convection",dev);

    holding = on;
    held = false;
}

void godunov_device::lost_to(double *l)
{
    lost = l;

    if(cpu!=nullptr)
    cpu->lost_to(l);
}

bool godunov_device::use(lexer *p)
{
    if(p->N60<=0 || !(p->N40==5 || p->N40==6))
    return false;

    const char *why = nullptr;

    if(p->N60>3)
    why = "N 60 is 0 (CPU), 2 (reference device, single precision) or 3 (reference device, double precision)";
    else if(p->N59>=3 && p->F30>0)
    why = "N 59 3 (the momentum flux with the density of the upwind control volume) is not on the device";
    else if(p->N70>0)
    why = "N 70 1 (the momentum of breaking fronts back to their columns) is not on the device";
    else if(p->N65>0 && p->N57>0.0 && p->F30>0)
    why = "the semi-Lagrangian momentum of the air (N 65) is not on the device";
    else if(p->G1>0)
    why = "the mesh refinement (G 1) is not on the device";

    if(why!=nullptr)
    {
        static bool said = false;
        if(!said && p->mpirank==0)
        cout<<"N 60: "<<why<<" - the Godunov convection runs on the CPU"<<endl;
        said = true;
        return false;
    }

    return true;
}

// the device of the rank, its arrays, the spacings of godunov::pos and godunov::width
void godunov_device::build(lexer *p)
{
    ncell = long(p->imax)*p->jmax*p->kmax;

    const int kno[3] = {p->knox, p->knoy, p->knoz};
    long len[3];
    for(int d=0; d<3; ++d)
    len[d] = kno[d] + 2*marge;

    long o = 0;
    oF = o;   o += ncell;
    oU = o;   o += ncell;
    oV = o;   o += ncell;
    oW = o;   o += ncell;
    oPHI = o; o += ncell;
    oS = o;   o += 9*ncell;
    oOUT = o; o += ncell;
    oCPH = o; o += ncell;
    oR = o;   o += 7*ncell;
    for(int d=0; d<3; ++d)
    for(int s=0; s<2; ++s)
    {
    oD[d][s] = o;  o += len[d];
    oWd[d][s] = o; o += len[d];
    }
    for(int d=0; d<3; ++d)
    {
    oN[d] = o; o += len[d];
    oP[d] = o; o += len[d];
    }

    std::string err;

    if(o>=long(INT_MAX) || 4*ncell>=long(INT_MAX))
    err = "the grid of the rank is too large for the offsets of the kernels";
    else
    dev = cfd_device::shared(p->N60,err);

    if(dev==nullptr)
    {
        if(p->mpirank==0)
        cout<<"N 60: "<<err<<" - the Godunov convection runs on the CPU"<<endl;
        failed = true;
        cpu = new godunov(p);
        cpu->consistent_set(cphi,cdt,cmid);
        cpu->lost_to(lost);
        return;
    }

    dev->build(o,4*ncell);

    for(int m=0; m<4; ++m)
    bF[m] = m*ncell;

    // pos(idx) - pos(idx-1) and width(idx) of the staggered (s 1) and the centred (s 0) variable,
    // as godunov::pos and godunov::width, entry idx + marge
    double *XN[3] = {p->XN, p->YN, p->ZN};
    double *XP[3] = {p->XP, p->YP, p->ZP};

    for(int d=0; d<3; ++d)
    {
        if(d==1 && p->j_dir==0)
        continue;

        for(int s=0; s<2; ++s)
        {
            std::vector<double> dp(len[d],0.0), wd(len[d],0.0);

            for(int idx=-2; idx<=kno[d]+2; ++idx)
            dp[idx+marge] = s==1 ? XN[d][idx+1+marge] - XN[d][idx+marge] : XP[d][idx+marge] - XP[d][idx-1+marge];

            for(int idx=-2; idx<=kno[d]+1; ++idx)
            wd[idx+marge] = s==1 ? XP[d][idx+1+marge] - XP[d][idx+marge] : XN[d][idx+1+marge] - XN[d][idx+marge];

            dev->put(oD[d][s],dp.data(),len[d]);
            dev->put(oWd[d][s],wd.data(),len[d]);
        }
    }

    // the cell sizes and the sums of the spacings of interface_width.h (N 59: the density of the faces):
    // DXN[IP] and DXP[IP] + DXP[IM1], entry idx + marge
    double *DN[3] = {p->DXN, p->DYN, p->DZN};
    double *DP[3] = {p->DXP, p->DYP, p->DZP};

    for(int d=0; d<3; ++d)
    {
        if(d==1 && p->j_dir==0)
        continue;

        std::vector<double> dn(len[d],0.0), sp(len[d],0.0);

        for(int idx=-marge; idx<kno[d]+marge; ++idx)
        dn[idx+marge] = DN[d][idx+marge];

        for(int idx=-marge+1; idx<kno[d]+marge; ++idx)
        sp[idx+marge] = DP[d][idx+marge] + DP[d][idx-1+marge];

        dev->put(oN[d],dn.data(),len[d]);
        dev->put(oP[d],sp.data(),len[d]);
    }

    static bool said = false;

    if(p->mpirank==0 && !said)
    cout<<"N 60 "<<p->N60<<": the Godunov convection of the one-step scheme on the device: "<<dev->name()
        <<" - the two loops of godunov as kernels, the velocities and the level sets sent once per step, the result read back per component"<<endl;

    said = true;
}

bool godunov_device::arrays(int c, cfd_device *&view, long &oun, long &oconv, long &bflag) const
{
    if(!result_kept() || c<0 || c>2)
    return false;

    view = dev;
    oun = (c==0) ? oU : ((c==1) ? oV : oW);
    oconv = oOUT;
    bflag = bF[c];
    return true;
}

bool godunov_device::velocities(const double *u, const double *v, const double *w, cfd_device *&view, long &ou, long &ov, long &ow) const
{
    if(failed || dev==nullptr || !holding || !held || plex==nullptr || plex->j_dir==0 || hU!=u || hV!=v || hW!=w)
    return false;

    view = dev;
    ou = oU; ov = oV; ow = oW;
    return true;
}

void godunov_device::fetch(lexer *p, fdm *a, int ipol)
{
    if(!result_kept())
    return;

    // still: there is nothing to add
    if(nil)
    {
    kept = false;
    return;
    }

    const bool tm = cfd_device_clock::on();
    const double t0 = tm ? cfd_device_clock::now() : 0.0;

    // the kernels of the kept result were not waited for
    std::string err;
    if(!dev->sync(err))
    {
        if(p->mpirank==0)
        cout<<"N 60: "<<err<<" - the Godunov convection runs on the CPU from here on"<<endl;
        failed = true;
        kept = false;
        cpu = new godunov(p);
        cpu->consistent_set(cphi,cdt,cmid);
        cpu->lost_to(lost);
        if(kf!=nullptr)
        cpu->start(p,a,*kf,ipol,*kU,*kV,*kW);
        return;
    }

    buf.resize(size_t(ncell));
    dev->get(oOUT,buf.data(),ncell);

    if(ipol==1)
    ULOOP
    a->F(i,j,k) += buf[IJK];

    if(ipol==2)
    VLOOP
    a->G(i,j,k) += buf[IJK];

    if(ipol==3)
    WLOOP
    a->H(i,j,k) += buf[IJK];

    kept = false;

    if(tm)
    clock.get += cfd_device_clock::now()-t0;
}

void godunov_device::loop_bytes(lexer *p, int ipol)
{
    // the bytes of the loop: written when its flags have changed (a moving body, the bed)
    const int *flag = (ipol==1) ? p->flag1 : ((ipol==2) ? p->flag2 : ((ipol==3) ? p->flag3 : p->flag4));
    std::vector<int> &sf = sfl[ipol-1];

    if(!cfd_flags_same(sf,flag,size_t(ncell),sfgen[ipol-1]))
    {
    sf.assign(flag,flag+ncell);
    unsigned char *fb = dev->bytes() + bF[ipol-1];
    for(long n=0; n<ncell; ++n)
    fb[n] = flag[n]>0 ? 1 : 0;
    }
}

void godunov_device::still(lexer *p, field &f, int ipol, field &U, field &V, field &W)
{
    if(!keepres || !holding || ipol<1 || ipol>3 || p->j_dir==0)
    return;

    kept = false;

    if(dev==nullptr && !failed)
    build(p);

    if(failed)
    return;

    // the transported field is one of the velocities: arrays() has it there
    if(f.V!=(ipol==1 ? U.V : (ipol==2 ? V.V : W.V)))
    return;

    plex = p;

    if(!(held && hU==U.V && hV==V.V && hW==W.V))
    {
    dev->put(oU,U.V,ncell);
    dev->put(oV,V.V,ncell);
    dev->put(oW,W.V,ncell);
    held = true;
    hU = U.V; hV = V.V; hW = W.V;
    }

    loop_bytes(p,ipol);

    if(!nil)
    {
    buf.assign(size_t(ncell),0.0);
    dev->put(oOUT,buf.data(),ncell);
    nil = true;
    }

    kept = true;
}

void godunov_device::start(lexer *p, fdm *a, field &f, int ipol, field &U, field &V, field &W)
{
    if(ipol==2 && p->j_dir==0)
    return;

    if(ipol<1 || ipol>4)
    return;

    kept = nil = false;

    if(dev==nullptr && !failed)
    build(p);

    if(failed)
    {
    cpu->start(p,a,f,ipol,U,V,W);
    return;
    }

    const bool ydir = (p->j_dir==1);
    const bool n56 = (ipol<=3 && p->N56>0.0 && p->F30>0);

    // N 59 1, 2: the momentum carried with the mass flux (term_cons of godunov); hls: the face density
    // of the mass flux from the level set at the half step of its transport (N 59 2 with the level set
    // before that transport, consistent_set)
    const bool cons = (ipol<=3 && p->N59>0 && p->F30>0);
    const bool hls = cons && p->N59>=2 && cphi!=nullptr;

    plex = p;
    const bool tm = cfd_device_clock::on();
    const double t0 = tm ? cfd_device_clock::now() : 0.0;

    // the fields with their ghost cells, the flags of the loop; hold(): the velocities and the level
    // sets are those of the call before, and a transported field that is one of the velocities is
    // read where it is
    const bool reuse = holding && held && ipol<=3 && hU==U.V && hV==V.V && hW==W.V;

    long oFf = oF;
    if(f.V==U.V)
    oFf = oU;
    else if(f.V==V.V && ydir)
    oFf = oV;
    else if(f.V==W.V)
    oFf = oW;
    else
    dev->put(oF,f.V,ncell);

    // on the device already from the end of the step before: copied there, in front of the kernels below (the
    // solves write where they are)
    long from[3] = {0,0,0};
    const bool there = !reuse && ipol<=3 && dev->root()!=dev && dev->view_base()+oW+ncell<long(INT_MAX)
                       && idiff2_FS_device::mirror_take(p,U.V,V.V,W.V,dev->root(),from);

    if(!reuse)
    {
    if(!there)
    {
    dev->put(oU,U.V,ncell);
    if(ydir)
    dev->put(oV,V.V,ncell);
    dev->put(oW,W.V,ncell);
    }
    if(n56 || cons)
    if(!cfd_share::take(cfd_share::PHI,a->phi.V,dev,ncell,p->count,lPHI))
    {
    dev->put(oPHI,a->phi.V,ncell);
    lPHI = oPHI;

    // (one step per time step: the level set does not change before its transport)
    if(ipol<=3 && p->N40==5)
    cfd_share::give(cfd_share::PHI,a->phi.V,dev,oPHI,p->count);
    }
    if(cons && cphi!=nullptr)
    if(!cfd_share::take(cfd_share::PHIN,cphi->V,dev,ncell,p->count,lCPH))
    {
    dev->put(oCPH,cphi->V,ncell);
    lCPH = oCPH;

    if(p->N40==5)
    cfd_share::give(cfd_share::PHIN,cphi->V,dev,oCPH,p->count);
    }

    held = holding && ipol<=3;
    hU = U.V; hV = V.V; hW = W.V;
    }

    loop_bytes(p,ipol);

    cfd_host_par H;
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.ulast=p->ulast; H.vlast=p->vlast; H.wlast=p->wlast;
    H.jdir=p->j_dir; H.mg=marge; H.ipol=ipol;

    // the extended range: the control volumes of the loops and two layers around them
    H.i0=-2; H.ni=p->knox+4;
    H.j0=ydir ? -2 : 0; H.nj=ydir ? p->knoy+4 : 1;
    H.k0=-2; H.nk=p->knoz+4;

    H.n56=n56 ? 1 : 0;
    H.vn56=p->N56;
    H.hdt=0.5*p->dt;

    H.aF=int(oFf); H.aU=int(oU); H.aV=int(oV); H.aW=int(oW); H.aPHI=int(lPHI);
    H.aSX=int(oS);           H.aSY=int(oS+ncell);   H.aSZ=int(oS+2*ncell);
    H.aUC=int(oS+3*ncell);   H.aVC=int(oS+4*ncell); H.aWC=int(oS+5*ncell);
    H.aTX=int(oS+6*ncell);   H.aTY=int(oS+7*ncell); H.aTZ=int(oS+8*ncell);
    H.aOUT=int(oOUT);
    H.aDX=int(oD[0][ipol==1]); H.aWX=int(oWd[0][ipol==1]);
    H.aDY=int(oD[1][ipol==2]); H.aWY=int(oWd[1][ipol==2]);
    H.aDZ=int(oD[2][ipol==3]); H.aWZ=int(oWd[2][ipol==3]);
    H.bFLAG=int(bF[ipol-1]);

    if(cons)
    {
    H.hls=hls ? (cmid ? 2 : 1) : 0;
    H.aRF=int(oR);           H.aRX=int(oR+ncell);    H.aRY=int(oR+2*ncell);  H.aRZ=int(oR+3*ncell);
    H.aRTX=int(oR+4*ncell);  H.aRTY=int(oR+5*ncell); H.aRTZ=int(oR+6*ncell);
    H.aPHN=int(lPHI);
    H.aCPH=int(lCPH);
    H.aPH0=(cphi!=nullptr) ? int(lCPH) : int(lPHI);
    H.aNX=int(oN[0]); H.aNY=int(oN[1]); H.aNZ=int(oN[2]);
    H.aPX=int(oP[0]); H.aPY=int(oP[1]); H.aPZ=int(oP[2]);
    H.psirho=p->psi_rho;
    H.f45=p->F45;
    H.w1=p->W1;
    H.w3=p->W3;
    H.pi=PI;
    H.dtu=(cdt>0.0) ? cdt : p->dt;
    H.rmin=0.5*std::min(p->W1,p->W3);
    }

    const double t1 = tm ? cfd_device_clock::now() : 0.0;

    if(there)
    for(int c=0; c<3; ++c)
    if(c!=1 || ydir)
    {
    cfd_host_par K = H;
    K.ni = int(ncell);
    K.aXI = int(from[c]);
    K.aYO = int(dev->view_base() + (c==0 ? oU : (c==1 ? oV : oW)));
    dev->root()->launch(CFK_acopy,K);
    }

    dev->launch(CFK_gslope,H);

    if(cons)
    {
    dev->launch(CFK_grho,H);
    dev->launch(CFK_grslope,H);
    dev->launch(CFK_gtermc,H);
    }
    else
    dev->launch(CFK_gterm,H);

    // a result that stays on the device for the predictor (momentum_rk, idiff2_FS_device::predict) is
    // not waited for: its kernels queue in front of the predictor (cfd_device::nowait)
    const bool nowait = keepres && ipol<=3 && cfd_device::nowait();

    std::string err;
    if(!nowait && !dev->sync(err))
    {
        if(p->mpirank==0)
        cout<<"N 60: "<<err<<" - the Godunov convection runs on the CPU from here on"<<endl;
        failed = true;
        cpu = new godunov(p);
        cpu->consistent_set(cphi,cdt,cmid);
        cpu->lost_to(lost);
        cpu->start(p,a,f,ipol,U,V,W);
        return;
    }

    const double t2 = tm ? cfd_device_clock::now() : 0.0;

    // the result stays on the device for the predictor (momentum_rk, idiff2_FS_device::predict)
    if(keepres && ipol<=3)
    {
        kept = true;
        kf = &f; kU = &U; kV = &V; kW = &W;

        if(tm)
        {
        clock.put += t1-t0;
        clock.run += t2-t1;

        if(!holding)
        clock.step(p,"Godunov convection",dev);
        }

        return;
    }

    kept = false;

    buf.resize(size_t(ncell));
    dev->get(oOUT,buf.data(),ncell);

    if(ipol==1)
    ULOOP
    a->F(i,j,k) += buf[IJK];

    if(ipol==2)
    VLOOP
    a->G(i,j,k) += buf[IJK];

    if(ipol==3)
    WLOOP
    a->H(i,j,k) += buf[IJK];

    if(ipol==4)
    LOOP
    a->L(i,j,k) += buf[IJK];

    if(tm)
    {
    const double t3 = cfd_device_clock::now();
    clock.put += t1-t0;
    clock.run += t2-t1;
    clock.get += t3-t2;

    if(!holding)
    clock.step(p,"Godunov convection",dev);
    }
}
