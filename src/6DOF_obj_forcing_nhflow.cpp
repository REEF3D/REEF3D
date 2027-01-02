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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"6DOF_obj_nhflow.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"vrans_definitions.h"
#include"nhflow_bodyflux.h"
#include"nhflow_srchull.h"
#include<fstream>
#include<vector>
#include<cmath>
#include<cstdio>
#include"nhflow_bodyflux_fixed.h"
#include"6DOF_prof.h"

namespace
{
    // NHF_SRC_WALL=5, NHF_SRC_WALLU=4 (kernel -> srcwall_links): the flow outside continued into the held wall cells, the
    // normal velocity of the hull with the tangential velocity of the water at the probe point, in the field u - chi S of
    // the projection. wueon: 1 in the cells that have it. Index IJK, with ghost cells
    std::vector<double> wue1, wue2, wue3, wueon;
}

void sixdof_obj_nhflow::update_forcing_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, 
                             double *U, double *V, double *W, double *FX, double *FY, double *FZ, slice &WL, slice &fe, int iter)
{
    sixdof_prof::scope ps_(sixdof_prof::forcing);
    
    // ship module, hull_in_flow 0: the hull does not act on the water
    if(!hull_in_flow())
    return;
    
    // porous floating body: Darcy-Forchheimer resistance instead of rigid direct forcing
    if(p->X16==1)
    {
    update_forcing_nhflow_porous(p,d,pgc,U,V,W,FX,FY,FZ,WL,iter);
    return;
    }
    
    forcing_kernel_nhflow(p,d,pgc,U,V,W,FX,FY,FZ,WL,iter,false);
}

void sixdof_obj_nhflow::update_forcing_nhflow_wavemaker(lexer *p, fdm_nhf *d, ghostcell *pgc, 
                             double *U, double *V, double *W, double *FX, double *FY, double *FZ, slice &WL, slice &fe, int iter)
{
    sixdof_prof::scope ps_(sixdof_prof::forcing);
    
    // wavemaker (X 10 4): the same direct forcing (X 15 0/1/2) as the floating body, with the
    // paddle velocity of the stage as the target
    forcing_kernel_nhflow(p,d,pgc,U,V,W,FX,FY,FZ,WL,iter,true);
}

void sixdof_obj_nhflow::target_velocity(lexer *p, bool wavemaker, double &uf, double &vf, double &wf)
{
    // target velocity of the direct forcing at the cell (i,j,k)
    if(wavemaker)
    {
        uf = wm_u(p,p->pos_x(),p->pos_z());
        vf = 0.0;
        wf = 0.0;
        return;
    }
    
    uf = u_fb(0) + u_fb(4)*(p->pos_z() - c_(2)) - u_fb(5)*(p->pos_y() - c_(1));
    vf = u_fb(1) + u_fb(5)*(p->pos_x() - c_(0)) - u_fb(3)*(p->pos_z() - c_(2));
    wf = u_fb(2) + u_fb(3)*(p->pos_y() - c_(1)) - u_fb(4)*(p->pos_x() - c_(0));
}

void sixdof_obj_nhflow::forcing_kernel_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, 
                             double *U, double *V, double *W, double *FX, double *FY, double *FZ, slice &WL, int iter, bool wavemaker)
{
    // X 13 2: no body cells in the water columns, no direct forcing
    // X 15 8: the hull is a sharp thin body (blocked links), no direct forcing
    if(d->hull!=nullptr || d->hullbody!=nullptr)
    return;
    
    // EXPERIMENT NHF_SRC (nhflow_srchull.h): the hull as mass sources, q = (1 + k1) Us d(chi)/dx, no forcing
    if(nhflow_srchull::active() && !wavemaker)
    {
        // NHF_LOAD_D: acceleration of the hull over the time step, for the layer term of the loads (force_calc_stl)
        static const bool lacc = getenv("NHF_LOAD_D")!=nullptr && atof(getenv("NHF_LOAD_D"))>0.0;
        
        if(lacc && p->X15!=11 && iter==0 && p->simtime!=tfd_)
        {
            if(tfd_>=0.0 && p->simtime>tfd_)
            afd_ = (u_fb - ufd_)/(p->simtime - tfd_);
            
            ufd_ = u_fb;
            tfd_ = p->simtime;
        }
        
        const int nn = p->imax*p->jmax*(p->kmax+2);
        
        if(int(nhflow_srchull::q.size())!=nn)
        nhflow_srchull::q.assign(nn,0.0);

        // NHF_SRC_PHELD=1: the cells held in all three components, marked for the pressure projection (nhflow_srchull.h)
        static const bool pheld = nhflow_srchull::pheld();
        std::vector<double> &hd = nhflow_srchull::held;

        if(pheld && int(hd.size())!=nn)
        hd.assign(nn,0.0);

        // NHF_SRC_WALLM: the slip part of the wall cells, collected below for the mass balance (nhflow_srchull.h)
        static const int wallm = nhflow_srchull::wallm();

        if(wallm>0)
        for(std::vector<double> *a : {&nhflow_srchull::sw1,&nhflow_srchull::sw2,&nhflow_srchull::sm1,&nhflow_srchull::sm2,&nhflow_srchull::sl1,
                                      &nhflow_srchull::sl2,&nhflow_srchull::sr1,&nhflow_srchull::sr2,&nhflow_srchull::sh,&nhflow_srchull::sb})
        a->assign(nn,0.0);

        const double Us = nhflow_srchull::stream() - u_fb(0);
        const double fk = 1.0 + nhflow_srchull::k1();
        double Fx=0.0, Qp=0.0, Qn=0.0, Ffx=0.0, Ffz=0.0, Fqz=0.0;
        int nwc=0, nfc=0, nws=0;
        // budget in z and about the y axis through the origin of the body (NHF_SRC_MOVE): moment of the forcing, momentum
        // and volume of the forced cells at their target velocity, momentum of the source water
        double bz[8]={0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0};
        
        // NHF_SRC_FB = 1: feedback strength, 2: without the vertical term w d(chi)/dz; updated once per time step
        const bool fbk = nhflow_srchull::feedback()>0 && (iter==0 || nhflow_srchull::feedback()>=10);
        const double fbz = (nhflow_srchull::feedback()%10==2) ? 0.0 : 1.0;
        bool keep = nhflow_srchull::feedback()>0 && !fbk;
        static const double fbw = getenv("NHF_SRC_FBW")!=nullptr ? atof(getenv("NHF_SRC_FBW")) : 0.1;
        static const double wlf = getenv("NHF_SRC_WL")!=nullptr ? atof(getenv("NHF_SRC_WL")) : 0.0;
        static const bool nometric = getenv("NHF_SRC_NOMETRIC")!=nullptr && atoi(getenv("NHF_SRC_NOMETRIC"))>0;
        
        // NHF_SRC_RAMP = T [s]: the sources grow smoothly from 0 to their strength over the first T seconds. With the
        // transparent interior (cells inside forced to the stream) the hull then appears gradually out of the undisturbed
        // stream instead of at once: no impulsive start, much weaker sloshing of the tank (period 4 s in the Wigley tank)
        static const double tramp = getenv("NHF_SRC_RAMP")!=nullptr ? atof(getenv("NHF_SRC_RAMP")) : 0.0;
        const double ramp = (tramp>0.0 && p->simtime<tramp) ? 0.5*(1.0 - cos(PI*p->simtime/tramp)) : 1.0;
        static bool first = true;
        
        // NHF_SRC_STL = file: the sources from the hull geometry instead of the level set (Cases/WIGLEY/srcpts.py).
        // Lines "x y z a type": type 0 a hull facet, a = -n_x dA [m^2], source Us a in the cell that holds the point,
        // if the point is below the free surface of the column; type 1 a piece of the water line, a = n_x^3 dl/|n_h|
        // [m], source (Us^3/g) a in the top layer (the water line term, factor NHF_SRC_WL). Bilinear in x and y over
        // the four nearest columns; uniform Cartesian grid, fixed body. The smoothed level set of a thin stem gives
        // the wrong normal there, and the sources of the level set converge slowly (Wigley, Cases/WIGLEY).
        static const char *ptsfile = getenv("NHF_SRC_STL");
        static const bool totop = getenv("NHF_SRC_TOP")!=nullptr && atoi(getenv("NHF_SRC_TOP"))>0;
        
        if(ptsfile!=nullptr)
        {
            static std::vector<double> px,py,pz,pa;
            static std::vector<int> pt;
            static bool read = false;
            
            if(!read)
            {
                read = true;
                std::ifstream in(ptsfile);
                double a0,a1,a2,a3; int a4;
                
                while(in>>a0>>a1>>a2>>a3>>a4)
                {px.push_back(a0); py.push_back(a1); pz.push_back(a2); pa.push_back(a3); pt.push_back(a4);}
                
                if(p->mpirank==0)
                cout<<"NHF_SRC_STL: "<<px.size()<<" source points from "<<ptsfile<<endl;
            }
            
            LOOP
            nhflow_srchull::q[IJK] = 0.0;
            
            const double dxu = p->DXN[0+marge];
            const double dyu = p->DYN[0+marge];
            const double g = fabs(p->W22);
            
            for(size_t n=0;n<px.size();++n)
            {
                const double fx = (px[n] - p->XP[0+marge])/dxu;
                const double fy = (p->j_dir==0) ? 0.0 : (py[n] - p->YP[0+marge])/dyu;
                const int i0 = int(floor(fx));
                const int j0 = int(floor(fy));
                
                if(i0<-1 || i0>=p->knox || j0<-1 || j0>=p->knoy)
                continue;
                
                const double m = (pt[n]==0) ? fk*Us*pa[n] : wlf*fk*(Us*Us*Us/g)*pa[n];
                
                if(m==0.0)
                continue;
                
                for(int qi=0;qi<2;++qi)
                for(int qj=0;qj<((p->j_dir==0)?1:2);++qj)
                {
                    i = i0 + qi;
                    j = j0 + qj;
                    
                    if(i<0 || i>=p->knox || j<0 || j>=p->knoy)
                    continue;
                    
                    if(p->wet[IJ]!=1)
                    continue;
                    
                    const double w = (qi==0 ? 1.0-(fx-i0) : fx-i0)*((p->j_dir==0) ? 1.0 : (qj==0 ? 1.0-(fy-j0) : fy-j0));
                    
                    if(pt[n]==1)
                    k = p->knoz-1;
                    else
                    {
                        const double sg = (pz[n] - d->bed(i,j))/WL(i,j);
                        
                        // NHF_SRC_TOP=1: a facet above the free surface of the column (a wave trough at the hull) keeps
                        // its source, in the top layer; with the facets up to the still water line only (srcpts.py
                        // still) the sources then always sum to zero, as in the linear theory. Without it the wetted
                        // facets only: the bow wave wets freeboard facets, a trough dries facets, and the sources
                        // of -Us n_x no longer sum to zero (Wigley Fr 0.267: + 0.111 / - 0.103 m^3/s)
                        if(sg<p->ZN[0+marge])
                        continue;
                        
                        if(sg>=p->ZN[p->knoz+marge] && !totop)
                        continue;
                        
                        for(k=0;k<p->knoz-1;++k)
                        if(sg<p->ZN[KP1])
                        break;
                    }
                    
                    nhflow_srchull::q[IJK] += w*m/(p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j));
                }
            }
            
            keep = true;
        }
        
        // NHF_SRC_FORCE=1: transparent interior. The cells of the hull are forced to the undisturbed stream (NHF_SRC, 0, 0)
        // with the weight chi, instead of to the body velocity. The source sheet jumps the normal velocity by
        // sigma = -Us n_x, the water inside moves with the stream, u_n = Us n_x, so the water outside has u_n = 0:
        // no flow through the hull, by mass conservation, for any hull shape (no k1). Discretely: the blended field
        // u = u_e + chi (Us e_x - u_e) has div u = Us d(chi)/dx - u_e.grad(chi) = q exactly when u_e is tangent to
        // the hull. The velocity is continuous across the hull up to the perturbation of the stream (a no-slip body
        // has the jump Us there, and the reconstruction turns it into a numerical boundary layer and a wake).
        // NHF_SRC_FORCE=2: only the cells inside the source band (FB < -psi) are forced, fully. With the weight chi (1) the
        // direct forcing of every stage pins the whole band to the stream after a few steps, the sources then sit in
        // cells that cannot diverge, and the wake is back (2D ellipse: C_Dw 0.35, plain sources 0.00).
        static const int tfmode = getenv("NHF_SRC_FORCE")!=nullptr ? atoi(getenv("NHF_SRC_FORCE")) : 0;
        static const bool tforce = tfmode>0;
        
        // NHF_SRC_ANISO=1: the half width of the band from the grid spacing normal to the hull, psi = A 526 (|n_x| dx + |n_y| dy)
        // (weighted with the horizontal part of the normal; A 526 (dx + dy)/2 where the hull faces down), instead of
        // A 526 (dx + dy)/2 everywhere. On a grid stretched to the centre line (dy << dx) the sides of the hull are then as
        // sharp as dy allows. chi is one field, chi(x) = H(-FB(x)/psi(x)), for the sources and the forcing.
        // NHF_SRC_ANISO=2: also with the vertical part of the normal and the thickness of the layer,
        // psi = A 526 (|n_x| dx + |n_y| dy + |n_z| dz). With psi from dx, dy only the band below the hull (and above and below
        // a submerged body) is thinner than one layer wherever the layers are thicker than the horizontal cells (Wigley
        // L/112: psi 0.039 m, layers of 0.06-0.08 m at the keel): the forced cells (FB < -psi) then touch the cells of the
        // sources, which cannot diverge (as with NHF_SRC_FORCE=1). The 2D tests have square cells.
        static const int anisomode = getenv("NHF_SRC_ANISO")!=nullptr ? atoi(getenv("NHF_SRC_ANISO")) : 0;
        static const bool aniso = anisomode>0;
        
        auto IDX = [&](int ii, int jj, int kk)
        {
            return (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin;
        };
        
        // NHF_SRC_PSI = psi [m]: the same band half width everywhere, for grids refined to the hull. The band of the cell
        // size (A 526 (dx + dy)/2, and the NHF_SRC_ANISO variants) changes from cell to cell on a stretched grid; the
        // surfaces chi = const are then not parallel to the hull, and the water outside is held tangent to those surfaces,
        // not to the hull (the "sources" of a changing band width, NHF_SRC_ANISO=2). Choose psi >= 2 cells normal to the
        // hull (2 dy at the sides, 2 dz at the bottom) and small against the half beam.
        static const double psifix = getenv("NHF_SRC_PSI")!=nullptr ? atof(getenv("NHF_SRC_PSI")) : 0.0;
        
        auto psiAt = [&](int ii, int jj, int kk)
        {
            if(psifix>0.0)
            return psifix;
            
            const double piso = (p->j_dir==0) ? p->A526*p->DXN[ii+marge] : p->A526*0.5*(p->DXN[ii+marge] + p->DYN[jj+marge]);
            
            if(!aniso)
            return piso;
            
            const int kp = MIN(kk+1,p->knoz-1);
            const int km = MAX(kk-1,0);
            const double gx = (d->FB[IDX(ii+1,jj,kk)] - d->FB[IDX(ii-1,jj,kk)])/(p->DXP[ii+marge] + p->DXP[ii-1+marge]);
            const double gy = (p->j_dir==0) ? 0.0 : (d->FB[IDX(ii,jj+1,kk)] - d->FB[IDX(ii,jj-1,kk)])/(p->DYP[jj+marge] + p->DYP[jj-1+marge]);
            const double gz = (kp>km) ? (d->FB[IDX(ii,jj,kp)] - d->FB[IDX(ii,jj,km)])/((p->ZP[kp+marge] - p->ZP[km+marge])*WL(ii,jj)) : 0.0;
            const double gh = sqrt(gx*gx + gy*gy);
            const double g2 = gh*gh + gz*gz;
            
            if(anisomode>=2)
            return (g2<1.0e-20) ? piso : p->A526*(fabs(gx)*p->DXN[ii+marge] + fabs(gy)*p->DYN[jj+marge] + fabs(gz)*p->DZN[kk+marge]*WL(ii,jj))/sqrt(g2);
            
            if(g2<1.0e-20 || gh<1.0e-10)
            return piso;
            
            const double ph = p->A526*(fabs(gx)*p->DXN[ii+marge] + fabs(gy)*p->DYN[jj+marge])/gh;
            const double w = gh*gh/g2;
            
            return w*ph + (1.0-w)*piso;
        };
        
        auto chiAt = [&](int ii, int jj, int kk)
        {
            const double ps = psiAt(ii,jj,kk);
            const double fbv = -d->FB[IDX(ii,jj,kk)];
            
            return fbv>ps ? 1.0 : (fbv<-ps ? 0.0 : 0.5*(1.0 + fbv/ps + (1.0/PI)*sin(PI*fbv/ps)));
        };
        
        // NHF_SRC_ANISO=3: as 2, but d(chi)/dx of the sources with the band width of the cell itself for its neighbours.
        // chi = H(-FB/psi(x)) with psi changing along the hull (normal, layer thickness, water depth) has a second part
        // in its derivative, -H' FB d(1/psi)/dx: sources of opposite sign on the two sides of the hull surface that are no
        // part of U n_x. They grow with A 526 (submerged Wigley double body, NHF_SRC_ANISO=2: C_wp 0.199 / 0.281 / 0.375e-3
        // for A 526 1.1 / 1.6 / 2.1, plain sources without any forcing 0.234, linear theory 0.30).
        auto chiP = [&](int ii, int jj, int kk, double ps)
        {
            const double fbv = -d->FB[IDX(ii,jj,kk)];
            
            return fbv>ps ? 1.0 : (fbv<-ps ? 0.0 : 0.5*(1.0 + fbv/ps + (1.0/PI)*sin(PI*fbv/ps)));
        };
        
        // NOT WORKING YET (19 Nov 2026, 2D tests Cases/forcing_tests mr_ellipse, mr_cyl): unstable with the full update;
        // relaxed (NHF_SRC_MREL 0.1-0.3) it runs, but the ellipse then leaks (speed over the crest 1.00 U, exact 1.23)
        // and the wave of the cylinder is unsteady and wrong. The divergence of the ghost field is not taken out of the
        // pressure projection (the sources of the other modes do that); kept as a starting point only.
        // NHF_SRC_FORCE=3: mirror hull, no sources. The cells inside the hull (FB < 0) are ghost cells of a free-slip
        // wall: the velocity at a probe point outside, X = X_cell + (d + d_p) n (d the distance of the cell to the hull,
        // d_p = max(d, NHF_SRC_PROBE cells), n the outward normal of the level set), is extended into the cell with its
        // tangential part unchanged and its normal part linear through zero at the hull:
        //      V = u_p - (1 + d/d_p) (u_p.n) n
        // The velocity is then continuous across the hull, with no flow through it by symmetry: no source band with
        // its jump U n_x of the normal velocity (which the HLL flux turns into a numerical boundary layer: the stern
        // wave system of the Wigley hull is then only 20-50 % effective and the hump of the wave resistance is 30-40 %
        // too low). Cells deeper than NHF_SRC_MDEPTH cells (default 2.6) get the stream. Fixed hull. With
        // NHF_SRC_WATER=1 (the ghost cells are water for the fluxes) and X 13 1 (level of the pierced columns).
        if(tfmode==3)
        {
            static const double mdepth = getenv("NHF_SRC_MDEPTH")!=nullptr ? atof(getenv("NHF_SRC_MDEPTH")) : 2.6;
            static const double mprobe = getenv("NHF_SRC_PROBE")!=nullptr ? atof(getenv("NHF_SRC_PROBE")) : 1.5;
            static const double mrel = getenv("NHF_SRC_MREL")!=nullptr ? atof(getenv("NHF_SRC_MREL")) : 0.3;
            
            pgc->start4V(p,U,10);
            pgc->start4V(p,V,11);
            pgc->start4V(p,W,12);
            
            auto zcc = [&](int ii, int jj, int kk)
            {
                return p->ZP[kk+marge]*WL(ii,jj) + d->bed(ii,jj);
            };
            
            // value of F at the height zq in the column (ii,jj): linear between the cell centres, constant beyond them
            auto colval = [&](double *F, int ii, int jj, double zq)
            {
                int k0 = 0;
                
                while(k0<p->knoz-2 && zcc(ii,jj,k0+1)<zq)
                ++k0;
                
                const double z0 = zcc(ii,jj,k0);
                const double z1 = zcc(ii,jj,k0+1);
                const double wz = (z1>z0) ? MIN(MAX((zq-z0)/(z1-z0),0.0),1.0) : 0.0;
                
                return (1.0-wz)*F[IDX(ii,jj,k0)] + wz*F[IDX(ii,jj,k0+1)];
            };
            
            double Ffx3=0.0;
            
            LOOP
            {
                nhflow_srchull::q[IJK] = 0.0;
                
                const double fb = d->FB[IJK];
                
                if(fb>=0.0 || p->wet[IJ]!=1)
                continue;
                
                d->FHB[IJK] = 1.0;
                
                const double dl = (p->j_dir==0) ? p->DXN[IP] : 0.5*(p->DXN[IP] + p->DYN[JP]);
                const double dist = -fb;
                
                double ut = fk*nhflow_srchull::stream();
                double vt = 0.0;
                double wt = 0.0;
                
                if(dist<mdepth*dl)
                {
                    const double dfs = (d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);
                    double gx = (d->FB[Ip1JK] - d->FB[Im1JK])/(p->DXP[IP] + p->DXP[IM1]) + 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*dfs;
                    double gy = (p->j_dir==0) ? 0.0 : (d->FB[IJp1K] - d->FB[IJm1K])/(p->DYP[JP] + p->DYP[JM1]) + 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*dfs;
                    double gz = dfs/WL(i,j);
                    const double gn = sqrt(gx*gx + gy*gy + gz*gz);
                    
                    if(gn>1.0e-10)
                    {
                        gx /= gn; gy /= gn; gz /= gn;
                        
                        const double dp = MAX(dist,mprobe*dl);
                        const double xq = p->XP[IP] + (dist+dp)*gx;
                        const double yq = p->YP[JP] + (dist+dp)*gy;
                        const double zq = zcc(i,j,k) + (dist+dp)*gz;
                        
                        int i0 = i;
                        while(i0<i+6 && p->XP[i0+1+marge]<=xq) ++i0;
                        while(i0>i-6 && p->XP[i0+marge]>xq) --i0;
                        
                        int j0 = j;
                        if(p->j_dir==1)
                        {
                        while(j0<j+6 && p->YP[j0+1+marge]<=yq) ++j0;
                        while(j0>j-6 && p->YP[j0+marge]>yq) --j0;
                        }
                        
                        const bool ok = i0>=-2 && i0+1<=p->knox+1 && (p->j_dir==0 || (j0>=-2 && j0+1<=p->knoy+1));
                        
                        if(ok)
                        {
                            const double wx = MIN(MAX((xq - p->XP[i0+marge])/(p->XP[i0+1+marge] - p->XP[i0+marge]),0.0),1.0);
                            const double wy = (p->j_dir==0) ? 0.0 : MIN(MAX((yq - p->YP[j0+marge])/(p->YP[j0+1+marge] - p->YP[j0+marge]),0.0),1.0);
                            
                            auto at = [&](double *F)
                            {
                                double v = (1.0-wx)*(1.0-wy)*colval(F,i0,j0,zq) + wx*(1.0-wy)*colval(F,i0+1,j0,zq);
                                
                                if(p->j_dir==1)
                                v += (1.0-wx)*wy*colval(F,i0,j0+1,zq) + wx*wy*colval(F,i0+1,j0+1,zq);
                                
                                return v;
                            };
                            
                            const double up = at(U);
                            const double vp = at(V);
                            const double wp = at(W);
                            const double un = up*gx + vp*gy + wp*gz;
                            const double fac = 1.0 + dist/dp;
                            
                            ut = up - fac*un*gx;
                            vt = vp - fac*un*gy;
                            wt = wp - fac*un*gz;
                        }
                    }
                }
                
                // the ghost values depend on the flow, the flow (through the pressure projection) on the ghost values:
                // the full update every stage is unstable (first test, 2D ellipse and cylinder: velocities of 100 m/s
                // after 0.3 s); relaxed by NHF_SRC_MREL (default 0.3)
                FX[IJK] += mrel*(ut - U[IJK])/(alpha[iter]*p->dt);
                FY[IJK] += mrel*(vt - V[IJK])/(alpha[iter]*p->dt);
                FZ[IJK] += mrel*(wt - W[IJK])/(alpha[iter]*p->dt);
                
                Ffx3 += p->W1*(ut - U[IJK])/(alpha[iter]*p->dt)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);
            }
            
            return;
        }
        
        // NHF_SRC_VMATCH=1: the stream inside the hull follows the outer flow. With a uniform stream inside, the water
        // beside the hull (faster amidships, slower at the ends, +-10 % under the waves of the hull itself) slips along
        // it, and the mixing in the band is a numerical boundary layer: a wake of 10 N behind the Wigley hull, five
        // times its wave resistance. No flow through the hull holds for ANY velocity field V inside, with the sources
        // q = div(chi V) (blended field u = u_e + chi (V - u_e), div u = div(chi V) when u_e is tangent). Here
        // V = (V_x(x, layer), 0, 0), V_x the mean x-velocity of the water in the shell 1.5 psi < FB < 3 psi of the same
        // station and sigma layer (2D: of the station), relaxed in time (NHF_SRC_VREL per step, default 0.02) and
        // smoothed over three stations; q = d(chi V_x)/dx at constant z, of which chi dV_x/dx are sources inside.
        static const int vmode = getenv("NHF_SRC_VMATCH")!=nullptr ? atoi(getenv("NHF_SRC_VMATCH")) : 0;
        static const bool vmatch = vmode==1;
        
        // NOT WORKING YET (19 Nov 2026, 2D tests Cases/forcing_tests v2_ellipse, v2_cyl): stable for the ellipse but with a
        // wake (u_min/U 0.86-0.92, uniform stream inside: 0.95-0.98); for the cylinder no proper flow around it (speed
        // over the crest 1.26 U, wave 1.3 mm instead of 11.7) and bursts of 30 U. The forcing inside is 1000 times larger
        // than with the uniform stream: the divergence of V as the pressure projection takes it (node based) is not the
        // q = div(chi V) of the central differences here, where V is not smooth (jump to the stream at NHF_SRC_MDEPTH,
        // medial axis). Kept as a starting point only.
        // NHF_SRC_VMATCH=2: the field inside is the tangential extension of the outer flow. For every cell of the hull and
        // of the band (FB < psi) the velocity u_p at the probe point on its normal, at the distance d_p = NHF_SRC_PROBE
        // cells (1.5) outside the hull, gives the target
        //      V = u_p - (1 + d/d_p) (u_p.n) n          (d = -FB: > 0 inside, < 0 in the outer half of the band)
        // tangential part as at the probe, normal part linear through zero AT the hull. V is relaxed in time (NHF_SRC_VREL
        // per step), the cells inside the band (FB < -psi) are forced to V, and the sources are q = div(chi V) at
        // constant z, so that the pressure projection takes the field inside as it is and the blended-field argument
        // (no flow through the hull for any V) holds. V is nearly tangent to the hull: q is small (chi div V), there
        // is no band of sources with a jump U n_x of the normal velocity. Cells deeper than NHF_SRC_MDEPTH cells (2.6)
        // and cells where the level set has no clear normal (|grad FB| < 0.7: thin ends) keep the stream (U,0,0): there
        // q = U d(chi)/dx as before. Fixed hull.
        static const bool vmir = vmode==2;
        static std::vector<double> VM1,VM2,VM3;
        static std::vector<double> THW;                // NHF_SRC_THIN: weight of the forcing in x and z, centre cells of the rows without a core
        static const double mdepth2 = getenv("NHF_SRC_MDEPTH")!=nullptr ? atof(getenv("NHF_SRC_MDEPTH")) : 2.6;
        static const double mprobe2 = getenv("NHF_SRC_PROBE")!=nullptr ? atof(getenv("NHF_SRC_PROBE")) : 1.5;
        static const double vrel = getenv("NHF_SRC_VREL")!=nullptr ? atof(getenv("NHF_SRC_VREL")) : 0.02;
        static std::vector<double> Vst;
        static long vstep = -1;
        static int vcall = 0;
        const int nxg = p->gknox;
        const int nzl = p->knoz;
        
        if(vmatch)
        {
            if(int(Vst.size())!=nxg*nzl)
            Vst.assign(nxg*nzl,fk*nhflow_srchull::stream());
            
            if(long(p->count)!=vstep)
            {
            vstep = long(p->count);
            vcall = 0;
            }
            
            ++vcall;
            
            // second call of the step: the reforcing of the first stage, velocities after the pressure projection
            if(vcall==2)
            {
                std::vector<double> acc(2*nxg*nzl,0.0);
                
                LOOP
                if(p->wet[IJ]==1)
                {
                    const double ps = psiAt(i,j,k);
                    const double fb = d->FB[IJK];
                    
                    if(fb>1.5*ps && fb<3.0*ps)
                    {
                    const int n = (i+p->origin_i)*nzl + k;
                    const double w = p->DYN[JP]*p->DZN[KP]*WL(i,j);
                    acc[2*n] += w*U[IJK];
                    acc[2*n+1] += w;
                    }
                }
                
                pgc->globalsum(acc.data(),2*nxg*nzl);
                
                std::vector<double> tg(nxg*nzl,fk*nhflow_srchull::stream());
                
                for(int ig=0; ig<nxg; ++ig)
                {
                    if(p->j_dir==0)
                    {
                        double sa=0.0, sw=0.0;
                        for(int kk=0; kk<nzl; ++kk)
                        {sa += acc[2*(ig*nzl+kk)]; sw += acc[2*(ig*nzl+kk)+1];}
                        
                        if(sw>0.0)
                        for(int kk=0; kk<nzl; ++kk)
                        tg[ig*nzl+kk] = sa/sw;
                    }
                    
                    else
                    for(int kk=0; kk<nzl; ++kk)
                    if(acc[2*(ig*nzl+kk)+1]>0.0)
                    tg[ig*nzl+kk] = acc[2*(ig*nzl+kk)]/acc[2*(ig*nzl+kk)+1];
                }
                
                const double vlo = 0.5*fk*fabs(nhflow_srchull::stream());
                const double vhi = 1.5*fk*fabs(nhflow_srchull::stream());
                
                for(int ig=0; ig<nxg; ++ig)
                for(int kk=0; kk<nzl; ++kk)
                {
                    const int im = MAX(ig-1,0);
                    const int ip = MIN(ig+1,nxg-1);
                    double t = 0.25*tg[im*nzl+kk] + 0.5*tg[ig*nzl+kk] + 0.25*tg[ip*nzl+kk];
                    t = (nhflow_srchull::stream()>=0.0) ? MIN(MAX(t,vlo),vhi) : MAX(MIN(t,-vlo),-vhi);
                    Vst[ig*nzl+kk] += vrel*(t - Vst[ig*nzl+kk]);
                }
            }
        }
        
        if(vmir)
        {
            const int nn3 = p->imax*p->jmax*(p->kmax+2);
            
            if(int(VM1.size())!=nn3)
            {
            VM1.assign(nn3,fk*nhflow_srchull::stream());
            VM2.assign(nn3,0.0);
            VM3.assign(nn3,0.0);
            }
            
            static long vstep2 = -1;
            static int vcall2 = 0;
            
            if(long(p->count)!=vstep2)
            {
            vstep2 = long(p->count);
            vcall2 = 0;
            }
            
            ++vcall2;
            
            if(vcall2==2)
            {
                pgc->start4V(p,U,10);
                pgc->start4V(p,V,11);
                pgc->start4V(p,W,12);
                
                auto zcc = [&](int ii, int jj, int kk)
                {
                    return p->ZP[kk+marge]*WL(ii,jj) + d->bed(ii,jj);
                };
                
                auto colval = [&](double *F, int ii, int jj, double zq)
                {
                    int k0 = 0;
                    
                    while(k0<p->knoz-2 && zcc(ii,jj,k0+1)<zq)
                    ++k0;
                    
                    const double z0 = zcc(ii,jj,k0);
                    const double z1 = zcc(ii,jj,k0+1);
                    const double wz = (z1>z0) ? MIN(MAX((zq-z0)/(z1-z0),0.0),1.0) : 0.0;
                    
                    return (1.0-wz)*F[IDX(ii,jj,k0)] + wz*F[IDX(ii,jj,k0+1)];
                };
                
                LOOP
                {
                    const double ps = psiAt(i,j,k);
                    const double fb = d->FB[IJK];
                    
                    double t1 = fk*nhflow_srchull::stream();
                    double t2 = 0.0;
                    double t3 = 0.0;
                    
                    if(fb<1.2*ps && p->wet[IJ]==1)
                    {
                        const double dl = (p->j_dir==0) ? p->DXN[IP] : 0.5*(p->DXN[IP] + p->DYN[JP]);
                        const double dist = -fb;
                        
                        if(dist<mdepth2*dl)
                        {
                            const int kp = MIN(k+1,p->knoz-1);
                            const int km = MAX(k-1,0);
                            const double dfs = (kp>km) ? (d->FB[IDX(i,j,kp)] - d->FB[IDX(i,j,km)])/(p->ZP[kp+marge] - p->ZP[km+marge]) : 0.0;
                            double gx = (d->FB[Ip1JK] - d->FB[Im1JK])/(p->DXP[IP] + p->DXP[IM1]) + 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*dfs;
                            double gy = (p->j_dir==0) ? 0.0 : (d->FB[IJp1K] - d->FB[IJm1K])/(p->DYP[JP] + p->DYP[JM1]) + 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*dfs;
                            double gz = dfs/WL(i,j);
                            const double gn = sqrt(gx*gx + gy*gy + gz*gz);
                            
                            if(gn>0.7)
                            {
                                gx /= gn; gy /= gn; gz /= gn;
                                
                                const double dp = mprobe2*dl;
                                const double xq = p->XP[IP] + (dist+dp)*gx;
                                const double yq = p->YP[JP] + (dist+dp)*gy;
                                const double zq = zcc(i,j,k) + (dist+dp)*gz;
                                
                                int i0 = i;
                                while(i0<i+6 && p->XP[i0+1+marge]<=xq) ++i0;
                                while(i0>i-6 && p->XP[i0+marge]>xq) --i0;
                                
                                int j0 = j;
                                if(p->j_dir==1)
                                {
                                while(j0<j+6 && p->YP[j0+1+marge]<=yq) ++j0;
                                while(j0>j-6 && p->YP[j0+marge]>yq) --j0;
                                }
                                
                                const bool ok = i0>=-2 && i0+1<=p->knox+1 && (p->j_dir==0 || (j0>=-2 && j0+1<=p->knoy+1));
                                
                                if(ok)
                                {
                                    const double wx = MIN(MAX((xq - p->XP[i0+marge])/(p->XP[i0+1+marge] - p->XP[i0+marge]),0.0),1.0);
                                    const double wy = (p->j_dir==0) ? 0.0 : MIN(MAX((yq - p->YP[j0+marge])/(p->YP[j0+1+marge] - p->YP[j0+marge]),0.0),1.0);
                                    
                                    auto at = [&](double *F)
                                    {
                                        double v = (1.0-wx)*(1.0-wy)*colval(F,i0,j0,zq) + wx*(1.0-wy)*colval(F,i0+1,j0,zq);
                                        
                                        if(p->j_dir==1)
                                        v += (1.0-wx)*wy*colval(F,i0,j0+1,zq) + wx*wy*colval(F,i0+1,j0+1,zq);
                                        
                                        return v;
                                    };
                                    
                                    // the probe must lie in the water (thin ends, concave corners)
                                    if(at(d->FB)>0.5*dp)
                                    {
                                    const double up = at(U);
                                    const double vp = at(V);
                                    const double wp = at(W);
                                    const double un = up*gx + vp*gy + wp*gz;
                                    const double fac = 1.0 + dist/dp;
                                    
                                    t1 = up - fac*un*gx;
                                    t2 = vp - fac*un*gy;
                                    t3 = wp - fac*un*gz;
                                    }
                                }
                            }
                        }
                    }
                    
                    VM1[IJK] += vrel*(t1 - VM1[IJK]);
                    VM2[IJK] += vrel*(t2 - VM2[IJK]);
                    VM3[IJK] += vrel*(t3 - VM3[IJK]);
                }
                
                pgc->start4V(p,VM1.data(),1);
                pgc->start4V(p,VM2.data(),1);
                pgc->start4V(p,VM3.data(),1);
            }
        }
        
        // NHF_SRC_VMATCH=3: tangent stream. The field inside the hull is the stream spread over the local beam,
        //      V = Us (1, eta b_x + c_x, 0),   eta = (y - c)/b,
        // b(x,z) the half beam and c(x,z) the centre of the hull in the row of cells (x, layer) (in 2D: the half height and
        // the centre in the column, V = Us (1, 0, eta b_x + c_x)). V is tangent to the hull, V.n = 0 at eta = +-1: the
        // sources q = div(chi V) = chi Us b_x/b + V.grad(chi) are spread over the beam (in every row 2 Us b_x, the thin-ship
        // strength) and the band holds none: the normal velocity is continuous across the hull, 0 on both sides. With
        // the uniform stream (NHF_SRC_FORCE=2 alone) it jumps by Us n_x over the two cells of the band, and what the
        // flux scheme dissipates there is taken from the water that moves along the hull (loss of head at the hull,
        // 30-45 % of the wave energy missing; Cases/NOTES_gece_2026-11-19.md).
        // Rows that the hull crosses more than once (and rows next to such rows only) keep the uniform stream: there
        // q = Us d(chi)/dx as before. b not below NHF_SRC_TBMIN cells (0.5), |V_y| <= NHF_SRC_TVMAX Us (1.0). Fixed hull.
        // The pressure projection takes the difference u - chi V (nhflow_srchull::cv1..3, nhflow_pjm::rhs): it is free of
        // divergence in the discrete form of the projection itself, and 0 where the cells are forced.
        static const bool vtan = vmode==3;

        // NHF_SRC_MOVE=1 (with NHF_SRC_VMATCH=3 and NHF_SRC_VFLUX=1; experiment, 2 Dec 2026; forced heave of the Wigley hull: added mass too low, see NHF_SRC_MOVE=2 below):
        // the hull moves (heave, pitch, ... free or prescribed). Until now the stream inside and the sources are those of a
        // hull at rest at its present position: the water outside has u_e.n = 0 at the hull, the hull displaces no water
        // when it moves, and there is no added mass and no radiation damping (the free sinkage and trim of the steady
        // runs come out because the loads are hydrostatic there). With the velocity u_b of the hull (rigid body, at the
        // cell) the water outside needs u_e.n = u_b.n. For any field F the cells inside are forced to, the sources
        //      q = div(chi S),   S = F - u_b
        // give that (div u = chi div F + (F - u_e).grad(chi) with u = u_e + chi (F - u_e), and div u_b = 0). Here
        //      F = V + (u_b1, u_b2, u_b3 (1 - zr) + (u_b1 eta_x + u_b2 eta_y) zr),      zr = (z - z_b)/d
        // with the tangent stream V of the hull at rest (its speed relative to the surge of the hull) and z_b, d the hull
        // bottom and the depth of the stream of the column (NHF_SRC_VFLUX): at the hull bottom F.n = u_b.n, the normal
        // velocity is continuous across the hull as with the stream alone, and at the water level inside the hull F stays
        // tangent to the level: the level inside does not go up and down with the hull (the loads take the hydrostatic
        // pressure from it). S = V + (0, 0, (u_b1 eta_x + u_b2 eta_y - u_b3) zr): a hull going down has the sources
        // -u_b3/d spread over its columns, their sum the water it displaces. Columns where the hull is below the water
        // (no level inside): zr = 0, the cells inside move with the hull, no sources from the motion.
        // The pressure projection takes u - chi S: inside the hull the rigid-body field u_b, free of divergence.
        // 0 (default): as before, bit-identical. Test cases: Cases/WIGLEY/mk_osc.py (forced heave and pitch).
        // NHF_SRC_MOVE=2 (3 Dec 2026): the sources carry the motion. With 1 the cells inside move with the hull, but only the
        // core is forced (NHF_SRC_FORCE=2: deeper than the band half width inside the hull) and the motion has no sources:
        // the body the water outside sees move is the core, the hull shrunk by the band half width (Wigley, forced heave
        // and pitch, band 0.043 m, half beam 0.2 m: a33 38-42 % and a55 33-46 % below Journee 1992). Here
        //      F = V (in the tank: plus the surge of the hull),      S = F - u_b
        // the cells inside keep the stream of the hull at rest, and the motion is in the sources of the band,
        // -u_b.grad(chi), centred on the hull as those of the stream. The level inside stays as it is (F tangent to it).
        static const int smode = (vtan && getenv("NHF_SRC_MOVE")!=nullptr) ? atoi(getenv("NHF_SRC_MOVE")) : 0;
        static const bool smove = smode>0;
        static std::vector<double> FM1,FM2,FM3,ZRv,EXv,EYv;

        // NHF_SRC_WALL=1 (3 Dec 2026, experiment): no flow through the hull surface inside the band. Only the core is forced
        // (NHF_SRC_FORCE=2: deeper than the band half width inside the hull), the water between the core and the hull surface
        // is free, and the sources sit on the hull surface: what they give off also flows along the hull inside that shell
        // (thickness delta ~ 0.7 psi), and the normal velocity of the water outside misses delta div_s(u_s). Exact test, 2D
        // cylinder in forced heave (Cases/forcing_tests/gen_osc2d.py): the field outside is (R^2 + R1^2)/(2 R^2) of the exact
        // one, R1 the core (0.87 for psi = 0.2 R; measured 0.88), with NHF_SRC_MOVE=1 (R1/R)^2 (0.74; measured 0.75).
        // The field with the hull as a rigid wall for u - chi S is known inside the hull: u = F - (1 - chi) S (F the field of
        // the core, S that of the sources; u - chi S = F - S = the velocity of the hull, free of divergence). Here the cells
        // inside the hull surface that are not in the core (0 < -FB - NHF_SRC_WALLD <= psi) are held to its NORMAL part,
        //      u.n = (F - (1 - chi) S).n,
        // the tangential part stays free (no shear at the hull, as before). The sources of the outer half band stay as they are.
        // 2: all three components (shear at the hull; for comparison only). 0 (default): as before.
        // 3: the normal part as 1 and the tangential part held to that of the core, u = F - (1 - chi) (S.n) n. Why: with 1 a thin
        // body in a steady stream gets a numerical drag (2D lens, exact 0: C_D 0.03 without the wall, 0.3 with 1).
        // 5 (4 Dec 2026): the slip wall of 4 inside the pressure projection. With 4 the held cells are set to their target
        // before the projection, which then corrects them as water, and set again after it; the loads then depend on the time
        // step (2D cylinder in forced heave: damping +20 to +60 % from N 47 0.5 to 0.125) and the pressure of the first cell
        // outside the hull is wrong (2D box in short waves: 0.6 of the pressure at the hull and two cells further out). Here
        // the held cells (the core and the wall cells) take no pressure correction: their faces are closed in the Poisson
        // matrix and carry a prescribed velocity in the divergence (srcwall_links below, nhflow_bodyflux.h). Targets of the
        // held cells as with 4.
        static const int nwall_in = (vtan && tfmode==2 && getenv("NHF_SRC_WALL")!=nullptr) ? atoi(getenv("NHF_SRC_WALL")) : 0;
        static const bool wproj = (nwall_in==5);
        static const int nwall = wproj ? 4 : nwall_in;
        static const double walld = getenv("NHF_SRC_WALLD")!=nullptr ? atof(getenv("NHF_SRC_WALLD")) : 0.0;
        // NHF_SRC_WALLN=1: the normal of these cells from one-sided differences of the distance, the steeper side in every
        // direction. The central difference (0, default) straddles the centre plane of a thin hull (keel, bow, stern: the ridge
        // of the distance inside the hull) and gives about half the slope there, a normal that is 10 to 17 degrees off.
        static const int walln = getenv("NHF_SRC_WALLN")!=nullptr ? atoi(getenv("NHF_SRC_WALLN")) : 0;
        // NHF_SRC_WALLC=1: only the cells that have the core below them (the point half a cell deeper than the band half width
        // on the inward normal lies in the core). The thin ends of the hull (bow, stern, keel: no core) stay free as without
        // the wall. Why: with NHF_SRC_WALL=4 the cells of the thin ends are held to the stream of the hull at rest, and a jet
        // leaves the pointed stern (2D lens: u/U 1.3 half a chord behind it).
        // NHF_SRC_WALLC=2 (24 Dec 2026): as 1, and also the cells above a flat bottom (outward normal down, n_z < -0.5) whose
        // column is hull up to the water level, whatever the draft. Why: with 1 a column with less draft than the band half
        // width and half a cell has no core and nothing is held there: the water level inside the hull follows the water
        // outside (DTC stern in forced pitch, 11 mm of draft: 0.72 of the motion, 87 mm: 0.07), and the volume it takes
        // leaves as waves on top of those of the hull (pitch damping +25 %, head waves at zero speed 0.35 off DIFFRAC).
        static const int wallc = getenv("NHF_SRC_WALLC")!=nullptr ? atoi(getenv("NHF_SRC_WALLC")) : 0;
        static const int wallh = getenv("NHF_SRC_WALLH")!=nullptr ? atoi(getenv("NHF_SRC_WALLH")) : 1;
        // NHF_SRC_WALLR=r (0 < r < 1; 7 Dec 2026, test; default 1 = off): the velocity of the probe point of a slip wall cell
        // (NHF_SRC_WALL=4) relaxed in time, u_p <- (1 - r) u_p(last call) + r u_p(now), per cell. Why: the tangential
        // velocity of the wall cells is copied from the flow 1.5 cells outside the hull at every call, and that flow answers
        // to the wall cells; under the keel of the Wigley hull this loop gives bursts of 5 to 60 m/s for a few steps
        // (2 % of the steps at Fn 0.20, 13 % at 0.30, 40 % at 0.40, where one does not recover; none with NHF_SRC_WALL=1,
        // which has no probe; jobs 1865674, 1865768).
        static const double wallr = getenv("NHF_SRC_WALLR")!=nullptr ? MIN(MAX(atof(getenv("NHF_SRC_WALLR")),0.001),1.0) : 1.0;
        static std::vector<double> WR1,WR2,WR3;
        static std::vector<int> WRC;
        
        if(wallr<1.0 && nwall==4 && int(WRC.size())!=p->imax*p->jmax*(p->kmax+2))
        {
            const int nn3 = p->imax*p->jmax*(p->kmax+2);
            WR1.assign(nn3,0.0);
            WR2.assign(nn3,0.0);
            WR3.assign(nn3,0.0);
            WRC.assign(nn3,-10);
        }

        static const double tbmin = getenv("NHF_SRC_TBMIN")!=nullptr ? atof(getenv("NHF_SRC_TBMIN")) : 0.5;
        static const double tvmax = getenv("NHF_SRC_TVMAX")!=nullptr ? atof(getenv("NHF_SRC_TVMAX")) : 1.0;
        const bool vfield = vmir || vtan;
        
        if(vtan)
        {
            const int nn3 = p->imax*p->jmax*(p->kmax+2);
            
            if(int(VM1.size())!=nn3)
            {
            VM1.assign(nn3,fk*nhflow_srchull::stream());
            VM2.assign(nn3,0.0);
            VM3.assign(nn3,0.0);
            }
            
            const bool tz = (p->j_dir==0);              // across the hull: z in 2D, y in 3D
            const int nrow = tz ? nxg : nxg*nzl;
            std::vector<double> acc(4*nrow,0.0);        // per row: sum of the points into the hull, their number, out of it, number
            
            auto zcc = [&](int ii, int jj, int kk)
            {
                return p->ZP[kk+marge]*WL(ii,jj) + d->bed(ii,jj);
            };
            
            LOOP
            if(p->wet[IJ]==1)
            {
                if(tz && k==p->knoz-1)
                continue;
                
                const double f0 = d->FB[IJK];
                const double f1 = tz ? d->FB[IJKp1] : d->FB[IJp1K];
                
                if((f0>=0.0)==(f1>=0.0))
                continue;
                
                const double c0 = tz ? zcc(i,j,k) : p->YP[JP];
                const double c1 = tz ? zcc(i,j,k+1) : p->YP[JP1];
                const double cc = c0 + (c1-c0)*f0/(f0-f1);
                const int n = tz ? (i+p->origin_i) : (i+p->origin_i)*nzl + k;
                
                if(f0>=0.0)
                {acc[4*n] += cc; acc[4*n+1] += 1.0;}
                else
                {acc[4*n+2] += cc; acc[4*n+3] += 1.0;}
            }
            
            pgc->globalsum(acc.data(),4*nrow);
            
            // 0: no hull in the row, 1: one stretch of hull, 2: anything else
            auto rstate = [&](int ig, int kk)
            {
                if(ig<0 || ig>=nxg)
                return 0;
                
                const int n = tz ? ig : ig*nzl + kk;
                const int ne = int(acc[4*n+1]+0.5);
                const int nx = int(acc[4*n+3]+0.5);
                
                if(ne==0 && nx==0)
                return 0;
                
                if(ne==1 && nx==1 && acc[4*n+2]>acc[4*n])
                return 1;
                
                return 2;
            };
            
            auto rowb = [&](int ig, int kk) {const int n = tz ? ig : ig*nzl + kk; return 0.5*(acc[4*n+2] - acc[4*n]);};
            auto rowc = [&](int ig, int kk) {const int n = tz ? ig : ig*nzl + kk; return 0.5*(acc[4*n+2] + acc[4*n]);};
            
            // NHF_SRC_MOVE: the stream relative to the surge of the hull
            const double us = fk*(nhflow_srchull::stream() - (smove ? u_fb(0) : 0.0));

            // NHF_SRC_LOCAL (1: u and w, 2: u only, 3: w only): rows without a forced core take the local flow as the stream.
            // Where the hull is thinner than the band (half beam b < psi: the ends, the keel; on the Wigley grid of
            // 19 Nov 31 % of the sources) no cell is forced, the water passes through and the sources are those of
            // the thin ship, Us b_x per side, whatever the flow does there. The hull needs v = u b_x + w b_z with the
            // local velocity: less where the flow is slow (bow, stern), and less where it rises or dives past the sloping
            // bottom (the hull is no longer transparent to the vertical motion of its own waves). With V = (u_r, ., w_r),
            // u_r, w_r the chi-weighted mean velocity of the row (relaxed over NHF_SRC_LTAU, 0.2 s), the sources of the
            // row are div(chi V): 2 (u_r b_x + w_r b_z) + 2 b div(u_r, w_r). Rows with a core keep Us (there the
            // forcing makes the flow tangent whatever V is); linear change over one cell of half beam.
            // Found on Wigley, Fn 0.289: C_wp 1.428e-3 with psi 0.043 m, 1.503e-3 with 0.060 m (experiment 0.98e-3).
            static const int lmode = getenv("NHF_SRC_LOCAL")!=nullptr ? atoi(getenv("NHF_SRC_LOCAL")) : 0;
            static const double ltau = getenv("NHF_SRC_LTAU")!=nullptr ? atof(getenv("NHF_SRC_LTAU")) : 0.2;
            static std::vector<double> rowU,rowW,OMv;
            const bool lrow = lmode>0 && !tz;
            
            // NHF_SRC_THIN=1 (20 Nov): rows without a forced core get one. Where the half beam is below psi (+ one cell) no cell
            // lies deeper than psi inside the hull, nothing is forced, and the water inside is not the stream V that the sources
            // div(chi V) are made for: through the hull surface then flows (u_in - V).n (bow: out of the hull, stern: into it,
            // where the water at the centre plane is slower than Us). The cells of such a row next to its centre plane
            // (inside the hull, |y - c| < 0.75 dy) are forced to V in x and z; v stays free, so that the cells can take the
            // divergence the projection asks for (chi < 1 there). Weight: 1 for b <= psi, 0 from b = psi + dy on.
            static const bool thin = getenv("NHF_SRC_THIN")!=nullptr && atoi(getenv("NHF_SRC_THIN"))>0;
            
            if(thin && !tz && int(THW.size())!=nn3)
            THW.assign(nn3,0.0);
            
            if(lrow)
            {
                std::vector<double> lac(3*nrow,0.0);
                
                LOOP
                if(p->wet[IJ]==1)
                {
                    const double ch = chiAt(i,j,k);
                    
                    if(ch>0.02)
                    {
                        const int n = (i+p->origin_i)*nzl + k;
                        lac[3*n] += ch;
                        lac[3*n+1] += ch*U[IJK];
                        lac[3*n+2] += ch*W[IJK];
                    }
                }
                
                pgc->globalsum(lac.data(),3*nrow);
                
                if(int(rowU.size())!=nrow)
                {
                rowU.assign(nrow,us);
                rowW.assign(nrow,0.0);
                }
                
                if(int(OMv.size())!=nn3)
                OMv.assign(nn3,0.0);
                
                const double al = MIN(1.0,p->dt/MAX(ltau,1.0e-6));
                
                for(int n=0; n<nrow; ++n)
                if(lac[3*n]>1.0e-12)
                {
                    if(lmode!=3)
                    rowU[n] += al*(lac[3*n+1]/lac[3*n] - rowU[n]);
                    
                    if(lmode!=2)
                    rowW[n] += al*(lac[3*n+2]/lac[3*n] - rowW[n]);
                }
            }
            
            LOOP
            {
                double t2 = 0.0;
                const int ig = i+p->origin_i;
                
                double v1 = us;
                double v3 = 0.0;
                
                if(lrow)
                {
                    double om = 0.0;
                    
                    if(p->wet[IJ]==1)
                    {
                        om = (rstate(ig,k)!=1) ? 1.0 : MIN(MAX((psiAt(i,j,k) + p->DYN[JP] - rowb(ig,k))/p->DYN[JP],0.0),1.0);
                        v1 = us + om*(rowU[ig*nzl+k] - us);
                        v3 = om*rowW[ig*nzl+k];
                    }
                    
                    OMv[IJK] = om;
                }
                
                if(thin && !tz)
                {
                    double tw = 0.0;
                    
                    if(p->wet[IJ]==1 && d->FB[IJK]<0.0 && rstate(ig,k)==1 && fabs(p->YP[JP]-rowc(ig,k))<0.75*p->DYN[JP])
                    tw = MIN(MAX((psiAt(i,j,k) + p->DYN[JP] - rowb(ig,k))/p->DYN[JP],0.0),1.0);
                    
                    THW[IJK] = tw;
                }
                
                if(d->FB[IJK]<1.5*psiAt(i,j,k) && p->wet[IJ]==1 && rstate(ig,k)==1)
                {
                    const int sm = rstate(ig-1,k);
                    const int sp = rstate(ig+1,k);
                    
                    if(sm!=2 || sp!=2)
                    {
                        const double b0 = rowb(ig,k);
                        const double c0 = rowc(ig,k);
                        
                        const double bm = (sm==2) ? b0 : (sm==1 ? rowb(ig-1,k) : 0.0);
                        const double cm = (sm==1) ? rowc(ig-1,k) : c0;
                        const double xm = (sm==2) ? p->XP[IP] : p->XP[IM1];
                        const double bp = (sp==2) ? b0 : (sp==1 ? rowb(ig+1,k) : 0.0);
                        const double cp = (sp==1) ? rowc(ig+1,k) : c0;
                        const double xp = (sp==2) ? p->XP[IP] : p->XP[IP1];
                        
                        const double bx = (bp-bm)/(xp-xm);
                        const double cx = (cp-cm)/(xp-xm);
                        const double dl = tz ? p->DZN[KP]*WL(i,j) : p->DYN[JP];
                        const double eta = MIN(MAX(((tz ? zcc(i,j,k) : p->YP[JP]) - c0)/MAX(b0,tbmin*dl),-1.3),1.3);
                        
                        t2 = MIN(MAX(v1*(eta*bx + cx),-tvmax*fabs(us)),tvmax*fabs(us));
                    }
                }
                
                VM1[IJK] = v1;
                VM2[IJK] = tz ? 0.0 : t2;
                VM3[IJK] = tz ? t2 : v3;
            }
            
            // NHF_SRC_VFLUX=1: the stream inside the hull follows the water level inside it. In the columns that the hull
            // pierces the level eta is that of the waves along the hull, and a horizontal stream (U,0,0) below a
            // sloping level is no steady flow: the continuity of the column makes up for U d(eta)/dx with a flow
            // through the hull bottom and the band (Wigley, Fn 0.316: level slope 0.05, 5 % of U; the sources of the
            // bow are 11-30 % above those of the still hull at Fn 0.25-0.41, the sinks of the stern are not, the
            // rest leaves the hull along its length). The hull then yields to its own waves. Here, with z_b the hull
            // bottom of the column, T0 its still draft and d = T0 + eta the depth of the stream,
            //      V_x = Us T0/d,     V_z = (V_x eta_x + V_y eta_y)(z - z_b)/d
            // the stream carries the flux Us T0 of the still hull whatever the level and is tangent to the level:
            // the sources of every column are those of the still hull, their sum 0. Columns of the band beside the
            // hull take T0 and z_b of the nearest pierced column (three cells around).
            static const bool vflux = getenv("NHF_SRC_VFLUX")!=nullptr && atoi(getenv("NHF_SRC_VFLUX"))>0;
            static std::vector<double> SF,SB;

            // NHF_SRC_MOVE: zr and the slope of the level of the cells of the pierced columns (0 elsewhere)
            if(smove)
            {
                ZRv.assign(nn3,0.0);
                EXv.assign(nn3,0.0);
                EYv.assign(nn3,0.0);
            }

            if(vflux && !tz)
            {
                if(int(SF.size())!=nn3)
                {
                SF.assign(nn3,0.0);
                SB.assign(nn3,0.0);
                }
                
                const int kt = p->knoz-1;
                
                SLICELOOP4
                {
                    double sc = 0.0;
                    double zb = 0.0;
                    
                    if(p->wet[IJ]==1 && d->FB[IDX(i,j,kt)]<0.0)
                    {
                        int kb = kt;
                        
                        while(kb>0 && d->FB[IDX(i,j,kb-1)]<0.0)
                        --kb;
                        
                        if(kb>0)
                        {
                            const double f0 = d->FB[IDX(i,j,kb-1)];
                            const double f1 = d->FB[IDX(i,j,kb)];
                            zb = zcc(i,j,kb-1) + (zcc(i,j,kb) - zcc(i,j,kb-1))*f0/(f0-f1);
                            
                            const double dd = d->bed(i,j) + WL(i,j) - zb;
                            const double t0 = dd - d->eta(i,j);
                            
                            if(dd>1.0e-6 && t0>0.0)
                            sc = MIN(MAX(t0/dd,0.5),2.0);
                        }
                    }
                    
                    for(int kk=0; kk<p->knoz; ++kk)
                    {
                    SF[IDX(i,j,kk)] = sc;
                    SB[IDX(i,j,kk)] = zb;
                    }
                }
                
                pgc->start4V(p,SF.data(),1);
                pgc->start4V(p,SB.data(),1);
                
                LOOP
                if(p->wet[IJ]==1 && d->FB[IJK]<1.5*psiAt(i,j,k))
                {
                    double sc = SF[IDX(i,j,kt)];
                    double zb = SB[IDX(i,j,kt)];
                    
                    if(sc<=0.0)
                    {
                        double best = 1.0e20;
                        
                        for(int di=-3; di<=3; ++di)
                        for(int dj=-3; dj<=3; ++dj)
                        {
                            const double sn = SF[IDX(i+di,j+dj,kt)];
                            const double r2 = double(di*di + dj*dj);
                            
                            if(sn>0.0 && r2<best)
                            {
                            best = r2;
                            sc = sn;
                            zb = SB[IDX(i+di,j+dj,kt)];
                            }
                        }
                    }
                    
                    if(sc>0.0)
                    {
                        const double dd = MAX(d->bed(i,j) + WL(i,j) - zb,1.0e-6);
                        const double ex = (d->eta(i+1,j) - d->eta(i-1,j))/(p->DXP[IP] + p->DXP[IM1]);
                        const double ey = (d->eta(i,j+1) - d->eta(i,j-1))/(p->DYP[JP] + p->DYP[JM1]);
                        const double zr = MIN(MAX((zcc(i,j,k) - zb)/dd,0.0),1.2);
                        
                        // rows of the local stream (NHF_SRC_LOCAL) keep their own velocity
                        const double om = lrow ? OMv[IJK] : 0.0;
                        const double s1 = (om>0.0) ? 1.0 + (1.0-om)*(sc-1.0) : sc;
                        
                        VM1[IJK] *= s1;
                        VM2[IJK] *= s1;
                        VM3[IJK] = (om>0.0) ? (1.0-om)*(VM1[IJK]*ex + VM2[IJK]*ey)*zr + om*VM3[IJK] : (VM1[IJK]*ex + VM2[IJK]*ey)*zr;

                        if(smove)
                        {
                            ZRv[IJK] = zr;
                            EXv[IJK] = ex;
                            EYv[IJK] = ey;
                        }
                    }
                }
            }

            // NHF_SRC_MOVE: F = V + the velocity of the hull (the field the cells inside are forced to, FM), and
            // S = F - u_b (the field of the sources and of the pressure projection, kept in VM)
            if(smove)
            {
                if(int(FM1.size())!=nn3)
                {
                FM1.assign(nn3,0.0);
                FM2.assign(nn3,0.0);
                FM3.assign(nn3,0.0);
                }

                LOOP
                {
                    double uf,vf,wf;
                    target_velocity(p,false,uf,vf,wf);

                    if(smode==2)
                    {
                        FM1[IJK] = VM1[IJK] + u_fb(0);
                        FM2[IJK] = VM2[IJK];
                        FM3[IJK] = VM3[IJK];

                        VM1[IJK] -= uf - u_fb(0);
                        VM2[IJK] -= vf;
                        VM3[IJK] -= wf;
                        continue;
                    }

                    const double zr = ZRv[IJK];
                    const double tl = (uf*EXv[IJK] + vf*EYv[IJK])*zr;

                    FM1[IJK] = VM1[IJK] + uf;
                    FM2[IJK] = VM2[IJK] + vf;
                    FM3[IJK] = VM3[IJK] + wf*(1.0-zr) + tl;

                    VM3[IJK] += tl - wf*zr;
                }

                static bool said = false;

                if(!said && p->mpirank==0)
                {
                    said = true;
                    std::cout<<(smode==2 ? "NHF_SRC_MOVE=2: the sources carry the velocity of the hull, the cells inside keep the stream" : "NHF_SRC_MOVE: the velocity of the hull enters the stream inside it and the sources")<<(vflux ? "" : " (WITHOUT NHF_SRC_VFLUX: the level inside moves with the hull)")<<std::endl;
                }
            }

            pgc->start4V(p,VM1.data(),1);
            pgc->start4V(p,VM2.data(),1);
            pgc->start4V(p,VM3.data(),1);
            
            std::vector<double> &c1 = nhflow_srchull::cv1;
            std::vector<double> &c2 = nhflow_srchull::cv2;
            std::vector<double> &c3 = nhflow_srchull::cv3;
            
            if(int(c1.size())!=nn3)
            {
            c1.assign(nn3,0.0);
            c2.assign(nn3,0.0);
            c3.assign(nn3,0.0);
            }
            
            LOOP
            {
                const double ch = (p->wet[IJ]==1) ? ramp*chiAt(i,j,k) : 0.0;
                c1[IJK] = ch*VM1[IJK];
                c2[IJK] = ch*VM2[IJK];
                c3[IJK] = ch*VM3[IJK];
            }
            
            pgc->start4V(p,c1.data(),1);
            pgc->start4V(p,c2.data(),1);
            pgc->start4V(p,c3.data(),1);
        }
        
        auto Vin = [&](int ii, int kk)
        {
            if(!vmatch)
            return fk*nhflow_srchull::stream();
            
            const int ig = MIN(MAX(ii+p->origin_i,0),nxg-1);
            
            return Vst[ig*nzl + MIN(MAX(kk,0),nzl-1)];
        };
        
        // NHF_SRC_WALL=4: slip wall. The cells between the core and the hull surface are held in ALL components to the blend
        //      u = chi F + (1 - chi) u_e,     u_e.n = u_b.n,   tangential part of u_e = that of the flow at the probe point
        // on the normal of the cell, NHF_SRC_PROBE cells (1.5) outside the hull (sampled as for NHF_SRC_VMATCH=2). Normal
        // part as with 1. Why: with 1 the tangential velocity of these cells is free but their pressure is not that of the
        // flow (the projection works against the held normal velocity; 2D lens: 7 and 13 rho U^2 inside, -0.2 outside), the
        // water along the hull loses its speed there (u/U 0.74 at the hull, 1.16 without the wall) and a thin body in a
        // steady stream gets a drag (2D lens, exact 0: C_D 0.03 without the wall, 0.3 with 1). Cells without a clear
        // normal (|grad FB| < 0.7) or without a probe point in the water of this partition: as 1.
        if(nwall==4)
        {
            pgc->start4V(p,U,10);
            pgc->start4V(p,V,11);
            pgc->start4V(p,W,12);
        }
        
        // NHF_SRC_WALL=5: the open fractions of the cells, 1 = water; the held cells are marked in the loop below
        if(wproj)
        {
            fraction_ini(p,d);
            
            const int nn3 = p->imax*p->jmax*(p->kmax+2);
            
            for(int q=0; q<nn3; ++q)
            d->MBETA[q] = 1.0;
            
            wue1.assign(nn3,0.0);
            wue2.assign(nn3,0.0);
            wue3.assign(nn3,0.0);
            wueon.assign(nn3,0.0);
        }
        
        auto wzc = [&](int ii, int jj, int kk)
        {
            return p->ZP[kk+marge]*WL(ii,jj) + d->bed(ii,jj);
        };
        
        auto wcol = [&](double *F, int ii, int jj, double zq)
        {
            int k0 = 0;
            
            while(k0<p->knoz-2 && wzc(ii,jj,k0+1)<zq)
            ++k0;
            
            const double z0 = wzc(ii,jj,k0);
            const double z1 = wzc(ii,jj,k0+1);
            const double wz = (z1>z0) ? MIN(MAX((zq-z0)/(z1-z0),0.0),1.0) : 0.0;
            
            return (1.0-wz)*F[IDX(ii,jj,k0)] + wz*F[IDX(ii,jj,k0+1)];
        };
        
        // velocity at the point (xq,yq,zq) near the cell (i,j,k); false: not in the water of this partition
        auto wprobe = [&](double xq, double yq, double zq, double dp, double &up, double &vp, double &wp)
        {
            int i0 = i;
            while(i0<i+6 && p->XP[i0+1+marge]<=xq) ++i0;
            while(i0>i-6 && p->XP[i0+marge]>xq) --i0;
            
            int j0 = j;
            if(p->j_dir==1)
            {
            while(j0<j+6 && p->YP[j0+1+marge]<=yq) ++j0;
            while(j0>j-6 && p->YP[j0+marge]>yq) --j0;
            }
            
            if(!(i0>=-2 && i0+1<=p->knox+1 && (p->j_dir==0 || (j0>=-2 && j0+1<=p->knoy+1))))
            return false;
            
            const double wx = MIN(MAX((xq - p->XP[i0+marge])/(p->XP[i0+1+marge] - p->XP[i0+marge]),0.0),1.0);
            const double wy = (p->j_dir==0) ? 0.0 : MIN(MAX((yq - p->YP[j0+marge])/(p->YP[j0+1+marge] - p->YP[j0+marge]),0.0),1.0);
            
            auto at = [&](double *F)
            {
                double v = (1.0-wx)*(1.0-wy)*wcol(F,i0,j0,zq) + wx*(1.0-wy)*wcol(F,i0+1,j0,zq);
                
                if(p->j_dir==1)
                v += (1.0-wx)*wy*wcol(F,i0,j0+1,zq) + wx*wy*wcol(F,i0+1,j0+1,zq);
                
                return v;
            };
            
            if(dp<0.0)
            {
                up = at(d->FB);         // dp < 0: only the distance at the point
                return true;
            }
            
            if(at(d->FB)<=0.5*dp)
            return false;
            
            up = at(U);
            vp = at(V);
            wp = at(W);
            return true;
        };
        
        // NHF_SRC_WALLDUMP="t0,t1" (test, 7 Dec 2026): between these times every rank writes to
        // REEF3D_NHFLOW_6DOF/walldump_<rank>.dat (a) line C: every cell near the hull (|FB| < 0.3 m) with |v| or |w| above
        // 2 m/s as the forcing finds it, (b) line W: every wall cell whose correction is above 1 m/s, with its normal, its
        // target, its probe velocity. To see what the bursts under the keel with NHF_SRC_WALL=4 are. No effect on the run.
        static double wdt0 = 1.0e20, wdt1 = -1.0e20;
        static bool wdread = false;
        static FILE *wdf = nullptr;
        
        if(!wdread)
        {
            wdread = true;
            if(getenv("NHF_SRC_WALLDUMP")!=nullptr)
            sscanf(getenv("NHF_SRC_WALLDUMP"),"%lf,%lf",&wdt0,&wdt1);
        }
        
        const bool wdump = (p->simtime>=wdt0 && p->simtime<=wdt1);
        
        auto wdopen = [&]()
        {
            if(wdf==nullptr)
            {
                char name[200];
                snprintf(name,200,"./REEF3D_NHFLOW_6DOF/walldump_%i.dat",p->mpirank);
                wdf = fopen(name,"w");
            }
            return wdf!=nullptr;
        };
        
        // NHF_SRC_WREL: the step in which the hull set a held cell free (nhflow_srchull.h)
        static const bool wrel = nhflow_srchull::wrel();
        static std::vector<int> RELC;
        
        if(wrel && int(RELC.size())!=nn)
        RELC.assign(nn,-10);
        
        LOOP
        {
            if(tforce)
            {
                const double psf = psiAt(i,j,k);
                const double fbv = -d->FB[IJK];
                
                if(wdump && fabs(fbv)<0.3 && (fabs(V[IJK])>2.0 || fabs(W[IJK])>2.0) && wdopen())
                fprintf(wdf,"C %.5f %d %d %d %d %.4f %.4f %.4f %.4f %.3f %.3f %.3f\n",p->simtime,iter,i,j,k,
                        p->XP[IP],p->YP[JP],wzc(i,j,k),fbv,U[IJK],V[IJK],W[IJK]);
                double chi = fbv>psf ? 1.0 : (fbv<-psf ? 0.0 : 0.5*(1.0 + fbv/psf + (1.0/PI)*sin(PI*fbv/psf)));
                
                d->FHB[IJK] = MIN(d->FHB[IJK] + chi, 1.0);
                
                const double chis = chi;
                
                if(tfmode==2)
                chi = fbv>psf ? 1.0 : 0.0;
                
                // NHF_SRC_THIN: x and z in the centre cells of the rows without a core
                const double chit = (tfmode==2 && !THW.empty()) ? MAX(chi,THW[IJK]) : chi;

                // NHF_SRC_WREL: a cell that was held and is not any more (hd still as the last stage left it) gets the tangential
                // velocity of its probe point, in all stages of this step
                if(wrel && fbv<=walld && p->wet[IJ]==1)
                {
                    if(hd[IJK]>0.5)
                    RELC[IJK] = p->count;
                    
                    if(RELC[IJK]==p->count)
                    {
                        const int kp = MIN(k+1,p->knoz-1);
                        const int km = MAX(k-1,0);
                        const double dfs = (kp>km) ? (d->FB[IDX(i,j,kp)] - d->FB[IDX(i,j,km)])/(p->ZP[kp+marge] - p->ZP[km+marge]) : 0.0;
                        double nx = (d->FB[Ip1JK] - d->FB[Im1JK])/(p->DXP[IP] + p->DXP[IM1]) + 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*dfs;
                        double ny = (p->j_dir==0) ? 0.0 : (d->FB[IJp1K] - d->FB[IJm1K])/(p->DYP[JP] + p->DYP[JM1]) + 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*dfs;
                        double nz = dfs/WL(i,j);
                        const double na = sqrt(nx*nx + ny*ny + nz*nz);
                        const double dp = mprobe2*((p->j_dir==0) ? p->DXN[IP] : 0.5*(p->DXN[IP] + p->DYN[JP]));
                        double up=0.0, vp=0.0, wp=0.0;
                        
                        if(na>0.7)
                        {
                            nx /= na; ny /= na; nz /= na;
                            
                            if(wprobe(p->XP[IP] + (fbv+dp)*nx, p->YP[JP] + (fbv+dp)*ny, wzc(i,j,k) + (fbv+dp)*nz, dp, up, vp, wp))
                            {
                                const double pn = (up-U[IJK])*nx + (vp-V[IJK])*ny + (wp-W[IJK])*nz;
                                FX[IJK] += (up - U[IJK] - pn*nx)/(alpha[iter]*p->dt);
                                FY[IJK] += (p->j_dir==1) ? (vp - V[IJK] - pn*ny)/(alpha[iter]*p->dt) : 0.0;
                                FZ[IJK] += (wp - W[IJK] - pn*nz)/(alpha[iter]*p->dt);
                            }
                        }
                    }
                }
                
                // NHF_SRC_PHELD: the core is held in all components (the wall cells with a complete target below)
                if(pheld)
                hd[IJK] = (chi>=1.0 && p->wet[IJ]==1) ? 1.0 : 0.0;
                
                // any uniform velocity V inside gives no flow through the hull if the sources are -V n_x: (1 + k1) Us for
                // both (NHF_SRC_K). k1 then only sets the slip between inside and outside, not the boundary condition
                // during the start-up ramp (NHF_SRC_RAMP) the sources are ramp div(chi V): the stream the interior is held at
                // must have the divergence ramp div V, i.e. U0 + ramp (V - U0) with the uniform stream U0 (no hull at ramp 0)
                const double us0 = fk*nhflow_srchull::stream();
                // NHF_SRC_MOVE: the field F with the velocity of the hull (FM) instead of the stream of the hull at rest
                const double w1 = vfield ? (smove ? FM1[IJK] : VM1[IJK]) : 0.0;
                const double w2 = vfield ? (smove ? FM2[IJK] : VM2[IJK]) : 0.0;
                const double w3 = vfield ? (smove ? FM3[IJK] : VM3[IJK]) : 0.0;
                const double vtx = vfield ? (ramp<1.0 ? us0 + ramp*(w1-us0) : w1) : Vin(i,k);
                const double vty = vfield ? (ramp<1.0 ? ramp*w2 : w2) : 0.0;
                const double vtz = vfield ? (ramp<1.0 ? ramp*w3 : w3) : 0.0;

                FX[IJK] += chit*(vtx - U[IJK])/(alpha[iter]*p->dt);
                FY[IJK] += chi*(vty - V[IJK])/(alpha[iter]*p->dt);
                FZ[IJK] += chit*(vtz - W[IJK])/(alpha[iter]*p->dt);

                // force of the forcing on the water (momentum budget)
                Ffx += p->W1*chit*(vtx - U[IJK])/(alpha[iter]*p->dt)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);
                Ffz += p->W1*chit*(vtz - W[IJK])/(alpha[iter]*p->dt)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);

                if(chit>0.0)
                ++nfc;
                
                // NHF_SRC_WALL=5: the core is closed in the pressure projection
                if(wproj && chit>=1.0 && p->wet[IJ]==1)
                d->MBETA[IJK] = 1.0e-4;
                
                // NHF_SRC_WALL: the cells between the core and the hull surface, normal velocity of the rigid hull
                if(nwall>0 && chit==0.0 && fbv>walld && p->wet[IJ]==1)
                {
                    const double r1 = ramp*(1.0-chis);
                    const double tx = vtx - r1*VM1[IJK];
                    const double ty = vty - r1*VM2[IJK];
                    const double tz = vtz - r1*VM3[IJK];
                    double ax = tx - U[IJK];
                    double ay = ty - V[IJK];
                    double az = tz - W[IJK];
                    bool wact = true;
                    bool wfull = false;       // all three components of the cell are given (slip wall with its probe point)

                    if(nwall==1 || nwall==3 || nwall==4)
                    {
                        const int kp = MIN(k+1,p->knoz-1);
                        const int km = MAX(k-1,0);
                        double dfs = (kp>km) ? (d->FB[IDX(i,j,kp)] - d->FB[IDX(i,j,km)])/(p->ZP[kp+marge] - p->ZP[km+marge]) : 0.0;
                        double nx = (d->FB[Ip1JK] - d->FB[Im1JK])/(p->DXP[IP] + p->DXP[IM1]) + 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*dfs;
                        double ny = (p->j_dir==0) ? 0.0 : (d->FB[IJp1K] - d->FB[IJm1K])/(p->DYP[JP] + p->DYP[JM1]) + 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*dfs;

                        if(walln==1)
                        {
                            const double fb0 = d->FB[IJK];
                            const double zu = (kp>k) ? (d->FB[IDX(i,j,kp)] - fb0)/(p->ZP[kp+marge] - p->ZP[k+marge]) : 0.0;
                            const double zd = (k>km) ? (fb0 - d->FB[IDX(i,j,km)])/(p->ZP[k+marge] - p->ZP[km+marge]) : 0.0;
                            dfs = fabs(zu)>fabs(zd) ? zu : zd;
                            const double sx = 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*dfs;
                            const double xu = (d->FB[Ip1JK] - fb0)/p->DXP[IP] + sx;
                            const double xd = (fb0 - d->FB[Im1JK])/p->DXP[IM1] + sx;
                            nx = fabs(xu)>fabs(xd) ? xu : xd;
                            if(p->j_dir==1)
                            {
                                const double sy = 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*dfs;
                                const double yu = (d->FB[IJp1K] - fb0)/p->DYP[JP] + sy;
                                const double yd = (fb0 - d->FB[IJm1K])/p->DYP[JM1] + sy;
                                ny = fabs(yu)>fabs(yd) ? yu : yd;
                            }
                        }

                        double nz = dfs/WL(i,j);
                        const double nn = sqrt(nx*nx + ny*ny + nz*nz);

                        if(nn>1.0e-12)
                        {
                            nx /= nn; ny /= nn; nz /= nn;

                            double up = 0.0, vp = 0.0, wp = 0.0;
                            bool slip = false;
                            
                            if(wallc==1 || wallc==2)
                            {
                                const double dl = (p->j_dir==0) ? p->DXN[IP] : 0.5*(p->DXN[IP] + p->DYN[JP]);
                                const double dc = psf + 0.5*dl - fbv;
                                double fq = 0.0, d1 = 0.0, d2 = 0.0;
                                
                                wact = wprobe(p->XP[IP] - dc*nx, p->YP[JP] - dc*ny, wzc(i,j,k) - dc*nz, -1.0, fq, d1, d2) && (-fq>psf);
                                
                                // NHF_SRC_WALLC=2: a shallow bottom, the top layer of the column lies inside the hull too
                                if(wallc==2 && !wact && nz<-0.5 && d->FB[IDX(i,j,p->knoz-1)]<0.0)
                                wact = true;
                            }
                            
                            if(nwall==4 && nn>0.7 && wact)
                            {
                                const double dl = (p->j_dir==0) ? p->DXN[IP] : 0.5*(p->DXN[IP] + p->DYN[JP]);
                                const double dp = mprobe2*dl;
                                
                                slip = wprobe(p->XP[IP] + (fbv+dp)*nx, p->YP[JP] + (fbv+dp)*ny, wzc(i,j,k) + (fbv+dp)*nz, dp, up, vp, wp);
                                
                                // NHF_SRC_WALLR: relaxed in time (a cell that was no slip cell in the last step starts anew)
                                if(slip && wallr<1.0)
                                {
                                    if(p->count - WRC[IJK] <= 1)
                                    {
                                        up = (1.0-wallr)*WR1[IJK] + wallr*up;
                                        vp = (1.0-wallr)*WR2[IJK] + wallr*vp;
                                        wp = (1.0-wallr)*WR3[IJK] + wallr*wp;
                                    }
                                    
                                    WR1[IJK] = up;
                                    WR2[IJK] = vp;
                                    WR3[IJK] = wp;
                                    WRC[IJK] = p->count;
                                }
                            }
                            
                            if(!wact)
                            ax = ay = az = 0.0;
                            else if(slip)
                            {
                                const double tn = tx*nx + ty*ny + tz*nz;
                                const double vn = vtx*nx + vty*ny + vtz*nz;
                                const double pn = up*nx + vp*ny + wp*nz;
                                
                                ax = tn*nx + (1.0-r1)*(vtx - vn*nx) + r1*(up - pn*nx) - U[IJK];
                                ay = tn*ny + (1.0-r1)*(vty - vn*ny) + r1*(vp - pn*ny) - V[IJK];
                                az = tn*nz + (1.0-r1)*(vtz - vn*nz) + r1*(wp - pn*nz) - W[IJK];
                                ++nws;
                                wfull = true;
                                
                                // NHF_SRC_WALLM: the target without its slip part is (tx,ty,tz) = F - (1 - chi) S
                                if(wallm>0)
                                {
                                    double ubx,uby,ubz;
                                    target_velocity(p,false,ubx,uby,ubz);
                                    
                                    const double bn = ubx*nx + uby*ny + ubz*nz;
                                    
                                    nhflow_srchull::sw1[IJK] = U[IJK] + ax - tx;
                                    nhflow_srchull::sw2[IJK] = (p->j_dir==1) ? V[IJK] + ay - ty : 0.0;
                                    nhflow_srchull::sr1[IJK] = (up - pn*nx) - (ubx - bn*nx);
                                    nhflow_srchull::sr2[IJK] = (p->j_dir==1) ? (vp - pn*ny) - (uby - bn*ny) : 0.0;
                                    
                                    // the hull surface under the centre of the cell, the outward normal of a keel points down
                                    if(nz<-0.5)
                                    {
                                        nhflow_srchull::sb[IJK] = MIN((-nz-0.5)/0.366,1.0);
                                        nhflow_srchull::sh[IJK] = MIN(MAX(0.5 - fbv/(-nz)/(p->DZN[KP]*WL(i,j)),-0.5),0.5);
                                    }
                                }
                                
                                // NHF_SRC_WALLU=4: the flow outside continued into the cell, u_e of the blend above without
                                // the stream of the sources (normal part t - chi S = the hull)
                                if(wproj)
                                {
                                    const bool cs = !nhflow_srchull::cv1.empty();
                                    const double sn = tn - (cs ? nhflow_srchull::cv1[IJK]*nx + nhflow_srchull::cv2[IJK]*ny + nhflow_srchull::cv3[IJK]*nz : 0.0);
                                    
                                    wue1[IJK] = sn*nx + up - pn*nx;
                                    wue2[IJK] = sn*ny + vp - pn*ny;
                                    wue3[IJK] = sn*nz + wp - pn*nz;
                                    wueon[IJK] = 1.0;
                                }
                            }
                            else if(nwall==1 || nwall==4)
                            {
                                const double an = ax*nx + ay*ny + az*nz;
                                ax = an*nx; ay = an*ny; az = an*nz;
                            }
                            else
                            {
                                // 3: normal part as 1, tangential part that of the core (F, the stream matched to the flow outside)
                                const double sn = r1*(VM1[IJK]*nx + VM2[IJK]*ny + VM3[IJK]*nz);
                                ax = vtx - sn*nx - U[IJK];
                                ay = vty - sn*ny - V[IJK];
                                az = vtz - sn*nz - W[IJK];
                            }
                            
                            // NHF_SRC_WALLDUMP
                            if(wdump && fabs(ax)+fabs(ay)+fabs(az)>1.0 && wdopen())
                            fprintf(wdf,"W %.5f %d %d %d %d %.4f %.4f %.4f %.4f %.3f %.3f %.3f %d %d %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f\n",p->simtime,iter,
                                    i,j,k,p->XP[IP],p->YP[JP],wzc(i,j,k),fbv,nx,ny,nz,int(slip),int(wact),
                                    U[IJK],V[IJK],W[IJK],U[IJK]+ax,V[IJK]+ay,W[IJK]+az,up,vp,wp,r1);
                        }
                        else if(nwall==1 || nwall==4)
                        {
                            ax = ay = az = 0.0;
                            wact = (wallc==0);
                        }
                        else
                        {
                            ax = vtx - U[IJK]; ay = vty - V[IJK]; az = vtz - W[IJK];
                        }
                    }

                    FX[IJK] += ax/(alpha[iter]*p->dt);
                    FY[IJK] += ay/(alpha[iter]*p->dt);
                    FZ[IJK] += az/(alpha[iter]*p->dt);

                    Ffx += p->W1*ax/(alpha[iter]*p->dt)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);
                    Ffz += p->W1*az/(alpha[iter]*p->dt)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);
                    
                    if(wact)
                    ++nwc;

                    // NHF_SRC_PHELD: a wall cell whose three components are given (slip wall with its probe point; 2 and 3)
                    if(pheld && wact && (wfull || nwall==2 || nwall==3))
                    hd[IJK] = 1.0;

                    // NHF_SRC_WALL=5: so are the held wall cells. Only those with a complete target (NHF_SRC_WALLH, default 1):
                    // a wall cell without a probe point in the water (thin and concave parts of a hull, the probe point
                    // beyond the ghost cells of the partition) is forced in its normal velocity alone, and held in the
                    // projection its tangential velocity would be left to the advection, with no pressure to answer it.
                    // Such a cell stays a cell of the projection as with NHF_SRC_WALL=4. (DTMB 5512, 19 of 4078 wall cells,
                    // jobs 1849902/3: 190 m/s within 0.2 s; the 2D tests have none.) 0: hold them all.
                    if(wproj && wact && (wfull || wallh==0))
                    d->MBETA[IJK] = 1.0e-4;
                }

                if(smove && chit>0.0)
                {
                    const double dVf = p->W1*chit*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);
                    const double rx = p->pos_x() - c_(0);
                    const double rz = p->pos_z() - c_(2);

                    bz[0] += dVf*(rz*(vtx - U[IJK]) - rx*(vtz - W[IJK]))/(alpha[iter]*p->dt);
                    bz[1] += dVf*vtz;
                    bz[2] += dVf*(rz*vtx - rx*vtz);
                    bz[3] += dVf;
                    bz[4] += dVf*rx;
                }
            }
            
            if(keep)
            {
                const double qv = nhflow_srchull::q[IJK];
                const double dV = p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);
                Fx -= p->W1*qv*((1.0-nhflow_srchull::qv())*U[IJK] + nhflow_srchull::qv()*fk*nhflow_srchull::stream())*dV;
                Qp += MAX(qv,0.0)*dV;
                Qn += MIN(qv,0.0)*dV;
                continue;
            }
            
            const double psi = (psifix>0.0) ? psifix : ((p->j_dir==0) ? p->A526*p->DXN[IP] : p->A526*0.5*(p->DXN[IP] + p->DYN[JP]));
            
            auto Hs = [&](double fb)
            {
                if(-fb>psi)
                return 1.0;
                
                if(-fb<-psi)
                return 0.0;
                
                return 0.5*(1.0 + (-fb)/psi + (1.0/PI)*sin((PI*(-fb))/psi));
            };
            
            // sigma = -Us n_x on the hull (n outward) and grad(chi) = -n delta: q = +Us d(chi)/dx, sources at the bow
            // d(chi)/dx at constant z: the neighbours i-1, i+1 of a sigma layer are at other heights where the free
            // surface is inclined, d/dx|z = d/dx|sigma + sig_x d/dsigma (as the normal of the direct forcing). Without
            // the metric term the hull bottom gets sources Us d(chi)/dz times the slope of the layer: on Wigley the
            // sources and the sinks both grew by 17 % while the waves developed (0.1123 -> 0.132 m^3/s), on KCS by 20 %.
            // NHF_SRC_NOMETRIC=1: without it (all runs before 18 Nov 15:20)
            const double ps0 = (anisomode==3) ? psiAt(i,j,k) : 0.0;
            const double dcdx = (anisomode==3) ?
                                (chiP(i+1,j,k,ps0) - chiP(i-1,j,k,ps0))/(p->DXP[IP] + p->DXP[IM1])
                              + (nometric ? 0.0 : 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*(chiP(i,j,MIN(k+1,p->knoz-1),ps0) - chiP(i,j,MAX(k-1,0),ps0))/(p->DZP[KP] + p->DZP[KM1]))
                              :
                                aniso ?
                                (chiAt(i+1,j,k) - chiAt(i-1,j,k))/(p->DXP[IP] + p->DXP[IM1])
                              + (nometric ? 0.0 : 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*(chiAt(i,j,MIN(k+1,p->knoz-1)) - chiAt(i,j,MAX(k-1,0)))/(p->DZP[KP] + p->DZP[KM1]))
                              :
                                (Hs(d->FB[Ip1JK]) - Hs(d->FB[Im1JK]))/(p->DXP[IP] + p->DXP[IM1])
                              + (nometric ? 0.0 : 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*(Hs(d->FB[IJKp1]) - Hs(d->FB[IJKm1]))/(p->DZP[KP] + p->DZP[KM1]));
            double qv = ramp*fk*Us*dcdx;
            
            // NHF_SRC_VMATCH: q = d(chi V_x)/dx at constant z (fixed hull; a moving one: - u_body d(chi)/dx)
            if(vmatch)
            {
                const double cip = aniso ? chiAt(i+1,j,k) : Hs(d->FB[Ip1JK]);
                const double cim = aniso ? chiAt(i-1,j,k) : Hs(d->FB[Im1JK]);
                const double ckp = aniso ? chiAt(i,j,MIN(k+1,p->knoz-1)) : Hs(d->FB[IJKp1]);
                const double ckm = aniso ? chiAt(i,j,MAX(k-1,0)) : Hs(d->FB[IJKm1]);
                
                const double dcv = (cip*Vin(i+1,k) - cim*Vin(i-1,k))/(p->DXP[IP] + p->DXP[IM1])
                                 + (nometric ? 0.0 : 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*(ckp*Vin(i,k+1) - ckm*Vin(i,k-1))/(p->DZP[KP] + p->DZP[KM1]));
                
                qv = ramp*(dcv - u_fb(0)*dcdx);
            }
            
            // NHF_SRC_VMATCH=2, 3: q = div(chi V) at constant z
            if(vfield)
            {
                const int kp = MIN(k+1,p->knoz-1);
                const int km = MAX(k-1,0);
                const double dsg = (kp>km) ? (p->ZP[kp+marge] - p->ZP[km+marge]) : 1.0;
                
                auto cv = [&](int ii, int jj, int kk, std::vector<double> &F)
                {
                    return chiAt(ii,jj,kk)*F[IDX(ii,jj,kk)];
                };
                
                const double d1s = (cv(i,j,kp,VM1) - cv(i,j,km,VM1))/dsg;
                const double d2s = (cv(i,j,kp,VM2) - cv(i,j,km,VM2))/dsg;
                const double d3s = (cv(i,j,kp,VM3) - cv(i,j,km,VM3))/dsg;
                
                double dv = (cv(i+1,j,k,VM1) - cv(i-1,j,k,VM1))/(p->DXP[IP] + p->DXP[IM1]) + 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*d1s
                          + d3s/WL(i,j);
                
                if(p->j_dir==1)
                dv += (cv(i,j+1,k,VM2) - cv(i,j-1,k,VM2))/(p->DYP[JP] + p->DYP[JM1]) + 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*d2s;
                
                qv = ramp*dv;
            }
            
            // NHF_SRC_WL (factor, 1: on): the water line term of the Neumann-Kelvin representation of a surface piercing
            // hull, 4 pi phi = int_S sigma G dS - (Us^2/g) oint_WL sigma n_x G dy (Brard 1972). The sources alone are a
            // hull with a free surface inside (the water flows through it); the line sources -(Us^2/g) sigma n_x t_y on
            // the water line (sinks at the bow, sources at the stern) make up for it in the linear theory (Wigley,
            // Fr 0.267: C_w 1.14e-3 -> 0.83e-3, experiment 0.85e-3; Cases/WIGLEY/nk_line.py). With sigma = -Us n_x,
            // t_y = n_x/|n_h| and grad(chi) = -n delta the flux per horizontal area of the column is
            //      -(Us^3/g) (d(chi)/dx)^3 / |grad(chi)|^2        in the top layer
            if(wlf!=0.0 && k==p->knoz-1)
            {
                const double cy = (p->j_dir==0) ? 0.0 : (Hs(d->FB[IJp1K]) - Hs(d->FB[IJm1K]))/(p->DYP[JP] + p->DYP[JM1]);
                const double cz = (Hs(d->FB[IJK]) - Hs(d->FB[IJKm1]))/(p->DZP[KM1]*WL(i,j));
                const double g2 = dcdx*dcdx + cy*cy + cz*cz;
                
                if(g2>1.0e-12)
                qv -= wlf*fk*(Us*Us*Us/fabs(p->W22))*dcdx*dcdx*dcdx/g2/(p->DZN[KP]*WL(i,j));
            }
            
            // NHF_SRC_FB: the strength from the flow itself. Across the sheet the normal velocity jumps by sigma,
            // u_n(d) = u_e,n - sigma chi(d); no flow through the hull, u_e,n = 0, needs sigma = -u_n/chi. Relaxed
            // (stable for every chi, error halved per update for a flat sheet), with q = sigma |grad chi| and
            // u_n |grad chi| = -u.grad(chi):
            //      q <- (1 - chi) q + (u - u_body).grad(chi)
            // First update from q = 0: Hogner, q = u.grad(chi). Fixed point: div u = u.grad(ln chi), the water
            // outside does not cross the hull whatever the flow inside; no k1.
            if(fbk)
            {
                const double chi = Hs(d->FB[IJK]);
                double uf,vf,wf;
                target_velocity(p,false,uf,vf,wf);
                
                const double dcdy = (p->j_dir==0) ? 0.0 : (Hs(d->FB[IJp1K]) - Hs(d->FB[IJm1K]))/(p->DYP[JP] + p->DYP[JM1]);
                
                double dcdz;
                if(k==0)
                dcdz = (Hs(d->FB[IJKp1]) - chi)/(p->DZP[KP]*WL(i,j));
                else
                if(k==p->knoz-1)
                dcdz = (chi - Hs(d->FB[IJKm1]))/(p->DZP[KM1]*WL(i,j));
                else
                dcdz = (Hs(d->FB[IJKp1]) - Hs(d->FB[IJKm1]))/((p->DZP[KP] + p->DZP[KM1])*WL(i,j));
                
                // under-relaxed (NHF_SRC_FBW, default 0.1): with the full update the cells at the outer edge of the band
                // (chi -> 0) are neutrally stable and the strength grows on the collocated grid (2D ellipse: in 0.2 s)
                const double qn = (1.0-chi)*nhflow_srchull::q[IJK] + (U[IJK]-uf)*dcdx + (V[IJK]-vf)*dcdy + fbz*(W[IJK]-wf)*dcdz;
                
                qv = first ? fk*Us*dcdx : (1.0-fbw)*nhflow_srchull::q[IJK] + fbw*qn;
            }
            
            if(p->wet[IJ]!=1)
            qv = 0.0;
            
            nhflow_srchull::q[IJK] = qv;
            
            const double dV = p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);
            
            if(smove && qv!=0.0)
            {
                const double rx = p->pos_x() - c_(0);
                const double rz = p->pos_z() - c_(2);

                bz[5] += p->W1*qv*W[IJK]*dV;
                bz[6] += p->W1*qv*(rz*U[IJK] - rx*W[IJK])*dV;
                bz[7] += qv*dV;
            }
            
            Fx -= p->W1*qv*((1.0-nhflow_srchull::qv())*U[IJK] + nhflow_srchull::qv()*fk*nhflow_srchull::stream())*dV;
            Qp += MAX(qv,0.0)*dV;
            Qn += MIN(qv,0.0)*dV;
        }
        
        first = false;

        if(pheld)
        pgc->start4V(p,hd.data(),1);

        if(wallm>0)
        nhflow_bodyflux::wallmass_part(p,d,pgc,wallm);

        // NHF_SRC_WALL=5: the faces of the held cells
        if(wproj)
        srcwall_links(p,d,pgc,WL,U,V,W,FX,FY,FZ,alpha[iter]*p->dt);
        
        // NHF_SRC_DUMP: the sources of the first stage as text (x y z q dV), one file per rank, for checks
        static bool dumped = getenv("NHF_SRC_DUMP")==nullptr;
        
        if(!dumped)
        {
            dumped = true;
            
            char name[200];
            snprintf(name,200,"./REEF3D_NHFLOW_6DOF/REEF3D_srchull_q_%i.dat",p->mpirank);
            std::ofstream dump(name);
            dump.precision(10);
            
            LOOP
            if(fabs(nhflow_srchull::q[IJK])>1.0e-12)
            dump<<p->pos_x()<<" "<<p->pos_y()<<" "<<p->pos_z()<<" "<<nhflow_srchull::q[IJK]<<" "<<p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j)<<" "<<d->FB[IJK]<<endl;
        }
        
        {
            Fx = pgc->globalsum(Fx);
            Qp = pgc->globalsum(Qp);
            Qn = pgc->globalsum(Qn);
            Ffx = pgc->globalsum(Ffx);
            Ffz = pgc->globalsum(Ffz);

            // a band wider than the distance band of the ray casting (2D cylinder, band of 4 cells: 3 Dec 2026) or than the
            // half beam leaves no core: nothing is forced and the water goes through the hull (added mass 0.48 of the exact one)
            if(tfmode==2)
            {
                static bool saidf = false;
                
                if(!saidf)
                {
                    saidf = true;
                    nfc = pgc->globalisum(nfc);
                    
                    if(p->mpirank==0 && nfc==0)
                    std::cout<<"WARNING NHF_SRC_FORCE=2: no cell lies deeper than the band half width inside the hull, nothing is forced (band too wide?)"<<std::endl;
                }
            }
            
            if(nwall>0)
            {
                static bool saidw = false;

                if(!saidw)
                {
                    saidw = true;
                    nwc = pgc->globalisum(nwc);
                    nws = pgc->globalisum(nws);

                    if(p->mpirank==0 && nhflow_srchull::wrel() && nhflow_srchull::stream()!=0.0)
                    std::cout<<"WARNING NHF_SRC_WREL in a stream (NHF_SRC="<<nhflow_srchull::stream()<<" m/s): this option is for zero speed only, in a stream it gives a false drag, see nhflow_srchull.h"<<std::endl;

                    if(p->mpirank==0)
                    std::cout<<"NHF_SRC_WALL="<<nwall<<": "<<nwc<<" cells between the core and the hull surface held to the "<<((nwall==1 || nwall==4) ? "normal " : nwall==3 ? "normal velocity of the rigid hull and the tangential velocity of the core; " : "")<<"velocity of the rigid hull (offset "<<walld<<" m"<<(nwall==4 ? ", slip wall: "+std::to_string(nws)+" of them with the tangential velocity of the flow outside" : "")<<(walln==1 ? ", normal from the steeper one-sided differences" : "")<<(wallc==1 ? ", only above the core" : "")<<")"<<std::endl;
                }
            }
            
            // momentum budget: the water gets the forcing, the momentum of the source water (+q u, -Fx here) and the
            // momentum of the level reset of the pierced columns (X 13 1). In a steady flow the opposite of their sum
            // is the momentum the flow has lost at the hull: the resistance R_x, whatever happens to the waves further
            // away. R_z: the vertical force on the hull without the buoyancy at rest is not in this budget.
            // The kernel runs twice per stage, for the forcing before and the reforcing after the pressure projection:
            // both forcings count, the source and the level terms once per stage. Every stage counts with its weight in
            // the step: the forcing F_s adds alpha_s dt F_s to the output of stage s, of which the step keeps
            // 1/2, 1/2 (SSP-RK2) or 1/6, 1/6, 2/3 (SSP-RK3) of dt F_s. (The first stage alone is not the mean: forcing
            // and level reset of the two stages trade places from step to step, Wigley with X 13 1.)
            // One line per time step, written when the next step begins.
            // (x13_adt is set only on the ranks with pierced columns: alpha dt of the stage here)
            const double Fx13 = pgc->globalsum(nhflow_srchull::x13_mx)/(alpha[iter]*p->dt);
            const double Q13 = pgc->globalsum(nhflow_srchull::x13_dv)/(alpha[iter]*p->dt);
            
            static long step_last = -1;
            static int stage_last = -1;
            static double t_acc=0.0, Fx_acc=0.0, Qp_acc=0.0, Qn_acc=0.0, Ff_acc=0.0, F13_acc=0.0, Q13_acc=0.0, Ffs_acc[3]={0.0,0.0,0.0};
            const bool newstep = (long(p->count)!=step_last);
            const bool newstage = newstep || iter!=stage_last;
            const bool write = newstep && step_last>=0;
            const double t_w=t_acc, Fx_w=Fx_acc, Qp_w=Qp_acc, Qn_w=Qn_acc, Ff_w=Ff_acc, F13_w=F13_acc, Q13_w=Q13_acc;
            const double Ffs_w[3]={Ffs_acc[0],Ffs_acc[1],Ffs_acc[2]};
            
            const double wrk2[3]={0.5,0.5,0.0};
            const double wrk3[3]={1.0/6.0,1.0/6.0,2.0/3.0};
            const double ws = (p->A510==3) ? wrk3[MIN(iter,2)] : wrk2[MIN(iter,2)];
            
            if(newstep)
            {
                step_last = long(p->count);
                t_acc = p->simtime; Qp_acc = Qp; Qn_acc = Qn; Fx_acc = 0.0; Ff_acc = 0.0; F13_acc = 0.0; Q13_acc = 0.0;
                Ffs_acc[0] = Ffs_acc[1] = Ffs_acc[2] = 0.0;
            }
            
            if(newstage)
            {
                stage_last = iter;
                Fx_acc += ws*Fx;
                F13_acc += ws*Fx13;
                Q13_acc += ws*Q13;
            }
            
            Ff_acc += ws*Ffx;
            Ffs_acc[MIN(iter,2)] += Ffx;
            
            const double Rx = -(Ff_w - Fx_w + F13_w);

            // NHF_SRC_MOVE: REEF3D_srchull_z.dat, the budget in z and about the y axis through the origin of the body
            // (moments r_z F_x - r_x F_z). Forcing: both kernels of every stage with the weight of the stage, as F_forcing_x;
            // source water once per stage; momentum and volume of the forced cells at the first kernel of the step.
            // The pressure of the water on the forced cells is  d(P)/dt - F_forcing  where their velocity is uniform.
            if(smove)
            {
                pgc->globalsum(bz,8);

                static double fz_acc=0.0, my_acc=0.0, sz_acc=0.0, sy_acc=0.0, q_acc=0.0, snap[4]={0.0,0.0,0.0,0.0};
                const double fz_w=fz_acc, my_w=my_acc, sz_w=sz_acc, sy_w=sy_acc, q_w=q_acc;
                const double snap_w[4]={snap[0],snap[1],snap[2],snap[3]};

                if(newstep)
                {
                    fz_acc = my_acc = sz_acc = sy_acc = q_acc = 0.0;
                    snap[0] = bz[1]; snap[1] = bz[2]; snap[2] = bz[3]; snap[3] = bz[4];
                }

                if(newstage)
                {
                    sz_acc += ws*bz[5];
                    sy_acc += ws*bz[6];
                    q_acc += ws*bz[7];
                }

                fz_acc += ws*Ffz;
                my_acc += ws*bz[0];

                if(p->mpirank==0)
                {
                    static std::ofstream outz;

                    if(!outz.is_open())
                    {
                        outz.open("./REEF3D_NHFLOW_6DOF/REEF3D_srchull_z.dat");
                        outz.precision(9);
                        outz<<"time \t F_forcing_z \t M_forcing_y \t P_forced_z \t L_forced_y \t mass_forced \t mass_x_forced \t S_source_z \t S_source_y \t Q_net"<<endl;
                    }

                    if(write)
                    outz<<t_w<<" \t "<<fz_w<<" \t "<<my_w<<" \t "<<snap_w[0]<<" \t "<<snap_w[1]<<" \t "<<snap_w[2]<<" \t "<<snap_w[3]<<" \t "<<sz_w<<" \t "<<sy_w<<" \t "<<q_w<<endl;
                }
            }
            
            if(p->mpirank==0)
            {
                static std::ofstream out;
                
                if(!out.is_open())
                {
                    out.open("./REEF3D_NHFLOW_6DOF/REEF3D_srchull.dat");
                    out<<"time \t Fx_Lagally \t Q_sources \t Q_sinks \t F_forcing_x \t F_level_x \t R_x \t F_forcing_stage1 \t F_forcing_stage2 \t Q_level"<<endl;
                }
                
                if(write)
                out<<t_w<<" \t "<<Fx_w<<" \t "<<Qp_w<<" \t "<<Qn_w<<" \t "<<Ff_w<<" \t "<<F13_w<<" \t "<<Rx<<" \t "<<Ffs_w[0]<<" \t "<<Ffs_w[1]<<" \t "<<Q13_w<<endl;
            }
        }
        
        return;
    }
    
    // X 15 11: direct forcing with cell and face fractions and the body in the pressure projection
    // (the wavemaker, X 10 4, with the forcing of X 15 4)
    if(p->X15==11 && !wavemaker)
    {
    forcing_kernel_fraction(p,d,pgc,U,V,W,FX,FY,FZ,WL,iter,wavemaker);
    return;
    }
    
    // Calculate forcing fields
    double H, uf, vf, wf;
    
    double du,dv,dw,udotn;
    double beta;   // 0.0 = free slip (tangential preserved), 1.0 = no slip
    
    if(p->X15==0)
    beta=1.0;
    
    if(p->X15>=1)
    beta=0.0;
    
    
    if(p->X15==0)
    LOOP
    {
        H = Hsolidface_nhflow(p,d,0,0,0);
        
        target_velocity(p,wavemaker,uf,vf,wf);
         
        d->FHB[IJK] = MIN(d->FHB[IJK] + H, 1.0); 
        
        FX[IJK] += H*(uf - U[IJK])/(alpha[iter]*p->dt);
        FY[IJK] += H*(vf - V[IJK])/(alpha[iter]*p->dt);
        FZ[IJK] += H*(wf - W[IJK])/(alpha[iter]*p->dt);
    }
    
    // X 15 3: as X 15 1, but only the cells inside the body are forced. A body moving through the
    // grid at speed (towed or self-propelled ship) otherwise pushes the water in the forcing band ahead
    // of the bow up to the body velocity; that water passes under the hull and is carried along with it.
    // X 15 5: as X 15 1 with the sharp switch at FB = 0 (full forcing for FB <= 0, normal-weighted outside),
    // the forcing before the shell ramp was introduced (9ce616dab)
    // X 15 6 / 7: the forcing of X 15 1 / 3; the body faces are reflective walls in the HLL fluxes (nhflow_HLL.cpp)
    if(p->X15==1 || p->X15==3 || p->X15==5 || p->X15==6 || p->X15==7)
    LOOP
    {
        H = Hsolidface_nhflow(p,d,0,0,0);
        
        target_velocity(p,wavemaker,uf,vf,wf);
         
        d->FHB[IJK] = MIN(d->FHB[IJK] + H, 1.0); 
        
        if((p->X15==3 || p->X15==7) && d->FB[IJK]>=0.0)
        continue;
        
    // Normal vectors calculation 
        if(p->geo_curv==1)
        fbnormal_curv(p,d,nx,ny);
        else
        {
		nx = -(d->FB[Ip1JK] - d->FB[Im1JK])/(p->DXP[IP] + p->DXP[IM1])
            - 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);
        
        if(p->j_dir==0)
        ny = 0.0;
        
        if(p->j_dir==1)
		ny = -(d->FB[IJp1K] - d->FB[IJm1K])/(p->DYP[JP] + p->DYP[JM1])
            - 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);
        }
            
		nz = -(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP]*WL(i,j) + p->DZP[KM1]*WL(i,j));

		norm = sqrt(nx*nx + ny*ny + nz*nz);
                
		nx /= norm > 1.0e-20 ? norm : 1.0e20;
		ny /= norm > 1.0e-20 ? norm : 1.0e20;
		nz /= norm > 1.0e-20 ? norm : 1.0e20;
        
        
        // full forcing inside the body, normal-weighted forcing (tangential velocity kept) outside,
        // ramped over a thin shell |FB| < dsh around the surface. A sharp switch at FB = 0 jumps
        // for cell centres on or next to the surface (a flat side through a row of cell centres):
        // the smallest rotation moves the row partly inside and partly outside, and the jump in
        // the forcing kicks a symmetric hull into sway and yaw.
        // X 15 5: the sharp switch at FB = 0 (2D cases and grid-aligned hulls, where the kick does not
        // arise; reproduces the floating-body motions of the code before the ramp)
        double sb;
        
        if(p->X15==5)
        sb = d->FB[IJK]<=0.0 ? 1.0 : 0.0;
        
        else
        {
        const double dsh = 0.25*Hpsi_nhflow(p,d);
        const double tb = MIN(MAX(0.5*(1.0 - d->FB[IJK]/dsh), 0.0), 1.0);
        sb = tb*tb*(3.0 - 2.0*tb);
        }
        
        FX[IJK] += (sb + (1.0-sb)*fabs(nx))*H*(uf - U[IJK])/(alpha[iter]*p->dt);
        FY[IJK] += (sb + (1.0-sb)*fabs(ny))*H*(vf - V[IJK])/(alpha[iter]*p->dt);
        FZ[IJK] += (sb + (1.0-sb)*fabs(nz))*H*(wf - W[IJK])/(alpha[iter]*p->dt);
    
    }
    
    
    if(p->X15==2)
    LOOP
    {
        H = Hsolidface_nhflow(p,d,0,0,0);
        
        d->FHB[IJK] = MIN(d->FHB[IJK] + H, 1.0); 
        
        target_velocity(p,wavemaker,uf,vf,wf);
        
        du = uf - U[IJK];
        dv = vf - V[IJK];
        dw = wf - W[IJK];
        
        if(d->FB[IJK] < 0.0)
        {
            // interior of the body: enforce the full rigid-body velocity
            FX[IJK] += H*du/(alpha[iter]*p->dt);
            FY[IJK] += H*dv/(alpha[iter]*p->dt);
            FZ[IJK] += H*dw/(alpha[iter]*p->dt);
        }
         
        else
        {
            // Normal vectors calculation 
            if(p->geo_curv==1)
            fbnormal_curv(p,d,nx,ny);
            else
            {
            nx = -(d->FB[Ip1JK] - d->FB[Im1JK])/(p->DXP[IP] + p->DXP[IM1])
                - 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);
                
            if(p->j_dir==0)
            ny = 0.0;
            
            if(p->j_dir==1)
            ny = -(d->FB[IJp1K] - d->FB[IJm1K])/(p->DYP[JP] + p->DYP[JM1])
                - 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);
            }
                
            nz = -(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP]*WL(i,j) + p->DZP[KM1]*WL(i,j));

            norm = sqrt(nx*nx + ny*ny + nz*nz);
                    
            if(norm > 1.0e-10)
            {
            nx /= norm;
            ny /= norm;
            nz /= norm;
            
            udotn = nx*du + ny*dv + nz*dw;
            
            FX[IJK] += H*(beta*du + (1.0-beta)*udotn*nx)/(alpha[iter]*p->dt);
            FY[IJK] += H*(beta*dv + (1.0-beta)*udotn*ny)/(alpha[iter]*p->dt);
            FZ[IJK] += H*(beta*dw + (1.0-beta)*udotn*nz)/(alpha[iter]*p->dt);
            }
            
            else
            {
            // degenerate gradient (flat level set): fall back to full forcing
            FX[IJK] += H*du/(alpha[iter]*p->dt);
            FY[IJK] += H*dv/(alpha[iter]*p->dt);
            FZ[IJK] += H*dw/(alpha[iter]*p->dt);
            }
        }
    
    }
    
    // X 15 4: normal projection outside the body (as X 15 2), ramped over the thin shell |FB| < dsh of X 15 1:
    //   F = H [sb du + (1 - sb)(du.n) n] / (alpha dt CPORNH)
    // sb = 1 inside the body (full rigid-body velocity), 0 outside (only the normal velocity is imposed,
    // the tangential velocity is kept). Unlike the component weighting |n_i| of X 15 1, the projection does
    // not depend on the orientation of the hull to the grid (rolled hull, bilges): the tangential velocity
    // outside is not damped. Unlike the sharp switch of X 15 2 at FB = 0, the forcing stays continuous when
    // the hull moves across cell centres. On grid-aligned faces X 15 1 and 4 are identical.
    // The forcing is divided by CPORNH as in nhflow_forcing::solid_forcing, so that the body velocity is
    // fully imposed also inside a porous structure (without porous media CPORNH = 1).
    if(p->X15==4 || (p->X15==11 && wavemaker))
    LOOP
    {
        H = Hsolidface_nhflow(p,d,0,0,0);
        
        d->FHB[IJK] = MIN(d->FHB[IJK] + H, 1.0); 
        
        if(H<=0.0)
        continue;
        
        target_velocity(p,wavemaker,uf,vf,wf);
        
        du = uf - U[IJK];
        dv = vf - V[IJK];
        dw = wf - W[IJK];
        
        const double dsh = 0.25*Hpsi_nhflow(p,d);
        const double tb = MIN(MAX(0.5*(1.0 - d->FB[IJK]/dsh), 0.0), 1.0);
        double sb = tb*tb*(3.0 - 2.0*tb);
        
        nx=ny=nz=0.0;
        udotn=0.0;
        
        if(sb<1.0)
        {
            // Normal vectors calculation 
            if(p->geo_curv==1)
            fbnormal_curv(p,d,nx,ny);
            else
            {
            nx = -(d->FB[Ip1JK] - d->FB[Im1JK])/(p->DXP[IP] + p->DXP[IM1])
                - 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);
                
            if(p->j_dir==0)
            ny = 0.0;
            
            if(p->j_dir==1)
            ny = -(d->FB[IJp1K] - d->FB[IJm1K])/(p->DYP[JP] + p->DYP[JM1])
                - 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);
            }
                
            nz = -(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP]*WL(i,j) + p->DZP[KM1]*WL(i,j));

            norm = sqrt(nx*nx + ny*ny + nz*nz);
            
            if(norm > 1.0e-10)
            {
            nx /= norm;
            ny /= norm;
            nz /= norm;
            
            udotn = nx*du + ny*dv + nz*dw;
            }
            
            // degenerate gradient (flat level set): fall back to full forcing
            else
            sb = 1.0;
        }
        
        const double fac = H/(alpha[iter]*p->dt*CPORNH);
        
        FX[IJK] += fac*(sb*du + (1.0-sb)*udotn*nx);
        FY[IJK] += fac*(sb*dv + (1.0-sb)*udotn*ny);
        FZ[IJK] += fac*(sb*dw + (1.0-sb)*udotn*nz);
    }
   
    pgc->start5V(p,d->FHB,50);
}
    
void sixdof_obj_nhflow::fbnormal_curv(lexer *p, fdm_nhf *d, double &gx, double &gy)
{
    // curvilinear grid (G 50): the horizontal part of -grad(FB) at the cell (i,j,k), the gradient along the sigma
    // level by the chain rule on the cell centres, then the sigma correction (sigx, sigy are physical)
    double fx,fy;
    p->geo_grad(i,j,d->FB[Ip1JK],d->FB[Im1JK],d->FB[IJp1K],d->FB[IJm1K],fx,fy);
    const double fs = (d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);

    gx = -fx - 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*fs;
    gy = -fy - 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*fs;
}

double sixdof_obj_nhflow::Hpsi_nhflow(lexer *p, fdm_nhf *d)
{
    // half width of the smoothed Heaviside of the direct forcing (as in Hsolidface_nhflow)
    if(p->geo_curv==1)
    return p->A526*p->geo_width(i,j);

    if(p->j_dir==0)
    return p->A526*p->DXN[IP];
    
    return p->A526*hull_width(p,d);
}

// horizontal width of the cell across the hull: DXN and DYN weighted with the normal (gradient of FB), the smaller one
// under the keel. It was their mean: with cells long along the hull the forcing reached far into the water. Moored
// cylinder R 0.05 m across a flume, dx 0.01 m, dy 0.15 m: a half width of 0.088 m, the heave
// period 0.7 s instead of 0.52 s and no damping left at dt 0.002 s (one cell across the flume, and now: 0.52 s, damped).
double sixdof_obj_nhflow::hull_width(lexer *p, fdm_nhf *d)
{
    const double dx = p->DXN[IP], dy = p->DYN[JP];
    
    if(fabs(dx-dy)<=1.0e-9*dx)
    return 0.5*(dx + dy);
    
    const double fs = (d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);
    const double gx = (d->FB[Ip1JK] - d->FB[Im1JK])/(p->DXP[IP] + p->DXP[IM1]) + 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*fs;
    const double gy = (d->FB[IJp1K] - d->FB[IJm1K])/(p->DYP[JP] + p->DYP[JM1]) + 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*fs;
    const double gz = fs/MAX(d->WL(i,j),1.0e-6);
    const double g2 = gx*gx + gy*gy + gz*gz;
    
    if(g2<=1.0e-20)
    return MIN(dx,dy);
    
    return (gx*gx*dx + gy*gy*dy + gz*gz*MIN(dx,dy))/g2;
}

double sixdof_obj_nhflow::Hsolidface_nhflow(lexer *p, fdm_nhf *d, int aa, int bb, int cc)
{
    double psi, H, phival_fb;
    
    if(p->j_dir==0)
    psi = p->A526*(1.0/1.0)*(p->DXN[IP] + 0.0*p->DZN[KP]*p->WL[IJ]);
    
    if(p->j_dir==1)
    psi = p->A526*hull_width(p,d);

    // curvilinear grid (G 50): the physical mean width of the cell
    if(p->geo_curv==1)
    psi = p->A526*p->geo_width(i,j);


    // Construct solid heaviside function
    phival_fb = d->FB[IJK];
    
    if(-phival_fb > psi)
    H = 1.0;

    if(-phival_fb < -psi)
    H = 0.0;

    if(fabs(phival_fb)<=psi)
    H = 0.5*(1.0 + (-phival_fb)/psi + (1.0/PI)*sin((PI*(-phival_fb))/psi));
    
    return H;
}

// X 15 11: direct forcing with the body in the pressure projection
//
//   fraction    kap of every cell: the part of the cell inside the body, from the signed distance FB of the
//               cell centre and its gradient, kap = 1/2 - FB/|(nx dx, ny dy, nz dz)| limited to 0..1 (exact
//               for the faces of the hull along the grid). It changes linearly while the surface moves through
//               the cell: no switching of cells, the volume of the body on the grid is that of the hull.
//   forcing     u = u* + tau (u_b - u*), tau = max(2 kap - 1, 0): only where the cell centre is inside the
//               hull, the rigid-body velocity in the cells of the body; continuous in the position of the hull.
//               The vertical velocity below the hull only from 3/4 of the cell in the body on, growing (explicit step).
//               The cells with their centre in the water are not forced: the body acts on them through the
//               fluxes of its faces and the pressure. A forcing of their normal velocity with the fraction
//               works against the projection, which has made the water flow around the hull: the pressure then
//               holds a part that only balances the forcing, and the pressure loads a mean force (a box free in
//               waves of 2 s drifted downwave with 4 times the drift force of its reflected and transmitted
//               waves, the mean force on the fixed box of 2 m in waves of 1.4 s was 63 % of that of its waves,
//               now 93 %). The reaction of the forcing as a load on the body did not help: the heave decay and
//               the mean force on the fixed box got worse.
//               Open: a box free in waves of 2 s (H 0.04 m) still gains about 0.002 m/s2 downwave, 3 times the
//               drift force of its waves (NHFLOW Floating validation 04).
//   projection  open fractions of the links of the Poisson equation: 1 - kap of the cell for the vertical
//               link through it (W of the cell), 1 - the fraction of the face from the mean FB of its two
//               cells for the horizontal links (d->MBX, MBY, MBZ; nhflow_membrane_beta.h, link mode). The
//               pressure correction then does not move water through the body, the pressure below the hull
//               follows from the normal velocity of the hull (its added mass is in the pressure), and the
//               Dirichlet condition at the top of a column covered by the body does not reach the water below.
//               The nodes inside the body hold no pressure (nhflow_membrane_row).
//   fluxes      the faces of the body carry the body through their closed part, in the divergence of the
//               projection, the continuity flux and the momentum fluxes (nhflow_bodyflux.h, nhflow_HLL.cpp)
//   level       the water level of the columns covered by the body is that of the surrounding free surface
//               (nhflow_fsf_body, as X 13 1)
//   The velocity is not forced again after the projection (the projected field keeps its continuity).
//   Loads: 6DOF_obj_nhflow_forces_stl.cpp, coupling: 6DOF_obj_nhflow_addedmass.cpp
//
//   Not yet: mesh refinement (G 1), curvilinear grids (G 50), the semi-implicit time step (A 510 11-13), several
//   bodies; checkpoints restart with the added mass and the acceleration of the first step after the restart
double sixdof_obj_nhflow::cellfraction_nhflow(lexer *p, fdm_nhf *d, slice &WL, double &ex, double &ey, double &ez)
{
    double gx,gy,gz;
    
    if(p->geo_curv==1)
    fbnormal_curv(p,d,gx,gy);
    else
    {
    gx = -(d->FB[Ip1JK] - d->FB[Im1JK])/(p->DXP[IP] + p->DXP[IM1])
        - 0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);
    
    gy = 0.0;
    
    if(p->j_dir==1)
    gy = -(d->FB[IJp1K] - d->FB[IJm1K])/(p->DYP[JP] + p->DYP[JM1])
        - 0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP] + p->DZP[KM1]);
    }
    
    const double wl = MAX(WL(i,j),1.0e-6);
    
    gz = -(d->FB[IJKp1] - d->FB[IJKm1])/(p->DZP[KP]*wl + p->DZP[KM1]*wl);
    
    const double g = sqrt(gx*gx + gy*gy + gz*gz);
    
    const double dx = p->geo_curv==1 ? p->geo_width(i,j) : p->DXN[IP];
    const double dy = p->geo_curv==1 ? p->geo_width(i,j) : p->DYN[JP];
    const double dz = p->DZN[KP]*wl;
    
    // away from the surface (FB at the limit of its band) or a degenerate gradient: inside or outside
    if(g<0.1)
    {
    ex = ey = ez = 0.0;
    return d->FB[IJK]<0.0 ? 1.0 : 0.0;
    }
    
    ex = gx/g;
    ey = gy/g;
    ez = gz/g;
    
    // width of the cell in the direction of the normal. With the sum of the sides, |nx| dx + |ny| dy + |nz| dz (a
    // plane through a box cell), the cells at an edge of the hull, where the normal of the distance points along the
    // diagonal, stay open by a part although they lie inside: nodes with nearly closed links, whose pressure is
    // not determined by the water. With the length of (nx dx, ny dy, nz dz) the fraction is exact for the faces
    // along the grid and 1 in the cells at the edges
    const double w = sqrt(ex*ex*dx*dx + (p->j_dir==1 ? ey*ey*dy*dy : 0.0) + ez*ez*dz*dz);
    
    const double kap = MIN(MAX(0.5 - d->FB[IJK]/w, 0.0), 1.0);
    
    // no cells and links that are open or closed by less than 1 %: their pressure nodes are nearly without water
    return kap>0.99 ? 1.0 : (kap<0.01 ? 0.0 : kap);
}

// Source hull with the slip wall inside the pressure projection (NHF_SRC_WALL=5, nhflow_srchull.h). The kernel has marked the
// held cells (the forced core and the wall cells between it and the hull surface) with the open fraction bmin in d->MBETA.
// Here the links of the Poisson matrix and of the velocity correction (nhflow_membrane_beta.h, link mode): a face of a held
// cell is closed, the vertical link through a held cell is closed; every other link is open. The closed faces carry a
// prescribed velocity in the divergence of the projection (d->FBUX, FBUY, FBWZ; nhflow_bodyflux::rhs). The wall of the
// projection is the staircase of the faces between held cells and water; nodes between two held cells hold no pressure.
//
// NHF_SRC_WALLS (default 0): the sources next to the wall.
// 0: all sources stay as with NHF_SRC_WALL=4: the projection works on u - chi S in every cell (nhflow_srchull::cv1-3), the
//    water level and the momentum keep q. The closed faces then carry velocities of that field, target - chi S. Only the
//    projection differs from NHF_SRC_WALL=4: it leaves the held cells alone and takes their velocity as given.
// 1: chi S and q zero in the water cells within two cells of a held cell, unchanged in the held cells; faces carry the
//    targets themselves. Unstable (job 1849653: every 2D cylinder case, u and w grow from the start): the water level and
//    the momentum then see half of the sources.
// 2: as 1 and zero in the held cells too: no sources near the wall at all (only at thin ends without held cells).
//
// NHF_SRC_WALLU (default 1): what the closed faces carry.
// 0: the normal velocity of the hull at the face. The wall of the projection is then the staircase itself: the water has to
//    go around every step, and a body in a steady stream gets the drag of the plain direct forcing (2D cylinder, exact 0:
//    F_x 700-1000 N per 1.05 m against 170-250 N with NHF_SRC_WALL=4; job 1849646, without any sources).
// 1: the velocity the held cell is forced to (its target: the normal velocity of the hull and the tangential velocity of the
//    water outside, the slip wall of NHF_SRC_WALL=4), as the velocity of the face; between two held cells their mean. The
//    water along a hull that is oblique to the grid then passes through the faces of the steps as the flow tangent to the hull
//    does; no flow through the hull surface to the order of the cell size. The divergence of a water cell next to the hull
//    takes this face velocity instead of the mean of its own and the held cell: both sets of every-other cells of the
//    collocated divergence are tied to the wall.
// 2: the mean of the two cells of the face, as at an open face: the divergence of NHF_SRC_WALL=4, only the pressure
//    correction of the held cells is left out. Not a wall: the flux of a closed face is then whatever the water cell
//    brings, and the held cell behind it has no continuity equation (2D cylinder, job 1849659: clean and independent of
//    the time step, but the drag of the hull without the wall).
// 3: the held cells as cells with a given velocity in the usual projection. The faces between a held cell and a water
//    cell are half open (mobility 1/2: of the two cells of the face only the water cell is corrected), the held cells
//    next to the water keep their pressure nodes and their continuity equations (met by the water cells around them),
//    the held cells take no correction and the water cells the plain wide gradient (nhflow_membrane_gradx). Divergence as
//    with 2. This is what NHF_SRC_WALL=4 converges to if forcing and projection are repeated within the step.
// 4: as 1, but the faces between a held cell and the water (and the vertical links of the held cells) carry the flow outside
//    continued into the held cell: the normal velocity of the hull and the full tangential velocity of the water at the probe
//    point of the cell. Why: the target of a held wall cell is the blend chi F + (1 - chi) u_e, in the field of the
//    projection (1 - chi) u_e,tan + the hull: with the band of 0.8 cells chi is about 0.9 in these cells, and with 1 the
//    faces of the steps carry a tenth of the flow along the hull. The projection then sees the staircase nearly as with 0
//    (2D cylinder, exact 0: F_x 1300-2200 N with 1, 700-1000 N with 0, 150-260 N with NHF_SRC_WALL=4). With u_e the water
//    passes through the faces of the steps as the flow tangent to the hull does, what a step takes in through its x face
//    leaves through its z face.
// U, V, W: the velocity before this forcing, FX, FY, FZ the forcing, adt = alpha dt: target = U + adt FX in the held cells.
void sixdof_obj_nhflow::srcwall_links(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL, double *U, double *V, double *W, 
                                      double *FX, double *FY, double *FZ, double adt)
{
    const double bmin = 1.0e-4;
    static const int wallu = getenv("NHF_SRC_WALLU")!=nullptr ? atoi(getenv("NHF_SRC_WALLU")) : 1;
    static const int walls = getenv("NHF_SRC_WALLS")!=nullptr ? atoi(getenv("NHF_SRC_WALLS")) : 0;
    const bool shifted = (walls==0 && !nhflow_srchull::cv1.empty());
    
    pgc->start4V(p,d->MBETA,1);
    
    LOOP
    {
        d->MBZ[IJK] = d->MBETA[IJK];
        d->MBX[IJK] = 1.0;
        d->MBY[IJK] = 1.0;
        d->FBUX[IJK] = 0.0;
        d->FBUY[IJK] = 0.0;
        d->FBWZ[IJK] = 0.0;
        
        if(p->wet[IJ]==0)
        continue;
        
        // normal velocity of the hull at the centres of the x and y faces, vertical velocity at the cell centre
        // (as forcing_kernel_fraction)
        const double ry = p->pos_y() - c_(1);
        const double rx = p->pos_x() - c_(0);
        
        d->FBWZ[IJK] = u_fb(2) + u_fb(3)*ry - u_fb(4)*rx;
        
        if(p->wet[Ip1J]==1)
        d->FBUX[IJK] = u_fb(0) + u_fb(4)*(0.5*(p->ZSP[IJK] + p->ZSP[Ip1JK]) - c_(2)) - u_fb(5)*ry;
        
        if(p->j_dir==1 && p->wet[IJp1]==1)
        d->FBUY[IJK] = u_fb(1) + u_fb(5)*rx - u_fb(3)*(0.5*(p->ZSP[IJK] + p->ZSP[IJp1K]) - c_(2));
        
        // NHF_SRC_WALLU=3: half open between a held cell and a water cell
        if(p->wet[Ip1J]==1 && p->flag4[Ip1JK]>0 && (d->MBETA[IJK]<0.5 || d->MBETA[Ip1JK]<0.5))
        d->MBX[IJK] = (wallu==3 && (d->MBETA[IJK]<0.5)!=(d->MBETA[Ip1JK]<0.5)) ? 0.5 : bmin;
        
        if(p->j_dir==1 && p->wet[IJp1]==1 && p->flag4[IJp1K]>0 && (d->MBETA[IJK]<0.5 || d->MBETA[IJp1K]<0.5))
        d->MBY[IJK] = (wallu==3 && (d->MBETA[IJK]<0.5)!=(d->MBETA[IJp1K]<0.5)) ? 0.5 : bmin;
    }
    
    // columns near the hull
    for(int q=0; q<p->imax*p->jmax; ++q)
    d->FBNEAR[q] = 0;
    
    LOOP
    if(d->MBETA[IJK]<1.0)
    d->FBNEAR[IJ] = 1;
    
    pgc->gcsl_start4Vint(p,d->FBNEAR,1);
    
    for(int qn=0; qn<nhflow_bodyflux::nnear; ++qn)
    {
        SLICELOOP4
        if(d->FBNEAR[IJ]==0 && (d->FBNEAR[Ip1J]==1 || d->FBNEAR[Im1J]==1 
           || (p->j_dir==1 && (d->FBNEAR[IJp1]==1 || d->FBNEAR[IJm1]==1))))
        d->FBNEAR[IJ] = 2;
        
        SLICELOOP4
        if(d->FBNEAR[IJ]==2)
        d->FBNEAR[IJ] = 1;
        
        pgc->gcsl_start4Vint(p,d->FBNEAR,1);
    }
    
    if(wallu>=1)
    {
        static std::vector<double> UT,VT,WT;
        const size_t nn3 = size_t(p->imax)*p->jmax*(p->kmax+2);
        
        UT.assign(nn3,0.0);
        VT.assign(nn3,0.0);
        WT.assign(nn3,0.0);
        
        LOOP
        {
            UT[IJK] = U[IJK] + adt*FX[IJK] - (shifted ? nhflow_srchull::cv1[IJK] : 0.0);
            VT[IJK] = V[IJK] + adt*FY[IJK] - (shifted ? nhflow_srchull::cv2[IJK] : 0.0);
            WT[IJK] = W[IJK] + adt*FZ[IJK] - (shifted ? nhflow_srchull::cv3[IJK] : 0.0);
        }
        
        pgc->start4V(p,UT.data(),1);
        pgc->start4V(p,VT.data(),1);
        pgc->start4V(p,WT.data(),1);
        
        // 4: the faces between a held cell and the water and the vertical links of the held cells carry the flow continued
        // into the held cell (wue1-3, kernel) where it has one
        const bool ue = (wallu==4 && wueon.size()==nn3);
        
        if(ue)
        {
            pgc->start4V(p,wue1.data(),1);
            pgc->start4V(p,wue2.data(),1);
            pgc->start4V(p,wue3.data(),1);
            pgc->start4V(p,wueon.data(),1);
        }
        
        const bool fmean = (wallu==2 || wallu==3);
        
        auto fv = [&](int q, const std::vector<double> &T, const std::vector<double> &E) {return (ue && wueon[q]>0.5) ? E[q] : T[q];};
        
        LOOP
        if(p->wet[IJ]==1)
        {
            const bool h0 = d->MBETA[IJK]<0.5;
            
            if(h0)
            d->FBWZ[IJK] = fv(IJK,WT,wue3);
            
            if(d->MBX[IJK]<1.0)
            {
                const bool h1 = d->MBETA[Ip1JK]<0.5;
                d->FBUX[IJK] = (fmean || (h0 && h1)) ? 0.5*(UT[IJK] + UT[Ip1JK]) : (h0 ? fv(IJK,UT,wue1) : fv(Ip1JK,UT,wue1));
            }
            
            if(d->MBY[IJK]<1.0)
            {
                const bool h1 = d->MBETA[IJp1K]<0.5;
                d->FBUY[IJK] = (fmean || (h0 && h1)) ? 0.5*(VT[IJK] + VT[IJp1K]) : (h0 ? fv(IJK,VT,wue2) : fv(IJp1K,VT,wue2));
            }
        }
    }
    
    // The wall in the fluxes of the water level and the momentum (NHF_SRC_WALLP bits 2, 4; nhflow_bodyflux.h, nhflow_HLL).
    // The projection works on u - chi S, the fluxes on u, and the source q of the water level is the divergence of chi S
    // with the mean of two cells as the face value. The closed faces therefore carry two velocities: the one above for the
    // projection (kept in nhflow_srchull::wfx, wfy) and that plus the mean chi S of the two cells for the fluxes (d->FBUX,
    // FBUY): flux and q then leave the water level of a column next to the hull what the projection made divergence free,
    // and the faces are walls for the water although the stream of the sources passes through them. A wall for the fluxes
    // is every face of a held cell, with NHF_SRC_WALLU=3 too (half open in the projection only); there the face has the
    // mean velocity of its two cells as they are (-1), the held cell is a cell of the projection.
    // Why the fluxes: a face between a held cell and the water is otherwise a face between two columns of water with their
    // own levels and velocities; a wave at the hull raises the level outside, and the difference drives water and momentum
    // through the face into the hull (the dam break of the HLL flux). 2D box in waves, exact reflection 1: 0.46-0.60 with
    // the projection alone, 1.01 with the fluxes (job 1849659).
    // The mirror state of the momentum fluxes is taken about wfx + chi S of the water cell (nhflow_bodyflux::mux): the
    // jump term of the HLL flux, c D (u_water - u_wall) with c = sqrt(g D), then compares both in the field of the
    // projection. About d->FBUX it would see the difference of chi S between the face and the cell, in a stream of 1 m/s
    // and 4 m depth 2.8 m2/s2 against a dynamic pressure of 0.5.
    if((nhflow_srchull::wallp()&6)!=0)
    {
        std::vector<double> &wfx = nhflow_srchull::wfx;
        std::vector<double> &wfy = nhflow_srchull::wfy;
        std::vector<double> &fcx = nhflow_srchull::fcx;
        std::vector<double> &fcy = nhflow_srchull::fcy;
        const size_t nn3 = size_t(p->imax)*p->jmax*(p->kmax+2);
        
        wfx.assign(nn3,0.0);
        wfy.assign(nn3,0.0);
        fcx.assign(nn3,1.0);
        fcy.assign(nn3,1.0);
        
        LOOP
        if(p->wet[IJ]==1)
        {
            if(d->MBX[IJK]<1.0)
            {
                wfx[IJK] = d->FBUX[IJK];
                fcx[IJK] = d->MBX[IJK]>0.25 ? -1.0 : 0.0;
                
                if(shifted)
                d->FBUX[IJK] += 0.5*(nhflow_srchull::cv1[IJK] + nhflow_srchull::cv1[Ip1JK]);
            }
            
            if(d->MBY[IJK]<1.0)
            {
                wfy[IJK] = d->FBUY[IJK];
                fcy[IJK] = d->MBY[IJK]>0.25 ? -1.0 : 0.0;
                
                if(shifted)
                d->FBUY[IJK] += 0.5*(nhflow_srchull::cv2[IJK] + nhflow_srchull::cv2[IJp1K]);
            }
        }
        
        pgc->start4V(p,wfx.data(),1);
        pgc->start4V(p,wfy.data(),1);
        pgc->start4V(p,fcx.data(),1);
        pgc->start4V(p,fcy.data(),1);
    }
    
    pgc->start4V(p,d->MBZ,1);
    pgc->start4V(p,d->MBX,1);
    pgc->start4V(p,d->MBY,1);
    pgc->start4V(p,d->FBUX,1);
    pgc->start4V(p,d->FBUY,1);
    pgc->start4V(p,d->FBWZ,1);
    
    // NHF_SRC_WALLS=1, 2: no sources next to the wall. chi S (the field the projection takes off, nhflow_srchull::cv1-3) and q
    // (water level, momentum) are set to zero in the water cells within two cells of a held cell, with 2 in the held cells
    // too. Rows of the hull without held cells (thin ends with NHF_SRC_WALLC=1) keep their sources and stay as without the
    // wall.
    if(walls>=1 && !nhflow_srchull::cv1.empty())
    {
        static std::vector<double> N1,N2;
        const size_t nn3 = size_t(p->imax)*p->jmax*(p->kmax+2);
        
        N1.assign(nn3,0.0);
        N2.assign(nn3,0.0);
        
        auto spread = [&](const double *A, std::vector<double> &B)
        {
            LOOP
            {
                double m = 0.0;
                
                for(int di=-1; di<=1; ++di)
                for(int dj=(p->j_dir==1 ? -1 : 0); dj<=(p->j_dir==1 ? 1 : 0); ++dj)
                for(int dk=-1; dk<=1; ++dk)
                {
                    const int kk = MIN(MAX(k+dk,0),p->knoz-1);
                    m = MAX(m, A[(i+di-p->imin)*p->jmax*p->kmax + (j+dj-p->jmin)*p->kmax + kk-p->kmin]);
                }
                
                B[IJK] = m;
            }
            
            pgc->start4V(p,B.data(),1);
        };
        
        LOOP
        N2[IJK] = d->MBETA[IJK]<0.5 ? 1.0 : 0.0;
        
        pgc->start4V(p,N2.data(),1);
        
        spread(N2.data(),N1);
        spread(N1.data(),N2);
        
        std::vector<double> &c1 = nhflow_srchull::cv1;
        std::vector<double> &c2 = nhflow_srchull::cv2;
        std::vector<double> &c3 = nhflow_srchull::cv3;
        
        LOOP
        if((d->MBETA[IJK]>0.5 || walls==2) && N2[IJK]>0.5)
        {
            c1[IJK] = c2[IJK] = c3[IJK] = 0.0;
            
            if(!nhflow_srchull::q.empty())
            nhflow_srchull::q[IJK] = 0.0;
        }
        
        pgc->start4V(p,c1.data(),1);
        pgc->start4V(p,c2.data(),1);
        pgc->start4V(p,c3.data(),1);
    }
    
    // NHF_SRC_DIAG = n (test hook, 5 Dec 2026): every n-th call the cell with the largest velocity before the forcing and
    // the held cell with the largest target, each printed by the rank that owns it
    static const int diag = getenv("NHF_SRC_DIAG")!=nullptr ? atoi(getenv("NHF_SRC_DIAG")) : 0;
    static int ndiag = 0;
    
    if(diag>0 && (ndiag++ % diag)==0)
    {
        double vm = 0.0, tm = 0.0;
        int iv = 0, jv = 0, kv = 0, it = 0, jt = 0, kt = 0;
        
        LOOP
        if(p->wet[IJ]==1)
        {
            const double v = sqrt(U[IJK]*U[IJK] + V[IJK]*V[IJK] + W[IJK]*W[IJK]);
            
            if(v>vm)
            {vm = v; iv = i; jv = j; kv = k;}
            
            if(d->MBETA[IJK]<0.5)
            {
                const double t = sqrt(pow(U[IJK] + adt*FX[IJK],2.0) + pow(V[IJK] + adt*FY[IJK],2.0) + pow(W[IJK] + adt*FZ[IJK],2.0));
                
                if(t>tm)
                {tm = t; it = i; jt = j; kt = k;}
            }
        }
        
        const double vg = pgc->globalmax(vm);
        const double tg = pgc->globalmax(tm);
        
        auto say = [&](const char *what, int ii, int jj, int kk)
        {
            i = ii; j = jj; k = kk;
            
            std::cout<<"NHF_SRC_DIAG "<<what<<" call "<<ndiag<<" t "<<p->simtime<<" rank "<<p->mpirank<<" ijk "<<i<<" "<<j<<" "<<k<<" of "<<p->knox<<" "<<p->knoy<<" "<<p->knoz
                     <<" xyz "<<p->pos_x()<<" "<<p->pos_y()<<" "<<p->ZSP[IJK]<<" FB "<<d->FB[IJK]<<" WL "<<WL(i,j)
                     <<" U "<<U[IJK]<<" "<<V[IJK]<<" "<<W[IJK]<<" target "<<U[IJK] + adt*FX[IJK]<<" "<<V[IJK] + adt*FY[IJK]<<" "<<W[IJK] + adt*FZ[IJK]
                     <<" held c,w,e,s,n,b,t "<<(d->MBETA[IJK]<0.5)<<(d->MBETA[Im1JK]<0.5)<<(d->MBETA[Ip1JK]<0.5)<<(d->MBETA[IJm1K]<0.5)<<(d->MBETA[IJp1K]<0.5)<<(d->MBETA[IJKm1]<0.5)<<(d->MBETA[IJKp1]<0.5)
                     <<" MBX w,e "<<d->MBX[Im1JK]<<" "<<d->MBX[IJK]<<" MBY s,n "<<d->MBY[IJm1K]<<" "<<d->MBY[IJK]<<" MBZ b,c "<<d->MBZ[IJKm1]<<" "<<d->MBZ[IJK]
                     <<" wet w,e,s,n "<<p->wet[Im1J]<<p->wet[Ip1J]<<p->wet[IJm1]<<p->wet[IJp1]<<" near "<<d->FBNEAR[IJ]
                     <<" chiS "<<(nhflow_srchull::cv1.empty() ? 0.0 : nhflow_srchull::cv1[IJK])<<" "<<(nhflow_srchull::cv2.empty() ? 0.0 : nhflow_srchull::cv2[IJK])<<" "<<(nhflow_srchull::cv3.empty() ? 0.0 : nhflow_srchull::cv3[IJK])<<std::endl;
        };
        
        if(vm>=vg && vg>0.0)
        say("largest velocity",iv,jv,kv);
        
        if(tm>=tg && tg>0.0)
        say("largest target of a held cell",it,jt,kt);
    }
    
    static bool said = false;
    
    if(!said)
    {
        said = true;
        
        int nc = 0, nx = 0;
        
        LOOP
        {
            if(d->MBETA[IJK]<0.5)
            ++nc;
            
            if((d->MBETA[IJK]<0.5) != (d->MBETA[Ip1JK]<0.5))
            ++nx;
        }
        
        nc = pgc->globalisum(nc);
        nx = pgc->globalisum(nx);
        
        if(p->mpirank==0)
        std::cout<<"NHF_SRC_WALL=5: the slip wall inside the pressure projection, "<<nc<<" held cells closed, "<<nx<<" x faces between them and the water; NHF_SRC_WALLP="<<nhflow_srchull::wallp()<<", NHF_SRC_WALLU="<<wallu<<", NHF_SRC_WALLS="<<walls<<std::endl;
    }
}

void sixdof_obj_nhflow::fraction_ini(lexer *p, fdm_nhf *d)
{
    const int n = p->imax*p->jmax*(p->kmax+2);
    
    double **mb[] = {&d->MBETA,&d->MCHI,&d->MRCX,&d->MRCY,&d->MBX,&d->MBY,&d->MBZ};
    
    if(FNX==nullptr)
    {
    p->Darray(FNX,n);
    p->Darray(FNY,n);
    p->Darray(FNZ,n);
    }
    
    if(d->FBUX==nullptr)
    {
    p->Darray(d->FBUX,n);
    p->Darray(d->FBUY,n);
    p->Darray(d->FBWZ,n);
    p->Darray(d->FBDU,n);
    p->Darray(d->FBDV,n);
    p->Iarray(d->FBNEAR,p->imax*p->jmax);
    }
    
    // open fractions of the links (the mobilities of nhflow_membrane_beta.h, link mode) and the face corrections
    // of the last projection, 1 and 0 away from the body
    for(int q=0; q<7; ++q)
    if(*mb[q]==nullptr)
    {
        p->Darray(*mb[q],n);
        
        for(int m=0; m<n; ++m)
        (*mb[q])[m] = (q==1 || q==2 || q==3) ? 0.0 : 1.0;
    }
    
    d->MPROJ = 1;
}

void sixdof_obj_nhflow::forcing_kernel_fraction(lexer *p, fdm_nhf *d, ghostcell *pgc, 
                             double *U, double *V, double *W, double *FX, double *FY, double *FZ, slice &WL, int iter, bool wavemaker)
{
    // smallest open fraction of a link: the Poisson equation stays regular inside the body
    const double bmin = 1.0e-4;
    
    double uf,vf,wf,ex,ey,ez;
    
    fraction_ini(p,d);
    
    // acceleration of the time step (the loads of prescribed degrees of freedom, force_calc_stl)
    if(iter==0 && !fraction_reforce && p->simtime!=tfd_)
    {
        if(tfd_>=0.0 && p->simtime>tfd_)
        afd_ = (u_fb - ufd_)/(p->simtime - tfd_);
        
        ufd_ = u_fb;
        tfd_ = p->simtime;
    }
    
    LOOP
    {
        ex = ey = ez = 0.0;
        
        const double kap = (p->wet[IJ]==1) ? cellfraction_nhflow(p,d,WL,ex,ey,ez) : 0.0;
        
        FNX[IJK] = ex;
        FNY[IJK] = ey;
        FNZ[IJK] = ez;
        
        d->FHB[IJK] = MIN(d->FHB[IJK] + kap, 1.0);
        d->MBETA[IJK] = MAX(1.0 - kap, bmin);
        d->MBZ[IJK] = d->MBETA[IJK];
        
        // (beside fixed solids with open faces their forcing of the stage is in it)
        if(!d->openship || fraction_reforce)
        {
        d->FBDU[IJK] = 0.0;
        d->FBDV[IJK] = 0.0;
        }
        
        // forcing only where the cell centre is inside the hull
        if(kap<=0.5 || fraction_reforce)
        continue;
        
        target_velocity(p,wavemaker,uf,vf,wf);
        
        // a cut cell with up to 3/4 of its volume in the body: the water in it slips along the hull. Its target is the
        // velocity of the body plus the tangential velocity of the water relative to the body, from the neighbour cell
        // on the water side along the normal. Forced to the velocity of the body alone (no slip), the cut cells
        // dragged the water along a curved hull with the body: below the keel of a semicircle in forced heave the
        // acceleration of the water was 13 % above Frank's potential flow (now 6.5 %), the heave added mass of the
        // KVLCC2-like hull 12 % above strip theory (now 4 %). The cells beyond 3/4 keep the full forcing without
        // slip: with slip in all cut cells (full or half), or with a weaker forcing of the cells beyond 0.65, 0.7 or
        // 0.8 of the volume, the hull in the current of the ship frame formed jets of up to 17 m/s in the cut cells
        // within the first second. Ship Hydrodynamics validations 59 and 60.
        if(kap<0.75 && !wavemaker)
        slip_velocity(p,U,V,W,ex,ey,ez,uf,vf,wf);
        
        double du = uf - U[IJK];
        double dv = vf - V[IJK];
        double dw = wf - W[IJK];
        
        // a cell cut by a fixed solid as well: from the velocity after the forcing of that solid
        if(d->openship && d->QMB[IJ]<1.0)
        {
        const double adt = alpha[iter]*p->dt*CPORNH;
        du -= adt*FX[IJK];
        dv -= adt*FY[IJK];
        dw -= adt*FZ[IJK];
        }
        
        // below a hull (normal near the vertical) the vertical velocity of a cut cell is that of the water in its open part,
        // the projection takes the flux of the cell from it (b W + (1 - b) w_b, nhflow_bodyflux.h): no vertical forcing up to 3/4 of the
        // volume in the body, from there to 1 it comes in linearly. The forcing worked against the projection: box in heave
        // with its bottom in a cell -1 to +9 % of Frank's added mass, now within 2 %. (For the x and y faces rc_carry takes the
        // forcing out.) Beside the walls of a hull the forcing stays, weight n_z^2: it holds back the water in the strip between
        // the wall and the face of the cell, the wave pressure below the bottom is too low by up to 20 % where the wall lies
        // in the far half of a cell (28 x 6.5 m, dx 3 m). But without it a barge of 20 m under way over a step of the bed drew the
        // water down in these strips at 5 m/s, and in the slivers beside a vessel free in waves it ran at 6 m/s.
        // The semi-implicit step (A 534) keeps the full forcing.
        if(p->A534!=1 && !wavemaker)
        dw *= 1.0 - ez*ez*(1.0 - MIN(MAX(4.0*kap - 3.0,0.0),1.0));
        
        const double tau = 2.0*kap - 1.0;
        const double fac = 1.0/(alpha[iter]*p->dt*CPORNH);

        // EXPERIMENT (ahmet_dev_ship, environment variable NHF_SLIP, not an input parameter yet): the cut cells
        // with their centre inside the hull (0.5 < kap < 1) hold water that slides along the hull. Forcing all
        // components towards the body velocity takes its tangential momentum (a no-slip wall for an inviscid
        // flow: a wake behind the body). 1: only the normal component is forced, 2: the cut cells are not forced
        static const int slip = getenv("NHF_SLIP")!=nullptr ? atoi(getenv("NHF_SLIP")) : 0;

        if(slip>=1 && kap<1.0)
        {
            if(slip==2)
            continue;

            const double dn = du*ex + dv*ey + dw*ez;

            d->FBDU[IJK] = tau*dn*ex;
            d->FBDV[IJK] = tau*dn*ey;

            FX[IJK] += fac*tau*dn*ex;
            FY[IJK] += fac*tau*dn*ey;
            FZ[IJK] += fac*tau*dn*ez;
            continue;
        }
        
        d->FBDU[IJK] = (d->openship ? d->FBDU[IJK] : 0.0) + tau*du;
        d->FBDV[IJK] = (d->openship ? d->FBDV[IJK] : 0.0) + tau*dv;
        
        FX[IJK] += fac*tau*du;
        FY[IJK] += fac*tau*dv;
        FZ[IJK] += fac*tau*dw;
    }
    
    pgc->start5V(p,d->FHB,50);
    pgc->start4V(p,d->MBETA,1);
    pgc->start4V(p,d->MBZ,1);
    pgc->start4V(p,FNX,1);
    pgc->start4V(p,FNY,1);
    pgc->start4V(p,FNZ,1);
    
    // open fractions of the horizontal links
    LOOP
    {
        d->MBX[IJK] = 1.0;
        d->MBY[IJK] = 1.0;
        d->FBUX[IJK] = 0.0;
        d->FBUY[IJK] = 0.0;
        d->FBWZ[IJK] = 0.0;
        
        if(p->wet[IJ]==0)
        continue;
        
        const double dz = p->DZN[KP]*MAX(WL(i,j),1.0e-6);
        
        // normal velocity of the body at the centres of the x and y faces, vertical velocity at the cell centre
        {
        const double ry = p->pos_y() - c_(1);
        const double rx = p->pos_x() - c_(0);
        
        d->FBWZ[IJK] = u_fb(2) + u_fb(3)*ry - u_fb(4)*rx;
        
        if(p->wet[Ip1J]==1)
        d->FBUX[IJK] = u_fb(0) + u_fb(4)*(0.5*(p->ZSP[IJK] + p->ZSP[Ip1JK]) - c_(2)) - u_fb(5)*ry;
        
        if(p->j_dir==1 && p->wet[IJp1]==1)
        d->FBUY[IJK] = u_fb(1) + u_fb(5)*rx - u_fb(3)*(0.5*(p->ZSP[IJK] + p->ZSP[IJp1K]) - c_(2));
        }
        
        if(p->wet[Ip1J]==1 && p->flag4[Ip1JK]>0)
        d->MBX[IJK] = linkfraction_nhflow(d->FB[IJK],d->FB[Ip1JK],d->MBETA[IJK],d->MBETA[Ip1JK],
                                          (p->j_dir==1 ? 0.5*fabs(FNY[IJK]+FNY[Ip1JK])*p->DYN[JP] : 0.0) + 0.5*fabs(FNZ[IJK]+FNZ[Ip1JK])*dz, bmin);
        
        if(p->j_dir==1 && p->wet[IJp1]==1 && p->flag4[IJp1K]>0)
        d->MBY[IJK] = linkfraction_nhflow(d->FB[IJK],d->FB[IJp1K],d->MBETA[IJK],d->MBETA[IJp1K],
                                          0.5*fabs(FNX[IJK]+FNX[IJp1K])*p->DXN[IP] + 0.5*fabs(FNZ[IJK]+FNZ[IJp1K])*dz, bmin);
    }
    
    // columns near the body
    for(int q=0; q<p->imax*p->jmax; ++q)
    d->FBNEAR[q] = 0;
    
    LOOP
    if(d->MBETA[IJK]<1.0)
    d->FBNEAR[IJ] = 1;
    
    pgc->gcsl_start4Vint(p,d->FBNEAR,1);
    
    for(int qn=0; qn<nhflow_bodyflux::nnear; ++qn)
    {
        SLICELOOP4
        if(d->FBNEAR[IJ]==0 && (d->FBNEAR[Ip1J]==1 || d->FBNEAR[Im1J]==1 
           || (p->j_dir==1 && (d->FBNEAR[IJp1]==1 || d->FBNEAR[IJm1]==1))))
        d->FBNEAR[IJ] = 2;
        
        SLICELOOP4
        if(d->FBNEAR[IJ]==2)
        d->FBNEAR[IJ] = 1;
        
        pgc->gcsl_start4Vint(p,d->FBNEAR,1);
    }
    
    // no pressure at the nodes inside the body (between two cells of the body)
    LOOP
    if(k>0 && d->MBZ[IJK]<=bmin && d->MBZ[IJKm1]<=bmin)
    d->P[FIJK] = 0.0;
    
    pgc->start4V(p,d->MBX,1);
    pgc->start4V(p,d->MBY,1);
    pgc->start4V(p,d->FBUX,1);
    pgc->start4V(p,d->FBUY,1);
    pgc->start4V(p,d->FBWZ,1);
    
    // the faces of the walls at the lower end of x and y (of the cell in front of the first one) are open for the links as
    // those at the upper end, and at rest; the exchange of the ghost cells copies the first inner face
    LOOP
    {
        if(p->flag4[Im1JK]<0)
        {
        d->MBX[Im1JK] = 1.0;
        d->FBUX[Im1JK] = 0.0;
        }
        
        if(p->j_dir==1 && p->flag4[IJm1K]<0)
        {
        d->MBY[IJm1K] = 1.0;
        d->FBUY[IJm1K] = 0.0;
        }
    }
    
    // with the fixed solids beside the body
    if(d->openship)
    nhflow_bodyflux::add_fixed(p,d,pgc,bmin);
}

// X 15 11: add the tangential velocity of the water relative to the body to the target (uf,vf,wf) of the cut cell
// (i,j,k), from the neighbour cell on the water side along the normal e (into the body); no change if that neighbour
// lies outside the layers or in a dry column
void sixdof_obj_nhflow::slip_velocity(lexer *p, double *U, double *V, double *W, double ex, double ey, double ez,
                                      double &uf, double &vf, double &wf)
{
    const int di = -(int)lround(ex);
    const int dj = p->j_dir==1 ? -(int)lround(ey) : 0;
    const int dk = -(int)lround(ez);
    
    if(k+dk<0 || k+dk>=p->knoz)
    return;
    
    const int i0 = i, j0 = j, k0 = k;
    
    i = i0+di;
    j = j0+dj;
    k = k0+dk;
    
    const bool wet = p->wet[IJ]==1;
    const double un = U[IJK], vn = V[IJK], wn = W[IJK];
    
    i = i0;
    j = j0;
    k = k0;
    
    if(!wet)
    return;
    
    const double rx = un - uf, ry = vn - vf, rz = wn - wf;
    const double rn = rx*ex + ry*ey + rz*ez;
    
    uf += rx - rn*ex;
    vf += ry - rn*ey;
    wf += rz - rn*ez;
}

double sixdof_obj_nhflow::linkfraction_nhflow(double fa, double fb, double ba, double bb, double w, double bmin)
{
    // the face between two cells: FB at its centre from the two cell centres, w the change of FB over the face
    // (the components of the normal in the plane of the face times its sides). The open fraction of the face is the
    // part with FB > 0. A face parallel to the surface (w = 0) would switch when the surface passes it: the face
    // is open by at most twice the open fraction of its cells, so that it closes linearly while the surface
    // moves through the last half cell in front of it.
    if(ba>=1.0 && bb>=1.0)
    return 1.0;
    
    const double fm = 0.5*(fa + fb);
    const double af = w>1.0e-12 ? MIN(MAX(0.5 + fm/w, 0.0), 1.0) : (fm>0.0 ? 1.0 : 0.0);
    
    const double b = MIN(af, MIN(2.0*MIN(ba,bb), 1.0));
    
    return b>0.99 ? 1.0 : (b<0.01 ? bmin : b);
}
