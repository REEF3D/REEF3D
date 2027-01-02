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

#include"nhflow_HLL.h"
#include"nhflow_bodyflux.h"
#include"lexer.h"
#include"ghostcell.h"
#include"fdm_nhf.h"
#include"nhflow_solid_flux.h"
#include"nhflow_membrane_beta.h"
#include"slice.h"
#include"patchBC_interface.h"
#include"nhflow_reconstruct_hires.h"
#include"nhflow_signal_speed.h"
#include"vrans.h"
#include"nhflow_flux_face.h"
#include"nhflow_srchull.h"
#include"nhflow_curv.h"
#include<vector>
#include<cstdlib>

nhflow_HLL::nhflow_HLL (lexer *p, ghostcell *ppgc, patchBC_interface *ppBC) 
{
    pgc = ppgc;
    pBC = ppBC;
    
    // A 511 2: HLLC (see hllc_sweep_x/y); on the curvilinear grid (G 50) the momentum components are
    // not face-normal/tangential, there the HLL flux is used
    hllc = (p->A511==2 && p->geo_curv!=1) ? 1 : 0;
}

nhflow_HLL::~nhflow_HLL()
{
}

void nhflow_HLL::precalc(lexer* p, fdm_nhf* d, int ipolL, slice &eta)
{
}

void nhflow_HLL::start(lexer *&p, fdm_nhf *&d, int ipol, slice &eta, double *FH)
{
    if(ipol==1)
    aij_U(p,d,1,eta);

    if(ipol==2 && p->j_dir==1)
    aij_V(p,d,2,eta);

    if(ipol==3)
    aij_W(p,d,3,eta);
    
    if(ipol==4)
    aij_E(p,d,4);
}

// ---------------------------------------------------------------------------
// Fused flux build + HLL: the left/right physical fluxes of a face are
// evaluated on the fly (nhflow_flux_face.h) instead of being stored in and
// re-read from four full 3D arrays. Only the fluxes of the branch that is
// taken are evaluated.
//   FL,FR : physical flux left/right of the face
//   DQ    : (qR - qL), the jump of the conserved variable
// ---------------------------------------------------------------------------
namespace
{
// X 15 3 (fb != nullptr): at a face between a cell inside a floating body (FB < 0) and a fluid cell,
// the momentum flux is the physical flux of the fluid side only. The forced body velocity is then
// neither carried nor diffused (HLL jump term) into the water next to the hull.
// X 15 6, 7 (fb != nullptr, kind >= 0): the face is a reflective wall that moves with the body. The
// body side is the mirror state of the fluid side about the normal body velocity ub (same depth and
// level, normal velocity 2 ub - u, tangential velocity kept), as at a domain wall, and the flux is the
// HLL flux of the pair (wave speeds min/max(u_L, u_R) -/+ sqrt(g D)):
//   kind 0  continuity          F_D, = D ub for a fluid at the wall velocity, 0 at a wall at rest
//   kind 1  normal momentum     HLL of D u^2 + the pressure terms of the fluid side
//   kind 2  tangential momentum F_D times the tangential velocity of the fluid cell
// ub is the velocity of the body cell (forced to the body velocity). For a wall at rest the normal
// momentum flux is F_fluid +- S UH_fluid, S = |u| + sqrt(g D), and the other two are 0.
// kind -1: X 15 3 (and X 15 6, 7 on the curvilinear grid)
inline double mirror_flux(lexer *p, int kind, bool fluid_left, double Ff, double uhf, double uf, double ub, double D, double phif)
{
    D = MAX(D,0.0);
    
    const double um = 2.0*ub - uf;
    const double uL = fluid_left ? uf : um;
    const double uR = fluid_left ? um : uf;
    const double c  = sqrt(fabs(p->W22)*D);
    const double SL = MIN(uL,uR) - c;
    const double SR = MAX(uL,uR) + c;
    const double qL = D*uL;
    const double qR = D*uR;
    
    // pressure terms of the physical flux of the fluid side (hydrostatic, bed slope, porosity)
    const double Pt = Ff - uhf*uf;
    const double FL = qL*uL + Pt;
    const double FR = qR*uR + Pt;
    
    double FD, FM;
    
    if(SL>=0.0)
    {
    FD = qL;
    FM = FL;
    }
    
    else
    if(SR<=0.0)
    {
    FD = qR;
    FM = FR;
    }
    
    else
    {
    const double denom = SR-SL;
    FD = (SR*qL - SL*qR)/denom;
    FM = (SR*FL - SL*FR + SL*SR*(qR - qL))/denom;
    }
    
    if(kind==0)
    return FD;
    
    if(kind==1)
    return FM;
    
    return FD*phif;
}


// X 15 11, normal momentum at the faces near the body (d->FBNEAR): the continuity flux FE of the layer (the face velocity
// of the projection on the open part of the face, the velocity of the body on the closed part, nhflow_bodyflux.h) times the
// velocity of the water on the side it comes from, as the tangential momentum, and the pressure terms: b their mean of the
// two sides on the open part, 1 - b that of the side of the water (left or right) on the closed part. On the open part the
// jump of the momentum is damped with cs, the speed of the shortest waves of the grid (2 dx) in deep water, sqrt(g dx/pi).
//
// Before, the open part had the HLL flux and the closed part the HLL flux of a reflective wall (mirror_flux). Their jump
// term damps with the speed of the long wave, c = sqrt(g D), a viscosity of c dx/2. In deep water c is far above the speed of
// the waves (24 m/s against 11 m/s for waves of 7 s in 60 m of water; cs is 3 m/s with dx = 3 m), and at the hull the velocity
// is not smooth on the grid: around the edge of the keel, at the wall itself, and over the whole depth below the edge of the
// hull, where the water level moves on one side and not on the other and the discharge has a kink. The jump term took these
// for fronts and damped the motion of the water beside the hull: the hull reflected less than it should. Fixed box, 27 m
// wide, 6.5 m draught, 60 m of water, waves of 7 s, dx = 3 m: reflected 0.93, now 0.97 (exact 0.98).
// Without the term, cs = 0, the water in the slits between a ship and the walls of a deep lock chamber starts to swing (side
// force of the ship 0.15 to 1.5 kN over 100 s; with cs it decays as before).
// The momentum has to move with the flux of the continuity: with the flux u^2 of the face states in its place single cells
// at the ends of a hull gained speed, du/dt = 0.4 u^2, up to 240 m/s. The closed part carries no momentum but that of the
// body, along a wall (the side of a hull) as across it.
inline double nhflow_bodyface_normal(double FE, double FL, double FR, double qL, double uL, double qR, double uR, double por, double b, bool left, double cs)
{
    const double r = 1.0/(por*por);
    const double PL = FL - qL*uL*r;
    const double PR = FR - qR*uR*r;
    
    return FE*(FE>=0.0 ? uL : uR)*r + 0.5*b*(PL + PR - cs*(qR - qL)) + (1.0-b)*(left ? PL : PR);
}

// Source-hull wall (NHF_SRC_WALL=5): the closed part of a face reflects the velocity of the water only as far as the wall
// faces the face. share = n_f^2, n_f the component of the unit wall normal (the gradient of FB at the cell of the water)
// along the face normal (dir 0: x, 1: y)
inline double nhflow_bodyface_share(lexer *p, fdm_nhf *d, const double *fb, int i, int j, int k, int dir)
{
    const int marge = increment::marge;
    const double gx = (fb[Ip1JK]-fb[Im1JK])/(p->DXP[IP]+p->DXP[IM1]);
    const double gy = p->j_dir==1 ? (fb[IJp1K]-fb[IJm1K])/(p->DYP[JP]+p->DYP[JM1]) : 0.0;
    const double gz = (fb[IJKp1]-fb[IJKm1])/((p->DZP[KP]+p->DZP[KM1])*MAX(d->WL(i,j),1.0e-6));
    const double g2 = gx*gx + gy*gy + gz*gz;
    
    if(g2<1.0e-12)
    return 1.0;
    
    return (dir==0 ? gx*gx : gy*gy)/g2;
}

template<class FL, class FR, class DQ>
inline void hll_sweep_x(lexer *p, fdm_nhf *d, double *F, FL fl, FR fr, DQ dq_in, const double *fb=nullptr, int kind=-1, const double *phic=nullptr, int split=0)
{
    int i,j,k;
    const int marge = increment::marge;
    
    // EXPERIMENT NHF_HLLD = factor on the jump term of the HLL flux (default 1). The jump term is a dissipation with the
    // celerity sqrt(g D) of the whole depth; deep-water waves (k D >> 1) travel much slower, and at 18 cells per wave
    // length they lose 2 % of their amplitude per wave length (Cases/forcing_tests, ls_*).
    static const double hlld = getenv("NHF_HLLD")!=nullptr ? atof(getenv("NHF_HLLD")) : 1.0;
    
    // EXPERIMENT (ahmet_dev_ship, environment variable NHF_BSPLIT = theta_min >= 0, not an input parameter yet):
    // the jump term of the HLL flux of the normal momentum, SL SR/(SR-SL) dq ~ -c/2 dq with c = sqrt(g D) of the whole
    // water column, acts in every layer: a viscosity c dx/2 on the layer velocities wherever the reconstruction is
    // not smooth (next to a body), although only the depth mean of the flow travels with c. The jump is split into
    // its depth mean (kept, the gravity wave) and the deviation of the layer from it, which is only advected and is
    // scaled with theta = min(1, theta_min + |u|/c).
    static const double thmin = getenv("NHF_BSPLIT")!=nullptr ? atof(getenv("NHF_BSPLIT")) : -1.0;
    const bool bs = (split==1 && thmin>=0.0);
    static std::vector<double> bar;
    
    if(bs)
    {
        const int marge = increment::marge;
        
        bar.assign(p->imax*p->jmax,0.0);
        
        ULOOP
        bar[IJ] += dq_in(i,j,k)*p->DZN[KP];
    }
    
    auto dq = [&](int i, int j, int k)
    {
        const double v = dq_in(i,j,k);
        
        if(!bs)
        return v;
        
        const double c = MAX(0.5*(d->Sn[IJK] - d->Ss[IJK]),1.0e-10);
        const double th = MIN(1.0, thmin + 0.5*fabs(d->Sn[IJK] + d->Ss[IJK])/c);
        
        return bar[IJ] + th*(v - bar[IJ]);
    };
    
    // X 15 11: the faces of the body with their open fractions, F = b F_HLL + (1 - b) F_wall, the wall the
    // reflective wall of X 15 6 with the normal velocity of the body at the face (nhflow_bodyflux.h), reflecting the
    // velocity of the water by the share of the wall normal along the face normal (nhflow_bodyface_share)
    // Source hull with the wall in the fluxes (NHF_SRC_WALL=5, NHF_SRC_WALLP bit 4): faces open (1) or closed, 0 with the
    // velocity of the face in the field u of the fluxes (d->FBUX), -1 with the mean velocity of the two cells
    const double *ap = (fb!=nullptr && kind>=0 && nhflow_bodyflux::mom(p,d)) ? nhflow_bodyflux::fox(d) : nullptr;
    // the wall of the source hull alone (not X 15 11): the mirror flux at its closed faces (below)
    const bool sw = ap!=nullptr && !nhflow_bodyflux::active(p,d);
    const bool srcw = !nhflow_srchull::wfx.empty();

    // X 15 11, tangential momentum near the body: the continuity flux of the layer times the velocity of the cell it
    // comes from (as the HLLC flux, A 511 2, with the cell values). The HLL flux exchanges the tangential momentum
    // of the two cells with the gravity wave speed, a viscosity of c dx/2: across the face at the edge of the keel
    // the water below the hull, which moves with it, drags the water beside the hull along (heave added mass of a
    // box in forced motion 1.26 instead of 1.14 of the displaced mass, Frank 0.975); and the continuity flux near the
    // body is the one of the projection.
    // NHF_SRC_WALLP bit 8: only at the closed faces, with the velocity of the water cell whatever the direction (what
    // comes out of a held cell has the velocity of the water there, not that of the held cell); open faces the HLL flux
    const int *nb = (ap!=nullptr && kind==2 && phic!=nullptr) ? d->FBNEAR : nullptr;
    const bool nbc = sw && (nhflow_srchull::wallp()&8)!=0;
    const bool nojump = (nhflow_srchull::wallp()&16)!=0;
    
    // normal momentum near the body: nhflow_bodyface_normal
    const int *nm = (ap!=nullptr && !sw && kind==1) ? d->FBNEAR : nullptr;
    
    ULOOP
    {
        if(nm!=nullptr && (nm[IJ]==1 || nm[Ip1J]==1))
        {
            F[IJK] = nhflow_bodyface_normal(d->FEx[IJK],fl(i,j,k),fr(i,j,k),d->UHs[IJK],d->Us[IJK],d->UHn[IJK],d->Un[IJK],PORVALNH1,ap[IJK],fb[IJK]>=fb[Ip1JK],MIN(sqrt(fabs(p->W22)*p->DXP[IP]/PI),d->Sn[IJK]));
            continue;
        }
        
        if(nb!=nullptr && (nb[IJ]==1 || nb[Ip1J]==1) && (!nbc || ap[IJK]<1.0))
        {
            if(nbc)
            F[IJK] = d->FEx[IJK]*(fb[IJK]>=fb[Ip1JK] ? phic[IJK] : phic[Ip1JK])/(PORVALNH1*PORVALNH1);
            else
            F[IJK] = d->FEx[IJK]*(d->FEx[IJK]>=0.0 ? phic[IJK] : phic[Ip1JK])/(PORVALNH1*PORVALNH1);
            continue;
        }
        
        // the source-hull wall alone: the mirror flux at its closed faces
        if(sw && ap[IJK]<1.0)
        {
                const double SL = d->Ss[IJK];
                const double SR = d->Sn[IJK];
                double Fo;
                
                if(SL>=0.0)
                Fo = fl(i,j,k);
                
                else
                if(SR<=0.0)
                Fo = fr(i,j,k);
                
                else
                {
                double denom = SR-SL;
                denom = fabs(denom)>1.0e-10?denom:1.0e10;
                
                Fo = (SR*fl(i,j,k) - SL*fr(i,j,k) + SR*SL*dq(i,j,k))/denom;
                }
                
                const bool left = fb[IJK]>=fb[Ip1JK];
                double ub;

                if(srcw)
                ub = nhflow_bodyflux::mux(d,d->U,nhflow_srchull::wfx,nhflow_srchull::cv1,d->FBUX,ap[IJK],IJK,IJK,Ip1JK,left ? IJK : Ip1JK);

                else
                {
                const double sh = nhflow_bodyface_share(p,d,fb,left?i:i+1,j,k,0);
                ub = sh*d->FBUX[IJK] + (1.0-sh)*(left ? d->Us[IJK] : d->Un[IJK]);
                }

                const double ao = MAX(ap[IJK],0.0);
                double Fw;

                // NHF_SRC_WALLP bit 16: normal momentum without the jump term of the mirror pair, the pressure terms of the
                // water side and its own momentum carried by the flux of the face
                if(nojump && kind==1)
                Fw = fb[IJK]>=fb[Ip1JK] ? fl(i,j,k) - d->UHs[IJK]*d->Us[IJK] + MAX(d->Ds(i,j),0.0)*ub*d->Us[IJK]
                                        : fr(i,j,k) - d->UHn[IJK]*d->Un[IJK] + MAX(d->Dn(i,j),0.0)*ub*d->Un[IJK];
                else
                Fw = fb[IJK]>=fb[Ip1JK] ? mirror_flux(p,kind,true, kind==1?fl(i,j,k):0.0,d->UHs[IJK],d->Us[IJK],ub,d->Ds(i,j),phic!=nullptr?phic[IJK]:0.0)
                                        : mirror_flux(p,kind,false,kind==1?fr(i,j,k):0.0,d->UHn[IJK],d->Un[IJK],ub,d->Dn(i,j),phic!=nullptr?phic[Ip1JK]:0.0);
                
                F[IJK] = ao*Fo + (1.0 - ao)*Fw;
                continue;
        }
        
        if(ap==nullptr && fb!=nullptr && ((fb[IJK]<0.0) != (fb[Ip1JK]<0.0)))
        {
        if(kind>=0)
        F[IJK] = fb[IJK]>=0.0 ? mirror_flux(p,kind,true, kind==1?fl(i,j,k):0.0,d->UHs[IJK],d->Us[IJK],d->U[Ip1JK],d->Ds(i,j),phic!=nullptr?phic[IJK]:0.0)
                              : mirror_flux(p,kind,false,kind==1?fr(i,j,k):0.0,d->UHn[IJK],d->Un[IJK],d->U[IJK],d->Dn(i,j),phic!=nullptr?phic[Ip1JK]:0.0);
        else
        F[IJK] = fb[IJK]<0.0 ? fr(i,j,k) : fl(i,j,k);
        continue;
        }
        
        const double SL = d->Ss[IJK];
        const double SR = d->Sn[IJK];
        
        if(SL>=0.0)
        F[IJK] = fl(i,j,k);
        
        else
        if(SR<=0.0)
        F[IJK] = fr(i,j,k);
        
        else
        {
        double denom = SR-SL;
        denom = fabs(denom)>1.0e-10?denom:1.0e10;
        
        F[IJK] = (SR*fl(i,j,k) - SL*fr(i,j,k) + hlld*SR*SL*dq(i,j,k))/denom;
        }
    }
}

template<class FL, class FR, class DQ>
inline void hll_sweep_y(lexer *p, fdm_nhf *d, double *F, FL fl, FR fr, DQ dq_in, const double *fb=nullptr, int kind=-1, const double *phic=nullptr, int split=0)
{
    int i,j,k;
    const int marge = increment::marge;
    
    // EXPERIMENT NHF_HLLD: as hll_sweep_x
    static const double hlld = getenv("NHF_HLLD")!=nullptr ? atof(getenv("NHF_HLLD")) : 1.0;
    
    // EXPERIMENT NHF_BSPLIT: as hll_sweep_x
    static const double thmin = getenv("NHF_BSPLIT")!=nullptr ? atof(getenv("NHF_BSPLIT")) : -1.0;
    const bool bs = (split==1 && thmin>=0.0);
    static std::vector<double> bar;
    
    if(bs)
    {
        const int marge = increment::marge;
        
        bar.assign(p->imax*p->jmax,0.0);
        
        VLOOP
        bar[IJ] += dq_in(i,j,k)*p->DZN[KP];
    }
    
    auto dq = [&](int i, int j, int k)
    {
        const double v = dq_in(i,j,k);
        
        if(!bs)
        return v;
        
        const double c = MAX(0.5*(d->Sw[IJK] - d->Se[IJK]),1.0e-10);
        const double th = MIN(1.0, thmin + 0.5*fabs(d->Sw[IJK] + d->Se[IJK])/c);
        
        return bar[IJ] + th*(v - bar[IJ]);
    };
    
    // X 15 11: as hll_sweep_x
    const double *ap = (fb!=nullptr && kind>=0 && nhflow_bodyflux::mom(p,d)) ? nhflow_bodyflux::foy(d) : nullptr;
    const bool sw = ap!=nullptr && !nhflow_bodyflux::active(p,d);
    const bool srcw = !nhflow_srchull::wfy.empty();

    const int *nb = (ap!=nullptr && kind==2 && phic!=nullptr) ? d->FBNEAR : nullptr;
    const bool nbc = sw && (nhflow_srchull::wallp()&8)!=0;
    const bool nojump = (nhflow_srchull::wallp()&16)!=0;
    
    const int *nm = (ap!=nullptr && !sw && kind==1) ? d->FBNEAR : nullptr;
    
    VLOOP
    {
        if(nm!=nullptr && (nm[IJ]==1 || nm[IJp1]==1))
        {
            F[IJK] = nhflow_bodyface_normal(d->FEy[IJK],fl(i,j,k),fr(i,j,k),d->VHe[IJK],d->Ve[IJK],d->VHw[IJK],d->Vw[IJK],PORVALNH2,ap[IJK],fb[IJK]>=fb[IJp1K],MIN(sqrt(fabs(p->W22)*p->DYP[JP]/PI),d->Sw[IJK]));
            continue;
        }
        
        if(nb!=nullptr && (nb[IJ]==1 || nb[IJp1]==1) && (!nbc || ap[IJK]<1.0))
        {
            if(nbc)
            F[IJK] = d->FEy[IJK]*(fb[IJK]>=fb[IJp1K] ? phic[IJK] : phic[IJp1K])/(PORVALNH2*PORVALNH2);
            else
            F[IJK] = d->FEy[IJK]*(d->FEy[IJK]>=0.0 ? phic[IJK] : phic[IJp1K])/(PORVALNH2*PORVALNH2);
            continue;
        }
        
        // the source-hull wall alone: the mirror flux at its closed faces
        if(sw && ap[IJK]<1.0)
        {
                const double SL = d->Se[IJK];
                const double SR = d->Sw[IJK];
                double Fo;
                
                if(SL>=0.0)
                Fo = fl(i,j,k);
                
                else
                if(SR<=0.0)
                Fo = fr(i,j,k);
                
                else
                {
                double denom = SR-SL;
                denom = fabs(denom)>1.0e-10?denom:1.0e10;
                
                Fo = (SR*fl(i,j,k) - SL*fr(i,j,k) + SR*SL*dq(i,j,k))/denom;
                }
                
                const bool left = fb[IJK]>=fb[IJp1K];
                double ub;

                if(srcw)
                ub = nhflow_bodyflux::mux(d,d->V,nhflow_srchull::wfy,nhflow_srchull::cv2,d->FBUY,ap[IJK],IJK,IJK,IJp1K,left ? IJK : IJp1K);

                else
                {
                const double sh = nhflow_bodyface_share(p,d,fb,i,left?j:j+1,k,1);
                ub = sh*d->FBUY[IJK] + (1.0-sh)*(left ? d->Ve[IJK] : d->Vw[IJK]);
                }

                const double ao = MAX(ap[IJK],0.0);
                double Fw;

                if(nojump && kind==1)
                Fw = fb[IJK]>=fb[IJp1K] ? fl(i,j,k) - d->VHe[IJK]*d->Ve[IJK] + MAX(d->De(i,j),0.0)*ub*d->Ve[IJK]
                                        : fr(i,j,k) - d->VHw[IJK]*d->Vw[IJK] + MAX(d->Dw(i,j),0.0)*ub*d->Vw[IJK];
                else
                Fw = fb[IJK]>=fb[IJp1K] ? mirror_flux(p,kind,true, kind==1?fl(i,j,k):0.0,d->VHe[IJK],d->Ve[IJK],ub,d->De(i,j),phic!=nullptr?phic[IJK]:0.0)
                                        : mirror_flux(p,kind,false,kind==1?fr(i,j,k):0.0,d->VHw[IJK],d->Vw[IJK],ub,d->Dw(i,j),phic!=nullptr?phic[IJp1K]:0.0);
                
                F[IJK] = ao*Fo + (1.0 - ao)*Fw;
                continue;
        }
        
        if(ap==nullptr && fb!=nullptr && ((fb[IJK]<0.0) != (fb[IJp1K]<0.0)))
        {
        if(kind>=0)
        F[IJK] = fb[IJK]>=0.0 ? mirror_flux(p,kind,true, kind==1?fl(i,j,k):0.0,d->VHe[IJK],d->Ve[IJK],d->V[IJp1K],d->De(i,j),phic!=nullptr?phic[IJK]:0.0)
                              : mirror_flux(p,kind,false,kind==1?fr(i,j,k):0.0,d->VHw[IJK],d->Vw[IJK],d->V[IJK],d->Dw(i,j),phic!=nullptr?phic[IJp1K]:0.0);
        else
        F[IJK] = fb[IJK]<0.0 ? fr(i,j,k) : fl(i,j,k);
        continue;
        }
        
        const double SL = d->Se[IJK];
        const double SR = d->Sw[IJK];
        
        if(SL>=0.0)
        F[IJK] = fl(i,j,k);
        
        else
        if(SR<=0.0)
        F[IJK] = fr(i,j,k);
        
        else
        {
        double denom = SR-SL;
        denom = fabs(denom)>1.0e-10?denom:1.0e10;
        
        F[IJK] = (SR*fl(i,j,k) - SL*fr(i,j,k) + hlld*SR*SL*dq(i,j,k))/denom;
        }
    }
}
}

// ---------------------------------------------------------------------------
// A 511 2: HLLC flux for the tangential momentum components
//
// For the shallow-water Riemann problem the HLLC flux of D and of the face-normal momentum is
// identical to the HLL flux, provided the contact speed is the consistent one,
//     S* = (SL DR (uR-SR) - SR DL (uL-SL)) / (DR (uR-SR) - DL (uL-SL))   (Toro 2001)
// with D*_L = D*_R = D_HLL. The tangential components phi (V, W across an x-face; U, W across a
// y-face) are carried with the contact:
//     F(phi H) = F_D^HLL * phi_L   if S* >= 0
//                F_D^HLL * phi_R   if S* <  0
// and since F_D^HLL = D* S* with D* > 0, sign(S*) = sign(F_D^HLL): the tangential flux is the HLL
// mass flux of the layer, upwinded with its own sign. It is continuous where the mass flux changes
// sign, and its dissipation is |F_D| dphi instead of SL SR/(SR-SL) dphi ~ c dphi of HLL.
// The normal momentum and the continuity flux stay HLL (hll_sweep_x/y).
//   FL,FR     : physical flux left/right (supersonic branches and floating-body faces, as HLL)
//   PHL,PHR   : tangential velocity left/right, divided by the face porosity squared like FL,FR
// With porosity the mass flux is the HLL flux of the continuity equation n_s deta/dt + div(Q) = 0
// (jump n_s*(D_R - D_L), por_surf_x/y), so the tangential momentum moves with the same volume flux
// as the water: F(phi H) = F_D * phi/n^2 with the face porosity n.
// ---------------------------------------------------------------------------

// NHF_SRC_WREL (nhflow_srchull.h): the faces between a held cell of the source hull and a free cell carry the tangential velocity
// of the free cell. The flags of the held cells, nullptr: not used
static const double* held_cells()
{
    return (nhflow_srchull::wrel() && !nhflow_srchull::held.empty()) ? nhflow_srchull::held.data() : nullptr;
}

// the same for the faces between the layers (U and V; Fb, Ft: velocity below and above the face)
static void held_zflux(lexer *p, fdm_nhf *d, const double *Fb, const double *Ft)
{
    const double *hd = held_cells();
    
    if(hd==nullptr)
    return;
    
    int i,j,k;
    
    WLOOP
    if(k<p->knoz-1 && (hd[IJK]>0.5)!=(hd[IJKp1]>0.5))
    d->Fz[IJK] = d->omegaF[FIJKp1]*(hd[IJK]>0.5 ? Ft[IJK] : Fb[IJK]);
}

namespace
{
template<class FL, class FR, class PHL, class PHR>
inline void hllc_sweep_x(lexer *p, fdm_nhf *d, double *F, FL fl, FR fr, PHL phl, PHR phr, const double *fb=nullptr, bool mirror=false)
{
    int i,j,k;
    const double *hd = held_cells();
    
    // Source hull with the wall in the fluxes (NHF_SRC_WALL=5, NHF_SRC_WALLP bits 2 and 4): at a closed face the flux of
    // the layer that the water level takes (nhflow_bodyflux::continuity_flux) with the tangential velocity of the water
    // side. The mirror state below would move it with the velocity of the held cell instead, which is not the flux of
    // the face (the held cell keeps the stream of the sources, the face is a wall for the water).
    const double *ac = (fb!=nullptr && mirror && nhflow_bodyflux::srcwall(d,2) && nhflow_bodyflux::srcwall(d,4) && !nhflow_srchull::fcx.empty()) 
                       ? nhflow_srchull::fcx.data() : nullptr;
    
    ULOOP
    {
        if(ac!=nullptr && ac[IJK]<1.0)
        {
        F[IJK] = d->FEx[IJK]*(fb[IJK]>=fb[Ip1JK] ? phl(i,j,k) : phr(i,j,k));
        continue;
        }
        
        if(fb!=nullptr && ((fb[IJK]<0.0) != (fb[Ip1JK]<0.0)))
        {
        if(mirror)   // X 15 6, 7: the mass flux through the moving wall times the tangential velocity of the fluid side
        F[IJK] = fb[IJK]>=0.0 ? mirror_flux(p,2,true, 0.0,d->UHs[IJK],d->Us[IJK],d->U[Ip1JK],d->Ds(i,j),phl(i,j,k))
                              : mirror_flux(p,2,false,0.0,d->UHn[IJK],d->Un[IJK],d->U[IJK],d->Dn(i,j),phr(i,j,k));
        else
        F[IJK] = fb[IJK]<0.0 ? fr(i,j,k) : fl(i,j,k);
        continue;
        }
        
        const double SL = d->Ss[IJK];
        const double SR = d->Sn[IJK];
        
        if(SL>=0.0)
        F[IJK] = fl(i,j,k);
        
        else
        if(SR<=0.0)
        F[IJK] = fr(i,j,k);
        
        else
        {
        double denom = SR-SL;
        denom = fabs(denom)>1.0e-10?denom:1.0e10;
        
        // HLL mass flux of the layer, the same as the continuity flux (aij_E: jump n_s*(D_R - D_L))
        const double FD = (SR*d->UHs[IJK] - SL*d->UHn[IJK] + SR*SL*nhflow_face::por_surf_x(p,d,i,j)*(d->Dn(i,j) - d->Ds(i,j)))/denom;
        
        if(hd!=nullptr && (hd[IJK]>0.5)!=(hd[Ip1JK]>0.5))
        F[IJK] = FD*(hd[IJK]>0.5 ? phr(i,j,k) : phl(i,j,k));
        else
        F[IJK] = FD>=0.0 ? FD*phl(i,j,k) : FD*phr(i,j,k);
        }
    }
}

template<class FL, class FR, class PHL, class PHR>
inline void hllc_sweep_y(lexer *p, fdm_nhf *d, double *F, FL fl, FR fr, PHL phl, PHR phr, const double *fb=nullptr, bool mirror=false)
{
    int i,j,k;
    const double *hd = held_cells();
    
    const double *ac = (fb!=nullptr && mirror && nhflow_bodyflux::srcwall(d,2) && nhflow_bodyflux::srcwall(d,4) && !nhflow_srchull::fcy.empty()) 
                       ? nhflow_srchull::fcy.data() : nullptr;
    
    VLOOP
    {
        if(ac!=nullptr && ac[IJK]<1.0)
        {
        F[IJK] = d->FEy[IJK]*(fb[IJK]>=fb[IJp1K] ? phl(i,j,k) : phr(i,j,k));
        continue;
        }
        
        if(fb!=nullptr && ((fb[IJK]<0.0) != (fb[IJp1K]<0.0)))
        {
        if(mirror)   // X 15 6, 7: the mass flux through the moving wall times the tangential velocity of the fluid side
        F[IJK] = fb[IJK]>=0.0 ? mirror_flux(p,2,true, 0.0,d->VHe[IJK],d->Ve[IJK],d->V[IJp1K],d->De(i,j),phl(i,j,k))
                              : mirror_flux(p,2,false,0.0,d->VHw[IJK],d->Vw[IJK],d->V[IJK],d->Dw(i,j),phr(i,j,k));
        else
        F[IJK] = fb[IJK]<0.0 ? fr(i,j,k) : fl(i,j,k);
        continue;
        }
        
        const double SL = d->Se[IJK];
        const double SR = d->Sw[IJK];
        
        if(SL>=0.0)
        F[IJK] = fl(i,j,k);
        
        else
        if(SR<=0.0)
        F[IJK] = fr(i,j,k);
        
        else
        {
        double denom = SR-SL;
        denom = fabs(denom)>1.0e-10?denom:1.0e10;
        
        // HLL mass flux of the layer, the same as the continuity flux (aij_E: jump n_s*(D_R - D_L))
        const double FD = (SR*d->VHe[IJK] - SL*d->VHw[IJK] + SR*SL*nhflow_face::por_surf_y(p,d,i,j)*(d->Dw(i,j) - d->De(i,j)))/denom;
        
        if(hd!=nullptr && (hd[IJK]>0.5)!=(hd[IJp1K]>0.5))
        F[IJK] = FD*(hd[IJK]>0.5 ? phr(i,j,k) : phl(i,j,k));
        else
        F[IJK] = FD>=0.0 ? FD*phl(i,j,k) : FD*phr(i,j,k);
        }
    }
}
}

namespace
{
// X 15 3: vertical momentum flux at a face between a body cell and a fluid cell from the fluid side only
inline void body_zflux(lexer *p, fdm_nhf *d, const double *fb, const double *Fb, const double *Ft)
{
    if(fb==nullptr)
    return;
    
    int i,j,k;
    
    WLOOP
    if((fb[IJK]<0.0) != (fb[IJKp1]<0.0))
    d->Fz[IJK] = d->omegaF[FIJKp1]*(fb[IJK]<0.0 ? Ft[IJK] : Fb[IJK])/(PORVALNH3*PORVALNH3);
}
}

// curvilinear grid (G 50, nhflow_curv.h): Us/Un, Ve/Vw hold the face-normal velocities; the pressure
// term acts along the face normal, the continuity flux is UH.n
namespace curvface
{
inline double Px(lexer *p, fdm_nhf *d, double eta, int i, int j) { const double g=fabs(p->W22); return 0.5*g*eta*eta + g*eta*d->dfx(i,j); }
inline double Py(lexer *p, fdm_nhf *d, double eta, int i, int j) { const double g=fabs(p->W22); return 0.5*g*eta*eta + g*eta*d->dfy(i,j); }
inline double n1x(lexer *p, int i, int j) { double nx,ny,l; nhflow_curv::normal(p,1,i,j,nx,ny,l); return nx; }
inline double n1y(lexer *p, int i, int j) { double nx,ny,l; nhflow_curv::normal(p,1,i,j,nx,ny,l); return ny; }
inline double n2x(lexer *p, int i, int j) { double nx,ny,l; nhflow_curv::normal(p,2,i,j,nx,ny,l); return nx; }
inline double n2y(lexer *p, int i, int j) { double nx,ny,l; nhflow_curv::normal(p,2,i,j,nx,ny,l); return ny; }
}

// Curvilinear grid, the faces near the fixed solids with open cell faces (d->FBNEAR): as nhflow_bodyface_normal and the
// tangential momentum of hll_sweep_x/y. The continuity flux through the face carries the velocity of the cell it comes from,
// its part along the normal of the face that of the face state; the pressure and the damping of the jump act along the normal.
// eq 1, 2, 3: the U, V, W equation, phi: U, V or W of the cells.
static void open_face_flux(lexer *p, fdm_nhf *d, int eq, const double *phi)
{
    if(p->geo_curv!=1 || !nhflow_bodyflux::active(p,d))
    return;
    
    int i,j,k;
    const int marge = increment::marge;
    const int *nb = d->FBNEAR;
    const double *ls = nhflow_bodyflux::level_set(d);
    
    // dir: 1 face i+1/2, 2 face j+1/2, qn: the cell on its high side, uL, uR: normal velocities, qL, qR: normal discharges,
    // PL, PR: pressure terms of the two sides, b the open part, sr the wave speed, r 1 over the porosity squared
    auto flux = [&](int dir, int q, int qn, double FE, double uL, double uR, double qL, double qR, double PL, double PR, double b, double sr, double r)
    {
        double nx,ny,len;
        nhflow_curv::normal(p,dir,i,j,nx,ny,len);
        
        const int qc = FE>=0.0 ? q : qn;
        const double nc = eq==1 ? nx : (eq==2 ? ny : 0.0);
        const double phif = phi[qc] + nc*((FE>=0.0 ? uL : uR) - d->U[qc]*nx - d->V[qc]*ny);
        const double cs = MIN(sqrt(fabs(p->W22)*nhflow_bodyflux::dface(p,dir,i,j)/PI),sr);
        
        return FE*phif*r + nc*(0.5*b*(PL + PR - cs*(qR - qL)) + (1.0-b)*(ls[q]>=ls[qn] ? PL : PR));
    };
    
    ULOOP
    if(nb[IJ]==1 || nb[Ip1J]==1)
    {
        double nx,ny,len;
        nhflow_curv::normal(p,1,i,j,nx,ny,len);
        d->Fx[IJK] = flux(1,IJK,Ip1JK,d->FEx[IJK],d->Us[IJK],d->Un[IJK],d->UHs[IJK]*nx+d->VHs[IJK]*ny,d->UHn[IJK]*nx+d->VHn[IJK]*ny,
                          curvface::Px(p,d,d->ETAs(i,j),i,j),curvface::Px(p,d,d->ETAn(i,j),i,j),d->MBX[IJK],d->Sn[IJK],1.0/(PORVALNH1*PORVALNH1));
    }
    
    VLOOP
    if(nb[IJ]==1 || nb[IJp1]==1)
    {
        double nx,ny,len;
        nhflow_curv::normal(p,2,i,j,nx,ny,len);
        d->Fy[IJK] = flux(2,IJK,IJp1K,d->FEy[IJK],d->Ve[IJK],d->Vw[IJK],d->UHe[IJK]*nx+d->VHe[IJK]*ny,d->UHw[IJK]*nx+d->VHw[IJK]*ny,
                          curvface::Py(p,d,d->ETAe(i,j),i,j),curvface::Py(p,d,d->ETAw(i,j),i,j),d->MBY[IJK],d->Sw[IJK],1.0/(PORVALNH2*PORVALNH2));
    }
}

// The faces of a solid column (no cell, dry: nhflow_fsf_f::solid_dry) on its high-index sides are no faces of the
// flux sweeps; their fluxes came from the ghost cell update of the flux arrays, extrapolated values (the pressure
// of the wall up to a factor two off or of the wrong sign, tangential momentum through the wall). A wall: the
// hydrostatic pressure of the fluid cell in the momentum normal to it, as on the low-index sides (wetdry_fluxes),
// and no flux of the other components. eq 1, 2, 3: the U, V, W equation.
// The faces on the low-index sides take the level of the fluid cell as well, not that of the solid column (start1V,
// start2V, nhflow_curv::bc_fluxes): a solid one cell thick has a single ghost value for the water on its two sides, and
// the pressure on one side of a pier was that of the level on the other side.
// Curvilinear grid (G 50): the pressure along the face normal.
static void solid_face_flux(lexer *p, fdm_nhf *d, int eq)
{
    int i,j,k;
    const double g = fabs(p->W22);
    
    // component eq of the pressure of the cell i,j on the face (dir, a, b), df the depth of the face
    auto wall = [&](int dir, int a, int b, double df)
    {
        if(eq==3 || (p->geo_curv!=1 && eq!=dir))
        return 0.0;
        
        const double P = 0.5*g*d->eta(i,j)*d->eta(i,j) + g*d->eta(i,j)*df;
        
        if(p->geo_curv!=1)
        return P;
        
        double nx,ny,len;
        nhflow_curv::normal(p,dir,a,b,nx,ny,len);
        return P*(eq==1 ? nx : ny);
    };
    
    LOOP
    WETDRY
    {
        if(p->flag4[Im1JK]<0 && p->wet[Im1J]==0 && i+p->origin_i>0)
        d->Fx[Im1JK] = wall(1,i-1,j,d->dfx(i-1,j));
        
        if(p->flag4[Ip1JK]<0 && p->wet[Ip1J]==0 && i+p->origin_i<p->gknox-1)
        d->Fx[IJK] = wall(1,i,j,d->dfx(i,j));
        
        if(p->j_dir==1 && p->flag4[IJm1K]<0 && p->wet[IJm1]==0 && j+p->origin_j>0)
        d->Fy[IJm1K] = wall(2,i,j-1,d->dfy(i,j-1));
        
        if(p->j_dir==1 && p->flag4[IJp1K]<0 && p->wet[IJp1]==0 && j+p->origin_j<p->gknoy-1)
        d->Fy[IJK] = wall(2,i,j,d->dfy(i,j));
    }
}

void nhflow_HLL::aij_U(lexer *&p,fdm_nhf *&d, int ipol, slice &WL)
{
    // X 15 3: momentum fluxes at body faces from the fluid side only (hll_sweep_x/y, body_zflux)
    // X 15 6, 7: body faces as reflective walls (mirror state; kn normal, kt tangential momentum; Cartesian grid)
    const double *fbm = (((p->X15==3 || p->X15==6 || p->X15==7 || nhflow_bodyflux::srcwall(d,4)) && p->X10>0) || nhflow_bodyflux::active(p,d)) ? nhflow_bodyflux::level_set(d) : nullptr;
    const bool mir = (((p->X15==6 || p->X15==7 || nhflow_bodyflux::srcwall(d,4)) && p->X10>0) || nhflow_bodyflux::active(p,d)) && p->geo_curv==0;
    const int kn = mir ? 1 : -1;
    const int kt = mir ? 2 : -1;

    // HLL flux 
    // fused flux build + HLL
    // curvilinear grid (G 50)
    if(p->geo_curv==1)
    {
    hll_sweep_x(p, d, d->Fx,
                [p,d](int i, int j, int k){return d->UHs[IJK]*d->Us[IJK]/(PORVALNH1*PORVALNH1) + curvface::Px(p,d,d->ETAs(i,j),i,j)*curvface::n1x(p,i,j);},
                [p,d](int i, int j, int k){return d->UHn[IJK]*d->Un[IJK]/(PORVALNH1*PORVALNH1) + curvface::Px(p,d,d->ETAn(i,j),i,j)*curvface::n1x(p,i,j);},
                [p,d](int i, int j, int k){return (d->UHn[IJK] - d->UHs[IJK])*nhflow_face::jinv_x(p,d,i,j,k);}, fbm);
    
    hll_sweep_y(p, d, d->Fy,
                [p,d](int i, int j, int k){return d->UHe[IJK]*d->Ve[IJK]/(PORVALNH2*PORVALNH2) + curvface::Py(p,d,d->ETAe(i,j),i,j)*curvface::n2x(p,i,j);},
                [p,d](int i, int j, int k){return d->UHw[IJK]*d->Vw[IJK]/(PORVALNH2*PORVALNH2) + curvface::Py(p,d,d->ETAw(i,j),i,j)*curvface::n2x(p,i,j);},
                [p,d](int i, int j, int k){return (d->UHw[IJK] - d->UHe[IJK])*nhflow_face::jinv_y(p,d,i,j,k);}, fbm);
    }
    else
    {
        hll_sweep_x(p, d, d->Fx,
                    [p,d](int i, int j, int k){return nhflow_face::U_s(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return nhflow_face::U_n(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return (d->UHn[IJK] - d->UHs[IJK])*nhflow_face::jinv_x(p,d,i,j,k);}, fbm, kn, nullptr, 1);
        
        if(p->j_dir==1 && hllc==1)
        hllc_sweep_y(p, d, d->Fy,
                    [p,d](int i, int j, int k){return nhflow_face::U_e(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return nhflow_face::U_w(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return d->Ue[IJK]/(PORVALNH2*PORVALNH2);},
                    [p,d](int i, int j, int k){return d->Uw[IJK]/(PORVALNH2*PORVALNH2);}, fbm, mir);
        
        else
        if(p->j_dir==1)
        hll_sweep_y(p, d, d->Fy,
                    [p,d](int i, int j, int k){return nhflow_face::U_e(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return nhflow_face::U_w(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return (d->UHw[IJK] - d->UHe[IJK])*nhflow_face::jinv_y(p,d,i,j,k);}, fbm, kt, d->U);
    }
    
    nhflow_face::zflux(p,d,WL,d->U,d->Ub,d->Ut);
    body_zflux(p,d,fbm,d->Ub,d->Ut);
    held_zflux(p,d,d->Ub,d->Ut);
    open_face_flux(p,d,1,d->U);
    
    pgc->start1V(p,d->Fx,10);
    pgc->start2V(p,d->Fy,10);
    
    if(p->geo_curv==1)
    nhflow_curv::bc_fluxes(p,d,1,d->Fx,d->Fy);
    pgc->start3V(p,d->Fz,10);
    solid_face_flux(p,d,1);
    
    if(phook!=nullptr)
    phook->flux_hook(p,d,hook_id,1,d->Fx,d->Fy);
    
    LOOP
    WETDRY
    {
    if(p->geo_curv==1)
    d->F[IJK] -= (nhflow_curv::divh(p,d->Fx,d->Fy,i,j,k)
                + (d->Fz[IJK] - d->Fz[IJKm1])/p->DZN[KP]);
    
    else
    d->F[IJK] -= ((d->Fx[IJK] - d->Fx[Im1JK])/p->DXN[IP] 
                + (d->Fy[IJK] - d->Fy[IJm1K])/p->DYN[JP]*p->y_dir
                + (d->Fz[IJK] - d->Fz[IJKm1])/p->DZN[KP]);
    }
    
    // EXPERIMENT NHF_SRC: the water of the sources enters with the velocity of the cell (nhflow_srchull.h)
    if(nhflow_srchull::active() && (nhflow_srchull::opt()&1)==0)
    LOOP
    WETDRY
    d->F[IJK] += nhflow_srchull::at(IJK)*d->WL(i,j)*((1.0-nhflow_srchull::qv())*d->U[IJK] + nhflow_srchull::qv()*(1.0+nhflow_srchull::k1())*nhflow_srchull::stream());
    
    // NHF_SRC_WALLP bit 256: the water given back to the columns with a free surface next to the hull (nhflow_bodyflux.h)
    if(!nhflow_srchull::gb.empty())
    LOOP
    WETDRY
    d->F[IJK] += nhflow_srchull::gb[IJK]*d->U[IJK];
    
    // VRANS (B 221 2): grid-motion part of the vertical flux not scaled by the inertia factor
    if(PORFLOWNH && p->B221>=2)
    LOOP
    WETDRY
    d->F[IJK] += nhflow_face::zgrid_corr(p,d,d->Ub,d->Ut,i,j,k);    
}

void nhflow_HLL::aij_V(lexer *&p, fdm_nhf *&d, int ipol, slice &WL)
{
    // X 15 3: momentum fluxes at body faces from the fluid side only (hll_sweep_x/y, body_zflux)
    // X 15 6, 7: body faces as reflective walls (mirror state; kn normal, kt tangential momentum; Cartesian grid)
    const double *fbm = (((p->X15==3 || p->X15==6 || p->X15==7 || nhflow_bodyflux::srcwall(d,4)) && p->X10>0) || nhflow_bodyflux::active(p,d)) ? nhflow_bodyflux::level_set(d) : nullptr;
    const bool mir = (((p->X15==6 || p->X15==7 || nhflow_bodyflux::srcwall(d,4)) && p->X10>0) || nhflow_bodyflux::active(p,d)) && p->geo_curv==0;
    const int kn = mir ? 1 : -1;
    const int kt = mir ? 2 : -1;

    // HLL flux 
    // fused flux build + HLL
    // curvilinear grid (G 50)
    if(p->geo_curv==1)
    {
    hll_sweep_x(p, d, d->Fx,
                [p,d](int i, int j, int k){return d->VHs[IJK]*d->Us[IJK]/(PORVALNH1*PORVALNH1) + curvface::Px(p,d,d->ETAs(i,j),i,j)*curvface::n1y(p,i,j);},
                [p,d](int i, int j, int k){return d->VHn[IJK]*d->Un[IJK]/(PORVALNH1*PORVALNH1) + curvface::Px(p,d,d->ETAn(i,j),i,j)*curvface::n1y(p,i,j);},
                [p,d](int i, int j, int k){return (d->VHn[IJK] - d->VHs[IJK])*nhflow_face::jinv_x(p,d,i,j,k);}, fbm);
    
    hll_sweep_y(p, d, d->Fy,
                [p,d](int i, int j, int k){return d->VHe[IJK]*d->Ve[IJK]/(PORVALNH2*PORVALNH2) + curvface::Py(p,d,d->ETAe(i,j),i,j)*curvface::n2y(p,i,j);},
                [p,d](int i, int j, int k){return d->VHw[IJK]*d->Vw[IJK]/(PORVALNH2*PORVALNH2) + curvface::Py(p,d,d->ETAw(i,j),i,j)*curvface::n2y(p,i,j);},
                [p,d](int i, int j, int k){return (d->VHw[IJK] - d->VHe[IJK])*nhflow_face::jinv_y(p,d,i,j,k);}, fbm);
    }
    else
    {
        if(hllc==1)
        hllc_sweep_x(p, d, d->Fx,
                    [p,d](int i, int j, int k){return nhflow_face::V_s(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return nhflow_face::V_n(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return d->Vs[IJK]/(PORVALNH1*PORVALNH1);},
                    [p,d](int i, int j, int k){return d->Vn[IJK]/(PORVALNH1*PORVALNH1);}, fbm, mir);
        
        else
        hll_sweep_x(p, d, d->Fx,
                    [p,d](int i, int j, int k){return nhflow_face::V_s(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return nhflow_face::V_n(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return (d->VHn[IJK] - d->VHs[IJK])*nhflow_face::jinv_x(p,d,i,j,k);}, fbm, kt, d->V);
        
        if(p->j_dir==1)
        hll_sweep_y(p, d, d->Fy,
                    [p,d](int i, int j, int k){return nhflow_face::V_e(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return nhflow_face::V_w(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return (d->VHw[IJK] - d->VHe[IJK])*nhflow_face::jinv_y(p,d,i,j,k);}, fbm, kn, nullptr, 1);
    }
    
    nhflow_face::zflux(p,d,WL,d->V,d->Vb,d->Vt);
    body_zflux(p,d,fbm,d->Vb,d->Vt);
    held_zflux(p,d,d->Vb,d->Vt);
    open_face_flux(p,d,2,d->V);
    
    pgc->start1V(p,d->Fx,11);
    pgc->start2V(p,d->Fy,11);
    
    if(p->geo_curv==1)
    nhflow_curv::bc_fluxes(p,d,2,d->Fx,d->Fy);
    pgc->start3V(p,d->Fz,11);
    solid_face_flux(p,d,2);
    
    if(phook!=nullptr)
    phook->flux_hook(p,d,hook_id,2,d->Fx,d->Fy);
    
    LOOP
    WETDRY
    {
    if(p->geo_curv==1)
    d->G[IJK] -= (nhflow_curv::divh(p,d->Fx,d->Fy,i,j,k)
                + (d->Fz[IJK] - d->Fz[IJKm1])/p->DZN[KP]);
    
    else
    d->G[IJK] -= ((d->Fx[IJK] - d->Fx[Im1JK])/p->DXN[IP] 
                + (d->Fy[IJK] - d->Fy[IJm1K])/p->DYN[JP]*p->y_dir
                + (d->Fz[IJK] - d->Fz[IJKm1])/p->DZN[KP]);
    }
    
    // EXPERIMENT NHF_SRC: the water of the sources enters with the velocity of the cell (nhflow_srchull.h)
    if(nhflow_srchull::active() && (nhflow_srchull::opt()&1)==0)
    LOOP
    WETDRY
    d->G[IJK] += nhflow_srchull::at(IJK)*d->WL(i,j)*(1.0-nhflow_srchull::qv())*d->V[IJK];
    
    // NHF_SRC_WALLP bit 256: the water given back to the columns with a free surface next to the hull (nhflow_bodyflux.h)
    if(!nhflow_srchull::gb.empty())
    LOOP
    WETDRY
    d->G[IJK] += nhflow_srchull::gb[IJK]*d->V[IJK];
    
    // VRANS (B 221 2): grid-motion part of the vertical flux not scaled by the inertia factor
    if(PORFLOWNH && p->B221>=2)
    LOOP
    WETDRY
    d->G[IJK] += nhflow_face::zgrid_corr(p,d,d->Vb,d->Vt,i,j,k);    
}

void nhflow_HLL::aij_W(lexer *&p,fdm_nhf *&d, int ipol, slice &WL)
{
    // X 15 3: momentum fluxes at body faces from the fluid side only (hll_sweep_x/y, body_zflux)
    // X 15 6, 7: body faces as reflective walls (mirror state; kn normal, kt tangential momentum; Cartesian grid)
    const double *fbm = (((p->X15==3 || p->X15==6 || p->X15==7 || nhflow_bodyflux::srcwall(d,4)) && p->X10>0) || nhflow_bodyflux::active(p,d)) ? nhflow_bodyflux::level_set(d) : nullptr;
    const bool mir = (((p->X15==6 || p->X15==7 || nhflow_bodyflux::srcwall(d,4)) && p->X10>0) || nhflow_bodyflux::active(p,d)) && p->geo_curv==0;
    const int kt = mir ? 2 : -1;

    // HLL flux 
    // fused flux build + HLL
    // curvilinear grid (G 50)
    if(p->geo_curv==1)
    {
    hll_sweep_x(p, d, d->Fx,
                [p,d](int i, int j, int k){return d->WHs[IJK]*d->Us[IJK]/(PORVALNH1*PORVALNH1);},
                [p,d](int i, int j, int k){return d->WHn[IJK]*d->Un[IJK]/(PORVALNH1*PORVALNH1);},
                [p,d](int i, int j, int k){return (d->WHn[IJK] - d->WHs[IJK])*nhflow_face::jinv_x(p,d,i,j,k);}, fbm);
    
    hll_sweep_y(p, d, d->Fy,
                [p,d](int i, int j, int k){return d->WHe[IJK]*d->Ve[IJK]/(PORVALNH2*PORVALNH2);},
                [p,d](int i, int j, int k){return d->WHw[IJK]*d->Vw[IJK]/(PORVALNH2*PORVALNH2);},
                [p,d](int i, int j, int k){return (d->WHw[IJK] - d->WHe[IJK])*nhflow_face::jinv_y(p,d,i,j,k);}, fbm);
    }
    else
    {
        if(hllc==1)
        {
        hllc_sweep_x(p, d, d->Fx,
                    [p,d](int i, int j, int k){return nhflow_face::W_s(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return nhflow_face::W_n(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return d->Ws[IJK]/(PORVALNH1*PORVALNH1);},
                    [p,d](int i, int j, int k){return d->Wn[IJK]/(PORVALNH1*PORVALNH1);}, fbm, mir);
        
        if(p->j_dir==1)
        hllc_sweep_y(p, d, d->Fy,
                    [p,d](int i, int j, int k){return nhflow_face::W_e(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return nhflow_face::W_w(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return d->We[IJK]/(PORVALNH2*PORVALNH2);},
                    [p,d](int i, int j, int k){return d->Ww[IJK]/(PORVALNH2*PORVALNH2);}, fbm, mir);
        }
        
        else
        {
        hll_sweep_x(p, d, d->Fx,
                    [p,d](int i, int j, int k){return nhflow_face::W_s(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return nhflow_face::W_n(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return (d->WHn[IJK] - d->WHs[IJK])*nhflow_face::jinv_x(p,d,i,j,k);}, fbm, kt, d->W);
        
        if(p->j_dir==1)
        hll_sweep_y(p, d, d->Fy,
                    [p,d](int i, int j, int k){return nhflow_face::W_e(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return nhflow_face::W_w(p,d,i,j,k);},
                    [p,d](int i, int j, int k){return (d->WHw[IJK] - d->WHe[IJK])*nhflow_face::jinv_y(p,d,i,j,k);}, fbm, kt, d->W);
        }
    }
    
    nhflow_face::zflux(p,d,WL,d->W,d->Wb,d->Wt);
    body_zflux(p,d,fbm,d->Wb,d->Wt);
    open_face_flux(p,d,3,d->W);
    
    pgc->start1V(p,d->Fx,12);
    pgc->start2V(p,d->Fy,12);
    
    if(p->geo_curv==1)
    nhflow_curv::bc_fluxes(p,d,3,d->Fx,d->Fy);
    pgc->start3V(p,d->Fz,12);
    solid_face_flux(p,d,3);
    
    if(phook!=nullptr)
    phook->flux_hook(p,d,hook_id,3,d->Fx,d->Fy);
    
    LOOP
    WETDRY
    {
    if(p->geo_curv==1)
    d->H[IJK] -= (nhflow_curv::divh(p,d->Fx,d->Fy,i,j,k)
                + (d->Fz[IJK] - d->Fz[IJKm1])/p->DZN[KP]);
    
    else
    d->H[IJK] -= ((d->Fx[IJK] - d->Fx[Im1JK])/p->DXN[IP] 
                + (d->Fy[IJK] - d->Fy[IJm1K])/p->DYN[JP]*p->y_dir
                + (d->Fz[IJK] - d->Fz[IJKm1])/p->DZN[KP]);
    }
    
    // EXPERIMENT NHF_SRC: the water of the sources enters with the velocity of the cell (nhflow_srchull.h)
    if(nhflow_srchull::active() && (nhflow_srchull::opt()&1)==0)
    LOOP
    WETDRY
    d->H[IJK] += nhflow_srchull::at(IJK)*d->WL(i,j)*(1.0-nhflow_srchull::qv())*d->W[IJK];
    
    // NHF_SRC_WALLP bit 256: the water given back to the columns with a free surface next to the hull (nhflow_bodyflux.h)
    if(!nhflow_srchull::gb.empty())
    LOOP
    WETDRY
    d->H[IJK] += nhflow_srchull::gb[IJK]*d->W[IJK];
    
    // VRANS (B 221 2): grid-motion part of the vertical flux not scaled by the inertia factor
    if(PORFLOWNH && p->B221>=2)
    LOOP
    WETDRY
    d->H[IJK] += nhflow_face::zgrid_corr(p,d,d->Wb,d->Wt,i,j,k);    
}

void nhflow_HLL::aij_E(lexer *&p, fdm_nhf *&d, int ipol)
{
    // HLL flux 
    // fused flux build + HLL (continuity: F = UH, VH;  q = D)
    // curvilinear grid (G 50): the continuity flux UH.n
    if(p->geo_curv==1)
    {
    hll_sweep_x(p, d, d->FEx,
                [p,d](int i, int j, int k){return d->UHs[IJK]*curvface::n1x(p,i,j) + d->VHs[IJK]*curvface::n1y(p,i,j);},
                [p,d](int i, int j, int k){return d->UHn[IJK]*curvface::n1x(p,i,j) + d->VHn[IJK]*curvface::n1y(p,i,j);},
                [p,d](int i, int j, int k){return nhflow_face::por_surf_x(p,d,i,j)*(d->Dn(i,j) - d->Ds(i,j));});
    
    hll_sweep_y(p, d, d->FEy,
                [p,d](int i, int j, int k){return d->UHe[IJK]*curvface::n2x(p,i,j) + d->VHe[IJK]*curvface::n2y(p,i,j);},
                [p,d](int i, int j, int k){return d->UHw[IJK]*curvface::n2x(p,i,j) + d->VHw[IJK]*curvface::n2y(p,i,j);},
                [p,d](int i, int j, int k){return nhflow_face::por_surf_y(p,d,i,j)*(d->Dw(i,j) - d->De(i,j));});
    }
    else
    {
    // X 15 6, 7: no continuity flux through the faces between body and fluid cells (reflective wall)
    const double *fbe = (((p->X15==6 || p->X15==7 || nhflow_bodyflux::srcwall(d,2)) && p->X10>0) || nhflow_bodyflux::active(p,d)) ? nhflow_bodyflux::level_set(d) : nullptr;
    
    hll_sweep_x(p, d, d->FEx,
                [p,d](int i, int j, int k){return d->UHs[IJK];},
                [p,d](int i, int j, int k){return d->UHn[IJK];},
                [p,d](int i, int j, int k){return nhflow_face::por_surf_x(p,d,i,j)*(d->Dn(i,j) - d->Ds(i,j));}, fbe, 0);
    
    if(p->j_dir==1)
    hll_sweep_y(p, d, d->FEy,
                [p,d](int i, int j, int k){return d->VHe[IJK];},
                [p,d](int i, int j, int k){return d->VHw[IJK];},
                [p,d](int i, int j, int k){return nhflow_face::por_surf_y(p,d,i,j)*(d->Dw(i,j) - d->De(i,j));}, fbe, 0);
    }
    
    // membranes (X 330): Rhie-Chow continuity flux at faces next to membrane cells, see nhflow_membrane_beta.h
    // (not with the source hull wall, NHF_SRC_WALL=5: its faces are open or closed, nhflow_bodyflux.h)
    if(d->MBETA!=nullptr && !nhflow_bodyflux::active(p,d) && nhflow_srchull::wallp()==0)
    nhflow_membrane_rc_flux(p,d);
    
    // direct forcing with the body in the projection (X 15 11): the face velocities of the projection near the body,
    // the body through the closed part of its faces
    if(nhflow_bodyflux::cont(p,d))
    nhflow_bodyflux::continuity_flux(p,d,pgc);
    
    // NHF_SRC_GB=1: the give-back at the water line for the source hull without the wall in the fluxes (nhflow_bodyflux.h)
    if(nhflow_srchull::active() && nhflow_srchull::wallp()==0 && nhflow_bodyflux::gbw4() && d->FB!=nullptr)
    nhflow_bodyflux::giveback_w4(p,d,pgc);
    
    // NHF_SRC_WALLM: the slip velocity of the held wall cells in the mass balance (nhflow_bodyflux.h)
    nhflow_bodyflux::wallmass_flux(p,d);
    
    LOOP
    WETDRY
    {
    if(p->wet[Ip1J]==0)
    d->FEx[IJK] = 0.0;
    
    if(p->wet[Im1J]==0)
    d->FEx[Im1JK] = 0.0;
    
    if(p->wet[IJp1]==0)
    d->FEy[IJK] = 0.0;
    
    if(p->wet[IJm1]==0)
    d->FEy[IJm1K] = 0.0;
    }
    
    // cells inside FEM structures (Z 30) and direct forcing solids: no continuity flux through their faces
    if(d->solid_flux>0)
    nhflow_solid_flux(p,d);
    
    pgc->start1V(p,d->FEx,14);
    pgc->start2V(p,d->FEy,14);
    
    // open cell faces of the fixed solids
    if(d->openfix)
    {
    nhflow_bodyflux::dry_limit(p,d,pgc);
    
    pgc->start1V(p,d->FEx,14);
    pgc->start2V(p,d->FEy,14);
    }
    
    if(p->geo_curv==1)
    nhflow_curv::bc_fluxes(p,d,4,d->FEx,d->FEy);
    
    if(phook!=nullptr)
    phook->flux_hook(p,d,hook_id,4,d->FEx,d->FEy);
}
