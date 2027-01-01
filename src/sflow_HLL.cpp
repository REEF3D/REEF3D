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

#include"patchBC_codes.h"
#include"sflow_HLL.h"
#include"lexer.h"
#include"ghostcell.h"
#include"fdm2D.h"
#include"slice.h"
#include"patchBC_interface.h"
#include"sflow_flux_build_f.h"
#include"sflow_memory.h"
#include"sflow_amr.h"
#include"seastate_sflow.h"
#include"sflow_curv.h"
#include"gcsl_side.h"
#include"open_edge.h"

// the jump of the depth at a face in the mass flux. Under the rigid hull (X 402 2) the states hold the pressure head, whose
// jump is (h + lid)/h times that of the water level (sixdof_sflow::sflow_hull_rigid)
static inline double lid_jump(double dl, double dr, double lf)
{
    const double h = 0.5*(dl+dr);
    return (dr-dl)*h/MAX(h+lf,1.0e-20);
}

sflow_HLL::sflow_HLL(lexer *p, ghostcell *ppgc, patchBC_interface *ppBC) 
{
    pgc = ppgc;
    pBC = ppBC;
    
    pflux = new sflow_flux_build_f(p,pgc,pBC);
    
    // physical in- and outflow faces carry the flux of the ghost state,
    // all other boundary faces are walls
    inflow=0;
    outflow=0;
    
    if(p->B98>=3 || p->B60>=1)
    inflow=1;
    
    if(p->B99>=3 || p->B60>=1)
    outflow=1;
    
    // A 225 2: HLLC for the tangential momentum components (HLLC_x/HLLC_y), not on the curvilinear grid
    hllc = (p->A225==2 && p->geo_curv!=1) ? 1 : 0;
    
    // Cartesian grid with the HLL flux: the physical and the HLL fluxes in one sweep (flux_HLL); the HLLC flux and
    // the curvilinear grid read the stored physical fluxes Fs, Fn, Fe, Fw (sflow_memory.h)
    fused = sflow_face_fluxes(p) ? 0 : 1;
}

sflow_HLL::~sflow_HLL()
{
    delete pflux;
}

void sflow_HLL::start(lexer *p, fdm2D *b, int ipol)
{
    if(ipol==1)
    aij_U(p,b);

    if(ipol==2 && p->j_dir==1)
    aij_V(p,b);

    if(ipol==3)
    aij_W(p,b);
    
    if(ipol==4)
    aij_E(p,b);
}

void sflow_HLL::aij_U(lexer *p, fdm2D *b)
{
    if(fused==1)
    flux_HLL(p,b,1,b->Fx,b->Fy);
    
    else
    {
    pflux->start_U(p,b,pgc);
    
    // Boussinesq: fluxes from the volume flux M, dissipation from the conserved V
    if(p->A220==4)
    HLL(p,b,b->QUs,b->QUn,b->QUe,b->QUw,b->Fx,b->Fy);
    
    else
    HLL(p,b,b->UHs,b->UHn,b->UHe,b->UHw,b->Fx,b->Fy);
    }
    
    // HLLC: U is tangential to the y-faces
    if(hllc==1 && p->j_dir==1)
    HLLC_y(p,b,b->Fy,b->Ue,b->Uw);
    
    flux_bc(p,b,1);
    
    if(amr!=nullptr)
    amr->hll_hook(p,b,1,amr_id);
    
    divergence(p,b,b->F);
}

void sflow_HLL::aij_V(lexer *p, fdm2D *b)
{
    if(fused==1)
    flux_HLL(p,b,2,b->Fx,b->Fy);
    
    else
    {
    pflux->start_V(p,b,pgc);
    
    if(p->A220==4)
    HLL(p,b,b->QVs,b->QVn,b->QVe,b->QVw,b->Fx,b->Fy);
    
    else
    HLL(p,b,b->VHs,b->VHn,b->VHe,b->VHw,b->Fx,b->Fy);
    }
    
    // HLLC: V is tangential to the x-faces
    if(hllc==1)
    HLLC_x(p,b,b->Fx,b->Vs,b->Vn);
    
    flux_bc(p,b,2);
    
    if(amr!=nullptr)
    amr->hll_hook(p,b,2,amr_id);
    
    divergence(p,b,b->G);
}

void sflow_HLL::aij_W(lexer *p, fdm2D *b)
{
    if(fused==1)
    flux_HLL(p,b,3,b->Fx,b->Fy);
    
    else
    {
    pflux->start_W(p,b,pgc);
    HLL(p,b,b->WHs,b->WHn,b->WHe,b->WHw,b->Fx,b->Fy);
    }
    
    // HLLC: W is tangential to both face directions
    if(hllc==1)
    {
    HLLC_x(p,b,b->Fx,b->Ws,b->Wn);
    
    if(p->j_dir==1)
    HLLC_y(p,b,b->Fy,b->We,b->Ww);
    }
    
    flux_bc(p,b,3);
    
    if(amr!=nullptr)
    amr->hll_hook(p,b,3,amr_id);
    
    divergence(p,b,b->H);
}

void sflow_HLL::aij_E(lexer *p, fdm2D *b)
{
    if(fused==1)
    flux_HLL(p,b,4,b->FEx,b->FEy);
    
    else
    {
    pflux->start_E(p,b,pgc);
    HLL(p,b,b->Ds,b->Dn,b->De,b->Dw,b->FEx,b->FEy,b->lid.get());
    }
    
    // no mass flux into or out of dry cells
    SLICELOOP4
    WETDRY
    {
    if(p->wet[Ip1J]==0)
    b->FEx(i,j) = 0.0;
    
    if(p->wet[Im1J]==0)
    b->FEx(i-1,j) = 0.0;
    
    if(p->wet[IJp1]==0)
    b->FEy(i,j) = 0.0;
    
    if(p->wet[IJm1]==0)
    b->FEy(i,j-1) = 0.0;
    }
    
    flux_bc(p,b,4);
    
    if(amr!=nullptr)
    amr->hll_hook(p,b,4,amr_id);
}

void sflow_HLL::divergence(lexer *p, fdm2D *b, slice &f)
{
    if(p->geo_curv==1)
    {
    sflow_curv::divergence(p,b,f,b->Fx,b->Fy);
    return;
    }
    
    const int nj = p->jmax;
    const int *const flag = p->flagslice4, *const wet = p->wet;
    const double *const Fx = b->Fx.V, *const Fy = b->Fy.V;
    double *const fv = f.V;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    const double dxn = p->DXN[ii+marge];
    
        for(int jj=0; jj<p->knoy; ++jj)
        {
        const int q = q0 + jj;
        
        if(flag[q]>0 && wet[q]==1)
        fv[q] -= (Fx[q] - Fx[q-nj])/dxn
               + (Fy[q] - Fy[q-1])/p->DYN[jj+marge]*p->y_dir;
        }
    }
}

// The HLL flux of a face from the signal speeds sl, sr, the physical fluxes fl, fr and the conserved variable
// ql, qr of its two states (as sflow_HLL::HLL)
static inline __attribute__((always_inline)) double sflow_hll_face(const double sl, const double sr, const double fl,
                                               const double fr, const double ql, const double qr)
{
    if(sl>=0.0)
    return fl;
    
    if(sr<=0.0)
    return fr;
    
    double den = sr-sl;
    den = fabs(den)>1.0e-10?den:1.0e10;
    
    return (sr*fl - sl*fr + sr*sl*(qr - ql))/den;
}

// Cartesian grid with the HLL flux (A 225 1): the physical fluxes of the two states of a face
// (sflow_flux_build_f::start_U/_V/_W/_E) and its HLL flux in one sweep. The physical fluxes are read by nothing
// else there and are not stored (fdm2D: Fs, Fn, Fe, Fw only with the HLLC flux or a curvilinear grid,
// sflow_memory.h). The same operations in the same order as sflow_flux_build_f and HLL.
// ipol 1: U momentum, 2: V momentum, 3: W momentum, 4: mass
void sflow_HLL::flux_HLL(lexer *p, fdm2D *b, int ipol, slice &Fx, slice &Fy)
{
    const int nj = p->jmax;
    const double g = fabs(p->W22);
    const bool wb = (b->pbhon==1);
    const bool bq = (p->A220==4);
    const double *const pbh = b->pbh.V;
    const double *const lid = b->lid!=nullptr ? b->lid->V : nullptr;
    
    // x-faces
    if(ipol!=2 || p->j_dir==1)
    {
    const int *const flag = p->flagslice1;
    const double *const Ss = b->Ss.V, *const Sn = b->Sn.V;
    const double *const Us = b->Us.V, *const Un = b->Un.V;
    const double *const UHs = b->UHs.V, *const UHn = b->UHn.V;
    double *const F = Fx.V;
    const int ie = p->knox - p->ulast;
    const int ny = p->knoy;
    
    for(int ii=0; ii<ie; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        if(ipol==1)
        {
        const double *const es = b->ETAs.V, *const en = b->ETAn.V, *const dfx = b->dfx.V;
        // Boussinesq: fluxes from the volume flux M, dissipation from the conserved V
        const double *const qs = bq ? b->QUs.V : UHs, *const qn = bq ? b->QUn.V : UHn;
        
        for(int q=q0; q<q0+ny; ++q)
        if(flag[q]>0)
        {
        // X 402 1: pre-balanced form with the pressure-head surface zeta = eta - ps and the
        // depth below it d + ps (ps = 0 without a pressure patch: the original form)
        const double ps = wb ? 0.5*(pbh[q] + pbh[q+nj]) : 0.0;
        const double zs = es[q] - ps;
        const double zn = en[q] - ps;
        
        const double fl = UHs[q]*Us[q]
                        + 0.5*g*zs*zs
                        + g*zs*(dfx[q] + ps);
        
        const double fr = UHn[q]*Un[q]
                        + 0.5*g*zn*zn
                        + g*zn*(dfx[q] + ps);
        
        F[q] = sflow_hll_face(Ss[q],Sn[q],fl,fr,qs[q],qn[q]);
        }
        }
        
        else
        if(ipol==4)
        {
        const double *const Ds = b->Ds.V, *const Dn = b->Dn.V;
        
        for(int q=q0; q<q0+ny; ++q)
        if(flag[q]>0)
        F[q] = sflow_hll_face(Ss[q],Sn[q],UHs[q],UHn[q],Ds[q],lid!=nullptr ? Ds[q] + lid_jump(Ds[q],Dn[q],0.5*(lid[q]+lid[q+nj])) : Dn[q]);
        }
        
        else
        {
        // the momentum tangential to the face, carried by the normal velocity
        const double *const ts = ipol==2 ? b->VHs.V : b->WHs.V, *const tn = ipol==2 ? b->VHn.V : b->WHn.V;
        const double *const qs = (ipol==2 && bq) ? b->QVs.V : ts, *const qn = (ipol==2 && bq) ? b->QVn.V : tn;
        
        for(int q=q0; q<q0+ny; ++q)
        if(flag[q]>0)
        F[q] = sflow_hll_face(Ss[q],Sn[q],Us[q]*ts[q],Un[q]*tn[q],qs[q],qn[q]);
        }
    }
    }
    
    // y-faces
    if(p->j_dir==1)
    {
    const int *const flag = p->flagslice2;
    const double *const Se = b->Se.V, *const Sw = b->Sw.V;
    const double *const Ve = b->Ve.V, *const Vw = b->Vw.V;
    const double *const VHe = b->VHe.V, *const VHw = b->VHw.V;
    double *const F = Fy.V;
    const int je = p->knoy - p->vlast;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        if(ipol==2)
        {
        const double *const ee = b->ETAe.V, *const ew = b->ETAw.V, *const dfy = b->dfy.V;
        const double *const qe = bq ? b->QVe.V : VHe, *const qw = bq ? b->QVw.V : VHw;
        
        for(int q=q0; q<q0+je; ++q)
        if(flag[q]>0)
        {
        const double ps = wb ? 0.5*(pbh[q] + pbh[q+1]) : 0.0;
        const double ze = ee[q] - ps;
        const double zw = ew[q] - ps;
        
        const double fl = VHe[q]*Ve[q]
                        + 0.5*g*ze*ze
                        + g*ze*(dfy[q] + ps);
        
        const double fr = VHw[q]*Vw[q]
                        + 0.5*g*zw*zw
                        + g*zw*(dfy[q] + ps);
        
        F[q] = sflow_hll_face(Se[q],Sw[q],fl,fr,qe[q],qw[q]);
        }
        }
        
        else
        if(ipol==4)
        {
        const double *const De = b->De.V, *const Dw = b->Dw.V;
        
        for(int q=q0; q<q0+je; ++q)
        if(flag[q]>0)
        F[q] = sflow_hll_face(Se[q],Sw[q],VHe[q],VHw[q],De[q],lid!=nullptr ? De[q] + lid_jump(De[q],Dw[q],0.5*(lid[q]+lid[q+1])) : Dw[q]);
        }
        
        else
        {
        const double *const te = ipol==1 ? b->UHe.V : b->WHe.V, *const tw = ipol==1 ? b->UHw.V : b->WHw.V;
        const double *const qe = (ipol==1 && bq) ? b->QUe.V : te, *const qw = (ipol==1 && bq) ? b->QUw.V : tw;
        
        for(int q=q0; q<q0+je; ++q)
        if(flag[q]>0)
        F[q] = sflow_hll_face(Se[q],Sw[q],Ve[q]*te[q],Vw[q]*tw[q],qe[q],qw[q]);
        }
    }
    }
}

void sflow_HLL::HLL(lexer *p, fdm2D *b, slice &Qs, slice &Qn, slice &Qe, slice &Qw, slice &Fx, slice &Fy, slice *hl)
{    
    const int nj = p->jmax;
    
    // HLL flux x-dir
    {
    const int *const flag = p->flagslice1;
    const double *const Ss = b->Ss.V, *const Sn = b->Sn.V, *const Fs = b->Fs.V, *const Fn = b->Fn.V;
    const double *const qs = Qs.V, *const qn = Qn.V;
    double *const F = Fx.V;
    const int ie = p->knox - p->ulast;
    
    for(int ii=0; ii<ie; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        {
        const double sl = Ss[q], sr = Sn[q];
        
        if(sl>=0.0)
        F[q] = Fs[q];
        
        else
        if(sr<=0.0)
        F[q] = Fn[q];
        
        else
        {
        double den = sr-sl;
        den = fabs(den)>1.0e-10?den:1.0e10;
        
        F[q] = (sr*Fs[q] - sl*Fn[q] + sr*sl*(hl!=nullptr ? lid_jump(qs[q],qn[q],0.5*(hl->V[q]+hl->V[q+nj])) : qn[q] - qs[q]))/den;
        }
        }
    }
    }
    
    // HLL flux y-dir
    if(p->j_dir==1)
    {
    const int *const flag = p->flagslice2;
    const double *const Se = b->Se.V, *const Sw = b->Sw.V, *const Fe = b->Fe.V, *const Fw = b->Fw.V;
    const double *const qe = Qe.V, *const qw = Qw.V;
    double *const F = Fy.V;
    const int je = p->knoy - p->vlast;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+je; ++q)
        if(flag[q]>0)
        {
        const double sl = Se[q], sr = Sw[q];
        
        if(sl>=0.0)
        F[q] = Fe[q];
        
        else
        if(sr<=0.0)
        F[q] = Fw[q];
        
        else
        {
        double den = sr-sl;
        den = fabs(den)>1.0e-10?den:1.0e10;
        
        F[q] = (sr*Fe[q] - sl*Fw[q] + sr*sl*(hl!=nullptr ? lid_jump(qe[q],qw[q],0.5*(hl->V[q]+hl->V[q+1])) : qw[q] - qe[q]))/den;
        }
        }
    }
    }
}

// ---------------------------------------------------------------------------
// A 225 2: HLLC flux of a tangential component phi (V or W across an x-face, U or W across a y-face)
//
// For the shallow-water Riemann problem the HLLC flux of D and of the face-normal momentum equals
// the HLL flux when the contact speed is the consistent one (Toro 2001),
//     S* = (SL DR (uR-SR) - SR DL (uL-SL)) / (DR (uR-SR) - DL (uL-SL)),   D*_L = D*_R = D_HLL,
// and the tangential component is carried with the contact:
//     F(phi H) = F_D^HLL * phi_L  (S* >= 0),   F_D^HLL * phi_R  (S* < 0).
// F_D^HLL = D* S* with D* > 0, so sign(S*) = sign(F_D^HLL): the tangential flux is the HLL mass flux
// (the continuity flux of aij_E, Boussinesq: of the volume flux M) upwinded with its own sign.
// Continuous where the mass flux changes sign; dissipation |F_D| dphi instead of ~c dphi of HLL.
// The supersonic branches are the physical fluxes b->Fs/Fn, b->Fe/Fw (as HLL).
// ---------------------------------------------------------------------------
void sflow_HLL::HLLC_x(lexer *p, fdm2D *b, slice &Fx, slice &phis, slice &phin)
{
    SLICELOOP1
    {
        if(b->Ss(i,j)>=0.0)
        Fx(i,j) = b->Fs(i,j);
        
        else
        if(b->Sn(i,j)<=0.0)
        Fx(i,j) = b->Fn(i,j);
        
        else
        {
        denom = b->Sn(i,j)-b->Ss(i,j);
        denom = fabs(denom)>1.0e-10?denom:1.0e10;
        
        // HLL mass flux of the face
        const double FD = (b->Sn(i,j)*b->UHs(i,j) - b->Ss(i,j)*b->UHn(i,j) + b->Sn(i,j)*b->Ss(i,j)*(b->Dn(i,j) - b->Ds(i,j)))/denom;
        
        Fx(i,j) = FD>=0.0 ? FD*phis(i,j) : FD*phin(i,j);
        }
    }
}

void sflow_HLL::HLLC_y(lexer *p, fdm2D *b, slice &Fy, slice &phie, slice &phiw)
{
    SLICELOOP2
    {
        if(b->Se(i,j)>=0.0)
        Fy(i,j) = b->Fe(i,j);
        
        else
        if(b->Sw(i,j)<=0.0)
        Fy(i,j) = b->Fw(i,j);
        
        else
        {
        denom = b->Sw(i,j)-b->Se(i,j);
        denom = fabs(denom)>1.0e-10?denom:1.0e10;
        
        // HLL mass flux of the face
        const double FD = (b->Sw(i,j)*b->VHe(i,j) - b->Se(i,j)*b->VHw(i,j) + b->Sw(i,j)*b->Se(i,j)*(b->Dw(i,j) - b->De(i,j)))/denom;
        
        Fy(i,j) = FD>=0.0 ? FD*phie(i,j) : FD*phiw(i,j);
        }
    }
}

void sflow_HLL::flux_bc(lexer *p, fdm2D *b, int ipol)
{
    // MPI: the first face of each partition is computed by the neighbour
    // (exchange only, the physical boundary faces are set below)
    slice &Fxp = (ipol==4)?b->FEx:b->Fx;
    slice &Fyp = (ipol==4)?b->FEy:b->Fy;
    
    if(p->mpi_size>1 || p->periodic2==2)
    {
    pgc->gcslparax(p,Fxp,1);
    pgc->gcslparacox(p,Fxp,14);
    
        if(p->j_dir==1)
        {
        pgc->gcslparax(p,Fyp,2);
        pgc->gcslparacox(p,Fyp,14);
        }
    }
    
    // boundary faces
    //  walls: no mass flux, momentum flux from the mirrored ghost state (see below)
    //  inflow (gcslin) / outflow (gcslout): physical flux of the ghost state
    slice &Fx = (ipol==4)?b->FEx:b->Fx;
    slice &Fy = (ipol==4)?b->FEy:b->Fy;
    
    // curvilinear grid: walls, in- and outflow with the face normals
    if(p->geo_curv==1)
    {
    sflow_curv::flux_bc(p,b,ipol,Fx,Fy,inflow,outflow);
    return;
    }
    
    const double g = fabs(p->W22);
    double wc,sw;
    
    // X 402 1: hydrostatic wall flux with the pressure-head surface zeta = eta - pbh and the
    // face depth d + ps, as in sflow_flux_build_f (ps = zeta = 0 offsets without a pressure patch)
    const double wb = (b->pbhon==1)?1.0:0.0;
    double ze,ps;
    
    // hydrostatic flux of a boundary ghost state (surface e, pressure head pc of the ghost cell,
    // face pressure head pf, face depth df): 0.5 g zeta^2 + g zeta (df + pf), zeta = e - pc
    // (X 402 0 or without a pressure patch: 0.5 g e^2 + g e df)
    auto hsf = [&](double e, double pc, double pf, double df)
    {
        const double z = e - wb*pc;
        return 0.5*g*z*z + g*z*(df + wb*pf);
    };
    
    //  walls: HLL flux with the mirrored ghost state, F = F_i -/+ s q_i
    //  (s = |u| + sqrt(gH)); the normal momentum of the wall cell is coupled to the wall
    // (only the cells next to a wall are visited)
    SLICELOOP4
    if(p->flagslice4[Im1J]<0 || p->flagslice4[Ip1J]<0 || p->flagslice4[IJm1]<0 || p->flagslice4[IJp1]<0)
    {
    wc = MAX(b->eta(i,j) + b->depth(i,j), 0.0);
    
        // x-dir
        if(p->flagslice4[Im1J]<0)
        {
        sw = fabs(b->U(i,j)) + sqrt(g*wc);
        ze = b->eta(i,j) - wb*b->pbh(i,j);
        ps = wb*0.5*(b->pbh(i-1,j) + b->pbh(i,j));
        
        if(ipol==1)
        Fx(i-1,j) = 0.5*g*ze*ze + g*ze*(b->dfx(i-1,j) + ps)
                  + wc*b->U(i,j)*b->U(i,j) - sw*wc*b->U(i,j);
        
        else
        Fx(i-1,j) = 0.0;
        }
        
        if(p->flagslice4[Ip1J]<0)
        {
        sw = fabs(b->U(i,j)) + sqrt(g*wc);
        ze = b->eta(i,j) - wb*b->pbh(i,j);
        ps = wb*0.5*(b->pbh(i,j) + b->pbh(i+1,j));
        
        if(ipol==1)
        Fx(i,j) = 0.5*g*ze*ze + g*ze*(b->dfx(i,j) + ps)
                + wc*b->U(i,j)*b->U(i,j) + sw*wc*b->U(i,j);
        
        else
        Fx(i,j) = 0.0;
        }
        
        // y-dir
        if(p->j_dir==1)
        {
            if(p->flagslice4[IJm1]<0)
            {
            sw = fabs(b->V(i,j)) + sqrt(g*wc);
            ze = b->eta(i,j) - wb*b->pbh(i,j);
            ps = wb*0.5*(b->pbh(i,j-1) + b->pbh(i,j));
            
            if(ipol==2)
            Fy(i,j-1) = 0.5*g*ze*ze + g*ze*(b->dfy(i,j-1) + ps)
                      + wc*b->V(i,j)*b->V(i,j) - sw*wc*b->V(i,j);
            
            else
            Fy(i,j-1) = 0.0;
            }
            
            if(p->flagslice4[IJp1]<0)
            {
            sw = fabs(b->V(i,j)) + sqrt(g*wc);
            ze = b->eta(i,j) - wb*b->pbh(i,j);
            ps = wb*0.5*(b->pbh(i,j) + b->pbh(i,j+1));
            
            if(ipol==2)
            Fy(i,j) = 0.5*g*ze*ze + g*ze*(b->dfy(i,j) + ps)
                    + wc*b->V(i,j)*b->V(i,j) + sw*wc*b->V(i,j);
            
            else
            Fy(i,j) = 0.0;
            }
        }
    }
    
    // inflow, outflow and patch boundaries: physical flux of the ghost state across the face of the side cs of the
    // boundary cell (i,j) (1 x-, 4 x+: x-face; 3 y-, 2 y+: y-face)
    int cs;
    double eg,wl,ug,vg,wg;
    
    auto side_flux = [&](int ci, int cj, int side)
    {
    const gcsl_side sd(side);
    const int ig = sd.gi(ci), jg = sd.gj(cj);
    
    eg = b->eta(ig,jg);
    wl = MAX(eg + b->depth(ig,jg), 0.0);
    ug = b->U(ig,jg);
    vg = b->V(ig,jg);
    wg = b->W(ig,jg);
    
        // x-face
        if(sd.xdir())
        {
        const int fi = sd.fi(ci);
        
        if(ipol==1)
        Fx(fi,cj) = wl*ug*ug + hsf(eg,b->pbh(ig,jg),0.5*(b->pbh(fi,cj)+b->pbh(fi+1,cj)),b->dfx(fi,cj));
        
        if(ipol==2)
        Fx(fi,cj) = wl*vg*ug;
        
        if(ipol==3)
        Fx(fi,cj) = wl*wg*ug;
        
        if(ipol==4)
        Fx(fi,cj) = wl*ug;
        }
        
        // y-face
        if(!sd.xdir() && p->j_dir==1)
        {
        const int fj = sd.fj(cj);
        
        if(ipol==1)
        Fy(ci,fj) = wl*ug*vg;
        
        if(ipol==2)
        Fy(ci,fj) = wl*vg*vg + hsf(eg,b->pbh(ig,jg),0.5*(b->pbh(ci,fj)+b->pbh(ci,fj+1)),b->dfy(ci,fj));
        
        if(ipol==3)
        Fy(ci,fj) = wl*wg*vg;
        
        if(ipol==4)
        Fy(ci,fj) = wl*vg;
        }
    };
    
    // free outfall (F 50 2/3 with the level at or below the bed of the boundary cell; the ghost cells dry at their bed,
    // ioflow_f::waterlevel2D): the flux over the brink instead of the ghost state. Subcritical towards the edge:
    // critical flow for the specific energy of the cell, E = h + u^2/2g, depth h_b = 2E/3, velocity sqrt(g h_b);
    // supercritical: the state of the cell (nothing comes back from the edge). Momentum: q u_b and the pre-balanced
    // hydrostatic term of h_b. The same law as the semi-implicit step (sflow_momentum_SI::bc_setup, si_outfall)
    auto brink_flux = [&](int ci, int cj, int side) -> bool
    {
    if(p->F50!=2 && p->F50!=3)
    return false;
    
    if((side==4 && p->open_xp==1) || (side==3 && p->open_ym==1) || (side==2 && p->open_yp==1) || (side==1 && p->open_xm==1))
    return false;
    
    const gcsl_side sd(side);
    const int ig = sd.gi(ci), jg = sd.gj(cj);
    
    // a wet ghost cell: the level of the outflow above the bed, the flux of the ghost state
    if(MAX(b->eta(ig,jg) + b->depth(ig,jg), 0.0) > p->A244)
    return false;
    
    const double os = -double(sd.inward());
    const double h = MAX(b->eta(ci,cj) + b->depth(ci,cj), 0.0);
    const double un = os*(sd.xdir() ? b->U(ci,cj) : b->V(ci,cj));
    double q=0.0, hb=0.0, ub=0.0;
    
        // (a cell with just the film of A 244 gives no water: h has the round-off of the level and the bed)
        if(h>p->A244*(1.0 + 1.0e-6))
        {
        const double ue = MAX(un,0.0);
        
            if(ue*ue>g*h)
            {
            hb = h;
            ub = ue;
            }
            
            else
            {
            hb = 2.0*(h + 0.5*ue*ue/g)/3.0;
            ub = sqrt(g*hb);
            }
        
        q = hb*ub;
        }
    
        if(sd.xdir())
        {
        const int fi = sd.fi(ci);
        
        if(ipol==1)
        Fx(fi,cj) = q*ub + (hb>0.0 ? hsf(hb - b->dfx(fi,cj),b->pbh(ci,cj),0.5*(b->pbh(fi,cj)+b->pbh(fi+1,cj)),b->dfx(fi,cj))
                                   : hsf(b->eta(ig,jg),b->pbh(ig,jg),0.5*(b->pbh(fi,cj)+b->pbh(fi+1,cj)),b->dfx(fi,cj)));
        
        if(ipol==2)
        Fx(fi,cj) = os*q*b->V(ci,cj);
        
        if(ipol==3)
        Fx(fi,cj) = os*q*b->W(ci,cj);
        
        if(ipol==4)
        Fx(fi,cj) = os*q;
        }
        
        if(!sd.xdir() && p->j_dir==1)
        {
        const int fj = sd.fj(cj);
        
        if(ipol==1)
        Fy(ci,fj) = os*q*b->U(ci,cj);
        
        if(ipol==2)
        Fy(ci,fj) = q*ub + (hb>0.0 ? hsf(hb - b->dfy(ci,fj),b->pbh(ci,cj),0.5*(b->pbh(ci,fj)+b->pbh(ci,fj+1)),b->dfy(ci,fj))
                                   : hsf(b->eta(ig,jg),b->pbh(ig,jg),0.5*(b->pbh(ci,fj)+b->pbh(ci,fj+1)),b->dfy(ci,fj)));
        
        if(ipol==3)
        Fy(ci,fj) = os*q*b->W(ci,cj);
        
        if(ipol==4)
        Fy(ci,fj) = os*q;
        }
    
    return true;
    };
    
    // inflow: ghost state from the ghost velocity and water level
    if(inflow==1)
    for(n=0;n<p->gcslin_count;n++)
    side_flux(p->gcslin[n][0],p->gcslin[n][1],p->gcslin[n][3]);
    
    // patch boundaries: physical flux of the ghost state
    GCSL4LOOP
    if(patch_bc(p->gcbsl4[n][4]))
    side_flux(p->gcbsl4[n][0],p->gcbsl4[n][1],p->gcbsl4[n][3]);
    
    // outflow
    if(outflow==1)
    for(n=0;n<p->gcslout_count;n++)
    if(!brink_flux(p->gcslout[n][0],p->gcslout[n][1],p->gcslout[n][3]))
    side_flux(p->gcslout[n][0],p->gcslout[n][1],p->gcslout[n][3]);
    
    // REEF3D::SEASTATE surfbeat: long-wave boundary at x-, physical flux of the ghost state (A 770 1)
    if(b->wave!=nullptr)
    b->wave->flux_bc(p,b,ipol,Fx);
    
    // iowave Riemann / Flather / clamped edges (B 520 methods 3-6): the ghost cells hold the
    // boundary state, physical flux of the ghost state (the faces of solids inside the grid are walls, open_edge.h)
    if(p->open_xm==1 || p->open_xp==1 || p->open_ym==1 || p->open_yp==1)
    GCSL4LOOP
    {
    cs = p->gcbsl4[n][3];
    
    if(open_edge(p,cs,p->gcbsl4[n][4],p->gcbsl4[n][0],p->gcbsl4[n][1]))
    side_flux(p->gcbsl4[n][0],p->gcbsl4[n][1],cs);
    }
}
