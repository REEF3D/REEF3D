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


#ifndef NHFLOW_MEMBRANE_BETA_H_
#define NHFLOW_MEMBRANE_BETA_H_

// Membrane mobility (X 330) in the NHFLOW projection.
//
// The membrane forcing is integrated implicitly, (1 + a K H)(u - u_m) = (u* - u_m) - a/rho grad(q),
// so in the smeared membrane layer the pressure acts with the reduced mobility beta = 1/(1 + a K H)
// (d->MBETA, cell centred). The mobility enters the projection in three consistent places:
//
// 1. Poisson matrix (nhflow_membrane_row). Row n belongs to the pressure node (i,j,k) at the bottom
//    face of cell k, between cell k-1 (below) and cell k (above):
//      horizontal faces   harmonic mean of the two cells' beta, averaged over cells k-1, k with the
//                         weights of the velocity average in the divergence
//      vertical faces     beta of the cell between the nodes
//      sigma cross terms  node average bF (so that a constant pressure stays in the null space)
//
// 2. Velocity correction (nhflow_membrane_gradx/grady). The collocated correction uses the wide
//    gradient (P_i+1 - P_i-1)/(2 dx). Written as the distance-weighted mean of the two compact face
//    gradients, the mobility is applied per face:
//      dU_i = -a/rho [ w+ beta_i+1/2 (P_i+1 - P_i)/dx+ + w- beta_i-1/2 (P_i - P_i-1)/dx- ]
//    Without membrane (beta = 1) this is identical to the wide gradient. With the cell value instead,
//    a cell next to the layer is corrected with mobility 1 by the pressure difference across the
//    layer that the matrix only sees through the small face mobility: the projection over-corrects
//    and diverges in 3D and with the incremental scheme (A 520 2).
//
// 3. Continuity flux (nhflow_membrane_rc_flux). Rhie-Chow face velocity near the membrane,
//      U_f = (U_i + U_i+1)/2 + (dU_i + dU_i+1)/2 - dU_f,   dU_f = -a/rho beta_f (P_i+1 - P_i)/dx
//    i.e. the face velocity the compact Poisson matrix makes divergence free. The free surface then
//    follows the projected face field: no mass moves through the membrane layer or below the bag floor
//    that the projection does not see. dU_f of the last projection is kept in d->MRCX, d->MRCY.

#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"increment.h"
#include"vrans_definitions.h"
#include"nhflow_thinbody.h"
#include"nhflow_srchull.h"
#include"nhflow_drywall.h"
#include"slice.h"
#include"nhflow_bodyflux.h"

// the two headers include each other: the condition of the open faces (nhflow_bodyflux.h), for nhflow_membrane_row
namespace nhflow_bodyflux
{
    inline bool on(lexer*, const fdm_nhf*);
    // curvilinear grid (the open faces of the fixed solids), for nhflow_membrane_gradx/grady and rc_store
    inline double dface(lexer*, int, int, int);
    inline void grad_open(lexer*, int, int, double, double, double, double, double, double, double, double, double, double&, double&);
}

// mobility of the vertical velocity correction in cell (i,j,k): compact difference of the nodes k, k+1,
// exactly the vertical face of the Poisson matrix
#define MBETAVAL (d->MBZ!=nullptr ? d->MBZ[IJK] : (d->MBETA!=nullptr ? d->MBETA[IJK] : 1.0))


inline double nhflow_membrane_harm(double a, double b)
{
    return 2.0*a*b/(a+b);
}

// Link mobilities. Layer mode (default): harmonic mean of the cell mobilities beta of the two cells. Link mode
// (membrane.dat 'mobility link', d->MBX/MBY/MBZ allocated): the mobility of the link itself, small only where the
// link between the two cell centres (nodes for the vertical links) crosses the membrane; the fluid in the layer
// moves freely along the membrane (anisotropic: normal flow blocked on the crossing links, tangential flow free).
// q: cell (i,j,k), qp: its +x / +y neighbour
inline double nhflow_mbx(const fdm_nhf *d, int q, int qp)
{
    return d->MBX!=nullptr ? d->MBX[q] : nhflow_membrane_harm(d->MBETA[q],d->MBETA[qp]);
}

inline double nhflow_mby(const fdm_nhf *d, int q, int qp)
{
    return d->MBY!=nullptr ? d->MBY[q] : nhflow_membrane_harm(d->MBETA[q],d->MBETA[qp]);
}

inline double nhflow_mbz(const fdm_nhf *d, int q)
{
    return d->MBZ!=nullptr ? d->MBZ[q] : d->MBETA[q];
}

// cell whose horizontal correction differs from the plain wide gradient
inline bool nhflow_membrane_active(lexer *p, fdm_nhf *d, int i, int j, int k)
{
    const double *B = d->MBETA;
    
    if(B[IJK]<1.0 || B[Ip1JK]<1.0 || B[Im1JK]<1.0)
    return true;
    
    if(p->j_dir==1 && (B[IJp1K]<1.0 || B[IJm1K]<1.0))
    return true;
    
    return false;
}

// horizontal pressure gradient of the velocity correction with face mobilities (without the sigma term);
// P at the nodes, averaged to the cell level of layer k as in nhflow_pjm::ucorr
// a dry column next to deep water (A 541 f, nhflow_drywall.h) is a wall, dp/dn = 0: the pressure of the cell itself, as in the
// Poisson equation and in nhflow_drywall::gradx. The dry column keeps the pressure it had when it fell dry: taken as a
// neighbour it pushed the water away from a wall beside a floating body for ever (jets of 9 m/s at a lock gate).
inline double nhflow_membrane_pcol(lexer *p, const nhflow_thinbody *tb, const double *P, double Pc, int i, int j, int k)
{
    const int marge = increment::marge;
    
    if(tb!=nullptr)
    return tb->pcell(p,P,i,j,k);
    
    if(nhflow_drywall::wall(p,IJ))
    return Pc;
    
    return 0.5*(P[FIJK]+P[FIJKp1]);
}

inline double nhflow_membrane_gradx(lexer *p, fdm_nhf *d, const double *P, int i, int j, int k)
{
    const int marge = increment::marge;
    
    const nhflow_thinbody *tb = d->thinbody;
    const double Pc = tb!=nullptr ? tb->pcell(p,P,i,j,k)   : 0.5*(P[FIJK]+P[FIJKp1]);
    const double Pn = nhflow_membrane_pcol(p,tb,P,Pc,i+1,j,k);
    const double Ps = nhflow_membrane_pcol(p,tb,P,Pc,i-1,j,k);
    
    // curvilinear grid (the open faces of the fixed solids)
    if(p->geo_curv==1)
    {
    double gx,gy;
    nhflow_bodyflux::grad_open(p,i,j,Pc,Pn,Ps,nhflow_membrane_pcol(p,tb,P,Pc,i,j+1,k),nhflow_membrane_pcol(p,tb,P,Pc,i,j-1,k),
                               nhflow_mbx(d,IJK,Ip1JK),nhflow_mbx(d,Im1JK,IJK),nhflow_mby(d,IJK,IJp1K),nhflow_mby(d,IJm1K,IJK),gx,gy);
    return gx;
    }
    
    const double dxp = p->DXP[IP], dxm = p->DXP[IM1];
    
    // source hull, NHF_SRC_WALL=5 with NHF_SRC_WALLU=3: a held cell keeps its velocity, a water cell takes the plain wide
    // gradient (the link to a held cell has the mobility 1/2 in the matrix because only the water cell of that face moves)
    if(nhflow_srchull::wallu()==3 && d->MBX!=nullptr)
    return d->MBETA[IJK]<0.5 ? 0.0 : (Pn-Ps)/(dxp+dxm);
    
    return (nhflow_mbx(d,IJK,Ip1JK)*(Pn-Pc) + nhflow_mbx(d,Im1JK,IJK)*(Pc-Ps))/(dxp+dxm);
}

inline double nhflow_membrane_grady(lexer *p, fdm_nhf *d, const double *P, int i, int j, int k)
{
    const int marge = increment::marge;
    
    const nhflow_thinbody *tb = d->thinbody;
    const double Pc = tb!=nullptr ? tb->pcell(p,P,i,j,k)   : 0.5*(P[FIJK]+P[FIJKp1]);
    const double Pw = nhflow_membrane_pcol(p,tb,P,Pc,i,j+1,k);
    const double Pe = nhflow_membrane_pcol(p,tb,P,Pc,i,j-1,k);
    
    if(p->geo_curv==1)
    {
    double gx,gy;
    nhflow_bodyflux::grad_open(p,i,j,Pc,nhflow_membrane_pcol(p,tb,P,Pc,i+1,j,k),nhflow_membrane_pcol(p,tb,P,Pc,i-1,j,k),Pw,Pe,
                               nhflow_mbx(d,IJK,Ip1JK),nhflow_mbx(d,Im1JK,IJK),nhflow_mby(d,IJK,IJp1K),nhflow_mby(d,IJm1K,IJK),gx,gy);
    return gy;
    }
    
    const double dyp = p->DYP[JP], dym = p->DYP[JM1];
    
    if(nhflow_srchull::wallu()==3 && d->MBX!=nullptr)
    return d->MBETA[IJK]<0.5 ? 0.0 : (Pw-Pe)/(dyp+dym);
    
    return (nhflow_mby(d,IJK,IJp1K)*(Pw-Pc) + nhflow_mby(d,IJm1K,IJK)*(Pc-Pe))/(dyp+dym);
}

// X 15 10 (cut faces): the horizontal pressure force on the water of cell (i,j,k) as a finite volume,
//   F = - sum over the open parts of its faces (p_f - p_c) n_f A_f,
// the x (y) faces with their heights (the mean water depth of the two columns times the layer fraction) and face
// pressures (the mean of the two cells), the sigma faces at the nodes with their slope dz/dx = -WL sigx and their open
// fractions. The wall parts carry the cell pressure p_c, so that the sum over the cells of any region is the pressure
// on its boundary plus p_c on the wall parts (the loads of nhflow_hullbody::loads_cut; the discrete divergence theorem).
// In a full cell this is the gradient of nhflow_pjm::ucorr (the wide gradient and the sigma term) up to the face heights.
// Returned as G, F = -WL V G.
inline double nhflow_cut_gx(lexer *p, fdm_nhf *d, slice &WL, const double *P, int i, int j, int k)
{
    const int marge = increment::marge;
    const nhflow_thinbody *tb = d->thinbody;
    
    const double pc = tb->pcell(p,P,i,j,k);
    const double pe = 0.5*(pc + tb->pcell(p,P,i+1,j,k));
    const double pw = 0.5*(tb->pcell(p,P,i-1,j,k) + pc);
    const int q = tb->cidx(p,i,j,k), qw = tb->cidx(p,i-1,j,k);
    const double ae = 0.5*(tb->axl[q]+tb->axh[q]), aw = 0.5*(tb->axl[qw]+tb->axh[qw]);
    const double He = 0.5*(WL(i,j)+WL(i+1,j))*p->DZN[KP], Hw = 0.5*(WL(i-1,j)+WL(i,j))*p->DZN[KP];
    
    const double a0 = tb->azn[q], a1 = k<p->knoz-1 ? tb->azn[q+1] : tb->atop_(i,j);
    const double s0 = -WL(i,j)*p->sigx[FIJK], s1 = -WL(i,j)*p->sigx[FIJKp1];
    
    // per unit y
    const double F = -((pe-pc)*ae*He - (pw-pc)*aw*Hw) + p->DXN[IP]*((P[FIJKp1]-pc)*a1*s1 - (P[FIJK]-pc)*a0*s0);
    
    return -F/(WL(i,j)*p->DXN[IP]*p->DZN[KP]);
}

inline double nhflow_cut_gy(lexer *p, fdm_nhf *d, slice &WL, const double *P, int i, int j, int k)
{
    const int marge = increment::marge;
    const nhflow_thinbody *tb = d->thinbody;
    
    const double pc = tb->pcell(p,P,i,j,k);
    const double pn = 0.5*(pc + tb->pcell(p,P,i,j+1,k));
    const double ps = 0.5*(tb->pcell(p,P,i,j-1,k) + pc);
    const int q = tb->cidx(p,i,j,k), qs = tb->cidx(p,i,j-1,k);
    const double an = 0.5*(tb->ayl[q]+tb->ayh[q]), as = 0.5*(tb->ayl[qs]+tb->ayh[qs]);
    const double Hn = 0.5*(WL(i,j)+WL(i,j+1))*p->DZN[KP], Hs = 0.5*(WL(i,j-1)+WL(i,j))*p->DZN[KP];
    
    const double a0 = tb->azn[q], a1 = k<p->knoz-1 ? tb->azn[q+1] : tb->atop_(i,j);
    const double s0 = -WL(i,j)*p->sigy[FIJK], s1 = -WL(i,j)*p->sigy[FIJKp1];
    
    // per unit x
    const double F = -((pn-pc)*an*Hn - (ps-pc)*as*Hs) + p->DYN[JP]*((P[FIJKp1]-pc)*a1*s1 - (P[FIJK]-pc)*a0*s0);
    
    return -F/(WL(i,j)*p->DYN[JP]*p->DZN[KP]);
}

// link mode: the largest mobility of the links of the pressure node at the bottom of cell (i,j,k), as nhflow_membrane_row
// forms them; the y links only in 3D
inline double nhflow_membrane_node_open(lexer *p, const fdm_nhf *d, int i, int j, int k)
{
    const int marge = increment::marge;
    const double fac = k>0 ? p->DZN[KM1]/(p->DZN[KP]+p->DZN[KM1]) : 0.0;
    
    double b = MAX(d->MBZ[IJK], k>0 ? d->MBZ[IJKm1] : d->MBZ[IJK]);
    
    b = MAX(b, (1.0-fac)*d->MBX[IJK]   + fac*(k>0 ? d->MBX[IJKm1]   : d->MBX[IJK]));
    b = MAX(b, (1.0-fac)*d->MBX[Im1JK] + fac*(k>0 ? d->MBX[Im1JKm1] : d->MBX[Im1JK]));
    
    if(p->j_dir==1)
    {
    b = MAX(b, (1.0-fac)*d->MBY[IJK]   + fac*(k>0 ? d->MBY[IJKm1]   : d->MBY[IJK]));
    b = MAX(b, (1.0-fac)*d->MBY[IJm1K] + fac*(k>0 ? d->MBY[IJm1Km1] : d->MBY[IJm1K]));
    }
    
    return b;
}

inline void nhflow_membrane_row(lexer *p, fdm_nhf *d, int i, int j, int k, int n, double ct, double cb, double sxx, double rhs0)
{
    // ct, cb: vertical Laplacian coefficients of the row (M.t, M.b without the sigxx term)
    // sxx:    sigxx first-derivative coefficient (M.t = ct - sxx, M.b = cb + sxx)
    //
    // The horizontal face mobility of the node is the average of the face mobilities of the two cells
    // it sits between, weighted like the vertical average of the velocities in the divergence
    // (nhflow_pjm::rhs). The matrix then matches divergence o correction (nhflow_membrane_gradx) for
    // smooth pressure fields; a min over the two cells makes the matrix weaker than the correction
    // where beta changes vertically (bag floor), and the incremental scheme diverges there.
    const int marge = increment::marge;
    const double *B = d->MBETA;
    
    const double fac = k>0 ? p->DZN[KM1]/(p->DZN[KP]+p->DZN[KM1]) : 0.0;
    
    double bc, bcm, bn, bs, bw, be;
    
    if(d->MBX!=nullptr)
    {
        // link mode: the node links are the cell links of cells k and k-1, weighted like the velocities
        bc  = d->MBZ[IJK];
        bcm = k>0 ? d->MBZ[IJKm1] : bc;
        
        bn = (1.0-fac)*d->MBX[IJK]   + fac*(k>0 ? d->MBX[IJKm1]   : d->MBX[IJK]);
        bs = (1.0-fac)*d->MBX[Im1JK] + fac*(k>0 ? d->MBX[Im1JKm1] : d->MBX[Im1JK]);
        bw = p->j_dir==1 ? (1.0-fac)*d->MBY[IJK]   + fac*(k>0 ? d->MBY[IJKm1]   : d->MBY[IJK])   : 1.0;
        be = p->j_dir==1 ? (1.0-fac)*d->MBY[IJm1K] + fac*(k>0 ? d->MBY[IJm1Km1] : d->MBY[IJm1K]) : 1.0;
        
        // sharp thin bodies: a horizontal node link whose nodes lie on opposite sides of the body is blocked as well
        // (next to a sloping floor the node control volume straddles the floor, the cell layers do not see it), and the
        // half face of a layer whose two cells lie on the other side of the body than the node is closed
        if(d->thinbody!=nullptr)
        {
            const nhflow_thinbody *tb = d->thinbody;
            const double bmin = 1.0e-4;
            const double sN = tb->nside(p,i,j,k);
            
            auto lay = [&](const double *MB, int qa, int qb) {return tb->other_side(qa,qb,sN) ? MIN(MB[qa],bmin) : MB[qa];};
            
            // cut faces (X 15 10): the apertures of the faces of the node control volume
            if(tb->cutmode)
            {
            bn = MAX(tb->anode_x(p,i,j,k),   bmin);
            bs = MAX(tb->anode_x(p,i-1,j,k), bmin);
            
            if(p->j_dir==1)
            {
            bw = MAX(tb->anode_y(p,i,j,k),   bmin);
            be = MAX(tb->anode_y(p,i,j-1,k), bmin);
            }
            
            // the momentum of a cut cell is that of its water: its velocity correction is 1/kap larger (ucorr), so
            // are the links of the matrix
            if(tb->ikap!=nullptr)
            {
            bn *= tb->ik_x(p,i,j,k);
            bs *= tb->ik_x(p,i-1,j,k);
            
            if(p->j_dir==1)
            {
            bw *= tb->ik_y(p,i,j,k);
            be *= tb->ik_y(p,i,j-1,k);
            }
            
            bc  *= tb->ik(IJK);
            bcm *= k>0 ? tb->ik(IJKm1) : tb->ik(IJK);
            }
            }
            else
            {
            
            bn = (1.0-fac)*lay(d->MBX,IJK,Ip1JK)   + fac*(k>0 ? lay(d->MBX,IJKm1,Ip1JKm1)   : lay(d->MBX,IJK,Ip1JK));
            bs = (1.0-fac)*lay(d->MBX,Im1JK,IJK)   + fac*(k>0 ? lay(d->MBX,Im1JKm1,IJKm1)   : lay(d->MBX,Im1JK,IJK));
            
            if(p->j_dir==1)
            {
            bw = (1.0-fac)*lay(d->MBY,IJK,IJp1K)   + fac*(k>0 ? lay(d->MBY,IJKm1,IJp1Km1)   : lay(d->MBY,IJK,IJp1K));
            be = (1.0-fac)*lay(d->MBY,IJm1K,IJK)   + fac*(k>0 ? lay(d->MBY,IJm1Km1,IJKm1)   : lay(d->MBY,IJm1K,IJK));
            }
            
            if(tb->node_cut_x(p,i,j,k))   bn = MIN(bn, MIN(MIN(d->MBX[IJK],k>0?d->MBX[IJKm1]:1.0),bmin));
            if(tb->node_cut_x(p,i-1,j,k)) bs = MIN(bs, MIN(MIN(d->MBX[Im1JK],k>0?d->MBX[Im1JKm1]:1.0),bmin));
            
            if(p->j_dir==1)
            {
            if(tb->node_cut_y(p,i,j,k))   bw = MIN(bw, MIN(MIN(d->MBY[IJK],k>0?d->MBY[IJKm1]:1.0),bmin));
            if(tb->node_cut_y(p,i,j-1,k)) be = MIN(be, MIN(MIN(d->MBY[IJm1K],k>0?d->MBY[IJm1Km1]:1.0),bmin));
            }
            }   // !cutmode
        }
    }
    else
    {
        bc  = B[IJK];
        bcm = k>0 ? B[IJKm1] : bc;
        
        auto hmean = [&](double a0, double a1, double b0, double b1)
        {
            return (1.0-fac)*nhflow_membrane_harm(a0,a1) + fac*nhflow_membrane_harm(b0,b1);
        };
        
        bn = hmean(bc,B[Ip1JK], bcm,k>0?B[Ip1JKm1]:B[Ip1JK]);
        bs = hmean(bc,B[Im1JK], bcm,k>0?B[Im1JKm1]:B[Im1JK]);
        bw = p->j_dir==1 ? hmean(bc,B[IJp1K], bcm,k>0?B[IJp1Km1]:B[IJp1K]) : 1.0;
        be = p->j_dir==1 ? hmean(bc,B[IJm1K], bcm,k>0?B[IJm1Km1]:B[IJm1K]) : 1.0;
    }
    const double bF = (1.0-fac)*bc + fac*bcm;
    const double bt = bc;
    const double bb = bcm;
    
    if(bn==1.0 && bs==1.0 && bw==1.0 && be==1.0 && bt==1.0 && bb==1.0)
    return;
    
    // direct forcing with the body in the projection (X 15 11): a node without an open link lies inside the body, it
    // holds no pressure. Its row with the smallest fractions alone leaves its pressure open: the solver returns
    // values of any size there, which then act on the water through the closed links.
    // Source hull wall (NHF_SRC_WALL=5): the y links count only in 3D. (With bw = be = 1 of a 2D grid the test below never
    // holds: the 2D runs of X 15 11 and those of the wall up to REEF3D_mv14 had such open rows, 3D runs not.)
    const bool sw = (nhflow_srchull::wallp()&1)!=0;
    
    if((nhflow_bodyflux::on(p,d) || (sw && p->X10>0)) && d->FBUX!=nullptr && d->thinbody==nullptr && d->MBX!=nullptr 
       && (sw ? nhflow_membrane_node_open(p,d,i,j,k) : MAX(MAX(MAX(bn,bs),MAX(bw,be)),MAX(bt,bb)))<=2.0e-4)
    {
        d->M.p[n] = 1.0;
        d->M.n[n] = d->M.s[n] = d->M.w[n] = d->M.e[n] = d->M.t[n] = d->M.b[n] = 0.0;
        d->rhsvec.V[n] = 0.0;
        return;
    }
    
    d->M.n[n] *= bn;
    d->M.s[n] *= bs;
    d->M.w[n] *= bw;
    d->M.e[n] *= be;
    
    d->M.t[n] = bt*ct - bF*sxx;
    d->M.b[n] = bb*cb + bF*sxx;
    
    d->M.p[n] = -(d->M.n[n] + d->M.s[n] + d->M.w[n] + d->M.e[n]) - bt*ct - bb*cb;
    
    // sharp thin bodies: the explicit sigma cross terms of a node next to a blocked link would reach across the body
    const double bX = d->thinbody!=nullptr ? MIN(bF,MIN(MIN(MIN(bn,bs),MIN(bw,be)),MIN(bt,bb))) : bF;
    
    d->rhsvec.V[n] = rhs0 + bX*(d->rhsvec.V[n] - rhs0);
    
    // sharp thin bodies: a node control volume enclosed by the body on all sides (a fold of a flexible membrane, a
    // corner pocket) has no open link; its divergence is scaled with the largest link mobility, so that the near
    // singular row does not turn the wall fluxes of the pocket into a pressure spike (no change for open nodes)
    if(d->thinbody!=nullptr)
    {
        const double bmx = MAX(MAX(MAX(bn,bs),MAX(bw,be)),MAX(bt,bb));
        
        // cut faces: the divergence already carries the apertures; only rows without any open face
        if(bmx<1.0 && (!d->thinbody->cutmode || bmx<1.0e-3))
        d->rhsvec.V[n] *= bmx;
    }
}

// face correction velocities dU_f of the projection with the total pressure P (after the correction),
// a = alpha dt, for the Rhie-Chow continuity flux of the next stage
// VRANS: scaled by the face value of CPORNH, as the Poisson matrix and ucorr/vcorr (= 1 without porosity)
inline void nhflow_membrane_rc_store(lexer *p, fdm_nhf *d, ghostcell *pgc, const double *P, double a)
{
    int i,j,k;
    const int marge = increment::marge;
    
    LOOP
    {
        const nhflow_thinbody *tb = d->thinbody;
        const double Pc = tb!=nullptr ? tb->pcell(p,P,i,j,k)   : 0.5*(P[FIJK]+P[FIJKp1]);
        const double Pn = nhflow_membrane_pcol(p,tb,P,Pc,i+1,j,k);
        
        const double cx = 0.5*(CPORNHval(d->POR[IJK]) + CPORNHval(d->POR[Ip1JK]));
        
        d->MRCX[IJK] = -a*cx/p->W1*nhflow_mbx(d,IJK,Ip1JK)*(Pn-Pc)/nhflow_bodyflux::dface(p,1,i,j);
        
        if(p->j_dir==1)
        {
        const double Pw = nhflow_membrane_pcol(p,tb,P,Pc,i,j+1,k);
        const double cy = 0.5*(CPORNHval(d->POR[IJK]) + CPORNHval(d->POR[IJp1K]));
        
        d->MRCY[IJK] = -a*cy/p->W1*nhflow_mby(d,IJK,IJp1K)*(Pw-Pc)/nhflow_bodyflux::dface(p,2,i,j);
        }
    }
    
    pgc->start4V(p,d->MRCX,1);
    nhflow_facecorr_wall(p,d->MRCX,1);
    
    if(p->j_dir==1)
    {
    pgc->start4V(p,d->MRCY,1);
    nhflow_facecorr_wall(p,d->MRCY,2);
    }
}

// U = UH/WL after a correction, for a further projection pass within the stage
inline void nhflow_membrane_velupdate(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL, double *UH, double *VH, double *WH)
{
    int i,j,k;
    
    LOOP
    if(p->wet[IJ]==1)
    {
        const double wl = fabs(WL(i,j))>1.0e-20 ? WL(i,j) : 1.0e20;
        d->U[IJK] = UH[IJK]/wl;
        d->V[IJK] = VH[IJK]/wl;
        d->W[IJK] = WH[IJK]/wl;
    }
    
    pgc->start4V(p,d->U,10);
    pgc->start4V(p,d->V,11);
    pgc->start4V(p,d->W,12);
}

inline bool nhflow_membrane_face_cell(fdm_nhf *d, int q)
{
    return d->MBETA[q]<1.0 || d->MCHI[q]>0.0;
}

// Rhie-Chow continuity flux at faces within two cells of membrane cells (beta < 1) or of the region
// below the bag floor with the prescribed static pressure (chi > 0)
inline void nhflow_membrane_rc_flux(lexer *p, fdm_nhf *d)
{
    int i,j,k;
    const int marge = increment::marge;
    
    ULOOP
    if(nhflow_membrane_face_cell(d,IJK) || nhflow_membrane_face_cell(d,Ip1JK) || nhflow_membrane_face_cell(d,Im1JK) || nhflow_membrane_face_cell(d,Ip2JK))
    {
        const double dxs = p->DXP[IM1], dxc = p->DXP[IP], dxn = p->DXP[IP1];
        
        // cell corrections as distance-weighted means of the face corrections
        const double dUi  = (dxc*d->MRCX[IJK]   + dxs*d->MRCX[Im1JK])/(dxc+dxs);
        const double dUi1 = (dxn*d->MRCX[Ip1JK] + dxc*d->MRCX[IJK])/(dxn+dxc);
        
        // link mode: U_f = avg(U*) + dU_f = avg(U) - avg(dU) + dU_f (the cells next to a blocked link are corrected
        // through their open faces, the blocked face is not)
        const double rc = d->MPROJ>1 ? 0.0 : (d->MBX!=nullptr ? d->MRCX[IJK] - 0.5*(dUi + dUi1) : 0.5*(dUi + dUi1) - d->MRCX[IJK]);
        const double Uf = 0.5*(d->U[IJK] + d->U[Ip1JK]) + rc;
        
        d->FEx[IJK] = 0.5*(d->Ds(i,j) + d->Dn(i,j))*Uf;
    }
    
    if(p->j_dir==1)
    VLOOP
    if(nhflow_membrane_face_cell(d,IJK) || nhflow_membrane_face_cell(d,IJp1K) || nhflow_membrane_face_cell(d,IJm1K) || nhflow_membrane_face_cell(d,IJp2K))
    {
        const double dys = p->DYP[JM1], dyc = p->DYP[JP], dyn = p->DYP[JP1];
        
        const double dVj  = (dyc*d->MRCY[IJK]   + dys*d->MRCY[IJm1K])/(dyc+dys);
        const double dVj1 = (dyn*d->MRCY[IJp1K] + dyc*d->MRCY[IJK])/(dyn+dyc);
        
        const double rc = d->MPROJ>1 ? 0.0 : (d->MBX!=nullptr ? d->MRCY[IJK] - 0.5*(dVj + dVj1) : 0.5*(dVj + dVj1) - d->MRCY[IJK]);
        const double Vf = 0.5*(d->V[IJK] + d->V[IJp1K]) + rc;
        
        d->FEy[IJK] = 0.5*(d->De(i,j) + d->Dw(i,j))*Vf;
    }
}

#endif
