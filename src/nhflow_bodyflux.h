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

#ifndef NHFLOW_BODYFLUX_H_
#define NHFLOW_BODYFLUX_H_

// NHFLOW direct forcing with the body in the projection (X 15 11): the fluxes at the faces of the body.
//
// A face with the open fraction b (d->MBX, d->MBY; the vertical link through a cell d->MBZ, 1 - the fraction of the
// cell inside the body; sixdof_obj_nhflow::forcing_kernel_fraction) carries the water through its open part and the
// body through the rest:
//
//      u_face = b (U_i + U_i+1)/2 + (1 - b) u_b
//
// with u_b the normal velocity of the body at the face (d->FBUX, d->FBUY, vertically d->FBWZ at the cell centres).
// The same face velocities are used
//   - in the divergence of the pressure projection (rhs, called by nhflow_pjm::rhs and nhflow_pjm_corr::rhs): the
//     projection makes the water flow around the hull with the velocity of the hull at its faces, whatever the cell
//     velocities next to it are, and no pressure is spent on water that the closed faces cannot let through,
//   - in the continuity flux of the water level (nhflow_HLL::aij_E): no water moves through the hull, the columns
//     next to it take the volume it displaces,
//   - and, with the same weights, in the momentum fluxes (nhflow_HLL, hll_sweep_x/y): b F_HLL + (1 - b) F_wall.
//
// Near the body (d->FBNEAR, the columns within nnear cells of a column with a cell of the body) the face velocity
// of the open part gets the Rhie-Chow correction of the last projection (rcx, rcy): the mean of two cell velocities
// does not see a pressure that alternates from column to column, which the faces of the body excite; such a
// pressure then stays and drives the vertical velocity in alternate columns up and down.

#include"lexer.h"
#include"fdm_nhf.h"
#include"increment.h"
#include"nhflow_srchull.h"
#include"ghostcell.h"
#include"nhflow_membrane_beta.h"
#include<vector>
#include<cmath>

namespace nhflow_bodyflux
{
    const int nnear = 4;
    
    inline bool active(lexer *p, const fdm_nhf *d)
    {
        return p->X15==11 && p->X10>0 && d->FBUX!=nullptr && d->MBX!=nullptr;
    }
    
    // source hull with the slip wall inside the projection (NHF_SRC_WALL=5, nhflow_srchull.h; open fractions 0 or 1 from
    // sixdof_obj_nhflow::srcwall_links): which parts of the above are used
    inline bool srcwall(const fdm_nhf *d, int bit)
    {
        return (nhflow_srchull::wallp()&bit)!=0 && d->FBUX!=nullptr && d->MBX!=nullptr;
    }
    
    inline bool proj(lexer *p, const fdm_nhf *d) {return active(p,d) || srcwall(d,1);}   // divergence and Poisson matrix
    inline bool cont(lexer *p, const fdm_nhf *d) {return active(p,d) || srcwall(d,2);}   // continuity flux of the water level
    inline bool mom(lexer *p, const fdm_nhf *d)  {return active(p,d) || srcwall(d,4);}   // momentum fluxes at the faces
    
    // Rhie-Chow correction of the open faces near the body, in the projection and in the continuity flux alike. Not with
    // the held cells as cells of the usual projection (NHF_SRC_WALLU=3): their correction is not the mean of their faces
    // nor with the continuity flux of the wall at the closed faces only (NHF_SRC_WALLP bit 32)
    inline bool rcon(lexer *p, const fdm_nhf *d) {return cont(p,d) && nhflow_srchull::wallu()!=3 && (nhflow_srchull::wallp()&32)==0;}
    
    // velocity of the closed faces in the projection (source hull: in its field u - chi S, nhflow_srchull.h)
    inline const double* pux(const fdm_nhf *d) {return nhflow_srchull::wfx.empty() ? d->FBUX : nhflow_srchull::wfx.data();}
    inline const double* puy(const fdm_nhf *d) {return nhflow_srchull::wfy.empty() ? d->FBUY : nhflow_srchull::wfy.data();}
    
    // the faces in the fluxes of the water level and the momentum: the open fractions; source hull: 1 open, 0 closed with
    // the velocity d->FBUX, FBUY, -1 closed with the mean velocity of the two cells
    inline const double* fox(const fdm_nhf *d) {return nhflow_srchull::fcx.empty() ? d->MBX : nhflow_srchull::fcx.data();}
    inline const double* foy(const fdm_nhf *d) {return nhflow_srchull::fcy.empty() ? d->MBY : nhflow_srchull::fcy.data();}
    
    // velocity of the closed x / y face qf for the mirror state of the momentum fluxes, qc and qn its two cells, qw the
    // one on the water side. Source hull: the face velocity of the projection + chi S of the water cell, so that the
    // water and the wall are compared in the same field (srcwall_links); a = -1: the mean of the two cells likewise
    inline double mux(const fdm_nhf *d, const double *U, const std::vector<double> &wf, const std::vector<double> &cv, 
                      const double *fbu, double a, int qf, int qc, int qn, int qw)
    {
        if(wf.empty())
        return fbu[qf];
        
        const bool cs = !cv.empty();
        
        if(a<0.0)
        return 0.5*(U[qc] + U[qn]) + (cs ? cv[qw] - 0.5*(cv[qc] + cv[qn]) : 0.0);
        
        return wf[qf] + (cs ? cv[qw] : 0.0);
    }
    
    // Rhie-Chow correction of the velocity at the x face (i+1/2,j,k) / y face (i,j+1/2,k): the correction of the face
    // by the pressure of the last projection (d->MRCX, MRCY, nhflow_membrane_rc_store) minus the mean of the corrections
    // of its two cells (each the mean of its two faces, as the pressure gradient of the cell)
    inline double rcx(lexer *p, const fdm_nhf *d, int i, int j, int k)
    {
        const int marge = increment::marge;
        
        if(d->FBNEAR[IJ]==0 && d->FBNEAR[Ip1J]==0)
        return 0.0;
        
        const double dxs = p->DXP[IM1], dxc = p->DXP[IP], dxn = p->DXP[IP1];
        const double dUi  = (dxc*d->MRCX[IJK]   + dxs*d->MRCX[Im1JK])/(dxc+dxs);
        const double dUi1 = (dxn*d->MRCX[Ip1JK] + dxc*d->MRCX[IJK])/(dxn+dxc);
        
        return d->MRCX[IJK] - 0.5*(dUi + dUi1);
    }
    
    inline double rcy(lexer *p, const fdm_nhf *d, int i, int j, int k)
    {
        const int marge = increment::marge;
        
        if(d->FBNEAR[IJ]==0 && d->FBNEAR[IJp1]==0)
        return 0.0;
        
        const double dys = p->DYP[JM1], dyc = p->DYP[JP], dyn = p->DYP[JP1];
        const double dVj  = (dyc*d->MRCY[IJK]   + dys*d->MRCY[IJm1K])/(dyc+dys);
        const double dVj1 = (dyn*d->MRCY[IJp1K] + dyc*d->MRCY[IJK])/(dyn+dyc);
        
        return d->MRCY[IJK] - 0.5*(dVj + dVj1);
    }
    
    // Right-hand side of the Poisson equation (-div/(a dt), a dt = adt) for the cell velocities U, V, W: the change of
    // the divergence of the mean cell velocities to that of the face velocities. Row n is the pressure node at the
    // bottom of cell k: it averages the x / y faces of the layers k (weight 1 - fac) and k-1 (fac), as the horizontal
    // divergence of nhflow_pjm::rhs, vertically the links through the cells k and k-1.
    // ubx, uby, wbz: the velocity of the body at the faces (d->FBUX, ... or those of a unit motion, added mass)
    // rc: with the Rhie-Chow correction (not for the velocity field of a unit motion)
    inline void rhs(lexer *p, fdm_nhf *d, const double *U, const double *V, const double *W, 
                    const double *ubx, const double *uby, const double *wbz, double adt, bool rc)
    {
        int i,j,k;
        const int marge = increment::marge;
        const int *nb = d->FBNEAR;
        
        auto dx = [&](int qc, int qn, int qf, int di, int dk) 
        {return (1.0 - d->MBX[qf])*(ubx[qf] - 0.5*(U[qc] + U[qn])) + (rc ? d->MBX[qf]*rcx(p,d,i+di,j,k+dk) : 0.0);};
        
        auto dy = [&](int qc, int qn, int qf, int dj, int dk) 
        {return (1.0 - d->MBY[qf])*(uby[qf] - 0.5*(V[qc] + V[qn])) + (rc ? d->MBY[qf]*rcy(p,d,i,j+dj,k+dk) : 0.0);};
        
        auto dz = [&](int qc) {return (1.0 - d->MBZ[qc])*(wbz[qc] - W[qc]);};
        
        int n=0;
        LOOP
        {
            if(p->wet[IJ]==1 && p->deep[IJ]==1 && p->flag7[FIJK]>0 
               && (nb[IJ]==1 || nb[Ip1J]==1 || nb[Im1J]==1 || nb[IJp1]==1 || nb[IJm1]==1))
            {
                const bool bed = (k==0);
                const double fac = p->DZN[KM1]/(p->DZN[KP]+p->DZN[KM1]);
                
                double div = (1.0-fac)*(dx(IJK,Ip1JK,IJK,0,0) - dx(Im1JK,IJK,Im1JK,-1,0))/p->DXN[IP];
                
                if(!bed)
                div += fac*(dx(IJKm1,Ip1JKm1,IJKm1,0,-1) - dx(Im1JKm1,IJKm1,Im1JKm1,-1,-1))/p->DXN[IP];
                
                if(p->j_dir==1)
                {
                div += (1.0-fac)*(dy(IJK,IJp1K,IJK,0,0) - dy(IJm1K,IJK,IJm1K,-1,0))/p->DYN[JP];
                
                if(!bed)
                div += fac*(dy(IJKm1,IJp1Km1,IJKm1,0,-1) - dy(IJm1Km1,IJKm1,IJm1Km1,-1,-1))/p->DYN[JP];
                }
                
                div += p->sigz[IJ]*(dz(IJK) - (bed ? 0.0 : dz(IJKm1)))/p->DZP[KM1];
                
                d->rhsvec.V[n] -= div/adt;
            }
        ++n;
        }
    }
    
    // continuity flux of the layers at the x and y faces near the body (after the HLL flux): the face velocity of
    // the projection on the open part, the body on the closed part
    inline void continuity_flux(lexer *p, fdm_nhf *d, ghostcell *pgc)
    {
        int i,j,k;
        const int marge = increment::marge;

        const bool rc = rcon(p,d);
        const int wp = nhflow_srchull::wallp();

        // non-hydrostatic pressure of the layer k in the column (ii,jj) as a height [m]: the mean of its two nodes
        const double rg = p->W1*fabs(p->W22);
        auto pm = [&](int ii, int jj, int kk) {const int i=ii, j=jj, k=kk; return 0.5*(d->P[FIJK] + d->P[FIJKp1])/rg;};
        const double *ax = fox(d);
        const double *ay = foy(d);
        
        // NHF_SRC_WALLP bit 32 (source hull): only the closed faces, the open faces near the hull keep their HLL flux.
        // Why: the mean of two cells at every face of the columns near the hull has no dissipation (2D cylinder in a
        // stream, job 1849867: noise of the load rms 900 N against 227 N with the projection alone)
        const bool co = (nhflow_srchull::wallp()&32)!=0 && !nhflow_srchull::fcx.empty();
        
        // NHF_SRC_WALLP bit 64 (with 32): also the open layers of a face that is closed in the top layer, the water line of
        // the hull. Why: the columns under the hull keep a water level of their own, which the waves outside do not move;
        // the jump across the water line stays, and the jump term of the HLL flux, c (eta_out - eta_in) / 2 in every layer,
        // lets the water level through the layers that are open below the keel (the dam break again). 2D box with 60 % of
        // the depth open below it: reflection 0.67 with bit 32, 1.01 with the mean at all faces near the hull (bit 2 alone),
        // which has no dissipation in a stream (3D, DTMB 5512 at Fr 0.28: the three runs of job 1850993 ended in the ramp)
        const bool ce = co && (nhflow_srchull::wallp()&64)!=0;
        const int ktop = p->knoz-1;

        // NHF_SRC_WALLP bit 128: the open part of these faces takes the water depth from the side the water comes from
        // (Ds, De: the side of the cell; Dn, Dw: the side of the next cell) instead of the mean of the two sides.
        // Why: the mean has no dissipation, and in a stream the jump of the level at the water line does not stay where
        // it is (DTMB 5512 at Fr 0.28, job 1851180: bit 64 unstable from 1.5 s of the ramp, the same run without it
        // stable); the jump term this gives is |u| (D_next - D_cell) / 2 with the velocity through the face, not with
        // the wave speed c = sqrt(g D) of the HLL flux, which is what lets the water level through below the keel
        const bool up = (nhflow_srchull::wallp()&128)!=0;

        // NHF_SRC_WALLP bit 512 (without 256): the open faces that lost the jump term of the HLL flux get it back for
        // the total head, c (H_next - H_cell) / 2 with H = eta + q / g, q the non-hydrostatic pressure of the layer from
        // the last projection. Why: across an open face below the water line the pressure is continuous, the level is
        // not (the level of a column under the hull is no free surface, its pressure there is eta + q / g); H has no
        // jump in the balanced state, so nothing leaks, and a deviation is damped with the wave speed as elsewhere.
        // What it does not do: the level under the hull itself is not held by it (H does not change with that level)
        const bool hj = (wp&512)!=0 && (wp&256)==0;

        // jump term of the HLL flux per unit jump at the x / y face, 0 where the flow is supercritical
        auto cfx = [&]() {return (d->Ss[IJK]<0.0 && d->Sn[IJK]>0.0) ? d->Sn[IJK]*d->Ss[IJK]/(d->Sn[IJK] - d->Ss[IJK]) : 0.0;};
        auto cfy = [&]() {return (d->Se[IJK]<0.0 && d->Sw[IJK]>0.0) ? d->Sw[IJK]*d->Se[IJK]/(d->Sw[IJK] - d->Se[IJK]) : 0.0;};

        // a face closed with the mean velocity of its two cells (-1): the mean as at an open face
        ULOOP
        if((d->FBNEAR[IJ]==1 || d->FBNEAR[Ip1J]==1) && (!co || ax[IJK]<1.0 || (ce && ax[IJK+ktop-k]<1.0)))
        {
        const double b = ax[IJK]<0.0 ? 1.0 : ax[IJK];
        const double um = 0.5*(d->U[IJK] + d->U[Ip1JK]) + (rc ? rcx(p,d,i,j,k) : 0.0);
        const double Dm = 0.5*(d->Ds(i,j) + d->Dn(i,j));
        d->FEx[IJK] = up ? b*(um>=0.0 ? d->Ds(i,j) : d->Dn(i,j))*um + (1.0 - b)*Dm*d->FBUX[IJK] : Dm*(b*um + (1.0 - b)*d->FBUX[IJK]);

        if(hj && ax[IJK]>=1.0)
        d->FEx[IJK] += cfx()*((d->Dn(i,j) - d->Ds(i,j)) + (pm(i+1,j,k) - pm(i,j,k)));
        }

        if(p->j_dir==1)
        VLOOP
        if((d->FBNEAR[IJ]==1 || d->FBNEAR[IJp1]==1) && (!co || ay[IJK]<1.0 || (ce && ay[IJK+ktop-k]<1.0)))
        {
        const double b = ay[IJK]<0.0 ? 1.0 : ay[IJK];
        const double vm = 0.5*(d->V[IJK] + d->V[IJp1K]) + (rc ? rcy(p,d,i,j,k) : 0.0);
        const double Dm = 0.5*(d->De(i,j) + d->Dw(i,j));
        d->FEy[IJK] = up ? b*(vm>=0.0 ? d->De(i,j) : d->Dw(i,j))*vm + (1.0 - b)*Dm*d->FBUY[IJK] : Dm*(b*vm + (1.0 - b)*d->FBUY[IJK]);

        if(hj && ay[IJK]>=1.0)
        d->FEy[IJK] += cfy()*((d->Dw(i,j) - d->De(i,j)) + (pm(i,j+1,k) - pm(i,j,k)));
        }

        // NHF_SRC_WALLP bit 256 (with 2 and 32, without 64): the open faces keep the HLL flux, and a column with a free
        // surface gets back what the jump term takes from it through a face to a column under the hull (top cell inside
        // the hull surface or held): nhflow_srchull::gb, a source of the cell as the sources of the hull (water level,
        // sigma velocity, momentum with the velocity of the cell).
        // Why: the level of a column under the hull is no free surface, only the height its pressure and its layers are
        // counted from. With the HLL flux it follows the level outside, which keeps the grid smooth and the scheme
        // stable in a stream, but the water it takes for that is taken from the wave outside (2D box 0.67). Without the
        // jump term (bit 64) nothing holds it, and the jump at the water line grows (unstable in a stream). Here it
        // follows as with the HLL flux, and the water outside loses nothing: its flux through these faces is the one
        // without the jump of the levels. The sum of the levels is then not conserved, the water with a free surface is.
        // With 512: the water outside keeps the jump term of the total head H = eta + q / g (above) instead of none
        if((wp&256)!=0 && co)
        {
            static std::vector<double> XL, XR, YL, YR;
            std::vector<double> &gb = nhflow_srchull::gb;
            const size_t nn3 = size_t(p->imax)*p->jmax*(p->kmax+2);
            const bool hh = (wp&512)!=0;

            XL.assign(nn3,0.0);
            XR.assign(nn3,0.0);
            YL.assign(nn3,0.0);
            YR.assign(nn3,0.0);
            gb.assign(nn3,0.0);

            // a column with a free surface: its top cell is water outside the hull surface and not held
            auto out = [&](int ii, int jj) {const int i=ii, j=jj, k=ktop; return d->FB[IJK]>=0.0 && d->MBETA[IJK]>=0.5;};

            // XL, YL: to the cell of the face, XR, YR: to the next cell [m2/s]
            ULOOP
            if((d->FBNEAR[IJ]==1 || d->FBNEAR[Ip1J]==1) && ax[IJK]>=1.0 && !(ce && ax[IJK+ktop-k]<1.0))
            {
            const bool o0 = out(i,j), o1 = out(i+1,j);

                if(o0!=o1)
                {
                const double g = cfx()*(hh ? -(pm(i+1,j,k) - pm(i,j,k)) : (d->Dn(i,j) - d->Ds(i,j)));

                if(o0)
                XL[IJK] = g;
                else
                XR[IJK] = -g;
                }
            }

            if(p->j_dir==1)
            VLOOP
            if((d->FBNEAR[IJ]==1 || d->FBNEAR[IJp1]==1) && ay[IJK]>=1.0 && !(ce && ay[IJK+ktop-k]<1.0))
            {
            const bool o0 = out(i,j), o1 = out(i,j+1);

                if(o0!=o1)
                {
                const double g = cfy()*(hh ? -(pm(i,j+1,k) - pm(i,j,k)) : (d->Dw(i,j) - d->De(i,j)));

                if(o0)
                YL[IJK] = g;
                else
                YR[IJK] = -g;
                }
            }

            pgc->start4V(p,XR.data(),1);
            pgc->start4V(p,YR.data(),1);

            LOOP
            if(p->wet[IJ]==1 && d->FBNEAR[IJ]==1)
            gb[IJK] = (XL[IJK] + XR[Im1JK])/p->DXN[IP] + (p->j_dir==1 ? (YL[IJK] + YR[IJm1K])/p->DYN[JP] : 0.0);
        }
    }
    
    // NHF_SRC_GB=1 (10 Dec 2026, experiment): the give-back of NHF_SRC_WALLP bit 256 for the source hull WITHOUT the wall in
    // the fluxes (NHF_SRC_WALL=4 and below, wallp() = 0): every face between a column with a free surface and a column under
    // the hull (top cell inside the hull surface, FB < 0, or held, nhflow_srchull::held) keeps its HLL flux, and the column
    // with the free surface gets back what the jump term c (D_next - D_cell) / 2 of that flux takes from it through such a
    // face (nhflow_srchull::gb: water level nhflow_fsf_rk2, sigma velocity nhflow_sigma_omega, momentum nhflow_HLL).
    // Why: with WALL=4 the radiated waves of a heaving section carry 0.54 / 0.73 of the exact damping at 18 / 30 cells per
    // wave length (2D midship, forcing_tests/RESULTS_2026-12-10_var2d.txt), no forcing variant changes that, only dx does:
    // the water-line swallowing of 6 Dec, the level of the columns under the hull follows the level outside through the
    // jump term and takes the water for that from the wave. The water with a free surface is then conserved, the sum of
    // the levels is not (as with bit 256).
    inline bool gbw4()
    {
        static const int g = getenv("NHF_SRC_GB")!=nullptr ? atoi(getenv("NHF_SRC_GB")) : 0;
        return g==1;
    }
    
    inline void giveback_w4(lexer *p, fdm_nhf *d, ghostcell *pgc)
    {
        int i,j,k;
        const int marge = increment::marge;
        const int ktop = p->knoz-1;
        static std::vector<double> XL, XR, YL, YR;
        std::vector<double> &gb = nhflow_srchull::gb;
        const size_t nn3 = size_t(p->imax)*p->jmax*(p->kmax+2);
        const bool hv = !nhflow_srchull::held.empty();
        
        XL.assign(nn3,0.0);
        XR.assign(nn3,0.0);
        YL.assign(nn3,0.0);
        YR.assign(nn3,0.0);
        gb.assign(nn3,0.0);
        
        auto cfx = [&]() {return (d->Ss[IJK]<0.0 && d->Sn[IJK]>0.0) ? d->Sn[IJK]*d->Ss[IJK]/(d->Sn[IJK] - d->Ss[IJK]) : 0.0;};
        auto cfy = [&]() {return (d->Se[IJK]<0.0 && d->Sw[IJK]>0.0) ? d->Sw[IJK]*d->Se[IJK]/(d->Sw[IJK] - d->Se[IJK]) : 0.0;};
        
        // a column with a free surface: its top cell is outside the hull surface and not held
        auto out = [&](int ii, int jj) {const int i=ii, j=jj, k=ktop; return d->FB[IJK]>=0.0 && !(hv && nhflow_srchull::held[IJK]>0.5);};
        
        ULOOP
        {
            const bool o0 = out(i,j), o1 = out(i+1,j);
            
            if(o0!=o1)
            {
            const double g = cfx()*(d->Dn(i,j) - d->Ds(i,j));
            
            if(o0)
            XL[IJK] = g;
            else
            XR[IJK] = -g;
            }
        }
        
        if(p->j_dir==1)
        VLOOP
        {
            const bool o0 = out(i,j), o1 = out(i,j+1);
            
            if(o0!=o1)
            {
            const double g = cfy()*(d->Dw(i,j) - d->De(i,j));
            
            if(o0)
            YL[IJK] = g;
            else
            YR[IJK] = -g;
            }
        }
        
        pgc->start4V(p,XR.data(),1);
        pgc->start4V(p,YR.data(),1);
        
        LOOP
        if(p->wet[IJ]==1)
        gb[IJK] = (XL[IJK] + XR[Im1JK])/p->DXN[IP] + (p->j_dir==1 ? (YL[IJK] + YR[IJm1K])/p->DYN[JP] : 0.0);
    }
    
    // NHF_SRC_WALLM (24 Dec 2026, nhflow_srchull.h): the slip velocity of the held wall cells in the mass balance.
    // A pressure node n (bottom of cell k) takes the layers k (weight 1 - fac) and k-1 (fac). The slip part of a held cell
    // counts at a node only if the other cell of the node in the same column is not held: at the keel, not inside the hull.
    // The water level and the sigma velocity take the same sum: share(k) = weight at the lower node + weight at the upper node.
    inline void wallmass_part(lexer *p, fdm_nhf *d, ghostcell *pgc, int wm)
    {
        using namespace nhflow_srchull;
        int i,j,k;
        const int marge = increment::marge;
        
        LOOP
        if(held[IJK]>0.5 && (sw1[IJK]!=0.0 || sw2[IJK]!=0.0 || sr1[IJK]!=0.0 || sr2[IJK]!=0.0))
        {
            const bool lo = (k>0) && held[IJKm1]<0.5;
            const bool hi = (k<p->knoz-1) && held[IJKp1]<0.5;
            double share = 0.0;
            
            if(lo)
            share += p->DZN[KP]/(p->DZN[KP]+p->DZN[KM1]);
            
            if(hi)
            share += p->DZN[KP]/(p->DZN[KP1]+p->DZN[KP]);
            
            sm1[IJK] = sw1[IJK];
            sm2[IJK] = sw2[IJK];
            
            if((wm&2)!=0 && lo && !hi && sb[IJK]>0.0)
            {
            sm1[IJK] = (1.0-sb[IJK])*sw1[IJK] + sb[IJK]*sh[IJK]/share*sr1[IJK];
            sm2[IJK] = (1.0-sb[IJK])*sw2[IJK] + sb[IJK]*sh[IJK]/share*sr2[IJK];
            }
            
            sl1[IJK] = sw1[IJK] - share*sm1[IJK];
            sl2[IJK] = sw2[IJK] - share*sm2[IJK];
        }
        
        pgc->start4V(p,sw1.data(),1);
        pgc->start4V(p,sm1.data(),1);
        pgc->start4V(p,sl1.data(),1);
        
        if(p->j_dir==1)
        {
        pgc->start4V(p,sw2.data(),1);
        pgc->start4V(p,sm2.data(),1);
        pgc->start4V(p,sl2.data(),1);
        }
    }
    
    // the right-hand side of the Poisson equation: the change of the horizontal divergence of the nodes, as nhflow_pjm_corr::rhs
    // takes it, from the velocity of the cells to that without the slip part that does not count (adt = alpha dt)
    inline void wallmass_rhs(lexer *p, fdm_nhf *d, double adt)
    {
        using namespace nhflow_srchull;
        
        if(wallm()==0 || sw1.empty())
        return;
        
        int i,j,k;
        const int marge = increment::marge;
        const std::vector<double> &hd = held;
        
        int n=0;
        LOOP
        {
            if(p->wet[IJ]==1 && p->deep[IJ]==1 && p->flag7[FIJK]>0)
            {
                const bool bed = (k==0);
                const double fac = p->DZN[KM1]/(p->DZN[KP]+p->DZN[KM1]);
                
                // change of the velocity of the node in a column: q the cell k, m the cell k-1
                auto dn = [&](const std::vector<double> &w, const std::vector<double> &c, int q, int m)
                {
                    if(bed)
                    return (1.0-fac)*(c[q] - w[q]);
                    
                    return (1.0-fac)*((hd[m]>0.5 ? 0.0 : c[q]) - w[q]) + fac*((hd[q]>0.5 ? 0.0 : c[m]) - w[m]);
                };
                
                auto dz = [&](const std::vector<double> &w, const std::vector<double> &c)
                {
                    if(bed)
                    return c[IJK] - w[IJK];
                    
                    return ((hd[IJKm1]>0.5 ? 0.0 : c[IJK]) - w[IJK]) - ((hd[IJK]>0.5 ? 0.0 : c[IJKm1]) - w[IJKm1]);
                };
                
                // a node between held cells only has no right-hand side (NHF_SRC_PHELD)
                bool all = hd[IJK]>0.5 && hd[Im1JK]>0.5 && hd[Ip1JK]>0.5 && (p->j_dir==0 || (hd[IJm1K]>0.5 && hd[IJp1K]>0.5));
                
                if(all && !bed)
                all = hd[IJKm1]>0.5 && hd[Im1JKm1]>0.5 && hd[Ip1JKm1]>0.5 && (p->j_dir==0 || (hd[IJm1Km1]>0.5 && hd[IJp1Km1]>0.5));
                
                if(!all)
                {
                    double div = (dn(sw1,sm1,Ip1JK,Ip1JKm1) - dn(sw1,sm1,Im1JK,Im1JKm1))/(p->DXP[IP] + p->DXP[IM1])
                               + p->sigx[FIJK]*dz(sw1,sm1)/p->DZP[KM1];
                    
                    if(p->j_dir==1)
                    div += (dn(sw2,sm2,IJp1K,IJp1Km1) - dn(sw2,sm2,IJm1K,IJm1Km1))/(p->DYP[JP] + p->DYP[JM1])
                         + p->sigy[FIJK]*dz(sw2,sm2)/p->DZP[KM1];
                    
                    d->rhsvec.V[n] -= div/adt;
                }
            }
        ++n;
        }
    }
    
    // the continuity flux of the layers (water level, sigma velocity) without the slip part that is no flux, with the weights
    // of the two sides in the HLL flux
    inline void wallmass_flux(lexer *p, fdm_nhf *d)
    {
        using namespace nhflow_srchull;
        
        if(wallm()==0 || sl1.empty())
        return;
        
        int i,j,k;
        const int marge = increment::marge;
        
        auto wl = [](double sl, double sr) {return sl>=0.0 ? 1.0 : (sr<=0.0 ? 0.0 : sr/(sr-sl));};
        
        ULOOP
        if(sl1[IJK]!=0.0 || sl1[Ip1JK]!=0.0)
        {
            const double w = wl(d->Ss[IJK],d->Sn[IJK]);
            d->FEx[IJK] -= w*d->Ds(i,j)*sl1[IJK] + (1.0-w)*d->Dn(i,j)*sl1[Ip1JK];
        }
        
        if(p->j_dir==1)
        VLOOP
        if(sl2[IJK]!=0.0 || sl2[IJp1K]!=0.0)
        {
            const double w = wl(d->Se[IJK],d->Sw[IJK]);
            d->FEy[IJK] -= w*d->De(i,j)*sl2[IJK] + (1.0-w)*d->Dw(i,j)*sl2[IJp1K];
        }
    }
    
    // NHF_SRC_WALL=5: the pressure nodes inside the hull (no open link; their rows of the Poisson matrix are
    // p = 0, nhflow_membrane_row) take the mean of their neighbours, three node layers deep. The closed
    // links let nothing of it act on the water; the loads of the hull, which take the pressure near the hull surface
    // from the nodes around their sample points, then see no jump to zero there.
    inline void extend_pressure(lexer *p, fdm_nhf *d, ghostcell *pgc, double *P, int gcval)
    {
        int i,j,k;
        const int marge = increment::marge;
        const double big = 1.0e30, bcl = 2.0e-4;
        static std::vector<double> T;
        
        // the nodes without an open link: those with the row p = 0 (nhflow_membrane_row)
        LOOP
        if(d->FBNEAR[IJ]==1 && nhflow_membrane_node_open(p,d,i,j,k)<=bcl)
        P[FIJK] = big;
        
        pgc->start7P(p,P,gcval);
        
        for(int sw=0; sw<3; ++sw)
        {
            T.clear();
            
            LOOP
            if(d->FBNEAR[IJ]==1 && fabs(P[FIJK])>0.5*big)
            {
                double s = 0.0;
                int n = 0;
                
                auto add = [&](double v) {if(fabs(v)<0.5*big) {s += v; ++n;}};
                
                add(P[FIp1JK]);
                add(P[FIm1JK]);
                
                if(p->j_dir==1)
                {
                add(P[FIJp1K]);
                add(P[FIJm1K]);
                }
                
                add(P[FIJKp1]);
                
                if(k>0)
                add(P[FIJKm1]);
                
                T.push_back(n>0 ? s/double(n) : big);
            }
            
            size_t m = 0;
            
            LOOP
            if(d->FBNEAR[IJ]==1 && fabs(P[FIJK])>0.5*big)
            P[FIJK] = T[m++];
            
            pgc->start7P(p,P,gcval);
        }
        
        LOOP
        if(d->FBNEAR[IJ]==1 && fabs(P[FIJK])>0.5*big)
        P[FIJK] = 0.0;
        
        pgc->start7P(p,P,gcval);
    }
}

#endif
