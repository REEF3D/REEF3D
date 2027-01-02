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
//     next to it take the volume it displaces; between two columns with an open water surface with the surface term
//     of the HLL flux,
//   - and, with the same weights, in the momentum fluxes (nhflow_HLL, hll_sweep_x/y): b F_HLL + (1 - b) F_wall.
//
// Near the body (d->FBNEAR, the columns within nnear cells of a column with a cell of the body) the face velocity
// of the open part gets the Rhie-Chow correction of the last projection (rcx, rcy): the mean of two cell velocities
// does not see a pressure that alternates from column to column, which the faces of the body excite; such a
// pressure then stays and drives the vertical velocity in alternate columns up and down.
//
// The pressure of this correction is the total one, d->P plus the hydrostatic part g eta of the water level that the
// predictor of the stage used (d->ETAH; rc_level, rc_gravity). In deep water the two cancel below the waves. With d->P
// alone, about -g eta there, the correction was a flux up the slope of the short waves, over the whole depth: negative
// damping that grows with the depth and with dt. Beside a ship in a lock chamber the waves of the grid scale grew: from
// about 25 m of water (forces of +-60 kN on a barge of 135 m), at N 47 0.75 but not at 0.3.
// Both parts need the same alpha dt, that of the stage: before the projection those of d->P are set anew from the old
// pressure (nhflow_pjm_corr::rhs; none with A 520 1, whose predictor takes no pressure). With those of the last projection,
// of the stage before, half of the level part was left over the whole depth, and the surface beside a hull grew in a
// checkerboard from N 47 0.62 on (0.001 to 0.3 m/s within 70 steps at 0.75).
//
// The face velocities have a history of their own (rc_carry). Without it every stage started from the mean of the two cell
// velocities, and these feel the pressure gradient over two cells: in a flow that accelerates over many time steps the water
// at a face followed the mean gradient of the faces around it and not its own, the one of the matrix. The pressure beside
// a hull that accelerates was then that of a stencil of twice the width: box of 28 x 6.5 m in sway (T 7 s, water 60 m, dx
// 3 m), added mass 0.41 to 0.63 of the exact one, depending on where in its cell the wall lies, 0.64 with dx 1.5 m; a vessel
// of 132 m (dx 3 m) had 0.68 of her added yaw inertia and yawed 10 % too much in waves. Fixed hulls and the damping were
// right. Now (with the loads taken at the hull, sixdof_obj_nhflow::force_calc_stl) 0.84 to 0.92 in sway, 0.99 to 1.03 in heave.
//
// The velocities U, V, W of a cut cell are those of its water, the open fractions belong to the fluxes. Hence
//   - the pressure gradient acts on W of a cut cell in full (mobility_w): with W corrected by b times the gradient and
//     its flux b W the projection got b^2 of the flux it asked for, every step anew, and took energy from the waves
//     at the hull,
//   - the water level of a column that the hull covers in part follows from the inflow over the open part of the column,
//     without the body that leaves through its top (level_rate). With the whole column width the level followed the
//     inflow only with the fraction b.
// The Rhie-Chow correction at the faces of such a column has its open share as well (level_share), or the faster level made it
// unstable in deep water. Reflection of waves of 7 s from a wall down to the bed (dx = 3 m), the wall on a cell face / a third /
// half / two thirds of a cell into the cell: 0.94 / 0.79 / 0.63 / 0.76 before, now 0.94 / 0.94 / 0.94 / 0.83.

#include"lexer.h"
#include"fdm_nhf.h"
#include"increment.h"
#include"nhflow_srchull.h"
#include"nhflow_drywall.h"
#include"ghostcell.h"
#include"slice.h"
#include<vector>
#include"nhflow_curv.h"
#include"sflow_curv.h"
#include<cmath>

// Curvilinear grid (G 50, the open faces of the fixed solids): u_face is the velocity along the normal of the face, the mean of
// the two cells, the corrections of the faces are those along the normal over the distance of the centres along it
// (nhflow_curv.h). In the columns near the solid the divergence is the sum of the face velocities times the face lengths over
// the area, in place of the chain rule on the cell centres, which would reach through a wall.

// nhflow_membrane_beta.h (below), for extend_pressure
inline double nhflow_membrane_node_open(lexer*, const fdm_nhf*, int, int, int);

// The face corrections (d->MRCX, MRCY, MRGX, MRGY) belong to the faces i+1/2, j+1/2 of the cells, F of the cell in front of the
// first one to the wall at the lower end. At a wall the correction is 0 and changes its sign behind it, then the Rhie-Chow
// correction of the wall face is 0 as well. The exchange of the ghost cells mirrors F as a cell value: the wall at the lower
// end of x and y had the correction of the first inner face, the one at the upper end 0. The flow around a hull differed at
// the two walls of a lock chamber, one of the slits beside a ship in the middle carried 10 % more water than the other, and
// the ship had a side force.
inline void nhflow_facecorr_wall(lexer *p, double *F, int dir)
{
    int i,j,k;
    const int marge = increment::marge;
    
    if(dir==1)
    LOOP
    {
        if(p->flag4[Im1JK]<0 && p->IO[Im1JK]==0)
        {
        F[Im1JK] = 0.0;
        F[Im2JK] = -F[IJK];
        }
        
        if(p->flag4[Ip1JK]<0 && p->IO[Ip1JK]==0)
        {
        F[IJK] = 0.0;
        F[Ip1JK] = -F[Im1JK];
        }
    }
    
    if(dir==2)
    LOOP
    {
        if(p->flag4[IJm1K]<0)
        {
        F[IJm1K] = 0.0;
        F[IJm2K] = -F[IJK];
        }
        
        if(p->flag4[IJp1K]<0)
        {
        F[IJK] = 0.0;
        F[IJp1K] = -F[IJm1K];
        }
    }
}

// after nhflow_facecorr_wall: the two headers include each other
#include"nhflow_membrane_beta.h"

namespace nhflow_bodyflux
{
    const int nnear = 4;
    const double bopen = 2.0e-4;   // links with less are closed (inside the body)
    const double bshare = 0.2;     // least open part of a column in the water level (time step)
    
    // X 15 11, or the open faces of the fixed solids (d->openfix, nhflow_forcing_open.cpp)
    inline bool on(lexer *p, const fdm_nhf *d)
    {
        return (p->X15==11 && p->X10>0) || d->openfix;
    }
    
    inline bool active(lexer *p, const fdm_nhf *d)
    {
        return on(p,d) && d->FBUX!=nullptr && d->MBX!=nullptr;
    }
    
    // the level set of the body
    inline const double* level_set(const fdm_nhf *d)
    {
        return d->openship ? d->LSALL : (d->openfix ? d->LSFIX : d->FB);
    }
    
    // a column of a fixed solid without water, beside a floating body (d->openship)
    inline bool fixed_column(const fdm_nhf *d, int q)
    {
        return d->openship && d->QMB[q]<=bopen;
    }
    
    // open part of the cells that the hull leaves (X 15 11), without the fixed solids
    inline const double* hull_open(const fdm_nhf *d)
    {
        return d->openship ? d->HMB : d->MBZ;
    }
    
    // the conservative form of the pressure force (nhflow_pjm_cons.h): without a body, and with fixed solids alone; with a
    // floating body nowhere, as without the fixed solids
    inline bool cons_on(const fdm_nhf *d)
    {
        return d->MBETA==nullptr || (d->openfix && !d->openship);
    }
    
    // ... beside a fixed solid: not in the columns near it
    inline bool cons(const fdm_nhf *d, int q)
    {
        return !d->openfix || d->FBNEAR[q]==0;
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
    
    // the columns with the fluxes at the faces of the body in their divergence (rhs)
    inline bool near(lexer *p, const fdm_nhf *d, int i, int j)
    {
        const int *nb = d->FBNEAR;
        
        return nb[IJ]==1 || nb[Ip1J]==1 || nb[Im1J]==1 || nb[IJp1]==1 || nb[IJm1]==1;
    }
    
    // the distance of the centres of the two cells of face i+1/2 (dir 1) or j+1/2 (dir 2), on a curvilinear grid along the normal
    inline double dface(lexer *p, int dir, int i, int j)
    {
        if(p->geo_curv==1)
        return sflow_curv::dnorm(p,dir,i,j);
        
        return dir==1 ? p->DXP[i+increment::marge] : p->DYP[j+increment::marge];
    }
    
    // the mean velocity of the cells q and qn along the normal of their face, face i+1/2 (dir 1) or j+1/2 (dir 2) of column i, j
    inline double uface(lexer *p, int dir, const double *U, const double *V, int q, int qn, int i, int j)
    {
        if(p->geo_curv==1)
        {
        double nx,ny,len;
        nhflow_curv::normal(p,dir,i,j,nx,ny,len);
        return 0.5*(U[q] + U[qn])*nx + 0.5*(V[q] + V[qn])*ny;
        }
        
        return dir==1 ? 0.5*(U[q] + U[qn]) : 0.5*(V[q] + V[qn]);
    }
    
    // the level of the hydrostatic terms at the input of the stage (nhflow_momentum_func::reconstruct)
    inline void rc_level(lexer *p, fdm_nhf *d, slice &E)
    {
        const int n2 = p->imax*p->jmax;
        
        if(d->ETAH==nullptr)
        p->Darray(d->ETAH,n2);
        
        for(int q=0; q<n2; ++q)
        d->ETAH[q] = E.V[q];
    }
    
    // the correction of the faces by the gradient of this level, a = alpha dt of the stage, after the forcing (it sets
    // the open fractions of the links) and before the projection; not at a face to a dry column
    inline void rc_gravity(lexer *p, fdm_nhf *d, ghostcell *pgc, double a)
    {
        if(d->ETAH==nullptr || d->MBX==nullptr)
        return;
        
        int i,j,k;
        const int marge = increment::marge;
        const double *E = d->ETAH;
        const double ag = a*fabs(p->W22);
        
        if(d->MRGX==nullptr)
        {
        p->Darray(d->MRGX,p->imax*p->jmax*(p->kmax+2));
        p->Darray(d->MRGY,p->imax*p->jmax*(p->kmax+2));
        p->Darray(d->RBX,p->imax*p->jmax*(p->kmax+2));
        p->Darray(d->RBY,p->imax*p->jmax*(p->kmax+2));
        }
        
        // the open fractions of this stage, which the corrections of its projection have as well (open_share)
        const int nc = p->imax*p->jmax*(p->kmax+2);
        
        for(int q=0; q<nc; ++q)
        {
        d->RBX[q] = d->MBX[q];
        d->RBY[q] = d->MBY[q];
        }
        
        LOOP
        {
        d->MRGX[IJK] = (p->wet[IJ]==1 && p->wet[Ip1J]==1) ? -ag*d->MBX[IJK]*(E[Ip1J] - E[IJ])/dface(p,1,i,j) : 0.0;
        
        if(p->j_dir==1)
        d->MRGY[IJK] = (p->wet[IJ]==1 && p->wet[IJp1]==1) ? -ag*d->MBY[IJK]*(E[IJp1] - E[IJ])/dface(p,2,i,j) : 0.0;
        }
        
        pgc->start4V(p,d->MRGX,1);
        nhflow_facecorr_wall(p,d->MRGX,1);
        
        if(p->j_dir==1)
        {
        pgc->start4V(p,d->MRGY,1);
        nhflow_facecorr_wall(p,d->MRGY,2);
        }
    }
    
    // checkpoints (P 48, I 45): the open fractions, the wall velocities and the face velocities of the last stage, which the
    // fluxes of the next one take. field(name, kind, pointer), kind S column, C cells; has(name): in the checkpoint that is
    // read (the arrays made in the first step are made here then), empty: written
    template <typename F, typename H> void ckpt_fields(lexer *p, fdm_nhf *d, F &&field, H &&has, bool restore)
    {
        struct {const char *n; double **a; double v;} cells[] = {{"MBETA",&d->MBETA,1.0},{"MCHI",&d->MCHI,0.0},{"MRCX",&d->MRCX,0.0},
            {"MRCY",&d->MRCY,0.0},{"MBX",&d->MBX,1.0},{"MBY",&d->MBY,1.0},{"MBZ",&d->MBZ,1.0},{"MRGX",&d->MRGX,0.0},{"MRGY",&d->MRGY,0.0},
            {"RBX",&d->RBX,0.0},{"RBY",&d->RBY,0.0},{"RKX",&d->RKX,0.0},{"RKY",&d->RKY,0.0},{"RNX",&d->RNX,0.0},{"RNY",&d->RNY,0.0},
            {"FBUX",&d->FBUX,0.0},{"FBUY",&d->FBUY,0.0},{"FBWZ",&d->FBWZ,0.0},{"FBDU",&d->FBDU,0.0},{"FBDV",&d->FBDV,0.0},{"ETAH",&d->ETAH,0.0},
            {"HMB",&d->HMB,1.0},{"LSALL",&d->LSALL,0.0}};
        
        for(auto &c : cells)
        {
            const bool column = c.a==&d->ETAH;
            const int n = p->imax*p->jmax*(column ? 1 : p->kmax+2);
            
            if(restore && *c.a==nullptr && has(c.n))
            {
                p->Darray(*c.a,n);
                
                for(int q=0; q<n; ++q)
                (*c.a)[q] = c.v;
            }
            
            if(*c.a!=nullptr)
            field(c.n,column ? 'S' : 'C',*c.a);
        }
    }
    
    // vertical mobility of the water in a cell: 1 in a cut cell, b of the link elsewhere (closed inside the body)
    inline double mobility_w(lexer *p, const fdm_nhf *d, double b)
    {
        return (active(p,d) && d->thinbody==nullptr && b>bopen) ? 1.0 : b;
    }
    
    // rate of the water level in a column with the top cell q from its net inflow K (per column area). The inflow raises
    // the water over the open part b of the column and lets the body through the rest, K = b deta/dt + (1 - b) w_b
    inline double level_rate(lexer *p, const fdm_nhf *d, int q, double K)
    {
        if(!active(p,d) || d->thinbody!=nullptr)
        return K;
        
        const double b = d->MBZ[q];
        
        return (b>bopen && b<1.0) ? (K - (1.0 - b)*d->FBWZ[q])/MAX(b,bshare) : K;
    }
    
    // share of the Rhie-Chow correction in the columns that the hull covers in part (their level reacts faster by 1/b)
    inline double level_share(lexer *p, const fdm_nhf *d, int ii, int jj)
    {
        // not with the wall of the source hull alone (NHF_SRC_WALL=5): its d->MBZ holds no open parts of columns
        if(!active(p,d))
        return 1.0;
        
        const double b = d->MBZ[(ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + p->knoz-1-p->kmin];
        
        return b>bopen ? MAX(b,bshare) : 1.0;
    }
    
    // The corrections of the faces hold the open fraction b, as those of the matrix and of the cells. The water in the open part of
    // a face feels the whole pressure gradient, its flux has the b: with the correction b dU the flux got b^2 (as W of a cut
    // cell, mobility_w). Heave added mass of the box of 28 m, its bottom in a cell (dx 3 m): 1.05 of the exact one, now 1.02
    inline double open_share(const double *b, int q)
    {
        return (b!=nullptr && b[q]>bopen) ? 1.0/b[q] : 1.0;
    }
    
    // Rhie-Chow correction of the velocity at the x face (i+1/2,j,k) / y face (i,j+1/2,k): the correction of the face
    // by the pressure of the last projection (d->MRCX, MRCY, nhflow_membrane_rc_store) minus the mean of the corrections
    // of its two cells (each the mean of its two faces, as the pressure gradient of the cell), and the difference that the
    // stages before have left (d->RKX, RKY, rc_carry)
    inline double rcx(lexer *p, const fdm_nhf *d, int i, int j, int k)
    {
        const int marge = increment::marge;
        
        if(d->FBNEAR[IJ]==0 && d->FBNEAR[Ip1J]==0)
        return 0.0;
        
        // no flux through the face to a dry column that is a wall (A 541, nhflow_drywall.h)
        if(nhflow_drywall::wall(p,IJ) || nhflow_drywall::wall(p,Ip1J))
        return 0.0;
        
        const double dxs = dface(p,1,i-1,j), dxc = dface(p,1,i,j), dxn = dface(p,1,i+1,j);
        const double bf = open_share(d->RBX,IJK);
        auto rc = [&](const double *C)
        {return bf*C[IJK] - 0.5*((dxc*C[IJK] + dxs*C[Im1JK])/(dxc+dxs) + (dxn*C[Ip1JK] + dxc*C[IJK])/(dxn+dxc));};
        
        return MIN(level_share(p,d,i,j),level_share(p,d,i+1,j))*(rc(d->MRCX) + (d->MRGX!=nullptr ? rc(d->MRGX) : 0.0))
             + (d->RKX!=nullptr ? d->RKX[IJK] : 0.0);
    }
    
    inline double rcy(lexer *p, const fdm_nhf *d, int i, int j, int k)
    {
        const int marge = increment::marge;
        
        if(d->FBNEAR[IJ]==0 && d->FBNEAR[IJp1]==0)
        return 0.0;
        
        if(nhflow_drywall::wall(p,IJ) || nhflow_drywall::wall(p,IJp1))
        return 0.0;
        
        const double dys = dface(p,2,i,j-1), dyc = dface(p,2,i,j), dyn = dface(p,2,i,j+1);
        const double bf = open_share(d->RBY,IJK);
        auto rc = [&](const double *C)
        {return bf*C[IJK] - 0.5*((dyc*C[IJK] + dys*C[IJm1K])/(dyc+dys) + (dyn*C[IJp1K] + dyc*C[IJK])/(dyn+dyc));};
        
        return MIN(level_share(p,d,i,j),level_share(p,d,i,j+1))*(rc(d->MRCY) + (d->MRGY!=nullptr ? rc(d->MRGY) : 0.0))
             + (d->RKY!=nullptr ? d->RKY[IJK] : 0.0);
    }
    
    // The difference D between the velocity of a face and the mean of its two cells goes from stage to stage as the cell
    // velocities do, U = (1 - alpha) U^n + alpha U(stage before) + ..., for the stage with alpha; once per stage, after the
    // forcing and before rc_gravity (the corrections of the last projection are still in place).
    //   - A closed face has the velocity of the body, D = 0.
    //   - The forcing sets the velocity of the cells of the body, not that of the water at an open face next to them: its part
    //     in the mean is taken out.
    //   - The flow carries the difference away, once per cell that it crosses (rate |U|/dx): in a steady current D would
    //     otherwise add up the difference between the advection of the faces and that of the cells.
    //   - At the columns that the hull covers in part it decays slowly, 0.1 sqrt(g/dx) (1 - level_share). Their level is set to that
    //     of the water around them (nhflow_fsf_body), which gave a little energy to the water in the slits beside a hull: a barge
    //     in a deep lock chamber, one layer over her draught, an oscillation of the slits of 3 s doubled within 150 s. A fifth
    //     of this rate keeps it constant, now it falls to a third within 70 s.
    inline void rc_carry(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha)
    {
        if(!active(p,d) || d->thinbody!=nullptr || d->MRCX==nullptr)
        return;
        
        int i,j,k;
        const int marge = increment::marge;
        
        if(d->RKX==nullptr)
        {
        const int nc = p->imax*p->jmax*(p->kmax+2);
        
        p->Darray(d->RKX,nc);
        p->Darray(d->RKY,nc);
        p->Darray(d->RNX,nc);
        p->Darray(d->RNY,nc);
        }
        
        pgc->start4V(p,d->FBDU,1);
        
        if(p->j_dir==1)
        pgc->start4V(p,d->FBDV,1);
        
        const bool first = alpha>0.999;     // first stage: from the start of the time step
        
        LOOP
        {
            double r = 1.0;
            
            if(first)
            {
            const double wx = p->geo_curv==1 ? nhflow_curv::width1(p,i,j) : p->DXN[IP];
            const double wy = p->geo_curv==1 ? nhflow_curv::width2(p,i,j) : p->DYN[JP];
            const double dx = p->j_dir==1 ? MIN(wx,wy) : wx;
            const double sh = MIN(level_share(p,d,i,j),MIN(level_share(p,d,i+1,j),level_share(p,d,i,j+1)));
            double u1 = d->U[IJK], u2 = d->V[IJK];
            
                if(p->geo_curv==1)
                {
                double nx,ny,len;
                nhflow_curv::normal(p,1,i,j,nx,ny,len);
                u1 = d->U[IJK]*nx + d->V[IJK]*ny;
                nhflow_curv::normal(p,2,i,j,nx,ny,len);
                u2 = d->U[IJK]*nx + d->V[IJK]*ny;
                }
            
            const double cu = fabs(u1)/wx + (p->j_dir==1 ? fabs(u2)/wy : 0.0);
            
            r = 1.0/(1.0 + p->dt*(cu + 0.1*(1.0 - sh)*sqrt(fabs(p->W22)/dx)));
            }
            
            const double Dx = d->MBX[IJK]>bopen ? r*rcx(p,d,i,j,k) : 0.0;
            
            if(first)
            d->RNX[IJK] = Dx;
            
            d->RKX[IJK] = (1.0-alpha)*d->RNX[IJK] + alpha*Dx - uface(p,1,d->FBDU,d->FBDV,IJK,Ip1JK,i,j);
            
            if(p->j_dir==1)
            {
            const double Dy = d->MBY[IJK]>bopen ? r*rcy(p,d,i,j,k) : 0.0;
            
            if(first)
            d->RNY[IJK] = Dy;
            
            d->RKY[IJK] = (1.0-alpha)*d->RNY[IJK] + alpha*Dy - uface(p,2,d->FBDU,d->FBDV,IJK,IJp1K,i,j);
            }
        }
        
        pgc->start4V(p,d->RKX,1);
        nhflow_facecorr_wall(p,d->RKX,1);
        
        if(p->j_dir==1)
        {
        pgc->start4V(p,d->RKY,1);
        nhflow_facecorr_wall(p,d->RKY,2);
        }
    }
    
    // curvilinear grid: the horizontal divergence of the mean cell velocities at level k from the face velocities (below the bed
    // 0, as nhflow_curv::divh_level), for the columns near the solid
    inline double divh_faces(lexer *p, const double *U, const double *V, int i, int j, int k)
    {
        const int marge = increment::marge;
        const double fac = p->DZN[KM1]/(p->DZN[KP]+p->DZN[KM1]);
        
        auto div = [&](int kk)
        {
            const int q = (i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax + kk-p->kmin;
            const int qx = p->jmax*p->kmax, qy = p->kmax;
            
            return (uface(p,1,U,V,q,q+qx,i,j)*p->LEN1[IJ] - uface(p,1,U,V,q-qx,q,i-1,j)*p->LEN1[Im1J]
                  + uface(p,2,U,V,q,q+qy,i,j)*p->LEN2[IJ] - uface(p,2,U,V,q-qy,q,i,j-1)*p->LEN2[IJm1])/p->AREA2D[IJ];
        };
        
        return (1.0-fac)*div(k) + (k==0 ? 0.0 : fac*div(k-1));
    }
    
    // curvilinear grid: the gradient of the values f at a cell from its neighbours through the open parts b of the faces between
    // them (the closed part: no gradient), b of the faces to i+1, i-1, j+1, j-1
    inline void grad_open(lexer *p, int i, int j, double fc, double fe, double fw, double fn, double fs, double be, double bw, 
                          double bn, double bs, double &gx, double &gy)
    {
        nhflow_curv::grad5(p,i,j,fc+be*(fe-fc),fc-bw*(fc-fw),fc+bn*(fn-fc),fc-bs*(fc-fs),gx,gy);
    }
    
    // curvilinear grid: the non-orthogonal part of the horizontal Laplacian of P at level k (nhflow_curv::kflux_level), through
    // the open parts of the faces
    template <typename OK> double kflux_open(lexer *p, const fdm_nhf *d, const double *P, int i, int j, int k, OK ok)
    {
        auto F = [&](int a, int b) { return P[(a-p->imin)*p->jmax*p->kmaxF + (b-p->jmin)*p->kmaxF + k-p->kmin]; };
        auto B = [&](const double *b, int a, int c) { return b[(a-p->imin)*p->jmax*p->kmax + (c-p->jmin)*p->kmax + k-p->kmin]; };
        auto g = [&](int a, int b, double &gx, double &gy)
        {
            grad_open(p,a,b,F(a,b),F(a+1,b),F(a-1,b),F(a,b+1),F(a,b-1),B(d->MBX,a,b),B(d->MBX,a-1,b),B(d->MBY,a,b),B(d->MBY,a,b-1),gx,gy);
        };
        
        double s=0.0,gx0,gy0,gx,gy,kx,ky;
        g(i,j,gx0,gy0);
        
        const int di[4]={1,-1,0,0}, dj[4]={0,0,1,-1};
        
        for(int q=0; q<4; ++q)
        {
            const int a=i+di[q], b=j+dj[q];
            
            if(!ok(a,b))
            continue;
            
            const int dir = q<2 ? 1 : 2, fi = q==1 ? i-1 : i, fj = q==3 ? j-1 : j;
            const double o = B(dir==1 ? d->MBX : d->MBY,fi,fj);
            
            if(o<=bopen)
            continue;
            
            nhflow_curv::kvec(p,dir,fi,fj,kx,ky);
            g(a,b,gx,gy);
            s += (q==0 || q==2 ? 1.0 : -1.0)*o*0.5*((gx0+gx)*kx + (gy0+gy)*ky);
        }
        
        return s/p->AREA2D[(i-p->imin)*p->jmax + (j-p->jmin)];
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
        
        auto dx = [&](int qc, int qn, int qf, int di, int dk) 
        {return (1.0 - d->MBX[qf])*(ubx[qf] - uface(p,1,U,V,qc,qn,i+di,j)) + (rc ? d->MBX[qf]*rcx(p,d,i+di,j,k+dk) : 0.0);};
        
        auto dy = [&](int qc, int qn, int qf, int dj, int dk) 
        {return (1.0 - d->MBY[qf])*(uby[qf] - uface(p,2,U,V,qc,qn,i,j+dj)) + (rc ? d->MBY[qf]*rcy(p,d,i,j+dj,k+dk) : 0.0);};
        
        auto dz = [&](int qc) {return (1.0 - d->MBZ[qc])*(wbz[qc] - W[qc]);};
        
        int n=0;
        LOOP
        {
            if(p->wet[IJ]==1 && p->deep[IJ]==1 && p->flag7[FIJK]>0 && near(p,d,i,j))
            {
                const bool bed = (k==0);
                const double fac = p->DZN[KM1]/(p->DZN[KP]+p->DZN[KM1]);
                
                double div = 0.0;
                
                if(p->geo_curv==1)
                {
                const double Le = p->LEN1[IJ], Lw = p->LEN1[Im1J], Ln = p->LEN2[IJ], Ls = p->LEN2[IJm1], A = p->AREA2D[IJ];
                
                div = (1.0-fac)*(dx(IJK,Ip1JK,IJK,0,0)*Le - dx(Im1JK,IJK,Im1JK,-1,0)*Lw
                               + dy(IJK,IJp1K,IJK,0,0)*Ln - dy(IJm1K,IJK,IJm1K,-1,0)*Ls)/A;
                
                if(!bed)
                div += fac*(dx(IJKm1,Ip1JKm1,IJKm1,0,-1)*Le - dx(Im1JKm1,IJKm1,Im1JKm1,-1,-1)*Lw
                          + dy(IJKm1,IJp1Km1,IJKm1,0,-1)*Ln - dy(IJm1Km1,IJKm1,IJm1Km1,-1,-1)*Ls)/A;
                }
                
                else
                {
                div = (1.0-fac)*(dx(IJK,Ip1JK,IJK,0,0) - dx(Im1JK,IJK,Im1JK,-1,0))/p->DXN[IP];
                
                if(!bed)
                div += fac*(dx(IJKm1,Ip1JKm1,IJKm1,0,-1) - dx(Im1JKm1,IJKm1,Im1JKm1,-1,-1))/p->DXN[IP];
                
                if(p->j_dir==1)
                {
                div += (1.0-fac)*(dy(IJK,IJp1K,IJK,0,0) - dy(IJm1K,IJK,IJm1K,-1,0))/p->DYN[JP];
                
                if(!bed)
                div += fac*(dy(IJKm1,IJp1Km1,IJKm1,0,-1) - dy(IJm1Km1,IJKm1,IJm1Km1,-1,-1))/p->DYN[JP];
                }
                }
                
                div += p->sigz[IJ]*(dz(IJK) - (bed ? 0.0 : dz(IJKm1)))/p->DZP[KM1];
                
                d->rhsvec.V[n] -= div/adt;
            }
        ++n;
        }
    }
    
    // beside a fixed solid (d->openfix): the outflow of a cut column in the time step is no more than its water above the
    // dry depth A 544. The faces take the mean velocity of their two cells and the depth between them, a column with a small
    // open part at the end of a pier ran dry and was set back to A 544 in every step, which added water
    inline void dry_limit(lexer *p, fdm_nhf *d, ghostcell *pgc)
    {
        if(!d->openfix || d->ETAH==nullptr)
        return;
        
        if(d->DRYLIM==nullptr)
        d->DRYLIM = new slice4(p);
        
        int i,j,k;
        const int marge = increment::marge;
        slice4 &R = *d->DRYLIM;
        int n=0;
        
        SLICELOOP4
        {
        R(i,j) = 1.0;
        
        k = p->knoz-1;
        const double b = d->MBZ[IJK];
        
            // (not the columns that only a hull covers in part)
            if(b<1.0 && b>bopen && p->wet[IJ]==1 && (!d->openship || d->QMB[IJ]<1.0))
            {
            double Q=0.0;
            
                if(p->geo_curv==1)
                for(k=0;k<p->knoz;++k)
                Q += p->DZN[KP]*(MAX(d->FEx[IJK],0.0)*p->LEN1[IJ] - MIN(d->FEx[Im1JK],0.0)*p->LEN1[Im1J]
                              +  MAX(d->FEy[IJK],0.0)*p->LEN2[IJ] - MIN(d->FEy[IJm1K],0.0)*p->LEN2[IJm1])/p->AREA2D[IJ];
                
                else
                for(k=0;k<p->knoz;++k)
                Q += p->DZN[KP]*((MAX(d->FEx[IJK],0.0) - MIN(d->FEx[Im1JK],0.0))/p->DXN[IP]
                              +  (MAX(d->FEy[IJK],0.0) - MIN(d->FEy[IJm1K],0.0))/p->DYN[JP]);
            
            const double V = MAX(b,bshare)*MAX(d->ETAH[IJ] + d->depth(i,j) - p->A544,0.0);
            
                if(Q*p->dt>V)
                {
                R(i,j) = V/(Q*p->dt);
                ++n;
                }
            }
        }
        
        if(pgc->globalisum(n)==0)
        return;
        
        pgc->gcslparax(p,R,4);
        
        LOOP
        {
        if(p->flag4[Ip1JK]>0)
        d->FEx[IJK] *= d->FEx[IJK]>0.0 ? R(i,j) : R(i+1,j);
        
        if(p->flag4[IJp1K]>0)
        d->FEy[IJK] *= d->FEy[IJK]>0.0 ? R(i,j) : R(i,j+1);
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
        const double um = uface(p,1,d->U,d->V,IJK,Ip1JK,i,j) + (rc ? rcx(p,d,i,j,k) : 0.0);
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
        const double vm = uface(p,2,d->U,d->V,IJK,IJp1K,i,j) + (rc ? rcy(p,d,i,j,k) : 0.0);
        const double Dm = 0.5*(d->De(i,j) + d->Dw(i,j));
        d->FEy[IJK] = up ? b*(vm>=0.0 ? d->De(i,j) : d->Dw(i,j))*vm + (1.0 - b)*Dm*d->FBUY[IJK] : Dm*(b*vm + (1.0 - b)*d->FBUY[IJK]);

        if(hj && ay[IJK]>=1.0)
        d->FEy[IJK] += cfy()*((d->Dw(i,j) - d->De(i,j)) + (pm(i,j+1,k) - pm(i,j,k)));
        }

        // the surface term of the HLL flux (X 15 11 only; the wall of the source hull has its own terms below)
        if(active(p,d))
        {
        // the surface term of the HLL flux at the faces between two columns with an open water surface: without it the
        // face velocities of the projection leave the waves beside the hull undamped, and in the narrow slits between a
        // ship and the walls of a lock chamber they kept growing (oscillating side forces of the size of the filling
        // forces). Faces at columns whose top cell is in the hull keep the flux of the projection alone.
        // Its speeds are those of long waves, sqrt(g h). In deep water the short waves that it is there for are much slower: it is
        // taken with the speed of waves of the length 2 pi dx, sqrt(tanh(h/dx)/(h/dx)) of it (box in sway as above: 10 % of the
        // added mass at dx 3 m)
        auto deepw = [&](double D, double dx)
        {
            const double kh = MAX(D,1.0e-6)/dx;
            return sqrt(tanh(kh)/kh);
        };
        
        // Beside a fixed solid over the whole depth (d->openfix) the cut columns have a water surface as all others: the term as
        // everywhere else, on the open part of the face. Without it round-off grew in the columns with little water until the
        // water levels on the two sides of a pile differed by 5 % of the wave (A 520 2)
        // With a floating body beside it (d->openship): this term at the faces and columns that the fixed solid cuts, that of the hull at
        // all others near the hull, none where the hull is in the top cell
        const double bopn = d->openfix ? bopen : 1.0;
        
        auto open = [&](int ii, int jj)
        {
            const int q = (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + p->knoz-1-p->kmin;
            return d->MBETA[q]>=bopn && (!d->openship || d->HMB[q]>=1.0);
        };
        
        auto share = [&](const double *MB, const double *QM, int q, int q0, int q1, double D, double dx)
        {
            if(d->openship ? (QM[q0]<1.0 || d->QMB[q0]<1.0 || d->QMB[q1]<1.0 || (d->HNEAR[q0]==0 && d->HNEAR[q1]==0)) : d->openfix)
            return MB[q];
            
            return deepw(D,dx);
        };
        
        ULOOP
        if((d->FBNEAR[IJ]==1 || d->FBNEAR[Ip1J]==1) && open(i,j) && open(i+1,j))
        {
            const double SL = d->Ss[IJK];
            const double SR = d->Sn[IJK];
            
            if(SL<0.0 && SR>0.0)
            d->FEx[IJK] += share(d->MBX,d->QMX,IJK,IJ,Ip1J,0.5*(d->Ds(i,j) + d->Dn(i,j)),p->DXP[IP])*SR*SL/(SR-SL)*(d->Dn(i,j) - d->Ds(i,j));
        }
        
        if(p->j_dir==1)
        VLOOP
        if((d->FBNEAR[IJ]==1 || d->FBNEAR[IJp1]==1) && open(i,j) && open(i,j+1))
        {
            const double SL = d->Se[IJK];
            const double SR = d->Sw[IJK];
            
            if(SL<0.0 && SR>0.0)
            d->FEy[IJK] += share(d->MBY,d->QMY,IJK,IJ,IJp1,0.5*(d->De(i,j) + d->Dw(i,j)),p->DYP[JP])*SR*SL/(SR-SL)*(d->Dw(i,j) - d->De(i,j));
        }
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
