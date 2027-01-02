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

#include"nhflow_curv.h"

#include<unordered_map>

// curvilinear NHFLOW: per grid (lexer) the last U and UH of the velocity pair and their time step
// (start4V); per grid, as the grids of the mesh refinement and the blocks call start4V in turn
namespace
{
struct curv_pair_state
{
    double *up = nullptr, *uhp = nullptr;
    int uc = -1, uhc = -1;
};
std::unordered_map<const lexer*,curv_pair_state> curv_pairs;
}

void nhflow_curv::pair_forget(const lexer *p)
{
    curv_pairs.erase(p);
}
#include"lexer.h"
#include"fdm_nhf.h"
#include"sliceint.h"
#include"ghostcell.h"
#include"nhflow_xwall.h"
#include"open_edge.h"
#include"nhflow_solid_map.h"

// iterate over the precomputed boundary-cell list L (same order as the full sweep)
// entries are (i,j,k,h): h=1 if the cell has a flagged neighbour in x or y,
// h=0 if only the bottom/top neighbour is flagged. For h=0 cells only the
// vertical BC statements (the tail of each loop body) can fire.
#define GCBL_LOOP(T) const std::vector<int> &gcbl_L_ = gcbl_get(p,T,i,j,k); int gcbl_h=0; \
    for(size_t qq_=0; qq_<gcbl_L_.size(); qq_+=4) \
    if((i=gcbl_L_[qq_], j=gcbl_L_[qq_+1], k=gcbl_L_[qq_+2], gcbl_h=gcbl_L_[qq_+3], true))

// The ghost values at a wall: three cells deep, but only as deep as the wall. Behind a solid of one or two cells inside the
// grid the next cell belongs to the water on the other side: the update after each stage wrote the values of this side
// into it (U, V, W and the momentum of the water beside a pier). As FIVEC_WALL (gc_fivec.cpp) and gcsl_depth
// (gcsl_start.cpp). Inside a solid thinner than six cells the values of the two sides meet: every cell takes those of the
// nearest water, the middle one those of the higher index (nhflow_solid_map::nearest). Q1, Q2, Q3: the first, second and
// third cell behind the wall face.
#define GCV_WALL1(Q1) if(nhflow_solid_map::nearest(p,(IJK)/p->kmax,(Q1)/p->kmax))
#define GCV_WALL7(Q1) if(nhflow_solid_map::nearest(p,(FIJK)/p->kmaxF,(Q1)/p->kmaxF))
#define GCV_WALL2(Q2) if(p->flag4[Q2]<=0 && nhflow_solid_map::nearest(p,(IJK)/p->kmax,(Q2)/p->kmax))
#define GCV_WALL3(Q2,Q3) if(p->flag4[Q2]<=0 && p->flag4[Q3]<=0 && nhflow_solid_map::nearest(p,(IJK)/p->kmax,(Q3)/p->kmax))

// A solid at a rank edge (p->solidedge): its cells in the ghost rows of one rank are set by the other one, which fills them
// after the exchange, or has no water next to them and sends values nobody set. The update is done twice there: the second
// exchange sends what the first update has filled, and the own walls are set last
static bool gcv_again=false;
#define GCV_TWICE(CALL) if(p->solidedge==1 && do_comms && !gcv_again) { gcv_again=true; CALL; CALL; gcv_again=false; return; }
// the same where the exchange comes last: once more without it
#define GCV_WALLSLAST(CALL) if(p->solidedge==1 && do_comms && !gcv_again) { gcv_again=true; CALL; set_comms(false); CALL; set_comms(true); gcv_again=false; return; }

// boundary-cell lists for the V-type BC sweeps (NHFLOW/FNPF):
// cells of a ULOOP/VLOOP/WLOOP/LOOP/FLOOP that have at least one face
// neighbour flagged <0. Only these cells can satisfy any of the BC branches,
// so iterating over them in the original order gives identical results.
// Rebuilt once per time step (p->count) and whenever flags are rebuilt.
// The lists live in the lexer they were built from (lexer::gcbl_ijk), so every grid - the rank
// grid and each mesh refinement patch - has its own, and a patch's lists go with its lexer.
#include<vector>

void gcbl_reset_all(lexer *p)
{
    for(int n=0; n<8; ++n)
    p->gcbl_count[n]=-2;
}

// a column of types 4, 5, 7 without a flagged horizontal neighbour (and without a cell that is not fluid) has only its
// bed and top cells in the lists (true: added); flag, kmax, nk: flag4 and the cells or flag7 and the cell faces
static bool gcbl_inner(const lexer *p, const int *flag, int kmax, int nk, bool ydir, std::vector<int> &L, int i, int j)
{
    const int sj = kmax, si = p->jmax*kmax;
    const int *f = flag + (i-p->imin)*si + (j-p->jmin)*sj - p->kmin;
    int ns=0;

    for(int k=0; k<nk; ++k)
    ns |= (f[k]<=0) | (f[k-si]<0) | (f[k+si]<0);

    if(ydir)
    for(int k=0; k<nk; ++k)
    ns |= (f[k-sj]<0) | (f[k+sj]<0);

    if(ns!=0)
    return false;

    const bool lo = f[-1]<0, up = f[nk]<0;

    if(lo || (up && nk==1))
    L.insert(L.end(),{i,j,0,0});

    if(up && nk>1)
    L.insert(L.end(),{i,j,nk-1,0});

    return true;
}

static void gcbl_build_impl(lexer *p, int type, int &i, int &j, int &k)
{
    // during initialisation (count==0) flags may still change: always rebuild
    if(p->gcbl_count[type]==p->count && p->count>0)
    return;

    std::vector<int> &L = p->gcbl_ijk[type];
    L.clear();

    if(type==1)
    ULOOP
    {
    const int h = (p->flag1[Im1JK]<0 || p->flag1[Ip1JK]<0 || p->flag1[IJm1K]<0 || p->flag1[IJp1K]<0) ? 1 : 0;
    if(h==1 || p->flag1[IJKm1]<0 || p->flag1[IJKp1]<0)
    {L.push_back(i); L.push_back(j); L.push_back(k); L.push_back(h);}
    }

    if(type==2)
    VLOOP
    {
    const int h = (p->flag2[Im1JK]<0 || p->flag2[Ip1JK]<0 || p->flag2[IJm1K]<0 || p->flag2[IJp1K]<0) ? 1 : 0;
    if(h==1 || p->flag2[IJKm1]<0 || p->flag2[IJKp1]<0)
    {L.push_back(i); L.push_back(j); L.push_back(k); L.push_back(h);}
    }

    if(type==3)
    WLOOP
    {
    const int h = (p->flag3[Im1JK]<0 || p->flag3[Ip1JK]<0 || p->flag3[IJm1K]<0 || p->flag3[IJp1K]<0) ? 1 : 0;
    if(h==1 || p->flag3[IJKm1]<0 || p->flag3[IJKp1]<0)
    {L.push_back(i); L.push_back(j); L.push_back(k); L.push_back(h);}
    }

    if(type==4)
    SLICEBASELOOP
    if(!gcbl_inner(p,p->flag4,p->kmax,p->knoz,true,L,i,j))
    KLOOP
    PCHECK
    {
    const int h = (p->flag4[Im1JK]<0 || p->flag4[Ip1JK]<0 || p->flag4[IJm1K]<0 || p->flag4[IJp1K]<0) ? 1 : 0;
    if(h==1 || p->flag4[IJKm1]<0 || p->flag4[IJKp1]<0)
    {L.push_back(i); L.push_back(j); L.push_back(k); L.push_back(h);}
    }

    if(type==7)
    SLICEBASELOOP
    if(!gcbl_inner(p,p->flag7,p->kmaxF,p->knoz+1,true,L,i,j))
    FKLOOP
    FPCHECK
    {
    const int h = (p->flag7[FIm1JK]<0 || p->flag7[FIp1JK]<0 || p->flag7[FIJm1K]<0 || p->flag7[FIJp1K]<0) ? 1 : 0;
    if(h==1 || p->flag7[FIJKm1]<0 || p->flag7[FIJKp1]<0)
    {L.push_back(i); L.push_back(j); L.push_back(k); L.push_back(h);}
    }

    // type 5: type 4 on a grid with one cell in y (j_dir 0), h from the x neighbours only. The y statements of the
    // V-type sweeps that use it (start4V, start5V) are skipped for j_dir 0, so a cell with only flagged y neighbours
    // (in 1D every cell) has nothing to do but the vertical ones: the same assignments in the same order
    if(type==5)
    SLICEBASELOOP
    if(!gcbl_inner(p,p->flag4,p->kmax,p->knoz,false,L,i,j))
    KLOOP
    PCHECK
    {
    const int h = (p->flag4[Im1JK]<0 || p->flag4[Ip1JK]<0) ? 1 : 0;
    if(h==1 || p->flag4[IJKm1]<0 || p->flag4[IJKp1]<0)
    {L.push_back(i); L.push_back(j); L.push_back(k); L.push_back(h);}
    }

    // type 6: the copies of start7S as (ghost, cell) index pairs, in the order of the sweep over the type 7 list
    if(type==6)
    SLICEBASELOOP
    {
    // (a column as in gcbl_inner: the cells below the bed and above the surface alone)
    std::vector<int> bt;

        if(gcbl_inner(p,p->flag7,p->kmaxF,p->knoz+1,true,bt,i,j))
        {
        k=0;
        const int c = FIJK;

            if(p->flag7[c-1]<0)
            L.insert(L.end(),{c-1,c});

            if(p->flag7[c+p->knoz+1]<0)
            L.insert(L.end(),{c+p->knoz+1,c+p->knoz});

        continue;
        }

    FKLOOP
    FPCHECK
    {
    const int c = FIJK;
    const int nb[6] = {FIm1JK, FIp1JK, FIJm1K, FIJp1K, FIJKm1, FIJKp1};

        for(int m=0; m<6; ++m)
        if(p->flag7[nb[m]]<0 && (m>3 || nhflow_solid_map::nearest(p,c/p->kmaxF,nb[m]/p->kmaxF)))
        {L.push_back(nb[m]); L.push_back(c);}
    }
    }

    p->gcbl_count[type]=p->count;
}

static const std::vector<int>& gcbl_get(lexer *p, int type, int &i, int &j, int &k)
{
    gcbl_build_impl(p,type,i,j,k);
    return p->gcbl_ijk[type];
}

void ghostcell::start1V(lexer *p, double *f, int gcv)
{
    //  MPI Boundary Swap
    if(do_comms)
    gcparaxV1(p, f, gcv);
    if(do_comms)
    gcparacoxV1(p, f, gcv);
    

    // inflow outflow logic

    int inflow_side=0;
    int outflow_side=0;

    if(p->B60>=1 && p->river_xm==1)
        inflow_side=1;

    if(p->B98>=3)
        inflow_side=1;

    if(p->B99>=3)
        outflow_side=1;

    if(p->B60>=1 && p->river_xp==1)
        outflow_side=1;

    // iowave Riemann / Flather edges (B 520 method 3, 4)
    if(p->open_xm==1)
        inflow_side=1;

    if(p->open_xp==1)
        outflow_side=1;

    // 10 U
    // 11 V
    // 12 W
    // 14 ETA
    starttime=timer();
    GCBL_LOOP(1)
    {
    if(gcbl_h==1)
    {
        // the walls of solids inside the grid (a breakwater, a pier) are closed on an in- or outflow side as well: only the
        // faces on the side of the grid are open (open_edge.h), as in y (start2V)
        const int inflow = (inflow_side==1 && p->flag1[Im1JK]<0 && !solid_xface(p,Im1JK,p->origin_i+i,0)) ? 1 : 0;
        const int outflow = (outflow_side==1 && p->flag1[Ip1JK]<0 && !solid_xface(p,Ip2JK,p->origin_i+i+1,p->gknox-1)) ? 1 : 0;

        // s
        // U
        if(p->flag1[Im1JK]<0 && gcv==10 && inflow==0)
            f[Im1JK] = 0.5*fabs(p->W22)*d->eta(i-1,j)*d->eta(i-1,j) + fabs(p->W22)*d->eta(i-1,j)*d->dfx(i,j);

        if(p->flag1[Im1JK]<0 && gcv==10 && inflow==1)
            f[Im1JK] = d->UH[Im1JK]*d->U[Im1JK] + 0.5*fabs(p->W22)*d->eta(i-1,j)*d->eta(i-1,j) + fabs(p->W22)*d->eta(i-1,j)*d->dfx(i,j);

        // V
        if(p->flag1[Im1JK]<0 && gcv==11 && inflow==0)
            f[Im1JK] = 0.0;

        if(p->flag1[Im1JK]<0 && gcv==11 && inflow>=1)
            f[Im1JK] = d->VH[Im1JK]*d->U[Im1JK];

        // W
        if(p->flag1[Im1JK]<0 && gcv==12 && inflow==0)
            f[Im1JK] = 0.0;

        if(p->flag1[Im1JK]<0 && gcv==12 && inflow>=1)
            f[Im1JK] = d->WH[Im1JK]*d->U[Im1JK];

        // ETA
        if(p->flag1[Im1JK]<0 && gcv==14 && inflow==0)
            f[Im1JK] = 0.0;

        if(p->flag1[Im1JK]<0 && gcv==14 && inflow>=1)
            f[Im1JK] = d->UH[Im1JK];

        // n
        // U
        if(p->flag1[Ip1JK]<0 && gcv==10 && outflow==0)
            f[Ip1JK] = 0.5*fabs(p->W22)*d->eta(i+2,j)*d->eta(i+2,j) + fabs(p->W22)*d->eta(i+2,j)*d->dfx(i+1,j);

        if(p->flag1[Ip1JK]<0 && gcv==10 && outflow==1)
            f[Ip1JK] = d->UH[Ip2JK]*d->U[Ip2JK] + 0.5*fabs(p->W22)*d->eta(i+2,j)*d->eta(i+2,j) + fabs(p->W22)*d->eta(i+2,j)*d->dfx(i+1,j);

        // V
        if(p->flag1[Ip1JK]<0 && gcv==11 && outflow==0)
            f[Ip1JK] = 0.0;

        if(p->flag1[Ip1JK]<0 && gcv==11 && outflow==1)
            f[Ip1JK] = d->VH[Ip2JK]*d->U[Ip2JK];

        // W
        if(p->flag1[Ip1JK]<0 && gcv==12 && outflow==0)
            f[Ip1JK] = 0.0;

        if(p->flag1[Ip1JK]<0 && gcv==12 && outflow==1)
            f[Ip1JK] = d->WH[Ip2JK]*d->U[Ip2JK];

        // ETA
        if(p->flag1[Ip1JK]<0 && gcv==14 && outflow==0)
            f[Ip1JK] = 0.0;

        if(p->flag1[Ip1JK]<0 && gcv==14 && outflow==1)
            f[Ip1JK] = d->UH[Ip2JK];

        // e
        if(p->flag1[IJm1K]<0 && p->j_dir==1)
            f[IJm1K] = 0.0;

        // w
        if(p->flag1[IJp1K]<0 && p->j_dir==1)
        f[IJp1K] = 0.0;

        // b
        if(p->flag1[IJKm1]<0)
            f[IJKm1] = 0.0;

        // t
        if(p->flag1[IJKp1]<0)
            f[IJKp1] = 0.0;
    }
    else
    {
        if(p->flag1[IJKm1]<0)
            f[IJKm1] = 0.0;

        // t
        if(p->flag1[IJKp1]<0)
            f[IJKp1] = 0.0;
    
    }
    }
    p->gctime+=timer()-starttime;
}

void ghostcell::start2V(lexer *p, double *f, int gcv)
{
    //  MPI Boundary Swap
    if(do_comms)
    gcparaxV1(p, f, gcv);
    if(do_comms)
    gcparacoxV1(p, f, gcv);
    
    // 10 U
    // 11 V
    // 12 W
    // 14 ETA
    starttime=timer();
    GCBL_LOOP(2)
    {
    if(gcbl_h==1)
    {
    // s
        if(p->flag2[Im1JK]<0)
        {
        f[Im1JK] = 0.0;
        }

    // n
        if(p->flag2[Ip1JK]<0)
        {
        f[Ip1JK] = 0.0;
        }

    // e
        // iowave Riemann / Flather edge on y- (ghost cells set by iowave): fluxes from the ghost cell
        const int openm = (p->open_ym==1 && p->origin_j+j==0) ? 1 : 0;
        const int openp = (p->open_yp==1 && p->origin_j+j+1==p->gknoy-1) ? 1 : 0;
        
        if(p->flag2[IJm1K]<0 && p->j_dir==1 && openm==1)
        {
        if(gcv==11)
        f[IJm1K] = d->VH[IJm1K]*d->V[IJm1K] + 0.5*fabs(p->W22)*d->eta(i,j-1)*d->eta(i,j-1) + fabs(p->W22)*d->eta(i,j-1)*d->dfy(i,j);
        
        if(gcv==14)
        f[IJm1K] = d->VH[IJm1K];
        
        if(gcv==10)
        f[IJm1K] = d->UH[IJm1K]*d->V[IJm1K];
        
        if(gcv==12)
        f[IJm1K] = d->WH[IJm1K]*d->V[IJm1K];
        }
        
        // V
        if(p->flag2[IJm1K]<0 &&  gcv==11 && p->j_dir==1 && openm==0)
        {
        f[IJm1K] = 0.5*fabs(p->W22)*d->eta(i,j-1)*d->eta(i,j-1) + fabs(p->W22)*d->eta(i,j-1)*d->dfy(i,j);
        }

        // ETA
        if(p->flag2[IJm1K]<0 &&  gcv==14 && p->j_dir==1 && openm==0)
        {
        f[IJm1K] = 0.0;
        }

        // U,W
        if(p->flag2[IJm1K]<0 && gcv!=11 && gcv!=14 && p->j_dir==1 && openm==0)
        {
        f[IJm1K] = 0.0;
        }

    // w
        // iowave Riemann / Flather edge on y+: fluxes from the first ghost cell
        if(p->flag2[IJp1K]<0 && p->j_dir==1 && openp==1)
        {
        if(gcv==11)
        f[IJp1K] = d->VH[IJp2K]*d->V[IJp2K] + 0.5*fabs(p->W22)*d->eta(i,j+2)*d->eta(i,j+2) + fabs(p->W22)*d->eta(i,j+2)*d->dfy(i,j+1);
        
        if(gcv==14)
        f[IJp1K] = d->VH[IJp2K];
        
        if(gcv==10)
        f[IJp1K] = d->UH[IJp2K]*d->V[IJp2K];
        
        if(gcv==12)
        f[IJp1K] = d->WH[IJp2K]*d->V[IJp2K];
        }
        
        // V
        if(p->flag2[IJp1K]<0 &&  gcv==11 && p->j_dir==1 && openp==0)
        {
        f[IJp1K] = 0.5*fabs(p->W22)*d->eta(i,j+2)*d->eta(i,j+2) + fabs(p->W22)*d->eta(i,j+2)*d->dfy(i,j+1);
        }

        // ETA
        if(p->flag2[IJp1K]<0 &&  gcv==14 && p->j_dir==1 && openp==0)
        {
        f[IJp1K] = 0.0;
        }

        // U,W
        if(p->flag2[IJp1K]<0 && gcv!=11 && gcv!=14 && p->j_dir==1 && openp==0)
        {
        f[IJp1K] = 0.0;
        }

    // b
        if(p->flag2[IJKm1]<0 && p->j_dir==1)
        {
        f[IJKm1] = 0.0;
        }

    // t
        if(p->flag2[IJKp1]<0 && p->j_dir==1)
        {
        f[IJKp1] = 0.0;
        }
    }
    else
    {
        if(p->flag2[IJKm1]<0 && p->j_dir==1)
        {
        f[IJKm1] = 0.0;
        }

    // t
        if(p->flag2[IJKp1]<0 && p->j_dir==1)
        {
        f[IJKp1] = 0.0;
        }
    
    }
    }
    p->gctime+=timer()-starttime;
}

void ghostcell::start3V(lexer *p, double *f, int gcv)
{
    if(do_comms)
    gcparaxV1(p, f, gcv);
    if(do_comms)
    gcparacoxV1(p, f, gcv);

    // 10 U
    // 11 V
    // 12 W
    // 14 ETA
    starttime=timer();
    GCBL_LOOP(3)
    {
    if(gcbl_h==1)
    {
        if(p->flag3[Im1JK]<0)
        {
        f[Im1JK] = 0.0;
        }

        if(p->flag3[Ip1JK]<0)
        {
        f[Ip1JK] = 0.0;
        }

        if(p->flag3[IJm1K]<0)
        {
        f[IJm1K] = 0.0;
        }

        if(p->flag3[IJp1K]<0)
        {
        f[IJp1K] = 0.0;
        }

        if(p->flag3[IJKm1]<0)
        {
        f[IJKm1] = 0.0;
        }

        if(p->flag3[IJKp1]<0 && gcv!=10)
        {
        f[IJKp1] = 0.0;
        }

        if(p->flag3[IJKp1]<0 && gcv==10)
        {
        f[IJKp1] = 0.0;
        }
    }
    else
    {
        if(p->flag3[IJKm1]<0)
        {
        f[IJKm1] = 0.0;
        }

        if(p->flag3[IJKp1]<0 && gcv!=10)
        {
        f[IJKp1] = 0.0;
        }

        if(p->flag3[IJKp1]<0 && gcv==10)
        {
        f[IJKp1] = 0.0;
        }
    
    }
    }
    p->gctime+=timer()-starttime;
}

// bed ghost cells of the horizontal velocity (U, V, UH, VH: gcv 10, 11, 14, 15), A 518:
//  1 wall-function bed (default): mirrored symmetrically, zero normal gradient. The bed shear enters the
//    momentum equations as the wall friction of A 519, not through the ghost cells; the reconstruction
//    and the velocity gradients see smooth data at the bed
//  2 resolved no-slip bed: mirrored antisymmetrically, u = 0 on the bed face (wall-resolving grids,
//    laminar flow, wall-resolved LES)
// The ghost cells were set to 0 with A 518 2 before (the bed-face value u/2 of the cell: neither slip nor
// no-slip) and copied (not mirrored) with A 518 1. The divergence at the bed node of the pressure Poisson
// equation does not use them (nhflow_pjm::rhs: 0 below the bed, as before).
// Ghost m mirrors the cell m-1 above the bed; with fewer layers the top cell is repeated (the ghost cells
// above the top layer are not necessarily set yet in this sweep).
static inline void nhflow_bed_ghost(lexer *p, double *f, int i, int j, int k)
{
    const double sg = (p->A518==2) ? -1.0 : 1.0;
    const int above = p->knoz-1-k;   // cells above the bed cell in the column
    
    const double f0 = f[IJK];
    const double f1 = above>=1 ? f[IJKp1] : f0;
    const double f2 = above>=2 ? f[IJKp2] : f1;
    
    f[IJKm1] = sg*f0;
    if(k-2>=p->kmin) f[IJKm2] = sg*f1;
    if(k-3>=p->kmin) f[IJKm3] = sg*f2;
}

void ghostcell::start4V_par(lexer *p, double *f, int gcv)
{
    if(do_comms)
    gcparaxV(p, f, gcv);
    if(do_comms)
    gcparacoxV(p, f, gcv);
}

void ghostcell::start4V(lexer *p, double *f, int gcv)
{
    GCV_TWICE(start4V(p,f,gcv))

    if(do_comms)
    gcparaxV(p, f, gcv);
    if(do_comms)
    gcparacoxV(p, f, gcv);

    int inflow=0;
    int outflow=0;

    if(p->B98>=3 || (p->B60>=1 && p->river_xm==1))
        inflow=1;

    if(p->B99>=3)
        outflow=1;

    if(p->B60>=1 && p->river_xp==1)
        outflow=2;

    // waves on a current with relaxation wave generation (B 98 2, B 60 1): the relaxation zone
    // prescribes the velocity, the inflow ghost cells take it over (zero gradient) as without current
    if(p->B98==2 && p->B60>=1)
        inflow=0;

    // iowave Riemann / Flather edges (B 520 method 3, 4): ghost cells set by iowave
    if(p->open_xm==1)
        inflow=1;

    if(p->open_xp==1)
        outflow=1;

    starttime=timer();
    const bool xslip_s = nhflow_xwall_slip(p,1);
    const bool xslip_n = nhflow_xwall_slip(p,4);
    
    GCBL_LOOP(p->j_dir==0 ? 5 : 4)
    {
    if(gcbl_h==1)
    {
        // xxxxxxx
        // walls (IO 0: C 11 / C 14 neither inflow nor outflow) are slip walls as the y sides below: the normal
        // velocity (U, UH: gcv 10, 14) mirrored antisymmetrically, the others symmetrically. The inflow / outflow
        // ghost values (U copied or 0, V and W 0) applied there before and, with the pressure correction 0 at
        // the wall (nhflow_poisson_pcorr), damped the waves of a flume along y.
        // (not where waves along x are generated or absorbed: nhflow_xwall.h)
        const bool wall_s = p->flag4[Im1JK]<0 && p->IO[Im1JK]==0 && xslip_s;
        const bool wall_n = p->flag4[Ip1JK]<0 && p->IO[Ip1JK]==0 && xslip_n;
        
        if(wall_s)
        {
            const double sg = (gcv==10 || gcv==14) ? -1.0 : 1.0;
            GCV_WALL1(Im1JK) f[Im1JK] = sg*f[IJK];
            GCV_WALL2(Im2JK) f[Im2JK] = sg*f[Ip1JK];
            GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = sg*f[Ip2JK];
        }
        
        if(wall_n)
        {
            const double sg = (gcv==10 || gcv==14) ? -1.0 : 1.0;
            GCV_WALL1(Ip1JK) f[Ip1JK] = sg*f[IJK];
            GCV_WALL2(Ip2JK) f[Ip2JK] = sg*f[Im1JK];
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = sg*f[Im2JK];
        }
        
        // s
        if(!wall_s && p->flag4[Im1JK]<0 && (gcv==10 || gcv==14) && (inflow==0 && p->B98!=2))
        {
            GCV_WALL1(Im1JK) f[Im1JK] = 0.0;
            GCV_WALL2(Im2JK) f[Im2JK] = 0.0;
            GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = 0.0;
        }
        
        if(!wall_s && p->flag4[Im1JK]<0 && (gcv==10 || gcv==14) && (inflow==0 && p->B98==2))
        {
            GCV_WALL1(Im1JK) f[Im1JK] = f[IJK];
            GCV_WALL2(Im2JK) f[Im2JK] = f[IJK];
            GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = f[IJK];
        }

        if(!wall_s && p->flag4[Im1JK]<0 && (gcv!=10 && gcv!=14) && inflow==0)
        {
            GCV_WALL1(Im1JK) f[Im1JK] = 0.0;
            GCV_WALL2(Im2JK) f[Im2JK] = 0.0;
            GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = 0.0;
        }

        // n
        if(!wall_n && p->flag4[Ip1JK]<0 && (gcv==10 || gcv==14) && outflow==0)
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = 0.0;
            GCV_WALL2(Ip2JK) f[Ip2JK] = 0.0;
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = 0.0;
        }

        if(!wall_n && p->flag4[Ip1JK]<0 && (gcv==10 || gcv==14) && outflow==2)
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = MAX(0.0,f[IJK] - p->dt/p->DXP[IP]*p->Uo*(f[IJK]-f[Im1JK]));
            GCV_WALL2(Ip2JK) f[Ip2JK] = MAX(0.0,f[IJK]);
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = MAX(0.0,f[IJK]);
        }

        if(!wall_n && p->flag4[Ip1JK]<0 && (gcv!=10 && gcv!=14) && outflow==0)
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = 0.0;
            GCV_WALL2(Ip2JK) f[Ip2JK] = 0.0;
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = 0.0;
        }

        if(!wall_n && p->flag4[Ip1JK]<0 && (gcv!=10 && gcv!=14) && outflow==2)
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
            GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }

        // yyyyy
        // side walls are slip walls: the normal velocity (V, VH: gcv 11, 15) is mirrored
        // antisymmetrically, all other fields (U, W, UH, WH, scalars) symmetrically.
        // (Setting the tangential components to 0 acted like a no-slip wall and, through
        // the reconstruction and the HLL dissipation, damped waves in 3D.)
        if(p->flag4[IJm1K]<0 && p->j_dir==1 && (gcv==11 || gcv==15) && (p->open_ym==0 || p->origin_j+j>0))
        {
            GCV_WALL1(IJm1K) f[IJm1K] = -f[IJK];
            if(j-2>=p->jmin) GCV_WALL2(IJm2K) f[IJm2K] = -f[IJp1K];
            if(j-3>=p->jmin) GCV_WALL3(IJm2K,IJm3K) f[IJm3K] = -f[IJp2K];
        }

        if(p->flag4[IJm1K]<0 && p->j_dir==1 && (gcv!=11 && gcv!=15) && (p->open_ym==0 || p->origin_j+j>0))
        {
            GCV_WALL1(IJm1K) f[IJm1K] = f[IJK];
            if(j-2>=p->jmin) GCV_WALL2(IJm2K) f[IJm2K] = f[IJp1K];
            if(j-3>=p->jmin) GCV_WALL3(IJm2K,IJm3K) f[IJm3K] = f[IJp2K];
        }

        if(p->flag4[IJp1K]<0 && p->j_dir==1 && (gcv==11 || gcv==15) && (p->open_yp==0 || p->origin_j+j<p->gknoy-1))
        {
            GCV_WALL1(IJp1K) f[IJp1K] = -f[IJK];
            if(j+2<p->jmin+p->jmax) GCV_WALL2(IJp2K) f[IJp2K] = -f[IJm1K];
            if(j+3<p->jmin+p->jmax) GCV_WALL3(IJp2K,IJp3K) f[IJp3K] = -f[IJm2K];
        }

        if(p->flag4[IJp1K]<0 && p->j_dir==1 && (gcv!=11 && gcv!=15) && (p->open_yp==0 || p->origin_j+j<p->gknoy-1))
        {
            GCV_WALL1(IJp1K) f[IJp1K] = f[IJK];
            if(j+2<p->jmin+p->jmax) GCV_WALL2(IJp2K) f[IJp2K] = f[IJm1K];
            if(j+3<p->jmin+p->jmax) GCV_WALL3(IJp2K,IJp3K) f[IJp3K] = f[IJm2K];
        }

        // zzzzz
        if(p->flag4[IJKp1]<0 && (gcv==14))
        {
            f[IJKp1] = 0.0;
            if(k+2<p->kmin+p->kmax) f[IJKp2] = 0.0;
            if(k+3<p->kmin+p->kmax) f[IJKp3] = 0.0;
        }

        if(p->flag4[IJKp1]<0 && (gcv==10||gcv==11||gcv==14||gcv==15))
        {
            f[IJKp1] = f[IJK];
            if(k+2<p->kmin+p->kmax) f[IJKp2] = f[IJK];
            if(k+3<p->kmin+p->kmax) f[IJKp3] = f[IJK];
        }

        if(p->flag4[IJKp1]<0 && gcv==12)
        {
            f[IJKp1] = f[IJK];
            if(k+2<p->kmin+p->kmax) f[IJKp2] = f[IJK];
            if(k+3<p->kmin+p->kmax) f[IJKp3] = f[IJK];
        }

        // bed: A 518 (nhflow_bed_ghost)
        if(p->flag4[IJKm1]<0 && (gcv==10||gcv==11||gcv==14||gcv==15))
        nhflow_bed_ghost(p,f,i,j,k);
    }
    else
    {
        if(p->flag4[IJKp1]<0 && (gcv==14))
        {
            f[IJKp1] = 0.0;
            if(k+2<p->kmin+p->kmax) f[IJKp2] = 0.0;
            if(k+3<p->kmin+p->kmax) f[IJKp3] = 0.0;
        }

        if(p->flag4[IJKp1]<0 && (gcv==10||gcv==11||gcv==14||gcv==15))
        {
            f[IJKp1] = f[IJK];
            if(k+2<p->kmin+p->kmax) f[IJKp2] = f[IJK];
            if(k+3<p->kmin+p->kmax) f[IJKp3] = f[IJK];
        }

        if(p->flag4[IJKp1]<0 && gcv==12)
        {
            f[IJKp1] = f[IJK];
            if(k+2<p->kmin+p->kmax) f[IJKp2] = f[IJK];
            if(k+3<p->kmin+p->kmax) f[IJKp3] = f[IJK];
        }

        // bed: A 518 (nhflow_bed_ghost)
        if(p->flag4[IJKm1]<0 && (gcv==10||gcv==11||gcv==14||gcv==15))
        nhflow_bed_ghost(p,f,i,j,k);
    
    }
    }

    // curvilinear grid (G 50, NHFLOW): the side walls (j-faces) mirror the normal velocity of the
    // face, not V: once U (gcv 10) or UH (14) and then V (11) or VH (15) have their ghost cells, with
    // the last U (UH) of the same grid in the same time step (nhflow_curv::pair_bc)
    if(p->geo_curv==1)
    {
        const bool uh = (gcv==14 || gcv==15);
        curv_pair_state &S = curv_pairs[p];
        double *&up = uh ? S.uhp : S.up;
        int &uc = uh ? S.uhc : S.uc;
        
        if(gcv==10 || gcv==14)
        {
        up = f;
        uc = p->count;
        }
        
        if((gcv==11 || gcv==15) && up!=nullptr && uc==p->count && up!=f)
        {
        // (second update at the solids at a rank edge: U with the pairs of the first one)
        if(gcv_again && do_comms)
        start4V_par(p,up,gcv-1);
        
        nhflow_curv::pair_bc(p,up,f);
        }

        // G 52 1: the other fields symmetric at the i-walls, as at the j-walls
        if(p->G52==1 && gcv!=10 && gcv!=11 && gcv!=14 && gcv!=15)
        nhflow_curv::iwall_sym(p,f);
    }
    
    p->gctime+=timer()-starttime;
}

// The edges of the partition halos: the cells above the surface, below the bed and beyond the side walls next to the
// first halo column. start4V exchanges first and fills the surface, the bed and the walls of the own cells afterwards,
// so these cells keep an old value (with corner stencils, e.g. d/dx d/dsigma, the result depended on the number of
// ranks). They come from the neighbour, which has filled them as cells next to its own column. After start4V.
void ghostcell::start4V_edges(lexer *p, double *f)
{
    if(!do_comms)
    return;

    starttime=timer();

    // the edge cells of the column i,j,k of a list: dir 1 x-, dir 2 y-partition boundary, in the same order on both sides
    auto edges = [&](int dir, int ii, int jj, int kk, auto &&next)
    {
        const long q0 = long(ii-p->imin)*p->jmax*p->kmax + long(jj-p->jmin)*p->kmax + (kk-p->kmin);

        if(kk==0)
        next(f[q0-1]);

        if(kk==p->knoz-1)
        next(f[q0+1]);

        if(dir==1 && p->j_dir==1 && jj==0)
        next(f[q0-p->kmax]);

        if(dir==1 && p->j_dir==1 && jj==p->knoy-1)
        next(f[q0+p->kmax]);

        if(dir==2 && ii==0)
        next(f[q0-long(p->jmax)*p->kmax]);

        if(dir==2 && ii==p->knox-1)
        next(f[q0+long(p->jmax)*p->kmax]);
    };

    std::vector<double> &es = edge_send, &er = edge_recv;
    int cnt[4];
    int **const list[4] = {p->gcpara1,p->gcpara4,p->gcpara3,p->gcpara2};             // x-, x+, y-, y+
    const int num[4] = {p->gcpara1_count,p->gcpara4_count,p->gcpara3_count,p->gcpara2_count};

    es.clear();

    for(int m=0; m<4; ++m)
    {
        const size_t n0 = es.size();

        for(int q=0; q<num[m]; ++q)
        edges(m<2 ? 1 : 2, list[m][q][0], list[m][q][1], list[m][q][2], [&](double &v) { es.push_back(v); });

        cnt[m] = int(es.size()-n0);
    }

    er.resize(es.size());

    const void *sp[6];
    void *rp[6];
    int sc[6],rc[6];
    size_t n0 = 0;

    for(int m=0; m<6; ++m)
    {
        sp[m] = es.data() + n0;
        rp[m] = er.data() + n0;
        sc[m] = rc[m] = m<4 ? cnt[m] : 0;
        n0 += size_t(sc[m]);
    }

    Sendrecv(sp,sc,rp,rc,MPI_DOUBLE);

    // the same edges one column further out
    size_t nr = 0;

    for(int m=0; m<4; ++m)
    for(int q=0; q<num[m]; ++q)
    {
        const long out = m==0 ? -long(p->jmax)*p->kmax : (m==1 ? long(p->jmax)*p->kmax : (m==2 ? -long(p->kmax) : long(p->kmax)));

        edges(m<2 ? 1 : 2, list[m][q][0], list[m][q][1], list[m][q][2], [&](double &v) { *(&v + out) = er[nr]; ++nr; });
    }

    p->xtime+=timer()-starttime;
}

void ghostcell::start5V(lexer *p, double *f, int gcv)
{
    GCV_WALLSLAST(start5V(p,f,gcv))

    GCBL_LOOP(p->j_dir==0 ? 5 : 4)
    {
    if(gcbl_h==1)
    {
        if(p->flag4[Im1JK]<0)
        {
        GCV_WALL1(Im1JK) f[Im1JK] = f[IJK];
        GCV_WALL2(Im2JK) f[Im2JK] = f[IJK];
        GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = f[IJK];
        }
        
        //
        if(p->flag4[Ip1JK]<0)
        {
        GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
        GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
        GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }
        
        //
        if(p->flag4[IJm1K]<0 && p->j_dir==1)
        {
        GCV_WALL1(IJm1K) f[IJm1K] = f[IJK];
        if(j-2>=p->jmin) GCV_WALL2(IJm2K) f[IJm2K] = f[IJK];
        if(j-3>=p->jmin) GCV_WALL3(IJm2K,IJm3K) f[IJm3K] = f[IJK];
        }
        
        //
        if(p->flag4[IJp1K]<0 && p->j_dir==1)
        {
        GCV_WALL1(IJp1K) f[IJp1K] = f[IJK];
        if(j+2<p->jmin+p->jmax) GCV_WALL2(IJp2K) f[IJp2K] = f[IJK];
        if(j+3<p->jmin+p->jmax) GCV_WALL3(IJp2K,IJp3K) f[IJp3K] = f[IJK];
        }

        //
        if(p->flag4[IJKm1]<0)
        {
        f[IJKm1] = f[IJK];
        if(k-2>=p->kmin) f[IJKm2] = f[IJK];
        if(k-3>=p->kmin) f[IJKm3] = f[IJK];
        }

        //
        if(p->flag4[IJKp1]<0)
        {
        f[IJKp1] = f[IJK];
        if(k+2<p->kmin+p->kmax) f[IJKp2] = f[IJK];
        if(k+3<p->kmin+p->kmax) f[IJKp3] = f[IJK];
        }
    }
    else
    {
        if(p->flag4[IJKm1]<0)
        {
        f[IJKm1] = f[IJK];
        if(k-2>=p->kmin) f[IJKm2] = f[IJK];
        if(k-3>=p->kmin) f[IJKm3] = f[IJK];
        }

        //
        if(p->flag4[IJKp1]<0)
        {
        f[IJKp1] = f[IJK];
        if(k+2<p->kmin+p->kmax) f[IJKp2] = f[IJK];
        if(k+3<p->kmin+p->kmax) f[IJKp3] = f[IJK];
        }
    
    }
    }

    if(do_comms)
    gcparaxV(p, f, gcv);
    if(do_comms)
    gcparacoxV(p, f, gcv);
}

void ghostcell::start5Vfull(lexer *p, double *f, int gcv)
{
    if(p->j_dir==0)
    LOOP
    {
        
        f[IJm1K] = f[IJK];
        if(j-2>=p->jmin) GCV_WALL2(IJm2K) f[IJm2K] = f[IJK];
        if(j-3>=p->jmin) GCV_WALL3(IJm2K,IJm3K) f[IJm3K] = f[IJK];
        
        f[IJp1K] = f[IJK];
        if(j+2<p->jmin+p->jmax) GCV_WALL2(IJp2K) f[IJp2K] = f[IJK];
        if(j+3<p->jmin+p->jmax) GCV_WALL3(IJp2K,IJp3K) f[IJp3K] = f[IJK];
    }
        
    LOOP
    {
        if(p->flag4[Im1JK]<0)
        {
        f[Im1JK] = f[IJK];
        GCV_WALL2(Im2JK) f[Im2JK] = f[IJK];
        GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = f[IJK];
        }
        
        
        if(p->flag4[Ip1JK]<0)
        {
        f[Ip1JK] = f[IJK];
        GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
        GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }
        
        
        if(p->flag4[IJm1K]<0 && p->j_dir==1)
        {
        f[IJm1K] = f[IJK];
        if(j-2>=p->jmin) GCV_WALL2(IJm2K) f[IJm2K] = f[IJK];
        if(j-3>=p->jmin) GCV_WALL3(IJm2K,IJm3K) f[IJm3K] = f[IJK];
        }
        
        
        if(p->flag4[IJp1K]<0 && p->j_dir==1)
        {
        f[IJp1K] = f[IJK];
        if(j+2<p->jmin+p->jmax) GCV_WALL2(IJp2K) f[IJp2K] = f[IJK];
        if(j+3<p->jmin+p->jmax) GCV_WALL3(IJp2K,IJp3K) f[IJp3K] = f[IJK];
        }

        
        if(p->flag4[IJKm1]<0)
        {
        f[IJKm1] = f[IJK];
        if(k-2>=p->kmin) f[IJKm2] = f[IJK];
        if(k-3>=p->kmin) f[IJKm3] = f[IJK];
        }

        
        if(p->flag4[IJKp1]<0)
        {
        f[IJKp1] = f[IJK];
        if(k+2<p->kmin+p->kmax) f[IJKp2] = f[IJK];
        if(k+3<p->kmin+p->kmax) f[IJKp3] = f[IJK];
        }
    }

    if(do_comms)
    gcparaxV(p, f, gcv);
}

// x- inflow ghost cells of k, eps/omega and nu_t keep their values only where nhflow_rans_io::inflow writes the
// equilibrium profile (RANS with a discharge inflow, B 60 >= 1, IO 1); all other inflows (LES, wave generation
// B 98 >= 3) get zero gradient (the ghosts were never written and stayed 0)
static inline bool nhflow_turb_profile_ghost(lexer *p, int ijk)
{
    return p->B60>=1 && (p->A560==1 || p->A560==21 || p->A560==2 || p->A560==22) && p->IO[ijk]==1;
}

void ghostcell::start20V(lexer *p, double *f, int gcv) //KIN
{
    GCV_TWICE(start20V(p,f,gcv))

    if(do_comms)
    gcparaxV(p, f, gcv);
    if(do_comms)
    gcparacoxV(p, f, gcv);

    int inflow=0;
    int outflow=0;

    if(p->B98>=3 || (p->B60>=1 && p->river_xm==1))
    inflow=1;

    if(p->B99>=3)
    outflow=1;

    if(p->B60>=1 && p->river_xp==1)
    outflow=2;

    starttime=timer();
    LOOP
    if(p->DF[IJK]>0)
    {

        // xxxxxxx
        // s
        if((p->flag4[Im1JK]<0 && (inflow==0 || !nhflow_turb_profile_ghost(p,Im1JK))) || (p->DF[Im1JK]<0))
        {
            if(p->B11==1)
            {
                GCV_WALL1(Im1JK) f[Im1JK] = f[IJK];
                GCV_WALL2(Im2JK) f[Im2JK] = f[IJK];
                GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = f[IJK];
            }
            else if(p->B11==0)
            {
                GCV_WALL1(Im1JK) f[Im1JK] = 0.0;
                GCV_WALL2(Im2JK) f[Im2JK] = 0.0;
                GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = 0.0;
            }
        }

        // n
        if((p->flag4[Ip1JK]<0 && outflow==0) || (p->DF[Ip1JK]<0))
        {
            if(p->B11==1)
            {
                GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
                GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
                GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
            }
            else if(p->B11==0)
            {
                GCV_WALL1(Ip1JK) f[Ip1JK] = 0.0;
                GCV_WALL2(Ip2JK) f[Ip2JK] = 0.0;
                GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = 0.0;
            }
        }

        // outflow 1 (active wave absorption, B 99 >= 3): zero gradient as the eddy viscosity (start24V); the ghost
        // cells were never written and stayed 0
        if(p->flag4[Ip1JK]<0 && outflow>=1)
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
            GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }

        // yyyyy
        if((p->flag4[IJm1K]<0  || (p->DF[IJm1K]<0)) && p->j_dir==1)
        {
            if(p->B11==1)
            {
                GCV_WALL1(IJm1K) f[IJm1K] = f[IJK];
                if(j-2>=p->jmin) GCV_WALL2(IJm2K) f[IJm2K] = f[IJK];
                if(j-3>=p->jmin) GCV_WALL3(IJm2K,IJm3K) f[IJm3K] = f[IJK];
            }
            else if(p->B11==0)
            {
                GCV_WALL1(IJm1K) f[IJm1K] = 0.0;
                if(j-2>=p->jmin) GCV_WALL2(IJm2K) f[IJm2K] = 0.0;
                if(j-3>=p->jmin) GCV_WALL3(IJm2K,IJm3K) f[IJm3K] = 0.0;
            }
        }

        if((p->flag4[IJp1K]<0  || (p->DF[IJp1K]<0)) && p->j_dir==1)
        {
            if(p->B11==1)
            {
                GCV_WALL1(IJp1K) f[IJp1K] = f[IJK];
                if(j+2<p->jmin+p->jmax) GCV_WALL2(IJp2K) f[IJp2K] = f[IJK];
                if(j+3<p->jmin+p->jmax) GCV_WALL3(IJp2K,IJp3K) f[IJp3K] = f[IJK];
            }
            else if(p->B11==0)
            {
                GCV_WALL1(IJp1K) f[IJp1K] = 0.0;
                if(j+2<p->jmin+p->jmax) GCV_WALL2(IJp2K) f[IJp2K] = 0.0;
                if(j+3<p->jmin+p->jmax) GCV_WALL3(IJp2K,IJp3K) f[IJp3K] = 0.0;
            }
        }

        // zzzzz
        if(p->flag4[IJKp1]<0  || (p->DF[IJKp1]<0) || k==p->knoz-1)
        {

                f[IJKp1] = f[IJK];
                if(k+2<p->kmin+p->kmax) f[IJKp2] = f[IJK];
                if(k+3<p->kmin+p->kmax) f[IJKp3] = f[IJK];
        }

        // bed
        if(p->flag4[IJKm1]<0  || (p->DF[IJKm1]<0 && p->B11==1)   || (k==0 && p->B11==1))
        {
            if(p->B11==1)
            {
                f[IJKm1] = f[IJK];
                if(k-2>=p->kmin) f[IJKm2] = f[IJK];
                if(k-3>=p->kmin) f[IJKm3] = f[IJK];
            }
            else if(p->B11==0)
            {
                f[IJKm1] = 0.0;
                if(k-2>=p->kmin) f[IJKm2] = 0.0;
                if(k-3>=p->kmin) f[IJKm3] = 0.0;
            }
        }
    }

    if(do_comms)
    gcparacoxV(p, f, gcv);

    p->gctime+=timer()-starttime;
}

void ghostcell::start24V(lexer *p, double *f, int gcv) //EDDYV
{
    GCV_TWICE(start24V(p,f,gcv))

    if(do_comms)
    gcparaxV(p, f, gcv);
    if(do_comms)
    gcparacoxV(p, f, gcv);

    int inflow=0;
    int outflow=0;

    if(p->B98>=3 || (p->B60>=1 && p->river_xm==1))
        inflow=1;

    if(p->B99>=3)
        outflow=1;

    if(p->B60>=1 && p->river_xp==1)
        outflow=2;

    starttime=timer();
    LOOP
    if(p->DF[IJK]>0)
    {
        // xxxxxxx
        // s
        if(p->flag4[Im1JK]<0 && (inflow==0 || !nhflow_turb_profile_ghost(p,Im1JK)))
        {
            GCV_WALL1(Im1JK) f[Im1JK] = f[IJK];
            GCV_WALL2(Im2JK) f[Im2JK] = f[IJK];
            GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = f[IJK];
        }

        // n
        if(p->flag4[Ip1JK]<0 && outflow==0)
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
            GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }

        if(p->flag4[Ip1JK]<0 && outflow==1)
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
            GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }

        if(p->flag4[Ip1JK]<0 && outflow==2)
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
            GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }

        // yyyyy
        if(p->flag4[IJm1K]<0 && p->j_dir==1)
        {
            GCV_WALL1(IJm1K) f[IJm1K] = f[IJK];
            if(j-2>=p->jmin) GCV_WALL2(IJm2K) f[IJm2K] = f[IJK];
            if(j-3>=p->jmin) GCV_WALL3(IJm2K,IJm3K) f[IJm3K] = f[IJK];
        }

        if(p->flag4[IJp1K]<0 && p->j_dir==1)
        {
            GCV_WALL1(IJp1K) f[IJp1K] = f[IJK];
            if(j+2<p->jmin+p->jmax) GCV_WALL2(IJp2K) f[IJp2K] = f[IJK];
            if(j+3<p->jmin+p->jmax) GCV_WALL3(IJp2K,IJp3K) f[IJp3K] = f[IJK];
        }

        // zzzzz
        if(p->flag4[IJKp1]<0 || k==p->knoz-1)
        {
            f[IJKp1] = f[IJK];
            if(k+2<p->kmin+p->kmax) f[IJKp2] = f[IJK];
            if(k+3<p->kmin+p->kmax) f[IJKp3] = f[IJK];
        }

        // bed
        if(p->flag4[IJKm1]<0)
        {
            f[IJKm1] = f[IJK];
            if(k-2>=p->kmin) f[IJKm2] = f[IJK];
            if(k-3>=p->kmin) f[IJKm3] = f[IJK];
        }
    }

    if(do_comms)
    gcparacoxV(p, f, gcv);

    p->gctime+=timer()-starttime;
}

void ghostcell::start30V(lexer *p, double *f, int gcv) // EPS
{
    GCV_TWICE(start30V(p,f,gcv))

    if(do_comms)
    gcparaxV(p, f, gcv);
    if(do_comms)
    gcparacoxV(p, f, gcv);

    int inflow=0;
    int outflow=0;

    if(p->B98>=3 || (p->B60>=1 && p->river_xm==1))
        inflow=1;

    if(p->B99>=3)
        outflow=1;

    if(p->B60>=1 && p->river_xp==1)
        outflow=2;

    starttime=timer();
    LOOP
    if(p->DF[IJK]>0)
    {
        // xxxxxxx
        // s
        if((p->flag4[Im1JK]<0 && (inflow==0 || !nhflow_turb_profile_ghost(p,Im1JK))) || (p->DF[Im1JK]<0))
        {
            GCV_WALL1(Im1JK) f[Im1JK] = f[IJK];
            GCV_WALL2(Im2JK) f[Im2JK] = f[IJK];
            GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = f[IJK];
        }

        // n
        if((p->flag4[Ip1JK]<0 && outflow==0) || (p->DF[Ip1JK]<0))
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
            GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }

        // outflow 1 (active wave absorption, B 99 >= 3): zero gradient as the eddy viscosity (start24V); the ghost
        // cells were never written and stayed 0
        if(p->flag4[Ip1JK]<0 && outflow>=1)
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
            GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }

        // yyyyy
        if((p->flag4[IJm1K]<0  || (p->DF[IJm1K]<0)) && p->j_dir==1)
        {
            GCV_WALL1(IJm1K) f[IJm1K] = f[IJK];
            if(j-2>=p->jmin) GCV_WALL2(IJm2K) f[IJm2K] = f[IJK];
            if(j-3>=p->jmin) GCV_WALL3(IJm2K,IJm3K) f[IJm3K] = f[IJK];
        }

        if((p->flag4[IJp1K]<0  || (p->DF[IJp1K]<0)) && p->j_dir==1)
        {
            GCV_WALL1(IJp1K) f[IJp1K] = f[IJK];
            if(j+2<p->jmin+p->jmax) GCV_WALL2(IJp2K) f[IJp2K] = f[IJK];
            if(j+3<p->jmin+p->jmax) GCV_WALL3(IJp2K,IJp3K) f[IJp3K] = f[IJK];
        }

        // zzzzz
        if(p->flag4[IJKp1]<0  || (p->DF[IJKp1]<0) || k==p->knoz-1)
        {
            f[IJKp1] = f[IJK];
            if(k+2<p->kmin+p->kmax) f[IJKp2] = f[IJK];
            if(k+3<p->kmin+p->kmax) f[IJKp3] = f[IJK];
        }

        // bed
        if(p->flag4[IJKm1]<0  || (p->DF[IJKm1]<0) || k==0)
        {
            f[IJKm1] = f[IJK];
            if(k-2>=p->kmin) f[IJKm2] = f[IJK];
            if(k-3>=p->kmin) f[IJKm3] = f[IJK];
        }
    }

    if(do_comms)
    gcparacoxV(p, f, gcv);
}

void ghostcell::start49V(lexer *p, double *f, int gcv)
{
    GCV_WALLSLAST(start49V(p,f,gcv))

    LOOP
    {

        if(p->flag4[Im1JK]<0)
            GCV_WALL1(Im1JK) f[Im1JK] = f[IJK] - p->Ui*p->DXP[IM1];   // dpsi/dx = Ui at the inflow, same sign as the Laplace rhs in nhflow_potential_f

        if(p->flag4[Ip1JK]<0)
            GCV_WALL1(Ip1JK) f[Ip1JK] = p->Uo*p->DXP[IP] + f[IJK];

        if(p->flag4[IJm1K]<0)
            GCV_WALL1(IJm1K) f[IJm1K] = f[IJK];

        if(p->flag4[IJp1K]<0)
            GCV_WALL1(IJp1K) f[IJp1K] = f[IJK];

        if(p->flag4[IJKm1]<0)
            f[IJKm1] = f[IJK];

        if(p->flag4[IJKp1]<0)
            f[IJKp1] = f[IJK];
    }

    if(do_comms)
    gcparaxV(p, f, gcv);
    if(do_comms)
    gcparacoxV(p, f, gcv);
}

void ghostcell::start60V(lexer *p, double *f, int gcv) // EPS
{
    GCV_TWICE(start60V(p,f,gcv))

    if(do_comms)
    gcparaxV(p, f, gcv);
    if(do_comms)
    gcparacoxV(p, f, gcv);

    int inflow=0;
    int outflow=0;

    if(p->B98>=3 || (p->B60>=1 && p->river_xm==1))
        inflow=1;

    if(p->B99>=3)
        outflow=1;

    if(p->B60>=1 && p->river_xp==1)
        outflow=2;

    starttime=timer();
    LOOP
    if(p->DF[IJK]>0)
    {
        // xxxxxxx
        // s
        if((p->flag4[Im1JK]<0 && inflow==0) || (p->DF[Im1JK]<0))
        {
            GCV_WALL1(Im1JK) f[Im1JK] = f[IJK];
            GCV_WALL2(Im2JK) f[Im2JK] = f[IJK];
            GCV_WALL3(Im2JK,Im3JK) f[Im3JK] = f[IJK];
        }

        // n
        if((p->flag4[Ip1JK]<0 && outflow==0) || (p->DF[Ip1JK]<0))
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
            GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }

        if(p->flag4[Ip1JK]<0 && outflow==2)
        {
            GCV_WALL1(Ip1JK) f[Ip1JK] = f[IJK];
            GCV_WALL2(Ip2JK) f[Ip2JK] = f[IJK];
            GCV_WALL3(Ip2JK,Ip3JK) f[Ip3JK] = f[IJK];
        }

        // yyyyy
        if((p->flag4[IJm1K]<0  || (p->DF[IJm1K]<0)) && p->j_dir==1)
        {
            GCV_WALL1(IJm1K) f[IJm1K] = f[IJK];
            if(j-2>=p->jmin) GCV_WALL2(IJm2K) f[IJm2K] = f[IJK];
            if(j-3>=p->jmin) GCV_WALL3(IJm2K,IJm3K) f[IJm3K] = f[IJK];
        }

        if((p->flag4[IJp1K]<0  || (p->DF[IJp1K]<0)) && p->j_dir==1)
        {
            GCV_WALL1(IJp1K) f[IJp1K] = f[IJK];
            if(j+2<p->jmin+p->jmax) GCV_WALL2(IJp2K) f[IJp2K] = f[IJK];
            if(j+3<p->jmin+p->jmax) GCV_WALL3(IJp2K,IJp3K) f[IJp3K] = f[IJK];
        }

        // zzzzz
        if(p->flag4[IJKp1]<0  || p->DF[IJKp1]<0 || k==p->knoz-1)
        {
            f[IJKp1] = 0.0;
            if(k+2<p->kmin+p->kmax) f[IJKp2] = 0.0;
            if(k+3<p->kmin+p->kmax) f[IJKp3] = 0.0;
        }

        // bed
        if(p->flag4[IJKm1]<0  || p->DF[IJKm1]<0 || k==0)
        {
            f[IJKm1] = f[IJK];
            if(k-2>=p->kmin) f[IJKm2] = f[IJK];
            if(k-3>=p->kmin) f[IJKm3] = f[IJK];
        }
    }

    if(do_comms)
    gcparacoxV(p, f, gcv);
}

void ghostcell::startintV(lexer *p, int *f, int gcv)
{
    LOOP
    {
        if(p->flag4[Im1JK]<0)
        f[Im1JK] = f[IJK];

        if(p->flag4[Ip1JK]<0)
        f[Ip1JK] = f[IJK];

        if(p->flag4[IJm1K]<0)
        f[IJm1K] = f[IJK];

        if(p->flag4[IJp1K]<0)
        f[IJp1K] = f[IJK];

        if(p->flag4[IJKm1]<0)
        f[IJKm1] = f[IJK];

        if(p->flag4[IJKp1]<0)
        f[IJKp1] = f[IJK];
    }

    if(do_comms)
    gcparaxintV(p, f, gcv);
}

void ghostcell::startintVF(lexer *p, int *f, int gcv)
{
    FLOOP
    {
        if(p->flag7[FIm1JK]<0)
        f[FIm1JK] = f[FIJK];

        if(p->flag7[FIp1JK]<0)
        f[FIp1JK] = f[FIJK];

        if(p->flag7[FIJm1K]<0)
        f[FIJm1K] = f[FIJK];

        if(p->flag7[FIJp1K]<0)
        f[FIJp1K] = f[FIJK];

        if(p->flag7[FIJKm1]<0)
        f[FIJKm1] = f[FIJK];

        if(p->flag7[FIJKp1]<0)
        f[FIJKp1] = f[FIJK];
    }
    
    
    if(do_comms)
    {
        gcparax7int(p,f,7);
        
    }
}

void ghostcell::start7V(lexer *p, double *f, sliceint &bc, int gcv)
{
    if(do_comms)
    {
        gcparax7(p,f,7);
        gcparax7co(p,f,7);
    }

    
    if(gcv==250)
    fivec(p,f,bc);
        
    else if(gcv==150)
    fivec2D(p,f,bc);
        
    else if(gcv==210)
    fivec_vel(p,f,bc);
        
    else if(gcv==110)
    fivec2D_vel(p,f,bc);
    
}

void ghostcell::start7P(lexer *p, double *f, int gcv)
{
    GCV_WALLSLAST(start7P(p,f,gcv))

    GCBL_LOOP(7)
    {
    if(gcbl_h==1)
    {
        if(p->flag7[FIm1JK]<0)
        GCV_WALL7(FIm1JK) f[FIm1JK] = f[FIJK];

        if(p->flag7[FIp1JK]<0)
        GCV_WALL7(FIp1JK) f[FIp1JK] = f[FIJK];

        if(p->flag7[FIJm1K]<0)
        GCV_WALL7(FIJm1K) f[FIJm1K] = f[FIJK];

        if(p->flag7[FIJp1K]<0)
        GCV_WALL7(FIJp1K) f[FIJp1K] = f[FIJK];

        if(p->flag7[FIJKm1]<0)
        f[FIJKm1] = f[FIJK];

        if(p->flag7[FIJKp1]<0)
        f[FIJKp1] = 0.0;
    }
    else
    {
        if(p->flag7[FIJKm1]<0)
        f[FIJKm1] = f[FIJK];

        if(p->flag7[FIJKp1]<0)
        f[FIJKp1] = 0.0;
    
    }
    }

    if(do_comms)
    {
        gcparax7(p,f,7);
        gcparax7co(p,f,7);
    }
}

void ghostcell::start7S(lexer *p, double *f, int gcv)
{
    GCV_WALLSLAST(start7S(p,f,gcv))

    // the copies to the flagged neighbours of every cell, in the order of the former sweep (x, y, bed, surface
    // side), from the pair list of the step (gcbl type 6): no flag tests and no list of cells per call
    {
    const std::vector<int> &P = gcbl_get(p,6,i,j,k);
    const int *q = P.data();
    const size_t n = P.size();

        for(size_t m=0; m<n; m+=2)
        f[q[m]] = f[q[m+1]];
    }

    if(do_comms)
    {
        gcparax7(p,f,7);
        gcparax7co(p,f,7);
    }
}
