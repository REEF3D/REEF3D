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


#ifndef NHFLOW_THINBODY_H_
#define NHFLOW_THINBODY_H_

#include"nhflow_convection.h"
#include"increment.h"
#include"slice4.h"
#include"lexer.h"
#include<functional>

class lexer;
class fdm_nhf;
class ghostcell;
class slice;

using namespace std;

// Sharp thin bodies in NHFLOW: a service for bodies thinner than a cell (membranes X 330 'mobility sharp'; plates,
// porous sheets later). The body is not smeared over a layer of cells: only the links between two neighbouring cell
// centres (vertically: two nodes) that lie on opposite sides of the body are blocked, the cells on either side are
// ordinary fluid cells. The clients (coral_membrane) mark in every stage
//   sideC       the side of the cell centres near the body (+1 / -1, 0 farther than one link length),
//   bx, by, bz  the blocked links: x-link (i,j,k)-(i+1,j,k), y-link (i,j,k)-(i,j+1,k), vertical link node k - node k+1
//               (through cell k, the "cut cell"); ux, uy, uz the wall velocity component along the link,
// together with the link mobilities d->MBX, MBY, MBZ of the projection (nhflow_membrane_beta.h). The service acts on
// NHFLOW through three hooks, without changes to the sigma grid:
//
// 1. Fluxes (flux_hook, the flux hook of the convection scheme, called before the divergence)
//    blocked faces    wall flux, separately for the two sides: hydrostatic flux g(eta^2/2 + eta h) of each side with
//                     its own head, advective flux with the wall velocity; continuity flux D u_wall (the face holds
//                     the left flux, the right cell gets the difference in its right-hand side)
//    near the body    the reconstruction (WENO5 by default; eta per column) would reach across the body. Faces within
//                     two cells of a column with a blocked link get a local flux: states from the cells on their own
//                     side (van Leer, slope 0 at a blocked link), central hydrostatic flux of the cell heads, HLL
//                     dissipation with the gravity wave speed for the continuity and the normal momentum, with the
//                     flow speed for the tangential momentum (as HLLC)
//    vertical faces   no momentum flux through a vertical face between cell centres on opposite sides; within two
//                     faces of it first-order upwind
//    below floors     closed bags: a column has one free surface (inside the bag), the water below the floor is
//                     outside water. Cells with an odd number of blocked vertical faces above them ("lower cells")
//                     belong to the other region than the column's free surface (top_region: inside or outside, from
//                     the side of the top cell, flooded across open links of the top layer) and use the hydrostatic
//                     head eta_L of that region: below a bag floor the outer level carried across the footprint
//                     (harmonic extension, Dirichlet eta at the outside columns), below a wall that leans outwards or
//                     a dent of a flexible membrane the inner level carried into those columns. Faces next to lower
//                     cells: local flux with eta_L and flow-speed dissipation (no free surface below a floor),
//                     continuity the Rhie-Chow flux of the projection plus the rigid-lid correction (lid_correction:
//                     gradient of a lid potential, conjugate gradients, so that the net inflow of the lower cells of a
//                     column is the floor velocity times the column area: zero for a fixed floor, the swept volume of a
//                     moving one; the free surface of the column only sees the fluxes of its own region)
//    The non-hydrostatic pressure P then carries only the dynamic part; the static jump rho g (eta_L - eta) across
//    the floor is carried by the body.
// 2. Projection (projection_rhs in nhflow_pjm::rhs, nhflow_membrane_row, nhflow_membrane_gradx/grady): the face
//    velocity of a blocked link in the divergence is the wall velocity, not the average of the two cell velocities;
//    with the (near) zero link mobility the projected face flux through the body is the wall flux. Next to a floor
//    the vertical control volume of a pressure node spans two cell layers: the half face of a layer whose cells both
//    lie on the other side of the body than the node is closed (divergence and matrix), a horizontal node link
//    between nodes on opposite sides gets the blocked mobility, and the cell pressure of the velocity correction is
//    the node on the cell's own side (pcell). Without this the flow below the bag drives the water inside it.
//    Cells that crossed the body with the moving sigma grid get the velocity of their new side (side_change).
//    A node control volume without any open link (enclosed by the body) has its divergence scaled with its largest
//    link mobility, so that the near singular row gives no pressure spike.
// 3. Cut cells (cut_forcing, before the projection): the vertical velocity of a cell with a blocked vertical node link
//    is the wall velocity (its W is the link velocity of the vertical Poisson control volumes). Pockets of the staircase
//    (cells with three or more blocked faces, e.g. below the rim of a cone floor) move with the body: in such a
//    corner cell the collocated pressure correction acts through one or two faces only and the cell velocity can grow
//    unchecked. In a cell next to a blocked face the velocity component normal to the face is limited to the range
//    between the wall velocity and the velocity beyond the open opposite face (monotone): the correction reaches it
//    only through the open face, a mode flowing into the body would not be controlled.
//    Walls of fabric (linear, coral_thin_wall): only the component along the normal of the body, linear between the wall
//    and the next cell, no pockets (wall_cells); its momentum is a pressure on the wall (link_impulse). The bounds on the
//    components normal to the faces hold here too, their force is on the links (link_push).
//
// Diffusion and turbulence: the implicit diffusion steps (momentum, k, epsilon/omega) get zero gradient across the
// blocked faces (matrix_walls), the faces at the body are walls with a wall function for the turbulence model and,
// with a turbulence model, wall friction in the momentum equations (nhflow_wall.h, nhflow_bcmom; ks = B57).
//
// Moving bodies (rigid or flexible membranes): the clients give the normal part of the body velocity as wall velocity
// (the swept volume of the staircase faces adds up to the volume swept by the surface; a tangential motion of the
// fabric moves no water) and keep the sides of cells and nodes that sit on the body (hysteresis), see coral_membrane_link.
//
// Loads: total pressure jump across a blocked link (hydrostatic with eta / eta_L, plus P) times the face area
// (link_force). Shear on the body and the momentum of the cut-cell forcing are not included (walls of fabric:
// link_impulse, link_push).
// Not covered: VRANS porosity at blocked faces, the incremental pressure scheme A 520 2.
//
// Parallel: all classifications are made per column (sigma columns are not split between subdomains) and exchanged
// with the ghost cells, the node sides as well (node links across the border); the lid potential is solved with
// conjugate gradients over all subdomains.

class nhflow_thinbody : public nhflow_flux_hook, public increment
{
public:
    nhflow_thinbody(lexer*, fdm_nhf*, ghostcell*);
    virtual ~nhflow_thinbody();
    
    // clients, every stage: begin() before marking, finish() after
    void begin(lexer*);
    void finish(lexer*, fdm_nhf*, ghostcell*);
    
    // new wall velocities ux, uy, uz on the same blocked links (iterated coupling within a stage)
    void refresh(lexer*, ghostcell*);
    
    double *sideC;              // side of the cell centre, written by the clients
    const double *solidC = nullptr; // cut faces (X 15 10, nhflow_hullbody): 1 for a cell with no open face (no water, it
                                // moves with the body)
    double *sideN;              // side of the nodes (FIJK), written by the clients
    double *bx,*by,*bz;         // 1: blocked link
    double *ux,*uy,*uz;         // wall velocity along the blocked link
    
    // 1. fluxes
    void flux_hook(lexer*, fdm_nhf*, int, int, double*, double*) override;
    
    // 2. projection right-hand side (nhflow_pjm::rhs)
    void projection_rhs(lexer*, fdm_nhf*, double*, double*, double*, double);
    
    // 3. cut cells
    void cut_forcing(lexer*, fdm_nhf*, double*, double*, double*, slice&);
    
    // cells that changed side since the last stage (the sigma grid moves with the free surface, a cell centre next
    // to a floor can cross it): velocity of the neighbours on the new side, so that no momentum is carried through
    void side_change(lexer*, fdm_nhf*, double*, double*, double*, slice&);
    
    // walls for diffusion and turbulence (nhflow_wall.h): faces of cell (i,j,k) at the body, 0 x-, 1 x+, 2 y-,
    // 3 y+, 4 below, 5 above (blocked links; vertically the faces between cell centres on opposite sides)
    void wall_faces(lexer*, int, int, int, int*) const;
    
    // zero gradient across the blocked faces in d->M / d->rhsvec of an implicit step of F (momentum diffusion,
    // k, epsilon/omega): no diffusive or eddy-viscous exchange through the body
    void matrix_walls(lexer*, fdm_nhf*, const double*);
    
    // pressure of a cell for the horizontal velocity correction: the mean of its two nodes, next to a floor only the
    // node on the cell's own side (a cut layer would otherwise mix the pressure of both sides of the body)
    inline double pcell(lexer *p, const double *P, int ii, int jj, int kk) const
    {
        const int q = (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin;
        const int f = (ii-p->imin)*p->jmax*p->kmaxF + (jj-p->jmin)*p->kmaxF + kk-p->kmin;
        return pw[q]*P[f] + (1.0-pw[q])*P[f+1];
    }
    
    // nodes (i,j,k) and its +x / +y neighbour on opposite sides of the body (horizontal node link of the Poisson
    // equation crossing it)
    inline bool node_cut_x(lexer *p, int ii, int jj, int kk) const
    {
        const int f = (ii-p->imin)*p->jmax*p->kmaxF + (jj-p->jmin)*p->kmaxF + kk-p->kmin;
        return sideN[f]*sideN[f+p->jmax*p->kmaxF]<0.0;
    }
    
    inline bool node_cut_y(lexer *p, int ii, int jj, int kk) const
    {
        const int f = (ii-p->imin)*p->jmax*p->kmaxF + (jj-p->jmin)*p->kmaxF + kk-p->kmin;
        return sideN[f]*sideN[f+p->kmaxF]<0.0;
    }
    
    // node control volumes straddling a floor: the half face of layer l of the node row belongs to the other side when
    // both cells of that layer lie on the other side of the body than the node (side sN)
    inline double nside(lexer *p, int ii, int jj, int kk) const
    {
        return sideN[(ii-p->imin)*p->jmax*p->kmaxF + (jj-p->jmin)*p->kmaxF + kk-p->kmin];
    }
    
    inline bool other_side(int qa, int qb, double sN) const
    {
        return sN!=0.0 && sideC[qa]*sN<0.0 && sideC[qb]*sN<0.0;
    }
    
    // ---- cut faces (X 15 10, nhflow_hullbody): instead of blocked links, every face near the body has an open fraction
    // (aperture) from the level set, so that the wall moves continuously through the grid as the body or the sigma grid
    // moves (no jump when a cell centre or a node crosses the surface). Set by the client every stage before
    // finish_cut(): axl/axh the lower / upper half of the x face (i+1/2) of layer k (node k to the cell centre, cell
    // centre to node k+1), ayl/ayh the same for the y face (j+1/2), azc the horizontal face through the cell centre
    // (the vertical link of the projection), azn the horizontal face at node k (the bottom of cell k); ux, uy, uz the
    // body velocity at those faces (the wall part of a face moves with the body); solidC the cells with no open face;
    // atop the open fraction of the free surface of each column.
    //   fluxes      face flux = a F(fluid) + (1-a) F(wall): the wall part as the blocked faces (pressure of each side,
    //               advection with the wall velocity), the continuity flux a F + (1-a) D u_wall
    //   projection  link mobility = aperture (at least the closed-link mobility), the face velocity of the divergence
    //               a u + (1-a) u_wall; node links: the aperture of the node control volume face (the halves of the two
    //               layers); the cell pressure the nodes weighted with the water of the two cell halves; after the
    //               solve the nodes without water take the pressure of their neighbours (extend_pressure)
    //   cells       a cell is no water once all its faces are closed: then it moves with the body (it has no open face
    //               left, so the switch carries no flux); the apertures next to a cell with little water close with
    //               it (nhflow_hullbody), so that this holds as the water of a cell vanishes; the momentum of a cell
    //               is that of its water (ikap)
    //   head        the free surface of the column where its top is open, the outer level eta_L where the body
    //               covers it, weighted with the open fraction of the top (head())
    bool cutmode = false;
    // Fluxes at the open faces next to the wall (flux_hook) with slopes that use the wall velocity, and slopes of the level: for
    // fabric. Without them the water in a closed cage sloshed with 2.5 - 4 % of the critical damping. Not for hulls
    // (nhflow_hullbody): in a fast current with a breaking bow wave their loads became noisier
    bool slopes = true;
    // cut_forcing for walls of fabric (coral_thin_wall): the velocity of the cells at a wall, normal to it, linear between the
    // wall and the next cell (wall_cells). The client sets the normals of the blocked links, along its own orientation, times
    // their shares g in the area of the wall: gn[0..2], gn[3] = g of the x links, gn[4..7] of the y links
    bool linear = false;
    double *gn[8] = {nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr};
    void enable_linear(lexer*);
    double *axl=nullptr,*axh=nullptr,*ayl=nullptr,*ayh=nullptr,*azc=nullptr,*azn=nullptr;
    void enable_cut(lexer*);
    // after the pressure solve: the nodes with (almost) no water get the pressure of their neighbours with water
    // (rows with closed links only are near singular, the solver leaves them at any level)
    void extend_pressure(lexer*, fdm_nhf*, ghostcell*, double*);
    double *wnode = nullptr, *ptmp = nullptr;
    void finish_cut(lexer*, fdm_nhf*, ghostcell*);
    
    // the momentum of a cut cell is that of its water: 1/max(kap, kap_min) of the cells (1 for full and solid cells,
    // set by the client with the water fractions). It scales the explicit right-hand side of the momentum (scale_rhs,
    // nhflow_momentum_RK2/RK3) and the velocity correction of the projection (nhflow_pjm::ucorr, vcorr, wcorr), and the
    // link mobilities of the Poisson matrix with it (nhflow_membrane_row), so that the projection stays consistent
    double *ikap = nullptr;
    double atop_(int ii, int jj) const { return const_cast<slice4&>(atop)(ii,jj); }
    inline double ik(int q) const { return ikap!=nullptr ? ikap[q] : 1.0; }
    void scale_rhs(lexer*, double*);
    
    // the inverse water fraction of the x / y face of the control volume of node k (cells i and i+1 / j and j+1 of the
    // layers k-1 and k, weighted like anode_x)
    inline double ik_x(lexer *p, int ii, int jj, int kk) const
    {
        if(ikap==nullptr)
        return 1.0;
        
        const int q = cidx(p,ii,jj,kk), qx = cidx(p,ii+1,jj,kk);
        
        if(kk<=0)
        return 0.5*(ikap[q]+ikap[qx]);
        
        if(kk>=p->knoz)
        return 0.5*(ikap[q-1]+ikap[qx-1]);
        
        const double d0 = p->DZN[kk-1+marge], d1 = p->DZN[kk+marge];
        return (d0*0.5*(ikap[q-1]+ikap[qx-1]) + d1*0.5*(ikap[q]+ikap[qx]))/(d0+d1);
    }
    
    inline double ik_y(lexer *p, int ii, int jj, int kk) const
    {
        if(ikap==nullptr)
        return 1.0;
        
        const int q = cidx(p,ii,jj,kk), qy = cidx(p,ii,jj+1,kk);
        
        if(kk<=0)
        return 0.5*(ikap[q]+ikap[qy]);
        
        if(kk>=p->knoz)
        return 0.5*(ikap[q-1]+ikap[qy-1]);
        
        const double d0 = p->DZN[kk-1+marge], d1 = p->DZN[kk+marge];
        return (d0*0.5*(ikap[q-1]+ikap[qy-1]) + d1*0.5*(ikap[q]+ikap[qy]))/(d0+d1);
    }
    
    inline int cidx(lexer *p, int ii, int jj, int kk) const
    {
        return (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin;
    }
    
    // aperture of the x face (i+1/2) of the control volume of node k (upper half of layer k-1, lower half of layer k)
    inline double anode_x(lexer *p, int ii, int jj, int kk) const
    {
        const int q = cidx(p,ii,jj,kk);
        
        if(kk<=0)
        return axl[q];
        
        if(kk>=p->knoz)
        return axh[q-1];
        
        const double d0 = p->DZN[kk-1+marge], d1 = p->DZN[kk+marge];
        return (d0*axh[q-1] + d1*axl[q])/(d0+d1);
    }
    
    inline double anode_y(lexer *p, int ii, int jj, int kk) const
    {
        const int q = cidx(p,ii,jj,kk);
        
        if(kk<=0)
        return ayl[q];
        
        if(kk>=p->knoz)
        return ayh[q-1];
        
        const double d0 = p->DZN[kk-1+marge], d1 = p->DZN[kk+marge];
        return (d0*ayh[q-1] + d1*ayl[q])/(d0+d1);
    }
    
    // loads: force on the body [N] of the blocked link dir (0 x, 1 y, 2 vertical) of cell (i,j,k), in +dir
    double link_force(lexer*, fdm_nhf*, int, int, int, int);
    // the same as the partner of the wall velocity in the power of the discrete projection (iterated coupling of flexible bodies)
    double link_work(lexer*, fdm_nhf*, int, int, int, int);
    double link_area(lexer*, fdm_nhf*, int, int, int, int);     // of its face [m2]
    // the pressure on the wall [Pa], along its normal, of the momentum cut_forcing takes out of the cells at the link in this
    // stage (linear only); goes with link_force and link_work
    double link_impulse(lexer*, int, int, int, int);
    // and the force on the link [N], along +dir, from the bounds of the velocities there (wall_cells)
    double link_push(lexer*, int, int, int, int);
    
    // hydrostatic head of a cell: eta, below a closed floor eta_L
    double head(lexer*, fdm_nhf*, int, int, int);
    
    int nlower(lexer*, ghostcell*);
    
    // hull clients (nhflow_hullbody): the head below the floor (the outer level carried across the footprint) and the
    // region of the column's free surface (inside the body), both of the last stage
    double etaL_at(int ii, int jj) {return etaL(ii,jj);}
    bool top_inside(int ii, int jj) {return rt(ii,jj)>0.5;}
    
    // mesh refinement (nhflow_amr): the thin body of a patch (on one rank, no exchange of the node sides)
    // the lid correction takes the imbalance of the lower region out through its outflow edges only (the faces of the
    // footprint edge through which the lower cells take water in get no correction); set by the hull client in the ship
    // frame with a current (nhflow_hullbody)
    bool lid_outflow = false;
    
    bool amr_patch = false;
    // the state of column (ii,jj) a regrid hands from an old patch to a new one: the cell sides of the last stage
    // (knoz values), the head below closed floors and the lid potential (2)
    int amr_nstate(lexer *p) const { return p->knoz+2; }
    void amr_get(lexer*, int, int, double*);
    void amr_set(lexer*, int, int, const double*);
    
    // mesh refinement (nhflow_amr): lower cells and inner water volume of the cells whose centre passes keep(x,y)
    // (the leaf part of a grid), this rank only: no collective
    int nlower_local(lexer*, const std::function<bool(double,double)>&);
    double inner_volume_local(lexer*, fdm_nhf*, const std::function<bool(double,double)>&);
    
    // checkpoints (P 48, I 45): what the fluxes and the diffusion of the first stage of a step take from the last stage, the
    // potential the lid correction starts from. field(name, kind, pointer): kind S slice, F nodes, C cells
    void ckpt_fields(lexer*, const std::function<void(const char*,char,double*)>&);
    // the mobilities of the last stage and the correction of the face velocities of its projection (nhflow_membrane_beta.h)
    static void ckpt_mobilities(fdm_nhf*, const std::function<void(const char*,char,double*)>&);
    void ckpt_restored(lexer*);
    
    // water volume on the inner side of the body (region of the free surface of the column and lower cells), all ranks
    // the free surface of the column lies inside the body; the cell lies below a floor or lean of it (the other region)
    bool inside_column(int i, int j) {return rt(i,j)>0.5;}
    bool below(lexer *p, int i, int j, int k) const {return low[(i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax + k-p->kmin]>0.5;}
    double inner_volume(lexer*, fdm_nhf*);
    
private:
    void update_etaL(lexer*, fdm_nhf*, int);
    void top_region(lexer*, fdm_nhf*);
    void wall_cells(lexer*, fdm_nhf*, double*, double*, double*, slice&);
    void lid_correction(lexer*, fdm_nhf*, double*, double*);
    void cut_faces(lexer*, fdm_nhf*, int, double*, double*, double*, const double*);
    void projection_rhs_cut(lexer*, fdm_nhf*, double*, double*, double*, double);
    
    ghostcell *pgc;
    int ncell;
    
    double *low;                // 1: lower cell (below a closed floor)
    void floor_velocity(lexer*);
    double *pw;                 // weight of node k in the cell pressure (pcell), 0.5 away from the body
    double *side0;              // sideC of the previous stage
    double *tu,*tv;             // scratch: limited velocities of the cells next to blocked faces
    // linear: the velocities before cut_forcing, the impulse per area it gives to the wall (link_impulse), the time step of
    // the stage
    double *u0=nullptr,*v0=nullptr,*w0=nullptr,*pi=nullptr,*px=nullptr,*py=nullptr;
    double adt=0.0;
    double *fz;                 // 1: vertical momentum face between cells k and k+1 blocked (cell centres)
    slice4 etaL;                // hydrostatic head below closed floors
    slice4 fp;                  // 1: column with lower cells (footprint of a closed floor)
    slice4 cbx,cby;             // 1: column with a blocked link to its +x / +y neighbour
    slice4 phi,rL,Hx,Hy;        // rigid lid below closed floors: potential, lower outflow, open lower layer depth
    slice4 lfree;               // lid potential: 1 in groups of columns without an open face to the outside
    slice4 cr,cd,cq;            // conjugate gradients of the lid potential: residual, direction, operator x direction
    slice4 rt;                  // region of the column's free surface: 1 inside the body, 0 outside (top_region)
    slice4 wf;                  // vertical wall velocity of the floor above the lower cells of a footprint column
    slice4 cz;                  // cut faces: column with a cut or solid cell (first-order vertical fluxes)
public:
    slice4 atop;                // cut faces: open fraction of the free surface of the column (set by the client)
private:
    bool first;
    int nlow, nlowg;
    
    int i,j,k;
};

#endif
