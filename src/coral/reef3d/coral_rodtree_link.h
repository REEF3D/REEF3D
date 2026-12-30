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

#ifndef CORAL_RODTREE_LINK_H_
#define CORAL_RODTREE_LINK_H_

// Unresolved (actuator-line type) two-way coupling of the rod-tree solver
// with REEF3D::NHFLOW and REEF3D::CFD.   ctrl.txt: Z 20 1, Z 21 dt_print
//
// Per RK stage:  sample fluid velocity at Lagrangian points (owner rank
// interpolates, one MPI_Allreduce), Morison loads on the elements, spread
// the reaction with the 4-point Peskin kernel as an acceleration.  The
// fluid-side drag is treated point-implicitly (linearised in the relative
// velocity using the kernel self-weight), so dense canopies stay stable
// at large time steps.  The structure is advanced once per time step in
// the final stage (staggered explicit coupling; the structure itself is
// implicit incl. drag and added mass).
//
// The structure is replicated on every rank (small), all ranks advance it
// with identical, all-reduced fluid data.

#include"increment.h"
#include"coral/structure/coral_rodtree.h"
#include<vector>
#include<algorithm>
#include<cmath>
#include<string>
#include<functional>
#include<memory>

class lexer;
class fdm;
class fdm_nhf;
class ghostcell;
class field;
class slice;
class lagoon_particles;

class coral_rodtree_link : public increment
{
public:
    coral_rodtree_link(lexer*, ghostcell*);
    virtual ~coral_rodtree_link();

    // NHFLOW: applies the spread acceleration directly to U,V,W and UH,VH,WH
    void start_nhflow(lexer*, fdm_nhf*, ghostcell*, double alpha, double*, double*, double*, slice&, bool finalize);

    // CFD: adds the spread acceleration to the staggered forcing fields
    void start_cfd(lexer*, fdm*, ghostcell*, double alpha, field&, field&, field&, field&, field&, field&, bool finalize);

    // CFD mesh refinement (cfd_amr, G 7 0): level 0 runs start_cfd as above; the patches
    //  - sample the fluid velocity at the points they hold (mine: the point is a leaf point of the
    //    patch), before the momentum of level 0; start_cfd then takes these samples instead of the
    //    (restricted) velocity of level 0 under the patches
    //  - get the reaction of the elements (as evaluated by start_cfd in the same stage) on their
    //    faces, as an acceleration in Fext, Gext, Hext; width: the kernel width per direction in
    //    cells of the patch (coarser near a patch edge, as the nets)
    void amr_sample_begin();
    void amr_sample(lexer*, fdm*, const std::function<bool(const double*)> &mine);
    void amr_spread(lexer*, fdm*, const std::function<void(const double*,int*)> &width);

    // loads of the rods on their supports, e.g. marine growth attached to a pile (P 81 in NHFLOW):
    // the force of the colonies on their root joints (-F of the joint to the world frame, the same as
    // base_force, times the colony weight of representative colonies), summed over the roots whose
    // attachment point lies in the box xs..xe, ys..ye, zs..ze.  F: Fx, Fy, Fz.  Returns the number
    // of roots in the box.  The structure is replicated on every rank: no sum over the ranks.
    int root_force_box(double xs, double xe, double ys, double ye, double zs, double ze, double *F) const;

    // the rod-tree coupling of this run (one per run, NHFLOW or CFD), nullptr without Z 20
    static const coral_rodtree_link* active() {return act;}

private:
    static const coral_rodtree_link *act;

    void ini_points(lexer*, ghostcell*);
    void reduce_samples(ghostcell*);
    void apply_samples();
    void finish_step(lexer*, ghostcell*, bool finalize);
    void print(lexer*);
    double kernel(double) const;
    double self_weight(double frac) const;
    // horizontally widened kernel for representative colonies (scale s >= 1 cells)
    double kernel_s(double r, double s) const {return kernel(r/s)/s;}
    double self_weight_s(double frac, double s) const;
    int stencil_h(double s) const {return std::max(2,(int)std::ceil(2.0*s));}

    coral::rodtree rt;

    // Lagrangian points: nq per element
    std::vector<int> nq, first;                 // points per element, offset
    std::vector<double> wgt, shk;               // per element: representative weight, horizontal kernel scale
    int npts;
    std::vector<double> buf;                    // 4 per point: u,v,w,in-fluid
    std::vector<double> abuf;                   // mesh refinement: 5 per point, u,v,w,in-fluid,sampled by a patch
    bool amr_sampled;

    // the kernel weights of the faces in the fluid: the fraction of the full weight of the
    // stencil (D: the 1D weight functions of the three directions at the faces of one component)
    // that lies in the solids or the bed (a->solid, a->topo < 0 on both sides of the face) is given
    // to the faces in the fluid, so the reaction of an element next to a pile is not lost in it
    double fluid_scale(lexer*, fdm*, int comp, int ii, int jj, int kk, int rx, int ry, int rz,
                       const std::function<double(int,int,int,int)> &D) const;
    std::vector<Eigen::Vector3d> ufprev;
    double tprev;
    bool have_prev;

    double rho;
    double printtime;
    int printcount;
    std::string outdir;

    bool store(lexer*);                         // P 18: an output in the LAGOON store
    std::unique_ptr<lagoon_particles> writer;
};

#endif
