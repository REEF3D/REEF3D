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

#ifndef NHFLOW_HULLBODY_H_
#define NHFLOW_HULLBODY_H_

#include"increment.h"
#include<vector>
#include<fstream>
#include<functional>

class lexer;
class fdm_nhf;
class ghostcell;
class slice;
class sixdof_obj_nhflow;
class nhflow_thinbody;

using namespace std;

// The 6DOF hull as a sharp thin body (X 15 8, NHFLOW X 10 1/2): a client of nhflow_thinbody.
// The sides of the cell centres and nodes come from the body level set d->FB, the links between
// cells on opposite sides are blocked (wall fluxes, wall velocity in the projection, link mobility),
// the wall velocity is the normal part (u_b . n) n of the rigid-body velocity at the face (n the hull
// normal from the level set), the loads are the outer pressure on the blocked links, each face weighted
// with (n_face . n) n so that the loads and the wall fluxes do the same work. No direct forcing. See
// nhflow_hullbody.cpp.
//
//   stage()   every RK stage after the body advance and ray cast (nhflow_forcing::forcing)
//   forces()  from sixdof_obj_nhflow::hydrodynamic_forces_nhflow (after the projection)

class nhflow_hullbody : public increment
{
public:
    nhflow_hullbody(lexer*, fdm_nhf*, ghostcell*, sixdof_obj_nhflow*);
    virtual ~nhflow_hullbody();

    void stage(lexer*, fdm_nhf*, ghostcell*, double, double*, double*, double*, slice&);
    // X 15 10: the cells of the solid at the rigid-body velocity after the projection
    void reforce(lexer*, fdm_nhf*, ghostcell*, double*, double*, double*, slice&);
    bool cut;                   // X 15 10: the body as a solid with cut faces
    void forces(lexer*, fdm_nhf*, ghostcell*, slice&, bool);
    void print(lexer*, fdm_nhf*, ghostcell*, const double* = nullptr);
    
    // mesh refinement (nhflow_amr): every grid holds its own hull (the patches: amr_patch, no start message); the
    // loads are summed over the leaf part of the grids (loads, keep: the finest grid at the face centre) and then
    // given to the body by the hull of level 0 (finish_loads)
    void loads(lexer*, fdm_nhf*, slice&, const std::function<bool(double,double)>*, double*, double*);
    void finish_loads(lexer*, fdm_nhf*, ghostcell*, const double*, bool, const double*);
    nhflow_thinbody *thinbody() const { return tb; }
    bool amr_patch = false;
    // regrid: the state of column (ii,jj) from an old patch to a new one (the sides of the last stage with their
    // hysteresis, the state of the thin body, the face corrections of the Rhie-Chow continuity flux)
    int amr_nstate(lexer*) const;
    void amr_get(lexer*, fdm_nhf*, int, int, double*);
    void amr_set(lexer*, fdm_nhf*, int, int, const double*);
    
    // checkpoints (P 48, I 45): the sides of the last stage, the keel at the start of the footprint, the solid cells (X 15 10);
    // the thin body and the mobilities have their own (nhflow_thinbody). The loads of the last stages: ckpt_state
    void ckpt_fields(const std::function<void(const char*,char,double*)>&);
    void ckpt_state(std::vector<double>&) const;
    bool ckpt_restore(const std::vector<double>&);
    void ckpt_restored() {marked = true;}

private:
    void body_velocity(double, double, double, double&, double&, double&) const;
    void footprint_level(lexer*, fdm_nhf*, ghostcell*, slice&, double);
    double keel_height(lexer*, fdm_nhf*, int, int) const;
    void enclosed_water(lexer*, fdm_nhf*, ghostcell*, double*, double*, slice&);   // horizontal velocity of the water inside the hull
    bool hull_normal(lexer*, fdm_nhf*, int, int, double&, double&, double&) const;

    sixdof_obj_nhflow *obj;
    nhflow_thinbody *tb;
    double *side0C;             // cell sides of the last stage (hysteresis)
    double *side0N;             // node sides of the last stage
    double *solidC;             // X 15 10: 1 for a cell with no open face (moves with the body)
    double *kapC;               // X 15 10: water fraction of the cells
    double *slx,*sly,*slz;      // X 15 10: the momentum taken from the slivers in the stage (sliver), as a load on the body
    double sl_t=-1.0e20;        // time of the step of the last stage (stage count)
    int sl_s=0;                 // stage of the step
    void sliver(lexer*, fdm_nhf*, ghostcell*, double*, double*, double*, slice&);
    void solid_velocity(lexer*, fdm_nhf*, ghostcell*, double*, double*, double*, slice&);
    void stage_cut(lexer*, fdm_nhf*, ghostcell*, double, double*, double*, double*, slice&);
    double cut_lam(lexer*, int, int, int) const;
    double cut_zlink(lexer*, int, int, int) const;
    void loads_cut(lexer*, fdm_nhf*, slice&, const std::function<bool(double,double)>*, double*, double*);
    double hyst;                // hysteresis distance
    double Rn;                  // hydraulic resistance of the blocked links [m/s]
    bool plain_horizontal;      // horizontal loads on the face normals, without the hull-normal weighting (ship frame)
    bool fp_on;                 // footprint level: ship frame with a current
    double *zk0;                // keel height of a footprint column when it entered the footprint (1e20: outside)
    double fp_tau;              // relaxation time of the footprint level [s]
    int nbx,nby,nbz;            // blocked links on this rank (last stage)
    int nlink;                  // global
    bool told,marked;
    double Fp[6];               // last loads: Fx, Fy, Fz, Mx, My, Mz
    double Fst[3][6];           // X 15 10: the loads of the last three stages (oldest first), for the printed loads
    int nst=0;
    double tstage,tsum;

    ofstream out;
};

#endif
