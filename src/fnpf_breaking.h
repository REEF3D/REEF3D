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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef FNPF_BREAKING_H_
#define FNPF_BREAKING_H_

#include"fnpf_fsf.h"
#include"sliceint4.h"
#include"slice4.h"
#include<vector>
#include<functional>
#include<deque>
#include<fstream>

class breaking_crest3d;
struct bc3_grid;
struct bc3_state;
class fnpf_breaking;
class ioflow;

// the patches of the mesh refinement for the crest tracking of A 350 4, 5 (fnpf_amr): their grids, fields and breaking
// objects, appended to those of level 0; gall: the patches may lie on any rank; false: refinement off
class fnpf_crest_patches
{
public:
    virtual bool crest_patches(lexer*, ghostcell*, double alpha, std::vector<bc3_grid>&, std::vector<fdm_fnpf*>&,
                               std::vector<fnpf_breaking*>&, bool &gall)=0;
};

using namespace std;

class fnpf_breaking : public fnpf_fsf, public increment 
{
public:
	fnpf_breaking(lexer*, fdm_fnpf*, ghostcell*);
	virtual ~fnpf_breaking();
    
    void breaking(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&,slice&,double);
    
    void breaking_baquet_wd(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&,slice&,double);
    
    void breaking_kennedy(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&,slice&,double);
    
    // romero
    void breaking_romero(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&,slice&,double);
    
    // A 350 4: crest tracking, onset B = u_s/C (Barthelemy et al. 2018), bore / D18 strength
    void breaking_barthelemy(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&,slice&,double);
    void bt_filter(lexer*,fdm_fnpf*,ghostcell*,slice&,slice&,slice&,double);
    // mesh refinement: one crest tracking over level 0 and the patches, run by the object of level 0 (bt_amr set)
    fnpf_crest_patches *bt_amr = nullptr;
    // a patch, for the tracking: the surface velocity, eta_t of the step (A 350 5)
    void crest_velocity(lexer*, fdm_fnpf*, ghostcell*);
    slice& crest_eta_t() { return bt_et; }
    slice& crest_us() { return bt_us; }
    slice& crest_vs() { return bt_vs; }
    const std::vector<double>* crest_boxes() const { return &bt_box; }
    // a patch, from the rays of the last tracking on level 0 (b0), moved on by the time shift: the viscosity, the flags
    // and the absorbing pressure; only_pa: the pressure alone (a new patch)
    void crest_paint(lexer*, fdm_fnpf*, ghostcell*, fnpf_breaking *b0, bc3_grid&, double shift, bool only_pa);
    double crest_time() const { return bt_time; }
    bool crest_ready() const { return bt!=nullptr; }
    void breaking_zones(lexer*,ioflow*) override;
    // A 350 5: Fi_t -= pa, pa = bt_pa eta_t on the front faces of the deep-water breakers
    void absorb(lexer*,fdm_fnpf*,slice&,slice&) override;
    const double* absorb_pa() override {return bt_pa.V;}
    void coast_floor(lexer*,fdm_fnpf*,ghostcell*,slice&) override;
    // the state that a time step takes from the one before, besides the viscosity and the flags of fdm_fnpf: a step that is
    // repeated (A 406)
    void breaking_save(lexer*,fdm_fnpf*) override;
    void breaking_restore(lexer*,fdm_fnpf*,ghostcell*) override;
    // checkpoints (P 48, I 45): the slices (level 0 and every patch), the crest tracking of level 0 as a list per rank
    void ckpt_fields(lexer*,const std::function<void(const char*, char, double*)>&);
    // the wetting and drying (fnpf_fsfbc_wd)
    virtual void wd_ckpt_fields(lexer*,const std::function<void(const char*, char, double*)>&,const std::function<void(const char*, char, int*)>&) {}
    void ckpt_state(std::vector<double>&) const;
    void ckpt_restore(lexer*,const std::vector<std::vector<double>>&,bool same);

    void filter(lexer*, fdm_fnpf*,ghostcell*, slice&, int, int);
    
    // resolved bodies (X 10): the water thrown up at the hull, a jet of one cell
    void hull_jet(lexer*, fdm_fnpf*, ghostcell*) override;
    
    // coastline / wet-dry front viscosity A346 (A343 1/2/3)
    void coast_viscosity(lexer*, fdm_fnpf*, ghostcell*);
    void zone_viscosity(lexer*, fdm_fnpf*, ghostcell*);

    double ivel,jvel,kvel;
    
private:
    // Step 1: Compute local wave steepness S(i,j)
    void compute_steepness(lexer*, fdm_fnpf*, ghostcell*, slice&);

    // Step 2: Compute local phase speed c(i,j)
    void compute_phase_speed(lexer*, fdm_fnpf*, ghostcell*, slice&);

    // Step 3: Detect breaking onset/cessation
    void detect_breaking(lexer*, fdm_fnpf*, ghostcell*, slice&);

    // Step 4: Compute eddy viscosity via energy matching
    void compute_eddy_viscosity(lexer*, fdm_fnpf*, ghostcell*, slice&, slice&);

    // --- Helper: local wavenumber estimation via zero-crossing ---
    void compute_local_wavenumber(lexer*, fdm_fnpf*, ghostcell*, slice&);
    
    // stage water depth eta + wd - bed (>= 0.01)
    double romero_depth(lexer*, fdm_fnpf*, slice&);

    double rb3(lexer*,double);
    
    double dist3,dist4,db;
    
    double visc;
    
    sliceint4 bx,by;
    sliceint4 wdband;     // A343 2: distance (in cells) to the moving wet-dry front
    
    slice4 eta_t, t_break;
    slice4 B_coeff;
    
    slice4 S_local, b_strength, c_phase, k_local, L_break, B_ramp;
    slice4 brk_flag,k_smooth;
    slice4 vb_brk;      // Kennedy: viscosity of the breaking cells before the spreading
    slice4 *hj=nullptr; // hull_jet: the vertical velocity at the surface before the limit
    
    int count_n;
    
    double eta_I;       // onset threshold coefficient
    double eta_F;       // cessation threshold coefficient
    double delta_b;     // mixing length coefficient
    double T_star;      // ramp-up duration coefficient
    double alpha_eta;   // KFSBC dissipation scaling (0 = off)
    int ini_done;       // First call flag
    
    double a_coeff;       // Romero a coefficient
    double S0;            // onset threshold steepness
    double alpha_L;       // breaking zone width fraction
    double vb_max;      // maximum eddy viscosity limiter
    double eta_t_thresh;  // optional eta_t pre-filter threshold coefficient
    
    // A 350 4: crest tracking (breaking_crest3d), surface velocity, relaxation zones
    breaking_crest3d *bt=nullptr;
    slice4 bt_us, bt_vs;
    slice4 bt_pa, bt_et;   // A 350 5: absorbing-pressure coefficient (m/s), eta_t of the step
    sliceint4 bt_zone;
    bool bt_zone_built=false;
    std::vector<double> bt_box;     // the boxes of bt_zone (xs, xe, ys, ye)
    void bt_ini(lexer*);            // the tracking with the keys of the run
    bc3_state *bt_sv=nullptr;       // breaking_save
    slice4 *sv_pa=nullptr, *sv_tb=nullptr;
    sliceint4 *sv_br=nullptr;
    int sv_count=0;
    double sv_time=0.0, sv_db=0.0;
    int bt_count=0;
    double bt_time=-1.0e20;
    double bt_db=-1.0e20;   // still-water depth of the deepest breaking onset (surf zone of the A352 filter)
    
    int steep_method;     // steepness computation method
    int cspeed_method;    // phase speed computation method
};

#endif
