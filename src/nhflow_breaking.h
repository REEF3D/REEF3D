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

#ifndef NHFLOW_BREAKING_H_
#define NHFLOW_BREAKING_H_

#include"nhflow_fsf.h"
#include"sliceint4.h"
#include"slice4.h"
#include<functional>
#include<vector>

using namespace std;

class ioflow;
class breaking_crest3d;
class nhflow_geometry;
struct bc3_grid;
class nhflow_breaking;

// the patches of the mesh refinement for the crest tracking of A 550 4, 5 (nhflow_amr): their grids, fields and breaking
// objects, appended to those of level 0; gall: the patches may lie on any rank; false: refinement off
class nhflow_crest_patches
{
public:
    virtual bool crest_patches(lexer*, ghostcell*, std::vector<bc3_grid>&, std::vector<fdm_nhf*>&,
                               std::vector<nhflow_breaking*>&, bool &gall)=0;
};

class nhflow_breaking : public increment 
{
public:
	nhflow_breaking(lexer*, fdm_nhf*, ghostcell*);
	virtual ~nhflow_breaking();
    
    void breaking(lexer*,fdm_nhf*,ghostcell*,slice&,slice&,slice&,double);
    
    void breaking_baquet(lexer*,fdm_nhf*,ghostcell*,slice&,slice&,slice&,double);

    // the parts of breaking_baquet: detection (bx, by, bd), flags (brkflag), viscosity (vb)
    void breaking_detect(lexer*,fdm_nhf*,ghostcell*,slice&,slice&,slice&,double);
    void breaking_flags(lexer*,fdm_nhf*,ghostcell*);
    void breaking_vb(lexer*,fdm_nhf*,ghostcell*,slice&);

    // mesh refinement (nhflow_amr): with brk_defer breaking() only keeps its arguments, the stage
    // runner calls the parts on all grids (part 0, 1, 2) and exchanges the detection and the flags
    // of the cells around the patches between sibling patches in between
    bool brk_defer = false;
    void breaking_part(lexer*,fdm_nhf*,ghostcell*,int);
    sliceint4& brk_bx() { return bx; }
    sliceint4& brk_by() { return by; }
    sliceint4& brk_bd() { return bd; }
    sliceint4& brk_flag() { return brkflag; }
    slice* brk_wl() { return brk_WL; }      // the water level of the deferred breaking (A 552: filtered)

    void filter(lexer*, fdm_nhf*, ghostcell*, slice&);
    
    // A 553: no breaking viscosity in thin water (h < A 553, full from 2 A 553)
    void swash_taper(lexer*, fdm_nhf*, slice&);
    
    // A 582: no breaking viscosity on the rising surface, A 579: vb <= A 579 h sqrt(g h)
    void vb_limit(lexer*, fdm_nhf*, slice&);
    void beach_slope(lexer*, fdm_nhf*, ghostcell*, slice&);
    
    // S 137: impact of the plunging jet in column (i,j) of an event of age t_b, breaker height H_b, wavenumber k, speed c
    void plunge(lexer*, fdm_nhf*, int, int, double, double, double, double, double, double);
    
    // A 550 3: eddy viscosity of Kennedy et al. (2000)
    void breaking_kennedy(lexer*,fdm_nhf*,ghostcell*,slice&);
    // its parts (multi-block grid: nhflow_amr::breaking_level0 runs them on all blocks): 0 the ages of the last step,
    // 1 the columns and the band width kn_band, 2 the ghost cells of a pass of the band, 3 the pass qn, 4 the flags
    void kennedy_part(lexer*,fdm_nhf*,ghostcell*,slice&,int,int);
    void kennedy_run(lexer *p, fdm_nhf *d, ghostcell *pgc, int part, int qn) { kennedy_part(p,d,pgc,*brk_WL,part,qn); }
    int kn_band = 0;            // the band width of the grid in cells (part 1)
    int kn_count = 0;           // its breaking columns (part 1)
    slice4& brk_age_n() { return brkage_n; }
    slice4& brk_k_n() { return brkk_n; }
    slice4& brk_r_n() { return brkr_n; }
    slice4& brk_age() { return brkage; }
    slice4& brk_k() { return brkk; }
    slice4& brk_r() { return brkr; }
    // mesh refinement (nhflow_amr::kennedy_patches): the viscosity and its wavenumber after part 1 and after every pass of
    // the band (kn_keep), for the cells around the patches of the next level
    bool kn_keep = false;
    std::vector<std::vector<double>> kn_hist;
    // the next part 0 starts a new step (G 7 1: the steps of a level within the step of level 0)
    void kennedy_newstep() { count_n = -1; }
    
    // A 550 4: onset from crest tracking B = u_s/C (Barthelemy et al. 2018), the seed of breaking_kennedy
    // A 550 5: in addition the deep-water breakers of FNPF A 350 5 (breaking_crest3d model 5) with their own viscosity
    void breaking_barthelemy(lexer*,fdm_nhf*,ghostcell*,slice&);
    // A 550 5: the viscosity of the deep-water breakers into vb, vbk where it is larger
    void breaking_deep(lexer*,fdm_nhf*,ghostcell*);
    int deep_part(lexer*,fdm_nhf*,ghostcell*);      // on one grid, its number of columns

    // mesh refinement: one crest tracking over level 0 and the patches, run by the object of level 0 (bt_amr set)
    nhflow_crest_patches *bt_amr = nullptr;
    // a patch, for the tracking: the horizontal velocity at the surface
    void crest_velocity(lexer*,fdm_nhf*,ghostcell*);
    void crest_fields(lexer*,bc3_grid&);            // the painted fields, set to 0
    slice& crest_us() { return bt_us; }
    slice& crest_vs() { return bt_vs; }
    const std::vector<double>* crest_boxes() const { return &brk_box; }
    // a patch: the seed and the deep-water breakers from the rays of the last tracking on level 0 (b0), moved on by shift
    void crest_paint(lexer*,nhflow_breaking *b0,bc3_grid&,double shift);
    double crest_time() const { return bt_time; }

    // checkpoints (P 48, I 45): the events of A 550 3, 4, 5 (level 0, every block and patch), the crest tracking of
    // A 550 4, 5 on level 0 as a list per rank
    void ckpt_fields(lexer*,fdm_nhf*,const std::function<void(const char*, char, double*)>&);
    void ckpt_state(std::vector<double>&) const;
    void ckpt_restore(lexer*,const std::vector<std::vector<double>>&,bool same);
    
    // no detection in the relaxation zones of the wave generation and the numerical beach (ioflow::relax_boxes);
    // called by the momentum schemes before breaking(), builds the mask once
    void breaking_zones(lexer*,ioflow*);
    // a block of a multi-block grid (nhflow_amr): the zone columns of its edges, in(i, j) for every column with i, j set
    void breaking_zone_mask(lexer*,const std::function<void(const std::function<void(int,int)>&)>&);

    // the fixed solids (A 581 - A 590), set by the momentum schemes: run-up on them is no breaking (A 550 5)
    const nhflow_geometry *brk_geo = nullptr;

    
private:

    double visc;
    int count_n;
    
    sliceint4 bx,by,bd,brkflag;
    sliceint4 brkzone;          // 1 in the relaxation zones
    bool brkzone_built = false;
    std::vector<double> brk_box;                    // the boxes of brkzone (xs, xe, ys, ye)
    double bt_time = 0.0;                           // time of the last tracking
    slice4 brkage,brkage_n;     // A 550 3: age of the breaking event, at the end of the stage and of the last time step
    slice4 brkvb;               // A 550 3: work array of the band
    breaking_crest3d *bt = nullptr;   // A 550 4
    void bt_ini(lexer*);              // ... with the keys of the run
    const nhflow_breaking *bt_src = nullptr;    // a patch of the mesh refinement: the object of level 0 with the tracking
    sliceint4 brkwall;          // A 550 5: 0 not known yet, 1 column away from the solids, 2 within the still-water depth of one
    bool runup(lexer*, fdm_nhf*, double age);
    slice4 bt_us, bt_vs;        // A 550 4: horizontal velocity at the surface
    slice4 bt_vbs;              // A 550 4: viscosity of the tracking (not used)
    sliceint4 brkseed;          // A 550 4: seeded columns
    slice4 brkHseed;            // A 577: crest-to-trough height of the breaking crest of the seed
    slice4 bslope, bslope2;     // A 596: beach slope (largest bed slope within L/4)
    bool bslope_done = false;
    slice4 brkkseed, brkk, brkk_n;   // A 550 4: wavenumber of the seed, of the event, at the end of the last step
    slice4 brkr, brkr_n;        // A 550 4: initial threshold of the event / c, at the end of the stage and of the last step
    slice4 brkh, brkh_n;        // S 137: breaker height H_b of the event (from the crest at the onset), carried with the front
    slice4 brkp, brkp_n;        // A 577, A 596: 1 plunging event (Iribarren number at the onset), carried with the front
    slice4 plv, plv2;           // A 579, A 582: the plunging flag of the viscosity of the band
    slice4 brkx, brkx_n, brky, brky_n;  // S 145 1: position of the onset column of the event, carried with the front
    slice4 plk_n, plh_n;        // S 137, S 142: impact turbulence of the last step, decayed over the step
    slice4 crc, crp;            // S 143: crest of the wave passing the column (max eta since the up-crossing), crest of the last wave
    slice4 etf, etf2;           // A 542: deta/dt filtered over A 542 h (onset of breaking independent of the grid)
    int on_count = 0;           // onsets (new events) of the stage and the sum of their x (log)
    double on_xsum = 0.0;
    void onset_filter(lexer*, fdm_nhf*, ghostcell*, slice&);
    void kennedy_keep(lexer*, fdm_nhf*);
    int pl_count = 0;           // S 137: plunge-impact columns of the stage and the sum of their x (log)
    double pl_xsum = 0.0;
    double pl_hsum = 0.0;       // S 137: sum of H_b of the impact columns (log)
    slice4 bt_vbd, bt_kwd;      // A 550 5: viscosity and wavenumber of the deep-water breakers (at t^n, for the step)
    slice4 bt_pa;               // A 550 5: absorbing-pressure field of breaking_crest3d (not used: the viscosity takes eps)
    int bt_count = -1;
    slice *brk_eta = nullptr, *brk_eta_n = nullptr, *brk_WL = nullptr;
    double brk_alpha = 1.0;
};

#endif
