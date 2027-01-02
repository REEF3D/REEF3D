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

#ifndef IOWAVE_RELAX_H_
#define IOWAVE_RELAX_H_

#include<deque>
#include"ioflow.h"
#include"wave_interface.h"
#include"wave_lib.h"
#include"bc_zone.h"
#include"background_state.h"
#include"field1.h"
#include"field2.h"
#include"field4.h"
#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include"sliceint4.h"
#include"flowfile_in.h"
#include"arc_sirw.h"
#include"arc_paddle.h"
#include"wavegen_spread.h"
#include<functional>

class vec;
class fdm_fnpf;
class patchBC_interface;
class linear_regression_cont;

using namespace std;
#include <memory>
#include<vector>
#include<fstream>

class iowave final : public ioflow, public wave_interface, public increment, public flowfile_in
{

public:
	iowave(lexer*, ghostcell*,patchBC_interface*);
	virtual ~iowave();
	void gcio_update(lexer*,fdm*,ghostcell*) override final;
    void gcio_update_nhflow(lexer*,fdm_nhf*,ghostcell*) override final;
	void inflow_walldist(lexer*,fdm*,ghostcell*,convection*,reini*,ioflow*) override final;
	void fsfinflow(lexer*,fdm*,ghostcell*) override final;
	void discharge(lexer*,fdm*,ghostcell*) override final;
	void inflow(lexer*,fdm*,ghostcell*,field&,field&,field&) override final;
    void inflow_plain(lexer*,fdm*,ghostcell*,field&,field&,field&);
    void relax_inlet_flux(lexer*,fdm*,ghostcell*,field&);
	void rkinflow(lexer*,fdm*,ghostcell*,field&,field&,field&) override final;
	void fsfrkin(lexer*,fdm*,ghostcell*,field&) override final;
	void fsfrkout(lexer*,fdm*,ghostcell*,field&) override final;
	void isource(lexer*,fdm*,ghostcell*,vrans*) override final;
    void jsource(lexer*,fdm*,ghostcell*,vrans*) override final;
    void ksource(lexer*,fdm*,ghostcell*,vrans*) override final;
    void pressure_io(lexer*,fdm*,ghostcell*) override final;
    void veltimesave(lexer*,fdm*,ghostcell*,vrans*) override final;
    void Qin(lexer*,fdm*,ghostcell*);
	void Qout(lexer*,fdm*,ghostcell*);
    
    void flowfile(lexer*,fdm*,ghostcell*,turbulence*) override final;
    
	double hydrograph_ipol(lexer*,ghostcell*,double**,int);
	
    
    void wavegen_precalc_space(lexer*,ghostcell*);
    void wavegen_precalc_space_dirichlet(lexer*,ghostcell*);
    void wavegen_precalc_time(lexer*,ghostcell*);
    void wavegen_precalc_decomp_relax(lexer*,ghostcell*);
    
    void u_relax(lexer*,fdm*,ghostcell*,field&) override final;
    void v_relax(lexer*,fdm*,ghostcell*,field&) override final;
    void w_relax(lexer*,fdm*,ghostcell*,field&) override final;
    void p_relax(lexer*,fdm*,ghostcell*,field&) override final;
    bool vel_relax_device(lexer*,fdm*,ghostcell*,idiff2_FS_device*) override final;   // iowave_relax_device.cpp
    bool vel_relax_start_device(lexer*,fdm*,ghostcell*) override final;   // iowave_relax_device.cpp
	void phi_relax(lexer*,ghostcell*,field&) override final;
    void vof_relax(lexer*,fdm*,ghostcell*,field&) override final;
    void turb_relax(lexer*,fdm*,ghostcell*,field&) override final;
    void U_relax(lexer*,ghostcell*,double*,double*) override final;
    void V_relax(lexer*,ghostcell*,double*,double*) override final;
    void W_relax(lexer*,ghostcell*,double*,double*) override final;
    void P_relax(lexer*,ghostcell*,double*) override final;
    void WL_relax(lexer*,ghostcell*,slice&,slice&) override final;
    bool relax_zone(double x, double y) override final {return zones.relax_dist(x,y)<1.0e19 || zones.beach_dist(x,y)<1.0e19;}
    void water_balance(lexer*,ghostcell*,double,double) override final;
    void water_balance_state(std::vector<double>&,bool) override final;
    void fivec_relax(lexer*, ghostcell*, double*);
    void fifsf_relax(lexer*, ghostcell*, slice&) override final;
    void eta_relax(lexer*,ghostcell*,slice&) override final;
    void um_relax(lexer*,ghostcell*,slice&,slice&,slice&) override final;
    void vm_relax(lexer*,ghostcell*,slice&,slice&,slice&) override final;
	void wm_relax(lexer*,ghostcell*,slice&,slice&,slice&) override final;
	void pm_relax(lexer*,ghostcell*,slice&) override final;
    
    
    // 2D
    void wavegen_2D_precalc(lexer*,fdm2D*,ghostcell*) override final;
    void wavegen_2D_precalc_ini(lexer*,ghostcell*);
    
    
    void discharge2D(lexer*,fdm2D*,ghostcell*) override final;
    void waterlevel2D(lexer*,fdm2D*,ghostcell*,slice&) override final;
    void Qin2D(lexer*,fdm2D*,ghostcell*) override final;
	void Qout2D(lexer*,fdm2D*,ghostcell*) override final;
    void inflow2D(lexer*,fdm2D*,ghostcell*,slice&,slice&,slice&,slice&) override final;
	void isource2D(lexer*,fdm2D*,ghostcell*) override final;
    void jsource2D(lexer*,fdm2D*,ghostcell*) override final;
	void full_initialize2D(lexer*,fdm2D*,ghostcell*);
    
    void wavegen2D(lexer*,fdm2D*,ghostcell*,slice&,slice&,slice&,slice&);
    void active_beach2D(lexer*,fdm2D*,ghostcell*,slice&,slice&,slice&,slice&);
    void inflow2D_plain(lexer*,fdm2D*,ghostcell*,slice&,slice&,slice&);
    
	
    double wave_fsf(lexer*,ghostcell*,double) override final;
    double wave_xvel(lexer*,ghostcell*,double,double,double) override final;
    double wave_yvel(lexer*,ghostcell*,double,double,double) override final;
    double wave_zvel(lexer*,ghostcell*,double,double,double) override final;
    
	void full_initialize(lexer*,fdm*,ghostcell*);
    void full_initialize_fnpf(lexer*,fdm_fnpf*,ghostcell*);
    void full_initialize_fnpf_masked(lexer*,fdm_fnpf*,ghostcell*);   // I 30 2, iowave_fnpf_fullini_masked.cpp
	void active_beach(lexer*,fdm*,ghostcell*,field&,field&,field&);
	void active_wavegen(lexer*,fdm*,ghostcell*,field&,field&,field&);
	void dirichlet_wavegen(lexer*,fdm*,ghostcell*,field&,field&,field&);
    
    void ini(lexer*,fdm*,ghostcell*) override final;
    void ini_nhflow(lexer*,fdm_nhf*,ghostcell*) override final;
    void ini_fnpf(lexer*,fdm_fnpf*,ghostcell*) override final;
    void ini2D(lexer*,fdm2D*,ghostcell*) override final;
    void ckpt_state(lexer*, std::vector<double>&) override final;
    void ckpt_restore(lexer*, const std::vector<double>&) override final;
    void relax_boxes(lexer*, std::vector<double>&) const override final;
    
    void vrans_sed_update(lexer*,fdm*,ghostcell*,vrans*) override final;

    void velini(lexer*,fdm*,ghostcell*);
    void pressure_outlet(lexer*,fdm*,ghostcell*);
    void pressure_inlet(lexer*,fdm*,ghostcell*);
	
	void awa_ini(lexer*,fdm*,ghostcell*);
	void gen_ini(lexer*,fdm*,ghostcell*);
    
    void waterlevel_update(lexer*,fdm*,ghostcell*) override final;
	
	
    // precalc
	void wavegen_precalc(lexer*,ghostcell*) override final;
    void wavegen_precalc_ini(lexer*,ghostcell*);
    
    
    void wavegen_precalc_relax(lexer*,ghostcell*);
    void wavegen_precalc_relax_ini(lexer*,ghostcell*);
    void wavegen_precalc_dirichlet(lexer*,ghostcell*);
    void wavegen_precalc_dirichlet_ini(lexer*,ghostcell*);
    
    void wavegen_precalc_relax_func(lexer*,ghostcell*);
    void wavegen_precalc_relax_func_fnpf(lexer*,ghostcell*);
    void wavegen_precalc_relax_func_nhflow(lexer*,ghostcell*);
    
    
    // FNPF
    void wavegen_precalc_fnpf(lexer*,fdm_fnpf*,ghostcell*) override final;
    void inflow_fnpf(lexer*,fdm_fnpf*,ghostcell*,double*,double*,slice&,slice&) override final;
    bool fnpf_edge_gauges() const override final {return sirw_in.on || sirw_out.on;}
    void fnpf_precalc_relax(lexer*,ghostcell*);
    void fnpf_precalc_relax_ini(lexer*,ghostcell*);
    void fnpf_precalc_dirichlet(lexer*,ghostcell*);
    void fnpf_precalc_dirichlet_ini(lexer*,ghostcell*);
    void dirichlet_wavegen_fnpf(lexer*,fdm_fnpf*,ghostcell*,double*,double*,slice&,slice&);
    void active_beach_fnpf(lexer*, fdm_fnpf*, ghostcell*, double*, double*, slice&, slice&);
    
    void wavegen_precalc_decomp_space_fnpf(lexer*,ghostcell*);
    void wavegen_precalc_decomp_space_dirichlet_fnpf(lexer*,ghostcell*);
    void wavegen_precalc_decomp_time_fnpf(lexer*,ghostcell*);
    void wavegen_precalc_decomp_relax_fnpf(lexer*,ghostcell*);
    void wavegen_precalc_decomp_dirichlet_fnpf(lexer*,ghostcell*);
    
    // NHFLOW
    void wavegen_precalc_nhflow(lexer*,fdm_nhf*,ghostcell*) override final;
    void wavegen_stage_nhflow(lexer*,fdm_nhf*,ghostcell*,double) override final;
    bool relax_lowpass() const override {return gen_lp || beach_lp || !lat.empty();}
    bool open_coast(int e) const override {const bc_zone *z = zones.open_edge(e); return z!=nullptr && z->method==bc_method::lateral;}
    void wavegen_stage_fnpf(lexer*,fdm_fnpf*,ghostcell*,double,double) override final;
    void wavegen_2D_stage(lexer*,fdm2D*,ghostcell*,double) override final;
    void wavegen_precalc_ini_nhflow(lexer*,fdm_nhf*,ghostcell*);
    void discharge_nhflow(lexer*,fdm_nhf*,ghostcell*) override final;
    void inflow_nhflow(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*,slice&) override final;
    void rkinflow_nhflow(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*,slice&) override final;
    void rkinflow_nhflow(lexer*,fdm_nhf*,ghostcell*,double*,double*) override final;
    void isource_nhflow(lexer*,fdm_nhf*,ghostcell*,vrans_nhflow*,slice&) override final;
    void jsource_nhflow(lexer*,fdm_nhf*,ghostcell*,vrans_nhflow*,slice&) override final;
    void ksource_nhflow(lexer*,fdm_nhf*,ghostcell*,vrans_nhflow*,slice&) override final;
    void fsfinflow_nhflow(lexer*,fdm_nhf*,ghostcell*,slice&) override final;
    void fsfinflow_flux_nhflow(lexer*,fdm_nhf*,ghostcell*) override final;
    void turb_relax_nhflow(lexer*,fdm_nhf*,ghostcell*,double*) override final;
    
    // the NHFLOW device (N 60): the zones and the wave as it runs them (iowave_nhflow_device.cpp)
    std::string nhflow_device_zones(lexer*,nhflow_device_waves*) override final;
    void nhflow_device_zones_time(lexer*,double,double&,double&,int&) override final;
    void nhflow_device_targets(bool on) override final {nhf_dev_targets = on;}
    std::string nhflow_device_edges(lexer*,fdm_nhf*,nhflow_device_waves*) override final;
    void nhflow_device_bg(lexer*,fdm_nhf*,nhflow_device_waves*) override final;
    int nhflow_device_lateral(lexer*,std::vector<int>&,std::vector<int>&,std::vector<unsigned char>&) override final;
    void nhflow_device_lateral_start(lexer*,fdm_nhf*,ghostcell*,const nhflow_device_waves&,std::vector<double>&) override final;
    void nhflow_device_lateral_level(lexer*,fdm_nhf*) override final;
    void nhflow_device_lateral_vel(lexer*,fdm_nhf*) override final;
    bool nhf_dev_targets=false;

    // the FNPF device (N 60): the wave theory of the generation zone as it evaluates it (iowave_fnpf_device.cpp)
    std::string fnpf_device_waves(lexer*,ghostcell*,::fnpf_device_waves*) override final;
    void fnpf_device_probe(lexer*,ghostcell*,double) override final;
    double fnpf_device_ramp(lexer*) override final;
    void fnpf_device_targets(bool on) override final {fnpf_dev_targets = on;}
    bool fnpf_dev_targets=false;
    
    void nhflow_precalc_relax(lexer*,fdm_nhf*,ghostcell*);
    void nhflow_precalc_relax_ini(lexer*,fdm_nhf*,ghostcell*);
    void nhflow_paddle_setup(lexer*,fdm_nhf*,ghostcell*);
    void nhflow_precalc_dirichlet(lexer*,fdm_nhf*,ghostcell*);
    void nhflow_precalc_dirichlet_ini(lexer*,fdm_nhf*,ghostcell*);
    
    void nhflow_dirichlet_wavegen(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*,slice&);
    void nhflow_active_wavegen(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*,slice&);
    void nhflow_active_beach(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*);
    void nhflow_inflow_plain(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*);
    void full_initialize_nhflow(lexer*,fdm_nhf*,ghostcell*);
    
    void nhflow_wavegen_precalc_decomp_space(lexer*,ghostcell*);
    void nhflow_wavegen_precalc_decomp_space_dirichlet(lexer*,ghostcell*);
    void nhflow_wavegen_precalc_decomp_time(lexer*,ghostcell*);
    void nhflow_wavegen_precalc_decomp_relax(lexer*,fdm_nhf*,ghostcell*);
    void nhflow_wavegen_precalc_decomp_dirichlet(lexer*,ghostcell*);
    
    void Qin_nhf(lexer*,fdm_nhf*,ghostcell*);
	void Qout_nhf(lexer*,fdm_nhf*,ghostcell*);
    
    
    void timeseries(lexer*,ghostcell*);
	
private:
    slice4 eta;
    
    slice1 relax1_wg, relax1_nb;
    slice2 relax2_wg, relax2_nb;
    slice4 relax4_wg, relax4_nb;
    // B 95: the relaxation functions as computed at the start (relax4_wg/nb then hold r^(dt/dt_ref))
    slice4 *relax4_wg0 = nullptr, *relax4_nb0 = nullptr;
    int stage_count = -1;        // FNPF: step and time of the last stage targets (wavegen_stage_fnpf)
    double stage_time = 0.0;
    double relax_fac = 1.0;
    void relax_stage_factor(lexer*,double w=1.0);
    void beach_step(lexer*,double) override final;
    bool relax_weight(lexer*,slice&) override final;
    double beach_fac = 1.0;
    bc_zone_set zones;      // generation and beach zones (B 96, B 107, B 108)
    
    // combined beach (B 99 6, NHFLOW, SFLOW and FNPF): the beach relaxes to the state low-passed over beach_tau,
    // f <- f + dt/tau (x - f) once per step and cell (iowave_nhflow_relax.cpp, iowave_sflow_relax.cpp,
    // iowave_fnpf_relax.cpp: eta and the surface potential)
    bool beach_lp = false;
    double beach_tau = 0.0;
    struct lowpass {std::vector<double> f; std::vector<int> c;};
    lowpass lp_wl, lp_u, lp_uh, lp_v, lp_vh, lp_w, lp_wh, lp_fifsf;
    double beach_target(lexer*, lowpass&, int, int, double, double);
    
    // combined generation (B 98 6, FNPF and NHFLOW): the generation zone relaxes to the target plus the
    // deviation of the state from it, low-passed over gen_tau, so free long waves pass the zone to an
    // absorbing generating edge at x- (FNPF: B 98 4 active generation, NHFLOW: a Riemann edge with
    // the waves); short waves are generated and absorbed by the zone
    bool gen_lp = false;
    bool relax_gen = false;         // relaxation zone generation: B 98 2 or B 98 6
    double gen_tau = 0.0;
    lowpass lpg_eta, lpg_fifsf, lpg_wl, lpg_u, lpg_uh, lpg_v, lpg_vh, lpg_w, lpg_wh;
    double gen_dev(lexer*, lowpass&, int, int, double);
    std::vector<double> edge_eta, edge_us, edge_uin;    // FNPF B 98 6: targets at the x- edge
    void fnpf_precalc_edge(lexer*, ghostcell*);
    void nhflow_gen_edge(lexer*, ghostcell*);
    bool nhf_gen_edge = false;      // NHFLOW B 98 6: Riemann edge with the waves at x-
    sliceint4 wgflag;

    // open sides of a coast (NHFLOW): relaxation zones at y- / y+ over a bed that rises to the shore, with the
    // waves carried over the depth profile and a free mean flow (iowave_nhflow_lateral.cpp)
    struct lateral_side
    {
        int zone = 0, edge = 0;
        bool on = false, cur = false;                   // cur: the background carries a current
        int bg = -1, n0 = 0, n1 = -1;                   // background (B 523), first and last column
        double d = 0.0, xz = 0.0, ta = 0.0;             // width, end of the zone along x-, travel time of the waves
        double Lo = 0.0;                                // mean level of the water the waves are carried on
        double wd = 0.0;                                // the components when they were carried: depth of the theory,
        std::vector<double> A0, kx0, F0;                //   amplitude, k_x, phase (and ky)
        int mn = 0;                                     // number of averages of the strip

        // per grid column in x (psi, a, k, kx: per component and column)
        std::vector<double> xx, hs, D, eb, H, fade, wn, wx;     // x, still water depth, depth, set-up, H, weights
        std::vector<double> off;                        // 1 offshore of the breaking waves, 0 where they break
        std::vector<double> an;                         // weight of the current of the background, or none, offshore
        std::vector<double> vc;                         // current along the coast the waves are carried on
        std::vector<double> r2, b2, ky, psi;            // second harmonic, k_y, phase
        std::vector<float> a, k, kx, sg;                // amplitude, wave number, intrinsic frequency
        std::vector<double> ac, as;                     // the waves at the columns of this rank
        std::vector<float> tv;                          //   and their velocities
        std::vector<double> sv;                         //   and transport along the coast
        std::vector<double> pc, ps;                     // a cos, a sin of psi per column and component
        std::vector<double> r, ph, st;                  // energy and phase from the strip, its sums
        std::vector<double> mw, mm, lv, sb;             // mean flow of the strip: sums, mean, level; background
        std::vector<double> hw, hh, hn;                 // harmonics of the strip: sums, mean, time
        std::vector<double> fs, fy;                     // flux of alongshore momentum of the strip: sum, mean
        std::vector<double> eg;                         // irregular waves in the edge cell and behind the edge
    };
    std::vector<lateral_side> lat;
    wave_irr lat_ir;                // the components of B 92: frequency, amplitude, wave number, phase
    std::vector<double> lat_w, lat_A, lat_kx, lat_ky, lat_F;
    double lat_wd = 0.0;            // their depth
    double lat_ta = 0.0, lat_w0 = 0.0;                      // travel time, weight of the start
    std::vector<int> lat_cl;        // the columns: i, j, first target
    bool lat_dev = false;           // next to a device: in the threads of the host
    std::vector<double> lat_h0, lat_be, lat_bu, lat_bv;     // still water depth and background of the columns
    std::vector<int> lat_col;       // side of the column, -1: none
    int lat_harm = 1, lat_sc = -1;
    double lat_T = 0.0, lat_t0 = -1.0, lat_ts = 0.0, lat_dl = 0.0;
    std::vector<double> lat_di;                 // irregular waves: the level between the sides that makes their fluxes equal
    struct lateral_hist {double t; std::vector<double> f;};
    std::deque<lateral_hist> lat_hist[5];       // the last states of the edge cells, per side, and their mean
    std::vector<double> lat_mean[5];
    std::vector<double> lat_ck;
    void nhflow_lateral_restore(lexer*);
    void nhflow_lateral_components(lexer*);
    void nhflow_lateral_carry(lexer*, lateral_side&);
    bool nhflow_lateral_state(lexer*, lateral_side&, const std::vector<double>&, const std::vector<double>&);
    double lat_cy = 0.0;                        // speed of the crests along the coast
    void nhflow_lateral_edge(lexer*, fdm_nhf*, int, int, int, double*, double*, double*, double*, double*, double*, slice&);
    void nhflow_lateral_print(lexer*, const lateral_side&);
    void nhflow_lateral_tables(lexer*, lateral_side&, bool);
    void nhflow_lateral_strip(lexer*, fdm_nhf*, ghostcell*);
    bool lat_on = false, lat_built = false;
    lowpass lat_wl, lat_u, lat_uh, lat_v, lat_vh, lat_wv, lat_wh;
    void nhflow_lateral_ini(lexer*);
    void nhflow_lateral_build(lexer*, fdm_nhf*, ghostcell*);
    void nhflow_lateral_targets(lexer*, fdm_nhf*, ghostcell*);
    double nhflow_lateral_relax(lexer*, lowpass&, int, int, double, double, int, double, int, int, int);
    void nhflow_lateral_filter(lowpass&, int);
    void nhflow_lateral_ghost(lexer*, fdm_nhf*, lateral_side&);
    const double* nhflow_lateral_ghost(lexer*, int) const;
    std::vector<int> nhflow_lateral_rows(lexer*, const lateral_side&);
    void nhflow_lateral_par(int, const std::function<void(int,int)>&);
	
    
    double rb1_ext(lexer*,int);
    double rb3_ext(lexer*,int);
    
    int rb1_flag(lexer*,int);

    double ramp(lexer*);
    
    // B 532: ramp of the wave theory at the beach column at xb (wave frame): the B 101 ramp started when the
    // waves can have arrived, t - xb / c_g with c_g of the reference period (B 528, Tp, T); without B 101 over
    // two reference periods. Before, the edge would have sent the theory wave into the still flume.
    double ramp_beach(lexer*, double xb);
    double b532_cg = -1.0, b532_T = 0.0;
	
	double xgen(lexer*);
    double xgen1(lexer*);
    double xgen2(lexer*);
    double ygen(lexer*);
    double ygen1(lexer*);
    double ygen2(lexer*);

	double distgen(lexer*);
	double distbeach(lexer*);
	double distgen_calc(lexer*);
	double distbeach_calc(lexer*);
	void dist_cache_build(lexer*);
	void xy_cache_build(lexer*);
	double *dgcache=nullptr, *dbcache=nullptr, *xgcache=nullptr, *ygcache=nullptr;
	double xgen_calc(lexer*);
	double ygen_calc(lexer*);
    
    void distbeach_ini(lexer*);
    void distgen_ini(lexer*);
    
    // Relaxation-zone geometry of the slice4 cells, built once on first use.
    // Only cells inside the generation or beach zone are stored, in SLICELOOP4
    // order, with their xgen/ygen/distgen/distbeach values.
    void relaxzone4_build(lexer*);
    std::vector<int> rz4_i, rz4_j;
    std::vector<double> rz4_xg, rz4_yg, rz4_dg, rz4_db;
    bool rz4_built=false;
    
    // Wave-generation columns (dg<1e20), all (i,j) in ILOOP/JLOOP order,
    // registered with the wave library for cached-point evaluation
    // (wave_lib.h). gen_idx maps a slice cell IJ to its index, -1 outside.
    void genzone4_build(lexer*,ghostcell*);
    std::vector<int> gen_i, gen_j;
    std::vector<const std::vector<int>*> gen_src;   // sources of the column's zone (B 524), nullptr: all
    void zones_check(lexer*);
    std::vector<int> gen_idx;
    bool gen_built=false;

    // the relaxation-zone wave theory spread over the ranks (iowave_gendist.cpp, wavegen_spread.h): the
    // generation-zone columns of all ranks (gen_i, gen_j) evaluated in about equal shares by every rank
    // and the values sent back to the rank of the column (FNPF: fnpf_precalc_relax, NHFLOW:
    // nhflow_precalc_relax). gdist: 0 not decided, 1 on, -1 off (one rank, REEF3D_WAVEGEN_LOCAL=1, wave
    // data of the rank: B 92 61 HDC, B 92 62 coupled FNPF, B 530 waves on the background)
    void gdist_build(lexer*,ghostcell*,const std::vector<double>&,const std::function<void(int)>&);
    bool gdist_worth(lexer*,ghostcell*,const std::vector<double>&,const std::function<void(int)>&);
    void fnpf_precalc_relax_dist(lexer*,ghostcell*);
    void nhflow_precalc_relax_dist(lexer*,fdm_nhf*,ghostcell*);
    void sflow_precalc_relax_dist(lexer*,fdm2D*,ghostcell*,bool);
    int gdist=0;
    wavegen_spread gsp;
    std::vector<const std::vector<int>*> gd_src;      // sources (B 524) of the columns I evaluate
    std::vector<int> gd_tag;                          // owner of the columns I evaluate (wave_lib::cache_tag)
    std::vector<double> gd_sbuf, gd_rbuf;             // values of an exchange: sent, received
    std::vector<int> gd_scnt, gd_rcnt;
    std::vector<int> gd_off;                          // my column q -> its values in the returned buffer
    bool nhf_stage_done=false;     // wavegen_stage_nhflow has given the relaxation targets of a step (NHFLOW SI)
    // wavegen_2D_precalc: the values of the last evaluation (time, grid, bed of the zone columns); the SI step
    // (A 210 12/13, B 95) evaluates t^{n+1} in its relaxation, the main loop of the next step the same time again
    double pc2D_time=0.0;
    const lexer *pc2D_p=nullptr;
    std::vector<double> pc2D_bed;
    // SFLOW: per generation-zone column the first column with the same wave (a plane wave: the same xgen) and bed, whose
    // values it takes (gen_rep_build); empty: every column for itself
    std::vector<int> gen_rep;
    std::vector<double> gen_rep_u, gen_rep_v, gen_rep_w;
    void gen_rep_build(lexer*,fdm2D*);
    
    // tidal / current background (B 510-514, B 523; NHFLOW): background index of the
    // generation and beach zone of each column (IJ), -1: none; still water depth per column
    background_state bgs;
    bool bg_on=false;
    bool bg_built=false;
    std::vector<int> col_gen_bg, col_beach_bg;
    std::vector<double> col_h0, edge_h, edge_etaw, edge_uw, edge_vw;
    void bg_build(lexer*);
    int gen_bg(lexer*);
    int beach_bg(lexer*);
    
    // inverse barometer level of the met forcing (W 200, W 210 1) at (x,y), added to the level the open
    // edges (B 520 3-5), the relaxation and the beach zones of SFLOW and NHFLOW target (iowave_met.cpp)
    double eta_ib(lexer*,ghostcell*,double,double);
    void nhflow_bg_update(lexer*,fdm_nhf*,ghostcell*);
    void background_initialize_nhflow(lexer*,fdm_nhf*,ghostcell*);   // B 531 1: start with the background current
    void nhflow_open_edges(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*,slice&);
    // curvilinear grid (G 50): inward normal, length and centre of the boundary face of an edge cell
    void curv_edge_normal(lexer*,int,int,int,double&,double&);
    double curv_edge_len(lexer*,int,int,int);
    void curv_edge_centre(lexer*,int,int,int,double&,double&);
    void nhflow_open_edges_rk(lexer*,fdm_nhf*,double*,double*,double*,double*,double*,double*);
    void nhflow_open_edges_wl(lexer*,fdm_nhf*,slice&);
    double nhflow_col_ubar(lexer*,fdm_nhf*,double*);

    // waves on the background (B 530): per source the wave state of the last update (0) and
    // the target (1), blended over B 530 N steps from step c0: h_eff, and per component k,
    // U_n and the amplitude factor (0 for a component blocked by an opposing current)
    struct wave_bg_state
    {
        std::vector<double> k0, k1, u0, u1, a0, a1;
        double h0=0.0, h1=0.0;
        int c0=0, nblock=0;
        bool on=false;
    };
    std::vector<wave_bg_state> wbg;
    int wbg_count=-1;
    void nhflow_wave_background(lexer*,ghostcell*);
    void b530_auto(lexer*);
    void nhflow_active_beach_edge(lexer*, ghostcell*);
    double bg_kweight(int,double,double);
    void nhflow_edge_pressure(lexer*, fdm_nhf*, ghostcell*, double, double, int side=1, double rwo=-1.0);
    void select_zone_at(lexer*);
    bool nhf_active_edge = false;     // B 99 3 / 4 in NHFLOW: absorbing Riemann edge at x+
    std::vector<double> ua_edge;      // FNPF B 98 4: absorption velocity per inflow column
    
    // FNPF two-band active absorption (B 98 7 at the wavemaker, B 99 7 at the beach): the deviation
    // eta_R is split by a first-order low pass over tau into a long part, absorbed with the
    // shallow-water velocity sqrt(g/h) eta_L (uniform over the depth, exact for long waves), and a
    // short part, absorbed with the linear-theory profile of the peak wave,
    // omega_p cosh(k_p(h+z))/sinh(k_p h) eta_S (exact at the peak frequency)
    bool ab2_in = false, ab2_out = false;
    
    // SIRW active absorption (B 98 8 at x-, B 99 8 at x+, FNPF and NHFLOW): two-gauge separation of the wave
    // travelling towards the boundary (arc_sirw) for the band flow..fhigh; FNPF: its velocity per level plus the
    // shallow-water velocity of the deviation the prediction does not explain (long waves below the band, errors of
    // the prediction); NHFLOW: the predicted wave as outside state of an absorbing Riemann edge (iowave_sirw.cpp)
    bool sirw_in_req = false, sirw_out_req = false;
    arc_sirw sirw_in, sirw_out;
    void sirw_ini(lexer*);
    
    // paddle absorption (AwaSys system 2 type, B 98 9 at the wavemaker x-, B 99 9 at an absorbing paddle x+,
    // NHFLOW): the deviation of the surface elevation at the paddle face from the generated one through a causal
    // FIR filter of linear piston theory (arc_paddle) to a paddle velocity, band and filter length of B 538 / B 539
    bool paddle_in_req = false, paddle_out_req = false;
    arc_paddle paddle_in, paddle_out;
    void paddle_ini(lexer*, ghostcell*);
    double paddle_gauge(lexer*, fdm_nhf*, ghostcell*, int side);
    void nhflow_paddle_beach(lexer*,fdm_nhf*,ghostcell*,double*,double*,double*,double*,double*,double*);
    std::vector<double> sw_l1;
    std::vector<int> sw_c1;
    double sw_tau = 0.0;
    double sw_lowpass(lexer*, int n, double x);
    double ab2_tau_in = 0.0, ab2_tau_out = 0.0, ab2_w = 0.0, ab2_k = 0.0;
    std::vector<double> ab2_lin, ab2_lout, ab2_sin;
    std::vector<int> ab2_cin, ab2_cout;
    double ab2_lowpass(lexer*, std::vector<double>&, std::vector<int>&, int, double, double);
    double ab2_prof(double, double);
    void ab2_ini(lexer*);
    double bg_prof(lexer*, int, double, int = -1);   // B 513 profile factor of layer k, depth average 1 per column
    
    // edge mass balance (B 529): flux through each open edge integrated since the last line
    void nhflow_mass_balance(lexer*,fdm_nhf*,ghostcell*);
    
    // CFD and NHFLOW relaxation loops over the zone columns only (iowave_dist.cpp): columns with a
    // generation or beach zone, in ILOOP / JLOOP order, so the count sequence is unchanged
    std::vector<int> zc_i, zc_j;
    bool zc_built=false;
    std::vector<double> zc_level;   // eta + phimean of the wave in the columns of the zones (empty: lsval has the cells)
    struct iowave_relax_dev *rdv=nullptr;   // the relaxation of held velocities on the device (iowave_relax_device.cpp)
    bool velpre_valid=true;                 // uval, vval, wval hold the wave theory of this step (false: the device has it)
    void wavegen_precalc_relax_vel(lexer*,ghostcell*);
    bool relax_dev_open(lexer*);
    bool relax_dev_wave(lexer*,ghostcell*);

    // B 98 2, 3, 4 in a closed flume (iowave_balance.cpp): the return current and the shift of the level of the waves
    bool balance_applies(lexer*) const;
    double balance_transport(lexer*,ghostcell*);
    double bal_width = 0.0;     // B 98 3, 4: width of the boundary [m]
    double bal_mean = 0.0;      // B 98 3: water over that of the start, mean over the last periods [m3]
    int bal = -1;               // -1 not asked yet, 0 off, 1 on
    double bal_cur = 0.0;       // return current [m/s]
    double bal_lev = 0.0;       // shift of the level [m]
    double bal_q = 0.0;         // mass transport of the wave theory, mean over the time so far [m2/s]
    double bal_t = 0.0;         // the time it goes over
    double bal_sum[2] = {0.0,0.0};  // this rank, this step: transport times area, area
    void relax_dev_launch(lexer*,int,long,long);
    void zonecol_build(lexer*);
    void cfd_genzone_build(lexer*,ghostcell*);
    
    // SFLOW: backgrounds, Riemann / Flather / clamped edges, B 529 (iowave_sflow_tide.cpp)
    void sflow_bg_update(lexer*,fdm2D*,ghostcell*);
    void sflow_open_edges(lexer*,fdm2D*,ghostcell*,slice&,slice&);
    void sflow_open_edges_eta(lexer*,fdm2D*,slice&);
public:
    // SFLOW on a device (N 60)
    std::string device_unsupported(lexer*) override final;
    bool device_beach(lexer*) override final;
    bool device_gen(lexer*,std::vector<int>&,std::vector<int>&,std::vector<double>&,int&) override final;
    double device_gen_targets(lexer*,std::vector<double>&) override final;
    bool device_gen_waves(lexer*,sflow_device_waves&) override final;
    double device_gen_ramp(lexer*) override final;
    void device_background(lexer*) override final;
    bool device_edge_level(lexer*,int,int,int,double&) override final;
private:
    void sflow_mass_balance(lexer*,fdm2D*,ghostcell*);
    void sflow_mass_flux_stage(lexer*,fdm2D*,ghostcell*);
    double mb_qs[5]={0.0,0.0,0.0,0.0,0.0};     // SFLOW: edge fluxes of the last step, RK-stage weighted
    int mb_scount=-1, mb_stage=0;
    std::ofstream mb_out;
    double mb_t=-1.0, mb_t0=0.0, mb_V0=0.0;
    double mb_int[5]={0.0,0.0,0.0,0.0,0.0};
    int mb_n=0;

    
    //PLIC
    slice4 vofheight;
    slice4 genheight;


    int n,count;
    int wtype;
    double inflow_bed,uvel,vvel,wvel;
    double uhvel,vhvel,whvel;
    double area,Ai,Ao,Ui,fac;
    double dist1,dist2,dist2_fac;
    double x,y,z;
    double x1,y1,x2,y2,z3;
	double xg,yg,zg,dg,db;
    double xc,yc,zc;
    int gcval_press;
    const double epsi,psi;
	double alpha,*beta,gamma;
    double H,G,phival;
	double kinval,epsval;
	double tan_alpha,*tan_beta;
	double wh;
    int beach_relax;
    double starttime;
	
	int gcawa1_count,gcawa2_count,gcawa3_count,gcawa4_count;
	int **gcawa1,**gcawa2,**gcawa3,**gcawa4;
	
	int gcgen1_count,gcgen2_count,gcgen3_count,gcgen4_count;
	int **gcgen1,**gcgen2,**gcgen3,**gcgen4;
    
    // relax points
    double **G1,**G2,**G3,**G4,**Gs,**Ge;
    double **B1,**B2,**B3,**B4,**Bs,**Be;
    
    // relax pre-calc
    int wave_comp;
    int upt_count,vpt_count,wpt_count,ppt_count,ept_count;
    double *uval,*vval,*wval,*lsval,*Fival,*Fioutval,*Fifsfval,*Fifsfval0,*Fifsfval1,*Fifsfoutval,*Uinval,*Uoutval;
    double *UHval,*VHval,*WHval;
    double *vofval;

    // decomp space
    double **etaval_S_sin,**Fifsfval_S_sin;
    float **uval_S_sin,**vval_S_sin,**wval_S_sin,**Fival_S_sin;
    double **etaval_S_cos,**Fifsfval_S_cos;
    float **uval_S_cos,**vval_S_cos,**wval_S_cos,**Fival_S_cos;
    
    // decomp time
    double *uval_T_sin,*vval_T_sin,*wval_T_sin,*etaval_T_sin,*Fival_T_sin,*Fifsfval_T_sin;
    double *uval_T_cos,*vval_T_cos,*wval_T_cos,*etaval_T_cos,*Fival_T_cos,*Fifsfval_T_cos;
    
    double zloc1,zloc2,zloc3,zloc4,zcoor;

    
	double **wsfmax;
    double time_n,time_0,time_1;
    
    double Apor,Bpor,porval,partval;
	
	int u_switch,v_switch,w_switch,p_switch,h_switch,f_switch;
    int paddle_setup;
    
    double expinverse;
	
    double **hydro_in,**hydro_out;
    int hydro_in_count,hydro_out_count;
    
    patchBC_interface *pBC;
    
    
    
    double netQ,netQ_n,netV;
    double netV_corr,netV_corr_n;
    double b0,b1;
    double timemeter;
    
    linear_regression_cont *linreg;
    
    
    
};

// loops of the CFD and NHFLOW relaxation and precalc over the zone columns (zonecol_build first)
#define ZCOLLOOP for(size_t zcn=0; zcn<zc_i.size(); ++zcn) if(((i=zc_i[zcn]),(j=zc_j[zcn])),true)
#define ZULOOP ZCOLLOOP if(i<p->knox-p->ulast) KLOOP UCHECK
#define ZVLOOP ZCOLLOOP if(j<p->knoy-p->vlast) KLOOP VCHECK
#define ZWLOOP ZCOLLOOP KWLOOP WCHECK
#define ZLOOP ZCOLLOOP KLOOP PCHECK
#define ZFLOOP ZCOLLOOP FKLOOP FPCHECK
#define ZSLICELOOP4 ZCOLLOOP PSLICECHECK4

#endif


