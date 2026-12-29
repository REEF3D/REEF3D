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

#ifndef WAVE_LIB_IRREGULAR_2ND_A_H_
#define WAVE_LIB_IRREGULAR_2ND_A_H_

#include"wave_lib_precalc.h"
#include"wave_lib_parameters.h"
#include"wave_lib_spectrum.h"
#include"increment.h"
#include"wave_lib_irregular_2nd_cache.h"
#include"wave_lib_zgroup.h"

using namespace std;

class wave_lib_irregular_2nd_a final : public wave_lib_precalc, public wave_lib_parameters, public wave_lib_spectrum,
                               public increment
{
public:
    void wave_mean(lexer*, double&, double&, double&) override final;
    void ckpt_state(std::vector<double> &v) override { zg.state(v); }
    void ckpt_restore(const std::vector<double> &v, size_t &k) override { zg.restore(v,k); }
    void wave_cache_groups(std::vector<int> &g) const override { g = zg.gq; }
    int wave_lexer_fields() const override {return 0;}
    wave_lib_irregular_2nd_a(lexer*, ghostcell*);
	virtual ~wave_lib_irregular_2nd_a();
    
    double wave_u(lexer*,double,double,double) override final;
    double wave_v(lexer*,double,double,double) override final;
    double wave_w(lexer*,double,double,double) override final;
    double wave_eta(lexer*,double,double) override final;
    double wave_fi(lexer*,double,double,double) override final;
    
    void parameters(lexer*,ghostcell*) override final;
    void wave_prestep(lexer*,ghostcell*) override final;
    bool wave_mass_flux(lexer*, double&, double&) override final;   // B 533
    
    // cached-point evaluation (wave_lib_irregular_2nd_cache.h)
    void wave_cache_points(lexer*, const std::vector<double>&, const std::vector<double>&) override final;
    double wave_eta_c(lexer*, int) override final;
    double wave_fi_c(lexer*, int, double) override final;
    double wave_u_c(lexer*, int, double) override final;
    double wave_v_c(lexer*, int, double) override final;
    double wave_w_c(lexer*, int, double) override final;
    void wave_uvw_c(lexer*, int, double, double&, double&, double&) override final;
    void wave_eta_series(lexer*, double, double, const std::vector<double>&, std::vector<double>&) override final;
    
    // waves on a background (iowave B 530, see wave_lib.h): the second-order terms from sigma and k on the depth h_eff
    int wave_ncomp() const override final {return bg_ok ? Nw : 0;}
    void wave_comp(int, double&, double&, double&, double&, double&) const override final;
    double wave_depth0() const override final {return wdt;}
    double wave_depth() const override final {return bg_h;}
    void wave_comp_set(int, double, double, double) override final;
    void wave_depth_set(double) override final;
    void wave_comp_update() override final;
    
private:
    void terms();
    void direct(lexer*, double, double);
    
    std::vector<double> cosd, sind;       // direction of the components in the tank: B 105 + their own, [n]
    
    wave_lib_irregular_2nd_terms tt;      // second-order theory
    wave_lib_irregular_2nd_cache cc, dc;  // cached points / direct evaluation
    wave_lib_zgroup zg;                   // cached points: groups with the same phases, tables in z
    bool sdm=false;                       // B 537 1: return current (urx, ury) of zero mean mass flux in u, v and the potential
    double urx=0.0, ury=0.0;              // ... in the tank
    double wrx=0.0, wry=0.0;              // ... in the frame of B 105, for the potential at (xgen, ygen)
    
    // B 530 state: k in ki, sigma, amplitude factor (Ai = Ai0 af), depth h_eff; focused waves: ei = k foc_x + foc_e
    bool bg_ok=false, bg_dirty=false;
    double bg_h=0.0;
    std::vector<double> bg_Ai0, bg_si, bg_af, foc_x, foc_e;
    
    int Nw=0;            // p->wN at construction
    int B537v=0;         // p->B537 at construction
};

#endif
