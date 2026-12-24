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

#ifndef SEASTATE_ICE_H_
#define SEASTATE_ICE_H_

#include"fnpf_ice.h"

class seastate_f;

using namespace std;

// Ice floes and the wave spectra of REEF3D::SEASTATE (A 380).
//
// ice_waves, the exchange between the floes and the spectra of one grid, for the stand-alone wave model
// (seastate_ice) and for the floes of SFLOW and NHFLOW with SEASTATE in-process (A 750 1):
//
//   floes -> waves   concentration c and mean thickness h of the ice in every cell, from the footprints. The source
//                    terms (seastate_source): dissipation S_ice = -c 2 k_i c_g E, k_i = 0.1274 h^-1 (sig sqrt(h/g))^4.5
//                    (the amplitude rate; Rogers et al. 2021, Yu et al. 2022: k_i = 2.9 h^1.25 f^4.5 in SI units);
//                    wind input and whitecapping on the open water only, times 1 - c.
//                    Floes smaller than the cell (diameter D of the floe area): a floe takes at most the waves that
//                    arrive at its front, (1 - exp(-2 k_i D))/D in place of 2 k_i
//   waves -> floes   the momentum the ice takes out of the waves, per area of ice
//                        tau = rho g sum 2 k_i c_g E k/sig (cos, sin) dsig dtheta
//                    the Stokes drift at the surface, in the velocity the water drags the floes with
//                    flexural failure (A 390 1): strain spectrum of a floating elastic plate with the ice-coupled
//                    wave number kap, m_n = h^2/4 sum kap^4 E sig^n; the amplitude eps = sqrt(2 m_0) against
//                    sigma_f/E_ice (A 391 or the Weibull strength of the floe A 399, A 397) - the criterion of
//                    Williams et al. (2013) with P_c = exp(-1); a floe longer than half the wave length pi/kap(T_W)
//                    in the mean wave direction cracks across it in the middle

class ice_waves : public increment
{
public:
    ice_waves(lexer*, seastate_f*, bool);

    // after a wave step: momentum flux and Stokes drift of every cell
    void update(lexer*);

    // strain amplitude, half wave length and direction of the waves at x,y for ice of thickness h; false: not a cell of
    // this rank or no waves
    bool strain(lexer*, double x, double y, double h, double rhoi, double E, double nu, double &eps, double &half,
                double &nx, double &ny);

    // energy rate 2 k_i [1/m] of ice of thickness h, of floes of diameter D (0: floes larger than the cell)
    static double rate(double sig, double h, double D);

    slice4 c,h,D;           // concentration, thickness [m], floe diameter [m] (0: larger than the cell)
    slice4 tx,ty;           // momentum flux to the ice [N/m2] per area of ice
    slice4 us,vs;           // Stokes drift at the surface [m/s], without the mean M/h the host velocity holds (A 751 1)
    int steps = 0;          // wave steps

private:
    seastate_f *pw;
    bool host;              // floes of a host model
};

// REEF3D::SEASTATE rigid ice floes, stand-alone wave model (A 10 7, A 380): planar floes (fnpf_ice.h, A 381 0) over
// the time step A 706 of the waves in as many sub-steps as their drift needs. The surface is at rest: the floes drift
// with the prescribed current (A 720), the Stokes drift, the momentum of the waves and the wind (A 730). The floes can
// be smaller than the cells: their footprint is then the exact area share of every cell.

class seastate_ice : public fnpf_ice
{
public:
    seastate_ice(lexer*, ghostcell*, seastate_f*);
    virtual ~seastate_ice();

    void ini(lexer*, ghostcell*);
    void step(lexer*, ghostcell*, double);
    void restored(lexer*);      // after ckpt_restore: the ice of the cells

    slice4 thickness;       // output

protected:
    void surface_velocity(lexer*, int, int, double&, double&) override;
    void air_velocity(lexer*, int, int, double&, double&) override;
    double water_depth(lexer*, int, int) override;

private:
    void fields(lexer*);
    void level(lexer*);

    seastate_f *pw;
    slice4 etai,pk;
};

#endif
