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

#ifndef SFLOW_TRANSPORT_H_
#define SFLOW_TRANSPORT_H_

#include"increment.h"
#include"slice1.h"
#include"slice2.h"
#include"slice4.h"
#include"water_quality_laws.h"
#include"weather_series.h"
#include<fstream>
#include<functional>
#include<iostream>
#include<memory>
#include<string>
#include<vector>

class lexer;
class fdm2D;
class ghostcell;

/*--------------------------------------------------------------------
SFLOW: transport of substances (A 245 1), water quality and mud, depth-averaged

  d(hC)/dt + div(q C) = div(h K grad C) + sources + processes

Input: transport.dat in the case folder, world coordinates, times in s, # comment. A value v below is a number or a file with
lines "t value" (linear in time)

  diffusion K [a]                   K + a u* h [m2/s], default 0; with a turbulence model (A 260) plus nu_t/0.7
  weather file                      lines "t air[C] humidity[0..1] cloud[0..1] wind[m/s] sun[W/m2]"
  water_temperature T               for the rates without a temperature block (15)
  salinity S | NAME                 for the oxygen saturation and the bacteria: a value (0) or a substance [psu]

  substance NAME                    one block per substance, to "end"; any unit
      unit u                        text for the output
      initial c [in x1 x2 y1 y2]    repeatable, later ones on top; initial raster file.asc
      inflow v [in x1 x2 y1 y2]     concentration of the water that enters over an open boundary there (0), repeatable
      rain v | runoff v             ... of the rain (R 10) and of the water from the catchment model (R 100 2) (0)
      source ID v                   ... of the HYDRO point source ID (R 40) (0)
      load x y v                    a load without water, unit x m3/s (g/s for g/m3)
      decay k [theta]               first order, 1/day at 20 C, theta 1.047
      settling w                    m/day, lost to the bed
      product NAME y                what decays (decay, oxidation) becomes y units of NAME, repeatable: ammonium -> nitrate
  end
  temperature                       as a substance [C], and
      excess K T                    exchange K [W/m2/K] with the equilibrium temperature T; without it the heat budget of
  end                               the weather file; without both no exchange
  oxygen                            as a substance [g/m3], and
      oxidation NAME k [o] [theta]  first order decay of NAME, 1/day at 20 C, takes o g oxygen per unit of it (1; ammonium as
                                    N 4.57), theta 1.047; repeatable
      saturation_half c             oxidation times O/(O+c) (0)
      sediment s [theta]            oxygen demand of the bed, g/m2/day at 20 C, theta 1.065
      production P R                photosynthesis and respiration, g/m3/day
      reaeration covar | oconnor | churchill | owens | k      1/day at 20 C (covar); with a weather file at least the wind
  end
  bacteria NAME                     as a substance, decay of Mancini (1978) with temperature, salinity and the sun
      light ke                      extinction 1/m (1)
  end
  mud NAME                          as a substance, in kg/m3, and
      settling w                    here in m/s, or
      floc k m [cf cgel]            w = k C^m up to cf, hindered above (5, 80 kg/m3)
      turbulence a b                floc size with the shear rate G: (1 + a G)/(1 + b G^2)
      deposition taud               critical stress (none: always, Winterwerp)
      teeter                        near-bed concentration of Teeter (1986)
  end
  bed                               the mud of the bed, layers from the top
      layer m taue M rho [r]        mass [kg/m2], critical stress [N/m2], erosion rate M [kg/m2/s], dry density [kg/m3], part
      ...                           of the layer that consolidates into the next one per day
      area x1 x2 y1 y2 | map file.asc     the mud lies only here, repeatable | factor on the masses (nodata: none)
      roughness n                   Manning n of the skin stress (that of the flow)
      waves [H T]                   stress of the waves (Soulsby 1997): of REEF3D::SEASTATE (A 750), or of a significant wave
                                    height H and a period T (values or files), H at most 0.55 h
  end

Method. Finite volumes with the discharges of the continuity (fdm2D::FEacc, explicit and semi-implicit scheme; the structures
A 238 with the discharge of the step): a uniform concentration stays uniform, the mass changes only by boundaries, sources
and processes, to round-off. Explicit with a van Leer limiter (second order in space and time) where a cell gives
less than its content per step; the share of the outflow beyond that is implicit upwind (theta = 1 - 0.95/Cr per cell), so
the time step of the flow holds for any Courant number, also in cells that fall dry and on the subgrid (A 237). Diffusion
implicit. The coupled part by Gauss-Seidel. Water that evaporates leaves its substances behind; infiltration and intakes take
them along. Culverts and pumps carry the concentration of their intake.
Processes after the transport, per cell, implicit or exact.
Mud: deposition implicit, erosion from the top layer that has mass, limited to its mass. The bed level does not change: the
thickness is an output (mud_bed_thickness)
Bed shear stress: Manning of the flow or of the bed block, below plants (A 239) the reduced one, with waves the largest
of the cycle

Output: every substance and the mud bed in REEF3D_SFLOW_VTP_FSF, at the gauges P 51 and as a mass balance in
REEF3D_SFLOW_Log/REEF3D-SFLOW-Transport-<NAME>.dat and -Gauges-<NAME>.dat
Not with mesh refinement, multi-block grids and the device (N 60)
--------------------------------------------------------------------*/

class sflow_transport : public increment
{
public:
    sflow_transport(lexer*, fdm2D*, ghostcell*);
    static bool on(const lexer*);

    void start(lexer*, fdm2D*, ghostcell*);         // after the momentum step and the losses of HYDRO

    // the fields for the output
    void fields(const std::function<void(const std::string &name, const std::string &unit, slice4 &f)>&);
    void offset_vtp(lexer*, int*, int&);
    void name_vtp(std::ostream&, int*, int&);
    void name_pvtp(std::ostream&);
    void print_vtp(lexer*, std::ostream&);

    void ckpt_fields(const std::function<void(const char*, char, double*)>&);
    void ckpt_state(std::vector<double>&) const;
    bool ckpt_restore(const std::vector<double>&);
    void flush();

private:
    enum kind {PLAIN, HEAT, OXYGEN, BACTERIA, MUD};

    struct series       // a number or a file "t v", linear
    {
        std::vector<double> t, v;
        double at(double x) const;
        void set(double c) {t.assign(1,0.0); v.assign(1,c);}
    };

    struct box {bool all = true; double x1 = 0.0, x2 = 0.0, y1 = 0.0, y2 = 0.0; bool in(double x, double y) const {return all || (x>=x1 && x<=x2 && y>=y1 && y<=y2);}};
    struct inflow {series c; box b;};
    struct start_value {double c = 0.0; box b; std::string file;};
    struct source {int ID = 0; series c;};
    struct load {double x = 0.0, y = 0.0; series q; int r = 0, i = 0, j = 0;};
    struct product {std::string name; int n = -1; double y = 1.0;};
    struct oxidation {std::string name; int n = -1; double k = 0.0, o = 1.0, theta = 1.047;};

    struct substance
    {
        std::string name, unit;
        kind type = PLAIN;
        std::vector<start_value> ini;
        std::vector<inflow> in;
        series rain, runoff;
        std::vector<source> src;
        std::vector<load> ld;
        double k = 0.0, theta = 1.047, w = 0.0;
        std::vector<product> pr;

        // temperature, oxygen, bacteria, mud
        double Kex = -1.0, Tex = 0.0;
        std::vector<oxidation> ox;
        double half = 0.0, sod = 0.0, sodtheta = 1.065, P = 0.0, R = 0.0, ka = -1.0;
        int law = 0;
        double ke = 1.0;
        water_quality::mud md;

        std::unique_ptr<slice4> C, M;       // concentration, content h C of a cell

        // balance since the start: over the boundaries, sources and loads, processes; the content at the start
        double bin = 0.0, bout = 0.0, bsrc = 0.0, bproc = 0.0, m0 = 0.0;
        std::ofstream log, gau;
    };

    struct layer {double m0 = 0.0, taue = 0.2, M = 1.0e-4, rho = 400.0, r = 0.0;};

    void stop(lexer*, ghostcell*, const std::string&) const;
    void read(lexer*, ghostcell*);
    void initial(lexer*, fdm2D*, ghostcell*);
    void water(lexer*, fdm2D*, ghostcell*);
    void transport(lexer*, fdm2D*, ghostcell*, substance&);
    void processes(lexer*, fdm2D*, ghostcell*);
    void waves(lexer*, fdm2D*, ghostcell*);
    void write(lexer*, fdm2D*, ghostcell*);
    double content(lexer*, ghostcell*, slice4&);
    double temperature(int, int);
    double salinity(int, int);
    double face_len(lexer*, int dir, int, int) const;
    double face_dn(lexer*, int dir, int, int) const;
    double area(lexer*, int, int) const;
    double local_depth(fdm2D*, int, int);

    std::vector<std::unique_ptr<substance>> sb;
    std::vector<layer> lay;
    std::vector<int> muds;                                  // the mud fractions
    std::vector<std::unique_ptr<slice4>> bedm;              // mass of fraction q in layer l [kg/m2]: bedm[l*nm + q]
    std::unique_ptr<slice4> bedt, taub;                     // thickness [m], bed shear stress [N/m2]
    double nbed = -1.0;
    std::vector<box> bedarea;
    std::string bedmap;

    int wav = 0;                                            // waves on the mud bed: 1 of SEASTATE, 2 prescribed
    series wH, wT;
    std::unique_ptr<slice4> Uw, Tw, ew[2];                  // orbital velocity amplitude and period at the bed, direction

    double K0 = 0.0, Kstar = 0.0, Tfix = 15.0, Sfix = 0.0;
    std::string Sname;
    int nT = -1, nS = -1;

    weather_series wt;
    water_quality::weather now;

    // water of the step: volume flux over the faces [m3/s] (from the lower to the higher cell), depths at t^n and t^{n+1},
    // outflow Courant number, implicit share, conductance of the diffusion, rain etc
    slice1 Tx, Dx;
    slice2 Ty, Dy;
    slice4 h0, h1, cr, th, res, evap;
    slice4 rhs, dg, Cn, act;
    bool impl = false;
    bool set = false;                                       // h1 holds the depth of the end of the last step

    struct conduit {int r1, i1, j1; double A1; int r2, i2, j2; double A2, Q;};
    std::vector<conduit> cd;

    std::vector<int> gi, gj, gf;
};

#endif
