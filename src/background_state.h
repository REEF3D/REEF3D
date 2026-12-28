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

#ifndef BACKGROUND_STATE_H_
#define BACKGROUND_STATE_H_

#include<vector>
#include<string>

class lexer;

/*--------------------------------------------------------------------
background_state: tidal / current background of the boundary zones
(iowave redesign, step 4).

  B 510 id mode dir t_ramp     mode 1: harmonic, 2: time series, 3: constant,
                               4: time series at points (varies along the open edges);
                               dir [deg]: direction of propagation; t_ramp [s]: spin-up
  B 511 id a T phase           harmonic constituent (repeatable): a cos(2 pi t/T - phase)
  B 514 id eta0 U V            constant level offset [m] and current [m/s]
  B 513 id profile par         vertical profile of the current (default uniform): 1 log-law
                               ln(1 + z/z0) with z0 = par [m], 2 power law (z/h)^(1/n) with
                               n = par (7 if <= 0), 3 linear with par = velocity at the bed /
                               velocity at the surface (> -1); scaled to the depth average
                               per column
  B 515 id x0 y0 h_ref         progressive background: the tide travels in direction dir
                               as a long wave on the depth h_ref (<= 0: still water level
                               F 60) from (x0,y0); without B 515 the background is
                               uniform in space
  file background-<id>.dat     mode 2: lines "t eta" or "t eta U V", linear in time
                               mode 4: "points N", then N lines "x y" (model coordinates,
                               an ordered polyline, e.g. along the open edges), then lines
                               "t eta_1 .. eta_N" or "t eta_1 U_1 V_1 .. eta_N U_N V_N";
                               a position is projected onto the nearest segment of the
                               polyline: linear between its two points (held beyond the
                               ends), linear in time (held beyond the ends)
  B 530 mode N                 waves on the background (iowave; linear, 5th-order Stokes and irregular, focused and
                               reconstructed waves, B 92 2, 5, 31-33, 41-43, 51-53): every N steps
                               k of each source from the background of its zones,
                               mode 1: on h_eff = h + eta_b, 2: h_eff and Doppler
                               omega = sigma + k U_n (iowave_nhflow_tide.cpp); 0: off.
                               Without B 530: mode 2 if a zone's background carries a
                               current, 1 if it only sets a level, N = 10

  eta_b = r(t) eta0 + eta_t,   eta_t = r(t) sum a cos(2 pi t/T - phase - k s)  (mode 1)
                                     = r(t) eta_file(t - s/c)                  (mode 2)
                                     = r(t) eta_file(t, x, y)                  (mode 4, no B 515)
  U_b   = r(t) U + eta_t sqrt(g/h) cos(dir)   (or r(t) U_file(t - s/c) if the file has U, V)
  V_b   = r(t) V + eta_t sqrt(g/h) sin(dir)

with s = (x-x0) cos(dir) + (y-y0) sin(dir) (0 without B 515), c = sqrt(g h_ref),
k = 2 pi/(T c), h the local still water depth and r(t) the spin-up ramp.
--------------------------------------------------------------------*/

class background_state
{
public:
    void read(lexer*);
    void update(lexer*, double);            // evaluates the time functions at time t
    
    bool empty() const {return bg.empty();}
    int index(int) const;                   // of a background id; -1: none
    
    double eta(int b, double x, double y) const;
    bool carries_current(int b) const;      // tide, time series or constant U, V != 0
    bool profiled(int b) const {return b>=0 && bg[b].prof>0;}
    double shape(int b, double zeta, double h) const;   // profile at zeta = height above bed / h, depth mean 1 (continuous)
    bool carries_level(int b) const;        // tide, time series or constant eta0 != 0
    void vel(int b, double h, double x, double y, double &u, double &v) const;   // depth averaged
    
private:
    struct constituent {double a, T, phase, k, C=1.0, S=0.0;};
    struct item
    {
        int id=0, mode=0;
        double dir=0.0, tramp=0.0;
        double eta0=0.0, U=0.0, V=0.0;
        std::vector<constituent> c;
        bool prog=false, file_uv=false;
        double x0=0.0, y0=0.0, href=0.0, cel=0.0;
        std::vector<double> ft, feta, fu, fv;   // time series (mode 2; mode 4: row n, point q at n*np + q)
        std::vector<double> px, py;              // mode 4: the points of the polyline
        double r=1.0;                            // at the time of the last update
        int prof=0;                              // B 513: 0 uniform, 1 log-law, 2 power law, 3 linear
        double ppar=0.0;                         // z0 [m] (log-law), n (power law 1/n) or bed / surface velocity (linear)
    };
    std::vector<item> bg;
    double g=9.81, time=0.0;
    
    double tide(const item&, double, double, double&, double&) const;   // eta_t, file U, V
    static double interp(const std::vector<double>&, const std::vector<double>&, double);
    static void locate(const std::vector<double>&, double, size_t&, double&);   // time row n and weight
    static void project(const item&, double, double, size_t&, double&);         // mode 4: point q and weight
    void read_points(item&, const std::string&) const;                          // mode 4 file
};

#endif
