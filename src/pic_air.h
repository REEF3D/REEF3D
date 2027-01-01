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

#ifndef PIC_AIR_H_
#define PIC_AIR_H_

#include<vector>

class lexer;
class ghostcell;
class pic_f;
struct pic_data;

// The drops of the PIC free surface (F 81 1) in the air, with the wind A 570, A 571: drag, breakup and the air that goes with
// the spray. F 81 1 has no air, and a particle away from the water flew with gravity alone.
//
// Drag of a drop of diameter d: 3/4 rho_a/rho_w Cd |u_r| u_r/d, u_r = u_a - u. Cd: sphere (Schiller and Naumann, 0.44 from
// Re 1000), times 1 + 0.08 We for the flattening of large drops (We = rho_a u_r^2 d/sigma, at most 12), fitted to the fall speeds of
// Gunn and Kinzer (1949).
// Breakup: a particle that leaves the water is one lump of its volume. It goes to the size the surface tension
// holds, We = 12, in the time 5 d/|u_r| (rho_w/rho_a)^0.5 (Pilch and Erdman 1987). The pieces have the spread of sizes that
// Watanabe and Ingram (2016) measured in the spray at seawalls, number ~ radius^-2: a particle stands for the drops of one
// size, by its id.
// A piece of water of more than a cell in the air comes apart in the same time, 5 d/|u_r| (rho_w/rho_a)^0.5 with its own
// diameter, particle by particle (torn).
// The air: a dense jet takes the air between its drops along. Momentum equation of the air without pressure on a grid
// of its own over the whole domain, the same on all ranks, exchange with the drops implicit and with the momentum of both
// kept; mixing by the eddy viscosity of the wind and a mixing length. Far from the spray it is the wind: log
// profile over the still water, u* with the drag coefficient A 570. Every drop flies in a gust of its own.
class pic_air
{
public:
    pic_air(lexer*, ghostcell*, double dx, const double *lo, const double *hi);

    static bool use(lexer*);

    // W 3, W 4 of the air, before the single phase gives them the values of the water (driver_logic_cfd)
    static void keep(lexer*);

    // a piece of water of the diameter d in the air: does this particle leave it in this step
    bool torn(const pic_data&, double d, double dt, int count) const;

    // after the particles have their velocity (pic_f::g2p), on all grids of this rank
    void start(lexer*, ghostcell*, const std::vector<pic_f*>&, double dt);

private:
    void wind_ini(lexer*);
    void transport(double dt);
    int stencil(const double *x, int *c, double *w) const;
    double rate(double d, double ur, double &we) const;
    double number(double id, int n) const;
    double share(double id) const;
    void gust(double id, double*) const;
    void air(const pic_data&, const int*, const double*, int, double *v, double *g) const;

    int nx,ny,nz;
    double x0,y0,z0,h[3];
    bool two;                       // 2D
    std::vector<double> ua[3];      // the air less the wind
    std::vector<double> wind;       // the speed of the wind by height
    double ustar,rough,still,cw,sw;
    double ra,rw,nu,sigma;
    static inline double ra_in=0.0, nu_in=0.0;
    bool moved;                     // the air is not the wind alone
};

#endif
