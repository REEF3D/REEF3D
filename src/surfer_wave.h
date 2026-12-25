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

#ifndef SURFER_WAVE_H_
#define SURFER_WAVE_H_

#include<vector>

// The moving water surface that the surfers ride (Z 60): the last three outputs of a window of the free surface with the
// velocity of the water at the surface and the broken water, on a uniform map. Smooth in space (cubic B-splines, slope and
// curvature continuous) and quadratic in time. No flow solver in here: filled from NHFLOW, from a recording or a formula.

class surfer_wave
{
public:
    struct frame
    {
        double t = -1.0e20;
        std::vector<float> eta,u,v,w,brk;     // level [m], velocity of the surface water [m/s], broken water 0..1
    };

    struct point
    {
        bool in = false;                      // inside of the window, in water
        double z = 0.0;
        double zx = 0.0, zy = 0.0;            // slope
        double zxx = 0.0, zxy = 0.0, zyy = 0.0;
        double zt = 0.0, zxt = 0.0, zyt = 0.0, ztt = 0.0;
        double u = 0.0, v = 0.0;              // water velocity at the surface
        double brk = 0.0;
    };

    // the wave as a rider sees it: the direction and speed of the crest, the crest height
    struct view
    {
        bool ok = false;
        double c = 0.0, nx = 1.0, ny = 0.0;   // speed and direction of travel
        double zc = 0.0, zt = 0.0;            // level of the crest and of the trough in front of it
        double sc = 0.0, st = 0.0;            // their distance along n from the place looked from (crest behind: negative)
        double slope = 0.0;                   // steepest slope of the face
    };

    void size(int nx, int ny, double x0, double y0, double dx, double dy);
    int id(int i, int j) const {return j*nx+i;}
    frame& next();                            // the oldest frame, to be filled
    void push(double t);                      // it is the newest now; brk: in the flags of the breaking model, then the white water
    void bed(const std::vector<float> &z) {zb = z;}
    double depth(double x, double y) const;   // still water depth z=0 .. bed
    bool ready() const {return nf>=2;}
    double tnew() const {return F[order[2]].t;}
    double told() const {return F[order[1]].t;}

    point at(double x, double y, double t) const;                       // all of it, t in the last interval
    point still(double x, double y) const;                              // the newest frame only, without time derivatives
    double level(double x, double y) const;
    double broken(double x, double y) const;                            // newest frame, bilinear
    // the wave around (x,y), newest frame; its face within the range behind the place and ahead*range in front of it
    view look(double x, double y, double range, double ahead = 1.0) const;

    int nx = 0, ny = 0;
    double x0 = 0.0, y0 = 0.0, dx = 1.0, dy = 1.0;
    std::vector<float> zb;
    double steep = 1.0;                       // white water starts where the face is steeper than this (45 deg) ..
    double steepflag = 0.55;                  // .. or than this (about 30 deg, the limit of Stokes) where the solver has it breaking
    double tspill = 0.7;                      // .. or where the solver had this front breaking for so long: a spilling breaker [s]
    double grav = 9.81;

private:
    void whitewater();                        // from the flags of the solver and the form of the wave
    double bil(const std::vector<float> &a, double x, double y) const;

    frame F[3];
    std::vector<float> C[3];                  // B-spline coefficients of eta
    std::vector<float> age, agen;             // how long the front has been breaking in the solver [s]
    int order[3] = {0,1,2};                   // oldest .. newest
    int nf = 0;
};

#endif
