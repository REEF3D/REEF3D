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

#ifndef FNPF_ICE_FLOE_H_
#define FNPF_ICE_FLOE_H_

#include<vector>

using namespace std;

// Rigid ice floe: prism of thickness h over a convex planform.
// Body frame: origin at the centre of mass (planform centroid, mid-thickness),
// planform vertices bx,by counter-clockwise, bottom face at z_body = -h/2.
// Obstacles (type 1) are convex polygons that take part in contact only, fixed or moving at a
// constant velocity v (a hull moving through the ice).

struct fnpf_ice_floe
{
    int id = 0;
    int type = 0;                   // 0: floe, 1: obstacle (contact only, load logged, fixed or at constant v), 2: removed,
                                    // 3: spalled rubble, fixed, no contact, its lid fades out (A 402)
    double t0 = 0.0;                // rubble: time of spalling
    double fade = 1.0;              // rubble: lid factor 1 - (t - t0)/t_r

    // geometry, body frame
    vector<double> bx,by;
    double h = 1.0;
    double rho = 917.0;
    double area = 0.0;
    double mass = 0.0;
    double Ib[3][3] = {{0.0}};      // inertia tensor about the centre of mass, body frame
    double rbound = 0.0;            // planform bounding radius
    double width2D = 1.0;           // 2D flume: width carried by one cell row (area / planform length)
    double wmin = 0.0;              // minimum caliper width of the planform
    double sigf = 0.0;              // flexural strength of this floe (Weibull scatter and size effect, A 399)

    // state
    double x[3] = {0.0};            // centre of mass
    double q[4] = {1.0,0.0,0.0,0.0};// orientation quaternion (w,x,y,z), body -> world
    double v[3] = {0.0};            // velocity of the centre of mass
    double w[3] = {0.0};            // angular velocity, world frame

    // lid parameters
    double klid = 0.0;              // lid stiffness [N/m^3]
    double clid = 0.0;              // lid damping   [Ns/m^3]
    double pw = 0.0;                // weight per unit area rho_i*g*h [Pa]

    // per-step quantities, filled by the footprint and the force integration
    double R[3][3] = {{0.0}};       // rotation matrix, body -> world
    double nb[3] = {0.0,0.0,1.0};   // upward normal of the bottom face, world
    double pb[3] = {0.0};           // centre of the bottom face, world
    vector<double> wx,wy;           // bottom face vertices projected on the horizontal plane
    double bbox[4] = {0.0};         // xmin xmax ymin ymax of wx,wy
    double tap = 0.0;               // footprint edge taper half width of this floe
    double omega = 0.0;             // highest lid-spring frequency (heave, roll/pitch) of the footprint

    double F[3] = {0.0};            // hydrodynamic force  (lid + drag), current RK stage
    double M[3] = {0.0};            // hydrodynamic moment about the centre of mass, world
    double Awet = 0.0;              // loaded footprint area

    double acc[3] = {0.0};          // acceleration of the centre of mass, last RK stage
    double alp[3] = {0.0};          // angular acceleration, world, last RK stage
    double acc1[3] = {0.0};         // acceleration and angular acceleration of the first RK stage (state t^n)
    double alp1[3] = {0.0};
    double sigmax = 0.0;            // largest flexural stress of the last breaking check [Pa]

    // ship hull (hull after an obstacle): draft Th > 0, stem angle to the horizontal, friction, heading
    double Th = 0.0;
    double phih = 0.0;
    double muh = 0.0;
    double hd[2] = {1.0,0.0};
    double Fsub[2] = {0.0};         // submersion part of the ice load Fc
    double Frot[2] = {0.0};         // part of the ice load Fc from the pieces that are being turned
    int cone = 0;                   // hull: phih is the slope of the surface all around (sloping structure)

    int frozen = 0;                 // part of the level ice sheet, held in place
    int upright = 0;                // piece broken off the sheet: about as large as a cell, no roll and pitch
    int seed = 0;                   // level ice: random sequence of the cracks
    int plate = 0;                  // frozen = 1: 0 the fixed sheet, > 0 large loose floe made of rigidly joined parts

    // piece being turned by the hull: length, width, depth reached at the hull (-1: done), normal and slope of the
    // hull there, what it broke off (-1: loose floe, 0: fixed sheet, > 0: plate)
    double rl = 0.0;
    double rb = 0.0;
    double rz = 0.0;
    double rn[2] = {1.0,0.0};
    double rt = 1.0;
    int from = -1;

    double Fc[2] = {0.0};           // contact force (obstacles: ice load), world, planar
    double Vo = 0.0;                // overwash water on the top (A 414) [m^3]
    double hoe = 0.0;               // overwash depth that loads the floe: the part standing above the surrounding sea [m]
    double Afp = 0.0;               // loaded footprint area sum(phi*A) after the rescale (less than area when cut by the domain)
    double qo = 0.0;                // net overwash inflow of the step, RK-weighted [m^3/s]
    int ncontact = 0;
    double Ngr = 0.0;               // planar floes: weight on the bed where the water is shallower than the draft [N]
    double sf[3] = {0.0};           // planar floes: level of the surface at the centre of mass and its slopes in x and y
};

#endif
