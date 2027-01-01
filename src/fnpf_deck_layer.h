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

#ifndef FNPF_DECK_LAYER_H_
#define FNPF_DECK_LAYER_H_

#include<vector>

//  Water on the deck of a floating body (green water) in REEF3D::FNPF: the shallow-water equations on a horizontal grid
//  that moves with the body, on the cells of its decks. FNPF has one water surface per place and solves no water over a
//  deck (X 27), the layer gives the load of what a crest leaves there.
//  Finite volumes, first order: HLL flux with dry states, the step between two cells by the hydrostatic reconstruction,
//  in which the slope of the deck against the apparent gravity counts as a step as well (water at rest on a tilted
//  deck stays at rest). Over the rim of the deck the water around the hull comes in as a dam break, or runs off.
//  Knows neither the grid nor the body of REEF3D: sixdof_obj_fnpf::deck_step.

class fnpf_deck_layer
{
public:
    // nx x ny cells of size dx, dy; deck: 1 the cells of a deck, zb their height, both in the frame of the body
    void set(int nx, int ny, double x0, double y0, double dx, double dy, const std::vector<signed char> &deck, const std::vector<double> &zb);
    bool on() const {return n>0;}
    
    // the faces of the rim: the deck cell, the direction outwards (0 -x, 1 +x, 2 -y, 3 +y)
    struct face { int q, d; };
    const std::vector<face> &rim() const {return edge;}
    void rim_point(int e, double *x) const;
    void cell_point(int q, double *x) const;
    
    // the water outside at a face of the rim: depth over the edge and velocity along the axes of the body; wall: closed
    struct state { double h=0.0, u=0.0, v=0.0; bool wall=false; };
    // the apparent gravity per cell, g[3*q..]: along x, y and into the deck (the frame of the body)
    void step(double dt, const std::vector<state> &out, const std::vector<double> &g);
    
    bool dry() const;
    double volume() const;
    double inflow() const {return in;}     // the volume that came in over the rim less what ran off
    double rim_length(int e) const {return edge[e].d/2==0 ? dy : dx;}
    double rim_inflow(int e) const {return e<(int)rin.size() ? rin[e] : 0.0;}     // over one face in the last step
    double depth(int q) const {return h[q];}
    double area() const {return dx*dy;}
    int cells() const {return n;}
    
    std::vector<double> h, hu, hv;         // depth, depth times velocity
    
private:
    double substep(double tleft, const std::vector<state> &out, const std::vector<double> &g);
    
    int nx=0, ny=0, n=0;
    double x0=0.0, y0=0.0, dx=1.0, dy=1.0, in=0.0;
    std::vector<signed char> deck;
    std::vector<double> zb, fh, fu, fv, rin;
    std::vector<face> edge;
};

#endif
