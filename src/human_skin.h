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

#ifndef HUMAN_SKIN_H_
#define HUMAN_SKIN_H_

#include"human_body.h"
#include<vector>
#include<array>

/*
The outer surface of a person for the output: head with face and hair, hands with fingers, shirt, trousers and shoes.
The shapes are smooth unions of ellipsoids and cones in a standing pose with the arms and the legs a little apart,
in units of the height; their surface becomes a triangle mesh once. Every point hangs on up to three segments of the body
and follows them, so the joints stay closed. The forces do not use this surface.
*/

class human_skin
{
public:
    typedef human_body::vec vec;
    typedef human_body::mat mat;
    enum parts {SKIN, SHIRT, TROUSERS, SHOES, HAIR, EYES, LIPS};
    enum types {MAN, WOMAN, CHILD};

    human_skin(int type, double detail);            // detail: the size of the triangles, 1: fine

    struct point {vec x; int part; std::array<int,3> s; std::array<double,3> w; std::array<vec,3> l;};
    std::vector<point> pt;
    std::vector<std::array<int,3>> tri;

    // the points for a body in its present state, and how fast they move
    void pose(const human_body &b, float *x, float *u) const;

private:
    struct prim {vec a, b; double ra, rb; mat F; vec e; double k; int sign; vec c; double R;};
    struct shape {std::vector<prim> p; std::vector<int> seg; int part; double size;};

    double eval(const shape &S, const vec &x) const;
    double one(const prim &P, const vec &x) const;
    void mesh(const shape &S);
    void bind(size_t first, const std::vector<int> &seg);
    void cone(shape &S, int s, const vec &a, const vec &b, double ra, double rb, double ex, double ey, double k, int sign=1);
    void ball(shape &S, int s, const vec &c, const vec &r, double k, int sign=1);
    void bead(int s, const vec &c, const vec &r, int part, int nu, int nv);
    void trunk(int type, double d); void legs(int type, double d); void shoes(double d); void hands(int type, double d); void head(int type, double d);

    // the pose in which the shapes are given
    std::array<mat,human_body::NSEG> R0;
    std::array<vec,human_body::NSEG> x0;
    std::array<double,human_body::NSEG> len;
    int kind;
};

#endif
