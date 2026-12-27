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


#ifndef HUMAN_EXIT_H_
#define HUMAN_EXIT_H_

//  A person in a car (Z 50, "in <car>" in human.dat), and the way out of it.
//
//   - sits, and goes where the car goes, until the car is lost (engine dead, afloat, water in it) or, parked, until the
//     flood is seen; then after the reaction time
//   - the door: the water outside holds it shut with rho g/2 (ho^2-hi^2) W per arm; it opens where the push of the person
//     is more, on the side where less is needed; the more it takes the longer (3 to 10 s)
//   - the window: while the water has not reached its lower edge; first choice in a car that floats
//   - over the seats to a door or window that others have opened, where the own ones do not work
//   - else it waits: the water comes in, and once it stands as high inside the door gives way
//   - not while the car is carried along at more than 1.5 m/s
//   - then out, beside the car: from there on the body moves by itself again
//
//  In the car and on the way out the movement is prescribed (the seat, the turn, the step); no force of the water on the
//  body.  The push: 600 N for a man, 370 N for a woman lets the front door open up to 0.46 and 0.36 m of water above its
//  lower edge, 0.7 to 0.8 m above the road as in the tests with a real car (Baba et al., Kyoto University, DPRI 2010).
//
//  Independent of the grid and of the solver (unit test Regression/unit/car_test.cpp); the same on every rank.

#include"car_body.h"
#include"human_body.h"
#include"human_map.h"
#include<vector>

class human_exit
{
public:
    typedef Eigen::Vector2d vec2;
    typedef Eigen::Vector3d vec;
    enum stages {OUTSIDE, SEATED, DOOR, WINDOW, STEP, CLIMB};
    enum events {NONE, STARTS, SHUT, OPENS, THROUGH, OUT};

    int stage = OUTSIDE;
    int car = -1, seat = 1;
    double push = 600.0;                            // on the door [N]
    double react = 2.0;
    double tout = -1.0;                             // when it was out
    bool afloat = false;                            // the car: then rather the window, an open door lets the water in
    double stand = 0.95;                            // the height of the pelvis of the person standing [m]

    struct box {vec2 x; double c, s, a, b;};        // the other cars, as obstacles of the doors

    // one step; lost: reason to leave the car; busy: the openings in use (doors 0 to 3, windows 4 to 7).  Returns an event
    int step(double t, double dt, bool lost, car_body&, const human_map&, const std::vector<box>&, bool *busy);
    // the body on the seat or on the way out
    void pose(human_body&, const car_body&, const human_map&, double t) const;
    bool inside() const {return stage!=OUTSIDE;}
    // the force at the handle that opens the door k [N]
    static double force(const car_body&, int k);
    int way() const {return way_;}
    // the place beside the door
    static vec beside(const car_body&, int k);

    void pack(std::vector<double>&) const;
    void unpack(const double*&);

private:
    int way_ = 1;                                   // the door or window
    double t0_ = 0.0, t1_ = 0.0;                    // of the stage: start and end
    double tlost_ = -1.0, ttry_ = -1.0;
    bool told_ = false;
    int pick(const car_body&, const human_map&, const std::vector<box>&, const bool *busy, double &T) const;
};

#endif
