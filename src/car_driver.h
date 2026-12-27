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


#ifndef CAR_DRIVER_H_
#define CAR_DRIVER_H_

//  The driver of a car in the flood (Z 50, "drive x y" in human.dat): the way to a place over the streets as he knows them,
//  the wheel, the pedals.  Ten decisions a second.
//
//   - the way: the shortest one with room for the car, round walls, kerbs, standing cars and the water that he has seen and
//     finds too deep (dare); again every second
//   - the wheel: towards a point of the way some metres ahead; with the place behind him he turns in several moves
//   - the pedals: the wanted speed, less in curves and in water; he stops for people and cars in front, and at
//     the edge of the water where there is no other way
//   - the engine: dead for good where the water in front reaches the intake (stall)
//
//  He does not judge the current: that a car floats and slides he learns when it does.

#include"car_body.h"

class car_driver
{
public:
    typedef Eigen::Vector2d vec2;
    enum acts {WAITING, DRIVING, WATER, STALLED, THERE, EMPTY};

    vec2 goal = vec2::Zero();
    double speed = 8.0;                             // [m/s]
    double dare = 0.25;                             // the depth he drives into [m]
    double stall = 0.45;                            // the depth at the front where the engine dies [m]
    double start = 0.0;                             // when he starts [s]
    double sight = 40.0;

    struct box {vec2 x; double c, s, a, b; vec2 v;};
    std::vector<box> cars;                          // the others
    std::vector<vec2> people;

    void setup(car_body*, const human_map*);
    void decide(double t);
    int act() const {return act_;}
    void leave() {act_ = EMPTY; b->locked = true; b->vdrive = 0.0;}     // the driver gets out

    void pack(std::vector<double>&) const;
    void unpack(const double*&);

private:
    void look();
    void route(bool through);                       // through: also where the water is too deep
    int rid(double x, double y) const;
    vec2 rc(int c) const;

    car_body *b = nullptr;
    const human_map *g = nullptr;
    int rx_ = 0, ry_ = 0, sub_ = 1;
    std::vector<char> shut0_;                       // no room for the car: walls and kerbs
    std::vector<float> h_, T_;
    std::vector<int> to_;
    int act_ = WAITING;
    double tnext_ = -1.0, troute_ = -1.0;
    bool back_ = false, shore_ = false;             // reversing; no way but through the water: up to its edge
    double tback_ = -1.0e20, tstop_ = 0.0;
};

#endif
