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

#ifndef HUMAN_BRAIN_H_
#define HUMAN_BRAIN_H_

//  The brain of a person in the flood (Z 50): from the senses to what the motor control does.
//
//  Senses: the eyes (the water within the sight distance that no building hides, and what was seen before: each person
//  keeps an own map of the flood), the legs (depth, the push of the water, the weight left on the feet, the balance).
//  Nothing else is known: a person does not know of water that it has not seen.
//
//  Decisions (10 per second):
//   - start: after the reaction time from the first sight of water (or from the time of a warning)
//   - the route: the way of least time and danger to the refuges, over the ground as known (the streets, the slopes, the
//     height of the steps) through the water as seen: the speed of wading against and across the current, the way
//     closed where depth times velocity is above what this person can stand; again every second, so the route follows
//     the flow.  Without a refuge in human.dat: the nearest ground well above the water seen.
//   - the pace: the wanted speed, less when the work against the water (the drag the solver gives) exceeds what the
//     person can keep up
//   - brace: facing the water, feet apart, when a front is about to arrive or the balance is nearly used up
//   - run: when water comes after it over dry ground
//   - cars: closed ground for the way, also where they will be in the next moments; out of the way of one that comes
//   - swim: when the water is too deep to stand; across the current rather than against it; stand up where the
//     depth allows

#include"human_map.h"
#include"human_motor.h"
#include<vector>
#include<cmath>
#include<string>

class human_brain
{
public:
    typedef Eigen::Vector2d vec2;
    enum acts {WAITING, STANDING, GOING, BRACING, SWIMMING, DOWNED, ARRIVED, GONE, INSIDE, LEAVING};     // (the last two: in a car, on the way out of it)
    enum tasks {EVACUATE, WALK, STAND, FREE};

    struct refuge {double x, y, r;};

    // the person
    int task = EVACUATE;
    double speed = 1.4;                             // walking speed wanted [m/s]
    double srun = 3.3;                              // running away from water that comes [m/s]
    double react = 2.0;                             // reaction time [s]: after a warning, or after the flood is seen (not a sea that is there from the start)
    double warned = 1.0e20;                         // time of a warning
    double sight = 40.0;                            // sight distance [m]
    double Pmax = 60.0;                             // the power a person keeps up against the water [W]
    double hvmax = 0.9;                             // depth times velocity it trusts itself to stand in [m2/s]
    double wdir = 0.0;                              // task walk: the direction
    std::vector<refuge> refuges;
    // the cars: middle, heading (cosine, sine), half length and width, velocity
    struct box
    {
        vec2 x; double c, s, a, b; vec2 v;
        // the distance of a point from the side of the car (negative inside), and the way out
        double dist(const vec2 &p, vec2 *n = nullptr) const
        {
            const vec2 r = p-x;
            const double lx = c*r(0)+s*r(1), ly = -s*r(0)+c*r(1), dx = std::fabs(lx)-a, dy = std::fabs(ly)-b;
            const double nx = dx>dy || (dx>0.0 && dy>0.0) ? std::copysign(dx>0.0 && dy>0.0 ? dx : 1.0,lx) : 0.0,
                         ny = dx<=dy || (dx>0.0 && dy>0.0) ? std::copysign(dx>0.0 && dy>0.0 ? dy : 1.0,ly) : 0.0;
            if(n) *n = vec2(c*nx-s*ny,s*nx+c*ny).normalized();
            return dx>0.0 && dy>0.0 ? std::hypot(dx,dy) : std::max(dx,dy);
        }
    };
    std::vector<box> cars;
    std::vector<vec2> others;                       // where the other people are (kept at arm's length)

    void setup(const human_body*, const human_motor*, const human_map*);
    // the senses and a decision; sets the wishes of the motor control
    void decide(double t, double dt, human_motor&);
    // sitting in a car: only looks; true once it has seen the flood or was warned
    bool alarm(double t);
    void go(double t) {warned = std::min(warned,t)-react-1.0; tseen_ = std::min(tseen_,t);}      // its mind is made up

    int act() const {return act_;}
    static const char* name(int);
    double tstart() const {return tgo_;}
    double hv() const {return hv_;}                 // depth times velocity where the person is
    double depth() const {return h_;}
    vec2 current() const {return uc_;}
    double timeleft() const {return tleft_;}        // the estimate of the time to the refuge
    double pace() const {return vk_;}

    // the speed of wading in the depth h, with the component c of the current against the direction of travel
    double wade(double h, double c) const;

    void pack(std::vector<double>&) const;
    void unpack(const double*&);

private:
    void look(double t);
    void route();
    bool visible(double x, double y, double x1, double y1) const;
    vec2 follow();
    bool blocked(const vec2&, double room) const;   // by a car, now or in the next 1.5 s

    const human_body *b = nullptr;
    const human_motor *m = nullptr;
    const human_map *g = nullptr;

    // the route grid: own cells of at least 0.5 m
    int rx_ = 0, ry_ = 0, sub_ = 1;
    double dr_ = 0.5;
    std::vector<float> rz_, kh_, ku_, kv_, k0_, T_;
    std::vector<char> rs_, near_, st_;               // closed; next to a wall; the steps to the four neighbours
    std::vector<int> to_;                           // the next cell on the way
    int rid(double x, double y) const;
    vec2 rc(int c) const;

    int act_ = WAITING;
    double tnext_ = -1.0, troute_ = -1.0, tlook_ = -1.0, tgo_ = 1.0e20, tseen_ = 1.0e20, tact_ = 0.0, tno_ = -1.0;
    double hv_ = 0.0, h_ = 0.0, tleft_ = 1.0e20, vk_ = 0.0;
    double zmax_ = -1.0e20;                         // the highest water seen
    double hm_ = 0.0, tdeep_ = 0.0;                 // the depth over the last seconds; how long it has been too deep to stand
    double twave_ = -1.0e20;                        // the last front that arrived, and where it came from
    vec2 way_ = vec2::Zero();                       // the velocity asked of the body, which changes with 2 m/s2 at most
    bool run_ = false; double trun_ = -1.0e20, tired_ = 0.0;    // running, when it last had a reason to, for how long
    vec2 um_ = vec2::Zero(), wave_ = vec2::UnitX();
    vec2 uc_ = vec2::Zero(), dir_ = vec2::UnitX();
};

#endif
