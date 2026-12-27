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

#ifndef SURFER_BRAIN_H_
#define SURFER_BRAIN_H_

#include"surfer_wave.h"
#include"surfer_board.h"
#include<string>
#include<vector>

// The surfer: waits, sees a wave coming, paddles, stands up, and then reads the face. Ten times a second it takes the wave
// it sees (form, speed of the crest, the broken water beside it and how fast that comes closer), carries it forward as a
// frozen form and rides some tens of lines over it in its head with its own board. It takes the best one. It knows
// nothing of the flow solver and nothing that a surfer on the board does not see.

class surfer_brain
{
public:
    enum act {WAITING, PADDLING, STANDING_UP, RIDING, RESTING};
    enum end {NONE, MISSED, WASHED, CAUGHT, DIVED, FELL, LOST, FADED, ASHORE, RODE_OUT};
    static const char* endname(int e);

    struct ride
    {
        int end = NONE;
        double t0 = 0.0, t1 = 0.0;                 // take-off (paddling starts), end
        double ts = 0.0;                           // standing since
        double x0 = 0.0, y0 = 0.0, x1 = 0.0, y1 = 0.0;    // where it stood up, where it ended
        double way = 0.0;                          // over the ground, standing [m]
        double along = 0.0;                        // along the crest [m]
        double vmax = 0.0;                         // over the ground [m/s]
        double vsum = 0.0, tsum = 0.0;             // mean speed
        double H = 0.0;                            // height of the wave at the take-off
        double slope = 0.0;                        // steepest face ridden
        double pocket = 0.0;                       // time within 4 m of the broken water [s]
        double load = 0.0;                         // largest load / weight
        int turns = 0;                             // changes from rail to rail beyond 20 deg
        int dir = 0;                               // +1 to the right of the travel direction seen from above, -1 to the left
    };

    // who
    std::string name;
    double skill = 5.0;                            // 1 beginner .. 8 professional (scale of Hutt et al. 2001)
    int side = 0;                                  // -1 / +1 only this way, 0 the better one
    double hx = 0.0, hy = 0.0;                     // where it waits
    double Lboard = 0.0;                           // length of the board [m], 0: by the skill
    double Hmin = 0.4;                             // waves lower than this pass
    void setup(double skill);

    // from the frame told to the frame tnew of the wave
    void advance(const surfer_wave &W);

    surfer_board board;
    int state() const {return st;}
    std::vector<ride> rides;                       // finished ones
    ride now;
    double margin[2] = {1.0e3,1.0e3};              // distance along the crest to the broken water, left (0) and right (1) of n
    double closing[2] = {0.0,0.0};                 // how fast it comes closer over the ground [m/s]
    surfer_wave::view V;
    int lines = 0;                                 // lines ridden in the head in the last decision
    double hdown = 1.0;                            // height in the face, 0 trough .. 1 crest

private:
    struct line {int s1 = 1, s2 = 1; double w1 = 0.0, w2 = 0.0;};   // side and speed relative to the crest, now and then
    void sit(const surfer_wave &W, double t);
    double decide(const surfer_wave &W, double t, double up);    // up: seconds until it stands; how good the best line is
    void see(const surfer_wave &W, double t);
    double dream(const surfer_wave &W, const line &l, double up) const;
    surfer_board::control steer(const surfer_board &b, int s, double w, const surfer_wave::view &v) const;
    void finish(int e, double t);

    int st = WAITING;
    double react = 0.2, tpop = 1.0, vland = 2.0, horizon = 2.0, tfirst = 0.6, back = 0.1, angle = 0.0;
    int nphase = 2;
    double tnext = -1.0, tstate = 0.0;
    double tbrk = 0.0, tbog = 0.0, tover = 0.0;
    int railside = 0;
    line cur;
    struct order {double t; line l;};
    std::vector<order> todo;
    struct seen {double t, e[2]; bool ok[2];};
    std::vector<seen> memo;
    double Tx = 0.0, Ty = 1.0;
    bool placed = false, go = true;
};

#endif
