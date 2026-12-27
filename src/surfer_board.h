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

#ifndef SURFER_BOARD_H_
#define SURFER_BOARD_H_

#include"surfer_wave.h"
#include<vector>

// A rider on a board on a moving water surface. The board stays on the surface as long as the water has to push:
//     N/m = (g + k) cos(slope),  k = z_tt + 2 v.grad z_t + v.grad grad z.v     (else it flies)
// and the pressure of the water acts along the normal of the surface, for the floating and for the planing board. What
// drives the board down the face is this normal force. Against it act the drag of a planing plate with the wetted length
// that carries the load (Savitsky 1964) at the trim the rider stands for, friction, the fins, and the air. The rail and
// the fins give the side force of a lean: S = N tan(lean).

class surfer_board
{
public:
    enum pose {PRONE, POPUP, STANDING};

    // the board and the rider
    double m = 78.0;            // rider and board [kg]
    double Lb = 1.90;           // board length [m]
    double B = 0.42;            // wetted beam when planing [m]
    double Af = 0.029;          // fins [m2]
    double CdA = 0.45;          // rider in the air [m2]
    double rho = 1025.0, g = 9.81;
    // the skill of the rider
    double leanmax = 0.9;       // [rad]
    double leanpop = 0.0;       // while standing up [rad]
    double rollrate = 3.0;      // [rad/s]
    double loadmax = 3.0;       // the legs carry loadmax * weight
    double dtrim = 0.0;         // stands off the best trim [rad]
    double power = 150.0;       // of paddling, at the board [W]
    double pump = 0.0;          // of the legs that pump for speed, standing, at the board [W]
    double legs = 0.12;         // the legs smooth the load over this time [s]

    // state
    double x = 0.0, y = 0.0, z = 0.0;
    double vx = 0.0, vy = 0.0, vz = 0.0;
    double lean = 0.0;          // positive: turns to the left (counter-clockwise from above)
    double nload = 1.0;         // N/(m g), smoothed
    bool air = false;
    double vfall = 0.0;         // speed into the water at the last landing [m/s]
    pose pos = PRONE;

    // the last step
    double Vr = 0.0;            // speed through the water
    double drag = 0.0, side = 0.0, normal = 0.0, wetted = 0.0, trim = 0.0;
    double dive = 0.0;          // the water ahead of the nose above the rocker and the trim [m] (> 0: the nose dives)

    struct control
    {
        double lean = 0.0;      // wanted lean [rad]
        double stall = 0.0;     // extra trim, weight on the tail [rad]
        double paddle = 0.0;    // 0..1
        double pump = 0.0;      // 0..1
        double px = 1.0, py = 0.0;   // direction of the paddling board
    };

    void setup();               // the table of the planing drag
    void put(const surfer_wave::point &p, double xs, double ys);    // floats with the water
    void step(const surfer_wave::point &p, const control &c, double h);
    void land(const surfer_wave::point &p);                         // after a step in the air: on the water again?

    // drag of the planing board with the lift Lift [N] at the speed V [m/s]; the best trim plus extra [rad]
    double planing_drag(double V, double Lift, double extra, double *lam = nullptr, double *tau = nullptr) const;
    // Savitsky: lift coefficient of a flat plate, trim in deg, mean wetted length/beam, speed coefficient V/sqrt(g b)
    static double savitsky_CL(double taudeg, double lam, double Cv);
    double board_drag(double V, double Lift, double extra, double *lam, double *tau) const;    // displacement or planing

private:
    double plate(double V, double Lift, double tau, double &lam) const;   // drag at a trim, > 1e8: not carried
    static const int NV = 48, NL = 40;
    double Vmin = 1.0, Vmax = 20.0, Lmin = 200.0, Lmax = 6000.0;
    std::vector<float> tD,tT,tW;
};

#endif
