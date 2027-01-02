/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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


#ifndef CAR_BODY_H_
#define CAR_BODY_H_

//  A car in the flood (Z 50, "car" in human.dat): one rigid body on four sprung wheels.
//
//  Weight and springs: the wheels carry the car on springs and dampers; the tyres hold it with Coulomb friction, all
//  four locked (parked, as in the flume tests), or rolling (driven).  The hull touches the ground, walls, other cars and
//  people at the points of its outline.
//
//  Buoyancy: the water stands at the level of the surroundings under and around the car.  What displaces it: a real car
//  is tight at the floor of the cabin and of the boot only; the engine bay and the wheel houses fill at once, the cabin
//  slowly through the doors (leak), the boot more slowly; seats, doors and linings go on displacing water.  A model car as in most flume tests is one tight box from the floor on (sealed).
//
//  The push of the water comes from outside (car_flow): in the two-way coupled flow the momentum that the water loses
//  where the car stands; else from a drag coefficient.  The inertia of the water in front of and around the car is in
//  that force one step late: the mass Cf takes it into the step, and what it adds is given back (update).
//
//  Axes: x forward, y left, z up; the reference point is on the road below the middle of the car.  Independent of the
//  grid and of the solver, as human_body (unit test Regression/unit/car_test.cpp).

#include"human_map.h"
#include<vector>
#include<string>
#include<Eigen/Dense>

class car_body
{
public:
    typedef Eigen::Vector3d vec;
    typedef Eigen::Matrix3d mat;
    typedef Eigen::Matrix<double,6,1> vec6;
    typedef Eigen::Matrix<double,6,6> mat6;

    enum types {SMALL, SEDAN, SUV, VAN, NTYPE};
    enum zones {ENGINE, CABIN, BOOT, WHEELS, NZONE};

    // the measures [m, kg]: length, width, height, the clearance under the floor, the wheels, the bonnet, the waist line
    double L, B, H, M, gc, base, track, rw, tw, front, hood, waist, xh, xs, xr, xb;
    double cgx, cgz;                                // the centre of mass
    int type = SEDAN;
    bool sealed = false;                            // one tight box (model cars)
    double mu = 0.5;                                // tyres on a wet road
    double leak = 0.008;                            // the gaps of the doors and the floor [m2], in the boot a tenth
    double share = 0.0;                             // of the weight on the front wheels (0: of the type)
    double seat[4] = {0.0,0.0,0.0,0.0};             // who sits in it [kg]: front right, front left, rear right, rear left
    double door[4] = {0.0,0.0,0.0,0.0};             // how far the doors are open [rad], in the same order
    double window[4] = {0.0,0.0,0.0,0.0};           // 1: open
    double cd = 1.3;                                // drag coefficient, where the flow does not see the car

    static const char* name(int t);
    void setup(int type_, double L_, double B_, double H_, double M_, double gc_, bool sealed_, double rho_, double g_);
    void place(double x, double y, double heading, const human_map&);

    // state: the centre of mass, the rotation, the velocities (world axes)
    vec com, v, om;
    Eigen::Quaterniond quat;
    mat R;
    double in[NZONE] = {0.0,0.0,0.0,0.0};          // the water inside [m3]

    // the water of the surroundings: the level above the road under the car as a plane, and its velocity
    struct water {bool wet = false; double z0 = -1.0e20, sx = 0.0, sy = 0.0; vec u = vec::Zero();} w;
    double level(double x, double y) const {return w.z0 + w.sx*(x-com(0)) + w.sy*(y-com(1));}

    // the push of the water on the car: force and moment about the centre of mass, the mass and the yaw inertia of the
    // water that moves with it (car_flow); measured: false: from the drag coefficient
    bool measured = false;
    vec Fm = vec::Zero(), Tm = vec::Zero();
    double Cm = 0.0, Cz = 0.0;
    double Kd = 0.0;                                // how much of it goes as the car gives way [N s/m]

    // the wheels: locked, or rolling with a wanted speed at the rim, up to the force fdrive; steering angle of the front ones
    bool locked = true;
    double vdrive = 0.0, fdrive = 0.0, steer = 0.0;

    struct hit {vec x, n; double phi, mu, k, d; int a, b, id; bool wheel; vec t1, t2; double lim1, v1; double lam[3];};
    // the state for checkpoints
    void pack(std::vector<double>&) const;
    void unpack(const double*&);

    vec world(const vec &xr_) const {return com + R*(xr_-cg);}      // of a point in the reference axes
    vec local(const vec &x) const {return cg + R.transpose()*(x-com);}
    vec vel(const vec &x) const {return v + om.cross(x-com);}
    double heading() const {return std::atan2(R(1,0),R(0,0));}
    vec cg;

    // the outline: the height of the top at x (y: rounded edges not regarded), and whether a point is inside (with wheels)
    double top(double x) const;
    bool inside(const vec &xl) const;
    // the box of a car against a point: the signed distance (negative inside), the normal, in the reference axes
    bool near(const vec &xl, double r, double &d, vec &n, bool &roof) const;
    double radius() const {return 0.5*std::hypot(L,B);}

    // one step of the cars together (contacts among them): h the sub-step
    static void step(std::vector<car_body*>&, const human_map&, double h);
    // before and after the sub-steps of a time step
    void begin();
    void finish(double dt);

    // of the last step
    vec Fb = vec::Zero(), Fd = vec::Zero(), Fwheels = vec::Zero();
    double load[4] = {0.0,0.0,0.0,0.0};             // of the wheels [N]: front right, front left, rear right, rear left
    double cabin() const;                           // the level of the water in the cabin above its floor [m]
    vec sit(int k) const;                           // the hip of a person on the seat k (reference axes)
    double door0, door1, door2;                     // the edges of the doors: front, between, rear
    double depth = 0.0, slid = 0.0;                 // water above the road; how far it was moved
    double roll[4] = {0.0,0.0,0.0,0.0};             // the angle of the wheels (output)
    double sub = 0.0;                               // displaced volume [m3]
    vec Fp = vec::Zero(), Tp = vec::Zero();         // people that push (mean force of the last step)
    double bump = 0.0;                              // the largest force of a contact of the hull in the step [N]

    vec wheel(int k) const {return vec(k<2 ? front : front-base,(k%2==0 ? -0.5 : 0.5)*track,0.0);}

private:
    struct column {double x, y, a, z0, z1, f; int zone;};
    std::vector<column> col;
    std::vector<vec> pts;                           // the outline
    double zarea[NZONE], zfloor[NZONE];
    mat I0;                                         // about the centre of mass, body axes
    double rho = 1000.0, g = 9.81, kw = 0.0, dw = 0.0, sag = 0.0;
    vec dvp = vec::Zero(); double dwp = 0.0;        // the acceleration of the last step
    vec v0_, om0_;
    std::vector<double> lam_;                       // the contact forces as a start of the next sub-step
    // work of a sub-step
    mat6 A; Eigen::LLT<mat6> llt; vec6 vn; vec6 cv;
    void assemble(double h);
};

#endif
