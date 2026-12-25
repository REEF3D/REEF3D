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

#ifndef HUMAN_MOTOR_H_
#define HUMAN_MOTOR_H_

//  The motor control of a person (Z 50): from what the brain wants (stand, walk with a velocity, swim, get up) to
//  joint torques.  No force from outside: everything goes through the muscles, the soles and the water.
//
//  Balance: the extrapolated centre of mass (the capture point, Hof 2005), xi = x + v/w + e, w^2 = N/(m z), with the
//  weight N left by the buoyancy, the mass m with the added mass, and e the shift by the push of the water, (moment
//  about the centre of mass + force times its height)/N: what the person feels in the legs, through the time of the
//  senses.  So a person leans into a current by itself.  The centre of pressure under the soles steers xi (ankles), the
//  trunk is held upright (hips), and when xi leaves the feet the person steps under it.
//  Walking: each step lands the foot at xi minus the offset of the wanted velocity (Englsberger et al. 2015, Khadiv et
//  al. 2016); the swing leg follows by its joints against the drag of the water.
//  The stance legs carry the force on the ground by the transposed Jacobian, all joints the weight, the buoyancy and
//  the drag of what they hold.
//  The feet follow the slope of the ground, the pelvis sinks for a step down, steep ground is walked slower.
//  Falling: arms out, knees soft.  Getting up: the legs under the body, then straight; hands and knees on the ground are
//  not resolved, they are a support force and moment on pelvis and chest, limited to parts of the weight left by the
//  buoyancy (Uz, Uh, Ut, Uc: chosen, not measured), so that a strong current keeps a person down.
//  Swimming: breaststroke with the head up, the thrust is that of the hands, arms, legs and feet on the water.

#include"human_body.h"
#include<functional>

class human_motor
{
public:
    typedef Eigen::Vector3d vec;
    typedef Eigen::Vector2d vec2;
    typedef Eigen::Matrix3d mat;

    enum modes {STAND, WALK, FALL, DOWN, GETUP, SWIM, FLOAT};

    void setup(human_body*, const std::function<double(double,double)> &ground);
    void place(double heading);

    // what the brain wants: the velocity over the ground (standing: 0), the direction of the body, swimming
    vec2 vwant = vec2::Zero();
    double hwant = 0.0;
    bool swim = false, rise = true;

    // before every sub-step
    void control(double h);

    int mode() const {return mode_;}
    void force(int m) {set_mode(m);}               // (tests)
    double since() const {return t_-tmode_;}        // time in the mode
    int falls() const {return falls_;}
    int steps() const {return nstep_;}
    double head() const {return head_;}             // the heading the body follows

    // what the person feels: the push of the water, the weight on the feet, the balance left (the distance of xi from
    // the edge of the feet, negative: a step is needed)
    vec Fwf; double Nf, margin, lean;
    vec2 xi;

    void pack(std::vector<double>&) const;
    void unpack(const double*&);

    // parameters of the gait and of the stroke
    // the gait, for a leg of 0.93 m and 75 kg (scaled with the leg, the mass and the height):
    //  T0 step time at 1.3 m/s [s], Trec to recover the balance; width of the steps, clear: clearance of the foot [m]; kxi gain
    //  on xi [1/s]; ds double support [s]; land: the foot is there at this part of the step; dymin least distance of the feet at
    //  the side [m]; fwd least forward step; tlo, thi limits of the time to go; kt, dt trunk upright; ks swing leg; kz, dz height;
    //  tz moment about the vertical [m]; sw, hip: shares of the swing leg and of the hips; tfoot time of the foot target [s];
    //  acc inertia of the swing leg; rate of turning [rad/s], lead: the heading ahead of the pelvis [rad]; wy counter-rotation
    //  of the trunk; amax [m/s2]; out, tout: xi on the outer side of the stance foot; alat sideways acceleration in a turn
    //  [m/s2]; Lmax longest step (leg lengths); tsense time of the senses [s].
    // Found by an evolution strategy (CMA-ES) on random walks of random bodies: speeds of 0.3-1.5 m/s, turns, dry and in water
    // up to half the height, currents from every side, pushes
    struct gait {double T0 = 0.5067, width = 0.2487, clear = 0.06721, kxi = 1.074, ds = 0.02, land = 0.848, dymin = 0.05, fwd = 0.02545, tlo = 0.99, thi =
            1.541, kt = 796, dt = 100.2, ks = 1223, kz = 4528, dz = 568, tz = 0.01548, sw = 0.2316, hip = 19.21, tfoot = 0.01022,
            acc = 0.8199, Trec = 0.75, rate = 0.7, lead = 0.2998, wy = 1.909, amax = 0.9725, out = 0.00898, tout = 0.5669, alat
            = 1.205, Lmax = 0.95, tsense = 0.12;} G;
    // a movement as a sequence of poses, the same on both sides of the body: the shoulder (flexion, abduction, rotation),
    // the elbow, the hip (flexion, abduction, rotation), the knee, the ankle, the trunk and the neck (flexion)
    static const int NQ = 11, NK = 7;
    struct script {int n; double t[NK]; double q[NK][NQ]; double kp;};
    static script swimming;                         // one stroke, t the phases
    // the stroke: its frequency [Hz], turning (the arms), rolling (the arms), the inclination of the trunk (hips, shoulders, trunk);
    // with the poses of the stroke found by CMA-ES for speed and the mouth above the water, from lying, upright and leaning back
    struct stroke_ {double f = 0.695, turn = 0.794, roll = 0.534, pitch[3] = {1.231,-0.092,0.087};} K;
    // getting up: the most that hands and knees carry, as parts of the weight left by the buoyancy: upwards, sideways, the
    // moment over the height of the body, the hands under the chest
    double Uz = 0.6, Uh = 0.20, Ut = 0.10, Uc = 0.40;
    double phase() const {return sph_;}

private:
    human_body *b = nullptr;
    std::function<double(double,double)> zg;

    void set_mode(int);
    void senses(double h);
    void balance(double h);
    void swing(double h, int side, const vec *x, const double *pitch, double yaw, const mat &Rg);
    mat ground(double x, double y) const;           // the turn from the level to the ground there
    bool legik(int side, const vec &sole, const mat &Rf, double *q) const;
    void upper(double h);
    void feedforward(double h, const vec *F, const vec *p, const double *Tz, const bool *st);
    void start_step(int side);
    void fall(double h);
    void down(double h);
    void getup(double h);
    void support(double part, double zp, double pitch);
    void stroke(double h);
    void play(const script&, double t, bool cyclic, double h, double sr, double sl, const double *add = nullptr);
    void pose(int k, double q, double kp, double h, double rate);
    void leg(int side, double hp, double hr, double hy, double kn, double ap, double ar, double kp, double h, double rate);
    void arm(int side, double sp, double sr, double sy, double el, double kp, double h, double rate);

    int mode_ = STAND, falls_ = 0, nstep_ = 0;
    double t_ = 0.0, tmode_ = 0.0, trise_ = -10.0;

    // feet
    int stance_ = 0;                                // the foot that carries (0 right, 1 left)
    bool step_ = false;                             // a step is under way
    double ts_ = 0.0, T_ = 0.56;
    vec from_, to_;
    double tacc_[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
    vec2 tgf_ = vec2::Zero(), vcmd_ = vec2::Zero();  // the foot target, the velocity followed
    double head_ = 0.0;                             // the heading of the body now followed
    double zref_ = 0.0;
    int settle_ = 0;
    double tshift_ = 0.0;                           // time of the weight shift before the first step
    double sph_ = 0.0;                              // phase of the stroke, or the stage of getting up
    int stage_ = 0;
    double tstage_ = 0.0;
    human_body::vecJ qtl_;                          // targets of the last sub-step
    human_body::vecJ Ff_;                           // joint torques of the water, through the senses
};

#endif
