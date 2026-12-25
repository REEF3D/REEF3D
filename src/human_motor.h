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
//  Walking: the weight goes over from the foot behind to the one ahead in a double support, the foot behind rolls off over
//  its toes, the calf pushes; the swing leg follows by its joints against the drag of the water, the heel lands first.
//  Each step lands the foot at xi minus the offset of the wanted velocity (Englsberger et al. 2015, Khadiv et al. 2016),
//  with the way of the centre of pressure in the double support.  Two gaits, blended: the natural one, and a careful one of
//  short quick steps where the water takes the weight or pushes, on steep ground, and for a while after the balance was off.
//  The stance legs carry the force on the ground by the transposed Jacobian, all joints the weight, the buoyancy and
//  the drag of what they hold.
//  The feet follow the slope of the ground, the pelvis sinks towards the landing, steep ground is walked slower.  A foot that
//  touches the ground on its way goes on, higher; a balance lost backward is caught by a step back.
//  Running: human_run.cpp.
//  Bracing against the water: one foot ahead of the other.
//  Falling: the arms fly out, then the hands go to the ground on the side of the fall, the legs give way.  Getting up: the legs under the body, then straight; hands and knees on the ground are
//  not resolved, they are a support force and moment on pelvis and chest, limited to parts of the weight left by the
//  buoyancy (Uz, Uh, Ut, Uc: chosen, not measured), so that a strong current keeps a person down.
//  Swimming: breaststroke with the head up, the thrust is that of the hands, arms, legs and feet on the water.

#include"human_body.h"
#include"human_gait.h"
#include<functional>

class human_motor
{
public:
    typedef Eigen::Vector3d vec;
    typedef Eigen::Vector2d vec2;
    typedef Eigen::Matrix3d mat;

    enum modes {STAND, WALK, FALL, DOWN, GETUP, SWIM, FLOAT, RUN};

    void setup(human_body*, const std::function<double(double,double)> &ground);
    void place(double heading);

    // what the brain wants: the velocity over the ground (standing: 0), the direction of the body, swimming
    vec2 vwant = vec2::Zero();
    double hwant = 0.0;
    bool swim = false, rise = true;
    double brace = 0.0;                             // 1: the water pushes, or a wave comes: the feet one ahead of the other, the knees bent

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
    //  T0 step time at 1.3 m/s [s] (~ speed^-texp), Trec to recover the balance; ds double support (part of the step); width of the
    //  steps, clear: clearance of the foot [m]; kxi gain on xi [1/s]; dymin least distance of the feet at the side [m]; fwd least
    //  forward step; tlo, thi limits of the time to go; kt, dt trunk upright; ks swing leg; kz, dz height; tz moment about the
    //  vertical [m]; sw, hip: shares of the swing leg and of the hips; tfoot time of the foot target [s]; acc inertia of the swing
    //  leg; rate of turning [rad/s], lead: the heading ahead of the pelvis [rad]; wy counter-rotation of the trunk; amax [m/s2];
    //  out, tout: xi on the outer side of the stance foot; alat sideways acceleration in a turn [m/s2]; Lmax longest step (leg
    //  lengths); tsense time of the senses [s]; ext: the standing leg against its length; toe, heel: pitch of the foot in the
    //  swing and at the landing [rad]; rise: of the heel in the late stance (heights); arm: swing; push, give: calf and knee of
    //  the foot behind; roll: its centre of pressure towards the toes (half soles).
    // Found by an evolution strategy (CMA-ES): the natural gait for the joint angles, cadence, double support and ground force of
    // normal walking and few falls on random walks (turns, slopes, water, pushes), the careful one for few falls in water; the
    // recovery (Soff, Slat, Vfy, Msy, cross, out, tout, hip, Lmax) for few falls after pushes from all sides while walking
    struct gait {double T0 = 0.475, width = 0.1954, clear = 0.047, kxi = 0.6091, ds = 0.2, dymin = 0.02, fwd = 0.1032,
            tlo = 0.9035, thi = 1, kt = 1418, dt = 152.5, ks = 1715, kz = 9656, dz = 224.3, tz = 0.002, sw = 1.006,
            hip = 13.28, tfoot = 0.0186, acc = 1.255, Trec = 0.7104, rate = 0.6098, lead = 0.1474, wy = 1.654,
            amax = 0.8777, out = 0.0683, tout = 0.174, alat = 1.096, Lmax = 1.11, tsense = 0.12, texp = 0.1179,
            ext = 0.9973, toe = 0.36, heel = 0.4692, rise = 0.01, arm = 0.8, push = 2, give = 1.969, roll = 0.7206;} N;
    // the careful one, of short steps: where the water takes the weight or pushes
    gait W = {0.42, 0.2323, 0.06788, 1.461, 0.02, 0.04703, 0.07992, 0.9941, 1.53, 785.3, 113.1, 1223, 4528, 568, 0.007546, 0.4073, 22.07, 0.03118, 0.6827,
              0.7869, 0.7258, 0.2051, 2.034, 0.5715, 0.0002, 0.706, 1.099, 1.11, 0.12, 0.1258, 0.9865, 0.37, 0.153, 0.001041, 0.8001, 0.05001, 0, 0};
    // the measured walk (human_gait)
    gait P = {0.475, 0.126, 0.047, 1.807, 0.2, 0.02, 0.1032, 0.986, 0.8286, 979.1, 261.7, 1612, 9656, 224.3, 0.002, 0.8337, 22.71, 0.02054, 1.247, 0.7104, 0.6098, 0.1474, 1.654, 0.5951, 0.1429, 0.08383, 1.096, 1.11, 0.12, 0.1179, 0.9973, 0.36, 0.4692, 0.01, 0.8, 2, 1.969, 0.7206};
    gait G;                                         // the one walked now, between them
    double Soff = 0.55, Slat = 1.51;                // the balance off its course by this [m] starts the recovery; sideways counts more
    double Kv = 0.5, Kvm = 0.12;                    // slower than it wants on dry ground: the step longer [1/s], at most this part of the speed
    double Sk = 0.6, Sr = 0.5;                      // the pelvis sinks towards the landing: by this part, from this part of the step on
    double Scf = 0.25, Trp = 0.05;                  // a foot that touches the ground farther from its place than this [m] goes on, so much higher [m]
    double Bck = 0.12;                              // the balance so far behind [legs]: a step back
    double Stu = 2.2, Std = 3.2, Stw = 1.5;         // slower on steep ground, per slope above 0.12: uphill, downhill, more on wet ground
    double Skr = 0.6;                               // the pelvis sinks for a step that saves the balance
    double stag = 0.10, Kbr = 0.01;                 // bracing: a foot ahead [heights], the knees bent [legs]
    double Fr = 0.45;                               // the fastest walk, over the root of g times the leg (1.36 m/s for 0.93 m)
    double Vfy = 4.7, Msy = 0.057;                  // a push late in the step: the foot goes on to its new place at the side at this speed
                                                    // [m/s], when it is farther than this [m]
    double Tzt = 0.015, Tza = 0.25;                 // turned away from the heading by more than this [rad]: the moment about the vertical [m]
    double cross = 0.45;                            // a step across the leg that stands, at most [m], after a push to the outer side
    double careful = 0.2;                           // the least part of the careful gait (0 to 1)
    // a movement as a sequence of poses, the same on both sides of the body: the shoulder (flexion, abduction, rotation),
    // the elbow, the hip (flexion, abduction, rotation), the knee, the ankle, the trunk and the neck (flexion)
    static const int NQ = 11, NK = 7;
    struct script {int n; double t[NK]; double q[NK][NQ]; double kp;};
    static script swimming;                         // one stroke, t the phases
    // the stroke: its frequency [Hz], turning (the arms), rolling (the arms), the inclination of the trunk (hips, shoulders, trunk);
    // with the poses of the stroke found by CMA-ES for speed and the mouth above the water, from lying, upright and leaning back
    struct stroke_ {double f = 0.695, turn = 0.794, roll = 0.534, pitch[3] = {1.231,-0.092,0.087};} K;
    // getting up: the most that hands and knees carry, as parts of the weight left by the buoyancy: upwards,
    // sideways (a friction coefficient of 0.5 under them), the moment over the height of the body, the hands under the chest
    double Uz = 0.6, Uh = 0.30, Ut = 0.15, Uc = 0.40;
    // afloat and upright: the moment of the sculling arms [Nm] at 75 kg and 1.75 m
    double Us = 60.0;
    // off the ground after [s] without load, or the balance farther than [legs]; standing again when so upright and with
    // this part of the weight on the feet; getting up with the hips lower than [legs] in water lower than [heights], given
    // up in water higher than [heights]; so much faster in water
    struct afloat_ {double off = 0.28, reach = 1.2, up = 0.92, load = 0.10, low = 0.89, stand = 0.44, lift = 0.65, fast = 1.8,
    // still inclined after [s]: the knees drawn up to the hip and knee angles, until so upright (over a band); then from the
    // squat onto the feet when so upright in water lower than [heights]
        tuck = 0.43, tup = 0.95, tband = 0.164, thip = 1.86, tknee = 0.94, squat = 0.70, deep = 0.595;} aft;
    // running: from the wanted speed vrun on (for a leg of 0.93 m), at most vmax, back to a walk below vwalk (found by CMA-ES for the speed, the
    // cadence, the landing and few falls on runs with turns, slopes and pushes); ts, tf the time on the
    // ground (at 3 m/s, ~ speed^-tx) and in the air; kv: the foot farther ahead per speed too much [s]; z0 height at the landing
    // (legs), kz: its control; c0, c1 the way of the centre of pressure (half soles); wide: the feet beside the middle [m]
    struct runner {double vrun = 1.8, vwalk = 1.354, vmax = 2.6, ts = 0.2734, tf = 0.09767, tx = 0.1056, kv = 0.09745, z0 = 0.9759, kz = 3.412,
            dz = 5.288, fmax = 3.2, kt = 1656, dt = 175.9, tmax = 165.7, sw = 0, c0 = 0.1446, c1 = 0.8276, wide = 0.07218,
            clear = 0.1704, fold = 0.6382, lean = 0.1563, arm = 0.6, rate = 1.231, alat = 1.751, acc = 0.8004, dec = 1.023, ki = 0.123, xi = 0.1899, xa = 0.1636, xb = 0.1569;} R;
    double phase() const {return sph_;}
    // the measured walk (human_gait), its control found by CMA-ES for the measured angles, cadence and time on the ground, a
    // steady body, and few falls on random walks with turns, slopes, pushes and stops:
    //  Ncf: gone when the careful gait is so much [0 to 1] beyond its least part; Nv0, Nv1: from this speed on, over this band
    //  [m/s]; Nso, Nsd: gone for a while [s] when the balance is off its course by this [m]
    //  Ntt, Nds: the time of the step and of the double support against the measured ones; Npc, Npe, Nct, Nt0, Nt1: the centre of
    //  pressure from the heel to the ball [half soles], forced to where the foot touches as it tilts [rad]; Nph: where the
    //  standing leg is in its cycle, by the place of the hip
    //  Nhh, Nzd, Naz: the height of the hip as measured, lower [legs], its acceleration known in advance; Nkz, Ndz: its control;
    //  Nka, Nkk: stiffness of ankle and knee of the legs that carry [Nm], Nbe, Nbk: of the leg behind, more; Nsk: of the pelvis
    //  that sinks towards the landing; Nyw, Nli: turning and tilting of the pelvis; Nsh, Nel: swing of shoulder and elbow [rad]
    //  Nsw: the way of the swinging foot as measured; Nge, Nzm, Ncl, Nld: its timing, its height, the clearance and the landing
    //  [m]; Nto: the toes outwards [rad]
    //  Nbr: slowing down [m/s2]; in a turn: Nts, Ntm the speed kept, Nro [rad/s] and Nal [m/s2] the rate, Nle [rad] the heading
    //  ahead of the pelvis, Nzt [m] and Nza [rad] the moment about the vertical (as tz and Tza)
    double Ncf = 0.549, Ntt = 0.9689, Nds = 1.103, Npc = 0.07636, Npe = 0.9379, Nzd = -0.004472, Naz = 1.091, Nsk = 0.7772, Nyw = 0.3984, Nli = -0.3898, Nka = 668.6, Nkk = 228.3, Nbe = 1.15,
           Nsh = 0.24, Nel = 0.16, Ncl = 0.007742, Nv0 = 0.35, Nv1 = 0.35, Nsw = 1.0, Nhh = 1.0, Nso = 0.45, Nto = 0.12, Nge = 0.9642, Nzm = -0.003181, Nbk = 1.071, Nph = 0.922, Nt0 = -0.02243, Nt1 = 0.06417, Nld = 0.008765, Nct = 1.0, Nkz = 5613, Ndz = 598.5, Nbr = 0.6058, Nts = 0.4805, Ntm = 0.4939, Nro = 1.81, Nal = 1.58, Nle = 0.2755, Nzt = 0.02817, Nza = 0.09121, Nsd = 2.0, Nw0 = 0.03, Nw1 = 0.09, Ng0 = 0.05, Ng1 = 0.09;

private:
    human_body *b = nullptr;
    std::function<double(double,double)> zg;

    void set_mode(int);
    void senses(double h);
    void balance(double h);
    void start_run();
    void run(double h);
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
    void lifted(double h);
    double waterdepth() const;                      // at the hips
    void play(const script&, double t, bool cyclic, double h, double sr, double sl, const double *add = nullptr);
    void pose(int k, double q, double kp, double h, double rate);
    void leg(int side, double hp, double hr, double hy, double kn, double ap, double ar, double kp, double h, double rate);
    void arm(int side, double sp, double sr, double sy, double el, double kp, double h, double rate);

    int mode_ = STAND, falls_ = 0, nstep_ = 0;
    double t_ = 0.0, tmode_ = 0.0, trise_ = -10.0;

    // feet
    int stance_ = 0;                                // the foot that carries (0 right, 1 left)
    bool step_ = false;                             // a step is under way
    double ts_ = 0.0, T_ = 0.56, Tst_ = 0.56;
    vec from_, to_;
    double tacc_[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
    vec2 tgf_ = vec2::Zero(), vcmd_ = vec2::Zero();  // the foot target, the velocity followed
    double head_ = 0.0;                             // the heading of the body now followed
    double zref_ = 0.0;
    bool fly_ = false;                              // running: in the air
    double trun_ = 0.0, vtd_ = 0.0, ztd_ = 0.0;     // since the start of the run; speed upwards and height at the landing
    vec lift_[2] = {vec::Zero(),vec::Zero()}; double toff2_[2] = {0.0,0.0}, pit_[2] = {0.0,0.0};    // where, since when and how a foot left the ground
    int settle_ = 0;
    double ds_ = 0.02, pitch0_ = 0.0, yaw0_ = 0.0;     // the double support of the step; the foot behind: its pitch and yaw
    double off_ = 0.0;                              // how far the balance was off its course lately
    double toff_ = 0.0;                             // how long the feet have carried nothing (afloat: something)
    double trip_ = 0.0;                             // the foot has touched the ground on its way
    double br_ = 0.0; bool place_ = false;
    double vavg_ = 0.0, vint_ = 0.0;                // the speed over the last step, the correction of the step for it
    human_gait gt;                                  // the measured walk at the speed now
    double nat_ = 0.0, natv_ = 0.0;                 // its share; the part that depends on the speed
    double level_ = 1.0;                            // on level ground, in shallow water at most
    double offn_ = 0.0;                             // pushed: without it for a while
    double yw_ = 0.0, phs_ = 0.0;                   // the turn of the pelvis; where in the cycle the standing leg is
    double own_[3] = {1.0,1.0,0.0};                 // the person's own way: swing of the arms, of the elbows, the toes outwards [rad]
    double cf_ = 0.0;                               // how careful the person walks now
    double tshift_ = 0.0;                           // time of the weight shift before the first step
    double sph_ = 0.0;                              // phase of the stroke, or the stage of getting up
    int stage_ = 0;                                 // 1: has fallen and not stood since
    double tstage_ = 0.0;
    human_body::vecJ qtl_;                          // targets of the last sub-step
    human_body::vecJ Ff_;                           // joint torques of the water, through the senses
};

#endif
