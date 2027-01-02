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
//  On a slope the whole of it goes along the ground: the balance, the height of the hips, the way of the foot; so the measured walk
//  (human_gait) holds on level ground, uphill and down, and in shallow water; it fades out at the knees.
//  The trunk and the head are turned and inclined against the way, not against the pelvis: the shoulders turn a little against the
//  hips, the eyes stay level, the arms swing against the legs, as measured on people.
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
    double fit = 1.0;                               // the strength of the person: below 0.85 nobody runs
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
    //  leg; rate of turning [rad/s], lead: the heading ahead of the pelvis [rad]; amax [m/s2];
    //  out, tout: xi on the outer side of the stance foot; alat sideways acceleration in a turn [m/s2]; Lmax longest step (leg
    //  lengths); tsense time of the senses [s]; ext: the standing leg against its length; toe, heel: pitch of the foot in the
    //  swing and at the landing [rad]; rise: of the heel in the late stance (heights); push, give: calf and knee of
    //  the foot behind; roll: its centre of pressure towards the toes (half soles).
    // Found by an evolution strategy (CMA-ES): the natural gait for the joint angles, cadence, double support and ground force of
    // normal walking and few falls on random walks (turns, slopes, water, pushes), the careful one for few falls in water; the
    // recovery (Soff, Slat, Vfy, Msy, cross, out, tout, hip, Lmax) for few falls after pushes from all sides while walking
    struct gait {double T0 = 0.475, width = 0.1954, clear = 0.047, kxi = 0.6091, ds = 0.2, dymin = 0.02, fwd = 0.1032,
            tlo = 0.9035, thi = 1, kt = 1418, dt = 152.5, ks = 1715, kz = 9656, dz = 224.3, tz = 0.002, sw = 1.006,
            hip = 13.28, tfoot = 0.0186, acc = 1.255, Trec = 0.7104, rate = 0.6098, lead = 0.1474,
            amax = 0.8777, out = 0.0683, tout = 0.174, alat = 1.096, Lmax = 1.11, tsense = 0.12, texp = 0.1179,
            ext = 0.9973, toe = 0.36, heel = 0.4692, rise = 0.01, push = 2, give = 1.969, roll = 0.7206;} N;
    // the careful one, of short steps: where the water takes the weight or pushes
    gait W = {0.3802, 0.2468, 0.1118, 0.9353, 0.02, 0.04703, 0.07992, 0.9941, 1.53, 414.5, 123.2, 1162, 4821, 574.5, 0.007546, 0.5365, 29.01, 0.02565, 0.7799, 0.7869, 0.7258, 0.2051, 0.617, 0.0002, 0.706, 1.099, 1.11, 0.12, 0.1258, 0.9865, 0.37, 0.153, 0.001041, 0.05001, 0, 0};
    // and the one of who wants to stand: the steps that save the balance in a current
    gait S = {0.42, 0.2323, 0.06788, 1.461, 0.02, 0.04703, 0.07992, 0.9941, 1.53, 785.3, 113.1, 1223, 4528, 568, 0.007546, 0.4073, 22.07, 0.03118, 0.6827,
              0.7869, 0.7258, 0.2051, 0.5715, 0.0002, 0.706, 1.099, 1.11, 0.12, 0.1258, 0.9865, 0.37, 0.153, 0.001041, 0.05001, 0, 0};
    // the measured walk (human_gait)
    gait P = {0.475, 0.1416, 0.047, 1.075, 0.2, 0.02, 0.1032, 0.6368, 0.7716, 908.5, 250.6, 1388, 9656, 224.3, 0.002, 1.203, 21.08, 0.01717, 1.254, 0.7104, 0.6098, 0.1474, 0.5457, 0.3434, 0.113, 1.096, 1.11, 0.12, 0.1179, 0.9973, 0.36, 0.4692, 0.01, 2, 1.969, 0.7206};
    // (the same on slopes and on wet ground: steadier, and less like the measured one)
    gait Q = {0.475, 0.1066, 0.047, 1.112, 0.2, 0.02, 0.1032, 0.992, 0.7288, 753.7, 277.2, 1388, 9656, 224.3, 0.002, 0.8569, 21.08, 0.01972, 1.176, 0.7104, 0.6098, 0.1474, 0.5457, 0.3434, 0.113, 1.096, 1.11, 0.12, 0.1179, 0.9973, 0.36, 0.4692, 0.01, 2, 1.969, 0.7206};
    gait G;                                         // the one walked now, between them
    double Soff = 0.55, Slat = 1.51;                // the balance off its course by this [m] starts the recovery; sideways counts more
    double Kv = 0.5, Kvm = 0.12;                    // slower than it wants on dry ground: the step longer [1/s], at most this part of the speed
    double Sk = 0.6, Sr = 0.5;                      // the pelvis sinks towards the landing: by this part, from this part of the step on
    // kerbs, steps and stairs: v the speed there [m/s]; down: the foot goes level over the edge and down behind it from t0 on over dt
    // (parts of the step), clear [m] above the ground until the heel is past the edge by past [m]; no foot half over an edge: the sole
    // counts as longer by sole [m]; behind the edge by over [m] or, when less than this part of the sole would be over it, in front
    struct edges {double v = 0.98, t0 = 0.843, dt = 0.2, over = 0.15, part = 0.5, sole = -0.014, past = 0.044, clear = 0.098;} Eg;
    double Scf = 0.25, Trp = 0.05;                  // a foot that touches the ground farther from its place than this [m] goes on, so much higher [m]
    double Bck = 0.12;                              // the balance so far behind [legs]: a step back
    double Stu = 2.2, Std = 2, Stw = 1.5;         // slower on steep ground, per slope above 0.12: uphill, downhill, more on wet ground
    double Skr = 0.6;                               // the pelvis sinks for a step that saves the balance
    double Tpush = 0.5;                             // a push that is no water: felt as a steady one over this time [s]
    double Tlv = 0.35;                              // the heading at most so far ahead of the way of the body [rad]
    double Kyw = 0.5;                               // in water slower by this part when it is turned off its way
    double Stb = 1.0;                               // on a slope under water slower from so much gentler slopes on [0 to 1]
    double Cst = 0.45;                              // standing: no step onto a foot farther than this from the balance [legs]
    double Lpd = 0.4;                               // pushed: the heading not farther from the pelvis than this [rad]
    double Ws0 = 0.5, Ws1 = 2.0;                    // the sole that spins on the ground: from this rate on, over this band [rad/s]
    double Rcv = 1.7;                               // pushed on faster than this [m/s]: a few steps of a run
    double stag = 0.10, Kbr = 0.01;                 // bracing: a foot ahead [heights], the knees bent [legs]
    double Fr = 0.45;                               // the fastest walk, over the root of g times the leg (1.36 m/s for 0.93 m)
    double Vfy = 4.7, Msy = 0.057;                  // a push late in the step: the foot goes on to its new place at the side at this speed
                                                    // [m/s], when it is farther than this [m]
    double Vfx = 6.0, Msx = 0.10;                   // the same for the way ahead
    double Lup = 0.06, Lg0 = 0.15, Lg1 = 0.15;      // a foot that lags behind its target by more than Lg0 [m], over the band Lg1, stays so high up [m]
    double Lt = 2.0;                                // (not longer than so many steps)
    double Lh0 = 0.08, Lh1 = 0.1, Lks = 0.8, Lqa = 200.0;   // and its leg, from Lh0 on, over Lh1 [m]: stiffer by this part, faster by this [rad/s2]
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
    // running: from the wanted speed vrun on (for a leg of 0.93 m) and out of a walk of von, in no more water than wet [heights], at most vmax, back to a walk below vwalk
    //  vwalk, vb, vs: back to a walk below this speed, braked to the second one, to a stop below the third; vj: below it the push needs nothing extra
    //  q0, t0: where in the first push it starts from a walk, and how long that is against the others
    //  ts, tf: the time on the ground at 3 m/s (~ speed^-tx, as at vt below it) and in the air (tg: longer with the speed, tfd: shorter down a slope); z0 height at the landing [legs], zd: higher down a slope, z1: lower
    //  as the leg reaches farther ahead, kz: how much of its error a step takes back; kl: how fast it learns what its push lacks; lof, lot, los: less in the air, longer on the ground and slower after a landing too low; dz, pz: the way up and down held to the planned one; sk: the push earlier in the stance
    //  kx, ky: the foot goes to where the next step is the wanted one, from the predicted way of the body, by this part of the error;
    //  xa, xb: a step speeds up and slows down by at most this [m/s]; tsw: the least time for the free leg to come through [s];
    //  back: the foot leaves the ground when it is so far behind [legs];
    //  lag: the speed wanted is at most so far ahead of the one there is [m/s]
    //  kc: the centre of pressure under the standing foot does what is left; c0, c1 its way [half soles] over the part cq of the stance, cx: at most so far off it; tz: the moment about the vertical [m];
    //  ky0, kyl: against the turn of the body [Nm/rad] and its angular momentum [1/s]; ty: more of it from a push to the side ahead of the body and back behind it; wide: the feet beside the middle [m]
    //  fold, foldv: how far the free leg folds against the measured runners, more with the speed; clear: least clearance [m]
    //  kt, dt, tmax: the trunk upright, kd: damping of the standing leg, mw: against the moment of the water; lean [rad at 3 m/s], leans [per slope]; ks, as, qa: stiffness, inertia and most acceleration [rad/s2] of the free leg
    //  ten: the ankle with its tendon, against the strength without movement
    //  rate, alat, acc, dec: turning [rad/s], [m/s2], lead: not away from the way of the body by more than this [rad], ct: the steps to the side for it, bank: the trunk leans into it, speeding up and slowing down; su, sd, sc: slower uphill, downhill, across
    //  ya, ar: turning of the shoulders and swing of the arms against the measured ones; yp, yk: the hips brought back by the trunk, stiffness [Nm/rad]
    struct runner {double vrun = 1.8, von = 1.079, q0 = 0.4648, t0 = 1.375, wet = 0.1, vwalk = 1.354, vb = 1.0, vs = 0.9, vj = 1.2, vmax = 4.5, ts = 0.2431, tf = 0.08569, tfd = 0.0, tg = 0.0362, tx = 0.5552, vt = 2.1, z0 = 0.908, z1 = 0.3072, zd = 0.2, kz = 0.85, kl = 0.3681, lof = 0.5293, lot = 0.1968, los = 0.0182,
            dz = 9.979, pz = 145.3, fmax = 3.4, sk = 0.2707, kx = 0.8444, ky = 0.45, kc = 0.5712, xa = 0.274, xb = 0.5783, tsw = 0.3586, back = 0.5665, lag = 1.02, c0 = -0.106, c1 = 0.7795, cq = 0.2576, cx = 0.1239, tz = 0.03458, ky0 = 101.1, kyl = 6.172, ty = 0.4109, wide = 0.04875, fold = 0.8697, foldv = 0.9711, clear = 0.03875,
            kt = 2600.0, dt = 260.0, tmax = 171.7, mw = 0.8383, sw = 0.8, kd = 0.5904, lean = 0.1157, leans = 0.2, ks = 2637.0, kq = 0.05349, as = 1.051, qa = 400, rate = 2.768, alat = 1.9, lead = 0.2045, ct = 0.5239, bank = 0.234, acc = 1.746, dec = 1.4,
            ki = 0.15, xi = 0.15, ten = 1.2, su = 2.6, sd = 1.334, sc = 0.6607, ya = 0.8823, ar = 1.35, yp = 1.002, yk = 420.0;} R;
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
    //  that sinks towards the landing; Nyw, Nli: turning and tilting of the pelvis
    //  Nsw: the way of the swinging foot as measured; Nge, Nzm, Ncl, Nld: its timing, its height, the clearance and the landing
    //  [m]; Nto: the toes outwards [rad]
    //  Nbr: slowing down [m/s2]; in a turn: Nts, Ntm the speed kept, Nro [rad/s] and Nal [m/s2] the rate, Nle [rad] the heading
    //  ahead of the pelvis, Nzt [m] and Nza [rad] the moment about the vertical (as tz and Tza)
    //  where it holds: Nw0, Nw1: up to this depth of the water, over this band [heights]; Ng0, Ng1: up to this slope, over this band,
    //  uphill counting by Nsu, across by Nsc; Nd0 (downhill), Nd1: from these slopes on the careful gait
    //  Ngk: the balance and the height of the hips along the slope; Nzk: the hips higher [legs per slope], Ncs: the foot higher [m per
    //  slope]; Nrs: uphill the leg stretches as the way of the hips asks
    //  Nfm: the turning held by the friction under the sole, at most this times the load [m]; Nyd [Nms/rad]; in water a wanted turn goes
    //  on at Nyt, on the spot (below Nyv [m/s]) at Nys [rad/s]
    double Ncf = 0.4718, Ntt = 1.01, Nds = 1.058, Npc = 0.07135, Npe = 0.8561, Nzd = -0.005148, Naz = 0.8993, Nsk = 0.889, Nyw = 1.0,
           Nli = 1.0, Nka = 510.5, Nkk = 319.1, Nbe = 0.9697, Ncl = 0.006769, Nv0 = 0.42, Nv1 = 0.3, Nsw = 1.0, Nhh = 1.0, Nso = 0.6224,
           Nsd = 2.174, Nto = 0.12, Nge = 0.9108, Nzm = 0.0002705, Nbk = 1.372, Nph = 1.191, Nt0 = -0.002233, Nt1 = 0.0717, Nld = 0.01166,
           Nct = 1.0, Nkz = 5518, Ndz = 513.2, Nbr = 0.5885, Nts = 0.4787, Ntm = 0.4295, Nro = 1.5, Nal = 1.3, Nle = 0.3581, Nzt = 0.03369,
           Nza = 0.08462;
    // (Ott to Ol: the same as Ntt, Nds, Naz ... Ul, on slopes and on wet ground)
    double Ott = 0.9907, Ods = 1.064, Oaz = 1.089, Oka = 516.5, Okk = 277.8, Obe = 0.9253, Oge = 0.9561, Obk = 1.165, Oph = 0.9824, Okz = 6563, Odz = 970.7, Ol = 1.209;
    double lv(double slope, double level) const {return slope+even_*(level-slope);}
    // the walk nobody disturbs, kept steady at the measured turning and tilting of hips and shoulders:
    //  Nkr, Nky: the swinging leg stiffer at the side and about its axis, so that the foot gets to where it is wanted; Nks: less of it on a slope
    //  Ne0, Ne1: on a slope from here on, over this band, less of all this; Nel, Ney: the tilt and the turn of the hips there
    //  Nwr: stiffness of the waist [Nm/rad], that turns and tilts the hips against the shoulders; Nwy: the way the trunk faces counts so
    //  much, that of the hips the rest; Uwn, Nfn, Nyn: as Uwy, Nfm, Nyd, there; Nkn: from so little of that walk on [0 to 1]
    double Ne0 = 0.01, Ne1 = 0.03, Nel = -0.4, Ney = 0.2193, Nkr = 5.138, Nks = 1.0, Nky = 5.2, Nwy = 0.5435, Nwr = 830.5, Nkn = 0.5;
    double Nw0 = 0.12, Nw1 = 0.08, Ng0 = 0.22, Ng1 = 0.08123, Nd0 = 0.28, Nd1 = 0.24, Nsu = 0.65, Nsc = 1.3, Ngk = 1.0, Nzk = -0.00216,
           Ncs = 0.1095, Nrs = 1.241, Nfm = 0.01362, Nfn = 0.045, Nyd = 14.2, Nyn = 28.77, Nyt = 0.9, Nys = 2.0, Nyv = 0.6;
    // the trunk and the arms of a person who walks, on any ground and in water (the mean course over the steps of 46 walks of the motion
    // capture database of Carnegie Mellon University):
    //  Uy: the shoulders turn against the hips (1: as measured); Ul: the trunk forward [degrees], Ug: more uphill [rad per slope]
    //  Uwy, Uwd: they go with the hips when the body turns off its way, at most Uyl [rad]; in water, where the way is steep or the water
    //  pushes (Uyc), and for a while after the balance was off (Uyo): up to Uyw; Nwk: stiffness of the waist [Nm/rad]
    //  Uli: they tilt as measured (1); Uas: the full swing from this speed on [over the root of g times the leg]
    //  Uar: swing of the arms (1: as measured); in water against the leg Uaw, Uel (shoulder, elbow); Uwa: the arms out at the sides in water [rad]
    //  Uw0, Uw1 (Uyw, Uaw), Ua0, Ua1 (Uwa): from this depth on, over this band [heights]; Ua2: and where the gait is so much more careful
    double Uy = 1.0, Ul = 3.0, Ug = 0.3694, Uwy = 2.424, Uwn = 1.0, Uwd = 0.01424, Uyl = 1.0, Uyw = 1.195, Uyo = 2.0, Uyc = 1.0, Nwk = 375.8, Uar = 1.0, Uas = 0.22, Uli = 1.0,
           Uaw = 0.3891, Uel = 0.2, Uwa = 0.5275, Uw0 = 0.02046, Uw1 = 0.14, Ua0 = 0.16, Ua1 = 0.2, Ua2 = 0.1;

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
    bool legik(int side, const vec &sole, const mat &Rf, double *q, const double *head = nullptr) const;
    void upper(double h);
    double along(const vec2 &c, const vec2 &f, double l) const; // the slope of the ground along a way, over this length
    void feedforward(double h, const vec *F, const vec *p, const double *Tz, const bool *st);
    void start_step(int side);
    void fall(double h);
    void down(double h);
    void getup(double h);
    void support(double part, double zp, double pitch);
    void stroke(double h);
    void lifted(double h);
    double steepness(const vec &normal) const;
    double kerb(const vec2 &c, const vec2 &f) const;
    vec2 foothold(const vec2 &p, const vec2 &f, double &side) const;
    double waterdepth() const;                      // at the hips
    void play(const script&, double t, bool cyclic, double h, double sr, double sl, const double *add = nullptr);
    void pose(int k, double q, double kp, double h, double rate);
    void leg(int side, double hp, double hr, double hy, double kn, double ap, double ar, double kp, double h, double rate);
    void arm(int side, double sp, double sr, double sy, double el, double kp, double h, double rate);

    vec Fpf_ = vec::Zero(), Mpf_ = vec::Zero();     // the push of a car, a wall, a person, as felt (with the moment), its moment
    double shove_ = 0.0;                            // and its size now
    double lag_ = 0.0;                              // how far the swing foot is behind its target [m]
    int mode_ = STAND, falls_ = 0, nstep_ = 0;
    double t_ = 0.0, tmode_ = 0.0, trise_ = -10.0;

    // feet
    int stance_ = 0;                                // the foot that carries (0 right, 1 left)
    bool step_ = false;                             // a step is under way
    double ts_ = 0.0, T_ = 0.56, Tst_ = 0.56;
    vec from_, to_;
    double tacc_[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
    double qa_[2][6] = {{0.0}};                      // the accelerations of the joints of a free leg (this step)
    vec2 tgf_ = vec2::Zero(), vcmd_ = vec2::Zero();  // the foot target, the velocity followed
    double head_ = 0.0;                             // the heading of the body now followed
    double zref_ = 0.0;
    bool fly_ = false;                              // running: in the air
    double trun_ = 0.0, vtd_ = 0.0, ztd_ = 0.0;     // since the start of the run; speed upwards and height at the landing
    double miss_ = 0.0, vup_ = 0.0, low_ = 0.0, vlat_ = 0.0, px_ = 0.0; vec2 mwf_ = vec2::Zero();    // what the push of the last steps lacked upwards [m/s], the speed it was to give; how much too low the body came down [0 to 1], the foot ahead of the body at the landing [m]
    double edge_ = 0.0;                             // the side of the edge this step lands on (1 behind it, -1 in front)
    double phr_ = 0.0;                              // where in its cycle the right leg is (0: it lands)
    vec lift_[2] = {vec::Zero(),vec::Zero()}; double toff2_[2] = {0.0,0.0}, pit_[2] = {0.0,0.0};    // where (against the hip), since when and how a foot left the ground
    int settle_ = 0;
    double ds_ = 0.02, pitch0_ = 0.0, yaw0_ = 0.0;     // the double support of the step; the foot behind: its pitch and yaw
    double off_ = 0.0;                              // how far the balance was off its course lately
    double toff_ = 0.0;                             // how long the feet have carried nothing (afloat: something)
    double trip_ = 0.0;                             // the foot has touched the ground on its way
    double br_ = 0.0;
    bool place_ = false, adjust_ = false;           // a foot goes ahead to brace; one is set right after a push
    int adjs_ = 0;                                  // (which)
    double vavg_ = 0.0, vint_ = 0.0;                // the speed over the last step, the correction of the step for it
    human_gait gu;                                  // and that of trunk and arms, at the speed the body has
    double aw_ = 0.0;                               // how much of it
    double even_ = 1.0, hip_l_ = 1.0, hip_y_ = 1.0; // the ground is no slope [0 to 1]; so much of the measured tilt and turn of the hips
    double calm_ = 1.0;                             // undisturbed, on firm and even ground [0 to 1]
    human_gait gt;                                  // the measured walk at the speed now
    double nat_ = 0.0, natv_ = 0.0;                 // its share; the part that depends on the speed
    double level_ = 1.0;                            // on level ground, in shallow water at most
    double offn_ = 0.0;                             // pushed: without it for a while
    double gk_ = 0.0;                               // the slope of the ground along the way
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
