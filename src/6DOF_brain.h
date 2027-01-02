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

#ifndef SIXDOF_BRAIN_H_
#define SIXDOF_BRAIN_H_

#include<array>
#include<vector>
#include<Eigen/Dense>
#include"6DOF_brain_net.h"

//  The brain of a deforming 6DOF body (X 193): closes the loop between the senses of the fish and the
//  gait control (X 199). Once per half tail beat (the decision times) it reads what the body sensed
//  since the last decision and sets the targets of frequency, amplitude factor and curvature bias.
//
//  Senses (means over the time since the last decision, weighted with dt):
//   - the body axis and the lateral axis in the plane of the undulation (3D: x-y, 2D: x-z), the speed
//     along the axis, the position of the CoG (vision of the surroundings, over ground)
//   - the lateral line (X 194): pressure on both flanks per station, without its hydrostatic part (patch 0037)
//   - vision (D > 0): 7 rays from the head in the plane of the undulation (0, +-25, +-50, +-75 deg to
//     the axis), the distance to the walls of the domain and to the solids (their level set) up to D,
//     at the decision times
//
//  The current and the stride: the fish knows its gait and sees its track over the ground. The speed of
//  the gait U_g follows f a L with the time tau_u when the gait is faster and tau_d when it is slower
//  (X 201, default 0.8 T; the 3D salmon keeps its speed for seconds after its frequency drops: tau_d about
//  4.5 s, validation 17), or, with X 202 n_u n_d, in tail beats: the time n/f at the frequency f of the gait,
//  fast at a fast gait, slow at a slow one (the 2D swimmer: 0.8 beats up, 0.65 down at 0.3-1 Hz, with one
//  stride of 0.52-0.58 L, validation 23); from the speed on the track over the first interval, or with X 202 from
//  rest over the ramp of the gait, the body at rest over the ground at t = 0 (the water that passed it, -c along
//  the axis, decays with the coasting time; validation 25). The coasting time starts from 2 s or X 204 tau_c and
//  is learnt from the glides
//  between decisions (a body may still be accelerating; no update then); the ground velocity is
//  s U_g ex + c. With X 209 C_d (patch 0041) the glide follows the drag law dU/dt = -C_d U|U|/L instead (the 2D
//  swimmer: 1/U grows linearly in a glide, C_d 0.46, validation 30): C_d is the prior of the drag coefficient,
//  learnt from the glides as the coasting time is (and kept in its place in the checkpoint); the coasting distance
//  is that to rest with the drag turning linear below the slowest swimming speed, the drift of the current is taken
//  over that distance at the speed of the body, and X 204 sets only the decay of the water that passed the body at
//  the start. A Kalman filter
//  on the stride s (prior s0 L per beat, X 200, default 0.5; standard deviation 0.3 s0 or X 203 sd s0, kept within
//  0.5-1.6 s0) and the current c in the plane estimates both from the CoG at
//  the decisions (validation 11, 2D swimmer: s = 0.46, the current 0.17-0.26 m/s for the imposed 0.2 m/s,
//  in still water at most 0.08 m/s, mean 0.04 m/s). U_w = s U_g is the speed through the water. While the
//  fish glides (amplitude factor below 0.95 now or at the last decision) the estimate is not updated, and
//  U_g follows from the track.
//
//  The speed through the water from the lateral line (B1, patch 0039): with probes of the lateral line ahead of
//  0.1 L (X 194 with 6 stations or more) the flow along the axis relative to the hull there is the speed of the body
//  through the water w_a (times kappa, X 208, default 1: the 2D swimmer reads 0.98-1.03 of it 1 cell off the hull,
//  validation 29; the probes further back are in the boundary layer, 0.4-0.9). The filter then has a fourth state,
//  the slip beta (the body moves through the water across its mean axis at beta w_a: the 2D swimmer -0.1, the source
//  of the false current in still water, validation 28), and three measurements per interval: the current along the
//  axis, the ground velocity along it less w_a (whatever the model of the speed); the ground velocity across the axis,
//  c.el + beta w_a (with more noise); and w_a = s U_g for the stride (with the error of the model of the speed, 10 %).
//  So the current no longer rests on the model of the speed (X 201, X 202) or on the prior of the stride; while gliding
//  straight it is read the same way.
//
//  Hearing (W 60, patch 0059): the ear at the head (sound_ear) gives the largest particle acceleration since the last
//  decision below 20 Hz and in 20-380 Hz, and the direction in which the sound travels (its intensity). A salmon hears both, but
//  it flees only from the infrasound, above 0.01 m/s^2 (Knudsen et al. 1992, 1994: 10 Hz; no avoidance at 150 Hz), so
//  the noise of a pile, most of it at 100-1000 Hz, is heard far away and fled from only near it (Harding et al. 2016
//  saw no clear reaction to a playback); "ear" in sound_sources.dat sets other levels.
//
//  Smell (X 212 id c_th, patch 0059): two nostrils ahead of the snout read the scent (the concentration C 10). A salmon
//  finds its home river so: it swims upstream while it smells the water of the river and falls back downstream when it
//  has lost it (Johnsen and Hasler 1980). The mean of both over the time since the last decision above c_th is a smell.
//
//  A learnt goal (X 213 id l, patch 0059; mode 10): the network of 6DOF_brain_net sets the wanted velocity through the water
//  in the place of 2b, 2c and 3 (and of the glide); its senses are listed at net_goal. The reward of the learning while it
//  swims (l 1) is what the fish itself can feel: the scent getting stronger (with a nose), or else the target getting closer;
//  less a sound above the level that it flees from, less the effort.
//
//  Behaviours, by priority:
//   1. escape (th_esc > 0): a reflex, tested every time step (patch 0036) on the means over the last 0.1 T
//      (above 2 th_esc: a brief strong stimulus) and the last 0.5 T (above th_esc) of a
//      strong pressure signal at the head, |p+ - p-| or the excess of the head
//      pressure over the body mean, above th_esc q (q = rho U_w^2/2, through the water): a C-start away
//      from the side of the higher pressure (a 0.5, b -+2.5 in 0.08 T, after 0.15 T back to b = 0 at
//      1.5 times the frequency), then 2 T without a new escape (T = 1/f0). The signal of the own turn,
//      -0.5 b q at the head (validation 11), is taken off p+ - p- first. The flank lateral line senses
//      a wall only within ~0.1 L, so th_esc ~ 1.5: a startle at contact or a strong stimulus. Not while
//      the fish glides or brakes (the pressure of the bent body is far above that of a swimming turn), and
//      not while its bias is still more than 0.1 off the target of the last decision: the own bending
//      (added mass) gives the head 5-50 q for a moment (validation 28); the fish knows its own movement
//      (the corollary discharge of real fish). The C-start takes its own decision out of the cycle.
//   2. avoidance (D > 0): the threat w = (1 - d/D)^2 of the closest ray; a turn to the side with the
//      longer rays (kept while the threat lasts), the bias blended from the target's to +-b_max (with the
//      sign of the turn rate k, so that a body that turns away from its bias also turns away) with
//      min(1, w/0.25), the frequency times 1 - 0.3 min(1, w/0.25); for the goals of 2b, 2c and a learnt one only the rays
//      within 90 deg of the wanted heading count
//   2b. flight from a sound (mode 7): above the level of the ear it swims with 1.5 f0 s L over the ground in the
//      direction of the sound, away from its source, and on for 4 T after the last sound above it; then back to the target
//   2c. the scent (X 212), before the target once it has smelled it:
//      surge (mode 8): smelling it, over the ground with U_des against the current that it reads (its own estimate; in water
//      it reads as still, along its axis), turned towards the nostril that smells more, by 5 rad times
//      (c+ - c-)/(c+ + c-), at most 60 deg
//      cast (mode 9): for 1 T after the last smell it swims on, then to and fro across the current, first to the side
//      that smelled more, 0.75 L from where it lost the scent and 0.75 L further each time, from the third time also
//      falling back downstream with 0.3 U_des; it turns round at an obstacle that it sees. A fish that has not smelled it yet
//      swims to its target, without one it casts
//      For the goals without a target (modes 7-9, 11; patch 0064) the threat is not the closest ray but what lies in the way: the
//      fish takes the free heading closest to the wanted one, also through a gap with walls close on both sides (the
//      body needs 0.12 L to each side), as through the slot of a fish pass.
//      A flight that starts with a turn-around (more than 90 deg) still swerves from the closest ray
//   2d. stuck at a wall (mode 11, patches 0064, 0065): with a wall in sight and less than 0.5 L gained in 4 T it searches along
//      the wall and back (137 deg to its wanted heading): 1 L to the side where it sees further; stuck there again, to the
//      other side and 1 L further each time, after 3 L with 1 L again. It remembers the last 6 such places for 100 T: how
//      far and to which side it has searched there and which side was closed; within 0.75 L of one it goes on from there
//      and gives up after 1.5 T instead of 4. If it circles between walls (no further than 2 L in 25 T) it searches 3 L.
//      With the wall at its snout it turns on the spot by a C-start; held there by the current it drifts for 2 T and
//      turns the other way round. Not at its target, not with a learnt goal
//   3. the target (X 192 id t x y z, linear in t): the wanted velocity over the ground is U_des towards
//      the target (slower within 1.5 L; beyond, U_des/cos of the angle between axis and target up to
//      60 deg, the closing speed on a detour) plus the velocity of the target as seen; the fish swims
//      w = wanted - c through the water. The heading: along w, the turn rate psi/tau (tau = 1.5 T,
//      psi the angle of w to the axis), the bias from omega = k b U_w/L (k: X 200, default 1.3, the 2D eel;
//      negative for a body that turns away from its bias, as the 3D salmon with the uniform bias). The frequency: |w|/(s a L),
//      no integrator; with w more than 1 rad off the axis at least the speed for the turn in 2.5 T at
//      b_max. Within 0.25 L: at the target. In a current the fish faces it and holds station.
//   4. glide: in a current and with a target slower than its slowest swimming speed through the water
//      (0.3 f0 s L) and seeing nothing within D, the fish stops beating its tail and coasts (amplitude
//      factor 0, no bias): early, when the target is ahead (within 30 deg of the axis) and the distance
//      the coast carries it (U_w times the coasting time, prior 2 T or X 204, learnt from the slowing down of its
//      glides) reaches the target (within 0.25 L), the current known (its standard deviation below
//      0.2 L f0, its drift over the coasting time below 0.1 L); or at the target (0.25 L), needing less
//      than that speed. It beats again beyond 0.5 L of the target when the target is behind or the coast
//      no longer reaches it, for at least a tail beat: burst and coast at a station in still water or in
//      a slow current. While gliding, if the coast would carry the fish past the target (or carries it
//      away), it brakes: the body bent with the bias 2.5 to the side that turns it towards the wanted
//      heading, kept while it brakes (mode 6); the coasting time is learnt only from the glides with the
//      body straight
//  Without a target the fish keeps its frequency and swims straight.
//
//  The decisions: every half tail beat, at most 0.5 T apart. The brain is a function of the senses at
//  the decision times; its state and decisions go into the checkpoint, so a restart continues it exactly.
//
//  Units (patch 0035): the constants of the brain are in tail beats of its gait, T = 1/f0, and in L f0 (the
//  filter: the prior spread of the current 0.3 L f0, the noise of an interval 0.07 L f0), so that a body of
//  another size and frequency makes the same decisions in its own units; for L = 1 m and f0 = 1 Hz they are the
//  seconds and m/s of before, bitwise. The settings of X 201 and X 204 stay in seconds.

class sixdof_brain
{
public:

    struct target_point {double t, x, y, z;};

    sixdof_brain(double U_des, double b_max, double D_vis, double th_esc, double f0, double L, double rho,
                 double t_start, int lateral, const std::vector<target_point>&, double s0 = 0.0, double k_turn = 0.0,
                 double tau_u = 0.0, double tau_d = 0.0, double n_u = 0.0, double n_d = 0.0, double s_sd = 0.0,
                 double tau_c = 0.0, double kappa = 1.0, double C_d = 0.0);

    // the senses of one time step: dt, the body axis and the lateral axis (inertial frame), the CoG,
    // the CoG velocity; the lateral line (per probe: s/L, side, pressure) when the body has one
    void sense(double dt, const Eigen::Vector3d &ax, const Eigen::Vector3d &lat, const Eigen::Vector3d &c,
               const Eigen::Vector3d &U, const std::vector<double> *ll_p, const std::vector<double> &ll_s,
               const std::vector<int> &ll_side, const std::vector<double> *ll_ua = nullptr);

    // hearing: the levels it flees from [m/s^2] (0: never); what the ear heard since the last decision, before decide
    void set_ear(double flee_lo, double flee_hi) {flo_ = flee_lo; fhi_ = flee_hi; ear_ = true;}
    void hear(double lo, double hi, const Eigen::Vector3d &dir) {hlo_ = lo; hhi_ = hi; hdir_ = dir;}
    bool has_ear() const {return ear_;}

    // smell: the scent it takes for a smell; what its nostrils read in a time step (cp: on the side of the lateral axis)
    void set_nose(double c_th) {cth_ = c_th;}
    void smell(double dt, double cp, double cm) {nT_ += dt; ncp_ += dt*cp; ncm_ += dt*cm;}
    bool has_nose() const {return cth_>0.0;}
    double nose_level() const {return cth_;}

    // a learnt goal: its genes (6DOF_brain_net), learning on while it swims, the seed of its trials
    void set_net(const std::vector<double> &genes, bool learn, unsigned long long seed) {net_.set(genes,learn,seed);}
    bool has_net() const {return net_.on();}
    const sixdof_brain_net &net() const {return net_;}

    // a decision at time t (current gait: frequency f, amplitude factor a, bias b): new targets
    struct decision {bool on = false; double t, f, a, b, ts; bool second = false; double t2, f2, a2, b2, ts2;};
    bool due(double t) const {return t>=t_start_ && t>=next_;}
    decision decide(double t, double f, double a, double b, const std::vector<double> *vis);

    // the escape, every time step after the senses (gait now: f, a, b): a C-start out of the cycle of the decisions
    decision reflex(double t, double f, double a, double b);
    
    // vision: its range [m] (0: none) and the angles of the rays to the body axis [rad]
    double vision_range() const {return Dvis_*L_;}
    static const std::vector<double> &rays();

    // the log line of the last decision
    struct record {double t, tx, ty, tz, dist, psi, U, Ff, Fa, Fb, dpl, phd, dvis, s, cx, cy, cz, Uw; int mode; double wa = 0.0, slip = 0.0; double hlo = 0.0, hhi = 0.0; double cp = 0.0, cm = 0.0;};
    const record &last() const {return rec_;}
    
    // what the brain perceived at the last decision (for an external brain, X 191): the mean axes in
    // the plane of the undulation, the speed, the CoG, the target, the mean pressures of the lateral
    // line, the vision rays, the estimate of the stride
    struct perception
    {
        Eigen::Vector3d ex, el, c, T;
        double U = 0.0, stride = 0.0;
        bool target = false;
        std::vector<double> llp, rays, llua;
        double wa = 0.0, slip = 0.0;    // B1: the speed through the water from the probes, the slip
        double hlo = 0.0, hhi = 0.0;    // the ear: the particle acceleration below 20 Hz and in 20-380 Hz [m/s^2]
        Eigen::Vector3d hdir = Eigen::Vector3d::Zero();     // ... the direction of the sound
        double cp = 0.0, cm = 0.0;      // the nostrils: the scent on both sides (+: the lateral axis)
    };
    const perception &perceived() const {return perc_;}
    const std::vector<double> &ll_s() const {return lls_;}
    const std::vector<int> &ll_side() const {return llside_;}
    
    // an external brain (X 191) replaces the decision: the log record and the next decision time
    void external(const decision&, double next);

    // checkpoint
    void ckpt_state(std::vector<double>&) const;
    bool ckpt_restore(const std::vector<double>&);

    double fmax() const {return 2.0*f0_;}
    double f0() const {return f0_;}
    double decision_cap() const {return 0.5*tf_;}     // the decisions at most this apart [s]: 0.5 T
    double stride_prior() const {return s0_;}
    double turn_rate() const {return kturn_;}
    double speed_time_up() const {return tauu_;}
    double speed_time_down() const {return taud_;}
    double speed_beats_up() const {return nu_;}
    double speed_beats_down() const {return nd_;}
    double stride_spread() const {return ssd_;}
    double coast_prior() const {return tc0_;}
    double probe_factor() const {return kap_;}
    double glide_drag() const {return cd_;}

    // the glide, exponential with the coasting time g, or by the drag law dU/dt = -g U|U|/L (X 209): the speed after
    // dt from u0, the g that takes u0 to u1 in dt (the coasting time within 0.5-30 T, the drag coefficient within
    // 0.1-10 times its prior g0), the distance from u0 to u1
    static double glide_speed(double u0, double dt, double g, bool drag, double L);
    static double glide_learn(double u0, double u1, double dt, bool drag, double L, double tf, double g0);
    static double glide_dist(double u0, double u1, double g, bool drag, double L);
    // the coasting distance of the brain with the drag law: to rest, the drag turning linear below umin (the slowest
    // swimming speed), dU/dt = -g U (U + umin)/L
    static double glide_reach(double u0, double umin, double g, double L);

private:

    // the decay time of the water that passed the body at the start: the coasting time, or with X 209 that of X 204
    double tstart() const {return (cd_>0.0) ? tc0_ : tauc_;}

    Eigen::Vector3d target(double t) const;
    bool head_signals(const std::vector<double> &p, double q, double b, double &dpl, double &phd) const;

    const double Udes_, bmax_, Dvis_, the_, f0_, L_, rho_, tstart_, s0_, kturn_, tauu_, taud_, nu_, nd_, ssd_, tc0_;
    const double tf_, uf_;      // the units of the constants: the time 1/f0, the speed L f0
    const double kap_;          // the probes at the head read kappa times the speed through the water (X 208; 0: not used)
    const double cd_;           // the drag law of the glide, C_d (X 209; 0: exponential)
    const int lat_;
    std::vector<target_point> tp_;

    // accumulated senses since the last decision
    double T_ = 0.0, Uax_ = 0.0;
    Eigen::Vector3d ax_ = Eigen::Vector3d::Zero(), lt_ = Eigen::Vector3d::Zero(), c_ = Eigen::Vector3d::Zero();
    std::vector<double> llp_, llua_;
    double llT_ = 0.0;

    // state
    double t_start_ = 0.0, next_ = 0.0, refr_ = -1.0, side_ = 0.0;

    // the estimate of the stride and the current (Kalman filter on s, c in the plane), the speed of the
    // gait, the time, CoG and bias of the last decision, the target seen and its velocity
    void kf_update(const double H[2][3], const double y[2], double R, double dt);
    bool kf_on_ = false, Tset_ = false, glide_ = false;
    // (with the probes of the lateral line, B1: the fourth state is the slip beta)
    double kf_x_[4] = {0.0, 0.0, 0.0, 0.0}, kf_P_[4][4] = {{0.0,0.0,0.0,0.0},{0.0,0.0,0.0,0.0},{0.0,0.0,0.0,0.0},{0.0,0.0,0.0,0.0}};
    void kf_walk(double dt);
    void kf_row(const double H[4], double y, double R);
    bool wset_ = false;
    double ug_ = 0.0, tdec_ = 0.0, bdec_ = 0.0, adec_ = 1.0;
    // the coasting time (learnt from the glides), the end of the last burst, the side of the braking
    double tauc_ = 0.0, tburst_ = -1.0, bside_ = 0.0, E0_ = 0.0;
    // the updates of the filter since the start
    int nkf_ = 0;
    Eigen::Vector3d pdec_ = Eigen::Vector3d::Zero(), Tprev_ = Eigen::Vector3d::Zero(), vT_ = Eigen::Vector3d::Zero();
    record rec_ = {};
    perception perc_;

    std::vector<double> lls_;
    std::vector<int> llside_;

    // hearing: the levels, the last sound, the direction and the end of the flight
    bool ear_ = false;
    double flo_ = 0.0, fhi_ = 0.0, hlo_ = 0.0, hhi_ = 0.0, fend_ = -1.0e30;
    Eigen::Vector3d hdir_ = Eigen::Vector3d::Zero(), fdir_ = Eigen::Vector3d::Zero();

    // smell: the threshold, the scent read since the last decision, the time of the last smell (-1e30: never), the side that
    // smelled more, the cast: its number, side, time of the last turn, the place where the scent was lost; the wanted
    // velocity of the last surge, the threat of the last decision
    double cth_ = 0.0, nT_ = 0.0, ncp_ = 0.0, ncm_ = 0.0, tsm_ = -1.0e30, ssd2_ = 1.0, cside_ = 0.0, tflip_ = -1.0e30, thr_ = 0.0;
    int ncast_ = 0;
    Eigen::Vector3d clost_ = Eigen::Vector3d::Zero(), vsurge_ = Eigen::Vector3d::Zero();
    int scent_goal(double t, double s, const Eigen::Vector3d &ex, const Eigen::Vector3d &el, const Eigen::Vector3d &cur, int p0, int p1,
                   bool has_t, double cp, double cm, Eigen::Vector3d &vw);

    // the way: the free heading closest to the wanted one, its clear length over the range of the vision
    double free_way(const std::vector<double> &vis, double psi, double &clear) const;

    // stuck at a wall: since when and where it has not come forward (tb_, pb_: when it circles); the search: its end, its direction, from where, the number
    // of the search there and its side, the side through which it turns, the last look
    // at whether it turns (in the future: the end of its drift) and its axis then; a wall in sight,
    // the searched side closed at the last decision
    bool leave(double t, const Eigen::Vector3d &vw, const Eigen::Vector3d &ex, const Eigen::Vector3d &el, int p0, int p1, bool wants);
    double ta_ = -1.0, tb_ = -1.0, lbeg_ = -1.0, lend_ = -1.0, lside_ = 1.0, tside_ = 0.0;
    int nlv_ = 0;
    bool wall_ = false, lblk_ = false;
    Eigen::Vector3d pa_ = Eigen::Vector3d::Zero(), pb_ = Eigen::Vector3d::Zero(), lpos_ = Eigen::Vector3d::Zero(), ldir_ = Eigen::Vector3d::Zero(),
                    lax_ = Eigen::Vector3d::Zero();

    // the last places where it got no further: x, y, z, when, the number and the side of its search there, the only open side (0: not known)
    std::array<std::array<double,7>,6> mem_ = {{{0.0, 0.0, 0.0, -1.0e30, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, -1.0e30, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, -1.0e30, 0.0, 1.0, 0.0},
                                                {0.0, 0.0, 0.0, -1.0e30, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, -1.0e30, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, -1.0e30, 0.0, 1.0, 0.0}}};

    // the learnt goal: the network, the scent level of the last decision, the way to the target then, the free space seen
    // at the last decision (ahead, to both sides, over D)
    sixdof_brain_net net_;
    double nl_ = -1.0, ndist_ = -1.0, nspd_ = 0.0, free_[3] = {1.0, 1.0, 1.0};
    void net_goal(double t, double s, double Uw, const Eigen::Vector3d &ex, const Eigen::Vector3d &el, const Eigen::Vector3d &cur, int p0, int p1,
                  bool has_t, const Eigen::Vector3d &r, double dist, double cp, double cm, Eigen::Vector3d &w);

    // the escape: the pressures, the axis and the velocity of the last step and its time step, the window of the
    // head signals (dt, dp+-/q, p_head/q per step; q through the water now)
    std::vector<double> llnow_, esc_;
    double dtl_ = 0.0;
    Eigen::Vector3d axn_ = Eigen::Vector3d::Zero(), Un_ = Eigen::Vector3d::Zero();
};

#endif
