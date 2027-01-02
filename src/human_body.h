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

#ifndef HUMAN_BODY_H_
#define HUMAN_BODY_H_

//  The body of a person in the water (Z 50): 13 rigid segments, 26 joint degrees of freedom and the 6 of the
//  pelvis.  Nothing of the motion is prescribed: the muscles are joint torques within the strength of a person,
//  the soles push on the ground with Coulomb friction, the water pushes on every segment.  Walking, slipping,
//  falling, floating and swimming all follow from the same equations of motion.  (One exception: while a person gets up,
//  hands and knees on the ground are a limited support force, human_motor::support.)
//
//  Anthropometry: the segment lengths as fractions of the stature (Drillis & Contini, in Winter 2009), the
//  segment masses as fractions of the body mass (de Leva 1996, female and male), the segment volumes from the
//  segment densities (Dempster), the trunk with its lungs so that the whole body has the density asked for
//  (0.98 of fresh water at rest).  The cross-sections follow from the volumes: the buoyancy is exact.
//
//  Water: strip theory on 57 elements (as the swimming human model SWUM, Nakashima et al. 2007, and the rod
//  trees Z 20): drag normal and tangential to the segment, added mass, the pressure gradient of the water
//  (buoyancy, and the push of a sloping surface), and the momentum taken up by the added mass as the water rises
//  along an element (the impact of a bore front, von Karman).  Drag, impact and added mass are implicit.
//
//  Dynamics: generalised coordinates, composite rigid bodies; the velocities at the end of a sub-step (1 ms)
//  solve (M + Ma + h D + h Kd + h^2 Kp) v = p + h f with the contacts (normal: spring-damper of the sole,
//  friction: Coulomb cone) by projected Gauss-Seidel on their Delassus matrix.
//
//  Axes of a segment, standing upright: x forward, y left, z up.  Independent of the grid and of the solver: the
//  water at the elements and the ground at the contact points are given from outside (human_coupling, or the
//  unit test Regression/unit/human_test.cpp).

#include<vector>
#include<string>
#include<Eigen/Dense>

class human_body
{
public:
    typedef Eigen::Vector3d vec;
    typedef Eigen::Matrix3d mat;
    typedef Eigen::Matrix<double,6,1> vec6;
    typedef Eigen::Matrix<double,6,6> mat6;

    enum segments {PELVIS, THORAX, HEAD, UARM_R, FARM_R, UARM_L, FARM_L, THIGH_R, SHANK_R, FOOT_R, THIGH_L, SHANK_L, FOOT_L, NSEG};

    // joint degrees of freedom, positive: flexion (the limb forward, the knee and the elbow bent, the trunk and the
    // head bent forward, the toes up), abduction (the limb away from the body; the trunk and the head to the left),
    // rotation about the long axis (to the left)
    enum joints {WAIST_P, WAIST_R, WAIST_Y, NECK_P, NECK_R, NECK_Y,
                 SHO_R_P, SHO_R_R, SHO_R_Y, ELB_R, SHO_L_P, SHO_L_R, SHO_L_Y, ELB_L,
                 HIP_R_P, HIP_R_R, HIP_R_Y, KNEE_R, ANK_R_P, ANK_R_R, HIP_L_P, HIP_L_R, HIP_L_Y, KNEE_L, ANK_L_P, ANK_L_R, NJ};

    static const int N = NJ + 6;
    typedef Eigen::Matrix<double,N,1> vecN;
    typedef Eigen::Matrix<double,N,N> matN;
    typedef Eigen::Matrix<double,NJ,1> vecJ;

    // the water at a point: velocity, level of the surface and of the bed, slope of the surface; wet: false on dry land
    struct water {vec u = vec::Zero(); double zs = -1.0e20, zb = -1.0e20, sx = 0.0, sy = 0.0; bool wet = false;};
    // the ground as seen from a point: a plane through p with normal n; a wall: distance d along its normal nw
    struct ground {vec p = vec::Zero(), n = vec::UnitZ(); double dw = 1.0e20; vec nw = vec::UnitX(), pw = vec::Zero();
                   int car = -1; bool roof = false; vec vc = vec::Zero();};      // car: the wall (or, roof, the ground) is a car, with its velocity

    // an element of a segment: centre (segment axes), long axis e, wide axis ea (half width a), thin axis eb (half
    // width b), length l; volume V; cap: the frontal area of a free end times its drag coefficient
    struct element
    {
        int seg; vec x, e, ea, eb; double a, b, l, V, ca, cb, ct, cap;
        // state
        vec xw, vw; double chi = 0.0;
        water w;
        vec F = vec::Zero(), I = vec::Zero();      // force of the relative motion on the element, its impulse since clear_impulse
        double slope = 0.0;
    };

    struct contact
    {
        int seg; vec x; double r; bool sole;
        vec xw;
        ground g;
        vec F = vec::Zero();                       // force of the ground (and of a wall) on the body
        vec Fc = vec::Zero();                      // the part of a car in it
        bool on = false; double slip = 0.0;
    };

    struct segment
    {
        int parent; vec off; double m; vec c; mat I; double len; std::vector<int> dof;
        // state
        mat R; vec x, xc, w, v, vc;
    };

    struct joint {int seg, axis; double sign, lo, hi, tmax_p, tmax_n, wmax; vec aw;};

    void setup(double height, double mass, bool female, double density_ratio, double rho_, double grav_, double cd_, double ct_);
    void place(double x, double y, double zground, double heading);

    // kinematics of the state (segments, elements, contact points)
    void kinematics();
    // one sub-step: the targets and the feed-forward torques of the joints are set by the motor control
    void step(double h);
    void clear_impulse();

    // set by the control: q -> qt with kp, kd (implicit), torque tff; tscale: strength (fatigue, unconscious)
    vecJ qt, qdt, kp, kd, tff;
    double strength = 1.0;
    double tendon = 0.0;                            // of the ankle: its strength at any speed of shortening at least this part of the one at rest
    // the support while getting up: on the pelvis at its centre (the knees), on the thorax (the hands)
    vec Fsup = vec::Zero(), Tsup = vec::Zero(), Fhand = vec::Zero();
    vec Fext = vec::Zero(), xext = vec::Zero();    // a force on the thorax (tests: a push), at the point xext in its axes

    // state: root position, rotation, velocities (world axes)
    vec pos, vel, om;
    Eigen::Quaterniond quat;
    vecJ q, qd;

    std::vector<segment> seg;
    std::vector<joint> jnt;
    std::vector<element> elem;
    std::vector<contact> cp;

    // whole body
    double H, M, volume, rho, g, cd, ct, leg;
    double mu = 0.5, mudry = 0.7;                  // friction in the water, on dry ground
    double grip(int s) const;                      // at a segment, as the ground there is covered by water or not
    double grip() const {return std::min(grip(FOOT_R),grip(FOOT_L));}
    vec com, vcom, hang;                           // centre of mass, its velocity, the angular momentum about it
    vec Fw, Mw, Fb;                                // the force of the water without and of the buoyancy (vertical), moment about com
    vec Tcom;
    vecJ tau;                                      // joint torques of the last sub-step
    double power, workpos;                         // mechanical power of the muscles, their positive work since the start
    double subm;                                   // submerged volume over the volume of the body
    double footload[2];                            // vertical load on the right and the left sole
    double bodyload;                               // vertical load on the other contact points
    vec Fground;
    double time = 0.0;

    vec point(int s, const vec &x) const {return seg[s].x + seg[s].R*x;}
    vec point_vel(int s, const vec &xw) const {return seg[s].v + seg[s].w.cross(xw - seg[s].x);}
    double heading() const;
    bool ancestor(int d, int s) const {return anc[d][s];}
    // the feet: centre of the sole, the length ahead of and behind it, half its width
    vec sole(int side) const {return point(side==0 ? FOOT_R : FOOT_L, solec);}
    double sole_l, sole_w; vec solec;
    double hip_y, thigh_l, shank_l, ankle_h;
    vec airway() const {return point(HEAD,mouth);}
    vec mouth;

    // the inertia of the joints (with the added mass) of the last sub-step
    double inertia(int j, int k) const {return Mm(6+j,6+k);}

    // the state for a checkpoint
    void pack(std::vector<double>&) const;
    void unpack(const double*&);

private:
    bool anc[NJ][NSEG];
    void add_elements(int s, const vec &x0, const vec &x1, double a0, double b0, double a1, double b1, const vec &ea, int n,
                      double V, double cap0, double cap1, double ccd);
    std::vector<double> lam;
    matN Mm; Eigen::LLT<matN> llt;
};

#endif
