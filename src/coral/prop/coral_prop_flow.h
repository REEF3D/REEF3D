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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
// REEF3D::CORAL: a propeller in uniform inflow (steady) or behind a ship (in time), by the panel method of coral_prop_bem.h.
// Frame, angles and signs: coral_prop_geometry.h. The propeller does not move forward: the water comes with the inflow.
//
// Wake: every strip leaves the trailing edge and keeps its radius; along it dx/dt = Va + ux, dth/dt = -Omega + ut/r. Aligned: ux and ut
// are the computed velocities in the middle of the strips over the first revolution, then their mean over its second half; the solution
// is repeated until it does not change (align, 0: they are 0). 0.7 of the change is taken; at high load that grows from one repetition to
// the next, so where the wake moves by more than 2 nD at once the search starts again from the first wake with half the step.
// 'revs' revolutions with a row per time step, 'far' more with 24 rows each. It is that of the mean inflow, also in time.
// follow: in time the wake follows the mean speed of the water through the disc. Its shape is found at the start also at the speeds 1 - follow and 1 + follow times that
// of the start, and what it does to the blades in a step is between those of two shapes, linear in the speed (beyond them too, to 1.5 follow). Without it thrust and torque vary 15 %
// too much when the speed changes slowly (KP505). The whole wake answers at once, in truth it takes the time of its first half revolution or so. For changes that are slow
// against a revolution (a ship in waves). Three times the memory of the wake.
//
// A cavity (coral_prop_cavity.h), in time only: sources on the backs of the blades, for the angle of each blade. It grows over the first
// revolution after the start, so that it does not begin with a blow. The pressures are those on the blade below it. The pressures on the
// cavity itself, which are the force, follow from the momentum of the water that takes its place (u in axes that do not turn):
//   force on the propeller = - int (p n + rho u q) dS + d/dt int rho h u dS
// (compared with a blade that is thicker by the same shape: README.md. The pressures alone make a false thrust)
//
// A cavity that follows from the pressure (coral_prop_vapour.h), in time only: 'vapour' instead of 'cavity'. The pressure falls to the one
// that is given over the first revolution. In the first twentieth of it no cavity begins: the start of the unsteady solution is a blow, and
// its suction is not that of the flow (propeller at 12 degrees, 240 steps: 26 in the first step, 7 half a revolution later, in
// rho (nD)^2/2). Its forces are the same ones, minus the momentum of what leaves a cavity that is open at the
// trailing edge; not the vapour pressure on it, which on a section with a closed cavity gives 15 % too much lift and a drag. No
// friction under it.
//
// Friction, for the forces only: 1/2 rho Cf |V| V on every panel, Cf = (1 + 2 t/c) (0.044 Re^(-1/6) - 5 Re^(-2/3)), half the drag
// coefficient of a section at model scale in the ITTC 1978 method; Re with the chord and the inflow of the section. nu = 0: none.
//
// Coefficients: J = Va/(n D), KT = T/(rho n^2 D^4), KQ = Q/(rho n^2 D^5): of the blades. An experiment subtracts the drag of a hub without blades, so its KT
// also holds what the blades do to the hub: 1 to 4 % of KT and more at light load, not in KT() (README, open water).

#ifndef CORAL_PROP_FLOW_H_
#define CORAL_PROP_FLOW_H_

#include"coral/core/coral_types.h"
#include"coral/prop/coral_prop_bem.h"
#include"coral/prop/coral_prop_section.h"
#include"coral/prop/coral_prop_boundary.h"
#include"coral/prop/coral_prop_cavity.h"
#include"coral/prop/coral_prop_geometry.h"
#include"coral/prop/coral_prop_vapour.h"
#include<cmath>
#include<functional>
#include<memory>
#include<optional>
#include<vector>

namespace coral
{
    struct prop_settings
    {
        int nc = 28, ns = 14, nh = 8;           // panels along the chord (one side), along the span, on the hub between two blades
        int steps = 120;                        // per revolution
        double revs = 3.0, far = 6.0;           // length of the wake, revolutions
        int align = 6;                          // repetitions at most (4 times as many where the step is cut)
        double tol = 2.0e-4;                    // change of KT
        double rho = 1000.0, nu = 1.0e-6;
        double tip = 0.95;                      // strips beyond this part of the tip radius keep Morino's condition: the flow around the
                                                // side edge leaves no solution with equal pressures there on fine grids
        double follow = 0.0;                    // the wake in time follows the speed, shapes at so much less and more of it; 0: kept as at the start
        // for thrust and power (README, 'Open water for thrust and power'); each off as it stands here
        bool contract = false;                  // the wake becomes narrower as its water becomes faster
        double edge = 0.0;                      // the nose holds the suction of the flow around it up to this value of ua sqrt(2/rho)/Un, a vortex beyond it
                                                // (coral_prop_viscous.cpp); 1.1556: where a laminar layer on a parabola separates; 0: it holds all of it
        bool layers = false;                    // friction by the boundary layers of every strip, laminar at first, instead of the line of ITTC 1978
        double trip = -1.0;                     // with layers: turbulent from this part of the chord on; < 0: where they become it by themselves
        double roughness = 0.0;                 // with layers: height of the sand on the blades [m], drag not below that of ITTC 1978 for rough blades
        bool lift = false;                      // the strips lose the lift that their boundary layers take away, by sections in two dimensions (coral_prop_section.h)
        double lift_given = 0.0;                // for checks: with lift, this angle [rad] on all strips in place of the computed ones
        bool kutta = true;                      // equal pressure at the trailing edge; false: Morino's condition (steady)
        bool kutta_edge = false;                // at the edge itself, from two panels on each side, and not at the centres of the last ones; not with 'vapour'
        std::shared_ptr<const prop_cavity> cavity;      // in time
        // a cavity where the pressure falls to that of vapour, in time; not with a given one
        struct vapour_settings
        {
            double pressure = 0.0;                      // static pressure at the centre minus that of vapour [Pa]
            Vec3 gravity = Vec3(0.0, 0.0, -9.81);
            double reach = 0.98;                        // no cavity on strips with their centre beyond this radius (over R): what begins
                                                        // there is the cavity of the tip vortex, and the solution finds no sheet
            bool smooth = false;                        // no cavity where the layer on the blade is laminar and attached: a lower bound for model
                                                        // propellers without roughness (README); needs nu > 0
            bool face = true;                           // also on the face
            bool surface = true;                        // the pressure of vapour on the surface of the cavity; false: on the blade below it
        };
        std::optional<vapour_settings> vapour;
    };

    struct prop_load_sum
    {
        Vec3 F = Vec3::Zero(), M = Vec3::Zero();        // on the propeller, about its centre, in the frame of the propeller
        Vec3 Ff = Vec3::Zero(), Mf = Vec3::Zero();      // their part from friction
        Vec3 Fe = Vec3::Zero(), Me = Vec3::Zero();      // and from the vortices at the leading edges
    };

    // a panel of the surface at a time, for the sound: position, velocity, normal into the water, area, pressure without the hydrostatic one
    // u: velocity of the water, on permeable surfaces (coral_prop_permeable.h) and on blades in time, with what comes out of a cavity
    struct prop_surface {Vec3 y, v, n; double dS, p; Vec3 u = Vec3::Zero();};

    // a strip of a blade at a time, for its broadband sound: middle of its leading edge; at a quarter of the chord its velocity, the water over it
    // (relative to it, without what the propeller itself induces) and the unit vectors along the chord to the trailing edge and along the radius.
    // swept: propeller::swept over the number of blades, so the sum over the strips of all blades is that of the propeller
    // layer: only if they are asked for: on the face and on the back (the side of low pressure), at 0.97 of the chord, for at the trailing edge
    // itself the water of a potential flow stops. U 0: none, that is a side under a sheet cavity
    struct prop_strip {Vec3 y, v, W, e, s; double chord, span, thickness, r, swept; prop_layer layer[2];};

    class propeller
    {
    public:
        propeller(const prop_geometry&, const prop_settings&, bool unsteady=false);

        // steady at the speed of advance Va and n revolutions per second
        void steady(double Va, double n);
        // in time: velocity of the water at a point (frame of the propeller, not turning), without the propeller. It is averaged over the
        // circumference for the wake and the first solution. Called from several threads. It must be free of divergence, or the blades
        // are sources (coral_prop_inflow.h; prop_bem::flux)
        void start(const std::function<Vec3(const Vec3&)> &inflow, double n);
        // more water that comes to the blades, in time (turbulence, coral_prop_turbulence.h; free of divergence): asked for in every step at its
        // time(). It is not in the means of start(), the wake and water(). The hub does not feel it: with few panels it would
        // add false sound in the plane of the disc (up to 2.4 dB, README). What goes through the open roots of the blades leaves evenly through the hub
        void set_gust(const std::function<Vec3(const Vec3&)> &g) {gust_ = g;}
        // static pressure over rho at a point that does not turn minus that at the centre at the start, asked for in every step, for the computed cavity. Without it: the
        // depth of the point below the centre alone (gravity)
        void set_static(const std::function<double(const Vec3&)> &p) {static_ = p;}
        double speed_ratio() const {return ratio_;}             // mean speed of the water through the disc now over that at the start, with 'follow'
        void step();                                            // by 1/steps of a revolution
        double time() const {return t_;}
        void save(state_out&) const;                            // in time; load instead of start, with the same inflow
        bool load(state_in&, const std::function<Vec3(const Vec3&)> &inflow);
        double dt() const {return 1.0/(n_*set_.steps);}
        double rate() const {return n_;}
        double angle(int blade=0) const {return omega_*t_ + 2.0*M_PI*blade/geo_.blades;}

        prop_load_sum blade(int k) const;                       // of blade k
        prop_load_sum blades() const;
        prop_load_sum hub() const;
        double J() const {return va_/(n_*geo_.D);}              // va: mean over the disc
        double KT() const {return -blades().F(0)/(set_.rho*n_*n_*std::pow(geo_.D, 4));}
        double KQ() const {return blades().M(0)/(set_.rho*n_*n_*std::pow(geo_.D, 5));}
        double KT_potential() const {const prop_load_sum b = blades(); return -(b.F(0) - b.Ff(0) - b.Fe(0))/(set_.rho*n_*n_*std::pow(geo_.D, 4));}
        double KQ_potential() const {const prop_load_sum b = blades(); return (b.M(0) - b.Mf(0) - b.Me(0))/(set_.rho*n_*n_*std::pow(geo_.D, 5));}
        // the flow around the nose of a strip: load is its ua sqrt(2/rho)/Un (settings.edge); the suction [N] that the nose holds and that it loses; force and
        // moment of the vortex of the lost one, in the frame of sector 0. The pressures of the panels have this suction only with panels as small as the nose
        struct nose {double load = 0.0, held = 0.0, lost = 0.0;};
        nose leading_edge(int strip, int sector, Vec3 *force=nullptr, Vec3 *moment=nullptr) const;
        double drag(int strip) const {return cf_[strip];}       // friction of a strip over 1/2 rho v^2, v the velocity at the panel
        // with settings.lift: the angle [rad] by which a strip would have to be turned to lose as much lift; and how many of them had no solution of their section and took that
        // of a strip beside them
        double lost_angle(int strip) const {return lost_.empty() ? 0.0 : lost_[strip];}
        int strips_without_section() const {return without_;}
        double curved(int strip) const {return bend_.empty() ? 0.0 : bend_[strip];}            // the camber over the chord that its section got for the curved flow
        // radius of the line j of the wake over that where it left the blade, after the angle a
        double wake_radius(int j, double a) const;
        // pitch of the wake far behind over the diameter, per strip edge
        double wake_pitch(int j) const;
        int alignments() const {return nalign_;}

        std::vector<prop_surface> surface(bool with_hub=true) const;
        // the cavities: the panels of surface() with their sources, and as a volume and the force of the last two terms per strip (blade by
        // blade); empty without
        std::vector<int> cavity_panels(bool with_hub=true) const;
        std::vector<prop_volume> cavities() const;
        // bound to the blade at the radius r [m^2/s]. wetted: with a cavity, in the same flow without one, if keep_wetted() was called before the
        // start: a second run in time beside the first one, with the same matrices. It changes nothing in the first one
        double circulation(double r, int blade=0, bool wetted=false) const;
        void keep_wetted() {keep_ = true;}
        double cavity_volume(int blade) const {return sheet_ ? sheet_->volume(blade) : vapour_ ? vapour_->volume(blade) : 0.0;}
        double cavity_rate(int blade) const {return sheet_ ? sheet_->rate(blade) : vapour_ ? vapour_->rate(blade) : 0.0;}
        double cavity_area(int blade) const {return vapour_ ? vapour_->area(blade) : 0.0;}     // of the blade under a computed cavity [m^2]
        // the ring of a strip over the area of the disc (pi D^2/4) while there is a sheet cavity on it, however long; 0 without. The sum over the
        // strips, averaged over a revolution, is the part of the disc that a blade sweeps with a cavity,
        // integral of (r2^2 - r1^2)/2 over the angle over the disc, r1 to r2 the radii with a cavity
        double swept(int blade, int strip) const;
        double swept() const;                                   // of all strips now, mean over the blades
        const prop_vapour *vapour() const {return vapour_ ? &*vapour_ : nullptr;}
        bool cavitates() const {return sheet_ || set_.vapour;}
        Vec3 cavity_force(int blade) const {return cf6_.cols() ? Vec3(cf6_.middleCols(blade*lines(), lines()).rowwise().sum().head(3)) : Vec3::Zero();}
        const prop_sheet *cavity() const {return sheet_ ? &*sheet_ : nullptr;}
        // from the hub to the tip, each on all blades; axes that do not turn. layers: with their boundary layers, turbulent from the part 'trip' of the
        // chord on (< 0: where they become it by themselves); needs nu > 0
        std::vector<prop_strip> strips(bool layers=false, double trip=-1.0) const;
        // perturbation potential and velocity at a point that does not turn. wake: faded_wake() in place of that of the last step, for points not close to the propeller (coral_prop_bem.h)
        double potential(const Vec3 &X, const MatX *wake=nullptr) const;
        MatX faded_wake() const {return bem_.faded();}
        // revolutions after which the wake is full and the mean at its end is that of whole revolutions after the start: before that the far field is that of the start
        double settled() const {return set_.revs + 1.0;}
        // core: of the vortices behind the blades [m]; turned: with the blades turned further by this angle, the solution as it is; hub false: of the blades
        // and their wakes alone
        Vec3 velocity(const Vec3 &X, double core=0.0, double turned=0.0, bool hub=true, const MatX *wake=nullptr) const;

        const prop_geometry &geometry() const {return geo_;}
        const prop_settings &settings() const {return set_;}
        const prop_bem &flow() const {return bem_;}
        const std::vector<Vec3> &inflow() const {return vin_[0];}       // relative to the blade, of sector 0
        Vec3 water(const Vec3 &X) const {return inflow_ ? inflow_(X) : Vec3(va_, 0.0, 0.0);}     // the inflow at a point that does not turn
        long steps_done() const {return std::lround(t_*n_*set_.steps);}
        const prop_grid &hub_shape() const {return hub_;}

    private:
        prop_wake wake(int steps) const;
        struct wake_state {MatX ux, wt; std::vector<double> va; VecX far;};
        prop_wake wake(const wake_state&, int steps);           // in the shape of that state; the present one stays
        void more_wakes();                                      // those of side_ to the matrices
        double through() const;                                 // mean speed of inflow_ along the shaft through the disc
        void follow();                                          // the shape of the wake for the present inflow
        double align(MatX &ux, MatX &wt) const;
        VecX far_speed() const;                                 // of the present solution: mean velocity that it adds far behind, per strip
        void layer_friction();                                  // cf_ by the boundary layers of the steady solution
        // the loss of lift as a change of the camber: the inflow at a panel is turned in the plane of its strip, and the force of its pressure back, so that none of it is a drag
        Vec3 turned(int panel, const Vec3 &v, double way) const;        // way 1: the inflow, -1: a force
        void turn_inflow(std::vector<Vec3> &V, MatX &flux, int col) const;
        void set_axes();
        void make_sections();                                   // of all strips, for the present solution
        double lift_loss(std::vector<double> &turn);            // for the present circulation: the angles per panel; returns the largest change of lost_
        double edge(int j) const;                               // radius between the strips j - 1 and j: mean of leading and trailing edge
        void relative(const std::function<Vec3(const Vec3&)> &inflow);
        void set_cavity();                                      // at the present angle
        void cavity_forces();                                   // after the step
        void make_vapour();
        void set_vapour();                                      // its pressure at the present angle
        // through panel i of the inflow relative to the blades that are turned by R
        double flux(int i, const Mat3 &R, const std::function<Vec3(const Vec3&)> &inflow) const;
        prop_layer layer(int strip, int sector, int side, double trip) const;
        // the wall of a strip from the stagnation point at the leading edge on: way, speed, panel (-1: the point itself). false: there is none
        bool wall(int strip, int sector, int side, std::vector<double> &s, std::vector<double> &U, std::vector<int> &panel) const;
        void hold_vapour();                                     // where its cavities may begin, by the flow of the step before
        bool under(int strip, int sector, int side) const;      // is the face (0) or the back (1) under a computed cavity
        int lines() const {return set_.vapour && set_.vapour->face ? 2*set_.ns : set_.ns;}     // of cavities per blade
        void solve_steady(const std::vector<Vec3> &Vin, const MatX &flux);
        prop_load_sum load(int first, int last, int sector) const;

        prop_geometry geo_;
        prop_settings set_;
        prop_bem bem_;
        prop_grid blade_, hub_;
        bool unsteady_ = false;
        double va_ = 0.0, n_ = 1.0, omega_ = 1.0, t_ = 0.0;
        std::vector<double> cf_;                                // per strip
        std::vector<double> turn_, lost_, section_angle_;       // with lift: per panel of a blade (empty: none), per strip, per strip [rad]
        std::vector<Vec3> axis_;                                // along the span, per station of the chord and strip
        std::vector<std::optional<prop_section_flow>> sections_;
        std::vector<double> bend_;                              // camber of the curved flow, over the chord, per strip
        int without_ = 0;
        // velocities of the wake: at the ages age_ (angles), per edge of the strips
        std::vector<double> age_;
        VecX far_;                                              // with contract: far_speed() as the wake has it [m/s]
        MatX ux_, wt_;                                          // [m/s], ut/r [1/s]; ages x (ns + 1)
        std::vector<double> va_strip_;                          // inflow per edge
        int nalign_ = 0;
        wake_state side_[2];                                    // with 'follow': at the lower and the higher speed
        double through0_ = 0.0, ratio_ = 1.0;
        std::function<double(const Vec3&)> static_;
        std::function<Vec3(const Vec3&)> inflow_, gust_;
        std::vector<std::vector<Vec3>> vin_;
        MatX flux_;                                             // panels x sectors
        struct gauss {Vec3 x, a;};                              // 2 x 2 points and their area vectors per panel, on the bilinear surface
        std::vector<gauss> gp_;                                 // through its corners: neighbours have the same edges, so the body is closed
        std::optional<prop_sheet> sheet_;
        std::optional<prop_vapour> vapour_;
        bool keep_ = false;
        std::optional<prop_bem::moment> wet_;                   // the run without a cavity
        double above_ = 0.0;                                    // of the start: static pressure minus that of vapour with no cavity
        MatX mom_[3], cf6_;                                     // 6 x blades*strips: momentum in the cavities and its moment, [0] the last step;
                                                                // force on the water and its moment; axes that do not turn
    };
}

#endif
