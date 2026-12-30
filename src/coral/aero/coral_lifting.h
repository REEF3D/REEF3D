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
// REEF3D::CORAL: lifting surfaces: sails, wing sails and rotor sails in the wind, keels, rudders, daggerboards and
// hydrofoils in the water; the loads by a nonlinear lifting line, all surfaces of one medium solved together.
//
// A surface is a straight quarter-chord line from its root to its tip on a body, cut in n elements (cosine spacing),
// with a chord, a twist and a section. s: the unit vector along the line, turned upwards (s_z >= 0). The section
// turns about it by the control angle delta (positive counterclockwise seen against s, for a mast: from above) from
// the body's forward direction. Per element, with the velocity V of the medium relative to the element, normal to s:
//   x_c the chord line towards the trailing edge, y_c = s x x_c,  alpha = atan2(V.y_c, V.x_c)
//   lift along s x V, drag along V
// Each element carries a horseshoe vortex: bound along the quarter-chord line, its two legs leaving the nodes along
// the undisturbed relative flow (to infinity). Circulation (positive for a lift along s x V) from the section:
//   Gamma = 1/2 |V| c cl(alpha, Re)      (rotor: 1/2 |V| D cl(k), k = |omega| R/|V|, its sign from the sense of rotation)
//   V = V_inf - v_body + the velocities induced by all horseshoes
// solved by Newton's method for all elements at once (from the last step's circulation; at the start from the
// attached flow, cl held at its largest value; where Newton jumps or fails, by an implicit relaxation from the same
// start). alpha is that of the flow at the three-quarter chord point (Pistolesi), with the induced velocities of all
// surfaces; of the own ones the endless straight vortex is taken off, which the section's polar holds already. So the
// lift of short surfaces (keels, rudders) is that of a lifting surface (Weissinger; within 2 % of a vortex lattice at
// an aspect ratio of 2, where the classical lifting line is 20 - 27 % too high), and slender ones keep that of the
// lifting line. The speed and the direction of the force are taken at the quarter-chord line (Kutta-Joukowski, so
// that the interaction itself makes no drag), and is bounded: as it is up to 1.5 times that of the undisturbed flow, never
// above twice. The legs leave at least 30 deg off the span. Both do nothing on a sail that works; without them short elements
// can hold themselves (a knock-down, the wind along the mast). At other
// surfaces the bound vortex has a core of 0.1 chord and the legs one of the longest element of their surface (at
// least 0.1 chord; those of a rotor its radius): the sheet behind a sail stays smooth where it passes another one.
// Force per length: rho Gamma s x
// V + 1/2 rho c cd |V| V.
// Behind stall (d cl/d alpha < 0) a lifting line with local sections has many solutions, with jumps from element to
// element. The separation of a wing is not local: the loss of lift behind stall, cl_max - cl(alpha), is taken at the
// angle of attack averaged along the surface with a Gaussian of one chord, as a mean of directions (so are cd and cm where it acts).
// It removes the jumps, does not depend on the number of elements and leaves the attached flow as it is; polars that
// drop by more than about 0.1 per degree may still give stall cells of a few chords. In deep stall (a sail across the
// wind, or in reversed flow) there is no lifting wake: the strength of the vortices fades from the section's
// circulation at 30 deg of incidence to zero at 55 deg, the forces stay those of the polar; the own legs then have a core, up
// to 0.05 chord; those of a rotor always one of 0.25 D: it sheds a wake as thick as itself. In time both follow with
// Oye's lag, 6 c/(2 V) (coral_unsteady_aero.h).
// Sections (lift_section): polars (coral_airfoil.h); rotor tables cl, cd [, cp] against the spin ratio; 'whole': the
// coefficients are those of the whole surface (a wind tunnel's, a full-scale rotor's), with its induced drag and tip
// loss in them: the surface then does not feel its own horseshoes, only those of the others (the way to go for rotors:
// from section data the separation at their ends and their end plates are missing, and the drag comes out too high); 'flip': a sail that
// changes its camber with the tack (cl odd, cd even in alpha).
// Plane z = z_p: the water surface or a deck as a wall (images of the horseshoes), a free surface at high Froude
// number (images of the opposite sign, for foils close below it), or none. Legs then leave horizontally.
// A surface that crosses the plane is cut there; the gap between its end and the plane closes over 0.15 chord. Foils in
// waves: each surface has its own plane, at the height of the water at its middle element (z_p is over the still water level).
// pivot: root and tip are the line about which the surface turns, at this fraction of the chord (default 0.25, the
// quarter-chord line itself; a square sail 0.5, a jib on its stay 0): the quarter-chord line then moves with the angle.
// Controls (once per converged step, held during it): a fixed angle or one from a table; incidence: the sail trimmed
// to a given angle to the apparent wind at its area centre, on the side that drives the body forwards (its sign: the
// side it drives to); helm: an autopilot on the body's heading; a rotor's speed, or its spin ratio to the apparent
// wind (sense of rotation: driving forwards). rate and limits apply to them.
// Unsteady flow (unless quasi-steady is asked for): the added mass pi/4 rho c^2 of a section, less the loss at the ends,
// AR/sqrt(1 + AR^2), in the acceleration of the mid-chord point relative to the water (a keel's in sway and roll), and
// the lag of the circulation: the incidence of the undisturbed flow acts with Jones' functions of finite wings. The angle of
// attack holds the turning of the body, r c/(2 V). For wings in heave within 5 % and 4 deg of an unsteady vortex lattice at
// aspect ratios of 2 and 6 and omega c/(2 V) up to 0.4. The turning rate of the controls is left out of the added mass,
// as is the added mass of rotors. Left out are the hull's or superstructure's effect on the wind, and the
// aeroelastic shape of soft sails.
// Soft sails by their shape (sections from foot to head): coral_sail_lattice.h; each element with the polar of its camber
// (a family of polars), and the pressure over the cloth.
// Viscous wakes: the drag of an element without its induced drag leaves a wake that slows the flow at the elements of the
// other surfaces behind it. Momentum thickness theta = c cd |V|^2/(2 U^2); with the coefficients of a whole surface cd less
// cl^2/(0.83 pi AR), with which a rotor leaves no wake from a spin ratio of 2 on, as measured (Bordogna, thesis TU Delft
// 2020, fig. 5.9). Profile across: a Gaussian, its half width that of plane turbulent wakes, 0.30 sqrt(theta x)
// (Sreenivasan & Narasimha 1982), from a quarter of the element's width across the flow on, its depth from the momentum;
// along the span spread by the same Gaussian; the mean over the width of the element in it. It leaves the rear of a rotor, the trailing
// edge of a sail (stalled: the middle of the chord), along the undisturbed flow, moved sideways by the velocities of all
// horseshoes. A steady wake that follows the loads with the time of its way, taken from the last converged step.
// Behind a propeller (set_slipstream, from io/coral_slipstream.h): its velocities at the quarter-chord line and at three quarters of the chord come to the
// undisturbed flow, a force on the thickness to the forces. The stream is not wide: what its edge does to the velocities that the elements of the surface
// induce on each other (coral_stream_edge.h) comes to them, and where the water runs with Ui at an element and Uj at the vortex, Uj/Ui times as large.
// The medium is a wind_inflow: CORAL's wind for sails; for foils a current and the orbital velocity of the waves at the
// elements (CORAL's waves, or the resolved fluid of REEF3D sampled there); later the resolved air of REEF3D.

#ifndef CORAL_LIFTING_H_
#define CORAL_LIFTING_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_body.h"
#include"coral/aero/coral_airfoil.h"
#include"coral/aero/coral_sail_lattice.h"
#include"coral/wind/coral_wind.h"
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct lifting_section
    {
        std::string name;
        bool rotor = false;                 // a rotating cylinder: k, cl, cd, cp below; else the polars of af
        bool whole = false;                 // coefficients of the whole surface, not of a section
        bool flip = false;                  // camber changes with the tack
        double belly = 0.0;                 // +-1: the side of the camber of a sail of cloth (instead of flip): cl(a) = belly cl(belly a)
        bool thin = false;                  // no friction: thin parabolic sections, cl = 2 pi sin(a + 2 camber)
        airfoil af;
        std::vector<std::pair<double, airfoil>> family;     // polars of sections with this camber (of the chord), increasing
        std::vector<double> k, kl, kd, kp;  // spin ratio (increasing), cl, cd, cp = P/(1/2 rho D L V^3)

        // rows k cl cd [cp]; '#' and '!' start comments
        static bool read_rotor(const std::string &file, lifting_section&, std::string &msg);
        // coefficients (cp in cm for a rotor)
        airfoil_coef coef(double x, double re) const;
        // the section with this camber between those of the family (without one: itself), at the same angle of attack
        lifting_section with_camber(double) const;
        static lifting_section frictionless();
        double a_min = -3.2, a_max = 3.2;   // the angles of the largest negative and positive cl below 35 deg
        void find_stall();
        // polars that do not reach +-180 deg: beyond their ends over (within some 10 deg) to a flat plate, cl = sin 2a,
        // cd = 2 sin^2 a; returns the smallest |angle| of an end [rad], 0: nothing to do
        double complete();
    };

    struct lifting_control
    {
        enum kind_t {fixed, table, incidence, helm, spin} kind = fixed;
        double value = 0.0;                 // angle [rad] or speed [rad/s] (fixed), incidence [rad], heading [rad], spin ratio
        std::vector<double> t, v;           // table: angle [rad] or speed [rad/s]
        double Kp = 0.0, Kd = 0.0, Ki = 0.0;     // helm: delta = Kp (psi - psi_ref) + Kd r + Ki int
        double rate = 0.0;                  // largest change per second, 0: none
        double limit = 0.0;                 // largest |angle| or |speed|, 0: none
    };

    struct lifting_surface
    {
        std::string name;
        int body = -1;
        Vec3 root = Vec3::Zero(), tip = Vec3::UnitZ();       // quarter-chord line, global at the set-up
        std::vector<double> eta, chord, twist;               // stations along it (0 .. 1), linear in between; twist [rad]
        sail_sections shape;                                 // of a soft sail: root, tip, eta, chord and twist follow from it
        int panels = 10;                                     // along its chord, for the pressure
        double pivot = 0.25;                                 // the chord fraction of the line root - tip, about which it turns
        bool unsteady = true;                                // added mass and the lag of the circulation
        int n = 20;
        double nu = 1.5e-5;                                  // for the Reynolds number of the polars
        lifting_section section;
        lifting_control control;
        double mean_chord() const;
    };

    enum class image_plane {none, wall, free_surface};

    // the velocity induced at p by a horseshoe of unit circulation: from infinity to a, a to b, b to infinity, the legs
    // along the unit vectors ua and ub; core, core_bound: radii of the cores of the legs and of the bound part (0: none);
    // wa, wb: weights of the legs
    Vec3 horseshoe_velocity(const Vec3 &p, const Vec3 &a, const Vec3 &b, const Vec3 &ua, const Vec3 &ub, double core,
                           double core_bound=0.0, double wa=1.0, double wb=1.0);
    // a straight vortex from a to b, and one from a along the unit vector u to infinity
    Vec3 vortex_segment_velocity(const Vec3 &p, const Vec3 &a, const Vec3 &b);
    Vec3 vortex_leg_velocity(const Vec3 &p, const Vec3 &a, const Vec3 &u);
    // the direction u of a leg at least 30 deg off the span s; level: u is horizontal and stays so; x: the side for a flow
    // exactly along the span
    Vec3 lifting_leg(const Vec3 &u, const Vec3 &s, bool level, const Vec3 &x);

    // what a propeller ahead does to a surface (global axes)
    struct slipstream_effect
    {
        std::vector<Vec3> p, q;                              // per element: velocity added at the quarter-chord line and at three quarters of the chord
        std::vector<double> speed;                           // of the water along the stream over that outside, with which the edge is computed
        std::vector<Vec3> F;                                 // force on the thickness
        std::vector<Vec3> edge_p, edge_q;                    // n x n: velocity at element i from the edge for the vortex j of strength 1; empty: no edge
        bool empty() const {return p.empty();}
    };

    class lifting_system : public load
    {
    public:
        lifting_system(std::shared_ptr<const wind_inflow>, double rho, image_plane, double z_plane, const std::string &name);
        void add(const model&, const lifting_surface&);
        int size() const {return (int)sf_.size();}

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int>&) const override;
        bool static_refresh(const model&, double t) override;
        int static_repeats() const override {return any_flexible() ? 60 : 8;}
        void initialize(const model&, double t0) override;
        void static_mode(const model&, double t, bool on) override;
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;
        void tubes(const model&, std::vector<tube_shape>&) const override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;

        struct surface_result
        {
            Vec3 F = Vec3::Zero(), M = Vec3::Zero();         // global; the moment about the body's centre of gravity
            Vec3 U = Vec3::Zero();                           // undisturbed relative flow, area mean
            double CL = 0.0, CD = 0.0;                       // F across and along U (normal to the span) over 1/2 rho U^2 S
            double P = 0.0;                                  // rotor: shaft power
            double alpha = 0.0;                              // the chord's angle to U at the area centre [rad]
        };
        struct result
        {
            std::vector<surface_result> s;
            VecX gamma;                                      // strength of the horseshoes, per element, surface by surface
            std::vector<Vec3> F, M, P;                       // per element: force, moment, its point
            std::vector<double> alpha;                       // effective angle of attack (rotor: spin ratio)
            std::vector<double> drop;                        // loss of lift behind stall
            std::vector<double> wake;                        // vortex strength over the section's circulation
            std::vector<double> inc, lag;                    // incidence of the undisturbed flow, its lagging part
            std::vector<Vec3> slow;                          // 'wakes': what the wakes of the other surfaces take off the flow
            std::vector<double> delay;                       // and the time of their way
            // for the pressure over the sails (coral_sail_lattice.h): the section's circulation, the speed, cm and whether the polar
            // has one, the part of the element that the plane leaves, and the horseshoes
            std::vector<double> circ, speed, cm, cut;
            std::vector<char> has_cm;
            struct vortex {Vec3 a, b, ua, ub; double rc, rb, wa, wb;};
            std::vector<vortex> v;
            std::vector<double> plane;                       // height of the plane of each surface
            int iterations = 0;
            double residual = 0.0;                           // largest |residual| / largest |Gamma|
            bool converged = true;
        };
        void solve(const model&, double t, result&, bool wakes=false) const;

        // of surface i, held until it is given again (also over initialize; not in the saved state)
        void set_slipstream(int i, const slipstream_effect &e) {sf_[i].jet = e;}
        double mirror() const {return plane_==image_plane::none ? 0.0 : plane_==image_plane::wall ? 1.0 : -1.0;}     // sign of the images in the plane

        double control(int i) const {return u_[i];}
        void set_control(int i, double u) {u_[i] = u;}
        const lifting_surface &surface(int i) const {return sf_[i].d;}
        // elements for the output (coral_shape.h): the quarter-chord nodes, chord direction (leading edge) and chord
        // node: ends of the elements, mid: their control points, on the quarter-chord line
        struct planform {std::vector<Vec3> node, chord, mid, mid_chord; std::vector<double> c, mid_c; int body; bool rotor;};
        planform shape(const model&, int i) const;
        // the sails with a shape: the grid of the cloth at the angle u, and the pressure over it from the last converged step
        // on (friction false: the vortex lattice alone, without the sections)
        std::vector<Vec3> cloth(const model&, int i, double u) const;
        void pressures(const model&, double t, std::vector<sail_sheet>&, bool friction=true) const;
        void pressures(const model&, double t, const result&, std::vector<sail_sheet>&, bool friction) const;
        // surface i (with a shape) is a sail of cloth: its shape follows the cloth, its loads go onto the cloth
        void set_flexible(int i, std::shared_ptr<flexible_sail> f) {sf_[i].flex = std::move(f);}
        bool flexible(int i) const {return (bool)sf_[i].flex;}
        double control_at(int i, double t) const;            // a table at t, else the committed value
        double time() const {return tc_;}
        long failed() const {return nfail_;}

    private:
        struct surf
        {
            lifting_surface d;
            int i0 = 0;                          // first element
            std::vector<Vec3> node, mid;         // on the line root - tip, body frame
            std::vector<double> c, cn, tw, twn, w;           // chord and twist at the mid points and nodes, element length
            Vec3 s, x0;                          // span (upwards) and the chord direction at angle 0 (leading edge), body frame
            double sgn = 1.0;                    // +1: root to tip along s
            double area = 0.0;
            Vec3 centre;                         // area centre, body frame
            sail_cloth cloth;                    // relative to the nodes, body frame, at the angle 0
            double tw0 = 0.0, made = 1.0;        // by its shape: the mean twist, the side of its belly (+1: s x x_c)
            double side = 1.0;                   // +1 as given, -1 its mirror image, on the other tack
            std::vector<lifting_section> sec;    // with the camber of each element; empty: d.section
            // cloth: its velocity relative to the body, at the grid of 'cloth' and at three quarters of the elements (global)
            std::shared_ptr<flexible_sail> flex;
            std::vector<Vec3> vel, vq;
            sail_sections last;                  // the rows of the last update
            slipstream_effect jet;               // behind a propeller
        };
        void build(const model&, surf&) const;                       // everything that follows from d
        void follow(const model&);                                   // the shapes of the sails of cloth
        void blow(const model&, double t, const result&, bool steady);     // the pressure onto them
        bool any_flexible() const;
        void sheets(std::vector<sail_sheet>&, std::vector<int> &own, int &n) const;
        void tack(const model&, surf&, int i, double t, double da);
        double target(const model&, const surf&, int i, double t, double dt) const;
        Vec3 chord_dir(const surf&, const Mat3 &R, double angle) const;
        Vec3 quarter(const surf&, const Vec3 &p, double c, double angle) const;

        std::shared_ptr<const wind_inflow> flow_;
        double rho_;
        image_plane plane_;
        double zp_;
        std::string name_;
        std::vector<surf> sf_;
        int n_ = 0;
        std::vector<double> u_, integ_;          // control value per surface, the autopilot's integral
        VecX gam_;                               // committed circulation: the start of the iteration
        std::vector<double> drop_, wake_;        // committed loss of lift behind stall and part of the lifting wake
        std::vector<double> inc_, lag_;          // committed incidence of the undisturbed flow and its lagging part
        std::vector<Vec3> def_;                  // what the viscous wakes of the other surfaces take off the flow
        bool static_ = false;
        double tc_ = 0.0;                        // time of the committed state
        bool started_ = false;                   // after initialize; before it steady
        mutable long nfail_ = 0;
    };

    // a uniform stream (a current): the medium of foils
    class uniform_inflow : public wind_inflow
    {
    public:
        explicit uniform_inflow(const Vec3 &U) : U_(U) {}
        Vec3 velocity(const Vec3&, double) const override {return U_;}
        double hub_speed(double) const override {return U_.norm();}

    private:
        Vec3 U_;
    };
}

#endif
