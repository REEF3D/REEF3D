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
// REEF3D::CORAL: unilateral contact of a point of body a with a surface of body b (either may be the ground, -1), for
// operations with several bodies: fenders between ships, deck supports and grillages (a deck that lifts off and lands),
// mating cones (the leg mating units of a float-over, stabbing guides, a module on its guides).
//
//   Surfaces of b (they move with it):
//     plane   a point and the normal n towards a's side; optionally only a rectangle of it (the flat side of a hull)
//             gap  g = (p_a - p) . n - r
//     cone    a receptor with the axis e out of its mouth: a flat seat (centre p, radius R_s) and a wall of half angle
//             alpha up to the height H above the seat; with zeta along e and rho across it from p
//             wall  g = (R_s + zeta tan alpha - rho) cos alpha - r,   n = -cos alpha e_rho + sin alpha e
//             seat  g = zeta - r,                                      n = e
//             the wall is there below the mouth and while the pin's centre is inside of it: a pin that misses the mouth
//             passes the receptor without a force (channel <name>_in)
//   r: the free height of a fender in front of its mounting point, or the radius of a pin's round tip about p_a.
//
//   Normal force of each facet, with the compression d = -g > 0:   N = f(d) (1 + chi d') >= 0
//     f: k d^p or a table (coral_curve.h; a manufacturer's reaction-compression curve), chi [s/m] the dissipation of Hunt and
//     Crossley: no jump of the force at touch-down, none in tension.
//   Friction mu: the contact points of both bodies are tied by a tangential spring kt (default the stiffness of f) with
//     a damper ct (default 0.2 of critical with the reduced mass of the two bodies) up to mu N, then slide; the anchor
//     (one per facet, kept in both bodies' frames) follows at the end of each step, so a body at rest stays at rest.
//   Both bodies take the force at the same point of the surface.
//
// A compressed contact that slides off the edge of its rectangle (a hull side given too low for the change of draught) loses its force
// at once; the first time is reported.
//
// Static equilibrium: a contact with friction, closed (or open by less than 1 mm) at the start, holds tangentially, without the
// limit mu N; one without friction leaves its bodies free along the surface (moorings, hawsers or joints hold them).

#ifndef CORAL_CONTACT_H_
#define CORAL_CONTACT_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include"coral/structure/coral_curve.h"

namespace coral
{
    struct contact_surface
    {
        enum kind_t {plane, cone} kind = plane;
        Vec3 p = Vec3::Zero();              // global, configuration at the set-up: a point of the plane; the seat's centre
        Vec3 n = Vec3::UnitZ();             // normal of the plane towards a; the axis of the cone out of its mouth
        Vec3 along = Vec3::Zero();          // plane: a direction in it, with size: the rectangle about p
        double length = 0.0, width = 0.0;   // plane: along 'along' and across it (0: unlimited)
        double R_seat = 0.0;                // cone: radius of the wall at the seat
        double angle = 0.0;                 // cone: half angle from the axis [rad]
        double height = 0.0;                // cone: the mouth above the seat
    };

    struct contact_law
    {
        force_curve f;                      // normal force against compression
        force_curve f_seat;                 // cone: of the seat
        double r = 0.0;
        double chi = 0.0;                   // [s/m]
        double mu = 0.0;
        double kt = -1.0, ct = -1.0;        // < 0: defaults
    };

    class contact_load : public load
    {
    public:
        contact_load(const model&, int a, const Vec3 &pa, int b, const contact_surface&, const contact_law&,
                     const std::string &name="contact");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(a_); b.push_back(b_);}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        void static_mode(const model&, double t, bool on) override;
        double potential(const model&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        // facet 0: the plane or the cone's wall, 1: the cone's seat
        double gap(const model&, int facet=0) const;
        double normal_force(const model&, int facet=0) const;
        Vec3 friction_force(const model&, int facet=0) const;       // on body a, global

    private:
        struct facet_state
        {
            bool there = false;             // the pin is in front of the facet
            double g = 0.0, N = 0.0;
            Vec3 n = Vec3::Zero(), pc = Vec3::Zero(), Ft = Vec3::Zero();
        };
        struct anchor {bool on = false; Vec3 sa = Vec3::Zero(), sb = Vec3::Zero();};    // the tied points, body frames

        void geometry(const model&, int facet, facet_state&) const;
        void forces(const model&, int facet, facet_state&) const;
        void set_anchor(const model&, int facet, const facet_state&, const Vec3 &d);
        int nfacet() const {return s_.kind == contact_surface::cone ? 2 : 1;}
        const force_curve &curve(int facet) const {return facet ? c_.f_seat : c_.f;}

        std::string name_;
        int a_, b_;
        contact_surface s_;                 // p, n, along in the frame of b (p from its centre of gravity)
        contact_law c_;
        Vec3 sa_;
        anchor h_[2];
        bool static_ = false;
        bool closed_[2] = {false, false}, told_ = false;    // at the last step; the warning given
    };
}

#endif
