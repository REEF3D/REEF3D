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
// REEF3D::CORAL: slamming of a ship's hull by the momentum theory of the sections (von Karman 1929, Wagner 1932): the part
// of the vertical force on a section that its changing immersion gives beyond the linear radiation and the Froude-Krylov
// pressure, per length
//   f(x, t) = K d(rho pi/2 c(z)^2)/dt V [V > 0: entering] + rho g (S(z) - S(h)) + r (m(h) - m(h0)) dV/dt + m(h0) (a(h) - a(h0)),
// h the submergence of the section's keel below the incident wave elevation, V the relative velocity, on the slab of water
// that runs along the hull at u, the water's velocity less the ship's: V = dh/dt + u dh/dx, dh/dx the trim of the hull
// against the water. At the crest of a wave of H/lambda = 0.1 the water runs aft at a third of the wave's speed, under a
// stern that is lifted: it is met there far slower than by dh/dt alone. A wedge that planes with the trim tau at U is one
// that falls at U sin(tau) cos(tau) (von Karman 1929). In small waves without speed the difference vanishes.
// a(h) is the waves' vertical acceleration at the mean draught (area over breadth) of the section as it is in the water,
// a(h0) as it is at rest, which the database's diffraction holds. c is the half breadth of the section at a
// height above its keel (the widest so far: a bulb counts with its breadth), S the area of the section below a height,
// z >= h the height of the water on the section, piled up:
//   - beside the section, by its shape: h = 2/pi int_0^pi/2 b(c sin a) da, b(y) the height of the bottom at the half
//     breadth y (Wagner's condition; pi/2 h for a wedge). The flare of a bow is wet to the deck edge when the still water
//     is far below it, and its force ends there. K, the force over Wagner's: wedges, similarity solution (Zhao & Faltinsen
//     1993), 0.86 at 10, 0.61 at 30, 0.50 at 40 degrees; the wedge with the section's pile-up at its breadth.
//   - ahead of the front, where the hull comes down with trim S against the water: 0.3 of the breadth along the bottom
//     (planing plates, Savitsky 1964), 0.3 B S in height, B the mean breadth over half the hull's beam behind the front;
//     exp(-distance/B) of it behind the front. A flat counter is reached by the water before it is at the still level.
//   The larger of the two, and no higher than the speed carries the water: r (1 - exp(-V^2/(2 g r))); none in waves that
//   hardly move the hull. None of these numbers is fitted.
// The third term: the momentum of the added mass changes with dV/dt as well. The database holds that force for the
// section at its draught h0 in still water, m(h0) dV/dt, at all times:
//   - a section above its draught has less, one in the air none (m = 0): what the database holds is taken off. A flat
//     stern that comes down through the air would else be pushed up before it touches the water.
//   - a section below it has more (the flare or the counter immersed). A bow that is slowed down while its flare enters
//     is relieved by it, and a section that is lifted out again is held back by the water: the force is a pull then.
//     r = 1 above the draught h0, 0.7 below it: twelve bow and stern sections in 2D REEF3D CFD, moved as in waves
//     (0.4 bow entering, 0.65 stern entering, 0.75 lifted out; the theory, which keeps the free surface flat, 1).
// m(h) = C rho pi/2 c(h)^2 with the coefficient C of the Lewis form of the immersed section (its breadth, depth and
// area, infinite frequency): a deep narrow V carries less than the flat plate of its breadth.
// On wall-sided sections at their draught the force vanishes (dc/dz = 0). A flat bottom (c jumping to its breadth at the
// keel) gives an impulse in this theory, which is not modelled: no force from it.
// A section stands for the hull over dx, on which the water's height differs by S dx: d(c^2)/dz is taken over that range.
// The sections are not alone: the water also goes along the hull, to the ends of the wetted length and from a part that
// enters to one that rises. The force of the sections f is therefore exchanged between them (set_.exchange),
//   q - d/dx(l^2 dq/dx) = f,   l = 0.85 c,   l dq/dn = -1.35 q at the ends of the wetted length,
// c the half breadth at the water surface, over the sections that are in the water (the database's part, which is taken
// off, over those at rest). Both numbers are from theory, not fitted: 0.85 from a cylinder whose cross motion varies as
// cos kx (exact: K1(kc)/(kc (K0(kc) + K1(kc)/kc)), 0.59 at kc = 1), 1.35 from the added mass of rectangular plates (0.58, 0.76,
// 0.83 of the strips' at length/breadth 1, 2, 3).
// 3D REEF3D CFD of a container ship's stern and bow that fall on the water as in steep waves,
// peak and impulse with the database's part over the CFD's: counter 0.96 and 0.77, at the same time (pileup 1: 1.17, 0.2 s
// late, 0.91), bow 0.88 and 1.00 (1.09 and 1.33: the flare went on pushing with the water at the deck edge).
// With a given pile-up factor p (1: von Karman, pi/2: Wagner's for a wedge) c is c(p h), K = 1 and nothing else is piled
// up: for a wedge of deadrise beta, f = rho pi p^2 h V^2/tan^2 beta.
// The force acts at the keel point of each section across the hull: upward, and turning with it, so that it has no moment
// about the hull's axis when the ship rolls. With generalized modes (set_modes) it acts also on the
// modal coordinates, Q_j = sum f dx u_jz(x): the excitation of whipping; the sections' height and velocity then include
// the modes' deflection.

#ifndef CORAL_HULL_SLAM_H_
#define CORAL_HULL_SLAM_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include"coral/hydro/coral_waves.h"
#include<array>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct hull_slam_settings
    {
        double rho = 1000.0;
        double speed = 0.0;           // the frame moves with the ship at U along +x
        double pileup = 0.0;          // 0: from the section's shape; > 0 that factor (1: von Karman, pi/2: Wagner's for a wedge), nothing else piled up
        double dt = 1.0e-3;           // the step of the central difference for D eta/Dt [s]
        bool exchange = true;         // the exchange of the water along the hull; false: strips
    };

    struct slam_section
    {
        double x = 0.0, y = 0.0, zk = 0.0;     // the keel point (global, the hull at the body's position at construction)
        double dx = 0.0;                       // the length of hull the section stands for
        std::vector<double> z, c;              // heights above the keel (ascending from 0) and half breadths
        // the half breadth and its slope at the height h above the keel (constant above the last height)
        void breadth(double h, double &cc, double &dc) const;
        // the added mass per length over rho at infinite frequency, the section immersed to the height h above its keel
        // (C pi/2 c^2, C of the Lewis form of the same breadth, depth and area; constant above the last height)
        double added_mass(double h) const;
    };

    class hull_slam : public load
    {
    public:
        hull_slam(const model&, int body, const std::vector<slam_section>&, std::shared_ptr<const wave_kinematics>,
                  const hull_slam_settings&, const std::string &name="slam");
        // nx sections of the hull's triangles (all of the hull with its freeboard) between its ends, nz heights each
        static std::vector<slam_section> sections(const std::vector<std::array<Vec3,3>> &tri, int nx, int nz);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void coupled_coordinates(std::vector<int> &c) const override {for(int q=0; q<nm_; ++q) c.push_back(c0_ + q);}
        // the hull flexible: uz[j][k] the vertical displacement of mode j at section k, the first of the modes' coordinates
        void set_modes(const model&, const std::vector<std::vector<double>> &uz, int coord0);
        void eval(const model&, double t, VecX &f) const override;

        // the force per length on each section [N/m] (h, V, dV: the submergence, the relative velocity and its rate, if given)
        std::vector<double> line_force(const model&, double t, std::vector<double> *h=nullptr, std::vector<double> *V=nullptr,
                                       std::vector<double> *dV=nullptr) const;
        const std::vector<slam_section> &sec() const {return sec_;}

        void channel_names(std::vector<std::string> &c) const override;
        void channel_values(const model&, double t, std::vector<double> &v) const override;

    private:
        std::string name_;
        int b_;
        std::vector<slam_section> sec_;
        std::vector<Vec3> s_;                  // the keel points, body frame
        std::vector<std::vector<double>> ma_;  // the added mass over rho at the heights of the section
        std::vector<double> m0_;               // and at its draught in still water (the hull at the body's initial position)
        double mass(size_t k, double h) const; // ma_ at the height h
        double mean_draught(size_t k, double h) const;   // the area over the breadth, immersed to h
        std::vector<double> cr_;               // the half breadth at the water line at rest
        void exchange(const std::vector<double> &c, std::vector<double> &f) const;   // along the wetted sections (c > 0)
        double xl_ = 0.85, xg_ = 1.35;         // its length over the half breadth, and the loss at the ends (theory, above)
        bool next(size_t k) const;             // sections k and k + 1 next to each other
        void slope(const std::vector<double> &h, std::vector<double> &s) const;      // of the hull against the water
        void rise(const std::vector<double> &h, const std::vector<double> &V, std::vector<double> &z) const;   // of the water ahead of the front
        void contact(const slam_section&);
        // the height of the water on the sections above their keels
        void level(const std::vector<double> &h, const std::vector<double> &V, std::vector<double> &z) const;
        static double table(const std::vector<double> &x, const std::vector<double> &y, double a);
        // at the heights of a section, the water piled up that high: its submergence in the undisturbed water, the
        // force over Wagner's, the area below
        std::vector<std::vector<double>> hc_, kf_, S_;
        double beam_ = 0.0;                    // the largest half breadth at the water line at rest
        double wr_ = 0.3;                      // the rise along the bottom over the beam (Savitsky 1964, above)
        double d2_ = 1.0e-3;                   // the step of the second difference for the rate of V [s]
        double pull_ = 0.7;                    // the part of the added mass' force below the draught (from CFD, above)
        std::shared_ptr<const wave_kinematics> w_;
        hull_slam_settings set_;
        int nm_ = 0, c0_ = -1;
        std::vector<std::vector<double>> uz_;
    };
}

#endif
