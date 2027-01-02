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
// REEF3D::CORAL: single armour wires that slide in a cable that bends (stress for the fatigue, io/coral_cable_fatigue.h).
//
// Every wire is an elastic bar that lies helically in the cable, whose cross-sections stay plane. A bend stretches it on the
// outer side and presses it on the inner one; it slides along its helix as far as the friction lets it:
//     force of the wire   F = E A (e_c + du/ds),   e_c = -r cos^2 a  c . e(theta),   theta = theta_0 +- x tan a / r
//     balance             dF/ds = tau,   tau = k (u - z),   |tau| <= q
// s along the wire, x along the cable, c the curvature vector, u the slip, z the slider of the dry friction; k gives a wire
// that sticks a decay length of half an element. In an even bend F is the friction of a quarter of a turn; where the bend changes
// along the cable (a buoyancy module, a bend stiffener) pull and push do not cancel over a turn, and the wire is pulled in
// from further away. The wires are held at both ends of the cable (armour fixed in the hang-off).
//
// Friction per length: the wires of a layer press on what is below by their turn around the cable, F_w sin^2 a / r per
// length (F_w = kT T A + F, the tension of the wire; 0 when it is slack), and carry the layers outside of them:
//     q = mu (F_w sin^2 a / r + 2 P),   P: the line load of all layers outside on one wire of this one
// and with a pressure p between the layers that is there without tension (from the making of the cable) + mu p 4 pi r / n.
//
// Solved implicitly at every step: the lowest point of a convex energy, Newton steps with a tridiagonal matrix, each cut to
// the lowest point along its direction. Without mass; independent of the length of the time step but for the path.
// The bending of the cable itself keeps its own friction moment (EI_stick, M_slip): the wires do not act back on it.
//
// Against strains measured on the armour of a riser in a bend stiffener (Lu et al. 2022, doi 10.1016/j.marstruc.2022.103275)
// and studies of a power cable: CORAL/validation/149, 154, 164, 166.

#ifndef CORAL_ARMOUR_WIRES_H_
#define CORAL_ARMOUR_WIRES_H_

#include<functional>
#include<vector>

namespace coral
{
    struct armour_layer
    {
        int n = 0;                      // wires
        double d = 0.0, r = 0.0;        // diameter of a wire, radius of the layer (to the middle of the wires) [m]
        double lay = 0.0;               // lay angle [rad], its sign the hand
    };

    class armour_wires
    {
    public:
        static constexpr double E = 2.05e11;        // steel
        static constexpr int per_layer = 8;         // wires followed in every layer
        static constexpr int per_turn = 20;         // elements in a turn of the wires

        // layers from the outside in; mu: friction, p: pressure without tension [Pa], kT: stress over the tension of the
        // cable [Pa/N]; s: places along the cable (rising; twice the same one at a junction of sections), its ends the ends
        // of the wires
        void open(const std::vector<armour_layer>&, double mu, double p, double kT, const std::vector<double> &s);
        // the next state of the cable: the curvature vector (u and w component, io/coral_cable_fatigue.h) and the tension at
        // the places s. The wires are without friction force at the first one. After it done(w) for every wire, on the
        // threads of core/coral_parallel.h
        void step(const std::vector<double> &cu, const std::vector<double> &cw, const std::vector<double> &T,
                  const std::function<void(int w)> &done=nullptr);

        int wires() const {return (int)w_.size();}
        int elements() const {return n_ - 1;}
        double place(int i) const {return s0_ + (i + 0.5)*dx_;}                       // the middle of element i [m]
        double angle(int w, int i) const;                                           // theta of wire w there [rad]
        double friction_stress(int w, int i) const {return w_[w].F[i]/w_[w].A;}       // [Pa]
        // the bend of the wire itself: the curvature of the cable towards it [1/m]
        double bend(int w, int i) const {return w_[w].cs[i]*ku_[i] + w_[w].sn[i]*kw_[i];}
        double tension(int i) const {return T_[i];}                                  // of the cable [N]
        const armour_layer &layer(int w) const {return layer_[w/per_layer];}
        // the largest friction stress in an even bend at the tension T (a quarter of a turn) [Pa]
        double even_bend_stress(int layer, double T) const;
        long not_converged() const {return bad_;}

        void save_state(std::vector<double>&) const;
        bool load_state(const std::vector<double>&, size_t &k);

    private:
        struct wire
        {
            double A, ds, EA, kt, rc;               // rc: r cos^2 a
            std::vector<double> cs, sn;             // of theta at the elements
            std::vector<double> u, z, F;
            std::vector<double> q, e, a, b, c, d, g, p;    // work
            long bad = 0;
        };
        void solve(wire&) const;
        double line_load(int layer, double T) const;       // of one wire inwards, without its friction force [N/m]

        std::vector<armour_layer> layer_;
        double mu_ = 0.0, p_ = 0.0, kT_ = 0.0, s0_ = 0.0, dx_ = 0.0;
        int n_ = 0;                                 // nodes
        std::vector<int> at_;                       // the place before each element, and the share of the next one
        std::vector<double> wt_;
        std::vector<double> ku_, kw_, T_, ku0_, kw0_;      // at the elements; at the start
        std::vector<wire> w_;
        long bad_ = 0;
        bool any_ = false;
    };
}

#endif
