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
// REEF3D::CORAL: the water under a thin sheet that floats on it (a shell on the free surface: floating solar, a mat, a very
// large floating structure). The pressure is constant per facet of the shell; the sheet follows the water (no gap).
//
// 1. Coupled with a resolved fluid that moves its own free surface under a given surface pressure (FNPF), one step of CORAL
//    per step h of the fluid. The added mass of a thin sheet is many times its own mass, so that a coupling that hands
//    loads and motions over once per step is unstable. Here
//    * the pressures act on the fluid with the weights of CORAL's generalized-alpha scheme: with the filtered pressure
//      P1 = ((1 - af) p1 + af p0 - am P0)/(1 - am), the fluid gets the impulse h ((1 - gamma) P0 + gamma P1) and the
//      moment h^2 ((1/2 - beta) P0 + beta P1), as a pressure linear in time over the step. Structure and added mass are
//      then one system in one implicit scheme, with its damping rho_inf of the high frequencies (a pressure constant over
//      the step would leave the shortest waves of a stiff sheet undamped: they grow out of the tolerance);
//    * the condition is that the water and the underside are at the same height at the end of the step, eta(P1) = z.
//    In the analysis of one wave (fluid RK3 or RK4) the step does not grow for any ratio of the structural to the added
//    mass (0 .. 100), any stiffness and any step the fluid itself can take, and it is second-order accurate.
//    The condition is reached by passes of the fluid step. A pass k gives eta_k with P1_k; CORAL's step then carries
//      P1 = P1_k + rho/(beta h^2) S^-1 (eta_k - z)
//    implicitly, S the linear flow under the sheet (coral_sheet_flow): the reaction of the water, its added mass, is part
//    of the equations of motion. With S exact and linear waves the next pass is the solution; with S wrong by the factor e
//    the distance shrinks by |1 - 1/e| per pass, and the interface quasi-Newton (core/coral_interface_qn) learns the rest.
// 2. By itself (static equilibrium, linear analysis, CORAL without a fluid): the hydrostatic pressure -rho g z (linear: also
//    above the water) and the added mass M_a of the sheet at infinite frequency (no waves).
//
// The force of a facet acts along its normal, in equal parts on its corners, with the hydrostatic pressure of a facet that is
// not level added (it only turns the facet back). The underside of the sheet is a constant
// distance (draft_offset) below the nodes. The pressure can be negative (the water holds a light sheet down over a
// trough: no air gets under it); no slamming, no water on top.
// At a free edge the water stands against the side of the sheet, from the underside to the surface beside it: p^2/(2 rho g)
// per length, horizontal, towards the sheet, p the pressure of the edge facet. In waves its mean is most of the drift force
// (a strip that reflects R and transmits T: E cg/c (1 + R^2 - T^2)). Coupled only, with the mean pressure of the last step,
// and without its still-water part (the mean pressure of the edges at the start): that has no resultant, and as a load on a
// sheet without thickness it would make a heavy soft one buckle, which the pressures around a real one do not.

#ifndef CORAL_SHEET_FLUID_H_
#define CORAL_SHEET_FLUID_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<cmath>
#include<string>
#include<vector>

namespace coral
{
    class sheet_fluid : public load
    {
    public:
        struct corner {int body; Vec3 s;};          // a point of a body (-1: the ground)
        using facet = std::vector<corner>;          // 3 or 4 corners in turn

        // depth <= 0: deep water; strip: the sheet spans a two-dimensional flow (x, z)
        sheet_fluid(const model&, const std::vector<facet>&, double rho, double draft_offset, double depth, bool strip,
                    const std::string &name="sheet");
        // the flow under the sheet in its current configuration (REEF3D: its density and depth, a 2D grid)
        void set_flow(const model&, double rho, double depth, bool strip);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.insert(b.end(), body_.begin(), body_.end());}
        void eval(const model&, double t, VecX &f) const override;
        bool has_tangent() const override {return true;}
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;
        void static_mode(const model&, double, bool on) override {static_ = on;}
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        int nfacet() const {return (int)facet_.size();}
        const std::string &label() const {return name_;}
        // the corners of the facets now, and the mean height of their undersides
        std::vector<std::vector<Vec3>> corners(const model&) const;
        VecX heights(const model&) const;

        // ---- the coupled step
        // from now on; the pressures at the start are the hydrostatic ones of the current configuration
        // am, af, gamma, beta: the weights of the time integrator
        void couple(const model&, double am, double af, double gamma, double beta);
        bool coupled() const {return coupled_;}
        // starts a step of size h: the first pressures P1 (extrapolated from the last steps)
        VecX begin(double h);
        // the state of the last pass: the fluid had the pressures P1 and stands at the heights eta at the end
        void pass(const VecX &P1, const VecX &eta);
        // the pressure of the fluid over the step for P1: a + b tau, tau = 0 .. 1
        void profile(const VecX &P1, VecX &a, VecX &b) const;
        // after CORAL's step with it: the pressures P1 of the shell, and the distances eta - z
        VecX pressure_end(const model&) const;
        VecX distance(const model &m) const {return eta_ - heights(m);}
        // the mean pressure over the last accepted step (output)
        const VecX &pressure() const {return pm_last_;}

        // the flow times f: an added mass in error by 1/f (tests of the coupling)
        void scale_flow(double f) {S_ *= f; Sinv_ /= f; SC_ /= f;}
        double size() const {return std::sqrt(area0_.sum());}
        const MatX &flow() const {return S_;}
        // added mass of a motion with the unit velocities w of the facets
        double added_mass(const VecX &w) const {return rho_*w.dot(area0_.asDiagonal()*(Sinv_*w));}

    private:
        // area vector (up) and its share of the corners
        static Vec3 area_vector(const std::vector<Vec3>&);
        static double within(int nv, int k, int l);
        VecX end_pressure(const model&) const;      // the pressures of the current configuration
        // a free edge: its two points, its facet, and the side of the facet (+1: left of a -> b seen from above)
        struct edge {int a, b, f; double side;};
        double edge_load(const model&, const edge&) const;      // [N/m]
        void vertical_acceleration(const model&, VecX&) const;

        std::string name_;
        std::vector<facet> facet_;
        std::vector<int> body_;                     // the bodies of the corners, once each
        std::vector<std::vector<int>> slot_;        // per facet corner its position in the list of points
        std::vector<corner> point_;                 // the corners, once each
        std::vector<edge> edge_;
        double pe0_ = 0.0;                          // the pressure of the edges in still water
        double rho_, offset_, h_ = 0.0;
        MatX S_, Sinv_;
        MatX SC_;                                   // S^-1 C, C the mean of the corners
        VecX area0_;
        bool static_ = false, coupled_ = false;
        int nstep_ = 0;
        double am_ = 0.0, af_ = 0.0, gam_ = 0.5, beta_ = 0.25;
        VecX p0_, P0_, Pold_;                       // at the start of the step: p, the filtered pressure P and that before
        VecX pk_, eta_, pm_last_;                   // the last pass; the mean pressure of the last step
        double h_last_ = 0.0;
    };
}

#endif
