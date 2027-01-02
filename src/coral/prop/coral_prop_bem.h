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
// REEF3D::CORAL: potential flow around lifting bodies with Z-fold symmetry about the x axis (blades and hub of a propeller, Z = 1:
// a wing), steady and in the time domain, by a panel method for the perturbation potential phi (Morino and Kuo 1974).
//
// In the frame of the body, n into the fluid, Vin the inflow relative to the body (without the body):
//   2 pi phi(P) = int_B [ phi d/dn 1/r - 1/r dphi/dn ] dS + int_W mu d/dn 1/r dS,      dphi/dn = -Vin.n
//   p/rho = 1/2 |Vin|^2 - 1/2 |Vin + grad phi|^2 - dphi/dt         (dphi/dt in the frame of the body; no hydrostatic pressure)
// In time with sources q on the body (a cavity, coral_prop_cavity.h): dphi/dn = -Vin.n + q. They may depend on V0, the velocity along the
// surface without the part that they induce on the body themselves: their effect on V0 through the circulation is repeated until it stays.
// (With their own part a layer of the thickness h would answer to a wave number k by h k, without end; in truth its velocity falls across
// the layer and the answer is 1 - exp(-h k). Without it the error is of second order in h.)
// phi and dphi/dn are constant per panel. A panel is four triangles around a point on the curved surface, where the equation holds: the
// dipole integral is their solid angle, exact, so a closed body stays closed; the source integral that of the flat panel.
// Exact at any distance: the equations of the two sides of a thin blade differ little, and what a formula for distant panels leaves out
// changed the lift of a wing 4 % thick by a third on fine grids. The own solid angle comes from the closed surface.
//
// Kutta condition: equal pressure on the two panels at the trailing edge of every strip, by Newton's method for the jump of phi in the
// wake, dphi(strip); its start is Morino's condition (jump = difference of phi between the two panels).
// With set_edge() at the edge itself, from two panels on each side (trailing_edge_law): the same limit with many panels, nearer to it with few.
// Wake: strips of dipoles behind the trailing edge, on given surfaces. Steady: mu = dphi. In time: what leaves the trailing edge
// moves by one row per time step, mu(row r) = (dphi(n-r) + dphi(n-r-1))/2; behind the last row the 'far' wake has the mean over the
// last 'period' rows. The first row is divided towards the trailing edge, with mu linear from dphi(n) to dphi(n-1): with its mean half
// of the change would be a vortex on the trailing edge (error like dt^0.65, now dt).
//
// Symmetry: sector k is sector 0 turned by 2 pi k/Z about x. The influence matrix is block-circulant; the discrete Fourier transform
// over the sectors gives Z separate systems of the size of one sector (complex conjugate in pairs), exactly, for any inflow.
// All vectors of a sector are given in the axes of sector 0.
//
// grad phi on the surface: quadratics through three panel centres in the two directions of the grid.

#ifndef CORAL_PROP_BEM_H_
#define CORAL_PROP_BEM_H_

#include"coral/core/coral_state.h"
#include"coral/core/coral_types.h"
#include"coral/prop/coral_prop_geometry.h"
#include<Eigen/LU>
#include<complex>
#include<functional>
#include<memory>
#include<vector>

namespace coral
{
    struct prop_panel
    {
        Vec3 q[4];
        Vec3 c, m;                  // the panel's point, on the true surface; centroid
        Vec3 a, n;                  // area vector and its direction
        double S = 0.0, size = 0.0;
        void set(const Vec3 &q0, const Vec3 &q1, const Vec3 &q2, const Vec3 &q3, const Vec3 *mid=nullptr);
        // int 1/r dS and int d/dn 1/r dS at P; own: P is c, only the first
        void potential(const Vec3 &P, double &s, double &d, bool own=false) const;
        // their gradients with respect to P; core a: the velocity of the edges times 1 - exp(-h^2/a^2), h the distance from the edge
        // (Lamb, Oseen). It still turns around the edge only, so the field stays free of divergence, and 4 a away 1e-7 of it is missing:
        // the part of the harmonics falls exponentially with the distance, a core with a tail (h^-4) would cover it
        void gradient(const Vec3 &P, Vec3 &gs, Vec3 &gd, double core=0.0) const;
    };

    struct prop_wake
    {
        prop_grid near, far;        // i downstream from the trailing edge, j as that of the blade; far may be empty
    };

    class prop_vapour;

    class prop_bem
    {
    public:
        // the panels of sector 0: the blade (i around the section from the lower trailing edge over the leading edge to the upper one,
        // the last and the first i-line are the trailing edge; j along the span), then other grids. The surface of all sectors is closed
        void set_body(const prop_grid &blade, const std::vector<prop_grid> &other, int Z, bool unsteady);
        void set_wake(const prop_wake&, bool unsteady);
        // in time, after set_wake: another shape of the wake with as many rows; potential() and gradient() away from the blades stay with that of set_wake. mix: what the
        // wake does to the blades is the sum over the shapes with these weights (the first: that of set_wake), until it is called again; a weight of 1 alone: as without
        void add_wake(const prop_wake&);
        void mix(const std::vector<double> &weight);

        int sectors() const {return Z_;}
        int panels() const {return (int)pan_.size();}           // of a sector
        int strips() const {return ns_;}
        int rows() const {return nr_;}
        const std::vector<prop_panel> &panel() const {return pan_;}
        const prop_grid &blade() const {return blade_;}
        const prop_grid &wake() const {return near_;}           // its rows near the blades
        bool on_blade(int i) const {return i < blade_.panels();}

        // steady flow, the same in all sectors: Vin at the panel centres of a sector. Returns the largest pressure difference at the
        // trailing edge over 1/2 rho |Vin|^2. kutta false: Morino's condition. flux: volume flux of the inflow through the panels (panels x 1,
        // in time: x sectors); without it that of the velocity at the centre, whose sum over a closed body is not 0 if Vin varies
        double steady(const std::vector<Vec3> &Vin, bool kutta=true, const MatX &flux=MatX());

        // in time: from the last steady solution (its dphi in the whole wake), or from rest (no wake). period: rows of a revolution
        void start(double dt, int period, bool from_rest=false);
        // per sector. sources: q (panels x sectors, 0 before the call) [m/s] for V0, sector by sector
        typedef std::function<void(const std::vector<Vec3> &V0, MatX &q)> source_function;
        double step(const std::vector<std::vector<Vec3>> &Vin, const MatX &flux=MatX(), const source_function &sources=nullptr);

        // the same with a cavity that follows from the pressure (coral_prop_vapour.h)
        double step(const std::vector<std::vector<Vec3>> &Vin, const MatX &flux, prop_vapour&);

        // the solution, per sector (after steady() all are the same) and panel
        const MatX &phi() const {return phi_;}
        const MatX &jump() const {return jump_;}                // strips x sectors
        double pressure(int panel, int sector) const {return p_(panel, sector);}                // p/rho
        const Vec3 &velocity(int panel, int sector) const {return v_[(size_t)sector*pan_.size() + panel];}     // Vin + grad phi, with q n
        double source(int panel, int sector) const {return q_.size() ? q_(panel, sector) : 0.0;}              // q
        int repeats() const {return repeat_;}                   // of the last step, for the sources
        // perturbation potential and velocity at a point in the fluid, from all sectors and wakes; in the axes of sector 0
        // wake: in place of the strengths of the wake, those of faded()
        double potential(const Vec3 &P, const MatX *wake=nullptr) const;
        // most: of the first panels only (the blade is before the hub), and the wakes
        Vec3 gradient(const Vec3 &P, double core=0.0, int most=-1, const MatX *wake=nullptr) const;
        // the strengths of the wake in time, with their changes from row to row fading into the mean over the last 'period' of its rows. What ends at once is a force on the
        // water there, as large as the changing one of the blades or larger; spread over whole periods it cancels. For points that are not close to the propeller
        MatX faded() const;
        int newton_steps() const {return newton_;}
        // the same as a linear function of the strengths of a sector: phi, dphi/dn of the panels, then dphi at the trailing edge and per
        // row and strip of the wake, the far wake last. influence: per unit strength of sector 0 at P (its axes), phi and grad phi
        int strengths() const {return 2*panels() + (nr_ + 2)*ns_;}
        void strengths(MatX&) const;                            // strengths() x sectors
        void influence(const Vec3 &P, double core, std::vector<double> &phi, std::vector<Vec3> &grad) const;
        // net volume flux out of the body without the sources q [m^3/s]: 0, or the inflow is not free of divergence
        double flux() const;
        // the last strips (at the tip) that keep Morino's condition
        void set_tip(int strips) {tip_ = strips;}
        // equal pressure at the trailing edge itself and not at the centres of the panels there. Not for step() with a prop_vapour
        void set_edge(bool on) {edge_ = on;}
        bool at_edge() const {return edge_;}
        double edge_law(int strip) const {return law_[strip];}

        // what a step changes. Two runs in time with the same matrices: keep one in 'moment', swap before and after its step
        struct moment
        {
            MatX phi, sig, jump, p, q, phi1, phi2, mu, mu1;
            std::vector<MatX> hist;
            std::vector<Vec3> v;
            int repeat = 0, nstep = 0, newton = 0;
        };
        moment now() const {return {phi_, sig_, jump_, p_, q_, phi1_, phi2_, mu_, mu1_, hist_, v_, repeat_, nstep_, newton_};}
        void swap(moment&);

        // the history of a run in time; load: after set_body and set_wake with the same grids
        void save(state_out&, bool sources=false) const;        // sources: the run has some
        void load(state_in&, bool sources=false);

    private:
        friend class prop_vapour;
        // ta, tb: directions along i and j; b: weights of the derivative along tb; ds: length from the panel before along i (0: none)
        struct stencil {int k[6]; Vec3 w[6]; Vec3 ta, tb; double b[3]; double ds;};
        void gradients();
        void trailing_edge_law();
        MatX solve(const MatX &b) const;                        // N x Z right-hand sides
        MatX begin(const std::vector<std::vector<Vec3>> &Vin, const MatX &flux, double &cdt, MatX &old);      // of a step: phi without
                                                                // the present jump and sources; dphi/dt = cdt phi - old
        void finish();
        double kutta(const std::vector<std::vector<Vec3>> &Vin, const MatX &base, const std::vector<MatX> &G, bool pressure, double cdt, const MatX &old, int nsec);
        void surface(const std::vector<std::vector<Vec3>> &Vin, double cdt, const MatX &old, int nsec);
        void wake_strength(MatX &mu) const;

        int Z_ = 1, ns_ = 0, nr_ = 0;
        prop_grid blade_, near_;
        std::vector<prop_grid> other_;
        std::vector<prop_panel> pan_, wn_, wf_;                 // body, near wake (row by row), far wake
        std::vector<prop_panel> w1_;                            // parts of the first row, strip by strip
        std::vector<double> x1_;                                // of them: 0 at the trailing edge to 1
        std::vector<int> s1_;                                   // their strips
        std::vector<stencil> grad_;
        bool edge_ = false;
        std::vector<double> law_;                               // per strip: difference of pressure at the last panels over that at the ones before, where there is none at the edge
        std::vector<Mat3> rot_;                                 // sector 0 -> k
        MatX S0_;                                               // sum over the sectors
        typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> matrix_rows;     // read row by row in every step
        std::vector<matrix_rows> S_, W_, Wf_;                          // per sector: sources, near wake (N x rows*strips), far wake (N x strips)
        MatX Ws_;                                               // steady: all sectors, all rows
        std::vector<Eigen::PartialPivLU<MatX>> lur_;            // q = 0 and Z/2
        std::vector<Eigen::PartialPivLU<Eigen::MatrixXcd>> luc_;
        std::vector<MatX> Gs_, Gu_;                             // potential of a unit jump: steady wake; first row, per sector
        struct wake_shape
        {
            prop_grid near;
            std::vector<prop_panel> wn, wf, w1;
            std::vector<double> x1;
            std::vector<int> s1;
            std::vector<matrix_rows> W, Wf;
            MatX Ws;
            std::vector<MatX> Gs, Gu;
        };
        std::vector<wake_shape> more_;                          // other shapes: W, Wf and Gu of them
        std::vector<double> mix_;                               // empty: that of set_wake alone
        std::vector<MatX> Gm_;
        const std::vector<MatX> &answer() const {return mix_.empty() ? Gu_ : Gm_;}
        MatX phi_, sig_, jump_, p_;                             // sig_: dphi/dn
        MatX q_;                                                // its part from sources on the body, or empty
        int repeat_ = 0;
        std::vector<Vec3> v_;
        std::vector<MatX> hist_;                                // jumps, [0] the last step
        MatX phi1_, phi2_;
        double dt_ = 0.0;
        int period_ = 1, nstep_ = 0, newton_ = 0, tip_ = 0;
        bool time_ = false;
        MatX mu_;                                               // of the present wake: (rows + 1)*strips x sectors, the last row the far wake;
        MatX mu1_;                                              // the first at the trailing edge (in mu_: at its other end)
    };
}

#endif
