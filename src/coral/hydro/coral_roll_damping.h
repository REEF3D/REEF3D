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
// REEF3D::CORAL: viscous roll damping of a ship by Ikeda's component method (Ikeda, Himeno, Tanaka 1977, 1978; ITTC
// procedure 7.5-02-07-04.5), the part a potential-flow database leaves out. Equivalent linear coefficient at the roll
// amplitude phi_a [rad], frequency w and speed U:
//   B44 = B_F + B_E + B_L + B_BKN + B_BKH   [N m s]      (the wave part B_W is the database's)
//   friction  B_F  = 4/(3 pi) rho S_f r_f^3 phi_a w C_f (1 + 4.1 U/(w L)),  C_f = 1.328 Re^-1/2, Re = 3.22 (r_f phi_a)^2/(T nu),
//                    r_f = ((0.887 + 0.145 C_B)(1.7 d + C_B B) - 2 OG)/pi,  S_f = L (1.7 d + C_B B)      (Kato; Tamiya)
//   eddy      B_E  = int 4/(3 pi) rho d^4 w phi_a C_R dx  (0.04 K)^2/(1 + (0.04 K)^2),  K = w L/U; per section
//                    C_R = ((1 - f1 R/d)(1 - OG/d - f1 R/d) + f2 (H0 - f1 R/d)^2) C_p (r_max/d)^2 with the Lewis form
//                    of H0' = H0/(1 - OG/d), sigma' = (sigma - OG/d)/(1 - OG/d)  (the bracket as in the 1977 paper; both
//                    ITTC revisions print (1 - OG/d) for its second factor, which doubles C_R of fine sections)
//   lift      B_L  = rho/2 U L d k_N l_0 l_R (1 - 1.4 OG/l_R + 0.7 OG^2/(l_0 l_R)),  l_0 = 0.3 d, l_R = 0.5 d,
//                    k_N = 2 pi d/L + kappa (4.1 B/L - 0.045),  kappa = 0, 0.1, 0.3 for C_M <= 0.92, <= 0.97, above
//   bilge keels (breadth b, from x0 to x1), per section with l the distance from the roll axis to the bilge:
//             normal force  8/(3 pi) rho l^3 w phi_a b f^2 C_D,  C_D = 22.5 b/(pi l phi_a f) + 2.4,  f = 1 + 0.3 exp(-160 (1 - sigma))
//             hull pressure 4/(3 pi) rho l^2 f^2 w phi_a d^2 (-A0 C_p- + B0 C_p+),  C_p+ = 1.2, C_p- = 1.2 - C_D
//                    (B0 with m4^3 in its first term: the ITTC prints m2^2, which is not a volume and vanishes at OG = 0)
// Sections with OG/d >= 0.9 (a stern counter above the centre of gravity) give no eddy damping; C_R is not negative.
// OG: the roll axis (centre of gravity) below the still water level, positive downward. A section: station x, breadth,
// draught, area coefficient sigma = A/(B d), bilge radius (negative: R = 2 d sqrt(H0 (sigma - 1)/(pi - 4)), at most d, B/2).
//
// In the time domain (`roll_damping`): M = -(B1 p + B2 |p| p) about the body's x axis, p the roll velocity. From
// Ikeda's method B1 and B2 are fitted to the equivalent coefficient at the amplitude phi_a and at half of it, at the
// period given: B_e(phi) = B1 + 8/(3 pi) w phi B2 (exact for friction, eddy, lift and the bilge keels' normal force;
// the hull-pressure part is not of this form).
//
// Flexible hull (`set_strips`): the hull in strips along x, each with its own B1, B2 (`ikeda_strips`: fitted to the
// strip's sections at the amplitude given, scaled so that their sums are the whole hull's) and its own roll velocity
// p_s = p + sum_j dq_j/dt theta_xj(x_s), theta_xj the rotation about x of the generalized mode j at the strip
// (panel/coral_panel_modes.h): M_s = -(B1_s p_s + B2_s |p_s| p_s) on the body, Q_j = sum_s M_s theta_xj(x_s) on the
// modal coordinates. The torsion of the hull is then damped as its roll is, each strip at its own amplitude.
//
// `ikeda_simple`: the regression of Kawahara, Maekawa and Ikeda (2009) to the method above for conventional cargo ships
// at zero speed, from L, B, d, C_B, C_M, OG and the bilge keels' breadth and length alone (0.5 <= C_B <= 0.85,
// 2.5 <= B/d <= 4.5, -1.5 <= OG/d <= 0.2, 0.9 <= C_M <= 0.99, w sqrt(B/2g) <= 1): a check of the sections' sum, and
// the damping of a hull whose sections are not known. Its wave part is returned beside the others.

#ifndef CORAL_ROLL_DAMPING_H_
#define CORAL_ROLL_DAMPING_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<array>
#include<string>
#include<vector>

namespace coral
{
    struct ikeda_section
    {
        double x = 0.0, B = 0.0, d = 0.0, sigma = 1.0;
        double R = -1.0;                 // bilge radius; negative: from H0 and sigma
    };

    struct ikeda_hull
    {
        double L = 0.0, B = 0.0, d = 0.0, Cb = 0.0, Cm = 0.0;
        double OG = 0.0;                 // roll axis below the still water level
        std::vector<ikeda_section> sec;  // ordered in x
        double bk_b = 0.0, bk_x0 = 0.0, bk_x1 = 0.0;   // bilge keels: breadth, from x0 to x1
        double nu = 1.14e-6;
    };

    struct ikeda_components
    {
        double friction = 0.0, eddy = 0.0, lift = 0.0, bk_normal = 0.0, bk_hull = 0.0;
        double wave = 0.0;               // the simple formula only; not in the total (the database has it)
        double total() const {return friction + eddy + lift + bk_normal + bk_hull;}
    };

    // the hull from transverse sections {x, breadth, draught, area} at equal spacing (panel_mesh::sections): a section of no
    // size half a spacing beyond each end, L that span, B and d the largest, C_M the area coefficient of the largest
    // section, C_B the sections' volume over L B d (vol, if given, that volume); OG, the bilge keels and nu are left
    ikeda_hull ikeda_from_sections(const std::vector<std::array<double,4>> &sc, double *vol=nullptr);
    // the eddy coefficient C_R of a section with the roll axis OG below the water level; out (if given): a1, a3, psi,
    // r_max/d, gamma, C_p, R/d
    double ikeda_eddy_cr(const ikeda_section&, double OG, double *out=nullptr);
    // the lift slope k_N
    double ikeda_lift_slope(double L, double B, double d, double Cm);
    // equivalent linear coefficients [N m s] at the amplitude phi_a [rad], frequency w [rad/s], speed U [m/s]
    ikeda_components ikeda_damping(const ikeda_hull&, double rho, double phi_a, double w, double U);
    // the simple formula (zero speed; bk_len the bilge keels' length; bk_normal holds both bilge-keel parts); in_range
    // (if given): whether the hull lies inside the regression's limits
    ikeda_components ikeda_simple(double L, double B, double d, double Cb, double Cm, double OG, double bk_b, double bk_len,
                                  double nu, double rho, double g, double phi_a, double w, bool *in_range=nullptr);
    // B1 [N m s], B2 [N m s^2] of B_e(phi) = B1 + 8/(3 pi) w phi B2 through phi_a and phi_a/2
    void ikeda_fit(const ikeda_hull&, double rho, double phi_a, double w, double U, double &B1, double &B2);
    // n strips of equal length over the sections' span: their centres x and B1, B2 (ikeda_fit of the strip's part of the
    // hull, the bilge keels cut to it), scaled so that the sums are ikeda_fit's of the whole hull
    void ikeda_strips(const ikeda_hull&, double rho, double phi_a, double w, double U, int n, std::vector<double> &x,
                      std::vector<double> &B1, std::vector<double> &B2);

    class roll_damping : public load
    {
    public:
        // M = -(B1 p + B2 |p| p) e, p = omega.e, e the hull's longitudinal axis: the body's x axis, or set_axis
        roll_damping(const model&, int body, double B1, double B2, const std::string &name="roll_damping");

        // the hull's longitudinal axis, global at the set-up (a ship whose body axes are not hers)
        void set_axis(const model&, const Vec3 &axis);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void coupled_coordinates(std::vector<int> &c) const override {for(size_t q=0; q<thx_.size(); ++q) c.push_back(c0_ + (int)q);}
        void eval(const model&, double t, VecX &f) const override;

        // strips with their coefficients (sums: B1, B2 of the constructor are replaced) and the rotation about x of
        // each generalized mode at each strip, thx[mode][strip]; the modes' coordinates from coord0
        void set_strips(const model&, const std::vector<double> &B1, const std::vector<double> &B2,
                        const std::vector<std::vector<double>> &thx, int coord0);
        int nstrip() const {return (int)B1s_.size();}
        int nmode() const {return (int)thx_.size();}
        // the strips' moments about x (one entry, the hull's, without strips)
        std::vector<double> strip_moments(const model&) const;
        VecX mode_force(const model&) const;

        double moment(const model&) const;         // about the body's x axis
        double B1() const {return B1_;}
        double B2() const {return B2_;}

        void channel_names(std::vector<std::string> &c) const override;
        void channel_values(const model&, double t, std::vector<double> &v) const override;

    private:
        std::string name_;
        int b_;
        double B1_, B2_;
        Vec3 e_ = Vec3::UnitX();                   // the longitudinal axis in the body frame
        std::vector<double> B1s_, B2s_;
        std::vector<std::vector<double>> thx_;
        int c0_ = -1;
    };
}

#endif
