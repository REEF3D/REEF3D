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
// REEF3D::CORAL: the sound that a rigid body in the water (the hull of a ship) throws back when tones from sources near it (the blades of its propeller) meet it, and that it keeps
// from passing. Solver independent, as the kernel (coral_acoustic_kernel.h): the sources come from its panels, the body as a list of flat polygons.
//
//   without the body    p_i = sum over the sources, their images in the water surface and one revolution:
//                       P e^{iwt},  P = 2/N sum_t e^{-iwt} [iw q G - F' . grad G],   G = e^{-ikr}/(4 pi r)     (sound_harmonics)
//                       q = rho0 Un dS and F = L dS as in the kernel. No derivatives in time and no retarded times: a source that moves is a row of sources at rest
//   with it             p/2 - D p - a H p = p_i + a dp_i/dn on the body,   D p = int p dG/dn' dS,  H p its derivative along n                 (sound_scatter)
//                       Burton and Miller (1971): the equation without a has no unique answer at the frequencies at which the water inside the body would swing with p = 0 on it; with
//                       an imaginary a it has one at all. a = -i/2 sqrt(S) min(1, (k/k1)^4), S the area of the panel, k1 the first of these wave numbers of the box around the body,
//                       which that of the body is not below. Their a = -i/k would do too, but H is less accurate than the rest: with it the error went with the size of the panels,
//                       now with its square (Regression/unit/coral_scatter_test.cpp)
//   at an observer      by reciprocity: p = p_i + int u dp_i/dn dS, u the pressure on the body for a point source at the observer. u is smooth where the sources are close to the
//                       body, the pressure that they make there is not
//   the water surface   z = 0 with the pressure 0: images of sources and body with the sign -1
//   the water's speed   U = M c0 relative to the body (a ship under way): p = e^{ik M.x} P(x), P as in water at rest, from sources iw (q - M.F'/c0) e^{-ik M.y} and F' = F - q U
//                       (Taylor's transformation): left out are terms with M^2 (1e-4 for a ship) and the slower water close to the body
//
// Panels: p linear on each, value at the centroid and gradient from the neighbours, not across edges; equation at the centroid. Near panels: what is left at k = 0 exactly (solid
// angle, logarithms and vortices of the edges), the rest by points; far ones by four points. With p constant on a panel a force that passes it would hear the steps from one panel to
// the next: the load of a blade that is steady turning with it is much larger than what sounds. For the same reason a body must be round, with panels at equal angles, where blades
// turn close to it: beside a hub it hears nothing of a steady load, beside a boss that ends in a wedge the KCS was 11 dB too loud (io/README.md).
// Rule: 12 panels per wave length for 0.5 dB. 32 n^2 bytes for n panels, the time to solve goes with n^3, for each frequency anew.
//
// Not in it: a hull that gives way or shakes, broadband sound, what the reflected sound does to the blades. Never add the pressures of the hull (io/coral_hull_pressure.h) to it as
// loading noise: they are the same thing.

#ifndef CORAL_ACOUSTIC_SCATTER_H_
#define CORAL_ACOUSTIC_SCATTER_H_

#include"coral/acoustic/coral_acoustic_kernel.h"
#include"coral/core/coral_types.h"
#include<complex>
#include<functional>
#include<memory>
#include<vector>

namespace coral
{
    using sound_vector = Eigen::VectorXcd;                      // a complex amplitude per panel or point: p(t) = Re(P exp(iwt))

    class scatter_body
    {
    public:
        struct face
        {
            Vec3 v[4], c, n, e[2];                              // a triangle has its last vertex twice; n into the water, e: axes in its plane
            double area, size;                                  // size: longest diagonal
            Vec3 g[4];                                          // four points with their parts of the area
            double w[4];
        };
        struct neighbour {int i; double w[2];};                 // the gradient along e[0], e[1] of a function on the panels: sum over them of w (f_i - f), (-f_i - f) for i < 0: ~i, an image
        // flat polygons with 3 or 4 vertices, counter-clockwise seen from the water; closed, with a water surface but for z = 0
        scatter_body(const std::vector<std::vector<Vec3>> &polygons, bool surface);

        int size() const {return (int)f_.size();}
        const face &at(int i) const {return f_[i];}
        const std::vector<neighbour> &around(int i) const {return near_[i];}
        bool surface() const {return surface_;}
        bool inside(const Vec3 &x) const;
        double longest() const;                                 // side of a square with the area of the largest panel

    private:
        std::vector<face> f_;
        std::vector<std::vector<neighbour>> near_;
        bool surface_;
    };

    // sources that repeat themselves every revolution, without the body: pressure and its derivative along the normal, for the harmonics h f, h = 1 .. nh; on the panels of a body
    // at rest, or at points with any direction. On a panel: means over it if it is closer than 6 times its size to the sphere around the sources of the first step, else the value at
    // its centroid. The same for a whole run: a change of the formula as a blade passes would sound
    class sound_harmonics
    {
    public:
        using cd = std::complex<double>;
        struct point {Vec3 x, n;};
        struct source {Vec3 y; double q; Vec3 F;};              // relative to the points; q, F: fwh_strength

        // U: velocity of the water at rest relative to the points; steps: equal ones in a revolution
        sound_harmonics(std::shared_ptr<const scatter_body>, double c0, const Vec3 &U, double f, int nh, int steps);
        sound_harmonics(const std::vector<point>&, double c0, const Vec3 &U, bool surface, double f, int nh, int steps);
        void step(double t, const std::vector<source>&);
        int turns() const {return turns_;}                      // whole revolutions so far: the results are their mean
        double wave_number(int h) const {return h*k_;}
        // of P, without the factor of the stream
        sound_vector pressure(int h) const {return p_.col(h - 1)/std::max(turns_, 1);}
        sound_vector slope(int h) const {return d_.col(h - 1)/std::max(turns_, 1);}
        sound_vector moment(int h, int a) const {return m_[a].col(h - 1)/std::max(turns_, 1);}     // on a panel: mean of the slope times the distance along e[a] from its centroid
        cd stream(int h, const Vec3 &x) const {return std::polar(1.0, h*k_*M_.dot(x));}

    private:
        void close(int i, const Vec3 &y, const Vec3 &F, double s, const cd &e, double sign);

        std::shared_ptr<const scatter_body> b_;
        std::vector<char> near_;                                // per panel, empty before the first step
        std::vector<point> x_;
        double c0_, k_, w_;
        Vec3 M_;
        bool surface_;
        int nh_, steps_, n_ = 0, turns_ = 0;
        Eigen::MatrixXcd p_, d_, m_[2], p1_, d1_, m1_[2];       // of the whole revolutions; of the one that is not finished
    };

    class sound_scatter
    {
    public:
        using cd = std::complex<double>;
        sound_scatter(std::shared_ptr<const scatter_body>, double k);
        // the pressure on the panels, from that without the body and its derivative along the normal
        sound_vector on_body(const sound_vector &p, const sound_vector &slope) const;
        // what the body adds to harmonic h of sources (on this body, h times their wave number is k) at points in the water, not closer to it than half a panel
        std::vector<cd> at(const sound_harmonics&, int h, const std::vector<Vec3> &x) const;

    private:
        cd weight(int i) const;

        std::shared_ptr<const scatter_body> b_;
        double k_, first_;
        Eigen::PartialPivLU<Eigen::MatrixXcd> lu_;
    };
}

#endif
