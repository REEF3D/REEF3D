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
// REEF3D::CORAL: incident waves as a sum of linear (Airy) components, for running CORAL without a fluid
// grid (excitation from the hydrodynamic database, Morison kinematics). Regular waves, JONSWAP and
// Pierson-Moskowitz spectra with seeded random phases, or user components; finite or infinite depth.
//
// Coordinates: z up, still water level z = 0, seabed z = -depth. Component i:
//   eta = a cos(theta),  theta = omega t - k (x cos(beta) + y sin(beta)) + phase
// (the excitation of the hydrodynamic database refers to the wave elevation at the origin).
// Above the still water level the kinematics of z = 0 are used.
// With set_return_flow, two or more components, finite depth: under the groups of high waves the water flows back against them, a
// slow part of the velocity that takes load off a net in a current where the waves put the most on it. It has no mean and
// there is none in regular waves. The input file switches it on for models with nets; other models keep the linear waves, as
// the codes they are compared with have them.

#ifndef CORAL_WAVES_H_
#define CORAL_WAVES_H_

#include"coral/core/coral_types.h"
#include<functional>
#include<limits>
#include<vector>

namespace coral
{
    struct wave_component
    {
        double a = 0.0;        // amplitude [m]
        double w = 0.0;        // circular frequency [rad/s]
        double k = 0.0;        // wave number [1/m]
        double beta = 0.0;     // direction of propagation [rad], 0 = +x
        double phase = 0.0;    // [rad]
    };

    enum class wave_spectrum {jonswap, pierson_moskowitz};

    // Source of the wave kinematics of the Morison members and the mooring lines: CORAL's linear waves
    // (wave_field) or the resolved fluid of REEF3D sampled at the loads' points (sampled_kinematics).
    // A load that asks at one of its own points passes itself and the index of the point (owner, index),
    // so that a sampled source can return the values sampled there; the load lists these points, in
    // index order, in load::kinematics_points. Elevation: z of the free surface (CORAL frame).
    class wave_kinematics
    {
    public:
        virtual ~wave_kinematics() = default;
        virtual double elevation(double x, double y, double t) const = 0;
        // velocity u, acceleration du (local), dynamic pressure / rho at the point p
        virtual void kinematics(const Vec3 &p, double t, Vec3 &u, Vec3 &du, double &p_rho) const = 0;
        // the same at point index of owner (default: at p)
        virtual double elevation_at(const void*, int, const Vec3 &p, double t) const {return elevation(p(0), p(1), t);}
        virtual void kinematics_at(const void*, int, const Vec3 &p, double t, Vec3 &u, Vec3 &du, double &p_rho) const
        {kinematics(p, t, u, du, p_rho);}
        // both at the points first .. first + n - 1 of owner; eta: elevation (a batch: wave_field evaluates it several times
        // faster than point by point)
        virtual void sample(const void *owner, int first, const Vec3 *p, int n, double t, Vec3 *u, Vec3 *du, double *p_rho,
                            double *eta) const
        {
            for(int i=0; i<n; ++i)
            {
                p_rho[i] = 0.0;
                eta[i] = elevation_at(owner, first + i, p[i], t);
                kinematics_at(owner, first + i, p[i], t, u[i], du[i], p_rho[i]);
            }
        }
        // z of the bed under point index of owner (a resolved fluid's bed); NaN: not known
        virtual double bed_at(const void*, int, const Vec3&) const {return std::numeric_limits<double>::quiet_NaN();}
        // the resolved fluid flags breaking at point index of owner (REEF3D::FNPF's breaking model); false: not known
        virtual bool breaking_at(const void*, int) const {return false;}
        // velocity gradient G(i,j) = du_i/dx_j and the slope of the free surface (d eta/dx, d eta/dy, 0) at any point,
        // for the higher-order slender-body loads (Rainey, Kristiansen-Faltinsen); a source without them (a sampled
        // fluid) returns false and the load differences its own stencil points
        virtual bool has_gradients() const {return false;}
        virtual void gradients(const Vec3&, double, Mat3 &G, Vec3 &slope) const {G.setZero(); slope.setZero();}
    };

    class wave_field : public wave_kinematics
    {
    public:
        // depth <= 0: infinite depth
        explicit wave_field(double depth=-1.0, double g=9.81);

        void add_component(double a, double w, double beta=0.0, double phase=0.0);
        void add_regular(double H, double T, double beta=0.0, double phase=0.0);
        // n components between wmin and wmax (equal spacing, frequencies shifted randomly inside their
        // bin against the repetition of the series), random phases from seed; gamma for JONSWAP. spread > 0: each
        // component its own direction about beta, drawn from D(theta) ~ cos^spread(theta - beta), |theta - beta| <= 90 deg
        // (one direction per frequency: no phase locking of the directions; its own random stream, so the frequencies,
        // amplitudes and phases are those of the long-crested sea with the same seed)
        void add_spectrum(wave_spectrum, double Hs, double Tp, double gamma, double beta,
                          double wmin, double wmax, int n, unsigned seed, double spread=0.0);

        // smooth start: 0.5 (1 - cos(pi t / t_ramp)) for t < t_ramp
        void set_ramp(double t_ramp) {t_ramp_ = t_ramp;}
        double ramp(double t) const;
        // the return flow under wave groups (off at first)
        void set_return_flow(bool on);

        double elevation(double x, double y, double t) const override;
        // velocity u, acceleration du (local, linear), dynamic pressure / rho at the point p
        void kinematics(const Vec3 &p, double t, Vec3 &u, Vec3 &du, double &p_rho) const override;
        void sample(const void *owner, int first, const Vec3 *p, int n, double t, Vec3 *u, Vec3 *du, double *p_rho,
                    double *eta) const override;
        // linear: the gradients of the components (at z = 0 above the still water level, like the kinematics)
        bool has_gradients() const override {return true;}
        void gradients(const Vec3 &p, double t, Mat3 &G, Vec3 &slope) const override;

        const std::vector<wave_component> &components() const {return comp_;}
        // every amplitude times a factor of its own, e.g. what a hull leaves of the waves at its stern
        void scale(const std::function<double(const wave_component&)> &factor);
        double depth() const {return depth_;}
        double g() const {return g_;}
        // significant wave height of the components, 4 sqrt(m0)
        double hs() const;

        // spectral density S(w) [m^2 s] of the spectrum (normalized to Hs)
        static double spectrum(wave_spectrum, double w, double Hs, double Tp, double gamma);
        // dispersion relation w^2 = g k tanh(k d)
        static double wavenumber(double w, double depth, double g);
        // the frequency w0 of the wave that meets a ship at the encounter frequency we = w0 - k(w0) Uc, Uc = U cos(heading) the
        // ship's speed along the wave's direction; Uc > 0: the longest of the waves (the root that tends to we as Uc -> 0), NaN
        // above the largest we of such waves (deep water: g/(4 Uc)) and with Uc >= (g depth)^(1/2)
        static double own_frequency(double we, double Uc, double depth, double g);
        // the group velocity dw/dk
        static double group_velocity(double k, double depth, double g);
        // the flow below a group of waves of frequency w and amplitude a is -q a^2 (against the waves): q [1/(m s)]
        static double return_coefficient(double w, double k, double depth, double g);

    private:
        Vec3 return_flow(double pc, double ps, double xc, double xs, double yc, double ys) const;

        double depth_, g_;
        double t_ramp_ = 0.0;
        std::vector<wave_component> comp_;
        // the components for sample(): wave number vector, a w, a w^2, g a, frequency, phase, wave number, e^(-2 k depth) (0: deep),
        // direction, a sqrt(q) of the return flow
        struct {std::vector<double> kx, ky, aw, aww, ga, a, w, ph, k, q, cb, sb, b;} s_;
        double bx_ = 0.0, by_ = 0.0;   // mean of the return flow, that is left out
        bool return_ = false, groups_ = false;   // the return flow is asked for; and there is one
    };
}

#endif
