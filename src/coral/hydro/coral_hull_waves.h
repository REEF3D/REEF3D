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
// The waves that a ship makes herself, near one place behind her (her propeller): the incident waves scattered by the hull and the waves of her own motions. hull_wave_table: their
// velocity and pressure at some points around the place, over the encounter frequency, from the seakeeping panel method (panel/coral_panel_rankine.h, own_waves) and as a file.
// hull_waves: the same in time, from the components of the incident waves and the motions that the ship really makes.
//
// At points that move with the ship. The linear theory gives the potential phi at points fixed in the mean position of the ship, about the steady flow W. A point carried along, displaced by
// d, meets W(x) + (d . grad) W + grad phi. Who adds these waves to a steady wake that is fixed to the ship and turns with her (the wake of a propeller) has already W + a x (W - W0),
// W0 the uniform stream, a the rotation. So the rest is kept here, and the pressure over rho likewise:
//   u = grad phi + (d . grad) W - a x (W - W0),    p = -d phi/dt - W . grad phi - W . (d . grad) W
// (the pressure of the incident wave itself, with W0, is not in it).
//
// Per unit of the motion j (surge, sway, heave along the axes of the table, roll, pitch, yaw about its reference point) and for w -> infinity, where the surface lets no pressure build up:
//   u = M1 xi' + M0 xi,    p = M2 xi'' + M1 xi' + M0 xi
// What is left at finite frequency is the memory of the water, int K(s) xi'(t - s) ds. K from the part of it in phase with the velocity (cosine transform; below the lowest frequency of the
// table that part is taken as constant, above the highest it goes to 0 over another octave). As with the forces of a ship at speed (coral_radiation.h, ogilvie_fit) M0 and M2 then take a
// correction by least squares, real and the same for all frequencies, for what the table does not say there. memory_error(): what is left of the difference to the table after it.
//
// Between the points: u the gradient of a harmonic polynomial of the third degree around the place, so free of divergence and rotation, p one with a constant, both by least squares;
// field_error(): what they leave at the points. Meant for about the radius given; beyond 1.5 radii the field is kept at its value there.
//
// Linear theory, no viscosity: the waves pass through the boundary layer of the hull as if it were not there.
// Frequencies above the table: the scattered wave as at the highest one (its phase to the incident wave at the place); below the lowest it goes to 0 with the frequency.

#ifndef CORAL_HULL_WAVES_H_
#define CORAL_HULL_WAVES_H_

#include"coral/core/coral_types.h"
#include"coral/hydro/coral_waves.h"
#include<complex>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    // axes: those of the hull's mesh, x to the bow, z = 0 the water. Rows of the matrices: 4 i + 0..3 for point i: velocity [m/s], pressure over rho [m^2/s^2]
    struct hull_wave_table
    {
        double g = 9.81, depth = -1.0, speed = 0.0;     // depth <= 0: deep
        Vec3 ref = Vec3::Zero();                        // of the motions
        Vec3 centre = Vec3::Zero();                     // the place, and the radius around it
        double radius = 0.0;
        std::vector<Vec3> x;
        std::vector<double> w, beta;                    // encounter frequencies and headings [rad], ascending; 180 deg: from ahead
        MatX M[3];                                      // 4 n x 6, per displacement, velocity, acceleration
        std::vector<Eigen::MatrixXcd> T;                // per frequency 4 n x (6 + headings): per unit motion, then the scattered wave per unit amplitude; exp(i w t), the phase to the
                                                        // incident wave at the origin
        void check() const;                             // throws
        void write(const std::string &file) const;
        static hull_wave_table read(const std::string &file);
    };

    class hull_waves
    {
    public:
        // waves: nullptr: none; turn: the direction of the table's x axis in the axes of the waves [rad]
        hull_waves(const hull_wave_table&, std::shared_ptr<const wave_field> waves, double turn=0.0);

        // the motion at the time t: displacement of the reference point and rotation about it (along and about the axes of the table), their rates; in steps of any size forwards. at: where the
        // centre is now in the water that the waves travel through. The first call starts from rest
        void move(double t, const Eigen::Matrix<double,6,1> &xi, const Eigen::Matrix<double,6,1> &rate, const Vec3 &at);
        // at the last step: at the point centre + d, in the axes of the table
        void at(const Vec3 &d, Vec3 &u, double &p) const;

        // per unit of motion j at the frequency w [exp(i w t)] as the time domain has it: velocity and pressure at centre + d
        Eigen::Vector4cd answer(int j, double w, const Vec3 &d) const;
        double field_error() const {return field_;}     // rms over the points: translations together, rotations together, each scattered wave; the largest share
        double memory_error() const {return memory_;}   // rms over the points, translations or rotations together: the largest over the frequencies, over the largest value
        double memory() const {return (double)(K_.size() - 1)*dk_;}     // [s]
        // the share of the energy of the waves beyond the highest frequency of the table
        double beyond() const {return beyond_;}
        const hull_wave_table &table() const {return t_;}

        void save(std::vector<double> &v) const;
        bool load(const std::vector<double> &v, size_t &k);

        static constexpr int nu = 15, np = 16;          // coefficients of the velocity and the pressure
    private:
        typedef Eigen::Matrix<double, nu + np, 1> coef;
        static void basis(const Vec3 &d, double *f, Vec3 *grad);        // the harmonic polynomials at d (over the radius), without the constant
        Eigen::Vector4cd field(const Eigen::VectorXcd &c, const Vec3 &d) const;
        hull_wave_table t_;
        std::shared_ptr<const wave_field> waves_;
        struct scattered {double a, w, kx, ky, phase; Eigen::VectorXcd c;};     // a component: amplitude, frequency and wave number in the water, its coefficients with the phase at the centre
        std::vector<scattered> sc_;
        MatX C_[3];                                     // coefficients per displacement, velocity, acceleration
        std::vector<MatX> K_;                           // of the memory, every dk_
        double dk_ = 0.0, field_ = 0.0, memory_ = 0.0, beyond_ = 0.0;
        // the last steps, the newest at the end
        struct past {double t; Eigen::Matrix<double,6,1> v;};
        std::vector<past> h_;
        size_t h0_ = 0;                                 // the first that is still needed
        coef c_ = coef::Zero();
    };
}

#endif
