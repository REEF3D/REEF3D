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
// REEF3D::CORAL: linear waves in the plan of a harbour (plan_waves): diffraction round moles and through openings, reflection from
// shores, and breakwaters that let a part of the waves through, in minutes and before any fluid grid.
//   equation     the Helmholtz equation div grad phi + k^2 phi = 0 for each frequency and direction, one depth (k from the
//                dispersion relation; deep water for most marinas)
//   method       five-point finite volumes; the scattered field phi - phi_i leaves through sponges along the four edges; one
//                sparse factorisation per frequency (nested dissection) for all directions
//   land         polygons; the shore reflects the share R of the wave height (normal incidence): phi_n = i k (1-R)/(1+R) phi
//   walls        thin breakwaters along polylines: phi_n is the same on both sides and phi jumps by alpha phi_n; alpha follows
//                from the transmitted and the reflected share of the wave height at normal incidence, over the period
//                (section_waves); without a reflected share no energy is lost, |R|^2 = 1 - |T|^2; a thin wall that loses
//                energy reflects between 1 - |T| and that
//   sea          components in frequency (bins of the spectrum) and direction (equal shares of cos^s about the main direction)
//                without a phase between them: Hs(x, y)
// Lines at an angle to the grid run along its faces in steps; reflection and transmission are corrected for the longer way.
// Not in it: a sea bed that varies (shoaling, refraction), breaking, wind inside the harbour, currents.

#ifndef CORAL_PLAN_WAVES_H_
#define CORAL_PLAN_WAVES_H_

#include"coral/core/coral_types.h"
#include<array>
#include<complex>
#include<ostream>
#include<string>
#include<vector>

namespace coral
{
    typedef std::vector<std::array<double, 2>> plan_line;

    struct plan_land {plan_line p; double R = 0.0;};

    struct plan_wall
    {
        plan_line p;
        std::vector<double> T, Kt, Kr;                  // over the period, ascending; Kr empty: no energy lost
        double kt(double T_) const;
        double kr(double T_) const;                     // < 0: no energy lost
    };

    struct plan_sea
    {
        double Hs = 1.0, Tp = 0.0, gamma = 3.3;
        double direction = 0.0;                         // the waves travel to [rad from x]
        double spread = 0.0;                            // cos^s, 0: one direction
        int nf = 11, nd = 9;
        double range0 = 0.65, range1 = 1.8;             // frequencies over the peak frequency
    };

    struct plan_component {double T, k, energy;};       // share of the energy

    class plan_waves
    {
    public:
        // grid x0 .. x1, y0 .. y1 with cells dx; sponge: width along the edges (<= 0: 1.5 wavelengths, per frequency)
        plan_waves(double x0, double x1, double y0, double y1, double dx, double depth, double g=9.81, double sponge=0.0);
        void add_land(const plan_land &l);
        void add_wall(const plan_wall &w);

        // phi over the amplitude of the incident wave, per direction of travel [rad from x] (columns); cells on land: 0
        Eigen::MatrixXcd solve(double T, const std::vector<double> &directions) const;
        // Hs(x, y); progress to out (null: none)
        std::vector<double> sea_state(const plan_sea &s, std::ostream *out) const;

        static std::vector<plan_component> frequencies(const plan_sea &s, double depth, double g);
        static std::vector<double> directions(const plan_sea &s);
        // root mean square of a field over the water cells with their centre in the polygon; n: their number
        double mean(const std::vector<double> &field, const plan_line &polygon, int &n) const;

        int nx() const {return nx_;}
        int ny() const {return ny_;}
        double x(int i) const {return x0_ + (i + 0.5)*dx_;}
        double y(int j) const {return y0_ + (j + 0.5)*dx_;}
        int cell(int i, int j) const {return j*nx_ + i;}
        bool land(int c) const {return land_[c] >= 0;}
        double residual() const {return res_;}          // of the last solution, relative
        // cell data for ParaView (legacy VTK)
        void write_vtk(const std::string &file, const std::vector<std::string> &names, const std::vector<std::vector<double>> &fields) const;
        static plan_line read_line(const std::string &file);    // x y per line, # comments

    private:
        double x0_, y0_, dx_, depth_, g_, sponge_;
        int nx_, ny_;
        std::vector<int> land_;                         // the land of the cell, -1: water
        std::vector<plan_land> lands_;
        std::vector<plan_wall> walls_;
        std::vector<int> perm_;                         // nested dissection: the place of each cell
        mutable double res_ = 0.0;
    };
}

#endif
