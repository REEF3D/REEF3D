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
// REEF3D::CORAL: the losses at the skirts and edges of a long floating body in a potential flow (skirt_loss): the vortices that
// a pontoon with skirts sheds, which FNPF and a hydrodynamic database leave out. Per metre of the body, at each strip:
//   F  = -Q3 |r3| r3,  r3 = w_b - (w_1 + w_2)/2                heave relative to the water
//   M  = -Q5 |r5| r5,  r5 = omega_b.e - (w_2 - w_1)/(2 a)      rotation about the length e relative to the slope of the water
// w_b, omega_b of the body, w_1 and w_2 the vertical velocity of the water surface in a band beside each long side, a the
// distance of the middle of the bands from the centre line. A body that rides a long wave with the water loses nothing.
// With 'reaction' the opposite force goes to the water as a pressure on the surface of the two bands (surface(); REEF3D::FNPF
// takes it into the dynamic free-surface condition, reef3d/coral_skirt_fnpf.h), with the same power: body and water together
// lose Q3 |r3|^3 + Q5 |r5|^3 per metre, never gain. A pontoon held still then takes energy from the waves (without: none). A
// free one lets too much through with it: the vortices act at the tips of the skirts, the pressure at the surface, where it
// makes waves of its own (validation 105); so it is off by default.
// Q3 [N s^2/m^2 per m], Q5 [N m s^2 per m] from tests or CFD of the section, or from one coefficient, the breadth B and the
// depth D of the skirts below the water: Q3 = rho/2 Cd B^2/D, Q5 = 0.18 rho/2 Cd B^3 D. Cd 0.96 gives REEF3D::CFD of two pontoons
// (B 3.3 and 5.25 m, both D 1.35 m, waves of 3.4 s) within 5 %; other depths of the skirts are not tested.

#ifndef CORAL_SKIRT_LOSS_H_
#define CORAL_SKIRT_LOSS_H_

#include"coral/core/coral_load.h"
#include"coral/hydro/coral_waves.h"
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    // a rectangle of the water surface beside the body and the pressure on it [Pa]
    struct surface_band {Vec3 c, e, n; double L, w, p;};       // centre, along and across (unit, horizontal), length, width

    class skirt_loss : public load
    {
    public:
        // p1, p2: the ends of the body's centre line at the water level (global, at creation); band <= 0: half the breadth
        skirt_loss(const model&, int body, const Vec3 &p1, const Vec3 &p2, double breadth, double Q3, double Q5, int strips,
                   double band, std::shared_ptr<const wave_kinematics>, const std::string &name);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void eval(const model&, double t, VecX &f) const override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        // the reaction on the water, two bands per strip
        void surface(const model&, double t, std::vector<surface_band>&) const;
        double band() const {return w_;}
        bool reaction = false;                              // the solver of the water takes surface()

        // Q3, Q5 of a pontoon with skirts from one coefficient
        static double heave(double Cd, double B, double D, double rho) {return 0.5*rho*Cd*B*B/D;}
        static double pitch(double Cd, double B, double D, double rho) {return 0.18*0.5*rho*Cd*B*B*B*D;}

    private:
        struct state {Vec3 p, e, n; double F, M, r3, r5, wm, rw;};
        state strip(const model&, int s, double t) const;
        std::string name_;
        int b_;
        std::vector<Vec3> s_;       // centres of the strips, body frame
        Vec3 e_;                    // along the body, body frame
        double L_, B_, Q3_, Q5_, w_, a_;
        std::shared_ptr<const wave_kinematics> waves_;
    };
}

#endif
