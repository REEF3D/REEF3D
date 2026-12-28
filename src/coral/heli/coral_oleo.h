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
// REEF3D::CORAL: an oleo-pneumatic shock strut between two bodies (the fuselage and an axle on a prismatic joint).
// Compression s = L_0 - L, L the distance of the two points, L_0 fully extended; force that pushes them apart:
//   gas         F0 (H/(H - s))^n        F0 = p0 A_a the preload, H = V0/A_a the height of the gas column when extended
//   orifice     C s' |s'|               C = rho A_h^3/(2 (C_d A_n)^2);  C_rebound for s' < 0 (a snubber)
//   friction    F_c tanh(s'/0.01 m/s)   of the seals and bearings
//   stops       beyond s = 0 and s = stroke: k_stop d (1 + 1.5 s/m d'), d the compression of the stop
// Before the force reaches F0 the strut is rigid (it rests on its extension stop) and only the tyre gives.
// (Milwitzky and Cook, NACA Report 1154, 1953; the tyre is a contact, structure/coral_contact.h.)

#ifndef CORAL_OLEO_H_
#define CORAL_OLEO_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    struct oleo_settings
    {
        double F0 = 0.0, H = 0.0, n = 1.1;
        double C = 0.0, C_rebound = -1.0;       // < 0: as C
        double stroke = 0.0;
        double Fc = 0.0;
        double k_stop = -1.0;                   // < 0: F0 per mm
        double L0 = -1.0;                       // < 0: the distance at the set-up (extended)
    };

    class oleo : public load
    {
    public:
        oleo(const model&, int a, const Vec3 &pa, int b, const Vec3 &pb, const oleo_settings&, const std::string &name="oleo");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(a_); b.push_back(b_);}
        void eval(const model&, double t, VecX &f) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        double force(double s, double sd) const;
        void compression(const model&, double &s, double &sd) const;

    private:
        std::string name_;
        int a_, b_;
        Vec3 sa_, sb_;
        oleo_settings o_;
    };
}

#endif
