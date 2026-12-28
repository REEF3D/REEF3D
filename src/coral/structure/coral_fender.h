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
// REEF3D::CORAL: a fender between a quay (or a dolphin, or another ship: body a) and the flat side of a ship (body b).
// The fender sits at the point P of body a, points outward along the unit vector n and is H long undeflected. The ship's
// side is a plane fixed to body b (a point Q on it, its normal opposite to n in the configuration of the input). With s the
// distance from P along n to that plane, the deflection is d = H - s and the fender pushes on both bodies at the
// contact point P + s n:
//   normal   R(d) from the fender's performance curve (piecewise linear from the origin, the last slope beyond the table);
//            rubber gives back less than it takes: R (1 - loss (1 - tanh(d'/v0))/2), the whole curve while it is
//            compressed (the catalogue's curve), (1 - loss) of it while it comes back, half way at rest (v0 = 5 mm/s);
//   friction along the ship's side, across n: a shear spring k_s from where the side touched (the rubber's shear stiffness)
//            up to mu R, then sliding (return mapping inside the implicit step; the anchor is kept per step).
// The generic curve of a cone fender (rubber cone fenders at 72 % rated deflection, as published by their makers for
// intermediate deflections): reaction in % of the rated one at 0, 5, .. 70, 72, 75 % of the height.

#ifndef CORAL_FENDER_H_
#define CORAL_FENDER_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    struct fender_settings
    {
        double height = 0.0;                // H [m]
        std::vector<double> d, R;           // performance curve: deflection [m], reaction [N], increasing d from (0, 0)
        double d_rated = 0.0;               // deflection of the rated performance (a warning beyond it), 0: none
        double loss = 0.0;                  // share of the reaction lost on the way back (0 .. 1)
        double mu = 0.0;                    // friction between the fender's face and the ship's side
        double k_shear = 0.0;               // shear stiffness [N/m] (needed with mu > 0)
        double diameter = 0.0;              // of the shape in the output (0: 0.8 H)

        void cone(double R_rated);          // the generic cone curve for height, and d_rated = 0.72 height
        void linear(double k);              // R = k d
        std::string check() const;          // empty: fine
        double reaction(double defl) const;
        double energy(double defl) const;   // int R dd
    };

    class fender : public load
    {
    public:
        // P, n, Q: global, in the configuration of the input. a: -1 the ground
        fender(const model&, int a, const Vec3 &P, const Vec3 &n, int b, const Vec3 &Q, const fender_settings&,
               const std::string &name="fender");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(a_); b.push_back(b_);}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;
        void tubes(const model&, std::vector<tube_shape>&) const override;

        struct contact
        {
            double defl = 0.0, R = 0.0;     // deflection (< 0: the gap), normal force
            Vec3 n = Vec3::Zero(), p = Vec3::Zero(), Ft = Vec3::Zero();     // global: direction, contact point, friction on b
            Vec3 anchor = Vec3::Zero();     // the friction's anchor after the return mapping (frame of body a)
        };
        contact evaluate(const model&) const;
        const fender_settings &settings() const {return s_;}
        double max_deflection() const {return dmax_;}

    private:
        std::string name_;
        int a_, b_;
        Vec3 sP_, na_;                      // body a's frame
        Vec3 sQ_, nb_;                      // body b's frame, the outward normal of the ship's side
        fender_settings s_;
        bool touching_ = false;
        Vec3 anchor_ = Vec3::Zero();        // frame of body a: where the ship's point Q was, across n, without shear
        double dmax_ = 0.0;
        bool told_ = false;
    };
}

#endif
