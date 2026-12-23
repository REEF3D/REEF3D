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
// REEF3D::CORAL: a set of structural modes as generalized coordinates (modal): the elastic modes of a body whose rigid
// motion is a body of the model, e.g. the vertical bending modes of a hull girder taken from the linear analysis of its
// beam model (mode_shapes.dat: frequency and modal mass). Coordinate j: m_j q'' + c_j q' + k_j q = Q_j, with k_j = m_j
// w_j^2, c_j = 2 zeta_j m_j w_j; Q_j from the other loads on the coordinates (the hydrodynamic database with the same
// modes as generalized modes, hydro_load). Dry modes of a free structure are orthogonal to its rigid motion through the
// mass, so the modes carry no coupling to the body's inertia and no weight. Linear: small deflections about the body.
// Channels <name>_q<j>, and for each sensor the sum of its factors times the coordinates (the deflection at a point,
// the bending moment at a section: sensor(name, factors)).

#ifndef CORAL_MODAL_H_
#define CORAL_MODAL_H_

#include"coral/core/coral_load.h"
#include<string>
#include<vector>

namespace coral
{
    class modal_structure : public load
    {
    public:
        // frequency [rad/s], modal mass and damping ratio of each mode; the coordinates are added to the model
        modal_structure(model&, const VecX &mass, const VecX &omega, const VecX &zeta, const std::string &name="modal");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_coordinates(std::vector<int> &c) const override {for(int k=0; k<n_; ++k) c.push_back(c0_ + k);}
        void eval(const model&, double t, VecX &f) const override;
        bool has_tangent() const override {return true;}
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;
        double potential(const model&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        // an output channel <name>_<sensor> = sum_j factor_j q_j
        void sensor(const std::string &sensor_name, const VecX &factor);

        int coord0() const {return c0_;}
        int nmode() const {return n_;}
        const VecX &mass() const {return m_;}
        const VecX &stiffness() const {return k_;}
        const VecX &damping() const {return c_;}

    private:
        std::string name_;
        int c0_ = 0, n_ = 0;
        VecX m_, k_, c_;
        std::vector<std::string> sname_;
        std::vector<VecX> sfac_;
    };
}

#endif
