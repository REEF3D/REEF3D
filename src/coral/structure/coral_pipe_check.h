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
// REEF3D::CORAL: the state of stress of a ring of pipes (the floating collar and the sinker tube of a pen) as output channels:
// over all beam elements of the pipes the largest
//   <name>_stress     |N|/A + |M|/W, axial force and bending moment at the ends of the elements [Pa]
//   <name>_buckling   |M|/M_b with the moment at which a long tube collapses by its ovalization (Brazier),
//                     M_b = 2 sqrt(2) pi/9 E R t^2/sqrt(1 - nu^2),   R = (D - t)/2
// The load puts no forces on anything.

#ifndef CORAL_PIPE_CHECK_H_
#define CORAL_PIPE_CHECK_H_

#include"coral/core/coral_model.h"
#include"coral/structure/coral_beam.h"
#include<algorithm>
#include<cmath>
#include<string>
#include<utility>
#include<vector>

namespace coral
{
    class pipe_check : public load
    {
    public:
        pipe_check(std::vector<const beam_element*> e, double D, double t, double E, const std::string &name, double nu=0.4)
            : name_(name), e_(std::move(e))
        {
            const double d = D - 2.0*t, I = M_PI/64.0*(D*D*D*D - d*d*d*d), R = 0.5*(D - t);
            A_ = 0.25*M_PI*(D*D - d*d);
            W_ = 2.0*I/D;
            Mb_ = 2.0*std::sqrt(2.0)*M_PI/9.0*E*R*t*t/std::sqrt(1.0 - nu*nu);
        }
        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void eval(const model&, double, VecX&) const override {}
        double collapse_moment() const {return Mb_;}
        void largest(const model &m, double &stress, double &buckling) const
        {
            stress = buckling = 0.0;
            for(const beam_element *e : e_)
            {
                // u, then torsion and the two bending rotations of either end: N, T, My, Mz at a and at b
                const Eigen::Matrix<double,7,1> f = e->local_forces(e->deformation(m));
                const double M = std::max(std::hypot(f(2), f(3)), std::hypot(f(5), f(6)));
                stress = std::max(stress, std::fabs(f(0))/A_ + M/W_);
                buckling = std::max(buckling, M/Mb_);
            }
        }
        void channel_names(std::vector<std::string> &c) const override {c.push_back(name_ + "_stress"); c.push_back(name_ + "_buckling");}
        void channel_values(const model &m, double, std::vector<double> &v) const override
        {
            double s, b;
            largest(m, s, b);
            v.push_back(s);
            v.push_back(b);
        }

    private:
        std::string name_;
        std::vector<const beam_element*> e_;
        double A_ = 0.0, W_ = 0.0, Mb_ = 0.0;
    };
}

#endif
