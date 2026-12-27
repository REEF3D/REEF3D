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
// REEF3D::CORAL: damping of a chain of beams (a tower, a blade) mode by mode, as ElastoDyn's. The stiffness-proportional
// damping beta K of the elements grows with the frequency: right for one mode, it is too much for the higher ones. Here
// the first n modes of the chain, held where it stands on a body, get a damping ratio each and the modes above them
// beta K that carries on from the last one, beta = 2 zeta_n/w_n:
//   C = beta K + sum_j (2 zeta_j/w_j - beta) K phi_j phi_j^T K/(phi_j^T K phi_j)
// On mode j: phi_j^T C phi_j = 2 zeta_j w_j m_j. K phi_j are the internal forces s_ej of the elements in the mode, and
// phi_j^T K v the work of these on the elements' rates of deformation: the damping acts on the internal forces
//   f_e += s_ej c_j sum_k s_kj . d_k',  c_j = (2 zeta_j/w_j - beta)/(phi_j^T K phi_j),
// in the elements' own frames, so a rigid motion of the chain (rotor, floater), however large, gives no force, and the
// damping never feeds energy in (sum over the chain of the rates times the damping forces >= 0 at any deflection).
// The modes are those of the set-up: undeformed, at rest, without gravity, of the chain with its own mass and no other
// (nacelle, point masses, water inside); with a point mass at the end of the chain if given (tip_mass). ElastoDyn's
// ratios (TwrFADmp, BldFlDmp ...) belong to the modes without the tower-top mass: the damping of the tower with the
// turbine on it is then lower than the ratio, about zeta f/f_0 of the two frequencies.

#ifndef CORAL_BEAM_MODES_H_
#define CORAL_BEAM_MODES_H_

#include"coral/core/coral_load.h"
#include"coral/structure/coral_beam.h"
#include<string>
#include<vector>

namespace coral
{
    class beam_modal_damping : public load
    {
    public:
        // el: the elements of the chain; held: its bodies that do not move in the modes (the ground does not either);
        // zeta: the ratios of the first modes in the order of their frequencies; tip_mass at body tip; beta >= 0: the
        // damping of the modes above instead of 2 zeta_n/w_n. It sets the elements' own beta.
        beam_modal_damping(const model&, const std::vector<beam_element*> &el, const std::vector<int> &held,
                           const std::vector<double> &zeta, const std::string &name="modal_damping",
                           double tip_mass=0.0, int tip=-1, double beta=-1.0);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.insert(b.end(), bodies_.begin(), bodies_.end());}
        void eval(const model&, double t, VecX &f) const override;
        bool has_tangent() const override {return true;}
        int threading() const override {return 1;}
        // the damping matrix; the small change of the damping forces with the configuration is left out
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;

        // the internal forces of element e of the chain by this damping (for the loads at its ends)
        Eigen::Matrix<double,7,1> element_forces(const model&, int e) const;

        const std::vector<double> &frequencies() const {return freq_;}      // [Hz], of the damped modes
        const std::vector<double> &ratios() const {return zeta_;}
        double beta() const {return beta_;}

    private:
        std::vector<double> amplitudes(const model&, std::vector<Eigen::Matrix<double,7,12>> *B) const;
        std::string name_;
        std::vector<const beam_element*> el_;
        std::vector<int> bodies_;
        std::vector<double> zeta_, freq_, c_;
        std::vector<std::vector<Eigen::Matrix<double,7,1>>> s_;       // [mode][element]
        double beta_ = 0.0;
    };
}

#endif
