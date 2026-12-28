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
// REEF3D::CORAL: a mooring line of a berthed ship (hawser): from a chock on the ship to a bollard on the quay, above the
// water, on a winch or made fast. A straight elastic line that only pulls (its weight and sag are left out):
//   the line itself (wire, HMPE, polyester ...) of the unstretched length Lw, and in series with it an optional tail (a
//   nylon or polyester pennant) of the fixed unstretched length Lt, both with a load-elongation curve T(e) (piecewise
//   linear from the origin, the last slope beyond the table; or a stiffness EA):
//     L + Li = Lw (1 + e_w(T)) + Lt (1 + e_t(T)),   T = 0 for L + Li <= Lw + Lt
//   L the distance from the chock to the bollard, Li the length inboard from the drum to the chock; the tension at a
//   length is solved exactly (the right-hand side is piecewise linear in T); a damper c dL/dt while the line is taut.
// The winch changes Lw:
//   brake (T_brake > 0): the drum slips on its brake, the line pays out so that the tension stays at T_brake;
//   constant tension (T_set > 0): the drum pays out above T_set (1 + band) at most at v_out and heaves in below
//     T_set (1 - band) at most at v_in, between the two it stands still. With a brake as well, that is the winch's
//     largest tension.
// Both as a return mapping inside the implicit step (the line length at the end of the step belongs to the tension at the
// end of the step), so a stiff wire on a slipping drum does not limit the time step; Lw is kept at the end of each step.
// The line parts for good when its tension reaches T_break at the end of a step (the time is printed and kept).

#ifndef CORAL_HAWSER_H_
#define CORAL_HAWSER_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    // load-elongation curve of a rope: strain e and tension T, increasing, from (0, 0) (not in the lists)
    struct rope_curve
    {
        std::vector<double> e, T;
        static rope_curve linear(double EA) {rope_curve c; c.e = {1.0e-3}; c.T = {1.0e-3*EA}; return c;}
        double strain(double tension) const;
        std::string check() const;          // empty: fine
    };

    struct hawser_settings
    {
        rope_curve line, tail;              // tail: used with L_tail > 0
        double L_tail = 0.0;                // unstretched length of the tail [m]
        double L_inboard = 0.0;             // from the drum to the chock [m]
        double c = 0.0;                     // damping while taut [N s/m]
        double T_pre = 0.0;                 // tension in the configuration of the input
        double L0 = -1.0;                   // > 0: the whole unstretched length (inboard part, line and tail) instead
        double T_break = 0.0;               // breaking load (MBL), 0: does not part
        double T_brake = 0.0;               // the winch's brake holds up to this, 0: made fast
        double T_set = 0.0;                 // constant-tension winch, 0: none
        double band = 0.1;                  //   dead band, relative to T_set
        double v_in = 0.2, v_out = 0.5;     //   largest speeds of the drum [m/s]
    };

    class hawser : public load
    {
    public:
        // from the point pa of body a (the chock) to pb of body b (the bollard, -1: the ground); throws on bad settings
        hawser(const model&, int a, const Vec3 &pa, int b, const Vec3 &pb, const hawser_settings&, const std::string &name="hawser");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(a_); b.push_back(b_);}
        void initialize(const model&, double t0) override {t_ = t0;}
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        double tension(const model&, double t) const;
        double length(const model&) const;                  // chock to bollard
        double payout() const {return Lw_ - Lw0_;}          // line paid out since the start (> 0) or heaved in
        double unstretched() const {return Lw_ + s_.L_tail;}
        bool broken() const {return broken_;}
        double time_broken() const {return t_broken_;}
        const hawser_settings &settings() const {return s_;}
        // the two ends now
        void ends(const model&, Vec3 &pa, Vec3 &pb) const;

        // the elastic tension at the whole length Ltot (chock to bollard and inboard) with the line's unstretched length Lw,
        // and the unstretched length that gives the tension T there
        double elastic(double Ltot, double Lw) const;
        double unstretched_for(double Ltot, double T) const;

    private:
        // tension at time t (the end of the step from t_) and the line's unstretched length then
        double solve(const model&, double t, double &Lw) const;

        std::string name_;
        int a_, b_;
        Vec3 sa_, sb_;
        hawser_settings s_;
        std::vector<double> Tk_;            // break points of both curves (tensions, ascending, from 0)
        double Lw0_ = 0.0, Lw_ = 0.0;       // the line's unstretched length at the start and now
        double t_ = 0.0;
        bool broken_ = false;
        double t_broken_ = -1.0;
    };
}

#endif
