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
// REEF3D::CORAL: the load cases of a fish farm following NS 9415:2021 (floating aquaculture farms), generated from one input
// of the farm and evaluated after their runs.
//
//   CORAL <site file> ns9415 <folder>             one folder with a coral.txt per case, cases.txt and run.sh
//   CORAL <site file> ns9415 <folder> evaluate    ns9415_results.txt: utilisation and fatigue life per component, and
//                                                 ns9415_report.md: site, cases, factors and results of every case
//
// Cases, for every sector of the site:
//   ULS 1   waves (and the wind) with a return period of 50 years, current of 10 years
//   ULS 2   current of 50 years, waves (and the wind) of 10 years
//   ALS     both once more for every line named under accident, which fails at the end of the ramp
//   FLS     the sea states of the wave climate (state), each with its share of the time
// The nets with the marine growth of the site (fouling: factor on their solidity; 1.5 where not given).
//
// Check per component: gamma_f F <= capacity/gamma_m with the largest tension F of its channels: the largest value after
// the ramp in regular waves, the mean of the maxima of the seeds in irregular ones (with five seeds or more a Gumbel fit
// goes into the table as well). gamma_f 1.15 in ULS, 1.0 in ALS and FLS; gamma_m by the kind of component, in ALS divided
// by 1.5: rope 2.5, knotted_rope 5, chain 2, used_chain 5, wire 3, shackle 2, plate 2, anchor 3. These numbers are from
// a published summary of the standard (North Sea Farmers, Recommended design practice v1.0, 2023); every one of them can be
// set in the site file and has to be checked against the standard before the results are used for a certificate.
// Fatigue: rainflow counting, Miner's sum over the states, life of at least the design life times the fatigue factor.
//
// Site file ("#" comments):
//   base <coral.txt>                              the farm without current, waves and time line
//   sector <deg> Hs <50> <10> Tp <50> <10> Vc <50> <10> [Vw <50> <10>] [current_direction <deg>]
//                                                 direction the waves (and the current) go to, 0 along x; Vw: wind speed with
//                                                 the waves, on pipes, handrails, jump and bird nets
//   wind [z_ref <z>] [shear <alpha>]              of Vw (10 m, 0.12); wind lines of the base do not count
//   waves regular [factor <H/Hs>] [periods <n>] | irregular duration <s> seeds <n> [gamma <g>]
//                                                 regular (default): H = 1.9 Hs, 10 periods after the ramp
//   time dt <h> [ramp <t>]                        (0.1 s; ramp 60 s)
//   fouling <factor>
//   accident <line or rope> ...                   names after CORAL <base> expand
//   component <name> <channel> capacity <N> <kind> | material <gamma_m>
//                                                 channel: name with * and ? of the results, e.g. grid_a*_tension; the pipes
//                                                 of a collar: <collar>_pipe_stress with the strength of the polyethylene
//                                                 [Pa], <collar>_pipe_buckling with the capacity 1 (structure/coral_pipe_check.h)
//   state <share> <deg> Hs <Hs> Tp <Tp> Vc <Vc>   of the wave climate
//   fatigue <component> curve <name> <size> | curve a <a> m <m> ref <N>       see post/coral_fatigue.h
//   life <years> [factor <f>]                     (20, 1)
//   factors [load <gamma_f>] [accident <x>] [<kind> <gamma_m>] ...

#ifndef CORAL_NS9415_H_
#define CORAL_NS9415_H_

#include"coral/post/coral_fatigue.h"
#include<iosfwd>
#include<map>
#include<string>
#include<vector>

namespace coral
{
    class ns9415
    {
    public:
        explicit ns9415(const std::string &site_file);
        void generate(const std::string &folder, std::ostream &log) const;
        void evaluate(const std::string &folder, std::ostream &log) const;

        struct load_case
        {
            std::string name, type;             // type: ULS, ALS, FLS
            double dir = 0.0, cdir = 0.0, Hs = 0.0, Tp = 0.0, Vc = 0.0, Vw = 0.0;
            std::string fails;
            int seed = 0;
            double share = 0.0;
        };
        std::vector<load_case> cases() const;

        struct row
        {
            std::string component, type, worst; // the governing case
            std::string unit = "kN";            // of the results: kN, MPa (stresses), - (ratios)
            double scale = 1.0e-3;
            double F = 0.0, capacity = 0.0, gf = 0.0, gm = 0.0;
            double utilisation() const {return capacity > 0.0 ? F*gf*gm/capacity : 0.0;}
        };
        struct life {std::string component; double years = 0.0, required = 0.0;};
        // from the results in the folder; all: the components in every case (worst: its name), ULS and ALS
        void check(const std::string &folder, std::vector<row>&, std::vector<life>&, std::ostream &log, std::vector<row> *all=nullptr) const;

    private:
        struct sector_t {double dir, cdir, Hs[2], Tp[2], Vc[2], Vw[2];};    // 50, 10 years
        std::string report(const std::vector<row>&, const std::vector<row> &all, const std::vector<life>&) const;
        struct component_t {std::string name, channel; double capacity = 0.0, gm = 0.0; bool fatigue = false; sn_curve sn;};
        struct state_t {double share, dir, Hs, Tp, Vc;};
        std::string input(const load_case&) const;
        double t_end(const load_case&) const;

        std::string base_, site_;
        double wind_z_ = 10.0, wind_a_ = 0.12;
        std::vector<sector_t> sector_;
        std::vector<component_t> comp_;
        std::vector<state_t> state_;
        std::vector<std::string> accident_;
        bool irregular_ = false;
        double hfac_ = 1.9, periods_ = 10.0, duration_ = 3600.0, gamma_ = 3.3, dt_ = 0.1, ramp_ = 60.0, foul_ = 1.5;
        int seeds_ = 1;
        double life_ = 20.0, dff_ = 1.0, gf_ = 1.15, als_ = 1.5;
        std::map<std::string, double> gm_{{"rope", 2.5}, {"knotted_rope", 5.0}, {"chain", 2.0}, {"used_chain", 5.0}, {"wire", 3.0},
                                          {"shackle", 2.0}, {"plate", 2.0}, {"anchor", 3.0}};
    };
}

#endif
