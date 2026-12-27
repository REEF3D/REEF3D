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
// REEF3D::CORAL: the underwater sound of the propellers of a case at given points: takes the surfaces of the propellers
// (coral/prop/coral_prop_load.h) after every step of theirs to the sound kernel (coral/acoustic/) and writes the signals.
// Neither folder knows the other.
//
// Files, written at the end of the run and anew every 'every' seconds:
//   sound_<observer>.dat   the sound pressure in time [Pa]: thickness and loading per propeller, their sum
//   sound_tones.dat        per observer and propeller the harmonics of the blade rate, from the time 'from' on: amplitude [Pa] and phase of
//                          thickness, loading and both, level of both [dB re pref]. Only harmonics with at least 10 steps of the
//                          propeller per period: above, the pressures are not resolved, and what is there is numerical noise, no sound.
//                          Propellers with the same blade rate: also their sum, as 'all'
// After a restart the sound begins anew (the state of the kernel is not in a checkpoint), in files with the time of the restart:
// sound_tones_t<time>.dat; a checkpoint writes the files of the run so far.
// The parts are added as pressures, never as levels.

#ifndef CORAL_SOUND_H_
#define CORAL_SOUND_H_

#include"coral/acoustic/coral_acoustic_kernel.h"
#include"coral/core/coral_types.h"
#include"coral/prop/coral_prop_load.h"
#include<limits>
#include<memory>
#include<ostream>
#include<string>
#include<vector>

namespace coral
{
    struct sound_settings
    {
        double c0 = 1500.0, rho = 1025.0, pref = 1.0e-6;
        bool surface = false;                                   // a free surface at z = 0 mirrors the sound (pressure 0)
        double from = std::numeric_limits<double>::quiet_NaN(); // of the tones; default: two revolutions after the start
        double every = 0.0;                                     // 0: at the end only
    };

    class sound_output
    {
    public:
        explicit sound_output(const sound_settings &s) : s_(s) {}
        // before the first step. An observer at x at t = 0 with a constant velocity
        void add_observer(const std::string &name, const Vec3 &x, const Vec3 &v=Vec3::Zero());
        void add_propeller(prop_load&);
        int observers() const {return (int)obs_.size();}
        int propellers() const {return (int)src_.size();}

        // the common range of the signals of all propellers at observer o; false: nothing has arrived yet
        // part 0 thickness, 1 loading, -1 both; propeller -1: all
        bool signal(int o, int propeller, int part, double &t0, std::vector<double> &p) const;
        double dt() const {return dt_;}

        void restarted(double t);                               // before the first step
        bool due(double t) const {return s_.every > 0.0 && t >= next_;}
        void write(const std::string &dir, double t, std::ostream *msg=nullptr);

    private:
        struct observer {std::string name; Vec3 x, v;};
        struct source
        {
            std::string name;
            const prop_load *p = nullptr;
            double f = 0.0;                                     // blade rate
            int nh = 1;                                         // harmonics resolved
            double from = 0.0, last = -std::numeric_limits<double>::infinity();
            Vec3 U = Vec3::Zero();
            std::unique_ptr<fwh_kernel> k;
        };
        void step(source&, double t, const std::vector<prop_surface>&);
        bool one_rate() const;

        sound_settings s_;
        double dt_ = 0.0, next_ = 0.0;
        std::string label_;
        std::vector<observer> obs_;
        std::vector<std::unique_ptr<source>> src_;
        std::vector<fwh_panel> buf_;
    };
}

#endif
