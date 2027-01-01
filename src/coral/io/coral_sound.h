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
//                          A rudder with 'blade_rate' (coral_slipstream.h) is a source of its own there and in the files below, its forces as points: loading only
//   sound_directivity.dat  of arcs of observers (add_arc): per arc, propeller and angle the level of the resolved tones, of their thickness, loading
//                          and cavity, and of every harmonic. No signals in time, no broadband sound of these points
//                          With a cavity (given or computed, coral/prop/) its sound is a part too, and in the sum: that of its sources on the
//                          blades. Beside it, in no sum, that of the same cavities as points with their volumes and forces, 'as volumes',
//                          as a check: the two differ by what the size of a cavity does close to it. Of a given one only harmonics with at least 8 of
//                          the angles of its file per period: what is between them is not in the data (4.5: errors of 16 to 33 %)
//   sound_permeable.dat, sound_<observer>_<surface>.dat    of the permeable surfaces, if there are any (coral/prop/coral_prop_permeable.h),
//                          beside the sound of the blades of the same propeller in the same time. Each is a total of its own: the sound
//                          of a permeable surface has the blades inside it, it is in no sum. Observers inside a surface are left out.
//                          The difference of the two and its share: the quadrupoles inside the surface, but also the force on the sheets of the
//                          wake, which stay where they are put, and in a wake field the force that Bernoulli's pressure leaves out there. In
//                          uniform inflow it is of the order of the quadrupoles, in a wake field most of it is the model (coral/prop/README.md)
//   sound_broadband.dat    of propellers with a line acoustic_broadband (coral/acoustic/coral_acoustic_broadband.h), per observer and third octave from
//                          the blade rate on: mean square [Pa^2] and level of every mechanism, of the resolved tones in the band, and of all together:
//                          mean squares are added, for the broadband sound has no phase to the tones. More than one propeller: also their
//                          sum, as 'all'. sound_broadband_density.dat: the same mechanisms as densities [Pa^2/Hz], 4 values per third octave.
//                          Models, no signals in time: they are in none of the files above. Over the same whole revolutions as the tones.
//                          Cavitation is empirical and begins at a frequency of its own: below it the total is without it.
//                          With both 'cavitation' and 'tip_vortex' the total takes the larger one in every cell, never both
//                          With 'trailing_edge' the file says on what part of the blades the boundary layers are turbulent, only those sound, and where
//                          they separate ahead of the edge (coral/prop/coral_prop_boundary.h)
//                          Of a propeller in turbulence (word turbulence of its line, coral/prop/coral_prop_turbulence.h) also 'turbulence_panels': what its
//                          signal has between the tones, as a power density (Hann, segments of 4 revolutions), up to the frequency that steps
//                          and panels resolve. The inflow is a model, the answer of the blades is computed. Never written without that word:
//                          then what is there is numerical. If the same propeller has 'turbulence' by Amiet's strips as well, both are shown, but
//                          the total takes the panels as far as they go and the strips above, never both. The random signal is in
//                          sound_<observer>.dat too, and a little of it in the tones: the density times 1/(time of the tones)
//   sound_hull.dat         with a hull that throws the sound back (set_hull, coral/acoustic/coral_acoustic_scatter.h): per observer, propeller and harmonic the sound without it (that of
//                          sound_tones.dat), what the hull adds, and both together; sound_hull_directivity.dat: levels without and with it on the arcs. The hull is rigid. In
//                          no other file: they are all without it. Only for observers that go with the ship, outside of the hull. The hull hears the revolutions after the
//                          time 'from', the observers those that have arrived: the same once all repeats itself every revolution
//   sound_sidebands.dat    with an encounter period (a ship in waves): the blade rate and its harmonics k f are modulated, which gives tones at k f + m/period. Per observer and propeller
//                          their amplitudes, phases and levels, and the level minus that of the harmonic; harmonic 0: the slow pressure itself at m/period. Over the
//                          largest whole number of periods after the time 'from', two at least (ten tell them apart from other slow changes)
//   sound_<observer>_level.dat   level against time: of every harmonic and of all of them together, over a revolution around the time in the first column,
//                          a line per blade passage. A change that is faster than a revolution is not in it
// After a restart the sound begins anew (the state of the kernel is not in a checkpoint), in files with the time of the restart:
// sound_tones_t<time>.dat; a checkpoint writes the files of the run so far.
// The parts are added as pressures, never as levels.

#ifndef CORAL_SOUND_H_
#define CORAL_SOUND_H_

#include"coral/acoustic/coral_acoustic_broadband.h"
#include"coral/acoustic/coral_acoustic_kernel.h"
#include"coral/acoustic/coral_acoustic_scatter.h"
#include"coral/acoustic/coral_acoustic_spectrum.h"
#include"coral/core/coral_types.h"
#include"coral/prop/coral_prop_load.h"
#include<functional>
#include<limits>
#include<memory>
#include<ostream>
#include<string>
#include<utility>
#include<vector>

namespace coral
{
    struct sound_settings
    {
        double c0 = 1500.0, rho = 1025.0, pref = 1.0e-6;
        bool surface = false;                                   // a free surface at z = 0 mirrors the sound (pressure 0)
        double from = std::numeric_limits<double>::quiet_NaN(); // of the tones; default: two revolutions after the start
        double every = 0.0;                                     // 0: at the end only
        double encounter = 0.0;                                 // period [s] for the sidebands, 0: none
        int orders = 3;                                         // of them to each side
        bool level_time = false;
        double sampling = 0.0;                                  // of the signals [Hz], 0: as many as the steps of the propeller
    };

    class sound_output
    {
    public:
        explicit sound_output(const sound_settings &s) : s_(s) {}
        // before the first step. An observer at x at t = 0 with a constant velocity
        void add_observer(const std::string &name, const Vec3 &x, const Vec3 &v=Vec3::Zero());
        // n points on a circle for the directivity, axes a and b (unit vectors): x + radius (a cos + b sin) at t = 0, the angle from 0 on. With a
        // free surface those above it are left out
        void add_arc(const std::string &name, const Vec3 &x, double radius, const Vec3 &a, const Vec3 &b, int n, const Vec3 &v=Vec3::Zero());
        void add_propeller(prop_load&);
        // before the start of the propeller
        void add_permeable(const std::string &name, prop_load&, const prop_permeable_settings&);
        // a body beside the propeller with forces at its blade rate (a rudder, io/coral_slipstream.h), after all propellers: a source of its own in all files, with the loading alone,
        // in the sum of its propeller's rate. To be called after every step of the propeller with the forces on the water as points; always as many of them
        std::function<void(double t, const std::vector<prop_volume>&)> add_body(const std::string &name, prop_load&);
        // a rigid body that throws the sound of all sources back, before the first step: panels where they are at t = 0, with a constant velocity
        void set_hull(std::shared_ptr<const scatter_body>, const Vec3 &v=Vec3::Zero());
        // a broadband mechanism on the blades, before add_propeller; files up to the frequency to [Hz]
        void add_broadband(const prop_load&, std::shared_ptr<const section_noise>, double to);
        const sound_settings &settings() const {return s_;}
        int permeables() const {return (int)per_.size();}
        int observers() const {return (int)obs_.size();}        // with the points of arcs
        int propellers() const {return (int)src_.size();}       // with the bodies beside them

        // the common range of the signals of all propellers at observer o; false: nothing has arrived yet
        // part 0 thickness, 1 loading, 2 cavity, -1 their sum, 3 the cavity as volumes (in no sum); propeller -1: all
        bool signal(int o, int propeller, int part, double &t0, std::vector<double> &p) const;
        // of permeable surface i, and that of the blades of its propeller at the same times; false also for an observer inside
        bool permeable_signal(int o, int i, double &t0, std::vector<double> &p, std::vector<double> &blades) const;
        double dt() const {return dt_;}
        // density [Pa^2/Hz] of mechanism k of a propeller at observer o, mean over the cells between the edges and the time t0 < t <= t1
        std::vector<double> broadband(int o, int propeller, int k, double t0, double t1, const std::vector<double> &edges) const;
        // of a propeller in turbulence: the density of its signal without the tones, over the whole revolutions at the end; empty: less than four
        sound_density between_tones(int o, int propeller) const;
        const std::vector<sound_strips> &strips(int propeller) const {return src_[propeller]->strips;}  // that are kept for it
        sound_vortex vortex(int propeller) const;               // the strongest one of them from a tip
        double swept(int propeller) const;                      // the part of the disc swept with a sheet cavity in the time of the tones

        void restarted(double t);                               // before the first step
        bool due(double t) const {return s_.every > 0.0 && t >= next_;}
        void write(const std::string &dir, double t, std::ostream *msg=nullptr);

    private:
        struct observer {std::string name; Vec3 x, v; bool arc = false;};
        struct arc {std::string name; std::vector<std::pair<int, double>> at;};         // observers and their angles [deg]
        struct source
        {
            std::string name;
            const prop_load *p = nullptr;
            bool body = false;                                  // beside p: forces as points
            int number = -1;                                    // of a permeable surface of p, -1: the blades
            std::vector<bool> inside;                           // per observer, of that surface at its start: no sound there
            std::vector<int> cavity;                            // panels of the blades with sources, surface 1 of the kernel; 2: the volumes
            double f = 0.0;                                     // blade rate
            int nh = 1;                                         // harmonics resolved
            double from = 0.0, last = -std::numeric_limits<double>::infinity();
            Vec3 U = Vec3::Zero();
            std::unique_ptr<fwh_kernel> k;
            // on the hull; and at the observers what is in the hull, with the opposite sign: the root of a blade in the boss of the ship, the top of a rudder. The kernel hears it
            std::unique_ptr<sound_harmonics> at_hull, hidden;
            double hides = 0.0;                                 // the part of its panels, mean over the steps fed
            long fed = 0;
            int close = 0;                                      // panels of its blades that are closer to the hull than the size of a panel there, at the first step fed
            Vec3 hub = Vec3::Zero();                            // relative to the hull when it was fed first
            double drift = 0.0;                                 // the largest distance from there since
            // broadband: the mechanisms, and the strips at every keep-th step from the first one that is kept
            std::vector<std::shared_ptr<const section_noise>> model;
            std::vector<sound_strips> strips;
            long steps = 0, keep = 1, first = -1;
            int again = 1;                                      // of the strips kept: the blades stand as before after this many
        };
        struct tone_sum {int o, i; double t0, t1; std::vector<sound_tone> c;};         // of propeller i (or all) at o, in that time
        void write_sidebands(const std::string &dir, std::ostream *msg) const;
        void write_level_time(const std::string &dir) const;
        // the signal of propeller i, or of all (i == propellers()), from its time 'from' on; harmonics resolved and blade rate. false: nothing there
        bool whole_signal(int o, int i, double &t0, std::vector<double> &p, int &nh, double &f) const;
        void step(source&, double t, const std::vector<prop_surface>&);
        void open(source&, double t);                           // observers and times, after its surfaces
        void feed_hull(source&, double t, const std::vector<fwh_panel>&) const;
        bool hears_hull(int o) const;                           // goes with the hull and is not in it
        void keep_strips(source&, double t);
        sound_medium medium(const source&) const;
        static bool has(const source&, const std::string &mechanism);
        bool one_rate() const;
        bool cavity() const;                                    // of any propeller
        double computed() const;                                // highest frequency of the turbulence of all propellers in it, 0: none
        static bool range(const std::vector<const source*>&, int o, double dt, long &k0, long &k1);
        static void add(const source&, int o, int part, long k0, std::vector<double> &p);
        // whole revolutions at the end of a signal of n values from the time from on: the number of values, 0: less than one
        long whole(long n, double t0, double from, const source&) const;
        std::vector<sound_tone> tones(const std::vector<double> &p, double t0, double from, const source&, int nh) const;
        void write_directivity(const std::string &dir, std::ostream *msg);
        void write_hull(const std::string &dir, const std::vector<tone_sum>&, std::ostream *msg);
        void write_permeable(const std::string &dir, std::ostream *msg);
        void write_broadband(const std::string &dir, const std::vector<tone_sum>&, std::ostream *msg);

        sound_settings s_;
        double dt_ = 0.0, next_ = 0.0;
        std::string label_;
        std::vector<observer> obs_;
        std::vector<arc> arc_;
        std::vector<std::unique_ptr<source>> src_, per_;
        std::vector<fwh_panel> buf_;
        std::shared_ptr<const scatter_body> hull_;
        Vec3 hull_v_ = Vec3::Zero();
        std::vector<std::pair<const prop_load*, std::shared_ptr<const section_noise>>> broad_;
        double to_ = 0.0;                                       // [Hz], of the broadband sound
    };
}

#endif
