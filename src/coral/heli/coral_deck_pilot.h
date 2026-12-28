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
// REEF3D::CORAL: a pilot who lands a helicopter on a deck that moves; it sets the controls of a heli_rotor once per step.
//
// Phases (channel <name>_phase)
//   0 approach  the foot of the helicopter (a point between its wheels, at the ground) moves from where it is to above the spot,
//               from t0 on within a time T (smooth), at the height it has to the hover height
//   1 hover     over the spot at the hover height, until t >= go and the deck has been quiet: |roll|, |pitch| and the vertical speed of
//               the spot below their limits for a time without a break (a pilot waits for the lull; he does not know the future)
//   2 descent   at the sink speed
//   3 deck      the wheels carry 5 % of the weight: the collective goes down to flat pitch within 'dump' seconds, the cyclic and the
//               tail rotor to neutral (with blades the trim goes with the collective),
//               or, with 'level', the stick goes on: it holds the shaft along the deck's normal (2.5 rad/s, up to 0.14 rad, a hand with a
//               lag of 0.2 s) until the collective is down and all wheels have carried 80 % of the weight for a second; from here on only the wheels hold the helicopter (and a winch, structure/coral_winch.h)
// The pilot flies on the mean deck, not on its heave: the height counts from the height of the spot through a low-pass of
//   10 s, the position and the heading from the spot and the deck through critically damped filters of 0.5 rad/s.
// Loops: height by the collective (w_z), position by the attitude (w_h, tilt up to 0.15 rad), attitude by the tilt of the
//   tip-path plane (2.5 rad/s, up to 0.14 rad), heading by the tail rotor (1 rad/s); integrals trim out the wind and, slowly, the
//   ground effect: the cushion is felt. A rotor with blades pulls to one side and tips in the wind: the pilot holds that with a bank and a
//   trim of the stick, known at the start, that follows with 5 s.
// wheels: the contacts of the wheels with the deck (structure/coral_contact.h).
// What came out is printed (touch-down: time, speed of the foot towards the deck, place, roll and pitch; largest wheel load).

#ifndef CORAL_DECK_PILOT_H_
#define CORAL_DECK_PILOT_H_

#include"coral/core/coral_load.h"
#include"coral/heli/coral_heli_rotor.h"
#include"coral/structure/coral_contact.h"
#include<string>
#include<vector>

namespace coral
{
    struct deck_pilot_settings
    {
        Vec3 foot = Vec3::Zero(), spot = Vec3::Zero();      // global at the set-up
        double hover = 5.0, sink = 1.0, go = 0.0;
        double t0 = 0.0, T = 0.0;                           // approach
        double roll = -1.0, pitch = -1.0, speed = -1.0, quiet = 0.0;    // limits [rad, m/s], < 0: none; time [s]
        double flat = 0.0, dump = 1.0;                      // collective on the deck [rad]
        double w_z = 0.9, w_h = 0.6;                        // [rad/s]
        bool level = false;                                 // on the deck: hold the fuselage level with it until the wheels carry
    };

    class deck_pilot : public load
    {
    public:
        // the rotor and the contacts must live as long as the pilot (they are loads of the same model, added before it)
        deck_pilot(const model&, heli_rotor&, const std::vector<const contact_load*> &wheels, const deck_pilot_settings&,
                   const std::string &name="pilot");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void initialize(const model&, double t0) override;
        void eval(const model&, double, VecX&) const override {}
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        int phase() const {return phase_;}
        double touch_time() const {return t_touch_;}
        double touch_speed() const {return v_touch_;}
        double largest_load() const {return N_max_;}

    private:
        // of the foot over the spot: height along the deck's normal and its rate, place along the deck and across it
        void over_spot(const model&, double &h, double &hd, double &x, double &y) const;
        void deck_angles(const model&, double &roll, double &pitch) const;
        double wheel_load(const model&) const;
        double heading(const model&) const;

        std::string name_;
        heli_rotor *rotor_;
        std::vector<const contact_load*> wheels_;
        deck_pilot_settings p_;
        int heli_, ship_;
        Vec3 sf_, ss_, da_, dn_, fw_, ax_;          // foot; spot, along, normal of the deck; forward, shaft: body frames
        double theta0_ = 0.0, gain_ = 0.0, psi_off_ = 0.0;
        Vec3 off0_ = Vec3::Zero();                  // the foot from the spot at the start (deck's directions), height
        // state
        int phase_ = 0;
        double zm_ = 0.0, zr_ = 0.0, vr_ = 0.0, iz_ = 0.0;      // mean height of the spot, reference height above it and its rate
        Vec3 xr_ = Vec3::Zero(), ur_ = Vec3::Zero(), ih_ = Vec3::Zero();
        double psi_ = 0.0, psid_ = 0.0;
        double trim_f_ = 0.0, trim_l_ = 0.0;        // rotor with blades: the tilt against its steady moments
        double t_bad_ = -1.0e30, t_touch_ = -1.0, v_touch_ = 0.0, N_max_ = 0.0, t_rest_ = -1.0;
        double lev_f_ = 0.0, lev_l_ = 0.0, t_carry_ = 0.0;      // the stick with 'level'; since when the wheels carry
        bool told_ = false;
    };
}

#endif
