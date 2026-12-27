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
// REEF3D::CORAL: the main rotor of a helicopter close above a deck that moves, and its jet on that deck.
//
// Rotor (uniform inflow, one disc): R, Nb blades of chord c, tip speed W R, sigma = Nb c/(pi R), linear twist th_tw, tip loss B
//   T = rho A (W R)^2 sigma a/2 [ th75 (B^3/3 + B mu^2/2) + th_tw (B^4 - B^3)/4 - lambda B^2/2 ],  th75 the collective at 0.75 R
//   lambda = (V_n + k_G v_i)/(W R)     V_n: the hub's velocity along the thrust axis relative to the air, mu W R: across it
//   v_i, dynamic (Carpenter and Fridovich 1953):   8/3 rho R^3 dv_i/dt = T - 2 rho A v_i sqrt(V_t^2 + (V_n + v_i)^2)
//   solved with the step (implicit), so the thrust reacts to a gust or to the deck at once and the induced velocity after it.
//   Power: 1.15 T k_G v_i + T V_n + rho A (W R)^3 sigma c_d0/8 (1 + 4.6 mu^2)
//
// Ground effect: k_G = 1/(1 + G),  G = f [0.0379 (2R/z)^2 - 0.0074]_+ /(1 + (V_t/v_i)^2)
//   Hayden's (1976) fit of the induced power of helicopters in hover, z the height of the hub above the deck along its normal
//   (at least 0.3 R), f the part of the disc above the deck (a flight deck ends: at its edges the cushion is lost), less with
//   wind across the disc as Cheeseman and Bennett (1957). The slope of the deck is in z and f only.
//   A deck that moves by w along its normal takes the air above it along, as a piston in a wall:
//   w (1 - z/sqrt(z^2 + b^2)), pi b^2 the area of the deck; it is part of V_n.
//
// Jet: the momentum that the rotor gives to the air, T, ends as a pressure on the deck: the ship carries the helicopter
//   before it has landed. The force follows T with the time the air takes from the disc down, z/(1.5 v_i). Footprint about the
//   point where the wake axis (skewed by the wind) meets the deck:
//   p(r) = p0 (0.3 + x) exp(-x),  x = (r/0.845 R)^3:   the peak at 0.75 R, nothing beyond 1.7 R, as measured under rotors at
//   0.9 to 2 R; the part beyond the edges of the deck goes into the sea and is not on the ship (channel _on_deck).
//   No fountain between fuselage and deck, no download on the fuselage, no recirculation at a hangar wall.
//
// Controls (heli_controls, set once per step by the pilot, coral_deck_pilot.h): collective, tilt of the tip-path plane forward
//   and to the left, yaw moment of the tail rotor (beyond the one that balances the torque); each follows its command with a
//   first-order lag. The tilt turns the thrust and gives the hub moment hub_k times the tilt.
// Descent: momentum theory without the vortex ring state: sink speeds up to about a quarter of v_i (a message beyond).
// The wind (wind_inflow) at the hub; fe: drag area of the fuselage in it.
// Air wake of the ship (air_wake, coral/wind/coral_air_wake.h): its mean over the disc is added to that wind. Its velocity along the
//   thrust axis differs over the disc, w = w_0 + K_f x_f + K_l x_l (least squares, x_f forward, x_l to the left): a blade of a rotor
//   that turns to the left (from above) flaps so that r dbeta/dt follows w, the disc tilts by K_l/W forward and -K_f/W to the left,
//   a quarter of a turn after the gust; with it go the thrust and the hub moment. The fuselage has the wake at its cog.
//
// Blades (flap_I > 0, coral_heli_blades.h): instead of the disc each blade by itself, on its flap hinge, turning through the wind and the wake's
//   eddies, with the dynamic inflow of Pitt and Peters. Then thrust, in-plane force and hub moment are those of the blades (with the pulses of
//   the blades' passage), the disc's tilt is that of the blades, the power that of the blades' torque + 0.15 T k_G v_i; controls tilt the
//   disc by the cyclic pitch; hub_k is that of the hinges, N/2 (e S W^2 + k). Ground effect, jet and pilot as with the disc. The torque
//   is still balanced by the tail rotor, the rotor speed constant. Time step: at most a tenth of a turn, better 1/45 (0.005 s at 258 rpm).

#ifndef CORAL_HELI_ROTOR_H_
#define CORAL_HELI_ROTOR_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include"coral/heli/coral_heli_blades.h"
#include"coral/wind/coral_air_wake.h"
#include"coral/wind/coral_wind.h"
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    struct heli_rotor_settings
    {
        int body = -1;
        Vec3 hub = Vec3::Zero();                // global at the set-up, as all points and directions here
        Vec3 axis = Vec3::UnitZ();              // of the shaft, up
        Vec3 forward = Vec3::UnitX();           // of the helicopter
        double R = 0.0, chord = 0.0, omega = 0.0;
        int blades = 4;
        double twist = 0.0;                     // [rad] over the radius (negative: washout)
        double a = 5.73, cd0 = 0.01, B = 0.97;
        double mass = -1.0;                     // all-up mass, < 0: of the body (the thrust at the start holds it)
        double hub_k = 0.0;                     // [N m/rad]
        double fe = 0.0;                        // [m^2]
        double rho = 1.225;
        double tau_c = 0.1, tau_t = 0.1;        // lags of the collective, of the tilt and the tail rotor
        const air_wake *wake = nullptr;         // of the ship, a load of the same model
        // blades, each by itself (flap_I > 0): hinge from the shaft, about it: inertia, first moment (< 0: uniform blade); mass (< 0: so); spring
        double flap_e = 0.0, flap_I = 0.0, flap_S = -1.0, flap_m = -1.0, flap_k = 0.0;
        double tau_s = 0.05;                    // lag of the swashplate, in place of tau_c and tau_t for the tilt

        bool deck = false;
        int deck_body = -1;
        Vec3 deck_p = Vec3::Zero(), deck_n = Vec3::UnitZ(), deck_along = Vec3::UnitX();    // its centre, normal, length direction
        double deck_L = 0.0, deck_W = 0.0;
    };

    struct heli_controls
    {
        double theta = 0.0;                     // collective at 0.75 R [rad]
        double fwd = 0.0, left = 0.0;           // tilt of the tip-path plane [rad]
        double yaw = 0.0;                       // [N m], positive to the left
    };

    class heli_rotor : public load
    {
    public:
        heli_rotor(const model&, const heli_rotor_settings&, std::shared_ptr<const wind_inflow>, const std::string &name="rotor");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(s_.body); if(s_.deck) b.push_back(s_.deck_body);}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        // what the rotor and its jet do at time t
        struct result
        {
            double T = 0.0, vi = 0.0, kG = 1.0, P = 0.0;
            double z = 0.0;                     // hub above the deck
            double f = 0.0;                     // part of the disc above it
            double Vn = 0.0, Vt = 0.0;
            Vec3 tn = Vec3::UnitZ();            // thrust axis
            Vec3 pj = Vec3::Zero();             // centre of the footprint
            double Fj = 0.0;                    // the jet's force, all of it
            Vec3 uw = Vec3::Zero();             // the wake's mean velocity over the disc
            double tf = 0.0, tl = 0.0;          // the tilt of the disc by its differences, forward and to the left; with blades: all of it
            // with blades
            Vec3 V = Vec3::Zero();              // of the hub in the air
            Vec3 up = Vec3::Zero();             // the air that the deck pushes up
            Vec3 F = Vec3::Zero(), M = Vec3::Zero();    // on the body at the hub
            heli_blade_state b;
            double alpha = 0.0;                 // largest angle of attack beyond half the radius
        };
        result state(const model&, double t) const;
        // steady thrust and induced velocity at a collective, or the collective of a thrust; at the present place
        double trim(const model&, double t, double T) const;
        void set_steady(const model&, double t, double theta);

        heli_controls command;                  // set from outside
        const heli_controls &controls() const {return c_;}
        void set_controls(const heli_controls &c) {command = c_ = c;}
        const heli_rotor_settings &settings() const {return s_;}
        const heli_blades *blades() const {return blades_.get();}
        double mass() const {return mass_;}
        double dT_dtheta() const;               // at a constant induced velocity
        double hub_height() const {return hub_h_;}      // above the cog, along the shaft
        // pressure of the jet of force F at the distance r of its centre
        double pressure(double r, double F) const;
        // the largest mean outwash velocity (at about 1.75 R from the centre) for the thrust T, hub at z above the deck: 2.0 v_h
        // at z/R 0.87 and below, 1.8 v_h from 1.14 on (measured between 0.87 and 2.1)
        double outwash(double T, double z) const;

    private:
        heli_controls lagged(double t) const;
        // the part of the jet's force on the deck and its centre, from the deck's centre in its body's frame
        double on_deck(const model&, const result&, Vec3 &pc) const;
        double deck_part(const Vec3 &d) const;          // smooth 0 .. 1 of a point d from the deck's centre, body frame
        double thrust(double theta, double Vn, double Vt, double v, double kG) const;
        // v_i after h from vi_ with the thrust that belongs to it; h < 0: steady
        void inflow(double theta, double Vn, double Vt, double G, double h, double &v, double &T, double &kG) const;
        void geometry(const model&, double t, result&, double &G0) const;
        // blades: the hub's motion, the air at a point, the steady state (over a turn) at a collective, with the cyclic for no tilt
        heli_hub hub(const model&, const result&, double G0) const;
        heli_blades::air air_at(const model&, const result&) const;
        double settle(const model&, double t, double theta, heli_blade_state&, double &tc, double &ts) const;    // the mean thrust

        std::string name_;
        heli_rotor_settings s_;
        std::shared_ptr<const wind_inflow> wind_;
        Vec3 sh_, ax_, fw_, lf_;                // hub, shaft, forward, left in the body frame
        Vec3 dp_, dn_, da_, db_;                // the deck in its body's frame
        double A_ = 0.0, sigma_ = 0.0, mass_ = 0.0, hub_h_ = 0.0;
        std::vector<double> qr_, qw_;           // rings of the footprint: r/R, part of the force
        std::vector<double> qd_;                // rings of the disc: r/R
        // state at the last step's end
        heli_controls c_;
        double t_ = 0.0, vi_ = 0.0, Fj_ = 0.0, tau_j_ = 0.5;
        bool told_ = false;
        // blades
        std::shared_ptr<const heli_blades> blades_;
        heli_blade_state b_;
        double tc0_ = 0.0, ts0_ = 0.0;          // cyclic pitch found at the start
    };
}

#endif
