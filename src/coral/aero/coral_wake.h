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
// REEF3D::CORAL: wakes of the rotors in a wind farm (engineering models).
//
// Each rotor leaves a wake along the mean wind direction. A rotor's own inflow is the ambient wind minus the
// wakes of the other rotors (its own induction is the blade element momentum theory's).
//
// Deficit (Bastankhah and Porte-Agel 2014), in the frame of the wake centre, x downstream, r across:
//   dU/U = C(x) exp(-r^2 / (2 sigma^2)),   C = 1 - sqrt(1 - Ct / (8 (sigma/D)^2)),   sigma/D = k x/D + 0.2 sqrt(beta),
//   beta = (1 + sqrt(1 - Ct)) / (2 sqrt(1 - Ct))
// (the Gaussian that carries the momentum deficit of the thrust). U: the inflow of the rotor (with the wakes it is in),
// averaged over its disc, Ct = T / (1/2 rho A U^2) from the thrust of the blade element momentum theory. Where the
// radicand is negative (very near wake) and as an upper limit C = 1 - sqrt(1 - Ct), the deficit of the momentum theory.
// Growth rate k = 0.3837 I + 0.003678 (Niayifar and Porte-Agel 2016) with the turbulence intensity I at the rotor:
// ambient, plus the wake-added turbulence of the upstream rotors (Crespo and Hernandez 1996),
//   I+ = 0.73 a^0.8325 I0^0.0325 (x/D)^-0.32,  a = (1 - sqrt(1 - Ct))/2,   I = sqrt(I0^2 + max I+^2),
// I+ of a rotor weighted with the part of the disc inside its wake (radius 2 sigma);
// or k given. Several wakes at a point: the sum of the deficits (each of its rotor's own inflow), or the root of the
// sum of their squares.
//
// Time: the wake at the downstream distance x left its rotor x/U_c earlier (U_c = advection * U): it carries the
// position of the hub (surge, sway, heave of a floating turbine), the thrust coefficient and the inflow of that time.
// The states of the rotors are recorded every dt.
//
// Meandering (dynamic wake meandering after Larsen et al. 2008, with the Gaussian deficit in the meandering frame):
// planes of the wake are released at the rotor every dt and travel with U_c along the mean wind; across it they move
// with the ambient wind's fluctuations at the plane, averaged over the wake's cross-section and, along the wind, over
// filter wake diameters D_w = 4 sigma (the eddies larger than two wake diameters carry the wake), and low-pass
// filtered in time with f_c = U_c / (filter * D_w). The planes are moved at the records (step dt). The deficit of a
// point is that of the planes around it, about their centre, with the growth rate k_m of the meandering frame.
// Without fluctuations of the ambient wind the planes stay on the axis: the model above.
//
// Not modelled: the deflection of the wake of a yawed or tilted rotor, the ground, the deficit's own turbulence at
// the blades of a downstream rotor (only its effect on the growth rate).

#ifndef CORAL_WAKE_H_
#define CORAL_WAKE_H_

#include"coral/core/coral_load.h"
#include"coral/wind/coral_wind.h"
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    class rotor_aero;

    struct wake_settings
    {
        double k = -1.0;          // growth rate of the wake width; < 0: 0.3837 I + 0.003678
        double TI = 0.06;         // ambient turbulence intensity at hub height
        bool added_ti = true;     // the turbulence upstream rotors add to I
        bool rss = false;         // several wakes: root of the sum of the squared deficits (false: their sum)
        double advection = 1.0;   // convection speed of a wake / inflow speed of its rotor
        double dt = 1.0;          // interval of the records and of the planes [s]
        bool developed = true;    // the wakes exist from the start (false: they grow from the rotors)
        double length = 30.0;     // a wake is followed this many diameters downstream
        bool meander = false;
        double k_m = -1.0;        // growth rate in the meandering frame; < 0: as k
        double filter = 2.0;      // meandering by eddies larger than this many wake diameters
    };

    // the Gaussian wake: sigma/D, the centre-line deficit C and dU/U at (x, r), the added turbulence intensity
    double wake_sigma(double Ct, double k, double x_D);
    double wake_centre_deficit(double Ct, double k, double x_D);
    double wake_deficit(double Ct, double k, double D, double x, double r);
    double wake_added_ti(double Ct, double I0, double x_D);

    // what a wake needs of its rotor
    class wake_source
    {
    public:
        virtual ~wake_source() = default;
        // hub centre (global), tip radius, thrust along the shaft, air density
        virtual void state(const model&, double t, Vec3 &hub, double &R, double &T, double &rho) const = 0;
    };

    class wake_field : public std::enable_shared_from_this<wake_field>
    {
    public:
        wake_field(std::shared_ptr<const wind_inflow> ambient, const wake_settings&);

        // the rotors in the order they are added; the index is the one of inflow()
        int add_rotor(const rotor_aero*, const std::string &name);
        int add_source(std::unique_ptr<wake_source>, const std::string &name);
        int size() const {return (int)src_.size();}
        const std::string &rotor_name(int j) const {return name_[j];}

        // the wind a rotor sees: ambient minus the wakes of the others (self = -1: minus all wakes)
        std::shared_ptr<wind_inflow> inflow(int self) const;
        // the velocity the wakes take from the ambient wind at p (without the wake of rotor self)
        Vec3 deficit(int self, const Vec3 &p, double t) const;

        void initialize(const model&, double t0);
        void commit(const model&, double t, double dt);
        void save_state(std::vector<double>&) const;
        bool load_state(const std::vector<double>&, size_t &k);

        // the last record of rotor j: disc-averaged inflow, thrust coefficient, turbulence intensity, growth rate
        struct record {double t = 0.0; Vec3 c = Vec3::Zero(), d = Vec3::UnitX(); double Ct = 0.0, U = 0.0, I = 0.0, k = 0.0, D = 0.0;};
        const record &last(int j) const {return rec_[j].back();}
        // meandering: the centre of the wake of rotor j at the downstream distance x (false: no plane there)
        bool centre(int j, double x, Vec3 &c) const;
        const wake_settings &settings() const {return set_;}
        const wind_inflow &ambient() const {return *amb_;}

    private:
        struct plane {Vec3 c, d, vf; double Ct, U, k, D, x;};
        record sample(const model&, int j, double t) const;
        record at(int j, double te) const;
        double steady(int j, const Vec3 &p, double t, Vec3 &d) const;
        double meandering(int j, const Vec3 &p, Vec3 &d) const;
        Vec3 transverse(const plane&, double t) const;

        std::shared_ptr<const wind_inflow> amb_;
        wake_settings set_;
        std::vector<std::unique_ptr<wake_source>> src_;
        std::vector<std::string> name_;
        std::vector<std::vector<record>> rec_;
        std::vector<std::vector<plane>> pl_;       // oldest (farthest downstream) first
        double t_rec_ = 0.0;
        bool started_ = false;
    };

    // the wind of a rotor in the farm
    class wake_inflow : public wind_inflow
    {
    public:
        wake_inflow(std::shared_ptr<const wake_field> f, int self) : f_(std::move(f)), self_(self) {}
        Vec3 velocity(const Vec3 &p, double t) const override {return f_->ambient().velocity(p, t) - f_->deficit(self_, p, t);}
        double hub_speed(double t) const override {return f_->ambient().hub_speed(t);}
        Vec3 mean_direction(const Vec3 &p, double t) const override {return f_->ambient().mean_direction(p, t);}

    private:
        std::shared_ptr<const wake_field> f_;
        int self_;
    };

    // the wakes in the model: records and planes advanced with the converged steps; channels wake_<rotor>_U (inflow
    // of the rotor, disc average), _dU (what the wakes take of the ambient wind there), _Ct, _TI and, with
    // meandering, _y _z (the wake centre 5 D downstream of the rotor, across the mean wind and up, from its axis)
    class wake_load : public load
    {
    public:
        explicit wake_load(std::shared_ptr<wake_field> f, const std::string &name="wake") : f_(std::move(f)), name_(name) {}
        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void initialize(const model &m, double t0) override {f_->initialize(m, t0);}
        void eval(const model&, double, VecX&) const override {}
        void commit(const model &m, double t, double dt) override {f_->commit(m, t, dt);}
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double> &s) const override {f_->save_state(s);}
        bool load_state(const std::vector<double> &s, size_t &k) override {return f_->load_state(s, k);}

    private:
        std::shared_ptr<wake_field> f_;
        std::string name_;
    };
}

#endif
