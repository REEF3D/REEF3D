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
// REEF3D::CORAL: Morison loads on slender cylindrical members of a body (strip theory). Per unit length,
#include"coral/hydro/coral_lifted_object.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

namespace
{
    const double p_atm = 101325.0, rho_atm = 1.225;     // the air at the surface

    double table(const std::vector<double> &x, const std::vector<double> &y, double v)
    {
        if(v <= x.front()) return y.front();
        if(v >= x.back()) return y.back();
        const size_t i = std::upper_bound(x.begin(), x.end(), v) - x.begin();
        return y[i-1] + (y[i] - y[i-1])*(v - x[i-1])/(x[i] - x[i-1]);
    }
}

double lifted_object::plate(double a, double b)
{
    // DNV-RP-N103, appendix A: C pi/4 a^2 b, a the shorter side
    static const std::vector<double> r = {1.0, 1.25, 1.59, 2.0, 2.5, 3.17, 4.0, 5.0, 6.25, 8.0, 10.0, 1.0e3},
                                     C = {0.579, 0.642, 0.704, 0.757, 0.801, 0.840, 0.872, 0.897, 0.917, 0.934, 0.947, 1.0};
    if(a > b) std::swap(a, b);
    return table(r, C, b/a)*0.25*M_PI*a*a*b;
}

double lifted_object::height_factor(double H, double A)
{
    const double l = std::sqrt(A)/(H + std::sqrt(A)), l2 = l*l;
    return 1.0 + std::sqrt((1.0 - l2)/(2.0*(1.0 + l2)));
}

double lifted_object::perforation_factor(double p)
{
    p *= 100.0;
    if(p <= 5.0) return 1.0;
    if(p < 34.0) return 0.7 + 0.3*std::cos(M_PI*(p - 5.0)/34.0);
    return std::exp((10.0 - p)/28.0);
}

lifted_object::lifted_object(const model &m, int body, const Vec3 &bottom, const lifted_settings &c,
                             std::shared_ptr<const wave_kinematics> waves, double rho, double g, const std::string &name)
    : name_(name), b_(body), c_(c), waves_(std::move(waves)), rho_(rho), g_(g)
{
    auto fail = [&](const std::string &s) {throw std::runtime_error("coral::lifted_object " + name_ + ": " + s);};
    if(b_ < 0) fail("the ground cannot be lifted");
    if(!(c_.Lx > 0.0 && c_.Ly > 0.0 && c_.H > 0.0)) fail("the dimensions must be > 0");
    if(c_.perforation < 0.0 || c_.perforation > 0.5) fail("perforation: 0 to 0.5 (beyond, use members)");
    if(c_.nx < 1 || c_.ny < 1) fail("at least one column");
    if(!(c_.Cs > 0.0)) fail("Cs must be > 0");
    if(c_.th.size() != c_.tA.size() || c_.th.size() == 1) fail("the table of the added mass needs two columns and two rows");
    for(size_t i=1; i<c_.th.size(); ++i)
        if(!(c_.th[i] > c_.th[i-1])) fail("the submergence in the table must increase");
    const rigid_body &b = m.body(b_);
    const double D = c_.Lx;
    Ap_ = c_.cylinder ? 0.25*M_PI*D*D : c_.Lx*c_.Ly;
    V_ = c_.volume >= 0.0 ? c_.volume : Ap_*c_.H;
    if(V_ > Ap_*c_.H*(1.0 + 1.0e-9)) fail("the volume of the material is larger than the part");
    const double pf = perforation_factor(c_.perforation);
    A33o_ = rho_*pf*c_.k33*(c_.cylinder ? D*D*D/3.0 : plate(c_.Lx, c_.Ly));
    if(c_.cylinder)
    {
        static const std::vector<double> r = {0.0, 1.2, 2.5, 5.0, 9.0, 1.0e3}, C = {0.35, 0.62, 0.78, 0.90, 0.96, 1.0};
        A11_ = A22_ = rho_*pf*c_.k11*table(r, C, c_.H/D)*Ap_*c_.H;
    }
    else
    {
        A11_ = rho_*pf*c_.k11*plate(c_.Ly, c_.H)*height_factor(c_.Lx, c_.Ly*c_.H);
        A22_ = rho_*pf*c_.k11*plate(c_.Lx, c_.H)*height_factor(c_.Ly, c_.Lx*c_.H);
    }
    // first contact: dA/dh = 1/2 rho Cs Ap at h = 0
    delta_ = 0.5*A33o_/(0.5*rho_*c_.Cs*Ap_*pf);

    bottom_ = b.to_body(bottom);
    if(c_.cylinder)
    {
        const int n = c_.nx*c_.ny;      // equal areas on a spiral
        for(int i=0; i<n; ++i)
        {
            const double r = 0.5*D*std::sqrt((i + 0.5)/n), a = i*M_PI*(3.0 - std::sqrt(5.0));
            col_.push_back(bottom_ + Vec3(r*std::cos(a), r*std::sin(a), 0.0));
        }
    }
    else
        for(int j=0; j<c_.ny; ++j)
            for(int i=0; i<c_.nx; ++i)
                col_.push_back(bottom_ + Vec3(((i + 0.5)/c_.nx - 0.5)*c_.Lx, ((j + 0.5)/c_.ny - 0.5)*c_.Ly, 0.0));
    if(c_.chamber)
    {
        Ac_ = c_.A_chamber > 0.0 ? c_.A_chamber : Ap_;
        if(Ac_ > Ap_*(1.0 + 1.0e-9)) fail("the chamber is wider than the part");
        if(c_.A_bottom < 0.0) {c_.A_bottom = Ac_; c_.Cd_bottom = 1.0;}
        if(!(c_.A_bottom > 0.0) || c_.A_bottom > Ac_*(1.0 + 1.0e-9)) fail("the opening at the bottom: > 0, at most the plan area");
        if(c_.A_vent < 0.0 || c_.A_vent > 0.5*Ac_) fail("vent: 0 to half the plan area");
        if(!(c_.cushion > 0.0) || c_.cushion > 0.5) fail("cushion: > 0, at most 0.5 of the height");
        le_ = 0.61*std::sqrt(c_.A_bottom/M_PI);         // the water that moves with the column at its open end
        mc_ = rho_atm*Ac_*c_.H*c_.cushion;
    }
}

// the added mass without its growth at the first contact
double lifted_object::solid(double h) const
{
    if(h <= c_.H)
        return 0.5*A33o_*height_factor(2.0*std::max(h, 0.0), Ap_);
    const double a = 0.5*A33o_*height_factor(2.0*c_.H, Ap_), b = A33o_*height_factor(c_.H, Ap_);
    return a + (b - a)*(1.0 - std::exp(-(h - c_.H)/(0.35*std::sqrt(Ap_))));
}

double lifted_object::added_mass(double h) const
{
    if(h <= 0.0)
        return 0.0;
    if(!c_.th.empty())
        return table(c_.th, c_.tA, h);
    if(c_.chamber && c_.A_bottom > 0.999*Ac_)
        // open at the bottom: only the top of the lid; the water inside is the chamber's
        return h <= c_.H ? 0.0 : 0.5*A33o_*(1.0 - std::exp(-(h - c_.H)/(0.35*std::sqrt(Ap_))));
    // the slope itself starts within some per cent of delta: the first touch is no jump of the force
    return solid(h)*(1.0 - std::exp(-h*h/(h + 0.05*delta_)/delta_));
}

double lifted_object::added_mass_slope(double h) const
{
    const double q = std::sqrt(Ap_), d = 0.35*q;
    if(h <= 0.0)
        return 0.0;
    if(!c_.th.empty())
    {
        const auto i = std::upper_bound(c_.th.begin(), c_.th.end(), h) - c_.th.begin();
        return i == 0 || i == (long)c_.th.size() ? 0.0 : (c_.tA[i] - c_.tA[i-1])/(c_.th[i] - c_.th[i-1]);
    }
    if(c_.chamber && c_.A_bottom > 0.999*Ac_)
        return h <= c_.H ? 0.0 : 0.5*A33o_*std::exp(-(h - c_.H)/d)/d;
    const double x = h*h/(h + 0.05*delta_), dx = h*(h + 0.1*delta_)/((h + 0.05*delta_)*(h + 0.05*delta_)), e = std::exp(-x/delta_);
    double ds;
    if(h <= c_.H)
    {
        const double l = q/(2.0*h + q), n = 1.0 + l*l, r = std::sqrt((1.0 - l*l)/(2.0*n));
        ds = A33o_*l*l*l/(q*n*n*std::max(r, 1.0e-12));         // d/dh of 1/2 A f(2 h)
    }
    else
        ds = (A33o_*height_factor(c_.H, Ap_) - 0.5*A33o_*height_factor(2.0*c_.H, Ap_))*std::exp(-(h - c_.H)/d)/d;
    return ds*(1.0 - e) + solid(h)*e*dx/delta_;
}

double lifted_object::added_mass_side(double h, int d) const
{
    const double A = d == 0 ? A11_ : A22_;
    if(h <= 0.0)
        return 0.0;
    if(h <= c_.H)
        return 0.7*A*h*h/(c_.H*c_.H);
    return A*(1.0 - 0.3*std::exp(-(h - c_.H)/(0.35*std::sqrt((d == 0 ? c_.Ly : c_.Lx)*c_.H))));
}

lifted_object::water lifted_object::solve_chamber(double h, double az, double dt) const
{
    const double H = c_.H, po = rho_*g_*std::max(h, 0.0), pl = rho_*g_*std::max(h - H, 0.0);
    const double kb = 0.5*rho_/(c_.Cd_bottom*c_.Cd_bottom*c_.A_bottom*c_.A_bottom), Cv = c_.Cd_vent*c_.A_vent;
    const bool dry = h <= H;
    const double full = rho_atm*Ac_*H;
    water w;
    if(h <= 0.0 && w_.s <= 0.0)
    {
        w.m = full;                     // in the air
        return w;
    }
    if(static_)
    {
        // at rest: the vents have let the air out, or it is compressed under the closed lid
        w.m = c_.A_vent > 0.0 ? std::max(mc_, dry ? rho_atm*Ac_*(H - std::max(h, 0.0)) : mc_) : w_.m;
        double a = 0.0, b = po + 1.0;           // the pressure at the bottom outside is the most it can be
        for(int i=0; i<80; ++i)
        {
            const double p = 0.5*(a + b), s = H - std::min(H, w.m/(rho_atm*Ac_)*p_atm/(p_atm + p));
            (rho_*g_*(std::max(h, 0.0) - s) - p > 0.0 ? a : b) = p;
        }
        w.p = 0.5*(a + b);
        w.s = H - std::min(H, w.m/(rho_atm*Ac_)*p_atm/(p_atm + w.p));
        if(dry && c_.A_vent > 0.0) {w.p = 0.0; w.s = std::max(h, 0.0);}
        return w;
    }
    // the state after dt for the pressure p of the air, and what is left of the momentum of the column
    auto residual = [&](double p, water &q)
    {
        const double pa = std::max(p_atm + p, 1.0), dp = p - pl;
        double dm = 0.0, Vw = 0.0;      // air out [kg], water in through the vents [m^3]
        if(Cv > 0.0)
        {
            if(dp > 0.0)
            {
                const double out = dt*Cv*std::sqrt(2.0*rho_atm*pa/p_atm*dp), have = std::max(w_.m - mc_, 0.0);
                dm = std::min(out, have);
                if(out > have) Vw = -(1.0 - have/out)*dt*Cv*std::sqrt(2.0*dp/rho_);
            }
            else if(dry) dm = -dt*Cv*std::sqrt(2.0*rho_atm*(-dp));
            else Vw = dt*Cv*std::sqrt(2.0*(-dp)/rho_);
        }
        q.p = p;
        q.m = std::max(w_.m - dm, mc_);
        q.s = H - q.m/(rho_atm*Ac_)*p_atm/pa;
        q.U = (q.s - w_.s)/dt;
        const double Qb = Ac_*q.U - Vw/dt;
        return po - rho_*g_*q.s - p - kb*std::fabs(Qb)*Qb - rho_*(std::max(q.s, 0.0) + le_)*((q.U - w_.U)/dt + az);
    };
    // falls with p: bracket around the last pressure, then regula falsi with bisection
    double a = w_.p, b = w_.p, fa, fb, d = 100.0 + 0.1*std::fabs(w_.p);
    water q;
    fa = fb = residual(a, q);
    for(int i=0; i<60 && fa < 0.0; ++i, d*=2.0) {b = a; fb = fa; a = std::max(a - d, -0.999*p_atm); fa = residual(a, q); if(a <= -0.998*p_atm) break;}
    d = 100.0 + 0.1*std::fabs(w_.p);
    for(int i=0; i<60 && fb > 0.0; ++i, d*=2.0) {a = b; fa = fb; b += d; fb = residual(b, q);}
    double p = a;
    for(int i=0; i<100 && b - a > 1.0e-9*(p_atm + std::fabs(b)); ++i)
    {
        p = (i%3 == 2 || fa <= fb) ? 0.5*(a + b) : a + (b - a)*fa/(fa - fb);
        const double f = residual(p, q);
        if(f > 0.0) {a = p; fa = f;}
        else {b = p; fb = f;}
        if(f == 0.0) break;
    }
    residual(p, w);
    if(w.s < 0.0)
    {
        // drained: the bottom is open to the air
        w = water();
        w.m = full;
    }
    return w;
}

template<class Sink>
void lifted_object::forces(const model &m, double t, Sink sink, sums &r, water &w) const
{
    const rigid_body &b = m.body(b_);
    const int n = (int)col_.size();
    const double f = 1.0/n, H = c_.H;
    const Mat3 R = b.R;
    Vec3 dm = Vec3::Zero();             // mean acceleration of the water
    double hm = 0.0;
    for(int i=0; i<n; ++i)
    {
        const Vec3 pb = b.point(col_[i]), pc = b.point(col_[i] + Vec3(0.0, 0.0, 0.5*H));
        const double eta = waves_ ? waves_->elevation_at(this, i, pc, t) : 0.0, h = eta - pb(2);
        hm += f*h;
        Vec3 u = Vec3::Zero(), du = Vec3::Zero();
        double pr = 0.0;
        if(waves_)
            waves_->kinematics_at(this, i, pc, t, u, du, pr);
        dm += f*du;
        if(h <= 0.0)
            continue;
        const double l = std::min(h, H), wet = l/H;
        const Vec3 sc = col_[i] + Vec3(0.0, 0.0, 0.5*l), pw = b.point(sc);
        const Vec3 ur = R.transpose()*(u - b.point_velocity(sc)), ab = b.point_acceleration(sc);
        const Vec3 ar = R.transpose()*(du - ab);
        // vertical, along the axis of the part
        const double A = f*added_mass(h), wr = ur(2), a = f*Ap_*(1.0 - c_.perforation);
        const double buoy = f*rho_*V_*wet*g_;
        const double slam = wr > 0.0 ? f*added_mass_slope(h)*wr*wr : 0.0;
        double cd = c_.Cd_pierce;
        if(h > H) cd = c_.Cd_z + (c_.Cd_pierce - c_.Cd_z)*std::exp(-(h - H)/(0.35*std::sqrt(Ap_)));
        const double drag = 0.5*rho_*cd*a*std::fabs(wr)*wr;
        Vec3 F(0.0, 0.0, A*ar(2) + slam + drag);
        // horizontal
        const double uh = std::hypot(ur(0), ur(1));
        F(0) = f*added_mass_side(h, 0)*ar(0) + 0.5*rho_*c_.Cd_x*f*c_.Ly*l*(1.0 - c_.perforation)*uh*ur(0);
        F(1) = f*added_mass_side(h, 1)*ar(1) + 0.5*rho_*c_.Cd_y*f*c_.Lx*l*(1.0 - c_.perforation)*uh*ur(1);
        if(c_.chamber && w_.s > 0.0)
        {
            const double mi = f*rho_*Ac_*std::min(w_.s, H);     // the water inside goes along sideways
            F(0) += mi*ar(0);
            F(1) += mi*ar(1);
        }
        Vec3 G = R*F + f*rho_*V_*wet*du;
        G(2) += buoy;
        sink(pw, G);
        r.F += G;
        r.buoyancy += buoy;
        r.slam += slam;
        r.drag += drag;
    }
    r.h = hm;
    w = w_;
    if(c_.chamber)
    {
        const double az = static_ ? 0.0 : b.point_acceleration(bottom_)(2) - (hm > 0.0 ? dm(2) : 0.0), dt = t - t_;
        if(static_ || dt > 1.0e-12) w = solve_chamber(hm, az, dt);
        const double p2 = rho_*g_*std::max(hm - H, 0.0);
        const double dU = static_ || !(dt > 1.0e-12) ? 0.0 : (w.U - w_.U)/dt;
        const double in = w.p + rho_*std::max(w.s, 0.0)*(g_ + dU + az), out = rho_*g_*std::max(hm, 0.0);
        const double F = Ac_*(w.p - p2) + (Ac_ - c_.A_bottom)*(out - in);
        const Vec3 G = F*(R*Vec3::UnitZ());
        sink(b.point(bottom_ + Vec3(0.0, 0.0, H)), G);
        r.F += G;
        r.lid = F;
    }
}

void lifted_object::initialize(const model &m, double t0)
{
    t_ = t0;
    w_ = water();
    if(!c_.chamber)
        return;
    w_.m = rho_atm*Ac_*c_.H;
    // the water inside at rest at the level outside, or the air under a closed lid compressed
    static_ = true;
    sums r;
    water w;
    forces(m, t0, [](const Vec3&, const Vec3&) {}, r, w);
    static_ = false;
    w_ = w;
    w_.U = 0.0;
}

void lifted_object::eval(const model &m, double t, VecX &f) const
{
    sums r;
    water w;
    forces(m, t, [&](const Vec3 &p, const Vec3 &F) {m.add_force(f, b_, p, F);}, r, w);
}

void lifted_object::commit(const model &m, double t, double)
{
    if(c_.chamber)
    {
        sums r;
        water w;
        forces(m, t, [](const Vec3&, const Vec3&) {}, r, w);
        w_ = w;
    }
    t_ = t;
}

void lifted_object::static_mode(const model &m, double t, bool on)
{
    if(!on && static_ && c_.chamber)
    {
        sums r;
        water w;
        forces(m, t, [](const Vec3&, const Vec3&) {}, r, w);
        w_ = w;
        t_ = t;
    }
    static_ = on;
}

void lifted_object::kinematics_points(const model &m, const void *source, std::vector<Vec3> &pts) const
{
    if(waves_.get() != source)
        return;
    for(const Vec3 &s : col_)
        pts.push_back(m.body(b_).point(s + Vec3(0.0, 0.0, 0.5*c_.H)));
}

void lifted_object::channel_names(std::vector<std::string> &c) const
{
    for(const char *d : {"Fx", "Fy", "Fz", "h", "buoyancy", "slam", "drag"})
        c.push_back(name_ + "_" + d);
    if(c_.chamber)
        for(const char *d : {"lid", "level", "pressure"})
            c.push_back(name_ + "_" + d);
}

void lifted_object::channel_values(const model &m, double t, std::vector<double> &v) const
{
    sums r;
    water w;
    forces(m, t, [](const Vec3&, const Vec3&) {}, r, w);
    for(int d=0; d<3; ++d) v.push_back(r.F(d));
    for(double x : {r.h, r.buoyancy, r.slam, r.drag}) v.push_back(x);
    if(c_.chamber)
        for(double x : {r.lid, w.s, w.p}) v.push_back(x);
}

void lifted_object::save_state(std::vector<double> &v) const
{
    state_out o{v};
    for(double x : {w_.s, w_.U, w_.m, w_.p, t_}) o.d(x);
}

bool lifted_object::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.d(w_.s); in.d(w_.U); in.d(w_.m); in.d(w_.p); in.d(t_);
    k = in.k;
    return in.ok;
}

}
