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

#include"coral/io/coral_input_dp.h"
#include"coral/aero/coral_hull_wind.h"
#include"coral/control/coral_dp.h"
#include"coral/core/coral_model.h"
#include"coral/hydro/coral_hull_calm.h"
#include"coral/hydro/coral_hydro_load.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<fstream>
#include<map>
#include<sstream>

namespace coral
{

const std::set<std::string> &dp_keywords()
{
    static const std::set<std::string> k = {"dp", "thruster", "dp_capability"};
    return k;
}

dp_sea dp_sea_dnv()
{
    // DNV-ST-0111, the environment of the DP capability numbers 0 to 11
    dp_sea s;
    s.V  = {0.0, 1.5, 3.4, 5.4, 7.9, 10.7, 13.8, 17.1, 20.7, 24.4, 28.4, 32.6};
    s.Hs = {0.0, 0.1, 0.4, 0.8, 1.3, 2.1, 3.1, 4.2, 5.7, 7.4, 9.5, 12.1};
    s.Tp = {0.0, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.0, 10.0, 10.5, 11.5, 12.0};
    s.Uc = {0.0, 0.25, 0.5, 0.75, 0.75, 0.75, 0.75, 0.75, 0.75, 0.75, 0.75, 0.75};
    return s;
}

namespace
{
    const double deg = M_PI/180.0;

    template<class L>
    L *load_named(const model &m, const std::string &name)
    {
        for(const auto &l : m.load_list)
            if(L *q = dynamic_cast<L*>(l.get()))
                if(q->name()==name)
                    return q;
        return nullptr;
    }

    // the only load of a kind that acts on body b (nullptr: none, or several)
    template<class L>
    L *load_of(const model &m, int b)
    {
        L *f = nullptr;
        for(const auto &l : m.load_list)
            if(L *q = dynamic_cast<L*>(l.get()))
            {
                std::vector<int> c;
                q->coupled_bodies(c);
                if(std::find(c.begin(), c.end(), b) == c.end()) continue;
                if(f) return nullptr;
                f = q;
            }
        return f;
    }

    std::vector<std::vector<double>> rows(const input_item &it, const std::string &file, int n, const std::string &what)
    {
        std::ifstream in(file);
        if(!in) it.fail("cannot open '" + file + "'");
        std::vector<std::vector<double>> r;
        std::string line;
        while(std::getline(in, line))
        {
            line = line.substr(0, line.find('#'));
            if(line.find_first_not_of(" \t\r") == std::string::npos) continue;
            std::istringstream ls(line);
            std::vector<double> x(n);
            for(double &q : x) if(!(ls >> q) || !std::isfinite(q)) it.fail(what);
            if(!r.empty() && !(x[0] > r.back()[0])) it.fail("the first column of '" + file + "' must increase");
            r.push_back(x);
        }
        if(r.empty()) it.fail("'" + file + "' has no data");
        return r;
    }

    int body_named(const model &m, const input_item &it, const std::string &name)
    {
        const int b = m.find_body(name);
        if(b < 0) it.fail("unknown body '" + name + "'");
        return b;
    }

    void known(const input_item &it, int from, const std::set<std::string> &worded, const std::set<std::string> &keys)
    {
        for(int i=from; i<(int)it.t.size(); ++i)
        {
            const std::string &w = it.t[i];
            if(worded.count(w)) {++i; continue;}
            if(keys.count(w)) continue;
            bool number = true;
            try {size_t n; std::stod(w, &n); number = n==w.size();} catch(...) {number = false;}
            if(!number) it.fail("unknown word '" + w + "'");
        }
    }

    thruster read_thruster(const input_item &it)
    {
        thruster q;
        q.name = it.word(2);
        const std::string k = it.word(3);
        if(k=="tunnel") {q.kind = thruster::tunnel; q.axis = 90.0*deg;}
        else if(k=="azimuth") q.kind = thruster::azimuth;
        else if(k=="propeller") q.kind = thruster::propeller;
        else it.fail("thruster <dp> <name> <tunnel | azimuth | propeller>");
        known(it, 4, {}, {"at", "T_max", "T_min", "axis", "rudder", "forbidden", "P_max", "lag", "t_full", "turn", "loss", "D", "fail"});
        q.p = it.need_vec("at");
        q.Tmax = it.need("T_max");
        q.Tmin = it.get("T_min", -1.0);
        q.axis = it.get("axis", q.axis/deg)*deg;
        q.rudder = it.get("rudder", 0.0)*deg;
        for(int i=it.find("forbidden"); i>=0; i=it.find("forbidden", i+1))
            q.forbidden.push_back({it.num(i+1)*deg, it.num(i+2)*deg});
        q.Pmax = it.get("P_max", 0.0);
        q.lag = it.get("lag", q.lag);
        q.t_full = it.get("t_full", q.t_full);
        q.turn = it.get("turn", 12.0)*deg;
        q.loss = it.get("loss", 0.0);
        q.D = it.get("D", 0.0);
        q.fail = it.get("fail", q.fail);
        if(!(q.Tmax > 0.0) || (it.has("T_min") && q.Tmin < 0.0) || q.rudder < 0.0 || q.rudder > 0.5*M_PI || q.Pmax < 0.0 || q.lag < 0.0
           || q.t_full < 0.0 || !(q.turn > 0.0) || q.loss < 0.0 || q.D < 0.0)
            it.fail("T_max and turn > 0, T_min, P_max, lag, t_full, loss, D >= 0, rudder 0 to 90 deg");
        if(!q.forbidden.empty() && q.kind != thruster::azimuth) it.fail("forbidden: directions of an azimuth thruster");
        if(q.rudder > 0.0 && q.kind != thruster::propeller) it.fail("rudder: behind a propeller");
        return q;
    }

    void add_dp(model &m, const input_item &it, const std::vector<input_item> &items, std::shared_ptr<const wave_field> field,
                std::shared_ptr<const wave_kinematics> kin, const std::string &dir, std::ostream &msg)
    {
        known(it, 2, {"body", "hydro", "track", "follow", "wind"}, {"point", "mass", "damping", "setpoint", "heading", "periods", "zeta", "integral", "waves",
              "no_filter", "no_wind", "current", "reference", "speed", "control_period", "smooth", "start"});
        const int b = body_named(m, it, it.word("body"));
        const rigid_body &B = m.body(b);
        dp_settings s;
        s.point = it.vec("point", B.x);
        for(const input_item &q : items)
            if(q.t[0]=="thruster" && q.word(1)==it.word(1)) s.thr.push_back(read_thruster(q));
        if(s.thr.empty()) it.fail("no 'thruster " + it.word(1) + " <name> ...' line");
        hydro_load *h = it.has("hydro") ? load_named<hydro_load>(m, it.word("hydro")) : load_of<hydro_load>(m, b);
        if(it.has("hydro") && !h) it.fail("no hydro '" + it.word("hydro") + "' before this line");
        if(it.has("mass")) s.M = it.need_vec("mass");
        else
        {
            if(!h) it.fail("mass <m11> <m22> <m66> (with the added mass of slow motion), or a hydro line of the body before this one");
            std::vector<int> c;
            h->coupled_bodies(c);
            const int k = (int)(std::find(c.begin(), c.end(), b) - c.begin());
            const hydro_db &db = h->database();
            if(k >= db.nbody() || db.nfreq() < 1) it.fail("the hydro line does not know the body");
            // the added mass at the lowest frequency, in the axes of the ship and about the point
            const Mat3 Rz = Eigen::AngleAxisd(-std::atan2(B.R(1,0), B.R(0,0)), Vec3::UnitZ()).toRotationMatrix();
            Eigen::Matrix<double,6,6> A = db.A[0].block(6*k, 6*k, 6, 6), Tm = Eigen::Matrix<double,6,6>::Zero();
            Tm.block<3,3>(0,0) = Rz; Tm.block<3,3>(3,3) = Rz;
            A = Tm*A*Tm.transpose();
            const Vec3 a = Rz*(db.body[k].ref - s.point), g = Rz*(B.x - s.point);
            const Mat3 J = Rz*(B.R*B.inertia*B.R.transpose())*Rz.transpose();
            s.M = Vec3(B.mass + A(0,0), B.mass + A(1,1),
                       J(2,2) + B.mass*(g(0)*g(0) + g(1)*g(1)) + A(5,5) + 2.0*a(0)*A(1,5) - 2.0*a(1)*A(0,5) + a(0)*a(0)*A(1,1) + a(1)*a(1)*A(0,0));
        }
        if(!(s.M.minCoeff() > 0.0)) it.fail("the masses must be > 0");
        // a ship on dynamic positioning always yaws a little: the database has to turn with her
        if(const hydro_load *l = h ? h : load_of<hydro_load>(m, b))
            if(!l->settings().ship_axes && l->database().nbody()==1 && !l->database().has_speed())
                msg<<"CORAL: warning: dp "<<it.word(1)<<": hydro "<<l->name()<<" without ship_axes: the database keeps its first axes, and with the "
                     "heading a tenth of a degree off the pitch already leaks into the roll"<<std::endl;
        s.D = it.vec("damping", s.D);
        s.T = it.vec("periods", s.T);
        s.zeta = it.get("zeta", s.zeta);
        s.integral = it.get("integral", s.integral);
        s.period = it.get("control_period", s.period);
        s.T_ref = it.get("reference", s.T_ref);
        s.smooth = it.get("smooth", s.smooth);
        s.start = it.get("start", s.start);
        const int iv = it.find("speed");
        if(iv >= 0) {s.v_max = it.num(iv+1); s.r_max = it.num(iv+2)*deg;}
        if(s.D.minCoeff() < 0.0 || !(s.T.minCoeff() > 0.0) || !(s.zeta > 0.0) || s.integral < 0.0 || !(s.period > 0.0) || !(s.T_ref > 0.0)
           || s.smooth < 0.0 || !(s.v_max > 0.0) || !(s.r_max > 0.0))
            it.fail("damping, integral, smooth >= 0, periods, zeta, control_period, reference, speed > 0");
        // the set point
        const double psi0 = std::atan2(B.R(1,0), B.R(0,0));
        if((int)it.has("setpoint") + (int)it.has("track") + (int)it.has("follow") > 1) it.fail("one of setpoint, track, follow");
        if(it.has("setpoint"))
        {
            const Vec3 q = it.need_vec("setpoint");
            s.t = {0.0};
            s.sp = {Vec3(q(0), q(1), q(2)*deg)};
        }
        else if(it.has("track"))
        {
            for(const auto &r : rows(it, (it.word("track")[0]=='/' ? "" : dir + "/") + it.word("track"), 4, "track: rows t x y psi"))
            {
                s.t.push_back(r[0]);
                double p = r[3]*deg;
                if(!s.sp.empty())        // the shorter way round
                {
                    while(p - s.sp.back()(2) > M_PI) p -= 2.0*M_PI;
                    while(p - s.sp.back()(2) < -M_PI) p += 2.0*M_PI;
                }
                s.sp.push_back(Vec3(r[1], r[2], p));
            }
        }
        else if(it.has("follow"))
        {
            const int i = it.find("follow");
            s.follow = body_named(m, it, it.word(i+1));
            s.p_follow = it.vec(i+2);
            s.t = {0.0};
            s.sp = {Vec3(0.0, 0.0, it.get("heading", psi0/deg)*deg)};
        }
        // the wave filter at the peak of the waves
        double Tp = 0.0;
        if(it.has("waves")) Tp = it.need("waves");
        else if(!it.has("no_filter") && field && !field->components().empty())
        {
            // the energy in bands of a tenth of the frequency
            double best = -1.0;
            for(const wave_component &c : field->components())
            {
                double e = 0.0;
                for(const wave_component &q : field->components()) if(std::fabs(q.w - c.w) <= 0.05*c.w) e += q.a*q.a;
                if(e > best) {best = e; Tp = 2.0*M_PI/c.w;}
            }
        }
        if(Tp < 0.0) it.fail("waves <Tp>: > 0");
        s.w0 = Tp > 0.0 && !it.has("no_filter") ? 2.0*M_PI/Tp : 0.0;
        if(s.w0 > 0.0 && s.w0 < 3.0*2.0*M_PI/s.T.minCoeff())
            msg<<"CORAL: warning: dp "<<it.word(1)<<": the waves ("<<Tp<<" s) are close to the period of the controlled ship ("<<s.T.minCoeff()<<" s)"<<std::endl;
        // the wind, fed forward
        const hull_wind *w = nullptr;
        if(it.has("wind"))
        {
            w = load_named<hull_wind>(m, it.word("wind"));
            if(!w) it.fail("no hull_wind '" + it.word("wind") + "' before this line");
            const int i = it.find("wind") + 2;
            if(i < (int)it.t.size()) {try {size_t n; const double v = std::stod(it.t[i], &n); if(n==it.t[i].size()) s.wind = v;} catch(...) {}}
        }
        else if(!it.has("no_wind")) w = load_of<hull_wind>(m, b);
        if(w)
        {
            const Vec3 a = w->point() - B.to_body(s.point);
            s.wind_force = [w, a](const model &q, double t) -> Vec3
            {
                const hull_wind::result r = w->loads(q, t);
                return Vec3(r.X, r.Y, r.N + a(0)*r.Y - a(1)*r.X);
            };
        }
        const int iu = it.find("current");
        if(iu >= 0) s.current = Vec3(it.num(iu+1), it.num(iu+2), 0.0);
        const void *src = kin.get();
        auto own = std::make_shared<const void*>(nullptr);
        if(kin) s.elevation = [kin, own](int i, const Vec3 &p, double t) {return kin->elevation_at(*own, i, p, t);};
        try
        {
            auto l = std::make_unique<dynamic_positioning>(m, b, s, it.word(1));
            *own = l.get();
            l->set_source(src);
            m.add_load(std::move(l));
        }
        catch(const std::exception &e) {it.fail(e.what());}
        msg<<"CORAL: dp "<<it.word(1)<<": "<<s.thr.size()<<" thrusters, mass with added mass "<<s.M(0)<<" "<<s.M(1)<<" kg, "<<s.M(2)<<" kg m^2, "
           <<(s.w0 > 0.0 ? "wave filter at " + std::to_string(Tp) + " s" : std::string("no wave filter"))<<(w ? ", wind of " + w->name() + " fed forward" : "")<<std::endl;
    }

    void capability(const model &m, const input_item &it, const std::string &dir, bool check_only, std::ostream &msg)
    {
        known(it, 2, {"file", "sea"}, {"step", "factor", "V_max"});
        const dynamic_positioning *d = load_named<dynamic_positioning>(m, it.word(1));
        if(!d) it.fail("no dp '" + it.word(1) + "' before this line");
        std::vector<int> c;
        d->coupled_bodies(c);
        const int b = c.at(0);
        const rigid_body &B = m.body(b);
        const Vec3 ref = B.to_body(d->settings().point);
        const hull_wind *w = load_of<hull_wind>(m, b);
        if(!w) it.fail("the wind loads: one hull_wind line of the body before this one");
        const hull_calm *cu = load_of<hull_calm>(m, b);
        const hydro_load *h = load_of<hydro_load>(m, b);
        const std::string sw = it.has("sea") ? it.word("sea") : "dnv";
        dp_sea sea;
        if(sw=="dnv") sea = dp_sea_dnv();
        else if(sw!="none")
            for(const auto &r : rows(it, (sw[0]=='/' ? "" : dir + "/") + sw, 4, "sea: rows V Hs Tp Uc"))
            {
                sea.V.push_back(r[0]); sea.Hs.push_back(r[1]); sea.Tp.push_back(r[2]); sea.Uc.push_back(r[3]);
            }
        const double step = it.get("step", 10.0), fac = it.get("factor", 1.0), Vm = it.get("V_max", 60.0);
        if(!(step > 0.0) || !(fac > 0.0) || !(Vm > 0.0)) it.fail("step, factor and V_max > 0");
        const bool drift = h && h->database().has_drift && !sea.V.empty();
        msg<<"CORAL: dp_capability "<<it.word(1)<<": wind"<<(cu && !sea.V.empty() ? ", current" : "")<<(drift ? ", wave drift" : "")
           <<(drift || sea.V.empty() ? "" : "; no wave drift (a hydro line of the body with drift)")<<std::endl;
        if(check_only) return;
        const double psi0 = std::atan2(B.R(1,0), B.R(0,0));
        int kb = 0;
        if(h)
        {
            std::vector<int> hb;
            h->coupled_bodies(hb);
            kb = (int)(std::find(hb.begin(), hb.end(), b) - hb.begin());
        }
        auto at = [&](const std::vector<double> &y, double V)
        {
            if(sea.V.empty()) return 0.0;
            if(V <= sea.V.front()) return y.front();
            if(V >= sea.V.back()) return y.back();
            const size_t k = std::upper_bound(sea.V.begin(), sea.V.end(), V) - sea.V.begin();
            return y[k-1] + (V - sea.V[k-1])/(sea.V[k] - sea.V[k-1])*(y[k] - y[k-1]);
        };
        // the spectrum times dw over w/wp from 0.4 to 4, for Hs = 1
        constexpr int nw = 300;
        std::vector<double> S(nw);
        for(int i=0; i<nw; ++i) S[i] = wave_field::spectrum(wave_spectrum::jonswap, 0.4 + (i + 0.5)*3.6/nw, 1.0, 2.0*M_PI, 3.3)*3.6/nw;
        // X, Y, N about the reference point for the weather of the wind speed V from the angle a (from the bow, to port)
        auto loads = [&](double V, double a) -> Vec3
        {
            const hull_wind::result r = w->steady(V, a > M_PI ? a - 2.0*M_PI : a);
            const Vec3 p = w->point() - ref;
            Vec3 f(r.X, r.Y, r.N + p(0)*r.Y - p(1)*r.X);
            if(cu && !sea.V.empty())
            {
                // the ship runs against the water that comes from a
                const double U = at(sea.Uc, V);
                const Vec3 q = cu->steady(U*std::cos(a), U*std::sin(a)), e = cu->point() - ref;
                f += Vec3(q(0), q(1), q(2) + e(0)*q(1) - e(1)*q(0));
            }
            const double Hs = at(sea.Hs, V), Tp = at(sea.Tp, V);
            if(drift && Hs > 0.0 && Tp > 0.0)
            {
                const hydro_db &db = h->database();
                // the drift of the irregular waves, 2 int S D dw; above the frequencies of the database its last value
                VecX D = VecX::Zero(6*db.nbody() + db.nmode());
                for(int i=0; i<nw; ++i)
                    D += 2.0*Hs*Hs*S[i]*db.drift(std::clamp((0.4 + (i + 0.5)*3.6/nw)*2.0*M_PI/Tp, db.w.front(), db.w.back()),
                                                 std::remainder(psi0 + a + M_PI, 2.0*M_PI));
                const double cs = std::cos(psi0), sn = std::sin(psi0);
                const Vec3 g = D.segment<3>(6*kb), e = db.body[kb].ref - B.point(ref);
                const double N = D(6*kb+5) + e(0)*g(1) - e(1)*g(0);
                f += Vec3(cs*g(0) + sn*g(1), -sn*g(0) + cs*g(1), N);
            }
            return fac*f;
        };
        const thrust_allocation &al = d->allocation();
        std::map<double, Vec3> seen;                 // the loads from this direction
        auto limit = [&](double a, const std::vector<bool> &on)
        {
            auto held = [&](double V)
            {
                auto q = seen.find(V);
                if(q==seen.end()) q = seen.emplace(V, loads(V, a)).first;
                return al.reach(-q->second, on, 1.0) >= 1.0;
            };
            if(held(Vm)) return Vm;
            // the first wind speed that is not held
            double lo = 0.0, hi = 0.0;
            for(int k=1; k<=60; ++k)
            {
                hi = Vm*k/60.0;
                if(!held(hi)) break;
                lo = hi;
            }
            for(int k=0; k<20; ++k) (held(0.5*(lo + hi)) ? lo : hi) = 0.5*(lo + hi);
            return lo;
        };
        const std::string name = it.has("file") ? it.word("file") : it.word(1) + "_capability.dat";
        const std::string file = name[0]=='/' ? name : dir + "/" + name;
        std::ofstream out(file);
        if(!out) it.fail("cannot write '" + file + "'");
        const dp_sea num = dp_sea_dnv();
        auto number = [&](double V) {int k = 0; for(int i=0; i<(int)num.V.size(); ++i) if(V >= num.V[i] - 1.0e-6) k = i; return k;};
        out<<"# DP capability of "<<it.word(1)<<", mean loads times "<<fac<<", sea: "<<sw<<"\n# direction [deg] from the bow to port, wind speed [m/s] held, Hs [m] there, "
             "DP number, wind speed after the worst loss of one thruster, that thruster, DP number\n";
        const std::vector<thruster> &th = d->settings().thr;
        const int n = (int)std::lround(360.0/step);
        double least = Vm, least1 = Vm;
        for(int i=0; i<n; ++i)
        {
            const double a = 2.0*M_PI*i/n;
            seen.clear();
            std::vector<bool> on(th.size(), true);
            const double V = limit(a, on);
            double V1 = V;
            int q1 = -1;
            for(size_t q=0; q<th.size(); ++q)
            {
                on[q] = false;
                const double v = limit(a, on);
                on[q] = true;
                if(q1 < 0 || v < V1) {V1 = v; q1 = (int)q;}
            }
            char line[256];
            std::snprintf(line, sizeof(line), "%.6g %.4f %.3f %d %.4f %s %d\n", 360.0*i/n, V, at(sea.Hs, V), number(V), V1, th[q1].name.c_str(), number(V1));
            out<<line;
            least = std::min(least, V);
            least1 = std::min(least1, V1);
        }
        msg<<"CORAL: dp_capability "<<it.word(1)<<": wind held from every direction "<<least<<" m/s, after the loss of one thruster "<<least1<<" m/s ("<<name<<")"<<std::endl;
    }
}

void build_dp(model &m, const input_item &it, const std::vector<input_item> &items, std::shared_ptr<const wave_field> field,
              std::shared_ptr<const wave_kinematics> kin, const std::string &dir, bool check_only, std::ostream &msg)
{
    if(it.t[0]=="dp") add_dp(m, it, items, field, kin, dir, msg);
    else if(it.t[0]=="dp_capability") capability(m, it, dir, check_only, msg);
    else
    {
        // read with its dp
        bool found = false;
        for(const input_item &q : items) found = found || (q.t[0]=="dp" && q.t.size() > 1 && q.t[1]==it.word(1));
        if(!found) it.fail("no dp '" + it.word(1) + "'");
        read_thruster(it);
    }
}

}
