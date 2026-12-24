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

#include"coral/panel/coral_panel_solver.h"
#include"coral/panel/coral_panel_resistance.h"
#include"coral/hydro/coral_waves.h"
#include<algorithm>
#include<cmath>
#include<complex>
#include<functional>
#include<iostream>
#include<stdexcept>

namespace coral
{
namespace
{
    using cplx = std::complex<double>;

    // Gauss-Legendre nodes and weights on [-1, 1]
    void gauss_legendre(int n, std::vector<double> &x, std::vector<double> &w)
    {
        x.assign(n, 0.0); w.assign(n, 0.0);
        for(int i = 0; i < n; ++i)
        {
            double z = std::cos(M_PI*(i + 0.75)/(n + 0.5)), dp = 1.0;
            for(int it = 0; it < 100; ++it)
            {
                double p0 = 1.0, p1 = z;
                for(int k = 2; k <= n; ++k) {const double p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k; p0 = p1; p1 = p2;}
                dp = n*(z*p1 - p0)/(z*z - 1.0);
                const double dz = p1/dp;
                z -= dz;
                if(std::fabs(dz) < 1e-15) break;
            }
            x[i] = z; w[i] = 2.0/((1.0 - z*z)*dp*dp);
        }
    }
}

encounter_waves::encounter_waves(double U, double we, double g, double h)
{
    const double K0 = g/(U*U), tau = U*we/g, s1 = std::sqrt(1.0 + 4.0*tau);
    k1 = -0.5*K0*(1.0 + 2.0*tau + s1); k2 = -0.5*K0*(1.0 + 2.0*tau - s1);
    low = tau < 0.25;
    we_c = 0.25*g/U;
    if(low)
    {
        const double s3 = std::sqrt(1.0 - 4.0*tau);
        k3 = 0.5*K0*(1.0 - 2.0*tau - s3); k4 = 0.5*K0*(1.0 - 2.0*tau + s3);
    }
    if(!(h > 0.0)) return;
    // finite depth: w(k) = (g k tanh kh)^(1/2) is nowhere above the deep water's, so the deep roots bound these
    auto w = [&](double k) {return std::sqrt(g*k*std::tanh(k*h));};
    auto root = [](double lo, double hi, const std::function<double(double)> &f)      // f rises through zero in [lo, hi]
    {
        for(int i = 0; i < 200; ++i)
        {
            const double m = 0.5*(lo + hi);
            if(m <= lo || m >= hi) break;
            (f(m) < 0.0 ? lo : hi) = m;
        }
        return 0.5*(lo + hi);
    };
    const double d4 = k4;
    k1 = -root(we/U, -k1*(1.0 + 1e-12), [&](double k) {return U*k - we - w(k);});
    k2 = -root(-k2*(1.0 - 1e-12), we/U, [&](double k) {return U*k - we + w(k);});
    k3 = k4 = 0.0;
    low = false;
    we_c = 0.0;
    if(U*U >= g*h) return;
    // the wave of the group velocity U (deep: g/(4 U^2); in finite depth at most 1.21 times the deep group velocity at k)
    const double kc = root(0.0, K0, [&](double k) {return k > 0.0 ? U - wave_field::group_velocity(k, h, g) : -1.0;});
    we_c = w(kc) - U*kc;
    low = we < we_c;
    if(!low) return;
    k3 = root(0.0, kc, [&](double k) {return w(k) - U*k - we;});
    k4 = root(kc, d4*(1.0 + 1e-12), [&](double k) {return we - w(k) + U*k;});
}

std::vector<double> maruo_integral(double U, double we, double k0, double cb, double g, double rho, double Lx, double m_range,
                                   int order, int nout, const std::function<void(double, double, double, double *)> &h2v, double kap_max, double h)
{
    // the integrands of all nout integrals at one m at once, added with the weight w times the common factor
    std::vector<double> R(nout, 0.0), hv(nout);
    auto add = [&](std::vector<double> &acc, double w, double mm, double kap, double nn)
    {
        h2v(mm, kap, nn, hv.data());
        for(int k = 0; k < nout; ++k) acc[k] += w*hv[k];
    };
    auto scaled = [&](std::vector<double> v) {for(double &x : v) x *= rho/(8.0*M_PI); return v;};
    std::vector<double> gx, gw;
    gauss_legendre(order, gx, gw);
    auto kappa = [&](double mm) {const double v = we + mm*U; return v*v/g;};
    auto nof = [](double mm, double kap) {return std::sqrt(std::max(0.0, kap*kap - mm*mm));};
    if(h > 0.0)
    {
        // finite depth: the same ranges between the roots of this depth, n = (kappa^2 - m^2)^(1/2) itself in place of its factors
        auto wave_number = [&](double mm) {return wave_field::wavenumber(std::fabs(we + mm*U), h, g);};
        auto weight = [&](double mm, double k)            // kappa (m - k0 cos beta)/T'
        {
            const double t = std::tanh(k*h);
            return k*(mm - k0*cb)/(t + k*h*(1.0 - t*t));
        };
        // [a, b], both ends zeros of n: m = c - d cos psi, dm = d sin psi dpsi
        auto closed = [&](double a, double b)
        {
            const double c = 0.5*(a + b), d = 0.5*(b - a);
            const int ns = std::max(4, (int)std::ceil(2.0*d*Lx/M_PI) + 4);
            for(int s = 0; s < ns; ++s)
                for(int q = 0; q < order; ++q)
                {
                    const double psi = M_PI*(s + 0.5*(gx[q] + 1.0))/ns, wq = 0.5*gw[q]*M_PI/ns;
                    const double mm = c - d*std::cos(psi), kap = wave_number(mm), nn = nof(mm, kap);
                    if(nn > 0.0) add(R, wq*d*std::sin(psi)/nn*weight(mm, kap), mm, kap, nn);
                }
        };
        // from the zero e of n in the direction dir: m = e + dir t^2, dm = 2 t dt
        auto open = [&](double e, int dir, double f)
        {
            double sp = m_range*std::max(g/(U*U), k0);
            if(kap_max > 0.0)
            {
                const double wm = std::sqrt(g*kap_max*std::tanh(kap_max*h));
                sp = std::min(sp, std::max(0.0, dir > 0 ? (wm - we)/U - e : e + (wm + we)/U));
            }
            if(!(sp > 0.0)) return;
            const double tmax = std::sqrt(sp);
            const int ns = (int)std::ceil(2.0*sp*Lx/M_PI) + 8;
            for(int s = 0; s < ns; ++s)
                for(int q = 0; q < order; ++q)
                {
                    const double t = tmax*(s + 0.5*(gx[q] + 1.0))/ns, wq = 0.5*gw[q]*tmax/ns;
                    const double mm = e + dir*t*t, kap = wave_number(mm), nn = nof(mm, kap);
                    if(nn > 0.0) add(R, f*wq*2.0*t/nn*weight(mm, kap), mm, kap, nn);
                }
        };
        if(U <= 0.0)
        {
            const double K = wave_number(0.0);
            closed(-K, K);
            return scaled(R);
        }
        const encounter_waves ew(U, we, g, h);
        open(ew.k1, -1, -1.0);
        if(ew.low) {closed(ew.k2, ew.k3); open(ew.k4, 1, 1.0);}
        else open(ew.k2, 1, 1.0);
        return scaled(R);
    }
    if(U <= 0.0)
    {
        // [-K, K], m = -K cos psi: dm/n = d psi
        const double K = we*we/g;
        const int ns = std::max(4, (int)std::ceil(2.0*K*Lx/M_PI) + 4);
        for(int s = 0; s < ns; ++s)
            for(int q = 0; q < order; ++q)
            {
                const double psi = M_PI*(s + 0.5*(gx[q] + 1.0))/ns, wq = 0.5*gw[q]*M_PI/ns;
                const double mm = -K*std::cos(psi);
                add(R, wq*K*(mm - k0*cb), mm, K, nof(mm, K));
            }
        return scaled(R);
    }
    const double K0 = g/(U*U), tau = U*we/g, c2 = U*U/g;
    const double s1 = std::sqrt(1.0 + 4.0*tau);
    const double k1 = -0.5*K0*(1.0 + 2.0*tau + s1), k2 = -0.5*K0*(1.0 + 2.0*tau - s1);
    const bool low = tau < 0.25;
    const double s3 = low ? std::sqrt(1.0 - 4.0*tau) : 0.0;
    const double k3 = 0.5*K0*(1.0 - 2.0*tau - s3), k4 = 0.5*K0*(1.0 - 2.0*tau + s3);
    const double span = m_range*std::max(K0, k0);
    // an open range from e in the direction dir (m = e + dir t^2); n = t sqrt(c2 |m - other| (kappa -+ m)), the factor of
    // the zero at e taken out: dm/n = 2 dt/sqrt(...)
    auto open = [&](double e, int dir, double other, bool plus)
    {
        // kap_max: m no further than where kappa = (we + m U)^2/g reaches it
        double sp = span;
        if(kap_max > 0.0) sp = std::min(sp, std::max(0.0, dir > 0 ? (std::sqrt(kap_max*g) - we)/U - e : e - (-std::sqrt(kap_max*g) - we)/U));
        if(!(sp > 0.0)) return std::vector<double>(nout, 0.0);
        const double tmax = std::sqrt(sp);
        const int ns = (int)std::ceil(2.0*sp*Lx/M_PI) + 8;
        std::vector<double> acc(nout, 0.0);
        for(int s = 0; s < ns; ++s)
            for(int q = 0; q < order; ++q)
            {
                const double t = tmax*(s + 0.5*(gx[q] + 1.0))/ns, wq = 0.5*gw[q]*tmax/ns;
                const double mm = e + dir*t*t, kap = kappa(mm);
                const double rest = c2*std::fabs(mm - other)*(plus ? kap + mm : kap - mm);
                if(rest <= 0.0) continue;
                add(acc, wq*2.0/std::sqrt(rest)*kap*(mm - k0*cb), mm, kap, nof(mm, kap));
            }
        return acc;
    };
    // (-inf, k1]: kappa + m = c2 (m - k1)(m - k2)
    auto plus = [&](const std::vector<double> &v, double f) {for(int k = 0; k < nout; ++k) R[k] += f*v[k];};
    plus(open(k1, -1, k2, false), -1.0);
    if(low)
    {
        // [k2, k3], m = c - h cos psi: dm/n = d psi/(c2 sqrt((m - k1)(k4 - m)))
        const double c = 0.5*(k2 + k3), h = 0.5*(k3 - k2);
        const int ns = std::max(4, (int)std::ceil(2.0*h*Lx/M_PI) + 4);
        for(int s = 0; s < ns; ++s)
            for(int q = 0; q < order; ++q)
            {
                const double psi = M_PI*(s + 0.5*(gx[q] + 1.0))/ns, wq = 0.5*gw[q]*M_PI/ns;
                const double mm = c - h*std::cos(psi), kap = kappa(mm);
                add(R, wq/(c2*std::sqrt((mm - k1)*(k4 - mm)))*kap*(mm - k0*cb), mm, kap, nof(mm, kap));
            }
        // [k4, inf): kappa - m = c2 (m - k3)(m - k4)
        plus(open(k4, 1, k3, true), 1.0);
    }
    else
        plus(open(k2, 1, k1, false), 1.0);   // [k2, inf): kappa + m = c2 (m - k1)(m - k2)
    return scaled(R);
}

double maruo_integral(double U, double we, double k0, double cb, double g, double rho, double Lx, double m_range, int order,
                      const std::function<double(double, double, double)> &h2)
{
    return maruo_integral(U, we, k0, cb, g, rho, Lx, m_range, order, 1,
                          [&h2](double mm, double kap, double nn, double *v) {v[0] = h2(mm, kap, nn);})[0];
}

double solve_motions(const seakeeping_options &so, const std::vector<int> &fr, const Eigen::MatrixXcd &Z,
                     const Eigen::VectorXcd &b, double we, Eigen::VectorXcd &s, double *b44_b)
{
    struct roll {int row; const std::function<double(double, double, double)> *f; double B;};
    std::vector<roll> rl;
    for(size_t a = 0; a < fr.size(); ++a)
    {
        if(fr[a] == 3 && so.roll_b44) rl.push_back({(int)a, &so.roll_b44, 0.0});
        if(fr[a] == 9 && so.roll_b44_b) rl.push_back({(int)a, &so.roll_b44_b, 0.0});
    }
    if(b44_b) *b44_b = 0.0;
    if(rl.empty()) {s = Eigen::PartialPivLU<Eigen::MatrixXcd>(Z).solve(b); return 0.0;}
    const std::complex<double> I(0.0, 1.0);
    auto solve_b = [&]()
    {
        Eigen::MatrixXcd Zb = Z;
        for(const roll &r : rl) Zb(r.row, r.row) -= I*we*r.B;
        return Eigen::VectorXcd(Eigen::PartialPivLU<Eigen::MatrixXcd>(Zb).solve(b));
    };
    if(!(so.roll_wave_amp > 0.0))
    {
        if(!(so.roll_amp > 0.0)) throw std::runtime_error("seakeeping: the viscous roll damping needs a roll amplitude or a wave amplitude");
        for(roll &r : rl) r.B = (*r.f)(so.roll_amp, we, so.U);
    }
    else
    {
        // phi = |xi4(B44(phi))| a: B44 does not fall with phi (Ikeda), |xi4| does not grow with B44, so the root lies in
        // [phi_min, |xi4(B44(phi_min))| a]
        const double a = so.roll_wave_amp, pmin = 1.0e-6;
        auto damping = [&](roll &r)
        {
            auto amp = [&](double phi) {r.B = (*r.f)(phi, we, so.U); return std::abs(solve_b()(r.row))*a;};
            double lo = pmin, hi = std::max(pmin, amp(pmin));
            for(int k = 0; k < 100 && hi - lo > 1.0e-12*hi; ++k)
            {
                const double p = 0.5*(lo + hi);
                (amp(p) > p ? lo : hi) = p;
            }
            r.B = (*r.f)(0.5*(lo + hi), we, so.U);
        };
        // two ships: one after the other with the other's damping held, until neither changes
        for(roll &r : rl) damping(r);
        for(int it = 0; rl.size() > 1; ++it)
        {
            double d = 0.0;
            for(roll &r : rl)
            {
                const double B0 = r.B;
                damping(r);
                d = std::max(d, std::fabs(r.B - B0)/std::max(std::fabs(r.B), 1.0e-300));
            }
            if(d < 1.0e-9) break;
            if(it == 200) throw std::runtime_error("seakeeping: the viscous roll damping of the two ships does not settle");
        }
    }
    s = solve_b();
    double B44 = 0.0;
    for(const roll &r : rl)
    {
        if(fr[r.row] == 3) B44 = r.B;
        else if(b44_b) *b44_b = r.B;
    }
    return B44;
}

std::vector<seakeeping_result> panel_solver::seakeeping(const seakeeping_options &so)
{
    if(ndamp > 0)
        throw std::runtime_error("coral::panel_solver: seakeeping() not with a damping patch of the free surface");
    if(nb != 1) throw std::runtime_error("coral::panel_solver::seakeeping: one body only");
    if(!o.modes.empty()) throw std::runtime_error("coral::panel_solver::seakeeping: generalized modes are of solve() only");
    if(fd) throw std::runtime_error("coral::panel_solver::seakeeping: deep water only");
    if(o.solver == 1) throw std::runtime_error("coral::panel_solver::seakeeping: solver iterative is of solve() only (dense here)");
    const double g = o.g, rho = o.rho, U = so.U;
    const double cb = std::cos(so.beta), sb = std::sin(so.beta);
    const cplx I(0.0, 1.0);
    if(Sr.size() == 0) rankine();

    // restoring with the weight about the reference point, the mass matrix
    hydro_db db;
    db.resize(1, 1, 1);
    db.rho = rho; db.g = g;
    hydrostatics(db);
    const double mass = so.mass > 0.0 ? so.mass : rho*db.body[0].volume;
    const Vec3 r = so.cog - o.ref[0];
    Mat3 rx; rx << 0, -r(2), r(1), r(2), 0, -r(0), -r(1), r(0), 0;
    MatX Mm = MatX::Zero(6, 6), C = db.C;
    Mm.block<3,3>(0, 0) = mass*Mat3::Identity();
    Mm.block<3,3>(0, 3) = -mass*rx;
    Mm.block<3,3>(3, 0) = mass*rx;
    Mm.block<3,3>(3, 3) = so.inertia - mass*rx*rx;
    C(3, 3) += -mass*g*r(2); C(4, 4) += -mass*g*r(2);
    C(3, 5) += mass*g*r(0); C(4, 5) += mass*g*r(1);
    std::vector<int> fr = so.free;
    if(fr.empty()) fr = {0, 1, 2, 3, 4, 5};

    // the hull panels (no lid), the generalised normals, the length of the hull along x (phase of the Kochin function)
    std::vector<int> hp;
    double x0 = 1e300, x1 = -1e300;
    for(int i = 0; i < N; ++i)
        if(!m.p[i].lid)
        {
            hp.push_back(i);
            for(int k = 0; k < m.p[i].nv; ++k) {x0 = std::min(x0, m.p[i].v[k](0)); x1 = std::max(x1, m.p[i].v[k](0));}
        }
    const double Lx = x1 - x0;
    std::vector<seakeeping_result> out;
    for(double w0 : so.w0)
    {
        seakeeping_result res;
        const double k0 = w0*w0/g, we = w0 - k0*U*cb;
        if(!(we > 0.0)) throw std::runtime_error("coral::panel_solver::seakeeping: the encounter frequency is not positive (following waves)");
        res.w0 = w0; res.we = we; res.k0 = k0;

        Eigen::MatrixXcd S, D;
        influence(we, nullptr, S, D);
        // columns: 0..5 radiation per unit velocity (n_j), 6 diffraction (-dphi_I/dn)
        Eigen::MatrixXcd rhs = Eigen::MatrixXcd::Zero(N, 7);
        Eigen::VectorXcd phiI = Eigen::VectorXcd::Zero(N);
        rhs.leftCols(6) = nj.cast<cplx>();
        for(int i = 0; i < N; ++i)
        {
            if(m.p[i].lid) continue;
            const Vec3 &c = m.p[i].c, &n = m.p[i].n;
            // phi_I = -i g/w0 exp(k0 z) exp(i k0 (x cos beta + y sin beta)) exp(-i we t) in the ship's frame: unit amplitude
            const cplx p = -I*g/w0*std::exp(k0*c(2))*std::exp(I*k0*(c(0)*cb + c(1)*sb));
            phiI(i) = p;
            rhs(i, 6) = -p*(I*k0*cb*n(0) + I*k0*sb*n(1) + k0*n(2));
        }
        Eigen::MatrixXcd sigma, phi;
        solve_system(S, D, rhs, sigma, phi);

        // potentials per unit displacement: Phi_j = -i we phi_j + phi_mj, with phi_m5 = U phi_3 and phi_m6 = -U phi_2 (the
        // m-terms are U times the heave and minus U times the sway normal); their source strengths likewise
        Eigen::MatrixXcd Phi(N, 6), sPhi(N, 6);
        for(int j = 0; j < 6; ++j)
        {
            Phi.col(j) = -I*we*phi.col(j);
            sPhi.col(j) = -I*we*sigma.col(j);
        }
        Phi.col(4) += U*phi.col(2); sPhi.col(4) += U*sigma.col(2);
        Phi.col(5) -= U*phi.col(1); sPhi.col(5) -= U*sigma.col(1);

        // force of a potential: F_i = rho [-i we int phi n_i dS - int m_i phi dS] (p = -rho (d/dt - U d/dx) phi, Tuck's theorem)
        auto force = [&](const Eigen::VectorXcd &f)
        {
            Eigen::VectorXcd F = Eigen::VectorXcd::Zero(6);
            cplx mz = 0.0, my = 0.0;
            for(int i : hp)
            {
                const double a = m.p[i].area;
                for(int k = 0; k < 6; ++k) F(k) += nj(i, k)*a*f(i);
                mz += m.p[i].n(2)*a*f(i);
                my += m.p[i].n(1)*a*f(i);
            }
            F *= -I*we*rho;
            F(4) -= rho*U*mz;
            F(5) += rho*U*my;
            return F;
        };
        Eigen::MatrixXcd T(6, 6);
        for(int j = 0; j < 6; ++j) T.col(j) = force(Phi.col(j));
        res.A = T.real()/(we*we);
        res.B = T.imag()/we;
        // excitation: Froude-Krylov (p_I = i rho w0 phi_I) and diffraction
        Eigen::VectorXcd fk = Eigen::VectorXcd::Zero(6);
        for(int i : hp)
            for(int k = 0; k < 6; ++k) fk(k) += nj(i, k)*m.p[i].area*phiI(i);
        res.X = -I*rho*w0*fk + force(phi.col(6));

        // motions: (C - we^2 M - T) xi = X over the free modes
        res.xi = Eigen::VectorXcd::Zero(6);
        {
            const int nf = (int)fr.size();
            Eigen::MatrixXcd Z(nf, nf);
            Eigen::VectorXcd b(nf);
            for(int a = 0; a < nf; ++a)
            {
                for(int c = 0; c < nf; ++c)
                    Z(a, c) = C(fr[a], fr[c]) - we*we*Mm(fr[a], fr[c]) - T(fr[a], fr[c]);
                b(a) = res.X(fr[a]);
            }
            Eigen::VectorXcd s;
            res.b44_visc = solve_motions(so, fr, Z, b, we, s);
            for(int a = 0; a < nf; ++a) res.xi(fr[a]) = s(a);
        }

        // Maruo: R = rho/(8 pi) [-int_-inf^k1 + int_k2^k3 + int_k4^inf] sum_(+-) |H(m, +-n)|^2 kappa (m - k0 cos beta)/n dm,
        // n = sqrt(kappa^2 - m^2), kappa = (we + m U)^2/g, H = int_S sigma exp(kappa z - i m x - i n y) dS of the sources
        // (the form of Green's identity, int (dphi/dn - phi d/dn) exp, needs the waterline integral of the forward speed to
        // converge at large m; the sources' does not). The constant: the zero-speed far-field drift with CORAL's sigma
        auto maruo = [&](const Eigen::VectorXcd &sg_)
        {
            auto kochin2 = [&](double mm, double kap, double nn)
            {
                double s = 0.0;
                for(int sg = -1; sg <= 1; sg += 2)
                {
                    const Eigen::Vector3cd a(-I*mm, -I*(sg*nn), cplx(kap));
                    cplx H = 0.0;
                    for(int i = 0; i < N; ++i)
                        if(sg_(i) != 0.0) H += sg_(i)*panel_exp_integral(m.p[i], a);
                    s += std::norm(H);
                }
                return s;
            };
            return maruo_integral(U, we, k0, cb, g, rho, Lx, so.m_range, so.m_order, kochin2);
        };
        res.raw_fixed = maruo(sigma.col(6));
        res.raw = maruo(sigma.col(6) + sPhi*res.xi);
        out.push_back(res);
        if(o.verbose)
            std::cout << "CORAL seakeeping: w0 " << w0 << " we " << we << " heave " << std::abs(res.xi(2)) << " pitch "
                      << std::abs(res.xi(4)) << " Raw " << res.raw << " (fixed " << res.raw_fixed << ")" << std::endl;
    }
    return out;
}
}
