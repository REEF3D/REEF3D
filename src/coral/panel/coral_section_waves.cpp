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
#include"coral/panel/coral_section_waves.h"
#include"coral/hydro/coral_waves.h"
#include<Eigen/Dense>
#include<Eigen/Sparse>
#include<algorithm>
#include<cmath>
#include<fstream>
#include<stdexcept>

namespace coral
{
namespace
{
    using cplx = std::complex<double>;

    // grid lines through all marks (sorted), about 'fine' apart between them; outside of the marks the spacing grows by the
    // factor q to at most 'coarse', out to 'lo' and 'hi'
    std::vector<double> grid_lines(const std::vector<double> &marks, double fine, double lo, double hi, double coarse, double q)
    {
        std::vector<double> x{marks.front()};
        for(size_t i=1; i<marks.size(); ++i)
        {
            const double a = marks[i-1], b = marks[i];
            const int n = std::max(1, (int)std::ceil((b - a)/fine - 1.0e-9));
            for(int j=1; j<=n; ++j) x.push_back(j==n ? b : a + (b - a)*j/n);
        }
        auto outward = [&](double L)
        {
            std::vector<double> s;
            double d = fine, sum = 0.0;
            while(sum < L)
            {
                s.push_back(d);
                sum += d;
                d = std::min(d*q, std::max(coarse, fine));
            }
            for(double &v : s) v *= L/sum;
            return s;
        };
        if(hi > x.back() + 1.0e-9)
            for(double d : outward(hi - x.back())) x.push_back(x.back() + d);
        if(lo < x.front() - 1.0e-9)
        {
            std::vector<double> y{x.front()};
            for(double d : outward(x.front() - lo)) y.push_back(y.back() - d);
            std::reverse(y.begin(), y.end());
            y.pop_back();
            y.insert(y.end(), x.begin(), x.end());
            x = y;
        }
        return x;
    }
}

section_waves::section_waves(const section_waves_options &o) : o_(o)
{
    if(o_.box.empty()) throw std::runtime_error("section_waves: no box");
    x0_ = 1.0e300;
    x1_ = -1.0e300;
    zb_ = 0.0;
    for(const auto &b : o_.box)
    {
        if(!(b.x1 > b.x0) || !(b.z0 < 0.0)) throw std::runtime_error("section_waves: a box needs x0 < x1 and its bottom below z = 0");
        if(o_.depth > 0.0 && b.z0 <= -o_.depth) throw std::runtime_error("section_waves: a box reaches the bed");
        x0_ = std::min(x0_, b.x0);
        x1_ = std::max(x1_, b.x1);
        zb_ = std::min(zb_, b.z0);
    }
    // area, centre of buoyancy and water plane from the strips between the edges
    std::vector<double> e;
    for(const auto &b : o_.box) {e.push_back(b.x0); e.push_back(b.x1);}
    std::sort(e.begin(), e.end());
    double mz = 0.0, w0 = 0.0, w1 = 0.0, w2 = 0.0;
    area_ = 0.0;
    for(size_t i=1; i<e.size(); ++i)
    {
        const double a = e[i-1], c = e[i], x = 0.5*(a + c);
        double z = 0.0;
        for(const auto &b : o_.box) if(x > b.x0 && x < b.x1) z = std::min(z, b.z0);
        if(z == 0.0 || c - a < 1.0e-12) continue;
        area_ -= (c - a)*z;
        mz -= 0.5*(c - a)*z*z;
        w0 += c - a;
        w1 += 0.5*(std::pow(c - o_.cog_x, 2) - std::pow(a - o_.cog_x, 2));
        w2 += (std::pow(c - o_.cog_x, 3) - std::pow(a - o_.cog_x, 3))/3.0;
    }
    rho_area_ = o_.rho*area_;
    mass_ = o_.mass > 0.0 ? o_.mass : rho_area_;
    const double r = o_.gyration > 0.0 ? o_.gyration : (x1_ - x0_)/3.0;
    I_ = mass_*r*r;
    for(auto &c : C_) for(double &v : c) v = 0.0;
    C_[0][0] = o_.spring_x;
    C_[1][1] = o_.rho*o_.g*w0 + o_.spring_z;
    C_[1][2] = C_[2][1] = -o_.rho*o_.g*w1;
    C_[2][2] = o_.rho*o_.g*(w2 + mz - area_*o_.cog_z);
    if(!(C_[2][2] > 0.0)) throw std::runtime_error("section_waves: the section capsizes (centre of gravity too high)");
}

bool section_waves::solid(double x, double z) const
{
    for(const auto &b : o_.box)
        if(x > b.x0 && x < b.x1 && z > b.z0) return true;
    return false;
}

section_waves_result section_waves::solve(double T, double beta) const
{
    if(!(T > 0.0) || !(std::fabs(std::cos(beta)) > 0.05) || std::cos(beta) < 0.0)
        throw std::runtime_error("section_waves: a period > 0 and a heading within 87 deg of the normal are needed");
    const double w = 2.0*M_PI/T, g = o_.g, rho = o_.rho, K = w*w/g;
    double k = wave_field::wavenumber(w, o_.depth, g);
    const double lambda = 2.0*M_PI/k;
    // deep water ends 1.25 wavelengths, and five draughts, below the surface
    double h = std::max(1.25*lambda, -5.0*zb_);
    if(o_.depth > 0.0) h = std::min(h, o_.depth);
    k = wave_field::wavenumber(w, h, g);
    const double kx = k*std::cos(beta), ky = k*std::sin(beta);

    // grid: at least 12 cells over the draught, 24 over the breadth, 40 per wavelength where it is coarse
    const double fine = o_.cell > 0.0 ? o_.cell : std::min({-zb_/12.0, breadth()/24.0, lambda/60.0});
    const double coarse = lambda/40.0, Lx = 1.5*h + 0.5*lambda;
    std::vector<double> mx, mz{zb_, 0.0};
    for(const auto &b : o_.box) {mx.push_back(b.x0); mx.push_back(b.x1); mz.push_back(b.z0);}
    auto uniq = [](std::vector<double> &v)
    {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end(), [](double a, double b){return std::fabs(a - b) < 1.0e-9;}), v.end());
    };
    uniq(mx);
    uniq(mz);
    const std::vector<double> X = grid_lines(mx, fine, x0_ - Lx, x1_ + Lx, coarse, 1.12);
    const std::vector<double> Z = grid_lines(mz, fine, -h, 0.0, coarse, 1.12);
    const int nx = (int)X.size() - 1, nz = (int)Z.size() - 1;
    std::vector<int> id(nx*nz, -1);
    std::vector<double> xc(nx), zc(nz), dx(nx), dz(nz);
    for(int i=0; i<nx; ++i) {xc[i] = 0.5*(X[i] + X[i+1]); dx[i] = X[i+1] - X[i];}
    for(int j=0; j<nz; ++j) {zc[j] = 0.5*(Z[j] + Z[j+1]); dz[j] = Z[j+1] - Z[j];}
    int N = 0;
    for(int i=0; i<nx; ++i)
        for(int j=0; j<nz; ++j)
            if(!solid(xc[i], zc[j])) id[i*nz + j] = N++;

    std::vector<Eigen::Triplet<cplx>> t;
    t.reserve(5*N);
    Eigen::VectorXcd D = Eigen::VectorXcd::Zero(N);
    struct face {int c; double n[3], len, half;};       // on the body: the cell, the normal into the water, half the cell
    std::vector<face> fb;
    auto link = [&](int a, int b, double c)
    {
        t.emplace_back(a, b, c);
        t.emplace_back(b, a, c);
        D(a) -= c;
        D(b) -= c;
    };
    auto body = [&](int c, double nxx, double nzz, double x, double z, double len, double half)
    {
        fb.push_back({c, {nxx, nzz, (z - o_.cog_z)*nxx - (x - o_.cog_x)*nzz}, len, half});
    };
    for(int i=0; i<nx; ++i)
        for(int j=0; j<nz; ++j)
        {
            const int c = id[i*nz + j];
            if(i+1 < nx)
            {
                const int e = id[(i+1)*nz + j];
                if(c >= 0 && e >= 0) link(c, e, 2.0*dz[j]/(dx[i] + dx[i+1]));
                else if(c < 0 && e >= 0) body(e, 1.0, 0.0, X[i+1], zc[j], dz[j], 0.5*dx[i+1]);
                else if(c >= 0 && e < 0) body(c, -1.0, 0.0, X[i+1], zc[j], dz[j], 0.5*dx[i]);
            }
            if(j+1 < nz)
            {
                const int u = id[i*nz + j+1];
                if(c >= 0 && u >= 0) link(c, u, 2.0*dx[i]/(dz[j] + dz[j+1]));
                else if(c < 0 && u >= 0) body(u, 0.0, 1.0, xc[i], Z[j+1], dx[i], 0.5*dz[j+1]);
                else if(c >= 0 && u < 0) body(c, 0.0, -1.0, xc[i], Z[j+1], dx[i], 0.5*dz[j]);
            }
            if(c >= 0) D(c) -= ky*ky*dx[i]*dz[j];
        }
    const cplx I(0.0, 1.0);
    for(int i=0; i<nx; ++i)
        if(id[i*nz + nz-1] >= 0) D(id[i*nz + nz-1]) += K*dx[i]/(1.0 - 0.5*K*dz[nz-1]);
    auto radiate = [&](int i) {return I*kx/(1.0 - 0.5*I*kx*dx[i]);};
    for(int j=0; j<nz; ++j)
    {
        D(id[j]) += radiate(0)*dz[j];
        D(id[(nx-1)*nz + j]) += radiate(nx-1)*dz[j];
    }
    for(int c=0; c<N; ++c) t.emplace_back(c, c, D(c));
    Eigen::SparseMatrix<cplx> M(N, N);
    M.setFromTriplets(t.begin(), t.end());
    Eigen::SparseLU<Eigen::SparseMatrix<cplx>, Eigen::COLAMDOrdering<int>> lu;
    lu.compute(M);
    if(lu.info() != Eigen::Success) throw std::runtime_error("section_waves: the linear system could not be solved");

    // right-hand sides: the incident wave of unit amplitude through the left end, unit velocities of the three modes
    Eigen::MatrixXcd rhs = Eigen::MatrixXcd::Zero(N, 4);
    const double kh = k*h;
    for(int j=0; j<nz; ++j)
    {
        const double f = std::cosh(k*(zc[j] + h))/std::cosh(kh);
        const cplx in = -I*g/w*f*std::exp(I*kx*X[0]);
        rhs(id[j], 0) = 2.0*radiate(0)*in*dz[j];
    }
    for(const auto &f : fb)
        for(int m=0; m<3; ++m) rhs(f.c, m+1) += f.n[m]*f.len;
    const Eigen::MatrixXcd phi = lu.solve(rhs);
    // the pressure at the body: a face of the diffraction problem has no gradient, a face that moves has its velocity
    auto force = [&](int col, int m)
    {
        cplx s = 0.0;
        for(const auto &f : fb)
            s += (phi(f.c, col) - (col > 0 ? f.n[col-1]*f.half : 0.0))*f.n[m]*f.len;
        return -I*w*rho*s;
    };
    section_waves_result r{};
    r.T = T;
    r.beta = beta;
    r.k = k;
    r.cells = N;
    Eigen::Matrix3cd S;
    Eigen::Vector3cd F;
    for(int m=0; m<3; ++m)
    {
        r.X[m] = F(m) = force(0, m);
        for(int n=0; n<3; ++n)
        {
            const cplx q = force(n+1, m);               // force in m of a unit velocity in n: i w A - B
            r.A[m][n] = q.imag()/w;
            r.B[m][n] = -q.real();
        }
    }
    const double Md[3] = {mass_, mass_, I_};
    for(int m=0; m<3; ++m)
        for(int n=0; n<3; ++n)
        {
            S(m, n) = C_[m][n] - w*w*(r.A[m][n] + (m==n ? Md[m] : 0.0)) - I*w*r.B[m][n];
            if(m==1 && n==1) S(m, n) -= I*w*2.0*o_.heave_damping*std::sqrt(C_[1][1]*(mass_ + r.A[1][1]));
            if(m==2 && n==2) S(m, n) -= I*w*2.0*o_.pitch_damping*std::sqrt(C_[2][2]*(I_ + r.A[2][2]));
        }
    const Eigen::Vector3cd xi = S.partialPivLu().solve(F);
    for(int m=0; m<3; ++m) r.xi[m] = xi(m);
    // surface elevation of the outgoing waves at the ends, from the waves' part of the potential over the depth
    auto wave = [&](int i, const Eigen::VectorXcd &p)
    {
        cplx s = 0.0;
        double n = 0.0;
        for(int j=0; j<nz; ++j)
        {
            const double f = std::cosh(k*(zc[j] + h))/std::cosh(kh);
            s += p(id[i*nz + j])*f*dz[j];
            n += f*f*dz[j];
        }
        return I*w/g*s/n;
    };
    Eigen::VectorXcd p = phi.col(0);
    const cplx in = std::exp(I*kx*xc[0]);
    r.Kt_held = std::abs(wave(nx-1, p));
    r.Kr_held = std::abs(wave(0, p) - in);
    for(int m=0; m<3; ++m) p -= I*w*xi(m)*phi.col(m+1);
    r.Kt = std::abs(wave(nx-1, p));
    r.Kr = std::abs(wave(0, p) - in);
    // mean force from the waves' momentum (Longuet-Higgins 1977)
    const double q = 0.25*rho*g*(1.0 + (2.0*kh < 700.0 ? 2.0*kh/std::sinh(2.0*kh) : 0.0))*std::cos(beta)*std::cos(beta);
    r.drift = q*(1.0 + r.Kr*r.Kr - r.Kt*r.Kt);
    r.drift_held = q*(1.0 + r.Kr_held*r.Kr_held - r.Kt_held*r.Kt_held);
    return r;
}

void section_waves::write(const std::string &file, const section_waves &s, const std::string &name, const std::vector<section_waves_result> &r)
{
    std::ofstream out(file);
    if(!out) throw std::runtime_error("section_waves: cannot write " + file);
    out << "# REEF3D::CORAL section_waves " << name << ": breadth " << s.breadth() << " m, draught " << s.draught() << " m, mass " << s.mass()
        << " kg/m, displaced water " << s.displaced() << " kg/m\n"
        << "# T [s]  heading [deg]  Kt  Kr  Kt_held  Kr_held  surge [m/m]  heave [m/m]  pitch [deg/m]  Fx_held [N/m/m]  Fz_held [N/m/m]"
        << "  My_held [N m/m/m]  drift [N/m/m^2]  drift_held [N/m/m^2]  balance  balance_held\n";
    out.precision(6);
    for(const auto &q : r)
        out << q.T << " " << q.beta*180.0/M_PI << " " << q.Kt << " " << q.Kr << " " << q.Kt_held << " " << q.Kr_held << " " << std::abs(q.xi[0]) << " "
            << std::abs(q.xi[1]) << " " << std::abs(q.xi[2])*180.0/M_PI << " " << std::abs(q.X[0]) << " " << std::abs(q.X[1]) << " " << std::abs(q.X[2])
            << " " << q.drift << " " << q.drift_held << " " << q.Kt*q.Kt + q.Kr*q.Kr << " " << q.Kt_held*q.Kt_held + q.Kr_held*q.Kr_held << "\n";
}
}
