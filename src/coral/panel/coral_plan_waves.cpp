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
#include"coral/panel/coral_plan_waves.h"
#include"coral/hydro/coral_waves.h"
#include<Eigen/Dense>
#include<Eigen/Sparse>
#include<algorithm>
#include<cmath>
#include<fstream>
#include<functional>
#include<sstream>
#include<stdexcept>

namespace coral
{
namespace
{
    using cplx = std::complex<double>;
    using smat = Eigen::SparseMatrix<cplx>;

    bool inside(double x, double y, const plan_line &p)
    {
        bool c = false;
        for(size_t i=0, j=p.size()-1; i<p.size(); j=i++)
            if((p[i][1] > y) != (p[j][1] > y) && x < (p[j][0] - p[i][0])*(y - p[i][1])/(p[j][1] - p[i][1]) + p[i][0]) c = !c;
        return c;
    }

    // the segment a-b between the points p and q?
    bool crosses(const std::array<double, 2> &a, const std::array<double, 2> &b, double px, double py, double qx, double qy)
    {
        auto o = [](double ax, double ay, double bx, double by, double cx, double cy) {return (bx - ax)*(cy - ay) - (by - ay)*(cx - ax);};
        const double p = o(a[0], a[1], b[0], b[1], px, py), q = o(a[0], a[1], b[0], b[1], qx, qy);
        if((p >= 0.0) == (q >= 0.0)) return false;
        const double c = o(px, py, qx, qy, a[0], a[1]), d = o(px, py, qx, qy, b[0], b[1]);
        return (c >= 0.0) != (d >= 0.0);
    }

    double interpolate(const std::vector<double> &x, const std::vector<double> &y, double v)
    {
        if(v <= x.front()) return y.front();
        if(v >= x.back()) return y.back();
        const size_t i = std::upper_bound(x.begin(), x.end(), v) - x.begin();
        return y[i-1] + (y[i] - y[i-1])*(v - x[i-1])/(x[i] - x[i-1]);
    }
}

double plan_wall::kt(double t) const {return interpolate(T, Kt, t);}
double plan_wall::kr(double t) const {return Kr.empty() ? -1.0 : interpolate(T, Kr, t);}

plan_waves::plan_waves(double x0, double x1, double y0, double y1, double dx, double depth, double g, double sponge)
    : x0_(x0), y0_(y0), dx_(dx), depth_(depth), g_(g), sponge_(sponge)
{
    if(!(dx > 0.0) || !(x1 > x0 + 4.0*dx) || !(y1 > y0 + 4.0*dx)) throw std::runtime_error("plan_waves: x0 < x1, y0 < y1 and dx > 0 are needed");
    nx_ = (int)std::lround((x1 - x0)/dx);
    ny_ = (int)std::lround((y1 - y0)/dx);
    if((double)nx_*ny_ > 4.0e6) throw std::runtime_error("plan_waves: more than 4 million cells");
    land_.assign(nx_*ny_, -1);
    // nested dissection of the rectangle: the halves first, the line between them last
    perm_.resize(nx_*ny_);
    int n = 0;
    std::function<void(int, int, int, int)> cut = [&](int i0, int i1, int j0, int j1)
    {
        const int a = i1 - i0, b = j1 - j0;
        if(a <= 0 || b <= 0) return;
        if(a <= 3 && b <= 3)
        {
            for(int j=j0; j<j1; ++j) for(int i=i0; i<i1; ++i) perm_[cell(i, j)] = n++;
            return;
        }
        if(a >= b)
        {
            const int m = i0 + a/2;
            cut(i0, m, j0, j1);
            cut(m+1, i1, j0, j1);
            for(int j=j0; j<j1; ++j) perm_[cell(m, j)] = n++;
        }
        else
        {
            const int m = j0 + b/2;
            cut(i0, i1, j0, m);
            cut(i0, i1, m+1, j1);
            for(int i=i0; i<i1; ++i) perm_[cell(i, m)] = n++;
        }
    };
    cut(0, nx_, 0, ny_);
}

void plan_waves::add_land(const plan_land &l)
{
    if(l.p.size() < 3) throw std::runtime_error("plan_waves: land needs a polygon of three points or more");
    if(!(l.R >= 0.0 && l.R <= 1.0)) throw std::runtime_error("plan_waves: the reflection of a shore lies between 0 and 1");
    const int m = (int)lands_.size();
    lands_.push_back(l);
    for(int j=0; j<ny_; ++j)
        for(int i=0; i<nx_; ++i)
            if(land_[cell(i, j)] < 0 && inside(x(i), y(j), l.p)) land_[cell(i, j)] = m;
}

void plan_waves::add_wall(const plan_wall &w)
{
    if(w.p.size() < 2) throw std::runtime_error("plan_waves: a wall needs two points or more");
    if(w.T.empty() || w.T.size() != w.Kt.size() || (!w.Kr.empty() && w.Kr.size() != w.T.size()))
        throw std::runtime_error("plan_waves: a wall needs its transmission");
    for(size_t i=0; i<w.T.size(); ++i)
        if(w.Kt[i] < 0.0 || (i > 0 && !(w.T[i] > w.T[i-1]))) throw std::runtime_error("plan_waves: periods must ascend, transmission must be >= 0");
    for(size_t i=0; i<w.Kr.size(); ++i)
        if(w.Kr[i] < 1.0 - w.Kt[i] - 1.0e-9 || w.Kr[i]*w.Kr[i] + w.Kt[i]*w.Kt[i] > 1.0 + 1.0e-9)
            throw std::runtime_error("plan_waves: the reflected share of a wall lies between 1 - Kt and sqrt(1 - Kt^2)");
    walls_.push_back(w);
}

Eigen::MatrixXcd plan_waves::solve(double T, const std::vector<double> &dirs) const
{
    const double w = 2.0*M_PI/T, k = wave_field::wavenumber(w, depth_, g_), lambda = 2.0*M_PI/k;
    if(lambda < 6.0*dx_) throw std::runtime_error("plan_waves: fewer than 6 cells per wavelength at T = " + std::to_string(T) + " s; use a smaller dx");
    const int N = nx_*ny_, nd = (int)dirs.size();
    const cplx I(0.0, 1.0);
    // the jump of phi over a wall in terms of phi_n: T = 1/(1 - i k alpha/2), R = 1 - T
    std::vector<cplx> alpha(walls_.size());
    for(size_t m=0; m<walls_.size(); ++m)
    {
        const double t = std::clamp(walls_[m].kt(T), 1.0e-4, 1.0), r = walls_[m].kr(T);
        double c = t;                                   // cosine of the phase of T, without losses
        if(r >= 0.0) c = std::clamp((1.0 + t*t - r*r)/(2.0*t), -1.0, 1.0);
        const cplx Tr = t*cplx(c, std::sqrt(1.0 - c*c));
        alpha[m] = 2.0*(1.0 - 1.0/Tr)/(I*k);
    }
    // the scheme's own wave number, so that waves along the grid lines have the right length
    const double kn = 2.0/dx_*std::sin(0.5*k*dx_);
    std::vector<Eigen::Triplet<cplx>> trip;
    trip.reserve(3*N);
    Eigen::VectorXcd D = Eigen::VectorXcd::Zero(N);
    Eigen::MatrixXcd in(N, nd), b = Eigen::MatrixXcd::Zero(N, nd);
    for(int q=0; q<nd; ++q)
        for(int j=0; j<ny_; ++j)
            for(int i=0; i<nx_; ++i)
                in(cell(i, j), q) = std::exp(I*k*(x(i)*std::cos(dirs[q]) + y(j)*std::sin(dirs[q])));
    auto shore = [&](int c, int l, double px, double py, double qx, double qy)
    {
        // the edge of the land next to the face: its steps along the faces are longer than itself
        const plan_land &L = lands_[land_[l]];
        double s = 1.0, near = 1.0e300;
        const double mx = 0.5*(px + qx), my = 0.5*(py + qy);
        for(size_t i=0, j=L.p.size()-1; i<L.p.size(); j=i++)
        {
            const double ex = L.p[i][0] - L.p[j][0], ey = L.p[i][1] - L.p[j][1], l2 = ex*ex + ey*ey;
            if(!(l2 > 0.0)) continue;
            const double t = std::clamp(((mx - L.p[j][0])*ex + (my - L.p[j][1])*ey)/l2, 0.0, 1.0);
            const double d = std::hypot(mx - L.p[j][0] - t*ex, my - L.p[j][1] - t*ey);
            if(d < near - 1.0e-9)
            {
                near = d;
                s = std::sqrt(l2)/(std::fabs(ex) + std::fabs(ey));
            }
        }
        const double beta = s*(1.0 - L.R)/(1.0 + L.R);
        const cplx f = I*k*beta*dx_/(1.0 - 0.5*I*k*beta*dx_);
        D(c) += f;
        b.row(c) -= f*in.row(c);
    };
    auto link = [&](int p, int q, double px, double py, double qx, double qy)
    {
        const bool lp = land(p), lq = land(q);
        if(lp && lq) return;
        if(lp || lq)
        {
            if(lq) shore(p, q, px, py, qx, qy);
            else shore(q, p, qx, qy, px, py);
            // the open face of the incident wave
            const int a = lq ? p : q, o = lq ? q : p;
            b.row(a) += in.row(o) - in.row(a);
            return;
        }
        cplx c = 1.0, jump = 0.0;
        for(size_t m=0; m<walls_.size(); ++m)
            for(size_t i=1; i<walls_[m].p.size(); ++i)
            {
                const auto &a = walls_[m].p[i-1], &e = walls_[m].p[i];
                if(std::min(a[0], e[0]) > std::max(px, qx) || std::max(a[0], e[0]) < std::min(px, qx)
                   || std::min(a[1], e[1]) > std::max(py, qy) || std::max(a[1], e[1]) < std::min(py, qy)) continue;
                if(!crosses(a, e, px, py, qx, qy)) continue;
                // the flow through the wall is shared between the faces along x and along y
                const double L = std::hypot(e[0] - a[0], e[1] - a[1]);
                const double n = (px != qx ? std::fabs(e[1] - a[1]) : std::fabs(e[0] - a[0]))/L;
                jump += alpha[m]/std::max(n, 0.05);
            }
        if(jump != 0.0)
        {
            c = 1.0/(1.0 + jump/dx_);
            const Eigen::RowVectorXcd d = (c - 1.0)*(in.row(q) - in.row(p));
            b.row(p) -= d;
            b.row(q) += d;
        }
        const int P = perm_[p], Q = perm_[q];
        trip.emplace_back(std::max(P, Q), std::min(P, Q), c);
        D(p) -= c;
        D(q) -= c;
    };
    for(int j=0; j<ny_; ++j)
        for(int i=0; i<nx_; ++i)
        {
            if(i+1 < nx_) link(cell(i, j), cell(i+1, j), x(i), y(j), x(i+1), y(j));
            if(j+1 < ny_) link(cell(i, j), cell(i, j+1), x(i), y(j), x(i), y(j+1));
        }
    const double ws = std::min(sponge_ > 0.0 ? sponge_ : 1.5*lambda, 0.25*std::min(nx_, ny_)*dx_);
    for(int j=0; j<ny_; ++j)
        for(int i=0; i<nx_; ++i)
        {
            const int c = cell(i, j);
            if(land(c)) {D(c) = 1.0; b.row(c).setZero(); continue;}
            const double e = std::min({i + 0.5, nx_ - i - 0.5, j + 0.5, ny_ - j - 0.5})*dx_, s = std::max(0.0, 1.0 - e/ws);
            D(c) += kn*kn*dx_*dx_*(1.0 + 2.0*I*s*s);
        }
    for(int c=0; c<N; ++c) trip.emplace_back(perm_[c], perm_[c], D(c));
    smat A(N, N);
    A.setFromTriplets(trip.begin(), trip.end());
    Eigen::MatrixXcd bp(N, nd);
    for(int c=0; c<N; ++c) bp.row(perm_[c]) = b.row(c);
    b.resize(0, 0);
    Eigen::SimplicialNonHermitianLDLT<smat, Eigen::Lower, Eigen::NaturalOrdering<int>> ldlt;
    ldlt.compute(A);
    Eigen::MatrixXcd u;
    double err = 1.0;
    auto residual = [&](const Eigen::MatrixXcd &v)
    {
        Eigen::MatrixXcd r = bp;
        for(int c=0; c<A.outerSize(); ++c)
            for(smat::InnerIterator it(A, c); it; ++it)
            {
                r.row(it.row()) -= it.value()*v.row(it.col());
                if(it.row() != it.col()) r.row(it.col()) -= it.value()*v.row(it.row());
            }
        const double n = bp.norm();
        return n > 0.0 ? r.norm()/n : 0.0;
    };
    if(ldlt.info() == Eigen::Success)
    {
        u = ldlt.solve(bp);
        err = residual(u);
    }
    if(!(err < 1.0e-6)) throw std::runtime_error("plan_waves: the linear system could not be solved (T = " + std::to_string(T) + " s)");
    res_ = err;
    for(int c=0; c<N; ++c)
    {
        if(land(c)) in.row(c).setZero();
        else in.row(c) += u.row(perm_[c]);
    }
    return in;
}

std::vector<plan_component> plan_waves::frequencies(const plan_sea &s, double depth, double g)
{
    if(!(s.Hs > 0.0) || !(s.Tp > 0.0) || s.nf < 1 || !(s.range1 > s.range0) || !(s.range0 > 0.0)) throw std::runtime_error("plan_waves: a sea needs Hs, Tp > 0 and at least one frequency");
    const double wp = 2.0*M_PI/s.Tp;
    std::vector<plan_component> c;
    if(s.nf == 1) return {{s.Tp, wave_field::wavenumber(wp, depth, g), 1.0}};
    double sum = 0.0;
    for(int i=0; i<s.nf; ++i)
    {
        // bins in equal ratios, each at its mean frequency
        const double q = s.range1/s.range0, a = wp*s.range0*std::pow(q, (double)i/s.nf), b = wp*s.range0*std::pow(q, (i + 1.0)/s.nf);
        double e = 0.0, m = 0.0;
        for(int j=0; j<100; ++j)
        {
            const double w = a + (b - a)*(j + 0.5)/100.0, S = wave_field::spectrum(wave_spectrum::jonswap, w, s.Hs, s.Tp, s.gamma)*(b - a)/100.0;
            e += S;
            m += S*w;
        }
        const double w = m/e;
        c.push_back({2.0*M_PI/w, wave_field::wavenumber(w, depth, g), e});
        sum += e;
    }
    for(auto &p : c) p.energy /= sum;
    return c;
}

std::vector<double> plan_waves::directions(const plan_sea &s)
{
    if(!(s.spread > 0.0) || s.nd < 2) return {s.direction};
    // the middles of nd equal shares of cos^s
    const int n = 20000;
    std::vector<double> d, c(n+1, 0.0);
    for(int i=0; i<n; ++i) c[i+1] = c[i] + std::pow(std::cos(M_PI*((i + 0.5)/n - 0.5)), s.spread);
    for(int j=0, i=0; j<s.nd; ++j)
    {
        const double v = (j + 0.5)/s.nd*c[n];
        while(c[i+1] < v) ++i;
        d.push_back(s.direction + M_PI*((i + (v - c[i])/(c[i+1] - c[i]))/n - 0.5));
    }
    return d;
}

std::vector<double> plan_waves::sea_state(const plan_sea &s, std::ostream *out) const
{
    const auto f = frequencies(s, depth_, g_);
    const auto d = directions(s);
    std::vector<double> e(nx_*ny_, 0.0);
    for(size_t i=0; i<f.size(); ++i)
    {
        const Eigen::VectorXd a = solve(f[i].T, d).rowwise().squaredNorm()/(double)d.size();
        for(size_t c=0; c<e.size(); ++c) e[c] += f[i].energy*a((int)c);
        if(out) (*out) << "CORAL: plan_waves: T " << f[i].T << " s, share of the energy " << f[i].energy << ", residual " << res_ << std::endl;
    }
    for(double &v : e) v = s.Hs*std::sqrt(v);
    return e;
}

double plan_waves::mean(const std::vector<double> &q, const plan_line &p, int &n) const
{
    double s = 0.0;
    n = 0;
    for(int j=0; j<ny_; ++j)
        for(int i=0; i<nx_; ++i)
            if(!land(cell(i, j)) && inside(x(i), y(j), p)) {s += q[cell(i, j)]*q[cell(i, j)]; ++n;}
    return n > 0 ? std::sqrt(s/n) : 0.0;
}

void plan_waves::write_vtk(const std::string &file, const std::vector<std::string> &names, const std::vector<std::vector<double>> &f) const
{
    std::ofstream out(file);
    if(!out) throw std::runtime_error("plan_waves: cannot write " + file);
    out << "# vtk DataFile Version 3.0\nREEF3D::CORAL plan_waves\nASCII\nDATASET STRUCTURED_POINTS\nDIMENSIONS " << nx_+1 << " " << ny_+1 << " 1\nORIGIN "
        << x0_ << " " << y0_ << " 0\nSPACING " << dx_ << " " << dx_ << " 1\nCELL_DATA " << nx_*ny_ << "\nSCALARS land int 1\nLOOKUP_TABLE default\n";
    for(int c=0; c<nx_*ny_; ++c) out << (land(c) ? 1 : 0) << ((c+1)%nx_ ? " " : "\n");
    out.precision(5);
    for(size_t m=0; m<f.size(); ++m)
    {
        out << "SCALARS " << names[m] << " float 1\nLOOKUP_TABLE default\n";
        for(int c=0; c<nx_*ny_; ++c) out << f[m][c] << ((c+1)%nx_ ? " " : "\n");
    }
}

plan_line plan_waves::read_line(const std::string &file)
{
    std::ifstream in(file);
    if(!in) throw std::runtime_error("plan_waves: cannot open " + file);
    plan_line p;
    std::string l;
    while(std::getline(in, l))
    {
        l = l.substr(0, l.find('#'));
        std::istringstream s(l);
        double a, b;
        if(s >> a >> b) p.push_back({a, b});
        else if(l.find_first_not_of(" \t\r") != std::string::npos) throw std::runtime_error("plan_waves: " + file + ": 'x y' per line is needed");
    }
    return p;
}
}
