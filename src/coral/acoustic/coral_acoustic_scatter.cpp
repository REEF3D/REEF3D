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
#include"coral/acoustic/coral_acoustic_scatter.h"
#include"coral/core/coral_parallel.h"
#include<Eigen/Eigenvalues>
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{
namespace
{
    using cd = std::complex<double>;
    using face = scatter_body::face;
    constexpr cd I(0.0, 1.0);
    const double gauss[2] = {0.5 - 0.5/std::sqrt(3.0), 0.5 + 0.5/std::sqrt(3.0)};

    Vec3 below(const Vec3 &x) {return Vec3(x.x(), x.y(), -x.z());}

    Vec3 on(const face &p, double u, double v) {return (1.0 - u)*(1.0 - v)*p.v[0] + u*(1.0 - v)*p.v[1] + u*v*p.v[2] + (1.0 - u)*v*p.v[3];}
    double area(const face &p, double u, double v)              // of the map from the unit square, along n
    {
        const Vec3 a = (1.0 - v)*(p.v[1] - p.v[0]) + v*(p.v[2] - p.v[3]), b = (1.0 - u)*(p.v[3] - p.v[0]) + u*(p.v[2] - p.v[1]);
        return a.cross(b).dot(p.n);
    }

    // int f dG/dn' dS at x for k = 0, exact for a flat panel, for f = 1 and the distances along e[0], e[1] from its centroid, with the gradients of the three. S = int G dS
    struct layers {double S, D[3]; Vec3 g[3];};
    void still(const Vec3 &x, const face &p, bool self, layers &o)
    {
        double S = 0.0, D = 0.0;
        Vec3 g = Vec3::Zero(), T = Vec3::Zero(), dT[2] = {Vec3::Zero(), Vec3::Zero()};
        for(int i = 0; i < 4; ++i)
        {
            const Vec3 e = p.v[(i + 1)%4] - p.v[i], a = x - p.v[i], b = x - p.v[(i + 1)%4];
            const double L = e.norm(), ra = a.norm(), rb = b.norm(), r = ra + rb, q = ra*rb*(ra*rb + a.dot(b));
            if(L < 1e-12*p.size) continue;
            const Vec3 m = e.cross(p.n)/L;
            const double l = std::log((r + L)/std::max(r - L, 1e-14*(r + L)));
            S -= l*m.dot(a);
            T += l*m;
            if(q > 1e-24*ra*ra*rb*rb) g -= r/q*a.cross(b);
            if(ra > 0.0 && rb > 0.0)
            {
                const Vec3 dl = -2.0*L/std::max((r + L)*(r - L), 1e-14*r*r)*(a/ra + b/rb);
                for(int j = 0; j < 2; ++j) dT[j] += m.dot(p.e[j])*dl;
            }
        }
        if(!self)
        {
            // solid angle
            const Vec3 a = p.v[0] - x;
            const double ra = a.norm();
            for(int i = 1; i < 3; ++i)
            {
                const Vec3 b = p.v[i] - x, c = p.v[i + 1] - x;
                const double rb = b.norm(), rc = c.norm();
                D -= 2.0*std::atan2(a.dot(b.cross(c)), ra*rb*rc + a.dot(b)*rc + a.dot(c)*rb + b.dot(c)*ra);
            }
        }
        const Vec3 y = x - p.c;
        const double z = y.dot(p.n), f = 1.0/(4.0*M_PI);
        o.S = f*(S - z*D);
        o.D[0] = f*D;
        o.g[0] = f*g;
        for(int j = 0; j < 2; ++j)
        {
            const double u = y.dot(p.e[j]), t = T.dot(p.e[j]);
            o.D[j + 1] = f*(u*D - z*t);
            o.g[j + 1] = f*(D*p.e[j] + u*g - t*p.n - z*dT[j]);
        }
    }

    // D = int f dG/dn' dS and H = n . grad D at x, for the same three f
    void layer(const Vec3 &x, const Vec3 &n, const face &p, double k, bool self, cd D[3], cd H[3])
    {
        const double far = (x - p.c).norm()/p.size, nn = p.n.dot(n);
        for(int j = 0; j < 3; ++j) D[j] = H[j] = 0.0;
        if(far > 3.0)
        {
            for(int i = 0; i < 4; ++i)
            {
                const Vec3 R = p.g[i] - x;
                const double r2 = R.squaredNorm(), r = std::sqrt(r2), a = R.dot(p.n), b = R.dot(n);
                const cd G = std::polar(p.w[i]/(4.0*M_PI*r*r2), -k*r), z(1.0, k*r), d = -z*G*a, h = G*(z*nn - (3.0*z - k*k*r2)*a*b/r2);
                const double f[3] = {1.0, (p.g[i] - p.c).dot(p.e[0]), (p.g[i] - p.c).dot(p.e[1])};
                for(int j = 0; j < 3; ++j) {D[j] += f[j]*d; H[j] += f[j]*h;}
            }
            return;
        }
        layers s;
        still(x, p, self, s);
        const int m = self ? 1 : far > 1.5 ? 3 : 6;
        cd S = self ? 0.0 : s.S;
        for(int j = 0; j < 3; ++j) {D[j] = s.D[j]; H[j] = s.g[j].dot(n);}
        if(self)
        {
            // int G over the panel, around the centroid: int dr gives (1 - e^{-ikR})/ik, then over the angle, side by side
            for(int i = 0; i < 4; ++i)
            {
                const Vec3 a = p.v[i] - x, b = p.v[(i + 1)%4] - x, e = b - a;
                const double L = e.norm();
                if(L < 1e-12*p.size) continue;
                const double s0 = a.dot(e)/L, s1 = b.dot(e)/L, q = (a - s0/L*e).norm();
                if(q < 1e-12*p.size) continue;
                const double t0 = std::atan(s0/q), t1 = std::atan(s1/q);
                for(int j = 0; j < 8; ++j) for(double u : gauss) S += (1.0 - std::polar(1.0, -k*q/std::cos(t0 + (t1 - t0)*(j + u)/8.0)))/(I*k)*(t1 - t0)/(64.0*M_PI);
            }
        }
        for(int i = 0; i < m; ++i) for(double gu : gauss) for(int j = 0; j < m; ++j) for(double gv : gauss)
        {
            const double u = (i + gu)/m, v = (j + gv)/m, w = area(p, u, v)/(16.0*M_PI*m*m);
            const Vec3 y = on(p, u, v), R = y - x;
            const double r = R.norm(), r3 = r*r*r, a = R.dot(p.n);
            const cd e = std::polar(1.0, -k*r), z(1.0, k*r), q = (z*e - 1.0)/r3*w, d = -a*q, h = nn*q - ((3.0*z - k*k*r*r)*e - 3.0)/(r3*r*r)*a*R.dot(n)*w;
            const double f[2] = {(y - p.c).dot(p.e[0]), (y - p.c).dot(p.e[1])};
            for(int l = 0; l < 2; ++l) {D[l + 1] += f[l]*d; H[l + 1] += f[l]*h;}
            if(self) continue;
            D[0] += d;
            S += (e - 1.0)/r*w;
        }
        // f = 1: Stokes, a line along the edges and k^2 n S
        H[0] += k*k*S*nn;
        const int M = self ? 6 : 2*m;
        for(int i = 0; i < 4; ++i)
        {
            const Vec3 e = p.v[(i + 1)%4] - p.v[i];
            for(int j = 0; j < M; ++j) for(double u : gauss)
            {
                const Vec3 R = p.v[i] + (j + u)/M*e - x;
                const double r = R.norm();
                H[0] -= ((1.0 + I*k*r)*std::polar(1.0, -k*r) - 1.0)/(8.0*M_PI*M*r*r*r)*R.cross(e).dot(n);
            }
        }
    }

    Vec3 nearest(const face &p, const Vec3 &x)
    {
        const Vec3 f = x - (x - p.c).dot(p.n)*p.n;
        bool in = true;
        for(int i = 0; i < 4; ++i) in = in && (p.v[(i + 1)%4] - p.v[i]).cross(f - p.v[i]).dot(p.n) >= 0.0;
        if(in) return f;
        Vec3 b = p.v[0];
        for(int i = 0; i < 4; ++i)
        {
            const Vec3 e = p.v[(i + 1)%4] - p.v[i];
            const double L = e.squaredNorm(), t = L > 0.0 ? std::min(1.0, std::max(0.0, e.dot(x - p.v[i])/L)) : 0.0;
            const Vec3 q = p.v[i] + t*e;
            if((q - x).squaredNorm() < (b - x).squaredNorm()) b = q;
        }
        return b;
    }
    bool touch(const face &p, const face &q)
    {
        const double e = 1e-3*std::min(p.size, q.size);
        for(int i = 0; i < 4; ++i) if((nearest(p, q.v[i]) - q.v[i]).norm() < e || (nearest(q, p.v[i]) - p.v[i]).norm() < e) return true;
        return false;
    }
}

sound_harmonics::sound_harmonics(std::shared_ptr<const scatter_body> b, double c0, const Vec3 &U, double f, int nh, int steps)
    : sound_harmonics([&] {std::vector<point> x; for(int i = 0; i < b->size(); ++i) x.push_back({b->at(i).c, b->at(i).n}); return x;}(), c0, U, b->surface(), f, nh, steps)
{
    b_ = std::move(b);
}

sound_harmonics::sound_harmonics(const std::vector<point> &x, double c0, const Vec3 &U, bool surface, double f, int nh, int steps)
    : x_(x), c0_(c0), k_(2.0*M_PI*f/c0), w_(2.0*M_PI*f), M_(U/c0), surface_(surface), nh_(nh), steps_(steps)
{
    if(!(c0 > 0.0) || !(f > 0.0) || nh < 1 || steps < 2*nh + 1) throw std::runtime_error("sound_harmonics: sound speed, frequency, number of harmonics or steps");
    p_ = d_ = p1_ = d1_ = m_[0] = m_[1] = m1_[0] = m1_[1] = Eigen::MatrixXcd::Zero((int)x_.size(), nh_);
}

void sound_harmonics::step(double t, const std::vector<source> &s)
{
    struct at_rest {Vec3 y, F; double s; cd e;};                // e: e^{-i(wt + k M.y)} of the first harmonic
    std::vector<at_rest> q(s.size());
    for(size_t j = 0; j < s.size(); ++j)
    {
        const Vec3 F = s[j].F - s[j].q*c0_*M_;
        q[j] = {s[j].y, F, c0_*s[j].q - M_.dot(F), std::polar(1.0, -std::fmod(w_*t, 2.0*M_PI) - k_*M_.dot(s[j].y))};
    }
    if(b_ && near_.empty())
    {
        Vec3 c = Vec3::Zero();
        double R = 0.0;
        for(const at_rest &a : q) c += a.y/(double)q.size();
        for(const at_rest &a : q) R = std::max(R, (a.y - c).norm());
        for(int i = 0; i < b_->size(); ++i) near_.push_back(std::min((x_[i].x - c).norm(), surface_ ? (x_[i].x - below(c)).norm() : 1e300) < R + 6.0*b_->at(i).size);
    }
    parallel_for((int)x_.size(), [&](int i)
    {
        for(const at_rest &a : q)
            for(int image = 0; image < (surface_ ? 2 : 1); ++image)
            {
                const Vec3 R = x_[i].x - (image ? below(a.y) : a.y), F = image ? below(a.F) : a.F;
                if(b_ && near_[i]) {close(i, image ? below(a.y) : a.y, F, a.s, a.e, image ? -1.0 : 1.0); continue;}
                const double r2 = R.squaredNorm(), r = std::sqrt(r2), g = (image ? -1.0 : 1.0)/(2.0*M_PI*r*steps_), Rn = R.dot(x_[i].n), FR = F.dot(R), Fn = F.dot(x_[i].n);
                const cd e = std::polar(1.0, -k_*r)*a.e;
                cd eh = g;
                for(int h = 1; h <= nh_; ++h)
                {
                    eh *= e;
                    const double k = h*k_;
                    const cd z(1.0, k*r), m(0.0, k*a.s);
                    p1_(i, h - 1) += eh*(m + z*FR/r2);
                    d1_(i, h - 1) += eh*(z*(Fn - m*Rn) - (3.0*z - k*k*r2)*FR*Rn/r2)/r2;
                }
            }
    });
    if(++n_ < steps_) return;
    p_ += p1_;
    d_ += d1_;
    p1_.setZero();
    d1_.setZero();
    for(int a = 0; a < 2; ++a) {m_[a] += m1_[a]; m1_[a].setZero();}
    n_ = 0;
    ++turns_;
}

// the mean over panel i of a source close to it: what is left at k = 0 exactly, the rest by points
void sound_harmonics::close(int i, const Vec3 &y, const Vec3 &F, double s, const cd &e, double sign)
{
    const face &p = b_->at(i);
    layers l;
    still(y, p, false, l);
    // int G dS and its gradient: of a flat panel, sum over the edges
    Vec3 gs = -l.D[0]*p.n;
    for(int j = 0; j < 4; ++j)
    {
        const Vec3 c = p.v[(j + 1)%4] - p.v[j];
        const double L = c.norm(), r = (y - p.v[j]).norm() + (y - p.v[(j + 1)%4]).norm();
        if(L > 1e-12*p.size) gs -= std::log((r + L)/std::max(r - L, 1e-14*(r + L)))/(4.0*M_PI*L)*c.cross(p.n);
    }
    const double w = 2.0*sign/(steps_*p.area);
    cd eh = 1.0;
    for(int h = 1; h <= nh_; ++h)
    {
        eh *= e;
        const double k = h*k_;
        const cd m(0.0, k*s);
        cd P = m*l.S + F.dot(gs), d[3];
        for(int j = 0; j < 3; ++j) d[j] = m*l.D[j] + F.dot(l.g[j]);
        for(int q = 0; q < 4; ++q)
        {
            const Vec3 R = p.g[q] - y;
            const double r = std::max(R.norm(), 0.1*p.size), r2 = r*r, G = p.w[q]/(4.0*M_PI*r), Rn = R.dot(p.n), FR = F.dot(R)/r2;
            const cd E = std::polar(1.0, -k*r), z(1.0, k*r), a = z*E - 1.0, b = G/r2*((F.dot(p.n) - m*Rn)*a - FR*Rn*((3.0*z - k*k*r2)*E - 3.0));
            P += G*(m*(E - 1.0) + FR*a);
            d[0] += b;
            for(int j = 0; j < 2; ++j) d[j + 1] += (p.g[q] - p.c).dot(p.e[j])*b;
        }
        p1_(i, h - 1) += w*eh*P;
        d1_(i, h - 1) += w*eh*d[0];
        for(int j = 0; j < 2; ++j) m1_[j](i, h - 1) += w*eh*d[j + 1];
    }
}

scatter_body::scatter_body(const std::vector<std::vector<Vec3>> &polygons, bool surface) : surface_(surface)
{
    Vec3 sum = Vec3::Zero();
    double S = 0.0;
    for(const std::vector<Vec3> &q : polygons)
    {
        if(q.size() < 3 || q.size() > 4) throw std::runtime_error("scatter_body: panels with 3 or 4 vertices");
        face f;
        for(int i = 0; i < 4; ++i) f.v[i] = q[std::min(i, (int)q.size() - 1)];
        const Vec3 n = 0.5*(f.v[2] - f.v[0]).cross(f.v[3] - f.v[1]);
        f.area = n.norm();
        f.size = std::max((f.v[2] - f.v[0]).norm(), (f.v[3] - f.v[1]).norm());
        if(!(f.area > 1e-12*f.size*f.size)) continue;
        f.n = n/f.area;
        f.e[0] = (f.v[1] + f.v[2] - f.v[0] - f.v[3]);
        f.e[0] = (f.e[0] - f.e[0].dot(f.n)*f.n).normalized();
        f.e[1] = f.n.cross(f.e[0]);
        f.c.setZero();
        for(int i = 0; i < 4; ++i)
        {
            const double u = gauss[i/2], v = gauss[i%2];
            f.g[i] = on(f, u, v);
            f.w[i] = 0.25*coral::area(f, u, v);
            f.c += f.w[i]/f.area*f.g[i];
            if(surface && f.v[i].z() > 0.01*f.size) throw std::runtime_error("scatter_body: the body reaches above the water, z = 0");
        }
        sum += n;
        S += f.area;
        f_.push_back(f);
    }
    if(surface) sum.z() = 0.0;
    if(f_.size() < 4 || sum.norm() > 1e-3*S) throw std::runtime_error("scatter_body: the body is not closed" + std::string(surface ? " below the water" : ""));
    near_.resize(f_.size());
    parallel_for(size(), [&](int j)
    {
        // least squares over the panels that touch it, around an edge of up to 60 degrees; the distances along the body. A direction without any: no gradient
        const face &p = f_[j];
        struct value {int i; double u[2], w;};
        std::vector<value> q;
        Eigen::Matrix2d A = Eigen::Matrix2d::Zero();
        for(int i = 0; i < size(); ++i) for(int image = 0; image < (surface_ ? 2 : 1); ++image)
        {
            if(i == j && !image) continue;
            const Vec3 c = image ? below(f_[i].c) : f_[i].c, n = image ? below(f_[i].n) : f_[i].n, d = c - p.c;
            if(d.norm() > 0.51*(p.size + f_[i].size)*(1.0 + 1e-3) + 0.5*std::max(p.size, f_[i].size) || n.dot(p.n) < 0.5) continue;
            face f = f_[i];
            if(image)
            {
                for(Vec3 &v : f.v) v = below(v);
                std::swap(f.v[1], f.v[3]);                      // the same side out
                f.c = c;
                f.n = n;
            }
            if(!touch(p, f)) continue;
            const Vec3 t = d - d.dot(p.n)*p.n;
            const double s = t.norm() > 0.0 ? d.norm()/t.norm() : 0.0;
            value v{image ? ~i : i, {s*t.dot(p.e[0]), s*t.dot(p.e[1])}, 1.0/d.squaredNorm()};
            const Eigen::Vector2d u(v.u[0], v.u[1]);
            A += v.w*u*u.transpose();
            q.push_back(v);
        }
        const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> e(A);
        Eigen::Matrix2d B = Eigen::Matrix2d::Zero();
        for(int a = 0; a < 2; ++a) if(e.eigenvalues()(a) > 0.02) B += e.eigenvectors().col(a)*e.eigenvectors().col(a).transpose()/e.eigenvalues()(a);
        for(const value &v : q)
        {
            const Eigen::Vector2d g = v.w*B*Eigen::Vector2d(v.u[0], v.u[1]);
            near_[j].push_back({v.i, {g(0), g(1)}});
        }
    });
}

double scatter_body::longest() const
{
    double a = 0.0;
    for(const face &f : f_) a = std::max(a, f.area);
    return std::sqrt(a);
}

bool scatter_body::inside(const Vec3 &x) const
{
    // the solid angle of the body, with its image a closed one: 4 pi inside
    double w = 0.0;
    layers l;
    for(const face &f : f_)
        for(int image = 0; image < (surface_ ? 2 : 1); ++image)
        {
            const Vec3 R = f.c - (image ? below(x) : x);
            const double r2 = R.squaredNorm();
            if(r2 > 9.0*f.size*f.size) {w -= f.area*R.dot(f.n)/(4.0*M_PI*r2*std::sqrt(r2)); continue;}
            still(f.c - R, f, false, l);
            w += l.D[0];
        }
    return w < -0.5;
}

sound_scatter::sound_scatter(std::shared_ptr<const scatter_body> b, double k) : b_(std::move(b)), k_(k)
{
    if(!(k > 0.0)) throw std::runtime_error("sound_scatter: a wave number > 0");
    // the water inside a box around the body, pressure 0 on it
    Vec3 lo = Vec3::Constant(1e300), hi = -lo;
    for(int i = 0; i < b_->size(); ++i) for(const Vec3 &v : b_->at(i).v) {lo = lo.cwiseMin(v); hi = hi.cwiseMax(v);}
    first_ = M_PI*(hi - lo).cwiseInverse().norm();
    const int n = b_->size();
    Eigen::MatrixXcd A(n, n);
    parallel_for(n, [&](int i)
    {
        const face &x = b_->at(i);
        const cd a = weight(i);
        std::vector<cd> row(n, 0.0);
        cd D[3], H[3], c[3];
        for(int j = 0; j < n; ++j)
        {
            layer(x.c, x.n, b_->at(j), k_, i == j, D, H);
            for(int l = 0; l < 3; ++l) c[l] = -D[l] - a*H[l];
            if(b_->surface())
            {
                layer(below(x.c), below(x.n), b_->at(j), k_, false, D, H);
                for(int l = 0; l < 3; ++l) c[l] += D[l] + a*H[l];
            }
            for(const scatter_body::neighbour &m : b_->around(j))
            {
                const cd g = m.w[0]*c[1] + m.w[1]*c[2];
                row[m.i < 0 ? ~m.i : m.i] += m.i < 0 ? -g : g;
                c[0] -= g;
            }
            row[j] += c[0];
        }
        row[i] += 0.5;
        for(int j = 0; j < n; ++j) A(i, j) = row[j];
    });
    lu_.compute(A);
}

sound_vector sound_scatter::on_body(const sound_vector &p, const sound_vector &slope) const
{
    sound_vector b = p;
    for(int i = 0; i < b_->size(); ++i) b(i) += weight(i)*slope(i);
    return lu_.solve(b);
}

std::complex<double> sound_scatter::weight(int i) const {return -0.5*I*std::sqrt(b_->at(i).area)*std::min(1.0, std::pow(k_/first_, 4));}

std::vector<std::complex<double>> sound_scatter::at(const sound_harmonics &s, int h, const std::vector<Vec3> &x) const
{
    const int n = b_->size(), m = (int)x.size();
    if(std::fabs(s.wave_number(h) - k_) > 1e-9*k_ || s.pressure(h).size() != n) throw std::runtime_error("sound_scatter: sources with another frequency or on another body");
    Eigen::MatrixXcd u(n, m);
    // a point source with p = G at the observer
    parallel_for(m, [&](int o)
    {
        for(int i = 0; i < n; ++i)
        {
            u(i, o) = 0.0;
            for(int image = 0; image < (b_->surface() ? 2 : 1); ++image)
            {
                const Vec3 R = b_->at(i).c - (image ? below(x[o]) : x[o]);
                const double r = R.norm();
                const cd G = (image ? -1.0 : 1.0)*std::polar(1.0/(4.0*M_PI*r), -k_*r);
                u(i, o) += G*(1.0 - weight(i)*cd(1.0, k_*r)*R.dot(b_->at(i).n)/(r*r));
            }
        }
    });
    u = lu_.solve(u).eval();
    const sound_vector d = s.slope(h), a = s.moment(h, 0), b = s.moment(h, 1);
    std::vector<cd> p(m, 0.0);
    for(int o = 0; o < m; ++o)
        for(int j = 0; j < n; ++j)
        {
            cd c = u(j, o)*d(j);
            for(const scatter_body::neighbour &q : b_->around(j)) c += (q.i < 0 ? -u(~q.i, o) : u(q.i, o))*(q.w[0]*a(j) + q.w[1]*b(j)) - u(j, o)*(q.w[0]*a(j) + q.w[1]*b(j));
            p[o] += b_->at(j).area*c;
        }
    return p;
}

}
