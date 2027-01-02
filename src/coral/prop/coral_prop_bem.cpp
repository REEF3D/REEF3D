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

#include"coral/prop/coral_prop_bem.h"
#include"coral/core/coral_parallel.h"
#include"coral/prop/coral_prop_vapour.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>
#include<string>

namespace coral
{

using cd = std::complex<double>;

void prop_panel::set(const Vec3 &q0, const Vec3 &q1, const Vec3 &q2, const Vec3 &q3, const Vec3 *mid)
{
    q[0] = q0; q[1] = q1; q[2] = q2; q[3] = q3;
    c = mid ? *mid : Vec3(0.25*(q0 + q1 + q2 + q3));
    a = 0.5*(q2 - q0).cross(q3 - q1);
    S = a.norm();
    n = S > 0.0 ? Vec3(a/S) : Vec3::UnitX();
    size = std::sqrt(std::max((q2 - q0).squaredNorm(), (q3 - q1).squaredNorm()));
    const double s0 = 0.5*(q1 - q0).cross(q2 - q0).dot(n), s1 = 0.5*(q2 - q0).cross(q3 - q0).dot(n);
    m = S > 0.0 ? Vec3((s0*(q0 + q1 + q2) + s1*(q0 + q2 + q3))/(3.0*(s0 + s1))) : c;
}

void prop_panel::potential(const Vec3 &P, double &s, double &d, bool own) const
{
    const double x = P(0) - c(0), y = P(1) - c(1), z = P(2) - c(2), r2 = x*x + y*y + z*z;
    double R[4][3], r[4];
    for(int k = 0; k < 4; ++k)
    {
        for(int i = 0; i < 3; ++i) R[k][i] = q[k](i) - P(i);
        r[k] = std::sqrt(R[k][0]*R[k][0] + R[k][1]*R[k][1] + R[k][2]*R[k][2]);
    }
    s = 0.0;
    // the sources lie on the flat panel through the centroid
    const double h = (P(0) - m(0))*n(0) + (P(1) - m(1))*n(1) + (P(2) - m(2))*n(2);
    for(int k = 0; k < 4; ++k)
    {
        const int l = (k + 1)%4;
        const double e[3] = {R[l][0] - R[k][0], R[l][1] - R[k][1], R[l][2] - R[k][2]}, len = std::sqrt(e[0]*e[0] + e[1]*e[1] + e[2]*e[2]);
        if(!(len > 1e-12*size)) continue;
        // outward normal in the plane e x n
        const double p = (R[k][0]*(e[1]*n(2) - e[2]*n(1)) + R[k][1]*(e[2]*n(0) - e[0]*n(2)) + R[k][2]*(e[0]*n(1) - e[1]*n(0)))/len;
        const double q1 = r[k] + r[l];
        if(q1 - len > 1e-14*q1) s += p*std::log((q1 + len)/(q1 - len));
    }
    d = 0.0;
    if(own) {s -= 2.0*M_PI*std::fabs(h); return;}       // the point lies a little above the flat panel
    // the solid angles of the four triangles (centre, k, k+1): the argument of a product of complex numbers
    const double Rc[3] = {-x, -y, -z}, rc = std::sqrt(r2);
    double re = 1.0, im = 0.0;
    for(int k = 0; k < 4; ++k)
    {
        const int l = (k + 1)%4;
        const double *A = R[k], *B = R[l];
        const double num = Rc[0]*(A[1]*B[2] - A[2]*B[1]) + Rc[1]*(A[2]*B[0] - A[0]*B[2]) + Rc[2]*(A[0]*B[1] - A[1]*B[0]);
        const double ab = A[0]*B[0] + A[1]*B[1] + A[2]*B[2], ca = Rc[0]*A[0] + Rc[1]*A[1] + Rc[2]*A[2], cb = Rc[0]*B[0] + Rc[1]*B[1] + Rc[2]*B[2];
        const double den = rc*r[k]*r[l] + ca*r[l] + cb*r[k] + ab*rc;
        const double m = 1.0/(std::fabs(num) + std::fabs(den) + 1e-300), t = (re*den - im*num)*m;
        im = (re*num + im*den)*m;
        re = t;
    }
    d = -2.0*std::atan2(im, re);
    s -= h*d;
}

void prop_panel::gradient(const Vec3 &P, Vec3 &gs, Vec3 &gd, double core) const
{
    // exact at any distance, as the potential: a formula for distant panels makes steps where a point turns past its limit
    double s, d;
    potential(P, s, d);
    gs = -d*n;
    gd.setZero();
    for(int k = 0; k < 4; ++k)
    {
        const Vec3 A = P - q[k], B = P - q[(k + 1)%4], e = q[(k + 1)%4] - q[k];
        const double ra = A.norm(), rb = B.norm(), len = e.norm();
        if(!(len > 1e-12*size)) continue;
        const double q1 = ra + rb;
        if(q1 - len > 1e-14*q1) gs -= e.cross(n)/len*std::log((q1 + len)/(q1 - len));
        const Vec3 X = A.cross(B);
        const double den = ra*rb*(ra*rb + A.dot(B));
        if(den > 1e-28*len*len*len*len)
        {
            // from the edge, not from its line: distant edges in line with P count in full
            const double at = A.dot(e), h2 = at < 0.0 ? ra*ra : at > len*len ? rb*rb : X.squaredNorm()/(len*len);
            gd -= X*q1/den*(h2 < 40.0*core*core ? -std::expm1(-h2/(core*core)) : 1.0);
        }
    }
}

namespace
{
    void panels_of(const prop_grid &g, std::vector<prop_panel> &p)
    {
        for(int i = 0; i < g.ni; ++i)
            for(int j = 0; j < g.nj; ++j)
            {
                p.emplace_back();
                p.back().set(g.at(i, j), g.at(i + 1, j), g.at(i + 1, j + 1), g.at(i, j + 1), g.m.empty() ? nullptr : &g.m[(size_t)i*g.nj + j]);
            }
    }

    // rows in blocks on the threads
    void by_rows(int n, const std::function<void(int)> &f)
    {
        const int b = 16, m = (n + b - 1)/b;
        parallel_for(m, [&](int k) {for(int i = k*b; i < std::min(n, (k + 1)*b); ++i) f(i);});
    }

    // weights of the derivative at point m of three at the lengths s
    void quadratic(const double *s, int m, double *w)
    {
        for(int j = 0; j < 3; ++j)
        {
            const int k = (j + 1)%3, l = (j + 2)%3;
            w[j] = ((s[m] - s[k]) + (s[m] - s[l]))/((s[j] - s[k])*(s[j] - s[l]));
        }
    }
}

namespace
{
    // the shortest way from a to b over the edge e0-e1
    double way(const Vec3 &a, const Vec3 &b, const Vec3 &e0, const Vec3 &e1)
    {
        const Vec3 e = e1 - e0;
        const double l2 = e.squaredNorm();
        if(!(l2 > 0.0)) return (a - e0).norm() + (b - e0).norm();
        const double ta = (a - e0).dot(e)/l2, tb = (b - e0).dot(e)/l2, da = (a - e0 - ta*e).norm(), db = (b - e0 - tb*e).norm();
        const double t = std::min(1.0, std::max(0.0, da + db > 0.0 ? (ta*db + tb*da)/(da + db) : 0.5*(ta + tb)));
        return (a - e0 - t*e).norm() + (b - e0 - t*e).norm();
    }
}

void prop_bem::set_body(const prop_grid &blade, const std::vector<prop_grid> &other, int Z, bool unsteady)
{
    if(Z < 1 || blade.ni < 6 || blade.ni%2 || blade.nj < 3) throw std::runtime_error("prop_bem: at least 1 sector, 6 x 3 panels on the blade");
    Z_ = Z;
    ns_ = blade.nj;
    blade_ = blade;
    other_ = other;
    pan_.clear();
    panels_of(blade, pan_);
    for(const prop_grid &g : other)
    {
        if(g.ni < 3 || g.nj < 3) throw std::runtime_error("prop_bem: grids of at least 3 x 3 panels");
        panels_of(g, pan_);
    }
    rot_.resize(Z);
    for(int k = 0; k < Z; ++k)
    {
        // +2 pi/Z from z towards y
        const double t = 2.0*M_PI*k/Z, c = std::cos(t), s = std::sin(t);
        rot_[k]<<1.0, 0.0, 0.0, 0.0, c, s, 0.0, -s, c;
    }
    const int N = panels();
    std::vector<MatX> A(Z, MatX(N, N)), S(Z, MatX(N, N));
    VecX own = VecX::Constant(N, 4.0*M_PI);
    by_rows(N, [&](int i)
    {
        for(int k = 0; k < Z_; ++k)
        {
            const Vec3 P = rot_[k].transpose()*pan_[i].c;
            for(int j = 0; j < N; ++j)
            {
                double s, d;
                pan_[j].potential(P, s, d, k == 0 && i == j);
                S[k](i, j) = s;
                A[k](i, j) = -d;
                own(i) += d;
            }
        }
    });
    for(int i = 0; i < N; ++i)
    {
        // 2 pi on a smooth surface; far from it: the surface is not closed or turned inside out
        if(!(own(i) > 0.2*M_PI && own(i) < 3.8*M_PI)) throw std::runtime_error("prop_bem: the surface is not closed (solid angle " + std::to_string(own(i)) + " at panel " + std::to_string(i) + ")");
        A[0](i, i) = own(i);
    }

    lur_.clear();
    luc_.clear();
    MatX R = A[0];
    for(int k = 1; k < Z; ++k) R += A[k];
    lur_.emplace_back(R);
    S0_ = S[0];
    for(int k = 1; k < Z; ++k) S0_ += S[k];
    if(unsteady)
    {
        for(int q = 1; q <= Z/2; ++q)
        {
            if(2*q == Z)
            {
                R = A[0];
                for(int k = 1; k < Z; ++k) R += (k%2 ? -1.0 : 1.0)*A[k];
                lur_.emplace_back(R);
                continue;
            }
            Eigen::MatrixXcd C = A[0].cast<cd>();
            for(int k = 1; k < Z; ++k) C += std::polar(1.0, 2.0*M_PI*q*k/Z)*A[k].cast<cd>();
            luc_.emplace_back(C);
        }
        S_.assign(S.begin(), S.end());
    }
    else S_.clear();
    gradients();
    trailing_edge_law();
    jump_.resize(0, 0);
    time_ = false;
}

void prop_bem::gradients()
{
    grad_.resize(panels());
    int first = 0;
    auto grid = [&](const prop_grid &g)
    {
        for(int i = 0; i < g.ni; ++i)
            for(int j = 0; j < g.nj; ++j)
            {
                stencil &t = grad_[first + i*g.nj + j];
                const int i0 = std::min(g.ni - 3, std::max(0, i - 1)), j0 = std::min(g.nj - 3, std::max(0, j - 1));
                Vec3 a[3], b[3];
                double wa[3], wb[3], la[3] = {}, lb[3] = {};
                for(int k = 0; k < 3; ++k)
                {
                    t.k[k] = first + (i0 + k)*g.nj + j;
                    t.k[3 + k] = first + i*g.nj + j0 + k;
                    a[k] = pan_[t.k[k]].c;
                    b[k] = pan_[t.k[3 + k]].c;
                    // lengths along the surface: over the common edge, not straight through the body
                    if(k == 0) continue;
                    la[k] = la[k - 1] + way(a[k - 1], a[k], g.at(i0 + k, j), g.at(i0 + k, j + 1));
                    lb[k] = lb[k - 1] + way(b[k - 1], b[k], g.at(i, j0 + k), g.at(i + 1, j0 + k));
                }
                quadratic(la, i - i0, wa);
                quadratic(lb, j - j0, wb);
                const Vec3 ta = (wa[0]*a[0] + wa[1]*a[1] + wa[2]*a[2]).normalized(), tb = (wb[0]*b[0] + wb[1]*b[1] + wb[2]*b[2]).normalized(), m = ta.cross(tb);
                // grad phi = phi_a (tb x m)/m^2 + phi_b (m x ta)/m^2, in the plane of ta and tb; without its part along n
                const double m2 = m.squaredNorm();
                const Vec3 &n = pan_[first + i*g.nj + j].n;
                Vec3 ga = tb.cross(m)/m2, gb = m.cross(ta)/m2;
                ga -= n*n.dot(ga);
                gb -= n*n.dot(gb);
                for(int k = 0; k < 3; ++k) {t.w[k] = wa[k]*ga; t.w[3 + k] = wb[k]*gb; t.b[k] = wb[k];}
                t.ta = ta;
                t.tb = tb;
                t.ds = i > 0 ? way(pan_[first + (i - 1)*g.nj + j].c, pan_[first + i*g.nj + j].c, g.at(i, j), g.at(i, j + 1)) : 0.0;
            }
        first += g.panels();
    };
    grid(blade_);
    for(const prop_grid &g : other_) grid(g);
}

// The flow near the edge of a wedge with the water over the angle g = 2 pi - (angle of the edge): phi = sum a_n s^(n pi/g) on both sides at the distance s, with the other sign
// on one of them for odd n. n = 1 is the flow around the edge, which must not be (its pressure is without limit at the edge), n = 2 the flow along both sides, n = 3 the first
// with a difference of the speeds. So the difference of the pressures without flow around the edge goes like the product of the speeds of n = 2 and 3, and two distances tell
// whether there is some. The speeds as the stencils of grad_ see them: these quadratics are not exact for such powers.
void prop_bem::trailing_edge_law()
{
    law_.assign(ns_, 0.0);
    const int last = blade_.ni - 1;
    for(int s = 0; s < ns_; ++s)
    {
        // between the normals of the last panels: pi for a thin edge. An edge of more than 60 degrees is none
        const double c = pan_[(size_t)last*ns_ + s].n.dot(pan_[s].n), p = M_PI/(2.0*M_PI - std::min(M_PI/3.0, M_PI - std::acos(std::min(1.0, std::max(-1.0, c)))));
        double u[2] = {1.0, 1.0};
        for(int side = 0; side < 2; ++side)
        {
            double l[3];
            for(int k = 0; k < 3; ++k)
            {
                const int i = side ? last - k : k, e = side ? i + 1 : i;            // e: the line towards the trailing edge
                const Vec3 &a = blade_.at(e, s), &b = blade_.at(e, s + 1);
                l[k] = k ? l[k - 1] + way(pan_[(size_t)(side ? i + 1 : i - 1)*ns_ + s].c, pan_[(size_t)i*ns_ + s].c, a, b) : (pan_[(size_t)i*ns_ + s].c - 0.5*(a + b)).norm();
            }
            for(int k = 0; k < 2; ++k)
            {
                double w[3], u2 = 0.0, u3 = 0.0;
                quadratic(l, k, w);
                for(int m = 0; m < 3; ++m) {u2 += w[m]*std::pow(l[m], 2.0*p); u3 += w[m]*std::pow(l[m], 3.0*p);}
                u[k] *= u2*u3;
            }
        }
        law_[s] = std::sqrt(u[0]/u[1]);                     // the mean of both sides
    }
}

void prop_bem::set_wake(const prop_wake &w, bool unsteady)
{
    if(w.near.nj != ns_ || (w.far.ni > 0 && w.far.nj != ns_)) throw std::runtime_error("prop_bem: the strips of the wake are not those of the blade");
    wn_.clear();
    wf_.clear();
    more_.clear();
    mix_.clear();
    near_ = w.near;
    panels_of(w.near, wn_);
    if(w.far.ni > 0) panels_of(w.far, wf_);
    nr_ = w.near.ni;
    if(nr_ < 2) throw std::runtime_error("prop_bem: a wake of at least two rows");
    // the first row in parts, from half the length of the panels at the trailing edge on, each 1.4 times the last
    w1_.clear();
    x1_.clear();
    s1_.clear();
    for(int s = 0; s < ns_; ++s)
    {
        const Vec3 a = w.near.at(0, s), b = w.near.at(1, s), c = w.near.at(1, s + 1), d = w.near.at(0, s + 1);
        const double len = 0.5*((b - a).norm() + (c - d).norm()), h = 0.25*((blade_.at(1, s) - a).norm() + (blade_.at(1, s + 1) - d).norm())/len;
        std::vector<double> x(1, 0.0);
        for(double q = std::max(1e-4, h); x.back() + 1.4*q < 1.0; q *= 1.4) x.push_back(x.back() + q);
        x.push_back(1.0);
        for(size_t i = 0; i + 1 < x.size(); ++i)
        {
            const double u = x[i], v = x[i + 1];
            w1_.emplace_back();
            w1_.back().set(a + u*(b - a), a + v*(b - a), d + v*(c - d), d + u*(c - d));
            x1_.push_back(0.5*(u + v));
            s1_.push_back(s);
        }
    }
    std::vector<MatX> W1(unsteady ? Z_ : 0);                    // of the present jump
    for(MatX &q : W1) q.setZero(panels(), ns_);
    const int N = panels();
    Ws_ = MatX::Zero(N, ns_);
    W_.assign(unsteady ? Z_ : 0, matrix_rows());
    Wf_.assign(unsteady ? Z_ : 0, matrix_rows());
    for(auto &q : W_) q.resize(N, nr_*ns_);
    for(auto &q : Wf_) q.setZero(N, ns_);
    by_rows(N, [&](int i)
    {
        double s, d;
        for(int k = 0; k < Z_; ++k)
        {
            const Vec3 P = rot_[k].transpose()*pan_[i].c;
            if(unsteady) W_[k].row(i).head(ns_).setZero();
            for(size_t j = 0; j < w1_.size(); ++j)
            {
                w1_[j].potential(P, s, d);
                Ws_(i, s1_[j]) += d;
                if(!unsteady) continue;
                W1[k](i, s1_[j]) += (1.0 - x1_[j])*d;
                W_[k](i, s1_[j]) += x1_[j]*d;
            }
            for(size_t j = (size_t)ns_; j < wn_.size(); ++j)
            {
                wn_[j].potential(P, s, d);
                Ws_(i, (int)j%ns_) += d;
                if(unsteady) W_[k](i, (int)j) = d;
            }
            for(size_t j = 0; j < wf_.size(); ++j)
            {
                wf_[j].potential(P, s, d);
                Ws_(i, (int)j%ns_) += d;
                if(unsteady) Wf_[k](i, (int)j%ns_) += d;
            }
        }
    });
    Gs_.assign(1, lur_[0].solve(Ws_));
    Gu_.clear();
    if(unsteady)
    {
        // the response in sector k to the jump in sector 0
        Gu_.assign(Z_, MatX(N, ns_));
        for(int s = 0; s < ns_; ++s)
        {
            MatX b(N, Z_);
            for(int k = 0; k < Z_; ++k) b.col(k) = W1[(Z_ - k)%Z_].col(s);
            const MatX x = solve(b);
            for(int k = 0; k < Z_; ++k) Gu_[k].col(s) = x.col(k);
        }
    }
    time_ = false;
}

void prop_bem::add_wake(const prop_wake &w)
{
    if(W_.empty() || w.near.ni != nr_) throw std::runtime_error("prop_bem: another wake in time needs as many rows as the first one");
    wake_shape a;
    auto change = [&]()
    {
        std::swap(near_, a.near);
        wn_.swap(a.wn); wf_.swap(a.wf); w1_.swap(a.w1);
        x1_.swap(a.x1); s1_.swap(a.s1);
        W_.swap(a.W); Wf_.swap(a.Wf);
        Ws_.swap(a.Ws);
        Gs_.swap(a.Gs); Gu_.swap(a.Gu);
    };
    std::vector<wake_shape> m;
    m.swap(more_);
    const bool t = time_;
    change();
    set_wake(w, true);
    change();
    time_ = t;
    // the rest of it is not asked for
    a.near = prop_grid();
    a.wn.clear(); a.wf.clear(); a.w1.clear();
    a.Ws.resize(0, 0);
    a.Gs.clear();
    m.push_back(std::move(a));
    more_.swap(m);
}

void prop_bem::mix(const std::vector<double> &w)
{
    if(w.size() != more_.size() + 1) throw std::runtime_error("prop_bem: a weight for every shape of the wake");
    mix_.clear();
    if(w[0] == 1.0 && std::all_of(w.begin() + 1, w.end(), [](double q) {return q == 0.0;})) return;
    mix_ = w;
    Gm_.resize(Gu_.size());
    for(size_t d = 0; d < Gu_.size(); ++d)
    {
        Gm_[d] = w[0]*Gu_[d];
        for(size_t k = 0; k < more_.size(); ++k) if(w[k + 1] != 0.0) Gm_[d] += w[k + 1]*more_[k].Gu[d];
    }
}

MatX prop_bem::solve(const MatX &b) const
{
    // sum_m A[(m - k)] x_m = b_k;  x_k = sum_q X_q exp(2 pi i q k/Z)
    const int N = panels();
    MatX x = MatX::Zero(N, Z_);
    std::vector<MatX> part(Z_/2 + 1);
    parallel_for(Z_/2 + 1, [&](int q)
    {
        MatX &y = part[q];
        y.setZero(N, Z_);
        if(q == 0 || 2*q == Z_)
        {
            VecX c = VecX::Zero(N);
            for(int k = 0; k < Z_; ++k) c += (q && k%2 ? -1.0 : 1.0)/Z_*b.col(k);
            const VecX X = lur_[q ? 1 : 0].solve(c);
            for(int k = 0; k < Z_; ++k) y.col(k) = (q && k%2 ? -1.0 : 1.0)*X;
            return;
        }
        Eigen::VectorXcd c = Eigen::VectorXcd::Zero(N);
        for(int k = 0; k < Z_; ++k) c += std::polar(1.0/Z_, -2.0*M_PI*q*k/Z_)*b.col(k).cast<cd>();
        const Eigen::VectorXcd X = luc_[q - 1].solve(c);
        for(int k = 0; k < Z_; ++k) y.col(k) = 2.0*(std::polar(1.0, 2.0*M_PI*q*k/Z_)*X).real();
    });
    for(const MatX &y : part) x += y;
    return x;
}

// velocities and pressures from phi_
void prop_bem::surface(const std::vector<std::vector<Vec3>> &Vin, double cdt, const MatX &old, int nsec)
{
    const int N = panels();
    p_.resize(N, Z_);
    v_.resize((size_t)N*Z_);
    for(int k = 0; k < Z_; ++k)
        for(int i = 0; i < N; ++i)
        {
            const int s = k < nsec ? k : 0;
            const stencil &t = grad_[i];
            const Vec3 &V = Vin[s][i], &n = pan_[i].n;
            Vec3 g = V - n*n.dot(V);
            for(int m = 0; m < 6; ++m) g += t.w[m]*phi_(t.k[m], s);
            if(q_.size()) g += q_(i, s)*n;
            v_[(size_t)k*N + i] = g;
            p_(i, k) = 0.5*(V.squaredNorm() - g.squaredNorm()) - (cdt > 0.0 ? cdt*phi_(i, s) - old(i, s) : 0.0);
        }
}

// jump_ such that phi = base + sum G jump has no difference of pressure at the trailing edges; cdt phi - old: its time derivative
double prop_bem::kutta(const std::vector<std::vector<Vec3>> &Vin, const MatX &base, const std::vector<MatX> &G, bool pressure, double cdt, const MatX &old, int nsec)
{
    const int up = blade_.ni - 1, n = ns_*nsec;
    // G[k]: response in sector k to a jump in sector 0
    auto resp = [&](int i, int k, int s, int m) {return G[nsec == 1 ? 0 : (k - m + Z_)%Z_](i, s);};
    auto update = [&]()
    {
        phi_ = base;
        for(int k = 0; k < nsec; ++k)
            for(int m = 0; m < nsec; ++m) phi_.col(k).noalias() += G[nsec == 1 ? 0 : (k - m + Z_)%Z_]*jump_.col(m);
    };
    VecX r(n);
    MatX J(n, n);
    if(jump_.rows() != ns_ || jump_.cols() != nsec || !pressure)
    {
        jump_.setZero(ns_, nsec);
        for(int k = 0; k < nsec; ++k)
            for(int s = 0; s < ns_; ++s)
            {
                const int iu = up*ns_ + s, il = s;
                r(k*ns_ + s) = base(iu, k) - base(il, k);
                for(int m = 0; m < nsec; ++m)
                    for(int q = 0; q < ns_; ++q) J(k*ns_ + s, m*ns_ + q) = (k == m && s == q ? 1.0 : 0.0) - resp(iu, k, q, m) + resp(il, k, q, m);
            }
        const VecX x = J.partialPivLu().solve(r);
        for(int k = 0; k < nsec; ++k) jump_.col(k) = x.segment(k*ns_, ns_);
    }
    double res = 0.0;
    newton_ = 0;
    for(int it = 0; it < 40; ++it)
    {
        update();
        res = 0.0;
        for(int k = 0; k < nsec; ++k)
            for(int s = 0; s < ns_; ++s)
            {
                const int row = k*ns_ + s;
                double pr[2], ref = 0.0, before[2] = {0.0, 0.0};
                J.row(row).setZero();
                if(s >= ns_ - tip_)
                {
                    const int iu = up*ns_ + s;
                    r(row) = phi_(iu, k) - phi_(s, k) - jump_(s, k);
                    for(int m = 0; m < nsec; ++m)
                        for(int q = 0; q < ns_; ++q) J(row, m*ns_ + q) = (k == m && s == q ? 1.0 : 0.0) - resp(iu, k, q, m) + resp(s, k, q, m);
                    continue;
                }
                for(int a = 0; a < (edge_ ? 4 : 2); ++a)
                {
                    // the last panels; with edge_ also those before, with the weight that leaves no difference at the edge
                    const int side = a%2, i = a/2 ? (side ? (up - 1)*ns_ + s : ns_ + s) : side ? up*ns_ + s : s;
                    const double sg = a/2 ? (side ? -law_[s] : law_[s]) : side ? 1.0 : -1.0;
                    const stencil &t = grad_[i];
                    const Vec3 &V = Vin[k][i], &nn = pan_[i].n;
                    Vec3 g = V - nn*nn.dot(V);
                    for(int m = 0; m < 6; ++m) g += t.w[m]*phi_(t.k[m], k);
                    if(q_.size()) g += q_(i, k)*nn;
                    (a/2 ? before : pr)[side] = 0.5*(V.squaredNorm() - g.squaredNorm()) - (cdt > 0.0 ? cdt*phi_(i, k) - old(i, k) : 0.0);
                    ref = std::max(ref, 0.5*V.squaredNorm());
                    for(int m = 0; m < nsec; ++m)
                        for(int q = 0; q < ns_; ++q)
                        {
                            double e = -cdt*resp(i, k, q, m);
                            for(int l = 0; l < 6; ++l) e -= g.dot(t.w[l])*resp(t.k[l], k, q, m);
                            J(row, m*ns_ + q) += sg*e;
                        }
                }
                r(row) = -(pr[1] - pr[0]);
                if(edge_) r(row) += law_[s]*(before[1] - before[0]);
                res = std::max(res, std::fabs(r(row))/ref);
            }
        if(!pressure || res < 1e-12) break;
        VecX x = J.partialPivLu().solve(r);
        // no more than the largest jump at once
        const double big = jump_.cwiseAbs().maxCoeff(), st = x.cwiseAbs().maxCoeff();
        if(big > 0.0 && st > big) x *= big/st;
        for(int k = 0; k < nsec; ++k) jump_.col(k) += x.segment(k*ns_, ns_);
        ++newton_;
        if(st < 1e-13*big) {update(); break;}
    }
    return res;
}

double prop_bem::steady(const std::vector<Vec3> &Vin, bool pressure, const MatX &flux)
{
    const int N = panels();
    if((int)Vin.size() != N) throw std::runtime_error("prop_bem: one inflow velocity per panel");
    if(Gs_.empty()) throw std::runtime_error("prop_bem: no wake");
    q_.resize(0, 0);
    sig_.resize(N, Z_);
    for(int i = 0; i < N; ++i) sig_.row(i).setConstant(-(flux.size() ? flux(i, 0)/pan_[i].S : Vin[i].dot(pan_[i].n)));
    const MatX base = lur_[0].solve(-S0_*sig_.col(0));
    const std::vector<std::vector<Vec3>> V(1, Vin);
    if(jump_.cols() != 1) jump_.resize(0, 0);
    kutta(V, base, Gs_, false, 0.0, MatX(), 1);
    const double res = kutta(V, base, Gs_, pressure, 0.0, MatX(), 1);
    phi_ = MatX(phi_.col(0)*Eigen::RowVectorXd::Ones(Z_));
    jump_ = MatX(jump_.col(0)*Eigen::RowVectorXd::Ones(Z_));
    surface(V, 0.0, MatX(), 1);
    mu_.resize((nr_ + 1)*ns_, Z_);
    for(int r = 0; r <= nr_; ++r) mu_.middleRows(r*ns_, ns_) = jump_;
    mu1_ = jump_;
    time_ = false;
    return res;
}

void prop_bem::start(double dt, int period, bool rest)
{
    if(W_.empty() || S_.empty() || (Z_ > 1 && lur_.size() + luc_.size() < (size_t)Z_/2 + 1)) throw std::runtime_error("prop_bem: body and wake were not set for unsteady flow");
    const int N = panels();
    if(rest) {phi_ = sig_ = MatX::Zero(N, Z_); jump_ = MatX::Zero(ns_, Z_);}
    if(jump_.cols() != Z_ || jump_.rows() != ns_) throw std::runtime_error("prop_bem: start after a steady solution or from rest");
    dt_ = dt;
    period_ = std::max(1, std::min(period, nr_));
    hist_.assign(nr_ + 1, jump_);
    phi1_ = phi2_ = phi_;
    nstep_ = 0;
    time_ = true;
}

// all but the present jump
void prop_bem::wake_strength(MatX &mu) const
{
    mu.resize((nr_ + 1)*ns_, Z_);
    mu.topRows(ns_) = hist_[0];
    for(int r = 1; r < nr_; ++r) mu.middleRows(r*ns_, ns_) = 0.5*(hist_[r - 1] + hist_[r]);
    MatX m = MatX::Zero(ns_, Z_);
    for(int r = 0; r < period_; ++r) m += hist_[nr_ - 1 - r]/period_;
    mu.bottomRows(ns_) = m;
}

MatX prop_bem::begin(const std::vector<std::vector<Vec3>> &Vin, const MatX &flux, double &cdt, MatX &old)
{
    if(!time_) throw std::runtime_error("prop_bem: step without start");
    const int N = panels();
    sig_.resize(N, Z_);
    for(int k = 0; k < Z_; ++k)
        for(int i = 0; i < N; ++i) sig_(i, k) = -(flux.size() ? flux(i, k)/pan_[i].S : Vin[k][i].dot(pan_[i].n));
    wake_strength(mu_);
    // sector m as seen from k is the shift m - k
    MatX b(N, Z_);
    std::vector<MatX> sp(Z_, MatX(N, Z_)), mp(Z_, MatX(nr_*ns_, Z_)), fp(Z_, MatX(ns_, Z_));
    for(int d = 0; d < Z_; ++d)
        for(int k = 0; k < Z_; ++k)
        {
            sp[d].col(k) = sig_.col((k + d)%Z_);
            mp[d].col(k) = mu_.col((k + d)%Z_).head(nr_*ns_);
            fp[d].col(k) = mu_.col((k + d)%Z_).tail(ns_);
        }
    by_rows(N, [&](int i)
    {
        for(int k = 0; k < Z_; ++k) b(i, k) = 0.0;
        for(int d = 0; d < Z_; ++d)
            for(int k = 0; k < Z_; ++k)
            {
                if(mix_.empty()) {b(i, k) += W_[d].row(i).dot(mp[d].col(k)) + Wf_[d].row(i).dot(fp[d].col(k)) - S_[d].row(i).dot(sp[d].col(k)); continue;}
                double a = 0.0;
                for(size_t q = 0; q < mix_.size(); ++q)
                    if(mix_[q] != 0.0) a += mix_[q]*((q ? more_[q - 1].W[d] : W_[d]).row(i).dot(mp[d].col(k)) + (q ? more_[q - 1].Wf[d] : Wf_[d]).row(i).dot(fp[d].col(k)));
                b(i, k) += a - S_[d].row(i).dot(sp[d].col(k));
            }
    });
    // dphi/dt: three levels, two in the first step
    cdt = (nstep_ ? 1.5 : 1.0)/dt_;
    old = nstep_ ? MatX((2.0*phi1_ - 0.5*phi2_)/dt_) : MatX(phi1_/dt_);
    return solve(b);
}

void prop_bem::finish()
{
    for(int r = nr_; r > 0; --r) hist_[r].swap(hist_[r - 1]);
    hist_[0] = jump_;
    mu1_ = jump_;
    phi2_ = phi1_;
    phi1_ = phi_;
    ++nstep_;
}

double prop_bem::step(const std::vector<std::vector<Vec3>> &Vin, const MatX &flux, const source_function &sources)
{
    const int N = panels();
    double cdt;
    MatX old;
    const MatX base0 = begin(Vin, flux, cdt, old);
    double res = 0.0;
    repeat_ = 0;
    if(!sources)
    {
        q_.resize(0, 0);
        res = kutta(Vin, base0, answer(), true, cdt, old, Z_);
        surface(Vin, cdt, old, Z_);
    }
    else
    {
        const MatX sig0 = sig_;
        double ref = 0.0;
        for(const std::vector<Vec3> &x : Vin) for(const Vec3 &u : x) ref = std::max(ref, u.norm());
        // V0 from the potential without that of the sources; at first with the circulation of the last step
        std::vector<Vec3> V0((size_t)N*Z_);
        auto along = [&](const MatX &phi)
        {
            for(int k = 0; k < Z_; ++k)
                for(int i = 0; i < N; ++i)
                {
                    const Vec3 &V = Vin[k][i], &n = pan_[i].n;
                    Vec3 g = V - n*n.dot(V);
                    for(int m = 0; m < 6; ++m) g += grad_[i].w[m]*phi(grad_[i].k[m], k);
                    V0[(size_t)k*N + i] = g;
                }
        };
        MatX phi = base0, q(N, Z_);
        for(int k = 0; k < Z_; ++k) for(int m = 0; m < Z_; ++m) phi.col(k).noalias() += answer()[(k - m + Z_)%Z_]*jump_.col(m);
        for(;; ++repeat_)
        {
            along(phi);
            q.setZero();
            sources(V0, q);
            if(repeat_ && (q - q_).cwiseAbs().maxCoeff() < 1e-10*ref) break;
            if(repeat_ == 30 || !q.allFinite()) throw std::runtime_error("prop_bem: no solution for the sources on the body");
            q_ = q;
            sig_ = sig0 + q_;
            int i0 = N, i1 = 0;                         // the panels with sources
            for(int i = 0; i < N; ++i) if(q_.row(i).cwiseAbs().maxCoeff() > 0.0) {i0 = std::min(i0, i); i1 = i + 1;}
            MatX c = MatX::Zero(N, Z_);
            if(i1 > i0)
            {
                by_rows(N, [&](int i)
                {
                    for(int d = 0; d < Z_; ++d)
                        for(int k = 0; k < Z_; ++k) c(i, k) -= S_[d].row(i).segment(i0, i1 - i0).dot(q_.col((k + d)%Z_).segment(i0, i1 - i0));
                });
                c = solve(c);
            }
            res = kutta(Vin, base0 + c, answer(), true, cdt, old, Z_);
            phi = phi_ - c;
        }
        surface(Vin, cdt, old, Z_);
    }
    finish();
    return res;
}

double prop_bem::step(const std::vector<std::vector<Vec3>> &Vin, const MatX &flux, prop_vapour &cavity)
{
    double cdt;
    MatX old;
    if(edge_) throw std::runtime_error("prop_bem: equal pressure at the edge itself is not there for a cavity that follows from the pressure");
    const MatX base0 = begin(Vin, flux, cdt, old);
    cavity.dt_ = dt_;
    if(!more_.empty()) cavity.answer(answer());
    cavity.solve(*this, Vin, base0, cdt, old);
    q_.setZero(panels(), Z_);
    for(int c = 0; c < cavity.cells(); ++c) q_.row(cavity.panel(c)) = cavity.q_.row(c);
    sig_ += q_;
    surface(Vin, cdt, old, Z_);
    repeat_ = cavity.steps_;
    finish();
    return cavity.res_;
}

void prop_bem::strengths(MatX &q) const
{
    const int N = panels();
    q.resize(strengths(), Z_);
    q.topRows(N) = phi_;
    q.middleRows(N, N) = sig_;
    q.middleRows(2*N, ns_) = mu1_;
    q.bottomRows((nr_ + 1)*ns_) = mu_;
}

void prop_bem::influence(const Vec3 &P, double core, std::vector<double> &phi, std::vector<Vec3> &grad) const
{
    const int N = panels(), m = 2*N + ns_;
    phi.assign(strengths(), 0.0);
    grad.assign(strengths(), Vec3::Zero());
    const double f = 0.25/M_PI;
    double s, d;
    Vec3 gs, gd;
    for(int j = 0; j < N; ++j)
    {
        pan_[j].potential(P, s, d);
        pan_[j].gradient(P, gs, gd);
        phi[j] = f*d;
        phi[N + j] = -f*s;
        grad[j] = f*gd;
        grad[N + j] = -f*gs;
    }
    auto wake = [&](const prop_panel &p) {p.potential(P, s, d); p.gradient(P, gs, gd, core);};
    auto add = [&](int k, double w) {phi[k] += f*w*d; grad[k] += f*w*gd;};
    for(size_t j = 0; j < w1_.size(); ++j)
    {
        wake(w1_[j]);
        add(2*N + s1_[j], 1.0 - x1_[j]);
        add(m + s1_[j], x1_[j]);
    }
    for(size_t j = (size_t)ns_; j < wn_.size(); ++j) {wake(wn_[j]); add(m + (int)j, 1.0);}
    for(size_t j = 0; j < wf_.size(); ++j) {wake(wf_[j]); add(m + nr_*ns_ + (int)j%ns_, 1.0);}
}

double prop_bem::flux() const
{
    double f = 0.0;
    for(int k = 0; k < Z_; ++k) for(int j = 0; j < panels(); ++j) f += (sig_(j, k) - source(j, k))*pan_[j].S;
    return f;
}

void prop_bem::swap(moment &a)
{
    phi_.swap(a.phi); sig_.swap(a.sig); jump_.swap(a.jump); p_.swap(a.p); q_.swap(a.q); phi1_.swap(a.phi1); phi2_.swap(a.phi2); mu_.swap(a.mu); mu1_.swap(a.mu1);
    hist_.swap(a.hist);
    v_.swap(a.v);
    std::swap(repeat_, a.repeat);
    std::swap(nstep_, a.nstep);
    std::swap(newton_, a.newton);
}

void prop_bem::save(state_out &o, bool sources) const
{
    o.d(dt_); o.i(period_); o.i(nstep_);
    for(const MatX *q : {&phi_, &sig_, &jump_, &p_, &phi1_, &phi2_, &mu_, &mu1_}) o.m(*q);
    for(const MatX &q : hist_) o.m(q);
    for(const Vec3 &q : v_) for(int i = 0; i < 3; ++i) o.d(q(i));
    if(sources) o.m(q_);
}

void prop_bem::load(state_in &o, bool sources)
{
    o.d(dt_); o.i(period_); o.i(nstep_);
    for(MatX *q : {&phi_, &sig_, &jump_, &p_, &phi1_, &phi2_, &mu_, &mu1_}) o.m(*q);
    hist_.resize(nr_ + 1);
    for(MatX &q : hist_) o.m(q);
    v_.resize((size_t)panels()*Z_);
    for(Vec3 &q : v_) for(int i = 0; i < 3; ++i) o.d(q(i));
    q_.resize(0, 0);
    if(sources) {o.m(q_); if(q_.size() && (q_.rows() != panels() || q_.cols() != Z_)) o.ok = false;}
    if(phi_.rows() != panels() || phi_.cols() != Z_ || hist_.back().rows() != ns_) o.ok = false;
    time_ = true;
}

MatX prop_bem::faded() const
{
    MatX mu = mu_;
    for(int r = nr_ - period_; r < nr_; ++r) mu.middleRows(r*ns_, ns_) += (r - (nr_ - period_) + 0.5)/period_*(mu_.bottomRows(ns_) - mu_.middleRows(r*ns_, ns_));
    return mu;
}

double prop_bem::potential(const Vec3 &X, const MatX *wake) const
{
    const MatX &mu = wake ? *wake : mu_;
    const int N = panels();
    double f = 0.0;
    for(int k = 0; k < Z_; ++k)
    {
        const Vec3 P = rot_[k].transpose()*X;
        double s, d;
        for(int j = 0; j < N; ++j)
        {
            pan_[j].potential(P, s, d);
            f += d*phi_(j, k) - s*sig_(j, k);
        }
        for(size_t j = 0; j < w1_.size(); ++j)
        {
            w1_[j].potential(P, s, d);
            f += d*((1.0 - x1_[j])*mu1_(s1_[j], k) + x1_[j]*mu(s1_[j], k));
        }
        for(size_t j = (size_t)ns_; j < wn_.size(); ++j) {wn_[j].potential(P, s, d); f += d*mu((int)j, k);}
        for(size_t j = 0; j < wf_.size(); ++j) {wf_[j].potential(P, s, d); f += d*mu(nr_*ns_ + (int)j%ns_, k);}
    }
    return f/(4.0*M_PI);
}

Vec3 prop_bem::gradient(const Vec3 &X, double core, int most, const MatX *wake) const
{
    const MatX &mu = wake ? *wake : mu_;
    const int N = most < 0 ? panels() : std::min(most, panels());
    Vec3 f = Vec3::Zero();
    for(int k = 0; k < Z_; ++k)
    {
        const Vec3 P = rot_[k].transpose()*X;
        Vec3 s, d, g = Vec3::Zero();
        for(int j = 0; j < N; ++j) {pan_[j].gradient(P, s, d); g += d*phi_(j, k) - s*sig_(j, k);}
        for(size_t j = 0; j < w1_.size(); ++j)
        {
            w1_[j].gradient(P, s, d, core);
            g += d*((1.0 - x1_[j])*mu1_(s1_[j], k) + x1_[j]*mu(s1_[j], k));
        }
        for(size_t j = (size_t)ns_; j < wn_.size(); ++j) {wn_[j].gradient(P, s, d, core); g += d*mu((int)j, k);}
        for(size_t j = 0; j < wf_.size(); ++j) {wf_[j].gradient(P, s, d, core); g += d*mu(nr_*ns_ + (int)j%ns_, k);}
        f += rot_[k]*g;
    }
    return f/(4.0*M_PI);
}

}
