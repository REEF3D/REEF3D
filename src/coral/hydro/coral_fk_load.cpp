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

#include"coral/hydro/coral_fk_load.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>
#include<fstream>
#include<sstream>
#include<stdexcept>
#include<string>

namespace coral
{

fk_load::fk_load(const model &m, int body, const std::vector<std::array<Vec3,3>> &tri, std::shared_ptr<const wave_kinematics> w,
                 const fk_settings &s, const std::string &name)
    : name_(name), b_(body), mean_(tri), w_(w), s_(s)
{
    const rigid_body &b = m.body(body);
    x0_ = xm_ = b.x;
    tri_.reserve(tri.size());
    for(const auto &q : tri)
        tri_.push_back({b.to_body(q[0]), b.to_body(q[1]), b.to_body(q[2])});
}

void fk_load::set_modes(const model &m, const std::vector<std::vector<std::array<Vec3,3>>> &modes, int coord0)
{
    nm_ = (int)modes.size();
    c0_ = coord0;
    if(nm_ == 0) return;
    if(c0_ < 0 || c0_ + nm_ > m.ncoord())
        throw std::runtime_error("coral::fk_load: the modes need generalized coordinates of the model (a modal structure)");
    for(const auto &u : modes)
        if(u.size() != mean_.size()) throw std::runtime_error("coral::fk_load: a mode's displacements do not match the triangles");
    R0_ = m.body(b_).R;
    mu_.resize(mean_.size());
    for(size_t k=0; k<mean_.size(); ++k)
        for(int v=0; v<3; ++v)
        {
            mu_[k][v].resize(3, nm_);
            for(int q=0; q<nm_; ++q) mu_[k][v].col(q) = R0_.transpose()*modes[q][k][v];
        }
    // still water on the hull at rest
    Q0_ = VecX::Zero(nm_);
    const bool dyn = s_.dynamic;
    s_.dynamic = false;
    const VecX zero = VecX::Zero(nm_);
    if(s_.hydrostatic) Q0_ = integrate(tri_, &R0_, x0_, x0_, 0.0, false, nullptr, &zero).tail(nm_);
    s_.dynamic = dyn;
}

fk_waterline fk_load::read_waterline(const std::string &file, int stations)
{
    typedef std::complex<double> cplx;
    std::ifstream in(file);
    if(!in) throw std::runtime_error("coral::fk_load: cannot read " + file);
    struct point {double x, len; int side; cplx d;};
    fk_waterline T;
    std::vector<std::vector<point>> blk;
    bool heading = false;
    std::string line;
    while(std::getline(in, line))
    {
        if(line.empty()) continue;
        std::istringstream is(line);
        if(line[0] == '#')
        {
            std::string a, b;
            is >> a >> b;
            if(b == "heading") {double h; if(is >> h) {T.heading = h*M_PI/180.0; heading = true;}}
            else if(b == "Fr")
            {
                double fr, lam, w0, we;
                std::string s1, s2, s3;
                if(!(is >> fr >> s1 >> lam >> s2 >> w0 >> s3 >> we)) throw std::runtime_error("coral::fk_load: " + file + ": a frequency's header line");
                T.w0.push_back(w0); T.we.push_back(we); blk.emplace_back();
            }
            continue;
        }
        double x, y, a, pa, b, pb, len, wt, nh;
        if(!(is >> x >> y >> a >> pa >> b >> pb >> len >> wt >> nh) || blk.empty())
            throw std::runtime_error("coral::fk_load: " + file + ": not a waterline file (seakeeping ... waterline <file>)");
        // under a flat counter the pressure gives no elevation: no disturbance there
        blk.back().push_back({x, len, y >= 0.0 ? 0 : 1, nh < 0.5 ? cplx(0.0) : std::polar(a, pa*M_PI/180.0) - std::polar(b, pb*M_PI/180.0)});
    }
    if(!heading || blk.empty() || stations < 2) throw std::runtime_error("coral::fk_load: " + file + ": no heading or no frequency");
    for(size_t i = 1; i < T.w0.size(); ++i)
        if(!(T.w0[i] > T.w0[i-1])) throw std::runtime_error("coral::fk_load: " + file + ": the frequencies must ascend");
    double x0 = 1e300, x1 = -1e300;
    for(const auto &b : blk)
        for(const point &p : b) {x0 = std::min(x0, p.x); x1 = std::max(x1, p.x);}
    if(!(x1 > x0)) throw std::runtime_error("coral::fk_load: " + file + ": no waterline points");
    T.x0 = x0; T.dx = (x1 - x0)/(stations - 1);
    for(const auto &b : blk)
    {
        std::array<std::vector<cplx>,2> D;
        for(int s = 0; s < 2; ++s)
        {
            std::vector<cplx> sum(stations, cplx(0.0));
            std::vector<double> len(stations, 0.0);
            for(const point &p : b)
                if(p.side == s)
                {
                    const int i = std::min(stations - 1, std::max(0, (int)std::lround((p.x - x0)/T.dx)));
                    sum[i] += p.len*p.d; len[i] += p.len;
                }
            // stations without edges: between their neighbours, the nearest one beyond the ends
            int prev = -1;
            D[s].assign(stations, cplx(0.0));
            for(int i = 0; i < stations; ++i)
            {
                if(!(len[i] > 0.0)) continue;
                D[s][i] = sum[i]/len[i];
                for(int j = prev + 1; j < i; ++j)
                    D[s][j] = prev < 0 ? D[s][i] : D[s][prev] + (D[s][i] - D[s][prev])*(double(j - prev)/double(i - prev));
                prev = i;
            }
            if(prev < 0) throw std::runtime_error("coral::fk_load: " + file + ": a side of the waterline has no points");
            for(int j = prev + 1; j < stations; ++j) D[s][j] = D[s][prev];
        }
        T.D.push_back(D);
    }
    return T;
}

void fk_load::set_waterline(const fk_waterline &T, std::shared_ptr<const wave_field> wf)
{
    typedef std::complex<double> cplx;
    if(!wf || T.D.empty() || T.D.size() != T.w0.size() || T.we.size() != T.w0.size())
        throw std::runtime_error("coral::fk_load: waterline: no waves or an empty table");
    if(!s_.linear_fk) throw std::runtime_error("coral::fk_load: waterline: with linear_fk (beside a database)");
    // the table's encounter frequencies are those of this speed
    for(size_t i = 0; i < T.w0.size(); ++i)
    {
        const double we = T.w0[i] - wave_field::wavenumber(T.w0[i], wf->depth(), s_.g)*s_.speed*std::cos(T.heading);
        if(std::fabs(we - T.we[i]) > 1e-3*std::max(std::fabs(T.we[i]), 1e-3*T.w0[i]))
            throw std::runtime_error("coral::fk_load: waterline: the table's encounter frequencies are not those of the speed " + std::to_string(s_.speed));
    }
    wf_ = wf;
    wx0_ = T.x0; wdx_ = T.dx; wn_ = (int)T.D[0][0].size();
    wwe_.clear(); wD_.clear();
    for(const wave_component &c : wf->components())
    {
        if(std::fabs(std::remainder(c.beta - T.heading, 2.0*M_PI)) > 1e-6)
            throw std::runtime_error("coral::fk_load: waterline: a wave component is not of the table's heading");
        wwe_.push_back(c.w - c.k*s_.speed*std::cos(c.beta));
        // between the table's frequencies
        size_t i = std::upper_bound(T.w0.begin(), T.w0.end(), c.w) - T.w0.begin();
        double a = 0.0;
        if(i == 0) i = 1;
        else if(i == T.w0.size()) {i = T.w0.size() - 1; a = 1.0;}
        else a = (c.w - T.w0[i-1])/(T.w0[i] - T.w0[i-1]);
        if(T.w0.size() == 1) {i = 1; a = 0.0;}
        const size_t i0 = i - 1, i1 = std::min(i, T.w0.size() - 1);
        const cplx A = std::polar(c.a, -c.phase);
        std::array<std::vector<cplx>,2> D;
        for(int s = 0; s < 2; ++s)
        {
            D[s].resize(wn_);
            for(int k = 0; k < wn_; ++k) D[s][k] = A*(T.D[i0][s][k] + a*(T.D[i1][s][k] - T.D[i0][s][k]));
        }
        wD_.push_back(D);
    }
}

void fk_load::waterline_profile(double t, std::vector<double> prof[2]) const
{
    for(int s = 0; s < 2; ++s) prof[s].assign(wn_, 0.0);
    const double r = wf_->ramp(t);
    for(size_t n = 0; n < wD_.size(); ++n)
    {
        const std::complex<double> e = std::polar(r, -wwe_[n]*t);
        for(int s = 0; s < 2; ++s)
            for(int k = 0; k < wn_; ++k) prof[s][k] += std::real(wD_[n][s][k]*e);
    }
}

double fk_load::waterline_elevation(double x, double y, double t) const
{
    if(!wf_) return 0.0;
    std::vector<double> prof[2];
    waterline_profile(t, prof);
    const double u = std::min(double(wn_ - 1), std::max(0.0, (x - wx0_)/wdx_));
    const int i = std::min(wn_ - 2, (int)u);
    const std::vector<double> &p = prof[y >= 0.0 ? 0 : 1];
    return p[i] + (u - i)*(p[i+1] - p[i]);
}

VecX fk_load::integrate(const std::vector<std::array<Vec3,3>> &tri, const Mat3 *R, const Vec3 &x, const Vec3 &x0, double t,
                        bool linear, double *wet, const VecX *qm, const Vec3 &shift) const
{
    typedef Eigen::Matrix<double,3,Eigen::Dynamic> Mat3N;
    VecX F = VecX::Zero(6 + nm_);
    double area = 0.0;
    const bool waves = w_ && s_.dynamic;
    const double xs = s_.speed*t;
    // the diffracted and radiated waves at the waterline (set_waterline)
    const bool wl = waves && wf_;
    std::vector<double> prof[2];
    if(wl) waterline_profile(t, prof);
    auto zd = [&](const Vec3 &q)
    {
        const double u = std::min(double(wn_ - 1), std::max(0.0, (q(0) - wx0_)/wdx_));
        const int i = std::min(wn_ - 2, (int)u);
        const std::vector<double> &p = prof[q(1) >= 0.0 ? 0 : 1];
        return p[i] + (u - i)*(p[i+1] - p[i]);
    };
    // one wet triangle: vertices p, their elevations e (and the modes' displacements w there, global axes)
    auto add = [&](const Vec3 *p, const double *e, const Mat3N *w)
    {
        const Vec3 nA = 0.5*(p[1] - p[0]).cross(p[2] - p[0]);        // into the fluid, times the area
        if(wet) area += nA.norm();
        for(int i=0; i<3; ++i)
        {
            const Vec3 q = 0.5*(p[i] + p[(i+1)%3]);
            const double eta = 0.5*(e[i] + e[(i+1)%3]);
            double pr = (s_.hydrostatic && !linear) ? -s_.g*q(2) : 0.0;
            if(waves)
            {
                double zs = std::min(q(2), 0.0);
                if(!linear && s_.wheeler)
                    zs = s_.depth > 0.0 ? (q(2) - eta)*s_.depth/(s_.depth + eta) : q(2) - eta;
                Vec3 u, du;
                double pd;
                w_->kinematics(Vec3(q(0) + xs + shift(0), q(1) + shift(1), std::min(zs, 0.0)), t, u, du, pd);
                pr += pd;
                if(wl) pr += s_.g*zd(q);
            }
            const Vec3 f = -s_.rho*pr/3.0*nA;
            F.head<3>() += f;
            F.segment<3>(3) += (q - x0).cross(f);
            if(nm_ > 0) F.tail(nm_) += 0.5*(w[i] + w[(i+1)%3]).transpose()*f;
        }
    };
    const Mat3 Rm = R ? *R : R0_;
    for(size_t k=0; k<tri.size(); ++k)
    {
        const auto &tr = tri[k];
        Vec3 p[3];
        Mat3N w[3];
        double e[3], f[3];
        int nw = 0;
        for(int i=0; i<3; ++i)
        {
            if(nm_ > 0) w[i] = Rm*mu_[k][i];
            p[i] = R ? Vec3(x + (*R)*tr[i]) : tr[i];
            if(nm_ > 0 && qm) p[i] += w[i]*(*qm);
            e[i] = (waves && !linear) ? w_->elevation(p[i](0) + xs, p[i](1), t) : 0.0;
            f[i] = p[i](2) - e[i];
            if(wl && !linear) f[i] -= zd(p[i]);
            if(f[i] < 0.0) ++nw;
        }
        if(nw == 0) continue;
        if(nw == 3) {add(p, e, w); continue;}
        // cut at f = 0: the wet part is a triangle (one vertex wet) or a quadrilateral (two)
        Vec3 c[4];
        Mat3N wc[4];
        double ec[4];
        int nc = 0;
        for(int i=0; i<3; ++i)
        {
            const int j = (i+1)%3;
            if(f[i] < 0.0) {c[nc] = p[i]; wc[nc] = w[i]; ec[nc++] = e[i];}
            if((f[i] < 0.0) != (f[j] < 0.0))
            {
                const double a = f[i]/(f[i] - f[j]);
                c[nc] = p[i] + a*(p[j] - p[i]);
                if(nm_ > 0) wc[nc] = w[i] + a*(w[j] - w[i]);
                ec[nc++] = e[i] + a*(e[j] - e[i]);
            }
        }
        add(c, ec, wc);
        if(nc == 4)
        {
            const Vec3 c2[3] = {c[0], c[2], c[3]};
            const Mat3N w2[3] = {wc[0], wc[2], wc[3]};
            const double e2[3] = {ec[0], ec[2], ec[3]};
            add(c2, e2, w2);
        }
    }
    if(wet) *wet = area;
    return F;
}

void fk_load::set_mode_stiffness(const MatX &K)
{
    if(K.rows() != nm_ || K.cols() != nm_) throw std::runtime_error("coral::fk_load: the modes' stiffness is not nmode x nmode");
    Kg_ = K;
}

VecX fk_load::all(const model &m, double t, double *wet) const
{
    const rigid_body &b = m.body(b_);
    VecX q;
    if(nm_ > 0)
    {
        q.resize(nm_);
        for(int k=0; k<nm_; ++k) q(k) = m.cq(c0_ + k);
    }
    VecX F = integrate(tri_, &b.R, b.x, b.x, t, false, wet, nm_ > 0 ? &q : nullptr);
    if(nm_ > 0) F.tail(nm_) -= Q0_;
    if(nm_ > 0 && Kg_.rows() == nm_) F.tail(nm_) -= Kg_*q;
    if(s_.linear_fk) F -= integrate(mean_, nullptr, xm_, xm_, t, true, nullptr, nullptr, shift(m));
    if(s_.vertical) F(0) = F(1) = F(5) = 0.0;
    return F;
}

Vec6 fk_load::force(const model &m, double t, double *wet) const
{
    const rigid_body &b = m.body(b_);
    VecX q;
    if(nm_ > 0)
    {
        q.resize(nm_);
        for(int k=0; k<nm_; ++k) q(k) = m.cq(c0_ + k);
    }
    return integrate(tri_, &b.R, b.x, b.x, t, false, wet, nm_ > 0 ? &q : nullptr).head<6>();
}

Vec6 fk_load::linear_fk(double t) const
{
    return integrate(mean_, nullptr, xm_, xm_, t, true, nullptr).head<6>();
}

Vec3 fk_load::shift(const model &m) const
{
    if(!s_.displaced) return Vec3::Zero();
    const Vec3 d = m.body(b_).x - x0_;
    return Vec3(d(0), d(1), 0.0);
}

Vec6 fk_load::linear_fk(const model &m, double t) const
{
    return integrate(mean_, nullptr, xm_, xm_, t, true, nullptr, nullptr, shift(m)).head<6>();
}

Vec6 fk_load::total(const model &m, double t) const
{
    return all(m, t).head<6>();
}

VecX fk_load::mode_force(const model &m, double t) const
{
    return all(m, t).tail(nm_);
}

void fk_load::eval(const model &m, double t, VecX &f) const
{
    const VecX F = all(m, t);
    m.add_force(f, b_, m.body(b_).x, F.head<3>());
    m.add_moment(f, b_, F.segment<3>(3));
    for(int q=0; q<nm_; ++q) f(m.coord_dof(c0_ + q)) += F(6 + q);
}

void fk_load::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"Fx", "Fy", "Fz", "Mx", "My", "Mz", "wet"})
        c.push_back(name_ + "_" + x);
    for(int q=0; q<nm_; ++q) c.push_back(name_ + "_Q" + std::to_string(q + 1));
}

void fk_load::channel_values(const model &m, double t, std::vector<double> &v) const
{
    double wet = 0.0;
    const VecX F = all(m, t, &wet);
    for(int i=0; i<6; ++i)
        v.push_back(F(i));
    v.push_back(wet);
    for(int q=0; q<nm_; ++q) v.push_back(F(6 + q));
}

}
