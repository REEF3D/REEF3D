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
#include"coral/hydro/coral_sheet_fluid.h"
#include"coral/hydro/coral_sheet_flow.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<map>
#include<set>
#include<stdexcept>

namespace coral
{

sheet_fluid::sheet_fluid(const model &m, const std::vector<facet> &facets, double rho, double draft_offset, double depth,
                         bool strip, const std::string &name)
    : name_(name), facet_(facets), rho_(rho), offset_(draft_offset)
{
    const int n = nfacet();
    if(n < 1)
        throw std::runtime_error("coral::sheet_fluid " + name + ": no facets");
    std::set<int> bs;
    slot_.resize(n);
    for(int i=0; i<n; ++i)
        for(const corner &c : facet_[i])
        {
            if(c.body >= 0)
                bs.insert(c.body);
            slot_[i].push_back(-1);
        }
    body_.assign(bs.begin(), bs.end());
    // the points, once each: corners of the same body at the same place
    std::vector<std::vector<int>> of(m.nbody() + 1);
    for(int i=0; i<n; ++i)
        for(size_t k=0; k<facet_[i].size(); ++k)
        {
            const corner &c = facet_[i][k];
            for(int q : of[c.body + 1])
                if((point_[q].s - c.s).norm() <= 1.0e-12*(1.0 + c.s.norm())) {slot_[i][k] = q; break;}
            if(slot_[i][k] < 0)
            {
                slot_[i][k] = (int)point_.size();
                of[c.body + 1].push_back((int)point_.size());
                point_.push_back(c);
            }
        }
    set_flow(m, rho, depth, strip);
    pk_ = eta_ = VecX::Zero(n);
}

void sheet_fluid::set_flow(const model &m, double rho, double depth, bool strip)
{
    rho_ = rho;
    const int n = nfacet();
    const auto x = corners(m);
    std::vector<std::vector<Eigen::Vector2d>> P(n);
    area0_.resize(n);
    for(int i=0; i<n; ++i)
    {
        for(const Vec3 &p : x[i])
            P[i].push_back(p.head<2>());
        area0_(i) = area_vector(x[i])(2);
    }
    S_ = sheet_flow(P, depth, strip);
    Sinv_ = S_.partialPivLu().inverse();
    // S^-1 C: the heights of the facets are C z of the points
    SC_ = MatX::Zero(n, (int)point_.size());
    for(int i=0; i<n; ++i)
        for(int q : slot_[i])
            SC_.col(q) += Sinv_.col(i)/double(slot_[i].size());
    // the free edges: sides of one facet only (in a two-dimensional flow without those along it, at the walls)
    std::map<std::pair<int, int>, int> sides;
    for(const auto &c : slot_)
        for(size_t k=0; k<c.size(); ++k)
            ++sides[std::minmax(c[k], c[(k+1)%c.size()])];
    edge_.clear();
    for(int i=0; i<n; ++i)
    {
        const auto &c = slot_[i];
        Vec3 mid = Vec3::Zero();
        for(const Vec3 &q : x[i]) mid += q/double(x[i].size());
        for(size_t k=0; k<c.size(); ++k)
        {
            const size_t k1 = (k+1)%c.size();
            const Vec3 e = x[i][k1] - x[i][k], u = mid - x[i][k];
            if(sides[std::minmax(c[k], c[k1])]!=1 || (strip && std::fabs(e(0)) > std::fabs(e(1))))
                continue;
            edge_.push_back({c[k], c[k1], i, e(0)*u(1) - e(1)*u(0) > 0.0 ? 1.0 : -1.0});
        }
    }
}

double sheet_fluid::edge_load(const model &m, const edge &e) const
{
    const double g = m.gravity.norm();
    return coupled_ && !static_ && g > 0.0 ? 0.5*(pm_last_(e.f)*pm_last_(e.f) - pe0_*pe0_)/(rho_*g) : 0.0;
}

Vec3 sheet_fluid::area_vector(const std::vector<Vec3> &x)
{
    Vec3 a = x.size()==3 ? 0.5*(x[1] - x[0]).cross(x[2] - x[0]).eval() : 0.5*(x[2] - x[0]).cross(x[3] - x[1]).eval();
    return a(2) < 0.0 ? Vec3(-a) : a;
}

std::vector<std::vector<Vec3>> sheet_fluid::corners(const model &m) const
{
    std::vector<std::vector<Vec3>> x(facet_.size());
    for(size_t i=0; i<facet_.size(); ++i)
        for(const corner &c : facet_[i])
            x[i].push_back(m.body(c.body).point(c.s));
    return x;
}

VecX sheet_fluid::heights(const model &m) const
{
    VecX zp(point_.size());
    for(size_t q=0; q<point_.size(); ++q)
        zp(q) = m.body(point_[q].body).point(point_[q].s)(2);
    VecX z(nfacet());
    for(int i=0; i<nfacet(); ++i)
    {
        double s = 0.0;
        for(int q : slot_[i]) s += zp(q);
        z(i) = s/slot_[i].size() - offset_;
    }
    return z;
}

void sheet_fluid::vertical_acceleration(const model &m, VecX &a) const
{
    VecX ap(point_.size());
    for(size_t q=0; q<point_.size(); ++q)
        ap(q) = point_[q].body < 0 ? 0.0 : m.body(point_[q].body).point_acceleration(point_[q].s)(2);
    a.resize(nfacet());
    for(int i=0; i<nfacet(); ++i)
    {
        double s = 0.0;
        for(int q : slot_[i]) s += ap(q);
        a(i) = s/slot_[i].size();
    }
}

// the integrals of N_k N_l over a facet minus those of its mean, per area: the hydrostatic pressure within a facet that is
// not level (it turns the facet back; without it a sheet of one row of facets would have no stiffness in roll)
double sheet_fluid::within(int nv, int k, int l)
{
    if(nv==3)
        return (k==l ? 1.0/6.0 : 1.0/12.0) - 1.0/9.0;
    const int d = (k - l + 4)%4;
    return (d==0 ? 1.0/9.0 : d==2 ? 1.0/36.0 : 1.0/18.0) - 1.0/16.0;
}

VecX sheet_fluid::end_pressure(const model &m) const
{
    if(coupled_ && !static_ && h_ > 0.0)
        return ((1.0 - am_)*pressure_end(m) + am_*P0_ - af_*p0_)/(1.0 - af_);
    VecX p = -rho_*m.gravity.norm()*heights(m);
    if(!static_ && !coupled_)
    {
        VecX a;
        vertical_acceleration(m, a);
        p -= rho_*(Sinv_*a);
    }
    return p;
}

VecX sheet_fluid::pressure_end(const model &m) const
{
    return pk_ + rho_/(beta_*h_*h_)*(Sinv_*distance(m));
}

// linear over the step with the mean Pw and the moment Pe/2 (the weight of the earlier pressures in the displacement)
void sheet_fluid::profile(const VecX &P1, VecX &a, VecX &b) const
{
    const VecX Pw = (1.0 - gam_)*P0_ + gam_*P1, Pe = (1.0 - 2.0*beta_)*P0_ + 2.0*beta_*P1;
    b = 6.0*(Pw - Pe);
    a = Pw - 0.5*b;
}

void sheet_fluid::eval(const model &m, double, VecX &f) const
{
    const VecX p = end_pressure(m);
    std::vector<Vec3> x;
    for(int i=0; i<nfacet(); ++i)
    {
        x.clear();
        for(const corner &c : facet_[i])
            x.push_back(m.body(c.body).point(c.s));
        const Vec3 A = area_vector(x);
        const int nv = (int)x.size();
        for(int k=0; k<nv; ++k)
        {
            double q = p(i)/nv;
            for(int l=0; l<nv; ++l)
                q -= rho_*m.gravity.norm()*within(nv, k, l)*x[l](2);
            m.add_force(f, facet_[i][k].body, x[k], q*A);
        }
    }
    for(const edge &e : edge_)
    {
        const corner &a = point_[e.a], &b = point_[e.b];
        const Vec3 xa = m.body(a.body).point(a.s), xb = m.body(b.body).point(b.s);
        const Vec3 F = 0.5*edge_load(m, e)*e.side*Vec3(xa(1) - xb(1), xb(0) - xa(0), 0.0);
        m.add_force(f, a.body, xa, F);
        m.add_force(f, b.body, xb, F);
    }
}

// dF = (dp A + p dA)/n on the corners of a facet: dp from the heights of the points (a full matrix with the flow under the
// sheet), dA from the corners of the facet itself
void sheet_fluid::tangent(const model &m, double, double cK, double, double cM, std::vector<triplet> &T) const
{
    const int n = nfacet(), np = (int)point_.size();
    const bool step = coupled_ && !static_ && h_ > 0.0;
    double cS = 0.0, cz = 0.0;          // dp = cS S^-1 C dz + cz C dz
    if(step)
        cS = -cK*rho_/(beta_*h_*h_)*(1.0 - am_)/(1.0 - af_);
    else
    {
        cz = -cK*rho_*m.gravity.norm();
        if(!static_ && !coupled_)
            cS = -cM*rho_;
    }
    std::vector<Vec3> x(np);
    for(int q=0; q<np; ++q)
        x[q] = m.body(point_[q].body).point(point_[q].s);
    std::vector<Vec3> A(n);
    std::vector<double> sg(n);
    for(int i=0; i<n; ++i)
    {
        const auto &c = slot_[i];
        const Vec3 a = c.size()==3 ? 0.5*(x[c[1]] - x[c[0]]).cross(x[c[2]] - x[c[0]]).eval() : 0.5*(x[c[2]] - x[c[0]]).cross(x[c[3]] - x[c[1]]).eval();
        sg[i] = a(2) < 0.0 ? -1.0 : 1.0;
        A[i] = sg[i]*a;
    }
    // points on a body with an offset: dx = dx_b - R skew(s) dtheta, the forces with the transpose
    std::vector<char> off(np, 0);
    std::vector<Mat3> r(np);
    for(int q=0; q<np; ++q)
        if(point_[q].body >= 0 && point_[q].s.norm() > 0.0)
        {
            off[q] = 1;
            r[q] = -m.body(point_[q].body).R*skew(point_[q].s);
        }
    auto put = [&](int i, int d, int j, int e, double v)
    {
        const int bi = 6*point_[i].body, bj = 6*point_[j].body;
        if(bi < 0 || bj < 0 || v == 0.0)
            return;
        T.emplace_back(bi + d, bj + e, v);
        if(off[i])
            for(int a=0; a<3; ++a) T.emplace_back(bi + 3 + a, bj + e, v*r[i](d, a));
        if(off[j])
            for(int c=0; c<3; ++c) T.emplace_back(bi + d, bj + 3 + c, v*r[j](e, c));
        if(off[i] && off[j])
            for(int a=0; a<3; ++a)
                for(int c=0; c<3; ++c) T.emplace_back(bi + 3 + a, bj + 3 + c, v*r[i](d, a)*r[j](e, c));
    };
    if(cS != 0.0)
    {
        MatX K(np, np);
        for(int d=0; d<3; ++d)
        {
            double amax = 0.0;
            for(int i=0; i<n; ++i) amax = std::max(amax, std::fabs(A[i](d))/area0_(i));
            if(amax < 1.0e-4)
                continue;
            K.setZero();
            for(int i=0; i<n; ++i)
                for(int q : slot_[i])
                    K.row(q) += cS*A[i](d)/slot_[i].size()*SC_.row(i);
            for(int j=0; j<np; ++j)
                for(int i=0; i<np; ++i)
                    put(i, d, j, 2, K(i, j));
        }
    }
    if(cz != 0.0)
        for(int i=0; i<n; ++i)
        {
            const double w = cz/(slot_[i].size()*slot_[i].size());
            for(int a : slot_[i])
                for(int b : slot_[i])
                    for(int d=0; d<3; ++d)
                        put(a, d, b, 2, w*A[i](d));
        }
    if(cK != 0.0)
    {
        const VecX p = end_pressure(m);
        for(int i=0; i<n; ++i)
        {
            const auto &c = slot_[i];
            const int nv = (int)c.size();
            // the share of the corners, with the hydrostatic pressure within the facet
            double q[4];
            for(int k=0; k<nv; ++k)
            {
                q[k] = p(i)/nv;
                for(int l=0; l<nv; ++l)
                {
                    const double w = rho_*m.gravity.norm()*within(nv, k, l);
                    q[k] -= w*x[c[l]](2);
                    for(int d=0; d<3; ++d)
                        put(c[k], d, c[l], 2, -cK*w*A[i](d));
                }
            }
            // the moment s x (R^T F) of an offset point turns with its body
            for(int k=0; k<nv; ++k)
                if(off[c[k]])
                {
                    const corner &g = point_[c[k]];
                    const Mat3 D = cK*skew(g.s)*skew(m.body(g.body).R.transpose()*(q[k]*A[i]));
                    for(int d=0; d<3; ++d)
                        for(int f=0; f<3; ++f)
                            T.emplace_back(6*g.body + 3 + d, 6*g.body + 3 + f, D(d, f));
                }
            for(int k=0; k<nv; ++k)
            {
                // dA for the motion of corner k: skew of the opposite side or diagonal
                const Vec3 e = nv==3 ? Vec3(0.5*(x[c[(k+2)%3]] - x[c[(k+1)%3]])) : Vec3(0.5*(x[c[(k+3)%4]] - x[c[(k+1)%4]]));
                const Mat3 D = cK*sg[i]*skew(e);
                for(int j=0; j<nv; ++j)
                    for(int d=0; d<3; ++d)
                        for(int f=0; f<3; ++f)
                            put(c[j], d, c[k], f, q[j]*D(d, f));
            }
        }
        // the free edges
        for(const edge &e : edge_)
        {
            const int q[2] = {e.a, e.b};
            const double w = 0.5*cK*e.side*edge_load(m, e);
            const Vec3 F(w*(x[e.a](1) - x[e.b](1)), w*(x[e.b](0) - x[e.a](0)), 0.0);
            for(int k : q)
            {
                put(k, 0, e.a, 1, w);
                put(k, 0, e.b, 1, -w);
                put(k, 1, e.a, 0, -w);
                put(k, 1, e.b, 0, w);
                if(off[k])
                {
                    const corner &c = point_[k];
                    const Mat3 D = skew(c.s)*skew(m.body(c.body).R.transpose()*F);
                    for(int d=0; d<3; ++d)
                        for(int f=0; f<3; ++f)
                            T.emplace_back(6*c.body + 3 + d, 6*c.body + 3 + f, D(d, f));
                }
            }
        }
        // a sheet without a mooring is free on the water: a stiffness of 1e-4 rho g A against horizontal motions, in the
        // matrix only (the forces, and so the equilibrium, do not know it), keeps the static solution unique
        if(static_)
            for(int i=0; i<np; ++i)
                for(int d=0; d<2; ++d)
                    put(i, d, i, d, -1.0e-4*cK*rho_*m.gravity.norm()*area0_.sum()/np);
    }
}

void sheet_fluid::couple(const model &m, double am, double af, double gamma, double beta)
{
    am_ = am;
    af_ = af;
    gam_ = gamma;
    beta_ = beta;
    coupled_ = false;
    static_ = true;
    p0_ = P0_ = Pold_ = pm_last_ = end_pressure(m);
    static_ = false;
    coupled_ = true;
    pe0_ = 0.0;
    for(const edge &e : edge_) pe0_ += pm_last_(e.f)/edge_.size();
    nstep_ = 0;
    h_ = 0.0;
}

VecX sheet_fluid::begin(double h)
{
    h_ = h;
    if(nstep_ < 2)
        return P0_;
    return P0_ + h/h_last_*(P0_ - Pold_);
}

void sheet_fluid::pass(const VecX &P1, const VecX &eta)
{
    pk_ = P1;
    eta_ = eta;
}

void sheet_fluid::commit(const model &m, double, double)
{
    if(!coupled_ || h_ <= 0.0)
        return;
    const VecX P1 = pressure_end(m);
    p0_ = ((1.0 - am_)*P1 + am_*P0_ - af_*p0_)/(1.0 - af_);
    pm_last_ = (1.0 - gam_)*P0_ + gam_*P1;
    Pold_ = P0_;
    P0_ = P1;
    h_last_ = h_;
    ++nstep_;
}

void sheet_fluid::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"_Fz", "_p_max", "_p_min", "_z_mean"})
        c.push_back(name_ + x);
}

void sheet_fluid::channel_values(const model &m, double, std::vector<double> &v) const
{
    const VecX p = coupled_ && pm_last_.size()==nfacet() ? pm_last_ : end_pressure(m);
    const auto x = corners(m);
    double F = 0.0, zm = 0.0;
    const VecX z = heights(m);
    for(int i=0; i<nfacet(); ++i)
    {
        F += p(i)*area_vector(x[i])(2);
        zm += z(i)*area0_(i);
    }
    v.push_back(F);
    v.push_back(p.maxCoeff());
    v.push_back(p.minCoeff());
    v.push_back(zm/area0_.sum());
}

void sheet_fluid::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.i(nstep_);
    o.d(h_); o.d(h_last_);
    o.d(pe0_); o.m(p0_); o.m(P0_); o.m(Pold_); o.m(pk_); o.m(eta_); o.m(pm_last_);
}

bool sheet_fluid::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.i(nstep_);
    in.d(h_); in.d(h_last_);
    in.d(pe0_); in.m(p0_); in.m(P0_); in.m(Pold_); in.m(pk_); in.m(eta_); in.m(pm_last_);
    k = in.k;
    return in.ok;
}

}
