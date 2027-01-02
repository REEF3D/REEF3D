/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"coral/solid/coral_breaking_water.h"
#include"coral/core/coral_state.h"
#include"coral/solid/coral_fem_solid.h"
#include"coral/solid/coral_solid_water.h"
#include<algorithm>
#include<cmath>
#include<iterator>
#include<map>
#include<set>
#include<stdexcept>

namespace coral
{

namespace
{
    const int side[6][3] = {{-1,0,0}, {1,0,0}, {0,-1,0}, {0,1,0}, {0,0,-1}, {0,0,1}};

    // does the line from a to b meet the box
    bool meets(const Vec3 &a, const Vec3 &b, const Vec3 &lo, const Vec3 &hi)
    {
        double s0 = 0.0, s1 = 1.0;
        for(int d=0; d<3; ++d)
        {
            const double v = b(d) - a(d);
            if(std::fabs(v) < 1.0e-12)
            {
                if(a(d) < lo(d) || a(d) > hi(d)) return false;
                continue;
            }
            double p = (lo(d) - a(d))/v, q = (hi(d) - a(d))/v;
            if(p > q) std::swap(p, q);
            s0 = std::max(s0, p);
            s1 = std::min(s1, q);
        }
        return s0 <= s1;
    }
}

breaking_water::breaking_water(const breaking_water_settings &st, std::shared_ptr<const wave_kinematics> w, const void *owner, const fem_solid &f)
    : set_(st), w_(std::move(w)), owner_(owner), nh_(f.n_holder())
{
    for(int d=0; d<3; ++d) {n_[d] = f.lattice_n(d); h_(d) = f.lattice_h(d);}
    o_ = f.lattice_origin();
    for(int k=0; k<nh_; ++k)
    {
        Vec3 lo = Vec3::Constant(1.0e300), hi = -lo;
        for(int i : f.get_holder(k).nodes) {lo = lo.cwiseMin(f.ref_pos(i)); hi = hi.cwiseMax(f.ref_pos(i));}
        box_.push_back({lo, hi});
        c0_.push_back(f.get_holder(k).c0);
        all_ |= 1u<<k;
    }
    const int nc = (n_[0] + 2)*(n_[1] + 2)*(n_[2] + 2);
    elem_.assign(nc, -1);
    for(int e=0; e<f.nelem(); ++e) elem_[cell(f.elem(e).ix, f.elem(e).iy, f.elem(e).iz)] = e;

    // the sea and the compartments
    const int step[3] = {1, n_[0] + 2, (n_[0] + 2)*(n_[1] + 2)};
    const auto inside = [&](int c, int s) -> int
    {
        const int q[3] = {c%(n_[0] + 2), (c/(n_[0] + 2))%(n_[1] + 2), c/((n_[0] + 2)*(n_[1] + 2))};
        for(int d=0; d<3; ++d)
            if(q[d] + side[s][d] < 0 || q[d] + side[s][d] > n_[d] + 1) return -1;
        return c + side[s][0]*step[0] + side[s][1]*step[1] + side[s][2]*step[2];
    };
    reg0_.assign(nc, NONE);
    for(int c=0; c<nc; ++c) if(elem_[c] >= 0) reg0_[c] = WALL;
    std::vector<int> stack;
    int nr = 0;
    for(int c=0; c<nc; ++c)
    {
        if(reg0_[c] != NONE) continue;
        const Vec3 X = centre(c);
        if(blocked(X, X) >= 0) continue;                    // inside an interface
        const int r = nr++;                                 // the first one: a corner outside, the sea
        compartment q;
        std::vector<lid> ld;
        reg0_[c] = r;
        stack.assign(1, c);
        while(!stack.empty())
        {
            const int a = stack.back();
            stack.pop_back();
            const Vec3 Xa = centre(a);
            if(r > 0) q.X.push_back(Xa);
            for(int s=0; s<6; ++s)
            {
                const int b = inside(a, s);
                if(b < 0) continue;
                const Vec3 Xb = centre(b);
                if(reg0_[b]==WALL)
                {
                    const auto &el = f.elem(elem_[b]);
                    for(int i : el.n) q.mask |= (unsigned)f.holders_of_node(i);
                    continue;
                }
                const int k = blocked(Xa, Xb);
                if(k >= 0)
                {
                    const Vec3 n(side[s][0], side[s][1], side[s][2]);
                    ld.push_back({r, k, Xa + 0.5*n.cwiseProduct(h_), n*h_.prod()/std::fabs(n.dot(h_))});
                    q.mask |= 1u<<k;
                }
                else if(reg0_[b]==NONE)
                {
                    reg0_[b] = r;
                    stack.push_back(b);
                }
            }
        }
        if(r==0) continue;
        q.volume = q.X.size()*h_.prod();
        if(!q.mask) q.mask = all_;
        q.w.resize(q.X.size()*nh_);
        for(size_t i=0; i<q.X.size(); ++i) shares(q.X[i], q.mask, &q.w[i*nh_]);
        comp_.push_back(q);
        lid_.insert(lid_.end(), ld.begin(), ld.end());
    }
    if(nr==0) throw std::runtime_error("an interface covers the whole solid");
    std::vector<pose> P(nh_);
    for(int k=0; k<nh_; ++k) P[k] = {c0_[k], Mat3::Identity()};
    update(f, P);
    for(const wall &q : face_)
        if(q.r==SEA)
            area0_ += 0.5*(f.ref_pos(q.n[2]) - f.ref_pos(q.n[0])).cross(f.ref_pos(q.n[3]) - f.ref_pos(q.n[1])).norm();
    if(!(area0_ > 0.0) && comp_.empty()) throw std::runtime_error("no face of the solid can get wet");
}

Vec3 breaking_water::centre(int c) const
{
    const int q[3] = {c%(n_[0] + 2), (c/(n_[0] + 2))%(n_[1] + 2), c/((n_[0] + 2)*(n_[1] + 2))};
    return o_ + Vec3((q[0] - 0.5)*h_(0), (q[1] - 0.5)*h_(1), (q[2] - 0.5)*h_(2));
}

int breaking_water::blocked(const Vec3 &a, const Vec3 &b) const
{
    for(int k=0; k<nh_; ++k)
        if(meets(a, b, box_[k][0], box_[k][1])) return k;
    return -1;
}

void breaking_water::shares(const Vec3 &X, unsigned mask, double *w) const
{
    // by the distance to the nodes of the holders, as fem_solid::holders_place
    double s = 0.0;
    for(int k=0; k<nh_; ++k)
    {
        w[k] = 0.0;
        if(mask & (1u<<k)) w[k] = 1.0/std::max((X - X.cwiseMax(box_[k][0]).cwiseMin(box_[k][1])).norm(), 1.0e-6*h_.minCoeff());
        s += w[k];
    }
    for(int k=0; k<nh_; ++k) w[k] /= s;
}

Vec3 breaking_water::place(const Vec3 &X, unsigned mask, const std::vector<pose> &p) const
{
    std::vector<double> w(nh_);
    shares(X, mask, w.data());
    Vec3 x = Vec3::Zero();
    for(int k=0; k<nh_; ++k)
        if(w[k] > 0.0) x += w[k]*(p[k].x + p[k].R*(X - c0_[k]));
    return x;
}

int breaking_water::region_at(const Vec3 &x, const std::vector<pose> &p) const
{
    // back to the reference: from the motion of the holders there
    const auto look = [&](unsigned mask) -> int
    {
        std::vector<double> w(nh_);
        Vec3 X = x;
        for(int it=0; it<3; ++it)
        {
            shares(X, mask, w.data());
            Vec3 Y = Vec3::Zero();
            for(int k=0; k<nh_; ++k)
                if(w[k] > 0.0) Y += w[k]*(c0_[k] + p[k].R.transpose()*(x - p[k].x));
            X = Y;
        }
        int q[3];
        for(int d=0; d<3; ++d)
        {
            const double s = std::floor((X(d) - o_(d))/h_(d));
            if(!(s >= -1.0 && s <= n_[d])) return SEA;
            q[d] = (int)s;
        }
        return reg_[cell(q[0], q[1], q[2])];
    };
    for(size_t c=0; c<comp_.size(); ++c)
        if(look(comp_[c].mask)==(int)c + 1) return (int)c + 1;
    return SEA;
}

// the narrowest passage through the cells 'part' from region r1 to region r2: the largest flow with the area of every face between cells as its
// capacity. Returns what goes through each face to r2
std::vector<std::pair<Vec3,double>> breaking_water::passage(const std::vector<int> &part, int r1, int r2) const
{
    const int n = (int)part.size(), step[3] = {1, n_[0] + 2, (n_[0] + 2)*(n_[1] + 2)};
    std::map<int,int> id;
    for(int i=0; i<n; ++i) id[part[i]] = i;
    double A[6];
    for(int s=0; s<6; ++s) A[s] = h_.prod()/h_(s/2);
    std::vector<std::array<int,6>> to(n);                    // cell number; -1: closed, -2: r1, -3: r2
    std::vector<std::array<double,6>> cap(n);
    for(int i=0; i<n; ++i)
        for(int s=0; s<6; ++s)
        {
            const int b = part[i] + side[s][0]*step[0] + side[s][1]*step[1] + side[s][2]*step[2];
            const auto k = id.find(b);
            to[i][s] = k != id.end() ? k->second : elem_[b] >= 0 || blocked(centre(part[i]), centre(b)) >= 0 ? -1 : reg_[b]==r1 ? -2 : reg_[b]==r2 ? -3 : -1;
            cap[i][s] = to[i][s]==-1 ? 0.0 : A[s];
        }
    std::vector<std::array<double,6>> out(n);
    for(auto &q : out) q.fill(0.0);
    const double eps = 1.0e-9*A[0];
    std::vector<int> from(n), q;
    while(true)
    {
        // the shortest way that still takes something
        std::fill(from.begin(), from.end(), -1);
        q.clear();
        for(int i=0; i<n; ++i)
            for(int s=0; s<6; ++s)
                if(to[i][s]==-2 && cap[i][s] > eps && from[i] < 0) {from[i] = 6 + s; q.push_back(i);}
        int e = -1, es = 0;
        for(size_t a=0; a<q.size() && e < 0; ++a)
            for(int s=0; s<6 && e < 0; ++s)
            {
                const int i = q[a], j = to[i][s];
                if(!(cap[i][s] > eps)) continue;
                if(j==-3) {e = i; es = s;}
                else if(j >= 0 && from[j] < 0) {from[j] = s; q.push_back(j);}
            }
        if(e < 0) break;
        const auto back = [&](int i) {const int s = from[i]; return to[i][s^1];};      // side s^1 looks back
        double c = cap[e][es];
        int i = e;
        while(from[i] < 6) {const int j = back(i); c = std::min(c, cap[j][from[i]]); i = j;}
        c = std::min(c, cap[i][from[i] - 6]);
        cap[i][from[i] - 6] -= c;
        for(i=e; from[i] < 6;)
        {
            const int j = back(i), s = from[i];
            cap[j][s] -= c;
            cap[i][s^1] += c;
            i = j;
        }
        cap[e][es] -= c;
        out[e][es] += c;
    }
    std::vector<std::pair<Vec3,double>> r;
    for(int i=0; i<n; ++i)
        for(int s=0; s<6; ++s)
            if(out[i][s] > eps) r.push_back({centre(part[i]) + 0.5*Vec3(side[s][0], side[s][1], side[s][2]).cwiseProduct(h_), out[i][s]});
    return r;
}

void breaking_water::update(const fem_solid &f, const std::vector<pose> &P)
{
    // cells of failed elements are open, and those that parts that have broken off have left
    const int nc = (int)elem_.size();
    open_.assign(nc, 0);
    for(int c=0; c<nc; ++c)
        if(elem_[c] >= 0)
        {
            const auto &el = f.elem(elem_[c]);
            open_[c] = !el.alive;
            if(el.alive && f.holders_of_node(el.n[0])==0)
            {
                Vec3 x = Vec3::Zero();
                for(int i : el.n) x += 0.125*f.pos(i);
                open_[c] = (x - place(centre(c), all_, P)).norm() > 0.5*h_.minCoeff();
            }
        }
    topology(f);
}

void breaking_water::topology(const fem_solid &f)
{
    const int nc = (int)elem_.size();
    const int step[3] = {1, n_[0] + 2, (n_[0] + 2)*(n_[1] + 2)};
    reg_ = reg0_;
    hole_.clear();
    if(set_.flooded) for(int &r : reg_) if(r > 0) r = SEA;
    std::vector<char> seen(nc, 0);
    std::vector<int> stack, part;
    for(int c=0; c<nc; ++c)
    {
        if(!open_[c] || seen[c]) continue;
        // a group of open cells and the regions at it
        part.clear();
        std::set<int> at;
        seen[c] = 1;
        stack.assign(1, c);
        while(!stack.empty())
        {
            const int a = stack.back();
            stack.pop_back();
            part.push_back(a);
            const Vec3 Xa = centre(a);
            for(int s=0; s<6; ++s)
            {
                const int b = a + side[s][0]*step[0] + side[s][1]*step[1] + side[s][2]*step[2];
                if(elem_[b] >= 0)
                {
                    if(open_[b] && !seen[b]) {seen[b] = 1; stack.push_back(b);}
                    continue;
                }
                if(reg_[b] < 0 || blocked(Xa, centre(b)) >= 0) continue;
                at.insert(reg_[b]);
            }
        }
        for(auto i=at.begin(); i!=at.end(); ++i)
            for(auto j=std::next(i); j!=at.end(); ++j)
            {
                if(*at.begin()==SEA && *i!=SEA) continue;   // both through the sea
                for(const auto &e : passage(part, *i, *j)) hole_.push_back({*i, *j, e.first, e.second, -1});
            }
        for(int a : part) reg_[a] = at.empty() ? (int)NONE : *at.begin();
    }

    // the faces and what they look at
    static const int lf[6][4] = {{0,4,7,3}, {1,2,6,5}, {0,1,5,4}, {3,7,6,2}, {0,3,2,1}, {4,5,6,7}};     // as fem_solid::build_surface
    face_.clear();
    loose_.clear();
    debris_.clear();
    std::vector<char> need(f.nnode(), 0);
    for(const auto &q : f.surface())
    {
        const std::array<int,4> a{q.n[0], q.n[1], q.n[2], q.n[3]};
        if(f.holders_of_node(a[0])==0)
        {
            if(!free_) continue;
            loose_.push_back(a);
            for(int i : a) need[i] = 1;
            continue;
        }
        const auto &el = f.elem(q.elem);
        int s = 0;
        while(s < 5 && !(el.n[lf[s][0]]==a[0] && el.n[lf[s][2]]==a[2])) ++s;
        const int r = reg_[cell(el.ix + side[s][0], el.iy + side[s][1], el.iz + side[s][2])];
        if(r < 0) continue;
        if(r==SEA)
        {
            const int k = f.holder_of_node(a[0]);
            if(k >= 0 && f.holder_of_node(a[1])==k && f.holder_of_node(a[2])==k && f.holder_of_node(a[3])==k) continue;
            bool dry = false;
            for(const auto &b : set_.dry)
            {
                bool in = true;
                for(int i : a)
                {
                    const Vec3 &X = f.ref_pos(i);
                    in = in && ((X - b[0]).array() >= -1.0e-9*(1.0 + X.norm())).all() && ((b[1] - X).array() >= -1.0e-9*(1.0 + X.norm())).all();
                }
                dry = dry || in;
            }
            if(dry) continue;
            for(int i : a) need[i] = 1;
        }
        face_.push_back({a, r});
    }
    for(opening &q : hole_)
    {
        double d = 1.0e300;
        for(const wall &w : face_)
            if(w.r==SEA && q.r1==SEA)
            {
                const double s = (f.ref_pos(w.n[0]) - q.X).squaredNorm();
                if(s < d) {d = s; q.near = w.n[0];}
            }
    }
    if(free_)
        for(int i : f.debris())
            if(f.holder_of_node(i) < 0) {debris_.push_back(i); need[i] = 1;}
    node_.clear();
    for(int i=0; i<f.nnode(); ++i)
        if(need[i] || set_.sampled) node_.push_back(i);             // a sampled source: always the same points
}

void breaking_water::sample(const std::vector<Vec3> &x, double t)
{
    us_.assign(x.size(), Vec3::Zero());
    das_.assign(x.size(), Vec3::Zero());
    ps_.assign(x.size(), 0.0);
    es_.assign(x.size(), 0.0);
    if(!w_ || node_.empty()) return;
    const int n = (int)node_.size();
    std::vector<Vec3> y(n), u(n), du(n);
    std::vector<double> p(n), e(n);
    for(int i=0; i<n; ++i) y[i] = x[node_[i]];
    w_->sample(owner_, 0, y.data(), n, t, u.data(), du.data(), p.data(), e.data());
    if(!set_.sampled)
    {
        // Wheeler's stretching, as solid_water
        std::vector<double> e2(n);
        for(int i=0; i<n; ++i)
        {
            const double z = y[i](2) - e[i];
            y[i](2) = std::min(!set_.wheeler ? y[i](2) : set_.depth > 0.0 ? z*set_.depth/(set_.depth + e[i]) : z, 0.0);
        }
        w_->sample(owner_, 0, y.data(), n, t, u.data(), du.data(), p.data(), e2.data());
    }
    for(int i=0; i<n; ++i)
    {
        us_[node_[i]] = u[i];
        das_[node_[i]] = du[i];
        ps_[node_[i]] = p[i];
        es_[node_[i]] = e[i];
    }
}

double breaking_water::level(const compartment &c, const std::vector<pose> &p) const
{
    if(!(c.water > 0.0)) return -1.0e300;
    const int n = (int)c.X.size();
    std::vector<double> z(n);
    double lo = 1.0e300, hi = -1.0e300, e = 0.0;
    for(int k=0; k<nh_; ++k)
        if(c.mask & (1u<<k)) e = std::max(e, 0.5*(p[k].R.row(2).cwiseAbs()*h_)(0));
    for(int i=0; i<n; ++i)
    {
        z[i] = 0.0;
        for(int k=0; k<nh_; ++k)
            if(c.w[i*nh_ + k] > 0.0) z[i] += c.w[i*nh_ + k]*(p[k].x(2) + p[k].R.row(2).dot(c.X[i] - c0_[k]));
        lo = std::min(lo, z[i] - e);
        hi = std::max(hi, z[i] + e);
    }
    const double cells = c.water/h_.prod();
    if(cells >= n) return std::max(hi, c.head);         // full: the pressure of the water outside
    // the volume is piecewise linear in the level: Newton's method between bounds, from the last level
    double s = c.level > lo && c.level < hi ? c.level : lo + (hi - lo)*cells/n;
    for(int it=0; it<60; ++it)
    {
        double v = 0.0, dv = 0.0;
        for(int i=0; i<n; ++i)
        {
            const double q = 0.5 + 0.5*(s - z[i])/e;
            if(q >= 1.0) v += 1.0;
            else if(q > 0.0) {v += q; dv += 0.5/e;}
        }
        if(std::fabs(v - cells) < 1.0e-9*cells) return s;
        (v < cells ? lo : hi) = s;
        const double sn = dv > 0.0 ? s + (cells - v)/dv : lo;
        s = sn > lo && sn < hi ? sn : 0.5*(lo + hi);
        if(hi - lo < 1.0e-10*(1.0 + std::fabs(hi))) break;
    }
    return s;
}

// pressure and height above the water of region r at a node
void breaking_water::sea_or_level(int r, int i, double z, double &p, double &h) const
{
    if(r==SEA)
    {
        h = z - es_[i];
        p = set_.rho*(ps_[i] - set_.g*z);
    }
    else
    {
        h = z - comp_[r - 1].level;
        p = -set_.rho*set_.g*h;
    }
}

void breaking_water::pressure(const std::vector<Vec3> &x, const std::vector<pose> &P, std::vector<Vec3> &F, std::vector<wrench> &H)
{
    F.assign(x.size(), Vec3::Zero());
    H.assign(nh_, wrench());
    Fsea_.setZero();
    for(compartment &c : comp_) c.level = level(c, P);
    const auto load = [&](const std::array<int,4> &n, int r) -> Vec3
    {
        Vec3 s = Vec3::Zero();
        for(int t=0; t<2; ++t)
        {
            const int a[3] = {n[0], n[1 + t], n[2 + t]};
            const Vec3 y[3] = {x[a[0]], x[a[1]], x[a[2]]};
            double p[3], h[3];
            for(int k=0; k<3; ++k) sea_or_level(r, a[k], y[k](2), p[k], h[k]);
            Vec3 f[3];
            if(wet_triangle(y, p, h, f) > 0.0)
                for(int k=0; k<3; ++k) {F[a[k]] += f[k]; s += f[k];}
        }
        return s;
    };
    for(const wall &q : face_)
        if(q.r==SEA) Fsea_ += load(q.n, q.r);
        else if(comp_[q.r - 1].water > 0.0) load(q.n, q.r);
    // a part that has broken off: what is in front of each face now
    const double e = 0.5*h_.minCoeff();
    for(const auto &n : loose_)
    {
        int r = SEA;
        if(!comp_.empty() && !set_.flooded)
        {
            const Vec3 nA = (x[n[2]] - x[n[0]]).cross(x[n[3]] - x[n[1]]);
            r = region_at(0.25*(x[n[0]] + x[n[1]] + x[n[2]] + x[n[3]]) + e*nA/std::max(nA.norm(), 1.0e-300), P);
        }
        if(r==SEA || comp_[r - 1].water > 0.0) load(n, r);
    }
    for(const lid &q : lid_)
    {
        const compartment &c = comp_[q.c - 1];
        if(!(c.water > 0.0) || set_.flooded) continue;
        const Vec3 y = P[q.k].x + P[q.k].R*(q.X - c0_[q.k]), A = P[q.k].R*q.A;
        // middle of the wet part of a face that stands
        const double e = 0.5*((P[q.k].R.row(2).cwiseAbs().transpose().cwiseProduct(h_)).sum() - std::fabs(P[q.k].R.row(2).dot(q.A.normalized().cwiseProduct(h_))));
        const double d = c.level - y(2);
        double p, zc = 0.0;
        if(d >= e || e < 1.0e-9) p = std::max(d, 0.0);
        else if(d <= -e) continue;
        else {p = 0.25*(d + e)*(d + e)/e; zc = (d - 2.0*e)/3.0;}
        if(!(p > 0.0)) continue;
        if(d >= e && e > 0.0) zc = -e*e/(3.0*d);
        const Vec3 Fl = set_.rho*set_.g*p*A;
        // the point where it acts: below the middle, in the face
        Vec3 up = Vec3::UnitZ() - A(2)/A.squaredNorm()*A;
        const Vec3 a = y + (up(2) > 1.0e-6 ? Vec3(zc*up/up(2)) : Vec3::Zero());
        H[q.k].F += Fl;
        H[q.k].M += (a - P[q.k].x).cross(Fl);
    }
}

void breaking_water::free_parts(fem_solid &f, const std::vector<Vec3> &x, const std::vector<pose> &P, double h, std::vector<Vec3> &F)
{
    const int nb = f.n_rigid();
    if(loose_.empty() && debris_.empty() && nb==0) return;
    const double size = 0.5*h_.mean();
    const auto under = [&](int i) -> double                   // 0 above the water, 1 below it
    {
        double s = es_[i];
        if(!comp_.empty() && !set_.flooded)
        {
            const int r = region_at(x[i], P);
            if(r > 0) s = comp_[r - 1].level;
        }
        return std::max(0.0, std::min(1.0, 0.5*(1.0 + (s - x[i](2))/size)));
    };
    // drag on the faces, per group (a rigid fragment; the nodes of other parts one by one)
    const int nn = (int)x.size();
    std::vector<Vec3> D(nn, Vec3::Zero());
    std::vector<double> c(nn, 0.0), cb(nb, 0.0), mb(nb, 0.0);
    std::vector<char> wet(nn, 0);
    std::vector<double> part(nn, 0.0);
    for(const auto &n : loose_)
        for(int i : n) if(!wet[i]) {wet[i] = 1; part[i] = under(i);}
    for(const auto &n : loose_)
    {
        const Vec3 nA = 0.5*(x[n[2]] - x[n[0]]).cross(x[n[3]] - x[n[1]]);
        const double A = nA.norm();
        if(!(A > 0.0)) continue;
        for(int i : n)
        {
            const double wn = (us_[i] - f.vel(i)).dot(nA)/A;
            if(wn >= 0.0) continue;                          // the water leaves this face
            const double q = 0.125*set_.rho*set_.Cd*A*part[i]*std::fabs(wn);
            D[i] += q*wn*nA/A;
            c[i] += q;
        }
    }
    // the water that a rigid fragment moves, and what the accelerating sea does to it
    for(int b=0; b<nb; ++b)
    {
        const auto &rb = f.rigid(b);
        double Aw = 0.0;
        for(int i : rb.nodes)
        {
            if(f.node_volume(i) <= 0.0) continue;
            const double a = set_.Ca*set_.rho*f.node_volume(i)*(wet[i] ? part[i] : under(i));
            Aw += a;
            F[i] += a*das_[i];
            cb[b] += c[i];
        }
        f.set_rigid_water_mass(b, Aw);
        mb[b] = rb.M + Aw;
    }
    for(int i=0; i<nn; ++i)
        if(c[i] > 0.0)
        {
            const int b = f.rigid_of_node(i);
            // no more than what stops it in this step
            F[i] += D[i]/(1.0 + h*(b >= 0 ? cb[b]/mb[b] : c[i]/std::max(f.mass(i), 1.0e-300)));
        }
    // debris: a grain with the volume of its node
    for(int i : debris_)
    {
        const double V = f.node_volume(i), m = f.mass(i);
        const double s = V > 0.0 ? under(i) : 0.0;
        if(!(s > 0.0)) continue;
        const double ma = set_.Ca*set_.rho*V*s, M = m + ma;
        const Vec3 W(0.0, 0.0, -set_.g*m), w = us_[i] - f.vel(i);
        const double q = 0.5*set_.rho*set_.Cd*std::cbrt(V)*std::cbrt(V)*s*w.norm();
        const Vec3 a = (W + set_.rho*V*s*(Vec3(0.0, 0.0, set_.g) + das_[i]) + ma*das_[i] + q*w/(1.0 + h*q/M))/M;
        F[i] += m*a - W;                                    // the solver adds the weight and divides by m
    }
}

void breaking_water::flood(const std::vector<pose> &P, double h)
{
    if(hole_.empty() || !(set_.hole > 0.0) || !(h > 0.0)) return;
    for(compartment &c : comp_) c.level = level(c, P);
    std::vector<double> z(hole_.size());
    for(size_t i=0; i<hole_.size(); ++i) z[i] = place(hole_[i].X, comp_[hole_[i].r2 - 1].mask, P)(2);
    // flow through opening i [m^3/s], r1 to r2; head of the water above the face on both sides
    const auto flow = [&](size_t i) -> double
    {
        const opening &q = hole_[i];
        const bool sea = q.near >= 0 && q.near < (int)es_.size();
        const auto head = [&](int r) -> double
        {
            if(r > 0) return std::max(0.0, comp_[r - 1].level - z[i]);
            return z[i] < (sea ? es_[q.near] : 0.0) ? std::max(0.0, (sea ? ps_[q.near]/set_.g : 0.0) - z[i]) : 0.0;
        };
        const double d = head(q.r1) - head(q.r2);
        return set_.hole*q.A*std::sqrt(2.0*set_.g)*d/std::sqrt(std::fabs(d) + 0.01);      // smooth about no difference
    };
    const auto into = [&](int c) -> double
    {
        double Q = 0.0;
        for(size_t i=0; i<hole_.size(); ++i)
            if(hole_[i].r2==c + 1) Q += flow(i);
            else if(hole_[i].r1==c + 1) Q -= flow(i);
        return Q;
    };
    // full ones: the pressure rises until nothing goes in any more; when water would leave at no more than its own height they drain
    const auto press = [&]
    {
        for(int it=0; it<3; ++it)
            for(size_t c=0; c<comp_.size(); ++c)
            {
                compartment &q = comp_[c];
                q.head = -1.0e300;
                q.level = level(q, P);
                if(q.water < q.volume || !(into((int)c) > 0.0)) continue;
                double lo = q.level, hi = lo + 1.0;
                for(q.level=hi; into((int)c) > 0.0 && hi < lo + 1.0e4; q.level=hi) hi += hi - lo;
                for(int k=0; k<50; ++k) {q.level = 0.5*(lo + hi); (into((int)c) > 0.0 ? lo : hi) = q.level;}
                q.head = q.level = lo;
            }
    };
    press();
    std::vector<double> dV(comp_.size());
    for(size_t c=0; c<comp_.size(); ++c) dV[c] = into((int)c)*h;
    for(size_t c=0; c<comp_.size(); ++c) comp_[c].water = std::max(0.0, std::min(comp_[c].volume, comp_[c].water + dV[c]));
    press();
}

void breaking_water::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.b(free_);
    o.m(Fsea_);
    o.list(comp_, [&](const compartment &c){o.d(c.water); o.d(c.level); o.d(c.head);});
    o.list(open_, [&](char c){o.b(c);});
}

bool breaking_water::load_state(const std::vector<double> &v, size_t &k, const fem_solid &f)
{
    state_in in{v, k};
    in.b(free_);
    in.m(Fsea_);
    if(!in.has(1) || size_t(v[in.k])!=comp_.size()) return false;
    in.list(comp_, [&](compartment &c){in.d(c.water); in.d(c.level); in.d(c.head);});
    if(!in.has(1) || size_t(v[in.k])!=elem_.size()) return false;
    in.list(open_, [&](char &c){bool q = false; in.b(q); c = q;});
    k = in.k;
    if(in.ok) topology(f);
    return in.ok;
}

void breaking_water::inside_mass(const std::vector<pose> &P, std::vector<lump> &L) const
{
    L.assign(nh_, lump());
    if(set_.flooded) return;
    std::vector<Mat3> S(nh_, Mat3::Zero());
    for(const compartment &c : comp_)
    {
        if(!(c.water > 0.0)) continue;
        const double zl = level(c, P), cell = set_.rho*h_.prod();
        for(size_t i=0; i<c.X.size(); ++i)
        {
            double z = 0.0, e = 0.0;
            for(int k=0; k<nh_; ++k)
                if(c.w[i*nh_ + k] > 0.0)
                {
                    z += c.w[i*nh_ + k]*(P[k].x(2) + P[k].R.row(2).dot(c.X[i] - c0_[k]));
                    e = std::max(e, 0.5*(P[k].R.row(2).cwiseAbs()*h_)(0));
                }
            const double wet = std::max(0.0, std::min(1.0, 0.5 + 0.5*(zl - z)/e));
            if(!(wet > 0.0)) continue;
            for(int k=0; k<nh_; ++k)
            {
                const double m = cell*wet*c.w[i*nh_ + k];
                if(!(m > 0.0)) continue;
                const Vec3 r = c.X[i] - c0_[k];
                L[k].m += m;
                L[k].s += m*r;
                S[k] += m*r*r.transpose();
            }
        }
    }
    for(int k=0; k<nh_; ++k) L[k].J = S[k].trace()*Mat3::Identity() - S[k];
}

double breaking_water::hole_area(int c) const
{
    double A = 0.0;
    for(const opening &q : hole_)
        if(q.r2==c + 1 || q.r1==c + 1) A += q.A;
    return A;
}

bool breaking_water::wet_inside() const
{
    for(const compartment &c : comp_)
        if(c.water > 0.0) return true;
    return false;
}

}
