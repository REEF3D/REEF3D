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
--------------------------------------------------------------------*/
#include"coral/solid/coral_solid_water.h"
#include"coral/solid/coral_solid_part.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>
#include<functional>
#include<numeric>
#include<stdexcept>

namespace coral
{

double wet_triangle(const Vec3 x[3], const double p[3], const double h[3], Vec3 f[3])
{
    for(int b=0; b<3; ++b) f[b].setZero();
    if(h[0] >= 0.0 && h[1] >= 0.0 && h[2] >= 0.0) return 0.0;
    const Vec3 nA = 0.5*(x[1] - x[0]).cross(x[2] - x[0]);
    double area = 0.0;
    // the wet part in the coordinates of the corners (columns), then its triangles
    Vec3 c[4];
    int nc = 0;
    for(int k=0; k<3; ++k)
    {
        const int j = (k + 1)%3;
        if(h[k] < 0.0) c[nc++] = Vec3::Unit(k);
        if((h[k] < 0.0) != (h[j] < 0.0))
        {
            const double u = h[k]/(h[k] - h[j]);
            c[nc++] = (1.0 - u)*Vec3::Unit(k) + u*Vec3::Unit(j);
        }
    }
    for(int k=1; k+1<nc; ++k)
    {
        Mat3 C;                              // corners of the wet triangle in columns
        C<<c[0], c[k], c[k+1];
        const double r = std::fabs(C.determinant());        // its share of the face
        const Vec3 pc = C.transpose()*Vec3(p[0], p[1], p[2]);
        // int N_b p over the wet triangle for its corners, then to the corners of the face
        const Vec3 s = C*Vec3((pc + Vec3::Constant(pc.sum()))/12.0)*r;
        for(int b=0; b<3; ++b) f[b] -= s(b)*nA;
        area += r*nA.norm();
    }
    return area;
}

solid_water::solid_water(const std::string &name, solid_part &s, std::shared_ptr<const wave_kinematics> w, const solid_water_settings &st)
    : name_(name), s_(s), w_(std::move(w)), set_(st), axis_(Vec3::Unit(st.axis))
{
    const auto &faces = s.surface();
    const int ns = s.nsurface(), nf = (int)faces.size();
    // pieces of the surface between the interfaces
    std::vector<int> up(ns);
    std::iota(up.begin(), up.end(), 0);
    const std::function<int(int)> root = [&](int i) {while(up[i] != i) i = up[i] = up[up[i]]; return i;};
    std::vector<char> use(nf, 1);
    for(int f=0; f<nf; ++f)
    {
        if(s.interface_face(f)) {use[f] = 0; continue;}
        for(int a : faces[f])
            if(a >= 0) up[root(a)] = root(faces[f][0]);
    }
    // a piece whose normals look at its own middle is a cavity (its volume about the middle is negative)
    std::vector<Vec3> mid(ns, Vec3::Zero());
    std::vector<double> A(ns, 0.0), V(ns, 0.0);
    const auto each = [&](int f, const std::function<void(const std::array<int,3>&)> &g)
    {
        const auto &q = faces[f];
        g({q[0], q[1], q[2]});
        if(q[3] >= 0) g({q[0], q[2], q[3]});
    };
    const auto area = [&](const std::array<int,3> &t) -> Vec3
    {
        return 0.5*(s.surface_reference(t[1]) - s.surface_reference(t[0])).cross(s.surface_reference(t[2]) - s.surface_reference(t[0]));
    };
    const auto centre = [&](const std::array<int,3> &t) -> Vec3
    {
        return (s.surface_reference(t[0]) + s.surface_reference(t[1]) + s.surface_reference(t[2]))/3.0;
    };
    for(int f=0; f<nf; ++f)
        if(use[f]) each(f, [&](const std::array<int,3> &t) {const int r = root(t[0]); const double a = area(t).norm(); A[r] += a; mid[r] += a*centre(t);});
    for(int f=0; f<nf; ++f)
        if(use[f]) each(f, [&](const std::array<int,3> &t) {const int r = root(t[0]); V[r] += area(t).dot(centre(t) - mid[r]/A[r]);});
    std::vector<int> num(ns, -1);
    for(int f=0; f<nf; ++f)
    {
        if(!use[f] || (!st.flooded && V[root(faces[f][0])] < 0.0)) continue;
        bool dry = false;
        for(const auto &b : st.dry)
        {
            bool in = true;
            for(int a : faces[f])
                if(a >= 0)
                {
                    const Vec3 &X = s.surface_reference(a);
                    in = in && ((X - b[0]).array() >= -1.0e-9*(1.0 + X.norm())).all() && ((b[1] - X).array() >= -1.0e-9*(1.0 + X.norm())).all();
                }
            dry = dry || in;
        }
        if(!dry) each(f, [&](const std::array<int,3> &t) {tri_.push_back(t);});
    }
    if(tri_.empty()) throw std::runtime_error("no face of the solid can get wet");
    for(const auto &t : tri_)
        for(int a : t)
            if(num[a] < 0) {num[a] = (int)node_.size(); node_.push_back(a);}
    const int nn = (int)node_.size();
    nref_.assign(nn, Vec3::Zero());
    W_ = VecX::Zero(nn);
    for(const auto &t : tri_)
    {
        const Vec3 n = area(t);
        for(int a : t) {nref_[num[a]] += n; W_(num[a]) += n.norm()/3.0;}
    }
    for(Vec3 &n : nref_) if(n.norm() > 0.0) n.normalize();
    pn_ = VecX::Zero(nn);
    std::vector<char> is_mid(nn, 0);
    for(const auto &q : s.surface_middles())
        if(num[q[0]] >= 0 && num[q[1]] >= 0 && num[q[2]] >= 0)
        {
            is_mid[num[q[0]]] = 1;
            mid_.push_back({num[q[0]], num[q[1]], num[q[2]]});
        }
    for(int i=0; i<nn; ++i)
        if(!is_mid[i]) main_.push_back(i);

    // static shapes: hats along the axis times 1 and the two coordinates across it
    if(st.strips > 0)
    {
        double lo = 1.0e300, hi = -1.0e300;
        Vec3 c = Vec3::Zero();
        for(int i=0; i<nn; ++i)
        {
            const Vec3 &X = s.surface_reference(node_[i]);
            lo = std::min(lo, X(st.axis));
            hi = std::max(hi, X(st.axis));
            c += W_(i)*X;
        }
        c /= W_.sum();
        const int nl = st.strips + 1, u = (st.axis + 1)%3, v = (st.axis + 2)%3;
        double half = 0.0;
        for(int i=0; i<nn; ++i)
        {
            const Vec3 d = s.surface_reference(node_[i]) - c;
            half = std::max(half, std::max(std::fabs(d(u)), std::fabs(d(v))));
        }
        P_ = MatX::Zero(nn, 3*nl);
        for(int i=0; i<nn; ++i)
        {
            const Vec3 &X = s.surface_reference(node_[i]);
            const double q = hi > lo ? (X(st.axis) - lo)/(hi - lo)*st.strips : 0.0;
            const int l = std::min((int)q, st.strips - 1);
            for(int k=0; k<2; ++k)
            {
                const double h = k==0 ? 1.0 - (q - l) : q - l;
                P_(i, 3*(l + k)) = h;
                P_(i, 3*(l + k) + 1) = h*(X(u) - c(u))/half;
                P_(i, 3*(l + k) + 2) = h*(X(v) - c(v))/half;
            }
        }
        MatX N = P_.transpose()*(W_.asDiagonal()*P_);
        N.diagonal().array() += 1.0e-9*N.diagonal().maxCoeff();
        N_.compute(N);
        MatX F = MatX::Zero(3*ns, 3*nl);
        for(const auto &t : tri_)
        {
            const Vec3 n = area(t);
            for(int a=0; a<3; ++a)
                for(int b=0; b<3; ++b)
                    F.middleRows<3>(3*t[a]) -= (a==b ? 2.0 : 1.0)/12.0*n*P_.row(num[t[b]]);
        }
        s.load_shapes(F, [this] {return amplitudes();});
    }
}

void solid_water::coupled_bodies(std::vector<int> &b) const {s_.coupled_bodies(b);}
void solid_water::coupled_coordinates(std::vector<int> &c) const {s_.coupled_coordinates(c);}

double solid_water::wettable_area() const {return W_.sum();}

void solid_water::kinematics_points(const model &m, const void *source, std::vector<Vec3> &p) const
{
    if(!w_ || w_.get() != source) return;
    std::vector<Vec3> x;
    s_.surface_motion(m, x);
    for(int i : main_) p.push_back(x[node_[i]]);
}

void solid_water::sample(const std::vector<Vec3> &x, double t) const
{
    const int n = (int)node_.size();
    if(sampled_ && std::fabs(t - ts_) < 1.0e-9*(1.0 + std::fabs(t)))
    {
        // still about where the waves were taken (a static solution moves farther)
        double d = 0.0;
        for(int i=0; i<n; ++i) d = std::max(d, (x[i] - xs_[i]).squaredNorm());
        if(d < 0.05*0.05) return;
    }
    xs_ = x;
    ts_ = t;
    sampled_ = true;
    us_.assign(n, Vec3::Zero());
    das_.assign(n, Vec3::Zero());
    ps_.assign(n, 0.0);
    es_.assign(n, 0.0);
    if(!w_) return;
    const int nm = (int)main_.size();
    std::vector<Vec3> y(nm), u(nm), du(nm);
    std::vector<double> p(nm), e(nm);
    for(int i=0; i<nm; ++i) y[i] = x[main_[i]];
    w_->sample(this, 0, y.data(), nm, t, u.data(), du.data(), p.data(), e.data());
    if(!set_.sampled)
    {
        // Wheeler's stretching: the kinematics of z' under the elevation at the point
        std::vector<double> e2(nm);
        for(int i=0; i<nm; ++i)
        {
            const double z = y[i](2) - e[i];
            y[i](2) = std::min(!set_.wheeler ? y[i](2) : set_.depth > 0.0 ? z*set_.depth/(set_.depth + e[i]) : z, 0.0);
        }
        w_->sample(this, 0, y.data(), nm, t, u.data(), du.data(), p.data(), e2.data());
    }
    for(int i=0; i<nm; ++i)
    {
        const int k = main_[i];
        us_[k] = u[i];
        das_[k] = du[i];
        ps_[k] = p[i];
        es_[k] = e[i];
    }
    for(const auto &q : mid_)
    {
        us_[q[0]] = 0.5*(us_[q[1]] + us_[q[2]]);
        das_[q[0]] = 0.5*(das_[q[1]] + das_[q[2]]);
        ps_[q[0]] = 0.5*(ps_[q[1]] + ps_[q[2]]);
        es_[q[0]] = 0.5*(es_[q[1]] + es_[q[2]]);
    }
}

void solid_water::nodal(const model &m, double t, std::vector<Vec3> &F, double *wet) const
{
    const int n = (int)node_.size(), ns = s_.nsurface();
    const bool morison = set_.D > 0.0 && (set_.Ca != 0.0 || set_.Cd != 0.0);
    std::vector<Vec3> xa, va, aa;
    s_.surface_motion(m, xa, morison ? &va : nullptr, morison ? &aa : nullptr);
    std::vector<Vec3> x(n);
    std::vector<int> num(ns, -1);
    for(int i=0; i<n; ++i) {x[i] = xa[node_[i]]; num[node_[i]] = i;}
    sample(x, t);
    const Vec3 ax = s_.frame(m)*axis_;
    const auto across = [&](const Vec3 &q) -> Vec3 {return q - ax.dot(q)*ax;};
    std::vector<double> p(n), h(n);
    std::vector<Vec3> G(morison ? n : 0);
    const Mat3 R = s_.frame(m);
    for(int i=0; i<n; ++i)
    {
        h[i] = x[i](2) - es_[i];                 // > 0: above the water
        p[i] = set_.rho*(ps_[i] - set_.g*x[i](2));
        if(morison)
        {
            const Vec3 w = across(us_[i] - va[node_[i]]);
            G[i] = 0.5*set_.rho*set_.Ca*set_.D*across(aa[node_[i]] - das_[i]) - set_.rho*set_.Cd/M_PI*w.norm()*w;
        }
        pn_(i) = h[i] < 0.0 ? p[i] + (morison ? G[i].dot(R*nref_[i]) : 0.0) : 0.0;
    }
    F.assign(ns, Vec3::Zero());
    double area = 0.0;
    for(const auto &q : tri_)
    {
        const int a[3] = {num[q[0]], num[q[1]], num[q[2]]};
        const Vec3 y[3] = {x[a[0]], x[a[1]], x[a[2]]};
        const double hf[3] = {h[a[0]], h[a[1]], h[a[2]]};
        if(hf[0] >= 0.0 && hf[1] >= 0.0 && hf[2] >= 0.0) continue;
        const Vec3 nA = 0.5*(y[1] - y[0]).cross(y[2] - y[0]);
        double pf[3];
        for(int k=0; k<3; ++k)
        {
            pf[k] = p[a[k]];
            if(morison) pf[k] += G[a[k]].dot(nA)/nA.norm();
        }
        Vec3 f[3];
        area += wet_triangle(y, pf, hf, f);
        for(int b=0; b<3; ++b) F[q[b]] += f[b];
    }
    if(wet) *wet = area;
}

VecX solid_water::amplitudes() const
{
    return N_.solve(P_.transpose()*W_.cwiseProduct(pn_));
}

void solid_water::eval(const model &m, double t, VecX &f) const
{
    std::vector<Vec3> F;
    nodal(m, t, F, nullptr);
    s_.add_surface_forces(m, F, f);
}

void solid_water::force(const model &m, double t, const Vec3 &c, Vec3 &F, Vec3 &M, double &area) const
{
    std::vector<Vec3> q, x;
    nodal(m, t, q, &area);
    s_.surface_motion(m, x);
    F.setZero();
    M.setZero();
    for(size_t k=0; k<q.size(); ++k) {F += q[k]; M += (x[k] - c).cross(q[k]);}
}

void solid_water::channel_names(std::vector<std::string> &n) const
{
    for(const char *c : {"Fx", "Fy", "Fz", "Mx", "My", "Mz", "area"}) n.push_back(name_ + "_" + c);
}

void solid_water::channel_values(const model &m, double t, std::vector<double> &v) const
{
    Vec3 F, M;
    double A = 0.0;
    force(m, t, s_.frame_origin(m), F, M, A);
    for(int k=0; k<3; ++k) v.push_back(F(k));
    for(int k=0; k<3; ++k) v.push_back(M(k));
    v.push_back(A);
}

}
