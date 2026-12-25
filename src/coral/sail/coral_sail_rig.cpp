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
#include"coral/sail/coral_sail_rig.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

sail_rig::sail_rig(net_system &net, const model &m, int body, const std::string &name, const sail_sections &shape, const sail_cloth_spec &p)
    : net_(net), name_(name), p_(p)
{
    if(p.battens > p.rows - 1) throw std::runtime_error("sail_cloth " + name + ": more battens than rows of cloth");
    if(p.rows < 2 || p.cols < 2) throw std::runtime_error("sail_cloth " + name + ": at least 2 rows and 2 cols");
    const int R = p.rows, C = p.cols, M = C + 1;
    net.set_carrier(body);
    Vec3 root, tip;
    sail_axis(shape, 0.25, root, tip);
    std::vector<double> eta;
    for(int r=0; r<=R; ++r) eta.push_back(double(r)/R);
    const sail_cloth g = make_cloth(shape, root, tip, eta, C);

    net_mesh mesh;
    id_.assign((R + 1)*M, -1);
    std::vector<int> local((R + 1)*M, -1);
    double big = 0.0;
    for(int r=0; r<=R; ++r) big = std::max(big, (g.chord[r*M + C] - g.chord[r*M]).norm());
    for(int r=0; r<=R; ++r)
    {
        // the head of a jib or a short headboard: its cells would be too slender
        const bool point = (g.chord[r*M + C] - g.chord[r*M]).norm() < 0.05*big;
        if(point && r != 0 && r != R) throw std::runtime_error("sail_cloth " + name + ": a section without chord between foot and head");
        for(int c=0; c<=C; ++c)
        {
            const int i = r*M + c;
            if(point && c > 0) {local[i] = local[r*M]; continue;}
            local[i] = (int)mesh.x.size();
            mesh.x.push_back(g.chord[i] + g.camber[i]);
        }
    }
    for(int r=0; r<R; ++r)
        for(int c=0; c<C; ++c)
        {
            net_mesh::panel q;
            q.n = {local[r*M + c], local[r*M + c + 1], local[(r+1)*M + c + 1], local[(r+1)*M + c]};
            if(q.n[2]==q.n[3]) {q.np = 3; q.n[3] = q.n[0];}
            else if(q.n[0]==q.n[1]) {q.np = 3; q.n = {q.n[0], q.n[2], q.n[3], q.n[0]};}
            mesh.panels.push_back(q);
        }
    std::vector<int> nodes;
    for(const Vec3 &x : mesh.x) nodes.push_back(net.add_node(x));
    for(size_t i=0; i<id_.size(); ++i) id_[i] = nodes[local[i]];

    const bool stay = p.stay_EA > 0.0;
    for(int r=0; r<=R; ++r)
    {
        const bool end = r==0 || r==R;
        if(end || (p.luff && !stay)) net.fix_node(m, node(r, 0), body);
        if(p.leech && node(r, C) != node(r, 0)) net.fix_node(m, node(r, C), body);
    }
    if(p.foot) for(int c=1; c<=C; ++c) if(node(0, c) != node(0, 0)) net.fix_node(m, node(0, c), body);

    cloth_props q;
    q.Et = p.Et; q.nu = p.nu; q.mass = p.mass; q.beta = p.beta; q.sag = p.sag;
    q.Cdn = q.Cdt = q.Ca = 0.0;
    q.slack = 1.0e-4;
    part_ = net.add_cloth(mesh, q, name + "_cloth", nodes);
    wall_ = net.set_wall(part_);
    if(stay)
    {
        rope_props s;
        s.EA = p.stay_EA; s.mass = p.stay_mass; s.d = s.D = 0.0; s.beta = p.beta;
        std::vector<int> l;
        for(int r=0; r<=R; ++r) l.push_back(node(r, 0));
        net.add_rope_along(l, s, p.stay_T/p.stay_EA, name + "_stay");
    }
    // the battens, and with them a head that has a chord on its headboard
    for(int b=1; b<=(p.battens ? p.battens + 1 : 0); ++b)
    {
        const int r = (int)std::lround(double(b)*R/(p.battens + 1));
        if(r < 1 || node(r, 0)==node(r, C)) continue;
        rope_props s;
        s.EI = p.batten_EI; s.mass = p.batten_mass; s.d = s.D = 0.0; s.beta = p.beta; s.compression = true;
        s.EA = 0.2*p.Et*(eta[1] - eta[0])*(tip - root).norm();       // along it soft against the cloth beside it
        std::vector<int> l;
        for(int c=0; c<=C; ++c) l.push_back(node(r, c));
        net.add_rope_along(l, s, 0.0, name + (r==R ? std::string("_headboard") : "_batten" + std::to_string(b)));
    }
    if(p.boom_EA > 0.0)
    {
        rope_props s;
        s.EA = p.boom_EA; s.mass = p.boom_mass; s.d = s.D = 0.0; s.beta = p.beta; s.compression = true;
        net.add_rope_along({node(0, 0), clew()}, s, 0.0, name + "_boom");
    }

    // the wall's numbering of nodes and triangles, on the grid
    const std::vector<int> &wn = net.wall_nodes(wall_);
    wid_.assign(id_.size(), -1);
    for(size_t i=0; i<id_.size(); ++i)
        for(size_t k=0; k<wn.size(); ++k)
            if(wn[k]==id_[i]) wid_[i] = (int)k;
    for(const auto &t : net.wall_triangles(wall_))
    {
        // the grid indices of one cell: the head of a jib has several
        tri_t a;
        int c0 = 0, k0 = 0;
        for(int i=0; i<3; ++i)
        {
            a.g[i] = (int)(std::find(wid_.begin(), wid_.end(), t[i]) - wid_.begin());
            const bool many = std::count(wid_.begin(), wid_.end(), t[i]) > 1;
            if(!many) {c0 += a.g[i]%M; ++k0;}
        }
        for(int i=0; i<3; ++i)
            if(std::count(wid_.begin(), wid_.end(), t[i]) > 1 && k0 > 0) a.g[i] = a.g[i] - a.g[i]%M + (c0 + k0/2)/k0;
        tri_.push_back(a);
    }
}

void sail_rig::add_sheet(const model &m, const std::string &name, int body, const Vec3 &x, double EA, double L,
                         const std::vector<double> &t, const std::vector<double> &Lt, double mass)
{
    const int a = net_.add_node(m, body, x);
    rope_props s;
    s.EA = EA; s.mass = mass; s.d = s.D = 0.0; s.beta = 2.0e-3;
    sheet_t q;
    q.part = net_.add_rope(clew(), a, 1, s, t.empty() ? L : Lt.front(), name);
    q.t = t;
    q.L = Lt;
    sheets_.push_back(q);
}

void sail_rig::lengths(double t)
{
    for(const sheet_t &q : sheets_)
    {
        if(q.t.empty()) continue;
        size_t i = std::upper_bound(q.t.begin(), q.t.end(), t) - q.t.begin();
        const double L = i==0 ? q.L.front() : i==q.t.size() ? q.L.back()
                       : q.L[i-1] + (q.L[i] - q.L[i-1])*(t - q.t[i-1])/(q.t[i] - q.t[i-1]);
        net_.set_rope_length(q.part, L);
    }
}

void sail_rig::rows(const model &m, sail_sections &x, sail_sections &v) const
{
    const int M = p_.cols + 1;
    x.assign(p_.rows + 1, std::vector<Vec3>(M));
    v = x;
    for(int r=0; r<=p_.rows; ++r)
        for(int c=0; c<M; ++c)
        {
            x[r][c] = net_.position(m, id_[r*M + c]);
            v[r][c] = net_.velocity(m, id_[r*M + c]);
        }
}

void sail_rig::set_air(const model &m, double t, double rho, const sail_sheet &o, const Vec3 &U, bool steady)
{
    lengths(t);
    const int M = p_.cols + 1, R = p_.rows;
    sail_sections x, v;
    rows(m, x, v);
    const std::vector<double> e = sail_stations(x);
    // the place of the nodes along the chord
    std::vector<double> u(id_.size());
    std::vector<double> chord(R + 1);
    for(int r=0; r<=R; ++r)
    {
        const Vec3 c = x[r].back() - x[r].front();
        chord[r] = c.norm();
        for(int k=0; k<M; ++k)
            u[r*M + k] = chord[r] > 1.0e-9 ? std::clamp((x[r][k] - x[r].front()).dot(c)/c.squaredNorm(), 0.0, 1.0) : double(k)/(M-1);
    }
    // the area vectors of the nodes, towards s x x_c as the panels
    const size_t nw = net_.wall_nodes(wall_).size();
    std::vector<Vec3> f(nw, Vec3::Zero()), an(nw, Vec3::Zero());
    std::vector<double> A(nw, 0.0);
    for(const tri_t &q : tri_)
    {
        const Vec3 &a = x[q.g[0]/M][q.g[0]%M], &b = x[q.g[1]/M][q.g[1]%M], &c = x[q.g[2]/M][q.g[2]%M];
        const Vec3 n = -o.sgn*0.5*(b - a).cross(c - a);
        for(int i=0; i<3; ++i)
        {
            an[wid_[q.g[i]]] += n/3.0;
            A[wid_[q.g[i]]] += n.norm()/3.0;
        }
    }
    // the force of every panel of the lattice, spread over it, to the nodes of the cells it lies in (bilinear shares): their
    // sum is that of the panels
    const int S = 4;
    for(int k=0; k<o.ns; ++k)
    {
        const double e0 = 0.5*(1.0 - std::cos(M_PI*k/o.ns)), e1 = 0.5*(1.0 - std::cos(M_PI*(k + 1.0)/o.ns));
        for(int l=0; l<S; ++l)
        {
            const double y = e0 + (l + 0.5)/S*(e1 - e0);
            int r = 0;
            while(r+1 < R && y > e[r+1]) ++r;
            const double a = std::clamp((y - e[r])/(e[r+1] - e[r]), 0.0, 1.0);
            for(int j=0; j<o.nc; ++j)
            {
                const Vec3 F = o.dp[k*o.nc + j]*o.area[k*o.nc + j]/(S*S)*o.normal[k*o.nc + j];
                for(int q=0; q<S; ++q)
                {
                    const double w = (j + (q + 0.5)/S)/o.nc;
                    for(int h=0; h<2; ++h)
                    {
                        const double *z = &u[(r+h)*M];
                        int c = 0;
                        while(c+2 < M && w > z[c+1]) ++c;
                        const double b = z[c+1] > z[c] ? std::clamp((w - z[c])/(z[c+1] - z[c]), 0.0, 1.0) : 0.5;
                        f[wid_[(r+h)*M + c]] += (h ? a : 1.0 - a)*(1.0 - b)*F;
                        f[wid_[(r+h)*M + c + 1]] += (h ? a : 1.0 - a)*b*F;
                    }
                }
            }
        }
    }
    // what is not a pressure: forwards on the luff, the rest over the row
    for(int k=0; k<o.ns; ++k)
    {
        int r = 0;
        while(r+1 < R && o.eta[k] > e[r+1]) ++r;
        const double a = std::clamp((o.eta[k] - e[r])/(e[r+1] - e[r]), 0.0, 1.0);
        Vec3 fw = (1.0-a)*(x[r].front() - x[r].back()) + a*(x[r+1].front() - x[r+1].back());
        if(fw.norm() > 1.0e-9) fw.normalize();
        const Vec3 s = std::max(o.rest[k].dot(fw), 0.0)*fw, d = o.rest[k] - s;
        for(int i=0; i<2; ++i)
        {
            const double w = i ? a : 1.0 - a;
            f[wid_[(r+i)*M]] += w*s;
            for(int c=0; c<M; ++c) f[wid_[(r+i)*M + c]] += w*d/M;
        }
    }

    const bool first = load_.f.empty();
    if(steady)
    {
        // Aitken's relaxation; a change between the static and the time-dependent use starts anew
        if(!first && was_static_)
        {
            std::vector<Vec3> d(nw);
            double a = 0.0, b = 0.0;
            for(size_t i=0; i<nw; ++i)
            {
                d[i] = f[i] - load_.f[i];
                if(!res_.empty()) {a += res_[i].dot(d[i] - res_[i]); b += (d[i] - res_[i]).squaredNorm();}
            }
            // (the same state asked for twice leaves it as it is)
            if(!res_.empty() && b > 0.0) omega_ = std::clamp(-omega_*a/b, 0.1, 1.5);
            else if(res_.empty()) omega_ = 0.5;
            for(size_t i=0; i<nw; ++i) f[i] = load_.f[i] + omega_*d[i];
            res_ = d;
        }
        else {res_.clear(); omega_ = 0.5;}
    }
    was_static_ = steady;
    load_.f = f;
    load_.C.assign(nw, Mat3::Zero());
    load_.M.assign(nw, Mat3::Zero());
    load_.v.assign(nw, Vec3::Zero());
    const double C = M_PI*rho*U.norm();
    // a chord that turns in the flow: the mass of the air beside it takes up U dv/dx, a force at mid-chord; the change of the velocity
    // along the chord acts on the flow as camber, a couple that brings that force to three quarters of the chord (Theodorsen). The
    // lattice has the couple of its own, the sections do not
    std::vector<Vec3> turn(R + 1, Vec3::Zero());
    const double big = *std::max_element(chord.begin(), chord.end());
    if(!steady)
        for(int r=0; r<=R; ++r)
        {
            if(chord[r] < 0.05*big) continue;
            double um = 0.0, s2 = 0.0;
            Vec3 vm = Vec3::Zero(), sv = Vec3::Zero();
            for(int c=0; c<M; ++c) {um += u[r*M + c]/M; vm += v[r][c]/M;}
            for(int c=0; c<M; ++c)
            {
                const double d = (u[r*M + c] - um)*chord[r];
                s2 += d*d;
                sv += d*(v[r][c] - vm);
            }
            if(s2 > 0.0) turn[r] = U.dot(x[r].back() - x[r].front())/chord[r]*sv/s2;
        }
    for(size_t i=0; i<id_.size(); ++i)
    {
        const int k = wid_[i], r = (int)i/M, c = (int)i%M;
        const double S = an[k].norm();
        if(!(S > 0.0)) continue;
        const Vec3 n = an[k]/S;
        const double xi = 2.0*u[i] - 1.0;
        load_.v[k] = v[r][c];
        load_.C[k] = C*A[k]*n*n.transpose();
        const double ma = rho*chord[r]*std::sqrt(std::max(0.0, 1.0 - xi*xi))*A[k];
        load_.M[k] = ma*n*n.transpose();
        load_.f[k] -= ma*(o.section_moment ? 1.0 + 2.0*xi : 1.0)*turn[r].dot(n)*n;
    }
    net_.set_wall_load(wall_, load_);
}

void sail_rig::save_state(std::vector<double> &s) const
{
    for(const sheet_t &q : sheets_) s.push_back(net_.rope_length(q.part));
    s.push_back((double)load_.f.size());
    for(size_t i=0; i<load_.f.size(); ++i)
    {
        s.insert(s.end(), load_.f[i].data(), load_.f[i].data() + 3);
        s.insert(s.end(), load_.v[i].data(), load_.v[i].data() + 3);
        s.insert(s.end(), load_.C[i].data(), load_.C[i].data() + 9);
        s.insert(s.end(), load_.M[i].data(), load_.M[i].data() + 9);
    }
}

bool sail_rig::load_state(const std::vector<double> &s, size_t &k)
{
    if(k + sheets_.size() + 1 > s.size()) return false;
    for(const sheet_t &q : sheets_) net_.set_rope_length(q.part, s[k++]);
    const size_t n = (size_t)s[k++];
    if(n != net_.wall_nodes(wall_).size() || k + 24*n > s.size()) return false;
    load_.f.resize(n); load_.v.resize(n); load_.C.resize(n); load_.M.resize(n);
    auto get = [&](double *d, int c) {for(int i=0; i<c; ++i) d[i] = s[k++];};
    for(size_t i=0; i<n; ++i)
    {
        get(load_.f[i].data(), 3);
        get(load_.v[i].data(), 3);
        get(load_.C[i].data(), 9);
        get(load_.M[i].data(), 9);
    }
    was_static_ = false;
    net_.set_wall_load(wall_, load_);
    return true;
}

}
