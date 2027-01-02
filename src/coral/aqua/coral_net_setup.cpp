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

#include"coral/aqua/coral_net.h"
#include"coral/mooring/coral_catenary.h"
#include"coral/aqua/coral_net_shield.h"
#include"coral/aqua/coral_biofouling.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<map>
#include<set>
#include<stdexcept>

namespace coral
{

net_system::net_system(std::shared_ptr<const wave_kinematics> waves, double rho, double g, const std::string &name)
    : name_(name), waves_(std::move(waves)), rho_(rho), g_(g)
{
}

net_system::~net_system()
{
    if(shield_) shield_->remove(this);
}

int net_system::add_node(const Vec3 &x)
{
    if(finished_) throw std::runtime_error("net " + name_ + ": nodes are added before finish()");
    node_t n;
    n.x0 = x;
    node_.push_back(n);
    return (int)node_.size() - 1;
}

int net_system::add_node(const model &m, int body, const Vec3 &x)
{
    const int i = add_node(x);
    fix_node(m, i, body);
    return i;
}

void net_system::fix_node(const model &m, int i, int body)
{
    if(finished_) throw std::runtime_error("net " + name_ + ": nodes are fixed before finish()");
    node_t &n = node_[i];
    n.body = body < 0 ? -1 : body;
    if(body >= 0) n.s = m.body(body).to_body(n.x0);
}

int net_system::find_node(const Vec3 &x, double tol) const
{
    int k = -1;
    double d = tol;
    for(int i=0; i<(int)node_.size(); ++i)
    {
        const double r = (node_[i].x0 - x).norm();
        if(r <= d) {d = r; k = i;}
    }
    return k;
}

int net_system::add_net(const net_mesh &mesh, const net_props &p, const std::string &name, int *node0)
{
    if(!(p.l > 0.0) || !(p.screen.d > 0.0) || !(p.screen.Sn > 0.0) || p.screen.Sn >= 1.0 || !(p.EA > 0.0))
        throw std::runtime_error("net " + name + ": twine diameter, bar length and stiffness > 0, solidity between 0 and 1");
    const int i0 = (int)node_.size(), ip = (int)nprop_.size();
    for(const Vec3 &x : mesh.x) add_node(x);
    nprop_.push_back(p);
    part_t q;
    q.name = name;
    q.k = kind::net;
    q.p0 = (int)panel_.size();
    for(const auto &s : mesh.panels)
    {
        panel_t a;
        a.np = s.np;
        for(int k=0; k<4; ++k) a.n[k] = i0 + s.n[k];
        a.part = (int)part_.size();
        a.prop = ip;
        a.where = s.part;
        a.A0 = net_mesh::area(s, mesh.x).norm()*(1.0 + p.sag)*(1.0 + p.sag);
        if(!(a.A0 > 0.0)) throw std::runtime_error("net " + name + ": a panel without area");
        panel_.push_back(a);
    }
    q.p1 = (int)panel_.size();
    q.b0 = (int)bar_.size();
    for(const auto &s : mesh.bars)
    {
        bar_t b;
        b.a = i0 + s.a;
        b.b = i0 + s.b;
        b.part = (int)part_.size();
        b.L0 = (mesh.x[s.b] - mesh.x[s.a]).norm()*(1.0 + p.sag);
        b.n = std::max(s.width/p.l, 1.0e-6);
        b.EA = p.EA*b.n;
        b.k2 = p.k2;
        b.beta = p.beta;
        b.T_break = p.T_break;
        bar_.push_back(b);
    }
    q.b1 = (int)bar_.size();
    q.c0 = q.c1 = (int)cloth_.size();
    for(int k : mesh.top) q.top.push_back(i0 + k);
    std::sort(q.top.begin(), q.top.end());
    q.closed = mesh.closed;
    q.mesh = mesh;
    for(auto &s : q.mesh.panels) for(int &k : s.n) k += i0;
    for(int &k : q.mesh.top) k += i0;
    for(int &k : q.mesh.bottom) k += i0;
    if(q.mesh.centre >= 0) q.mesh.centre += i0;
    if(node0) *node0 = i0;
    part_.push_back(q);
    return (int)part_.size() - 1;
}

namespace
{
    void rope_bar(net_system::bar_t &b, const rope_props &p)
    {
        const double A = 0.25*M_PI*p.d*p.d;
        b.EA = p.EA;
        b.k2 = p.k2;
        b.beta = p.beta;
        b.T_break = p.T_break;
        b.D = p.D >= 0.0 ? p.D : p.d;
        b.Cdn = p.Cdn;
        b.Cdt = p.Cdt;
        b.V = A*b.L0;
        b.Ca = p.Ca;
        b.r = p.r_contact;
        b.compression = p.compression;
    }
}

int net_system::add_rope(int a, int b, int n, const rope_props &p, double L, const std::string &name)
{
    if(n < 1) throw std::runtime_error("rope " + name + ": at least one segment");
    if(a==b) throw std::runtime_error("rope " + name + ": both ends at one node");
    const Vec3 xa = node_[a].x0, xb = node_[b].x0;
    if(L < 0.0) L = (xb - xa).norm();
    if(!(L > 0.0) || !(p.EA > 0.0) || p.mass < 0.0) throw std::runtime_error("rope " + name + ": length and EA > 0, mass >= 0");
    part_t q;
    q.name = name;
    q.k = kind::rope;
    q.p0 = q.p1 = (int)panel_.size();
    q.c0 = q.c1 = (int)cloth_.size();
    q.b0 = (int)bar_.size();
    const int ip = (int)part_.size();
    int last = a;
    for(int i=1; i<=n; ++i)
    {
        const int k = i==n ? b : add_node(xa + (xb - xa)*((double)i/n));
        bar_t r;
        r.a = last;
        r.b = k;
        r.part = ip;
        r.L0 = L/n;
        rope_bar(r, p);
        r.mass = p.mass*r.L0;
        bar_.push_back(r);
        last = k;
    }
    q.b1 = (int)bar_.size();
    if(p.EI > 0.0)
        for(int i=q.b0; i+1<q.b1; ++i) bend_.push_back({bar_[i].a, bar_[i].b, bar_[i+1].b, p.EI*n/L});
    part_.push_back(q);
    return ip;
}

void net_system::drape(int k)
{
    const part_t &q = part_[k];
    if(q.k != kind::rope || q.b1 - q.b0 < 2) return;
    std::vector<int> n{bar_[q.b0].a};
    double L = 0.0, m = 0.0, V = 0.0;
    for(int b=q.b0; b<q.b1; ++b) {n.push_back(bar_[b].b); L += bar_[b].L0; m += bar_[b].mass; V += bar_[b].V;}
    const Vec3 xa = node_[n.front()].x0, xb = node_[n.back()].x0;
    const double w = g_*(m - rho_*V)/L;
    if((xb - xa).norm() > (1.0 - 1.0e-6)*L || std::fabs(w)*L < 1.0e-9) return;
    // the catenary hangs between its lower and its upper end; a buoyant rope turned upside down
    const double s = w > 0.0 ? 1.0 : -1.0;
    const bool up = s*(xb(2) - xa(2)) >= 0.0;
    const Vec3 lo = up ? xa : xb, hi = up ? xb : xa;
    const double r = std::hypot(hi(0) - lo(0), hi(1) - lo(1));
    if(r < 1.0e-3*L) return;
    catenary_line c;
    c.L = L;
    c.w = std::fabs(w);
    c.EA = bar_[q.b0].EA;
    const bool floor = bed_ && std::fabs(lo(2) - bed_->z(lo(0), lo(1))) < 0.01*L && s > 0.0;
    c.CB = floor ? 0.0 : -1.0;
    double H = 0.0, W = 0.0;
    if(!catenary_solve(c, r, s*(hi(2) - lo(2)), H, W) || !(H > 0.0)) return;
    for(size_t i=1; i+1<n.size(); ++i)
    {
        double x = 0.0, z = 0.0;
        catenary_profile(c, H, W, up ? L*i/(n.size() - 1) : L*(1.0 - (double)i/(n.size() - 1)), x, z);
        node_[n[i]].x0 = lo + Vec3((hi(0) - lo(0))*x/r, (hi(1) - lo(1))*x/r, s*z);
    }
}

int net_system::add_rope_along(const std::vector<int> &nodes, const rope_props &p, double strain, const std::string &name)
{
    if(nodes.size() < 2) throw std::runtime_error("rope " + name + ": at least two nodes");
    if(!(p.EA > 0.0) || p.mass < 0.0 || strain <= -1.0) throw std::runtime_error("rope " + name + ": EA > 0, mass >= 0, strain > -1");
    part_t q;
    q.name = name;
    q.k = kind::rope;
    q.p0 = q.p1 = (int)panel_.size();
    q.c0 = q.c1 = (int)cloth_.size();
    q.b0 = (int)bar_.size();
    const int ip = (int)part_.size();
    double L = 0.0;
    for(size_t i=0; i+1<nodes.size(); ++i)
    {
        bar_t r;
        r.a = nodes[i];
        r.b = nodes[i+1];
        r.part = ip;
        r.L0 = (node_[r.b].x0 - node_[r.a].x0).norm()/(1.0 + strain);
        if(!(r.L0 > 0.0)) throw std::runtime_error("rope " + name + ": two nodes at the same place");
        rope_bar(r, p);
        r.mass = p.mass*r.L0;
        bar_.push_back(r);
        L += r.L0;
    }
    q.b1 = (int)bar_.size();
    if(p.EI > 0.0)
        for(int i=q.b0; i+1<q.b1; ++i) bend_.push_back({bar_[i].a, bar_[i].b, bar_[i+1].b, p.EI*(q.b1 - q.b0)/L});
    part_.push_back(q);
    return ip;
}

double net_system::rope_length(int part) const
{
    double L = 0.0;
    for(int i=part_[part].b0; i<part_[part].b1; ++i) L += bar_[i].L0;
    return L;
}

void net_system::set_rope_length(int part, double L)
{
    if(!(L > 0.0)) throw std::runtime_error("rope " + part_[part].name + ": its length must be positive");
    const double f = L/rope_length(part);
    for(int i=part_[part].b0; i<part_[part].b1; ++i) bar_[i].L0 *= f;
}

int net_system::add_bar(int a, int b, const rope_props &p, double L0)
{
    // in the part made last (a net with ropes sewn on it), or a part of its own
    if(part_.empty())
    {
        part_t q;
        q.name = name_;
        q.k = kind::rope;
        part_.push_back(q);
    }
    bar_t r;
    r.a = a;
    r.b = b;
    r.part = (int)part_.size() - 1;
    r.L0 = L0 > 0.0 ? L0 : (node_[b].x0 - node_[a].x0).norm();
    if(!(r.L0 > 0.0)) throw std::runtime_error("net " + name_ + ": a bar without length");
    rope_bar(r, p);
    r.mass = p.mass*r.L0;
    bar_.push_back(r);
    part_.back().b1 = (int)bar_.size();
    return (int)bar_.size() - 1;
}

int net_system::add_cloth(const net_mesh &mesh, const cloth_props &p, const std::string &name, std::vector<int> nodes)
{
    if(!(p.Et > 0.0) || p.mass < 0.0 || !(p.rho > 0.0) || p.nu < 0.0 || p.nu >= 0.5)
        throw std::runtime_error("cloth " + name + ": Et and rho > 0, mass >= 0, 0 <= nu < 0.5");
    if(nodes.empty())
        for(const Vec3 &x : mesh.x) nodes.push_back(add_node(x));
    if(nodes.size() != mesh.x.size()) throw std::runtime_error("cloth " + name + ": one node for each node of the mesh");
    const int ip = (int)cprop_.size();
    cprop_.push_back(p);
    part_t q;
    q.name = name;
    q.k = kind::cloth;
    q.p0 = q.p1 = (int)panel_.size();
    q.b0 = q.b1 = (int)bar_.size();
    q.c0 = (int)cloth_.size();
    auto tri = [&](int a, int b, int c)
    {
        cloth_t e;
        e.n[0] = nodes[a]; e.n[1] = nodes[b]; e.n[2] = nodes[c];
        e.part = (int)part_.size();
        e.prop = ip;
        const Vec3 d1 = (mesh.x[b] - mesh.x[a])*(1.0 + p.sag), d2 = (mesh.x[c] - mesh.x[a])*(1.0 + p.sag);
        const Vec3 nn = d1.cross(d2);
        e.A0 = 0.5*nn.norm();
        if(!(e.A0 > 0.0)) throw std::runtime_error("cloth " + name + ": a triangle without area");
        // the rest shape in its own plane
        const Vec3 e1 = d1.normalized(), e2 = nn.normalized().cross(e1);
        Eigen::Matrix2d D;
        D << d1.dot(e1), d2.dot(e1), d1.dot(e2), d2.dot(e2);
        e.Di = D.inverse();
        cloth_.push_back(e);
    };
    int alt = 0;
    for(const auto &s : mesh.panels)
    {
        if(s.np==3) {tri(s.n[0], s.n[1], s.n[2]); continue;}
        // the diagonals of neighbouring quads alternate: no preferred direction
        if((alt++)%2 == 0) {tri(s.n[0], s.n[1], s.n[2]); tri(s.n[0], s.n[2], s.n[3]);}
        else {tri(s.n[0], s.n[1], s.n[3]); tri(s.n[1], s.n[2], s.n[3]);}
    }
    q.c1 = (int)cloth_.size();
    q.closed = mesh.closed;
    for(int k : mesh.top) q.top.push_back(nodes[k]);
    q.mesh = mesh;
    for(auto &s : q.mesh.panels) for(int &k : s.n) k = nodes[k];
    for(int &k : q.mesh.top) k = nodes[k];
    for(int &k : q.mesh.bottom) k = nodes[k];
    if(q.mesh.centre >= 0) q.mesh.centre = nodes[q.mesh.centre];
    part_.push_back(q);
    return (int)part_.size() - 1;
}

void net_system::add_weight(int node, const weight_props &w)
{
    if(w.mass < 0.0 || w.volume < 0.0 || w.CdA < 0.0) throw std::runtime_error("net " + name_ + ": mass, volume and CdA of a weight >= 0");
    weight_.push_back(w);
    weight_node_.push_back(node);
}

void net_system::set_current_profile(const std::vector<double> &z, const std::vector<Vec3> &u)
{
    if(z.size() != u.size() || z.empty()) throw std::runtime_error("net " + name_ + ": a velocity for each height of the current profile");
    for(size_t k=1; k<z.size(); ++k)
        if(!(z[k] > z[k-1])) throw std::runtime_error("net " + name_ + ": the heights of the current profile must increase");
    cz_ = z;
    cu_ = u;
}

void net_system::set_fouling(int part, std::shared_ptr<const biofouling> f)
{
    if(part < 0 || part >= (int)part_.size() || part_[part].k != kind::net) throw std::runtime_error("net " + name_ + ": biofouling on a net");
    part_[part].foul = std::move(f);
}

void net_system::set_shield(std::shared_ptr<net_shield> s)
{
    shield_ = std::move(s);
    if(shield_) shield_->add(this);
}

// the masses, volumes and areas of the nodes from what hangs on them
void net_system::lump()
{
    for(size_t i=0; i<node_.size(); ++i)
    {
        node_[i].V = node_[i].VCa = node_[i].A = node_[i].m = 0.0;
        node_[i].CdA = 0.0;
    }
    for(size_t k=0; k<panel_.size(); ++k)
    {
        const panel_t &p = panel_[k];
        const net_props &q = nprop_[p.prop];
        for(int i=0; i<p.np; ++i)
        {
            node_t &n = node_[p.n[i]];
            const double A = p.A0/p.np;
            n.m += A*(q.twine_mass() + mf_[k]);
            n.V += A*(q.twine_volume() + vf_[k]);
            n.VCa += A*(q.twine_volume() + vf_[k])*q.Ca;
            n.A += A;
        }
    }
    for(const cloth_t &c : cloth_)
    {
        const cloth_props &q = cprop_[c.prop];
        for(int i : c.n)
        {
            node_t &n = node_[i];
            const double A = c.A0/3.0;
            n.m += A*q.mass;
            n.V += A*q.mass/q.rho;
            n.VCa += A*q.Ca;
            n.A += A;
        }
    }
    for(const bar_t &b : bar_)
    {
        if(b.V <= 0.0 && b.mass <= 0.0) continue;
        for(int i : {b.a, b.b})
        {
            node_[i].m += 0.5*b.mass;
            node_[i].V += 0.5*b.V;
            node_[i].VCa += 0.5*b.V*b.Ca;
            node_[i].A += 0.5*b.D*b.L0;
        }
    }
    for(size_t k=0; k<weight_.size(); ++k)
    {
        const weight_props &w = weight_[k];
        node_t &n = node_[weight_node_[k]];
        n.m += w.mass;
        n.V += w.volume;
        n.VCa += w.volume*w.Ca;
        n.CdA += w.CdA;
        n.A += M_PI*std::pow(0.75*w.volume/M_PI, 2.0/3.0);     // the section of the sphere of its volume (seabed)
    }
}

void net_system::update_fouling(double t)
{
    bool any = false;
    for(size_t k=0; k<panel_.size(); ++k)
    {
        const part_t &q = part_[panel_[k].part];
        if(!q.foul) continue;
        const net_props &p = nprop_[panel_[k].prop];
        double z = 0.0;
        for(int i=0; i<panel_[k].np; ++i) z += xc_[panel_[k].n[i]](2)/panel_[k].np;
        const biofouling::state s = q.foul->at(t, z, p.screen.Sn);
        Sn_[k] = s.Sn;
        df_[k] = std::max(p.screen.d, square_mesh_twine(s.Sn, p.l));
        mf_[k] = s.mass;
        vf_[k] = s.mass/q.foul->density();
        any = true;
    }
    if(any) lump();
}

void net_system::finish(model &m)
{
    if(finished_) throw std::runtime_error("net " + name_ + ": finish() twice");
    const size_t n = node_.size();
    Sn_.resize(panel_.size());
    df_.resize(panel_.size());
    mf_.assign(panel_.size(), 0.0);
    vf_.assign(panel_.size(), 0.0);
    for(size_t k=0; k<panel_.size(); ++k)
    {
        Sn_[k] = nprop_[panel_[k].prop].screen.Sn;
        df_[k] = nprop_[panel_[k].prop].screen.d;
    }
    lump();
    // a free node needs a mass
    std::vector<char> used(n, 0);
    for(const panel_t &p : panel_) for(int i=0; i<p.np; ++i) used[p.n[i]] = 1;
    for(const bar_t &b : bar_) used[b.a] = used[b.b] = 1;
    for(const cloth_t &c : cloth_) for(int i : c.n) used[i] = 1;
    int nfree = 0;
    for(size_t i=0; i<n; ++i)
    {
        node_t &q = node_[i];
        if(q.body != -2) continue;
        if(!used[i]) throw std::runtime_error("net " + name_ + ": node " + std::to_string(i) + " has no net, rope or cloth");
        if(!(q.m > 0.0)) throw std::runtime_error("net " + name_ + ": node " + std::to_string(i) + " has no mass (a rope with mass 0 and no weight)");
        ++nfree;
    }
    if(nfree > 0)
    {
        int c = m.add_coordinates(3*nfree, name_);
        for(node_t &q : node_)
            if(q.body == -2) {q.c = c; c += 3;}
    }
    // the bars with drag, the nodes with their own water sample (weights, buoys)
    for(int b=0; b<(int)bar_.size(); ++b)
        if(bar_[b].D > 0.0 && (bar_[b].Cdn > 0.0 || bar_[b].Cdt > 0.0)) rope_.push_back(b);
    for(const bar_t &b : bar_) contact_ropes_ = contact_ropes_ || b.r > 0.0;
    std::set<int> own;
    for(int i : weight_node_) own.insert(i);
    for(int i : own) {node_[i].own = true; own_.push_back(i);}
    near_.assign(n, {});
    for(int k=0; k<(int)own_.size(); ++k) near_[own_[k]].push_back({3, k});
    auto near = [&](int i, int type, int k) {if(!node_[i].own) near_[i].push_back({type, k});};
    for(int k=0; k<(int)panel_.size(); ++k) for(int i=0; i<panel_[k].np; ++i) near(panel_[k].n[i], 0, k);
    for(int k=0; k<(int)rope_.size(); ++k) {near(bar_[rope_[k]].a, 1, k); near(bar_[rope_[k]].b, 1, k);}
    for(int k=0; k<(int)cloth_.size(); ++k) for(int i : cloth_[k].n) near(i, 2, k);
    // the vertical extent of the nodes for the crossing of the free surface: half their share of the longest bar
    for(size_t i=0; i<n; ++i) node_[i].h = 0.0;
    auto grow = [&](int i, int j) {node_[i].h = std::max(node_[i].h, 0.5*(node_[i].x0 - node_[j].x0).norm());};
    for(const bar_t &b : bar_) {grow(b.a, b.b); grow(b.b, b.a);}
    for(const cloth_t &c : cloth_) for(int i : c.n) for(int j : c.n) grow(i, j);
    for(size_t k=0; k<weight_.size(); ++k)
    {
        const weight_props &w = weight_[k];
        const double h = w.height > 0.0 ? 0.5*w.height : std::cbrt(0.75*w.volume/M_PI);
        if(h > 0.0) node_[weight_node_[k]].h = h;
    }
    for(node_t &q : node_) q.h = std::max(q.h, 1.0e-3);
    x_.resize(n);
    for(size_t i=0; i<n; ++i) x_[i] = node_[i].x0;
    xc_ = x_;
    cover_.assign(panel_.size(), 0);
    for(int k : covered_) cover_[k] = 1;
    sh_.assign(panel_.size(), 1.0);
    cd_.assign(panel_.size(), 0.0);
    wear_.assign(part_.size(), 0.0);
    if(!bags_.empty()) bag_init(m);
    finished_ = true;
}

void net_system::displace(model &m, const Vec3 &p, const Mat3 &R, const Vec3 &d) const
{
    for(const node_t &n : node_)
        if(n.c >= 0) m.cq.segment<3>(n.c) = p + d + R*(n.x0 - p) - n.x0;
}

void net_system::carry_along(model &m) const
{
    if(carrier_ < 0) return;
    const rigid_body &b = m.body(carrier_);
    for(size_t i=0; i<node_.size(); ++i)
        if(node_[i].body == -2 && node_[i].c >= 0) m.cv.segment<3>(node_[i].c) = b.point_velocity(b.to_body(position(m, (int)i)));
}

void net_system::initialize(const model &m, double t0)
{
    if(!finished_) throw std::runtime_error("net " + name_ + ": finish() was not called");
    state(m);
    xc_ = x_;
    ++gen_;
    update_fouling(t0);
    v_.assign(node_.size(), Vec3::Zero());
    find_contacts();
    start_wakes(t0);
}

// the drag coefficients of the panels at rest at xc_ and the wake factors that follow from them, in turns
void net_system::start_wakes(double t)
{
    if(!shield_ || two_way_) return;
    for(int it=0; it<3; ++it)
    {
        x_ = xc_;
        v_.assign(node_.size(), Vec3::Zero());
        assemble(t, nullptr, nullptr, nullptr, false);
        shield_->update(*this, t);
        ++gen_;
    }
}

// for the wakes on other nets, before the first evaluation of this one
void net_system::first_cd(double t)
{
    if(panel_.empty() || *std::max_element(cd_.begin(), cd_.end()) > 0.0) return;
    x_ = xc_;
    v_.assign(node_.size(), Vec3::Zero());
    assemble(t, nullptr, nullptr, nullptr, false);
    ++gen_;
}

void net_system::static_mode(const model &m, double t, bool on)
{
    static_ = on;
    if(!on) return;
    // the wakes of the configuration it starts from stand during the static solution
    state(m);
    xc_ = x_;
    ++gen_;
    start_wakes(t);
    sh_static_ = sh_;
}

bool net_system::static_refresh(const model &m, double t)
{
    if(!shield_ || two_way_) return false;
    state(m);
    xc_ = x_;
    ++gen_;
    start_wakes(t);
    double d = 0.0;
    for(size_t k=0; k<sh_.size() && k<sh_static_.size(); ++k) d = std::max(d, std::fabs(sh_[k] - sh_static_[k]));
    return d > 5.0e-3;
}

void net_system::coupled_bodies(std::vector<int> &b) const
{
    for(const node_t &n : node_) if(n.body >= 0) b.push_back(n.body);
    std::sort(b.begin(), b.end());
    b.erase(std::unique(b.begin(), b.end()), b.end());
}

void net_system::coupled_coordinates(std::vector<int> &c) const
{
    for(const node_t &n : node_) if(n.c >= 0) for(int k=0; k<3; ++k) c.push_back(n.c + k);
    for(const bag_t &b : bags_)
    {
        c.push_back(b.c);
        if(b.s >= 0) {c.push_back(b.s); c.push_back(b.s + 1);}
    }
}

// ---- results

double net_system::bar_tension(const model &m, int k) const
{
    const bar_t &b = bar_[k];
    const Vec3 d = position(m, b.b) - position(m, b.a), w = velocity(m, b.b) - velocity(m, b.a);
    const double L = d.norm();
    return tension(b, (L - b.L0)/b.L0 + b.beta*d.dot(w)/std::max(L, 1.0e-12)/b.L0, nullptr);
}

double net_system::twine_tension(const model &m, int k) const
{
    return bar_tension(m, k)/bar_[k].n;
}

double net_system::part_max_tension(const model &m, int k) const
{
    const part_t &q = part_[k];
    double T = 0.0;
    if(q.k == kind::cloth)
    {
        state(m);
        for(int c=q.c0; c<q.c1; ++c)
        {
            double N1, N2;
            cloth_strain(cloth_[c], N1, N2);
            T = std::max(T, std::max(N1, N2));
        }
        return T;
    }
    for(int b=q.b0; b<q.b1; ++b) T = std::max(T, twine_tension(m, b));
    return T;
}

Vec3 net_system::wind_force(const model &m, double t) const
{
    state(m);
    assemble(t, nullptr, nullptr, nullptr, false);
    return Fw_;
}

Vec3 net_system::part_force(const model &m, double t, int k) const
{
    state(m);
    assemble(t, nullptr, nullptr, nullptr, false, true);
    const part_t &q = part_[k];
    Vec3 F = Vec3::Zero();
    for(int i=q.p0; i<q.p1; ++i) F += react_[i];
    for(size_t r=0; r<rope_.size(); ++r)
        if(rope_[r] >= q.b0 && rope_[r] < q.b1) F += react_[panel_.size() + r];
    for(int i=q.c0; i<q.c1; ++i) F += react_[panel_.size() + rope_.size() + i];
    for(const wall_t &w : walls_)
        if(w.part == k)
            for(const Vec3 &f : w.load.f) F += f;
    return F;
}

double net_system::part_volume(const model &m, int k) const
{
    state(m);
    return part_[k].mesh.volume(x_);
}

void net_system::all_forces(const model &m, double t) const
{
    state(m);
    assemble(t, nullptr, nullptr, nullptr, true);
    if(bags_.empty()) return;
    fcoord_.assign(m.ncoord(), 0.0);
    bag_forces(water(t), m, nullptr, nullptr, nullptr);
}

double net_system::fabric_force(const model &m, int k) const
{
    state(m);
    double N1 = 0.0, N2 = 0.0;
    cloth_strain(cloth_[k], N1, N2);
    return std::max(N1, N2);
}

Vec3 net_system::rim_force(const model &m, double t, int part) const
{
    all_forces(m, t);
    Vec3 F = Vec3::Zero();
    for(int i : part_[part].top) if(node_[i].body != -2) F += F_[i];
    return F;
}

Vec3 net_system::node_force(const model &m, double t, int i) const
{
    all_forces(m, t);
    return F_[i];
}

double net_system::bag_volume_below(const model &m, int k, double z) const
{
    state(m);
    return bag_volume(bags_[k].part, x_, z, nullptr);
}

void net_system::channel_names(std::vector<std::string> &c) const
{
    for(const part_t &q : part_)
    {
        for(const char *s : {"_Fx", "_Fy", "_Fz"}) c.push_back(q.name + s);
        if(q.k == kind::net)
        {
            c.push_back(q.name + "_Ttop");
            c.push_back(q.name + "_Ttwine");
            if(q.closed) c.push_back(q.name + "_V");
        }
        else if(q.k == kind::rope)
        {
            c.push_back(q.name + "_Ta");
            c.push_back(q.name + "_Tb");
            c.push_back(q.name + "_Tmax");
        }
        else
            c.push_back(q.name + "_Nmax");
    }
    for(const auto &s : named_)
        for(const char *d : {"_x", "_y", "_z"}) c.push_back(s.first + d);
    if(!tubes_.empty() || contact_ropes_)
    {
        c.push_back(name_ + "_Fcontact");
        c.push_back(name_ + "_wear");
    }
    for(const bag_t &b : bags_)
    {
        c.push_back(part_[b.part].name + "_level");
        c.push_back(part_[b.part].name + "_Vwater");
    }
    for(const part_t &q : part_)
        if(q.fish > 0.0) for(const char *d : {"_water", "_density", "_crowding"}) c.push_back(q.name + d);
    for(const part_t &q : part_) if(!q.haul.empty()) c.push_back(q.name + "_length");
    if(wind_) for(const char *d : {"_wind_Fx", "_wind_Fy"}) c.push_back(name_ + d);
}

void net_system::channel_values(const model &m, double t, std::vector<double> &c) const
{
    state(m);
    assemble(t, nullptr, nullptr, nullptr, false, true);
    const std::vector<Vec3> R = react_;
    const Vec3 Fw = Fw_;
    for(size_t k=0; k<part_.size(); ++k)
    {
        const part_t &q = part_[k];
        Vec3 F = Vec3::Zero();
        for(int i=q.p0; i<q.p1; ++i) F += R[i];
        for(size_t r=0; r<rope_.size(); ++r)
            if(rope_[r] >= q.b0 && rope_[r] < q.b1) F += R[panel_.size() + r];
        for(int i=q.c0; i<q.c1; ++i) F += R[panel_.size() + rope_.size() + i];
        for(const wall_t &w : walls_)
            if(w.part == (int)k)
                for(const Vec3 &f : w.load.f) F += f;
        for(int i=0; i<3; ++i) c.push_back(F(i));
        if(q.k == kind::net)
        {
            double Tt = 0.0, Tw = 0.0;
            for(int b=q.b0; b<q.b1; ++b)
            {
                const double T = bar_tension(m, b);
                Tw = std::max(Tw, T/bar_[b].n);
                const bool a0 = std::binary_search(q.top.begin(), q.top.end(), bar_[b].a);
                const bool b0 = std::binary_search(q.top.begin(), q.top.end(), bar_[b].b);
                if(a0 != b0) Tt += T;
            }
            c.push_back(Tt);
            c.push_back(Tw);
            if(q.closed) c.push_back(q.mesh.volume(x_));
        }
        else if(q.k == kind::rope)
        {
            c.push_back(q.b1 > q.b0 ? bar_tension(m, q.b0) : 0.0);
            c.push_back(q.b1 > q.b0 ? bar_tension(m, q.b1 - 1) : 0.0);
            double T = 0.0;
            for(int b=q.b0; b<q.b1; ++b) T = std::max(T, bar_tension(m, b));
            c.push_back(T);
        }
        else
        {
            double N = 0.0;
            for(int i=q.c0; i<q.c1; ++i)
            {
                double N1, N2;
                cloth_strain(cloth_[i], N1, N2);
                N = std::max(N, std::max(N1, N2));
            }
            c.push_back(N);
        }
    }
    for(const auto &s : named_)
        for(int i=0; i<3; ++i) c.push_back(x_[s.second](i));
    if(!tubes_.empty() || contact_ropes_)
    {
        c.push_back(Fc_max_);
        double w = 0.0;
        for(double x : wear_) w += x;
        c.push_back(w);
    }
    for(const bag_t &b : bags_)
    {
        c.push_back(b.z0 + m.cq(b.c));
        c.push_back(b.Vw);
    }
    for(size_t k=0; k<part_.size(); ++k)
        if(part_[k].fish > 0.0)
        {
            const double V = water_volume((int)k, x_);
            c.push_back(V);
            c.push_back(part_[k].fish/std::max(V, 1.0e-6));
            c.push_back(part_[k].p);
        }
    for(size_t k=0; k<part_.size(); ++k) if(!part_[k].haul.empty()) c.push_back(rope_length((int)k));
    if(wind_) {c.push_back(Fw(0)); c.push_back(Fw(1));}
}

// ---- restart

void net_system::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.list(xc_, [&](const Vec3 &x) {for(int k=0; k<3; ++k) o.d(x(k));});
    o.vd(sh_);
    o.vd(cd_);
    o.vd(mean_);
    o.vd(bl_);
    o.vd(cdw_);
    o.vd(gain_);
    o.vd(shc_);
    o.vd(cdc_);
    o.vd(Sn_);
    o.vd(df_);
    o.vd(mf_);
    o.vd(vf_);
    o.vd(wear_);
    o.d(Fc_max_);
    o.list(bar_, [&](const bar_t &b) {o.b(b.broken);});
    o.list(imp_, [&](const Vec3 &x) {for(int k=0; k<3; ++k) o.d(x(k));});
    o.d(imp_t_);
    o.i(ns_);
    o.b(two_way_);
    o.list(touch_, [&](const touch_t &q)
    {
        o.i(q.type); o.i(q.i); o.i(q.j); o.d(q.s);
        for(double w : q.w) o.d(w);
        for(int k=0; k<3; ++k) o.d(q.n(k));
        o.d(q.r);
    });
    o.list(side_, [&](int k) {o.i(k);});
    o.list(bags_, [&](const bag_t &b) {o.d(b.Vw); o.d(b.Aw); o.d(b.last_eta);});
    for(const part_t &q : part_)
    {
        if(!q.haul.empty()) for(int i=q.b0; i<q.b1; ++i) o.d(bar_[i].L0);
        if(q.fish > 0.0) o.d(q.p);
    }
}

bool net_system::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    const size_t nn = xc_.size(), nb = bar_.size(), ng = bags_.size();
    in.list(xc_, [&](Vec3 &x) {for(int q=0; q<3; ++q) in.d(x(q));});
    in.vd(sh_);
    in.vd(cd_);
    in.vd(mean_);
    in.vd(bl_);
    in.vd(cdw_);
    in.vd(gain_);
    in.vd(shc_);
    in.vd(cdc_);
    in.vd(Sn_);
    in.vd(df_);
    in.vd(mf_);
    in.vd(vf_);
    in.vd(wear_);
    in.d(Fc_max_);
    in.list(bar_, [&](bar_t &b) {in.b(b.broken);});
    in.list(imp_, [&](Vec3 &x) {for(int q=0; q<3; ++q) in.d(x(q));});
    in.d(imp_t_);
    in.i(ns_);
    in.b(two_way_);
    in.list(touch_, [&](touch_t &q)
    {
        in.i(q.type); in.i(q.i); in.i(q.j); in.d(q.s);
        for(double &w : q.w) in.d(w);
        for(int j=0; j<3; ++j) in.d(q.n(j));
        in.d(q.r);
    });
    in.list(side_, [&](int &q) {in.i(q);});
    in.list(bags_, [&](bag_t &b) {in.d(b.Vw); in.d(b.Aw); in.d(b.last_eta);});
    // of the ropes that are hauled and the fish, only where there are any
    for(part_t &q : part_)
    {
        if(!q.haul.empty()) for(int i=q.b0; i<q.b1; ++i) in.d(bar_[i].L0);
        if(q.fish > 0.0) in.d(q.p);
    }
    k = in.k;
    ++gen_;
    // everything has the size of this system, the factors of the wakes and the means over the waves that or none
    const size_t np = panel_.size();
    auto fits = [&](const std::vector<double> &a, size_t s) {return a.empty() || a.size() == s;};
    if(!in.ok || xc_.size() != nn || bar_.size() != nb || bags_.size() != ng || Sn_.size() != np || df_.size() != np || mf_.size() != np
       || vf_.size() != np || !fits(sh_, np) || !fits(cd_, np) || !fits(mean_, 5*np) || !fits(bl_, np) || !fits(cdw_, np) || !fits(gain_, np)
       || !fits(shc_, np) || !fits(cdc_, np) || wear_.size() != part_.size() || !(side_.empty() || side_.size() == 2*nb)
       || !(imp_.empty() || imp_.size() == np + rope_.size() + cloth_.size() + own_.size()) || ns_ < 1)
        return false;
    for(const touch_t &q : touch_)
        if(q.i < 0 || q.j < 0 || !(q.type == 1 ? q.i < (int)nn && q.j < (int)tubes_.size() : q.type == 2 && q.i < (int)nb && q.j < (int)np))
            return false;
    lump();
    for(auto &b : blocks_) b.reset();
    tt_ = std::numeric_limits<double>::quiet_NaN();
    return true;
}

}
