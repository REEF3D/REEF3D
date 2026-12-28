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

#include"coral/prop/coral_prop_cavity.h"
#include<Eigen/LU>
#include<algorithm>
#include<cmath>
#include<fstream>
#include<sstream>
#include<stdexcept>

namespace coral
{

void prop_cavity::curve::set(const std::vector<double> &a, const std::vector<double> &v)
{
    const int n = (int)a.size();
    y.resize(n);
    for(int i = 0; i < n; ++i) y[i] = std::sqrt(std::max(0.0, v[i]));
    auto h = [&](int i) {return i + 1 < n ? a[i + 1] - a[i] : a[0] + 2.0*M_PI - a[n - 1];};
    // the slopes: continuous second derivatives; 0 at a zero
    MatX A = MatX::Identity(n, n);
    VecX b = VecX::Zero(n);
    for(int i = 0; i < n; ++i)
    {
        if(y[i] == 0.0) continue;
        const int p = (i + n - 1)%n, q = (i + 1)%n;
        const double u = 1.0/h(p), w = 1.0/h(i);
        A(i, i) = 2.0*(u + w);
        A(i, p) += u;
        A(i, q) += w;
        b(i) = 3.0*((y[i] - y[p])*u*u + (y[q] - y[i])*w*w);
    }
    const VecX x = A.partialPivLu().solve(b);
    d.assign(x.data(), x.data() + n);
    // not what the elimination leaves
    for(int i = 0; i < n; ++i) if(y[i] == 0.0) d[i] = 0.0;
}

void prop_cavity::curve::at(const std::vector<double> &a, double x, double &v, double &vt) const
{
    const int n = (int)a.size();
    x = a[0] + (x - a[0]) - 2.0*M_PI*std::floor((x - a[0])/(2.0*M_PI));
    const int i = std::max(0, (int)(std::upper_bound(a.begin(), a.end(), x) - a.begin()) - 1), k = (i + 1)%n;
    const double h = i + 1 < n ? a[i + 1] - a[i] : a[0] + 2.0*M_PI - a[n - 1], s = (x - a[i])/h, e = y[k] - y[i];
    // y = y_i + s (h d_i + s (3 e - h (2 d_i + d_k) + s (h (d_i + d_k) - 2 e)))
    const double c1 = h*d[i], c2 = 3.0*e - h*(2.0*d[i] + d[k]), c3 = h*(d[i] + d[k]) - 2.0*e;
    const double f = y[i] + s*(c1 + s*(c2 + s*c3)), ft = (c1 + s*(2.0*c2 + 3.0*s*c3))/h;
    v = f*f;
    vt = 2.0*f*ft;
}

bool prop_cavity::read(const std::string &file, std::string &msg)
{
    std::ifstream f(file);
    if(!f) {msg = "cannot read the cavity file " + file; return false;}
    std::string line, k;
    int n = 0;
    angle.clear();
    sec.clear();
    volume.clear();
    auto bad = [&](const std::string &m) {msg = file + ", line " + std::to_string(n) + ": " + m; return false;};
    while(std::getline(f, line))
    {
        ++n;
        line = line.substr(0, line.find('#'));
        std::istringstream s(line);
        if(!(s>>k)) continue;
        std::vector<double> v;
        double q;
        while(s>>q) v.push_back(q);
        if(!s.eof()) return bad("not a number");
        if(v.empty()) return bad("values are missing");
        const bool one = k == "section" || k == "from";
        if(one && v.size() != 1) return bad("one value");
        if(k == "angles") {if(!angle.empty()) return bad("a second line 'angles'"); for(double x : v) angle.push_back(x*M_PI/180.0);}
        else if(k == "section") {sec.emplace_back(); sec.back().r = v[0];}
        else if(k == "volume") volume = v;
        else if(k == "from" || k == "length" || k == "thickness")
        {
            if(sec.empty()) return bad("before the first section");
            if(k == "from") sec.back().from = v[0];
            else (k == "length" ? sec.back().length : sec.back().thickness) = v;
        }
        else return bad("'" + k + "' is not known");
        if(!one && k != "angles" && v.size() != angle.size()) return bad("one value per angle");
    }
    if(!prepare(msg)) {msg = file + ": " + msg; return false;}
    return true;
}

bool prop_cavity::prepare(std::string &msg)
{
    const int n = (int)angle.size();
    if(n < 4) {msg = "at least 4 angles"; return false;}
    for(int i = 1; i < n; ++i) if(!(angle[i] > angle[i - 1])) {msg = "the angles must increase"; return false;}
    const double last = angle[0] + 2.0*M_PI - angle[n - 1];
    if(!(last > 1e-9)) {msg = "the angles must cover less than a revolution (they are repeated)"; return false;}
    if(sec.empty()) {msg = "no section"; return false;}
    if(!volume.empty() && (int)volume.size() != n) {msg = "one volume per angle"; return false;}
    const bool thick = !sec[0].thickness.empty();
    if(!thick && volume.empty()) {msg = "'thickness' in every section, or 'volume'"; return false;}
    std::vector<bool> on(n, false);
    for(size_t k = 0; k < sec.size(); ++k)
    {
        const section &s = sec[k];
        if(!(s.r > (k ? sec[k - 1].r : 0.0)) || s.r > 1.0) {msg = "the radii of the sections must increase up to 1"; return false;}
        if((int)s.length.size() != n) {msg = "one length per angle in every section"; return false;}
        if((int)s.thickness.size() != (thick ? n : 0)) {msg = "one thickness per angle in every section, or in none"; return false;}
        if(s.from < 0.0) {msg = "from >= 0"; return false;}
        for(int i = 0; i < n; ++i)
        {
            if(!(s.length[i] >= 0.0) || (thick && !(s.thickness[i] >= 0.0))) {msg = "length and thickness must not be negative"; return false;}
            if(s.from + s.length[i] > 1.0) {msg = "a cavity must end on the blade: from + length <= 1"; return false;}
            if(s.length[i] > 0.0) on[i] = true;
        }
    }
    for(int i = 0; i < (int)volume.size(); ++i)
        if(!(volume[i] >= 0.0) || (volume[i] > 0.0 && !on[i])) {msg = "volume: not negative, and only at angles at which there is a length"; return false;}
    // what is between the last angle and the first is only known if there is no cavity there, or if the data go around
    double big = 0.0;
    step_ = 0.0;
    for(int i = 0; i + 1 < n; ++i)
    {
        big = std::max(big, angle[i + 1] - angle[i]);
        if(on[i] || on[i + 1]) step_ = std::max(step_, angle[i + 1] - angle[i]);
    }
    if(on[n - 1] || on[0])
    {
        if(last > 1.5*big) {msg = "the data must begin and end with 0 or go around the revolution"; return false;}
        step_ = std::max(step_, last);
    }
    len_.assign(sec.size(), curve());
    thi_.assign(sec.size(), curve());
    for(size_t k = 0; k < sec.size(); ++k)
    {
        len_[k].set(angle, sec[k].length);
        // without thickness: prop_sheet knows the chords
        if(thick) thi_[k].set(angle, sec[k].thickness);
    }
    return true;
}

prop_cavity::shape prop_cavity::at(double r, double a) const
{
    shape s;
    const int n = (int)sec.size();
    if(r < sec[0].r*(1.0 - 1e-9)) return s;
    int k = 0;
    while(k + 1 < n && sec[k + 1].r <= r) ++k;
    auto add = [&](int i, double f)
    {
        double v, vt;
        s.from += f*sec[i].from;
        len_[i].at(angle, a, v, vt);
        s.l += f*v; s.lt += f*vt;
        thi_[i].at(angle, a, v, vt);
        s.H += f*v; s.Ht += f*vt;
    };
    const double w = k + 1 < n ? std::max(0.0, (r - sec[k].r)/(sec[k + 1].r - sec[k].r)) : 0.0;
    add(k, 1.0 - w);
    if(w > 0.0) add(k + 1, w);
    // the splines may pass the largest value of the data a little
    if(s.from + s.l > 1.0) {s.l = 1.0 - s.from; s.lt = 0.0;}
    return s;
}

double prop_cavity::ring(double r0, double r1, double a) const
{
    // between two sections there is a cavity up to the one that has none, for 'at' is linear
    double s = 0.0, v, vt;
    std::vector<bool> on;
    for(const curve &c : len_) {c.at(angle, a, v, vt); on.push_back(v > 0.0);}
    for(size_t k = 0; k < sec.size(); ++k)
    {
        if(!on[k] && !(k + 1 < sec.size() && on[k + 1])) continue;
        const double p = std::max(r0, sec[k].r), q = k + 1 < sec.size() ? std::min(r1, sec[k + 1].r) : r1;
        if(q > p) s += q*q - p*p;
    }
    return s;
}

namespace
{
    // the integral of 4 s (1 - s) from 0
    double part(double s) {s = std::min(1.0, std::max(0.0, s)); return s*s*(2.0 - 4.0/3.0*s);}
    double profile(double s) {return s > 0.0 && s < 1.0 ? 4.0*s*(1.0 - s) : 0.0;}
    // of the thickness over D from the leading edge to xi, and its derivative over the angle
    void upto(const prop_cavity::shape &c, double xi, double &F, double &Ft)
    {
        F = Ft = 0.0;
        if(!(c.l > 0.0) || !(xi > c.from)) return;
        const double s = (xi - c.from)/c.l;
        F = c.H*c.l*part(s);
        Ft = (c.Ht*c.l + c.H*c.lt)*part(s) - c.H*profile(s)*s*c.lt;
    }
}

prop_sheet::prop_sheet(const prop_cavity &c, const prop_geometry &g, const prop_grid &b, const std::vector<prop_panel> &pan, int sectors) : c_(c), D_(g.D)
{
    nc_ = b.ni/2;
    ns_ = b.nj;
    n_ = nc_*ns_;
    first_ = n_;
    const double R = g.tip_radius();
    for(int i = 0; i <= nc_; ++i) xi_.push_back(i == nc_ ? 1.0 : 0.5*(1.0 - std::cos(M_PI*i/nc_)));
    for(int j = 0; j <= ns_; ++j) {const Vec3 &p = b.at(nc_ + nc_/2, j); r_.push_back(std::hypot(p(1), p(2))/R);}
    for(int k = 0; k < n_; ++k) {c_pan_.push_back(pan[first_ + k].c); S_.push_back(pan[first_ + k].S);}
    mi_.assign((size_t)(nc_ + 1)*ns_, Vec3::Zero());
    mj_.assign((size_t)nc_*(ns_ + 1), Vec3::Zero());
    // towards larger i and j. None through the leading edge, the trailing edge, the hub and the tip
    for(int i = 0; i < nc_; ++i)
        for(int j = 0; j < ns_; ++j)
        {
            const Vec3 &n0 = pan[first_ + i*ns_ + j].n;
            if(i > 0) mi_[(size_t)i*ns_ + j] = (b.at(nc_ + i, j + 1) - b.at(nc_ + i, j)).cross((n0 + pan[first_ + (i - 1)*ns_ + j].n).normalized());
            if(j > 0) mj_[(size_t)i*(ns_ + 1) + j] = (b.at(nc_ + i, j) - b.at(nc_ + i + 1, j)).cross((n0 + pan[first_ + i*ns_ + j - 1].n).normalized());
        }
    V_ = Vt_ = MatX::Zero(n_, sectors);
    hi_ = MatX::Zero((nc_ + 1)*ns_, sectors);
    hj_ = MatX::Zero(nc_*(ns_ + 1), sectors);

    if(c_.volume.empty()) return;
    // the thickness at the angles of the data such that the volume of the panels is the given one
    if(c_.sec[0].thickness.empty())
        for(prop_cavity::section &s : c_.sec)
        {
            s.thickness = s.length;
            for(double &x : s.thickness) x *= g.section(s.r*R).chord/D_;
        }
    std::string msg;
    c_.prepare(msg);
    std::vector<double> f(c_.angle.size(), 0.0);
    for(size_t i = 0; i < f.size(); ++i)
    {
        set(0, c_.angle[i], 0.0);
        const double v = volume(0);
        if(c_.volume[i] > 0.0 && !(v > 0.0)) throw std::runtime_error("the cavity has a volume at " + std::to_string(c_.angle[i]*180.0/M_PI) + " degrees, but no length or thickness on the blade");
        if(v > 0.0) f[i] = c_.volume[i]*D_*D_*D_/v;
    }
    for(prop_cavity::section &s : c_.sec) for(size_t i = 0; i < f.size(); ++i) s.thickness[i] *= f[i];
    c_.prepare(msg);
    V_.setZero();
    Vt_.setZero();
    hi_.setZero();
    hj_.setZero();
}

void prop_sheet::set(int k, double a, double om, double g, double gt)
{
    V_.col(k).setZero();
    Vt_.col(k).setZero();
    hi_.col(k).setZero();
    hj_.col(k).setZero();
    const double u = 0.5/std::sqrt(3.0);
    double F0, F1, T0, T1;
    for(int j = 0; j < ns_; ++j)
    {
        // two points across the strip
        for(double w : {0.5 - u, 0.5 + u})
        {
            const prop_cavity::shape c = c_.at(r_[j] + w*(r_[j + 1] - r_[j]), a);
            if(!(c.l > 0.0)) continue;
            upto(c, xi_[0], F0, T0);
            for(int i = 0; i < nc_; ++i)
            {
                upto(c, xi_[i + 1], F1, T1);
                const double e = 0.5*D_*S_[(size_t)i*ns_ + j]/(xi_[i + 1] - xi_[i]);
                V_(i*ns_ + j, k) += e*g*(F1 - F0);
                Vt_(i*ns_ + j, k) += e*(g*om*(T1 - T0) + gt*(F1 - F0));
                if(i > 0) hi_(i*ns_ + j, k) += 0.5*D_*g*c.H*profile((xi_[i] - c.from)/c.l);
                F0 = F1;
                T0 = T1;
            }
        }
        if(j == 0) continue;
        const prop_cavity::shape c = c_.at(r_[j], a);
        if(!(c.l > 0.0)) continue;
        upto(c, xi_[0], F0, T0);
        for(int i = 0; i < nc_; ++i)
        {
            upto(c, xi_[i + 1], F1, T1);
            hj_(i*(ns_ + 1) + j, k) = D_*g*(F1 - F0)/(xi_[i + 1] - xi_[i]);
            F0 = F1;
        }
    }
}

void prop_sheet::sources(int k, const Vec3 *v, double *q) const
{
    for(int p = 0; p < n_; ++p) q[p] = Vt_(p, k);
    for(int i = 0; i < nc_; ++i)
        for(int j = 0; j < ns_; ++j)
        {
            const int p = i*ns_ + j;
            if(i > 0 && hi_(p, k) > 0.0)
            {
                const double f = 0.5*hi_(p, k)*mi_[(size_t)p].dot(v[p - ns_] + v[p]);
                q[p - ns_] += f;
                q[p] -= f;
            }
            const int e = i*(ns_ + 1) + j;
            if(j > 0 && hj_(e, k) > 0.0)
            {
                const double f = 0.5*hj_(e, k)*mj_[(size_t)e].dot(v[p - 1] + v[p]);
                q[p - 1] += f;
                q[p] -= f;
            }
        }
    for(int p = 0; p < n_; ++p) q[p] /= S_[(size_t)p];
}

double prop_sheet::volume(int k) const {return V_.col(k).sum();}
double prop_sheet::rate(int k) const {return Vt_.col(k).sum();}

prop_volume prop_sheet::lump(int k, int j) const
{
    prop_volume a{Vec3::Zero(), 0.0, 0.0, Vec3::Zero()};
    for(int i = 0; i < nc_; ++i)
    {
        const int p = i*ns_ + j;
        a.V += V_(p, k);
        a.Vt += Vt_(p, k);
        a.y += V_(p, k)*c_pan_[(size_t)p];
    }
    if(a.V > 0.0) {a.y /= a.V; return a;}
    // nothing there: where it begins
    const double from = c_.at(std::max(c_.sec[0].r, 0.5*(r_[j] + r_[j + 1])), 0.0).from;
    int i = 0;
    while(i + 1 < nc_ && xi_[i + 1] <= from) ++i;
    a.y = c_pan_[(size_t)i*ns_ + j];
    return a;
}

}
