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

#include"coral/panel/coral_panel_own_waves.h"
#include"coral/panel/coral_panel_green.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{
namespace
{
    typedef std::complex<double> cplx;
    [[noreturn]] void fail(const std::string &s) {throw std::runtime_error("seakeeping (Rankine): own waves: " + s);}
    Vec3 image(const Vec3 &x) {return Vec3(x(0), -x(1), x(2));}
    bool same(const Vec3 &a, const Vec3 &b, double d) {return (a - b).cwiseAbs().maxCoeff() < d;}
}

std::vector<Vec3> own_wave_points(const panel_mesh &m, const Vec3 &c, double R)
{
    if(!(R > 0.0)) fail("a radius above 0");
    if(!(c(2) + R < 0.0)) fail("the place reaches the surface");
    auto free = [&](const Vec3 &x)
    {
        // the solid angle of the hull with its image above the water: 4 pi inside
        double w = 0.0, S;
        Vec3 g;
        for(const panel &q : m.p)
        {
            if(q.lid) continue;
            if((q.c - x).norm() < 0.5*q.size) return false;
            for(int z = 1; z >= -1; z -= 2) {rankine_panel(q, Vec3(x(0), x(1), z*x(2)), false, S, g); w += g.dot(q.n);}
        }
        return std::fabs(w) < 2.0*M_PI;
    };
    std::vector<Vec3> p;
    for(double x : {-0.5, 0.0, 0.5})
        for(double r : {0.0, 0.35, 0.7, 1.0})
            for(int k = 0; k < (r > 0.0 ? 8 : 1); ++k)
            {
                // symmetric about the vertical through the centre
                const double a = k*M_PI/4.0;
                const Vec3 y = c + R*Vec3(x, k%4 ? r*std::sin(a) : 0.0, k%4 == 2 ? 0.0 : r*std::cos(a));
                if(free(y)) p.push_back(y);
            }
    if(p.size() < 30) fail("the place is inside the hull");
    for(size_t i = 0, n = p.size(); i < n; ++i)
        if(std::none_of(p.begin(), p.end(), [&](const Vec3 &q) {return same(q, image(p[i]), 1e-9*R);})) p.push_back(image(p[i]));
    return p;
}

void mirror_probes(const std::vector<Vec3> &x, Eigen::MatrixXcd &probe)
{
    const Eigen::VectorXcd d = probe.rightCols(1);
    if(d.size() != 4*(int)x.size()) fail("no probes in the results");
    for(size_t i = 0; i < x.size(); ++i)
    {
        size_t j = 0;
        while(j < x.size() && !same(x[j], image(x[i]), 1e-9*(1.0 + x[i].norm()))) ++j;
        if(j == x.size()) fail("a probe without its mirror image");
        for(int k = 0; k < 4; ++k) probe(4*(int)i + k, probe.cols() - 1) = (k == 2 ? -1.0 : 1.0)*d(4*(int)j + k);
    }
}

hull_wave_table own_waves(const rankine_seakeeping &s, const rankine_options &o, const std::vector<std::vector<seakeeping_result>> &res, const std::vector<double> &beta, double U, const Vec3 &c, double R)
{
    if(res.empty() || res.size() != beta.size() || res[0].empty()) fail("no results");
    std::vector<int> at;
    for(size_t i = 0; i < o.probes.size(); ++i) if((o.probes[i] - c).norm() < 1.2*R) at.push_back((int)i);
    const int n = (int)at.size(), nh = (int)beta.size();
    hull_wave_table t;
    t.g = o.g; t.depth = o.depth > 0.0 ? o.depth : -1.0; t.speed = U; t.ref = o.ref; t.centre = c; t.radius = R; t.beta = beta;
    // per point: the steady flow, its gradient; a motion of the point and the turn of the ship
    const Vec3 W0(-U, 0.0, 0.0);
    std::vector<Vec3> W(n);
    std::vector<Mat3> G(n);
    const double h = 0.02*R;
    for(int i = 0; i < n; ++i)
    {
        const Vec3 x = o.probes[at[i]];
        t.x.push_back(x);
        const bool db = o.double_body;
        W[i] = db ? Vec3(U*s.steady_velocity(x)) : W0;
        for(int k = 0; k < 3; ++k) G[i].col(k) = db ? Vec3(U*(s.steady_velocity(x + h*Vec3::Unit(k)) - s.steady_velocity(x - h*Vec3::Unit(k)))/(2.0*h)) : Vec3(Vec3::Zero());
    }
    // the results in the order of the frequencies
    std::vector<std::vector<int>> ord(nh);
    for(int j = 0; j < nh; ++j)
    {
        for(size_t k = 0; k < res[j].size(); ++k)
        {
            ord[j].push_back((int)k);
            if(res[j][k].probe.rows() != 4*(int)o.probes.size()) fail("no probes in the results");
        }
        std::sort(ord[j].begin(), ord[j].end(), [&](int a, int b) {return res[j][a].we < res[j][b].we;});
        if(ord[j].size() != ord[0].size()) fail("the headings need the same encounter frequencies");
    }
    bool solved[6] = {};
    for(const seakeeping_result &r : res[0]) for(int j = 0; j < 6; ++j) if(r.probe.col(j).cwiseAbs().maxCoeff() > 0.0) solved[j] = true;
    // displacement of point i and turn for the motion j
    auto moved = [&](int i, int j, Vec3 &d, Vec3 &a)
    {
        a = j < 3 ? Vec3(Vec3::Zero()) : Vec3(Vec3::Unit(j - 3));
        d = j < 3 ? Vec3(Vec3::Unit(j)) : Vec3(a.cross(t.x[i] - t.ref));
    };
    const rankine_seakeeping::infinite_limit inf = s.infinite_frequency(U);
    for(MatX &q : t.M) q = MatX::Zero(4*n, 6);
    for(int i = 0; i < n; ++i)
        for(int j = 0; j < 6; ++j)
        {
            if(!solved[j]) continue;
            Vec3 d, a;
            moved(i, j, d, a);
            const Vec3 Q = G[i]*d;
            const Eigen::Vector4d psi = inf.pn.block<4,1>(4*at[i], j), chi = inf.pm.block<4,1>(4*at[i], j);
            t.M[0].block<3,1>(4*i, j) = chi.tail<3>() + Q - a.cross(W[i] - W0);
            t.M[0](4*i + 3, j) = -W[i].dot(chi.tail<3>() + Q);
            t.M[1].block<3,1>(4*i, j) = psi.tail<3>();
            t.M[1](4*i + 3, j) = -chi(0) - W[i].dot(psi.tail<3>());
            t.M[2](4*i + 3, j) = -psi(0);
        }
    for(size_t f = 0; f < ord[0].size(); ++f)
    {
        const double we = res[0][ord[0][f]].we;
        t.w.push_back(we);
        Eigen::MatrixXcd T = Eigen::MatrixXcd::Zero(4*n, 6 + nh);
        const cplx I(0.0, 1.0);
        for(int j = 0; j < 6 + nh; ++j)
        {
            if(j < 6 && !solved[j]) continue;
            const seakeeping_result &r = j < 6 ? res[0][ord[0][f]] : res[j - 6][ord[j - 6][f]];
            if(std::fabs(r.we - we) > 1e-6*we) fail("the headings need the same encounter frequencies");
            const int col = j < 6 ? j : (int)r.probe.cols() - 1;
            for(int i = 0; i < n; ++i)
            {
                // from exp(-i w t) to exp(i w t)
                const Eigen::Vector4cd q = r.probe.block<4,1>(4*at[i], col).conjugate();
                const Eigen::Vector3cd v = q.tail<3>();
                const Vec3 &x = t.x[i];
                Eigen::Vector3cd u = v;
                cplx p = -I*we*q(0) - W[i].cast<cplx>().dot(v);
                if(j < 6)
                {
                    Vec3 d, a;
                    moved(i, j, d, a);
                    const Vec3 Q = G[i]*d;
                    u += Q - a.cross(W[i] - W0);
                    p -= W[i].dot(Q);
                }
                else
                {
                    // the incident wave in the steady flow that is not the stream: phi = i g/w0 f(z) exp(-i k x)
                    const double k = r.k0, b = beta[j - 6], e = o.depth > 0.0 ? std::exp(-2.0*k*(x(2) + o.depth)) : 0.0, e0 = o.depth > 0.0 ? std::exp(-2.0*k*o.depth) : 0.0;
                    const double F = std::exp(k*x(2))*(1.0 + e)/(1.0 + e0), Fz = k*std::exp(k*x(2))*(1.0 - e)/(1.0 + e0);
                    const cplx ph = I*o.g/r.w0*std::polar(1.0, -k*(x(0)*std::cos(b) + x(1)*std::sin(b)));
                    const Vec3 D = W[i] - W0;
                    p -= ph*(-I*k*F*(D(0)*std::cos(b) + D(1)*std::sin(b)) + Fz*D(2));
                }
                T.block<3,1>(4*i, j) = u;
                T(4*i + 3, j) = p;
            }
        }
        t.T.push_back(T);
    }
    t.check();
    return t;
}

}
