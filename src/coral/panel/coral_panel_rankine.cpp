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

#include"coral/panel/coral_panel_rankine.h"
#include"coral/panel/coral_panel_green.h"
#include"coral/panel/coral_panel_images.h"
#include"coral/panel/coral_panel_hmatrix.h"
#include"coral/hydro/coral_waves.h"
#include<Eigen/Sparse>
#include<algorithm>
#include<chrono>
#include<cmath>
#include<limits>
#include<complex>
#include<cstdio>
#include<memory>
#include<stdexcept>
#include<exception>
#include<map>
#include<tuple>
#ifdef _OPENMP
#include<omp.h>
#endif

namespace coral
{
double damping_zone_return(double we, double depth, double g, double b, double strength)
{
    typedef std::complex<double> cplx;
    const int n = 400;
    const double k0 = wave_field::wavenumber(we, depth, g), d = b/n;
    std::vector<cplx> k(n);
    cplx q = k0;
    for(int j = 0; j < n; ++j)
    {
        const double r = (j + 0.5)/n;
        const cplx w = we*cplx(1.0, strength*r*r);
        if(depth > 0.0 && k0*depth < 5.0)           // (deeper: as deep water; near the imaginary axis tanh has its poles)
            for(int i = 0; i < 60; ++i)             // Newton from the layer before
            {
                const cplx t = std::tanh(q*depth), dq = (g*q*t - w*w)/(g*t + g*q*depth*(1.0 - t*t));
                q -= dq;
                if(std::abs(dq) < 1e-13*std::abs(q)) break;
            }
        else q = w*w/g;
        k[j] = q;
    }
    double s = 0.0;
    for(int end = 0; end < 2; ++end)
    {
        cplx p = end == 0 ? 1.0 : 0.0, v = end == 0 ? 0.0 : 1.0;     // phi and phi' at the grid's end, carried inwards
        for(int j = n - 1; j >= 0; --j)
        {
            const cplx c = std::cos(k[j]*d), e = std::sin(k[j]*d), p1 = c*p - e/k[j]*v, v1 = k[j]*e*p + c*v;
            const double m = std::abs(p1) + std::abs(v1/k[j]);
            p = p1/m; v = v1/m;
        }
        const cplx u = cplx(0.0, k0)*p;             // phi = exp(i k0 y) + R exp(-i k0 y) before the zone
        s += 0.5*std::norm((u - v)/(u + v));
    }
    return std::sqrt(s);
}

namespace
{
    using cplx = std::complex<double>;
    const double f4 = -1.0/(4.0*M_PI);

    // weights of the derivative at t[0] of the Lagrange polynomial through t[0..n-1]
    void fd_weights(const double *t, int n, double *w)
    {
        for(int m = 0; m < n; ++m)
        {
            if(m == 0)
            {
                double s = 0.0;
                for(int l = 1; l < n; ++l) s += 1.0/(t[0] - t[l]);
                w[0] = s;
                continue;
            }
            double num = 1.0, den = 1.0;
            for(int l = 0; l < n; ++l)
            {
                if(l != m && l != 0) num *= t[0] - t[l];
                if(l != m) den *= t[m] - t[l];
            }
            w[m] = num/den;
        }
    }

    // differences along a line through a point of the free-surface grid (fs_cross; the grid as fs_stream_weights)
    struct stream_lines
    {
        const std::vector<Vec3> &c;
        int nx, ny;
        // the distance of point q from the line through k along d
        double off(int k, const Vec3 &d, int q) const {const Vec3 r = c[q] - c[k]; return r(0)*d(1) - r(1)*d(0);}
        // the row, with its fraction, where that line meets column i (outside the rows from the two next to it)
        double row(int k, const Vec3 &d, int i) const
        {
            int j = std::min(k/nx, ny - 2);
            const double sg = off(k, d, (j + 1)*nx + i) > off(k, d, j*nx + i) ? 1.0 : -1.0;
            while(j < ny - 2 && sg*off(k, d, (j + 1)*nx + i) < 0.0) ++j;
            while(j > 0 && sg*off(k, d, j*nx + i) > 0.0) --j;
            const double e0 = off(k, d, j*nx + i), e1 = off(k, d, (j + 1)*nx + i);
            return j - e0/(e1 - e0);
        }
        // the derivative at k along d from k and the points where the line meets the columns i + cols, interpolated between three
        // rows; empty if one of them is not on the water. The middle rows j - m n of the columns i + m belong to one line of
        // the grid (n: the rows the line crosses per column): with the rows nearest to each point instead, the columns jump at
        // different places and the upwind difference lets a wave of two rows grow by up to 30 % per column
        fs_weights along(int k, const Vec3 &d, const std::vector<int> &cols) const
        {
            const int i = k%nx, j = k/nx;
            double n = 0.0;
            for(int m : cols)
            {
                if(i + m < 0 || i + m >= nx) return {};
                const double r = row(k, d, i + m);
                if(!(r >= -0.5 && r <= ny - 0.5)) return {};
                n += (j - r)/(m*(double)cols.size());
            }
            const int nc = (int)std::lround(n), nr = std::min(3, ny);
            std::vector<double> t = {0.0}, w(cols.size() + 1);
            std::vector<fs_weights> p(1);
            for(int m : cols)
            {
                const int a = std::min(std::max(j - m*nc - 1, 0), ny - nr);
                fs_weights q;
                double s = 0.0;
                for(int u = 0; u < nr; ++u)
                {
                    const int ku = (a + u)*nx + i + m;
                    double f = 1.0;
                    for(int l = 0; l < nr; ++l)
                        if(l != u) {const double el = off(k, d, (a + l)*nx + i + m); f *= -el/(off(k, d, ku) - el);}
                    q.push_back({ku, f});
                    s += f*(c[ku] - c[k]).dot(d);
                }
                // downstream ahead of k, upstream behind it and behind the point before
                if(m > 0 ? !(s > 0.0) : !(s < std::min(0.0, t.back()))) return {};
                p.push_back(q);
                t.push_back(s);
            }
            fd_weights(t.data(), (int)t.size(), w.data());
            fs_weights r = {{k, w[0]}};
            for(size_t m = 1; m < t.size(); ++m) for(const auto &e : p[m]) r.push_back({e.first, w[m]*e.second});
            return r;
        }
        // for W . grad W and the data of the Kochin function, not for the condition: central; else from the side on the water; else the
        // gradient from the neighbours in the line and in the column
        fs_weights central(int k, const Vec3 &d) const
        {
            for(const std::vector<int> &m : {std::vector<int>{-1, 1}, std::vector<int>{-1}, std::vector<int>{1}})
            {
                const fs_weights r = along(k, d, m);
                if(!r.empty()) return r;
            }
            const int i = k%nx, j = k/nx;
            const int a = j*nx + std::max(0, i - 1), b = j*nx + std::min(nx - 1, i + 1);
            const int e = std::max(0, j - 1)*nx + i, f = std::min(ny - 1, j + 1)*nx + i;
            const Vec3 l = c[b] - c[a], m = c[f] - c[e];
            const double det = l(0)*m(1) - l(1)*m(0), fl = (d(0)*m(1) - d(1)*m(0))/det, fm = (d(1)*l(0) - d(0)*l(1))/det;
            return {{b, fl}, {a, -fl}, {f, fm}, {e, -fm}};
        }
    };

    panel mirrored(const panel &q)
    {
        panel r = q;
        for(int k = 0; k < q.nv; ++k) r.v[k] = Vec3(q.v[q.nv - 1 - k](0), -q.v[q.nv - 1 - k](1), q.v[q.nv - 1 - k](2));
        r.c(1) = -q.c(1);
        r.n(1) = -q.n(1);
        return r;
    }

    // the cross product of complex vectors without conjugation (Eigen's cross conjugates complex results)
    Eigen::Vector3cd ccross(const Eigen::Vector3cd &a, const Eigen::Vector3cd &b)
    {
        return Eigen::Vector3cd(a(1)*b(2) - a(2)*b(1), a(2)*b(0) - a(0)*b(2), a(0)*b(1) - a(1)*b(0));
    }

    Eigen::Matrix<double, 6, 1> gen_normal(const Vec3 &c, const Vec3 &n, const Vec3 &ref)
    {
        Eigen::Matrix<double, 6, 1> r;
        r.head<3>() = n;
        r.tail<3>() = (c - ref).cross(n);
        return r;
    }
}

int fs_stream_weights(const std::vector<Vec3> &c, int nx, const std::vector<Vec3> &W, int points, std::vector<fs_weights> &w)
{
    const stream_lines sl{c, nx, (int)c.size()/nx};
    std::vector<int> cols;
    for(int m = 1; m < points; ++m) cols.push_back(-m);
    int nline = 0;
    for(size_t k = 0; k < c.size(); ++k)
    {
        if((int)k%nx < points - 1) continue;               // the upstream end: the ghost points
        const double P = std::hypot(W[k](0), W[k](1));
        fs_weights r;
        if(P > 0.0 && W[k](0) < -1.0e-9*P) r = sl.along((int)k, Vec3(W[k](0)/P, W[k](1)/P, 0.0), cols);
        if(r.empty()) ++nline;
        else w[k] = r;
    }
    return nline;
}

rankine_seakeeping::rankine_seakeeping(const panel_mesh &m, const rankine_options &opt) : o(opt), mesh(m)
{
    if(o.fs_points < 2 || o.fs_points > 4) throw std::runtime_error("seakeeping (Rankine): fs_points: 2 to 4 points of the upwind difference");
    whole = !o.ships.empty();
    nsh = whole ? (int)o.ships.size() : 1;
    if(m.nbody() != nsh) throw std::runtime_error(whole ? "seakeeping (Rankine): ships: one body of the mesh per ship" : "seakeeping (Rankine): one body only");
    nflex = (int)o.modes.size();
    ND = 6 + nflex;
    par = {1, -1, 1, -1, 1, -1};
    for(const flex_mode &q : o.modes) par.push_back(q.parity());
    pair = o.pair > 0.0;
    if(o.fs_cross && (pair || whole || o.steady_surface))
        throw std::runtime_error("seakeeping (Rankine): fs_cross: one ship, not with steady_surface");
    yc = pair ? o.pair : 0.0;
    if(o.pair < 0.0) throw std::runtime_error("seakeeping (Rankine): pair: the offset of ship A's centre plane must be positive");
    // in the ship's axes the flow about the hull must be tangent to it (W . n = 0) and psi a potential
    if(!o.probes.empty() && (whole || o.pair != 0.0)) throw std::runtime_error("seakeeping (Rankine): probes: one ship only");
    if(o.near_body && (whole || o.pair != 0.0 || !o.modes.empty()))
        throw std::runtime_error("seakeeping (Rankine): near_body: one ship, rigid modes");
    if(o.near_body && (!o.double_body || !o.fade.empty() || !o.near_fade.empty() || o.steady_wave > 0.0))
        throw std::runtime_error("seakeeping (Rankine): near_body needs the double-body flow, tangent to the hull: not with neumann_kelvin, "
                                 "uniform_fade, near_fade or steady_wave");
    if(pair)
    {
        if(nflex > 0 || !o.near_fade.empty() || o.steady_restoring || o.solver != 0 || !o.motions.empty())
            throw std::runtime_error("seakeeping (Rankine): pair not with generalized modes, near_fade, steady_restoring or solver iterative");
        // the six rigid modes with ship B as the mirror image (parity +1) and as minus it (-1)
        ND = 12;
        par = {1, 1, 1, 1, 1, 1, -1, -1, -1, -1, -1, -1};
        panel_mesh c;
        c.append(m, 0, 1.0, 0.0, Vec3(0.0, -yc, 0.0));
        wl = waterline(c);
    }
    else if(whole)
    {
        if(nsh > 2 || o.pair != 0.0 || nflex > 0 || !o.near_fade.empty() || o.steady_restoring || o.solver != 0 || !o.motions.empty() || o.control > 0.0)
            throw std::runtime_error("seakeeping (Rankine): ships: one or two, not with pair, generalized modes, near_fade, steady_restoring, "
                                     "control or solver iterative");
        // six rigid modes per ship, no parity (0: every mode in the one system)
        ND = 6*nsh;
        par.assign(ND, 0);
        for(int b = 0; b < nsh; ++b)
        {
            panel_mesh c;
            for(const panel &q : m.p)
                if(!q.lid && q.body == b)
                {
                    std::vector<Vec3> v;
                    for(int k = 0; k < q.nv; ++k) v.push_back(q.v[k] - Vec3(0.0, o.ships[b].ref(1), 0.0));
                    c.add(v, 0, false, q.warp);
                }
            wls.push_back(waterline(c));
        }
        // the ships may differ in length and lie at different x (the grid's columns at every stem and stern, solve());
        // the lengths in the grid and the output are the longest ship's
        wl = wls[0];
        for(int b = 1; b < nsh; ++b)
        {
            if(wls[b].xb - wls[b].xs > wl.xb - wl.xs) wl = wls[b];
            if(!(o.ships[b].ref(1) < o.ships[b - 1].ref(1)))
                throw std::runtime_error("seakeeping (Rankine): ships: the first ship at the larger y");
        }
    }
    else
    wl = waterline(m);
    L = wl.xb - wl.xs;
    double ext = 0.0;
    for(const panel &q : m.p)
        for(int k = 0; k < q.nv; ++k) ext = std::max(ext, q.v[k].cwiseAbs().maxCoeff());
    const double tol = 1.0e-6*std::max(ext, 1.0e-12);
    int nneg = 0;
    for(const panel &q : m.p)
    {
        if(q.lid) continue;
        const double e = std::max(1.0e-9*q.size, tol);
        if(whole)
        {
            hull.push_back(q);
            hb.push_back(q.body);
            ++nneg;
        }
        else if(pair)
        {
            for(int k = 0; k < q.nv; ++k)
                if(!(q.v[k](1) > e)) throw std::runtime_error("seakeeping (Rankine): pair: ship A must lie in y > 0 (offset larger than its half breadth)");
            hull.push_back(q);
            ++nneg;
        }
        else if(q.c(1) > e) hull.push_back(q);
        else if(q.c(1) < -e) ++nneg;
        else throw std::runtime_error("seakeeping (Rankine): a hull panel lies on y = 0; split the mesh there");
    }
    nH = (int)hull.size();
    if(nH == 0 || nneg != nH)
        throw std::runtime_error("seakeeping (Rankine): the hull must be symmetric about y = 0 (both sides meshed)");
    // the modes split by parity about y = 0: the reference point on the centre plane (pair: on ship A's, at y = +pair)
    if(!whole && std::fabs(o.ref(1) - (o.pair > 0.0 ? o.pair : 0.0)) > 1e-9*std::max(1.0, std::fabs(o.ref(1))))
        throw std::runtime_error("seakeeping (Rankine): the reference point must lie on the ship's centre plane (ref y = 0)");
    if(o.depth > 0.0)
    {
        double zb = 0.0;
        for(const panel &q : hull) for(int k = 0; k < q.nv; ++k) zb = std::min(zb, q.v[k](2));
        if(!(zb > -o.depth)) throw std::runtime_error("seakeeping (Rankine): the hull reaches the sea bed (depth " + std::to_string(o.depth) + " m)");
        // the hull and its image about the bed are 2 (depth - draught) apart: panels of the bottom larger than that do not see it
        double sb = 0.0;
        for(const panel &q : hull) if(q.c(2) < 0.9*zb) sb = std::max(sb, q.size);
        if(o.verbose && sb > 2.0*(o.depth + zb))
            std::printf("seakeeping (Rankine): warning: the hull's bottom panels (up to %.3g m) are larger than twice the water under the keel "
                        "(%.3g m): a finer hull mesh\n", sb, o.depth + zb);
    }
    if(o.tank > 0.0)
    {
        if(whole || pair) throw std::runtime_error("seakeeping (Rankine): tank: one ship on the centre line");
        if(!(yc + *std::max_element(wl.y.begin(), wl.y.end()) < 0.5*o.tank)) throw std::runtime_error("seakeeping (Rankine): the hull is wider than the tank");
        if(o.control > 0.0) throw std::runtime_error("seakeeping (Rankine): tank: not with the control surface");
    }
    // the double-body flow per U = 1: dphi/dn = n_x (fade_potential: s(x) n_x)
    Eigen::MatrixXd A(nH, nH);
    Eigen::VectorXd b(nH);
    for(int i = 0; i < nH; ++i)
    {
        b(i) = (o.fade_potential ? db_share(hull[i].c(0)) : 1.0)*hull[i].n(0);
        for(int j = 0; j < nH; ++j)
        {
            double s;
            A(i, j) = f4*hull[i].n.dot(panel_images(hull[j], hull[i].c, i == j, whole ? 0 : 1, 1, s, o.depth, o.tank));
        }
    }
    sdb = A.partialPivLu().solve(b);
    db_v.resize(nH);
    db_v1.resize(nH);
    db_v2.resize(nH);
    for(int i = 0; i < nH; ++i)
    {
        const double hh = 0.25*hull[i].size;
        db_v[i] = db_velocity(hull[i].c, i);
        db_v1[i] = db_velocity(hull[i].c + hh*hull[i].n, -1);
        db_v2[i] = db_velocity(hull[i].c + 2.0*hh*hull[i].n, -1);
    }
    // the steady wave in the base flow (rankine_options::steady_wave): Dawson's solution on the same mesh at that speed
    if(o.steady_wave > 0.0)
    {
        if(whole || pair || nflex > 0) throw std::runtime_error("seakeeping (Rankine): steady_wave: one ship, rigid modes");
        if(!o.double_body) throw std::runtime_error("seakeeping (Rankine): steady_wave: not with the uniform stream (neumann_kelvin)");
        const double Us = o.steady_wave;
        sw_ro.rho = o.rho; sw_ro.g = o.g; sw_ro.L = L; sw_ro.U = {Us}; sw_ro.depth = o.depth; sw_ro.tank = o.tank;
        sw_ro.michell = false; sw_ro.dawson = true;
        sw_ro.fs_up = std::max(0.75, o.fs_up); sw_ro.fs_down = std::max(1.5, o.fs_down); sw_ro.fs_width = std::max(0.6, o.fs_width);
        sw_ro.fs_per_wave = o.sw_fs_per_wave; sw_ro.fs_points = o.sw_points;
        sw_ro.solver = o.solver; sw_ro.verbose = o.verbose;
        sw = std::make_shared<dawson_solver>(m, sw_ro);
        if(sw->n_hull() != nH) throw std::runtime_error("seakeeping (Rankine): steady_wave: Dawson's hull differs from this one");
        resistance_result rr;
        rr.U = Us; rr.L = L; rr.S = wl.S; rr.Fr = Us/std::sqrt(o.g*L);
        sw_ro.raven = o.steady_surface ? o.steady_nonlinear : 0;
        sw_ro.raven_raise = o.nl_raise; sw_ro.raven_relax = o.nl_relax; sw_ro.raven_tol = o.nl_tol;
        sw->solve(Us, rr);
        sw->wave_field();
        if(sw_ro.raven > 0 && !o.ss_freeboard.p.empty()) sw->set_freeboard(o.ss_freeboard);
        if(sw_ro.raven > 0) sw->solve_nonlinear(Us, rr);
        double vmax = 0.0;
#pragma omp parallel for schedule(dynamic, 8) reduction(max:vmax)
        for(int i = 0; i < nH; ++i)
        {
            const double hh = 0.25*hull[i].size, f = (o.fade_potential && o.sw_fade ? db_share(hull[i].c(0)) : 1.0)/Us;
            db_v[i] += f*sw->hull_wave[i];
            db_v1[i] += f*sw->wave_velocity(hull[i].c + hh*hull[i].n);
            db_v2[i] += f*sw->wave_velocity(hull[i].c + 2.0*hh*hull[i].n);
            vmax = std::max(vmax, sw->hull_wave[i].norm()/Us);
        }
        if(o.verbose)
            std::printf("seakeeping (Rankine): steady_wave: Dawson at %.4g m/s (Fn %.3f), wave resistance %.4g N, the wave's velocity "
                        "on the hull up to %.3g U\n", Us, rr.Fr, rr.dawson_p + rr.dawson_wl, vmax);
    }
    // the steady surface (rankine_options::steady_surface): the hull wetted up to zeta_s, the base flow there from the hull
    // at rest
    if(o.steady_surface)
    {
        if(whole || pair) throw std::runtime_error("seakeeping (Rankine): steady_surface: one ship");
        if(!o.double_body) throw std::runtime_error("seakeeping (Rankine): steady_surface: not with the uniform stream (neumann_kelvin)");
        // (without steady_wave: the double body's surface z = 0, a check of the condition against fs_dawson + fs_phizz)
        if(sw) sw->surface_field();
        double zmax = 0.0, ztr = 0.0, tdr = 0.0;
        for(const panel &q : hull) for(int k = 0; k < q.nv; ++k) tdr = std::max(tdr, -q.v[k](2));
        for(double x = wl.xs; x <= wl.xb; x += 1.0e-3*L)
        {
            const double z = ss_zeta(x, wl.half_breadth(x));
            zmax = std::max(zmax, std::fabs(z)); ztr = std::max(ztr, -z);
        }
        hull0 = hull;
        const bool cut = !o.ss_freeboard.p.empty();
        double zb = 0.0;
        if(cut)
        {
            // the hull with its freeboard cut at zeta_s (its half y > 0); a vertex within 2 % of the waterline panels'
            // median size of zeta_s is put on it
            std::vector<panel> full;
            for(const panel &q : o.ss_freeboard.p) if(!q.lid && q.c(1) > std::max(1.0e-9*q.size, tol)) full.push_back(q);
            std::vector<double> sz;
            for(const panel &q : hull0)
                for(int k = 0; k < q.nv; ++k) if(std::fabs(q.v[k](2)) <= q.warp + 1.0e-9*(1.0 + q.size)) {sz.push_back(q.size); break;}
            if(full.empty() || sz.empty()) throw std::runtime_error("seakeeping (Rankine): ss_freeboard: no hull, or no waterline at rest");
            std::nth_element(sz.begin(), sz.begin() + sz.size()/2, sz.end());
            std::vector<Vec3> wp;
            hull = hull_cut(full, [&](double x) {return ss_zeta(x, wl.half_breadth(x));}, 0.02*sz[sz.size()/2], &wl_mask, &wp);
            dry_transom(hull, &wl_mask);
            wl_dy.clear();
            for(const Vec3 &x : wp) wl_dy.push_back({x(0), std::fabs(x(1)) - wl.half_breadth(x(0))});
            std::sort(wl_dy.begin(), wl_dy.end());
            nH = (int)hull.size();
            db_v.assign(nH, Vec3::Zero());
            db_v1.assign(nH, Vec3::Zero());
            db_v2.assign(nH, Vec3::Zero());
        }
        else
        {
            // (the troughs squeeze the band, the crests stretch it)
            zb = o.ss_band > 0.0 ? o.ss_band : std::min(std::max(4.0*ztr, 0.25*tdr), 0.6*tdr);
            if(!(2.0*ztr < zb)) throw std::runtime_error("seakeeping (Rankine): steady_surface: ss_band below twice the steady wave's trough at the hull");
            hull = hull_band(hull0, [&](double x) {return ss_zeta(x, wl.half_breadth(x));}, zb, &wl_dy);
        }
        int nmv = 0;
#pragma omp parallel for schedule(dynamic, 8) reduction(+:nmv)
        for(int i = 0; i < nH; ++i)
        {
            if(!cut && (hull[i].c - hull0[i].c).norm() <= 1.0e-12*(1.0 + hull0[i].size)) continue;
            ++nmv;
            const double hh = 0.25*hull[i].size, f = (o.fade_potential && o.sw_fade ? db_share(hull[i].c(0)) : 1.0)/o.steady_wave;
            // on the hull: the flow just off it, its normal part that of the hull condition (W . n = 0; fade_potential:
            // -(1 - s) n_x); the steady wave's part that at the panel at rest
            Vec3 v = db_velocity(hull[i].c + 1.0e-3*hull[i].size*hull[i].n, -1);
            const double wn = o.fade_potential ? -(1.0 - db_share(hull[i].c(0)))*hull[i].n(0) : 0.0;
            v += (wn - v.dot(hull[i].n))*hull[i].n;
            db_v[i] = v + (sw ? Vec3(f*(cut ? sw->wave_on(hull[i]) : sw->hull_wave[i])) : Vec3::Zero());
            auto below = [&](Vec3 x) {x(2) = std::min(x(2), -0.5*hull[i].size); return x;};
            db_v1[i] = db_velocity(hull[i].c + hh*hull[i].n, -1) + (sw ? Vec3(f*sw->wave_velocity(below(hull[i].c + hh*hull[i].n))) : Vec3::Zero());
            db_v2[i] = db_velocity(hull[i].c + 2.0*hh*hull[i].n, -1) + (sw ? Vec3(f*sw->wave_velocity(below(hull[i].c + 2.0*hh*hull[i].n))) : Vec3::Zero());
        }
        if(o.verbose)
        {
            if(cut) std::printf("seakeeping (Rankine): steady_surface: the steady wave at the hull up to %.4g m, the hull with its freeboard "
                                "cut there: %d panels (at rest %d)\n", zmax, nH, (int)hull0.size());
            else std::printf("seakeeping (Rankine): steady_surface: the steady wave at the hull up to %.4g m, the band %.4g m deep, %d of %d "
                             "hull panels moved\n", zmax, zb, nmv, nH);
        }
    }
    // neighbours: panels sharing a vertex; across y = 0 the mirrored panels sharing a vertex on the centre plane. The
    // vertices are matched within a fraction of the panel size: setup moves the vertices of a warped quadrilateral onto
    // its mean plane, so neighbours do not share them exactly
    {
        nb.assign(nH, {});
        nbs.assign(nH, {});
        t1.resize(nH);
        t2.resize(nH);
        for(int i = 0; i < nH; ++i)
        {
            const panel &h = hull[i];
            Vec3 e = Vec3(1.0, 0.0, 0.0) - h.n(0)*h.n;
            if(e.norm() < 0.3) e = Vec3(0.0, 0.0, 1.0) - h.n(2)*h.n;
            t1[i] = e.normalized();
            t2[i] = h.n.cross(t1[i]);
            std::vector<std::pair<int, bool>> js;
            for(int j = 0; j < nH; ++j)
            {
                const panel &q = hull[j];
                const double tv = 0.1*std::min(h.size, q.size);
                for(int mi = 0; mi < (whole ? 1 : 2); ++mi)
                {
                    if(mi == 0 && j == i) continue;
                    const Vec3 cq = mi == 0 ? q.c : Vec3(q.c(0), -q.c(1), q.c(2));
                    if((cq - h.c).norm() > h.size + q.size + tv) continue;
                    bool share = false;
                    for(int a = 0; a < h.nv && !share; ++a)
                        for(int b = 0; b < q.nv && !share; ++b)
                        {
                            const Vec3 vb = mi == 0 ? q.v[b] : Vec3(q.v[b](0), -q.v[b](1), q.v[b](2));
                            share = (h.v[a] - vb).norm() < tv;
                        }
                    if(share) js.push_back({j, mi == 1});
                }
            }
            std::sort(js.begin(), js.end());
            js.erase(std::unique(js.begin(), js.end()), js.end());
            // weighted least squares f_j - f_i = g1 u_j + g2 v_j, weights 1/|d|^2; for all neighbours and for those whose
            // normal is within 45 degrees (all if too few); none for a panel without a well-conditioned set (the gradient
            // there is zero, the m-terms by the one-sided difference)
            auto fit = [&](const std::vector<std::pair<int, bool>> &ks, std::vector<nbr> &out)
            {
                double s11 = 0.0, s12 = 0.0, s22 = 0.0;
                std::vector<double> uu, vv, ww;
                for(const auto &jm : ks)
                {
                    const Vec3 &cj = hull[jm.first].c;
                    const Vec3 d = (jm.second ? Vec3(cj(0), -cj(1), cj(2)) : cj) - h.c;
                    const double w = 1.0/std::max(d.squaredNorm(), 1e-30), u = d.dot(t1[i]), v = d.dot(t2[i]);
                    uu.push_back(u); vv.push_back(v); ww.push_back(w);
                    s11 += w*u*u; s12 += w*u*v; s22 += w*v*v;
                }
                // at least 3 neighbours, not nearly in a line (the smaller eigenvalue of the normal matrix above 2 % of
                // the larger: two neighbours at a bulb's tip gave |dW/dn| = 3e4 U)
                const double det = s11*s22 - s12*s12, tr = s11 + s22;
                if(ks.size() < 3 || !(det > 0.02*tr*tr)) return false;
                out.clear();
                for(size_t m = 0; m < ks.size(); ++m)
                    out.push_back({ks[m].first, ks[m].second, ww[m]*(s22*uu[m] - s12*vv[m])/det, ww[m]*(s11*vv[m] - s12*uu[m])/det});
                return true;
            };
            if(!fit(js, nb[i])) continue;
            std::vector<std::pair<int, bool>> ss;
            for(const auto &jm : js)
            {
                const Vec3 &nq = hull[jm.first].n;
                if((jm.second ? Vec3(nq(0), -nq(1), nq(2)) : nq).dot(h.n) > std::sqrt(0.5)) ss.push_back(jm);
            }
            if(!fit(ss, nbs[i])) nbs[i] = nb[i];
        }
    }
}

template<class V>
std::vector<Eigen::Matrix<typename V::Scalar, 3, 1>> rankine_seakeeping::hull_gradient(const V &f, const V &f1, const V &f2, int p,
                                                                                         bool smooth) const
{
    using T = typename V::Scalar;
    std::vector<Eigen::Matrix<T, 3, 1>> g(nH);
    for(int i = 0; i < nH; ++i)
    {
        T g1 = 0.0, g2 = 0.0;
        for(const nbr &b : (smooth ? nbs : nb)[i])
        {
            const T d = (b.mirror ? T(double(p))*f(b.j) : f(b.j)) - f(i);
            g1 += b.a1*d;
            g2 += b.a2*d;
        }
        const double hh = 0.25*hull[i].size;
        const T dn = (-3.0*f(i) + 4.0*f1(i) - f2(i))/(2.0*hh);
        g[i] = t1[i].cast<T>()*g1 + t2[i].cast<T>()*g2 + hull[i].n.cast<T>()*dn;
    }
    return g;
}

Vec3 rankine_seakeeping::db_velocity(const Vec3 &x, int self) const
{
    Vec3 v(-1.0, 0.0, 0.0);
    double s;
    const std::vector<panel> &hr = hull0.empty() ? hull : hull0;
    for(int j = 0; j < (int)hr.size(); ++j) v += f4*sdb(j)*panel_images(hr[j], x, j == self, whole ? 0 : 1, 1, s, o.depth, o.tank);
    return v;
}

Vec3 rankine_seakeeping::fs_steady(const Vec3 &x) const
{
    Vec3 v = db_velocity(x, -1);
    if(sw) v += (o.fade_potential && o.sw_fade ? db_share(x(0)) : 1.0)/o.steady_wave*sw->fs_wave_velocity(x(0), x(1));
    return v;
}

double rankine_seakeeping::ss_zeta(double x, double y) const
{
    double z = 0.0, H[6], T[6];
    Vec3 V;
    if(sw) sw->surface_at(x, y, z, V, H, T);
    return o.ss_scale*db_share(x)*z;
}

bool rankine_seakeeping::wl_edge(int i, int k) const
{
    if(!wl_mask.empty()) return (wl_mask[i] >> k) & 1;
    const panel &h0 = hull0.empty() ? hull[i] : hull0[i];      // (steady_surface, the band: the edge as at rest)
    return waterline_edge(h0, k, 1.0e-3*h0.size);
}

double rankine_seakeeping::wl_shift(double x) const
{
    if(wl_dy.empty()) return 0.0;
    if(x <= wl_dy.front().first) return wl_dy.front().second;
    if(x >= wl_dy.back().first) return wl_dy.back().second;
    const auto it = std::lower_bound(wl_dy.begin(), wl_dy.end(), std::make_pair(x, -1.0e300));
    const auto a = std::prev(it);
    const double t = it->first > a->first ? (x - a->first)/(it->first - a->first) : 0.0;
    return (1.0 - t)*a->second + t*it->second;
}

double rankine_seakeeping::db_share(double x) const
{
    double s = 1.0;
    for(const auto &f : o.fade)
    {
        const double t = std::min(1.0, std::max(0.0, (x - f.first)/(f.second - f.first)));
        s *= t*t*(3.0 - 2.0*t);
    }
    return s;
}

void rankine_seakeeping::hull_modes(double U, std::vector<VecX> &nj, std::vector<VecX> &mj) const
{
    nj.assign(nH, VecX::Zero(ND));
    mj.assign(nH, VecX::Zero(ND));
    // dW/dn of the double-body flow from surface derivatives (W . n = 0 and curl W = 0 on the hull):
    // dW/dn = -(div_S W) n - sum_a (W . dn/dt_a) t_a, with the tangential derivatives of W and n by least squares over the
    // neighbouring panels. It converges with the mesh; the one-sided difference from points at a fixed fraction of the
    // panel size off the hull does not (on a sphere 47 % rms error on any mesh, against 7, 2.3, 1.4 % here)
    std::vector<Vec3> gW[3], gn[3];
    if(o.double_body && o.m_surface)
        for(int c = 0; c < 3; ++c)
        {
            Eigen::VectorXd fw(nH), fn(nH);
            for(int i = 0; i < nH; ++i) {fw(i) = db_v[i](c); fn(i) = hull[i].n(c);}
            gW[c] = hull_gradient(fw, fw, fw, c == 1 ? -1 : 1);    // the normal parts (f1 = f2 = f) are zero
            gn[c] = hull_gradient(fn, fn, fn, c == 1 ? -1 : 1, true);   // the curvature, not across sharp edges
        }
    // fade_potential: W . n = -(1 - s) n_x is not zero; with curl W = 0, t . dW/dn = n . dW/dt = d(W . n)/dt - W . dn/dt,
    // grad (W . n) = n_x s' e_x - (1 - s) grad n_x with the same grad n_x as in the curvature term (at s = 0 the two
    // cancel: the uniform stream has no dW/dn)
    std::vector<Vec3> gq;
    if(o.double_body && o.m_surface && o.fade_potential)
    {
        gq.resize(nH);
        const double hx = 1.0e-6*std::max(1.0, std::fabs(hull[0].c(0)));
        for(int i = 0; i < nH; ++i)
        {
            const double x = hull[i].c(0);
            gq[i] = hull[i].n(0)*(db_share(x + hx) - db_share(x - hx))/(2.0*hx)*Vec3(1.0, 0.0, 0.0) - (1.0 - db_share(x))*gn[0][i];
        }
    }
    for(int i = 0; i < nH; ++i)
    {
        const panel &h = hull[i];
        // ships: the modes of the panel's ship, about its reference point
        const int m0 = whole ? 6*hb[i] : 0;
        const Vec3 &rf = whole ? o.ships[hb[i]].ref : o.ref;
        nj[i].segment<6>(m0) = gen_normal(h.c, h.n, rf);
        Vec3 W0(-U, 0.0, 0.0), dW = Vec3::Zero();
        if(o.double_body)
        {
            W0 = U*base_flow(db_v[i], h.c(0));
            if(o.m_surface && nb[i].size() >= 3)
            {
                Vec3 dv[2], dn[2];
                const Vec3 *tt[2] = {&t1[i], &t2[i]};
                for(int a = 0; a < 2; ++a)
                {
                    dv[a] = Vec3(gW[0][i].dot(*tt[a]), gW[1][i].dot(*tt[a]), gW[2][i].dot(*tt[a]));
                    dn[a] = Vec3(gn[0][i].dot(*tt[a]), gn[1][i].dot(*tt[a]), gn[2][i].dot(*tt[a]));
                }
                dW = U*(-(t1[i].dot(dv[0]) + t2[i].dot(dv[1]))*h.n - db_v[i].dot(dn[0])*t1[i] - db_v[i].dot(dn[1])*t2[i]);
                if(o.fade_potential) dW += U*(gq[i].dot(t1[i])*t1[i] + gq[i].dot(t2[i])*t2[i]);
            }
            else
            {
                const double hh = 0.25*h.size;
                dW = U*(-3.0*db_v[i] + 4.0*db_v1[i] - db_v2[i])/(2.0*hh);
            }
            if(!o.fade_potential) dW *= db_share(h.c(0));
        }
        mj[i].segment<3>(m0) = -dW;
        mj[i].segment<3>(m0 + 3) = -h.n.cross(W0) - (h.c - rf).cross(dW);
        // generalized modes: n . [(W . grad) u - (u . grad) W], grad W symmetric (dW = (n . grad) W)
        if(pair) {nj[i].tail<6>() = nj[i].head<6>(); mj[i].tail<6>() = mj[i].head<6>();}
        for(int q = 0; q < nflex; ++q)
        {
            Vec3 u; Mat3 G;
            o.modes[q].displacement(h.c, u, G);
            nj[i](6 + q) = u.dot(h.n);
            mj[i](6 + q) = h.n.dot(G*W0) - u.dot(dW);
        }
    }
}

MatX rankine_seakeeping::restoring() const
{
    std::vector<const flex_mode*> fm;
    for(const flex_mode &q : o.modes) fm.push_back(&q);
    MatX C = flex_restoring(mesh, 0, o.ref, fm, o.rho*o.g);
    if(o.mode_mass > 0.0 && !fm.empty()) C.bottomRightCorner(fm.size(), fm.size()) += flex_geometric(mesh, 0, fm, o.rho*o.g, o.g, o.mode_mass, o.mode_zg);
    return C;
}

rankine_seakeeping::infinite_limit rankine_seakeeping::infinite_frequency(double U) const
{
    std::vector<VecX> nj, mj;
    hull_modes(U, nj, mj);
    const std::vector<int> &sgn = par;
    const int np = (int)o.probes.size();
    infinite_limit r{MatX::Zero(ND, ND), MatX::Zero(ND, ND), MatX::Zero(ND, ND), MatX::Zero(4*np, ND), MatX::Zero(4*np, ND)};
    const double rho = o.rho;
    if(whole) throw std::runtime_error("seakeeping (Rankine): ships: no infinite-frequency limit yet");
    for(int p = 1; p >= -1; p -= 2)
    {
        std::vector<int> modes;
        for(int d = 0; d < ND; ++d) if(sgn[d] == p) modes.push_back(d);
        const int nr = (int)modes.size();
        // the images: parity p about y = 0, odd about z = 0 (phi = 0 on the free surface)
        Eigen::MatrixXd M(nH, nH), S(nH, nH), rhs(nH, 2*nr), G[3];
        if(o.direct_pressure) for(int k = 0; k < 3; ++k) G[k].resize(nH, nH);
        for(int i = 0; i < nH; ++i)
        {
            for(int j = 0; j < nH; ++j)
            {
                double sv;
                const Vec3 gv = f4*panel_images(hull[j], hull[i].c, i == j, p, -1, sv, o.depth, o.tank);
                M(i, j) = hull[i].n.dot(gv);
                S(i, j) = f4*sv;
                if(o.direct_pressure) for(int k = 0; k < 3; ++k) G[k](i, j) = gv(k);
            }
            for(int c = 0; c < nr; ++c) {rhs(i, c) = nj[i](modes[c]); rhs(i, nr + c) = mj[i](modes[c]);}
        }
        const Eigen::MatrixXd sig = M.partialPivLu().solve(rhs);
        const Eigen::MatrixXd ph = S*sig;    // psi, chi on the hull
        for(int a = 0; a < np; ++a)
        {
            MatX G4(4, nH);
            for(int j = 0; j < nH; ++j)
            {
                double sv;
                G4.block<3,1>(1, j) = f4*panel_images(hull[j], o.probes[a], false, p, -1, sv, o.depth, o.tank);
                G4(0, j) = f4*sv;
            }
            const MatX v = G4*sig;
            for(int c = 0; c < nr; ++c) {r.pn.block<4,1>(4*a, modes[c]) = v.col(c); r.pm.block<4,1>(4*a, modes[c]) = v.col(nr + c);}
        }
        // direct: W . grad psi, W . grad chi on the hull (the normal part of the body condition)
        Eigen::MatrixXd wg, fl[3];       // fl: (W . n) grad psi, grad chi (hull_flux)
        const bool flux = o.direct_pressure && o.hull_flux;
        if(o.direct_pressure)
        {
            const Eigen::MatrixXd gx = G[0]*sig, gy = G[1]*sig, gz = G[2]*sig;
            wg.resize(nH, 2*nr);
            if(flux) for(int k = 0; k < 3; ++k) fl[k].resize(nH, 2*nr);
            for(int i = 0; i < nH; ++i)
            {
                const Vec3 &n = hull[i].n, W = o.double_body ? Vec3(U*base_flow(db_v[i], hull[i].c(0))) : Vec3(-U, 0.0, 0.0);
                for(int c = 0; c < 2*nr; ++c)
                {
                    const double vn = n(0)*gx(i, c) + n(1)*gy(i, c) + n(2)*gz(i, c);
                    wg(i, c) = W(0)*gx(i, c) + W(1)*gy(i, c) + W(2)*gz(i, c) + (rhs(i, c) - vn)*W.dot(n);
                    if(flux)
                    {
                        const Vec3 gr = Vec3(gx(i, c), gy(i, c), gz(i, c)) + (rhs(i, c) - vn)*n;
                        for(int k = 0; k < 3; ++k) fl[k](i, c) = W.dot(n)*gr(k);
                    }
                }
            }
        }
        // (W . n) a_d . grad of column c at panel i, a_d the rigid displacement of mode d
        auto fx = [&](int i, int c, int d)
        {
            if(!flux || d >= 6) return 0.0;
            const Vec3 f(fl[0](i, c), fl[1](i, c), fl[2](i, c));
            if(d < 3) return f(d);
            Vec3 e = Vec3::Zero();
            e(d - 3) = 1.0;
            return e.cross(Vec3(hull[i].c - o.ref)).dot(f);
        };
        for(int c = 0; c < nr; ++c)
            for(int d : modes)
            {
                double a = 0.0, b = 0.0, cc = 0.0;
                for(int i = 0; i < nH; ++i)
                {
                    const double w = 2.0*hull[i].area;      // both halves
                    a += -w*ph(i, c)*nj[i](d);
                    if(o.direct_pressure)
                    {
                        b += -w*((ph(i, nr + c) + wg(i, c))*nj[i](d) - fx(i, c, d));
                        cc += -w*(wg(i, nr + c)*nj[i](d) - fx(i, nr + c, d));
                    }
                    else
                    {
                        b += w*(mj[i](d)*ph(i, c) - ph(i, nr + c)*nj[i](d));
                        cc += w*mj[i](d)*ph(i, nr + c);
                    }
                }
                r.A(d, modes[c]) = rho*a;
                r.B(d, modes[c]) = rho*b;
                r.C(d, modes[c]) = rho*cc;
            }
    }
    return r;
}

MatX rankine_seakeeping::steady_restoring(double U) const
{
    if(pair || whole) throw std::runtime_error("seakeeping (Rankine): pair, ships: no database and no steady_restoring yet");
    MatX C = MatX::Zero(ND, ND);
    if(!o.double_body || !(U > 0.0)) return C;
    std::vector<VecX> nj, mj;
    hull_modes(U, nj, mj);
    // q = (|W|^2 - U^2)/2 at the centroids, its gradient along the hull by the surface derivatives of the m-terms and
    // across it from n . grad q = W . (n . grad) W
    Eigen::VectorXd q(nH);
    std::vector<Vec3> W(nH);
    for(int i = 0; i < nH; ++i)
    {
        W[i] = U*base_flow(db_v[i], hull[i].c(0));
        q(i) = 0.5*(W[i].squaredNorm() - U*U);
    }
    const std::vector<Vec3> gt = hull_gradient(q, q, q, 1);
    auto add = [&](const Vec3 &x, const Vec3 &n, double w, const Vec3 *gp, double ps, bool strip)
    {
        const Vec3 r = x - o.ref;
        const Eigen::Matrix<double, 6, 1> N = gen_normal(x, n, o.ref);
        for(int k = 0; k < 6; ++k)
        {
            Vec3 e = Vec3::Zero();
            e(k%3) = 1.0;
            const Vec3 a = k < 3 ? e : Vec3(e.cross(r));
            const Vec3 dn = k < 3 ? Vec3(Vec3::Zero()) : Vec3(e.cross(n));
            const Vec3 dm = k < 3 ? Vec3(e.cross(n)) : Vec3(e.cross(r.cross(n)));
            for(int j = 0; j < 6; ++j)
            {
                if(par[j] != par[k]) continue;
                if(strip) C(j, k) -= w*ps*N(j)*a(2);
                else C(j, k) += w*(a.dot(*gp)*N(j) + ps*(j < 3 ? dn(j) : dm(j - 3)));
            }
        }
    };
    for(int i = 0; i < nH; ++i)
    {
        const panel &h = hull[i];
        const Vec3 dW = -mj[i].head<3>();          // (n . grad) W
        const Vec3 gp = -o.rho*(gt[i] + h.n*W[i].dot(dW));
        add(h.c, h.n, 2.0*h.area, &gp, -o.rho*q(i), false);
        // the strip at the water line (the pressure of the panel above the edge; not under a flat counter, as wl_min_nh)
        const double nh = std::hypot(h.n(0), h.n(1));
        if(nh < o.wl_min_nh) continue;
        for(int k = 0; k < h.nv; ++k)
        {
            const Vec3 &a = h.v[k], &c = h.v[(k + 1)%h.nv];
            if(wl_edge(i, k))
                add(Vec3(0.5*(a(0) + c(0)), 0.5*(a(1) + c(1)), 0.0), h.n, 2.0*(c - a).norm()/nh, nullptr, -o.rho*q(i), true);
        }
    }
    return C;
}

hydro_db rankine_seakeeping::database(const std::vector<seakeeping_result> &r, const seakeeping_options &so,
                                      const std::vector<double> &raw) const
{
    return database(std::vector<std::vector<seakeeping_result>>{r}, std::vector<double>{so.beta}, so,
                    raw.empty() ? std::vector<std::vector<double>>{} : std::vector<std::vector<double>>{raw});
}

hydro_db rankine_seakeeping::database(const std::vector<std::vector<seakeeping_result>> &rh, const std::vector<double> &beta,
                                      const seakeeping_options &so, const std::vector<std::vector<double>> &raw) const
{
    if(pair || whole) throw std::runtime_error("seakeeping (Rankine): pair, ships: no database and no steady_restoring yet");
    if(rh.empty() || rh.size() != beta.size() || rh[0].empty()) throw std::runtime_error("seakeeping (Rankine): no results for the database");
    const int nh = (int)beta.size();
    for(int j=1; j<nh; ++j)
    {
        if(!(beta[j] > beta[j-1])) throw std::runtime_error("seakeeping (Rankine): database headings must ascend");
        if(rh[j].size() != rh[0].size()) throw std::runtime_error("seakeeping (Rankine): the headings need the same encounter frequencies");
    }
    if(!raw.empty())
    {
        if((int)raw.size() != nh) throw std::runtime_error("seakeeping (Rankine): the database's added resistance per heading");
        for(int j=0; j<nh; ++j)
            if(raw[j].size() != rh[j].size()) throw std::runtime_error("seakeeping (Rankine): the database's added resistance per result");
    }
    const std::vector<seakeeping_result> &r = rh[0];
    std::vector<std::vector<int>> ordh(nh);
    for(int j=0; j<nh; ++j)
    {
        std::vector<int> &ord = ordh[j];
        ord.resize(rh[j].size());
        for(size_t k = 0; k < rh[j].size(); ++k) ord[k] = (int)k;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) {return rh[j][a].we < rh[j][b].we;});
    }
    const std::vector<int> &ord = ordh[0];
    hydro_db db;
    db.resize(1, (int)r.size(), nh, ND - 6);
    db.rho = o.rho;
    db.g = o.g;
    db.depth = o.depth > 0.0 ? o.depth : -1.0;
    for(int j=0; j<nh; ++j) db.beta[j] = beta[j];
    const panel_hydrostatics hs = mesh.hydrostatics(0);
    const Vec3 &ref = o.ref;
    db.body[0].name = "ship";
    db.body[0].ref = ref;
    db.body[0].volume = hs.volume;
    db.body[0].cob = hs.cob;
    db.body[0].has_cob = true;
    {
        const double rg = o.rho*o.g, A = hs.awp, V = hs.volume;
        const double sx = hs.sx - ref(0)*A, sy = hs.sy - ref(1)*A;
        const double sxx = hs.sxx - 2.0*ref(0)*hs.sx + ref(0)*ref(0)*A, syy = hs.syy - 2.0*ref(1)*hs.sy + ref(1)*ref(1)*A;
        const double sxy = hs.sxy - ref(0)*hs.sy - ref(1)*hs.sx + ref(0)*ref(1)*A;
        MatX &C = db.C;
        C(2,2) = rg*A;
        C(2,3) = C(3,2) = rg*sy;
        C(2,4) = C(4,2) = -rg*sx;
        C(3,3) = rg*(syy + V*(hs.cob(2) - ref(2)));
        C(4,4) = rg*(sxx + V*(hs.cob(2) - ref(2)));
        C(3,4) = C(4,3) = -rg*sxy;
        C(3,5) = -rg*V*(hs.cob(0) - ref(0));
        C(4,5) = -rg*V*(hs.cob(1) - ref(1));
        C += restoring();
    }
    for(int q = 0; q < ND - 6; ++q)
    {
        db.mode[q].name = o.modes[q].name.empty() ? "mode" + std::to_string(q + 1) : o.modes[q].name;
        db.mode[q].body = 0;
        db.mode[q].frequency = o.modes[q].frequency;
        db.mode[q].mass = o.modes[q].mass;
    }
    for(size_t k = 0; k < r.size(); ++k)
    {
        const seakeeping_result &x = r[ord[k]];
        if(k > 0 && !(x.we > db.w[k - 1])) throw std::runtime_error("seakeeping (Rankine): two results at one encounter frequency");
        db.w[k] = x.we;
        db.A[k] = x.A;
        db.B[k] = x.B;
        for(int j=0; j<nh; ++j)
        {
            const seakeeping_result &y = rh[j][ordh[j][k]];
            if(std::fabs(y.we - x.we) > 1e-6*x.we)
                throw std::runtime_error("seakeeping (Rankine): the headings need the same encounter frequencies");
            db.X[k][j] = y.X.conjugate();      // exp(i w t)
            db.D[k][j] = VecX::Zero(ND);
            db.D[k][j](0) = -(raw.empty() ? y.raw : raw[j][ordh[j][k]]);     // the added resistance against the motion along +x
        }
    }
    db.has_drift = true;
    const infinite_limit inf = infinite_frequency(so.U);
    db.Ainf = inf.A;
    db.has_ainf = true;
    db.speed = so.U;
    db.Binf = inf.B;
    db.Cspeed = inf.C;
    if(o.steady_restoring) db.Cspeed += steady_restoring(so.U);
    db.check();
    return db;
}

std::vector<seakeeping_result> rankine_seakeeping::solve(const seakeeping_options &so)
{
    // one frequency at a time: the free-surface grid follows the shortest wave of each (the influence is cheap);
    // frequency_threads of them at once (each holds its own matrices: the memory of that many frequencies)
    if(!o.near_fade.empty()) return near_fade_solve(so, {so.beta}, {so.w0})[0];
    const int n = (int)so.w0.size();
    std::vector<seakeeping_result> all(n);
    std::exception_ptr err;
    const int nt = frequency_threads(n), inner = inner_threads(nt);
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
    for(int i = 0; i < n; ++i)
    {
        try
        {
            set_inner_threads(nt, inner);
            seakeeping_options one = so;
            one.w0 = {so.w0[i]};
            all[i] = solve_we(one, {so.beta})[0];
        }
        catch(...)
        {
#pragma omp critical(coral_rankine_err)
            if(!err) err = std::current_exception();
        }
    }
    if(err) std::rethrow_exception(err);
    return all;
}

// the loops inside a frequency share the threads left: max threads / nt each (nested regions; 1 with nt = 1: untouched)
int rankine_seakeeping::inner_threads(int nt) const
{
#ifdef _OPENMP
    if(nt > 1)
    {
        if(omp_get_max_active_levels() < 2) omp_set_max_active_levels(2);
        return std::max(1, omp_get_max_threads()/nt);
    }
#endif
    return 0;
}

void rankine_seakeeping::set_inner_threads(int nt, int inner) const
{
#ifdef _OPENMP
    if(nt > 1 && inner > 0) omp_set_num_threads(inner);
#endif
}

int rankine_seakeeping::frequency_threads(int n) const
{
    int t = std::max(1, std::min(o.frequency_threads, n));
#ifdef _OPENMP
    t = std::min(t, omp_get_max_threads());
#else
    t = 1;
#endif
    return t;
}

std::vector<std::vector<seakeeping_result>> rankine_seakeeping::solve_headings(const seakeeping_options &so,
                                                                               const std::vector<double> &beta,
                                                                               const std::vector<std::vector<double>> &w0)
{
    if(beta.empty() || w0.size() != beta.size()) throw std::runtime_error("seakeeping (Rankine): one list of w0 per heading");
    for(const auto &v : w0)
        if(v.size() != w0[0].size()) throw std::runtime_error("seakeeping (Rankine): the headings need the same encounter frequencies");
    if(!o.near_fade.empty()) return near_fade_solve(so, beta, w0);
    const int n = (int)w0[0].size();
    std::vector<std::vector<seakeeping_result>> r(beta.size(), std::vector<seakeeping_result>(n));
    std::exception_ptr err;
    const int nt = frequency_threads(n), inner = inner_threads(nt);
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
    for(int i = 0; i < n; ++i)
    {
        try
        {
            set_inner_threads(nt, inner);
            seakeeping_options one = so;
            one.w0.clear();
            for(size_t j = 0; j < beta.size(); ++j) one.w0.push_back(w0[j][i]);
            one.beta = beta[0];
            const auto ri = solve_we(one, beta);
            for(size_t j = 0; j < beta.size(); ++j) r[j][i] = ri[j];
        }
        catch(...)
        {
#pragma omp critical(coral_rankine_err)
            if(!err) err = std::current_exception();
        }
    }
    if(err) std::rethrow_exception(err);
    return r;
}

// near_fade (coral_panel_rankine.h): the motions of this flow, the added resistance of the faded one with them
std::vector<std::vector<seakeeping_result>> rankine_seakeeping::near_fade_solve(const seakeeping_options &so, const std::vector<double> &beta,
                                                                                const std::vector<std::vector<double>> &w0) const
{
    rankine_options a = o;
    a.near_fade.clear();
    a.near_field = false;
    std::vector<std::vector<seakeeping_result>> r = rankine_seakeeping(mesh, a).solve_headings(so, beta, w0);
    rankine_options b = o;
    b.near_fade.clear();
    b.fade = o.near_fade;
    b.fade_potential = true;
    for(size_t j = 0; j < beta.size(); ++j)
        for(size_t i = 0; i < r[j].size(); ++i) b.motions.push_back({w0[j][i], beta[j], r[j][i].xi});
    if(o.verbose) std::printf("seakeeping (Rankine): near_fade: the added resistance from the faded flow with these motions\n");
    const std::vector<std::vector<seakeeping_result>> f = rankine_seakeeping(mesh, b).solve_headings(so, beta, w0);
    for(size_t j = 0; j < beta.size(); ++j)
        for(size_t i = 0; i < r[j].size(); ++i)
        {
            seakeeping_result &x = r[j][i];
            const seakeeping_result &y = f[j][i];
            x.raw = y.raw; x.raw_fixed = y.raw_fixed;
            x.raw_near = y.raw_near; x.raw_near_fixed = y.raw_near_fixed; x.raw_near_parts = y.raw_near_parts;
            x.raw_ctrl = y.raw_ctrl; x.raw_ctrl_fixed = y.raw_ctrl_fixed; x.raw_ctrl_parts = y.raw_ctrl_parts;
            x.wl = y.wl; x.hull_p = y.hull_p;
        }
    return r;
}

std::vector<seakeeping_result> rankine_seakeeping::solve_we(const seakeeping_options &so, const std::vector<double> &beta)
{
    if(beta.size() != so.w0.size()) throw std::runtime_error("seakeeping (Rankine): one wave frequency per heading");
    using clk = std::chrono::steady_clock;
    const auto t0 = clk::now();
    auto secs = [&t0](){return std::chrono::duration<double>(clk::now() - t0).count();};
    const double g = o.g, rho = o.rho, U = so.U;
    // the heading being worked on (cb, sb: its cosine and sine, set per heading below); the first sets the grid
    std::vector<double> cbv, sbv;
    for(double b : beta) {cbv.push_back(std::cos(b)); sbv.push_back(std::sin(b));}
    double cb = cbv[0], sb = sbv[0];
    if(o.tank > 0.0)
        for(double sj : sbv) if(std::fabs(sj) > 1.0e-9) throw std::runtime_error("seakeeping (Rankine): tank: head or following waves only (they alone meet dphi/dn = 0 on the walls)");
    const cplx I(0.0, 1.0);
    if(!(U >= 0.0)) throw std::runtime_error("seakeeping (Rankine): the speed must not be negative");
    if(sw && std::fabs(U - o.steady_wave) > 1e-9*o.steady_wave)
        throw std::runtime_error("seakeeping (Rankine): steady_wave was solved at " + std::to_string(o.steady_wave) + " m/s, not at the speed " + std::to_string(U));
    // the radiation condition: the upwind difference (no waves ahead, tau > 1/4) or damping zones about the grid
    // (wn: the wave number of a frequency at this depth)
    const double hd = o.depth;
    const bool fd = hd > 0.0;
    auto wn = [&](double w) {return wave_field::wavenumber(w, hd, g);};
    if(fd && U*U >= g*hd)
        throw std::runtime_error("seakeeping (Rankine): depth: the speed must be below (g depth)^(1/2) = " + std::to_string(std::sqrt(g*hd)) + " m/s");
    const double we1 = so.w0[0] - wn(so.w0[0])*U*cb, tau1 = U*we1/g;
    for(size_t j = 1; j < beta.size(); ++j)
        if(std::fabs(so.w0[j] - wn(so.w0[j])*U*cbv[j] - we1) > 1e-9*std::fabs(we1))
            throw std::runtime_error("seakeeping (Rankine): the headings solved together need the same encounter frequency");
    if(!(we1 > 0.0)) throw std::runtime_error("seakeeping (Rankine): the encounter frequency is not positive (following waves)");
    // (finite depth: the waves ahead end at a lower tau, encounter_waves)
    const encounter_waves ew(U > 0.0 ? U : 1.0, we1, g, hd);
    const double tau_c = fd && U > 0.0 ? U*ew.we_c/g : 0.25;
    const bool beach = o.radiation == 2 || (o.radiation == 0 && !(tau1 > std::max(tau_c, o.damping_tau)));
    if(!beach && !(tau1 > tau_c))
        throw std::runtime_error("seakeeping (Rankine): the upwind radiation condition needs tau = U w_e/g > " + (fd ? std::to_string(tau_c) : std::string("1/4"))
                                 + " (no waves ahead of the ship); w0 = " + std::to_string(so.w0[0]) + " (radiation damping or auto)");
    // the shortest wave to resolve (the k1-wave behind, k4 for tau < 1/4; those decaying within the draft left out with the
    // damping zones) and the longest (the zone's width)
    double tdraft = 0.0;
    for(const panel &h : hull) for(int k = 0; k < h.nv; ++k) tdraft = std::max(tdraft, -h.v[k](2));
    const double K = wn(we1);
    double kmax = K, kmin = K;
    if(U > 0.0 && fd)
    {
        kmax = std::max(kmax, -ew.k1);
        kmin = std::min(kmin, -ew.k2);
        if(ew.low) kmin = std::min(kmin, ew.k3);
        if(beach) kmax = std::max(K, std::min(kmax, o.beach_kd/std::max(tdraft, 1e-9)));
    }
    else if(U > 0.0)
    {
        const double K0 = g/(U*U), s1 = std::sqrt(1.0 + 4.0*tau1);
        const double k1 = 0.5*K0*(1.0 + 2.0*tau1 + s1), k2 = 0.5*K0*(1.0 + 2.0*tau1 - s1);
        kmax = std::max(kmax, k1);
        kmin = std::min(kmin, k2);
        if(tau1 < 0.25) kmin = std::min(kmin, 0.5*K0*(1.0 - 2.0*tau1 - std::sqrt(1.0 - 4.0*tau1)));
        if(beach) kmax = std::max(K, std::min(kmax, o.beach_kd/std::max(tdraft, 1e-9)));
    }
    // tank: the waves along it are cos(2 pi p y/W) exp(i kx x), the open-water dispersion at k^2 = kx^2 + (2 pi p/W)^2, some slow or long
    // (near a cut-off, or carried along at nearly the ship's speed). A zone returns a wave into one of the same p that goes the other way
    // when the wave dies within less than the length 4 pi/|kx1 - kx2| of the two. With nu = strength w_e (x/bw)^2 it dies at about
    // x = (3 v bw^2/(strength w_e))^(1/3), v the relative group velocity: zones wider and weaker by one factor until x is that
    // length (at most eight times). DTC in a 7 m tank at zero speed, third mode 6.4 m long: the motion at the aft perpendicular 0.321 - 0.323
    // whatever the undamped length before the zones (0.3 - 1.5 L); with x 0.65 of it 0.304 - 0.342
    double stretch = 1.0;
    if(o.tank > 0.0 && beach)
    {
        const double kt = 2.0*M_PI/o.tank, b0 = o.beach_width*2.0*M_PI/kmin;
        const int nk = 4000;
        for(int p = 0; p*kt < kmax; ++p)
        {
            // steady frame, x forward: (w_e + kx U)^2 = g k tanh(k h) for waves exp(i w_e t - i kx x)
            auto D = [&](double kx)
            {
                const double k = std::hypot(kx, p*kt), w = we1 + kx*U;
                return w*w - g*k*(fd ? std::tanh(k*hd) : 1.0);
            };
            std::vector<std::pair<double, double>> r;      // kx, the group velocity relative to the ship
            const double km = 1.2*kmax, e = 1.0e-5*km;
            double k0 = -km, d0 = D(k0);
            for(int i = 1; i <= nk; ++i)
            {
                const double k1 = -km + 2.0*km*i/nk, d1 = D(k1);
                if(d0*d1 < 0.0)
                {
                    const double kx = k0 - d0*(k1 - k0)/(d1 - d0), w = we1 + kx*U;
                    if(std::fabs(w) > 1.0e-6*we1) r.push_back({kx, -(D(kx + e) - D(kx - e))/(2.0*e)/(2.0*w)});
                }
                k0 = k1; d0 = d1;
            }
            for(const auto &a : r)
                for(const auto &b : r)
                    if(a.second > 0.0 && b.second < 0.0)
                    {
                        const double v = std::max(std::min(a.second, -b.second), 1.0e-6*std::sqrt(g/kmin));
                        const double len = 4.0*M_PI/std::max(std::fabs(a.first - b.first), 1.0e-6*kmin);
                        stretch = std::max(stretch, len*std::cbrt(o.beach_strength*b0*we1/(3.0*v))/b0);
                    }
        }
        if(o.verbose && stretch > 1.05)
            std::printf("seakeeping (Rankine): tank: slow waves along it, damping zones %.3g times as wide%s\n", std::min(stretch, 8.0),
                        stretch > 8.0 ? " (close to a transverse resonance: they would need more, beach_width)" : "");
        stretch = std::min(stretch, 8.0);
    }
    const double bw = beach ? stretch*o.beach_width*2.0*M_PI/kmin : 0.0;   // width of the damping zones
    if(beach && o.verbose && o.tank <= 0.0)
    {
        // zones too narrow. Wigley hull at 0 and 0.6 m/s in 0.25 m and in deep water, zones of 0.25 - 1.0 against 1.5 (README.md):
        // at a return of 0.15 and more A, B and the added resistance are off by up to 20 %, below 0.08 mostly by less than 5 %
        const double rz = damping_zone_return(we1, hd, g, bw, o.beach_strength);
        if(rz > 0.1)
        {
            double b = o.beach_width;
            while(b < 3.0 && damping_zone_return(we1, hd, g, b*2.0*M_PI/kmin, o.beach_strength) > 0.05) b = 0.05*std::floor(b/0.05 + 1.5);
            std::printf("seakeeping (Rankine): warning: damping zones %.3g m wide (beach_width %.3g) return about %.0f %% of a side wave: "
                        "A, B and the added resistance may be off (panel/README.md); beach_width %.2f returns 5 %%\n", bw, o.beach_width, 100.0*rz, b);
        }
    }

    // --- the free-surface grid (Dawson's): k = j nx + i, i = 0 upstream; normals -e_z
    // grid nodes at the stem and the stern (the hull's length a whole number of cells): otherwise the panel across the
    // stem changes shape from one frequency to the next, and with it the bow's share of the added resistance (KCS: the
    // near field jumped by 50 % between lambda/L 1.32 and 1.33 as one cell came or went)
    const double dxt = std::min(2.0*M_PI/kmax/o.fs_per_wave, o.fs_dx_max*L);
    const int nhl = std::max(4, (int)std::ceil((wl.xb - wl.xs)/dxt));
    const double dx = (wl.xb - wl.xs)/nhl;
    const int nup = std::max(1, (int)std::ceil(((beach ? std::max(o.fs_up, o.fs_down) : o.fs_up)*L + bw)/dx - 1e-9));
    const int ndn = std::max(1, (int)std::ceil((o.fs_down*L + bw)/dx - 1e-9));
    double x0 = wl.xb + nup*dx, x1 = wl.xs - ndn*dx;
    int nx = nup + nhl + ndn;
    // ships: columns at the stem and the stern of every ship (the reason as above). Between two of these points next
    // to each other a whole number of cells, none longer than dx; points within 1e-3 L of each other are one (the
    // ends of a waterline are extrapolated from its panels: two hulls of one length differ by 1e-5 L)
    std::vector<double> xn;
    if(whole)
    {
        std::vector<double> key;
        for(const hull_waterline &w : wls) {key.push_back(w.xb); key.push_back(w.xs);}
        std::sort(key.begin(), key.end(), std::greater<double>());
        std::vector<double> kp = {key[0]};
        for(size_t a = 1; a < key.size(); ++a) if(kp.back() - key[a] > 1e-3*L) kp.push_back(key[a]);
        x0 = kp[0] + nup*dx;
        for(int i = 0; i < nup; ++i) xn.push_back(x0 - i*dx);
        for(size_t a = 0; a + 1 < kp.size(); ++a)
        {
            const int n = std::max(1, (int)std::ceil((kp[a] - kp[a + 1])/dx - 1e-9));
            const double d = (kp[a] - kp[a + 1])/n;
            // (one ship: the half grid's numbers x0 - i dx, the check against it to rounding)
            for(int i = 0; i < n; ++i) xn.push_back(a == 0 && d == dx ? x0 - (nup + i)*dx : kp[a] - d*i);
        }
        for(int i = 0; i <= ndn; ++i) xn.push_back(kp.back() - i*dx);
        nx = (int)xn.size() - 1;
        x1 = xn[nx];
    }
    // upwind: the width at least fs_wave of the longest wave (the k2 wave): on a narrower grid the radiation of low
    // frequencies is wrong (single hull, L 2.5 m, Fn 0.3, we 3 rad/s: B33 151 on 0.6 L against 361 from 1.5 L on)
    // finite depth: up to three times as many, by 2 k h/sinh(2 k h) of the longest wave: the long waves of shallow water leave
    // sideways faster and come back from a near edge (Wigley hull L 3 m, 1.085 m/s, depth 0.25 m, lambda/L 1.25: B33 406 on 0.48
    // lengths, 454 on 0.8, 443 on 1.1; with damping zones 442)
    const double kh2 = fd ? 2.0*kmin*hd : 0.0, shallow = fd ? 1.0 + 2.0*(kh2 < 40.0 ? kh2/std::sinh(kh2) : 0.0) : 1.0;
    const double Wwave = beach || o.tank > 0.0 ? 0.0 : shallow*o.fs_wave*2.0*M_PI/kmin;
    if(o.verbose && Wwave > o.fs_width*L)
        std::printf("seakeeping (Rankine): free-surface grid widened from %.3g L to %.3g L (fs_wave %.3g of the longest wave, %.4g m)\n",
                    o.fs_width, Wwave/L, shallow*o.fs_wave, 2.0*M_PI/kmin);
    // (tank: to the wall, no damping zone there)
    const double Wd = o.tank > 0.0 ? 0.5*o.tank : std::max(o.fs_width*L, Wwave) + bw;
    // (tank: the rows at the wall fine enough for the longest open-water wave, which comes back from there)
    const double q = o.tank > 0.0 ? 1.0 + std::max(0.0, std::min(o.fs_growth - 1.0, (2.0*M_PI/kmin/o.fs_per_wave - dx)/Wd)) : std::max(o.fs_growth, 1.0);
    const int ny = q > 1.0 + 1e-12 ? std::max(2, (int)std::ceil(std::log(1.0 + (q - 1.0)*Wd/dx)/std::log(q)))
                                   : std::max(2, (int)std::ceil(Wd/dx));
    std::vector<double> eta(ny + 1);
    for(int j = 0; j <= ny; ++j)
        eta[j] = q > 1.0 + 1e-12 ? (std::pow(q, j) - 1.0)/(std::pow(q, ny) - 1.0) : (double)j/ny;
    // pair: a second block of lines between the centre plane y = 0 and the inner side of ship A, after the outer ones
    const int nyi = pair ? std::max(3, (int)std::ceil(yc/dx - 1e-9)) : 0;
    int nyt = ny + nyi;
    std::vector<panel> fs;
    if(whole)
    {
        // ships: the lines above the first ship (as the half grid's, outwards), between the ships (twice the rows of
        // the pair's half gap, evenly) and below the last (outwards)
        panel_mesh pm;
        pm.cut_warped = false;
        auto quad = [&](std::vector<Vec3> v)
        {
            const size_t before = pm.p.size();
            pm.add(v, 0);
            if(pm.p.size() != before + 1) throw std::runtime_error("seakeeping (Rankine): degenerate free-surface panel");
            if(pm.p.back().n(2) > 0.0)
            {
                pm.p.pop_back();
                std::reverse(v.begin(), v.end());
                pm.add(v, 0);
            }
        };
        auto outer = [&](int b, double sg, int i, int j)
        {
            const double x = xn[i], yw = wls[b].half_breadth(x);
            return Vec3(x, o.ships[b].ref(1) + sg*(yw + (Wd - yw)*eta[j]), 0.0);
        };
        nyt = 0;
        for(int j = 0; j < ny; ++j, ++nyt)
            for(int i = 0; i < nx; ++i) quad({outer(0, 1.0, i, j), outer(0, 1.0, i + 1, j), outer(0, 1.0, i + 1, j + 1), outer(0, 1.0, i, j + 1)});
        for(int b = 1; b < nsh; ++b)
        {
            const double ya = o.ships[b - 1].ref(1), yb = o.ships[b].ref(1);
            const int ng = 2*std::max(3, (int)std::ceil(0.5*(ya - yb)/dx - 1e-9));
            auto gap = [&](int i, int j)
            {
                const double x = xn[i], yl = yb + wls[b].half_breadth(x), yu = ya - wls[b - 1].half_breadth(x);
                if(!(yu - yl > 1e-6*L)) throw std::runtime_error("seakeeping (Rankine): ships: the waterlines touch or overlap");
                return Vec3(x, yl + (yu - yl)*(double)j/ng, 0.0);
            };
            for(int j = 0; j < ng; ++j, ++nyt)
                for(int i = 0; i < nx; ++i) quad({gap(i, j), gap(i + 1, j), gap(i + 1, j + 1), gap(i, j + 1)});
        }
        for(int j = 0; j < ny; ++j, ++nyt)
            for(int i = 0; i < nx; ++i)
                quad({outer(nsh - 1, -1.0, i, j), outer(nsh - 1, -1.0, i + 1, j), outer(nsh - 1, -1.0, i + 1, j + 1), outer(nsh - 1, -1.0, i, j + 1)});
        fs = pm.p;
    }
    else
    {
        panel_mesh pm;
        pm.cut_warped = false;
        // steady_surface: the nodes on zeta_s, the first line on the hull's moved waterline
        auto node = [&](int i, int j)
        {
            const double x = x0 - i*dx, yw = wl.half_breadth(x) + (o.steady_surface ? wl_shift(x) : 0.0);
            if(j > ny) return Vec3(x, (yc - yw)*(double)(j - ny - 1)/nyi, 0.0);
            const double y = yc + yw + (Wd - yw)*eta[j];
            return Vec3(x, y, o.steady_surface ? ss_zeta(x, j == 0 ? wl.half_breadth(x) : y) : 0.0);
        };
        for(int j = 0; j < nyt; ++j)
            for(int i = 0; i < nx; ++i)
            {
                const int ja = j < ny ? j : j + 1;      // the inner block's node rows: ny + 1 .. ny + 1 + nyi
                std::vector<Vec3> v = {node(i, ja), node(i + 1, ja), node(i + 1, ja + 1), node(i, ja + 1)};
                const size_t before = pm.p.size();
                pm.add(v, 0);
                if(pm.p.size() != before + 1) throw std::runtime_error("seakeeping (Rankine): degenerate free-surface panel");
                if(pm.p.back().n(2) > 0.0)
                {
                    pm.p.pop_back();
                    std::reverse(v.begin(), v.end());
                    pm.add(v, 0);
                }
            }
        fs = pm.p;
    }
    const int nF = (int)fs.size();     // (the member: the last frequency's, for n_fs())
#pragma omp critical(coral_rankine_nf)
    this->nF = nF;
    const int N = nH + nF;

    // the steady flow at the free-surface points: W, |W|, its direction; W . grad W along the grid lines
    std::vector<Vec3> Wf(nF), WgW(nF, Vec3::Zero());
    std::vector<double> Pl(nF);
    for(int k = 0; k < nF; ++k)
    {
        Vec3 v = o.double_body ? Vec3(U*base_flow(fs_steady(fs[k].c), fs[k].c(0))) : Vec3(-U, 0.0, 0.0);
        v(2) = 0.0;
        Wf[k] = v;
        Pl[k] = v.norm();
        if(!beach && Pl[k] < 1.0e-6*U) throw std::runtime_error("seakeeping (Rankine): stagnation point on the free-surface grid");
    }
    // fs_phizz: -Phi_zz = div_h W at the free-surface points (about the double body; -W_z(x, y, h)/h, W_z odd in z)
    std::vector<double> af(nF, 0.0);
    // steady_surface: at the points on zeta_s the steady velocity W = grad Phi, G = (W . grad) W and the coefficient
    // -(dq/dz)/g* of D phi (rankine_options::steady_surface); the double body by central differences (step h a tenth of
    // the panel), the steady wave from Dawson's surface field
    if(o.steady_surface)
    {
        double gmin = g, amax = 0.0;
#pragma omp parallel for schedule(dynamic, 16) reduction(min:gmin) reduction(max:amax)
        for(int k = 0; k < nF; ++k)
        {
            const Vec3 c = fs[k].c;
            const double h = 0.1*fs[k].size;
            auto V = [&](const Vec3 &x) {return Vec3(U*base_flow(db_velocity(x, -1), x(0)));};
            const Vec3 e[3] = {Vec3(h, 0.0, 0.0), Vec3(0.0, h, 0.0), Vec3(0.0, 0.0, h)};
            const Vec3 v0 = V(c);
            Mat3 H, Hp, Hm;
            for(int i = 0; i < 3; ++i)
            {
                H.row(i) = ((V(c + e[i]) - V(c - e[i]))/(2.0*h)).transpose();
                if(i < 2)
                {
                    Hp.row(i) = ((V(c + e[2] + e[i]) - V(c + e[2] - e[i]))/(2.0*h)).transpose();
                    Hm.row(i) = ((V(c - e[2] + e[i]) - V(c - e[2] - e[i]))/(2.0*h)).transpose();
                }
                else
                {
                    Hp.row(i) = ((V(c + 2.0*e[2]) - v0)/(2.0*h)).transpose();
                    Hm.row(i) = ((v0 - V(c - 2.0*e[2]))/(2.0*h)).transpose();
                }
            }
            H = 0.5*(H + H.transpose()).eval();
            Mat3 Tz = (Hp - Hm)/(2.0*h);
            Tz = 0.5*(Tz + Tz.transpose()).eval();
            // the steady wave (on z = 0; faded as zeta_s)
            double zw = 0.0, hw[6] = {0.0}, tw[6] = {0.0};
            Vec3 vw = Vec3::Zero();
            if(sw) sw->surface_at(c(0), c(1), zw, vw, hw, tw);
            const double sf = o.ss_scale*db_share(c(0));
            const int ix[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
            for(int d = 0; d < 6; ++d)
            {
                const int a = ix[d][0], b = ix[d][1];
                H(a, b) += sf*hw[d]; Tz(a, b) += sf*tw[d];
                if(a != b) {H(b, a) += sf*hw[d]; Tz(b, a) += sf*tw[d];}
            }
            const Vec3 W = v0 + sf*vw;
            const Vec3 G = H*W;
            const double gs = g + G(2);
            const double dq = 2.0*G.dot(H.col(2)) + W.dot(Tz*W) + g*H(2, 2);
            Wf[k] = W;
            Pl[k] = W.norm();
            WgW[k] = G;
            af[k] = -dq/gs;
            gmin = std::min(gmin, gs);
            amax = std::max(amax, std::fabs(af[k])/we1);
        }
        if(!(gmin > 0.1*g)) throw std::runtime_error("seakeeping (Rankine): steady_surface: g + d/dz |grad Phi|^2/2 near zero on the grid");
        if(o.verbose)
            std::printf("seakeeping (Rankine): steady_surface: g* down to %.3g g, |dq/dz|/(g* w_e) up to %.3g\n", gmin/g, amax);
    }
    if(o.fs_phizz && o.double_body && !o.steady_surface)
#pragma omp parallel for schedule(dynamic, 64)
        for(int k = 0; k < nF; ++k)
        {
            const double h = 1.0e-3*fs[k].size;
            const Vec3 x = fs[k].c + Vec3(0.0, 0.0, h);
            af[k] = -U*base_flow(db_velocity(x, -1), x(0))(2)/h;
        }
    // the damping nu = strength w_e r^2, r from 0 to 1 across the zones (upstream, downstream, outer side). tank: wider zones
    // are weaker by as much: the fast waves lose what they lose in open water
    std::vector<double> nu(nF, 0.0);
    if(beach)
        for(int k = 0; k < nF; ++k)
        {
            const Vec3 &c = fs[k].c;
            double r = std::max({(c(0) - (x0 - bw))/bw, ((x1 + bw) - c(0))/bw, 0.0});
            if(!(o.tank > 0.0)) r = std::max(r, (c(1) - ((whole ? o.ships[0].ref(1) : yc) + Wd - bw))/bw);
            if(whole) r = std::max(r, ((o.ships[nsh - 1].ref(1) - Wd + bw) - c(1))/bw);
            nu[k] = o.beach_strength/stretch*we1*std::min(r, 1.0)*std::min(r, 1.0);
        }
    // grid lines: arc length, the weights of d/dl: upwind fs_points-point (ghost points upstream: no disturbance) or, with the
    // damping zones, central 3-point (one-sided at the ends). With fs_cross upwind there too: the central difference carries
    // waves of two to three panels without damping, and along a stream that crosses the rows it is not quite neutral: they grow
    std::vector<fs_weights> fdw(nF);
    for(int j = 0; j < nyt; ++j)
    {
        std::vector<double> s(nx, 0.0);
        for(int i = 1; i < nx; ++i) s[i] = s[i-1] + (fs[j*nx + i].c - fs[j*nx + i - 1].c).norm();
        const double ds0 = s[1] - s[0];
        for(int i = 0; i < nx; ++i)
        {
            const int k = j*nx + i;
            if(beach && !o.fs_cross)
            {
                const int ia = i == 0 ? 1 : (i == nx - 1 ? i - 1 : i - 1), ib = i == 0 ? 2 : (i == nx - 1 ? i - 2 : i + 1);
                double t[3] = {s[i], s[ia], s[ib]}, w[3];
                fd_weights(t, 3, w);
                fdw[k] = {{k, w[0]}, {j*nx + ia, w[1]}, {j*nx + ib, w[2]}};
            }
            else
            {
                double t[4], w[4];
                for(int m = 0; m < o.fs_points; ++m) t[m] = i - m >= 0 ? s[i - m] : (i - m)*ds0;
                fd_weights(t, o.fs_points, w);
                for(int m = 0; m < o.fs_points; ++m)
                    if(i - m >= 0) fdw[k].push_back({k - m, w[m]});
            }
            // W . grad W by the central difference along the line (one-sided at the ends; steady_surface: above)
            const int a = std::max(0, i - 1), c = std::min(nx - 1, i + 1);
            if(o.double_body && c > a && !o.steady_surface) WgW[k] = Pl[k]*(Wf[j*nx + c] - Wf[j*nx + a])/(s[c] - s[a]);
        }
    }

    // fs_cross: the differences along the stream (rankine_options::fs_cross), as weights of the derivative along a unit vector
    std::vector<fs_weights> cdw, cdx;     // central, along W and along -x (the Kochin data)
    if(o.fs_cross)
    {
        std::vector<Vec3> fc(nF);
        for(int k = 0; k < nF; ++k) fc[k] = fs[k].c;
        const int nline = fs_stream_weights(fc, nx, Wf, o.fs_points, fdw);
        const stream_lines sl{fc, nx, nyt};
        cdw = fdw;
        cdx.resize(nF);
        for(int k = 0; k < nF; ++k)
        {
            cdx[k] = sl.central(k, Vec3(-1.0, 0.0, 0.0));
            if(Pl[k] > 1.0e-9*U && Wf[k](0) < 0.0) cdw[k] = sl.central(k, Wf[k]/Pl[k]);
        }
        if(o.double_body)
            for(int k = 0; k < nF; ++k)
            {
                WgW[k].setZero();
                for(const auto &e : cdw[k]) WgW[k] += Pl[k]*e.second*Wf[e.first];
            }
        if(o.verbose) std::printf("seakeeping (Rankine): fs_cross: differences along the stream, %d of %d points along the grid line\n", nline, nF);
    }

    // --- the control surface (rankine_options::control): vertical lines under free-surface centroids, per box the lines
    // with their outward normal times the horizontal length they stand for (the polygon through the centroids, half of
    // each edge to its ends; an open path is closed to y = 0 at both ends, its mirror image the other half)
    struct cbox {std::vector<int> k; std::vector<double> nx, ny;};
    std::vector<cbox> cbx;             // one ship: [0] the half box about it; pair: [0] the box about ship A, [1] the gap's half
    std::vector<int> cidx(nF, -1), cpt;
    std::vector<double> cz, cw;        // depths below z = 0 and their weights (3-point Gauss on intervals doubling from dx)
    if(o.control > 0.0)
    {
        double ywm = 0.0;
        for(int i = 0; i <= nx; ++i) ywm = std::max(ywm, wl.half_breadth(x0 - i*dx));
        const double cl = o.control*L;
        const int mc = std::max(0, (int)std::ceil(cl/dx - 0.5 - 1e-9));
        const int ia = nup - 1 - mc, ib = nup + nhl + mc;
        if(ia < 0 || ib >= nx) throw std::runtime_error("seakeeping (Rankine): control: the free-surface grid ends before the control surface (fs_up, fs_down)");
        int jo = -1;
        for(int j = 0; j < ny && jo < 0; ++j) if((Wd - ywm)*0.5*(eta[j] + eta[j + 1]) >= cl) jo = j;
        if(jo < 0) throw std::runtime_error("seakeeping (Rankine): control: the free-surface grid ends before the control surface (fs_width)");
        auto make = [&](const std::vector<int> &ks, bool closed)
        {
            cbox b;
            const int n = (int)ks.size();
            b.k = ks; b.nx.assign(n, 0.0); b.ny.assign(n, 0.0);
            for(int m = 0; m < (closed ? n : n - 1); ++m)
            {
                const int a = m, c = (m + 1)%n;
                const Vec3 e = fs[ks[c]].c - fs[ks[a]].c;
                b.nx[a] += 0.5*e(1); b.ny[a] -= 0.5*e(0);
                b.nx[c] += 0.5*e(1); b.ny[c] -= 0.5*e(0);
            }
            if(!closed) {b.nx[0] += fs[ks[0]].c(1); b.nx[n - 1] -= fs[ks[n - 1]].c(1);}
            return b;
        };
        std::vector<int> ks;
        if(!pair)
        {
            for(int j = 0; j <= jo; ++j) ks.push_back(j*nx + ia);
            for(int i = ia + 1; i <= ib; ++i) ks.push_back(jo*nx + i);
            for(int j = jo - 1; j >= 0; --j) ks.push_back(j*nx + ib);
            cbx.push_back(make(ks, false));
        }
        else
        {
            // the inner side at the same distance from the waterline, at most half way to the centre plane
            const double cli = std::min(cl, 0.5*(yc - ywm));
            int ji = 0;
            for(int j = 0; j < nyi; ++j) if((yc - ywm)*(1.0 - (j + 0.5)/nyi) >= cli) ji = j;
            for(int j = ji; j < nyi; ++j) ks.push_back((ny + j)*nx + ia);
            for(int j = 0; j <= jo; ++j) ks.push_back(j*nx + ia);
            for(int i = ia + 1; i <= ib; ++i) ks.push_back(jo*nx + i);
            for(int j = jo - 1; j >= 0; --j) ks.push_back(j*nx + ib);
            for(int j = nyi - 1; j >= ji; --j) ks.push_back((ny + j)*nx + ib);
            for(int i = ib - 1; i > ia; --i) ks.push_back((ny + ji)*nx + i);
            cbx.push_back(make(ks, true));
            ks.clear();
            for(int j = 0; j <= ji; ++j) ks.push_back((ny + j)*nx + ia);
            for(int i = ia + 1; i <= ib; ++i) ks.push_back((ny + ji)*nx + i);
            for(int j = ji - 1; j >= 0; --j) ks.push_back((ny + j)*nx + ib);
            cbx.push_back(make(ks, false));
        }
        for(const cbox &b : cbx)
            for(int k : b.k) if(cidx[k] < 0) {cidx[k] = (int)cpt.size(); cpt.push_back(k);}
        double k0m = 1e300;
        for(double w : so.w0) k0m = std::min(k0m, wn(w));
        const double Dw = o.control_depth/std::min(kmin, k0m), D = fd ? std::min(Dw, hd) : Dw, gn[3] = {-std::sqrt(0.6), 0.0, std::sqrt(0.6)}, gw[3] = {5.0/9.0, 8.0/9.0, 5.0/9.0};
        for(double a = 0.0, h = dx; a < (fd ? D*(1.0 - 1e-9) : D); a += h, h = a)
        {
            if(fd) h = std::min(h, D - a);         // down to the bed, no further
            for(int q = 0; q < 3; ++q) {cz.push_back(a + 0.5*h*(1.0 + gn[q])); cw.push_back(0.5*h*gw[q]);}
        }
        if(o.verbose)
        {
            double dw = 0.0;
            for(int k : cpt) dw = std::max(dw, (Wf[k] - Vec3(-U, 0.0, 0.0)).norm());
            std::printf("seakeeping (Rankine): control surface: %d lines x %d depths (to %.3g m), columns %d and %d, row %d; the steady "
                        "flow on it within %.3g of U of the uniform stream\n", (int)cpt.size(), (int)cz.size() + 1, cz.back(), ia, ib, jo,
                        U > 0.0 ? dw/U : 0.0);
        }
    }
    const int nCZ = (int)cz.size() + 1, nCP = (int)cpt.size()*nCZ;

    // --- the hull: generalised normals, m-terms (full, both mirror halves have the mirrored values)
    std::vector<VecX> nj, mj;
    hull_modes(U, nj, mj);
    const std::vector<int> &sgn = par;             // the parity of each mode about y = 0
    // waterline edges of the half hull (the line integral of the Kochin function), mirrored panels
    std::vector<int> wl_p;
    std::vector<Vec3> wl_a, wl_b;          // the edge's ends (z = 0)
    std::vector<double> wl_w;              // n_x/|n_h| dl
    // (steady_surface: the edges found on the hull at rest, their ends where the waterline moved to, at z = 0)
    for(int i = 0; i < nH; ++i)
    {
        const panel &h = hull[i];
        for(int k = 0; k < h.nv; ++k)
        {
            const Vec3 &a = h.v[k], &c = h.v[(k + 1)%h.nv];
            const double nh = std::hypot(h.n(0), h.n(1));
            if(wl_edge(i, k) && nh > 0.0)
            {
                wl_p.push_back(i);
                wl_a.push_back(Vec3(a(0), a(1), 0.0));
                wl_b.push_back(Vec3(c(0), c(1), 0.0));
                wl_w.push_back(h.n(0)/nh*(c - a).norm());
            }
        }
    }
    const int nW = (int)wl_p.size();
    // --- the Kochin function next to flat waterline panels (rankine_options::kochin_strip): the free-surface panels along
    // the waterline edges of hull panels with |n_h| < wl_min_nh (kochin_strip_all: of all of them); the edges between them
    // and the other free-surface panels with n_x dl (n out of the strip); per waterline edge the parts (of 0 .. 1) that keep the line integral
    struct kedge {Vec3 a, b; int p1, p2; double w;};      // p1 (in the strip), p2: indices in ks_pt
    std::vector<int> ks_k, ks_pt;                         // the strip's panels; the panels whose phi, phi_x, phi_z count (the strip's first)
    std::vector<kedge> ks_e;
    std::vector<std::vector<std::pair<double, double>>> wl_keep(nW, {{0.0, 1.0}});
    if(o.kochin_strip && U > 0.0 && nW > 0)
    {
        // the grid's edges: shared by two panels or on its boundary
        struct fedge {int k[2] = {-1, -1}; Vec3 a, b;};
        std::map<std::tuple<long long, long long, long long, long long>, fedge> em;
        const double qd = 1.0e-6*dx;
        for(int k = 0; k < nF; ++k)
            for(int u = 0; u < fs[k].nv; ++u)
            {
                const Vec3 &a = fs[k].v[u], &b = fs[k].v[(u + 1)%fs[k].nv];
                std::pair<long long, long long> ka(std::llround(a(0)/qd), std::llround(a(1)/qd)), kb(std::llround(b(0)/qd), std::llround(b(1)/qd));
                if(kb < ka) std::swap(ka, kb);
                fedge &e = em[std::make_tuple(ka.first, ka.second, kb.first, kb.second)];
                e.a = a; e.b = b;
                e.k[e.k[0] < 0 ? 0 : 1] = k;
            }
        std::vector<fedge> bd;
        for(const auto &e : em) if(e.second.k[1] < 0) bd.push_back(e.second);
        // the boundary edge nearest to a point, no further than dx
        auto nearest = [&](const Vec3 &x)
        {
            int best = -1;
            double dm = dx;
            for(size_t i = 0; i < bd.size(); ++i)
            {
                const Vec3 d = bd[i].b - bd[i].a;
                const double t = std::min(1.0, std::max(0.0, (x - bd[i].a).dot(d)/d.squaredNorm()));
                const double r = std::hypot(x(0) - bd[i].a(0) - t*d(0), x(1) - bd[i].a(1) - t*d(1));
                if(r < dm) {dm = r; best = (int)i;}
            }
            return best;
        };
        // the strip: the panels whose boundary edge lies (its middle) along a flat panel's waterline edge
        std::vector<char> in(nF, 0);
        for(const fedge &b : bd)
        {
            const Vec3 x = 0.5*(b.a + b.b);
            int best = -1;
            double dm = dx;
            for(int e = 0; e < nW; ++e)
            {
                const Vec3 d = wl_b[e] - wl_a[e];
                const double t = std::min(1.0, std::max(0.0, (x - wl_a[e]).dot(d)/d.squaredNorm()));
                const double r = (x - wl_a[e] - t*d).norm();
                if(r < dm) {dm = r; best = e;}
            }
            if(best >= 0 && (o.kochin_strip_all || std::hypot(hull[wl_p[best]].n(0), hull[wl_p[best]].n(1)) < o.wl_min_nh)) in[b.k[0]] = 1;
        }
        for(int k = 0; k < nF; ++k) if(in[k]) ks_k.push_back(k);
        if(!ks_k.empty())
        {
            int nrep = 0;
            for(int e = 0; e < nW; ++e)
            {
                // cut where the strip's boundary edges end
                const Vec3 d = wl_b[e] - wl_a[e];
                std::vector<double> ts = {0.0, 1.0};
                for(const fedge &b : bd)
                    if(in[b.k[0]])
                        for(const Vec3 *x : {&b.a, &b.b})
                        {
                            const double t = (*x - wl_a[e]).dot(d)/d.squaredNorm();
                            if(t > 1.0e-6 && t < 1.0 - 1.0e-6 && (*x - wl_a[e] - t*d).norm() < dx) ts.push_back(t);
                        }
                std::sort(ts.begin(), ts.end());
                wl_keep[e].clear();
                for(size_t i = 0; i + 1 < ts.size(); ++i)
                {
                    if(ts[i + 1] - ts[i] < 1.0e-6) continue;
                    const int b = nearest(Vec3(wl_a[e] + 0.5*(ts[i] + ts[i + 1])*d));
                    if(b < 0 || !in[bd[b].k[0]]) wl_keep[e].push_back({ts[i], ts[i + 1]});
                }
                if(wl_keep[e].empty()) ++nrep;
            }
            std::vector<int> idx(nF, -1);
            for(int k : ks_k) {idx[k] = (int)ks_pt.size(); ks_pt.push_back(k);}
            for(const auto &e : em)
            {
                const fedge &f = e.second;
                if(f.k[1] < 0 || in[f.k[0]] == in[f.k[1]]) continue;
                const int k1 = in[f.k[0]] ? f.k[0] : f.k[1], k2 = in[f.k[0]] ? f.k[1] : f.k[0];
                if(idx[k2] < 0) {idx[k2] = (int)ks_pt.size(); ks_pt.push_back(k2);}
                const Vec3 d = f.b - f.a, mid = 0.5*(f.a + f.b) - fs[k1].c;
                ks_e.push_back({f.a, f.b, idx[k1], idx[k2], d(1)*mid(0) - d(0)*mid(1) < 0.0 ? -d(1) : d(1)});
            }
            if(o.verbose)
                std::printf("seakeeping (Rankine): Kochin function: %d of %d waterline edges (%s%.3g) replaced by %d "
                            "free-surface panels with %d edges\n", nrep, nW, o.kochin_strip_all ? "all panels, |n_h| <= " : "panels with |n_h| < ",
                            o.kochin_strip_all ? 1.0 : o.wl_min_nh, (int)ks_k.size(), (int)ks_e.size());
        }
    }
    const int nKS = (int)ks_k.size(), nKP = (int)ks_pt.size();
    // (steady_surface: the far field on the hull at rest and the free-surface panels on z = 0; above z = 0 the Kochin
    // function's exp(kappa z) grows without bound with the wave number)
    // (ss_freeboard: the cut hull, a panel reaching above z = 0 lowered until its top is on it)
    std::vector<panel> hullK = hull0.empty() || !wl_mask.empty() ? hull : hull0, fsK = fs;
    if(!wl_mask.empty())
        for(panel &q : hullK)
        {
            double zt = 0.0;
            for(int k = 0; k < q.nv; ++k) zt = std::max(zt, q.v[k](2));
            for(int k = 0; k < q.nv; ++k) q.v[k](2) -= zt;
            q.c(2) -= zt;
        }
    if(o.steady_surface)
        for(panel &q : fsK)
        {
            std::vector<Vec3> v;
            for(int i = 0; i < q.nv; ++i) v.push_back(Vec3(q.v[i](0), q.v[i](1), 0.0));
            panel_mesh pm;
            pm.cut_warped = false;
            pm.add(v, q.body);
            if(pm.p.size() == 1) q = pm.p[0];
        }
    std::vector<panel> hullm(nH), fsm(nF);
    for(int i = 0; i < nH; ++i) hullm[i] = mirrored(hullK[i]);
    for(int k = 0; k < nF; ++k) fsm[k] = mirrored(fsK[k]);
    // per frequency and parity: the columns (modes, -1 diffraction) and phi, dphi/dn on the hull, the forcing q of the
    // Neumann-Kelvin condition on the free surface, phi and phi_x at the waterline; phi, phi_x, phi_z at the points of
    // kochin_strip
    struct kdata {std::vector<int> col; Eigen::MatrixXcd ph, pn, q, pw, pwx, kf, kx, kz;};
    std::vector<std::vector<kdata>> kd(so.w0.size());

    // restoring, mass
    // (generalized modes: the structure's modal mass, stiffness Ks and damping Bs)
    MatX C = MatX::Zero(ND, ND), Mm = MatX::Zero(ND, ND), Ks = MatX::Zero(ND, ND), Bs = MatX::Zero(ND, ND);
    double mass = so.mass;
    if(whole)
        for(int b = 0; b < nsh; ++b)
        {
            const panel_hydrostatics hs = mesh.hydrostatics(b);
            const rankine_options::ship &sp = o.ships[b];
            const Vec3 &r = sp.ref;
            const double rg = rho*g, A = hs.awp, V = hs.volume, mb = sp.mass > 0.0 ? sp.mass : rho*V;
            const double sx = hs.sx - r(0)*A, sy = hs.sy - r(1)*A;
            const double sxx = hs.sxx - 2.0*r(0)*hs.sx + r(0)*r(0)*A, syy = hs.syy - 2.0*r(1)*hs.sy + r(1)*r(1)*A;
            const double sxy = hs.sxy - r(0)*hs.sy - r(1)*hs.sx + r(0)*r(1)*A;
            Eigen::Matrix<double, 6, 6> Cb = Eigen::Matrix<double, 6, 6>::Zero(), Mb = Cb;
            Cb(2,2) = rg*A;
            Cb(2,3) = Cb(3,2) = rg*sy;
            Cb(2,4) = Cb(4,2) = -rg*sx;
            Cb(3,3) = rg*(syy + V*(hs.cob(2) - r(2)));
            Cb(4,4) = rg*(sxx + V*(hs.cob(2) - r(2)));
            Cb(3,4) = Cb(4,3) = -rg*sxy;
            Cb(3,5) = -rg*V*(hs.cob(0) - r(0));
            Cb(4,5) = -rg*V*(hs.cob(1) - r(1));
            const Vec3 rc = sp.cog - r;
            Mat3 rx; rx << 0, -rc(2), rc(1), rc(2), 0, -rc(0), -rc(1), rc(0), 0;
            Mb.block<3,3>(0, 0) = mb*Mat3::Identity();
            Mb.block<3,3>(0, 3) = -mb*rx;
            Mb.block<3,3>(3, 0) = mb*rx;
            Mb.block<3,3>(3, 3) = sp.inertia - mb*rx*rx;
            Cb(3, 3) += -mb*g*rc(2); Cb(4, 4) += -mb*g*rc(2);
            Cb(3, 5) += mb*g*rc(0); Cb(4, 5) += mb*g*rc(1);
            Cb(2, 2) += o.restoring_add(0); Cb(2, 4) += o.restoring_add(1); Cb(4, 2) += o.restoring_add(2); Cb(4, 4) += o.restoring_add(3);
            C.block<6,6>(6*b, 6*b) = Cb; Mm.block<6,6>(6*b, 6*b) = Mb;
        }
    else
    {
        const panel_hydrostatics hs = mesh.hydrostatics(0);
        const Vec3 &r = o.ref;
        const double rg = rho*g, A = hs.awp, V = hs.volume;
        const double sx = hs.sx - r(0)*A, sy = hs.sy - r(1)*A;
        const double sxx = hs.sxx - 2.0*r(0)*hs.sx + r(0)*r(0)*A, syy = hs.syy - 2.0*r(1)*hs.sy + r(1)*r(1)*A;
        const double sxy = hs.sxy - r(0)*hs.sy - r(1)*hs.sx + r(0)*r(1)*A;
        C(2,2) = rg*A;
        C(2,3) = C(3,2) = rg*sy;
        C(2,4) = C(4,2) = -rg*sx;
        C(3,3) = rg*(syy + V*(hs.cob(2) - r(2)));
        C(4,4) = rg*(sxx + V*(hs.cob(2) - r(2)));
        C(3,4) = C(4,3) = -rg*sxy;
        C(3,5) = -rg*V*(hs.cob(0) - r(0));
        C(4,5) = -rg*V*(hs.cob(1) - r(1));
        if(!(mass > 0.0)) mass = rho*V;
        const Vec3 rc = so.cog - r;
        Mat3 rx; rx << 0, -rc(2), rc(1), rc(2), 0, -rc(0), -rc(1), rc(0), 0;
        Mm.block<3,3>(0, 0) = mass*Mat3::Identity();
        Mm.block<3,3>(0, 3) = -mass*rx;
        Mm.block<3,3>(3, 0) = mass*rx;
        Mm.block<3,3>(3, 3) = so.inertia - mass*rx*rx;
        C(3, 3) += -mass*g*rc(2); C(4, 4) += -mass*g*rc(2);
        C(3, 5) += mass*g*rc(0); C(4, 5) += mass*g*rc(1);
        if(pair) C.topLeftCorner(6, 6) += restoring().topLeftCorner(6, 6);
        else C += restoring();
        if(o.steady_restoring) C += steady_restoring(U);
        C(2, 2) += o.restoring_add(0); C(2, 4) += o.restoring_add(1); C(4, 2) += o.restoring_add(2); C(4, 4) += o.restoring_add(3);
        // pair: the same ship in both parities
        if(pair) {C.block<6,6>(6, 6) = C.block<6,6>(0, 0); Mm.block<6,6>(6, 6) = Mm.block<6,6>(0, 0);}
    }
    std::vector<int> fr = so.free;
    if(pair || whole)
    {
        // the free modes hold for both ships
        for(int d : so.free) if(d < 0 || d >= 6) throw std::runtime_error("seakeeping (Rankine): pair, ships: free modes 0..5 (of every ship)");
        for(int b = 1; b < (whole ? nsh : 2); ++b) for(int d : so.free) fr.push_back(d + 6*b);
    }
    if(fr.empty()) for(int d = 0; d < ND; ++d) fr.push_back(d);
    for(int d : fr) if(d < 0 || d >= ND) throw std::runtime_error("seakeeping (Rankine): a free mode that is not there");
    for(int q = 0; q < nflex; ++q)
    {
        const double two_pi_f = 2.0*3.141592653589793*o.modes[q].frequency;
        Mm(6 + q, 6 + q) = q < (int)so.mode_mass.size() ? so.mode_mass[q] : o.modes[q].mass;
        Ks(6 + q, 6 + q) = q < (int)so.mode_stiffness.size() ? so.mode_stiffness[q] : Mm(6 + q, 6 + q)*two_pi_f*two_pi_f;
        Bs(6 + q, 6 + q) = q < (int)so.mode_damping.size() ? so.mode_damping[q] : 0.0;
        if(std::find(fr.begin(), fr.end(), 6 + q) != fr.end() && !(Mm(6 + q, 6 + q) > 0.0))
            throw std::runtime_error("seakeeping (Rankine): a free generalized mode needs its modal mass");
    }

    const int nw = (int)so.w0.size();
    std::vector<seakeeping_result> res(nw);
    std::vector<Eigen::MatrixXcd> Tw(nw, Eigen::MatrixXcd::Zero(ND, ND));
    std::vector<Eigen::VectorXcd> Xd(nw, Eigen::VectorXcd::Zero(ND));
    bool anti = false;          // a heading off the x axis: the antisymmetric part too
    for(double v : sbv) anti = anti || std::fabs(v) > 1.0e-9;
    anti = anti || pair;        // the pair: both parities always (ship A alone moving is their sum)

    // the incident wave: cosh k0(z + h)/cosh(k0 h) in finite depth, akz its d/dz over its value
    auto phiI = [&](double w0, const Vec3 &x)
    {
        const double k0 = wn(w0);
        const cplx f = -I*g/w0*std::exp(k0*x(2))*std::exp(I*k0*(x(0)*cb + x(1)*sb));
        return fd ? f*((1.0 + std::exp(-2.0*k0*(x(2) + hd)))/(1.0 + std::exp(-2.0*k0*hd))) : f;
    };
    auto akz = [&](double k0, double z) {return fd ? k0*std::tanh(k0*(z + hd)) : k0;};

    // near field: the steady flow at the hull centroids and at c + h n, c + 2 h n
    const bool near = o.near_field, direct = o.direct_pressure;
    std::vector<Vec3> Wh(nH, Vec3(-U, 0.0, 0.0)), Wh1 = Wh, Wh2 = Wh;
    if((near || direct) && o.double_body)
        for(int i = 0; i < nH; ++i)
        {
            const double x = hull[i].c(0);
            Wh[i] = U*base_flow(db_v[i], x); Wh1[i] = U*base_flow(db_v1[i], x); Wh2[i] = U*base_flow(db_v2[i], x);
        }
    // per frequency and parity: phi, W . grad phi, grad phi and grad p1 at the hull centroids per column
    struct ndata {std::vector<int> col; Eigen::MatrixXcd phi, q, v[3], gp[3];};
    std::vector<std::vector<ndata>> nd(so.w0.size());
    // and on the control surface: phi, grad phi per column (point: line*nCZ + depth, depth 0 at z = 0)
    struct cdata {std::vector<int> col; Eigen::MatrixXcd phi, v[3];};
    std::vector<std::vector<cdata>> cdt(so.w0.size());
    // ships: one system without images (p = 0), every mode and the whole incident wave in it
    const double hf = whole ? 1.0 : 0.5, sym2 = whole ? 1.0 : 2.0;
    for(int p = whole ? 0 : 1; p >= (whole ? 0 : (anti ? -1 : 1)); p -= 2)
    {
        // the system for the one frequency (solve() recurses per frequency): the influence of the sources (hull, then free
        // surface) at the hull and free-surface points with the image of parity p, assembled into the complex matrix at once
        const double weq = so.w0[0] - wn(so.w0[0])*U*cbv[0];
        const bool iter = o.solver == 1;
        Eigen::MatrixXcd M;
        Eigen::MatrixXd Sh, Tl, Gx, Gy, Sf, Wx(nW, N);   // Sf: phi on the free surface (fs_phizz, dense)
        Eigen::MatrixXd Gh[3];
        // iterative: the influence as hierarchical matrices, components f4 S, f4 grad S (x, y, z) at the hull and at the
        // free-surface points
        std::unique_ptr<hmatrix> HH, HF;
        if(iter)
        {
            std::vector<Vec3> tH(nH), tF(nF), sc(N);
            std::vector<double> ssz(N);
            for(int i = 0; i < nH; ++i) {tH[i] = hull[i].c; sc[i] = hull[i].c; ssz[i] = hull[i].size;}
            for(int k = 0; k < nF; ++k) {tF[k] = fs[k].c; sc[nH + k] = fs[k].c; ssz[nH + k] = fs[k].size;}
            hmatrix_options ho;
            ho.eps = o.aca_eps;
            ho.eta = o.aca_eta;
            ho.leaf = o.aca_leaf;
            ho.mirror_y = true;
            auto kern = [&](const Vec3 &x, int j, bool self, double *k)
            {
                double s;
                const Vec3 gv = f4*panel_images(j < nH ? hull[j] : fs[j - nH], x, self, p, 0, s, o.depth, o.tank);
                k[0] = f4*s; k[1] = gv(0); k[2] = gv(1); k[3] = gv(2);
            };
            HH = std::make_unique<hmatrix>(tH, sc, ssz, 4, [&](int i, int j, double *k) {kern(hull[i].c, j, i == j, k);}, ho);
            HF = std::make_unique<hmatrix>(tF, sc, ssz, 4, [&](int i, int j, double *k) {kern(fs[i].c, j, nH + i == j, k);}, ho);
        }
        else
        {
        M.resize(N, N);
        Sh.resize(nH, N); Tl.resize(nF, N); Gx.resize(nF, N); Gy.resize(nF, N);
        const bool sf = (o.fs_phizz && o.double_body) || o.steady_surface;
        if(sf) Sf.resize(nF, N);
        if(near || direct) for(int d = 0; d < 3; ++d) Gh[d].resize(nH, N);
        for(int a = 0; a < N; ++a)
        {
            const Vec3 x = a < nH ? hull[a].c : fs[a - nH].c;
            for(int j = 0; j < N; ++j)
            {
                double s;
                const Vec3 gv = f4*panel_images(j < nH ? hull[j] : fs[j - nH], x, a == j, p, 0, s, o.depth, o.tank);
                if(a < nH)
                {
                    Sh(a, j) = f4*s;
                    M(a, j) = hull[a].n.dot(gv);
                    if(near || direct) for(int d = 0; d < 3; ++d) Gh[d](a, j) = gv(d);
                }
                else
                {
                    const int k = a - nH;
                    Tl(k, j) = Pl[k] > 0.0 ? (Wf[k](0)*gv(0) + Wf[k](1)*gv(1) + Wf[k](2)*gv(2))/Pl[k] : 0.0;
                    Gx(k, j) = gv(0);
                    Gy(k, j) = gv(1);
                    if(sf) Sf(k, j) = f4*s;
                    const cplx d = -I*weq + nu[k];
                    M(a, j) = (d*d + af[k]*d)*f4*s + g*gv(2);
                    if(o.fs_dawson || o.steady_surface) M(a, j) += WgW[k](0)*gv(0) + WgW[k](1)*gv(1) + WgW[k](2)*gv(2);
                }
            }
        }
        // the free surface: (D + nu)^2 phi + g phi_z, D = -i w + W . grad: 2 (-i w + nu) P_l T + P_l d/dl (P_l T)
        for(int k = 0; k < nF; ++k)
        {
            M.row(nH + k) += ((2.0*(-I*weq + nu[k]) + af[k])*Pl[k])*Tl.row(k).cast<cplx>();
            for(const auto &e : fdw[k]) M.row(nH + k) += (Pl[k]*e.second*Pl[e.first])*Tl.row(e.first).cast<cplx>();
        }
        Tl.resize(0, 0);
        }
        for(int e = 0; e < nW; ++e)
            for(int j = 0; j < N; ++j)
            {
                double s;
                Wx(e, j) = f4*panel_images(j < nH ? hull[j] : fs[j - nH], hull[wl_p[e]].c, wl_p[e] == j, p, 0, s, o.depth, o.tank)(0);
            }
        // kochin_strip: phi, phi_x, phi_z at its points
        Eigen::MatrixXd Kf(nKP, N), Kx(nKP, N), Kz(nKP, N);
        for(int a = 0; a < nKP; ++a)
            for(int j = 0; j < N; ++j)
            {
                double s;
                const Vec3 gv = f4*panel_images(j < nH ? hull[j] : fs[j - nH], fs[ks_pt[a]].c, nH + ks_pt[a] == j, p, 0, s, o.depth, o.tank);
                Kf(a, j) = f4*s; Kx(a, j) = gv(0); Kz(a, j) = gv(2);
            }
        if(o.verbose)
            std::printf("seakeeping (Rankine): U %.4g m/s, parity %+d: %d hull + %d free-surface panels (%s; %d x %d, dx %.3g m), "
                        "influence %.1f s\n", U, p, nH, nF, whole ? "ships: all, no images" : "half", nx, nyt, dx, secs());
        // a free-surface grid finer than the hull's panels along the waterline: single grids then give the radiation of
        // pitch far off. KCS at Fn 0.26 (validation/13_kcs, 15_kcs_shortcrested), dx against the longest waterline panel:
        // 60 x 12 (0.19 m) off from dx 0.124 m; 100 x 16 (0.114 m) fine at 0.101, off at 0.075; 160 x 20 (0.071 m) fine
        // at 0.076, off at 0.050; 220 x 24 (0.052 m) fine down to 0.038. So the limit is about 0.7 of that panel.
        if(o.verbose && p == 1 && nW > 0)
        {
            double lmax = 0.0;
            for(int e = 0; e < nW; ++e) lmax = std::max(lmax, std::fabs(wl_b[e](0) - wl_a[e](0)));
            if(dx < 0.7*lmax)
                std::printf("seakeeping (Rankine): warning: the free-surface grid (dx %.3g m) is finer than 0.7 of the hull's longest "
                            "waterline panel (%.3g m): a finer hull mesh, or fewer fs_per_wave\n", dx, lmax);
        }

        // iterative: the operator of the system and the preconditioner. Rows: hull n . grad G sigma; free surface
        // (D + nu)^2 G sigma + g G_z sigma + B T sigma with T = (W . grad G)/P_l and the sparse B = 2 (-i w + nu) P_l
        // + P_l d/dl P_l (the line's difference weights), as the dense assembly above
        Eigen::SparseMatrix<cplx> Bfs;
        Eigen::VectorXd tlx, tly, tlz, gwx, gwy, gwz;     // gw: W . grad W with fs_dawson (else zero); z: steady_surface
        Eigen::VectorXcd d2;
        // 64-bit indices: the factors' fill passes 2^31 entries on large free surfaces (KCS following waves lambda/L 0.5,
        // 661k unknowns: Eigen's int index overflowed in copy_to_ucol, a segfault at 210 GB)
        using sp_matrix_l = Eigen::SparseMatrix<cplx, Eigen::ColMajor, std::int64_t>;
        using sp_lu = Eigen::SparseLU<sp_matrix_l, Eigen::COLAMDOrdering<std::int64_t>>;
        std::vector<std::unique_ptr<sp_lu>> plu;           // per block
        std::vector<std::vector<int>> pblk;                // per block its unknowns (ascending)
        std::vector<int> powner;                           // per unknown the block that owns it
        std::vector<Eigen::SparseMatrix<cplx, Eigen::RowMajor, std::int64_t>> prow;   // per block its rows of the near field
        cplx_block_operator Aop, Pop;
        double tPop = 0.0;          // the time in the preconditioner
        if(iter)
        {
            std::vector<Eigen::Triplet<cplx>> bt;
            tlx.resize(nF); tly.resize(nF); tlz.resize(nF); d2.resize(nF);
            gwx = Eigen::VectorXd::Zero(nF); gwy = Eigen::VectorXd::Zero(nF); gwz = Eigen::VectorXd::Zero(nF);
            if(o.fs_dawson || o.steady_surface) for(int k = 0; k < nF; ++k) {gwx(k) = WgW[k](0); gwy(k) = WgW[k](1); gwz(k) = WgW[k](2);}
            for(int k = 0; k < nF; ++k)
            {
                bt.push_back({k, k, (2.0*(-I*weq + nu[k]) + af[k])*Pl[k]});
                for(const auto &e : fdw[k]) bt.push_back({k, e.first, cplx(Pl[k]*e.second*Pl[e.first])});
                tlx(k) = Pl[k] > 0.0 ? Wf[k](0)/Pl[k] : 0.0;
                tly(k) = Pl[k] > 0.0 ? Wf[k](1)/Pl[k] : 0.0;
                tlz(k) = Pl[k] > 0.0 ? Wf[k](2)/Pl[k] : 0.0;
                const cplx dk = -I*weq + nu[k];
                d2(k) = dk*dk + af[k]*dk;
            }
            Bfs.resize(nF, nF);
            Bfs.setFromTriplets(bt.begin(), bt.end());
            Aop = [&](const Eigen::MatrixXcd &X, Eigen::MatrixXcd &Y)
            {
                const auto h = HH->apply(std::vector<int>{1, 2, 3}, X);
                const auto f = HF->apply(std::vector<int>{0, 1, 2, 3}, X);
                Y.resize(N, X.cols());
                for(int i = 0; i < nH; ++i) Y.row(i) = hull[i].n(0)*h[0].row(i) + hull[i].n(1)*h[1].row(i) + hull[i].n(2)*h[2].row(i);
                const Eigen::MatrixXcd tl = tlx.cast<cplx>().asDiagonal()*f[1] + tly.cast<cplx>().asDiagonal()*f[2]
                                            + tlz.cast<cplx>().asDiagonal()*f[3];
                Y.bottomRows(nF) = d2.asDiagonal()*f[0] + g*f[3] + Bfs*tl;
                if(o.fs_dawson || o.steady_surface)
                    Y.bottomRows(nF) += gwx.cast<cplx>().asDiagonal()*f[1] + gwy.cast<cplx>().asDiagonal()*f[2] + gwz.cast<cplx>().asDiagonal()*f[3];
            };
            // the near field (the dense blocks) of the same operator, factorised
            const double tp = secs();
            std::vector<Eigen::Triplet<cplx>> mt, ft;
            std::vector<Eigen::Triplet<double>> tt;
            HH->near_field([&](int i, int j, const double *k)
                           {mt.push_back({i, j, cplx(hull[i].n(0)*k[1] + hull[i].n(1)*k[2] + hull[i].n(2)*k[3])});});
            HF->near_field([&](int i, int j, const double *k)
                           {ft.push_back({i, j, d2(i)*k[0] + (g + gwz(i))*k[3] + gwx(i)*k[1] + gwy(i)*k[2]});
                            tt.push_back({i, j, tlx(i)*k[1] + tly(i)*k[2] + tlz(i)*k[3]});});
            Eigen::SparseMatrix<cplx> MF(nF, N);
            MF.setFromTriplets(ft.begin(), ft.end());
            Eigen::SparseMatrix<double> TL(nF, N);
            TL.setFromTriplets(tt.begin(), tt.end());
            ft.clear(); tt.clear();
            MF += Bfs*TL.cast<cplx>();
            for(int k = 0; k < MF.outerSize(); ++k)
                for(Eigen::SparseMatrix<cplx>::InnerIterator itr(MF, k); itr; ++itr)
                    mt.push_back({nH + (int)itr.row(), (int)itr.col(), itr.value()});
            sp_matrix_l Mn(N, N);
            Mn.setFromTriplets(mt.begin(), mt.end());
            mt.clear();
            // the blocks: the free surface cut along x into nb slabs of equal counts, each slab's own unknowns those
            // with x in [xb_s, xb_s+1) and its block those within precond_overlap dx of it; the hull's unknowns by the
            // x of their centroids alike
            const int nb = std::max(1, (int)std::ceil((double)N/o.precond_block));
            pblk.assign(nb, {});
            powner.assign(N, 0);
            if(nb == 1)
            {
                pblk[0].resize(N);
                for(int j = 0; j < N; ++j) pblk[0][j] = j;
            }
            else
            {
                std::vector<double> xs(nF);
                for(int k = 0; k < nF; ++k) xs[k] = fs[k].c(0);
                std::sort(xs.begin(), xs.end());
                std::vector<double> xb(nb + 1);
                xb[0] = -1.0e300; xb[nb] = 1.0e300;
                for(int s = 1; s < nb; ++s) xb[s] = xs[(size_t)s*nF/nb];
                const double ov = o.precond_overlap*dx;
                for(int j = 0; j < N; ++j)
                {
                    const double x = j < nH ? hull[j].c(0) : fs[j - nH].c(0);
                    for(int s = 0; s < nb; ++s)
                    {
                        if(x >= xb[s] && x < xb[s + 1]) powner[j] = s;
                        if(x >= xb[s] - ov && x < xb[s + 1] + ov) pblk[s].push_back(j);
                    }
                }
            }
            plu.resize(nb);
            if(nb > 1) prow.resize(nb);
            std::vector<int> ok(nb, 1);
            long nzl = 0, nzu = 0;
            size_t nmax = 0;
            for(int s = 0; s < nb; ++s) nmax = std::max(nmax, pblk[s].size());
            #pragma omp parallel for schedule(dynamic) reduction(+:nzl, nzu)
            for(int s = 0; s < nb; ++s)
            {
                plu[s] = std::make_unique<sp_lu>();
                if(nb == 1)
                {
                    plu[s]->analyzePattern(Mn);
                    plu[s]->factorize(Mn);
                }
                else
                {
                    std::vector<int> loc(N, -1);
                    for(int a = 0; a < (int)pblk[s].size(); ++a) loc[pblk[s][a]] = a;
                    std::vector<Eigen::Triplet<cplx, std::int64_t>> bt;
                    for(int a = 0; a < (int)pblk[s].size(); ++a)
                        for(sp_matrix_l::InnerIterator itr(Mn, pblk[s][a]); itr; ++itr)
                            if(loc[itr.row()] >= 0) bt.push_back({loc[itr.row()], a, itr.value()});
                    sp_matrix_l Mb(pblk[s].size(), pblk[s].size());
                    Mb.setFromTriplets(bt.begin(), bt.end());
                    bt.clear();
                    for(int j = 0; j < N; ++j)
                        for(sp_matrix_l::InnerIterator itr(Mn, j); itr; ++itr)
                            if(loc[itr.row()] >= 0) bt.push_back({loc[itr.row()], j, itr.value()});
                    prow[s].resize(pblk[s].size(), N);
                    prow[s].setFromTriplets(bt.begin(), bt.end());
                    bt.clear(); bt.shrink_to_fit();
                    plu[s]->analyzePattern(Mb);
                    plu[s]->factorize(Mb);
                }
                ok[s] = plu[s]->info() == Eigen::Success;
                nzl += (long)plu[s]->nnzL(); nzu += (long)plu[s]->nnzU();
            }
            for(int s = 0; s < nb; ++s)
                if(!ok[s]) throw std::runtime_error("seakeeping (Rankine): the near-field preconditioner is singular");
            const long nzM = (long)Mn.nonZeros();
            Mn = sp_matrix_l();
            // several blocks: multiplicative Schwarz, the blocks swept along x and back (symmetric block Gauss-Seidel,
            // each block's residual with the near field's rows); the blocks solved independently (additive) left the
            // free surface's transport along x to GMRES: KCS lambda/L 1.5 in 4 blocks, residual 4e-6 after 3000
            // iterations against 64 with one block
            Pop = [&, nb](const Eigen::MatrixXcd &X, Eigen::MatrixXcd &Y)
            {
                const double t0 = secs();
                const int q = (int)X.cols();
                Y = Eigen::MatrixXcd::Zero(X.rows(), q);
                // the columns on their own threads (Eigen's sparse triangular solves are serial)
                #pragma omp parallel for schedule(static, 1)
                for(int c = 0; c < q; ++c)
                {
                    const Eigen::VectorXcd x = X.col(c);
                    if(nb == 1) {const Eigen::VectorXcd y = plu[0]->solve(x); Y.col(c) = y; continue;}
                    Eigen::VectorXcd y = Eigen::VectorXcd::Zero(x.size());
                    for(int e = 0; e < 2*nb - 1; ++e)               // the last block of the first sweep once
                    {
                        const int s = e < nb ? e : 2*nb - 2 - e;
                        const std::vector<int> &b = pblk[s];
                        Eigen::VectorXcd r = prow[s]*y;
                        for(int a = 0; a < (int)b.size(); ++a) r(a) = x(b[a]) - r(a);
                        const Eigen::VectorXcd d = plu[s]->solve(r);
                        for(int a = 0; a < (int)b.size(); ++a) y(b[a]) += d(a);
                    }
                    Y.col(c) = y;
                }
                tPop += secs() - t0;
            };
            if(o.verbose)
                std::printf("seakeeping (Rankine): H-matrix stored %.3f (hull rows) %.3f (free surface) of dense, max rank %d; "
                            "preconditioner %ld near entries, %d block%s (largest %ld unknowns), its LU %ld + %ld, %.1f s\n",
                            HH->ratio(), HF->ratio(), std::max(HH->max_rank(), HF->max_rank()), nzM, nb, nb == 1 ? "" : "s",
                            (long)nmax, nzl, nzu, secs() - tp);
        }
        // the products of the influence with the sources: phi (f4 S), grad phi at the hull; grad phi (x, y) on the free surface
        auto mul_S = [&](const Eigen::MatrixXcd &s) -> Eigen::MatrixXcd {return iter ? HH->apply(0, s) : Eigen::MatrixXcd(Sh.cast<cplx>()*s);};
        auto mul_Gh = [&](const Eigen::MatrixXcd &s)
        {
            if(iter) return HH->apply(std::vector<int>{1, 2, 3}, s);
            std::vector<Eigen::MatrixXcd> r;
            for(int d = 0; d < 3; ++d) r.push_back(Gh[d].cast<cplx>()*s);
            return r;
        };
        auto mul_Sf = [&](const Eigen::MatrixXcd &s) -> Eigen::MatrixXcd {return iter ? HF->apply(0, s) : Eigen::MatrixXcd(Sf.cast<cplx>()*s);};
        auto mul_Gf = [&](const Eigen::MatrixXcd &s)
        {
            if(iter) return HF->apply(std::vector<int>{1, 2}, s);
            return std::vector<Eigen::MatrixXcd>{Gx.cast<cplx>()*s, Gy.cast<cplx>()*s};
        };
        std::vector<int> modes;
        for(int j = 0; j < ND; ++j) if(sgn[j] == p) modes.push_back(j);
        const int nr = (int)modes.size();
        // the right-hand sides: the modes' (one encounter frequency: the same for every heading), then the diffraction of
        // each heading, solved together
        Eigen::MatrixXcd rhsA = Eigen::MatrixXcd::Zero(N, nr + nw);
        {
            const double we0 = so.w0[0] - wn(so.w0[0])*U*cbv[0];
            for(int i = 0; i < nH; ++i)
                for(int c = 0; c < nr; ++c) rhsA(i, c) = -I*we0*nj[i](modes[c]) + mj[i](modes[c]);
        }
        for(int iw = 0; iw < nw; ++iw)
        {
            cb = cbv[iw]; sb = sbv[iw];
            const double w0 = so.w0[iw], k0 = wn(w0), we = w0 - k0*U*cb;
            const int cd = nr + iw;
            // diffraction: the part of parity p
            const Eigen::Vector3cd ak(I*k0*cb, I*k0*sb, k0);
            const Vec3 U0(-U, 0.0, 0.0);
            for(int i = 0; i < nH; ++i)
            {
                const Vec3 &c = hull[i].c, &n = hull[i].n;
                const Vec3 cm(c(0), -c(1), c(2)), nm(n(0), -n(1), n(2));
                const double az = akz(k0, c(2));
                const cplx r1 = -(ak(0)*n(0) + ak(1)*n(1) + az*n(2))*phiI(w0, c);
                const cplx r2 = -(ak(0)*nm(0) + ak(1)*nm(1) + az*nm(2))*phiI(w0, cm);
                rhsA(i, cd) = hf*(r1 + double(p)*r2);
            }
            if(o.double_body)
                for(int k = 0; k < nF; ++k)
                {
                    // (steady_surface: W, G with their vertical parts, phi_I at zeta_s)
                    auto forcing = [&](const Vec3 &x, const Vec3 &W, const Vec3 &G)
                    {
                        const cplx aW = ak(0)*W(0) + ak(1)*W(1) + ak(2)*W(2), aU = ak(0)*U0(0);
                        const cplx aG = ak(0)*G(0) + ak(1)*G(1) + ak(2)*G(2);
                        return phiI(w0, x)*(-2.0*I*we*(aW - aU) + aW*aW - aU*aU + (o.fs_dawson || o.steady_surface ? 2.0 : 1.0)*aG
                                            + af[k]*(-I*we + aW));
                    };
                    const Vec3 &x = fs[k].c;
                    const cplx F = forcing(x, Wf[k], WgW[k]);
                    const cplx Fm = forcing(Vec3(x(0), -x(1), x(2)), Vec3(Wf[k](0), -Wf[k](1), Wf[k](2)), Vec3(WgW[k](0), -WgW[k](1), WgW[k](2)));
                    rhsA(nH + k, cd) = -hf*(F + double(p)*Fm);
                }
        }
        Eigen::MatrixXcd sigA;
        if(iter)
        {
            int its = 0;
            const double tg = secs();
            gmres_progress pg;
            if(o.verbose)
                pg = [&](int st, int nc, double r)
                {
                    if(st % 50 == 0)
                    {
                        std::printf("seakeeping (Rankine): GMRES step %d: %d columns, residual %.2e, %.1f s (preconditioner %.1f s)\n",
                                    st, nc, r, secs() - tg, tPop);
                        std::fflush(stdout);
                    }
                };
            const auto gr = gmres(Aop, Pop, rhsA, sigA, o.gmres_tol, o.gmres_restart, o.gmres_maxit, pg);
            for(const gmres_result &r1 : gr)
            {
                if(!r1.converged)
                    throw std::runtime_error("seakeeping (Rankine): GMRES did not converge (residual " + std::to_string(r1.residual)
                                             + " after " + std::to_string(r1.iterations) + " iterations)");
                its = std::max(its, r1.iterations);
            }
            if(o.verbose) std::printf("seakeeping (Rankine): GMRES at most %d iterations per column, %.1f s (preconditioner %.1f s)\n", its,
                                      secs() - tg, tPop);
        }
        else sigA = Eigen::PartialPivLU<Eigen::MatrixXcd>(M).solve(rhsA);
        // the fields of every column at once: phi, grad phi at the hull, grad phi (x, y) on the free surface, phi_x at the
        // waterline; for the near field grad phi at c + h n and c + 2 h n (h a quarter of the panel's size)
        const Eigen::MatrixXcd phA = mul_S(sigA), pwxA = Wx.cast<cplx>()*sigA;
        const Eigen::MatrixXcd kfA = Kf.cast<cplx>()*sigA, kxA = Kx.cast<cplx>()*sigA, kzA = Kz.cast<cplx>()*sigA;
        const std::vector<Eigen::MatrixXcd> gfA = mul_Gf(sigA);
        const Eigen::MatrixXcd pfA = (o.fs_phizz || o.steady_surface) && o.double_body ? mul_Sf(sigA) : Eigen::MatrixXcd();
        std::vector<Eigen::MatrixXcd> ghA;
        if(direct || near) ghA = mul_Gh(sigA);
        std::vector<Eigen::Matrix<cplx, 3, Eigen::Dynamic>> goff[2];
        if(near)
            for(int lv = 1; lv <= 2; ++lv)
            {
                goff[lv - 1].resize(nH);
                // 2 nH (nH + nF) influences, not in the hierarchical matrices: in parallel over the hull points
#pragma omp parallel for schedule(dynamic, 16)
                for(int i = 0; i < nH; ++i)
                {
                    const panel &h = hull[i];
                    const double hh = 0.25*h.size;
                    const Vec3 x = h.c + (lv*hh)*h.n;
                    Eigen::Matrix<cplx, 3, Eigen::Dynamic> gsum = Eigen::Matrix<cplx, 3, Eigen::Dynamic>::Zero(3, nr + nw);
                    for(int j = 0; j < N; ++j)
                    {
                        double sv;
                        const Vec3 gv = f4*panel_images(j < nH ? hull[j] : fs[j - nH], x, false, p, 0, sv, o.depth, o.tank);
                        for(int c = 0; c < nr + nw; ++c) gsum.col(c) += gv.cast<cplx>()*sigA(j, c);
                    }
                    goff[lv - 1][i] = gsum;
                }
            }
        Eigen::MatrixXcd cphA, cvA[3];
        if(nCP > 0)
        {
            cphA.resize(nCP, nr + nw);
            for(int d = 0; d < 3; ++d) cvA[d].resize(nCP, nr + nw);
#pragma omp parallel for schedule(dynamic, 16)
            for(int a = 0; a < nCP; ++a)
            {
                const int k = cpt[a/nCZ], m = a%nCZ;
                const Vec3 x = m == 0 ? fs[k].c : Vec3(fs[k].c - Vec3(0.0, 0.0, cz[m - 1]));
                Eigen::RowVectorXd is(N), ig[3];
                for(int d = 0; d < 3; ++d) ig[d].resize(N);
                for(int j = 0; j < N; ++j)
                {
                    double sv;
                    const Vec3 gv = f4*panel_images(j < nH ? hull[j] : fs[j - nH], x, m == 0 && j == nH + k, p, 0, sv, o.depth, o.tank);
                    is(j) = f4*sv;
                    for(int d = 0; d < 3; ++d) ig[d](j) = gv(d);
                }
                cphA.row(a) = is.cast<cplx>()*sigA;
                for(int d = 0; d < 3; ++d) cvA[d].row(a) = ig[d].cast<cplx>()*sigA;
            }
        }
        // the probes
        if(!o.probes.empty())
        {
            const int np = (int)o.probes.size();
            Eigen::MatrixXd G4(4*np, N);
#pragma omp parallel for schedule(dynamic, 4)
            for(int a = 0; a < np; ++a)
                for(int j = 0; j < N; ++j)
                {
                    double sv;
                    G4.block<3,1>(4*a + 1, j) = f4*panel_images(j < nH ? hull[j] : fs[j - nH], o.probes[a], false, p, 0, sv, o.depth, o.tank);
                    G4(4*a, j) = f4*sv;
                }
            const Eigen::MatrixXcd v = G4.cast<cplx>()*sigA;
            for(int iw = 0; iw < nw; ++iw)
            {
                if(res[iw].probe.size() == 0) res[iw].probe = Eigen::MatrixXcd::Zero(4*np, ND + 1);
                for(int c = 0; c < nr; ++c) res[iw].probe.col(modes[c]) = v.col(c);
                res[iw].probe.col(ND) += v.col(nr + iw);
            }
        }
        // a heading's columns: the modes' and its diffraction
        auto sel = [&](const Eigen::MatrixXcd &A, int iw)
        {
            Eigen::MatrixXcd B(A.rows(), nr + 1);
            B.leftCols(nr) = A.leftCols(nr);
            B.col(nr) = A.col(nr + iw);
            return B;
        };
        auto selv = [&](const std::vector<Eigen::MatrixXcd> &A, int iw)
        {
            std::vector<Eigen::MatrixXcd> B;
            for(const Eigen::MatrixXcd &a : A) B.push_back(sel(a, iw));
            return B;
        };
        for(int iw = 0; iw < nw; ++iw)
        {
            cb = cbv[iw]; sb = sbv[iw];
            const double w0 = so.w0[iw], k0 = wn(w0), we = w0 - k0*U*cb;
            const Eigen::Vector3cd ak(I*k0*cb, I*k0*sb, k0);
            const Vec3 U0(-U, 0.0, 0.0);
            const Eigen::MatrixXcd rhs = sel(rhsA, iw), ph = sel(phA, iw);
            // forces on both halves: modes of parity p only. Direct: W . grad phi with grad phi on the hull (the influence's
            // tangential part, the normal one of the body condition). Tuck's theorem, exact for a closed smooth hull with
            // W . n = 0, needs the m-terms' second derivatives of the steady flow, which on a full hull (KCS's aft run and
            // stern counter) are not resolved: B55 30 % low on any mesh
            Eigen::MatrixXcd qw, fl[3];      // fl: (W . n) grad phi (hull_flux)
            const bool flux = direct && o.hull_flux;
            if(direct)
            {
                const auto gh = selv(ghA, iw);
                const Eigen::MatrixXcd &vx = gh[0], &vy = gh[1], &vz = gh[2];
                qw.resize(nH, nr + 1);
                if(flux) for(int k = 0; k < 3; ++k) fl[k].resize(nH, nr + 1);
                for(int i = 0; i < nH; ++i)
                {
                    const Vec3 &n = hull[i].n, &W = Wh[i];
                    for(int c = 0; c <= nr; ++c)
                    {
                        const cplx vn = n(0)*vx(i, c) + n(1)*vy(i, c) + n(2)*vz(i, c);
                        qw(i, c) = W(0)*vx(i, c) + W(1)*vy(i, c) + W(2)*vz(i, c) + (rhs(i, c) - vn)*W.dot(n);
                        if(flux)
                        {
                            const cplx dn = rhs(i, c) - vn;
                            fl[0](i, c) = W.dot(n)*(vx(i, c) + dn*n(0));
                            fl[1](i, c) = W.dot(n)*(vy(i, c) + dn*n(1));
                            fl[2](i, c) = W.dot(n)*(vz(i, c) + dn*n(2));
                        }
                    }
                }
            }
            for(int c = 0; c <= nr; ++c)
            {
                Eigen::VectorXcd F = Eigen::VectorXcd::Zero(ND);
                for(int i = 0; i < nH; ++i)
                {
                    const double A = hull[i].area;
                    for(int d = 0; d < ND; ++d)
                        if(sgn[d] == p)
                            F(d) += direct ? sym2*A*rho*(-I*we*ph(i, c) + qw(i, c))*nj[i](d)
                                           : sym2*A*rho*(-I*we*ph(i, c)*nj[i](d) - mj[i](d)*ph(i, c));
                    // the momentum the base flow carries through the hull, rigid modes
                    if(flux)
                    {
                        const Eigen::Vector3cd f(fl[0](i, c), fl[1](i, c), fl[2](i, c));
                        const int d0 = whole ? 6*hb[i] : 0;
                        const Vec3 r = hull[i].c - (whole ? o.ships[hb[i]].ref : o.ref);
                        for(int d = d0; d < d0 + std::min(ND, 6); ++d)
                            if(sgn[d] == p)
                            {
                                Vec3 e = Vec3::Zero();
                                e(d%3) = 1.0;
                                const Vec3 a = d - d0 < 3 ? e : Vec3(e.cross(r));
                                F(d) -= sym2*A*rho*(a(0)*f(0) + a(1)*f(1) + a(2)*f(2));
                            }
                    }
                }
                if(pair) F *= 0.5;      // the force on ship A (the sums are over both ships)
                if(c < nr) Tw[iw].col(modes[c]) = F;
                else Xd[iw] += F;
            }
            // the Kochin function's data; q = (L_U - L_db)[phi (+ phi_I)] = -2 i w (U0 - W) . grad phi + (U^2 - P_l^2) phi_ll
            // - (W . grad W) . grad phi, phi_ll by the central difference along the grid lines
            {
                kdata d;
                for(int c = 0; c < nr; ++c) d.col.push_back(modes[c]);
                d.col.push_back(-1);
                d.ph = ph;
                d.pn = rhs.topRows(nH);
                const auto gf = selv(gfA, iw);
                const Eigen::MatrixXcd &gx = gf[0], &gy = gf[1];
                const Eigen::MatrixXcd pf = pfA.size() ? sel(pfA, iw) : Eigen::MatrixXcd();
                d.q = Eigen::MatrixXcd::Zero(nF, nr + 1);
                if(o.double_body)
                    for(int c = 0; c <= nr; ++c)
                    {
                        // the diffraction column with the incident wave (its part of parity p)
                        std::vector<cplx> px(nF), py(nF), pl(nF), pll(nF, 0.0), pp(nF, 0.0);
                        for(int k = 0; k < nF; ++k)
                        {
                            px[k] = gx(k, c); py[k] = gy(k, c);
                            if(pf.size()) pp[k] = pf(k, c);
                            if(c == nr)
                            {
                                const Vec3 &x = fs[k].c;
                                const cplx a1 = phiI(w0, x), a2 = phiI(w0, Vec3(x(0), -x(1), x(2)));
                                px[k] += hf*(ak(0)*a1 + double(p)*ak(0)*a2);
                                py[k] += hf*(ak(1)*a1 - double(p)*ak(1)*a2);
                                pp[k] += hf*(a1 + double(p)*a2);
                            }
                            pl[k] = Pl[k] > 0.0 ? (Wf[k](0)*px[k] + Wf[k](1)*py[k])/Pl[k] : cplx(0.0);
                        }
                        for(int j = 0; j < nyt; ++j)
                            for(int i = 0; i < nx; ++i)
                            {
                                const int k = j*nx + i, a = j*nx + std::max(0, i - 1), b = j*nx + std::min(nx - 1, i + 1);
                                pll[k] = (pl[b] - pl[a])/(fs[a].c - fs[b].c).norm();
                            }
                        if(o.fs_cross)
                        {
                            // U^2 phi_xx - W . grad (W . grad phi)
                            for(int k = 0; k < nF; ++k)
                            {
                                cplx xx = 0.0, ww = 0.0;
                                for(const auto &e : cdx[k]) xx -= e.second*px[e.first];
                                for(const auto &e : cdw[k]) ww += Pl[k]*e.second*Pl[e.first]*pl[e.first];
                                const Vec3 dW = U0 - Wf[k];
                                d.q(k, c) = -2.0*I*we*(dW(0)*px[k] + dW(1)*py[k]) + U*U*xx - ww
                                            - (o.fs_dawson ? 1.0 : 0.0)*(WgW[k](0)*px[k] + WgW[k](1)*py[k])
                                            - af[k]*(-I*we*pp[k] + Wf[k](0)*px[k] + Wf[k](1)*py[k]);
                            }
                            continue;
                        }
                        for(int k = 0; k < nF; ++k)
                        {
                            const Vec3 dW = U0 - Wf[k];
                            d.q(k, c) = -2.0*I*we*(dW(0)*px[k] + dW(1)*py[k]) + (U*U - Pl[k]*Pl[k])*pll[k]
                                        - (o.fs_dawson || o.steady_surface ? 2.0 : 1.0)*(WgW[k](0)*px[k] + WgW[k](1)*py[k])
                                        - af[k]*(-I*we*pp[k] + Wf[k](0)*px[k] + Wf[k](1)*py[k]);
                        }
                    }
                d.pw.resize(nW, nr + 1);
                d.pwx = sel(pwxA, iw);
                for(int e = 0; e < nW; ++e) d.pw.row(e) = ph.row(wl_p[e]);
                // kochin_strip: its panels are taken directly, without q
                for(int k : ks_k) d.q.row(k).setZero();
                d.kf = sel(kfA, iw); d.kx = sel(kxA, iw); d.kz = sel(kzA, iw);
                kd[iw].push_back(d);
            }
            if(near)
            {
                const int nc = nr + 1;
                ndata d;
                for(int c = 0; c < nr; ++c) d.col.push_back(modes[c]);
                d.col.push_back(-1);
                d.phi = ph;
                {
                    const auto gh = selv(ghA, iw);
                    for(int k = 0; k < 3; ++k) d.v[k] = gh[k];
                }
                // the incident wave's part of parity p (diffraction column), at a point: phi and grad phi
                auto inc = [&](const Vec3 &x, cplx &f, Eigen::Vector3cd &gf)
                {
                    const Vec3 xm(x(0), -x(1), x(2));
                    const cplx a1 = phiI(w0, x), a2 = phiI(w0, xm);
                    f = hf*(a1 + double(p)*a2);
                    const Eigen::Vector3cd az(ak(0), ak(1), akz(k0, x(2)));
                    gf = hf*(az*a1 + double(p)*Eigen::Vector3cd(az(0)*a2, -az(1)*a2, az(2)*a2));
                };
                Eigen::MatrixXcd q0(nH, nc), q1(nH, nc), q2(nH, nc);
                for(int i = 0; i < nH; ++i)
                {
                    const panel &h = hull[i];
                    cplx fI; Eigen::Vector3cd gI;
                    inc(h.c, fI, gI);
                    d.phi(i, nr) += fI;
                    for(int k = 0; k < 3; ++k) d.v[k](i, nr) += gI(k);
                    // the normal component from the body condition (the total: rhs for the modes, 0 with the incident wave)
                    for(int c = 0; c < nc; ++c)
                    {
                        Eigen::Vector3cd v(d.v[0](i, c), d.v[1](i, c), d.v[2](i, c));
                        const cplx vn = h.n(0)*v(0) + h.n(1)*v(1) + h.n(2)*v(2), tgt = c < nr ? rhs(i, c) : cplx(0.0);
                        v += (tgt - vn)*h.n.cast<cplx>();
                        for(int k = 0; k < 3; ++k) d.v[k](i, c) = v(k);
                        q0(i, c) = Wh[i](0)*v(0) + Wh[i](1)*v(1) + Wh[i](2)*v(2);
                    }
                    // W . grad phi at c + h n and c + 2 h n
                    const double hh = 0.25*h.size;
                    for(int lv = 1; lv <= 2; ++lv)
                    {
                        const Vec3 x = h.c + (lv*hh)*h.n;
                        Eigen::Matrix<cplx, 3, Eigen::Dynamic> gsum(3, nc);
                        gsum.leftCols(nr) = goff[lv - 1][i].leftCols(nr);
                        gsum.col(nr) = goff[lv - 1][i].col(nr + iw);
                        inc(x, fI, gI);
                        gsum.col(nr) += gI;
                        const Vec3 &Wl = lv == 1 ? Wh1[i] : Wh2[i];
                        for(int c = 0; c < nc; ++c)
                        {
                            const cplx qv = Wl(0)*gsum(0, c) + Wl(1)*gsum(1, c) + Wl(2)*gsum(2, c);
                            if(lv == 1) q1(i, c) = qv; else q2(i, c) = qv;
                        }
                    }
                }
                d.q = q0;
                for(int k = 0; k < 3; ++k) d.gp[k].resize(nH, nc);
                for(int c = 0; c < nc; ++c)
                {
                    const Eigen::VectorXcd a1 = q1.col(c), a2 = q2.col(c);
                    // the gradient from the two values off the hull alone: the value on the hull in their place is the one
                    // extrapolated from them, so the normal derivative is (a2 - a1)/h and the tangential ones are those of
                    // 2 a1 - a2. The velocity on the panel itself is wrong on panels of a thin part (a stem 2 mm thick, the
                    // other side's panel that close) and on slivers at the water line: there W . grad phi on the panel
                    // differed from the values 1.5 and 3 mm off it by a factor of 2 - 5 and the gradient was 1e3 - 1e4
                    // times the hull's median (KCS 440 stations). gp_on_panel: the on-panel value, as until coral 191
                    const Eigen::VectorXcd a0 = o.gp_on_panel ? Eigen::VectorXcd(q0.col(c)) : Eigen::VectorXcd(2.0*a1 - a2);
                    const auto gq = hull_gradient(a0, a1, a2, p);
                    for(int i = 0; i < nH; ++i)
                        for(int k = 0; k < 3; ++k) d.gp[k](i, c) = -rho*(-I*we*d.v[k](i, c) + gq[i](k));
                }
                nd[iw].push_back(d);
            }
            if(nCP > 0)
            {
                cdata d;
                for(int c = 0; c < nr; ++c) d.col.push_back(modes[c]);
                d.col.push_back(-1);
                d.phi = sel(cphA, iw);
                for(int k = 0; k < 3; ++k) d.v[k] = sel(cvA[k], iw);
                // with the incident wave's part of parity p in the diffraction column
                for(int a = 0; a < nCP; ++a)
                {
                    const int m = a%nCZ;
                    Vec3 x = fs[cpt[a/nCZ]].c;
                    if(m > 0) x(2) = -cz[m - 1];
                    const cplx a1 = phiI(w0, x), a2 = phiI(w0, Vec3(x(0), -x(1), x(2)));
                    d.phi(a, nr) += 0.5*(a1 + double(p)*a2);
                    d.v[0](a, nr) += 0.5*ak(0)*(a1 + double(p)*a2);
                    d.v[1](a, nr) += 0.5*ak(1)*(a1 - double(p)*a2);
                    d.v[2](a, nr) += 0.5*akz(k0, x(2))*(a1 + double(p)*a2);
                }
                cdt[iw].push_back(d);
            }
            if(o.verbose)
                std::printf("seakeeping (Rankine): parity %+d, w0 %.4g we %.4g (%d/%d) %.1f s\n", p, w0, we, iw + 1, nw, secs());
        }
    }

    for(int iw = 0; iw < nw; ++iw)
    {
        seakeeping_result &r = res[iw];
        cb = cbv[iw]; sb = sbv[iw];
        const double w0 = so.w0[iw], k0 = wn(w0), we = w0 - k0*U*cb;
        r.w0 = w0; r.we = we; r.k0 = k0;
        const Eigen::MatrixXcd &T = Tw[iw];
        r.A = T.real()/(we*we);
        r.B = T.imag()/we;
        r.M = Mm; r.C = C + Ks;
        // Froude-Krylov: p_I = i rho w0 phi_I on both halves
        Eigen::VectorXcd fk = Eigen::VectorXcd::Zero(ND);
        for(int i = 0; i < nH; ++i)
        {
            const Vec3 &c = hull[i].c;
            const cplx a = phiI(w0, c), b = phiI(w0, Vec3(c(0), -c(1), c(2)));
            for(int d = 0; d < ND; ++d) fk(d) += hull[i].area*nj[i](d)*(a + double(sgn[d])*b);
        }
        if(pair) fk *= 0.5;
        r.X = -I*rho*w0*fk + Xd[iw];
        r.xi = Eigen::VectorXcd::Zero(ND);
        const int nf = (int)fr.size();
        Eigen::MatrixXcd Z(nf, nf);
        Eigen::VectorXcd b(nf);
        for(int a = 0; a < nf; ++a)
        {
            for(int c = 0; c < nf; ++c)
                Z(a, c) = C(fr[a], fr[c]) + Ks(fr[a], fr[c]) - I*we*Bs(fr[a], fr[c]) - we*we*Mm(fr[a], fr[c]) - T(fr[a], fr[c]);
            b(a) = r.X(fr[a]);
        }
        if(so.lift != 0.0)
        {
            // hull lift: F3 = -b w, M5 = x_p b w with w = -i we xi3 + (i we x_p + U) xi5
            const double xp = so.lift_x - o.ref(0);
            const cplx l[2][2] = {{-I*we*so.lift, so.lift*(I*we*xp + U)}, {I*we*xp*so.lift, -xp*so.lift*(I*we*xp + U)}};
            const int dof[2] = {2, 4};
            for(int a = 0; a < nf; ++a)
                for(int c = 0; c < nf; ++c)
                    for(int i = 0; i < 2; ++i)
                        for(int j = 0; j < 2; ++j)
                            if(pair || whole ? (fr[a]%6 == dof[i] && fr[c]%6 == dof[j] && fr[a]/6 == fr[c]/6) : (fr[a] == dof[i] && fr[c] == dof[j])) Z(a, c) += l[i][j];
        }
        Eigen::VectorXcd s;
        r.b44_visc = solve_motions(so, fr, Z, b, we, s, &r.b44_visc_b);
        for(int a = 0; a < nf; ++a) r.xi(fr[a]) = s(a);
        if(!o.motions.empty())
        {
            const rankine_options::given_motion *gm = nullptr;
            for(const auto &q : o.motions)
                if(std::fabs(q.w0 - w0) <= 1.0e-9*w0 && std::fabs(q.beta - beta[iw]) <= 1.0e-9 && q.xi.size() == ND) gm = &q;
            if(!gm) throw std::runtime_error("seakeeping (Rankine): no given motion for this wave");
            r.xi = gm->xi;
        }
        // added resistance: Maruo with H = int_SH (dphi/dn - phi d/dn) E dS - 1/g oint [2 i w U phi + i m U^2 phi + U^2 phi_x]
        // E n_x/|n_h| dl - 1/g int_SF q E dS (Green's identity with the Neumann-Kelvin condition), E = exp(kappa z - i m x - i n y).
        // kochin_strip: the free-surface panels S next to flat waterline panels without the Neumann-Kelvin condition,
        // -int_S (phi_z - kappa phi) E dS, and the line integral on the edges between S and the rest of the grid (n out of S)
        // in place of the waterline's along S
        double lx0 = 1e300, lx1 = -1e300;
        for(const panel &h : hull) for(int k = 0; k < h.nv; ++k) {lx0 = std::min(lx0, h.v[k](0)); lx1 = std::max(lx1, h.v[k](0));}
        // both passes (held fixed: diffraction only; free: with the motions) and every parity on the same points of m: the
        // exponential integrals of the panels and their mirror images once per m and sign of n (the mirrored panel's own
        // integral, not the panel's at -n: a warped panel's fan of triangles starts at another vertex)
        // tank: no far field of open water; not computed
        if(o.tank > 0.0) r.raw = r.raw_fixed = std::numeric_limits<double>::quiet_NaN();
        else
        {
            struct comb {int p; Eigen::VectorXcd ph, pn, q, pw, pwx, kf, kx, kz;};
            std::vector<comb> cs[2];
            double qmax[2] = {0.0, 0.0};      // per pass, as each pass had its own
            for(int fixed = 1; fixed >= 0; --fixed)
                for(size_t a = 0; a < kd[iw].size(); ++a)
                {
                    const kdata &d = kd[iw][a];
                    Eigen::VectorXcd cv = Eigen::VectorXcd::Zero((int)d.col.size());
                    for(size_t c = 0; c < d.col.size(); ++c) cv(c) = d.col[c] < 0 ? cplx(1.0) : (fixed ? cplx(0.0) : r.xi(d.col[c]));
                    const int pp = whole ? 0 : (a == 0 ? 1 : -1);
                    cs[fixed].push_back({pp, d.ph*cv, d.pn*cv, d.q*cv, d.pw*cv, d.pwx*cv, d.kf*cv, d.kx*cv, d.kz*cv});
                    qmax[fixed] = std::max(qmax[fixed], cs[fixed].back().q.cwiseAbs().maxCoeff());
                }
            // the free-surface panels whose source term counts in some combination (1e-8 of the pass's largest)
            std::vector<int> fuse;
            for(int k = 0; k < nF; ++k)
            {
                bool u = false;
                for(int fixed = 0; fixed < 2 && !u; ++fixed)
                    for(const comb &c : cs[fixed]) if(std::abs(c.q(k)) > 1e-8*qmax[fixed]) {u = true; break;}
                if(u) fuse.push_back(k);
            }
            for(int k : ks_k) fuse.push_back(k);      // (their q is zero: not in the list yet)
            std::vector<cplx> Eh[2], Ehx[2], Ef[2], Efx[2];      // [0] at -n, [1] at +n
            for(int t = 0; t < 2; ++t) {Eh[t].resize(nH); Ehx[t].resize(nH); Ef[t].resize(nF); Efx[t].resize(nF);}
            // finite depth: E = cosh kappa(z + h)/cosh(kappa h) exp(-i m x - i n y), (exp(kappa z) + exp(-kappa (z + 2h)))/(1 + exp(-2 kappa h)):
            // the second exponential from the panels moved up by 2h; Eh, Ehx the integral of E, Ez, Ezx that of dE/dz. 1 at z = 0,
            // the free-surface panels and the lines as in deep water
            std::vector<cplx> Ez[2], Ezx[2];
            std::vector<panel> hullU, hullUm;
            if(fd)
            {
                for(int t = 0; t < 2; ++t) {Ez[t].resize(nH); Ezx[t].resize(nH);}
                hullU = hullK; hullUm = hullm;
                for(std::vector<panel> *v : {&hullU, &hullUm})
                    for(panel &q : *v) {for(int k = 0; k < q.nv; ++k) q.v[k](2) += 2.0*hd; q.c(2) += 2.0*hd;}
            }
            auto h2v = [&](double mm, double kap, double nn, double *out)
            {
                const Eigen::Vector3cd ap(-I*mm, -I*nn, cplx(kap)), am(-I*mm, I*nn, cplx(kap));
                for(int t = 0; t < 2; ++t)
                {
                    const Eigen::Vector3cd &a = t ? ap : am;
                    // the cost of the far field: one exponential integral per panel and image, in parallel over the panels
                    const int nfu = (int)fuse.size();
#pragma omp parallel for schedule(static)
                    for(int i = 0; i < nH + nfu; ++i)
                    {
                        if(i < nH && fd)
                        {
                            const Eigen::Vector3cd b(a(0), a(1), -a(2));
                            const double c0 = 1.0/(1.0 + std::exp(-2.0*kap*hd));
                            const bool bed = 2.0*kap*(hd - tdraft) < 40.0;
                            const cplx e1 = c0*panel_exp_integral(hullK[i], a), e2 = bed ? c0*panel_exp_integral(hullU[i], b) : cplx(0.0);
                            const cplx f1 = c0*panel_exp_integral(hullm[i], a), f2 = bed ? c0*panel_exp_integral(hullUm[i], b) : cplx(0.0);
                            Eh[t][i] = e1 + e2; Ez[t][i] = kap*(e1 - e2);
                            Ehx[t][i] = f1 + f2; Ezx[t][i] = kap*(f1 - f2);
                        }
                        else if(i < nH) {Eh[t][i] = panel_exp_integral(hullK[i], a); Ehx[t][i] = panel_exp_integral(hullm[i], a);}
                        else {const int k = fuse[i - nH]; Ef[t][k] = panel_exp_integral(fsK[k], a); Efx[t][k] = panel_exp_integral(fsm[k], a);}
                    }
                }
                const double kf = fd ? (we + mm*U)*(we + mm*U)/g : kap;       // dE/dz at z = 0
                for(int fixed = 1; fixed >= 0; --fixed)
                {
                    double sum = 0.0;
                    for(int sg = -1; sg <= 1; sg += 2)
                    {
                        const Eigen::Vector3cd &a = sg > 0 ? ap : am;
                        const int t = sg > 0;
                        cplx H = 0.0;
                        for(const comb &c : cs[fixed])
                        {
                            const double pp = c.p;
                            for(int i = 0; i < nH; ++i)
                            {
                                const Vec3 &n = hull[i].n;
                                if(fd)
                                {
                                    const cplx ax = a(0)*n(0) + a(1)*n(1), axm = a(0)*n(0) - a(1)*n(1);
                                    H += (c.pn(i) - c.ph(i)*ax)*Eh[t][i] - c.ph(i)*n(2)*Ez[t][i]
                                         + pp*((c.pn(i) - c.ph(i)*axm)*Ehx[t][i] - c.ph(i)*n(2)*Ezx[t][i]);
                                    continue;
                                }
                                const cplx an = a(0)*n(0) + a(1)*n(1) + a(2)*n(2), anm = a(0)*n(0) - a(1)*n(1) + a(2)*n(2);
                                H += (c.pn(i) - c.ph(i)*an)*Eh[t][i] + pp*(c.pn(i) - c.ph(i)*anm)*Ehx[t][i];
                            }
                            cplx Hf = 0.0;
                            for(int k : fuse)
                                if(std::abs(c.q(k)) > 1e-8*qmax[fixed]) Hf += c.q(k)*(Ef[t][k] + pp*Efx[t][k]);
                            // the mean of E along an edge from x by d, exactly
                            auto edge = [&](const Vec3 &x, const Vec3 &d, double ys)
                            {
                                const cplx z = -I*mm*d(0) - I*(ys*nn)*d(1), e0 = std::exp(-I*mm*x(0) - I*(ys*nn)*x(1));
                                return std::abs(z) < 1e-4 ? e0*(1.0 + 0.5*z) : e0*(std::exp(z) - 1.0)/z;
                            };
                            cplx Hw = 0.0;
                            for(int e = 0; e < nW; ++e)
                                for(const auto &pc : wl_keep[e])
                                {
                                    const Vec3 d = (pc.second - pc.first)*(wl_b[e] - wl_a[e]), x = wl_a[e] + pc.first*(wl_b[e] - wl_a[e]);
                                    const cplx E = edge(x, d, sg), Em = edge(x, d, -sg);
                                    Hw += (2.0*I*we*U*c.pw(e) + I*mm*U*U*c.pw(e) + U*U*c.pwx(e))*((pc.second - pc.first)*wl_w[e])*(E + pp*Em);
                                }
                            for(const kedge &ed : ks_e)
                            {
                                const Vec3 d = ed.b - ed.a;
                                const cplx E = edge(ed.a, d, sg), Em = edge(ed.a, d, -sg);
                                const cplx pe = 0.5*(c.kf(ed.p1) + c.kf(ed.p2)), pxe = 0.5*(c.kx(ed.p1) + c.kx(ed.p2));
                                Hw += (2.0*I*we*U*pe + I*mm*U*U*pe + U*U*pxe)*ed.w*(E + pp*Em);
                            }
                            for(int a = 0; a < nKS; ++a) H -= (c.kz(a) - kf*c.kf(a))*(Ef[t][ks_k[a]] + pp*Efx[t][ks_k[a]]);
                            H -= (Hf + Hw)/g;
                        }
                        sum += std::norm(H);
                    }
                    out[fixed] = sum;            // out[0] free, out[1] fixed
                }
            };
            // m_panel: no waves shorter than that many mean waterline panels
            double lw = 0.0;
            for(int e = 0; e < nW; ++e) lw += (wl_b[e] - wl_a[e]).norm()/std::max(nW, 1);
            const double kpm = so.m_panel > 0.0 && lw > 0.0 ? 2.0*M_PI/(so.m_panel*lw) : 0.0;
            const std::vector<double> R = maruo_integral(U, we, k0, cb, g, rho, lx1 - lx0, so.m_range, so.m_order, 2, h2v, kpm, hd);
            r.raw = R[0];
            r.raw_fixed = R[1];
        }
        // the near field (pressure integration, coral_panel_rankine.h)
        if(near)
            for(int fixed = 1; fixed >= 0; --fixed)
            {
                struct comb {int p; Eigen::VectorXcd phi, q, v[3], gp[3];};
                std::vector<comb> cs;
                for(size_t a = 0; a < nd[iw].size(); ++a)
                {
                    const ndata &d = nd[iw][a];
                    Eigen::VectorXcd cv = Eigen::VectorXcd::Zero((int)d.col.size());
                    for(size_t c = 0; c < d.col.size(); ++c) cv(c) = d.col[c] < 0 ? cplx(1.0) : (fixed ? cplx(0.0) : r.xi(d.col[c]));
                    comb x;
                    x.p = whole ? 0 : (a == 0 ? 1 : -1);
                    x.phi = d.phi*cv; x.q = d.q*cv;
                    for(int k = 0; k < 3; ++k) {x.v[k] = d.v[k]*cv; x.gp[k] = d.gp[k]*cv;}
                    cs.push_back(x);
                }
                Eigen::Vector3cd xt = fixed ? Eigen::Vector3cd::Zero() : Eigen::Vector3cd(r.xi.head<3>());
                Eigen::Vector3cd al = fixed ? Eigen::Vector3cd::Zero() : Eigen::Vector3cd(r.xi.segment<3>(3));
                Vec3 refp = o.ref;
                // pair: the motions of ship A (xi_s + xi_a about ref) and of ship B (the mirror image of xi_s - xi_a, about
                // the mirrored ref), set per ship below
                const Eigen::VectorXcd mrr = (Eigen::VectorXd(6) << 1.0, -1.0, 1.0, -1.0, 1.0, -1.0).finished().cast<cplx>();
                Eigen::VectorXcd xA, xB;
                if(pair)
                {
                    xA = fixed ? Eigen::VectorXcd(Eigen::VectorXcd::Zero(6)) : Eigen::VectorXcd(r.xi.head<6>() + r.xi.tail<6>());
                    xB = fixed ? Eigen::VectorXcd(Eigen::VectorXcd::Zero(6)) : Eigen::VectorXcd(mrr.cwiseProduct(r.xi.head<6>() - r.xi.tail<6>()));
                }
                const bool flex = !fixed && nflex > 0 && r.xi.tail(nflex).cwiseAbs().maxCoeff() > 0.0;
                // the displacement of a hull point; with generalized modes dN: the change of n dS per dS, (div delta) n -
                // (grad delta)^T n of the modes' part, for the normal n there
                auto delta_n = [&](const Vec3 &x, const Vec3 &n, Eigen::Vector3cd *dN)
                {
                    const Eigen::Vector3cd dx = (x - refp).cast<cplx>();
                    Eigen::Vector3cd d = xt + ccross(al, dx);
                    if(dN) dN->setZero();
                    if(flex)
                        for(int q = 0; q < nflex; ++q)
                        {
                            Vec3 u; Mat3 G;
                            o.modes[q].displacement(x, u, G);
                            d += r.xi(6 + q)*u.cast<cplx>();
                            if(dN) *dN += r.xi(6 + q)*Vec3(G.trace()*n - G.transpose()*n).cast<cplx>();
                        }
                    return d;
                };
                auto delta = [&](const Vec3 &x) {return delta_n(x, Vec3::Zero(), nullptr);};
                // the fields of both halves (s = -1: the mirror image, a field of parity p takes p, vectors their y flipped)
                auto field = [&](int i, int sh, cplx &phi, cplx &q, Eigen::Vector3cd &v, Eigen::Vector3cd &gp)
                {
                    phi = 0.0; q = 0.0; v.setZero(); gp.setZero();
                    for(const comb &c : cs)
                    {
                        const double f = sh > 0 ? 1.0 : double(c.p);
                        phi += f*c.phi(i); q += f*c.q(i);
                        for(int k = 0; k < 3; ++k) {v(k) += f*c.v[k](i); gp(k) += f*c.gp[k](i);}
                    }
                    if(sh < 0) {v(1) = -v(1); gp(1) = -gp(1);}
                };
                double Fwl = 0.0, Fv2 = 0.0, Fdp = 0.0, Frot = 0.0;
                double sA[4] = {0.0, 0.0, 0.0, 0.0};      // pair: ship A's sums, kept while ship B's are made
                std::vector<Eigen::Vector4d> sW;          // ships: the sums of each
                for(int part = 0; part < (whole ? nsh : 2); ++part)
                {
                    // the half y > 0 and its mirror image; ships: one ship after the other, nothing mirrored
                    const int sh = whole || part == 0 ? 1 : -1;
                    if(whole)
                    {
                        xt = fixed ? Eigen::Vector3cd::Zero() : Eigen::Vector3cd(r.xi.segment<3>(6*part));
                        al = fixed ? Eigen::Vector3cd::Zero() : Eigen::Vector3cd(r.xi.segment<3>(6*part + 3));
                        refp = o.ships[part].ref;
                        Fwl = Fv2 = Fdp = Frot = 0.0;
                    }
                    auto mir = [&](const Vec3 &x) {return sh > 0 ? x : Vec3(x(0), -x(1), x(2));};
                    if(pair)
                    {
                        const Eigen::VectorXcd &xs = sh > 0 ? xA : xB;
                        xt = xs.head<3>(); al = xs.tail<3>();
                        refp = sh > 0 ? o.ref : Vec3(o.ref(0), -o.ref(1), o.ref(2));
                        if(sh < 0) {sA[0] = Fwl; sA[1] = Fv2; sA[2] = Fdp; sA[3] = Frot; Fwl = Fv2 = Fdp = Frot = 0.0;}
                    }
                    for(int i = 0; i < nH; ++i)
                    {
                        if(whole && hb[i] != part) continue;
                        cplx phi, q; Eigen::Vector3cd v, gp;
                        field(i, sh, phi, q, v, gp);
                        const panel &h = hull[i];
                        Eigen::Vector3cd dN;
                        const Eigen::Vector3cd dl = delta_n(mir(h.c), mir(h.n), &dN);
                        // not in the wedge between an overhang (the stern counter, as wl_min_nh) and the free surface, where the
                        // unsteady velocity of the linear solution is singular (wl_max_kz)
                        const bool wedge = U > 0.0 && std::hypot(h.n(0), h.n(1)) < o.wl_min_nh && h.n(2) < 0.0 && -r.k0*h.c(2) < o.wl_max_kz;
                        if(!wedge) Fv2 += 0.25*rho*v.squaredNorm()*h.n(0)*h.area;
                        Fdp += -0.5*std::real(dl.dot(gp))*h.n(0)*h.area;     // dot: conj of the first
                        if(o.hull_pressure && !fixed)
                            r.hull_p.push_back({sh > 0 ? h : mirrored_y(h), -rho*(-I*we*phi + q), -rho*g*dl(2)});
                        // the modes' turning of the normal with the first-order pressure (the rigid rotation's below)
                        if(flex) Frot += -0.5*std::real((-rho*(-I*we*phi + q) - rho*g*dl(2))*std::conj(dN(0)))*h.area;
                    }
                    for(int e = 0; e < nW; ++e)
                    {
                        const int i = wl_p[e];
                        if(whole && hb[i] != part) continue;
                        cplx phi, q; Eigen::Vector3cd v, gp;
                        field(i, sh, phi, q, v, gp);
                        const Vec3 c = mir(hull[i].c), xm = mir(Vec3(0.5*(wl_a[e] + wl_b[e])));
                        // the relative elevation: the hydrostatic part of delta . grad pbar only (with the double-body
                        // part, -rho delta . grad |W|^2/2, it grows without bound near the stagnation points as the mesh is
                        // refined; the steady wave is neglected as well)
                        const cplx p1 = -rho*(-I*we*phi + q);
                        const cplx P = p1 + (xm - c).cast<cplx>().dot(gp) - rho*g*delta(xm)(2);     // dot conjugates its first (real)
                        const bool used = !(U > 0.0 && std::hypot(hull[i].n(0), hull[i].n(1)) < o.wl_min_nh);
                        if(used) Fwl += -0.25*rho*g*std::norm(P/(rho*g))*wl_w[e];
                        if(!fixed)
                        {
                            // the relative elevation for the output (seakeeping_result::wl): the whole one and the incident
                            // wave's alone, exp(i k0 (x cos beta + y sin beta)) less the vertical motion
                            seakeeping_result::wl_point w;
                            w.x = xm; w.len = (wl_b[e] - wl_a[e]).norm(); w.weight = used ? wl_w[e] : 0.0;
                            w.nh = std::hypot(hull[i].n(0), hull[i].n(1));
                            w.zeta = P/(rho*g);
                            w.zeta_inc = std::exp(I*r.k0*(xm(0)*cb + xm(1)*sb)) - delta(xm)(2);
                            r.wl.push_back(w);
                        }
                    }
                    if(whole) sW.push_back(Eigen::Vector4d(Fwl, Fv2, Fdp, Frot));
                }
                if(whole)
                {
                    // per ship, with the rotation of its first-order force
                    for(int b = 0; b < nsh; ++b)
                    {
                        double rot = 0.0;
                        if(!fixed)
                        {
                            const Eigen::VectorXcd Fh = r.X + T*r.xi - C.cast<cplx>()*r.xi;
                            const Eigen::Vector3cd a = r.xi.segment<3>(6*b + 3);
                            const Eigen::Vector3cd F1p = Fh.segment<3>(6*b);
                            rot = 0.5*std::real(a(1)*std::conj(F1p(2)) - a(2)*std::conj(F1p(1)));
                        }
                        const Eigen::Vector4d pw(-sW[b](0), -sW[b](1), -sW[b](2), -(sW[b](3) + rot));
                        if(b == 0) {if(fixed) r.raw_near_fixed = pw.sum(); else {r.raw_near = pw.sum(); r.raw_near_parts = pw;}}
                        else {if(fixed) r.raw_near_fixed_b = pw.sum(); else {r.raw_near_b = pw.sum(); r.raw_near_parts_b = pw;}}
                    }
                    continue;
                }
                if(pair)
                {
                    // per ship: B's sums are in Fwl .. Frot, A's in sA; the rotation of each ship's first-order force
                    double rot[2] = {0.0, 0.0};
                    if(!fixed)
                    {
                        const Eigen::VectorXcd Fh = r.X + T*r.xi - C.cast<cplx>()*r.xi;
                        const Eigen::VectorXcd FA = Fh.head<6>() + Fh.tail<6>(), FB = mrr.cwiseProduct(Fh.head<6>() - Fh.tail<6>());
                        for(int b = 0; b < 2; ++b)
                        {
                            const Eigen::Vector3cd a = (b ? xB : xA).tail<3>();
                            const Eigen::Vector3cd F1p = (b ? FB : FA).head<3>();
                            rot[b] = 0.5*std::real(a(1)*std::conj(F1p(2)) - a(2)*std::conj(F1p(1)));
                        }
                    }
                    const Eigen::Vector4d pa(-sA[0], -sA[1], -sA[2], -(sA[3] + rot[0])), pb(-Fwl, -Fv2, -Fdp, -(Frot + rot[1]));
                    if(fixed) {r.raw_near_fixed = pa.sum(); r.raw_near_fixed_b = pb.sum();}
                    else {r.raw_near = pa.sum(); r.raw_near_parts = pa; r.raw_near_b = pb.sum(); r.raw_near_parts_b = pb;}
                    continue;
                }
                if(!fixed)
                {
                    // the first-order fluid force (pressure and buoyancy; the restraints' reaction on held modes),
                    // F1 = X + T xi - C xi. Not less the rotated buoyancy: -alpha x (0, 0, rho g V) in it belongs to the
                    // second-order rotation of the hull in its hydrostatic pressure, and the two cancel along x (left in it
                    // before coral 227, -rho g V mean(xi4 xi6) too much with roll and yaw free)
                    const Eigen::VectorXcd Fh = r.X + T*r.xi - C.cast<cplx>()*r.xi;
                    const Eigen::Vector3cd F1p = Fh.head<3>();
                    Frot += 0.5*std::real(al(1)*std::conj(F1p(2)) - al(2)*std::conj(F1p(1)));
                }
                if(o.near_body)
                {
                    // in the ship's axes (coral_panel_rankine.h): psi = phi + delta . W per parity of the half y > 0, the modes
                    // 1, 3, 5 with parity +1 and 2, 4, 6 with -1; no m-terms and no second derivatives of phi in the force
                    struct bcomb {int p; Eigen::VectorXcd pr; std::vector<Eigen::Vector3cd> gs, gp;};
                    std::vector<bcomb> bs;
                    for(const comb &c : cs)
                    {
                        const double e = c.p > 0 ? 1.0 : 0.0;
                        const Eigen::Vector3cd xp(e*xt(0), (1.0 - e)*xt(1), e*xt(2)), ap((1.0 - e)*al(0), e*al(1), (1.0 - e)*al(2));
                        bcomb b;
                        b.p = c.p; b.pr.resize(nH);
                        Eigen::VectorXcd ps(nH);
                        std::vector<Eigen::Vector3cd> dl(nH);
                        for(int i = 0; i < nH; ++i)
                        {
                            dl[i] = xp + ccross(ap, (hull[i].c - refp).cast<cplx>());
                            ps(i) = c.phi(i) + Wh[i].cast<cplx>().dot(dl[i]);           // dot conjugates its first (real)
                        }
                        b.gs = hull_gradient(ps, ps, ps, c.p);                         // tangential
                        for(int i = 0; i < nH; ++i)
                        {
                            const Eigen::Vector3cd n = hull[i].n.cast<cplx>(), W = Wh[i].cast<cplx>();
                            b.gs[i] += -I*we*n.dot(dl[i])*n;                            // dpsi/dn = n . d(delta)/dt
                            b.pr(i) = -rho*(-I*we*c.phi(i) + W.dot(b.gs[i]) + g*dl[i](2));
                        }
                        b.gp = hull_gradient(b.pr, b.pr, b.pr, c.p);
                        bs.push_back(b);
                    }
                    auto total = [&](int i, int sh, cplx &pr, Eigen::Vector3cd &gs, Eigen::Vector3cd &gp)
                    {
                        pr = 0.0; gs.setZero(); gp.setZero();
                        for(const bcomb &b : bs)
                        {
                            const double f = sh > 0 ? 1.0 : double(b.p);
                            pr += f*b.pr(i); gs += f*b.gs[i]; gp += f*b.gp[i];
                        }
                        if(sh < 0) {gs(1) = -gs(1); gp(1) = -gp(1);}
                    };
                    Eigen::Vector3cd F1 = Eigen::Vector3cd::Zero();
                    double Fq = 0.0, Fa = 0.0;
                    Fwl = 0.0;
                    for(int sh = 1; sh >= -1; sh -= 2)
                    {
                        auto mir = [&](const Vec3 &x) {return sh > 0 ? x : Vec3(x(0), -x(1), x(2));};
                        cplx pr; Eigen::Vector3cd gs, gp;
                        for(int i = 0; i < nH; ++i)
                        {
                            const panel &h = hull[i];
                            total(i, sh, pr, gs, gp);
                            const Eigen::Vector3cd dd = -I*we*delta(mir(h.c));
                            Fq += rho*(0.25*gs.squaredNorm() - 0.5*std::real(dd.dot(gs)))*h.n(0)*h.area;
                            Fa -= 0.5*rho*std::real(dd.dot(ccross(al, mir(Wh[i]).cast<cplx>())))*h.n(0)*h.area;
                            F1 -= pr*h.area*mir(h.n).cast<cplx>();
                        }
                        for(int e = 0; e < nW; ++e)
                        {
                            const int i = wl_p[e];
                            if(U > 0.0 && std::hypot(hull[i].n(0), hull[i].n(1)) < o.wl_min_nh) continue;
                            total(i, sh, pr, gs, gp);
                            const cplx P = pr + mir(Vec3(0.5*(wl_a[e] + wl_b[e]) - hull[i].c)).cast<cplx>().dot(gp);
                            Fwl -= 0.25*rho*g*std::norm(P/(rho*g))*wl_w[e];
                        }
                    }
                    // the force turned back: alpha x F1, its hydrostatic part -alpha x (0, 0, rho g V) cancelled by the second-order
                    // rotation as above
                    F1 += ccross(al, Eigen::Vector3cd(0.0, 0.0, rho*g*mesh.hydrostatics(0).volume));
                    Fv2 = Fq; Fdp = Fa;
                    Frot = 0.5*std::real(al(1)*std::conj(F1(2)) - al(2)*std::conj(F1(1)));
                }
                const double Rn = -(Fwl + Fv2 + Fdp + Frot);
                if(fixed) r.raw_near_fixed = Rn;
                else {r.raw_near = Rn; r.raw_near_parts = Eigen::Vector4d(-Fwl, -Fv2, -Fdp, -Frot);}
            }
        // the control surface (coral_panel_rankine.h)
        if(nCP > 0)
            for(int fixed = 1; fixed >= 0; --fixed)
            {
                struct comb {int p; Eigen::VectorXcd phi, v[3];};
                std::vector<comb> cs;
                for(size_t a = 0; a < cdt[iw].size(); ++a)
                {
                    const cdata &d = cdt[iw][a];
                    Eigen::VectorXcd cv = Eigen::VectorXcd::Zero((int)d.col.size());
                    for(size_t c = 0; c < d.col.size(); ++c) cv(c) = d.col[c] < 0 ? cplx(1.0) : (fixed ? cplx(0.0) : r.xi(d.col[c]));
                    comb x;
                    x.p = a == 0 ? 1 : -1;
                    x.phi = d.phi*cv;
                    for(int k = 0; k < 3; ++k) x.v[k] = d.v[k]*cv;
                    cs.push_back(x);
                }
                // the resistance from a box, sh = -1 its mirror image (a field of parity p takes p; the normal's and the
                // velocity's y both change sign, so their products do not)
                auto boxR = [&](const cbox &b, int sh, Eigen::Vector2d &parts)
                {
                    double Fv = 0.0, Fw = 0.0;
                    for(size_t a = 0; a < b.k.size(); ++a)
                    {
                        const int k = b.k[a];
                        const double Nx = b.nx[a], Ny = b.ny[a];
                        for(int m = 0; m < nCZ; ++m)
                        {
                            const int pt = cidx[k]*nCZ + m;
                            cplx phi = 0.0; Eigen::Vector3cd v = Eigen::Vector3cd::Zero();
                            for(const comb &c : cs)
                            {
                                const double f = sh > 0 ? 1.0 : double(c.p);
                                phi += f*c.phi(pt);
                                for(int q = 0; q < 3; ++q) v(q) += f*c.v[q](pt);
                            }
                            if(m == 0)
                            {
                                const cplx zeta = -(-I*we*phi + Wf[k](0)*v(0) + Wf[k](1)*v(1))/g;
                                const double WN = Wf[k](0)*Nx + Wf[k](1)*Ny;
                                Fw -= 0.25*rho*g*std::norm(zeta)*Nx + 0.5*rho*WN*std::real(zeta*std::conj(v(0)));
                            }
                            else
                            {
                                const cplx vN = v(0)*Nx + v(1)*Ny;
                                Fv += cw[m - 1]*(0.25*rho*v.squaredNorm()*Nx - 0.5*rho*std::real(v(0)*std::conj(vN)));
                            }
                        }
                    }
                    parts += Eigen::Vector2d(-Fv, -Fw);
                    return -(Fv + Fw);
                };
                Eigen::Vector2d pa = Eigen::Vector2d::Zero(), pb = pa, pg = pa;
                double Ra, Rb = 0.0, Rg = 0.0;
                if(pair)
                {
                    Ra = boxR(cbx[0], 1, pa); Rb = boxR(cbx[0], -1, pb);
                    Rg = boxR(cbx[1], 1, pg) + boxR(cbx[1], -1, pg);
                }
                else Ra = boxR(cbx[0], 1, pa) + boxR(cbx[0], -1, pa);
                if(fixed) {r.raw_ctrl_fixed = Ra; r.raw_ctrl_fixed_b = Rb; r.raw_ctrl_fixed_gap = Rg;}
                else {r.raw_ctrl = Ra; r.raw_ctrl_b = Rb; r.raw_ctrl_gap = Rg; r.raw_ctrl_parts = pa;}
                if(o.verbose)
                    std::printf("seakeeping (Rankine): control surface (%s): %.4g (volume %.4g, waterline %.4g)%s\n", fixed ? "fixed" : "free",
                                Ra, pa(0), pa(1), pair ? (", ship B " + std::to_string(Rb) + ", the gap " + std::to_string(Rg)).c_str() : "");
            }
        if(pair)
        {
            // from the parities (s, a) to the ships' modes: u = P (s, a), P = [I, I; R, -R] (R the mirror image's signs),
            // forces the same way: T_ships = P T P^-1, P^-1 = [I, R; I, -R]/2
            Eigen::MatrixXd P = Eigen::MatrixXd::Zero(12, 12), Pi = P;
            for(int j = 0; j < 6; ++j)
            {
                const double s = j%2 ? -1.0 : 1.0;
                P(j, j) = 1.0; P(j, 6 + j) = 1.0; P(6 + j, j) = s; P(6 + j, 6 + j) = -s;
                Pi(j, j) = 0.5; Pi(j, 6 + j) = 0.5*s; Pi(6 + j, j) = 0.5; Pi(6 + j, 6 + j) = -0.5*s;
            }
            const Eigen::MatrixXcd Tb = P.cast<cplx>()*T*Pi.cast<cplx>();
            r.A = Tb.real()/(we*we);
            r.B = Tb.imag()/we;
            r.M = P*r.M*Pi; r.C = P*r.C*Pi;
            r.X = (P.cast<cplx>()*r.X).eval();
            r.xi = (P.cast<cplx>()*r.xi).eval();
        }
        if(o.verbose)
            std::printf("seakeeping (Rankine): w0 %.4g we %.4g heave %.4g pitch %.4g Raw %.4g (fixed %.4g) near %.4g (fixed %.4g)\n", w0, we,
                        std::abs(r.xi(2)), std::abs(r.xi(4)), r.raw, r.raw_fixed, r.raw_near, r.raw_near_fixed);
    }
    return res;
}

void write_hull_pressure(const std::string &file, const seakeeping_result &r, double rho, double g)
{
    if(r.hull_p.empty()) throw std::runtime_error("hull pressure: none in this result (rankine_options::hull_pressure with the near field)");
    std::vector<panel> q;
    panel_field a{"p_abs", 1, {}}, f{"p_phase", 1, {}}, re{"p_re", 1, {}}, im{"p_im", 1, {}}, dr{"p_dyn_re", 1, {}}, di{"p_dyn_im", 1, {}};
    for(const auto &h : r.hull_p)
    {
        const cplx d = h.p/(rho*g), t = d + h.ph/(rho*g);
        q.push_back(h.q);
        a.v.push_back(std::abs(t)); f.v.push_back(std::arg(t)*180.0/M_PI);
        re.v.push_back(t.real()); im.v.push_back(t.imag());
        dr.v.push_back(d.real()); di.v.push_back(d.imag());
    }
    char t[240];
    std::snprintf(t, sizeof(t), "REEF3D::CORAL Rankine hull pressure p/(rho g) per unit wave amplitude, exp(-i we t), w0 %.6g we %.6g k0 %.6g", r.w0, r.we, r.k0);
    write_panel_fields(file, t, q, {a, f, re, im, dr, di});
}
}
