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

#include"coral/panel/coral_panel_solver.h"
#include"coral/panel/coral_panel_control.h"
#include"coral/panel/coral_panel_green.h"
#include"coral/panel/coral_panel_hmatrix.h"
#include<Eigen/Sparse>
#include<algorithm>
#include<chrono>
#include<cmath>
#include<fstream>
#include<iostream>
#include<map>
#include<memory>
#include<stdexcept>

namespace coral
{
namespace
{
    constexpr double pi = 3.14159265358979323846;
    // a x b for complex vectors (Eigen's cross conjugates its result for complex scalars)
    Eigen::Vector3cd ccross(const Eigen::Vector3cd &a, const Eigen::Vector3cd &b)
    {
        return Eigen::Vector3cd(a(1)*b(2) - a(2)*b(1), a(2)*b(0) - a(0)*b(2), a(0)*b(1) - a(1)*b(0));
    }
}

panel_solver::panel_solver(const panel_mesh &mesh, const panel_options &opt) : m(mesh), o(opt)
{
    N = m.size();
    nb = m.nbody();
    if(N < 1)
        throw std::runtime_error("coral::panel_solver: no panels");
    fd = o.depth > 0.0;
    if(o.solver == 1)
    {
        if(o.interaction || o.qtf_potential)
            throw std::runtime_error("coral::panel_solver: solver iterative not with interaction or qtf_potential (dense only)");
        o.symmetry_x = false;
    }
    for(const panel &q : m.p) ndamp += q.damp ? 1 : 0;
    if(ndamp > 0 && (o.solver == 1 || o.interaction || o.qtf_potential))
        throw std::runtime_error("coral::panel_solver: a damping patch of the free surface not with solver iterative, interaction or qtf_potential");
    if(o.fs_damping < 0.0 || (o.fs_damping > 0.0 && ndamp == 0))
        throw std::runtime_error("coral::panel_solver: fs_damping >= 0, with a damping patch (panel_mesh::add_damping)");
    if(fd)
        for(const panel &q : m.p)
            for(int k = 0; k < q.nv; ++k)
                if(q.v[k](2) < -o.depth*(1.0 + 1e-9))
                    throw std::runtime_error("coral::panel_solver: the mesh reaches below the sea bed (depth " + std::to_string(o.depth) + ")");
    if(o.w.empty())
        throw std::runtime_error("coral::panel_solver: no frequencies");
    for(double w : o.w)
        if(!(w > 0.0))
            throw std::runtime_error("coral::panel_solver: frequencies must be > 0");
    if(o.beta.empty())
        o.beta.push_back(0.0);
    o.name.resize(nb);
    for(int b = 0; b < nb; ++b)
        if(o.name[b].empty())
            o.name[b] = "body_" + std::to_string(b + 1);
    o.ref.resize(nb, Vec3::Zero());
    if(o.drift > 0 && nb > 1 && o.drift_method == 0)
        o.drift_method = 1;
    if(o.drift == 2 && ((int)o.mass.size() != nb || (int)o.cog.size() != nb || (int)o.inertia.size() != nb))
        throw std::runtime_error("coral::panel_solver: drift of free bodies needs mass, cog and inertia of each body");
    if((o.c_ext.size() && (o.c_ext.rows() != 6*nb || o.c_ext.cols() != 6*nb)) || (o.b_ext.size() && (o.b_ext.rows() != 6*nb || o.b_ext.cols() != 6*nb)))
        throw std::runtime_error("coral::panel_solver: c_ext and b_ext must be 6 nbody x 6 nbody");

    // the damping patch and the damping lid
    absorbs = o.fs_damping > 0.0;
    gap_R.assign(N, 0.0);
    for(int i = 0; i < N; ++i)
    {
        const panel &q = m.p[i];
        if(q.gap < 0.0) continue;
        gap.push_back(i);
        absorbs = absorbs || q.gap > 0.0;
        // int ln R dA about the centroid, over the triangles (c, v_k, v_k+1): int (r^2/2 ln r - r^2/4) dtheta, theta along the edge
        static const double gx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
        static const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
        double s = 0.0;
        for(int k = 0; k < q.nv; ++k)
        {
            const Vec3 a = q.v[k] - q.c, b = q.v[(k + 1) % q.nv] - q.c, e = b - a;
            const double cr = std::fabs(a(0)*b(1) - a(1)*b(0));       // = r^2 dtheta/ds with s from 0 to 1
            const int ns = 8;
            for(int t = 0; t < ns; ++t)
                for(int g = 0; g < 4; ++g)
                {
                    const double r2 = (a + e*((t + 0.5*(gx[g] + 1.0))/ns)).squaredNorm();
                    s += 0.5*gw[g]/ns*cr*(0.25*std::log(r2) - 0.25);
                }
        }
        gap_R[i] = std::exp(s/q.area);
    }
    if(!gap.empty())
    {
        Vec3 c = Vec3::Zero();
        double A = 0.0, d0 = 1e300;
        for(int i : gap) {c += m.p[i].area*m.p[i].c; A += m.p[i].area;}
        c /= A;
        for(int i : gap) d0 = std::min(d0, (m.p[i].c - c).norm());
        for(int i : gap)
            if((m.p[i].c - c).norm() <= d0 + 1e-6*std::sqrt(m.p[i].area)) gap_mid.push_back(i);
        if(o.solver == 1 || o.interaction || o.qtf_potential)
            throw std::runtime_error("coral::panel_solver: a gap lid not with solver iterative, interaction or qtf_potential");
    }

    // symmetry about y = 0 (and then also about x = 0): every panel has its mirror image (same body kind, area), none
    // in the plane
    rows.clear();
    mir.assign(N, -1);
    mirx.assign(N, -1);
    sym = symx = false;
    auto mirror = [&](int ax, std::vector<int> &mp)
    {
        double ext = 1.0;
        for(const panel &q : m.p) ext = std::max(ext, q.c.cwiseAbs().maxCoeff());
        const double tol = 1e-7*ext, cell = 1e-3*ext;
        const int bx = 1 - ax;          // bin along the other horizontal axis
        // panels binned; the mirror image searched in the neighbouring bins
        std::map<long long, std::vector<int>> bins;
        for(int i = 0; i < N; ++i) bins[(long long)std::floor(m.p[i].c(bx)/cell)].push_back(i);
        for(int i = 0; i < N; ++i)
        {
            const panel &q = m.p[i];
            if(std::fabs(q.c(ax)) < 1e3*tol) return false;
            Vec3 t = q.c; t(ax) = -t(ax);
            const long long b0 = (long long)std::floor(q.c(bx)/cell);
            int found = -1;
            for(long long b = b0 - 1; b <= b0 + 1 && found < 0; ++b)
            {
                auto it = bins.find(b);
                if(it == bins.end()) continue;
                for(int j : it->second)
                    if((m.p[j].c - t).norm() < 10.0*tol) {found = j; break;}
            }
            if(found < 0) return false;
            const panel &r = m.p[found];
            Vec3 nm = q.n; nm(ax) = -nm(ax);
            if(r.lid != q.lid || r.damp != q.damp || r.gap != q.gap || std::fabs(r.area - q.area) > 1e-6*q.area || (r.n - nm).norm() > 1e-6)
                return false;
            mp[i] = found;
        }
        return true;
    };
    if(o.symmetry)
    {
        sym = mirror(1, mir);
        if(sym && o.symmetry_x) symx = mirror(0, mirx);
        if(!sym) std::fill(mir.begin(), mir.end(), -1);
        if(!symx) std::fill(mirx.begin(), mirx.end(), -1);
        for(int i = 0; i < N && sym; ++i)
            if(m.p[i].c(1) > 0.0 && (!symx || m.p[i].c(0) > 0.0)) rows.push_back(i);
    }
    if(!sym)
        for(int i = 0; i < N; ++i) rows.push_back(i);

    const int nm = (int)o.modes.size();
    if(nm > 0 && (o.drift > 0 || o.qtf || o.interaction))
        throw std::runtime_error("coral::panel_solver: generalized modes not with drift, qtf or interaction");
    for(const flex_mode &q : o.modes)
        if(q.body < 0 || q.body >= nb || q.a.empty())
            throw std::runtime_error("coral::panel_solver: a generalized mode needs a body of the mesh and stations");
    nj = Eigen::MatrixXd::Zero(N, 6*nb + nm);
    for(int i = 0; i < N; ++i)
    {
        const panel &p = m.p[i];
        const int b = p.body;
        if(p.lid) continue;
        nj.block<1,3>(i, 6*b) = p.n.transpose();
        nj.block<1,3>(i, 6*b + 3) = (p.c - o.ref[b]).cross(p.n).transpose();
        // generalized modes: the mean of u . n over the panel (the triangles of the fan, edge midpoints)
        for(int q = 0; q < nm; ++q)
        {
            if(o.modes[q].body != b) continue;
            double s = 0.0, at = 0.0;
            for(int t = 1; t + 1 < p.nv; ++t)
            {
                const Vec3 &A = p.v[0], &B = p.v[t], &C = p.v[t + 1];
                const double ar = 0.5*(B - A).cross(C - A).norm();
                for(const Vec3 &x : {Vec3(0.5*(A + B)), Vec3(0.5*(B + C)), Vec3(0.5*(C + A))})
                {
                    Vec3 u; Mat3 G;
                    o.modes[q].displacement(x, u, G);
                    s += ar/3.0*u.dot(p.n);
                }
                at += ar;
            }
            nj(i, 6*nb + q) = at > 0.0 ? s/at : 0.0;
        }
    }
}

// D sigma = rhs, phi = S sigma; with the symmetry about y = 0 the rows are the panels with y > 0, the columns all
// panels: the symmetric and antisymmetric parts are solved separately on the half
template<class Mat> void panel_solver::solve_system(const Mat &S, const Mat &D, const Mat &rhs, Mat &sigma, Mat &phi) const
{
    using Sc = typename Mat::Scalar;
    if(!sym)
    {
        Eigen::PartialPivLU<Mat> lu(D);
        sigma = lu.solve(rhs);
        phi = S*sigma;
        return;
    }
    const int M = (int)rows.size(), nc = (int)rhs.cols();
    if(symx)
    {
        // four parities (px, py) about x = 0 and y = 0: sigma(mirror) = parity sigma
        sigma = Mat::Zero(N, nc);
        phi = Mat::Zero(N, nc);
        for(int px = 1; px >= -1; px -= 2)
            for(int py = 1; py >= -1; py -= 2)
            {
                Mat Dp(M, M), Sp(M, M), rp(M, nc);
                for(int a = 0; a < M; ++a)
                {
                    for(int b = 0; b < M; ++b)
                    {
                        const int j = rows[b], jy = mir[j], jx = mirx[j], jxy = mir[jx];
                        Dp(a, b) = D(a, j) + Sc(py)*D(a, jy) + Sc(px)*D(a, jx) + Sc(px*py)*D(a, jxy);
                        Sp(a, b) = S(a, j) + Sc(py)*S(a, jy) + Sc(px)*S(a, jx) + Sc(px*py)*S(a, jxy);
                    }
                    const int i = rows[a], iy = mir[i], ix = mirx[i], ixy = mir[ix];
                    rp.row(a) = Sc(0.25)*(rhs.row(i) + Sc(py)*rhs.row(iy) + Sc(px)*rhs.row(ix) + Sc(px*py)*rhs.row(ixy));
                }
                const Mat sp = Eigen::PartialPivLU<Mat>(Dp).solve(rp), pp = Sp*sp;
                for(int a = 0; a < M; ++a)
                {
                    const int i = rows[a], iy = mir[i], ix = mirx[i], ixy = mir[ix];
                    sigma.row(i) += sp.row(a); phi.row(i) += pp.row(a);
                    sigma.row(iy) += Sc(py)*sp.row(a); phi.row(iy) += Sc(py)*pp.row(a);
                    sigma.row(ix) += Sc(px)*sp.row(a); phi.row(ix) += Sc(px)*pp.row(a);
                    sigma.row(ixy) += Sc(px*py)*sp.row(a); phi.row(ixy) += Sc(px*py)*pp.row(a);
                }
            }
        return;
    }
    Mat Ds(M, M), Da(M, M), Ss(M, M), Sa(M, M), rs(M, nc), ra(M, nc);
    for(int a = 0; a < M; ++a)
    {
        for(int b = 0; b < M; ++b)
        {
            const int j = rows[b], jm = mir[j];
            Ds(a, b) = D(a, j) + D(a, jm);
            Da(a, b) = D(a, j) - D(a, jm);
            Ss(a, b) = S(a, j) + S(a, jm);
            Sa(a, b) = S(a, j) - S(a, jm);
        }
        const int i = rows[a], im = mir[i];
        rs.row(a) = Sc(0.5)*(rhs.row(i) + rhs.row(im));
        ra.row(a) = Sc(0.5)*(rhs.row(i) - rhs.row(im));
    }
    const Mat ss = Eigen::PartialPivLU<Mat>(Ds).solve(rs), sa = Eigen::PartialPivLU<Mat>(Da).solve(ra);
    const Mat ps = Ss*ss, pa = Sa*sa;
    sigma.resize(N, nc);
    phi.resize(N, nc);
    for(int a = 0; a < M; ++a)
    {
        const int i = rows[a], im = mir[i];
        sigma.row(i) = ss.row(a) + sa.row(a);
        sigma.row(im) = ss.row(a) - sa.row(a);
        phi.row(i) = ps.row(a) + pa.row(a);
        phi.row(im) = ps.row(a) - pa.row(a);
    }
}

template void panel_solver::solve_system<Eigen::MatrixXcd>(const Eigen::MatrixXcd&, const Eigen::MatrixXcd&, const Eigen::MatrixXcd&,
                                                           Eigen::MatrixXcd&, Eigen::MatrixXcd&) const;
template void panel_solver::solve_system<Eigen::MatrixXd>(const Eigen::MatrixXd&, const Eigen::MatrixXd&, const Eigen::MatrixXd&,
                                                          Eigen::MatrixXd&, Eigen::MatrixXd&) const;

void panel_solver::rankine()
{
    const int nrow = (int)rows.size();
    Sr.resize(nrow, N); Si.resize(nrow, N); Dr.resize(nrow, N); Di.resize(nrow, N);
    if(fd) {Sb.resize(nrow, N); Db.resize(nrow, N);}
    const double h = o.depth;
#pragma omp parallel for schedule(dynamic, 8)
    for(int a = 0; a < nrow; ++a)
    {
        const int i = rows[a];
        const Vec3 &x = m.p[i].c, &ni = m.p[i].n;
        const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0*h - x(2));
        for(int j = 0; j < N; ++j)
        {
            double s; Vec3 g;
            rankine_panel(m.p[j], x, i == j, s, g);
            Sr(a, j) = s;
            Dr(a, j) = ni.dot(g);
            // lid: the condition taken on the side opposite to n (below the lid, inside the body)
            if(i == j && m.p[i].lid)
                Dr(a, j) = -Dr(a, j);
            // 1/r1: the field point mirrored; d/dz changes sign
            rankine_panel(m.p[j], xm, false, s, g);
            Si(a, j) = s;
            Di(a, j) = ni(0)*g(0) + ni(1)*g(1) - ni(2)*g(2);
            // 1/r2: mirrored about the sea bed
            if(fd)
            {
                rankine_panel(m.p[j], xb, false, s, g);
                Sb(a, j) = s;
                Db(a, j) = ni(0)*g(0) + ni(1)*g(1) - ni(2)*g(2);
            }
        }
    }
}

// the Rankine parts of the rows as a hierarchical matrix (solver 1), the entries as rankine()'s
void panel_solver::rankine_h()
{
    const int M = (int)rows.size();
    const double h = o.depth;
    // S and D of panel j at panel i: v[0], v[1] with 1/r + 1/r1, v[2], v[3] with 1/r - 1/r1 (both with 1/r2)
    auto one = [&](int i, int j, double *v)
    {
        const Vec3 &x = m.p[i].c, &ni = m.p[i].n;
        double s; Vec3 g;
        rankine_panel(m.p[j], x, i == j, s, g);
        double sr = s, dr = ni.dot(g);
        // lid: the condition taken on the side opposite to n (below the lid, inside the body)
        if(i == j && m.p[i].lid) dr = -dr;
        rankine_panel(m.p[j], Vec3(x(0), x(1), -x(2)), false, s, g);
        const double si = s, di = ni(0)*g(0) + ni(1)*g(1) - ni(2)*g(2);
        if(fd)
        {
            rankine_panel(m.p[j], Vec3(x(0), x(1), -2.0*h - x(2)), false, s, g);
            sr += s;
            dr += ni(0)*g(0) + ni(1)*g(1) - ni(2)*g(2);
        }
        v[0] = sr + si; v[1] = dr + di; v[2] = sr - si; v[3] = dr - di;
    };
    std::vector<Vec3> c(M);
    std::vector<double> sz(M);
    for(int a = 0; a < M; ++a) {c[a] = m.p[rows[a]].c; sz[a] = m.p[rows[a]].size;}
    hmatrix_options ho;
    ho.eps = o.aca_eps;
    ho.eta = o.aca_eta;
    ho.leaf = o.aca_leaf;
    ho.mirror_y = sym;
    hr_ = std::make_shared<hmatrix>(c, c, sz, sym ? 8 : 4, [&](int a, int b, double *k)
    {
        const int i = rows[a], j = rows[b];
        if(!sym) {one(i, j, k); return;}
        double v[4], u[4];
        one(i, j, v);
        one(i, mir[j], u);
        for(int t = 0; t < 4; ++t) {k[t] = v[t] + u[t]; k[4 + t] = v[t] - u[t];}
    }, ho);
}

// D sigma = rhs, phi = S sigma as solve_system, by GMRES with the influence as hierarchical matrices: the Rankine parts
// (hr_), the wave part of this frequency (components 4 q + t: the parity q, t = 0 .. 3 Re S, Im S, Re D, Im D) or, for
// A_inf in finite depth, the far images from the centroids (2 q + t: S, D). The preconditioner of each parity: the sparse
// LU of the dense blocks (all matrices have the same blocks: the same points and options)
void panel_solver::solve_h(double omega, const fd_green *fg, bool ainf, const Eigen::MatrixXcd &rhs, Eigen::MatrixXcd &sigma,
                           Eigen::MatrixXcd &phi)
{
    using clk = std::chrono::steady_clock;
    const auto t0 = clk::now();
    auto secs = [&t0](){return std::chrono::duration<double>(clk::now() - t0).count();};
    const double K = omega*omega/o.g, h = o.depth;
    const double c4 = -1.0/(4.0*pi);
    const cplx I(0.0, 1.0);
    const int M = (int)rows.size(), nc = (int)rhs.cols(), np = sym ? 2 : 1;
    if(!hr_) rankine_h();
    std::vector<Vec3> c(M);
    std::vector<double> sz(M);
    for(int a = 0; a < M; ++a) {c[a] = m.p[rows[a]].c; sz[a] = m.p[rows[a]].size;}
    hmatrix_options ho;
    ho.eps = o.aca_eps;
    ho.eta = o.aca_eta;
    ho.leaf = o.aca_leaf;
    ho.mirror_y = sym;
    std::unique_ptr<hmatrix> hw, hx;
    if(!ainf)
    {
        // the wave part from the centroids
        auto one = [&](int i, int j, double *v)
        {
            cplx G; Eigen::Vector3cd gG;
            if(fd) fg->eval(m.p[i].c, m.p[j].c, G, gG);
            else wave_inf(K, m.p[i].c, m.p[j].c, G, gG);
            const cplx s = m.p[j].area*G, d = m.p[j].area*m.p[i].n.cast<cplx>().dot(gG);
            v[0] = s.real(); v[1] = s.imag(); v[2] = d.real(); v[3] = d.imag();
        };
        hw = std::make_unique<hmatrix>(c, c, sz, 4*np, [&](int a, int b, double *k)
        {
            const int i = rows[a], j = rows[b];
            if(!sym) {one(i, j, k); return;}
            double v[4], u[4];
            one(i, j, v);
            one(i, mir[j], u);
            for(int t = 0; t < 4; ++t) {k[t] = v[t] + u[t]; k[4 + t] = v[t] - u[t];}
        }, ho);
    }
    else if(fd)
    {
        // w -> infinity in depth h: the images beyond the three nearest, from the centroids (see solve_ainf)
        auto one = [&](int i, int j, double *v)
        {
            const Vec3 &x = m.p[i].c, &ni = m.p[i].n;
            const double zt = m.p[j].c(2);
            const double dx = x(0) - m.p[j].c(0), dy = x(1) - m.p[j].c(1), R2 = dx*dx + dy*dy;
            double s = 0.0; Vec3 g = Vec3::Zero();
            for(int n = -40; n <= 40; ++n)
            {
                const double zc[4] = {zt + 4*h*n, -zt + 4*h*n, -zt - 2*h + 4*h*n, zt + 2*h + 4*h*n};
                const double sg[4] = {1.0, -1.0, 1.0, -1.0};
                for(int t = 0; t < 4; ++t)
                {
                    if(n == 0 && t < 3) continue;
                    const double dz = x(2) - zc[t], r = std::sqrt(R2 + dz*dz), r3 = r*r*r;
                    s += sg[t]/r;
                    g -= sg[t]*Vec3(dx, dy, dz)/r3;
                }
            }
            v[0] = m.p[j].area*s; v[1] = m.p[j].area*ni.dot(g);
        };
        hx = std::make_unique<hmatrix>(c, c, sz, 2*np, [&](int a, int b, double *k)
        {
            const int i = rows[a], j = rows[b];
            if(!sym) {one(i, j, k); return;}
            double v[2], u[2];
            one(i, j, v);
            one(i, mir[j], u);
            for(int t = 0; t < 2; ++t) {k[t] = v[t] + u[t]; k[2 + t] = v[t] - u[t];}
        }, ho);
    }
    // w -> infinity: no sources on the lids (see solve_ainf)
    std::vector<char> off(M, 0);
    for(int a = 0; a < M && ainf; ++a) off[a] = m.p[rows[a]].lid;
    const double tb = secs();
    sigma = Eigen::MatrixXcd::Zero(N, nc);
    phi = Eigen::MatrixXcd::Zero(N, nc);
    int its = 0;
    long nnz = 0;
    for(int q = 0; q < np; ++q)
    {
        const double py = q == 0 ? 1.0 : -1.0;
        // the part of this parity of the right-hand sides; the columns without one are left out
        Eigen::MatrixXcd rp(M, nc);
        for(int a = 0; a < M; ++a)
        {
            const int i = rows[a];
            if(sym) rp.row(a) = 0.5*(rhs.row(i) + py*rhs.row(mir[i]));
            else rp.row(a) = rhs.row(i);
        }
        std::vector<int> cols;
        for(int k = 0; k < nc; ++k)
            if(rp.col(k).norm() > 1.0e-12*std::max(rhs.col(k).norm(), 1.0e-300)) cols.push_back(k);
        if(cols.empty()) continue;
        Eigen::MatrixXcd rq(M, cols.size());
        for(std::size_t k = 0; k < cols.size(); ++k) rq.col(k) = rp.col(cols[k]);
        const int cS = 4*q + (ainf ? 2 : 0), cD = cS + 1;
        // S or D (t = 0, 1) of this parity times X
        auto mul = [&](int t, const Eigen::MatrixXcd &X)
        {
            Eigen::MatrixXcd Y = c4*hr_->apply(cS + t, X);
            if(hw)
            {
                const auto w = hw->apply(std::vector<int>{4*q + 2*t, 4*q + 2*t + 1}, X);
                Y += c4*(w[0] + I*w[1]);
            }
            if(hx) Y += c4*hx->apply(2*q + t, X);
            return Y;
        };
        const cplx_block_operator Aop = [&](const Eigen::MatrixXcd &X, Eigen::MatrixXcd &Y)
        {
            Y = mul(1, X);
            for(int a = 0; a < M; ++a) if(off[a]) Y.row(a) = X.row(a);
        };
        std::vector<Eigen::Triplet<cplx>> mt;
        hr_->near_field([&](int i, int j, const double *k) {if(!off[i]) mt.push_back({i, j, cplx(c4*k[cD])});});
        if(hw) hw->near_field([&](int i, int j, const double *k) {mt.push_back({i, j, c4*cplx(k[4*q + 2], k[4*q + 3])});});
        if(hx) hx->near_field([&](int i, int j, const double *k) {if(!off[i]) mt.push_back({i, j, cplx(c4*k[2*q + 1])});});
        for(int a = 0; a < M; ++a) if(off[a]) mt.push_back({a, a, cplx(1.0)});
        Eigen::SparseMatrix<cplx> Mn(M, M);
        Mn.setFromTriplets(mt.begin(), mt.end());
        mt.clear();
        nnz = std::max(nnz, (long)Mn.nonZeros());
        Eigen::SparseLU<Eigen::SparseMatrix<cplx>, Eigen::COLAMDOrdering<int>> plu;
        plu.analyzePattern(Mn);
        plu.factorize(Mn);
        if(plu.info() != Eigen::Success) throw std::runtime_error("coral::panel_solver: the near-field preconditioner is singular");
        const cplx_block_operator Pop = [&](const Eigen::MatrixXcd &X, Eigen::MatrixXcd &Y) {Y = plu.solve(X);};
        Eigen::MatrixXcd sp;
        const auto gr = gmres(Aop, Pop, rq, sp, o.gmres_tol, o.gmres_restart, o.gmres_maxit);
        for(const gmres_result &r1 : gr)
        {
            if(!r1.converged)
                throw std::runtime_error("coral::panel_solver: GMRES did not converge (residual " + std::to_string(r1.residual)
                                         + " after " + std::to_string(r1.iterations) + " iterations)");
            its = std::max(its, r1.iterations);
        }
        const Eigen::MatrixXcd pp = mul(0, sp);
        for(int a = 0; a < M; ++a)
        {
            const int i = rows[a];
            for(std::size_t k = 0; k < cols.size(); ++k)
            {
                sigma(i, cols[k]) += sp(a, k);
                phi(i, cols[k]) += pp(a, k);
                if(sym) {sigma(mir[i], cols[k]) += py*sp(a, k); phi(mir[i], cols[k]) += py*pp(a, k);}
            }
        }
    }
    if(o.verbose)
    {
        const hmatrix *hv = hw ? hw.get() : hx.get();
        std::cout << "CORAL panel: iterative" << (ainf ? " (A_inf)" : "") << ": H-matrix stored " << hr_->ratio() << " (Rankine)";
        if(hv) std::cout << " " << hv->ratio() << (hw ? " (wave)" : " (images)");
        std::cout << " of dense, max rank " << std::max(hr_->max_rank(), hv ? hv->max_rank() : 0) << "; preconditioner " << nnz
                  << " near entries, GMRES at most " << its << " iterations; influence " << tb << " s, solve " << secs() - tb
                  << " s" << std::endl;
    }
}

void panel_solver::hydrostatics(hydro_db &db) const
{
    const double rg = o.rho*o.g;
    for(int b = 0; b < nb; ++b)
    {
        const panel_hydrostatics h = m.hydrostatics(b);
        const Vec3 &r = o.ref[b];
        db.body[b].name = o.name[b];
        db.body[b].ref = r;
        db.body[b].volume = h.volume;
        db.body[b].cob = h.cob;
        db.body[b].has_cob = true;
        // waterplane moments about the reference point
        const double A = h.awp;
        const double sx = h.sx - r(0)*A, sy = h.sy - r(1)*A;
        const double sxx = h.sxx - 2.0*r(0)*h.sx + r(0)*r(0)*A;
        const double syy = h.syy - 2.0*r(1)*h.sy + r(1)*r(1)*A;
        const double sxy = h.sxy - r(0)*h.sy - r(1)*h.sx + r(0)*r(1)*A;
        const double V = h.volume;
        auto C = db.C.block<6,6>(6*b, 6*b);
        C.setZero();
        C(2,2) = rg*A;
        C(2,3) = C(3,2) = rg*sy;
        C(2,4) = C(4,2) = -rg*sx;
        C(3,3) = rg*(syy + V*(h.cob(2) - r(2)));
        C(4,4) = rg*(sxx + V*(h.cob(2) - r(2)));
        C(3,4) = C(4,3) = -rg*sxy;
        C(3,5) = -rg*V*(h.cob(0) - r(0));
        C(4,5) = -rg*V*(h.cob(1) - r(1));
    }
    // generalized modes: the pressure's restoring with the shapes moving with the body's material (flex_restoring,
    // coral_panel_modes.h), for the pairs with a generalized mode
    const int nm = (int)o.modes.size(), n6 = 6*nb;
    if(nm == 0) return;
    for(int q = 0; q < nm; ++q)
    {
        db.mode[q].name = o.modes[q].name.empty() ? "mode" + std::to_string(q + 1) : o.modes[q].name;
        db.mode[q].body = o.modes[q].body;
        db.mode[q].frequency = o.modes[q].frequency;
        db.mode[q].mass = o.modes[q].mass;
    }
    for(int b = 0; b < nb; ++b)
    {
        std::vector<int> md;                     // the modes on this body: its six, then its generalized ones
        std::vector<const flex_mode*> fm;
        for(int d = 0; d < 6; ++d) md.push_back(6*b + d);
        for(int q = 0; q < nm; ++q) if(o.modes[q].body == b) {md.push_back(n6 + q); fm.push_back(&o.modes[q]);}
        if(fm.empty()) continue;
        MatX Cf = flex_restoring(m, b, o.ref[b], fm, rg);
        if(o.mode_mass > 0.0) Cf.bottomRightCorner(fm.size(), fm.size()) += flex_geometric(m, b, fm, rg, o.g, o.mode_mass, o.mode_zg);
        for(size_t a = 0; a < md.size(); ++a)
            for(size_t c = 0; c < md.size(); ++c)
                if(a >= 6 || c >= 6) db.C(md[a], md[c]) += Cf(a, c);
    }
}

// the influence matrices of the rows (Rankine parts precomputed, the wave part at this frequency)
void panel_solver::influence(double omega, const fd_green *fg, Eigen::MatrixXcd &S, Eigen::MatrixXcd &D) const
{
    const double K = omega*omega/o.g;
    const double c4 = -1.0/(4.0*pi);
    const int nrow = (int)rows.size();
    S.resize(nrow, N); D.resize(nrow, N);
    auto green = [&](const Vec3 &x, const Vec3 &xi, cplx &G, Eigen::Vector3cd &gG, Eigen::Vector3cd &gGt)
    {
        if(fd)
            fg->eval(x, xi, G, gG, &gGt);
        else
        {
            wave_inf(K, x, xi, G, gG);
            gGt << -gG(0), -gG(1), gG(2);
        }
    };
    // a panel's own wave part: from its centroid; on the free surface (gap lid) at the distance of its mean
    auto own = [&](int i) {return m.p[i].gap < 0.0 ? m.p[i].c : Vec3(m.p[i].c + Vec3(gap_R[i], 0.0, 0.0));};
    auto rs = [&](int a, int j) {return Sr(a, j) + Si(a, j) + (fd ? Sb(a, j) : 0.0);};
    auto rd = [&](int a, int j) {return Dr(a, j) + Di(a, j) + (fd ? Db(a, j) : 0.0);};
    if(!sym)
    {
        // the wave part from the centroids, symmetric in the two points (G(x_j, xi_i) = G(x_i, xi_j), its gradient with
        // respect to x_j is the gradient with respect to the second point)
#pragma omp parallel for schedule(dynamic, 4)
        for(int i = 0; i < N; ++i)
        {
            const panel &pi_ = m.p[i];
            for(int j = i; j < N; ++j)
            {
                const panel &pj = m.p[j];
                cplx G; Eigen::Vector3cd gG, gGt;
                green(pi_.c, i == j ? own(i) : pj.c, G, gG, gGt);
                S(i, j) = c4*(rs(i, j) + pj.area*G);
                D(i, j) = c4*(rd(i, j) + pj.area*pi_.n.cast<cplx>().dot(gG));
                if(j != i)
                {
                    S(j, i) = c4*(rs(j, i) + pi_.area*G);
                    D(j, i) = c4*(rd(j, i) + pi_.area*pj.n.cast<cplx>().dot(gGt));
                }
            }
        }
    }
    else if(symx)
    {
        // a quarter of the panels (x > 0, y > 0) as rows, all panels as columns
#pragma omp parallel for schedule(dynamic, 4)
        for(int a = 0; a < nrow; ++a)
        {
            const panel &pi_ = m.p[rows[a]];
            for(int j = 0; j < N; ++j)
            {
                const panel &pj = m.p[j];
                cplx G; Eigen::Vector3cd gG, gGt;
                green(pi_.c, rows[a] == j ? own(j) : pj.c, G, gG, gGt);
                S(a, j) = c4*(rs(a, j) + pj.area*G);
                D(a, j) = c4*(rd(a, j) + pj.area*pi_.n.cast<cplx>().dot(gG));
            }
        }
    }
    else
    {
        // half of the panels (y > 0, rows); for rows a <= b (panels i, j) G(x_i, xi_j) and G(x_i, xi_j') give the entries
        // (i, j), (i, j'), (j, i) and (j, i'): G(x_j, xi_i') = G(x_i, xi_j'), its gradient with respect to x_j the mirrored
        // gradient with respect to xi_j'
        const int M = nrow;
#pragma omp parallel for schedule(dynamic, 4)
        for(int a = 0; a < M; ++a)
        {
            const int i = rows[a], im = mir[i];
            const panel &pi_ = m.p[i];
            for(int b = a; b < M; ++b)
            {
                const int j = rows[b], jm = mir[j];
                const panel &pj = m.p[j], &pjm = m.p[jm];
                cplx G1, G2; Eigen::Vector3cd g1, g1t, g2, g2t;
                green(pi_.c, i == j ? own(i) : pj.c, G1, g1, g1t);
                green(pi_.c, pjm.c, G2, g2, g2t);
                S(a, j) = c4*(rs(a, j) + pj.area*G1);
                D(a, j) = c4*(rd(a, j) + pj.area*pi_.n.cast<cplx>().dot(g1));
                S(a, jm) = c4*(rs(a, jm) + pjm.area*G2);
                D(a, jm) = c4*(rd(a, jm) + pjm.area*pi_.n.cast<cplx>().dot(g2));
                if(b != a)
                {
                    const Eigen::Vector3cd g2m(g2t(0), -g2t(1), g2t(2));
                    S(b, i) = c4*(rs(b, i) + pi_.area*G1);
                    D(b, i) = c4*(rd(b, i) + pi_.area*pj.n.cast<cplx>().dot(g1t));
                    S(b, im) = c4*(rs(b, im) + pi_.area*G2);
                    D(b, im) = c4*(rd(b, im) + pi_.area*pj.n.cast<cplx>().dot(g2m));
                }
            }
        }
    }
    // the rows of the damping lid: sigma + i eps K S sigma
    if(!gap.empty())
        for(int a = 0; a < nrow; ++a)
        {
            const double eps = m.p[rows[a]].gap;
            if(eps < 0.0) continue;
            D.row(a) = cplx(0.0, eps*K)*S.row(a);
            D(a, rows[a]) += 1.0;
        }
}

void panel_solver::solve_frequency(double omega, hydro_db &db, int k)
{
    const double K = omega*omega/o.g;
    const int nr = (int)nj.cols(), nh = (int)o.beta.size();
    Eigen::MatrixXcd S, D;
    const double c4 = -1.0/(4.0*pi);
    std::unique_ptr<fd_green> fg;
    if(fd)
    {
        fg = std::make_unique<fd_green>(K, o.depth);
        // the control surface: many field points, at distances up to its radius plus the extent of the mesh
        double ext = 0.0, x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
        for(const panel &q : m.p) {x0 = std::min(x0, q.c(0)); x1 = std::max(x1, q.c(0)); y0 = std::min(y0, q.c(1)); y1 = std::max(y1, q.c(1));}
        if(N > 0) ext = std::hypot(x1 - x0, y1 - y0);
        if(o.qtf_potential) fg->tabulate((1.0 + o.qtf_fs_radius)*ext + 1e-6*o.depth);
        else if(o.drift_method >= 3) fg->tabulate((1.0 + 0.5*o.drift_control)*ext + 1e-6*o.depth);
        else if(N > 300) fg->tabulate();
    }
    const double kw = fd ? fg->k0 : K;      // wave number
    if(o.solver != 1) influence(omega, fg.get(), S, D);

    // right-hand sides: radiation n_j, diffraction -dphi_I/dn
    Eigen::MatrixXcd rhs(N, nr + nh), phiI(N, nh);
    rhs.leftCols(nr) = nj.cast<cplx>();
    const cplx I(0.0, 1.0);
    for(int h = 0; h < nh; ++h)
    {
        const double cb = std::cos(o.beta[h]), sb = std::sin(o.beta[h]);
        for(int i = 0; i < N; ++i)
        {
            const Vec3 &c = m.p[i].c, &n = m.p[i].n;
            if(m.p[i].gap >= 0.0)
            {
                phiI(i, h) = -I*o.g/omega*std::exp(I*kw*(c(0)*cb + c(1)*sb));
                rhs(i, nr + h) = cplx(0.0, -m.p[i].gap*K)*phiI(i, h);
                continue;
            }
            if(m.p[i].lid && !m.p[i].damp)
            {
                phiI(i, h) = 0.0;
                rhs(i, nr + h) = 0.0;
                continue;
            }
            // phi_I = -i g/w cosh k(z + h)/cosh kh exp(i k (x cos beta + y sin beta)), infinite depth exp(kz)
            double fz = std::exp(kw*c(2)), tz = 1.0;
            if(fd)
            {
                const double e1 = std::exp(-2.0*kw*(c(2) + o.depth)), e2 = std::exp(-2.0*kw*o.depth);
                fz *= (1.0 + e1)/(1.0 + e2);
                tz = (1.0 - e1)/(1.0 + e1);    // tanh k(z + h)
            }
            const cplx p = -I*o.g/omega*fz*std::exp(I*kw*(c(0)*cb + c(1)*sb));
            phiI(i, h) = p;
            rhs(i, nr + h) = -p*(I*kw*cb*n(0) + I*kw*sb*n(1) + kw*tz*n(2));
            // damping patch: sigma + i eps K (phi + phi_I) = 0
            if(m.p[i].damp) rhs(i, nr + h) = -I*o.fs_damping*K*p;
        }
    }
    if(ndamp > 0)
        for(int a = 0; a < (int)rows.size(); ++a)
        {
            const int i = rows[a];
            if(!m.p[i].damp) continue;
            D.row(a) = I*o.fs_damping*K*S.row(a);
            D(a, i) += 1.0;
        }

    Eigen::MatrixXcd sigma, phi;
    if(o.solver == 1) solve_h(omega, fg.get(), false, rhs, sigma, phi);
    else solve_system(S, D, rhs, sigma, phi);

    // integrals int phi n_i dS
    Eigen::MatrixXd nA = nj;
    for(int i = 0; i < N; ++i)
        nA.row(i) *= m.p[i].area;
    const Eigen::MatrixXcd Fr = nA.transpose().cast<cplx>()*phi.leftCols(nr);
    db.A[k] = -o.rho*Fr.real();
    db.B[k] = -o.rho*omega*Fr.imag();
    for(int h = 0; h < nh; ++h)
    {
        const Eigen::VectorXcd Fx = -I*omega*o.rho*(nA.transpose().cast<cplx>()*(phiI.col(h) + phi.col(nr + h)));
        db.X[k][h] = Fx.conjugate();    // exp(i w t)
    }
    if(!o.probes.empty())
    {
        // eta = i w/g phi (exp(-i w t)): radiation per unit displacement (the velocity -i w), diffraction with the
        // incident wave; conjugated to exp(i w t)
        std::vector<Eigen::MatrixXcd> out;
        const bool far = o.qtf_fs_far;
        o.qtf_fs_far = false;              // every point directly
        field(K, fg.get(), sigma, o.probes, out);
        o.qtf_fs_far = far;
        Eigen::MatrixXcd e = out[0];
        e.leftCols(nr) *= K;
        for(int h = 0; h < nh; ++h)
            for(int a = 0; a < (int)o.probes.size(); ++a)
                e(a, nr + h) = I*omega/o.g*e(a, nr + h) + std::exp(I*kw*(o.probes[a](0)*std::cos(o.beta[h]) + o.probes[a](1)*std::sin(o.beta[h])));
        if((int)probe_eta.size() <= k) probe_eta.resize(k + 1);
        probe_eta[k] = e.conjugate();
    }
    sigma_rad = sigma.leftCols(nr);
    sigma_dif = sigma.rightCols(nh);
    phi_rad = phi.leftCols(nr);
    phi_dif = phi.rightCols(nh);
    if(o.drift > 0)
        drift(omega, kw, fg.get(), sigma, phi, phiI, db, k);
    // the elevation in the gap: eta = i w/g phi
    if(!gap.empty())
        for(int h = 0; h < (o.gap_pairs ? nh/2 : nh); ++h)
        {
            gap_elevation e;
            e.w = omega; e.beta = o.beta[h];
            const int ns = o.drift == 2 ? 2 : 1;
            for(int s = 0; s < ns; ++s)
            {
                auto eta = [&](int i) -> cplx
                {
                    cplx p = phiI(i, h) + phi(i, nr + h);
                    if(s == 1) p -= I*omega*(phi.row(i).head(6*nb)*rao.col(h))(0);
                    if(o.gap_pairs)
                    {
                        p += phiI(i, h + nh/2) + phi(i, nr + h + nh/2);
                        if(s == 1) p -= I*omega*(phi.row(i).head(6*nb)*rao.col(h + nh/2))(0);
                    }
                    return I*omega/o.g*p;
                };
                double A = 0.0;
                cplx mid = 0.0;
                for(int i : gap)
                {
                    const double a = std::abs(eta(i));
                    e.mean[s] += a*m.p[i].area; e.max[s] = std::max(e.max[s], a); A += m.p[i].area;
                }
                for(int i : gap_mid) mid += eta(i)/(double)gap_mid.size();
                e.mean[s] /= A;
                e.mid[s] = std::abs(mid);
            }
            gap_eta.push_back(e);
        }
}

void panel_solver::write_gap(const std::string &file) const
{
    std::ofstream f(file);
    if(!f) throw std::runtime_error("coral::panel_solver: cannot write " + file);
    const int ns = o.drift == 2 ? 2 : 1;
    f<<"# elevation on the gap lid per unit wave amplitude (|eta|): the mean over the lid, the largest, at its middle; the hulls held"
     <<(ns == 2 ? ", then the hulls in their motions" : "")<<"\n# w [rad/s]  heading [deg]  mean  max  middle"
     <<(ns == 2 ? "  mean_free  max_free  middle_free" : "")<<"\n";
    for(const gap_elevation &e : gap_eta)
    {
        f<<e.w<<" "<<e.beta*180.0/pi;
        for(int s = 0; s < ns; ++s) f<<" "<<e.mean[s]<<" "<<e.max[s]<<" "<<e.mid[s];
        f<<"\n";
    }
}

void panel_solver::drift(double omega, double kw, const fd_green *fg, const Eigen::MatrixXcd &sigma,
                         const Eigen::MatrixXcd &phi, const Eigen::MatrixXcd &phiI, hydro_db &db, int k)
{
    const int nr = 6*nb, nh = (int)o.beta.size(), nd = 6*nb;
    const double K = omega*omega/o.g, h = o.depth;
    const cplx I(0.0, 1.0);
    const double c4 = -1.0/(4.0*pi);

    // motions (exp(-i w t)): [C + C_g + c_ext - w^2 (M + A) - i w (B + b_ext)] xi = X
    rao = Eigen::MatrixXcd::Zero(nd, nh);
    MatX Mm = MatX::Zero(nd, nd), Cg = MatX::Zero(nd, nd);
    if(o.drift == 2)
    {
        for(int b = 0; b < nb; ++b)
        {
            const double mb = o.mass[b];
            const Vec3 r = o.cog[b] - o.ref[b];
            Mat3 rx; rx << 0, -r(2), r(1), r(2), 0, -r(0), -r(1), r(0), 0;
            Mm.block<3,3>(6*b, 6*b) = mb*Mat3::Identity();
            Mm.block<3,3>(6*b, 6*b + 3) = -mb*rx;
            Mm.block<3,3>(6*b + 3, 6*b) = mb*rx;
            Mm.block<3,3>(6*b + 3, 6*b + 3) = o.inertia[b] - mb*rx*rx;
            // weight about the reference point (WAMIT's convention)
            Cg(6*b + 3, 6*b + 3) = Cg(6*b + 4, 6*b + 4) = -mb*o.g*r(2);
            Cg(6*b + 3, 6*b + 5) = mb*o.g*r(0);
            Cg(6*b + 4, 6*b + 5) = mb*o.g*r(1);
        }
        Eigen::MatrixXcd Z = (db.C + Cg - omega*omega*(Mm + db.A[k])).cast<cplx>() - I*omega*db.B[k].cast<cplx>();
        if(o.c_ext.size()) Z += o.c_ext.cast<cplx>();
        if(o.b_ext.size()) Z -= I*omega*o.b_ext.cast<cplx>();
        Eigen::PartialPivLU<Eigen::MatrixXcd> lu(Z);
        for(int j = 0; j < nh; ++j)
            rao.col(j) = lu.solve(Eigen::VectorXcd(db.X[k][j].conjugate()));
    }
    // the disturbance: diffraction + radiation with the body velocities -i w xi
    const Eigen::MatrixXcd st = sigma.rightCols(nh) + sigma.leftCols(nr)*(-I*omega*rao);
    const Eigen::MatrixXcd ps = phi.rightCols(nh) + phi.leftCols(nr)*(-I*omega*rao);

    // the propagating mode: C0f and the depth function f(zeta)
    double C0f = K, Cgr = 0.5*o.g/omega;
    const double kk = kw;
    if(fd)
    {
        const double e2 = std::exp(-2.0*kk*h);
        const double dk2 = kk*kk*4.0*e2/((1.0 + e2)*(1.0 + e2));
        C0f = kk*kk/(dk2*h + K);
        Cgr = 0.5*omega/kk*(1.0 + 4.0*kk*h*e2/(1.0 - e2*e2));      // 2kh/sinh 2kh
    }
    auto fz = [&](double z)
    {
        if(!fd) return std::exp(kk*z);
        return std::exp(kk*z)*(1.0 + std::exp(-2.0*kk*(z + h)))/(1.0 + std::exp(-2.0*kk*h));
    };
    const double cph = omega/kk;
    // the damping lid dphi/dz = K (1 + i eps) phi is a pressure p = rho w eps phi on the free surface eta = i w/g phi (to
    // the first order in eps): <p grad eta> per area on the water, and its moment about z (r from the reference point)
    auto lid_force = [&](double K_, double eps, const cplx &p, const Eigen::Vector3cd &v, const Vec3 &r) -> Vec3
    {
        const double f = -0.5*o.rho*K_*eps, fx = f*(std::conj(p)*v(0)).imag(), fy = f*(std::conj(p)*v(1)).imag();
        return Vec3(fx, fy, r(0)*fy - r(1)*fx);
    };

    // the total first-order potential (incident, diffraction, radiation with the motions) and its gradient at points of the
    // water, [a nh + heading]
    auto field_at = [&](const std::vector<control_point> &pts, std::vector<cplx> &pv, std::vector<Eigen::Vector3cd> &gvv)
    {
        const int np_ = (int)pts.size();
        pv.assign((size_t)np_*nh, 0.0);
        gvv.assign((size_t)np_*nh, Eigen::Vector3cd::Zero());
#pragma omp parallel for schedule(dynamic, 8)
        for(int a = 0; a < np_; ++a)
        {
            const Vec3 &x = pts[a].x;
            const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0*h - x(2));
            std::vector<cplx> p0(nh, 0.0);
            std::vector<Eigen::Vector3cd> g0(nh, Eigen::Vector3cd::Zero());
            for(int j = 0; j < N; ++j)
            {
                const panel &q = m.p[j];
                double s1, s2, s3 = 0.0; Vec3 g1, g2, g3 = Vec3::Zero();
                rankine_panel(q, x, false, s1, g1);
                rankine_panel(q, xm, false, s2, g2);
                g2(2) = -g2(2);
                if(fd) {rankine_panel(q, xb, false, s3, g3); g3(2) = -g3(2);}
                cplx G; Eigen::Vector3cd gW;
                if(fd) fg->eval(x, q.c, G, gW);
                else wave_inf(K, x, q.c, G, gW);
                const cplx pt = s1 + s2 + s3 + q.area*G;
                const Eigen::Vector3cd gt = (g1 + g2 + g3).cast<cplx>() + q.area*gW;
                for(int hh = 0; hh < nh; ++hh)
                {
                    p0[hh] += c4*st(j, hh)*pt;
                    g0[hh] += c4*st(j, hh)*gt;
                }
            }
            for(int hh = 0; hh < nh; ++hh)
            {
                const double cb = std::cos(o.beta[hh]), sb = std::sin(o.beta[hh]);
                double tz = 1.0;
                if(fd)
                {
                    const double e1 = std::exp(-2.0*kk*(x(2) + h));
                    tz = (1.0 - e1)/(1.0 + e1);
                }
                const cplx pI = -I*o.g/omega*fz(x(2))*std::exp(I*kk*(x(0)*cb + x(1)*sb));
                pv[(size_t)a*nh + hh] = p0[hh] + pI;
                gvv[(size_t)a*nh + hh] = g0[hh] + Eigen::Vector3cd(I*kk*cb*pI, I*kk*sb*pI, kk*tz*pI);
            }
        }
    };

    drift_far = Eigen::MatrixXd::Zero(2, nh);
    drift_near = Eigen::MatrixXd::Zero(6*nb, nh);
    energy_balance.assign(nh, 0.0);
    if(o.drift_method == 0 || o.drift_method == 2 || o.drift_method == 4)
    {
        const int nt = 360;
        const cplx pref = omega*C0f/(2.0*o.g)*std::sqrt(2.0/(pi*kk))*std::exp(-I*0.25*pi);
        Eigen::VectorXd ct(nt), stt(nt);
        for(int t = 0; t < nt; ++t) {ct(t) = std::cos(2.0*pi*t/nt); stt(t) = std::sin(2.0*pi*t/nt);}
        for(int j = 0; j < nh; ++j)
        {
            auto kochin = [&](double c, double s_)
            {
                cplx H = 0.0;
                for(int i = 0; i < N; ++i)
                {
                    const panel &q = m.p[i];
                    H += st(i, j)*q.area*fz(q.c(2))*std::exp(-I*kk*(q.c(0)*c + q.c(1)*s_));
                }
                return pref*H;
            };
            double sx = 0.0, sy = 0.0, s2 = 0.0;
            for(int t = 0; t < nt; ++t)
            {
                const double a2 = std::norm(kochin(ct(t), stt(t)));
                sx += a2*ct(t); sy += a2*stt(t); s2 += a2;
            }
            const double dth = 2.0*pi/nt;
            sx *= dth; sy *= dth; s2 *= dth;
            const double cb = std::cos(o.beta[j]), sb = std::sin(o.beta[j]);
            const double cross = 2.0*std::sqrt(2.0*pi/kk)*(kochin(cb, sb)*std::exp(I*0.25*pi)).real();
            const double fac = 0.5*o.rho*o.g*Cgr/cph;
            // without external damping and damped water no energy is absorbed: the interaction term equals minus the scattered
            // energy exactly; using that is more accurate where the drift is a small difference of the two (long waves)
            const double cr = o.b_ext.size() || absorbs ? cross : -s2;
            drift_far(0, j) = -fac*(cr*cb + sx);
            drift_far(1, j) = -fac*(cr*sb + sy);
            // what the damping lid and the damping patch absorb, in the units of s2: both take the volume flux eps K phi per
            // unit area (phi the total potential on the panel, continuous across it)
            double lost = 0.0;
            for(int i = 0; i < N; ++i)
            {
                const double eps = m.p[i].damp ? o.fs_damping : m.p[i].gap;    // gap < 0: no lid
                if(eps > 0.0)
                    lost += K*omega*eps*m.p[i].area*std::norm(phiI(i, j) + ps(i, j))/(o.g*Cgr);
            }
            energy_balance[j] = s2 > 0.0 ? (cross + s2 + lost)/s2 : 0.0;
        }
        // the bodies' share: with a damping lid the momentum balance of the water holds the lid's force too
        if(absorbs)
        {
            const std::vector<control_point> lp = lid_points(m, nullptr);
            std::vector<cplx> pv;
            std::vector<Eigen::Vector3cd> gvv;
            field_at(lp, pv, gvv);
            for(size_t a = 0; a < lp.size(); ++a)
                for(int j = 0; j < nh; ++j)
                {
                    const Vec3 f = lid_force(K, lp[a].eps, pv[a*nh + j], gvv[a*nh + j], lp[a].x)*lp[a].w;
                    drift_far(0, j) += f(0);
                    drift_far(1, j) += f(1);
                }
        }
    }
    if(o.drift > 0)
    {
        // velocities of the disturbance at the body centroids (fluid side)
        std::vector<int> bp;
        for(int i = 0; i < N; ++i) if(!m.p[i].lid) bp.push_back(i);
        const int nbp = (int)bp.size();
        std::vector<Eigen::Vector3cd> gv((size_t)nbp*nh, Eigen::Vector3cd::Zero());
#pragma omp parallel for schedule(dynamic, 4)
        for(int a = 0; a < nbp; ++a)
        {
            const int i = bp[a];
            const Vec3 &x = m.p[i].c;
            const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0*h - x(2));
            for(int j = 0; j < N; ++j)
            {
                const panel &q = m.p[j];
                double sv; Vec3 g1, g2, g3 = Vec3::Zero();
                rankine_panel(q, x, i == j, sv, g1);
                rankine_panel(q, xm, false, sv, g2);
                g2(2) = -g2(2);
                if(fd) {rankine_panel(q, xb, false, sv, g3); g3(2) = -g3(2);}
                cplx G; Eigen::Vector3cd gW;
                if(fd) fg->eval(x, q.c, G, gW);
                else wave_inf(K, x, q.c, G, gW);
                const Eigen::Vector3cd gt = (g1 + g2 + g3).cast<cplx>() + q.area*gW;
                for(int hh = 0; hh < nh; ++hh)
                    gv[(size_t)a*nh + hh] += c4*st(j, hh)*gt;
            }
        }
        // waterline edges: the disturbance potential at their midpoints (evaluated there, not taken from the centroid)
        struct wl_edge {int panel; Vec3 mid; double dl;};
        std::vector<wl_edge> wl;
        for(int i : bp)
        {
            const panel &q = m.p[i];
            const double tol = 1e-6*(1.0 + q.size);
            for(int e = 0; e < q.nv; ++e)
            {
                const Vec3 &va = q.v[e], &vb = q.v[(e + 1) % q.nv];
                if(!waterline_edge(q, e, tol) || (vb - va).norm() < tol) continue;
                if(std::hypot(q.n(0), q.n(1)) < 1e-9) continue;
                wl.push_back({i, 0.5*(va + vb) + 1e-3*q.size*q.n - Vec3(0.0, 0.0, 1e-3*q.size), (vb - va).norm()});
            }
        }
        const int nw = (int)wl.size();
        std::vector<int> wl_panel; std::vector<Vec3> wl_mid; std::vector<double> wl_dl;
        for(const auto &e : wl) {wl_panel.push_back(e.panel); wl_mid.push_back(e.mid); wl_dl.push_back(e.dl);}
        Eigen::MatrixXcd pwl = Eigen::MatrixXcd::Zero(nw, nh);
#pragma omp parallel for schedule(dynamic, 4)
        for(int a = 0; a < nw; ++a)
        {
            const Vec3 &x = wl[a].mid;
            const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0*h - x(2));
            for(int j = 0; j < N; ++j)
            {
                const panel &q = m.p[j];
                double s1, s2, s3 = 0.0; Vec3 g;
                rankine_panel(q, x, false, s1, g);
                rankine_panel(q, xm, false, s2, g);
                if(fd) rankine_panel(q, xb, false, s3, g);
                cplx G; Eigen::Vector3cd gW;
                if(fd) fg->eval(x, q.c, G, gW);
                else wave_inf(K, x, q.c, G, gW);
                const cplx gt = s1 + s2 + s3 + q.area*G;
                for(int hh = 0; hh < nh; ++hh)
                    pwl(a, hh) += c4*st(j, hh)*gt;
            }
        }
        // the first-order quantities of this frequency: velocity and displacement on the body panels, relative
        // elevation at the waterline, per body the motions and the first-order pressure force and moment
        if(q_bp.empty())
            near_geometry(bp, wl_panel, wl_mid, wl_dl);
        near_data cur;
        cur.w = omega;
        cur.v.resize((size_t)nbp*nh); cur.X.resize((size_t)nbp*nh);
        cur.z = Eigen::MatrixXcd::Zero(nw, nh);
        cur.xi = cur.al = cur.F1p = cur.M1p = Eigen::MatrixXcd::Zero(3*nb, nh);
        Eigen::MatrixXcd G1 = Eigen::MatrixXcd::Zero(6*nb, nh);
        if(o.drift == 2)
        {
            // Newton: the first-order fluid load (with the weight's moment) = M xi'' - the external loads
            G1 = -omega*omega*(Mm.cast<cplx>()*rao);
            if(o.c_ext.size()) G1 += o.c_ext.cast<cplx>()*rao;
            if(o.b_ext.size()) G1 -= I*omega*(o.b_ext.cast<cplx>()*rao);
        }
        for(int j = 0; j < nh; ++j)
        {
            const double cb = std::cos(o.beta[j]), sb = std::sin(o.beta[j]);
            for(int a = 0; a < nbp; ++a)
            {
                const int i = bp[a];
                const panel &q = m.p[i];
                const int b = q.body;
                const Vec3 r = q.c - o.ref[b];
                const Eigen::Vector3cd xt = rao.block<3,1>(6*b, j), al = rao.block<3,1>(6*b + 3, j);
                double tz = 1.0;
                if(fd)
                {
                    const double e1 = std::exp(-2.0*kk*(q.c(2) + h));
                    tz = (1.0 - e1)/(1.0 + e1);
                }
                const Eigen::Vector3cd gI(I*kk*cb*phiI(i, j), I*kk*sb*phiI(i, j), kk*tz*phiI(i, j));
                cur.v[(size_t)a*nh + j] = gI + gv[(size_t)a*nh + j];
                cur.X[(size_t)a*nh + j] = xt + ccross(al, r.cast<cplx>());
            }
            for(int a = 0; a < nw; ++a)
            {
                const int b = m.p[wl_panel[a]].body;
                const Vec3 &x = wl_mid[a];
                const Eigen::Vector3cd xt = rao.block<3,1>(6*b, j), al = rao.block<3,1>(6*b + 3, j);
                double fzv = std::exp(kk*x(2));
                if(fd) fzv *= (1.0 + std::exp(-2.0*kk*(x(2) + h)))/(1.0 + std::exp(-2.0*kk*h));
                const cplx pI = -I*o.g/omega*fzv*std::exp(I*kk*(x(0)*cb + x(1)*sb));
                const Vec3 mid = x - o.ref[b];
                const cplx X3 = xt(2) + (al(0)*mid(1) - al(1)*mid(0));
                cur.z(a, j) = I*omega/o.g*(pI + pwl(a, j)) - X3;
            }
            for(int b = 0; b < nb; ++b)
            {
                const Eigen::Vector3cd xi = rao.block<3,1>(6*b, j), al = rao.block<3,1>(6*b + 3, j);
                cur.xi.block<3,1>(3*b, j) = xi;
                cur.al.block<3,1>(3*b, j) = al;
                if(o.drift != 2) continue;
                // the first-order pressure forces on the mean surface: the fluid load minus the rotated buoyancy,
                // the moment also minus the weight's moment (about the reference point)
                const Eigen::Vector3cd Wb = qWb[b].cast<cplx>(), M0 = qM0[b].cast<cplx>();
                const Vec3 rg = o.cog[b] - o.ref[b];
                const Eigen::Vector3cd W(0.0, 0.0, -o.mass[b]*o.g);
                const Eigen::Vector3cd Fl = G1.block<3,1>(6*b, j), Ml = G1.block<3,1>(6*b + 3, j);
                const Eigen::Vector3cd Mw = ccross(xi + ccross(al, rg.cast<cplx>()), W);
                cur.F1p.block<3,1>(3*b, j) = Fl - ccross(al, Wb);
                cur.M1p.block<3,1>(3*b, j) = Ml - Mw - ccross(al, M0) - ccross(xi, Wb);
            }
            const Eigen::VectorXcd T = near_pair(cur, cur, j, j);
            drift_near.col(j) = T.real();
        }
        if(o.qtf && o.qtf_potential)
        {
            if(fs_x.empty()) fs_setup();
            second_store(cur, omega, kk, fg, st);
        }
        if(o.qtf)
            q_.push_back(std::move(cur));
    }
    // control surface (Ferreira & Lee 1994; momentum balance of the fluid between the body and a fixed surface S_C):
    // per body a vertical cylinder of radius R about the body, closed by a disk below it (or by the sea bed),
    //   F = int_SC [1/4 rho |grad phi|^2 n - 1/2 rho Re(grad phi conj(dphi/dn))] dS - 1/4 rho g oint |zeta|^2 n dl,
    // the yaw moment about the reference point likewise with r x n and r x grad phi; phi the total first-order potential
    // (incident, diffraction, radiation with the motions), n out of the volume about the body
    drift_ctrl = Eigen::MatrixXd::Zero(3*nb, nh);
    if(o.drift_method >= 3)
    {
        static const double gx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
        static const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
        auto gauss = [&](double a, double b, double dmax, std::vector<double> &x, std::vector<double> &wq)
        {
            const int ns = std::max(1, (int)std::ceil((b - a)/dmax));
            const double hs = (b - a)/ns;
            for(int s = 0; s < ns; ++s)
                for(int q = 0; q < 4; ++q)
                {
                    x.push_back(a + hs*(s + 0.5*(gx[q] + 1.0)));
                    wq.push_back(0.5*hs*gw[q]);
                }
        };
        const double lam = 2.0*pi/kk;
        for(int b = 0; b < nb; ++b)
        {
            // the body's extent
            double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300, zmin = 0.0;
            for(const panel &q : m.p)
                if(q.body == b && !q.lid)
                    for(int e = 0; e < q.nv; ++e)
                    {
                        x0 = std::min(x0, q.v[e](0)); x1 = std::max(x1, q.v[e](0));
                        y0 = std::min(y0, q.v[e](1)); y1 = std::max(y1, q.v[e](1));
                        zmin = std::min(zmin, q.v[e](2));
                    }
            const double cx = 0.5*(x0 + x1), cy = 0.5*(y0 + y1);
            double rmax = 0.0;
            for(const panel &q : m.p)
                if(q.body == b && !q.lid)
                    for(int e = 0; e < q.nv; ++e)
                        rmax = std::max(rmax, std::hypot(q.v[e](0) - cx, q.v[e](1) - cy));
            const double R = o.drift_control*rmax, mg = R - rmax;
            double zb = zmin - mg;
            const bool bed = fd && zb <= -h;
            if(bed) zb = -h;
            // another body inside the cylinder: a surface fitted to the body (coral_panel_control.h)
            bool fitted = false;
            for(const panel &q : m.p)
                if(q.body != b && !q.lid)
                    for(int e = 0; e < q.nv; ++e)
                        if(std::hypot(q.v[e](0) - cx, q.v[e](1) - cy) < R && q.v[e](2) > zb)
                            fitted = true;
            if(fitted && o.fs_damping > 0.0)
                throw std::runtime_error("coral::panel_solver: the control surface of body " + std::to_string(b + 1)
                    + " (radius " + std::to_string(R) + " m) reaches another body; the surface fitted between bodies does not go "
                    + "with fs_damping: a smaller drift_control factor, or drift_method near");
            // a damped patch takes momentum: outside of the cylinder the force is the body's, inside the body's and the patch's;
            // a cylinder through it would give the body's and a part of the patch's
            if(o.fs_damping > 0.0)
            {
                bool cut = false;
                double d0 = 1e300, d1 = 0.0;       // the patches' nearest and farthest distance from the axis
                for(const panel &q : m.p)
                {
                    if(!q.damp) continue;
                    double r0 = 1e300, r1 = 0.0;
                    for(int e = 0; e < q.nv; ++e)
                    {
                        // the nearest point of the edge: the cylinder may bulge into a cell between its corners
                        const double ax = q.v[e](0) - cx, ay = q.v[e](1) - cy;
                        const double ex = q.v[(e + 1) % q.nv](0) - cx - ax, ey = q.v[(e + 1) % q.nv](1) - cy - ay;
                        const double t = std::min(1.0, std::max(0.0, -(ax*ex + ay*ey)/std::max(ex*ex + ey*ey, 1e-300)));
                        r0 = std::min(r0, std::hypot(ax + t*ex, ay + t*ey));
                        r1 = std::max(r1, std::hypot(ax, ay));
                    }
                    cut = cut || (r0 < R*(1.0 - 1e-9) && r1 > R*(1.0 + 1e-9));
                    d0 = std::min(d0, r0); d1 = std::max(d1, r1);
                }
                if(cut)
                    throw std::runtime_error("coral::panel_solver: the control surface of body " + std::to_string(b + 1)
                        + " (radius " + std::to_string(R) + " m) cuts the damped patch of the free surface (fs_damping); "
                        + (d0 > rmax ? "drift_control below " + std::to_string(d0/rmax) + " (the body alone), " : std::string())
                        + "drift_control above " + std::to_string(d1/rmax) + " (body and patch together), or drift_method near");
            }
            // the points: wall (theta, z), disk (theta, r), waterline (theta); weights include the surface element
            const double ds = std::min(0.5*mg, lam/8.0);
            const int nt = std::max(32, 4*(int)std::ceil(2.0*pi*R/ds/4.0));
            const bool deep = kk*(-zb) > 3.0;
            const int ntd = deep ? std::max(32, 4*(int)std::ceil(2.0*pi*R/(0.5*mg)/4.0)) : nt;
            std::vector<double> zq, wz, rq, wr;
            gauss(zb, 0.0, std::min(mg, 2.0/kk), zq, wz);
            if(!bed) gauss(0.0, R, deep ? mg : std::min(mg, 2.0*ds), rq, wr);
            std::vector<control_point> pts;
            plan_polygon ol;
            if(fitted)
            {
                ol = control_outline(m, b, mg);
                pts = control_points(m, ol, zb, bed, kk);
            }
            for(int t = 0; t < nt && !fitted; ++t)
            {
                const double th = 2.0*pi*(t + 0.5)/nt, ct_ = std::cos(th), st_ = std::sin(th);
                const Vec3 nn(ct_, st_, 0.0);
                for(size_t a = 0; a < zq.size(); ++a)
                    pts.push_back({Vec3(cx + R*ct_, cy + R*st_, zq[a]), nn, 2.0*pi/nt*R*wz[a], 0});
                pts.push_back({Vec3(cx + R*ct_, cy + R*st_, 0.0), nn, 2.0*pi/nt*R, 1});
            }
            // the disk in rings, the number of points on each in proportion to its radius
            for(size_t a = 0; a < rq.size() && !fitted; ++a)
            {
                const int nr_ = std::max(8, (int)std::ceil(ntd*rq[a]/R));
                for(int t = 0; t < nr_; ++t)
                {
                    const double th = 2.0*pi*(t + 0.5)/nr_;
                    pts.push_back({Vec3(cx + rq[a]*std::cos(th), cy + rq[a]*std::sin(th), zb), Vec3(0.0, 0.0, -1.0),
                                   2.0*pi/nr_*rq[a]*wr[a], 0});
                }
            }
            // the damping lids inside: their pressure on the sloping free surface is a force on the water
            if(absorbs)
            {
                if(!fitted)
                    for(int t = 0; t < 180; ++t)
                        ol.push_back({cx + R*std::cos(2.0*pi*t/180), cy + R*std::sin(2.0*pi*t/180)});
                const std::vector<control_point> lp = lid_points(m, &ol);
                pts.insert(pts.end(), lp.begin(), lp.end());
            }
            const int np_ = (int)pts.size();
            std::vector<cplx> pv;
            std::vector<Eigen::Vector3cd> gvv;
            field_at(pts, pv, gvv);
            const Vec3 &rf = o.ref[b];
            for(int a = 0; a < np_; ++a)
            {
                const control_point &c = pts[a];
                const double rxn = (c.x(0) - rf(0))*c.n(1) - (c.x(1) - rf(1))*c.n(0);
                for(int hh = 0; hh < nh; ++hh)
                {
                    if(c.kind == 1)
                    {
                        const double z2 = std::norm(I*omega/o.g*pv[(size_t)a*nh + hh]);
                        drift_ctrl(3*b, hh) -= 0.25*o.rho*o.g*z2*c.n(0)*c.w;
                        drift_ctrl(3*b + 1, hh) -= 0.25*o.rho*o.g*z2*c.n(1)*c.w;
                        drift_ctrl(3*b + 2, hh) -= 0.25*o.rho*o.g*z2*rxn*c.w;
                        continue;
                    }
                    const Eigen::Vector3cd &v = gvv[(size_t)a*nh + hh];
                    if(c.kind == 2)
                    {
                        const Vec3 f = lid_force(K, c.eps, pv[(size_t)a*nh + hh], v, c.x - rf)*c.w;
                        for(int d = 0; d < 3; ++d) drift_ctrl(3*b + d, hh) += f(d);
                        continue;
                    }
                    const cplx vn = v(0)*c.n(0) + v(1)*c.n(1) + v(2)*c.n(2);
                    const double sc = 0.25*o.rho*v.squaredNorm();
                    const cplx rv = (c.x(0) - rf(0))*v(1) - (c.x(1) - rf(1))*v(0);
                    drift_ctrl(3*b, hh) += c.w*(sc*c.n(0) - 0.5*o.rho*(v(0)*std::conj(vn)).real());
                    drift_ctrl(3*b + 1, hh) += c.w*(sc*c.n(1) - 0.5*o.rho*(v(1)*std::conj(vn)).real());
                    drift_ctrl(3*b + 2, hh) += c.w*(sc*rxn - 0.5*o.rho*(rv*std::conj(vn)).real());
                }
            }
        }
    }
    if(o.verbose && o.drift_method >= 2)
        for(int j = 0; j < nh; ++j)
            for(int b = 0; b < nb; ++b)
            {
                std::cout << "CORAL panel: drift w " << omega << " heading " << j + 1 << " body " << b + 1 << ":";
                if(o.drift_method != 3)
                    std::cout << " far " << (nb == 1 ? drift_far(0, j) : 0.0) << " " << (nb == 1 ? drift_far(1, j) : 0.0)
                              << ", near " << drift_near(6*b, j) << " " << drift_near(6*b + 1, j) << " " << drift_near(6*b + 2, j)
                              << " " << drift_near(6*b + 3, j) << " " << drift_near(6*b + 4, j) << " " << drift_near(6*b + 5, j);
                if(o.drift_method >= 3)
                    std::cout << (o.drift_method == 4 ? "," : "") << " control " << drift_ctrl(3*b, j) << " "
                              << drift_ctrl(3*b + 1, j) << " " << drift_ctrl(3*b + 2, j);
                std::cout << std::endl;
            }
    // several bodies: the far field of all together, against which their sums are checked
    if(o.verbose && nb > 1 && (o.drift_method == 2 || o.drift_method == 4))
        for(int j = 0; j < nh; ++j)
        {
            double n[2] = {0.0, 0.0}, c[2] = {0.0, 0.0};
            for(int b = 0; b < nb; ++b)
                for(int d = 0; d < 2; ++d) {n[d] += drift_near(6*b + d, j); c[d] += drift_ctrl(3*b + d, j);}
            std::cout << "CORAL panel: drift w " << omega << " heading " << j + 1 << " all bodies: far " << drift_far(0, j) << " "
                      << drift_far(1, j) << ", near " << n[0] << " " << n[1];
            if(o.drift_method == 4) std::cout << ", control " << c[0] << " " << c[1];
            std::cout << std::endl;
        }
    // stored: heave, roll and pitch from the near field; surge, sway (and yaw) from the control surface if computed,
    // else from the far field for one body (surge, sway; yaw near field), else from the near field
    for(int j = 0; j < nh; ++j)
    {
        db.D[k][j] = drift_near.col(j);
        if(o.drift_method >= 3)
            for(int b = 0; b < nb; ++b)
            {
                db.D[k][j](6*b) = drift_ctrl(3*b, j);
                db.D[k][j](6*b + 1) = drift_ctrl(3*b + 1, j);
                db.D[k][j](6*b + 5) = drift_ctrl(3*b + 2, j);
            }
        else if(o.drift_method != 1 && nb == 1)
        {
            db.D[k][j](0) = drift_far(0, j);
            db.D[k][j](1) = drift_far(1, j);
        }
    }
}

void panel_solver::solve_ainf(hydro_db &db)
{
    const int nr = 6*nb;
    const double c4 = -1.0/(4.0*pi);
    if(o.solver == 1)
    {
        Eigen::MatrixXcd sg, ph;
        solve_h(0.0, nullptr, true, nj.cast<cplx>(), sg, ph);
        Eigen::MatrixXd nA = nj;
        for(int i = 0; i < N; ++i)
            nA.row(i) *= m.p[i].area;
        db.Ainf = -o.rho*(nA.transpose()*ph.real());
        db.has_ainf = true;
        return;
    }
    Eigen::MatrixXd S = c4*(Sr - Si), D = c4*(Dr - Di);
    if(fd)
    {
        // w -> infinity in depth h: phi = 0 at z = 0, dphi/dz = 0 at z = -h; images at zeta + 4hn (+), -zeta + 4hn (-),
        // -zeta - 2h + 4hn (+), zeta + 2h + 4hn (-); the three nearest exactly over the panels, the rest from the centroids,
        // |n| <= 40 (the groups of four cancel to 1/n^3)
        const double h = o.depth;
        S += c4*Sb;
        D += c4*Db;
#pragma omp parallel for schedule(dynamic, 8)
        for(int a = 0; a < (int)rows.size(); ++a)
        {
            const int i = rows[a];
            const Vec3 &x = m.p[i].c, &ni = m.p[i].n;
            for(int j = 0; j < N; ++j)
            {
                const double zt = m.p[j].c(2);
                const double dx = x(0) - m.p[j].c(0), dy = x(1) - m.p[j].c(1), R2 = dx*dx + dy*dy;
                double v = 0.0; Vec3 g = Vec3::Zero();
                for(int n = -40; n <= 40; ++n)
                {
                    const double zc[4] = {zt + 4*h*n, -zt + 4*h*n, -zt - 2*h + 4*h*n, zt + 2*h + 4*h*n};
                    const double sg[4] = {1.0, -1.0, 1.0, -1.0};
                    for(int t = 0; t < 4; ++t)
                    {
                        if(n == 0 && t < 3) continue;
                        const double dz = x(2) - zc[t], r = std::sqrt(R2 + dz*dz), r3 = r*r*r;
                        v += sg[t]/r;
                        g -= sg[t]*Vec3(dx, dy, dz)/r3;
                    }
                }
                S(a, j) += c4*m.p[j].area*v;
                D(a, j) += c4*m.p[j].area*ni.dot(g);
            }
        }
    }
    // phi = 0 at z = 0: no irregular frequencies, no damping. The lids (inside the hull, in a gap, the patch) have no sources
    for(int a = 0; a < (int)rows.size(); ++a)
        if(m.p[rows[a]].lid) {S.row(a).setZero(); D.row(a).setZero(); D(a, rows[a]) = 1.0;}
    Eigen::MatrixXd sigma, phi;
    solve_system(S, D, nj, sigma, phi);
    Eigen::MatrixXd nA = nj;
    for(int i = 0; i < N; ++i)
        nA.row(i) *= m.p[i].area;
    db.Ainf = -o.rho*(nA.transpose()*phi);
    db.has_ainf = true;
    (void)nr;
}

hydro_db panel_solver::solve()
{
    using clk = std::chrono::steady_clock;
    const auto t0 = clk::now();
    auto secs = [&t0](){return std::chrono::duration<double>(clk::now() - t0).count();};

    hydro_db db;
    std::vector<double> w = o.w;
    std::sort(w.begin(), w.end());
    db.resize(nb, (int)w.size(), (int)o.beta.size(), (int)o.modes.size());
    db.rho = o.rho;
    db.g = o.g;
    db.depth = o.depth;
    db.w = w;
    db.beta = o.beta;
    hydrostatics(db);
    db.has_drift = o.drift > 0;
    if(o.verbose)
        std::cout << "CORAL panel: " << N << " panels, " << nb << " bodies, " << w.size() << " frequencies, "
                  << o.beta.size() << " headings" << std::endl;
    if(o.verbose && sym)
        std::cout << "CORAL panel: symmetric about " << (symx ? "x = 0 and y = 0" : "y = 0") << ", " << rows.size()
                  << " panels solved" << std::endl;
    if(o.interaction)
        solve_interaction(db);
    else
    {
    if(o.solver == 1) rankine_h();
    else rankine();
    if(o.verbose)
        std::cout << "CORAL panel: Rankine influence " << secs() << " s" << std::endl;
    if(o.ainf)
        solve_ainf(db);
    for(int k = 0; k < (int)w.size(); ++k)
    {
        solve_frequency(w[k], db, k);
        if(o.verbose)
            std::cout << "CORAL panel: w " << w[k] << " rad/s (" << k + 1 << "/" << w.size() << ") " << secs() << " s"
                      << std::endl;
    }
    }
    if(o.qtf)
        build_qtf(db);
    if(o.qtf && o.qtf_potential)
        second_order(db, false);
    if(o.qtf && o.qtf_potential && o.qtf_sum > 0.0)
        second_order(db, true);
    db.check();
    return db;
}

void panel_solver::near_geometry(const std::vector<int> &bp, const std::vector<int> &wlp, const std::vector<Vec3> &wmid,
                                 const std::vector<double> &dl)
{
    q_bp = bp; q_wlp = wlp; q_wmid = wmid; q_dl = dl;
    qI.assign(nb, Mat3::Zero()); qJ.assign(nb, Mat3::Zero());
    qWb.assign(nb, Vec3::Zero()); qM0.assign(nb, Vec3::Zero());
    std::vector<Vec3> I0(nb, Vec3::Zero()), J0(nb, Vec3::Zero());      // int n dS, int r x n dS
    // int r_m n dS and int r_m (r x n) dS: exact for flat panels (triangles of the fan, edge-midpoint rule)
    for(int i : bp)
    {
        const panel &q = m.p[i];
        const int b = q.body;
        const Vec3 &r0 = o.ref[b];
        for(int t = 1; t + 1 < q.nv; ++t)
        {
            const Vec3 A = q.v[0] - r0, B = q.v[t] - r0, C = q.v[t + 1] - r0;
            const double ar = 0.5*(B - A).cross(C - A).norm();
            for(const Vec3 &x : {Vec3(0.5*(A + B)), Vec3(0.5*(B + C)), Vec3(0.5*(C + A))})
            {
                const Vec3 rn = x.cross(q.n);
                I0[b] += ar/3.0*q.n;
                J0[b] += ar/3.0*rn;
                for(int mm = 0; mm < 3; ++mm)
                {
                    qI[b].col(mm) += ar/3.0*x(mm)*q.n;
                    qJ[b].col(mm) += ar/3.0*x(mm)*rn;
                }
            }
        }
    }
    for(int b = 0; b < nb; ++b)
    {
        // z relative to the reference point; the buoyancy needs z from the still water level
        const double zr = o.ref[b](2);
        qWb[b] = o.rho*o.g*(qI[b].col(2) + zr*I0[b]);
        qM0[b] = o.rho*o.g*(qJ[b].col(2) + zr*J0[b]);
    }
}

Eigen::VectorXcd panel_solver::near_pair(const near_data &K, const near_data &L, int jk, int jl) const
{
    const int nh = (int)o.beta.size(), nbp = (int)q_bp.size(), nw = (int)q_wlp.size();
    const cplx I(0.0, 1.0);
    Eigen::VectorXcd T = Eigen::VectorXcd::Zero(6*nb);
    auto P = [](cplx ak, cplx bl, cplx al, cplx bk) {return 0.25*(ak*std::conj(bl) + std::conj(al)*bk);};
    auto cpair = [&](const Eigen::Vector3cd &ak, const Eigen::Vector3cd &al, const Eigen::Vector3cd &bk, const Eigen::Vector3cd &bl)
    {
        return Eigen::Vector3cd(0.25*(ccross(ak, bl.conjugate()) + ccross(al.conjugate(), bk)));
    };
    for(int a = 0; a < nbp; ++a)
    {
        const panel &q = m.p[q_bp[a]];
        const int b = q.body;
        const Vec3 rn = (q.c - o.ref[b]).cross(q.n);
        const Eigen::Vector3cd &vk = K.v[(size_t)a*nh + jk], &vl = L.v[(size_t)a*nh + jl];
        const Eigen::Vector3cd &Xk = K.X[(size_t)a*nh + jk], &Xl = L.X[(size_t)a*nh + jl];
        // Eigen's dot conjugates its first argument
        const cplx s = 0.25*o.rho*(vl.dot(vk) + (-I*L.w*vl).dot(Xk) + Xl.dot(-I*K.w*vk))*q.area;
        T.segment<3>(6*b) += s*q.n.cast<cplx>();
        T.segment<3>(6*b + 3) += s*rn.cast<cplx>();
    }
    for(int a = 0; a < nw; ++a)
    {
        const panel &q = m.p[q_wlp[a]];
        const int b = q.body;
        const double nh2 = std::hypot(q.n(0), q.n(1));
        const Vec3 rn = (q_wmid[a] - o.ref[b]).cross(q.n);
        const cplx s = -0.25*o.rho*o.g*K.z(a, jk)*std::conj(L.z(a, jl))*q_dl[a]/nh2;
        T.segment<3>(6*b) += s*q.n.cast<cplx>();
        T.segment<3>(6*b + 3) += s*rn.cast<cplx>();
    }
    if(o.drift == 2)
        for(int b = 0; b < nb; ++b)
        {
            const Eigen::Vector3cd ak = K.al.block<3,1>(3*b, jk), al = L.al.block<3,1>(3*b, jl);
            const Eigen::Vector3cd xk = K.xi.block<3,1>(3*b, jk), xl = L.xi.block<3,1>(3*b, jl);
            const Eigen::Vector3cd Fk = K.F1p.block<3,1>(3*b, jk), Fl = L.F1p.block<3,1>(3*b, jl);
            const Eigen::Vector3cd Mk = K.M1p.block<3,1>(3*b, jk), Ml = L.M1p.block<3,1>(3*b, jl);
            // the second-order rotation H (lower triangular), each product of two rotations as a pair
            auto pr = [&](int u, int v) {return P(ak(u), al(v), al(u), ak(v));};
            Eigen::Matrix3cd H = Eigen::Matrix3cd::Zero();
            H(0,0) = -0.5*(pr(1,1) + pr(2,2));
            H(1,1) = -0.5*(pr(0,0) + pr(2,2));
            H(2,2) = -0.5*(pr(0,0) + pr(1,1));
            H(1,0) = pr(0,1);
            H(2,0) = pr(0,2);
            H(2,1) = pr(1,2);
            const Eigen::Vector3cd Wb = qWb[b].cast<cplx>(), M0 = qM0[b].cast<cplx>();
            // rho g int (H r)_z n dS (r from the reference point): (H r)_z = H31 x + H32 y + H33 z
            Eigen::Vector3cd hf = Eigen::Vector3cd::Zero(), hm = Eigen::Vector3cd::Zero();
            for(int mm = 0; mm < 3; ++mm)
            {
                hf += H(2, mm)*qI[b].col(mm).cast<cplx>();
                hm += H(2, mm)*qJ[b].col(mm).cast<cplx>();
            }
            T.segment<3>(6*b) += o.rho*o.g*hf + cpair(ak, al, Fk, Fl) + H*Wb;
            // xi x (alpha x W_b) as a pair
            auto tr = [&](const Eigen::Vector3cd &x, const Eigen::Vector3cd &y) {return Eigen::Vector3cd(ccross(x, ccross(y, Wb)));};
            const Eigen::Vector3cd t3 = 0.25*(tr(xk, al.conjugate()) + tr(xl.conjugate(), ak));
            T.segment<3>(6*b + 3) += o.rho*o.g*hm + cpair(ak, al, Mk, Ml) + cpair(xk, xl, Fk, Fl) + H*M0 + t3;
        }
    return T;
}

bool panel_solver::qtf_freqs(double wk, double wl) const
{
    return o.qtf_band <= 0.0 || std::fabs(wk - wl) <= o.qtf_band + 1e-9;
}

bool panel_solver::qtf_heads(int j1, int j2) const
{
    return o.qtf_heading_band < 0.0 || std::fabs(std::remainder(o.beta[j1] - o.beta[j2], 2.0*pi)) <= o.qtf_heading_band + 1e-9;
}

void panel_solver::build_qtf(hydro_db &db) const
{
    const int n = (int)q_.size(), nh = (int)o.beta.size();
    if(qtf_done_ || n != db.nfreq())
        return;
    if(o.qtf_sum > 0.0)
    {
        // sum frequency: the second wave conjugated (conj quantities at -w), T+ symmetric
        std::vector<near_data> qc(n);
        for(int l = 0; l < n; ++l)
        {
            const near_data &d = q_[l];
            near_data &c = qc[l];
            c.w = -d.w;
            c.v.resize(d.v.size()); c.X.resize(d.X.size());
            for(size_t i = 0; i < d.v.size(); ++i) {c.v[i] = d.v[i].conjugate(); c.X[i] = d.X[i].conjugate();}
            c.z = d.z.conjugate(); c.xi = d.xi.conjugate(); c.al = d.al.conjugate();
            c.F1p = d.F1p.conjugate(); c.M1p = d.M1p.conjugate();
        }
        // the heading pairs kept (their blocks made here, before the parallel writes)
        db.clear_qtf_sum();
        for(int j1 = 0; j1 < nh; ++j1)
            for(int j2 = 0; j2 < nh; ++j2)
                if(qtf_heads(j1, j2)) (void)db.qtfs_at(0, 0, j1, j2);
        db.has_qtf_sum = true;
#pragma omp parallel for schedule(dynamic, 1)
        for(int k = 0; k < n; ++k)
            for(int l = 0; l <= k; ++l)
            {
                if(q_[k].w + q_[l].w > o.qtf_sum + 1e-9) continue;
                for(int j1 = 0; j1 < nh; ++j1)
                    for(int j2 = 0; j2 < nh; ++j2)
                    {
                        if(!qtf_heads(j1, j2)) continue;
                        const Eigen::VectorXcd T = near_pair(q_[k], qc[l], j1, j2).conjugate();
                        db.qtfs_at(k, l, j1, j2) = T;
                        db.qtfs_at(l, k, j2, j1) = T;
                    }
            }
    }
    // qtf_band: only the frequency pairs within the band are stored (the band in grid steps)
    int band = -1;
    if(o.qtf_band > 0.0)
    {
        band = 0;
        for(int k = 0; k < n; ++k)
            for(int l = 0; l < k; ++l)
                if(qtf_freqs(q_[k].w, q_[l].w)) band = std::max(band, k - l);
    }
    db.clear_qtf(band);
    for(int j1 = 0; j1 < nh; ++j1)
        for(int j2 = 0; j2 < nh; ++j2)
            if(qtf_heads(j1, j2)) (void)db.qtf_at(0, 0, j1, j2);
    db.has_qtf = true;
#pragma omp parallel for schedule(dynamic, 1)
    for(int k = 0; k < n; ++k)
        for(int l = 0; l <= k; ++l)
        {
            if(k != l && !qtf_freqs(q_[k].w, q_[l].w)) continue;
            for(int j1 = 0; j1 < nh; ++j1)
                for(int j2 = 0; j2 < nh; ++j2)
                {
                    if(!qtf_heads(j1, j2)) continue;
                    Eigen::VectorXcd T = near_pair(q_[k], q_[l], j1, j2);
                    if(k == l && j1 == j2) T = T.real().cast<cplx>();      // the mean drift (real up to rounding)
                    // exp(i w t), as the database
                    db.qtf_at(k, l, j1, j2) = T.conjugate();
                    db.qtf_at(l, k, j2, j1) = T;
                }
        }
}

}
