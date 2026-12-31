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

#include "coral/panel/coral_panel_hmatrix.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace coral {
namespace {
using cplx = std::complex<double>;

// y += A x for a few columns of x: one pass over A (a general product would pack A for each call)
template<class Y, class M, class X>
void add_product(Y &&y, const M &A, const X &x)
{
    const Eigen::Index n = A.cols(), q = x.cols();
    if(q > 8)
    {
        y.noalias() += A * x;
        return;
    }
    for(Eigen::Index j = 0; j < n; ++j)
        for(Eigen::Index k = 0; k < q; ++k)
        {
            const double s = x(j, k);
            if(s != 0.0)
                y.col(k) += s * A.col(j);
        }
}

// the distance between two boxes (0 if they overlap)
double box_distance(const Vec3 &alo, const Vec3 &ahi, const Vec3 &blo, const Vec3 &bhi)
{
    double d2 = 0.0;
    for(int k = 0; k < 3; ++k)
    {
        const double g = std::max({0.0, blo(k) - ahi(k), alo(k) - bhi(k)});
        d2 += g * g;
    }
    return std::sqrt(d2);
}
}  // namespace

// ---------------------------------------------------------------------------------------------------------------------
cluster_tree::cluster_tree(const std::vector<Vec3> &x, const std::vector<double> &r, int leaf)
{
    const int n = (int)x.size();
    if((int)r.size() != n)
        throw std::runtime_error("cluster_tree: one radius per point");
    leaf = std::max(leaf, 1);
    perm.resize(n);
    for(int i = 0; i < n; ++i)
        perm[i] = i;
    if(n == 0)
        return;
    // breadth-first: split each node whose size exceeds leaf at the median along the longest side of its points' box
    nodes.push_back(node());
    nodes[0].begin = 0;
    nodes[0].end = n;
    for(std::size_t q = 0; q < nodes.size(); ++q)
    {
        const int b = nodes[q].begin, e = nodes[q].end;
        Vec3 clo = x[perm[b]], chi = clo, lo = clo, hi = clo;
        for(int i = b; i < e; ++i)
        {
            const Vec3 &p = x[perm[i]];
            const Vec3 rr = Vec3::Constant(r[perm[i]]);
            clo = clo.cwiseMin(p);
            chi = chi.cwiseMax(p);
            lo = lo.cwiseMin(p - rr);
            hi = hi.cwiseMax(p + rr);
        }
        nodes[q].lo = lo;
        nodes[q].hi = hi;
        if(e - b <= leaf)
            continue;
        int ax = 0;
        (chi - clo).maxCoeff(&ax);
        if(!(chi(ax) > clo(ax)))
            continue;  // coincident points: not split
        const int m = b + (e - b) / 2;
        std::nth_element(perm.begin() + b, perm.begin() + m, perm.begin() + e,
                         [&x, ax](int i, int j)
                         { return x[i](ax) < x[j](ax); });
        const int c0 = (int)nodes.size();
        nodes.push_back(node());
        nodes.push_back(node());
        nodes[c0].begin = b;
        nodes[c0].end = m;
        nodes[c0 + 1].begin = m;
        nodes[c0 + 1].end = e;
        nodes[q].child[0] = c0;
        nodes[q].child[1] = c0 + 1;
    }
}

// ---------------------------------------------------------------------------------------------------------------------
void hmatrix::build(int t, int s, const hmatrix_options &o, std::vector<std::pair<int, int>> &dense,
                    std::vector<std::pair<int, int>> &adm) const
{
    const auto &a = T.nodes[t], &b = S.nodes[s];
    double d = box_distance(a.lo, a.hi, b.lo, b.hi);
    if(o.mirror_y)
    {
        const Vec3 mlo(b.lo(0), -b.hi(1), b.lo(2)), mhi(b.hi(0), -b.lo(1), b.hi(2));
        d = std::min(d, box_distance(a.lo, a.hi, mlo, mhi));
    }
    if(d > 0.0 && std::max(T.diam(t), S.diam(s)) <= o.eta * d)
    {
        adm.push_back({t, s});
        return;
    }
    const bool lt = T.leaf(t), ls = S.leaf(s);
    if(lt && ls)
    {
        dense.push_back({t, s});
        return;
    }
    if(lt)
    {
        for(int c : b.child)
            build(t, c, o, dense, adm);
        return;
    }
    if(ls)
    {
        for(int c : a.child)
            build(c, s, o, dense, adm);
        return;
    }
    for(int ct : a.child)
        for(int cs : b.child)
            build(ct, cs, o, dense, adm);
}

hmatrix::hmatrix(const std::vector<Vec3> &targets, const std::vector<Vec3> &sources, const std::vector<double> &source_size,
                 int ncomp, const kernel &f, const hmatrix_options &o)
    : nt((int)targets.size()), ns((int)sources.size()), nc(ncomp)
{
    if(nc < 1)
        throw std::runtime_error("hmatrix: at least one component");
    if(nt == 0 || ns == 0)
        return;
    T = cluster_tree(targets, std::vector<double>(nt, 0.0), o.leaf);
    S = cluster_tree(sources, source_size, o.leaf);
    tpos.resize(nt);
    spos.resize(ns);
    for(int p = 0; p < nt; ++p)
        tpos[T.perm[p]] = p;
    for(int p = 0; p < ns; ++p)
        spos[S.perm[p]] = p;

    std::vector<std::pair<int, int>> dl, al;
    build(0, 0, o, dl, al);
    const int nd = (int)dl.size(), na = (int)al.size();
    blocks.resize(nd + na);
    for(int q = 0; q < nd + na; ++q)
    {
        const auto &pr = q < nd ? dl[q] : al[q - nd];
        block &B = blocks[q];
        B.t0 = T.nodes[pr.first].begin;
        B.t1 = T.nodes[pr.first].end;
        B.s0 = S.nodes[pr.second].begin;
        B.s1 = S.nodes[pr.second].end;
        B.admissible = q >= nd;
    }

    // the dense blocks first (all components at once); their largest entries set the scale of a zero pivot
    std::vector<double> scale(nc, 0.0);
#pragma omp parallel
    {
        std::vector<double> k(nc), sc(nc, 0.0);
#pragma omp for schedule(dynamic, 4)
        for(int q = 0; q < nd; ++q)
        {
            block &B = blocks[q];
            const int m = B.t1 - B.t0, n = B.s1 - B.s0;
            B.D.resize(m, (Eigen::Index)n * nc);
            for(int j = 0; j < n; ++j)
                for(int i = 0; i < m; ++i)
                {
                    f(T.perm[B.t0 + i], S.perm[B.s0 + j], k.data());
                    for(int c = 0; c < nc; ++c)
                    {
                        B.D(i, (Eigen::Index)c * n + j) = k[c];
                        sc[c] = std::max(sc[c], std::fabs(k[c]));
                    }
                }
        }
#pragma omp critical
        for(int c = 0; c < nc; ++c)
            scale[c] = std::max(scale[c], sc[c]);
    }

    // the admissible blocks: ACA with partial pivoting per component
    int mr = 0;
#pragma omp parallel
    {
        std::vector<double> k(nc);
        int mrl = 0;
#pragma omp for schedule(dynamic, 4)
        for(int q = nd; q < nd + na; ++q)
        {
            block &B = blocks[q];
            const int m = B.t1 - B.t0, n = B.s1 - B.s0;
            B.lr.resize(nc);
            for(int c = 0; c < nc; ++c)
            {
                const double tiny = scale[c] > 0.0 ? 1.0e-14 * scale[c] : 1.0e-300;
                auto K = [&](int i, int j)
                {f(T.perm[B.t0 + i], S.perm[B.s0 + j], k.data()); return k[c]; };
                std::vector<Eigen::VectorXd> us, vs;
                std::vector<char> used(m, 0), usedc(n, 0);
                double S2 = 0.0;
                int i = 0;
                const int kmax = std::min(m, n);
                unsigned lcg = 2654435761u * (unsigned)(q * nc + c + 1);
                for(;;)
                {
                    int zero = 0;
                    while((int)us.size() < kmax)
                    {
                        used[i] = 1;
                        Eigen::VectorXd row(n);
                        for(int j = 0; j < n; ++j)
                            row(j) = K(i, j);
                        for(std::size_t l = 0; l < us.size(); ++l)
                            row -= us[l](i) * vs[l];
                        int jp = 0;
                        const double piv = row.cwiseAbs().maxCoeff(&jp);
                        if(!(piv > tiny))
                        {
                            if(us.empty())
                            {
                                // a zero first row: look for a non-zero entry in three columns (else a zero block)
                                int inew = -1;
                                for(int tq = 0; tq < 3 && inew < 0; ++tq)
                                {
                                    const int jq = std::min(n - 1, (tq * n) / 3 + n / 6);
                                    double best = tiny;
                                    for(int r = 0; r < m; ++r)
                                        if(!used[r])
                                        {
                                            const double v = std::fabs(K(r, jq));
                                            if(v > best)
                                            {
                                                best = v;
                                                inew = r;
                                            }
                                        }
                                }
                                if(inew < 0)
                                    break;
                                i = inew;
                                continue;
                            }
                            if(++zero >= 3)
                                break;
                            int inew = -1;
                            double best = -1.0;
                            for(int r = 0; r < m; ++r)
                                if(!used[r] && std::fabs(us.back()(r)) > best)
                                {
                                    best = std::fabs(us.back()(r));
                                    inew = r;
                                }
                            if(inew < 0)
                                break;
                            i = inew;
                            continue;
                        }
                        usedc[jp] = 1;
                        const Eigen::VectorXd v = row / row(jp);
                        Eigen::VectorXd u(m);
                        for(int r = 0; r < m; ++r)
                            u(r) = K(r, jp);
                        for(std::size_t l = 0; l < us.size(); ++l)
                            u -= vs[l](jp) * us[l];
                        const double uu = u.squaredNorm(), vv = v.squaredNorm();
                        double cross = 0.0;
                        for(std::size_t l = 0; l < us.size(); ++l)
                            cross += u.dot(us[l]) * v.dot(vs[l]);
                        S2 += uu * vv + 2.0 * cross;
                        us.push_back(u);
                        vs.push_back(v);
                        if(uu * vv <= o.eps * o.eps * std::max(S2, 0.0))
                            break;
                        int inew = -1;
                        double best = -1.0;
                        for(int r = 0; r < m; ++r)
                            if(!used[r] && std::fabs(u(r)) > best)
                            {
                                best = std::fabs(u(r));
                                inew = r;
                            }
                        if(inew < 0)
                            break;
                        i = inew;
                    }
                    if((int)us.size() >= kmax)
                        break;
                    // the check: the residual in rows and columns not used, picked pseudo-randomly; one too large restarts the
                    // cross approximation from its largest row. Partial pivoting alone misses parts of blocks such as [0 A; B 0]
                    // (the pivots stay in the rows of A), and stops early beside zero rows
                    const double thr = std::max(tiny, 10.0 * o.eps * std::sqrt(std::max(S2, 0.0) / ((double)m * n)));
                    // stratified over the positions (the clusters are contiguous ranges of positions, so every part of the
                    // block's clusters is looked at), with a pseudo-random offset per pass
                    int bad = -1;
                    lcg = 1664525u * lcg + 1013904223u;
                    const double off = (lcg % 1024u) / 1024.0;
                    for(int t = 0; t < 16 && bad < 0; ++t)
                    {
                        if(t % 2 == 0)
                        {
                            int r = std::min(m - 1, (int)((t / 2 + off) * m / 8.0));
                            for(int z = 0; z < m && used[r]; ++z)
                                r = (r + 1) % m;
                            if(used[r])
                                continue;
                            used[r] = 1;
                            Eigen::VectorXd row(n);
                            for(int j = 0; j < n; ++j)
                                row(j) = K(r, j);
                            for(std::size_t l = 0; l < us.size(); ++l)
                                row -= us[l](r) * vs[l];
                            if(row.cwiseAbs().maxCoeff() > thr)
                                bad = r;
                        }
                        else
                        {
                            int jq = std::min(n - 1, (int)((t / 2 + off) * n / 8.0));
                            for(int z = 0; z < n && usedc[jq]; ++z)
                                jq = (jq + 1) % n;
                            if(usedc[jq])
                                continue;
                            usedc[jq] = 1;
                            Eigen::VectorXd col(m);
                            for(int r = 0; r < m; ++r)
                                col(r) = K(r, jq);
                            for(std::size_t l = 0; l < us.size(); ++l)
                                col -= vs[l](jq) * us[l];
                            int rb = 0;
                            if(col.cwiseAbs().maxCoeff(&rb) > thr)
                                bad = rb;
                        }
                    }
                    if(bad < 0)
                        break;
                    i = bad;
                }
                const int rk = (int)us.size();
                lowrank &lr = B.lr[c];
                if((long)rk * (m + n) >= (long)m * n)
                {
                    lr.dense = true;
                    lr.D.resize(m, n);
                    for(int j = 0; j < n; ++j)
                        for(int r = 0; r < m; ++r)
                            lr.D(r, j) = K(r, j);
                }
                else
                {
                    lr.U.resize(m, rk);
                    lr.V.resize(n, rk);
                    for(int l = 0; l < rk; ++l)
                    {
                        lr.U.col(l) = us[l];
                        lr.V.col(l) = vs[l];
                    }
                    mrl = std::max(mrl, rk);
                }
            }
        }
#pragma omp critical
        mr = std::max(mr, mrl);
    }
    maxrank = mr;
}

void hmatrix::apply(const std::vector<int> &cs, const Eigen::MatrixXd &X, std::vector<Eigen::MatrixXd> &Y) const
{
    if(X.rows() != ns)
        throw std::runtime_error("hmatrix::apply: X has the wrong number of rows");
    const int q = (int)X.cols(), ncs = (int)cs.size();
    for(int c : cs)
        if(c < 0 || c >= nc)
            throw std::runtime_error("hmatrix::apply: no such component");
    Y.assign(ncs, Eigen::MatrixXd::Zero(nt, q));
    if(nt == 0 || ns == 0)
        return;
    Eigen::MatrixXd Xp(ns, q);
    for(int p = 0; p < ns; ++p)
        Xp.row(p) = X.row(S.perm[p]);
    std::vector<Eigen::MatrixXd> Yp(ncs, Eigen::MatrixXd::Zero(nt, q));
    const int nb = (int)blocks.size();
#pragma omp parallel
    {
        std::vector<Eigen::MatrixXd> Yl(ncs, Eigen::MatrixXd::Zero(nt, q));
#pragma omp for schedule(dynamic, 8) nowait
        for(int b = 0; b < nb; ++b)
        {
            const block &B = blocks[b];
            const int m = B.t1 - B.t0, n = B.s1 - B.s0;
            const auto x = Xp.middleRows(B.s0, n);
            for(int ci = 0; ci < ncs; ++ci)
            {
                const int c = cs[ci];
                auto y = Yl[ci].middleRows(B.t0, m);
                if(!B.admissible)
                    add_product(y, B.D.middleCols((Eigen::Index)c * n, n), x);
                else if(B.lr[c].dense)
                    add_product(y, B.lr[c].D, x);
                else if(B.lr[c].U.cols() > 0)
                {
                    const Eigen::MatrixXd &Vc = B.lr[c].V;
                    Eigen::MatrixXd t(Vc.cols(), x.cols());
                    for(Eigen::Index l = 0; l < Vc.cols(); ++l)
                        for(Eigen::Index k = 0; k < x.cols(); ++k)
                            t(l, k) = Vc.col(l).dot(x.col(k));
                    add_product(y, B.lr[c].U, t);
                }
            }
        }
#pragma omp critical
        for(int ci = 0; ci < ncs; ++ci)
            Yp[ci] += Yl[ci];
    }
    for(int ci = 0; ci < ncs; ++ci)
        for(int p = 0; p < nt; ++p)
            Y[ci].row(T.perm[p]) = Yp[ci].row(p);
}

Eigen::MatrixXd hmatrix::apply(int c, const Eigen::MatrixXd &X) const
{
    std::vector<Eigen::MatrixXd> Y;
    apply(std::vector<int>{c}, X, Y);
    return Y[0];
}

std::vector<Eigen::MatrixXcd> hmatrix::apply(const std::vector<int> &cs, const Eigen::MatrixXcd &X) const
{
    const Eigen::Index q = X.cols();
    Eigen::MatrixXd R(X.rows(), 2 * q);
    R.leftCols(q) = X.real();
    R.rightCols(q) = X.imag();
    std::vector<Eigen::MatrixXd> Y;
    apply(cs, R, Y);
    std::vector<Eigen::MatrixXcd> Z(cs.size());
    for(std::size_t c = 0; c < cs.size(); ++c)
    {
        Z[c].resize(nt, q);
        Z[c].real() = Y[c].leftCols(q);
        Z[c].imag() = Y[c].rightCols(q);
    }
    return Z;
}

Eigen::MatrixXcd hmatrix::apply(int c, const Eigen::MatrixXcd &X) const
{
    return apply(std::vector<int>{c}, X)[0];
}

void hmatrix::near_field(const std::function<void(int i, int j, const double *k)> &f) const
{
    std::vector<double> k(nc);
    for(const block &B : blocks)
    {
        if(B.admissible)
            continue;
        const int m = B.t1 - B.t0, n = B.s1 - B.s0;
        for(int j = 0; j < n; ++j)
            for(int i = 0; i < m; ++i)
            {
                for(int c = 0; c < nc; ++c)
                    k[c] = B.D(i, (Eigen::Index)c * n + j);
                f(T.perm[B.t0 + i], S.perm[B.s0 + j], k.data());
            }
    }
}

double hmatrix::entry(int c, int i, int j) const
{
    const int pi = tpos.at(i), pj = spos.at(j);
    for(const block &B : blocks)
    {
        if(pi < B.t0 || pi >= B.t1 || pj < B.s0 || pj >= B.s1)
            continue;
        const int r = pi - B.t0, q = pj - B.s0, n = B.s1 - B.s0;
        if(!B.admissible)
            return B.D(r, (Eigen::Index)c * n + q);
        const lowrank &lr = B.lr[c];
        if(lr.dense)
            return lr.D(r, q);
        return lr.U.cols() > 0 ? lr.U.row(r).dot(lr.V.row(q)) : 0.0;
    }
    throw std::runtime_error("hmatrix::entry: no block holds the entry");
}

std::size_t hmatrix::stored() const
{
    std::size_t s = 0;
    for(const block &B : blocks)
    {
        s += (std::size_t)B.D.size();
        for(const lowrank &lr : B.lr)
            s += (std::size_t)(lr.U.size() + lr.V.size() + lr.D.size());
    }
    return s;
}

double hmatrix::ratio() const
{
    const double full = (double)nt * (double)ns * (double)nc;
    return full > 0.0 ? (double)stored() / full : 0.0;
}

std::size_t hmatrix::near_entries() const
{
    std::size_t s = 0;
    for(const block &B : blocks)
        if(!B.admissible)
            s += (std::size_t)(B.t1 - B.t0) * (std::size_t)(B.s1 - B.s0);
    return s;
}

// ---------------------------------------------------------------------------------------------------------------------
std::vector<gmres_result> gmres(const cplx_block_operator &A, const cplx_block_operator &P, const Eigen::MatrixXcd &B,
                                Eigen::MatrixXcd &X, double tol, int restart, int maxit)
{
    const Eigen::Index n = B.rows();
    const int q = (int)B.cols();
    std::vector<gmres_result> res(q);
    if(X.rows() != n || X.cols() != q)
        X = Eigen::MatrixXcd::Zero(n, q);
    restart = std::max(1, restart);
    std::vector<double> bn(q);
    for(int k = 0; k < q; ++k)
        bn[k] = B.col(k).norm();
    for(int k = 0; k < q; ++k)
        if(!(bn[k] > 0.0))
        {
            X.col(k).setZero();
            res[k].converged = true;
        }
    // per column: the Krylov basis, the Hessenberg matrix in Givens-rotated form, the rotations and the residual vector
    std::vector<Eigen::MatrixXcd> V(q), H(q);
    std::vector<std::vector<double>> cs(q, std::vector<double>(restart));
    std::vector<std::vector<cplx>> sn(q, std::vector<cplx>(restart));
    std::vector<Eigen::VectorXcd> g(q);
    Eigen::MatrixXcd R, W, Z;
    // the columns to iterate (not converged, iterations left)
    auto pending = [&]()
    {
        std::vector<int> a;
        for(int k = 0; k < q; ++k)
            if(!res[k].converged && res[k].iterations < maxit)
                a.push_back(k);
        return a;
    };
    // the true residuals of the columns a; converged ones marked
    auto residuals = [&](const std::vector<int> &a)
    {
        Eigen::MatrixXcd Xa(n, a.size()), Ya;
        for(std::size_t t = 0; t < a.size(); ++t)
            Xa.col(t) = X.col(a[t]);
        A(Xa, Ya);
        R.resize(n, a.size());
        for(std::size_t t = 0; t < a.size(); ++t)
        {
            const int k = a[t];
            R.col(t) = B.col(k) - Ya.col(t);
            res[k].residual = R.col(t).norm() / bn[k];
            if(res[k].residual <= tol)
                res[k].converged = true;
        }
    };
    std::vector<int> act = pending();
    if(!act.empty())
        residuals(act);
    for(;;)
    {
        // a cycle for the columns not converged
        std::vector<int> cyc, rcol;
        for(std::size_t t = 0; t < act.size(); ++t)
            if(!res[act[t]].converged && res[act[t]].iterations < maxit)
            {
                cyc.push_back(act[t]);
                rcol.push_back((int)t);
            }
        if(cyc.empty())
            break;
        for(std::size_t t = 0; t < cyc.size(); ++t)
        {
            const int k = cyc[t];
            const double beta = R.col(rcol[t]).norm();
            V[k].resize(n, restart + 1);
            H[k] = Eigen::MatrixXcd::Zero(restart + 1, restart);
            V[k].col(0) = R.col(rcol[t]) / beta;
            g[k] = Eigen::VectorXcd::Zero(restart + 1);
            g[k](0) = beta;
        }
        std::vector<int> steps(q, 0);  // the Arnoldi steps of this cycle per column
        std::vector<int> run = cyc;    // the columns still stepping in this cycle
        for(int j = 0; j < restart && !run.empty(); ++j)
        {
            Z.resize(n, run.size());
            for(std::size_t t = 0; t < run.size(); ++t)
                Z.col(t) = V[run[t]].col(j);
            if(P)
            {
                Eigen::MatrixXcd PZ;
                P(Z, PZ);
                Z = PZ;
            }
            A(Z, W);
            std::vector<int> next;
            for(std::size_t t = 0; t < run.size(); ++t)
            {
                const int k = run[t];
                Eigen::VectorXcd w = W.col(t);
                ++res[k].iterations;
                for(int i = 0; i <= j; ++i)
                {
                    H[k](i, j) = V[k].col(i).dot(w);  // conjugates V
                    w -= H[k](i, j) * V[k].col(i);
                }
                const double hn = w.norm();
                H[k](j + 1, j) = hn;
                if(hn > 0.0)
                    V[k].col(j + 1) = w / hn;
                for(int i = 0; i < j; ++i)
                {
                    const cplx a = H[k](i, j), c = H[k](i + 1, j);
                    H[k](i, j) = cs[k][i] * a + sn[k][i] * c;
                    H[k](i + 1, j) = -std::conj(sn[k][i]) * a + cs[k][i] * c;
                }
                const cplx a = H[k](j, j), c = H[k](j + 1, j);
                const double aa = std::abs(a), tt = std::hypot(aa, std::abs(c));
                if(tt == 0.0)
                {
                    cs[k][j] = 1.0;
                    sn[k][j] = 0.0;
                }
                else if(aa == 0.0)
                {
                    cs[k][j] = 0.0;
                    sn[k][j] = std::conj(c) / std::abs(c);
                }
                else
                {
                    cs[k][j] = aa / tt;
                    sn[k][j] = (a / aa) * std::conj(c) / tt;
                }
                H[k](j, j) = cs[k][j] * a + sn[k][j] * c;
                H[k](j + 1, j) = 0.0;
                g[k](j + 1) = -std::conj(sn[k][j]) * g[k](j);
                g[k](j) = cs[k][j] * g[k](j);
                steps[k] = j + 1;
                const double est = std::abs(g[k](j + 1)) / bn[k];
                if(!(est <= tol) && hn > 0.0 && res[k].iterations < maxit)
                    next.push_back(k);
            }
            run = next;
        }
        // the update x += P V y of every column of the cycle (y from the triangular system), all at once
        Eigen::MatrixXcd U(n, cyc.size());
        for(std::size_t t = 0; t < cyc.size(); ++t)
        {
            const int k = cyc[t], m = steps[k];
            const Eigen::VectorXcd y = H[k].topLeftCorner(m, m).triangularView<Eigen::Upper>().solve(g[k].head(m));
            U.col(t) = V[k].leftCols(m) * y;
        }
        if(P)
        {
            Eigen::MatrixXcd PU;
            P(U, PU);
            U = PU;
        }
        for(std::size_t t = 0; t < cyc.size(); ++t)
            X.col(cyc[t]) += U.col(t);
        act = cyc;
        residuals(act);
    }
    return res;
}

gmres_result gmres(const cplx_operator &A, const cplx_operator &P, const Eigen::VectorXcd &b, Eigen::VectorXcd &x,
                   double tol, int restart, int maxit)
{
    cplx_block_operator Ab = [&A](const Eigen::MatrixXcd &Xm, Eigen::MatrixXcd &Ym)
    {
        Ym.resize(Xm.rows(), Xm.cols());
        Eigen::VectorXcd y;
        for(Eigen::Index k = 0; k < Xm.cols(); ++k)
        {
            A(Xm.col(k), y);
            Ym.col(k) = y;
        }
    };
    cplx_block_operator Pb;
    if(P)
        Pb = [&P](const Eigen::MatrixXcd &Xm, Eigen::MatrixXcd &Ym)
        {
            Ym.resize(Xm.rows(), Xm.cols());
            Eigen::VectorXcd y;
            for(Eigen::Index k = 0; k < Xm.cols(); ++k)
            {
                P(Xm.col(k), y);
                Ym.col(k) = y;
            }
        };
    Eigen::MatrixXcd Xm;
    if(x.size() == b.size())
        Xm = x;
    const auto r = gmres(Ab, Pb, Eigen::MatrixXcd(b), Xm, tol, restart, maxit);
    x = Xm.col(0);
    return r[0];
}
}  // namespace coral
