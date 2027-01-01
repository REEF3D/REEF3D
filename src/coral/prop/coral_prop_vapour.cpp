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
#include"coral/prop/coral_prop_vapour.h"
#include"coral/core/coral_parallel.h"
#include<algorithm>
#include<array>
#include<cmath>
#include<functional>
#include<optional>
#include<stdexcept>

namespace coral
{

namespace
{
    // the condition on the surface of a cavity: the last part of its length, and the last cells, where it goes over to that on the blade (the
    // surface is steep there); the largest logarithm of the speed on the blade over that on the surface (it is the beginning of a series)
    constexpr double FALL = 0.2, CELLS = 3.0, MOST = 0.6;

    // n in pieces of 'size' on the threads, the last one up to twice as long. Pieces of a multiple of 8 rows or columns give the bytes of
    // the whole in Eigen's products, for any number of threads
    void pieces(int n, int size, const std::function<void(int, int)> &f)
    {
        const int m = std::max(1, n/size);
        parallel_for(m, [&](int k) {f(k*size, k + 1 < m ? size : n - k*size);});
    }

    // LU factorization with partial pivoting: the steps of Eigen's PartialPivLU, its products and solutions on the threads
    class dense_lu
    {
    public:
        explicit dense_lu(MatX &&A) : A_(std::move(A)), swap_((size_t)A_.rows()) {factor(0, (int)A_.rows(), 256);}
        void solve(MatX &x) const
        {
            pieces((int)x.cols(), 8, [&](int c, int m)
            {
                auto y = x.middleCols(c, m);
                exchange(y, 0, (int)A_.rows());
                A_.triangularView<Eigen::UnitLower>().solveInPlace(y);
                A_.triangularView<Eigen::Upper>().solveInPlace(y);
            });
        }
        void solve(VecX &x) const
        {
            exchange(x, 0, (int)A_.rows());
            A_.triangularView<Eigen::UnitLower>().solveInPlace(x);
            A_.triangularView<Eigen::Upper>().solveInPlace(x);
        }

    private:
        template<class T> void exchange(T &&x, int from, int to) const {for(int i = from; i < to; ++i) if(swap_[(size_t)i] != i) x.row(i).swap(x.row(swap_[(size_t)i]));}
        // the columns c0 .. c0 + size - 1, from the row c0 down
        void factor(int c0, int size, int largest)
        {
            const int n = (int)A_.rows(), end = c0 + size;
            if(size <= 16)
            {
                for(int k = c0; k < end; ++k)
                {
                    int p;
                    const double top = A_.col(k).tail(n - k).cwiseAbs().maxCoeff(&p);
                    swap_[(size_t)k] = p += k;
                    if(top != 0.0)
                    {
                        if(p != k) A_.row(k).segment(c0, size).swap(A_.row(p).segment(c0, size));
                        A_.col(k).tail(n - k - 1) /= A_(k, k);
                    }
                    if(k + 1 < n) A_.block(k + 1, k + 1, n - k - 1, end - k - 1).noalias() -= A_.col(k).tail(n - k - 1)*A_.row(k).segment(k + 1, end - k - 1);
                }
                return;
            }
            const int nb = std::min(std::max(size/8/16*16, 8), largest);
            for(int k = c0; k < end; k += nb)
            {
                const int m = std::min(nb, end - k), below = n - k - m, right = end - k - m;
                const bool worth = (double)below*right*m > 2.0e5;       // less is done before the threads have begun
                factor(k, m, 16);
                if(k > c0) exchange(A_.middleCols(c0, k - c0), k, k + m);
                if(right == 0) continue;
                const auto L = A_.block(k, k, m, m).triangularView<Eigen::UnitLower>();
                const auto down = A_.block(k + m, k, below, m);
                auto update = [&](int c, int w)
                {
                    exchange(A_.middleCols(c, w), k, k + m);
                    auto U = A_.block(k, c, m, w);
                    L.solveInPlace(U);
                };
                if(below == 0) {update(k + m, right); continue;}
                if(right >= 32 && worth) pieces(right, 16, [&](int c, int w) {update(k + m + c, w); A_.block(k + m, k + m + c, below, w).noalias() -= down*A_.block(k, k + m + c, m, w);});
                else
                {
                    update(k + m, right);
                    pieces(below, worth ? 96 : below, [&](int r, int h) {A_.block(k + m + r, k + m, h, right).noalias() -= down.middleRows(r, h)*A_.block(k, k + m, m, right);});
                }
            }
        }
        MatX A_;
        std::vector<int> swap_;
    };
}

prop_vapour::prop_vapour(const prop_bem &b, bool face) : N_(b.panels()), Z_(b.sectors()), nc_(b.blade_.ni/2), nb_(b.ns_), ns_(face ? 2*b.ns_ : b.ns_)
{
    if(b.Gu_.empty()) throw std::runtime_error("prop_vapour: body and wake must be set for unsteady flow");
    ne_ = nc_ - 2;
    const prop_grid &B = b.blade_;
    // the edge of the panels ahead of cell e of a strip: from its inner to its outer end
    auto across = [&](int e, int j) {const int i = j < nb_ ? nc_ + e : nc_ - e, l = j%nb_; return Vec3(B.at(i, l + 1) - B.at(i, l));};
    for(int e = -1; e < ne_; ++e)
        for(int j = 0; j < ns_; ++j)
        {
            // on the face the way with the flow is against the numbers of the panels
            const int i = row(e, j);
            const bool back = j < nb_;
            const prop_bem::stencil &t = b.grad_[i];
            const prop_panel &p = b.pan_[i];
            geometry c;
            c.ta = back ? t.ta : Vec3(-t.ta); c.tb = t.tb; c.n = p.n; c.ds = back ? t.ds : b.grad_[i + nb_].ds;
            const Vec3 m = c.ta.cross(c.tb);
            c.ga = c.tb.cross(m)/m.squaredNorm();
            c.gb = m.cross(c.ta)/m.squaredNorm();
            c.length = 2.0*p.S/(across(e, j).norm() + across(e + 1, j).norm());
            c.bend = c.way = 0.0;
            if(e >= 0)
            {
                const geometry &d = at(e - 1, j);
                c.way = e > 0 ? d.way + d.length : 0.0;
                const double x = 0.5*(c.n - d.n).dot((p.c - b.pan_[row(e - 1, j)].c).normalized());
                c.bend = 4.0*std::asin(std::min(1.0, std::max(-1.0, x)))/(c.length + d.length);
            }
            for(int k = 0; k < 3; ++k) {c.b[k] = t.b[k]; c.kb[k] = t.k[3 + k];}
            g_.push_back(c);
            if(e < 0) continue;
            x_.push_back(p.c);
            S_.push_back(p.S);
        }
    mi_.assign((size_t)(ne_ + 1)*ns_, Vec3::Zero());
    mj_.assign((size_t)ne_*(ns_ + 1), Vec3::Zero());
    for(int e = 0; e < ne_; ++e)
        for(int j = 0; j < ns_; ++j)
        {
            const bool back = j < nb_;
            const int l = j%nb_, i0 = back ? nc_ + e : nc_ - e, i1 = back ? i0 + 1 : i0 - 1;
            const Vec3 a = back ? across(e + 1, j) : Vec3(-across(e + 1, j)), d = back ? Vec3(B.at(i0, l) - B.at(i1, l)) : Vec3(B.at(i1, l) - B.at(i0, l));
            mi_[(size_t)(e + 1)*ns_ + j] = a.cross((at(e, j).n + at(std::min(ne_ - 1, e + 1), j).n).normalized());
            if(l > 0) mj_[(size_t)e*(ns_ + 1) + j] = d.cross((at(e, j).n + at(e, j - 1).n).normalized());
        }
    answer(b.Gu_);
    C_.assign(Z_, matrix_rows(N_, cells()));
    for(int p = 0; p < cells(); ++p)                             // solve() uses the threads
    {
        MatX r(N_, Z_);
        for(int k = 0; k < Z_; ++k) r.col(k) = -b.S_[(Z_ - k)%Z_].col(panel(p));
        const MatX x = b.solve(r);
        for(int k = 0; k < Z_; ++k) C_[k].col(p) = x.col(k);
    }
    q_ = hb_ = limit = MatX::Zero(cells(), Z_);
    from_ = MatX::Constant(2*ns_, Z_, -1.0);
    open_ = end_ = MatX::Zero(2*ns_, Z_);
    flow_ = start = nose_ = MatX::Zero(ns_, Z_);
    phi1_ = phi2_ = MatX::Zero(N_, Z_);
    v_.assign((size_t)cells()*Z_, Vec3::Zero());
    // the rows of phi that the solution needs before its end: the cells and the edge, with those of their gradients
    need_.assign((size_t)std::max(1, N_/ROWS), 0);
    auto needs = [&](int i) {need_[std::min(need_.size() - 1, (size_t)(i/ROWS))] = 1;};
    for(int e = -1; e < ne_; ++e) for(int j = 0; j < ns_; ++j) {needs(row(e, j)); for(int k : at(e, j).kb) needs(k);}
    for(int s = 0; s < nb_; ++s) for(int i : {s, (b.blade_.ni - 1)*nb_ + s}) {needs(i); for(int k : b.grad_[i].k) needs(k);}
}

double prop_vapour::volume(int k) const {double v = 0.0; for(int c = 0; c < cells(); ++c) v += volume(c, k); return v;}
double prop_vapour::rate(int k) const {double v = 0.0; for(int c = 0; c < cells(); ++c) v += S_[(size_t)c]*q_(c, k); return v;}
double prop_vapour::covered(int c, int k) const
{
    const int s = part(c, k);
    return s < 0 ? 0.0 : std::min(1.0, std::max(0.0, end_(s, k) - c/ns_));
}
int prop_vapour::part(int c, int k) const
{
    const int e = c/ns_;
    for(int s = c%ns_; s < 2*ns_; s += ns_) if(from_(s, k) >= 0.0 && e >= (int)from_(s, k) && e <= (int)std::floor(end_(s, k))) return s;
    return -1;
}
double prop_vapour::area(int k) const {double a = 0.0; for(int c = 0; c < cells(); ++c) a += S_[(size_t)c]*covered(c, k); return a;}
prop_volume prop_vapour::lump(int k, int j) const
{
    prop_volume a{Vec3::Zero(), 0.0, 0.0};
    Vec3 m = Vec3::Zero();                                      // no volume: the middle of the strip
    double S = 0.0;
    for(int c = j; c < cells(); c += ns_)
    {
        a.V += volume(c, k);
        a.Vt += S_[(size_t)c]*q_(c, k);
        a.y += volume(c, k)*x_[(size_t)c];
        m += S_[(size_t)c]*x_[(size_t)c];
        S += S_[(size_t)c];
    }
    a.y = a.V > 0.0 ? Vec3(a.y/a.V) : Vec3(m/S);
    return a;
}

void prop_vapour::save(state_out &o) const {for(const MatX *m : {&q_, &hb_, &from_, &end_, &open_, &flow_, &phi1_, &phi2_, &nose_}) o.m(*m);}

bool prop_vapour::load(state_in &o)
{
    for(MatX *m : {&q_, &hb_, &from_, &end_, &open_, &flow_, &phi1_, &phi2_, &nose_})
    {
        const Eigen::Index r = m->rows(), c = m->cols();
        o.m(*m);
        if(!o.ok || m->rows() != r || m->cols() != c) return o.ok = false;
    }
    return true;
}

// the lines of the cells by phi (w, a column per line) times the response of phi to the unknowns
void prop_vapour::by_phi(matrix_rows &J, const std::vector<std::vector<int>> &on, const std::vector<int> &o1, const std::vector<MatX> &w) const
{
    for(int k = 0; k < Z_; ++k)
    {
        const int na = (int)on[k].size();
        if(na == 0) continue;
        std::vector<int> r;                                     // the values of phi that count
        for(int i = 0; i < N_; ++i) if(w[k].row(i).cwiseAbs().maxCoeff() > 0.0) r.push_back(i);
        const int nr = (int)r.size();
        if(nr == 0) continue;
        MatX W(na, nr);
        for(int i = 0; i < nr; ++i) W.col(i) = w[k].row(r[(size_t)i]).transpose();
        for(int m = 0; m < Z_; ++m)
        {
            const std::vector<int> &a = on[m];
            const int d = (k - m + Z_)%Z_, nq = (int)a.size();
            MatX X(nr, nb_ + nq);
            pieces(nr, 64, [&](int i0, int h)
            {
                for(int i = i0; i < i0 + h; ++i)
                {
                    const double *g = &H_[d](r[(size_t)i], 0), *s = &C_[d](r[(size_t)i], 0);
                    for(int j = 0; j < nb_; ++j) X(i, j) = g[j];
                    for(int q = 0; q < nq; ++q) X(i, nb_ + q) = s[a[(size_t)q]];
                }
            });
            pieces(na, 16, [&](int i0, int h)
            {
                const MatX Y = W.middleRows(i0, h)*X;
                J.block(o1[k] + i0, m*nb_, h, nb_) += Y.leftCols(nb_);
                J.block(o1[k] + i0, o1[m], h, nq) += Y.rightCols(nq);
            });
        }
    }
}

void prop_vapour::answer(const std::vector<MatX> &G)
{
    G_ = G;
    H_.clear();
    for(const MatX &q : G_) H_.emplace_back(q);
}

void prop_vapour::solve(prop_bem &b, const std::vector<std::vector<Vec3>> &Vin, const MatX &base0, double cdt, MatX &old)
{
    const int nl = cells();
    const double ch = 1.0/dt_;
    double Vr = 0.0;
    for(const std::vector<Vec3> &x : Vin) for(const Vec3 &u : x) Vr = std::max(Vr, u.norm());
    // the inflow along the surface at the cells, rows from -1 on
    const int nr = (ne_ + 1)*ns_;
    std::vector<Vec3> Vt((size_t)nr*Z_);
    MatX Va = MatX::Zero(nr, Z_), Vb(nr, Z_), V2(nr, Z_);
    for(int k = 0; k < Z_; ++k)
        for(int e = -1; e < ne_; ++e)
            for(int j = 0; j < ns_; ++j)
            {
                const geometry &g = at(e, j);
                const Vec3 &V = Vin[k][row(e, j)];
                const int r = (e + 1)*ns_ + j;
                Vt[(size_t)k*nr + r] = V - g.n*g.n.dot(V);
                // along the strip from the cell before to this one: exact for a uniform inflow, whatever the turn at the leading edge
                if(e >= 0)
                {
                    const Vec3 &x0 = e > 0 ? x_[(size_t)(e - 1)*ns_ + j] : b.pan_[row(-1, j)].c;
                    Va(r, k) = 0.5*(V + Vin[k][row(e - 1, j)]).dot(x_[(size_t)e*ns_ + j] - x0)/g.ds;
                }
                Vb(r, k) = V.dot(g.tb);
                V2(r, k) = V.squaredNorm();
            }
    const MatX hb0 = hb_;
    MatX phi;
    // dphi/dt of the share of the sources is of first order, as their thickness: with three levels the blow of a cavity that closes
    // would be followed by a third of it as suction, and that by a false cavity
    if(cdt > ch) old -= ch*(phi1_ - 0.5*phi2_);
    const double c2 = cdt - ch;
    MatX fc(N_, Z_);
    auto rate = [&](int i, int k) {return cdt*phi(i, k) - c2*fc(i, k) - old(i, k);};
    MatX qd(nl, Z_), P(nl, Z_);
    MatX jump = b.jump_;
    std::vector<std::vector<int>> on(Z_);                       // cells whose q is unknown
    MatX &open = open_;                                         // reaches the last cell
    const int np = 2*ns_;                                       // parts: s and s + ns are the first and the second cavity of strip s
    MatX gone = MatX::Zero(ns_, Z_), splits = gone;             // too small in this step; how often divided
    int changes = 0, since = 0;                                 // checks of begin and thickness; steps since the last one
    ok_ = false;
    // the end of a cavity lies between these: longer ones have h < 0 at their end, shorter ones h > 0
    MatX low = MatX::Constant(np, Z_, -1.0), high = MatX::Constant(np, Z_, 1.0e9);
    auto fresh = [&](int j, int k) {low(j, k) = -1.0; high(j, k) = 1.0e9;};
    MatX moved = MatX::Zero(np, Z_), back = moved, over = moved;    // how often an end has left the last edge; over the edge of a cell
    MatX late = moved;                                          // how often a begin has moved back
    auto cav = [&](int j, int k) {return from_(j, k) >= 0.0;};
    auto last = [&](int j, int k) {return std::min(ne_ - 1, (int)std::floor(end_(j, k)));};

    // a strip with one cavity has it as the first part; two that meet are one
    auto tidy = [&](int j, int k)
    {
        const int s = j + ns_;
        if(!cav(s, k)) return;
        if(cav(j, k) && end_(j, k) < from_(s, k) - 1.0) return;
        if(!cav(j, k)) from_(j, k) = from_(s, k);
        for(MatX *m : {&end_, &open_, &back, &moved}) (*m)(j, k) = (*m)(s, k);
        from_(s, k) = -1.0;
        open(s, k) = back(s, k) = 0.0;
        fresh(j, k);
        fresh(s, k);
    };
    // for the velocity on a cell: how much its downstream edge counts, 1 without a cavity
    auto next = [&](int e, int j, int k)
    {
        if(e + 1 >= ne_) return 0.0;
        return part(e*ns_ + j, k) >= 0 ? covered((e + 1)*ns_ + j, k) : 1.0;
    };

    // the last step of the jumps, the sources and the ends in their cells: its factors, size and part that was gone (size < 0: not to be
    // checked), and from where
    std::optional<dense_lu> before;
    VecX step;
    MatX jump1, q1, end1, ends1;
    double size = -1.0, way = 1.0;
    auto norm = [&](const VecX &x, int n0) {return std::sqrt((x.head(n0)*(cdt/Vr)).squaredNorm() + x.tail(x.size() - n0).squaredNorm())/Vr;};
    auto advance = [&](const VecX &x, const std::vector<std::vector<int>> &on, const std::vector<int> &o1)
    {
        for(int k = 0; k < Z_; ++k) jump.col(k) += x.segment(k*nb_, nb_);
        for(int k = 0; k < Z_; ++k) for(size_t a = 0; a < on[k].size(); ++a) q_(on[k][a], k) += x(o1[k] + (int)a);
    };

    // how near a cavity is to the trailing edge, from 0.6 of the chord on; and on every strip at the end of the last step
    const double from = 0.6*ne_, behind = ne_ - 1 - from;
    auto reached = [&](int j, int k) {return cav(j, k) ? std::min(1.0, std::max(0.0, (end_(j, k) - from)/behind)) : 0.0;};
    MatX was = MatX::Zero(nb_, Z_);
    for(int k = 0; k < Z_; ++k) for(int j = 0; j < np; ++j) was(j%nb_, k) = std::max(was(j%nb_, k), reached(j, k));

    // a step without a solution is done again with the condition on the blade, that has one, and from there to the surface in four parts.
    // Without a solution for a part the last one that had one is the result (held), and the step counts as not converged
    double share = 1.0;
    int first = 0;                                              // step this part began with
    bool held = false;
    std::array<MatX, 5> kept = {jump, q_, from_, end_, open_};
    auto keep = [&] {kept = {jump, q_, from_, end_, open_};};
    auto restore = [&] {jump = kept[0]; q_ = kept[1]; from_ = kept[2]; end_ = kept[3]; open_ = kept[4];};
    auto again = [&](double part)
    {
        share = part;
        first = steps_;
        changes = since = 0;
        size = -1.0;
        low.setConstant(-1.0);
        high.setConstant(1.0e9);
        for(MatX *m : {&moved, &back, &over, &late, &gone, &splits}) m->setZero();
    };

    for(steps_ = 0; ; ++steps_)
    {
        if(surface && share == 1.0 && first == 0 && steps_ == 50)
        {
            restore();
            again(0.0);
        }
        // what is given behind the cavities
        for(int k = 0; k < Z_; ++k)
        {
            on[k].clear();
            for(int c = 0; c < nl; ++c)
            {
                qd(c, k) = -ch*hb0(c, k);
                if(part(c, k) >= 0) on[k].push_back(c);
                else q_(c, k) = qd(c, k);
            }
        }
        phi = base0;
        fc.setZero();
        const MatX jump0 = jump, q0 = q_;
        int used = 0;                                           // the cells after these have no sources
        for(int k = 0; k < Z_; ++k) for(int c = nl; c > used; --c) if(q0(c - 1, k) != 0.0) used = c;
        used = std::min(nl, (used + 15)/16*16);
        // only what is needed, at the end the rest
        auto potential = [&](bool rest)
        {
            const int m = (int)need_.size();
            parallel_for(m*Z_, [&](int t)
            {
                const int k = t/m, r = t%m*ROWS, h = t%m + 1 < m ? ROWS : N_ - r;
                if((need_[(size_t)(t%m)] != 0) == rest) return;
                auto f = fc.col(k).segment(r, h);
                for(int l = 0; l < Z_; ++l)
                {
                    phi.col(k).segment(r, h).noalias() += G_[(k - l + Z_)%Z_].middleRows(r, h)*jump0.col(l);
                    if(used > 0) f.noalias() += C_[(k - l + Z_)%Z_].block(r, 0, h, used)*q0.col(l).head(used);
                }
                phi.col(k).segment(r, h) += f;
            });
        };
        potential(false);
        // velocity on the cells, pressure at their upstream edges
        std::vector<Vec3> v((size_t)nr*Z_);
        MatX pb(nr, Z_);
        for(int k = 0; k < Z_; ++k)
            for(int r = 0; r < nr; ++r)
            {
                const geometry &g = g_[(size_t)r];
                double s = 0.0;
                for(int m = 0; m < 3; ++m) s += g.b[m]*phi(g.kb[m], k);
                pb(r, k) = s;
            }
        MatX Ua(nl, Z_), Ub(nl, Z_), co(nl, Z_);
        for(int k = 0; k < Z_; ++k)
            for(int c = 0; c < nl; ++c)
            {
                const int r = c + ns_, e = c/ns_, j = c%ns_, i = row(e, j), u = row(e - 1, j);
                const geometry &g = g_[(size_t)r], &h = g_[(size_t)c];
                Ua(c, k) = Va(r, k) + (phi(i, k) - phi(u, k))/g.ds;
                Ub(c, k) = 0.5*(Vb(r, k) + Vb(c, k) + pb(r, k) + pb(c, k));
                co(c, k) = 0.5*(g.ta.dot(g.tb) + h.ta.dot(h.tb));
                const double x = co(c, k);
                P(c, k) = 0.25*(V2(r, k) + V2(c, k)) - 0.5*(Ua(c, k)*Ua(c, k) + Ub(c, k)*Ub(c, k) - 2.0*x*Ua(c, k)*Ub(c, k))/(1.0 - x*x)
                          - 0.5*(rate(i, k) + rate(u, k)) - limit(c, k);
            }
        // velocity at the upstream edges, and on the cells: along the strip from both edges, on the last cell of a cavity only the one with p = pv
        std::vector<Vec3> ve((size_t)nl*Z_);
        for(int k = 0; k < Z_; ++k)
            for(int c = 0; c < nl; ++c)
            {
                const geometry &g = g_[(size_t)c + ns_], &h = g_[(size_t)c];
                ve[(size_t)k*nl + c] = 0.5*(Ua(c, k)*(g.ga + h.ga) + Ub(c, k)*(g.gb + h.gb));
            }
        for(int k = 0; k < Z_; ++k)
            for(int c = 0; c < nl; ++c)
            {
                const geometry &g = g_[(size_t)c + ns_];
                const int e = c/ns_, i = row(e, c%ns_);
                double pa = (phi(i, k) - phi(row(e - 1, c%ns_), k))/g.ds;
                // from both edges; on a cavity as far as the next cell is covered, too
                if(e + 1 < ne_) pa += 0.5*next(e, c%ns_, k)*((phi(row(e + 1, c%ns_), k) - phi(i, k))/g_[(size_t)c + 2*ns_].ds - pa);
                v[(size_t)k*nr + c + ns_] = Vt[(size_t)k*nr + c + ns_] + pa*g.ga + pb(c + ns_, k)*g.gb;
            }
        // thickness of all strips of a sector together: at the nodes behind the cells, for each of them
        //   F1 h1 - F0 h0 + S/dt ((1 - w) h0 + w h1 - h_old) + (out through the sides) = S q
        // sides: upwind, as far as there is a cavity on both sides of them (at its edge h = 0)
        MatX hn = MatX::Zero(nr, Z_), F = hn, dF = hn;      // F: flow through the nodes per h; dF: its derivative
        MatX pos = MatX::Constant(nl, Z_, -1.0);     // number of a cell among those of its sector
        // at the edges ahead of the cells: the speed along the blade over that on the surface of the cavity; its derivatives by h at the edge
        // before, there and behind, and by the end; of the lines of a sector by the equations of the thickness and by phi
        MatX gain = MatX::Ones(nl, Z_), dgain[3], dend;
        if(surface) for(MatX *x : {&dgain[0], &dgain[1], &dgain[2], &dend}) x->setZero(nl, Z_);
        std::vector<MatX> ysurf(Z_), wsurf(Z_);
        std::vector<Eigen::PartialPivLU<MatX>> thick(Z_);
        std::vector<VecX> diag(Z_);
        // side: flow per thickness from cell c - 1 into c, without the part that is covered; up: the thickness it carries
        MatX side = MatX::Zero(nl, Z_), up = side;
        hb_.setZero();
        parallel_for(Z_, [&](int k)
        {
            const std::vector<int> &a = on[k];
            const int na = (int)a.size();
            if(na == 0) return;
            for(int i = 0; i < na; ++i) pos(a[i], k) = i;
            for(int s = 0; s < np; ++s)
                for(int j = s%ns_, n = (int)from_(s, k) + 1; cav(s, k) && n <= last(s, k) + 1; ++n)
                {
                    // at the end the velocity of the edge before, where p = pv. Stays above 0, smoothly
                    const Vec3 &t = mi_[(size_t)n*ns_ + j];
                    const double f = ve[(size_t)k*nl + std::min(n, last(s, k))*ns_ + j].dot(t), f0 = 0.04*Vr*t.norm(), x = std::sqrt(f*f + f0*f0);
                    F(n*ns_ + j, k) = 0.5*(f + x);
                    dF(n*ns_ + j, k) = 0.5*(1.0 + f/x);
                }
            auto weight = [&](int c) {return std::max(0.5, 1.0 - 0.5*F(c, k)/(S_[(size_t)c]*ch));};
            MatX T = MatX::Zero(na, na);
            VecX r(na);
            // w hb of cell c into a row
            auto mean = [&](int line, int c, double w)
            {
                const double q = weight(c);
                T(line, (int)pos(c, k)) += w*q;
                if(c >= ns_ && pos(c - ns_, k) >= 0.0) T(line, (int)pos(c - ns_, k)) += w*(1.0 - q);
            };
            for(int i = 0; i < na; ++i)
            {
                const int c = a[i], j = c%ns_;
                const double S = S_[(size_t)c];
                T(i, i) += F(c + ns_, k);
                if(c >= ns_ && pos(c - ns_, k) >= 0.0) T(i, (int)pos(c - ns_, k)) -= F(c, k);
                mean(i, c, S*ch);
                r(i) = S*(q_(c, k) + ch*hb0(c, k));
                if(j == 0 || pos(c - 1, k) < 0.0) continue;
                side(c, k) = 0.5*mj_[(size_t)(c/ns_)*(ns_ + 1) + j].dot(v[(size_t)k*nr + c + ns_] + v[(size_t)k*nr + c + ns_ - 1]);
                const double f = side(c, k)*std::min(covered(c, k), covered(c - 1, k));
                const int from = f > 0.0 ? c - 1 : c;
                mean(i, from, -f);
                mean((int)pos(c - 1, k), from, f);
            }
            thick[k].compute(T);
            diag[k] = T.diagonal();
            const VecX h = thick[k].solve(r);
            for(int i = 0; i < na; ++i) hn(a[i] + ns_, k) = h(i);
            for(int c : a) {const double q = weight(c); hb_(c, k) = (1.0 - q)*hn(c, k) + q*hn(c + ns_, k);}
            for(int c : a) if(side(c, k) != 0.0) up(c, k) = hb_(side(c, k) > 0.0 ? c - 1 : c, k);
            if(!surface) return;
            for(int c : a)
            {
                const int e = c/ns_, j = c%ns_, o = part(c, k), m = last(o, k);
                if(e == (int)from_(o, k)) continue;                 // it leaves the blade along the wall
                const double la = at(e - 1, j).length, lb = at(e, j).length, l = la + lb, h1 = hn(c, k), h0 = 0.02*std::min(la, lb), hs = std::sqrt(h1*h1 + h0*h0);
                const double h = 0.5*(h1 + hs), dh = 0.5*(1.0 + h1/hs);     // not below 0, smoothly: with h < 0, as on the way to the solution, there may be none
                const double xa = (h1 - hn(c - ns_, k))/la, xb = (hn(c + ns_, k) - h1)/lb, da = 1.0/(la*(1.0 + xa*xa)), db = 1.0/(lb*(1.0 + xb*xb));
                const double ta = std::atan(xa), tb = std::atan(xb), t = (lb*ta + la*tb)/l, turn = 2.0*(tb - ta)/l, c2 = std::cos(2.0*t), s2 = std::sin(2.0*t);
                const double bend = g_[(size_t)c + ns_].bend - turn*c2, y = std::tanh((std::log(std::cos(t)) + h*bend)/MOST);
                const double g = std::exp(share*MOST*y), dg = share*g*(1.0 - y*y);
                // by the angles of the two cells
                const double ga = dg*(-std::tan(t)*lb/l + h*(2.0*c2/l + 2.0*turn*s2*lb/l)), gb = dg*(-std::tan(t)*la/l + h*(-2.0*c2/l + 2.0*turn*s2*la/l));
                const double begin = at((int)from_(o, k), j).way, all = at(m, j).way + (end_(o, k) - m)*at(m, j).length - begin, way = at(e, j).way - begin;
                const double z1 = (all - way)/(FALL*all), z2 = (end_(o, k) - e)/CELLS, z = std::min(1.0, std::min(z1, z2)), w = z*z*(3.0 - 2.0*z);
                gain(c, k) = 1.0 + w*(g - 1.0);
                dgain[0](c, k) = -w*ga*da;
                dgain[1](c, k) = w*(ga*da - gb*db + dg*bend*dh);
                dgain[2](c, k) = w*gb*db;
                if(z < 1.0) dend(c, k) = (g - 1.0)*6.0*z*(1.0 - z)*(z1 < z2 ? way/(FALL*all*all)*at(m, j).length : 1.0/CELLS);
            }
        });
        // the system: jumps, then per sector the sources, then the ends
        std::vector<int> o1(Z_ + 1), ox((size_t)np*Z_, -1);
        o1[0] = nb_*Z_;
        for(int k = 0; k < Z_; ++k) o1[k + 1] = o1[k] + (int)on[k].size();
        int n = o1[Z_];
        for(int k = 0; k < Z_; ++k) for(int s = 0; s < np; ++s) if(cav(s, k)) ox[(size_t)k*np + s] = n++;
        matrix_rows J(n, n);                                    // by rows, as it is filled
        VecX R = VecX::Zero(n);
        // adds w dphi(i, k) + t d(dphi/dt)(i, k) to a row
        auto add = [&](int line, int i, int k, double w, double t = 0.0)
        {
            const double ws = w + t*ch;
            w += t*cdt;
            for(int m = 0; m < Z_; ++m)
            {
                const int d = (k - m + Z_)%Z_;
                const double *g = &H_[d](i, 0), *s = &C_[d](i, 0);
                for(int j = 0; j < nb_; ++j) J(line, m*nb_ + j) += w*g[j];
                const std::vector<int> &a = on[m];
                for(size_t q = 0; q < a.size(); ++q) J(line, o1[m] + (int)q) += ws*s[a[q]];
            }
        };
        // the flow through a node by phi
        auto flow = [&](VecX &w, int n, int k, double q)
        {
            const int l = n%ns_, e = std::min(n/ns_, last(part(n - ns_, k), k));
            const geometry &g = at(e, l), &h = at(e - 1, l);
            const Vec3 &t = mi_[(size_t)n];
            const double qa = 0.5*q*t.dot(g.ga + h.ga)/g.ds, qb = 0.25*q*t.dot(g.gb + h.gb);
            w(row(e, l)) += qa;
            w(row(e - 1, l)) -= qa;
            for(int m = 0; m < 3; ++m) {w(g.kb[m]) += qb*g.b[m]; w(h.kb[m]) += qb*h.b[m];}
        };
        // y times the equations of the thickness: by the sources and the ends into a row, by phi into w
        auto spread = [&](int line, int k, const VecX &y, VecX &w)
        {
            const std::vector<int> &a = on[k];
            const int na = (int)a.size();
            VecX by = VecX::Zero(hn.rows());                            // by the flow through the nodes
            for(int i = 0; i < na; ++i)
            {
                const int c = a[i];
                const double S = S_[(size_t)c];
                J(line, o1[k] + i) += y(i)*S;
                by(c + ns_) -= y(i)*hn(c + ns_, k);
                if(c >= ns_ && pos(c - ns_, k) >= 0.0) by(c) += y(i)*(F(c, k) < S*ch ? 0.5*(hn(c, k) + hn(c + ns_, k)) : hn(c, k));
            }
            for(int n = ns_; n < (int)by.size(); ++n)
            {
                const double q = by(n)*dF(n, k);
                if(q == 0.0) continue;
                flow(w, n, k, q);
            }
            for(int i = 0; i < na; ++i)
            {
                const int c = a[i], e = c/ns_, l = c%ns_;
                if(side(c, k) == 0.0) continue;
                const double q = (y(i) - y((int)pos(c - 1, k)))*up(c, k), f0 = covered(c - 1, k), f1 = covered(c, k), f = std::min(f0, f1);
                // the weight in the mean thickness of the cell it comes from
                const int cu = side(c, k) > 0.0 ? c - 1 : c;
                if(cu >= ns_ && F(cu, k) > 0.0 && F(cu, k) < S_[(size_t)cu]*ch)
                {
                    const double d = -(y(i) - y((int)pos(c - 1, k)))*side(c, k)*f*0.5/(S_[(size_t)cu]*ch)*(hn(cu + ns_, k) - hn(cu, k));
                    flow(w, cu, k, d*dF(cu, k));
                }
                if(f < 1.0) {const int s = part(f0 < f1 ? c - 1 : c, k); if(open(s, k) == 0.0) J(line, ox[(size_t)k*np + s]) += q*side(c, k);}
                for(int s = l - 1; s <= l; ++s)
                {
                    const geometry &g = at(e, s);
                    const Vec3 t = 0.5*q*f*mj_[(size_t)e*(ns_ + 1) + l];
                    const double qa = t.dot(g.ga), qb = t.dot(g.gb);
                    const double cn = next(e, s, k), q0 = (1.0 - 0.5*cn)*qa/g.ds, q1 = cn > 0.0 ? 0.5*cn*qa/at(e + 1, s).ds : 0.0;
                    if(const int o = part(e*ns_ + s, k); e + 1 == last(o, k) && open(o, k) == 0.0)
                    {
                        const double f0 = phi(row(e - 1, s), k), f1 = phi(row(e, s), k), f2 = phi(row(e + 1, s), k);
                        J(line, ox[(size_t)k*np + o]) += 0.5*qa*((f2 - f1)/at(e + 1, s).ds - (f1 - f0)/g.ds);
                    }
                    w(row(e, s)) += q0 - q1;
                    w(row(e - 1, s)) -= q0;
                    if(cn > 0.0) w(row(e + 1, s)) += q1;
                    for(int m = 0; m < 3; ++m) w(g.kb[m]) += qb*g.b[m];
                }
            }
        };
        // h = 0 at the end of a cavity: by the adjoint of the thickness
        auto close = [&](int line, int part_, int k)
        {
            const int na = (int)on[k].size(), c0 = last(part_, k)*ns_ + part_%ns_, i0 = (int)pos(c0, k);
            const double sc = diag[k](i0)/S_[(size_t)c0]*Vr;            // over that of a cell
            const VecX u = VecX::Unit(na, i0);
            VecX y = thick[k].transpose().solve(u);
            y *= sc;
            VecX w = VecX::Zero(N_);                                    // by phi
            spread(line, k, y, w);
            const double small = 1.0e-10*w.cwiseAbs().maxCoeff();
            for(int i = 0; i < N_; ++i) if(std::fabs(w(i)) > small) add(line, i, k, w(i));
            R(line) = -sc*hn(c0 + ns_, k);
        };
        // Kutta condition: equal pressure; as a cavity comes near the trailing edge the linear condition, as at the tip: the other has no
        // solution there, nor in the step in which the cavity leaves. near: how much of it
        struct trailing {int l; double t, near, pr[2]; Vec3 g[2];};
        const int upper = b.blade_.ni - 1;
        auto both = [&](int s, int k)
        {
            trailing a;
            a.l = s;                                                // the cavity that reaches furthest, on the back or on the face
            double reach = -1.0;
            for(int o = s; o < np; o += nb_) if(cav(o, k) && end_(o, k) > reach) {a.l = o; reach = end_(o, k);}
            a.t = std::max(reached(a.l, k), was(s, k));
            a.near = a.t*a.t*(3.0 - 2.0*a.t);
            for(int side = 0; side < 2; ++side)
            {
                const int i = side ? upper*nb_ + s : s;
                const prop_bem::stencil &t = b.grad_[i];
                const Vec3 &V = Vin[k][i], &nn = b.pan_[i].n;
                a.g[side] = V - nn*nn.dot(V);
                for(int m = 0; m < 6; ++m) a.g[side] += t.w[m]*phi(t.k[m], k);
                a.pr[side] = 0.5*(V.squaredNorm() - a.g[side].squaredNorm()) - rate(i, k);
            }
            return a;
        };
        auto morino = [&](int s, int k) {return (phi(upper*nb_ + s, k) - phi(s, k) - jump(s, k))*Vr;};
        auto edge = [&](int line, int s, int k)
        {
            if(s >= nb_ - b.tip_)
            {
                add(line, upper*nb_ + s, k, Vr);
                add(line, s, k, -Vr);
                J(line, k*nb_ + s) -= Vr;
                return;
            }
            const trailing a = both(s, k);
            for(int side = 0; side < 2; ++side)
            {
                const int i = side ? upper*nb_ + s : s;
                const double sg = side ? 1.0 - a.near : a.near - 1.0;
                const prop_bem::stencil &t = b.grad_[i];
                for(int l = 0; l < 6; ++l) add(line, t.k[l], k, -sg*a.g[side].dot(t.w[l]));
                add(line, i, k, (side ? a.near : -a.near)*Vr, -sg);
            }
            J(line, line) -= a.near*Vr;
            if(a.near > 0.0 && a.near < 1.0 && a.t > was(s, k)) J(line, ox[(size_t)k*np + a.l]) += (morino(s, k) - (a.pr[1] - a.pr[0]))*6.0*a.t*(1.0 - a.t)/behind;
        };
        // p = pv on a cell, and the last one of a cavity, as the speed normal to the cross direction, forwards:
        //   V (sqrt(2 (P + ..) - Ub^2) - (Ua - x Ub)/sqrt(1 - x^2)) = 0
        // on the surface of the cavity: the speed along the blade is 'gain' times the one there
        struct vapour_line {double s, f, V, x, y, root, dr, E; bool end;};
        auto on_sheet = [&](int c, int k)
        {
            const int e = c/ns_, r = c + ns_, o = part(c, k);
            vapour_line a;
            a.end = e == last(o, k);
            // the last cell: s of it is cavity. The factor 0.3 makes the thickness at the end a smooth function of the length
            a.s = a.end ? std::min(1.0, end_(o, k) - e) : 1.0;
            a.f = a.end ? 0.3*a.s : 1.0;
            a.V = std::sqrt(V2(r, k));
            a.x = co(c, k);
            a.y = 1.0/std::sqrt(1.0 - a.x*a.x);
            const double u = a.y*(Ua(c, k) - a.x*Ub(c, k)), w2 = 2.0*P(c, k) + u*u, w0 = 0.01*Vr*Vr, w1 = std::sqrt(w2*w2 + w0*w0);
            a.root = std::sqrt(0.5*(w2 + w1));
            a.dr = 0.25*(1.0 + w2/w1)/a.root;
            a.E = a.V*(gain(c, k)*a.root - u);
            return a;
        };
        auto sheet = [&](int line, int c, int k)
        {
            const int e = c/ns_, j = c%ns_, o = part(c, k);
            const vapour_line a = on_sheet(c, k);
            const geometry &g = g_[(size_t)c + ns_], &h = g_[(size_t)c];
            const double q = gain(c, k), da = -a.f*a.V*a.y, db = 0.5*a.f*a.V*(a.x*a.y - 2.0*q*a.dr*Ub(c, k)), dt = -a.f*a.V*q*a.dr;
            add(line, row(e, j), k, da/g.ds, dt);
            add(line, row(e - 1, j), k, -da/g.ds, dt);
            for(int m = 0; m < 3; ++m) {add(line, g.kb[m], k, db*g.b[m]); add(line, h.kb[m], k, db*h.b[m]);}
            if(surface)
            {
                // the equations of the thickness that change it, ysurf: to be multiplied with
                const VecX t = a.f*a.V*a.root*ysurf[k].col(line - o1[k]);
                VecX w = VecX::Zero(N_);
                spread(line, k, t, w);
                if(open(o, k) == 0.0) J(line, ox[(size_t)k*np + o]) += a.f*a.V*a.root*dend(c, k);
                wsurf[k].col(line - o1[k]) = w;
            }
            if(a.end)
            {
                J(line, line) += (1.0 - a.s)*a.V;
                J(line, ox[(size_t)k*np + o]) += 0.3*a.E - a.V*(q_(c, k) - qd(c, k));
            }
        };
        // what is left of the lines of the jumps and of the cells
        auto left = [&](int line, int i, int k)
        {
            if(line >= o1[0])
            {
                const vapour_line a = on_sheet(i, k);
                double r = -a.f*a.E;
                if(a.end) r -= (1.0 - a.s)*a.V*(q_(i, k) - qd(i, k));
                return r;
            }
            if(i >= nb_ - b.tip_) return -morino(i, k);
            const trailing a = both(i, k);
            return -(1.0 - a.near)*(a.pr[1] - a.pr[0]) - a.near*morino(i, k);
        };
        // whose is a line: strip, cell or end, and the sector
        std::vector<std::array<int, 2>> what((size_t)n);
        for(int k = 0; k < Z_; ++k)
        {
            for(int j = 0; j < nb_; ++j) what[(size_t)k*nb_ + j] = {j, k};
            for(size_t a = 0; a < on[k].size(); ++a) what[(size_t)o1[k] + a] = {on[k][a], k};
            for(int j = 0; j < np; ++j) if(cav(j, k)) what[(size_t)ox[(size_t)k*np + j]] = {j, k};
        }
        for(int line = 0; line < o1[Z_]; ++line) R(line) = left(line, what[(size_t)line][0], what[(size_t)line][1]);
        // the last step, with the same ends: does it come nearer to the solution, by the correction that its matrix gives now
        // (P. Deuflhard, Newton Methods for Nonlinear Problems, Springer, 2004)? If not, a shorter one
        if(size > 0.0)
        {
            VecX x = R.head(o1[Z_]);
            before->solve(x);
            if(way > 0.02 && !(norm(x, o1[0]) <= (1.0 - 0.25*way)*size))
            {
                way *= 0.5;
                jump = jump1;
                q_ = q1;
                end_ = end1 + way*ends1;
                advance(way*step, on, o1);
                continue;
            }
        }
        if(surface) parallel_for(Z_, [&](int k)
        {
            // for the thickness at three edges, by its adjoint
            const int na = (int)on[k].size();
            MatX D = MatX::Zero(na, na);
            for(int i = 0; i < na; ++i)
            {
                const int c = on[k][(size_t)i];
                for(int m = 0; m < 3; ++m) if(dgain[m](c, k) != 0.0) if(const int d = c + (m - 2)*ns_; d >= 0 && pos(d, k) >= 0.0) D((int)pos(d, k), i) += dgain[m](c, k);
            }
            if(na > 0) ysurf[k] = thick[k].transpose().solve(D);
            wsurf[k].resize(N_, na);
        });
        parallel_for((n + 3)/4, [&](int t)
        {
            for(int line = 4*t; line < std::min(n, 4*t + 4); ++line)
            {
                const auto [i, k] = what[(size_t)line];
                J.row(line).setZero();
                if(line < o1[0]) edge(line, i, k);
                else if(line < o1[Z_]) sheet(line, i, k);
                else if(open(i, k) > 0.0) J(line, line) = 1.0;
                else close(line, i, k);
            }
        });
        if(surface) by_phi(J, on, o1, wsurf);
        // the ends first, from the system without the rest; limited, and what is left follows them
        const int n0 = o1[0], n1 = o1[Z_], n2 = n - n1;
        MatX J1(n1, n1), X = J.topRightCorner(n1, n2);
        pieces(n1, 16, [&](int c, int m) {J1.middleCols(c, m) = J.block(0, c, n1, m);});
        before.emplace(std::move(J1));
        const dense_lu &lu = *before;
        VecX x1 = R.head(n1);
        lu.solve(x1);
        if(n2 > 0) lu.solve(X);
        VecX df = VecX::Zero(n2);
        const double inner = x1.size() > n0 ? x1.tail(n1 - n0).cwiseAbs().maxCoeff()/Vr : 0.0;
        const bool ends = n2 > 0 && inner < 0.2;                    // the rest is near enough to its solution for these ends
        if(ends)
        {
            const MatX J2 = J.bottomLeftCorner(n2, n1), B = J.bottomRightCorner(n2, n2) - J2*X;
            const VecX r = R.tail(n2) - J2*x1;                      // -h at the ends with the rest solved
            MatX B1 = B;
            VecX r1 = r;
            auto hold = [&](int i, double d) {B1.row(i).setZero(); B1(i, i) = 1.0; r1(i) = d;};
            for(int k = 0; k < Z_; ++k)
                for(int j = 0; j < np; ++j)
                {
                    double m = 0.0;                                 // the other strips have moved, too
                    for(int l = 0; l < Z_; ++l) for(int i = 0; i < np; ++i) if(l != k || i != j) m = std::max(m, moved(i, l));
                    low(j, k) -= 0.1*m;
                    high(j, k) += 0.1*m;
                }
            for(int k = 0; k < Z_; ++k)
                for(int j = 0; j < np; ++j)
                    if(cav(j, k) && open(j, k) == 0.0) {if(r(ox[(size_t)k*np + j] - n1) < 0.0) low(j, k) = end_(j, k); else high(j, k) = end_(j, k);}
            // Newton's step; ends that leave their interval are set and the others follow
            for(int t = 0; t < 3; ++t)
            {
                df = B1.partialPivLu().solve(r1);
                bool cut = false;
                for(int k = 0; k < Z_; ++k)
                    for(int j = 0; j < np; ++j)
                    {
                        if(!cav(j, k) || open(j, k) > 0.0) continue;
                        const int i = ox[(size_t)k*np + j] - n1;
                        const double L = end_(j, k), T = L + df(i);
                        if(std::fabs(df(i)) < tol && B(i, i) < 0.0) continue;
                        // turn: a longer cavity is thicker at its end, there is no solution near. near: Newton's step is good, and an
                        // interval without it was that of other neighbours; but an end that goes to and fro over the edge of a cell keeps it
                        const bool turn = !(B(i, i) < 0.0), near = !turn && std::fabs(df(i)) < 0.2;
                        if(near && over(j, k) < 9.0 && (T <= low(j, k) || T >= high(j, k))) fresh(j, k);
                        const double a = low(j, k), c = high(j, k);
                        double to = T;
                        if(turn || T <= a || T >= c || !std::isfinite(T)) to = a > 0.0 && c < 1.0e8 ? 0.5*(a + c) : L + (r(i) < 0.0 ? 1.0 : -1.0);
                        // the slope changes at the edges of the cells: only just over the next one, once the end is between two known ones
                        // (on the surface always: there the sources of more new cells are too far from the solution)
                        const double cell = std::floor(L);
                        const bool next = surface || near || (a > 0.0 && c < 1.0e8);
                        if(next && to >= cell + 1.0) to = std::min(to, cell + 1.0 + 1.0e-3);
                        if(next && to < cell) to = std::max(to, cell - 1.0e-3);
                        to = std::min(L + 2.0, std::max(L - 2.0, to));
                        if(L > from_(j, k) + 1.05) to = std::max(from_(j, k) + 1.02, to);
                        if(to != T) {hold(i, to - L); cut = true;}
                    }
                if(!cut) break;
            }
            moved.setZero();
            for(int k = 0; k < Z_; ++k)
                for(int j = 0; j < np; ++j)
                    if(cav(j, k))
                    {
                        double &d = df(ox[(size_t)k*np + j] - n1);
                        d = std::min(2.0, std::max(-2.0, d));
                        moved(j, k) = std::fabs(d);
                    }
        }
        VecX dx(n);
        dx << x1 - X*df, df;
        if(!dx.allFinite()) throw std::runtime_error("prop_vapour: no solution for the cavity");
        // of the circulations by the pressure that their error gives in the next step: alone, without a cavity, they need more than one step, too
        double err = cdt*dx.head(n0).cwiseAbs().maxCoeff()/(Vr*Vr);
        if(n1 > n0) err = std::max(err, dx.segment(n0, n1 - n0).cwiseAbs().maxCoeff()/Vr);
        // the condition on the surface is not linear enough for every step
        size = -1.0;
        way = 1.0;
        if(surface && n2 > 0)
        {
            step = dx.head(n1);
            size = std::max(norm(step, n0), norm(x1, n0));      // with the ends where they were the rest is x1 away from its solution
            if(!ends) way = std::min(1.0, 1.0/inner);
            jump1 = jump;
            q1 = q_;
            end1 = end_;
        }
        advance(way*dx.head(n1), on, o1);
        bool changed = false;
        for(int k = 0; ends && k < Z_; ++k)
            for(int j = 0; j < np; ++j)
            {
                if(!cav(j, k)) continue;
                const int m = last(j, k);
                const double hl = hn((m + 1)*ns_ + j%ns_, k);
                if(open(j, k) > 0.0)
                {
                    if(hl < 0.0 && ++back(j, k) < 3.0) {open(j, k) = 0.0; end_(j, k) = ne_ - 0.02; fresh(j, k); changed = true;}
                    continue;
                }
                const double d = dx(ox[(size_t)k*np + j]);
                err = std::max(err, std::fabs(d));
                end_(j, k) += d;
                if(end_(j, k) >= ne_) {end_(j, k) = ne_; open(j, k) = 1.0; changed = true;}
                else if(end_(j, k) < from_(j, k) + 1.0) {from_(j, k) = -1.0; gone(j%ns_, k) = 1.0; changed = true;}
                if(!cav(j, k)) continue;
                for(int e = m + 1; e <= last(j, k); ++e) q_(e*ns_ + j%ns_, k) = qd(e*ns_ + j%ns_, k);
                if(last(j, k) != m) {changed = true; ++over(j, k);}
            }
        for(int k = 0; ends && k < Z_; ++k) for(int j = 0; j < ns_; ++j) if(cav(j + ns_, k)) tidy(j, k);
        if(changed) size = -1.0;                                // other cells: not to be compared
        else if(size > 0.0) ends1 = end_ - end1;
        const bool stop = steps_ - first >= limit_steps;
        // a cavity that should be two may have no solution as one: then the check comes before the solution
        const bool stuck = ++since > 30 && !changed && inner < 0.2;
        if(!stop && !stuck && (changed || (n2 > 0 && !ends) || err > tol)) continue;
        since = 0;
        // a strip has cavities on one side only: on that with the lower pressure
        auto lowest = [&](int j, int k)
        {
            double p = 0.0;
            for(int e = 0; e < ne_; ++e) if(Ua(e*ns_ + j, k) > 0.0) p = std::min(p, P(e*ns_ + j, k));
            return p;
        };
        auto free = [&](int j, int k)
        {
            if(ns_ == nb_ || cav(j, k)) return true;
            const int o = (j + nb_)%ns_;
            if(cav(o, k)) return false;
            const double p = lowest(j, k), q = lowest(o, k);
            return p < q || (p == q && j < o);
        };
        // begin: h >= 0 behind it, p >= pv ahead of it; h >= 0 between begin and end; new cavities
        if(!stop && changes < 20)
        {
            const double small = -1e-4*Vr*Vr;
            for(int k = 0; k < Z_; ++k)
                for(int j = 0; j < ns_; ++j)
                {
                    const bool any = cav(j, k);
                    const int e0 = (int)std::max(start(j, k), nose_(j, k));
                    for(int s = j; s < np; s += ns_)
                    {
                        if(!cav(s, k)) continue;
                        const int e = (int)from_(s, k), m = last(s, k) + (open(s, k) > 0.0 ? 1 : 0);
                        if(e > e0 && late(s, k) < 2.0 && P((e - 1)*ns_ + j, k) < small && Ua((e - 1)*ns_ + j, k) > 0.0) {from_(s, k) = e - 1; changed = true; fresh(s, k); continue;}
                        if(hn((e + 1)*ns_ + j, k) < 0.0 && end_(s, k) > e + 2.0) {from_(s, k) = e + 1; ++late(s, k); changed = true; fresh(s, k); continue;}
                        // a sheet leaves the blade along it. Steeper than 45 degrees it is a jet out of a small cell at the nose: it begins later
                        if(q_(e*ns_ + j, k) > Ua(e*ns_ + j, k))
                        {
                            nose_(j, k) = e + 1.0;
                            from_(s, k) = end_(s, k) < e + 3.0 ? -1.0 : e + 1.0;
                            if(!cav(s, k)) {gone(j, k) = 1.0; open(s, k) = back(s, k) = 0.0;}
                            changed = true;
                            fresh(s, k);
                            continue;
                        }
                        // the nodes n0 .. n1 have h < 0: what is ahead of them and what is behind go on as two
                        double top = 0.0;
                        for(int n = e + 1; n <= m; ++n) top = std::max(top, hn(n*ns_ + j, k));
                        int n0 = e + 2;
                        while(n0 <= m && !(hn(n0*ns_ + j, k) < -1e-3*top)) ++n0;
                        if(n0 > m || splits(j, k) >= 3.0) continue;
                        int n1 = n0;
                        while(n1 < m && hn((n1 + 1)*ns_ + j, k) < 0.0) ++n1;
                        n1 = std::max(n1, n0 + 1);
                        ++splits(j, k);
                        changed = true;
                        const bool rest = end_(s, k) > n1 + 1.0;
                        if(rest && !cav(j + ns_, k))
                        {
                            for(MatX *q : {&end_, &open_, &back, &moved}) (*q)(j + ns_, k) = (*q)(j, k);
                            from_(j + ns_, k) = n1;
                            fresh(j + ns_, k);
                        }
                        else if(rest) {from_(s, k) = n1; fresh(s, k); continue;}        // there are two already
                        end_(s, k) = n0 - 0.5;
                        open(s, k) = back(s, k) = 0.0;
                        fresh(s, k);
                        break;
                    }
                    if(cav(j + ns_, k)) tidy(j, k);
                    if(none || stuck || gone(j, k) > 0.0 || j%nb_ >= nb_ - tip || cav(j + ns_, k) || !free(j, k)) continue;
                    // two edges with p < pv, ahead of a cavity that is there
                    const int stop_ = any ? (int)from_(j, k) - 2 : ne_;
                    for(int e = e0; e + 1 < stop_; ++e)
                        if(P(e*ns_ + j, k) < small && P((e + 1)*ns_ + j, k) < 0.0 && Ua(e*ns_ + j, k) > 0.0)
                        {
                            int m = e + 1;
                            while(m + 1 < stop_ && P((m + 1)*ns_ + j, k) < 0.0) ++m;
                            if(any)
                            {
                                for(MatX *q : {&from_, &end_, &open_, &back, &moved}) (*q)(j + ns_, k) = (*q)(j, k);
                                open(j, k) = back(j, k) = 0.0;
                                fresh(j + ns_, k);
                            }
                            from_(j, k) = e;
                            end_(j, k) = m + 0.5;
                            changed = true;
                            fresh(j, k);
                            break;
                        }
                }
            ++changes;
        }
        if(changed) size = -1.0;
        if(!stop && (changed || stuck)) continue;
        if(!stop && share < 1.0 && !held) {keep(); again(share + 0.25); continue;}
        if(stop && share > 0.0 && first > 0 && !held) {held = true; restore(); again(share - 0.25); continue;}
        potential(true);
        ok_ = !stop && !held;
        res_ = err;
        // the nose is free again when nothing holds a cavity there
        for(int k = 0; k < Z_; ++k)
            for(int j = 0; j < ns_; ++j)
                if(nose_(j, k) > 0.0 && !cav(j, k) && !cav(j + ns_, k) && lowest(j, k) == 0.0) nose_(j, k) = 0.0;
        flow_ = hn.bottomRows(ns_).cwiseProduct(F.bottomRows(ns_));
        for(int k = 0; k < Z_; ++k) for(int c = 0; c < nl; ++c) v_[(size_t)k*nl + c] = v[(size_t)k*nr + c + ns_];
        break;
    }
    old += c2*fc;
    phi2_.swap(phi1_);
    phi1_ = fc;
    b.jump_ = jump;
    b.phi_ = phi;
}

}
