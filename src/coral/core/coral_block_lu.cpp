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


#include"coral/core/coral_block_lu.h"
#include"coral/core/coral_parallel.h"
#include<Eigen/OrderingMethods>
#include<algorithm>
#include<cmath>

namespace coral
{

namespace
{
    // C -= A B
    inline void sub(double *__restrict C, const double *__restrict A, const double *__restrict B)
    {
        for(int j=0; j<3; ++j)
        {
            const double b0 = B[3*j], b1 = B[3*j+1], b2 = B[3*j+2];
            for(int i=0; i<3; ++i) C[3*j+i] -= A[i]*b0 + A[3+i]*b1 + A[6+i]*b2;
        }
    }
    // A = A D
    inline void right(double *__restrict A, const double *__restrict D)
    {
        double C[9];
        for(int j=0; j<3; ++j)
            for(int i=0; i<3; ++i) C[3*j+i] = A[i]*D[3*j] + A[3+i]*D[3*j+1] + A[6+i]*D[3*j+2];
        for(int i=0; i<9; ++i) A[i] = C[i];
    }
    inline void sub_vec(double *__restrict y, const double *__restrict A, const double *__restrict x)
    {
        for(int i=0; i<3; ++i) y[i] -= A[i]*x[0] + A[3+i]*x[1] + A[6+i]*x[2];
    }
}

void block_lu::symbolic(const Eigen::SparseMatrix<double,Eigen::ColMajor,int> &S, std::vector<std::vector<int>> &s) const
{
    // the blocks of L below the diagonal, column by column: those of A and those of the children in the elimination tree
    std::vector<std::vector<int>> child(n_);
    s.assign(n_, {});
    for(int c=0; c<n_; ++c)
        for(Eigen::SparseMatrix<double>::InnerIterator it(S, c); it; ++it)
            if(place_[it.row()] > place_[c]) s[place_[c]].push_back(place_[it.row()]);
    for(int k=0; k<n_; ++k)
    {
        std::vector<int> &v = s[k];
        for(int c : child[k])
            for(int i : s[c]) if(i != k) v.push_back(i);
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        if(!v.empty()) child[v[0]].push_back(k);
    }
}

void block_lu::analyze(const std::vector<Eigen::Triplet<double>> &T)
{
    // the pattern of A + A^T in blocks, its order
    std::vector<Eigen::Triplet<double,int>> P;
    P.reserve(T.size()/4 + n_);
    {
        std::vector<long> k;
        k.reserve(T.size());
        for(const auto &t : T) if(t.row()/3 != t.col()/3)
        {
            const long a = std::min(t.row()/3, t.col()/3), b = std::max(t.row()/3, t.col()/3);
            k.push_back(a*n_ + b);
        }
        std::sort(k.begin(), k.end());
        k.erase(std::unique(k.begin(), k.end()), k.end());
        for(long q : k)
        {
            P.emplace_back((int)(q/n_), (int)(q%n_), 1.0);
            P.emplace_back((int)(q%n_), (int)(q/n_), 1.0);
        }
        for(int i=0; i<n_; ++i) P.emplace_back(i, i, 1.0);
    }
    Eigen::SparseMatrix<double,Eigen::ColMajor,int> S(n_, n_);
    S.setFromTriplets(P.begin(), P.end());
    Eigen::PermutationMatrix<Eigen::Dynamic,Eigen::Dynamic,int> perm;
    Eigen::AMDOrdering<int>()(S, perm);                 // perm(new) = old
    place_.resize(n_);
    for(int k=0; k<n_; ++k) place_[perm.indices()(k)] = k;

    std::vector<std::vector<int>> s;
    symbolic(S, s);
    // the subtrees of the elimination tree with at most 1/24 of the work, one after the other, then the top
    std::vector<double> work(n_);
    std::vector<int> parent(n_, -1);
    double all = 0.0;
    for(int k=0; k<n_; ++k)
    {
        const double q = (double)s[k].size();
        work[k] += (q + 1.0)*(q + 1.0);
        all += (q + 1.0)*(q + 1.0);
        if(!s[k].empty())
        {
            parent[k] = s[k][0];
            work[parent[k]] += work[k];
        }
    }
    std::vector<int> tree(n_, -1), to(n_), size;       // the subtree of a block: the parent has a larger number
    for(int k=n_-1; k>=0; --k)
    {
        if(parent[k] >= 0 && tree[parent[k]] >= 0) tree[k] = tree[parent[k]];
        else if(work[k] <= all/24.0)
        {
            tree[k] = (int)size.size();
            size.push_back(0);
        }
        if(tree[k] >= 0) ++size[tree[k]];
    }
    // small neighbours together
    cut_.assign(1, 0);
    std::vector<int> start(size.size() + 1, 0);
    for(size_t i=0; i<size.size(); ++i) start[i+1] = start[i] + size[i];
    {
        std::vector<double> w(size.size(), 0.0);
        for(int k=0; k<n_; ++k)
            if(tree[k] >= 0 && (parent[k] < 0 || tree[parent[k]] != tree[k])) w[tree[k]] = work[k];
        double sum = 0.0;
        for(size_t i=0; i<size.size(); ++i)
        {
            sum += w[i];
            if(sum > all/48.0 || i+1 == size.size())
            {
                cut_.push_back(start[i+1]);
                sum = 0.0;
            }
        }
    }
    int top = start.back();
    for(int k=0; k<n_; ++k) to[k] = tree[k] >= 0 ? start[tree[k]]++ : top++;
    for(int i=0; i<n_; ++i) place_[i] = to[place_[i]];
    symbolic(S, s);
    ptr_.assign(n_ + 1, 0);
    for(int k=0; k<n_; ++k) ptr_[k+1] = ptr_[k] + (int)s[k].size();
    idx_.resize(ptr_[n_]);
    for(int k=0; k<n_; ++k) std::copy(s[k].begin(), s[k].end(), idx_.begin() + ptr_[k]);
    // the address of the product of the blocks a < b of the front of k
    atp_.assign(n_ + 1, 0);
    at_.clear();
    for(int k=0; k<n_; ++k)
    {
        const std::vector<int> &v = s[k];
        for(size_t a=0; a<v.size(); ++a)
        {
            const int c = v[a];
            int q = ptr_[c];
            for(size_t b=a+1; b<v.size(); ++b)
            {
                while(idx_[q] != v[b]) ++q;
                at_.push_back(q);
            }
        }
        atp_[k+1] = (int)at_.size();
    }
    // the blocks of the top that a subtree adds to, numbered for each subtree
    const int nt = (int)cut_.size() - 1;
    part_.assign(nt, {});
    dl_.assign(idx_.size(), 0);
    if(nt > 1)
    {
        std::vector<int> pd(n_, -1), pq(ptr_[n_], -1);
        for(int i=0; i<nt; ++i)
        {
            subtree &t = part_[i];
            for(int k=cut_[i]; k<cut_[i+1]; ++k)
            {
                int *at = at_.data() + atp_[k];
                for(int a=ptr_[k]; a<ptr_[k+1]; ++a)
                {
                    const int c = idx_[a], nb = ptr_[k+1] - a - 1;
                    if(c >= cut_[i+1])
                    {
                        if(pd[c] < 0) {pd[c] = (int)t.d.size(); t.d.push_back(c);}
                        dl_[a] = pd[c];
                        for(int b=0; b<nb; ++b)
                        {
                            int &q = at[b];
                            if(pq[q] < 0) {pq[q] = (int)t.q.size(); t.q.push_back(q);}
                            q = pq[q];
                        }
                    }
                    at += nb;
                }
            }
            for(int c : t.d) pd[c] = -1;
            for(int q : t.q) pq[q] = -1;
        }
    }
    // where the entries go
    const int nl = ptr_[n_];
    own_.assign(nl, 0);
    seen_.assign(nl, 0);
    stamp_ = 0;
    row_.resize(T.size());
    col_.resize(T.size());
    slot_.resize(T.size());
    for(size_t e=0; e<T.size(); ++e)
    {
        const int r = T[e].row(), c = T[e].col();
        row_[e] = r;
        col_[e] = c;
        const int i = place_[r/3], j = place_[c/3], lo = std::min(i, j), hi = std::max(i, j);
        int b = i;
        if(i != j)
        {
            const int q = (int)(std::lower_bound(idx_.begin() + ptr_[lo], idx_.begin() + ptr_[lo+1], hi) - idx_.begin());
            b = i > j ? n_ + q : n_ + nl + q;
            own_[q] = 1;
        }
        slot_[e] = 9*b + 3*(c%3) + r%3;
    }
    pairs_ = std::count(own_.begin(), own_.end(), 1);
}

bool block_lu::replace(const std::vector<Eigen::Triplet<double>> &T)
{
    // Some entries have come or gone (a finite difference that is zero now and round-off the next time). The analysis knows
    // only blocks: it stays when the entries lie in the same pairs of blocks as before, all of them. An entry of before is
    // found at the next places of the old list, a new one is looked up.
    const int nl = ptr_[n_];
    const size_t old = slot_.size();
    row2_.resize(T.size());
    col2_.resize(T.size());
    slot2_.resize(T.size());
    ++stamp_;
    long pairs = 0;
    size_t o = 0;
    for(size_t e=0; e<T.size(); ++e)
    {
        const int r = T[e].row(), c = T[e].col();
        row2_[e] = r;
        col2_[e] = c;
        size_t m = o;
        const size_t end = std::min(o + 8, old);
        while(m < end && (row_[m] != r || col_[m] != c)) ++m;
        int b;
        if(m < end)
        {
            slot2_[e] = slot_[m];
            b = slot_[m]/9;
            o = m + 1;
        }
        else
        {
            const int i = place_[r/3], j = place_[c/3], lo = std::min(i, j), hi = std::max(i, j);
            b = i;
            if(i != j)
            {
                const auto q1 = idx_.begin() + ptr_[lo+1], q = std::lower_bound(idx_.begin() + ptr_[lo], q1, hi);
                if(q == q1 || *q != hi || !own_[q - idx_.begin()])
                    return false;
                b = (i > j ? n_ : n_ + nl) + (int)(q - idx_.begin());
            }
            slot2_[e] = 9*b + 3*(c%3) + r%3;
        }
        if(b >= n_)
        {
            const int q = b - n_ < nl ? b - n_ : b - n_ - nl;
            if(seen_[q] != stamp_)
            {
                seen_[q] = stamp_;
                ++pairs;
            }
        }
    }
    if(pairs != pairs_)
        return false;
    row_.swap(row2_);
    col_.swap(col2_);
    slot_.swap(slot2_);
    return true;
}

bool block_lu::compute(int N, const std::vector<Eigen::Triplet<double>> &T)
{
    bool same = N == N_ && T.size() == slot_.size();
    for(size_t e=0; same && e<T.size(); ++e) same = T[e].row() == row_[e] && T[e].col() == col_[e];
    if(!same && !(N == N_ && replace(T)))
    {
        N_ = N;
        n_ = (N + 2)/3;
        analyze(T);
    }
    const int nl = ptr_[n_];
    A_.assign(9*(size_t)(n_ + 2*nl), 0.0);
    for(size_t e=0; e<T.size(); ++e) A_[slot_[e]] += T[e].value();
    for(int i=N_; i<3*n_; ++i) A_[9*place_[i/3] + 4*(i%3)] = 1.0;
    F_ = A_;
    double *D = F_.data(), *L = D + 9*n_, *U = L + 9*(size_t)nl;
    const int nt = (int)part_.size();
    if(nt < 2)
        return eliminate(0, n_, nullptr, 0, 0);
    std::vector<char> ok(nt, 1);
    parallel_for(nt, [&](int i)
    {
        subtree &p = part_[i];
        p.f.assign(9*(p.d.size() + 2*p.q.size()), 0.0);
        ok[i] = eliminate(cut_[i], cut_[i+1], p.f.data(), 9*p.d.size(), 9*p.q.size());
    });
    for(char o : ok) if(!o) return false;
    for(const subtree &p : part_)
    {
        const double *f = p.f.data();
        auto put = [&](double *to, const std::vector<int> &v)
        {
            for(int k : v) for(int j=0; j<9; ++j) to[9*(size_t)k + j] += *f++;
        };
        put(D, p.d);
        put(L, p.q);
        put(U, p.q);
    }
    return eliminate(cut_.back(), n_, nullptr, 0, 0);
}

bool block_lu::eliminate(int k0, int k1, double *out, size_t nd, size_t no)
{
    double *D = F_.data(), *L = D + 9*n_, *U = L + 9*(size_t)ptr_[n_];
    for(int k=k0; k<k1; ++k)
    {
        // the inverse of the pivot block
        double *d = D + 9*k;
        const double c0 = d[4]*d[8] - d[7]*d[5], c1 = d[7]*d[2] - d[1]*d[8], c2 = d[1]*d[5] - d[4]*d[2];
        const double det = d[0]*c0 + d[3]*c1 + d[6]*c2;
        if(!std::isfinite(det) || det == 0.0)
            return false;
        const double q = 1.0/det;
        const double e[9] = {q*c0, q*c1, q*c2,
                             q*(d[6]*d[5] - d[3]*d[8]), q*(d[0]*d[8] - d[6]*d[2]), q*(d[3]*d[2] - d[0]*d[5]),
                             q*(d[3]*d[7] - d[6]*d[4]), q*(d[6]*d[1] - d[0]*d[7]), q*(d[0]*d[4] - d[3]*d[1])};
        for(int i=0; i<9; ++i) d[i] = e[i];
        const int p0 = ptr_[k], p1 = ptr_[k+1];
        for(int p=p0; p<p1; ++p) right(L + 9*(size_t)p, d);
        const int *at = at_.data() + atp_[k];
        for(int a=p0; a<p1; ++a)
        {
            const double *La = L + 9*(size_t)a, *Ua = U + 9*(size_t)a;
            const bool top = idx_[a] >= k1;
            double *Lq = top ? out + nd : L, *Uq = top ? out + nd + no : U;
            sub(top ? out + 9*(size_t)dl_[a] : D + 9*(size_t)idx_[a], La, Ua);
            for(int b=a+1; b<p1; ++b)
            {
                const size_t q9 = 9*(size_t)*at++;
                sub(Lq + q9, L + 9*(size_t)b, Ua);         // row b, column a
                sub(Uq + q9, La, U + 9*(size_t)b);         // row a, column b
            }
        }
    }
    return true;
}

void block_lu::matrix(std::vector<Eigen::Triplet<double>> &T) const
{
    T.clear();
    std::vector<int> old(n_);
    for(int i=0; i<n_; ++i) old[place_[i]] = i;
    auto put = [&](int r, int c, const double *a)
    {
        for(int j=0; j<3; ++j)
            for(int i=0; i<3; ++i)
                if(3*r + i < N_ && 3*c + j < N_ && a[3*j+i] != 0.0) T.emplace_back(3*r + i, 3*c + j, a[3*j+i]);
    };
    const double *D = A_.data(), *L = D + 9*n_, *U = L + 9*(size_t)ptr_[n_];
    for(int k=0; k<n_; ++k)
    {
        put(old[k], old[k], D + 9*k);
        for(int p=ptr_[k]; p<ptr_[k+1]; ++p)
        {
            put(old[idx_[p]], old[k], L + 9*(size_t)p);
            put(old[k], old[idx_[p]], U + 9*(size_t)p);
        }
    }
}

void block_lu::substitute(std::vector<double> &y) const
{
    const double *D = F_.data(), *L = D + 9*n_, *U = L + 9*(size_t)ptr_[n_];
    for(int k=0; k<n_; ++k)
        for(int p=ptr_[k]; p<ptr_[k+1]; ++p) sub_vec(&y[3*idx_[p]], L + 9*(size_t)p, &y[3*k]);
    for(int k=n_-1; k>=0; --k)
    {
        double *z = &y[3*k];
        for(int p=ptr_[k]; p<ptr_[k+1]; ++p) sub_vec(z, U + 9*(size_t)p, &y[3*idx_[p]]);
        const double *d = D + 9*k, a = z[0], b = z[1], c = z[2];
        for(int i=0; i<3; ++i) z[i] = d[i]*a + d[3+i]*b + d[6+i]*c;
    }
}

bool block_lu::solve(const VecX &b, VecX &x) const
{
    std::vector<double> rhs(3*n_, 0.0), y, sum(3*n_, 0.0);
    for(int i=0; i<N_; ++i) rhs[3*place_[i/3] + i%3] = b(i);
    const double bmax = b.size() ? b.cwiseAbs().maxCoeff() : 0.0;
    std::vector<double> r = rhs;
    const double *D = A_.data(), *L = D + 9*n_, *U = L + 9*(size_t)ptr_[n_];
    double e = 0.0;
    for(int it=0; it<3; ++it)
    {
        y = r;
        substitute(y);
        for(size_t i=0; i<y.size(); ++i) sum[i] += y[i];
        r = rhs;
        for(int k=0; k<n_; ++k)
        {
            sub_vec(&r[3*k], D + 9*k, &sum[3*k]);
            for(int p=ptr_[k]; p<ptr_[k+1]; ++p)
            {
                sub_vec(&r[3*idx_[p]], L + 9*(size_t)p, &sum[3*k]);
                sub_vec(&r[3*k], U + 9*(size_t)p, &sum[3*idx_[p]]);
            }
        }
        e = 0.0;
        for(double q : r) e = std::isfinite(q) ? std::max(e, std::fabs(q)) : 1.0e300;
        if(e <= 1.0e-9*bmax || e >= 1.0e300) break;
    }
    x.resize(N_);
    for(int i=0; i<N_; ++i) x(i) = sum[3*place_[i/3] + i%3];
    return e <= 1.0e-6*bmax || bmax == 0.0;
}

}
