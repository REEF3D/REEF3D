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
// REEF3D::CORAL: lines that touch each other (clashing), and lines in the wake of each other.
//
// Contact. The segments of two lines are straight tubes. At the start of a step the pairs that can come near each other during it are
// looked up. A pair touches where its axes are nearest, with the gap g = |x_a - x_b| - (d_a + d_b)/2:
//   F = k (-g)/(1 - (-g)/R) - c dg/dt >= 0,  R = (d_a + d_b)/2,   along x_a - x_b: stiffer the deeper, so that no line goes through the
//   other; friction mu F tanh(v_t/v_eps) against the sliding. The forces go to the two nodes of each segment by the lever rule,
//   equal and opposite, so that the lines keep their momentum.
// Where two segments are nearly parallel (sin of the angle below 0.15, all of it below 0.05) the place where they are nearest
// jumps; there they touch at two places of the length on which they lie side by side, with the share of that length each.
// At a node of a line the contact belongs to one of its two segments.
// k: given, and then the time step follows it, or so that two nodes that meet at 2 m/s press the lines into each other by 5 % of R, softer if
// the explicit time step of the lines without contact does not bear it.
// It stands for the walls of both tubes; the lines meet at a speed that hardly depends on it, the force does.
//
// Wake (Huse 1993, OTC 7237): behind a line upstream the current, taken across the line that feels it, is smaller by
//   dU = V (C_D d/x_s)^(1/2) exp(-0.693 (y/b)^2),   b = 0.25 (C_D d x_s)^(1/2),   x_s = x + 4 d/C_D,
//   V the current across the line upstream, d and C_D its diameter and drag coefficient, x and y downstream and across from it in the
//   plane normal to the line that is sheltered. Of several lines the one with the largest dU counts. The drag, and the vortex shedding if
//   there is one, follow the smaller velocity. lift: the pull towards the middle of the wake, proportional to the gradient of the drag across it
//   (Rawlins' hypothesis): C_L = - lift d_b d/dy [C_D (1 - dU/U)^2]; its factor comes from tests, 0 without them.
// The wakes are those of the current without the waves, taken at the converged nodes; static solutions repeat until they fit the shape.

#include"coral/mooring/coral_mooring.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

void mooring_system::add_contact(const line_contact &q)
{
    contact_t c;
    static_cast<line_contact&>(c) = q;
    for(const auto &[k1, k2] : c.pairs)
        if(std::min(k1, k2) < 0 || std::max(k1, k2) >= (int)lines_.size() || k1==k2)
            throw std::runtime_error("coral::mooring_system: contact " + q.name + " of an unknown line, or of a line with itself");
    if(c.pairs.empty()) throw std::runtime_error("coral::mooring_system: contact " + q.name + " without a pair of lines");
    contacts_.push_back(c);
    touch_ = touch_ || c.touch;
    wake_ = wake_ || c.wake;
    update_dt();
    cvalid_ = false;
}

// the stiffness of the contacts: given, or what the sub-step of the lines bears; called when the sub-step is known
void mooring_system::update_contacts()
{
    for(contact_t &c : contacts_)
    {
        if(!c.touch) continue;
        double m = 1.0e300, R = 1.0e300;
        for(const auto &q : c.pairs)
        {
            for(int k : {q.first, q.second}) m = std::min(m, lines_[k].p.mass_min()*lines_[k].l);
            R = std::min(R, 0.5*(lines_[q.first].p.d + lines_[q.second].p.d));
        }
        // two nodes that meet at 2 m/s press the lines into each other by 5 % of the sum of their radii
        c.ks = c.k > 0.0 ? c.k : std::min(m/(8.0*dt_*dt_), 0.5*m*std::pow(2.0/(0.05*R), 2));
        c.cs = c.c >= 0.0 ? c.c : 0.2*std::sqrt(0.5*c.ks*m);
        c.cs = std::min(c.cs, 0.25*m/dt_);
    }
}

namespace
{
    // the nearest points a0 + u da, b0 + w db (0 <= u, w <= 1) of two segments
    void nearest(const Vec3 &a0, const Vec3 &da, const Vec3 &b0, const Vec3 &db, double &u, double &w)
    {
        const Vec3 r = a0 - b0;
        const double a = da.squaredNorm(), e = db.squaredNorm(), f = db.dot(r), c = da.dot(r), b = da.dot(db), D = a*e - b*b;
        u = D > 1.0e-14*a*e ? std::clamp((b*f - c*e)/D, 0.0, 1.0) : 0.5;
        w = e > 0.0 ? (b*u + f)/e : 0.0;
        if(w < 0.0) {w = 0.0; u = a > 0.0 ? std::clamp(-c/a, 0.0, 1.0) : 0.0;}
        else if(w > 1.0) {w = 1.0; u = a > 0.0 ? std::clamp((b - c)/a, 0.0, 1.0) : 0.0;}
    }
}

void mooring_system::contacts_find(const state &s, double T) const
{
    cp_.clear();
    // boxes of eight segments, wider by how far their nodes go in the step
    const int nb = 8;
    struct box {Vec3 lo, hi;};
    std::vector<std::vector<box>> bx(lines_.size());
    std::vector<double> reach(lines_.size(), 0.0);
    auto boxes = [&](int k)
    {
        if(!bx[k].empty()) return;
        const line_t &L = lines_[k];
        double v = 0.0;
        for(int i=0; i<=L.N; ++i) v = std::max(v, s.v[L.off+i].norm());
        reach[k] = 0.5*L.p.d + (T > 0.0 ? 0.25*L.p.d + 2.0*v*T : 0.0);
        for(int j=0; j<L.N; j+=nb)
        {
            box b{s.r[L.off+j], s.r[L.off+j]};
            for(int i=j+1; i<=std::min(j+nb, L.N); ++i) {b.lo = b.lo.cwiseMin(s.r[L.off+i]); b.hi = b.hi.cwiseMax(s.r[L.off+i]);}
            b.lo.array() -= reach[k];
            b.hi.array() += reach[k];
            bx[k].push_back(b);
        }
    };
    for(size_t q=0; q<contacts_.size(); ++q)
    {
        const contact_t &c = contacts_[q];
        c.w = contact_result();
        if(!c.touch) continue;
        for(const auto &[k1, k2] : c.pairs)
            {
                boxes(k1);
                boxes(k2);
                const line_t &A = lines_[k1], &B = lines_[k2];
                for(size_t b1=0; b1<bx[k1].size(); ++b1)
                    for(size_t b2=0; b2<bx[k2].size(); ++b2)
                    {
                        if((bx[k1][b1].lo.array() > bx[k2][b2].hi.array()).any() || (bx[k2][b2].lo.array() > bx[k1][b1].hi.array()).any()) continue;
                        for(int j1=nb*(int)b1; j1<std::min(nb*(int)(b1+1), A.N); ++j1)
                            for(int j2=nb*(int)b2; j2<std::min(nb*(int)(b2+1), B.N); ++j2)
                            {
                                const Vec3 &a = s.r[A.off+j1], &b = s.r[B.off+j2];
                                const Vec3 da = s.r[A.off+j1+1] - a, db = s.r[B.off+j2+1] - b;
                                double u, w;
                                nearest(a, da, b, db, u, w);
                                const double d = (a + u*da - b - w*db).norm();
                                if(d <= reach[k1] + reach[k2]) cp_.push_back({(int)q, k1, j1, k2, j2});
                            }
                    }
            }
    }
}

void mooring_system::contact_forces(const state &s, bool upd) const
{
    for(const line_t &L : lines_) L.Cf.assign(L.N + 1, Vec3::Zero());
    if(upd)
        for(const contact_t &c : contacts_) c.sum = 0.0;
    for(const contact_pair &q : cp_)
    {
        const contact_t &c = contacts_[q.c];
        const line_t &A = lines_[q.k1], &B = lines_[q.k2];
        const int ia = A.off + q.j1, ib = B.off + q.j2;
        const Vec3 &a = s.r[ia], &b = s.r[ib];
        const Vec3 da = s.r[ia+1] - a, db = s.r[ib+1] - b;
        const double la = da.norm(), lb = db.norm(), R = 0.5*(A.p.d + B.p.d);
        if(!(la > 0.0) || !(lb > 0.0)) continue;
        // the contact at the places u and w of the segments with the share h of the stiffness
        auto touch = [&](double u, double w, double h)
        {
            Vec3 n = a + u*da - b - w*db;
            const double d = n.norm(), g = d - R;
            const bool nearer = upd && g < c.w.gap;
            if(nearer)
            {
                c.w.gap = g;
                c.w.a = q.k1; c.w.b = q.k2;
                c.w.sa = (q.j1 + u)*A.l; c.w.sb = (q.j2 + w)*B.l;
            }
            if(!(g < 0.0)) return;
            n = d > 1.0e-9*R ? Vec3(n/d) : Vec3(da.cross(db).normalized());
            if(!n.allFinite()) return;
            const Vec3 v = (1.0 - u)*s.v[ia] + u*s.v[ia+1] - (1.0 - w)*s.v[ib] - w*s.v[ib+1];
            const double vn = v.dot(n), y = std::min(-g/R, 0.98);
            const double Fn = std::max(0.0, cfac_*c.ks*y*R/(1.0 - y) - c.cs*vn)*h;
            if(!(Fn > 0.0)) return;
            Vec3 F = Fn*n;
            if(c.mu > 0.0)
            {
                const Vec3 vt = v - vn*n;
                const double w1 = vt.norm();
                if(w1 > 0.0) F -= (c.mu*Fn*std::tanh(w1/c.v_eps)/w1)*vt;
            }
            A.Cf[q.j1] += (1.0 - u)*F; A.Cf[q.j1+1] += u*F;
            B.Cf[q.j2] -= (1.0 - w)*F; B.Cf[q.j2+1] -= w*F;
            if(upd)
            {
                c.sum += Fn;
                c.w.v = std::max(c.w.v, -vn);
            }
        };
        const double sn = da.cross(db).norm()/(la*lb);
        const double x = std::clamp((sn - 0.05)/0.1, 0.0, 1.0), cross = x*x*(3.0 - 2.0*x);
        if(cross > 0.0)
        {
            double u, w;
            nearest(a, da, b, db, u, w);
            // at a node: the segment that comes nearer, else the one that ends there
            const Vec3 pa = a + u*da, pb = b + w*db;
            const double z = 1.0e-9;
            const bool skip = (u <= z && q.j1 > 0) || (w <= z && q.j2 > 0)
                              || (u >= 1.0 - z && q.j1 + 1 < A.N && (pb - pa).dot(s.r[ia+2] - s.r[ia+1]) > z*la*la)
                              || (w >= 1.0 - z && q.j2 + 1 < B.N && (pa - pb).dot(s.r[ib+2] - s.r[ib+1]) > z*lb*lb);
            if(!skip) touch(u, w, cross);
        }
        if(cross < 1.0)
        {
            // the part of the first segment beside the second, two places of it (Gauss points)
            const Vec3 ta = da/la;
            double p0 = (b - a).dot(ta)/la, p1 = (b + db - a).dot(ta)/la;
            if(p0 > p1) std::swap(p0, p1);
            p0 = std::max(p0, 0.0);
            p1 = std::min(p1, 1.0);
            if(p1 > p0)
                for(double z : {0.2113248654051871, 0.7886751345948129})
                {
                    const double u = p0 + z*(p1 - p0);
                    const double w = std::clamp((a + u*da - b).dot(db)/(lb*lb), 0.0, 1.0);
                    touch(u, w, 0.5*(1.0 - cross)*(p1 - p0));
                }
        }
    }
    if(upd)
        for(const contact_t &c : contacts_) c.w.F = std::max(c.w.F, c.sum);
}

void mooring_system::contacts_keep(const state &s)
{
    for(contact_t &c : contacts_)
    {
        const long hits = c.r.hits;
        const double v = c.r.v;
        const bool touch = c.w.F > 0.0;
        // nothing near during the step: the gap of the converged shape, for the output
        if(c.w.gap > 1.0e29)
        {
            for(const auto &[k1, k2] : c.pairs)
                {
                    const line_t &A = lines_[k1], &B = lines_[k2];
                    const double R = 0.5*(A.p.d + B.p.d);
                    for(int j1=0; j1<A.N; ++j1)
                        for(int j2=0; j2<B.N; ++j2)
                        {
                            const Vec3 &a = s.r[A.off+j1], &b = s.r[B.off+j2];
                            // quick: the middles further apart than the best plus the half lengths
                            const Vec3 da = s.r[A.off+j1+1] - a, db = s.r[B.off+j2+1] - b;
                            const double far = c.w.gap + R + 0.5*(da.norm() + db.norm());
                            if((a + 0.5*da - b - 0.5*db).squaredNorm() > far*far) continue;
                            double u, w;
                            nearest(a, da, b, db, u, w);
                            const double g = (a + u*da - b - w*db).norm() - R;
                            if(g < c.w.gap)
                            {
                                c.w.gap = g;
                                c.w.a = k1; c.w.b = k2;
                                c.w.sa = (j1 + u)*A.l; c.w.sb = (j2 + w)*B.l;
                            }
                        }
                }
        }
        const double vn = c.w.v;
        c.r = c.w;
        c.r.hits = hits + (touch && !c.near ? 1 : 0);
        c.r.v = touch && !c.near ? vn : v;
        c.near = touch;
        if(msg_ && touch && -c.r.gap > 0.25*(lines_[c.r.a].p.d + lines_[c.r.b].p.d) && !c.warned)
        {
            c.warned = true;
            (*msg_)<<"CORAL: warning: line_contact "<<c.name<<": the lines are pressed into each other by half of their radii ("<<-c.r.gap
                   <<" m): a larger k (now "<<c.ks<<" N/m)"<<std::endl;
        }
    }
}

double mooring_system::update_wakes(double relax)
{
    if(!wake_) return 0.0;
    // the new wakes, then into the old ones by the share relax
    std::vector<std::vector<Vec3>> W(lines_.size()), Q(lines_.size());
    std::vector<std::vector<double>> best(lines_.size());
    auto shelter = [&](int kb, int ka, double lift)
    {
        // line kb behind line ka
        const line_t &B = lines_[kb], &A = lines_[ka];
        if(W[kb].empty())
        {
            W[kb].assign(B.N + 1, Vec3::Zero());
            Q[kb].assign(B.N + 1, Vec3::Zero());
            best[kb].assign(B.N + 1, 0.0);
        }
        const double cd = A.p.Cdn*A.p.d;
        if(!(cd > 0.0)) return;
        for(int i=0; i<=B.N; ++i)
        {
            const Vec3 &x = r_[B.off+i];
            Vec3 q = r_[B.off+std::min(i+1, B.N)] - r_[B.off+std::max(i-1, 0)];
            if(!(q.norm() > 0.0)) continue;
            q.normalize();
            Vec3 U = current_at(x(2));
            U -= U.dot(q)*q;
            const double Un = U.norm();
            if(!(Un > 0.0)) continue;
            const Vec3 e = U/Un, h = q.cross(e);
            // where the other line goes through the plane normal to this one
            double f0 = (r_[A.off] - x).dot(q);
            for(int j=0; j<A.N; ++j)
            {
                const double f1 = (r_[A.off+j+1] - x).dot(q);
                const bool through = (f0 <= 0.0) != (f1 <= 0.0);
                const double z = through ? f0/(f0 - f1) : 0.0;
                f0 = f1;
                if(!through) continue;
                const Vec3 a = (1.0 - z)*r_[A.off+j] + z*r_[A.off+j+1], d = x - a;
                const double X = d.dot(e), Y = d.dot(h);
                if(!(X > 0.0)) continue;
                const Vec3 ta = (r_[A.off+j+1] - r_[A.off+j]).normalized();
                Vec3 V = current_at(a(2));
                V -= V.dot(ta)*ta;
                const double xs = X + 4.0*A.p.d/A.p.Cdn, b = 0.25*std::sqrt(cd*xs);
                const double D = std::min(V.norm()*std::sqrt(cd/xs)*std::exp(-0.693*Y*Y/(b*b)), Un);
                if(!(D > best[kb][i])) continue;
                best[kb][i] = D;
                W[kb][i] = D*e;
                // force per |U - dU|^2: 1/2 rho d_b C_L (U/(U - dU))^2, C_L (U/(U-dU))^2 = -lift d_b C_D 2 (1.386 Y/b^2) dU/(U - dU)
                const double r = std::max(Un - D, 0.05*Un);
                Q[kb][i] = -(0.5*B.p.rho*B.p.d*lift*B.p.d*B.p.Cdn*2.0*1.386*Y/(b*b)*D/r)*h;
            }
        }
    };
    for(const contact_t &c : contacts_)
        if(c.wake)
            for(const auto &[k1, k2] : c.pairs) {shelter(k1, k2, c.lift); shelter(k2, k1, c.lift);}
    double ch = 0.0;
    for(size_t k=0; k<lines_.size(); ++k)
    {
        line_t &L = lines_[k];
        if(W[k].empty()) continue;
        L.Wk.resize(L.N + 1, Vec3::Zero());
        L.Wl.resize(L.N + 1, Vec3::Zero());
        for(int i=0; i<=L.N; ++i)
        {
            const Vec3 d = W[k][i] - L.Wk[i];
            ch = std::max(ch, d.norm());
            L.Wk[i] = relax < 1.0 ? Vec3(L.Wk[i] + relax*d) : W[k][i];
            L.Wl[i] = relax < 1.0 ? Vec3(L.Wl[i] + relax*(Q[k][i] - L.Wl[i])) : Q[k][i];
        }
    }
    return ch;
}

}
