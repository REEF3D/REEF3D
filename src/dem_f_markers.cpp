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

/*--------------------------------------------------------------------
Resolved particles: direct forcing at markers on the surface of the particle (Uhlmann 2005; Breugem 2012).

The velocity of the fluid is interpolated to the markers, and the difference to the velocity of the surface is
spread back to the grid with the same kernel (three points, Roma, Peskin & Berger 1999), in two iterations.
The fluid deeper than one and a half cells in the particle gets the velocity of the particle.

With a band (before, and still in the single phase) every cell within eps of the surface is drawn to the velocity of
the particle by the share H of the smoothed indicator, in every stage of every step. A cell with a small H takes that velocity
after some steps as well, so the particle grows with the number of steps the flow needs to pass it: with a
smaller time step, and with the Reynolds number. (Sphere of ten Cate et al. 2002, case 4: 0.109 m/s with
3.5 ms, 0.103 with 1 ms, experiment 0.128; NHFLOW, Re 4e5, 8 cells across: half of the speed.) The condition at the
markers does not contain the time step.

The kernel makes the particle wider than the markers, so they lie 0.7 cells below the surface (retraction,
Breugem 2012; from the settling spheres of ten Cate, Re 1.5 to 32, 4.8 cells across), less where the particle
is thin.

The order is interior, markers, interior. The forcing step M (u -> M u for a particle at rest) has then the form B A B with
symmetric A and B between 0 and 1, and with the pressure increment of the projection the step cannot grow. Without the
second pass over the interior M is not symmetric where the markers reach into it, and the flow normal to the face of
a cube of 10 cells grew by 3 % per step, whatever the time step, to 500 m/s.

Not in the single phase (F 81 1, F 41): the loads there (picfsf 30 and 37: density_cfd, internal_cfd, set_loads) go with
the band. With the markers a cylinder that entered the water was thrown back out of it.
--------------------------------------------------------------------*/

#include"dem_f.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"field.h"
#include"slice.h"
#include<array>
#include<cmath>

namespace
{
const double retraction = 0.7;      // depth of the markers below the surface, cells
const double interior = 1.5;        // deeper than this the fluid takes the velocity of the particle, cells
const double spacing = 0.8;         // distance of the markers, cells
const int iterations = 2;

// kernel of Roma et al., r in cells
double roma(double r)
{
    r = std::fabs(r);
    if(r<=0.5)
    return (1.0 + std::sqrt(1.0-3.0*r*r))/3.0;
    if(r<1.5)
    return (5.0 - 3.0*r - std::sqrt(std::max(0.0,1.0-3.0*(1.0-r)*(1.0-r))))/6.0;
    return 0.0;
}

// the part of a polygon with side*(x(q)-x0) >= 0
std::vector<dem_vec> cut(const std::vector<dem_vec> &P, int q, double x0, double side)
{
    std::vector<dem_vec> Q;
    for(size_t l=0; l<P.size(); ++l)
    {
        const dem_vec &a = P[l], &b = P[(l+1)%P.size()];
        const double da = side*(a(q)-x0), db = side*(b(q)-x0);
        if(da>=0.0)
        Q.push_back(a);
        if((da>0.0 && db<0.0) || (da<0.0 && db>0.0))
        Q.push_back(a + (b-a)*(da/(da-db)));
    }
    return Q;
}

// overlap of the kernels of two markers at the distance s in cells: the integral of roma(r) roma(r+s), 1/2 for s = 0
double overlap(double s)
{
    static const std::vector<double> tab = []()
    {
        std::vector<double> t(301);
        const int m = 300;
        for(size_t q=0; q<t.size(); ++q)
        for(int l=0; l<m; ++l)
        {
            const double r = -1.5 + 3.0*(l+0.5)/m;
            t[q] += roma(r)*roma(r+0.01*double(q))*3.0/m;
        }
        return t;
    }();
    const double x = 100.0*std::fabs(s);
    const int q = int(x);
    return q>=300 ? 0.0 : tab[q] + (x-q)*(tab[q+1]-tab[q]);
}
}

// The markers of a shape in its own frame. The surface is cut into the pieces that lie in the cubes of a grid of the spacing;
// every cube gives a marker at the centre of its piece, moved onto the surface and then inwards.
// The weight of a marker is the inverse of the sum of its overlaps with all markers. The forcing is stable then: with these
// weights no velocity is overcorrected (the column sums of overlap times weight are 1, so no eigenvalue is above it),
// at edges, in thin particles and where markers lie closer. The markers of other particles nearby come in marker_cells. In 2D the particle is a section: the markers of its outline, axis is the
// direction across in the frame of the shape
const vector<dem_f::marker>& dem_f::markers(int shape, const dem_vec &across)
{
    const dem_vec e = core.plane2D ? across : dem_vec(dem_vec::Zero());
    const std::array<long,4> key = {long(shape),std::lround(1.0e4*e(0)),std::lround(1.0e4*e(1)),std::lround(1.0e4*e(2))};

    auto it = markerset.find(key);
    if(it!=markerset.end())
    return it->second;

    const dem_shape &S = core.shapes[shape];
    const double h = spacing*dxs;

    struct bin {dem_vec x = dem_vec::Zero(); double A = 0.0;};
    std::map<std::array<long,3>,bin> bins;

    for(size_t t=0; t<S.tri.size(); t+=3)
    {
        const dem_vec a = S.vert[S.tri[t]], b = S.vert[S.tri[t+1]]-a, c = S.vert[S.tri[t+2]]-a;
        const dem_vec nt = b.cross(c);

        if(!(nt.norm()>0.0) || std::fabs(nt.dot(e))>0.7*nt.norm())
        continue;

        // the pieces of the triangle in the cubes, cut one direction after the other
        vector<vector<dem_vec>> piece(1), next;
        for(const dem_vec &x : {a,dem_vec(a+b),dem_vec(a+c)})
        piece[0].push_back(x);

        for(int q=0; q<3; ++q)
        {
            next.clear();
            for(const auto &P : piece)
            {
                double lo = P[0](q), hi = lo;
                for(const dem_vec &x : P)
                {
                    lo = std::min(lo,x(q));
                    hi = std::max(hi,x(q));
                }
                for(long l=std::lround(lo/h); l<=std::lround(hi/h); ++l)
                {
                    vector<dem_vec> Q = cut(P,q,(l-0.5)*h,1.0);
                    Q = cut(Q,q,(l+0.5)*h,-1.0);
                    if(Q.size()>2)
                    next.push_back(Q);
                }
            }
            piece.swap(next);
        }

        for(const auto &P : piece)
        for(size_t l=2; l<P.size(); ++l)
        {
            const double A = 0.5*(P[l-1]-P[0]).cross(P[l]-P[0]).norm();
            dem_vec x = (P[0]+P[l-1]+P[l])/3.0, mid = dem_vec::Zero();
            for(const dem_vec &y : P)
            mid += y/double(P.size());
            x -= x.dot(e)*e;
            mid -= mid.dot(e)*e;
            if(!(A>0.0))
            continue;
            bin &B = bins[{std::lround(mid(0)/h),std::lround(mid(1)/h),std::lround(mid(2)/h)}];
            B.x += A*x;
            B.A += A;
        }
    }

    vector<marker> M;
    const double d = 1.0e-3*S.deq;

    for(auto &b : bins)
    {
        dem_vec x = b.second.x/b.second.A, n = dem_vec::Zero();

        for(int q=0; q<3; ++q)
        {
            dem_vec g;
            for(int c=0; c<3; ++c)
            g(c) = S.sdf(x + d*dem_vec::Unit(c)) - S.sdf(x - d*dem_vec::Unit(c));
            g -= g.dot(e)*e;
            if(!(g.norm()>0.0))
            break;
            n = g.normalized();
            x -= S.sdf(x)*n;
        }

        // inwards, not beyond the middle of the particle
        double r = retraction*dxs;
        for(int q=0; q<20 && S.sdf(x - r*n)>-0.9*r; ++q)
        r *= 0.8;

        M.push_back({x - r*n,0.0});
    }

    for(auto &m : M)
    {
        double sum = 0.0;
        for(auto &q : M)
        {
            const dem_vec s = (m.x-q.x)/dxs;
            if(s.squaredNorm()>27.0)
            continue;
            if(!core.plane2D)
            sum += overlap(s(0))*overlap(s(1))*overlap(s(2));
            else
            {
                // two directions of the section
                const dem_vec e1 = e.unitOrthogonal(), e2 = e.cross(e1);
                sum += overlap(s.dot(e1))*overlap(s.dot(e2));
            }
        }
        m.w = 1.0/sum;
    }

    return markerset[key] = M;
}

// The cells around the markers of all resolved particles with their weights: comp 0 to 2 the faces of u, v, w (CFD),
// 3 the centres (NHFLOW). The levels of NHFLOW may be much closer than dx: the kernel is not narrower than dx there
void dem_f::marker_cells(lexer *p, int comp, slice *WL, vector<marker_support> &sup)
{
    sup.clear();

    vector<marker_cell> C;
    const double box = 3.0*dxs;     // reach of the overlap of two kernels

    // the markers of the particles that come close to another one, in boxes of that size
    std::map<std::array<long,3>,vector<std::pair<int,dem_vec>>> near;
    const auto at = [&](const dem_vec &X, int q) {return core.plane2D && q==1 ? 0L : long(std::floor(X(q)/box));};
    vector<char> crowded(nb,0);

    vector<int> resolved;
    for(int n=0; n<nb; ++n)
    if(core.bodies[n].active && core.bodies[n].mode==1)
    resolved.push_back(n);

    for(size_t q=0; q<resolved.size(); ++q)
    for(size_t l=q+1; l<resolved.size(); ++l)
    {
        const dem_body &A = core.bodies[resolved[q]], &B = core.bodies[resolved[l]];
        if((A.x-B.x).norm()<core.shapes[A.shape].rbound+core.shapes[B.shape].rbound+box)
        crowded[resolved[q]] = crowded[resolved[l]] = 1;
    }

    for(int n : resolved)
    if(crowded[n])
    {
        const dem_body &B = core.bodies[n];
        for(const marker &m : markers(B.shape,B.R.transpose()*dem_vec::UnitY()))
        {
            const dem_vec X = B.x + B.R*m.x;
            near[{at(X,0),at(X,1),at(X,2)}].push_back({n,X});
        }
    }

    for(int n : resolved)
    {
        const dem_body &B = core.bodies[n];
        const double reach = core.shapes[B.shape].rbound + 1.5*dxs;
        if(B.x(0)+reach<p->originx || B.x(0)-reach>p->endx || (p->j_dir==1 && (B.x(1)+reach<p->originy || B.x(1)-reach>p->endy)))
        continue;
        if(comp<3 && (B.x(2)+reach<p->originz || B.x(2)-reach>p->endz))
        continue;

        for(const marker &m : markers(B.shape,B.R.transpose()*dem_vec::UnitY()))
        {
            const dem_vec r = B.R*m.x, X = B.x + r;
            const int ic = p->posc_i(X(0)), jc = p->j_dir==1 ? p->posc_j(X(1)) : 0;
            const int kc = comp<3 ? p->posc_k(X(2)) : 0;
            const int k0 = comp<3 ? std::max(kc-3,-3) : 0, k1 = comp<3 ? std::min(kc+3,p->knoz+2) : p->knoz-1;

            C.clear();
            double sum = 0.0;
            bool local = false;

            for(i=std::max(ic-3,-3); i<=std::min(ic+3,p->knox+2); ++i)
            for(j=p->j_dir==1 ? std::max(jc-3,-3) : 0; j<=(p->j_dir==1 ? std::min(jc+3,p->knoy+2) : 0); ++j)
            {
                k = std::max(k0,0);
                const double dx = comp==0 ? p->DXP[IP] : p->DXN[IP], dy = comp==1 ? p->DYP[JP] : p->DYN[JP];
                double wh = roma(((comp==0 ? p->pos1_x() : p->pos_x()) - X(0))/dx);
                if(p->j_dir==1)
                wh *= roma(((comp==1 ? p->pos2_y() : p->pos_y()) - X(1))/dy);
                if(!(wh>0.0))
                continue;

                for(k=k0; k<=k1; ++k)
                {
                    double dz = comp==2 ? p->DZP[KP] : p->DZN[KP], hz = dz;
                    if(comp==3)
                    {
                        dz *= (*WL)(i,j);
                        hz = std::max(dz,dxs);
                    }
                    const double w = wh*roma(((comp==2 ? p->pos3_z() : p->pos_z()) - X(2))/hz);
                    if(!(w>0.0))
                    continue;

                    const double dV = dx*dy*dz;
                    const bool mine = i>=0 && i<p->knox && j>=0 && j<p->knoy && k>=0 && k<p->knoz;
                    C.push_back({i,j,k,int(IJK),w,dV,dV,mine});
                    sum += w*dV;
                    local = local || mine;
                }
            }

            if(!(sum>0.0) || !local)
            continue;

            marker_support s;
            s.body = n;
            s.r = r;
            s.sum = sum;
            s.w = m.w;

            // the markers of the other particles here, see markers()
            if(crowded[n])
            {
                double others = 0.0;
                for(int q0=-1; q0<=1; ++q0)
                for(int q1=(core.plane2D ? 0 : -1); q1<=(core.plane2D ? 0 : 1); ++q1)
                for(int q2=-1; q2<=1; ++q2)
                {
                    const auto it = near.find({at(X,0)+q0,at(X,1)+q1,at(X,2)+q2});
                    if(it==near.end())
                    continue;
                    for(const auto &o : it->second)
                    if(o.first!=n)
                    {
                        const dem_vec d = (o.second-X)/dxs;
                        others += overlap(d(0))*overlap(d(2))*(core.plane2D ? 1.0 : overlap(d(1)));
                    }
                }
                s.w = 1.0/(1.0/m.w + others);
            }
            s.cells = C;
            sup.push_back(s);
        }
    }
}

// velocity of the surface at a marker minus that of the fluid there
double dem_f::marker_slip(const marker_support &s, int c, const std::function<double(const marker_cell&)> &vel) const
{
    const dem_body &B = core.bodies[s.body];
    double sum = 0.0;
    for(const marker_cell &q : s.cells)
    sum += q.w*q.m*vel(q);
    return (B.v + B.w.cross(s.r))(c) - sum/s.sum;
}

void dem_f::markers_cfd(lexer *p, fdm *a, ghostcell *pgc, double dt, int st, field &rho, field &u, field &v, field &w)
{
    field *vel[3] = {&u,&v,&w};
    const int *flag[3] = {p->flag1,p->flag2,p->flag3};

    vector<marker_support> sup;
    vector<double> slip;

    for(int c=0; c<3; ++c)
    {
        if(c==1 && p->j_dir==0)
        continue;

        field &f = *vel[c];
        marker_cells(p,c,nullptr,sup);
        slip.resize(sup.size());

        for(marker_support &s : sup)
        {
            s.sum = 0.0;
            for(marker_cell &q : s.cells)
            {
                i = q.i;
                j = q.j;
                k = q.k;
                const int i1 = std::min(i+(c==0),p->knox+2), j1 = std::min(j+(c==1),p->knoy+2), k1 = std::min(k+(c==2),p->knoz+2);
                q.m = 0.5*(rho(i,j,k)+rho(i1,j1,k1))*q.dV;
                s.sum += q.w*q.m;
            }
        }

        auto place = [&](const marker_cell &q, const dem_body &B)
        {
            i = q.i;
            j = q.j;
            k = q.k;
            return relpos(p,c==0 ? p->pos1_x() : p->pos_x(),c==1 ? p->pos2_y() : p->pos_y(),c==2 ? p->pos3_z() : p->pos_z(),B.x);
        };

        // the velocity of a point of the grid changes by du: force on the particle
        auto add = [&](int n, const marker_cell &q, double du)
        {
            if(!q.mine || flag[c][q.q]<=0)
            return;

            f.V[q.q] += du;

            dem_vec dF = dem_vec::Zero();
            dF(c) = -du*q.m/dt;
            core.bodies[n].cpl.Fs[st] += dF;
            core.bodies[n].cpl.Ts[st] += place(q,core.bodies[n]).cross(dF);
        };

        for(int it=0; it<iterations; ++it)
        {
            if(c==0)
            pgc->start1(p,u,10);
            if(c==1)
            pgc->start2(p,v,11);
            if(c==2)
            pgc->start3(p,w,12);

            // the mean velocity by mass: at the water surface a marker has cells of water and of air, and with the
            // mean by volume the fast air there pushed the water (stray velocities four times as high, and a
            // floating sphere was kicked)
            for(size_t m=0; m<sup.size(); ++m)
            slip[m] = marker_slip(sup[m],c,[&](const marker_cell &q) {return f.V[q.q];});

            for(size_t m=0; m<sup.size(); ++m)
            for(const marker_cell &q : sup[m].cells)
            add(sup[m].body,q,slip[m]*sup[m].w*q.w);
        }

        // the interior again, where the markers reach into it (see above)
        for(const marker_support &s : sup)
        for(const marker_cell &q : s.cells)
        {
            const dem_body &B = core.bodies[s.body];
            const dem_vec r = place(q,B);
            if(forced(B,r)>0.0)
            add(s.body,q,(B.v + B.w.cross(r))(c) - f.V[q.q]);
        }
    }
}

void dem_f::markers_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double dt, int st, double *UH, double *VH, double *WH, slice &WL)
{
    double *vel[3] = {d->U,d->V,d->W};
    double *hvel[3] = {UH,VH,WH};

    vector<marker_support> sup;
    marker_cells(p,3,&WL,sup);
    vector<dem_vec> slip(sup.size(),dem_vec::Zero());

    auto place = [&](const marker_cell &q, const dem_body &B)
    {
        i = q.i;
        j = q.j;
        k = q.k;
        return relpos(p,p->pos_x(),p->pos_y(),p->pos_z(),B.x);
    };

    auto add = [&](int n, const marker_cell &q, const dem_vec &du)
    {
        const dem_vec r = place(q,core.bodies[n]);
        if(!q.mine || p->flag4[q.q]<=0 || p->wet[IJ]==0)
        return;

        for(int c=0; c<3; ++c)
        {
            vel[c][q.q] += du(c);
            hvel[c][q.q] += du(c)*WL(i,j);
        }

        const dem_vec dF = -p->W1*du*q.dV/dt;
        core.bodies[n].cpl.Fs[st] += dF;
        core.bodies[n].cpl.Ts[st] += r.cross(dF);
    };

    for(int it=0; it<iterations; ++it)
    {
        pgc->start4V(p,d->U,10);
        pgc->start4V(p,d->V,11);
        pgc->start4V(p,d->W,12);

        for(size_t m=0; m<sup.size(); ++m)
        for(int c=0; c<3; ++c)
        if(c!=1 || p->j_dir==1)
        slip[m](c) = marker_slip(sup[m],c,[&](const marker_cell &q) {return vel[c][q.q];});

        for(size_t m=0; m<sup.size(); ++m)
        for(const marker_cell &q : sup[m].cells)
        add(sup[m].body,q,slip[m]*sup[m].w*q.w);
    }

    // the interior again, where the markers reach into it
    for(const marker_support &s : sup)
    for(const marker_cell &q : s.cells)
    {
        const dem_body &B = core.bodies[s.body];
        const dem_vec r = place(q,B);
        if(!(forced(B,r)>0.0))
        continue;
        dem_vec du = B.v + B.w.cross(r) - dem_vec(d->U[q.q],d->V[q.q],d->W[q.q]);
        if(p->j_dir==0)
        du(1) = 0.0;
        add(s.body,q,du);
    }
}

// share of the forcing at a point of the grid: 1 in the interior of the particle, 0 elsewhere (the markers)
double dem_f::forced(const dem_body &B, const dem_vec &r) const
{
    // points of exactly this depth belong to it on all sides of the particle, whatever the round-off
    return bodydist(B,r)<-interior*(1.0-1.0e-6)*dxs ? 1.0 : 0.0;
}
