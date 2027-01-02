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

#include"coral/reef3d/coral_strips.h"
#include"coral/structure/coral_strip.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"turbulence.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<cstdlib>
#include<iostream>
#include<stdexcept>
#include<sys/stat.h>

namespace
{
    // three-point regularised delta function (Roma, Peskin, Berger 1999), r in cells
    double roma(double r)
    {
        r = std::fabs(r);
        if(r <= 0.5) return (1.0 + std::sqrt(1.0 - 3.0*r*r))/3.0;
        if(r < 1.5) return (5.0 - 3.0*r - std::sqrt(std::max(0.0, 1.0 - 3.0*(1.0 - r)*(1.0 - r))))/6.0;
        return 0.0;
    }
}

coral_strips::coral_strips(lexer *p, ghostcell *pgc)
{
    pgc->bcast_int(&p->FSI_count, 1);
    n_ = p->FSI_count;
}

coral_strips::~coral_strips() = default;

// N: the nodes from the first cell of the rank on, with two cells of its neighbours on either side
bool coral_strips::locate(const double *N, int n, double x, int &ic)
{
    if(!(x >= N[-2] && x < N[n+2])) return false;
    ic = (int)(std::upper_bound(N - 2, N + n + 3, x) - N) - 1;
    return true;
}

// flat: the one cell of a 2D domain takes everything
bool coral_strips::weigh(const double *N, const double *P, int n, bool flat, double x, axis &a)
{
    for(int k=0; k<5; ++k) a.f[k] = a.c[k] = 0.0;
    if(flat)
    {
        a.ic = 0;
        a.d = N[1] - N[0];
        a.f[2] = a.c[2] = 1.0;
        return x >= N[0] && x <= N[1];
    }
    if(!locate(N, n, x, a.ic)) return false;
    a.d = N[a.ic+1] - N[a.ic];
    for(int k=0; k<5; ++k)
    {
        const int i = a.ic + k - 2;
        a.f[k] = roma((N[i+1] - x)/a.d);         // the velocity of cell i across its face i+1/2
        a.c[k] = roma((P[i] - x)/a.d);
    }
    return true;
}

bool coral_strips::stencil(lexer *p, const double *x, axis &ax, axis &ay, axis &az) const
{
    const int m = marge;
    return weigh(p->XN + m, p->XP + m, p->knox, false, x[0], ax)
        && weigh(p->YN + m, p->YP + m, p->knoy, p->j_dir==0, x[1], ay)
        && weigh(p->ZN + m, p->ZP + m, p->knoz, false, x[2], az);
}

// of the cell at x, 0 outside of the domain
double coral_strips::cell_size(lexer *p, ghostcell *pgc, const double *x) const
{
    const int m = marge;
    int a, b, c;
    double d = 0.0;
    if(locate(p->XN + m, p->knox, x[0], a) && locate(p->YN + m, p->knoy, x[1], b) && locate(p->ZN + m, p->knoz, x[2], c))
        if(a >= 0 && a < p->knox && b >= 0 && b < p->knoy && c >= 0 && c < p->knoz)
            d = p->DXN[a + m];
    return pgc->globalmax(d);
}

void coral_strips::initialize(lexer *p, fdm *a, ghostcell *pgc, turbulence *pturb)
{
    turb_ = pturb;
    if(p->mpirank==0)
        cout<<"FSI: "<<n_<<" flexible strip"<<(n_==1 ? "" : "s")<<" (REEF3D::CORAL)"<<endl;

    size_t points = 0;
    for(int s=0; s<n_; ++s)
    {
        coral::strip_spec q;
        q.foot = coral::Vec3(p->Z11_x[s], p->Z11_y[s], p->Z11_z[s]);
        q.L = p->Z11_l[s];
        q.W = p->Z11_w[s];
        q.T = p->Z11_t[s];
        q.rho = p->Z11_rho[s];
        q.E = p->Z11_e[s];
        q.Ix = p->Z11_ix[s];
        q.Iy = p->Z11_iy[s];
        q.Iz = p->Z11_iz[s];
        q.nu = p->Z11_nu[s];
        q.n = (int)p->Z11_n[s];
        q.damping.axial = 2.0*p->Z12_cdx;
        q.damping.shear_y = 2.0*p->Z12_cdy;
        q.damping.shear_z = 2.0*p->Z12_cdz;
        q.damping.torsion = 2.0*p->Z12_ckx;
        q.damping.bend_y = 2.0*p->Z12_cky;
        q.damping.bend_z = 2.0*p->Z12_ckz;
        q.gravity = coral::Vec3(a->gi, a->gj, a->gk);
        q.rho_f = p->W1;
        q.moments = p->Y2!=1;
        const coral::Vec3 mid = q.foot + 0.5*q.L*coral::Vec3::UnitZ();
        q.h = cell_size(p, pgc, mid.data());
        try
        {
            strip_.push_back(std::make_unique<coral::strip>(q, "strip " + std::to_string(s + 1) + " (Z 11)"));
        }
        catch(const std::exception &e)
        {
            if(p->mpirank==0) cout<<endl<<"!!! "<<e.what()<<endl<<endl;
            pgc->final(true);
            exit(1);
        }
        points += strip_.back()->points().size();
    }
    buf_.assign(3*points, 0.0);
    if(p->T10==2)
        omega_ = std::make_unique<field4>(p);

    if(p->mpirank==0)
    {
        mkdir("./REEF3D_CFD_Beam", 0777);
        mkdir("./REEF3D_CFD_Beam_STL", 0777);
        out_.resize(n_);
        for(int s=0; s<n_; ++s)
        {
            const std::string k = std::to_string(s) + ".dat";
            out_[s].position.open("./REEF3D_CFD_Beam/REEF3D_Beam_position_" + k);
            out_[s].position<<"time \t x [m] \t y [m] \t z [m]"<<endl;
            out_[s].force.open("./REEF3D_CFD_Beam/REEF3D_Beam_forces_" + k);
            out_[s].force<<"time \t Fx [N] \t Fy [N] \t Fz [N]"<<endl;
        }
    }
    print(p);
    log(p);
}

void coral_strips::forcing(lexer *p, fdm*, ghostcell *pgc, double alpha, field &u, field &v, field &w,
                           field &fx, field &fy, field &fz, bool last)
{
    const double t0 = pgc->timer();
    sample(p, pgc, u, v, w);

    for(auto &s : strip_)
    {
        try
        {
            s->stage(alpha, p->dt, last);
        }
        catch(const std::exception &e)
        {
            if(p->mpirank==0) cout<<endl<<"!!! "<<e.what()<<endl<<endl;
            pgc->final(true);
            exit(1);
        }
    }

    spread(p, alpha*p->dt, fx, fy, fz);
    pgc->start1(p, fx, 10);
    pgc->start2(p, fy, 11);
    pgc->start3(p, fz, 12);
    if(p->T10==2)
        wall_omega(p, pgc);

    if(last)
    {
        print(p);
        log(p);
    }
    if(p->mpirank==0 && last && (p->count%p->P12==0))
    {
        cout<<"FSI time: "<<pgc->timer() - t0;
        if(n_ > 0)
        {
            const coral::timeint_stats &q = strip_[0]->stats();
            cout<<"  strip 1: steps "<<q.steps<<"  Newton iterations "<<q.iterations<<"  Jacobians "<<q.jacobians;
        }
        cout<<endl;
    }
}

// the velocities at the points: from the rank that holds the point, zero outside of the domain
void coral_strips::sample(lexer *p, ghostcell *pgc, field &u, field &v, field &w)
{
    axis ax, ay, az;
    double *b = buf_.data();
    for(auto &s : strip_)
        for(const auto &q : s->points())
        {
            double *r = b;
            b += 3;
            r[0] = r[1] = r[2] = 0.0;
            if(!stencil(p, q.x.data(), ax, ay, az)) continue;
            if(ax.ic < 0 || ax.ic >= p->knox || ay.ic < 0 || ay.ic >= p->knoy || az.ic < 0 || az.ic >= p->knoz) continue;
            for(int l=0; l<5; ++l)
                for(int m=0; m<5; ++m)
                    for(int n=0; n<5; ++n)
                    {
                        const int ii = ax.ic + l - 2, jj = ay.ic + m - 2, kk = az.ic + n - 2;
                        const double du = ax.f[l]*ay.c[m]*az.c[n], dv = ax.c[l]*ay.f[m]*az.c[n], dw = ax.c[l]*ay.c[m]*az.f[n];
                        if(du > 0.0) r[0] += du*u(ii,jj,kk);
                        if(dv > 0.0) r[1] += dv*v(ii,jj,kk);
                        if(dw > 0.0) r[2] += dw*w(ii,jj,kk);
                    }
        }
    if(buf_.empty()) return;
    pgc->globalsum(buf_.data(), (int)buf_.size());
    b = buf_.data();
    for(auto &s : strip_)
        for(auto &q : s->points())
        {
            q.u = coral::Vec3(b[0], b[1], b[2]);
            b += 3;
        }
}

// (v - u)/(alpha dt) of every point over the volume of its fluid layer, at the place where the velocity was sampled (the
// spreading is the adjoint of the interpolation)
void coral_strips::spread(lexer *p, double adt, field &fx, field &fy, field &fz)
{
    axis ax, ay, az;
    for(const auto &s : strip_)
        for(const auto &q : s->points())
        {
            if(!stencil(p, q.xs.data(), ax, ay, az)) continue;
            const coral::Vec3 f = (q.v - q.u)*(q.area*s->spec().h/(adt*ax.d*ay.d*az.d));
            const int i0 = std::max(0, ax.ic - 2), i1 = std::min(p->knox - 1, ax.ic + 2);
            const int j0 = std::max(0, ay.ic - 2), j1 = std::min(p->knoy - 1, ay.ic + 2);
            const int k0 = std::max(0, az.ic - 2), k1 = std::min(p->knoz - 1, az.ic + 2);
            for(int ii=i0; ii<=i1; ++ii)
                for(int jj=j0; jj<=j1; ++jj)
                    for(int kk=k0; kk<=k1; ++kk)
                    {
                        const int l = ii - ax.ic + 2, m = jj - ay.ic + 2, n = kk - az.ic + 2;
                        fx(ii,jj,kk) += f(0)*ax.f[l]*ay.c[m]*az.c[n];
                        fy(ii,jj,kk) += f(1)*ax.c[l]*ay.f[m]*az.c[n];
                        fz(ii,jj,kk) += f(2)*ax.c[l]*ay.c[m]*az.f[n];
                    }
        }
}

// k-omega: sqrt(k)/(cmu^(1/4) kappa y) with y a third of the mean cell size, times 50 and the weight of the kernel, summed
// over the points
void coral_strips::wall_omega(lexer *p, ghostcell*)
{
    field4 &e = *omega_;
    LOOP
    e(i,j,k) = 0.0;

    axis ax, ay, az;
    const double c = 50.0/(0.4*0.33*std::pow(p->cmu, 0.25));
    for(const auto &s : strip_)
        for(const auto &q : s->points())
        {
            if(!stencil(p, q.xs.data(), ax, ay, az)) continue;
            const double r = c/(ax.d + ay.d + az.d);
            for(int ii=std::max(0, ax.ic - 2); ii<=std::min(p->knox - 1, ax.ic + 2); ++ii)
                for(int jj=std::max(0, ay.ic - 2); jj<=std::min(p->knoy - 1, ay.ic + 2); ++jj)
                    for(int kk=std::max(0, az.ic - 2); kk<=std::min(p->knoz - 1, az.ic + 2); ++kk)
                    {
                        const double D = ax.c[ii - ax.ic + 2]*ay.c[jj - ay.ic + 2]*az.c[kk - az.ic + 2];
                        if(D > 0.0) e(ii,jj,kk) += r*D*std::sqrt(std::max(0.0, turb_->kinval(ii,jj,kk)));
                    }
        }

    LOOP
    if(e(i,j,k) > 1.0e-8)
    turb_->epsget(i,j,k,e(i,j,k));
}

void coral_strips::log(lexer *p)
{
    if(p->mpirank!=0 || p->count%p->X19!=0) return;
    for(int s=0; s<n_; ++s)
    {
        for(int i=0; i<strip_[s]->nodes(); ++i)
        {
            const coral::Vec3 x = strip_[s]->node(i);
            out_[s].position<<p->simtime<<" \t "<<x(0)<<" \t "<<x(1)<<" \t "<<x(2)<<"\n";
        }
        out_[s].position.flush();
        const coral::Vec3 &F = strip_[s]->force();
        out_[s].force<<p->simtime<<" \t "<<F(0)<<" \t "<<F(1)<<" \t "<<F(2)<<endl;
    }
}

void coral_strips::print(lexer *p)
{
    if(!((p->count%p->P20==0 && p->P30<0.0) || (p->simtime>printtime_ && p->P30>0.0) || p->count==0)) return;
    printtime_ += p->P30;
    const int num = printcount_++;
    if(p->mpirank!=0) return;

    char path[200];
    for(int s=0; s<n_; ++s)
    {
        const coral::strip &b = *strip_[s];
        std::snprintf(path, sizeof(path), "./REEF3D_CFD_Beam_STL/REEF3D-Beam-%i-%06i.stl", s, num);
        std::ofstream f(path);
        f<<"solid ascii\n";
        auto facet = [&](const coral::Vec3 &x, const coral::Vec3 &y, const coral::Vec3 &z)
        {
            const coral::Vec3 n = (y - x).cross(z - x).normalized();
            f<<" facet normal "<<n(0)<<" "<<n(1)<<" "<<n(2)<<"\n  outer loop\n";
            for(const coral::Vec3 *v : {&x, &y, &z})
                f<<"   vertex "<<(*v)(0)<<" "<<(*v)(1)<<" "<<(*v)(2)<<"\n";
            f<<"  endloop\n endfacet\n";
        };
        const double w = 0.5*b.spec().W;
        for(int i=0; i+1<b.nodes(); ++i)
        {
            const coral::Vec3 a = w*b.width_axis(i), c = w*b.width_axis(i+1), x = b.node(i), y = b.node(i+1);
            facet(x - a, y - c, y + c);
            facet(x - a, y + c, x + a);
        }
        f<<"endsolid\n";

        std::snprintf(path, sizeof(path), "./REEF3D_CFD_Beam_STL/REEF3D-Beam-Lagrange-%i-%06i.csv", s, num);
        std::ofstream g(path);
        g<<"X \t Y \t Z \t U \t V \t W\n";
        for(const auto &q : b.points())
            g<<q.x(0)<<","<<q.x(1)<<","<<q.x(2)<<","<<q.u(0)<<","<<q.u(1)<<","<<q.u(2)<<"\n";
    }
}
