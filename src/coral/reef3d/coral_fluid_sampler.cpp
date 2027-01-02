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

#include"coral/reef3d/coral_fluid_sampler.h"
#include"lexer.h"
#include"increment.h"
#include"ghostcell.h"
#include"fdm_fnpf.h"
#include"fdm2D.h"
#include"fdm_nhf.h"
#include"fdm.h"
#include"amr_grid_lookup.h"
#include<algorithm>
#include<limits>

namespace
{
    // the rank that samples (x, y): the one whose cell centres enclose it (the interpolation of ccipol4V/7V spans the
    // cell centres, with the ghost centre beyond the last one), at the outer walls out to the wall. Owned by the cells
    // (posc), a point in the half cell above a rank's lower edge fell below its first centre: the interpolation gave
    // nothing there (zero velocity within half a cell of the lower edge of every rank, x and y)
    bool own(lexer *p, double x, double y)
    {
        const int m = increment::marge;
        const double xlo = p->nb1 < 0 ? p->XN[m] : p->XP[m], xhi = p->nb4 < 0 ? p->XN[p->knox + m] : p->XP[p->knox + m];
        if(x < xlo || x > xhi || (x == xhi && p->nb4 >= 0))
            return false;
        if(p->j_dir == 0)
            return true;
        const double ylo = p->nb3 < 0 ? p->YN[m] : p->YP[m], yhi = p->nb2 < 0 ? p->YN[p->knoy + m] : p->YP[p->knoy + m];
        return !(y < ylo || y > yhi || (y == yhi && p->nb2 >= 0));
    }

    // grid(q, x, y, g, WL, bed): false if this rank does not sample point q, else the lexer and the surface of the grid
    // that it reads (and that vel, brk and pot then read); pot(x, y, z, phi): the potential at the point, false for a
    // fluid without one
    template<class G, class F, class B, class P>
    void sample_points(const std::vector<double> &xyz, std::vector<double> &out, G grid, F vel, B brk, P pot)
    {
        const int nv = coral_fluid_sampler::nval;
        const int n = (int)xyz.size()/3;
        out.assign(nv*n, 0.0);
        for(int q=0; q<n; ++q)
        {
            const double x = xyz[3*q], y = xyz[3*q+1], z = xyz[3*q+2];
            lexer *p = nullptr;
            slice *WL = nullptr, *bed = nullptr;
            if(!grid(q, x, y, p, WL, bed))
                continue;
            const double wl = p->ccslipol4(*WL, x, y), zb = p->ccslipol4(*bed, x, y);
            const double zs = zb + wl;
            double u = 0.0, v = 0.0, w = 0.0, phi = 0.0;
            bool hp = false;
            if(z >= zb && wl > 0.0)
            {
                // above the surface: the value just below it; the interpolation of the sigma grid may give
                // nothing in its top cell (0): then 1 % and 3 % of the depth lower
                const double zc = std::min(z, zb + wl*(1.0 - 1.0e-6));
                vel(x, y, zc, u, v, w);
                for(double f : {0.01, 0.03})
                    if(u == 0.0 && v == 0.0 && w == 0.0 && zc > zb + wl*(1.0 - f))
                        vel(x, y, zb + wl*(1.0 - f), u, v, w);
                // the potential at the same height; where the interpolation gives nothing in the top cell, lower
                hp = pot(x, y, zc, phi);
                for(double f : {0.01, 0.03})
                    if(hp && phi == 0.0 && zc > zb + wl*(1.0 - f))
                        pot(x, y, zb + wl*(1.0 - f), phi);
            }
            out[nv*q] = u;
            out[nv*q+1] = v;
            out[nv*q+2] = w;
            out[nv*q+3] = zs;
            out[nv*q+4] = 1.0;
            out[nv*q+5] = zb;
            out[nv*q+6] = brk(x, y) ? 1.0 : 0.0;
            out[nv*q+7] = phi;
            out[nv*q+8] = hp ? 1.0 : 0.0;
        }
    }
}

int coral_sample_fluid(coral_fluid_sampler &sampler, ghostcell *pgc, const std::vector<Eigen::Vector3d> &pts, coral_fluid_sample &s)
{
    const int n = (int)pts.size(), nv = coral_fluid_sampler::nval;
    std::vector<double> xyz(3*n), loc, sum(nv*n, 0.0);
    for(int q=0; q<n; ++q)
        for(int d=0; d<3; ++d)
            xyz[3*q+d] = pts[q](d);
    sampler.sample(xyz, loc);
    MPI_Allreduce(loc.data(), sum.data(), nv*n, MPI_DOUBLE, MPI_SUM, pgc->mpi_comm);
    // bit for bit the same on all ranks
    MPI_Bcast(sum.data(), nv*n, MPI_DOUBLE, 0, pgc->mpi_comm);
    s.u.assign(n, Eigen::Vector3d::Zero());
    s.eta.assign(n, 0.0);
    s.phi.assign(n, 0.0);
    s.bed.assign(n, std::numeric_limits<double>::quiet_NaN());
    s.in.assign(n, 0);
    bool has_phi = false;
    int nin = 0;
    for(int q=0; q<n; ++q)
    {
        const double c = sum[nv*q+4];
        if(c <= 0.5)
            continue;
        s.u[q] = Eigen::Vector3d(sum[nv*q], sum[nv*q+1], sum[nv*q+2])/c;
        s.eta[q] = sum[nv*q+3]/c;
        s.in[q] = sum[nv*q+6]/c > 0.5 ? 2 : 1;
        s.bed[q] = sum[nv*q+5]/c;
        s.phi[q] = sum[nv*q+7]/c;
        has_phi = has_phi || sum[nv*q+8]/c > 0.5;
        ++nin;
    }
    if(!has_phi)
        s.phi.clear();
    return nin;
}

void coral_sampler_fnpf::sample(const std::vector<double> &xyz, std::vector<double> &out)
{
    // FNPF on a device (N 60): the state around the points from the device first
    if(c_->points_fill)
        c_->points_fill(p_, pgc_, xyz);

    // the sigma heights of the ghost columns at the present free surface (as fnpf_6DOF for the hull loads)
    if(p_->ZSN != nullptr)
        pgc_->gcparax7(p_, p_->ZSN, 7);

    // mesh refinement: the grid of each point and the rank that samples it (collective)
    const int n = (int)xyz.size()/3;
    amr_points ap;
    if(amr_ != nullptr)
    {
        std::vector<double> xs(n), ys(n);
        std::vector<int> flag(n);
        for(int q=0; q<n; ++q)
        {
            xs[q] = xyz[3*q];
            ys[q] = xyz[3*q+1];
            flag[q] = own(p_, xs[q], ys[q]) ? 1 : 0;
        }
        ap.find(amr_, p_, n, xs.data(), ys.data(), flag.data());
    }

    lexer *p = p_;
    fdm_fnpf *c = c_;
    sample_points(xyz, out, [&](int q, double x, double y, lexer *&g, slice *&WL, slice *&bed)
    {
        p = p_;
        c = c_;
        if(amr_ == nullptr ? !own(p_, x, y) : ap.mine[q] == 0)
            return false;
        if(amr_ != nullptr && ap.f[q] != nullptr)
        {
            p = ap.q[q];
            c = static_cast<fdm_fnpf*>(ap.f[q]);
        }
        g = p;
        WL = &c->WL;
        bed = &c->bed;
        return true;
    },
    [&](double x, double y, double z, double &u, double &v, double &w)
    {
        u = p->ccipol7V(c->U, c->WL, c->bed, x, y, z);
        v = p->ccipol7V(c->V, c->WL, c->bed, x, y, z);
        w = p->ccipol7V(c->W, c->WL, c->bed, x, y, z);
    },
    [&](double x, double y)
    {
        const int i = p->posc_i(x), j = p->j_dir == 0 ? 0 : p->posc_j(y);
        return c->breaking(i,j) >= 1;
    },
    [&](double x, double y, double z, double &phi)
    {
        phi = p->ccipol7V(c->Fi, c->WL, c->bed, x, y, z);
        return true;
    });
}

void coral_sampler_nhflow::sample(const std::vector<double> &xyz, std::vector<double> &out)
{
    if(fill_)
        fill_(xyz);

    lexer *p = p_;
    fdm_nhf *d = d_;
    sample_points(xyz, out, [&](int, double x, double y, lexer *&g, slice *&WL, slice *&bed)
    {
        g = p;
        WL = &d->WL;
        bed = &d->bed;
        return own(p, x, y);
    },
    [&](double x, double y, double z, double &u, double &v, double &w)
    {
        u = p->ccipol4V(d->U, d->WL, d->bed, x, y, z);
        v = p->ccipol4V(d->V, d->WL, d->bed, x, y, z);
        w = p->ccipol4V(d->W, d->WL, d->bed, x, y, z);
    },
    [](double, double) {return false;},
    [](double, double, double, double&) {return false;});
}

void coral_sampler_cfd::sample(const std::vector<double> &xyz, std::vector<double> &out)
{
    lexer *p = p_;
    fdm *a = a_;
    const int m = increment::marge;
    const int n = (int)xyz.size()/3, nz = p->knoz;
    const bool surface = p->F30 > 0 || p->F40 > 0 || p->F80 > 0;
    out.assign(nval*n, 0.0);

    // the ends of the domain
    double ends[2] = {p->nb5 < 0 ? -p->ZN[m] : -1.0e30, p->nb6 < 0 ? p->ZN[nz + m] : -1.0e30};
    MPI_Allreduce(MPI_IN_PLACE, ends, 2, MPI_DOUBLE, MPI_MAX, pgc_->mpi_comm);
    const double bottom = -ends[0], top = ends[1];

    // the free surface over the points
    std::vector<double> zs(n, surface ? -1.0e30 : top);
    std::vector<char> column(n, 0);
    for(int q=0; q<n; ++q)
    {
        const double x = xyz[3*q], y = p->j_dir == 1 ? xyz[3*q+1] : p->YP[m];
        if(!own(p, x, y))
            continue;
        column[q] = 1;
        if(!surface)
            continue;
        double above = p->ccipol4a(a->phi, x, y, p->ZP[nz - 1 + m]);
        if(p->nb6 < 0 && above > 0.0)
        {
            zs[q] = p->ZN[nz + m];
            continue;
        }
        // from the first centre of the rank above (its own cell, in the halo) downwards
        double z1 = p->ZP[nz - 1 + m];
        if(p->nb6 >= 0)
        {
            z1 = p->ZP[nz + m];
            above = p->ccipol4a(a->phi, x, y, z1);
        }
        for(int k = p->nb6 >= 0 ? nz - 1 : nz - 2; k>=0; --k)
        {
            const double z0 = p->ZP[k + m], below = p->ccipol4a(a->phi, x, y, z0);
            if(above <= 0.0 && below > 0.0)
            {
                zs[q] = z0 + (z1 - z0)*below/(below - above);
                break;
            }
            above = below;
            z1 = z0;
        }
    }
    if(surface && n > 0)
        MPI_Allreduce(MPI_IN_PLACE, zs.data(), n, MPI_DOUBLE, MPI_MAX, pgc_->mpi_comm);

    const double zlo = p->nb5 < 0 ? p->ZN[m] : p->ZP[m], zhi = p->nb6 < 0 ? p->ZN[nz + m] : p->ZP[nz + m];
    for(int q=0; q<n; ++q)
    {
        if(!column[q])
            continue;
        const double x = xyz[3*q], y = p->j_dir == 1 ? xyz[3*q+1] : p->YP[m];
        double zb = bottom;
        if(p->toporead > 0 || p->S10 > 0)
            zb = p->ccslipol4(a->bed, x, y);
        const double s = std::max(zs[q], zb);
        // the water half a cell below the surface for all points above that height
        const int kk = std::clamp(p->posc_k(std::clamp(s, zlo, zhi)), 0, nz - 1);
        const double z = std::max(std::min(xyz[3*q+2], s - 0.5*p->DZN[kk + m]), bottom);
        if(z < zlo || z > zhi || (z == zhi && p->nb6 >= 0))
            continue;
        double *o = &out[nval*q];
        if(xyz[3*q+2] >= zb && s > zb)
        {
            o[0] = p->ccipol1_a(a->u, x, y, z);
            o[1] = p->j_dir == 1 ? p->ccipol2_a(a->v, x, y, z) : 0.0;
            o[2] = p->ccipol3_a(a->w, x, y, z);
        }
        o[3] = s;
        o[4] = 1.0;
        o[5] = zb;
    }
}

void coral_sampler_sflow::sample(const std::vector<double> &xyz, std::vector<double> &out)
{
    if(fill_)
        fill_(xyz);

    // the points of this rank's grid; with mesh refinement or several blocks the finest grid of each (collective)
    const int n = (int)xyz.size()/3;
    std::vector<int> flag(n);
    for(int q=0; q<n; ++q)
    {
        const double x = xyz[3*q], y = xyz[3*q+1];
        if(p_->geo_curv==1 && p_->geo_mb==0)
        {
            int a = 0, c = 0;
            flag[q] = p_->geo_cell(x, y, a, c) ? 1 : 0;
        }
        else
            flag[q] = own(p_, x, y) ? 1 : 0;
    }
    amr_points ap;
    if(amr_ != nullptr)
    {
        std::vector<double> xs(n), ys(n);
        for(int q=0; q<n; ++q)
        {
            xs[q] = xyz[3*q];
            ys[q] = xyz[3*q+1];
        }
        ap.find(amr_, p_, n, xs.data(), ys.data(), flag.data());
    }

    lexer *p = p_;
    fdm2D *b = b_;
    sample_points(xyz, out, [&](int q, double, double, lexer *&g, slice *&WL, slice *&bed)
    {
        p = p_;
        b = b_;
        if(amr_ == nullptr ? flag[q] == 0 : ap.mine[q] == 0)
            return false;
        if(amr_ != nullptr && ap.f[q] != nullptr)
        {
            p = ap.q[q];
            b = static_cast<fdm2D*>(ap.f[q]);
        }
        g = p;
        WL = &b->WL;
        bed = &b->bed;
        return true;
    },
    [&](double x, double y, double, double &u, double &v, double &w)
    {
        u = p->ccslipol4(b->U, x, y);
        v = p->ccslipol4(b->V, x, y);
        w = 0.0;
    },
    [](double, double) {return false;},
    [](double, double, double, double&) {return false;});
}
