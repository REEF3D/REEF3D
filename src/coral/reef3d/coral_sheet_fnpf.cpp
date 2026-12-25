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
#include"coral/reef3d/coral_sheet_fnpf.h"
#include"coral/io/coral_coupling.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_vtp.h"
#include"coral/hydro/coral_sheet_fluid.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include<mpi.h>
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<cstring>
#include<fstream>
#include<iostream>
#include<stdexcept>
#include<string>

coral_sheet_fnpf::coral_sheet_fnpf(lexer *p, fdm_fnpf *c, ghostcell *pgc, coral::coral_case &cs, coral::coupling &cp) : case_(cs), cp_(cp), w_(p)
{
    (void)c; (void)pgc;
    std::string no;
    if(p->A310!=3 && p->A310!=4) no = "a time integration other than A 310 3 or 4";
    else if(p->G1>0) no = "the mesh refinement (G 1)";
    else if(p->X10>0) no = "floating bodies (X 10)";
    else if(p->A380>0) no = "the ice (A 380)";
    if(!cs.fluid_bodies.empty() || !cs.fluid_members.empty())
        no = "fluid_body and fluid_member";
    if(!no.empty())
        throw std::runtime_error("fluid_sheet: not with " + no);
    // the flow under the shells: the fluid's density (also of the hydrostatic pressure), the depth of the still water, a 2D grid
    cs.sheet->set_flow(cs.m, p->W1, p->wd, p->j_dir==0);
}

// the shared areas of the facets and the cells of this rank (the facets clipped by the cells; 2D: their ranges in x)
void coral_sheet_fnpf::match(lexer *p, ghostcell *pgc)
{
    const auto X = cp_.sheet()->corners(case_.m);
    std::vector<double> now;
    for(const auto &f : X)
        for(const auto &x : f)
        {
            now.push_back(x(0));
            now.push_back(x(1));
        }
    if(now == xm_)
        return;
    xm_ = now;
    share_.clear();
    const double ox = case_.fluid_origin(0), oy = case_.fluid_origin(1);
    const double *xn = p->XN + p->marge, *yn = p->YN + p->marge;
    using V2 = Eigen::Vector2d;
    std::vector<V2> a, b;
    auto clip = [&](int d, double lim, bool below)      // keeps the side below (or above) of the line x_d = lim
    {
        b.clear();
        for(size_t q=0; q<a.size(); ++q)
        {
            const V2 &u = a[q], &v = a[(q+1)%a.size()];
            const double su = below ? lim - u(d) : u(d) - lim, sv = below ? lim - v(d) : v(d) - lim;
            if(su >= 0.0) b.push_back(u);
            if((su > 0.0 && sv < 0.0) || (su < 0.0 && sv > 0.0))
                b.push_back(u + su/(su - sv)*(v - u));
        }
        a.swap(b);
    };
    for(size_t f=0; f<X.size(); ++f)
    {
        double lo[2] = {1.0e300, 1.0e300}, hi[2] = {-1.0e300, -1.0e300};
        std::vector<V2> poly;
        for(const auto &x : X[f])
        {
            poly.push_back(V2(x(0) + ox, x(1) + oy));
            for(int d=0; d<2; ++d)
            {
                lo[d] = std::min(lo[d], poly.back()(d));
                hi[d] = std::max(hi[d], poly.back()(d));
            }
        }
        if(hi[0] <= xn[0] || lo[0] >= xn[p->knox])
            continue;
        const int i0 = std::max(0, int(std::upper_bound(xn, xn + p->knox + 1, lo[0]) - xn) - 1);
        int j0 = 0;
        if(p->j_dir)
        {
            if(hi[1] <= yn[0] || lo[1] >= yn[p->knoy])
                continue;
            j0 = std::max(0, int(std::upper_bound(yn, yn + p->knoy + 1, lo[1]) - yn) - 1);
        }
        for(i=i0; i<p->knox && xn[i]<hi[0]; ++i)
            for(j=j0; j<p->knoy && (!p->j_dir || yn[j]<hi[1]); ++j)
            {
                if(p->flagslice4[IJ]<=0)
                    continue;
                double A = 0.0, cell = 0.0;
                if(p->j_dir)
                {
                    a = poly;
                    clip(0, xn[i], false);
                    clip(0, xn[i+1], true);
                    clip(1, yn[j], false);
                    clip(1, yn[j+1], true);
                    for(size_t q=2; q<a.size(); ++q)
                        A += 0.5*((a[q-1] - a[0])(0)*(a[q] - a[0])(1) - (a[q-1] - a[0])(1)*(a[q] - a[0])(0));
                    A = std::fabs(A);
                    cell = (xn[i+1] - xn[i])*(yn[j+1] - yn[j]);
                }
                else
                {
                    A = std::min(hi[0], xn[i+1]) - std::max(lo[0], xn[i]);
                    cell = xn[i+1] - xn[i];
                }
                if(A > 1.0e-12*cell)
                    share_.push_back({IJ, int(f), A, A/cell});
            }
    }
    area_.setZero(X.size());
    for(const share &s : share_)
        area_(s.f) += s.A;
    MPI_Allreduce(MPI_IN_PLACE, area_.data(), int(area_.size()), MPI_DOUBLE, MPI_SUM, pgc->mpi_comm);
    // the pressure of a facet as its own cells carry it, relative to its own: 1 when it covers whole cells
    Eigen::VectorXd own = Eigen::VectorXd::Zero(X.size());
    for(const share &s : share_)
        own(s.f) += s.A*s.w;
    MPI_Allreduce(MPI_IN_PLACE, own.data(), int(own.size()), MPI_DOUBLE, MPI_SUM, pgc->mpi_comm);
    seen_ = own.cwiseQuotient(area_.cwiseMax(1.0e-300)).mean();
    SLICELOOP4
    w_(i,j) = 0.0;
    for(const share &s : share_)
        w_.V[s.ij] += s.w;
    pgc->gcsl_start4(p,w_,1);
    if(!(area_.minCoeff() > 0.0))
        throw std::runtime_error("fluid_sheet: a facet of the shells is outside of the fluid domain");
}

// the mean height of the water under the facets, in CORAL's frame
void coral_sheet_fnpf::heights(lexer *p, fdm_fnpf *c, ghostcell *pgc, Eigen::VectorXd &z)
{
    z.setZero(area_.size());
    for(const share &s : share_)
        z(s.f) += s.A*c->eta.V[s.ij];
    MPI_Allreduce(MPI_IN_PLACE, z.data(), int(z.size()), MPI_DOUBLE, MPI_SUM, pgc->mpi_comm);
    MPI_Bcast(z.data(), int(z.size()), MPI_DOUBLE, 0, pgc->mpi_comm);
    z = z.cwiseQuotient(area_).array() + p->wd - case_.fluid_origin(2);
}

void coral_sheet_fnpf::pressures(const Eigen::VectorXd &a, const Eigen::VectorXd &b)
{
    std::fill(lid_.begin(), lid_.end(), 0.0);
    std::fill(lidq_.begin(), lidq_.end(), 0.0);
    for(const share &s : share_)
    {
        lid_[s.ij] += s.w*a(s.f);
        lidq_[s.ij] += s.w*b(s.f);
    }
}

// the state of the fluid at t^n that a step reads and changes: kept, or put back
void coral_sheet_fnpf::save(lexer *p, fdm_fnpf *c, bool back)
{
    const size_t n2 = size_t(p->imax)*size_t(p->jmax), n3 = n2*size_t(p->kmax+2);
    const std::vector<std::pair<double*, size_t>> a = {{c->Fi, n3}, {c->eta.V, n2}, {c->Fifsf.V, n2}, {c->WL.V, n2}, {c->Fz.V, n2},
        {c->Fx.V, n2}, {c->Fy.V, n2}, {c->Ex.V, n2}, {c->Ey.V, n2}, {c->Exu.V, n2}, {c->Eyu.V, n2}, {c->Exx.V, n2}, {c->Eyy.V, n2}, {c->K.V, n2},
        {c->vb.V, n2}};
    keep_.resize(a.size());
    for(size_t q=0; q<a.size(); ++q)
    {
        if(a[q].first==nullptr)
            continue;
        if(back)
            std::copy(keep_[q].begin(), keep_[q].end(), a[q].first);
        else
            keep_[q].assign(a[q].first, a[q].first + a[q].second);
    }
    if(back)
    {
        std::copy(keepi_.begin(), keepi_.end(), c->breaking.V);
        std::copy(keepl_.begin(), keepl_.end(), c->breaklog.V);
    }
    else
    {
        keepi_.assign(c->breaking.V, c->breaking.V + n2);
        keepl_.assign(c->breaklog.V, c->breaklog.V + n2);
    }
}

bool coral_sheet_fnpf::ini(lexer *p, fdm_fnpf *c, ghostcell *pgc, bool restart)
{
    lid_.assign(size_t(p->imax)*size_t(p->jmax), 0.0);
    lidq_ = lid_;
    match(p, pgc);
    if(!restart)
        cp_.sheet_start();
    c->lidp = lid_.data();
    c->lidq = lidq_.data();
    c->lidw = &w_;
    vtp_next_ = p->simtime;
    const Eigen::VectorXd &pm = cp_.sheet()->pressure();
    // facets and cells
    double sum[2] = {0.0, 0.0};
    for(const share &s : share_)
    {
        sum[0] += s.A/s.w;
        sum[1] += 1.0;
    }
    MPI_Allreduce(MPI_IN_PLACE, sum, 2, MPI_DOUBLE, MPI_SUM, pgc->mpi_comm);
    const double r = area_.mean()*sum[1]/sum[0], side = p->j_dir ? std::sqrt(r) : r;
    const double cell = p->j_dir ? std::sqrt(sum[0]/sum[1]) : sum[0]/sum[1], draft = pm.maxCoeff()/(p->W1*std::fabs(p->W22));
    if(p->mpirank==0)
    {
        std::cout<<"CORAL: "<<cp_.sheet()->nfacet()<<" facets of shells on the free surface ("<<cp_.sheet()->label()<<"), mean pressure "
                 <<pm.dot(area_)/area_.sum()<<" Pa, within "<<case_.sheet_tol<<" of the deflection, at most "<<case_.sheet_passes<<" passes"<<std::endl;
        if(draft > 0.5*cell)
            std::cout<<"CORAL: WARNING the shells float "<<draft<<" m deep, more than half a cell of the fluid ("<<cell<<" m): the free surface has "
                     <<"to go down by that at their edges, the waves become inaccurate; fluid_sheet is for thin sheets (heavy or deep ones: X 10)"<<std::endl;
        if(side < 1.45)
            std::cout<<"CORAL: WARNING the facets of the shells are "<<side<<" cells of the fluid wide: 1.5 to 2 or more are needed, else "
                     <<"the water does not see alternating motions of facets that lie across the cells and the coupling may not converge"
                     <<(seen_ < 0.6 ? " (it will not here)" : " (when the shells drift)")<<std::endl;
    }
    if(restart)
    {
        pressures(pm, 0.0*pm);
        return false;
    }
    if(!case_.run.static_ini && p->mpirank==0)
        std::cout<<"CORAL: WARNING fluid_sheet without 'static' in coral.txt: the shells do not start in equilibrium"<<std::endl;
    // the free surface at the draft
    for(const share &s : share_)
        c->eta.V[s.ij] -= s.w*pm(s.f)/(p->W1*std::fabs(p->W22));
    Eigen::VectorXd z;
    heights(p, c, pgc, z);
    cp_.sheet_level(z);
    pressures(pm, 0.0*pm);
    vtp(p, p->simtime);
    return true;
}

void coral_sheet_fnpf::step(lexer *p, fdm_fnpf *c, ghostcell *pgc, const std::function<void()> &fluid)
{
    match(p, pgc);
    Eigen::VectorXd P1 = cp_.sheet_begin(p->simtime, p->simtime + p->dt), eta, a, b;
    save(p, c, false);
    bool ok = false, stalled = false;
    std::vector<double> dist;
    for(int k=0; k<case_.sheet_passes && !ok && !stalled; ++k)
    {
        if(k > 0)
            save(p, c, true);
        cp_.sheet()->profile(P1, a, b);
        pressures(a, b);
        fluid();
        heights(p, c, pgc, eta);
        ok = cp_.sheet_pass(P1, eta);
        // no progress of the best pass over three passes: what is left the fluid does not see
        dist.push_back(cp_.sheet_distance());
        stalled = k >= 5 && *std::min_element(dist.end()-3, dist.end()) > 0.5**std::min_element(dist.begin(), dist.end()-3);
    }
    cp_.sheet_accept();
    ++steps_;
    passes_ += cp_.sheet_passes();
    if(!ok)
        ++open_;
    if(p->mpirank==0 && (p->count%p->P12==0 || (!ok && open_<=20)))
    {
        std::cout<<"CORAL: shells on the water: "<<cp_.sheet_passes()<<" passes ("<<double(passes_)/double(steps_)<<" on average), distance "
                 <<cp_.sheet_distance()<<" m"<<(ok ? "" : stalled ? ", NOT within the tolerance (no more progress)" : ", NOT within the tolerance")<<std::endl;
    }
    vtp(p, p->simtime + p->dt);
}

void coral_sheet_fnpf::vtp(lexer *p, double t)
{
    if(p->mpirank!=0 || case_.run.vtp_dt < 0.0 || t < vtp_next_ - 1.0e-9*std::max(1.0, std::fabs(t)))
        return;
    char b[96];
    std::snprintf(b, sizeof(b), "./REEF3D_CORAL/coral_shell_%06d.vtp", vtp_n_);
    // in the frame of the fluid
    coral::write_vtp(case_.m, b, case_.fluid_origin);
    std::ofstream("./REEF3D_CORAL/coral_shell_times.txt", vtp_n_ ? std::ios::app : std::ios::trunc)<<vtp_n_<<" "<<t<<"\n";
    ++vtp_n_;
    while(vtp_next_ <= t + 1.0e-9*std::max(1.0, std::fabs(t)) && case_.run.vtp_dt > 0.0)
        vtp_next_ += case_.run.vtp_dt;
}
