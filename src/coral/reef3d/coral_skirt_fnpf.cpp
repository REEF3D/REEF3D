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
#include"coral/reef3d/coral_skirt_fnpf.h"
#include"coral/io/coral_input.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include<mpi.h>
#include<algorithm>
#include<cmath>
#include<stdexcept>
#include<string>

coral_skirt_fnpf::coral_skirt_fnpf(lexer *p, fdm_fnpf *c, coral::coral_case &cs) : case_(cs)
{
    for(const auto &l : cs.m.load_list)
        if(const auto *s = dynamic_cast<const coral::skirt_loss*>(l.get()))
            if(s->reaction)
                loads_.push_back(s);
    if(loads_.empty())
        return;
    if(p->G1>0 || p->A380>0)
        throw std::runtime_error(std::string("skirt_loss: 'reaction' not with ") + (p->G1>0 ? "the mesh refinement (G 1)" : "the ice (A 380)"));
    lid_.assign(size_t(p->imax)*size_t(p->jmax), 0.0);
    zero_ = lid_;
    c->lidp = lid_.data();
    c->lidq = zero_.data();
}

void coral_skirt_fnpf::step(lexer *p, ghostcell *pgc, double t)
{
    std::vector<coral::surface_band> b;
    for(const auto *s : loads_)
        s->surface(case_.m, t, b);
    std::fill(lid_.begin(), lid_.end(), 0.0);
    // the share of the cells each band covers, by n x n points in every cell (2D: n points along x)
    const int n = 6, ny = p->j_dir ? n : 1;
    const double *xn = p->XN + p->marge, *yn = p->YN + p->marge;
    struct part {int ij, b; double s;};
    std::vector<part> v;
    std::vector<double> A(b.size(), 0.0);
    for(size_t q=0; q<b.size(); ++q)
    {
        const coral::surface_band &r = b[q];
        const double x0 = r.c(0) + case_.fluid_origin(0), y0 = r.c(1) + case_.fluid_origin(1);
        const double rx = 0.5*(std::fabs(r.e(0))*r.L + std::fabs(r.n(0))*r.w), ry = 0.5*(std::fabs(r.e(1))*r.L + std::fabs(r.n(1))*r.w);
        for(i=0; i<p->knox; ++i)
        {
            if(xn[i+1] < x0 - rx || xn[i] > x0 + rx)
                continue;
            for(j=0; j<p->knoy; ++j)
            {
                if((p->j_dir && (yn[j+1] < y0 - ry || yn[j] > y0 + ry)) || p->flagslice4[IJ]<=0)
                    continue;
                int in = 0;
                for(int a=0; a<n; ++a)
                    for(int d=0; d<ny; ++d)
                    {
                        const double dx = xn[i] + (a + 0.5)/n*(xn[i+1] - xn[i]) - x0;
                        const double dy = p->j_dir ? yn[j] + (d + 0.5)/n*(yn[j+1] - yn[j]) - y0 : 0.0;
                        if((!p->j_dir || std::fabs(dx*r.e(0) + dy*r.e(1)) <= 0.5*r.L) && std::fabs(dx*r.n(0) + dy*r.n(1)) <= 0.5*r.w) ++in;
                    }
                if(in > 0)
                {
                    const double s = double(in)/(n*ny);
                    v.push_back({IJ, (int)q, s});
                    A[q] += s*(xn[i+1] - xn[i])*(p->j_dir ? yn[j+1] - yn[j] : r.L);
                }
            }
        }
    }
    if(!A.empty())
        MPI_Allreduce(MPI_IN_PLACE, A.data(), (int)A.size(), MPI_DOUBLE, MPI_SUM, pgc->mpi_comm);
    for(const part &q : v)
        lid_[q.ij] += q.s*b[q.b].p*b[q.b].L*b[q.b].w/A[q.b];
}
