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

// The lines of REEF3D::CORAL (cables, anchors, clump weights; rocks <name> fluid) on the particles.
// The particles near the lines go to every rank, as every rank has the same CORAL model; its line loads come back the same on every
// rank and each one takes those of its own particles. They act over one fluid step.

#include"dem_f.h"
#include"lexer.h"
#include"ghostcell.h"
#include<algorithm>

bool dem_f::line_setup(lexer *p, ghostcell *pgc, double reach)
{
    // with PIC (F 81) the level sets of STL stones are there already
    if(initialized && reach>linereach && p->mpirank==0)
    cout<<"DEM: note, F 81: the level sets of STL particles may end before a line of CORAL touches them, it needs "<<reach<<" m"<<endl;
    linereach = std::max(linereach,reach);
    setup(p,pgc);
    return true;
}

void dem_f::line_loads(const vector<dem_line_load> &L)
{
    lineload.clear();
    for(const auto &f : L)
    lineload[f.id] = f;
}

void dem_f::line_apply(dem_body &B, double dt) const
{
    B.Fe.setZero();
    B.Te.setZero();
    B.me = 0.0;
    B.Kre = 0.0;
    if(lineload.empty() || B.ghost || B.fixed || !B.active)
    return;
    auto it = lineload.find(B.id);
    if(it==lineload.end())
    return;

    const dem_line_load &f = it->second;
    B.Fe = dem_vec(f.F[0],f.F[1],f.F[2]);
    B.Te = dem_vec(f.T[0],f.T[1],f.T[2]);
    // the load answers the motion of the particle one step late: what its contact stiffness and damping weigh over
    // the step beyond half of the particle is added as inertia
    B.me = std::max(0.0,f.c*dt - 0.5*(B.m + B.madd));
    B.Kre = std::max(0.0,f.cr*dt - 0.5*B.Ib.minCoeff())/dt;
}

void dem_f::line_bodies(lexer *p, ghostcell *pgc, const vector<double> &box, vector<dem_body> &out)
{
    const int nv = 18;
    vector<double> loc;
    dem_writer w(loc);
    for(const auto &B : core.bodies)
    {
        if(B.ghost || (B.tier==1 && myrank!=0) || !B.active)
        continue;
        const double r = core.shapes[B.shape].rbound;
        bool near = box.empty();
        for(size_t k=0; k+6<=box.size() && !near; k+=6)
        {
            double d2 = 0.0;
            for(int a=0; a<3; ++a)
            {
                const double d = std::max({0.0,box[k+a]-B.x(a),B.x(a)-box[k+3+a]});
                d2 += d*d;
            }
            near = d2<r*r;
        }
        if(!near)
        continue;
        w.d(B.id); w.d(B.shape); w.d(B.mat); w.d(B.fixed?1:0); w.v(B.x); w.q(B.q); w.v(B.v); w.v(B.w); w.d(0.0);
    }

    int nloc = loc.size();
    vector<int> counts(nproc,0), displs(nproc,0);
    MPI_Allgather(&nloc,1,MPI_INT,counts.data(),1,MPI_INT,pgc->mpi_comm);
    int ntot = 0;
    for(int r=0; r<nproc; ++r)
    {
        displs[r] = ntot;
        ntot += counts[r];
    }
    vector<double> all(std::max(ntot,1));
    MPI_Allgatherv(loc.data(),nloc,MPI_DOUBLE,all.data(),counts.data(),displs.data(),MPI_DOUBLE,pgc->mpi_comm);

    out.clear();
    for(int pos=0; pos+nv<=ntot; pos+=nv)
    {
        dem_reader r(all,pos);
        dem_body B;
        B.id = r.i(); B.shape = r.i(); B.mat = r.i(); B.fixed = r.i()==1;
        B.x = r.v(); B.q = r.q(); B.v = r.v(); B.w = r.v();
        out.push_back(B);
    }
    std::sort(out.begin(),out.end(),[](const dem_body &a, const dem_body &b){return a.id<b.id;});
}
