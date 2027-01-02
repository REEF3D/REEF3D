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

#include"pic_f.h"
#include"reefckpt.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"ioflow.h"
#include<algorithm>
#include<cmath>
#include<mpi.h>

// The particles in the relaxation zones of the waves (B 98 2, B 99 1, 2; F 81 1, 2). There phi
// of the particles is relaxed towards that of the waves (ioflow::phi_relax, pic_f::phi_build),
// and the particles follow: each column of cells in a zone is stretched or compressed between its
// bottom and the surface, from the surface of the particles (the lowest zero of phi above the water)
// to the relaxed one,
//     z -> zb + (z - zb) (eta_relaxed - zb) / (eta_particles - zb),
// so the surface of the particles is the relaxed one at the next step and the relaxation adds up
// over the steps as for the level set. No particles are added or removed for it (the density of
// the particles in a column changes a little; pic_f::reseed keeps the water filled): adding them
// in the gaps of the zones and removing the surplus (the first two versions) pumped water into the
// tank at the edge of the zone of the wave generation, where the flow leaves it every half period.
// Only the 3 cells at the boundary of the wave generation are filled and emptied (pic_f::reservoir).
// The surface of a column is its lowest zero from the water to the air, and the stretch moves it by
// at most half a cell per step. The columns and their bottoms are those of the whole domain (one value
// per column, reduced over the ranks), so a split in z gives the same.

void pic_f::zone_surface(lexer *p, fdm *a, ghostcell *pgc, std::vector<double> &eta, const std::vector<double> &ref)
{
    const size_t nc = size_t(p->gknox)*p->gknoy;
    std::vector<double> dist(nc,1.0e30), loc(nc,1.0e30);

    // the zero of phi from the water to the air nearest to the reference height of the column (the
    // relaxed surface of the step before, at the start the still water level): the surface of the
    // water, not a drop above it or a gap in the particles below it. The highest zero (the first
    // version) took the spray of a steep wave for the surface and stretched the column up to it,
    // the lowest (the second) a gap in the particles and stretched it down.
    planes(p,[&](int i0, int i1)
    {
    for(int i=i0; i<i1; ++i)
    for(int j=0; j<p->knoy; ++j)
    {
        const size_t g = size_t(i+p->origin_i)*p->gknoy + (j+p->origin_j);

        for(int k=0; k<p->knoz; ++k)
        {
            const double f0 = a->phi(i,j,k);
            const double f1 = a->phi(i,j,k+1);

            if(f0>=0.0 && f1<0.0)
            {
            const double za = p->ZP[k+marge], zc = p->ZP[k+1+marge];
            const double z0 = za + f0/(f0-f1)*(zc-za);

                if(std::fabs(z0-ref[g])<dist[g])
                {
                dist[g] = std::fabs(z0-ref[g]);
                loc[g] = z0;
                }
            }
        }
    }
    });

    // over the ranks: the crossing of the smallest distance
    std::vector<double> dmin(nc,1.0e30);
    MPI_Allreduce(dist.data(),dmin.data(),int(nc),MPI_DOUBLE,MPI_MIN,pgc->mpi_comm);

    for(size_t g=0; g<nc; ++g)
    if(dist[g]>dmin[g])
    loc[g] = 1.0e30;

    eta.assign(nc,1.0e30);
    MPI_Allreduce(loc.data(),eta.data(),int(nc),MPI_DOUBLE,MPI_MIN,pgc->mpi_comm);

    // the bottoms of the columns: the lowest face of a fluid cell above the topography
    if(zbot.empty())
    {
        std::vector<double> zl(nc,1.0e30);

        for(int i=0; i<p->knox; ++i)
        for(int j=0; j<p->knoy; ++j)
        for(int k=0; k<p->knoz; ++k)
        if(p->flag4[(i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax + k-p->kmin]>0 && a->topo(i,j,k)>=0.0)
        {
        const size_t g = size_t(i+p->origin_i)*p->gknoy + (j+p->origin_j);
        zl[g] = std::min(zl[g], p->ZN[k+marge]);
        break;
        }

        zbot.assign(nc,1.0e30);
        MPI_Allreduce(zl.data(),zbot.data(),int(nc),MPI_DOUBLE,MPI_MIN,pgc->mpi_comm);
    }
}

void pic_f::zone_stretch(lexer *p, fdm *a)
{
    if(etap.empty() || etar.empty())
    return;

    // (the marks of the columns are made by the first call)
    inzone(p,p->XP[marge],p->YP[marge]);

    // on the device (N 60)
    if(dev_stretch(p,a))
    return;

    dev_host();

    each([&](size_t s, size_t e)
    {
    for(size_t n=s; n<e; ++n)
    {
        pic_data &q = P[n];

        if(!inzone(p,q.x,q.y))
        continue;

        const int ci = std::min(std::max(cell(p->XN,p->knox,q.x),0),p->knox-1);
        const int cj = p->j_dir==1 ? std::min(std::max(cell(p->YN,p->knoy,q.y),0),p->knoy-1) : 0;
        const size_t g = size_t(ci+p->origin_i)*p->gknoy + (cj+p->origin_j);

        const double ep = etap[g], zb = zbot[g];

        if(ep>1.0e29 || etar[g]>1.0e29 || zb>1.0e29 || ep-zb<=0.0 || etar[g]-zb<=0.0)
        continue;

        // a drop above the surface is not part of the column
        if(q.z>ep+p->DXM)
        continue;

        // at most half a cell per step
        const double er = std::max(ep-0.5*p->DXM, std::min(ep+0.5*p->DXM, etar[g]));

        const double zn = zb + (q.z-zb)*(er-zb)/(ep-zb);

        if(!blocked(p,a,q.x,q.y,zn) && zn<zglo_e)
        q.z = zn;
    }
    });
}

// The water of a flume that is closed at the other end does not change; the wave generation keeps it
// (iowave_balance.cpp). The water is that below the surface, which the flow keeps. The volume of the
// particles is not as good a measure: their density drifts by 10 to 20 % in the zone, where nothing holds
// it, and by up to 1 % outside (irregular waves, 60 s: 2 mm of 0.2 m).
// The first call: the water of the start.
//
// The water that has gone over a structure with dry ground behind it (overtopping of a dike into a basin) is not
// the flume's any more and does not come back. It does not count, and the wave generation replaces it, as the pumps
// of a laboratory do. It counted as surplus before: the zone lowered its level by it, and the freeboard grew from wave
// to wave.
void pic_f::water_balance(lexer *p, fdm *a, ghostcell *pgc, double patches)
{
    double v[2] = {0.0,0.0};

    if(water_start<0.0)
    water_crest(p,a,pgc);

    // the water of the cells, summed in their order
    std::vector<double> vw(size_t(p->knox)*p->knoy*p->knoz,0.0);

    planes(p,[&](int i0, int i1)
    {
    for(int i=i0; i<i1; ++i)
    if(i+p->origin_i<=crest_i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    if(p->flag4[IJK]>0)
    if((!intopo || a->topo(i,j,k)>=0.0) && (!insolid || a->solid(i,j,k)>=0.0))
    vw[lid(p,i,j,k)] = std::min(std::max(0.5+a->phi(i,j,k)/p->DZN[KP],0.0),1.0)*p->DXN[IP]*p->DYN[JP];
    });

    size_t nw = 0;
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    v[0] += vw[nw++]*p->DZN[KP];

    // the area of the surface at the start: the columns with water
    if(water_start<0.0)
    for(int ci=0; ci<p->knox; ++ci)
    for(int cj=0; cj<p->knoy; ++cj)
    for(int ck=0; ck<p->knoz; ++ck)
    if(a->phi(ci,cj,ck)>=0.0 && a->phi(ci,cj,ck+1)<0.0 && (!intopo || a->topo(ci,cj,ck)>=0.0) && (!insolid || a->solid(ci,cj,ck)>=0.0))
    {
    v[1] += p->DXN[ci+marge]*p->DYN[cj+marge];
    break;
    }

    double w[2];
    MPI_Allreduce(v,w,2,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    if(water_start<0.0)
    {
    water_start = w[0];
    area_start = w[1];
    }

    pflow->water_balance(p,pgc,w[0]-water_start,area_start);

    if(crest_x<1.0e29)
    water_over(p,pgc,patches);
}

// The water behind the crest, from the volumes of the particles (with G 1: patches, those of the refined levels). A
// particle keeps its volume, so this is the overtopping without the error of a surface in splash and thin layers.
double pic_f::water_behind(double x)
{
    double s = 0.0;

    // on the device (N 60): x is the edge of a column of cells
    if(!dev_held())
    return dev_behind(x);


    for(const auto &q : P)
    if(q.x>=x)
    s += q.vol;

    return s;
}

void pic_f::water_over(lexer *p, ghostcell *pgc, double patches)
{
    const double over = pgc->globalsum(water_behind(crest_x)+patches);

    if(p->mpirank!=0)
    return;

    if(!overout.is_open())
    {
    if(reefckpt_open(overout,"./REEF3D_CFD_PIC/REEF3D-CFD-PIC-Overtopping.dat",p->I45))
    overout<<"t [s] \t water behind the crest "<<(p->j_dir==0 ? "[m2]" : "[m3]")<<endl;
    overout.precision(9);
    }

    overout<<p->simtime<<" \t "<<over<<endl;
}

// The last column of the crest of a structure over which water leaves the flume: the first rise of the bed or a solid
// above the still water level behind which it falls again, by more than two cells, with no water anywhere behind it at the
// start. Without one the last column of the domain: all water counts (beach, submerged bar, water on both sides).
void pic_f::water_crest(lexer *p, fdm *a, ghostcell *pgc)
{
    const int nx = p->gknox;
    std::vector<double> loc(nx,1.0e30), bed(nx,1.0e30), wl(nx,0.0), water(nx,0.0);

    // the lowest way through over the width, and the water of the columns
    for(int ci=0; ci<p->knox; ++ci)
    for(int cj=0; cj<p->knoy; ++cj)
    {
        for(int ck=0; ck<p->knoz; ++ck)
        if((!intopo || a->topo(ci,cj,ck)>=0.0) && (!insolid || a->solid(ci,cj,ck)>=0.0))
        {
        loc[ci+p->origin_i] = std::min(loc[ci+p->origin_i], p->ZN[ck+marge]);
        break;
        }

        for(int ck=0; ck<p->knoz; ++ck)
        if((!intopo || a->topo(ci,cj,ck)>=0.0) && (!insolid || a->solid(ci,cj,ck)>=0.0) && a->phi(ci,cj,ck)>=0.0)
        wl[ci+p->origin_i] += 1.0;
    }

    MPI_Allreduce(loc.data(),bed.data(),nx,MPI_DOUBLE,MPI_MIN,pgc->mpi_comm);
    MPI_Allreduce(wl.data(),water.data(),nx,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    const double drop = 2.0*pgc->globalmax(p->DXM);

    crest_i = nx-1;
    int top = 0;

    for(int n=1; n<nx; ++n)
    {
        if(bed[n]>=bed[top])
        top = n;

        else if(bed[top]>p->phimean && bed[top]<1.0e29 && bed[n]<bed[top]-drop)
        {
        double behind = 0.0;
        for(int m=top+1; m<nx; ++m)
        behind += water[m];

        if(behind<0.5)
        crest_i = top;

        break;
        }
    }

    if(crest_i==nx-1)
    return;

    // its rear edge
    double xr = -1.0e30;
    for(int ci=0; ci<p->knox; ++ci)
    if(ci+p->origin_i==crest_i)
    xr = p->XN[ci+1+marge];

    crest_x = pgc->globalmax(xr);

    if(p->mpirank==0)
    cout<<"PIC: water that goes over the crest at x = "<<crest_x<<" m, z = "<<bed[crest_i]<<" m has left the flume (REEF3D-CFD-PIC-Overtopping.dat)"<<endl;
}
