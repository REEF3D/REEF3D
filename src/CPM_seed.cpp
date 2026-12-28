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
Authors: Alexander Hanke, Hans Bihs
--------------------------------------------------------------------*/

#include"CPM.h"
#include"reef3d_mpmd.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"sediment_fdm.h"
#include<mpi.h>
#include<vector>
#include<set>

// seed parcels in the cells below the initial bed (topo<0) and in the boxes Q 110 (suspension)
// Q 29 1: regular lattice, 2: lattice with jitter, 3: random
// the parcel factor is set such that the seeded bed has the solid fraction 1-S 24
// The bed is the same on any decomposition: the random numbers of the jitter (rand) and the sequence of the grain
// sizes of a mixture (seed_diameter) are taken at the place the parcel has in a run on one subdomain, where the seed
// cells are filled in the order i, j, k of the whole grid. Each subdomain knows the number of parcels of the seed
// cells before each of its own (seed_order) and skips the random numbers of the others. On one subdomain nothing is
// skipped: the same bed as before. Before, each subdomain began its own sequences: the jitter of the parcels and the
// grain sizes of a subdomain depended on the decomposition, and with them the result (sand ridge of 12 mm on 1 and
// 2 ranks, 51 runs each: mean bed level up to 2.3 mm apart, 7 of 20 columns beyond 2 standard errors; with the same
// bed 1 of 20, validation 82)
void CPM::seed_particles(lexer *p, fdm *a, ghostcell *pgc, sediment_fdm *s)
{
    const int irand(100000);
    const double drand(100000.0);
    
    epsi = p->psi;
    
    // hotstart: the parcels come from the state file
    if(restored==1)
    return;
    
    int dim = p->j_dir==1 ? 3 : 2;
    int ppd = MAX(1, int(pow(double(MAX(p->Q24,1)), 1.0/double(dim)) + 0.5));
    int ppdy = p->j_dir==1 ? ppd : 1;
    int nppc = p->Q29==3 ? MAX(p->Q24,1) : ppd*ppd*ppdy;
    
    if(p->mpirank==0)
    {
        if(p->Q24<1)
        cout<<"CPM warning: Q 24 (parcels per cell) not set, using 1"<<endl;
        
        if(p->Q29!=3 && nppc!=p->Q24)
        cout<<"CPM: lattice seeding with "<<ppd<<" parcels per direction, "<<nppc<<" parcels per cell (Q 24 "<<p->Q24<<")"<<endl;
    }
    
    // cells to seed: below the initial bed or with the centre in a box Q 110
    auto seedcell = [&]()
    {
        // not inside solid bodies (their parcels are removed below; they must not count for the parcel volume)
        if(p->solidread>0 && a->solid(i,j,k)<0.0)
        return false;
        
        if(a->topo(i,j,k)<=0.0)
        return true;
        
        // a cell with its centre above the bed and its lower part below it: seeded as well, the parcels above the
        // bed are removed below. Such a cell was left empty, and a bed level in the lower half of a cell began at
        // the face below it (bed at 0.48 cells above a face: 0.48 cells of sand missing; a sloping bed began as
        // steps of up to half a cell). The bed level in the cell from the bottom face: its corners and its centre
        // (a bed level on the face itself is no part of the cell)
        {
            const double zb = p->ZN[KP];
            const double x0 = p->XN[IP], x1 = p->XN[IP1], y0 = p->YN[JP], y1 = p->YN[JP1];
            const double tol = -1.0e-6*p->DZN[KP];
            
            if(k>0 || p->nb5>=0)
            {
                if(p->ccipol4_b(a->topo,p->XP[IP],p->YP[JP],zb) < tol)
                return true;
                
                if(p->j_dir==0)
                {
                    if(p->ccipol4_b(a->topo,x0,p->YP[JP],zb) < tol || p->ccipol4_b(a->topo,x1,p->YP[JP],zb) < tol)
                    return true;
                }
                
                else if(p->ccipol4_b(a->topo,x0,y0,zb) < tol || p->ccipol4_b(a->topo,x1,y0,zb) < tol
                     || p->ccipol4_b(a->topo,x0,y1,zb) < tol || p->ccipol4_b(a->topo,x1,y1,zb) < tol)
                return true;
            }
        }
        
        for(int qn=0;qn<p->Q110;++qn)
        if(p->XP[IP]>=p->Q110_xs[qn] && p->XP[IP]<p->Q110_xe[qn]
        && (p->j_dir==0 || (p->YP[JP]>=p->Q110_ys[qn] && p->YP[JP]<p->Q110_ye[qn]))
        && p->ZP[KP]>=p->Q110_zs[qn] && p->ZP[KP]<p->Q110_ze[qn])
        return true;
        
        return false;
    };
    
    // non-uniform grids: all parcels have the same volume, so a cell gets parcels in proportion to its
    // size; Q 24 holds for the smallest seeded cell, larger cells get ppd*dx/dx_min parcels per
    // direction (rounded; stretched grids should use cell sizes that are multiples of the smallest)
    double dxr=1.0e20, dyr=1.0e20, dzr=1.0e20;
    
    BASELOOP
    if(seedcell())
    {
        dxr = MIN(dxr, p->DXN[IP]);
        dyr = MIN(dyr, p->DYN[JP]);
        dzr = MIN(dzr, p->DZN[KP]);
    }
    
    dxr = pgc->globalmin(dxr);
    dyr = pgc->globalmin(dyr);
    dzr = pgc->globalmin(dzr);
    
    auto npx = [&](){return MAX(1, int(double(ppd)*p->DXN[IP]/dxr + 0.5));};
    auto npy = [&](){return p->j_dir==1 ? MAX(1, int(double(ppdy)*p->DYN[JP]/dyr + 0.5)) : 1;};
    auto npz = [&](){return MAX(1, int(double(ppd)*p->DZN[KP]/dzr + 0.5));};
    auto npc = [&](){return p->Q29==3 ? MAX(1, int(double(nppc)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]/(dxr*(p->j_dir==1?dyr:p->DYN[JP])*dzr) + 0.5)) : npx()*npy()*npz();};
    
    // number of parcels, bed volume, largest deviation of the packing from uniform
    int count=0, npar=0;
    double volsum=0.0, dev=0.0;
    
    BASELOOP
    if(seedcell())
    {
        ++count;
        npar += npc();
        volsum += p->DXN[IP]*p->DYN[JP]*p->DZN[KP];
        dev = MAX(dev, fabs(double(npc())*dxr*(p->j_dir==1?dyr:p->DYN[JP])*dzr/(double(nppc)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]) - 1.0));
    }
    
    double cellsum = double(pgc->globalsum(count));
    double parsum = double(pgc->globalsum(npar));
    volsum = pgc->globalsum(volsum);
    dev = pgc->globalmax(dev);
    
    if(cellsum>0.0)
    P.ParcelFactor = (p->Q45>0.0 ? p->Q45 : 1.0-p->S24)*volsum/(parsum*Vp);
    
    if(p->mpirank==0)
    {
    if(cellsum<=0.0)
    cout<<"CPM warning: no cell holds sediment, the run has no parcels (is the bed level above the first cell centre?)"<<endl;
    
    cout<<"CPM ParcelFactor: "<<P.ParcelFactor<<" particles per parcel, parcels per cell: "<<nppc<<endl;
    
    if(dev>0.02)
    cout<<"CPM warning: non-uniform grid, the packing of the seeded cells deviates by up to "<<int(100.0*dev+0.5)<<"% (cell sizes not multiples of the smallest)"<<endl;
    }

    P.resize(p,int(double(npar+100*nppc)*MAX(p->Q25,1.0)));
    
    // the number of parcels of the seed cells before the first seed cell of each column of this subdomain, in the
    // order i, j, k of the whole grid
    std::vector<long long> ord(size_t(p->knox)*p->knoy, 0);
    {
        std::vector<int> cnt(size_t(p->knox)*p->knoy, 0);
        
        BASELOOP
        if(seedcell())
        cnt[size_t(i)*p->knoy + j] += npc();
        
        seed_order(p,cnt,ord);
    }
    
    // random numbers per parcel (Q 29 2, 3), and those drawn by this subdomain so far
    const long long nrand = p->j_dir==1 ? 3 : 2;
    long long drawn = 0;
    
    auto draw_from = [&](long long first)
    {
        while(drawn<first)
        {
            rand();
            ++drawn;
        }
    };
    
    auto draw = [&]()
    {
        ++drawn;
        return double(rand() % irand)/drand;
    };
    
    double xs,ys,zs;
    
    BASELOOP
    if(seedcell())
    {
        // the place of the next parcel in the order of one subdomain
        long long &place = ord[size_t(i)*p->knoy + j];
        
        if(p->Q29==1 || p->Q29==2)
        {
            const int nx=npx(), ny=npy(), nz=npz();
            
            for(int ii = 0; ii < nx; ++ii)
            for(int jj = 0; jj < ny; ++jj)
            for(int kk = 0; kk < nz; ++kk)
            {
                xs = p->XN[IP] + (double(ii)+0.5)*p->DXN[IP]/double(nx);
                ys = p->j_dir==1 ? p->YN[JP] + (double(jj)+0.5)*p->DYN[JP]/double(ny) : p->YP[JP];
                zs = p->ZN[KP] + (double(kk)+0.5)*p->DZN[KP]/double(nz);
                
                const long long pl = place++;
                
                if(p->Q29==2)
                {
                    draw_from(pl*nrand);
                    
                    xs += 0.5*(draw()-0.5)*p->DXN[IP]/double(nx);
                    zs += 0.5*(draw()-0.5)*p->DZN[KP]/double(nz);
                    
                    if(p->j_dir==1)
                    ys += 0.5*(draw()-0.5)*p->DYN[JP]/double(ny);
                }
                
                if(P.index_empty<=0)
                break;
                
                --P.index_empty;
                n=P.Empty[P.index_empty];
                
                P.X[n] = xs;
                P.Y[n] = ys;
                P.Z[n] = zs;
                P.U[n] = P.V[n] = P.W[n] = 0.0;

                P.D[n] = seed_diameter(p,-p->ccipol4_b(a->topo,xs,ys,zs),pl);
                P.RO[n] = p->S22;

                P.Flag[n] = ACTIVE;
                P.Hop[n] = 0.0;
                P.Wt[n] = 1.0;
            }
        }
        
        if(p->Q29==3)
        for(int qn=0;qn<npc();++qn)
        {
            const long long pl = place++;
            
            if(P.index_empty<=0)
            break;
            
            --P.index_empty;
            n=P.Empty[P.index_empty];
            
            draw_from(pl*nrand);
            
            P.X[n] = p->XN[IP] + p->DXN[IP]*draw();
            P.Y[n] = p->j_dir==1 ? p->YN[JP] + p->DYN[JP]*draw() : p->YP[JP];
            P.Z[n] = p->ZN[KP] + p->DZN[KP]*draw();
            P.U[n] = P.V[n] = P.W[n] = 0.0;

            P.D[n] = seed_diameter(p,-p->ccipol4_b(a->topo,P.X[n],P.Y[n],P.Z[n]),pl);
            P.RO[n] = p->S22;

            P.Flag[n] = ACTIVE;
            P.Hop[n] = 0.0;
            P.Wt[n] = 1.0;
        }
    }
    
    // remove above bed and inside solids
    for(n=0;n<P.index;++n)
    if(P.Flag[n]>=ACTIVE)
    {
        double topoval  = p->ccipol4_b(a->topo,P.X[n],P.Y[n],P.Z[n]);
        
        // next to a periodic side the stencil of ccipol4_b reaches into the ghost cells, and the interpolated topo
        // of the top grains of the first and last columns came out above the bed (jump channel: +0.23 mm instead
        // of -0.40 mm): they were removed, the bed level of the column was 1/9 cell too low and the bed shear
        // stress there 11 % too low. There the topo of the parcel's own column, linear between its cell centres
        int ip = p->posf_i(P.X[n]);
        int jp = p->posf_j(P.Y[n]);
        
        if((perx==1 && (ip+p->origin_i<0 || ip+p->origin_i>=p->gknox-1))
        || (pery==1 && p->j_dir==1 && (jp+p->origin_j<0 || jp+p->origin_j>=p->gknoy-1)))
        {
            int ic = p->posc_i(P.X[n]);
            int jc = p->j_dir==1 ? p->posc_j(P.Y[n]) : 0;
            int k0 = MAX(0, MIN(p->knoz-2, p->posf_k(P.Z[n])));
            double wz = (P.Z[n] - p->ZP[k0+marge])/(p->ZP[k0+1+marge] - p->ZP[k0+marge]);
            
            topoval = (1.0-wz)*a->topo(ic,jc,k0) + wz*a->topo(ic,jc,k0+1);
        }
        double solidval = p->ccipol4_b(a->solid,P.X[n],P.Y[n],P.Z[n]);

        bool box=false;
        
        for(int qn=0;qn<p->Q110;++qn)
        if(P.X[n]>=p->Q110_xs[qn] && P.X[n]<p->Q110_xe[qn]
        && (p->j_dir==0 || (P.Y[n]>=p->Q110_ys[qn] && P.Y[n]<p->Q110_ye[qn]))
        && P.Z[n]>=p->Q110_zs[qn] && P.Z[n]<p->Q110_ze[qn])
        box=true;

        if((topoval>0.0 && !box) || solidval<0.0)
        P.remove(n);
    }
    
    for(n=0;n<P.index;++n)
    {
        P.XRK1[n] = P.X[n];
        P.YRK1[n] = P.Y[n];
        P.ZRK1[n] = P.Z[n];
        P.URK1[n] = P.VRK1[n] = P.WRK1[n] = 0.0;
    }
    
    wallbc(p,pgc,s);
    
    // all parcels fixed (Q 44 1)
    if(p->Q44==1)
    for(n=0;n<P.index;++n)
    if(P.Flag[n]==ACTIVE)
    P.Flag[n]=BEDBC;
}

// cnt: the parcels to seed in each column (i,j) of this subdomain. ord: for each of these columns the number of
// parcels in all seed cells that come before its first cell in the order i, j, k of the whole grid: the columns
// before it (all subdomains) and the cells below it in its own column (a decomposition in z)
void CPM::seed_order(lexer *p, const std::vector<int> &cnt, std::vector<long long> &ord)
{
    const size_t ny = size_t(p->knoy);
    
    if(p->mpi_size<=1)
    {
        long long sum = 0;
        
        for(size_t c=0;c<cnt.size();++c)
        {
            ord[c] = sum;
            sum += cnt[c];
        }
        
        return;
    }
    
    // the subdomains above each other in a column begin at different cells k: one layer of counts per first cell
    int np = 1;
    MPI_Comm_size(reef3d_comm(),&np);
    
    std::vector<int> ok(np,0);
    int myk = p->origin_k;
    MPI_Allgather(&myk,1,MPI_INT,ok.data(),1,MPI_INT,reef3d_comm());
    
    const std::set<int> kset(ok.begin(),ok.end());
    const std::vector<int> ks(kset.begin(),kset.end());
    
    int layer = 0;
    while(ks[layer]!=p->origin_k)
    ++layer;
    
    const size_t gny = size_t(p->gknoy);
    const size_t ncol = size_t(p->gknox)*gny;
    std::vector<int> mine(ncol*ks.size(),0), all(ncol*ks.size(),0);
    
    for(int ii=0;ii<p->knox;++ii)
    for(int jj=0;jj<p->knoy;++jj)
    mine[size_t(layer)*ncol + size_t(p->origin_i+ii)*gny + size_t(p->origin_j+jj)] = cnt[size_t(ii)*ny + jj];
    
    MPI_Allreduce(mine.data(),all.data(),int(mine.size()),MPI_INT,MPI_SUM,reef3d_comm());
    
    // the columns of the whole grid in the order i, j
    std::vector<long long> before(ncol,0);
    long long sum = 0;
    
    for(size_t c=0;c<ncol;++c)
    {
        before[c] = sum;
        
        for(size_t q=0;q<ks.size();++q)
        sum += all[q*ncol + c];
    }
    
    for(int ii=0;ii<p->knox;++ii)
    for(int jj=0;jj<p->knoy;++jj)
    {
        const size_t c = size_t(p->origin_i+ii)*gny + size_t(p->origin_j+jj);
        long long below = 0;
        
        for(int q=0;q<layer;++q)
        below += all[size_t(q)*ncol + c];
        
        ord[size_t(ii)*ny + jj] = before[c] + below;
    }
}

void CPM::ini_fields(lexer *p, fdm *a, ghostcell *pgc, sediment_fdm *s)
{
    grid_update(p,a,pgc,s,P.X,P.Y,P.Z,P.U,P.V,P.W);
    count_particles(p,a,pgc,s);
    
    // bed seen by the parcels with the bedload layer (Q 58)
    if(p->Q58>0 && p->S10==1 && zsplit==0)
    topo_iso(p,a,pgc,Tiso);
}

// parcel diameter: S 20, or for a mixture (S 51 d fa fs) a fraction drawn with the volume
// fractions of the bed: fa in the surface layer L_a (depth below the initial bed up to L_a, and
// the seed boxes Q 110), fs below it (fa where no fs is given); all parcels have the same volume,
// so the number of parcels of a fraction follows its volume fraction. A golden ratio sequence
// gives an even mixture. place: the place of the parcel in the seeding of one subdomain (seed_particles), which
// sets the place in the sequence on any decomposition
double CPM::seed_diameter(lexer *p, double depth, long long place)
{
    if(mx_nf<=0)
    return p->S20;
    
    const double *fr = p->S51_fa;
    double sum=0.0;
    
    if(depth>mx_La)
    {
        for(int q=0;q<p->S51;++q)
        sum += MAX(p->S51_fs[q],0.0);
        
        if(sum>0.0)
        fr = p->S51_fs;
    }
    
    if(fr==p->S51_fa)
    {
        sum=0.0;
        for(int q=0;q<p->S51;++q)
        sum += MAX(p->S51_fa[q],0.0);
    }
    
    static long seq=0;
    
    if(place>=0)
    seq = long(place);
    
    double u = fmod(0.6180339887498949*double(seq + (place>=0 ? 0 : 7919*p->mpirank)) + 0.5, 1.0);
    ++seq;
    
    double cum=0.0;
    for(int q=0;q<p->S51;++q)
    {
        cum += MAX(fr[q],0.0)/sum;
        
        if(u<cum)
        return p->S51_d[q];
    }
    
    return p->S51_d[p->S51-1];
}
