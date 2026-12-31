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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"sediment_f.h"
#include"sediment_rows.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"sediment_fdm.h"
#include"sediment_curv.h"
#include"sediment_mixture.h"

void sediment_f::active_cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    
    SLICEBASELOOP
    s->active(i,j)=0;
    
    ILOOP
    JLOOP
    {
        KWLOOP
        PSOLIDCHECK
        {
            
        if(a->topo(i,j,k)<0.0 && a->topo(i,j,k+1)>=0.0)
        s->active(i,j)=1;
        }
    }
    
    active_zone(p,pgc);
    
    pgc->gcsl_start4int(p,s->active,1); 
    
    // assign gcsldfbed entries
    SLICEBASELOOP
    {
    k = s->bedk(i,j);
    
    if(p->DF[IJK]>0)
    p->DFBED[IJ]=1;
    
    if(p->DF[IJK]<0)
    p->DFBED[IJ]=-1;
    }
    
    LOOP
    a->test(i,j,k) = p->DFBED[IJ];
    
    dfbed_comms(p,pgc);
}

void sediment_f::active_ini_cfd(lexer *p, fdm *a,ghostcell *pgc)
{
    SLICEBASELOOP
    s->active(i,j)=1;
    
    active_zone(p,pgc);
    
    pgc->gcsl_start4int(p,s->active,1);
    
    
    // assign gcsldfbed entries
    SLICEBASELOOP
    {
    k = s->bedk(i,j);
    
    if(p->DF[IJK]>0)
    p->DFBED[IJ]=1;
    
    if(p->DF[IJK]<0)
    p->DFBED[IJ]=-1;
    }
    
    dfbed_comms(p,pgc);
}

void sediment_f::active_ini_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    SLICEBASELOOP
    s->active(i,j)=1;
    
    active_solid_nhflow(p);
    
    active_zone(p,pgc);
    
    pgc->gcsl_start4int(p,s->active,1);
    
    
    // assign gcsldfbed entries
    k=0;
    SLICEBASELOOP
    {
    if(p->DF[IJK]>0)
    p->DFBED[IJ]=1;
    
    if(p->DF[IJK]<0)
    p->DFBED[IJ]=-1;
    }
    
    dfbed_comms(p,pgc);
}

void sediment_f::active_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    SLICEBASELOOP
    s->active(i,j)=1;
    
    active_solid_nhflow(p);
    
    active_zone(p,pgc);
    
    pgc->gcsl_start4int(p,s->active,1);
    
    
    // assign gcsldfbed entries
    k=0;
    SLICEBASELOOP
    {
    if(p->DF[IJK]>0)
    p->DFBED[IJ]=1;
    
    if(p->DF[IJK]<0)
    p->DFBED[IJ]=-1;
    }
    
    dfbed_comms(p,pgc);
}

// S 134 1: the solids of the grid are not erodible. NHFLOW (A 580 0) takes the solids of DIVEMesh into its bed
// (lexer_grid_solids: bed = max(solid, topography)), and the sediment bed starts from it: a solid lower than the bottom
// cell (an apron, a sill) was eroded as sand; with S 134 0 it still is (the beach of a flume is often a solid). With
// S 134 1 a column whose bed has come down to the solid surface p->solidbed is not active, as in active_sflow: no bed
// load (bedload_*), no pick-up (sediment_algorithm_nhflow: no_pickup) and no sand slide from it (SLIDE_DONOR). Sand on
// top of the solid is active and erodible down to it. With A 580 1 the solids are immersed and not part of the bed.
void sediment_f::active_solid_nhflow(lexer *p)
{
    if(p->S134!=1 || p->A580==1)
    return;
    
    SLICEBASELOOP
    if(p->solidbed[IJ]>=s->bedzh(i,j)-sediment_fdm::rigid_tol)
    s->active(i,j)=0;
}

// no pick-up of suspended load from a bed that is not erodible (the equilibrium concentration zero: deposition only):
// S 134 1 where the bed is at the solid surface, and the zones of S 74. S 74 took the bed load only: with S 12 1 the
// suspended load eroded the zone, a harbour of sand cells by metres.
// All other cells of NHFLOW are active
void sediment_f::no_pickup(lexer *p)
{
    if(p->A10!=5)
    return;
    
    SEDSLICELOOP
    if(s->active(i,j)==0)
    s->cbe(i,j)=0.0;
}

void sediment_f::active_sflow(lexer *p, fdm2D *b, ghostcell *pgc)
{
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    s->active(i,j)=1;
    });
    
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    if(b->solidbed(i,j) >= s->bedzh(i,j)-sediment_fdm::rigid_tol)
    {
    s->active(i,j)=0;
    }
    });
    
    active_zone(p,pgc);
    
    pgc->gcsl_start4int(p,s->active,1);
    
    
    // sediment cells: SFLOW has no 3D grid flags (DF), use the 2D cell flag
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    {
    if(p->flagslice4[IJ]>0)
    p->DFBED[IJ]=1;
    
    if(p->flagslice4[IJ]<0)
    p->DFBED[IJ]=-1;
    }
    });
    
    for(int q : dfbed_open)
    p->DFBED[q]=1;
    
    dfbed_inflow(p);
    
    dfbed_comms(p,pgc);
}

void sediment_f::active_ini_sflow(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // flagini() (3D grids) is not called for SFLOW: allocate the sediment cell flag here
    if(p->DFBED==nullptr)
    {
    p->Iarray(p->DFBED,p->imax*p->jmax);
    
    for(i=-p->margin; i<p->knox+p->margin; ++i)
    for(j=-p->jmargin; j<p->knoy+p->jmargin; ++j)
    p->DFBED[(i-p->imin)*p->jmax + j-p->jmin] = 1;
    }
    
    SLICEBASELOOP
    s->active(i,j)=1;
    
    active_zone(p,pgc);
    
    pgc->gcsl_start4int(p,s->active,1);
    
    
    // sediment cells: SFLOW has no 3D grid flags (DF), use the 2D cell flag
    SLICEBASELOOP
    {
    if(p->flagslice4[IJ]>0)
    p->DFBED[IJ]=1;
    
    if(p->flagslice4[IJ]<0)
    p->DFBED[IJ]=-1;
    }
    
    for(int q : dfbed_open)
    p->DFBED[q]=1;
    
    dfbed_inflow(p);
    
    dfbed_comms(p,pgc);
}

void sediment_f::active_zone(lexer *p, ghostcell *pgc)
{
    SLICEBASELOOP
    for(int n=0;n<p->S74;++n)
    if(p->pos_x()>p->S74_xs[n] && p->pos_x()<p->S74_xe[n] && p->pos_y()>p->S74_ys[n] && p->pos_y()<p->S74_ye[n])
    s->active(i,j)=0;

}
void sediment_f::dfbed_inflow(lexer *p)
{
    // SFLOW: no sediment enters through an inflow (B 60, the -i face of a block with G 54): the cells beyond the
    // inflow faces are no sediment cells, which closes the faces for the Exner fluxes, the slope flux and the
    // upwind cells of the lags.  (Before, the face velocity of the sediment was left 0 there, which also halved the
    // velocity and the bed load of the first row, see inflow_PQ.)  The inflow guard S 78 holds the bed of the
    // first row (ini_guard): its bed load is the supply of the cells downstream.  Curvilinear grids only and without
    // a sediment supply at the inflow (S 129 0): the Cartesian grid and S 129 > 0 keep the inflow faces open, the
    // bed load of the ghost cells enters there (fill_PQ_sflow, sediment_exner::qb_inflow).
    if(p->geo_curv!=1 || p->S129!=0)
    return;

    for(int n=0; n<p->gcslin_count; ++n)
    {
        const int ii = p->gcslin[n][0], jj = p->gcslin[n][1], cs = p->gcslin[n][3];
        const int di = (cs==1) ? -1 : (cs==4 ? 1 : 0);
        const int dj = (cs==3) ? -1 : (cs==2 ? 1 : 0);

        for(int q=1; q<=p->margin; ++q)
        {
        const int ia = ii + q*di, ja = jj + q*dj;
            if(ia>=p->imin && ia<p->imin+p->imax && ja>=p->jmin && ja<p->jmin+p->jmax)
            p->DFBED[(ia-p->imin)*p->jmax + (ja-p->jmin)] = -1;
        }
    }
}

void sediment_f::dfbed_comms(lexer *p, ghostcell *pgc)
{
    // sediment cell flag of the neighbour subdomains: the Exner face closure, the bed filter,
    // the non-equilibrium relaxation and the sand slide test DFBED of the ghost cells.
    // Physical boundary ghost cells keep 1 (open), closed walls have zero face velocity.
    pgc->gcslparaxV_int(p,p->DFBED,4);
    pgc->gcslparacoxV_int(p,p->DFBED,1);
}

/*--------------------------------------------------------------------
Rigid bed below the sediment: the solids of the grid (SFLOW; NHFLOW with S 134 1), the bottom of the grid (CFD).

The transport formulas know the transport capacity, not the amount of sediment that is there. A cell with a thin layer of
sediment on the rigid bed is active (active_sflow, active_solid_nhflow, active_cfd) and lost in one sediment step what the
capacity asks for, also below the rigid surface: the bed volume was right, but the sediment on top of the rigid bed was
more than before (17 mm below the solid under a layer of 5 mm with the default time step S 15 0). The bed filter, the
central and WENO fluxes (S 32 2, 4) and the sand slide took sediment out of bare cells in the same way.

After the bed change of a sediment step (old: the bed before it) the outflow of a cell below its rigid surface is reduced
by the volume it did not have, i.e. its neighbours return that volume. The shares follow the flow out of the cell (s->P,
s->Q). A neighbour that has nothing left has passed the sediment on in the same step: it returns its share all the same and
takes it back from the cells downstream of it in the next pass, until the missing volume has reached the cells where the
sediment came to rest. The share of an open boundary is sediment that does not leave the domain. Cells without outflow (the
sand slide or the bed filter took the sediment), and what is left after the passes along the flow, are filled from all
neighbours, each of which gives at most a quarter of its layer per pass.
The exchange between two cells conserves the volume. Cells that were below the rigid surface before the step are only kept
from going deeper. Nothing is done, and nothing changes, where no cell is below its rigid surface.
--------------------------------------------------------------------*/
void sediment_f::rigid_bed(lexer *p, ghostcell *pgc, slice &old)
{
    if(p->A10==5 && (p->S134!=1 || p->A580==1))
    return;

    auto level = [&](int ii, int jj) { return sediment_fdm::rigid_level(p,ii,jj); };

    // missing height
    auto deficit = [&](slice &fl, int ii, int jj) { return MAX(fl(ii,jj)-s->bedzh(ii,jj),0.0); };

    // the lowest bed of the cell: the rigid surface; the bed before the step where it was below it already (more than the
    // residual of the passes)
    auto lowest = [&](int ii, int jj)
    {
        const double z = level(ii,jj);
        return old(ii,jj)<z-1.0e-6 ? old(ii,jj) : z;
    };

    double dmax = sed_rows_max(p,0.0,[&](int i0, int i1)
    {
    double m=0.0;
    SEDROWS
    m = MAX(m, lowest(i,j)-s->bedzh(i,j));
    return m;
    });

    dmax = pgc->globalmax(dmax);

    if(dmax<=sediment_fdm::rigid_tol)
    return;

    slice4 fl(p),fh(p);
    slice4 w0(p),w1(p),w2(p),w3(p);
    slice4 *w[4] = {&w0,&w1,&w2,&w3};       // the shares of the neighbours -i, +i, -j, +j
    const int di[4] = {-1,1,0,0};
    const int dj[4] = {0,0,-1,1};

    SLICEBASELOOP
    fl(i,j) = lowest(i,j);

    pgc->gcsl_start4(p,fl,1);

    auto area = [&](int ii, int jj)
    {
        return p->geo_curv==1 ? sediment_curv::area(p,ii,jj) : p->DXN[ii+marge]*p->DYN[jj+marge];
    };

    // a neighbour with an erodible bed inside the domain
    auto open = [&](int ii, int jj, int f)
    {
        const int ia=ii+di[f], ja=jj+dj[f];
        const int q=(ia-p->imin)*p->jmax + (ja-p->jmin);

        return ia+p->origin_i>=0 && ia+p->origin_i<p->gknox && ja+p->origin_j>=0 && ja+p->origin_j<p->gknoy
            && (f<2 || (p->j_dir==1 && p->gknoy>1)) && p->flagslice4[q]>0 && p->DFBED[q]>0;
    };

    // an open boundary of the domain at this side of the cell (the face velocity of a closed one is zero)
    auto boundary = [&](int ii, int jj, int f)
    {
        const int gi=ii+di[f]+p->origin_i, gj=jj+dj[f]+p->origin_j;

        return (f<2 && (gi<0 || gi>=p->gknox)) || (f>1 && p->j_dir==1 && p->gknoy>1 && (gj<0 || gj>=p->gknoy));
    };

    // sediment above the rigid surface (the volume a neighbour can give), none from a held bed (S 76, S 78)
    auto layer = [&](int ii, int jj)
    {
        return s->guard(ii,jj)>0.0 ? MAX(s->bedzh(ii,jj)-fl(ii,jj),0.0)*area(ii,jj) : 0.0;
    };

    // face lengths of the i and j faces
    auto li = [&](int ii, int jj) { return p->geo_curv==1 ? p->LEN1[(ii-p->imin)*p->jmax + (jj-p->jmin)] : p->DYN[jj+marge]; };
    auto lj = [&](int ii, int jj) { return p->geo_curv==1 ? p->LEN2[(ii-p->imin)*p->jmax + (jj-p->jmin)] : p->DXN[ii+marge]; };

    double dres=dmax;
    int it;
    const int flowpass=100;

    for(it=0; it<2*flowpass && dres>sediment_fdm::rigid_tol; ++it)
    {
        double moved=0.0;

        if(s->pmix!=nullptr)
        s->pmix->slide_zero(p,pgc);

        SLICEBASELOOP
        fh(i,j) = 0.0;

        pgc->gcsl_start4(p,fh,1);

        // shares: > 0 along the flow (the whole share), < 0 of all neighbours (limited by their layer)
        SLICEBASELOOP
        for(int f=0; f<4; ++f)
        (*w[f])(i,j) = 0.0;

        SEDSLICELOOP
        if(deficit(fl,i,j)>0.0)
        {
            // the outflow of the Exner step: by the face velocities (S 31 1), by the cell velocity through the faces
            // that are not closed (S 31 2, 3: sediment_fou)
            const double uf[4] = {-s->P(i-1,j), s->P(i,j), -s->Q(i,j-1), s->Q(i,j)};
            const double uc = 0.5*(s->P(i,j)+s->P(i-1,j)), vc = 0.5*(s->Q(i,j)+s->Q(i,j-1));
            const double cell[4] = {-uc, uc, -vc, vc};
            const double len[4] = {li(i-1,j), li(i,j), lj(i,j-1), lj(i,j)};
            double out[4];
            double sum=0.0, edge=0.0;

            // central fluxes (S 32 2): the mean of the two cells, the outflow follows the neighbour as well
            const double next[4] = {-0.5*(s->P(i-1,j)+s->P(i-2,j)), 0.5*(s->P(i+1,j)+s->P(i,j)),
                                    -0.5*(s->Q(i,j-1)+s->Q(i,j-2)), 0.5*(s->Q(i,j+1)+s->Q(i,j))};

            for(int f=0; f<4; ++f)
            {
            out[f] = (uf[f]!=0.0) ? MAX(p->S31==1 ? uf[f] : cell[f],0.0)*len[f] : 0.0;

            if(p->S32==2 && p->S31!=1 && uf[f]!=0.0)
            out[f] = MAX(out[f],next[f]*len[f]);
            }

            if(it<flowpass)
            for(int f=0; f<4; ++f)
            {
                if(open(i,j,f) && s->guard(i+di[f],j+dj[f])>0.0)
                sum += (*w[f])(i,j) = out[f];

                if(boundary(i,j,f))
                edge += out[f];
            }

            if(sum+edge>1.0e-20)
            {
                for(int f=0; f<4; ++f)
                (*w[f])(i,j) /= (sum+edge);

                // the outflow through an open boundary
                const double dz = deficit(fl,i,j)*edge/(sum+edge);

                if(dz>0.0)
                {
                fh(i,j) += dz;
                moved += dz*area(i,j);

                    if(s->pmix!=nullptr)
                    for(int q=0; q<s->pmix->nf; ++q)
                    (*s->pmix->fh_k[q])(i,j) += dz*(*s->pmix->F[q])(i,j);
                }
            }

            else
            {
                sum=0.0;
                for(int f=0; f<4; ++f)
                {
                (*w[f])(i,j) = 0.0;

                if(open(i,j,f))
                sum += (*w[f])(i,j) = layer(i+di[f],j+dj[f]);
                }

                if(sum>0.0)
                for(int f=0; f<4; ++f)
                (*w[f])(i,j) /= -sum;

                // nothing around the cell: on to the next cells
                else
                {
                    for(int f=0; f<4; ++f)
                    if(open(i,j,f) && s->guard(i+di[f],j+dj[f])>0.0)
                    sum += (*w[f])(i,j) = 1.0;

                    if(sum>0.0)
                    for(int f=0; f<4; ++f)
                    (*w[f])(i,j) /= sum;
                }
            }
        }

        for(int f=0; f<4; ++f)
        pgc->gcsl_start4(p,*w[f],1);

        // the transfers, from the cells that give
        SEDSLICELOOP
        {
            const double give = 0.25*layer(i,j);

            for(int f=0; f<4; ++f)
            if(open(i,j,f))
            {
                const int ia=i+di[f], ja=j+dj[f];
                const double share = (*w[f^1])(ia,ja);      // f^1: the opposite side, this cell seen from its neighbour

                double V = fabs(share)*deficit(fl,ia,ja)*area(ia,ja);

                if(share<0.0)
                V = MIN(V,give);

                if(V>0.0)
                {
                fh(i,j) -= V/area(i,j);
                fh(ia,ja) += V/area(ia,ja);
                moved += V;

                if(s->pmix!=nullptr)
                s->pmix->slide_transfer(i,j,ia,ja,V/area(i,j));
                }
            }
        }

        pgc->gcslparax_fh(p,fh,4);

        SEDSLICELOOP
        s->bedzh(i,j) += fh(i,j);

        pgc->gcsl_start4(p,s->bedzh,1);

        if(s->pmix!=nullptr)
        s->pmix->slide_finish(p,pgc,s);

        dres=0.0;
        SEDSLICELOOP
        dres = MAX(dres,deficit(fl,i,j));

        dres = pgc->globalmax(dres);

        // no sediment left around the cells
        if(pgc->globalsum(moved)<=0.0)
        {
        ++it;
        break;
        }
    }

    if(p->mpirank==0 && amrgrid==0)
    cout<<"rigid bed: max. depth below the solid "<<setprecision(4)<<dmax<<"  after "<<it<<" passes "<<dres<<endl;
}

// the rigid surface of the solids in the ghost cells of the subdomains (sand slide, bed filter: neighbour cells)
void sediment_f::rigid_ini(lexer *p, ghostcell *pgc)
{
    if(p->solidbed==nullptr)
    return;

    slice4 f(p);

    SLICEBASELOOP
    f(i,j) = p->solidbed[IJ];

    pgc->gcsl_start4(p,f,1);

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    if(i<0 || i>=p->knox || j<0 || j>=p->knoy)
    p->solidbed[IJ] = f(i,j);
}
