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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"outflow_level.h"
#include"sflow_eta.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"seastate_sflow.h"
#include"hydro_sflow.h"
#include"ioflow.h"
#include"patchBC_interface.h"
#include"sflow_breaking_kb.h"
#include"sflow_subgrid.h"
#include"gcsl_side.h"
#include<algorithm>

sflow_eta::sflow_eta(lexer *p, fdm2D *b , ghostcell *pgc, patchBC_interface *ppBC) : eps(1.0e-6), K(p), brkn(p)
{   
    pBC = ppBC;
    
    gcval_eta = 50 + p->F50;     // free surface boundary condition F 50 1-4: ghost-cell labels 51-54
    
    p->phimean=p->F60;
    
    SLICELOOP4
    b->eta(i,j) = 0.0;
    
    pgc->gcsl_start4(p,b->eta,gcval_eta);
    
    wd_criterion=p->A244;
    
    p->Iarray(temp,p->imax*p->jmax);
    
    if(p->A246==4)
    pkb = new sflow_breaking_kb(p);
}

sflow_eta::~sflow_eta()
{
    delete [] temp;
    delete pkb;
}

void sflow_eta::update(lexer *p, fdm2D *b, ghostcell *pgc, ioflow *pflow, slice &WLout, slice &WL0, slice &WLs, double a)
{
    starttime=pgc->timer();
    
    // positivity of the stage with wetting and drying (A 243 > 0) and with REEF3D::HYDRO: the outflow of a cell is at
    // most its water above the film A 244 at the start of the stage plus its rain and sources (donor-cell limiter of
    // the face mass fluxes, conservative). Sheet flow on steep beds and at steps, and the thin layers left on the
    // floodplains after a flood, drained cells below the film: the clip of WL to 0 and the film of wetdry made water
    // (a draining floodplain fed the river with a second discharge for many hours)
    if(b->hydro!=nullptr || p->A243>0)
    positivity_limit(p,b,pgc,WLs);
    
    // continuity: dWL/dt = -div(FE)
    if(p->geo_curv==1)
    {
    SLICELOOP4
    K(i,j) = 0.0;
    
    SLICELOOP4
    WETDRY
    K(i,j) = -(b->FEx(i,j)*p->LEN1[IJ] - b->FEx(i-1,j)*p->LEN1[Im1J]
             + b->FEy(i,j)*p->LEN2[IJ] - b->FEy(i,j-1)*p->LEN2[IJm1])/p->AREA2D[IJ];
    }
    
    else
    {
    const int nj = p->jmax;
    const int *const flag = p->flagslice4, *const wet = p->wet;
    const double *const FEx = b->FEx.V, *const FEy = b->FEy.V;
    double *const Kv = K.V;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    const double dxn = p->DXN[ii+marge];
    
        for(int jj=0; jj<p->knoy; ++jj)
        {
        const int q = q0 + jj;
        
        if(flag[q]>0)
        Kv[q] = wet[q]==1 ? -(FEx[q] - FEx[q-nj])/dxn
                            -(FEy[q] - FEy[q-1])/p->DYN[jj+marge]*p->y_dir
                          : 0.0;
        }
    }
    }

    // REEF3D::SEASTATE vortex force (A 751 2): Stokes transport
    if(b->wave!=nullptr)
    b->wave->mass_source(p,b,K);

    // REEF3D::HYDRO: rain and point sources, on wet and dry cells
    if(b->hydro!=nullptr)
    b->hydro->mass_source(p,b,K);
    
    // depth-averaged suspended load (S 120 > 0): the mass flux of the step, weighted as the stages, so that
    // WL^n+1 = WL^n - dt div(FEacc) (stage output a WL0 + (1-a)(WLs + dt K): FEacc = (1-a)(FEacc + FE))
    if(b->FEacc_x!=nullptr && (p->geo_curv==0 || b->trans!=nullptr))
    {
    const double w = 1.0-a;
    
        if(a==0.0)
        {
        for(i=-1; i<p->knox; ++i)
        for(j=0; j<p->knoy; ++j)
        (*b->FEacc_x)(i,j) = 0.0;
        
        for(i=0; i<p->knox; ++i)
        for(j=-1; j<p->knoy; ++j)
        (*b->FEacc_y)(i,j) = 0.0;
        }
    
        for(i=-1; i<p->knox; ++i)
        for(j=0; j<p->knoy; ++j)
        (*b->FEacc_x)(i,j) = w*((*b->FEacc_x)(i,j) + b->FEx(i,j));
        
        for(i=0; i<p->knox; ++i)
        for(j=-1; j<p->knoy; ++j)
        (*b->FEacc_y)(i,j) = w*((*b->FEacc_y)(i,j) + b->FEy(i,j));
    
    b->FEacc_step = p->count;
    }
    
    // eta + boundary conditions
    {
    const int *const flag = p->flagslice4;
    const double *const w0 = WL0.V, *const ws = WLs.V, *const Kv = K.V, *const depth = b->depth.V;
    double *const wo = WLout.V, *const eta = b->eta.V;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*p->jmax - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        {
        // = a*w0 + (1-a)*(ws + dt*K), written as an increment on ws: fl(1/3) + fl(2/3) = 1 + 2^-54, so the
        // convex form multiplied WL by 1 + 5.5e-17 in the last RK3 stage (a = 1/3) and a lake at rest gained
        // water every step (1e-13 of the mass in 2 s, an eta rise that gravity waves spread over the lake)
        wo[q] = ws[q] + (a*(w0[q]-ws[q]) + (1.0-a)*p->dt*Kv[q]);
        eta[q] = wo[q] - depth[q];
        }
    }
    }
    
    // discharge over the outflow side of the step (log), weighted as the stages like FEacc: the mass flux of the faces
    // and the water the level of the outflow (F 62) takes out of the boundary cells. K: the depth before the level is set
    double qf = 0.0;

    for(int q=0; q<p->gcslout_count; ++q)
    {
    i = p->gcslout[q][0];
    j = p->gcslout[q][1];
    const gcsl_side sd(p->gcslout[q][3]);
    const int fi = sd.fi(i), fj = sd.fj(j);
    double len = sd.xdir() ? p->DYN[JP] : p->DXN[IP];

    if(p->geo_curv==1)
    len = (sd.xdir() ? p->LEN1 : p->LEN2)[(fi-p->imin)*p->jmax + fj-p->jmin];

    if(p->wet[IJ]==1)
    qf -= sd.inward()*(sd.xdir() ? b->FEx(fi,fj) : b->FEy(fi,fj))*len;
    }

    for(int q=0; q<p->gcslout_count; ++q)
    {
    i = p->gcslout[q][0];
    j = p->gcslout[q][1];
    K(i,j) = MAX(b->eta(i,j) + b->depth(i,j), 0.0);
    }

    pflow->waterlevel2D(p,b,pgc,b->eta);

    b->qoface = (1.0-a)*((a==0.0 ? 0.0 : b->qoface) + qf);
    b->qoset = true;

    for(int q=0; q<p->gcslout_count; ++q)
    {
    i = p->gcslout[q][0];
    j = p->gcslout[q][1];
    const double h = MAX(b->eta(i,j) + b->depth(i,j), 0.0);
    b->qoface += (K(i,j) - h)*p->cellarea(i,j)/p->dt;
    K(i,j) = h;
    }

    pflow->eta_relax(p,pgc,b->eta);
    pgc->gcsl_start4(p,b->eta,gcval_eta);
    
    {
    const int *const flag = p->flagslice4;
    const double *const depth = b->depth.V, *const eta = b->eta.V;
    double *const wo = WLout.V;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*p->jmax - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        wo[q] = MAX(eta[q] + depth[q], 0.0);
    }
    }
    
    pgc->gcsl_start4(p,WLout,gcval_eta);
    
    // wetting & drying
    eta_mean = true;
    wetdry(p,b,pgc,WLout);
    eta_mean = false;
    
    p->lsmtime+=pgc->timer()-starttime;
}

void sflow_eta::positivity_limit(lexer *p, fdm2D *b, ghostcell *pgc, slice &WLs)
{
    const double dt = p->dt;
    double out;

    // the factor of the outflow of each cell (in K, which update sets afterwards)
    // Cartesian grid without REEF3D::HYDRO: over the arrays of the slices
    if(p->geo_curv!=1 && b->hydro==nullptr)
    {
    const int nj = p->jmax;
    const int *const flag = p->flagslice4;
    const double *const FEx = b->FEx.V, *const FEy = b->FEy.V, *const wls = WLs.V;
    double *const Kv = K.V;
    const double wdc = wd_criterion;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    const double dxn = p->DXN[ii+marge];
    
        for(int jj=0; jj<p->knoy; ++jj)
        {
        const int q = q0 + jj;
        
        if(flag[q]>0)
        {
        const double fe = FEx[q], fw = FEx[q-nj], fn = FEy[q], fs = FEy[q-1];
        
        const double o = (MAX(fe,0.0) + MAX(-fw,0.0))/dxn
                       + (MAX(fn,0.0) + MAX(-fs,0.0))/p->DYN[jj+marge]*p->y_dir;
        
        // the film A 244 stays: wetdry gives a cell that drains below it the film again (water from nothing)
        const double avail = MAX(wls[q]-wdc,0.0) + 0.0;
        
        Kv[q] = (dt*o>avail && o>0.0) ? avail/(dt*o) : 1.0;
        }
        }
    }
    }
    
    else
    SLICELOOP4
    {
        if(p->geo_curv==1)
        out = (MAX(b->FEx(i,j),0.0)*p->LEN1[IJ] + MAX(-b->FEx(i-1,j),0.0)*p->LEN1[Im1J]
            +  MAX(b->FEy(i,j),0.0)*p->LEN2[IJ] + MAX(-b->FEy(i,j-1),0.0)*p->LEN2[IJm1])/p->AREA2D[IJ];
        else
        out = (MAX(b->FEx(i,j),0.0) + MAX(-b->FEx(i-1,j),0.0))/p->DXN[IP]
            + (MAX(b->FEy(i,j),0.0) + MAX(-b->FEy(i,j-1),0.0))/p->DYN[JP]*p->y_dir;
        // the film A 244 stays: wetdry gives a cell that drains below it the film again (water from nothing)
        const double avail = MAX(WLs(i,j)-wd_criterion,0.0) + (b->hydro!=nullptr ? dt*b->hydro->S(i,j) : 0.0);
        K(i,j) = (dt*out>avail && out>0.0) ? avail/(dt*out) : 1.0;
    }

    // mesh refinement: the outflow of the cell q at most the water avail
    auto cap = [&](int q, double avail)
    {
        const int nj = p->jmax;
        const int ii = q/nj+p->imin, jj = q%nj+p->jmin;
        const bool cv = (p->geo_curv==1);
        const double o = cv ? (MAX(b->FEx.V[q],0.0)*p->LEN1[q] + MAX(-b->FEx.V[q-nj],0.0)*p->LEN1[q-nj]
                             + MAX(b->FEy.V[q],0.0)*p->LEN2[q] + MAX(-b->FEy.V[q-1],0.0)*p->LEN2[q-1])/p->AREA2D[q]
                            : (MAX(b->FEx.V[q],0.0) + MAX(-b->FEx.V[q-nj],0.0))/p->DXN[ii+marge]
                            + (MAX(b->FEy.V[q],0.0) + MAX(-b->FEy.V[q-1],0.0))/p->DYN[jj+marge]*p->y_dir;
        if(dt*o>avail && o>0.0)
        K.V[q] = MIN(K.V[q],avail/(dt*o));
    };

    // the cells around a patch.  Where the coarse cell is wet only in part, its children below the surface hold more
    // water than the cell has (its surface over their lower beds); their outflow is at most the water of the coarse cell,
    // so that the patch does not drain it below the film
    if(b->pwl!=nullptr)
    for(int q : b->pwlq)
    if(p->flagslice4[q]>0 && !std::isnan(b->pwl[q]))
    cap(q,MAX(b->pwl[q]-wd_criterion,0.0)*b->pwlf);

    // G 7 1: the cells next to finer patches do not pass on the water that came from there in this step: the patches take
    // their steps afterwards and may give less
    for(size_t n=0; n<b->subq.size(); ++n)
    if(b->subi[n]>0.0)
    cap(b->subq[n],MAX(WLs.V[b->subq[n]]-b->subi[n]-wd_criterion,0.0));

    // mesh refinement (G 7 0): the faces next to finer patches keep the flux of the patches, limited there with the water of
    // the cells around the patch (sflow_amr::mass_hook): the other faces of a cell share what that leaves
    if(!b->edgefx.empty() || !b->edgefy.empty())
    edge_limit(p,b,WLs);

    // the neighbours across the ranks; the ghost cells of the domain boundaries do not limit (inflow)
    pgc->gcsl_start4(p,K,50);

    for(n=0;n<p->gcbsl4_count;++n)
    {
    i = p->gcbsl4[n][0];
    j = p->gcbsl4[n][1];
    const int cs = p->gcbsl4[n][3];

    K(i-(cs==1?1:0)+(cs==4?1:0), j-(cs==3?1:0)+(cs==2?1:0)) = 1.0;
    }

    // a face takes the factor of its donor cell
    {
    const int nj = p->jmax;
    const int *const flag1 = p->flagslice1, *const flag2 = p->flagslice2;
    const double *const Kv = K.V;
    double *const FEx = b->FEx.V, *const FEy = b->FEy.V;
    const int ie = p->knox - p->ulast;
    const int je = p->knoy - p->vlast;
    // the first face of a rank is the last one of its neighbour: both take the factor (it was left out, the two
    // ranks then moved different discharges through it)
    const int is = p->origin_i>0 ? -1 : 0;
    const int js = p->origin_j>0 ? -1 : 0;
    const int *const flag = p->flagslice4;
    
    for(int ii=is; ii<ie; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(ii<0 ? (flag[q]>0 && flag[q+nj]>0) : flag1[q]>0)
        FEx[q] *= FEx[q]>0.0 ? Kv[q] : Kv[q+nj];
    }
    
    if(p->j_dir==1)
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0+js; q<q0+je; ++q)
        if(q<q0 ? (flag[q]>0 && flag[q+1]>0) : flag2[q]>0)
        FEy[q] *= FEy[q]>0.0 ? Kv[q] : Kv[q+1];
    }
    }
    
    // the faces next to finer patches as they were
    for(size_t n=0; n<b->edgefx.size(); ++n)
    b->FEx.V[b->edgefx[n]] = edgeFEx[n];
    
    for(size_t n=0; n<b->edgefy.size(); ++n)
    b->FEy.V[b->edgefy[n]] = edgeFEy[n];
}

// mesh refinement (G 7 0): keeps the fluxes of the faces next to finer patches (positivity_limit) and sets the factor K of the
// cells there: the water above the film A 244 less the outflow through these faces, over the outflow through the others
void sflow_eta::edge_limit(lexer *p, fdm2D *b, slice &WLs)
{
    const int nj = p->jmax;
    const double dt = p->dt;
    const double *const FEx = b->FEx.V, *const FEy = b->FEy.V;
    const bool cv = (p->geo_curv==1);
    
    edgeFEx.resize(b->edgefx.size());
    edgeFEy.resize(b->edgefy.size());
    edgeout.clear();
    
    // outflow of a cell through a face per unit area
    auto ox = [&](int q, int f, double sg)
    { return MAX(sg*FEx[f],0.0)*(cv ? p->LEN1[f]/p->AREA2D[q] : 1.0/p->DXN[q/nj+p->imin+marge]); };
    auto oy = [&](int q, int f, double sg)
    { return MAX(sg*FEy[f],0.0)*(cv ? p->LEN2[f]/p->AREA2D[q] : p->y_dir/p->DYN[q%nj+p->jmin+marge]); };
    auto in = [&](int q)
    {
        const int ii = q/nj+p->imin, jj = q%nj+p->jmin;
        return ii>=0 && ii<p->knox && jj>=0 && jj<p->knoy && p->flagslice4[q]>0;
    };
    
    // (the outflow of both cells of these faces)
    for(size_t n=0; n<b->edgefx.size(); ++n)
    {
        const int f = b->edgefx[n];
        edgeFEx[n] = FEx[f];
        if(in(f))
        edgeout.push_back({f,ox(f,f,1.0)});
        if(in(f+nj))
        edgeout.push_back({f+nj,ox(f+nj,f,-1.0)});
    }
    
    for(size_t n=0; n<b->edgefy.size(); ++n)
    {
        const int f = b->edgefy[n];
        edgeFEy[n] = FEy[f];
        if(in(f))
        edgeout.push_back({f,oy(f,f,1.0)});
        if(in(f+1))
        edgeout.push_back({f+1,oy(f+1,f,-1.0)});
    }
    
    // (a sum independent of the order of the faces, that is of the ranks)
    std::sort(edgeout.begin(),edgeout.end());
    
    for(size_t n=0; n<edgeout.size(); )
    {
        const int q = edgeout[n].first;
        double oe = 0.0;
        for(; n<edgeout.size() && edgeout[n].first==q; ++n)
        oe += edgeout[n].second;
        
        i = q/nj+p->imin;
        j = q%nj+p->jmin;
        
        const double o = ox(q,q,1.0) + ox(q,q-nj,-1.0) + oy(q,q,1.0) + oy(q,q-1,-1.0);
        const double avail = MAX(WLs.V[q]-wd_criterion,0.0) + (b->hydro!=nullptr ? dt*b->hydro->S(i,j) : 0.0);
        const double r = o - oe;      // through the other faces
        
        K.V[q] = (dt*o>avail && r>1.0e-12*o) ? MAX(avail-dt*oe,0.0)/(dt*r) : 1.0;
        K.V[q] = MIN(K.V[q],1.0);
    }
}

void sflow_eta::depth_update(lexer *p, fdm2D *b , ghostcell *pgc, slice &WL)
{
	// still water depth
	SLICELOOP4
	b->depth(i,j) = p->wd - b->bed(i,j);
    
    pgc->gcsl_start4(p,b->depth,50);
    
    // subgrid bathymetry (A 237 1): the level of the water in the cell; the outflow level acts at the face (sflow_momentum_SI)
    if(b->sg!=nullptr)
    {
    b->sg->from_WL(p,b,WL,b->eta);
    pgc->gcsl_start4(p,b->eta,gcval_eta);
    pgc->gcsl_start4(p,WL,gcval_eta);
    wetdry(p,b,pgc,WL);
    b->sg->maximum(p,b);
    return;
    }
    
    // the water column is kept: eta follows the bed
    SLICELOOP4
    b->eta(i,j) = WL(i,j) - b->depth(i,j);
    
    // set fsf outflow
    double wsfout=p->phimean;
    
    // F 62 given (unset -1.0e20): also a level at or below the datum z = 0
    if(p->F62>-1.0e20)
    {
        wsfout=outflow_level(p,p->F62);
    }
    
    // B 77 5: the cell keeps the level of the step (waterlevel2D; semi-implicit: its own water)
    if((p->F50==2 || p->F50==3) && !outflow_open(p))
    for(n=0;n<p->gcslout_count;n++)
    {
    i=p->gcslout[n][0];
    j=p->gcslout[n][1];
    
    // not at iowave Riemann / Flather / clamped edges (B 520 methods 3-6)
    const int cs = p->gcslout[n][3];
    if((cs==4 && p->open_xp==1) || (cs==3 && p->open_ym==1) || (cs==2 && p->open_yp==1) || (cs==1 && p->open_xm==1))
    continue;
    
    // a free outfall (the level at or below the bed of the boundary cell): the cell keeps its water (waterlevel2D; the
    // explicit step on a curvilinear grid not yet)
    if(p->wet[IJ]==1 && (wsfout - b->bed(i,j) > p->A244 || (p->A226!=1 && p->geo_curv==1)))
    b->eta(i,j) = wsfout-p->wd;
    }
    
    pgc->gcsl_start4(p,b->eta,gcval_eta);
    
    SLICELOOP4
    WL(i,j) = MAX(b->eta(i,j) + b->depth(i,j), 0.0);
    
    pgc->gcsl_start4(p,WL,gcval_eta);
    
    // wetdry
    eta_mean = true;
    wetdry(p,b,pgc,WL);
    eta_mean = false;
}

void sflow_eta::ini(lexer *p, fdm2D *b , ghostcell *pgc, ioflow *pflow)
{
    p->phimean=p->F60;
    
    SLICELOOP4
    b->eta(i,j) = 0.0;
    
    pflow->eta_relax(p,pgc,b->eta);
    
    pgc->gcsl_start4(p,b->eta,gcval_eta);
}

void sflow_eta::breaking_zones(lexer *p, ioflow *pflow)
{
    if(pkb!=nullptr)
    pkb->zones(p,pflow);
}
