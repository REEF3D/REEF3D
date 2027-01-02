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

#include"outflow_pressure.h"
#include"reef3d_mpmd.h"
#include"poisson_pcorr.h"
#include"poisson_regions.h"
#include"bc_noflux.h"
#include<mpi.h>
#include"lexer.h"
#include"fdm.h"
#include"heat.h"
#include"concentration.h"
#include"density_f.h"
#include"density_df.h"
#include"density_sf.h"
#include"density_comp.h"
#include"density_conc.h"
#include"density_heat.h"
#include"density_vof.h"
#include"density_rheo.h"
#include"density_pst.h"
#include"pic_gfm.h"
#include"solid_closed.h"
#include"forcing_share.h"
#include"face_density.h"

const face_density *face_density::current = nullptr;

poisson_pcorr::poisson_pcorr(lexer *p, heat *&pheat, concentration *&pconc) 
{
    if(p->F80==0 && p->F300==0 && p->W90==0)
    {
        if(p->W30==0 && p->C10==0 && p->H10==0)
        {
        if(p->X10==0 && p->Q10==0)
        pd = new density_f(p);
        
        if(p->X10==0 && p->Q10>=1)
        pd = new density_f(p);
        
        if(p->X10==1)  
        pd = new density_df(p);        
        }
        
        if(p->H10==0 && p->W30==1)
        pd = new density_comp(p);
        
        if(p->H10>0 && p->C10==0)
        pd = new density_heat(p,pheat);
        
        if(p->C10>0 && p->H10==0)
        pd = new density_conc(p,pconc);
    }
    
    if(p->F80>0 && p->H10==0 && p->W30==0  && p->F300==0 && p->W90==0)
	pd = new density_vof(p);
    
    if(p->F30>0 && p->H10==0 && p->W30==0  && p->F300==0 && p->W90>0)
    pd = new density_rheo(p);
    
    if(p->F300>=1)
    pd = new density_rheo(p);
}

poisson_pcorr::~poisson_pcorr()
{
}

void poisson_pcorr::start(lexer* p, fdm *a, field &press)
{
    a->M.reset();

    // the density of every face of the cell once (it was taken twice, for the diagonal and for the
    // coefficient of the face: 12 calls per cell, each with the level set at the face and, in the
    // interface band, the interface width and the smoothed step); 2D: the y faces not at all, their
    // coefficients are -0.0 as before (the product with y_dir = 0)
    const bool ydir = (p->y_dir!=0.0);
    const face_density *fd = (face_density::current!=nullptr && face_density::current->ok(a)) ? face_density::current : nullptr;

    // by columns with the face densities of the projection (face_density.h), else cell by cell
    if(fd!=nullptr && (!ydir || fd->ymade))
    matrix_rows(p,a,*fd);

    else
    {
    n=0;
    LOOP
	{
    // the face densities of the projection where they are at hand (face_density.h), else the call
    const double ron = fd!=nullptr ? fd->rx[IJK] : pd->roface(p,a,1,0,0);
    const double ros = (fd!=nullptr && face_density::has(p,i-1,j,k)) ? fd->rx[Im1JK] : pd->roface(p,a,-1,0,0);
    const double rot = fd!=nullptr ? fd->rz[IJK] : pd->roface(p,a,0,0,1);
    const double rob = (fd!=nullptr && face_density::has(p,i,j,k-1)) ? fd->rz[IJKm1] : pd->roface(p,a,0,0,-1);

    const double cn = (CPOR1*PORVAL1)/(ron*p->DXP[IP]*p->DXN[IP]);
    const double cs = (CPOR1m*PORVAL1m)/(ros*p->DXP[IM1]*p->DXN[IP]);
    const double ct = (CPOR3*PORVAL3)/(rot*p->DZP[KP]*p->DZN[KP]);
    const double cb = (CPOR3m*PORVAL3m)/(rob*p->DZP[KM1]*p->DZN[KP]);

    double cw = 0.0, ce = 0.0;
    if(ydir)
    {
    const double row = fd!=nullptr ? fd->ry[IJK] : pd->roface(p,a,0,1,0);
    const double roe = (fd!=nullptr && face_density::has(p,i,j-1,k)) ? fd->ry[IJm1K] : pd->roface(p,a,0,-1,0);
    cw = (CPOR2*PORVAL2)/(row*p->DYP[JP]*p->DYN[JP])*p->y_dir;
    ce = (CPOR2m*PORVAL2m)/(roe*p->DYP[JM1]*p->DYN[JP])*p->y_dir;
    }

	a->M.p[n]  =  cn + cs + cw + ce + ct + cb;

   	a->M.n[n] = -cn;
	a->M.s[n] = -cs;

	a->M.w[n] = -cw;
	a->M.e[n] = -ce;

	a->M.t[n] = -ct;
	a->M.b[n] = -cb;
	
	++n;
	}
    }

    // X 49: the share of a face that the direct forcing took to its target velocity (solids, bed,
    // 6DOF bodies) is not corrected (forcing_share.h): the coefficient of the face times the open
    // share 1-w, the same factor in the correction (pjm_corr::ucorr).  A cell without an open face
    // to a cell of the domain (inside a body or a solid): the correction 0
    if(p->X49>0)
    {
    n=0;
    LOOP
    {
        double *coef[6] = {&a->M.s[n],&a->M.n[n],&a->M.e[n],&a->M.w[n],&a->M.b[n],&a->M.t[n]};
        const int di[6] = {-1,1,0,0,0,0};
        const int dj[6] = {0,0,-1,1,0,0};
        const int dk[6] = {0,0,0,0,-1,1};
        int open=0, shared=0;

        for(int q=0; q<6; ++q)
        {
            if(*coef[q]==0.0)
            continue;

            // a neighbour in the domain (the boundary faces are set below)
            if(p->flag4[(i+di[q]-p->imin)*p->jmax*p->kmax + (j+dj[q]-p->jmin)*p->kmax + k+dk[q]-p->kmin]<=0)
            continue;

            const double o = forcing_open(p,a,i,j,k,di[q],dj[q],dk[q]);

            if(o<1.0)
            {
            a->M.p[n] += (1.0-o)*(*coef[q]);
            *coef[q] *= o;
            ++shared;
            }

            if(o>0.0)
            ++open;
        }

        // no open face to a cell of the domain: the row 1 x = 0, the boundary faces dropped
        if(open==0 && shared>0)
        {
        for(int q=0; q<6; ++q)
        *coef[q] = 0.0;
        a->M.p[n] = 1.0;
        a->rhsvec.V[n] = 0.0;
        }
    ++n;
    }
    }

    // D 32: the faces inside the direct-forcing solids and the bed closed (solid_closed.h): Neumann for
    // the correction (the coupling dropped from the diagonal and the neighbour), the face velocity 0
    // (pjm_corr::rhs) and not corrected.  A cell with all its faces closed (deep in a solid): the
    // correction 0
    if(solid_walls(p))
    {
    n=0;
    LOOP
    {
        double *coef[6] = {&a->M.s[n],&a->M.n[n],&a->M.e[n],&a->M.w[n],&a->M.b[n],&a->M.t[n]};
        const int di[6] = {-1,1,0,0,0,0};
        const int dj[6] = {0,0,-1,1,0,0};
        const int dk[6] = {0,0,0,0,-1,1};
        int open=0;
        const double pscale = a->M.p[n];

        for(int q=0; q<6; ++q)
        {
            if(*coef[q]==0.0)
            continue;

            // a neighbour in the domain (the boundary faces are set below)
            if(p->flag4[(i+di[q]-p->imin)*p->jmax*p->kmax + (j+dj[q]-p->jmin)*p->kmax + k+dk[q]-p->kmin]<=0)
            continue;

            if(solid_face_closed(p,a,i,j,k,di[q],dj[q],dk[q]))
            {
            a->M.p[n] += *coef[q];
            *coef[q] = 0.0;
            }
            else
            {
            // D 1 2: the open fraction of the face
            if(p->D1==2)
            {
            const double A = solid_face_aperture(p,a,i,j,k,di[q],dj[q],dk[q]);
            a->M.p[n] += (1.0-A)*(*coef[q]);
            *coef[q] *= A;
            }
            ++open;
            }
        }

        // no open face to a cell of the domain: the row 1 x = 0, the boundary faces dropped.
        // D 32 2 on the mesh refinement (G 1 > 0): the diagonal keeps its size.  There the closed
        // cells lie next to the fluid, and the coarser grids do not see a solid thinner than their
        // cells: with 1 a closed row in the air (the diagonal of its neighbours 1/(rho dx^2), 1e3
        // to 1e4) took a correction that many times theirs in the level solves of the composite
        // preconditioner, and the composite BiCGStab diverged (two refined levels, a slab above
        // the water: 250 iterations, 1e9 m/s in step 1).  Not without refinement and not with
        // D 32 1 (the closed cells deep in the solid): there REEFMG needs 2.5 times the cycles
        // with it (cfd_2d_utube_baffle_d32)
        if(open==0)
        {
        for(int q=0; q<6; ++q)
        *coef[q] = 0.0;
        a->M.p[n] = (p->D32==2 && p->G1>0 && pscale>0.0) ? pscale : 1.0;
        a->rhsvec.V[n] = 0.0;
        }
    ++n;
    }
    }

    // boundaries where the normal velocity is prescribed and not corrected by the projection
    // (walls, lid, bed, solids, inflow, wave generation, velocity patches): Neumann for the
    // pressure correction, i.e. the coefficient of the ghost cell is dropped from the diagonal
    bc_noflux_mask(p,noflux,BC_NOFLUX_WALLS|BC_NOFLUX_INFLOW);

    int ndirichlet=0;          // remaining boundary faces with a fixed pressure correction
    int pin_n=-1;              // row and side of one converted face, to pin the level if needed
    int pin_side=0;
    double pin_coef=0.0;

    // patch outlets: see below
    bc_noflux_mask(p,outlet,BC_PATCH_OUTLET);

    // the cells at a boundary: the other rows stay
    edge_cells(p);

	for(const edge_cell &ec : edge)
	{
        i = ec.i;
        j = ec.j;
        k = ec.k;
        n = ec.n;
        int nf = noflux[IJK];
        double *coef[6] = {&a->M.s[n],&a->M.w[n],&a->M.e[n],&a->M.n[n],&a->M.b[n],&a->M.t[n]};   // cs = 1..6
        bool ghost[6] = {p->flag4[Im1JK]<0 && (i+p->origin_i>0 || p->periodic1==0),
                         p->flag4[IJp1K]<0 && (j+p->origin_j<p->gknoy-1 || p->periodic2==0) && p->j_dir==1,
                         p->flag4[IJm1K]<0 && (j+p->origin_j>0 || p->periodic2==0) && p->j_dir==1,
                         p->flag4[Ip1JK]<0 && (i+p->origin_i<p->gknox-1 || p->periodic1==0),
                         p->flag4[IJKm1]<0 && (k+p->origin_k>0 || p->periodic3==0),
                         p->flag4[IJKp1]<0 && (k+p->origin_k<p->gknoz-1 || p->periodic3==0)};

        for(int cs=1; cs<=6; ++cs)
        {
            if(!ghost[cs-1])
            continue;

            if(nf & (1<<(cs-1)))
            {
                // prefer a lid/top face (cs 6) for pinning, otherwise the first one
                if(pin_n<0 || (cs==6 && pin_side!=6))
                {
                pin_n=n;
                pin_side=cs;
                pin_coef=*coef[cs-1];
                }

                a->M.p[n] += *coef[cs-1];
                *coef[cs-1] = 0.0;
            }
            else
            ++ndirichlet;
        }
    }

    // closed domain (no inflow/outflow/open boundary anywhere): the Neumann problem is singular,
    // so one face (on the lowest rank that has one) keeps the fixed value as a pressure level
    // (not on a patch of the mesh refinement, cfd_amr: the level of the composite problem is set on
    // level 0, and the patches are not collective)
    int nd_glob=0;
    if(p->amr_patch==0)
    MPI_Allreduce(&ndirichlet,&nd_glob,1,MPI_INT,MPI_SUM,reef3d_comm());

    // (not with the single phase of PIC, F 81 1: p = 0 at the free surface)
    if(nd_glob==0 && p->amr_patch==0 && p->W32==0 && !gfm_single(p))
    {
        int myrank = (pin_n>=0) ? p->mpirank : 1<<30;
        int pinrank = 1<<30;
        MPI_Allreduce(&myrank,&pinrank,1,MPI_INT,MPI_MIN,reef3d_comm());

        if(p->mpirank==pinrank && pin_n>=0)
        {
        // undo the conversion: the face below sets M.x*press(ghost) into the rhs (press ghost = 0)
        double *coef[6] = {&a->M.s[pin_n],&a->M.w[pin_n],&a->M.e[pin_n],&a->M.n[pin_n],&a->M.b[pin_n],&a->M.t[pin_n]};
        a->M.p[pin_n] -= pin_coef;
        *coef[pin_side-1] = pin_coef;
        }
    }

    // patch outlets: the ghost pressure holds the patch pressure (patchBC_pressure via pressure_io);
    // Dirichlet value of the correction = patch pressure - cell pressure, so that the pressure next
    // to the outlet relaxes to the patch pressure (the boundary face velocity is not part of the
    // momentum step, the ghost pressure alone would have no effect)
	for(const edge_cell &ec : edge)
	{
        i = ec.i;
        j = ec.j;
        k = ec.k;
        n = ec.n;
        int pf = outlet[IJK];

        if(pf!=0)
        {
            const int di[6] = {-1,0,0,1,0,0};
            const int dj[6] = {0,1,-1,0,0,0};
            const int dk[6] = {0,0,0,0,-1,1};
            double *coef[6] = {&a->M.s[n],&a->M.w[n],&a->M.e[n],&a->M.n[n],&a->M.b[n],&a->M.t[n]};   // cs = 1..6

            for(int cs=1; cs<=6; ++cs)
            if(pf & (1<<(cs-1)))
            {
            a->rhsvec.V[n] -= *coef[cs-1]*(a->press(i+di[cs-1],j+dj[cs-1],k+dk[cs-1]) - a->press(i,j,k));
            *coef[cs-1] = 0.0;
            }
        }

        // inflow
		if(p->flag4[Im1JK]<0 && (i+p->origin_i>0 || p->periodic1==0))
		{
		a->rhsvec.V[n] -= a->M.s[n]*press(i-1,j,k);
		a->M.s[n] = 0.0;
		}

        // outflow (IO 2): as for the patch outlets, the Dirichlet value of the correction is
        // outflow_pressure() - cell pressure, so that the pressure next to the outflow relaxes to the
        // outflow pressure (B 77 1: hydrostatic from F 60 / F 62). The boundary face velocity is not
        // part of the momentum step (ulast) and not corrected, so the ghost pressure set by
        // pressure_io alone has no effect: with (outflow_pressure - ghost pressure) = 0 the pressure
        // level at the outflow was not held and the water level drifted (outflow 26.10)
        if(p->flag4[Ip1JK]<0 && (i+p->origin_i<p->gknox-1 || p->periodic1==0) && p->IO[Ip1JK]==2)
		{
		a->rhsvec.V[n] -= a->M.n[n]*(outflow_pressure(p,a,i,j,k) - a->press(i,j,k));
		a->M.n[n] = 0.0;
		}

		if(p->flag4[Ip1JK]<0 && (i+p->origin_i<p->gknox-1 || p->periodic1==0))
		{
		a->rhsvec.V[n] -= a->M.n[n]*press(i+1,j,k);
		a->M.n[n] = 0.0;
		}
        
    // ----
		if(p->flag4[IJm1K]<0 && (j+p->origin_j>0 || p->periodic2==0) && p->j_dir==1)
		{
		a->rhsvec.V[n] -= a->M.e[n]*press(i,j-1,k);
		a->M.e[n] = 0.0;
		}
		
		if(p->flag4[IJp1K]<0 && (j+p->origin_j<p->gknoy-1 || p->periodic2==0) && p->j_dir==1)
		{
		a->rhsvec.V[n] -= a->M.w[n]*press(i,j+1,k);
		a->M.w[n] = 0.0;
		}
		
		if(p->flag4[IJKm1]<0 && (k+p->origin_k>0 || p->periodic3==0))
		{
		a->rhsvec.V[n] -= a->M.b[n]*press(i,j,k-1);
		a->M.b[n] = 0.0;
		}
		
		if(p->flag4[IJKp1]<0 && (k+p->origin_k<p->gknoz-1 || p->periodic3==0))
		{
		a->rhsvec.V[n] -= a->M.t[n]*press(i,j,k+1);
		a->M.t[n] = 0.0;
		}
	}
    
  

    // PIC single phase (F 81 1): the pressure in the water only, p = 0 at the free surface
    if(gfm_single(p))
    pic_gfm_matrix(p,a);

    // closed regions (walls up to the lid, closed gates, hollow solids): a pressure level for each one
    // that has none (poisson_regions.h).  Not with the compressible air, W 32: its terms hold the level
    if(p->amr_patch==0 && p->W32==0)
    {
        const int nreg = poisson_regions_pin(p,a);

        // (a count that changes with moving bodies: the first changes only)
        if(nreg!=nregions && ++nregsaid<=10 && p->mpirank==0)
        cout<<"pressure: "<<nreg<<" closed region"<<(nreg==1 ? "" : "s")<<" without an open boundary"
            <<(nreg>0 ? ", the pressure level of each set in one cell" : "")<<endl;

        nregions = nreg;
    }
}
