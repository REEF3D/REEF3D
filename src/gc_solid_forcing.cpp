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
Authors: Hans Bihs, Tobias Martin, Ahmet Soydan
--------------------------------------------------------------------*/

#include"ghostcell.h"
#include"lexer.h"
#include"fdm.h"
#include"forcing_share.h"
#include"solid_forcing_cells.h"
#include<vector>
#include<cstring>
#include<cstdlib>

// what ghostcell::solid_forcing keeps from its last call (REEF3D_SOLID_FORCING_KEEP=0: nothing)
namespace
{
struct solid_forcing_keep
{
    bool on = true, valid = false;
    bool fin = false;       // h1 .. h5 are the whole fields as the last call left them, ghost cells included
    int miss = 0;
    const fdm *owner = nullptr;
    std::vector<double> solid, topo, h1, h2, h3, h4, h5, w1, w2, w3;
    std::vector<int> l1, l2, l3;
    long gen = 0;           // counts the changes of l1 .. l3, w1 .. w3

    solid_forcing_keep()
    {
        if(const char *e=getenv("REEF3D_SOLID_FORCING_KEEP"))
        on = (atoi(e)!=0);
    }
};

solid_forcing_keep sfc;
}

namespace
{
// the call that would follow writes no field: the level sets of the solids and the bed and the Heaviside
// fields are those of the last call (as tested there)
bool solid_forcing_kept(const lexer *p, const fdm *a, long ncell)
{
    const size_t nb = size_t(ncell)*sizeof(double);

    return sfc.on && p->G1==0 && p->amr_patch==0 && sfc.valid && sfc.fin && sfc.owner==a && long(sfc.solid.size())==ncell
        && memcmp(sfc.solid.data(),a->solid.V,nb)==0 && memcmp(sfc.topo.data(),a->topo.V,nb)==0
        && memcmp(sfc.h1.data(),a->fbh1.V,nb)==0 && memcmp(sfc.h2.data(),a->fbh2.V,nb)==0
        && memcmp(sfc.h3.data(),a->fbh3.V,nb)==0 && memcmp(sfc.h4.data(),a->fbh4.V,nb)==0
        && memcmp(sfc.h5.data(),a->fbh5.V,nb)==0;
}
}

// The call that would follow adds no force, writes no field and reads no velocity: no cell has a weight of
// the forcing (no solid and no bed in the grid)
bool ghostcell::solid_forcing_idle(lexer *p, fdm *a)
{
    const bool idle = (do_comms || p->mpi_size==1) && sfc.l1.empty() && sfc.l2.empty() && sfc.l3.empty()
                      && solid_forcing_kept(p,a,long(p->imax)*p->jmax*p->kmax);

    // solid_forcing makes calls between the ranks: all of them leave it out or none does
    if(do_comms && p->mpi_size>1)
    return globalimax(idle ? 0 : 1)==0;

    return idle;
}

bool solid_forcing_cells(lexer *p, fdm *a, const std::vector<int>* (&l)[3], const double* (&w)[3], long &gen)
{
    if(p->mpi_size>1 || (sfc.l1.empty() && sfc.l2.empty() && sfc.l3.empty())
       || !solid_forcing_kept(p,a,long(p->imax)*p->jmax*p->kmax))
    return false;

    l[0] = &sfc.l1; l[1] = &sfc.l2; l[2] = &sfc.l3;
    w[0] = sfc.w1.data(); w[1] = sfc.w2.data(); w[2] = sfc.w3.data();
    gen = sfc.gen;
    return true;
}

void ghostcell::solid_forcing(lexer *p, fdm *a, double alpha, field& uvel, field &vvel, field& wvel,
                              field& fx, field &fy, field &fz)
{
    // The Heaviside fields and the weights of the forcing depend on the level sets of the solids and of
    // the bed and on the grid alone: while these two fields are those of the last call, the values kept
    // from it are written back and the forcing runs over the cells with a weight only. The ghost cells
    // are set as always. Not on the patches of the mesh refinement (they share this object).
    const long ncell = long(p->imax)*p->jmax*p->kmax;
    // (a run on one rank has the exchanges off, do_comms, and is no patch)
    const bool cache = sfc.on && p->G1==0 && p->amr_patch==0 && (do_comms || p->mpi_size==1);

    const size_t nb = size_t(ncell)*sizeof(double);

    const bool same = cache && sfc.valid && sfc.owner==a && long(sfc.solid.size())==ncell
                      && memcmp(sfc.solid.data(),a->solid.V,nb)==0 && memcmp(sfc.topo.data(),a->topo.V,nb)==0;

    // the Heaviside fields are still what the last call left, ghost cells included (no body or structure has
    // written into them since): nothing to write and no ghost cells to set. The ghost cells are an exchange
    // between the ranks: only where that is so on all of them (a bed that moves on one rank, a step that is
    // repeated from its start: the others would not take part)
    bool done = same && sfc.fin
                && memcmp(sfc.h1.data(),a->fbh1.V,nb)==0 && memcmp(sfc.h2.data(),a->fbh2.V,nb)==0
                && memcmp(sfc.h3.data(),a->fbh3.V,nb)==0 && memcmp(sfc.h4.data(),a->fbh4.V,nb)==0
                && memcmp(sfc.h5.data(),a->fbh5.V,nb)==0;

    if(cache && p->mpi_size>1)
    done = globalimax(done ? 0 : 1)==0;

    if(same)
    {
        sfc.miss = 0;

        const double adt = alpha*p->dt;

        if(done)
        {
            for(const int n : sfc.l1)
            fx.V[n] += sfc.w1[n]*(0.0 - uvel.V[n])/adt;

            for(const int n : sfc.l2)
            fy.V[n] += sfc.w2[n]*(0.0 - vvel.V[n])/adt;

            for(const int n : sfc.l3)
            fz.V[n] += sfc.w3[n]*(0.0 - wvel.V[n])/adt;

            return;
        }

        ULOOP
        a->fbh1(i,j,k) = sfc.h1[IJK];

        VLOOP
        a->fbh2(i,j,k) = sfc.h2[IJK];

        WLOOP
        a->fbh3(i,j,k) = sfc.h3[IJK];

        LOOP
        a->fbh4(i,j,k) = sfc.h4[IJK];

        if(p->B21==0 || p->B21==1)
        LOOP
        a->fbh5(i,j,k) = sfc.h5[IJK];

        for(const int n : sfc.l1)
        fx.V[n] += sfc.w1[n]*(0.0 - uvel.V[n])/adt;

        for(const int n : sfc.l2)
        fy.V[n] += sfc.w2[n]*(0.0 - vvel.V[n])/adt;

        for(const int n : sfc.l3)
        fz.V[n] += sfc.w3[n]*(0.0 - wvel.V[n])/adt;

        start1(p,a->fbh1,10);
        start2(p,a->fbh2,11);
        start3(p,a->fbh3,12);
        start4(p,a->fbh4,40);

        // the fields as they are now, for the comparison of the next call (their values in the
        // cells of the loops are those kept so far)
        sfc.h1.assign(a->fbh1.V,a->fbh1.V+ncell);
        sfc.h2.assign(a->fbh2.V,a->fbh2.V+ncell);
        sfc.h3.assign(a->fbh3.V,a->fbh3.V+ncell);
        sfc.h4.assign(a->fbh4.V,a->fbh4.V+ncell);
        sfc.h5.assign(a->fbh5.V,a->fbh5.V+ncell);
        sfc.fin = true;
        return;
    }

    // a moving bed or solid: after three calls in a row with new level sets nothing is kept any more
    const bool rec = cache && sfc.miss<3;

    if(cache)
    {
        sfc.valid = false;
        sfc.fin = false;
        ++sfc.miss;
    }

    if(rec)
    {
        sfc.w1.assign(size_t(ncell),0.0);
        sfc.w2.assign(size_t(ncell),0.0);
        sfc.w3.assign(size_t(ncell),0.0);
    }
    
     // Reset heaviside field
    ULOOP
    a->fbh1(i,j,k) = 0.0;

    VLOOP
    a->fbh2(i,j,k) = 0.0;
    
    WLOOP
    a->fbh3(i,j,k) = 0.0;

    LOOP
    a->fbh4(i,j,k) = 0.0;

    // no halo update of the zeroed fields: fbh is built from the interior values below,
    // the halos are set once at the end

// Calculate forcing fields
    double H,Ht, uf, vf, wf;
	double nx, ny, nz,norm ;
	double psi, phival_sf;
    double dirac;

    // combined solid/topo level set as in Hsolidface: a level set that is not read (solidread==0 or
    // topoforcing==0) does not take part (the solid field is 0 without solids: MIN(0, topo) put every
    // fluid cell within psi of the bed under the full no-slip forcing)
    auto sf_phi = [&](double phis, double phit)
    {
        if(p->topoforcing>0 && p->solidread>0)
        return MIN(phis,phit);
        if(p->topoforcing>0)
        return phit;
        return phis;
    };
    // normal from the topo level set where it is the closer (or only) boundary
    auto sf_topo_normal = [&](double phis, double phit)
    {
        return p->topoforcing>0 && (p->solidread==0 || phis>=phit);
    };
    
    // the normal of the surface at face d (0 u, 1 v, 2 w) of cell (i,j,k): the mean of the gradients of the
    // two cells of the face, as X 14 2 for the 6DOF bodies. The gradient of cell (i,j,k) alone lies half a
    // cell off the face: the two sides of a symmetric structure were forced with different weights
    auto sf_face_normal = [&](field &ls, int d, double &nx, double &ny, double &nz)
    {
        const int ii = i + (d==0), jj = j + (d==1), kk = k + (d==2);

        nx = -0.5*((ls(i+1,j,k) - ls(i-1,j,k))/(2.0*p->DXN[IP]) + (ls(ii+1,jj,kk) - ls(ii-1,jj,kk))/(2.0*p->DXN[ii+marge]));
        ny = -0.5*((ls(i,j+1,k) - ls(i,j-1,k))/(2.0*p->DYN[JP]) + (ls(ii,jj+1,kk) - ls(ii,jj-1,kk))/(2.0*p->DYN[jj+marge]));
        nz = -0.5*((ls(i,j,k+1) - ls(i,j,k-1))/(2.0*p->DZN[KP]) + (ls(ii,jj,kk+1) - ls(ii,jj,kk-1))/(2.0*p->DZN[kk+marge]));
    };

    // D 1 2: the static solids and the bed are walls of the pressure projection with the open
    // fractions of the cell faces (solid_aperture.h) instead of the direct forcing: no force here.
    // A closed face has the velocity 0 (pjm_corr::rhs) and is a wall for the diffusion and the wall
    // law (the flags DF, ghostcell::solid_forcing_flag_update); an open face is a face of the fluid.
    // The forcing on the open faces next to the wall took the predictor off a gradient field, which
    // the projection cannot take out again (still water on a beach: an air flow of 5e-4 m/s along
    // the shore line, 2.5e-6 m/s without), and held the fluid of the cut cells along a wall back (a
    // film of water on a baffle when the free surface fell, and a jet of 1.1 m/s beside it).
    // The Heaviside fields fbh (particles, level set of the direct forcing) are set as before
    const bool walls = p->D1==2;

    // no solids and no bed of the direct forcing: H is 0 in every cell (Hsolidface), no force, and the
    // Heaviside fields stay the zero they have been reset to
    const bool solids = p->topoforcing>0 || p->solidread>0;

    if(p->B21==0)
    {
        
    if(solids)
    ULOOP
    {
        uf = 0.0;
        H = Hsolidface(p,a,1,0,0);
       
        if(!walls)
        {const double wgt = H; fx(i,j,k) += wgt*(uf - uvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w1[IJK] = wgt;}   
        a->fbh1(i,j,k) = min(a->fbh1(i,j,k) + H, 1.0); 
    }
    
    if(solids)
    VLOOP
    {
        vf = 0.0;
        H = Hsolidface(p,a,0,1,0);
       
        if(!walls)
        {const double wgt = H; fy(i,j,k) += wgt*(vf - vvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w2[IJK] = wgt;}
        a->fbh2(i,j,k) = min(a->fbh2(i,j,k) + H, 1.0); 
    }
    
    if(solids)
    WLOOP
    {
        wf = 0.0;
        H = Hsolidface(p,a,0,0,1);

        if(!walls)
        {const double wgt = H; fz(i,j,k) += wgt*(wf - wvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w3[IJK] = wgt;}
        a->fbh3(i,j,k) = min(a->fbh3(i,j,k) + H, 1.0); 
    }
    
    if(solids)
    LOOP
    {
        H = Hsolidface(p,a,0,0,0);
        a->fbh4(i,j,k) = min(a->fbh4(i,j,k) + H, 1.0); 
    }
    	
    psi = 1.1*(1.0/3.0)*(p->DXN[IP]+p->DYN[JP]+p->DZN[KP]);

    if (p->j_dir==0)
    psi = 1.1*(1.0/2.0)*(p->DXN[IP] + p->DZN[KP]); 

    LOOP
    {
        dirac = 0.0;
        if(fabs(sf_phi(a->solid(i,j,k),a->topo(i,j,k)))<psi)
        dirac = (0.5/psi)*(1.0 + cos((PI*(sf_phi(a->solid(i,j,k),a->topo(i,j,k))))/psi));
        
        a->fbh5(i,j,k) = 1.0-MIN(dirac,1.0);
    }
    
    }
    
    // ----------------------------------------------
    // Construct solid heaviside function | no-slip
    // direct forcing of solids: independent of the wall ghost-cell condition B 20
    // (the former B 20 1 block was an identical copy, B 20 3/4 had no forcing at all)
    if(p->B21==1)
    {
        
    if(solids)
    ULOOP
    {
        uf = 0.0;
        
		// Normal vectors calculation 
        if(sf_topo_normal(0.5*(a->solid(i,j,k) + a->solid(i+1,j,k)), 0.5*(a->topo(i,j,k) + a->topo(i+1,j,k))))
        {
		sf_face_normal(a->topo,0,nx,ny,nz);
        }
        
        if(!sf_topo_normal(0.5*(a->solid(i,j,k) + a->solid(i+1,j,k)), 0.5*(a->topo(i,j,k) + a->topo(i+1,j,k))))
        {
		sf_face_normal(a->solid,0,nx,ny,nz);
        }

		norm = sqrt(nx*nx + ny*ny + nz*nz);
                
		nx /= norm > 1.0e-20 ? norm : 1.0e20;
		ny /= norm > 1.0e-20 ? norm : 1.0e20;
		nz /= norm > 1.0e-20 ? norm : 1.0e20;

		H = Hsolidface(p,a,1,0,0);
	    Ht = Hsolidface_t(p,a,1,0,0);
	
		// Level set function
		phival_sf = sf_phi(0.5*(a->solid(i,j,k) + a->solid(i+1,j,k)), 0.5*(a->topo(i,j,k) + a->topo(i+1,j,k))); 
        

		// Construct the field around the solid body to adjust the tangential velocity and calculate forcing
        if(!walls)
        {
		// X 46 2: the share continuous across the surface (forcing_share.h)
		if(p->X46==2)
		{const double wgt = forcing_weight_smooth(H,fabs(nx),phival_sf,forcing_psi(p,i,j,k)); fx(i,j,k) += wgt*(uf - uvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w1[IJK] = wgt;}

		if(p->X46!=2 && phival_sf<0.0)
		{const double wgt = H; fx(i,j,k) += wgt*(uf - uvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w1[IJK] = wgt;} 

		if(p->X46!=2 && phival_sf>=0.0)
		{const double wgt = fabs(nx)*H; fx(i,j,k) += wgt*(uf - uvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w1[IJK] = wgt;}
        }


        a->fbh1(i,j,k) = min(a->fbh1(i,j,k) + H, 1.0); 
    }
    
    if(solids)
    VLOOP
    {
        vf = 0.0;
    
		// Normal vectors calculation 
		if(sf_topo_normal(0.5*(a->solid(i,j,k) + a->solid(i,j+1,k)), 0.5*(a->topo(i,j,k) + a->topo(i,j+1,k))))
        {
		sf_face_normal(a->topo,1,nx,ny,nz);
        }
        
        if(!sf_topo_normal(0.5*(a->solid(i,j,k) + a->solid(i,j+1,k)), 0.5*(a->topo(i,j,k) + a->topo(i,j+1,k))))
        {
		sf_face_normal(a->solid,1,nx,ny,nz);
        }

		norm = sqrt(nx*nx + ny*ny + nz*nz);
                
		nx /= norm > 1.0e-20 ? norm : 1.0e20;
		ny /= norm > 1.0e-20 ? norm : 1.0e20;
		nz /= norm > 1.0e-20 ? norm : 1.0e20;

        
         H = Hsolidface(p,a,0,1,0);
		Ht = Hsolidface_t(p,a,0,1,0);
		
      
		//Level set function
		phival_sf = sf_phi(0.5*(a->solid(i,j,k) + a->solid(i,j+1,k)), 0.5*(a->topo(i,j,k) + a->topo(i,j+1,k)));
	  
		//Construct the field around the solid body to adjust the tangential velocity and calculate forcing
        if(!walls)
        {
		// X 46 2: the share continuous across the surface (forcing_share.h)
		if(p->X46==2)
		{const double wgt = forcing_weight_smooth(H,fabs(ny),phival_sf,forcing_psi(p,i,j,k)); fy(i,j,k) += wgt*(vf - vvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w2[IJK] = wgt;}

		if(p->X46!=2 && phival_sf<0.0)
		{const double wgt = H; fy(i,j,k) += wgt*(vf - vvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w2[IJK] = wgt;} 

		if(p->X46!=2 && phival_sf>=0.0)
		{const double wgt = fabs(ny)*H; fy(i,j,k) += wgt*(vf - vvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w2[IJK] = wgt;}
        }

	  
        a->fbh2(i,j,k) = min(a->fbh2(i,j,k) + H , 1.0); 
    }
	
    if(solids)
    WLOOP
    {
        wf = 0.0;
        
		// Normal vectors calculation 
		if(sf_topo_normal(0.5*(a->solid(i,j,k) + a->solid(i,j,k+1)), 0.5*(a->topo(i,j,k) + a->topo(i,j,k+1))))
        {
		sf_face_normal(a->topo,2,nx,ny,nz);
        }
        
        if(!sf_topo_normal(0.5*(a->solid(i,j,k) + a->solid(i,j,k+1)), 0.5*(a->topo(i,j,k) + a->topo(i,j,k+1))))
        {
		sf_face_normal(a->solid,2,nx,ny,nz);
        }

		norm = sqrt(nx*nx + ny*ny + nz*nz);
                
		nx /= norm > 1.0e-20 ? norm : 1.0e20;
		ny /= norm > 1.0e-20 ? norm : 1.0e20;
		nz /= norm > 1.0e-20 ? norm : 1.0e20;

        
         H = Hsolidface(p,a,0,0,1);
		Ht = Hsolidface_t(p,a,0,0,1);


		// Level set function
		phival_sf = sf_phi(0.5*(a->solid(i,j,k) + a->solid(i,j,k+1)), 0.5*(a->topo(i,j,k) + a->topo(i,j,k+1)));
		
		// Construct the field around the solid body to adjust the tangential velocity and calculate forcing

        if(!walls)
        {
		// X 46 2: the share continuous across the surface (forcing_share.h)
		if(p->X46==2)
		{const double wgt = forcing_weight_smooth(H,fabs(nz),phival_sf,forcing_psi(p,i,j,k)); fz(i,j,k) += wgt*(wf - wvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w3[IJK] = wgt;}

		if(p->X46!=2 && phival_sf<0.0)
		{const double wgt = H; fz(i,j,k) += wgt*(wf - wvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w3[IJK] = wgt;} 

		if(p->X46!=2 && phival_sf>=0.0)
		{const double wgt = fabs(nz)*H; fz(i,j,k) += wgt*(wf - wvel(i,j,k))/(alpha*p->dt); if(rec) sfc.w3[IJK] = wgt;}
        }
	
    
        a->fbh3(i,j,k) = min(a->fbh3(i,j,k) + H , 1.0); 
    }
    
    if(solids)
    LOOP
    {
        H = Hsolidface(p,a,0,0,0);
		Ht = Hsolidface_t(p,a,0,0,0);
        a->fbh4(i,j,k) = min(a->fbh4(i,j,k) + H, 1.0); 
    }
    
    //double psi;
	
    psi = 1.1*(1.0/3.0)*(p->DXN[IP]+p->DYN[JP]+p->DZN[KP]);

    if (p->j_dir==0)
    psi = 1.1*(1.0/2.0)*(p->DXN[IP] + p->DZN[KP]); 

    
    LOOP
    {
        dirac = 0.0;
        if(fabs(sf_phi(a->solid(i,j,k),a->topo(i,j,k)))<psi)
        dirac = (0.5/psi)*(1.0 + cos((PI*(sf_phi(a->solid(i,j,k),a->topo(i,j,k))))/psi));
        
        a->fbh5(i,j,k) =  1.0-MIN(dirac,1.0);
    }
	
	}
    
    



    if(rec)
    {
        sfc.h1.assign(a->fbh1.V,a->fbh1.V+ncell);
        sfc.h2.assign(a->fbh2.V,a->fbh2.V+ncell);
        sfc.h3.assign(a->fbh3.V,a->fbh3.V+ncell);
        sfc.h4.assign(a->fbh4.V,a->fbh4.V+ncell);
        sfc.h5.assign(a->fbh5.V,a->fbh5.V+ncell);
        sfc.solid.assign(a->solid.V,a->solid.V+ncell);
        sfc.topo.assign(a->topo.V,a->topo.V+ncell);

        sfc.l1.clear(); sfc.l2.clear(); sfc.l3.clear();

        ULOOP
        if(sfc.w1[IJK]!=0.0)
        sfc.l1.push_back(IJK);

        VLOOP
        if(sfc.w2[IJK]!=0.0)
        sfc.l2.push_back(IJK);

        WLOOP
        if(sfc.w3[IJK]!=0.0)
        sfc.l3.push_back(IJK);

        sfc.owner = a;
        sfc.valid = true;
        ++sfc.gen;
    }

    start1(p,a->fbh1,10);
    start2(p,a->fbh2,11);
    start3(p,a->fbh3,12);
    start4(p,a->fbh4,40);

    // fx/fy/fz: only the interior is applied to the velocities (momentum_forcing_start)
}

