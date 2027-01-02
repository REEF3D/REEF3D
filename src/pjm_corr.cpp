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

#include"pjm_corr.h"
#include"pic_gfm.h"
#include"solid_closed.h"
#include"forcing_share.h"
#include"solid_aperture.h"
#include"lexer.h"
#include"cfd_share.h"
#include"cfd_ghost_device.h"
#include"fdm.h" 
#include"ghostcell.h"
#include"poisson.h"
#include"solver.h"
#include"momentum.h"
#include"ioflow.h"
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
#include"CPM.h"
#include"rheology_cfd_3phase.h"
#include"cfd_device.h"
#include"face_density.h"
#include"cfd_rowloop.h"
#include"pjm_corr_device.h"
#include"idiff2_FS_device.h"
#include<array>
#include<vector>

// REEF3D_CFD_DEVICE_TIME=1: where the time of the projection goes (rank 0, at the steps of P 12)
namespace
{
    enum {PT_SETUP, PT_RHS, PT_MATRIX, PT_SOLVE, PT_PRESS, PT_VEL, PT_N};
    double prjt[PT_N] = {};
    double prjt0 = 0.0;
    long prjn = 0;

    inline void prj_lap(int k)
    {
        if(!cfd_device_clock::on())
        return;

        const double t = cfd_device_clock::now();
        prjt[k] += t-prjt0;
        prjt0 = t;
    }
}
 
pjm_corr::pjm_corr(lexer* p, fdm *a, ghostcell *pgc, heat *&pheat, concentration *&pconc) : pcorr(p), pn(p), pressure_reference(p), facedens(*new face_density)
{
    comp_ini(p);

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
    
    
    gcval_press=40;  
	
	gcval_u=7;
	gcval_v=8;
	gcval_w=9;
}

pjm_corr::~pjm_corr()
{
    if(face_density::current==&facedens)
    face_density::current = nullptr;

    delete &facedens;
}

void pjm_corr::start(fdm* a,lexer*p, poisson* ppois,solver* psolv, ghostcell* pgc, ioflow *pflow, field& uvel, field& vvel, field& wvel, double alpha)
{
    if(p->mpirank==0 && (p->count%p->P12==0))
    cout<<".";
    
    starttime=pgc->timer();
    if(cfd_device_clock::on())
    prjt0 = cfd_device_clock::now();

    // N 60: rows, solve and correction on the device
    const bool ondev = device_start(a,p,ppois,pgc,uvel,vvel,wvel,alpha);

    if(!ondev)
    {
    amr_prepare(p,a,ppois,pgc,uvel,vvel,wvel,alpha);

    psolv->start(p,a,pgc,pcorr,a->rhsvec,5);
    prj_lap(PT_SOLVE);

    amr_finish(p,a,pgc,uvel,vvel,wvel,alpha);
    }

    p->poissoniter=p->solveriter;

    // poissontime: all projections of the step (the driver prints the sum and resets it)
    const double ptime=pgc->timer()-starttime;
	p->poissontime+=ptime;

    if(cfd_device_clock::on())
    {
        ++prjn;

        if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
        {
            cout<<"N 60 time projection: per step velocity setup "<<prjt[PT_SETUP]/double(prjn)<<" + right-hand side "<<prjt[PT_RHS]/double(prjn)
                <<" + matrix "<<prjt[PT_MATRIX]/double(prjn)<<" + solve "<<prjt[PT_SOLVE]/double(prjn)
                <<" + pressure update "<<prjt[PT_PRESS]/double(prjn)<<" + velocity correction "<<prjt[PT_VEL]/double(prjn)<<" s"<<endl;

            for(int q=0; q<PT_N; ++q)
            prjt[q] = 0.0;
            prjn = 0;
        }
    }

	if(p->mpirank==0 && (p->count%p->P12==0))
	cout<<"piter: "<<p->solveriter<<"  ptime: "<<setprecision(3)<<ptime<<endl;
}

static void body_press_extend(lexer*, fdm*, ghostcell*, int);

static bool body_press_on(const lexer *p)
{
    return p->X10>0 && p->X198==0 && (p->X49>0 || p->N40==5 || p->N40==6);
}

// The projection on the device (pjm_corr_device.h): the host sets the ghost cells of the velocities
// before, and the reference of the pressure with its ghost cells after. false: nothing is changed but
// the ghost cells of the velocities, and the projection of the host runs
bool pjm_corr::device_start(fdm *a, lexer *p, poisson *ppois, ghostcell *pgc, field &uvel, field &vvel, field &wvel, double alpha)
{
    // velocities the diffusion holds on the device come to the host wherever the projection of the host runs
    if(pdevoff)
    {
    idiff2_FS_device::flush_held();
    return false;
    }

    if(pdev==nullptr)
    {
        if(!pjm_corr_device::use(p,pd))
        {
        pdevoff = true;
        idiff2_FS_device::flush_held();
        return false;
        }

        pdev = new pjm_corr_device(p);
    }

    // velocities held on the device with their ghost cells: the kernel sets those of the projection too
    // (pjm_corr_device::rows)
    idiff2_FS_device *hd = idiff2_FS_device::holding(uvel.V,vvel.V,wvel.V);

    if(hd==nullptr || !hd->device_ghosts() || pdev->check())
    {
    if(hd!=nullptr && hd->device_ghosts())
    hd->flush();

    vel_setup(p,a,pgc,uvel,vvel,wvel,alpha);
    }
    // D 1 2: the open fractions of the faces at the solids and the bed
    solid_aperture_update(p,a,pgc);
    prj_lap(PT_SETUP);

    if(!pdev->rows(p,a,pgc,uvel,vvel,wvel,alpha))
    {
    pdevoff = true;
    idiff2_FS_device::flush_held();
    return false;
    }
    prj_lap(PT_MATRIX);

    // REEF3D_CFD_DEVICE_PCHECK=1: the matrix and the right-hand side of the host against the rows
    if(pdev->check())
    {
        rhs(p,a,pgc,uvel,vvel,wvel,alpha);

        if(facedens.ensure(p,a,pd))
        {
        facedens.valid = true;
        facedens.owner = a;
        }
        face_density::current = &facedens;
        ppois->start(p,a,pcorr);
        facedens.drop();
        face_density::current = nullptr;

        pdev->compare(p,a);
        prj_lap(PT_RHS);
    }

    int it = 0;
    double rel = 1.0;

    if(!pdev->solve(p,a,pgc,uvel,vvel,wvel,alpha,it,rel))
    {
    pdevoff = true;
    idiff2_FS_device::flush_held();
    return false;
    }
    prj_lap(PT_SOLVE);

    p->solveriter = it;
    p->final_res = rel;

    // (the single phase: the pressure is 0 at the free surface, as in amr_finish)
    if(!gfm_single(p))
    reference_start(p,a,pgc);
    cfd_host_start4(p,pgc,a->press,gcval_press);

    // D 1 2: the pressure of the cells inside the solids from the fluid
    solid_press_extend(p,a,pgc,a->press,gcval_press);

    // (the pressure inside the floating bodies, as in amr_finish)
    if(body_press_on(p))
    body_press_extend(p,a,pgc,gcval_press);
    prj_lap(PT_PRESS);

    return true;
}

// the parts of start before and after the solve (mesh refinement, cfd_amr: the composite solve of
// all grids in between)
void pjm_corr::amr_prepare(lexer *p, fdm *a, poisson *ppois, ghostcell *pgc, field &uvel, field &vvel, field &wvel, double alpha)
{
    // W 32: the pressure at the start of the step, the reference of the compressibility terms. SSP
    // Runge-Kutta and N 40 5: the first stage (alpha 1). N 40 6: the half step (alpha 1/2); the full
    // step (alpha 1) keeps p(n), its pressure is p(n+1/2) of the half step
    if(p->W32>0 && fabs(alpha-(p->N40==6 ? 0.5 : 1.0))<1.0e-12)
    LOOP
    pn(i,j,k) = a->press(i,j,k);

	vel_setup(p,a,pgc,uvel,vvel,wvel,alpha);	

    // D 1 2: the open fractions of the faces at the solids and the bed
    solid_aperture_update(p,a,pgc);
    prj_lap(PT_SETUP);

    rhs(p,a,pgc,uvel,vvel,wvel,alpha);
    prj_lap(PT_RHS);

    // the density of the faces once for the matrix and the velocity correction
    // the arrays of the pressure gradient of this step if the level set is still that one
    if(facedens.ensure(p,a,pd))
    {
    facedens.valid = true;
    facedens.owner = a;
    }
    face_density::current = &facedens;
    
    ppois->start(p,a,pcorr);

    if(p->W32>0)
    comp_terms(p,a,uvel,vvel,wvel,alpha);
    prj_lap(PT_MATRIX);
}

// The pressure of the cells with their centre inside a floating body from the cells outside next to them, with the
// hydrostatic difference, two layers.  It is no pressure of the fluid, but the predictor of the next step takes it, and
// the fluid gets it when the hull leaves the cell.
//   A cell with small open shares of its faces (X 49): the correction that takes the rest of its divergence through them
//   is the larger the smaller they are, and the pressure adds the corrections up from step to step.  A box of density
//   500 floating in a collapsing column of water (0.3 m): 3e6 Pa in the hull, where the water had 3e3, shocks at every
//   cell the hull left, 500 m/s after 0.23 s.  Only the cells with small shares, up to 0.5: the same later.  The open
//   projection (X 49 0) as well: 1200 m/s after 0.23 s.
//   A cell with all its faces closed (the row 1 x = 0 of poisson_pcorr) kept the pressure of the last step in which it
//   was open, or 0, while the pressure of a closed tank moves by a constant (a box in a tank under one patch, G 7 1).
static void body_press_extend(lexer *p, fdm *a, ghostcell *pgc, int gcval)
{
    int i,j,k;
    const double unset = 1.0e30;
    const bool single = gfm_single(p);

    std::vector<std::array<int,3>> cell;
    int b[6] = {0,p->knox,0,p->knoy,0,p->knoz};
    // (N 60: only around the hull)
    if(p->N60>0 && p->mpi_size==1 && p->amr_patch==0)
    cfd_body_box::hull(a->fb.V,b);

    for(i=b[0]; i<b[1]; ++i)
    for(j=b[2]; j<b[3]; ++j)
    for(k=b[4]; k<b[5]; ++k)
    PCHECK
    if(a->fb(i,j,k)<0.0 && (!single || pic_gfm_water(p,a,i,j,k)))
    cell.push_back({i,j,k});

    // (level 0: all ranks together, the halo updates below are collective)
    if((p->amr_patch==0 ? pgc->globalisum((int)cell.size()) : (int)cell.size())==0)
    return;

    std::vector<double> old(cell.size()), val(cell.size());
    for(size_t q=0; q<cell.size(); ++q)
    {
        double &pr = a->press(cell[q][0],cell[q][1],cell[q][2]);
        old[q] = pr;
        pr = unset;
    }

    const int di[6] = {-1,1,0,0,0,0}, dj[6] = {0,0,-1,1,0,0}, dk[6] = {0,0,0,0,-1,1};
    const int marge = increment::marge;

    for(int layer=0; layer<2; ++layer)
    {
        cfd_host_start4(p,pgc,a->press,gcval);

        for(size_t q=0; q<cell.size(); ++q)
        {
            i = cell[q][0];
            j = cell[q][1];
            k = cell[q][2];
            val[q] = a->press(i,j,k);
            if(val[q]<0.5*unset)
            continue;

            double sum=0.0;
            int num=0;
            for(int m=0; m<6; ++m)
            {
                const int i1=i+di[m], j1=j+dj[m], k1=k+dk[m];
                if((p->j_dir==0 && dj[m]!=0) || p->flag4[(i1-p->imin)*p->jmax*p->kmax + (j1-p->jmin)*p->kmax + k1-p->kmin]<=0
                   || (p->amr_patch>0 && (i1<0 || i1>=p->knox || j1<0 || j1>=p->knoy || k1<0 || k1>=p->knoz))
                   || a->press(i1,j1,k1)>=0.5*unset || (single && !pic_gfm_water(p,a,i1,j1,k1)))
                continue;

                sum += a->press(i1,j1,k1) + 0.5*(a->ro(i,j,k)+a->ro(i1,j1,k1))
                     *(p->W20*(p->XP[i+marge]-p->XP[i1+marge]) + p->W21*(p->YP[j+marge]-p->YP[j1+marge]) + p->W22*(p->ZP[k+marge]-p->ZP[k1+marge]));
                ++num;
            }
            if(num>0)
            val[q] = sum/double(num);
        }

        for(size_t q=0; q<cell.size(); ++q)
        a->press(cell[q][0],cell[q][1],cell[q][2]) = val[q];
    }

    // deeper inside: as before
    for(size_t q=0; q<cell.size(); ++q)
    if(val[q]>=0.5*unset)
    a->press(cell[q][0],cell[q][1],cell[q][2]) = old[q];

    cfd_host_start4(p,pgc,a->press,gcval);
}

void pjm_corr::amr_finish(lexer *p, fdm *a, ghostcell *pgc, field &uvel, field &vvel, field &wvel, double alpha)
{
    pgc->start4(p,pcorr,gcval_press);
    presscorr(p,a,uvel,vvel,wvel,pcorr,alpha);

    // PIC single phase (F 81 1): the pressure is 0 at the free surface, no reference
    if(!gfm_single(p))
    reference_start(p,a,pgc);
	pgc->start4(p,a->press,gcval_press);

    // D 1 2: the pressure of the cells inside the solids from the fluid
    solid_press_extend(p,a,pgc,a->press,gcval_press);

    // (not with X 198: the bodies take their motion from the predicted velocity inside the hull, and the pressure there
    // is part of it.  Not with the stages of N 40 2, 3, 4 and the open projection: the light box stopped with them all the
    // same, later, and a swimming fish was 7 % slower, further from X 198 2)
    if(body_press_on(p))
    body_press_extend(p,a,pgc,gcval_press);

    prj_lap(PT_PRESS);

    // mesh refinement: the cells around the grids may have been filled since amr_prepare
    if(p->G1>0 && !facedens.made(p,a))
    facedens.drop();
    
	ucorr(p,a,uvel,alpha);
	vcorr(p,a,vvel,alpha);
	wcorr(p,a,wvel,alpha);

    facedens.drop();
    face_density::current = nullptr;
    prj_lap(PT_VEL);
}

void pjm_corr::ucorr(lexer* p, fdm* a, field& uvel,double alpha)
{
    if(correct_rows(p,a,0,uvel,alpha))
    return;

    // PIC single phase (F 81 1): the gradient of the ghost fluid method at the free surface; X 49 as below, the
    // open share of the face as in the matrix (poisson_pcorr)
    if(gfm_single(p))
    {
    ULOOP
    if(!solid_face_closed(p,a,i,j,k,1,0,0))
    {
    const double g = pic_gfm_grad(p,a,pcorr,i,j,k,1,0,0,p->DXP[IP]);
    if(g!=0.0)
	uvel(i,j,k) -= (p->X49>0 ? forcing_open_face(p,a,i,j,k,0) : 1.0)*alpha*p->dt*CPOR1*PORVAL1*g/pd->roface(p,a,1,0,0);
    }
    return;
    }

    // X 49: the share of the face taken by the direct forcing is not corrected (forcing_share.h)
    if(p->X49>0)
    {
    ULOOP
    if(!solid_face_closed(p,a,i,j,k,1,0,0))
	uvel(i,j,k) -= forcing_open_face(p,a,i,j,k,0)*alpha*p->dt*CPOR1*PORVAL1*((pcorr(i+1,j,k)-pcorr(i,j,k))
	/(p->DXP[IP]*((facedens.ok(a) && face_density::has(p,i,j,k)) ? facedens.rx[IJK] : pd->roface(p,a,1,0,0))));
    return;
    }

	ULOOP
    if(!solid_face_closed(p,a,i,j,k,1,0,0))
	uvel(i,j,k) -= alpha*p->dt*CPOR1*PORVAL1*((pcorr(i+1,j,k)-pcorr(i,j,k))
	/(p->DXP[IP]*((facedens.ok(a) && face_density::has(p,i,j,k)) ? facedens.rx[IJK] : pd->roface(p,a,1,0,0))));
}

void pjm_corr::vcorr(lexer* p, fdm* a, field& vvel,double alpha)
{
    if(p->j_dir==1 && correct_rows(p,a,1,vvel,alpha))
    return;

    if(gfm_single(p))
    {
    if(p->j_dir==1)
    VLOOP
    if(!solid_face_closed(p,a,i,j,k,0,1,0))
    {
    const double g = pic_gfm_grad(p,a,pcorr,i,j,k,0,1,0,p->DYP[JP]);
    if(g!=0.0)
	vvel(i,j,k) -= (p->X49>0 ? forcing_open_face(p,a,i,j,k,1) : 1.0)*alpha*p->dt*CPOR2*PORVAL2*g/pd->roface(p,a,0,1,0);
    }
    return;
    }

    if(p->X49>0)
    {
    if(p->j_dir==1)
	VLOOP
    if(!solid_face_closed(p,a,i,j,k,0,1,0))
	vvel(i,j,k) -= forcing_open_face(p,a,i,j,k,1)*alpha*p->dt*CPOR2*PORVAL2*((pcorr(i,j+1,k)-pcorr(i,j,k))
	/(p->DYP[JP]*((facedens.ok(a) && face_density::has(p,i,j,k)) ? facedens.ry[IJK] : pd->roface(p,a,0,1,0))));
    return;
    }

    if(p->j_dir==1)
	VLOOP
    if(!solid_face_closed(p,a,i,j,k,0,1,0))
	vvel(i,j,k) -= alpha*p->dt*CPOR2*PORVAL2*((pcorr(i,j+1,k)-pcorr(i,j,k))
	/(p->DYP[JP]*((facedens.ok(a) && face_density::has(p,i,j,k)) ? facedens.ry[IJK] : pd->roface(p,a,0,1,0))));
}

void pjm_corr::wcorr(lexer* p, fdm* a, field& wvel,double alpha)
{
    if(correct_rows(p,a,2,wvel,alpha))
    return;

    if(gfm_single(p))
    {
    WLOOP
    if(!solid_face_closed(p,a,i,j,k,0,0,1))
    {
    const double g = pic_gfm_grad(p,a,pcorr,i,j,k,0,0,1,p->DZP[KP]);
    if(g!=0.0)
	wvel(i,j,k) -= (p->X49>0 ? forcing_open_face(p,a,i,j,k,2) : 1.0)*alpha*p->dt*CPOR3*PORVAL3*g/pd->roface(p,a,0,0,1);
    }
    return;
    }

    if(p->X49>0)
    {
    WLOOP
    if(!solid_face_closed(p,a,i,j,k,0,0,1))
	wvel(i,j,k) -= forcing_open_face(p,a,i,j,k,2)*alpha*p->dt*CPOR3*PORVAL3*((pcorr(i,j,k+1)-pcorr(i,j,k))
	/(p->DZP[KP]*((facedens.ok(a) && face_density::has(p,i,j,k)) ? facedens.rz[IJK] : pd->roface(p,a,0,0,1))));
    return;
    }

	WLOOP
    if(!solid_face_closed(p,a,i,j,k,0,0,1))
	wvel(i,j,k) -= alpha*p->dt*CPOR3*PORVAL3*((pcorr(i,j,k+1)-pcorr(i,j,k))
	/(p->DZP[KP]*((facedens.ok(a) && face_density::has(p,i,j,k)) ? facedens.rz[IJK] : pd->roface(p,a,0,0,1))));
}

void pjm_corr::presscorr(lexer* p, fdm* a, field& uvel, field& vvel, field& wvel, field& pcorr, double alpha)
{
    // PIC single phase (F 81 1): 0 in the air (the gradients of the ghost fluid method do not use
    // the pressure there, pic_gfm_grad)
    if(gfm_single(p))
    {
    // (F 41 2: the pressure of the air pocket of the cell, pic_gfm_air)
    LOOP
    a->press(i,j,k) = pic_gfm_water(p,a,i,j,k) ? a->press(i,j,k) + pcorr(i,j,k) : pic_gfm_air(p,i,j,k);
    return;
    }

    cfd_rows(p,3).add(a->press.V,1.0,pcorr.V);
}
 
void pjm_corr::rhs(lexer *p, fdm* a, ghostcell *pgc, field &u, field &v, field &w,double alpha)
{
	
    // (rhsvec: every row is set below)
    cfd_rows(p,3).set(pcorr.V,0.0);
    
    pgc->start4(p,pcorr,1);

    // D 32: the faces closed in the solids (solid_closed.h) take no flux.  The forcing left the
    // share 1-H of the velocity there (H < 1 within the smoothing width of the solid surface) and
    // the next predictor would add the pressure gradient across the closed face: set to 0
    if(solid_walls(p))
    LOOP
    {
        if(p->flag4[Ip1JK]>0 && solid_face_closed(p,a,i,j,k,1,0,0))
        u(i,j,k) = 0.0;
        if(p->flag4[Im1JK]>0 && solid_face_closed(p,a,i,j,k,-1,0,0))
        u(i-1,j,k) = 0.0;

        if(p->j_dir==1)
        {
        if(p->flag4[IJp1K]>0 && solid_face_closed(p,a,i,j,k,0,1,0))
        v(i,j,k) = 0.0;
        if(p->flag4[IJm1K]>0 && solid_face_closed(p,a,i,j,k,0,-1,0))
        v(i,j-1,k) = 0.0;
        }

        if(p->flag4[IJKp1]>0 && solid_face_closed(p,a,i,j,k,0,0,1))
        w(i,j,k) = 0.0;
        if(p->flag4[IJKm1]>0 && solid_face_closed(p,a,i,j,k,0,0,-1))
        w(i,j,k-1) = 0.0;
    }

    // D 1 2: the fluxes through the open fractions of the faces (solid_aperture.h); the faces at the
    // edges of the domain are whole
    if(p->D1==2 && solid_walls(p))
    {
    count=0;
    LOOP
    {
    const double Ae = p->flag4[Ip1JK]>0 ? a->apx(i,j,k) : 1.0;
    const double Aw = p->flag4[Im1JK]>0 ? a->apx(i-1,j,k) : 1.0;
    const double An = (p->j_dir==1 && p->flag4[IJp1K]>0) ? a->apy(i,j,k) : 1.0;
    const double As = (p->j_dir==1 && p->flag4[IJm1K]>0) ? a->apy(i,j-1,k) : 1.0;
    const double At = p->flag4[IJKp1]>0 ? a->apz(i,j,k) : 1.0;
    const double Ab = p->flag4[IJKm1]>0 ? a->apz(i,j,k-1) : 1.0;

    a->rhsvec.V[count] =  -(Ae*u.V[IJK] - Aw*u.V[Im1JK])/(alpha*p->dt*p->DXN[IP])
                          -(An*v.V[IJK] - As*v.V[IJm1K])/(alpha*p->dt*p->DYN[JP])*p->y_dir
                          -(At*w.V[IJK] - Ab*w.V[IJKm1])/(alpha*p->dt*p->DZN[KP]);
    ++count;
    }
    }
    else
    divergence_rows(p,a,u,v,w,alpha);
    
    // CPM two-way coupling: mixture continuity, div(u) = -div(theta u_p)
    if(CPM::coupled!=nullptr)
    {
        count=0;
        LOOP
        {
        a->rhsvec.V[count] += CPM::coupled->Dsrc(i,j,k)/(alpha*p->dt);
        ++count;
        }
    }
    
    // three-phase slide with imbibition (W 136): div(u) = dsrc, the water that fills the pores of the slide leaves the
    // water next to it, the pore air joins the air
    if(rheology_cfd_3phase::self!=nullptr && rheology_cfd_3phase::self->imb)
    {
        count=0;
        LOOP
        {
        a->rhsvec.V[count] += rheology_cfd_3phase::self->dsrc(i,j,k)/(alpha*p->dt);
        ++count;
        }
    }
}
 
void pjm_corr::vel_setup(lexer *p, fdm* a, ghostcell *pgc, field &u, field &v, field &w,double alpha)
{
	pgc->start1(p,u,gcval_u);
	pgc->start2(p,v,gcval_v);
	pgc->start3(p,w,gcval_w);
}

void pjm_corr::upgrad(lexer*p,fdm* a, slice &eta, slice &eta_n)
{
    if(gradient_rows(p,a,0,a->F))
    return;

    // PIC single phase (F 81 1): the gradient of the ghost fluid method at the free surface, as in
    // the correction (pjm_corr::ucorr), so that the pressure is 0 at the surface after it
    if(gfm_single(p))
    {
    ULOOP
    {
    const double g = pic_gfm_grad(p,a,a->press,i,j,k,1,0,0,p->DXP[IP]);
    if(g!=0.0)      // (between two cells in the air)
    a->F(i,j,k) -= PORVAL1*g/pd->roface(p,a,1,0,0);
    }
    return;
    }

    // the face densities once per step: made here, taken again by vpgrad, wpgrad and the projection
    const bool fd = facedens.ensure(p,a,pd);

    ULOOP
    a->F(i,j,k) -= PORVAL1*(a->press(i+1,j,k)-a->press(i,j,k))/(p->DXP[IP]*((fd && face_density::has(p,i,j,k)) ? facedens.rx[IJK] : pd->roface(p,a,1,0,0)));
}

// the face densities of upgrad, vpgrad, wpgrad for a kernel that makes the gradient (N 60): the arrays
// of facedens for the level set of a->phi, as the three make or take them. Not with the gradient of
// the ghost fluid method, another density or the mesh refinement, or in 2D
bool pjm_corr::pgrad_arrays(lexer *p, fdm *a, const double *&rx, const double *&ry, const double *&rz)
{
    if(gfm_single(p) || p->j_dir==0)
    return false;

    if(!facedens.ensure(p,a,pd) || !facedens.ymade)
    return false;

    rx = facedens.rx.data();
    ry = facedens.ry.data();
    rz = facedens.rz.data();
    return true;
}

bool pjm_corr::device_projection(lexer *p)
{
    if(pdevoff)
    return false;

    if(pdev==nullptr)
    return pjm_corr_device::use(p,pd);

    return pdev->takes_held();
}

bool pjm_corr::pgrad_level_set(lexer *p)
{
    // (density_df, with a floating body: the same density of a face)
    return p->F41!=2 && p->j_dir==1 && p->G1==0 && (dynamic_cast<density_f*>(pd)!=nullptr || dynamic_cast<density_df*>(pd)!=nullptr);
}

void pjm_corr::vpgrad(lexer*p,fdm* a, slice &eta, slice &eta_n)
{
    if(p->j_dir==1 && gradient_rows(p,a,1,a->G))
    return;

    // PIC single phase (F 81 1): the gradient of the ghost fluid method at the free surface, as in
    // the correction (pjm_corr::vcorr), so that the pressure is 0 at the surface after it
    if(gfm_single(p))
    {
    if(p->j_dir==1)
    VLOOP
    {
    const double g = pic_gfm_grad(p,a,a->press,i,j,k,0,1,0,p->DYP[JP]);
    if(g!=0.0)      // (between two cells in the air)
    a->G(i,j,k) -= PORVAL2*g/pd->roface(p,a,0,1,0);
    }
    return;
    }

    const bool fd = (p->j_dir==1) && facedens.ensure(p,a,pd) && facedens.ymade;

    if(p->j_dir==1)
    VLOOP
    a->G(i,j,k) -= PORVAL2*(a->press(i,j+1,k)-a->press(i,j,k))/(p->DYP[JP]*((fd && face_density::has(p,i,j,k)) ? facedens.ry[IJK] : pd->roface(p,a,0,1,0)));
}

void pjm_corr::wpgrad(lexer*p,fdm* a, slice &eta, slice &eta_n)
{
    if(gradient_rows(p,a,2,a->H))
    return;

    // PIC single phase (F 81 1): the gradient of the ghost fluid method at the free surface, as in
    // the correction (pjm_corr::wcorr), so that the pressure is 0 at the surface after it
    if(gfm_single(p))
    {
    WLOOP
    {
    const double g = pic_gfm_grad(p,a,a->press,i,j,k,0,0,1,p->DZP[KP]);
    if(g!=0.0)      // (between two cells in the air)
    a->H(i,j,k) -= PORVAL3*g/pd->roface(p,a,0,0,1);
    }
    return;
    }

    const bool fd = facedens.ensure(p,a,pd);

    WLOOP
    a->H(i,j,k) -= PORVAL3*(a->press(i,j,k+1)-a->press(i,j,k))/(p->DZP[KP]*((fd && face_density::has(p,i,j,k)) ? facedens.rz[IJK] : pd->roface(p,a,0,0,1)));
}

void pjm_corr::ini(lexer*p,fdm* a, ghostcell *pgc)
{
    reference_ini(p,a,pgc);

    LOOP
    pn(i,j,k) = a->press(i,j,k);
}




