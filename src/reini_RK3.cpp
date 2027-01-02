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

#include"reini_RK3.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"picard_f.h"
#include"picard_lsm.h"
#include"picard_void.h"
#include"reinidisc_f.h"
#include"reini_fsm.h"
#include"levelset_band.h"

reini_RK3::reini_RK3(lexer* p, int type) : frk1(p),frk2(p),dt(p)
{
    dh=nullptr;
    devtried=0;

	if(p->F50==1)
	gcval_phi=51;

	if(p->F50==2)
	gcval_phi=52;

	if(p->F50==3)
	gcval_phi=53;

	if(p->F50==4)
	gcval_phi=54;
    
    gcval_iniphi=50;

    if((p->F61>1.0e-20 || p->F60>1.0e-20) && p->F50==1)
    gcval_iniphi=51;
	
	if((p->F62>1.0e-20 || p->F60>1.0e-20) && p->F50==2)
    gcval_iniphi=52;
	
	if(((p->F61>1.0e-20 && p->F62>1.0e-20) || p->F60>1.0e-20) && p->F50==3)
    gcval_iniphi=53;

	gcval_ro=1;
	
	if(type==41)
	gcval_iniphi=50;


    // volume correction (F 46) only for the initial reinitialisation (count 0);
    // during the time stepping it is done once per time step by the level-set / momentum classes
	if(p->F46==2)
	ppicard = new picard_f(p);
    else if(p->F46==3)
    ppicard = new picard_lsm(p);
	else
	ppicard = new picard_void(p);

    // level-set reini discretisation, nonlinear weights F 37: 0 WENO-JS, 1 WENO-Z, 2 TENO5
    reinidisc_f *prdisc_f = new reinidisc_f(p);
    prdisc_f->set_weno_weights(p->F37,p->F38);
	prdisc = prdisc_f;
    prdisc_band = prdisc_f;

    time_preproc(p);

    p->reini_iter = p->F44;
}

reini_RK3::~reini_RK3()
{
    device_release();
    delete ppicard;
    delete prdisc;
}

void reini_RK3::start(fdm *a, lexer *p, field &f, ghostcell *pgc, ioflow* pflow)
{ 
    starttime=pgc->timer();

    if(p->count==0)
    gcval = gcval_iniphi;
        
    if(p->count>0)
    gcval = gcval_phi;
    
    if(p->count==0)
	ppicard->volcalc(p,a,pgc,f);
	
	if(p->count==0)
	{
        if(p->mpirank==0)
        cout<<"initializing level set..."<<endl<<endl;

        pgc->start4(p,f,gcval_iniphi);

        // the signed distance by fast sweeping (reini_fsm.cpp), then a few iterations of the PDE to
        // smooth it (a pseudo time of about 5 cells); on a patch of the mesh refinement (no exchange,
        // the level set filled from the coarser level) the PDE alone as before
        if(p->amr_patch==0)
        {
            reini_fsm(p,a,pgc,f);
            pgc->start4(p,f,gcval_iniphi);
            reiniter=MAX(10,int(ceil(5.0/p->F43)));
        }
        else
        reiniter=2*int(p->maxlength/(p->F43*p->DXM));
	}
    
	if(p->count>0)
	step(p,a);
	
    // patch of the mesh refinement (cfd_amr): the cells around the patch keep the values filled
    // into f (no exchange on a patch), the stage fields take them over
    if(p->amr_patch==1)
    for(int n=0; n<p->imax*p->jmax*p->kmax; ++n)
    frk1.V[n] = frk2.V[n] = f.V[n];

	pflow->fsfrkin(p,a,pgc,frk1);
    pflow->fsfrkin(p,a,pgc,frk2);
    pflow->fsfrkout(p,a,pgc,frk1);
    pflow->fsfrkout(p,a,pgc,frk2);

    
    // F 48: the narrow band, the cells within F48 cells of the interface and two layers around them
    // (levelset_band.h); the other cells keep their value
    const bool nb = (p->F48>0.0 && p->count>0);
    if(nb)
    levelset_band_mask(p,f,p->F48,band,bandt);

    // the cells ahead of a front on long cells keep their value (front_mask)
    const unsigned char *m = nb ? band.data() : nullptr;
    if(longcells<0)
    {
        longcells = long_cells(p) ? 1 : 0;
        if(p->amr_patch==0)     // (the device takes a mask on all ranks or on none)
        longcells = pgc->globalimax(longcells);
    }
    if(longcells==1 && p->count>0)
    {
        front_mask(p,f,m);
        m = keep.data();
    }

    // F 99: the zero level of f is held
    const bool hold = (p->F99==1 && p->count>0);
    if(hold && !(going && !ls0.empty()))
    ls0.assign(f.V,f.V+long(p->imax)*p->jmax*p->kmax);
    prdisc_band->hold(hold ? ls0.data() : nullptr);
    going = false;

    // F 49: all pseudo-time steps on a device (reini_RK3_device.cpp); the first reinitialisation and
    // what the device does not take stay here
    if(p->F49>0 && p->count>0 && p->amr_patch==0)
    if(device_start(p,a,pgc,f,m))
    {
        p->reinitime+=pgc->timer()-starttime;
        return;
    }

    for(int q=0;q<reiniter;++q)
    {
        // the three stages, each in one pass: L and the update of a cell together (reinidisc_f::stage);
        // m: the cells of the mask only (the narrow band, front_mask), the others keep their value
        // Step 1
        prdisc_band->stage(p,a,pgc,f,f,frk1,dt,0,m);

        pgc->start4(p,frk1,gcval);

        // Step 2
        prdisc_band->stage(p,a,pgc,f,frk1,frk2,dt,1,m);

        pgc->start4(p,frk2,gcval);

        // Step 3
        prdisc_band->stage(p,a,pgc,f,frk2,f,dt,2,m);

        pgc->start4(p,f,gcval);
	}
    
    if(p->count==0)
	ppicard->correct_ls(p,a,pgc,f);
	
	p->reinitime+=pgc->timer()-starttime;
}

// a cell longer than high somewhere on this grid (front_mask)
bool reini_RK3::long_cells(lexer *p)
{
    BASELOOP
    {
        const double hx = p->DXN[IP], hz = p->DZN[KP];
        const double hy = p->j_dir==1 ? p->DYN[JP] : hx;
        if(MAX(MAX(hx,hy),hz) > LONG_CELL*MIN3(hx,hy,hz))
        return true;
    }
    return false;
}

// The cells ahead of a front on cells longer than high (rivers, floods: dx 10 to 40 times dz). The level set of
// such a cell is minus its distance to the front, up to a cell length. The transport raises it as the front
// comes, but the time step is that of the short side, about 100 steps per cell length, and in every step the
// reinitialisation set it back to that distance: a dam break on cells of 2 m x 0.05 m stood still and lost 8 %
// of its water in 4 s (validation CFD AMR speed/37). These cells keep their value: the surface passes between
// them and a neighbour in a long direction (more than LONG_CELL times the shortest side) and none in a short
// one. A surface that crosses the short sides as well (waves, the body of a tongue) is reinitialised as before,
// and on cells with sides of about the same length nothing changes.
// The mask goes into keep (0: the value is kept), with that of the narrow band m
void reini_RK3::front_mask(lexer *p, field &f, const unsigned char *m)
{
    const long sI = (long)p->jmax*p->kmax, sJ = p->kmax;
    const size_t size = (size_t)p->imax*p->jmax*p->kmax;
    if(m==nullptr)
    keep.assign(size,1);
    else
    keep.assign(m,m+size);

    BASELOOP
    {
        const double hx = p->DXN[IP], hz = p->DZN[KP];
        const double hy = p->j_dir==1 ? p->DYN[JP] : MAX(hx,hz);
        const double hl = LONG_CELL*MIN3(hx,hy,hz);
        if(hx<=hl && hy<=hl && hz<=hl)
        continue;

        const double *const F = f.V + (IJK);
        const bool w = F[0]>=0.0;
        auto cross = [&](long st) { return (F[st]>=0.0)!=w || (F[-st]>=0.0)!=w; };

        const bool cx = cross(sI), cy = p->j_dir==1 && cross(sJ), cz = cross(1);
        const bool along  = (hx>hl && cx) || (hy>hl && cy) || (hz>hl && cz);
        const bool across = (hx<=hl && cx) || (hy<=hl && cy) || (hz<=hl && cz);

        if(along && !across)
        keep[IJK] = 0;
    }
}

// (levelset_band.h)
const unsigned char *levelset_band_active = nullptr;

void reini_RK3::step(lexer* p, fdm *a)
{
	reiniter=p->reini_iter;
}

void reini_RK3::time_preproc(lexer* p)
{
	LOOP
	{
    if(p->j_dir==0)
    dt.V[IJK] = p->F43*MIN(p->DXP[IP],p->DZP[KP]);
    
    if(p->j_dir==1)
	dt.V[IJK] = p->F43*MIN3(p->DXP[IP],p->DYP[JP],p->DZP[KP]);
	}
}


