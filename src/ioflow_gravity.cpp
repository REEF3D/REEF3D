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

#include"ioflow_gcio.h"
#include"ioflow_gravity.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"turbulence.h"
#include"vrans_nhflow.h"
#include"patchBC_interface.h"
#include<fstream>
#include<sstream>
#include<algorithm>

ioflow_gravity::ioflow_gravity(lexer *p, ghostcell *pgc, patchBC_interface *ppBC) 
{
    pBC = ppBC;
    
	omega_x = 2.0*PI*p->B191_2;
	omega_y = 2.0*PI*p->B192_2;
	
	theta_x = p->B191_1*(PI/180.0);
	theta_y = p->B192_1*(PI/180.0);

    // the frequency 0: the angle comes from a file
    if((p->B191==1 && p->B191_2==0.0) || (p->B192==1 && p->B192_2==0.0))
    read_roll(p,pgc);

    const bool patches = (p->A10==5 || p->A10==6) && (p->G1>0 || (p->A10==5 && p->geo_mb>0));

    if(patches && p->mpirank==0)
    cout<<"B 180, B 191, B 192: the motion of the tank does not reach the refined grids (G 1) and the blocks (G 50 1) yet."<<endl;

    if(patches)
    pgc->final(EXIT_FAILURE);

    if(p->A10==5 && p->A520==0 && p->mpirank==0 && (p->B183==1 || p->B191==1 || p->B192==1))
    cout<<"B 183, B 191, B 192: the vertical acceleration of the tank needs the non-hydrostatic pressure, it is left out with A 520 0."<<endl;
}

ioflow_gravity::~ioflow_gravity()
{
}

// The measured roll of the tank for B 191 or B 192 with the frequency 0: tank_motion.dat, two columns, the time [s] and the
// angle [degrees], lines with # are comments. The angle of B 191, B 192 is a factor, 1 takes the file as it is.
// A natural cubic spline through the points gives the velocity and the acceleration
void ioflow_gravity::read_roll(lexer *p, ghostcell *pgc)
{
    std::ifstream file("tank_motion.dat");
    std::string line;

    while(std::getline(file,line))
    {
        std::istringstream in(line);
        double t,f;

        if(line.find('#')==std::string::npos && (in>>t>>f) && (rt.empty() || t>rt.back()))
        {
        rt.push_back(t);
        ra.push_back(f*(PI/180.0));
        }
    }

    const int n = int(rt.size());

    if(n<3 || (p->A10!=5 && p->A10!=6))
    {
        if(p->mpirank==0)
        cout<<"B 191, B 192 with the frequency 0: the roll comes from tank_motion.dat (time [s], angle [degrees], 3 lines or more), with CFD (A 10 6) and NHFLOW (A 10 5)."<<endl;

        pgc->final(EXIT_FAILURE);
    }

    std::vector<double> u(n,0.0);
    rm.assign(n,0.0);

    for(int q=1; q<n-1; ++q)
    {
        const double h0 = rt[q]-rt[q-1], h1 = rt[q+1]-rt[q];
        const double w = h0/(h0+h1), b = w*rm[q-1] + 2.0;
        rm[q] = (w-1.0)/b;
        u[q] = (6.0*((ra[q+1]-ra[q])/h1 - (ra[q]-ra[q-1])/h0)/(h0+h1) - w*u[q-1])/b;
    }

    rm[n-1] = 0.0;

    for(int q=n-2; q>=0; --q)
    rm[q] = rm[q]*rm[q+1] + u[q];
}

void ioflow_gravity::rotation(lexer *p)
{
    const bool on = p->simtime>=p->B194_s && p->simtime<=p->B194_e;

    for(int q=0; q<2; ++q)
    {
        double *r = p->tank_rot[q];
        r[0] = r[1] = r[2] = 0.0;

        if(!on || (q==0 ? p->B191 : p->B192)!=1)
        continue;

        const double om = q==0 ? omega_x : omega_y;
        const double th = q==0 ? theta_x : theta_y;

        if(om!=0.0)
        {
        r[0] = th*sin(om*p->simtime);
        r[1] = th*om*cos(om*p->simtime);
        r[2] = -th*om*om*sin(om*p->simtime);
        continue;
        }

        // the file; before and after it the tank stands still
        const double t = p->simtime, fac = q==0 ? p->B191_1 : p->B192_1;

        if(t<=rt.front() || t>=rt.back())
        {
        r[0] = fac*(t<=rt.front() ? ra.front() : ra.back());
        continue;
        }

        const int e = int(std::upper_bound(rt.begin(),rt.end(),t) - rt.begin()), s = e-1;
        const double h = rt[e]-rt[s], b = (t-rt[s])/h, c = 1.0-b;
        r[0] = fac*(c*ra[s] + b*ra[e] + ((c*c*c-c)*rm[s] + (b*b*b-b)*rm[e])*h*h/6.0);
        r[1] = fac*((ra[e]-ra[s])/h + ((3.0*b*b-1.0)*rm[e] - (3.0*c*c-1.0)*rm[s])*h/6.0);
        r[2] = fac*(c*rm[s] + b*rm[e]);
    }
}

void ioflow_gravity::gcio_update(lexer *p, fdm *a, ghostcell *pgc)
{
    // inflow / outflow ghost cell lists only (no IO marks)
    ioflow_gcio_lists(p,p->flagsf4,nullptr);
}

void ioflow_gravity::gcio_update_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
}

void ioflow_gravity::discharge(lexer *p, fdm* a, ghostcell* pgc)
{
    // patchBC
    pBC->patchBC_discharge(p,a,pgc);
}


void ioflow_gravity::inflow(lexer *p, fdm* a, ghostcell* pgc, field& u, field& v, field& w)
{
    double omega;
    a->gi = p->W20;
    a->gj = p->W21;
    a->gk = p->W22;
    
    
	// ------- 
    // translation 
    if(p->B181==1)
    a->gi += p->B181_1*pow(2.0*PI*p->B181_2,2.0)*sin((2.0*PI*p->B181_2)*p->simtime + p->B181_3*(PI/180.0));
    
    if(p->B182==1)
    a->gj += p->B182_1*pow(2.0*PI*p->B182_2,2.0)*sin((2.0*PI*p->B182_2)*p->simtime + p->B182_3*(PI/180.0));

    if(p->B183==1)
    a->gk += p->B183_1*pow(2.0*PI*p->B183_2,2.0)*sin((2.0*PI*p->B183_2)*p->simtime + p->B183_3*(PI/180.0));
    
    
    // -------
    // rotation
    rotation(p);

    if(p->B191==1 && p->simtime>=p->B194_s && p->simtime<=p->B194_e)	
    {
	a->gj += sin(p->tank_rot[0][0])*p->W22;
    
    a->gk +=  cos(p->tank_rot[0][0])*p->W22 - p->W22;
    }
    
    if(p->B192==1 && p->simtime>=p->B194_s && p->simtime<=p->B194_e)	
    {
	a->gi += sin(p->tank_rot[1][0])*p->W22;
    
    a->gk +=  cos(p->tank_rot[1][0])*p->W22  - p->W22;
    }
    
    // -------
    pBC->patchBC_ioflow(p,a,pgc,u,v,w);
}

void ioflow_gravity::rkinflow(lexer *p, fdm* a, ghostcell* pgc, field& u, field& v, field& w)
{
    pBC->patchBC_ioflow(p,a,pgc,u,v,w);
}

void ioflow_gravity::fsfinflow(lexer *p, fdm *a, ghostcell *pgc)
{
    pBC->patchBC_waterlevel(p,a,pgc,a->phi);
}

void ioflow_gravity::fsfrkout(lexer *p, fdm *a, ghostcell *pgc, field& f)
{
}

void ioflow_gravity::fsfrkin(lexer *p, fdm *a, ghostcell *pgc, field& f)
{
    pBC->patchBC_waterlevel(p,a,pgc,f);
}

// B 181 - B 183 (NHFLOW): the tank moves with a*sin(2*pi*f*t + phase), the water in it has the opposite acceleration
double ioflow_gravity::translation(lexer *p, int on, double a, double f, double phase)
{
    const double om = 2.0*PI*f;

    return on==1 ? a*om*om*sin(om*p->simtime + phase*(PI/180.0)) : 0.0;
}

// B 191, B 192: the water in the rotating tank also has the acceleration of the rotation: with the angular acceleration,
// the centrifugal and the Coriolis acceleration. The velocity across (w at the faces of u, u at those of w) is the mean of
// the four faces around, a closed one counts with 0
void  ioflow_gravity::isource(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans)
{
	NLOOP4
	a->rhsvec.V[n]=0.0;
	
	if(p->B192==1 && p->simtime>=p->B194_s && p->simtime<=p->B194_e)	
	{	
        rotation(p);

		n=0;
		ULOOP
		{
			dist_x = p->pos1_x() - p->B192_3;
			dist_z = p->pos1_z() - p->B192_4;
			a->rhsvec.V[n] += rot_s(p->tank_rot[1],dist_x,dist_z,0.25*(a->w(i,j,k)+a->w(i+1,j,k)+a->w(i,j,k-1)+a->w(i+1,j,k-1)));
		++n;
		}
	}
}

void  ioflow_gravity::jsource(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans)
{
	NLOOP4
	a->rhsvec.V[n]=0.0;
	
	if(p->B191==1 && p->simtime>=p->B194_s && p->simtime<=p->B194_e)	
	{
        rotation(p);

		n=0;
		VLOOP
		{
			dist_y = p->pos2_y() - p->B191_3;
			dist_z = p->pos2_z() - p->B191_4;
			a->rhsvec.V[n] += rot_s(p->tank_rot[0],dist_y,dist_z,0.25*(a->w(i,j,k)+a->w(i,j+1,k)+a->w(i,j,k-1)+a->w(i,j+1,k-1)));
		++n;
		}
	}
}

void  ioflow_gravity::ksource(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans)
{
	NLOOP4
	a->rhsvec.V[n]=0.0;
	
	if(p->B191==1 && p->simtime>=p->B194_s && p->simtime<=p->B194_e)	
	{
        rotation(p);

		n=0;
		WLOOP
		{
			dist_y = p->pos3_y() - p->B191_3;
			dist_z = p->pos3_z() - p->B191_4;
			a->rhsvec.V[n] += rot_z(p->tank_rot[0],dist_y,dist_z,0.25*(a->v(i,j,k)+a->v(i,j-1,k)+a->v(i,j,k+1)+a->v(i,j-1,k+1)));
		++n;
		}
	}
	
	if(p->B192==1 && p->simtime>=p->B194_s && p->simtime<=p->B194_e)	
	{
        rotation(p);

		n=0;
		WLOOP
		{
			dist_x = p->pos3_x() - p->B192_3;
			dist_z = p->pos3_z() - p->B192_4;
			a->rhsvec.V[n] += rot_z(p->tank_rot[1],dist_x,dist_z,0.25*(a->u(i,j,k)+a->u(i-1,j,k)+a->u(i,j,k+1)+a->u(i-1,j,k+1)));
		++n;
		}
	}
}

// NHFLOW: the accelerations of the tank as in CFD (inflow, isource, jsource, ksource; the same rot_s, rot_z), here all in the
// momentum equations and times the depth, which are those of UH, VH, WH: the translation B 181 - B 183, gravity along the
// axes of the tank and the rotation B 191, B 192. The velocities are in the centres of the cells
void  ioflow_gravity::isource_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, vrans_nhflow *pvrans, slice &WL)
{
    rotation(p);

    const double *r = p->tank_rot[1];
    const double acc = translation(p,p->B181,p->B181_1,p->B181_2,p->B181_3);

    if(p->B181==1 || p->B192==1)
    LOOP
    WETDRY
    {
        double f = acc;

        if(p->B192==1)
        f += sin(r[0])*p->W22 + rot_s(r,p->pos_x()-p->B192_3,p->pos_z()-p->B192_4,d->W[IJK]);

        d->F[IJK] += WL(i,j)*f;
    }

    //VRANS
    pvrans->u_source(p,d,WL);
}

void  ioflow_gravity::jsource_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, vrans_nhflow *pvrans, slice &WL)
{
    rotation(p);

    const double *r = p->tank_rot[0];
    const double acc = translation(p,p->B182,p->B182_1,p->B182_2,p->B182_3);

    if(p->j_dir==1 && (p->B182==1 || p->B191==1))
    LOOP
    WETDRY
    {
        double f = acc;

        if(p->B191==1)
        f += sin(r[0])*p->W22 + rot_s(r,p->pos_y()-p->B191_3,p->pos_z()-p->B191_4,d->W[IJK]);

        d->G[IJK] += WL(i,j)*f;
    }

    //VRANS
    pvrans->v_source(p,d,WL);
}

// the hydrostatic pressure holds gravity upright (W 22), what differs from it goes into the non-hydrostatic pressure. Without
// that (A 520 0) nothing balances the vertical acceleration: it is left out (the constructor says so)
void  ioflow_gravity::ksource_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, vrans_nhflow *pvrans, slice &WL)
{
    rotation(p);

    const double *rx = p->tank_rot[0], *ry = p->tank_rot[1];
    const double acc = translation(p,p->B183,p->B183_1,p->B183_2,p->B183_3);

    if(p->A520>0 && (p->B183==1 || p->B191==1 || p->B192==1))
    LOOP
    WETDRY
    {
        double f = acc;

        if(p->B191==1)
        f += (cos(rx[0])-1.0)*p->W22 + rot_z(rx,p->pos_y()-p->B191_3,p->pos_z()-p->B191_4,d->V[IJK]);

        if(p->B192==1)
        f += (cos(ry[0])-1.0)*p->W22 + rot_z(ry,p->pos_x()-p->B192_3,p->pos_z()-p->B192_4,d->U[IJK]);

        d->H[IJK] += WL(i,j)*f;
    }

    //VRANS
    pvrans->w_source(p,d,WL);
}


void ioflow_gravity::pressure_io(lexer *p, fdm *a, ghostcell *pgc)
{
    pBC->patchBC_pressure(p,a,pgc,a->press);
}

void ioflow_gravity::u_relax(lexer *p, fdm *a, ghostcell *pgc, field &uvel)
{
}

void ioflow_gravity::v_relax(lexer *p, fdm *a, ghostcell *pgc, field &vvel)
{
}

void ioflow_gravity::w_relax(lexer *p, fdm *a, ghostcell *pgc, field &wvel)
{
}

void ioflow_gravity::p_relax(lexer *p, fdm *a, ghostcell *pgc, field &press)
{
}

void ioflow_gravity::phi_relax(lexer *p, ghostcell *pgc, field &f)
{
}

void ioflow_gravity::vof_relax(lexer *p, fdm* a, ghostcell *pgc, field &f)
{
}

void ioflow_gravity::turb_relax(lexer *p, fdm *a, ghostcell *pgc, field &f)
{
}

void ioflow_gravity::U_relax(lexer *p, ghostcell *pgc, double *U, double *UH)
{
}

void ioflow_gravity::V_relax(lexer *p, ghostcell *pgc, double *V, double *VH)
{
}

void ioflow_gravity::W_relax(lexer *p, ghostcell *pgc, double *W, double *WH)
{
}

void ioflow_gravity::P_relax(lexer *p, ghostcell *pgc, double *P)
{
}

void ioflow_gravity::WL_relax(lexer *p, ghostcell *pgc, slice &WL, slice &depth)
{
}
    
void ioflow_gravity::fifsf_relax(lexer *p, ghostcell *pgc, slice& f)
{
}


void ioflow_gravity::eta_relax(lexer *p, ghostcell *pgc, slice &f)
{
}

void ioflow_gravity::um_relax(lexer *p, ghostcell *pgc, slice &P, slice &bed, slice &eta)
{
}

void ioflow_gravity::vm_relax(lexer *p, ghostcell *pgc, slice &Q, slice &bed, slice &eta)
{
}

void ioflow_gravity::wm_relax(lexer *p, ghostcell *pgc, slice &Q, slice &bed, slice &eta)
{
}

void ioflow_gravity::pm_relax(lexer *p, ghostcell *pgc, slice &f)
{
}

double ioflow_gravity::wave_fsf(lexer *p, ghostcell *pgc, double x)
{
    double val=0.0;

    return val;
}

double ioflow_gravity::wave_xvel(lexer *p, ghostcell *pgc, double x, double y, double z)
{
    double val=0.0;

    return val;
}

double ioflow_gravity::wave_yvel(lexer *p, ghostcell *pgc, double x, double y, double z)
{
    double val=0.0;

    return val;
}

double ioflow_gravity::wave_zvel(lexer *p, ghostcell *pgc, double x, double y, double z)
{
    double val=0.0;

    return val;
}

void ioflow_gravity::inflow_walldist(lexer *p, fdm *a, ghostcell *pgc, convection *pconvec, reini *preini, ioflow *pflow)
{
}

void ioflow_gravity::discharge2D(lexer *p, fdm2D* b, ghostcell* pgc)
{
}

void ioflow_gravity::Qin2D(lexer *p, fdm2D* b, ghostcell* pgc)
{
}

void ioflow_gravity::Qout2D(lexer *p, fdm2D* b, ghostcell* pgc)
{
}
void ioflow_gravity::inflow2D(lexer *p, fdm2D* b, ghostcell* pgc, slice &P, slice &Q, slice &bed, slice &eta)
{
    pBC->patchBC_ioflow2D(p,pgc,P,Q,bed,eta);
}

void ioflow_gravity::isource2D(lexer *p, fdm2D* b, ghostcell* pgc)
{
	SLICELOOP1
	b->F(i,j)=0.0;
}

void ioflow_gravity::jsource2D(lexer *p, fdm2D* b, ghostcell* pgc)
{
	SLICELOOP2
	b->G(i,j)=0.0;
}

void ioflow_gravity::ini(lexer *p, fdm* a, ghostcell* pgc)
{
    LOOP
	a->porosity(i,j,k)=1.0;
	
	pgc->start4a(p,a->porosity,1);
}

void ioflow_gravity::flowfile(lexer *p, fdm* a, ghostcell* pgc, turbulence *pturb)
{
}

void ioflow_gravity::wavegen_precalc(lexer *p, ghostcell *pgc)
{
    
}

void ioflow_gravity::wavegen_2D_precalc(lexer *p, fdm2D *b, ghostcell *pgc)
{
    
}

void ioflow_gravity::ini_fnpf(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
}

void ioflow_gravity::ini2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
    
}

void ioflow_gravity::veltimesave(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans)
{
    
}

void ioflow_gravity::inflow_fnpf(lexer *p, fdm_fnpf*, ghostcell *pgc, double *Fi, double *Uin,slice &Fifsf, slice &eta)
{

}

void ioflow_gravity::vrans_sed_update(lexer *p,fdm *a,ghostcell *pgc, vrans *pvrans)
{
    
}

void ioflow_gravity::ini_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{

}

void ioflow_gravity::discharge_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{

}

void ioflow_gravity::inflow_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double *U, double *V, double *W, double *UH, double *VH, double *WH, slice &WL)
{

}

void ioflow_gravity::rkinflow_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double *U, double *V, double *W, double *UH, double *VH, double *WH, slice &WL)
{

}

void ioflow_gravity::wavegen_precalc_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    
}

void ioflow_gravity::waterlevel2D(lexer *p, fdm2D *b, ghostcell* pgc, slice &eta)
{
    
}

void ioflow_gravity::fsfinflow_nhflow(lexer *p, fdm_nhf* d, ghostcell* pgc, slice &WL)
{

}