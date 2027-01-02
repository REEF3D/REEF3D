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

#include"nhflow_fsf_body.h"
#include"nhflow_srchull.h"
#include"nhflow_bodyflux.h"
#include"reefckpt.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice.h"
#include<cmath>
#include<sys/stat.h>
#include"definitions.h"
#include"6DOF.h"
#include"ioflow.h"

#include"nhflow_bodyflux.h"
#include"output_folder.h"
// Water level in the columns pierced by a floating body (X 13 1, direct forcing X 10 1/2).
//
// The sigma grid spans bed to eta in every column, also where the hull pierces the free surface. There the
// upper part of the column is body, forced to the rigid velocity, and its "free surface" is not physical: the
// continuity update moves it with the hull. Its level enters the hydrostatic flux g(eta^2/2 + eta h), the
// Dirichlet condition P = 0 at the top of the column and the hydrostatic pressure on the hull in force_calc_stl
// (wd + eta(x,y) - z on the keel), so the restoring force and moment come from a level that heaves and tilts
// with the body, and P has to make up the difference with a lag.
//
// Between keel and eta the column holds body, not water: the water below the keel is fixed by the hull, so
// the level in a fully pierced column is free. After the water level update of every RK stage it is set to
// the harmonic extension of the surrounding free surface (Laplace over the footprint, Dirichlet data eta of
// the adjacent water columns, Neumann at walls), as fnpf_6DOF::footprint() does for FNPF. The flow, the
// pressure projection and the force calculation then all see the same level, that of the surrounding water.
//
//   footprint   Hb = smoothstep(-FB/(psi/2)) of the top cell of the column, psi the half width of the direct
//               forcing (A 526): Hb = 0 where the top cell centre is outside the hull (real water column,
//               never changed), 1 for a top cell half a forcing width inside. The ramp keeps the level continuous
//               when the hull moves across a column. The columns with 0 < Hb < 1 are the transition columns
//               at the waterline of the hull: their change is the upper bound of the change of real water.
//               X 15 11: no transition columns, Hb = 1 where more than half of the top cell is body, else 0.
//   solve       SOR over the list of footprint columns, warm started (columns entering the footprint start
//               from their current level), finite volume Laplacian (non-uniform grids), the SOR factor from
//               the footprint size. Without a footprint on more than one rank the sweeps run without
//               communication; otherwise eta_ext is exchanged every sweep and the residual checked every
//               ncheck sweeps.
//   water       X 15 11: a column with its top cell open by less than one half still holds water, it flows in and out
//               through the open part of its faces. What the new level adds to it or takes from it goes to the
//               columns with an open water surface next to it (cut_water), as if the cut column and its neighbour
//               were one cell. Not where the hull covers the whole water surface of the column and only its bottom
//               lies in the top cell (surface_open). The rest, and the error of the continuity in the closed columns
//               (at steps of the bed), goes to the free columns around the hull as that of the transition columns.
//   update      eta = eta + Hb (eta_ext - eta), in the semi-implicit step a share of it per step (follow()), WL with
//               it; detadt gets the change over alpha dt, so that the grid velocity in omega_update is the one of the
//               new level (the water below the keel does not see a grid that moves with the hull). UH, VH, WH of the changed columns are scaled with the
//               new depth before velcalc (momentum()), so that the velocities are unchanged.
//
// Log (rank 0, every X 19 time steps): REEF3D_NHFLOW_6DOF/REEF3D_6DOF_pierced.dat
//   time, number of footprint columns, SOR sweeps since the last line, SOR factor, level change x area since
//   the last line for Hb = 1 (body volume, no water) and 0 < Hb < 1 (transition columns), the latter summed
//   over the run, total volume sum WL dA, water volume sum (1 - FHB) dV, wall time since the last line and
//   of the run.

nhflow_fsf_body::nhflow_fsf_body(lexer *p) : Hb(p), Hbold(p), etaext(p), ratio(p), phitop(p), dwater(p)
{
    // X 15 11 (direct forcing with the body in the projection) always with the level of the pierced columns
    mode = ((p->X13==1 || p->X15==11) && (p->X10==1 || p->X10==2) && p->X16==0) ? 1 : 0;
    patch = false;
    lag = false;
    told = false;

    gcval_eta = 50;

    if(p->F50==1)
	gcval_eta = 51;

    if(p->F50==2)
	gcval_eta = 52;

    if(p->F50==3)
	gcval_eta = 53;

    if(p->F50==4)
	gcval_eta = 54;

    nfoot = 0;
    itstep = 0;
    pending = false;
    omega = 1.0;
    dVcore = dVedge = dVedge_sum = dVcomp = aring = 0.0;
    tstep = ttot = 0.0;

    SLICELOOP4
    {
    Hb(i,j) = 0.0;
    Hbold(i,j) = 0.0;
    etaext(i,j) = 0.0;
    ratio(i,j) = 1.0;
    }
}

nhflow_fsf_body::~nhflow_fsf_body()
{
    if(out.is_open())
    out.close();
}

// X 13 1 in the semi-implicit step: share of the way to the level of the surrounding water that a pierced column goes in
// this step, 1 - exp(-dt/tau) with tau = sqrt(dx/g), the time a disturbance of the length of a cell needs.
// The level under the hull comes from the free columns next to it. When a column with a high level at the side of the hull
// (a narrow run-up) becomes part of the footprint, the next column is the neighbour, with a level some centimetres lower,
// and the level under the whole hull went there in one step. The layers below the keel jumped with it, and the pressure
// that corrected the velocities there was a blow on the hull, the stronger the smaller the time step: moored cylinder
// (R 0.05 m, cells of 5 mm, waves of 0.6 s, dt 1 ms), the level under the hull 20 mm lower in one step, a vertical load of
// 197 N two steps later, with 5 to 25 N otherwise.
double nhflow_fsf_body::follow(lexer *p, double alpha)
{
    if(!lag || p->X15==11 || p->count<=1)
    return 1.0;

    const double dx = p->j_dir==1 ? MIN(p->DXN[IP],p->DYN[JP]) : p->DXN[IP];

    return 1.0 - exp(-alpha*p->dt*sqrt(9.81/dx));
}

void nhflow_fsf_body::level(lexer *p, fdm_nhf *d, ghostcell *pgc, sixdof *p6dof, ioflow *pflow, int iter, slice &WL, double alpha)
{
    if(!told)
    {
        told = true;

        if(p->mpirank==0 && !patch)
        {
            if(mode==1)
            cout<<"NHFLOW 6DOF X 13 1: water level in the pierced columns from the surrounding free surface"<<endl;

            if(mode==0 && p->X13==1)
            cout<<"NHFLOW 6DOF X 13 1 ignored: needs X 10 1 or 2 and no porous body (X 16)"<<endl;
        }
    }

    pending = false;
    nhflow_srchull::x13_dv = 0.0;

    if(mode==0)
    return;

    starttime = pgc->timer();
    pflow_ = pflow;
    alpha_last = alpha;

    // distance of the top cell centre to the hull at the pose of this stage (the body is advanced
    // first); without it (nets, membranes, ship loads) the level set of the last ray cast
    const bool fresh = (p6dof!=nullptr) && p6dof->top_phi_nhflow(p,d,pgc,iter,WL,phitop);

    if(!fresh)
    {
        k = p->knoz-1;
        SLICELOOP4
        phitop(i,j) = d->FB[IJK];
    }

    if(p->X15==11 || p->j_dir==1)
    pgc->gcsl_start4(p,phitop,1);

    // footprint: smoothed Heaviside of the top-cell distance
    fi.clear();
    fj.clear();

    SLICELOOP4
    {
        Hbold(i,j) = Hb(i,j);
        Hb(i,j) = 0.0;
        ratio(i,j) = 1.0;

        // relaxation zones keep their level (the relaxation sets it, once per stage)
        if(p->wet[IJ]==1 && (pflow==nullptr || !pflow->relax_zone(p->XP[IP],p->YP[JP])))
        {
            double psi;

            if(p->j_dir==0)
            psi = p->A526*p->DXN[IP];

            else
            {
            // the width of the direct forcing across the hull (sixdof_obj_nhflow::hull_width), the smaller one where the
            // distance has no gradient. With the mean of DXN and DYN no column of a cylinder across a flume (R 0.05 m,
            // cells of 0.01 x 0.15 m) was inside the hull
            const double dx = p->DXN[IP], dy = p->DYN[JP];
            
            if(fabs(dx-dy)<=1.0e-9*dx)
            psi = p->A526*0.5*(dx + dy);
            
            else
            {
            const bool flat = fabs(phitop(i+1,j)-phitop(i-1,j))<1.0e-10*dx && fabs(phitop(i,j+1)-phitop(i,j-1))<1.0e-10*dy;
            psi = p->A526*(flat ? MIN(dx,dy) : normal_width(p,phitop));
            }
            }

            // ramp over half the forcing width: the first column inside the hull is (nearly) fully treated,
            // also where the top cell centre is less than a forcing width above the keel
            // X 15 11: the columns whose top cell is body for more than half (open part < 1/2). There the direct forcing
            // holds the velocity of the cell to that of the hull (tau = 2 kap - 1), the level goes with it and is that of
            // the surrounding water. A column with an open part of 1/2 and more has water that moves freely, with the
            // level of the continuity over its open part (nhflow_bodyflux::level_rate): no ramp, which took water from the
            // weather side of the hull and gave it back all around it (through a wall down to the bed 23 % of the wave
            // height got to the lee side).
            // With the level of the continuity in all columns but the closed ones nothing brought the level of a column with
            // held velocity back: beside the stern of a barge in a lock chamber it fell to 0.5 m below the water around it,
            // jets of 4 m/s formed and the run blew up after 30 s, at N 47 0.3 as at 0.75. The waves at a hull gain as well:
            // a box in waves of 7 s, open part of the cut cells 0.07 / 0.17 / 0.33: 0.71 / 0.81 / 0.84 of the wave height
            // reflected before, now 0.88 / 0.87 / 0.86 (0.88 for 1/2, unchanged).
            const bool x11 = p->X15==11;
            // the cell size along the normal of the hull side: with the mean of DXN and DYN the columns along the sides
            // of a long ship on cells of dx >> dy, inside the hull with their whole width, were ramp columns
            const double dr = x11 ? 0.5*normal_width(p,phitop) : 0.5*psi;
            const double phi = -phitop(i,j);
            
            k = p->knoz-1;

            // (not the columns of a fixed solid beside the hull)
            if(nhflow_bodyflux::fixed_column(d,IJ))
            continue;
            
            if(phi >= dr || (x11 && phi>0.0 && d->MBZ!=nullptr && nhflow_bodyflux::hull_open(d)[IJK]<0.5))
            Hb(i,j) = 1.0;
            
            else if(x11)
            continue;

            else if(phi > 0.0)
            {
            const double t = phi/dr;
            Hb(i,j) = t*t*(3.0 - 2.0*t);
            }
        }

        if(Hb(i,j)>0.0)
        {
        fi.push_back(i);
        fj.push_back(j);

        // column entering the footprint: start the extension from its current level
        if(Hbold(i,j)<=0.0)
        etaext(i,j) = d->eta(i,j);
        }
    }

    nfoot = gsum_i(pgc,int(fi.size()));

    if(nfoot==0)
    {
    tstep += pgc->timer() - starttime;
    return;
    }

    pgc->gcsl_start4(p,Hb,1);
    pgc->gcsl_start4(p,etaext,1);

    solve(p,d,pgc);

    const bool cut = p->X15==11 && d->MBZ!=nullptr;

    if(cut)
    SLICELOOP4
    dwater(i,j) = 0.0;

    // the new level, a wall or a dry column: that of the column itself
    auto lev = [&](int ii, int jj)
    {
        const bool out = (ii<0 && p->nb1<0) || (ii>=p->knox && p->nb4<0)
                      || (p->j_dir==1 && ((jj<0 && p->nb3<0) || (jj>=p->knoy && p->nb2<0)));

        if(out || p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)]==0 || nhflow_bodyflux::fixed_column(d,(ii-p->imin)*p->jmax + (jj-p->jmin)))
        return etaext(i,j);

        return Hb(ii,jj)>0.0 ? etaext(ii,jj) : d->eta(ii,jj);
    };

    // new level, depth and grid velocity of the footprint columns
    const int nf = int(fi.size());
    double dVe=0.0;

    for(int n=0; n<nf; ++n)
    {
        i = fi[n];
        j = fj[n];

        const double e0 = d->eta(i,j);
        double e1 = e0 + follow(p,alpha)*Hb(i,j)*(etaext(i,j) - e0);
        const double dA = p->DXN[IP]*p->DYN[JP];

        // keep the column wet
        if(e1 + d->depth(i,j) < 2.0*p->A544)
        e1 = e0;

        // the water over the open part b of the column at the new level, less the water that came in: the continuity has
        // raised the level by that over the open part MAX(b,bshare) (nhflow_bodyflux::level_rate)
        if(cut)
        {
        k = p->knoz-1;
        const double b = d->MBZ[IJK];
        const double de = alpha*p->dt*d->detadt(i,j);     // by the continuity in this stage
        
        if(b>nhflow_bodyflux::bopen)
        {
        const double w = (b*(e1 - e0 + de) - MAX(b,nhflow_bodyflux::bshare)*de)*dA;
        const double so = MIN(2.0*surface_open(p,d,WL)/b,1.0);
        dwater(i,j) = so*w;
        dVe += (1.0-so)*w;
        }
        
        // closed: the water that came in less the volume that left through the hull. The projection makes it 0 except at steps of
        // the bed, where the continuity flux over the depth of the face and the divergence of the velocities differ
        else
        dVe -= (de - alpha*p->dt*d->FBWZ[IJK])*dA;
        
        // a hull under way crosses the sloping water surface: a column it passes is entered at the level of the bow and left
        // at that of the stern
        const double ex = (lev(i+1,j) - lev(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);
        const double ey = p->j_dir==1 ? (lev(i,j+1) - lev(i,j-1))/(p->DYP[JP]+p->DYP[JM1]) : 0.0;
        dVe -= (1.0-b)*alpha*p->dt*0.5*((d->FBUX[IJK]+d->FBUX[Im1JK])*ex + (d->FBUY[IJK]+d->FBUY[IJm1K])*ey)*dA;
        }

        if(Hb(i,j)>=1.0)
        dVcore += (e1 - e0)*dA;

        else
        dVe += (e1 - e0)*dA;

        set_level(p,d,WL,e1,alpha);
    }

    // transition columns (0 < Hb < 1) hold real water: their volume change is given back to the
    // free surface around the footprint (ring of free columns within two cells), uniformly
    ring(p,d);

    // X 15 11: also what the hull columns made or lost and no free column next to them can take
    if(cut)
    dVe += cut_water(p,d,pgc,WL,alpha);

    const double dVe_tot = gsum(pgc,dVe);
    const double Aring = gsum(pgc,aring);

    if(Aring>0.0 && fabs(dVe_tot)>0.0)
    {
        const double de = -dVe_tot/Aring;
        const int nr = int(ri.size());

        for(int n=0; n<nr; ++n)
        {
            i = ri[n];
            j = rj[n];

            const double e0 = d->eta(i,j);
            const double e1 = (e0 + de + d->depth(i,j) > 2.0*p->A544) ? e0 + de : e0;

            set_level(p,d,WL,e1,alpha);
        }

        dVcomp += -dVe_tot;
    }

    dVedge += dVe;

    pgc->gcsl_start4(p,d->eta,gcval_eta);
    pgc->gcsl_start4(p,WL,gcval_eta);
    pgc->gcsl_start4(p,d->detadt,1);

    tstep += pgc->timer() - starttime;
}

double nhflow_fsf_body::normal_width(lexer *p, slice &phi)
{
    // width of the column (i,j) along the horizontal gradient of phi, (|gx| dx + |gy| dy)/(|gx| + |gy|)
    // on square cells the cell size in all directions
    if(p->j_dir==0)
    return p->DXN[IP];

    const double gx = fabs((phi(i+1,j) - phi(i-1,j))/(p->DXP[IP] + p->DXP[IM1]));
    const double gy = fabs((phi(i,j+1) - phi(i,j-1))/(p->DYP[JP] + p->DYP[JM1]));

    if(gx+gy<1.0e-10)
    return 0.5*(p->DXN[IP] + p->DYN[JP]);

    return (gx*p->DXN[IP] + gy*p->DYN[JP])/(gx+gy);
}

void nhflow_fsf_body::set_level(lexer *p, fdm_nhf *d, slice &WL, double e1, double alpha)
{
    // column (i,j): new level, depth, the momentum scaling for momentum() and the grid velocity
    const double e0 = d->eta(i,j);
    const double wl0 = WL(i,j);
    const double wl1 = e1 + d->depth(i,j);

    d->eta(i,j) = e1;
    WL(i,j) = wl1;
    
    // volume of the level reset of this stage (budget of the hull representation, nhflow_srchull.h)
    nhflow_srchull::x13_dv += (e1 - e0)*p->DXN[IP]*p->DYN[JP];

    // (a free column next to the hull can get two changes in a stage)
    ratio(i,j) *= (wl0>p->A544 && wl1>p->A544) ? wl1/wl0 : 1.0;

    d->detadt(i,j) += (e1 - e0)/(alpha*p->dt);

    if(ratio(i,j)!=1.0)
    pending = true;
}

void nhflow_fsf_body::ring(lexer *p, fdm_nhf *d)
{
    // free columns (Hb = 0, wet, outside relaxation zones) within two cells of the footprint; of the columns that a fixed solid
    // beside the hull cuts the open part (d->openship)
    ri.clear();
    rj.clear();
    aring = 0.0;

    const int r = 2;

    SLICELOOP4
    if(Hb(i,j)<=0.0 && p->wet[IJ]==1 && !nhflow_bodyflux::fixed_column(d,IJ) && (pflow_==nullptr || !pflow_->relax_zone(p->XP[IP],p->YP[JP])))
    {
        bool near=false;

        for(int qi=-r; qi<=r && !near; ++qi)
        for(int qj=(p->j_dir==1?-r:0); qj<=(p->j_dir==1?r:0) && !near; ++qj)
        {
            const int ii=i+qi, jj=j+qj;

            if(ii<-1 || ii>p->knox || jj<-1 || jj>p->knoy)
            continue;

            if(Hb(ii,jj)>0.0)
            near=true;
        }

        if(near)
        {
        ri.push_back(i);
        rj.push_back(j);
        aring += (d->openship ? d->QMB[IJ] : 1.0)*p->DXN[IP]*p->DYN[JP];
        }
    }
}

// X 15 11: open part of the water surface in the column (i,j), from the distance to the hull at the top face of the column
// (phitop at the centre of the top cell, its gradient along the column from FB). 0 where the bottom of the hull lies in the
// top cell: thick layers in deep water
double nhflow_fsf_body::surface_open(lexer *p, fdm_nhf *d, slice &WL)
{
    if(p->knoz<2)
    return 1.0;

    k = p->knoz-1;

    const double wl = MAX(WL(i,j),1.0e-6);
    const double gz = MIN(MAX((d->FB[IJK] - d->FB[IJKm1])/(p->DZP[KM1]*wl),-1.0),1.0);
    const double ft = phitop(i,j) + 0.5*p->DZN[KP]*wl*gz;

    double w = fabs((phitop(i+1,j) - phitop(i-1,j))/(p->DXP[IP] + p->DXP[IM1]))*p->DXN[IP];

    if(p->j_dir==1)
    w += fabs((phitop(i,j+1) - phitop(i,j-1))/(p->DYP[JP] + p->DYP[JM1]))*p->DYN[JP];

    return w>1.0e-10 ? MIN(MAX(0.5 + ft/w,0.0),1.0) : (ft>0.0 ? 1.0 : 0.0);
}

// X 15 11: the water that the new level of a cut column (dwater) adds or removes is taken from or given to the free columns
// next to it, in proportion to their open water surface. Without this the column was a source: at the raked bow of a barge
// in front of the jet from a lock gate, top cells open by 0.48, the water flowed out of the cut columns and the level of the
// free surface filled them again, up to 2.3 m3/s with 5.7 m3/s through the gate. Nothing stopped it, because the level that
// should fall was held. Since the cells of these columns keep their momentum in the vertical diffusion (nhflow_idiff_u.cpp)
// this flow was strong; before, it was braked every step.
// Returns the water without a free column next to it.
double nhflow_fsf_body::cut_water(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL, double alpha)
{
    double rest = 0.0;
    
    const int kt = p->knoz-1;

    auto wall = [&](int ii, int jj)
    {
        return (ii<0 && p->nb1<0) || (ii>=p->knox && p->nb4<0)
            || (p->j_dir==1 && ((jj<0 && p->nb3<0) || (jj>=p->knoy && p->nb2<0)));
    };

    // open water surface of a free column, 0 where there is none
    auto area = [&](int ii, int jj)
    {
        const int q2 = (ii-p->imin)*p->jmax + (jj-p->jmin);

        if(wall(ii,jj) || p->wet[q2]==0 || Hb(ii,jj)>0.0 || nhflow_bodyflux::fixed_column(d,q2)
           || (pflow_!=nullptr && pflow_->relax_zone(p->XP[ii+marge],p->YP[jj+marge])))
        return 0.0;

        return MAX(d->MBZ[q2*p->kmax + kt-p->kmin],d->openship && d->QMB[q2]<1.0 ? nhflow_bodyflux::bshare : 0.5)*p->DXN[ii+marge]*p->DYN[jj+marge];
    };

    // per area of the free columns
    const int nf = int(fi.size());

    for(int n=0; n<nf; ++n)
    {
        i = fi[n];
        j = fj[n];

        if(dwater(i,j)==0.0)
        continue;

        double a = area(i+1,j) + area(i-1,j);

        if(p->j_dir==1)
        a += area(i,j+1) + area(i,j-1);

        if(a<=0.0)
        rest += dwater(i,j);

        dwater(i,j) = a>0.0 ? dwater(i,j)/a : 0.0;
    }

    pgc->gcsl_start4(p,dwater,1);

    auto from = [&](int ii, int jj)
    {
        return (!wall(ii,jj) && Hb(ii,jj)>0.0) ? dwater(ii,jj) : 0.0;
    };

    const int nr = int(ri.size());

    for(int n=0; n<nr; ++n)
    {
        i = ri[n];
        j = rj[n];

        double de = from(i+1,j) + from(i-1,j);

        if(p->j_dir==1)
        de += from(i,j+1) + from(i,j-1);

        if(de==0.0)
        continue;

        const double e0 = d->eta(i,j);

        if(e0 - de + d->depth(i,j) > 2.0*p->A544)
        set_level(p,d,WL,e0-de,alpha);
    }
    
    return rest;
}

double nhflow_fsf_body::gsum(ghostcell *pgc, double v)
{
    // patches (mesh refinement) are local: no communication
    return patch ? v : pgc->globalsum(v);
}

int nhflow_fsf_body::gsum_i(ghostcell *pgc, int v)
{
    return patch ? v : pgc->globalisum(v);
}

void nhflow_fsf_body::solve(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // harmonic extension of eta over the footprint (red-black SOR, warm start). Converged on the residual
    // |mean of the neighbours - value| < 1e-6 DXM; the halo is exchanged after each colour only when the
    // footprint spans ranks
    const int nf = int(fi.size());
    const int nrank = patch ? 1 : pgc->globalisum(nf>0 ? 1 : 0);
    const double tol = 1.0e-6*MAX(p->DXM,1.0e-12);
    const int itmax = 500;
    const int ncheck = 4;

    // SOR factor of the model problem with N cells across the footprint
    const double N = (p->j_dir==1) ? sqrt(double(nfoot)) : double(nfoot);
    omega = 2.0/(1.0 + sin(PI/(N + 1.0)));
    omega = MIN(MAX(omega,1.0),1.9);

    auto add = [&](int ii, int jj, double w, double &s, double &ws)
    {
        // wall: Neumann (the face does not enter the Laplacian); on a patch the ghost columns hold
        // the parent level (or a wall copy) and are used as they are
        if(!patch)
        {
            if((ii<0 && p->nb1<0) || (ii>=p->knox && p->nb4<0))
            return;

            if(p->j_dir==1)
            if((jj<0 && p->nb3<0) || (jj>=p->knoy && p->nb2<0))
            return;
        }

        if(p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)]==0 || nhflow_bodyflux::fixed_column(d,(ii-p->imin)*p->jmax + (jj-p->jmin)))
        return;

        s  += w*(Hb(ii,jj)>0.0 ? etaext(ii,jj) : d->eta(ii,jj));
        ws += w;
    };

    int it;

    for(it=0; it<itmax; ++it)
    {
        double rmax = 0.0;

        // red-black, the colour from the global index, with a halo exchange after each colour: the same iteration
        // on every partition. A sweep in the order of the list with one exchange per sweep is Jacobi across the
        // rank boundaries, and over-relaxed (omega up to 1.9) it diverges when a large footprint spans two ranks
        for(int colour=0; colour<2; ++colour)
        {
            for(int n=0; n<nf; ++n)
            {
                i = fi[n];
                j = fj[n];

                if(((i+p->origin_i + j+p->origin_j)&1)!=colour)
                continue;

                double s=0.0, ws=0.0;

                add(i+1,j,1.0/(p->DXN[IP]*p->DXP[IP]),s,ws);
                add(i-1,j,1.0/(p->DXN[IP]*p->DXP[IM1]),s,ws);

                if(p->j_dir==1)
                {
                add(i,j+1,1.0/(p->DYN[JP]*p->DYP[JP]),s,ws);
                add(i,j-1,1.0/(p->DYN[JP]*p->DYP[JM1]),s,ws);
                }

                if(ws>0.0)
                {
                const double res = s/ws - etaext(i,j);
                etaext(i,j) += omega*res;
                rmax = MAX(rmax,fabs(res));
                }
            }

            if(nrank>1)
            pgc->gcsl_start4(p,etaext,1);
        }

        if((it+1)%ncheck==0)
        {
            if(nrank>1)
            rmax = pgc->globalmax(rmax);

            if(rmax<tol)
            {
            ++it;
            break;
            }
        }
    }

    if(nrank<=1)
    pgc->gcsl_start4(p,etaext,1);

    itstep += patch ? it : pgc->globalimax(it);
}

void nhflow_fsf_body::momentum(lexer *p, double *UH, double *VH, double *WH)
{
    // velocities of the columns whose depth level() changed (footprint and ring) stay as they are
    nhflow_srchull::x13_mx = nhflow_srchull::x13_mz = 0.0;

    if(mode==0 || !pending)
    return;

    double dmx=0.0, dmz=0.0;

    auto scale = [&](const vector<int> &ci, const vector<int> &cj)
    {
        const int nc = int(ci.size());

        for(int n=0; n<nc; ++n)
        {
            i = ci[n];
            j = cj[n];

            const double r = ratio(i,j);

            if(r!=1.0)
            KLOOP
            {
            // momentum budget of the hull representation (nhflow_srchull.h): the water added with the level carries momentum
            dmx += p->W1*UH[IJK]*(r - 1.0)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP];
            dmz += p->W1*WH[IJK]*(r - 1.0)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP];
            
            UH[IJK] *= r;
            VH[IJK] *= r;
            WH[IJK] *= r;
            }
        }
    };

    scale(fi,fj);
    scale(ri,rj);

    nhflow_srchull::x13_mx = dmx;
    nhflow_srchull::x13_mz = dmz;
    nhflow_srchull::x13_adt = alpha_last*p->dt;

    pending = false;
}

void nhflow_fsf_body::print(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
    // every X 19 steps; sweeps, volume changes and wall time are summed in between
    if(mode==0 || patch || p->count%p->X19!=0)
    return;

    double Vt=0.0, Vw=0.0;

    SLICELOOP4
    if(p->wet[IJ]==1)
    Vt += WL(i,j)*p->DXN[IP]*p->DYN[JP];

    LOOP
    if(p->wet[IJ]==1)
    Vw += (1.0 - MIN(MAX(d->FHB[IJK],0.0),1.0))*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);

    Vt = pgc->globalsum(Vt);
    Vw = pgc->globalsum(Vw);

    const double dVc = pgc->globalsum(dVcore);
    const double dVe = pgc->globalsum(dVedge);
    const double dVk = dVcomp;
    const double ts  = pgc->globalmax(tstep);

    dVedge_sum += dVe;
    ttot += ts;

    if(p->mpirank==0)
    {
        if(!out.is_open())
        {
        output_folder_of("./REEF3D_NHFLOW_6DOF/REEF3D_6DOF_pierced.dat");
        if(reefckpt_open(out,"./REEF3D_NHFLOW_6DOF/REEF3D_6DOF_pierced.dat",p->I45))
        out<<"time \t columns \t sweeps \t omega \t dV_core \t dV_trans \t dV_trans_sum \t dV_returned_sum \t V_total \t V_water \t t_step \t t_total"<<endl;
        }

        out<<p->simtime<<" \t "<<nfoot<<" \t "<<itstep<<" \t "<<omega<<" \t "<<dVc<<" \t "<<dVe<<" \t "<<dVedge_sum<<" \t "<<dVk
           <<" \t "<<Vt<<" \t "<<Vw<<" \t "<<ts<<" \t "<<ttot<<endl;
    }

    dVcore = dVedge = 0.0;
    tstep = 0.0;
    itstep = 0;
}
