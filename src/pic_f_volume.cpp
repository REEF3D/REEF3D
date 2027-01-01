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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"pic_f.h"
#include"pic_gfm.h"
#include"pjm_corr_device.h"
#include"solid_closed.h"
#include"cfd_ghost_device.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"levelset_solid_extend.h"
#include"poisson.h"
#include"solver.h"
#include"field1.h"
#include"field2.h"
#include"field3.h"
#include"field4.h"
#include<algorithm>
#include<cmath>
#include<vector>

// The volume of the water (F 81 1, 2): every particle stands for the same water through the whole run
// (pic_data::vol), so the water keeps its volume as long as the particles neither spread nor crowd.
// They did: the velocity interpolated to a particle is not free of divergence as that of the faces
// is, and the errors of the steps add up. In the 2D dam break the density of the particles was off by
// 13 % (rms) after a second, cells ran empty, the reseeding (F 86) filled them, and the water grew by
// 15 % in 1.5 s.
//
// Every step, after the surface: the density of the particles at the cell centres,
//     r = sum_particles V_p N / sum_seeding V N,
// N the trilinear weights and the sum below over the positions of the seeding in the fluid (1 next to
// walls and solids too), and the displacement d of the particles that takes the error out,
//     div d = r - 1,  d = - grad q,  q = 0 at the free surface, no displacement through walls
// (Kugelstadt et al. 2021, Implicit density projection for volume conserving liquids). This is the
// Poisson equation of the pressure in the water (matrix and ghost fluid method at the surface of
// F 81 1, pic_gfm.cpp) with r - 1 on the right-hand side, solved by the pressure solver to 1e-3.
// Within a cell of the surface only r > 1 counts (there r < 1 is the surface, not a gap). Left out are
//  - the relaxation zones, whose columns follow the waves (pic_f::zone_stretch),
//  - 3 cells at an inflow or outflow: the particles come and go there row by row, and r with them,
//  - a cell around a floating body: the fluid part of the cells comes in steps of the seeding positions
//    and jumps as the body moves (heave decay: 1.3 mm off the level set with them, 0.4 mm without).
// A particle keeps its velocity plus the change of the water velocity between the two positions, as in
// the redistribution (F 78), which stays: it spreads the particles within the cells, this moves them
// between the cells.

// the water of the seeding around each cell centre
void pic_f::volume_support(lexer *p, fdm *a)
{
    const bool d3 = p->j_dir==1;
    const int ny = d3 ? npd : 1;
    const int fm = fmarg;
    const int jlo = d3 ? -fm : 0;
    const int ny_g = d3 ? p->knoy + 2*fm : 1;
    const int nz_g = p->knoz + 2*fm;

    vnorm.assign(size_t(p->knox)*p->knoy*p->knoz,0.0);

    for(int ci=-1; ci<=p->knox; ++ci)
    for(int cj=(d3 ? -1 : 0); cj<=(d3 ? p->knoy : 0); ++cj)
    for(int ck=-1; ck<=p->knoz; ++ck)
    {
        const double vc = cellvolume(p,ci,cj,ck)/double(npc);

        for(int qi=0; qi<npd; ++qi)
        for(int qj=0; qj<ny; ++qj)
        for(int qk=0; qk<npd; ++qk)
        {
            const double x = p->XN[ci+marge] + (double(qi)+0.5)/double(npd)*p->DXN[ci+marge];
            const double y = d3 ? p->YN[cj+marge] + (double(qj)+0.5)/double(npd)*p->DYN[cj+marge] : p->YP[cj+marge];
            const double z = p->ZN[ck+marge] + (double(qk)+0.5)/double(npd)*p->DZN[ck+marge];

            if(x<xglo_s || x>xglo_e || z<zglo_s || z>zglo_e || (d3 && (y<yglo_s || y>yglo_e)))
            continue;

            // in the fluid: as pic_f::support found it for the surface of this step
            if(!fluid[size_t(((ci+fm)*ny_g + (cj-jlo))*nz_g + (ck+fm))*npc + (qi*ny + qj)*npd + qk])
            continue;

            const double vq = vc*pore(p,a,x,y,z);
            int ii[8], jj[8], kk[8];
            double w[8];
            const int n = stencil(p,4,x,y,z,ii,jj,kk,w);

            for(int m=0; m<n; ++m)
            if(ii[m]>=0 && ii[m]<p->knox && jj[m]>=0 && jj[m]<p->knoy && kk[m]>=0 && kk[m]<p->knoz)
            vnorm[lid(p,ii[m],jj[m],kk[m])] += vq*w[m];
        }
    }
}

// the density of the particles at the cell centres; 1 where a solid takes more than 3/4 of the
// surroundings
void pic_f::volume_density(lexer *p, fdm *a, ghostcell *pgc, std::vector<double> &r)
{
    pic_lap lap(pic_lap::DENSITY);

    if(vnorm.empty() || p->X10>0 || pic_dem_bodies(p))
    volume_support(p,a);

    filled(r,vnorm.size(),0.0);
    const bool d3 = p->j_dir==1;

    // (to the cells lo ... hi-1 along x)
    auto deposit = [&](int lo, int hi, double x, double y, double z, double vol) __attribute__((noinline))
    {
        // beyond an open boundary (F 76 1, B 60)
        if(x<xglo_s || x>=xglo_e)
        return;

        int i0, j0=0, k0, in;
        double tx, ty=0.0, tz, tn;
        place(p,0,x,i0,tx,in,tn);
        if(i0+1<lo || i0>=hi)
        return;
        if(d3)
        place(p,1,y,j0,ty,in,tn);
        place(p,2,z,k0,tz,in,tn);

        const double wx[2] = {1.0-tx, tx}, wy[2] = {1.0-ty, ty}, wz[2] = {1.0-tz, tz};

        for(int ia=0; ia<2; ++ia)
        if(i0+ia>=lo && i0+ia<hi)
        for(int ib=0; ib<(d3 ? 2 : 1); ++ib)
        if(j0+ib>=0 && j0+ib<p->knoy)
        for(int ic=0; ic<2; ++ic)
        if(k0+ic>=0 && k0+ic<p->knoz)
        r[lid(p,i0+ia,j0+ib,k0+ic)] += vol*(wx[ia]*wy[ib]*wz[ic]);
    };

    auto sums = [&]()
    {
    slabs(p,0,p->knox,2,0.0,[&](int lo, int hi, auto part)
    {
        part([&](const pic_data *q, const pic_data *e)
        {
            for(; q<e; ++q)
            deposit(lo,hi,q->x,q->y,q->z,q->vol);
        });
    });
    };

    // on the device (N 60)
    if(dev_density(p,r))
    {
        if(dev_check())
        {
        std::vector<double> d(r.size(),0.0);
        d.swap(r);
        sums();
        dev_say("density",d,r);
        d.swap(r);
        }
    }
    else
    sums();

    std::vector<double> H;
    halo(p,pgc,H);

    for(size_t m=0; m+NH<=H.size(); m+=NH)
    deposit(0,p->knox,H[m],H[m+1],H[m+2],H[m+3]);

    planes(p,[&](int i0, int i1)
    {
    for(int ci=i0; ci<i1; ++ci)
    for(int cj=0; cj<p->knoy; ++cj)
    for(int ck=0; ck<p->knoz; ++ck)
    {
        const int l = lid(p,ci,cj,ck);
        r[l] = vnorm[l]>0.25*cellvolume(p,ci,cj,ck)*(porous ? std::min(1.0,a->porosity(ci,cj,ck)) : 1.0) ? r[l]/vnorm[l] : 1.0;
    }
    });
}

void pic_f::volume_correct(lexer *p, fdm *a, ghostcell *pgc)
{
    pic_lap lap(pic_lap::SOLVE);

    if(!flipmode)
    return;

    std::vector<double> &r = tmp_r;
    volume_density(p,a,pgc,r);

    // the matrix of the pressure in the water, with the density of the water everywhere
    field4 q(p);

    LOOP
    q(i,j,k) = 0.0;

    cfd_host_start4(p,pgc,q,40);

    const double N44 = p->N44;
    const double tol = std::max(N44,1.0e-3);

    // N 60: the solve with the levels of the projection on the device; the sources need no matrix there
    bool ondev = false;

    if(pjm_corr_device::takes_volume(p))
    {
    volume_source(p,a,r,false);
    ondev = pjm_corr_device::volume(p,a,q,tol);
    }

    if(!ondev)
    {
    int n=0;
    LOOP
    {
    a->rhsvec.V[n] = 0.0;
    ++n;
    }

    const double W3 = p->W3;
    p->W3 = p->W1;
    ppois->start(p,a,q);
    p->W3 = W3;

    if(!single)
    pic_gfm_matrix(p,a);

    volume_source(p,a,r);

    const int iter = p->solveriter;
    p->N44 = tol;
    psolv->start(p,a,pgc,q,a->rhsvec,5);
    p->N44 = N44;
    p->solveriter = iter;
    }

    cfd_host_start4(p,pgc,q,40);

    pic_lap laps(pic_lap::SHIFT);

    // the displacement at the faces, extended into the air as the velocity (uo, vo, wo: free after g2p,
    // they hold the velocity of the start of the step; none through the inflow and the outflow)
    rows(p,[&](int s, int e)
    {
        std::fill(uo->V+s,uo->V+e,0.0);
        std::fill(vo->V+s,vo->V+e,0.0);
        std::fill(wo->V+s,wo->V+e,0.0);
    });

    planes(p,[&](int i0, int i1)
    {
    for(int i=i0; i<i1; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    {
        if(i<p->knox-p->ulast && p->flag1[IJK]>0)
        (*uo)(i,j,k) = solid_face_closed(p,a,i,j,k,1,0,0) ? 0.0 : -pic_gfm_grad(p,a,q,i,j,k,1,0,0,p->DXP[IP])/p->W1*facedarcy(p,a,0,i,j,k);

        if(p->j_dir==1 && j<p->knoy-p->vlast && p->flag2[IJK]>0)
        (*vo)(i,j,k) = solid_face_closed(p,a,i,j,k,0,1,0) ? 0.0 : -pic_gfm_grad(p,a,q,i,j,k,0,1,0,p->DYP[JP])/p->W1*facedarcy(p,a,1,i,j,k);

        if(k<p->knoz-p->wlast && p->flag3[IJK]>0)
        (*wo)(i,j,k) = solid_face_closed(p,a,i,j,k,0,0,1) ? 0.0 : -pic_gfm_grad(p,a,q,i,j,k,0,0,1,p->DZP[KP])/p->W1*facedarcy(p,a,2,i,j,k);
    }
    });

    for(int c=0; c<3; ++c)
    if(!carried[c].empty())
    clear(p,carried[c],char(0));

    extend(p,a,pgc,*uo,*uo,0,3,true);
    extend(p,a,pgc,*vo,*vo,1,3,true);
    extend(p,a,pgc,*wo,*wo,2,3,true);

    volume_move(p,a);

    xchange(p,pgc);
}

// the right-hand side, r - 1 in the cells of the water (rhsvec in the order of LOOP), with the matrix in a->M
void pic_f::volume_source(lexer *p, fdm *a, const std::vector<double> &r, bool matrix)
{
    // within 3 cells of the inflow with particles (B 60) or of an outflow
    auto open_end = [&](int ci, int cj, int ck)
    {
        if(inflowsrc && !wavein && ci+p->origin_i<3)
        return true;

        return ci+p->origin_i>=p->gknox-3 && xloc_e==xglo_e
            && p->flag1[(p->knox-p->imin)*p->jmax*p->kmax + (cj-p->jmin)*p->kmax + ck-p->kmin]==OUTFLOW_FLAG;
    };

    // without the matrix (the solve on a device, no closed faces there): a cell of the water next to it
    auto wet_next = [&](int ci, int cj, int ck)
    {
        const int d[6][3] = {{1,0,0},{-1,0,0},{0,0,1},{0,0,-1},{0,1,0},{0,-1,0}};

        for(int m=0; m<(p->j_dir==1 ? 6 : 4); ++m)
        if(p->flag4[(ci+d[m][0]-p->imin)*p->jmax*p->kmax + (cj+d[m][1]-p->jmin)*p->kmax + ck+d[m][2]-p->kmin]>0
           && pic_gfm_water(p,a,ci+d[m][0],cj+d[m][1],ck+d[m][2]))
        return true;

        return false;
    };

    // the rows of the planes
    std::vector<int> row(p->knox+1,0);

    planes(p,[&](int i0, int i1)
    {
    for(int i=i0; i<i1; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    if(p->flag4[IJK]>0)
    ++row[i+1];
    });

    for(int i=0; i<p->knox; ++i)
    row[i+1] += row[i];

    inzone(p,p->XP[marge],p->YP[marge]);

    planes(p,[&](int i0, int i1)
    {
    int n = row[i0];

    for(int i=i0; i<i1; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    if(p->flag4[IJK]>0)
    {
        double s = 0.0;

        const bool open = matrix ? (a->M.n[n]!=0.0 || a->M.s[n]!=0.0 || a->M.w[n]!=0.0 || a->M.e[n]!=0.0
                       || a->M.t[n]!=0.0 || a->M.b[n]!=0.0) : wet_next(i,j,k);

        if(open && pic_gfm_water(p,a,i,j,k) && !inzone(p,p->XP[IP],p->YP[JP]) && !open_end(i,j,k))
        {
        s = r[lid(p,i,j,k)] - 1.0;

        // next to a floating body
        if((p->X10>0 || pic_dem_bodies(p)) && a->fb(i,j,k) < p->DXM)
        s = 0.0;

        if(a->phi(i,j,k) < p->DXM)
        s = std::max(s,0.0);

        s = std::max(-VRATE,std::min(VRATE,s));

        if(porous)
        s *= std::min(1.0,a->porosity(i,j,k));
        }

        a->rhsvec.V[n] = s;
        ++n;
    }
    });
}

// the particles by the displacement in uo, vo, wo
void pic_f::volume_move(lexer *p, fdm *a)
{
    std::vector<pic_data> Q;
    if(dev_check() && dev_use(p))
    Q = dev_copy();

    if(dev_shift(p,a))
    {
        if(dev_check())
        {
        for(auto &t : Q)
        volume_move_one(p,a,t);
        dev_say("volume shift",dev_copy(),Q);
        }
        return;
    }

    dev_host();

    each([&](size_t s, size_t e)
    {
    for(size_t n=s; n<e; ++n)
    volume_move_one(p,a,P[n]);
    });
}

void pic_f::volume_move_one(lexer *p, fdm *a, pic_data &t)
{
    if(t.x<xglo_s)
    return;

    const double x0=t.x, y0=t.y, z0=t.z;
    const double por = pore(p,a,x0,y0,z0);
    const places at = locate(p,x0,y0,z0);
    double dx,dy,dz;
    value3(p,*uo,*vo,*wo,at,dx,dy,dz);
    dx /= por;
    dy /= por;
    dz /= por;
    const double d = std::sqrt(dx*dx + dy*dy + dz*dz);

    if(d<=0.0)
    return;

    // at most half a cell
    const double f = std::min(1.0, 0.5*p->DXM/d);
    double x = x0+f*dx, y = y0+f*dy, z = z0+f*dz;

    if(x>=xglo_e || x<xglo_s || !domain(p,x,y,z))
    return;

    const places to = locate(p,x,y,z);

    if(blocked(p,a,x,y,z,to))
    return;

    // not a drop at a solid: with the few sub-cells of the fluid around it, it counts as water that is too dense, and was
    // lifted in every step by as much as it fell, while its velocity grew
    double fd, nd[3];

    if(drop_at_solid(p,a,t,at,fd,nd))
    return;

    t.x = x;
    t.y = y;
    t.z = z;

    double u0,v0,w0,u1,v1,w1;
    value3(p,*uw,*vw,*ww,at,u0,v0,w0);
    value3(p,*uw,*vw,*ww,to,u1,v1,w1);

    t.u += u1-u0;
    if(p->j_dir==1)
    t.v += v1-v0;
    t.w += w1-w0;
}
