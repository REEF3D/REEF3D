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

#include"6DOF_obj_nhflow.h"
#include<array>
#include<vector>
#include"gradient.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"nhflow_fsf_hull.h"
#include"nhflow_hullbody.h"
#include"nhflow_thinbody.h"
#include"6DOF_prof.h"
#include"nhflow_bodyflux_fixed.h"

void sixdof_obj_nhflow::hydrodynamic_forces_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL, bool finalize)
{
    sixdof_prof::scope ps_(sixdof_prof::forces);
	// forcecalc
    // X 13 2: the hull is the top of the water columns, the loads are the column integrals
    if(d->hull!=nullptr)
    {
    d->hull->forces(p,d,pgc,WL,this,finalize);
    return;
    }
    
    // X 15 8: the hull is a sharp thin body, the loads are the outer pressure on the blocked links
    // mesh refinement: every grid holds the hull, every blocked face counts on the finest grid at its centre
    // (and with placed patches, G 40 1, on the rank of that grid)
    if(d->hullbody!=nullptr && amr_grids_nhflow)
    {
    double F[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
    double S[3] = {0.0,0.0,0.0};
    
    amr_grids_nhflow([&](const nhflow_grid &g)
    {
        if(g.d->hullbody==nullptr)
        return;
        
        const std::function<bool(double,double)> keep = [&](double x, double y)
        {
            if(amr_owner_nhflow && !amr_owner_nhflow(x,y))
            return false;
            return amr_grid_nhflow(x,y).d==g.d;
        };
        
        g.d->hullbody->loads(g.p,g.d,*g.WL,&keep,F,S);
        S[1] += double(g.d->hullbody->thinbody()->nlower_local(g.p,keep));
        S[2] += g.d->hullbody->thinbody()->inner_volume_local(g.p,g.d,keep);
    });
    
    d->hullbody->finish_loads(p,d,pgc,F,finalize,S);
    return;
    }
    
    if(d->hullbody!=nullptr)
    {
    d->hullbody->forces(p,d,pgc,WL,finalize);
    return;
    }
    
    // porous body (X 16) always uses the STL integration: the (1-n) scaled envelope pressure
    // plus the volume drag from update_forcing_nhflow_porous()
    if(p->X60==1 || p->X16==1)
    force_calc_stl(p,d,pgc,WL,finalize);
    
    
    if(p->X60==2 && p->X16==0)
    {
    triangulation(p,d,pgc);
	reconstruct(p,d);
    force_calc_lsm(p,d,pgc,WL);
        
    deallocate(p,d,pgc);
    }
} 


void sixdof_obj_nhflow::force_calc_stl(lexer* p, fdm_nhf *d, ghostcell *pgc, slice &WL, bool finalize)
{
    // Pressure + viscous load on the wetted part of the STL surface.
    //
    // Each triangle is clipped against the local free surface z = wd + eta (Sutherland-Hodgman,
    // so vertices lying exactly on the surface are handled), the wetted polygon is fan-triangulated
    // and every sub-triangle is integrated with the 3-point edge-midpoint rule. That rule is exact
    // for quadratic integrands, so for a planar facet both the force (linear hydrostatic pressure)
    // and the moment (lever arm x pressure) are integrated exactly, independent of STL resolution.
    // Moment arms are the quadrature points, not the centroid of the unclipped triangle.
    
    double Fv_x,Fv_y,Fv_z;
    double Xe_p,Ye_p,Ze_p,Xe_v,Ye_v,Ze_v;
    double A;
    double vx[3],vy[3],vz[3];
    double px[4],py[4],pz[4];   // wetted polygon: a triangle clipped by a plane has at most 4 vertices
    
    A=0.0;
    Xe=Ye=Ze=Ke=Me=Ne=0.0;
    
    // distributed loads (fluid_member): the hull forces binned along the member, this rank's part
    external_strips_zero();
    
    // porous body (X 16): the pressure acts on the solid fraction only.
    // -int_V (1-n) grad p dV = -(1-n_fb) oint p n dA  (divergence theorem, n_fb const inside)
    // -> buoyancy and Froude-Krylov load on the skeleton
    const double pfac = (p->X16==1) ? (1.0 - p->X16_n) : 1.0;
    Xe_p=Ye_p=Ze_p=Xe_v=Ye_v=Ze_v=0.0;
    
    // X 15 11: the pressure sampled in the water, one and two cells off the hull (X 42 cells, if given), and brought
    // to the hull with a parabola through the two samples with the normal pressure gradient of the wall,
    // dp/dn = -rho a_b.n. The cells cut by the hull and the cells of the body hold no pressure of the water. With one
    // sample and the gradient of the wall the heave added mass of a box grew with the sample distance (the
    // acceleration of the water falls off from the hull): 1.10, 1.13, 1.17, 1.22 of the displaced mass for 0.5, 1,
    // 1.5, 2 cells.
    // The parabola is taken at the depth of the centre of the cell that holds the hull point, s doff from the hull,
    // s = |FB| of that cell / doff (at most 1/2): the discrete momentum balance of the water acts with the pressure of
    // that cell on the closed part of its faces, not with the pressure at the hull. With p(x) = p_w + g x + c x^2,
    // g = -rho a_b.n, through p(doff) = p1 and p(2 doff) = p2:
    //    p(s doff) = (4 - s^2)/3 p1 - (1 - s^2)/3 p2 + (2/3 - s + s^2/3) rho doff a_b.n
    // The last term is the load -G a_b, G the mass of the water layer of thickness (2/3 - s + s^2/3) doff (kept in
    // Gdf_). At the hull (s = 0) the heave added mass of the 2D box of B 1 m, T 0.4 m in forced heave (dx 0.1 / 0.05 m,
    // the faces of the box on the cell faces, s = 1/2) was 1.10 / 1.04 of the displaced mass (Frank 0.975), now 1.00 /
    // 1.00; a semicircle R 0.5 m (KR 0.62, R/dx 5 / 10, limit 0.69): 0.743 / 0.716, now 0.696 / 0.693; the hemisphere
    // decay (R/dx 5): a33/M 0.50, now 0.45 (Hulme 0.43); the KCS in forced heave (dx 2 m): A33/(rho V) 1.13, now 1.06
    // (strip theory 0.96). Ship Hydrodynamics validation 54.
    // Where the cell of the hull point is a cut cell with its centre in the body, the depth is taken from the water side
    // of that cell (cell_depth_nhflow). The 2D box with its bottom 0.3 / 0.5 / 0.7 of a layer into a cell had A/m
    // 1.231 / 1.219 / 1.156 (Frank 1.033 / 1.082 / 1.138), now 1.114 / 1.129 / 1.135; on the cell faces 0.980 and 1.242
    // (0.970, 1.238). The semicircle (Frank 0.611) R/dx 5 / 10: 0.640 / 0.661 (were 0.687 / 0.686); the KCS 0.94 (strip
    // theory 0.96; was 1.05); the KVLCC2-like hull at dx 0.15 m, zero speed, 4.02 rad/s: A33/m 1.03 (strip theory 0.92;
    // was 1.09). Ship Hydrodynamics validation 58.
    // That depth made up for the pressure below a body in heave, too high by the wide pressure stencil of the faces. Beside a hull
    // in sway it left out the water between the hull and the centre of the cell: 0.41 to 0.64 of the added mass of a box of
    // 28 x 6.5 m (dx 3 and 1.5 m). With the history of the face velocities (nhflow_bodyflux::rc_carry, explicit step) the pressure
    // in the water is right in both, and the loads are taken at the hull, s = 0: the same box 0.84 to 0.92 in sway and 0.99 to
    // 1.03 in heave. The semi-implicit step (A 534) keeps the depth.
    // load_P: the loads of the pressure field load_P alone (added mass, 6DOF_obj_nhflow_addedmass.cpp)
    const bool frac = (p->X15==11);
    // the semi-implicit NHFLOW (A 510 11/12/13) samples the water level and the pressure at the sides of the hull from the
    // water side as well (ws): its columns covered by the body carry a water level of their own (the mass of the column
    // with the body in it) and in the cells of the body the pressure that holds the body velocity on the hull bottom
    // (nhflow_momentum_SI::fb_wcell); the two belong together below the keel but not at the sides of the hull, where
    // the interpolation mixed them with the water outside (floating box in waves: a mean surge force of 0.1 N against
    // 0.002 N of the explicit step, the box drifted with the waves)
    const bool ws = frac || p->A534==1;
    double Gl[6][6];
    
    for(int qa=0; qa<6; ++qa)
    for(int qb=0; qb<6; ++qb)
    Gl[qa][qb] = 0.0;
    
    // Set new time
    // the loads of the last stage belong to the end of the step (simtime is advanced after it)
    curr_time = finalize ? p->simtime + p->dt : p->simtime;
    
    // Triangles longer than two cells are halved at their longest edge until they are not (the smallest cells of each
    // direction, the same on all ranks, vertically the smaller of the two; at least 0.5 % of the size of the hull). A
    // triangle belongs to the rank of its centroid and is integrated with the fields there: the quadrature points of a long
    // one (X 185 0 with an STL of few triangles, 30 m along the side of a barge) lay far beyond the halo, where the
    // interpolation is held at the edge of the subdomain, and the loads depended on the partition (barge in a lock chamber,
    // 2 ranks against 1: 1 % along, 5 % across the ship). Three points on 30 m do not see the pressure on the hull either:
    // the transverse force was off by a quarter. The triangles of the remeshing (X 185 4, default) are shorter on grids
    // of one cell size and are not touched.
    if(dtri_[0]<0.0)
    {
        double hx = 1.0e20, hy = 1.0e20;
        
        if(p->geo_curv==1)
        hx = hy = p->DXM;
        
        else
        {
        ILOOP
        hx = MIN(hx,p->DXN[IP]);
        
        JLOOP
        hy = MIN(hy,p->DYN[JP]);
        }
        
        double Astl = 0.0;
        for(int n=0; n<tricount; ++n)
        {
            const double ax = tri_x[n][1]-tri_x[n][0], ay = tri_y[n][1]-tri_y[n][0], az = tri_z[n][1]-tri_z[n][0];
            const double bx = tri_x[n][2]-tri_x[n][0], by = tri_y[n][2]-tri_y[n][0], bz = tri_z[n][2]-tri_z[n][0];
            Astl += 0.5*sqrt(pow(ay*bz-az*by,2.0) + pow(az*bx-ax*bz,2.0) + pow(ax*by-ay*bx,2.0));
        }
        
        hx = MAX(amr_hfac*pgc->globalmin(hx), 0.005*sqrt(Astl));
        hy = MAX(amr_hfac*pgc->globalmin(hy), 0.005*sqrt(Astl));
        
        dtri_[0] = 1.0/hx;
        dtri_[1] = p->j_dir==1 ? 1.0/hy : 0.0;       // 2D: the width of the STL does not count
        dtri_[2] = 1.0/(p->j_dir==1 ? MIN(hx,hy) : hx);
    }
    
    const double Lmax = 2.0;
    std::vector<std::array<double,9>> part;
    
    // the columns inside a fixed solid (open faces, nhflow_forcing_open.cpp) hold no water and no pressure, and the samples two
    // cells off the hull reach them where the gap is narrow: for the loads they take the values of the water next to them
    nhflow_bodyflux::fixed_fill fill(p,d,WL,load_P!=nullptr ? load_P : d->P,load_P==nullptr);
    
    loads_halo(p,d,pgc,WL);
    
    for(int n=0; n<tricount; ++n)
    {
    part.clear();
    part.push_back({tri_x[n][0],tri_y[n][0],tri_z[n][0], tri_x[n][1],tri_y[n][1],tri_z[n][1], tri_x[n][2],tri_y[n][2],tri_z[n][2]});
    
    while(!part.empty())
    {     
        const std::array<double,9> T = part.back();
        part.pop_back();
        
        double lm=0.0;
        int qm=0;
        for(int q=0; q<3; ++q)
        {
            const int r = 3*((q+1)%3);
            const double l = sqrt(pow(dtri_[0]*(T[r]-T[3*q]),2.0) + pow(dtri_[1]*(T[r+1]-T[3*q+1]),2.0) + pow(dtri_[2]*(T[r+2]-T[3*q+2]),2.0));
            
            if(l>lm)
            {
            lm = l;
            qm = q;
            }
        }
        
        if(lm>Lmax)
        {
            // no part of it on this rank
            if(!amr_owner_nhflow && p->geo_curv==0)
            if(MAX(T[0],MAX(T[3],T[6]))<p->originx || MIN(T[0],MIN(T[3],T[6]))>p->endx
            || (p->j_dir==1 && (MAX(T[1],MAX(T[4],T[7]))<p->originy || MIN(T[1],MIN(T[4],T[7]))>p->endy)))
            continue;
            
            // the edge qm - qr halved, the orientation kept
            const int qr = (qm+1)%3;
            std::array<double,9> T1 = T, T2 = T;
            
            for(int c=0; c<3; ++c)
            T1[3*qr+c] = T2[3*qm+c] = 0.5*(T[3*qm+c] + T[3*qr+c]);
            
            part.push_back(T2);
            part.push_back(T1);
            continue;
        }
        
        for(int q=0; q<3; ++q)
        {
            vx[q] = T[3*q];
            vy[q] = T[3*q+1];
            vz[q] = T[3*q+2];
        }
        
		// Center of triangle
		const double xc = (vx[0] + vx[1] + vx[2])/3.0;
		const double yc = (vy[0] + vy[1] + vy[2])/3.0;
        
        // Ownership by the triangle centroid.
        // NHFLOW is decomposed in x and y only, and originz/endz are the bounds of the (sigma)
        // mesh, not physical heights -> no z test. In 2D the STL may be wider than the one-cell
        // strip -> no y test either (same convention as ray_cast_z and band_distance).
        if(amr_owner_nhflow)
        {
            if(!amr_owner_nhflow(xc,yc))
            continue;
        }
        else if(p->geo_curv==1)
        {
            // curvilinear grid (G 50): the rank of the cell that holds the centroid (grid_locate.cpp)
            int ci,cj;
            if(!p->geo_cell(xc,yc,ci,cj))
            continue;
        }
        else
        {
        if(!(xc >= p->originx && xc < p->endx))
        continue;
        
        if(p->j_dir==1 && !(yc >= p->originy && yc < p->endy))
        continue;
        }
        
        // mesh refinement (nhflow_amr): the triangle is sampled on the finest grid at its centroid
        lexer *pl = p;
        fdm_nhf *dl = d;
        slice *WLl = &WL;
        double dsm = DSM;
        if(amr_grid_nhflow)
        {
            nhflow_grid g = amr_grid_nhflow(xc,yc);
            pl = g.p;
            dl = g.d;
            WLl = g.WL;
            dsm = (g.hr>0.0) ? DSM*g.hr : DSM*pl->DXM/p->DXM;
        }
        lexer *plc = pl;
        fdm_nhf *dlc = dl;
        slice *WLc = WLl;
        
        // Normal vector (pointing outwards)
        double nx = (vy[1] - vy[0])*(vz[2] - vz[0]) - (vy[2] - vy[0])*(vz[1] - vz[0]);
        double ny = (vx[2] - vx[0])*(vz[1] - vz[0]) - (vx[1] - vx[0])*(vz[2] - vz[0]); 
        double nz = (vx[1] - vx[0])*(vy[2] - vy[0]) - (vx[2] - vx[0])*(vy[1] - vy[0]);
        const double norm = sqrt(nx*nx + ny*ny + nz*nz);
        
        if(norm<1.0e-20)
        continue;
        
        nx /= norm;
        ny /= norm;
        nz /= norm;
        
        // 2D: the y-normal end caps carry no load
        if(p->j_dir==0)
        {
            if(fabs(ny)>0.9)
            continue;
            
            ny = 0.0;
        }
        
        // X 15 11: the water level at the hull from the water side, as the pressure: at one and two cells off the hull
        // along the horizontal part of the normal, (4 eta1 - eta2)/3. At the hull itself the interpolation takes in
        // the level of the columns covered by the body, the surface extended from all around the body, which at a
        // side of the hull in waves is not the level of the water at that side. Below the keel (vertical normal)
        // it is the level of the column.
        auto eta_hull = [&](double x, double y, double z)
        {
            if(!ws)
            return pl->ccslipol4(dl->eta,x,y);
            
            const double off = sample_dist_nhflow(pl,*WLl,x,y,z,nx,ny,nz);
            
            return (4.0*pl->ccslipol4(dl->eta,x + nx*off,y + ny*off) - pl->ccslipol4(dl->eta,x + 2.0*nx*off,y + 2.0*ny*off))/3.0;
        };
        
        const double fsf_z = p->wd + eta_hull(xc,yc,(vz[0] + vz[1] + vz[2])/3.0);
        
        // Clip the triangle to the wetted side z <= fsf_z
        int np=0;
        for(int q=0; q<3; ++q)
        {
            const int r = (q+1)%3;
            const bool in_q = (vz[q] <= fsf_z);
            const bool in_r = (vz[r] <= fsf_z);
            
            if(in_q)
            {
                px[np] = vx[q];
                py[np] = vy[q];
                pz[np] = vz[q];
                ++np;
            }
            
            if(in_q != in_r)   // edge crosses the surface; vz[r]!=vz[q] is guaranteed here
            {
                const double t = (fsf_z - vz[q])/(vz[r] - vz[q]);
                px[np] = vx[q] + t*(vx[r] - vx[q]);
                py[np] = vy[q] + t*(vy[r] - vy[q]);
                pz[np] = vz[q] + t*(vz[r] - vz[q]);
                ++np;
            }
        }
        
        if(np<3)
        continue;
        
        // Fan triangulation of the wetted polygon
        for(int s=1; s<np-1; ++s)
        {
            const double ax = px[0],   ay = py[0],   az = pz[0];
            const double bx = px[s],   by = py[s],   bz = pz[s];
            const double cx = px[s+1], cy = py[s+1], cz = pz[s+1];
            
            const double crx = (by - ay)*(cz - az) - (cy - ay)*(bz - az);
            const double cry = (cx - ax)*(bz - az) - (bx - ax)*(cz - az);
            const double crz = (bx - ax)*(cy - ay) - (cx - ax)*(by - ay);
            const double A_sub = 0.5*sqrt(crx*crx + cry*cry + crz*crz);
            
            if(A_sub<1.0e-30)
            continue;
            
            // Pressure: 3-point edge-midpoint rule
            const double mx[3] = {0.5*(ax + bx), 0.5*(bx + cx), 0.5*(cx + ax)};
            const double my[3] = {0.5*(ay + by), 0.5*(by + cy), 0.5*(cy + ay)};
            const double mz[3] = {0.5*(az + bz), 0.5*(bz + cz), 0.5*(cz + az)};
            double pq[3];       // pfac p at the quadrature points, for the strips
            
            // multi-block grid: every quadrature point on the grid of this rank that holds it (amr_point_nhflow)
            if(amr_point_grid)
            {
            for(int q=0; q<3; ++q)
            {
                const double sx = mx[q] + p->X42*nx*dsm, sy = my[q] + p->X42*ny*dsm;
                amr_point_nhflow(p,sx,sy,plc,dlc,WLc,pl,dl,WLl);
                
                const double pval = pl->ccipol7V(dl->P, *WLl, dl->bed, sx, sy, mz[q] + p->X42*nz*dsm);
                const double hsp = MAX(0.0, (p->wd + pl->ccslipol4(dl->eta,mx[q],my[q]) - mz[q])*p->W1*fabs(p->W22));
                
                const double w  = A_sub/3.0;
                pq[q] = pfac*(pval + hsp);
                const double fx = -pfac*(pval + hsp)*w*nx;
                const double fy = -pfac*(pval + hsp)*w*ny;
                const double fz = -pfac*(pval + hsp)*w*nz;
                
                const double rx = mx[q] - c_(0);
                const double ry = my[q] - c_(1);
                const double rz = mz[q] - c_(2);
                
                Xe += fx;
                Ye += fy;
                Ze += fz;
                Ke += ry*fz - rz*fy;
                Me += rz*fx - rx*fz;
                Ne += rx*fy - ry*fx;
                
                Xe_p += fx;
                Ye_p += fy;
                Ze_p += fz;
            }
            pl = plc;
            dl = dlc;
            WLl = WLc;
            }
            
            else
            for(int q=0; q<3; ++q)
            {
                // non-hydrostatic pressure, optionally sampled X42 mean cell sizes off the wall
                const double doff = ws ? sample_dist_nhflow(pl,*WLl,mx[q],my[q],mz[q],nx,ny,nz) : p->X42*dsm;
                
                double pval = pl->ccipol7V(load_P!=nullptr ? load_P : dl->P, *WLl, dl->bed, mx[q] + nx*doff, 
                                                                    my[q] + ny*doff, 
                                                                    mz[q] + nz*doff);
                
                // X 15 11 (and the semi-implicit step): second sample at twice the distance, p_wall = (4 p1 - p2)/3
                // - (2/3) doff dp/dn; X 15 11 at the depth s doff of the centre of the cell of the hull point (above)
                double sq = 0.0;
                
                if(ws)
                {
                const double p2 = pl->ccipol7V(load_P!=nullptr ? load_P : dl->P, *WLl, dl->bed, mx[q] + 2.0*nx*doff, 
                                                                    my[q] + 2.0*ny*doff, 
                                                                    mz[q] + 2.0*nz*doff);
                
                if(frac)
                {
                sq = p->A534==1 ? cell_depth_nhflow(pl,dl,*WLl,mx[q],my[q],mz[q],nx,ny,nz,doff) : 0.0;
                pval = ((4.0 - sq*sq)*pval - (1.0 - sq*sq)*p2)/3.0;
                }
                
                else
                pval = (4.0*pval - p2)/3.0;
                }
                // hydrostatic pressure at the quadrature point
                const double hsp = load_P!=nullptr ? 0.0 : MAX(0.0, (p->wd + eta_hull(mx[q],my[q],mz[q]) - mz[q])*p->W1*fabs(p->W22));
                
                if(frac)
                {
                    const double rgx = mx[q] - c_(0), rgy = my[q] - c_(1), rgz = mz[q] - c_(2);
                    const double N[6] = {nx, ny, nz, rgy*nz - rgz*ny, rgz*nx - rgx*nz, rgx*ny - rgy*nx};
                    
                    for(int qa=0; qa<6; ++qa)
                    for(int qb=0; qb<6; ++qb)
                    Gl[qa][qb] += p->W1*(2.0/3.0 - sq + sq*sq/3.0)*doff*(A_sub/3.0)*N[qa]*N[qb];
                }
                
                const double w  = A_sub/3.0;
                pq[q] = pfac*(pval + hsp);
                const double fx = -pfac*(pval + hsp)*w*nx;
                const double fy = -pfac*(pval + hsp)*w*ny;
                const double fz = -pfac*(pval + hsp)*w*nz;
                
                const double rx = mx[q] - c_(0);
                const double ry = my[q] - c_(1);
                const double rz = mz[q] - c_(2);
                
                Xe += fx;
                Ye += fy;
                Ze += fz;
                Ke += ry*fz - rz*fy;
                Me += rz*fx - rx*fz;
                Ne += rx*fy - ry*fx;
                
                Xe_p += fx;
                Ye_p += fy;
                Ze_p += fz;
            }
            
            if(external_strips_on())
            {
                const double ta[3] = {ax,ay,az}, tb[3] = {bx,by,bz}, tc[3] = {cx,cy,cz};
                external_strips_tri(ta,tb,tc,pq,nx,ny,nz);
            }
            
            A += A_sub;
            
            // Viscous forces at the sub-triangle centroid
            // (not for a porous body: the envelope is not a wall, the volume drag replaces it)
            if(p->X16==1 || load_P!=nullptr)
            continue;
            
            const double gx = (ax + bx + cx)/3.0;
            const double gy = (ay + by + cy)/3.0;
            const double gz = (az + bz + cz)/3.0;
            
            hydrodynamic_viscous_forces_nhflow(pl, dl, pgc, *WLl, Fv_x, Fv_y, Fv_z, A_sub, gx, gy, gz, nx, ny, nz);
            
            Xe += Fv_x;
            Ye += Fv_y;
            Ze += Fv_z;
            external_strips_add(gx,gy,gz,Fv_x,Fv_y,Fv_z);
            Ke += (gy - c_(1))*Fv_z - (gz - c_(2))*Fv_y;
            Me += (gz - c_(2))*Fv_x - (gx - c_(0))*Fv_z;
            Ne += (gx - c_(0))*Fv_y - (gy - c_(1))*Fv_x;
            
            Xe_v += Fv_x;
            Ye_v += Fv_y;
            Ze_v += Fv_z;
        }
    }
	}
    
	fill.restore();
    
	// Communication with other processors
    A = pgc->globalsum(A);
    
	Xe = pgc->globalsum(Xe);
	Ye = pgc->globalsum(Ye);
	Ze = pgc->globalsum(Ze);
	Ke = pgc->globalsum(Ke);
	Me = pgc->globalsum(Me);
	Ne = pgc->globalsum(Ne);
    
	Xe_p = pgc->globalsum(Xe_p);
	Ye_p = pgc->globalsum(Ye_p);
	Ze_p = pgc->globalsum(Ze_p);
	Xe_v = pgc->globalsum(Xe_v);
	Ye_v = pgc->globalsum(Ye_v);
	Ze_v = pgc->globalsum(Ze_v);
    
    // X 15 11: the layer of water between the hull and the sample points
    if(frac)
    {
        for(int qa=0; qa<6; ++qa)
        for(int qb=0; qb<6; ++qb)
        Gdf_(qa,qb) = pgc->globalsum(Gl[qa][qb]);
        
        // the loads of a pressure field alone: no layer, no weight, no output
        if(load_P!=nullptr)
        {
            if(p->j_dir==0)
            Ye = Ke = Ne = 0.0;
            
            return;
        }
        
        // the acceleration of the body in the projection of this stage (the one of its last RK stage)
        // (prescribed degrees of freedom: from the velocities of the last two time steps)
        Eigen::Matrix<double,6,1> ab = am_prev_;
        
        for(int qa=0; qa<6; ++qa)
        if(rb.fixed(qa))
        ab(qa) = afd_(qa);
        
        const Eigen::Matrix<double,6,1> Fg = -Gdf_*ab;
        
        Xe += Fg(0);
        Ye += Fg(1);
        Ze += Fg(2);
        Ke += Fg(3);
        Me += Fg(4);
        Ne += Fg(5);
        
        Xe_p += Fg(0);
        Ye_p += Fg(1);
        Ze_p += Fg(2);
    }
    
    // porous body: add the Darcy-Forchheimer drag reaction (already global sums).
    // It is written to the viscous columns of the force file.
    if(p->X16==1)
    {
        Xe += Xd;
        Ye += Yd;
        Ze += Zd;
        Ke += Kd;
        Me += Md;
        Ne += Nd;
        
        Xe_v = Xd;
        Ye_v = Yd;
        Ze_v = Zd;
    }
    
    // 2D: only surge, heave and pitch exist. Out-of-plane moments from an asymmetric STL
    // triangulation would otherwise enter h_ and tilt the trimesh out of the x-z plane,
    // although u_fb(3) and u_fb(5) are zeroed in update_fbvel.
    if(p->j_dir==0)
    {
        Ye = Ke = Ne = 0.0;
        Ye_p = Ye_v = 0.0;
    }
    
	// Add gravity force
	Xe += p->W20*Mass_fb;
	Ye += p->W21*Mass_fb;
	Ze += p->W22*Mass_fb;
    
    
    // Print results	
    if (p->mpirank==0 && finalize==1) 
    {
        printforce<<curr_time<<" \t "<<Xe<<" \t "<<Ye<<" \t "<<Ze<<" \t "<<Ke
        <<" \t "<<Me<<" \t "<<Ne<<" \t "<<Xe_p<<" \t "<<Ye_p<<" \t "<<Ze_p<<" \t "<<Xe_v<<" \t "<<Ye_v<<" \t "<<Ze_v<<endl;   
    }
}

// The ghost cells of the fields that the loads sample, three layers with the corners, as on one rank. The halo of P has two
// current layers, and the ghost cells of the neighbour beyond a wall are in no halo: beside a wall (a ship in a lock, a body in
// a flume) the samples at the boundary of two ranks took old values or zeros from there.
void sixdof_obj_nhflow::loads_halo(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
    if(p->mpi_size==1 || amr_owner_nhflow || p->geo_curv==1 || loads_halo_==0)
    return;
    
    const int h = 3;
    const int nbm[2] = {p->nb1, p->j_dir==1 ? p->nb3 : -1};
    const int nbp[2] = {p->nb4, p->j_dir==1 ? p->nb2 : -1};
    
    auto rank = [](int q) {return q<0 ? MPI_PROC_NULL : q;};
    
    // only for neighbours with the same extent along the boundary
    if(loads_halo_<0)
    {
        const int own[2][2] = {{p->origin_j,p->knoy},{p->origin_i,p->knox}};
        int ok=1;
        
        for(int dir=0; dir<2; ++dir)
        for(int side=0; side<2; ++side)
        {
            int nb[2] = {own[dir][0],own[dir][1]};
            MPI_Sendrecv(own[dir],2,MPI_INT,rank(side==0 ? nbm[dir] : nbp[dir]),7710+2*dir+side,
                         nb,2,MPI_INT,rank(side==0 ? nbp[dir] : nbm[dir]),7710+2*dir+side,pgc->mpi_comm,MPI_STATUS_IGNORE);
            
            if(nb[0]!=own[dir][0] || nb[1]!=own[dir][1])
            ok=0;
        }
        
        loads_halo_ = pgc->globalimin(ok);
        
        if(loads_halo_==0)
        return;
    }
    
    // field, values per column
    std::vector<std::pair<double*,int>> F;
    
    if(load_P!=nullptr)
    F.push_back({load_P,p->kmaxF});
    
    else
    F = {{d->P,p->kmaxF},{p->ZSN,p->kmaxF},{d->U,p->kmax},{d->V,p->kmax},{d->W,p->kmax},{d->eta.V,1},{WL.V,1},{d->bed.V,1}};
    
    int nv=0;
    for(auto &f : F)
    nv += f.second;
    
    std::vector<double> sb,rb;
    
    // x with the rows beyond the walls, then y with the new halo of x: the corners come with it
    for(int dir=0; dir<2; ++dir)
    {
        if(dir==1 && p->j_dir==0)
        break;
        
        const int nd = dir==0 ? p->knox : p->knoy;
        const int nt = dir==0 ? p->knoy : p->knox;
        const int ht = (dir==0 && p->j_dir==0) ? 0 : h;
        const int len = h*(nt+2*ht)*nv;
        
        sb.resize(len);
        rb.resize(len);
        
        auto pack = [&](std::vector<double> &b, int i0, bool put)
        {
            size_t c=0;
            
            for(auto &f : F)
            for(int a=i0; a<i0+h; ++a)
            for(int t=-ht; t<nt+ht; ++t)
            {
                const int ia = dir==0 ? a : t;
                const int ja = dir==0 ? t : a;
                double *v = f.first + ((ia-p->imin)*p->jmax + (ja-p->jmin))*f.second;
                
                for(int q=0; q<f.second; ++q, ++c)
                {
                    if(put)
                    v[q] = b[c];
                    
                    else
                    b[c] = v[q];
                }
            }
        };
        
        for(int side=0; side<2; ++side)
        {
            const int to = rank(side==0 ? nbm[dir] : nbp[dir]);
            const int from = rank(side==0 ? nbp[dir] : nbm[dir]);
            
            pack(sb,side==0 ? 0 : nd-h,false);
            MPI_Sendrecv(sb.data(),len,MPI_DOUBLE,to,7720+2*dir+side,rb.data(),len,MPI_DOUBLE,from,7720+2*dir+side,pgc->mpi_comm,MPI_STATUS_IGNORE);
            
            if(from!=MPI_PROC_NULL)
            pack(rb,side==0 ? nd : -h,true);
        }
    }
}

// multi-block grid (amr_point_grid): the grid of this rank that holds the quadrature point (x,y): a patch or block piece,
// level 0 (the native grid with its ring) where it holds the point, else the grid of the centroid (plc, dlc, WLc)
void sixdof_obj_nhflow::amr_point_nhflow(lexer *p, double x, double y, lexer *plc, fdm_nhf *dlc, slice *WLc,
                                         lexer *&pl, fdm_nhf *&dl, slice *&WLl)
{
    nhflow_grid g = amr_grid_nhflow(x,y);
    int a,b;
    
    if(g.p!=p || plc==p || p->geo_cell(x,y,a,b))
    {
        pl = g.p;
        dl = g.d;
        WLl = g.WL;
        return;
    }
    
    pl = plc;
    dl = dlc;
    WLl = WLc;
}

// X 15 11 with the semi-implicit step: the depth s (in units of doff) at which the hull pressure is taken, for the hull point (x,y,z) with the normal n
// into the water. In the water the discrete momentum balance acts with the pressure of the cell that holds the hull
// point: s = FB/doff at its centre (at most 1/2). A cut cell whose centre lies in the body (kap > 1/2) is forced with the
// body, and its water with it: the flow sees the body at the water side of that cell, as if the hull lay on the cell
// face (the pressure below a 2D box whose bottom is 0.3 of a layer into a cell is that of the box with its bottom on the
// face). There the pressure is taken at the centre of the next cell along the normal, s = (FB + w)/doff, w the width of
// the cell along the normal. The two are blended in with L = (kap - 0.35)/0.35, the range in which the flow goes over
// from the one to the other (the forcing tau = 2 kap - 1 starts at kap = 1/2; below the box at 2.63 / 2.65 / 2.67 m,
// kap 0.7 / 0.5 / 0.3, the pressure 0.1 m below the bottom was that of the box on the face / halfway / 0.1 of the way).
double sixdof_obj_nhflow::cell_depth_nhflow(lexer *pl, fdm_nhf *dl, slice &WLl, double x, double y, double z,
                                             double nx, double ny, double nz, double doff)
{
    const int marge = increment::marge;
    const int ii = MAX(0, MIN(pl->knox-1, pl->posc_i(x)));
    const int jj = (pl->j_dir==1) ? MAX(0, MIN(pl->knoy-1, pl->posc_j(y))) : 0;
    const int kk = MAX(0, MIN(pl->knoz-1, pl->posc_sig(ii,jj,z)));
    const int q = (ii-pl->imin)*pl->jmax*pl->kmax + (jj-pl->jmin)*pl->kmax + kk-pl->kmin;
    
    const double fb = dl->FB[q];
    const double dd = MAX(doff,1.0e-12);
    const double so = MIN(fabs(fb)/dd, 0.5);
    
    if(dl->MBETA==nullptr)
    return so;
    
    const double kap = 1.0 - (dl->openship ? dl->HMB[q] : dl->MBETA[q]);
    const double L = MIN(MAX((kap - 0.35)/0.35, 0.0), 1.0);
    
    if(L<=0.0)
    return so;
    
    const double w = sqrt(pow(nx*pl->DXN[ii+marge],2.0) + (pl->j_dir==1 ? pow(ny*pl->DYN[jj+marge],2.0) : 0.0)
                        + pow(nz*pl->DZN[kk+marge]*MAX(WLl(ii,jj),1.0e-6),2.0));
    
    const double sn = (fb + w)/dd;
    
    return MIN(MAX((1.0 - L)*(fb>0.0 ? so : 0.0) + L*sn, 0.0), 1.0);
}

// X 15 11: distance of the pressure sample point from the hull at (x,y,z) with the outward normal n: X 42 cells
// (1 if not given) in the direction of the normal, the cell of the point with its height in the water column
double sixdof_obj_nhflow::sample_dist_nhflow(lexer *pl, slice &WLl, double x, double y, double z, double nx, double ny, double nz)
{
    const int marge = increment::marge;
    const double c = pl->X42>0.0 ? pl->X42 : 1.0;
    
    if(pl->geo_curv==1)
    return c*DSM;
    
    const int ii = MAX(0, MIN(pl->knox-1, pl->posc_i(x)));
    const int jj = (pl->j_dir==1) ? MAX(0, MIN(pl->knoy-1, pl->posc_j(y))) : 0;
    const int kk = MAX(0, MIN(pl->knoz-1, pl->posc_sig(ii,jj,z)));
    
    return c*(fabs(nx)*pl->DXN[ii+marge] + (pl->j_dir==1 ? fabs(ny)*pl->DYN[jj+marge] : 0.0) + fabs(nz)*pl->DZN[kk+marge]*MAX(WLl(ii,jj),1.0e-6));
}
