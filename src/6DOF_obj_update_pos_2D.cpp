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
Authors: Tobias Martin, Hans Bihs
--------------------------------------------------------------------*/

#include"6DOF_obj_2D.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"

void sixdof_obj_2D::update_position_2D(lexer *p, ghostcell *pgc, slice &fsglobal)
{
    // Calculate new position
    rb.euler_angles();
    
    // Update STL mesh
    update_trimesh_2D(p,pgc);

    // Update angular velocities 
    rb.update_omega();
    
    // the whole grid once after the window was switched on (ship_window)
    if(wcopy)
    {
    SLICELOOP4
    fsglobal(i,j) = fs(i,j);

    wcopy = false;
    }

    else
    WSLICELOOP4
    fsglobal(i,j) = fs(i,j);
    
    wgcsl(p,pgc,fsglobal);
    
    // the pose and velocity: in the 6DOF log files (REEF3D_*_6DOF), no longer on the terminal
}

void sixdof_obj_2D::update_trimesh_2D(lexer *p, ghostcell *pgc)
{
	// Update position of triangles 
    // the window of SFLOW on a device: with the extent of the hull and the triangles the rays can hit (ray_cast_2D), on
    // threads (REEF3D_SFLOW_SHIP_THREADS)
    rbb = false;
    if(wwin && p->geo_curv!=1 && geom.deform==nullptr)
    {
    // a ship that lies still (moored, X 11 0): its triangles, level set and draft are those of the step before (from the
    // second step on, reini_2D)
    if(still && !wfirst && p->wd==wds && R_==Rs && c_==cs)
    {
    rbb = true;
    return;
    }

    still = p->count>0;
    ++pose_n;
    Rs = R_;
    cs = c_;
    wds = p->wd;

    const double psi = 1.0e-8*p->DXM;
    geom.transform_window(R_,c_,p->wd-psi,p->wd+psi,ship_threads(),rbx0,rbx1,rby0,rby1,rlw,rlz);
    rbb = true;
    }

    else
    {
    ++pose_n;
    geom.transform(R_,c_);
    }

    // Update floating level set function
	ray_cast_2D(p,pgc);
	reini_2D(p,pgc,fs);

    wgcsl(p,pgc,fs);
}


void sixdof_obj_2D::hold(bool on)
{
    // before: other has the place of before (keep_place); after: the new one
    std::swap(other.R,R_);
    std::swap(other.c,c_);
    std::swap(other.u,u_fb);

    for(int q=0; q<8; ++q)
    std::swap(other.wh[q],wh[q]);
}

void sixdof_obj_2D::wgcsl(lexer *p, ghostcell *pgc, slice &f)
{
    if(wwin && !wgfull && p->geo_curv!=1)
    {
        // the boundary cells near the windows, once per position
        if(wgn!=p->gcbsl4_count)
        {
        wgl.clear();
        for(int m=0; m<p->gcbsl4_count; ++m)
        if(p->gcbsl4[m][0]>=wg0 && p->gcbsl4[m][0]<wg1 && p->gcbsl4[m][1]>=wg2 && p->gcbsl4[m][1]<wg3)
        wgl.push_back(m);
        wgn = p->gcbsl4_count;
        }

    pgc->gcsl_start4_box(p,f,50,wg0,wg1,wg2,wg3,&wgl);
    }


    else
    pgc->gcsl_start4(p,f,50);
}

void sixdof_obj_2D::ship_window(lexer *p)
{
    // without the window (the CPU, NHFLOW): the whole grid
    if(!wwin || p->geo_curv==1)
    {
    wi0 = 0;
    wi1 = p->knox;
    wj0 = 0;
    wj1 = p->knoy;
    wgfull = true;
    return;
    }

    // the cells of the hull and a margin: the level set is cut at 10 cells (ray_cast_2D) and each iteration of its
    // reinitialisation (G 541, three RK3 stages with the WENO stencil of three cells) reaches 9 cells further; beyond
    // the margin the pressure is zero (fs > X 41 dx), so the window gives the pressure of the whole grid
    double xs=1.0e20, xe=-1.0e20, ys=1.0e20, ye=-1.0e20;

    // the extent from the transformation of the triangles (update_trimesh_2D: sixdof_geometry::transform_window)
    if(rbb)
    {
    xs = rbx0;
    xe = rbx1;
    ys = rby0;
    ye = rby1;
    }

    else
    for(int n=0; n<tricount; ++n)
    for(int q=0; q<3; ++q)
    {
    xs = MIN(xs,tri_x[n][q]);
    xe = MAX(xe,tri_x[n][q]);
    ys = MIN(ys,tri_y[n][q]);
    ye = MAX(ye,tri_y[n][q]);
    }

    const int m = 16 + 9*MAX(p->G541,1) + int(ceil(p->X41));

    // the smoothed pressure of the hull (6DOF_obj_soft_draft.cpp) reaches further: two cells around its grid (the weights)
    double sx0=xs, sx1=xe, sy0=ys, sy1=ye;
    if(soft_on)
    soft_box(sx0,sx1,sy0,sy1);

    // switched on: every cell far from the hull (the level set at its cut-off of 10 cells, no draft), the window then
    // computes the cells around it (also the first reinitialisation, 2 x length / dx iterations, at the start)
    wgfull = wfirst;

    if(wfirst)
    {
        SLICELOOP4
        {
        fsio(i,j) = 1;
        fs(i,j) = 10.0*p->DXM;
        Rxmin(i,j) = 1.0e9;
        Rxmax(i,j) = -1.0e9;
        Rymin(i,j) = 1.0e9;
        Rymax(i,j) = -1.0e9;
        Ls(i,j) = 1.0e-6;
        Bs(i,j) = 1.0e-6;
        draft(i,j) = 0.0;
        press(i,j) = 0.0;
        }

    wfirst = false;
    wcopy = true;
    }

    const int o0 = wi0, o1 = wi1, o2 = wj0, o3 = wj1;

    wi0 = MAX(MIN(p->posc_i(xs) - m, p->posc_i(sx0) - 2), 0);
    wi1 = MIN(MAX(p->posc_i(xe) + m, p->posc_i(sx1) + 2) + 1, p->knox);
    wj0 = MAX(MIN(p->posc_j(ys) - m, p->posc_j(sy0) - 2), 0);
    wj1 = MIN(MAX(p->posc_j(ye) + m, p->posc_j(sy1) + 2) + 1, p->knoy);

    if(tricount==0 || wi1<=wi0 || wj1<=wj0)
    wi0 = wi1 = wj0 = wj1 = 0;

    // window_hull: the outline (X 41 cells) and a few more
    const int mh = 6 + int(ceil(p->X41));
    const bool any = wi1>wi0;
    const int hn[4] = {any ? MAX(MIN(p->posc_i(xs) - mh,p->posc_i(sx0) - 2),0) : 0, any ? MIN(MAX(p->posc_i(xe) + mh,p->posc_i(sx1) + 2) + 1,p->knox) : 0,
                       any ? MAX(MIN(p->posc_j(ys) - mh,p->posc_j(sy0) - 2),0) : 0, any ? MIN(MAX(p->posc_j(ye) + mh,p->posc_j(sy1) + 2) + 1,p->knoy) : 0};

    for(int q=0; q<4; ++q)
    {
    wh[4+q] = wh[1]>wh[0] ? wh[q] : hn[q];
    wh[q] = hn[q];
    }

    // (a hull that has left the grid)
    if(!any)
    for(int q=0; q<4; ++q)
    wh[q] = wh[4+q];

    // wgcsl: the cells of the old and the new window and 5 more (the boundary values reach 3 cells in)
    const int g = 5;
    const bool on = o1>o0 && o3>o2, nn = wi1>wi0 && wj1>wj0;
    wg0 = (on && nn ? MIN(o0,wi0) : on ? o0 : wi0) - g;
    wg1 = (on && nn ? MAX(o1,wi1) : on ? o1 : wi1) + g;
    wg2 = (on && nn ? MIN(o2,wj0) : on ? o2 : wj0) - g;
    wg3 = (on && nn ? MAX(o3,wj1) : on ? o3 : wj1) + g;

    if(!on && !nn)
    wg0 = wg1 = wg2 = wg3 = 0;

    wgn = -1;

    // the cells the window leaves: far from the hull again (as the whole grid computes them; e.g. the first ray
    // casting of the set-up with the body before its initial position)
    for(i=o0; i<o1; ++i)
    for(j=o2; j<o3; ++j)
    PSLICECHECK4
    if(i<wi0 || i>=wi1 || j<wj0 || j>=wj1)
    {
    fsio(i,j) = 1;
    fs(i,j) = 10.0*p->DXM;
    Ls(i,j) = 1.0e-6;
    Bs(i,j) = 1.0e-6;
    draft(i,j) = 0.0;
    }
}
