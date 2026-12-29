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
Architect: Hans Bihs
--------------------------------------------------------------------*/

// Ship waves of SFLOW (X 10 3) with X 402 2: the hull rigid on the water.
//
// With the pressure of its weight alone (X 402 1), p = rho g d, d the draft of a cell, the water surface under the hull can
// rise and fall as in the open: long waves run there with c^2 = g h, h the depth below the keel, and the flow below
// the hull depends on the Froude number U/sqrt(g h). A hull has one position. Where the water stands above it, it presses
// back:
//
//     p = rho g (d + e),   e = k (zeta - z_hull),   zeta = eta + d,   z_hull = a + b x + c y.
//
// z_hull is the position the hull floats at: e carries no force and no moment, int e (1, x, y) dA = 0, the least-squares
// plane of zeta with the weight k (rigid_plane). The stiffness is k = d/h: the long waves under the hull are then those
// of the open water beside it, c^2 = g (1 + k) h = g (h + d), so the time step stays the same, and k goes to zero with
// the draft at the outline. A stiffer hull (k four times as large, with a shorter time step) has the same loads and 2 %
// less squat at 93 % of the limiting speed of a canal (validation 64).
//
// e is taken from the water of each stage of the explicit step (A 210 2/3), in the pressure head b->pbh of the HLL flux. b->lid
// is the depth d by which the hull speeds up the long waves, for the signal speeds and the jump of the mass flux.
//
// The semi-implicit step (A 210 11/12/13, hydrostatic) takes e with the water level: theta e^{n+1} + (1-theta) e^n, d, k and
// z_hull of the ship at both times. The level that drives the water is phi = eta + k (eta + d - z_hull), and the eta system is
// solved for phi with the diagonal 1/(1 + k) (sflow_momentum_SI::ship_level, si_assemble, si_rhs). z_hull^{n+1} is first the
// plane of the water at the start of the step, moved with the ship (sflow_hull_plane), then that of the solution
// (sflow_hull_plane_new), and the system is solved once more: with the first plane alone the hull damped its own squat
// (sinkage of two meeting barges 0.0013 instead of 0.0009 m off that of small steps, at 6 times the explicit step).
//
// SFLOW on a device (N 60): here on the host, in the windows around the hulls (sflow_device_hull.cpp).
//
// As X 402 1: the semi-implicit non-hydrostatic step (A 220 2/3), multi-block grids (G 50 1), mesh refinement with a time step
// per level (G 7 1), X 400 3.

#include"6DOF_sflow.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"

double sixdof_sflow::rigid_k(double d, double h)
{
    // (a grounded hull: limited)
    return d>0.0 ? d/MAX(h,0.02*(d+h)) : 0.0;
}

void sixdof_sflow::rigid_plane(lexer *p, fdm2D *b, ghostcell *pgc, slice &pr, int nb, double *c)
{
    double s[9] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0};

    rigid_sum(p,b,b->eta,pr,nb,s,nullptr);
    rigid_fit(p,pgc,s,c);
}

// the sums of one grid, eta its level; leaf: only these cells
void sixdof_sflow::rigid_sum(lexer *p, fdm2D *b, slice &eta, slice &pr, int nb, double *s, const std::function<bool(int,int)> &leaf)
{
    const double rg = p->W1*fabs(p->W22);
    const sflow_cells w4 = cells_of(p,nb);

    for(i=w4.i0; i<w4.i1; ++i)
    for(j=w4.j0; j<w4.j1; ++j)
    PSLICECHECK4
    WETDRY
    if(!leaf || leaf(i,j))
    {
    const double d = -pr(i,j)/rg;

        if(d<=0.0)
        continue;

    const double x = p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP];
    const double y = p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP];

        if(number6DOF>1 && !fb_obj[nb]->own_cell(x,y))
        continue;

    const double w = rigid_k(d,eta(i,j) + b->depth(i,j))*p->cellarea(i,j);
    const double z = eta(i,j) + d;
    const double rx = x - fb_obj[nb]->amr_c(0), ry = y - fb_obj[nb]->amr_c(1);

    s[0] += w;
    s[1] += w*rx;
    s[2] += w*ry;
    s[3] += w*rx*rx;
    s[4] += w*rx*ry;
    s[5] += w*ry*ry;
    s[6] += w*z;
    s[7] += w*rx*z;
    s[8] += w*ry*z;
    }
}

void sixdof_sflow::rigid_fit(lexer *p, ghostcell *pgc, double *s, double *c)
{
    pgc->globalsum(s,9);

    c[0] = c[1] = c[2] = 0.0;

    if(s[0]<=0.0)
    return;

    Eigen::Matrix3d M;
    Eigen::Vector3d r(s[6],s[7],s[8]);
    M << s[0],s[1],s[2], s[1],s[3],s[4], s[2],s[4],s[5];

    if(p->j_dir==0)
    {
    M(0,2) = M(2,0) = M(1,2) = M(2,1) = 0.0;
    M(2,2) = 1.0;
    r(2) = 0.0;
    }

    const Eigen::Vector3d q = M.fullPivLu().solve(r);
    c[0] = q(0);
    c[1] = q(1);
    c[2] = q(2);
}

// level 0, before the fluxes of a stage
void sixdof_sflow::sflow_hull_rigid(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(!rigid())
    return;

    if(number6DOF>1)
    hull_boxes(p);

    slice &ps = held ? press_n : press;
    slice &pr = rigid_press ? rigid_press() : ps;

    rigid_c.resize(3*number6DOF);
    for(int nb=0; nb<number6DOF; ++nb)
    rigid_plane(p,b,pgc,pr,nb,&rigid_c[3*nb]);

    rigid_head(p,b,ps);

    if(win)
    for(int nb=0; nb<number6DOF; ++nb)
    {
    fb_obj[nb]->wgcsl(p,pgc,b->pbh);
    fb_obj[nb]->wgcsl(p,pgc,*b->lid);
    }

    else
    {
    pgc->gcsl_start4(p,b->pbh,50);
    pgc->gcsl_start4(p,*b->lid,50);
    }
}

// the pressure head of one grid, level 0 or a refined patch (all cells of its array), pr the ship pressure
void sixdof_sflow::rigid_head(lexer *p, fdm2D *b, slice &pr)
{
    const double rg = p->W1*fabs(p->W22);

    if(b->lid==nullptr)
    b->lid = std::make_unique<slice4>(p);

    for(const sflow_cells &w4 : cells_all(p))
    for(i=w4.i0; i<w4.i1; ++i)
    for(j=w4.j0; j<w4.j1; ++j)
    {
    const double d = -pr(i,j)/rg;
    (*b->lid)(i,j) = MAX(d,0.0);
    b->pbh(i,j) = -d;

        if(d>0.0 && p->wet[IJ]==1 && !rigid_c.empty())
        {
        const double x = p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP];
        const double y = p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP];

        int nb = 0;
        if(number6DOF>1)
        while(nb<number6DOF-1 && !fb_obj[nb]->own_cell(x,y))
        ++nb;

        const double zh = rigid_c[3*nb] + rigid_c[3*nb+1]*(x - fb_obj[nb]->amr_c(0)) + rigid_c[3*nb+2]*(y - fb_obj[nb]->amr_c(1));
        b->pbh(i,j) -= rigid_k(d,b->eta(i,j) + b->depth(i,j))*(b->eta(i,j) + d - zh);
        }
    }
}

// semi-implicit step, level 0, before the ship moves: the planes of the hulls from the water at the start of the step
void sixdof_sflow::sflow_hull_plane(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(!rigid())
    return;

    if(number6DOF>1)
    hull_boxes(p);

    slice &pr = rigid_press ? rigid_press() : press;

    rigid_c.resize(3*number6DOF);
    for(int nb=0; nb<number6DOF; ++nb)
    rigid_plane(p,b,pgc,pr,nb,&rigid_c[3*nb]);

    rigid_c0.clear();
    for(int nb=0; nb<number6DOF; ++nb)
    for(double v : {rigid_c[3*nb],rigid_c[3*nb+1],rigid_c[3*nb+2],fb_obj[nb]->amr_c(0),fb_obj[nb]->amr_c(1)})
    rigid_c0.push_back(v);
}

// ... after the solve: from the new level eta, with the ship at its new place
void sixdof_sflow::sflow_hull_plane_new(lexer *p, fdm2D *b, ghostcell *pgc, slice &eta)
{
    for(int nb=0; nb<number6DOF; ++nb)
    {
    double s[9] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0};
    rigid_sum(p,b,eta,press,nb,s,nullptr);
    rigid_fit(p,pgc,s,&rigid_c[3*nb]);
    }
}

// ... after it: the stiffness k at the end of the step, zd = d - z_hull, d; e at its start
bool sixdof_sflow::sflow_hull_SI(lexer *p, fdm2D *b, slice &k, slice &zd, slice &dr, slice &e0)
{
    if(!rigid())
    return false;

    if(number6DOF>1)
    hull_boxes(p);

    rigid_SI(p,b,press_n,press,k,zd,dr,e0);

    return true;
}

void sixdof_sflow::rigid_SI(lexer *p, fdm2D *b, slice &pn, slice &pr, slice &k, slice &zd, slice &dr, slice &e0)
{
    const double rg = p->W1*fabs(p->W22);

    for(const sflow_cells &w4 : cells_all(p))
    for(i=w4.i0; i<w4.i1; ++i)
    for(j=w4.j0; j<w4.j1; ++j)
    {
    const double d = MAX(-pr(i,j)/rg,0.0), dn = MAX(-pn(i,j)/rg,0.0);
    dr(i,j) = d;
    k(i,j) = 0.0;
    zd(i,j) = 0.0;
    e0(i,j) = 0.0;

        if((d<=0.0 && dn<=0.0) || p->wet[IJ]!=1)
        continue;

    const double x = p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP];
    const double y = p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP];

    int nb = 0;
    if(number6DOF>1)
    while(nb<number6DOF-1 && !fb_obj[nb]->own_cell(x,y))
    ++nb;

    // the depth below the hull at its new place: that beside it (eta + the old draft) less the new draft
    const double H = b->eta(i,j) + b->depth(i,j);
    const double *c0 = &rigid_c0[5*nb];
    e0(i,j) = rigid_k(dn,H)*(b->eta(i,j) + dn - c0[0] - c0[1]*(x-c0[3]) - c0[2]*(y-c0[4]));
    k(i,j) = rigid_k(d,H + dn - d);
    zd(i,j) = d - rigid_c[3*nb] - rigid_c[3*nb+1]*(x - fb_obj[nb]->amr_c(0)) - rigid_c[3*nb+2]*(y - fb_obj[nb]->amr_c(1));
    }
}
