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


#include"6DOF_obj_2D.h"
#include"6DOF_sflow.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include"output_folder.h"
#include<iomanip>

// Ship waves of SFLOW and NHFLOW (X 10 3): the loads on the hull and its squat.
//
// The hull is a pressure on the water surface, p = rho g d, d the draft of the hull at the cell (X 400 10: of the STL).
// At rest the surface lies at -d. Under way it lies at eta = -d + zeta, zeta the level the moving hull floats at,
// the drawdown of the return flow.
//
// Loads: the force on the surface element n dA = (d eta/dx, d eta/dy, -1) dx dy of the hull is -p n,
//     Fx = - int p d eta/dx dA,   Fy = - int p d eta/dy dA,   Fz = int p dA,
// the moments about the centre of gravity. The part of the draft itself, int d d(d)/dx dA, is zero, so zeta takes the
// place of eta (no rounding from the steep sides of the hull). A dry or solid neighbour (bank, quay, lock wall) takes
// the value of the cell. The pressure and the level are those of the end of the step.
//
// The explicit step (A 210 2/3) holds the pressure of its start, so the water sees the ship where it was half a step ago:
// at the end of the step the level belongs to the mean of the pressures of the start and the end (press_loads). With the
// pressure of the end the ship was U dt/2 ahead of its own hollow, a drag rho g U dt/2 int (d d/dx)^2 dA that at a steep
// side does not fall with the cell size (the barge of validation 62: about 13 N at dx 0.1 and 0.05 m, zero in theory). The
// semi-implicit step (A 210 11/12/13) takes the pressure of the time of its level itself: the pressure of the end.
//
// Multi-block grids: the sums go over the cells of all blocks (sflow_hull_part, sflow_amr::ship_parts), the gradients at
// the edge of a block with the level of the neighbour block.
//
// Several ships (X 20): the pressure is that of all hulls; a cell counts for the ship whose rectangle (sflow_hull_box) is
// the nearest.
//
// Squat: the pressure carries the weight of the ship, whatever the shape of the surface below it. The rigid hull floats
// where its hydrostatic force and moments are those of zeta, rho g int (zeta - z_hull) (1, x, y) dA = 0 over the
// waterplane: z_hull = s + a x + b y, the least-squares plane of zeta, x forward and y to port from the centre of
// gravity. Sinkage -s, trim atan(a) (bow up), heel atan(b) (port side up).

void sixdof_sflow::sflow_step_end(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(p->X10!=3 || (p->X400!=2 && p->X400!=10))
    return;

    hull_boxes(p);

    for(int nb=0; nb<number6DOF; ++nb)
    if(rigid())
    {
    fb_obj[nb]->rig = true;
    rigid_plane(p,b,pgc,pload!=nullptr ? *pload : press_loads(p),nb,fb_obj[nb]->rigc);
    }

    for(int nb=0; nb<number6DOF; ++nb)
    fb_obj[nb]->squat_sflow(p,pgc,hull_parts(p,b,pload!=nullptr ? *pload : press_loads(p),nb),p->A218==1 ? this : nullptr);

    // external dynamics (REEF3D::CORAL): the loads of the end of the step
    if(pext!=nullptr)
    {
    ext_loads(p);
    dt_cap = ext_dt(p,b,pgc);
    }
}

slice& sixdof_sflow::press_loads(lexer *p)
{
    if(mid)
    return press;

    // the windows around the hulls (SFLOW on a device)
    if(win)
    {
    for(int nb=0; nb<number6DOF; ++nb)
    {
    sflow_cells w = cells_of(p,nb);
    window_edge(p,w);

    for(int ii=w.i0; ii<w.i1; ++ii)
    for(int jj=w.j0; jj<w.j1; ++jj)
    press_l(ii,jj) = 0.5*(press_n(ii,jj) + press(ii,jj));
    }

    return press_l;
    }

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    press_l(ii,jj) = 0.5*(press_n(ii,jj) + press(ii,jj));

    return press_l;
}

std::vector<sflow_hull_part> sixdof_sflow::hull_parts(lexer *p, fdm2D *b, slice &f, int nb)
{
    if(!hparts.empty())
    return hparts;

    sflow_hull_part g;
    g.p = p;
    g.b = b;
    g.press = &f;
    g.shape = b!=nullptr && sixdof_obj_2D::shape_on(p) ? &shape_level0(p) : nullptr;
    const sflow_cells w = cells_of(p,nb);
    g.i0 = w.i0;
    g.i1 = w.i1;
    g.j0 = w.j0;
    g.j1 = w.j1;

    return std::vector<sflow_hull_part>(1,g);
}

sflow_hull_box sixdof_obj_2D::hull_axes() const
{
    sflow_hull_box b;
    const double hx = R_(0,0), hy = R_(1,0);
    const double hn = sqrt(hx*hx + hy*hy);

    b.cx = c_(0);
    b.cy = c_(1);
    b.cs = hn>1.0e-10 ? hx/hn : 1.0;
    b.sn = hn>1.0e-10 ? hy/hn : 0.0;
    b.x0 = b.x1 = b.y0 = b.y1 = 0.0;

    return b;
}

// the rectangle around the triangles below the still water level, in the axes of the body
sflow_hull_box sixdof_obj_2D::hull_box(lexer *p)
{
    // (once per position: the step asks for it several times)
    if(box_n==pose_n && pose_n>0 && box_wd==p->wd && box_R==R_ && box_c==c_)
    return box;

    sflow_hull_box b = hull_axes();
    b.x0 = b.y0 = 1.0e20;
    b.x1 = b.y1 = -1.0e20;

    for(int n=0; n<tricount; ++n)
    if(MIN3(tri_z[n][0],tri_z[n][1],tri_z[n][2])<p->wd)
    for(int q=0; q<3; ++q)
    {
        const double rx = tri_x[n][q]-b.cx, ry = tri_y[n][q]-b.cy;
        const double a = b.cs*rx + b.sn*ry, e = -b.sn*rx + b.cs*ry;
        b.x0 = MIN(b.x0,a);
        b.x1 = MAX(b.x1,a);
        b.y0 = MIN(b.y0,e);
        b.y1 = MAX(b.y1,e);
    }

    box = b;
    box_n = pose_n;
    box_wd = p->wd;
    box_R = R_;
    box_c = c_;

    return b;
}

bool sixdof_obj_2D::own_cell(double x, double y) const
{
    const double d = boxes[n6DOF].distance(x,y);

    for(int nb=0; nb<int(boxes.size()); ++nb)
    if(nb!=n6DOF)
    {
        const double e = boxes[nb].distance(x,y);
        if(e<d || (e==d && nb<n6DOF))
        return false;
    }

    return true;
}

double sixdof_obj_2D::own_part(double x, double y) const
{
    double s=0.0;
    for(const sixdof_obj_2D *o : ships)
    s += o->soft_at(x,y);

    return s>0.0 ? soft_at(x,y)/s : (own_cell(x,y) ? 1.0 : 0.0);
}

// the sums over the hull on one grid: loads 0-5; waterplane 6-11 (A, x, y, xx, xy, yy), zeta 12-14; with friction (A 218 1,
// fric) its forces and yaw moment 15-17; the least depth
void sixdof_obj_2D::squat_sum(const sflow_hull_part &g, double *s, double &hmin, sixdof_sflow *fric)
{
    lexer *p = g.p;
    fdm2D *b = g.b;
    slice &press = *g.press;
    slice &eta = g.eta!=nullptr ? *g.eta : b->eta;
    slice &depth = g.depth!=nullptr ? *g.depth : b->depth;
    slice &WL = g.WL!=nullptr ? *g.WL : b->WL;

    const double rg = p->W1*fabs(p->W22);

    // heading of the ship, x forward and y to port
    const double hx = R_(0,0), hy = R_(1,0);
    const double hn = sqrt(hx*hx + hy*hy);
    const double cs = hn>1.0e-10 ? hx/hn : 1.0;
    const double sn = hn>1.0e-10 ? hy/hn : 0.0;

    // draft and level relative to the hull at rest
    auto dr = [&](int ii, int jj) {return -press(ii,jj)/rg;};

    auto zt = [&](int ii, int jj, double zc)
    {
        const int q = (ii-p->imin)*p->jmax + (jj-p->jmin);

        if(g.zeta!=nullptr)
        return g.zeta[q]<0.5*sflow_hull_part::znone ? g.zeta[q] : zc;

        return (p->flagslice4[q]>0 && p->wet[q]==1) ? eta(ii,jj) + dr(ii,jj) : zc;
    };

    for(i=g.i0; i<g.i1; ++i)
    for(j=g.j0; j<g.j1; ++j)
    PSLICECHECK4
    WETDRY
    if(g.hide==nullptr || g.hide[IJ]!=1)
    {
        const double d = dr(i,j);
        const double H = g.H!=nullptr ? g.H[IJ] : Hsolidface_2D(p,0,0);

        if(d<=0.0 && H<=0.0)
        continue;

        const bool own = boxes.empty() || own_cell(p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP], p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP]);

        // (several ships with the smoothed pressure: each its part of it)
        const double part = boxes.empty() ? 1.0 : soft_on ? own_part(p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP], p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP]) : 1.0;

        if(!own && (!soft_on || part==0.0))
        continue;

        const double dA = p->cellarea(i,j);
        const double rx = (p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP]) - c_(0);
        const double ry = (p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP]) - c_(1);
        const double z0 = eta(i,j) + d;
        const double zE = zt(i+1,j,z0), zW = zt(i-1,j,z0), zN = zt(i,j+1,z0), zS = zt(i,j-1,z0);

        double gx,gy;
        if(p->geo_curv==1)
        p->geo_grad(i,j,zE,zW,zN,zS,gx,gy);

        else
        {
        gx = (zE - zW)/(p->DXP[IP] + p->DXP[IM1]);
        gy = (zN - zS)/(p->DYP[JP] + p->DYP[JM1])*p->y_dir;
        }

        // X 402 2: the pressure of the rigid hull on the water beside that of its weight; at the slope of the hull it
        // does not cancel
        double e = 0.0, dx = 0.0, dy = 0.0;

        if(rig)
        {
        e = sixdof_sflow::rigid_k(d,eta(i,j) + depth(i,j))*(z0 - rigc[0] - rigc[1]*rx - rigc[2]*ry);

            if(p->geo_curv==1)
            p->geo_grad(i,j,dr(i+1,j),dr(i-1,j),dr(i,j+1),dr(i,j-1),dx,dy);

            else
            {
            dx = (dr(i+1,j) - dr(i-1,j))/(p->DXP[IP] + p->DXP[IM1]);
            dy = (dr(i,j+1) - dr(i,j-1))/(p->DYP[JP] + p->DYP[JM1])*p->y_dir;
            }
        }

        const double fz = rg*(d*part+e)*dA;
        const double fx = -fz*gx + rg*e*dx*dA;
        const double fy = -fz*gy + rg*e*dy*dA;
        const double rz = eta(i,j) + p->wd - c_(2);

        s[0] += fx;
        s[1] += fy;
        s[2] += fz;
        s[3] += ry*fz - rz*fy;
        s[4] += rz*fx - rx*fz;
        s[5] += rx*fy - ry*fx;

        if(!own)
        continue;

        double tx,ty;
        if(fric!=nullptr && fric->hull_stress(p,b,g.shape!=nullptr ? *g.shape : press,i,j,tx,ty))
        {
        s[15] -= p->W1*tx*dA;
        s[16] -= p->W1*ty*dA;
        s[17] -= p->W1*(rx*ty - ry*tx)*dA;
        }

        // waterplane
        const double xs =  cs*rx + sn*ry;
        const double ys = -sn*rx + cs*ry;
        const double w = H*dA;

        s[6]  += w;
        s[7]  += w*xs;
        s[8]  += w*ys;
        s[9]  += w*xs*xs;
        s[10] += w*xs*ys;
        s[11] += w*ys*ys;
        s[12] += w*z0;
        s[13] += w*xs*z0;
        s[14] += w*ys*z0;

        if(H>0.5)
        hmin = MIN(hmin,WL(i,j));
    }
}

void sixdof_obj_2D::squat_sflow(lexer *p, ghostcell *pgc, const std::vector<sflow_hull_part> &parts, sixdof_sflow *fric)
{
    // heading of the ship, x forward and y to port
    const double hx = R_(0,0), hy = R_(1,0);
    const double hn = sqrt(hx*hx + hy*hy);
    const double cs = hn>1.0e-10 ? hx/hn : 1.0;
    const double sn = hn>1.0e-10 ? hy/hn : 0.0;

    double s[18];
    for(int q=0; q<18; ++q)
    s[q] = 0.0;

    double hmin = 1.0e20;

    for(const sflow_hull_part &g : parts)
    squat_sum(g,s,hmin,fric);

    for(int q=0; q<(fric!=nullptr ? 18 : 15); ++q)
    s[q] = pgc->globalsum(s[q]);

    hmin = pgc->globalmin(hmin);

    Xe = s[0] + s[15];
    Ye = s[1] + s[16];
    Ze = s[2];
    Ke = s[3];
    Me = s[4];
    Ne = s[5] + s[17];

    // X 402 3: the cross flow below the hull (6DOF_sflow_cross.cpp)
    s[0] += crossf[0];
    s[1] += crossf[1];
    Xe += crossf[0];
    Ye += crossf[1];
    Ne += crossf[2];

    // the plane of the waterplane; 2D: no heel
    double sink=0.0, slope=0.0, side=0.0;

    if(s[6]>0.0)
    {
        Eigen::Matrix3d M;
        Eigen::Vector3d r(s[12],s[13],s[14]);
        M << s[6],s[7],s[8], s[7],s[9],s[10], s[8],s[10],s[11];

        if(p->j_dir==0)
        {
        M(0,2) = M(2,0) = M(1,2) = M(2,1) = 0.0;
        M(2,2) = 1.0;
        r(2) = 0.0;
        }

        const Eigen::Vector3d c = M.fullPivLu().solve(r);
        sink = -c(0);
        slope = c(1);
        side = c(2);
    }

    if(p->mpirank!=0 || p->count%p->X19!=0)
    return;

    // the force file has the columns of the other solvers, weight included in Fz
    if(!squat_ini)
    {
        char str[200];
        snprintf(str,sizeof(str),"./REEF3D_%s_6DOF/REEF3D_6DOF_squat_%i.dat",p->A10==5 ? "NHFLOW" : "SFLOW",n6DOF);
        output_folder_of(str);

        if(reefckpt_open(printsquat,str,p->I45))
        printsquat<<"time \t u [m/s] \t v [m/s] \t X [N] \t Y [N] \t N [Nm] \t sinkage [m] \t trim [deg] \t heel [deg] \t h_min [m]"<<endl;

        squat_ini = true;
    }

    const double t = p->simtime;

    if(printforce.is_open())
    printforce<<t<<" \t "<<Xe<<" \t "<<Ye<<" \t "<<0.0<<" \t "<<Ke<<" \t "<<Me<<" \t "<<Ne
    <<" \t "<<s[0]<<" \t "<<s[1]<<" \t "<<Ze<<" \t "<<s[15]<<" \t "<<s[16]<<" \t "<<0.0<<endl;

    // speed: that of the body, free or prescribed
    printsquat<<t<<" \t "<<cs*u_fb(0) + sn*u_fb(1)<<" \t "<<-sn*u_fb(0) + cs*u_fb(1)
    <<" \t "<<cs*Xe + sn*Ye<<" \t "<<-sn*Xe + cs*Ye<<" \t "<<Ne
    <<" \t "<<sink<<" \t "<<atan(slope)*(180.0/PI)<<" \t "<<atan(side)*(180.0/PI)<<" \t "<<hmin<<endl;
}
