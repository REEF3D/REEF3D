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

#include"sflow_amr_ship.h"
#include"6DOF_sflow.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"

sflow_amr_ship::sflow_amr_ship(lexer *p) : press(p), draft(p), press_n(p), press_r(p)
{
    for(int n=0; n<6; ++n)
    u[n]=0.0;
    c[0]=c[1]=c[2]=0.0;
    zref=0.0;

    // RK3 (A 210 3), as sixdof_obj
    alpha[0] = 1.0;
    alpha[1] = 0.25;
    alpha[2] = 2.0/3.0;
}

sflow_amr_ship::~sflow_amr_ship()
{
}

// solid heaviside of the body on the patch, as sixdof_obj::Hsolidface_2D
double sflow_amr_ship::Hsolid(lexer *p, slice &fs)
{
    double psi = p->X41*(1.0/2.0)*(p->DXN[IP] + p->DYN[JP]);

    // curvilinear grid (G 50): the physical width of the cell (as sixdof_obj_2D::Hsolidface_2D)
    if(p->geo_curv==1)
    psi = p->X41*cellwidth(p,i,j);

    double phival_fb = fs(i,j);

    if(-phival_fb > psi)
    return 1.0;

    if(-phival_fb < -psi)
    return 0.0;

    return 0.5*(1.0 + -phival_fb/psi + (1.0/PI)*sin((PI*-phival_fb)/psi));
}

// curvilinear grid: the physical width of cell (ii,jj), also in the first ghost layer (geo_width needs the faces
// below the cell)
double sflow_amr_ship::cellwidth(lexer *p, int ii, int jj)
{
    if(ii>p->imin && jj>p->jmin)
    return p->geo_width(ii,jj);
    return sqrt(p->AREA2D[(ii-p->imin)*p->jmax + (jj-p->jmin)]);
}

// X 10 2: direct forcing of the body velocity (the body is moved on level 0)
void sflow_amr_ship::start_sflow(lexer *p, fdm2D *b, ghostcell *pgc, int iter, slice &fs, slice &P, slice &Q, slice &w,
                                 slice &fx, slice &fy, slice &eta, bool finalize)
{
    if(p->X10!=2)
    return;

    double H, uf, vf;

    SLICELOOP4
    {
        uf = u[0] + u[4]*(zref - c[2]) - u[5]*(p->pos_y() - c[1]);
        vf = u[1] + u[5]*(p->pos_x() - c[0]) - u[3]*(zref - c[2]);

        H = Hsolid(p,fs);
        fx(i,j) += H*(uf - P(i,j))/(alpha[iter]*p->dt);
        fy(i,j) += H*(vf - Q(i,j))/(alpha[iter]*p->dt);
    }
}

bool sflow_amr_ship::sflow_press_step(lexer *p, slice &ps)
{
    if(p->X10!=3)
    return false;

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    ps(ii,jj) = mid ? p->A227*press(ii,jj) + (1.0-p->A227)*press_n(ii,jj) : press(ii,jj);

    return true;
}

bool sflow_amr_ship::sflow_press_start(lexer *p, slice &ps)
{
    if(p->X10!=3)
    return false;

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    ps(ii,jj) = mid ? press_n(ii,jj) : press(ii,jj);

    return true;
}

void sflow_amr_ship::sflow_hull_friction(lexer *p, fdm2D *b, int comp)
{
    if(p->X10!=3 || p->A218!=1 || (p->X400!=2 && p->X400!=10) || ship6==nullptr)
    return;

    double tx,ty;
    slice &f = comp==0 ? (slice&)b->F : (slice&)b->G;

    SLICELOOP4
    WETDRY
    if(ship6->hull_stress(p,b,shape ? *shape : press,i,j,tx,ty))
    f(i,j) += comp==0 ? tx : ty;
}

void sflow_amr_ship::sflow_hull_rigid(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(ship6!=nullptr && ship6->rigid())
    ship6->rigid_head(p,b,press);
}

bool sflow_amr_ship::sflow_hull_SI(lexer *p, fdm2D *b, slice &k, slice &zd, slice &dr, slice &e0)
{
    if(ship6==nullptr || !ship6->rigid())
    return false;

    ship6->rigid_SI(p,b,press_n,press,k,zd,dr,e0);

    return true;
}

// X 10 3: pressure of the moving body, as sixdof_sflow::isource2D/jsource2D
void sflow_amr_ship::isource2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
    double dfdx;

    if(p->X10==3 && p->X402==0)
    SLICELOOP4
    {
    dfdx = (press(i+1,j)-press(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);

    // curvilinear grid (G 50): the physical gradient (as sixdof_sflow::isource2D)
    if(p->geo_curv==1)
    {
    double gx,gy;
    p->geo_grad(i,j,press(i+1,j),press(i-1,j),press(i,j+1),press(i,j-1),gx,gy);
    dfdx = gx;
    }

    b->F(i,j) += b->WL(i,j)*dfdx/p->W1;
    }

    SLICELOOP4
    b->test(i,j) = press(i,j);
}

void sflow_amr_ship::jsource2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
    double dfdy;

    if(p->X10==3 && p->X402==0)
    SLICELOOP4
    {
    dfdy = (press(i,j+1)-press(i,j-1))/(p->DYP[JP]+p->DYP[JM1]);

    if(p->geo_curv==1)
    {
    double gx,gy;
    p->geo_grad(i,j,press(i+1,j),press(i-1,j),press(i,j+1),press(i,j-1),gx,gy);
    dfdy = gy;
    }

    b->G(i,j) += b->WL(i,j)*dfdy/p->W1;
    }
}

// =====================================================================================
//  sflow_amr: the moving body on the patches and the refinement zone around it
// =====================================================================================

#include"sflow_amr.h"
#include"6DOF_obj.h"
#include"sflow_momentum_RK3.h"
#include<algorithm>
#include<mpi.h>
#include<cmath>

namespace
{
inline int fsh_s(int a, int l) { return (a>=0) ? (a>>l) : -(((-a)-1)>>l)-1; }
}

// the level-0 body level set at the centre of patch cell (ii,jj): bilinear from the level-0 cells
double sflow_amr::fs0_at(sflow_amr_patch &c, int ii, int jj)
{
    // placed patches (G 40): from the level-0 cells gathered for the patch (ship_fs_exchange); the blocks
    // of a multi-block grid (level 0) as before
    if(par.place>0 && c.lev>=1)
    return fs0_place(c,ii,jj);

    lexer *pp = c.pp;
    const int l = c.lev;
    const double x = pp->XP[ii+marge];
    const double y = pp->YP[jj+marge];

    const int ilo = p0->imin, ihi = p0->imin+p0->imax-1;
    const int jlo = p0->jmin, jhi = p0->jmin+p0->jmax-1;

    int ka = fsh_s(ii-EXT+c.I0,l) - O0i;
    int la = fsh_s(jj-EY+c.J0,l) - O0j;
    if(x < p0->XP[ka+marge]) --ka;
    if(y < p0->YP[la+marge]) --la;
    int kb = ka+1, lb = la+1;
    ka = MAX(MIN(ka,ihi),ilo); kb = MAX(MIN(kb,ihi),ilo);
    la = MAX(MIN(la,jhi),jlo); lb = MAX(MIN(lb,jhi),jlo);

    double wx = (kb==ka) ? 0.0 : (x-p0->XP[ka+marge])/(p0->XP[kb+marge]-p0->XP[ka+marge]);
    double wy = (lb==la) ? 0.0 : (y-p0->YP[la+marge])/(p0->YP[lb+marge]-p0->YP[la+marge]);
    wx = MAX(MIN(wx,1.0),0.0);
    wy = MAX(MIN(wy,1.0),0.0);

    double fsv = 1.0e20;
    for(int nb=0; nb<ship6->objects(); ++nb)
    {
        slice &f = ship6->object(nb)->amr_fs();
        double v = (1.0-wx)*(1.0-wy)*f(ka,la) + wx*(1.0-wy)*f(kb,la) + (1.0-wx)*wy*f(ka,lb) + wx*wy*f(kb,lb);
        fsv = MIN(fsv,v);
    }
    return fsv;
}

// body fields on one patch: level set, kinematics and (X 10 3) the surface pressure
void sflow_amr::ship_fields(sflow_amr_patch &c, bool withpress)
{
    if(p0->geo_curv==1)
    {
        ship_fields_curv(c,withpress);
        
        // X 402 1: pressure head of the patch, as below
        if(withpress)
        ship_pbh(c);
        
        return;
    }

    lexer *pp = c.pp;
    fdm2D *bp = c.b;
    sflow_amr_ship *s = c.pship;
    sixdof_obj *o0 = ship6->object(0);

    const int i0 = pp->imin, i1 = pp->imin+pp->imax;
    const int j0 = pp->jmin, j1 = pp->jmin+pp->jmax;

    // (G 7 1: linear in time within the level-0 step, ship_level)
    const double th = ship_th;
    for(int n=0; n<6; ++n)
    s->u[n] = (th<0.0) ? o0->amr_u(n) : (1.0-th)*sh_old[0].u[n] + th*o0->amr_u(n);
    for(int n=0; n<3; ++n)
    s->c[n] = (th<0.0) ? o0->amr_c(n) : (1.0-th)*sh_old[0].c[n] + th*o0->amr_c(n);
    s->zref = p0->ZP[marge];

    const double psi = 1.0e-8*p0->DXM;
    const double *xa = &pp->XP[i0+marge], *ya = &pp->YP[j0+marge];
    const int nx = i1-i0, ny = j1-j0;
    const double hx = (xa[nx-1]-xa[0])/double(nx-1), hy = (ya[ny-1]-ya[0])/double(ny-1);

    // draft: vertical rays through the patch cell centres, as sixdof_obj::ray_cast_2D_z
    {
        for(int ii=i0; ii<i1; ++ii)
        for(int jj=j0; jj<j1; ++jj)
        s->draft(ii,jj) = 0.0;

        for(int nb=0; nb<ship6->objects(); ++nb)
        {
            sixdof_obj *o = ship6->object(nb);
            double **tx = o->amr_tri(0), **ty = o->amr_tri(1), **tz = o->amr_tri(2);

            // patch away from the hull: no draft
            const reefamr_zone &z = zones[nb];
            if(z.bx1<xa[0]-psi || z.bx0>xa[nx-1]+psi || z.by1<ya[0]-psi || z.by0>ya[ny-1]+psi)
            continue;

            for(int n : ztri[nb])
            {
                double Ax=tx[n][0], Ay=ty[n][0], Az=tz[n][0];
                double Bx=tx[n][1], By=ty[n][1], Bz=tz[n][1];
                double Cx=tx[n][2], Cy=ty[n][2], Cz=tz[n][2];

                double xs = MIN3(Ax,Bx,Cx), xe = MAX3(Ax,Bx,Cx);
                double ys = MIN3(Ay,By,Cy), ye = MAX3(Ay,By,Cy);
                if(xe<xa[0]-psi || xs>xa[nx-1]+psi || ye<ya[0]-psi || ys>ya[ny-1]+psi)
                continue;

                double d = (By-Cy)*(Ax-Cx) + (Cx-Bx)*(Ay-Cy);
                if(fabs(d)<1.0e-30)
                continue;

                // first cell centre >= lo and first > hi (guess from the mean spacing, then corrected)
                auto first_ge = [](const double *c, int n, double h, double v)
                {
                    int k = MAX(MIN(int(ceil((v-c[0])/h)),n),0);
                    while(k>0 && c[k-1]>=v) --k;
                    while(k<n && c[k]<v) ++k;
                    return k;
                };
                auto first_gt = [](const double *c, int n, double h, double v)
                {
                    int k = MAX(MIN(int(floor((v-c[0])/h))+1,n),0);
                    while(k>0 && c[k-1]>v) --k;
                    while(k<n && c[k]<=v) ++k;
                    return k;
                };
                int a0 = first_ge(xa,nx,hx,xs);
                int a1 = first_gt(xa,nx,hx,xe+2.0*psi);
                int b0i = first_ge(ya,ny,hy,ys-2.0*psi);
                int b1i = first_gt(ya,ny,hy,ye);
                if(a0>=a1 || b0i>=b1i)
                continue;

                for(int a=a0; a<a1; ++a)
                for(int e=b0i; e<b1i; ++e)
                {
                    double Px = xa[a]-psi, Py = ya[e]+psi;
                    double u = ((By-Cy)*(Px-Cx) + (Cx-Bx)*(Py-Cy))/d;
                    double v = ((Cy-Ay)*(Px-Cx) + (Ax-Cx)*(Py-Cy))/d;
                    double w = 1.0-u-v;

                    if(u>0.0 && v>0.0 && w>0.0)
                    {
                        double Rz = u*Az + v*Bz + w*Cz;
                        if(p0->wd-Rz>0.0)
                        s->draft(a+i0,e+j0) = MAX(p0->wd-Rz,s->draft(a+i0,e+j0));
                    }
                }
            }
        }
    }

    // level set: from level 0 away from the hull.  Near the hull it is rebuilt from the
    // waterplane of the patch cells (draft > 0), with the interface half way between inside
    // and outside centres: interpolated from level 0 the waterline is blunted at a sharp stem
    // or transom and pulsates as the body moves through the coarse cells, which sends out
    // short waves on the fine grid
    for(int ii=i0; ii<i1; ++ii)
    for(int jj=j0; jj<j1; ++jj)
    bp->fs(ii,jj) = fs0_at(c,ii,jj);

    {
        const int R = 3;
        const double h = MIN(hx,hy);
        const double w = (R+1)*MAX(hx,hy);

        for(int nb=0; nb<(int)zones.size(); ++nb)
        {
            const reefamr_zone &z = zones[nb];
            if(z.bx1<xa[0]-w || z.bx0>xa[nx-1]+w || z.by1<ya[0]-w || z.by0>ya[ny-1]+w)
            continue;

            for(int a=0; a<nx; ++a)
            for(int e=0; e<ny; ++e)
            {
                if(xa[a]<z.bx0-w || xa[a]>z.bx1+w || ya[e]<z.by0-w || ya[e]>z.by1+w)
                continue;

                const bool in = s->draft(a+i0,e+j0)>0.0;
                double dmin = 1.0e20;
                for(int da=MAX(a-R,0); da<=MIN(a+R,nx-1); ++da)
                for(int de=MAX(e-R,0); de<=MIN(e+R,ny-1); ++de)
                if((s->draft(da+i0,de+j0)>0.0)!=in)
                dmin = MIN(dmin, sqrt(pow(xa[da]-xa[a],2.0) + pow(ya[de]-ya[e],2.0)));

                double val;
                if(dmin<1.0e19)
                val = dmin - 0.5*h;
                else
                val = MAX(fabs(bp->fs(a+i0,e+j0)),(R+0.5)*h);

                bp->fs(a+i0,e+j0) = in ? -val : val;
            }
        }
    }

    // X 411 2: the draft as the volume of the hulls on the patch cells, as on level 0 (the level set above needs the
    // draft at the centres)
    const bool volume = sixdof_obj::volume_draft(p0);
    if(volume)
    {
        for(int ii=i0; ii<i1; ++ii)
        for(int jj=j0; jj<j1; ++jj)
        s->draft(ii,jj) = 0.0;

        for(int nb=0; nb<ship6->objects(); ++nb)
        {
            ship6->object(nb)->hull_volume(pp,p0->wd,i0,i1,j0,j1,int(ztri[nb].size()),ztri[nb].data(),s->draft);
        }

        // the friction: the hulls as they are
        if(sixdof_obj_2D::shape_on(p0))
        {
            if(!s->shape)
            s->shape = std::make_unique<slice4>(pp);

            slice &f = *s->shape;
            for(int ii=i0; ii<i1; ++ii)
            for(int jj=j0; jj<j1; ++jj)
            f(ii,jj) = 0.0;

            for(int nb=0; nb<ship6->objects(); ++nb)
            {
            sixdof_obj *o = ship6->object(nb);
            o->soft_on = false;
            o->hull_volume(pp,p0->wd,i0,i1,j0,j1,int(ztri[nb].size()),ztri[nb].data(),f);
            o->soft_on = true;
            }

            const double rg = p0->W1*fabs(p0->W22)*o0->amr_ramp_draft(p0);
            for(int ii=i0; ii<i1; ++ii)
            for(int jj=j0; jj<j1; ++jj)
            f(ii,jj) *= -rg;
        }
    }

    if(!withpress)
    return;

    const double ramp = o0->amr_ramp_draft(p0);

    // bilinear value of a patch field (clamped to the array)
    auto ipol = [&](slice &f, double x, double y)
    {
        const double *xa = &pp->XP[i0+marge], *ya = &pp->YP[j0+marge];
        const int nx = i1-i0, ny = j1-j0;
        int a = int(upper_bound(xa,xa+nx,x) - xa) - 1;
        int e = int(upper_bound(ya,ya+ny,y) - ya) - 1;
        a = MAX(MIN(a,nx-2),0);
        e = MAX(MIN(e,ny-2),0);
        double wx = MAX(MIN((x-xa[a])/(xa[a+1]-xa[a]),1.0),0.0);
        double wy = MAX(MIN((y-ya[e])/(ya[e+1]-ya[e]),1.0),0.0);
        return (1.0-wx)*(1.0-wy)*f(a+i0,e+j0) + wx*(1.0-wy)*f(a+1+i0,e+j0)
             + (1.0-wx)*wy*f(a+i0,e+1+j0) + wx*wy*f(a+1+i0,e+1+j0);
    };

    // surface pressure, as sixdof_obj::updateForcing_box/_oned/_stl
    for(int ii=i0; ii<i1; ++ii)
    for(int jj=j0; jj<j1; ++jj)
    {
        i=ii; j=jj;
        double H = s->Hsolid(pp,bp->fs);
        double xpos = pp->XP[IP] - p0->xg;
        double ypos = pp->YP[JP] - p0->yg;
        double pr = 0.0;

        if(p0->X400==2)
        for(int nb=0; nb<ship6->objects(); ++nb)
        {
            // several ships (X 20): one box each
            if(ship6->objects()>1)
            {
            xpos = pp->XP[IP] - ship6->object(nb)->amr_c(0);
            ypos = pp->YP[JP] - ship6->object(nb)->amr_c(1);
            }

            const int nq = nb<p0->X110 ? nb : 0;
            double Ls = p0->X110_xe[nq] - p0->X110_xs[nq];
            double Bs = p0->X110_ye[nq] - p0->X110_ys[nq];
            if(xpos<=Ls/2.0 && xpos>=-Ls/2.0 && ypos<=Bs/2.0 && ypos>=-Bs/2.0)
            pr -= H*p0->X401_p0*(1.0 - p0->X401_cl*pow(xpos/Ls,4.0))*(1.0 - p0->X401_cb*pow(ypos/Bs,2.0))
                   *exp(-p0->X401_a*pow(ypos/Bs,2.0))*ramp;
        }

        if(p0->X400==3)
        pr = -p0->X401_p0*exp(-pow(xpos/p0->X401_a,2));     // press <= 0, as sixdof_obj_2D::updateForcing_oned

        if(p0->X400==10)
        {
            double etaval = 0.0;
            if(p0->X410==1 && ii>i0 && ii<i1-1 && jj>j0 && jj<j1-1)
            {
                double dfdx = (bp->fs(ii+1,jj) - bp->fs(ii-1,jj))/(pp->DXP[IP] + pp->DXP[IM1]);
                double dfdy = (bp->fs(ii,jj+1) - bp->fs(ii,jj-1))/(pp->DYP[JP] + pp->DYP[JM1]);
                double dnorm = sqrt(dfdx*dfdx + dfdy*dfdy);
                double nx = dfdx/(dnorm>1.0e-20?dnorm:1.0e20);
                double ny = dfdy/(dnorm>1.0e-20?dnorm:1.0e20);
                double xc = pp->XP[IP] + p0->X41*nx*pp->DXN[IP];
                double yc = pp->YP[JP] + p0->X41*ny*pp->DYN[JP];
                double fbval = ipol(bp->fs,xc,yc);
                if(fbval>-0.6*(1.0/2.0)*(pp->DXN[IP] + pp->DYN[JP]))
                etaval = ipol(bp->eta,xc,yc);
            }
            pr = volume ? -fabs(p0->W22)*p0->W1*(s->draft(ii,jj)+H*etaval)*ramp
                        : -H*fabs(p0->W22)*p0->W1*(s->draft(ii,jj)+etaval)*ramp;
        }

        s->press(ii,jj) = pr;
    }

    ship_pbh(c);
}

// X 402 1: pressure head for the well-balanced HLL flux (sixdof_sflow::pressure_head),
// on all patch cells including the ghost layers (imin..imin+imax spans the whole array)
void sflow_amr::ship_pbh(sflow_amr_patch &c)
{
    lexer *pp = c.pp;
    fdm2D *bp = c.b;
    sflow_amr_ship *s = c.pship;
    
    const int i0 = pp->imin, i1 = pp->imin+pp->imax;
    const int j0 = pp->jmin, j1 = pp->jmin+pp->jmax;
    const double rg = p0->W1*fabs(p0->W22);

    for(int ii=i0; ii<i1; ++ii)
    for(int jj=j0; jj<j1; ++jj)
    bp->pbh(ii,jj) = (p0->X402>=1) ? s->press(ii,jj)/rg : 0.0;
}

// curvilinear grid (G 50): ship_fields with the physical cell centres of the patch (XC2D, YC2D): the draft from
// vertical rays through the centres, the level set as on level 0 (the distance to the waterline), the pressure
// with the physical gradient and the bilinear interpolation on the patch cell centres
void sflow_amr::ship_fields_curv(sflow_amr_patch &c, bool withpress)
{
    lexer *pp = c.pp;
    fdm2D *bp = c.b;
    sflow_amr_ship *s = c.pship;
    sixdof_obj *o0 = ship6->object(0);

    const int i0 = pp->imin, i1 = pp->imin+pp->imax;
    const int j0 = pp->jmin, j1 = pp->jmin+pp->jmax;
    auto q = [&](int ii, int jj) { return (ii-pp->imin)*pp->jmax + (jj-pp->jmin); };

    const double th = ship_th;
    for(int n=0; n<6; ++n)
    s->u[n] = (th<0.0) ? o0->amr_u(n) : (1.0-th)*sh_old[0].u[n] + th*o0->amr_u(n);
    for(int n=0; n<3; ++n)
    s->c[n] = (th<0.0) ? o0->amr_c(n) : (1.0-th)*sh_old[0].c[n] + th*o0->amr_c(n);
    s->zref = p0->ZP[marge];

    // box of the patch cell centres (all cells of the arrays)
    double px0=1.0e300, px1=-1.0e300, py0=1.0e300, py1=-1.0e300;
    for(int ii=i0; ii<i1; ++ii)
    for(int jj=j0; jj<j1; ++jj)
    {
        px0 = MIN(px0,pp->XC2D[q(ii,jj)]); px1 = MAX(px1,pp->XC2D[q(ii,jj)]);
        py0 = MIN(py0,pp->YC2D[q(ii,jj)]); py1 = MAX(py1,pp->YC2D[q(ii,jj)]);
    }

    const double psi = 1.0e-8*p0->DXM;

    // draft: vertical rays through the patch cell centres, as sixdof_obj_2D::ray_cast_2D_curv
    for(int ii=i0; ii<i1; ++ii)
    for(int jj=j0; jj<j1; ++jj)
    s->draft(ii,jj) = 0.0;

    for(int nb=0; nb<ship6->objects(); ++nb)
    {
        sixdof_obj *o = ship6->object(nb);
        double **tx = o->amr_tri(0), **ty = o->amr_tri(1), **tz = o->amr_tri(2);

        const reefamr_zone &z = zones[nb];
        if(z.bx1<px0-psi || z.bx0>px1+psi || z.by1<py0-psi || z.by0>py1+psi)
        continue;

        for(int n : ztri[nb])
        {
            double Ax=tx[n][0], Ay=ty[n][0], Az=tz[n][0];
            double Bx=tx[n][1], By=ty[n][1], Bz=tz[n][1];
            double Cx=tx[n][2], Cy=ty[n][2], Cz=tz[n][2];

            const double xs = MIN3(Ax,Bx,Cx)-2.0*psi, xe = MAX3(Ax,Bx,Cx)+2.0*psi;
            const double ys = MIN3(Ay,By,Cy)-2.0*psi, ye = MAX3(Ay,By,Cy)+2.0*psi;
            if(xe<px0 || xs>px1 || ye<py0 || ys>py1)
            continue;

            double d = (By-Cy)*(Ax-Cx) + (Cx-Bx)*(Ay-Cy);
            if(fabs(d)<1.0e-30)
            continue;

            for(int ii=i0; ii<i1; ++ii)
            for(int jj=j0; jj<j1; ++jj)
            {
                const double x = pp->XC2D[q(ii,jj)], y = pp->YC2D[q(ii,jj)];
                if(x<xs || x>xe || y<ys || y>ye)
                continue;

                double Px = x-psi, Py = y+psi;
                double u = ((By-Cy)*(Px-Cx) + (Cx-Bx)*(Py-Cy))/d;
                double v = ((Cy-Ay)*(Px-Cx) + (Ax-Cx)*(Py-Cy))/d;
                double w = 1.0-u-v;

                if(u>0.0 && v>0.0 && w>0.0)
                {
                    double Rz = u*Az + v*Bz + w*Cz;
                    if(p0->wd-Rz>0.0)
                    s->draft(ii,jj) = MAX(p0->wd-Rz,s->draft(ii,jj));
                }
            }
        }
    }

    // level set: the signed distance to the waterline of the hulls (the section with z = wd), as
    // sixdof_obj_2D::ray_cast_2D_curv on level 0: inside by the parity of the waterline segments to the right of
    // the centre (+x), the exact distance to the nearest segment, clamped to 10 cell widths. The patches and the
    // blocks 1.. of a multi-block grid build it from the hull itself (not from the level-0 grid, which does not
    // hold the blocks): the same level set as level 0 on every grid
    {
        const int ncell = pp->imax*pp->jmax;
        std::vector<double> dist(ncell);
        std::vector<int> par(ncell);
        const double z0 = p0->wd + psi;

        for(int ii=i0; ii<i1; ++ii)
        for(int jj=j0; jj<j1; ++jj)
        bp->fs(ii,jj) = 10.0*sqrt(pp->AREA2D[q(ii,jj)]);

        for(int nb=0; nb<ship6->objects(); ++nb)
        {
            sixdof_obj *o = ship6->object(nb);
            double **tx = o->amr_tri(0), **ty = o->amr_tri(1), **tz = o->amr_tri(2);

            for(int ii=i0; ii<i1; ++ii)
            for(int jj=j0; jj<j1; ++jj)
            {
                dist[q(ii,jj)] = 10.0*sqrt(pp->AREA2D[q(ii,jj)]);
                par[q(ii,jj)] = 0;
            }

            bool any = false;
            for(int n : ztri[nb])
            {
                const double X[3] = {tx[n][0], tx[n][1], tx[n][2]};
                const double Y[3] = {ty[n][0], ty[n][1], ty[n][2]};
                const double Z[3] = {tz[n][0], tz[n][1], tz[n][2]};

                double sx[2], sy[2];
                int ns=0;
                for(int m=0; m<3 && ns<2; ++m)
                {
                    const int r = (m+1)%3;
                    const double dq = Z[m]-z0, dr = Z[r]-z0;
                    if((dq<0.0 && dr>=0.0) || (dq>=0.0 && dr<0.0))
                    {
                        const double t = dq/(dq-dr);
                        sx[ns] = X[m] + t*(X[r]-X[m]);
                        sy[ns] = Y[m] + t*(Y[r]-Y[m]);
                        ++ns;
                    }
                }
                if(ns<2)
                continue;

                any = true;
                const double ax=sx[0], ay=sy[0], bx=sx[1], by=sy[1];
                const double ex=bx-ax, ey=by-ay;
                const double ll = ex*ex + ey*ey;
                const double ylo = MIN(ay,by), yhi = MAX(ay,by);

                for(int ii=i0; ii<i1; ++ii)
                for(int jj=j0; jj<j1; ++jj)
                {
                    const int c = q(ii,jj);
                    const double xc = pp->XC2D[c], yc = pp->YC2D[c];

                    // parity: the segment crosses the ray from the centre in +x (half-open in y)
                    if(ay!=by && yc>=ylo && yc<yhi && xc < ax + (yc-ay)*ex/ey)
                    ++par[c];

                    const double px = xc-ax, py = yc-ay;
                    if(fabs(px)-fabs(ex) > dist[c] || fabs(py)-fabs(ey) > dist[c])
                    continue;
                    const double t = ll>0.0 ? MAX(0.0, MIN(1.0, (px*ex + py*ey)/ll)) : 0.0;
                    const double dx = px - t*ex, dy = py - t*ey;
                    dist[c] = MIN(dist[c], sqrt(dx*dx + dy*dy));
                }
            }

            if(!any)
            continue;

            for(int ii=i0; ii<i1; ++ii)
            for(int jj=j0; jj<j1; ++jj)
            {
                const int c = q(ii,jj);
                const double v = (par[c]%2==1) ? -dist[c] : dist[c];
                bp->fs(ii,jj) = MIN(bp->fs(ii,jj), v);
            }
        }
    }

    if(!withpress)
    return;

    // the draft of the pressure, smoothed with the depth of the hulls (6DOF_obj_soft_draft.cpp)
    const bool soft = sixdof_obj::soft_draft(p0);
    if(soft)
    {
        // (the friction: the hulls as they are)
        if(sixdof_obj_2D::shape_on(p0))
        {
            if(!s->shape)
            s->shape = std::make_unique<slice4>(pp);

            const double rg = p0->W1*fabs(p0->W22)*o0->amr_ramp_draft(p0);
            for(int ii=i0; ii<i1; ++ii)
            for(int jj=j0; jj<j1; ++jj)
            {
            i=ii; j=jj;
            (*s->shape)(ii,jj) = -rg*s->Hsolid(pp,bp->fs)*s->draft(ii,jj);
            }
        }

        for(int ii=i0; ii<i1; ++ii)
        for(int jj=j0; jj<j1; ++jj)
        {
        s->draft(ii,jj) = 0.0;
        for(int nb=0; nb<ship6->objects(); ++nb)
        s->draft(ii,jj) += ship6->object(nb)->soft_at(pp->XC2D[q(ii,jj)],pp->YC2D[q(ii,jj)]);
        }
    }

    const double ramp = o0->amr_ramp_draft(p0);

    // bilinear value of a patch field on the quadrilateral of the patch cell centres
    auto ipol = [&](slice &f, double x, double y)
    {
        int a,e;
        double wx,wy;
        pp->geo_quad(x,y,a,e,wx,wy);
        a = MAX(MIN(a,i1-2),i0);
        e = MAX(MIN(e,j1-2),j0);
        return (1.0-wx)*(1.0-wy)*f(a,e) + wx*(1.0-wy)*f(a+1,e) + (1.0-wx)*wy*f(a,e+1) + wx*wy*f(a+1,e+1);
    };

    for(int ii=i0; ii<i1; ++ii)
    for(int jj=j0; jj<j1; ++jj)
    {
        i=ii; j=jj;
        double H = s->Hsolid(pp,bp->fs);
        double xpos = pp->XC2D[q(ii,jj)] - p0->xg;
        double ypos = pp->YC2D[q(ii,jj)] - p0->yg;
        double pr = 0.0;

        if(p0->X400==2)
        for(int nb=0; nb<ship6->objects(); ++nb)
        {
            // several ships (X 20): one box each
            if(ship6->objects()>1)
            {
            xpos = pp->XC2D[q(ii,jj)] - ship6->object(nb)->amr_c(0);
            ypos = pp->YC2D[q(ii,jj)] - ship6->object(nb)->amr_c(1);
            }

            const int nq = nb<p0->X110 ? nb : 0;
            double Ls = p0->X110_xe[nq] - p0->X110_xs[nq];
            double Bs = p0->X110_ye[nq] - p0->X110_ys[nq];
            if(xpos<=Ls/2.0 && xpos>=-Ls/2.0 && ypos<=Bs/2.0 && ypos>=-Bs/2.0)
            pr -= H*p0->X401_p0*(1.0 - p0->X401_cl*pow(xpos/Ls,4.0))*(1.0 - p0->X401_cb*pow(ypos/Bs,2.0))
                   *exp(-p0->X401_a*pow(ypos/Bs,2.0))*ramp;
        }

        if(p0->X400==3)
        pr = -p0->X401_p0*exp(-pow(xpos/p0->X401_a,2));     // press <= 0, as sixdof_obj_2D::updateForcing_oned

        if(p0->X400==10)
        {
            double etaval = 0.0;
            if(p0->X410==1 && ii>i0 && ii<i1-1 && jj>j0 && jj<j1-1)
            {
                const double w = sflow_amr_ship::cellwidth(pp,ii,jj);
                double dfdx,dfdy;
                pp->geo_grad(ii,jj,bp->fs(ii+1,jj),bp->fs(ii-1,jj),bp->fs(ii,jj+1),bp->fs(ii,jj-1),dfdx,dfdy);
                double dnorm = sqrt(dfdx*dfdx + dfdy*dfdy);
                double nx = dfdx/(dnorm>1.0e-20?dnorm:1.0e20);
                double ny = dfdy/(dnorm>1.0e-20?dnorm:1.0e20);
                double xc = pp->XC2D[q(ii,jj)] + p0->X41*nx*w;
                double yc = pp->YC2D[q(ii,jj)] + p0->X41*ny*w;
                double fbval = ipol(bp->fs,xc,yc);
                if(fbval>-0.6*w)
                etaval = ipol(bp->eta,xc,yc);
            }
            pr = soft ? -fabs(p0->W22)*p0->W1*(s->draft(ii,jj)+H*etaval)*ramp
                      : -H*fabs(p0->W22)*p0->W1*(s->draft(ii,jj)+etaval)*ramp;
        }

        // level 0 computes its first ship pressure at the end of the first step (sixdof_sflow::start_shipwave):
        // none in the first step here either (X 402 1: level 0 has it from the initialisation)
        s->press(ii,jj) = (p0->count<=1 && p0->X402==0) ? 0.0 : pr;
    }
}

void sflow_amr::ship_patches(bool withpress)
{
    if(shipmode==0)
    return;

    // placed patches (G 40): the level-0 level set around them first (collective: every rank)
    if(par.place>0)
    {
        double t0 = MPI_Wtime();
        ship_fs_exchange(-1);
        tm[8] += MPI_Wtime()-t0;
    }

    if(P.empty())
    return;

    double t0 = MPI_Wtime();

    zone_setup(p0);

    for(auto c : P)
    {
        // the fields of the end of the last step (ship_loads) are those of the start of this one; a patch of the regrid
        // in between has none. X 410 1 takes the water level, with the cells around the patch filled since
        sflow_amr_ship *s = SP(c)->pship;
        const bool keep = withpress && s->now && s->nowi==SP(c)->I0 && s->nowj==SP(c)->J0 && p0->X410==0;
        s->now = false;

        if(!keep)
        ship_fields(*SP(c),withpress);
    }

    tm[8] += MPI_Wtime()-t0;
}

// the mean of the ship pressure of the patches (press_r) on the coarser grids and level 0 (shp0)
void sflow_amr::ship_press_up(lexer *p, ghostcell *pgc)
{
    for(int l=maxlev; l>=1; --l)
    block_up(l,1,7030+l,
             [&](reefamr_patch *q, int id, int k, double *v)
             {
                 sflow_amr_patch &c = *SP(q);
                 lexer *pp = c.pp;
                 const int nby = c.ny>>sy;
                 const int i0 = EXT+2*(k/nby), j0 = EY+ychild(k%nby);
                 double sp=0.0, sa=0.0;
                 for(int a=0; a<2; ++a)
                 for(int d=0; d<=sy; ++d)
                 {
                 const double A = (pp->geo_curv==1) ? pp->AREA2D[(i0+a-pp->imin)*pp->jmax + (j0+d-pp->jmin)] : 1.0;
                 sp += A*c.pship->press_r(i0+a,j0+d);
                 sa += A;
                 }
                 v[0] = sp/sa;
             },
             [&](const reefamr_block &B, int key, const double *v)
             {
                 if(B.g<0)
                 (*shp0)(B.ic,B.jc) = v[0];

                 else
                 SP(P[B.g])->pship->press_r(B.ic,B.jc) = v[0];
             });

    pgc->gcsl_start4(p,*shp0,50);
}

// X 402 2: the position of the rigid hull (sixdof_sflow::rigid_plane) needs draft and water level of the same cells: the
// pressure of level 0 with the mean of the patches, whose water level it has
slice& sflow_amr::ship_rigid_press(lexer *p, ghostcell *pgc)
{
    slice &f0 = ship6->press_level0();

    if(patches_total==0 || maxlev<1)
    return f0;

    if(shp0==nullptr)
    shp0 = new slice4(p);

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    (*shp0)(ii,jj) = f0(ii,jj);

    for(auto q : P)
    {
        sflow_amr_ship *s = SP(q)->pship;
        lexer *pp = SP(q)->pp;
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        s->press_r(ii,jj) = s->press(ii,jj);
    }

    ship_press_up(p,pgc);

    return *shp0;
}

// X 402 3: the cross flow below the hull (sixdof_sflow::cross_stage) after the stage s of all grids: the impulses from the
// discharge of level 0, the mean of the patches, to the discharge of every grid
void sflow_amr::ship_cross(lexer *p, ghostcell *pgc, int s)
{
    // sflow_momentum_RK3
    const double a = s==0 ? 0.0 : (s==1 ? 0.75 : 1.0/3.0);

    slice *WLi,*UHi,*VHi,*WLo,*UHo,*VHo;
    pmom0->stage_io(s,b0,WLi,UHi,VHi,WLo,UHo,VHo);
    ship6->cross_stage(p,b0,pgc,*b0->lid,*WLo,*UHo,*VHo,a,s,s==2);
    ship6->cross_apply(p,b0,*b0->lid,*WLo,*UHo,*VHo,true);

    for(auto q : P)
    {
    SP(q)->pmom->stage_io(s,SP(q)->b,WLi,UHi,VHi,WLo,UHo,VHo);
    ship6->cross_apply(SP(q)->pp,SP(q)->b,*SP(q)->b->lid,*WLo,*UHo,*VHo,true);
    }
}

// X 10 3: the ship pressure on level 0 for the loads and the squat at the end of the step (sixdof_sflow::sflow_step_end):
// in the covered cells the mean of the patches, as their water level (restrict_level). The level is that of the hull on
// the patch cells; with the pressure of the hull on the level-0 cells the difference at the outline was taken for a
// sinkage and a force of a ship at rest
void sflow_amr::ship_loads(lexer *p, ghostcell *pgc)
{
    if(shipmode!=3)
    return;

    // the loads are used in this step: printed (X 19) or given to CORAL (Z 40)
    if(p->count%p->X19!=0 && p->Z40==0)
    {
    ship6->loads_press(nullptr);
    ship_parts(pgc,false);
    return;
    }

    // the explicit step: the mean of the pressure that acted in the step and the one of its end (sixdof_sflow::press_loads)
    bool mean = !ship6->midpoint();

    // the patches of a regrid at the end of this step have no pressure yet: that of their last step, from the ship at its
    // start and end (every rank: placed patches)
    if(mean && sh_regrid)
    {
        double fr = 1.0;

        if(sh_count==p->count)
        for(int l=1; l<=maxlev; ++l)
        {
        fr /= sub==1 ? double(msub[l]) : 1.0;
        ship_level(l,sub_t0 + (1.0-fr)*sub_dt0,true);
        }

        else
        mean = false;
    }

    sh_regrid = false;

    if(mean)
    for(auto q : P)
    {
        sflow_amr_ship *s = SP(q)->pship;
        lexer *pp = SP(q)->pp;
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        s->press_r(ii,jj) = s->press(ii,jj);
    }

    // the body at the end of the step on the patches
    ship_patches(true);

    if(shp0==nullptr)
    shp0 = new slice4(p);

    slice &f0 = ship6->press_loads(p);
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    (*shp0)(ii,jj) = f0(ii,jj);

    // on the patches in their own field: the pressure of the patch stays as it is
    for(auto q : P)
    {
        sflow_amr_ship *s = SP(q)->pship;
        lexer *pp = SP(q)->pp;
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        s->press_r(ii,jj) = mean ? 0.5*(s->press_r(ii,jj) + s->press(ii,jj)) : s->press(ii,jj);

        s->now = true;
        s->nowi = SP(q)->I0;
        s->nowj = SP(q)->J0;
    }

    ship_press_up(p,pgc);

    ship6->loads_press(shp0);

    ship_parts(pgc,true);
}

// multi-block: the cells of the hull are those of all blocks. The native grid without its ring, the cells of which are
// those of the neighbour blocks, and the own cells of the blocks 1.. of this rank. Before the first step the pressure
// alone (the mass of the ship for the external dynamics); level: eta + draft too, in the cells around a block that of the
// neighbour block, for the gradients
void sflow_amr::ship_parts(ghostcell *pgc, bool level)
{
    if(nblk==0 || shipmode!=3)
    return;

    const double none = sflow_hull_part::znone;
    const double rg = p0->W1*fabs(p0->W22);
    vector<sflow_hull_part> &G = ship6->loads_parts();
    G.clear();

    auto cell = [](lexer *q, int ii, int jj) {return (ii-q->imin)*q->jmax + (jj-q->jmin);};

    sflow_hull_part g;
    g.p = p0;
    g.b = b0;
    g.press = level ? static_cast<slice*>(shp0) : &ship6->press_level0();
    g.shape = sixdof_obj_2D::shape_on(p0) ? &ship6->shape_level0(p0) : nullptr;
    g.i0 = g.j0 = 0;
    g.i1 = p0->knox;
    g.j1 = p0->knoy;
    g.hide = nring.data();
    G.push_back(g);

    for(int n : lev[0])
    {
        sflow_amr_patch &c = *SP(n);
        g.p = c.pp;
        g.b = c.b;
        g.press = level ? &c.pship->press_r : &c.pship->press;
        g.shape = c.pship->shape.get();
        g.i0 = EXT;
        g.i1 = EXT+c.nx;
        g.j0 = EY;
        g.j1 = EY+c.ny;
        g.hide = nullptr;
        G.push_back(g);
    }

    if(!level)
    return;

    // eta + draft in the own cells
    if(shz0==nullptr)
    shz0 = new slice4(p0);

    shzb.resize(G.size()-1);
    shhb.resize(G.size()-1);
    vector<double*> Z(1,shz0->V);
    vector<int> part(P.size(),-1);

    for(size_t m=1; m<G.size(); ++m)
    {
        shzb[m-1].resize((size_t)G[m].p->imax*G[m].p->jmax);
        shhb[m-1].assign((size_t)G[m].p->imax*G[m].p->jmax,0.0);
        Z.push_back(shzb[m-1].data());
        part[lev[0][m-1]] = int(m);
    }

    for(size_t m=0; m<G.size(); ++m)
    {
        sflow_hull_part &q = G[m];
        lexer *pp = q.p;
        const long N = (long)pp->imax*pp->jmax;

        for(long k=0; k<N; ++k)
        Z[m][k] = none;

        for(i=q.i0; i<q.i1; ++i)
        for(j=q.j0; j<q.j1; ++j)
        {
            const int k = cell(pp,i,j);

            if(m>0)
            shhb[m-1][k] = SP(lev[0][m-1])->pship->Hsolid(pp,q.b->fs);

            if(pp->flagslice4[k]>0 && pp->wet[k]==1)
            Z[m][k] = q.b->eta(i,j) - (*q.press)(i,j)/rg;
        }

        q.zeta = Z[m];
        q.H = m>0 ? shhb[m-1].data() : nullptr;
    }

    // ... and in the cells around the blocks, the ring and the halo of the native grid
    fill_run0(1,7050,
              [&](const reefamr_fill &f, double *v)
              {
                  if(f.kind==0)
                  v[0] = Z[f.g<0 ? 0 : part[f.g]][cell(f.g<0 ? p0 : P[f.g]->pp,f.si,f.sj)];

                  else
                  v[0] = none;
              },
              [&](reefamr_patch *q, int id, const reefamr_fill &f, const double *w)
              {
                  Z[part[id]][cell(q->pp,f.di,f.dj)] = w[0];
              },
              [&](const reefamr_fill &f, const double *w)
              {
                  Z[0][cell(p0,f.di,f.dj)] = w[0];
              });

    if(p0->mpi_size>1)
    {
        pgc->gcslparax(p0,*shz0,4);
        pgc->gcslparacox(p0,*shz0,10);
    }
}

// G 7 1: the level-0 body now (the triangles, the level set, u, c)
void sflow_amr::ship_save(vector<shipsave> &S)
{
    const int nb = ship6->objects();
    S.resize(nb);
    for(int k=0; k<nb; ++k)
    {
        sixdof_obj *o = ship6->object(k);
        const int nt = o->amr_tricount();
        for(int d=0; d<3; ++d)
        {
            double **t = o->amr_tri(d);
            S[k].t[d].resize(3*(size_t)nt);
            for(int n=0; n<nt; ++n)
            for(int v=0; v<3; ++v)
            S[k].t[d][3*n+v] = t[n][v];
        }
        slice &f = ship6->object(k)->amr_fs();
        S[k].fs.assign(f.V,f.V+(size_t)p0->imax*p0->jmax);
        for(int n=0; n<6; ++n)
        S[k].u[n] = o->amr_u(n);
        for(int n=0; n<3; ++n)
        S[k].c[n] = o->amr_c(n);
    }
}

// into the level-0 objects: A, or (1-th) A + th B
void sflow_amr::ship_put(const vector<shipsave> &A, const vector<shipsave> *B, double th)
{
    for(int k=0; k<(int)A.size(); ++k)
    {
        sixdof_obj *o = ship6->object(k);
        const int nt = o->amr_tricount();
        for(int d=0; d<3; ++d)
        {
            double **t = o->amr_tri(d);
            for(int n=0; n<nt; ++n)
            for(int v=0; v<3; ++v)
            t[n][v] = (B==nullptr) ? A[k].t[d][3*n+v] : (1.0-th)*A[k].t[d][3*n+v] + th*(*B)[k].t[d][3*n+v];
        }
        slice &f = ship6->object(k)->amr_fs();
        const size_t nc = A[k].fs.size();
        for(size_t m=0; m<nc; ++m)
        f.V[m] = (B==nullptr) ? A[k].fs[m] : (1.0-th)*A[k].fs[m] + th*(*B)[k].fs[m];
    }
}

// G 7 1: the body on the level-l patches at time t (in the level-0 step that started at sub_t0):
// the level-0 body linear in time between the start and the end of that step
void sflow_amr::ship_level(int l, double t, bool withpress)
{
    // (placed patches, G 40: every rank takes part in the exchange of the level set)
    if(shipmode==0 || (lev[l].empty() && par.place==0))
    return;

    double t0 = MPI_Wtime();

    double th = (t - sub_t0)/sub_dt0;
    th = MAX(MIN(th,1.0),0.0);
    const bool ti = (th<1.0-1.0e-12) && !sh_old.empty();

    const double simt = p0->simtime;
    p0->simtime = t;

    if(ti)
    {
        ship_save(sh_new);
        ship_put(sh_old,&sh_new,th);
        ship_th = th;
    }

    if(par.place>0)
    ship_fs_exchange(l);

    zone_setup(p0);
    for(int n : lev[l])
    {
    ship_fields(*SP(n),withpress);
    SP(n)->pship->now = false;     // not the end of the step (ship_patches)
    }

    if(ti)
    {
        ship_put(sh_new,nullptr,0.0);
        ship_th = -1.0;
        zone_setup(p0);
    }

    p0->simtime = simt;

    tm[8] += MPI_Wtime()-t0;
}

// ---------------------------------------------------------------------------------------------
// G 40 with the body: the level-0 level set around the placed patches (fs0_at on another rank)
// ---------------------------------------------------------------------------------------------

namespace
{
// the level-0 cells a rank holds in its arrays, in global indices: the interior and the ghost cells
inline int clampi(int v, int a, int b) { return v<a ? a : (v>b ? b : v); }
}

// the global level-0 box fs0_at reads for the cells of patch c (all cells of its arrays): the parent
// columns and rows of the cells, one more on each side
void sflow_amr::fs0_range(sflow_amr_patch &c, int &i0, int &i1, int &j0, int &j1)
{
    lexer *pp = c.pp;
    const int l = c.lev;
    i0 = fsh_s(pp->imin-EXT+c.I0,l) - 1;
    i1 = fsh_s(pp->imin+pp->imax-1-EXT+c.I0,l) + 1;
    j0 = fsh_s(pp->jmin-EY+c.J0,l) - 1;
    j1 = fsh_s(pp->jmin+pp->jmax-1-EY+c.J0,l) + 1;
}

// collective: every rank asks for the boxes of its level-l patches (l<0: all), the ranks that hold the
// cells (the domain cell nearest to it in their interior) send the cell centres and the level set of
// every body, as their own arrays hold them (ghost cells beyond the domain included)
void sflow_amr::ship_fs_exchange(int l)
{
    const int np = p0->mpi_size;
    const int nb = ship6->objects();
    const int glo = p0->imin, ghi = GNX-1 + (p0->imin+p0->imax-NX0);
    const int gjlo = p0->jmin, gjhi = GNY-1 + (p0->jmin+p0->jmax-NY0);

    // the requests of this rank: patch index and box
    vector<int> rq;
    fs0c.resize(P.size());
    for(int n=0; n<(int)P.size(); ++n)
    {
        sflow_amr_patch *c = SP(n);
        c->fsb = -1;
        if(c->lev<1 || (l>=0 && c->lev!=l))
        continue;
        fs0box &B = fs0c[n];
        fs0_range(*c,B.i0,B.i1,B.j0,B.j1);
        const size_t ni = B.i1-B.i0+1, nj = B.j1-B.j0+1;
        B.x.assign(ni,0.0);
        B.y.assign(nj,0.0);
        B.v.assign(ni*nj*nb,1.0e20);
        c->fsb = n;
        rq.push_back(n); rq.push_back(B.i0); rq.push_back(B.i1); rq.push_back(B.j0); rq.push_back(B.j1);
    }

    int nmine = (int)rq.size();
    vector<int> cnt(np), off(np);
    MPI_Allgather(&nmine,1,MPI_INT,&cnt[0],1,MPI_INT,MPI_COMM_WORLD);
    int tot = 0;
    for(int r=0; r<np; ++r) { off[r] = tot; tot += cnt[r]; }
    vector<int> all(MAX(tot,1));
    MPI_Allgatherv(nmine>0 ? &rq[0] : nullptr,nmine,MPI_INT,&all[0],&cnt[0],&off[0],MPI_INT,MPI_COMM_WORLD);

    // the cells of this rank in the boxes of every rank: request entry (index of its 5 ints), cell offset,
    // x, y, the level set of every body
    const int rec = 4+nb;
    vector<vector<double>> out(np);
    for(int r=0; r<np; ++r)
    for(int k=off[r]; k<off[r]+cnt[r]; k+=5)
    {
        const int i0 = all[k+1], i1 = all[k+2], j0 = all[k+3], j1 = all[k+4];
        const int nj = j1-j0+1;
        for(int I=i0; I<=i1; ++I)
        for(int J=j0; J<=j1; ++J)
        {
            const int Ig = clampi(I,glo,ghi), Jg = clampi(J,gjlo,gjhi);
            const int Io = clampi(Ig,0,GNX-1), Jo = clampi(Jg,0,GNY-1);
            if(Io<O0i || Io>=O0i+NX0 || Jo<O0j || Jo>=O0j+NY0)
            continue;
            const int ia = Ig-O0i, ja = Jg-O0j;
            vector<double> &o = out[r];
            o.push_back(double(k-off[r]));
            o.push_back(double((I-i0)*nj + (J-j0)));
            o.push_back(p0->XP[ia+marge]);
            o.push_back(p0->YP[ja+marge]);
            for(int b=0; b<nb; ++b)
            o.push_back(ship6->object(b)->amr_fs()(ia,ja));
        }
    }

    vector<int> sc(np), so(np), rc(np), ro(np);
    int st = 0;
    for(int r=0; r<np; ++r) { sc[r] = (int)out[r].size(); so[r] = st; st += sc[r]; }
    MPI_Alltoall(&sc[0],1,MPI_INT,&rc[0],1,MPI_INT,MPI_COMM_WORLD);
    int rt = 0;
    for(int r=0; r<np; ++r) { ro[r] = rt; rt += rc[r]; }
    vector<double> sb(MAX(st,1)), rb(MAX(rt,1));
    for(int r=0; r<np; ++r)
    std::copy(out[r].begin(),out[r].end(),sb.begin()+so[r]);
    MPI_Alltoallv(&sb[0],&sc[0],&so[0],MPI_DOUBLE,&rb[0],&rc[0],&ro[0],MPI_DOUBLE,MPI_COMM_WORLD);

    for(int m=0; m+rec<=rt; m+=rec)
    {
        const int k = int(rb[m]), cell = int(rb[m+1]);
        fs0box &B = fs0c[rq[k]];
        const int nj = B.j1-B.j0+1;
        const int a = cell/nj, e = cell%nj;
        B.x[a] = rb[m+2];
        B.y[e] = rb[m+3];
        for(int b=0; b<nb; ++b)
        B.v[(size_t)cell*nb+b] = rb[m+4+b];
    }
}

// fs0_at on the box of the patch (global indices): the same cells and weights as from the level-0 arrays
double sflow_amr::fs0_place(sflow_amr_patch &c, int ii, int jj)
{
    if(c.fsb<0)
    {
        cout<<"SFLOW AMR: the level set of the body is not there for patch "<<c.I0<<" "<<c.J0<<" (G 40)"<<endl;
        exit(1);
    }
    const fs0box &B = fs0c[c.fsb];
    lexer *pp = c.pp;
    const int l = c.lev;
    const double x = pp->XP[ii+marge];
    const double y = pp->YP[jj+marge];
    const int glo = p0->imin, ghi = GNX-1 + (p0->imin+p0->imax-NX0);
    const int gjlo = p0->jmin, gjhi = GNY-1 + (p0->jmin+p0->jmax-NY0);
    const int nj = B.j1-B.j0+1;
    auto bi = [&](int I) { return clampi(clampi(I,glo,ghi),B.i0,B.i1) - B.i0; };
    auto bj = [&](int J) { return clampi(clampi(J,gjlo,gjhi),B.j0,B.j1) - B.j0; };

    int ka = fsh_s(ii-EXT+c.I0,l);
    int la = fsh_s(jj-EY+c.J0,l);
    if(x < B.x[bi(ka)]) --ka;
    if(y < B.y[bj(la)]) --la;
    int kb = ka+1, lb = la+1;
    ka = clampi(ka,glo,ghi); kb = clampi(kb,glo,ghi);
    la = clampi(la,gjlo,gjhi); lb = clampi(lb,gjlo,gjhi);

    const double xa = B.x[bi(ka)], xb = B.x[bi(kb)], ya = B.y[bj(la)], yb = B.y[bj(lb)];
    double wx = (kb==ka) ? 0.0 : (x-xa)/(xb-xa);
    double wy = (lb==la) ? 0.0 : (y-ya)/(yb-ya);
    wx = MAX(MIN(wx,1.0),0.0);
    wy = MAX(MIN(wy,1.0),0.0);

    const int nbd = ship6->objects();
    auto f = [&](int b, int I, int J) { return B.v[((size_t)bi(I)*nj + bj(J))*nbd + b]; };
    double fsv = 1.0e20;
    for(int b=0; b<nbd; ++b)
    {
        double v = (1.0-wx)*(1.0-wy)*f(b,ka,la) + wx*(1.0-wy)*f(b,kb,la) + (1.0-wx)*wy*f(b,ka,lb) + wx*wy*f(b,kb,lb);
        fsv = MIN(fsv,v);
    }
    return fsv;
}
