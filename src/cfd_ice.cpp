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

#include"cfd_ice.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include<string>

void cfd_ice::check(lexer *p, ghostcell *pgc)
{
    string why;

    if(p->G1>0)
    why = "mesh refinement (G 1)";

    if(!(p->N40==2 || p->N40==3 || p->N40==5 || p->N40==22 || p->N40==23 || p->N40==33))
    why = "this time scheme (N 40 " + to_string(p->N40) + "): N 40 2, 3 and 5 (with floating bodies X 10: N 40 2, 5)";

    if(p->F30==0 || p->F80>0 || p->F81>0)
    why = "a free surface other than the level set (F 30)";

    // a column of the free surface has to be on one rank
    const int split = pgc->globalimax((p->nb5>=0 || p->nb6>=0) ? 1 : 0);
    if(split>0)
    why = "a decomposition in the vertical: DIVEMesh M 20 2 keeps the columns on one rank";

    if(why.empty())
    return;

    if(p->mpirank==0)
    cout<<"!!! CFD ice (A 380): not available with "<<why<<" !!!"<<endl;
    pgc->final(true);
    exit(1);
}

cfd_ice::cfd_ice(lexer *p, fdm *a, ghostcell *pgc) : fnpf_ice(p,pgc,"CFD",p->N40==5 ? 1 : ((p->N40==2 || p->N40==22) ? 2 : 3),p->F60),
                                              zs(p),us(p),vs(p),ks(p),pk(p),tx(p),ty(p)
{
    for(int n=0; n<p->imax*p->jmax; ++n)
    {
    zs.V[n] = us.V[n] = vs.V[n] = pk.V[n] = tx.V[n] = ty.V[n] = 0.0;
    ks.V[n] = -1;
    }

    tauwx = &tx;
    tauwy = &ty;

    owoff = 1;
    depth0 = MAX(p->F60 - p->global_zmin, 1.0e-6);

    setup(p,pgc);

    wind(p,0,0.0,0.0,0,0.0,0.0,0.0,0.0);
}

cfd_ice::~cfd_ice()
{
}

void cfd_ice::surface_velocity(lexer *p, int ii, int jj, double &u, double &v)
{
    u = us(ii,jj);
    v = is2D ? 0.0 : vs(ii,jj);
}

void cfd_ice::ini(lexer *p, fdm *a, ghostcell *pgc)
{
    // the depression of the surface under the floes, into the level set
    for(int n=0; n<p->imax*p->jmax; ++n)
    zs.V[n] = 0.0;

    // all columns take part (no wetting and drying in CFD)
    SLICEBASELOOP
    p->wet[IJ] = 1;

    pgc->gcsl_start4Vint(p,p->wet,50);

    ini_floes(p,pgc,zs,50);

    LOOP
    if(zs(i,j)!=0.0)
    a->phi(i,j,k) += zs(i,j);

    pgc->start4(p,a->phi,51);
}

void cfd_ice::prestep(lexer *p, fdm *a, ghostcell *pgc)
{
    prestep_floes(p);
}

void cfd_ice::surface(lexer *p, fdm *a, ghostcell *pgc, field &u, field &v, field &w)
{
    SLICELOOP4
    {
    int kw=-1;

    for(k=p->knoz-1; k>=0; --k)
    if(p->flag4[IJK]>0 && a->phi(i,j,k)>=0.0)
    {
    kw=k;
    break;
    }

    ks(i,j) = kw;
    zs(i,j) = p->global_zmin - wd;
    us(i,j) = vs(i,j) = 0.0;

    if(kw>=0)
    {
    k = kw;
    zs(i,j) = p->ZP[KP] - wd;

    // the crossing above the cell
    if(k<p->knoz-1 && p->flag4[IJKp1]>0)
    {
    const double f0 = a->phi(i,j,k), f1 = a->phi(i,j,k+1);
    if(f0-f1>1.0e-20)
    zs(i,j) += p->DZP[KP]*f0/(f0-f1);
    }

    us(i,j) = 0.5*(u(i,j,k) + u(i-1,j,k));
    vs(i,j) = is2D ? 0.0 : 0.5*(v(i,j,k) + v(i,j-1,k));
    }
    }

    pgc->gcsl_start4(p,zs,50);

    // the rate of the surface: the velocity of the water below it
    SLICELOOP4
    {
    etat(i,j) = 0.0;

    if(ks(i,j)>=0 && cover(i,j)>0.0)
    {
    k = ks(i,j);
    const double ws = 0.5*(w(i,j,k) + w(i,j,k-1));
    const double ex = (zs(i+1,j) - zs(i-1,j))/(p->DXP[IP] + p->DXP[IM1]);
    const double ey = is2D ? 0.0 : (zs(i,j+1) - zs(i,j-1))/(p->DYP[JP] + p->DYP[JM1]);
    etat(i,j) = ws - us(i,j)*ex - vs(i,j)*ey;
    }
    }
}

void cfd_ice::stage(lexer *p, fdm *a, ghostcell *pgc, int s, int stages, double ca, double cb, field &u, field &v, field &w)
{
    // before the momentum of stage s: Y(s+1) = ca Y(n) + cb (Y(s) + dt L); a->phi is the new surface
    ++fnpf_ice::stage;

    if(stages>1)
    {
    position_step(p,ca,cb);

    for(auto &fl : floe)
    if(fl.type==0)
    kinematics(fl);
    }

    footprint(p);
    surface(p,a,pgc,u,v,w);

    SLICELOOP4
    pk(i,j) = 0.0;

    stage_forces(p,pk,zs);

    pgc->gcsl_start4(p,pk,50);

    if(fnpf_ice::stage==1 && (breakflag&1))
    cell1 = cell;

    velocity_step(p,ca,cb);

    if(stages==1)
    position_step(p,ca,cb);
}

void cfd_ice::source(lexer *p, fdm *a, int c)
{
    // -H grad(p)/rho of the face, into the external forces of the momentum; and the drag on the cell below the surface
    // F 41: one density, the faces in the air take the velocity of the water after the projection
    const bool single = p->F41>0;
    const double dro = MAX(p->W1 - p->W3, 1.0e-20);

    if(c==0)
    {
    ULOOP
    {
    const double dp = pk(i+1,j) - pk(i,j);

    if(dp!=0.0)
    {
    const double ro = 0.5*(a->ro(i,j,k) + a->ro(i+1,j,k));
    const double H = single ? 1.0 : MAX(0.0,MIN(1.0,(ro - p->W3)/dro));
    a->Fext(i,j,k) += rhow*H/ro*dp/p->DXP[IP];
    }

    if(k==ks(i,j))
    a->Fext(i,j,k) += 0.5*tx(i,j)/(rhow*p->DZN[KP]);

    if(k==ks(i+1,j))
    a->Fext(i,j,k) += 0.5*tx(i+1,j)/(rhow*p->DZN[KP]);
    }
    }

    if(c==1 && !is2D)
    {
    VLOOP
    {
    const double dp = pk(i,j+1) - pk(i,j);

    if(dp!=0.0)
    {
    const double ro = 0.5*(a->ro(i,j,k) + a->ro(i,j+1,k));
    const double H = single ? 1.0 : MAX(0.0,MIN(1.0,(ro - p->W3)/dro));
    a->Gext(i,j,k) += rhow*H/ro*dp/p->DYP[JP];
    }

    if(k==ks(i,j))
    a->Gext(i,j,k) += 0.5*ty(i,j)/(rhow*p->DZN[KP]);

    if(k==ks(i,j+1))
    a->Gext(i,j,k) += 0.5*ty(i,j+1)/(rhow*p->DZN[KP]);
    }
    }
}

void cfd_ice::poststep(lexer *p, fdm *a, ghostcell *pgc)
{
    poststep_floes(p,pgc,zs,50);
}

void cfd_ice::timestep(lexer *p, fdm *a, ghostcell *pgc)
{
    timestep_floes(p,pgc);
}
