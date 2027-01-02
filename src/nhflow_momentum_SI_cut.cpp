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
Architect: Hans Bihs
--------------------------------------------------------------------*/

// ---------------------------------------------------------------------------
// Cut columns of fixed solids that stand in the whole water depth (piles, piers, abutments; A 580 1, A 581-590) in the
// semi-implicit step. Without them a column is water or solid by its centre, a slanted or curved wall is a staircase and
// the blocked width depends on how the solid lies on the grid. With them, from the level set of the solid:
//   dfAx, dfAy   open part of the column face (0..1), dfB   open part of the column (0..1)
//  - faces: the discharges Qx, Qy are per width of the whole face, H_f -> dfA H_f (gravity, non-hydrostatic pressure,
//    dissipation), the predictor of the face dfA times the mean of the two cells; bed friction and the vertical
//    operator with the depth and the velocity of the open part
//  - columns: storage dfB (mass row, eta_update), the vertical velocity in the constraint of the non-hydrostatic
//    pressure on dfB, omega from the discharges over dfB
//  - cells: the gravity and pressure terms with the full depth; no velocity through the wall (cut_forcing), the
//    velocity along it is left to the flow (A 517 0: no slip, the whole velocity of the cut columns); columns with less
//    than half of their water follow the open water next to them
//  - columns with less than nhflow_solid_cutmin water are solid (df_columns: walls of the solve)
// One Cartesian grid without 6DOF bodies and VRANS. Solids that cover a part of the depth only: as before (df_faces).
// The log says why. Environment NHCUT=0: off, whole columns as before (comparisons).
// ---------------------------------------------------------------------------

#include"nhflow_momentum_SI.h"
#include"nhflow_forcing.h"
#include"nhflow_solid_columns.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include<cmath>
#include<cstdlib>
#include<iostream>
#include<iomanip>

// the open parts from d->SOLID (df_cast, forcing_ini), nhflow_solid_columns.h; dfcut: cut columns in this step
void nhflow_momentum_SI::cut_geometry(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    static const char *env = getenv("NHCUT");
    dfcut = false;

    // whole columns instead, and why (at the start, and when it changes in the run)
    auto off = [&](const char *why)
    {
        if(cutsaid!=2 && p->mpirank==0)
        cout<<"NHFLOW SI: no cut columns at the fixed solids ("<<why<<"), whole columns"<<endl;

        cutsaid = 2;
    };

    if(pnhfdf==nullptr || pnhfdf->solid_flag!=1 || patch)
    return;

    if(env!=nullptr && atoi(env)==0)
    return off("NHCUT=0");

    if(p->j_dir==0 || p->knoz<1)
    return off("2D");

    if(p->geo_curv==1)
    return off("curvilinear grid G 50");

    if(p->geo_mb>0 || p->G1>0 || prun!=nullptr)
    return off("blocks or mesh refinement");

    if(fbon)
    return off("6DOF body");

    if(vr)
    return off("porous structures");

    // the dry columns: once, the solids and the grid do not move
    if(dfSd.empty())
    {
    int ndry=0;

    SLICELOOP4
    ndry += p->wet[IJ]==0 ? 1 : 0;

    if(pgc->globalisum(ndry)>0)
    pnhfdf->column_distance(p,d,pgc,dfSd);
    }

    // the distance of the columns to the solid; a solid that covers a part of the depth: no cut columns
    if(!nhflow_solid_columns(p,d,pgc,dfS,dfSd))
    return off("a solid covers a part of the water depth");

    exchange4(p,pgc,dfS);

    // distance of the corner i+1/2, j+1/2
    auto cv = [&](int a, int b) { return nhflow_solid_column_wall(p,dfS,a,b); };
    auto corner = [&](int a, int b) { return 0.25*(cv(a,b)+cv(a+1,b)+cv(a,b+1)+cv(a+1,b+1)); };

    int nc=0;

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    dfB(ii,jj) = 1.0;

    SLICELOOP4
    {
    const double c[4] = {corner(i-1,j-1),corner(i,j-1),corner(i,j),corner(i-1,j)};
    dfB(i,j) = nhflow_solid_open2(c);

        if(dfB(i,j)<nhflow_solid_cutmin || nhflow_solid_thin(p,dfS,i,j))
        dfB(i,j) = 0.0;

        if(dfB(i,j)<1.0)
        ++nc;
    }

    dfcut = pgc->globalisum(nc)>0;

    if(!dfcut)
    return off("they take no part of a column: outside of the water or much thinner than a cell");

    exchange4(p,pgc,dfB);

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    dfAx(ii,jj) = dfAy(ii,jj) = 1.0;

    SLICELOOP1
    {
    dfAx(i,j) = nhflow_solid_open1(corner(i,j-1),corner(i,j));
        if(dfB(i,j)<=0.0 || dfB(i+1,j)<=0.0 || dfAx(i,j)<nhflow_solid_facemin)
        dfAx(i,j) = 0.0;
    }

    SLICELOOP2
    {
    dfAy(i,j) = nhflow_solid_open1(corner(i-1,j),corner(i,j));
        if(dfB(i,j)<=0.0 || dfB(i,j+1)<=0.0 || dfAy(i,j)<nhflow_solid_facemin)
        dfAy(i,j) = 0.0;
    }

    exchange1(p,pgc,dfAx);
    exchange2(p,pgc,dfAy);

    // the solid columns: DF -1, water and cut columns 1 (the ghost cells of the velocities, the turbulence model, the
    // forces P 81)
    cut_flags(p,pgc);

    if(cutsaid!=1)
    {
    cutsaid = 1;
    double A=0.0;
    SLICELOOP4
    A += (1.0-dfB(i,j))*p->DXN[IP]*p->DYN[JP];
    A = pgc->globalsum(A);
    if(p->mpirank==0)
    cout<<"NHFLOW SI: cut columns at fixed solids, plan area of the solids "<<setprecision(6)<<A<<" m^2"<<endl;
    }
}

void nhflow_momentum_SI::cut_flags(lexer *p, ghostcell *pgc)
{
    LOOP
    p->DF[IJK] = dfB(i,j)<=0.0 ? -1 : 1;

    pgc->startintV(p,p->DF,1);
}

// the open part of the faces in H_f, after the face depths of the step (mlflux_faces)
void nhflow_momentum_SI::cut_faces(lexer *p, ghostcell *pgc)
{
    if(!dfcut)
    return;

    SLICELOOP1
    Hx(i,j) *= dfAx(i,j);

    SLICELOOP2
    Hy(i,j) *= dfAy(i,j);

    exchange1(p,pgc,Hx);
    exchange2(p,pgc,Hy);
}

// no velocity through the wall in the cut columns, none in the solid; fu, fv, fw (velocity times WL) in the layout of IJK.
// Columns with little water follow the open water next to them: their explicit terms are those of a much smaller cell
// than the one the time step is made for. With an open part b < cutlink the velocity is b/cutlink times that of the column
// and for the rest that of the neighbours on the side of the water (along x, along y and the diagonal, weighted with the
// normal of the wall)
void nhflow_momentum_SI::cut_forcing(lexer *p, ghostcell *pgc, double *fu, double *fv, double *fw, slice &WL)
{
    const double cutlink = 0.5;

    auto normal = [&](double &nx, double &ny)
    {
        nx = (dfS(i+1,j)-dfS(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);
        ny = (dfS(i,j+1)-dfS(i,j-1))/(p->DYP[JP]+p->DYP[JM1]);
        const double nn = sqrt(nx*nx+ny*ny);

        if(nn>1.0e-10)
        {
        nx/=nn;
        ny/=nn;
        }

        else
        nx=ny=0.0;
    };

    LOOP
    {
        // A 517 0: no slip, the whole velocity of the cut columns
        if(dfB(i,j)<=0.0 || (p->A517==0 && dfB(i,j)<1.0))
        fu[IJK] = fv[IJK] = fw[IJK] = 0.0;

        else
        if(dfB(i,j)<1.0)
        {
        double nx,ny;
        normal(nx,ny);
        const double un = nx*fu[IJK] + ny*fv[IJK];
        fu[IJK] -= un*nx;
        fv[IJK] -= un*ny;
        }
    }

    if(p->A517==0)
    return;

    exchangeC(p,pgc,fu);
    exchangeC(p,pgc,fv);
    exchangeC(p,pgc,fw);

    // the columns with b < cutlink from those with more: these are not changed in the loop
    SLICELOOP4
    if(dfB(i,j)>0.0 && dfB(i,j)<cutlink)
    {
    double nx,ny;
    normal(nx,ny);
    const int si = nx>0.0 ? 1 : -1, sj = ny>0.0 ? 1 : -1;
    const int di[3] = {si,0,si}, dj[3] = {0,sj,sj};
    double w[3] = {nx*nx, ny*ny, 2.0*fabs(nx*ny)}, sw = 0.0;

        for(int q=0;q<3;++q)
        {
        const int ii=i+di[q], jj=j+dj[q];

            if(!(dfB(ii,jj)>=cutlink) || p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)]!=1 || !(WL(ii,jj)>p->A544))
            w[q]=0.0;

        sw += w[q];
        }

    const double th = dfB(i,j)/cutlink;

        KLOOP
        {
        double s[3] = {0.0,0.0,0.0};

            if(sw>1.0e-10)
            for(int q=0;q<3;++q)
            if(w[q]>0.0)
            {
            const int ii=i+di[q], jj=j+dj[q];
            const int id = (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + k-p->kmin;
            const double f = w[q]/sw*WL(i,j)/WL(ii,jj);
            s[0] += f*fu[id];
            s[1] += f*fv[id];
            s[2] += f*fw[id];
            }

        const double un = nx*s[0] + ny*s[1];
        fu[IJK] = th*fu[IJK] + (1.0-th)*(s[0]-un*nx);
        fv[IJK] = th*fv[IJK] + (1.0-th)*(s[1]-un*ny);
        fw[IJK] = th*fw[IJK] + (1.0-th)*s[2];
        }
    }
}

// omega of a cut column: the discharges of its layers over the open part (omega_update has them over the whole column)
void nhflow_momentum_SI::cut_omega(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(!dfcut)
    return;

    SLICELOOP4
    if(dfB(i,j)<1.0 && dfB(i,j)>0.0 && p->wet[IJ]==1)
    {
    double s=0.0;

        for(k=0;k<p->knoz;++k)
        {
        s -= p->DZN[KP]*layer_div_p(p,Tx,Ty)*(1.0/dfB(i,j)-1.0);
        d->omegaF[FIJKp1] += s;
        }
    }

    pgc->start7S(p,d->omegaF,17);
}

// the change of the depth of a cut column is that of its discharges over the open part: the conservative advection takes
// the difference with the velocity of the cell, so that a uniform flow stays uniform
void nhflow_momentum_SI::cut_advection(lexer *p, fdm_nhf *d, double *R, const double *f)
{
    LOOP
    if(dfB(i,j)<1.0 && dfB(i,j)>0.0 && p->wet[IJ]==1)
    R[IJK] -= (1.0/dfB(i,j)-1.0)*f[IJK]*layer_div_p(p,Tx,Ty);
}
