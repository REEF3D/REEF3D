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


// ---------------------------------------------------------------------------
// Open cell faces of the fixed solids (A 580 1, A 581-590) that stand in the whole water depth, in the explicit schemes
// (A 510 2, 3) with the pressure projection (A 520 1, 2). The semi-implicit schemes: nhflow_momentum_SI_cut.cpp.
//
// The direct forcing of whole cells makes a staircase of a turned or a curved wall: the blocked width of a pier and the force
// of the waves on a pile depend on how the solid lies on the grid. Here the columns and their faces have an open part from
// the distance to the solid (nhflow_solid_columns.h). The fluxes, the projection and the water level take them as for the
// floating bodies with X 15 11 (nhflow_bodyflux.h; d->openfix), with the velocity 0 of the solid:
//   d->MBX, d->MBY   open part of the x and y faces, the same over the depth
//   d->MBZ           open part of the column (the water level: level_rate)
//   d->FBNEAR        the columns near the solid; the scheme is unchanged beyond them
// Cells: solid columns (open part below nhflow_solid_cutmin) at rest, DF -1. In the cut columns no velocity through the wall;
// columns with less than half of their water follow the open water next to them for the rest (as in the semi-implicit step:
// their explicit terms are those of a much smaller cell).
//
// One grid, Cartesian or curvilinear (G 50 without blocks). With a floating body of X 15 11 (X 10 1, 2; Cartesian grid) both in
// the same arrays: nhflow_bodyflux_fixed.h. As before (whole cells) for solids that cover a part of the depth, with other
// bodies, VRANS, mesh refinement, blocks, and with the fourth-order projection (A 508 1), the implicit cross terms (A 529 1)
// and no slip (A 517 0).
// The log says why. Environment NHCUT=0: off.
// ---------------------------------------------------------------------------

#include"nhflow_forcing.h"
#include"nhflow_bodyflux.h"
#include"nhflow_bodyflux_fixed.h"
#include"nhflow_solid_columns.h"
#include"coral/reef3d/coral_reef3d.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"vrans.h"
#include"vrans_definitions.h"
#include<cstdlib>
#include<iostream>
#include<iomanip>

void nhflow_forcing::open_faces_ini(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const char *env = getenv("NHCUT");

    if(d->openfix || solid_flag!=1 || (p->A510!=2 && p->A510!=3) || amr_grid || p->amr_patch!=0)
    return;

    // whole cells instead, and why (once: at the first stage, the last try)
    auto off = [&](const char *why)
    {
        if(openlate && p->mpirank==0)
        cout<<"NHFLOW: no open cell faces at the fixed solids ("<<why<<"), whole cells"<<endl;
    };

    if(env!=nullptr && atoi(env)==0)
    return off("NHCUT=0");

    if(p->j_dir==0 || p->knoz<1)
    return off("2D");

    if(p->geo_mb>0 || p->G1>0)
    return off("blocks or mesh refinement");

    if(p->A534==1 || (p->A520!=1 && p->A520!=2) || p->A508==1 || p->A529==1)
    return off("A 534 1, A 508 1, A 529 1 or not A 520 1, 2");

    // the cut columns at rest, their faces open for the fluxes: the velocities grew without limit after 20 to 35 s
    if(p->A517==0)
    return off("no slip A 517 0 in the explicit schemes");

    // a floating body with the same fluxes (X 15 11) goes together with them
    if((floating_flag==1 || p->X10>0) && !((p->X10==1 || p->X10==2) && p->X15==11 && p->X16==0 && p->X13<2))
    return off("6DOF body without X 15 11");

    if(dlm_flag==1 || (p->X10==0 && p->X13>0) || p->X330>0 || p->Z30>0 || p->A599==1 || d->thinbody!=nullptr || d->MBETA!=nullptr)
    return off("other bodies or structures");

    // (REEF3D::CORAL alone puts nothing into the cells)
    if(p->Z40>0 && coral_reef3d::text_has_walls(pgc->mpi_comm))
    return off("bags or skirts of coral.txt");

    if(p->B200>0)
    return off("porous structures B 200");

    openS = std::make_shared<slice4>(p);
    openB = std::make_shared<slice4>(p);
    slice4 &S = *openS, &B = *openB;

    auto exch = [&](slice &f)
    {
        if(p->mpi_size>1)
        {
        pgc->gcslparax(p,f,4);
        pgc->gcslparacox(p,f,14);
        }
    };

    // the dry columns
    std::vector<double> Sd;
    int ndry=0;

    SLICELOOP4
    ndry += p->wet[IJ]==0 ? 1 : 0;

    if(pgc->globalisum(ndry)>0)
    column_distance(p,d,pgc,Sd);

    if(!nhflow_solid_columns(p,d,pgc,S,Sd))
    return off("a solid covers a part of the water depth");

    exch(S);

    // distance of the corner a+1/2, b+1/2
    auto corner = [&](int a, int b)
    {
        return 0.25*(nhflow_solid_column_wall(p,S,a,b) + nhflow_solid_column_wall(p,S,a+1,b)
                   + nhflow_solid_column_wall(p,S,a,b+1) + nhflow_solid_column_wall(p,S,a+1,b+1));
    };

    int nc=0;

    for(int q=0; q<p->imax*p->jmax; ++q)
    B.V[q] = 1.0;

    SLICELOOP4
    {
    const double c[4] = {corner(i-1,j-1),corner(i,j-1),corner(i,j),corner(i-1,j)};
    B(i,j) = nhflow_solid_open2(c);

        if(B(i,j)<nhflow_solid_cutmin || nhflow_solid_thin(p,S,i,j))
        B(i,j) = 0.0;

        if(B(i,j)<1.0)
        ++nc;
    }

    if(pgc->globalisum(nc)==0)
    return off("they take no part of a column: outside of the water or much thinner than a cell");

    exch(B);

    // the arrays of nhflow_bodyflux.h: open parts 1, velocities and corrections 0
    const int n = p->imax*p->jmax*(p->kmax+2);
    double **one[] = {&d->MBETA,&d->MBX,&d->MBY,&d->MBZ};
    double **zero[] = {&d->MCHI,&d->MRCX,&d->MRCY,&d->FBUX,&d->FBUY,&d->FBWZ,&d->FBDU,&d->FBDV,&d->LSFIX};

    for(auto a : zero)
    p->Darray(*a,n);

    for(auto a : one)
    {
    p->Darray(*a,n);
        for(int q=0; q<n; ++q)
        (*a)[q] = 1.0;
    }

    p->Iarray(d->FBNEAR,p->imax*p->jmax);
    d->MPROJ = 1;
    d->openfix = true;

    // smallest open part of a link: the Poisson equation stays regular inside the solid
    const double bmin = 1.0e-4;

    LOOP
    {
    d->MBETA[IJK] = d->MBZ[IJK] = MAX(B(i,j),bmin);

    // the side of the water at a face (nhflow_HLL.cpp)
    d->LSFIX[IJK] = B(i,j)>0.0 ? MAX(S(i,j),1.0e-10) : MIN(S(i,j),-1.0e-10);

        if(p->flag4[Ip1JK]>0 || i==p->knox-1)
        {
        const double a = (B(i,j)>0.0 && B(i+1,j)>0.0) ? nhflow_solid_open1(corner(i,j-1),corner(i,j)) : 0.0;
        d->MBX[IJK] = a<nhflow_solid_facemin ? bmin : a;
        }

        if(p->flag4[IJp1K]>0 || j==p->knoy-1)
        {
        const double a = (B(i,j)>0.0 && B(i,j+1)>0.0) ? nhflow_solid_open1(corner(i-1,j),corner(i,j)) : 0.0;
        d->MBY[IJK] = a<nhflow_solid_facemin ? bmin : a;
        }
    }

    // the walls of the domain: open links
    LOOP
    {
        if(p->flag4[Ip1JK]<0)
        d->MBX[IJK] = 1.0;

        if(p->flag4[IJp1K]<0)
        d->MBY[IJK] = 1.0;
    }

    pgc->start4V(p,d->MBETA,1);
    pgc->start4V(p,d->MBZ,1);
    pgc->start4V(p,d->MBX,1);
    pgc->start4V(p,d->MBY,1);
    pgc->start4V(p,d->LSFIX,1);

    LOOP
    {
        if(p->flag4[Im1JK]<0)
        d->MBX[Im1JK] = 1.0;

        if(p->flag4[IJm1K]<0)
        d->MBY[IJm1K] = 1.0;
    }

    // columns near the solid
    SLICELOOP4
    d->FBNEAR[IJ] = B(i,j)<1.0 ? 1 : 0;

    pgc->gcsl_start4Vint(p,d->FBNEAR,1);

    for(int qn=0; qn<nhflow_bodyflux::nnear; ++qn)
    {
        SLICELOOP4
        if(d->FBNEAR[IJ]==0 && (d->FBNEAR[Ip1J]==1 || d->FBNEAR[Im1J]==1 || d->FBNEAR[IJp1]==1 || d->FBNEAR[IJm1]==1))
        d->FBNEAR[IJ] = 2;

        SLICELOOP4
        if(d->FBNEAR[IJ]==2)
        d->FBNEAR[IJ] = 1;

        pgc->gcsl_start4Vint(p,d->FBNEAR,1);
    }

    // a floating body (X 15 11) beside them
    if(p->X10>0)
    nhflow_bodyflux::keep_fixed(p,d,B,bmin);

    double A=0.0;
    SLICELOOP4
    A += (1.0-B(i,j))*p->cellarea(i,j);
    A = pgc->globalsum(A);

    if(p->mpirank==0)
    cout<<"NHFLOW: open cell faces at fixed solids, plan area of the solids "<<setprecision(6)<<A<<" m^2"<<(d->openship ? ", together with the floating body (X 15 11)" : "")<<endl;
}

bool nhflow_forcing::open_faces_solid(lexer *p, int ii, int jj)
{
    return (*openB)(ii,jj)<=0.0;
}

// the forcing of the stage, before the projection: FX, FY, FZ, and the change of the velocities (d->FBDU, d->FBDV), which is not
// one of the water at the open faces (nhflow_bodyflux::rc_carry)
void nhflow_forcing::open_faces_forcing(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, double *U, double *V, double *W)
{
    const double cutlink = 0.5;
    slice4 &S = *openS, &B = *openB;

    pgc->start4V(p,U,gcval_u);
    pgc->start4V(p,V,gcval_v);
    pgc->start4V(p,W,gcval_w);

    LOOP
    {
    d->FBDU[IJK] = d->FBDV[IJK] = 0.0;

    const double b = B(i,j);

        if(b>=1.0)
        continue;

    double un=0.0, vn=0.0, wn=0.0;      // the velocity after the forcing

        if(b>0.0)
        {
        // n1, n2: along the grid lines, nx, ny: in x and y (not the same on a curvilinear grid)
        double n1,n2;
        nhflow_solid_normal(p,S,i,j,n1,n2);
        double nx=n1, ny=n2;

            if(p->geo_curv==1)
            {
            p->geo_grad(i,j,S(i+1,j),S(i-1,j),S(i,j+1),S(i,j-1),nx,ny);
            const double nn = sqrt(nx*nx+ny*ny);
            nx = nn>1.0e-10 ? nx/nn : 0.0;
            ny = nn>1.0e-10 ? ny/nn : 0.0;
            }

        double uw = nx*U[IJK] + ny*V[IJK];
        un = U[IJK] - uw*nx;
        vn = V[IJK] - uw*ny;
        wn = W[IJK];

            if(b<cutlink)
            {
            const int si = n1>0.0 ? 1 : -1, sj = n2>0.0 ? 1 : -1;
            const int di[3] = {si,0,si}, dj[3] = {0,sj,sj};
            const double w[3] = {n1*n1, n2*n2, 2.0*fabs(n1*n2)};
            double sw=0.0, s[3]={0.0,0.0,0.0};

                for(int q=0;q<3;++q)
                {
                const int ii=i+di[q], jj=j+dj[q];

                    if(!(B(ii,jj)>=cutlink) || p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)]!=1)
                    continue;

                const int id = (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + k-p->kmin;
                sw += w[q];
                s[0] += w[q]*U[id];
                s[1] += w[q]*V[id];
                s[2] += w[q]*W[id];
                }

                if(sw>1.0e-10)
                for(int q=0;q<3;++q)
                s[q] /= sw;

            const double th = b/cutlink;
            uw = nx*s[0] + ny*s[1];
            un = th*un + (1.0-th)*(s[0]-uw*nx);
            vn = th*vn + (1.0-th)*(s[1]-uw*ny);
            wn = th*wn + (1.0-th)*s[2];
            }
        }

    const double fac = 1.0/(alpha*p->dt*CPORNH);

    d->FBDU[IJK] = un - U[IJK];
    d->FBDV[IJK] = vn - V[IJK];

    FX[IJK] += fac*(un - U[IJK]);
    FY[IJK] += fac*(vn - V[IJK]);
    FZ[IJK] += fac*(wn - W[IJK]);
    }

    // no pressure at the nodes inside the solid
    LOOP
    if(B(i,j)<=0.0)
    d->P[FIJK] = 0.0;
}
