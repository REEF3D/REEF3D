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

#include"soil_stress.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include"nhflow_geometry.h"
#include<cmath>
#include<algorithm>
#include<iostream>
#include<iomanip>

using namespace std;

// NHFLOW: the cells of the soil layer in the solids (A 580 1, A 581-590), from their geometry at the level of the
// cells; again where the bed of a column has moved. The row above the bed: closed where the lowest water cell is
// in a solid (no water there, so no bed pressure)
void soil_stress::embedded(lexer *p)
{
    if(embed.empty())
    {
        embed.assign(N,0);
        zembed.assign(size_t(knox)*knoy,1.0e30);
    }

    if(geom==nullptr || geom->solid_entities()==0)
    return;

    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    {
        const int n = col(i,j);
        if(zembed[n]==zbed[n])
        continue;
        zembed[n] = zbed[n];

        const double x = p->XP[i+p->marge];
        const double y = p->YP[j+p->marge];
        for(int k=0;k<knoz-1;++k)
        embed[id(i,j,k)] = geom->in_solid(p,x,y,ZP(i,j,k));

        // the lowest water cell (dry columns: at the bed)
        const double hw = std::max(d->WL(i,j),0.0);
        const double zw = zbed[n] + 0.5*(p->ZN[p->marge]+p->ZN[1+p->marge])*hw;
        embed[id(i,j,knoz-1)] = geom->in_solid(p,x,y,zw);
    }
}

// the numbers of the structures: NHFLOW the solids of the geometry, CFD the connected parts of the solid level set
void soil_stress::structure_number(lexer *p, ghostcell *pgc)
{
    const bool first = nstruc<0;

    if(layer)
    {
        if(first)
        {
            struc.assign(N,0.0);
            nstruc = geom!=nullptr ? geom->solid_entities() : 0;
        }
        if(nstruc>0 && !embed.empty())
        {
            for(int q=0;q<N;++q)
            struc[q] = double(embed[q]);
            halo(pgc,struc.data());
        }
    }
    else if(first)
    {
        struc.assign(N,0.0);
        nstruc = 0;

        if(p->solidread==1)
        {
            // the smallest cell number of the connected cells, over the faces and the ranks
            const double none = 1.0e300;
            std::vector<double> lab(N,none);
            for(int i=0;i<knox;++i)
            for(int j=0;j<knoy;++j)
            for(int k=0;k<knoz;++k)
            if(a->solid(i,j,k)<0.0)
            lab[id(i,j,k)] = (double(p->origin_i+i)*double(p->gknoy) + double(p->origin_j+j))*double(p->gknoz) + double(p->origin_k+k);

            const int e[3] = {NY*NZ,NZ,1};
            for(int it=0; it<10000; ++it)
            {
                halo(pgc,lab.data());
                int changed = 0;
                bool again = true;
                while(again)
                {
                    again = false;
                    for(int sweep=0;sweep<2;++sweep)
                    for(int m=0;m<knox*knoy*knoz;++m)
                    {
                        const int c = sweep==0 ? m : knox*knoy*knoz-1-m;
                        const int q = id(c/(knoy*knoz),(c/knoz)%knoy,c%knoz);
                        if(lab[q]==none)
                        continue;
                        for(int dir=0;dir<3;++dir)
                        if(dir!=1 || dim3)
                        for(int s=-1;s<=1;s+=2)
                        {
                            const double l = lab[q+s*e[dir]];
                            if(l<lab[q])
                            {
                                lab[q] = l;
                                again = true;
                                ++changed;
                            }
                        }
                    }
                }
                if(pgc->globalisum(changed)==0)
                break;
            }

            // numbered from the smallest (the first in x)
            double prev = -1.0;
            while(nstruc<1000)
            {
                double next = none;
                for(int q=0;q<N;++q)
                if(lab[q]>prev && lab[q]<next)
                next = lab[q];
                next = pgc->globalmin(next);
                if(next>=none)
                break;
                ++nstruc;
                for(int q=0;q<N;++q)
                if(lab[q]==next)
                struc[q] = double(nstruc);
                prev = next;
            }
        }
    }
}

// the forces of the soil on the structures and the state of the soil next to them, REEF3D_*_Soil/*-Soil-Structure.dat
void soil_stress::structure_print(lexer *p, ghostcell *pgc)
{
    const bool first = nstruc<0;

    structure_number(p,pgc);

    if(nstruc==0)
    return;

    // per structure: 0 volume, 1 faces to the fluid, 2 faces to the soil, 3 sum and 4 number of LP, 5 liquefied,
    // force of the excess pore pressure 6-8, of the residual pore pressure 9-11, of the effective stress 12-14, 15 faces
    // to liquefied soil (p_r)
    constexpr int nv = 16;
    std::vector<double> val(size_t(nv)*(nstruc+1),0.0), lpmax(nstruc+1,-1.0e30);

    const vget g{X.data(),-1,0};
    const double lpfac = (1.0+2.0*K0)/3.0*gsub;

    // the residual pore pressure p_r stops at the mean stress sigma'_0, the onset of liquefaction. The grains of the
    // liquefied soil then have no contact, the water carries their whole weight (gamma' d): the soil lifts as a fluid
    // of its saturated density
    auto liquefied = [&](int i, int j, int k) -> bool
    {
        const double depth = ctop[col(i,j)] - ZP(i,j,k);
        return residual && ctop[col(i,j)]>-1.0e29 && depth>0.0 && pr[id(i,j,k)]>=(1.0-1.0e-6)*lpfac*depth;
    };

    static const int nx[6] = {-1,1,0,0,0,0};
    static const int ny[6] = {0,0,-1,1,0,0};
    static const int nz[6] = {0,0,0,0,-1,1};

    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    {
        const int q = id(i,j,k);

        if(struc[q]>0.0)
        {
            double *v = &val[size_t(nv)*int(struc[q])];
            if(!layer || k<knoz-1)
            v[0] += DXN(i)*DYN(j)*DZN(k);
            for(int dir=0;dir<6;++dir)
            if(dim3 || (dir!=2 && dir!=3))
            if(type(i+nx[dir],j+ny[dir],k+nz[dir])==FREE)
            v[1] += 1.0;
            if(layer && k==knoz-1)
            v[1] += 1.0;
        }

        if(type(i,j,k)!=SOIL)
        continue;

        int seen[6], ns=0;
        for(int dir=0;dir<6;++dir)
        {
            if(!dim3 && (dir==2 || dir==3))
            continue;
            const int m = int(struc[id(i+nx[dir],j+ny[dir],k+nz[dir])]);
            if(m<=0)
            continue;

            double *v = &val[size_t(nv)*m];
            v[2] += 1.0;

            // the stress on the face, its normal from the structure into the soil: -(nx,ny,nz)
            const double area = dir<2 ? DYN(j)*DZN(k) : (dir<4 ? DXN(i)*DZN(k) : DXN(i)*DYN(j));
            const double n[3] = {-double(nx[dir])*area,-double(ny[dir])*area,-double(nz[dir])*area};
            // the pressures at the face: extrapolated from the cell and the soil cell behind it (on the steps of a
            // round structure the pressure has a gradient across the faces)
            double pe = X[3*N+q];
            double pp = residual ? pr[q] : 0.0;
            if(type(i-nx[dir],j-ny[dir],k-nz[dir])==SOIL)
            {
                const int q2 = id(i-nx[dir],j-ny[dir],k-nz[dir]);
                const double h1 = dir<2 ? DXN(i) : (dir<4 ? DYN(j) : DZN(k));
                const double h2 = dir<2 ? DXN(i-nx[dir]) : (dir<4 ? DYN(j-ny[dir]) : DZN(k-nz[dir]));
                const double w = h1/(h1+h2);
                pe += w*(pe - X[3*N+q2]);
                if(residual)
                pp += w*(pp - pr[q2]);
            }
            for(int c=0;c<3;++c)
            {
                v[6+c] -= pe*n[c];
                v[9+c] -= pp*n[c];
            }
            v[15] += liquefied(i,j,k) ? 1.0 : 0.0;

            // effective stress of the cell; the shear stress of the two edges of the cell on the face
            double sxx,syy,szz,d1,d2;
            normal_stress(i,j,k,g,sxx,syy,szz);
            if(dir<2)
            {
                const int e = dir==0 ? i-1 : i;
                v[12] += sxx*n[0];
                if(dim3)
                v[13] += 0.5*(edge_xy(e,j-1,k,g,d1,d2)+edge_xy(e,j,k,g,d1,d2))*n[0];
                v[14] += 0.5*(edge_xz(e,j,k-1,g,d1,d2)+edge_xz(e,j,k,g,d1,d2))*n[0];
            }
            else if(dir<4)
            {
                const int e = dir==2 ? j-1 : j;
                v[12] += 0.5*(edge_xy(i-1,e,k,g,d1,d2)+edge_xy(i,e,k,g,d1,d2))*n[1];
                v[13] += syy*n[1];
                v[14] += 0.5*(edge_yz(i,e,k-1,g,d1,d2)+edge_yz(i,e,k,g,d1,d2))*n[1];
            }
            else
            {
                const int e = dir==4 ? k-1 : k;
                v[12] += 0.5*(edge_xz(i-1,j,e,g,d1,d2)+edge_xz(i,j,e,g,d1,d2))*n[2];
                if(dim3)
                v[13] += 0.5*(edge_yz(i,j-1,e,g,d1,d2)+edge_yz(i,j,e,g,d1,d2))*n[2];
                v[14] += szz*n[2];
            }

            bool again = false;
            for(int s=0;s<ns;++s)
            again = again || seen[s]==m;
            if(again)
            continue;
            seen[ns++] = m;

            const int cc = col(i,j);
            const double depth = ctop[cc] - ZP(i,j,k);
            if(ctop[cc]>-1.0e29 && depth>0.0 && lpfac>0.0)
            {
                const double lp = (X[3*N+q] + (residual ? pr[q] : 0.0) - cpb[cc])/(lpfac*depth);
                v[3] += lp;
                v[4] += 1.0;
                v[5] += lp>=1.0 ? 1.0 : 0.0;
                lpmax[m] = std::max(lpmax[m],lp);
            }
        }
    }

    MPI_Allreduce(MPI_IN_PLACE,val.data(),int(val.size()),MPI_DOUBLE,MPI_SUM,comm);
    MPI_Allreduce(MPI_IN_PLACE,lpmax.data(),int(lpmax.size()),MPI_DOUBLE,MPI_MAX,comm);

    if(first)
    {
        for(int m=1;m<=nstruc;++m)
        if(val[size_t(nv)*m+2]>0.0)
        slist.push_back(m);

        if(p->mpirank==0 && !slist.empty())
        {
            const string name = outdir + "/" + outname + "-Structure.dat";
            if(reefckpt_open(strucfile,name.c_str(),p->I45))
            {
                strucfile<<(layer?"REEF3D::NHFLOW":"REEF3D::CFD")<<" soil stress model: the structures in the soil; LP of the soil cells at the structure (mean, largest,"
                         <<" fraction >= 1), force of the soil on it (N): Fp excess pore pressure"<<(residual?", Fr residual pore pressure":"")<<", Fs effective stress; rho_float (kg/m3): a"
                         <<" structure completely in the soil with a lower density is lifted by the pore pressure, in liquefied soil the saturated density of the soil (0: not completely in the soil)"<<endl;
                for(size_t n=0;n<slist.size();++n)
                strucfile<<"structure "<<n+1<<"  volume "<<val[size_t(nv)*slist[n]]<<" m3"<<(layer?" (in the soil)":"")<<endl;
                strucfile<<endl<<"time";
                for(size_t n=0;n<slist.size();++n)
                {
                    const string m = "_"+to_string(n+1);
                    strucfile<<"\tLPmean"<<m<<"\tLPmax"<<m<<"\tliquefied"<<m<<"\tFpx"<<m<<"\tFpy"<<m<<"\tFpz"<<m;
                    if(residual)
                    strucfile<<"\tFrx"<<m<<"\tFry"<<m<<"\tFrz"<<m;
                    strucfile<<"\tFsx"<<m<<"\tFsy"<<m<<"\tFsz"<<m<<"\trho_float"<<m;
                }
                strucfile<<endl;
            }
        }
    }

    if(p->mpirank!=0 || !strucfile.is_open())
    return;

    strucfile<<setprecision(9)<<p->simtime;
    for(int m : slist)
    {
        const double *v = &val[size_t(nv)*m];
        strucfile<<setprecision(6)<<"\t"<<(v[4]>0.0 ? v[3]/v[4] : 0.0)<<"\t"<<(v[4]>0.0 ? lpmax[m] : 0.0)<<"\t"<<(v[4]>0.0 ? v[5]/v[4] : 0.0);
        for(int c=6;c<15;++c)
        if(residual || c<9 || c>11)
        strucfile<<"\t"<<v[c];
        const bool buried = v[1]==0.0 && v[2]>0.0 && v[0]>0.0;
        // rho_float: with the part of the liquefied faces the whole weight of the grains in the water
        const double fl = buried ? v[15]/v[2] : 0.0;
        const double lift = v[8] + (1.0-fl)*v[11] + fl*gsub*v[0];
        strucfile<<"\t"<<(buried ? rhof + lift/(grav*v[0]) : 0.0);
    }
    strucfile<<endl;
}
