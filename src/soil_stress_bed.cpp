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
#include"ghostcell.h"
#include"sediment_fdm.h"
#include<cmath>
#include<algorithm>
#include<iostream>

using namespace std;

// the columns: the top of the soil (the highest face soil - fluid), the bed pressure there, the pore pressure
// (excess and residual) of the two top soil cells and their distances, over the ranks of a column; the factor of
// the critical Shields number from the seepage gradient at the bed (S 218)
void soil_stress::columns(lexer *p, ghostcell *pgc)
{
    const int nc = knox*knoy;
    std::fill(ctop.begin(),ctop.end(),-1.0e30);
    std::fill(cpb.begin(),cpb.end(),0.0);
    std::fill(cpt.begin(),cpt.end(),0.0);
    std::fill(cdz.begin(),cdz.end(),0.0);
    std::fill(cp2.begin(),cp2.end(),0.0);
    std::fill(cdz2.begin(),cdz2.end(),0.0);

    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    if(type(i,j,k)==SOIL && type(i,j,k+1)==FREE)
    {
        const int q = id(i,j,k);
        const int n = col(i,j);
        // the bed level: the top face, or in CFD the level set where it is inside the cell above the centre
        const double h = hbed[q]>0.0 ? hbed[q] : 0.5*DZN(k);
        ctop[n] = h==0.5*DZN(k) ? ZN(i,j,k+1) : ZP(i,j,k) + h;
        cpb[n] = pb[id(i,j,k+1)];
        cpt[n] = X[3*N+q] + (residual ? pr[q] : 0.0);
        cdz[n] = h;
        if(k>0 && type(i,j,k-1)==SOIL)
        {
            cp2[n] = X[3*N+id(i,j,k-1)] + (residual ? pr[id(i,j,k-1)] : 0.0);
            cdz2[n] = 0.5*(DZN(k-1)+DZN(k));
        }
        else
        cp2[n] = cdz2[n] = 0.0;
    }

    std::vector<double> zmax(nc);
    MPI_Allreduce(ctop.data(),zmax.data(),nc,MPI_DOUBLE,MPI_MAX,colcomm);
    for(int n=0;n<nc;++n)
    if(ctop[n]!=zmax[n])
    cpb[n] = cpt[n] = cdz[n] = cp2[n] = cdz2[n] = 0.0;
    ctop = zmax;
    MPI_Allreduce(MPI_IN_PLACE,cpb.data(),nc,MPI_DOUBLE,MPI_SUM,colcomm);
    MPI_Allreduce(MPI_IN_PLACE,cpt.data(),nc,MPI_DOUBLE,MPI_SUM,colcomm);
    MPI_Allreduce(MPI_IN_PLACE,cdz.data(),nc,MPI_DOUBLE,MPI_SUM,colcomm);
    MPI_Allreduce(MPI_IN_PLACE,cp2.data(),nc,MPI_DOUBLE,MPI_SUM,colcomm);
    MPI_Allreduce(MPI_IN_PLACE,cdz2.data(),nc,MPI_DOUBLE,MPI_SUM,colcomm);

    columns_covered(p,pgc);

    // critical Shields factor: i = (p_2 - p_1)/(gamma_w dz), upward positive, between the centres of the two top soil
    // cells (with one soil cell (p_1 - p_b)/(gamma_w dz/2)): continuous when the bed moves through a cell (the
    // half cell to the bed jumps then: the pressure of the new top cell against the bed pressure one cell lower,
    // an unstable feedback with erosion); i_c = (s-1)(1-n); at least fmin (a fluidised bed: the sediment model
    // divides by the critical shear stress, e.g. the bedform roughness)
    const double ic = (p->S209/rhof - 1.0)*(1.0 - p->S205);
    const double fmin = 0.05;
    for(int n=0;n<nc;++n)
    {
        double f = 1.0;
        if(p->S218>0 && ctop[n]>-1.0e29 && cdz[n]>0.0 && ic>0.0)
        {
            const double grad = cdz2[n]>0.0 ? (cp2[n] - cpt[n])/(rhof*grav*cdz2[n]) : (cpt[n] - cpb[n])/(rhof*grav*cdz[n]);
            f = 1.0 - grad/ic;
            f = p->S218==1 ? std::min(std::max(f,fmin),1.0) : std::max(f,fmin);
        }
        bedfac[n] = f;
    }
}

// the columns of soil covered by a structure (below a cable half in the bed, a slab on it): no face soil - fluid,
// so no bed level; the bed level and the bed pressure around the structure instead, averaged inwards from the
// columns next to it. Without it sigma'_0 was zero there, the residual pore pressure cut to zero (the soil below
// a cable drained) and the liquefaction potential not defined
void soil_stress::columns_covered(lexer *p, ghostcell *pgc)
{
    const int nc = knox*knoy;
    std::vector<double> soil(nc,0.0);
    for(int q : own[3])
    soil[col(q/(NY*NZ)-1,(q/NZ)%NY-1)] = 1.0;
    MPI_Allreduce(MPI_IN_PLACE,soil.data(),nc,MPI_DOUBLE,MPI_MAX,colcomm);

    // the plane k = 0 of the arrays with halo; set: 1 with a bed level
    std::vector<double> set, zt, pt;
    static const int nx[4] = {-1,1,0,0};
    static const int ny[4] = {0,0,-1,1};
    int last = -1;

    for(int it=0; it<10000; ++it)
    {
        int open = 0;
        for(int n=0;n<nc;++n)
        if(soil[n]>0.0 && (it==0 ? ctop[n]<=-1.0e29 : set[id(n/knoy,n%knoy,0)]==0.0))
        ++open;
        open = pgc->globalisum(open);
        if(open==0)
        break;

        if(it==0)
        {
            set.assign(N,0.0);
            zt.assign(N,0.0);
            pt.assign(N,0.0);
            for(int n=0;n<nc;++n)
            if(ctop[n]>-1.0e29)
            {
                const int q = id(n/knoy,n%knoy,0);
                set[q] = 1.0;
                zt[q] = ctop[n];
                pt[q] = cpb[n];
            }
        }

        halo(pgc,set.data());
        halo(pgc,zt.data());
        halo(pgc,pt.data());
        const std::vector<double> s0 = set, z0 = zt, p0 = pt;
        int filled = 0;
        for(int i=0;i<knox;++i)
        for(int j=0;j<knoy;++j)
        if(s0[id(i,j,0)]==0.0)
        {
            double ns=0.0, zs=0.0, ps=0.0;
            for(int m=0;m<(dim3?4:2);++m)
            {
                const int q = id(i+nx[m],j+ny[m],0);
                ns += s0[q];
                zs += s0[q]*z0[q];
                ps += s0[q]*p0[q];
            }
            if(ns>0.0)
            {
                const int q = id(i,j,0);
                set[q] = 1.0;
                zt[q] = zs/ns;
                pt[q] = ps/ns;
                ++filled;
            }
        }
        last = pgc->globalisum(filled);
        if(last==0)
        break;
    }

    if(!set.empty())
    for(int n=0;n<nc;++n)
    if(soil[n]>0.0 && ctop[n]<=-1.0e29)
    {
        const int q = id(n/knoy,n%knoy,0);
        if(set[q]>0.0)
        {
            ctop[n] = zt[q];
            cpb[n] = pt[q];
        }
    }
}

// the amplitude of the shear stress on horizontal planes at the cell centre: txz and tyz of its four edges
double soil_stress::shear_vertical(int i, int j, int k) const
{
    const vget g{X.data(),-1,0};
    double d1,d2;
    const double txz = 0.25*(edge_xz(i-1,j,k-1,g,d1,d2)+edge_xz(i,j,k-1,g,d1,d2)+edge_xz(i-1,j,k,g,d1,d2)+edge_xz(i,j,k,g,d1,d2));
    double tyz = 0.0;
    if(dim3)
    tyz = 0.25*(edge_yz(i,j-1,k-1,g,d1,d2)+edge_yz(i,j,k-1,g,d1,d2)+edge_yz(i,j-1,k,g,d1,d2)+edge_yz(i,j,k,g,d1,d2));
    return sqrt(txz*txz + tyz*tyz);
}

// residual pore pressure of cyclic loading (S 221 T Dr), Sumer et al. (2012):
//   S_r dp_r/dt - div(k/gamma_w grad p_r) = S_r f,  f = sigma'_0/(N_l T),  N_l = (tau/(alpha sigma'_0))^(1/beta)
// tau: the largest vertical shear stress of the last full period T (tauamp); implicit Euler, p_r = 0 at the bed,
// no flux at walls and rollers; Jacobi-preconditioned CG, warm start; 0 <= p_r <= sigma'_0
void soil_stress::residual_step(lexer *p, ghostcell *pgc)
{
    const double T = p->S221_T;
    const double Dr = p->S221_Dr;
    const double alpha = 0.34*Dr + 0.084;
    const double beta = 0.37*Dr - 0.46;
    const double s0fac = (1.0+2.0*K0)/3.0*gsub;

    // the shear stress amplitude of the periods
    for(int q : own[3])
    {
        const int i = q/(NY*NZ) - 1, j = (q/NZ)%NY - 1, k = q%NZ - 1;
        tauwin[q] = std::max(tauwin[q],shear_vertical(i,j,k));
    }
    if(p->simtime>=win_t0+T-1.0e-12)
    {
        for(int q : own[3])
        {
            tauamp[q] = tauwin[q];
            tauwin[q] = 0.0;
        }
        while(win_t0+T<=p->simtime+1.0e-12)
        win_t0 += T;
    }

    // sigma'_0, the source, the storage of the cells
    const int no = int(own[3].size());
    std::vector<double> s0(no), Sv(no), bb(no), dg(no);
    for(int r=0;r<no;++r)
    {
        const int q = own[3][r];
        const int i = q/(NY*NZ) - 1, j = (q/NZ)%NY - 1, k = q%NZ - 1;
        const double V = DXN(i)*DYN(j)*DZN(k);
        const double depth = ctop[col(i,j)] - ZP(i,j,k);
        s0[r] = depth>0.0 ? s0fac*depth : 0.0;

        double f = 0.0;
        if(s0[r]>0.0 && tauamp[q]>0.0)
        {
            const double Nl = pow(tauamp[q]/(alpha*s0[r]),1.0/beta);
            f = s0[r]/(std::max(Nl,1.0e-6)*T);
        }
        Sv[r] = (1.0/(Ev*C33) + stor[q])*V;
        bb[r] = Sv[r]*(pr[q]/dt + f);

        double dsum = Sv[r]/dt;
        for(int dir=0;dir<6;++dir)
        {
            if(!dim3 && (dir==2 || dir==3))
            continue;
            int nt = dir;
            dsum += flow_trans(i,j,k,nt);
        }
        dg[r] = dsum;
    }

    static const int nbx[6] = {-1,1,0,0,0,0};
    static const int nby[6] = {0,0,-1,1,0,0};
    static const int nbz[6] = {0,0,0,0,-1,1};

    std::vector<double> x = pr;
    auto matvec = [&](std::vector<double> &v, std::vector<double> &out)
    {
        halo(pgc,v.data());
        for(int r=0;r<no;++r)
        {
            const int q = own[3][r];
            const int i = q/(NY*NZ) - 1, j = (q/NZ)%NY - 1, k = q%NZ - 1;
            double s = dg[r]*v[q];
            for(int dir=0;dir<6;++dir)
            {
                if(!dim3 && (dir==2 || dir==3))
                continue;
                int nt = dir;
                const double Tr = flow_trans(i,j,k,nt);
                if(Tr!=0.0 && nt==SOIL)
                s -= Tr*v[id(i+nbx[dir],j+nby[dir],k+nbz[dir])];
            }
            out[r] = s;
        }
    };

    std::vector<double> rr(no), zz(no), pp(N,0.0), Ap(no);
    matvec(x,Ap);
    double bn = 0.0, rz = 0.0;
    for(int r=0;r<no;++r)
    {
        rr[r] = bb[r] - Ap[r];
        zz[r] = rr[r]/dg[r];
        pp[own[3][r]] = zz[r];
        rz += rr[r]*zz[r];
        bn += bb[r]*bb[r]/dg[r];
    }
    rz = pgc->globalsum(rz);
    bn = pgc->globalsum(bn);

    pr_iter = 0;
    const double tol2 = 1.0e-20*std::max(bn,1.0e-300);
    while(rz>tol2 && pr_iter<1000)
    {
        matvec(pp,Ap);
        double pAp = 0.0;
        for(int r=0;r<no;++r)
        pAp += pp[own[3][r]]*Ap[r];
        pAp = pgc->globalsum(pAp);
        if(pAp<=0.0)
        break;
        const double al = rz/pAp;
        double rzn = 0.0;
        for(int r=0;r<no;++r)
        {
            const int q = own[3][r];
            x[q] += al*pp[q];
            rr[r] -= al*Ap[r];
            zz[r] = rr[r]/dg[r];
            rzn += rr[r]*zz[r];
        }
        rzn = pgc->globalsum(rzn);
        const double be = rzn/rz;
        rz = rzn;
        for(int r=0;r<no;++r)
        {
            const int q = own[3][r];
            pp[q] = zz[r] + be*pp[q];
        }
        ++pr_iter;
    }

    // liquefied at sigma'_0; a CG that failed (not finite): p_r of the step before, with a warning
    int bad = 0;
    for(int r=0;r<no;++r)
    if(!std::isfinite(x[own[3][r]]))
    bad = 1;
    MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm);
    if(bad)
    {
        if(p->mpirank==0)
        cout<<"soil: warning: the residual pore pressure failed at t = "<<p->simtime<<" s (not finite), p_r of the step before"<<endl;
    }
    else
    for(int r=0;r<no;++r)
    {
        const int q = own[3][r];
        pr[q] = std::min(std::max(x[q],0.0),s0[r]);
    }
    if(!bad && pr_iter>=1000 && p->mpirank==0)
    cout<<"soil: warning: the residual pore pressure CG did not converge in 1000 iterations at t = "<<p->simtime<<" s"<<endl;
    halo(pgc,pr.data());
}

// the critical Shields number of the sediment (S 218): theta_c (1 - i/i_c) of the column, after taucritbed
void soil_stress::critical_shields(lexer *p, sediment_fdm *s)
{
    if(!active || p->S218<=0)
    return;

    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    {
        const double f = bedfac[col(i,j)];
        if(f==1.0)
        continue;
        s->tau_crit(i,j) *= f;
        s->shields_crit(i,j) *= f;
        s->shearvel_crit(i,j) *= sqrt(f);
        s->MOB(i,j) = s->shields_eff(i,j)/(fabs(s->shields_crit(i,j))>1.0e-10 ? s->shields_crit(i,j) : 1.0e10);
    }
}
