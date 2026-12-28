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

#include"soil_stress.h"
#include"lexer.h"
#include"ghostcell.h"
#include"soil_stress_mg.h"
#include<cmath>
#include<algorithm>
#include<iostream>
#include<memory>
#include<Eigen/Sparse>

using namespace std;

namespace
{
// shear strain energy of an edge with the cells A (lo, left), B (lo, right), C (hi, left), D (hi, right):
// gamma = du/dr (u of the rows lo: A-B, hi: C-D, across the rows) + dv/dc (v of the columns left: A-C,
// right: B-D, across the columns). A fluid or roller cell: free of shear. A row (column) of two walls:
// the wall is at the edge, u = 0 there, half the distance. de_r, de_c: the extent of the edge volume
// across the rows and the columns (zero for an edge without energy).
double shear(int tA, int tB, int tC, int tD,
             double ulo, double uhi, double hlo, double hhi, double hr,
             double vl, double vr, double hl, double hrr, double hc,
             double G, double &de_r, double &de_c)
{
    const int S = soil_stress::SOIL, W = soil_stress::WALL;
    de_r = de_c = 0.0;

    if(tA!=S && tB!=S && tC!=S && tD!=S)
    return 0.0;

    auto solidlike = [&](int t) {return t==S || t==W;};
    if(!solidlike(tA) || !solidlike(tB) || !solidlike(tC) || !solidlike(tD))
    return 0.0;

    double g1, g2;

    if(tA==W && tB==W)
    {
        de_r = 0.5*hhi;
        g1 = uhi/de_r;
    }
    else if(tC==W && tD==W)
    {
        de_r = 0.5*hlo;
        g1 = -ulo/de_r;
    }
    else
    {
        de_r = hr;
        g1 = (uhi-ulo)/de_r;
    }

    if(tA==W && tC==W)
    {
        de_c = 0.5*hrr;
        g2 = vr/de_c;
    }
    else if(tB==W && tD==W)
    {
        de_c = 0.5*hl;
        g2 = -vl/de_c;
    }
    else
    {
        de_c = hc;
        g2 = (vr-vl)/de_c;
    }

    return G*(g1+g2);
}
}

// the preconditioner: the Cholesky factors of the elastic block A (+ c0 rho M) and of the pressure block
// S + beta V + T/a0, beta V standing for B A^-1 B^T (beta = 1/(Ev C33), the constrained modulus);
// refactorised when the soil region changes or a0, c0 change by more than 20 %.
// S 220 1: per rank (block Jacobi over the ranks); S 220 2 (the default on several ranks): the whole soil,
// gathered on rank 0 (its rows assembled by the ranks in a global numbering), the iterations of one rank;
// large 3D soils (S 220 0): a multigrid V-cycle for each block instead of the factors (soil_stress_mg.h)
struct soil_stress::factor
{
    Eigen::SimplicialLLT<Eigen::SparseMatrix<double> > llt_u, llt_p;
    std::vector<int> lidx;          // local number of an unknown (block*N + q), -1 for none
    std::vector<int> lu, lp;        // the unknowns (block*N + q) of the local numbers
    std::vector<double> ctype_f;    // the soil region of the factors
    double a0f=0.0, c0f=0.0;
    bool ok_u=false, ok_p=false;
    Eigen::VectorXd ru, rp, zu, zp;

    // multigrid
    std::unique_ptr<soil_mg> mgu, mgp;

    // S 220 2
    bool global=false;
    std::vector<double> gu, gp;     // global number of the unknowns of the rank and of its halo (-1 none)
    int ou=0, op=0, nut=0, npt=0;   // first global number of the rank, totals
    std::vector<int> cnt_u, dsp_u, cnt_p, dsp_p;   // rank 0: the pieces of the ranks
    Eigen::VectorXd fu, fp, gzu, gzp;              // rank 0: the whole vectors
};

soil_stress::~soil_stress()
{
    delete fac;
}

// the region and a0, c0 of the factors, for the checkpoints
void soil_stress::factor_state(double &a0f, double &c0f, bool &have, std::vector<double> &ct) const
{
    have = fac!=nullptr && !fac->ctype_f.empty();
    if(!have)
    return;
    a0f = fac->a0f;
    c0f = fac->c0f;
    ct = fac->ctype_f;
}

// txz at x between the cells i, i+1 and z between k, k+1; dxe, dze: the extent of its volume
double soil_stress::edge_xz(int i, int j, int k, const vget &g, double &dxe, double &dze) const
{
    return shear(type(i,j,k),type(i+1,j,k),type(i,j,k+1),type(i+1,j,k+1),
                 U(g,0,i,j,k),U(g,0,i,j,k+1),DZN(k),DZN(k+1),DZP(k),
                 U(g,2,i,j,k),U(g,2,i+1,j,k),DXN(i),DXN(i+1),DXP(i),
                 Ev*Gv,dze,dxe);
}

// tyz at y between j, j+1 and z between k, k+1
double soil_stress::edge_yz(int i, int j, int k, const vget &g, double &dye, double &dze) const
{
    return shear(type(i,j,k),type(i,j+1,k),type(i,j,k+1),type(i,j+1,k+1),
                 U(g,1,i,j,k),U(g,1,i,j,k+1),DZN(k),DZN(k+1),DZP(k),
                 U(g,2,i,j,k),U(g,2,i,j+1,k),DYN(j),DYN(j+1),DYP(j),
                 Ev*Gv,dze,dye);
}

// txy at x between i, i+1 and y between j, j+1
double soil_stress::edge_xy(int i, int j, int k, const vget &g, double &dxe, double &dye) const
{
    return shear(type(i,j,k),type(i+1,j,k),type(i,j+1,k),type(i+1,j+1,k),
                 U(g,0,i,j,k),U(g,0,i,j+1,k),DYN(j),DYN(j+1),DYP(j),
                 U(g,1,i,j,k),U(g,1,i+1,j,k),DXN(i),DXN(i+1),DXP(i),
                 Ev*Gh,dye,dxe);
}

double soil_stress::strain_vol(int i, int j, int k, const vget &g) const
{
    double ev = (U(g,0,i,j,k)-U(g,0,i-1,j,k))/DXN(i) + (U(g,2,i,j,k)-U(g,2,i,j,k-1))/DZN(k);
    if(dim3)
    ev += (U(g,1,i,j,k)-U(g,1,i,j-1,k))/DYN(j);
    return ev;
}

void soil_stress::normal_stress(int i, int j, int k, const vget &g, double &sxx, double &syy, double &szz) const
{
    sxx = syy = szz = 0.0;
    if(type(i,j,k)!=SOIL)
    return;

    const double exx = (U(g,0,i,j,k)-U(g,0,i-1,j,k))/DXN(i);
    const double ezz = (U(g,2,i,j,k)-U(g,2,i,j,k-1))/DZN(k);
    const double eyy = dim3 ? (U(g,1,i,j,k)-U(g,1,i,j-1,k))/DYN(j) : 0.0;

    sxx = Ev*(C11*exx + C12*eyy + C13*ezz);
    syy = Ev*(C12*exx + C11*eyy + C13*ezz);
    szz = Ev*(C13*(exx+eyy) + C33*ezz);
}

// lumped mass of a face: half the volume of its soil cells
double soil_stress::face_mass(int c, int i, int j, int k) const
{
    int i2=i, j2=j, k2=k;
    if(c==0) ++i2;
    if(c==1) ++j2;
    if(c==2) ++k2;

    double m = 0.0;
    if(type(i,j,k)==SOIL)
    m += 0.5*DXN(i)*DYN(j)*DZN(k);
    if(type(i2,j2,k2)==SOIL)
    m += 0.5*DXN(i2)*DYN(j2)*DZN(k2);
    return rho*m;
}

// row of (A + c0 rho M) u - B^T p at the face c of the cell i,j,k
double soil_stress::mech_row(int c, int i, int j, int k, const vget &g) const
{
    double sL[3], sR[3], row = 0.0, t1, t2, d1, d2, e1, e2;

    if(c==0)
    {
        normal_stress(i,j,k,g,sL[0],sL[1],sL[2]);
        normal_stress(i+1,j,k,g,sR[0],sR[1],sR[2]);
        const double area = DYN(j)*DZN(k);
        row = (sL[0]-sR[0])*area;

        t1 = edge_xz(i,j,k-1,g,d1,e1);
        t2 = edge_xz(i,j,k,g,d2,e2);
        row += (t1*d1 - t2*d2)*DYN(j);

        if(dim3)
        {
            t1 = edge_xy(i,j-1,k,g,d1,e1);
            t2 = edge_xy(i,j,k,g,d2,e2);
            row += (t1*d1 - t2*d2)*DZN(k);
        }
        row -= (P(g,i,j,k)-P(g,i+1,j,k))*area;
    }

    if(c==1)
    {
        normal_stress(i,j,k,g,sL[0],sL[1],sL[2]);
        normal_stress(i,j+1,k,g,sR[0],sR[1],sR[2]);
        const double area = DXN(i)*DZN(k);
        row = (sL[1]-sR[1])*area;

        t1 = edge_xy(i-1,j,k,g,d1,e1);
        t2 = edge_xy(i,j,k,g,d2,e2);
        row += (t1*e1 - t2*e2)*DZN(k);

        t1 = edge_yz(i,j,k-1,g,d1,e1);
        t2 = edge_yz(i,j,k,g,d2,e2);
        row += (t1*d1 - t2*d2)*DXN(i);

        row -= (P(g,i,j,k)-P(g,i,j+1,k))*area;
    }

    if(c==2)
    {
        normal_stress(i,j,k,g,sL[0],sL[1],sL[2]);
        normal_stress(i,j,k+1,g,sR[0],sR[1],sR[2]);
        const double area = DXN(i)*DYN(j);
        row = (sL[2]-sR[2])*area;

        t1 = edge_xz(i-1,j,k,g,d1,e1);
        t2 = edge_xz(i,j,k,g,d2,e2);
        row += (t1*e1 - t2*e2)*DYN(j);

        if(dim3)
        {
            t1 = edge_yz(i,j-1,k,g,d1,e1);
            t2 = edge_yz(i,j,k,g,d2,e2);
            row += (t1*e1 - t2*e2)*DXN(i);
        }
        row -= (P(g,i,j,k)-P(g,i,j,k+1))*area;
    }

    if(model==2)
    row += c0*face_mass(c,i,j,k)*U(g,c,i,j,k);

    return row;
}

// transmissibility of the face of the cell i,j,k to the neighbour in direction dir (0 x-, 1 x+, 2 y-,
// 3 y+, 4 z-, 5 z+); nt: the type of the neighbour, 0 for an impermeable face
// transmissibility of the face dir (0 x-, 1 x+, 2 y-, 3 y+, 4 z-, 5 z+) of the soil cell; dir returns the type of
// the neighbour. To the bed above a top cell: over the distance to the bed level (hbed); pc: over the half cell
// (the preconditioner, which then does not change with the bed level between factorisations)
double soil_stress::flow_trans(int i, int j, int k, int &dir, bool pc) const
{
    int ii=i, jj=j, kk=k;
    double area, dist, K;

    if(dir<2)
    {
        ii += dir==0 ? -1 : 1;
        area = DYN(j)*DZN(k);
        K = Kx;
        dist = dir==0 ? DXP(i-1) : DXP(i);
        if(type(ii,jj,kk)==FREE) dist = 0.5*DXN(i);
    }
    else if(dir<4)
    {
        jj += dir==2 ? -1 : 1;
        area = DXN(i)*DZN(k);
        K = Ky;
        dist = dir==2 ? DYP(j-1) : DYP(j);
        if(type(ii,jj,kk)==FREE) dist = 0.5*DYN(j);
    }
    else
    {
        kk += dir==4 ? -1 : 1;
        area = DXN(i)*DYN(j);
        K = Kz;
        dist = dir==4 ? DZP(k-1) : DZP(k);
        if(type(ii,jj,kk)==FREE)
        {
            dist = 0.5*DZN(k);
            const double h = hbed[id(i,j,k)];
            if(dir==5 && !pc && h>0.0)
            dist = h;
        }
    }

    const int t = type(ii,jj,kk);
    dir = t;
    if(t!=SOIL && t!=FREE)
    return 0.0;
    return K*area/dist;
}

// row of -B u - (S + T/a0) p at the soil cell i,j,k
double soil_stress::flow_row(int i, int j, int k, const vget &g) const
{
    const double V = DXN(i)*DYN(j)*DZN(k);
    const double pc = P(g,i,j,k);
    double row = -strain_vol(i,j,k,g)*V - stor[id(i,j,k)]*V*pc;

    static const int nbx[6] = {-1,1,0,0,0,0};
    static const int nby[6] = {0,0,-1,1,0,0};
    static const int nbz[6] = {0,0,0,0,-1,1};

    for(int dir=0;dir<6;++dir)
    {
        if(!dim3 && (dir==2 || dir==3))
        continue;
        int nt = dir;
        const double T = flow_trans(i,j,k,nt);
        if(T==0.0)
        continue;
        const double pn = nt==SOIL ? P(g,i+nbx[dir],j+nby[dir],k+nbz[dir]) : 0.0;
        row -= T/a0*(pc - pn);
    }
    return row;
}

void soil_stress::rhs(std::vector<double> &bb) const
{
    const vget gn{Xn.data(),-1,0};
    const vget gnn{Xnn.data(),-1,0};

    auto ijk = [&](int q, int &i, int &j, int &k)
    {
        i = q/(NY*NZ) - 1;
        j = (q/NZ)%NY - 1;
        k = q%NZ - 1;
    };

    // mechanics: the bed pressure on the free faces, inertia of the old time levels
    for(int c=0;c<3;++c)
    for(int q : own[c])
    {
        int i,j,k;
        ijk(q,i,j,k);
        int i2=i, j2=j, k2=k;
        double area;
        if(c==0) {++i2; area = DYN(j)*DZN(k);}
        else if(c==1) {++j2; area = DXN(i)*DZN(k);}
        else {++k2; area = DXN(i)*DYN(j);}

        double f = 0.0;
        if(type(i,j,k)==FREE)
        f += pb[id(i,j,k)]*area;
        if(type(i2,j2,k2)==FREE)
        f -= pb[id(i2,j2,k2)]*area;

        if(model==2)
        f -= face_mass(c,i,j,k)*(c1*Xn[c*N+q] + c2*Xnn[c*N+q]);

        bb[c*N+q] = f;
    }

    // storage: the old time levels, the bed pressure
    static const int nbx[6] = {-1,1,0,0,0,0};
    static const int nby[6] = {0,0,-1,1,0,0};
    static const int nbz[6] = {0,0,0,0,-1,1};

    for(int q : own[3])
    {
        int i,j,k;
        ijk(q,i,j,k);
        const double V = DXN(i)*DYN(j)*DZN(k);

        double g = V*(stor[q]*(a1*Xn[3*N+q] + a2*Xnn[3*N+q]) + a1*strain_vol(i,j,k,gn) + a2*strain_vol(i,j,k,gnn));

        for(int dir=0;dir<6;++dir)
        {
            if(!dim3 && (dir==2 || dir==3))
            continue;
            int nt = dir;
            const double T = flow_trans(i,j,k,nt);
            if(nt==FREE)
            g -= T*pb[id(i+nbx[dir],j+nby[dir],k+nbz[dir])];
        }
        bb[3*N+q] = g/a0;
    }
}

void soil_stress::apply(ghostcell *pgc, std::vector<double> &x, std::vector<double> &out)
{
    halo_all(pgc,x);
    const vget g{x.data(),-1,0};

    for(int c=0;c<4;++c)
    for(int q : own[c])
    {
        const int i = q/(NY*NZ) - 1;
        const int j = (q/NZ)%NY - 1;
        const int k = q%NZ - 1;
        out[c*N+q] = c<3 ? mech_row(c,i,j,k,g) : flow_row(i,j,k,g);
    }
}

void soil_stress::diagonal()
{
    for(int c=0;c<3;++c)
    for(int q : own[c])
    {
        const int i = q/(NY*NZ) - 1;
        const int j = (q/NZ)%NY - 1;
        const int k = q%NZ - 1;
        D[c*N+q] = mech_row(c,i,j,k,vget{nullptr,c,q});
    }
}

void soil_stress::factorize(ghostcell *pgc)
{
    // a restart: the factors of the run that wrote the checkpoint (its region, a0, c0)
    bool restored = false;
    if(fac==nullptr)
    {
        fac = new factor;
        if(ck_fac)
        {
            fac->ctype_f = ck_ctype;
            fac->a0f = ck_a0f;
            fac->c0f = ck_c0f;
            restored = true;
            ck_fac = false;
        }
    }
    factor &F = *fac;

    // S 220 0 in 3D: multigrid from 3000 soil cells (the factorisation: 4 s with 10^4, 4 min with 5 10^4 cells; from
    // 20000 on a strip less than 8 cells wide, which is as cheap to factorise as in 2D); in 2D
    // the whole soil on rank 0 on several ranks, unless it is too large for one Cholesky factorisation there
    // (decided once, with the soil of the first factorisation, the same in a restart)
    if(restored || F.ctype_f.empty())
    {
        const int limit = 1000000;
        multigrid = p->S220==0 && dim3 && soilcells>(std::min(p->gknox,p->gknoy)<8 ? 20000 : 3000);
        global_limited = p->S220==0 && !dim3 && p->mpi_size>1 && soilcells>limit;
        if(global_limited && p->mpirank==0)
        cout<<"soil: "<<soilcells<<" soil cells, more than "<<limit<<" for one factorisation on rank 0: the preconditioner per rank (S 220 2 forces the whole soil)"<<endl;
    }
    F.global = !multigrid && !global_limited && (p->S220==0 ? (p->mpi_size>1 ? 2 : 1) : p->S220)==2;

    // (the same decision on all ranks)
    int changed = F.ctype_f!=ctype ? 1 : 0;
    if(F.global || multigrid)
    MPI_Allreduce(MPI_IN_PLACE,&changed,1,MPI_INT,MPI_MAX,comm);
    const bool region = changed>0;
    const bool new_u = region || !F.ok_u || (model==2 && fabs(c0/F.c0f-1.0)>0.2);
    const bool new_p = region || !F.ok_p || fabs(a0/F.a0f-1.0)>0.2;

    if(!new_u && !new_p)
    return;

    // the factors of the checkpoint again: assembled with its a0, c0 where the run that wrote it kept them
    const double a0s = a0, c0s = c0;
    const bool same = restored && !region;
    if(same && !(model==2 && fabs(c0/F.c0f-1.0)>0.2))
    c0 = F.c0f;
    if(same && !(fabs(a0/F.a0f-1.0)>0.2))
    a0 = F.a0f;

    auto ijk = [&](int q, int &i, int &j, int &k)
    {
        i = q/(NY*NZ) - 1;
        j = (q/NZ)%NY - 1;
        k = q%NZ - 1;
    };

    if(region || F.lidx.empty())
    {
        F.lidx.assign(size_t(4)*N,-1);
        F.lu.clear();
        F.lp.clear();
        for(int c=0;c<3;++c)
        for(int q : own[c])
        {
            F.lidx[c*N+q] = int(F.lu.size());
            F.lu.push_back(c*N+q);
        }
        for(int q : own[3])
        {
            F.lidx[3*N+q] = int(F.lp.size());
            F.lp.push_back(3*N+q);
        }
        F.ctype_f = ctype;

        // the global numbers: the rank's unknowns in the order of lu, lp from its first number; the halo from
        // the neighbours (a serial periodic direction: the rank's own)
        if(F.global)
        {
            int n[2] = {int(F.lu.size()),int(F.lp.size())}, o[2] = {0,0}, t[2] = {0,0};
            MPI_Exscan(n,o,2,MPI_INT,MPI_SUM,comm);
            MPI_Allreduce(n,t,2,MPI_INT,MPI_SUM,comm);
            if(p->mpirank==0)
            o[0] = o[1] = 0;
            F.ou = o[0];
            F.op = o[1];
            F.nut = t[0];
            F.npt = t[1];

            F.gu.assign(size_t(3)*N,-1.0);
            F.gp.assign(N,-1.0);
            for(size_t r=0;r<F.lu.size();++r)
            F.gu[F.lu[r]] = double(F.ou + int(r));
            for(size_t r=0;r<F.lp.size();++r)
            F.gp[F.lp[r]-3*N] = double(F.op + int(r));
            for(int c=0;c<3;++c)
            if(c!=1 || dim3)
            halo(pgc,F.gu.data()+size_t(c)*N);
            halo(pgc,F.gp.data());

            F.cnt_u.assign(p->mpi_size,0);
            F.dsp_u.assign(p->mpi_size,0);
            F.cnt_p.assign(p->mpi_size,0);
            F.dsp_p.assign(p->mpi_size,0);
            MPI_Gather(&n[0],1,MPI_INT,F.cnt_u.data(),1,MPI_INT,0,comm);
            MPI_Gather(&F.ou,1,MPI_INT,F.dsp_u.data(),1,MPI_INT,0,comm);
            MPI_Gather(&n[1],1,MPI_INT,F.cnt_p.data(),1,MPI_INT,0,comm);
            MPI_Gather(&F.op,1,MPI_INT,F.dsp_p.data(),1,MPI_INT,0,comm);
        }
    }

    // a ghost of a serial periodic direction (periodic 1) is an unknown of the rank: its number
    auto local = [&](int c, int i, int j, int k) -> int
    {
        if(p->periodic1==1 && p->nb1==-2 && p->nb4==-2)
        {
            if(i<0) i += knox;
            if(i>=knox) i -= knox;
        }
        if(dim3 && p->periodic2==1 && p->nb3==-2 && p->nb2==-2)
        {
            if(j<0) j += knoy;
            if(j>=knoy) j -= knoy;
        }
        if(perz==1 && nbzm==-2 && nbzp==-2)
        {
            if(k<0) k += knoz;
            if(k>=knoz) k -= knoz;
        }
        if(i<0 || i>=knox || j<0 || j>=knoy || k<0 || k>=knoz)
        return -1;
        return F.lidx[c*N+id(i,j,k)];
    };

    // S 220 2: the global numbers (the halo included)
    auto number = [&](int c, int i, int j, int k) -> int
    {
        if(!F.global)
        return local(c,i,j,k);
        const int q = id(i,j,k);
        return int(c<3 ? F.gu[c*N+q] : F.gp[q]);
    };

    // rank 0: the matrix from the rows of all ranks (lower triangle), factorised
    auto gathered = [&](std::vector<Eigen::Triplet<double> > &trip, int nt, Eigen::SimplicialLLT<Eigen::SparseMatrix<double> > &llt) -> bool
    {
        const int m = int(trip.size());
        std::vector<int> ri(m), ci(m);
        std::vector<double> vv(m);
        for(int t=0;t<m;++t)
        {
            ri[t] = trip[t].row();
            ci[t] = trip[t].col();
            vv[t] = trip[t].value();
        }
        std::vector<int> cnt(p->mpi_size,0), dsp(p->mpi_size,0);
        MPI_Gather(&m,1,MPI_INT,cnt.data(),1,MPI_INT,0,comm);
        int tot = 0;
        for(int r=0;r<p->mpi_size;++r)
        {
            dsp[r] = tot;
            tot += cnt[r];
        }
        std::vector<int> RI(p->mpirank==0 ? tot : 0), CI(p->mpirank==0 ? tot : 0);
        std::vector<double> VV(p->mpirank==0 ? tot : 0);
        MPI_Gatherv(ri.data(),m,MPI_INT,RI.data(),cnt.data(),dsp.data(),MPI_INT,0,comm);
        MPI_Gatherv(ci.data(),m,MPI_INT,CI.data(),cnt.data(),dsp.data(),MPI_INT,0,comm);
        MPI_Gatherv(vv.data(),m,MPI_DOUBLE,VV.data(),cnt.data(),dsp.data(),MPI_DOUBLE,0,comm);
        int ok = 1;
        if(p->mpirank==0)
        {
            std::vector<Eigen::Triplet<double> > all;
            all.reserve(tot);
            for(int t=0;t<tot;++t)
            all.emplace_back(RI[t],CI[t],VV[t]);
            Eigen::SparseMatrix<double> M(nt,nt);
            M.setFromTriplets(all.begin(),all.end());
            llt.compute(M);
            ok = llt.info()==Eigen::Success ? 1 : 0;
        }
        MPI_Bcast(&ok,1,MPI_INT,0,comm);
        return ok==1;
    };

    const int nu = int(F.lu.size());
    const int np = int(F.lp.size());
    F.ru.resize(nu); F.zu.resize(nu);
    F.rp.resize(np); F.zp.resize(np);

    if(multigrid)
    multigrid_setup(new_u,new_p);

    if(new_u && !multigrid)
    {
        std::vector<Eigen::Triplet<double> > trip;
        trip.reserve(size_t(nu)*(dim3?40:12));
        const int jw = dim3 ? 1 : 0;

        for(int r=0;r<nu;++r)
        {
            const int c = F.lu[r]/N, q = F.lu[r]%N;
            const int R = F.global ? F.ou + r : r;
            int i,j,k;
            ijk(q,i,j,k);
            for(int cc=0;cc<3;++cc)
            for(int i2=i-1;i2<=i+1;++i2)
            for(int j2=j-jw;j2<=j+jw;++j2)
            for(int k2=k-1;k2<=k+1;++k2)
            {
                const int q2 = id(i2,j2,k2);
                const int col = number(cc,i2,j2,k2);
                if(col<0 || col<R)
                continue;
                const double val = mech_row(c,i,j,k,vget{nullptr,cc,q2});
                if(val!=0.0)
                trip.emplace_back(col,R,val);   // lower triangle
            }
        }
        if(F.global)
        F.ok_u = gathered(trip,F.nut,F.llt_u);
        else
        {
        Eigen::SparseMatrix<double> A(nu,nu);
        A.setFromTriplets(trip.begin(),trip.end());
        F.llt_u.compute(A);
        F.ok_u = F.llt_u.info()==Eigen::Success;
        }
        F.c0f = c0;
    }

    if(new_p && !multigrid)
    {
        static const int nbx[6] = {-1,1,0,0,0,0};
        static const int nby[6] = {0,0,-1,1,0,0};
        static const int nbz[6] = {0,0,0,0,-1,1};
        const double beta = 1.0/(Ev*C33);

        std::vector<Eigen::Triplet<double> > trip;
        trip.reserve(size_t(np)*4);
        for(int r=0;r<np;++r)
        {
            const int q = F.lp[r]%N;
            const int R = F.global ? F.op + r : r;
            int i,j,k;
            ijk(q,i,j,k);
            const double V = DXN(i)*DYN(j)*DZN(k);
            double d = V*(stor[q] + beta);
            for(int dir=0;dir<6;++dir)
            {
                if(!dim3 && (dir==2 || dir==3))
                continue;
                int nt = dir;
                const double T = flow_trans(i,j,k,nt,true)/a0;
                if(T==0.0)
                continue;
                d += T;
                if(nt==SOIL)
                {
                    const int col = number(3,i+nbx[dir],j+nby[dir],k+nbz[dir]);
                    if(col>R)
                    trip.emplace_back(col,R,-T);
                }
            }
            trip.emplace_back(R,R,d);
        }
        if(F.global)
        F.ok_p = gathered(trip,F.npt,F.llt_p);
        else
        {
        Eigen::SparseMatrix<double> Pm(np,np);
        Pm.setFromTriplets(trip.begin(),trip.end());
        F.llt_p.compute(Pm);
        F.ok_p = F.llt_p.info()==Eigen::Success;
        }
        F.a0f = a0;
    }

    // a factorisation that failed (not positive definite: a part of the region without support): the diagonal
    // instead for that block, with a warning; it is tried again in the next step
    int bad = ((new_u && !F.ok_u) || (new_p && !F.ok_p)) ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm);
    if(bad)
    {
        if(p->mpirank==0 && (nbadfac==0 || (nbadfac+1)%100==0))
        cout<<"soil: warning: the Cholesky factorisation of the preconditioner failed at t = "<<p->simtime
            <<" s, the diagonal instead ("<<nbadfac+1<<" times so far)"<<endl;
        ++nbadfac;
    }

    a0 = a0s;
    c0 = c0s;
}

// the rows of the two blocks for the multigrid preconditioner (the same matrices as for the factors)
void soil_stress::multigrid_setup(bool new_u, bool new_p)
{
    factor &F = *fac;

    soil_mg::grid gr;
    gr.n[0] = knox;
    gr.n[1] = knoy;
    gr.n[2] = knoz;
    const int nb[6] = {p->nb1,p->nb4,p->nb3,p->nb2,nbzm,nbzp};
    for(int d=0;d<6;++d)
    gr.nb[d] = nb[d];
    gr.per[0] = p->periodic1==1;
    gr.per[1] = p->periodic2==1;
    gr.per[2] = perz==1;
    gr.dim3 = dim3;
    gr.comm = comm;
    double hs[6] = {0.0,0.0,0.0,double(knox),double(knoy),double(knoz)};
    for(int i=0;i<knox;++i)
    hs[0] += DXN(i);
    for(int j=0;j<knoy;++j)
    hs[1] += DYN(j);
    for(int k=0;k<knoz;++k)
    hs[2] += DZN(k);
    MPI_Allreduce(MPI_IN_PLACE,hs,6,MPI_DOUBLE,MPI_SUM,comm);
    for(int d=0;d<3;++d)
    gr.h[d] = hs[d]/hs[3+d];

    const int e[3] = {NY*NZ,NZ,1};

    if(new_u)
    {
        // a face: itself, its six neighbours, the four faces of each other component next to it
        soil_mg::matrix A;
        A.row = F.lu;
        A.ptr.assign(1,0);
        for(int u : F.lu)
        {
            const int c = u/N, q = u%N;
            const int i = q/(NY*NZ) - 1, j = (q/NZ)%NY - 1, k = q%NZ - 1;
            auto put = [&](int cc, int q2)
            {
                if(int(kind[cc][q2])!=UNK)
                return;
                const double val = mech_row(c,i,j,k,vget{nullptr,cc,q2});
                if(val!=0.0 || (cc==c && q2==q))
                {
                    A.col.push_back(cc*N+q2);
                    A.val.push_back(val);
                }
            };
            put(c,q);
            for(int d=0;d<3;++d)
            if(d!=1 || dim3)
            {
                put(c,q-e[d]);
                put(c,q+e[d]);
            }
            for(int cc=0;cc<3;++cc)
            if(cc!=c && (cc!=1 || dim3))
            {
                put(cc,q);
                put(cc,q+e[c]);
                put(cc,q-e[cc]);
                put(cc,q+e[c]-e[cc]);
            }
            A.ptr.push_back(int(A.col.size()));
            A.mass.push_back(model==2 ? c0*face_mass(c,i,j,k) : 0.0);
        }
        F.mgu.reset(new soil_mg(gr,3));
        F.ok_u = F.mgu->setup(std::move(A));
        F.c0f = c0;
    }

    if(new_p)
    {
        soil_mg::matrix A;
        A.ptr.assign(1,0);
        for(int u : F.lp)
        {
            const int q = u%N;
            const int i = q/(NY*NZ) - 1, j = (q/NZ)%NY - 1, k = q%NZ - 1;
            const double m = DXN(i)*DYN(j)*DZN(k)*(stor[q] + 1.0/(Ev*C33));
            const size_t dg = A.col.size();
            A.row.push_back(q);
            A.col.push_back(q);
            A.val.push_back(m);
            for(int dir=0;dir<6;++dir)
            {
                if(!dim3 && (dir==2 || dir==3))
                continue;
                int nt = dir;
                const double T = flow_trans(i,j,k,nt,true)/a0;
                if(T==0.0)
                continue;
                A.val[dg] += T;
                if(nt==SOIL)
                {
                    A.col.push_back(q + (dir%2==0 ? -e[dir/2] : e[dir/2]));
                    A.val.push_back(-T);
                }
            }
            A.ptr.push_back(int(A.col.size()));
            A.mass.push_back(m);
        }
        F.mgp.reset(new soil_mg(gr,1));
        F.ok_p = F.mgp->setup(std::move(A));
        F.a0f = a0;
    }

    if((new_u && F.ok_u) && nsolve==0 && p->mpirank==0)
    cout<<"soil: "<<soilcells<<" soil cells, multigrid preconditioner with "<<F.mgu->levels()<<" levels (displacements), "
        <<F.mgp->levels()<<" (pore pressure)"<<endl;
}

void soil_stress::precon(const std::vector<double> &x, std::vector<double> &out) const
{
    const factor &F = *fac;

    if(multigrid)
    {
        if(F.ok_u)
        F.mgu->cycle(x.data(),out.data());
        else
        for(int c=0;c<3;++c)
        for(int q : own[c])
        out[c*N+q] = x[c*N+q]/D[c*N+q];

        if(F.ok_p)
        F.mgp->cycle(x.data()+size_t(3)*N,out.data()+size_t(3)*N);
        else
        for(int q : own[3])
        out[3*N+q] = x[3*N+q]/D[3*N+q];
        return;
    }

    // S 220 2: the pieces of the ranks to rank 0, the solve there, back
    auto whole = [&](const std::vector<int> &lst, int nt, const std::vector<int> &cnt, const std::vector<int> &dsp,
                     Eigen::VectorXd &rl, Eigen::VectorXd &zl, Eigen::VectorXd &fv, Eigen::VectorXd &gz,
                     const Eigen::SimplicialLLT<Eigen::SparseMatrix<double> > &llt)
    {
        const int n = int(lst.size());
        for(int r=0;r<n;++r)
        rl[r] = x[lst[r]];
        if(p->mpirank==0)
        fv.resize(nt);
        MPI_Gatherv(rl.data(),n,MPI_DOUBLE,p->mpirank==0 ? fv.data() : nullptr,cnt.data(),dsp.data(),MPI_DOUBLE,0,comm);
        if(p->mpirank==0)
        gz = llt.solve(fv);
        MPI_Scatterv(p->mpirank==0 ? gz.data() : nullptr,cnt.data(),dsp.data(),MPI_DOUBLE,zl.data(),n,MPI_DOUBLE,0,comm);
        for(int r=0;r<n;++r)
        out[lst[r]] = zl[r];
    };

    if(F.global)
    {
        factor &G = *fac;
        if(F.ok_u)
        whole(F.lu,F.nut,F.cnt_u,F.dsp_u,G.ru,G.zu,G.fu,G.gzu,F.llt_u);
        else
        for(int c=0;c<3;++c)
        for(int q : own[c])
        out[c*N+q] = x[c*N+q]/D[c*N+q];

        if(F.ok_p)
        whole(F.lp,F.npt,F.cnt_p,F.dsp_p,G.rp,G.zp,G.fp,G.gzp,F.llt_p);
        else
        for(int q : own[3])
        out[3*N+q] = x[3*N+q]/D[3*N+q];
        return;
    }

    if(F.ok_u)
    {
        factor &G = *fac;
        for(size_t r=0;r<F.lu.size();++r)
        G.ru[r] = x[F.lu[r]];
        G.zu = F.llt_u.solve(G.ru);
        for(size_t r=0;r<F.lu.size();++r)
        out[F.lu[r]] = G.zu[r];
    }
    else
    for(int c=0;c<3;++c)
    for(int q : own[c])
    out[c*N+q] = x[c*N+q]/D[c*N+q];

    if(F.ok_p)
    {
        factor &G = *fac;
        for(size_t r=0;r<F.lp.size();++r)
        G.rp[r] = x[F.lp[r]];
        G.zp = F.llt_p.solve(G.rp);
        for(size_t r=0;r<F.lp.size();++r)
        out[F.lp[r]] = G.zp[r];
    }
    else
    for(int q : own[3])
    out[3*N+q] = x[3*N+q]/D[3*N+q];
}

double soil_stress::dot(ghostcell *pgc, const std::vector<double> &x, const std::vector<double> &z) const
{
    double s = 0.0;
    for(int c=0;c<4;++c)
    for(int q : own[c])
    s += x[c*N+q]*z[c*N+q];
    return pgc->globalsum(s);
}

// the coupled system with MINRES (Paige and Saunders), block-diagonal SPD preconditioner
void soil_stress::solve(lexer *p, ghostcell *pgc)
{
    iter = 0;
    resid = 0.0;
    if(soilcells==0)
    return;

    const size_t n4 = size_t(4)*N;
    for(auto *vec : {&b,&r1,&r2,&y,&v,&w,&w1,&w2})
    vec->assign(n4,0.0);

    // preconditioner: diag(A + c0 rho M) and diag(S + T/a0) + diag(B D_A^-1 B^T)
    diagonal();
    for(int c=0;c<3;++c)
    if(c!=1 || dim3)
    halo(pgc,D.data()+size_t(c)*N);

    for(int q : own[3])
    {
        const int i = q/(NY*NZ) - 1;
        const int j = (q/NZ)%NY - 1;
        const int k = q%NZ - 1;
        double d = -flow_row(i,j,k,vget{nullptr,3,q});

        auto add = [&](int c, int ii, int jj, int kk, double area)
        {
            const int qq = id(ii,jj,kk);
            if(int(kind[c][qq])==UNK)
            d += area*area/D[c*N+qq];
        };
        add(0,i,j,k,DYN(j)*DZN(k));
        add(0,i-1,j,k,DYN(j)*DZN(k));
        add(2,i,j,k,DXN(i)*DYN(j));
        add(2,i,j,k-1,DXN(i)*DYN(j));
        if(dim3)
        {
        add(1,i,j,k,DXN(i)*DZN(k));
        add(1,i,j-1,k,DXN(i)*DZN(k));
        }
        D[3*N+q] = d;
    }

    factorize(pgc);

    rhs(b);

    auto axpy = [&](std::vector<double> &out, double s, const std::vector<double> &x)
    {
        for(int c=0;c<4;++c)
        for(int q : own[c])
        out[c*N+q] += s*x[c*N+q];
    };

    // r1 = b - A x, y = M^-1 r1
    apply(pgc,X,y);
    for(int c=0;c<4;++c)
    for(int q : own[c])
    r1[c*N+q] = b[c*N+q] - y[c*N+q];

    precon(b,y);
    const double bnorm = sqrt(max(dot(pgc,b,y),0.0));

    precon(r1,y);
    double beta1 = sqrt(max(dot(pgc,r1,y),0.0));

    const double tol = p->S214_tol;
    const int maxit = p->S214_n;

    if(bnorm<1.0e-300)
    {
        for(int c=0;c<4;++c)
        for(int q : own[c])
        X[c*N+q] = 0.0;
        halo_all(pgc,X);
        return;
    }

    resid = beta1/bnorm;
    if(beta1<=tol*bnorm)
    {
        halo_all(pgc,X);
        return;
    }

    double oldb=0.0, beta=beta1, dbar=0.0, epsln=0.0, phibar=beta1, cs=-1.0, sn=0.0;
    r2 = r1;

    for(int itn=1; itn<=maxit; ++itn)
    {
        const double s = 1.0/beta;
        for(int c=0;c<4;++c)
        for(int q : own[c])
        v[c*N+q] = s*y[c*N+q];

        apply(pgc,v,y);

        if(itn>=2)
        axpy(y,-beta/oldb,r1);

        const double alfa = dot(pgc,v,y);
        axpy(y,-alfa/beta,r2);

        r1.swap(r2);
        for(int c=0;c<4;++c)
        for(int q : own[c])
        r2[c*N+q] = y[c*N+q];

        precon(r2,y);
        oldb = beta;
        beta = sqrt(max(dot(pgc,r2,y),0.0));

        const double oldeps = epsln;
        const double delta = cs*dbar + sn*alfa;
        const double gbar = sn*dbar - cs*alfa;
        epsln = sn*beta;
        dbar = -cs*beta;

        const double gamma = max(sqrt(gbar*gbar + beta*beta),1.0e-300);
        cs = gbar/gamma;
        sn = beta/gamma;
        const double phi = cs*phibar;
        phibar = sn*phibar;

        w1.swap(w2);
        w2.swap(w);
        for(int c=0;c<4;++c)
        for(int q : own[c])
        {
            const int n = c*N+q;
            w[n] = (v[n] - oldeps*w1[n] - delta*w2[n])/gamma;
            X[n] += phi*w[n];
        }

        iter = itn;
        resid = phibar/bnorm;

        if(phibar<=tol*bnorm || beta<1.0e-300)
        break;
    }

    iter_max = max(iter_max,iter);
    halo_all(pgc,X);
}
