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

#include"wall_cut.h"
#include"lexer.h"
#include"fdm.h"
#include"increment.h"
#include"solid_closed.h"
#include"solid_aperture.h"
#include"wall_speed.h"
#include<map>
#include<math.h>
#include<algorithm>

bool wall_cut_active(lexer *p, fdm *a)
{
    return p->D1==2 && (p->solidread>0 || p->topoforcing>0) && a->apx.V!=nullptr && a->ap_done;
}

void wall_cut_list(lexer *p, fdm *a, int c, std::vector<cut_wall> &L)
{
    L.clear();

    const int m = increment::marge;
    const bool jd = p->j_dir==1;
    const int kn[3] = {p->knox,p->knoy,p->knoz};
    field *const ap[3] = {&a->apx,&a->apy,&a->apz};
    double *const DN[3] = {p->DXN,p->DYN,p->DZN};
    double *const DP[3] = {p->DXP,p->DYP,p->DZP};
    int *const flag = c==0 ? p->flag1 : (c==1 ? p->flag2 : p->flag3);

    struct part { cut_wall w; double S[3]; };
    std::vector<part> R;
    std::map<long long,std::vector<size_t>> at;

    // the faces of this grid, and one layer around them within the domain (they hand a part on to a face of this grid)
    const int org[3] = {p->origin_i,p->origin_j,p->origin_k}, gkn[3] = {p->gknox,p->gknoy,p->gknoz};
    const int per[3] = {p->periodic1,p->periodic2,p->periodic3};
    int lo[3], hi[3];
    for(int d=0; d<3; ++d)
    {
        lo[d] = (org[d]>0 || per[d]==1) ? -1 : 0;
        hi[d] = (org[d]+kn[d]<gkn[d] || per[d]==1) ? kn[d] : kn[d]-1;
    }
    if(!jd)
    lo[1] = hi[1] = 0;

    int I[3];
    for(I[0]=lo[0]-1; I[0]<=hi[0]+1; ++I[0])
    for(I[1]=lo[1]-(jd ? 1 : 0); I[1]<=hi[1]+(jd ? 1 : 0); ++I[1])
    for(I[2]=lo[2]-1; I[2]<=hi[2]+1; ++I[2])
    {
        double f[3][2], D[3], S[3] = {0.0,0.0,0.0};
        bool any = false;

        for(int d=0; d<3; ++d)
        {
            D[d] = DN[d][I[d]+m];
            f[d][0] = f[d][1] = 1.0;
            if(d==1 && !jd)
            continue;
            f[d][1] = (*ap[d])(I[0],I[1],I[2]);
            f[d][0] = (*ap[d])(I[0]-(d==0),I[1]-(d==1),I[2]-(d==2));
            any = any || f[d][0]<1.0 || f[d][1]<1.0;
        }

        if(!any || solid_cell_closed(p,a,I[0],I[1],I[2]))
        continue;

        // the walls of the cell: one plane, or those on the faces of the grid one by one (an inner corner, a gap of one cell)
        struct wall { double n[3], A; bool plane; };
        wall W[6];
        int nw = 0, nd = 0;
        bool faces = true;

        for(int d=0; d<3; ++d)
        {
            const double ar = D[0]*D[1]*D[2]/D[d];
            S[d] = (f[d][1]-f[d][0])*ar;
            nd += (S[d]!=0.0);
            for(int s=0; s<2; ++s)
            faces = faces && (f[d][s]==0.0 || f[d][s]==1.0);
        }

        // closed and open faces only: on the grid, or a wall through the corners of the cell (its centre on the wall)
        if(faces && nd>1)
        {
            double dc = 1.0e20;
            if(p->solidread>0) dc = std::min(dc,a->solid(I[0],I[1],I[2]));
            if(p->topoforcing>0) dc = std::min(dc,a->topo(I[0],I[1],I[2]));
            faces = dc>0.4*std::min(D[0],std::min(jd ? D[1] : D[0],D[2]));
        }

        if(faces)
        {
            for(int d=0; d<3; ++d)
            for(int s=0; s<2; ++s)
            if(f[d][s]==0.0)
            {
                wall &w = W[nw++];
                w.n[0] = w.n[1] = w.n[2] = 0.0;
                w.n[d] = s==0 ? 1.0 : -1.0;
                w.A = D[0]*D[1]*D[2]/D[d];
                w.plane = true;
            }
        }
        else
        {
            const double A = sqrt(S[0]*S[0]+S[1]*S[1]+S[2]*S[2]);
            if(A<=1.0e-12*D[0]*D[2])
            continue;
            wall &w = W[nw++];
            for(int d=0; d<3; ++d)
            w.n[d] = S[d]/A;
            w.A = A;
            // across one direction, the wall within the cell: still along the grid
            w.plane = nd==1;
        }

        const double Vc = D[0]*D[1]*D[2];

        for(int s=0; s<2; ++s)
        {
            int F[3] = {I[0],I[1],I[2]};
            F[c] -= 1-s;

            bool in = f[c][s]>0.0;
            for(int d=0; d<3; ++d)
            in = in && F[d]>=lo[d] && F[d]<=hi[d];
            if(!in)
            continue;

            for(int q=0; q<nw; ++q)
            {
                const wall &w = W[q];

                // a wall across the component has no stress along it
                if(fabs(w.n[c])>1.0-1.0e-9)
                continue;

                int d = 0;
                for(int e=1; e<3; ++e)
                if(fabs(w.n[e])>fabs(w.n[d]))
                d = e;

                part r;
                r.w.i = F[0]; r.w.j = F[1]; r.w.k = F[2];
                r.w.cs = d==0 ? (w.n[0]>0.0 ? 1 : 4) : (d==1 ? (w.n[1]>0.0 ? 3 : 2) : (w.n[2]>0.0 ? 5 : 6));
                r.w.plane = w.plane;

                const double V = DP[c][F[c]+m]*Vc/D[c];
                const double part_f = (!w.plane && f[c][1-s]==0.0) ? 1.0 : 0.5;
                for(int e=0; e<3; ++e)
                r.S[e] = part_f*w.A*w.n[e]/V;

                // the walls of the two cells at a face: one
                const long long key = (((long long)(F[0]-p->imin)*p->jmax + F[1]-p->jmin)*p->kmax + F[2]-p->kmin)*8 + (w.plane ? r.w.cs : 0);
                std::vector<size_t> &v = at[key];
                if(v.empty())
                {
                    v.push_back(R.size());
                    R.push_back(r);
                }
                else
                {
                    part &o = R[v[0]];
                    for(int e=0; e<3; ++e)
                    o.S[e] += r.S[e];
                }
            }
        }
    }

    for(part &r : R)
    {
        const double A = sqrt(r.S[0]*r.S[0]+r.S[1]*r.S[1]+r.S[2]*r.S[2]);
        if(A<=0.0)
        continue;
        const int F[3] = {r.w.i,r.w.j,r.w.k};
        double z = 0.0;
        int d = 0;
        for(int e=0; e<3; ++e)
        {
            r.w.n[e] = r.S[e]/A;
            z += r.w.n[e]*r.w.n[e]*DN[e][F[e]+m];
            if(fabs(r.S[e])>fabs(r.S[d])) d = e;
        }
        if(!r.w.plane)
        r.w.cs = d==0 ? (r.S[0]>0.0 ? 1 : 4) : (d==1 ? (r.S[1]>0.0 ? 3 : 2) : (r.S[2]>0.0 ? 5 : 6));

        // the next face away from the wall, across the component
        const double op = (*ap[c])(F[0],F[1],F[2]);
        int t = c==0 ? 2 : 0;
        for(int e=0; e<3; ++e)
        if(e!=c && fabs(r.w.n[e])>fabs(r.w.n[t]))
        t = e;
        int G[3] = {F[0],F[1],F[2]};
        G[t] += r.w.n[t]>0.0 ? 1 : -1;

        auto grid = [&](const int *K)
        {
            for(int e=0; e<3; ++e)
            if(K[e]<0 || K[e]>=kn[e])
            return false;
            return flag[(K[0]-p->imin)*p->jmax*p->kmax + (K[1]-p->jmin)*p->kmax + K[2]-p->kmin]>0;
        };

        bool next = op<1.0 && fabs(r.w.n[t])>0.0 && (*ap[c])(G[0],G[1],G[2])>0.0;
        for(int e=0; e<3; ++e)
        next = next && G[e]>=lo[e]-(e==1 && !jd ? 0 : 1) && G[e]<=hi[e]+(e==1 && !jd ? 0 : 1);

        const bool g0 = grid(F), g1 = next && grid(G);
        if(!g0 && !g1)
        continue;

        r.w.o = next ? op : 1.0;
        r.w.di = next ? G[0]-F[0] : 0;
        r.w.dj = next ? G[1]-F[1] : 0;
        r.w.dk = next ? G[2]-F[2] : 0;
        r.w.w0 = g0 ? A : 0.0;
        r.w.w1 = g1 ? A*(1.0-r.w.o) : 0.0;

        // the height of the blended velocity: o at o/2 and 1-o at o+1/2 of a cell
        r.w.z = z*(0.5+r.w.o-r.w.o*r.w.o);
        L.push_back(r.w);
    }
}

double wall_cut_square(lexer *p, fdm *a, const cut_wall &w, int c, field &b, field *const *vel)
{
    const bool jd = p->j_dir==1;

    // the open part of the face and the next one, w.o and 1-w.o of the stress
    if(w.plane)
    {
        const int d = wall_other(c,w.cs);
        const bool two = d!=1 || jd;
        double ur = b(w.i,w.j,w.k);
        double ut = two ? wall_mean(*vel[d],c,d,w.i,w.j,w.k) : 0.0;

        if(w.o<1.0)
        {
            ur = w.o*ur + (1.0-w.o)*b(w.i+w.di,w.j+w.dj,w.k+w.dk);
            if(two)
            ut = w.o*ut + (1.0-w.o)*wall_mean(*vel[d],c,d,w.i+w.di,w.j+w.dj,w.k+w.dk);
        }

        return wall_square(ur,ut);
    }

    field *const ap[3] = {&a->apx,&a->apy,&a->apz};
    double U[3] = {0.0,0.0,0.0};
    const int ci=(c==0), cj=(c==1), ck=(c==2);

    for(int m=0; m<2; ++m)
    {
        const double part = m==0 ? w.o : 1.0-w.o;
        if(part<=0.0)
        continue;
        const int i0 = w.i+m*w.di, j0 = w.j+m*w.dj, k0 = w.k+m*w.dk;

        U[c] += part*b(i0,j0,k0);

        // the other components: the mean over the open faces around the point
        for(int d=0; d<3; ++d)
        if(d!=c && (d!=1 || jd))
        {
            const int di=(d==0), dj=(d==1), dk=(d==2);
            double s = 0.0, o = 0.0;
            for(int e=0; e<2; ++e)
            for(int h=0; h<2; ++h)
            {
                const int i = i0+e*ci-h*di, j = j0+e*cj-h*dj, k = k0+e*ck-h*dk;
                const double A = (*ap[d])(i,j,k);
                s += A*(*vel[d])(i,j,k);
                o += A;
            }
            U[d] += o>0.0 ? part*s/o : 0.0;
        }
    }

    const double un = U[0]*w.n[0]+U[1]*w.n[1]+U[2]*w.n[2];
    double q = 0.0;
    for(int d=0; d<3; ++d)
    {
        U[d] -= un*w.n[d];
        q += U[d]*U[d];
    }
    return sqrt(q)*U[c];
}
