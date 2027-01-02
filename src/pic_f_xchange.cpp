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

#include"pic_f.h"
#include"lexer.h"
#include"ghostcell.h"
#include<mpi.h>
#include<cstring>
#include<cstdlib>
#include<iostream>

// Periodic sides (DIVEMesh C 21, C 22): no walls there (the domain of pic_f goes to infinity in that direction, so nothing
// is reflected and there are no mirror images), a particle that leaves comes in again on the other side (xchange), and
// the kernels take the particles beyond the side from there (halo). Before, they were taken as walls without a word
void pic_f::periodic_ini(lexer *p, ghostcell *pgc)
{
    const int on[3] = {p->periodic1,p->j_dir==1 ? p->periodic2 : 0,p->periodic3};
    const int nb[3] = {p->nb1,p->nb3,p->nb5};
    double *lo[3] = {&xglo_s,&yglo_s,&zglo_s}, *hi[3] = {&xglo_e,&yglo_e,&zglo_e};

    for(int d=0; d<3; ++d)
    {
        per[d] = on[d]>0;
        perself[d] = per[d] && nb[d]==-2;
        per_s[d] = *lo[d];
        per_e[d] = *hi[d];

        if(per[d])
        {
        *lo[d] = -1.0e20;
        *hi[d] = 1.0e20;
        }
    }

    const char *why = nullptr;

    if(per[2])
    why = "no periodic sides in z (C 23)";
    else if((per[0] && p->gknox<4) || (per[1] && p->gknoy<4))
    why = "at least 4 cells between two periodic sides";
    else if(per[0] && (p->B90>0 || p->B60>0))
    why = "no waves or inflow with periodic sides in x (C 21)";

    if(why!=nullptr)
    {
        if(p->mpirank==0)
        std::cout<<std::endl<<"!!! PIC (F 81) needs "<<why<<" !!!"<<std::endl<<std::endl;

        pgc->final(true);
        exit(1);
    }
}

void pic_f::across(pic_data &q, int d, double L) const
{
    if(d==0)
    q.x += L;
    if(d==1)
    q.y += L;
    if(d==2)
    q.z += L;
    q.xn[d] += L;
}

// Particles outside the subdomain go to the face neighbour on that side: x first, then y,
// then z. A particle that crossed an edge or a corner reaches the x-neighbour first and is
// passed on in the next pass; the passes stop when no particle moved on any rank.
// direction d: 0 -x (nb1), 1 +x (nb4), 2 -y (nb3), 3 +y (nb2), 4 -z (nb5), 5 +z (nb6);
// a rank receives from direction d what its neighbour there sent towards it (opp[d]).

void pic_f::xchange(lexer *p, ghostcell *pgc)
{
    const int nb[6] = {p->nb1, p->nb4, p->nb3, p->nb2, p->nb5, p->nb6};
    const int opp[6] = {1,0,3,2,5,4};
    const int tagbase = 8100;

    sent = 0;

    // periodic sides of a direction with one rank: in again on the other side
    for(int d=0; d<3; ++d)
    if(per[d] && nb[2*d]==-2)
    for(auto &q : P)
    {
        const double c = d==0 ? q.x : (d==1 ? q.y : q.z);
        const double L = per_e[d]-per_s[d];

        if(c<per_s[d])
        across(q,d,L);
        else
        if(c>=per_e[d])
        across(q,d,-L);
    }

    // one rank: all are here
    if(p->M10==1)
    return;

    dev_host();

    for(int pass=0; pass<8; ++pass)
    {
        std::vector<double> sendbuf[6], recvbuf[6];
        int sendnum[6]={0,0,0,0,0,0}, recvnum[6]={0,0,0,0,0,0};

        size_t n=0;
        while(n<P.size())
        {
            pic_data &q = P[n];
            int d=-1;

            if(q.x<xloc_s && nb[0]!=-2)
            d=0;
            else if(q.x>=xloc_e && nb[1]!=-2)
            d=1;
            else if(p->j_dir==1 && q.y<yloc_s && nb[2]!=-2)
            d=2;
            else if(p->j_dir==1 && q.y>=yloc_e && nb[3]!=-2)
            d=3;
            else if(q.z<zloc_s && nb[4]!=-2)
            d=4;
            else if(q.z>=zloc_e && nb[5]!=-2)
            d=5;

            if(d>=0)
            {
                // to the neighbour across a periodic side: its coordinates there
                const int a = d/2;
                const double lo = a==0 ? xloc_s : (a==1 ? yloc_s : zloc_s), hi = a==0 ? xloc_e : (a==1 ? yloc_e : zloc_e);

                if(per[a] && d%2==0 && lo<=per_s[a])
                across(q,a,per_e[a]-per_s[a]);
                if(per[a] && d%2==1 && hi>=per_e[a])
                across(q,a,per_s[a]-per_e[a]);

                const double *v = reinterpret_cast<const double*>(&q);
                sendbuf[d].insert(sendbuf[d].end(),v,v+NF);
                ++sendnum[d];

                P[n] = P.back();
                P.pop_back();
                continue;
            }

            ++n;
        }

        int moved = sendnum[0]+sendnum[1]+sendnum[2]+sendnum[3]+sendnum[4]+sendnum[5];
        sent += moved;
        moved = pgc->globalisum(moved);

        if(moved==0)
        break;

        MPI_Request req[12];
        int nreq=0;

        for(int d=0; d<6; ++d)
        if(nb[d]!=-2)
        {
        MPI_Isend(&sendnum[d],1,MPI_INT,nb[d],tagbase+d,pgc->mpi_comm,&req[nreq++]);
        MPI_Irecv(&recvnum[d],1,MPI_INT,nb[d],tagbase+opp[d],pgc->mpi_comm,&req[nreq++]);
        }
        MPI_Waitall(nreq,req,MPI_STATUSES_IGNORE);

        nreq=0;
        for(int d=0; d<6; ++d)
        if(nb[d]!=-2)
        {
        recvbuf[d].resize(size_t(recvnum[d])*NF+1);
        sendbuf[d].resize(size_t(sendnum[d])*NF+1);
        MPI_Isend(sendbuf[d].data(),sendnum[d]*NF,MPI_DOUBLE,nb[d],tagbase+10+d,pgc->mpi_comm,&req[nreq++]);
        MPI_Irecv(recvbuf[d].data(),recvnum[d]*NF,MPI_DOUBLE,nb[d],tagbase+10+opp[d],pgc->mpi_comm,&req[nreq++]);
        }
        MPI_Waitall(nreq,req,MPI_STATUSES_IGNORE);

        for(int d=0; d<6; ++d)
        for(int m=0; m<recvnum[d]; ++m)
        {
            pic_data q;
            std::memcpy(&q,&recvbuf[d][size_t(m)*NF],sizeof(pic_data));
            P.push_back(q);
        }
    }

    sent = (long long)pgc->globalsum(double(sent));
    sent_total += sent;
}

// The positions of the neighbours' particles within 3 cells of the subdomain boundary (the
// kernel of the free surface, pic_f_phi.cpp; the velocities to the grid, pic_f_flip.cpp): x first,
// then y with what came from x, then z with all, so those of the edge and corner neighbours arrive
// too. H: x y z and the volume of each, with vel also u v w and the gradients of APIC.
void pic_f::halo(lexer *p, ghostcell *pgc, std::vector<double> &H, bool vel)
{
    // the mesh refinement: collected from all grids before (pic_f_amr::ghosts)
    if(amr)
    {
    H = gh;
    return;
    }

    const int band = 3;
    const int st = vel ? NH+12 : NH;
    H.clear();

    for(int dir=0; dir<3; ++dir)
    {
        if(dir==1 && p->j_dir==0)
        continue;

        const double *N = dir==0 ? p->XN : (dir==1 ? p->YN : p->ZN);
        const int nc = dir==0 ? p->knox : (dir==1 ? p->knoy : p->knoz);
        const int nblo = dir==0 ? p->nb1 : (dir==1 ? p->nb3 : p->nb5);
        const int nbhi = dir==0 ? p->nb4 : (dir==1 ? p->nb2 : p->nb6);

        // no neighbour, nothing to give
        if(nblo==-2 && nbhi==-2 && !per[dir])
        continue;

        std::vector<double> lo, hi, recv;

        // across a periodic side: the coordinates on the other side
        const bool pd = per[dir];
        const bool self = pd && nblo==-2;       // one rank in this direction: its own particles
        const double L = pd ? per_e[dir]-per_s[dir] : 0.0;
        const double slo = pd && N[marge]<=per_s[dir] ? L : 0.0;
        const double shi = pd && N[nc+marge]>=per_e[dir] ? -L : 0.0;

        const double cb = N[band+marge], ce = N[nc-band+marge];

        auto pick = [&](const double *r)
        {
            const double c = r[dir==0 ? 0 : (dir==1 ? 1 : 2)];

            // cell(c) < band, cell(c) >= nc-band
            if(c<cb && (nblo!=-2 || self))
            {
            lo.insert(lo.end(),r,r+st);
            lo[lo.size()-st+dir] += slo;
            }

            if(c>=ce && (nbhi!=-2 || self))
            {
            hi.insert(hi.end(),r,r+st);
            hi[hi.size()-st+dir] += shi;
            }
        };

        dev_pull();

        for(const auto &q : P)
        {
        const double r[NH+12] = {q.x,q.y,q.z,q.vol,q.u,q.v,q.w,q.b[0],q.b[1],q.b[2],q.b[3],q.b[4],q.b[5],q.b[6],q.b[7],q.b[8]};
        pick(r);
        }

        const size_t nh = H.size();
        for(size_t m=0; m+st<=nh; m+=st)
        pick(&H[m]);

        if(self)
        {
        H.insert(H.end(),lo.begin(),lo.end());
        H.insert(H.end(),hi.begin(),hi.end());
        continue;
        }

        sendrecv(pgc,nblo,nbhi,lo,hi,recv,8200+10*dir);

        H.insert(H.end(),recv.begin(),recv.end());
    }
}

// lo to the neighbour below (nblo), hi to the one above (nbhi); recv: what both sent here
void pic_f::sendrecv(ghostcell *pgc, int nblo, int nbhi, std::vector<double> &lo, std::vector<double> &hi,
                     std::vector<double> &recv, int tag)
{
    int nlo = int(lo.size()), nhi = int(hi.size());
    int rlo = 0, rhi = 0;
    MPI_Request req[8];
    int nreq = 0;

    // counts: down (to nblo) with tag, up (to nbhi) with tag+1
    if(nblo!=-2)
    {
    MPI_Isend(&nlo,1,MPI_INT,nblo,tag,pgc->mpi_comm,&req[nreq++]);
    MPI_Irecv(&rlo,1,MPI_INT,nblo,tag+1,pgc->mpi_comm,&req[nreq++]);
    }
    if(nbhi!=-2)
    {
    MPI_Isend(&nhi,1,MPI_INT,nbhi,tag+1,pgc->mpi_comm,&req[nreq++]);
    MPI_Irecv(&rhi,1,MPI_INT,nbhi,tag,pgc->mpi_comm,&req[nreq++]);
    }
    MPI_Waitall(nreq,req,MPI_STATUSES_IGNORE);

    std::vector<double> blo(size_t(rlo)+1), bhi(size_t(rhi)+1);
    lo.push_back(0.0);
    hi.push_back(0.0);
    nreq = 0;

    if(nblo!=-2)
    {
    MPI_Isend(lo.data(),nlo,MPI_DOUBLE,nblo,tag+2,pgc->mpi_comm,&req[nreq++]);
    MPI_Irecv(blo.data(),rlo,MPI_DOUBLE,nblo,tag+3,pgc->mpi_comm,&req[nreq++]);
    }
    if(nbhi!=-2)
    {
    MPI_Isend(hi.data(),nhi,MPI_DOUBLE,nbhi,tag+3,pgc->mpi_comm,&req[nreq++]);
    MPI_Irecv(bhi.data(),rhi,MPI_DOUBLE,nbhi,tag+2,pgc->mpi_comm,&req[nreq++]);
    }
    MPI_Waitall(nreq,req,MPI_STATUSES_IGNORE);

    recv.assign(blo.begin(),blo.begin()+rlo);
    recv.insert(recv.end(),bhi.begin(),bhi.begin()+rhi);
}

// 3D: the particles in the order of the cells, every 20 steps. The sums over the particles go through the fields of the
// grid; after some thousand steps the particles of a cell lie anywhere in P (a particle that goes is replaced by the
// last one), and every access takes another line of the memory
void pic_f::order(lexer *p)
{
    pic_lap lap(pic_lap::ORDER);

    if(p->j_dir==0 || p->count%20!=0 || number()==0)
    return;

    // on the device (N 60) they are in order
    if(pd!=nullptr && !dev_held())
    return;

    dev_host();

    const int n = p->knox*p->knoy*p->knoz;
    std::vector<int> first(size_t(n)+1,0), at(P.size());

    each([&](size_t s, size_t e)
    {
    for(size_t m=s; m<e; ++m)
    {
        const int ci = std::min(std::max(cell(p->XN,p->knox,P[m].x),0),p->knox-1);
        const int cj = std::min(std::max(cell(p->YN,p->knoy,P[m].y),0),p->knoy-1);
        const int ck = std::min(std::max(cell(p->ZN,p->knoz,P[m].z),0),p->knoz-1);
        at[m] = lid(p,ci,cj,ck);
    }
    });

    for(int l : at)
    ++first[l+1];

    for(int l=0; l<n; ++l)
    first[l+1] += first[l];

    std::vector<pic_data> Q(P.size());
    for(int &l : at)
    l = first[l]++;

    each([&](size_t s, size_t e)
    {
    for(size_t m=s; m<e; ++m)
    Q[at[m]] = P[m];
    });

    P.swap(Q);
}
