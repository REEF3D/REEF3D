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


#include"reefmg_composite.h"
#include"reefmg_device_kernels.h"
#include<algorithm>
#include<cmath>
#include<cstring>
#include<cstdio>
#include<unistd.h>

namespace
{
    const int GR = 2;        // the ring around the box of a level in owner and ghost
    const int GAP = 2;       // packed patches: free columns between them
    const int ALIGN = 16;    // ... and their places: multiples of it, so that log2 of it levels keep them apart
    const double FILL = 0.35;
}

reefmg_composite::reefmg_composite() : core(nullptr), comm(MPI_COMM_NULL), rank(0), nz(0), win(MPI_WIN_NULL), tdev(0.0)
{
}

reefmg_composite::~reefmg_composite()
{
    release();
}

void reefmg_composite::release()
{
    for(size_t l=1; l<L.size(); ++l)
    delete L[l].dev;

    for(level &q : L)
    delete q.lay;

    L.clear();

    dxon = false;
    rowm = nullptr;
    for(MPI_Win *w : {&win,&dxwin,&rowwin})
    if(*w!=MPI_WIN_NULL)
    MPI_Win_free(w);
}

int reefmg_composite::find(int l, int I, int J) const
{
    const int a = I-bx0[l]+GR, b = J-by0[l]+GR;
    if(a<0 || a>=bnx[l] || b<0 || b>=bny[l])
    return -1;
    return owner[l][size_t(a)*bny[l]+b];
}

int reefmg_composite::cell(int l, int I, int J) const
{
    const level &q = L[l];

    if(l==0)
    {
        if(I<0 || I>=q.nx || J<0 || J>=q.ny)
        return -1;
        return rmg_kern::rmg_q(I,J,0,q.lay->hh,q.lay->si,int(q.lay->sk));
    }

    const int n = find(l,I,J);
    if(n>=0)
    return rmg_kern::rmg_q(px[n]+I-P[n].I0,py[n]+J-P[n].J0,0,q.lay->hh,q.lay->si,int(q.lay->sk));

    const int a = I-bx0[l]+GR, b = J-by0[l]+GR;
    if(a<0 || a>=bnx[l] || b<0 || b>=bny[l])
    return -1;
    return ghost[l][size_t(a)*bny[l]+b];
}

// the interpolation of cell (I,J) of level l from level l-1 (fnpf_amr::pweights): cubic on the 4 x 4 cells around the
// child, else quadratic on the 3 x 3 around the parent, without a direction that lacks a cell
void reefmg_composite::weights(int l, int I, int J, bool cubic, std::vector<std::pair<int,float> > &w) const
{
    const int ic = I>>1, jc = J>>1;
    const int ox = (I&1) ? 1 : -1, oy = (J&1) ? 1 : -1;

    w.clear();

    if(cubic)
    {
        const double cp[4] = {-0.0546875, 0.8203125, 0.2734375, -0.0390625};
        const int a0 = (ox>0) ? -1 : -2, b0 = (oy>0) ? -1 : -2;
        for(int a=0; a<4; ++a)
        for(int b=0; b<4; ++b)
        {
            const int q = cell(l-1,ic+a0+a,jc+b0+b);
            if(q<0)
            {
                w.clear();
                a = 4;
                break;
            }
            w.push_back(std::make_pair(q,float((ox>0 ? cp[a] : cp[3-a])*(oy>0 ? cp[b] : cp[3-b]))));
        }
        if(!w.empty())
        return;
    }

    const double x = 0.25*ox, y = 0.25*oy;
    double wx[3] = {-0.5*x+0.5*x*x, 1.0-x*x, 0.5*x+0.5*x*x};
    double wy[3] = {-0.5*y+0.5*y*y, 1.0-y*y, 0.5*y+0.5*y*y};

    int q[3][3];
    bool all = true;
    for(int a=0; a<3; ++a)
    for(int b=0; b<3; ++b)
    {
        q[a][b] = cell(l-1,ic+a-1,jc+b-1);
        all = all && q[a][b]>=0;
    }

    if(!all)
    {
        const bool gx = q[0][1]>=0 && q[2][1]>=0, gy = q[1][0]>=0 && q[1][2]>=0;
        if(q[1][1]<0)
        return;
        double c = 1.0;
        if(gx)
        {
            w.push_back(std::make_pair(q[0][1],float(wx[0])));
            w.push_back(std::make_pair(q[2][1],float(wx[2])));
            c += wx[1]-1.0;
        }
        if(gy)
        {
            w.push_back(std::make_pair(q[1][0],float(wy[0])));
            w.push_back(std::make_pair(q[1][2],float(wy[2])));
            c += wy[1]-1.0;
        }
        w.push_back(std::make_pair(q[1][1],float(c)));
        return;
    }

    // (the columns around the patches: that of fnpf_amr::pweights, without the terms of third and fourth order)
    if(cubic)
    {
        const double c = 0.25*x*y;
        const double v[3][3] = {{c, wx[0], -c}, {wy[0], 1.0-x*x-y*y, wy[2]}, {-c, wx[2], c}};
        for(int a=0; a<3; ++a)
        for(int b=0; b<3; ++b)
        w.push_back(std::make_pair(q[a][b],float(v[a][b])));
        return;
    }

    for(int a=0; a<3; ++a)
    for(int b=0; b<3; ++b)
    w.push_back(std::make_pair(q[a][b],float(wx[a]*wy[b])));
}

int reefmg_composite::upload(int l, int il, const list &G)
{
    const int n = int(G.dst.size());
    size_t nm = 1;
    for(const auto &s : G.src)
    nm = std::max(nm,s.size());

    int *li = (int*)L[l].dev->aux(il,long(std::max(n,1))*long(nm+1)*4);
    float *lw = (float*)L[l].dev->aux(il+1,long(std::max(n,1))*long(nm)*4);
    if(li==nullptr || lw==nullptr)
    return 0;

    for(int t=0; t<n; ++t)
    {
        li[t] = G.dst[t];
        for(size_t m=0; m<nm; ++m)
        {
            const bool on = m<G.src[t].size();
            li[(m+1)*n+t] = on ? G.src[t][m].first : -1;
            lw[m*n+t] = on ? G.src[t][m].second : 0.0f;
        }
    }
    return int(nm);
}

// rank 0: the lists of level l >= 1 against level l-1 and its siblings
void reefmg_composite::lists(int l)
{
    level &q = L[l];
    list Gf, Gs, Gr, Gp, Gx;
    std::vector<std::pair<int,float> > w;

    // the columns around the patches
    for(int n=0; n<int(P.size()); ++n)
    {
        const rmc_patch &p = P[n];
        if(p.lev!=l)
        continue;

        for(int I=p.I0-1; I<=p.I1+1; ++I)
        for(int J=p.J0-1; J<=p.J1+1; ++J)
        {
            if(I>=p.I0 && I<=p.I1 && J>=p.J0 && J<=p.J1)
            continue;
            if(I<0 || J<0 || (I>>l)>=L[0].nx || (J>>l)>=L[0].ny)
            continue;

            const int sib = find(l,I,J);
            if(sib>=0 && !q.packed)
            continue;

            const int d = rmg_kern::rmg_q(px[n]+I-p.I0,py[n]+J-p.J0,0,q.lay->hh,q.lay->si,int(q.lay->sk));
            int &g = ghost[l][size_t(I-bx0[l]+GR)*bny[l]+(J-by0[l]+GR)];

            if(sib>=0)
            {
                Gs.dst.push_back(d);
                Gs.src.push_back(std::vector<std::pair<int,float> >(1,std::make_pair(cell(l,I,J),1.0f)));
                continue;
            }

            // (true places: a column next to two patches once)
            if(g>=0 && !q.packed)
            continue;
            if(g<0)
            g = d;

            weights(l,I,J,true,w);
            Gf.dst.push_back(d);
            Gf.src.push_back(w);
        }
    }

    // the interior of the patches from level l-1, the covered columns of level l-1 from their children
    for(int n=0; n<int(P.size()); ++n)
    {
        const rmc_patch &p = P[n];
        if(p.lev!=l)
        continue;

        for(int I=p.I0; I<=p.I1; ++I)
        for(int J=p.J0; J<=p.J1; ++J)
        {
            weights(l,I,J,false,w);
            Gp.dst.push_back(cell(l,I,J));
            Gp.src.push_back(w);

            if((I&1)==0 && (J&1)==0)
            {
                const int c = cell(l-1,I>>1,J>>1);
                if(c<0)
                continue;
                w.clear();
                for(int a=0; a<2; ++a)
                for(int b=0; b<2; ++b)
                w.push_back(std::make_pair(cell(l,I+a,J+b),0.25f));
                Gr.dst.push_back(c);
                Gr.src.push_back(w);

                // the exact operator: cubic on the 4 x 4 cells around where the level holds them all (fnpf_amr::rcub, rc4)
                const double c4[4] = {-1.0/16.0, 9.0/16.0, 9.0/16.0, -1.0/16.0};
                bool all = true;
                for(int a=-1; a<=2 && all; ++a)
                for(int b=-1; b<=2 && all; ++b)
                all = find(l,I+a,J+b)>=0;
                if(all)
                {
                    w.clear();
                    for(int a=-1; a<=2; ++a)
                    for(int b=-1; b<=2; ++b)
                    w.push_back(std::make_pair(cell(l,I+a,J+b),float(c4[a+1]*c4[b+1])));
                }
                Gx.dst.push_back(c);
                Gx.src.push_back(w);
            }
        }
    }

    q.nfill = int(Gf.dst.size());
    q.nsib = int(Gs.dst.size());
    q.npro = int(Gp.dst.size());
    q.nres = int(Gr.dst.size());
    q.mfill = upload(l,AX_FILL,Gf);
    upload(l,AX_SIB,Gs);
    upload(l,AX_PRO,Gp);
    upload(l-1,AX_RES,Gr);
    q.mres = upload(l-1,AX_XRES,Gx);
}

bool reefmg_composite::setup(reefmg_core *core0, int nzz, const std::vector<rmc_patch> &patches, std::string &err, bool want_outer)
{
    // (level 0 keeps its device: the memory of the last layout back before it is freed)
    if(rank==0 && !L.empty() && L[0].dev!=nullptr)
    {
        L[0].dev->set_columns(-1);
        for(int a : {int(AX_DX),int(AX_ROWS)})
        L[0].dev->aux_use(a,nullptr,0);
    }

    release();

    core = core0;
    comm = core->comm;
    nz = nzz;
    P = patches;
    MPI_Comm_rank(comm,&rank);

    err.clear();
    if(!core->devmode || !core->devkry || core->devmf)
    {
        err = core->devmode ? "level 0 is not on a device with the Krylov vectors" : core->devmsg;
        return false;
    }

    int nl = 0;
    for(const rmc_patch &p : P)
    nl = std::max(nl,p.lev);

    L.assign(nl+1,level());
    px.assign(P.size(),0);
    py.assign(P.size(),0);
    bx0.assign(nl+1,0); by0.assign(nl+1,0); bnx.assign(nl+1,0); bny.assign(nl+1,0);

    L[0].nx = core->devgx;
    L[0].ny = core->devgy;
    L[0].nlev = core->device_levels();
    L[0].lay = new rmg_layout(L[0].nx,L[0].ny,nz,core->devhalf(),true);
    L[0].mem = core->dev0;
    L[0].copy = core->dev0copy;
    L[0].dev = core->dev;

    // the grid of every refined level and the places of its patches
    for(int l=1; l<=nl; ++l)
    {
        level &q = L[l];
        int a0=1<<30, a1=-1, b0=1<<30, b1=-1;
        long nc = 0;
        for(const rmc_patch &p : P)
        if(p.lev==l)
        {
            a0 = std::min(a0,p.I0); a1 = std::max(a1,p.I1);
            b0 = std::min(b0,p.J0); b1 = std::max(b1,p.J1);
            nc += long(p.I1-p.I0+1)*long(p.J1-p.J0+1);
        }
        if(a1<a0)
        {
            err = "a level without patches";
            return false;
        }
        bx0[l] = a0; by0[l] = b0;
        bnx[l] = a1-a0+1+2*GR; bny[l] = b1-b0+1+2*GR;

        // (one free column on every side for the columns around the patches)
        const long box = long(a1-a0+3)*long(b1-b0+3);
        q.packed = double(nc)<FILL*double(box);

        if(!q.packed)
        {
            q.X0 = a0-2+(a0&1); q.Y0 = b0-2+(b0&1);    // even: the cells of a parent stay in one coarse cell
            q.nx = a1-q.X0+2; q.ny = b1-q.Y0+2;
            for(size_t n=0; n<P.size(); ++n)
            if(P[n].lev==l)
            {
                px[n] = P[n].I0-q.X0;
                py[n] = P[n].J0-q.Y0;
            }
        }
        else
        {
            // shelves: the patches by their extent in x, each shelf as wide (y) as about the root of the area
            std::vector<int> o;
            int wmax = 0;
            double area = 0.0;
            auto up = [](int v) { return (v+GAP+ALIGN-1)/ALIGN*ALIGN; };
            for(size_t n=0; n<P.size(); ++n)
            if(P[n].lev==l)
            {
                o.push_back(int(n));
                const int ex = up(P[n].I1-P[n].I0+1), ey = up(P[n].J1-P[n].J0+1);
                wmax = std::max(wmax,ey);
                area += double(ex)*double(ey);
            }
            std::stable_sort(o.begin(),o.end(),[&](int a, int b) { return P[a].I1-P[a].I0 > P[b].I1-P[b].I0; });
            const int W = std::max(wmax,(int(std::sqrt(area))/ALIGN+1)*ALIGN);
            int x=0, y=0, h=0;
            for(int n : o)
            {
                const int ex = up(P[n].I1-P[n].I0+1), ey = up(P[n].J1-P[n].J0+1);
                if(y+ey>W)
                {
                    x += h;
                    y = h = 0;
                }
                px[n] = x+1;
                py[n] = y+1;
                y += ey;
                h = std::max(h,ex);
                q.ny = std::max(q.ny,y);
            }
            q.nx = x+h;
        }
        q.lay = new rmg_layout(q.nx,q.ny,nz,core->devhalf(),true);
    }

    // the shared memory: level 0 of the hierarchies of the refined levels, the leaf flags of all levels
    const long page = std::max(sysconf(_SC_PAGESIZE),16384L);
    std::vector<long> om(nl+1,0), of(nl+1,0);
    long tot = 0;
    for(int l=0; l<=nl; ++l)
    {
        if(l>0)
        {
            om[l] = tot;
            tot += (L[l].lay->bytes+page-1)/page*page;
        }
        of[l] = tot;
        tot += (L[l].lay->sk*nz+page-1)/page*page;
    }
    {
        char *mine=nullptr, *b0=nullptr;
        MPI_Win_allocate_shared(rank==0 ? MPI_Aint(tot+2*page) : 0,1,MPI_INFO_NULL,comm,&mine,&win);
        MPI_Aint qs=0; int du=0;
        MPI_Win_shared_query(win,0,&qs,&du,&b0);
        long off = 0;
        if(rank==0)
        {
            off = long((size_t(page)-size_t(b0)%size_t(page))%size_t(page));
            std::memset(b0+off,0,size_t(tot));
        }
        MPI_Bcast(&off,1,MPI_LONG,0,comm);
        for(int l=0; l<=nl; ++l)
        {
            if(l>0)
            L[l].mem = b0+off+om[l];
            L[l].lf = (unsigned char*)(b0+off+of[l]);
        }
    }

    // rank 0: the devices and the lists
    int ok = 1;
    if(rank==0)
    {
        owner.assign(nl+1,std::vector<int>());
        ghost.assign(nl+1,std::vector<int>());

        for(int l=1; l<=nl && ok; ++l)
        {
            level &q = L[l];

            std::vector<rmg_level_desc> desc;
            rmg_level_desc d0 = {q.nx,q.ny,nz,1,1,1};
            desc.push_back(d0);
            int ax=q.nx, ay=q.ny;
            double Hx=core->devhx, Hy=core->devhy;      // (their ratio: that of level 0)
            const int most = 3;       // (vcycle)
            while(int(desc.size())<most)
            {
                const bool cx = ax>=8 || (ax>=2 && ay>=8);
                const bool cy = ay>=8 || (ay>=2 && ax>=8);
                int rx = cx ? 2 : 1, ry = cy ? 2 : 1;
                if(cx && cy)
                {
                    const double r = Hx/Hy;
                    if(r>1.41421356) rx = 1;
                    if(r<0.70710678) ry = 1;
                }
                if(rx==1 && ry==1)
                break;
                ax = (rx==2) ? (ax+1)/2 : ax;
                ay = (ry==2) ? (ay+1)/2 : ay;
                if(rx==2) Hx *= 2.0;
                if(ry==2) Hy *= 2.0;
                rmg_level_desc d = {ax,ay,nz,rx,ry,0};
                desc.push_back(d);
            }
            q.nlev = int(desc.size());

            q.dev = reefmg_device_create(core->devkind,err);
            if(q.dev==nullptr)
            {
                ok = 0;
                break;
            }
            q.dev->join(core->dev);
            q.dev->edges = 1;
            if(!q.dev->build(desc,0,0,core->devhalf(),q.mem,err))
            {
                q.copy = true;
                if(!q.dev->build(desc,0,0,core->devhalf(),nullptr,err))
                {
                    ok = 0;
                    break;
                }
            }

            double hx=core->devhx/double(1<<l), hy=core->devhy/double(1<<l);
            for(int m=0; m<q.nlev; ++m)
            {
                if(m>0)
                {
                    hx *= desc[m].rx;
                    hy *= desc[m].ry;
                }
                float *a = (float*)q.dev->arr(m,RMG_HX), *b = (float*)q.dev->arr(m,RMG_HY);
                for(int i=0; i<desc[m].nx+2; ++i) a[i] = float(hx);
                for(int j=0; j<desc[m].ny+2; ++j) b[j] = float(hy);
            }

            owner[l].assign(size_t(bnx[l])*bny[l],-1);
            ghost[l].assign(size_t(bnx[l])*bny[l],-1);
            for(int n=0; n<int(P.size()); ++n)
            if(P[n].lev==l)
            for(int I=P[n].I0; I<=P[n].I1; ++I)
            for(int J=P[n].J0; J<=P[n].J1; ++J)
            owner[l][size_t(I-bx0[l]+GR)*bny[l]+(J-by0[l]+GR)] = n;

            lists(l);
        }
        if(ok)
        for(int l=0; l<=nl; ++l)
        if(L[l].dev->aux(AX_LEAF,L[l].lay->sk*nz)==nullptr)
        ok = 0;
    }
    MPI_Bcast(&ok,1,MPI_INT,0,comm);
    if(!ok)
    {
        if(err.empty())
        err = "no device memory";
        release();
        return false;
    }

    // the memory of the outer iteration; without it the caller forms the residual
    if(want_outer)
    {
        std::vector<long> o(nl+1,0);
        long n = 0;
        for(int l=0; l<=nl; ++l)
        {
            L[l].dx = rmg_dxlay(*L[l].lay,nz);
            o[l] = n;
            n += (L[l].dx.bytes+page-1)/page*page;
        }
        char *b0 = shared(n,dxwin);
        for(int l=0; l<=nl; ++l)
        L[l].dxm = b0+o[l];

        int good = 1;
        if(rank==0)
        {
            std::string e;
            for(int l=0; l<=nl && good; ++l)
            good = (!L[l].copy && L[l].dev->dx_ready(e) && L[l].dev->aux_use(AX_DX,L[l].dxm,L[l].dx.bytes)) ? 1 : 0;
        }
        MPI_Bcast(&good,1,MPI_INT,0,comm);
        dxon = (good==1);
    }
    return true;
}

// n bytes of memory shared by the ranks, page aligned and 0 (collective)
char* reefmg_composite::shared(long n, MPI_Win &w)
{
    const long page = std::max(sysconf(_SC_PAGESIZE),16384L);
    char *mine=nullptr, *b0=nullptr;
    MPI_Win_allocate_shared(rank==0 ? MPI_Aint(n+2*page) : 0,1,MPI_INFO_NULL,comm,&mine,&w);
    MPI_Aint qs=0; int du=0;
    MPI_Win_shared_query(w,0,&qs,&du,&b0);
    long off = 0;
    if(rank==0)
    {
        off = long((size_t(page)-size_t(b0)%size_t(page))%size_t(page));
        std::memset(b0+off,0,size_t(n));
    }
    MPI_Bcast(&off,1,MPI_LONG,0,comm);
    return b0+off;
}

void reefmg_composite::rows(const std::vector<int> &n, int w)
{
    const int nl = int(L.size());
    int np;
    MPI_Comm_size(comm,&np);

    std::vector<int> all(size_t(np)*nl);
    MPI_Allgather(n.data(),nl,MPI_INT,all.data(),nl,MPI_INT,comm);

    bool room = (rowm!=nullptr && w<=roww);
    for(int l=0; l<nl; ++l)
    {
        level &q = L[l];
        q.rn = q.rat = 0;
        for(int r=0; r<np; ++r)
        {
            if(r==rank)
            q.rat = q.rn;
            q.rn += all[size_t(r)*nl+l];
        }
        room = room && q.rn<=q.rcap;
    }

    if(room)
    return;

    // new memory, with some room for a hull that moves
    const long page = std::max(sysconf(_SC_PAGESIZE),16384L);
    roww = std::max(w,roww);
    std::vector<long> o(nl,0);
    long tot = 0;
    for(int l=0; l<nl; ++l)
    {
        level &q = L[l];
        q.rcap = q.rn + q.rn/4 + 1024;
        o[l] = tot;
        q.ri = 0;
        q.rc = (long(q.rcap)*(roww+1)*4+255)/256*256;
        tot += (q.rc+long(q.rcap)*roww*8+page-1)/page*page;
    }

    if(rank==0)
    for(level &q : L)
    q.dev->aux_use(AX_ROWS,nullptr,0);
    if(rowwin!=MPI_WIN_NULL)
    MPI_Win_free(&rowwin);

    rowm = shared(tot,rowwin);
    int good = 1;
    for(int l=0; l<nl; ++l)
    {
        level &q = L[l];
        if(rank==0 && !q.dev->aux_use(AX_ROWS,rowm+o[l],((l+1<nl) ? o[l+1] : tot)-o[l]))
        good = 0;
        q.ri = o[l];
        q.rc += o[l];
        q.ro = o[l];
    }
    MPI_Bcast(&good,1,MPI_INT,0,comm);
    if(good==0)
    dxon = false;
}

reefmg_composite::rowmem reefmg_composite::row(int l) const
{
    const level &q = L[l];
    return rowmem{(int*)(rowm+q.ri),(float*)(rowm+q.rc),q.rat,q.rcap,roww};
}

float* reefmg_composite::array(int l, int a) const
{
    return (float*)(L[l].mem+L[l].lay->off[a]);
}

unsigned char* reefmg_composite::activity(int l) const
{
    return (unsigned char*)(L[l].mem+L[l].lay->off[RMG_ACT]);
}

unsigned char* reefmg_composite::leaf(int l) const
{
    return L[l].lf;
}

int reefmg_composite::place(int n, int i, int j) const
{
    const level &q = L[n<0 ? 0 : P[n].lev];
    const int a = (n<0) ? core->devox+i : px[n]+i;
    const int b = (n<0) ? core->devoy+j : py[n]+j;
    return rmg_kern::rmg_q(a,b,0,q.lay->hh,q.lay->si,int(q.lay->sk));
}

void reefmg_composite::coarsen(bool changed, int numbers)
{
    int cf[2] = {changed ? 1 : 0, numbers};
    MPI_Allreduce(MPI_IN_PLACE,cf,2,MPI_INT,MPI_MAX,comm);
    const int c = cf[0];

    // values left at cells that are no unknowns any more: every rank clears its share of the shared memory
    if(c!=0)
    {
        const int za[] = {RMG_F,RMG_U,RMG_U2,RMG_KR,RMG_KP,RMG_KV,RMG_KY,RMG_KZ,RMG_KT};
        int np;
        MPI_Comm_size(comm,&np);
        for(level &q : L)
        {
            const size_t N = size_t(q.lay->sk)*nz;
            const size_t a0 = N*rank/np, a1 = N*(rank+1)/np;
            for(int a : za)
            {
                std::memset((float*)(q.mem+q.lay->off[a])+a0,0,(a1-a0)*sizeof(float));
                if(q.copy && rank==0)
                std::memset(q.dev->arr(0,a),0,N*sizeof(float));
            }
        }
        MPI_Barrier(comm);
    }

    if(rank==0)
    for(level &q : L)
    {
        const size_t N = size_t(q.lay->sk)*nz;
        if(c!=0)
        std::memcpy(q.dev->aux(AX_LEAF,0),q.lf,N);
        if(q.copy)
        {
            for(int a=RMG_P; a<=RMG_B; ++a)
            std::memcpy(q.dev->arr(0,a),q.mem+q.lay->off[a],N*sizeof(float));
            std::memcpy(q.dev->arr(0,RMG_ACT),q.mem+q.lay->off[RMG_ACT],N);
        }
        // (the couplings of the regular columns from their numbers)
        q.dev->set_columns((dxon && cf[1]==3) ? int(AX_DX) : -1,q.dx);
        if(dxon && (cf[1]==1 || cf[1]==2))
        {
            q.dev->kgate = -1;
            q.dev->k_dx_coef(AX_DX,q.dx,cf[1]==2 ? 1 : 0);
        }
        q.dev->coarsen(q.nlev);
    }
    if(rank==0)
    L[0].dev->flush();
    // (the ranks write their residuals while the device works on the coarse operators: it reads and writes RMG_F in
    //  solve() only)
}

// level 0 back to its own solves, with the rows of every column
void reefmg_composite::leave()
{
    if(rank==0 && !L.empty() && L[0].dev!=nullptr)
    L[0].dev->set_columns(-1);
}

// the covered columns from their children, the columns around the patches
void reefmg_composite::fill(int x)
{
    const int nl = int(L.size())-1;
    for(int l=nl; l>=1; --l)
    L[l-1].dev->k_gather(x,L[l].dev,x,AX_RES,L[l].nres,4,0);
    for(int l=1; l<=nl; ++l)
    ghosts(l,x);
}

void reefmg_composite::ghosts(int l, int x)
{
    L[l].dev->k_gather(x,L[l-1].dev,x,AX_FILL,L[l].nfill,L[l].mfill,0);
    L[l].dev->k_gather(x,L[l].dev,x,AX_SIB,L[l].nsib,1,0);
}

void reefmg_composite::apply(int x, int y)
{
    fill(x);
    for(level &q : L)
    q.dev->k_apply_mask(-1,x,y,AX_LEAF);
}

void reefmg_composite::vcycle(int l, int f, int u)
{
    // One V(2,2) per level and FAC sweep (N 17, N 19: others). A patch needs no grids much coarser than the level below
    // it, which has corrected them: three levels, two sweeps on the last; four on the coarsest grid of level 0 (16 for the
    // uniform grid). Against two V-cycles and all levels: as many FAC sweeps with a buoy, 2.7 instead of 2.1 per solve in a
    // basin 600 m deep, each at about half the work
    const int sw = (core->devsweeps>0) ? core->devsweeps : 2;
    const int nc = (core->devcycles>0) ? core->devcycles : 1;
    const int cs = (l==0) ? 4 : 2;
    L[l].dev->kprecond(f,u,L[l].nlev,sw,sw,core->sweepstyle,cs,nc);
}

void reefmg_composite::prec(int r, int z)
{
    const int nl = int(L.size())-1;

    for(int l=nl; l>=1; --l)
    L[l-1].dev->k_gather(r,L[l].dev,r,AX_RES,L[l].nres,4,0);

    vcycle(0,r,z);

    for(int l=1; l<=nl; ++l)
    {
        L[l].dev->k_gather(z,L[l-1].dev,z,AX_PRO,L[l].npro,9,0);
        ghosts(l,z);
        L[l].dev->k_apply_mask(r,z,RMG_KT,-1);
        vcycle(l,RMG_KT,RMG_U2);
        L[l].dev->k_axpy3(0,z,1.0f,RMG_U2,1.0f,RMG_U2,0.0f);
    }

    // r again a vector of the leaf unknowns
    for(int l=1; l<=nl; ++l)
    L[l-1].dev->k_gather(r,L[l].dev,r,AX_RES,L[l].nres,0,0);
}

void reefmg_composite::gate(int g)
{
    for(level &q : L)
    q.dev->kgate = g;
}

void reefmg_composite::axpyk(int w, int a, int b, int ks)
{
    for(level &q : L)
    q.dev->k_axpy3k(0,w,a,b,ks);
}

void reefmg_composite::axpyk_dot(int w, int a, int b, int h, int ks)
{
    for(level &q : L)
    q.dev->k_axpy3k_dot(0,w,a,b,h,ks);
}

void reefmg_composite::dot2(int a, int b, int c, int d)
{
    for(level &q : L)
    q.dev->k_dot2(0,a,b,c,d);
}

// the sums of all levels and one step of the scalars, on the device of level 0
void reefmg_composite::reduce(int op, int first, float tol, float maxit, bool begin)
{
    gate(-1);
    for(size_t l=1; l<L.size(); ++l)
    L[0].dev->k_kadd(L[l].dev);
    L[0].dev->k_kred(op,first,tol,maxit,begin);
}

// the iterations first .. first+n-1 of BiCGStab (not beyond maxit) queued, each gated by the stop of the one before
void reefmg_composite::iterate(int first0, int n, int maxit)
{
    using namespace rmg_kern;
    const int F=RMG_F, R=RMG_KR, PP=RMG_KP, V=RMG_KV, Y=RMG_KY, Z=RMG_KZ, T=RMG_KT, U=RMG_U;

    for(int q=first0; q<first0+n && q<maxit; ++q)
    {
        const int first = (q==0) ? 1 : 0;

        gate(RMG_KS_RUN);
        axpyk(PP,first ? F : R,first ? F : V,RMG_KS_CP);
        prec(PP,Y);
        apply(Y,V);
        dot2(F,V,F,V);
        reduce(RMG_KOP_ALPHA,first,0.0f,0.0f,false);

        gate(RMG_KS_RUN);
        axpyk_dot(R,first ? F : V,V,R,RMG_KS_CS);
        reduce(RMG_KOP_S,first,0.0f,0.0f,false);

        gate(RMG_KS_RUN2);
        prec(R,Z);
        apply(Z,T);
        dot2(T,T,T,R);
        reduce(RMG_KOP_OMEGA,first,0.0f,0.0f,false);

        gate(RMG_KS_RUN);
        axpyk(U,Y,Z,RMG_KS_CX);
        gate(RMG_KS_RUN2);
        axpyk_dot(R,T,T,F,RMG_KS_CR);
        reduce(RMG_KOP_R,0,0.0f,0.0f,true);
    }
}

// BiCGStab as reefmg_device::krylov_gpu, on all levels: the scalars and the stop on the device, as many iterations queued
// as the last solve of the kind needed, one wait
int reefmg_composite::solve(double tol, int maxit, double &rel, int kind)
{
    using namespace rmg_kern;

    MPI_Barrier(comm);
    int it = 0;
    rel = 1.0;

    if(rank==0)
    {
        const double t0 = MPI_Wtime();
        ++nsolve;
        const int F=RMG_F, U=RMG_U;

        for(level &q : L)
        if(q.copy)
        std::memcpy(q.dev->arr(0,F),q.mem+q.lay->off[F],size_t(q.lay->sk)*nz*sizeof(float));

        gate(-1);
        for(level &q : L)
        q.dev->k_axpy3(0,U,0.0f,F,0.0f,F,0.0f);
        dot2(F,F,F,F);
        reduce(RMG_KOP_INIT,1,float(tol),float(maxit),true);

        const float *ks = (const float*)L[0].dev->arr(0,RMG_KD)+2*RMG_DOTG;
        int q=0, nb=std::max(batch[kind],1);
        std::string err;

        while(true)
        {
            iterate(q,nb,maxit);
            q = std::min(q+nb,maxit);

            if(!L[0].dev->sync(err))
            {
                fprintf(stderr,"REEFMG device (N 16) failed: %s\n",err.c_str());
                MPI_Abort(MPI_COMM_WORLD,-2771);
            }

            it = int(ks[RMG_KS_IT]);
            const float rn = ks[RMG_KS_RN], bn = ks[RMG_KS_BN];
            rel = (bn>0.0f) ? double(rn)/double(bn) : 0.0;

            if(ks[RMG_KS_DONE]!=0.0f || it>=maxit || q>=maxit || !(rel>tol))
            break;

            nb = 1;
        }

        batch[kind] = std::max(it,1);
        nsweep += 2*it-((ks[RMG_KS_HALF]!=0.0f) ? 1 : 0);

        for(level &g : L)
        if(g.copy)
        std::memcpy(g.mem+g.lay->off[U],g.dev->arr(0,U),size_t(g.lay->sk)*nz*sizeof(float));

        tdev += MPI_Wtime()-t0;
    }

    MPI_Bcast(&rel,1,MPI_DOUBLE,0,comm);
    MPI_Bcast(&it,1,MPI_INT,0,comm);
    return it;
}

// x of all columns that the exact operator reads, then RMG_F = sc (b - A x) at the leaf unknowns
void reefmg_composite::dx_residual(float sc)
{
    const int nl = int(L.size())-1;

    gate(-1);
    for(int l=nl; l>=1; --l)
    L[l-1].dev->k_dx_gather(AX_DX,L[l-1].dx,L[l].dev,L[l].dx,AX_XRES,L[l].nres,L[l].mres);
    for(int l=1; l<=nl; ++l)
    {
        L[l].dev->k_dx_gather(AX_DX,L[l].dx,L[l-1].dev,L[l-1].dx,AX_FILL,L[l].nfill,L[l].mfill);
        L[l].dev->k_dx_gather(AX_DX,L[l].dx,L[l].dev,L[l].dx,AX_SIB,L[l].nsib,1);
    }
    for(level &q : L)
    {
        q.dev->k_dx_resid(AX_DX,q.dx,sc);
        q.dev->k_dx_rows(AX_DX,q.dx,AX_ROWS,q.ri-q.ro,q.rc-q.ro,q.rn,roww,q.rcap,sc);
    }
}

// Steps of the defect correction.  Every step: x plus the last correction, the residual and its norm, BiCGStab for the next
// correction to the reduction DTOL or to 0.3 tol (the target of the scalars on the device).  The residuals are in units of |b|.
// As many steps as the last solve of the kind needed get their iterations queued behind the residual, the one after them
// only if its residual is not small enough: one wait per step
int reefmg_composite::solve_outer(double tol, int maxit, double sc, int kind, double &rn, double &r0)
{
    using namespace rmg_kern;
    const double DTOL = 2.0e-4;

    MPI_Barrier(comm);
    double v[3] = {0.0,0.0,0.0};        // the iterations, |r|, |r0|

    if(rank==0)
    {
        const double t0 = MPI_Wtime();
        const int F=RMG_F, U=RMG_U;
        const float *ks = (const float*)L[0].dev->arr(0,RMG_KD)+2*RMG_DOTG;
        const double itol = (tol>0.0) ? DTOL : std::max(-0.3*tol,DTOL);
        double to = tol, last = 0.0;
        int total = 0, slow = 0, o = 0;
        bool ok = false;
        std::string err;

        auto wait = [&]()
        {
            if(!L[0].dev->sync(err))
            {
                fprintf(stderr,"REEFMG device (N 16) failed: %s\n",err.c_str());
                MPI_Abort(MPI_COMM_WORLD,-2771);
            }
        };

        for(;;++o)
        {
            gate(-1);
            if(o>0)
            for(level &q : L)
            q.dev->k_dx_add(AX_DX,q.dx,float(1.0/sc),AX_LEAF);

            dx_residual(float(sc));

            for(level &q : L)
            q.dev->k_axpy3(0,U,0.0f,F,0.0f,F,0.0f);
            dot2(F,F,F,F);
            L[0].dev->set_target(to>0.0 ? float(0.3*to) : 0.0f);
            reduce(RMG_KOP_INIT,1,float(itol),float(maxit),true);
            L[0].dev->set_target(0.0f);

            const int io = std::min(o,3);
            int nb = batcho[kind][io], q = 0;
            if(o<nout[kind])
            {
                iterate(0,nb,maxit);
                q = std::min(nb,maxit);
            }
            wait();

            const double r = ks[RMG_KS_BN];
            if(o==0)
            {
                v[2] = r;
                if(to<0.0)
                to = -tol*r;
            }
            v[1] = r;

            if(!std::isfinite(r))
            break;
            if(r<=to)
            {
                ok = true;
                break;
            }
            if(o>0 && !(r<0.5*last))
            ++slow;
            last = r;
            if(slow>1 || total>=maxit)
            break;

            // the iterations that were not queued yet or not enough
            while(ks[RMG_KS_DONE]==0.0f && q<maxit)
            {
                const int n = (q==0) ? nb : 1;
                iterate(q,n,maxit);
                q += n;
                wait();
            }

            const int it = int(ks[RMG_KS_IT]);
            if(!std::isfinite(ks[RMG_KS_RN]))
            break;
            batcho[kind][io] = std::max(it,1);
            total += std::max(it,1);
            nsweep += 2*it-((ks[RMG_KS_HALF]!=0.0f) ? 1 : 0);
            ++nsolve;
        }

        if(ok)
        nout[kind] = std::max(o,1);
        v[0] = ok ? total : -1;
        tdev += MPI_Wtime()-t0;
    }

    MPI_Bcast(v,3,MPI_DOUBLE,0,comm);
    rn = v[1];
    r0 = v[2];
    return int(v[0]);
}

double reefmg_composite::busy_time() const
{
    return (rank==0 && !L.empty()) ? L[0].dev->gpu_time() : 0.0;
}

std::string reefmg_composite::profile() const
{
    std::string r;
    if(rank==0)
    for(size_t l=0; l<L.size(); ++l)
    r += "level "+std::to_string(l)+" and its coarse levels:\n"+L[l].dev->profile_report()+"\n";
    return r;
}

std::string reefmg_composite::info() const
{
    char s[256];
    std::string r;
    for(size_t l=1; l<L.size(); ++l)
    {
        snprintf(s,sizeof(s),"%slevel %d %d x %d columns%s",l>1 ? ", " : "",int(l),L[l].nx,L[l].ny,L[l].packed ? " (packed)" : "");
        r += s;
    }
    return r;
}
