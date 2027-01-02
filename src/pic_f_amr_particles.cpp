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

#include"pic_f_amr.h"
#include"pic_f.h"
#include"cfd_amr.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"cell_index.h"
#include<algorithm>
#include<cmath>
#include<cstring>
#include<map>
#include<mpi.h>

// The particles between the grids of the mesh refinement (pic_f_amr.h): the leaf cell of a position, the
// ghosts, the particles from grid to grid with their split, and the merge.

namespace
{
const int GB = 4;       // the ghosts: within 4 cells of a leaf cell of the grid (the kernel of phi 2, a particle up to a cell outside its grid)
const int NREC = sizeof(pic_data)/sizeof(double);

inline int fdiv(int a, int b)
{
    return a>=0 ? a/b : -((-a+b-1)/b);
}
}

// per cell of the grids of this rank: under a finer patch or not, and the grids for which a particle
// there is a ghost (every rank knows all patches, so no messages)
void pic_f_amr::tables()
{
    const int nr = pamr->nranks, ngp = (int)pamr->GP.size();
    tab.assign(pamr->npat+1,gtable());

    // B 60: the particles of the inflow are those of level 0, in its ghost cells, and count for the cells within GB of
    // them. A patch there had no water behind its edge
    // and so the reservoir behind an open end at a fixed level
    if(g0->outflowsrc)
    for(const auto &G : pamr->GP)
    if(G.hi[0]>pamr->gn(G.lev,0)-GB*pamr->ratio(G.lev,0))
    {
        if(pamr->myrank==0)
        std::cout<<std::endl<<"!!! F 81: with an open end at a water level (F 62) the refined patches of G 1 end at least "<<GB<<" cells of level 0 before it"<<std::endl<<std::endl;

        pgc0->final(true);
    }

    if(g0->inflowsrc)
    for(const auto &G : pamr->GP)
    if(G.lo[0]<GB*pamr->ratio(G.lev,0))
    {
        if(pamr->myrank==0)
        std::cout<<std::endl<<"!!! F 81: with an inflow (B 60) the refined patches of G 1 start at least "<<GB<<" cells of level 0 behind it"<<std::endl<<std::endl;

        pgc0->final(true);
    }

    sib.assign(pamr->maxlev+1,0);
    for(int id=0; id<pamr->npat; ++id)
    for(const r3fill &q : pamr->P[id]->fill)
    if(q.kind==0 || q.kind==2)
    sib[pamr->P[id]->lev] = 1;
    MPI_Allreduce(MPI_IN_PLACE,sib.data(),int(sib.size()),MPI_INT,MPI_MAX,pgc0->mpi_comm);

    for(int g=-1; g<pamr->npat; ++g)
    {
        gtable &T = tab[g+1];
        lexer *p = pamr->glex(g);
        const int lg = pamr->glevel(g);
        const int n[3] = {p->knox,p->knoy,p->knoz};
        const size_t nc = size_t(n[0])*n[1]*n[2];
        int o[3];
        pamr->goff(g,o);

        T.head.assign(nc,-1);
        T.cov.assign(nc,0);
        T.edge.assign(nc,0);
        std::vector<int> last(nc,-1);

        auto id = [&](const int *c) { return (size_t(c[0])*n[1] + c[1])*n[2] + c[2]; };

        for(int i=0; i<n[0]; ++i)
        for(int j=0; j<n[1]; ++j)
        for(int k=0; k<n[2]; ++k)
        {
            const int c[3] = {i,j,k}, I[3] = {i+o[0],j+o[1],k+o[2]};
            T.cov[id(c)] = pamr->covered(lg,I) ? 1 : 0;
        }

        // next to a patch edge, on either side
        T.rim.assign(nc,0);

        for(int i=0; i<n[0]; ++i)
        for(int j=0; j<n[1]; ++j)
        for(int k=0; k<n[2]; ++k)
        {
            const int c[3] = {i,j,k};
            bool rim = false;

            for(int a=(n[0]>1 ? -2 : 0); a<=(n[0]>1 ? 2 : 0) && !rim; ++a)
            for(int b=(p->j_dir==1 ? -2 : 0); b<=(p->j_dir==1 ? 2 : 0) && !rim; ++b)
            for(int e=-2; e<=2 && !rim; ++e)
            {
                const int I[3] = {i+a+o[0],j+b+o[1],k+e+o[2]};

                int J[3];
                if(!pamr->wrap(lg,I,J))
                continue;

                rim = (lg>0 && !pamr->refined(lg,J)) || pamr->covered(lg,J);
            }

            T.rim[id(c)] = rim ? 1 : 0;
        }

        // (periodic sides: the grids and their images beyond the sides, the grid itself among them)
        const int px = g0->per[0] ? 1 : 0, py = g0->per[1] ? 1 : 0;

        for(int D=0; D<nr+ngp; ++D)
        for(int hx=-px; hx<=px; ++hx)
        for(int hy=-py; hy<=py; ++hy)
        {
            const int l = D<nr ? 0 : pamr->GP[D-nr].lev;
            const bool image = hx!=0 || hy!=0;
            const int over = image ? 1+(hx+1)*3+hy+1 : 0;
            const int sh[3] = {hx*pamr->gn(l,0),hy*pamr->gn(l,1),0};

            // the grid itself
            if(!image && (D<nr ? (g<0 && D==pamr->myrank) : (g>=0 && pamr->GP[D-nr].rank==pamr->myrank && pamr->GP[D-nr].lid==g)))
            continue;

            // the box of D, and the part of it with a band around that this grid reaches (cells of level l)
            int B0[3], B1[3], R0[3], R1[3], m[3];
            bool any = true;

            for(int d=0; d<3; ++d)
            {
                if(D<nr)
                {
                B0[d] = pamr->rbox[6*D+d];
                B1[d] = B0[d] + pamr->rbox[6*D+3+d] - 1;
                }
                else
                {
                B0[d] = pamr->GP[D-nr].lo[d];
                B1[d] = pamr->GP[D-nr].hi[d];
                }

                B0[d] += sh[d];
                B1[d] += sh[d];

                const int act = pamr->gn(0,d)>1 ? 1 : 0;
                const int rl = pamr->ratio(l,d), rg = pamr->ratio(lg,d);
                R0[d] = std::max(B0[d]-GB*act, std::max(0, fdiv(o[d]*rl,rg)-act));
                R1[d] = std::min(B1[d]+GB*act, std::min(pamr->gn(l,d)-1, fdiv((o[d]+n[d])*rl-1,rg)+act));
                m[d] = R1[d]-R0[d]+1;
                any = any && m[d]>0;
            }

            if(!any)
            continue;

            // its cells within GB of a leaf cell of D
            int E0[3], E1[3], e[3];
            for(int d=0; d<3; ++d)
            {
                E0[d] = R0[d]-GB;
                E1[d] = R1[d]+GB;
                e[d] = E1[d]-E0[d]+1;
            }

            std::vector<char> near(size_t(e[0])*e[1]*e[2],0);
            const long st[3] = {(long)e[1]*e[2],e[2],1};

            for(int I=std::max(E0[0],B0[0]); I<=std::min(E1[0],B1[0]); ++I)
            for(int J=std::max(E0[1],B0[1]); J<=std::min(E1[1],B1[1]); ++J)
            for(int K=std::max(E0[2],B0[2]); K<=std::min(E1[2],B1[2]); ++K)
            {
                const int C[3] = {I-sh[0],J-sh[1],K};
                near[(I-E0[0])*st[0] + (J-E0[1])*st[1] + (K-E0[2])] = pamr->covered(l,C) ? 0 : 1;
            }

            for(int d=0; d<3; ++d)
            {
                const std::vector<char> q = near;

                for(size_t c=0; c<q.size(); ++c)
                if(q[c])
                {
                    const int at = int((c/st[d])%e[d]);

                    for(int s=std::max(-GB,-at); s<=std::min(GB,e[d]-1-at); ++s)
                    near[c + s*st[d]] = 1;
                }
            }

            for(int I=R0[0]; I<=R1[0]; ++I)
            for(int J=R0[1]; J<=R1[1]; ++J)
            for(int K=R0[2]; K<=R1[2]; ++K)
            {
                if(!near[(I-E0[0])*st[0] + (J-E0[1])*st[1] + (K-E0[2])])
                continue;

                // the cells of g there; those just outside of it (a particle in the stages) to the edge cell
                const int C[3] = {I,J,K};
                int a[3], b[3];
                for(int d=0; d<3; ++d)
                {
                    const int rl = pamr->ratio(l,d), rg = pamr->ratio(lg,d);
                    a[d] = std::min(std::max(fdiv(C[d]*rg,rl)-o[d],0),n[d]-1);
                    b[d] = std::min(std::max(fdiv((C[d]+1)*rg-1,rl)-o[d],0),n[d]-1);
                }

                int c[3];
                for(c[0]=a[0]; c[0]<=b[0]; ++c[0])
                for(c[1]=a[1]; c[1]<=b[1]; ++c[1])
                for(c[2]=a[2]; c[2]<=b[2]; ++c[2])
                {
                    const size_t q = id(c);

                    if(l>lg)
                    T.edge[q] = 1;

                    if(last[q]==16*D+over)
                    continue;

                    last[q] = 16*D+over;
                    T.dest.push_back(D);
                    T.over.push_back(char(over));
                    T.next.push_back(T.head[q]);
                    T.head[q] = int(T.dest.size())-1;
                }
            }
        }
    }
}

double pic_f_amr::volref(int l, const int *I) const
{
    double V = 1.0;

    for(int d=0; d<3; ++d)
    if(d!=1 || p0->j_dir==1)
    V *= pamr->node(l,d,I[d]+1) - pamr->node(l,d,I[d]);

    return V/double(g0->npc);
}

// the leaf cell of a position: level l, cell I of the level; false outside of the domain
bool pic_f_amr::leaf(double x, double y, double z, int &l, int *I) const
{
    double X[3] = {x,y,z};

    for(int d=0; d<2; ++d)
    if(g0->per[d])
    X[d] += X[d]<g0->per_s[d] ? g0->per_e[d]-g0->per_s[d] : (X[d]>=g0->per_e[d] ? g0->per_s[d]-g0->per_e[d] : 0.0);

    for(int d=0; d<3; ++d)
    {
        const std::vector<double> &N = pamr->gx[d];
        const int n = pamr->gn0[d];

        if(d==1 && p0->j_dir==0)
        {
        I[d] = 0;
        continue;
        }

        if(X[d]<N[marge] || X[d]>=N[n+marge])
        return false;

        I[d] = int(std::upper_bound(N.begin()+marge,N.begin()+marge+n+1,X[d]) - (N.begin()+marge)) - 1;
    }

    for(l=0; pamr->covered(l,I); ++l)
    for(int d=0; d<3; ++d)
    if(pamr->rr[d]==2)
    I[d] = 2*I[d] + (X[d]>=pamr->node(l+1,d,2*I[d]+1) ? 1 : 0);

    return true;
}

// A particle at the surface with a part of the water of a sub-cell (pic_f::seed, pic_f::inflow_seed) is a layer: as wide
// as the spacing of the particles of its grid, as thick as its water. h: that spacing in x, y, z, to split it so; else null.
// c: its cell of grid g
const double* pic_f_amr::layer(int g, const int *c, const pic_data &q, double *h)
{
    pic_f &f = F(g);
    lexer *p = pamr->glex(g);

    if(f.porous || q.d!=0.0)
    return nullptr;

    h[0] = p->DXN[c[0]+marge]/double(f.npd);
    h[1] = p->j_dir==1 ? p->DYN[c[1]+marge]/double(f.npd) : 1.0;
    h[2] = p->DZN[c[2]+marge]/double(f.npd);

    const double full = q.vol/(h[0]*h[1]*h[2]);

    if(full<0.2 || full>1.3 || std::fabs(full-1.0)<1.0e-6)
    return nullptr;

    return pamr->gfd(g)->phi.V[cell_index(p,c[0],c[1],c[2])]<double(f.npd)*h[2] ? h : nullptr;
}

// 2 per direction, each with its part of the water, at the quarter points of the square (cube) of the particle;
// the velocity there from the gradients (APIC), the same gradients. With h (pic_f_amr::layer) at the quarter points of the
// layer, one below half of its thickness: as a cube it left gaps between its children and those of its neighbours, and
// the surface behind the edge of a patch was a pattern of lumps
void pic_f_amr::children(const pic_data &q, std::vector<pic_data> &out, const double *h)
{
    const double s = 0.25*(dim==3 ? std::cbrt(q.vol) : std::sqrt(q.vol));
    const double thick = h!=nullptr ? q.vol/(h[0]*h[1]) : 0.0;
    const double sx = h!=nullptr ? 0.25*h[0] : s;
    const double sy = h!=nullptr ? 0.25*h[1] : s;
    const double sz = h!=nullptr ? 0.25*thick : s;
    const int ne = h!=nullptr && thick<0.5*h[2] ? 1 : 2;

    for(int a=0; a<2; ++a)
    for(int b=0; b<(dim==3 ? 2 : 1); ++b)
    for(int e=0; e<ne; ++e)
    {
        pic_data c = q;
        const double d[3] = {a==0 ? -sx : sx, dim==3 ? (b==0 ? -sy : sy) : 0.0, ne==1 ? 0.0 : (e==0 ? -sz : sz)};

        c.x += d[0];
        c.y += d[1];
        c.z += d[2];

        for(int m=0; m<3; ++m)
        c.xn[m] += d[m];

        c.u += q.b[0]*d[0] + q.b[1]*d[1] + q.b[2]*d[2];
        c.v += q.b[3]*d[0] + q.b[4]*d[1] + q.b[5]*d[2];
        c.w += q.b[6]*d[0] + q.b[7]*d[1] + q.b[8]*d[2];
        c.vol = q.vol/double(ne*(dim==3 ? 4 : 2));
        out.push_back(c);
    }
}

// the grid of level l under cell c of patch g (on this rank: G 40 0)
int pic_f_amr::parent(int g, int l, const int *c) const
{
    int I[3];
    for(int d=0; d<3; ++d)
    I[d] = c[d]+pamr->P[g]->lo[d];

    for(int m=pamr->P[g]->lev; m>l; --m)
    {
        for(int d=0; d<3; ++d)
        I[d] /= pamr->rr[d];

        if(m==1)
        return -1;

        for(int q : pamr->lev[m-1])
        {
            const r3patch *P = pamr->P[q];
            if(I[0]>=P->lo[0] && I[0]<=P->hi[0] && I[1]>=P->lo[1] && I[1]<=P->hi[1] && I[2]>=P->lo[2] && I[2]<=P->hi[2])
            g = q;
        }
    }

    return g;
}

// the velocity of the water of grid g (uw, vw, ww of the last step) at x and its gradients
void pic_f_amr::field_at(int g, const double *x, double *v, double *b)
{
    pic_f &f = F(g);
    lexer *p = pamr->glex(g);

    for(int c=0; c<3; ++c)
    {
        v[c] = b[3*c] = b[3*c+1] = b[3*c+2] = 0.0;

        if(c!=1 || p->j_dir==1)
        f.ipol_grad(p,f.ext(c),c+1,x[0],x[1],x[2],v[c],b+3*c);
    }
}

// gh of every grid: the particles of the other grids around it, those of a coarser level split. vel: with the
// velocities and gradients (records of pic_f::halo)
void pic_f_amr::ghosts(bool vel)
{
    const int st = vel ? pic_f::NH+12 : pic_f::NH;
    const int nr = pamr->nranks, me = pamr->myrank;

    for(int g=-1; g<pamr->npat; ++g)
    F(g).gh.clear();

    std::vector<std::vector<double>> sb(nr);    // records with the grid (-1: level 0) in front
    std::vector<std::vector<double>> up(pamr->npat+1);     // per grid: those from a coarser level, to finish below
    std::vector<pic_data> one, two;

    for(int g=-1; g<pamr->npat; ++g)
    {
        pic_f &f = F(g);
        lexer *p = pamr->glex(g);
        const gtable &T = tab[g+1];
        const int lg = pamr->glevel(g);

        for(const auto &q : f.P)
        {
            const int c[3] = {std::min(std::max(f.cell(p->XN,p->knox,q.x),0),p->knox-1),
                              p->j_dir==1 ? std::min(std::max(f.cell(p->YN,p->knoy,q.y),0),p->knoy-1) : 0,
                              std::min(std::max(f.cell(p->ZN,p->knoz,q.z),0),p->knoz-1)};

            for(int h=T.head[f.lid(p,c[0],c[1],c[2])]; h>=0; h=T.next[h])
            {
                const int D = T.dest[h];
                const int l = D<nr ? 0 : pamr->GP[D-nr].lev;
                const int rk = D<nr ? D : pamr->GP[D-nr].rank;
                const int gd = D<nr ? -1 : pamr->GP[D-nr].lid;

                one.assign(1,q);

                if(l>lg)
                {
                    const double Vl = f.cellvolume(p,c[0],c[1],c[2])/double(f.npc)/std::pow(2.0,dim*(l-lg));

                    double hs[3];
                    const double *hl = one[0].vol>2.0*Vl ? layer(g,c,q,hs) : nullptr;

                    while(one[0].vol>2.0*Vl)
                    {
                        two.clear();
                        for(const auto &t : one)
                        children(t,two,hl);
                        one.swap(two);

                        for(int d=0; d<3; ++d)
                        if(d!=1 || dim==3)
                        hs[d] *= 0.5;
                    }
                }

                // the velocity and the gradients at the start of the step (xn, where the particle took them) from
                // the field of the grid it goes to, and what the particle has more than the field of its own grid
                // there. With its own velocity and gradients a particle brought the other resolution of a shear layer
                // with it, and the faces next to a patch edge went past their own velocity by a part of the
                // difference across it. In 1D (a shear layer along the edge, transfer to the particles and back) the
                // largest eigenvalue was 1.027 per step, with the gradients alone of the grid it goes to 1.004, now 1:
                // still water had 0.03 m/s after 1.4 s, and in the spilling breaker a jet of 1.4 m/s grew between the
                // bottom of a patch and the bed. Finer to coarser here, the coarser grid is on this rank; coarser to
                // finer on the rank of the patch (below)
                const bool other = vel && l!=lg;

                // near the image of a grid beyond a periodic side: its place there
                const int ov = T.over[h];
                const double sx = ov>0 ? -double((ov-1)/3-1)*(g0->per_e[0]-g0->per_s[0]) : 0.0;
                const double sy = ov>0 ? -double((ov-1)%3-1)*(g0->per_e[1]-g0->per_s[1]) : 0.0;

                if(other)
                for(auto &t : one)
                {
                    double v[3], b[9];
                    field_at(g,t.xn,v,b);
                    t.u -= v[0];
                    t.v -= v[1];
                    t.w -= v[2];

                    if(l<lg)
                    {
                    field_at(parent(g,l,c),t.xn,v,t.b);
                    t.u += v[0];
                    t.v += v[1];
                    t.w += v[2];
                    }
                    else
                    for(int m=0; m<3; ++m)
                    t.b[m] = t.xn[m] + (m==0 ? sx : (m==1 ? sy : 0.0));
                }

                std::vector<double> &out = rk==me ? (other && l>lg ? up[gd+1] : F(gd).gh) : sb[rk];

                for(const auto &t : one)
                {
                    const double r[pic_f::NH+12] = {t.x+sx,t.y+sy,t.z,t.vol,t.u,t.v,t.w,t.b[0],t.b[1],t.b[2],t.b[3],t.b[4],t.b[5],t.b[6],t.b[7],t.b[8]};

                    if(rk!=me)
                    out.push_back(double(gd) + (other && l>lg ? 0.5 : 0.0));

                    out.insert(out.end(),r,r+st);
                }
            }
        }
    }

    if(nr>1)
    {
        std::vector<int> sc(nr), rc(nr), sd(nr,0), rd(nr,0);
        for(int r=0; r<nr; ++r)
        sc[r] = int(sb[r].size());
        MPI_Alltoall(sc.data(),1,MPI_INT,rc.data(),1,MPI_INT,pgc0->mpi_comm);

        std::vector<double> s, v;
        for(int r=0; r<nr; ++r)
        {
            sd[r] = int(s.size());
            s.insert(s.end(),sb[r].begin(),sb[r].end());
            rd[r] = r>0 ? rd[r-1]+rc[r-1] : 0;
        }
        v.resize(rd[nr-1]+rc[nr-1]+1);
        s.push_back(0.0);
        pamr->xchg(s.data(),sc.data(),sd.data(),v.data(),rc.data(),rd.data());

        for(size_t m=0; m+st+1<v.size(); m+=st+1)
        {
            const int gd = int(std::floor(v[m]));
            std::vector<double> &gh = v[m]>double(gd) ? up[gd+1] : F(gd).gh;
            gh.insert(gh.end(),&v[m+1],&v[m+1]+st);
        }
    }

    // from a coarser level: the field of the patch at the start of the step
    for(int g=0; g<pamr->npat; ++g)
    {
        std::vector<double> &q = up[g+1];

        for(size_t m=0; m+st<=q.size(); m+=st)
        {
            const double xn[3] = {q[m+pic_f::NH+3],q[m+pic_f::NH+4],q[m+pic_f::NH+5]};
            double v[3];
            field_at(g,xn,v,&q[m+pic_f::NH+3]);

            for(int c=0; c<3; ++c)
            q[m+pic_f::NH+c] += v[c];
        }

        F(g).gh.insert(F(g).gh.end(),q.begin(),q.end());
    }
}

// Still water of F 60 whose level lies between the sub-cells: the upper particle of a column has the water up to the
// level (pic_f::seed). In a patch it becomes rows of the sub-cells of the patch, the uppermost again up to the level.
// Split as it is, all its children had more or less water than their sub-cells, and the surface moved from the start:
// a tank with a level of 10.25 cells and a refined box had 0.1 m/s after 2 s, now as without the box
void pic_f_amr::still_level()
{
    if(p0->F60<=-1.0e20)
    return;

    const double level = p0->phimean;
    std::vector<pic_data> &P = g0->P;

    size_t w = 0;
    for(size_t n=0; n<P.size(); ++n)
    {
        const pic_data q = P[n];
        const int ci = g0->cell(p0->XN,p0->knox,q.x);
        const int cj = p0->j_dir==1 ? g0->cell(p0->YN,p0->knoy,q.y) : 0;
        const int ck = g0->cell(p0->ZN,p0->knoz,q.z);
        const double npd = double(g0->npd);
        const double dz = p0->DZN[ck+marge]/npd;
        const double zb = p0->ZN[ck+marge];
        const double zc = zb + (std::floor((q.z-zb)/dz)+0.5)*dz;    // the middle of its sub-cell
        const double full = 0.5 + (level-zc)/dz;                    // the rows of the particle up to the level

        int l, I[3];
        const bool upper = full>=0.25 && full<1.25 && std::fabs(full-1.0)>1.0e-6;

        if(!upper || !leaf(q.x,q.y,q.z,l,I) || l==0)
        {
        if(w!=n)
        P[w] = q;
        ++w;
        continue;
        }

        const int m = 1<<l;
        const double dx = p0->DXN[ci+marge]/npd/double(m);
        const double dy = p0->j_dir==1 ? p0->DYN[cj+marge]/npd/double(m) : 0.0;
        const double dzf = dz/double(m);
        const int my = p0->j_dir==1 ? m : 1;

        // the water of a whole sub-cell of the patch (in a porous layer its share)
        const double vol = q.vol/full/double(m*m*my);

        for(int a=0; a<m; ++a)
        for(int b=0; b<my; ++b)
        for(int e=0; e<2*m; ++e)
        {
            double z = zc - 0.5*dz + (double(e)+0.5)*dzf;
            const double top = level - z;
            const bool part = top<0.75*dzf;

            if(top<-0.25*dzf)
            break;

            if(part)
            z += 0.5*(top-0.5*dzf);

            pic_data t = q;
            const double d[3] = {(double(a)-0.5*double(m-1))*dx, (double(b)-0.5*double(my-1))*dy, z-q.z};

            t.x += d[0];
            t.y += d[1];
            t.z = z;
            t.u += q.b[0]*d[0] + q.b[1]*d[1] + q.b[2]*d[2];
            t.v += q.b[3]*d[0] + q.b[4]*d[1] + q.b[5]*d[2];
            t.w += q.b[6]*d[0] + q.b[7]*d[1] + q.b[8]*d[2];
            t.xn[0] = t.x;
            t.xn[1] = t.y;
            t.xn[2] = t.z;
            t.vol = vol*(part ? 0.5+top/dzf : 1.0);
            t.id = idnext;
            idnext += double(idstep);
            pool.push_back(t);
        }
    }
    P.resize(w);
}

// a particle to the grid of its leaf cell, split until it has the size of the level; h: pic_f_amr::layer
void pic_f_amr::place(const pic_data &q0, int depth, std::vector<std::vector<pic_data>> &fresh, std::vector<std::vector<double>> &sb, const double *h)
{
    // beyond a periodic side: in again on the other one
    pic_data q = q0;
    for(int d=0; d<2; ++d)
    if(g0->per[d])
    {
        const double c = d==0 ? q.x : q.y;

        if(c<g0->per_s[d])
        g0->across(q,d,g0->per_e[d]-g0->per_s[d]);
        else
        if(c>=g0->per_e[d])
        g0->across(q,d,g0->per_s[d]-g0->per_e[d]);
    }

    int l, I[3];

    // B 60: the particles of the inflow in its ghost cells stay on level 0, with the rank of the inflow cell next to them
    const bool inflow = g0->inflowsrc && q.x<g0->xglo_s;

    const bool outflow = g0->outflowsrc && q.x>=g0->xglo_e;

    if(!leaf(inflow ? g0->xglo_s : (outflow ? g0->xglo_e-0.5*p0->DXM : q.x),q.y,q.z,l,I))
    return;

    if(depth<8 && l>0 && q.vol>2.0*volref(l,I))
    {
        std::vector<pic_data> ch;
        children(q,ch,h);
        ++nsplit;

        double half[3] = {0.0,1.0,0.0};
        if(h!=nullptr)
        for(int d=0; d<3; ++d)
        half[d] = (d!=1 || dim==3) ? 0.5*h[d] : h[d];

        for(size_t m=0; m<ch.size(); ++m)
        {
            pic_data &t = ch[m];

            if(m>0)
            {
            t.id = idnext;
            idnext += double(idstep);
            }

            // out of the domain or in a solid: next to the parent instead
            int lt, It[3];
            bool ok = leaf(t.x,t.y,t.z,lt,It);

            if(ok && (g0->insolid || g0->intopo))
            ok = !g0->blocked(p0,a0,t.x,t.y,t.z);

            if(!ok)
            {
            const double x[3] = {t.x-q.x,t.y-q.y,t.z-q.z};
            t.x = q.x + 0.01*x[0];
            t.y = q.y + 0.01*x[1];
            t.z = q.z + 0.01*x[2];
            for(int d=0; d<3; ++d)
            t.xn[d] -= 0.99*x[d];
            }

            place(t,depth+1,fresh,sb,h!=nullptr ? half : nullptr);
        }

        return;
    }

    int rk = pamr->myrank, g = -1;

    if(l>0)
    {
        const r3gpatch &G = pamr->GP[pamr->gpatch_at(l,I)];
        rk = G.rank;
        g = G.lid;
    }
    else
    {
        for(int r=0; r<pamr->nranks; ++r)
        {
            const int *b = &pamr->rbox[6*r];
            if(I[0]>=b[0] && I[0]<b[0]+b[3] && I[1]>=b[1] && I[1]<b[1]+b[4] && I[2]>=b[2] && I[2]<b[2]+b[5])
            {
            rk = r;
            break;
            }
        }
    }

    if(rk==pamr->myrank)
    fresh[g+1].push_back(q);
    else
    {
        const double *v = reinterpret_cast<const double*>(&q);
        sb[rk].push_back(double(g));
        sb[rk].insert(sb[rk].end(),v,v+NREC);
    }
}

// the particles that left the leaf cells of their grid to the one they are in, with the split; all: every particle
// is looked at (the patches are new), with those of the patches that went (pool)
void pic_f_amr::rehome(bool all)
{
    const int nr = pamr->nranks;
    std::vector<std::vector<pic_data>> fresh(pamr->npat+1);
    std::vector<std::vector<double>> sb(nr);

    for(int g=-1; g<pamr->npat; ++g)
    {
        pic_f &f = F(g);
        lexer *p = pamr->glex(g);
        const gtable &T = tab[g+1];

        size_t w = 0;
        for(size_t n=0; n<f.P.size(); ++n)
        {
            const pic_data &q = f.P[n];
            const bool in = !all && q.x>=f.xloc_s && q.x<f.xloc_e && q.z>=f.zloc_s && q.z<f.zloc_e
                         && (p->j_dir==0 || (q.y>=f.yloc_s && q.y<f.yloc_e))
                         && !T.cov[f.lid(p,f.cell(p->XN,p->knox,q.x),p->j_dir==1 ? f.cell(p->YN,p->knoy,q.y) : 0,f.cell(p->ZN,p->knoz,q.z))];

            if(in)
            {
            if(w!=n)
            f.P[w] = q;
            ++w;
            continue;
            }

            // (the cell it comes from: at most one outside of its grid)
            const int c[3] = {std::min(std::max(f.cell(p->XN,p->knox,q.x),0),p->knox-1),
                              p->j_dir==1 ? std::min(std::max(f.cell(p->YN,p->knoy,q.y),0),p->knoy-1) : 0,
                              std::min(std::max(f.cell(p->ZN,p->knoz,q.z),0),p->knoz-1)};
            double h[3];
            place(q,0,fresh,sb,layer(g,c,q,h));
        }
        f.P.resize(w);
    }

    for(const auto &q : pool)
    place(q,0,fresh,sb,nullptr);
    pool.clear();

    if(nr>1)
    {
        std::vector<int> sc(nr), rc(nr), sd(nr,0), rd(nr,0);
        for(int r=0; r<nr; ++r)
        sc[r] = int(sb[r].size());
        MPI_Alltoall(sc.data(),1,MPI_INT,rc.data(),1,MPI_INT,pgc0->mpi_comm);

        std::vector<double> s, v;
        for(int r=0; r<nr; ++r)
        {
            sd[r] = int(s.size());
            s.insert(s.end(),sb[r].begin(),sb[r].end());
            rd[r] = r>0 ? rd[r-1]+rc[r-1] : 0;
        }
        v.resize(rd[nr-1]+rc[nr-1]+1);
        s.push_back(0.0);
        pamr->xchg(s.data(),sc.data(),sd.data(),v.data(),rc.data(),rd.data());

        for(size_t m=0; m+NREC+1<v.size(); m+=NREC+1)
        {
            pic_data q;
            std::memcpy(&q,&v[m+1],sizeof(pic_data));
            fresh[int(v[m])+1].push_back(q);
        }
    }

    for(int g=-1; g<pamr->npat; ++g)
    F(g).P.insert(F(g).P.end(),fresh[g+1].begin(),fresh[g+1].end());
}

// the small particles of a sub-cell of a coarser grid, away from the finer patches and from the surface, into one
void pic_f_amr::merge()
{
    for(int g=-1; g<pamr->npat; ++g)
    {
        pic_f &f = F(g);
        lexer *p = pamr->glex(g);
        fdm *a = pamr->gfd(g);
        const gtable &T = tab[g+1];
        const int ny = p->j_dir==1 ? f.npd : 1;
        std::map<long,std::vector<size_t>> sub;

        for(size_t n=0; n<f.P.size(); ++n)
        {
            const pic_data &q = f.P[n];
            const int ci = f.cell(p->XN,p->knox,q.x);
            const int cj = p->j_dir==1 ? f.cell(p->YN,p->knoy,q.y) : 0;
            const int ck = f.cell(p->ZN,p->knoz,q.z);

            if(ci<0 || ci>=p->knox || cj<0 || cj>=p->knoy || ck<0 || ck>=p->knoz)
            continue;

            const int l = f.lid(p,ci,cj,ck);

            if(T.edge[l] || q.vol>0.6*f.cellvolume(p,ci,cj,ck)/double(f.npc) || a->phi(ci,cj,ck)<p->DXM)
            continue;

            const int qi = std::min(f.npd-1,std::max(0,int(double(f.npd)*(q.x-p->XN[ci+marge])/p->DXN[ci+marge])));
            const int qj = p->j_dir==1 ? std::min(ny-1,std::max(0,int(double(ny)*(q.y-p->YN[cj+marge])/p->DYN[cj+marge]))) : 0;
            const int qk = std::min(f.npd-1,std::max(0,int(double(f.npd)*(q.z-p->ZN[ck+marge])/p->DZN[ck+marge])));

            sub[long(l)*f.npc + (qi*ny + qj)*f.npd + qk].push_back(n);
        }

        std::vector<char> gone(f.P.size(),0);
        bool any = false;

        for(auto &s : sub)
        {
            const std::vector<size_t> &m = s.second;

            if(m.size()<2)
            continue;

            const int l = int(s.first/f.npc);
            const int ck = l%p->knoz, cj = (l/p->knoz)%p->knoy, ci = l/p->knoz/p->knoy;
            const double Vl = f.cellvolume(p,ci,cj,ck)/double(f.npc);

            // groups of at most 1.25 particles of the level
            for(size_t b=0; b<m.size(); )
            {
                pic_data t = f.P[m[b]];
                double V = t.vol;
                size_t e = b+1;

                while(e<m.size() && V+f.P[m[e]].vol<=1.25*Vl)
                V += f.P[m[e++]].vol;

                if(e>b+1)
                {
                    // the mean of all its values with the volumes; the velocity is linear between them
                    double *v = reinterpret_cast<double*>(&t);
                    std::vector<double> sum(NREC,0.0);

                    for(size_t q=b; q<e; ++q)
                    {
                        const double *w = reinterpret_cast<const double*>(&f.P[m[q]]);
                        for(int c=0; c<NREC; ++c)
                        sum[c] += f.P[m[q]].vol/V*w[c];
                        if(q>b)
                        gone[m[q]] = 1;
                    }

                    const double id = t.id;
                    for(int c=0; c<NREC; ++c)
                    v[c] = sum[c];
                    t.id = id;
                    t.vol = V;
                    f.P[m[b]] = t;
                    any = true;
                    ++nmerge;
                }

                b = e;
            }
        }

        if(!any)
        continue;

        size_t w = 0;
        for(size_t n=0; n<f.P.size(); ++n)
        if(!gone[n])
        {
            if(w!=n)
            f.P[w] = f.P[n];
            ++w;
        }
        f.P.resize(w);
    }
}
