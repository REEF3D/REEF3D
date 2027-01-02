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

//  The coupled system of eta and the non-hydrostatic pressure (A 510 12/13 with A 520 > 0) with refined patches (G 1, static
//  boxes) on a device (N 60): the part of nhflow_device_mb with the levels, as nhflow_amr::si_nh_solve has them.
//
//  The unknowns are those of the leaf columns of all grids, one vector per grid (nhflow_device_nh.cpp).  A covered column is no
//  unknown: 0 in the residuals, the mean of its children in a vector before a product (covered).  The columns around a patch
//  come from patches of the same level or from the coarser level, eta linear (reefamr::rsi_interp), phi with the weights of
//  nhflow_amr::pweights (ring).  A coarse face next to a patch has the mean discharge of its two fine faces, in the state
//  (lv_match) and in the product (match: the rows of the coarse column take the difference of the discharges).
//
//  The preconditioner (nhflow_device::nh_precond) is one V-cycle with the patches as its finer levels, and not, as on the CPU,
//  a V-cycle of every patch: the covered columns of the coarser level are the coarse grid of a patch.
//
//  All lists have the places of the columns in the vectors of the solver: the column (i,j) of the box of its grid at
//  ((i+1)(ny+2) + j+1) (K+1).  They are made once (the patches do not move).

#include"nhflow_device_mb.h"
#include"nhflow_amr_fill.h"
#include"nhflow_device.h"
#include"nhflow_device_kernels.h"
#include"nhflow_amr.h"
#include"nhflow_momentum_SI.h"
#include"lexer.h"
#include"slice.h"
#include<algorithm>
#include<map>
#include<functional>

bool nhflow_device_mb::cl_lists(const std::vector<int> &didx, const std::vector<int> &LR, const std::vector<double> &LW, std::string &err)
{
    const int ng = int(gid.size());
    const int KB = lx[0]->knoz+1;
    const int EXT = amr->EXT, EY = amr->EY;
    typedef std::pair<int,int> gp;                  // a grid and a place

    auto lij = [](const lexer *q, int i, int j){ return (i-q->imin)*q->jmax + (j-q->jmin); };

    // the place of a column of the box of a grid or of one next to its edges; -1: none
    auto at = [&](int n, int i, int j) -> int
    {
        const std::array<int,4> &b = cbox[n];
        const int a = i-b[0], c = j-b[1];
        const bool ax = a>=0 && a<b[2], cy = c>=0 && c<b[3];
        if((!ax && !cy) || a<-1 || c<-1 || a>b[2] || c>b[3])
        return -1;
        return ((a+1)*(b[3]+2) + c+1)*KB;
    };

    // the cells around the grids: what they stand for
    struct from { int kind=-1, n=0, i=0, j=0, ox=0, oy=0; };
    std::vector<std::map<int,from>> src(ng);

    for(int n=0; n<ng; ++n)
    {
        const std::vector<reefamr_fill> &fl = gid[n]<0 ? amr->nfill : amr->P[gid[n]]->fill;
        for(const reefamr_fill &f : fl)
        if(f.kind==0 || f.kind==1)
        {
            from s;
            s.kind = f.kind;
            s.n = didx[f.g+1];
            s.i = f.si; s.j = f.sj;
            s.ox = f.ox; s.oy = f.oy;
            if(s.n>=0)
            src[n][lij(lx[n],f.di,f.dj)] = s;
        }
    }

    auto own = [&](int n, int i, int j)
    {
        lexer *q = lx[n];
        return i>=0 && j>=0 && i<q->knox && j<q->knoy && amr->rsi_own(gid[n],i,j);
    };

    // the column (i,j) of grid n as a place: its own one, that of the grid it is a copy of, or next to the box of a patch
    // (interpolated before: the levels in turn)
    std::function<gp(int,int,int)> place = [&](int n, int i, int j) -> gp
    {
        if(own(n,i,j))
        return gp(n,at(n,i,j));

        auto s = src[n].find(lij(lx[n],i,j));
        if(s!=src[n].end() && s->second.kind==0)
        return place(s->second.n,s->second.i,s->second.j);

        return gp(n,at(n,i,j));
    };

    // phi of a column as a sum over own columns (c times it added to S)
    std::function<void(int,int,int,double,std::map<gp,double>&)> sum = [&](int n, int i, int j, double c, std::map<gp,double> &S)
    {
        if(own(n,i,j))
        {
        S[gp(n,at(n,i,j))] += c;
        return;
        }

        auto it = src[n].find(lij(lx[n],i,j));
        if(it==src[n].end())
        return;

        const from &s = it->second;
        if(s.kind==0)
        {
        sum(s.n,s.i,s.j,c,S);
        return;
        }

        double w[25];
        amr->pweights(lx[s.n],s.i,s.j,s.ox,s.oy,w,1);
        for(int a=-2; a<=2; ++a)
        for(int b=-2; b<=2; ++b)
        if(w[(a+2)*5+b+2]!=0.0)
        sum(s.n,s.i+a,s.j+b,c*w[(a+2)*5+b+2],S);
    };

    std::vector<int> SP;                            // the sources of phi
    std::vector<double> SW;

    // an entry of nhk_clint: the column (i,j) of grid dn from the child (ox,oy) of the column (ic,jc) of grid n
    auto entry = [&](std::vector<int> &L, int dn, int i, int j, int n, int ic, int jc, int ox, int oy) -> bool
    {
        lexer *q = lx[n];
        const gp c = place(n,ic,jc);
        if(c.second<0 || at(dn,i,j)<0)
        return false;

        L.push_back(dn);
        L.push_back(at(dn,i,j));
        L.push_back(c.first);
        L.push_back(c.second);

        const int di[4] = {1,-1,0,0}, dj[4] = {0,0,1,-1};
        for(int m=0; m<4; ++m)
        {
            gp t(-1,0);
            if(q->flagslice4[lij(q,ic+di[m],jc+dj[m])]>0)
            {
            t = place(n,ic+di[m],jc+dj[m]);
            if(t.second<0)
            return false;
            }
            L.push_back(t.first);
            L.push_back(t.second);
        }

        L.push_back(n);
        L.push_back(lij(q,ic,jc));
        L.push_back(q->jmax);
        L.push_back(ox);
        L.push_back(oy);
        return true;
    };

    clc.assign(maxlev+1,lvlist());
    clr.assign(maxlev+1,lvlist());
    clp.assign(maxlev+1,lvlist());
    cls.assign(maxlev+1,lvlist());
    clI.clear();
    clF.clear();

    for(int l=1; l<=maxlev; ++l)
    {
        std::vector<int> C, R, Q;

        for(int n=0; n<ng; ++n)
        {
            if(glev[n]!=l)
            continue;

            lexer *q = lx[n];
            const std::array<int,4> &b = cbox[n];

            // the columns next to the edges of the box
            for(int i=b[0]-1; i<=b[0]+b[2]; ++i)
            for(int j=b[1]-1; j<=b[1]+b[3]; ++j)
            {
                if(own(n,i,j) || at(n,i,j)<0 || q->flagslice4[lij(q,i,j)]<=0)
                continue;

                auto it = src[n].find(lij(q,i,j));
                if(it==src[n].end())
                continue;

                const from &s = it->second;

                if(s.kind==0)
                {
                    const gp t = place(s.n,s.i,s.j);
                    if(t.second<0)
                    {
                    err = "a column around a patch without its source (A 520 > 0)";
                    return false;
                    }
                    C.push_back(t.first);
                    C.push_back(t.second);
                    C.push_back(n);
                    C.push_back(at(n,i,j));
                    continue;
                }

                if(!entry(R,n,i,j,s.n,s.i,s.j,s.ox,s.oy))
                {
                err = "a patch of level "+std::to_string(l)+" at the edge of the patches of the coarser level (A 520 > 0)";
                return false;
                }

                std::map<gp,double> S;
                sum(n,i,j,1.0,S);
                R.push_back(int(S.size()));
                R.push_back(int(SW.size()));
                R.push_back(0);
                for(const auto &t : S)
                {
                SP.push_back(t.first.first);
                SP.push_back(t.first.second);
                SW.push_back(t.second);
                }
            }
        }

        // the columns of the patches (own and covered) and the covered columns of the coarser level
        cls[l].off = long(clI.size());
        cls[l].w = long(clF.size());

        for(long e=0; e<lvr[l].n; ++e)
        {
            const int *r = LR.data() + lvr[l].off + 12*e;
            auto pl = [&](int n, int s) { lexer *q = lx[n]; return at(n,s/q->jmax+q->imin,s%q->jmax+q->jmin); };
            clI.push_back(r[0]);
            clI.push_back(pl(r[0],r[1]));
            clI.push_back(r[3]);
            for(int m=0; m<4; ++m)
            {
            clI.push_back(pl(r[3],r[4+2*m]));
            clF.push_back(LW[lvr[l].w+4*e+m]);
            }
            clI.push_back(0);

            lexer *q = lx[r[0]], *pp = lx[r[3]];
            const int ic = r[1]/q->jmax+q->imin, jc = r[1]%q->jmax+q->jmin;
            const int i0 = r[4]/pp->jmax+pp->imin, j0 = r[4]%pp->jmax+pp->jmin;

            bool ok = own(r[0],ic,jc);
            for(int a=0; a<2 && ok; ++a)
            for(int c=0; c<2 && ok; ++c)
            {
            ok = entry(Q,r[3],i0+a,j0+c,r[0],ic,jc,a==0 ? -1 : 1,c==0 ? -1 : 1);
            Q.push_back(0);
            Q.push_back(0);
            Q.push_back(0);
            }

            if(!ok)
            {
            err = "a covered column of level "+std::to_string(l-1)+" next to the edge of its grid (A 520 > 0)";
            return false;
            }
        }
        cls[l].n = lvr[l].n;

        auto add = [&](lvlist &L, const std::vector<int> &v, int w)
        {
            L.off = long(clI.size());
            L.n = long(v.size())/w;
            clI.insert(clI.end(),v.begin(),v.end());
        };
        add(clc[l],C,4);
        add(clr[l],R,20);
        add(clp[l],Q,20);
    }

    clsrc = long(clI.size());
    clw = long(clF.size());
    clI.insert(clI.end(),SP.begin(),SP.end());
    clF.insert(clF.end(),SW.begin(),SW.end());

    // every covered own column has its children
    {
        long nc = 0, nr = 0;
        for(int n=0; n<ng; ++n)
        for(int i=0; i<lx[n]->knox; ++i)
        for(int j=0; j<lx[n]->knoy; ++j)
        if(own(n,i,j) && lx[n]->flagslice4[lij(lx[n],i,j)]>0 && !amr->rsi_leaf(gid[n],i,j))
        ++nc;
        for(int l=1; l<=maxlev; ++l)
        nr += cls[l].n;
        if(nc!=nr)
        {
        err = std::to_string(nc)+" covered columns, "+std::to_string(nr)+" with children (A 520 > 0)";
        return false;
        }
    }

    // the coarse faces next to the patches with a leaf column of their own
    std::vector<int> M, A;
    std::map<gp,std::vector<int>> ac;               // per coarse column: the faces and the sides
    std::map<gp,std::array<int,3>> aq;

    for(int n=0; n<ng; ++n)
    {
        const int t = gid[n]+1;
        if(t>=int(amr->match.size()))
        continue;

        lexer *q = lx[n];

        for(const reefamr_match &e : amr->match[t])
        {
            const int cn = didx[e.child+1];
            const int ri = e.fi + (e.dir==0 ? 1 : 0), rj = e.fj + (e.dir==0 ? 0 : 1);
            auto leaf = [&](int i, int j) { return own(n,i,j) && q->flagslice4[lij(q,i,j)]>0 && amr->rsi_leaf(gid[n],i,j); };
            const bool lf = leaf(e.fi,e.fj), rf = leaf(ri,rj);

            if(!lf && !rf)
            continue;

            const int id = int(M.size()/20);
            auto face = [&](int g, int dir, int i, int j) -> bool
            {
                lexer *p = lx[g];
                const int pL = at(g,i,j), pR = at(g,i+(dir==1 ? 1 : 0),j+(dir==1 ? 0 : 1));
                M.push_back(g);
                M.push_back(dir);
                M.push_back(lij(p,i,j));
                M.push_back(dir==1 ? i+p->marge : j+p->marge);
                M.push_back(pL);
                M.push_back(pR);
                return pL>=0 && pR>=0;
            };

            int d1,i1,j1, d2,i2,j2;
            amr->rsm_face(e.child,e.side,e.r,d1,i1,j1);
            amr->rsm_face(e.child,e.side,e.r+amr->fr1(e.side),d2,i2,j2);

            bool ok = face(n,e.dir+1,e.fi,e.fj);
            ok = face(cn,d1,i1,j1) && ok;
            ok = face(cn,d2,i2,j2) && ok;
            M.push_back(e.sgn);
            M.push_back(0);

            if(!ok)
            {
            err = "a face next to a patch without its columns (A 520 > 0)";
            return false;
            }

            for(int s=0; s<2; ++s)
            if(s==0 ? lf : rf)
            {
                const int i = s==0 ? e.fi : ri, j = s==0 ? e.fj : rj;
                const gp c(n,at(n,i,j));
                ac[c].push_back(id);
                ac[c].push_back(2*e.dir + s);
                aq[c] = std::array<int,3>{lij(q,i,j),i+q->marge,j+q->marge};
            }
        }
    }

    for(const auto &c : ac)
    {
        if(c.second.size()>8)
        {
        err = "a coarse column with more than four faces next to patches (A 520 > 0)";
        return false;
        }
        A.push_back(c.first.first);
        A.push_back(c.first.second);
        for(int m=0; m<3; ++m)
        A.push_back(aq[c.first][m]);
        A.push_back(int(c.second.size()/2));
        for(size_t m=0; m<10; ++m)
        A.push_back(m<c.second.size() ? c.second[m] : 0);
    }

    clm.off = long(clI.size());
    clm.n = clnf = long(M.size()/20);
    clI.insert(clI.end(),M.begin(),M.end());
    cla.off = long(clI.size());
    cla.n = long(A.size()/16);
    clI.insert(clI.end(),A.begin(),A.end());
    return true;
}

// the lists behind the place at in I, the weights behind those of the covered cells in F; the table of the grids; the colours of the
// patches: a column around a patch has that of the column of the other patch it stands for, where it can
void nhflow_device_mb::cl_attach(cset &C, long at, long atF)
{
    const int ng = int(dev.size());
    const int KB = C.KB, KC = lx[0]->knoz+1;
    const bool one = &C==&cs[1];
    int *I = ar->I;

    C.oLI = at;
    std::copy(clI.begin(),clI.end(),I+C.oLI);
    C.oLT = C.oLI + long(clI.size());

    // one unknown per column: the places for it, no phi
    if(one)
    {
        auto pl = [&](const lvlist &L, int w, std::initializer_list<int> c)
        {
            for(long e=0; e<L.n; ++e)
            for(int q : c)
            I[C.oLI + L.off + w*e + q] = clI[L.off + w*e + q]/KC*KB;
        };

        for(int l=1; l<=maxlev; ++l)
        {
        pl(clc[l],4,{1,3});
        pl(clr[l],20,{1,3,5,7,9,11});
        pl(clp[l],20,{1,3,5,7,9,11});
        pl(cls[l],8,{1,3,4,5,6});
            for(const lvlist &L : {clr[l],clp[l]})
            for(long e=0; e<L.n; ++e)
            I[C.oLI + L.off + 20*e + 17] = 0;
        }
        pl(clm,20,{4,5,10,11,16,17});
        pl(cla,16,{1});
    }

    for(int n=0; n<ng; ++n)
    {
        const nhflow_device *x = dev[n];
        const int a[24] = {int(x->offF[one ? NA_SAX : NA_SHX]),int(x->offF[one ? NA_SAY : NA_SHY]),int(x->offF[NA_SRX]),int(x->offF[NA_SRY]),int(x->offF[NA_SKX]),
                           int(x->offF[NA_SKY]),int(x->offF[NA_BED]),int(x->offF[NA_CWH]),int(x->offF[NA_CAC]),int(x->offF[NA_DXP]),
                           int(x->offF[NA_DYP]),int(x->offF[NA_SGE]),int(x->offF[NA_SWL0]),int(x->offF[NA_DXN]),int(x->offF[NA_DYN]),
                           lx[n]->jmax,int(x->offB[NB_FS4]),int(x->offF[NA_CDE]),int(x->offF[NA_CPH]),int(x->offF[NA_SETI]),
                           int(x->offF[NA_SE0]),0,0,0};
        std::copy(a,a+24,I+C.oLT+24L*n);
    }

    C.oLF = ((atF+3)/4)*4;
    if(dev[0]->bits==64)
    std::copy(clF.begin(),clF.end(),(double*)ar->F+C.oLF);
    else
    for(size_t q=0; q<clF.size(); ++q)
    ((float*)ar->F)[C.oLF+q] = float(clF[q]);

    // (one unknown: the coefficients are those of the faces)
    const long K = KC-1;
    C.oLC = ((C.oLF+long(clF.size())+3)/4)*4;
    C.oLD = C.oLC + (one ? 0 : 15*K*clnf);
    C.endF = C.oLD + (one ? 1 : K)*clnf;
    C.endI = C.oLT + 24L*ng;

    std::vector<int> par(ng,-1);
    for(int s=0; s<ng; ++s)
    {
        if(glev[s]==0)
        continue;

        if(par[s]<0)
        par[s] = 0;

        for(bool more=true; more;)
        {
            more = false;
            for(long e=0; e<clc[glev[s]].n; ++e)
            {
                const int *q = clI.data() + clc[glev[s]].off + 4*e;
                auto col = [&](int n, int v){ const int w = cbox[n][3]+2; return ((v/KC)/w + (v/KC)%w)&1; };
                const int c = col(q[0],q[1])^col(q[2],q[3]);

                if(par[q[0]]>=0 && par[q[2]]<0)
                { par[q[2]] = par[q[0]]^c; more = true; }
                else if(par[q[2]]>=0 && par[q[0]]<0)
                { par[q[0]] = par[q[2]]^c; more = true; }
            }
        }

        dev[s]->cl[0].par = par[s];
    }
}

// eta, its change and phi of the covered cells and around the grids from those of the leaf columns
void nhflow_device_mb::cl_state()
{
    for(int l=maxlev; l>=1; --l)
    {
        nhf_host_par K = *dev[0]->H0;
        K.n = int(lvr[l].n);
        K.a[0] = int(lvr[l].off);
        K.a[1] = int(offW+lvr[l].w);
        K.a[4] = int(cs[0].oLT);
        dev[0]->run(NHK_clfr,K);
    }

    fill({S_CDE,S_ETI,S_CPH});

    for(int l=1; l<=maxlev; ++l)
    lv_fill(l,0,{S_CPH});

    for(int l=1; l<=maxlev; ++l)
    {
        nhf_host_par K = *dev[0]->H0;
        K.n = int(lvf[l].n);
        K.a[0] = int(lvf[l].off);
        K.a[4] = int(cs[0].oLT);
        dev[0]->run(NHK_clfe,K);
    }
}

void nhflow_device_mb::cl_team(nhf_team &T, int s)
{
    const cset *C = &cs[s];
    const int ng = int(dev.size());
    T.maxlev = maxlev;

    auto tab = [C,ng](int v){ return int(C->cT + long(v+2)*ng); };
    auto par = [this,C]()
    {
        nhf_host_par K = dev[0]->si_par(lx[0]);
        if(C==&cs[1])
        K.knoz = 0;                             // (NHF_KB 1)
        K.ti[6] = C->KB;
        K.r[46] = 0.577350269189626;
        return K;
    };

    T.eachl = [this](int l, const std::function<void(nhflow_device&,lexer*)> &f)
    { grids([&](int n){ if(glev[n]==l) f(*dev[n],lx[n]); }); };

    T.covered = [this,C,tab,par](int v)
    {
        for(int l=maxlev; l>=1; --l)
        {
        nhf_host_par K = par();
        K.n = int(cls[l].n);
        K.a[0] = int(C->oLI+cls[l].off);
        K.a[1] = tab(v);
        K.a[2] = int(C->oLF+cls[l].w);
        dev[0]->run(NHK_clrst,K);
        }
    };

    T.zero = [this,C,tab,par](int v)
    {
        for(int l=maxlev; l>=1; --l)
        {
        nhf_host_par K = par();
        K.n = int(cls[l].n);
        K.form = 1;
        K.a[0] = int(C->oLI+cls[l].off);
        K.a[1] = tab(v);
        dev[0]->run(NHK_clrst,K);
        }
    };

    auto coarse = [this,C,tab,par](const lvlist &L, int v, int form)
    {
        if(L.n==0)
        return;
        nhf_host_par K = par();
        K.n = int(L.n);
        K.form = form;
        K.a[0] = int(C->oLI+L.off);
        K.a[1] = tab(v);
        K.a[2] = int(C->oLI+clsrc);
        K.a[3] = int(C->oLF+clw);
        K.a[4] = int(C->oLT);
        dev[0]->run(NHK_clint,K);
    };

    T.ring = [this,C,tab,par,coarse](int l, int v, int what)
    {
        if((what&2)!=0)
        coarse(clr[l],v,0);

        if((what&1)!=0 && clc[l].n>0)
        {
        nhf_host_par K = par();
        K.n = int(clc[l].n);
        K.a[0] = int(C->oLI+clc[l].off);
        K.a[1] = tab(v);
        dev[0]->run(NHK_cfill,K);
        }
    };

    T.prolong = [this,coarse](int l, int v){ coarse(clp[l],v,1); };

    if(s==1)
    {
        T.match = [this,C,tab,par](int v, int w, int form)
        {
            if(clnf==0)
            return;
            nhf_host_par K = par();
            K.n = int(clnf);
            K.a[0] = int(C->oLI+clm.off);
            K.a[2] = int(C->oLD);
            K.a[3] = tab(v);
            K.a[4] = int(C->oLT);
            dev[0]->run(NHK_cedif,K);

            K = par();
            K.n = int(cla.n);
            K.form = form;
            K.a[0] = int(C->oLI+cla.off);
            K.a[1] = tab(w);
            K.a[2] = int(C->oLD);
            K.a[4] = int(C->oLT);
            dev[0]->run(NHK_ceadd,K);
        };
        return;
    }

    T.coef = [this,C,par]()
    {
        if(clnf==0)
        return;
        nhf_host_par K = par();
        K.n = int(3*clnf);
        K.a[0] = int(C->oLI+clm.off);
        K.a[1] = int(C->oLC);
        K.a[2] = int(dev[0]->offF[NA_DZN]);
        K.a[3] = int(dev[0]->offF[NA_CZN]);
        K.a[4] = int(C->oLT);
        dev[0]->run(NHK_clcf,K);
    };

    T.match = [this,C,tab,par](int v, int w, int form)
    {
        if(clnf==0)
        return;
        {
        nhf_host_par K = par();
        K.n = int(clnf);
        K.a[0] = int(C->oLI+clm.off);
        K.a[1] = int(C->oLC);
        K.a[2] = int(C->oLD);
        K.a[3] = tab(v);
        dev[0]->run(NHK_cldif,K);
        }
        {
        nhf_host_par K = par();
        K.n = int(cla.n);
        K.form = form;
        K.a[0] = int(C->oLI+cla.off);
        K.a[1] = tab(w);
        K.a[2] = int(C->oLD);
        K.a[3] = int(dev[0]->offF[NA_DZN]);
        K.a[4] = int(C->oLT);
        dev[0]->run(NHK_cladd,K);
        }
    };

    T.faces = [this](){ lv_match(2); };
    T.state = [this](){ cl_state(); };
}

// the host, between the passes of the wetting and drying: the wet pattern (and the columns that changed) of the covered
// columns and of those around the grids, as nhflow_amr::si_nh_solve: the mean of the children, interpolated (etaI of the CPU
// objects as the field).  The hydrostatic columns (what 1) follow from the pattern of every grid, the same as on the CPU
void nhflow_device_mb::cl_around(int what)
{
    if(what!=0)
    return;

    const int ng = int(dev.size());
    const bool dp = dev[0]->bits==64;
    amr->sipgc = pgc;
    amr->rsipgc = pgc;

    // (the fills of the host for these patches, as nhflow_amr::si_nh_solve; after a regrid new ones)
    if(amr->rsi_layout!=amr->regrids || amr->rsi_ix.size()!=amr->P.size()+1)
    amr->rsi_setup();

    // (the covered columns take the mean of the children with an open face: the face coefficients of this step; before, those
    // the CPU objects had, zero without a CPU step)
    for(int n=0; n<ng; ++n)
    if(dp)
    {
    dev[n]->get<double>(NA_SAX,sm[n]->ax.V,dev[n]->NS);
    dev[n]->get<double>(NA_SAY,sm[n]->ay.V,dev[n]->NS);
    }
    else
    {
    dev[n]->get<float>(NA_SAX,sm[n]->ax.V,dev[n]->NS);
    dev[n]->get<float>(NA_SAY,sm[n]->ay.V,dev[n]->NS);
    }

    for(int f=0; f<2; ++f)
    {
        for(int n=0; n<ng; ++n)
        if(f==1 && dev[n]->csw.size()!=size_t(dev[n]->NS))
        return;

        auto pw = [&](int n, long q) -> double
        { return dp ? ((const double*)ar->F)[dev[n]->offF[NA_CPW]+q] : double(((const float*)ar->F)[dev[n]->offF[NA_CPW]+q]); };

        for(int n=0; n<ng; ++n)
        for(long q=0; q<dev[n]->NS; ++q)
        sm[n]->etaI.V[q] = f==0 ? (dev[n]->cown[q] ? pw(n,q) : 1.0) : (dev[n]->cown[q] ? double(dev[n]->csw[q]) : 0.0);

        amr->rsi_fill(7680,[&](int g) -> slice& { return amr->gsi(g)->etaI; });

        for(int n=0; n<ng; ++n)
        {
            lexer *q = lx[n];
            for(int i=0; i<q->knox; ++i)
            for(int j=0; j<q->knoy; ++j)
            {
                const long s = long(i-q->imin)*q->jmax + (j-q->jmin);
                if(q->flagslice4[s]<=0 || dev[n]->cown[s])
                continue;

                const double e = sm[n]->etaI.V[s];

                if(f==1)
                {
                dev[n]->csw[s] = e>0.5 ? 1 : 0;
                continue;
                }

                const double v = e>0.4 ? 1.0 : (e>1.0e-7 ? 1.0e-6 : 0.0);
                if(dp)
                ((double*)ar->F)[dev[n]->offF[NA_CPW]+s] = v;
                else
                ((float*)ar->F)[dev[n]->offF[NA_CPW]+s] = float(v);
            }
        }
    }
}
