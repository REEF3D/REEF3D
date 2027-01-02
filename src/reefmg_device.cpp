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

#include "reefmg_device.h"
#include "reefmg_device_kernels.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <cstdio>
#include <string>

//  ----------------------------------------------- V-cycle, every device

reefmg_device::reefmg_device()
{
    const char *vf=std::getenv("REEFMG_DEVICE_FLUSH");
    if(vf && vf[0]) vflush=std::atoi(vf);
    const char *ka=std::getenv("REEFMG_DEVICE_KAHEAD");
    if(ka && ka[0]) kahead=std::atoi(ka);
    const char *e=std::getenv("REEFMG_DEVICE_TAIL");
    if(e && e[0]) tailcols=std::atol(e);
    const char *g=std::getenv("REEFMG_DF_ITEMS");
    if(g && g[0]) dfg=std::max(256,std::min(RMG_DFGMAX,std::atoi(g)));
    const char *t=std::getenv("REEFMG_DEVICE_TILE");
    if(t && t[0]) tile=std::atoi(t);
    const char *tm=std::getenv("REEFMG_DEVICE_TILE_MIN");
    if(tm && tm[0]) tilemin=std::atol(tm);
    const char *sk=std::getenv("REEFMG_DEVICE_SKIP");
    if(sk && sk[0]) skip=std::atoi(sk);
    const char *hp=std::getenv("REEFMG_DEVICE_HALF_PROLONG");
    if(hp && hp[0]) halfpro=std::atoi(hp);
    const char *hr=std::getenv("REEFMG_DEVICE_HALF_RESIDUAL");
    if(hr && hr[0]) halfres=std::atoi(hr);
}

long reefmg_device::plan_levels(const std::vector<rmg_level_desc> &lv,int px,int py,bool half16)
{
    desc=lv; perx=px; pery=py; h16=half16;
    ualt.assign(lv.size(),0);
    tside.assign(lv.size(),0);
    lay.clear();
    lbase.assign(lv.size(),0);
    long o=0;
    for(size_t l=0;l<lv.size();++l)
    {
        lay.push_back(rmg_layout(lv[l].nx,lv[l].ny,lv[l].nz,h16,l==0 && lv[l].kry!=0,l==0 && lv[l].mf!=0,
                                 l==0 && lv[l].df!=0,l==0 && lv[l].ring!=0));
        if(l>0)
        {
            lbase[l]=o;
            o+=(lay[l].bytes+255)/256*256;
        }
    }
    return o;
}

rmg_kern::rmg_lp reefmg_device::lp(int l) const
{
    const rmg_level_desc &d=desc[l];
    rmg_kern::rmg_lp P;
    P.nx=d.nx; P.ny=d.ny; P.nz=d.nz; P.hh=lay[l].hh; P.si=lay[l].si; P.sk=(int)lay[l].sk;
    P.perx=perx; P.pery=pery; P.h16=h16? 1 : 0;
    return P;
}

rmg_kern::rmg_tp reefmg_device::tp(int l) const
{
    const rmg_level_desc &f=desc[l], &c=desc[l+1];
    rmg_kern::rmg_tp T;
    T.fnx=f.nx; T.fny=f.ny; T.nz=f.nz; T.fhh=lay[l].hh; T.fsi=lay[l].si; T.fsk=(int)lay[l].sk;
    T.cnx=c.nx; T.cny=c.ny; T.chh=lay[l+1].hh; T.csi=lay[l+1].si; T.csk=(int)lay[l+1].sk;
    T.rx=c.rx; T.ry=c.ry; T.perx=perx; T.pery=pery;
    T.pc=pcol; T.rc=(l==0)? rcol : -1;
    T.sd=sides>0? sides : 0;
    T.wx=(sides>=0 && l<(int)wlx.size())? wlx[l] : 0.5f;
    T.wy=(sides>=0 && l<(int)wly.size())? wly[l] : 0.5f;
    T.ed=(l==0)? edges : 0;
    return T;
}

void reefmg_device::set_sides(int mask)
{
    sides=(desc.empty() || desc[0].mf!=0 || perx || pery)? -1 : mask;
    wlx.assign(desc.size(),0.5f);
    wly.assign(desc.size(),0.5f);
    if(sides<0)
    return;

    //  the last coarse cell of a level that is halved: its first child of two
    for(size_t l=0;l+1<desc.size();++l)
    {
        const int nx=desc[l].nx, ny=desc[l].ny;
        const float *hx=(const float*)arr((int)l,RMG_HX), *hy=(const float*)arr((int)l,RMG_HY);
        if(desc[l+1].rx==2 && nx%2==0) wlx[l]=hx[nx-1]/(hx[nx-1]+hx[nx]);
        if(desc[l+1].ry==2 && ny%2==0) wly[l]=hy[ny-1]/(hy[ny-1]+hy[ny]);
    }
}

int reefmg_device::tail_level(int nuse) const
{
    const int maxlev=12;    // rmg_tail::L
    int lt=nuse;
    if(tailcols<0)
    return lt;
    for(int l=nuse-1;l>=1 && nuse-l<=maxlev;--l)
    {
        const long cols=(long)desc[l].nx*lay[l].hh;
        if(cols<=tailcols && lbase[nuse-1]+lay[nuse-1].bytes-lbase[l]<2147483647L) lt=l;
        else break;
    }
    if(lt==nuse && nuse>=2 && (long)desc[nuse-1].nx*lay[nuse-1].hh<=4096)
    lt=nuse-1;
    return lt;
}

void reefmg_device::tail_params(int lt,int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,rmg_kern::rmg_tail &X) const
{
    std::memset(&X,0,sizeof(X));
    X.nlev=nuse-lt;
    X.pre=pre; X.post=post;
    X.dpre =(sweepstyle==1)?2:0;
    X.dpost=(sweepstyle==1)?2:1;
    X.csweeps=coarse_sweeps;
    X.pcol=prolong_colour(post,X.dpost);
    for(int l=lt;l<nuse;++l)
    {
        rmg_kern::rmg_tlv &V=X.L[l-lt];
        V.P=lp(l);
        if(l+1<nuse) V.T=tp(l);
        const long b=lbase[l]-lbase[lt];
        const long *o=lay[l].off;
        V.of=(int)(b+o[RMG_F]);   V.ou=(int)(b+o[RMG_U]);   V.op=(int)(b+o[RMG_P]);
        V.on=(int)(b+o[RMG_N]);   V.os=(int)(b+o[RMG_S]);   V.ow=(int)(b+o[RMG_W]);
        V.oe=(int)(b+o[RMG_E]);   V.ot=(int)(b+o[RMG_T]);   V.ob=(int)(b+o[RMG_B]);
        V.otc=(int)(b+o[RMG_TC]); V.oti=(int)(b+o[RMG_TI]); V.oact=(int)(b+o[RMG_ACT]);
        V.ohn=(int)(b+o[RMG_HN]); V.ohs=(int)(b+o[RMG_HS]); V.ohw=(int)(b+o[RMG_HW]);
        V.ohe=(int)(b+o[RMG_HE]); V.ohb=(int)(b+o[RMG_HB]); V.ohc=(int)(b+o[RMG_HC]);
    }
}

void reefmg_device::coarsen(int nuse)
{
    for(int l=0;l+1<nuse;++l)
    k_coarsen(l);

    for(int l=0;l<nuse;++l)
    k_factor(l);
}

//  line_zebra_t: colour 0 then 1, or 1 then 0 for dir 1; the periodic halo
//  before every half-sweep (the exchange of reefmg_core::halo).  from_zero:
//  u is to be taken as zero - the first half-sweep neither reads nor needs
//  the other colour and sets it to zero.
void reefmg_device::smooth(int l,int sweeps,int dir,bool from_zero,bool skip_first)
{
    const bool per=(perx || pery);
    for(int sw=0;sw<sweeps;++sw)
    for(int h=0;h<2;++h)
    {
        if(skip_first && sw==0 && h==0)
        continue;
        const bool z=(from_zero && sw==0 && h==0);
        if(per && !z) k_wrap(l,RMG_U);
        k_smooth(l,(dir==1)? 1-h : h,z? 1 : 0);
    }
}

//  the tail step by step: the V-cycle from level lt, recursively
void reefmg_device::k_tail(int lt,int nuse,int pre,int post,int sweepstyle,int coarse_sweeps)
{
    const int t=tail0;
    tail0=-1;
    cycle(lt,nuse,pre,post,sweepstyle,coarse_sweeps);
    tail0=t;
}

//  The tiled smoothing (see set_tile): the halo H of a tile is what its last half-sweep and the residual need
//  (half-sweep s of n is done up to the distance n-1-s from the tile, +1 in mode 0 for the residual; the first
//  reads one column further unless it starts from zero); the region of W x W columns, every layer, in 32 kB of
//  threadgroup memory and at most 1024 work items; the tile side even (2 x 2 fine columns per coarse one).
bool reefmg_device::tile_plan(int l,int nuse,int n,int col,bool zero,int mode,rmg_kern::rmg_tile &X) const
{
    if(tile==0 || sides>=0 || n<=0 || l+1>=nuse || perx || pery || kgate>=0)
    return false;
    const rmg_level_desc &d=desc[l], &c=desc[l+1];
    if(c.rx!=2 || c.ry!=2 || (long)d.nx*d.ny<tilemin || cols(l))
    return false;
    const int H=(mode==0)? (zero? n : n+1) : n;
    int W=(int)std::sqrt(32768.0/(4.0*d.nz));
    if(W>32) W=32;
    const int TT=(W-2*H)&~1;
    if(TT<8)
    return false;
    std::memset(&X,0,sizeof(X));
    X.P=lp(l);
    X.T=tp(l);
    X.TT=TT;
    X.H=H;
    X.W=TT+2*H;
    X.n=n;
    X.col=col;
    X.zero=zero? 1 : 0;
    X.mode=mode;
    X.mf=(l==0)? desc[0].mf : 0;
    return true;
}

std::string reefmg_device::tile_info() const
{
    int l0=-1, l1=-1;
    std::string sides;
    for(int l=0;l<(int)tside.size();++l)
    if(tside[l]>0)
    {
        if(l0<0) l0=l;
        l1=l;
        sides+=(sides.empty()? "" : ", ")+std::to_string(tside[l]);
    }
    if(l0<0)
    return "";
    char b[160];
    std::snprintf(b,sizeof(b),"  tiled smoothing: level%s %d%s%s (tiles of %s columns a side)",l1>l0? "s" : "",l0,
                  l1>l0? "-" : "",l1>l0? std::to_string(l1).c_str() : "",sides.c_str());
    return b;
}

void reefmg_device::tile_run(int l,const rmg_kern::rmg_tile &X)
{
    const int cur=amap(l,RMG_U);
    const int base=(l==0)? ua : RMG_U;
    k_tile(l,X,cur,cur==RMG_U2? base : RMG_U2);
    ualt[l]^=1;
}

//  The residual is computed inside the restriction (k_restrict), so it is
//  never stored; the periodic halo of u first.
void reefmg_device::cycle(int l,int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,bool from_zero,
                          bool skip_first)
{
    if(l==tail0 && l>0)
    {
        k_tail(l,nuse,pre,post,sweepstyle,coarse_sweeps);
        return;
    }
    if(l==nuse-1)
    {
        if(from_zero) k_zero(l,RMG_U);
        smooth(l,coarse_sweeps,2);
        return;
    }

    const int dpre =(sweepstyle==1)?2:0;
    const int dpost=(sweepstyle==1)?2:1;

    //  tiled: both launches or neither (u back in its own array after the V-cycle). The pre-smoothing of a
    //  coarse level starts from the u = 0 of the restriction: from zero as well.
    int npre=0, cpre=0, npost=0, cpost=0;
    for(int sw=0;sw<pre;++sw)
    for(int h=0;h<2;++h)
    if(!(skip_first && sw==0 && h==0))
    {
        cpre|=((dpre==1)? 1-h : h)<<npre;
        ++npre;
    }
    for(int sw=0;sw<post;++sw)
    for(int h=0;h<2;++h)
    {
        cpost|=((dpost==1)? 1-h : h)<<npost;
        ++npost;
    }
    rmg_kern::rmg_tile X0, X1;
    const bool zero=(from_zero || l>0) && !skip_first;
    const bool tiled=(npre<=30 && npost<=30 && ualt[l]==0
                      && tile_plan(l,nuse,npre,cpre,zero,0,X0) && tile_plan(l,nuse,npost,cpost,false,1,X1));
    tside[l]=tiled? X0.TT : 0;

    if(tiled)
    {
        //  the half residual of the plain path below (the tiles prolong at every cell: their one launch reads u
        //  once in any case)
        X0.T.rc=(halfres!=0 && l==0 && npre>0)? ((cpre>>(npre-1))&1) : -1;
        tile_run(l,X0);
        cycle(l+1,nuse,pre,post,sweepstyle,coarse_sweeps);
        tile_run(l,X1);
        return;
    }

    if(from_zero && pre==0) k_zero(l,RMG_U);
    smooth(l,pre,dpre,from_zero && pre>0,skip_first);
    if(perx || pery) k_wrap(l,RMG_U);
    //  the residual of the colour smoothed last is the round-off of its column solves: the regular columns of
    //  level 0 (N 27, the same couplings in the smoother and in the residual) leave it out (set_half_residual)
    rcol=(halfres!=0 && l==0 && npre>0)? ((dpre==1)? 0 : 1) : -1;
    k_restrict(l);
    rcol=-1;
    cycle(l+1,nuse,pre,post,sweepstyle,coarse_sweeps);
    //  the first post-smoothing half-sweep writes its colour without reading it: the correction is prolonged
    //  onto the other colour only (set_half_prolong; the same u after the half-sweep, bit for bit)
    pcol=prolong_colour(post,dpost);
    k_prolong(l);
    pcol=-1;
    smooth(l,post,dpost);
}

//  the colour rmg_prolong writes: the one the first post-smoothing half-sweep (colour 1 with dpost 1, else 0)
//  reads; -1 every cell (no post-smoothing, or switched off)
int reefmg_device::prolong_colour(int post,int dpost) const
{
    if(halfpro==0 || post<=0)
    return -1;
    return (dpost==1)? 0 : 1;
}

//  u(0) from zero: the first pre-smoothing half-sweep starts from u = 0 and
//  replaces zeroing it; further cycles start from the result
void reefmg_device::vcycle(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle)
{
    tail0=tail_level(nuse);
    //  see set_skip: the last post-smoothing half-sweep of level 0 and the first pre-smoothing one
    const int dpre =(sweepstyle==1)?2:0;
    const int dpost=(sweepstyle==1)?2:1;
    const int lastpost=(dpost==1)? 0 : 1, firstpre=(dpre==1)? 1 : 0;
    const bool sk=(skip!=0 && pre>0 && post>0 && nuse>1 && tail0!=0 && lastpost==firstpre);
    for(int c=0;c<std::max(ncycle,1);++c)
    cycle(0,nuse,pre,post,sweepstyle,coarse_sweeps,c==0,c>0 && sk);
    tail0=-1;
    nvc+=std::max(ncycle,1);
    if(vflush!=0) flush();
}

//  ------------------------------------------- Krylov solve, every device

void reefmg_device::kprecond(int x,int y,int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle)
{
    fa=x; ua=y;
    vcycle(nuse,pre,post,sweepstyle,coarse_sweeps,ncycle);
    fa=RMG_F; ua=RMG_U;
    //  the operator reads the halo of y
    if(perx || pery) k_wrap(0,y);
}

bool reefmg_device::kdots(double &d1,double &d2)
{
    std::string err;
    d1=d2=0.0;
    if(!sync(err))
    return false;
    const float *p=(const float*)arr(0,RMG_KD);
    for(int t=0;t<RMG_DOTG;++t)
    {
        d1+=p[t];
        d2+=p[RMG_DOTG+t];
    }
    return true;
}

//  BiCGStab of reefmg_core::solve in single precision on the device's fine
//  operator, right-preconditioned by the V-cycle: x in RMG_U, s in RMG_KR.
//  The shadow residual is f itself (r0 = f, x0 = 0, and f is not changed),
//  r is first formed as s = f - alpha v and x first set at its first update,
//  and the dot products of the new s and r come with their updates
//  (k_axpy3_dot).  A failed device stops the iteration; the caller's sync
//  reports it.
int reefmg_device::krylov(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle,
                          double tol,int maxit,double &relres)
{
    const int R=RMG_KR, H=RMG_F, P=RMG_KP, V=RMG_KV, Y=RMG_KY, Z=RMG_KZ, T=RMG_KT;
    relres=1.0;
    bool xset=false;    // x (RMG_U) written

    k_dot2(0,RMG_F,RMG_F,RMG_F,RMG_F);
    double bb,dum;
    if(!kdots(bb,dum)) return 0;
    if(!(bb>0.0))
    {
        k_axpy3(0,RMG_U,0.0f,RMG_F,0.0f,RMG_F,0.0f);
        relres=0.0;
        return 0;
    }
    const double bn=std::sqrt(bb);

    double rho=1.0,alpha=1.0,omega=1.0,rho1=bb,rn=bn;
    int it=0;

    while(rn/bn>tol && it<maxit)
    {
        if(std::fabs(rho1)<1.0e-300) break;

        //  p = r, or r + beta (p - omega v); r = f at the start
        if(it==0)
        k_axpy3(0,P,0.0f,RMG_F,1.0f,RMG_F,0.0f);
        else
        {
            const double beta=(rho1/rho)*(alpha/omega);
            k_axpy3(0,P,(float)beta,R,1.0f,V,(float)(-beta*omega));
        }
        rho=rho1;

        kprecond(P,Y,nuse,pre,post,sweepstyle,coarse_sweeps,ncycle);
        k_apply(0,-1,Y,V);
        k_dot2(0,H,V,H,V);
        double den;
        if(!kdots(den,dum)) break;
        if(std::fabs(den)<1.0e-300) break;
        alpha=rho/den;

        //  s = r - alpha v, |s|^2
        if(it==0)
        k_axpy3_dot(0,R,0.0f,RMG_F,1.0f,V,(float)(-alpha),R);
        else
        k_axpy3_dot(0,R,1.0f,V,(float)(-alpha),V,0.0f,R);
        double ss;
        if(!kdots(ss,dum)) break;
        const double sn=std::sqrt(std::max(ss,0.0));
        if(sn/bn<=tol)
        {
            k_axpy3(0,RMG_U,xset? 1.0f : 0.0f,Y,(float)alpha,Y,0.0f);
            xset=true;
            rn=sn;
            ++it;
            break;
        }

        kprecond(R,Z,nuse,pre,post,sweepstyle,coarse_sweeps,ncycle);
        k_apply(0,-1,Z,T);
        k_dot2(0,T,T,T,R);
        double tt,ts;
        if(!kdots(tt,ts)) break;
        omega=(tt>0.0)? ts/tt : 0.0;

        //  x += alpha y + omega z;  r = s - omega t, |r|^2 and (rhat,r)
        k_axpy3(0,RMG_U,xset? 1.0f : 0.0f,Y,(float)alpha,Z,(float)omega);
        xset=true;
        k_axpy3_dot(0,R,1.0f,T,(float)(-omega),T,0.0f,H);
        double rr;
        if(!kdots(rr,rho1)) break;
        rn=std::sqrt(std::max(rr,0.0));
        ++it;

        if(std::fabs(omega)<1.0e-300) break;
    }

    if(!xset)
    k_axpy3(0,RMG_U,0.0f,RMG_F,0.0f,RMG_F,0.0f);

    relres=rn/bn;
    return it;
}

//  The gate of krylov_gpu (the reference device runs a kernel when it is queued: the scalar is current)
bool reefmg_device::gated()
{
    if(kgate<0)
    return false;
    const float *ks=(gsel==1)? df_scalars() : (const float*)mst->arr(0,RMG_KD)+2*RMG_DOTG;
    return ks[kgate]==0.0f;
}

//  krylov() with the scalars and the stop on the device (see reefmg_device.h): x in RMG_U, s and r in RMG_KR,
//  the shadow residual RMG_F
double reefmg_device::krylov_start()
{
    if(desc.empty() || !desc[0].kry)
    return 0.0;
    return (double)((const float*)arr(0,RMG_KD))[2*RMG_DOTG+rmg_kern::RMG_KS_BN];
}

const float* reefmg_device::krylov_done()
{
    return (const float*)arr(0,RMG_KD)+2*RMG_DOTG+rmg_kern::RMG_KS_DONE;
}

const float* reefmg_device::krylov_norm()
{
    return (const float*)arr(0,RMG_KD)+2*RMG_DOTG+rmg_kern::RMG_KS_RN;
}

//  iteration q of krylov_gpu with method 1 (see set_method): three places for the directions y and v, in turn
void reefmg_device::queue_min(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle,int q)
{
    using namespace rmg_kern;
    const int YS[3]={RMG_KY,RMG_KP,RMG_KZ}, VS[3]={RMG_KV,RMG_KT,RMG_U2};
    const int R=RMG_KR, first=(q==0)? 1 : 0;
    const int Y=YS[q%3], V=VS[q%3];

    //  y = V r, v = A y
    kgate=RMG_KS_RUN;
    kprecond(first? RMG_F : R,Y,nuse,pre,post,sweepstyle,coarse_sweeps,ncycle);
    k_apply(0,-1,Y,V);

    //  without the last two directions (the second iteration: the last one); (v,v) and (v,r)
    if(first)
    k_dot2(0,V,V,V,RMG_F);
    else
    {
        const int l1=(q+2)%3, l2=(q>1)? (q+1)%3 : l1;
        k_dot2(0,V,VS[l1],V,VS[l2]);
        kgate=-1;
        k_kred(RMG_KOP_MB,q==1? 1 : 0,0.0f,0.0f,false);
        kgate=RMG_KS_RUN;
        k_axpy3k(0,Y,YS[l1],YS[l2],RMG_KS_CP);
        k_axpy3k_dot(0,V,VS[l1],VS[l2],R,RMG_KS_CP);
    }
    kgate=-1;
    k_kred(RMG_KOP_MA,first,0.0f,0.0f,false);

    //  x += alpha y, r -= alpha v, |r|^2
    kgate=RMG_KS_RUN;
    k_axpy3k(0,RMG_U,Y,Y,RMG_KS_CX);
    if(first)
    k_axpy3k_dot(0,R,RMG_F,V,R,RMG_KS_CR);
    else
    k_axpy3k_dot(0,R,V,V,R,RMG_KS_CR);
    kgate=-1;
    k_kred(RMG_KOP_MR,0,0.0f,0.0f,false);
}

void reefmg_device::start_from(const std::function<void(float*)> &x0)
{
    using namespace rmg_kern;
    x0((float*)arr(0,RMG_KY));
    kgate=-1;
    k_axpy3(0,RMG_KT,0.0f,RMG_F,1.0f,RMG_F,0.0f);
    k_apply(0,-1,RMG_KY,RMG_KV);
    k_axpy3(0,RMG_F,1.0f,RMG_KV,-1.0f,RMG_KV,0.0f);
}

int reefmg_device::krylov_gpu(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle,
                              double tol,int maxit,double &relres)
{
    using namespace rmg_kern;
    //  (periodic sides: the halo of y and z is copied in every iteration queued, also in one that does nothing)
    if(desc.empty() || desc[0].mf || !desc[0].kry)
    return krylov(nuse,pre,post,sweepstyle,coarse_sweeps,ncycle,tol,maxit,relres);

    const int R=RMG_KR, H=RMG_F, P=RMG_KP, V=RMG_KV, Y=RMG_KY, Z=RMG_KZ, T=RMG_KT;
    relres=1.0;

    kgate=-1;
    k_axpy3(0,RMG_U,0.0f,RMG_F,0.0f,RMG_F,0.0f);
    k_dot2(0,RMG_F,RMG_F,kfloor>0.0f ? kfarr : RMG_F,kfloor>0.0f ? kfarr : RMG_F);
    k_kred(RMG_KOP_INIT,1,(float)tol,(float)maxit,true);

    const float *ks=(const float*)arr(0,RMG_KD)+2*RMG_DOTG;
    int q=0;
    int nb=std::max(kbatch,1);
    int it=0;
    float rn=0.0f, bn=0.0f;
    long mlast=0, mprev=0;      // the marks of the last iteration queued and of the one before

    while(true)
    {
        for(int b=0;b<nb && q<maxit;++b,++q)
        {
            const int first=(q==0)? 1 : 0;

            if(kmethod==1 && sides>=0)
            {
                queue_min(nuse,pre,post,sweepstyle,coarse_sweeps,ncycle,q);
                if(kahead!=0)
                {
                mprev=mlast;
                mlast=mark();
                }
                continue;
            }

            //  p = r, or r + beta (p - omega v) (beta from RMG_KOP_BEGIN after RMG_KOP_INIT or RMG_KOP_R)
            kgate=RMG_KS_RUN;
            if(first)
            k_axpy3k(0,P,RMG_F,RMG_F,RMG_KS_CP);
            else
            k_axpy3k(0,P,R,V,RMG_KS_CP);

            //  y = V p, v = A y, alpha = rho / (rhat, v)
            kprecond(P,Y,nuse,pre,post,sweepstyle,coarse_sweeps,ncycle);
            k_apply(0,-1,Y,V);
            k_dot2(0,H,V,H,V);
            kgate=-1;
            k_kred(RMG_KOP_ALPHA,first,0.0f,0.0f,false);

            //  s = r - alpha v, |s|^2
            kgate=RMG_KS_RUN;
            if(first)
            k_axpy3k_dot(0,R,RMG_F,V,R,RMG_KS_CS);
            else
            k_axpy3k_dot(0,R,V,V,R,RMG_KS_CS);
            kgate=-1;
            k_kred(RMG_KOP_S,first,0.0f,0.0f,false);

            //  z = V s, t = A z, omega = (t,s) / (t,t)
            //  (with kahead the command buffer goes at the end of the iteration, not after this V-cycle too)
            kgate=RMG_KS_RUN2;
            {
            const int vf=vflush;
            if(kahead!=0)
            vflush=0;
            kprecond(R,Z,nuse,pre,post,sweepstyle,coarse_sweeps,ncycle);
            vflush=vf;
            }
            k_apply(0,-1,Z,T);
            k_dot2(0,T,T,T,R);
            kgate=-1;
            k_kred(RMG_KOP_OMEGA,first,0.0f,0.0f,false);

            //  x += alpha y + omega z; r = s - omega t, |r|^2, (rhat, r)
            kgate=RMG_KS_RUN;
            k_axpy3k(0,RMG_U,Y,Z,RMG_KS_CX);
            kgate=RMG_KS_RUN2;
            k_axpy3k_dot(0,R,T,T,H,RMG_KS_CR);
            kgate=-1;
            k_kred(RMG_KOP_R,0,0.0f,0.0f,true);

            if(kahead!=0)
            {
            mprev=mlast;
            mlast=mark();
            }
        }

        //  while the last iteration runs: the residual after the one before it. If its mean reduction does not take it
        //  below the stop, one more iteration right away, so the device does not idle for a wait. A wrong guess costs
        //  a gated iteration or a wait, never the result: the stop is the device's (the scalars read here may be those
        //  of the iteration that runs)
        if(kahead!=0 && q>=2 && q<maxit)
        {
            wait_mark(mprev);
            const float d1=ks[RMG_KS_DONE], i1=ks[RMG_KS_IT], b1=ks[RMG_KS_BN];
            const double r1=(b1>0.0f)? (double)ks[RMG_KS_RN]/(double)b1 : 0.0;

            if(d1==0.0f && i1>=1.0f && r1>0.0 && r1<1.0 && r1*std::pow(r1,1.0/(double)i1)>(double)ks[RMG_KS_TOL])
            {
                nb=1;
                continue;
            }
        }

        if(kafter)
        {
            flush();
            kafter();
        }

        std::string err;
        ++npoll;
        if(!sync(err))
        break;

        it=(int)ks[RMG_KS_IT];
        rn=ks[RMG_KS_RN];
        bn=ks[RMG_KS_BN];
        const float done=ks[RMG_KS_DONE];

        if(done!=0.0f || it>=maxit || q>=maxit || !(rn/bn>(float)tol))
        break;

        nb=1;
    }

    kgate=-1;
    kbatch=std::max(it,1);
    nkq+=q;
    relres=(bn>0.0f)? (double)rn/(double)bn : 0.0;
    return it;
}

//  ------------------------------- the outer iteration in double-float (N 28)

rmg_kern::rmg_dfp reefmg_device::dfp(int mode,double a,double b) const
{
    rmg_kern::rmg_dfp P;
    P.nx=desc[0].nx; P.ny=desc[0].ny; P.nz=desc[0].nz;
    P.hh=lay[0].hh; P.si=lay[0].si; P.sk=(int)lay[0].sk;
    P.n=(int)(lay[0].sk*desc[0].nz);
    P.g=dfg;
    P.mode=mode;
    P.ah=(float)a; P.al=(float)(a-(double)P.ah);
    P.bh=(float)b; P.bl=(float)(b-(double)P.bh);
    P.sc=dfsc;
    P.pad=0;
    return P;
}

int reefmg_device::outer_df_gpu(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle,
                                double tol,int maxit,double &relres,double &bn)
{
    using namespace rmg_kern;
    relres=1.0;
    bn=0.0;

    gsel=1;
    kgate=-1;
    dfsc=1;
    k_df_resid();
    k_df_step(RMG_DFOP_INIT,0,std::fabs(tol),tol<0.0? 1 : 0,maxit);

    const float *s=df_scalars();
    int q=0;
    int nb=std::max(dfbatch,1);
    int it=0;
    bool ok=true;

    while(true)
    {
        for(int b=0;b<nb && q<maxit;++b,++q)
        {
            const int first=(q==0)? 1 : 0;

            //  p = r at the start (k_df_resid wrote it), then r + beta (p - omega v)
            kgate=-1;
            k_df_step(RMG_DFOP_BEGIN,first,0.0,0,0);
            kgate=RMG_DFS_RUN;
            if(!first)
            k_df_p(0.0,0.0);

            //  y = V p, v = A y, alpha = rho / (rhat, v)
            kprecond(RMG_DP,RMG_DY,nuse,pre,post,sweepstyle,coarse_sweeps,ncycle);
            k_df_apply(RMG_DY,RMG_DV,0);
            kgate=-1;
            k_df_step(RMG_DFOP_ALPHA,first,0.0,0,0);

            //  s = r - alpha v, |s|^2
            kgate=RMG_DFS_RUN;
            k_df_supd(0.0);
            kgate=-1;
            k_df_step(RMG_DFOP_S,first,0.0,0,0);

            //  z = V s, t = A z, omega = (t,s) / (t,t)
            kgate=RMG_DFS_RUN2;
            kprecond(RMG_DS,RMG_DZ,nuse,pre,post,sweepstyle,coarse_sweeps,ncycle);
            k_df_apply(RMG_DZ,RMG_DT,1);
            kgate=-1;
            k_df_step(RMG_DFOP_OMEGA,first,0.0,0,0);

            //  x += alpha y + omega z, r = s - omega t, |r|^2, (rhat, r) (x += alpha y where s converged)
            kgate=RMG_DFS_RUN;
            k_df_xr(0.0,0.0,1);
            kgate=-1;
            k_df_step(RMG_DFOP_R,first,0.0,0,0);
        }

        std::string err;
        ++npoll;
        if(!sync(err))
        {
            ok=false;
            break;
        }

        it=(int)s[RMG_DFS_IT];
        const float done=s[RMG_DFS_DONE];

        if(done!=0.0f || it>=maxit || q>=maxit)
        break;

        nb=1;
    }

    kgate=-1;
    dfsc=0;
    gsel=0;

    if(!ok)
    return -1;

    const double bb=(double)s[RMG_DFS_BN2]+(double)s[RMG_DFS_BN2+1];
    const double rr=(double)s[RMG_DFS_RN2]+(double)s[RMG_DFS_RN2+1];

    if(!(bb>0.0))
    {
        relres=0.0;
        return 0;
    }

    bn=std::sqrt(bb);
    relres=std::sqrt(std::max(rr,0.0)/bb);
    r0rel=std::sqrt(std::max((double)s[RMG_DFS_R02]+(double)s[RMG_DFS_R02+1],0.0)/bb);
    lastapp=2*it-((s[RMG_DFS_HALF]!=0.0f && it>0)? 1 : 0);
    dfbatch=std::max(it,1);
    nkq+=q;
    nouter+=it;
    return it;
}

bool reefmg_device::dfdots(double &d1,double &d2)
{
    std::string err;
    d1=d2=0.0;
    if(!sync(err))
    return false;
    const float *p=(const float*)arr(0,RMG_DD);
    //  part[t] and part[g+t], g = dfg work items (rmg_kern::rmg_df_resid ..)
    const float *q=p+2*(long)dfg;
    double a0=0.0,a1=0.0,b0=0.0,b1=0.0;
    int t=0;
    for(;t+1<dfg;t+=2)
    {
        a0+=(double)p[2*t]+(double)p[2*t+1];
        a1+=(double)p[2*t+2]+(double)p[2*t+3];
        b0+=(double)q[2*t]+(double)q[2*t+1];
        b1+=(double)q[2*t+2]+(double)q[2*t+3];
    }
    for(;t<dfg;++t)
    {
        a0+=(double)p[2*t]+(double)p[2*t+1];
        b0+=(double)q[2*t]+(double)q[2*t+1];
    }
    d1=a0+a1;
    d2=b0+b1;
    return true;
}

//  BiCGStab of reefmg_core::solve, the same steps and scalars, on the device: y = V p and
//  z = V s by the V-cycle on the single-precision p and s (RMG_DP, RMG_DS into RMG_DY,
//  RMG_DZ), the products A y, A z and the updates of x and r in double-float.  The shadow
//  residual is r0 rounded to single (its accuracy only steers the iteration).
int reefmg_device::outer_df(int nuse,int pre,int post,int sweepstyle,int coarse_sweeps,int ncycle,
                            double tol,int maxit,double &relres,double &bn)
{
    relres=1.0;
    bn=0.0;

    k_df_resid();
    double bb,rr;
    if(!dfdots(bb,rr)) return -1;
    if(!(bb>0.0))
    {
        relres=0.0;
        return 0;
    }
    bn=std::sqrt(bb);

    double rn=std::sqrt(std::max(rr,0.0));
    if(tol<0.0) tol=-tol*rn/bn;
    r0rel=rn/bn;
    lastapp=0;

    double rho=1.0,alpha=1.0,omega=1.0,rho1=rr;
    int it=0;

    while(rn/bn>tol && it<maxit)
    {
        if(std::fabs(rho1)<1.0e-300) break;

        //  p = r at the start (k_df_resid wrote it)
        if(it>0)
        k_df_p((rho1/rho)*(alpha/omega),omega);
        rho=rho1;

        kprecond(RMG_DP,RMG_DY,nuse,pre,post,sweepstyle,coarse_sweeps,ncycle);
        k_df_apply(RMG_DY,RMG_DV,0);
        double den,dum;
        if(!dfdots(den,dum)) return -1;
        if(std::fabs(den)<1.0e-300) break;
        alpha=rho/den;

        //  s = r - alpha v, |s|^2
        k_df_supd(alpha);
        double ss;
        if(!dfdots(ss,dum)) return -1;
        const double sn=std::sqrt(std::max(ss,0.0));
        ++lastapp;
        if(sn/bn<=tol)
        {
            k_df_xr(alpha,0.0,0);
            rn=sn;
            ++it;
            break;
        }

        kprecond(RMG_DS,RMG_DZ,nuse,pre,post,sweepstyle,coarse_sweeps,ncycle);
        ++lastapp;
        k_df_apply(RMG_DZ,RMG_DT,1);
        double tt,ts;
        if(!dfdots(tt,ts)) return -1;
        omega=(tt>0.0)? ts/tt : 0.0;

        //  x += alpha y + omega z;  r = s - omega t, |r|^2 and (rhat,r)
        k_df_xr(alpha,omega,1);
        double r2;
        if(!dfdots(r2,rho1)) return -1;
        rn=std::sqrt(std::max(r2,0.0));
        ++it;

        if(std::fabs(omega)<1.0e-300) break;
    }

    //  the last x update queued (the half-step exit) is completed by the caller's sync
    nouter+=it;
    relres=rn/bn;
    return it;
}

//  ------------------------------------------------------ reference device
//  The kernels of reefmg_device_kernels.h in plain loops, one work item
//  after the other: exactly the code the GPU executes, in single precision,
//  so it tests the device path - layout, transfers, coarsening, the host side
//  in reefmg_core - on any machine.  Not meant to be fast.
namespace
{
    class reefmg_device_ref final : public reefmg_device
    {
    public:
        ~reefmg_device_ref() override
        {
            release();
        }

        std::string name() const override {return "reference device (CPU, single threaded)";}

        bool build(const std::vector<rmg_level_desc> &lv,int px,int py,bool half16,void *ext0,std::string &err) override
        {
            release();
            const long nb=plan_levels(lv,px,py,half16);
            for(size_t l=0;l<lv.size();++l)
            if(lay[l].sk*lv[l].nz>=2147483647L)
            {
                err="level too large for 32-bit indexing";
                return false;
            }
            base.assign(lv.size(),0);
            if(ext0)
            base[0]=(char*)ext0;
            else
            {
                own0=(char*)std::calloc((size_t)lay[0].bytes,1);
                if(!own0){err="out of memory"; return false;}
                base[0]=own0;
            }
            if(nb>0)
            {
                block=(char*)std::calloc((size_t)nb,1);
                if(!block){err="out of memory"; return false;}
                for(size_t l=1;l<lv.size();++l) base[l]=block+lbase[l];
            }
            blockbytes=nb;
            return true;
        }

        void* arr(int l,int a) override
        {
            return base[l]+lay[l].off[a];
        }

        bool sync(std::string &) override {return true;}

        void join(reefmg_device *m) override {mst=m;}

        void* aux(int id,long bytes) override
        {
            if(id<(int)auxp.size() && auxp[id]) return auxp[id];
            if(id>=(int)auxm.size()) auxm.resize(id+1);
            if((long)auxm[id].size()<bytes) auxm[id].assign((size_t)bytes,0);
            return auxm[id].data();
        }

        bool aux_use(int id,void *p,long) override
        {
            if(id>=(int)auxp.size()) auxp.resize(id+1,nullptr);
            auxp[id]=(char*)p;
            return true;
        }

        long memory_bytes() const override
        {
            return blockbytes+(own0? lay[0].bytes : 0);
        }

    protected:
        //  the arrays of the kernels: f and u of level 0 through amap()
        float* F(int l,int a){return (float*)arr(l,amap(l,a));}
        char* X(int id,long o){return (char*)aux(id,0)+o;}
        rmg_kern::rmg_h* H(int l,int a){return (rmg_kern::rmg_h*)arr(l,a);}
        unsigned char* A(int l){return (unsigned char*)arr(l,RMG_ACT);}
        //  the numbers of the regular columns and the layers of level 0 (desc mf, set_columns)
        float* MC(){return cols(0)? (float*)X(colid,cold.mc) : F(0,RMG_MC);}
        float* ML(){return cols(0)? (float*)X(colid,cold.ml) : F(0,RMG_ML);}

        //  the grids of reefmg_device_kernels.h: (m, row-colour, layer)
        void k_smooth(int l,int colour,int zero) override
        {
            if(gated()) return;
            const rmg_kern::rmg_lp P=lp(l);
            if(l==0 && (desc[0].mf || cols(0)))
            {
                for(int i=0;i<P.nx;++i)
                for(int m=0;m<P.hh;++m)
                rmg_kern::rmg_smooth_mf(P,colour,m,i,zero,F(l,RMG_F),F(l,RMG_U),H(l,RMG_HN),H(l,RMG_HS),
                                        H(l,RMG_HW),H(l,RMG_HE),H(l,RMG_HB),H(l,RMG_HC),F(l,RMG_TI),A(l),
                                        F(l,RMG_N),F(l,RMG_S),F(l,RMG_W),F(l,RMG_E),F(l,RMG_B),F(l,RMG_TC),
                                        MC(),ML());
                return;
            }
            for(int i=0;i<P.nx;++i)
            for(int m=0;m<P.hh;++m)
            if(h16)
            rmg_kern::rmg_smooth_h(P,colour,m,i,zero,F(l,RMG_F),F(l,RMG_U),H(l,RMG_HN),H(l,RMG_HS),
                                   H(l,RMG_HW),H(l,RMG_HE),H(l,RMG_HB),H(l,RMG_HC),F(l,RMG_TI),A(l));
            else
            rmg_kern::rmg_smooth(P,colour,m,i,zero,F(l,RMG_F),F(l,RMG_U),F(l,RMG_N),F(l,RMG_S),
                                 F(l,RMG_W),F(l,RMG_E),F(l,RMG_B),F(l,RMG_TC),F(l,RMG_TI),A(l));
        }

        //  rmg_tile_run, one work item per tile doing all of it, the tiles one after the other
        void k_tile(int l,const rmg_kern::rmg_tile &X,int uin,int uout) override
        {
            if(gated()) return;
            const int ntx=(X.P.nx+X.TT-1)/X.TT, nty=(X.P.ny+X.TT-1)/X.TT;
            std::vector<float> U((size_t)X.W*X.W*X.P.nz);
            const bool mf=(l==0 && desc[0].mf);
            float *mc=F(l,mf? RMG_MC : RMG_P), *ml=F(l,mf? RMG_ML : RMG_P);
            for(int gy=0;gy<nty;++gy)
            for(int gx=0;gx<ntx;++gx)
            rmg_kern::rmg_tile_run(X,gx,gy,0u,1u,U.data(),F(l,RMG_F),(float*)arr(l,uin),(float*)arr(l,uout),
                                   H(l,RMG_HN),H(l,RMG_HS),H(l,RMG_HW),H(l,RMG_HE),H(l,RMG_HB),H(l,RMG_HC),
                                   F(l,RMG_TI),A(l),F(l,RMG_P),F(l,RMG_N),F(l,RMG_S),F(l,RMG_W),F(l,RMG_E),
                                   F(l,RMG_T),F(l,RMG_B),F(l,RMG_TC),mc,ml,F(l+1,RMG_F),F(l+1,RMG_U));
        }

        //  the tail kernel's code, one work item doing all of it
        void k_tail(int lt,int nuse,int pre,int post,int sweepstyle,int coarse_sweeps) override
        {
            if(gated()) return;
            rmg_kern::rmg_tail X;
            tail_params(lt,nuse,pre,post,sweepstyle,coarse_sweeps,X);
            rmg_kern::rmg_tail_run(X,base[lt],0u,1u);
        }

        void k_restrict(int l) override
        {
            if(gated()) return;
            const rmg_kern::rmg_tp T=tp(l);
            const rmg_kern::rmg_lp P=lp(l);
            for(int k=0;k<T.nz;++k)
            for(int r=0;r<2*T.cnx;++r)
            for(int m=0;m<T.chh;++m)
            if(l==0 && (desc[0].mf==2 || cols(0)))
            rmg_kern::rmg_restrict_residual_mf(T,P,m,r,k,F(l,RMG_F),F(l,RMG_U),F(l,RMG_P),F(l,RMG_N),F(l,RMG_S),
                                               F(l,RMG_W),F(l,RMG_E),F(l,RMG_T),F(l,RMG_B),F(l+1,RMG_F),F(l+1,RMG_U),
                                               MC(),ML());
            else
            rmg_kern::rmg_restrict_residual(T,P,m,r,k,F(l,RMG_F),F(l,RMG_U),F(l,RMG_P),F(l,RMG_N),F(l,RMG_S),
                                            F(l,RMG_W),F(l,RMG_E),F(l,RMG_T),F(l,RMG_B),F(l+1,RMG_F),F(l+1,RMG_U));
        }

        void k_prolong(int l) override
        {
            if(gated()) return;
            const rmg_kern::rmg_tp T=tp(l);
            for(int k=0;k<T.nz;++k)
            for(int r=0;r<2*T.fnx;++r)
            for(int m=0;m<T.fhh;++m)
            rmg_kern::rmg_prolong(T,m,r,k,F(l+1,RMG_U),F(l,RMG_U),A(l));
        }

        void k_coarsen(int l) override
        {
            const rmg_kern::rmg_tp T=tp(l);
            for(int k=0;k<T.nz;++k)
            for(int r=0;r<2*T.cnx;++r)
            for(int m=0;m<T.chh;++m)
            rmg_kern::rmg_coarsen(T,m,r,k,
                                  F(l,RMG_P),F(l,RMG_N),F(l,RMG_S),F(l,RMG_W),F(l,RMG_E),F(l,RMG_T),F(l,RMG_B),
                                  A(l),F(l,RMG_HX),F(l,RMG_HY),
                                  F(l+1,RMG_P),F(l+1,RMG_N),F(l+1,RMG_S),F(l+1,RMG_W),F(l+1,RMG_E),
                                  F(l+1,RMG_T),F(l+1,RMG_B),A(l+1),F(l+1,RMG_HX),F(l+1,RMG_HY),
                                  l==0 && (desc[0].mf || cols(0))? MC() : F(0,RMG_P),l==0 && (desc[0].mf || cols(0))? ML() : F(0,RMG_P));
        }

        void k_factor(int l) override
        {
            const rmg_kern::rmg_lp P=lp(l);
            for(int r=0;r<2*P.nx;++r)
            for(int m=0;m<P.hh;++m)
            if(h16)
            rmg_kern::rmg_factor_h(P,m,r,F(l,RMG_P),F(l,RMG_N),F(l,RMG_S),F(l,RMG_W),F(l,RMG_E),
                                   F(l,RMG_T),F(l,RMG_B),F(l,RMG_TI),H(l,RMG_HN),H(l,RMG_HS),
                                   H(l,RMG_HW),H(l,RMG_HE),H(l,RMG_HB),H(l,RMG_HC),A(l));
            else
            rmg_kern::rmg_factor(P,m,r,F(l,RMG_P),F(l,RMG_T),F(l,RMG_B),F(l,RMG_TC),F(l,RMG_TI),A(l));
        }

        void k_wrap(int l,int a) override
        {
            if(gated()) return;
            const rmg_kern::rmg_lp P=lp(l);
            const int n=rmg_kern::rmg_nwrap(P);
            for(int t=0;t<n;++t)
            rmg_kern::rmg_wrap(P,(unsigned)t,F(l,a));
        }

        void k_apply(int l,int f,int u,int y) override
        {
            if(gated()) return;
            const rmg_kern::rmg_lp P=lp(l);
            const int mode=(f>=0)? 1 : 0;
            float *ff=F(l,(f>=0)? f : u);
            for(int k=0;k<P.nz;++k)
            for(int r=0;r<2*P.nx;++r)
            for(int m=0;m<P.hh;++m)
            if(l==0 && desc[0].mf==2)
            rmg_kern::rmg_apply_mf(P,m,r,k,mode,ff,F(l,u),F(l,y),F(l,RMG_P),F(l,RMG_N),F(l,RMG_S),
                                   F(l,RMG_W),F(l,RMG_E),F(l,RMG_T),F(l,RMG_B),F(l,RMG_MC),F(l,RMG_ML));
            else
            if(l==0 && desc[0].ring!=0)
            rmg_kern::rmg_apply_ring(P,m,r,k,mode,ff,F(l,u),F(l,y),F(l,RMG_P),F(l,RMG_N),F(l,RMG_S),
                                     F(l,RMG_W),F(l,RMG_E),F(l,RMG_T),F(l,RMG_B),(const int*)arr(l,RMG_RS));
            else
            rmg_kern::rmg_apply(P,m,r,k,mode,ff,F(l,u),F(l,y),F(l,RMG_P),F(l,RMG_N),F(l,RMG_S),
                                F(l,RMG_W),F(l,RMG_E),F(l,RMG_T),F(l,RMG_B));
        }

        void k_kadd(reefmg_device *s) override
        {
            float *d=(float*)arr(0,RMG_KD);
            const float *p=(const float*)s->arr(0,RMG_KD);
            for(int t=0;t<2*RMG_DOTG;++t)
            rmg_kern::rmg_kadd(t,d,p);
        }

        void k_apply_mask(int f,int u,int y,int im) override
        {
            if(gated()) return;
            const rmg_kern::rmg_lp P=lp(0);
            const int mode=(f>=0)? 1 : 0;
            const unsigned char *lf=(im>=0)? (const unsigned char*)aux(im,0) : A(0);
            if(cols(0))
            {
                for(int r=0;r<2*P.nx;++r)
                for(int m=0;m<P.hh;++m)
                rmg_kern::rmg_apply_mask_mf(P,m,r,mode,F(0,(f>=0)? f : u),F(0,u),F(0,y),F(0,RMG_P),F(0,RMG_N),F(0,RMG_S),
                                            F(0,RMG_W),F(0,RMG_E),F(0,RMG_T),F(0,RMG_B),lf,MC(),ML());
                return;
            }
            for(int k=0;k<P.nz;++k)
            for(int r=0;r<2*P.nx;++r)
            for(int m=0;m<P.hh;++m)
            rmg_kern::rmg_apply_mask(P,m,r,k,mode,F(0,(f>=0)? f : u),F(0,u),F(0,y),F(0,RMG_P),F(0,RMG_N),F(0,RMG_S),
                                     F(0,RMG_W),F(0,RMG_E),F(0,RMG_T),F(0,RMG_B),lf);
        }

        void k_gather(int a,reefmg_device *s,int b,int il,int n,int nm,int mode) override
        {
            if(gated()) return;
            reefmg_device_ref *S=static_cast<reefmg_device_ref*>(s);
            const rmg_kern::rmg_gp G={n,nm,mode,(int)lay[0].sk,(int)S->lay[0].sk};
            for(int k=0;k<desc[0].nz;++k)
            for(int t=0;t<n;++t)
            rmg_kern::rmg_gather(G,t,k,F(0,a),S->F(0,b),(const int*)aux(il,0),(const float*)aux(il+1,0));
        }

        void k_dx_gather(int id,const rmg_dxlay &D,reefmg_device *s,const rmg_dxlay &S,int il,int n,int nm) override
        {
            reefmg_device_ref *G0=static_cast<reefmg_device_ref*>(s);
            const rmg_kern::rmg_gp G={n,nm,0,(int)lay[0].sk,(int)G0->lay[0].sk};
            for(int k=0;k<desc[0].nz;++k)
            for(int t=0;t<n;++t)
            rmg_kern::rmg_dx_gather(G,t,k,(rmg_kern::rmg_df*)X(id,D.x),(const rmg_kern::rmg_df*)G0->X(id,S.x),
                                    (const int*)aux(il,0),(const float*)aux(il+1,0));
        }

        void k_dx_resid(int id,const rmg_dxlay &D,float sc) override
        {
            const rmg_kern::rmg_lp P=lp(0);
            for(int r=0;r<2*P.nx;++r)
            for(int m=0;m<P.hh;++m)
            rmg_kern::rmg_dx_resid(P,sc,m,r,(const rmg_kern::rmg_df*)X(id,D.b),(const rmg_kern::rmg_df*)X(id,D.x),F(0,RMG_F),
                                   (const unsigned char*)X(id,D.cls),(const float*)X(id,D.mc),(const float*)X(id,D.mcl),
                                   (const float*)X(id,D.ml),(const float*)X(id,D.mll));
        }

        void k_dx_rows(int id,const rmg_dxlay &D,int ir,long oi,long oc,int n,int w,int cap,float sc) override
        {
            const rmg_kern::rmg_dxr G={n,w,cap,sc};
            for(int t=0;t<n;++t)
            rmg_kern::rmg_dx_rows(G,t,(const int*)X(ir,oi),(const rmg_kern::rmg_df*)X(ir,oc),(const rmg_kern::rmg_df*)X(id,D.b),
                                  (const rmg_kern::rmg_df*)X(id,D.x),F(0,RMG_F));
        }

        void k_dx_add(int id,const rmg_dxlay &D,float s,int im) override
        {
            const int N=(int)(lay[0].sk*desc[0].nz);
            for(int t=0;t<N;++t)
            rmg_kern::rmg_dx_add(t,s,(rmg_kern::rmg_df*)X(id,D.x),F(0,RMG_U),(const unsigned char*)aux(im,0));
        }

        void k_dx_coef(int id,const rmg_dxlay &D,int full) override
        {
            const rmg_kern::rmg_lp P=lp(0);
            for(int r=0;r<2*P.nx;++r)
            for(int m=0;m<P.hh;++m)
            rmg_kern::rmg_dx_coef(P,full,m,r,(const unsigned char*)X(id,D.cls),(const float*)X(id,D.mc),(const float*)X(id,D.ml),
                                  F(0,RMG_P),F(0,RMG_N),F(0,RMG_S),F(0,RMG_W),F(0,RMG_E),F(0,RMG_T),F(0,RMG_B));
        }

        void k_axpy3(int l,int w,float c0,int a,float c1,int b,float c2) override
        {
            if(gated()) return;
            rmg_kern::rmg_vp V;
            V.c0=c0; V.c1=c1; V.c2=c2; V.n=(int)(lay[l].sk*desc[l].nz); V.g=RMG_DOTG;
            float *pw=F(l,w);
            const float *pa=F(l,a), *pb=F(l,b);
            for(int t=0;t<V.n;++t)
            rmg_kern::rmg_axpy3(V,(unsigned)t,pw,pa,pb);
        }

        void k_dot2(int l,int a,int b,int c,int d) override
        {
            if(gated()) return;
            rmg_kern::rmg_vp V;
            V.c0=V.c1=V.c2=0.0f; V.n=(int)(lay[l].sk*desc[l].nz); V.g=RMG_DOTG;
            float *part=F(l,RMG_KD);
            for(int t=0;t<V.g;++t)
            rmg_kern::rmg_dot2(V,(unsigned)t,F(l,a),F(l,b),F(l,c),F(l,d),part);
        }

        void k_axpy3_dot(int l,int w,float c0,int a,float c1,int b,float c2,int h) override
        {
            if(gated()) return;
            rmg_kern::rmg_vp V;
            V.c0=c0; V.c1=c1; V.c2=c2; V.n=(int)(lay[l].sk*desc[l].nz); V.g=RMG_DOTG;
            float *part=F(l,RMG_KD), *pw=F(l,w);
            for(int t=0;t<V.g;++t)
            rmg_kern::rmg_axpy3_dot(V,(unsigned)t,pw,F(l,a),F(l,b),F(l,h),part);
        }

        void k_ksum() override
        {
            rmg_kern::rmg_kp K;
            K.op=0; K.first=0; K.g=RMG_DOTG; K.pad=0; K.tol=K.maxit=K.pad2=K.pad3=0.0f;
            float *part=F(0,RMG_KD);
            for(int t=0;t<256;++t)
            rmg_kern::rmg_ksum(K,(unsigned)t,part,part+2*RMG_DOTG);
        }

        void k_kstep(int op,int first,float tol,float maxit) override
        {
            rmg_kern::rmg_kp K;
            K.op=op; K.first=first; K.g=RMG_DOTG; K.pad=0; K.tol=tol; K.maxit=maxit; K.pad2=K.pad3=0.0f;
            if(op==rmg_kern::RMG_KOP_INIT) {K.pad2=kfloor; K.pad3=ktarget;}
            rmg_kern::rmg_kstep(K,F(0,RMG_KD)+2*RMG_DOTG);
        }

        void k_axpy3k(int l,int w,int a,int b,int ks) override
        {
            if(gated()) return;
            rmg_kern::rmg_vp V;
            V.c0=V.c1=V.c2=0.0f; V.n=(int)(lay[l].sk*desc[l].nz); V.g=RMG_DOTG; V.ks=ks;
            float *pw=F(l,w);
            const float *pa=F(l,a), *pb=F(l,b), *k=(const float*)mst->arr(0,RMG_KD)+2*RMG_DOTG;
            for(int t=0;t<V.n;++t)
            rmg_kern::rmg_axpy3k(V,(unsigned)t,pw,pa,pb,k);
        }

        void k_axpy3k_dot(int l,int w,int a,int b,int h,int ks) override
        {
            if(gated()) return;
            rmg_kern::rmg_vp V;
            V.c0=V.c1=V.c2=0.0f; V.n=(int)(lay[l].sk*desc[l].nz); V.g=RMG_DOTG; V.ks=ks;
            float *part=F(l,RMG_KD), *pw=F(l,w);
            for(int t=0;t<V.g;++t)
            rmg_kern::rmg_axpy3k_dot(V,(unsigned)t,pw,F(l,a),F(l,b),F(l,h),part,(const float*)mst->arr(0,RMG_KD)+2*RMG_DOTG);
        }

        void k_zero(int l,int a) override
        {
            if(gated()) return;
            const int n=(int)(lay[l].sk*desc[l].nz);
            float *p=F(l,a);
            for(int t=0;t<n;++t)
            rmg_kern::rmg_zero((unsigned)t,p);
        }

        //  the outer iteration in double-float (N 28), level 0
        rmg_kern::rmg_df* D(int a){return (rmg_kern::rmg_df*)arr(0,a);}
        float* M0(int a){return (float*)arr(0,desc[0].mf? a : RMG_P);}

        void k_df_resid() override
        {
            const rmg_kern::rmg_dfp P=dfp(0,0.0,0.0);
            for(int t=0;t<P.g;++t)
            rmg_kern::rmg_df_resid(P,(unsigned)t,D(RMG_DB),D(RMG_DX),D(RMG_DR),F(0,RMG_DH),F(0,RMG_DP),A(0),
                                   F(0,RMG_P),F(0,RMG_N),F(0,RMG_S),F(0,RMG_W),F(0,RMG_E),F(0,RMG_T),F(0,RMG_B),
                                   F(0,RMG_PL),F(0,RMG_NL),F(0,RMG_SL),F(0,RMG_WL),F(0,RMG_EL),F(0,RMG_TL),F(0,RMG_BL),
                                   M0(RMG_MC),M0(RMG_MCL),M0(RMG_ML),M0(RMG_MLL),D(RMG_DD));
        }

        void k_df_apply(int u,int y,int mode) override
        {
            if(gated()) return;
            const rmg_kern::rmg_dfp P=dfp(mode,0.0,0.0);
            for(int t=0;t<P.g;++t)
            rmg_kern::rmg_df_apply(P,(unsigned)t,F(0,u),D(y),F(0,RMG_DH),D(RMG_DR),A(0),
                                   F(0,RMG_P),F(0,RMG_N),F(0,RMG_S),F(0,RMG_W),F(0,RMG_E),F(0,RMG_T),F(0,RMG_B),
                                   F(0,RMG_PL),F(0,RMG_NL),F(0,RMG_SL),F(0,RMG_WL),F(0,RMG_EL),F(0,RMG_TL),F(0,RMG_BL),
                                   M0(RMG_MC),M0(RMG_MCL),M0(RMG_ML),M0(RMG_MLL),D(RMG_DD));
        }

        void k_df_supd(double alpha) override
        {
            if(gated()) return;
            const rmg_kern::rmg_dfp P=dfp(0,alpha,0.0);
            for(int t=0;t<P.g;++t)
            rmg_kern::rmg_df_supd(P,(unsigned)t,D(RMG_DR),D(RMG_DV),F(0,RMG_DS),D(RMG_DD),df_scalars());
        }

        void k_df_xr(double alpha,double omega,int mode) override
        {
            if(gated()) return;
            const rmg_kern::rmg_dfp P=dfp(mode,alpha,omega);
            for(int t=0;t<P.g;++t)
            rmg_kern::rmg_df_xr(P,(unsigned)t,D(RMG_DX),F(0,RMG_DY),F(0,RMG_DZ),D(RMG_DR),D(RMG_DT),F(0,RMG_DH),D(RMG_DD),
                                df_scalars());
        }

        void k_df_p(double beta,double omega) override
        {
            if(gated()) return;
            const rmg_kern::rmg_dfp P=dfp(0,beta,omega);
            for(int t=0;t<P.g;++t)
            rmg_kern::rmg_df_p(P,(unsigned)t,F(0,RMG_DP),D(RMG_DR),D(RMG_DV),df_scalars());
        }

        //  the 256 work items of Metal's threadgroup one after the other, work item 0 last (it sums what the others
        //  left in the threadgroup memory): the same arithmetic as the GPU
        void k_df_step(int op,int first,double tol,int tolrel,int maxit) override
        {
            rmg_kern::rmg_dfk K;
            K.op=op; K.first=first; K.g=dfg; K.tolrel=tolrel;
            K.th=(float)tol; K.tl=(float)(tol-(double)K.th); K.maxit=(float)maxit; K.pad=0.0f;
            const unsigned tg=RMG_DFSTEP_TG;
            std::vector<rmg_kern::rmg_df> sh(2*tg);
            for(int t=(int)tg-1;t>=0;--t)
            rmg_kern::rmg_df_step(K,(unsigned)t,tg,D(RMG_DD),df_scalars(),sh.data());
        }

    private:
        void release()
        {
            std::free(own0); own0=0;
            std::free(block); block=0;
            blockbytes=0;
        }

        std::vector<char*> base;
        std::vector<std::vector<char> > auxm;   // aux()
        std::vector<char*> auxp;                // aux_use()
        char *own0=0, *block=0;
        long blockbytes=0;
    };
}

reefmg_device* reefmg_device_create(int kind,std::string &err)
{
    if(kind==2)
    return new reefmg_device_ref();

    if(kind==1)
    {
#if REEF3D_METAL
        return reefmg_device_metal_create(err);
#else
        err="no Metal GPU support in this build (macOS only)";
        return 0;
#endif
    }

    err="unknown device "+std::to_string(kind);
    return 0;
}
