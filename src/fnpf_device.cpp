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

#include"fnpf_device.h"
#include"fnpf_device_kernels.h"
#include"fnpf_device_waves.h"
#include"fnpf_fsf.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"slice4.h"
#include"reefmg_device.h"
#include"ddweno_f_nug.h"
#include"fnpf_sz_weights.h"
#include"fnpf_timestep.h"
#include"fnpf_sigma_col.h"
#include<unistd.h>
#include<cstdint>
#include<cmath>
#include<cstdlib>
#include<cstring>
#include<cstdio>
#include<sstream>
#include<iomanip>
#include<chrono>
#include<algorithm>
#include<iostream>
#include<iomanip>
using std::cout;
using std::endl;

// ---------------------------------------------------------------------------------------------------------------------
// the reference device: the kernels in loops on the CPU, in single (N 60 2) or double precision (N 60 3)
// ---------------------------------------------------------------------------------------------------------------------
namespace
{
template<class R>
class fnf_reference : public fnpf_device_backend
{
public:
    ~fnf_reference() override
    {
        free(F);
        free(Bm);
        free(I);
    }

    std::string name() const override
    {
        return sizeof(R)==8 ? "reference (CPU, double precision)" : "reference (CPU, single precision)";
    }

    int bits() const override {return 8*int(sizeof(R));}

    bool alloc(long nf,long nb,long ni,void *&f,unsigned char *&b,int *&i,std::string &err) override
    {
        const long page = sysconf(_SC_PAGESIZE)>0 ? sysconf(_SC_PAGESIZE) : 16384;

        F = (R*)calloc(size_t(nf>0?nf:1),sizeof(R));
        // (the bytes page aligned: level 0 of the REEFMG device lies in them)
        if(posix_memalign((void**)&Bm,size_t(page),size_t(nb>0?nb:1))!=0)
        Bm = nullptr;
        I = (int*)calloc(size_t(ni>0?ni:1),sizeof(int));

        if(F==nullptr || Bm==nullptr || I==nullptr)
        {
        err = "out of memory";
        return false;
        }

        std::memset(Bm,0,size_t(nb>0?nb:1));

        f = F;
        b = Bm;
        i = I;
        return true;
    }

    void launch(int kernel,const fnk_host_par &H) override
    {
        const long n = fnk_items(kernel,H);

        if(sizeof(R)==8)
        {
        fnk64::fnk_par P;
        fnk_par_from<fnk64::fnk_par,double>(P,H);
        fnk64::fnk_run(kernel,P,(double*)F,Bm,I,0,n);
        }
        else
        {
        fnk32::fnk_par P;
        fnk_par_from<fnk32::fnk_par,float>(P,H);
        fnk32::fnk_run(kernel,P,(float*)F,Bm,I,0,n);
        }
    }

    bool sync(std::string &err) override {return true;}

private:
    R *F=nullptr;
    unsigned char *Bm=nullptr;
    int *I=nullptr;
};

double wtime()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
}

// ---------------------------------------------------------------------------------------------------------------------

std::string fnpf_device::unsupported(lexer *p, fdm_fnpf *c)
{
    std::vector<std::string> w;
    auto no = [&](bool cnd, const char *what){ if(cnd) w.push_back(what); };

    no(p->M10>1,"more than one rank (M 10)");
    no(p->A310!=3 && p->A310!=5,"a time scheme other than RK3 and theta-Robin (A 310 3, 5)");
    no(p->A310==5 && p->knoz<4,"A 310 5 with fewer than 4 layers");
    no(p->A310==5 && p->X10>0,"A 310 5 with resolved bodies (X 10)");
    no(p->A310==5 && p->A343>0,"A 310 5 with wetting and drying (A 343)");
    no(p->A310==5 && (p->B98>2 || p->B99>2),"A 310 5 with the wave generation or absorption at the faces (B 98 3, 4, B 99 3 to 7)");
    no(p->A310==5 && p->A306==2,"A 310 5 with the direct solver (A 306 2)");
    no(p->A310==5 && (p->A308>0.0 || p->A379_1!=0.0),"A 310 5 with A 308 or A 379");
    no(p->A310==5 && p->A350>1,"A 310 5 with a breaking model other than A 350 1");
    no(p->A311!=4 && p->A311!=5,"a free-surface discretisation other than WENO5 (A 311 4, 5)");
    no(p->A312==3,"the fourth-order second derivatives of eta (A 312 3)");
    no(p->A314!=2,"the linear free-surface conditions (A 314 1)");
    no(p->A318==2,"TENO weights (A 318 2)");
    no(p->A318==3,"Fx, Fy as the mean of both WENO5 sides (A 318 3)");
    no(p->A320==2,"the fourth-order Laplace operator (A 320 2)");
    no(p->A324>0,"Picard passes of the Laplace equation (A 324)");
    no(p->A328==1,"implicit sigma cross-derivatives (A 328 1)");
    no(p->A343==3,"the rundown-only wetting and drying (A 343 3; the device has A 343 0, 1 and 2)");
    no(p->A343==1 && p->A337==0,"the legacy clamp of the static coastline (A 337 0)");
    no(p->A343==1 && p->A326>0.0,"the coastline relaxation towards the running mean (A 326)");
    no(p->A343>=1 && p->A318!=0,"WENO-Z weights with the coastline (A 318 1, A 343 1, 2)");
    no(p->A343>=1 && p->wetfix!=nullptr,"wet flags fixed from outside (mesh refinement)");
    no(p->A370>0,"wind (A 370)");
    no(p->A380>0 || c->ice!=nullptr,"ice (A 380)");
    no(c->lidp!=nullptr,"shells on the water or losses at skirts (Z 40, fluid_sheet, skirt_loss)");
    no(p->B95!=0.0,"relaxation targets at the stage times (B 95)");
    no(p->B98>4,"a wave generation other than the relaxation zone (B 98 2) and the inflow face (B 98 3, 4)");
    no((p->B98==3 || p->B98==4) && p->A329!=1,"the second-order wave maker condition (A 329 2)");
    no((p->B98==3 || p->B98==4) && c->Uin==nullptr,"the inflow face without Uin");
    no(p->B99>2 && p->B99!=3 && p->B99!=4 && p->B99!=5 && p->B99!=7,"a beach other than the relaxation zone (B 99 1, 2) and the active beach (B 99 3 to 8)");
    no(p->B99>2 && p->A329!=1,"the second-order condition at the active beach (A 329 2)");
    no(p->B99>2 && c->Uin==nullptr,"the active beach without Uin");
    no(p->X10>0 && p->N60!=3 && p->A343==2,"resolved bodies (X 10) with dynamic wetting and drying (A 343 2) and the solve on the device");
    no(p->G1>0 || p->geo_mb>0,"mesh refinement and blocks (G 1, G 50 1)");
    no(p->Z30>0,"FEM structures (Z 30)");
    no(p->periodic1>0 || p->periodic2>0 || p->periodic3>0,"periodic boundaries");
    no(p->knoz<2,"fewer than two layers");

    if(p->N60!=3)
    {
    no(p->N10!=1,"a solver other than REEFMG (N 10 1)");
    no(p->N14!=32,"the V-cycle in double precision (N 14)");
    }

    // every column wet with all its nodes, the walls the same at every node of a column
    if(w.empty())
    {
    int dry=0, solid=0, uneven=0;
    int i,j,k;

    ILOOP
    JLOOP
    {
        if(p->flagslice4[IJ]<=0 || (p->wet[IJ]!=1 && p->A343==0))
        ++dry;

        k=0;
        const int c0 = FIJK;
        const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;

        for(int kk=0; kk<=p->knoz; ++kk)
        {
            const int q = c0 + kk;

            if(p->flag7[q]<=0)
            ++solid;

            if((p->flag7[q-sI]<0)!=(p->flag7[c0-sI]<0) || (p->flag7[q+sI]<0)!=(p->flag7[c0+sI]<0)
            || (p->flag7[q-sJ]<0)!=(p->flag7[c0-sJ]<0) || (p->flag7[q+sJ]<0)!=(p->flag7[c0+sJ]<0))
            ++uneven;
        }

        if(p->flag7[c0-1]>=0 || p->flag7[c0+p->knoz+1]>=0)
        ++uneven;

        for(k=0; k<p->knoz; ++k)
        if(p->flag4[IJK]<=0)
        ++solid;
    }

    no(dry>0,"dry columns without the static coastline (A 343 1)");
    no(solid>0,"solid cells in the grid");
    no(uneven>0,"walls that are not the same at every node of a column");
    }

    std::string s;
    for(size_t n=0; n<w.size(); ++n)
    s += (n>0 ? "; " : "") + w[n];

    return s;
}

// ---------------------------------------------------------------------------------------------------------------------

template<class R> void fnpf_device::put(int a, long q, double v) {((R*)F)[offF[a]+q] = R(v);}
template<class R> double fnpf_device::get(int a, long q) const {return double(((const R*)F)[offF[a]+q]);}

template<class R> void fnpf_device::putd(int a, long q, double v)
{
    R *f = (R*)F + offF[a];
    const R h = R(v);
    f[2*q] = h;
    f[2*q+1] = R(v - double(h));
}

template<class R> double fnpf_device::getd(int a, long q) const
{
    const R *f = (const R*)F + offF[a];
    return double(f[2*q]) + double(f[2*q+1]);
}

void fnpf_device::set(int a, long q, double v)
{
    if(bits==64) put<double>(a,q,v); else put<float>(a,q,v);
}

double fnpf_device::val(int a, long q) const
{
    return bits==64 ? get<double>(a,q) : get<float>(a,q);
}

void fnpf_device::setd(int a, long q, double v)
{
    if(bits==64) putd<double>(a,q,v); else putd<float>(a,q,v);
}

double fnpf_device::vald(int a, long q) const
{
    return bits==64 ? getd<double>(a,q) : getd<float>(a,q);
}

void fnpf_device::set0(int ra, int fa, long q, double v, bool df)
{
    if(rmg==nullptr)
    {
    if(df) setd(fa,q,v); else set(fa,q,v);
    return;
    }

    float *G = (float*)(B+rmgoff) + rmgaoff[ra];

    if(df)
    {
    const float h = float(v);
    G[2*q] = h;
    G[2*q+1] = float(v - double(h));
    }
    else
    G[q] = float(v);
}

double fnpf_device::val0(int ra, int fa, long q, bool df) const
{
    if(rmg==nullptr)
    return df ? vald(fa,q) : val(fa,q);

    const float *G = (const float*)(B+rmgoff) + rmgaoff[ra];

    return df ? double(G[2*q]) + double(G[2*q+1]) : double(G[q]);
}

int fnpf_device::l0(int ra, int fa) const
{
    return rmg!=nullptr ? int(rmgaoff[ra]) : int(offF[fa]);
}

// ---------------------------------------------------------------------------------------------------------------------

// the ghost cells of a slice as the CPU sets them (ghostcell::gcsl_start4 with gcv): pairs target, source. The routine
// is called on three probe slices; a ghost cell that is not the copy of a cell that is no ghost cell itself is refused
bool fnpf_device::probe(lexer *p, ghostcell *pgc, int gcv, std::vector<int> &L, std::string &err)
{
    slice4 z(p), a(p), b(p);

    for(long q=0; q<NS; ++q)
    {
    z.V[q] = 0.0;
    a.V[q] = double(q+1);
    b.V[q] = 2.0*double(q+1)+1.0;
    }

    pgc->gcsl_start4(p,z,gcv);
    pgc->gcsl_start4(p,a,gcv);
    pgc->gcsl_start4(p,b,gcv);

    L.clear();
    long bad = 0;

    for(long q=0; q<NS; ++q)
    {
        if(z.V[q]==0.0 && a.V[q]==double(q+1) && b.V[q]==2.0*double(q+1)+1.0)
        continue;

        const long sq = long(a.V[q])-1;

        if(z.V[q]!=0.0 || sq<0 || sq>=NS || a.V[q]!=double(sq+1) || b.V[q]!=2.0*double(sq+1)+1.0)
        {
        ++bad;
        continue;
        }

        L.push_back(int(q));
        L.push_back(int(sq));
    }

    // one pass: no source is a target
    std::vector<char> tgt(size_t(NS),0);
    for(size_t e=0; e<L.size()/2; ++e)
    tgt[L[2*e]] = 1;
    for(size_t e=0; e<L.size()/2; ++e)
    if(tgt[L[2*e+1]])
    ++bad;

    if(bad>0)
    {
    err = "the ghost cells of the slices (gcsl_start4 "+std::to_string(gcv)+") are not copies of cells in one pass ("+std::to_string(bad)+" cells)";
    return false;
    }

    return true;
}

// the cells the relaxation of the CPU changes: the routines on a slice of zeros and one of ones
bool fnpf_device::zones_ini(lexer *p, ghostcell *pgc, ioflow *pflow, std::string &err)
{
    z0 = new slice4(p);
    z1 = new slice4(p);
    slice4 z2(p);

    for(int m=0; m<2; ++m)
    {
        for(long q=0; q<NS; ++q)
        {
        z0->V[q] = 0.0;
        z1->V[q] = 1.0;
        z2.V[q] = 2.0;
        }

        if(m==0)
        {
        pflow->eta_relax(p,pgc,*z0);
        pflow->eta_relax(p,pgc,*z1);
        pflow->eta_relax(p,pgc,z2);
        }
        else
        {
        pflow->fifsf_relax(p,pgc,*z0);
        pflow->fifsf_relax(p,pgc,*z1);
        pflow->fifsf_relax(p,pgc,z2);
        }

        std::vector<int> &zc = m==0 ? zce : zcf;
        zc.clear();
        long bad = 0;

        for(long q=0; q<NS; ++q)
        {
            const double Bq = z0->V[q], Aq = z1->V[q]-z0->V[q];

            if(Bq==0.0 && Aq==1.0 && z2.V[q]==2.0)
            continue;

            // linear in the relaxed value
            if(fabs(z2.V[q]-(2.0*Aq+Bq))>1.0e-10*(1.0+fabs(Bq)+fabs(Aq)) || !(Aq>=0.0 && Aq<=1.0))
            ++bad;

            zc.push_back(int(q));
        }

        if(bad>0)
        {
        err = std::string("the relaxation of ")+(m==0 ? "eta" : "Fifsf")+" is not linear in the relaxed value ("+std::to_string(bad)+" cells)";
        return false;
        }
    }

    return true;
}

bool fnpf_device::zones(lexer *p, ghostcell *pgc, ioflow *pflow)
{
    if(wmode==1)
    {
    wave_launch(p,pflow);
    return true;
    }

    for(int m=0; m<2; ++m)
    {
        const std::vector<int> &zc = m==0 ? zce : zcf;

        if(zc.empty())
        continue;

        for(int q : zc)
        {
        z0->V[q] = 0.0;
        z1->V[q] = 1.0;
        }

        if(m==0)
        {
        pflow->eta_relax(p,pgc,*z0);
        pflow->eta_relax(p,pgc,*z1);
        }
        else
        {
        pflow->fifsf_relax(p,pgc,*z0);
        pflow->fifsf_relax(p,pgc,*z1);
        }

        const int at = m==0 ? FA_ZTE : FA_ZTF, aw = m==0 ? FA_ZWE : FA_ZWF;

        for(size_t g=0; g<zc.size(); ++g)
        {
            const int q = zc[g];
            const double Bq = z0->V[q], Aq = z1->V[q]-Bq;
            const double w = 1.0-Aq;

            // f -> A f + B = f + (1 - A) (B / (1 - A) - f)
            set(aw,long(g),w);
            setd(at,long(g),w!=0.0 ? Bq/w : 0.0);

            if(w==0.0 && Bq!=0.0)
            {
            fail = "a relaxation zone that sets a value without relaxing it";
            return false;
            }
        }
    }

    // the wave theory on the device, once the targets are not zero (the ramp, B 101)
    if(wv!=nullptr && !wtried && pflow->fnpf_device_ramp(p)>=1.0e-6)
    wave_try(p,pgc,pflow);

    return true;
}

// fnpf_breaking::breaking_baquet_wd of stage s on the device: the criteria from eta of the stage (Eo), eta of the time
// level and WL, Ex, Ey of the last fsfdisc, the flag of the cells, the viscosity, their ghost cells, and per row the
// largest viscosity and the breaking cells for the host
void fnpf_device::breaking(lexer *p, int s, int Eo)
{
    if(hbrk)
    {
    breaking_host(p,s,Eo);
    return;
    }

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    const double balpha = s==1 ? 0.5 : 1.0;
    const int on = p->count>1 ? ((p->A351==2 || p->A351==3) ? 1 : 0) + ((p->A351==1 || p->A351==3) ? 2 : 0) : 0;

    auto ghosts = [&](int arr, int list, long n)
    {
        if(n<=0)
        return;

        fnk_host_par G = *H0;
        G.n = int(n);
        G.a[0] = int(offF[arr]);
        G.a[1] = int(offI[list]);
        run(FNK_ghosts,G);
    };

    a[0] = int(offF[Eo]); a[1] = int(offF[FA_EN]); a[2] = int(offF[FA_WL]); a[3] = int(offF[FA_EX]); a[4] = int(offF[FA_EY]);
    a[5] = int(offF[FA_KX]); a[6] = int(offF[FA_KY]); a[7] = int(offF[FA_KD]);
    a[8] = on;
    H.ca = p->A355;
    H.cdt = p->A354;
    H.svb = balpha*p->dt;
    H.g = 9.81;
    H.svw[0] = th_gamma;
    a[9] = int(offF[Eo+(FA_F0-FA_E0)]); a[10] = int(offF[FA_TX]); a[11] = int(offF[FA_TY]);
    run(FNK_brk1,H);
    H.svw[0] = 0.0;

    ghosts(FA_KX,FI_GZ,ngz);
    ghosts(FA_KY,FI_GZ,ngz);
    ghosts(FA_KD,FI_GZ,ngz);

    a[0] = int(offF[FA_KX]); a[1] = int(offF[FA_KY]); a[2] = int(offF[FA_KD]); a[3] = int(offF[FA_BRK]);
    a[8] = on + (s==0 ? 4 : 0);
    run(FNK_brk2,H);

    a[0] = int(offF[FA_BRK]); a[1] = int(offF[FA_VB]); a[2] = int(offF[FA_WL]); a[3] = int(offF[FA_TX]); a[4] = int(offF[FA_TY]);
    a[5] = cvis ? int(offF[FA_VC]) : -1;
    a[8] = (s==0 ? 1 : 0) + (p->A352==5 ? 2 : 0) + (cvis && p->A343==1 && p->A337>=2 ? 4 : 0);
    H.svw[0] = p->A346;
    H.ca = p->A365;
    H.cdt = wdc;
    H.g = fabs(p->W22);
    H.svb = PI;
    run(FNK_vb,H);
    H.svw[0] = 0.0;

    ghosts(FA_VB,FI_G1,ng1);
    ghosts(FA_BRK,FI_GZ,ngz);

    H.n = H.knox;
    a[0] = int(offF[FA_BRK]); a[1] = int(offF[FA_VB]); a[2] = int(offF[FA_RM]);
    run(FNK_brow,H);

    // A 352 1 to 3: the filter of eta and Fifsf in the breaking cells, then their ghost cells (fnpf_rk::stage_surface)
    if(p->A352>=1 && p->A352<=3)
    {
    filter_host(p,Eo);
    ghost(Eo,FI_GE);
    ghost(Eo+(FA_F0-FA_E0),FI_GF);
    }
}

// A 350 1, A 352 1 to 3 (fnfp_breaking_baquet_wd): fnpf_breaking::filter of eta and Fifsf in the breaking cells (1 deep
// water, 2 the depth criterion; A 352 1: 2, 2: 1, 3: both), in place and in the order of the CPU's loop, on the host:
// the cells are few, and every one takes the values its neighbours have from the cells filtered before it
void fnpf_device::filter_host(lexer *p, int Eo)
{
    if(!sync())
    return;

    const int Fo = Eo + (FA_F0-FA_E0);

    for(int i=0; i<H0->knox; ++i)
    if(val(FA_RM,2L*i+1)>0.5)
    for(int j=0; j<H0->knoy; ++j)
    {
        const long q = long(i-p->imin)*p->jmax + (j-p->jmin);
        const int b = int(val(FA_BRK,q)+0.5);

        if((p->A352==1 && b==2) || (p->A352==2 && b==1) || (p->A352==3 && b>=1))
        {
        filter_cell(p,Eo,i,j);
        filter_cell(p,Fo,i,j);
        }
    }
}

// fnpf_breaking::filter at cell i, j of the slice f (double-float), A 361 outer and A 362 inner iterations
void fnpf_device::filter_cell(lexer *p, int f, int i, int j)
{
    auto qq = [&](int ii, int jj){ return long(ii-p->imin)*p->jmax + (jj-p->jmin); };
    auto F = [&](int ii, int jj){ return vald(f,qq(ii,jj)); };
    auto wet = [&](int ii, int jj){ return p->wet[qq(ii,jj)]; };
    const int outer_iter = p->A361, inner_iter = p->A362;
    double he,hw,hn,hs,hp,dhe,dhw,dhn,dhs,dhp,fij;

    // A343 2/3: never filter a dry cell, dry neighbours as mirror cells
    if(p->A343>=2)
    {
        if(wet(i,j)==0)
        return;

        const bool ws = (wet(i-1,j)==1);
        const bool wn = (wet(i+1,j)==1);
        const bool we_ = (wet(i,j-1)==1 || p->j_dir==0);
        const bool ww = (wet(i,j+1)==1 || p->j_dir==0);

        if(!(ws && wn && we_ && ww))
        {
            const double cw = (p->j_dir==1) ? 0.125 : 0.25;

            for(int qn=0;qn<outer_iter;++qn)
            {
                hp = F(i,j);
                hs = ws ? F(i-1,j) : hp;
                hn = wn ? F(i+1,j) : hp;
                he = (p->j_dir==1 && we_) ? F(i,j-1) : hp;
                hw = (p->j_dir==1 && ww) ? F(i,j+1) : hp;

                if(p->j_dir==1)
                fij = 0.5*hp + cw*(hs + hn + he + hw);
                else
                fij = 0.5*hp + cw*(hs + hn);

                for(int qqn=0;qqn<inner_iter;++qqn)
                {
                    const double d0 = hp - fij;

                    dhs = ws ? hs - F(i-1,j) : d0;
                    dhn = wn ? hn - F(i+1,j) : d0;
                    dhe = (p->j_dir==1 && we_) ? he - F(i,j-1) : d0;
                    dhw = (p->j_dir==1 && ww) ? hw - F(i,j+1) : d0;

                    if(p->j_dir==1)
                    dhp = 0.5*d0 + cw*(dhs + dhn + dhe + dhw);
                    else
                    dhp = 0.5*d0 + cw*(dhs + dhn);

                    fij += dhp;
                }

                setd(f,qq(i,j),fij);
            }
            return;
        }
    }

    for(int qn=0;qn<outer_iter;++qn)
    {
        hp = F(i,j);
        hs = F(i-1,j);
        hn = F(i+1,j);
        he = p->j_dir==1 ? F(i,j-1) : 0.0;
        hw = p->j_dir==1 ? F(i,j+1) : 0.0;

        if(p->j_dir==0)
        fij = 0.5*hp + 0.25*(hs + hn);
        else
        fij = 0.5*hp + 0.125*(hs + hn + he + hw);

        for(int qqn=0;qqn<inner_iter;++qqn)
        {
            dhp = hp - fij;
            dhs = hs - F(i-1,j);
            dhn = hn - F(i+1,j);

            if(p->j_dir==0)
            dhp = 0.5*dhp + 0.25*(dhs + dhn);
            else
            {
            dhe = he - F(i,j-1);
            dhw = hw - F(i,j+1);
            dhp = 0.5*dhp + 0.125*(dhs + dhn + dhe + dhw);
            }

            fij += dhp;
        }

        setd(f,qq(i,j),fij);
    }
}

// A 350 4, 5: the CPU's breaking (fnpf_breaking::breaking_barthelemy) on the host with the stage values of the device:
// in the first stage of a step the crest tracking from the state at t^n (c->eta, c->Fifsf, c->WL), the viscosity and
// the flags, in every stage the filter of A 352; their results and the changed stage values back, the coefficient of
// the absorbing pressure of A 350 5, the largest viscosity per row (FNK_brow)
void fnpf_device::breaking_host(lexer *p, int s, int Eo)
{
    if(pfs==nullptr || !sync())
    return;

    if(hbe==nullptr)
    {
    hbe = new slice4(p);
    hbf = new slice4(p);
    hbn = new slice4(p);
    }

    const int Fo = Eo + (FA_F0-FA_E0);
    const double balpha = s==1 ? 0.5 : 1.0;

    // the stage values (the last stage works on the state itself, as fnpf_RK3)
    slice &e = Eo==FA_E0 ? cc->eta : *hbe;
    slice &f = Fo==FA_F0 ? cc->Fifsf : *hbf;
    std::vector<double> se(NS), sf(NS);

    for(long q=0; q<NS; ++q)
    {
    se[q] = e.V[q] = vald(Eo,q);
    sf[q] = f.V[q] = vald(Fo,q);
    hbn->V[q] = vald(FA_EN,q);
    cc->WL.V[q] = val(FA_WL,q);

        if(p->A350==2)
        {
        cc->Ex.V[q] = val(FA_EX,q);
        cc->Ey.V[q] = val(FA_EY,q);
        }

        if(s==0)
        {
        cc->eta.V[q] = vald(FA_E0,q);
        cc->Fifsf.V[q] = vald(FA_F0,q);
        }
    }

    pfs->breaking(p,cc,pgcc,e,*hbn,f,balpha);

    for(long q=0; q<NS; ++q)
    {
    if(e.V[q]!=se[q]) setd(Eo,q,e.V[q]);
    if(f.V[q]!=sf[q]) setd(Fo,q,f.V[q]);
    set(FA_VB,q,cc->vb.V[q]);
    set(FA_BRK,q,double(cc->breaking.V[q]));
    }

    const double *pa = pfs->absorb_pa();

    if(p->A350==5 && s==0 && pa!=nullptr)
    for(long q=0; q<NS; ++q)
    set(FA_PA,q,pa[q]);

    if(p->A352>0)
    {
    ghost(Eo,FI_GE);
    ghost(Fo,FI_GF);
    }

    fnk_host_par H = *H0;
    H.n = H.knox;
    H.a[0] = int(offF[FA_BRK]); H.a[1] = int(offF[FA_VB]); H.a[2] = int(offF[FA_RM]);
    run(FNK_brow,H);
}

// B 98 3, 4: iowave::inflow_fnpf on the host with the stage values of the device at the inflow columns: the ghost cells of
// eta and Fifsf in front of them and Uin of the face (the wave theory or the wave maker, active absorption with B 98 4
// from eta of the stage); ZSN of the columns from WL of the last fsfdisc, as sigma_update left them for the CPU
void fnpf_device::inflow_host(lexer *p, int Eo, int Fo)
{
    if(pfl==nullptr || !sync())
    return;

    const double t0 = pgcc->timer();

    if(hie==nullptr)
    {
    hie = new slice4(p);
    hif = new slice4(p);
    }

    int i,j,k;
    const int nz = p->knoz;
    slice &e = *hie;
    slice &f = *hif;

    inflow_zsn(p);

    for(int n=0; p->B98>2 && n<p->gcslin_count; ++n)
    {
        i = p->gcslin[n][0];
        j = p->gcslin[n][1];

        for(int m=-3; m<=1; ++m)
        {
        const long q = long(i+m-p->imin)*p->jmax + (j-p->jmin);
        e.V[q] = vald(Eo,q);
        f.V[q] = vald(Fo,q);
        }

        // Uin of the stage before (bedbc_sig reads the ghost nodes of the last start7V)
        const long q = IJ;
        for(k=0; k<=nz; ++k)
        set(FA_UIO,long(k)*NS+q,val(FA_UIN,long(k)*NS+q));
    }

    // B 99 3 to 8: the columns of the active beach (iowave::active_beach_fnpf). Uin of this stage for the bed ghost
    // nodes too: it writes the ghost nodes of Fi before bedbc_sig reads them
    for(int n=0; p->B99>2 && n<p->gcslout_count; ++n)
    {
        i = p->gcslout[n][0];
        j = p->gcslout[n][1];

        for(int m=-1; m<=3; ++m)
        {
        const long q = long(i+m-p->imin)*p->jmax + (j-p->jmin);
        e.V[q] = vald(Eo,q);
        f.V[q] = vald(Fo,q);
        }
    }

    // B 98 8, B 99 8 (SIRW): the gauges in the tank
    if(pfl->fnpf_edge_gauges())
    ILOOP
    JLOOP
    e.V[IJ] = vald(Eo,IJ);

    pfl->inflow_fnpf(p,cc,pgcc,cc->Fi,cc->Uin,f,e);

    for(int n=0; p->B99>2 && n<p->gcslout_count; ++n)
    {
        i = p->gcslout[n][0];
        j = p->gcslout[n][1];

        for(int m=1; m<=3; ++m)
        {
        const long q = long(i+m-p->imin)*p->jmax + (j-p->jmin);
        setd(Fo,q,f.V[q]);
        }

        const long q = IJ;
        for(k=0; k<=nz; ++k)
        {
        const double u = p->flag7[FIJK]>0 ? cc->Uin[FIp1JK] : 0.0;
        set(FA_UIN,long(k)*NS+q,u);
        set(FA_UIO,long(k)*NS+q,u);
        }
    }

    for(int n=0; p->B98>2 && n<p->gcslin_count; ++n)
    {
        i = p->gcslin[n][0];
        j = p->gcslin[n][1];

        for(int m=-3; m<=-1; ++m)
        {
        const long q = long(i+m-p->imin)*p->jmax + (j-p->jmin);
        setd(Eo,q,e.V[q]);
        setd(Fo,q,f.V[q]);
        }

        const long q = IJ;
        for(k=0; k<=nz; ++k)
        set(FA_UIN,long(k)*NS+q,p->flag7[FIJK]>0 ? cc->Uin[FIm1JK] : 0.0);
    }

    tinflow += pgcc->timer()-t0;
}

void fnpf_device::inflow_zsn(lexer *p)
{
    if(p->ZSN==nullptr || !sync())
    return;

    int i,j,k;
    const int marge = p->marge;

    const int nin = p->B98>2 ? p->gcslin_count : 0;
    const int nout = p->B99>2 ? p->gcslout_count : 0;

    for(int n=0; n<nin+nout; ++n)
    {
        i = n<nin ? p->gcslin[n][0] : p->gcslout[n-nin][0];
        j = n<nin ? p->gcslin[n][1] : p->gcslout[n-nin][1];

        const double wl = val(FA_WL,IJ), bd = cc->bed(i,j);

        for(k=0; k<=p->knoz; ++k)
        if(p->flag7[FIJK]>0)
        p->ZSN[FIJK] = p->ZN[KP]*wl + bd;
    }
}

void fnpf_device::break_info()
{
    if(!brk)
    return;

    vbmax = 0.0;
    nbrk = 0;

    for(int i=0; i<H0->knox; ++i)
    {
    vbmax = MAX(vbmax,val(FA_RM,2L*i));
    nbrk += long(val(FA_RM,2L*i+1)+0.5);
    }
}

// fnpf_fsfbc::damping of the slice f on the device: Jacobi sweeps of f/(alpha dt) - div(visc grad f) = f0/(alpha dt).
// A sweep reduces the error by q/(1+q) at least, q = alpha dt times the largest sum of the coefficients of a cell
// (alpha_eta vbmax cgeo): the number of sweeps for 1e-9 (single precision) or 1e-13 of the first change
void fnpf_device::damping(lexer *p, int f, double alpha, double alpha_eta)
{
    const double q = alpha*p->dt*alpha_eta*vbmax*cgeo;

    if(!(q>0.0))
    return;

    const double rho = q/(1.0+q);
    const double tol = bits==64 ? 1.0e-13 : 1.0e-9;
    long n = long(ceil(log(tol)/log(rho)));
    n = MAX(n,2L);
    n = MIN(n,20000L);
    n += n&1;

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    // f with its ghost cells as the start of the sweeps
    {
    fnk_host_par G = *H0;
    G.n = int(NS);
    G.a[0] = int(offF[f]); G.a[1] = int(offF[FA_J0]);
    run(FNK_copya,G);
    G.a[1] = int(offF[FA_J1]);
    run(FNK_copya,G);
    }

    H.ca = alpha_eta;
    H.cdt = alpha*p->dt;
    a[0] = int(offF[f]); a[3] = int(offF[FA_VB]); a[4] = int(offF[FA_TX]); a[5] = int(offF[FA_TY]);
    a[8] = dyn ? 1 : 0;

    for(long m=0; m<n; ++m)
    {
    a[1] = int(offF[(m&1)==0 ? FA_J0 : FA_J1]);
    a[2] = int(offF[(m&1)==0 ? FA_J1 : FA_J0]);
    run(FNK_damp,H);
    }

    // n is even: the result is in J0
    a[0] = int(offF[FA_J0]); a[1] = int(offF[f]);
    run(FNK_copyd,H);

    nsweep += n;
    ++ndamp;
}

// fnpf_fsfbc_wd::wetdry of a stage with A 343 1, A 337 >= 1, then coastline_eta: the clamp of the wet cells with
// WL <= A 344 (eta 1.1 A 344 - depth, Fifsf the mean of the wet neighbours), the volume back from the donors (A 334 1),
// WL = eta + depth with its ghost cells (the breaking criteria read it), eta in the coastline band
// the coastline (A 343 1, 2) from the wet mask p->wet: the bytes of the cells (fnk_wdb), the dry list; cols: the walls,
// the couplings and the activity of the columns as well
void fnpf_device::wd_mask(lexer *p, bool cols)
{
    int i,j;

    wd_bytes0(p);

    ILOOP
    JLOOP
    wd_bytes(p,i,j);

    wd_drylist(p);

    if(dyn)
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    wd_bytes2(p,ii,jj);

    if(cols)
    ILOOP
    JLOOP
    couplings(p,i,j);

    if(dyn)
    ILOOP
    JLOOP
    wd_bed(p,i,j);
}

// after a flag update (A 343 2) the masks around the cells it changed: the bytes of the cells within 3 (the front of
// A 336 and the WENO stencils), the columns and the bed curvature within 1; the bytes of the start of the step
// (FB_WD2) of the cells of this update and of the one before; the dry list
void fnpf_device::wd_local(lexer *p, const std::vector<int> &now, const std::vector<int> &last)
{
    const int nx = p->knox, ny = p->knoy;
    const int r = p->j_dir==1 ? 1 : 0;

    wd_bytes0(p);

    for(size_t n=0; n<now.size(); n+=2)
    for(int ii=std::max(0,now[n]-3); ii<=std::min(nx-1,now[n]+3); ++ii)
    for(int jj=std::max(0,now[n+1]-3*r); jj<=std::min(ny-1,now[n+1]+3*r); ++jj)
    wd_bytes(p,ii,jj);

    wd_drylist(p);

    for(size_t n=0; n<now.size(); n+=2)
    wd_bytes2(p,now[n],now[n+1]);

    for(size_t n=0; n<last.size(); n+=2)
    wd_bytes2(p,last[n],last[n+1]);

    for(size_t n=0; n<now.size(); n+=2)
    for(int ii=std::max(0,now[n]-1); ii<=std::min(nx-1,now[n]+1); ++ii)
    for(int jj=std::max(0,now[n+1]-r); jj<=std::min(ny-1,now[n+1]+r); ++jj)
    {
    couplings(p,ii,jj);
    wd_bed(p,ii,jj);
    }
}

// every cell of the slice, the ghost cells included: 1 wet, 128 a donor of the clamp (wet and in the domain); the
// other bits kept
void fnpf_device::wd_bytes0(lexer *p)
{
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    {
        const long q = long(ii-p->imin)*p->jmax + (jj-p->jmin);
        int b = B[offB[FB_WD]+q] & ~(1|128);

        if(p->wet[q]==1) b |= 1;
        if(p->wet[q]==1 && p->flagslice4[q]>0) b |= 128;

        B[offB[FB_WD]+q] = (unsigned char)b;
    }
}

// a cell of the domain: the front of A 336, the dry neighbours of velcalc_sig (A 343 2: or the cell dry itself), the
// wet WENO stencils
void fnpf_device::wd_bytes(lexer *p, int i, int j)
{
    const int w0 = p->j_dir==1 ? 1 : 0;
    auto wet = [&](int ii, int jj){ return p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)]; };
    const long q = long(i-p->imin)*p->jmax + (j-p->jmin);
    int b = B[offB[FB_WD]+q] & (1|128);

    if(p->A336==1 && wet(i,j)==1)
    for(int m=-3; m<=3; ++m)
    if(wet(i+m,j)==0 || (p->j_dir==1 && wet(i,j+m)==0))
    b |= 2;

    if(wet(i-1,j)==0 || wet(i+1,j)==0 || wet(i,j-1)==0 || wet(i,j+1)==0
    || wet(i-1,j-1)==0 || wet(i+1,j-1)==0 || wet(i-1,j+1)==0 || wet(i+1,j+1)==0
    || (dyn && wet(i,j)==0))
    b |= 4;

    bool xl=true, xr=true, yl=true, yr=true;
    for(int m=-3; m<=2; ++m) xl = xl && wet(i+m,j)>0;
    for(int m=-2; m<=3; ++m) xr = xr && wet(i+m,j)>0;
    for(int m=-3; m<=2; ++m) yl = yl && wet(i,j+m)>0;
    for(int m=-2; m<=3; ++m) yr = yr && wet(i,j+m)>0;

    if(xl) b |= 8;
    if(xr) b |= 16;
    if(yl || w0==0) b |= 32;
    if(yr || w0==0) b |= 64;

    B[offB[FB_WD]+q] = (unsigned char)b;
}

// A 343 2: 1 may wet and dry (fnpf_fsfbc_wd, wetcoast), 2 wet at the start of the step (lexer::wet_n)
void fnpf_device::wd_bytes2(lexer *p, int ii, int jj)
{
    const long q = long(ii-p->imin)*p->jmax + (jj-p->jmin);
    int b = 0;

    if(pfs!=nullptr && pfs->wd_runup(p,ii,jj)==1) b |= 1;
    if(p->wet_n[q]==1) b |= 2;

    B[offB[FB_WD2]+q] = (unsigned char)b;
}

// A 343 2: the bed curvature of a wet cell, 0 next to a dry cell (fnpf_fsfbc_wd::fsfdisc); a dry cell keeps its own
void fnpf_device::wd_bed(lexer *p, int i, int j)
{
    auto wet = [&](int ii, int jj){ return p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)]; };
    const long q = long(i-p->imin)*p->jmax + (j-p->jmin);

    if(!dyn || bxr.empty() || wet(i,j)!=1)
    return;

    set(FA_BXX,q,(wet(i-1,j)==0 || wet(i+1,j)==0) ? 0.0 : bxr[q]);

    if(p->j_dir==1)
    set(FA_BYY,q,(wet(i,j-1)==0 || wet(i,j+1)==0) ? 0.0 : byr[q]);
}

// the dry columns of the domain, in the order of the loops (their potential is kept by its place in this list)
void fnpf_device::wd_drylist(lexer *p)
{
    int i,j;
    long g = 0;

    ILOOP
    JLOOP
    if(p->wet[IJ]==0 && g<cap)
    {
    I[offI[FI_DRY]+2*g] = i;
    I[offI[FI_DRY]+2*g+1] = j;
    ++g;
    }

    ndry = g;
}

// A 343 2 in double-float: the cells whose flag the flag update of this step can change (fnk_wdc); none: the flag
// update is only its bookkeeping (fnpf_fsf::wd_flags_quiet)
long fnpf_device::wd_candidates(lexer *p, int Eo)
{
    fnk_host_par H = *H0;
    int *a = H.a;

    H.n = H.knox;
    a[0] = int(offF[Eo]); a[1] = int(offF[FA_DEP]); a[2] = int(offF[FA_DL]); a[3] = int(offB[FB_WD2]);
    a[4] = int(offF[FA_WCN]);
    run(FNK_wdc,H);

    if(!sync())
    return 1;

    long n = 0;

    for(int i=0; i<H0->knox; ++i)
    n += long(val(FA_WCN,i)+0.5);

    return n;
}

// the walls of column i, j (the solid walls, with the coastline the dry neighbours of a wet column), the couplings
// of its column data (fnpf_laplace_cds2::start) and its activity in the REEFMG hierarchy (a dry column is not solved)
void fnpf_device::couplings(lexer *p, int i, int j)
{
    int k;
    const int marge = p->marge;
    const long q = IJ;
    const int ny = p->knoy, nz = p->knoz;
    const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;

    k=0;
    const int c0 = FIJK;
    int wall = 0;
    if(p->flag7[c0-sI]<0) wall |= 1;
    if(p->flag7[c0+sI]<0) wall |= 2;
    if(p->flag7[c0-sJ]<0) wall |= 4;
    if(p->flag7[c0+sJ]<0) wall |= 8;

    // the coastline: a dry neighbour of a wet column is a wall (fnpf_laplace_cds2, bedbc_sig)
    if(wd && p->wet[IJ]==1)
    {
    if(p->wet[Im1J]==0) wall |= 1;
    if(p->wet[Ip1J]==0) wall |= 2;
    if(p->wet[IJm1]==0 && p->j_dir==1) wall |= 4;
    if(p->wet[IJp1]==0 && p->j_dir==1) wall |= 8;
    }

    B[offB[FB_WALL]+q] = (unsigned char)wall;

    // fnpf_laplace_cds2::start: the couplings and their sum, a wall's coupling on the diagonal
    const double dxn = 1.0/(p->DXP[IP]*p->DXN[IP]);
    const double dxs = 1.0/(p->DXP[IM1]*p->DXN[IP]);
    const double dyw = 1.0/(p->DYP[JP]*p->DYN[JP])*p->y_dir;
    const double dye = 1.0/(p->DYP[JM1]*p->DYN[JP])*p->y_dir;
    double hxy = dxn + dxs + dyw + dye;
    double mn = -dxn, ms = -dxs, mw = -dyw, me = -dye;

    if((wall&1)!=0) {hxy += ms; ms = 0.0;}
    if((wall&2)!=0) {hxy += mn; mn = 0.0;}
    if((wall&4)!=0) {hxy += me; me = 0.0;}
    if((wall&8)!=0) {hxy += mw; mw = 0.0;}

    double *h = &hst[(size_t(i)*size_t(ny)+size_t(j))*5];
    h[0] = mn; h[1] = ms; h[2] = mw; h[3] = me; h[4] = hxy;

    const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);

    // the device marks a column whose couplings sum to 0 as irregular (reefmg_device_kernels.h, rmg_smooth_mf: the
    // stored rows, which a regular column does not have): a wet column with walls on all four sides (a pocket of
    // the coastline; its sum the round-off of the walls) gets a sum of 1e-30, nothing against its vertical couplings
    const double h4 = (rmg!=nullptr && fabs(h[4])<=1.0e-12*(dxn+dxs+dyw+dye) && !(wd && p->wet[IJ]==0)) ? 1.0e-30 : h[4];

    for(int m=0; m<5; ++m)
    {
        if(rmg!=nullptr)
        {
        const double hm = m==4 ? h4 : h[m];
        float *mc = (float*)(B+rmgoff) + rmgaoff[RMG_MC], *mcl = (float*)(B+rmgoff) + rmgaoff[RMG_MCL];
        mc[long(m)*sk+qc] = float(hm);
        mcl[long(m)*sk+qc] = float(hm-double(float(hm)));
        }
        else
        set(FA_MC,long(m)*sk+qc,h[m]);
    }

    // every node of the column is an unknown from its column data (act 2, reefmg_device.h)
    if(rmg!=nullptr)
    {
    unsigned char *act = (unsigned char*)(B+rmgoff) + actb;
    for(int kk=0; kk<nz; ++kk)
    act[long(kk)*sk+qc] = (wd && p->wet[IJ]==0) ? 0 : 2;
    }
}

// A 343 2, the first stage of a step after the relaxation of eta: the flag update of the CPU (fnpf_fsf::wd_flags) on
// the stage values and the base state of the device, in double (N 60 3) with the rest of wetdry of the stage (true:
// wetdry of the device then only forms WL; a clamp of a cell on the criterion is decided by the rounding of the CPU,
// which double-float numbers do not have: there the device clamps with a margin); the cells it changed back to the
// device, the potential of the rewetted columns from Fifsf (the CPU sets their Fi), after a change of the flags the
// masks (wd_mask) and the potential of the dry columns kept from Fi of the last solve
bool fnpf_device::wd_update(lexer *p, int Eo, int Fo)
{
    if(pfs==nullptr || we==nullptr || !sync())
    return false;

    //  the time from here (the device has finished the stage so far) to the return
    struct tm_ {double &t; double t0; tm_(double &tt) : t(tt), t0(wtime()) {} ~tm_() {t += wtime()-t0;}} tm_wd(twd);

    const bool all = (bits==64);

    //  double-float: without a cell whose flag can change the flag update is only its bookkeeping
    if(!all && wd_candidates(p,Eo)==0)
    {
        if(pfs->wd_flags_quiet(p,cc,pgcc)<0)
        return false;

        ++nflag;
        ++nquiet;

        //  the start of the step of the cells of the last change
        for(size_t n=0; n<chg.size(); n+=2)
        wd_bytes2(p,chg[n],chg[n+1]);

        chg.clear();
        lastchg = 0;
        return false;
    }

    const int Fb = FA_F0;
    std::vector<double> se(NS), sf(NS), sb(NS), sg(NS);

    for(long q=0; q<NS; ++q)
    {
    se[q] = we->V[q] = vald(Eo,q);
    sf[q] = wf->V[q] = vald(Fo,q);
    sb[q] = cc->eta.V[q] = vald(FA_E0,q);
    sg[q] = cc->Fifsf.V[q] = vald(Fb,q);
    }

    const int n = pfs->wd_flags(p,cc,pgcc,*we,*wf,all);
    ++nflag;

    if(n<0)
    return false;

    for(long q=0; q<NS; ++q)
    {
    if(we->V[q]!=se[q]) setd(Eo,q,we->V[q]);
    if(wf->V[q]!=sf[q]) setd(Fo,q,wf->V[q]);
    if(cc->eta.V[q]!=sb[q]) setd(FA_E0,q,cc->eta.V[q]);
    if(cc->Fifsf.V[q]!=sg[q]) setd(Fb,q,cc->Fifsf.V[q]);
    }

    if(n>0)
    {
        int i,j,k;
        nchg += n;

        ILOOP
        JLOOP
        if(p->wet[IJ]==1 && p->wet_n[IJ]==0)
        {
            const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
            k=0;
            const int c0 = FIJK;

            for(int kk=0; kk<p->knoz; ++kk)
            set0(RMG_DX,FA_X,long(kk)*sk+qc,cc->Fi[c0+kk],true);
        }
    }

    std::vector<int> now;

    if(n>0)
    {
        int i,j;

        ILOOP
        JLOOP
        if(p->wet[IJ]!=p->wet_n[IJ])
        {
        now.push_back(i);
        now.push_back(j);
        }
    }

    if(n>0 || lastchg>0)
    wd_local(p,now,chg);

    if(n>0)
    coast_floor(p);

    chg.swap(now);

    if(n>0 && ndry>0)
    {
    fnk_host_par H = *H0;
    H.n = int(ndry);
    H.a[0] = l0(RMG_DX,FA_X);
    H.a[1] = int(offI[FI_DRY]);
    H.a[2] = int(offF[FA_XD]);
    H.a[3] = 1;
    run(FNK_dryx,H);
    }

    lastchg = n;
    return all;
}

void fnpf_device::wetdry(lexer *p, int Eo, int Fo, bool host)
{
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = int(offF[Eo]); a[1] = int(offF[Fo]); a[2] = int(offF[FA_DEP]); a[3] = int(offF[FA_DL]);
    a[5] = int(offF[FA_DV]); a[6] = int(offF[FA_NW]); a[7] = int(offF[FA_DFF]); a[8] = int(offF[FA_CF]);
    a[12] = dyn ? 1 : 0; a[13] = dyn ? int(offB[FB_WD2]) : 0; a[14] = host ? 1 : 0;
    run(FNK_wd1,H);

    a[10] = int(offF[FA_WL]); a[11] = p->A334==1 ? 1 : 0;
    run(FNK_wd2,H);

    if(nge>0)
    {
    fnk_host_par G = *H0;
    G.n = int(nge);
    G.a[0] = int(offF[FA_WL]);
    G.a[1] = int(offI[FI_GE]);
    run(FNK_ghosts,G);
    }

    if(!dyn)
    {
    a[0] = int(offF[Eo]); a[1] = int(offF[FA_CR]);
    run(FNK_cmul,H);
    }
}

// the targets of the generation zone by the device (fnk_wave) at the time of the targets of the CPU
void fnpf_device::wave_launch(lexer *p, ioflow *pflow)
{
    const long M = wv->M;
    const double t = p->wavetime;

    // wave_lib_irregular_1st::cache_time
    for(long m=0; m<M; ++m)
    {
    const double b = -wv->we[2*m]*t - wv->we[2*m+1];
    set(FA_WT,2*m,cos(b));
    set(FA_WT,2*m+1,sin(b));
    }

    fnk_host_par H = *H0;
    H.n = int(ngw);
    H.ca = (p->simtime>=p->wts && p->simtime<=p->wte) ? 1.0 : 0.0;
    H.cdt = wv->wD;
    H.svb = pflow->fnpf_device_ramp(p);
    int *a = H.a;
    a[0] = int(offF[FA_WC]); a[1] = int(offF[FA_WT]); a[2] = int(offF[FA_WCS]); a[3] = int(offF[FA_WSS]);
    a[4] = int(offF[FA_WK]); a[5] = int(offF[FA_ZTE]); a[6] = int(offF[FA_ZTF]); a[7] = int(offI[FI_WS]);
    a[8] = int(M);
    run(FNK_wave,H);
}

// after zones has set the targets of the CPU: the factor of the target of every column from the relaxation routines of
// the CPU with the targets 1, the targets of the device against those of the CPU, and the device from then on if they
// agree (to 1e-5 of the largest target in single precision)
void fnpf_device::wave_try(lexer *p, ghostcell *pgc, ioflow *pflow)
{
    wtried = true;

    const int *ws = I + offI[FI_WS];
    std::vector<double> he(ngw,0.0), hf(ngw,0.0);

    for(long g=0; g<ngw; ++g)
    {
    if(ws[2*g]>=0) he[g] = vald(FA_ZTE,ws[2*g]);
    if(ws[2*g+1]>=0) hf[g] = vald(FA_ZTF,ws[2*g+1]);
    }

    // the factors: f -> A f + B with B = c ramp target; the target of the device is B / (1 - A)
    const double rmp = pflow->fnpf_device_ramp(p);

    pflow->fnpf_device_probe(p,pgc,1.0);

    for(int m=0; m<2; ++m)
    {
        const std::vector<int> &zc = m==0 ? zce : zcf;

        for(int q : zc)
        z0->V[q] = 0.0;

        if(m==0)
        pflow->eta_relax(p,pgc,*z0);
        else
        pflow->fifsf_relax(p,pgc,*z0);

        for(long g=0; g<ngw; ++g)
        {
        const int sl = ws[2*g+m];
        const double w = sl>=0 ? val(m==0 ? FA_ZWE : FA_ZWF,sl) : 0.0;
        set(FA_WK,2*g+m,(sl>=0 && w!=0.0) ? z0->V[wv->cq[g]]/(rmp*w) : 0.0);
        }
    }

    wave_launch(p,pflow);

    if(!sync())
    return;

    double de=0.0, df=0.0, ve=0.0, vf=0.0;

    for(long g=0; g<ngw; ++g)
    {
        if(ws[2*g]>=0)
        {
        de = MAX(de,fabs(vald(FA_ZTE,ws[2*g])-he[g]));
        ve = MAX(ve,fabs(he[g]));
        }

        if(ws[2*g+1]>=0)
        {
        df = MAX(df,fabs(vald(FA_ZTF,ws[2*g+1])-hf[g]));
        vf = MAX(vf,fabs(hf[g]));
        }
    }

    const double tol = bits==64 ? 1.0e-10 : 1.0e-5;
    const bool good = std::isfinite(de) && std::isfinite(df) && de<=tol*ve && df<=tol*vf && (ve>0.0 || vf>0.0);

    std::ostringstream o;
    o<<"the wave theory of the generation zone ("<<wv->M<<" components, "<<ngw<<" columns) "
     <<(good ? "on the device from step " : "stays on the CPU (step ")<<p->count<<(good ? "" : ")")
     <<": the targets of the device against those of the CPU, eta "<<std::setprecision(3)<<de<<" m (largest "<<ve
     <<" m), Fifsf "<<df<<" (largest "<<vf<<")";
    wnote = o.str();

    if(good)
    {
    wmode = 1;
    pflow->fnpf_device_targets(true);
    return;
    }

    // the targets of the CPU again
    for(long g=0; g<ngw; ++g)
    {
    if(ws[2*g]>=0) setd(FA_ZTE,ws[2*g],he[g]);
    if(ws[2*g+1]>=0) setd(FA_ZTF,ws[2*g+1],hf[g]);
    }
}

void fnpf_device::waves_off()
{
    if(wmode==1 && pfl!=nullptr)
    pfl->fnpf_device_targets(false);

    wmode = 0;
    wtried = true;
}

// ---------------------------------------------------------------------------------------------------------------------

fnpf_device::fnpf_device(lexer *p, fdm_fnpf *c, ghostcell *pgc, ioflow *pflow, std::string &err)
{
    cc = c;
    pgcc = pgc;
    const int kind = p->N60;

    if(kind==1)
    {
#if REEF3D_FNPF_METAL
    be = fnpf_device_metal_create(err);
#else
    err = "the Metal GPU is available on macOS only (N 60 2: the reference device)";
#endif
    }

    else
    if(kind==3)
    be = new fnf_reference<double>();

    else
    be = new fnf_reference<float>();

    if(be==nullptr)
    return;

    bits = be->bits();
    NS = long(p->imax)*long(p->jmax);
    {
    const char *ck = getenv("REEF3D_FNPF_DEVICE_CHECK");
    chk = (ck!=nullptr && (ck[0]=='1' || ck[0]=='2') && bits==32);
    chkvar = (chk && ck[0]=='2');
    }

    const int nx = p->knox, ny = p->knoy, nz = p->knoz;
    const int mg = p->marge;
    const int marge = mg;
    const bool h16 = (p->N21!=32);
    const bool l0b = (bits==32);

    // the layout of level 0
    const rmg_layout lay(nx,ny,nz,h16,false,true,true);
    hh = lay.hh;
    si = lay.si;
    sk = int(lay.sk);
    n0 = lay.sk*nz;

    // the ghost cells of eta and Fifsf, the zones
    std::vector<int> ge, gf;

    std::vector<int> gz, g1;
    brk = (p->A350>=1 && p->A350<=5);
    th = (p->A310==5);
    hbrk = (p->A350>=2 && p->A350<=5);

    if(brk && (!probe(p,pgc,50,gz,err) || !probe(p,pgc,1,g1,err)))
    {
    delete be;
    be = nullptr;
    return;
    }

    if(!probe(p,pgc,p->j_dir==1 ? 55 : 155,ge,err) || !probe(p,pgc,p->j_dir==1 ? 60 : 160,gf,err) || !zones_ini(p,pgc,pflow,err))
    {
    delete be;
    be = nullptr;
    return;
    }

    // the wave theory of the generation zone as the device can evaluate it
    pfl = pflow;
    wv = new ::fnpf_device_waves;
    {
    std::string wno = pflow->fnpf_device_waves(p,pgc,wv);

    if(wno.empty() && wv->cq.empty())
    wno = "no generation zone";

    if(wno.empty() && double(wv->cq.size())*double(wv->M)*8.0>2.0e9)
    wno = "the phases of the components need more than 2 GB";

    if(!wno.empty())
    {
    if(wno!="no wave generation" && wno!="no generation zone")
    wnote = "the wave theory of the generation zone stays on the CPU: "+wno;
    delete wv;
    wv = nullptr;
    }
    }
    ngw = wv!=nullptr ? long(wv->cq.size()) : 0;

    nge = long(ge.size()/2);
    ngz = long(gz.size()/2);
    ng1 = long(g1.size()/2);
    ngf = long(gf.size()/2);
    nze = long(zce.size());
    nzf = long(zcf.size());

    // the arrays
    long len[FA_N];
    for(int a=0; a<FA_N; ++a)
    len[a] = NS;
    for(int a=FA_E0; a<=FA_F2; ++a)
    len[a] = 2*NS;
    len[FA_CS] = 4*NS;
    len[FA_TX] = long(nx+6)*FNK_TW;
    len[FA_TY] = long(ny+6)*FNK_TW;
    len[FA_ZB] = len[FA_ZT] = 4;
    len[FA_ZK] = 2*nz;
    len[FA_SZW] = 8;
    len[FA_ZTE] = 2*nze;
    len[FA_ZWE] = nze;
    len[FA_ZTF] = 2*nzf;
    len[FA_ZWF] = nzf;
    len[FA_FN] = 2*n0;

    // A 321: the start values from the solutions kept (REEF3D_FNPF_DEVICE_SV=<degree>, 0: those of the CPU step)
    svh = 0;
    if(p->A321>=1 && p->N60!=3 && p->X10==0)
    {
    svh = 3;
    const char *e1 = getenv("REEF3D_FNPF_DEVICE_SV");
    if(e1!=nullptr && e1[0]!=0)
    svh = MAX(0,MIN(3,atoi(e1)));
    }
    len[FA_SH] = svh>0 ? 3L*long(svh+1)*n0 : 0;

    // A 430: the tolerance of the stage solves (not with resolved bodies: the rows of their columns are the host's)
    a430 = (p->A430>0.0 && p->N60!=3 && p->X10==0);
    len[FA_BS] = a430 ? 6*NS : 0;
    len[FA_BR] = a430 ? 6L*nx : 0;
    sh_q0 = long(nz-1)*lay.sk + long(nx/2+1)*lay.si + (((nx/2)+(ny/2))&1)*lay.hh + ((ny/2+1)>>1);
    len[FA_X] = len[FA_R] = l0b ? 0 : 2*n0;
    len[FA_MC] = l0b ? 0 : long(RMG_MCN)*lay.sk;
    len[FA_ML] = l0b ? 0 : 4*nz;
    len[FA_WC] = wv!=nullptr ? 5L*wv->M : 0;
    len[FA_WT] = wv!=nullptr ? 2L*wv->M : 0;
    len[FA_WCS] = len[FA_WSS] = wv!=nullptr ? ngw*wv->M : 0;
    len[FA_WK] = 2*ngw;
    len[FA_EN] = (brk || th) ? 2*NS : 0;
    len[FA_J0] = len[FA_J1] = brk ? 2*NS : 0;
    for(int m=FA_TWN; m<=FA_TRE; ++m)
    len[m] = th ? NS : 0;
    len[FA_TTE] = len[FA_TR0] = len[FA_TRS] = th ? 2*NS : 0;
    len[FA_TRF] = th ? NS : 0;
    len[FA_TTF] = len[FA_TGA] = len[FA_TBD] = len[FA_TCH] = th ? 2*NS : 0;
    len[FA_TXO] = (th && l0b) ? long(nz)*NS : 0;
    len[FA_TRG] = (th && l0b) ? NS : 0;
    len[FA_TTG] = len[FA_TA0] = len[FA_TA1] = (th && l0b) ? 2*NS : 0;
    len[FA_TCR] = (th && l0b) ? 3L*nx+1 : 0;
    len[FA_TSE] = len[FA_TSF] = (th && l0b) ? 2*NS : 0;
    len[FA_TSN] = len[FA_TSM] = len[FA_TSJ] = len[FA_TSK] = (th && l0b) ? NS : 0;
    len[FA_TSV] = (th && l0b && brk) ? NS : 0;
    cvis = (brk && !hbrk && p->A343>=1 && p->A358==1 && p->A346>0.0);
    len[FA_VC] = cvis ? NS : 0;

    // the time step of the cut-off mode: RK3 with N 48 2, A 310 5 with the step on the device. Not with the moving
    // coastline and with resolved bodies
    nrate = ((th ? l0b : fnpf_timestep::rule(p)==2) && p->A343!=2 && p->X10==0) ? fnpf_timestep::dtn_table(p,nullptr,rlq0,rdlq) : 0;
    len[FA_TSD] = nrate>0 ? 3L*nx+2L*ny+nrate+2 : 0;
    len[FA_BRK] = len[FA_KX] = len[FA_KY] = len[FA_KD] = len[FA_VB] = brk ? NS : 0;
    len[FA_RM] = brk ? 2L*nx : 0;
    len[FA_VM] = 3L*nx;
    wd = (p->A343==1 || p->A343==2);
    dyn = (p->A343==2);
    ndry = 0;
    if(wd)
    {
    int i,j;
    ILOOP
    JLOOP
    if(p->wet[IJ]==0)
    ++ndry;
    }
    //  A 343 2: any column may become dry
    cap = dyn ? long(nx)*long(ny) : ndry;
    len[FA_XD] = 2*cap*nz;
    len[FA_WDK] = wd ? 7 : 0;
    len[FA_WCN] = dyn ? nx : 0;
    len[FA_PA] = p->A350==5 ? NS : 0;
    inflow = (p->B98==3 || p->B98==4 || p->B99>2);
    len[FA_UIN] = len[FA_UIO] = inflow ? NS*long(nz+1) : 0;
    len[FA_MSB] = inflow ? NS : 0;
    len[FA_DL] = len[FA_NW] = len[FA_CF] = wd ? NS : 0;
    len[FA_CR] = wd ? 3*NS : 0;
    len[FA_DV] = len[FA_DFF] = wd ? 2*NS : 0;
    bod = (p->X10>0 && p->N60!=3);
    len[FA_PD] = bod ? 2*NS : 0;
    len[FA_PB] = bod ? 2*n0 : 0;
    len[FA_PV] = bod ? 2*(4 + 2*long(nx) + 2*long(ny)) : 0;
    npsi = bod ? 1 + 6*long(MAX(1,p->X20)) : 0;
    len[FA_PS] = 2*n0*npsi;
    n0x = n0;

    offF[0]=0;
    for(int a=0; a<FA_N; ++a)
    offF[a+1] = offF[a] + ((len[a]+3)/4)*4;

    // the solve on the device (N 60 1/2): the hierarchy of reefmg_core::device_setup for one rank, level 0 in B
    std::vector<rmg_level_desc> rdesc;
    std::vector<std::vector<double> > rhx, rhy;
    const long page = sysconf(_SC_PAGESIZE)>0 ? sysconf(_SC_PAGESIZE) : 16384;
    long lb[FB_N];
    lb[FB_WALL] = NS;
    lb[FB_RMG] = 0;
    lb[FB_WD] = wd ? NS : 0;
    lb[FB_WD2] = dyn ? NS : 0;

    if(l0b)
    {
        std::vector<double> gx(nx+2,1.0), gy(ny+2,1.0);

        for(int ii=0; ii<nx+2; ++ii)
        gx[ii] = p->DXN[mg-1+ii];
        for(int jj=0; jj<ny+2; ++jj)
        gy[jj] = p->DYN[mg-1+jj];
        gx[0] = gx[1]; gx[nx+1] = gx[nx];
        gy[0] = gy[1]; gy[ny+1] = gy[ny];

        double Hx=0.0, Hy=0.0;
        for(int ii=0; ii<nx; ++ii) Hx += gx[ii+1];
        for(int jj=0; jj<ny; ++jj) Hy += gy[jj+1];
        Hx /= MAX(nx,1);
        Hy /= MAX(ny,1);

        rmg_level_desc d0 = {nx,ny,nz,1,1,0};
        d0.mf = 2;
        d0.df = 1;
        rdesc.push_back(d0);
        rhx.push_back(gx);
        rhy.push_back(gy);

        int ax=nx, ay=ny;
        const int maxlevel = p->N13;

        while(maxlevel<=0 || int(rdesc.size())-1<maxlevel)
        {
            const bool cx = ax>=8 || (ax>=2 && ay>=8);
            const bool cy = ay>=8 || (ay>=2 && ax>=8);
            int rx = cx ? 2 : 1, ry = cy ? 2 : 1;

            if(cx && cy)
            {
            const double r = Hx/Hy;
            if(r> 1.41421356) rx=1;
            if(r< 0.70710678) ry=1;
            }

            if(rx==1 && ry==1)
            break;

            const int bx = (rx==2) ? (ax+1)/2 : ax;
            const int by = (ry==2) ? (ay+1)/2 : ay;
            if(rx==2) Hx *= 2.0;
            if(ry==2) Hy *= 2.0;

            const std::vector<double> &px = rhx.back(), &py = rhy.back();
            std::vector<double> cxw(bx+2,1.0), cyw(by+2,1.0);

            for(int I0=0; I0<bx; ++I0)
            {
                double w=0.0;
                for(int q=0; q<rx; ++q) if(rx*I0+q<ax) w += px[rx*I0+q+1];
                cxw[I0+1] = (w>0.0 ? w : 1.0);
            }

            for(int J0=0; J0<by; ++J0)
            {
                double w=0.0;
                for(int q=0; q<ry; ++q) if(ry*J0+q<ay) w += py[ry*J0+q+1];
                cyw[J0+1] = (w>0.0 ? w : 1.0);
            }

            cxw[0] = cxw[1]; cxw[bx+1] = cxw[bx];
            cyw[0] = cyw[1]; cyw[by+1] = cyw[by];

            rmg_level_desc dl = {bx,by,nz,rx,ry,0};
            rdesc.push_back(dl);
            rhx.push_back(cxw);
            rhy.push_back(cyw);
            ax=bx;
            ay=by;
        }

        lb[FB_RMG] = lay.bytes + 2*page;
        rmgbytes = lay.bytes;
        for(int m=0; m<RMG_NARRAY && m<64; ++m)
        rmgaoff[m] = lay.off[m]/4;
        actb = lay.off[RMG_ACT];
    }

    offB[0]=0;
    for(int a=0; a<FB_N; ++a)
    offB[a+1] = offB[a] + ((lb[a]+15)/16)*16;

    long li[FI_N];
    li[FI_GE] = 2*nge;
    li[FI_GF] = 2*ngf;
    li[FI_ZE] = nze;
    li[FI_ZF] = nzf;
    li[FI_WS] = 2*ngw;
    li[FI_GZ] = 2*ngz;
    li[FI_G1] = 2*ng1;
    li[FI_DRY] = 2*cap;

    offI[0]=0;
    for(int a=0; a<FI_N; ++a)
    offI[a+1] = offI[a] + ((li[a]+3)/4)*4;

    if(offF[FA_N]>=2147483647L || 2*n0>=2147483647L || lay.bytes/4>=2147483647L)
    {
    err = "the grid is too large for the indices of the device";
    delete be;
    be = nullptr;
    return;
    }

    if(!be->alloc(offF[FA_N],offB[FB_N],offI[FI_N],F,B,I,err))
    {
    delete be;
    be = nullptr;
    return;
    }

    bytes = offF[FA_N]*(bits/8) + offB[FB_N] + 4*offI[FI_N];

    // the REEFMG device of the solve, its level 0 in B (page aligned)
    if(l0b)
    {
        const uintptr_t at = (uintptr_t)(B + offB[FB_RMG]);
        rmgoff = offB[FB_RMG] + long((page - long(at%uintptr_t(page)))%page);
        std::memset(B+rmgoff,0,size_t(lay.bytes));

        std::string e;
        rmg = reefmg_device_create(kind==1 ? 1 : 2,e);

        if(rmg!=nullptr && !rmg->build(rdesc,0,0,h16,B+rmgoff,e))
        {
        delete rmg;
        rmg = nullptr;
        }

        if(rmg==nullptr)
        {
        err = "the REEFMG device of the solve: "+e;
        delete be;
        be = nullptr;
        return;
        }

        rmglev = int(rdesc.size());
        for(int l=0; l<rmglev; ++l)
        {
        float *hx = (float*)rmg->arr(l,RMG_HX), *hy = (float*)rmg->arr(l,RMG_HY);
        for(int ii=0; ii<rdesc[l].nx+2; ++ii) hx[ii] = float(rhx[l][ii]);
        for(int jj=0; jj<rdesc[l].ny+2; ++jj) hy[jj] = float(rhy[l][jj]);
        }
    }

    // the lists
    for(size_t n=0; n<ge.size(); ++n) I[offI[FI_GE]+long(n)] = ge[n];
    for(size_t n=0; n<gf.size(); ++n) I[offI[FI_GF]+long(n)] = gf[n];
    for(size_t n=0; n<zce.size(); ++n) I[offI[FI_ZE]+long(n)] = zce[n];
    for(size_t n=0; n<zcf.size(); ++n) I[offI[FI_ZF]+long(n)] = zcf[n];
    for(size_t n=0; n<gz.size(); ++n) I[offI[FI_GZ]+long(n)] = gz[n];
    for(size_t n=0; n<g1.size(); ++n) I[offI[FI_G1]+long(n)] = g1[n];

    // the damping: the largest sum of the coefficients of a cell over its viscosity
    if(brk)
    {
        int i,j;
        cgeo = 0.0;

        SLICELOOP4
        cgeo = MAX(cgeo, 1.0/(p->DXP[IM1]*p->DXN[IP])*p->x_dir + 1.0/(p->DXP[IP]*p->DXN[IP])*p->x_dir
                       + 1.0/(p->DYP[JM1]*p->DYN[JP])*p->y_dir + 1.0/(p->DYP[JP]*p->DYN[JP])*p->y_dir);
    }

    // the wave theory: the constants of the components, the phases of the columns, their places among the targets
    if(wv!=nullptr)
    {
        const long M = wv->M;

        for(long n=0; n<5*M; ++n)
        set(FA_WC,n,wv->comp[n]);

        for(long n=0; n<ngw*M; ++n)
        {
        set(FA_WCS,n,double(wv->cs[n]));
        set(FA_WSS,n,double(wv->ss[n]));
        }

        std::vector<int> pe(NS,-1), pf(NS,-1);
        for(size_t n=0; n<zce.size(); ++n) pe[zce[n]] = int(n);
        for(size_t n=0; n<zcf.size(); ++n) pf[zcf[n]] = int(n);

        for(long g=0; g<ngw; ++g)
        {
        I[offI[FI_WS]+2*g] = pe[wv->cq[g]];
        I[offI[FI_WS]+2*g+1] = pf[wv->cq[g]];
        }

        // the phases are on the device now
        std::vector<float>().swap(wv->cs);
        std::vector<float>().swap(wv->ss);
    }

    // the grid part of the parameters
    H0 = new fnk_host_par;
    H0->imin = p->imin; H0->jmin = p->jmin; H0->jmax = p->jmax; H0->ns = int(NS);
    H0->knox = nx; H0->knoy = ny; H0->knoz = nz; H0->jdir = p->j_dir;
    H0->hh = hh; H0->si = si; H0->sk = sk;
    H0->l0b = l0b ? 1 : 0;
    H0->l0o = int(rmgoff);
    H0->g = fabs(p->W22);
    H0->ydir = p->y_dir;
    H0->wt = p->A318;
    H0->n61 = p->N61;
    H0->icl = 5 - p->origin_i;

    // the double-float arithmetic of the device: 1 + 2^-30 plus 2^-40 has to keep both small parts (a compiler
    // that reassociates the sums of fnk_two_sum loses them, and the state is then single precision)
    if(bits==32)
    {
        const long q = long(0-p->imin)*p->jmax + (0-p->jmin);
        const double lo = 1.0/1073741824.0, inc = lo/1024.0;
        float *f = (float*)F;

        f[offF[FA_E0]+2*q] = 1.0f;
        f[offF[FA_E0]+2*q+1] = float(lo);
        f[offF[FA_KE]+q] = float(inc);

        fnk_host_par H = *H0;
        H.i0 = 0; H.j0 = 0; H.ni = 1; H.nj = 1;
        H.ca = 0.0;
        H.cdt = 1.0;
        H.a[0] = int(offF[FA_E0]); H.a[1] = int(offF[FA_E0]); H.a[2] = int(offF[FA_E1]); H.a[3] = int(offF[FA_KE]);
        H.a[4] = int(offF[FA_F0]); H.a[5] = int(offF[FA_F0]); H.a[6] = int(offF[FA_F1]); H.a[7] = int(offF[FA_KF]);
        be->launch(FNK_rk,H);

        std::string e;
        const bool good = be->sync(e);
        const double got = double(f[offF[FA_E1]+2*q]) + double(f[offF[FA_E1]+2*q+1]);

        if(!good || got!=1.0+lo+inc)
        {
        err = good ? "the double-float arithmetic of the device is not exact (the kernels were compiled with unsafe math)" : e;
        delete rmg;
        rmg = nullptr;
        delete be;
        be = nullptr;
        return;
        }

        f[offF[FA_E0]+2*q] = f[offF[FA_E0]+2*q+1] = f[offF[FA_KE]+q] = 0.0f;
        f[offF[FA_E1]+2*q] = f[offF[FA_E1]+2*q+1] = 0.0f;
    }

    // ---- the static fields
    int i,j,k;

    // the tables of x and y: the WENO coefficients of the grid (weno_nug_func) and the spacings
    {
    ddweno_f_nug wn(p);
    const int kn[2] = {nx,ny};
    double ****qf[2] = {wn.qfx,wn.qfy};
    double ***cf[2] = {wn.cfx,wn.cfy};
    double ****isf[2] = {wn.isfx,wn.isfy};
    const double *DP[2] = {p->DXP,p->DYP};
    const double *DN[2] = {p->DXN,p->DYN};
    const int at[2] = {FA_TX,FA_TY};

    for(int d=0; d<2; ++d)
    for(int m=-3; m<kn[d]+3; ++m)
    {
        const long t = long(m+3)*FNK_TW;
        const int M = m+mg;

        if(m>=0 && m<kn[d])
        for(int r=0; r<6; ++r)
        {
            set(at[d],t+2*r,qf[d][M][0][r][0]);
            set(at[d],t+2*r+1,qf[d][M][0][r][1]);
            set(at[d],t+12+r,cf[d][M][0][r]);
            for(int cc=0; cc<3; ++cc)
            set(at[d],t+18+3*r+cc,isf[d][M][0][r][cc]);
        }

        set(at[d],t+36,DP[d][M]);
        set(at[d],t+37,DN[d][M]);
        set(at[d],t+38,M>=1 ? DP[d][M]+DP[d][M-1] : DP[d][M]);
    }
    }

    // the nodes of the bed and of the free surface, the layers
    k=0;
    set(FA_ZB,0,p->ZN[KP]);
    set(FA_ZB,1,p->DZN[KP]);
    set(FA_ZB,2,p->DZN[KM1]);
    set(FA_ZB,3,p->DZP[KM1]);

    k=nz;
    set(FA_ZT,0,p->ZN[KP]);
    set(FA_ZT,1,p->DZN[KP]);

    for(k=0; k<nz; ++k)
    {
    set(FA_ZK,2*k,p->ZN[KP]);
    set(FA_ZK,2*k+1,p->DZN[KP]+p->DZN[KM1]);
    }

    // Fz: the stencil of fnpf_sz_weights::eval for weno5 (5, 3 or 2 points)
    {
    fnpf_sz_weights szw(p);
    int npt = 2;
    if(szw.weights(3)!=nullptr) npt = 3;
    if(szw.weights(5)!=nullptr) npt = 5;
    const double *wz = szw.weights(npt);

    H0->npt = npt;
    for(int m=0; m<npt; ++m)
    set(FA_SZW,m,wz[m]);
    }

    // the time step of the cut-off mode; A 310 5: the maps of the zones are 1 and 0 outside
    rate_ini(p);

    if(th && l0b)
    for(long q=0; q<NS; ++q)
    {
    set(FA_TRE,q,1.0);
    set(FA_TRF,q,1.0);
    set(FA_TRG,q,1.0);
    setd(FA_TTE,q,0.0);
    setd(FA_TTF,q,0.0);
    setd(FA_TTG,q,0.0);
    }

    // the depth and its slopes, the walls, the horizontal couplings of the columns
    hst.assign(size_t(nx)*size_t(ny)*5,0.0);

    for(long q=0; q<NS; ++q)
    {
    set(FA_BX,q,c->Bx.V[q]);
    set(FA_BY,q,c->By.V[q]);
    set(FA_BXX,q,c->Bxx.V[q]);
    set(FA_BYY,q,c->Byy.V[q]);
    }

    const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;

    ILOOP
    JLOOP
    {
        const long q = IJ;
        set(FA_DEP,q,p->wd - c->bed(i,j));

        couplings(p,i,j);
    }

    // B 98 3, 4: the columns of the inflow face (ghostcell::fivec: bc 1 at i-1 next to a wall)
    if(inflow)
    for(int n=0; p->B98>2 && n<p->gcslin_count; ++n)
    {
        i = p->gcslin[n][0];
        j = p->gcslin[n][1];

        const long q = IJ;

        if((B[offB[FB_WALL]+q]&1)!=0 && c->bc(i-1,j)==1)
        B[offB[FB_WALL]+q] |= 16;
    }

    // B 99 3 to 8: the columns of the active beach (bc 2 at i+1 next to a wall)
    if(inflow)
    for(int n=0; p->B99>2 && n<p->gcslout_count; ++n)
    {
        i = p->gcslout[n][0];
        j = p->gcslout[n][1];

        const long q = IJ;

        if((B[offB[FB_WALL]+q]&2)!=0 && c->bc(i+1,j)==2)
        B[offB[FB_WALL]+q] |= 32;
    }

    // the static coastline (A 343 1, fnpf_fsfbc_wd): the bytes of the cells (fnk_wdb), the factors of the coastline
    // band and of the dry cells (coastline_eta, _fi, _Fz, _vel_sl), the constants of the clamp, the low parts of the depth
    if(wd)
    {
        wd_mask(p,false);

        // the coastline band: as fnpf_fsfbc_wd (A 341, A 342), the factors of rb3, rb4, rb5
        double dist3 = 0.0;
        if(p->A341>0.0)
        dist3 = p->j_dir==0 ? p->A341*p->DXD : p->A341*0.5*(p->DXD+p->DYD);
        if(p->A342>0.0)
        dist3 = p->A342;
        const double dist4 = dist3, dist5 = 3.0*dist4;

        auto rb = [&](double dist, double x, double pw)
        {
            x = (dist - fabs(x))/dist;
            x = MAX(x,0.0);
            return 1.0 - (exp(pow(x,pw))-1.0)/(EE-1.0);
        };

        for(long q=0; q<3*NS; ++q)
        set(FA_CR,q,1.0);

        //  A 343 2: no coastline band and no factor of the dry cells (fnpf_fsfbc_wd::coastline_eta, _fi, _Fz, _vel_sl)
        if(p->A343==1)
        SLICELOOP4
        {
            const long q = IJ;
            const double cl = c->coastline(i,j);
            double r3 = 1.0, r4 = 1.0, r5 = 1.0;

            if((p->A347==1 || p->A347==2) && cl>=0.0 && cl<dist3)
            r3 = rb(dist3,cl,3.5);

            if(p->A347==1 || p->A347==3)
            {
            if(cl>=0.0 && cl<dist4) r4 = rb(dist4,cl,3.5);
            if(cl<0.0) r4 = 0.0;
            }

            if(cl>=0.0 && cl<dist5) r5 = rb(dist5,cl,1.5);
            if(cl<0.0) r5 = 0.0;

            if(cl>=0.0 && cl<dist5)
            ++ncoast;

            set(FA_CR,q,r3);
            set(FA_CR,NS+q,r4);
            set(FA_CR,2*NS+q,r5);
        }

        const double cr = c->wd_criterion, c11 = 1.1*c->wd_criterion;
        set(FA_WDK,0,cr);
        set(FA_WDK,1,bits==64 ? 0.0 : cr-double(float(cr)));
        set(FA_WDK,2,c11);
        set(FA_WDK,3,bits==64 ? 0.0 : c11-double(float(c11)));
        //  A 343 2: a dry cell rewetted without water is on the criterion, which the CPU does not clamp (eta + depth
        //  < A 344); in double-float eta + depth is A 344 only to its last digits
        set(FA_WDK,4,bits==64 ? 0.0 : 1.0e-12);
        //  A 343 2: the margin of the rewetting (A 331 A 344) and the tolerance of the search for the cells whose flag
        //  can change (wd_candidates)
        set(FA_WDK,5,p->A331*cr);
        set(FA_WDK,6,1.0e-8);

        SLICELOOP4
        {
            const double dp = p->wd - c->bed(i,j);
            set(FA_DL,IJ,bits==64 ? 0.0 : dp-double(float(dp)));
        }

        H0->wd = int(offB[FB_WD]);
        H0->wk = int(offF[FA_WDK]);
        H0->cr = int(offF[FA_CR] + 2*NS);
    }

    // the layers of the column data (fnpf_laplace_cds2::mf_setup): s, A, B, C
    for(k=0; k<nz; ++k)
    {
        const double v[4] = {p->ZN[KP], 1.0/(p->DZP[KM1]*p->DZN[KP]), 1.0/(p->DZP[KM1]*p->DZN[KM1]), 1.0/(p->DZN[KP]+p->DZN[KM1])};

        for(int m=0; m<4; ++m)
        {
            if(rmg!=nullptr)
            {
            float *ml = (float*)(B+rmgoff) + rmgaoff[RMG_ML], *mll = (float*)(B+rmgoff) + rmgaoff[RMG_MLL];
            ml[m*nz+k] = float(v[m]);
            mll[m*nz+k] = float(v[m]-double(float(v[m])));
            }
            else
            set(FA_ML,long(m)*nz+k,v[m]);
        }
    }

    // fsfdisc of the device against the same kernel on the CPU, on a field with steps in both directions. The Metal
    // compiler (M3 Max, Dec 2026) gave the WENO gradients of y with nearly linear weights for one text of the kernel
    // and the numbers of the CPU for another: the texts are tried in turn (the stride of y a literal, from the
    // parameters) and the first that gives the numbers of the CPU is used; with none the device is refused
    if(bits==32)
    {
        const size_t nF = size_t(offF[FA_N])*4;
        std::vector<unsigned char> keep(nF), sh(nF);
        std::memcpy(keep.data(),F,nF);
        float *f = (float*)F;

        for(long q=0; q<NS; ++q)
        {
            const long ii = q/p->jmax, jj = q - ii*p->jmax;
            const double ve = 0.1*sin(0.37*double(ii)) + 0.1*cos(0.23*double(jj)) + (((ii+2*jj)%7)<3 ? 0.08 : 0.0);
            const double vf = 2.0*cos(0.31*double(ii)) - 1.5*sin(0.29*double(jj)) + (((2*ii+jj)%5)<2 ? 0.7 : 0.0);
            f[offF[FA_E1]+2*q] = float(ve);
            f[offF[FA_E1]+2*q+1] = float(ve-double(float(ve)));
            f[offF[FA_F1]+2*q] = float(vf);
            f[offF[FA_F1]+2*q+1] = float(vf-double(float(vf)));
        }

        fnk_host_par H = *H0;
        columns(H);
        int *a = H.a;
        a[0] = int(offF[FA_E1]); a[1] = int(offF[FA_F1]); a[2] = int(offF[FA_WL]); a[3] = int(offF[FA_DEP]);
        a[4] = int(offF[FA_FX]); a[5] = int(offF[FA_EX]); a[6] = int(offF[FA_EXX]);
        a[7] = int(offF[FA_FY]); a[8] = int(offF[FA_EY]); a[9] = int(offF[FA_EYY]);
        a[10] = int(offF[FA_TX]); a[11] = int(offF[FA_TY]); a[12] = (wd && p->A316!=0) ? 1 : 0;
        a[13] = int(offF[FA_EXU]); a[14] = int(offF[FA_EYU]);
        a[30] = 1;

        fnk32::fnk_par P;
        std::string e;
        bool good = true;
        dvar = -1;

        for(int var=0; var<2 && dvar<0 && good; ++var)
        {
            a[31] = var;
            std::memcpy(sh.data(),F,nF);
            be->launch(FNK_disc,H);
            good = be->sync(e);
            fnk_par_from<fnk32::fnk_par,float>(P,H);
            fnk32::fnk_run(FNK_disc,P,(float*)sh.data(),B,I,0,fnk_items(FNK_disc,H));

            const float *fc = (const float*)sh.data();
            const int out[9] = {FA_WL,FA_FX,FA_EX,FA_EXU,FA_EXX,FA_FY,FA_EY,FA_EYU,FA_EYY};
            bool same = good;

            for(int m=0; m<9; ++m)
            {
                double d=0.0, v=0.0;
                for(long q=offF[out[m]]; q<offF[out[m]+1]; ++q)
                {
                d = MAX(d,fabs(double(f[q])-double(fc[q])));
                v = MAX(v,fabs(double(fc[q])));
                if(!std::isfinite(f[q]))
                d = 1.0e30;
                }

                if(d>1.0e-5*v)
                same = false;
            }

            if(same)
            dvar = var;
        }

        std::memcpy(F,keep.data(),nF);

        if(dvar<0)
        {
        err = good ? "fsfdisc on the device does not give the numbers of the same kernel on the CPU" : e;
        delete rmg;
        rmg = nullptr;
        delete be;
        be = nullptr;
        return;
        }
    }
}

fnpf_device::~fnpf_device()
{
    waves_off();
    delete wv;
    delete rmg;
    delete be;
    delete H0;
    delete z0;
    delete z1;
    delete we;
    delete wf;
    delete hbe;
    delete hbf;
    delete hbn;
    delete hie;
    delete hif;
}

// A 358 1 with A 350 1: the least breaking viscosity along the coastline by the CPU's routine; with A 343 2 after every
// change of the wet flags
void fnpf_device::coast_floor(lexer *p)
{
    if(!cvis || pfs==nullptr)
    return;

    slice4 f(p);

    for(long q=0; q<NS; ++q)
    f.V[q] = 0.0;

    pfs->coast_floor(p,cc,pgcc,f);

    for(long q=0; q<NS; ++q)
    set(FA_VC,q,f.V[q]);
}

void fnpf_device::set_fsf(lexer *p, fnpf_fsf *f)
{
    pfs = f;

    if(dyn)
    {
    we = new slice4(p);
    wf = new slice4(p);

    for(long q=0; q<NS; ++q)
    we->V[q] = wf->V[q] = 0.0;

    pfs->wd_bed(p,cc,*we,*wf);
    bxr.assign(we->V,we->V+NS);
    byr.assign(wf->V,wf->V+NS);

    wd_mask(p,false);
    }

    coast_floor(p);
}

std::string fnpf_device::name() const
{
    return be!=nullptr ? be->name() : std::string("none");
}

double fnpf_device::busy_time() const
{
    return (be!=nullptr ? be->busy() : 0.0) + (rmg!=nullptr ? rmg->gpu_time() : 0.0);
}

std::string fnpf_device::profile_report(double steps) const
{
    std::string r = be!=nullptr ? be->profile_report(steps) : std::string();

    if(rmg!=nullptr)
    r += rmg->profile_report();

    return r;
}

std::string fnpf_device::solve_info() const
{
    std::ostringstream o;

    if(rmg==nullptr)
    {
    o<<"the Laplace equation solved on the host by the solver of the CPU step";
    return o.str();
    }

    o<<"the Laplace equation solved on "<<rmg->name()<<": "<<rmglev<<" levels, "
     <<(bod ? "the columns at a body (X 10) with the rows of the host, the others from their column data" : "every column from its column data")
     <<", the outer BiCGStab in double-float";

    if(bod && solves>0)
    o<<"; "<<bcol.size()/2<<" columns with rows of the host at the end";

    if(solves==0)
    return o.str();

    o<<"; "<<solves<<" solves, "<<std::setprecision(4)<<double(iters)/double(MAX(solves,1L))<<" iterations and "
     <<double(rmg->vcycles())/double(MAX(solves,1L))<<" V-cycles per solve, the largest residual reduction left "<<worst
     <<rmg->tile_info();

    if(rmg->krylov_polls()>0)
    o<<"; the scalars of the outer BiCGStab on the device: "<<double(rmg->krylov_polls())/double(MAX(solves,1L))
     <<" waits and "<<double(rmg->krylov_queued())/double(MAX(solves,1L))<<" iterations queued per solve";
    else
    o<<"; the scalars of the outer BiCGStab on the host (REEFMG_DF_GPU=0)";

    if(tol_n>0)
    o<<"; A 430: "<<tol_n<<" stage solves to |r| <= "<<std::setprecision(3)<<pow(10.0,tol_log/double(tol_n))
     <<" |b| (geometric mean)";

    if(svh>0)
    o<<"; start values from the solutions kept: "<<sh_nf[0]<<" solves from those of the stage (degree "<<svh<<"), "
     <<sh_nf[1]<<" as the CPU step";

    // the start values (A 321): what they leave of the residual, and what each stage solve needs
    if(st_n[0]+st_n[1]+st_n[2]>0)
    {
    o<<"; by stage, the start residual |r0|/|b| (geometric mean) and the V-cycles needed per solve:";

    for(int s=0; s<3; ++s)
    if(st_n[s]>0)
    o<<" stage "<<s+1<<" "<<std::setprecision(3)<<pow(10.0,st_log[s]/double(st_n[s]))<<", "<<double(st_vc[s])/double(st_n[s])<<(s<2 ? ";" : "");
    }

    return o.str();
}

// ---------------------------------------------------------------------------------------------------------------------

void fnpf_device::run(int kernel, fnk_host_par &H)
{
    if(fnk_items(kernel,H)<=0)
    return;

    if(!chk || bits!=32)
    {
    be->launch(kernel,H);
    ++nlaunch;
    return;
    }

    // the launch on the device and, from the same arrays, by the kernels in loops on the CPU
    static const char *const names[FNK_N] = {
#define FNK_NAME(name,kind) #name,
    FNK_KERNELS(FNK_NAME)
#undef FNK_NAME
    };

    std::string e;
    be->sync(e);

    const size_t nF = size_t(offF[FA_N])*4, nB = size_t(offB[FB_N]);
    shF.resize(nF);
    shB.resize(nB);
    std::memcpy(shF.data(),F,nF);
    std::memcpy(shB.data(),B,nB);

    be->launch(kernel,H);
    ++nlaunch;
    be->sync(e);

    fnk32::fnk_par P;
    fnk_par_from<fnk32::fnk_par,float>(P,H);
    fnk32::fnk_run(kernel,P,(float*)shF.data(),shB.data(),I,0,fnk_items(kernel,H));

    double d=0.0, v=0.0;
    long nd=0;

    auto cmp = [&](const float *a, const float *b, size_t n)
    {
        for(size_t q=0; q<n; ++q)
        if(std::memcmp(a+q,b+q,4)!=0)
        {
            ++nd;
            if(std::isfinite(a[q]) && std::isfinite(b[q]))
            {
            d = MAX(d,fabs(double(a[q])-double(b[q])));
            v = MAX(v,fabs(double(b[q])));
            }
            else
            d = 1.0e30;
        }
    };

    cmp((const float*)F,(const float*)shF.data(),nF/4);
    if(rmg!=nullptr)
    cmp((const float*)(B+rmgoff),(const float*)(shB.data()+rmgoff),size_t(rmgbytes)/4);

    const int var = (kernel==FNK_disc && H.a[31]!=dvar) ? H.a[31]+1 : 0;
    const std::string kname = std::string("kernel ")+names[kernel]+(var>0 ? " variant "+std::to_string(var-1) : std::string());

    if(var==0)
    note((kname+": the device against the same kernel on the CPU").c_str(),d,v);

    // per array of numbers: the largest difference and the number of numbers that differ
    static const char *const anames[FA_N] = {"E0","E1","E2","F0","F1","F2","KE","KF","FX","FY","EX","EY","EXX","EYY","EXU","EYU","FZ","WL","DEP",
        "BX","BY","BXX","BYY","SGZ","CS","BG","US","VS","WS","TX","TY","ZB","ZT","ZK","SZW","ZTE","ZWE","ZTF","ZWF","FN","X","R","MC","ML","WC","WT","WCS","WSS","WK","EN","BRK","KX","KY","KD","VB","RM","J0","J1","VM","WDK","DL","CR","DV","NW","DFF","CF","XD","WCN","PA","UIN","UIO","MSB"};
    const float *fd = (const float*)F, *fc = (const float*)shF.data();

    for(int a=0; a<FA_N; ++a)
    {
        double da=0.0, va=0.0;
        long na=0, qw=-1;

        for(long q=offF[a]; q<offF[a+1]; ++q)
        if(std::memcmp(fd+q,fc+q,4)!=0)
        {
            ++na;
            const double x = fabs(double(fd[q])-double(fc[q]));
            if(x>da || !std::isfinite(x))
            {
            da = std::isfinite(x) ? x : 1.0e30;
            qw = q;
            }
            va = MAX(va,fabs(double(fc[q])));
        }

        if(na==0)
        continue;

        const std::string nm = kname+", array "+anames[a];
        note((nm+": the device against the CPU").c_str(),da,va);
        note((nm+": numbers that differ (in all launches)").c_str(),0.0,0.0);
        for(diff &x : dif)
        if(x.name==nm+": numbers that differ (in all launches)")
        x.v += double(na);

        // fsfdisc: per array the cell of the largest difference of the run with what the kernel reads there
        const bool gx = a==FA_FX || a==FA_EX || a==FA_EXU || a==FA_EXX, gy = a==FA_FY || a==FA_EY || a==FA_EYU || a==FA_EYY;

        std::pair<double,std::string> &det = dets[nm];

        if(kernel==FNK_disc && (gx || gy) && da>det.first && da>1.0e-5*MAX(va,1.0e-20))
        {
            det.first = da;
            const long qs = qw-offF[a];
            const int i = int(qs/P.jmax) + P.imin, j = int(qs - (qs/P.jmax)*P.jmax) + P.jmin;
            const int st = gx ? P.jmax : 1;
            const float *T = fc + H.a[gx?10:11] + ((gx?i:j)+3)*FNK_TW;
            const float *ee = fc + H.a[0], *ff = fc + H.a[1];
            const bool pot = a==FA_FX || a==FA_FY;
            const float *u = pot ? ff : ee;
            const float vel = fnk32::fnk_dif(fnk32::fnk_ld(ff,int(qs+st)),fnk32::fnk_ld(ff,int(qs-st)));
            float dq[6];
            for(int m=0; m<6; ++m)
            dq[m] = fnk32::fnk_dif(fnk32::fnk_ld(u,int(qs+(m-2)*st)),fnk32::fnk_ld(u,int(qs+(m-3)*st)))/T[36+(m-3)*FNK_TW];

            char buf[1600];
            int nb = snprintf(buf,sizeof(buf),"%s, launch %ld, cell i %d j %d (of %d x %d): device %.9g, CPU %.9g; "
                "vel %.9g; from the left %.9g, from the right %.9g, second derivative %.9g; psi %.9g eps %.9g wt %d; dq",
                nm.c_str(),nlaunch,i,j,P.ni,P.nj,double(fd[qw]),double(fc[qw]),double(vel),
                double(fnk32::fnk_weno(T,0,dq[0],dq[1],dq[2],dq[3],dq[4],P.psi,P.eps,P.wt)),
                double(fnk32::fnk_weno(T,3,dq[1],dq[2],dq[3],dq[4],dq[5],P.psi,P.eps,P.wt)),
                double((dq[3]-dq[2])/T[37]),double(P.psi),double(P.eps),P.wt);
            for(int m=0; m<6 && nb<1400; ++m)
            nb += snprintf(buf+nb,sizeof(buf)-nb," %.9g",double(dq[m]));
            nb += snprintf(buf+nb,sizeof(buf)-nb,"; values (h l)");
            for(int m=-3; m<=3 && nb<1400; ++m)
            nb += snprintf(buf+nb,sizeof(buf)-nb," %.9g %.9g",double(u[2*(qs+m*st)]),double(u[2*(qs+m*st)+1]));
            nb += snprintf(buf+nb,sizeof(buf)-nb,"; T");
            for(int m=0; m<38 && nb<1500; ++m)
            nb += snprintf(buf+nb,sizeof(buf)-nb," %.9g",double(T[m]));
            det.second = buf;
        }
    }
    if(var==0)
    {
    note((kname+": numbers that differ (in all launches)").c_str(),0.0,0.0);
    for(diff &x : dif)
    if(x.name==kname+": numbers that differ (in all launches)")
    x.v += double(nd);
    }
}

// the residual b - A x of the equations as the device holds them (column data, layers, right-hand side, solution, with
// their low parts), on the host in double
void fnpf_device::check_solve()
{
    const int nx = H0->knox, ny = H0->knoy, nz = H0->knoz;
    const float *G = (const float*)(B+rmgoff);
    const float *mc = G+rmgaoff[RMG_MC], *mcl = G+rmgaoff[RMG_MCL], *ml = G+rmgaoff[RMG_ML], *mll = G+rmgaoff[RMG_MLL];
    const float *X = G+rmgaoff[RMG_DX], *R = G+rmgaoff[RMG_DB];

    auto qcol = [&](int i, int j){return long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);};
    auto xv = [&](int i, int j, int k)
    {
        if(i<0 || i>=nx || j<0 || j>=ny || k<0 || k>=nz)
        return 0.0;
        const long q = long(k)*sk + qcol(i,j);
        return double(X[2*q]) + double(X[2*q+1]);
    };

    double dr=0.0, vb=0.0;

    for(int i=0; i<nx; ++i)
    for(int j=0; j<ny; ++j)
    {
        const long qc = qcol(i,j);
        double C[16];
        for(int m=0; m<16; ++m)
        C[m] = double(mc[long(m)*sk+qc]) + double(mcl[long(m)*sk+qc]);

        for(int k=0; k<nz; ++k)
        {
            const double x0 = xv(i,j,k), xn = xv(i+1,j,k), xs = xv(i-1,j,k), xw = xv(i,j+1,k), xe = xv(i,j-1,k);
            const double xp = xv(i,j,k+1), xm = xv(i,j,k-1);
            double ax;

            if(k==0)
            ax = C[10]*x0 + C[11]*xn + C[12]*xs + C[13]*xw + C[14]*xe + C[15]*xp;
            else
            {
            const double s = double(ml[k]) + double(mll[k]);
            const double s2 = C[5] + s*(C[6] + s*C[7]);
            const double sxx = C[8] + s*C[9];
            const double t1 = s2*(double(ml[nz+k]) + double(mll[nz+k]));
            const double t2 = s2*(double(ml[2*nz+k]) + double(mll[2*nz+k]));
            const double t3 = sxx*(double(ml[3*nz+k]) + double(mll[3*nz+k]));
            ax = C[4]*x0 + C[0]*xn + C[1]*xs + C[2]*xw + C[3]*xe + t1*(x0-xp) + t2*(x0-xm) - t3*(xp-xm);
            }

            const long q = long(k)*sk + qc;
            const double b = double(R[2*q]) + double(R[2*q+1]);
            dr = MAX(dr,fabs(b-ax));
            vb = MAX(vb,fabs(b));
        }
    }

    note("the residual of the solve, formed on the host in double",dr,vb);
}

void fnpf_device::columns(fnk_host_par &H)
{
    H.i0 = 0;
    H.j0 = 0;
    H.ni = H.knox;
    H.nj = H.knoy;
}

bool fnpf_device::sync()
{
    const double t0 = wtime();
    std::string err;
    const bool good = be->sync(err);
    ++nsync;
    twait += wtime()-t0;

    if(!good && fail.empty())
    fail = err;

    return good;
}

void fnpf_device::ghost(int e, int list)
{
    fnk_host_par H = *H0;
    H.n = int(list==FI_GE ? nge : ngf);
    H.a[0] = int(offF[e]);
    H.a[1] = int(offI[list]);
    run(FNK_ghostd,H);
}

void fnpf_device::push(lexer *p, fdm_fnpf *c)
{
    for(long q=0; q<NS; ++q)
    {
    setd(FA_E0,q,c->eta.V[q]);
    setd(FA_F0,q,c->Fifsf.V[q]);
    set(FA_FX,q,c->Fx.V[q]);
    set(FA_FY,q,c->Fy.V[q]);
    set(FA_EX,q,c->Ex.V[q]);
    set(FA_EY,q,c->Ey.V[q]);
    set(FA_EXU,q,c->Exu.V[q]);
    set(FA_EYU,q,c->Eyu.V[q]);
    set(FA_EXX,q,c->Exx.V[q]);
    set(FA_EYY,q,c->Eyy.V[q]);
    set(FA_FZ,q,c->Fz.V[q]);
    set(FA_WL,q,c->WL.V[q]);

    if(brk)
    {
    set(FA_VB,q,c->vb.V[q]);
    set(FA_BRK,q,double(c->breaking.V[q]));
    }
    }

    if(brk)
    {
    wdc = c->wd_criterion;
    vbmax = 0.0;
    for(long q=0; q<NS; ++q)
    vbmax = MAX(vbmax,fabs(c->vb.V[q]));
    }

    push_fi(p,c);
}

void fnpf_device::push_fi(lexer *p, fdm_fnpf *c)
{
    int i,j,k;

    ILOOP
    JLOOP
    {
        const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
        k=0;
        const int c0 = FIJK;

        for(int kk=0; kk<p->knoz; ++kk)
        set0(RMG_DX,FA_X,long(kk)*sk+qc,c->Fi[c0+kk],true);
    }

    // the dry columns keep this potential through the solves of the device
    if(wd)
    for(long g=0; g<ndry; ++g)
    {
        i = I[offI[FI_DRY]+2*g];
        j = I[offI[FI_DRY]+2*g+1];
        k=0;
        const int c0 = FIJK;

        for(int kk=0; kk<p->knoz; ++kk)
        setd(FA_XD,g*p->knoz+kk,c->Fi[c0+kk]);
    }
}

// ---------------------------------------------------------------------------------------------------------------------

void fnpf_device::stage(lexer *p, int s)
{
    const int Ei = s==0 ? FA_E0 : (s==1 ? FA_E1 : FA_E2);
    const int Eo = s==0 ? FA_E1 : (s==1 ? FA_E2 : FA_E0);
    const int Fi = Ei + (FA_F0-FA_E0);
    const int Fo = Eo + (FA_F0-FA_E0);

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    // breaking: eta of the time level for the depth criterion (en of fnpf_RK3::start)
    if(brk && s==0)
    {
    a[0] = int(offF[FA_E0]); a[1] = int(offF[FA_EN]);
    run(FNK_copyd,H);
    }

    // the tendencies (kfsfbc, dfsfbc with eta of the stage input)
    a[0] = int(offF[FA_FX]); a[1] = int(offF[FA_FY]); a[2] = int(offF[FA_EX]); a[3] = int(offF[FA_EY]);
    a[4] = int(offF[FA_FZ]); a[5] = int(offF[Ei]); a[6] = int(offF[FA_KE]); a[7] = int(offF[FA_KF]);
    a[8] = p->A350==5 ? int(offF[FA_PA]) : -1; a[9] = int(offF[FA_EXU]); a[10] = int(offF[FA_EYU]);
    run(FNK_tend,H);

    // X 10: the loads and the motion of the bodies from the tendencies of the stage (fnpf_body::stage)
    if(body_hook)
    {
    sync();
    body_hook(s,0);
    }

    // the stage values: stage 1 x + dt K, stage 2 3/4 x + 1/4 x1 + 1/4 dt K, stage 3 1/3 x + 2/3 x2 + 2/3 dt K
    H.ca = s==0 ? 0.0 : (s==1 ? 0.75 : 1.0/3.0);
    H.cdt = s==0 ? p->dt : (s==1 ? 0.25*p->dt : (2.0/3.0)*p->dt);
    a[0] = int(offF[FA_E0]); a[1] = int(offF[Ei]); a[2] = int(offF[Eo]); a[3] = int(offF[FA_KE]);
    a[4] = int(offF[FA_F0]); a[5] = int(offF[Fi]); a[6] = int(offF[Fo]); a[7] = int(offF[FA_KF]);
    run(FNK_rk,H);

    // the damping of the breaking (stage_surface: eta, then Fifsf, with the viscosity of the breaking call before)
    if(brk && vbmax>0.0)
    {
    const double al = s==0 ? 1.0 : (s==1 ? 0.25 : 2.0/3.0);

    if(p->A357==1 || p->A357==3)
    damping(p,Eo,al,p->A366);

    if(p->A357==1 || p->A357==2)
    damping(p,Fo,al,1.0);
    }

    // the relaxation zones and the ghost cells
    H.n = int(nze);
    a[0] = int(offF[Eo]); a[1] = int(offF[FA_ZTE]); a[2] = int(offF[FA_ZWE]); a[3] = int(offI[FI_ZE]);
    run(FNK_relax,H);

    // the static coastline (stage_surface: wetdry, coastline_eta, the ghost cells of eta, coastline_fi, then the
    // relaxation of Fifsf)
    if(wd)
    {
    const bool host = dyn && s==0 && wd_update(p,Eo,Fo);

    wetdry(p,Eo,Fo,host);
    }

    ghost(Eo,FI_GE);

    if(wd && !dyn)
    {
    fnk_host_par C = *H0;
    columns(C);
    C.a[0] = int(offF[Fo]); C.a[1] = int(offF[FA_CR]+NS);
    run(FNK_cmul,C);
    }

    H.n = int(nzf);
    a[0] = int(offF[Fo]); a[1] = int(offF[FA_ZTF]); a[2] = int(offF[FA_ZWF]); a[3] = int(offI[FI_ZF]);
    run(FNK_relax,H);
    ghost(Fo,FI_GF);

    // X 10: the stage values over the footprints of the bodies (fnpf_body::surface)
    if(body_hook)
    {
    sync();
    body_hook(s,1);
    }

    if(brk)
    breaking(p,s,Eo);

    // B 98 3, 4: the wave generation at the inflow face (stage_surface: inflow_fnpf before fsfdisc)
    if(inflow)
    inflow_host(p,Eo,Fo);

    // fsfdisc
    a[0] = int(offF[Eo]); a[1] = int(offF[Fo]); a[2] = int(offF[FA_WL]); a[3] = int(offF[FA_DEP]);
    a[4] = int(offF[FA_FX]); a[5] = int(offF[FA_EX]); a[6] = int(offF[FA_EXX]);
    a[7] = int(offF[FA_FY]); a[8] = int(offF[FA_EY]); a[9] = int(offF[FA_EYY]);
    a[10] = int(offF[FA_TX]); a[11] = int(offF[FA_TY]); a[12] = (wd && p->A316!=0) ? 1 : 0;
    a[13] = int(offF[FA_EXU]); a[14] = int(offF[FA_EYU]);
    a[30] = 1; a[31] = dvar;
    run(FNK_disc,H);

    // REEF3D_FNPF_DEVICE_CHECK=2: the variants of the y direction of fsfdisc (the stride from the parameters; the numbers
    // inside the WENO gradient as its result), each against the CPU; the last launch gives the gradients again
    if(chk && chkvar && bits==32)
    {
        for(int v=0; v<=25; v = v==1 ? 11 : v+1)
        if(v!=dvar)
        {
        a[31] = v;
        run(FNK_disc,H);
        }

        a[31] = dvar;
        run(FNK_disc,H);
    }

    // the sigma metrics and the column data of the Laplace operator
    a[0] = int(offF[FA_WL]); a[1] = int(offF[FA_EX]); a[2] = int(offF[FA_EY]); a[3] = int(offF[FA_EXX]); a[4] = int(offF[FA_EYY]);
    a[5] = int(offF[FA_BX]); a[6] = int(offF[FA_BY]); a[7] = int(offF[FA_BXX]); a[8] = int(offF[FA_BYY]);
    a[9] = int(offF[FA_SGZ]); a[10] = int(offF[FA_CS]);
    a[11] = l0(RMG_MC,FA_MC); a[12] = l0(RMG_MCL,FA_MC);
    a[13] = int(offF[FA_TX]); a[14] = int(offF[FA_TY]); a[15] = int(offB[FB_WALL]); a[16] = int(offF[FA_ZB]);
    a[17] = inflow ? int(offF[FA_MSB]) : -1;
    run(FNK_col,H);

    // the ghost nodes below the bed (bedbc_sig), from Fi of the last solve
    a[0] = l0(RMG_DX,FA_X); a[1] = int(offF[FA_BX]); a[2] = int(offF[FA_BY]); a[3] = int(offF[FA_SGZ]);
    a[4] = int(offF[FA_CS]); a[5] = int(offF[FA_BG]); a[6] = int(offF[FA_TX]); a[7] = int(offF[FA_TY]);
    a[8] = int(offB[FB_WALL]); a[9] = int(offF[FA_ZB]); a[10] = inflow ? int(offF[FA_UIO]) : -1;
    run(FNK_bedg,H);

    // the right-hand side
    a[0] = l0(RMG_DX,FA_X); a[1] = l0(RMG_DB,FA_R); a[2] = int(offF[Fo]); a[3] = int(offF[FA_BG]); a[4] = int(offF[FA_CS]);
    a[5] = l0(RMG_MC,FA_MC); a[6] = l0(RMG_MCL,FA_MC); a[7] = l0(RMG_ML,FA_ML); a[8] = l0(RMG_MLL,FA_ML);
    a[9] = int(offF[FA_TX]); a[10] = int(offF[FA_TY]); a[11] = int(offB[FB_WALL]); a[12] = int(offF[FA_ZK]);
    a[13] = inflow ? int(offF[FA_UIN]) : -1; a[14] = inflow ? int(offF[FA_MSB]) : -1;
    a[15] = a430 ? int(offF[FA_BS]) : -1;
    a[16] = -1;
    H.svc = bs_ref;
    run(FNK_rhs,H);

    // A 430: the sums of the right-hand side per row, for stage_tolerance
    if(a430)
    {
    fnk_host_par Hb = *H0;
    Hb.n = p->knox;
    Hb.a[0] = int(offF[FA_BS]);
    Hb.a[1] = int(offF[FA_BR]);
    run(FNK_bsum,Hb);
    }

    // A 321: the start value of the solve (fnpf_laplace_cds2::start_value: stage 1 extrapolated from the last step,
    // stage 2 the mean of the two time levels, stage 3 2 f - fn), Fn stored in stage 1
    if(p->A321>=1 && !bod && start_history(p,s))
    {
    }

    else
    if(p->A321>=1 && !bod)
    {
        if(s==0)
        {
        const double r = sv_dt>0.0 ? p->dt/sv_dt : 0.0;
        H.svb = -r;
        H.sv = 3;
        sv_dt = p->dt;
        }

        if(s==1)
        {
        H.svb = 0.5;
        H.sv = 1;
        }

        if(s==2)
        {
        H.svb = -1.0;
        H.sv = 1;
        }

        a[0] = l0(RMG_DX,FA_X); a[1] = int(offF[FA_FN]);
        run(FNK_sv,H);
    }
}

bool fnpf_device::solve(lexer *p, int s)
{
    // A 321 2: the coarse levels of the first stage solve kept for the other stages of the step (not with bodies: the
    // rows of their columns change with every stage)
    st_cur = s;
    const bool good = solve_x(p,s==0 || p->A321<2 || bod);
    st_cur = -1;

    if(good)
    store_history(p,s);

    return good;
}

// The time of the stage solve s of this step, to a constant: the stages of the RK3 scheme are at t + dt, t + dt/2
// and t + dt
static double fnpf_stage_time(lexer *p, int s)
{
    return p->simtime + (s==1 ? 0.5 : 1.0)*p->dt;
}

// A 321 on the device: the start value of the stage solve s from the solutions kept. Two forms:
//   0  the polynomial through the svh + 1 solutions of this stage in the steps before, at the time of this stage
//      (Lagrange weights: the time step may change);
//   1  the start value of the CPU step (fnpf_laplace_cds2::start_value: stage 1 extrapolated from the last two time
//      levels, stage 2 the mean of the time level and Fi, stage 3 2 Fi - the time level), the time levels being the
//      solutions kept of stage 3.
// Form 0 is of higher order and leaves less of the residual where the time step resolves the waves; with few steps
// per period form 1 can be the better one. Each stage uses the form whose solves needed fewer V-cycles, and where
// these are within 0.1 of each other the form whose start residual was the smaller one: every 32nd of its solves is
// done with the other form, and the running means of the V-cycles needed and of log10 |r0|/|b| (solve_x) decide.
// The V-cycles come first: with breaking waves (A 350) both forms leave about the same of the residual, but what
// form 0 leaves is local to the breaking cells and costs fewer V-cycles than the smooth error of form 1.
// false: not enough solutions kept yet
bool fnpf_device::start_history(lexer *p, int s)
{
    const int m = svh+1;

    if(svh<=0 || sh_n[0]<m || sh_n[1]<m || sh_n[2]<m)
    return false;

    ++sh_k[s];
    sh_use[s] = (sh_k[s]%32==8) ? 1-sh_form[s] : sh_form[s];

    double w[4] = {0.0,0.0,0.0,0.0}, cs = 0.0, xb = 0.0;
    int from = s;

    if(sh_use[s]==0)
    {
        const double t = fnpf_stage_time(p,s);

        for(int a=0; a<m; ++a)
        {
            double l = 1.0;

            for(int b=0; b<m; ++b)
            if(b!=a)
            {
                const double d = sh_t[s][a]-sh_t[s][b];

                if(!(fabs(d)>0.0))
                {
                sh_use[s] = -1;
                return false;
                }

                l *= (t-sh_t[s][b])/d;
            }

            w[a] = l;
        }
    }

    else
    {
        from = 2;

        if(s==0)
        {
        const double d = sh_t[2][0]-sh_t[2][1];
        const double r = d>0.0 ? p->dt/d : 0.0;
        w[0] = 1.0+r;
        w[1] = -r;
        }

        if(s==1)
        {
        xb = 0.5;
        w[0] = 0.5;
        }

        if(s==2)
        {
        xb = 2.0;
        w[0] = -1.0;
        }
    }

    for(int a=0; a<m; ++a)
    cs += w[a]*sh_c[from][a];

    fnk_host_par H = *H0;
    columns(H);
    H.sv = 16;
    H.svb = xb;
    H.svc = cs;
    H.a[0] = l0(RMG_DX,FA_X);

    for(int a=0; a<4; ++a)
    {
    H.svw[a] = a<m ? w[a] : 0.0;
    H.a[2+a] = int(offF[FA_SH] + (3L*long(sh_slot[from][a<m ? a : 0]) + from)*n0);
    }

    run(FNK_sv,H);
    return true;
}

// ... and the solution of this stage kept for the next steps, in the oldest slot of the stage (after the solve: the
// host reads the constant from the potential)
void fnpf_device::store_history(lexer *p, int s)
{
    if(svh<=0 || bod || s<0 || s>2)
    return;

    const int m = svh+1;
    const int old = sh_slot[s][m-1];

    for(int a=m-1; a>0; --a)
    {
    sh_slot[s][a] = sh_slot[s][a-1];
    sh_c[s][a] = sh_c[s][a-1];
    sh_t[s][a] = sh_t[s][a-1];
    }

    sh_slot[s][0] = old;
    sh_c[s][0] = val0(RMG_DX,FA_X,sh_q0,true);
    sh_t[s][0] = fnpf_stage_time(p,s);
    sh_n[s] = MIN(sh_n[s]+1,m);

    fnk_host_par H = *H0;
    columns(H);
    H.sv = 8;
    H.svc = sh_c[s][0];
    H.a[0] = l0(RMG_DX,FA_X);
    H.a[2] = int(offF[FA_SH] + (3L*long(old) + s)*n0);
    run(FNK_sv,H);
}

// A 430: the tolerance of this stage solve relative to |b|, A 430 |bm| / |b| (fnpf_laplace_cds2::start), from the
// sums of fnk_rhs and fnk_bsum (after a sync). With fm = bs_ref + d, d the mean of Fifsf - bs_ref over the wet
// columns: |bm|^2 = sum e^2 - 2 d sum e mt' + d^2 sum mt'^2
double fnpf_device::stage_tolerance(lexer *p)
{
    double S[6] = {0.0,0.0,0.0,0.0,0.0,0.0};

    for(int i=0; i<p->knox; ++i)
    for(int m=0; m<6; ++m)
    S[m] += val(FA_BR,6L*i+m);

    const double d = S[5]>0.0 ? S[4]/S[5] : 0.0;
    const double sbm = MAX(S[1] - 2.0*d*S[2] + d*d*S[3], 0.0);
    bs_ref += d;

    if(!(S[0]>0.0))
    return p->N44;

    const double tol = MAX(p->A430*sqrt(sbm/S[0]), 1.0e-12);
    ++tol_n;
    tol_log += log10(tol);
    return tol;
}

bool fnpf_device::solve_x(lexer *p, bool coarsen)
{
    if(rmg==nullptr)
    return false;

    if(!sync())
    return false;

    const double tol = th_tol!=0.0 ? th_tol : ((a430 && st_cur>=0) ? stage_tolerance(p) : p->N44);

    if(coarsen)
    rmg->coarsen(rmglev);

    // the dry columns are no unknowns: 0 in the solve (reefmg::fine_vectors), their potential back after it
    if(wd && ndry>0)
    {
    fnk_host_par H = *H0;
    H.n = int(ndry);
    H.a[0] = l0(RMG_DX,FA_X);
    H.a[1] = int(offI[FI_DRY]);
    H.a[2] = int(offF[FA_XD]);
    H.a[3] = 2;
    run(FNK_dryx,H);

    // done before the solve starts: the solve is committed by the REEFMG device, in another command buffer
    // on other buffers, and without this wait the launch ran after it
    if(!sync())
    return false;
    }

    const int sw = p->N19>0 ? p->N19 : 2;
    // N 17 0: two V-cycles per application; one for A 310 5, whose passes take the residual down by A 307 only
    const int ncyc = p->N17>0 ? p->N17 : (p->A310==5 ? 1 : 2);
    double rel = 1.0, bn = 0.0;

    // the scalars of the outer BiCGStab on the device, one wait per solve (REEFMG_DF_GPU=0: on the host, a wait at
    // every dot product)
    const char *eg = getenv("REEFMG_DF_GPU");
    const bool dfgpu = !(eg!=nullptr && atoi(eg)==0);
    const double t0 = wtime();
    const int it = dfgpu ? rmg->outer_df_gpu(rmglev,sw,sw,p->N12==1 ? 1 : 0,16,ncyc,tol,p->N46,rel,bn)
                         : rmg->outer_df(rmglev,sw,sw,p->N12==1 ? 1 : 0,16,ncyc,tol,p->N46,rel,bn);
    const double r0 = rmg->outer_start_residual();
    const long vc = long(ncyc)*long(rmg->applications());

    std::string err;
    const bool good = rmg->sync(err);
    twait += wtime()-t0;

    if(it<0 || !good)
    {
    fail = "the solve failed: "+err;
    return false;
    }

    // A 310 5: a solve that diverged or did not converge fails the step, as on the CPU (fnpf_theta::solve_check)
    if(p->A310==5 && (!(rel==rel) || rel>1.0 || (p->N46>0 && it>=p->N46)))
    {
    fail = "the solve did not converge";
    return false;
    }

    if(wd && ndry>0)
    {
    fnk_host_par H = *H0;
    H.n = int(ndry);
    H.a[0] = l0(RMG_DX,FA_X);
    H.a[1] = int(offI[FI_DRY]);
    H.a[2] = int(offF[FA_XD]);
    H.a[3] = 0;
    run(FNK_dryx,H);
    }

    if(chk)
    check_solve();

    ++solves;
    iters += it;
    last_it = it;
    worst = MAX(worst,rel);

    // per stage: the start residual |r0| / |b| (its logarithm summed: the geometric mean) and the V-cycles
    // the solve needed
    if(st_cur>=0 && st_cur<3 && bn>0.0)
    {
    ++st_n[st_cur];
    st_log[st_cur] += log10(MAX(r0,1.0e-30));
    st_vc[st_cur] += vc;

    // A 321 on the device: the form of the start value of this stage by its start residual (start_history)
    if(sh_use[st_cur]>=0)
    {
    const int u = sh_use[st_cur];
    const double v = log10(MAX(r0,1.0e-30));
    const double w = sh_rn[st_cur][u]==0 ? 1.0 : (u==sh_form[st_cur] ? 0.125 : 0.5);
    sh_r0[st_cur][u] += w*(v-sh_r0[st_cur][u]);
    sh_vc[st_cur][u] += w*(double(vc)-sh_vc[st_cur][u]);
    ++sh_rn[st_cur][u];
    sh_nf[u] += 1;

    if(sh_rn[st_cur][0]>0 && sh_rn[st_cur][1]>0)
    {
    const double d = sh_vc[st_cur][1]-sh_vc[st_cur][0];

    if(fabs(d)>0.1)
    sh_form[st_cur] = d<0.0 ? 1 : 0;
    else
    sh_form[st_cur] = sh_r0[st_cur][1]<sh_r0[st_cur][0] ? 1 : 0;
    }

    sh_use[st_cur] = -1;
    }
    }

    p->solveriter = it;
    p->poissoniter = it;

    return true;
}

void fnpf_device::fz(int s)
{
    const int Fo = s==0 ? FA_F1 : (s==1 ? FA_F2 : FA_F0);

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = l0(RMG_DX,FA_X); a[1] = int(offF[Fo]); a[2] = int(offF[FA_SGZ]); a[3] = int(offF[FA_FZ]); a[4] = int(offF[FA_SZW]);
    run(FNK_fz,H);
}

void fnpf_device::velocities(lexer *p)
{
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = l0(RMG_DX,FA_X); a[1] = int(offF[FA_F0]); a[2] = int(offF[FA_CS]); a[3] = int(offF[FA_FZ]);
    a[4] = int(offF[FA_US]); a[5] = int(offF[FA_VS]); a[6] = int(offF[FA_WS]);
    a[7] = int(offF[FA_TX]); a[8] = int(offF[FA_TY]); a[9] = int(offB[FB_WALL]); a[10] = int(offF[FA_ZT]);
    a[11] = inflow ? int(offF[FA_UIN]) : -1;
    run(FNK_vels,H);

    // their largest values per row, for the time step
    H.n = H.knox;
    a[0] = int(offF[FA_US]); a[1] = int(offF[FA_VS]); a[2] = int(offF[FA_WS]); a[3] = int(offF[FA_VM]);
    run(FNK_vrow,H);

    // the cells of the time step of the cut-off mode
    if(nrate>0)
    {
    const int nx = H0->knox, ny = H0->knoy, o = int(offF[FA_TSD]);

    fnk_host_par R = *H0;
    int *b = R.a;
    b[0] = int(offF[FA_VM]);
    b[1] = o; b[2] = o+nx; b[3] = o+2*nx; b[4] = o+2*nx+ny; b[5] = o+2*nx+2*ny; b[6] = nrate;
    b[7] = o+2*nx+2*ny+nrate; b[8] = b[7]+2; b[9] = int(offF[FA_WL]);
    b[10] = p->j_dir==1 ? 0 : MAX(0,5-p->origin_i);
    R.g = fabs(p->W22)>0.0 ? fabs(p->W22) : 9.81;
    R.svw[0] = rlq0; R.svw[1] = rdlq;

    R.sv = 1; R.n = 1;
    run(FNK_rate,R);

    R.sv = 2; R.n = nx;
    run(FNK_rate,R);
    }
}

// the tables of fnk_rate: the symbols of the horizontal Laplacian at the cut-off mode, the discrete operator
void fnpf_device::rate_ini(lexer *p)
{
    if(nrate<=0)
    return;

    const long nx = H0->knox, ny = H0->knoy;
    std::vector<double> t;
    fnpf_timestep::dtn_table(p,&t,rlq0,rdlq);

    for(int i=0; i<nx; ++i)
    {
    set(FA_TSD,i,fnpf_timestep::symbol_x(p,i));
    set(FA_TSD,nx+i,PI/p->DXN[i+p->marge]);
    }

    const bool ydir = (p->j_dir==1 && p->knoy>1);

    for(int j=0; j<ny; ++j)
    {
    set(FA_TSD,2*nx+j,fnpf_timestep::symbol_y(p,j));
    set(FA_TSD,2*nx+ny+j,ydir ? PI/p->DYN[j+p->marge] : 0.0);
    }

    for(int n=0; n<nrate; ++n)
    set(FA_TSD,2*nx+2*ny+n,t[n]);

    for(int i=0; i<nx; ++i)
    set(FA_TSD,2*nx+2*ny+nrate+2+i,-1.0);
}

bool fnpf_device::step_cells(lexer *p, std::vector<double> &cl)
{
    if(nrate<=0)
    return false;

    const long nx = H0->knox, ny = H0->knoy;
    cl.clear();

    for(int i=0; i<nx; ++i)
    {
        const int j = int(val(FA_TSD,2*nx+2*ny+nrate+2+i));

        if(j<0)
        continue;

        cl.push_back(double(i));
        cl.push_back(double(j));
        cl.push_back(val(FA_WL,IJ));
    }

    return !cl.empty();
}

// fnpf_timestep::start: the largest surface velocities (in a 2D run without the first five columns), the viscosity
void fnpf_device::step_max(lexer *p, double *m)
{
    m[0] = m[1] = m[2] = 0.0;

    for(int i=0; i<H0->knox; ++i)
    if(i+p->origin_i>=5 || p->j_dir==1)
    for(int n=0; n<3; ++n)
    m[n] = MAX(m[n],val(FA_VM,3L*i+n));

    m[3] = brk ? vbmax : 0.0;
}

void fnpf_device::x_to_host(lexer *p, double *f, const signed char *mask, int r)
{
    int i,j,k;

    ILOOP
    JLOOP
    {
        if(mask!=nullptr && mask[IJ]>r)
        continue;

        const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
        k=0;
        const int c0 = FIJK;

        for(int kk=0; kk<p->knoz; ++kk)
        f[c0+kk] = val0(RMG_DX,FA_X,long(kk)*sk+qc,true);
    }
}

void fnpf_device::x_from_host(lexer *p, const double *f, const signed char *mask, int r)
{
    int i,j,k;

    ILOOP
    JLOOP
    {
        if(mask!=nullptr && mask[IJ]>r)
        continue;

        const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
        k=0;
        const int c0 = FIJK;

        for(int kk=0; kk<p->knoz; ++kk)
        set0(RMG_DX,FA_X,long(kk)*sk+qc,f[c0+kk],true);
    }
}

// the columns at a body: a node of the column (the free-surface node too) or of a neighbour column inside a body
// (fnpf_laplace_body_bc: identity rows, faces); their rows of the host assembly (c->M, every node of a column a row,
// n = (i ny + j) nz + k) and the low parts for the outer iteration in double-float (N 28), the column irregular (hxy 0)
// with every node active (1); a column of the last call that is not at a body any more regular again (couplings)
void fnpf_device::body_rows(lexer *p, fdm_fnpf *c)
{
    if(rmg==nullptr || c->FBF==nullptr)
    return;

    int i,j,k;
    const int nz = p->knoz, ny = p->knoy;
    const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;
    float *mc = (float*)(B+rmgoff) + rmgaoff[RMG_MC], *mcl = (float*)(B+rmgoff) + rmgaoff[RMG_MCL];
    unsigned char *act = (unsigned char*)(B+rmgoff) + actb;

    // the columns of the last call regular again
    for(size_t m=0; m+1<bcol.size(); m+=2)
    {
        i = bcol[m];
        j = bcol[m+1];
        const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
        const double h4 = hst[(size_t(i)*size_t(ny)+size_t(j))*5+4];
        mc[4L*sk+qc] = float(h4);
        mcl[4L*sk+qc] = float(h4-double(float(h4)));

        for(int kk=0; kk<nz; ++kk)
        act[long(kk)*sk+qc] = 2;
    }

    bcol.clear();

    ILOOP
    JLOOP
    {
        k=0;
        const int c0 = FIJK;
        bool at = false;

        for(int kk=0; kk<=nz && !at; ++kk)
        {
            const int r = c0 + kk;
            at = c->FBF[r]!=0.0 || c->FBF[r-sI]!=0.0 || c->FBF[r+sI]!=0.0 || c->FBF[r-sJ]!=0.0 || c->FBF[r+sJ]!=0.0;
        }

        if(at)
        {
        bcol.push_back(i);
        bcol.push_back(j);
        }
    }

    const int ra[7] = {RMG_P,RMG_N,RMG_S,RMG_W,RMG_E,RMG_T,RMG_B};
    const int rl[7] = {RMG_PL,RMG_NL,RMG_SL,RMG_WL,RMG_EL,RMG_TL,RMG_BL};
    const double *rows[7] = {c->M.p.data(),c->M.n.data(),c->M.s.data(),c->M.w.data(),c->M.e.data(),c->M.t.data(),c->M.b.data()};

    for(size_t m=0; m+1<bcol.size(); m+=2)
    {
        i = bcol[m];
        j = bcol[m+1];
        const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
        const long n0 = (long(i)*long(ny)+long(j))*long(nz);

        mc[4L*sk+qc] = 0.0f;
        mcl[4L*sk+qc] = 0.0f;

        for(int kk=0; kk<nz; ++kk)
        {
            const long q = long(kk)*sk + qc;
            act[q] = 1;

            for(int r=0; r<7; ++r)
            {
            const double v = rows[r][n0+kk];
            float *G = (float*)(B+rmgoff) + rmgaoff[ra[r]];
            float *L = (float*)(B+rmgoff) + rmgaoff[rl[r]];
            G[q] = float(v);
            L[q] = float(v-double(float(v)));
            }
        }
    }

    body_rhs(p,c);
}

void fnpf_device::body_rhs(lexer *p, fdm_fnpf *c)
{
    const int nz = p->knoz, ny = p->knoy;
    const double *rhs = c->rhsvec.V.data();

    for(size_t m=0; m+1<bcol.size(); m+=2)
    {
        const int i = bcol[m], j = bcol[m+1];
        const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
        const long n0 = (long(i)*long(ny)+long(j))*long(nz);

        for(int kk=0; kk<nz; ++kk)
        set0(RMG_DB,FA_R,long(kk)*sk+qc,rhs[n0+kk],true);
    }
}

void fnpf_device::operator_init(lexer *p)
{
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;
    a[0] = int(offF[FA_WL]); a[1] = int(offF[FA_EX]); a[2] = int(offF[FA_EY]); a[3] = int(offF[FA_EXX]); a[4] = int(offF[FA_EYY]);
    a[5] = int(offF[FA_BX]); a[6] = int(offF[FA_BY]); a[7] = int(offF[FA_BXX]); a[8] = int(offF[FA_BYY]);
    a[9] = int(offF[FA_SGZ]); a[10] = int(offF[FA_CS]);
    a[11] = l0(RMG_MC,FA_MC); a[12] = l0(RMG_MCL,FA_MC);
    a[13] = int(offF[FA_TX]); a[14] = int(offF[FA_TY]); a[15] = int(offB[FB_WALL]); a[16] = int(offF[FA_ZB]);
    a[17] = inflow ? int(offF[FA_MSB]) : -1;
    run(FNK_col,H);
    sync();
}

void fnpf_device::surface_vel(lexer *p, int s, fdm_fnpf *c, const signed char *mask, int r)
{
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = l0(RMG_DX,FA_X); a[1] = int(offF[s==0 ? FA_F0 : (s==1 ? FA_F1 : FA_F2)]); a[2] = int(offF[FA_CS]); a[3] = int(offF[FA_FZ]);
    a[4] = int(offF[FA_US]); a[5] = int(offF[FA_VS]); a[6] = int(offF[FA_WS]);
    a[7] = int(offF[FA_TX]); a[8] = int(offF[FA_TY]); a[9] = int(offB[FB_WALL]); a[10] = int(offF[FA_ZT]);
    a[11] = inflow ? int(offF[FA_UIN]) : -1;
    run(FNK_vels,H);
    sync();

    int i,j;
    int k = p->knoz;

    SLICELOOP4
    {
        const long q = IJ;

        if(mask!=nullptr && mask[q]<=r)
        continue;

        c->U[FIJK] = val(FA_US,q);
        c->V[FIJK] = val(FA_VS,q);
        c->W[FIJK] = val(FA_WS,q);
    }
}

void fnpf_device::psi_data(lexer *p, int s, slice &D, const double *v, const signed char *mask, int rh, int r)
{
    int i,j;
    const int marge = p->marge;

    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    if(v!=nullptr)
    {
    // the velocities at the free surface of the input of the stage
    a[0] = l0(RMG_DX,FA_X); a[1] = int(offF[s==0 ? FA_F0 : (s==1 ? FA_F1 : FA_F2)]); a[2] = int(offF[FA_CS]); a[3] = int(offF[FA_FZ]);
    a[4] = int(offF[FA_US]); a[5] = int(offF[FA_VS]); a[6] = int(offF[FA_WS]);
    a[7] = int(offF[FA_TX]); a[8] = int(offF[FA_TY]); a[9] = int(offB[FB_WALL]); a[10] = int(offF[FA_ZT]);
    a[11] = inflow ? int(offF[FA_UIN]) : -1;
    run(FNK_vels,H);

    // the last launch that reads the table is done (the solves since)
    const double *u=v, *w=v+3, *c0=v+6;

    setd(FA_PV,0,u[1]);
    setd(FA_PV,1,w[0]);
    setd(FA_PV,2,w[1]);
    setd(FA_PV,3,p->wd-c0[2]);

    ILOOP
    {
    const double rx = p->XP[IP]-c0[0];
    setd(FA_PV,4+2*long(i),w[2]*rx);
    setd(FA_PV,5+2*long(i),u[2]-w[1]*rx);
    }

    JLOOP
    {
    const double ry = p->YP[JP]-c0[1];
    setd(FA_PV,4+2*long(p->knox)+2*long(j),u[0]-w[2]*ry);
    setd(FA_PV,5+2*long(p->knox)+2*long(j),w[0]*ry);
    }
    }

    a[0] = int(offF[FA_PD]); a[1] = int(offF[FA_KE]); a[2] = int(offF[FA_KF]); a[3] = int(offF[FA_FZ]);
    a[4] = int(offF[s==0 ? FA_E0 : (s==1 ? FA_E1 : FA_E2)]);
    a[5] = int(offF[FA_US]); a[6] = int(offF[FA_VS]); a[7] = int(offF[FA_WS]);
    a[8] = v!=nullptr ? int(offF[FA_PV]) : -1;
    run(FNK_psid,H);
    sync();

    ILOOP
    JLOOP
    {
        const long q = IJ;

        if(mask[q]>r)
        continue;

        if(mask[q]<=rh)
        setd(FA_PD,q,D.V[q]);

        else
        D.V[q] = vald(FA_PD,q);
    }
}

void fnpf_device::coarsen()
{
    if(rmg==nullptr)
    return;

    sync();
    rmg->coarsen(rmglev);
}

void fnpf_device::svcopy(int sv, int a)
{
    fnk_host_par H = *H0;
    columns(H);
    H.sv = sv;
    H.svb = 0.0;
    H.a[0] = l0(RMG_DX,FA_X);
    H.a[1] = a;
    run(FNK_sv,H);
}

bool fnpf_device::psi_solve(lexer *p, fdm_fnpf *c, double *f, const slice &D, const signed char *mask, int r, int data)
{
    if(rmg==nullptr)
    return false;

    // the kind of the solve: its last solution as the start value outside the columns of the host
    long slot = -1;
    {
        auto it = pslot.find(f);
        if(it!=pslot.end())
        slot = it->second;
        else
        if(long(pslot.size())<npsi)
        {
        slot = long(pslot.size());
        pslot[f] = slot;
        }
    }
    const int as = slot>=0 ? int(offF[FA_PS] + 2*n0x*slot) : -1;

    // Fi kept, the start value: the last solution of the kind, in the columns of the host f
    svcopy(2,int(offF[FA_PB]));
    if(as>=0)
    svcopy(4,as);

    // the unit modes: no free-surface value
    if(data==2)
    {
    fnk_host_par Z = *H0;
    columns(Z);
    Z.a[0] = int(offF[FA_PD]);
    for(int m=1; m<9; ++m)
    Z.a[m] = -1;
    run(FNK_psid,Z);
    }

    if(!sync())
    return false;

    x_from_host(p,f,mask,r);

    if(data==0)
    slice_to_device(FA_PD,true,D);

    // the ghost nodes below the bed and the right-hand side of the regular columns from f (fnpf_6DOF::solve_psi:
    // bedbc_sig of f, fnpf_laplace_cds2::start with the free-surface value D)
    fnk_host_par H = *H0;
    columns(H);
    int *a = H.a;

    a[0] = l0(RMG_DX,FA_X); a[1] = int(offF[FA_BX]); a[2] = int(offF[FA_BY]); a[3] = int(offF[FA_SGZ]);
    a[4] = int(offF[FA_CS]); a[5] = int(offF[FA_BG]); a[6] = int(offF[FA_TX]); a[7] = int(offF[FA_TY]);
    a[8] = int(offB[FB_WALL]); a[9] = int(offF[FA_ZB]); a[10] = -1;
    run(FNK_bedg,H);

    for(int m=0; m<32; ++m)
    a[m] = 0;

    a[0] = l0(RMG_DX,FA_X); a[1] = l0(RMG_DB,FA_R); a[2] = int(offF[FA_PD]); a[3] = int(offF[FA_BG]); a[4] = int(offF[FA_CS]);
    a[5] = l0(RMG_MC,FA_MC); a[6] = l0(RMG_MCL,FA_MC); a[7] = l0(RMG_ML,FA_ML); a[8] = l0(RMG_MLL,FA_ML);
    a[9] = int(offF[FA_TX]); a[10] = int(offF[FA_TY]); a[11] = int(offB[FB_WALL]); a[12] = int(offF[FA_ZK]);
    a[13] = inflow ? -2 : -1; a[14] = -1; a[15] = -1; a[16] = -1;
    run(FNK_rhs,H);

    if(!sync())
    return false;

    body_rhs(p,c);

    // the rows and the coarse levels of the last phi solve
    if(!solve_x(p,false))
    return false;

    x_to_host(p,f,mask,r);

    // the solution kept for the next solve of the kind, Fi back
    if(as>=0)
    svcopy(2,as);
    svcopy(4,int(offF[FA_PB]));

    return sync();
}

void fnpf_device::slice_to_host(int a, bool df, slice &f) const
{
    for(long q=0; q<NS; ++q)
    f.V[q] = df ? vald(a,q) : val(a,q);
}

void fnpf_device::slice_to_device(int a, bool df, const slice &f)
{
    for(long q=0; q<NS; ++q)
    if(df)
    setd(a,q,f.V[q]);
    else
    set(a,q,f.V[q]);
}

void fnpf_device::pull_eta(fdm_fnpf *c)
{
    for(long q=0; q<NS; ++q)
    c->eta.V[q] = vald(FA_E0,q);
}

// ---------------------------------------------------------------------------------------------------------------------

void fnpf_device::pull_stage(lexer *p, fdm_fnpf *c, int s, slice &e, slice &f)
{
    const int Eo = s==0 ? FA_E1 : (s==1 ? FA_E2 : FA_E0);
    const int Fo = Eo + (FA_F0-FA_E0);

    for(long q=0; q<NS; ++q)
    {
    e.V[q] = vald(Eo,q);
    f.V[q] = vald(Fo,q);
    }

    int i,j;

    SLICELOOP4
    {
    const long q = IJ;
    c->WL.V[q] = val(FA_WL,q);
    c->Fx.V[q] = val(FA_FX,q);
    c->Fy.V[q] = val(FA_FY,q);
    c->Ex.V[q] = val(FA_EX,q);
    c->Ey.V[q] = val(FA_EY,q);
    c->Exu.V[q] = val(FA_EXU,q);
    c->Eyu.V[q] = val(FA_EYU,q);
    c->Exx.V[q] = val(FA_EXX,q);
    c->Eyy.V[q] = val(FA_EYY,q);

    // A 343 2: the bed curvature changes with the flags (wd_mask)
    if(dyn)
    {
    c->Bxx.V[q] = val(FA_BXX,q);
    c->Byy.V[q] = val(FA_BYY,q);
    }
    }
}

void fnpf_device::pull(lexer *p, fdm_fnpf *c, bool all)
{
    int i,j,k;

    for(long q=0; q<NS; ++q)
    {
    c->eta.V[q] = vald(FA_E0,q);
    c->Fifsf.V[q] = vald(FA_F0,q);
    }

    SLICELOOP4
    {
    const long q = IJ;
    c->WL.V[q] = val(FA_WL,q);
    c->Fz.V[q] = val(FA_FZ,q);
    c->Us.V[q] = val(FA_US,q);
    c->Vs.V[q] = val(FA_VS,q);
    c->Ws.V[q] = val(FA_WS,q);

    if(brk)
    {
    c->vb.V[q] = val(FA_VB,q);
    c->breaking.V[q] = int(val(FA_BRK,q)+0.5);
    c->breaklog.V[q] = c->breaking.V[q]>0 ? 1 : 0;
    }
    }

    if(!all)
    return;

    SLICELOOP4
    {
    const long q = IJ;
    c->Fx.V[q] = val(FA_FX,q);
    c->Fy.V[q] = val(FA_FY,q);
    c->Ex.V[q] = val(FA_EX,q);
    c->Ey.V[q] = val(FA_EY,q);
    c->Exu.V[q] = val(FA_EXU,q);
    c->Eyu.V[q] = val(FA_EYU,q);
    c->Exx.V[q] = val(FA_EXX,q);
    c->Eyy.V[q] = val(FA_EYY,q);
    }

    ILOOP
    JLOOP
    {
        const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
        k=0;
        const int c0 = FIJK;

        for(int kk=0; kk<p->knoz; ++kk)
        c->Fi[c0+kk] = val0(RMG_DX,FA_X,long(kk)*sk+qc,true);
    }
}

// pull with all, only in the columns around the point outputs (mask at most r)
void fnpf_device::pull_cols(lexer *p, fdm_fnpf *c, const signed char *mask, int r)
{
    int i,j,k;

    SLICELOOP4
    {
    const long q = IJ;

    if(mask[q]>r)
    continue;

    c->eta.V[q] = vald(FA_E0,q);
    c->Fifsf.V[q] = vald(FA_F0,q);
    c->WL.V[q] = val(FA_WL,q);
    c->Fz.V[q] = val(FA_FZ,q);
    c->Us.V[q] = val(FA_US,q);
    c->Vs.V[q] = val(FA_VS,q);
    c->Ws.V[q] = val(FA_WS,q);

    if(brk)
    {
    c->vb.V[q] = val(FA_VB,q);
    c->breaking.V[q] = int(val(FA_BRK,q)+0.5);
    c->breaklog.V[q] = c->breaking.V[q]>0 ? 1 : 0;
    }

    c->Fx.V[q] = val(FA_FX,q);
    c->Fy.V[q] = val(FA_FY,q);
    c->Ex.V[q] = val(FA_EX,q);
    c->Ey.V[q] = val(FA_EY,q);
    c->Exu.V[q] = val(FA_EXU,q);
    c->Eyu.V[q] = val(FA_EYU,q);
    c->Exx.V[q] = val(FA_EXX,q);
    c->Eyy.V[q] = val(FA_EYY,q);
    }

    ILOOP
    JLOOP
    {
        if(mask[IJ]>r)
        continue;

        const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
        k=0;
        const int c0 = FIJK;

        for(int kk=0; kk<p->knoz; ++kk)
        c->Fi[c0+kk] = val0(RMG_DX,FA_X,long(kk)*sk+qc,true);
    }
}

// ---------------------------------------------------------------------------------------------------------------------

void fnpf_device::note(const char *name, double d, double v)
{
    for(diff &x : dif)
    if(x.name==name)
    {
    x.d = MAX(x.d,d);
    x.v = MAX(x.v,v);
    return;
    }

    diff x;
    x.name = name;
    x.d = d;
    x.v = v;
    dif.push_back(x);
}

// after the stage solve of the CPU (fnpf_laplace_cds2::start with all rows stored): the ghost nodes below the bed, the
// right-hand side and the rows of the operator from the column data of the device against those of the CPU
void fnpf_device::check(lexer *p, fdm_fnpf *c)
{
    int i,j,k;
    const int nz = p->knoz;
    double db=0.0, vb=0.0, dr=0.0, vr=0.0, dm=0.0, vm=0.0, dz=0.0, vz=0.0;

    // (the CPU solve of N 60 3 runs with N 27 0: every row is stored)
    const bool rows = true;
    int n=0;

    // X 10: the columns with a body node and their neighbours have the rows and the right-hand side of the body
    // (fnpf_laplace_body_bc), which the column data of the device do not hold
    const bool bod = p->X10>0 && c->FBF!=nullptr;
    const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;

    ILOOP
    JLOOP
    {
        const long q = IJ;
        const long qc = long(i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
        k=0;
        const int c0 = FIJK;

        if(bod)
        {
        bool near = false;
        for(int kk=0; kk<=nz && !near; ++kk)
        {
            const int r = c0 + kk;
            near = c->FBF[r]!=0.0 || c->FBF[r-sI]!=0.0 || c->FBF[r+sI]!=0.0 || c->FBF[r-sJ]!=0.0 || c->FBF[r+sJ]!=0.0;
        }

        if(near)
        {
        n += nz;
        continue;
        }
        }

        // sigz
        dz = MAX(dz,fabs(val(FA_SGZ,q)-p->sigz[IJ]));
        vz = MAX(vz,fabs(p->sigz[IJ]));

        // the right-hand side
        for(int kk=0; kk<nz; ++kk)
        {
        const double r = val0(RMG_DB,FA_R,long(kk)*sk+qc,true);
        dr = MAX(dr,fabs(r-c->rhsvec.V[n+kk]));
        vr = MAX(vr,fabs(c->rhsvec.V[n+kk]));
        }

        // the rows from the column data (reefmg.cpp mf_column, rmg_mf_row); a dry column (A 343 1) is not solved
        if(rows && !(wd && p->wet[IJ]==0))
        {
        double cc[RMG_MCN];
        for(int m=0; m<RMG_MCN; ++m)
        cc[m] = val0(RMG_MC,FA_MC,long(m)*sk+qc,false);

        for(int kk=0; kk<nz; ++kk)
        {
            double r7[7];

            if(kk==0)
            {
            r7[0]=cc[10]; r7[1]=cc[11]; r7[2]=cc[12]; r7[3]=cc[13]; r7[4]=cc[14]; r7[5]=cc[15]; r7[6]=0.0;
            }
            else
            {
            const double s = val0(RMG_ML,FA_ML,kk,false);
            const double s2 = cc[5] + s*(cc[6] + s*cc[7]);
            const double sxx = cc[8] + s*cc[9];
            const double t1 = s2*val0(RMG_ML,FA_ML,nz+kk,false);
            const double t2 = s2*val0(RMG_ML,FA_ML,2*nz+kk,false);
            const double t3 = sxx*val0(RMG_ML,FA_ML,3*nz+kk,false);
            r7[0] = cc[4] + t1 + t2;
            r7[1] = cc[0]; r7[2] = cc[1]; r7[3] = cc[2]; r7[4] = cc[3];
            r7[5] = kk<nz-1 ? -(t1+t3) : 0.0;
            r7[6] = -(t2-t3);
            }

            const double h7[7] = {c->M.p[n+kk],c->M.n[n+kk],c->M.s[n+kk],c->M.w[n+kk],c->M.e[n+kk],c->M.t[n+kk],c->M.b[n+kk]};

            for(int m=0; m<7; ++m)
            {
            dm = MAX(dm,fabs(r7[m]-h7[m]));
            vm = MAX(vm,fabs(h7[m]));
            }
        }
        }

        n += nz;
    }

    note("sigz",dz,vz);
    note("the right-hand side",dr,vr);
    if(rows)
    note("the rows of the operator from the column data",dm,vm);
    (void)db; (void)vb;
}

// the ghost node below the bed of the device against bedbc_sig of the CPU (before its stage solve)
void fnpf_device::check_bed(lexer *p, fdm_fnpf *c)
{
    int i,j,k;
    double db=0.0, vb=0.0;

    SLICELOOP4
    {
        const long q = IJ;
        k=0;
        const double g = c->Fi[FIJKm1]-c->Fi[FIJK];
        db = MAX(db,fabs(val(FA_BG,q)-g));
        vb = MAX(vb,fabs(g));
    }

    note("the ghost node below the bed",db,vb);
}

// Fz of the device against fsfwvel of the CPU (after its stage solve and push_fi)
void fnpf_device::check_fz(lexer *p, fdm_fnpf *c)
{
    int i,j;
    double df=0.0, vf=0.0;

    // X 10: the CPU takes Fz of a footprint column from the free-surface node of Fi, a body node there (fnpf_6DOF
    // extrapolate), the device from Fifsf (the extension of the footprint); the footprint values are discarded
    // (fnpf_6DOF::footprint), so these columns are left out
    const bool bod = p->X10>0 && c->FBF!=nullptr;
    int k = p->knoz;

    SLICELOOP4
    {
        const long q = IJ;

        if(bod && c->FBF[FIJK]>0.5)
        continue;

        df = MAX(df,fabs(val(FA_FZ,q)-c->Fz.V[q]));
        vf = MAX(vf,fabs(c->Fz.V[q]));
    }

    note("Fz",df,vf);
}
