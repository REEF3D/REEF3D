// The free-surface kernels of the FNPF device (N 60; fnpf_device_kernels.h: fnk_disc, fnk_tend) against the free-surface
// conditions of the CPU (fnpf_fsfbc, fnpf_fsfbc_wd: fsfdisc with WENO5, kfsfbc, dfsfbc; A 311 4/5, A 314 2): no MPI, no
// REEF3D solver, no GPU. The CPU side is the solver's WENO5 code (weno_nug_func, ddweno_f_nug, fnpf_ddweno_f_nug) with the
// Godunov gradient and the terms of fnpf_fsfbc_terms.h; the kernels run as the reference device, in double (N 60 3) and in
// single precision (N 60 2).
// Build:  g++ -O2 -std=c++17 -I../../src fnpf_device_fsfbc_test.cpp -o fnpf_device_fsfbc_test
// Run:    ./fnpf_device_fsfbc_test
// Checks, on a stretched grid with waves, steps and one-node crests over dips of Fifsf in both directions:
//  - Fx, Ex, Exu, Exx, Fy, Ey, Eyu, Eyy and the tendencies of eta and Fifsf of every cell, with both texts of the y direction,
//  - the field has the cases of the rule: monotone, dips (Fx = 0), peaks,
//  - the upwind gradient and the upwind slope squared (the terms before) are not those numbers,
//  - a crest over a dip: Fx = 0, the tendency of eta is Fz (1 + Exu^2),
//  - a coast (A 343): dry cells, stencils that are not wet with A 316 0 and 1, the front of A 336.
// Architect: Hans Bihs

#include<algorithm>
#include<cmath>
#include<cstdio>
#include<string>
#include<vector>

// stand-ins for the solver headers (the include guards keep the real ones out; looping.h gives the macros)
#define LEXER_H_
#define FIELD_H_
#define SLICE_H_
#define INCREMENT_H_
#define FDM_H_
#define GHOSTCELL_H_
#include"looping.h"

class fdm;
class fdm2D;
class increment
{
public:
    increment() {}
    virtual ~increment() {}
    static int i,j,k,n,h;
    static int innercounter;
    static int marge;
    static fdm *aa;
    static fdm2D *bb;
};
int increment::i=0, increment::j=0, increment::k=0, increment::n=0, increment::h=0;
int increment::innercounter=0;
int increment::marge=5;
fdm *increment::aa=nullptr;
fdm2D *increment::bb=nullptr;

static const int NI=64, NJ=24, NK=2, G=5;   // cells and ghost cells per side (G = marge)

class lexer
{
public:
    double *XN=nullptr,*XP=nullptr,*YN=nullptr,*YP=nullptr,*ZN=nullptr,*ZP=nullptr;
    double *DXP=nullptr,*DYP=nullptr,*DZP=nullptr,*DXN=nullptr,*DYN=nullptr,*DZN=nullptr;
    int knox=NI, knoy=NJ, knoz=NK;
    int imin=-G, jmin=-G, jmax=NJ+2*G;
    int *wet=nullptr;
    int A318=0;
    double A319=1.0e-5;

    void Darray(double ***&a, int n1, int n2, int n3)
    {
        a = new double**[n1];
        for(int q=0;q<n1;++q){a[q]=new double*[n2]; for(int r=0;r<n2;++r) a[q][r]=new double[n3]();}
    }
    void Darray(double ****&a, int n1, int n2, int n3, int n4)
    {
        a = new double***[n1];
        for(int q=0;q<n1;++q){a[q]=new double**[n2]; for(int r=0;r<n2;++r){a[q][r]=new double*[n3]; for(int s=0;s<n3;++s) a[q][r][s]=new double[n4]();}}
    }
    void del_Darray(double ***&, int, int, int) {}
    void del_Darray(double ****&, int, int, int, int) {}
};

class field
{
public:
    field() : v((NI+2*G)*(NJ+2*G)*(NK+2*G),0.0) {}
    double& operator()(int i, int j, int k) {return v[((i+G)*(NJ+2*G) + j+G)*(NK+2*G) + k+G];}
    std::vector<double> v;
};

class slice
{
public:
    slice() : v((NI+2*G)*(NJ+2*G),0.0) {}
    double& operator()(int i, int j) {return v[(i+G)*(NJ+2*G) + j+G];}
    std::vector<double> v;
};

#include"../../src/weno_nug_func.cpp"
#include"../../src/weno_nug_func_precalc_qf.cpp"
#include"../../src/weno_nug_func_precalc_cf.cpp"
#include"../../src/weno_nug_func_precalc_isf.cpp"
#include"../../src/ddweno_f_nug.cpp"
#include"../../src/fnpf_ddweno_f_nug_sg.cpp"
#include"../../src/fnpf_fsfbc_terms.h"

#include"../../src/fnpf_device_kernels.h"

static int nfail=0, npass=0;
static void check(bool ok, const char *what)
{
    if(ok) ++npass;
    else ++nfail;
    std::printf("%s  %s\n", ok ? "ok  " : "FAIL", what);
}

// stretched grid
struct grid
{
    std::vector<double> xn,xp,yn,yp,zn,zp,dxp,dyp,dzp,dxn,dyn,dzn;
    std::vector<int> wet;
    lexer p;
    static void axis(std::vector<double> &n, std::vector<double> &c, std::vector<double> &dn, std::vector<double> &dc, double h, double s)
    {
        const int m = NI+1+4*G;
        n.assign(m,0.0); c.assign(m,0.0); dn.assign(m,h); dc.assign(m,h);
        for(int q=0;q<m;++q)
        n[q] = h*(q-G) + s*h*sin(0.21*(q-G));
        for(int q=0;q+1<m;++q)
        {
        c[q] = 0.5*(n[q]+n[q+1]);
        dn[q] = n[q+1]-n[q];
        }
        c[m-1] = c[m-2]+h;
        for(int q=0;q+1<m;++q)
        dc[q] = c[q+1]-c[q];
    }
    grid()
    {
        axis(xn,xp,dxn,dxp,0.05,0.8);
        axis(yn,yp,dyn,dyp,0.06,1.1);
        axis(zn,zp,dzn,dzp,0.1,0.0);
        wet.assign((NI+2*G)*(NJ+2*G),1);
        p.XN=xn.data(); p.XP=xp.data(); p.YN=yn.data(); p.YP=yp.data(); p.ZN=zn.data(); p.ZP=zp.data();
        p.DXP=dxp.data(); p.DYP=dyp.data(); p.DZP=dzp.data(); p.DXN=dxn.data(); p.DYN=dyn.data(); p.DZN=dzn.data();
        p.wet=wet.data();
    }
};

static int sq(int i, int j) {return (i+G)*(NJ+2*G) + j+G;}

enum out {WL,FX,EX,EXU,EXX,FY,EY,EYU,EYY,KE,KF,NOUT};
static const char *const oname[NOUT] = {"WL","Fx","Ex","Exu","Exx","Fy","Ey","Eyu","Eyy","K eta","K Fifsf"};
typedef std::vector<std::vector<double>> fields;

static const double grav=9.81;

// fsfdisc, kfsfbc, dfsfbc of the CPU: wd 0 fnpf_fsfbc, 1 fnpf_fsfbc_wd with A 316, the front cells; old: the terms before
// (Fx upwinded by the central difference, Ex by the same sign, |grad eta|^2 from Ex)
static fields cpu(grid &g, slice &eta, slice &F, slice &Fz, bool wd, int a316, const std::vector<int> &front, bool old=false)
{
    lexer *p=&g.p;
    ddweno_f_nug w(p);
    fnpf_ddweno_f_nug ww(p);
    slice dqF, dqE;
    fields o(NOUT,std::vector<double>((NI+2*G)*(NJ+2*G),0.0));

    auto upw = [](bool bw, bool fw, double gb, double gf, double vel)
    {
        if(vel>0.0 && bw) return gb;
        if(vel<0.0 && fw) return gf;
        if(bw && fw)      return 0.5*(gb+gf);
        if(bw)            return gb;
        if(fw)            return gf;
        return 0.0;
    };

    for(int d=0; d<2; ++d)
    {
        if(d==0) {w.dsdiffx(F,dqF); w.dsdiffx(eta,dqE);}
        else     {w.dsdiffy(F,dqF); w.dsdiffy(eta,dqE);}

        for(int i=0;i<NI;++i)
        for(int j=0;j<NJ;++j)
        {
            increment::i=i; increment::j=j;
            const int q=sq(i,j), a=d==0?1:0, b=1-a, st=d==0?NJ+2*G:1;
            if(p->wet[q]==0) continue;
            const double dm = d==0 ? p->DXP[i-1+G] : p->DYP[j-1+G], dp = d==0 ? p->DXP[i+G] : p->DYP[j+G];
            const double vel = (F(i+a,j+b)-F(i-a,j-b))/(dp+dm);
            auto up = [&](slice &s, double v) {return d==0 ? w.dswenox_dq(s,v) : w.dswenoy_dq(s,v);};
            double f;
            if(old)     f = up(dqF,vel);
            else if(wd) f = d==0 ? ww.dswenox_dq_wd_god(dqF,vel,0,a316) : ww.dswenoy_dq_wd_god(dqF,vel,0,a316);
            else        f = fnpf_godunov_grad(up(dqF,1.0),up(dqF,-1.0));
            double e = up(dqE,(!old && f!=0.0) ? f : vel);
            double es = d==0 ? w.dswenox_dq_sym(dqE) : w.dswenoy_dq_sym(dqE);
            double exx = ((eta(i+a,j+b)-eta(i,j))/dp - (eta(i,j)-eta(i-a,j-b))/dm)/(d==0 ? p->DXN[i+G] : p->DYN[j+G]);
            if(front[q])
            {
                const bool bw = p->wet[q-st]==1, fw = p->wet[q+st]==1;
                const double gb = bw ? (eta(i,j)-eta(i-a,j-b))/dm : 0.0, gf = fw ? (eta(i+a,j+b)-eta(i,j))/dp : 0.0;
                e = upw(bw,fw,gb,gf,f);
                es = upw(bw,fw,gb,gf,0.0);
                exx = 0.0;
            }
            if(old) es = e;
            o[d==0?FX:FY][q]=f; o[d==0?EX:EY][q]=e; o[d==0?EXU:EYU][q]=es; o[d==0?EXX:EYY][q]=exx;
        }
    }

    for(int i=0;i<NI;++i)
    for(int j=0;j<NJ;++j)
    {
        const int q=sq(i,j);
        o[WL][q] = eta(i,j) + 1.0;
        if(p->wet[q]==0) continue;
        o[KE][q] = fnpf_kfsfbc_term(o[FX][q],o[FY][q],Fz(i,j),o[EX][q],o[EY][q],o[EXU][q],o[EYU][q]);
        o[KF][q] = fnpf_dfsfbc_term(o[FX][q],o[FY][q],Fz(i,j),o[EXU][q],o[EYU][q],grav,eta(i,j));
    }
    return o;
}

// fnk_disc and fnk_tend of the reference device; text: the text of the y direction (a[31])
template<class T, class par, void (*disc)(const par,int,T*,unsigned char*,int*), void (*tend)(const par,int,T*,unsigned char*,int*)>
static fields dev(grid &g, slice &eta, slice &F, slice &Fz, bool wd, int a316, const std::vector<int> &front, int text)
{
    lexer *p=&g.p;
    ddweno_f_nug wn(p);
    const int ns=(NI+2*G)*(NJ+2*G);
    const int oE=0, oF=2*ns, oD=4*ns, oZ=5*ns, oO=6*ns, oX=oO+NOUT*ns, oY=oX+(NI+6)*FNK_TW, oW=oY+(NJ+6)*FNK_TW;
    std::vector<T> A(oW+8,T(0));
    std::vector<unsigned char> B(ns,0);

    for(int q=0;q<ns;++q)
    {
        A[oE+2*q]=T(eta.v[q]); A[oE+2*q+1]=T(eta.v[q]-double(T(eta.v[q])));
        A[oF+2*q]=T(F.v[q]);   A[oF+2*q+1]=T(F.v[q]-double(T(F.v[q])));
        A[oD+q]=T(1.0);
        A[oZ+q]=T(Fz.v[q]);
    }

    // the tables as fnpf_device fills them
    double ****qf[2]={wn.qfx,wn.qfy}, ****isf[2]={wn.isfx,wn.isfy}, ***cf[2]={wn.cfx,wn.cfy};
    const double *DP[2]={p->DXP,p->DYP}, *DN[2]={p->DXN,p->DYN};
    const int kn[2]={NI,NJ}, at[2]={oX,oY};
    for(int d=0;d<2;++d)
    for(int m=-3;m<kn[d]+3;++m)
    {
        T *t=&A[at[d]+(m+3)*FNK_TW];
        const int M=m+G;
        if(m>=0 && m<kn[d])
        for(int r=0;r<6;++r)
        {
            t[2*r]=T(qf[d][M][0][r][0]); t[2*r+1]=T(qf[d][M][0][r][1]); t[12+r]=T(cf[d][M][0][r]);
            for(int c=0;c<3;++c) t[18+3*r+c]=T(isf[d][M][0][r][c]);
        }
        t[36]=T(DP[d][M]); t[37]=T(DN[d][M]); t[38]=T(DP[d][M]+DP[d][M-1]);
    }

    par P=par();
    P.imin=-G; P.jmin=-G; P.jmax=NJ+2*G; P.ns=ns; P.knox=NI; P.knoy=NJ; P.jdir=1;
    P.ni=NI; P.nj=NJ; P.g=T(grav); P.ydir=T(1); P.psi=T(1.0e-6); P.eps=T(0); P.wt=0;
    P.wd=-1; P.wk=-1; P.cr=-1;

    // the byte of a cell: 1 wet, 2 front (A 336), 8 .. 64 the stencils from the left and right in x and y are wet
    if(wd)
    {
        P.wd=0; P.wk=oW;                      // the constants of the coast; [4] = 0: N 60 3, the numbers of the CPU
        A[oW]=T(-1.0e10); A[oW+4]=sizeof(T)==8 ? T(0) : T(1);
        auto all = [&](int q, int st, int a, int b) {for(int m=a;m<=b;++m) if(p->wet[q+m*st]==0) return false; return true;};
        for(int q=0;q<ns;++q) B[q] = p->wet[q]==1 ? 1 : 0;
        for(int i=0;i<NI;++i)
        for(int j=0;j<NJ;++j)
        {
            const int q=sq(i,j), sx=NJ+2*G;
            B[q] |= (front[q]?2:0) | (all(q,sx,-3,2)?8:0) | (all(q,sx,-2,3)?16:0) | (all(q,1,-3,2)?32:0) | (all(q,1,-2,3)?64:0);
        }
    }

    auto O = [&](int m) {return oO+m*ns;};
    int *a=P.a;
    for(int m=0;m<32;++m) a[m]=0;
    a[0]=oE; a[1]=oF; a[2]=O(WL); a[3]=oD; a[4]=O(FX); a[5]=O(EX); a[6]=O(EXX); a[7]=O(FY); a[8]=O(EY); a[9]=O(EYY);
    a[10]=oX; a[11]=oY; a[12]=(wd && a316!=0) ? 1 : 0; a[13]=O(EXU); a[14]=O(EYU); a[30]=1; a[31]=text;
    for(int n=0;n<NI*NJ;++n) disc(P,n,A.data(),B.data(),nullptr);

    a[0]=O(FX); a[1]=O(FY); a[2]=O(EX); a[3]=O(EY); a[4]=oZ; a[5]=oE; a[6]=O(KE); a[7]=O(KF); a[8]=-1; a[9]=O(EXU); a[10]=O(EYU);
    for(int n=0;n<NI*NJ;++n) tend(P,n,A.data(),B.data(),nullptr);

    fields o(NOUT,std::vector<double>(ns,0.0));
    for(int m=0;m<NOUT;++m)
    for(int q=0;q<ns;++q)
    o[m][q]=double(A[O(m)+q]);
    return o;
}

#define DEV64 dev<double,fnk64::fnk_par,fnk64::fnk_disc,fnk64::fnk_tend>
#define DEV32 dev<float,fnk32::fnk_par,fnk32::fnk_disc,fnk32::fnk_tend>

// the largest difference over the largest value, of all the results
static double differ(const fields &a, const fields &b, std::string *where=nullptr)
{
    double r=0.0;
    for(int m=0;m<NOUT;++m)
    {
        double d=0.0, v=1.0e-30;
        for(int i=0;i<NI;++i)
        for(int j=0;j<NJ;++j)
        {
            d=std::max(d,fabs(a[m][sq(i,j)]-b[m][sq(i,j)]));
            v=std::max(v,fabs(a[m][sq(i,j)]));
        }
        if(!(d/v<=r)) {r=d/v; if(where) *where=oname[m];}
    }
    return r;
}

int main()
{
    grid g;
    slice eta, F, Fz;
    char buf[512];
    std::string wh;
    const std::vector<int> none((NI+2*G)*(NJ+2*G),0);

    // waves, steps, one-node crests over dips
    for(int i=-G;i<NI+G;++i)
    for(int j=-G;j<NJ+G;++j)
    {
        eta(i,j) = 0.10*sin(0.37*i) + 0.08*cos(0.43*j) + (((i+2*j+40)%17)<4 ? 0.03 : 0.0) + ((i*7+j*13+400)%41==0 ? 0.09 : 0.0);
        F(i,j)   = 0.40*cos(0.31*i) - 0.35*sin(0.39*j) + (((2*i+j+60)%19)<5 ? 0.02 : 0.0) - ((i*7+j*13+400)%41==0 ? 0.067 : 0.0);
        Fz(i,j)  = -0.3 + 0.5*sin(0.2*i+0.3*j);
    }

    const fields c = cpu(g,eta,F,Fz,false,0,none);

    // the cases of the rule in the field
    {
        ddweno_f_nug w(&g.p);
        slice dq;
        w.dsdiffx(F,dq);
        int nm=0, nd=0, np=0;
        for(int i=0;i<NI;++i)
        for(int j=0;j<NJ;++j)
        {
            increment::i=i; increment::j=j;
            const double l=w.dswenox_dq(dq,1.0), r=w.dswenox_dq(dq,-1.0);
            if(l*r>0.0) ++nm;
            else if(l<r) ++nd;
            else ++np;
        }
        std::snprintf(buf,sizeof buf,"the field in x: %d cells monotone, %d dips, %d peaks of Fifsf",nm,nd,np);
        check(nm>100 && nd>10 && np>10,buf);
    }

    for(int text=0;text<2;++text)
    {
        const double d=differ(c,DEV64(g,eta,F,Fz,false,0,none,text),&wh);
        std::snprintf(buf,sizeof buf,"double, text %d of y: largest difference / largest value %.1e (%s)",text,d,wh.c_str());
        check(d<1.0e-12,buf);
    }
    {
        const double d=differ(c,DEV32(g,eta,F,Fz,false,0,none,0),&wh);
        std::snprintf(buf,sizeof buf,"single precision, the state in double-float: %.1e (%s)",d,wh.c_str());
        check(d<2.0e-5,buf);
    }
    {
        const fields o=cpu(g,eta,F,Fz,false,0,none,true);
        double de=0.0, df=0.0, ve=0.0, vf=0.0;
        for(int i=0;i<NI;++i)
        for(int j=0;j<NJ;++j)
        {
            const int q=sq(i,j);
            de=std::max(de,fabs(o[KE][q]-c[KE][q])); ve=std::max(ve,fabs(c[KE][q]));
            df=std::max(df,fabs(o[KF][q]-c[KF][q])); vf=std::max(vf,fabs(c[KF][q]));
        }
        std::snprintf(buf,sizeof buf,"the terms before (upwind Fx, |grad eta|^2 from the upwind slope): K eta differs by %.2f of %.2f, K Fifsf by %.2f of %.2f",de,ve,df,vf);
        check(de>0.1*ve && df>0.1*vf,buf);
    }

    // one-node crest over a dip on a slow flow
    {
        slice e1, f1, z1;
        const int ic=NI/2, jc=NJ/2;
        for(int i=-G;i<NI+G;++i)
        for(int j=-G;j<NJ+G;++j)
        {
            f1(i,j) = 0.05*g.xp[i+G];
            z1(i,j) = -0.3;
        }
        e1(ic,jc) = 0.09;
        f1(ic,jc) -= 0.067;
        const fields d=DEV64(g,e1,f1,z1,false,0,none,0);
        const int q=sq(ic,jc);
        const double k0=-0.3*(1.0 + d[EXU][q]*d[EXU][q] + d[EYU][q]*d[EYU][q]);
        std::snprintf(buf,sizeof buf,"crest over a dip: Fx %.3f, Fy %.3f, K eta %+.3f (Fz alone %+.3f)",d[FX][q],d[FY][q],d[KE][q],k0);
        check(d[FX][q]==0.0 && d[FY][q]==0.0 && fabs(d[KE][q]-k0)<1.0e-12,buf);
    }

    // a coast: a shore along y with an oblique edge, an island, a single dry cell
    for(int i=-G;i<NI+G;++i)
    for(int j=-G;j<NJ+G;++j)
    g.wet[sq(i,j)] = (i>50+(j/5) || (abs(i-20)<3 && abs(j-12)<3) || (i==35 && j==6)) ? 0 : 1;

    std::vector<int> front(none);
    int nf=0, ndry=0;
    for(int i=0;i<NI;++i)
    for(int j=0;j<NJ;++j)
    {
        const int q=sq(i,j);
        if(g.wet[q]==0) {++ndry; continue;}
        for(int m=1;m<=3;++m)
        if(g.wet[q-m]==0 || g.wet[q+m]==0 || g.wet[q-m*(NJ+2*G)]==0 || g.wet[q+m*(NJ+2*G)]==0) front[q]=1;
        nf+=front[q];
    }

    for(int a316=0;a316<2;++a316)
    for(int fr=0;fr<2;++fr)
    {
        const std::vector<int> &ff = fr ? front : none;
        const fields cw=cpu(g,eta,F,Fz,true,a316,ff);
        double d=0.0;
        for(int text=0;text<2;++text) d=std::max(d,differ(cw,DEV64(g,eta,F,Fz,true,a316,ff,text)));
        const double s=differ(cw,DEV32(g,eta,F,Fz,true,a316,ff,0));
        std::snprintf(buf,sizeof buf,"coast (%d dry cells), A 316 %d, front of A 336 %s (%d cells): double %.1e, single %.1e",ndry,a316,fr?"on ":"off",fr?nf:0,d,s);
        check(d<1.0e-12 && s<2.0e-5,buf);
    }

    std::printf("%d passed, %d failed\n",npass,nfail);
    return nfail==0 ? 0 : 1;
}
