// Standalone check of the eta slopes of the FNPF free-surface conditions (fnpf_fsfbc::fsfdisc, kfsfbc, dfsfbc
// with WENO5, A 311 4/5): no MPI, no REEF3D solver. The WENO5 code is the one of the solver (weno_nug_func,
// ddweno_f_nug: dsdiffx, dswenox_dq, dswenox_dq_sym), the FSBC terms the ones of fnpf_fsfbc_terms.h.
// Build:  g++ -O2 -std=c++17 -I../../src fnpf_fsfbc_slope_test.cpp -o fnpf_fsfbc_slope_test
// Run:    ./fnpf_fsfbc_slope_test
// Checks:
//  - linear eta: upwind (both signs) and symmetric slopes give the slope exactly, in x and y,
//  - smooth wave (20 cells per wave length): the symmetric slope is closer to d eta/dx than the upwind one,
//  - single-node crest on a flat surface: the symmetric slope at the crest is zero, the upwind one is not;
//    Fz |grad eta|^2 at the crest is zero with the symmetric slope (old: Fz Ex^2 > 0, lifts the crest),
//  - feedback on a sloped surface (the OC5 heave-plate stop, 2026-12-19): d(deta/dt)/d(bump) at the crest
//    from the slope-squared term, old (upwind) against new (symmetric),
//  - fnpf_kfsfbc_term / fnpf_dfsfbc_term with Exs = Ex reproduce the old expressions bitwise.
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

static const int NI=48, NJ=24, NK=2, G=5;   // cells and ghost cells per side (G = marge)

class lexer
{
public:
    double *XN=nullptr,*XP=nullptr,*YN=nullptr,*YP=nullptr,*ZN=nullptr,*ZP=nullptr;
    double *DXP=nullptr,*DYP=nullptr,*DZP=nullptr,*DXN=nullptr,*DYN=nullptr,*DZN=nullptr;
    int knox=NI, knoy=NJ, knoz=NK;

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
#include"../../src/fnpf_fsfbc_terms.h"

static int nfail=0, npass=0;
static void check(bool ok, const std::string &what)
{
    if(ok) ++npass;
    else ++nfail;
    std::printf("%s  %s\n", ok ? "ok  " : "FAIL", what.c_str());
}

// uniform grid, spacing 1 m as the OC5 case (nodes at integer, centres at half-integer positions)
struct grid
{
    std::vector<double> xn,xp,yn,yp,zn,zp,dx,dy,dz;
    lexer p;
    grid()
    {
        const int n = NI+1+4*G;
        xn.resize(n); xp.resize(n); yn.resize(n); yp.resize(n); zn.resize(n); zp.resize(n);
        dx.assign(n,1.0); dy.assign(n,1.0); dz.assign(n,1.0);
        for(int q=0;q<n;++q)
        {
            xn[q]=yn[q]=zn[q] = q-G;
            xp[q]=yp[q]=zp[q] = q-G+0.5;
        }
        p.XN=xn.data(); p.XP=xp.data(); p.YN=yn.data(); p.YP=yp.data(); p.ZN=zn.data(); p.ZP=zp.data();
        p.DXP=dx.data(); p.DYP=dy.data(); p.DZP=dz.data(); p.DXN=dx.data(); p.DYN=dy.data(); p.DZN=dz.data();
    }
    static double x(int i) {return i+0.5;}
    static double y(int j) {return j+0.5;}
};

struct slopes {double up_p, up_m, sym;};

// the calls of fnpf_fsfbc::fsfdisc (WENO5 branch) at column (ic,jc)
static slopes sx(ddweno_f_nug &w, slice &eta, int ic, int jc)
{
    slice dq;
    w.dsdiffx(eta,dq);
    increment::i=ic; increment::j=jc;
    slopes s;
    s.up_p = w.dswenox_dq(dq, 1.0);
    s.up_m = w.dswenox_dq(dq,-1.0);
    s.sym  = w.dswenox_dq_sym(dq);
    return s;
}

static slopes sy(ddweno_f_nug &w, slice &eta, int ic, int jc)
{
    slice dq;
    w.dsdiffy(eta,dq);
    increment::i=ic; increment::j=jc;
    slopes s;
    s.up_p = w.dswenoy_dq(dq, 1.0);
    s.up_m = w.dswenoy_dq(dq,-1.0);
    s.sym  = w.dswenoy_dq_sym(dq);
    return s;
}

static void fill(slice &e, double (*f)(double,double))
{
    for(int i=-G;i<NI+G;++i)
    for(int j=-G;j<NJ+G;++j)
    e(i,j) = f(grid::x(i),grid::y(j));
}

int main()
{
    grid g;
    ddweno_f_nug w(&g.p);
    char buf[512];

    const int ic=NI/2, jc=NJ/2;

    // 1. linear eta
    {
        slice e;
        fill(e,[](double x, double y){return 0.3 - 0.27*x + 0.11*y;});
        slopes a = sx(w,e,ic,jc), b = sy(w,e,ic,jc);
        double err = std::max({fabs(a.up_p+0.27),fabs(a.up_m+0.27),fabs(a.sym+0.27),fabs(b.up_p-0.11),fabs(b.up_m-0.11),fabs(b.sym-0.11)});
        std::snprintf(buf,sizeof buf,"linear eta: upwind (+,-) and symmetric slopes exact in x and y (max error %.1e)",err);
        check(err<1.0e-12,buf);
    }

    // 2. smooth wave, 20 cells per wave length
    {
        slice e;
        fill(e,[](double x, double){return 0.5*sin(2.0*M_PI*x/20.0);});
        double eu=0.0, es=0.0;
        for(int i=0;i<NI;++i)
        {
            slopes a = sx(w,e,i,jc);
            const double ex = 0.5*2.0*M_PI/20.0*cos(2.0*M_PI*grid::x(i)/20.0);
            eu = std::max(eu,fabs(a.up_p-ex));
            es = std::max(es,fabs(a.sym-ex));
        }
        std::snprintf(buf,sizeof buf,"smooth wave (20 cells/L, slope 0.157): max error upwind %.2e, symmetric %.2e",eu,es);
        check(es<eu,buf);
    }

    // 3. single-node crest (0.1 m) on a flat surface, in x and in y
    {
        slice e;
        e(ic,jc) = 0.1;
        slopes a = sx(w,e,ic,jc), b = sy(w,e,ic,jc);
        std::snprintf(buf,sizeof buf,"single-node crest 0.1 m: Ex upwind +%.4f / %.4f, symmetric %.1e; Ey symmetric %.1e",a.up_p,a.up_m,a.sym,b.sym);
        check(fabs(a.sym)<1.0e-14 && fabs(b.sym)<1.0e-14 && fabs(a.up_p)>0.05 && fabs(a.up_m)>0.05,buf);

        const double Fx=1.0, Fy=0.0, Fz=4.0;
        const double kold = fnpf_kfsfbc_term(Fx,Fy,Fz,a.up_p,b.up_p,a.up_p,b.up_p);
        const double knew = fnpf_kfsfbc_term(Fx,Fy,Fz,a.up_p,b.up_p,a.sym,b.sym);
        std::snprintf(buf,sizeof buf,"  crest deta/dt with Fz = 4, Fx = 1: old %.4f, new %.4f (Fz alone 4 + transport %.4f)",
                      kold,knew,-Fx*a.up_p);
        check(fabs(knew-(Fz-Fx*a.up_p))<1.0e-14 && kold>knew,buf);
    }

    // 4. feedback on a sloped surface: background slope 0.3 along x and -0.25 along y (the OC5 column at
    //    211.75 s: central slopes 0.19, -0.25), Fz = 4, Fx = 0.5, Fy = -1.6; d(deta/dt)/d(bump) at the crest,
    //    from the slope-squared term only, by a difference of bumps 0 and 1e-4 m
    {
        const double Fz=4.0, Fx=0.5, Fy=-1.6, d=1.0e-4;
        double kt[2][2];   // [old,new][bump 0, d]
        for(int b=0;b<2;++b)
        {
            slice e;
            fill(e,[](double x, double y){return 0.3*x - 0.25*y;});
            e(ic,jc) += b*d;
            slopes a = sx(w,e,ic,jc), c = sy(w,e,ic,jc);
            const double exu = Fx>0.0 ? a.up_p : a.up_m;
            const double eyu = Fy>0.0 ? c.up_p : c.up_m;
            kt[0][b] = Fz*(exu*exu + eyu*eyu);
            kt[1][b] = Fz*(a.sym*a.sym + c.sym*c.sym);
        }
        const double gold = (kt[0][1]-kt[0][0])/d, gnew = (kt[1][1]-kt[1][0])/d;
        std::snprintf(buf,sizeof buf,"feedback of Fz|grad eta|^2 on a crest: d(deta/dt)/d(bump) old %+.3f 1/s (growth), new %+.3f 1/s",gold,gnew);
        check(gold>0.5 && fabs(gnew)<0.02*gold,buf);

        // large bump: 0.5 m (the OC5 bump at 211.9 s), the term at the crest
        slice e;
        fill(e,[](double x, double y){return 0.3*x - 0.25*y;});
        e(ic,jc) += 0.5;
        slopes a = sx(w,e,ic,jc), c = sy(w,e,ic,jc);
        const double exu = a.up_p, eyu = c.up_m;
        std::snprintf(buf,sizeof buf,"  0.5 m bump: Fz|grad eta|^2 old %.3f m/s (Ex %.3f, Ey %.3f), new %.3f m/s (Ex %.3f, Ey %.3f), flat 0.61",
                      Fz*(exu*exu+eyu*eyu),exu,eyu,Fz*(a.sym*a.sym+c.sym*c.sym),a.sym,c.sym);
        check(Fz*(a.sym*a.sym+c.sym*c.sym) < 0.7 && Fz*(exu*exu+eyu*eyu) > 1.0,buf);
    }

    // 5. the term functions with Exs = Ex are the old expressions, bitwise
    {
        unsigned s=7u; int bad=0;
        auto r=[&](){s=1664525u*s+1013904223u; return ((s>>8)*(1.0/16777216.0)-0.5)*6.0;};
        for(int q=0;q<10000;++q)
        {
            const double Fx=r(),Fy=r(),Fz=r(),Ex=r(),Ey=r(),eta=r(),gg=9.81;
            const double ko = - Fx*Ex - Fy*Ey + Fz*(1.0 + pow(Ex,2.0) + pow(Ey,2.0));
            const double dold = - 0.5*Fx*Fx - 0.5*Fy*Fy + 0.5*pow(Fz,2.0)*(1.0 + pow(Ex,2.0) + pow(Ey,2.0)) - gg*eta;
            if(fnpf_kfsfbc_term(Fx,Fy,Fz,Ex,Ey,Ex,Ey)!=ko) ++bad;
            if(fnpf_dfsfbc_term(Fx,Fy,Fz,Ex,Ey,gg,eta)!=dold) ++bad;
        }
        std::snprintf(buf,sizeof buf,"fnpf_kfsfbc_term, fnpf_dfsfbc_term with Exs = Ex: old expressions bitwise (10000 random sets, %d differ)",bad);
        check(bad==0,buf);
    }

    std::printf("%d passed, %d failed\n",npass,nfail);
    return nfail==0 ? 0 : 1;
}
