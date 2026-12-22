// Standalone check of the surface velocity Fx, Fy of the FNPF free-surface conditions (fnpf_fsfbc::fsfdisc and
// fnpf_fsfbc_wd::fsfdisc with WENO5, A 311 4/5; kfsfbc, dfsfbc): no MPI, no REEF3D solver. The WENO5 code is the
// one of the solver (weno_nug_func, ddweno_f_nug: dsdiffx, dswenox_dq; fnpf_ddweno_f_nug: dswenox_dq_wd_god),
// the Godunov gradient and the FSBC terms the ones of fnpf_fsfbc_terms.h.
// Build:  g++ -O2 -std=c++17 -I../../src fnpf_fsfbc_velocity_test.cpp -o fnpf_fsfbc_velocity_test
// Run:    ./fnpf_fsfbc_velocity_test
// Old: Fx = WENO5 of Fifsf upwinded by the sign of the central difference of Fifsf, Ex upwinded by the same sign.
// New: Fx = Godunov gradient of the two WENO5 biases (fnpf_godunov_grad, H = p^2/2), Ex upwinded by the sign of
//      the new Fx, by the sign of the central difference where Fx = 0.
// Checks:
//  - the Godunov rule on its five cases (both positive, both negative, dip, peak either way),
//  - linear Fifsf: Fx is the slope exactly, in x and y, also the wet-dry Fx where all is wet,
//  - monotone Fifsf: new Fx = old Fx exactly (bit for bit), and the wet-dry Fx = the new Fx,
//  - smooth wave (20 cells per wave length): the error of the new Fx against dFi/dx, next to the old one,
//  - the Windmoor decay signature (two-level AMR, dx 0.0125 m, 2026-12-21): a one-node eta crest over a Fifsf
//    dip on a slow background flow. Old: -Fx Ex > 0 lifts the crest, -0.5 Fx^2 deepens the dip; new: Fx = 0,
//  - growth: eta_t = K, Fifsf_t = D (Fz = 0, gravity only) from a 5 mm crest over an 8 mm2/s dip, RK3 for 0.05 s
//    (the observed blow-up took 0.014 s from there, in 2D with Fz): old grows without bound, new stays at the seed size.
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
static const double H=0.0125;               // grid spacing, the level-2 cells of the Windmoor run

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

static int nfail=0, npass=0;
static void check(bool ok, const std::string &what)
{
    if(ok) ++npass;
    else ++nfail;
    std::printf("%s  %s\n", ok ? "ok  " : "FAIL", what.c_str());
}

// uniform grid, spacing H
struct grid
{
    std::vector<double> xn,xp,yn,yp,zn,zp,dx,dy,dz;
    std::vector<int> wet;
    lexer p;
    grid()
    {
        const int n = NI+1+4*G;
        xn.resize(n); xp.resize(n); yn.resize(n); yp.resize(n); zn.resize(n); zp.resize(n);
        dx.assign(n,H); dy.assign(n,H); dz.assign(n,H);
        for(int q=0;q<n;++q)
        {
            xn[q]=yn[q]=zn[q] = (q-G)*H;
            xp[q]=yp[q]=zp[q] = (q-G+0.5)*H;
        }
        wet.assign((NI+2*G)*(NJ+2*G),1);
        p.XN=xn.data(); p.XP=xp.data(); p.YN=yn.data(); p.YP=yp.data(); p.ZN=zn.data(); p.ZP=zp.data();
        p.DXP=dx.data(); p.DYP=dy.data(); p.DZP=dz.data(); p.DXN=dx.data(); p.DYN=dy.data(); p.DZN=dz.data();
        p.wet=wet.data();
    }
    static double x(int i) {return (i+0.5)*H;}
    static double y(int j) {return (j+0.5)*H;}
};

static void fill(slice &e, double (*f)(double,double))
{
    for(int i=-G;i<NI+G;++i)
    for(int j=-G;j<NJ+G;++j)
    e(i,j) = f(grid::x(i),grid::y(j));
}

// Fx, Ex, Exu of fnpf_fsfbc::fsfdisc (WENO5 branch) at (i,j), old and new, from the face differences
struct disc {double Fx, Ex, Exu;};

static disc disc_old(ddweno_f_nug &w, slice &F, slice &dqF, slice &dqE, int i, int j)
{
    increment::i=i; increment::j=j;
    const double uvel = (F(i+1,j) - F(i-1,j))/(2.0*H);
    disc d;
    d.Fx  = w.dswenox_dq(dqF,uvel);
    d.Ex  = w.dswenox_dq(dqE,uvel);
    d.Exu = w.dswenox_dq_sym(dqE);
    return d;
}

static disc disc_new(ddweno_f_nug &w, slice &F, slice &dqF, slice &dqE, int i, int j)
{
    increment::i=i; increment::j=j;
    const double uvel = (F(i+1,j) - F(i-1,j))/(2.0*H);
    disc d;
    d.Fx  = fnpf_godunov_grad(w.dswenox_dq(dqF,1.0),w.dswenox_dq(dqF,-1.0));
    d.Ex  = w.dswenox_dq(dqE,d.Fx!=0.0 ? d.Fx : uvel);
    d.Exu = w.dswenox_dq_sym(dqE);
    return d;
}

// eta_t = K, Fifsf_t = D along x at row jc (Fy = Ey = 0), Fz given, gravity g; RK3 (Shu-Osher) as fnpf_RK3.
// Ghost and boundary cells keep their initial values (the crest is in the middle, far from them).
// Returns the largest |eta - eta0| reached; stops when it passes 1 m.
static double integrate(ddweno_f_nug &w, slice eta, slice F, bool newdisc, double Fz, double g, double tend, int jc)
{
    const slice eta0 = eta;
    double t=0.0, emax=0.0;
    auto rhs = [&](slice &e, slice &f, std::vector<double> &K, std::vector<double> &D, double &umax)
    {
        slice dqF, dqE;
        w.dsdiffx(f,dqF);
        w.dsdiffx(e,dqE);
        umax=0.0;
        for(int i=4;i<NI-4;++i)
        {
            const disc d = newdisc ? disc_new(w,f,dqF,dqE,i,jc) : disc_old(w,f,dqF,dqE,i,jc);
            K[i] = fnpf_kfsfbc_term(d.Fx,0.0,Fz,d.Ex,0.0,d.Exu,0.0);
            D[i] = fnpf_dfsfbc_term(d.Fx,0.0,Fz,d.Exu,0.0,g,e(i,jc));
            umax = std::max(umax,fabs(d.Fx));
        }
    };
    std::vector<double> K(NI,0.0), D(NI,0.0);
    while(t<tend)
    {
        double umax;
        slice e1=eta, f1=F, e2, f2;
        rhs(eta,F,K,D,umax);
        const double dt = std::min(tend-t, 0.1*H/std::max(umax,0.1));
        for(int i=4;i<NI-4;++i){e1(i,jc)=eta(i,jc)+dt*K[i]; f1(i,jc)=F(i,jc)+dt*D[i];}
        rhs(e1,f1,K,D,umax);
        e2=e1; f2=f1;
        for(int i=4;i<NI-4;++i){e2(i,jc)=0.75*eta(i,jc)+0.25*(e1(i,jc)+dt*K[i]); f2(i,jc)=0.75*F(i,jc)+0.25*(f1(i,jc)+dt*D[i]);}
        rhs(e2,f2,K,D,umax);
        for(int i=4;i<NI-4;++i)
        {
            eta(i,jc) = eta(i,jc)/3.0 + 2.0/3.0*(e2(i,jc)+dt*K[i]);
            F(i,jc)   = F(i,jc)/3.0   + 2.0/3.0*(f2(i,jc)+dt*D[i]);
            emax = std::max(emax,fabs(eta(i,jc)-const_cast<slice&>(eta0)(i,jc)));
        }
        t += dt;
        if(emax>1.0 || !std::isfinite(emax)) return emax;
    }
    return emax;
}

static double god_x(ddweno_f_nug &w, slice &dq) {return fnpf_godunov_grad(w.dswenox_dq(dq,1.0),w.dswenox_dq(dq,-1.0));}
static double god_y(ddweno_f_nug &w, slice &dq) {return fnpf_godunov_grad(w.dswenoy_dq(dq,1.0),w.dswenoy_dq(dq,-1.0));}

int main()
{
    grid g;
    ddweno_f_nug w(&g.p);
    fnpf_ddweno_f_nug wd(&g.p);
    char buf[512];

    const int ic=NI/2, jc=NJ/2;

    // 1. the rule
    {
        const bool ok = fnpf_godunov_grad(1.0,2.0)==1.0 && fnpf_godunov_grad(-2.0,-1.0)==-1.0
                     && fnpf_godunov_grad(-1.0,1.0)==0.0 && fnpf_godunov_grad(1.0,-2.0)==-2.0
                     && fnpf_godunov_grad(2.0,-1.0)==2.0 && fnpf_godunov_grad(0.0,0.0)==0.0;
        check(ok,"Godunov rule: (1,2)->1, (-2,-1)->-1, dip (-1,1)->0, peak (1,-2)->-2, peak (2,-1)->2, (0,0)->0");
    }

    // 2. linear Fifsf
    {
        slice F, dq;
        fill(F,[](double x, double y){return 0.3 - 0.27*x + 0.11*y;});
        w.dsdiffx(F,dq);
        increment::i=ic; increment::j=jc;
        const double fx = god_x(w,dq);
        const double fxwd = wd.dswenox_dq_wd_god(dq,0.0,0,1);
        w.dsdiffy(F,dq);
        const double fy = god_y(w,dq);
        const double fywd = wd.dswenoy_dq_wd_god(dq,0.0,0,1);
        const double err = std::max({fabs(fx+0.27),fabs(fy-0.11),fabs(fxwd+0.27),fabs(fywd-0.11)});
        std::snprintf(buf,sizeof buf,"linear Fifsf: Godunov Fx, Fy and wet-dry Fx, Fy exact (max error %.1e)",err);
        check(err<1.0e-12,buf);
    }

    // 3. monotone Fifsf (slope 1 + wave 40 cells/L, amplitude of the wave slope 0.63): old = new bit for bit
    {
        slice F, dq;
        fill(F,[](double x, double){return 1.0*x + 0.05*sin(2.0*M_PI*x/(40.0*H));});
        w.dsdiffx(F,dq);
        double dmax=0.0, dwd=0.0;
        for(int i=0;i<NI;++i)
        {
            increment::i=i; increment::j=jc;
            const double uvel = (F(i+1,jc)-F(i-1,jc))/(2.0*H);
            const double gx = god_x(w,dq);
            dmax = std::max(dmax,fabs(w.dswenox_dq(dq,uvel)-gx));
            dwd  = std::max(dwd,fabs(wd.dswenox_dq_wd_god(dq,uvel,0,1)-gx));
        }
        std::snprintf(buf,sizeof buf,"monotone Fifsf: max |Fx old - new| %.1e, max |wet-dry - new| %.1e",dmax,dwd);
        check(dmax==0.0 && dwd==0.0,buf);
    }

    // 4. smooth wave, 20 cells per wave length (Fifsf has extrema: Fx = 0 at the dips)
    {
        slice F, dq;
        fill(F,[](double x, double){return 0.5*sin(2.0*M_PI*x/(20.0*H));});
        w.dsdiffx(F,dq);
        double eu=0.0, eg=0.0;
        for(int i=0;i<NI;++i)
        {
            increment::i=i; increment::j=jc;
            const double fx = 0.5*2.0*M_PI/(20.0*H)*cos(2.0*M_PI*grid::x(i)/(20.0*H));
            const double uvel = (F(i+1,jc)-F(i-1,jc))/(2.0*H);
            eu = std::max(eu,fabs(w.dswenox_dq(dq,uvel)-fx));
            eg = std::max(eg,fabs(god_x(w,dq)-fx));
        }
        std::snprintf(buf,sizeof buf,"smooth wave (20 cells/L): max error of Fx old %.2e, new %.2e (amplitude of Fx %.1f)",
                      eu,eg,0.5*2.0*M_PI/(20.0*H));
        check(eg<0.05*0.5*2.0*M_PI/(20.0*H),buf);
    }

    // 5. the Windmoor signature at t = 4.3863 s: eta crest 0.09 m over a Fifsf dip of 0.067 m2/s at one node,
    //    a slow background flow 0.05 m/s, Fz = -0.3 m/s (the cell over the pontoon)
    {
        const double u0=0.05, Fz=-0.3, gg=9.81, ae=0.09, af=0.067;
        slice eta, F, dqF, dqE;
        fill(F,[](double x, double){return 0.05*x;});
        eta(ic,jc) = ae;
        F(ic,jc)  -= af;
        w.dsdiffx(F,dqF);
        w.dsdiffx(eta,dqE);
        const disc o = disc_old(w,F,dqF,dqE,ic,jc), n = disc_new(w,F,dqF,dqE,ic,jc);
        const double ko = fnpf_kfsfbc_term(o.Fx,0.0,Fz,o.Ex,0.0,o.Exu,0.0), kn = fnpf_kfsfbc_term(n.Fx,0.0,Fz,n.Ex,0.0,n.Exu,0.0);
        const double dO = fnpf_dfsfbc_term(o.Fx,0.0,Fz,o.Exu,0.0,gg,ae), dn = fnpf_dfsfbc_term(n.Fx,0.0,Fz,n.Exu,0.0,gg,ae);
        std::snprintf(buf,sizeof buf,"crest over dip: Fx old %+.3f, new %+.3f m/s (background %.2f); Ex old %+.2f, new %+.2f",
                      o.Fx,n.Fx,u0,o.Ex,n.Ex);
        check(n.Fx==0.0 && fabs(o.Fx)>1.0,buf);
        std::snprintf(buf,sizeof buf,"  deta/dt old %+.2f m/s (lifts the crest), new %+.2f m/s (Fz alone %+.2f)",ko,kn,Fz);
        check(ko>1.0 && fabs(kn-Fz*(1.0+n.Exu*n.Exu))<1.0e-12,buf);
        std::snprintf(buf,sizeof buf,"  dFi/dt old %+.2f, new %+.2f m2/s2 (-g eta %+.2f): old deepens the dip by -0.5 Fx^2 = %+.2f",
                      dO,dn,-gg*ae,-0.5*o.Fx*o.Fx);
        check(dO < -gg*ae - 1.0 && fabs(dn-(-gg*ae+0.5*Fz*Fz*(1.0+n.Exu*n.Exu))) < 1.0e-12,buf);
    }

    // 6. growth: crest 5 mm over a dip of 8 mm2/s (t = 4.374 s: deta/dt 0.52 m/s), background 0.05 m/s, Fz = 0,
    //    for 0.05 s
    {
        slice eta, F;
        fill(F,[](double x, double){return 0.05*x;});
        eta(ic,jc) = 0.005;
        F(ic,jc)  -= 0.008;
        const double eo = integrate(w,eta,F,false,0.0,9.81,0.05,jc);
        const double en = integrate(w,eta,F,true, 0.0,9.81,0.05,jc);
        std::snprintf(buf,sizeof buf,"growth over 0.05 s from a 5 mm crest over an 8 mm2/s dip: max |eta - eta0| old %.3g m (stop at 1 m), new %.3g m",eo,en);
        check(eo>0.1 && en<0.01,buf);
    }

    std::printf("%d passed, %d failed\n",npass,nfail);
    return nfail==0 ? 0 : 1;
}
