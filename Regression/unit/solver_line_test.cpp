// Unit test: the columns as preconditioner of the implicit diffusion of NHFLOW (src/solver_rows.h: solver_line_setup,
// solver_line_solve; bicgstab_ijk, bicgstab_ijk_2D with startV var 4).
//
//   c++ -std=c++20 -O2 -I ../../src solver_line_test.cpp -o solver_line_test && ./solver_line_test
//
// Covers:
//   - columns of 1 to 40 cells, vertical coefficients 1e-3 to 1e6 times 1/dt: A f = -b exactly (the sign of the Jacobi
//     preconditioner of bicgstab_ijk)
//   - the column that made the diffusion slow in the Hohenlimburg course: diagonal 2370, coupling 2352, pivot 20 (times 1/dt)
//   - a cell left out of the rows cuts the column: the couplings of the ends of a run are not used
//   - rows with 1e20 on the diagonal (wall values of epsilon, omega): after solver_line_scale the diagonal is 1, the
//     solution the same and the residual of the cells between is seen
//   - a pivot of zero or below (sigxx terms larger than the diagonal) starts a new block, the result stays finite
//
// Architect: Hans Bihs

#include "solver_rows.h"

#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

static int fails = 0;
#define CHECK(c, ...) do { if(!(c)) { ++fails; std::printf("FAIL %s:%d: ", __FILE__, __LINE__); std::printf(__VA_ARGS__); std::printf("\n"); } } while(0)

struct matrix { std::vector<double> p,n,s,w,e,t,b; };

// largest residual of A f + b in the runs, relative to the terms of the row
static double residual(const solver_rows &rows, const matrix &M, const std::vector<double> &f, const std::vector<double> &b)
{
    double e=0.0;
    for(const solver_run &r : rows.r)
    for(int c=0; c<r.len; ++c)
    {
        const long q=r.q+c; const int m=r.n+c;
        double s=M.p[m]*f[q], a=std::fabs(s)+std::fabs(b[q]);
        if(c>0)       { s+=M.b[m]*f[q-1]; a+=std::fabs(M.b[m]*f[q-1]); }
        if(c+1<r.len) { s+=M.t[m]*f[q+1]; a+=std::fabs(M.t[m]*f[q+1]); }
        e=std::max(e,std::fabs(s+b[q])/std::max(a,1.0e-300));
    }
    return e;
}

int main()
{
    std::mt19937 g(1);
    std::uniform_real_distribution<double> U(0.0,1.0);

    // ---- columns of all lengths and stiffnesses, three ghost cells between them
    {
        solver_rows rows; matrix M; std::vector<double> rhs;
        long q=3; int n=0;
        for(int len=1; len<=40; ++len)
        for(int e=-3; e<=6; ++e)
        {
            rhs.resize(q+len+3,0.0);
            std::vector<double> face(len+1);
            for(double &x : face) x=std::pow(10.0,e)*(0.2+U(g));
            for(int c=0; c<len; ++c, ++n)
            {
                rows.add(q+c,n);
                const double b=-face[c], t=-face[c+1];
                M.b.push_back(b); M.t.push_back(t); M.p.push_back(1.0 - (c>0?b:0.0) - (c+1<len?t:0.0));
                rhs[q+c]=2.0*U(g)-1.0;
            }
            q+=len+6;
        }
        std::vector<double> f(rhs.size()),d(f),l(f),u(f);
        solver_line_setup(rows,M,d.data(),l.data(),u.data());
        solver_line_solve(rows,f.data(),rhs.data(),d.data(),l.data(),u.data());
        CHECK(rows.r.size()==400, "%zu columns, expected 400", rows.r.size());
        const double e=residual(rows,M,f,rhs);
        CHECK(e<1.0e-13, "columns: residual %g", e);
        std::printf("400 columns, vertical coefficients 1e-3 to 1e6 / dt: residual %.1e\n",e);
    }

    // ---- the thin column: its pivot is below 1 % of the diagonal and has to be kept
    {
        solver_rows rows; matrix M;
        M.p={2354.0,2370.0,18.0}; M.b={0.0,-2352.0,-17.0}; M.t={-2352.0,-17.0,0.0};
        for(int c=0; c<3; ++c) rows.add(4+c,c);
        std::vector<double> b(10,0.0),f(10,0.0),d(f),l(f),u(f);
        b[4]=-10.7; b[5]=-0.1; b[6]=0.3;
        solver_line_setup(rows,M,d.data(),l.data(),u.data());
        solver_line_solve(rows,f.data(),b.data(),d.data(),l.data(),u.data());
        CHECK(l[5]==-2352.0, "the coupling of the thin column was cut");
        CHECK(residual(rows,M,f,b)<1.0e-13, "thin column: residual %g", residual(rows,M,f,b));
    }

    // ---- a cell left out: two runs, their ends do not take the couplings to it
    {
        solver_rows rows; matrix M;
        M.p.assign(7,3.0); M.b.assign(7,-1.0); M.t.assign(7,-1.0);
        for(int c=0; c<7; ++c) if(c!=3) rows.add(2+c,c);
        CHECK(rows.r.size()==2, "%zu runs, expected 2", rows.r.size());
        std::vector<double> b(12,1.0),f(12,0.0),d(f),l(f),u(f);
        f[5]=1.0e30;
        solver_line_setup(rows,M,d.data(),l.data(),u.data());
        solver_line_solve(rows,f.data(),b.data(),d.data(),l.data(),u.data());
        CHECK(residual(rows,M,f,b)<1.0e-14, "cut column: residual %g", residual(rows,M,f,b));
        CHECK(f[5]==1.0e30, "the cell left out was written");
    }

    // ---- the wall value set with 1e20, the cells above it
    {
        solver_rows rows; matrix M;
        const int N=6;
        M.p.assign(N,5.0); M.b.assign(N,-2.0); M.t.assign(N,-2.0);
        for(std::vector<double> *v : {&M.n,&M.s,&M.w,&M.e}) v->assign(N,-0.1);
        M.p[0]+=1.0e20;
        for(int c=0; c<N; ++c) rows.add(1+c,c);
        std::vector<double> b(N+2,1.0),f(N+2,0.0),d(f),l(f),u(f),g(f);
        b[1]+=3.0e20;
        solver_line_setup(rows,M,d.data(),l.data(),u.data());
        solver_line_solve(rows,f.data(),b.data(),d.data(),l.data(),u.data());
        solver_line_scale(rows,M,b.data(),true);
        solver_line_setup(rows,M,d.data(),l.data(),u.data());
        solver_line_solve(rows,g.data(),b.data(),d.data(),l.data(),u.data());
        for(int c=0; c<N; ++c)
        {
            CHECK(M.p[c]==1.0, "diagonal %g after the scaling", M.p[c]);
            CHECK(std::fabs(g[1+c]-f[1+c])<1.0e-14*std::fabs(f[1+c]), "scaled %.16g, unscaled %.16g", g[1+c], f[1+c]);
            CHECK(std::fabs(b[1+c])<10.0, "right-hand side %g after the scaling", b[1+c]);
        }
        CHECK(std::fabs(g[1]+3.0)<1.0e-14, "wall value %g, expected -3", g[1]);
        CHECK(std::fabs(M.w[2]+0.02)<1.0e-16 && std::fabs(M.n[2]+0.02)<1.0e-16, "horizontal couplings not scaled");
    }

    // ---- pivots of zero and below
    {
        solver_rows rows; matrix M;
        M.p={1.0,1.0,1.0,2.0}; M.b={0.0,-1.0,-3.0,-1.0}; M.t={-1.0,-1.0,-1.0,0.0};
        for(int c=0; c<4; ++c) rows.add(1+c,c);
        std::vector<double> b(8,1.0),f(8,0.0),d(f),l(f),u(f);
        solver_line_setup(rows,M,d.data(),l.data(),u.data());
        solver_line_solve(rows,f.data(),b.data(),d.data(),l.data(),u.data());
        for(int c=0; c<4; ++c) CHECK(std::isfinite(f[1+c]) && std::fabs(f[1+c])<1.0e3 && d[1+c]<0.0, "pivot <= 0: f %g di %g", f[1+c], d[1+c]);
    }

    std::printf(fails ? "%d checks failed\n" : "all checks passed\n",fails);
    return fails ? 1 : 0;
}
