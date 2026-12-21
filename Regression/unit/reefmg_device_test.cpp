// Standalone test of the REEFMG device path (N 16): the V-cycle kernels of
// src/reefmg_device_kernels.h on the reference device (N 16 3, any machine)
// and on the Apple Silicon GPU (N 16 1, on macOS), and the Krylov solve on
// the device (N 16 4, Metal N 16 2),
// against the CPU V-cycle of reefmg_core.
// Architect: Hans Bihs
//
// No MPI library needed: mpi_serial/mpi.h stands in for one rank (and its
// periodic self-exchange).
//
// Build (any machine; on macOS the Metal GPU is tested as well):
//   c++ -O2 -std=c++20 -Impi_serial -I../../src reefmg_device_test.cpp ../../src/reefmg_core.cpp
//       ../../src/reefmg_device.cpp ../../src/reefmg_device_metal.cpp -o reefmg_device_test
// Run:
//   ./reefmg_device_test                 checks (exit code 1 on a failure)
//   ./reefmg_device_test bench NX NY NZ  timing of the solvers on one problem
//   ./reefmg_device_test bench NX NY NZ mf   the N 27 / N 28 section only
//
// Test problem: the 7-point Poisson operator of a sigma-like grid, stretched
// in x and z, Neumann at the sides and the bottom, Dirichlet at the top (the
// free surface), a block of dry columns and a bottom step of inactive cells
// (identity rows), right-hand side a smooth field plus noise.  Variants: a
// single layer (nz = 1, the depth-averaged solvers), periodic in x (halo
// exchange with oneself, which makes the device synchronise before every
// half-sweep), fp64 storage, a truncated hierarchy.
//
// Checks:
//   1. one V-cycle from u = 0 on the device = the CPU red-black V-cycle (N 12 2)
//      to single-precision round-off (the CPU sums in double)
//   2. BiCGStab (N 10 1 default mode) to 1e-10: the device needs at most one
//      iteration more than the CPU red-black cycle, and its solution equals
//      the CPU fp64 lexicographic solution to 1e-8
//   3. V-cycles alone (mode 0) and with fallback (mode 2) converge on the device
//   4. the Krylov solve on the device (N 16 4): GCR to 1e-10 in at most 4
//      iterations, the solution = the CPU fp64 solution to 1e-8, solve modes 0
//      and 1 the same (Metal N 16 2: the same iterations +-1)
//   5. Metal (if built): one V-cycle = the reference device to 1e-5, the
//      same BiCGStab iterations (+-1)
//   6. the key (reefmg_core::device_key): N 16 1, the default, is the Metal
//      GPU only on an Apple Silicon Mac from the size limit of the default;
//      N 16 5 creates the Metal device whatever the size
//   7. N 27, level 0 without its stored rows (rmg_smooth_mf): an FNPF-like
//      operator built from per-column data (matrix_diag::fnpf_columns), with
//      side, dry-block and bed rows that are not regular; one V-cycle with the
//      columns = without them to 1e-5, the same BiCGStab and device-Krylov
//      iterations (+-1), the solutions to 1e-8; Metal = the reference device
//   9. the tiled smoothing (REEFMG_DEVICE_TILE) and the skipped first half-sweep of the second V-cycle
//      (REEFMG_DEVICE_SKIP): on the reference device the same iterations and the same solution to the last
//      bit as without them (stored rows in half and single precision, odd extents, the columns of N 27, N 28);
//      Metal the same iterations (+-1), the solution to 1e-8 of its largest value
//   8. N 28, the outer BiCGStab on the device in double-float: with the stored
//      rows and with the columns of check 7, the iterations of the CPU outer
//      iteration (+-1), the true residual |b - A x| / |b| (in double, from the
//      rows) within twice the tolerance, the solution = CPU fp64 to 1e-8; from
//      the solution as start value: no iteration, x unchanged to 1e-13;
//      Metal the same

#include "reefmg_core.h"
#include "reefmg_device.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "reefmg_test_problem.h"

// ------------------------------------------------------------------ one run
struct config
{
    int device=0;        // N 16
    int ordering=0;      // N 12 2 -> 1
    int bits=32;         // N 14
    int mode=1;          // solve mode
    int maxiter=200;
    double tol=1.0e-10;
    int levels=0;        // >0: set_active_levels
    int dcycles=0;       // N 17
    int dsweeps=0;       // N 19
    int dprec=0;         // N 21: 0/16 half-precision smoother coefficients, 32 single
    long tail=-2;        // REEFMG_DEVICE_TAIL: -2 not set (the default), -1 no tail, else columns
    int hostcycles=0;    // >0: instead of a solve, that many vcycle(0) calls from u = 0, as the
                         // REEFAMR level-0 multigrids and reefmg2D drive it
    const struct mfdata *mf=nullptr;   // N 27: the columns of level 0 (check 7)
    bool outer=false;                  // N 28: the outer iteration on the device (check 8)
    const std::vector<double> *u0=nullptr;   // start value (default 0)
    bool direct=false;                 // N 28: u, f by fine_vectors, the solution by fine_solution
    int tile=-2;                       // REEFMG_DEVICE_TILE (-2: not set); 1 with REEFMG_DEVICE_TILE_MIN=64 (check 9)
    int skip=-2;                       // REEFMG_DEVICE_SKIP (-2: not set)
};

// N 27: per-column data of level 0, the layout of matrix_diag::fnpf_columns
struct mfdata
{
    std::vector<double> col, lay;   // RMG_MCN per column (i*ny + j), 4 nz
    std::vector<char> reg;
};

struct result
{
    std::vector<double> u;
    int it=0;
    double relres=0.0, seconds=0.0;
    double pcseconds=0.0;    // in the preconditioner
    long pccalls=0;
    std::string timing, profile;
    bool on_device=false;
    bool outer=false;        // N 28 in use
    bool direct=false;       // N 28 with fine_vectors / fine_solution
    std::string status;
};

static result run(const problem &pr,const config &c,int repeat=1)
{
    result res;
    test_op op;
    op.pr=&pr;

    reefmg_core mg;
    mg.set_precision(c.bits);
    mg.set_ordering(c.ordering);
    mg.set_fine_operator(&op);
    mg.set_device(c.device);
    mg.set_device_cycle(c.dcycles,c.dsweeps);
    mg.set_device_precision(c.dprec);
    if(c.mf) mg.set_device_columns(true);
    mg.set_device_outer(c.outer);
    if(c.tail==-2) unsetenv("REEFMG_DEVICE_TAIL");
    else setenv("REEFMG_DEVICE_TAIL",std::to_string(c.tail).c_str(),1);
    if(c.tile==-2){unsetenv("REEFMG_DEVICE_TILE"); unsetenv("REEFMG_DEVICE_TILE_MIN");}
    else
    {
        setenv("REEFMG_DEVICE_TILE",std::to_string(c.tile).c_str(),1);
        setenv("REEFMG_DEVICE_TILE_MIN","64",1);
    }
    if(c.skip==-2) unsetenv("REEFMG_DEVICE_SKIP");
    else setenv("REEFMG_DEVICE_SKIP",std::to_string(c.skip).c_str(),1);

    if(!mg.setup(MPI_COMM_SELF,pr.nx,pr.ny,pr.nz,pr.nx,pr.ny,0,pr.dxn.data(),pr.dyn.data(),pr.perx? 1 : 0,0))
    {
        std::printf("setup failed: %s\n",mg.err());
        std::exit(2);
    }
    if(c.levels>0) mg.set_active_levels(c.levels);
    res.on_device=mg.on_device();
    res.status=mg.device_status();

    sc_level &L=mg.fine();
    const long Nc=L.size();
    for(long q=0;q<Nc;++q)
    {
        if(c.bits==32)
        {
            L.pf[q]=(float)pr.P[q]; L.nf[q]=(float)pr.N[q]; L.sf[q]=(float)pr.S[q]; L.wf[q]=(float)pr.W[q];
            L.ef[q]=(float)pr.E[q]; L.tf[q]=(float)pr.T[q]; L.bf[q]=(float)pr.B[q];
        }
        else
        {
            L.p[q]=pr.P[q]; L.n[q]=pr.N[q]; L.s[q]=pr.S[q]; L.w[q]=pr.W[q];
            L.e[q]=pr.E[q]; L.t[q]=pr.T[q]; L.b[q]=pr.B[q];
        }
        L.act[q]=pr.act[q];
    }

    if(c.mf) mg.set_fine_columns(c.mf->col.data(),c.mf->reg.data(),c.mf->lay.data());
    mg.coarsen();

    double best=1.0e30;
    std::vector<double> dout;
    for(int r=0;r<repeat;++r)
    {
        //  direct: L.u, f stay as garbage (NaN): the device must not read them
        if(c.direct && mg.device_solve_ready())
        {
            dout.assign(Nc,0.0);
            op.u0=c.u0;
            op.out=&dout;
            for(long q=0;q<Nc;++q){L.f[q]=std::nan(""); L.u[q]=std::nan("");}
            mg.set_device_direct(true);
        }
        else
        for(long q=0;q<Nc;++q){L.f[q]=pr.F[q]; L.u[q]=c.u0? (*c.u0)[q] : 0.0;}
        mg.reset_timers();
        const auto t0=std::chrono::steady_clock::now();
        if(c.hostcycles>0)
        for(int n=0;n<c.hostcycles;++n) mg.vcycle(0,1,1);
        else
        res.it=mg.solve_auto(c.tol,c.maxiter,res.relres,1,1,c.mode);
        const auto t1=std::chrono::steady_clock::now();
        const double t=std::chrono::duration<double>(t1-t0).count();
        if(t<best)
        {
            best=t;
            res.pcseconds=mg.precondition_time();
            res.pccalls=mg.precondition_calls();
            res.timing=mg.device_timing();
        }
        res.outer=mg.device_outer();
    }
    res.seconds=best;
    res.profile=mg.device_profile();
    res.u=dout.empty()? L.u : dout;
    res.direct=!dout.empty();
    return res;
}

static double maxdiff(const problem &pr,const std::vector<double> &a,const std::vector<double> &b,double *scale=0)
{
    double d=0.0, m=0.0;
    for(int i=0;i<pr.nx;++i)
    for(int j=0;j<pr.ny;++j)
    for(int k=0;k<pr.nz;++k)
    {
        const long q=pr.idx(i,j,k);
        d=std::max(d,std::fabs(a[q]-b[q]));
        m=std::max(m,std::fabs(a[q]));
    }
    if(scale) *scale=m;
    return m>0.0? d/m : d;
}

// ------------------------------------------------------------------ checks
static void suite(const char *name,const problem &pr,int bits,int levels,bool metal)
{
    std::printf("\n%s: %d x %d x %d%s, fp%d%s\n",name,pr.nx,pr.ny,pr.nz,pr.perx? ", periodic x" : "",bits,
                levels>0? ", truncated hierarchy" : "");

    config ref;  ref.bits=64;                         // CPU fp64 lexicographic, the reference solution
    config zeb;  zeb.bits=bits; zeb.ordering=1;       // CPU red-black, the algorithm the device runs
    config dev;  dev.bits=bits; dev.device=3;         // reference device
    ref.levels=zeb.levels=dev.levels=levels;

    // 1. one V-cycle (mode 0, one iteration: defect correction from u = 0)
    {
        config z1=zeb, d1=dev; z1.mode=d1.mode=0; z1.maxiter=d1.maxiter=1; z1.tol=d1.tol=0.0;
        d1.dcycles=1; d1.dsweeps=1;    // the CPU's cycle
        config d32=d1; d32.dprec=32;   // single-precision smoother: the CPU's arithmetic
        const result rz=run(pr,z1), rd=run(pr,d32), rh=run(pr,d1);
        check(rd.on_device,"reference device in use ("+rd.status+")");
        const double e=maxdiff(pr,rz.u,rd.u);
        check(e<2.0e-5,fmt("one V-cycle, N 21 32: device = CPU red-black to %.1e (max relative difference)",e));
        const double eh=maxdiff(pr,rd.u,rh.u);
        check(eh<5.0e-3,fmt("one V-cycle, half-precision smoother coefficients (N 21 16) = single to %.1e",eh));

        // the tail (small coarse levels in one unit of work): the same code, so bitwise the same
        for(long t: {-1L,0L,1000000000L})
        {
            config dt=d1; dt.tail=t;
            const result r=run(pr,dt);
            const double et=maxdiff(pr,rh.u,r.u);
            check(et==0.0,fmt("one V-cycle with REEFMG_DEVICE_TAIL=%.0f = the default tail, difference %.1e",t,et));
        }

        if(metal)
        {
            config m32=d32, m16=d1; m32.device=m16.device=1;
            const result rm=run(pr,m32), rmh=run(pr,m16);
            check(rm.on_device,"Metal device in use ("+rm.status+")");
            const double em=maxdiff(pr,rd.u,rm.u);
            check(em<1.0e-5,fmt("one V-cycle, N 21 32: Metal = reference device to %.1e",em));
            const double emh=maxdiff(pr,rh.u,rmh.u);
            check(emh<2.0e-3,fmt("one V-cycle, N 21 16: Metal = reference device to %.1e",emh));
            for(long t: {-1L,1000000000L})
            {
                config mt=m16; mt.tail=t;
                const result r=run(pr,mt);
                const double et=maxdiff(pr,rmh.u,r.u);
                check(et<1.0e-5,fmt("one V-cycle, Metal, REEFMG_DEVICE_TAIL=%.0f = the default tail to %.1e",t,et));
            }
        }
    }

    // the cycle driven by the host (REEFAMR level 0: f set, u = 0, vcycle(0)): on the device a
    // defect-correction step u += V(f - A u), so one call = one V-cycle of the solver, two = two
    // stationary iterations (the second residual with the stored instead of the exact operator)
    {
        config h1=dev, h2=dev, s1=dev, s2=dev;
        h1.hostcycles=1; h2.hostcycles=2;
        s1.mode=s2.mode=0; s1.tol=s2.tol=0.0; s1.maxiter=1; s2.maxiter=2;
        const result a1=run(pr,h1), b1=run(pr,s1), a2=run(pr,h2), b2=run(pr,s2);
        const double e1=maxdiff(pr,b1.u,a1.u), e2=maxdiff(pr,b2.u,a2.u);
        check(a1.on_device && e1<1.0e-12,fmt("host-driven vcycle(0) on the device = one V-cycle of the solver to %.1e",e1));
        check(e2<1.0e-5,fmt("two host-driven vcycle(0) = two stationary device iterations to %.1e",e2));
        if(metal)
        {
            config m1=h1; m1.device=1;
            const result rm=run(pr,m1);
            const double em=maxdiff(pr,a1.u,rm.u);
            check(rm.on_device && em<2.0e-3,fmt("host-driven vcycle(0): Metal = reference device to %.1e",em));
        }
    }

    // 2. BiCGStab to 1e-10
    const result r0=run(pr,ref), rz=run(pr,zeb), rd=run(pr,dev);
    check(r0.relres<=1.0e-10 && rz.relres<=1.0e-10 && rd.relres<=1.0e-10,
          fmt("BiCGStab converged: CPU fp64 %.1e, CPU red-black %.1e, device %.1e",r0.relres,rz.relres,rd.relres));
    check(rd.it<=rz.it+1,fmt("BiCGStab iterations: device %g, CPU red-black %g (CPU lexicographic fp64 %g)",
                             rd.it,rz.it,r0.it));
    const double es=maxdiff(pr,r0.u,rd.u);
    check(es<1.0e-8,fmt("device solution = CPU fp64 solution to %.1e",es));
    {
        config d32=dev; d32.dprec=32;
        const result r32=run(pr,d32);
        check(r32.relres<=1.0e-10 && std::abs(r32.it-rd.it)<=1,
              fmt("BiCGStab iterations: half-precision smoother coefficients %g, single (N 21 32) %g",rd.it,r32.it));
    }

    if(metal)
    {
        config m=dev; m.device=1;
        const result rm=run(pr,m);
        check(rm.relres<=1.0e-10 && std::abs(rm.it-rd.it)<=1,
              fmt("Metal BiCGStab: %g iterations (reference device %g), relres %.1e",rm.it,rd.it,rm.relres));
        const double em=maxdiff(pr,r0.u,rm.u);
        check(em<1.0e-8,fmt("Metal solution = CPU fp64 solution to %.1e",em));
    }

    // the default 2 V-cycles with 2 sweeps against 1 x 1 (N 17 1, N 19 1): no more iterations
    {
        config d1=dev; d1.dcycles=1; d1.dsweeps=1;
        const result r1=run(pr,d1);
        const double e1=maxdiff(pr,r0.u,r1.u);
        check(r1.relres<=1.0e-10 && rd.it<=r1.it && e1<1.0e-8,
              fmt("default 2 V-cycles x 2 sweeps: %g iterations, N 17 1 / N 19 1: %g, = CPU solution to %.1e",rd.it,r1.it,e1));
    }

    // 3. stationary V-cycles (defect correction) and the fallback mode
    {
        config d0=dev, d2=dev; d0.mode=0; d2.mode=2; d0.tol=d2.tol=1.0e-8; d0.maxiter=d2.maxiter=400;
        const result a=run(pr,d0), b=run(pr,d2);
        check(a.relres<=1.0e-8,fmt("device V-cycles (mode 0): %g cycles to %.1e",a.it,a.relres));
        check(b.relres<=1.0e-8,fmt("device V-cycles with fallback (mode 2): %g iterations to %.1e",b.it,b.relres));
    }

    // 4. the Krylov solve on the device (N 16 4, Metal N 16 2): GCR in double on the host around
    //    BiCGStab in single precision on the device, which gains about 1e-4 per GCR iteration
    {
        config dk=dev; dk.device=4;
        const result rk=run(pr,dk);
        check(rk.on_device && rk.relres<=1.0e-10,
              fmt("Krylov solve on the device (N 16 4): GCR %g iterations to %.1e",rk.it,rk.relres));
        std::printf("        %s\n",rk.timing.c_str());
        const double ek=maxdiff(pr,r0.u,rk.u);
        check(ek<1.0e-8,fmt("N 16 4 solution = CPU fp64 solution to %.1e",ek));
        check(rk.it<=4,fmt("N 16 4: %g GCR iterations to 1e-10 (at most 4)",rk.it));

        // solve mode 0 takes the same path
        config dk0=dk; dk0.mode=0;
        const result rk0=run(pr,dk0);
        const double e0=maxdiff(pr,rk.u,rk0.u);
        check(rk0.it==rk.it && e0==0.0,fmt("N 16 4, solve mode 0 = mode 1: %g iterations, difference %.1e",rk0.it,e0));

        if(metal)
        {
            config mk=dk; mk.device=2;
            const result rm=run(pr,mk);
            check(rm.on_device && rm.relres<=1.0e-10 && std::abs(rm.it-rk.it)<=1,
                  fmt("Metal Krylov solve (N 16 2): GCR %g iterations (reference device %g), relres %.1e",rm.it,rk.it,rm.relres));
            std::printf("        %s\n",rm.timing.c_str());
            const double em=maxdiff(pr,r0.u,rm.u);
            check(em<1.0e-8,fmt("N 16 2 solution = CPU fp64 solution to %.1e",em));
        }
    }
}

static problem make_problem_mf(int nx,int ny,int nz,mfdata &md);

static void bench(int nx,int ny,int nz,bool mfonly)
{
    const problem pr=make_problem(nx,ny,nz,false,true);
    std::printf("benchmark %d x %d x %d = %.2f M cells, BiCGStab to 1e-8, best of 3\n",nx,ny,nz,1.0e-6*nx*ny*nz);

    struct row {const char *name; config c;};
    std::vector<row> rows;
    {config c; c.tol=1e-8; rows.push_back({"CPU fp32 lexicographic (default)",c});}
    {config c; c.tol=1e-8; c.ordering=1; rows.push_back({"CPU fp32 red-black (N 12 2)",c});}
#if REEF3D_METAL
    {config c; c.tol=1e-8; c.device=1; rows.push_back({"Metal GPU (N 16 1, 2 x 2 sweeps)",c});}
    {config c; c.tol=1e-8; c.device=1; c.dprec=32; rows.push_back({"Metal, single-precision smoother",c});}
    {config c; c.tol=1e-8; c.device=1; c.tail=-1; rows.push_back({"Metal, no tail",c});}
    {config c; c.tol=1e-8; c.device=1; c.tail=0; rows.push_back({"Metal, tail = coarsest level",c});}
    {config c; c.tol=1e-8; c.device=1; c.tail=512; rows.push_back({"Metal, tail 512 columns",c});}
    {config c; c.tol=1e-8; c.device=1; c.tail=8192; rows.push_back({"Metal, tail 8192 columns",c});}
    {config c; c.tol=1e-8; c.device=1; c.dcycles=1; c.dsweeps=1; rows.push_back({"Metal, 1 V-cycle, 1 sweep",c});}
    {config c; c.tol=1e-8; c.device=2; rows.push_back({"Metal, Krylov solve (N 16 2)",c});}
    {config c; c.tol=1e-8; c.device=2; c.dcycles=2; rows.push_back({"Metal, Krylov, 2 V-cycles",c});}
#endif
    if(nx*ny*nz<=4000000)
    {config c; c.tol=1e-8; c.device=3; rows.push_back({"reference device (N 16 3)",c});}
    if(nx*ny*nz<=4000000)
    {config c; c.tol=1e-8; c.device=4; rows.push_back({"reference device, Krylov (N 16 4)",c});}

    if(mfonly) rows.clear();
    for(size_t r=0;r<rows.size();++r)
    {
        const result res=run(pr,rows[r].c,3);
        std::printf("  %-34s %3d it  %9.4f s  %8.3f ms/it  %7.3f ms/V-cycle (%2.0f %% of the solve)  relres %.1e%s\n",
                    rows[r].name,res.it,res.seconds,1.0e3*res.seconds/std::max(res.it,1),
                    1.0e3*res.pcseconds/std::max(res.pccalls,1L),100.0*res.pcseconds/std::max(res.seconds,1e-30),res.relres,
                    (rows[r].c.device>0 && !res.on_device)? "  (not on the device!)" : "");
        if(rows[r].c.device>0)
        {
            std::printf("  %-34s %s\n","",res.status.c_str());
            std::printf("  %-34s %s\n","",res.timing.c_str());
            if(!res.profile.empty()) std::printf("%s",res.profile.c_str());
        }
    }

    //  N 27: the FNPF-like operator from per-column data, level 0 with and without its stored rows
    {
        mfdata md;
        const problem p2=make_problem_mf(nx,ny,nz,md);
        long nr=0; for(char r : md.reg) nr+=r;
        std::printf("benchmark N 27 %d x %d x %d, %.1f %% of the columns regular, BiCGStab to 1e-8, best of 3\n",
                    nx,ny,nz,100.0*nr/std::max<size_t>(md.reg.size(),1));
        std::vector<row> r2;
#if REEF3D_METAL
        {config c; c.tol=1e-8; c.device=1; r2.push_back({"Metal (N 16 1), stored rows",c});}
        {config c; c.tol=1e-8; c.device=1; c.mf=&md; r2.push_back({"Metal (N 16 1), columns (N 27)",c});}
        {config c; c.tol=1e-8; c.device=2; r2.push_back({"Metal Krylov (N 16 2), stored rows",c});}
        {config c; c.tol=1e-8; c.device=2; c.mf=&md; r2.push_back({"Metal Krylov, columns (N 27)",c});}
        {config c; c.tol=1e-8; c.device=1; c.mf=&md; c.outer=true; r2.push_back({"Metal, columns, outer on the GPU (N 28)",c});}
        {config c; c.tol=1e-8; c.device=1; c.outer=true; r2.push_back({"Metal, stored rows, outer on the GPU",c});}
#endif
        if(nx*ny*nz<=4000000)
        {
            {config c; c.tol=1e-8; c.device=3; r2.push_back({"reference device, stored rows",c});}
            {config c; c.tol=1e-8; c.device=3; c.mf=&md; r2.push_back({"reference device, columns (N 27)",c});}
            {config c; c.tol=1e-8; c.device=3; c.mf=&md; c.outer=true; r2.push_back({"reference device, columns, N 28",c});}
        }
        for(size_t r=0;r<r2.size();++r)
        {
            const result res=run(p2,r2[r].c,3);
            std::printf("  %-34s %3d it  %9.4f s  %8.3f ms/it  %7.3f ms/V-cycle (%2.0f %% of the solve)  relres %.1e%s\n",
                        r2[r].name,res.it,res.seconds,1.0e3*res.seconds/std::max(res.it,1),
                        1.0e3*res.pcseconds/std::max(res.pccalls,1L),100.0*res.pcseconds/std::max(res.seconds,1e-30),res.relres,
                        !res.on_device? "  (not on the device!)" : "");
            std::printf("  %-34s %s\n","",res.timing.c_str());
            if(!res.profile.empty()) std::printf("%s",res.profile.c_str());
        }
    }
}


// ------------------------------------------------- 7. N 27 (FNPF columns)
// An FNPF-like operator from per-column data: the rows k >= 1 of a regular
// column by the formula of matrix_diag::fnpf_columns, the bed row k = 0 its own;
// the side columns get Neumann (the outer coupling on the diagonal), a block
// of dry columns identity rows and its wet neighbours Neumann towards it: all
// those are not regular and keep their stored rows only.
static problem make_problem_mf(int nx,int ny,int nz,mfdata &md)
{
    problem pr=make_problem(nx,ny,nz,false,false);
    rng_state=777u;
    const long N=pr.size();
    for(auto *v : {&pr.P,&pr.N,&pr.S,&pr.W,&pr.E,&pr.T,&pr.B}) v->assign(N,0.0);
    pr.act.assign(N,0);

    //  sigma layers, as REEF3D's ZN, DZN, DZP
    std::vector<double> zn(nz+3);
    for(int k=1;k<nz+3;++k) zn[k]=std::pow((k-0.5)/nz,1.3);
    zn[0]=-zn[1];                                                       // the ghost below the bed
    auto DZN=[&](int K){return zn[K+1]-zn[K-1];};
    auto DZP=[&](int K){return zn[K+1]-zn[K];};
    md.lay.assign(4*(size_t)nz,0.0);
    for(int k=0;k<nz;++k)
    {
        const int K=k+1;
        md.lay[k]=zn[K];
        md.lay[nz+k]=1.0/(DZP(K-1)*DZN(K));
        md.lay[2*nz+k]=1.0/(DZP(K-1)*DZN(K-1));
        md.lay[3*nz+k]=1.0/(DZN(K)+DZN(K-1));
    }
    md.col.assign((size_t)nx*ny*RMG_MCN,0.0);
    md.reg.assign((size_t)nx*ny,0);

    auto dry=[&](int i,int j){return i>=nx/3 && i<nx/3+4 && j>=ny/2 && j<ny/2+5;};
    for(int i=0;i<nx;++i)
    for(int j=0;j<ny;++j)
    {
        const long ic=(long)i*ny+j;
        double *cc=&md.col[ic*RMG_MCN];
        if(dry(i,j))
        {
            for(int k=0;k<nz;++k) pr.P[pr.idx(i,j,k)]=1.0;
            continue;
        }
        const double dxp=pr.dxn[i+1]*(pr.dxn[i+1]+pr.dxn[i+2])*0.5, dxm=pr.dxn[i+1]*(pr.dxn[i+1]+pr.dxn[i])*0.5;
        const double dyp=0.9, dym=1.1;
        double mn=-1.0/dxp, ms=-1.0/dxm, mw=-1.0/dyp, me=-1.0/dym;
        const double hxy=-(mn+ms+mw+me);
        const double W=20.0+2.0*rnd(), bxW=0.02*rnd()/W, exW=0.08*rnd()/W, byW=0.02*rnd()/W, eyW=0.08*rnd()/W;
        const double ux=bxW+exW, uy=byW+eyW, sz=1.0/W;
        const double g=bxW*bxW+byW*byW+sz*sz, d=-2.0*(bxW*ux+byW*uy), e=ux*ux+uy*uy;
        const double a=2e-4*rnd(), b=2e-4*rnd();

        //  Neumann at the sides and towards the dry block: not regular
        const bool nN=(i==nx-1 || dry(i+1,j)), nS=(i==0 || dry(i-1,j)), nW=(j==ny-1 || dry(i,j+1)), nE=(j==0 || dry(i,j-1));
        const bool reg=!(nN || nS || nW || nE);

        for(int k=0;k<nz;++k)
        {
            const long q=pr.idx(i,j,k);
            pr.act[q]=1;
            const double s=md.lay[k], s2=g+s*(d+s*e), sxx=a+s*b;
            const double t1=s2*md.lay[nz+k], t2=s2*md.lay[2*nz+k], t3=sxx*md.lay[3*nz+k];
            double p=hxy+t1+t2, n=mn, so=ms, w=mw, ea=me, t=(k<nz-1)? -(t1+t3) : 0.0, bb=-(t2-t3);
            if(k==0){p=hxy+0.5*t1+t1; t=-(t1+t3); bb=0.0;}                 // the bed row
            if(nN){p+=n; n=0.0;} if(nS){p+=so; so=0.0;} if(nW){p+=w; w=0.0;} if(nE){p+=ea; ea=0.0;}
            pr.P[q]=p; pr.N[q]=n; pr.S[q]=so; pr.W[q]=w; pr.E[q]=ea; pr.T[q]=t; pr.B[q]=bb;
            if(k==0){cc[10]=p; cc[11]=n; cc[12]=so; cc[13]=w; cc[14]=ea; cc[15]=t;}
        }
        md.reg[ic]=reg? 1 : 0;
        cc[0]=mn; cc[1]=ms; cc[2]=mw; cc[3]=me; cc[4]=hxy;
        cc[5]=g; cc[6]=d; cc[7]=e; cc[8]=a; cc[9]=b;
    }
    //  the Dirichlet free surface above the top row: a right-hand side
    for(long q=0;q<N;++q) if(!pr.act[q]) pr.F[q]=0.0;
    return pr;
}

static void suite_mf(bool metal)
{
    mfdata md;
    const problem pr=make_problem_mf(48,40,12,md);
    long nr=0; for(char r : md.reg) nr+=r;
    std::printf("\nN 27, level 0 from per-column data: %d x %d x %d, %ld of %ld columns regular\n",
                pr.nx,pr.ny,pr.nz,nr,(long)md.reg.size());

    config dev; dev.device=3;
    config dmf=dev; dmf.mf=&md;

    // one V-cycle (one iteration of mode 0), the single-precision smoother of the stored rows
    {
        config d1=dev; d1.mode=0; d1.maxiter=1; d1.tol=0.0; d1.dcycles=1; d1.dsweeps=1; d1.dprec=32;
        config m1=d1; m1.mf=&md;
        const result rd=run(pr,d1), rm=run(pr,m1);
        check(rm.on_device,"reference device with the columns in use ("+rm.status+")");
        const double e=maxdiff(pr,rd.u,rm.u);
        check(e<1.0e-5,fmt("one V-cycle with the columns = with the stored rows to %.1e",e));
        if(metal)
        {
            config g1=m1; g1.device=1;
            const result rg=run(pr,g1);
            const double eg=maxdiff(pr,rm.u,rg.u);
            check(rg.on_device && eg<1.0e-5,fmt("Metal, one V-cycle with the columns = the reference device to %.1e",eg));
        }
    }
    // BiCGStab and the device Krylov solve, against the stored rows and the CPU fp64 solution
    {
        config ref; ref.bits=64;
        const result r0=run(pr,ref), rd=run(pr,dev), rm=run(pr,dmf);
        check(std::abs(rm.it-rd.it)<=1,fmt("BiCGStab with the columns: %g iterations (stored rows %g)",rm.it,rd.it));
        const double e=maxdiff(pr,r0.u,rm.u);
        check(e<1.0e-8,fmt("BiCGStab with the columns: solution = CPU fp64 to %.1e",e));

        config dk=dev; dk.device=4; config mk=dk; mk.mf=&md;
        const result rk=run(pr,dk), rkm=run(pr,mk);
        check(std::abs(rkm.it-rk.it)<=1,fmt("device Krylov (N 16 4) with the columns: GCR %g iterations (stored rows %g)",rkm.it,rk.it));
        const double ek=maxdiff(pr,r0.u,rkm.u);
        check(ek<1.0e-8,fmt("device Krylov with the columns: solution = CPU fp64 to %.1e",ek));
        if(metal)
        {
            config g=dmf; g.device=1; config gk=dmf; gk.device=2;
            const result rg=run(pr,g), rgk=run(pr,gk);
            check(std::abs(rg.it-rm.it)<=1 && maxdiff(pr,r0.u,rg.u)<1.0e-8,
                  fmt("Metal with the columns: BiCGStab %g iterations, solution = CPU fp64",rg.it));
            check(std::abs(rgk.it-rkm.it)<=1 && maxdiff(pr,r0.u,rgk.u)<1.0e-8,
                  fmt("Metal Krylov (N 16 2) with the columns: GCR %g iterations, solution = CPU fp64",rgk.it));
        }
    }
}

// ------------------------------------- 9. the tiled smoothing and the skipped half-sweep
// The same arithmetic per column as the half-sweeps one launch each: on the reference device (built without
// contraction into fused multiply-adds) the same iterations and the same solution to the last bit; Metal the
// same iterations (+-1) and the solution to 1e-9 of its largest value
static void suite_tile_one(const char *name,const problem &pr,const mfdata *md,bool outer,int dcycles,int dprec,
                           bool metal,long tail=-2,int device=3)
{
    config off; off.device=device; off.mf=md; off.outer=outer; off.dcycles=dcycles; off.dprec=dprec; off.tile=0; off.skip=0;
    off.tail=tail;
    config sk=off; sk.skip=1;
    config on=off; on.tile=1; on.skip=1;
    config ns=on; ns.skip=0;
    const result r0=run(pr,off), r1=run(pr,sk), r2=run(pr,on), r3=run(pr,ns);
    const double e1=maxdiff(pr,r0.u,r1.u), e2=maxdiff(pr,r0.u,r2.u), e3=maxdiff(pr,r0.u,r3.u);
    const bool tiled=(r2.timing.find("tiled smoothing")!=std::string::npos);
    check(tiled,std::string(name)+": the tiled smoothing in use ("+r2.timing.substr(r2.timing.find("V-cycles"))+")");
    const std::string nm(name);
    check(r1.it==r0.it && e1==0.0,nm+fmt(": skip = without, %g iterations, solution to %.1e",r1.it,e1));
    check(r2.it==r0.it && e2==0.0,nm+fmt(": tiled + skip = neither, %g iterations, solution to %.1e",r2.it,e2));
    check(r3.it==r0.it && e3==0.0,nm+fmt(": tiled = not tiled, %g iterations, solution to %.1e",r3.it,e3));
    // the prolongation onto one colour only (the default) against every cell: the same bits; the residual of
    // level 0 at one colour only (the default, N 27) against every cell: the same iterations, round-off
    {
        setenv("REEFMG_DEVICE_HALF_PROLONG","0",1);
        setenv("REEFMG_DEVICE_HALF_RESIDUAL","0",1);
        const result rf=run(pr,off);
        unsetenv("REEFMG_DEVICE_HALF_PROLONG");
        const result rp=run(pr,off);
        unsetenv("REEFMG_DEVICE_HALF_RESIDUAL");
        const double ep=maxdiff(pr,rf.u,rp.u), er=maxdiff(pr,rf.u,r0.u);
        check(rp.it==rf.it && ep==0.0,nm+fmt(": the prolongation onto one colour = onto every cell, %g iterations, solution to %.1e",rp.it,ep));
        check(r0.it==rf.it && er<1.0e-9,nm+fmt(": the residual of one colour of level 0 (N 27): %g iterations, solution to %.1e",r0.it,er));
    }
    if(metal)
    {
        config g0=off; g0.device=(device==4)? 2 : 1; config g1=on; g1.device=g0.device;
        const result m0=run(pr,g0), m1=run(pr,g1);
        double sc=0.0;
        const double em=maxdiff(pr,m0.u,m1.u,&sc);
        const bool mt=(m1.timing.find("tiled smoothing")!=std::string::npos);
        check(mt && std::abs(m1.it-m0.it)<=1 && em<=1.0e-8,
              nm+fmt(", Metal: tiled + skip %g iterations (neither %g), solution to %.1e",m1.it,m0.it,em));
    }
}

static void suite_tile(bool metal)
{
    std::printf("\nThe tiled smoothing (k_tile) and the skipped half-sweep of the second V-cycle\n");
    mfdata md;
    const problem pm=make_problem_mf(48,40,12,md);
    const problem p1=make_problem(48,40,12,false,true);
    const problem p2=make_problem(37,23,9,false,true);
    suite_tile_one("sigma grid 48 x 40 x 12, N 17 2",p1,nullptr,false,2,0,metal);
    suite_tile_one("sigma grid 48 x 40 x 12, N 17 1, N 21 32",p1,nullptr,false,1,32,metal);
    suite_tile_one("odd extents 37 x 23 x 9, N 17 2",p2,nullptr,false,2,0,metal);
    suite_tile_one("columns (N 27), N 17 2",pm,&md,false,2,0,metal);
    suite_tile_one("columns, outer on the device (N 28), N 17 2",pm,&md,true,2,0,metal);
    suite_tile_one("no tail: the coarse levels tiled from u = 0, N 17 2",p1,nullptr,false,2,0,metal,-1);
    mfdata m2;
    const problem pb=make_problem_mf(100,84,12,m2);
    suite_tile_one("columns 100 x 84 x 12, no tail, N 28",pb,&m2,true,2,0,metal,-1);
    suite_tile_one("the Krylov solve on the device (N 16 4), no tail",p1,nullptr,false,2,0,metal,-1,4);
}

// ------------------------------------- 8. N 28 (the outer iteration in double-float)
// |b - A x| / |b| in double with the problem's rows, over the active cells
static double true_residual(const problem &pr,const std::vector<double> &u)
{
    const long sx=(long)(pr.ny+2)*pr.nz, sy=pr.nz;
    double rr=0.0, bb=0.0;
    for(int i=0;i<pr.nx;++i)
    for(int j=0;j<pr.ny;++j)
    for(int k=0;k<pr.nz;++k)
    {
        const long q=pr.idx(i,j,k);
        if(!pr.act[q]) continue;
        double v=pr.P[q]*u[q]+pr.N[q]*u[q+sx]+pr.S[q]*u[q-sx]+pr.W[q]*u[q+sy]+pr.E[q]*u[q-sy];
        if(k<pr.nz-1) v+=pr.T[q]*u[q+1];
        if(k>0)       v+=pr.B[q]*u[q-1];
        const double r=pr.F[q]-v;
        rr+=r*r;
        bb+=pr.F[q]*pr.F[q];
    }
    return bb>0.0? std::sqrt(rr/bb) : std::sqrt(rr);
}

static void suite_df_one(const char *name,const problem &pr,const mfdata *md,bool metal)
{
    std::printf("\nN 28, the outer iteration on the device in double-float: %s, %d x %d x %d\n",name,pr.nx,pr.ny,pr.nz);
    config ref; ref.bits=64;
    config dev; dev.device=3; dev.mf=md;
    config dfo=dev; dfo.outer=true;
    const result r0=run(pr,ref), rd=run(pr,dev), ro=run(pr,dfo);
    check(ro.on_device && ro.outer,"reference device with the outer iteration on it ("+ro.status+")");
    check(std::abs(ro.it-rd.it)<=1,fmt("BiCGStab on the device: %g iterations (on the CPU ranks %g)",ro.it,rd.it));
    const double tr=true_residual(pr,ro.u), td=true_residual(pr,rd.u);
    check(ro.relres<=1.0e-10 && tr<=2.0e-10,fmt("true residual %.2e (recurrence %.2e; CPU outer iteration %.2e)",tr,ro.relres,td));
    const double e=maxdiff(pr,r0.u,ro.u);
    check(e<1.0e-8,fmt("solution = CPU fp64 to %.1e",e));

    // the scalars on the device (outer_df_gpu, the default) against those on the host (REEFMG_DF_GPU=0, outer_df):
    // the same iteration, the scalars in double-float instead of double
    for(int d: {3,1})
    {
        if(d==1 && !metal) continue;
        config a=dfo; a.device=d;
        setenv("REEFMG_DF_GPU","0",1);
        const result rh=run(pr,a);
        unsetenv("REEFMG_DF_GPU");
        const result rg=run(pr,a);
        const double eh=maxdiff(pr,rh.u,rg.u), tg=true_residual(pr,rg.u);
        check(rg.on_device && rg.outer && rg.it==rh.it && eh<1.0e-12 && tg<=2.0e-10,
              std::string(d==1? "Metal" : "reference")+
              fmt(" scalars on the device: %g iterations (on the host %g), solutions differ by %.1e",rg.it,rh.it,eh)+
              fmt(", true residual %.2e",tg));
    }

    // from the solution: no iteration, x as given (double-float holds it to about 2^-48)
    {
        config w=dfo; w.u0=&r0.u;
        const result rw=run(pr,w);
        const double ew=maxdiff(pr,r0.u,rw.u);
        check(rw.it==0 && ew<1.0e-13,fmt("start value = the solution: %g iterations, x unchanged to %.1e",rw.it,ew));
    }
    if(metal)
    {
        config g=dfo; g.device=1;
        const result rg=run(pr,g);
        const double tg=true_residual(pr,rg.u), eg=maxdiff(pr,r0.u,rg.u);
        check(rg.on_device && rg.outer && std::abs(rg.it-ro.it)<=1 && tg<=2.0e-10 && eg<1.0e-8,
              fmt("Metal: %g iterations, true residual %.2e, solution = CPU fp64 to %.1e",rg.it,tg,eg));
        config gw=g; gw.u0=&r0.u;
        const result rgw=run(pr,gw);
        const double egw=maxdiff(pr,r0.u,rgw.u);
        check(rgw.it==0 && egw<1.0e-13,fmt("Metal, start value = the solution: %g iterations, x unchanged to %.1e",rgw.it,egw));
    }
    //  direct (u, f from the caller per column, the fine level's u, f NaN): the same solve bit for bit
    for(int d: {3,1})
    {
        if(d==1 && !metal) continue;
        config a=dfo; a.device=d;
        config b=a; b.direct=true;
        std::vector<double> u0(r0.u.size(),0.0);
        for(size_t q=0;q<u0.size();++q) u0[q]=0.5*r0.u[q];
        a.u0=&u0; b.u0=&u0;
        const result ra=run(pr,a), rb=run(pr,b);
        double e=0.0;
        for(size_t q=0;q<ra.u.size();++q) if(pr.act[q]) e=std::max(e,std::fabs(ra.u[q]-rb.u[q]));
        check(rb.direct && rb.it==ra.it && e==0.0,
              std::string(d==1? "Metal" : "reference")+
              fmt(" direct (fine_vectors, fine_solution; start value half the solution): %g = %g iterations, solution bitwise (difference %.1e)",
                  rb.it,ra.it,e));
    }
}

static void suite_df(bool metal)
{
    suite_df_one("stored rows",make_problem(48,40,12,false,true),nullptr,metal);
    mfdata md;
    const problem pm=make_problem_mf(48,40,12,md);
    suite_df_one("with the columns of N 27",pm,&md,metal);
    // the Krylov devices (N 16 4) keep their own solve: N 28 is not taken
    {
        config k; k.device=4; k.outer=true;
        const result rk=run(make_problem(16,16,4,false,false),k);
        check(rk.on_device && !rk.outer && rk.relres<=1.0e-10,"N 16 4 with N 28: the device's Krylov solve, not the outer iteration");
    }
}

int main(int argc,char **argv)
{
    if(argc>=5 && std::string(argv[1])=="bench")
    {
        bench(std::atoi(argv[2]),std::atoi(argv[3]),std::atoi(argv[4]),argc>=6 && std::string(argv[5])=="mf");
        return 0;
    }

#if REEF3D_METAL
    bool metal=true;
    {
        std::string err;
        reefmg_device *d=reefmg_device_create(1,err);
        if(!d){std::printf("Metal not available: %s\n",err.c_str()); metal=false;}
        else std::printf("Metal: %s\n",d->name().c_str());
        delete d;
    }
#else
    const bool metal=false;
    std::printf("built without Metal: reference device only\n");
#endif

    suite("3D sigma grid",make_problem(48,40,12,false,true),32,0,metal);
    suite("3D sigma grid, odd extents",make_problem(37,23,9,false,true),32,0,metal);
    suite("3D sigma grid, fp64 storage",make_problem(48,40,12,false,true),64,0,metal);
    suite("3D sigma grid, two levels only",make_problem(32,32,8,false,true),32,2,metal);
    suite("periodic in x",make_problem(64,24,8,true,false),32,0,metal);
    suite("single layer (depth-averaged)",make_problem(96,80,1,false,true),32,0,metal);
    suite("flume, 1 cell wide",make_problem(200,1,10,false,false),32,0,metal);
    suite_mf(metal);
    suite_df(metal);
    suite_tile(metal);

    // a device that cannot be created leaves the CPU path in place
    {
        problem pr=make_problem(16,16,4,false,false);
        config c; c.device=7;
        const result r=run(pr,c);
        check(!r.on_device && r.relres<=1.0e-10,"unknown device: falls back to the CPU ("+r.status+")");
    }

    // N 16 as read from ctrl.txt to the device asked for (reefmg_core::device_key): N 16 1, the default, is
    // the Metal GPU only on an Apple Silicon Mac and only for a uniform 3D grid from device_auto_cells
    // cells; N 16 5 is the Metal GPU whatever the size
    {
        const long lim=reefmg_core::device_auto_cells;
#if defined(__APPLE__) && (defined(__arm64__) || defined(__aarch64__)) && !defined(REEF3D_NO_METAL)
        const int big=1;
#else
        const int big=0;
#endif
        check(reefmg_core::device_key(0,10*lim)==0,"device_key: N 16 0 is the CPU");
        check(reefmg_core::device_key(1,lim-1)==0,"device_key: N 16 1 below the size limit is the CPU");
        check(reefmg_core::device_key(1,-1)==0,"device_key: N 16 1 for a solver outside the default is the CPU");
        check(reefmg_core::device_key(1,lim)==big,"device_key: N 16 1 from the size limit is the Metal GPU on an Apple Silicon Mac, else the CPU");
        const long limf=reefmg_core::device_auto_cells_fnpf;
        check(limf<lim && reefmg_core::device_key(1,limf)==0 && reefmg_core::device_key(1,limf-1,limf)==0
              && reefmg_core::device_key(1,limf,limf)==big,
              "device_key: FNPF has its own, smaller size limit");
        bool same=true;
        for(int n=2;n<=5;++n)
        same=same && reefmg_core::device_key(n,0)==n && reefmg_core::device_key(n,-1)==n;
        check(same,"device_key: N 16 2, 3, 4, 5 as given, whatever the size");
        check(reefmg_core::vcycle_device(5)==5,"vcycle_device: N 16 5 stays the Metal V-cycle");

        problem pr=make_problem(16,16,4,false,false);
        config c; c.device=5;
        const result r=run(pr,c);
        check(r.on_device==metal && r.relres<=1.0e-10,
              std::string("N 16 5: the Metal GPU below the size limit")+(metal? "" : " (none here: the CPU)")+" ("+r.status+")");
    }

    std::printf("\n%s: %d failure(s)\n",nfail? "FAILED" : "PASSED",nfail);
    return nfail? 1 : 0;
}
