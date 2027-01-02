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

#ifndef REEFMG_PLANES_H_
#define REEFMG_PLANES_H_

#include<mpi.h>
#include<vector>
#include<functional>
#include<cstddef>

//  REEFMG for the FNPF Laplace equation on the CPU, in planes.
//
//  The same multigrid as reefmg_core - exact column solves, x and y coarsened - for the one operator of FNPF:
//  within a column the horizontal couplings are constant (the bed row k = 0 apart) and the vertical ones are
//  polynomials in sigma, so a level is a few numbers per column and the reciprocal pivots of its column matrices.
//  No rows are stored.
//
//  Layout: planes i, in a plane the two colours of the columns (0 red, 1 black; red-black in x and y, parity of the
//  global indices), in a colour the rows k, in a row the columns. A column solve runs down the rows for all columns
//  of a colour together (SIMD over the columns); the x neighbours of a column have its own index in the other
//  colour of the next plane, the y neighbours the same and the next index in the other colour of its plane.
//
//  A V-cycle streams the finest grid twice. Down: black solved (red is zero), the residual of red restricted.
//  Up: the correction interpolated to red, black solved, red solved, and the product with the operator. Within a
//  pass the sweeps follow each other a plane apart, so that a plane is in the cache for all of them. They cross the
//  partition boundaries without messages: the halo is three columns deep and the sweeps are done there as well
//  (the same numbers on both ranks). Messages: one exchange per pass and level.
//
//  Krylov method: GCR with one direction kept, in single precision. The last half sweep leaves no residual in the
//  red columns and the residual of the black ones is a by-product of it, so the vectors of the method are those of
//  the black columns. One stage gains five to six digits; for more the residual of the correction is formed
//  (residual_strip) and a second stage starts from it. The corrections are passed on once, at the end.

class reefmg_planes
{
public:
    reefmg_planes();
    ~reefmg_planes();
    reefmg_planes(const reefmg_planes&) = delete;
    reefmg_planes& operator=(const reefmg_planes&) = delete;

    //  halo columns of every array, i and j = -H .. n+H-1; natural rows: nr() = ny + 2H entries from j = -H
    enum {H=4};

    //  the numbers of a column. The rows k >= 1:
    //      (h + s2 (A_k + B_k)) x_k + n x_i+1 + s x_i-1 + w x_j+1 + e x_j-1 - (s2 A_k + sxx C_k) x_k+1 - (s2 B_k - sxx C_k) x_k-1
    //      s2 = g + s (d + s q),  sxx = a + s b,  no x_k+1 in the top row
    //  k = 0:  p0 x_0 + n0 x_i+1 + s0 x_i-1 + w0 x_j+1 + e0 x_j-1 + t0 x_1
    //  a dry column: all zero (its solution is 0)
    enum {cn,cs,cw,ce,n0,s0,w0,e0,t0,g,d,q,a,b,h,p0,NC};

    //  whether the blocks of the ranks are large enough (4 columns along a direction that is divided); the same on all
    static bool fits(MPI_Comm cart, int nx, int ny, int nz);
    //  cart: as reefmg_core::setup; dxn, dyn the cell widths from -1 to nx (ny)
    bool setup(MPI_Comm cart, int nx, int ny, int nz, const double *dxn, const double *dyn);
    //  after setup. All columns are wet and will be: the loops for uniform grids, where the grid is one
    void wet(bool all);
    //  s_k, A_k, B_k, C_k
    void layers(const double *s, const double *A, const double *B, const double *C);

    //  before the columns are set. all: the numbers of all columns are kept in double, for the coarse levels
    //  (prepare(true))
    void begin(bool all);

    //  number m of the columns of plane i, a natural row
    double* column(int m, int i) {return full?&lev[0].cold[size_t(m)*lev[0].cn2+size_t(i+H)*lev[0].nr]:&cbuf[size_t(m)*lev[0].nr];}
    int nr() const {return lev[0].nr;}
    //  the residual of the start value of plane i: nz natural rows; or the right-hand side less what the surface adds to
    //  the last row, and start_residual makes the residual of it
    template<class R> void set_residual(int i, const R *r);
    double start_residual(int i, const float *const *xn, const float *const *x, const float *const *xs, const double *const *top);
    //  nk natural rows of plane i (stride ns, n columns from j0) in the two colours o[c], rows of colour_row() entries
    void split(int i, const float *v, int ns, int j0, int n, int nk, float *const *o) const;
    void split(int i, const double *v, int j0, int n, double *const *o) const;
    int colour_row() const {return lev[0].nj;}

    //  the columns of plane i are set: the numbers of its column solves
    void plane_ready(int i) {smoother_columns(lev[0],i,0,lev[0].ny); if(!full) keep_edges(i);}

    //  after plane_ready of all planes: the halo of the columns; coarse: the coarse levels as well
    void prepare(bool coarse);

    //  reduce the residual to |r| <= rtarget (2-norm over all cells). rnorm: in the norm of the residual set, out the
    //  true residual. Returns the V-cycles. add(i,x,y): plane i = -1 .. nx of the correction x + y (nz natural rows, valid
    //  for j = -1 .. ny; y nullptr: none), to be added to the start value; once per plane, in this order
    int solve(double rtarget, int maxcyc, double &rnorm, const std::function<void(int,const float*,const float*)> &add);

    int levels() const {return int(lev.size());}
    long memory_bytes() const;
    void close();

    bool verbose = false;
    //  seconds since the setup: V-cycles, of them coarse levels, halo exchanges, reductions; the last pass; prepare
    double t_cyc=0,t_coarse=0,t_halo=0,t_red=0,t_last=0,t_prep=0;

private:
    struct level
    {
        int nx,ny,nz,rx,ry;
        double lx=1.0,ly=1.0;        // width of the last plane, of the last row, in widths of the others
        int nr;                      // entries of a natural row
        int nj;                      // entries of a colour's row
        long pl;                     // nj nz
        int par;                     // parity of the global index of the local column (0,0)
        std::vector<float> u,f;      // colour c of plane i: at pc(i,c)
        std::vector<float> ti;       // reciprocal pivots
        std::vector<float> col;      // NS arrays, entries as a row of u
        std::vector<double> cold;    // the numbers in double, NC arrays of natural rows
        std::vector<double> hx,hy;   // widths from -1
        std::vector<int> ci,ca,cj,cb;// the coarse cells of the fine plane i (row j), from -H: its own and the second one
        std::vector<float> wi,wj;    // the weight of the second one
        std::vector<int> odd;        // rows next to a cell of another width (setup)
        bool plain,uni;              // one cell size; the couplings k > 0 are cx, cy (wet)
        float cx,cy;
        double rcx,rcy;              // what they lost by single precision, a factor
        long ccol;
        size_t cn2;

        //  entry jj of colour c in plane i: j + H = 2 jj + sh
        int sh(int i, int c) const {return (c + i + par + 2*H) & 1;}
        long pc(int i, int c) const {return (long(i+H)*2 + c)*pl;}
        long cc(int i, int c) const {return (long(i+H)*2 + c)*nj;}
    };
    enum {NS=h};                     // the smoother reads all but the diagonals

    struct strip;
    static double pairs(int n, double rl, int &nc);
    strip mk(const level &L, int i, int c, const float *un, const float *us, const float *uo) const;
    template<bool F,bool S,bool Q>
    void solve_plane(const level &L, int i, int c, const float *un, const float *us, const float *uo, const float *f, float *x, float *q) const;
    template<bool A,bool NEG>
    void couple_plane(const level &L, int i, int c, const float *un, const float *us, const float *uo, float *r) const;
    void halo(const level &L, float *v, long stride, int c0, int c1, int depth);
    void halo_columns(level &L);
    void smoother_columns(level &L, int i, int j0, int j1);
    void smoother_halo(level &L);
    void keep_edges(int i);
    void coarsen(int l);
    void restrict_plane(int l, int I, const float *const *r);
    void natural_plane(const level &C, int I, float *o) const;
    void prolong_red(const level &F, const level &C, int i, const float *w0, const float *w1, bool add, float *u) const;
    void cycle(int l);
    void sweeps(level &L, int n);
    //  the coarsest level of several ranks: gathered on every rank and cycled there by a multigrid of its own
    void gather_setup(int npy, int cx, int cy);
    void gather_columns();
    void gather_solve();

    std::vector<level> lev;
    int ncoarse = 8;                 // sweeps on the coarsest level of one rank
    reefmg_planes *co = nullptr;     // the gathered coarsest level (MPI_COMM_SELF)
    struct block {int i0,j0,nx,ny;};
    std::vector<block> blk;          // of every rank
    std::vector<int> cnt,dsp,gc,gd;  // columns of the ranks (floats), offsets
    std::vector<float> gs,gr;
    bool inner = false;              // this is one: level 0 has u and f
    std::vector<double> ls,lA,lB,lC;
    std::vector<float> fl;           // per layer: s, A, B, C

    MPI_Comm comm = MPI_COMM_NULL;
    int nbx0,nbx1,nby0,nby1;
    std::vector<float> sbuf,rbuf,cnat;
    std::vector<double> dbuf;
    std::vector<float> yb;           // forward sweep of a plane
    float *ybuf = nullptr;

    bool full = true;
    std::vector<double> cbuf;        // the columns of one plane (begin)

    //  the finest level: residual (both colours), its black part during the iteration, and of the black columns the
    //  directions and the operator images; planes in the cache
    std::vector<float> rf,rb,roll,natb,natc;
    std::vector<std::vector<float>> Z;
    std::vector<float> Cv[2];
    std::vector<float> Xa,Xb;        // the corrections of the stages before the last one
    long nsolve = 0;
    double lim = 1.0e-5;                // round-off of the recurrence (solve)
};

#endif
