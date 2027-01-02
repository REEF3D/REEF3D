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

#ifndef FNPF_LAPLACE_PLANES_H_
#define FNPF_LAPLACE_PLANES_H_

#include"increment.h"
#include"reefmg_planes.h"
#include<vector>

class lexer;
class fdm_fnpf;
class ghostcell;
class slice;
class slice4;
class fnpf_sz_weights;
class fnpf_fsf_rows;

using namespace std;

//  The stage solves of RK3 on the CPU ranks without the rows of the matrix, for plain 3D water (no body, no
//  mesh refinement, no Uin at the sides): one pass over the planes i makes the column data, the right-hand side and the
//  residual of the start value, reefmg_planes solves, one pass writes Fi and what the free surface reads of it. The
//  loops run over the rows j (SIMD), in single precision but for the numbers of the columns, the second difference along
//  sigma and the surface value.
//
//  Equations, start of the explicit sigma cross terms and stop |r| <= N 44 |b| are those of fnpf_laplace_cds2. The
//  start value is the best one of three (A 321 >= 1):
//    0  the polynomial in time through the solutions of this stage in the last four steps;
//    1  that of fnpf_laplace_cds2::start_value, from the last time levels;
//    2  form 0 and what the solve before this one, the stage before, had to add to its polynomial: the polynomials of
//       all stages reach one time step beyond their last point, so they miss nearly the same.
//  Now and then a solve of a stage uses one of the other forms; the one with the smallest start residual is kept.
//
//  lean: within a step Fi is only in the kept solutions; the last stage writes the array of Fi.
class fnpf_laplace_planes : public increment
{
public:
    fnpf_laplace_planes(lexer*, fdm_fnpf*, ghostcell*);
    virtual ~fnpf_laplace_planes();

    //  whether a run can take it (the same on all ranks)
    static bool possible(lexer*, fdm_fnpf*, ghostcell*);

    //  kind, c: fnpf_laplace_cds2::start_value; keep: the coarse levels of the last solve
    void start(lexer*, fdm_fnpf*, ghostcell*, double *f, slice &Fifsf, int kind, double c, bool keep);

    //  lean: the boundary nodes of Fi are made here from the slices (no wetting and drying); fsfbc_sig, bedbc_sig and
    //  start7V of the stages are left out, those of the end of a step stay (fnpf_rk)
    bool lean = false;

    //  the free-surface loops over whole rows (lean); they read dFi/dsigma at the surface (the stencil of A 311) and Fi
    //  at k = knoz-1, which every solve leaves there
    fnpf_fsf_rows *rows = nullptr;

private:
    static const int H = reefmg_planes::H;
    static const int SVM = 4;        // solutions kept of a stage
    static const int nst = 3;        // stages of a step

    void load(const double *f, int i, float *T, double *bot, double *top) const;
    bool unchanged(const double *f) const;
    void halo(std::vector<float> &G);
    void combine(float *g, long n, const float *d, size_t o) const;
    void start_form(lexer*, int slot, int kind, double c);
    void bed_row(lexer*, fdm_fnpf*, int i);
    void bed_node(lexer*, fdm_fnpf*, ghostcell*, const double *f);

    reefmg_planes mg;
    const int nx,ny,nz,nr,nw;
    const long sI,sJ;
    long q0,s0,rJ;                   // the nodes (0,0,0) and the column (0,0)
    bool wallS,wallN,wallE,wallW;    // domain walls at i = 0, nx-1, j = 0, ny-1
    int nbS,nbN,nbE,nbW;             // the neighbour ranks there
    MPI_Comm cart;
    std::vector<float> hb;

    std::vector<float> T,bt,X,R,wf,zero;   // work planes and rows
    std::vector<double> X2,N,w,wb;
    const std::vector<float> *last = nullptr;   // the last solution
    std::vector<double> fb;          // Fi at the bed node k = 0, i = -1 .. nx, natural rows
    bool fb_ok = false;
    slice4 *gb = nullptr;            // the ghost node below the bed
    fnpf_sz_weights *szw = nullptr;
    int npt = 5;

    //  the start values
    struct stage
    {
        std::vector<float> h[SVM];   // solutions, rows of nw = ny+2 entries from j = -1, planes i = -1 .. nx
        double tt[SVM] = {0.0};      // their times, in the order of s
        int s[SVM];      // places, the newest first
        int n = 0;
        stage() {for(int a=0;a<SVM;++a) s[a]=a;}
        bool held = false;           // the place of the next solution has a start value for it
        double lr[3] = {0.0,0.0,0.0};// log10 of the start residual by form
        int m[3] = {0,0,0}, k = 0, form = 2;
    };
    stage st[nst];
    int slot = -1, count = -1;
    double tnow = 0.0;               // the time that this solve stands for
    int used = -1;                   // the form of this solve
    const float *sh[SVM] = {nullptr};
    double sc[SVM] = {0.0};
    int sn = 0;
    std::vector<float> D;            // the last solution less the polynomial of its stage
    bool dpoly = false;              // D is that of the solve before this one
    float wd = 0.0f;                 // its factor in the start value

    bool coarse = false;             // there are coarse levels; steps since they were made, V-cycles of the stage 1 then and now
    int age = 0, itnew = 0, itlast = 0;
    double tc = 0.0, th = 0.0, tr = 0.0;
};

#endif
