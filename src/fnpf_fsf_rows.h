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

#ifndef FNPF_FSF_ROWS_H_
#define FNPF_FSF_ROWS_H_

#include"weno_nug_func.h"
#include<vector>

class lexer;
class fdm_fnpf;
class ghostcell;
class slice;
class slice4;
class sliceint;

using namespace std;

//  The free-surface loops of the RK3 steps of FNPF over whole rows j (SIMD), for the runs of
//  fnpf_laplace_planes without wetting and drying (fdm_fnpf::rows): every column of the box is water.  The same
//  formulas as the loops over the cells they stand for, to round-off.
class fnpf_fsf_rows : public weno_nug_func
{
public:
    fnpf_fsf_rows(lexer*);
    virtual ~fnpf_fsf_rows();

    //  fnpf_fsfbc::fsfdisc with WENO5 (A 311 4, A 318 0) and A 312 2
    bool weno(lexer*) const;
    void fsfdisc(lexer*, fdm_fnpf*, slice &eta, slice &Fifsf);

    void depth(lexer*, fdm_fnpf*, slice &eta);

    //  fnpf_fsfbc::kfsfbc, dfsfbc (A 314 2)
    void kinematic(lexer*, fdm_fnpf*, double *K);
    void dynamic(lexer*, fdm_fnpf*, const double *eta, double *K);

    //  r = a x + b y + g z (y nullptr: without it)
    void sum(lexer*, slice &r, double a, slice &x, double b, slice *y, double g, slice &z);
    void copy(lexer*, slice &r, slice &x);

    //  dFi/dsigma at the surface and Fi at k = knoz-1 after a solve (fnpf_laplace_planes)
    slice4 *Fis = nullptr;
    slice4 *Fit = nullptr;
    //  fnpf_fsfbc::fsfwvel, fnpf_fsf_update::velcalc_sig without the 3D velocities
    void wvel(lexer*, fdm_fnpf*);
    void velocities(lexer*, fdm_fnpf*, slice &Fifsf);

    //  fnpf_fsfbc::damping: the implicit diffusion with the viscosity fac vb over dt al. Only the cells with a viscosity are
    //  unknowns (the equation of the others is f = f); the BiCGStab of sflow_bicgstab on their list
    void diffusion(lexer*, fdm_fnpf*, ghostcell*, slice &f, int gcval, double fac, double dtal);

    //  fnpf_breaking::breaking_baquet_wd up to the viscosity of the breaking cells (not A 310 5)
    void breaking(lexer*, fdm_fnpf*, ghostcell*, sliceint &bx, sliceint &by, slice &eta, slice &eta_n, double alpha, bool reset);
    void depth_cells(lexer*, fdm_fnpf*, sliceint &x);
    void zone(lexer*, sliceint &x, sliceint &y);
    int log_cells(lexer*, fdm_fnpf*);

private:
    template<class CF> static void row(const CF&, const double *vel, const double *const *F, const double *const *E,
                                       double *fx, double *ex, int n);
    static void side(int s, double *const *q, const double *c, double *const *is, double *v);

    std::vector<double> cy;       // y: [side][coefficient][j]
    std::vector<double> dx,dF,dE,vel;

    //  diffusion: the list of its cells, the couplings (x+, x-, y+, y-) and the diagonal, the vectors by column
    std::vector<int> al;
    std::vector<double> ac,ab,bs,bp,bq;
};

#endif
