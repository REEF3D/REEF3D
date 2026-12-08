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


#ifndef LES_ABL_STATS_H_
#define LES_ABL_STATS_H_

#include"increment.h"
#include<fstream>
#include<vector>
#include<complex>

class lexer;
class fdm;
class ghostcell;

using namespace std;

/*--------------------------------------------------------------------
Statistics of an atmospheric boundary layer in REEF3D::CFD (P 170, P 171).

P 170 dt_sample t_start dt_write: every dt_sample seconds (0: every step) the plane averages over x and y at
every height of the global grid: U, V, W, the resolved stresses <u'u'>, <v'v'>, <w'w'>, <u'w'>, <v'w'>,
<u'v'> (about the plane means), the subgrid stresses <tau13> = -<nu_t (du/dz + dw/dx)> and <tau23>, and
<nu_t>; the stress of the wall law (B 10) at the bottom of the domain as u*. From t_start the profiles are
also averaged in time. Every dt_write seconds the instantaneous profile and the time averages are written.

P 171 z1 z2 z3 z4: the one-sided streamwise spectra E(kx) of u, v, w at up to four heights (the grid level
nearest each height; <= 0: unused), averaged over y and, from t_start, over time; sum E dk = variance about
the x-line means. u at its face points (v, w at the cell centres), so that no average in x filters the spectrum.

Output in REEF3D_CFD_ABL/. Cell-centred velocities; base grid only (CFD AMR: not on the patches); the
spectra assume uniform cells in x and gather the plane on rank 0; the averages restart on a restart (I 45).
--------------------------------------------------------------------*/

class les_abl_stats : public increment
{
public:
    les_abl_stats(lexer*, fdm*, ghostcell*);
    virtual ~les_abl_stats();

    void start(lexer*, fdm*, ghostcell*);

private:
    void sample(lexer*, fdm*, ghostcell*);
    void spectra(lexer*, fdm*, ghostcell*, bool);
    void write(lexer*);
    static void fft(vector<complex<double> >&);

    int nz;
    int nq;                       // quantities per level
    double next_sample, next_write;
    int nsample_avg, nwrite;
    double t_avg_first;

    vector<double> prof;          // instantaneous profiles, nq per level
    vector<double> prof_sum;      // time sums from t_start
    double ustar, tauwx, tauwy;
    double ustar_sum;

    int nh;                       // spectra heights
    double zh[4];
    int kh[4];
    bool kh_set;
    vector<double> espec_sum;     // per height: 3 components x (gknox/2+1)
    int nspec_avg;
    double lx;

    ofstream tout;
};

#endif
