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

#ifndef FACE_DENSITY_H_
#define FACE_DENSITY_H_

#include"increment.h"
#include"density.h"
#include"density_f.h"
#include"density_df.h"
#include"density_row.h"
#include"lexer.h"
#include"fdm.h"
#include<vector>
#include<cstring>

// The density at the faces of the cells for one projection, worked out once. The matrix of the
// pressure correction (poisson_pcorr::start) took it for all six faces of a cell, every face from
// both of its cells, and the velocity correction (pjm_corr::ucorr, vcorr, wcorr) for the same faces
// once more: nine calls of density::roface per cell, each with the level set at the face and, in the
// interface band, the interface width and the smoothed step. Here rx, ry, rz hold the density of
// the face to x+, y+, z+ of every cell of the loop, three calls per cell.
//
// Only for density_f and density_df, the same with floating bodies (the two-phase density from the level set): their
// roface is the same from both cells of a face to the last bit (the mean of the two level sets, the larger of the
// spacings, the mean of the two interface widths), so the values are those of the calls they replace. Any other
// density: not filled, the calls stay. Mesh refinement (G 1): every grid has its own (pjm_corr).
//
// pjm_corr takes it before the matrix (ensure, then valid for the projection) and drops it after the
// velocity correction; the level set does not change in between. current: the one of the projection that is running, for poisson_pcorr.
class face_density : public increment
{
public:
    std::vector<double> rx, ry, rz;
    bool valid = false;
    const fdm *owner = nullptr;      // the grid the arrays belong to

    // the level set the arrays were made from, with its ghost cells, and its grid: the pressure
    // gradient of the momentum step (pjm_corr::upgrad, vpgrad, wpgrad) and the projection after it
    // work with the same level set (N 67 0), so the arrays are made once per step, by the first of
    // them, and taken again as long as the level set is this one in every entry
    std::vector<double> phimade;
    const fdm *madefor = nullptr;
    bool ymade = false;              // ry is filled (a grid with a y-direction)

    bool made(lexer *p, const fdm *a) const
    {
        const size_t nc = size_t(p->imax)*size_t(p->jmax)*size_t(p->kmax);
        return madefor==a && a!=nullptr && phimade.size()==nc && rx.size()==nc
            && memcmp(phimade.data(),a->phi.V,nc*sizeof(double))==0;
    }

    // (N 60: floating bodies and the mesh refinement as before, the device takes the arrays as a sign)
    static bool takes(const lexer *p, density *pd)
    {
        return dynamic_cast<density_f*>(pd)!=nullptr ? (p->G1==0 || p->N60==0) : (p->N60==0 && dynamic_cast<density_df*>(pd)!=nullptr);
    }

    // the arrays for the level set a->phi holds now: those there are, or new ones; false if there
    // are none for this density or grid (the calls stay)
    bool ensure(lexer *p, fdm *a, density *pd)
    {
        if(!takes(p,pd))
        {
        madefor = nullptr;
        return false;
        }

        if(made(p,a))
        return true;

        fill(p,a,pd);
        valid = false;
        owner = nullptr;
        return madefor==a;
    }

    static const face_density *current;

    std::vector<double> x, band;
    interface_width_store widths;

    void fill(lexer *p, fdm *a, density *pd)
    {
        valid = false;
        owner = nullptr;
        madefor = nullptr;

        if(!takes(p,pd))
        return;

        const size_t nc = size_t(p->imax)*size_t(p->jmax)*size_t(p->kmax);
        rx.resize(nc);
        ry.resize(nc);
        rz.resize(nc);

        const bool ydir = (p->y_dir!=0.0);
        ymade = ydir;

        // (density_f::roface, density_df::roface by columns, density_row.h; also in the cells that are none of the loop, whose
        // values nothing takes: has)
        const long S[3] = {(long)p->jmax*p->kmax, p->kmax, 1};
        const int nk = p->knoz;
        double *const R[3] = {rx.data(), ry.data(), rz.data()};
        x.resize(nk+1);
        band.resize(nk+1);
        widths.reset(p,a->phi);

        for(int ii=-1; ii<p->knox; ++ii)
        for(int jj=(ydir ? -1 : 0); jj<p->knoy; ++jj)
        {
            const long q = (ii-p->imin)*S[0] + (jj-p->jmin)*S[1] - p->kmin;

            // (the lower faces of the first cells as well)
            for(int d=0; d<3; ++d)
            if((d!=1 || ydir) && (d==0 || ii>=0) && (d==1 || jj>=0))
            {
                const int aa = d==0, bb = d==1, cc = d==2;
                const double *__restrict const f0 = a->phi.V+q, *__restrict const f1 = f0+S[d];

                #pragma omp simd
                for(int m=0; m<=nk; ++m)
                x[m] = 0.5*(f0[m-1] + f1[m-1]);

                density_band(p,ii,jj,-1,nk+1,aa,bb,cc,band.data());
                density_row(nk+1,x.data(),band.data(),p->W1,p->W3,R[d]+q-1,[&](int m)
                { return 0.5*(widths.at(p,a->phi,ii,jj,m-1) + widths.at(p,a->phi,ii+aa,jj+bb,m-1+cc)); });
            }
        }

        valid = true;
        owner = a;

        phimade.assign(a->phi.V,a->phi.V+nc);
        madefor = a;
    }

    // filled for this grid
    bool ok(const fdm *a) const {return valid && owner==a;}

    void drop() {valid = false; owner = nullptr;}

    // the cell (ii,jj,kk) of the rank is a cell of the loop: its faces are in the arrays
    static bool has(lexer *p, int ii, int jj, int kk)
    {
        return ii>=0 && ii<p->knox && jj>=0 && jj<p->knoy && kk>=0 && kk<p->knoz
            && p->flag4[(ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin]>0;
    }

    static size_t at(lexer *p, int ii, int jj, int kk)
    {
        return size_t((ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin);
    }
};

#endif
