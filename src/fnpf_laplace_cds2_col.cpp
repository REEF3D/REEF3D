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

#include"fnpf_laplace_cds2.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"fnpf_sigma_col.h"

//  Mesh refinement with the Laplace solves on a device (fnpf_amr_device.cpp): the regular columns of a grid without their
//  stored rows. A regular column (matrix_diag.h, fnpf_columns) is wet with wet neighbours and has no wall, inflow or body
//  next to it; its rows follow from some twenty numbers, which the residual (fnpf_amr::comp_residual) and the coefficients of
//  the device (fnpf_amr::comp_rows) are formed from. Here these numbers and the right-hand side; the other columns get
//  their rows as always (fnpf_laplace_cds2::start).

// before the columns of an assembly: the layers, and which columns can be regular by their flags (kept until the flags
// change: fnpf_columns::geo cleared with a new layout) and the bodies (kept until the next geometry of the bodies)
bool fnpf_laplace_cds2::col_setup(lexer *p, fdm_fnpf *c, bool mix)
{
    matrix_diag::fnpf_columns &mf = c->M.mf;
    const int nz = p->knoz;
    const bool hull = (p->X10>0 && c->FBF!=nullptr);

    if(!mf.amr || !assemble_only || mix || p->j_dir==0 || nz<3 || c->colmask!=nullptr || (hull && mtsurf!=nullptr))
    return false;

    const size_t ncol = size_t(p->knox)*size_t(p->knoy);
    const int sI = p->jmax*p->kmaxF;
    const int sJ = p->kmaxF;

    mf.nz = nz;
    mf.ny = p->knoy;
    mf.check = 0;
    mf.norows = false;

    if(mf.col.size()!=ncol*matrix_diag::fnpf_columns::NC)
    {
    mf.col.assign(ncol*matrix_diag::fnpf_columns::NC,0.0);
    mf.geo.clear();
    }
    mf.reg.assign(ncol,0);

    // per row k: s, A_k, B_k, C_k, each nz long
    mf.lay.resize(4*size_t(nz));

    for(k=0; k<nz; ++k)
    {
    mf.lay[k]        = p->ZN[KP];
    mf.lay[nz+k]     = 1.0/(p->DZP[KM1]*p->DZN[KP]);
    mf.lay[2*nz+k]   = 1.0/(p->DZP[KM1]*p->DZN[KM1]);
    mf.lay[3*nz+k]   = 1.0/(p->DZN[KP]+p->DZN[KM1]);
    }

    // 1: regular by its flags, 2: not, but with a row for every node, 0: other
    if(mf.geo.size()!=ncol)
    {
        const int *const flag7 = p->flag7;
        mf.geo.assign(ncol,0);
        mf.hull.clear();
        size_t ic=0;

        ILOOP
        JLOOP
        {
            k=0;
            const int c0 = FIJK;
            bool full=true, reg=true;

            KLOOP
            {
                const int q = c0+k;

                if(p->flag4[IJK]<=0)
                full=false;

                if(flag7[q]<=0 || flag7[q-sI]<0 || flag7[q+sI]<0 || flag7[q-sJ]<0 || flag7[q+sJ]<0
                   || (flag7[q-1]<0)!=(k==0) || (flag7[q+2]<0 && flag7[q+1]>0)!=(k==nz-1))
                reg=false;
            }

            mf.geo[ic++] = full ? (reg ? 1 : 2) : 0;
        }
    }

    // the columns with a part of a hull in them or next to them
    if(!hull)
    mf.hull.clear();

    else
    if(mf.hull.size()!=ncol || mf.hullgeo!=c->bodygeo)
    {
        const double *const B[4] = {c->FBF,c->FBx,c->FBy,c->FBz};
        const int nx=p->knox, ny=p->knoy;
        std::vector<char> h(size_t(nx+2)*size_t(ny+2),0);

        for(i=-1; i<=nx; ++i)
        for(j=-1; j<=ny; ++j)
        {
            if(c->hullmask!=nullptr && c->hullmask[IJ]!=0)
            continue;

            k=0;
            const int c0 = FIJK;
            bool any=false;

            for(const double *b : B)
            for(int kk=0; kk<=nz; ++kk)
            any |= (b[c0+kk]!=0.0);

            h[size_t(i+1)*size_t(ny+2)+size_t(j+1)] = any;
        }

        mf.hull.resize(ncol);
        for(int ii=0; ii<nx; ++ii)
        for(int jj=0; jj<ny; ++jj)
        {
            const char *q = &h[size_t(ii+1)*size_t(ny+2)+size_t(jj+1)];
            mf.hull[size_t(ii)*size_t(ny)+size_t(jj)] = q[0] | q[-1] | q[1] | q[-(ny+2)] | q[ny+2];
        }
        mf.hullgeo = c->bodygeo;
    }

    return true;
}

// the column i, j (number ic, first row n). true: done, its rows counted in n; false: the rows as always
bool fnpf_laplace_cds2::col_regular(lexer *p, fdm_fnpf *c, const double *f, size_t ic, int &n)
{
    typedef matrix_diag::fnpf_columns F;
    F &mf = c->M.mf;
    const int nz = p->knoz;
    const int need = (mf.need.size()==mf.reg.size()) ? mf.need[ic] : 0;

    // not read by anyone: the columns around a patch
    if(need==2)
    {
        if(mf.geo[ic]>0)
        n += nz;

        else
        KLOOP
        if(p->flag4[IJK]>0)
        ++n;

        return true;
    }

    if(mf.geo[ic]!=1 || p->wet[IJ]!=1 || p->wet[Im1J]!=1 || p->wet[Ip1J]!=1 || p->wet[IJm1]!=1 || p->wet[IJp1]!=1
       || (!mf.hull.empty() && mf.hull[ic]!=0))
    return false;

    const int sI = p->jmax*p->kmaxF;
    const int sJ = p->kmaxF;
    k=0;
    const int c0 = FIJK;

    const double dxn = 1.0/(p->DXP[IP]*p->DXN[IP]);
    const double dxs = 1.0/(p->DXP[IM1]*p->DXN[IP]);
    const double dyw = 1.0/(p->DYP[JP]*p->DYN[JP])*p->y_dir;
    const double dye = 1.0/(p->DYP[JM1]*p->DYN[JP])*p->y_dir;
    const double hxy = dxn + dxs + dyw + dye;
    const double dxc = p->DXP[IP]+p->DXP[IM1];
    const double dyc = p->DYP[JP]+p->DYP[JM1];
    const double sz = p->sigz[IJ];

    fnpf_sigma_col col;
    col.set(p,c,i,j);

    // s2 = sx^2 + sy^2 + sz^2 and sxx (fnpf_sigma_col) as polynomials in s: sx = bxW - s ux
    const double ux = col.bxW + col.exW;
    const double uy = col.byW + col.eyW;
    const double bxW = col.bxW, byW = col.byW;
    const double Wi = 1.0/col.W, W2i = Wi*Wi;

    double *const __restrict cc = &mf.col[ic*F::NC];
    const double *const __restrict ls = mf.lay.data();
    const double *const __restrict lA = ls+nz;
    const double *const __restrict lB = ls+2*nz;
    const double *const __restrict lC = ls+3*nz;

    cc[F::mn]  = -dxn;
    cc[F::ms]  = -dxs;
    cc[F::mw]  = -dyw;
    cc[F::me]  = -dye;
    cc[F::hxy] = hxy;
    cc[F::g]   = bxW*bxW + byW*byW + sz*sz;
    cc[F::d]   = -2.0*(bxW*ux + byW*uy);
    cc[F::e]   = ux*ux + uy*uy;
    cc[F::a]   = (col.tbx + col.tby)*Wi - (bxW*col.sbex + byW*col.sbey)*Wi - (col.bex + col.bey)*W2i;
    cc[F::b]   = -(col.tbx + col.tby + col.tex + col.tey)*Wi + (ux*col.sbex + uy*col.sbey)*Wi + 2.0*(col.bex + col.bey)*W2i;
    cc[F::r1]  = 0.0;
    cc[F::r2]  = 0.0;
    cc[F::r3]  = 0.0;
    cc[F::r4]  = 0.0;

    // the bed row (KBEDBC)
    {
        const double s   = ls[0];
        const double sx  = bxW - s*ux;
        const double sy  = byW - s*uy;
        const double s2  = cc[F::g] + s*(cc[F::d] + s*cc[F::e]);
        const double sxx = cc[F::a] + s*cc[F::b];
        const double bx  = c->Bx(i,j);
        const double by  = c->By(i,j);
        const double mb  = -(s2*lB[0] - sxx*lC[0]);
        const double v   = mb*2.0*p->DZN[KP]/(sz + bx*sx + by*sy);

        cc[F::p0] = hxy + s2*lA[0] + s2*lB[0];
        cc[F::n0] = -dxn + v*bx/dxc;
        cc[F::s0] = -dxs - v*bx/dxc;
        cc[F::w0] = -dyw + v*by/dyc;
        cc[F::e0] = -dye - v*by/dyc;
        cc[F::t0] = -(s2*lA[0] + sxx*lC[0]) + mb;
    }

    // the coupling of the top row to the free surface
    const double st  = ls[nz-1];
    const double mts = -((cc[F::g] + st*(cc[F::d] + st*cc[F::e]))*lA[nz-1] + (cc[F::a] + st*cc[F::b])*lC[nz-1]);

    if(mtsurf!=nullptr)
    mtsurf[n+nz-1] = mts;

    mf.reg[ic] = 1;

    // the right-hand side: the sigma cross-derivatives and the free surface; none under a finer patch
    double *const __restrict rhs = c->rhsvec.V.data()+n;

    if(need==1)
    rhs[nz-1] = 0.0;

    else
    {
        const double *const __restrict fn = f+c0+sI;
        const double *const __restrict fs = f+c0-sI;
        const double *const __restrict fw = f+c0+sJ;
        const double *const __restrict fe = f+c0-sJ;
        const double ax = 2.0/dxc;
        const double ay = 2.0/dyc*p->y_dir;

        for(int kk=0; kk<nz; ++kk)
        rhs[kk] = lC[kk]*(ax*(bxW - ls[kk]*ux)*(fn[kk+1] - fs[kk+1] - fn[kk-1] + fs[kk-1])
                        + ay*(byW - ls[kk]*uy)*(fw[kk+1] - fe[kk+1] - fw[kk-1] + fe[kk-1]));

        rhs[nz-1] -= mts*f[c0+nz+1];
    }

    n += nz;
    return true;
}

// the stored rows of the regular columns after all (a solve that goes on on the CPU)
void fnpf_laplace_cds2::col_store(lexer *p, fdm_fnpf *c)
{
    typedef matrix_diag::fnpf_columns F;
    F &mf = c->M.mf;

    if(!mf.on)
    return;

    const int nz = mf.nz;
    const double *const ls = mf.lay.data();
    size_t ic=0;
    int n=0;

    ILOOP
    JLOOP
    {
        if(mf.reg[ic])
        {
            const double *const cc = &mf.col[ic*F::NC];

            for(int kk=0; kk<nz; ++kk)
            {
                const double s = ls[kk];
                const double s2 = cc[F::g] + s*(cc[F::d] + s*cc[F::e]);
                const double X = (cc[F::a] + s*cc[F::b])*ls[3*nz+kk];
                const double A = s2*ls[nz+kk], B = s2*ls[2*nz+kk];
                const int r = n+kk;

                c->M.p[r] = kk==0 ? cc[F::p0] : cc[F::hxy] + A + B;
                c->M.n[r] = kk==0 ? cc[F::n0] : cc[F::mn];
                c->M.s[r] = kk==0 ? cc[F::s0] : cc[F::ms];
                c->M.w[r] = kk==0 ? cc[F::w0] : cc[F::mw];
                c->M.e[r] = kk==0 ? cc[F::e0] : cc[F::me];
                c->M.t[r] = kk==0 ? cc[F::t0] : (kk==nz-1 ? 0.0 : -(A + X));
                c->M.b[r] = kk==0 ? 0.0 : -(B - X);

                if(kk==nz-1)
                {
                c->M.p[r] += cc[F::r1];
                c->M.b[r] += cc[F::r2];
                }
            }
        }

        KLOOP
        if(p->flag4[IJK]>0)
        ++n;

        ++ic;
    }

    mf.on = false;
}
