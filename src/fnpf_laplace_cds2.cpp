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

#include "fnpf_laplace_cds2.h"
#include "fdm_fnpf.h"
#include "fnpf_bed_update.h"
#include "fnpf_laplace_body_bc.h"
#include "fnpf_sigma_col.h"
#include "ghostcell.h"
#include "lexer.h"
#include "solver.h"
#include "solver_print.h"
#include <mpi.h>

fnpf_laplace_cds2::fnpf_laplace_cds2(lexer *p)
{
    pbed = new fnpf_bed_update(p);

    gcval = 250;
    if(p->j_dir == 0)
        gcval = 150;

    if(p->A328 == 1 && p->N10 != 1 && p->mpirank == 0)
        cout << "A 328 1 needs REEFMG (N 10 1); sigma cross-derivatives stay explicit" << endl;
}

bool fnpf_laplace_cds2::stage_tol = false;

fnpf_laplace_cds2::~fnpf_laplace_cds2()
{
}

void fnpf_laplace_cds2::start_value(lexer *p, int kind, double c)
{
    if(kind == 1)
    {
        if(fn.empty())
        {
            fn.assign(size_t(p->imax) * size_t(p->jmax) * size_t(p->kmax + 2), 0.0);
            sv_dt = 0.0;
        }

        // no solution at t^n-1 in the first step (and the first step after a restart): f itself
        const double r = sv_dt > 0.0 ? c * p->dt / sv_dt : 0.0;

        sv_a = 1.0 + r;
        sv_b = -r;
        sv_store = true;
        sv_dt = p->dt;
    }

    if(kind == 2)
    {
        sv_a = 2.0;
        sv_b = -1.0;
        sv_store = false;
    }

    if(kind == 3)
    {
        sv_a = 0.5;
        sv_b = 0.5;
        sv_store = false;
    }

    sv_on = !fn.empty();
}

void fnpf_laplace_cds2::picard_bc(lexer *p, fdm_fnpf *c, ghostcell *pgc, double *f, fnpf_fsf *pf)
{
    pbed->bedbc_sig(p, c, pgc, f, pf);
    pgc->start7V(p, f, c->bc, gcval);
}

void fnpf_laplace_cds2::start(lexer *p, fdm_fnpf *c, ghostcell *pgc, solver *psolv, fnpf_fsf *pf, double *f, slice &Fifsf)
{
    p->poissoniter = 0;
    p->poissontime = 0.0;

    starttime = pgc->timer();

    // Single-pass assembly; column-constant factors are hoisted.
    const int sI = p->jmax * p->kmaxF;
    const int sJ = p->kmaxF;

    const int *const __restrict flag7 = p->flag7;
    const double *const __restrict sigx = p->sigx;
    const double *const __restrict sigy = p->sigy;
    const double *const __restrict sigxx = p->sigxx;
    const double *const __restrict Uin = c->Uin;
    const fnpf_body_bc body(p->X10 > 0 && c->FBF != nullptr, c->FBF, c->FBu, c->FBv, c->FBw, flag7);

    double *const __restrict Mp = c->M.p.data();
    double *const __restrict Mn = c->M.n.data();
    double *const __restrict Ms = c->M.s.data();
    double *const __restrict Mw = c->M.w.data();
    double *const __restrict Me = c->M.e.data();
    double *const __restrict Mt = c->M.t.data();
    double *const __restrict Mb = c->M.b.data();
    double *const __restrict rhs = c->rhsvec.V.data();

    const double ydir = p->y_dir;
    const double xdir = p->x_dir;

    // A328 1 (REEFMG, N 10 1): the mixed derivatives are assembled as
    // couplings nt..eb of the matrix wherever the neighbour is an unknown of
    // the solve, and REEFMG's BiCGStab multiplies with this full 15-point
    // (9-point in 2D) operator, preconditioned by the V-cycle on the 7-point
    // part. Only couplings to non-unknowns stay in rhs with the current f:
    // the free-surface node (Dirichlet, current stage), wall and dry
    // neighbours, and the slope part of the bed ghost cells.
    const bool mix = (p->A328 == 1 && p->N10 == 1);

    double *Xnt = 0, *Xnb = 0, *Xst = 0, *Xsb = 0, *Xwt = 0, *Xwb = 0, *Xet = 0, *Xeb = 0;

    if(mix)
    {
        const size_t nr = c->M.p.size();

        if(c->M.nt.size() != nr)
        {
            c->M.nt.assign(nr, 0.0);
            c->M.nb.assign(nr, 0.0);
            c->M.st.assign(nr, 0.0);
            c->M.sb.assign(nr, 0.0);
            c->M.wt.assign(nr, 0.0);
            c->M.wb.assign(nr, 0.0);
            c->M.et.assign(nr, 0.0);
            c->M.eb.assign(nr, 0.0);
        }

        Xnt = c->M.nt.data();
        Xnb = c->M.nb.data();
        Xst = c->M.st.data();
        Xsb = c->M.sb.data();
        Xwt = c->M.wt.data();
        Xwb = c->M.wb.data();
        Xet = c->M.et.data();
        Xeb = c->M.eb.data();
    }

    // The mixed derivatives 2*sigx*d2Fi/dxdsig (and y) are not in the 7-point
    // matrix but in rhs, evaluated with the current f. Without further
    // iterations they are those of the previous RK stage (or time step), a
    // lag of one stage: O(dt) and growing with the wave slope (sigx ~ Ex).
    // With A324>0 the assembly and solve are repeated (Picard) with the new
    // iterate until the change is below A325 times the change of the first
    // solve, at most A324 times. A324 0 is the previous behaviour.
    const int nouter = 1 + MAX(p->A324, 0);
    double dfirst = 0.0;

    // N 27: the operator of the regular columns for REEFMG's products with the exact operator, without
    // their stored rows (matrix_diag.h, fnpf_columns). The rows are assembled as before.
    matrix_diag::fnpf_columns &mf = c->M.mf;
    mf.on = false;
    const bool mfon = mf_setup(p, c, mix);

    if(nouter > 1 && int(fold.size()) != p->imax * p->jmax * (p->kmax + 2))
        fold.resize(p->imax * p->jmax * (p->kmax + 2));

    for(int qo = 0; qo < nouter; ++qo)
    {
        if(qo > 0)
        {
            // bed ghost cells and halos from the new iterate
            pbed->bedbc_sig(p, c, pgc, f, pf);
            pgc->start7V(p, f, c->bc, gcval);

            starttime = pgc->timer();
        }

        if(nouter > 1)
            FLOOP
        fold[FIJK] = f[FIJK];

        // A 430: the stage solves of RK3/RK4 with a tolerance relative to the right-hand side of the potential
        // without its mean surface value fm. REEFMG stops at |r| <= N 44 |b|, and b holds the surface potential
        // itself (-mt Fifsf in the top rows), so a constant in the potential (it grows in time with the mean of
        // the Bernoulli terms, and with a current) loosens the tolerance for the waves. The Laplace operator
        // maps a constant to zero: b - A fm is b of the potential Fi - fm, here bm, and the solve stops at
        // |r| <= A 430 |bm|.
        const bool reltol = (p->A430 > 0.0 && stage_tol && !assemble_only && p->A310 != 5 && p->N10 == 1);
        double fm = 0.0, sb = 0.0, sbm = 0.0;

        if(reltol)
        {
            double fs = 0.0;
            int nw = 0;

            SLICELOOP4
            if(p->wet[IJ] == 1)
            {
                fs += Fifsf(i, j);
                ++nw;
            }

            fs = pgc->globalsum(fs);
            nw = pgc->globalisum(nw);
            fm = nw > 0 ? fs / double(nw) : 0.0;
        }

        n = 0;
        ILOOP
        JLOOP
        {
            k = 0;
            const int c0 = FIJK;

            const int wP = p->wet[IJ];
            const int wS = p->wet[Im1J];
            const int wN = p->wet[Ip1J];
            const int wE = p->wet[IJm1];
            const int wW = p->wet[IJp1];
            const int bcS = c->bc(i - 1, j);
            const int bcN = c->bc(i + 1, j);

            const double dxn = 1.0 / (p->DXP[IP] * p->DXN[IP]);
            const double dxs = 1.0 / (p->DXP[IM1] * p->DXN[IP]);
            const double dyw = 1.0 / (p->DYP[JP] * p->DYN[JP]) * ydir;
            const double dye = 1.0 / (p->DYP[JM1] * p->DYN[JP]) * ydir;
            const double hxy = dxn + dxs + dyw + dye;

            const double dxc = p->DXP[IP] + p->DXP[IM1];
            const double dyc = p->DYP[JP] + p->DYP[JM1];

            const double sz = p->sigz[IJ];
            const double bx = c->Bx(i, j);
            const double by = c->By(i, j);

            // the sigma metrics of the column (without the 3D arrays, fnpf_sigma_col.h)
            fnpf_sigma_col col;

            if(sigx == nullptr || mfon)
                col.set(p, c, i, j);

            // N 27: a regular column (matrix_diag.h): wet with wet neighbours, every row k >= 1 the interior formula
            bool reg = mfon && wP == 1 && wS == 1 && wN == 1 && wE == 1 && wW == 1;
            int nreg = 0;
            double bed[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};  // the row k = 0: mp, mn, ms, mw, me, mt

            // the solver read no stored row of a regular column in the last solve (matrix_diag.h, norows): a
            // regular column gets its right-hand side and its column data (the bed row k = 0 in full), not
            // its rows. Whether the column is regular is known only after its rows; the same test on the
            // flags first (the rows' test below must agree: the row k = 0 checks it, rows k >= 1 of such a
            // column are the interior formula by the flags' test)
            bool norow = false;

            if(reg && mf.norows && mf.check == 0)
            {
                norow = true;

                for(int kk = 0; kk < p->knoz && norow; ++kk)
                {
                    k = kk;
                    const int q = c0 + kk;

                    if(p->flag4[IJK] <= 0 || flag7[q] <= 0 || body.body(q))
                        norow = false;

                    else if(kk > 0)
                    {
                        const bool sdry = (flag7[q - sI] < 0 || wS == 0);
                        const bool ndry = (flag7[q + sI] < 0 || wN == 0);
                        const bool top = (kk == p->knoz - 1);
                        const bool fs = (flag7[q + 2] < 0 && flag7[q + 1] > 0);

                        if(flag7[q - 1] < 0 || sdry || ndry || flag7[q - sJ] < 0 || flag7[q + sJ] < 0 || fs != top)
                            norow = false;
                    }
                }
            }

            KLOOP
            if(p->flag4[IJK] > 0)
            {
                const int q = c0 + k;

                // a regular column without its rows (norow), k >= 1: the right-hand side only, by the same
                // expressions as the full row below - such a row has no wall, bed, inflow or body term, its
                // neighbours are wet (oN = sI, ...), the free surface is above its top row and only there
                if(norow && k > 0)
                {
                    double sx, sy;

                    if(sigx != nullptr)
                    {
                        sx = sigx[q];
                        sy = sigy[q];
                    }
                    else
                    {
                        const double s = p->ZN[KP];
                        sx = col.sx(s);
                        sy = col.sy(s);
                    }
                    const double dzc = p->DZN[KP] + p->DZN[KM1];

                    double rv = 2.0 * sx * (f[q + sI + 1] - f[q - sI + 1] - f[q + sI - 1] + f[q - sI - 1]) / (dxc * dzc) + 2.0 * sy * (f[q + sJ + 1] - f[q - sJ + 1] - f[q + sJ - 1] + f[q - sJ - 1]) / (dyc * dzc) * ydir;
                    double sbm_row = 0.0;

                    // FSFBC
                    if(k == p->knoz - 1)
                    {
                        const double sxx = (sigx != nullptr) ? sigxx[q] : col.sxx(p->ZN[KP], sx, sy);
                        const double s2 = sx * sx + sy * sy + sz * sz;
                        const double mt = -(s2 / (p->DZP[KM1] * p->DZN[KP]) + sxx / dzc);
                        rv -= mt * f[q + 2];
                        sbm_row = mt * fm;
                    }

                    sb += rv * rv;
                    sbm += (rv + sbm_row) * (rv + sbm_row);

                    ++nreg;
                    rhs[n] = rv;
                    ++n;
                    continue;
                }

                if(wP == 1 && flag7[q] > 0 && !body.body(q))
                {
                    double sx, sy, sxx;

                    if(sigx != nullptr)
                    {
                        sx = sigx[q];
                        sy = sigy[q];
                        sxx = sigxx[q];
                    }
                    else
                    {
                        const double s = p->ZN[KP];
                        sx = col.sx(s);
                        sy = col.sy(s);
                        sxx = col.sxx(s, sx, sy);
                    }
                    const double s2 = sx * sx + sy * sy + sz * sz;
                    const double dzc = p->DZN[KP] + p->DZN[KM1];

                    double mp = hxy + (s2 / (p->DZP[KM1] * p->DZN[KP])) + (s2 / (p->DZP[KM1] * p->DZN[KM1]));
                    double mn = -dxn;
                    double ms = -dxs;
                    double mw = -dyw;
                    double me = -dye;
                    double mt = -(s2 / (p->DZP[KM1] * p->DZN[KP]) + sxx / dzc);
                    double mb = -(s2 / (p->DZP[KM1] * p->DZN[KM1]) - sxx / dzc);

                    // active beach (B99>2) at the north boundary replaces the x mixed
                    // term by its Uin form below
                    const bool xdrop = (p->B99 > 2 && flag7[q + sI] < 0 && bcN == 2 && p->A329 >= 1);

                    double rv;
                    double sbm_row = 0.0;  // A 430: the part of rv that a constant fm in the potential takes away
                    double cnt = 0.0, cnb = 0.0, cst = 0.0, csb = 0.0, cwt = 0.0, cwb = 0.0, cet = 0.0, ceb = 0.0;

                    // a dry column next to this one is a wall (its coupling goes to the diagonal below): the
                    // cross-derivative takes the mirror value there, the potential of this column, and not the
                    // potential of the dry column (0 on land, the value of the last wet step after drying),
                    // which would enter as a jump of the size of Fi
                    const int oN = wN == 1 ? sI : 0;
                    const int oS = wS == 1 ? sI : 0;
                    const int oW = wW == 1 ? sJ : 0;
                    const int oE = wE == 1 ? sJ : 0;

                    if(!mix)
                        rv = 2.0 * sx * (f[q + oN + 1] - f[q - oS + 1] - f[q + oN - 1] + f[q - oS - 1]) / (dxc * dzc) + 2.0 * sy * (f[q + oW + 1] - f[q - oE + 1] - f[q + oW - 1] + f[q - oE - 1]) / (dyc * dzc) * ydir;

                    else
                    {
                        // rhs term Mx(f): +cx at (i+1,k+1),(i-1,k-1), -cx at (i-1,k+1),(i+1,k-1)
                        const double cx = xdrop ? 0.0 : 2.0 * sx / (dxc * dzc);
                        const double cy = 2.0 * sy / (dyc * dzc) * ydir;
                        const int kt = k + 1, kb = k - 1;

                        rv = 0.0;

                        // neighbour q+off at level kn in column with wet flag wc is an unknown
                        auto unk = [&](int qq, int kn, int wc)
                        { return kn >= 0 && kn < p->knoz && flag7[qq] > 0 && wc == 1; };

                        // top neighbours: unknown or surface/wall (explicit)
                        if(unk(q + sI + 1, kt, wN))
                            cnt = -cx;
                        else
                            rv += cx * f[q + oN + 1];
                        if(unk(q - sI + 1, kt, wS))
                            cst = cx;
                        else
                            rv -= cx * f[q - oS + 1];
                        if(unk(q + sJ + 1, kt, wW))
                            cwt = -cy;
                        else
                            rv += cy * f[q + oW + 1];
                        if(unk(q - sJ + 1, kt, wE))
                            cet = cy;
                        else
                            rv -= cy * f[q - oE + 1];

                        // bottom neighbours; at k=0 the bed ghost is f(k=0) of that column
                        // plus the slope part, so f(k=0) goes into the n/s/w/e coupling
                        if(unk(q + sI - 1, kb, wN))
                            cnb = cx;
                        else if(k == 0 && unk(q + sI, k, wN))
                        {
                            mn += cx;
                            rv -= cx * (f[q + sI - 1] - f[q + sI]);
                        }
                        else
                            rv -= cx * f[q + oN - 1];

                        if(unk(q - sI - 1, kb, wS))
                            csb = -cx;
                        else if(k == 0 && unk(q - sI, k, wS))
                        {
                            ms -= cx;
                            rv += cx * (f[q - sI - 1] - f[q - sI]);
                        }
                        else
                            rv += cx * f[q - oS - 1];

                        if(unk(q + sJ - 1, kb, wW))
                            cwb = cy;
                        else if(k == 0 && unk(q + sJ, k, wW))
                        {
                            mw += cy;
                            rv -= cy * (f[q + sJ - 1] - f[q + sJ]);
                        }
                        else
                            rv -= cy * f[q + oW - 1];

                        if(unk(q - sJ - 1, kb, wE))
                            ceb = -cy;
                        else if(k == 0 && unk(q - sJ, k, wE))
                        {
                            me -= cy;
                            rv += cy * (f[q - sJ - 1] - f[q - sJ]);
                        }
                        else
                            rv += cy * f[q - oE - 1];
                    }

                    // KBEDBC
                    if(flag7[q - 1] < 0)
                    {
                        const double ab = mb;
                        denom = sz + bx * sx + by * sy;

                        mn += ab * 2.0 * p->DZN[KP] * bx / (denom * dxc);
                        ms += -ab * 2.0 * p->DZN[KP] * bx / (denom * dxc);

                        mw += ab * 2.0 * p->DZN[KP] * by / (denom * dyc);
                        me += -ab * 2.0 * p->DZN[KP] * by / (denom * dyc);

                        mt += ab;
                        mb = 0.0;
                    }

                    body.faces(q, sI, sJ, p->DXP[IM1], p->DXP[IP], p->DYP[JM1], p->DYP[JP], p->DZN[KP], p->DZN[KM1], sz,
                               mp, ms, mn, me, mw, mt, mb, rv);

                    // south
                    const bool sdry = (flag7[q - sI] < 0 || wS == 0);

                    if(p->B98 <= 2)
                        if(sdry)
                        {
                            mp += ms;
                            ms = 0.0;
                        }

                    if(p->B98 > 2)
                    {
                        if(sdry && bcS == 0)
                        {
                            mp += ms;
                            ms = 0.0;
                        }

                        if(flag7[q - sI] < 0 && bcS == 1 && p->A329 == 1)
                        {
                            rv += ms * Uin[q - sI] * p->DXP[IM1];
                            mp += ms;
                            ms = 0.0;
                        }

                        if(flag7[q - sI] < 0 && bcS == 1 && p->A329 >= 2)
                        {
                            denom = -1.5 * p->XP[IM1] + 2.0 * p->XP[IP] - 0.5 * p->XP[IP1];

                            rv += (2.0 / 3.0) * ms * Uin[q - sI] * denom;
                            mp += (4.0 / 3.0) * ms;
                            mn -= (1.0 / 3.0) * ms;
                            ms = 0.0;
                        }
                    }

                    // north
                    const bool ndry = (flag7[q + sI] < 0 || wN == 0);

                    if(p->B99 <= 2)
                        if(ndry)
                        {
                            mp += mn;
                            mn = 0.0;
                        }

                    if(p->B99 > 2)
                    {
                        if(ndry && bcN == 0)
                        {
                            mp += mn;
                            mn = 0.0;
                        }

                        if(flag7[q + sI] < 0 && bcN == 2 && p->A329 == 1)
                        {
                            if(!mix)
                                rv -= 2.0 * sx * (f[q + sI + 1] - f[q - sI + 1] - f[q + sI - 1] + f[q - sI - 1]) / (dxc * dzc) * xdir;

                            rv += 2.0 * sx * (Uin[q + sI + 1] - Uin[q + sI - 1]) / (dzc)*xdir;

                            rv -= mn * Uin[q + sI] * p->DXP[IP1];
                            mp += mn;
                            mn = 0.0;
                        }

                        if(flag7[q + sI] < 0 && bcN == 2 && p->A329 >= 2)
                        {
                            if(!mix)
                                rv -= 2.0 * sx * (f[q + sI + 1] - f[q - sI + 1] - f[q + sI - 1] + f[q - sI - 1]) / (dxc * dzc) * xdir;

                            rv += 2.0 * sx * (Uin[q + sI + 1] - Uin[q + sI - 1]) / (dzc)*xdir;

                            denom = -0.5 * p->XP[IM1] + 2.0 * p->XP[IP] - 1.5 * p->XP[IP1];

                            rv += (2.0 / 3.0) * mn * Uin[q + sI] * denom;
                            mp += (4.0 / 3.0) * mn;
                            ms -= (1.0 / 3.0) * mn;
                            mn = 0.0;
                        }
                    }

                    // east
                    if(flag7[q - sJ] < 0 || wE == 0)
                    {
                        mp += me;
                        me = 0.0;
                    }

                    // west
                    if(flag7[q + sJ] < 0 || wW == 0)
                    {
                        mp += mw;
                        mw = 0.0;
                    }

                    // FSFBC
                    if(flag7[q + 2] < 0 && flag7[q + 1] > 0)
                    {
                        rv -= mt * f[q + 2];
                        sbm_row = mt * fm;
                        if(mtsurf != nullptr)
                            mtsurf[n] = mt;
                        mt = 0.0;
                    }

                    sb += rv * rv;
                    sbm += (rv + sbm_row) * (rv + sbm_row);

                    // N 27: the row is the interior formula (k >= 1): no bed, no wall, inflow or dry neighbour,
                    // the free surface above the top row and only there
                    if(reg)
                    {
                        ++nreg;

                        const bool top = (k == p->knoz - 1);
                        const bool fs = (flag7[q + 2] < 0 && flag7[q + 1] > 0);

                        if(k > 0)
                            if(flag7[q - 1] < 0 || sdry || ndry || flag7[q - sJ] < 0 || flag7[q + sJ] < 0 || fs != top)
                                reg = false;
                    }

                    if(!norow)
                    {
                        Mp[n] = mp;
                        Mn[n] = mn;
                        Ms[n] = ms;
                        Mw[n] = mw;
                        Me[n] = me;
                        Mt[n] = mt;
                        Mb[n] = mb;
                    }
                    rhs[n] = rv;

                    if(reg && k == 0)
                    {
                        bed[0] = mp;
                        bed[1] = mn;
                        bed[2] = ms;
                        bed[3] = mw;
                        bed[4] = me;
                        bed[5] = mt;
                    }

                    if(mix)
                    {
                        Xnt[n] = cnt;
                        Xnb[n] = cnb;
                        Xst[n] = cst;
                        Xsb[n] = csb;
                        Xwt[n] = cwt;
                        Xwb[n] = cwb;
                        Xet[n] = cet;
                        Xeb[n] = ceb;
                    }
                }

                else if(wP == 1 && flag7[q] > 0)  // resolved-body node: keep its value
                {
                    reg = false;

                    Mp[n] = 1.0;
                    Mn[n] = Ms[n] = Mw[n] = Me[n] = Mt[n] = Mb[n] = 0.0;
                    rhs[n] = f[q];
                    sb += f[q] * f[q];
                    sbm += (f[q] - fm) * (f[q] - fm);

                    if(mix)
                    {
                        Xnt[n] = Xnb[n] = Xst[n] = Xsb[n] = 0.0;
                        Xwt[n] = Xwb[n] = Xet[n] = Xeb[n] = 0.0;
                    }
                }

                else if(wP == 0 || flag7[q] < 0)
                {
                    reg = false;
                    Mp[n] = 1.0;
                    Mn[n] = 0.0;
                    Ms[n] = 0.0;
                    Mw[n] = 0.0;
                    Me[n] = 0.0;
                    Mt[n] = 0.0;
                    Mb[n] = 0.0;
                    rhs[n] = 0.0;

                    // mesh refinement (assemble_only): a dry column keeps its Fi, as in REEFMG, which
                    // leaves the dry columns out of the solve. Fi=0 there would enter the explicit sigma
                    // cross-derivative of the wet front column next to it as a jump of the size of Fi
                    if(assemble_only && wP == 0 && flag7[q] > 0)
                        rhs[n] = f[q];

                    if(mix)
                    {
                        Xnt[n] = Xnb[n] = Xst[n] = Xsb[n] = 0.0;
                        Xwt[n] = Xwb[n] = Xet[n] = Xeb[n] = 0.0;
                    }
                }

                ++n;
            }

            // N 27: the column's operator (matrix_diag.h, fnpf_columns)
            if(mfon)
            {
                const size_t ic = size_t(i) * size_t(p->knoy) + size_t(j);

                reg = reg && nreg == p->knoz;
                mf.reg[ic] = reg ? 1 : 0;

                // the flags' test and the rows' test must agree (no row of a column left out that the solver reads)
                if(norow && !reg)
                {
                    cout << "fnpf_laplace_cds2 (N 27): column " << i << " " << j << " regular by its flags, not by its rows" << endl;
                    MPI_Abort(MPI_COMM_WORLD, 1);
                }

                if(reg)
                {
                    typedef matrix_diag::fnpf_columns F;
                    double *cc = &mf.col[ic * F::NC];

                    // s2 = sx^2 + sy^2 + sz^2 and sxx (fnpf_sigma_col) as polynomials in s: sx = bxW - s ux
                    const double ux = col.bxW + col.exW;
                    const double uy = col.byW + col.eyW;
                    const double W = col.W, W2 = col.W2;

                    cc[F::mn] = -dxn;
                    cc[F::ms] = -dxs;
                    cc[F::mw] = -dyw;
                    cc[F::me] = -dye;
                    cc[F::hxy] = hxy;
                    cc[F::g] = col.bxW * col.bxW + col.byW * col.byW + sz * sz;
                    cc[F::d] = -2.0 * (col.bxW * ux + col.byW * uy);
                    cc[F::e] = ux * ux + uy * uy;
                    cc[F::a] = (col.tbx + col.tby) / W - (col.bxW * col.sbex + col.byW * col.sbey) / W - (col.bex + col.bey) / W2;
                    cc[F::b] = -(col.tbx + col.tby + col.tex + col.tey) / W + (ux * col.sbex + uy * col.sbey) / W + 2.0 * (col.bex + col.bey) / W2;
                    cc[F::p0] = bed[0];
                    cc[F::n0] = bed[1];
                    cc[F::s0] = bed[2];
                    cc[F::w0] = bed[3];
                    cc[F::e0] = bed[4];
                    cc[F::t0] = bed[5];
                }
            }
        }

        if(mfon)
            mf.on = true;

        // A 320 2: fourth-order horizontal derivatives (RK3 / RK4 stage solves; not with mesh refinement (also not
        // the level-0 solves of its sub-cycling: the patches are cds2) or bodies)
        const bool o4 = (p->A320 == 2 && stage_tol && !assemble_only && p->X10 == 0 && p->G1 == 0 && p->amr_patch == 0);

        if(o4)
            o4_rhs(p, c, f, rhs);

        // mesh refinement: the rows are solved together with those of the patches (fnpf_amr)
        if(assemble_only)
        {
            sv_on = false;
            return;
        }

        endtime = pgc->timer();

        // A 430: N 44 of this solve such that |r| <= A 430 |bm| (still water: bm = 0, the solve to round-off)
        const double tol0 = p->N44;

        if(reltol)
        {
            sb = pgc->globalsum(sb);
            sbm = pgc->globalsum(sbm);

            p->N44 = sb > 0.0 ? MAX(p->A430 * sqrt(sbm / sb), 1.0e-12) : tol0;
        }

        // A 321: the start value of this solve at the unknowns (the rows of the assembly), fn = f at t^n
        if(sv_on)
        {
            double *const __restrict fr = fn.data();
            const int knoz = p->knoz;

            ILOOP
            JLOOP
            {
                k = 0;
                const int c0 = FIJK;
                const bool wetcol = (p->wet[IJ] == 1);

                for(int kk = 0; kk < knoz; ++kk)
                {
                    const int q = c0 + kk;
                    const double fq = f[q];

                    if(wetcol && flag7[q] > 0)
                        f[q] = sv_a * fq + sv_b * fr[q];

                    if(sv_store)
                        fr[q] = fq;
                }

                // A 320 2 reads the ghost node below the bed as well
                if(sv_store && o4)
                    fr[c0 - 1] = f[c0 - 1];
            }

            // A 320 2: the halo columns of f at t^n (two on each side), for the fourth-order stencils at the
            // partition and domain boundaries
            if(sv_store && o4)
            {
                const int jlo = p->j_dir == 1 ? -2 : 0;
                const int jhi = p->j_dir == 1 ? p->knoy + 2 : p->knoy;

                for(i = -2; i < p->knox + 2; ++i)
                    for(j = jlo; j < jhi; ++j)
                        if(i < 0 || i >= p->knox || j < 0 || j >= p->knoy)
                        {
                            k = 0;
                            const int c0 = FIJK;

                            for(int kk = -1; kk < knoz; ++kk)
                                fr[c0 + kk] = f[c0 + kk];
                        }
            }

            sv_on = false;
        }

        starttime = pgc->timer();
        psolv->startF(p, pgc, f, c->rhsvec, c->M, 8);
        endtime = pgc->timer();

        p->N44 = tol0;

        p->poissoniter += p->solveriter;
        p->poissontime += endtime - starttime;

        if(nouter > 1)
        {
            double dmax = 0.0;

            FLOOP
            dmax = MAX(dmax, fabs(f[FIJK] - fold[FIJK]));

            dmax = pgc->globalmax(dmax);

            if(qo == 0)
                dfirst = dmax;

            if(qo > 0 && dmax <= p->A325 * dfirst)
                break;
        }
    }

    p->laplacetime += p->poissontime;

    if(p->mpirank == 0 && (p->count % p->P12 == 0) && !solver_print_quiet())
    {
        cout << "Fi_iter: " << p->poissoniter;
        cout << "  Fi_time: " << setprecision(3) << p->poissontime << endl;
    }
}

// N 27: whether the regular columns get their operator (matrix_diag.h, fnpf_columns) in this assembly, and the
// per-row factors. The first version: the 7-point operator of a plain 3D basin; anything else keeps the stored
// rows (one line in the log).
bool fnpf_laplace_cds2::mf_setup(lexer *p, fdm_fnpf *c, bool mix)
{
    if(p->N27 < 1)
        return false;

    const char *why = nullptr;

    if(p->N10 != 1)
        why = "REEFMG only (N 10 1)";
    else if(p->N14 != 32)
        why = "the V-cycle in single precision only (N 14 32)";
    else if(mix)
        why = "the 7-point operator only (A 328 0)";
    else if(assemble_only)
        why = "no mesh refinement (G 1)";
    else if(p->j_dir == 0)
        why = "3D only";
    else if(p->X10 > 0 && c->FBF != nullptr)
        why = "no resolved bodies (X 10)";
    else if(mtsurf != nullptr || p->A310 == 5)
        why = "no theta-Robin (A 310 5)";
    else if(p->A324 > 0)
        why = "no Picard passes (A 324)";
    else if(p->periodic1 > 0 || p->periodic2 > 0 || p->periodic3 > 0)
        why = "no periodic sides";

    if(why != nullptr)
    {
        if(!mf_told && p->mpirank == 0)
            cout << "N 27 " << p->N27 << ": the stored rows are used: " << why << endl;

        mf_told = true;
        return false;
    }

    matrix_diag::fnpf_columns &mf = c->M.mf;
    const int nz = p->knoz;
    const size_t ncol = size_t(p->knox) * size_t(p->knoy);

    mf.nz = nz;
    mf.ny = p->knoy;
    mf.check = (p->N27 == 2) ? 1 : 0;

    if(mf.col.size() != ncol * matrix_diag::fnpf_columns::NC)
    {
        mf.col.assign(ncol * matrix_diag::fnpf_columns::NC, 0.0);
        mf.reg.assign(ncol, 0);
    }

    // per row k: s, A_k, B_k, C_k, each nz long
    mf.lay.assign(4 * size_t(nz), 0.0);

    for(k = 0; k < nz; ++k)
    {
        mf.lay[k] = p->ZN[KP];
        mf.lay[nz + k] = 1.0 / (p->DZP[KM1] * p->DZN[KP]);
        mf.lay[2 * nz + k] = 1.0 / (p->DZP[KM1] * p->DZN[KM1]);
        mf.lay[3 * nz + k] = 1.0 / (p->DZN[KP] + p->DZN[KM1]);
    }

    if(!mf_told && p->mpirank == 0)
        cout << "N 27 " << p->N27 << ": REEFMG's products with the exact operator matrix-free in the regular columns"
             << (p->N27 == 2 ? ", compared with the stored rows in every solve" : "") << endl;

    mf_told = true;
    return true;
}
