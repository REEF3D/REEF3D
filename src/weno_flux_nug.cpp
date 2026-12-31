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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include "weno_flux_nug.h"
#include "fdm.h"
#include "flux_face_CDS2.h"
#include "flux_face_CDS2_2D.h"
#include "flux_face_CDS2_vrans.h"
#include "flux_face_CDS2_vrans_2D.h"
#include "flux_face_FOU.h"
#include "flux_face_FOU_2D.h"
#include "flux_face_FOU_vrans.h"
#include "flux_face_FOU_vrans_2D.h"
#include "lexer.h"

weno_flux_nug::weno_flux_nug(lexer *p) : weno_nug_func(p)
{
    if(p->j_dir == 0)
    {
        if(p->B200 == 0)
        {
            if(p->D11 == 1)
                pflux = new flux_face_FOU_2D(p);

            if(p->D11 == 2)
                pflux = new flux_face_CDS2_2D(p);
        }

        if(p->B200 >= 1 || p->S10 == 2)
        {
            if(p->D11 == 1)
                pflux = new flux_face_FOU_vrans_2D(p);

            if(p->D11 == 2)
                pflux = new flux_face_CDS2_vrans_2D(p);
        }
    }

    if(p->j_dir == 1)
    {
        if(p->B200 == 0)
        {
            if(p->D11 == 1)
                pflux = new flux_face_FOU(p);

            if(p->D11 == 2)
                pflux = new flux_face_CDS2(p);
        }

        if(p->B200 >= 1 || p->S10 == 2)
        {
            if(p->D11 == 1)
                pflux = new flux_face_FOU_vrans(p);

            if(p->D11 == 2)
                pflux = new flux_face_CDS2_vrans(p);
        }
    }
}

weno_flux_nug::~weno_flux_nug()
{
}

void weno_flux_nug::start(lexer *p, fdm *a, field &b, int ipol, field &uvel, field &vvel, field &wvel)
{
    uf = vf = wf = 0;
    cache_reset(p);

    if(ipol == 1)
    {
        uf = 1;
        ULOOP
        a->F(i, j, k) += aij(p, a, b, 1, uvel, vvel, wvel, p->DXP, p->DYN, p->DZN);
    }

    if(p->j_dir == 1)
        if(ipol == 2)
        {
            vf = 1;
            VLOOP
            a->G(i, j, k) += aij(p, a, b, 2, uvel, vvel, wvel, p->DXN, p->DYP, p->DZN);
        }

    if(ipol == 3)
    {
        wf = 1;
        WLOOP
        a->H(i, j, k) += aij(p, a, b, 3, uvel, vvel, wvel, p->DXN, p->DYN, p->DZP);
    }

    if(ipol == 4)
        LOOP
            a->L(i, j, k) += aij(p, a, b, 4, uvel, vvel, wvel, p->DXN, p->DYN, p->DZN);

    if(ipol == 5)
        LOOP
            a->L(i, j, k) += aij(p, a, b, 5, uvel, vvel, wvel, p->DXN, p->DYN, p->DZN);
}

double weno_flux_nug::face_value(lexer *p, fdm *a, field &b, field &vel, int d, int ii, int jj, int kk, double vel_face)
{
    uf = vf = wf = 0;
    i = ii;
    j = jj;
    k = kk;
    if(d == 0)
        return fx(p, a, b, vel, 4, vel_face);
    if(d == 1)
        return fy(p, a, b, vel, 4, vel_face);
    return fz(p, a, b, vel, 4, vel_face);
}

namespace {
// The face value at the upper face of the cell at F in the direction of stride st for the face
// velocity advec: fx, fy, fz below on local variables (weno5_nug of weno_nug_func.h), bitwise the same.
inline __attribute__((always_inline)) double face5(const double *const F, const long st, const double advec,
                                                   double *const *const qf, const double *const cf, double *const *const isf,
                                                   const double psi, const double epsilon, const int wtype, const double teno_ct)
{
    if(advec > 0.0)
        return weno5_nug(qf, cf, isf, 0, F[-2 * st], F[-st], F[0], F[st], F[2 * st], psi, epsilon, wtype, teno_ct);

    if(advec < 0.0)
        return weno5_nug(qf, cf, isf, 3, F[-st], F[0], F[st], F[2 * st], F[3 * st], psi, epsilon, wtype, teno_ct);

    return 0.0;
}
}  // namespace

void weno_flux_nug::cache_reset(lexer *p)
{
    const size_t np = (size_t)p->jmax * p->kmax, nl = (size_t)p->kmax;
    cx_q.assign(np, -1);
    cx_v.resize(np);
    cx_f.resize(np);
    cy_q.assign(nl, -1);
    cy_v.resize(nl);
    cy_f.resize(nl);
    cz_q = -1;
    cz_v = cz_f = 0.0;
}

// The convective term of the cell.  Each face value is the former fx, fy, fz (kept below for
// face_value); the value at a lower face is taken from the neighbour that computed it for the same
// face velocity (the value depends on the field, the index and the sign of the velocity only).
double weno_flux_nug::aij(lexer *p, fdm *a, field &b, int ipol, field &uvel, field &vvel, field &wvel, double *DX, double *DY, double *DZ)
{
    pflux->u_flux(a, ipol, uvel, ivel1, ivel2);
    pflux->v_flux(a, ipol, vvel, jvel1, jvel2);
    pflux->w_flux(a, ipol, wvel, kvel1, kvel2);

    const long sI = (long)p->jmax * p->kmax, sJ = p->kmax;
    const long q = IJK;
    const double *const B = b.V + q;
    const long nk = q % sJ;  // place in the line
    const long np = q % sI;  // place in the plane

    fv1 = fv2 = 0.0;

    // x
    if(cx_q[np] == q - sI && cx_v[np] == ivel1)
        fu1 = cx_f[np];
    else
        fu1 = face5(B - sI, sI, ivel1, qfx[IM1][uf], cfx[IM1][uf], isfx[IM1][uf], psi, epsilon, wtype, teno_ct);

    fu2 = face5(B, sI, ivel2, qfx[IP][uf], cfx[IP][uf], isfx[IP][uf], psi, epsilon, wtype, teno_ct);

    cx_q[np] = q;
    cx_v[np] = ivel2;
    cx_f[np] = fu2;

    // y
    if(p->j_dir == 1)
    {
        if(cy_q[nk] == q - sJ && cy_v[nk] == jvel1)
            fv1 = cy_f[nk];
        else
            fv1 = face5(B - sJ, sJ, jvel1, qfy[JM1][vf], cfy[JM1][vf], isfy[JM1][vf], psi, epsilon, wtype, teno_ct);

        fv2 = face5(B, sJ, jvel2, qfy[JP][vf], cfy[JP][vf], isfy[JP][vf], psi, epsilon, wtype, teno_ct);

        cy_q[nk] = q;
        cy_v[nk] = jvel2;
        cy_f[nk] = fv2;
    }

    // z
    if(cz_q == q - 1 && cz_v == kvel1)
        fw1 = cz_f;
    else
        fw1 = face5(B - 1, 1, kvel1, qfz[KM1][wf], cfz[KM1][wf], isfz[KM1][wf], psi, epsilon, wtype, teno_ct);

    fw2 = face5(B, 1, kvel2, qfz[KP][wf], cfz[KP][wf], isfz[KP][wf], psi, epsilon, wtype, teno_ct);

    cz_q = q;
    cz_v = kvel2;
    cz_f = fw2;

    L = -((ivel2 * fu2 - ivel1 * fu1) / DX[IP]) - ((jvel2 * fv2 - jvel1 * fv1) / DY[JP]) - ((kvel2 * fw2 - kvel1 * fw1) / DZ[KP]);

    return L;
}

double weno_flux_nug::fx(lexer *p, fdm *a, field &b, field &uvel, int ipol, double advec)
{
    grad = 0.0;

    if(advec > 0.0)
    {
        iqmin(p, b, uvel, ipol);
        is_min_x();
        weight_min_x();

        grad = w1x * (q4 + qfx[IP][uf][0][0] * (q3 - q4) - qfx[IP][uf][0][1] * (q5 - q4))

               + w2x * (q3 + qfx[IP][uf][1][0] * (q4 - q3) - qfx[IP][uf][1][1] * (q2 - q3))

               + w3x * (q2 + qfx[IP][uf][2][0] * (q1 - q2) + qfx[IP][uf][2][1] * (q3 - q2));
    }

    if(advec < 0.0)
    {
        iqmax(p, b, uvel, ipol);
        is_max_x();
        weight_max_x();

        grad = w1x * (q4 + qfx[IP][uf][3][0] * (q3 - q4) + qfx[IP][uf][3][1] * (q5 - q4))

               + w2x * (q3 + qfx[IP][uf][4][0] * (q2 - q3) - qfx[IP][uf][4][1] * (q4 - q3))

               + w3x * (q2 + qfx[IP][uf][5][0] * (q3 - q2) - qfx[IP][uf][5][1] * (q1 - q2));
    }

    return grad;
}

double weno_flux_nug::fy(lexer *p, fdm *a, field &b, field &vvel, int ipol, double advec)
{
    grad = 0.0;

    if(advec > 0.0)
    {
        jqmin(p, b, vvel, ipol);
        is_min_y();
        weight_min_y();

        grad = w1y * (q4 + qfy[JP][vf][0][0] * (q3 - q4) - qfy[JP][vf][0][1] * (q5 - q4))

               + w2y * (q3 + qfy[JP][vf][1][0] * (q4 - q3) - qfy[JP][vf][1][1] * (q2 - q3))

               + w3y * (q2 + qfy[JP][vf][2][0] * (q1 - q2) + qfy[JP][vf][2][1] * (q3 - q2));
    }

    if(advec < 0.0)
    {
        jqmax(p, b, vvel, ipol);
        is_max_y();
        weight_max_y();

        grad = w1y * (q4 + qfy[JP][vf][3][0] * (q3 - q4) + qfy[JP][vf][3][1] * (q5 - q4))

               + w2y * (q3 + qfy[JP][vf][4][0] * (q2 - q3) - qfy[JP][vf][4][1] * (q4 - q3))

               + w3y * (q2 + qfy[JP][vf][5][0] * (q3 - q2) - qfy[JP][vf][5][1] * (q1 - q2));
    }

    return grad;
}

double weno_flux_nug::fz(lexer *p, fdm *a, field &b, field &wvel, int ipol, double advec)
{
    grad = 0.0;

    if(advec > 0.0)
    {
        kqmin(p, b, wvel, ipol);
        is_min_z();
        weight_min_z();

        grad = w1z * (q4 + qfz[KP][wf][0][0] * (q3 - q4) - qfz[KP][wf][0][1] * (q5 - q4))

               + w2z * (q3 + qfz[KP][wf][1][0] * (q4 - q3) - qfz[KP][wf][1][1] * (q2 - q3))

               + w3z * (q2 + qfz[KP][wf][2][0] * (q1 - q2) + qfz[KP][wf][2][1] * (q3 - q2));
    }

    if(advec < 0.0)
    {
        kqmax(p, b, wvel, ipol);
        is_max_z();
        weight_max_z();

        grad = w1z * (q4 + qfz[KP][wf][3][0] * (q3 - q4) + qfz[KP][wf][3][1] * (q5 - q4))

               + w2z * (q3 + qfz[KP][wf][4][0] * (q2 - q3) - qfz[KP][wf][4][1] * (q4 - q3))

               + w3z * (q2 + qfz[KP][wf][5][0] * (q3 - q2) - qfz[KP][wf][5][1] * (q1 - q2));
    }

    return grad;
}

void weno_flux_nug::iqmin(lexer *p, field &f, field &uvel, int ipol)
{
    q1 = f.V[Im2JK];
    q2 = f.V[Im1JK];
    q3 = f.V[IJK];
    q4 = f.V[Ip1JK];
    q5 = f.V[Ip2JK];
}

void weno_flux_nug::jqmin(lexer *p, field &f, field &vvel, int ipol)
{
    q1 = f.V[IJm2K];
    q2 = f.V[IJm1K];
    q3 = f.V[IJK];
    q4 = f.V[IJp1K];
    q5 = f.V[IJp2K];
}

void weno_flux_nug::kqmin(lexer *p, field &f, field &wvel, int ipol)
{
    q1 = f.V[IJKm2];
    q2 = f.V[IJKm1];
    q3 = f.V[IJK];
    q4 = f.V[IJKp1];
    q5 = f.V[IJKp2];
}

void weno_flux_nug::iqmax(lexer *p, field &f, field &uvel, int ipol)
{
    q1 = f.V[Im1JK];
    q2 = f.V[IJK];
    q3 = f.V[Ip1JK];
    q4 = f.V[Ip2JK];
    q5 = f.V[Ip3JK];
}

void weno_flux_nug::jqmax(lexer *p, field &f, field &vvel, int ipol)
{
    q1 = f.V[IJm1K];
    q2 = f.V[IJK];
    q3 = f.V[IJp1K];
    q4 = f.V[IJp2K];
    q5 = f.V[IJp3K];
}

void weno_flux_nug::kqmax(lexer *p, field &f, field &wvel, int ipol)
{
    q1 = f.V[IJKm1];
    q2 = f.V[IJK];
    q3 = f.V[IJKp1];
    q4 = f.V[IJKp2];
    q5 = f.V[IJKp3];
}

