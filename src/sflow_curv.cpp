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

#include "sflow_curv.h"
#include "fdm2D.h"
#include "lexer.h"
#include "patchBC_codes.h"
#include "sediment_curv.h"
#include "slice.h"
#include <cmath>

void sflow_curv::normal(lexer *p, int dir, int ii, int jj, double &nx, double &ny, double &len)
{
    const int q = (ii - p->imin) * p->jmax + (jj - p->jmin);

    len = (dir == 1) ? p->LEN1[q] : p->LEN2[q];

    if(len > 0.0)
    {
        nx = ((dir == 1) ? p->SX1[q] : p->SX2[q]) / len;
        ny = ((dir == 1) ? p->SY1[q] : p->SY2[q]) / len;
    }

    else
    {
        nx = (dir == 1) ? 1.0 : 0.0;
        ny = (dir == 1) ? 0.0 : 1.0;
    }
}

void sflow_curv::check(lexer *p)
{
    int bad = 0;

    auto refuse = [&](bool cond, const char *what)
    {
        if(cond)
        {
            if(p->mpirank == 0)
                cout << "!!! curvilinear grid (G 50): " << what << " is not available yet !!!" << endl;
            ++bad;
        }
    };

    refuse(p->j_dir != 1, "a 1D grid (j_dir 0)");
    // horizontal diffusion explicit (A 212 1, sflow_ediff::curv_stress) or implicit (A 212 2, sflow_idiff::curv_diff:
    // the orthogonal part of the normal stress implicit, the rest deferred) with W 2 and the eddy viscosity of
    // A 260 1 k-epsilon, 2 k-omega (convection and diffusion of k, eps / omega on the faces of the logical grid,
    // sflow_turb_io::curv_convection / curv_diffusion), 3 mixing length, 4 parabolic (A 212 1)
    refuse(p->A212 == 2 && (p->A260 == 3 || p->A260 == 4), "the algebraic eddy viscosity A 260 3/4 with the implicit diffusion A 212 2 (use A 212 1)");
    refuse(p->A246 == 4, "the breaking model with crest tracking A 246 4 (Cartesian grids; use A 246 1/2)");
    refuse(p->B98 >= 1 || p->B90 >= 1, "wave generation and absorption (B 90, B 98)");
    // patch boundary conditions (B 440-442): the face centres from the nodes, the inlet velocity along the face
    // normal (patchBC_2D::curv_velocity), the patch faces in flux_bc and in the semi-implicit bc_setup
    // 6DOF (P5c): prescribed bodies (X 10 2) and the ship pressure patch (X 10 3) with the waterline level set of
    // 6DOF_obj_ray2D_curv.cpp
    // REEF3D::SEASTATE: the remote waves (A 750 2) map at the physical cell centres (seastate_coupling_grids.cpp); the
    // in-process waves would run on the logical box
    refuse(p->A750 == 1, "the in-process SEASTATE coupling (A 750 1; the remote waves A 750 2 are)");
    refuse(p->I11 == 1, "the potential flow initialisation (I 11)");

    sediment_curv::check(p);

    if(bad > 0)
        exit(1);
}

// normal velocity at the faces: Us/Un from (Us,Vs)/(Un,Vn), Ve/Vw from (Ue,Ve)/(Uw,Vw)
void sflow_curv::normal_velocities(lexer *p, fdm2D *b)
{
    double nx, ny, len;

    SLICELOOP1
    {
        normal(p, 1, i, j, nx, ny, len);
        b->Us(i, j) = b->Us(i, j) * nx + b->Vs(i, j) * ny;
        b->Un(i, j) = b->Un(i, j) * nx + b->Vn(i, j) * ny;
    }

    SLICELOOP2
    {
        normal(p, 2, i, j, nx, ny, len);
        b->Ve(i, j) = b->Ue(i, j) * nx + b->Ve(i, j) * ny;
        b->Vw(i, j) = b->Uw(i, j) * nx + b->Vw(i, j) * ny;
    }
}

void sflow_curv::flux(lexer *p, fdm2D *b, int ipol)
{
    const double g = fabs(p->W22);
    double nx, ny, len, Ps, Pn;

    // X 402 1: pre-balanced form with the pressure-head surface zeta = eta - ps and the depth below it
    // d + ps (ps: face mean of the hull pressure head b->pbh), as sflow_flux_build_f
    const double wb = (p->X10 == 3 && p->X402 == 1) ? 1.0 : 0.0;
    double ps, zs, zn;

    // i-faces (normal velocity in Us/Un)
    SLICELOOP1
    {
        normal(p, 1, i, j, nx, ny, len);

        ps = wb * 0.5 * (b->pbh(i, j) + b->pbh(i + 1, j));
        zs = b->ETAs(i, j) - ps;
        zn = b->ETAn(i, j) - ps;
        Ps = 0.5 * g * zs * zs + g * zs * (b->dfx(i, j) + ps);
        Pn = 0.5 * g * zn * zn + g * zn * (b->dfx(i, j) + ps);

        if(ipol == 1)
        {
            b->Fs(i, j) = b->UHs(i, j) * b->Us(i, j) + Ps * nx;
            b->Fn(i, j) = b->UHn(i, j) * b->Un(i, j) + Pn * nx;
        }

        if(ipol == 2)
        {
            b->Fs(i, j) = b->VHs(i, j) * b->Us(i, j) + Ps * ny;
            b->Fn(i, j) = b->VHn(i, j) * b->Un(i, j) + Pn * ny;
        }

        if(ipol == 3)
        {
            b->Fs(i, j) = b->WHs(i, j) * b->Us(i, j);
            b->Fn(i, j) = b->WHn(i, j) * b->Un(i, j);
        }

        if(ipol == 4)
        {
            b->Fs(i, j) = b->UHs(i, j) * nx + b->VHs(i, j) * ny;
            b->Fn(i, j) = b->UHn(i, j) * nx + b->VHn(i, j) * ny;
        }
    }

    // j-faces (normal velocity in Ve/Vw)
    SLICELOOP2
    {
        normal(p, 2, i, j, nx, ny, len);

        ps = wb * 0.5 * (b->pbh(i, j) + b->pbh(i, j + 1));
        zs = b->ETAe(i, j) - ps;
        zn = b->ETAw(i, j) - ps;
        Ps = 0.5 * g * zs * zs + g * zs * (b->dfy(i, j) + ps);
        Pn = 0.5 * g * zn * zn + g * zn * (b->dfy(i, j) + ps);

        if(ipol == 1)
        {
            b->Fe(i, j) = b->UHe(i, j) * b->Ve(i, j) + Ps * nx;
            b->Fw(i, j) = b->UHw(i, j) * b->Vw(i, j) + Pn * nx;
        }

        if(ipol == 2)
        {
            b->Fe(i, j) = b->VHe(i, j) * b->Ve(i, j) + Ps * ny;
            b->Fw(i, j) = b->VHw(i, j) * b->Vw(i, j) + Pn * ny;
        }

        if(ipol == 3)
        {
            b->Fe(i, j) = b->WHe(i, j) * b->Ve(i, j);
            b->Fw(i, j) = b->WHw(i, j) * b->Vw(i, j);
        }

        if(ipol == 4)
        {
            b->Fe(i, j) = b->UHe(i, j) * nx + b->VHe(i, j) * ny;
            b->Fw(i, j) = b->UHw(i, j) * nx + b->VHw(i, j) * ny;
        }
    }
}

void sflow_curv::flux_bc(lexer *p, fdm2D *b, int ipol, slice &Fx, slice &Fy, int inflow, int outflow)
{
    const double g = fabs(p->W22);
    double wc, sw, un, nx, ny, len, P, Fnrm;

    // X 402 1: wall flux with the pressure-head surface (sflow_HLL::flux_bc)
    const double wb = (p->X10 == 3 && p->X402 == 1) ? 1.0 : 0.0;

    // normal-momentum flux of a wall face, as Cartesian components (mass, WH: none)
    //   side -1: the wall is on the -n side of the cell (interior right state), +1: on the +n side
    auto wall = [&](slice &F, int fi, int fj, int dir, double dface, double side)
    {
        normal(p, dir, fi, fj, nx, ny, len);
        un = b->U(i, j) * nx + b->V(i, j) * ny;
        sw = fabs(un) + sqrt(g * wc);
        const double pf = wb * 0.5 * (b->pbh(fi, fj) + (dir == 1 ? b->pbh(fi + 1, fj) : b->pbh(fi, fj + 1)));
        const double ze = b->eta(i, j) - wb * b->pbh(i, j);
        P = 0.5 * g * ze * ze + g * ze * (dface + pf);
        Fnrm = P + wc * un * un + side * sw * wc * un;

        if(ipol == 1)
            F(fi, fj) = Fnrm * nx;

        else if(ipol == 2)
            F(fi, fj) = Fnrm * ny;

        else
            F(fi, fj) = 0.0;
    };

    SLICELOOP4
    {
        wc = MAX(b->eta(i, j) + b->depth(i, j), 0.0);

        if(p->flagslice4[Im1J] < 0)
            wall(Fx, i - 1, j, 1, b->dfx(i - 1, j), -1.0);

        if(p->flagslice4[Ip1J] < 0)
            wall(Fx, i, j, 1, b->dfx(i, j), 1.0);

        if(p->flagslice4[IJm1] < 0)
            wall(Fy, i, j - 1, 2, b->dfy(i, j - 1), -1.0);

        if(p->flagslice4[IJp1] < 0)
            wall(Fy, i, j, 2, b->dfy(i, j), 1.0);
    }

    // in- and outflow: physical flux of the ghost state through the i-face
    auto ghost = [&](int gi, int gj, int fi, int fj)
    {
        const double eg = b->eta(gi, gj);
        const double wl = MAX(eg + b->depth(gi, gj), 0.0);

        normal(p, 1, fi, fj, nx, ny, len);
        un = b->U(gi, gj) * nx + b->V(gi, gj) * ny;
        // X 402 1: zeta = eta - pbh of the ghost cell, the face pressure head (as the walls)
        const double zg = eg - wb * b->pbh(gi, gj);
        P = 0.5 * g * zg * zg + g * zg * (b->dfx(fi, fj) + wb * 0.5 * (b->pbh(fi, fj) + b->pbh(fi + 1, fj)));

        if(ipol == 1)
            Fx(fi, fj) = wl * b->U(gi, gj) * un + P * nx;

        if(ipol == 2)
            Fx(fi, fj) = wl * b->V(gi, gj) * un + P * ny;

        if(ipol == 3)
            Fx(fi, fj) = wl * b->W(gi, gj) * un;

        if(ipol == 4)
            Fx(fi, fj) = wl * un;
    };

    // through a j-face (the y edges of the j faces of a block of a multi-block grid, side 3: -j, 2: +j)
    auto ghostj = [&](int gi, int gj, int fi, int fj)
    {
        const double eg = b->eta(gi, gj);
        const double wl = MAX(eg + b->depth(gi, gj), 0.0);

        normal(p, 2, fi, fj, nx, ny, len);
        un = b->U(gi, gj) * nx + b->V(gi, gj) * ny;
        const double zg = eg - wb * b->pbh(gi, gj);
        P = 0.5 * g * zg * zg + g * zg * (b->dfy(fi, fj) + wb * 0.5 * (b->pbh(fi, fj) + b->pbh(fi, fj + 1)));

        if(ipol == 1)
            Fy(fi, fj) = wl * b->U(gi, gj) * un + P * nx;

        if(ipol == 2)
            Fy(fi, fj) = wl * b->V(gi, gj) * un + P * ny;

        if(ipol == 3)
            Fy(fi, fj) = wl * b->W(gi, gj) * un;

        if(ipol == 4)
            Fy(fi, fj) = wl * un;
    };

    if(inflow == 1)
        for(n = 0; n < p->gcslin_count; n++)
        {
            i = p->gcslin[n][0];
            j = p->gcslin[n][1];

            if(p->gcslin[n][3] == 3)
                ghostj(i, j - 1, i, j - 1);
            else if(p->gcslin[n][3] == 2)
                ghostj(i, j + 1, i, j);
            else
                ghost(i - 1, j, i - 1, j);
        }

    if(outflow == 1)
        for(n = 0; n < p->gcslout_count; n++)
        {
            i = p->gcslout[n][0];
            j = p->gcslout[n][1];

            if(p->gcslout[n][3] == 3)
                ghostj(i, j - 1, i, j - 1);
            else if(p->gcslout[n][3] == 2)
                ghostj(i, j + 1, i, j);
            else
                ghost(i + 1, j, i, j);
        }

    // patch boundaries (B 440-442 on the walls): physical flux of the ghost state (patchBC_2D: the inlet velocity
    // along the face normal, the water level of B 413/422), as sflow_HLL::flux_bc
    GCSL4LOOP
    if(patch_bc(p->gcbsl4[n][4]))
    {
        i = p->gcbsl4[n][0];
        j = p->gcbsl4[n][1];
        const int cs = p->gcbsl4[n][3];

        if(cs == 1)
            ghost(i - 1, j, i - 1, j);
        if(cs == 4)
            ghost(i + 1, j, i, j);
        if(cs == 3)
            ghostj(i, j - 1, i, j - 1);
        if(cs == 2)
            ghostj(i, j + 1, i, j);
    }
}

void sflow_curv::divergence(lexer *p, fdm2D *b, slice &f, slice &Fx, slice &Fy)
{
    SLICELOOP4
    WETDRY
    f(i, j) -= (Fx(i, j) * p->LEN1[IJ] - Fx(i - 1, j) * p->LEN1[Im1J] + Fy(i, j) * p->LEN2[IJ] - Fy(i, j - 1) * p->LEN2[IJm1]) / p->AREA2D[IJ];
}

void sflow_curv::pgrad(lexer *p, fdm2D *b, slice &eta, slice &f, int comp)
{
    const double g = fabs(p->W22);
    const double *S1 = (comp == 1) ? p->SX1 : p->SY1;
    const double *S2 = (comp == 1) ? p->SX2 : p->SY2;

    // X 402 1: g zeta grad(d + ps) with zeta = eta - pbh and the face pressure head ps (as the flux)
    if(p->X10 == 3 && p->X402 == 1)
    {
        double pe, pw, pn, pso;

        SLICELOOP4
        WETDRY
        {
            pe = 0.5 * (b->pbh(i, j) + b->pbh(i + 1, j));
            pw = 0.5 * (b->pbh(i - 1, j) + b->pbh(i, j));
            pn = 0.5 * (b->pbh(i, j) + b->pbh(i, j + 1));
            pso = 0.5 * (b->pbh(i, j - 1) + b->pbh(i, j));

            f(i, j) += g * (eta(i, j) - b->pbh(i, j)) * ((b->dfx(i, j) + pe) * S1[IJ] - (b->dfx(i - 1, j) + pw) * S1[Im1J] + (b->dfy(i, j) + pn) * S2[IJ] - (b->dfy(i, j - 1) + pso) * S2[IJm1]) / p->AREA2D[IJ];
        }
        return;
    }

    SLICELOOP4
    WETDRY
    f(i, j) += g * eta(i, j) * (b->dfx(i, j) * S1[IJ] - b->dfx(i - 1, j) * S1[Im1J] + b->dfy(i, j) * S2[IJ] - b->dfy(i, j - 1) * S2[IJm1]) / p->AREA2D[IJ];
}

double sflow_curv::sigma(lexer *p, fdm2D *b, int ii, int jj, double c)
{
    const int q = (ii - p->imin) * p->jmax + (jj - p->jmin);
    const int qw = q - p->jmax, qs = q - 1;
    const double u = b->U(ii, jj), v = b->V(ii, jj);

    // mean normal vectors of the opposite faces of the cell
    const double s1x = 0.5 * (p->SX1[q] + p->SX1[qw]), s1y = 0.5 * (p->SY1[q] + p->SY1[qw]);
    const double s2x = 0.5 * (p->SX2[q] + p->SX2[qs]), s2y = 0.5 * (p->SY2[q] + p->SY2[qs]);
    const double l1 = sqrt(s1x * s1x + s1y * s1y), l2 = sqrt(s2x * s2x + s2y * s2y);
    const double A = p->AREA2D[q];

    double s = 0.0;

    if(l1 > 0.0)
        s += (fabs(u * s1x + v * s1y) / l1 + c) * l1 / A;

    if(l2 > 0.0)
        s += (fabs(u * s2x + v * s2y) / l2 + c) * l2 / A;

    return s;
}

void sflow_curv::wall_mirror(lexer *p, slice &u, slice &v, int ii, int jj, int cs, int depth)
{
    double nx, ny, len, un;

    // the wall face of the boundary cell
    if(cs == 1)
        normal(p, 1, ii - 1, jj, nx, ny, len);
    if(cs == 4)
        normal(p, 1, ii, jj, nx, ny, len);
    if(cs == 2)
        normal(p, 2, ii, jj, nx, ny, len);
    if(cs == 3)
        normal(p, 2, ii, jj - 1, nx, ny, len);

    for(int qq = 0; qq < depth; ++qq)
    {
        int ai = ii, aj = jj, gi = ii, gj = jj;

        if(cs == 1)
        {
            ai = ii + qq;
            gi = ii - qq - 1;
        }
        if(cs == 4)
        {
            ai = ii - qq;
            gi = ii + qq + 1;
        }
        if(cs == 2)
        {
            aj = jj - qq;
            gj = jj + qq + 1;
        }
        if(cs == 3)
        {
            aj = jj + qq;
            gj = jj - qq - 1;
        }

        un = u(ai, aj) * nx + v(ai, aj) * ny;

        u(gi, gj) = u(ai, aj) - 2.0 * un * nx;
        v(gi, gj) = v(ai, aj) - 2.0 * un * ny;
    }
}

// ---------------------------------------------------------------------------
// collocated differential operators
// ---------------------------------------------------------------------------
double sflow_curv::area(lexer *p, int ii, int jj)
{
    return p->AREA2D[(ii - p->imin) * p->jmax + (jj - p->jmin)];
}

void sflow_curv::grad5(lexer *p, int ii, int jj, double fE, double fW, double fN, double fS, double &fx, double &fy)
{
    auto xc = [&](int a, int b)
    { return p->XC2D[(a - p->imin) * p->jmax + (b - p->jmin)]; };
    auto yc = [&](int a, int b)
    { return p->YC2D[(a - p->imin) * p->jmax + (b - p->jmin)]; };

    // x_xi, y_xi over two cells along i, x_eta, y_eta along j
    const double xe = xc(ii + 1, jj) - xc(ii - 1, jj), ye = yc(ii + 1, jj) - yc(ii - 1, jj);
    const double xn = xc(ii, jj + 1) - xc(ii, jj - 1), yn = yc(ii, jj + 1) - yc(ii, jj - 1);
    const double fe = fE - fW, fn = fN - fS;
    const double det = xe * yn - ye * xn;

    if(fabs(det) > 0.0)
    {
        fx = (fe * yn - ye * fn) / det;
        fy = (xe * fn - fe * xn) / det;
    }

    else
        fx = fy = 0.0;
}

void sflow_curv::grad(lexer *p, slice &f, int ii, int jj, double &fx, double &fy)
{
    grad5(p, ii, jj, f(ii + 1, jj), f(ii - 1, jj), f(ii, jj + 1), f(ii, jj - 1), fx, fy);
}

double sflow_curv::ddx(lexer *p, slice &f, int ii, int jj)
{
    double fx, fy;
    grad(p, f, ii, jj, fx, fy);
    return fx;
}

double sflow_curv::ddy(lexer *p, slice &f, int ii, int jj)
{
    double fx, fy;
    grad(p, f, ii, jj, fx, fy);
    return fy;
}

double sflow_curv::dnorm(lexer *p, int dir, int ii, int jj)
{
    const int q = (ii - p->imin) * p->jmax + (jj - p->jmin);
    const int qn = (dir == 1) ? q + p->jmax : q + 1;
    const double dx = p->XC2D[qn] - p->XC2D[q], dy = p->YC2D[qn] - p->YC2D[q];

    if(dir == 1)
        return (p->SX1[q] * dx + p->SY1[q] * dy) / p->LEN1[q];

    return (p->SX2[q] * dx + p->SY2[q] * dy) / p->LEN2[q];
}

void sflow_curv::kvec(lexer *p, int dir, int ii, int jj, double &kx, double &ky)
{
    const int q = (ii - p->imin) * p->jmax + (jj - p->jmin);
    const int qn = (dir == 1) ? q + p->jmax : q + 1;
    const double dx = p->XC2D[qn] - p->XC2D[q], dy = p->YC2D[qn] - p->YC2D[q];
    const double sx = (dir == 1) ? p->SX1[q] : p->SX2[q];
    const double sy = (dir == 1) ? p->SY1[q] : p->SY2[q];
    const double sd = sx * dx + sy * dy;

    kx = sx - dx * (sx * sx + sy * sy) / sd;
    ky = sy - dy * (sx * sx + sy * sy) / sd;
}

void sflow_curv::lapcoef(lexer *p, int ii, int jj, double &cE, double &cW, double &cN, double &cS)
{
    const int q = (ii - p->imin) * p->jmax + (jj - p->jmin);
    const double A = p->AREA2D[q];

    cE = p->LEN1[q] / (A * dnorm(p, 1, ii, jj));
    cW = p->LEN1[q - p->jmax] / (A * dnorm(p, 1, ii - 1, jj));
    cN = p->LEN2[q] / (A * dnorm(p, 2, ii, jj));
    cS = p->LEN2[q - 1] / (A * dnorm(p, 2, ii, jj - 1));
}

double sflow_curv::inv2(lexer *p, int ii, int jj)
{
    const int q = (ii - p->imin) * p->jmax + (jj - p->jmin);
    const double A = p->AREA2D[q];
    const double l1 = 0.5 * (p->LEN1[q] + p->LEN1[q - p->jmax]);
    const double l2 = 0.5 * (p->LEN2[q] + p->LEN2[q - 1]);

    return (l1 * l1 + l2 * l2) / (A * A);
}
