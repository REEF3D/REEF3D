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

#include "cell_index.h"
#include "fdm.h"
#include "field1.h"
#include "field2.h"
#include "field3.h"
#include "ghostcell.h"
#include "lexer.h"
#include "pic_f.h"
#include "pic_gfm.h"
#include <vector>

// Phase 2 (F 81 1, 2): the momentum of the water from the particles (F 81 2: the air Eulerian).
// step_begin, before the momentum step: the particle velocities go to the velocity faces in
// the water (phi at the face >= 0), weighted with the trilinear weights of the interpolation
// (the particles of the neighbours near the subdomain boundary come as a halo); faces in the water
// that no particle reaches and the faces in the air keep the CFD velocity. The momentum step then
// leaves out the convection on the faces in the water (mask_convection, from momentum_rk): the
// particles carry it. After the step (pic_f::start) the particles take the change of the water
// velocity (FLIP) and, by F 82, the velocity itself (PIC):
//     v_p = F82 (v_p + I(u_new - u_old)) + (1 - F82) I(u_new)
// with I the interpolation of the water velocity extended into the air (pic_f_extend.cpp)
// (Brackbill & Ruppel 1986, Zhu & Bridson 2005; Chen et al. 2018: F 82 = 0.96).
// F 77 1 (the default): APIC (Jiang et al. 2015). Each particle carries the velocity of the water
// at it, I(u_new), and its gradients, b = grad I(u_new) (for the trilinear weights the gradient
// of the interpolation), and gives a face the velocity
//     v_p + b . (x_face - x_p)
// instead of v_p. The transfer to the faces keeps so the linear part of the velocity field that
// the weighted mean of the particle velocities smooths away. F 77 2: the affine velocities with
// the FLIP/PIC update (F 82). Sloshing tank, first mode, 1 / 2 / 4 cells per wave height: decay
// per period 4.3 / 2.8 / 1.7 % with FLIP/PIC, 1.2 / 1.4 / 0.9 % with APIC, 2.7 / 1.3 / 0.9 % with
// F 77 2, 0.5 / 0.3 / 0.4 % with the level set; 1.5 % at 2 cells with the Eulerian momentum and
// the surface from the particles (the F 81 1 of patches 0004-0008), so what remains there comes
// from the free surface of the particles, not the transfer.
// F 81 1 (single phase): the faces next to a cell in the water take the particle velocities (as
// for the projection, pic_gfm.cpp), those in the air come from the water after each projection
// (pic_f::air_velocity), and the grid has no convection; a particle more than 2 cells away from
// the water flies on under gravity (pic_f::g2p).
// In the relaxation zones of the waves the update is the same as elsewhere: the PIC update there
// (patch 0005) damped the waves of the generation by 8 %.

void pic_f::step_begin(lexer *p, fdm *a, ghostcell *pgc)
{
    if(!flipmode)
        return;

    std::vector<double> H;
    halo(p, pgc, H, true);

    const int size = p->imax * p->jmax * p->kmax;
    std::vector<double> sw(size), sv(size);

    for(int c = 0; c < 3; ++c)
    {
        if(c == 1 && p->j_dir == 0)
            continue;

        field &f = c == 0 ? static_cast<field &>(a->u) : (c == 1 ? static_cast<field &>(a->v) : static_cast<field &>(a->w));
        const int *flag = c == 0 ? p->flag1 : (c == 1 ? p->flag2 : p->flag3);
        const int di = c == 0, dj = c == 1, dk = c == 2;

        std::fill(sw.begin(), sw.end(), 0.0);
        std::fill(sv.begin(), sv.end(), 0.0);

        // APIC (F 77 1): the velocity of the particle plus its gradient times the distance to the face
        auto scatter = [&](double x, double y, double z, double val, const double *b)
        {
            int ii[8], jj[8], kk[8];
            double ww[8];
            const int n = stencil(p, c + 1, x, y, z, ii, jj, kk, ww);

            for(int m = 0; m < n; ++m)
            {
                const int g = cell_index(p, ii[m], jj[m], kk[m]);
                double v = val;

                if(apic)
                {
                    double X[3];
                    node(p, c + 1, ii[m], jj[m], kk[m], X);
                    v += b[0] * (X[0] - x) + b[1] * (X[1] - y) + b[2] * (X[2] - z);
                }

                sw[g] += ww[m];
                sv[g] += ww[m] * v;
            }
        };

        for(const auto &q : P)
            scatter(q.x, q.y, q.z, c == 0 ? q.u : (c == 1 ? q.v : q.w), q.b + 3 * c);

        for(size_t m = 0; m + 15 <= H.size(); m += 15)
            scatter(H[m], H[m + 1], H[m + 2], H[m + 3 + c], &H[m + 6 + 3 * c]);

        for(int i = 0; i < p->knox; ++i)
            for(int j = 0; j < p->knoy; ++j)
                for(int k = 0; k < p->knoz; ++k)
                {
                    const int g = cell_index(p, i, j, k);

                    if(flag[g] <= 0 || sw[g] <= 1.0e-12)
                        continue;

                    // the faces in the water: phi >= 0 at the face (the mean of its two cells); single phase
                    // (F 81 1) all faces next to a cell in the water, as for the projection (pjm_corr) and
                    // the extension (pic_f::air_velocity)
                    const double f0 = a->phi(i, j, k), f1 = a->phi(i + di, j + dj, k + dk);

                    const double wet = PIC_GFM_WET * p->DXM;

                    if(single ? (f0 < wet && f1 < wet) : (0.5 * (f0 + f1) < 0.0))
                        continue;

                    // F 75 1 (single phase): a face at the free surface (one cell in the air) keeps the
                    // velocity of the grid, from the projection of the step before. The particles there have
                    // the water on one side only; their velocity on these faces damped the sloshing tank
                    // (2 cells per wave height, CFL 0.25) by 1.1 % of its energy per period, without it
                    // 0.0 %. These faces then get no convection (none on the grid with F 81 1): the
                    // spilling breaker overshoots (H at breaking 0.191 m against 0.177 m, measured 0.163 m)
                    // and the dam break gains twice as many particles from the reseeding (F 86)
                    if(single && p->F75 == 1 && (f0 < wet || f1 < wet))
                        continue;

                    f(i, j, k) = sv[g] / sw[g];
                }

        if(c == 0)
            pgc->start1(p, f, 10);
        if(c == 1)
            pgc->start2(p, f, 11);
        if(c == 2)
            pgc->start3(p, f, 12);
    }

    // the velocity of the start of the step, extended into the air, for the FLIP update
    water_velocity(p, a, pgc);

    for(int n = 0; n < size; ++n)
    {
        uo->V[n] = uw->V[n];
        vo->V[n] = vw->V[n];
        wo->V[n] = ww->V[n];
    }
}

// after the momentum step, before the particles move: the FLIP / PIC update of their velocity
void pic_f::g2p(lexer *p, fdm *a)
{

    for(auto &q : P)
    {
        // single phase (F 81 1): a particle more than 2 cells away from the water (spray, a drop) is
        // beyond the velocities extended into the air (3 layers, 0 beyond, pic_f::air_velocity): it
        // flies on under gravity with its own velocity (pic_f::move) until it comes back to the water
        if(single && ballistic(p, a, q))
        {
            q.u += p->dt * p->W20;
            q.v = p->j_dir == 1 ? q.v + p->dt * p->W21 : 0.0;
            q.w += p->dt * p->W22;

            for(int m = 0; m < 9; ++m)
                q.b[m] = 0.0;

            continue;
        }

        double un, vn, wn;
        velocity(p, a, q.x, q.y, q.z, un, vn, wn);

        // F 77 1: APIC, the velocity of the water at the particle and its gradients
        const double c = p->F77 == 1 ? 0.0 : p->F82;

        const double du = un - ipol(p, *uo, 1, q.x, q.y, q.z);
        const double dv = p->j_dir == 1 ? vn - ipol(p, *vo, 2, q.x, q.y, q.z) : 0.0;
        const double dw = wn - ipol(p, *wo, 3, q.x, q.y, q.z);

        q.u = c * (q.u + du) + (1.0 - c) * un;
        q.v = p->j_dir == 1 ? c * (q.v + dv) + (1.0 - c) * vn : 0.0;
        q.w = c * (q.w + dw) + (1.0 - c) * wn;

        if(apic)
            affine(p, q);
    }
}

// F 81 1: a particle more than 2 cells away from the water
bool pic_f::ballistic(lexer *p, fdm *a, const pic_data &q) const
{
    return ipol(p, a->phi, 4, q.x, q.y, q.z) < -2.0 * p->DXM;
}

// APIC: the gradients of the water velocity (extended into the air) at the particle
void pic_f::affine(lexer *p, pic_data &q)
{
    field &fu = *uw;
    field &fv = *vw;
    field &fw = *ww;

    double val;
    ipol_grad(p, fu, 1, q.x, q.y, q.z, val, q.b);

    if(p->j_dir == 1)
        ipol_grad(p, fv, 2, q.x, q.y, q.z, val, q.b + 3);
    else
        q.b[3] = q.b[4] = q.b[5] = 0.0;

    ipol_grad(p, fw, 3, q.x, q.y, q.z, val, q.b + 6);
}

// momentum_rk: no convection on the faces in the water (the particles carry the momentum there)
void pic_f::mask_convection(lexer *p, fdm *a, int c, const double *before, field &F)
{
    const int di = c == 0, dj = c == 1, dk = c == 2;

    for(int i = 0; i < p->knox; ++i)
        for(int j = 0; j < p->knoy; ++j)
            for(int k = 0; k < p->knoz; ++k)
                if(0.5 * (a->phi(i, j, k) + a->phi(i + di, j + dj, k + dk)) >= 0.0)
                {
                    const int g = cell_index(p, i, j, k);
                    F.V[g] = before[g];
                }
}
