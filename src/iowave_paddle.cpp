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

#include "fdm_nhf.h"
#include "ghostcell.h"
#include "iowave.h"
#include "lexer.h"
#include <sys/stat.h>
#include <sys/types.h>

// Paddle absorption (B 98 9, B 99 9), NHFLOW: as AwaSys system 2 (Lykke Andersen et al. 2016) one rigid piston
// paddle per side with the gauge on its face. Band [flow, fhigh], filter length and amplification from B 538 (x-) /
// B 539 (x+), else flow = 0.4 / Tr, fhigh = 3 / Tr of the reference period (B 528, else the peak period of the
// B 92 wave); fhigh at most the frequency of a wave of 8 cells. The theoretical reflection coefficient of the
// designed filter goes to REEF3D_NHFLOW_Log/REEF3D-NHFLOW-Paddle-Absorption-{xm,xp}.dat, for the comparison with
// the curve AwaSys shows. Amplification 0: the paddle is a wall that only moves with its signal (B 98 9: the measured
// paddle motion of an experiment, which already contains the absorption of the lab).
void iowave::paddle_ini(lexer *p, ghostcell *pgc)
{
    if(!paddle_in_req && !paddle_out_req)
        return;

    const double Tr = p->B528 > 0.0 ? p->B528 : (p->wTp > 0.0 ? p->wTp : p->wT);

    if(p->mpirank == 0)
        mkdir("./REEF3D_NHFLOW_Log", 0777);

    for(int side = -1; side <= 1; side += 2)
    {
        if((side < 0 && !paddle_in_req) || (side > 0 && !paddle_out_req))
            continue;

        const char *key = side < 0 ? "B 98 9" : "B 99 9";
        double fl = side < 0 ? p->B538_fl : p->B539_fl;
        double fh = side < 0 ? p->B538_fh : p->B539_fh;
        double tf = side < 0 ? p->B538_tf : p->B539_tf;
        double amp = side < 0 ? p->B538_a : p->B539_a;

        if((fl <= 0.0 || fh <= 0.0) && Tr <= 0.0)
        {
            if(p->mpirank == 0)
                cout << "iowave: " << key << " needs the band (B " << (side < 0 ? 538 : 539) << ") or the reference period B 528; the paddle does not absorb" << endl;
            continue;
        }

        if(fl <= 0.0)
            fl = 0.4 / Tr;
        if(fh <= 0.0)
            fh = 3.0 / Tr;

        // the moving face (arc_paddle::face), also without a filter (a wall, or the paddle signal alone)
        arc_paddle &pf = side < 0 ? paddle_in : paddle_out;
        pf.tface = 2.0 / fl;

        // the grid: waves shorter than 8 cells are not resolved, their surface at the paddle is not that of linear
        // theory and a filter that reacts to them destabilised the paddle (2.5 Hz with dx = 0.57 m): fhigh at most
        // the frequency of a wave of 8 cells
        {
            double dxmax = 0.0;
            ILOOP
            dxmax = std::max(dxmax, p->DXP[IP]);
            dxmax = pgc->globalmax(dxmax);

            const double kg = 2.0 * PI / (8.0 * dxmax);
            const double fg = sqrt(9.81 * kg * tanh(std::min(kg * p->wd, 30.0))) / (2.0 * PI);

            if(fh > fg)
            {
                if(p->mpirank == 0)
                    cout << "iowave: " << key << ": fhigh " << fh << " Hz above the frequency of a wave of 8 cells (" << dxmax << " m): " << fg << " Hz" << endl;
                fh = fg;
            }
        }

        if(fh <= fl)
        {
            if(p->mpirank == 0)
                cout << "iowave: " << key << ": band " << fl << " - " << fh << " Hz is empty; the paddle does not absorb" << endl;
            continue;
        }

        amp = std::min(1.0, std::max(0.0, amp));

        arc_paddle &pd = side < 0 ? paddle_in : paddle_out;
        pd.ini(p, side, p->wd, fl, fh, tf, amp);
        pd.write(p, side < 0 ? "./REEF3D_NHFLOW_Log/REEF3D-NHFLOW-Paddle-Absorption-xm.dat"
                             : "./REEF3D_NHFLOW_Log/REEF3D-NHFLOW-Paddle-Absorption-xp.dat");
    }
}

// the gauge on the paddle face: the surface elevation extrapolated linearly from the first two columns to the face,
// averaged over y (one rigid paddle, all ranks), at x- minus the elevation the generation signal makes there
// (linear near field of the piston wavemaker, wave_eta_arc; a wave theory: its elevation at the generation line)
double iowave::paddle_gauge(lexer *p, fdm_nhf *d, ghostcell *pgc, int side)
{
    double sum = 0.0, cnt = 0.0;
    const int nc = side < 0 ? p->gcslin_count : p->gcslout_count;

    for(n = 0; n < nc; ++n)
    {
        i = side < 0 ? p->gcslin[n][0] : p->gcslout[n][0];
        j = side < 0 ? p->gcslin[n][1] : p->gcslout[n][1];
        const int cs = side < 0 ? p->gcslin[n][3] : p->gcslout[n][3];

        if(cs != (side < 0 ? 1 : 4) || p->wet[IJ] == 0)
            continue;

        double e;
        if(side < 0)
            e = d->eta(i, j) + (d->eta(i, j) - d->eta(i + 1, j)) * (p->XP[IP] - p->global_xmin) / (p->XP[IP1] - p->XP[IP]);
        else
            e = d->eta(i, j) + (d->eta(i, j) - d->eta(i - 1, j)) * (p->global_xmax - p->XP[IP]) / (p->XP[IP] - p->XP[IM1]);

        if(side < 0)
        {
            if(p->B92 >= 20 && p->B92 <= 29 && wave_arc())
                e -= ramp(p) * wave_eta_arc(p, pgc, 0.0);
            else
                e -= ramp(p) * wave_eta(p, pgc, xgen(p), ygen(p));
        }

        sum += e;
        cnt += 1.0;
    }

    sum = pgc->globalsum(sum);
    cnt = pgc->globalsum(cnt);

    return cnt > 0.0 ? sum / cnt : 0.0;
}

// B 99 9: piston paddle at x+ that absorbs only. The paddle stays at x+ (no moving mesh): its velocity Uc is the
// normal velocity of the edge, set as a moving slip wall: the ghost cells mirrored about Uc (U, UH), the other fields
// mirrored symmetrically, the surface zero-gradient (gcsl label 4); without a filter (amplification 0, or no band) a
// fixed wall. Uc contains the moving face (arc_paddle::face): without it the edge let the Stokes transport of the
// waves out, the flume drained and the return current was about half that of the closed flume. Once per step on the arrays of the step (inflow_nhflow), the RK arrays of the step get the same ghost
// values (rkinflow_nhflow, as at the wavemaker).
void iowave::nhflow_paddle_beach(lexer *p, fdm_nhf *d, ghostcell *pgc, double *U, double *V, double *W, double *UH, double *VH, double *WH)
{
    const bool step = (UH == d->UH);

    // gauge and filter once per step on all ranks (global sums)
    double Uc = 0.0;
    if(paddle_out.on && step)
    {
        const double e = paddle_gauge(p, d, pgc, 1);
        paddle_out.update(p, e, p->simtime);
    }
    Uc = paddle_out.velocity(p->simtime);

    // the second-order discharge of the paddle per unit width for the moving face
    double qsum = 0.0, wsum = 0.0;

    for(n = 0; n < p->gcslout_count; ++n)
    {
        i = p->gcslout[n][0];
        j = p->gcslout[n][1];

        if(p->gcslout[n][3] != 4)
            continue;

        const double D = d->eta(i, j) + d->depth(i, j);
        const double Uf = Uc + paddle_out.face_velocity(D);

        if(step && p->wet[IJ] == 1)
        {
            qsum += d->eta(i, j) * Uc * p->DYN[JP];
            wsum += p->DYN[JP];
        }

        KLOOP
        {
            const int c[3] = {Ip1JK, Ip2JK, Ip3JK};
            const int m[3] = {IJK, Im1JK, Im2JK};

            for(int q = 0; q < 3; ++q)
                if(step)
                {
                    if(p->wet[IJ] == 1)
                    {
                        U[c[q]] = 2.0 * Uf - U[m[q]];
                        UH[c[q]] = 2.0 * D * Uf - UH[m[q]];
                    }
                    else
                    {
                        U[c[q]] = 0.0;
                        UH[c[q]] = 0.0;
                    }

                    V[c[q]] = V[m[q]];
                    VH[c[q]] = VH[m[q]];
                    W[c[q]] = W[m[q]];
                    WH[c[q]] = WH[m[q]];
                }
                else
                {
                    UH[c[q]] = d->UH[c[q]];
                    VH[c[q]] = d->VH[c[q]];
                    WH[c[q]] = d->WH[c[q]];
                }
        }
    }

    if(step)
    {
        qsum = pgc->globalsum(qsum);
        wsum = pgc->globalsum(wsum);
        paddle_out.face(p, wsum > 0.0 ? qsum / wsum : 0.0, p->dt);
    }
}
