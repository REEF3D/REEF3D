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

//  iowave in checkpoints (P 48, I 45): the state of the wave boundaries that carries over to the next

#include"iowave.h"
#include"lexer.h"
#include"ghostcell.h"

// The wave generation in a flume that is closed at the other end: relaxation zone (B 98 2) and boundary (B 98 3, 4).
//
// The water of such a flume stays the same: the paddle pushes none in. The zone does not know that. The wave
// theories have no mean current below the trough, so the waves carry water forward between trough and crest,
//     q = mean over a period of the integral of u over the depth, about g H^2 / (8 c),
// and the zone feeds it: the flume fills until its level drives the same amount back through the zone.
// Beach 1:15, H 0.114 m, T 1.275 s, d 0.705 m: 0.011 m2 per period at the start, 0.07 m2 in the end, the
// level 4 to 5 mm too high.
//
// Here the velocities of the zone get the return current of a closed flume,
//     u = u_wave - q/d,
// q the mean over the zone and the time so far (at most 20 periods), and the level of the zone follows the water that is
// missing or too much in the flume (the set-up at a beach takes its water from the flume, which the zone filled up too):
//     d(level)/dt = - (water - water at the start) / (area T),  T = 2 L / sqrt(g d),
// T the time of a long wave through the flume (length L) and back.
//
// The waves at the boundary have the same drift, with B 98 3 and no level to stop it: a flume of 0.205 m depth and 5.5 m
// length rose by 12 mm in 30 periods (H 0.05 m, T 1 s). The return current is -q/d there too, with q of the wave theory
// over one period (irregular waves: 64 peak periods) at the start, as one point has no mean over a wave length. The water that
// is missing or too much:
//  - B 98 4: the level the active absorption holds is shifted, as that of the zone,
//  - B 98 3 has no level: a current that brings it back in the time T, u = - (water - water at the start) / (width d T),
//    the water as mean over about three periods.
//
// Called by a free surface that knows its water (PIC, pic_f::water_balance).

// the wave period; waves reconstructed from a record (B 92 51 to 53) need no B 93: the middle of their frequencies
static double balance_period(lexer *p)
{
    if(p->wT>0.0)
    return p->wT;

    return p->ww_s+p->ww_e>0.0 ? 4.0*PI/(p->ww_s+p->ww_e) : 0.0;
}

bool iowave::balance_applies(lexer *p) const
{
    // periodic and irregular waves, also from a record; a solitary wave brings its water, paddles and coupled waves their own motion
    const bool wave = (p->B92>=1 && p->B92<=8) || p->B92==11 || p->B92==70 || (p->B92>=31 && p->B92<=33) || (p->B92>=51 && p->B92<=53);

    return p->B90>0 && p->B98>=2 && p->B98<=4 && p->B89==0 && wave
        && p->B99==0 && beach_relax==0                      // closed at the other end
        && p->B60==0 && p->B97==0 && !bg_on && p->Ui==0.0 && p->gcout_count==0
        && p->B105_1==0.0 && !zones.has_sources() && p->G502==0 && p->wd>0.0;
}

void iowave::water_balance(lexer *p, ghostcell *pgc, double surplus, double area)
{
    if(bal<0)
    {
        bal = pgc->globalimax(balance_applies(p) ? 0 : 1)==0 ? 1 : 0;

        if(p->mpirank==0 && bal==1)
        cout<<"iowave: closed flume, the wave generation keeps its water (return current, level)"<<endl;

        if(bal==1 && p->B98>2)
        {
            bal_width = 0.0;
            for(n=0;n<p->gcslin_count;++n)
            bal_width += p->DYN[p->gcslin[n][1]+marge];
            bal_width = pgc->globalsum(bal_width);

            bal_q = balance_transport(p,pgc);
        }

        return;
    }

    if(bal==0 || p->dt<=0.0)
    return;

    const double T = 2.0*(p->global_xmax-p->global_xmin)/sqrt(9.81*p->wd);

    // the mass transport of the wave theory: mean over the zone and over the time
    const double s0 = pgc->globalsum(bal_sum[0]);
    const double s1 = pgc->globalsum(bal_sum[1]);

    if(s1>0.0)
    {
        bal_t = MIN(bal_t+p->dt, 20.0*balance_period(p));
        bal_q += (s0/s1 - bal_q)*MIN(p->dt/bal_t,1.0);
    }

    if(s1>0.0 || p->B98>2)
    bal_cur = -ramp(p)*bal_q/p->wd;

    // B 98 3: the current that brings the water back
    if(p->B98==3 && bal_width>0.0)
    {
        // the water goes up and down with every wave: mean over about three periods, a steady current
        const double um = 0.05*sqrt(9.81*p->wd);
        bal_mean += (surplus-bal_mean)*MIN(p->dt/MIN(3.0*balance_period(p),0.5*T),1.0);
        bal_cur += MAX(-um, MIN(um,-bal_mean/(bal_width*p->wd*T)));
    }

    // the level
    if(p->B98!=3 && area>0.0)
    {
        bal_lev -= surplus/area*p->dt/T;
        bal_lev = MAX(-0.1*p->wd, MIN(0.1*p->wd,bal_lev));
    }

    if(p->mpirank==0 && p->count%p->P12==0)
    cout<<"waves, closed flume: water over the start "<<(area>0.0 ? surplus/area : 0.0)<<" m, return current "<<bal_cur<<" m/s, level "<<bal_lev<<" m"<<endl;
}

// checkpoints: with the counters of PIC (pic_f_ckpt.cpp), on any decomposition
void iowave::water_balance_state(std::vector<double> &v, bool restore)
{
    if(!restore)
    {
    v = {double(bal),bal_width,bal_mean,bal_cur,bal_lev,bal_q,bal_t};
    return;
    }

    if(v.size()<7)
    return;

    bal = int(v[0]);
    bal_width = v[1];
    bal_mean = v[2];
    bal_cur = v[3];
    bal_lev = v[4];
    bal_q = v[5];
    bal_t = v[6];
}

// B 98 3, 4: the mass transport of the wave theory at the boundary, mean over one period, or 64 of the spectrum
double iowave::balance_transport(lexer *p, ghostcell *pgc)
{
    const bool rec = p->B92>50 && p->B92<54;
    const bool irr = (p->B92>30 && p->B92<40) || rec;
    const double T0 = rec ? 64.0*balance_period(p) : (irr ? 64.0*p->wTp : p->wT);
    const int nt = irr ? 1024 : 64;
    const int nz = 16;
    double q = 0.0;

    if(p->mpirank==0 && T0>0.0)
    {
        const double tw = p->wavetime;

        for(int s=0; s<nt; ++s)
        {
            p->wavetime = (double(s)+0.5)/double(nt)*T0;

            const double et = wave_eta(p,pgc,0.0,0.0);
            const double dz = (p->wd+et)/double(nz);

            for(int m=0; m<nz; ++m)
            q += wave_u(p,pgc,0.0,0.0,-p->wd+(double(m)+0.5)*dz)*dz;
        }

        q /= double(nt);
        p->wavetime = tw;
    }

    return pgc->globalsum(q);
}
