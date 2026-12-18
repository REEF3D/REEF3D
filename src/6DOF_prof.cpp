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

#include"6DOF_prof.h"
#include"lexer.h"
#include"ghostcell.h"
#include<iostream>
#include<iomanip>

namespace sixdof_prof
{
    double t[N] = {0.0};
    int cur = -1;
    double tlast = 0.0;
    long casts = 0;

    namespace
    {
        double tstep = 0.0;
        int steps = 0;

        const char *label[N] =
        {
            "body drivers (fields, fills)", "motion and pose", "G 42 check, stored level set",
            "ray cast: inside/outside", "ray cast: distances", "ray cast: rest (init, signs, halos)",
            "reinitialisation of the body", "direct forcing", "forces on the triangles"
        };

        const char *key[N] =
        {
            "other", "motion", "check", "ray_io", "ray_dist", "ray_rest", "reini", "forcing", "forces"
        };
    }

    void step_end(double steptime)
    {
        tstep += steptime;
        ++steps;
    }

    void report(lexer *p, ghostcell *pgc, bool final)
    {
        // the same on all ranks: the step counter
        if(steps==0)
        return;

        const double ns = double(steps);
        const double nr = double(p->mpi_size);

        double mine_body = 0.0;
        for(int k=0; k<N; ++k)
        mine_body += t[k];

        const double mine_cast = t[ray_io] + t[ray_dist] + t[ray_rest] + t[reini];

        // the parts, the step, the bodies, cast + reinitialisation: one reduction for the sums, one for the maxima
        const int M = N + 3;
        double avg[N+3], mx[N+4];
        for(int k=0; k<N; ++k)
        avg[k] = mx[k] = t[k];
        avg[N] = mx[N] = tstep;
        avg[N+1] = mx[N+1] = mine_body;
        avg[N+2] = mx[N+2] = mine_cast;
        mx[N+3] = double(casts);
        
        pgc->globalsum(avg,M);
        pgc->globalmax(mx,M+1);
        
        for(int k=0; k<M; ++k)
        avg[k] /= nr;
        
        const double avg_step = avg[N], mx_step = mx[N];
        const double avg_body = avg[N+1], mx_body = mx[N+1];
        const double avg_cast = avg[N+2], mx_cast = mx[N+2];
        const double ncast = mx[N+3];
        
        // the steps of the window (p->count: the steps of a restart go on)
        const int last = p->count;
        const int first = last - steps + 1;

        if(p->mpirank==0 && mx_body>0.0)
        {
            const std::streamsize pr = std::cout.precision();
            const std::ios::fmtflags fl = std::cout.flags();

            auto row = [&](const char *name, double a, double m)
            {
                std::cout<<"  "<<std::left<<std::setw(38)<<name<<std::right
                         <<std::fixed<<std::setprecision(2)
                         <<std::setw(10)<<1000.0*a/ns
                         <<std::setw(10)<<1000.0*m/ns
                         <<std::setprecision(1)
                         <<std::setw(8)<<100.0*a/avg_step<<" %"
                         <<std::setw(8)<<100.0*m/avg_step<<" %"<<std::endl;
            };

            std::cout<<std::endl<<"6DOF step profile, steps "<<first<<"-"<<last<<(final ? " (end of run)" : "")
                     <<", "<<p->mpi_size<<" ranks  [ms/step: mean over the ranks, slowest rank; % of the mean step]"<<std::endl;

            for(int k=0; k<N; ++k)
            row(label[k],avg[k],mx[k]);

            row("ray cast + reinitialisation",avg_cast,mx_cast);
            row("bodies",avg_body,mx_body);
            row("step",avg_step,mx_step);
            std::cout<<"  ray casts per step (all grids, all bodies): "<<std::setprecision(2)<<ncast/ns<<std::endl;

            // one line for the scripts (seconds summed over the window)
            std::cout<<std::setprecision(6)<<std::scientific
                     <<"6dof-prof: first="<<first<<" last="<<last<<" ranks="<<p->mpi_size
                     <<" step_avg="<<avg_step<<" step_max="<<mx_step;
            for(int k=0; k<N; ++k)
            std::cout<<" "<<key[k]<<"_avg="<<avg[k]<<" "<<key[k]<<"_max="<<mx[k];
            std::cout<<" cast_avg="<<avg_cast<<" cast_max="<<mx_cast
                     <<" body_avg="<<avg_body<<" body_max="<<mx_body
                     <<" casts="<<ncast<<std::endl<<std::endl;

            std::cout.precision(pr);
            std::cout.flags(fl);
        }

        // the next window
        for(int k=0; k<N; ++k)
        t[k] = 0.0;
        tstep = 0.0;
        casts = 0;
        steps = 0;
    }
}
