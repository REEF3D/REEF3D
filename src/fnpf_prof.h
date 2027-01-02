/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

#ifndef FNPF_PROF_H_
#define FNPF_PROF_H_

#include<mpi.h>
#include<string>

class lexer;
class ghostcell;

// FNPF time step profile: wall time of the parts of a step, summed over the steps.
// The parts of fnpf_RK3::start / fnpf_RK4::start are timed at the top level (no nesting); what is not timed
// there (the RK combinations, the copies of K) is rk_rest. report() prints the mean over
// the ranks and the slowest rank per step, every 100 steps and at the end of the run; step_line() the
// split of the last step, at the steps of P 12, after the line of laplacetime.
// Inside the Laplace scope, REEFMG (reefmg::start_solver8) adds its own split with sub(): only the solves
// of that scope are counted (not the psi solves of the floating bodies, which are in body).
// The floating bodies (fnpf_6DOF, on the CPU and beside a device) have their own split, part(): exclusive times,
// a part inside another one is taken out of the outer one. They lie in the parts above (body, laplace, the rest of
// the stages with a device), report() prints them in a table of their own.
namespace fnpf_prof
{
    enum id
    {
        // driver::loop_fnpf
        wavegen, rk_total, print, timestep,
        // fnpf_RK3::start / fnpf_RK4::start
        fsfbc, fsfdisc, sigma, bc3d, gc3d, laplace, fsfwvel, velcalc,
        relax, damping, wetdry, coastline, breaking, inflow, gc2d, body,
        // nested in laplace: REEFMG (startF, var 8) and its parts
        mg_total, mg_fill, mg_coarsen, mg_upload, mg_solve,
        kr_precond, kr_operator, kr_halo, kr_reduce,
        dev_wait, dev_transfers, dev_barriers,
        // the floating bodies: velocities at the hulls, loads (hull integrals, Neumann data), psi solves, the external
        // solver (REEF3D::CORAL), hull motion (triangles), footprint extension, geometry (ray cast), extrapolation
        bd_velocity, bd_loads, bd_psi, bd_external, bd_motion, bd_footprint, bd_geometry, bd_extra,
        N
    };
    
    // the top-level parts of the RK stages: fsfbc .. body
    const int rk_end = mg_total;
    
    extern double t[N];
    extern double tstep;
    extern int steps;
    extern int active;
    
    struct scope
    {
        id k;
        int prev;
        double t0;
        explicit scope(id kk) : k(kk), prev(active), t0(MPI_Wtime()) {active=kk;}
        ~scope() {t[k] += MPI_Wtime() - t0; active=prev;}
    };
    
    // a part of the floating bodies (exclusive)
    extern int bpart;
    extern double bpart_t;
    
    struct part
    {
        int prev;
        explicit part(id kk) : prev(bpart) {turn(kk);}
        ~part() {turn(prev);}
        
        static void turn(int k)
        {
            const double now = MPI_Wtime();
            if(bpart!=N)
            t[bpart] += now - bpart_t;
            bpart = k;
            bpart_t = now;
        }
    };
    
    // a part nested in the Laplace scope (no effect outside it)
    inline void sub(id k, double v) {if(active==laplace) t[k] += v;}
    inline bool in_laplace() {return active==laplace;}
    
    // mesh refinement (G 1): the timings of fnpf_amr (tm, summed over the run), nullptr without; report() prints
    // them in a table of their own (they lie in the RK stages above)
    extern const double *amr;
    // the solves of all grids on a device (fnpf_amr_device.cpp), rank 0: their number, the FAC sweeps, the time [s], the time
    // the device was busy; amr_text: its time by kernel (REEFMG_DEVICE_PROFILE=1)
    extern double amr_device[4];
    extern std::string amr_text;
    
    void step_end(double steptime);
    void step_line(lexer*, ghostcell*);
    void report(lexer*, ghostcell*, bool final);
}

#endif
