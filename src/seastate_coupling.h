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


#ifndef SEASTATE_COUPLING_H_
#define SEASTATE_COUPLING_H_

#include"increment.h"
#include"slice4.h"
#include<vector>

class lexer;
class ghostcell;
class slice;
class seastate_f;
class seastate_source;
class met_forcing;

using namespace std;

/*--------------------------------------------------------------------
REEF3D::SEASTATE coupling with a depth-averaged or layered host model,
host-independent part (A 750 1). The hosts are SFLOW (seastate_sflow,
A 10 2) and NHFLOW (seastate_nhflow, A 10 5): they own the 2D grid, the
time step and the time loop, write the environment from their fields
and apply the wave force, the Stokes mass source and the long-wave
boundary.

Wave steps: every A 706 seconds (the coupling interval, the wave
forcing is held constant in between); with surfbeat (A 770 1) every
host step, because the wave groups and the long waves interact on the
host's time scale.

  host -> SEASTATE (A 753)  water depth eta + still-water depth (dries
                            and re-wets cells of the initial wave
                            domain), dd/dt, depth-averaged Eulerian
                            current:
                              A 751 1: U - M/h  (the host velocity is
                                       the mass transport velocity)
                              A 751 2: U        (Eulerian)
  SEASTATE -> host          wave force per unit area and density
                            [m^2/s^2], ramped up over A 752 seconds:

  A 751 1  radiation stress (Longuet-Higgins and Stewart 1964; Phillips
           1977), host velocity = Lagrangian (mass transport) velocity:
             F_i = -dS_ij/dx_j
             S_ij = g sum E [ n k_i k_j/k^2 + (n - 1/2) delta_ij ]
                  + g sum R k_i k_j/k^2                     (roller)

           With a transfer function (A 718 3, 4) the spectra hold waves
           that cross and interfere (diffracted, reflected). The
           stress of such a field is not the sum of the stresses of
           its waves, and that sum drives circulations that are not
           there. The force is then written as (Dingemans et al. 1987;
           for one refracted wave the same as -dS_ij/dx_j)
             F_i = -g sum S_N k_i + g sum N k sig/sinh(2kd) dd/dx_i
                   - d/dx_i [g sum E (n - 1/2)]
           (the terms of A 751 2, the wind input always in S_N): without
           dissipation on a flat bed it is a gradient, balanced by the
           water level
           The breaking in S_N: with A 718 3 at the rate of the run, with
           A 718 4 at the rate that the diffraction itself has lost (for
           A 751 2, the layered host and the roller as well)

  A 751 2  vortex force (McWilliams et al. 2004, Smith 2006, depth-
           averaged), host velocity = Eulerian velocity u, the Stokes
           transport M enters the continuity:
             dWL/dt + div(WL u) = -div(M)
             F_i = -g sum S_N k_i                 (dissipation and
                                                  nonlinear transfers;
                                                  with the roller of the
                                                  surfbeat its dissi-
                                                  pation instead of
                                                  breaking;
                                                  the wind input only
                                                  when the host gets
                                                  the full wind stress,
                                                  W 200 or A 570: minus
                                                  the wave-supported
                                                  stress)
                 + g sum N k sig/sinh(2kd) dd/dx_i (bottom slope)
                 - d/dx_i [g sum E (n - 1/2)]      (wave pressure)
                 + J_i - u_i div(M)                (vortex force)
             J = chi (M_y, -M_x),  chi = dv/dx - du/dy
           SFLOW adds J - u div(M) itself, with its current of every
           stage (seastate_sflow::vortex): held over the interval of the
           wave steps these terms are an advection with the Stokes drift
           over hundreds of time steps, which is unstable for
           M/h A 706 > dx and made longshore currents meander. NHFLOW
           takes them from the last wave step.
           div(M) in flux form with no Stokes transport through the
           domain edges, walls and the shoreline.

  Roller of the random waves (A 748 1, on; SFLOW with breaking A 740 1):
  the energy that breaking takes from the waves goes into the roller
  (seastate_roller::balance, slope A 749) and with it the momentum
  travels some water depths towards the shore before the current gets
  it: every form of the force above gets -d/dx_j [g sum R k_i k_j/k^2].
  NHFLOW puts the breaking force near the surface instead (layers).

  M = g sum E k/sig + 2 g sum R/c (cos, sin)   wave and roller mass flux
  E = sig N dsig dtheta (m^2, per rho g), n = cg/c, S_N = P - D N of the
  source terms (seastate_source, wind input as above), R the roller
  energy (seastate_roller, A 748). Spatial derivatives: central
  differences between wave-active cells, one-sided next to dry cells
  and at the domain edge.

Lateral mixing of SFLOW by the breaking waves (with the roller, A 748 1):
the energy the roller loses becomes turbulence, which mixes the current
sideways (Battjes 1975; Reniers et al. 2004; the default of XBeach),
  nu = h (g D_r)^(1/3),  D_r the roller dissipation [m^2/s] per rho g,
  d(hu)/dt = ... + div(h nu grad u)       (seastate_sflow::mixing),
on every grid and on the device, whatever A 212 and A 260 say.

Bed friction of SFLOW (A 218 1): the current feels the orbital motion of
the waves at the bed (friction_speed2),
  tau/rho = c_f u sqrt(|u|^2 + (1.16 u_rms)^2),
  u_rms = sqrt(sum sig^2/sinh^2(kd) E), ramped up as the force
(Feddersen et al. 2000, as XBeach), on every grid and on the device.

Remote waves (A 750 2): SEASTATE runs as its own model (A 10 7, A 750 2)
on its own grid, in the same MPI job as the host (reef3d_mpmd, e.g.
mpirun -np 4 -wdir surge REEF3D : -np 2 -wdir waves REEF3D), the same
model frame and clock. Every A 706 s of host time the host sends eta,
WL, U, V (global fields, root to root, seastate_remote) and receives the
wave force, div(M), M, Hs, Tp, the orbital velocity at the bed, the
velocity of the breaker turbulence and the wet cells of the wave grid:
  waves -> host   bilinear between the wet wave cell centres
                  (A 751 2: div(M) in flux form from M on the faces of the host,
                  the volume of the host does not change)
  host -> waves   the area mean over the host cells inside the wave cell (eta,
                  U, V over the wet ones, WL over all), bilinear where the
                  host grid is the coarser one
A curvilinear or multi-block host (G 50: XP, YP are the logical box of
DIVEMesh there, the grids of the blocks no lattice) maps both ways
itself at the physical cell centres XC2D, YC2D of all its grids on the
rank (seastate_coupling_grids.cpp): it sends per wave cell the sums of
its cells (the cells whose centre lies in the wave cell: area mean;
the cell that holds the wave centre: where the host is coarser) and
interpolates the wave fields at the centres of every grid; NHFLOW gives
every block its own seastate_nhflow that holds the fields of the block.
A host with subgrid bathymetry (SFLOW A 237 1): WL is the volume per area of its cell, dry parts included. The area mean of
finer host cells is the right depth of a wave cell; a coarser host cell is not (its dry banks): there the waves take
their own bed below the level of the host.
The waves lag one interval: the forces the host gets at t_k are those
of the wave state at t_k, which was computed with the host fields of
t_(k-1); host and waves compute in parallel. The host ends the run
(stop message at ghostcell::final).

Long waves at the x- side (surfbeat, A 770 1): absorbing-generating
boundary (Van Dongeren and Svendsen 1997, as XBeach), the host's ghost
cells get
   eta_g = eta_1,  u_g = q_bx/h - sqrt(g/h) (eta_1 - zeta_b),  v_g = v_1
with zeta_b, q_b the incoming bound long wave of the row (A 774 1, zero
with A 774 0) and eta_1, v_1, h the first host cell: the incoming wave
enters, everything else leaves through the side.
--------------------------------------------------------------------*/

class seastate_coupling;
class seastate_roller;

// remote waves (A 750 2) with a curvilinear or multi-block host: one grid of the host on this rank (level 0, a block of
// a multi-block grid), its fields and the object that holds its wave fields (Fw, Gw, divM, Hsw, Tpw, Urw, Mx, My, Vbr)
struct seastate_host_grid
{
    lexer *p;
    slice *eta, *WL, *U, *V;
    seastate_coupling *w;
};

class seastate_coupling : public increment
{
public:
    seastate_coupling(lexer*);
    virtual ~seastate_coupling();

    seastate_f *wave() {return pwave;}

    // surfbeat runs (not with remote waves)
    bool surfbeat() const;

    // remote waves (A 750 2), host side: the stop message at the end of the run (rank 0, not collective)
    void remote_stop(lexer*);

    // sea state on the host grid (Hs [m], Tp [s]): in-process copies or the remote fields (the wave-dependent
    // drag W 207 7)
    slice4 Hsw, Tpw;

    // sediment transport with waves (S 110 1, sediment_waves): the wave parameters at the bed of the host cells,
    // from the spectra of the last wave step (seastate_coupling_bed.cpp)
    //   Hs    4 sqrt(m0) [m]                      Tm10  2 pi m_-1/m0 [s]          Tp  peak period [s]
    //   Urms  sqrt(sum sig^2/sinh^2(kd) E) [m/s]  rms orbital velocity at the bed (linear theory)
    //   Tbot  2 pi sqrt(sum Eu/sum sig^2 Eu)      mean period of the orbital motion, Eu = sig^2/sinh^2(kd) E
    //   ex,ey unit vector of the mean direction of propagation of Eu (the orbital motion at the bed)
    //   Dr    roller dissipation g Dr [m^3/s^3] (energy per area and density), -1: no roller (A 748 0)
    // dry or inactive cells: all zero (Dr -1). Cells of the host loop SLICELOOP4, no ghost cells.
    void bed_waves(lexer*, slice &Hs, slice &Tm10, slice &Tp, slice &Urms, slice &Tbot, slice &ex, slice &ey, slice &Dr);

    // the number of wave steps so far: the bed parameters change only with a wave step
    int wave_steps() const {return nstep;}

    // the wave forcing for the patches of the mesh refinement (sflow_amr_wave.cpp): the fields and the number of
    // times they changed (a wave step in-process, a receive from the remote waves)
    slice4& force_x() {return Fw;}
    slice4& force_y() {return Gw;}
    slice4& div_m() {return divM;}
    slice4& orbital() {return Urw;}     // (with force_x .. div_m, stokes_x, stokes_y, Hsw, Tpw)
    slice4& breaker_speed() {return Vbr;}
    int updates() const {return nupd;}

    // the next start of the host makes a wave step or an exchange, for which it reads the host's fields (SFLOW on a
    // device, N 60: they come from the device only then)
    bool step_due(lexer*) const;

    // Stokes (wave and roller) transport M [m^2/s] of the cells and the wave-active flag, for the transport of
    // suspended sediment with the vortex force (A 751 2): the host velocity is then the Eulerian one and the
    // continuity carries -div(M) in flux form between wave-active cells
    slice4& stokes_x() {return Mx;}
    slice4& stokes_y() {return My;}
    int wave_active(int ii, int jj) const;
    double stokes_ramp(lexer *p) const {return ramp(p);}

    // bed friction of SFLOW with waves: the current feels the bed through the orbital motion too, the mean of |u| u over
    // the random waves (Feddersen et al. 2000, as XBeach)
    //   tau/rho = c_f u sqrt(|u|^2 + (1.16 u_rms)^2)
    // this is the added term (1.16 u_rms)^2 [m^2/s^2] of the cell, r the ramp of the forces (stokes_ramp)
    double friction_speed2(int ii, int jj, double r) {const double w = 1.16*r*Urw(ii,jj); return w*w;}

protected:
    // wave model set-up; the host then calls forces
    void ini_wave(lexer*, ghostcell*, const char *host);

    // remote waves (A 750 2), host side: exchange of the grids and the first fields; then every A 706 s
    void remote_ini(lexer*, ghostcell*, slice &eta, slice &WL, slice &U, slice &V);
    void remote_setup(lexer*, ghostcell*);       // the checks, the set-up exchange and the buffers of remote_ini
    void remote_step(lexer*, ghostcell*, slice &eta, slice &WL, slice &U, slice &V, bool force);

    // remote waves with a curvilinear or multi-block host (G 50; seastate_coupling_grids.cpp): the host maps between
    // its grids and the wave grid at the physical cell centres (XC2D, YC2D), every grid of the host on this rank
    void remote_ini_grids(lexer*, ghostcell*, const std::vector<seastate_host_grid>&);
    void remote_step_grids(lexer*, ghostcell*, const std::vector<seastate_host_grid>&, bool force);

    // the wave fields of the last receive at the cells of a host grid (ghost cells included): bilinear between the
    // wet wave cell centres at the logical centres XP, YP (phys false: the rectilinear host) or the physical ones
    void fields_at(lexer*, seastate_coupling *w, bool phys);

    // remote waves: global cell centres of this model, the fields of this model gathered on its rank 0
    void centres(lexer*, ghostcell*, std::vector<double> &xs, std::vector<double> &ys);
    void gather(lexer*, ghostcell*, const std::vector<slice*> &f, std::vector<double> &out, double flag);
    void exchange(lexer*, ghostcell*, std::vector<double> &out, std::vector<double> &in, int tag_out, int tag_in);
    void bilinear(const std::vector<double> &xs, const std::vector<double> &ys, double x, double y,
                  int &a, int &b, double &wx, double &wy) const;
    bool covers(const std::vector<double> &xs, const std::vector<double> &ys, double x, double y) const;

    // a wave step is due at the host's simtime; dt: length of the wave step
    bool due(lexer*, double &dt) const;

    // environment from the host fields (2D, depth-averaged velocities)
    void environment(lexer*, slice &eta, slice &WL, slice &U, slice &V);

    // wave step of length dt, then the host computes the forces
    void wave_step(lexer*, ghostcell*, double dt);

    // wave force, div(M) and the integrals; U, V: host velocity (vortex force)
    void forces(lexer*, ghostcell*, slice &U, slice &V);

    // VTP output after a wave step
    void print(lexer*, ghostcell*);

    // long-wave ghost cell values of row j at the x- side; false: no long-wave boundary
    bool longwave_bc(lexer*, int j, double h, double eta1, double v1, double &etag, double &ug, double &vg);

public:
    // the water level (tide, surge) of the x- side against F 60, model time t: background B 523 of the B 520 edge there
    static double edge_level(lexer*, double t);

protected:

    double ramp(lexer*) const;

    // layered hosts (NHFLOW, layers = true before ini_wave): the momentum and the energy that breaking and whitecapping
    // (with the roller: the roller) give to the water at the surface, Tsx, Tsy [m^2/s^2] (part of Fw, Gw) and Dsf [m^3/s^3]
    bool layers = false;
    seastate_source *psurf = nullptr;
    slice4 Tsx,Tsy,Dsf;
    double ddx(lexer*, slice&, int, int);
    double ddy(lexer*, slice&, int, int);

    bool vstage = false;        // vortex force: the host adds J - u div(M) at every stage (SFLOW), not here
    seastate_f *pwave;
    void transfer_net(const float *N, const float *N0, double d, const float *kc, const float *cc, std::vector<double> &P, std::vector<double> &D);
    void own_breaking(lexer*, const seastate_source*, std::vector<double>&);
    std::vector<double> P0,D0,Sl,El;
    seastate_source *pnet;      // net source terms of the dissipation force (A 751 2)

    // the roller of the random waves (A 748 1, A 740 1; SFLOW), the breaking term alone, the roller stress [m^3/s^2]
    void roller_balance(lexer*, ghostcell*);
    seastate_roller *psrol = nullptr;
    seastate_source *pbrk = nullptr;
    slice4 Rxx,Rxy,Ryy;

    slice4 Fw,Gw,divM;          // wave force [m^2/s^2] and div(M) [m/s]
    slice4 Vbr;                 // velocity of the turbulence of the breaking waves [m/s], (g Dr)^(1/3) (breaker_speed)
    slice4 Urw;                 // rms orbital velocity at the bed [m/s], sqrt(sum sig^2/sinh^2(kd) E)
    slice4 Sxx,Sxy,Syy;         // radiation stress / (rho) [m^3/s^2]
    slice4 Mx,My;               // wave (and roller) mass flux [m^2/s]
    slice4 Fdx,Fdy,Q,B;         // vortex force: dissipation force, wave pressure, bottom-slope coefficient

    double tlast, tnext, tprint;
    int nstep;

    // remote waves (A 750 2)
    bool remote;                            // this object talks to the other app
    bool host_wind;                         // the host gets a wind stress (the wind input of the dissipation force)
    bool hsub = false;                      // the host has subgrid bathymetry (SFLOW A 237 1): flag 2 in its messages
    static const int nwf = 9;               // fields from the waves to the host: Fw, Gw, divM, Hsw, Tpw, Urw, Mx, My, Vbr (fields_at)
    std::vector<double> rx, ry;             // global cell centres of the other model
    std::vector<double> sbuf, rbuf;         // send / receive buffers (header: flag, simtime)
    double t_wait;                          // rank 0: time spent waiting for the other app [s]

    met_forcing *pmetw = nullptr;           // wave-dependent drag W 207 7: told after every change of Hsw, Tpw
    int nupd = 0;                           // changes of Fw, Gw, divM, Hsw, Tpw, Urw, Mx, My, Vbr (updates)

    // remote waves with a curvilinear or multi-block host (the host side, seastate_coupling_grids.cpp)
    bool hgrids = false;                    // the host maps at the physical cell centres of its grids
    static const int hg_nsc = 12;           // sums per wave cell in the environment of such a host
    std::vector<double> wfx, wfy;           // faces of the wave cells (halfway between the wave cell centres)
    std::vector<std::vector<int>> hbin;     // per host grid: cell (slice index) and wave cell of every own cell centre
    std::vector<int> hsamp;                 // wave cells whose centre lies in an own host cell: grid, slice index, wave cell
};

#endif
