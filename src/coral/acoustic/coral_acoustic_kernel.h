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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
// REEF3D::CORAL: the sound of moving surfaces in water at rest, by the acoustic analogy of Ffowcs Williams and Hawkings
// in the time domain: Farassat's formulation 1A (NASA/TM-2007-214853), for impermeable surfaces (blades) and permeable ones
// (di Francescantonio 1997). Solver independent: a flow solver gives the panels of its surfaces at every source time
// (position, velocity, normal, area, pressure, for permeable ones the fluid velocity), the kernel the sound pressure at the
// observers. The kernel of REEF3D::CFD (fwh_permeable, surface at rest) generalised to moving surfaces and observers.
//
//   4 pi p'(x,t) = int [ rho0 Un' / (r (1-Mr)^2) + rho0 Un K / (r^2 (1-Mr)^3) ]_ret dS                         (part 0)
//                + int [ Lr' / (c0 r (1-Mr)^2) + (Lr - L.M) / (r^2 (1-Mr)^2) + Lr K / (c0 r^2 (1-Mr)^3) ]_ret dS   (part 1)
//   K = r Mr' + c0 (Mr - M^2),   M = v/c0,   r: from the panel to the observer, index r: component along it,
//   ' : time derivative following the panel (that of Un = U.n has the rotation of the normal in it), ret: t - r/c0
//
//   impermeable  Un = v.n,                             L = p' n                   part 0 thickness, part 1 loading
//   permeable    Un = v.n + rho/rho0 (u.n - v.n),      L = p' n + rho u (u.n - v.n),     rho = rho0 + p'/c0^2
//                (parts 0 and 1 have no meaning of their own then, only their sum)
//   transpiration  what a permeable surface has more than an impermeable one, for a cavity on a blade that stays the surface:
//                Un = rho/rho0 (u.n - v.n),   L = rho u (u.n - v.n),   u.n - v.n the source strength of the cavity
//   volume       small volumes V(t) at y(t) in the water (a cavity as a point) and a force F = p' n dS on the water there:
//                4 pi p' = rho0 d^2/dt^2 [ V / (r (1-Mr)) ]_ret   (part 0)   - d/dx_i [ F_i / (r (1-Mr)) ]_ret   (part 1)
//                from y, V, dV/dt and F alone, so V is not differentiated twice. Part 0 is what thickness noise is for a small body; the
//                compact formula rho0 V''/r is for a volume at rest
//   quadrupole   cells of the water outside of the surfaces, volume V at y, with Lighthill's stress T_ij = rho u_i u_j + (p' - c0^2 rho') d_ij
//                (minus the viscous one) at the time; u relative to the water at rest, Q = T V, index r: twice along r, ii: the trace:
//                4 pi p' = d^2/dx_i dx_j [ Q_ij / (r (1-Mr)) ]_ret
//                        = 1/c0^2 d^2/dt^2 [ Qrr / (r (1-Mr)) ]_ret   (part 0, all that is left far away)
//                        + 1/c0 d/dt [ (3 Qrr - Qii) / (r^2 (1-Mr)) ]_ret + [ (3 Qrr - Qii) / (r^3 (1-Mr)) ]_ret   (part 1)
//                The cells may move and change their size in any way as long as they fill the same water without gaps
//
// n points into the fluid, towards the observers. p' is the pressure without the ambient (hydrostatic) one. Viscous stresses
// on the surface are neglected, and the quadrupoles outside of it if no cells are given. Quadrupoles inside of a permeable surface are in its sound:
// never add cells there to it.
//
// Time (advanced time, Casalino 2003): the integrand of a panel is evaluated at the source times and arrives at t = tau + r/c0.
// The derivatives are those of the polynomial through five source times (4th order, any step sizes), the signal between the
// arrivals the cubic through the four next to it, on the uniform observer times t_k = k dto. So the signal of a panel ends
// three source steps before the last one.
//
// An observer may move at a constant velocity (< c0): its pressure is p'(x(t),t), at the place where the sound meets it. Image
// observers have a weight: the mirror image in a pressure-release free surface -1, in a rigid bed +1.
//
// set_medium_velocity(U): the input is given in a frame in which the water at rest moves with U (a ship or a propeller in a
// current, the flow solver's frame). The kernel goes to the frame of the water: positions - U t, velocities - U.
//
// MPI: every rank holds panels of its own (none is allowed) and all observers. The signals are summed, the complete range is
// from the largest begin to the smallest end; first_index() is the same on all ranks.

#ifndef CORAL_ACOUSTIC_KERNEL_H_
#define CORAL_ACOUSTIC_KERNEL_H_

#include"coral/core/coral_types.h"
#include<vector>

namespace coral
{
    // a panel at one source time
    struct fwh_panel
    {
        Vec3 y = Vec3::Zero();          // centre
        Vec3 v = Vec3::Zero();          // its velocity
        Vec3 n = Vec3::UnitX();         // unit normal into the fluid
        double dS = 0.0;                // area
        double p = 0.0;                 // p' [Pa]
        Vec3 u = Vec3::Zero();          // fluid velocity (permeable surfaces and transpiration only)
        double V = 0.0, Vt = 0.0;       // a volume [m^3] and its rate; of the others only y and p, n, dS for the force
        double T[6] = {};               // stress xx, yy, zz, yz, zx, xy [Pa] in a cell of the volume V (quadrupoles; of the others only y)
    };

    enum class fwh_surface {impermeable, permeable, transpiration, volume, quadrupole};

    // what a panel gives to the sound: q = rho0 Un dS [kg/s] and F = L dS [N]; U: velocity of the water at rest. Not for quadrupoles; of a volume the force alone
    struct fwh_strength {double q = 0.0; Vec3 F = Vec3::Zero();};
    fwh_strength strength(fwh_surface kind, const fwh_panel&, const Vec3 &U, double c0, double rho0);

    class fwh_kernel
    {
    public:
        // c0 [m/s], rho0 [kg/m3], observer time step dto [s]
        fwh_kernel(double c0, double rho0, double dto);

        // before the first step: surfaces (their panels follow each other in the order of the calls) and observers; return
        // their numbers
        int add_surface(fwh_surface kind, int panels);
        int add_observer(const Vec3 &x, const Vec3 &v=Vec3::Zero());                    // x at t = 0
        void add_image(int observer, const Vec3 &x, const Vec3 &v, double weight);
        void add_mirror(int observer, double z, double weight);                         // its mirror image in the plane z
        void set_medium_velocity(const Vec3 &U);

        // all panels at the source time tau (increasing, any step sizes)
        void step(double tau, const std::vector<fwh_panel> &panels);

        int panels() const {return np_;}
        int surfaces() const {return (int)kind_.size();}
        int observers() const {return (int)obs_.size();}
        double dt() const {return dto_;}

        // the signal of an observer from a surface, part 0 or 1: element m at t = (first_index() + m)*dt()
        std::vector<double> signal(int observer, int surface, int part) const;
        std::vector<double> signal(int observer) const;                                 // the sum of all
        long first_index() const {return k0_;}

        // the times begin < t <= end at which the sound of all panels (of this rank) has arrived; false if there are none
        // yet. No panels: -1e300, 1e300
        bool complete_range(int observer, double &begin, double &end) const;
        // the signal in that range and the time of its first element (one rank)
        std::vector<double> complete_signal(int observer, double &t0) const;

    private:
        static constexpr int nlev = 5, nval = 10, nsmp = 4;     // source times kept; y, v, rho0 Un dS, L dS (volume: y, F, rho0 dV/dt, rho0 V;
                                                                // quadrupole: y, Q, 0); arrivals kept

        struct point                    // an observer or an image of it
        {
            Vec3 x, v;
            double w = 1.0;
            std::vector<double> smp;                    // per panel nsmp times (arrival, part 0, part 1), as a ring
            std::vector<std::vector<double>> sig;       // per surface and part
            double begin = -1.0e300, end = 1.0e300;
        };

        void arrive(point&, const std::vector<double> &dot) const;
        // 4 pi p' of volume i at the middle source time, at the place X and the distance r; dot: of F and rho0 dV/dt
        void volume(int i, const double *X, double r, const double *dot, double *part) const;
        void quadrupole(int i, const double *X, double r, double *part) const;
        void spread(point&) const;

        const double c0_, rho0_, dto_;
        Vec3 U_ = Vec3::Zero();
        std::vector<fwh_surface> kind_;
        std::vector<int> first_;                        // first panel per surface
        int np_ = 0;
        std::vector<point> pt_;
        std::vector<std::vector<int>> obs_;             // points per observer
        std::vector<double> lev_[nlev];                 // [0] oldest
        double tau_[nlev] = {}, tref_ = 0.0;
        double d_[4][nlev] = {};                        // weights of the derivatives at the middle source time, [1] the first
        long nstep_ = 0, k0_ = 0;
    };
}

#endif
