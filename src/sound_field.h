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

#ifndef SOUND_FIELD_H_
#define SOUND_FIELD_H_

#include<mpi.h>
#include<string>
#include<vector>
#include<array>
#include<functional>

//  Underwater sound (W 60): linear acoustics on a uniform grid of its own, separate from the flow (no REEF3D classes
//  here: the coupling is sound_cfd, the check Regression/unit/sound_test.cpp).
//
//    dp/dt = -rho c^2 (div v - q),     dv/dt = -grad p/rho + f/rho
//
//  The pressure p at the cell centres, the particle velocity v at the faces, leapfrog in time, second order: the time
//  step is that of the sound, dx/(c sqrt(3)) (some 1e-5 s), so the flow keeps its own. q is the volume a source adds
//  per volume and time (a monopole), f the force per volume (a dipole: the force of a structure on the water radiates
//  so, Curle 1955). The flow carries the sound with it only by its Mach number (1e-3): neglected.
//
//  The cells: water; the sea bed, a fluid with its own density and sound speed (sand: 1.9, 1650 m/s; a grazing wave is
//  reflected totally by it, as it should); air (p = 0, the free surface); rigid (no velocity through its faces). The
//  sides, the bottom and an open top end in a perfectly matched layer (Berenger 1994) of nsp cells outside the box, which
//  swallows the sound that leaves.
//
//  The grid resolves about 10 cells per wavelength: up to f_max = c/(10 dx); the sources are smoothed to that.
//
//  The sources (sound_sources.dat):
//    tone  x y z  f p1 t0 t1              a pure tone, p1 [Pa] its amplitude at 1 m in the free field
//    pulse x y z  f p1 t0                 a Ricker pulse of the centre frequency f, p1 its peak at 1 m
//    pile  x y  z0 z1 zh  R w0 tau cp  t0 dt n  [r]
//                                         impact pile driving (Reinhall and Dahl 2011): each blow, n of them every dt
//                                         from t0, sends a bulge of the pile wall down from the head at zh with cp (steel:
//                                         5000 m/s), the wall out by w0 exp(-t/tau) as it passes (w0 = nu R sigma/E of the
//                                         stress sigma of the blow); the pile between z0 (its toe) and z1 radiates; faster
//                                         than the sound in the water, so a Mach cone at asin(c/cp); r: the bulge
//                                         reflected at the toe and at the head, r of it each time (default 0: none)
//    force x y z  file                    a dipole: the force of a structure on the water, lines "t Fx Fy Fz" [N], e.g.
//                                         from the force log of the flow
//
//  Floating bodies (bodies rigid | soft | moving | none; set_bodies): the share of each cell that a body takes comes from
//  its triangles (4 x 4 rays per cell, exact along z), so a body that moves through the grid does so smoothly.
//    rigid   the faces are closed by the share of the body
//    soft    p = 0 in the body: a thin hull full of air
//    moving  rigid, and its motion is heard: the velocity of the hull goes into the water (dv/dt at a face, share x of the
//            body: (1-x) that of the water, x that of the body). The near field of a body that heaves or a hull that
//            shakes: rho a R^3/(2 r^2) of a sphere, the infrasound that a fish feels close to it.
//            The free surface of the sound is flat (p = 0), it carries no waves: right for w^2 r/g >> 1 (1 m from the hull
//            above about 2 Hz). Of a slower heave the waves it makes move the water as well: those are in the flow only
//
//  The flow itself is no source here: at the Mach number of water (1e-3) its turbulence radiates nothing that counts, and
//  what a structure in it radiates is the force on it ("force"). The pressure close to it is that of the flow solver.
//
//  2D (one cell in y): the sources are lines along y; p1 is again the amplitude at 1 m (by the far field of the line).

class sound_field
{
public:

    struct source
    {
        int type = 0;                                        // 0 tone, 1 pulse, 2 pile, 3 force
        double x = 0.0, y = 0.0, z = 0.0, f = 0.0, p1 = 0.0, t0 = 0.0, t1 = 0.0;
        double z0 = 0.0, z1 = 0.0, zh = 0.0, R = 0.0, w0 = 0.0, tau = 0.0, cp = 0.0, dt = 0.0, r = 0.0;
        int n = 1;
        std::vector<std::array<double,4> > F;                // force: t Fx Fy Fz
    };

    struct setup
    {
        double x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0, z0 = 0.0, z1 = 0.0, dx = 0.0;
        bool twoD = false;
        double c = 1500.0, rho = 1000.0;                     // the water
        bool bed = false; double zb = 0.0, rhob = 1900.0, cb = 1650.0;     // the sea bed below zb
        bool surf = false; double zs = 0.0;                  // the free surface at zs (else an open top)
        int nsp = 12;                                        // the cells of the matched layers at the ends
    };

    enum cell {AIR = 0, WATER = 1, BED = 2, RIGID = 3};

    sound_field(MPI_Comm, const setup&, const std::vector<source>&);

    // the cells of a region changed by the flow (its free surface and solids): fn(x, y, z, now) for every cell within
    // the box of this rank, called on the rank's own cells only
    void set_cells(const std::function<int(double,double,double,int)> &fn);

    // the floating bodies: their triangles (x y z of the three corners, 9 numbers each), centre, velocity and rate of
    // rotation, the same on every rank; the shares of the cells are taken anew when a body has moved by a fiftieth of a cell
    struct body {std::vector<double> tri; double c[3] = {}, v[3] = {}, w[3] = {};};
    enum body_kind {BODY_NONE = 0, BODY_RIGID = 1, BODY_SOFT = 2, BODY_MOVING = 3};
    void set_bodies(const std::vector<body>&, int kind);
    double body_volume() const;                              // of the bodies on the grid [m^3] (2D: per m)

    // t0 to t1 in steps of its own (the sources are functions of the time); quiet: nothing sounds, nothing done
    int advance(double t0, double t1);
    bool quiet(double t0, double t1) const;

    // an ear or a hydrophone: the pressure and the particle velocity at a point at every step of the last advance,
    // on every rank (t, p, vx, vy, vz)
    struct sample {double t, p; double v[3];};
    int add_probe(double x, double y, double z);
    void move_probe(int, double x, double y, double z);
    const std::vector<sample> &trace(int n) const {return tr_[n];}

    double dt_max() const {return dtm_;}
    double f_max() const {return S_.c/(10.0*S_.dx);}
    double energy() const;                                   // of the sound in the box [J] (2D: per m)
    double sum_dt() const {return Tact_;}                    // the time computed so far
    long long cells() const {return (long long)(NX_)*NY_*NZ_;}
    const setup &conf() const {return S_;}

    // the peak pressure and the exposure, integral p^2 dt, of every cell since the start: a file per rank,
    // "x y z peak[Pa] E[Pa^2 s] apeak" (every "skip"th cell, the layers left out)
    void write_map(const std::string &file, int skip) const;

    // the state for a checkpoint: the arrays of this rank
    void state(std::vector<double>&) const;
    bool restore(const std::vector<double>&);

    // reads sound_sources.dat (keywords above, and water, grid, surface, bed, probe, ear); false with a message
    struct file
    {
        setup S; bool grid = false, surf_given = false;
        std::vector<source> src;
        std::vector<std::array<double,3> > probes;
        double ear_lo = 0.0, ear_hi = 0.0; bool ear = false;
        int bodies = BODY_RIGID;
    };
    static bool read(const std::string &name, file&, std::string &msg);

private:

    size_t id(int i, int j, int k) const {return size_t(i+1) + size_t(ni_+2)*(size_t(j+1) + size_t(nj_+2)*size_t(k+1));}
    double X(int i) const {return S_.x0 + (i + i0_ - spx_ + 0.5)*S_.dx;}
    double Y(int j) const {return S_.twoD ? 0.5*(S_.y0 + S_.y1) : S_.y0 + (j - spy_ + 0.5)*S_.dx;}
    double Z(int k) const {return S_.z0 + (k - spb_ + 0.5)*S_.dx;}
    void material();
    void compose();                                          // the cells with the bodies on them
    void cast(const std::vector<body>&);                     // the share of the bodies of every cell
    void halo(std::vector<double>&, bool up);                // the halo in x: from the left (up) or from the right
    void step(double t, double dt);
    void add_sources(double t, double dt);
    void prepare(source&);
    double interp(const std::vector<double>&, double, double, double, double, double, double) const;
    double wall(const source&, double t) const;              // pile: the displacement of the wall, smoothed

    MPI_Comm com_;
    int rank_ = 0, np_ = 1;
    setup S_;
    std::vector<source> src_;
    // the injection points of each source on this rank: cell, weight [1/m^3 or 1/m^2 dy], z
    struct inj {size_t c; double w, z; int face;};
    std::vector<std::vector<inj> > inj_;

    int NX_, NY_, NZ_, ni_, nj_, nk_, i0_ = 0;               // the global and the own cells with the layers; slabs in x
    int spx_ = 0, spy_ = 0, spb_ = 0, spt_ = 0;
    std::vector<double> p_, py_, pz_, vx_, vy_, vz_;         // the pressure, its parts of the layers, the particle velocity
    std::vector<double> K_, bx_, by_, bz_;                   // rho c^2 at the cells, 1/rho at the faces (0: closed)
    std::vector<double> dx_, dy_, dz_, fx_, fy_, fz_;        // the damping of the layers at the cells and at the faces
    std::vector<double> pk_, E_, ap_;
    std::vector<unsigned char> m_, m0_;                      // the cells, and without the floating bodies
    // the floating bodies: their share of the cells, and of the faces with the place of the face from the centre
    struct wall_face {size_t q; int d, b; double s, r[3];};
    std::vector<float> sh_;
    std::vector<wall_face> wf_;
    std::vector<body> bo_, bo0_;                             // now (without triangles) and at the last cast
    std::vector<double> U0_;                                 // the velocities at the start of the step: v, w of every body
    struct kick {size_t q; int d; double v;};
    std::vector<kick> dv_;                                   // the change of the faces with the new shares, over a step
    double Tst_ = 1.0;
    std::vector<double> acc_;                                // the accelerations in this step
    int kind_ = BODY_NONE;
    double dtm_ = 0.0, tq_ = -1.0e30, Emax_ = 0.0, Tact_ = 0.0;
    bool on_ = false;
    std::vector<std::array<double,3> > pb_;
    std::vector<std::vector<sample> > tr_;
};

//  The ear of a fish: the otoliths are an accelerometer (a salmon hears the particle motion, not the pressure: Hawkins
//  and Johnstone 1978, up to about 380 Hz). Two bands of the particle acceleration: the infrasound below 20 Hz, which a
//  salmon flees above 0.01 m/s^2 (Knudsen et al. 1992, 1994; at 150 Hz they saw no avoidance), and the audible band
//  20-380 Hz (heard above about 1e-4 m/s^2, Sand et al. 2001: 1e-5 to 1e-4). The intensity <p v> points away from the
//  source. With the exposure integral p^2 dt and the peak pressure for the guidelines (Popper et al. 2014).
class sound_ear
{
public:
    void reset();
    // the samples of one step of the flow (from sound_field::trace)
    void hear(const std::vector<sound_field::sample>&);
    // the largest acceleration in both bands and the mean direction of the sound (a unit vector, away from the source)
    // since the last call of take
    struct heard {double lo = 0.0, hi = 0.0; double dir[3] = {0.0, 0.0, 0.0};};
    heard take();
    double peak = 0.0, exposure = 0.0;                       // [Pa], [Pa^2 s]
    void state(std::vector<double>&) const;
    void restore(const std::vector<double>&, size_t&);
private:
    double lo_[3][4] = {}, l2_[3][2] = {}, l3_[3][2] = {}, vp_[3] = {}, I_[3] = {}, mlo_ = 0.0, mhi_ = 0.0, t_ = -1.0e30;
    bool first_ = true;
};

#endif
