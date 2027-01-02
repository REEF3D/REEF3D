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

#ifndef PIC_F_H_
#define PIC_F_H_

#include"pic.h"
#include"increment.h"
#include"lexer.h"
#include"host_threads.h"
#include<algorithm>
#include<cstdint>
#include<fstream>
#include<functional>
#include<utility>
#include<vector>

// one particle; plain doubles, sent between the ranks as they are
struct pic_dev;
struct cfd_host_par;

struct pic_data
{
    double x,y,z;   // position
    double u,v,w;   // velocity (phase 0: the CFD velocity at the particle)
    double id;      // global id, the same for any decomposition: seeding cell * F 83^dim + sub-position
    double b[9] = {0,0,0,0,0,0,0,0,0};   // APIC (F 77 1, 2): the gradients of u, v, w at the particle
    double xn[3] = {0,0,0};               // F 76 1: the position at the start of the time step
    double vol = 0.0;                     // the water it stands for (2D: area): the cell of its seeding / F 83^dim
    double d = 0.0;                       // with the wind (pic_air): diameter of the drops it stands for in the air, < 0 at rest on a wall, 0 in the water
};

class field;
class field1;
class field2;
class field3;
class field4;
class reini;
class ioflow;
class heat;
class pic_air;
class concentration;
class fluid_update;
class poisson;
class solver;

// REEF3D_CFD_DEVICE_TIME=1: where the time of a step with particles goes (as cfd_step_clock of cfd_device.h), at the steps
// of P 12. A pic_lap counts for its part until it ends or another one starts inside it; a rank without water waits for
// the others in the exchanges, so the mean over the ranks and the largest are printed
struct pic_lap
{
    enum {ORDER, TOFACES, EXTEND, COLUMNS, TOPARTICLES, MOVE, REDISTRIBUTE, FRACTION, SURFACE, REINI, DENSITY, SOLVE, SHIFT, REST, N};

    explicit pic_lap(int);
    ~pic_lap();
    static void step(lexer*, ghostcell*, size_t);
    static void reset();                                // after the start of the run

private:
    int before;
};

class pic_f : public pic, public increment
{
    friend class pic_f_amr;   // the particles on all grids of the mesh refinement (pic_f_amr.h)
    friend class pic_air;     // the drops in the air (pic_air.h)

public:
    // the columns of faces of column_momentum (pic_f_flip.cpp), for momentum_rk::column_return as well
    static double column_weight(lexer*, fdm*, int, int, int, int, int);
    static void column_share(std::vector<double>&, std::vector<double>&, int, int, int, double, bool perx=false, bool pery=false);
    static const int NCOL = 5;

    pic_f(lexer*, fdm*, ghostcell*, reini*, ioflow*, heat*, concentration*, poisson*, solver*);
    // a patch of the mesh refinement (G 1): the domain and the settings of level 0 (pic_f_amr.cpp)
    pic_f(lexer*, pic_f*, reini*, ioflow*);
    virtual ~pic_f();

    void ini(lexer*, fdm*, ghostcell*) override;
    void start(lexer*, fdm*, ghostcell*) override;
    void step_begin(lexer*, fdm*, ghostcell*) override;
    bool flip() const override { return flipmode; }
    bool singlephase() const override { return single; }
    void stage_convection(lexer*, int, double, field&) override;
    void pockets(lexer*, fdm*, ghostcell*) override;
    void air_velocity(lexer*, fdm*, ghostcell*, field&, field&, field&) override;
    void stage(lexer*, fdm*, ghostcell*, int, field&, field&, field&) override;
    void mask_convection(lexer*, fdm*, int, const double*, field&) override;
    void ckpt_state(lexer*, std::vector<double>&, std::vector<double>&) override;
    bool ckpt_restore(lexer*, fdm*, ghostcell*, const std::vector<double>&, const std::vector<std::vector<double> >&, bool) override;

private:
    // seeding (pic_f_seed.cpp)
    void seed(lexer*, fdm*, ghostcell*);
    static double hash_uniform(uint64_t, uint64_t);

    // the places of a particle for the interpolation: among the cell centres (c) and the faces (n) of the axes, with the
    // weights of the upper ones (s, t). Once per particle and position, for the three components of the velocity
    struct places
    {
        int i,j,k, ic,jc,kc, in,jn,kn;                  // i, j, k: the cell (pic_f::cell)
        double sx,sy,sz, tx,ty,tz;
    };

    // motion (pic_f_move.cpp)
    void move(lexer*, fdm*, ghostcell*);
    void move_all(lexer*, fdm*);
    bool move_one(lexer*, fdm*, pic_data&);             // false: it left the domain
    void g2p_one(lexer*, fdm*, pic_data&, double dtv, double far);
    void volume_move_one(lexer*, fdm*, pic_data&);

    // N 60 on one rank: the loops over the particles on the device (pic_f_device.cpp). false: nothing done, the host does it
    bool dev_use(lexer*);
    bool dev_open(lexer*);
    bool dev_build(lexer*);
    template<class REAL> void dev_place(lexer*, int c0, int c1);
    template<class T> void dev_sort(lexer*, long n, T &&at);
    pic_data dev_get(lexer*, long m);
    void dev_set(lexer*, long m, const pic_data&, int &c, int &k);
    int dev_number(long m) const;
    void dev_name(long m, int n, int v);
    int dev_top(lexer*);
    bool dev_regroup(lexer*, cfd_host_par, long add);
    template<class T> bool dev_carry(lexer*, cfd_host_par, long long &left, const std::vector<pic_data> &in, T &&one);
    long dev_append(lexer*, const std::vector<pic_data>&);
    bool outside(double x) const { return x<xglo_s || x>=xglo_e; }
    std::vector<pic_data>& dev_rows(lexer*);            // those with the ghost cells of the boundary in it, to be changed: P or pic_dev::out
    void dev_ghosts(const std::function<void(pic_data&, size_t)>&);
    void dev_beside(lexer*, const std::function<void(const pic_data&)>&);
    void dev_outside(const std::function<bool(pic_data&)>&, std::vector<pic_data> &in, long long &left);
    void dev_column(lexer*, int i, long &n0, long &n1);
    double dev_behind(double x);
    pic_data dev_rename(lexer*, long m, const std::function<double(const pic_data&)>&);
    bool dev_broken(lexer*, const std::string&);
    bool dev_held() const;
    void dev_pull();                                    // P is to be read
    void dev_host();                                    // P is to be changed
    std::vector<pic_data> dev_copy();
    size_t number() const;                              // the particles of this rank
    bool dev_stretch(lexer*, fdm*);
    void dev_cell(lexer*, int l, long &n0, long &n1);
    double dev_id(long m) const;
    void dev_in(long m, double *x);
    void dev_change(lexer*, const std::vector<size_t> &drop, const std::vector<std::vector<pic_data> > &made);
    template<class T> void dev_with(long off, T &&f);
    void dev_near(lexer*, fdm*);
    void dev_par(lexer*, cfd_host_par&);
    bool dev_run(lexer*, int kernel, const cfd_host_par&);
    void dev_free();
    bool dev_check() const;
    bool dev_faces(lexer*);
    bool dev_g2p(lexer*, fdm*, double dtv);
    bool dev_move(lexer*, fdm*, long long &left);
    bool dev_fraction(lexer*, std::vector<double> &sw, int reach);
    bool dev_density(lexer*, std::vector<double> &r);
    bool dev_shift(lexer*, fdm*);
    bool dev_redistribute(lexer*, fdm*, int iters, int reach);
    const std::vector<double>* dev_water(lexer*);
    void dev_say(const char*, const std::vector<double>&, const std::vector<double>&);
    void dev_say(const char*, std::vector<pic_data>, std::vector<pic_data>);
    void dev_time(lexer*, long steps);
    int kernel_reach(lexer*);
    pic_dev *pd = nullptr;
    long dev_steps = 0;
    std::vector<char> gone;
    void velocity(lexer*, fdm*, double, double, double, double&, double&, double&);
    bool blocked(lexer*, fdm*, double, double, double);
    bool blocked(lexer*, fdm*, double, double, double, const places&);   // with the place of the position (pic_f::locate)
    bool domain(lexer*, double&, double&, double&);
    void stage_move(lexer*, fdm*, int);
    void slide(lexer*, fdm*, pic_data&, double, double, double);
    void push_out(lexer*, fdm*, pic_data&);
    // porous layers (B 200 1; pic_f_move.cpp): the share of the volume that the water has at a position
    double pore(lexer*, fdm*, double, double, double) const;
    double facedarcy(lexer*, fdm*, int, int, int, int) const;
    bool porous = false;

    // interpolation, also in the ghost cells (pic_f_ipol.cpp)
    double ipol(lexer*, field&, int, double, double, double) const;
    void ipol3(lexer*, field&, field&, field&, double, double, double, double&, double&, double&) const;
    static double ipol_at(lexer*, field&, int, int, int, double, double, double);
    int cell(const double*, int, double) const;
    int cellat(lexer*, int, double) const;              // the cell among the nodes of an axis, with the whole margin
    int place(lexer*, int, double, int&, double&, int&, double&) const;
    places locate(lexer*, double, double, double) const;
    double value(lexer*, field&, int, const places&) const;
    void value3(lexer*, field&, field&, field&, const places&, double&, double&, double&) const;
    void gradient(lexer*, field&, int, const places&, double*) const;
    void grid_ini(lexer*);
    double gorg[3] = {0.0,0.0,0.0}, ginv[3] = {0.0,0.0,0.0};   // the nodes with equal spacing: the first guess of cellat
    int stencil(lexer*, int, double, double, double, int*, int*, int*, double*) const;
    void corner(lexer*, int, double, double, double, int&, int&, int&, double&, double&, double&) const;
    void solids(lexer*, fdm*);
    void pocket_ini(lexer*);
    void pocket_share(field4*);
    void pocket_marks(lexer*);
    void pocket_layer(lexer*);
    int stencil_grad(lexer*, int, double, double, double, int*, int*, int*, double*, double*) const;
    void node(lexer*, int, int, int, int, double*) const;
    void ipol_grad(lexer*, field&, int, double, double, double, double&, double*) const;
    void affine(lexer*, pic_data&, const places&);   // APIC: the gradients of the water velocity at the particle

    // parallel (pic_f_xchange.cpp)
    void xchange(lexer*, ghostcell*);
    void halo(lexer*, ghostcell*, std::vector<double>&, bool vel=false);
    void periodic_ini(lexer*, ghostcell*);
    void across(pic_data&, int, double) const;
    void sendrecv(ghostcell*, int, int, std::vector<double>&, std::vector<double>&, std::vector<double>&, int);

    // the free surface from the particles (pic_f_phi.cpp; F 81 1, 2)
    void phi_ini(lexer*, fdm*, ghostcell*);
    void phi_build(lexer*, fdm*, ghostcell*, bool stage=false, bool first=false);
    void phi_band(lexer*, fdm*, ghostcell*);            // phi in the band of the surface from the water fraction
    void phi_rest(lexer*, fdm*, ghostcell*, bool, bool first=false);      // the signed distance, the relaxation, density and viscosity
    void phi_water(lexer*, fdm*);                       // F 81 1: density and viscosity of the water everywhere
    void wall_release(lexer*, fdm*, ghostcell*);        // F 81 1, D 1 2: the water lets go of the edges of the solids
    std::vector<char> sband;                            // the cells of the band (phi_band)
    void phi_deep(lexer*, fdm*, const std::vector<double>&);
    std::vector<char> deep,inner;                       // the cells deep in the water, those whose particles only reach such cells
    bool halfnew = true;                                // the fluid positions changed (pic_f::support)
    std::vector<double> halfcell;                       // half of the water of the seeding per cell, with the margin
    bool deepkeep = false;                              // phi_band takes deep and inner of the last time
    void redistance(lexer*, fdm*, const std::vector<char>&);
    void support(lexer*, fdm*);
    void fraction_table(lexer*);
    double fraction_distance(double) const;
    int lid(lexer*, int, int, int) const;
    static double kernel(double d2, double R2) { const double q = 1.0 - d2/R2; return q>0.0 ? q*q*q : 0.0; }

    // the velocity of the water, extended into the air (pic_f_extend.cpp; F 81 1, 2)
    void wall_velocity(lexer*, fdm*, ghostcell*);
    void wall_ghost(lexer*);
    void inflow_ghost(lexer*,fdm*);
    void column_momentum(lexer*, fdm*, ghostcell*);
    void water_velocity(lexer*, fdm*, ghostcell*);
    void extend(lexer*, fdm*, ghostcell*, field&, field&, int, int, bool);
    void ext_known(lexer*, fdm*, field&, field&, int, bool, bool);   // the parts of extend
    void ext_layer(lexer*, field&, int, int, bool);
    void ext_carried(lexer*, fdm*, field&, int, bool);
    void ext_rest(lexer*, field&, int);
    field& marks(int);          // of component c: the marks, the velocity of the water extended (uw, vw, ww), that of the start of the step
    field& ext(int);
    field& old(int);
    void wall_values(lexer*, fdm*, std::vector<std::pair<int,double> >*);
    void wall_mean(lexer*, fdm*, int, int, int, int, int, double&);
    bool ballistic(lexer*, fdm*, const pic_data&) const;
    std::vector<char> reach[3];           // F 81 2: 1: the faces that have the velocity of the water, in it and extended
    double ipol_water(lexer*, field&, int, double, double, double) const;
    bool drop_at_solid(lexer*, fdm*, const pic_data&, const places&, double&, double*);   // F 81 1: a drop at a solid, more than a cell away from the water
    bool drop_stop(lexer*, fdm*, pic_data&);
    bool solid_distance(lexer*, fdm*, double, double, double, double&, double*, bool edges=false);
    void solid_exact(lexer*, fdm*, ghostcell*);

    // the FLIP / PIC update of the particle velocities (pic_f_flip.cpp; F 81 1, 2)
    void g2p(lexer*, fdm*);
    void p2g(lexer*, fdm*, int, const std::vector<double>&);         // the parts of step_begin
    void p2g_sums(lexer*, const std::vector<double>&);
    std::vector<double> gsw[3],gsv[3],glo[3],ghi[3];    // its sums at the faces: weights, momentum, lowest and highest velocity
    void excess_begin(lexer*, fdm*, int);
    void swap_xn();
    void column_sum(lexer*, fdm*, int, const std::function<void(int,int,int,double,double,double,bool)>&);

    // the redistribution of the particles (pic_f_redistribute.cpp; F 78, F 79)
    void redistribute(lexer*, fdm*, ghostcell*);
    template<class F> void redist_images(lexer*, double x, double y, double z, bool self, F &&add);
    void redist_begin(lexer*, fdm*);                    // its parts
    void redist_iter(lexer*, fdm*, const std::vector<double>&);
    void redist_end(lexer*);
    bool redist_mobile(lexer*, fdm*, const pic_data&);  // those of one particle
    void redist_shift(lexer*, fdm*, const pic_data&, double *f, double *d);
    bool redist_to(lexer*, fdm*, pic_data&, const double *d);
    void redist_velocity(lexer*, pic_data&, double x, double y, double z);
    std::vector<char> rmobile;
    std::vector<double> rx0;

    // the volume of the water: the density of the particles 1 in the water (pic_f_volume.cpp)
    void volume_support(lexer*, fdm*);
    void volume_density(lexer*, fdm*, ghostcell*, std::vector<double>&);
    void volume_correct(lexer*, fdm*, ghostcell*);
    void volume_source(lexer*, fdm*, const std::vector<double>&, bool matrix=true);    // its parts
    void volume_move(lexer*, fdm*);
    std::vector<double> vnorm;            // per cell: the water of the seeding around its centre (weights x volume)
    static constexpr double VRATE = 0.5;  // largest density error taken out in a step

    // particles kept in the water (pic_f_reseed.cpp; F 86), and in the relaxation zones of the
    // wave generation and the numerical beach (B 98 2, B 99 1, 2) the water of the relaxed phi
    void reseed(lexer*, fdm*, ghostcell*, bool interior);
    void reservoir(lexer*, fdm*, std::vector<int>&);
    double cellvolume(lexer*, int, int, int) const;
    bool inzone(lexer*, double, double);
    void zone_surface(lexer*, fdm*, ghostcell*, std::vector<double>&, const std::vector<double>&);
    void zone_stretch(lexer*, fdm*);
    void water_balance(lexer*, fdm*, ghostcell*, double=0.0); // the water of the flume kept by the wave generation
    double water_start = -1.0, area_start = 0.0;            // at the start: water, area of its surface
    void water_crest(lexer*, fdm*, ghostcell*);             // the crest over which water leaves the flume
    int crest_i = 2147483647;                               // its last column: the water behind it does not count
    double crest_x = 1.0e30;                                // its rear edge
    double water_behind(double);                            // the particles behind it
    void water_over(lexer*, ghostcell*, double);
    std::ofstream overout;
    std::vector<double> etap, etar, zbot;   // per column of the domain: surface of the particles, relaxed, bottom

    // the particles of the inflow in the ghost cells (pic_f_inflow.cpp; B 60)
    void inflow_seed(lexer*, fdm*, ghostcell*);
    void inflow_level(lexer*, fdm*, ghostcell*);

    // the waves at the boundary (pic_f_waves.cpp; B 98 3, 4 at x-min, B 99 3, 4, 5 at x-max)
    void waves_ini(lexer*);
    void wave_rows(lexer*, fdm*, ghostcell*);
    long long wave_rows_side(lexer*, fdm*, int);
    bool openend(lexer*, int, int) const;
    bool beyond_waves(double x) const { return (wavein && x<xglo_s) || (outflowsrc && x>=xglo_e); }
    bool wavein = false;                                // the ghost cells of x-min have particles for the waves (with inflowsrc)
    bool outflowsrc = false;                            // those of x-max
    bool levelend = false;                              // x-max is open at a fixed water level (F 62), without discharge and waves
    double reservoir_speed(lexer*, fdm*, double y, double z, double u) const;
    bool dry_row(lexer*, fdm*, double x, double y, double z);
    std::vector<char> awaend;                           // per boundary cell (y, z) at x-max: active absorption

    // checkpoints (pic_f_ckpt.cpp)
    void ckpt_counters(lexer*, std::vector<double>&) const;
    bool ckpt_counters_restore(lexer*, const std::vector<double>&, size_t&);
    void ckpt_mine(const std::vector<std::vector<double> >&, std::vector<pic_data>&) const;

    // 3D: the particles in the order of the cells (pic_f_xchange.cpp)
    void order(lexer*);

    // output (pic_f_print.cpp)
    void print(lexer*, ghostcell*);
    bool print_due(lexer*) const;
    void gather(lexer*, ghostcell*, std::vector<double>&);
    bool print_lagoon(lexer*, const std::vector<double>&);
    void print_vtp(lexer*, const std::vector<double>&);
    double print_interval(lexer*) const;

    // the arrays of the size of the fields: f(first, last) for all of it, in 2D for the rows of the one layer of cells only
    // (with the ghost cells in y the arrays have seven, and clearing and copying them took more than the work in the one)
    template<class F> static void rows(lexer *p, F f)
    {
        if(p->j_dir==1)
        host_range(long(p->imax)*p->jmax*p->kmax,[&](long s, long e) { f(int(s),int(e)); });
        else
        for(int i=0; i<p->imax; ++i)
        f((i*p->jmax-p->jmin)*p->kmax,(i*p->jmax-p->jmin+1)*p->kmax);
    }
    template<class T> static void clear(lexer *p, std::vector<T> &v, T val)
    {
        const size_t size = size_t(p->imax)*p->jmax*p->kmax;
        if(v.size()!=size)
        v.assign(size,val);
        else
        rows(p,[&](int s, int e) { std::fill(v.begin()+s,v.begin()+e,val); });
    }
    // n entries of val. The arrays a step needs are kept: new ones cost the time to get their pages from the system
    template<class T> static void filled(std::vector<T> &v, size_t n, T val)
    {
        if(v.size()!=n)
        v.assign(n,val);
        else
        host_range(long(n),[&](long s, long e) { std::fill(v.begin()+s,v.begin()+e,val); });
    }
    std::vector<double> tmp_sw, tmp_r2, tmp_r, tmp_dx;
    std::vector<int> tmp_count, tmp_keep, tmp_want;
    std::vector<char> tmp_used, tmp_low;
    double radmax = -1.0;               // the largest kernel radius, -1: not known
    double largest_radius();

    template<class T> static void copy(lexer *p, const T *from, std::vector<T> &v)
    {
        v.resize(size_t(p->imax)*p->jmax*p->kmax);
        rows(p,[&](int s, int e) { std::copy(from+s,from+e,v.begin()+s); });
    }

    std::vector<pic_data> P;

    // N 60 on one rank: the loops over the particles in the threads of the host (host_threads.h; else as they are). each:
    // f(first, last) for parts of the particles, which write to nothing but themselves.
    // slabs: sums of the particles at cells or faces. The cells ilo ... ihi-1 along x in slabs, f(lo, hi, part) for each: it
    // calls part(g) with g(q) for the particles whose cell may lie within reach of the slab, in their order, and adds only to
    // the cells of the slab: every cell gets the same terms in the same order, the sums are bitwise those of one core.
    // image: the distance from the walls of the domain within which a particle has a mirror image beyond them.
    // (one: with and without threads the same machine code, so that they round in the same way)
    template<class F, class T> __attribute__((noinline)) static void one(F &f, T s, T e) { f(s,e); }
    template<class F> void each(F f) { dev_pull(); host_range(long(P.size()),[&](long s, long e) { one(f,size_t(s),size_t(e)); }); }

    template<class F> void slabs(lexer *p, int ilo, int ihi, int reach, double image, F f)
    {
        dev_pull();
        const long np = long(P.size()), grain = 4096;
        const int nc = p->knox;
        const int ns = host_par_on() && np>=131072 ? std::min(32,nc/std::max(8,3*reach)) : 1;

        if(ns<2)
        {
            f(ilo,ihi,[&](const std::function<void(const pic_data*,const pic_data*)> &g) { g(P.data(),P.data()+np); });
            return;
        }

        // the extent of the parts of the particles, which are nearly in the order of the cells (pic_f::order)
        const long nb = (np+grain-1)/grain;
        std::vector<double> x0(nb), x1(nb);

        host_range(np,[&](long s, long e)
        {
            for(long b=s/grain; b*grain<e; ++b)
            {
            double lo=1.0e30, hi=-1.0e30;
            for(long n=b*grain; n<std::min(np,(b+1)*grain); ++n)
            {
            lo = std::min(lo,P[n].x);
            hi = std::max(hi,P[n].x);
            }
            x0[b] = lo;
            x1[b] = hi;
            }
        });

        host_par(32,[&](int s0, int s1)
        {
            for(int s=s0; s<std::min(s1,ns); ++s)
            {
                const int c0 = int(long(nc)*s/ns), c1 = int(long(nc)*(s+1)/ns);
                const double a = s==0 ? -1.0e30 : p->XN[c0-reach+marge], b = s==ns-1 ? 1.0e30 : p->XN[c1+reach+marge];
                auto in = [&](double lo, double hi) { return hi>=a && lo<=b; };

                f(s==0 ? ilo : c0, s==ns-1 ? ihi : c1, [&](const std::function<void(const pic_data*,const pic_data*)> &g)
                {
                    for(long q=0; q<nb; ++q)
                    if(in(x0[q],x1[q]) || (image>0.0 && ((x0[q]-xglo_s<image && in(2.0*xglo_s-x1[q],2.0*xglo_s-x0[q]))
                                                      || (xglo_e-x1[q]<image && in(2.0*xglo_e-x1[q],2.0*xglo_e-x0[q])))))
                    g(P.data()+q*grain,P.data()+std::min(np,(q+1)*grain));
                });
            }
        });
    }

    // the planes of the grid, f(first, last) along x
    template<class F> static void planes(lexer *p, F f) { host_par_if(p->knox,long(p->knox)*p->knoy*p->knoz,[&](int s, int e) { one(f,s,e); }); }

    // the mesh refinement (pic_f_amr.cpp): the particles of the other grids around this one, in place of the
    // halo; a patch: the faces around it are known where the coarser level has them (ext_known)
    bool amr = false;
    bool patch = false;
    std::vector<double> gh;

    double xloc_s,xloc_e,yloc_s,yloc_e,zloc_s,zloc_e;   // the subdomain
    double xglo_s,xglo_e,yglo_s,yglo_e,zglo_s,zglo_e;   // the domain; a periodic side has no wall: at infinity
    bool per[3] = {false,false,false};                  // periodic sides (DIVEMesh C 21, C 22), the domain between them
    bool perself[3] = {false,false,false};              // with one rank between them
    double per_s[3] = {0.0,0.0,0.0}, per_e[3] = {0.0,0.0,0.0};
    int fmarg;                // the ghost cells of the fields (lexer::margin; increment::marge offsets the coordinates)
    int npd;                  // particles per cell and direction (F 83)
    int npc;                  // particles per cell
    bool surface;             // F 81 1, 2: the free surface (phi) from the particles; F 81 10: passive particles
    bool flipmode;            // F 81 1, 2: the momentum of the water from the particles
    bool single;              // F 81 1: single phase (PICIN), p = 0 at the surface, no air in the momentum
    bool rkstages;            // F 76 1 (with F 81 1, 2): the particles move in the stages of the SSP-RK3 step
    bool staged;              // this step they did (pic_f::stage), pic_f::start does not move them
    double redist_clock;      // F 78: the steps at CFL 0.25 since the last redistribution
    bool apic;                // F 81 1, 2 with F 77 1, 2: affine velocities (Jiang et al. 2015)
    bool relaxzones;          // the relaxation zones of the waves (B 90 with B 98 2, B 99 1, 2)
    std::vector<char> zcol;   // per cell column of the subdomain: in a relaxation zone
    bool inflowsrc;           // B 60: particles in the ghost cells of the inflow (x-min)
    bool inlevel = false;     // its water level is that of the channel behind it (pic_f::inflow_level)

    // the free surface from the particles
    reini *preini;
    ioflow *pflow;
    fluid_update *pupdate;
    int gcval_phi;
    field1 *uw, *uo, *km1;
    field2 *vw, *vo, *km2;
    field3 *ww, *wo, *km3;
    std::vector<char> carried[3];         // F 81 1: the faces that took the velocity of particles in this step
    std::vector<double> excess[3];        // F 81 1: at those in the air or in a solid next to the water: that velocity less the extended one
    field4 *plab=nullptr, *ppid=nullptr, *ppa=nullptr;   // F 41 2: the closed air pockets (pic_f_pocket.cpp)
    bool pid_shared=false;                              // ppid belongs to cfd_amr (pocket_share)
    bool insolid=true, intopo=true;       // a solid, a bed in the subdomain (pic_f::solids)
    bool inair=false;                     // the drops in the air with drag and wind (pic_air, A 570)
    pic_air *wind=nullptr;                // with the refinement: that of the first grid, for all
    void air_drag(lexer*, ghostcell*, const std::vector<pic_f*>&);
    void air_ini(lexer*, ghostcell*);
    void tear(lexer*, fdm*, const pic_air&, double);   // pieces of water in the air come apart
    double lump(lexer*, fdm*, int, int, int) const;
    field *wsolid=nullptr;                // a->solid with the exact distance in the cells at the surface (pic_f::solid_exact)
    unsigned long long wsum=0;
    bool wdone=false;
    std::vector<char> kn1,kn2;            // scratch of pic_f::extend: the known faces
    std::vector<double> redc,redd;        // scratch of pic_f::redistance
    std::vector<double> ext0;             // and the values before it
    std::vector<double> conv[3];          // the change of the velocities of the faces by the particles, dt C (stage_convection)
    std::vector<double> fmass[3];         // F 81 1: the water of the particles around the faces (step_begin)
    std::vector<double> clip[3];          // F 81 1: the momentum the limit of APIC took from the faces in the air (p2g)
    std::vector<char> layer[3];           // the layer of the last extension at each face, 0: in the water
    poisson *ppois;
    solver *psolv;
    std::vector<double> ctab_d,ctab_c;   // water fraction across a flat surface (height above it in cells)
    double dfull;             // distance (in cells) of the edge of the band of the surface
    std::vector<char> fluid,atbody;   // the sub-cell positions of the seeding in the fluid; the cells a floating body reaches
    bool fluidnew=false;      // the last pic_f::support changed them
    std::vector<double> cnorm,crad;   // per cell: kernel sum over the fluid, kernel radius
    long long added, removed, added_total, removed_total;
    double phitime;

    double printtime;
    int printcount;
    long long seeded, lost, lost_total, sent, sent_total;
    std::ofstream logout;

    // values per particle in the gathered output: x y z u v w id rank
    static const int NG = 10;
    static const int NF = sizeof(pic_data)/sizeof(double);
    static const int NH = 4;   // values per particle of the halo without velocities (pic_f::halo): x y z vol
};

// the mirror images of a particle across the walls of the domain
// self: the particle itself is in the list already, only its images are added
template<class F> void pic_f::redist_images(lexer *p, double x, double y, double z, bool self, F &&add)
{
    const bool d3 = p->j_dir==1;
    const double bx = 3.0*p->DXM, by = 3.0*p->DXM, bz = 3.0*p->DXM;
    double xs[2] = {x,x}, ys[2] = {y,y}, zs[2] = {z,z};
    int mx=1, my=1, mz=1;

    // (the inflow and the waves at the boundary have particles behind it, pic_f_inflow.cpp, pic_f_waves.cpp)
    if(x-xglo_s<bx)
    {
    if(!inflowsrc)
    xs[mx++] = 2.0*xglo_s - x;
    }
    else if(xglo_e-x<bx && !outflowsrc)
    xs[mx++] = 2.0*xglo_e - x;

    if(d3)
    {
    if(y-yglo_s<by)
    ys[my++] = 2.0*yglo_s - y;
    else if(yglo_e-y<by)
    ys[my++] = 2.0*yglo_e - y;
    }

    if(z-zglo_s<bz)
    zs[mz++] = 2.0*zglo_s - z;
    else if(zglo_e-z<bz)
    zs[mz++] = 2.0*zglo_e - z;

    for(int a1=0; a1<mx; ++a1)
    for(int a2=0; a2<my; ++a2)
    for(int a3=0; a3<mz; ++a3)
    if(!self || a1+a2+a3>0)
    add(xs[a1],ys[a2],zs[a3]);
}

#endif
