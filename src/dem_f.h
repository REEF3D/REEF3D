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
Author: Hans Bihs
--------------------------------------------------------------------*/

/*--------------------------------------------------------------------
dem_f: REEF3D adapter of the DEM core.

Coupling modes (ctrl E 11):
 0 dry        no fluid forces
 1 unresolved particles smaller than the grid: drag (Haider-Levenspiel with
              Di Felice voidage correction, implicit in the DEM step), buoyancy from
              volume quadrature, added mass and fluid acceleration, optional lift
              (E 32 shear lift Saffman-Mei or bed grains, E 33 Magnus); the reaction is
              spread to the fluid momentum with a compact kernel
 2 resolved   particles larger than the grid: direct forcing of the fluid velocity
              at markers on the particle surface (dem_f_markers.cpp), hydrodynamic
              force from the volume integral of the forcing (Uhlmann 2005)
 3 hybrid     per particle, resolved if d_eq/dx >= E 12, else unresolved

Domain decomposition (dem_f_mpi.cpp): small particles are owned by the rank
holding their centroid and appear as ghosts on neighbouring ranks; large
particles (E 24) are replicated. Fluid data and forces are evaluated on the rank
that owns the evaluation point and returned to the particle's owner.
--------------------------------------------------------------------*/

#ifndef DEM_F_H_
#define DEM_F_H_

#include"dem.h"
#include"dem_core.h"
#include"increment.h"
#include<vector>
#include<string>
#include<unordered_map>
#include<map>
#include<functional>
#include<array>

class lexer;
class fdm;
class fdm_nhf;
class ghostcell;
class field;
class field1;
class field2;
class field3;
class field4a;
class slice;

using namespace std;

// serialisation helpers for the particle exchange
struct dem_writer
{
    vector<double> &b;
    explicit dem_writer(vector<double> &buf) : b(buf) {}
    void d(double v) {b.push_back(v);}
    void v(const dem_vec &x) {b.push_back(x(0)); b.push_back(x(1)); b.push_back(x(2));}
    void q(const dem_quat &x) {b.push_back(x.w()); b.push_back(x.x()); b.push_back(x.y()); b.push_back(x.z());}
    void m(const dem_mat &x) {for(int r=0; r<3; ++r) for(int c=0; c<3; ++c) b.push_back(x(r,c));}
};

struct dem_reader
{
    const vector<double> &b;
    size_t pos;
    dem_reader(const vector<double> &buf, size_t start) : b(buf), pos(start) {}
    double d() {return b[pos++];}
    int i() {return int(llround(b[pos++]));}
    dem_vec v() {dem_vec x(b[pos],b[pos+1],b[pos+2]); pos+=3; return x;}
    dem_quat q() {dem_quat x(b[pos],b[pos+1],b[pos+2],b[pos+3]); pos+=4; return x;}
    dem_mat m() {dem_mat x; for(int r=0; r<3; ++r) for(int c=0; c<3; ++c) x(r,c)=b[pos++]; return x;}
};

class dem_f final : public dem, public increment
{
public:
    dem_f(lexer*, ghostcell*);
    virtual ~dem_f();

    void start_cfd(lexer*, fdm*, ghostcell*) override final;
    void ini_bodies_cfd(lexer*, fdm*, ghostcell*) override final;
    void start_nhflow(lexer*, fdm_nhf*, ghostcell*) override final;

    void forcing_cfd(lexer*, fdm*, ghostcell*, int, double, field&, field&, field&, bool) override final;
    void forcing_nhflow(lexer*, fdm_nhf*, ghostcell*, int, double, double*, double*, double*, slice&, bool, bool) override final;

    // checkpoints (P 48, I 45), dem_f_ckpt in dem_f.cpp
    void ckpt_state(lexer*, std::vector<double>&, std::vector<double>&) override final;
    bool ckpt_restore(lexer*, const std::vector<double>&, const std::vector<std::vector<double>>&, bool) override final;
    double* ckpt_alpha() override final {return ALPHAV;}

    // the lines of REEF3D::CORAL (dem_f_lines.cpp)
    bool line_setup(lexer*, ghostcell*, double) override final;
    const std::vector<dem_shape>* line_shapes() const override final {return &core.shapes;}
    void line_bodies(lexer*, ghostcell*, const std::vector<double>&, std::vector<dem_body>&) override final;
    void line_loads(const std::vector<dem_line_load>&) override final;

    // floating bodies (dem_f_6dof.cpp)
    void structures(sixdof*) override final;

private:
    // checkpoints: the restore waits for the set-up of the first step (ckpt_apply)
    void ckpt_apply(lexer*, ghostcell*);
    void ckpt_pack_full(vector<double>&, const dem_body&, const vector<int>&);
    void ckpt_unpack_full(dem_reader&, dem_body&, vector<int>&);
    bool ckpt_pending = false;
    bool ckpt_same = false;
    int ckpt_version = 2;       // 2: with the contact flag dem_body::loaded, 3: and the floating bodies, 4: and dem_cpl::xpor
    void ckpt_check(ghostcell*, const vector<dem_body>&);
    vector<int> idshape, idmat;     // shape and material of every particle of dem.txt, by its id
    vector<double> ckpt_global;
    vector<vector<double>> ckpt_ranks;

    // setup
    void read_input(lexer*, ghostcell*);
    void ini(lexer*, ghostcell*);
    void ini_cfd(lexer*, ghostcell*);
    void ini_nhflow(lexer*, ghostcell*);

    // time step
    void set_loads(lexer*, ghostcell*);
    void sync(lexer*, ghostcell*);
    void deactivate(lexer*);
    bool outside(lexer*, const dem_body&) const;
    void check_state(lexer*, ghostcell*, const string&);
    void floor_nhflow(lexer*, fdm_nhf*, ghostcell*);
    double zfloor = -1.0e30;    // NHFLOW: lowest point of the bed and of the wall planes of dem.txt that carry
    // release times of dem.txt (by particle id, 0: from the start): a particle with a release time
    // waits inactive at its place and takes part from the first step that starts at or after that time
    void release(lexer*, ghostcell*);
    vector<double> trelease;
    int substeps(lexer*, ghostcell*);
    void setup(lexer*, ghostcell*);             // once, at the first step or from line_setup
    void line_apply(dem_body&, double dt) const;
    unordered_map<int,dem_line_load> lineload;  // of every particle that a line pushed, by its id
    double linereach = 0.0;

    // contacts with the floating bodies of the 6DOF module (dem_f_6dof.cpp)
    struct hullbody
    {
        int nb = 0, shape = 0, mat = 0;
        bool seen = false, in = false;
        dem_vec v = dem_vec::Zero(), w = dem_vec::Zero();   // velocities at the start of the last step
        dem_vec F = dem_vec::Zero(), T = dem_vec::Zero();   // contact force and moment about the CoG
    };
    void hull_setup(lexer*, ghostcell*);
    void hull_insert(lexer*, ghostcell*);
    void hull_remove(lexer*, ghostcell*);
    sixdof *p6dof = nullptr;
    vector<hullbody> hulls;
    vector<double> hullstate;           // of a checkpoint
    bool hullini = false;

    // point ownership in the domain decomposition
    bool owns(lexer*, double, double, double);

    // CFD coupling
    void fluid_cfd(lexer*, fdm*, ghostcell*);
    void feedback_cfd(lexer*, fdm*, ghostcell*);
    void walls_cfd(lexer*, fdm*, ghostcell*, double, vector<dem_contact>&);
    // distance to the grid walls; surf 0: the nearest, 1: topo (bed), 2: solid only
    double wallphi_cfd(lexer*, fdm*, double, double, double, int surf=0);

    // NHFLOW coupling
    void fluid_nhflow(lexer*, fdm_nhf*, ghostcell*);
    void feedback_nhflow(lexer*, fdm_nhf*, ghostcell*);
    bool solid_nhflow(lexer*) const;
    void walls_nhflow(lexer*, fdm_nhf*, ghostcell*, double, vector<dem_contact>&);
    double wallphi_nhflow(lexer*, fdm_nhf*, double, double, double, int surf=0);
    // the contacts of all particles with the grid walls: dist(x,y,z,surf) is the distance, has[surf] tells
    // whether there is the surface 1 (topo, bed), 2 (solid)
    void walls_grid(lexer*, ghostcell*, double, vector<dem_contact>&, const bool*,
                    const std::function<double(double,double,double,int)>&);
    static const int solid_feature = 1<<27;     // in the feature number of a contact with the solid

    // domain decomposition
    void decomp_ini(lexer*, ghostcell*);
    double halo(const dem_body&);
    bool in_box(int, const dem_vec&);
    int find_owner(const dem_vec&);
    int nearest_owner(const dem_vec&);
    double boxdist(int, const dem_vec&);
    void p2p(ghostcell*, vector<vector<double>>&, vector<vector<double>>&);
    void rebuild_maps();
    void erase_ghosts();
    void ghost_exchange(lexer*, ghostcell*);
    void pack_body(vector<double>&, const dem_body&);
    void unpack_body(dem_reader&, dem_body&);
    void migrate(lexer*, ghostcell*);
    void reduce_owner(ghostcell*, vector<double>&, int, bool, bool);
    void owner_to_ghosts(ghostcell*, vector<double>&, int);
    double sync_solver(ghostcell*, int, double, bool);
    void mass_split(ghostcell*);
    void route_walls(lexer*, ghostcell*, const vector<double>&, vector<dem_contact>&);
    void global_stats(ghostcell*, double&, double&, double&);
    void mark_loaded(ghostcell*);
    void gather_output(ghostcell*, vector<dem_body>&);
    void run_step(lexer*, ghostcell*, const dem_core::wallfunc&);

    int myrank = 0, nproc = 1;
    vector<double> boxes;
    double p_gmax[3] = {1.0e30,1.0e30,1.0e30};
    double rmax0 = 0.0;
    vector<int> partners, partner_index;
    vector<vector<int>> ghostdest;
    unordered_map<int,int> gid2loc;
    vector<int> tier1idx;
    int nglobal = 0;
    int ncolors = 1, mycolor = 0;

    // common
    void drag(lexer*, int, double, double, double);
    double heaviside(double, double);

    // grid point relative to a particle centre; in 2D the y offset is ignored (x-z slab)
    dem_vec relpos(lexer*, double, double, double, const dem_vec&);
    double kernel(double, double);
    double kradius(int);        // momentum kernel radius of a particle
    double vradius(int);        // solid fraction kernel radius
    void cellrange(lexer*, int, double, int&, int&, int&, int&, int&, int&);
    void porosity_place(lexer*);
    void solidfraction_nhflow(lexer*, fdm_nhf*, ghostcell*, const vector<char>&, double*, bool);

    // output
    void print(lexer*, ghostcell*, bool);
    // time of the particle state: the DEM step of a fluid step is taken before the fluid time
    // advances, so after it the state is that of simtime + dt
    double tstate = 0.0;
    void print_vtp(lexer*, const vector<dem_body>&);
    void print_state(lexer*, const vector<dem_body>&);
    void print_contact(lexer*, ghostcell*);

    // contact loads (REEF3D_DEM/REEF3D-DEM-contact.dat): impulse and angular impulse of the particles on
    // the wall planes of dem.txt, on the grid walls and on the fixed particles, summed over the DEM steps
    // of the fluid step. Six values per target: planes, grid walls, fixed particles (order of dem.txt), floating bodies
    void contact_loads();
    vector<double> cload;
    vector<int> fixedid;
    vector<dem_vec> fixedx;
    std::map<int,int> fixedslot;
    void print_log(lexer*, ghostcell*);

    dem_core core;

    int solver;                 // 6 CFD, 5 NHFLOW
    int coupling;
    bool initialized;
    bool started;       // the first step has begun: checkpoint applied or first output written
    int nb;

    string infile;
    double node_spacing_factor;
    int sdf_res, quad_res;
    int gridwalls;

    // resolved: hydrodynamic force from the forcing, fluid mass inside the particle
    void combine_stages(lexer*, ghostcell*, int, double);
    bool rkwarn = false;
    double dxs = 1.0;           // horizontal grid length scale (NHFLOW: DXM mixes in the sigma spacing)

    // resolved: fluid momentum and angular momentum inside the particles (Kempe & Froehlich 2012)
    void internal_cfd(lexer*, fdm*, ghostcell*);
    void bodies_cfd(lexer*, fdm*, ghostcell*);
    field& density_cfd(lexer*, fdm*);
    double bodydist(const dem_body&, const dem_vec&) const;
    void internal_nhflow(lexer*, fdm_nhf*, ghostcell*);
    double dt_old;

    // resolved: forcing at markers on the surface (dem_f_markers.cpp)
    struct marker {dem_vec x; double w;};               // place in the frame of the shape, weight
    struct marker_cell {int i,j,k,q; double w,dV,m; bool mine;};     // kernel, volume, mass (NHFLOW: volume)
    struct marker_support {int body; dem_vec r; double sum, w; vector<marker_cell> cells;};
    std::map<std::array<long,4>,vector<marker>> markerset;
    const vector<marker>& markers(int, const dem_vec&);
    void marker_cells(lexer*, int, slice*, vector<marker_support>&);
    double marker_slip(const marker_support&, int, const std::function<double(const marker_cell&)>&) const;
    void markers_cfd(lexer*, fdm*, ghostcell*, double, int, field&, field&, field&, field&);
    void markers_nhflow(lexer*, fdm_nhf*, ghostcell*, double, int, double*, double*, double*, slice&);
    double forced(const dem_body&, const dem_vec&) const;


    // CFD source fields and solid fraction
    field1 *Sx;
    field2 *Sy;
    field3 *Sz;
    field4a *ALPHA;
    std::vector<double> un[3];   // single phase: the velocity at the start of the step (internal_cfd)
    field4a *ROW;       // single phase: the density of the water, 0 without water (density_cfd)

    // NHFLOW source arrays and solid fraction
    double *SX,*SY,*SZ,*ALPHAV;
    // NHFLOW: point-implicit drag coefficient and the velocities it was evaluated with (E 27),
    // solid fraction for the porosity (E 28)
    double *SD,*UFB,*VFB,*WFB,*ALPHAP;
    int multipoint, fimplicit, pormode, fixeddrag, porinit;

    // NHFLOW: 4-point Peskin kernel spreading of a point load onto the sigma grid (E 26)
    double peskin(double) const;
    template<class F> void peskin_spread(lexer*, fdm_nhf*, const dem_vec&, F&&);
    bool fluidcoupled(const dem_body&) const;

    // lift of unresolved particles (E 32, E 33, E 34): the samples of the flow at the particle
    // (vorticity, velocity at the top and bottom) and the lift force from them
    static const int nlift = 9;
    static const int nacc = 3;
    dem_mat velgrad(int, const std::function<dem_vec(const dem_vec&)>&, double);
    void acc_sample(int, const std::function<dem_vec(const dem_vec&)>&, const dem_vec&, double, double*);
    void lift_sample(int, const std::function<dem_vec(const dem_vec&)>&, double, double*);
    void lift_store(int, const double*, int);
    dem_vec lift(int);
    double planephi(const dem_vec&, dem_vec&) const;
    int liftmodel, magnus;
    double liftcoef;
    dem_vec upvec;

    // unresolved particles (CFD, E 36): the particle's own disturbance removed from the fluid velocity
    // sampled at the centroid
    dem_vec undisturbed(int, const dem_vec&);
    bool selfcorrected(const dem_body&) const;
    dem_vec quasi_reaction(const dem_body&) const;
    double selflimit(const dem_body&, double, double, double, double) const;
    const dem_vec& ufluid(int n) const {return selfcorrected(core.bodies[n]) ? core.bodies[n].cpl.uund : core.bodies[n].cpl.ufl;}
    dem_vec self_convective(int, const dem_vec&);
    double selfwidth(int);              // of a shape
    static double oseen_factor(double);
    void self_tables();
    int selfcorr;
    vector<vector<double>> selftab;     // per shape: Re_s I_h and Re_s J_h at log-spaced Re_s (self_tables)

    // parameters
    double hybrid_ratio, Ca, hs_factor, travel, kernel_cells, void_factor, flight;
    int fluidacc;
    int minsub, nsub;

    // output
    double printtime;
    int printcount;
    double steptime;
    int maxiter_used;
};

#endif
