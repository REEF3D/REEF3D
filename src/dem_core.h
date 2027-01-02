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
DEM core: rigid particles of arbitrary shape (level-set DEM) with
non-smooth contact dynamics (Moreau-Jean time stepping, velocity-level
impulses, Coulomb friction cone, projected Gauss-Seidel).

The core is independent of the flow solvers. Fluid coupling is done by
the adapter class dem_f, which sets the per-body external loads,
implicit drag coefficients and added mass before each step, and which
may supply extra contacts (e.g. against the REEF3D topo/solid level set).
--------------------------------------------------------------------*/

#ifndef DEM_CORE_H_
#define DEM_CORE_H_

#include<Eigen/Dense>
#include<vector>
#include<string>
#include<functional>
#include<unordered_map>
#include<cstdint>

using namespace std;

typedef Eigen::Vector3d dem_vec;
typedef Eigen::Matrix3d dem_mat;
typedef Eigen::Quaterniond dem_quat;

enum dem_shape_type
{
    DEM_SPHERE = 0,
    DEM_BOX = 1,
    DEM_CYLINDER = 2,
    DEM_ELLIPSOID = 3,
    DEM_MESH = 4
};

struct dem_material
{
    double rho = 2650.0;
    double friction = 0.5;
    double restitution = 0.3;
    double rolling = 0.0;       // rolling friction mu_r: moment up to mu_r r_eff P_n against rolling
    double twisting = 0.0;      // twisting friction mu_t: moment up to mu_t r_eff P_n about the normal
};

class dem_shape
{
public:
    dem_shape() = default;

    // builders, all shapes are centred at their centroid and aligned with their principal axes
    void build_sphere(double r);
    void build_box(double lx, double ly, double lz);
    void build_cylinder(double r, double length);             // axis along body z
    void build_ellipsoid(double a, double b, double c, int res);
    // ASCII or binary STL. pad: distance from the surface up to which the level-set grid reaches (the
    // radius of the largest sphere that can lie on the shape, whose centre is tested); at least 3 cells
    bool build_mesh(const string &file, double scale, int res, double pad=0.0);
    // the hull of a floating body (6DOF): triangles (nine numbers each) in the frame of the body, which is
    // kept (origin at its centre of gravity), group: the closed part of the hull they belong to. A hull is
    // large against the particles that lie on it, so its distance comes from the triangles themselves (a
    // tree of boxes, exact up to the edges) and not from a grid over the hull. spacing: size of the
    // intervals in which its edges are searched, following the particles. false: message in err
    bool build_hull(const vector<double> &xyz, const vector<int> &group, double spacing, string &err);

    void make_nodes(double spacing);
    void make_quadrature(int n);

    // wet fraction of the quadrature cell with its centre at the height zq, for the water level eta
    // and the orientation R of the particle: 1 fully below, 0 fully above, linear in between over the
    // vertical extent of the cell, which is returned in hz
    double wet_fraction(const dem_mat &R, double zq, double eta, double &hz) const;

    // signed distance in body frame (negative inside) and its gradient
    double sdf(const dem_vec &y) const;
    // the same where only values below cut matter: farther than cut from the box around an STL shape
    // the distance to that box is returned (not larger than the distance to the shape, not below cut)
    double sdf_cut(const dem_vec &y, double cut) const;
    double box_distance(const dem_vec &y) const;
    dem_vec sdf_grad(const dem_vec &y) const;
    // hollow STL shape, sphere of the radius r with its centre at y: the faces (up to three, normals n and gaps)
    // it touches within the margin in an inner corner. 0: not between faces, one contact from sdf and sdf_grad; -1: no contact
    int hollow_faces(const dem_vec &y, double r, double margin, dem_vec n[3], double gap[3]) const;

    // support points of curved and meshed shapes: the points of the surface farthest along the direction
    // d (body frame), i.e. the deepest points against a plane with the inward normal -d. Returns their
    // number (0: none, the surface nodes carry the contact) with a feature number for each:
    // cylinder: the two ends of the generator line (0 if d is along the axis: the rim nodes),
    // ellipsoid: the analytic point, mesh: the vertex; sphere and box: none
    int support(const dem_vec &d, dem_vec y[2], int feature[2]) const;
    static const int support_feature = 1<<24;      // above the node features (node | side<<23)

    // does the surface node q carry a contact with the normal n (body frame) against a plane or a grid
    // wall? Not where the support point is the exact contact and a node beside it
    // would act like the corner of a polygon (it takes the load ahead of the rolling point and brakes
    // the rolling): no node of an ellipsoid; of a cylinder not the nodes of the curved side, and not
    // those of the two rims while it lies on its side (normal more than 45 deg from the axis).
    // Between two particles the nodes stay: there they also keep the bodies apart where the support
    // iteration misses (penetration of a cylinder dropped on a box 0.7 -> 1.3 mm without them).
    bool node_contact(size_t q, const dem_vec &n, bool plane=false) const;
    bool node_normal(size_t q, const dem_vec &n) const;

    int type = DEM_SPHERE;
    dem_vec dim = dem_vec::Zero();      // sphere: (r,-,-) box: half extents, cylinder: (r,r,half length), ellipsoid: semi axes

    double volume = 0.0;
    double area = 0.0;
    double rbound = 0.0;                // bounding radius about centroid
    double deq = 0.0;                   // volume equivalent diameter
    double sphericity = 1.0;
    dem_vec inertia_unit = dem_vec::Zero();  // principal moments per unit density
    // STL: rotation from the principal (body) frame to the frame of the file, x_file - centroid = frame x_body.
    // A particle placed with the rotation R_user has R = R_user frame, so that zero angles show it as in the file
    dem_mat frame = dem_mat::Identity();

    // surface nodes (body frame) used for level-set contacts
    vector<dem_vec> nodes;
    vector<char> nodeside;              // cylinder: 1 node of the curved side, 2 node of a rim, 0 node of an end face;
                                        // STL: 0 corner, 3 edge, 4 inside of a flat face
    // STL: the sharp edges. nodeedge: edge of a node (-1 none). Between two particles the edges are
    // searched for their deepest point (dem_core::narrow) with the level set sampled at the ends of
    // edgens intervals (at least 2); the nodes on the edges are for the grid walls
    vector<int> nodeedge;
    vector<dem_vec> edgeend;            // two ends per edge (body frame)
    vector<int> edgenode;               // their nodes (-1: the vertex has no node of its own)
    vector<int> corners;                // STL: the nodes on corners
    // STL: flat faces and sharp edges only (the triangles on the two sides of every other edge lie in
    // one plane), and every vertex on a sharp edge has a node. Then corners and edges carry all contacts
    // with other particles; a rounded, finely triangulated shape needs its support point
    bool polyhedron = false;
    vector<int> edgens;                 // intervals per edge
    dem_vec bblo = dem_vec::Zero(), bbhi = dem_vec::Zero();   // STL: box around the vertices (body frame)
    double edgehmax = 0.0;              // STL: longest interval of the sharp edges

    // volume quadrature (body frame) used for buoyancy: cell centres, weights and the cell size
    // along the body axes
    vector<dem_vec> qp;
    vector<double> qw;
    dem_vec qh = dem_vec::Zero();

    // surface triangulation (body frame), used for output and meshes
    vector<dem_vec> vert;
    vector<int> tri;

    // hull: the places where a sphere touches it (centre y, body frame, outside): one per flat face, edge or
    // corner within the distance reach, none that is only a slope towards a closer one
    struct hull_point {dem_vec x, n; double d; int feature;};
    void hull_touch(const dem_vec &y, double reach, vector<hull_point> &out) const;
    // hull: the corners and the edges of the triangles that come closer to y than r
    void hull_near(const dem_vec &y, double r, vector<int> &cor, vector<int> &edg) const;
    bool hull() const {return !tree.empty();}

private:
    // hull: tree of boxes over the triangles, one root per closed part
    struct hull_node {dem_vec lo, hi; int first, count, right;};     // count 0: children this+1 and right
    vector<hull_node> tree;
    vector<int> order, root;
    vector<char> hole;                  // the part is the wall of a cavity (its normals point into it)
    vector<int> tricor, triedge;        // per triangle: its corners and sharp edges (three each, -1 none)
    vector<int> face, triedgeid;        // per triangle: its flat face, its edges (three)
    vector<dem_vec> fnormal, enormal, vnormal;  // of the triangles, their edges (three each), the vertices
    int build_tree(int first, int count, const vector<dem_vec> &mid);
    double hull_distance(const dem_vec &y, dem_vec *grad) const;
    void hull_triangles(const dem_vec &y, double r, vector<int> &out) const;

    void mesh_mass_properties(dem_vec &com, dem_mat &J, double &vol);
    void build_sdf_grid(int res, double pad=0.0);
    void finish_mesh_shape(bool rotate=true);
    double sdf_grid(const dem_vec &y) const;
    double ellipsoid_closest(const dem_vec &y, dem_vec &x) const;
    dem_vec sdf_grid_grad(const dem_vec &y, double *length=nullptr) const;
    double mesh_distance(const dem_vec &y, double &winding) const;
    void icosphere(int levels);

    // SDF grid
    dem_vec g0 = dem_vec::Zero();
    double gdx = 1.0;
    int gn[3] = {0,0,0};
    vector<float> sdfval;

    // STL: the largest distance of the winding number from a whole number at the grid points, and where
    // (body frame); values other than 0 and 1; centroid in the file
    bool hollow = false;                // not convex
    double winderr = 0.0;
    bool windover = false;
    dem_vec windpos = dem_vec::Zero(), com_file = dem_vec::Zero();
};

// per-particle data of the flow coupling (owned by the adapter, travels with the particle)
struct dem_cpl
{
    double rhof = 0.0, nuf = 0.0, epsf = 1.0, vsub = 0.0;
    dem_vec ufl = dem_vec::Zero(), ufl_old = dem_vec::Zero();
    dem_vec Fb = dem_vec::Zero(), Tb = dem_vec::Zero();
    int fluidcount = 0;
    bool ufl_valid = false;

    dem_vec Fibm = dem_vec::Zero(), Tibm = dem_vec::Zero();
    double mfl = 0.0, hvol = 0.0;
    dem_vec Fs[3] = {dem_vec::Zero(),dem_vec::Zero(),dem_vec::Zero()};
    dem_vec Ts[3] = {dem_vec::Zero(),dem_vec::Zero(),dem_vec::Zero()};

    dem_vec Ifl = dem_vec::Zero(), Lfl = dem_vec::Zero(), Ifl_old = dem_vec::Zero(), Lfl_old = dem_vec::Zero();
    bool Ifl_valid = false;
    dem_vec Gold = dem_vec::Zero(), GTold = dem_vec::Zero();     // the load of the fluid on a resolved particle in the last step
    int Gsteps = 0;

    dem_vec vprev = dem_vec::Zero(), wprev = dem_vec::Zero();
    dem_vec Ffp = dem_vec::Zero(), Fhyd = dem_vec::Zero();
    double sw[4] = {0.0,0.0,0.0,0.0};
    double aself = 0.0;         // own contribution to the solid fraction at the centroid
    dem_vec Aq = dem_vec::Zero();   // E 26: sum qw r x (u_q - u_mean) over the submerged quadrature points
    double vq = 0.0;                // E 26: submerged quadrature volume
    dem_vec xpor = dem_vec::Zero(); // E 28: the place of the particle in the porosity of the flow, follows it with the time E 30
    int basemode = 0;
    // lift (E 32, E 33): fluid vorticity at the centroid, fluid velocity at the top and bottom of the
    // particle (along -g), and the lift force of the step (its reaction goes to the fluid)
    dem_vec wfl = dem_vec::Zero(), uT = dem_vec::Zero(), uB = dem_vec::Zero(), Flift = dem_vec::Zero();
    // fluid acceleration (E 22): (u - v).grad u at the centroid, the part of Du/Dt that the change of the
    // fluid velocity along the particle path does not contain
    dem_vec aconv = dem_vec::Zero();
    // CFD unresolved (E 36): the fluid velocity at the particle without its own disturbance, made from
    // ufl (the sampled velocity) at the start of each fluid step, used by the drag and the lift of that
    // step (not sent with the particle: set again before it is used)
    dem_vec uund = dem_vec::Zero();
};

struct dem_body
{
    int shape = 0;
    int mat = 0;
    int id = 0;
    bool fixed = false;
    bool active = true;
    int mode = 0;               // 0 unresolved, 1 resolved (set by the adapter)

    // domain decomposition: tier 0 particles are owned by one rank and appear as ghosts on the
    // neighbours, tier 1 (large) particles are replicated on all ranks
    int tier = 0;
    int owner = 0;
    bool ghost = false;
    dem_vec vs = dem_vec::Zero(), ws = dem_vec::Zero();    // velocities at the last solver synchronisation
    dem_vec vps = dem_vec::Zero(), wps = dem_vec::Zero();
    double split = 1.0;         // number of ranks that solve contacts of the particle
    bool loaded = false;        // a contact of the last DEM step carried an impulse (on any rank; set by the adapter)

    dem_cpl cpl;

    double m = 0.0;             // mass
    dem_vec Ib = dem_vec::Zero(); // principal inertia (body frame)

    dem_vec x = dem_vec::Zero();
    dem_quat q = dem_quat::Identity();
    dem_vec v = dem_vec::Zero();
    dem_vec w = dem_vec::Zero(); // angular velocity, world frame
    dem_vec vold = dem_vec::Zero();
    dem_vec wold = dem_vec::Zero();
    dem_vec vp = dem_vec::Zero();   // split-impulse pseudo velocities (position correction only)
    dem_vec wp = dem_vec::Zero();

    // loads set by the adapter before each step (not including gravity)
    dem_vec F = dem_vec::Zero();
    dem_vec T = dem_vec::Zero();

    // implicit drag: F_d = K (uf - v), T_d = Kr (-w), added mass madd with fluid acceleration af
    double K = 0.0;
    double Kr = 0.0;
    double madd = 0.0;
    dem_vec uf = dem_vec::Zero();
    dem_vec af = dem_vec::Zero();

    // of a structure outside the fluid (CORAL's lines): force, torque, and the inertia and rotational damping that keep a
    // light particle under a stiff contact from being shaken; no part of the hydrodynamic force and its reaction
    dem_vec Fe = dem_vec::Zero();
    dem_vec Te = dem_vec::Zero();
    double me = 0.0;
    double Kre = 0.0;

    // a floating body (6DOF) that the particles touch: its motion belongs to the 6DOF module. It takes part in
    // the contacts of a step only, with its own acceleration there (acc, alp: fluid, weight, moorings) and the
    // directions in which a contact can move it (mov, 0 for a fixed or prescribed one); no contacts with
    // walls and with other bodies
    bool structure = false;
    dem_vec acc = dem_vec::Zero(), alp = dem_vec::Zero();
    dem_vec mov = dem_vec::Ones(), mow = dem_vec::Ones();
    dem_mat Is = dem_mat::Identity();   // inertia (body frame)
    dem_vec shift = dem_vec::Zero(), turn = dem_vec::Zero();    // displacement and rotation by the split impulses

    // work
    dem_vec invm = dem_vec::Zero();  // diagonal inverse mass in world frame (2D masks)
    dem_mat invI = dem_mat::Zero();  // inverse inertia in world frame
    dem_mat R = dem_mat::Identity();
};

struct dem_contact
{
    int a = -1;                 // body receiving +P
    int b = -1;                 // second body, <0 for a wall
    uint64_t key = 0;
    dem_vec x = dem_vec::Zero();
    dem_vec n = dem_vec::UnitZ();  // unit normal pointing from b to a
    double gap = 0.0;
    double mu = 0.5;
    double e = 0.3;
    dem_vec vwall = dem_vec::Zero();

    // solver work
    dem_vec t1,t2,ra,rb;
    dem_mat Wl;
    dem_vec P = dem_vec::Zero();    // local impulse (n,t1,t2)
    double target = 0.0;
    double stab = 0.0;
    double Pp = 0.0;            // split-impulse normal pseudo impulse
    double un0 = 0.0;
    bool speculative = false;
    bool keep = false;          // not removed by the manifold reduction (support points)
    int idle = 0;               // sweeps in a row without impulse (solver)
    // rolling and twisting friction: angular impulse (n,t1,t2) on the relative angular velocity,
    // bounded by rt P_n about the normal and rr P_n in the tangent plane (rr = mu_r r_eff, rt = mu_t r_eff)
    dem_vec M = dem_vec::Zero();
    double rr = 0.0, rt = 0.0, reff = 0.0;
};

struct dem_plane
{
    dem_vec n = dem_vec::UnitZ();   // unit normal pointing into the domain
    double d = 0.0;                 // plane: n.x = d
};

class dem_core;

// hooks for the distributed solver:
//  ghosts: ghost update after the free velocities
//  split:  count, per particle, the ranks that solve contacts of it (dem_body::split)
//  sync:   return the velocity corrections of ghosts and replicated particles to their owners and
//          send back the new velocities (mode 0: velocities, 1: pseudo velocities); with final==true
//          it also returns the global residual
// Contacts of particles shared by several ranks are swept in colour phases (ranks of one colour at a
// time, no two ranks sharing a particle have the same colour), so the distributed solver is a
// Gauss-Seidel iteration with a particular contact order, as on one rank.
struct dem_hooks
{
    std::function<void(dem_core&)> ghosts;
    std::function<void(dem_core&)> split;
    std::function<double(dem_core&, int, double, bool)> sync;
    std::function<double(double)> maxall;     // global maximum
    int ncolors = 1;
    int mycolor = 0;
};

class dem_core
{
public:
    dem_core() = default;

    // wall callback: adds contacts for the given margin; must give identical results on all ranks
    typedef std::function<void(dem_core&, double, vector<dem_contact>&)> wallfunc;

    void initialize();
    void step(double dt, const wallfunc &walls, const dem_hooks *hooks=nullptr);

    // contact ownership in the domain decomposition
    bool mine(int a, int b) const;
    int myrank = 0;
    double vref_ext = 0.0;      // global velocity scale for the residual (0: local)
    double cachedt = 0.0;       // length of the last step, of the warm-start impulses (0: none yet; set after a restart)
    double vmax_ext = 0.0;      // global max particle velocity (distributed contact margin)

    double kinetic_energy() const;
    double max_velocity() const;
    double min_rbound() const;

    uint64_t make_key(int a, int b, int feature) const;

    // checkpoints: the warm-start caches of the last step (key in two 32-bit halves, then the values)
    void cache_state(vector<double>&) const;
    void cache_restore(const vector<double>&, size_t&);

    vector<dem_shape> shapes;
    vector<dem_material> mats;
    vector<dem_body> bodies;
    vector<dem_plane> planes;
    dem_material wallmat;

    dem_vec gravity = dem_vec(0.0,0.0,-9.81);
    bool plane2D = false;       // restrict motion to the x-z plane (REEF3D 2D: j_dir==0)

    // solver parameters
    int maxiter = 1000;
    double tol = 1.0e-4;
    double theta = 0.5;         // Moreau-Jean midpoint for contact activation
    double beta = 0.2;          // penetration stabilisation
    double slop = 1.0e-5;       // allowed penetration [m], at most 1 % of the smallest bounding radius (initialize)
    double vstab_max = 0.5;     // max stabilisation velocity [m/s]
    double vrest = 1.0e-3;      // restitution threshold velocity
    double warmstart = 1.0;
    int manifold = 6;           // max contacts kept per body pair and normal cluster (0: keep all)
    int pseudoiter = 50;        // split-impulse iterations
    double sor = 1.0;           // relaxation factor of the Gauss-Seidel updates
    int inner = 2;              // passes over the contacts of one body pair within a sweep
    int marginmode = 1;         // contact margin per pair from velocity bounds of the particles (0, for the unit test: one for the step from the fastest particle)
    int idleskip = 8;           // contacts without impulse are visited in every n-th sweep only (0: in all)
    int polishstart = 20;       // resting contacts: sweeps before the first exact solve of the sticking contacts (polish)
    int polishevery = 40;       // sweeps to the next attempt, doubled after each (0: no polish)

    // the work of a step on several threads: parfor(n,f) calls f(0) .. f(n-1), in any order and at the same time, and returns when all
    // are done (empty: one after the other, as in REEF3D, where every rank has its own core). The results do not depend on it.
    // coloured: the sweeps go over groups of body pairs without a common movable body, so that the pairs of a group can be
    // solved at the same time; another order of the contacts than without it, the same for any number of threads
    std::function<void(int,const std::function<void(int)>&)> parfor;
    bool coloured = false;

    // statistics of the last step
    // restitution in water (E 35): e = e_dry exp(-35/St), St = m* u_n/(6 pi mu r*^2) with the reduced
    // mass (added mass coefficient wetrest_ca) and reduced radius of the pair and the fluid at the
    // particles (dem_cpl::rhof, nuf, fluidcount); for a sphere on a wall St = (rho_p + C_a rho_f) d u_n/(9 mu)
    bool wetrest = false;
    double wetrest_ca = 0.5;
    double wet_restitution(const dem_contact &C, double un) const;
    double dtstep = 0.0, marginstep = 0.0;   // time step and contact margin of the current step (manifold reduction)
    int broadphase = 1;            // 0: all pairs are tested (reference for the test of the broad phase)
    int ncontacts = 0;
    int iterations = 0;
    int polished = 0;           // accepted polish attempts
    double residual = 0.0;
    double maxpen = 0.0;

    vector<dem_contact> contacts;
    vector<dem_contact> dropped;        // points left out by the manifold reduction (reduce, complete)

    // helpers for wall/other contact generators
    dem_vec node_world(const dem_body &B, const dem_vec &y) const {return B.x + B.R*y;}

private:
    void update_mass(double dt);
    void detect(double margin);
    struct narrow_work
    {
        vector<double> edgephi,nodephi;     // level set along an edge and at the nodes
        vector<dem_vec> nodey;              // nodes in the frame of the other body
        vector<char> nodeyset;
        vector<int> cor,edg;                // of a hull: corners and edges near the other body
        vector<dem_shape::hull_point> touch;
    };
    narrow_work nwork;
    void narrow(int a, int b, double margin, vector<dem_contact> &contacts, narrow_work &w);
    void each(int n, const std::function<void(int)> &f) const;
    void planes_contacts(double margin);
    void reduce();
    void reduce_pairs(size_t s, size_t send, vector<dem_contact> &out, vector<dem_contact> &left);
    void colour();
    vector<vector<vector<int>>> colours;        // per colour the contacts in pieces of some body pairs
    void prepare(double dt);
    void prepare_contact(int c, double dt, bool warm);
    bool complete(double dt);
    void solve(double dt);
    void solve_checked(double dt);
    vector<dem_vec> vfree, wfree;               // velocities before the contacts (solve_checked)
    vector<double> work, vimp;
    void integrate(double dt);
    dem_vec gyro_free(const dem_body &B, double dt) const;

    // relative velocity at a contact and an impulse on its bodies: the inner loop of the solver sweeps
    inline void apply(int c, const dem_vec &Pw)
    {
        dem_contact &C = contacts[c];
        dem_body &A = bodies[C.a];
        if(!A.fixed)
        {
            A.v += A.invm.cwiseProduct(Pw);
            A.w += A.invI*(C.ra.cross(Pw));
        }

        if(C.b>=0)
        {
            dem_body &B = bodies[C.b];
            if(!B.fixed)
            {
                B.v -= B.invm.cwiseProduct(Pw);
                B.w -= B.invI*(C.rb.cross(Pw));
            }
        }
    }
    // angular impulse Mw on a, -Mw on b (rolling and twisting friction)
    inline void apply_moment(const dem_contact &C, const dem_vec &Mw)
    {
        dem_body &A = bodies[C.a];
        if(!A.fixed)
        A.w += A.invI*Mw;
        if(C.b>=0)
        {
            dem_body &B = bodies[C.b];
            if(!B.fixed)
            B.w -= B.invI*Mw;
        }
    }
    double sweep_rolling(dem_contact &C);
    void apply_pseudo(int c, double Pn);
    double sweep(const vector<int> &idx, bool reverse, bool full=true);
    double sweep_pseudo(const vector<int> &idx, bool reverse);
    double sweep_all(const vector<int> &idx, bool reverse, bool full, bool pseudo);
    bool polish(const vector<int> &idx, double vtol);
    double margin_of(double vb) const;
    double pair_margin(int a, int b) const;
    vector<double> vbound;                      // velocity bound of each particle in this step (marginmode 1)
    vector<std::pair<int,int>> pairs;           // pairs of the broad phase
    bool pairlist = false;
    double vmaxstep = 0.0;
    inline dem_vec relvel(const dem_contact &C) const
    {
        const dem_body &A = bodies[C.a];
        dem_vec u = A.v + A.w.cross(C.ra);

        if(C.b>=0)
        {
            const dem_body &B = bodies[C.b];
            u -= B.v + B.w.cross(C.rb);
        }
        else
        u -= C.vwall;

        return u;
    }

    const dem_hooks *hk = nullptr;
    unordered_map<uint64_t,dem_vec> cacheP;     // world impulse of last step
    unordered_map<uint64_t,double> cacheU;      // approach velocity of speculative contacts
    unordered_map<uint64_t,dem_vec> cacheM;     // world angular impulse of last step (rolling, twisting)
};

#endif
