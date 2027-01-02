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
// REEF3D::CORAL: flexible nets, ropes, chains, cloth and weights as one load with its own degrees of freedom: a net
// pen with its bottom ring ropes, centre weight, chains and lice skirt, a mussel or seaweed longline.
//
// Nodes are points with three generalized coordinates of the model (the displacement from the start position, global
// axes), or points fixed to a body (a collar node, a bottom ring, a hull) or to the ground. Everything between them is
// integrated in CORAL's implicit scheme (generalized-alpha) with analytic tangents, so the stiffness of the twine does
// not limit the time step.
//
// bars     twines of a net (a bar stands for the w/l twines within its tributary width) and segments of ropes and chains.
//          Tension T = EA (s + k2 s^2) at the strain q = (L - L0)/L0 + beta dq/dt, s(q) = 0 for q <= 0, then a
//          parabola up to q = 1e-4 and the straight line: a slack twine carries nothing, the damping never pushes, and T
//          has a continuous slope
//          compression: a bar that also carries compression (a stiff strut)
//          ropes with EI: bending at their inner nodes, energy EI/l (1 - cos phi) (fronds of seaweed, hoses)
// panels   the net between the twines: the screen force of coral_screen.h at the panel's mean velocity (its velocity
//          relative to the net), split evenly on its nodes; twine mass, buoyancy, added mass (Ca, isotropic) and
//          Froude-Krylov force on the nodes, by their submerged fraction
// ropes    Morison drag of the bars with a hydrodynamic diameter, normal and tangential, their mass, buoyancy, added mass
// cloth    impermeable fabric: isotropic constant-strain triangles with tension-field (wrinkling) theory: no
//          compression, uniaxial tension in wrinkled fabric; drag on its normal and tangential velocity
//          (coral_net_cloth.cpp), and the water it encloses (closed cages, coral_net_bag.cpp)
// nodes    weights and buoys: mass, volume, drag area
// contact  nodes on the seabed; nodes of a net against tubes (collar pipes, sinker tube, chains); chains against the
//          outside of a net (coral_net_contact.cpp)
// fish     crowded in a pen whose net is hauled in (coral_net_crowd.cpp): above the density at which they are packed they push
//          the net outwards
//
// Water: velocity, acceleration and free surface at the panels, ropes and weights, at their converged positions at the
// time of the evaluation (the nodes move little against a wave length within a step, as the mooring lines take it), plus
// the current; from CORAL's waves, or the resolved fluid of REEF3D (fluid_kinematics). Without a fluid that feels the
// net, the panels in the wake of others take the current times the wake factor (coral_net_shield.h). In a fluid that
// feels it (two_way), the momentum the net takes from the water goes back at fluid_points(): the mean over the steps
// since the last take_reaction().

#ifndef CORAL_NET_H_
#define CORAL_NET_H_

#include"coral/core/coral_load.h"
#include"coral/aqua/coral_screen.h"
#include"coral/aqua/coral_net_mesh.h"
#include"coral/hydro/coral_waves.h"
#include"coral/mooring/coral_seabed.h"
#include"coral/wind/coral_wind.h"
#include<functional>
#include<limits>
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    class biofouling;
    class net_shield;
    class net_blocks;

    // the netting of a panel
    struct net_props
    {
        screen_props screen;
        double l = 0.025;            // bar length (half mesh) [m]
        double rho_twine = 1140.0;   // [kg/m^3]
        double EA = 1000.0;          // stiffness of one twine [N]
        double k2 = 0.0;             // T = EA (s + k2 s^2)
        double beta = 1.0e-3;        // stiffness-proportional damping [s]
        double Ca = 1.0;             // added mass coefficient of the twine
        double T_break = 0.0;        // breaking load of one twine [N] (0: not given)
        double sag = 0.0;            // slack built in: L0 = (1 + sag) times the bar's length in the start position
        // twine per area of net: length 2/l (square meshes)
        double twine_length() const {return 2.0/l;}
        double twine_volume() const {return 0.25*M_PI*screen.d*screen.d*twine_length();}      // [m^3/m^2]
        double twine_mass() const {return rho_twine*twine_volume();}                          // [kg/m^2]
    };

    // a rope, chain or cable (bars) with its own mass and drag
    struct rope_props
    {
        double EA = 1.0e6, k2 = 0.0, beta = 1.0e-3;
        double mass = 0.0;           // per length in air [kg/m]
        double d = 0.02;             // volume-equivalent diameter [m]
        double D = -1.0;             // drag diameter (< 0: d)
        double Cdn = 1.2, Cdt = 0.05, Ca = 1.0;
        double EI = 0.0;             // bending stiffness [N m^2] (0: a rope or chain; fronds, hoses)
        double T_break = 0.0;
        bool compression = false;
        double r_contact = 0.0;      // > 0: contact radius against nets
    };

    struct weight_props
    {
        double mass = 0.0, volume = 0.0, CdA = 0.0, Ca = 0.5;
        double height = -1.0;        // vertical extent for the crossing of the surface (< 0: of the sphere of the volume)
    };

    // fabric of closed cages and lice skirts
    struct cloth_props
    {
        double Et = 5.0e5;           // stiffness times thickness [N/m]
        double nu = 0.3;
        double beta = 1.0e-3;
        double mass = 1.0;           // per area [kg/m^2]
        double rho = 1300.0;         // fabric density (buoyancy)
        double Cdn = 1.0;            // normal drag on 1/2 rho A |u_n| u_n (both faces)
        double Cdt = 0.01;           // friction along the fabric
        double Ca = 0.0;             // added mass normal to it: rho Ca per area times this length [m]
        double sag = 0.0;
        double T_break = 0.0;        // strength of the fabric [N/m]: told when it is reached, the fabric keeps its load
        double slack = 0.0;          // strain over which slack fabric becomes taut (0: at once)
        double eta = 0.0;            // viscous membrane force eta dE/dt [N s/m], also in slack fabric
    };

    struct contact_props
    {
        double k = 2.0e4;            // stiffness of a contact point [N/m]
        double c = 5.0;              // damping: the normal force times (1 - c v) with the velocity v apart [s/m]
        double mu = 0.3;             // friction coefficient
        double v_eps = 0.02;         // velocity of the regularized friction [m/s]
    };

    class net_system : public load
    {
    public:
        net_system(std::shared_ptr<const wave_kinematics> waves, double rho, double g, const std::string &name="net");
        ~net_system() override;

        // ---- set-up (before finish): positions in the global frame in the start configuration
        int add_node(const Vec3 &x);                                       // free
        int add_node(const model&, int body, const Vec3 &x);               // on a body or the ground (-1)
        void fix_node(const model&, int node, int body);                   // an existing node to a body or the ground
        // a node on the ground whose motion somebody else computes (nodes on a body outside of the model): its position and
        // velocity at the end of the next step
        void move_support(int node, const Vec3 &x, const Vec3 &v) {node_[node].x0 = x; node_[node].v0 = v;}
        int find_node(const Vec3 &x, double tol) const;                    // the nearest node within tol, -1: none
        Vec3 node_start(int i) const {return node_[i].x0;}

        // the panels and twines of a mesh; returns the part's index; node0: the index of the mesh's node 0
        int add_net(const net_mesh&, const net_props&, const std::string &name, int *node0=nullptr);
        // a rope between two nodes in n segments, unstretched length L (< 0: the distance); returns the part's index
        int add_rope(int a, int b, int n, const rope_props&, double L, const std::string &name);
        // a rope along existing nodes, unstretched length: that of each segment over (1 + strain)
        int add_rope_along(const std::vector<int> &nodes, const rope_props&, double strain, const std::string &name);
        // a rope that is eased or hauled in: its unstretched length from now on
        void set_rope_length(int part, double L);
        double rope_length(int part) const;
        // the body whose velocity the free nodes get at the start (the sails of a yacht under way)
        void set_carrier(int body) {carrier_ = body;}
        void carry_along(model&) const override;
        // a rope hauled in (v > 0) or paid out from t0 to t1 [m/s], down to the length L_min; several intervals add up
        void haul_rope(int part, double v, double t0, double t1, double L_min=0.1);
        // the same with a speed that is set while the model runs
        void set_haul_speed(int part, double v) {part_[part].haul_live = v;}
        // fish of the mass M [kg] in the closed net part k: packed at the density rho_lim [kg/m^3] of the water in the net,
        // above it they push the net under water outwards with the pressure K (rho/rho_lim - 1) [Pa]
        void set_crowd(int part, double M, double rho_lim, double K);
        double crowd_density(const model&, int part) const;
        // the water in the pen: the volume between a closed net part and the free surface
        double water_volume(const model&, int part) const;
        // a factor on the drag and lift of a net part (marine growth that is estimated from measurements)
        void set_drag_factor(int part, double f) {part_[part].drag = f;}
        // a current that may change while the model runs, added to the current without its ramp
        void set_live_current(std::shared_ptr<const Vec3> u) {live_ = std::move(u);}
        // the inner nodes of a rope with slack start on its catenary in still water, on the seabed if its lower end is there
        void drape(int part);
        // a bar of its own (no intermediate nodes); returns the bar's index
        int add_bar(int a, int b, const rope_props&, double L0=-1.0);
        // fabric on the triangles of a mesh (its quads split); nodes: existing nodes for the mesh's nodes (empty: new)
        int add_cloth(const net_mesh&, const cloth_props&, const std::string &name, std::vector<int> nodes={});
        void add_weight(int node, const weight_props&);
        // panel k of net part 'part' lies behind fabric (a lice skirt): no flow through it, the panels behind it in its wake
        void cover_panel(int part, int k) {covered_.push_back(part_[part].p0 + k);}
        // rope k lets go of its end b at the time t (a load case with a broken line)
        void set_failure(int part, double t) {part_[part].t_fail = t;}
        void name_node(int node, const std::string &name) {named_.push_back({name, node});}

        // the start positions of the free nodes moved (e.g. a deformed start)
        void set_start(int node, const Vec3 &x) {node_[node].x0 = x;}

        void set_current(const Vec3 &u) {current_ = u;}
        void set_current_profile(const std::vector<double> &z, const std::vector<Vec3> &u);
        void set_current_ramp(double t) {ramp_ = t;}
        Vec3 current_at(double z, double t) const;
        double nu = 1.35e-6;                                                // kinematic viscosity (sea water, 10 C)

        void set_seabed(std::shared_ptr<const seabed_surface> s, bool fluid_bed=false) {bed_ = std::move(s); fluid_bed_ = fluid_bed;}
        // contact of the nodes of net part a with the tubes (tube(): segments between nodes with a radius), of ropes with
        // a contact radius with the outside of the net
        void add_tube(int a, int b, double r) {tubes_.push_back({a, b, r});}
        void set_contact(const contact_props &c) {contact_ = c;}
        void set_fouling(int part, std::shared_ptr<const biofouling>);
        void set_shield(std::shared_ptr<net_shield>);
        // the wind on panels and ropes above the water (jump nets, bird nets), with the laws of the water at the density and
        // viscosity of air
        void set_wind(std::shared_ptr<const wind_inflow> w, double rho_air) {wind_ = std::move(w); rho_a_ = rho_air;}
        Vec3 wind_force(const model&, double t) const;

        // the enclosed water of a closed cage: cloth part k, the water level inside at the start (relative to the
        // free surface outside); filling: the water volume over the volume of the bag below that level
        void set_bag(int part, double head, double filling=1.0);
        // water pumped in (> 0) or out [m^3/s] from t0 to t1, leakage through the fabric per head [m/s per m]
        void set_bag_flow(double Q, double t0, double t1, double leak);
        // first sloshing mode of the enclosed water as a mass on a spring (default on)
        void set_bag_sloshing(bool b) {bag_slosh_ = b;}

        // cloth part k is a wall of the resolved water (coral_net_wall.cpp): no drag model, no model of enclosed water; its
        // load comes from the fluid solver. Returns the index of the wall. Before finish()
        int set_wall(int part);
        struct wall_load
        {
            std::vector<Vec3> f;                    // per node of the wall [N]
            std::vector<Mat3> C, M;                 // F = f - C (v - v0) - M a (empty: none)
            std::vector<Vec3> v;                    // v0
        };
        int nwalls() const {return (int)walls_.size();}
        const std::vector<int> &wall_nodes(int w) const {return walls_[w].node;}
        const std::vector<std::array<int,3>> &wall_triangles(int w) const {return walls_[w].tri;}   // of wall_nodes, outward normals
        int wall_part(int w) const {return walls_[w].part;}
        void set_wall_load(int wall, const wall_load&);

        // the masses on the nodes, the coordinates in the model; once after the set-up
        void finish(model&);

        // the model has been turned by R about p and moved by d after finish(): the free nodes with it
        void displace(model&, const Vec3 &p, const Mat3 &R, const Vec3 &d) const;

        // ---- load
        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int>&) const override;
        void coupled_coordinates(std::vector<int>&) const override;
        bool has_tangent() const override {return true;}
        bool changing_stiffness() const override {return true;}
        int threading() const override {return walls_.empty() ? 2 : 0;}
        bool search_first() const override {return cloth_.empty();}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;
        void commit(const model&, double t, double dt) override;
        void static_mode(const model&, double t, bool on) override;
        bool static_refresh(const model&, double t) override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        double potential(const model&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        // ---- state (converged)
        int nnodes() const {return (int)node_.size();}
        int nparts() const {return (int)part_.size();}
        const std::string &part_name(int k) const {return part_[k].name;}
        enum class kind {net, rope, cloth};
        // the panels of a part, the nodes of its top row
        std::vector<int> part_panels(int k) const;
        const std::vector<int> &part_top(int k) const {return part_[k].top;}
        kind part_kind(int k) const {return part_[k].k;}
        Vec3 position(const model&, int i) const;
        Vec3 velocity(const model&, int i) const;
        // tension of a bar [N]; of one twine of it
        double bar_tension(const model&, int b) const;
        double twine_tension(const model&, int b) const;
        // larger principal force per length of a cloth triangle [N/m]
        double fabric_force(const model&, int k) const;
        int nbars() const {return (int)bar_.size();}
        // hydrodynamic force of a part on itself (drag and lift of panels, ropes and cloth)
        Vec3 part_force(const model&, double t, int k) const;
        double part_max_tension(const model&, int k) const;                 // net: per twine; cloth [N/m]
        double part_volume(const model&, int k) const;                      // enclosed by a closed net or bag
        double contact_force() const {return Fc_max_;}                      // largest normal force of the last step
        double bag_level(const model&) const;                               // water level inside (the first bag)
        double bag_water(int k) const {return bags_[k].Vw;}                 // the water in bag k [m^3]
        double bag_volume_below(const model&, int k, double z) const;       // volume of bag k below the height z
        // the force of the part on what its top row hangs on (inner forces of the nodes on bodies or the ground)
        Vec3 rim_force(const model&, double t, int part) const;
        Vec3 node_force(const model&, double t, int i) const;               // the same for one node
        const std::vector<double> &shield_factors() const {return sh_;}

        // ---- coupling with a fluid that feels the net
        // two_way: the reaction goes to the fluid; the panels take the velocity at the net and the coefficients the
        // undisturbed one from the momentum theory; no wake factors. spacing: points on a panel at most this far apart
        void set_two_way(bool on, double spacing);
        bool two_way() const {return two_way_;}
        bool node_free(int i) const {return node_[i].body == -2;}
        // points and the force on the water there [N], the mean over the steps since the last call
        void take_reaction(const model&, std::vector<Vec3> &x, std::vector<Vec3> &F);

        // panels, bars and nodes for the output and the shield
        struct panel_t {std::array<int,4> n; int np = 4; int part = 0; double A0 = 0.0; int prop = 0; int where = 0;};
        const std::vector<panel_t> &panels() const {return panel_;}
        struct cloth_t {int n[3]; int part = 0; int prop = 0; double A0 = 0.0; Eigen::Matrix2d Di;};
        const std::vector<cloth_t> &cloths() const {return cloth_;}
        struct bar_t
        {
            int a = 0, b = 0, part = 0;
            double L0 = 1.0, EA = 0.0, k2 = 0.0, beta = 0.0, n = 1.0;      // n: twines the bar stands for
            double T_break = 0.0, D = 0.0, Cdn = 0.0, Cdt = 0.0, V = 0.0, Ca = 0.0, r = 0.0, mass = 0.0;
            bool compression = false, broken = false;
        };
        const std::vector<bar_t> &bars() const {return bar_;}
        // drag coefficient of a panel at the last evaluation of the water (for the shield)
        // (in waves with current: with the mean drag over the waves, block_current)
        double panel_cd(int k) const {return k < (int)cdw_.size() ? cdw_[k] : k < (int)cd_.size() ? cd_[k] : 0.0;}
        double calm_cd(int k) const {return k < (int)cdc_.size() ? cdc_[k] : k < (int)cd_.size() ? cd_[k] : 0.0;}
        const std::vector<Vec3> &converged() const {return xc_;}
        std::function<void(const std::string&)> message;                    // a rope that breaks

    private:
        int carrier_ = -1;
        friend class net_shield;
        struct node_t
        {
            Vec3 x0 = Vec3::Zero();
            Vec3 v0 = Vec3::Zero();    // of a moved support
            int body = -2;             // -2 free, -1 ground, >= 0 a body
            Vec3 s = Vec3::Zero();     // in the body frame
            int c = -1;                // first coordinate
            double m = 0.0;            // mass in air
            double V = 0.0;            // displaced volume
            double VCa = 0.0;          // volume times added mass coefficient
            double h = 0.05;           // half the vertical extent for the wet fraction
            double A = 0.0;            // net area it stands for (seabed contact)
            double CdA = 0.0;
            bool own = false;          // water sampled at the node itself (weights, buoys)
        };
        struct part_t
        {
            std::string name;
            kind k = kind::net;
            int p0 = 0, p1 = 0, b0 = 0, b1 = 0, c0 = 0, c1 = 0;     // panels, bars, cloths
            std::vector<int> top;
            double t_fail = std::numeric_limits<double>::infinity();     // the part parts at its end b
            struct haul_t {double v, t0, t1;};
            std::vector<haul_t> haul;
            double haul_live = 0.0, L_min = 0.1, drag = 1.0;
            double fish = 0.0, packed = 0.0, K = 0.0, p = 0.0;           // crowd: mass, density, modulus, present pressure
            bool closed = false;
            bool torn = false;         // told that the fabric has reached its strength
            double sign = 1.0;
            std::shared_ptr<const biofouling> foul;
            net_mesh mesh;             // with global node indices (volume)
        };
        struct tube_t {int a, b; double r;};
        struct bend_t {int a, b, c; double k;};              // bending at node b of a rope: k = EI/l
        struct water_t
        {
            double t = std::numeric_limits<double>::quiet_NaN();
            long gen = -1;
            std::vector<Vec3> up, ap, ur, ar, un, an;       // panels, rope bars, own nodes: velocity, acceleration
            std::vector<Vec3> uc, ac;                       // cloths
            std::vector<double> pc;                         // the outside pressure head at the cloths, p/(rho g) + z
            std::vector<double> ep, er, en, ec;             // free surface
            std::vector<double> eta;                        // per node: free surface and fluid acceleration
            std::vector<Vec3> acc;
            std::vector<double> bed;                        // seabed under each node (-1e30: none)
            std::vector<Vec3> wp, wr;                       // wind at the panels and rope bars (empty: none)
        };
        // a contact found at the last converged state: node i (or the point s on bar b) against the segment or panel
        struct touch_t {int type; int i, j; double s; double w[4]; Vec3 n; double r;};

        void state(const model&) const;                                      // x_, v_, a_ of the nodes
        const water_t &water(double t) const;
        void panel_points(int k, const std::vector<Vec3> &x, std::vector<Vec3> &p) const;
        double tension(const bar_t&, double q, double *dT) const;
        // forces F_ of all nodes; with K, C, M (nullptr: not wanted) their derivatives; with inertia or without
        // the stiffness, damping and mass of the last tangent() and the state they belong to: the time integration asks for the
        // parts of one state in two calls
        mutable std::shared_ptr<net_blocks> blocks_[3];
        mutable std::vector<Vec3> xt_, vt_, at_, Ft_;
        mutable double tt_ = std::numeric_limits<double>::quiet_NaN();
        mutable long gt_ = -1;
        void assemble(double t, net_blocks *K, net_blocks *C, net_blocks *M, bool inertia, bool react=false) const;
        void bar_forces(net_blocks *K, net_blocks *C) const;
        void panel_forces(const water_t&, net_blocks *K, net_blocks *C, bool react) const;
        void bend_forces(net_blocks *K) const;
        void rope_forces(const water_t&, net_blocks *K, net_blocks *C, bool react) const;
        void cloth_forces(const water_t&, net_blocks *K, net_blocks *C, bool react) const;
        void bag_forces(const water_t&, const model&, net_blocks *K, net_blocks *C, net_blocks *M) const;
        void contact_forces(const water_t&, net_blocks *K, net_blocks *C) const;
        void node_forces(const water_t&, net_blocks *K, net_blocks *C, net_blocks *M, bool inertia, bool react) const;
        void wall_forces(net_blocks *C, net_blocks *M, bool inertia) const;
        void crowd_forces(const water_t&, net_blocks *K) const;
        double water_volume(int part, const std::vector<Vec3> &x) const;
        void haul(double t, double dt);
        void crowd_pressure(double dt);
        void find_contacts();
        void start_wakes(double t);
        void block_current(double t, double dt);
        screen_props panel_screen(int k) const;
        Vec3 towed_velocity(int k, const Vec3 &u) const;
        void first_cd(double t);
        void contact_results(double dt);
        Vec3 touch_force(const touch_t&, const Vec3 &r, const Vec3 &w, const Vec3 &e, double *Fn, double *vt, Mat3 *Kr, Mat3 *Cr) const;
        int touch_nodes(const touch_t&, int *n, double *g) const;
        void update_fouling(double t);
        void lump();
        void all_forces(const model&, double t) const;                       // F_ and fcoord_ of the model's state
        void spread(const model&, VecX &f) const;                            // F_ to the generalized forces
        double wet(double eta, double z, double h) const;
        void cloth_strain(const cloth_t&, double &N1, double &N2) const;     // principal forces per length
        void bag_init(model&);
        double bag_volume(int part, const std::vector<Vec3> &x, double level, double *Aw) const;

        std::string name_;
        std::shared_ptr<const wave_kinematics> waves_;
        double rho_, g_;
        std::shared_ptr<const wind_inflow> wind_;
        double rho_a_ = 1.225;
        mutable Vec3 Fw_ = Vec3::Zero();                                     // force of the wind at the last assembly
        std::vector<node_t> node_;
        std::vector<panel_t> panel_;
        std::vector<bar_t> bar_;
        std::vector<cloth_t> cloth_;
        std::vector<part_t> part_;
        std::vector<net_props> nprop_;
        std::vector<cloth_props> cprop_;
        std::vector<weight_props> weight_;
        std::vector<int> weight_node_;
        std::vector<std::pair<std::string,int>> named_;
        std::vector<int> rope_;        // bars with drag
        std::vector<int> own_;         // nodes with their own water sample
        std::vector<std::vector<std::pair<int,int>>> near_;     // per node: (0 panel, 1 rope, 2 cloth, 3 own; index)
        std::vector<tube_t> tubes_;
        std::vector<bend_t> bend_;
        contact_props contact_;
        std::vector<touch_t> touch_;
        double Fc_max_ = 0.0;
        bool contact_ropes_ = false;   // ropes with a contact radius
        std::vector<int> side_;        // the side of the net each of their two points is on
        std::vector<double> wear_;     // per net part: work of the friction against chains and tubes
        // present solidity, twine diameter and mass per area of each panel (biofouling)
        std::vector<double> Sn_, df_, mf_, vf_;
        std::vector<int> covered_;
        std::vector<char> cover_;
        Vec3 current_ = Vec3::Zero();
        std::vector<double> cz_;
        std::vector<Vec3> cu_;
        double ramp_ = 0.0;
        std::shared_ptr<const Vec3> live_;
        std::shared_ptr<const seabed_surface> bed_;
        bool fluid_bed_ = false;
        double bed_k_ = 1.0e5;         // stiffness of the seabed [Pa/m]
        std::shared_ptr<net_shield> shield_;
        std::vector<double> sh_static_;
        std::vector<double> sh_;       // wake factor of the current per panel
        // the blockage of the current in waves: means over the waves per panel (force along the current, velocity past it 3, share under water),
        // the share of the current that reaches the panel, the drag coefficient for its wake, the gain of the orbital velocity;
        // empty without waves
        std::vector<double> mean_, bl_, cdw_, gain_;
        std::vector<double> shc_, cdc_;          // wake factor and drag coefficient of the current alone
        bool finished_ = false, static_ = false, two_way_ = false;
        int ns_ = 1;                   // points per direction on a panel
        long gen_ = 0;
        std::vector<Vec3> xc_;         // converged positions
        std::vector<Vec3> imp_;        // force on the water times dt since the last take_reaction
        double imp_t_ = 0.0;

        // enclosed water
        struct bag_t
        {
            int part = -1;
            double head0 = 0.0, filling = 1.0;
            double Q = 0.0, t0 = 0.0, t1 = 0.0, leak = 0.0;
            double Vw = 0.0;           // water inside
            double V0 = 0.0;           // at the start, what the inertia below is for
            bool empty = false;        // told that it runs dry
            int c = -1;                // coordinate of the inner level (relative to its start)
            double z0 = 0.0;           // the level at the start
            double Aw = 0.0;           // waterplane area
            double mh = 0.0, kh = 0.0, ch = 0.0;     // scaling of the equation of the level
            Vec3 xc0 = Vec3::Zero();
            int s = -1;                // coordinates of the sloshing mass (x, y)
            double ms = 0.0, ws = 0.0, zs = 0.0;
            double last_eta = 0.0;
            std::vector<int> rim;      // the top row in its order around
            std::vector<int> n;        // the nodes of the bag, their share of the water's inertia and of the sloshing
            std::vector<Mat3> M;
            std::vector<double> w;
        };
        std::vector<bag_t> bags_;
        struct wall_t {int part = -1; std::vector<int> node; std::vector<std::array<int,3>> tri; wall_load load;};
        std::vector<wall_t> walls_;
        bool bag_slosh_ = true;

        // work arrays of an evaluation
        mutable std::vector<Vec3> x_, v_, a_, F_, react_;
        mutable std::vector<double> cd_, fcoord_;
        mutable water_t w_;
    };
}

#endif
