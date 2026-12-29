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
// REEF3D::CORAL: mooring lines between two attachment points (anchor on the ground: body -1, fairlead
// on a body; or between two bodies).
//
// mooring_qs: quasi-static elastic catenary (coral_catenary) in the vertical plane through both ends; the
// force follows the current positions instantly. The line has a seabed portion (friction CB) only if its
// lower end is a ground end on the seabed; otherwise (lines between two bodies, an anchor above the
// seabed, CB < 0) it hangs free between its ends.
//
// The seabed of a line (default_seabed): the height of its ground end (the lower one if both are on the
// ground); a line between two bodies (a shared line, a bridle) has none.
//
// mooring_line: dynamic lumped-mass line (MoorDyn type): N segments, the N-1 inner nodes carry mass,
// added mass (normal and tangential), submerged weight, axial stiffness EA (no compression) and axial
// damping BA (N s), drag normal and tangential against the water velocity (waves and current),
// Froude-Krylov inertia of the water (taken by the submerged fraction of a node's piece of line, linear
// over its vertical extent, so nodes cross the free surface smoothly; an end node's piece reaches from the node
// into the line), waves and current (uniform and a profile over the height), seabed contact (penalty kb [Pa/m],
// damping cb [Pa s/m], Coulomb friction mu across and mu_axial along the line with the regularization
// velocity v_eps, or stick-slip), optionally cross-flow vortex-induced vibration (mooring_props::Cl: the lift of
// Thorsen's synchronization model at the inner nodes, its shedding phases advanced with the nodes, as MoorDyn v2;
// or coupled across and along the flow, viv_coupled), bending (EI; cables: coral_mooring_cable.cpp).
// The inner nodes are advanced with an explicit Runge-Kutta scheme (RK4) and sub-steps inside the step of the
// multibody system, the end points moving on cubic Hermite curves from the converged to the trial positions and velocities of the
// attachment points; eval() integrates from the converged line state (cached per trial state), commit()
// keeps the converged line (the integration of the last trial when the converged state is that trial within
// 1e-10 relative: the time integrator stops on a Newton increment below its tolerance). The force on an attached body is the tension of the end segment plus the
// weight, drag and Froude-Krylov force of the end half-segment, minus its inertia: mass and added mass
// (normal and tangential, submerged) times the acceleration of the attachment point (as the coupled
// points of MoorDyn), so the body carries the end node. The line starts from the catenary profile
// (straight without gravity or for a floating line) and is put into the static equilibrium of its
// discretization when the run starts (static_start, equilibrium()). A line state that is not finite after a step (an
// unstable explicit scheme) stops the run with the name of the line. Channels: end forces on the
// attached bodies, the largest segment tension and the tensions of the end segments (Ta, Tb), with BA
// (negative for a segment that pushes: mooring_props::BA_slack, the damping also in slack segments).
//
// A pipe with contents (contents, d_i): their mass and weight, and with a mass flow the forces of a fluid that is led round a
// bend and along a pipe that moves, slugs that travel along it (coral_mooring_flow.cpp).
// Lines of a system can touch each other, and one can lie in the wake of another (coral_mooring_contact.cpp).
//
// Wave kinematics (free surface, velocity, acceleration) are taken at the converged nodes at the start
// and at the end of the multibody step and are linear in time in between (the nodes move little against
// a wave length within a step); exact_kinematics evaluates them at every node position of every
// Runge-Kutta stage instead (costly with many wave components). settle() relaxes the line in the water
// at rest (the surface of the start, no wave velocities; the current acts).

#ifndef CORAL_MOORING_H_
#define CORAL_MOORING_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_state.h"
#include"coral/mooring/coral_catenary.h"
#include"coral/hydro/coral_pile_flow.h"
#include"coral/hydro/coral_waves.h"
#include"coral/mooring/coral_obstacles.h"
#include"coral/mooring/coral_seabed.h"
#include<algorithm>
#include<array>
#include<limits>
#include<map>
#include<memory>
#include<ostream>
#include<string>
#include<vector>

namespace coral
{
    struct mooring_end
    {
        int body = -1;               // -1: ground
        Vec3 p = Vec3::Zero();       // global position at creation
        int point = -1;              // >= 0: a free point of the mooring system (body and p unused)
    };

    // the seabed height of a line between a and b: the z of its ground end (the lower of two), none
    // (-1e30) between two bodies
    double default_seabed(const mooring_end &a, const mooring_end &b);

    struct mooring_props
    {
        double L = 0.0;              // unstretched length [m]
        double d = 0.1;              // volume-equivalent diameter [m]
        double mass = 0.0;           // mass per length in air [kg/m]
        double EA = 0.0;             // axial stiffness [N]
        // axial damping [N s]; < 0: -BA is the damping ratio of the axial mode of a segment (MoorDyn's BA/-zeta),
        // BA = -BA l sqrt(EA m) with the segment length l (mooring_system::add_line resolves it)
        double BA = 0.0;
        double CB = 0.0;             // seabed friction of the quasi-static line (< 0: no seabed)
        double Cdn = 1.2, Cdt = 0.05, Can = 1.0, Cat = 0.0;
        double kb = 3.0e6, cb = 3.0e5;     // seabed stiffness [Pa/m], damping [Pa s/m]
        // seabed friction of the dynamic line (kinetic coefficients): mu across it, mu_axial along it (< 0: mu),
        // elliptic limit. Stick-slip (v_eps 0, default): each node in contact sticks to an anchor on the seabed
        // through a shear spring ks and damper cs per contact area (< 0: kb, cb) up to mu_static times the
        // kinetic limit, then slides at the kinetic limit (the anchor follows) until the spring unloads; a line
        // stays where it lies under a load below the static limit (no creep). v_eps > 0: the regularized Coulomb
        // law mu Fn tanh(v / v_eps) without static friction (creeps under any steady load)
        double mu = 0.0, v_eps = 0.0;
        double mu_axial = -1.0;
        double mu_static = 1.0;            // static / kinetic friction (stick-slip)
        double ks = -1.0, cs = -1.0;       // shear stiffness [Pa/m] and damping [Pa s/m] of the stick (< 0: kb, cb)
        double rho = 1025.0;
        double EI = 0.0;             // bending stiffness of the dynamic line [N m^2] (0: none, a rope or chain)
        // stick and slip of the helical layers (armour) in bending (coral_mooring_armour.cpp): below the slip the cable bends
        // with EI_stick (0: no such friction, EI alone), beyond with EI and the friction moment M_slip + M_slip_T T (T: the
        // tension; [N m], [m])
        double EI_stick = 0.0, M_slip = 0.0, M_slip_T = 0.0;
        double MBR = 0.0;            // smallest allowed bending radius [m] (0: not given): channel <line>_MBR
        // axial damping law of the dynamic line: false (default): T = max(0, EA e + BA de/dt) while a segment is
        // taut, a slack segment carries nothing (a chain or rope never pushes); true: T = max(0, EA e) + BA de/dt in
        // every segment, also slack and compressed ones (MoorDyn's and MoorDyn-F's law: the damping pushes)
        bool BA_slack = false;
        // cross-flow vortex-induced vibration of the dynamic line (Thorsen's synchronization model, as MoorDyn v2):
        // at each inner node a lift force 1/2 rho d |v| Cl cos(phi) (q x v) along the cross-flow direction (v: the
        // relative flow normal to the line, q its tangent); the phase of the vortex shedding follows
        // dphi/dt = 2 pi |v| / d (cF + dF sin(phi_yd - phi)), phi_yd the phase of the node's cross-flow velocity
        // (from the velocity and acceleration normalized by their rms over the time viv_tau; < 0: five periods of
        // the shedding at the node, d / (cF |v|) each), so the shedding locks in to a vibration within the
        // frequency band cF +- dF. Cl 0: none
        double Cl = 0.0, cF = 0.18, dF = 0.08, viv_tau = -1.0;
        // coupled cross-flow and in-line vibration (viv_coupled, coral_mooring_viv.cpp) instead: the lift Cl grows
        // with the amplitude of the vibration, a force Cl_il along the flow at twice the shedding of the cross-flow
        // force, the Strouhal number from the local Reynolds number, the drag and the added mass of a vibrating line
        bool viv_coupled = false;
        double Cl_il = 0.6;
        // the coefficients of the coupled model: those of forced-vibration tests of rigid cylinders across the flow (cF 0.19,
        // dF 0.07) with all frequencies times 0.9, as a line that also moves along the flow sheds more slowly
        void set_viv_coupled() {viv_coupled = true; Cl = 1.15; cF = 0.171; dF = 0.063; Cl_il = 0.6;}
        // a cable near the bed (> 0; near_bed): the mean lift 1/2 rho d Cl_bed |v|^2 off the bed on a cable that touches it, falling
        // linearly to nothing at a gap of 0.3 d (the flow under it takes it away), and no vortex shedding with a gap below
        // 0.2 d, all of it from 0.4 d (Bearman and Zdravkovich, J. Fluid Mech. 89, 1978: none below about 0.3 d)
        double Cl_bed = 0.0;
        // nonlinear elasticity of the dynamic line (MoorDyn's stress-strain table): the tension at the strains
        // EA_strain (increasing, from 0), linear in between and beyond the last point with the last slope (MoorDyn
        // holds the last tension there); empty: EA. The quasi-static line, the catenary start and BA < 0 take
        // the secant stiffness of the last point (EA_secant)
        std::vector<double> EA_strain, EA_tension;

        // contents of a pipe (coral_mooring_flow.cpp): their density, the inner area, the mass flow from end a to end b [kg/s]
        // (< 0: from b to a). mass has the contents in it already, contents() of them
        double rho_c = 0.0, Ai = 0.0, mdot = 0.0;
        double contents() const {return rho_c*Ai;}
        double flow_speed() const {return rho_c*Ai > 0.0 ? mdot/(rho_c*Ai) : 0.0;}
        // slugs of the density rho that enter where the flow does, each for T_s seconds, every T, the first at t0, n of them; t_in:
        // the time that the flow needs to this line from there (the sections before it)
        struct slug_train
        {
            double rho = 0.0, Ts = 0.0, T = 0.0, t0 = 0.0, n = std::numeric_limits<double>::infinity(), t_in = 0.0;
            bool on() const {return Ts > 0.0;}
            // for how long slugs have entered until the time t
            double entered(double t) const
            {
                const double x = t - t0;
                if(!(x > 0.0)) return 0.0;
                const double k = std::floor(x/T);
                return k >= n ? n*Ts : k*Ts + std::min(x - k*T, Ts);
            }
        } slug;
        // the smallest mass per length (light slugs): the explicit time step
        double mass_min() const {return slug.on() ? mass + std::min(0.0, (slug.rho - rho_c)*Ai) : mass;}

        // elastic tension at the strain e > 0
        double elastic(double e) const
        {
            const size_t n = EA_strain.size();
            if(n < 2)
                return EA*e;
            size_t j = 1;
            while(j + 1 < n && e > EA_strain[j]) ++j;
            const double s = (EA_tension[j] - EA_tension[j-1])/(EA_strain[j] - EA_strain[j-1]);
            return EA_tension[j-1] + s*(e - EA_strain[j-1]);
        }
        // the secant stiffness of the last point of the table (EA without one)
        double EA_secant() const
        {
            return EA_strain.size() >= 2 && EA_strain.back() > 0.0 ? EA_tension.back()/EA_strain.back() : EA;
        }
        // the largest tangent stiffness (the explicit time step, the scales of the static solve)
        double EA_max() const
        {
            double k = EA_strain.size() >= 2 ? 0.0 : EA;
            for(size_t j=1; j<EA_strain.size(); ++j)
                k = std::max(k, (EA_tension[j] - EA_tension[j-1])/(EA_strain[j] - EA_strain[j-1]));
            return k;
        }
    };

    class mooring_qs : public load
    {
    public:
        // z_seabed: NaN for default_seabed
        mooring_qs(const model&, const mooring_end &a, const mooring_end &b, const mooring_props&, const std::string &name="mooring",
                   double z_seabed=std::numeric_limits<double>::quiet_NaN());
        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(ba_); b.push_back(bb_);}
        void eval(const model&, double t, VecX &f) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        // force on end b (global) and on end a for the current positions
        void forces(const model&, Vec3 &Fa, Vec3 &Fb) const;
        // the shape of the line for the output (n + 1 points from end a to end b on the catenary of the current
        // positions) and the tension there; the start values of the line's own solve are not changed
        void shape(const model&, int n, std::vector<Vec3> &x, std::vector<double> &T) const;
        // restart from a checkpoint (coral_state.h)
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

    private:
        std::string name_;
        int ba_, bb_;
        Vec3 sa_, sb_;
        mooring_props pr_;
        catenary_line cl_;
        int bed_end_ = -1;             // 0: a, 1: b is the ground end on the seabed (seabed portion), -1: none
        mutable double H_ = -1.0, V_ = 0.0;
    };

    // junctions of a line of sections (in order from a to b) between pa and pb: on the catenary of the whole line
    // (mean weight, series stiffness), the start of the junction points of a multi-section line
    std::vector<Vec3> mooring_junctions(const Vec3 &pa, const Vec3 &pb, const std::vector<mooring_props> &sections,
                                        double z_seabed, double g);

    // the start value of the unstretched length of a line with the tension T at its end e (0: a, 1: b) between pa and
    // pb: the elastic catenary with that tension there (a seabed portion at the lower end if it lies on z_seabed),
    // else (a vertical or floating line, no catenary through the ends) the straight elastic line with its weight
    // along it; mooring_system::set_pretension solves the discretized line from it
    double mooring_pretension_length(const Vec3 &pa, const Vec3 &pb, const mooring_props&, double T, int e,
                                     double z_seabed, double g);

    // a free point of a mooring system (MoorDyn's free points): a bridle node, a clump weight, a buoy, the
    // junction of two lines. Its mass, buoyancy (volume, by the submerged fraction of the volume-equivalent
    // sphere), drag 1/2 rho CdA |u - v| (u - v), added mass rho V Ca and Froude-Krylov force rho V (1 + Ca) du/dt,
    // seabed contact of a sphere (penalty kb, damping cb on the contact area pi r^2, friction mu; without a
    // radius or volume none of its own) act together with the ends of the attached lines (their tension, the
    // weight, drag, added mass and seabed contact of the end half-segments).
    struct mooring_point_props
    {
        double mass = 0.0;           // [kg]
        double volume = 0.0;         // displaced volume [m^3]
        double CdA = 0.0;            // drag coefficient times area [m^2]
        double Ca = 0.0;             // added mass coefficient (of rho V)
        double radius = -1.0;        // contact radius on the seabed (< 0: of the volume-equivalent sphere; 0: none of its own)
        double kb = 3.0e6, cb = 3.0e5, mu = 0.0, v_eps = 0.0;
        double mu_static = 1.0, ks = -1.0, cs = -1.0;     // seabed friction as for the lines (isotropic)
    };

    // a bend stiffener at a clamped end of a line with bending (coral_mooring_cable.cpp): a cone of length L from the
    // diameter D0 at the end to D1, of the modulus E, around the cable: EI(s) = EI + E pi/64 (D(s)^4 - d^4) over the
    // arc length s < L from the end. Its weight in water and drag are left out (polyurethane nearly floats)
    struct bend_stiffener {double L = 0.0, D0 = 0.0, D1 = 0.0, E = 0.0;};

    // failure of a line: at a time or when the tension of an end segment (with BA) reaches T; the end lets go
    // of its body or point and becomes a free end (a point without mass of its own)
    struct mooring_break
    {
        double t = std::numeric_limits<double>::infinity();
        double T = std::numeric_limits<double>::infinity();
        int end = -1;                // 0: a, 1: b, -1: b for the time, the end that reaches T for the tension
    };

    // lines that can touch each other or lie in each other's wake (coral_mooring_contact.cpp)
    struct line_contact
    {
        std::string name;
        std::vector<std::pair<int, int>> pairs;  // indices of the lines
        bool touch = true;           // contact forces
        double k = 0.0;              // [N/m]; <= 0: from the masses and radii, at most what the time step of the lines bears
        double c = -1.0;             // [N s/m]; < 0: a tenth of the critical damping of the lighter node
        double mu = 0.0, v_eps = 0.01;           // friction mu F tanh(v/v_eps)
        bool wake = false;           // the current behind the line upstream
        double lift = 0.0;           // C_L = - lift d dC_D/dy towards the middle of the wake
    };

    // REEF3D::CORAL: a mooring system: dynamic lumped-mass lines (MoorDyn type, see above) whose ends sit on
    // bodies (or the ground) or on free points of the system. The inner nodes of all lines and the free
    // points are advanced together with explicit RK4 sub-steps inside the step of the multibody system;
    // the ends on bodies move on Hermite curves between the converged and the trial states of their
    // attachment points; the bodies carry the end nodes (their mass and added mass times the attachment's
    // acceleration). A system of one line without points is the mooring_line below.
    class mooring_system : public load
    {
    public:
        mooring_system(const model&, std::shared_ptr<const wave_kinematics> waves=nullptr, const Vec3 &current=Vec3::Zero(),
                       const std::string &name="mooring");

        // a free point at the global position p over a flat seabed at z_seabed (-1e30: none); returns its index
        // for mooring_end::point
        int add_point(const std::string &name, const Vec3 &p, const mooring_point_props&, double z_seabed=-1.0e30);
        // a line between a and b (an end on a body or the ground: body, global position; on a point:
        // point); z_seabed: height of a flat seabed under it (-1e30: none); returns the line index
        int add_line(const model&, const std::string &name, const mooring_end &a, const mooring_end &b, const mooring_props&,
                     int nseg, double z_seabed=-1.0e30);
        // sub-step of the explicit scheme (0: automatic, the smallest stable step of the lines and points)
        void set_dt_line(double dt);
        // current profile (MoorDyn's steady current grid): the velocities u at the heights z (increasing), linear
        // in z, the end values outside; added to the uniform current of the constructor
        void set_current_profile(const std::vector<double> &z, const std::vector<Vec3> &u);
        // the current at the height z
        Vec3 current_at(double z) const;
        // the seabed of the lines and points that have one (a flat height above -1e30) is the surface (plane,
        // grid) instead of their flat heights; fluid_bed: the bed of the resolved fluid at the nodes where the
        // wave kinematics know it (wave_kinematics::bed_at), else the surface or the flat height (the lines and
        // points there and those added later); set_line_flat(k): line k keeps its flat seabed
        void set_seabed(std::shared_ptr<const seabed_surface> s, bool fluid_bed=false);
        // a pile beside the lines: the waves and the current go around it (coral_pile_flow.h)
        void set_pile(std::shared_ptr<const pile_flow> p) {pile_ = std::move(p);}
        // movable bodies on which the lines lie (rocks, coral_obstacles.h), beside the seabed
        void set_obstacles(std::shared_ptr<line_obstacles> o) {obst_ = std::move(o); update_dt();}
        // the largest contact force of a line on a body in the last converged step [N], per contact point
        double obstacle_force() const {return oc_.Fmax;}
        // pairs of lines that can touch each other, or lie in each other's wake (coral_mooring_contact.cpp)
        void add_contact(const line_contact&);
        // of the converged step: the gap between the surfaces (< 0: they are pressed together; 1e30: no line of the pair is near),
        // the largest force between the lines, where, how fast they met when they touched last [m/s], how often they have met
        struct contact_result {double gap = 1.0e30, F = 0.0, v = 0.0; int a = -1, b = -1; double sa = 0.0, sb = 0.0; long hits = 0;};
        const contact_result &contact(int i) const {return contacts_[i].r;}
        int ncontacts() const {return (int)contacts_.size();}
        double contact_stiffness(int i) const {return contacts_[i].k;}
        // the velocity that the wakes take from the current at node i of line k
        Vec3 wake_deficit(int k, int i) const {return lines_[k].Wk.empty() ? Vec3(Vec3::Zero()) : lines_[k].Wk[i];}
        // the tension of a pipe with a flow less what turns the flow in its bends, T - m U^2: what holds it like a rope
        double line_flow_thrust(int k) const {const mooring_props &p = lines_[k].p; return p.mdot*p.flow_speed();}
        void set_line_flat(int k) {lines_[k].surf = lines_[k].fbed = false;}
        // bending (EI > 0): end e of line k clamped to its body (or the ground) along the global direction d
        // into the line (zero: the line's start tangent there); the other ends are pinned
        void set_clamp(int k, int e, const model&, const Vec3 &d=Vec3::Zero());
        // a bend stiffener at the clamped end e of line k (after set_clamp), or at an end whose bending goes on through
        // its point (after set_bend_joint; on both lines there: the stiffener of a clamp on a cable)
        void set_bend_stiffener(int k, int e, const bend_stiffener&);
        // bending continuous through the point where end ea of line ka and end eb of line kb meet (the sections of one
        // cable; without it the lines are hinged there): the energy k (1 - cos phi) of the turning angle phi between
        // their end segments, 1/k the bending flexibility of the two half segments
        void set_bend_joint(int ka, int ea, int kb, int eb);
        // the curvatures [1/m] of the converged line k at its nodes (0 .. N): the turning angle over the length it
        // belongs to (a clamped end: against the clamp direction; a joint: from its moment; hinged ends 0); dir: the unit
        // vectors towards the centre of curvature (zero where straight), tan: the tangents from end a to end b
        std::vector<double> line_curvature(int k, std::vector<Vec3> *dir=nullptr, std::vector<Vec3> *tan=nullptr) const;
        // the friction moments [N m] of the armour of the converged line k at its nodes (EI_stick; towards the centre of the
        // curvature that they work against)
        std::vector<Vec3> line_friction_moment(int k) const;
        void set_point_flat(int j) {points_[j].surf = points_[j].fbed = false;}
        // failure of line k (checked at each converged step; channel <line>_broken)
        void set_break(int k, const mooring_break &b) {lines_[k].brk = b; lines_[k].has_break = true;}
        // output of line k at its nodes (MoorDyn's line outputs): 'p' the node positions (channels <line>_n<i>_x, _y,
        // _z, i = 0 .. N), 't' the segment tensions with the axial damping (<line>_T<j>, j = 0 .. N-1, from end a), 'c'
        // the curvatures at the nodes (<line>_c<i>, line_curvature) and the largest one with its place (<line>_cmax,
        // <line>_cs: the arc length from end a), 'm' the bending moments there (<line>_m<i>, with that of the armour's
        // friction), 'v' (coupled VIV) the amplitudes of the vibration over the diameter
        // across and along the flow at the nodes (<line>_ay<i>, _ax<i>) and their largest values (<line>_ay, _ax), 's' (stick-
        // slip friction) the path that the nodes slid on the bed (<line>_s<i> [m]) and the sum of the contact force times that
        // path per length of line (<line>_w<i> [N]: times a wear rate [m^2/N] the area worn off the cross-section)
        void set_line_outputs(int k, const std::string &flags) {lines_[k].out_p = flags.find('p') != std::string::npos;
                                                                 lines_[k].out_t = flags.find('t') != std::string::npos;
                                                                 lines_[k].out_c = flags.find('c') != std::string::npos;
                                                                 lines_[k].out_m = flags.find('m') != std::string::npos;
                                                                 lines_[k].out_v = flags.find('v') != std::string::npos;
                                                                 lines_[k].out_s = flags.find('s') != std::string::npos;}
        // the path that node i of line k slid on the bed [m] and the contact force times it per length [N] (stick-slip friction)
        double slid(int k, int i) const {const size_t n = lines_[k].off + i; return n < st_.path.size() ? st_.path[n] : 0.0;}
        double slid_work(int k, int i) const
        {
            const line_t &L = lines_[k];
            const size_t n = L.off + i;
            return n < st_.work.size() ? st_.work[n]/(i==0 || i==L.N ? 0.5*L.l : L.l) : 0.0;
        }
        bool line_broken(int k) const {return lines_[k].broken >= 0;}
        double line_break_time(int k) const {return lines_[k].t_broken;}

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override;
        void initialize(const model&, double t0) override;
        // static mode: eval() puts the lines and points into their static equilibrium (equilibrium()) between the
        // body ends of the configuration it is called with and adds the end forces of that shape (no inertia of the
        // end nodes); the shape of the last evaluation is kept when the mode ends
        void static_mode(const model&, double t, bool on) override;
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        void kinematics_points(const model&, const void *source, std::vector<Vec3>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        // restart from a checkpoint (coral_state.h)
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        int nlines() const {return (int)lines_.size();}
        int npoints() const {return (int)points_.size();}
        const std::string &line_name(int k) const {return lines_[k].name;}
        const std::string &point_name(int j) const {return points_[j].name;}
        int find_point(const std::string&) const;                // -1 if none
        int line_nseg(int k) const {return lines_[k].N;}
        const mooring_props &line_props(int k) const {return lines_[k].p;}
        // converged node positions of line k (0 .. N)
        std::vector<Vec3> line_nodes(int k) const;
        Vec3 point_position(int j) const {return r_[points_[j].idx];}
        Vec3 point_velocity(int j) const {return v_[points_[j].idx];}
        double line_tension(int k, int seg) const;               // converged segment tension (with BA; < 0: pushes, BA_slack)
        // forces of the converged line k on its ends (on bodies with the inertia of the end nodes)
        void line_end_forces(int k, Vec3 &Fa, Vec3 &Fb) const {Fa = lines_[k].Fc[0]; Fb = lines_[k].Fc[1];}
        double dt_line() const {return dt_;}

        // relax the system with the body ends fixed (static shape), extra damping, before the run, in the
        // water at rest
        void settle(const model&, double t_settle);
        // wave kinematics at every Runge-Kutta stage (true) or once per step at the converged nodes (default)
        void set_exact_kinematics(bool b) {exact_kin_ = b;}
        // static equilibrium of the discretized lines and the free points between the current body ends in
        // the water at rest at t (damped Newton on the inner nodes and the points, Jacobian by coloured finite
        // differences: block-tridiagonal per line without points, sparse with points); true if converged (else
        // the shape is kept). initialize() calls it once (static_start, default), so the system starts at rest
        // instead of from the continuous catenaries, whose chords are shorter than the segments (a slack line
        // that drops and snaps)
        bool equilibrium(const model&, double t);
        void set_static_start(bool b) {static_start_ = b;}
        // pretension: the unstretched length of line k is set so that the tension of its end segment at end e
        // (0: a, 1: b) is T in the static equilibrium of the system between the start positions of its ends (those
        // of add_line) in the water at rest. Solved once before the static start (initialize, static mode), with
        // the lengths of all such lines together; the length given to add_line is the start value. Needs the
        // static start (set_static_start(true)); a line that cannot reach T (below the weight of a line hanging
        // from that end onto its seabed) throws
        void set_pretension(int k, double T, int e) {lines_[k].preT = T; lines_[k].pre_end = e; pre_done_ = false;}
        // the stream of the solved lengths (nullptr: none; REEF3D: rank 0)
        void set_messages(std::ostream *o) {msg_ = o;}
        // the unstretched length of line k (after the pretension solve: the solved length)
        double line_length(int k) const {return lines_[k].p.L;}

    protected:
        struct state {std::vector<Vec3> r, v;};
        // stick-slip friction: the anchors of the nodes in contact (NaN: none) and their sliding flags. Not part of
        // state: a larger state changes the compiler's inlining in the sub-step loop (several times slower)
        // path, work: the path slid by the anchors and the sum of the normal force times it
        struct stick_t {std::vector<Vec3> a; std::vector<signed char> slip; std::vector<double> path, work;};
        // vortex-induced vibration: per node the shedding phase phi, the mean squares of the cross-flow velocity and
        // acceleration, the last acceleration; work: the stage phases, the phase rates of the stages (outside state
        // for the same reason as stick_t)
        struct viv_t {std::vector<double> phi, y2, a2; std::vector<Vec3> acc; std::vector<double> ps, pd, d[3];
                      // coupled model: the slow velocity of the node (vibration filtered out), the phase of the in-line
                      // force, the mean squares of the in-line velocity and acceleration, the amplitudes over the
                      // diameter; work as above
                      std::vector<Vec3> vm; std::vector<double> phx, x2, b2, ay, ax, psx, pdx, dx[3];
                      // the added mass of the vibration beyond Can and its direction (across the flow), of the running stage
                      std::vector<double> mc; std::vector<Vec3> me;};
        // stick and slip of the armour: per node the tangent (zero: not started), the curvatures at which the three
        // sliders rest, the friction moment at the end of the last sub-step (outside state for the same reason)
        struct armour_t {std::vector<Vec3> t, cp[3], m;};
        // contact with bodies (coral_mooring_obstacles.cpp): per contact point (line, segment, point, body), of a free point (lines + point, 0, 0, body), the shear spring
        // that is kept from step to step, and the impulses of the step on the bodies
        using obst_key = std::array<int, 4>;
        struct obst_spring {Vec3 d = Vec3::Zero(); bool slip = false;};
        struct obst_push {int id; Vec3 P, x; double c;};
        struct obst_t {std::map<obst_key, obst_spring> spring; std::vector<obst_push> push; double Fmax = 0.0;};
        // a body near a contact point during the step: its surface as a plane that moves with it
        struct obst_plane
        {
            obst_key key;
            double w = 0.0, l = 0.0, g0 = 0.0, Fmax = 0.0;
            Vec3 x0, n, xb, v, c = Vec3::Zero(), P = Vec3::Zero();
            bool on = false, slip = false;
        };
        struct line_t
        {
            std::string name;
            mooring_props p;
            int N = 0;
            double l = 0.0;            // unstretched segment length
            double zeta = 0.0;         // BA < 0 of the input: the damping ratio of a segment's axial mode
            double preT = 0.0;         // pretension at end pre_end (0: none), set_pretension
            int pre_end = 1;
            double zbed = -1.0e30;     // flat seabed
            bool surf = false, fbed = false;               // seabed: the surface, the fluid's bed
            int off = 0;               // first node in the system's node arrays (N + 1 nodes)
            int pt[2] = {-1, -1};      // end on a free point (index), else -1
            int att[2] = {-1, -1};     // end on a body or the ground: attachment index
            double dt = 0.0;
            mooring_break brk;
            bool has_break = false;
            bool out_p = false, out_t = false, out_c = false, out_m = false, out_v = false, out_s = false;     // node outputs: positions, segment tensions, curvatures, bending moments, VIV amplitudes, sliding
            int broken = -1;           // the end that let go, -1: intact
            double t_broken = std::numeric_limits<double>::quiet_NaN();
            std::vector<Vec3> Tc;      // converged segment tensions
            Vec3 Fc[2] = {Vec3::Zero(), Vec3::Zero()};      // converged forces on the ends
            mutable std::vector<Vec3> T;                    // work: segment tensions
            mutable Vec3 F[2];                              // work: end forces of the last accel
            mutable Mat3 M[2];                              // work: end masses of the last accel
            bool clamp[2] = {false, false};                 // bending: end clamped to its body
            mutable Vec3 cd[2];                             // work: clamp directions (global) of the stage
            mutable Vec3 Mb[2] = {Vec3::Zero(), Vec3::Zero()};   // work: bending moments on the bodies
            mutable std::vector<Vec3> B;                    // work: bending forces
            mutable std::vector<Vec3> O, On;                // work: forces of the bodies, normal of the nearest body
            mutable std::vector<double> Og;                 // work: gap to the nearest body over the diameter
            mutable std::vector<Vec3> Cf;                   // work: forces of the lines that touch it
            std::vector<Vec3> Wk;      // wakes of other lines at the nodes (converged): the velocity they take from the current,
            std::vector<Vec3> Wl;      // the force per length and per |v|^2 towards the middle of the wake (empty: none)
            mutable std::vector<Vec3> Qf;                   // work: forces of the contents that flow (without their weight of rest)
            mutable std::vector<double> Qm;                 // work: mass of the slugs beyond that of the contents
            bool open[2] = {false, false};                  // the contents leave the end freely
            bend_stiffener bs[2];      // bend stiffeners at the ends (L 0: none)
            std::vector<double> kn;    // bending springs [N m] of the nodes 0 .. N with a bend stiffener (empty: EI/l, 2 EI/l at the ends)
            bool joint[2] = {false, false};                 // bending continuous through the point at the end
            mutable Vec3 Jn[2] = {Vec3::Zero(), Vec3::Zero()}, Jp[2] = {Vec3::Zero(), Vec3::Zero()};     // work: the joint's force on the node next to the end and on the end
        };
        struct bend_joint {int k[2], e[2]; double kj;};     // two line ends in one point, the bending spring [N m]
        struct contact_t : line_contact
        {
            double ks = 0.0, cs = 0.0;           // as used
            contact_result r;                    // converged
            mutable contact_result w;            // of the running step
            mutable double sum = 0.0;            // force at the end of a sub-step
            bool near = false, warned = false;   // they touched in the last step; the depth has been reported
        };
        // two segments that may touch during the step
        struct contact_pair {int c, k1, j1, k2, j2;};
        struct point_t
        {
            std::string name;
            mooring_point_props p;
            int idx = 0;               // node of the point in the node arrays
            double zbed = -1.0e30;     // flat seabed
            bool surf = false, fbed = false;
            std::vector<std::pair<int,int>> ends;           // attached (line, end)
            bool free_end = false;     // the free end of a broken line (no channels)
        };
        struct attach_t
        {
            int body = -1;
            Vec3 s = Vec3::Zero();     // in the body frame
            int line = 0, end = 0;
            int idx = 0;               // node in the node arrays
            Vec3 r = Vec3::Zero(), v = Vec3::Zero();        // converged
            Vec3 r0 = Vec3::Zero();    // start position (add_line): the ends of the pretension solve
            Vec3 F = Vec3::Zero();     // converged force on the body (with the end inertia)
            Vec3 ds = Vec3::Zero();    // clamp direction in the body frame (zero: pinned)
            Vec3 d = Vec3::Zero();     // converged clamp direction (global)
        };
        struct end_motion {Vec3 r0, v0, r1, v1; Vec3 d0 = Vec3::Zero(), d1 = Vec3::Zero();};   // Hermite data of a body end over the step, clamp directions
        // wave kinematics at the converged nodes at time t (gen: the converged state they belong to)
        struct node_kin {double t = 0.0; long gen = -1; std::vector<double> eta, bed; std::vector<Vec3> u, du;};

        const node_kin &kinematics(int slot, double t) const;
        void water(int i, const Vec3 &x, double t, double &eta, Vec3 &u, Vec3 &du) const;
        // the seabed under node i at x (surface or fluid bed): height and unit normal; false: the flat seabed
        bool seabed_at(int i, const Vec3 &x, bool surf, bool fbed, double &zb, Vec3 &n) const;
        // accelerations of the inner nodes of line k for the state (its end nodes set), end forces and masses
        void line_accel(const line_t&, const state&, double t, std::vector<Vec3> &a, double extra, bool upd=false) const;
        // accelerations of all inner nodes and points; the ends of the lines in s must be set; upd: the state ends
        // a sub-step, the stick-slip anchors and sliding flags (sc_) are updated
        void accel(const state&, double t, std::vector<Vec3> &a, double extra, bool upd=false) const;
        // stick-slip friction at node i in contact (normal force Fn, unit normal n, axial direction e or zero for
        // isotropic, contact area A): the tangential force from its anchor (sc_); upd: stick, slide or set the anchor
        Vec3 stick_friction(int i, const Vec3 &x, const Vec3 &vx, const Vec3 &n, const Vec3 &e, double Fn, double A,
                            double ks, double cs, double mu, double mua, double mus, bool upd) const;
        // the friction of node i of line L in contact (both laws; has: a force, contact: a stick-slip anchor); a node
        // off the seabed loses its anchor
        Vec3 seabed_friction(const line_t &L, int i, const Vec3 &x, const Vec3 &vx, const Vec3 &q, const Vec3 &nb,
                             double Fn, double ll, bool upd, bool &has, bool &contact) const;
        void lose_anchor(int i) const;
        // near the bed (Cl_bed): the mean lift on node i of line L, shed: the share of the vortex shedding at its gap
        Vec3 near_bed(const line_t &L, int i, const Vec3 &x, const Vec3 &q, const Vec3 &vrn, double sl, double &shed) const;
        void obstacles_find(const state&, double t, const obst_t*) const;
        void obstacle_forces(const line_t&, const state&, double t, bool upd) const;
        Vec3 obstacle_point_force(size_t j, const state&, double t, bool upd) const;
        static double contact_radius(const mooring_point_props&);
        void obstacles_keep(const state&, double t, obst_t&) const;
        // the contents that flow: forces on the nodes of L into L.Qf, slugs into L.Qm (coral_mooring_flow.cpp)
        void flow_forces(const line_t&, const state&, double t) const;
        void update_open_ends();
        // lines on lines (coral_mooring_contact.cpp): the pairs of segments near each other over the time T, their forces into
        // L.Cf, the wakes at the converged nodes (returns the largest change), the results of the step
        void contacts_find(const state&, double T) const;
        void contact_forces(const state&, bool upd) const;
        double update_wakes(double relax=1.0);
        void contacts_keep(const state&);
        void update_contacts();
        // the cross-flow lift of inner node i of line L (vrn: the relative flow normal to the line, sl the submerged
        // length of its piece); the phase rate into vc_->pd; upd: the rms of the cross-flow velocity and acceleration
        // advance by the sub-step vh_
        Vec3 viv_lift(const line_t &L, int i, const Vec3 &vx, const Vec3 &q, const Vec3 &vrn, double sl, bool upd) const;
        // the coupled model: the forces across and along the flow and the added mean drag
        Vec3 viv_coupled(const line_t &L, int i, const Vec3 &vx, const Vec3 &q, const Vec3 &vrn, double sl, bool upd) const;
        void viv_resize(viv_t&) const;
        // the phases of the VIV nodes for Runge-Kutta stage k (-1: the start of the sub-step, else phi + c d[k]), the
        // rates of stage k kept; the step of the phases over h (RK4)
        void viv_stage(int k, double c) const;
        void viv_keep(int k) const;
        void viv_advance(double h) const;
        // the start phases of a line's inner nodes spread over 0 .. 2 pi (as MoorDyn), the mean squares zero
        void viv_start();
        // the line end nodes on points take the points' state
        void point_ends(state&) const;
        // from the converged state at t0 to t1 with the body ends on Hermite curves (motion per attachment)
        // fs: the stick-slip anchors carried along (nullptr: no stick friction, e.g. settling)
        // vf: the VIV phases carried along (nullptr: none); af: the armour's sliders (nullptr: no friction moment)
        void integrate(state&, const std::vector<end_motion>&, double t0, double t1, double extra, bool at_rest=false,
                       stick_t *fs=nullptr, viv_t *vf=nullptr, armour_t *af=nullptr, obst_t *of=nullptr) const;
        // keep the segment tensions and end forces of the converged state; throws if it is not finite
        void keep_converged();
        void update_dt();
        // bending (coral_mooring_cable.cpp): EI at the arc length s from end a, the flexibility of the piece s0 .. s1,
        // the springs of the nodes of a line with bend stiffeners, the springs of the joints, their forces
        double line_EI(const line_t&, double s) const;
        double bend_flexibility(const line_t&, double s0, double s1) const;
        void update_bending(line_t&);
        void update_joints();
        void joint_forces(const state&, bool upd) const;
        // stick and slip of the armour (coral_mooring_armour.cpp): the friction moment at node i, those of a line and of a
        // joint into the bending forces
        Vec3 armour_moment(int i, const Vec3 &ta, const Vec3 &tb, double len, double K, double Mf, bool upd) const;
        void armour_forces(const line_t&, const state&, bool upd) const;
        Vec3 armour_joint(const bend_joint&, const Vec3 &t0, const Vec3 &t1, double l0, double l1, bool upd) const;
        void armour_resize(armour_t&, size_t n) const;
        // explicit sub-step of a line (axial, seabed, damping, bending, friction)
        double line_dt(const line_t&) const;
        // the unstretched length of line k: segment length, BA of a damping ratio, sub-step
        void set_length(int k, double L);
        // the pretension solve (set_pretension) if not done yet; the system's state is kept
        void pretension(const model&, double t);
        bool line_catenary(const line_t&, const Vec3 &pa, const Vec3 &pb, double g, Vec3 &Fa, Vec3 &Fb, std::vector<Vec3> *nodes) const;
        // quasi-static positions of the points on the catenaries of their lines (start of equilibrium_system)
        bool point_statics(const model&);
        // node layout: the lines' nodes (given), then the points (given)
        void layout(const std::vector<Vec3> &line_r, const std::vector<Vec3> &point_r);
        // end e of line k lets go: a new free point at the end's converged position and velocity
        void break_line(int k, int e, double t);
        bool equilibrium_lines(const model&, double t);     // each line on its own (no points)
        double roundoff(const line_t&) const;              // round-off of the accelerations of a line's nodes
        bool equilibrium_system(const model&, double t);    // lines and points together
        // equilibrium() with the body ends at their start positions (attach_t::r0) instead of the bodies' points
        bool equilibrium_at(const model&, double t, bool start_ends);

        std::string name_;
        std::shared_ptr<const wave_kinematics> waves_;
        Vec3 current_;
        std::vector<double> cz_;       // current profile: heights and velocities
        std::vector<Vec3> cu_;
        Vec3 g_;
        double dt_ = 0.0, dt_set_ = 0.0;
        std::shared_ptr<const seabed_surface> sb_;
        std::shared_ptr<const pile_flow> pile_;
        bool fbed_ = false;
        std::vector<line_t> lines_;
        std::vector<point_t> points_;
        std::vector<attach_t> att_;
        std::vector<bend_joint> joints_;
        bool cable_started_ = false;   // the static shape of a cable of several sections was found once
        std::vector<int> free_;        // the nodes advanced by the scheme: inner nodes of the lines, then the points

        // converged state: all nodes at t_
        std::vector<Vec3> r_, v_;
        stick_t st_;                   // stick-slip anchors and sliding flags (converged)
        bool stick_ = false;           // a line or point with stick-slip friction
        mutable stick_t *sc_ = nullptr;     // the anchors of the running integration (nullptr: none)
        viv_t vv_;                     // vortex-induced vibration (converged)
        bool viv_ = false;             // a line with Cl > 0
        bool viv2_ = false;            // a line with the coupled model
        mutable viv_t *vc_ = nullptr;  // the phases of the running integration (nullptr: none)
        mutable double vh_ = 0.0;      // the sub-step
        armour_t ar_;                  // stick and slip of the armour (converged)
        bool armour_ = false;          // a line with EI_stick > EI
        mutable armour_t *ac_ = nullptr;    // the sliders of the running integration (nullptr: none)
        std::shared_ptr<line_obstacles> obst_;      // movable bodies (nullptr: none)
        obst_t oc_;                    // springs of the contacts with them (converged), the impulses of the last step
        mutable std::vector<obst_plane> ob_;        // the bodies near the lines during a step
        mutable std::vector<size_t> on_;            // the first one of each line
        mutable double ot_ = 0.0, oh_ = 0.0;        // the time of the planes, the weight of the sub-step in the impulse
        std::vector<contact_t> contacts_;           // lines that touch or shelter each other
        bool touch_ = false, wake_ = false, flow_ = false;       // some do; some line has a flow
        mutable std::vector<contact_pair> cp_;      // the pairs of the running step
        mutable bool slugs_ = false;                // the slugs are on (not in static solutions)
        bool calm_ = false;            // static start on movable bodies: without the current (the search knows no friction, which holds the line there)
        mutable bool ostep_ = false;                // inside a step (else the planes are taken anew with every evaluation)
        double t_ = 0.0;
        long gen_ = 0;                 // changes with the converged state
        bool static_start_ = true;     // initialize(): static equilibrium first (once)
        bool static_ = false;          // static mode (eval: the equilibrium of the lines at the configuration)
        void eval_static(const model&, double t, VecX &f);
        bool started_ = false;
        bool pre_done_ = true;         // the pretension solve is done (or none asked for)
        std::ostream *msg_ = nullptr;

        // wave kinematics: per step at the converged nodes (slots: start, end of the step) or exact
        bool exact_kin_ = false;
        mutable node_kin kin_[2];
        mutable int kmode_ = 0;        // 0: no waves, 1: exact, 2: linear between kin_[0] and kin_[1], 3: at rest (kin_[0] surface)
        mutable double kt0_ = 0.0, kt1_ = 0.0;
        mutable double creg_ = 0.0;    // static solve: compression stiffness of slack segments (fraction of EA)
        mutable double bfac_ = 1.0;    // static solve: fraction of the bending stiffness (cables start as chains)
        double cfac_ = 1.0;            // static solve: fraction of the stiffness of the contacts between lines

        // work arrays
        mutable std::vector<Vec3> w_[4];
        mutable state ws_;

        // trial cache: time, positions and velocities of the attachments; forces and end masses; the integrated
        // state of the last trial with the lines' work arrays (commit() takes it when the converged state is that
        // trial, instead of integrating the step again)
        struct line_work {std::vector<Vec3> T; Vec3 F[2]; Mat3 M[2]; Vec3 cd[2];};
        mutable state cs_;
        mutable stick_t cst_;
        mutable viv_t cvt_;
        mutable armour_t cat_;
        mutable obst_t cot_;
        mutable std::vector<line_work> cw_;
        mutable double ct_ = -1.0e300;
        mutable std::vector<Vec3> cr_, cv_, cF_, cMb_;
        mutable std::vector<Mat3> cM_;
        mutable std::vector<Vec3> cd_;     // clamp directions of the cached trial
        bool clamped_ = false;             // some end is clamped (bending)
        mutable bool cvalid_ = false;
    public:
        long commits_ = 0, commit_hits_ = 0;           // steps, steps that took the last trial's integration
    };

    // a single dynamic line between two attachment points: a mooring system of one line (the interface of
    // the line before the systems)
    class mooring_line : public mooring_system
    {
    public:
        mooring_line(const model&, const mooring_end &a, const mooring_end &b, const mooring_props&, int nseg,
                     std::shared_ptr<const wave_kinematics> waves=nullptr, const Vec3 &current=Vec3::Zero(),
                     double z_seabed=-1.0e30, double dt_line=0.0, const std::string &name="line");

        int nseg() const {return lines_[0].N;}
        std::vector<Vec3> nodes() const {return line_nodes(0);}  // converged node positions (0 .. N)
        double tension(int seg) const {return line_tension(0, seg);}
        // end forces of the converged line on the attached bodies (with the inertia of the end nodes)
        void end_forces(Vec3 &Fa, Vec3 &Fb) const {line_end_forces(0, Fa, Fb);}
    };
}

#endif
