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
// REEF3D::CORAL: the input of fish farms and other aquaculture structures (keywords of coral.txt), apart from the general
// ones of coral_input.h. Lengths in m, forces in N, z up from the still water level. The nets, ropes, weights and cloths
// that belong together (one pen) form one net system (coral/aqua/coral_net.h) and are solved together.
//
// A farm is written with the lines of the first group; expand_farm turns them into the ones of the second group and the
// general keywords (section, member, point, line_type, mooring, body, hydro), CORAL <file> expand prints the result.
//
//   collar <name> center <x y z> (R <R> | box <Lx> <Ly>) n <segments> pipe <D> <t> [pipes <1|2>] [spacing <s>] [E <E>]
//        [rho <rho>] [extra <kg/m>] [brackets <nb>] [bracket <D> <t>] [handrail <height> <D> <t>] [Cd <c>] [Cdt <c>]
//        [Ca <c>] [beta <s>] [no_shelter]
//        floating collar: one or two concentric flexible pipes (HDPE: E 8e8 Pa, 953 kg/m^3; R or Lx, Ly: the axis of
//        the inner one, spacing s to the outer) of n beam elements each, partly submerged (float_pipe); nb brackets
//        join them (n a multiple of nb), of two pipes the one in the lee is in the wake of the other (no_shelter: not),
//        posts carry the handrail; extra: walkway and fittings per length of pipe
//        With a wind (the wind lines of coral_input.h) the pipes above the water, brackets, posts and handrail take its drag,
//        and the nets and ropes above the water as well (channels .._wind_Fx, .._wind_Fy)
//   jump_net <name> type <net type> collar <collar> [n <nz>]        the net between the pipe and the handrail of a collar
//   bird_net <name> type <net type> collar <collar> R <R> height <h> [n <nr>] [segments <k>] [pipe <D> <t>]
//        the net over the pen: from the handrail of the collar up to the ring of radius R on a floating stand in its middle,
//        at the height h above the pipes of the collar (stand: a collar <name>.stand of one pipe with k segments, 12)
//   sinker_tube <name> center <x y z> (R <R> | box <Lx> <Ly>) n <segments> pipe <D> <t> [E] [rho] [extra <kg/m>] [dry]
//        [Cd] [Cdt] [Ca] [beta]                    bottom ring, flooded unless dry; extra: chain or wire inside
//   mooring_grid <name> cages <nx> <ny> center <x y> spacing <S> [spacing_y <S>] frame_depth <d> seabed <z>
//        collars <name 1> .. (row by row, nx first) bridles <n> frame <line type> anchor <line type> bridle <line type>
//        anchor_length <L> [anchor_reach <x>] [chain <line type> <L>] [plate <kg>] [buoy <volume> <kg> <CdA>]
//        [buoy_line <line type>] [frame_strain <e>] [nseg <n>] [lumped]
//        frame mooring: (nx+1)(ny+1) coupling plates at the depth d under their buoys, frame ropes between them, one
//        anchor line outwards from every plate at the edge (two at a corner), n bridles from each plate to the collar;
//        ropes of a net system (rope types; stiff ropes do not set a sub-step), or with lumped CORAL's mooring lines
//        (line types; points and lumped-mass lines of one system, explicit sub-steps: slow with stiff frame ropes)
//   barge <name> at <x y> size <Lx> <Ly> <draft> [height <h>] [panels <nx> <ny> <nz>] [frequencies <w0> <w1> <n>]
//        [damping <zeta>]                          feed barge: a floating box with its hydrodynamics from the panel solver
//   longline <name> a <x y z> b <x y z> type <rope type> n <segments> [L <L>] droppers <nd> <length> <rope type> <segments>
//        [dropper_weight <kg> <m^3>] [buoys <nb> <volume> <kg> <CdA>] [anchors <x y z> <x y z> <rope type> <L>]
//        backbone with droppers (mussels: a rope type with the mass and diameter of the grown dropper) and buoys, both
//        spread evenly over its nodes
//   seaweed <name> a <x y z> b <x y z> type <rope type> n <segments> [L <L>] fronds <per node> <length> <width>
//        <thickness> [rho <rho>] [E <E>] [Cd <c>] [Cdt <c>] [segments <n>] [buoys ..] [anchors ..]
//        growth line with fronds: from every node a branch of n flexible rods, free at its tip, that streams with the flow
//
//   current <ux uy uz> [profile <file>] [ramp <t>]   of the nets, pipes and moorings of the farm (profile: lines z ux uy uz)
//   water nu <nu>                                    kinematic viscosity (1.35e-6)
//   net_type <name> d <twine> l <bar length> (EA <N> | E <Pa>) [Sn <Sn>] [rho <rho>] [k2 <k>] [beta <s>] [Ca <c>]
//        [break <N>] [drag towed|kristiansen] [lift kristiansen|high] [Cd_scale <f>] [cd_max <c>] [Sn_max <Sn>] [sag <s>]
//        d: twine diameter, l: half mesh; EA, break per twine; Sn: default of the square mesh, d/l (2 - d/l); drag: the
//        coefficients (aqua/coral_screen.h), default towed: fitted to towing tests; lift: that of kristiansen
//   rope_type <name> d <d> mass <kg/m> EA <N> [k2] [beta] [D <drag diameter>] [Cd <c>] [Cdt <c>] [Ca <c>] [break <N>]
//        [contact <radius>] [compression] [EI <N m^2>]
//   cloth_type <name> Et <N/m> mass <kg/m^2> [nu] [rho] [beta] [Cd] [Cdt] [Ca <m>] [sag] [break <N/m>]
//        (break: its strength, told once when it is reached; the fabric keeps its load)
//   net <name> type <net type> <shape> [attach <ring> | attach body <b> | attach ground |
//        attach frame <member prefix> [tol <r>]] [in <system>]
//        [rigid] [no_wake] [wake_recovery <L>]     (L: length over which the wake fades behind the net; default 4 widths of the net)
//        shape: circular <x y> R <R> [R_bottom <R>] top <z> depth <h> [cone <h> <nr>] n <nc> <nz>   (depth <= 0: open, rising
//               inwards)
//             | box <x y> <Lx> <Ly> top <z> depth <h> n <nx> <ny> <nz> [open]
//             | sheet <x y z> <e1x e1y e1z> <e2x e2y e2z> n <n1> <n2>     (corner, width and depth vectors; hung at e1)
//        attach: the top row to the nearest nodes of a collar, a body, the ground (default); frame: every edge node within
//        tol of a node of the members with that prefix to it (panels of a rigid cage); rigid: all nodes; in: the
//        system of another net (nets that share ropes or contacts)
//   Nodes of nets, ropes and rings: <net>:top.<i>, <net>:bottom.<i>, <net>:centre, <net>:<i>, <rope>:<i>, <ring>:<i>;
//   an end of a rope: such a node, 'at <x y z>' (a new free node), or '<body|ground> <x y z>'.
//   rope <name> type <rope type> a <end> b <end> n <segments> [L <L>] [in <system>] [seabed <z>]
//        [break_time <t>]   (hung on its catenary at the start; seabed: a flat one for its system, else that of bathymetry)
//   tie <net> ring <ring> [type <rope type>] [L <L>] [n <segments>]     the bottom row of the net to a sinker tube, node
//        by node: fixed to it, or on ropes
//   hang <name> ring <sinker tube> from <collar> n <chains> type <rope type> segments <n> [L <L>] in <net>
//        chains or ropes from the (outer) pipe of the collar to the sinker tube
//   node_weight <name> at <node> mass <kg> [volume <m^3>] [CdA <m^2>] [Ca <c>]
//   sinkers <name> net <net> n <n> mass <kg> [volume <m^3>] [CdA <m^2>]     spread evenly over its bottom row
//   fronds <name> on <rope> nodes <n> fronds <per node> <length> <width> <thickness> [rho] [E] [Cd] [Cdt] [Ca] [segments <n>]
//        (written by seaweed) from every node of the rope one branch that stands for the fronds of that node: rods with
//        the bending stiffness of their blades (bars with EI), free at the tip
//   net_contact <net> [ring <ring>] [k <N/m>] [c <s/m>] [mu <mu>]          the net against the pipes of a collar or sinker
//        tube; ropes whose type has a contact radius touch the nets of their system by themselves
//   fouling <net> (logistic dSn <dSn> mass <kg/m^2> [d50 <d>] [tau <d>] | file <table: day dSn mass>) [day <d0>]
//        [rate <days per s>] [depth <z0>] [rho <rho>] [wash <day> <share left>] ...
//   bag <name> type <cloth type> <shape as net> [attach ..] head <h> [filling <f>] [pump <Q> <t0> <t1>] [leak <c>]
//        [no_sloshing]                             closed cage with the water it encloses (without a fluid grid)
//        [wall]                                    in NHFLOW: the fabric is a wall of the resolved water, inside and
//        outside, coupled in every stage (coral/reef3d/coral_cage_wall.h): no drag coefficients, no model of the inner
//        water; head: the level inside at the start above the outer one; filling: the inner level starts lower by the
//        missing water; pump: at the inner surface; open: no floor. Panels about as large as the cells of the grid. In
//        other solvers and without a fluid as if it were not given
//   skirt <name> type <cloth type> net <net> depth <d> [wall]      lice skirt: fabric on the net from its top row down to d
//   fish <net>                                    in REEF3D (CFD, NHFLOW): the fish given at points inside this net (their
//        forces fish_forces.dat, X 340 1; their oxygen fish_oxygen.dat, C 30) move and deform with it. Fish with a brain
//        (X 193) see all nets of the farm
//   ballast <name> body <b> at <x y z> mass <kg> t0 <t> t1 <t>     water taken in (< 0: given off) between t0 and t1
//   float_pipe <name> members <prefix> <n> D <D> [beside <prefix>] [members <prefix> <n> D <D> ..] [Cd] [Cdt] [Ca] [Cda] [strips <n>]
//        loads of the water, and of the wind (Cda) on the part above it, on the pipes <prefix><k>; beside: the pipes in
//        whose wake they come (same number of members and elements), given on both sides
//   pipe_ring <name> members <prefix> <n>          the ring of the members <prefix>0 .. <prefix>(n-1) as a name for nodes
//   pipe_check <name> members <prefix> <n> [members ..] D <D> t <t> E <E>     channels <name>_stress [Pa], <name>_buckling: the
//        largest stress of the pipes and their bending moment over that of their collapse (structure/coral_pipe_check.h);
//        a collar writes <collar>_pipe for its pipes
//
// Operations at the pens:
//   ship_side <name> ship <body> collar <collar> at <x y z> normal <nx ny nz> D <D> [size <L> <h>] [stiffness <N/m^2>]
//        [damping <s/m>] [friction <mu>]           the pipes (diameter D) of a collar against the plane side of a ship through a
//        point, normal towards the pen (aqua/coral_pen_ship.h). Its lines: hawser <name> a <ship> .. b <collar node> ..
//   haul <rope> speed <m/s> from <t> until <t> [min <L>]       hauled in (< 0: paid out); several lines add up; channel
//        <rope>_length
//   crowd <net> mass <kg> [packed <kg/m^3>] [stiffness <Pa>]   the fish in a closed net: packed at 250 kg/m^3 of the water that
//        is left in it, above it they push with 500 Pa (rho/packed - 1) (aqua/coral_net_crowd.cpp; both numbers are estimates);
//        channels <net>_water [m^3] _density _crowding [Pa]
//   feeding <name> net <net> rate <kg/s> sink <m/s> tau <s> [at <x y>] [ring <R0> <R1>] [fish <z1> <z2>] [from <t>] [until <t>]
//        [diffusivity <m^2/s>] [parcels <per s>] [seed <n>]        pellets, eaten and lost feed (aqua/coral_feeder.h)
//   rov <name> body <b> volume <m^3> CdA <x y z> added <x y z> thrust <surge sway heave yaw> [zb <m>] [turning <x y z>]
//        [added_inertia <x y z>] [lag <s>] [wn <1/s>] [zeta <z>] [ff <f>] (way <t> <x y z> <heading> ... |
//        inspect <net> [distance <m>] [depths <z1> <z2> <step>] [speed <m/s>] [from <t>] [outside])
//        a vehicle (aqua/coral_rov.h); its tether: a rope with an end '<b> <x y z>'
//
// Values that may be set while the model runs, the inputs of an FMU (io/coral_fmu_export.h) and the unknowns of io/coral_live.h:
//   input <name> current <ux uy uz>                a current along the vector [m/s], added to 'current'
//   input <name> wind                              a factor on the wind of pipes, nets and ropes (1)
//   input <name> force <body> <x y z> <dx dy dz>   a force along the direction at a point of a body [N]
//   input <name> haul <rope or winch>              hauled in at this speed [m/s]
//   input <name> drag <net>                        a factor on the drag and lift of a net (1)
//   input <name> rov <rov> x|y|z|heading           the wanted position [m], heading [deg]
//        each with [start <v>]
//   estimate .., measure .., follow .., live ..    io/coral_live.h

#ifndef CORAL_INPUT_FARM_H_
#define CORAL_INPUT_FARM_H_

#include"coral/io/coral_input_item.h"
#include"coral/hydro/coral_waves.h"
#include"coral/mooring/coral_seabed.h"
#include"coral/wind/coral_wind.h"
#include<map>
#include<memory>
#include<ostream>
#include<set>
#include<string>
#include<utility>
#include<vector>

namespace coral
{
    class coral_case;

    using input_lines = std::vector<std::pair<int, std::vector<std::string>>>;

    // the farm keywords of the first group written out
    input_lines expand_farm(const input_lines&);
    // every word of these lines is a key or a value of the right kind, else an error with the line and the word
    // (coral_input_farm_check.cpp; expand_farm begins with it)
    void check_farm(const input_lines&);

    // the keywords handled by build_farm, and those of them whose second word is a name
    const std::set<std::string> &farm_keywords();
    const std::set<std::string> &farm_named();

    struct farm_context
    {
        std::map<std::string, std::vector<int>> *stations = nullptr;     // frame member -> bodies of its nodes
        std::shared_ptr<const wave_kinematics> kin;
        std::shared_ptr<const seabed_surface> bathymetry;
        bool fluid_bed = false;
        std::shared_ptr<const wind_inflow> wind;                         // on pipes, nets and ropes above the water
        double rho_air = 1.225;
        double rho = 1025.0, g = 9.81;
        std::string dir = ".";
        std::ostream *msg = nullptr;
    };
    // nets, ropes, cloths, pipes, ... of the items into the model of the case
    void build_farm(coral_case&, const std::vector<input_item>&, const farm_context&);
}

#endif
