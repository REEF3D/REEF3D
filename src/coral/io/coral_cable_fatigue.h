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
// REEF3D::CORAL: fatigue of cables, risers and umbilicals (dynamic mooring lines) from tension and curvature.
//
// The stress in a component of the cross-section (the copper wires of a conductor, the wires of the armour, a sheath)
//     sigma(theta) = kT T - (kC c + kM m) . e(theta)
// at n points around it: T the tension of the line at a node, c the curvature vector there (towards the centre of
// curvature; the outer side of the bend is stretched), e(theta) = u cos(theta) + w sin(theta), m the friction
// moment of the armour there (stick and slip: EI_stick of the line, coral_mooring_armour.cpp). kT [Pa/N] and kC [Pa m] are
// the stress factors of the component (from a cross-section analysis; a solid pipe or wire bundle: 1/A and E r). kM
// [Pa/(N m)]: the stress of the wires that stick over the friction moment, for n wires of the area A at the radius r at
// full slip pi^2 / (4 n A r) (stuck, a fifth less); kC is then the local bending of the wires that slide. u is the
// horizontal direction across the vertical plane of the cable made normal to its tangent, w = t x u: theta = 0 and 180
// deg see the bending out of that plane, 90 and 270 deg the bending in it. The cable does not twist.
//
// The stresses are taken at every converged step, their cycles counted by rain flow (core/coral_cycles.h) and summed
// after Miner with the S-N curve of the component (the range in MPa), so the waves, the motion of the floater and
// vortex-induced vibration are counted in one signal. No mean stress correction; without kM the friction between the
// layers is counted only as far as it is in kC. Sections of one line (<name>.1, <name>.2, ...) go under its name.
//
// Or, with the layers of the armour (layer <wires> <d> <r> <lay angle>, from the outside in) and a friction coefficient, the
// stress of single armour wires that slide in the cable (mooring/coral_armour_wires.h): kT T -+ kC c.e at the two faces of a
// wire (its own bending, kC = E d/2 unless given) plus its friction force over its area. That holds also where the bend
// changes along the cable or the wires are held (hang-off, bend stiffener, buoyancy modules), for which the factors above,
// made for an even bend, give too long lives. The wires follow the cable from the first step on, the cycles count from
// 'from'. At every node: the worst place of each wire and face within half a segment to both sides; the columns of the
// damage count the wires and faces, theta is where the worst wire lies.
//
// The table: per line, node and component the tensions, curvatures, stresses, the point with the largest damage, the
// life [years] there (without a design factor) and the damage per year at all points (sea states: their sum with the
// share of the time, CORAL <table> fatigue <share> ..., post/coral_fatigue.h).

#ifndef CORAL_CABLE_FATIGUE_H_
#define CORAL_CABLE_FATIGUE_H_

#include"coral/core/coral_cycles.h"
#include"coral/core/coral_types.h"
#include"coral/mooring/coral_armour_wires.h"
#include<iosfwd>
#include<string>
#include<vector>

namespace coral
{
    class model;
    class mooring_system;

    // a component of the cross-section of the lines that match (a name, also of a line of sections, or a pattern with * ?)
    struct cable_component
    {
        std::string lines, name;
        double kT = 0.0, kC = 0.0, kM = 0.0;      // [Pa/N], [Pa m], [Pa/(N m)]
        sn_curve sn;                    // of the range in MPa (sn.ref 1e6)
        int n = 16;                     // points around the cross-section
        // single armour wires (with layers): friction coefficient, pressure between the layers without tension [Pa]
        std::vector<armour_layer> layers;
        double mu = 0.0, pressure = 0.0;
    };

    class cable_fatigue
    {
    public:
        // from, every, shift as for channel_statistics; throws if a component matches no dynamic line
        void open(const std::string &file, const model&, const std::vector<cable_component>&, double from, double every, double shift);
        void sample(const model&, double t);
        void write() const;             // the table anew (through a temporary file)
        bool due(double t) const {return t - shift_ >= next_write_;}
        void written(double t);
        // the shortest life per line and component, with its place
        void summary(std::ostream&) const;

        struct result
        {
            std::string line, component;
            int node = 0;               // counted from end a over all sections
            double s = 0.0;             // arc length from end a
            double T_mean = 0.0, T_max = 0.0, c_mean = 0.0, c_max = 0.0;
            double sig_mean = 0.0, sig_std = 0.0, sig_min = 0.0, sig_max = 0.0;      // at the point theta [Pa]
            double theta = 0.0;         // [deg]
            bool wires = false;         // single armour wires
            double damage = 0.0;        // at that point over the time counted
            double life = 0.0;          // [years]
            std::vector<double> rate;   // damage per year at all points
        };
        std::vector<result> results() const;
        double time() const {return n_ > 1 ? t1_ - t0_ : 0.0;}

        void save_state(std::vector<double>&) const;
        bool load_state(const std::vector<double>&, size_t &k);

    private:
        struct point
        {
            cycle_counter c;
            double D = 0.0, mean = 0.0, m2 = 0.0, mn = 0.0, mx = 0.0;
        };
        struct node_t
        {
            const mooring_system *sys;
            int line, i;                // the line of the system and its node
            int cable, k;               // the cable and the count of the node along it
            double s;
            Vec3 u;
            double T_mean = 0.0, T_max = 0.0, c_mean = 0.0, c_max = 0.0;
        };
        struct track {int node, comp; std::vector<point> p;};
        // the armour wires of one cable: points at every second element (place by place, wire by wire, both faces)
        struct wire_track
        {
            int comp, first, last;      // the nodes of the cable: first .. last-1
            armour_wires w;
            std::vector<Vec3> u;        // the direction across the plane of the cable, per node
            std::vector<double> cu, cw, T;
            std::vector<std::vector<point>> p;      // per wire
            int places() const {return (w.elements() + 1)/2;}
            int element(int j) const {return 2*j;}
        };
        static void add(point&, double s, long n, const sn_curve&);
        void sample_wires(double t);
        std::string file_;
        double from_ = 0.0, every_ = 60.0, shift_ = 0.0, next_write_ = 0.0;
        std::vector<cable_component> comp_;
        std::vector<std::string> cable_;
        std::vector<node_t> node_;
        std::vector<track> track_;      // node by node, component by component
        std::vector<wire_track> wire_;
        long n_ = 0;
        double t0_ = 0.0, t1_ = 0.0;
        bool moved_ = false;            // the wires have seen a step
        double tw_ = 0.0;               // the last one
    };
}

#endif
