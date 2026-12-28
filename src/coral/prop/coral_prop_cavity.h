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
// REEF3D::CORAL: a sheet cavity on the back of the blades that is given, not computed: its length and thickness over the angle of
// the blade, from an experiment or another code. Its effect on the flow and its sound follow from that.
//
// The blade stays the surface of the panel method, the cavity becomes sources on it (transpiration): the water flows over the cavity if
//   dphi/dn = -Vin.n + q,    q = dh/dt + div(h V),    h the thickness, dh/dt at a point of the blade, V the velocity along the surface
// without the part that the cavity itself induces there (coral_prop_bem.h): to first order in h.
// By the flow through the edges of the panels, so the sum of q dS is the rate of the volume, dV/dt, to the last digit, and the sound needs
// one derivative in time, not two of the volume.
//
// Section of the cavity: h = 4 H s (1 - s), s from 0 at 'from' to 1 at 'from' + length along the chord. The sections in between linearly
// over r; no cavity closer to the hub than the first section, beyond the last one as there.
// Over the angle: length and H are squares of cubic splines through the square roots, with slope 0 where they are 0: they meet the
// data, are never negative, begin and end smoothly (a kink in the volume is a peak in the sound) and are 0 between two zeros.
//
// File (one keyword per line, # comment; angles in degrees from the top, z up, in the direction of the rotation):
//   angles <a1> <a2> ..       increasing, less than a revolution; repeated in every revolution. The first and the last with values 0, or
//                             the data go around
//   section <r/R>             increasing; then the lines
//     length <l1> ..          of the cavity over the chord, per angle
//     thickness <H1> ..       its largest thickness over the diameter
//     from <xi>               its begin over the chord, 0 (leading edge) if there is no line
//   volume <V1> ..            of the cavity of one blade over D^3, per angle: the thickness is scaled to it. Without lines 'thickness' it is
//                             proportional to length times chord
// Nothing checks the pressure: the cavity is where the file says, also where the pressure is above that of vapour.

#ifndef CORAL_PROP_CAVITY_H_
#define CORAL_PROP_CAVITY_H_

#include"coral/core/coral_types.h"
#include"coral/prop/coral_prop_bem.h"
#include"coral/prop/coral_prop_geometry.h"
#include<string>
#include<vector>

namespace coral
{
    // a small volume in the water, its rate, and the force on the water there besides the pressures on the blade (coral_prop_flow.h)
    struct prop_volume {Vec3 y; double V, Vt; Vec3 F = Vec3::Zero();};

    // the file
    class prop_cavity
    {
    public:
        struct section {double r = 0.0, from = 0.0; std::vector<double> length, thickness;};    // over R, chord, chord, D
        std::vector<double> angle;                      // [rad]
        std::vector<section> sec;
        std::vector<double> volume;                     // over D^3, or none

        bool read(const std::string &file, std::string &msg);   // calls prepare
        bool prepare(std::string &msg);                         // after a change of the members above

        struct shape {double from = 0.0, l = 0.0, H = 0.0, lt = 0.0, Ht = 0.0;};        // over chord and D; t: over the angle
        shape at(double r, double a) const;             // at the radius r over R and the angle a
        // the part of the disc, over R^2, between the radii r0 and r1 over R where there is a cavity at the angle a: the sum of r1^2 - r0^2
        double ring(double r0, double r1, double a) const;
        double largest_step() const {return step_;}     // between two angles at which there is a cavity [rad]

    private:
        // square of a periodic cubic
        struct curve
        {
            std::vector<double> y, d;
            void set(const std::vector<double> &a, const std::vector<double> &v);
            void at(const std::vector<double> &a, double x, double &v, double &vt) const;
        };
        std::vector<curve> len_, thi_;
        double step_ = 0.0;
        friend class prop_sheet;
    };

    // on the grid of a blade
    class prop_sheet
    {
    public:
        prop_sheet(const prop_cavity&, const prop_geometry&, const prop_grid &blade, const std::vector<prop_panel>&, int sectors);

        // the cavity of a sector whose blade is at the angle a and turns with om; g, gt: factor of the thickness and its rate
        void set(int sector, double a, double om, double g=1.0, double gt=0.0);
        // its sources q [m/s] for the velocities v (in the axes of the sector), both on the panels from first() on
        void sources(int sector, const Vec3 *v, double *q) const;

        int first() const {return first_;}              // the panels of the back follow each other
        int panels() const {return n_;}
        int strips() const {return ns_;}
        double volume(int sector) const;                // [m^3]
        double rate(int sector) const;                  // [m^3/s]
        double volume(int sector, int panel) const {return V_(panel, sector);}
        // the cavity over a strip as one volume at its centre, in the axes of the sector
        prop_volume lump(int sector, int strip) const;
        const prop_cavity &data() const {return c_;}    // thickness with the scale of the volume

    private:
        int first_ = 0, n_ = 0, nc_ = 0, ns_ = 0;
        prop_cavity c_;
        double D_ = 1.0;
        std::vector<double> xi_, r_;                    // nodes along the chord, along the span (over R)
        std::vector<Vec3> c_pan_;
        std::vector<double> S_;
        std::vector<Vec3> mi_, mj_;                     // edges times the normal, along the chord (nc+1)*ns, along the span nc*(ns+1)
        MatX V_, Vt_;                                   // panels x sectors
        MatX hi_, hj_;                                  // thickness at these edges
    };
}

#endif
