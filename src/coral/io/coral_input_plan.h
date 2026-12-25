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
// REEF3D::CORAL input of linear waves at breakwaters and in harbours, computed while the input is read (nothing else is needed in
// the file; 'time dt 1 end 0' skips the time integration):
//
//   section_waves <name> box <x0> <x1> <z0> [box ...] periods <T_min> <T_max> <n> [heading <deg> ...] [depth <h>] [mass <kg/m>]
//        [cog <x z>] [gyration <r>] [spring <kx> [<kz>]] [pitch_damping <share>] [heave_damping <share>] [cell <d>]
//        [save <file>]
//        (a long floating body in two dimensions: its section below the still water as rectangles from the surface down to z0; the
//        wave height behind and before it over the incident one, free in surge, heave and pitch and held still, motions, forces
//        and the mean force, per metre of length; heading from the normal of the body (0); depth 0: deep water; mass: default
//        the displaced water; cog: default 0 0; gyration: about it, default a third of the breadth; spring: of the mooring,
//        N/m per m; pitch_damping, heave_damping: shares of the critical damping (0), for the vortices at skirts and bilges
//        (concrete pontoons with skirts 1 m deep in 2D CFD, waves of 0.4 to 1 m: pitch 0.03 - 0.1, heave 0.05 - 0.1); written to save
//        (<name>_section.dat); coral/panel/coral_section_waves.h)
//   plan_waves <name> grid <x0> <x1> <y0> <y1> <dx> sea <Hs> <Tp> [gamma <3.3>] direction <deg> [spread <s>] [components <nf> <nd>]
//        [depth <h>] [sponge <w>] [land <polygon> <R>] ... [wall <line> <transmission>] ... [area <name> <polygon>] ...
//        [save <file>] [vtk <file>]
//        (wave height in a harbour by linear diffraction, one depth; direction: the waves travel to it, from the x axis;
//        spread: cos^s about it (0: one direction); components: frequencies and directions (11 9); land: a file with x y per
//        line, R: the share of the wave height that its shore reflects; wall: a thin breakwater along the points of a file,
//             <transmission>:  closed | open <Kt> [<Kr>] | table <file> (T Kt [Kr] per line) | section <name> <free | held>
//             (of a section_waves line before it, its first heading; without Kr no energy is lost, else Kr lies between 1 - Kt and sqrt(1 - Kt^2));
//        area: the root mean square of Hs in a polygon; written to save (<name>_plan.dat) and vtk (Hs, Hs over that of the sea,
//        land); coral/panel/coral_plan_waves.h)

#ifndef CORAL_INPUT_PLAN_H_
#define CORAL_INPUT_PLAN_H_

#include"coral/io/coral_input_item.h"
#include"coral/panel/coral_section_waves.h"
#include<map>
#include<ostream>
#include<set>
#include<string>
#include<vector>

namespace coral
{
    const std::set<std::string>& plan_keywords();

    // the sections computed so far, for the walls of the plans behind them
    typedef std::map<std::string, std::vector<section_waves_result>> section_table;

    // path: a file name of the input with its folder; check_only: read, not computed
    void run_plan_item(const input_item &it, section_table &sections, double rho, double g, const std::string &dir, bool check_only, std::ostream &out);
}

#endif
