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
// REEF3D::CORAL: VTK PolyData (ASCII .vtp) of the structure for ParaView: beam elements and mooring
// lines as lines, the bodies as vertices (cell data "kind": 0 body, 1 beam element, 2 mooring line,
// 3 superelement element between recovered nodes, 5 bar of a net, 6 rope), shells as polygons (4) and the fabric of closed
// cages and skirts as triangles (7), soft sails given by their shape as polygons (8) with the pressure difference over the
// cloth ("sail_pressure" [Pa], positive towards the lee side for positive angles of attack), rocks (rock_bed) as triangles (9); "tension": of the ropes and per twine of the nets [N], the larger principal force of the fabric [N/m].

#ifndef CORAL_VTP_H_
#define CORAL_VTP_H_

#include"coral/core/coral_types.h"
#include<string>

namespace coral
{
    class model;

    // false if the file cannot be written
    bool write_vtp(const model&, const std::string &file, const Vec3 &origin=Vec3::Zero());     // origin: added to the points
}

#endif
