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
// REEF3D::CORAL: a point that moves on its own in time (not a body): the end of a spring on something the model does
// not carry as a body, e.g. a cleat on a floating pontoon that follows the water level (hydro/coral_float_point.h).
// Defined here so that the structure can use what the hydrodynamics provides without depending on it.

#ifndef CORAL_ANCHOR_H_
#define CORAL_ANCHOR_H_

#include"coral/core/coral_types.h"

namespace coral
{
    class moving_point
    {
    public:
        virtual ~moving_point() = default;
        // position and velocity (global) at time t
        virtual void at(double t, Vec3 &p, Vec3 &v) const = 0;
    };
}

#endif
