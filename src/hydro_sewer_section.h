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

#ifndef HYDRO_SEWER_SECTION_H_
#define HYDRO_SEWER_SECTION_H_

/*--------------------------------------------------------------------
REEF3D::HYDRO sewer: cross-section of a pipe or channel as a function of
the depth h above its invert. No lexer or MPI dependency.

  CIRCULAR      diameter H
  RECT_CLOSED   height H, width B
  RECT_OPEN     height H, width B (above H the walls go on vertically)
  TRAPEZOIDAL   height H, bottom width B, side slopes s1, s2 (run/rise),
                open, above H vertical walls

A closed section has the width 0 above its crown: no storage, the head is
then a pressure. For the nested Newton iteration (Casulli & Stelling 2013)
the area is split into A = A1 - A2, both with a width that never decreases
with the depth (split()): A2 starts at the depth where the width shrinks.
--------------------------------------------------------------------*/

class hydro_sewer_section
{
public:
    enum shape {CIRCULAR,RECT_CLOSED,RECT_OPEN,TRAPEZOIDAL};

    shape type = CIRCULAR;
    double H = 0.0, B = 0.0, s1 = 0.0, s2 = 0.0;

    bool closed() const {return type==CIRCULAR || type==RECT_CLOSED;}
    double area(double h) const;
    double width(double h) const;               // free surface
    double hydraulic_radius(double h) const;
    double critical(double E) const;            // critical depth of the specific energy E, at most H for a closed section
    void split(double h, double &A1, double &W1, double &A2, double &W2) const;
    double full_width_depth() const;            // the depth above which W1 is constant
};

#endif
