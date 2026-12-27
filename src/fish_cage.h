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

#ifndef FISH_CAGE_H_
#define FISH_CAGE_H_

//  The cages of a fish farm for the fish models: a school given at points (its forces on the water, X 340, and its oxygen,
//  C 30) moves and deforms with the net it is in, and a fish with a brain (X 193) sees the nets. The nets are those of
//  REEF3D::CORAL (coral.txt, keyword fish; coral/reef3d/coral_farm_link), which registers itself here; without it the
//  points stay where they are given.

class fish_cage
{
public:
    fish_cage() {current() = this;}
    virtual ~fish_cage() {if(current()==this) current() = nullptr;}
    fish_cage(const fish_cage&) = delete;
    fish_cage &operator=(const fish_cage&) = delete;

    static fish_cage *instance() {return current();}

    // the point x of the start configuration to where its cage has it now; false: x lies in no cage
    virtual bool carry(double *x) const = 0;
    // counts the time steps the cages have moved
    virtual long moves() const = 0;
    // the distance from x along the unit vector e to the nearest net, at most D
    virtual double see(const double *x, const double *e, double D) const = 0;

private:
    static fish_cage *&current()
    {
        static fish_cage *c = nullptr;
        return c;
    }
};

#endif
