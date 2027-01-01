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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef CONVECTION_H_
#define CONVECTION_H_

class lexer;
class fdm;
class fieldint;
class field;
class ghostcell;

using namespace std;

class convection
{
public:
    virtual ~convection() = default;


virtual void start(lexer*,fdm*,field&,int,field&,field&,field&)=0;

    // N 59 (godunov, godunov_device): the level set of the density at the start of the update (nullptr:
    // a->phi) and the time of the update (<= 0: dt); consistent(): the scheme carries the momentum with
    // the mass flux and takes these
    virtual void consistent_set(field*, double, bool=false) {}
    virtual bool consistent() const {return false;}
    // N 70: the momentum (rho* - rho) u* the level set takes or adds, per volume, of every control volume of the
    // start() calls until the next lost_to (an array of the grid, or nullptr); momentum_rk::column_return
    virtual void lost_to(double*) {}

    // a scheme on a device (N 60). hold(true) .. hold(false): the velocities U, V, W of the calls of
    // start() in between, the level set a->phi and that of consistent_set do not change, a device
    // sends them once. ls_stages: the n SSP-RK stages of the level set of momentum_rk::ls_rk_all (phi(n)
    // in ls and lsrk, the mask of F 48 set) with the level set kept on the device, only the ghost cells
    // (ghostcell::start4 with gcv on the host) and the cells next to them going back and forth between
    // the stages; false: nothing done, the stages of the host run.
    virtual void hold(bool) {}
    virtual bool ls_stages(lexer*, fdm*, ghostcell*, field&, field&, field&, field&, int, int) {return false;}

};

#endif
