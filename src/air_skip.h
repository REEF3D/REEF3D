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

#ifndef AIR_SKIP_H_
#define AIR_SKIP_H_

// The single phase (F 41): the cells and faces in the air whose result nothing uses.  The turbulence model
// takes the air out of its equations and extends its fields into it (turb_single.h); the velocities of the air
// are those of the water extended after every projection (cfd_singlephase.h).  Convection, diffusion,
// sources and gradients made there were thrown away.
// air_skip: the mask of the grid at work, 1 at [IJK] of a cell or face to leave out (nullptr: none).  The
// turbulence model and momentum_rk set it around their terms (air_skip_scope); a scheme that does not ask for
// it makes all of them, as before, with the same result.
extern const unsigned char *air_skip;

struct air_skip_scope
{
    const unsigned char *old;
    air_skip_scope(const unsigned char *m) : old(air_skip) { air_skip = m; }
    ~air_skip_scope() { air_skip = old; }
    air_skip_scope(const air_skip_scope&) = delete;
    air_skip_scope& operator=(const air_skip_scope&) = delete;
};

#define AIRSKIP (air_skip!=nullptr && air_skip[IJK]!=0)

// the row of a cell or face left out: it keeps the value given
template<class M> inline void air_skip_row(M &m, double *rhs, int n, double val)
{
    m.p[n] = 1.0;
    m.n[n] = m.s[n] = m.e[n] = m.w[n] = m.t[n] = m.b[n] = 0.0;
    rhs[n] = val;
}

#endif
