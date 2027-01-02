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

#ifndef BCMOM_H_
#define BCMOM_H_

#include "surftens.h"
#include "roughness.h"
#include "wall_cut.h"

class lexer;
class fdm;
class ghostcell;
class field;
class turbulence;
class VOF_PLIC;
struct cfd_wall_list;

using namespace std;

class bcmom : public surftens, public roughness
{
public:
    bcmom(lexer*);
    virtual ~bcmom() = default;
    // the field of the component of gcval, then the three velocities of the stage
    void bcmom_start(fdm*,lexer*,ghostcell*,turbulence*,field&,field&,field&,field&,int);
    // N 60: the faces of the wall law of component c with u+^2 times the size of the cell, in the order of
    // wall_laws; false: a surface tension, moving bodies, a sediment bed, or too many different walls
    bool wall_list(lexer*,fdm*,int c,cfd_wall_list&);
    // the faces of a floating body (gcdf), with the speed relative to it: made again at every step
    bool wall_list_body(lexer*,fdm*,int c,cfd_wall_list&);
    void bcmomPLIC_start(fdm*,lexer*,ghostcell*,turbulence*,VOF_PLIC*,field&,field&,field&,field&,int);

private:
    void wall_laws(lexer*,fdm*,turbulence*,field&,field&,field&,field&,int);
    void wall_law_u(lexer*,fdm*,field&,field*const*,int,int,int,int,int,bool);
    void wall_law_v(lexer*,fdm*,field&,field*const*,int,int,int,int,int,bool);
    void wall_law_w(lexer*,fdm*,field&,field*const*,int,int,int,int,int,bool);

    // D 1 2: the walls in the cut cells (wall_cut.h), the list kept as long as the open fractions are the same
    void wall_law_cut(lexer*,fdm*,field&,field*const*,int c);
    bool cut_face(lexer*,fdm*,int c,const int*);
    std::vector<cut_wall> cw[3];
    bool cw_done[3]={false,false,false};
    unsigned long long cw_sum[3]={0,0,0};
    const fdm *cw_a[3]={nullptr,nullptr,nullptr};

    // |U| u at a face of the wall law, relative to the wall; df: a direct forcing face, perhaps of a moving body
    double wall_vel(lexer*,fdm*,field&,field*const*,int,int,int,int,int,bool);

    // u+ of the wall law at half a cell z0 from the wall with the roughness ks: the logarithm is worked out
    // when z0 or ks is another than at the face before (the faces of a wall share them)
    inline double uplus_wall(double z0, double ks)
    {
        if(z0!=up_z0 || ks!=up_ks)
        {
        up_val = (1.0/kappa)*MAX(1.0,log(30.0*(z0/ks)));
        up_z0 = z0;
        up_ks = ks;
        }

        return up_val;
    }

    const double kappa;
    double up_z0=-1.0, up_ks=-1.0, up_val=0.0;
};
#endif
