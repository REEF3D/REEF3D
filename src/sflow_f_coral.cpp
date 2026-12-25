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

#include"sflow_f.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"sflow_amr.h"
#include"sflow_device.h"
#include"coral/reef3d/coral_reef3d.h"
#include"coral/reef3d/coral_fluid_sampler.h"

// REEF3D::CORAL beside SFLOW (Z 40 1): one-way, the water of SFLOW at CORAL's points (coral.txt fluid_kinematics, e.g. the
// stations of a moored ship, hull_flow), sampled after every step. The bodies of SFLOW (X 10: a passing ship as a pressure
// patch) stay SFLOW's own, but for a ship driven by CORAL (fluid_body, 6DOF_sflow_external.cpp).

void sflow_f::coral_ini(lexer *p, fdm2D *b, ghostcell *pgc)
{
    pcoral = new coral_reef3d(p,pgc);

    coral_sampler_sflow::filler fill;
    if(pdev!=nullptr)
    fill = [this,p,b,pgc](const std::vector<double> &xyz){ device_points(p,b,pgc,xyz); };

    pcoral->set_sampler(new coral_sampler_sflow(p,b,pamr,fill));

    // restart from a checkpoint (I 45 1): the state of CORAL read with the fluid
    if(p->I45==1)
    {
    pcoral->restart(coral_ckpt);
    coral_ckpt.clear();
    }

    pcoral->ini(p,pgc);
}

// SFLOW on a device (N 60): the cells around the points in a step without the fields of the host. One box around all of
// them when that is not much more than a box each; at the edge of the grid, on a curvilinear or a multi-block grid all
// fields (the ghost cells, the cells of a point)
void sflow_f::device_points(lexer *p, fdm2D *b, ghostcell *pgc, const std::vector<double> &xyz)
{
    if(device_pulled==p->count || xyz.empty())
    return;

    const int n = int(xyz.size()/3);
    bool full = p->geo_curv==1 || pdmb!=nullptr;
    int i0=p->knox, i1=-1, j0=p->knoy, j1=-1;
    std::vector<int> ic, jc;

    for(int q=0; q<n && !full; ++q)
    {
        const int a = p->posc_i(xyz[3*q]), c = p->j_dir==0 ? 0 : p->posc_j(xyz[3*q+1]);

        if(xyz[3*q]<p->global_xmin || xyz[3*q]>p->global_xmax || xyz[3*q+1]<p->global_ymin || xyz[3*q+1]>p->global_ymax)
        continue;

        if(a<2 || a>=p->knox-2 || c<2 || c>=p->knoy-2)
        full = true;

        if(!ic.empty() && ic.back()==a && jc.back()==c)
        continue;

        ic.push_back(a);
        jc.push_back(c);
        i0 = MIN(i0,a);
        i1 = MAX(i1,a);
        j0 = MIN(j0,c);
        j1 = MAX(j1,c);
    }

    if(full)
    {
    device_pull(p,b,pgc);
    if(pdmb!=nullptr)
    device_mb_pull(p,b,pgc);
    return;
    }

    if(ic.empty())
    return;

    if(double(i1-i0+5)*double(j1-j0+5) < 100.0*double(ic.size()))
    pdev->pull_box(p,b,i0-2,i1+2,j0-2,j1+2);

    else
    for(size_t q=0; q<ic.size(); ++q)
    pdev->pull_box(p,b,ic[q]-2,ic[q]+2,jc[q]-2,jc[q]+2);
}
