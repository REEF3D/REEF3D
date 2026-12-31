/*--------------------------------------------------------------------
REEF3D
Copyright 2018-2026 Tobias Martin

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
Author: Tobias Martin
--------------------------------------------------------------------*/

#include "mooring_dynamic.h"
#include "6DOF_output_dir.h"
#include "ckpt_pack.h"
#include "ghostcell.h"
#include "lagoon_nets.h"
#include "lexer.h"
#include "output_folder.h"
#include "runlog.h"
#include <cstdio>

mooring_dynamic::mooring_dynamic(int number) : line(number), beam(number)
{}

mooring_dynamic::~mooring_dynamic() {}

void mooring_dynamic::start(lexer *p, ghostcell *pgc)
{
    // Set mooring time step
    phi_mooring = 0.0;
    double t_new = phi_mooring * p->simtime + (1.0 - phi_mooring) * (p->simtime + p->dt);

    // start() is called at every RK substage of the 6DOF solver, but simtime only
    // advances once per time step: integrate only once per step, otherwise the
    // beam solver is called with t_old == t_new (zero step, division by zero)
    if(t_new - t_mooring <= 1.0e-12 * MAX(1.0, fabs(t_new)))
        return;

    t_mooring_n = t_mooring;
    t_mooring = t_new;

    // Update fields
    updateFields(p, pgc);

    // Update boundary conditions
    fixPoint << p->X311_xe[line], p->X311_ye[line], p->X311_ze[line];

    // Integrate from t_mooring_n to t_mooring
    Integrate(t_mooring_n, t_mooring);

    // Save mooring point
    saveMooringPoint(p);

    // Plot mooring line
    print_line(p);
}

void mooring_dynamic::updateFluidVel(lexer *p, ghostcell *pgc, int cmp)
{
}

void mooring_dynamic::updateFields(lexer *p, ghostcell *pgc)
{
    // Get position of points
    getTransPos(c_moor);

    // Fluid velocity
    updateFluidVel(p, pgc, 0);
    updateFluidVel(p, pgc, 1);
    updateFluidVel(p, pgc, 2);

    // Fluid acceleration
    for(int i = 0; i < Ne + 1; i++)
    {
        fluid_acc[i][0] = (fluid_vel[i][0] - fluid_vel_n[i][0]) / p->dt;
        fluid_acc[i][1] = (fluid_vel[i][1] - fluid_vel_n[i][1]) / p->dt;
        fluid_acc[i][2] = (fluid_vel[i][2] - fluid_vel_n[i][2]) / p->dt;
    }
}

void mooring_dynamic::mooringForces(
    double &Xme, double &Yme, double &Zme)
{
    // Tension forces if line is not broken
    if(broken == false)
    {
        Xme = Xme_;
        Yme = Yme_;
        Zme = Zme_;
    }

    // Breakage due to max tension force
    if(breakTension > 0.0 && fabs(getTensLoc(Ne)) >= breakTension)
    {
        Xme = 0.0;
        Yme = 0.0;
        Zme = 0.0;

        broken = true;
    }

    // Breakage due to time limit
    if(breakTime > 0.0 && t_mooring >= breakTime)
    {
        Xme = 0.0;
        Yme = 0.0;
        Zme = 0.0;

        broken = true;
    }
}

void mooring_dynamic::saveMooringPoint(lexer *p)
{
    // Get position and velocity of points
    getTransPos(c_moor);
    getTransVel(cdot_moor);

    // Save location of line
    c_moor_n = c_moor;

    // Save acceleration of line
    cdotdot_moor = (cdot_moor - cdot_moor_n) / p->dt;
    cdot_moor_n = cdot_moor;

    // Save reaction forces at mooring point
    if(p->mpirank == 0)
    {
        eTout << p->simtime << " \t " << getTensLoc(Ne) << endl;
    }

    Eigen::Vector3d tension = getTensGlob(Ne);
    Xme_ = -tension(0);
    Yme_ = -tension(1);
    Zme_ = -tension(2);
}

void mooring_dynamic::ckpt_state(std::vector<double> &v) const
{
    ckpt_beam_state(v);
    ckpt_put w{v};
    for(const Matrix3Xd *a : {&c_moor, &c_moor_n, &cdot_moor, &cdot_moor_n, &cdotdot_moor})
        w.m(*a);
    for(const vector<vector<double>> *a : {&fluid_vel, &fluid_vel_n, &fluid_acc})
        for(const vector<double> &e : *a)
            w.vd(e);
    for(double x : {Xme_, Yme_, Zme_, phi_mooring, t_mooring_n, t_mooring})
        w.d(x);
    w.m(fixPoint);
    w.m(a_O);
    w.b(broken);
}

void mooring_dynamic::ckpt_restore(const std::vector<double> &v, size_t &k)
{
    ckpt_beam_restore(v, k);
    ckpt_get r{v};
    r.k = k;
    for(Matrix3Xd *a : {&c_moor, &c_moor_n, &cdot_moor, &cdot_moor_n, &cdotdot_moor})
        r.m(*a);
    for(vector<vector<double>> *a : {&fluid_vel, &fluid_vel_n, &fluid_acc})
        for(vector<double> &e : *a)
            r.vd(e);
    for(double *a : {&Xme_, &Yme_, &Zme_, &phi_mooring, &t_mooring_n, &t_mooring})
        r.d(*a);
    r.m(fixPoint);
    r.m(a_O);
    r.b(broken);
    k = r.k;
}

void mooring_dynamic::print_line(lexer *p)
{
    // the beam's file (REEF3D_CFD_Beam: tensions, moments, quaternions), at its output times
    if(!print(p))
        return;

    int num = 0;

    if(p->P15 == 1)
        num = p->printcount_sixdof;

    if(p->P15 == 2)
        num = p->count;

    if(num < 0)
        num = 0;

    Matrix3Xd c_;
    getTransPos(c_);
    const int np = int(c_.cols());

    // P 18: the line in the LAGOON store as well (lagoon_moorings); P 18 1: instead of the .vtk file
    std::vector<double> T(np);  // the inner force at each node, as the force file has it at the end
    lagoon_line_points k;
    for(int n = 0; n < np; ++n)
    {
        T[n] = getTensLoc(n);
        k.xyz.insert(k.xyz.end(), {float(c_(0, n)), float(c_(1, n)), float(c_(2, n))});
        k.tension.push_back(float(T[n]));
    }
    for(int n = 0; n < np - 1; ++n)
        k.bars.insert(k.bars.end(), {n, n + 1});
    const bool stored = lagoon_moorings::output(p, line, num, std::move(k));

    if(stored && p->P18 == 1)
        return;

    char name[1000];
    snprintf(name, sizeof(name), "%s_Mooring/REEF3D-Mooring-%08i-%06i.vtk", sixdof_output_dir(p), line, num);

    output_folder_of(name);  // the folder with the first file
    ofstream result;
    output_folder_of(name);
    result.open(name, ios::binary);

    result << "# vtk DataFile Version 2.0" << endl;
    result << "Mooring line " << line << endl;
    result << "ASCII \nDATASET POLYDATA" << endl;
    result << "POINTS " << np << " float" << endl;

    for(int n = 0; n < np; ++n)
        result << c_(0, n) << " " << c_(1, n) << " " << c_(2, n) << endl;

    result << "\nLINES " << np - 1 << " " << (np - 1) * 3 << endl;

    for(int n = 0; n < np - 1; ++n)
        result << "2 " << n << " " << n + 1 << endl;

    result << "\nPOINT_DATA " << np << endl;
    result << "SCALARS Tension float 1 \nLOOKUP_TABLE default" << endl;

    for(int n = 0; n < np; ++n)
        result << T[n] << endl;

    result.close();
    char sname[32];
    snprintf(sname, sizeof(sname), "mooring%i", line);
    if(p->plog)
        p->plog->written(p, num, sname, "mooring", name, 0);
}
