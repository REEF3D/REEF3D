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

#ifndef MOORING_DYN_H_
#define MOORING_DYN_H_

#include "beam.h"
#include "field1.h"
#include "field2.h"
#include "field3.h"
#include "field4.h"
#include "field5.h"
#include "fieldint5.h"
#include "mooring.h"
#include "mooring_Catenary.h"
#include "vec.h"
#include <Eigen/Dense>
#include <fstream>
#include <iostream>
#include <vector>

using namespace std;

class mooring_dynamic final : public mooring, public beam
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW;

    mooring_dynamic(int);
    virtual ~mooring_dynamic();

    void start(lexer *, ghostcell *) override final;
    void initialize(lexer *, ghostcell *) override final;
    void mooringForces(double &, double &, double &) override final;
    // checkpoints (P 48, I 45): the beam, the line at the last step, the mooring time, broken
    void ckpt_state(std::vector<double> &) const override;
    void ckpt_restore(const std::vector<double> &, size_t &) override;

    void setConstantLoads(Matrix3Xd &, Matrix4Xd &, const Matrix3Xd &, const Matrix3Xd &, const Matrix4Xd &, const Matrix4Xd &) override final;
    void setFieldBC(Matrix3Xd &, Matrix3Xd &, Matrix4Xd &, Matrix4Xd &, Matrix4Xd &, Matrix3Xd &, Matrix4Xd &, Matrix3Xd &, double, int) override final;

private:
    // Initialisation
    void ini_parallel(lexer *, ghostcell *);

    // Runtime
    void updateFields(lexer *, ghostcell *);
    void updateFluidVel(lexer *, ghostcell *, int);
    void saveMooringPoint(lexer *);
    // at the beam's output times: the line as the other mooring lines have it,
    // REEF3D_<SOLVER>_6DOF_Mooring/REEF3D-Mooring-<line>-<output>.vtk with its
    // Tension, and in the LAGOON store (P 18, lagoon_moorings)
    void print_line(lexer *);

    // ------

    // Parallelisation
    int line;
    double *xstart, *xend, *ystart, *yend, *zstart, *zend;

    // Material
    double gamma, A, E, G, L, rho_c, d_c;

    // Environment
    double rho_w, grav, z_bed;

    // Mesh
    int Ne;

    // Fields
    Matrix3Xd c_moor, c_moor_n, cdot_moor, cdot_moor_n, cdotdot_moor;
    vector<vector<double>> fluid_vel, fluid_vel_n, fluid_acc;

    // Forces
    double Xme_, Yme_, Zme_;

    // Time control
    double phi_mooring, t_mooring_n, t_mooring;

    // Boundary conditions
    Eigen::Vector3d fixPoint, a_O;

    // Print
    ofstream eTout;

    // Breaking
    bool broken;
    double breakTension, breakTime;
};

#endif
