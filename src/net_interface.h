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

#ifndef SIXDOF_CFD_H_
#define SIXDOF_CFD_H_
#include <Eigen/Dense>
#include"6DOF.h"
#include"6DOF_obj.h"
#include<vector>
#include<memory>

class coral_sixdof_net;
class coral_fluid_sampler;
class slice;
class ddweno_f_nug;

using namespace std;

class net_interface : public increment
{
public:
	net_interface(lexer*, ghostcell*);
	virtual ~net_interface();

    // the nets of ctrl.txt (X 320), on the net element of REEF3D::CORAL (coral/reef3d/coral_sixdof_net): moved in the last
    // stage; force on the body and moment about its centre of gravity per net. Their force on the water: momentum_sink
    void netForces_cfd(lexer*, fdm*, ghostcell*, double, Eigen::Matrix3d, vector<double>&, vector<double>&, 
                        vector<double>&, vector<double>&, vector<double>&, vector<double>&, bool);
                        
    void netForces_nhflow(lexer*, fdm_nhf*, ghostcell*, double, Eigen::Matrix3d, vector<double>&, vector<double>&, 
                        vector<double>&, vector<double>&, vector<double>&, vector<double>&, bool);
    
    // nets and body solved together (sixdof_obj_nhflow::net_onestep), as coral_sixdof_net::begin, trial, finish: trial gives
    // the force and the moment about c of all nets
    void joint_begin(lexer*, ghostcell*, const Eigen::Vector3d &c, const Eigen::Matrix3d &R);
    Eigen::Matrix<double,6,1> joint_trial(lexer*, const Eigen::Vector3d &c, const Eigen::Matrix3d &R);
    void joint_finish(lexer*, vector<double>&, vector<double>&, vector<double>&, vector<double>&, vector<double>&, vector<double>&);
    
    void initialize_cfd(lexer*, fdm*, ghostcell*);
    void initialize_nhflow(lexer*, fdm_nhf*, ghostcell*);
    
    typedef vector<Eigen::Vector3d> EigenMat;

    void output(lexer*, int num, double t);   // the .vtk files, the LAGOON store

    // checkpoints (P 48, I 45): the nets (X 320), each with its length; false: the nets do not fit
    void ckpt_state(std::vector<double>&) const;
    bool ckpt_restore(const std::vector<double>&);

private:
    void loads(vector<double>&, vector<double>&, vector<double>&, vector<double>&, vector<double>&, vector<double>&) const;
    void net_step(lexer*, ghostcell*, const Eigen::Matrix3d&, vector<double>&, vector<double>&, vector<double>&, vector<double>&,
                  vector<double>&, vector<double>&, bool);

    std::vector<std::unique_ptr<coral_sixdof_net>> pnet;
    std::unique_ptr<coral_fluid_sampler> psampler;
};

#endif
