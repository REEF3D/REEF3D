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

#ifndef SFLOW_ETA_H_
#define SFLOW_ETA_H_

#include"sflow_fsf.h"
#include"increment.h"
#include"slice4.h" 
#include"sliceint4.h"

class patchBC_interface;
class sflow_breaking_kb;

using namespace std;

class sflow_eta final : public sflow_fsf, public increment
{
public:    

    void ckpt_fields(const std::function<void(const char*, char, double*)> &fd, const std::function<void(const char*, char, int*)> &fi) override
    {
        fd("eta_K",'S',K.V);
    }
	sflow_eta(lexer*, fdm2D*, ghostcell*,patchBC_interface*);
	virtual ~sflow_eta();
    
	void ini(lexer*, fdm2D*, ghostcell*, ioflow*) override final;
    void update(lexer*, fdm2D*, ghostcell*, ioflow*, slice&, slice&, slice&, double) override final;
	void depth_update(lexer*, fdm2D*, ghostcell*, slice&) override final;
	void wetdry(lexer*, fdm2D*, ghostcell*, slice&) override final;
    void wetdry_fluxes(lexer*, fdm2D*, ghostcell*, slice&) override final;
    void breaking(lexer*, fdm2D*, ghostcell*, slice&, slice&, double) override final;
    void breaking_persist(lexer*, fdm2D*, ghostcell*, slice&, slice&, double) override final;
    void breaking_zones(lexer*, ioflow*) override final;

private:
    void wetdrydeep(lexer*, fdm2D*, ghostcell*, slice&);
    void positivity_limit(lexer*, fdm2D*, ghostcell*, slice&);   // A 243 > 0, REEF3D::HYDRO: positivity of the stage
    void edge_limit(lexer*, fdm2D*, slice&);                     // the same next to finer patches (G 7 0)
    
	int gcval_eta;
	double starttime;
    double wd_criterion;
    const double eps;
    
    patchBC_interface *pBC;
    sflow_breaking_kb *pkb = nullptr;   // A 246 4
	slice4 K;
    sliceint4 brkn;                     // A 248 1: the breaking cells before the stage
    int *temp;
    bool eta_mean = false;              // wetdry: eta is WL - depth in every cell (fdm2D::shore), not that of the eta system (A 210 11/12/13)
    std::vector<double> edgeFEx, edgeFEy;                // edge_limit: the fluxes of the faces next to finer patches
    std::vector<std::pair<int,double>> edgeout;          // and the outflow of the cells through them
};

#endif
