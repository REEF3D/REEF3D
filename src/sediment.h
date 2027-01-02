/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

#ifndef SEDIMENT_H_
#define SEDIMENT_H_

class lexer;
class fdm;
class fdm2D;
class fdm_nhf;
class convection;
class ghostcell;
class ioflow;
class reinitopo;
class suspended;
class topo;
class reinitopo;
class field;
class slice;
class solver;
class sediment_fdm;
class reefckpt;

#include<fstream>
#include<sstream>
#include<vector>

using namespace std;



class sediment
{
public:
    virtual ~sediment() = default;

    // checkpoints (P 48, I 45): the scalars of the sediment objects (the same on all ranks, ckpt_state) and of
    // the rank (ckpt_rank_state: on the same decomposition, or redistributed by the model, CPM), the slices of
    // the rank NHFLOW does not have in its lists (ckpt_wln); the fields and slices are those of the grid's
    // registry (ckpt_registry.h)
    virtual void ckpt_state(lexer*, std::vector<double>&) {}
    virtual bool ckpt_restore(lexer*, ghostcell*, const std::vector<double>&) {return true;}
    virtual void ckpt_rank_state(lexer*, std::vector<double>&) {}
    virtual bool ckpt_rank_restore(lexer*, ghostcell*, const std::vector<std::vector<double>>&, bool) {return true;}
    virtual double* ckpt_wln() {return nullptr;}
    // NHFLOW: the state the beach keeps over the steps, made at its first use and so not in the registry of a run
    // that restarts (sediment_f::ckpt_beach); written (write true) or taken back
    virtual bool ckpt_beach(lexer*, reefckpt&, bool write) {return true;}
    // the load map for the weighted partition at a rebalance (G 46; CPM: its parcels per cell), collective
    virtual void loadmap(lexer*, fdm*, ghostcell*) {}


	virtual void start_cfd(lexer*, fdm*, ghostcell*, ioflow*, reinitopo*, solver*)=0;
    virtual void ini_cfd(lexer*,fdm*,ghostcell*)=0;
    virtual void start_susp(lexer*, fdm*, ghostcell*, ioflow*, solver*)=0;
    virtual void update_cfd(lexer*,fdm*,ghostcell*,ioflow*,reinitopo*)=0;
    
    
    virtual void start_nhflow(lexer*, fdm_nhf*, ghostcell*, ioflow*)=0;
    virtual void ini_nhflow(lexer*,fdm_nhf*,ghostcell*)=0;
    virtual void start_susp_nhflow(lexer*, fdm_nhf*, ghostcell*, ioflow*, solver*)=0;
    virtual void update_nhflow(lexer*,fdm_nhf*,ghostcell*,ioflow*)=0;
    virtual void RK2_step1_nhflow(lexer*,fdm_nhf*,ghostcell*,ioflow*)=0;
    virtual void RK2_step2_nhflow(lexer*,fdm_nhf*,ghostcell*,ioflow*)=0;
    
    virtual void start_sflow(lexer*, fdm2D*, ghostcell*, ioflow*, slice&, slice&)=0;
    virtual void ini_sflow(lexer*, fdm2D*, ghostcell*)=0;
    // start_sflow does something at the end of this step (SFLOW on a device, N 60: the host then takes the fields)
    virtual bool due_sflow(lexer*) {return false;}
    virtual void update_sflow(lexer*,fdm2D*,ghostcell*,ioflow*)=0;
    
    
    
    //
    virtual void relax(lexer*,ghostcell*){};
	virtual double bedshear_point(lexer*,ghostcell*){return 0.0;};
	virtual double bedshear_point_x(lexer*,ghostcell*){return 0.0;};
	virtual double bedshear_point_y(lexer*,ghostcell*){return 0.0;};
    
    virtual double qbeval(int,int){return 0.0;};
    virtual void qbeget(int,int,double){};
    
    virtual double bedzhval(int,int){return 0.0;};

    virtual void write_state_particles(lexer *, ofstream&){};
    virtual void read_state_particles(lexer *, ifstream&){};
    
    virtual void ctimesave(lexer*, fdm*){};
    
    virtual void print_probes(lexer*, ghostcell*,sediment_fdm*, ioflow*)=0;
    virtual void print_particles(lexer*,sediment_fdm*)=0;
    
    virtual void print_2D_bedload(lexer*, ghostcell*,std::ostream&){};
    virtual void print_3D_bedload(lexer*, ghostcell*,std::vector<char>&, size_t&){};
	virtual void name_ParaView_parallel_bedload(lexer*,ofstream&){};
    virtual void name_ParaView_bedload(lexer*, ostream&, int*, int &){};
    virtual void offset_ParaView_2D_bedload(lexer*, int*, int &){};
    virtual void offset_ParaView_bedload(lexer*, int*, int &){};
    
	virtual void print_2D_bedshear(lexer*, ghostcell*,std::ostream&){};
    virtual void print_3D_bedshear(lexer*, ghostcell*,std::vector<char>&, size_t&){};
	virtual void name_ParaView_parallel_bedshear(lexer*,ofstream&){};
    virtual void name_ParaView_bedshear(lexer*, ostream&, int*, int &){};
    virtual void offset_ParaView_2D_bedshear(lexer*, int*, int &){};
    virtual void offset_ParaView_bedshear(lexer*, int*, int &){};
    
    virtual void print_2D_parameter1(lexer*, ghostcell*,std::ostream&){};
    virtual void print_3D_parameter1(lexer*, ghostcell*,std::vector<char>&, size_t&){};
	virtual void name_ParaView_parallel_parameter1(lexer*,ofstream&){};
    virtual void name_ParaView_parameter1(lexer*, ostream&, int*, int &){};
    virtual void offset_ParaView_2D_parameter1(lexer*, int*, int &){};
    virtual void offset_ParaView_parameter1(lexer*, int*, int &){};
    
    virtual void print_2D_parameter2(lexer*, ghostcell*,std::ostream&){};
    virtual void print_3D_parameter2(lexer*, ghostcell*,std::vector<char>&, size_t&){};
	virtual void name_ParaView_parallel_parameter2(lexer*,ofstream&){};
    virtual void name_ParaView_parameter2(lexer*, ostream&, int*, int &){};
    virtual void offset_ParaView_2D_parameter2(lexer*, int*, int &){};
    virtual void offset_ParaView_parameter2(lexer*, int*, int &){};
    
    virtual void print_3D_CPM(lexer*, ghostcell*,  std::vector<char>&, size_t&) {};
    
    // momentum source of the particles on the fluid (two-way coupling)
    virtual void forcing_cfd(lexer*, fdm*, ghostcell*, double, field&, field&, field&) {};
    
    // particle state for the hotstart
    virtual void state_write(lexer*, int) {};
    virtual void state_read(lexer*, ghostcell*, int) {};
    virtual void name_ParaView_parallel_CPM(lexer*, ofstream&) {};
    virtual void name_ParaView_CPM(lexer*, ostream&, int*, int &) {};
    virtual void offset_ParaView_CPM(lexer*, int*, int &) {};

};

#endif
