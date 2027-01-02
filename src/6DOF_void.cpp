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
--------------------------------------------------------------------*/

#include"6DOF_void.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"6DOF_output.h"
#include"net_interface.h"
#include"coral/reef3d/coral_membranes.h"
#include"coral/reef3d/coral_sixdof_mooring.h"
#include"fish_forcing.h"
#include<sys/stat.h>

    
sixdof_void::sixdof_void(lexer *p, ghostcell *pgc)
{
    
    pnetinter = new net_interface(p,pgc);
    
    pfish = (p->X340>0) ? new fish_forcing(p,pgc) : nullptr;
    
    printtime = 0.0;
    printtime_wT.assign(p->P35_ts,p->P35_ts+p->P35);
    printtime_wF.assign(p->P185_ts,p->P185_ts+p->P185);
    
    alpha[0] = 8.0/15.0;
    alpha[1] = 2.0/15.0;
    alpha[2] = 2.0/6.0;
    
    gamma[0] = 8.0/15.0;
    gamma[1] = 5.0/12.0;
    gamma[2] = 3.0/4.0;
    
    zeta[0] = 0.0;
    zeta[1] = -17.0/60.0;
    zeta[2] = -5.0/12.0;
    
    if(((p->N40==3 || p->N40==13 || p->N40==23 || p->N40==33) && p->A10==6) || (p->A510==3 && p->A10==5) || (p->A210==3 && p->A10==2)) 
    {
    alpha[0] = 1.0;
    alpha[1] = 0.25;
    alpha[2] = 2.0/3.0;
    
    gamma[0] = 0.0;
    gamma[1] = 0.0;
    gamma[2] = 0.0;
    
    zeta[0] = 0.0;
    zeta[1] = 0.0;
    zeta[2] = 0.0;
    }
    
    if(((p->N40==2 || p->N40==12 || p->N40==22) && p->A10==6) || (p->A510==2 && p->A10==5) || (p->A210==2 && p->A10==2)) 
    {
    alpha[0] = 1.0;
    alpha[1] = 0.5;
    
    gamma[0] = 0.0;
    gamma[1] = 0.0;
    gamma[2] = 0.0;
    
    zeta[0] = 0.0;
    zeta[1] = 0.0;
    zeta[2] = 0.0;
    }
    
    // CFD N 40 6 (one step, two projections): stage 0 the half step, stage 1 the full step
    if(p->N40==6 && p->A10==6)
    {
    alpha[0] = 0.5;
    alpha[1] = 1.0;
    alpha[2] = 1.0;
    
    gamma[0] = 0.0;
    gamma[1] = 0.0;
    gamma[2] = 0.0;
    
    zeta[0] = 0.0;
    zeta[1] = 0.0;
    zeta[2] = 0.0;
    }
    
    // CFD N 40 5 (one step, one projection): one stage over the step
    if(p->N40==5 && p->A10==6)
    {
    alpha[0] = 1.0;
    alpha[1] = 1.0;
    alpha[2] = 1.0;
    
    gamma[0] = 0.0;
    gamma[1] = 0.0;
    gamma[2] = 0.0;
    
    zeta[0] = 0.0;
    zeta[1] = 0.0;
    zeta[2] = 0.0;
    }
}

sixdof_void::~sixdof_void()
{
}

void sixdof_void::ini(lexer *p, ghostcell *pgc)
{
}

void sixdof_void::start_cfd(lexer* p, fdm* a, ghostcell* pgc, int iter, field &uvel, field &vvel, field &wvel, field &fx, field &fy, field &fz, bool finalize)
{
    // Mooring
    if(p->X310>0)
    for (int i=0; i<p->mooring_count; i++)
    pmooring[i]->start(p, pgc);
    
    // Net
    print_nets(p,true);

    if(p->X320>0)
    pnetinter->netForces_cfd(p,a,pgc,1.0,quatRotMat,Xne,Yne,Zne,Kne,Mne,Nne,finalize);
    
    // the forces of a school of fish on the water (X 340)
    if(pfish!=nullptr)
    pfish->update(p);

    if(finalize==true)
    print_nets(p,false);
}


void sixdof_void::start_nhflow(lexer* p, fdm_nhf* d, ghostcell* pgc, int iter, 
                                        double *U, double *V, double *W, double *FX, double *FY, double *FZ, slice &WL, slice &fe, bool finalize)
{
    // Mooring
    if(p->X310>0)
    for (int i=0; i<p->mooring_count; i++)
    pmooring[i]->start(p, pgc);
    
    // Net (fixed nets, no floating body)
    print_nets(p,true);

    if(p->X320>0)
    pnetinter->netForces_nhflow(p,d,pgc,1.0,quatRotMat,Xne,Yne,Zne,Kne,Mne,Nne,finalize);
    
    // the forces of a school of fish on the water (X 340)
    if(pfish!=nullptr)
    pfish->update(p);
    
    if(finalize==true)
    print_nets(p,false);
}

void sixdof_void::membrane_forcing_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, 
                                          double *UH, double *VH, double *WH, slice &WL)
{
    pmembranes->forcing(p,d,pgc,alpha,UH,VH,WH,WL);
}

void sixdof_void::membrane_reaction_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, slice &WL, bool finalize)
{
    pmembranes->reaction(p,d,pgc,alpha,WL,finalize);
}

void sixdof_void::start_sflow(lexer *p, fdm2D *b, ghostcell *pgc, int iter, slice &fsglobal, slice &P, slice &Q, slice &w, slice &fx, slice &fy, slice &fz, bool finalize)
{
    
}

void sixdof_void::isource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_void::jsource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_void::ksource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_void::isource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
}

void sixdof_void::jsource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
}

void sixdof_void::ksource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
}

void sixdof_void::isource2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
}

void sixdof_void::jsource2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
}

bool sixdof_void::membrane_iterated()
{
    return pmembranes->iterated();
}

void sixdof_void::membrane_reforce_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, double *UH, double *VH, double *WH, slice &WL)
{
    pmembranes->reforce(p,d,pgc,alpha,UH,VH,WH,WL);
}

bool sixdof_void::membrane_couple_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, double alpha, slice &WL, int it)
{
    return pmembranes->couple(p,d,pgc,iter,alpha,WL,it);
}

// the nets with the outputs of the water, and at the start of the run (not on a restart, I 45: printed already): NHFLOW
// with the surface (P 181, P 182, P 185) if only that is printed
void sixdof_void::print_nets(lexer *p, bool start)
{
    if(p->X320==0 || (start && print_started))
    return;

    if(start)
    {
        print_started = true;

        if(p->I45==1)
        return;
    }

    const bool surface = p->A10==5 && p->P180==1 && p->P20<=0 && p->P30<0.0 && p->P35==0;
    const double t = start ? p->simtime : p->simtime + p->dt;
    const int due = sixdof_outputs_due(p,surface,start,t,printtime,printtime_wT.data(),printtime_wF.data());

    for(int m=0; m<due; ++m)
    {
        pnetinter->output(p,p->P15==2 ? (start ? 0 : p->count) : p->printcount_sixdof,t);
        ++p->printcount_sixdof;
    }
}

// checkpoints (P 48, I 45): without a floating body (X 10 0) the fixed nets (X 320) and mooring lines
// (X 310) of sixdof_void; their state is the same on all ranks
void sixdof_void::ckpt_state(lexer *p, std::vector<double> &v)
{
    v.push_back(2.0);   // version
    v.push_back(printtime);
    for(const vector<double> *w : {&printtime_wT,&printtime_wF})
    {
    v.push_back(double(w->size()));
    v.insert(v.end(),w->begin(),w->end());
    }
    auto part = [&](const std::vector<double> &s)
    {
        v.push_back(double(s.size()));
        v.insert(v.end(),s.begin(),s.end());
    };
    v.push_back(double(pmooring.size()));
    for(coral_sixdof_mooring *m : pmooring)
    {
        std::vector<double> s;
        m->ckpt_state(s);
        part(s);
    }
    std::vector<double> s;
    pnetinter->ckpt_state(s);
    part(s);
}

bool sixdof_void::ckpt_restore(lexer *p, ghostcell *pgc, const std::vector<double> &v)
{
    size_t k = 0;
    auto get = [&](double &x){ if(k>=v.size()) return false; x = v[k++]; return true; };
    auto part = [&](std::vector<double> &s)
    {
        double n=0.0;
        if(!get(n) || k+size_t(n)>v.size())
        return false;
        s.assign(v.begin()+k,v.begin()+k+size_t(n));
        k += size_t(n);
        return true;
    };
    double version=0.0, nm=0.0;
    if(!get(version) || int(version)<1 || int(version)>2 || !get(printtime))
    return false;
    if(int(version)==2)
    for(vector<double> *w : {&printtime_wT,&printtime_wF})
    {
        // windows changed for the restart: from their start
        std::vector<double> s;
        if(!part(s))
        return false;
        if(s.size()==w->size())
        *w = s;
    }
    if(!get(nm) || size_t(nm)!=pmooring.size())
    return false;
    for(coral_sixdof_mooring *m : pmooring)
    {
        std::vector<double> s;
        if(!part(s))
        return false;
        size_t j=0;
        if(!m->ckpt_restore(s,j))
        return false;
    }
    std::vector<double> s;
    if(!part(s) || !pnetinter->ckpt_restore(s))
    return false;
    return k==v.size();
}

// the membranes X 330
void sixdof_void::membrane_ckpt_state(std::vector<double> &v)
{
    pmembranes->ckpt_state(v);
}

bool sixdof_void::membrane_ckpt_restore(lexer *p, const std::vector<double> &v)
{
    return pmembranes->ckpt_restore(p,v);
}

void sixdof_void::membrane_ckpt_fields(lexer *p, const std::function<void(const char*,char,double*)> &field, bool restore)
{
    pmembranes->ckpt_fields(p,field,restore);
}
