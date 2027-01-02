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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"fnpf_6DOF.h"
#include"fnpf_laplace_body_bc.h"
#include"fnpf_sigma_col.h"
#include"6DOF_external.h"
#include"6DOF_obj_fnpf.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"solver.h"
#include"fnpf_laplace.h"
#include"fnpf_laplace_cds2.h"
#include"fnpf_fsf.h"
#include"fnpf_bed_update.h"
#include"fnpf_fsf_update.h"
#include"fnpf_amr.h"
#include"coral/reef3d/coral_fluid_sampler.h"
#include"fnpf_prof.h"
#include"reefamr.h"
#include"solver_print.h"
#include"host_threads.h"
#include<functional>
#include<mpi.h>

// Laplace solver seen by the time stepping when bodies are present: body geometry on the
// new sigma grid before the phi solve, body-band extrapolation after it.
class fnpf_laplace_6DOF : public fnpf_laplace
{
public:
    fnpf_laplace_6DOF(fnpf_6DOF *fb, fnpf_laplace *plap) : fb(fb), plap(plap) {}
    
    void start(lexer *p, fdm_fnpf *c, ghostcell *pgc, solver *psolv, fnpf_fsf *pf, double *f, slice &Fifsf) override
    {
        fb->pre_solve(p,c,pgc);
        
        plap->start(p,c,pgc,psolv,pf,f,Fifsf);
        
        fb->post_solve(p,c,pgc,f);
    }
    
private:
    fnpf_6DOF *fb;
    fnpf_laplace *plap;
};

// X 30: the psi solves of the loads (the hull pressure from psi_0, the added mass from the unit modes)
// to X 30 x N 44 instead of the tolerance of the phi solves; the solvers (REEFMG, the composite solve
// of fnpf_amr) read N 44 at every solve, so it is set for the solve and restored after it (the
// stagnation stop of the composite solve scales with it)
fnpf_psi_tol::fnpf_psi_tol(lexer *p) : p(p), n44(p->N44), stage(fnpf_laplace_cds2::stage_tol)
{
    fnpf_laplace_cds2::stage_tol = false;
    p->N44 = n44*p->X30;
}

fnpf_psi_tol::~fnpf_psi_tol()
{
    fnpf_laplace_cds2::stage_tol = stage;
    p->N44 = n44;
}

// X 35: the initial guess of a psi solve.  A psi solve started from the last solution of its kind
// (psi_0 of the previous stage, a unit mode of the previous added mass).  With X 35 1 it starts
// from the linear extrapolation in time of the last two solutions of the same kind: psi_0 of the
// same stage of the previous two steps (the stages of the SSP schemes are not equally spaced in
// time, the same stage of consecutive steps is), the unit mode of the previous two added masses,
// with subcycling psi_0 of the same stage of the previous two finest steps.  The lagged sigma
// cross-derivatives of the right-hand side (fnpf_laplace_cds2) take the guess as well, so the
// results change within the solver tolerance (as a tighter N 44 would).  The extrapolation
// factor is limited to 2 (a time step that grows).  The Dirichlet rows, the bed ghost nodes and
// the body band are set after the guess by the caller.
double fnpf_6DOF::psi_time(lexer *p, int slot) const
{
    // the time the solution of the slot stands for: the stage time of psi_0 (RK3: 0, 1, 1/2;
    // RK4: 0, 1/2, 1/2, 1), the step start for the unit modes (4-9, and 14 on: those of the bodies
    // 1, 2, ..., psi_slot)
    const int s = (slot>=10 && slot<14) ? slot-10 : (slot<4 ? slot : -1);
    double c = 0.0;
    if(s>=0)
    {
        if(p->A310==3)
        c = (s==1) ? 1.0 : (s==2 ? 0.5 : 0.0);
        else
        if(p->A310==5)
        c = (s==1) ? 1.0 : 0.0;
        else
        c = (s==3) ? 1.0 : (s>=1 ? 0.5 : 0.0);
    }
    return p->simtime + c*p->dt;
}

void fnpf_6DOF::psi_guess(fnpf_6DOF_grid &G, int slot, double *f, double t)
{
    if(G.p->X35!=1 || slot>=(int)G.h1.size() || G.h1[slot]==nullptr)
    return;

    const double *p1 = G.h1[slot];
    const double *p2 = G.h2[slot];
    const int size = G.p->imax*G.p->jmax*(G.p->kmax+2);

    if(p2==nullptr || !(G.ht1[slot]>G.ht2[slot]))
    {
        for(int n=0; n<size; ++n)
        f[n] = p1[n];
        return;
    }

    const double a = MIN((t-G.ht1[slot])/(G.ht1[slot]-G.ht2[slot]), 2.0);

    for(int n=0; n<size; ++n)
    f[n] = p1[n] + a*(p1[n]-p2[n]);
}

void fnpf_6DOF::psi_record(fnpf_6DOF_grid &G, int slot, const double *f, double t)
{
    if(G.p->X35!=1)
    return;

    if(slot>=(int)G.h1.size())
    {
        G.h1.resize(slot+1,nullptr);
        G.h2.resize(slot+1,nullptr);
        G.ht1.resize(slot+1,0.0);
        G.ht2.resize(slot+1,0.0);
    }

    const int size = G.p->imax*G.p->jmax*(G.p->kmax+2);

    // the older one takes the new solution (no copy of the newer one)
    double *q = G.h2[slot];
    if(q==nullptr)
    q = new double[size];

    for(int n=0; n<size; ++n)
    q[n] = f[n];

    G.h2[slot] = G.h1[slot];
    G.ht2[slot] = G.ht1[slot];
    G.h1[slot] = q;
    G.ht1[slot] = t;
}

fnpf_6DOF::fnpf_6DOF(lexer *p, fdm_fnpf *c, ghostcell *pgc) : initialized(false), foot(p), psiD(p), zeroslice(p),
                                                               eta_ext(p), fi_ext(p), amr(nullptr), amr_layout(-1)
{
    if(p->mpirank==0)
    cout<<"6DOF FNPF startup ..."<<endl;
    
    // X 20 bodies (geometry: floating.stl, floating-1.stl, ...), coupled through the added mass
    nbody = MAX(1, p->X20);
    
    for(int nb=0; nb<nbody; ++nb)
    fb_obj.push_back(new sixdof_obj_fnpf(p,pgc,nb));
    
    Across.assign(nbody*nbody, Eigen::Matrix<double,6,6>::Zero());

    // hull pressure with the body-following time derivative of phi (exact rigid-body Neumann
    // data, no m-terms neglected): needs the velocity field of the one body on the free surface;
    // with several bodies psi_0 = phi_t with the m-terms neglected
    sixdof_obj_fnpf::chi_on = (nbody==1);
    
    if(p->mpirank==0 && nbody>1)
    cout<<"6DOF FNPF: "<<nbody<<" bodies, coupled added mass, psi_0 = phi_t (m-terms neglected)"<<endl;

    if(p->mpirank==0 && p->X36>=1)
    {
        if(p->G1>0 && p->G12>0 && p->G7!=1)
        {
        cout<<"6DOF FNPF: the unit modes of the added mass of every body on the patches of its zone only (X 36; G 12 "
            <<p->G12_r<<": psi 0 at their edge, the cross added mass from the bodies inside them)";
        if(p->X36==1)
        cout<<", calibrated on all grids at the first added mass and after a new layout of the patches"
            <<(p->X37>0 ? " and every X 37 added masses" : "");
        cout<<endl;
        }
        else
        cout<<"6DOF FNPF: X 36 needs the mesh refinement with the zones around the bodies (G 1, G 12) and no subcycling (G 7 1): "
              "the unit modes are solved on all grids"<<endl;
    }

    if(p->mpirank==0 && p->X47>0.0)
    cout<<"6DOF FNPF: sawtooth filter of eta and Fifsf in "<<MIN(MAX(p->X47_n,1),3)<<" column"<<(MIN(MAX(p->X47_n,1),3)>1?"s":"")
        <<" around the footprint, weight "<<MIN(p->X47,1.0)<<" (X 47)"<<endl;

    if(p->mpirank==0 && p->X28>1)
    {
    cout<<"6DOF FNPF: the added mass every "<<p->X28<<" time steps (X 28)";
    if(p->X29_d>0.0 || p->X29_a>0.0)
    cout<<", earlier after a motion by more than "<<p->X29_d<<" m or "<<p->X29_a<<" deg (X 29)";
    cout<<endl;
    }

    if(p->mpirank==0 && p->X30!=1.0)
    cout<<"6DOF FNPF: the psi solves of the loads to "<<p->X30<<" x N 44 = "<<p->X30*p->N44<<" (X 30)"<<endl;

    if(p->mpirank==0 && p->X35==1)
    cout<<"6DOF FNPF: the psi solves start from the extrapolation of the last two of their kind (X 35)"<<endl;

    gcval = (p->j_dir==0) ? 150 : 250;
    
    const int size = p->imax*p->jmax*(p->kmax+2);
    
    p->Darray(psi0,size);
    p->Darray(zero,size);
    
    for(int m=0; m<6; ++m)
    {
    psi[m] = nullptr;
    
    // 2D: sway, roll and yaw do not exist
    if(p->j_dir==0 && (m==1 || m==3 || m==5))
    continue;
    
    p->Darray(psi[m],size);
    }
    
    mark = new int[size]();
    
    pbed = new fnpf_bed_update(p);
    pvel = new fnpf_fsf_update(p,c,pgc);
    plap = nullptr;
    
    // level 0
    g0.p = p;
    g0.c = c;
    g0.id = -1;
    g0.l0 = true;
    g0.psi0 = psi0;
    for(int m=0; m<6; ++m)
    g0.psi[m] = psi[m];
    g0.zero = zero;
    g0.mark = mark;
    g0.foot = &foot;
    g0.psiD = &psiD;
    g0.zeroslice = &zeroslice;
    g0.eta_ext = &eta_ext;
    g0.fi_ext = &fi_ext;
    g0.pbed = pbed;
    g0.pvel = pvel;
    
    // several bodies: the unit modes of the bodies 1, 2, ... on level 0 (the free DOFs; X 36 with mesh
    // refinement: the unit modes live on the patches of the body's window, level 0 only for a body
    // without one, allocated then by mode_array)
    if(nbody>1 && !(p->X36>=1 && p->G1>0 && p->G12>0 && p->G7!=1))
    {
        g0.psib.assign(6*(nbody-1),nullptr);
        
        for(int nb=1; nb<nbody; ++nb)
        for(int m=0; m<6; ++m)
        if(psi[m]!=nullptr && !fb_obj[nb]->dof_fixed_fnpf(p,m))
        p->Darray(g0.psib[6*(nb-1)+m],size);
    }
}

double* fnpf_6DOF::mode_array(fnpf_6DOF_grid &G, int nb, int m)
{
    if(nb==0 || G.psi[m]==nullptr)
    return G.psi[m];
    
    const int e = 6*(nb-1)+m;
    
    if((int)G.psib.size()<=e)
    G.psib.resize(6*(nbody-1),nullptr);
    
    if(G.psib[e]==nullptr)
    G.p->Darray(G.psib[e],G.p->imax*G.p->jmax*(G.p->kmax+2));
    
    return G.psib[e];
}

// The rotation modes depend on the centre of gravity c: their Neumann data are n.(e_j x (x - c)), so
// with c' = c + d the solution for the same hull is psi_j - sum_k (e_j x d)_k psi_k (k: the translation
// modes, Neumann data n_k).  The last solution of mode j (at the c of the last refresh) is corrected
// with the translation modes of this refresh before the solve, so that its start residual no longer
// carries the motion of the centre of gravity since then.  Needs
// the translations k with (e_j x d)_k != 0 to be solved; otherwise the last solution is kept as it is.
void fnpf_6DOF::mode_shift(fnpf_6DOF_grid &G, int nb, int m, double *const *tr, const Eigen::Vector3d &d)
{
    if(m<3 || d.squaredNorm()==0.0)
    return;
    
    Eigen::Vector3d e = Eigen::Vector3d::Zero();
    e(m-3) = 1.0;
    const Eigen::Vector3d a = e.cross(d);
    
    for(int k=0; k<3; ++k)
    if(a(k)!=0.0 && tr[k]==nullptr)
    return;
    
    double *f = mode_array(G,nb,m);
    const int size = G.p->imax*G.p->jmax*(G.p->kmax+2);
    
    for(int k=0; k<3; ++k)
    if(a(k)!=0.0)
    {
        const double *t = tr[k];
        const double ak = a(k);
        
        for(int n=0; n<size; ++n)
        f[n] -= ak*t[n];
    }
}

fnpf_laplace* fnpf_6DOF::laplace(fnpf_laplace *pl)
{
    // keep the plain solver for the psi solves, hand the decorated one to the RK scheme
    plap = pl;
    
    return new fnpf_laplace_6DOF(this,pl);
}

void fnpf_6DOF::initialize(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(!initialized)
    ini(p,c,pgc);
}

void fnpf_6DOF::stage(lexer *p, fdm_fnpf *c, ghostcell *pgc, solver *psolv, fnpf_fsf *pf, slice &Keta, slice &Kfi, int iter)
{
    stage_now = iter;
    
    // loads from the current state (Fi, eta, sigma grid of the previous stage) and its
    // tendencies, then the body RK stage; the geometry follows with the next phi solve
    if(!initialized)
    ini(p,c,pgc);
    
    // external dynamics: connect once at the first step (the external solver is set up after the
    // fluid initialisation)
    if(!ext_checked)
    ext_connect(p,pgc);
    
    {
    fnpf_prof::part pt_(fnpf_prof::bd_velocity);
    pvel->velcalc_sig(p,c,pgc,c->Fi);
    pgc->gcparax7(p,c->U,7);
    pgc->gcparax7(p,c->V,7);
    pgc->gcparax7(p,c->W,7);
    body_velocities(g0,pgc);
    }
    
    // subcycling (G 7 1): level 0 steps first with a predicted copy of the body; the loads and
    // the added mass of all grids at the start of the step (all grids at the same time), the
    // finest level advances the body later (fnpf_6DOF_sub.cpp)
    if(amr_sub())
    {
        g0.pf = pf;
        
        if(iter==0)
        {
            amr_grids(p,pgc);
            
            {
            reefamr_comms_off guard(pgc);
            for(auto &G : gp)
            {
            G.pvel->velcalc_sig(G.p,G.c,pgc,G.c->Fi);
            body_velocities(G,pgc);
            }
            }
            
            forces_amr(p,c,pgc,psolv,pf,Keta,Kfi,iter);
        }
        
        // external dynamics: the copy on the poses the external solver predicts
        if(pext!=nullptr)
        ext_predict_copy(p,pgc,iter,p->simtime,p->dt);
        
        else
        for(int nb=0; nb<nbody; ++nb)
        fb_obj[nb]->amr_predict_fnpf(p,pgc,iter);
        
        return;
    }
    
    if(amr_on())
    {
        g0.pf = pf;
        
        // the patches may have changed at the end of the last step (zone following the body)
        amr_grids(p,pgc);
        
        reefamr_comms_off guard(pgc);
        for(auto &G : gp)
        {
        G.pvel->velcalc_sig(G.p,G.c,pgc,G.c->Fi);
        body_velocities(G,pgc);
        }
        
        forces_amr(p,c,pgc,psolv,pf,Keta,Kfi,iter);
    }
    else
    forces(p,c,pgc,psolv,pf,Keta,Kfi,iter);
    
    motion(p,c,pgc,iter);
    
    if(iter == last_stage(p))
    psi_report(p,pgc);
}

// the psi solves of the step (all stages, all grids): their number and Laplace iterations, and the
// time of the loads since the start (the maximum over the ranks: rank 0 often holds no patch), one line
void fnpf_6DOF::psi_report(lexer *p, ghostcell *pgc)
{
    if(p->count%p->P12==0)
    {
        double t[3] = {t_loads,t_psi,t_band};
        pgc->globalmax(t,3);

        if(p->mpirank==0 && psi_solves>0)
        cout<<"6DOF: "<<nbody<<" bod"<<(nbody>1 ? "ies" : "y")<<", "<<psi_solves<<" psi solves"
            <<(am_count==p->count ? " (with the added mass)" : "")
            <<", iterations "<<psi_iter<<" (max "<<psi_itmax<<"); loads "<<setprecision(4)<<t[0]
            <<" s in total (psi solves "<<t[1]<<" s, body band "<<t[2]<<" s)"<<endl;

        for(int nb=0; nb<nbody && p->X27>0; ++nb)
        {
            const double v = fb_obj[nb]->deck_volume();
            if(p->mpirank==0 && v>0.0)
            cout<<"6DOF: water on the deck of body "<<nb+1<<": "<<setprecision(4)<<v<<" m3"<<endl;
        }
    }

    psi_solves = 0;
    psi_iter = 0;
    psi_itmax = 0;
}

slice* fnpf_6DOF::footprint_mask()
{
    return (initialized && g0.foot!=nullptr) ? g0.foot : nullptr;
}

void fnpf_6DOF::pre_solve(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(initialized)
    geometry(g0,pgc);
}

void fnpf_6DOF::post_solve(lexer *p, fdm_fnpf *c, ghostcell *pgc, double *f)
{
    if(!initialized)
    return;
    
    pgc->start7V(p,f,c->bc,gcval);
    extrapolate(g0,pgc,f);
}

void fnpf_6DOF::surface(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &eta, slice &Fifsf, int gcval_eta, int gcval_fifsf)
{
    if(!initialized)
    return;
    
    if(deck_source(g0,eta,Fifsf,stage_now))
    {
    pgc->gcsl_start4(p,eta,gcval_eta);
    pgc->gcsl_start4(p,Fifsf,gcval_fifsf);
    }
    
    footprint(g0,pgc,eta,Fifsf,gcval_eta,gcval_fifsf);
}

// X 27: the water that ran onto the decks over the last step leaves the stage values of this one, with the weights of
// the Runge-Kutta scheme: the step takes all of it. Not with A 310 5 (theta)
bool fnpf_6DOF::deck_source(fnpf_6DOF_grid &G, slice &eta, slice &Fifsf, int s)
{
    if(G.p->X27<=0)
    return false;
    
    const double w = G.p->A310==3 ? (s==0 ? 1.0 : (s==1 ? 0.25 : 2.0/3.0)) : (G.p->A310==4 ? (s<2 ? 0.5 : 1.0) : 0.0);
    bool any = false;
    
    if(w>0.0)
    for(int nb=0; nb<nbody; ++nb)
    if(fb_obj[nb]->deck_exchange())
    {
    fb_obj[nb]->deck_source(G.p,G.c,eta,Fifsf,w*G.p->dt,G.l0);
    any = true;
    }
    
    return any;
}

void fnpf_6DOF::velocity(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(initialized)
    body_velocities(g0,pgc);
}

void fnpf_6DOF::body_velocities(fnpf_6DOF_grid &G, ghostcell *pgc)
{
    // Velocities at the body nodes, layer by layer from the fluid inwards: the average of the
    // fluid (or already filled) neighbours.  velcalc_sig differentiates the body-band values
    // of Fi there with 4th-order stencils that reach two nodes into the body, where the
    // extrapolation is only a continuation; at the free-surface node of a footprint column
    // W is Fz from the extended Fifsf over the body interior.  Both give large velocities
    // that alternate from column to column.  The hull loads sample U,V,W at
    // the hull with trilinear weights that include these nodes, and umax/wmax (time step,
    // N 61 stop, output) took them up.  The fluid velocity continued into the body keeps the
    // slip velocity at the hull and the normal velocity of the fluid next to it.
    // On a patch (mesh refinement) the fill is local to the patch.
    lexer *p = G.p;
    fdm_fnpf *c = G.c;
    int *mark = G.mark;
    double *U = c->U, *V = c->V, *W = c->W;
    const double *FBF = c->FBF;
    const int size = p->imax*p->jmax*(p->kmax+2);
    const int sI = p->jmax*p->kmaxF;
    const int sJ = p->kmaxF;
    
    // a restart: the body nodes come from the checkpoint, the columns are still those of the starting position
    if(!G.hullknown)
    {
    if(G.l0)
    pgc->gcparax7(p,c->FBF,7);
    
    hull_columns(G);
    }
    
    hull_velocities(G);
    
    if(G.l0)
    {
    pgc->gcparax7(p,c->U,7);
    pgc->gcparax7(p,c->V,7);
    pgc->gcparax7(p,c->W,7);
    }
    
    // the device's band, the windows of the CPU: the body nodes, the only ones whose mark is set and read, are in the columns of mask 0
    const signed char *bm = near(G);
    
    if(bm!=nullptr)
    {
        ILOOP
        JLOOP
        if(bm[IJ]==0)
        FKLOOP
        mark[FIJK]=0;
    }
    
    else
    for(int n=0; n<size; ++n)
    mark[n]=0;
    
    const int maxpass = 4*(p->gknox + p->gknoy + p->gknoz) + 2;
    
    // the open body nodes: all nodes at the first pass, then the list of those not filled yet (the
    // order within a pass does not matter: a node takes only the fluid and the nodes of earlier
    // passes, mark <= pass)
    vector<int> &todo = G.todo;
    todo.clear();
    
    for(int pass=0; pass<maxpass; ++pass)
    {
        int filled=0;
        
        auto node = [&]() -> bool
        {
            const int q = FIJK;
            
            int nbr[6] = {q-sI, q+sI, q-sJ, q+sJ, q-1, q+1};
            int nn = 6;
            
            if(p->j_dir==0)
            {
            nbr[2] = q-1;
            nbr[3] = q+1;
            nn = 4;
            }
            
            double su=0.0, sv=0.0, sw=0.0;
            int cnt=0;
            
            for(int m=0; m<nn; ++m)
            {
                const int r = nbr[m];
                
                if(p->flag7[r]>0 && (FBF[r]<0.5 || (mark[r]>0 && mark[r]<=pass)))
                {
                su += U[r];
                sv += V[r];
                sw += W[r];
                ++cnt;
                }
            }
            
            if(cnt>0)
            {
            U[q] = su/double(cnt);
            V[q] = sv/double(cnt);
            W[q] = sw/double(cnt);
            mark[q] = pass+1;
            ++filled;
            return true;
            }
            return false;
        };
        
        if(pass==0)
        {
            ILOOP
            JLOOP
            if(bm==nullptr || bm[IJ]==0)
            FKLOOP
            if(p->flag7[FIJK]>0 && FBF[FIJK]>0.5 && mark[FIJK]==0)
            if(!node())
            {
            todo.push_back(i);
            todo.push_back(j);
            todo.push_back(k);
            }
        }
        else
        {
            size_t w=0;
            for(size_t n=0; n<todo.size(); n+=3)
            {
                i = todo[n];
                j = todo[n+1];
                k = todo[n+2];
                
                if(!node())
                {
                todo[w]   = i;
                todo[w+1] = j;
                todo[w+2] = k;
                w += 3;
                }
            }
            todo.resize(w);
        }
        
        if(G.l0)
        {
        pgc->gcparax7(p,U,7);
        pgc->gcparax7(p,V,7);
        pgc->gcparax7(p,W,7);
        pgc->gcparax7int(p,mark,7);
        
        filled = pgc->globalisum(filled);
        }
        
        if(filled==0)
        break;
    }
}

// The columns near the hull (hull_velocities) and the node boxes of the bodies, from the body nodes
void fnpf_6DOF::hull_columns(fnpf_6DOF_grid &G)
{
    lexer *p = G.p;
    fdm_fnpf *c = G.c;
    
    G.hullknown = true;
    G.hullcol.clear();
    {
        const int nx = p->knox+4, ny = (p->j_dir==1) ? p->knoy+4 : 1, oy = (p->j_dir==1) ? 2 : 0;
        const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;
        vector<char> &hc = G.hullmark;
        hc.assign(size_t(nx)*ny,0);
        
        vector<int> &bb = G.bodybox;
        bool known = true;
        bb.resize(4*size_t(nbody));
        for(int nb=0; nb<nbody; ++nb)
        {
        bb[4*nb] = bb[4*nb+2] = 1<<30;
        bb[4*nb+1] = bb[4*nb+3] = -1;
        }
        
        const signed char *const bm = G.winmask.empty() ? nullptr : G.winmask.data();
        
        for(int a=0; a<nx; ++a)
        for(int b=0; b<ny; ++b)
        if(bm==nullptr || bm[(a-2-p->imin)*p->jmax + b-oy-p->jmin]==0)
        {
            const double *const F = c->FBF + (a-2-p->imin)*sI + (b-oy-p->jmin)*sJ - p->kmin;
            for(int kk=0; kk<=p->knoz; ++kk)
            if(F[kk]!=0.0)
            {
                hc[size_t(a)*ny+b] = 1;
                
                if(a<2 || a>=p->knox+2 || b<oy || b>=p->knoy+oy)
                break;
                
                // the bodies in the column (interior columns): their node boxes
                for(int m=kk; m<=p->knoz; ++m)
                if(F[m]!=0.0)
                {
                    const int nb = int(fabs(F[m])+0.5)-1;
                    
                    if(nb<0 || nb>=nbody)
                    {
                    known = false;
                    continue;
                    }
                    
                    int *const x = &bb[4*size_t(nb)];
                    x[0] = MIN(x[0],a-2); x[1] = MAX(x[1],a-2);
                    x[2] = MIN(x[2],b-oy); x[3] = MAX(x[3],b-oy);
                }
                break;
            }
        }
        
        if(!known)
        bb.clear();
        
        SLICELOOP4
        if(bm==nullptr || bm[IJ]==0)
        {
            bool near = false;
            for(int a=MAX(i-2,-2); a<=MIN(i+2,p->knox+1) && !near; ++a)
            for(int b=MAX(j-oy,-oy); b<=MIN(j+oy,p->knoy-1+oy) && !near; ++b)
            near = hc[size_t(a+2)*ny+b+oy]!=0;
            
            if(near)
            {
            G.hullcol.push_back(i);
            G.hullcol.push_back(j);
            }
        }
    }
}

void fnpf_6DOF::hull_velocities(fnpf_6DOF_grid &G)
{
    // Velocities at the nodes whose stencil in velcalc_sig meets the hull: in the directions in which a face within two
    // nodes is closed, the mean of the differences to the neighbours on both sides, weighted with the open parts 1 - a
    // of the faces. The central stencil reads across the hull there: from the continued values of the body nodes, and
    // across a part of the hull thinner than two cells from the water on its other side. The component normal to the
    // hull is set where the loads are taken (forces_fnpf_sum). At the free-surface node, whose hull side is mostly
    // upright, a closed face has the velocity of the hull. A node with (almost) no open face in a direction, e.g. in a cell
    // that is open to one side only, takes that component from its neighbours through its open faces.
    // Before the fill of the body nodes (body_velocities); FBu, FBv, FBw hold the velocity of the hull (geometry).
    lexer *p = G.p;
    fdm_fnpf *c = G.c;
    const double *const f = c->Fi;
    const double *const FBF = c->FBF;
    const int sI = p->jmax*p->kmaxF;
    const int sJ = p->kmaxF;
    const fnpf_body_bc body(true,c->FBF,c->FBu,c->FBv,c->FBw,c->FBx,c->FBy,c->FBz,p->flag7);
    
    vector<int> &shut = G.todo;     // node and direction (0 x, 1 y, 2 z) without an open face
    shut.clear();
    int dir = 0;
    
    for(size_t n=0; n<G.hullcol.size(); n+=2)
    {
        i = G.hullcol[n];
        j = G.hullcol[n+1];
        k = 0;
        const int c0 = FIJK;
        const double sz = p->sigz[IJ];
        
        fnpf_sigma_col col;
        col.set(p,c,i,j);
        
        // the face between q and r = q + s, A at the lower node of the two
        auto closed = [&](int q, int s, const double *A) {return body.closed(q+s,A[s<0 ? q+s : q]);};
        
        // a closed face within two nodes along s
        auto near = [&](int q, int s, const double *A) -> bool
        {
            return closed(q,s,A)>0.0 || closed(q,-s,A)>0.0 || closed(q+s,s,A)>0.0 || closed(q-s,-s,A)>0.0;
        };
        
        // the gradient at the node from the faces at the distances dm (towards -s) and dp (towards +s)
        auto grad = [&](int q, int s, const double *A, const double *Vh, double dm, double dp) -> double
        {
            const double am = closed(q,-s,A), ap = closed(q,s,A);
            const double gm = (f[q]-f[q-s])/dm, gp = (f[q+s]-f[q])/dp;
            
            if(k==p->knoz)
            return ((am>=1.0 ? body.vel(q,q-s,Vh) : gm)*dp + (ap>=1.0 ? body.vel(q,q+s,Vh) : gp)*dm)/(dm+dp);
            
            const double wm = (1.0-am)*dp, wp = (1.0-ap)*dm;
            
            if(wm+wp < 0.05*(dm+dp))
            {
            shut.push_back(q);
            shut.push_back(dir);
            return am>ap ? body.vel(q,q-s,Vh) : body.vel(q,q+s,Vh);
            }
            
            return ((am<1.0 ? wm*gm : 0.0) + (ap<1.0 ? wp*gp : 0.0))/(wm+wp);
        };
        
        for(k=0; k<=p->knoz; ++k)
        {
            const int q = c0 + k;
            
            if(p->flag7[q]<=0 || FBF[q]>0.5)
            continue;
            
            // the free-surface node keeps w = Fz
            bool nz = false;
            if(k<p->knoz)
            {
                nz = closed(q,1,c->FBz)>0.0 || (k>0 && closed(q,-1,c->FBz)>0.0)
                  || (k<p->knoz-1 && closed(q+1,1,c->FBz)>0.0) || (k>1 && closed(q-1,-1,c->FBz)>0.0);
                
                dir = 2;
                if(nz)
                c->W[q] = grad(q,1,c->FBz,c->FBw,p->DZN[KM1]/sz,p->DZN[KP]/sz);
            }
            
            const bool nx = near(q,sI,c->FBx);
            const bool ny = p->j_dir==1 && near(q,sJ,c->FBy);
            
            if(!nx && !ny && !nz)
            continue;
            
            // at constant sigma, and the part of the slope of the sigma lines
            const double fs = k<p->knoz ? (nz ? c->W[q]/sz : (f[q+1]-f[q-1])/(p->DZN[KP]+p->DZN[KM1])) : (f[q]-f[q-1])/p->DZN[KP];
            const double sgx = p->sigx!=nullptr ? p->sigx[q] : col.sx(p->ZN[KP]);
            const double sgy = p->sigy!=nullptr ? p->sigy[q] : col.sy(p->ZN[KP]);
            
            dir = 0;
            const double fx = nx ? grad(q,sI,c->FBx,c->FBu,p->DXP[IM1],p->DXP[IP])
                                 : (-f[q+2*sI] + 8.0*f[q+sI] - 8.0*f[q-sI] + f[q-2*sI])/(-p->XP[IP2] + 8.0*p->XP[IP1] - 8.0*p->XP[IM1] + p->XP[IM2]);
            
            c->U[q] = fx + sgx*fs;
            
            if(p->j_dir==1)
            {
            dir = 1;
            const double fy = ny ? grad(q,sJ,c->FBy,c->FBv,p->DYP[JM1],p->DYP[JP])
                                 : (-f[q+2*sJ] + 8.0*f[q+sJ] - 8.0*f[q-sJ] + f[q-2*sJ])/(-p->YP[JP2] + 8.0*p->YP[JP1] - 8.0*p->YP[JM1] + p->YP[JM2]);
            
            c->V[q] = fy + sgy*fs;
            }
        }
    }
    
    double *const vel[3] = {c->U,c->V,c->W};
    const int sd[3] = {sI,sJ,1};
    const double *const FA[3] = {c->FBx,c->FBy,c->FBz};
    
    for(size_t n=0; n<shut.size(); n+=2)
    {
        const int q = shut[n], d = shut[n+1];
        double s=0.0, w=0.0;
        
        for(int m=0; m<3; ++m)
        if(m!=d && !(m==1 && p->j_dir==0))
        for(int e=-1; e<=1; e+=2)
        {
            const int r = q + e*sd[m];
            
            if(p->flag7[r]<=0 || FBF[r]>0.5)
            continue;
            
            const double a = 1.0-body.closed(r,FA[m][e<0 ? r : q]);
            s += a*vel[d][r];
            w += a;
        }
        
        if(w>0.05)
        vel[d][q] = s/w;
    }
}

void fnpf_6DOF::momentum_zones(lexer *p, ghostcell *pgc)
{
    // the water around every body whose momentum gives the part rho/2 |u|^2 of its loads: strips of some cells of the
    // finest grid at its centre
    vector<double> h(nbody,1.0e20);
    
    for(int nb=0; nb<nbody; ++nb)
    {
        const Eigen::Vector3d x = fb_obj[nb]->fnpf_cog();
        
        for(int g=-1; g<(amr!=nullptr ? (int)gp.size() : 0); ++g)
        {
            fnpf_6DOF_grid &G = (g<0) ? g0 : gp[g];
            lexer *q = (g<0) ? p : G.p;
            
            const bool own = amr!=nullptr ? amr->owns_point(x(0),x(1),G.id)
                           : x(0)>=q->originx && x(0)<q->endx && (q->j_dir==0 || (x(1)>=q->originy && x(1)<q->endy));
            
            if(!own)
            continue;
            
            i = q->posc_i(x(0));
            j = q->j_dir==1 ? q->posc_j(x(1)) : 0;
            h[nb] = q->j_dir==1 ? MAX(q->DXN[IP],q->DYN[JP]) : q->DXN[IP];
        }
    }
    
    // (the smallest over the ranks, all bodies in one reduction)
    for(double &v : h)
    v = -v;
    pgc->globalmax(h.data(),nbody);
    
    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->momentum_zone(p,-h[nb]<1.0e19 ? -h[nb] : p->DXM);
}

void fnpf_6DOF::load_columns(lexer *p, ghostcell *pgc, vector<unsigned char> &col)
{
    // FNPF on a device: the columns of the grid (i*knoy+j) whose velocities the loads read besides those at the hull;
    // a cell more than momentum_sum visits, the body moves until the loads are taken
    momentum_zones(p,pgc);
    
    int box[4];
    
    for(int nb=0; nb<nbody; ++nb)
    if(fb_obj[nb]->momentum_box(p,1,box))
    for(i=box[0]; i<=box[1]; ++i)
    for(j=box[2]; j<=box[3]; ++j)
    for(int a=-1; a<=1; ++a)
    for(int b=-1; b<=1; ++b)
    if(fb_obj[nb]->momentum_weight(p->XP[i+a+marge],p->YP[j+(p->j_dir==1 ? b : 0)+marge],p->j_dir==0)>0.0)
    col[size_t(i)*p->knoy+j] = 1;
}

fnpf_6DOF::~fnpf_6DOF()
{
    for(auto &G : gp)
    free_grid(G);
}

// X 28: the added mass (the unit-mode psi solves of the free DOFs, with several bodies the cross terms)
// at the first stage of the first step and of every X 28-th step after the last one; in between the
// bodies keep the last one (the loads of psi_0 are new at every stage). X 29: also as soon as a body
// has moved by more than X29_d [m] or turned by more than X29_a [deg] since. The same decision on all
// ranks: the poses are those of the body kernel, identical on every rank
bool fnpf_6DOF::am_due(lexer *p, int iter)
{
    if(iter!=0)
    return false;

    bool due = (p->X28<=1 || am_count<0 || (int)am_c.size()!=nbody || p->count-am_count>=p->X28);

    if(!due && (p->X29_d>0.0 || p->X29_a>0.0))
    for(int nb=0; nb<nbody; ++nb)
    {
        if(p->X29_d>0.0 && (fb_obj[nb]->fnpf_cog()-am_c[nb]).norm()>p->X29_d)
        due = true;

        if(p->X29_a>0.0 && (fb_obj[nb]->fnpf_angles()-am_ang[nb]).cwiseAbs().maxCoeff()*(180.0/PI)>p->X29_a)
        due = true;
    }

    if(due)
    {
        am_count = p->count;
        am_c.resize(nbody);
        am_ang.resize(nbody);
        for(int nb=0; nb<nbody; ++nb)
        {
            am_c[nb] = fb_obj[nb]->fnpf_cog();
            am_ang[nb] = fb_obj[nb]->fnpf_angles();
        }
    }

    return due;
}

void fnpf_6DOF::ini(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(nbody>1 && amr_sub())
    {
        if(p->mpirank==0)
        cout<<"6DOF FNPF: several bodies (X 20 > 1) with mesh refinement need G 7 0 (no subcycling) for now"<<endl;

        pgc->final(true);
        exit(1);
    }

    // the water along the dynamic mooring lines (X 310 3), with mesh refinement from the finest grid there
    if(p->X310==3)
    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->lines_in_water(std::make_shared<coral_sampler_fnpf>(p,c,pgc,amr));

    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->initialize_fnpf(p,c,pgc);
    
    geometry(g0,pgc);
    extrapolate(g0,pgc,c->Fi);
    
    sigma_aspect(p,c,pgc);
    
    initialized = true;
}

// The free-surface columns at the waterline of a hull feed a 2-cell mode of eta and Fifsf when the top
// sigma layer is thick against the horizontal spacing there: OC4 semi at 1:50 (dx 0.05 m, top layer
// 0.29 m, B 116 at mid-depth) blew up in the first wave periods on level 0, on a refined level and on
// the uniform grid alike, and ran without any filter with the layers focused at the surface (top layer
// 0.06 m); LUPA (1 m float) ran with one refined level (top layer 1.9 times the cell) and blew up with
// two (3.7 times) unless the sawtooth filter X 47 was on. The ratio is taken from the top level-0 sigma
// layer at the deepest footprint column (G 6 1: halved on every refined level) and the finest cell
// spacing (DXM / 2^G1 with mesh refinement). X 47 not given (-1): above the ratio 2.5 the filter is
// switched on (X 47 1.0 2); above 5 a warning asks for finer layers at the surface. X 47 0 keeps it off.
void fnpf_6DOF::sigma_aspect(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    slice4 &foot = *g0.foot;
    double hmax = 0.0;
    
    SLICELOOP4
    if(foot(i,j)>0.5)
    hmax = MAX(hmax,c->WL(i,j));
    
    hmax = pgc->globalmax(hmax);
    
    if(hmax<=0.0)
    return;
    
    const double ds = p->ZN[p->knoz+marge] - p->ZN[p->knoz-1+marge];
    const int lev = (p->G1>0) ? p->G1 : 0;
    const double dzt = ds*hmax/((p->G6==1 && lev>0) ? double(1<<lev) : 1.0);
    const double dxf = p->DXM/double(1<<lev);
    const double r = dzt/MAX(dxf,1.0e-12);
    const double rlim = 2.5;
    const bool autof = (p->X47<0.0);
    
    if(autof && r>rlim)
    {
    p->X47 = 1.0;
    p->X47_n = 2;
    }
    
    if(autof && p->X47<0.0)
    p->X47 = 0.0;
    
    if(p->mpirank==0)
    {
        cout<<"6DOF FNPF: top sigma layer at the bodies "<<dzt<<" m, finest cell "<<dxf<<" m, ratio "<<r;
        
        if(autof && r>rlim)
        cout<<" > "<<rlim<<": sawtooth filter at the footprint on (X 47 1.0 2)";
        
        cout<<endl;
        
        if(!autof && p->X47>0.0 && r<=rlim)
        cout<<"6DOF FNPF: the sawtooth filter X 47 is on although this ratio does not need it: it also damps the waves at the hull and lowers their mean force; without X 47 in ctrl.txt it is used only above the ratio "<<rlim<<endl;
        
        if(r>2.0*rlim)
        cout<<"6DOF FNPF: WARNING the top sigma layer is "<<r<<" times the cell at the bodies: focus the layers at the free surface (B 116 = the water depth with B 103 5), add layers or double them on the refined levels (G 6 1)"<<endl;
    }
}

void fnpf_6DOF::forces(lexer *p, fdm_fnpf *c, ghostcell *pgc, solver *psolv, fnpf_fsf *pf,
                       slice &Keta, slice &Kfi, int iter)
{
    fnpf_prof::part pt_(fnpf_prof::bd_loads);
    const double t0 = MPI_Wtime();
    
    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->prescribed_acceleration_fnpf(p);

    // psi_0: phi_t at fixed z on the free surface, phi_t|z = dFifsf/dt - Fz*deta/dt
    // (one body: + V.grad(phi), the body-following derivative chi, see face_data_fnpf)
    // the device (devdata) makes it on the whole free surface, the host in its band; X 18 needs all of it on the host
    const signed char *bm = band(g0);
    dev_D = (devdata && bm!=nullptr && !(nbody==1 && p->X18>0.0));
    
    if(!dev_D)
    bm = nullptr;
    
    SLICELOOP4
    if(bm==nullptr || bm[IJ]<=band_v)
    psiD(i,j) = Kfi(i,j) - c->Fz(i,j)*Keta(i,j);
    
    if(nbody==1)
    fb_obj[0]->chi_fsf(p,c,psiD,foot,bm,band_v);
    
    if(dev_D)
    {
    double v[9];
    fb_obj[0]->chi_velocity(v);
    devdata(p,psiD,nbody==1 ? v : nullptr,iter);
    }
    
    pgc->gcsl_start4(p,psiD,50);
    
    // X 18: running mean of chi at body-fixed points removed next to the body
    if(nbody==1)
    fb_obj[0]->chi_mean(p,pgc,psiD,foot);
    
    momentum_zones(p,pgc);
    
    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->momentum_first(iter==0);
    
    // X 27: the water on the decks over the last step
    if(iter==0 && p->X27>0)
    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->deck_step(p,c,pgc,psi0);
    
    // the device's band (zero_face): the body nodes of the current geometry are in the columns of mask 0
    zero_face(g0,1);
    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->face_data_fnpf(p,c,pgc,-2,c->FBF,c->FBu,c->FBv,c->FBw,band(g0)!=nullptr ? 1 : -1,g0.box(nb));
    exchange_face(g0,pgc);
    
    solve_psi(p,c,pgc,psolv,plap,pf,psi0,psiD,psi_slot(-1,iter,false));
    
    // added mass: unit-mode solves of the free DOFs, once per time step, with X 28 every X 28 steps
    // (am_due; the rows and columns of fixed or prescribed DOFs are not used in the motion); with
    // several bodies the modes of body nb also give its cross added mass on all other bodies.  Every
    // body solves its modes from its own last solution (psib), the rotations moved to the new centre
    // of gravity (mode_shift; the poses of the last refresh: am_c before am_due)
    const std::vector<Eigen::Vector3d> c_last = am_c;
    const bool c_known = (am_count>=0 && (int)c_last.size()==nbody);
    const bool refresh = am_due(p,iter);
    
    if(refresh && nbody>1)
    for(auto &A : Across)
    A.setZero();

    // without the added mass, on a device (one rank): the integrals over the hulls in the threads of the host, a body each
    // (host_par takes 32 parts or more), the reductions and the loads one after the other: the same numbers
    const bool par = devpsi && !refresh && nbody>1 && p->mpi_size==1 && p->geo_curv==0 && host_threads()>1;
    
    if(par)
    {
        double *none[6] = {nullptr,nullptr,nullptr,nullptr,nullptr,nullptr};
        std::vector<sixdof_obj_fnpf::fnpf_force_sum> S(nbody);
        
        for(int nb=0; nb<nbody; ++nb)
        fb_obj[nb]->hull_threads(true);
        
        host_par(MAX(nbody,32),[&](int a, int b)
        {
            for(int nb=a; nb<MIN(b,nbody); ++nb)
            fb_obj[nb]->forces_fnpf_part(p,c,psi0,none,false,S[nb]);
        });
        
        for(int nb=0; nb<nbody; ++nb)
        {
            const bool again = fb_obj[nb]->hull_again();
            fb_obj[nb]->hull_threads(false);
            
            if(again)
            fb_obj[nb]->forces_fnpf_part(p,c,psi0,none,false,S[nb]);
            
            fb_obj[nb]->forces_fnpf_set(p,pgc,S[nb],false);
        }
    }

    else
    for(int nb=0; nb<nbody; ++nb)
    {
        const bool computeA = refresh && !fb_obj[nb]->fnpf_fixed(p);
        
        double *pm[6] = {nullptr,nullptr,nullptr,nullptr,nullptr,nullptr};

        for(int m=0; m<6; ++m)
        if(computeA && psi[m]!=nullptr && !fb_obj[nb]->dof_fixed_fnpf(p,m))
        pm[m] = mode_array(g0,nb,m);

        for(int m=0; m<6; ++m)
        if(pm[m]!=nullptr)
        {
            if(c_known)
            mode_shift(g0,nb,m,pm,fb_obj[nb]->fnpf_cog()-c_last[nb]);
            
            zero_face(g0,1);
            fb_obj[nb]->face_data_fnpf(p,c,pgc,m,c->FBF,c->FBu,c->FBv,c->FBw,band(g0)!=nullptr ? 1 : -1,g0.box(nb));
            exchange_face(g0,pgc);
            
            solve_psi(p,c,pgc,psolv,plap,pf,pm[m],zeroslice,psi_slot(m,iter,false,nb));
        }
        
        if(computeA && nbody>1)
        for(int nb2=0; nb2<nbody; ++nb2)
        if(nb2!=nb)
        fb_obj[nb2]->added_mass_block_fnpf(p,c,pgc,zero,pm,Across[nb2*nbody+nb]);

        fb_obj[nb]->forces_fnpf(p,c,pgc,psi0,pm,computeA);
    }

    // force log: first stage = state at the current time level, written with the accelerations (motion)
    if(iter==0)
    {
        for(int nb=0; nb<nbody; ++nb)
        fb_obj[nb]->hold_force_fnpf();
        
        force_due = true;
    }

    t_loads += MPI_Wtime()-t0;
}

void fnpf_6DOF::motion(lexer *p, fdm_fnpf *c, ghostcell *pgc, int iter)
{
    fnpf_prof::part pt_(fnpf_prof::bd_motion);
    if(pext!=nullptr)
    {
    motion_external(p,c,pgc,iter);
    return;
    }
    
    // last stage: 2 for RK3 (A 310 3), 3 for RK4 (A 310 4), 1 for theta-Robin (A 310 5, Heun)
    const bool finalize = (iter == last_stage(p));
    
    if(nbody>1)
    motion_coupled(p,c,pgc,iter,finalize);

    for(int nb=0; nb<nbody; ++nb)
    {
        if(nbody==1)
        fb_obj[nb]->solve_eqmotion_fnpf(p,c,pgc,iter,finalize);

        fb_obj[nb]->update_position_fnpf(p,pgc,finalize);
        
        if(finalize)
        fb_obj[nb]->print_fnpf(p,pgc,iter);
    }
    
    print_forces(p);
}

void fnpf_6DOF::print_forces(lexer *p)
{
    // the line of the force log of every body, once its acceleration is known: the loads of the last evaluation and
    // the part from the accelerations of the bodies, - A_ii a_i - sum_j A_ij a_j
    if(!force_due)
    return;
    
    force_due = false;
    
    for(int i=0; i<nbody; ++i)
    {
    const Eigen::Matrix<double,6,1> Fa = acceleration_load(p,i,false);
    fb_obj[i]->print_force_fnpf(p,Fa);
    fb_obj[i]->momentum_hold(Fa);
    }
}

Eigen::Matrix<double,6,1> fnpf_6DOF::acceleration_load(lexer *p, int i, bool oneway) const
{
    Eigen::Matrix<double,6,1> Fa = Eigen::Matrix<double,6,1>::Zero();
    
    for(int j=0; j<nbody; ++j)
    {
        if(oneway && !pext->one_way(j))
        continue;
        
        if(i==j)
        {
        Fa += fb_obj[i]->acceleration_load_fnpf();
        continue;
        }
        
        if((int)Across.size()!=nbody*nbody)
        continue;
        
        const Eigen::Matrix<double,6,6> &Aij = Across[i*nbody+j], &Aji = Across[j*nbody+i];
        const Eigen::Matrix<double,6,1> &aj = fb_obj[j]->fnpf_acceleration();
        
        // as in motion_coupled where both DOFs are free; the load on a DOF that is held as integrated
        for(int n=0; n<6; ++n)
        for(int m=0; m<6; ++m)
        if(fb_obj[j]->fnpf_free(m))
        Fa(n) -= (fb_obj[i]->fnpf_free(n) ? 0.5*(Aij(n,m) + Aji(m,n)) : Aij(n,m))*aj(m);
    }
    
    if(p->j_dir==0)
    Fa(1) = Fa(3) = Fa(5) = 0.0;
    
    return Fa;
}

void fnpf_6DOF::motion_coupled(lexer *p, fdm_fnpf *c, ghostcell *pgc, int iter, bool finalize)
{
    // Several bodies: each body assembles its block of the instantaneous added-mass system
    //   (M_i + A_ii) a_i + sum_j A_ij a_j = F_i
    // (own added mass, gyroscopic and PTO terms, fixed DOFs), the cross blocks A_ij come from
    // the unit modes of body j on the hull of body i, symmetrised as (A_ij + A_ji^T)/2.
    // The coupled system is solved on every rank (identical data), then each body takes its
    // accelerations and does its RK stage.
    const int n6 = 6*nbody;

    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->eqmotion_assemble_fnpf(p,c,pgc,iter,finalize);

    Eigen::MatrixXd K = Eigen::MatrixXd::Zero(n6,n6);
    Eigen::VectorXd r = Eigen::VectorXd::Zero(n6);
    std::vector<int> has(nbody,0);
    std::vector<int> fixed(n6,1);

    for(int nb=0; nb<nbody; ++nb)
    {
        Eigen::Matrix<double,6,6> L;
        Eigen::Matrix<double,6,1> rb;
        bool fx[6];

        has[nb] = fb_obj[nb]->eqmotion_block_fnpf(L,rb,fx) ? 1 : 0;

        if(!has[nb])
        {
        L.setIdentity();
        rb.setZero();
        for(int n=0; n<6; ++n)
        fx[n] = true;
        }

        K.block<6,6>(6*nb,6*nb) = L;
        r.segment<6>(6*nb) = rb;

        for(int n=0; n<6; ++n)
        fixed[6*nb+n] = fx[n] ? 1 : 0;
    }

    for(int i=0; i<nbody; ++i)
    for(int j=0; j<nbody; ++j)
    if(i!=j && has[i] && has[j])
    {
        const Eigen::Matrix<double,6,6> Aij = 0.5*(Across[i*nbody+j] + Across[j*nbody+i].transpose());

        for(int a=0; a<6; ++a)
        for(int b=0; b<6; ++b)
        if(!fixed[6*i+a] && !fixed[6*j+b])
        K(6*i+a,6*j+b) = Aij(a,b);
    }

    const Eigen::VectorXd acc = K.partialPivLu().solve(r);

    for(int nb=0; nb<nbody; ++nb)
    {
        const Eigen::Matrix<double,6,1> a = acc.segment<6>(6*nb);
        fb_obj[nb]->eqmotion_advance_fnpf(p,pgc,iter, has[nb] ? &a : nullptr);
    }
}

void fnpf_6DOF::footprint(fnpf_6DOF_grid &G, ghostcell *pgc, slice &eta, slice &Fifsf, int gcval_eta, int gcval_fifsf)
{
    fnpf_prof::part pt_(fnpf_prof::bd_footprint);
    // Harmonic extension of eta and Fifsf over the footprint, the surrounding free surface
    // acts as Dirichlet data.
    // The stage value in the footprint contains the RK tendency of columns whose free-surface
    // node lies inside the body (Fz there is meaningless and can be large), so it is discarded:
    // the relaxation restarts from the last extension (eta_ext, fi_ext) and is iterated to
    // convergence. Columns entering the footprint start from their last free-surface value.
    // On a patch (mesh refinement) the iteration is local to the patch.
    lexer *p = G.p;
    slice4 &foot = *G.foot;
    slice4 &eta_ext = *G.eta_ext;
    slice4 &fi_ext = *G.fi_ext;
    
    // the device's band: the footprint columns are body columns (mask 0); the loops below visit the columns they
    // read and write (X 17: the neighbours of the footprint, X 47: within X47_n of it, the stencil 2 more), the
    // clean state is kept within 2 band_geo of the body columns (the footprint of the next stage lies within
    // band_geo of them)
    const signed char *bm = near(G);
    auto within = [&](int lim) -> bool {return bm==nullptr || bm[IJ]<=lim;};
    
    if(!G.ext_ini)
    {
        SLICELOOP4
        {
        eta_ext(i,j) = eta(i,j);
        fi_ext(i,j)  = Fifsf(i,j);
        }
        
        pgc->gcsl_start4(p,eta_ext,gcval_eta);
        pgc->gcsl_start4(p,fi_ext,gcval_fifsf);
        
        G.ext_ini = true;
    }
    
    if(G.footcount>0)
    {
        SLICELOOP4
        if(foot(i,j)>0.5)
        {
        eta(i,j)   = eta_ext(i,j);
        Fifsf(i,j) = fi_ext(i,j);
        }
        
        pgc->gcsl_start4(p,eta,gcval_eta);
        pgc->gcsl_start4(p,Fifsf,gcval_fifsf);
        
        const double tol = 1.0e-9*MAX(p->DXM,1.0e-12);
        
        // the footprint columns in SLICELOOP4 order: the sweeps visit only them
        vector<int> &fl = G.todo;
        fl.clear();
        int b0=p->knox, b1=-1, b2=p->knoy, b3=-1;
        SLICELOOP4
        if(foot(i,j)>0.5)
        {
        fl.push_back(i);
        fl.push_back(j);
        b0 = MIN(b0,i); b1 = MAX(b1,i);
        b2 = MIN(b2,j); b3 = MAX(b3,j);
        }
        
        // the ghost cells within the iteration: only those of the boundary cells near the footprint can change (their
        // values come from the cells within the ghost depth of the boundary, gcsl_start4_box); the others keep the
        // values of the full update above, and the full update after the iteration leaves every ghost cell as the
        // full update after each colour would
        const int bm_ = 6;
        b0 -= bm_; b1 += bm_+1; b2 -= bm_; b3 += bm_+1;
        
        for(int it=0; it<1000; ++it)
        {
            double dmax=0.0;
            
            // red-black over-relaxed Gauss-Seidel, the colour from the global index and a ghost
            // cell exchange after each colour: the iteration is the same for every partition.
            // (A lexicographic sweep with one exchange per sweep is Jacobi across the rank
            // boundaries, and over-relaxed it diverges when the footprint spans many ranks.)
            for(int colour=0; colour<2; ++colour)
            {
                for(size_t n=0; n<fl.size(); n+=2)
                {
                    i = fl[n];
                    j = fl[n+1];
                    
                    if(((i+p->origin_i + j+p->origin_j)&1)!=colour)
                    continue;
                    
                    double se = eta(i-1,j) + eta(i+1,j);
                    double sf = Fifsf(i-1,j) + Fifsf(i+1,j);
                    double nn = 2.0;
                    
                    if(p->j_dir==1)
                    {
                    se += eta(i,j-1) + eta(i,j+1);
                    sf += Fifsf(i,j-1) + Fifsf(i,j+1);
                    nn += 2.0;
                    }
                    
                    const double de = 1.6*(se/nn - eta(i,j));
                    const double df = 1.6*(sf/nn - Fifsf(i,j));
                    
                    eta(i,j)   += de;
                    Fifsf(i,j) += df;
                    
                    dmax = MAX(dmax,fabs(de));
                }
                
                pgc->gcsl_start4_box(p,eta,gcval_eta,b0,b1,b2,b3);
                pgc->gcsl_start4_box(p,Fifsf,gcval_fifsf,b0,b1,b2,b3);
            }
            
            if(G.l0)
            dmax = pgc->globalmax(dmax);
            
            if(dmax<tol)
            break;
        }
        
        pgc->gcsl_start4(p,eta,gcval_eta);
        pgc->gcsl_start4(p,Fifsf,gcval_fifsf);
        
        // X 17 w: exchange of eta and Fifsf between the free-surface columns next to the footprint and their
        //     neighbours on the free surface, once per stage: over each face w/4 (2D: w/2) of the difference goes from
        //     the higher to the lower column, the volume of the water stays.
        // A hull moving at speed uncovers columns at its waterline (stern quarters) every step; there a 2-cell
        // disturbance grows until the emergency stop (smooth hull, Fr 0.14, from about 10 s on), on fine grids (0.05 m
        // patch or uniform grid at a 1 m float, LUPA) also in the first deep wave trough without forward speed, and a
        // smaller time step does not help. On by default (0.5), X 17 0 switches it off.
        // The former relaxation of eta alone towards the mean of the 4 neighbours, the values continued over the
        // footprint among them, was a source of volume at the waterline: it took part of the wave a moving hull makes,
        // and a floating section in waves could be carried off by the mean flow under it. Without Fifsf, eta can no
        // longer balance a 2-cell disturbance of the potential, which then grows.
        if(p->X17>0.0)
        {
            const double w = MIN(p->X17,1.0)/(p->j_dir==1 ? 4.0 : 2.0);
            
            SLICELOOP4
            if(within(5))
            {
            eta_ext(i,j) = eta(i,j);
            fi_ext(i,j)  = Fifsf(i,j);
            }
            
            pgc->gcsl_start4(p,eta_ext,gcval_eta);
            pgc->gcsl_start4(p,fi_ext,gcval_fifsf);
            
            auto open = [&](int ii, int jj) -> bool
            {
                return p->flagslice4[(ii-p->imin)*p->jmax + (jj-p->jmin)]>0 && foot(ii,jj)<0.5;
            };
            
            // a free-surface column next to the footprint
            auto edge = [&](int ii, int jj) -> bool
            {
                return foot(ii,jj)<0.5 && (foot(ii-1,jj)>0.5 || foot(ii+1,jj)>0.5
                                       || (p->j_dir==1 && (foot(ii,jj-1)>0.5 || foot(ii,jj+1)>0.5)));
            };
            
            SLICELOOP4
            if(within(2) && foot(i,j)<0.5)
            {
                const bool here = edge(i,j);
                const double A = p->DXN[IP]*p->DYN[JP];
                double de = 0.0, df = 0.0;
                
                // the difference to the neighbour (di,dj), less the slope of the free surface beside the two: the mean of
                // the differences to the next columns, those of a linear profile are 0. A 2-cell disturbance counts twice.
                auto face = [&](int di, int dj, double An)
                {
                    const int ii = i+di, jj = j+dj;
                    
                    if(!open(ii,jj) || !(here || edge(ii,jj)))
                    return;
                    
                    const bool b0 = open(i-di,j-dj), b1 = open(ii+di,jj+dj);
                    const double a = w*MIN(A,An)/A*(b0 || b1 ? 0.5 : 1.0);
                    
                    auto diff = [&](slice &f) -> double
                    {
                        const double s0 = b0 ? f(i,j)-f(i-di,j-dj) : 0.0, s1 = b1 ? f(ii+di,jj+dj)-f(ii,jj) : 0.0;
                        return f(ii,jj)-f(i,j) - (b0 && b1 ? 0.5*(s0+s1) : s0+s1);
                    };
                    
                    de += a*diff(eta_ext);
                    df += a*diff(fi_ext);
                };
                
                face(-1,0,p->DXN[IM1]*p->DYN[JP]);
                face( 1,0,p->DXN[IP1]*p->DYN[JP]);
                
                if(p->j_dir==1)
                {
                face(0,-1,p->DXN[IP]*p->DYN[JM1]);
                face(0, 1,p->DXN[IP]*p->DYN[JP1]);
                }
                
                eta(i,j)   = eta_ext(i,j) + de;
                Fifsf(i,j) = fi_ext(i,j) + df;
            }

            pgc->gcsl_start4(p,eta,gcval_eta);
            pgc->gcsl_start4(p,Fifsf,gcval_fifsf);
        }

        // X 47 w n: sawtooth filter of eta and Fifsf in the free-surface columns within n columns of
        // the footprint, once per stage,
        //     f = (1 - w) f + w F(f),   F(f)_i = (-f_{i-2} + 4 f_{i-1} + 10 f_i + 4 f_{i+1} - f_{i+2})/16
        // (Longuet-Higgins and Cokelet 1976), in x and then in y. F removes the 2-cell mode exactly and
        // changes a smooth field at 4th order only, so the run-up at the hull and phi_t are kept; the
        // stencil reads the footprint extension and the free surface alike.
        // The waterline of a surface-piercing hull feeds the 2-cell mode in the columns at its sides
        // (the velocity across the waves explodes, umax and wmax follow) in the first deep wave trough:
        // on a 0.05 m grid at a 1 m float it grows from 0.1 to 10^4 m/s in half a second with X 17 0,
        // X 17 0.5 holds two floats but not ten (LUPA array, emergency stop at 15 s). X 17 relaxes eta
        // towards the neighbour mean (2nd order, eta only), its damping of the mode falls with the
        // grid spacing; the filter's does not.
        if(p->X47>0.0)
        {
            const double w = MIN(p->X47,1.0);
            const int nb = MIN(MAX(p->X47_n,1),3);       // the ghost margin of the slices

            // the band: free-surface columns with a footprint column within nb columns
            auto band = [&](int ii, int jj) -> bool
            {
                if(foot(ii,jj)>0.5)
                return false;

                for(int di=-nb; di<=nb; ++di)
                for(int dj=(p->j_dir==1 ? -nb : 0); dj<=(p->j_dir==1 ? nb : 0); ++dj)
                if(foot(ii+di,jj+dj)>0.5)
                return true;

                return false;
            };

            auto filter = [&](slice &f, slice4 &src, int gcv, bool ydir)
            {
                SLICELOOP4
                if(within(nb+2))
                src(i,j) = f(i,j);

                pgc->gcsl_start4(p,src,gcv);

                SLICELOOP4
                if(within(nb) && band(i,j))
                {
                    const double F = ydir ? (-src(i,j-2) + 4.0*src(i,j-1) + 10.0*src(i,j) + 4.0*src(i,j+1) - src(i,j+2))/16.0
                                          : (-src(i-2,j) + 4.0*src(i-1,j) + 10.0*src(i,j) + 4.0*src(i+1,j) - src(i+2,j))/16.0;

                    f(i,j) = (1.0 - w)*src(i,j) + w*F;
                }

                pgc->gcsl_start4(p,f,gcv);
            };

            filter(eta,eta_ext,gcval_eta,false);
            filter(Fifsf,fi_ext,gcval_fifsf,false);

            if(p->j_dir==1)
            {
            filter(eta,eta_ext,gcval_eta,true);
            filter(Fifsf,fi_ext,gcval_fifsf,true);
            }
        }
    }

    // remember the clean state: extension in the footprint, free surface elsewhere
    bm = band(G);
    SLICELOOP4
    if(within(2*band_geo))
    {
    eta_ext(i,j) = eta(i,j);
    fi_ext(i,j)  = Fifsf(i,j);
    }
    
    pgc->gcsl_start4(p,eta_ext,gcval_eta);
    pgc->gcsl_start4(p,fi_ext,gcval_fifsf);
}

// Water over a deck with freeboard and X 27 off: the columns over the deck open with a thin sheet of water, whose vertical
// velocity can jump from step to step; its suction pulls a light body over within a few tenths of a second (module of a
// floating breakwater, freeboard 30 mm, crest of 32 mm at its side). One line in the log per body, the run is not changed
void fnpf_6DOF::deck_warning(lexer *p, ghostcell *pgc)
{
    if(p->X27>0 || deck_warned>=nbody)
    return;
    
    vector<double> h(nbody);
    for(int nb=0; nb<nbody; ++nb)
    h[nb] = fb_obj[nb]->deck_water;
    
    pgc->globalmax(h.data(),nbody);
    
    for(int nb=0; nb<nbody; ++nb)
    if(h[nb]>0.0)
    {
        if(p->mpirank==0)
        cout<<"6DOF FNPF: WARNING t = "<<p->simtime<<" s: water over the deck of body "<<nb+1<<" ("<<h[nb]<<" m). With X 27 off "
            <<"the columns over the deck open with this thin sheet of water, the loads can jump and turn the body over; "
            <<"X 27 1 keeps them closed (the water on the deck is then a layer of its own). A body that is meant to go under water: leave X 27 off"<<endl;
        
        fb_obj[nb]->deck_water = -1.0;
        ++deck_warned;
    }
}

void fnpf_6DOF::geometry(fnpf_6DOF_grid &G, ghostcell *pgc)
{
    fnpf_prof::part pt_(fnpf_prof::bd_geometry);
    lexer *p = G.p;
    fdm_fnpf *c = G.c;
    slice4 &foot = *G.foot;
    
    // fnpf_sigma_update sets ZSN in the interior columns only; the sampling of the hull
    // loads (ccipol7V) reaches into the ghost columns at subdomain boundaries
    if(G.l0)
    pgc->gcparax7(p,p->ZSN,7);
    
    const int size = p->imax*p->jmax*(p->kmax+2);
    
    // the device's band: the mask of the last geometry; its body nodes (the pockets closed included) are in the
    // columns of mask 0, so only those hold an FBF to clear. The new body columns lie within band_geo of them as
    // long as no body moves farther between two geometries: the ray cast counts those beyond, and with any the
    // loops of this geometry (pockets, face data) visit the whole grid
    const signed char *bm = band(G);
    
    if(bm!=nullptr)
    {
        ILOOP
        JLOOP
        if(bm[IJ]<=1)
        FKLOOP
        c->FBF[FIJK] = c->FBx[FIJK] = c->FBy[FIJK] = c->FBz[FIJK] = 0.0;
    }
    
    // the CPU: the fields of the last geometry lie within its windows
    else
    if(!G.win.empty())
    {
        for(size_t n=0; n<G.win.size(); n+=4)
        for(int ii=G.win[n]; ii<=G.win[n+1]; ++ii)
        for(int jj=G.win[n+2]; jj<=G.win[n+3]; ++jj)
        {
            const int q0 = (ii-p->imin)*p->jmax*p->kmaxF + (jj-p->jmin)*p->kmaxF;
            for(int q=q0; q<q0+p->kmaxF; ++q)
            {
            c->FBF[q] = c->FBx[q] = c->FBy[q] = c->FBz[q] = 0.0;
            c->FBu[q] = c->FBv[q] = c->FBw[q] = 0.0;
            G.mark[q] = 0;
            }
        }
    }
    
    else
    for(int n=0; n<size; ++n)
    {
    c->FBF[n] = c->FBx[n] = c->FBy[n] = c->FBz[n] = 0.0;
    c->FBu[n] = c->FBv[n] = c->FBw[n] = 0.0;
    G.mark[n] = 0;
    }
    
    window(G);
    
    SLICELOOP4
    foot(i,j) = 0.0;
    
    int outside = 0;
    for(int nb=0; nb<nbody; ++nb)
    outside += fb_obj[nb]->ray_cast_fnpf(p,c,pgc,c->FBF,foot,bm!=nullptr ? band_geo : -1,G.l0);
    
    geo_full = (bm==nullptr || outside>0);
    
    if(G.l0)
    {
    deck_warning(p,pgc);
    
    pgc->gcparax7(p,c->FBx,7);
    pgc->gcparax7(p,c->FBy,7);
    pgc->gcparax7(p,c->FBz,7);
    }
    
    close_slivers(G,pgc);
    close_pockets(G,c->FBF);
    
    if(G.l0)
    pgc->gcparax7(p,c->FBF,7);
    pgc->gcsl_start4(p,foot,50);
    
    hull_columns(G);
    
    int count=0;
    SLICELOOP4
    if(foot(i,j)>0.5)
    ++count;
    
    G.footcount = G.l0 ? pgc->globalisum(count) : count;

        // Neumann data for phi: rigid-body velocity (the device's band: the old body nodes in the columns of mask 0,
    // the new ones within band_geo)
    if(bm!=nullptr)
    zero_face(G,geo_full ? -1 : 0);
    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->face_data_fnpf(p,c,pgc,-1,c->FBF,c->FBu,c->FBv,c->FBw,geo_full ? -1 : band_geo,G.box(nb));
    exchange_face(G,pgc);
    
    waterline_speed(G,pgc);
    
    ++c->bodygeo;
}

// The velocity of the surface ahead of the waterline of the bodies: the water that the hull meets. By stations along the
// body, at twice its wetted half width from the middle of it, on both sides (2D: ahead and behind); there the flow of a slam
// itself adds at most 0.15 of the speed of the hull (flat plate). Over all ranks on level 0, for the patches as well;
// Fz, Fx, Fy of the stage before (a device hands them to the host over the whole surface). A curvilinear grid (G 50):
// the water at rest
void fnpf_6DOF::water_ahead(fnpf_6DOF_grid &G, ghostcell *pgc)
{
    lexer *p = G.p;
    fdm_fnpf *c = G.c;
    const bool d3 = p->j_dir==1;
    
    ahead.assign(nbody,wl_water());
    
    if(p->geo_curv==1)
    return;
    
    std::vector<int> off(nbody+1,0);
    for(int nb=0; nb<nbody; ++nb)
    {
        wl_water &A = ahead[nb];
        double z[6];
        if(fb_obj[nb]->hull_frame(p,z))
        {
        A.x0 = z[0]; A.y0 = z[1]; A.c = z[2]; A.s = z[3]; A.a = z[4]; A.b = z[5];
        A.n = d3 ? MIN(MAX(int(A.a/p->DXM),1),200) : 1;
        }
        off[nb+1] = off[nb] + A.n;
    }
    
    const int nst = off[nbody];
    if(nst==0)
    return;
    
    auto station = [&](const wl_water &A, double l) {return MIN(MAX(int((l-A.x0+A.a)/(2.0*A.a)*double(A.n)),0),A.n-1);};
    const double big = 1.0e20;
    
    // the wetted width: the columns whose surface node is a body node
    std::vector<double> w(2*size_t(nst),-big);
    SLICELOOP4
    {
        k = p->knoz;
        const double f = c->FBF[FIJK];
        const int nb = int(f+0.5)-1;
        if(f<0.5 || nb>=nbody || ahead[nb].n==0)
        continue;
        
        const wl_water &A = ahead[nb];
        const double x = p->XP[IP], y = p->YP[JP];
        const double l = d3 ? A.c*x + A.s*y : A.x0, t = d3 ? -A.s*x + A.c*y : x;
        const double h = 0.5*(d3 ? MAX(p->DXN[IP],p->DYN[JP]) : p->DXN[IP]);
        double *const e = &w[2*size_t(off[nb]+station(A,l))];
        e[0] = MAX(e[0],t+h);
        e[1] = MAX(e[1],h-t);
    }
    pgc->globalmax(w.data(),2*nst);
    
    // the points and the surface there
    std::vector<double> v(8*size_t(nst),0.0), at(2*size_t(nst),0.0);
    const double *const X = &p->XN[marge], *const Y = &p->YN[marge];
    
    for(int nb=0; nb<nbody; ++nb)
    for(int m=0; m<ahead[nb].n; ++m)
    {
        const wl_water &A = ahead[nb];
        const int q = off[nb]+m;
        if(w[2*q]<-0.5*big)
        continue;
        
        const double mid = 0.5*(w[2*q]-w[2*q+1]), half = 0.5*(w[2*q]+w[2*q+1]);
        const double dist = MAX(2.0*half,half+3.0*p->DXM);
        const double l = A.x0 - A.a + (double(m)+0.5)/double(A.n)*2.0*A.a;
        
        for(int side=0; side<2; ++side)
        {
            const double t = mid + (side==0 ? -dist : dist);
            at[2*q+side] = t;
            
            const double x = d3 ? A.c*l - A.s*t : t, y = d3 ? A.s*l + A.c*t : 0.0;
            i = int(std::upper_bound(X,X+p->knox+1,x)-X)-1;
            j = d3 ? int(std::upper_bound(Y,Y+p->knoy+1,y)-Y)-1 : 0;
            
            if(i<0 || i>=p->knox || j<0 || j>=p->knoy || p->flagslice4[IJ]<=0 || p->wet[IJ]==0)
            continue;
            
            k = p->knoz;
            if(c->FBF[FIJK]>0.5)
            continue;
            
            double *const e = &v[8*size_t(q)+4*side];
            e[0] = 1.0;
            e[1] = c->Fx(i,j) - c->Ex(i,j)*c->Fz(i,j);
            e[2] = d3 ? c->Fy(i,j) - c->Ey(i,j)*c->Fz(i,j) : 0.0;
            e[3] = c->Fz(i,j);
        }
    }
    pgc->globalsum(v.data(),8*nst);
    
    // a side without water takes that of the other, a station out of the water the next one in it
    for(int nb=0; nb<nbody; ++nb)
    {
        wl_water &A = ahead[nb];
        std::vector<int> ok;
        A.st.assign(8*size_t(A.n),0.0);
        
        for(int m=0; m<A.n; ++m)
        {
            const int q = off[nb]+m;
            double *const e = &v[8*size_t(q)], *const s = &A.st[8*size_t(m)];
            if(e[0]<0.5 && e[4]<0.5)
            continue;
            
            ok.push_back(m);
            for(int side=0; side<2; ++side)
            {
                const double *const o = e[4*side]>0.5 ? e+4*side : e+4*(1-side);
                s[4*side] = at[2*size_t(q)+side];
                for(int d=1; d<4; ++d)
                s[4*side+d] = o[d]/o[0];
            }
        }
        
        if(ok.empty())
        {
        A.n = 0;
        continue;
        }
        
        for(int m=0; m<A.n; ++m)
        {
            int o = ok[0];
            for(int r : ok)
            if(abs(r-m)<abs(o-m))
            o = r;
            
            if(o!=m)
            std::copy_n(&A.st[8*size_t(o)],8,&A.st[8*size_t(m)]);
        }
    }
}

// linear between the two sides
void fnpf_6DOF::wl_water::at(double x, double y, bool d3, double *u) const
{
    u[0] = u[1] = u[2] = 0.0;
    
    if(n==0)
    return;
    
    const double l = d3 ? c*x + s*y : x0, t = d3 ? -s*x + c*y : x;
    const double *const e = &st[8*size_t(MIN(MAX(int((l-x0+a)/(2.0*a)*double(n)),0),n-1))];
    const double f = MIN(MAX((t-e[0])/(e[4]-e[0]),0.0),1.0);
    
    for(int d=0; d<3; ++d)
    u[d] = (1.0-f)*e[1+d] + f*e[5+d];
}

// The speed at which the hull moves its waterline over the water ahead, per column: a hull whose surface has the normal n
// and the velocity V cuts the surface of water with the velocity U along a line that moves over it with
//     C = |(V-U).n| / |(n_x,n_y)|,
// V/tan(b) for a wedge with the deadrise angle b that falls with V into still water or stands in water that rises with V,
// the speed of the hull itself for an upright side. The area and the flux of the hull are the sums over the cut cells of
// the column within two cells of the surface (the closed parts of opposite faces, FBx, FBy, FBz, differ by the projected
// area of the hull in the cell). The slope is taken as at least 0.1: a flat bottom has no such line. Read by
// fnpf_breaking::hull_jet
void fnpf_6DOF::waterline_speed(fnpf_6DOF_grid &G, ghostcell *pgc)
{
    lexer *p = G.p;
    fdm_fnpf *c = G.c;
    const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;
    const bool d3 = p->j_dir==1;
    
    if(!c->hullq)
    {
    c->hullq = std::make_unique<slice4>(p);
    c->hulls = std::make_unique<slice4>(p);
    c->hullw = std::make_unique<slice4>(p);
    }
    
    if(G.l0)
    water_ahead(G,pgc);
    
    const signed char *bm = G.winmask.empty() ? nullptr : G.winmask.data();
    
    SLICELOOP4
    {
        const double dx = p->DXN[IP], dy = d3 ? p->DYN[JP] : 1.0;
        const double reach = 2.0*(d3 ? MAX(dx,dy) : dx);
        double Sx=0.0, Sy=0.0, Sz=0.0, F=0.0;
        double U[3] = {0.0,0.0,0.0};
        bool cut = false;
        
        k = p->knoz;
        const double ztop = p->ZSN[FIJK];
        
        if(bm==nullptr || bm[IJ]==0)
        for(k=p->knoz-1; k>0 && ztop-p->ZSN[FIJK]<=reach; --k)
        {
            const int q = FIJK;
            
            if(c->FBF[q]>-0.5)
            continue;
            
            if(!cut)
            {
                const int nb = int(0.5-c->FBF[q])-1;
                if(nb<(int)ahead.size())
                ahead[nb].at(p->XP[IP],p->YP[JP],d3,U);
                cut = true;
            }
            
            const double dz = 0.5*(p->ZSN[q+1]-p->ZSN[q-1]);
            const double ax = (c->FBx[q]-c->FBx[q-sI])*dy*dz;
            const double ay = d3 ? (c->FBy[q]-c->FBy[q-sJ])*dx*dz : 0.0;
            const double az = (c->FBz[q]-c->FBz[q-1])*dx*dy;
            
            Sx += ax;
            Sy += ay;
            Sz += az;
            F += ax*(c->FBu[q]-U[0]) + ay*(c->FBv[q]-U[1]) + az*(c->FBw[q]-U[2]);
        }
        
        const double S = MAX(sqrt(Sx*Sx+Sy*Sy),0.1*sqrt(Sx*Sx+Sy*Sy+Sz*Sz));
        (*c->hullq)(i,j) = fabs(F);
        (*c->hulls)(i,j) = S;
        (*c->hullw)(i,j) = S*U[2];
    }
    
    if(G.l0)
    {
    pgc->gcsl_start4(p,*c->hullq,1);
    pgc->gcsl_start4(p,*c->hulls,1);
    pgc->gcsl_start4(p,*c->hullw,1);
    }
}

// The faces to body nodes count as closed (fnpf_body_bc): a node next to the hull whose other faces are open to less
// than open_min becomes a body node as well. Two passes, each from the state of the one before on all ranks.
void fnpf_6DOF::close_slivers(fnpf_6DOF_grid &G, ghostcell *pgc)
{
    lexer *p = G.p;
    fdm_fnpf *c = G.c;
    double *&FBF = c->FBF;
    const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;
    const signed char *bm = G.winmask.empty() ? (geo_full ? nullptr : band(G)) : G.winmask.data();
    vector<int> &shut = G.todo;
    
    for(int pass=0; pass<2; ++pass)
    {
        if(G.l0)
        pgc->gcparax7(p,FBF,7);
        
        shut.clear();
        
        ILOOP
        JLOOP
        if(bm==nullptr || bm[IJ]<=band_geo)
        for(k=0; k<p->knoz; ++k)
        {
            const int q = FIJK;
            
            if(FBF[q]>-0.5 || p->flag7[q]<=0)
            continue;
            
            // the free-surface node of a footprint column is a body node, but the open part below it has the free
            // surface of the columns next to it
            auto open = [&](int r, double a) {return (p->flag7[r]>0 && FBF[r]<0.5) ? 1.0-a : 0.0;};
            double o = MAX(open(q-sI,c->FBx[q-sI]),open(q+sI,c->FBx[q]));
            
            if(p->j_dir==1)
            o = MAX(o,MAX(open(q-sJ,c->FBy[q-sJ]),open(q+sJ,c->FBy[q])));
            
            if(k>0)
            o = MAX(o,open(q-1,c->FBz[q-1]));
            
            if(k==p->knoz-1 && FBF[q+1]>0.5)
            {
            const int s = q+1;
            if(FBF[s-sI]<0.5 || FBF[s+sI]<0.5 || (p->j_dir==1 && (FBF[s-sJ]<0.5 || FBF[s+sJ]<0.5)))
            o = MAX(o,1.0-c->FBz[q]);
            }
            else
            o = MAX(o,open(q+1,c->FBz[q]));
            
            if(o<fnpf_body_bc::open_min)
            shut.push_back(q);
        }
        
        for(int q : shut)
        FBF[q] = -FBF[q];
    }
}

// Fluid pockets enclosed by the hull: fluid nodes that reach neither the free surface nor the edge of the
// grid through other fluid nodes, e.g. a thin gap between two hull parts that a vertical ray crosses
// several times (the flank of a pitched column just above a pontoon). Their Laplace rows have body faces
// only, whose ghost values the assembly eliminates with the Neumann data: the row sum is zero, the row
// singular, and the solve leaves the pocket at an arbitrary value (with a converged residual). The
// body-node fill carries it into the hull and the next
// stage blows up. A pocket of at most MAXP nodes becomes body nodes (of the body next to it); a gap
// that thin is not resolved by the grid anyway.
void fnpf_6DOF::close_pockets(fnpf_6DOF_grid &G, double *FBF)
{
    lexer *p = G.p;
    const int MAXP = 64;
    const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;
    auto idx = [&](int ii, int jj, int kk) {return (ii-p->imin)*sI + (jj-p->jmin)*sJ + kk-p->kmin;};
    auto inside = [&](int ii, int jj, int kk) {return ii>=0 && ii<p->knox && jj>=0 && jj<p->knoy && kk>=0 && kk<=p->knoz;};
    auto fluid = [&](int q) {return p->flag7[q]>0 && FBF[q]<0.5;};
    
    // the face from q in the direction d closed by the hull
    const fdm_fnpf *c = G.c;
    auto shut = [&](int q, int d) -> bool
    {
        const double a = d==0 ? c->FBx[q-sI] : (d==1 ? c->FBx[q] : (d==2 ? c->FBy[q-sJ] : (d==3 ? c->FBy[q] : (d==4 ? c->FBz[q-1] : c->FBz[q]))));
        return a>=1.0;
    };
    
    const int di[6] = {-1,1,0,0,0,0}, dj[6] = {0,0,-1,1,0,0}, dk[6] = {0,0,0,0,-1,1};
    const int nn = (p->j_dir==1) ? 6 : 4;
    const int ndir[4] = {0,1,4,5};
    
    // seen: open_mark for the nodes of searches that found the free surface or the grid edge (a search that
    // meets one of them is open too), the mark of the running search for its own nodes
    std::vector<int> &seen = G.pocket_seen;
    const size_t size = size_t(p->imax)*p->jmax*(p->kmax+2);
    if(seen.size()!=size)
    seen.assign(size,0);
    const int open_mark = ++G.pocket_stamp;
    
    std::vector<int> cells;
    int closed=0;
    
    // the device's band (geometry): a search starts next to a body node, i.e. in a column within one of the new body
    // columns, which lie within band_geo of the old ones
    const signed char *bm = G.winmask.empty() ? (geo_full ? nullptr : band(G)) : G.winmask.data();
    
    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    if(bm==nullptr || bm[(ii-p->imin)*p->jmax + (jj-p->jmin)]<=band_geo+1)
    for(int kk=0; kk<p->knoz; ++kk)
    {
        const int q0 = idx(ii,jj,kk);
        if(!fluid(q0) || seen[q0]==open_mark)
        continue;
        
        // only fluid nodes next to the hull start a search
        bool nearbody=false;
        double bid=0.0;
        for(int m=0; m<nn; ++m)
        {
            const int d = (p->j_dir==1) ? m : ndir[m];
            const int a=ii+di[d], b=jj+dj[d], e=kk+dk[d];
            if(inside(a,b,e) && FBF[idx(a,b,e)]>0.5) {nearbody=true; bid=FBF[idx(a,b,e)];}
        }
        if(FBF[q0]<-0.5) {nearbody=true; bid=-FBF[q0];}
        if(!nearbody)
        continue;
        
        // flood fill over the fluid nodes, open at the free surface, the grid edge, an open node or beyond MAXP nodes
        const int mark = ++G.pocket_stamp;
        cells.clear();
        cells.push_back(ii); cells.push_back(jj); cells.push_back(kk);
        seen[q0] = mark;
        bool open=false;
        for(size_t n=0; n<cells.size() && !open; n+=3)
        {
            const int a0=cells[n], b0=cells[n+1], e0=cells[n+2];
            if(e0>=p->knoz) {open=true; break;}
            for(int m=0; m<nn && !open; ++m)
            {
                const int d = (p->j_dir==1) ? m : ndir[m];
                const int a=a0+di[d], b=b0+dj[d], e=e0+dk[d];
                if(shut(idx(a0,b0,e0),d)) continue;
                // beyond the edge: another rank or grid is open, a wall (e.g. the symmetry plane of half a hull) is not
                if(!inside(a,b,e)) {if(e>=0 && p->flag7[idx(a,b,e)]>0) open=true; continue;}
                const int q = idx(a,b,e);
                if(!fluid(q) || seen[q]==mark) continue;
                if(seen[q]==open_mark) {open=true; break;}
                seen[q] = mark;
                cells.push_back(a); cells.push_back(b); cells.push_back(e);
                if((int)cells.size()/3 > MAXP) open=true;
            }
        }
        
        if(open)
        {
            for(size_t n=0; n<cells.size(); n+=3)
            seen[idx(cells[n],cells[n+1],cells[n+2])] = open_mark;
        }
        else
        {
            for(size_t n=0; n<cells.size(); n+=3)
            FBF[idx(cells[n],cells[n+1],cells[n+2])] = bid;
            closed += int(cells.size()/3);
        }
    }
    
    G.pockets_closed += closed;
}

void fnpf_6DOF::extrapolate(fnpf_6DOF_grid &G, ghostcell *pgc, double *f)
{
    fnpf_prof::part pt_(fnpf_prof::bd_extra);
    // All body nodes, layer by layer from the fluid inwards. A body node takes the
    // average over its fluid (or already filled) neighbours r of the value continued
    // with the Neumann data of the face between them,
    //     f_q = f_r + V_e(q)*(x_q - x_r),   V_e = (FBu,FBv,FBw).e,
    // i.e. the same ghost value the Laplace assembly eliminates on that face
    // (fnpf_body_bc), and deeper inside a linear continuation with the body velocity.
    // The body nodes act as consistent ghost nodes for every stencil that reaches into
    // the body: the free-surface Fz of columns over a submerged part of the hull (tilted
    // walls, corners of a body that is not aligned with the grid), velcalc_sig next to
    // the hull, the lagged cross terms of the Laplace rhs and the sampling of the hull
    // loads. A plain average gave a zero normal gradient there instead of V_e: wrong Fz
    // and kinematic FSBC in those columns, a local dip or spike of eta at the hull that
    // grew until the emergency stop.
    // Face data: the mode of the solve that produced f (geometry() sets -1 before the
    // phi solve, solve_psi the mode of each psi solve).
    // The whole interior has to be filled, not only two layers: the body nodes are
    // identity rows, so deeper nodes would keep the value from the time they were
    // covered. phi drifts in time (Bernoulli constant, set-down), the stale interior
    // then gives large spurious gradients, which velcalc_sig turns into body-band and
    // footprint velocities (|W| of O(10) m/s after a few wave periods). These leak into
    // the hull loads through the trilinear sampling and blow the case up.
    // On a patch (mesh refinement) the fill is local to the patch.
    lexer *p = G.p;
    fdm_fnpf *c = G.c;
    int *mark = G.mark;
    const int size = p->imax*p->jmax*(p->kmax+2);
    const int sI = p->jmax*p->kmaxF;
    const int sJ = p->kmaxF;
    const double *FBF = c->FBF;
    const double *FBu = c->FBu;
    const double *FBv = c->FBv;
    const double *FBw = c->FBw;
    const double *ZSN = p->ZSN;
    
    // the device's band, the windows of the CPU: the body nodes, the only ones whose mark is set and read, are in the columns of mask 0
    const signed char *bm = near(G);
    
    if(bm!=nullptr)
    {
        ILOOP
        JLOOP
        if(bm[IJ]==0)
        FKLOOP
        mark[FIJK]=0;
    }
    
    else
    for(int n=0; n<size; ++n)
    mark[n]=0;
    
    // fill until no body node is left that touches the fluid or a filled node;
    // nodes without any connection to the fluid keep their value
    const int maxpass = 4*(p->gknox + p->gknoy + p->gknoz) + 2;
    
    // the open body nodes: all nodes at the first pass, then the list of those not filled yet (the
    // order within a pass does not matter: a node takes only the fluid and the nodes of earlier
    // passes, mark <= pass)
    vector<int> &todo = G.todo;
    todo.clear();
    
    for(int pass=0; pass<maxpass; ++pass)
    {
        int filled=0;
        
        auto node = [&]() -> bool
        {
            const int q = FIJK;
            
            // neighbour and continuation f_q - f_r = V_e*(x_q - x_r) towards it
            int nbr[6] = {q-sI, q+sI, q-sJ, q+sJ, q-1, q+1};
            double dv[6] = { FBu[q]*(p->XP[IP]-p->XP[IM1]),
                            -FBu[q]*(p->XP[IP1]-p->XP[IP]),
                             FBv[q]*(p->YP[JP]-p->YP[JM1]),
                            -FBv[q]*(p->YP[JP1]-p->YP[JP]),
                             FBw[q]*(ZSN[q]-ZSN[q-1]),
                            -FBw[q]*(ZSN[q+1]-ZSN[q])};
            const int nn = (p->j_dir==1) ? 6 : 4;
            
            if(p->j_dir==0)
            {
            nbr[2] = q-1;
            nbr[3] = q+1;
            dv[2] = dv[4];
            dv[3] = dv[5];
            }
            
            double sum=0.0;
            int cnt=0;
            
            for(int m=0; m<nn; ++m)
            {
                const int r = nbr[m];
                
                if(p->flag7[r]>0 && (FBF[r]<0.5 || (mark[r]>0 && mark[r]<=pass)))
                {
                sum += f[r] + dv[m];
                ++cnt;
                }
            }
            
            if(cnt>0)
            {
            f[q] = sum/double(cnt);
            mark[q] = pass+1;
            ++filled;
            return true;
            }
            return false;
        };
        
        if(pass==0)
        {
            ILOOP
            JLOOP
            if(bm==nullptr || bm[IJ]==0)
            FKLOOP
            if(p->flag7[FIJK]>0 && FBF[FIJK]>0.5 && mark[FIJK]==0)
            if(!node())
            {
            todo.push_back(i);
            todo.push_back(j);
            todo.push_back(k);
            }
        }
        else
        {
            size_t w=0;
            for(size_t n=0; n<todo.size(); n+=3)
            {
                i = todo[n];
                j = todo[n+1];
                k = todo[n+2];
                
                if(!node())
                {
                todo[w]   = i;
                todo[w+1] = j;
                todo[w+2] = k;
                w += 3;
                }
            }
            todo.resize(w);
        }
        
        // values and fill state of the ghost nodes, so the result does not depend on the
        // domain decomposition
        if(G.l0)
        {
        pgc->gcparax7(p,f,7);
        pgc->gcparax7int(p,mark,7);
        
        filled = pgc->globalisum(filled);
        }
        
        if(filled==0)
        break;
    }
}

void fnpf_6DOF::solve_psi(lexer *p, fdm_fnpf *c, ghostcell *pgc, solver *psolv, fnpf_laplace *plap, fnpf_fsf *pf,
                          double *f, slice &D, int slot)
{
    fnpf_prof::part pt_(fnpf_prof::bd_psi);
    const double t0 = MPI_Wtime();
    const double ts = psi_time(p,slot);
    
    psi_guess(g0,slot,f,ts);

    // Dirichlet on the free surface outside the footprint (the device's band: the device takes f of the columns within
    // band_r from the host, the top values of the others from D, fnpf_device::psi_solve)
    const signed char *bm = band(g0);
    
    FFILOOP4
    if(foot(i,j)<0.5 && (bm==nullptr || bm[IJ]<=band_r))
    {
        f[FIJK]   = D(i,j);
        f[FIJKp1] = D(i,j);
        f[FIJKp2] = D(i,j);  
        f[FIJKp3] = D(i,j);
    }
    
    pbed->bedbc_sig(p,c,pgc,f,pf);
    pgc->start7V(p,f,c->bc,gcval);
    
    // the A329 inflow flux belongs to phi only
    double *uin = c->Uin;
    c->Uin = zero;
    
    solver_print_quiet() = true;
    {
    fnpf_psi_tol tol(p);
    if(devpsi)
    devpsi(p,c,pgc,f,D,&D==&zeroslice ? 2 : (dev_D ? 1 : 0));
    else
    plap->start(p,c,pgc,psolv,pf,f,D);
    }
    solver_print_quiet() = false;
    psi_count(p->poissoniter);
    
    c->Uin = uin;

    pgc->start7V(p,f,c->bc,gcval);

    const double t1 = MPI_Wtime();
    extrapolate(g0,pgc,f);
    t_band += MPI_Wtime()-t1;
    
    psi_record(g0,slot,f,ts);
    t_psi += MPI_Wtime()-t0;
}

const signed char* fnpf_6DOF::band(const fnpf_6DOF_grid &G) const
{
    return G.l0 ? G.c->colmask : nullptr;
}

const signed char* fnpf_6DOF::near(const fnpf_6DOF_grid &G) const
{
    const signed char *bm = band(G);
    return (bm==nullptr && !G.winmask.empty()) ? G.winmask.data() : bm;
}

// The CPU, level 0: the windows of the hulls at their current position and the mask of their columns. The ray cast and the
// cuts of the faces reach one column beyond the rectangle of a hull, the stencils that read them at most five
void fnpf_6DOF::window(fnpf_6DOF_grid &G)
{
    const lexer *p = G.p;
    G.win.clear();
    G.winmask.clear();
    G.c->hullmask = nullptr;
    
    if(!G.l0 || band(G)!=nullptr)
    return;
    
    for(int nb=0; nb<nbody; ++nb)
    {
        int b[4];
        
        if(!fb_obj[nb]->hull_window(p,win_m,b))
        {
        G.win.clear();
        return;
        }
        
        G.win.insert(G.win.end(),b,b+4);
    }
    
    G.winmask.assign(size_t(p->imax)*p->jmax,127);
    for(size_t n=0; n<G.win.size(); n+=4)
    for(int ii=G.win[n]; ii<=G.win[n+1]; ++ii)
    for(int jj=G.win[n+2]; jj<=G.win[n+3]; ++jj)
    G.winmask[size_t(ii-p->imin)*p->jmax + (jj-p->jmin)] = 0;
    
    G.c->hullmask = G.winmask.data();
}

void fnpf_6DOF::zero_face(fnpf_6DOF_grid &G, int lim)
{
    lexer *p = G.p;
    fdm_fnpf *c = G.c;
    const int size = p->imax*p->jmax*(p->kmax+2);
    
    // the device's band: the face data are written at the body nodes only (face_data_fnpf), which lie in the columns
    // of mask 0 of the geometry they belong to
    const signed char *bm = (lim>=0) ? band(G) : nullptr;
    
    if(bm!=nullptr)
    {
        ILOOP
        JLOOP
        if(bm[IJ]<=lim)
        FKLOOP
        {
        const int q = FIJK;
        c->FBu[q] = 0.0;
        c->FBv[q] = 0.0;
        c->FBw[q] = 0.0;
        }
        
        return;
    }
    
    if(!G.win.empty())
    {
        for(size_t n=0; n<G.win.size(); n+=4)
        for(int ii=G.win[n]; ii<=G.win[n+1]; ++ii)
        for(int jj=G.win[n+2]; jj<=G.win[n+3]; ++jj)
        {
            const int q0 = (ii-p->imin)*p->jmax*p->kmaxF + (jj-p->jmin)*p->kmaxF;
            for(int q=q0; q<q0+p->kmaxF; ++q)
            c->FBu[q] = c->FBv[q] = c->FBw[q] = 0.0;
        }
        
        return;
    }
    
    for(int n=0; n<size; ++n)
    {
    c->FBu[n] = 0.0;
    c->FBv[n] = 0.0;
    c->FBw[n] = 0.0;
    }
}

void fnpf_6DOF::exchange_face(fnpf_6DOF_grid &G, ghostcell *pgc)
{
    if(!G.l0)
    return;
    
    lexer *p = G.p;
    fdm_fnpf *c = G.c;
    pgc->gcparax7(p,c->FBu,7);
    pgc->gcparax7(p,c->FBv,7);
    pgc->gcparax7(p,c->FBw,7);
}

// --------------------------------------------------------------------- mesh refinement
//  With fnpf_amr every grid of the hierarchy carries the body at its own resolution: ray
//  cast, footprint extension, body-band extrapolation and the Neumann data of the body faces
//  are done per grid (local on the patches), the phi and psi solves are composite solves
//  over all grids (fnpf_amr::lap_solve, lap_solve_psi), and every hull triangle is integrated
//  once, on the finest grid that holds its centroid.

bool fnpf_6DOF::amr_on() const
{
    return amr!=nullptr && amr->active();
}

bool fnpf_6DOF::amr_sub() const
{
    return amr!=nullptr && amr->sub_on();
}

void fnpf_6DOF::amr_attach(fnpf_amr *a)
{
    amr = a;
}

void fnpf_6DOF::amr_bodies(vector<sixdof_obj*> &obj)
{
    for(auto o : fb_obj)
    obj.push_back(o);
}

void fnpf_6DOF::free_grid(fnpf_6DOF_grid &G)
{
    // the patch lexer may already be gone (regrid): plain deletes only
    delete [] G.psi0;
    delete [] G.zero;
    for(int m=0; m<6; ++m)
    delete [] G.psi[m];
    for(double *a : G.psib)
    delete [] a;
    for(int m=0; m<6; ++m)
    delete [] G.cal[m];
    delete [] G.mark;
    for(auto q : G.h1) delete [] q;
    for(auto q : G.h2) delete [] q;
    G.h1.clear(); G.h2.clear();
    delete G.foot; delete G.psiD; delete G.zeroslice; delete G.eta_ext; delete G.fi_ext;
    delete G.pbed;
    delete G.pvel;
}

// body grids of the patches, after the (re)gridding of fnpf_amr: grids of patches that are
// still there are kept (with their footprint state), the others are freed, new patches get a
// grid with the body geometry of the current position
void fnpf_6DOF::amr_grids(lexer *p, ghostcell *pgc)
{
    if(amr==nullptr || amr_layout==amr->layout())
    return;
    
    vector<fnpf_6DOF_grid> old;
    old.swap(gp);
    vector<char> used(old.size(),0);
    
    reefamr_comms_off guard(pgc);
    
    for(int n=0; n<amr->patches(); ++n)
    {
        const int serial = amr->patch_serial(n);
        
        bool found=false;
        for(size_t k=0; k<old.size(); ++k)
        if(!used[k] && old[k].serial==serial)
        {
            used[k] = 1;
            old[k].id = n;
            old[k].Keta = &amr->patch_tendency(n,0);
            old[k].Kfi = &amr->patch_tendency(n,1);
            gp.push_back(old[k]);
            found = true;
            break;
        }
        if(found)
        continue;
        
        fnpf_6DOF_grid G;
        lexer *pp = amr->patch_lexer(n);
        fdm_fnpf *cc = amr->patch_fdm(n);
        const int size = pp->imax*pp->jmax*(pp->kmax+2);
        
        G.p = pp;
        G.c = cc;
        G.pf = amr->patch_fsf(n);
        G.id = n;
        G.serial = serial;
        G.l0 = false;
        
        pp->Darray(G.psi0,size);
        pp->Darray(G.zero,size);
        for(int m=0; m<6; ++m)
        if(psi[m]!=nullptr)
        pp->Darray(G.psi[m],size);
        G.psib.assign(g0.psib.size(),nullptr);
        for(size_t e=0; e<g0.psib.size(); ++e)
        if(g0.psib[e]!=nullptr)
        pp->Darray(G.psib[e],size);
        G.mark = new int[size]();
        G.foot = new slice4(pp);
        G.psiD = new slice4(pp);
        G.zeroslice = new slice4(pp);
        G.eta_ext = new slice4(pp);
        G.fi_ext = new slice4(pp);
        G.pbed = new fnpf_bed_update(pp);
        G.pvel = new fnpf_fsf_update(pp,cc,pgc);
        G.Keta = &amr->patch_tendency(n,0);
        G.Kfi = &amr->patch_tendency(n,1);
        G.fresh = true;
        
        gp.push_back(G);
    }
    
    for(size_t k=0; k<old.size(); ++k)
    if(!used[k])
    free_grid(old[k]);
    
    // X 36 1: a new layout of the patches (not the grids of a restart) changes the windows
    if(amr_layout>=0 && cal_have)
    cal_stale = true;
    
    amr_layout = amr->layout();
    
    // restart: the grids of the patches of the checkpoint take its arrays, the others are set up
    // after the bodies (fnpf_6DOF_ckpt.cpp)
    if(!ckpt_grids)
    amr_fresh(pgc);
}

// psi0 and the unit modes of a fresh grid: prolonged from the coarser grid as the initial
// guess of the next psi solves (gp is in patch order, coarse levels first).  Left at zero
// they started the composite solves with a jump at the patch edge
// (all ranks together, level by level: the parent may be on another rank, G 40)
void fnpf_6DOF::amr_fresh(ghostcell *pgc)
{
    vector<double*> fg(gp.size()+1);
    
    reefamr_comms_off guard(pgc);
    
    if(initialized)
    {
        vector<char> need(gp.size(),0);
        for(auto &G : gp)
        if(G.fresh)
        {
            geometry(G,pgc);
            extrapolate(G,pgc,G.c->Fi);
            amr->patch_walls_fi(G.id,G.c->Fi);
            need[G.id] = 1;
        }
        
        for(int m=-1; m<6; ++m)
        {
            fg[0] = (m<0) ? g0.psi0 : g0.psi[m];
            vector<char> nd = need;
            for(size_t k=0; k<gp.size(); ++k)
            {
                fg[k+1] = (m<0) ? gp[k].psi0 : gp[k].psi[m];
                if(fg[k+1]==nullptr)
                nd[k] = 0;
            }
            if(fg[0]!=nullptr)
            amr->prolong_cols(&fg[0],nd);
        }
        
        // several bodies: the unit modes of the bodies 1, 2, ...
        for(size_t e=0; e<g0.psib.size(); ++e)
        {
            fg[0] = g0.psib[e];
            vector<char> nd = need;
            for(size_t k=0; k<gp.size(); ++k)
            {
                fg[k+1] = (gp[k].psib.size()>e) ? gp[k].psib[e] : nullptr;
                if(fg[k+1]==nullptr)
                nd[k] = 0;
            }
            if(fg[0]!=nullptr)
            amr->prolong_cols(&fg[0],nd);
        }
        
        for(auto &G : gp)
        G.fresh = false;
    }
}

// before the composite phi solve of a stage: the body on the new sigma grid of every grid
void fnpf_6DOF::amr_geometry(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(!initialized)
    return;
    
    amr_grids(p,pgc);
    
    geometry(g0,pgc);
    
    reefamr_comms_off guard(pgc);
    for(auto &G : gp)
    geometry(G,pgc);
}

// after it: ghost nodes and body-band extrapolation on every grid
void fnpf_6DOF::amr_post_solve(lexer *p, fdm_fnpf *c, ghostcell *pgc, double *f)
{
    if(!initialized)
    return;
    
    pgc->start7V(p,f,c->bc,gcval);
    extrapolate(g0,pgc,f);
    
    reefamr_comms_off guard(pgc);
    for(auto &G : gp)
    {
        amr->patch_walls_fi(G.id,G.c->Fi);
        extrapolate(G,pgc,G.c->Fi);
    }
}

// patch stage values: footprint extension on the patch
void fnpf_6DOF::amr_surface(lexer *p, ghostcell *pgc, int id, slice &eta, slice &Fifsf, int s)
{
    if(!initialized)
    return;
    
    for(auto &G : gp)
    if(G.id==id)
    {
        reefamr_comms_off guard(pgc);
        const int ge = (G.p->j_dir==0) ? 155 : 55;
        const int gf = (G.p->j_dir==0) ? 160 : 60;
        deck_source(G,eta,Fifsf,s);
        footprint(G,pgc,eta,Fifsf,ge,gf);
    }
}

// psi solve on all grids: m -1 psi_0 with the free-surface data psiD, m >= 0 the unit mode m of body
// nb with homogeneous free-surface data
void fnpf_6DOF::solve_psi_amr(lexer *p, fdm_fnpf *c, ghostcell *pgc, solver *psolv, fnpf_fsf *pf, int m, bool withD, int slot, int nb)
{
    fnpf_prof::part pt_(fnpf_prof::bd_psi);
    const double t0 = MPI_Wtime();
    const double ts = psi_time(p,slot);
    const int ng = 1+(int)gp.size();
    vector<double*> fs(ng);
    vector<slice*> Ds(ng);
    
    auto prep = [&](fnpf_6DOF_grid &G, double *f, slice &D)
    {
        lexer *p = G.p;
        slice4 &foot = *G.foot;
        
        // Dirichlet on the free surface outside the footprint
        FFILOOP4
        if(foot(i,j)<0.5)
        {
            f[FIJK]   = D(i,j);
            f[FIJKp1] = D(i,j);
            f[FIJKp2] = D(i,j);  
            f[FIJKp3] = D(i,j);
        }
        
        G.pbed->bedbc_sig(p,G.c,pgc,f,G.l0 ? pf : G.pf);
    };
    
    for(int g=0; g<ng; ++g)
    {
        fnpf_6DOF_grid &G = (g==0) ? g0 : gp[g-1];
        fs[g] = (m<0) ? G.psi0 : mode_array(G,nb,m);
        Ds[g] = withD ? static_cast<slice*>(G.psiD) : static_cast<slice*>(G.zeroslice);
        psi_guess(G,slot,fs[g],ts);
    }
    
    prep(g0,fs[0],*Ds[0]);
    pgc->start7V(p,fs[0],c->bc,gcval);
    
    {
    reefamr_comms_off guard(pgc);
    for(size_t n=0; n<gp.size(); ++n)
    {
        prep(gp[n],fs[n+1],*Ds[n+1]);
        amr->patch_walls_fi(gp[n].id,fs[n+1]);
    }
    }
    
    // the A329 inflow flux belongs to phi only
    double *uin = c->Uin;
    c->Uin = zero;
    
    {
    fnpf_psi_tol tol(p);
    amr->lap_solve_psi(p,c,pgc,psolv,pf,&fs[0],&Ds[0],slot,ts);
    }
    psi_count(p->solveriter);
    
    c->Uin = uin;

    pgc->start7V(p,fs[0],c->bc,gcval);

    const double t1 = MPI_Wtime();
    extrapolate(g0,pgc,fs[0]);

    {
    reefamr_comms_off guard(pgc);
    for(size_t n=0; n<gp.size(); ++n)
    {
        amr->patch_walls_fi(gp[n].id,fs[n+1]);
        extrapolate(gp[n],pgc,fs[n+1]);
    }
    }
    t_band += MPI_Wtime()-t1;
    
    for(int g=0; g<ng; ++g)
    psi_record((g==0) ? g0 : gp[g-1],slot,fs[g],ts);
    
    t_psi += MPI_Wtime()-t0;
}

// X 36: the unit modes of every body on its own patches.  A unit mode is the potential of a unit
// acceleration of one hull with psi 0 on the free surface; it decays within a few hull sizes, while a
// solve on all grids carries level 0 over the whole domain.  The window of body nb is the patches that
// reach into its zone (the box of its wetted hull grown by G 12, the zone the patches refine); psi is 0
// on level 0 and the other patches, and so at the edge of the window.  Its cross added mass reaches the
// bodies whose zones its window reaches; the others take 0 from its modes.  A body without a window
// (no zone, no patch at it) solves on all grids.  Not with subcycling (G 7 1)
bool fnpf_6DOF::win_on(lexer *p) const
{
    return p->X36>=1 && p->G12>0 && p->G7!=1 && amr_on() && !amr_sub();
}

void fnpf_6DOF::windows(lexer *p, ghostcell *pgc)
{
    // the boxes of the patches of all ranks (a window may reach over several ranks)
    const int np = amr->patches();
    vector<double> loc(4*np);
    for(int id=0; id<np; ++id)
    amr->patch_box(id,loc[4*id],loc[4*id+1],loc[4*id+2],loc[4*id+3]);
    const int nr = p->mpi_size;
    vector<int> cnt(nr), dsp(nr,0), first(nr,0);
    int mine = 4*np;
    MPI_Allgather(&mine,1,MPI_INT,cnt.data(),1,MPI_INT,pgc->mpi_comm);
    for(int r=1; r<nr; ++r)
    dsp[r] = dsp[r-1]+cnt[r-1];
    for(int r=0; r<nr; ++r)
    first[r] = dsp[r]/4;
    const int ntot = (dsp[nr-1]+cnt[nr-1])/4;
    vector<double> all(4*MAX(ntot,1));
    MPI_Allgatherv(loc.data(),mine,MPI_DOUBLE,all.data(),cnt.data(),dsp.data(),MPI_DOUBLE,pgc->mpi_comm);
    const int me = first[p->mpirank];

    vector<double> zb(4*nbody,0.0);
    vector<char> hz(nbody,0);
    for(int nb=0; nb<nbody; ++nb)
    hz[nb] = amr->zone_box(nb,zb[4*nb],zb[4*nb+1],zb[4*nb+2],zb[4*nb+3]) ? 1 : 0;

    const bool yd = (p->j_dir==1);
    auto meets = [&](int nb, int k)
    {
        const double *a = &all[4*k], *b = &zb[4*nb];
        return hz[nb] && a[0]<b[1] && a[1]>b[0] && (!yd || (a[2]<b[3] && a[3]>b[2]));
    };

    wout.assign(nbody,vector<char>(np,1));
    wgp.assign(nbody,vector<char>());
    wok.assign(nbody,0);
    wmeet.assign(nbody*nbody,0);

    vector<char> W(ntot);
    for(int nb=0; nb<nbody; ++nb)
    {
        for(int k=0; k<ntot; ++k)
        {
            W[k] = meets(nb,k) ? 1 : 0;
            if(W[k])
            {
                wok[nb] = 1;
                for(int nb2=0; nb2<nbody; ++nb2)
                if(meets(nb2,k))
                wmeet[nb*nbody+nb2] = 1;
            }
        }

        for(int id=0; id<np; ++id)
        wout[nb][id] = W[me+id] ? 0 : 1;

        amr->window_gp(W,first,wgp[nb]);
    }

    int nwin = 0;
    for(int nb=0; nb<nbody; ++nb)
    nwin += wok[nb];

    static bool told = false;
    if(!told && p->mpirank==0)
    {
        told = true;
        cout<<"6DOF FNPF: X 36, "<<nwin<<" of "<<nbody<<" bodies with a window of patches";
        if(nwin<nbody)
        cout<<" (the others solve their unit modes on all grids)";
        cout<<endl;
    }
}

// the unit mode m of body nb on the patches of its window (wout[nb]); level 0 and the patches outside
// hold 0 (their zero arrays, read only)
void fnpf_6DOF::solve_psi_window(lexer *p, fdm_fnpf *c, ghostcell *pgc, int m, int slot, int nb)
{
    fnpf_prof::part pt_(fnpf_prof::bd_psi);
    const double t0 = MPI_Wtime();
    const double ts = psi_time(p,slot);
    const vector<char> &out = wout[nb];
    const int ng = 1+(int)gp.size();
    vector<double*> fs(ng);
    vector<slice*> Ds(ng);

    fs[0] = g0.zero;
    Ds[0] = g0.zeroslice;
    for(size_t n=0; n<gp.size(); ++n)
    {
        fnpf_6DOF_grid &G = gp[n];
        Ds[n+1] = G.zeroslice;
        if(out[G.id])
        fs[n+1] = G.zero;
        else
        {
            fs[n+1] = mode_array(G,nb,m);
            psi_guess(G,slot,fs[n+1],ts);
        }
    }

    {
    reefamr_comms_off guard(pgc);
    for(size_t n=0; n<gp.size(); ++n)
    if(!out[gp[n].id])
    {
        fnpf_6DOF_grid &G = gp[n];
        lexer *p = G.p;
        slice4 &foot = *G.foot;
        double *f = fs[n+1];

        // Dirichlet 0 on the free surface outside the footprint
        FFILOOP4
        if(foot(i,j)<0.5)
        {
            f[FIJK]   = 0.0;
            f[FIJKp1] = 0.0;
            f[FIJKp2] = 0.0;
            f[FIJKp3] = 0.0;
        }

        G.pbed->bedbc_sig(p,G.c,pgc,f,G.pf);
        amr->patch_walls_fi(G.id,f);
    }
    }

    {
    fnpf_psi_tol tol(p);
    amr->lap_solve_psi_window(p,pgc,&fs[0],&Ds[0],out,wgp[nb],nb);
    }
    psi_count(p->solveriter);

    const double t1 = MPI_Wtime();
    {
    reefamr_comms_off guard(pgc);
    for(size_t n=0; n<gp.size(); ++n)
    if(!out[gp[n].id])
    {
        amr->patch_walls_fi(gp[n].id,fs[n+1]);
        extrapolate(gp[n],pgc,fs[n+1]);
    }
    }
    t_band += MPI_Wtime()-t1;

    for(size_t n=0; n<gp.size(); ++n)
    if(!out[gp[n].id])
    psi_record(gp[n],slot,fs[n+1],ts);

    t_psi += MPI_Wtime()-t0;
}

// X 36 1, the calibration: the unit mode m of body nb on all grids, into its arrays on the patches of its
// window (the start of the window solve that follows) and the scratch arrays cal of level 0 and the other
// patches (0 at the start); no start values of X 35 (psi_guess, psi_record: the window solves keep theirs)
void fnpf_6DOF::solve_psi_cal(lexer *p, fdm_fnpf *c, ghostcell *pgc, solver *psolv, fnpf_fsf *pf, int m, int nb)
{
    fnpf_prof::part pt_(fnpf_prof::bd_psi);
    const double t0 = MPI_Wtime();
    const int ng = 1+(int)gp.size();
    vector<double*> fs(ng);
    vector<slice*> Ds(ng);

    auto scratch = [&](fnpf_6DOF_grid &G) -> double*
    {
        const size_t size = (size_t)G.p->imax*G.p->jmax*(G.p->kmax+2);
        if(G.cal[m]==nullptr)
        G.cal[m] = new double[size];
        std::fill(G.cal[m],G.cal[m]+size,0.0);
        return G.cal[m];
    };

    for(int g=0; g<ng; ++g)
    {
        fnpf_6DOF_grid &G = (g==0) ? g0 : gp[g-1];
        Ds[g] = G.zeroslice;
        fs[g] = (g>0 && !wout[nb][G.id]) ? mode_array(G,nb,m) : scratch(G);
    }

    auto prep = [&](fnpf_6DOF_grid &G, double *f)
    {
        lexer *p = G.p;
        slice4 &foot = *G.foot;

        // Dirichlet 0 on the free surface outside the footprint
        FFILOOP4
        if(foot(i,j)<0.5)
        {
            f[FIJK]   = 0.0;
            f[FIJKp1] = 0.0;
            f[FIJKp2] = 0.0;
            f[FIJKp3] = 0.0;
        }

        G.pbed->bedbc_sig(p,G.c,pgc,f,G.l0 ? pf : G.pf);
    };

    prep(g0,fs[0]);
    pgc->start7V(p,fs[0],c->bc,gcval);

    {
    reefamr_comms_off guard(pgc);
    for(size_t n=0; n<gp.size(); ++n)
    {
        prep(gp[n],fs[n+1]);
        amr->patch_walls_fi(gp[n].id,fs[n+1]);
    }
    }

    double *uin = c->Uin;
    c->Uin = zero;

    {
    fnpf_psi_tol tol(p);
    amr->lap_solve_psi(p,c,pgc,psolv,pf,&fs[0],&Ds[0]);
    }
    psi_count(p->solveriter);

    c->Uin = uin;

    pgc->start7V(p,fs[0],c->bc,gcval);

    const double t1 = MPI_Wtime();
    extrapolate(g0,pgc,fs[0]);

    {
    reefamr_comms_off guard(pgc);
    for(size_t n=0; n<gp.size(); ++n)
    {
        amr->patch_walls_fi(gp[n].id,fs[n+1]);
        extrapolate(gp[n],pgc,fs[n+1]);
    }
    }
    t_band += MPI_Wtime()-t1;

    t_psi += MPI_Wtime()-t0;
}

void fnpf_6DOF::forces_amr(lexer *p, fdm_fnpf *c, ghostcell *pgc, solver *psolv, fnpf_fsf *pf,
                           slice &Keta, slice &Kfi, int iter)
{
    fnpf_prof::part pt_(fnpf_prof::bd_loads);
    const double t0 = MPI_Wtime();
    
    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->prescribed_acceleration_fnpf(p);

    amr_grids(p,pgc);
    
    // psi_0: phi_t at fixed z on the free surface, phi_t|z = dFifsf/dt - Fz*deta/dt
    SLICELOOP4
    psiD(i,j) = Kfi(i,j) - c->Fz(i,j)*Keta(i,j);
    
    if(nbody==1)
    fb_obj[0]->chi_fsf(p,c,psiD,foot);
    
    pgc->gcsl_start4(p,psiD,50);
    
    // X 18: running mean of chi at body-fixed points removed next to the body
    if(nbody==1)
    fb_obj[0]->chi_mean(p,pgc,psiD,foot);
    
    {
    reefamr_comms_off guard(pgc);
    for(auto &G : gp)
    {
        lexer *p = G.p;
        slice4 &D = *G.psiD;
        slice &Ke = *G.Keta, &Kf = *G.Kfi;
        
        SLICELOOP4
        D(i,j) = Kf(i,j) - G.c->Fz(i,j)*Ke(i,j);
        
        if(nbody==1)
        fb_obj[0]->chi_fsf(p,G.c,D,*G.foot);
        
        pgc->gcsl_start4(p,D,50);
        
        // X 18 on the patches
        if(nbody==1)
        fb_obj[0]->chi_mean_patch(p,pgc,D,*G.foot,amr->patch_level(G.id));
    }
    }
    
    // Neumann data on all grids: mode -2 (psi_0) for every body, a unit mode (0-5) only for the
    // body sel, the others held (its added mass and its cross added mass on the others)
    auto face = [&](int mode, int sel)
    {
        zero_face(g0);
        for(int nb=0; nb<nbody; ++nb)
        if(sel<0 || nb==sel)
        fb_obj[nb]->face_data_fnpf(p,c,pgc,mode,c->FBF,c->FBu,c->FBv,c->FBw,-1,g0.box(nb));
        exchange_face(g0,pgc);
        
        reefamr_comms_off guard(pgc);
        for(auto &G : gp)
        {
            zero_face(G);
            for(int nb=0; nb<nbody; ++nb)
            if(sel<0 || nb==sel)
            fb_obj[nb]->face_data_fnpf(G.p,G.c,pgc,mode,G.c->FBF,G.c->FBu,G.c->FBv,G.c->FBw,-1,G.box(nb));
        }
    };
    
    momentum_zones(p,pgc);
    
    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->momentum_first(iter==0);
    
    // X 27: the water on the decks over the last step
    if(iter==0 && p->X27>0)
    for(int nb=0; nb<nbody; ++nb)
    fb_obj[nb]->deck_step(p,c,pgc,psi0);
    
    face(-2,-1);
    solve_psi_amr(p,c,pgc,psolv,pf,-1,true,psi_slot(-1,iter,false));
    
    // added mass: unit-mode solves of the free DOFs, once per time step, with X 28 every X 28 steps
    // (am_due; rows and columns of fixed or prescribed DOFs are not used in the motion); with several
    // bodies the modes of body nb also give its cross added mass on all other bodies (one patch per
    // body, G 12).  Start values as in forces(): each body's own modes, the rotations moved to the new
    // centre of gravity on every grid
    const std::vector<Eigen::Vector3d> c_last = am_c;
    const bool c_known = (am_count>=0 && (int)c_last.size()==nbody);
    const bool refresh = am_due(p,iter);
    
    if(refresh && nbody>1)
    for(auto &A : Across)
    A.setZero();

    // X 36: the windows of the bodies (the patches of their zones); X 36 1: the calibration on all grids
    // (the first added mass with windows, a new layout of the patches, every X 37 refreshes)
    const bool win = refresh && win_on(p);
    if(win)
    {
        windows(p,pgc);
        ++am_refreshes;
    }
    const bool cal = win && p->X36==1
                  && (!cal_have || cal_stale || (p->X37>0 && am_refreshes-cal_refresh>=p->X37));
    if(cal)
    {
        cal_dA.assign(nbody,Eigen::Matrix<double,6,6>::Zero());
        cal_dC.assign(nbody*nbody,Eigen::Matrix<double,6,6>::Zero());
    }
    const bool cal_use = win && p->X36==1 && (cal || cal_have);
    int cal_nb = -1;            // the body whose modes on all grids the hull integrals take (calibration)
    auto inwin = [&](int nbm, fnpf_6DOF_grid &G)
    {
        return !win || !wok[nbm] || (G.id>=0 && !wout[nbm][G.id]);
    };

    // psi arrays of the modes of body nbm on grid G, restricted to the solved modes (X 36: 0 outside
    // the window of body nbm; the calibration of body nbm: its modes on all grids)
    auto modes = [&](fnpf_6DOF_grid &G, int nbm, const bool *on, double **out)
    {
        for(int m=0; m<6; ++m)
        out[m] = on[m] ? (inwin(nbm,G) ? mode_array(G,nbm,m) : (nbm==cal_nb ? G.cal[m] : G.zero)) : nullptr;
    };

    // hull integral of body nbi over all grids, every triangle on the finest grid that holds its centroid
    // (the unit modes of body nbm)
    auto hull_sum = [&](int nbi, int nbm, const bool *on, bool computeA, sixdof_obj_fnpf::fnpf_force_sum &S, bool zero_psi0)
    {
        fb_obj[nbi]->forces_fnpf_zero(p,S);
        S.own = (nbi==nbm);
        
        for(int g=-1; g<(int)gp.size(); ++g)
        {
            fnpf_6DOF_grid &G = (g<0) ? g0 : gp[g];
            const int id = G.id;
            std::function<bool(double,double)> own = [&](double x, double y)
            {
                return amr->owns_point(x,y,id);
            };
            double *pm[6];
            modes(G,nbm,on,pm);
            fb_obj[nbi]->forces_fnpf_sum(G.p,G.c,zero_psi0 ? G.zero : G.psi0,pm,computeA,&own,S);
        }
    };

    for(int nb=0; nb<nbody; ++nb)
    {
        const bool computeA = refresh && !fb_obj[nb]->fnpf_fixed(p);

        bool on[6];
        for(int m=0; m<6; ++m)
        on[m] = computeA && psi[m]!=nullptr && !fb_obj[nb]->dof_fixed_fnpf(p,m);

        // X 36 1, the calibration: the modes of body nb on all grids first (the window solves start
        // from them), the added mass (Ag) and the cross terms (Cg) from them
        const bool calb = cal && computeA && wok[nb];
        Eigen::Matrix<double,6,6> Ag = Eigen::Matrix<double,6,6>::Zero();
        vector<Eigen::Matrix<double,6,6>> Cg;
        if(calb)
        {
            for(int m=0; m<6; ++m)
            if(on[m])
            {
                face(m,nb);
                solve_psi_cal(p,c,pgc,psolv,pf,m,nb);
            }

            cal_nb = nb;
            sixdof_obj_fnpf::fnpf_force_sum Sg;
            hull_sum(nb,nb,on,true,Sg,true);
            fb_obj[nb]->added_mass_from_sum(pgc,Sg,Ag);
            Ag = (0.5*(Ag + Ag.transpose())).eval();

            Cg.assign(nbody,Eigen::Matrix<double,6,6>::Zero());
            for(int nb2=0; nb2<nbody; ++nb2)
            if(nb2!=nb)
            {
                sixdof_obj_fnpf::fnpf_force_sum S2;
                hull_sum(nb2,nb,on,true,S2,true);
                fb_obj[nb2]->added_mass_from_sum(pgc,S2,Cg[nb2]);
            }
            cal_nb = -1;

            // the scratch arrays back
            for(int g=-1; g<(int)gp.size(); ++g)
            {
                fnpf_6DOF_grid &G = (g<0) ? g0 : gp[g];
                for(int m=0; m<6; ++m)
                {
                    delete [] G.cal[m];
                    G.cal[m] = nullptr;
                }
            }
        }

        for(int m=0; m<6; ++m)
        if(on[m])
        {
            if(c_known && m>=3)
            {
                const Eigen::Vector3d d = fb_obj[nb]->fnpf_cog()-c_last[nb];
                double *tr[3];
                for(int g=-1; g<(int)gp.size(); ++g)
                {
                    fnpf_6DOF_grid &G = (g<0) ? g0 : gp[g];
                    if(!inwin(nb,G))
                    continue;
                    for(int k=0; k<3; ++k)
                    tr[k] = on[k] ? mode_array(G,nb,k) : nullptr;
                    mode_shift(G,nb,m,tr,d);
                }
            }
            
            if(win && wok[nb])
            {
                // the Neumann data of the window's patches only (level 0 holds 0)
                reefamr_comms_off guard(pgc);
                for(auto &G : gp)
                if(inwin(nb,G))
                {
                    zero_face(G);
                    fb_obj[nb]->face_data_fnpf(G.p,G.c,pgc,m,G.c->FBF,G.c->FBu,G.c->FBv,G.c->FBw,-1,G.box(nb));
                }
            }
            else
            face(m,nb);
            if(win && wok[nb])
            solve_psi_window(p,c,pgc,m,psi_slot(m,iter,false,nb),nb);
            else
            solve_psi_amr(p,c,pgc,psolv,pf,m,false,psi_slot(m,iter,false,nb),nb);
        }

        if(computeA && nbody>1)
        for(int nb2=0; nb2<nbody; ++nb2)
        if(nb2!=nb && (!win || !wok[nb] || wmeet[nb*nbody+nb2]))
        {
            sixdof_obj_fnpf::fnpf_force_sum S2;
            hull_sum(nb2,nb,on,true,S2,true);
            fb_obj[nb2]->added_mass_from_sum(pgc,S2,Across[nb2*nbody+nb]);
        }

        // X 36 1: the cross terms of the calibration less those of the window (the bodies outside the
        // window: all of them), added to the window's until the next calibration
        if(computeA && nbody>1 && cal_use && wok[nb])
        for(int nb2=0; nb2<nbody; ++nb2)
        if(nb2!=nb)
        {
            const int e = nb2*nbody+nb;
            if(calb)
            cal_dC[e] = Cg[nb2] - Across[e];
            Across[e] += cal_dC[e];
        }

        sixdof_obj_fnpf::fnpf_force_sum S;
        
        fb_obj[nb]->strips_collect_fnpf(true,computeA);
        hull_sum(nb,nb,on,computeA,S,false);
        fb_obj[nb]->strips_collect_fnpf(false,false);
        
        fb_obj[nb]->forces_fnpf_set(p,pgc,S,computeA);

        // X 36 1: the added mass of the calibration less that of the window, added to the window's until
        // the next calibration
        if(computeA && cal_use && wok[nb])
        {
            const Eigen::Matrix<double,6,6> Aw = fb_obj[nb]->external_added_mass();
            if(calb)
            cal_dA[nb] = Ag - Aw;
            fb_obj[nb]->fnpf_added_mass_restore(Aw + cal_dA[nb]);
        }
    }

    if(cal)
    {
        cal_have = true;
        cal_stale = false;
        cal_refresh = am_refreshes;
    }

    // force log: first stage = state at the current time level, written with the accelerations (motion)
    if(iter==0)
    {
        for(int nb=0; nb<nbody; ++nb)
        fb_obj[nb]->hold_force_fnpf();
        
        force_due = true;
    }

    t_loads += MPI_Wtime()-t0;
}
