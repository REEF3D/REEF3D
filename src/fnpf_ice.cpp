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

#include"fnpf_ice.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"ice_contact_nscd.h"
#include"lagoon_store.h"
#include<sstream>

fnpf_ice::fnpf_ice(lexer *p, fdm_fnpf *c, ghostcell *pgc) : fnpf_ice(p,pgc,"FNPF",(p->A310==4) ? 4 : 3,p->wd)
{
    cf = c;

    // the floes are advanced inside the RK stages of the single-layer model (A 310 3, 4): not with the
    // theta-Robin step (A 310 5, more FSBC calls per step than stages) nor the two-layer model (A 450, no FSBC)
    if(p->A310!=3 && p->A310!=4)
    {
        if(p->mpirank==0)
        cout<<"!!! FNPF ice (A 380): only with A 310 3 or 4 (RK3, RK4), not with A 310 "<<p->A310<<" !!!"<<endl;
        pgc->final(true);
        exit(1);
    }
    if(p->A450>0)
    {
        if(p->mpirank==0)
        cout<<"!!! FNPF ice (A 380): not with the two-layer internal wave model (A 450) !!!"<<endl;
        pgc->final(true);
        exit(1);
    }

    setup(p,pgc);
}

fnpf_ice::fnpf_ice(lexer *p, ghostcell *pgc, const char *model, int stages, double datum)
                                                      : mdl(model),planar(0),nfloe(0),nobst(0),etat(p),dtot(p),cover(p),owr(p),pcontact(nullptr),comm(pgc->mpi_comm),pgc_(pgc),
                                                        stage(0),nstage(stages),stagewarn(0),wd(datum),printtime(0.0),printcount(0),lagwriter(nullptr)
{
}

void fnpf_ice::setup(lexer *p, ghostcell *pgc)
{
    rhow  = p->W1;
    g     = fabs(p->W22);
    alpha = MAX(p->A381,0.0);
    zeta  = MAX(p->A382,0.0);
    Cd    = MAX(p->A383,0.0);
    nsub  = MAX(p->A386,1);
    is2D  = (p->j_dir==0) ? 1 : 0;
    if(alpha<=0.0)
    planar = 1;

    // wind (A 370, A 371; the other models have their own wind keys): skin drag of the air on the top surface
    // of the floes (A 413), in the wind forcing area (A 372); the drag of the water is A 383
    wind(p,p->A370,p->A371_u,p->A371_dir,p->A372,p->A372_xs,p->A372_xe,p->A372_ys,p->A372_ye);
    owflag = (p->A414>0) ? 1 : 0;
    if(owflag==1 && (planar==1 || owoff==1))
    {
    owflag = 0;
    if(p->mpirank==0)
    cout<<"!!! "<<mdl<<" ice (A 380): no overwash (A 414) with "<<(planar==1 ? "planar floes (A 381 0)" : (mdl=="CFD" ? "the resolved free surface" : "the semi-implicit step"))<<", switched off !!!"<<endl;
    }
    Cw     = MAX(p->A415,0.0);
    pcap   = MAX(p->A416,0.0);
    Ce     = MAX(p->A417,0.0);
    
    // taper width from the global mean cell size, identical on all ranks
    double dxs=0.0, dxn=0.0;
    SLICELOOP4
    {
    dxs += is2D ? p->DXN[IP] : 0.5*(p->DXN[IP] + p->DYN[JP]);
    dxn += 1.0;
    }
    dxs = pgc->globalsum(dxs);
    dxn = pgc->globalsum(dxn);
    dxmean = dxs/MAX(dxn,1.0);
    taper = MAX(p->A389,0.0)*dxmean;
    
    double dxmin=1.0e20;
    SLICELOOP4
    {
    dxmin = MIN(dxmin, p->DXN[IP]);
    if(!is2D)
    dxmin = MIN(dxmin, p->DYN[JP]);
    }
    dxmin = pgc->globalmin(dxmin);
    
    // breaking
    breakflag = MAX(0,MIN(7,p->A390));
    ncrack  = MAX(1,p->A400);
    nradial = MAX(1,p->A401);
    Lspall  = p->A402_L;
    Cspall  = MAX(p->A402_C,0.0);
    trub    = MAX(p->A402_T,0.0);
    Arubble = 0.0;
    sigf   = p->A391;
    KIC    = p->A392_K;
    Csplit = p->A392_C;
    Dmin   = (p->A393>0.0) ? p->A393 : 4.0*dxmean;
    ndir   = is2D ? 1 : MAX(1,p->A395_dir);
    noff   = MAX(1,p->A395_off);
    nbreak = 0;
    tcon   = MAX(p->A396,0.0);
    Emod   = p->A397_E;
    nu     = p->A397_nu;
    wm     = p->A399_m;
    wA     = MAX(p->A399_A,1.0e-12);
    rng.seed(p->A399_seed);

    // the lid stiffens the surface under the floes: g_eff = g*(1+alpha)
    dtfac = 1.0/sqrt(1.0+alpha);
    
    SLICELOOP4
    {
    etat(i,j)=0.0;
    dtot(i,j)=0.0;
    cover(i,j)=0.0;
    owr(i,j)=0.0;
    }
    
    read(p,pgc);
    
    // Lid stability limit. Under a floe the dynamic FSBC carries the lid spring, the surface modes have
    // omega^2 = g(1+alpha) k tanh(kd). The explicit RK stages are stable for omega*dt below ~1.7 (RK3),
    // 2.8 (RK4); the fastest resolved mode k = pi/dx_min sets the limit dt <= A403/omega_lid (A403 = 1:
    // ~60 % of the RK3 limit). The FNPF CFL dt, dx/sqrt(g d), is left as it is: the lid modes are
    // artificial, they only need to be stable, not resolved. The lid damping adds the real eigenvalue
    // -(c/rho_w) k tanh(kd), stable below 2.5 (RK3); taken into account with the same factor.
    // A403 < 0: the old limit, the FNPF dt times 1/sqrt(1+alpha).
    {
    const double kmax = PI/MAX(dxmin,1.0e-12);
    const double dep = depth0>0.0 ? depth0 : MAX(wd,1.0e-12);
    double lam = kmax*tanh(kmax*dep);

    // depth-averaged models: omega^2 = g(1+alpha) k^2 d, compact differences k = 2/dx, one non-hydrostatic layer
    // k^2 d/(1 + (k d)^2/4)
    if(lidmode>0)
    {
    const double k2 = 4.0/MAX(dxmin*dxmin,1.0e-20);
    lam = k2*dep;
    if(lidmode==2)
    lam /= 1.0 + 0.25*k2*dep*dep;
    }
    lamlid = lam;
    const double omlid = sqrt(g*(1.0+alpha)*lam);
    dtlid = (p->A403>0.0) ? p->A403/MAX(omlid,1.0e-12) : -1.0;
    
    double cmax=0.0;
    for(auto &fl : floe)
    if(fl.type==0)
    cmax = MAX(cmax, fl.clid/rhow);
    if(dtlid>0.0 && cmax*lam>0.0)
    dtlid = MIN(dtlid, p->A403*1.25/(cmax*lam));
    }

    for(auto &fl : floe)
    if(fl.type==0)
    {
    strength(fl);
    fl.sf[0] = wd;
    }

    Yn.resize(floe.size());
    D1.resize(floe.size());
    D2.resize(floe.size());
    D3.resize(floe.size());

    double ymin = is2D ? 0.0 : p->global_ymin;
    double ymax = is2D ? 0.0 : p->global_ymax;

    pcontact = new ice_contact_nscd(p->A384_mu, p->A384_e, p->A388, p->A385, p->global_xmin, p->global_xmax, ymin, ymax, p->A398);
}

fnpf_ice::~fnpf_ice()
{
    delete pcontact;

    if(logout.is_open())
    logout.close();

    if(obstout.is_open())
    obstout.close();

    if(crushout.is_open())
    crushout.close();
}

void fnpf_ice::wind(lexer *p, int on, double u, double dir, int area, double xs, double xe, double ys, double ye)
{
    Cai  = (on>0 && u>0.0) ? MAX(p->A413,0.0) : 0.0;
    rhoa = p->W3;
    Uwx  = u*cos(dir*(PI/180.0));
    Uwy  = is2D ? 0.0 : u*sin(dir*(PI/180.0));
    windarea = area;
    wxs = xs;
    wxe = xe;
    wys = ys;
    wye = ye;
}

void fnpf_ice::ini(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    ini_floes(p,pgc,c->eta,p->j_dir==0 ? 155 : 55);
}

void fnpf_ice::prestep(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    prestep_floes(p);
}

void fnpf_ice::lid_forcing(lexer *p, fdm_fnpf *c, slice &K, slice &eta)
{
    stage_floes(p,K,eta);
}

void fnpf_ice::poststep(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    poststep_floes(p,pgc,c->eta,p->j_dir==0 ? 155 : 55);
}

void fnpf_ice::timestep(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    timestep_floes(p,pgc);
}

void fnpf_ice::surface_velocity(lexer *p, int ii, int jj, double &us, double &vs)
{
    us = cf->Fx(ii,jj) - cf->Ex(ii,jj)*cf->Fz(ii,jj);
    vs = is2D ? 0.0 : cf->Fy(ii,jj) - cf->Ey(ii,jj)*cf->Fz(ii,jj);
}

void fnpf_ice::ini_floes(lexer *p, ghostcell *pgc, slice &eta, int gcv)
{
    // floes float at their equilibrium draft rho_i*h/rho_w, the surface under the footprints is
    // depressed by the same amount: p = rho_i*g*h balances -rho_w*g*eta, Fi stays at rest
    for(auto &fl : floe)
    kinematics(fl);

    footprint(p);

    // an initial offset of the floe (disp in ice_floes.dat) moves the surface under it along,
    // as for a body and its wetted surface pushed down together in a decay test
    SLICELOOP4
    eta(i,j) -= dtot(i,j);
    
    for(auto &e : cell)
    {
    i=e.i;
    j=e.j;
    const fnpf_ice_floe &fl = floe[e.f];
    const double draft = fl.rho*fl.h/rhow;
    eta(i,j) += e.phi*(zbottom(fl,e.xc,e.yc) + draft - wd);
    }

    pgc->gcsl_start4(p,eta,gcv);

    print_ini(p);

    // a restart (I 45): the outputs continue from the checkpoint, the floes come from it (ckpt_restore)
    if(p->I45!=1)
    print(p);

    if(p->mpirank==0)
    {
    cout<<mdl<<" ice: "<<nfloe<<" floes, "<<nobst<<" obstacles"<<endl;
    if(planar==1)
    cout<<mdl<<" ice: planar floes (A 381 0): they ride on the surface at their equilibrium draft, drag Cd A383 = "<<Cd<<endl;
    else
    {
    cout<<mdl<<" ice: lid stiffness A381 = "<<alpha<<", damping ratio A382 = "<<zeta<<", drag Cd A383 = "<<Cd<<endl;
    if(dtlid>0.0)
    cout<<mdl<<" ice: lid time step limit dt <= "<<dtlid<<" s (A 403 = "<<p->A403<<")"<<endl;
    else
    cout<<mdl<<" ice: time step factor 1/sqrt(1+A381) = "<<dtfac<<" (A 403 < 0)"<<endl;
    }
    cout<<mdl<<" ice: footprint edge taper +-"<<taper<<" m"<<endl;
    if(Cai>0.0)
    cout<<mdl<<" ice: wind drag on the floes, U10 = "<<sqrt(Uwx*Uwx+Uwy*Uwy)<<" m/s, C_ai A413 = "<<Cai<<(cf!=nullptr ? "; wind wave input (A 373 3, 4) on the open water only" : "")<<endl;
    
    if(breakflag&1)
    {
    if(Emod>0.0)
    {
    const double h0 = floe.empty() ? 0.0 : floe[0].h;
    const double D0 = Emod*h0*h0*h0/(12.0*(1.0-nu*nu));
    cout<<mdl<<" ice: flexural stress from a beam on elastic foundation, E = "<<Emod<<" Pa, nu = "<<nu
        <<", flexural length (D/rho_w g)^1/4 = "<<pow(D0/(rhow*g),0.25)<<" m (h = "<<h0<<" m)"<<endl;
    }
    else
    cout<<mdl<<" ice: flexural stress from rigid-floe statics"<<endl;
    if(wm>0.0)
    cout<<mdl<<" ice: Weibull flexural strength, modulus "<<wm<<", reference area "<<wA<<" m2"<<endl;
    }
    if(p->A398>0.0)
    cout<<mdl<<" ice: crushing cap sigma_c = "<<p->A398<<" Pa"<<endl;
    
    if(breakflag>0)
    cout<<mdl<<" ice: breaking "<<((breakflag&1)?"flexural sigma_f = ":"")<<((breakflag&1)?to_string(sigf):"")
        <<((breakflag&2)?"  splitting F = C*K_IC*h*sqrt(D), C*K_IC = ":"")<<((breakflag&2)?to_string(Csplit*KIC):"")
        <<((breakflag&4)?"  spalling":"")<<"  D_min = "<<Dmin<<" m"<<endl;
    
    if((breakflag&1) && ncrack>1)
    cout<<mdl<<" ice: up to "<<ncrack<<" flexural cracks per floe and check (A 400)"<<endl;
    if((breakflag&2) && nradial>1)
    cout<<mdl<<" ice: "<<nradial<<" radial cracks per splitting event (A 401)"<<endl;
    if(breakflag&4)
    {
    if(p->A398>0.0)
    cout<<mdl<<" ice: spalling at crushed depth L_sp = "<<(Lspall>0.0 ? to_string(Lspall)+" m" : string("h"))
        <<", chip chord <= "<<Cspall<<" x chip depth, chips narrower than D_min cleared as rubble over "<<trub<<" s (A 402)"<<endl;
    else
    cout<<mdl<<" ice: warning, spalling (A 390 4) needs crushing (A 398 > 0), no spalls"<<endl;
    }
    
    for(auto &fl : floe)
    if(fl.type==0)
    {
    const double draft = fl.rho*fl.h/rhow;
    if(draft > 0.5*MAX(taper,dxmean))
    {
    cout<<mdl<<" ice: warning, floe "<<fl.id<<" draft "<<draft<<" m is steep over the edge taper, surface slope ~ "
        <<draft/(2.0*MAX(taper,dxmean))<<", consider a larger A 389"<<endl;
    break;
    }
    }
    }
}

void fnpf_ice::prestep_floes(lexer *p)
{
    SLICELOOP4
    {
    etat(i,j) = 0.0;
    owr(i,j) = 0.0;
    }
    
    for(auto &fl : floe)
    fl.qo = 0.0;

    // spalled rubble: the lid fades out over t_r (A 402), then the chip is removed
    for(auto &fl : floe)
    if(fl.type==3)
    {
    fl.fade = (trub>0.0) ? 1.0 - (p->simtime - fl.t0)/trub : 0.0;
    if(fl.fade<=0.0)
    {
    fl.fade = 0.0;
    fl.type = 2;
    }
    }

    for(size_t n=0; n<floe.size(); ++n)
    {
    kinematics(floe[n]);
    get_state(floe[n],Yn[n].data());
    }

    footprint(p);

    stage=0;
}

void fnpf_ice::store_etat(lexer *p, fdm_fnpf *c, slice &K)
{
    // deta/dt of the current stage, from the kinematic FSBC
    SLICELOOP4
    etat(i,j) = K(i,j);
}

void fnpf_ice::stage_floes(lexer *p, slice &K, slice &eta)
{
    ++stage;

    if(stage>nstage)
    {
        if(stagewarn==0 && p->mpirank==0)
        cout<<mdl<<" ice: more dynamic FSBC calls per step than RK stages, floes are not advanced further"<<endl;
        stagewarn=1;
    }

    // floe geometry of this stage
    for(auto &fl : floe)
    if(fl.type==0)
    kinematics(fl);

    // The footprint (coverage, edge taper, surface offset) follows the floes through the RK stages.
    // Kept at t^n, as before, it lagged behind the stage floe by up to u*dt: the floe sampled the wave
    // slope with a small phase lag, and the mean of (weight x slope) braked the drift. A single floe in
    // H/lambda = 0.044 waves lost its Stokes drift within ~20 s at 40 cells per wave length; with the
    // stage footprint it keeps it, as on the twice finer grid.
    if(stage>1)
    footprint(p);

    // lid pressure into the dynamic FSBC, stage loads on the floes
    stage_forces(p,K,eta);

    // the bending moments use the loads of the first stage on the footprint of the first stage
    if(stage==1 && (breakflag&1))
    cell1 = cell;

    // advance the floes with the same RK stage as the free surface
    if(stage<=nstage)
    rk_stage(p);
}

void fnpf_ice::poststep_floes(lexer *p, ghostcell *pgc, slice &eta, int gcv)
{
    // overwash: the volume that went onto (or came off) the floes leaves (or returns to) the edge cells
    if(owflag)
    {
    SLICELOOP4
    eta(i,j) -= p->dt*owr(i,j);
    
    pgc->gcsl_start4(p,eta,gcv);
    
    for(auto &fl : floe)
    {
    fl.Vo = MAX(0.0, fl.Vo + p->dt*fl.qo);
    if(fl.type!=0)
    {
    fl.Vo = 0.0;
    fl.hoe = 0.0;
    }
    }
    }
    
    const int checkbreak = (breakflag>0 && p->count%MAX(1,p->A394)==0);
    
    // bending moments from the first RK stage loads (accepted state t^n), before contact moves the floes
    if(checkbreak)
    breaking_moments(p);
    
    if(p->mpirank==0)
    contact(p);
    
    // contact loads for splitting: averaged over A 396 every step
    if((breakflag&2) && p->mpirank==0)
    contact_average(p);
    
    if(checkbreak && p->mpirank==0)
    breaking_decide(p);
    
    // flexural failure by the spectra of SEASTATE, once per wave step
    if(checkbreak && (breakflag&1) && pwaves!=nullptr)
    wave_breaking(p);

    // level ice: the cracks of this step on all ranks
    sheet_sync(p,pgc);

    broadcast_state(p,pgc);
    
    if(checkbreak)
    breaking_apply(p,pgc);

    print(p);
}

void fnpf_ice::timestep_floes(lexer *p, ghostcell *pgc)
{
    if(p->N48==0)
    {
        if(p->count==0 && p->mpirank==0 && alpha>0.0)
        {
        if(dtlid>0.0)
        cout<<mdl<<" ice: fixed time step (N 48 0), make sure dt <= "<<dtlid<<" s (lid stability)"<<endl;
        else
        cout<<mdl<<" ice: fixed time step (N 48 0), make sure dt is reduced by 1/sqrt(1+A381) = "<<dtfac<<endl;
        }
        return;
    }

    int nact=0;
    for(auto &fl : floe)
    if(fl.type==0 || fl.type==3)
    ++nact;
    if(nact==0)
    return;

    double dtice = (dtlid>0.0) ? MIN(p->dt, dtlid) : p->dt*dtfac;

    // planar floes: no lid, only the way of the floes per step
    if(planar==1)
    dtice = p->dt;

    double vmax=0.0;
    double omax=0.0;
    for(auto &fl : floe)
    if(fl.type==1)
    vmax = MAX(vmax, sqrt(fl.v[0]*fl.v[0] + fl.v[1]*fl.v[1]));

    for(auto &fl : floe)
    if(fl.type==0 && fl.frozen==0)
    {
    vmax = MAX(vmax, sqrt(fl.v[0]*fl.v[0] + fl.v[1]*fl.v[1]) + fabs(fl.w[2])*fl.rbound);

    // explicit floe update: lid spring frequency of the footprint (heave, roll/pitch), damping 2*zeta*omega
    omax = MAX(omax, MAX(fl.omega, sqrt(fl.klid/(fl.rho*fl.h)))*MAX(1.0,2.0*zeta));
    }

    // NHFLOW, SFLOW, CFD: the spring acts on the floe and on the water at once, the pair oscillates with
    // omega^2 = omega_floe^2 + alpha g k tanh(kd). Above the limit noise grows under a floe at rest (1e-4 m and more);
    // measured limits omega dt with a 5 cm floe in still water: SFLOW RK3 1.1, RK2 0.8 (depth 0.4 m), NHFLOW RK3 0.7,
    // RK2 0.6 (depth 2 m). pairlim is set below them by the models. FNPF: the limit of its lid modes, as before.
    if(omax>0.0 && cf==nullptr)
    omax = sqrt(omax*omax + alpha*g*lamlid)/pairlim;

    // floes should not move more than half a cell per step
    if(vmax>1.0e-10)
    dtice = MIN(dtice, 0.5*dxmean/vmax);

    if(omax>0.0 && planar==0)
    dtice = MIN(dtice, ((dtlid>0.0) ? p->A403 : 1.0)/omax);

    p->dt = pgc->globalmin(dtice);
}

void fnpf_ice::broadcast_state(lexer *p, ghostcell *pgc)
{
    if(p->mpi_size<=1)
    return;

    const int nv = 17;
    vector<double> buf(nv*floe.size(),0.0);

    if(p->mpirank==0)
    for(size_t n=0; n<floe.size(); ++n)
    {
        double *b = &buf[nv*n];
        const fnpf_ice_floe &fl = floe[n];
        get_state(fl,b);
        b[13] = fl.Fc[0];
        b[14] = fl.Fc[1];
        b[15] = double(fl.type);
        b[16] = double(fl.frozen);
    }

    MPI_Bcast(buf.data(), int(buf.size()), MPI_DOUBLE, 0, pgc->mpi_comm);

    if(p->mpirank>0)
    for(size_t n=0; n<floe.size(); ++n)
    {
        const double *b = &buf[nv*n];
        fnpf_ice_floe &fl = floe[n];
        set_state(fl,b);
        fl.Fc[0] = b[13];
        fl.Fc[1] = b[14];
        fl.type  = int(b[15]);
        fl.frozen = int(b[16]);
    }
}

void fnpf_ice::get_state(const fnpf_ice_floe &fl, double *y)
{
    for(int q=0;q<3;++q) y[q]    = fl.x[q];
    for(int q=0;q<4;++q) y[3+q]  = fl.q[q];
    for(int q=0;q<3;++q) y[7+q]  = fl.v[q];
    for(int q=0;q<3;++q) y[10+q] = fl.w[q];
}

void fnpf_ice::set_state(fnpf_ice_floe &fl, const double *y)
{
    for(int q=0;q<3;++q) fl.x[q] = y[q];
    for(int q=0;q<4;++q) fl.q[q] = y[3+q];
    for(int q=0;q<3;++q) fl.v[q] = y[7+q];
    for(int q=0;q<3;++q) fl.w[q] = y[10+q];
}

// Checkpoints (P 48, I 45, G 46). The floes are global and the same on all ranks after poststep; rank 0's
// state goes into the checkpoint as one blob, with what only rank 0 keeps (the time-averaged contact loads
// for splitting, the warm start and crushing faces of the contact solver) and the random state of the
// Weibull strengths. The derived quantities (mass, inertia, lid constants) are stored as they are, so a
// restart continues bit for bit; the per-step quantities (footprint, stage loads) are rebuilt in prestep.
namespace
{
    constexpr double ICE_CKPT_VERSION = 4.0;     // 2: overwash volume per floe (A 414); 1 is read with V_o = 0; 3: ship hull, level ice; 4: plates, turning pieces
}

void fnpf_ice::ckpt_state(vector<double> &v) const
{
    v.clear();
    v.push_back(ICE_CKPT_VERSION);
    v.push_back(double(floe.size()));
    v.push_back(double(nfloe));
    v.push_back(double(nobst));
    v.push_back(double(nbreak));
    v.push_back(Arubble);
    v.push_back(printtime);
    v.push_back(double(printcount));

    // the random sequence of the strengths (A 399)
    ostringstream rs;
    rs<<rng;
    const string r = rs.str();
    v.push_back(double(r.size()));
    for(char ch : r)
    v.push_back(double((unsigned char)ch));

    for(const auto &fl : floe)
    {
        v.push_back(double(fl.id));
        v.push_back(double(fl.type));
        v.push_back(fl.t0);
        v.push_back(fl.fade);
        v.push_back(fl.h);
        v.push_back(fl.rho);
        v.push_back(fl.area);
        v.push_back(fl.mass);
        for(int a=0;a<3;++a)
        for(int b=0;b<3;++b)
        v.push_back(fl.Ib[a][b]);
        v.push_back(fl.rbound);
        v.push_back(fl.width2D);
        v.push_back(fl.wmin);
        v.push_back(fl.sigf);
        v.push_back(fl.pw);
        v.push_back(fl.klid);
        v.push_back(fl.clid);
        v.push_back(fl.sigmax);
        for(int q=0;q<3;++q) v.push_back(fl.x[q]);
        for(int q=0;q<4;++q) v.push_back(fl.q[q]);
        for(int q=0;q<3;++q) v.push_back(fl.v[q]);
        for(int q=0;q<3;++q) v.push_back(fl.w[q]);
        v.push_back(fl.Fc[0]);
        v.push_back(fl.Fc[1]);
        v.push_back(double(fl.ncontact));
        v.push_back(fl.Vo);
        v.push_back(double(fl.frozen));
        v.push_back(double(fl.seed));
        v.push_back(double(fl.upright));
        v.push_back(fl.Th);
        v.push_back(fl.phih);
        v.push_back(fl.muh);
        v.push_back(fl.hd[0]);
        v.push_back(fl.hd[1]);
        v.push_back(double(fl.cone));
        v.push_back(double(fl.plate));
        v.push_back(double(fl.from));
        v.push_back(fl.rl);
        v.push_back(fl.rb);
        v.push_back(fl.rz);
        v.push_back(fl.rn[0]);
        v.push_back(fl.rn[1]);
        v.push_back(fl.rt);
        v.push_back(double(fl.bx.size()));
        for(double b : fl.bx) v.push_back(b);
        for(double b : fl.by) v.push_back(b);
    }

    // rank 0: the averaged contact loads (A 396)
    v.push_back(double(cforce.size()));
    for(const auto &kv : cforce)
    {
        v.push_back(double(kv.first.first));
        v.push_back(double(kv.first.second));
        v.push_back(kv.second.F);
        v.push_back(kv.second.px);
        v.push_back(kv.second.py);
        v.push_back(kv.second.nx);
        v.push_back(kv.second.ny);
    }

    // rank 0: the contact solver
    vector<double> cs;
    if(pcontact!=nullptr)
    pcontact->ckpt_state(cs);
    v.push_back(double(cs.size()));
    v.insert(v.end(),cs.begin(),cs.end());
}

bool fnpf_ice::ckpt_restore(lexer *p, const vector<double> &v)
{
    size_t pos=0;
    bool ok=true;
    auto get = [&]() -> double
    {
        if(pos>=v.size())
        {
        ok=false;
        return 0.0;
        }
        return v[pos++];
    };

    const double version = get();
    if((version!=ICE_CKPT_VERSION && version!=2.0 && version!=1.0) || !ok)
    return false;

    const int nf = int(get());
    const int nfl = int(get());
    const int nob = int(get());
    const int nbr = int(get());
    const double Arub = get();
    const double ptime = get();
    const int pcount = int(get());

    const int nr = int(get());
    string r;
    for(int n=0; n<nr && ok; ++n)
    r.push_back(char((unsigned char)int(get())));

    vector<fnpf_ice_floe> fls(MAX(nf,0));
    for(auto &fl : fls)
    {
        fl.id   = int(get());
        fl.type = int(get());
        fl.t0   = get();
        fl.fade = get();
        fl.h    = get();
        fl.rho  = get();
        fl.area = get();
        fl.mass = get();
        for(int a=0;a<3;++a)
        for(int b=0;b<3;++b)
        fl.Ib[a][b] = get();
        fl.rbound  = get();
        fl.width2D = get();
        fl.wmin    = get();
        fl.sigf    = get();
        fl.pw      = get();
        fl.klid    = get();
        fl.clid    = get();
        fl.sigmax  = get();
        for(int q=0;q<3;++q) fl.x[q] = get();
        for(int q=0;q<4;++q) fl.q[q] = get();
        for(int q=0;q<3;++q) fl.v[q] = get();
        for(int q=0;q<3;++q) fl.w[q] = get();
        fl.Fc[0] = get();
        fl.Fc[1] = get();
        fl.ncontact = int(get());
        fl.Vo = (version>=2.0) ? get() : 0.0;
        fl.hoe = (fl.area>0.0) ? fl.Vo/fl.area : 0.0;
        if(version>=3.0)
        {
        fl.frozen = int(get());
        fl.seed   = int(get());
        fl.upright= int(get());
        fl.Th     = get();
        fl.phih   = get();
        fl.muh    = get();
        fl.hd[0]  = get();
        fl.hd[1]  = get();
        }
        if(version>=4.0)
        {
        fl.cone   = int(get());
        fl.plate  = int(get());
        fl.from   = int(get());
        fl.rl     = get();
        fl.rb     = get();
        fl.rz     = get();
        fl.rn[0]  = get();
        fl.rn[1]  = get();
        fl.rt     = get();
        }
        const int nv = int(get());
        if(!ok || nv<0 || pos+2*size_t(nv)>v.size())
        return false;
        fl.bx.assign(v.begin()+pos, v.begin()+pos+nv); pos+=nv;
        fl.by.assign(v.begin()+pos, v.begin()+pos+nv); pos+=nv;
    }

    map<pair<int,int>,cavg> cf;
    const int ncf = int(get());
    for(int n=0; n<ncf && ok; ++n)
    {
        const int a = int(get());
        const int b = int(get());
        cavg ca;
        ca.F  = get();
        ca.px = get();
        ca.py = get();
        ca.nx = get();
        ca.ny = get();
        cf[make_pair(a,b)] = ca;
    }

    const int ncs = int(get());
    if(!ok || ncs<0 || pos+size_t(ncs)!=v.size())
    return false;
    const vector<double> cs(v.begin()+pos, v.end());
    if(pcontact!=nullptr && !pcontact->ckpt_restore(cs))
    return false;

    istringstream rs(r);
    mt19937 rr;
    rs>>rr;
    if(rs.fail())
    return false;

    floe.swap(fls);
    nfloe   = nfl;
    nobst   = nob;
    nbreak  = nbr;
    Arubble = Arub;
    printtime  = ptime;
    printcount = pcount;
    rng = rr;
    cforce.swap(cf);
    splits.clear();
    cmap.clear();
    sheetfree.clear();
    for(size_t n=0; n<floe.size(); ++n)
    if(floe[n].type==2 && floe[n].frozen)
    sheetfree.push_back(int(n));
    cell.clear();

    for(auto &fl : floe)
    kinematics(fl);

    Yn.assign(floe.size(),array<double,NY>{});
    D1.assign(floe.size(),array<double,NY>{});
    D2.assign(floe.size(),array<double,NY>{});
    D3.assign(floe.size(),array<double,NY>{});

    if(p->mpirank==0)
    cout<<mdl<<" ice: "<<nfloe<<" floes from the checkpoint ("<<nbreak<<" breaks so far)"<<endl;

    return true;
}

void fnpf_ice::flush_outputs()
{
    if(logout.is_open())
    logout.flush();
    if(obstout.is_open())
    obstout.flush();
    if(breakout.is_open())
    breakout.flush();
    if(crushout.is_open())
    crushout.flush();
}

// equilibrium draft of a floe with its overwash water: (rho_i*h + rho_w*h_o)/rho_w
double fnpf_ice::draft_eff(const fnpf_ice_floe &fl) const
{
    double d = fl.rho*fl.h/rhow;
    if(owflag)
    d += fl.hoe;
    return d;
}

// weight of the current RK stage in the step increment (SSP-RK3: 1/6 1/6 2/3, RK4: 1/6 1/3 1/3 1/6, SSP-RK2: 1/2 1/2)
double fnpf_ice::rkweight() const
{
    if(nstage==4)
    return (stage==1 || stage==4) ? 1.0/6.0 : 1.0/3.0;
    if(nstage<=2)
    return 1.0/double(nstage);
    return (stage==3) ? 2.0/3.0 : 1.0/6.0;
}
