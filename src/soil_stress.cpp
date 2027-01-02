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

#include"soil_stress.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include<cmath>
#include<algorithm>
#include<iostream>
#include<iomanip>
#include<sys/stat.h>

using namespace std;

soil_stress *soil_stress::instance = nullptr;

double soil_stress::DXN(int ii) const {return p->DXN[ii+p->marge];}
double soil_stress::DYN(int jj) const {return p->DYN[jj+p->marge];}
double soil_stress::DZN(int kk) const {return layer ? zn[kk+3]-zn[kk+2] : p->DZN[kk+p->marge];}
double soil_stress::DXP(int ii) const {return p->DXP[ii+p->marge];}
double soil_stress::DYP(int jj) const {return p->DYP[jj+p->marge];}
double soil_stress::DZP(int kk) const {return layer ? 0.5*(zn[kk+4]-zn[kk+2]) : p->DZP[kk+p->marge];}
double soil_stress::ZN(int i, int j, int k) const {return layer ? zbed[col(i,j)] + zn[k+2] : p->ZN[k+p->marge];}
double soil_stress::ZP(int i, int j, int k) const {return layer ? zbed[col(i,j)] + 0.5*(zn[k+2]+zn[k+3]) : p->ZP[k+p->marge];}

soil_stress::soil_stress(lexer *pp, fdm *aa, ghostcell *pgc) : p(pp), a(aa)
{
    // a porous bed with the pore flow in the CFD (S 10 2): the pore pressure would be there twice
    if(p->S10==2)
    {
        if(p->mpirank==0)
        cout<<"S 200: not with S 10 2 (the CFD resolves the pore flow of the porous bed)"<<endl;
        pgc->final(true);
    }

    layer = false;
    setup(p,pgc);

    if(p->toporead==0 && p->S10==0 && p->mpirank==0)
    cout<<"S 200: no sediment bed (S 10 with S 57 or a DIVEMesh topography): no soil cells"<<endl;

    // start now (the initial CFD pressure the reference) or at the first step after S 213; a restart (I 45 1)
    // takes the state of the checkpoint (ckpt_read)
    if(p->I45!=1 && p->simtime>=p->S213-1.0e-12)
    ini(p,pgc);
}

soil_stress::soil_stress(lexer *pp, fdm_nhf *dd, ghostcell *pgc, nhflow_geometry *gg) : p(pp), d(dd), geom(gg)
{
    if(p->S225<1 || p->S225_H<=0.0)
    {
        if(p->mpirank==0)
        cout<<"S 200 with NHFLOW: the soil layer below the bed S 225 H n (thickness, number of cells) is missing"<<endl;
        pgc->final(true);
    }

    layer = true;
    setup(p,pgc);

    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    zbed[col(i,j)] = d->bed(i,j);

    if(p->I45!=1 && p->simtime>=p->S213-1.0e-12)
    ini(p,pgc);
}

// the inputs of the soil model: inadmissible values stop the run with a message (before, some gave NaN, a
// division by zero or were silently ignored); questionable ones give a warning
void soil_stress::check_input(lexer *p, ghostcell *pgc)
{
    std::vector<std::string> err, warn;
    auto e = [&](const std::string &s) {err.push_back(s);};
    auto w = [&](const std::string &s) {warn.push_back(s);};

    if(p->S200!=1 && p->S200!=2)
    e("S 200 "+std::to_string(p->S200)+": 1 (quasi-static) or 2 (with the soil inertia)");
    if(p->S204_x<0.0 || p->S204_y<0.0 || p->S204_z<0.0)
    e("S 204: the hydraulic conductivities must not be negative");
    if(!(p->S205>0.0 && p->S205<1.0))
    e("S 205: the porosity must be between 0 and 1");
    if(!(p->S206>0.0 && p->S206<=1.0))
    e("S 206: the degree of saturation must be in (0, 1]");
    if(p->S207<=0.0)
    e("S 207: the bulk modulus of the pore water must be positive");
    if(p->S208==0.0 && p->S206<1.0)
    e("S 208 0 with Sr < 1: the absolute pore water pressure must be positive (or < 0 for the automatic value)");
    if(p->S209<=0.0)
    e("S 209: the grain density must be positive");
    else if(p->S209<=p->W1)
    w("S 209 <= W 1: the grains are not heavier than the water: no buoyant weight, the liquefaction potential, S 218 and S 221 have no meaning");
    if(p->S211!=1 && p->S211!=2)
    e("S 211 "+std::to_string(p->S211)+": 1 (roller) or 2 (fixed) lateral edges");
    if(p->S212<1)
    e("S 212 "+std::to_string(p->S212)+": the soil step every S 212 >= 1 flow steps");
    if(p->S214_n<1 || p->S214_tol<=0.0)
    e("S 214: MINRES needs at least one iteration and a positive tolerance");
    if(p->S217>0 && (p->S217_L<=0.0 || p->S217_T<=0.0))
    e("S 217 p0 L T: the wave length and period must be positive (before, the flow pressure was taken without a message)");
    if(p->S218<0 || p->S218>2)
    e("S 218 "+std::to_string(p->S218)+": 0, 1 (upward seepage) or 2 (both directions)");
    if(p->S218>0 && p->S10!=1)
    w("S 218 without the Exner bed (S 10 1): no effect");
    if(p->S219>0 && (p->S219_xs>=p->S219_xe || (p->j_dir==1 && p->S219_ys>=p->S219_ye) || p->S219_zs>=p->S219_ze))
    e("S 219 xs xe ys ye zs ze: each range must have its start below its end");
    if(p->S220<0 || p->S220>2)
    e("S 220 "+std::to_string(p->S220)+": 0 (automatic), 1 (per rank) or 2 (the whole soil on rank 0)");
    if(p->S221>0)
    {
        const double Dr = p->S221_Dr;
        if(p->S221_T<=0.0)
        e("S 221 T Dr: the period T must be positive (before, the residual pore pressure was silently off)");
        if(0.34*Dr+0.084<=0.0 || 0.37*Dr-0.46>=0.0)
        e("S 221 T Dr: the relative density Dr must be between 0 and 1 (alpha = 0.34 Dr + 0.084 > 0, beta = 0.37 Dr - 0.46 < 0)");
        else if(Dr<0.0 || Dr>1.0)
        w("S 221: the relative density Dr is outside 0 - 1");
    }
    if(p->S226<0.0)
    e("S 226: the time constant of the bed pressure filter must not be negative");
    if(!layer && p->S225>0)
    w("S 225 (the NHFLOW soil layer) is ignored in CFD: the soil is the region below the bed");
    if(layer && p->S219>0)
    w("S 219 with NHFLOW: the z range of the box is ignored (the soil layer is below the bed)");

    if(p->mpirank==0)
    {
        for(auto &s : warn)
        cout<<"soil: warning: "<<s<<endl;
        for(auto &s : err)
        cout<<"soil: error: "<<s<<endl;
    }
    if(!err.empty())
    {
        pgc->final(true);
    }
}

void soil_stress::setup(lexer *p, ghostcell *pgc)
{
    check_input(p,pgc);

    model = p->S200;
    knox = p->knox;
    knoy = p->knoy;
    dim3 = p->j_dir;
    comm = pgc->mpi_comm;

    if(!layer)
    {
        knoz = p->knoz;
        nbzm = p->nb5;
        nbzp = p->nb6;
        perz = p->periodic3;
        outdir = "./REEF3D_CFD_Soil";
        outname = "REEF3D-CFD-Soil";
    }
    else
    {
        // n soil cells and the row of the bed (the fluid above) on top, uniform below the bed
        knoz = p->S225 + 1;
        nbzm = nbzp = -2;
        perz = 0;
        const double dz = p->S225_H/double(p->S225);
        zn.assign(knoz+5,0.0);
        for(int k=-2;k<=knoz+2;++k)
        zn[k+2] = -p->S225_H + double(k)*dz;
        zbed.assign(size_t(knox)*knoy,0.0);
        outdir = "./REEF3D_NHFLOW_Soil";
        outname = "REEF3D-NHFLOW-Soil";
    }

    NY = knoy+2;
    NZ = knoz+2;
    N = (knox+2)*NY*NZ;

    // material: cross-anisotropic skeleton, Jeng (1997)
    Ev = p->S201;
    const double mhh = p->S202_hh;
    const double mvh = p->S202_vh;
    const double om  = p->S203_O;
    const double den = (1.0+mhh)*(1.0 - mhh - 2.0*om*mvh*mvh);

    if(den<=0.0 || Ev<=0.0 || om<=0.0)
    {
        if(p->mpirank==0)
        cout<<"S 200: the elastic constants S 201 - S 203 are not admissible (Ev > 0, Eh/Ev > 0, (1+mhh)(1-mhh-2 Eh/Ev mvh^2) > 0)"<<endl;
        pgc->final(true);
    }

    C11 = om*(1.0 - om*mvh*mvh)/den;
    C12 = om*(mhh + om*mvh*mvh)/den;
    C13 = om*mvh*(1.0+mhh)/den;
    C33 = (1.0 - mhh*mhh)/den;
    Gh  = om/(2.0*(1.0+mhh));
    Gv  = p->S203_L>0.0 ? p->S203_L : 0.5/(1.0+mvh);

    rhof = p->W1;
    grav = sqrt(p->W20*p->W20 + p->W21*p->W21 + p->W22*p->W22);
    const double gamw = rhof*grav;
    Kx = p->S204_x/gamw;
    Ky = p->S204_y/gamw;
    Kz = p->S204_z/gamw;
    rho = (1.0-p->S205)*p->S209 + p->S205*rhof;
    gsub = (1.0-p->S205)*(p->S209-rhof)*grav;
    K0 = p->S210;
    patm = 101325.0;

    // arrays
    ctype.assign(N,double(NOCELL));
    for(int c=0;c<3;++c)
    kind[c].assign(N,double(NODOF));
    X.assign(4*N,0.0);
    Xn.assign(4*N,0.0);
    Xnn.assign(4*N,0.0);
    pb.assign(N,0.0);
    pref.assign(N,0.0);
    stor.assign(N,0.0);
    hbed.assign(N,0.0);
    pbf.assign(N,0.0);
    pbv.assign(N,0.0);
    D.assign(4*N,1.0);
    post.assign(size_t(npost)*N,0.0);

    residual = p->S221>0 && p->S221_T>0.0;
    if(residual)
    {
        pr.assign(N,0.0);
        tauwin.assign(N,0.0);
        tauamp.assign(N,0.0);
    }
    const size_t nc = size_t(knox)*knoy;
    ctop.assign(nc,-1.0e30);
    cpb.assign(nc,0.0);
    cpt.assign(nc,0.0);
    cdz.assign(nc,0.0);
    cp2.assign(nc,0.0);
    cdz2.assign(nc,0.0);
    bedfac.assign(nc,1.0);

    t_last = dt = dt_old = 0.0;
    a0 = a1 = a2 = c0 = c1 = c2 = 0.0;
    nsteps = nsolve = 0;
    iter = iter_max = soilcells = 0;
    resid = soiltime = 0.0;
    printtime = 0.0;
    printcount = 0;

    if(p->mpirank==0)
    {
    cout<<(layer?"REEF3D::NHFLOW":"REEF3D::CFD")<<" soil stress model S 200 "<<model<<(model==2?" (dynamic u-p)":" (quasi-static u-p)")<<endl;
    cout<<"  Ev "<<Ev<<" Pa, C11 "<<C11<<" C12 "<<C12<<" C13 "<<C13<<" C33 "<<C33<<" G "<<Gh<<" L "<<Gv<<endl;
    cout<<"  k "<<p->S204_x<<" "<<p->S204_y<<" "<<p->S204_z<<" m/s, n "<<p->S205<<", Sr "<<p->S206<<", Kw "<<p->S207<<" Pa, start "<<p->S213<<" s"<<endl;
    if(layer)
    cout<<"  soil layer below the bed: "<<p->S225_H<<" m, "<<p->S225<<" cells"<<endl;
    if(residual)
    cout<<"  residual pore pressure: T "<<p->S221_T<<" s, Dr "<<p->S221_Dr<<endl;
    if(p->S218>0)
    cout<<"  critical Shields number from the seepage at the bed (S 218 "<<p->S218<<")"<<endl;
    if(p->S226>0.0)
    cout<<"  low-pass filter of the bed pressure, time constant "<<p->S226<<" s (S 226)"<<endl;
    }

    if(p->mpirank==0 && (p->S215>0 || p->S216>0))
    {
        mkdir(outdir.c_str(),0777);
        const std::string ln = outdir + "/" + outname + "-Solver.log";
        logfile.open(ln.c_str(), p->I45==1 ? std::ios::app : std::ios::trunc);
        if(p->I45!=1)
        logfile<<"time\tsoil_cells\tentered\tleft\tbed_pressure_min\tbed_pressure_max\tMINRES_iterations\trelative_residual"<<(residual?"\tresidual_CG_iterations":"")<<"\tsoil_time_s"<<endl;
    }

    MPI_Comm_split(comm,p->origin_i*(p->gknoy+1)+p->origin_j,p->origin_k,&colcomm);

    instance = this;
}

// all values of the owned unknowns of nb blocks finite, on all ranks
bool soil_stress::finite_state(ghostcell*, const std::vector<double> &x, int nb) const
{
    int bad = 0;
    for(int c=0;c<nb && !bad;++c)
    for(int q : own[c])
    if(!std::isfinite(x[size_t(c)*N+q]))
    {
        bad = 1;
        break;
    }
    MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm);
    return bad==0;
}

void soil_stress::step(lexer *pp, fdm *aa, ghostcell *pgc)
{
    p = pp;
    a = aa;
    step_all(p,pgc);
}

void soil_stress::step(lexer *pp, fdm_nhf *dd, ghostcell *pgc)
{
    p = pp;
    d = dd;

    // the soil layer moves with the bed
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    zbed[col(i,j)] = d->bed(i,j);

    step_all(p,pgc);
}

void soil_stress::step_all(lexer *p, ghostcell *pgc)
{
    if(!active)
    {
        if(p->simtime>=p->S213-1.0e-12)
        ini(p,pgc);
        return;
    }

    ++nsteps;
    if(nsteps%p->S212!=0)
    return;

    dt = p->simtime - t_last;
    if(dt<=0.0)
    return;

    const double starttime = pgc->timer();

    classify(p,pgc);
    bed_pressure(p,pgc);

    // the range of the bed pressure over the top faces of the soil (the solver log)
    pbmin = 1.0e300;
    pbmax = -1.0e300;
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    if(type(i,j,k)==SOIL && type(i,j,k+1)==FREE)
    {
        pbmin = std::min(pbmin,pb[id(i,j,k+1)]);
        pbmax = std::max(pbmax,pb[id(i,j,k+1)]);
    }
    MPI_Allreduce(MPI_IN_PLACE,&pbmin,1,MPI_DOUBLE,MPI_MIN,comm);
    MPI_Allreduce(MPI_IN_PLACE,&pbmax,1,MPI_DOUBLE,MPI_MAX,comm);
    if(pbmin>pbmax)
    pbmin = pbmax = 0.0;

    // time discretisation: BDF2 with variable steps, BDF1 for the first step
    if(nsolve==0)
    {
        a0 = 1.0/dt;
        a1 = -1.0/dt;
        a2 = 0.0;
        Xnn = Xn;
        dt_old = dt;
    }
    else
    {
        const double r = dt/dt_old;
        a0 = (1.0+2.0*r)/(dt*(1.0+r));
        a1 = -(1.0+r)/dt;
        a2 = r*r/(dt*(1.0+r));
    }
    c0 = 2.0/(dt*(dt+dt_old));
    c1 = -2.0/(dt*dt_old);
    c2 = 2.0/(dt_old*(dt+dt_old));

    // the start of MINRES: linear extrapolation of the two levels before (fewer iterations than the level
    // before alone); cells that entered or left the soil have the same value on all levels
    if(nsolve>=2)
    {
        const double r = dt/dt_old;
        for(size_t n=0;n<X.size();++n)
        X[n] = Xn[n] + r*(Xn[n] - Xnn[n]);
    }

    solve(p,pgc);

    // a failed solve (NaN or Inf, e.g. from a non-finite bed pressure or a singular region): the soil keeps the
    // state of the step before; three in a row stop the run (a coupled model would go on with a wrong soil)
    if(!finite_state(pgc,X,4) || !std::isfinite(resid))
    {
        X = Xn;
        ++nfail;
        if(p->mpirank==0)
        cout<<"soil: warning: the solve failed at t = "<<p->simtime<<" s (not finite), the soil keeps the state of the step before"<<endl;
        if(nfail>=3)
        {
            if(p->mpirank==0)
            cout<<"soil: error: three failed solves in a row, stop (see REEF3D_*_Soil/*-Soil-Solver.log)"<<endl;
            pgc->final(true);
        }
    }
    else
    {
        nfail = 0;
        if(iter>=p->S214_n && resid>p->S214_tol)
        {
            if(p->mpirank==0 && (nnoconv==0 || (nnoconv+1)%100==0))
            cout<<"soil: warning: MINRES did not converge in "<<p->S214_n<<" iterations at t = "<<p->simtime
                <<" s (relative residual "<<resid<<"; "<<nnoconv+1<<" times so far, S 214)"<<endl;
            ++nnoconv;
        }
    }

    Xnn = Xn;
    Xn = X;
    dt_old = dt;
    t_last = p->simtime;
    ++nsolve;

    // residual pore pressure (S 221), then the critical Shields factor of the columns (S 218, with p_r)
    if(residual || p->S218>0)
    columns(p,pgc);
    if(residual)
    {
        residual_step(p,pgc);
        if(p->S218>0)
        columns(p,pgc);
    }

    soiltime = pgc->timer() - starttime;

    if(p->mpirank==0 && logfile.is_open())
    {
        logfile<<setprecision(9)<<p->simtime<<"\t"<<soilcells<<"\t"<<n_in<<"\t"<<n_out<<"\t"<<setprecision(6)<<pbmin<<"\t"<<pbmax
               <<"\t"<<iter<<"\t"<<setprecision(3)<<resid;
        if(residual)
        logfile<<"\t"<<pr_iter;
        logfile<<"\t"<<setprecision(4)<<soiltime<<endl;
    }

    if(p->mpirank==0 && (p->count%p->P12==0))
    {
    cout<<"soil: cells "<<soilcells<<"  iter "<<iter<<"  res "<<setprecision(3)<<resid<<"  time "<<setprecision(3)<<soiltime;
    if(residual)
    cout<<"  residual iter "<<pr_iter;
    cout<<endl;
    }

    // output
    bool printnow = false;
    if(p->P30>0.0 && p->simtime>printtime)
    {
        printnow = true;
        printtime += p->P30;
    }
    if(p->P30<=0.0 && p->P20>0 && p->count%p->P20==0)
    printnow = true;

    if(p->S216>0 || (p->S215>0 && printnow))
    postprocess(p,pgc);

    if(p->S216>0 || p->S215>0)
    structure_print(p,pgc);

    if(p->S216>0)
    print_probes(p,pgc);

    if(p->S215>0 && printnow)
    print_vtu(p);
}

void soil_stress::ini(lexer *p, ghostcell *pgc)
{
    if(!layer)
    {
    // the reference of the dynamic bed pressure: the CFD pressure at the start time
    // (the fluid cells; in the bed and in solids the hydrostatic continuation of the fluid above, the
    // pressure of the bed cells of the CFD being no fluid pressure; also the reference of a cell that the
    // moving bed uncovers later)
    const bool topo = p->toporead==1 || p->S10>0;
    auto bedcell = [&](int i, int j, int k)
    {
        return (topo && a->topo(i,j,k)<0.0) || (p->solidread==1 && a->solid(i,j,k)<0.0);
    };
    std::vector<double> set(N,0.0);
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    if(!bedcell(i,j,k))
    {
        pref[id(i,j,k)] = a->press(i,j,k);
        set[id(i,j,k)] = 1.0;
    }
    for(int it=0; it<1000; ++it)
    {
        halo(pgc,pref.data());
        halo(pgc,set.data());
        int added = 0;
        for(int i=0;i<knox;++i)
        for(int j=0;j<knoy;++j)
        for(int k=knoz-1;k>=0;--k)
        if(set[id(i,j,k)]==0.0 && set[id(i,j,k+1)]>0.0)
        {
            pref[id(i,j,k)] = pref[id(i,j,k+1)] - p->W1*p->W22*DZP(k);
            set[id(i,j,k)] = 1.0;
            ++added;
        }
        if(pgc->globalisum(added)==0)
        break;
    }
    halo(pgc,pref.data());

    // storage n beta: Pw0 the absolute pore pressure, S 208 or local (atmosphere + CFD pressure)
    for(int i=-1;i<=knox;++i)
    for(int j=-1;j<=knoy;++j)
    for(int k=-1;k<=knoz;++k)
    {
        const int q = id(i,j,k);
        const double pw0 = p->S208>0.0 ? p->S208 : patm + max(pref[q],0.0);
        stor[q] = p->S205*(1.0/p->S207 + (1.0-p->S206)/pw0);
    }
    }
    else
    {
    // NHFLOW: the pressure at the bed at the start time in the row of the bed; the storage with the
    // hydrostatic pore pressure below it
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    {
        const double pbed = p->nb5==-2 ? rhof*grav*d->WL(i,j) + d->P[(i-p->imin)*p->jmax*p->kmaxF + (j-p->jmin)*p->kmaxF - p->kmin] : 0.0;
        for(int k=0;k<knoz;++k)
        {
            const int q = id(i,j,k);
            pref[q] = pbed;
            const double depth = k<knoz-1 ? -0.5*(zn[k+2]+zn[k+3]) : 0.0;
            const double pw0 = p->S208>0.0 ? p->S208 : patm + max(pbed,0.0) + rhof*grav*depth;
            stor[q] = p->S205*(1.0/p->S207 + (1.0-p->S206)/pw0);
        }
    }
    halo(pgc,pref.data());
    halo(pgc,stor.data());
    }

    classify(p,pgc);
    bed_pressure(p,pgc);

    t_last = p->simtime;
    win_t0 = p->simtime;
    active = true;
    printtime = p->simtime + (p->S215>0 && p->P30>0.0 ? p->P30 : 0.0);

    if(p->mpirank==0)
    cout<<"soil: start at "<<p->simtime<<" s, soil cells "<<soilcells<<endl;

    open_probes(p);

    if(p->S215>0)
    {
        postprocess(p,pgc);
        print_vtu(p);
    }
}

// the probe file: a new one with its header, on a restart (I 45 1) the one of the run continued
void soil_stress::open_probes(lexer *p)
{
    if(p->S216<=0 || p->mpirank!=0 || probefile.is_open())
    return;

    const string name = outdir + "/" + outname + "-Probe.dat";
    if(!reefckpt_open(probefile,name.c_str(),p->I45))
    return;

    probefile<<(layer?"REEF3D::NHFLOW":"REEF3D::CFD")<<" soil stress probes: excess pore pressure p (Pa), displacement ux uy uz (m), liquefaction potential LP";
    if(residual)
    probefile<<", residual pore pressure pr (Pa)";
    probefile<<endl;
    for(int n=0;n<p->S216;++n)
    probefile<<"probe "<<n+1<<"  x "<<p->S216_x[n]<<"  y "<<p->S216_y[n]<<"  z "<<p->S216_z[n]<<endl;
    probefile<<endl<<"time";
    for(int n=0;n<p->S216;++n)
    {
    probefile<<"\tp_"<<n+1<<"\tux_"<<n+1<<"\tuy_"<<n+1<<"\tuz_"<<n+1<<"\tLP_"<<n+1;
    if(residual)
    probefile<<"\tpr_"<<n+1;
    }
    probefile<<endl;
}

bool soil_stress::inbox(int i, int j, int k) const
{
    if(p->S219<=0)
    return true;

    const double x = p->XP[i+p->marge];
    const double y = p->YP[j+p->marge];
    if(x<p->S219_xs || x>p->S219_xe)
    return false;
    if(dim3 && (y<p->S219_ys || y>p->S219_ye))
    return false;
    if(!layer)
    {
        const double z = p->ZP[k+p->marge];
        if(z<p->S219_zs || z>p->S219_ze)
        return false;
    }
    return true;
}

void soil_stress::classify(lexer *p, ghostcell *pgc)
{
    const bool topo = p->toporead==1 || p->S10>0;
    const int lateral = p->S211==2 ? WALL : ROLLER;

    // the region of the step before (cells entering the soil)
    const std::vector<double> ctype_old = ctype;
    const std::vector<double> kind_old[3] = {kind[0],kind[1],kind[2]};

    // NHFLOW: a rank above the bottom of the grid has no soil
    const bool none = layer && p->nb5!=-2;

    if(layer && !none)
    embedded(p);

    // the cells of the rank
    soilcells = 0;
    for(int i=-1;i<=knox;++i)
    for(int j=-1;j<=knoy;++j)
    for(int k=-1;k<=knoz;++k)
    {
        const bool inside = i>=0 && i<knox && j>=0 && j<knoy && k>=0 && k<knoz;
        int t = NOCELL;

        if(none)
        t = NOCELL;
        else if(inside)
        {
            if(layer)
            {
                if(embed[id(i,j,k)])
                t = WALL;
                else if(k==knoz-1)
                t = FREE;
                else if(!inbox(i,j,k))
                t = lateral==WALL ? WALL : ROLLER;
                else
                {
                t = SOIL;
                ++soilcells;
                }
            }
            else if(p->solidread==1 && a->solid(i,j,k)<0.0)
            t = WALL;
            else if(topo && a->topo(i,j,k)<0.0)
            {
                // outside the soil box (S 219): rigid below it, rollers beside it
                if(!inbox(i,j,k))
                t = p->ZP[k+p->marge]<p->S219_zs ? WALL : ROLLER;
                else
                {
                t = SOIL;
                ++soilcells;
                }
            }
            else
            t = FREE;
        }
        else
        {
            // outside the domain: bottom fixed, lateral S 211, top free
            // (serial periodic directions, periodic 1, are filled by the halo)
            const bool xout = p->periodic1!=1 && ((i<0 && p->nb1==-2) || (i>=knox && p->nb4==-2));
            const bool yout = dim3 && p->periodic2!=1 && ((j<0 && p->nb3==-2) || (j>=knoy && p->nb2==-2));
            const bool zlow = perz!=1 && k<0 && nbzm==-2;
            const bool zup  = perz!=1 && k>=knoz && nbzp==-2;

            if(zlow)
            t = WALL;
            else if(xout || yout)
            t = lateral;
            else if(zup)
            t = FREE;
        }
        ctype[id(i,j,k)] = double(t);
    }
    auto sync = [&]()
    {
        halo(pgc,ctype.data());

        // 2D: the cells of the side rows are those of the row
        if(!dim3)
        for(int i=-1;i<=knox;++i)
        for(int k=-1;k<=knoz;++k)
        ctype[id(i,-1,k)] = ctype[id(i,1,k)] = ctype[id(i,0,k)];
    };
    sync();

    // the soil region must not have mechanisms: (1) cells with fluid on both sides in a direction (one cell
    // wide or thick, a cell of a staircase bed sticking out) have no shear connection to their neighbours
    // (the edges on a free face carry no shear): they go to the fluid side, repeatedly; (2) soil not connected
    // through faces to a wall (bottom, solid) would float: likewise. Such cells are bed cells without soil
    // stress, their bed pressure that of the fluid above (bed_pressure)
    for(int it=0; it<1000; ++it)
    {
        int thin = 0;
        for(int i=0;i<knox;++i)
        for(int j=0;j<knoy;++j)
        for(int k=0;k<knoz;++k)
        if(type(i,j,k)==SOIL)
        if((type(i-1,j,k)==FREE && type(i+1,j,k)==FREE) || (type(i,j,k-1)==FREE && type(i,j,k+1)==FREE)
        || (dim3 && type(i,j-1,k)==FREE && type(i,j+1,k)==FREE))
        {
            ctype[id(i,j,k)] = double(FREE);
            ++thin;
        }
        sync();
        if(pgc->globalisum(thin)==0)
        break;
    }

    std::vector<double> anchor(N,0.0);
    std::vector<int> queue;
    static const int nbx[6] = {-1,1,0,0,0,0};
    static const int nby[6] = {0,0,-1,1,0,0};
    static const int nbz[6] = {0,0,0,0,-1,1};
    int anchored_last = -1;

    for(int it=0; it<1000; ++it)
    {
        queue.clear();
        for(int i=0;i<knox;++i)
        for(int j=0;j<knoy;++j)
        for(int k=0;k<knoz;++k)
        if(type(i,j,k)==SOIL && anchor[id(i,j,k)]==0.0)
        for(int dir=0;dir<6;++dir)
        {
            if(!dim3 && (dir==2 || dir==3))
            continue;
            const int ii=i+nbx[dir], jj=j+nby[dir], kk=k+nbz[dir];
            if(type(ii,jj,kk)==WALL || (type(ii,jj,kk)==SOIL && anchor[id(ii,jj,kk)]>0.0))
            {
                anchor[id(i,j,k)] = 1.0;
                queue.push_back(id(i,j,k));
                break;
            }
        }

        // through the soil of the rank
        for(size_t n=0; n<queue.size(); ++n)
        {
            const int q = queue[n];
            const int i = q/(NY*NZ) - 1, j = (q/NZ)%NY - 1, k = q%NZ - 1;
            for(int dir=0;dir<6;++dir)
            {
                if(!dim3 && (dir==2 || dir==3))
                continue;
                const int ii=i+nbx[dir], jj=j+nby[dir], kk=k+nbz[dir];
                if(ii<0 || ii>=knox || jj<0 || jj>=knoy || kk<0 || kk>=knoz)
                continue;
                const int qq = id(ii,jj,kk);
                if(int(ctype[qq])==SOIL && anchor[qq]==0.0)
                {
                    anchor[qq] = 1.0;
                    queue.push_back(qq);
                }
            }
        }

        halo(pgc,anchor.data());
        if(!dim3)
        for(int i=-1;i<=knox;++i)
        for(int k=-1;k<=knoz;++k)
        anchor[id(i,-1,k)] = anchor[id(i,1,k)] = anchor[id(i,0,k)];

        int count = 0;
        for(int i=0;i<knox;++i)
        for(int j=0;j<knoy;++j)
        for(int k=0;k<knoz;++k)
        if(anchor[id(i,j,k)]>0.0)
        ++count;
        count = pgc->globalisum(count);
        if(count==anchored_last)
        break;
        anchored_last = count;
    }

    soilcells = 0;
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    if(type(i,j,k)==SOIL)
    {
        if(anchor[id(i,j,k)]>0.0)
        ++soilcells;
        else
        ctype[id(i,j,k)] = double(FREE);
    }
    sync();

    soilcells = int(pgc->globalsum(double(soilcells)));

    // CFD: the distance from the centre of a top soil cell to the bed (topo = 0), where p = p_b in the flow:
    // the bed condition at the bed level instead of the top face, so that it moves continuously while the bed
    // moves through the cell (with the face it jumped by a cell when a cell entered or left the soil). At
    // least a tenth of the cell; the half cell where the bed is at the face (within round-off), or where the
    // cell above is not fluid by its level set (a bed cell taken out of the region)
    std::fill(hbed.begin(),hbed.end(),0.0);
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    if(type(i,j,k)==SOIL && type(i,j,k+1)==FREE)
    {
        const double half = 0.5*DZN(k);
        double h = half;
        if(!layer && topo && k+1<knoz && a->topo(i,j,k+1)>=0.0)
        {
            h = -a->topo(i,j,k);
            if(fabs(h-half)<1.0e-9*DZN(k))
            h = half;
            h = std::min(std::max(h,0.1*DZN(k)),DZP(k));
        }
        hbed[id(i,j,k)] = h;
    }

    // dof kinds of the faces
    auto facekind = [&](int ta, int tb) -> int
    {
        if(ta==SOIL && tb==SOIL)
        return UNK;
        if((ta==SOIL && tb==FREE) || (ta==FREE && tb==SOIL))
        return UNK;
        if(ta==SOIL || tb==SOIL)
        return ZERO;
        return NODOF;
    };

    for(int c=0;c<3;++c)
    {
        std::fill(kind[c].begin(),kind[c].end(),double(NODOF));
        if(c==1 && !dim3)
        continue;

        for(int i=-1;i<=knox;++i)
        for(int j=-1;j<=knoy;++j)
        for(int k=-1;k<=knoz;++k)
        {
            int i2=i, j2=j, k2=k;
            if(c==0) ++i2;
            if(c==1) ++j2;
            if(c==2) ++k2;
            if(i2>knox || j2>knoy || k2>knoz)
            continue;
            kind[c][id(i,j,k)] = double(facekind(type(i,j,k),type(i2,j2,k2)));
        }
        halo(pgc,kind[c].data());
    }

    // owned unknowns
    for(int c=0;c<4;++c)
    own[c].clear();

    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    {
        const int q = id(i,j,k);
        for(int c=0;c<3;++c)
        if(int(kind[c][q])==UNK)
        own[c].push_back(q);

        if(int(ctype[q])==SOIL)
        own[3].push_back(q);
    }

    // cells that entered and left the soil in this step (the solver log)
    int io[2] = {0,0};
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    {
        const int q = id(i,j,k);
        const bool now = int(ctype[q])==SOIL, before = int(ctype_old[q])==SOIL;
        io[0] += now && !before;
        io[1] += before && !now;
    }
    MPI_Allreduce(MPI_IN_PLACE,io,2,MPI_INT,MPI_SUM,comm);
    n_in = io[0];
    n_out = io[1];

    // cells entering the soil (a moving bed): the pore pressure of the fluid cell, the faces without strain
    if(active)
    enter(ctype_old,kind_old);

    // values without unknowns are zero
    for(int q=0;q<N;++q)
    {
        for(int c=0;c<3;++c)
        if(int(kind[c][q])!=UNK)
        X[c*N+q] = Xn[c*N+q] = Xnn[c*N+q] = 0.0;

        if(int(ctype[q])!=SOIL)
        {
            X[3*N+q] = Xn[3*N+q] = Xnn[3*N+q] = 0.0;
            if(residual)
            pr[q] = tauwin[q] = tauamp[q] = 0.0;
        }
    }
}

// a cell entering the soil was a fluid cell (deposition) or a cell outside the region: it starts with the pore
// pressure it had as a fluid cell (the bed pressure of the step before), and its new faces take the
// displacement of the face across the cell that was there (no strain in the new cell, no jump of stress); the
// same for the time levels n and n-1 (no velocity)
void soil_stress::enter(const std::vector<double> &ctype_old, const std::vector<double> *kind_old)
{
    int count = 0;
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    if(type(i,j,k)==SOIL && int(ctype_old[id(i,j,k)])!=SOIL)
    ++count;

    MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_INT,MPI_SUM,comm);
    if(count==0)
    return;

    auto isnew = [&](int q) {return int(ctype[q])==SOIL && int(ctype_old[q])!=SOIL;};

    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    {
        const int q = id(i,j,k);

        if(isnew(q) && int(ctype_old[q])==FREE)
        X[3*N+q] = Xn[3*N+q] = Xnn[3*N+q] = pb[q];

        for(int c=0;c<3;++c)
        {
            if(int(kind[c][q])!=UNK || int(kind_old[c][q])==UNK)
            continue;

            const int e = c==0 ? NY*NZ : (c==1 ? NZ : 1);
            int qo = -1;
            if(isnew(q+e))
            qo = q+e;
            else if(isnew(q))
            qo = q-e;

            const double val  = qo>=0 && int(kind_old[c][qo])==UNK ? X[c*N+qo] : 0.0;
            const double valn = qo>=0 && int(kind_old[c][qo])==UNK ? Xn[c*N+qo] : 0.0;
            const double valnn= qo>=0 && int(kind_old[c][qo])==UNK ? Xnn[c*N+qo] : 0.0;
            X[c*N+q] = val;
            Xn[c*N+q] = valn;
            Xnn[c*N+q] = valnn;
        }
    }

    halo_all(nullptr,X);
    halo_all(nullptr,Xn);
    halo_all(nullptr,Xnn);
}



void soil_stress::bed_pressure(lexer *p, ghostcell *pgc)
{
    // the pore pressure at the bed: the dynamic pressure of the fluid cells, or S 217 p0 cos(kx - wt)
    const double t = p->simtime;
    const bool wave = p->S217>0 && p->S217_L>0.0 && p->S217_T>0.0;
    const double pi = 3.14159265358979323846;
    const double wk = wave ? 2.0*pi/p->S217_L : 0.0;
    const double ww = wave ? 2.0*pi/p->S217_T : 0.0;

    std::fill(pb.begin(),pb.end(),0.0);

    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    if(type(i,j,k)==FREE)
    {
        const int q = id(i,j,k);
        if(wave)
        pb[q] = p->S217_p0*cos(wk*p->XP[i+p->marge] - ww*t);
        else if(layer)
        {
            // NHFLOW: hydrostatic and non-hydrostatic pressure at the bed (the lowest face of the column)
            const double pbed = rhof*grav*d->WL(i,j) + d->P[(i-p->imin)*p->jmax*p->kmaxF + (j-p->jmin)*p->kmaxF - p->kmin];
            pb[q] = pbed - pref[q];
        }
        else
        {
            // a bed cell taken out of the soil region (classify) or a solid: the first fluid cell above
            int kk = k;
            while(kk<knoz && (a->topo(i,j,kk)<0.0 || (p->solidread==1 && a->solid(i,j,kk)<0.0)))
            ++kk;
            pb[q] = a->press(i,j,kk) - pref[id(i,j,kk)];
        }
    }

    // a flow pressure that is not finite (a diverging flow, an uninitialised dry cell): 0 at the bed of that
    // cell, with a warning, instead of a soil that fails with it
    int nbad = 0;
    for(int i=0;i<knox;++i)
    for(int j=0;j<knoy;++j)
    for(int k=0;k<knoz;++k)
    if(!std::isfinite(pb[id(i,j,k)]))
    {
        pb[id(i,j,k)] = 0.0;
        ++nbad;
    }
    MPI_Allreduce(MPI_IN_PLACE,&nbad,1,MPI_INT,MPI_SUM,comm);
    if(nbad>0)
    {
        if(p->mpirank==0 && (nbadbed==0 || (nbadbed+1)%100==0))
        cout<<"soil: warning: "<<nbad<<" bed pressures not finite at t = "<<p->simtime<<" s, set to 0 ("<<nbadbed+1<<" steps so far)"<<endl;
        ++nbadbed;
    }

    // S 226 tau: low-pass filter of the bed pressure, pf += (p_b - pf) dt/(tau + dt), per fluid cell; a cell that
    // was not a fluid cell in the step before starts unfiltered. It removes the pressure transients of one or
    // two steps that the CFD has where the bed moves through a cell (the soil responds to them as to a load);
    // tau well below the period of the loading (the amplitude is damped by 1/sqrt(1 + (w tau)^2))
    if(p->S226>0.0)
    {
        const double fr = (active && dt>0.0) ? dt/(p->S226+dt) : 1.0;
        for(int i=0;i<knox;++i)
        for(int j=0;j<knoy;++j)
        for(int k=0;k<knoz;++k)
        {
            const int q = id(i,j,k);
            if(type(i,j,k)!=FREE)
            {
                pbv[q] = 0.0;
                continue;
            }
            pbf[q] = pbv[q]>0.5 ? pbf[q] + fr*(pb[q] - pbf[q]) : pb[q];
            pbv[q] = 1.0;
            pb[q] = pbf[q];
        }
    }

    halo(pgc,pb.data());

    if(!dim3)
    for(int i=-1;i<=knox;++i)
    for(int k=-1;k<=knoz;++k)
    pb[id(i,-1,k)] = pb[id(i,1,k)] = pb[id(i,0,k)];
}

// one-layer halo with edges and corners: x, then y, then z, each with the halo of the directions before
void soil_stress::halo(ghostcell *pgc, double *f)
{
    (void)pgc;
    std::vector<double> sbuf, rbuf;

    auto exchange = [&](int dir)
    {
        int nbm, nbp, nm, per;
        if(dir==0) {nbm=p->nb1; nbp=p->nb4; nm=knox; per=p->periodic1;}
        else if(dir==1) {nbm=p->nb3; nbp=p->nb2; nm=knoy; per=p->periodic2;}
        else {nbm=nbzm; nbp=nbzp; nm=knoz; per=perz;}

        const int rm = nbm==-2 ? MPI_PROC_NULL : nbm;
        const int rp = nbp==-2 ? MPI_PROC_NULL : nbp;

        // the plane: the two other directions with their halo
        const int n1 = dir==0 ? knoy+2 : knox+2;
        const int n2 = dir==2 ? knoy+2 : knoz+2;
        sbuf.resize(n1*n2);
        rbuf.resize(n1*n2);

        auto index = [&](int l, int m1, int m2) -> int
        {
            if(dir==0) return id(l,m1-1,m2-1);
            if(dir==1) return id(m1-1,l,m2-1);
            return id(m1-1,m2-1,l);
        };

        // serial periodic direction (periodic 1, one rank across): the copy of the own layers
        if(per==1 && nbm==-2 && nbp==-2)
        {
            for(int m1=0;m1<n1;++m1)
            for(int m2=0;m2<n2;++m2)
            {
                f[index(nm,m1,m2)] = f[index(0,m1,m2)];
                f[index(-1,m1,m2)] = f[index(nm-1,m1,m2)];
            }
            return;
        }

        // to the minus side, from the plus side
        for(int m1=0;m1<n1;++m1)
        for(int m2=0;m2<n2;++m2)
        sbuf[m1*n2+m2] = f[index(0,m1,m2)];
        MPI_Sendrecv(sbuf.data(),n1*n2,MPI_DOUBLE,rm,710+dir,rbuf.data(),n1*n2,MPI_DOUBLE,rp,710+dir,comm,MPI_STATUS_IGNORE);
        if(rp!=MPI_PROC_NULL)
        for(int m1=0;m1<n1;++m1)
        for(int m2=0;m2<n2;++m2)
        f[index(nm,m1,m2)] = rbuf[m1*n2+m2];

        // to the plus side, from the minus side
        for(int m1=0;m1<n1;++m1)
        for(int m2=0;m2<n2;++m2)
        sbuf[m1*n2+m2] = f[index(nm-1,m1,m2)];
        MPI_Sendrecv(sbuf.data(),n1*n2,MPI_DOUBLE,rp,720+dir,rbuf.data(),n1*n2,MPI_DOUBLE,rm,720+dir,comm,MPI_STATUS_IGNORE);
        if(rm!=MPI_PROC_NULL)
        for(int m1=0;m1<n1;++m1)
        for(int m2=0;m2<n2;++m2)
        f[index(-1,m1,m2)] = rbuf[m1*n2+m2];
    };

    exchange(0);
    if(dim3)
    exchange(1);
    exchange(2);
}

void soil_stress::halo_all(ghostcell *pgc, std::vector<double> &x)
{
    for(int c=0;c<4;++c)
    if(c!=1 || dim3)
    halo(pgc,x.data()+size_t(c)*N);
}
