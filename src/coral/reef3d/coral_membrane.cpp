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

#include"coral/reef3d/coral_membrane.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice.h"
#include"coral/reef3d/coral_iqn_ils.h"
#include"nhflow_thinbody.h"
#include"reefckpt.h"
#include<mpi.h>
#include<sys/stat.h>
#include<fstream>
#include<iostream>
#include<iomanip>
#include<algorithm>
#include<cmath>

coral_membrane::coral_membrane(int num, const coral_membrane_param &mp) : nMem(num), prm(mp), Afloor(0.0),
                           Kn(0.0), Kt(0.0), Fx(0.0), Fy(0.0), Fz(0.0), Fzfloor(0.0), Qleak(0.0), urelmax(0.0), dh(0.0), etaref(0.0),
                           printtime(0.0), printcount(0), outdir("./REEF3D_NHFLOW_Membrane"), vtpdir("./REEF3D_NHFLOW_Membrane_VTP")
{
}

coral_membrane::~coral_membrane()
{
    delete pqn_;
}

void coral_membrane::initialize_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    pg_ = pgc;
    
    if(p->A520!=1 && p->A520!=2)
    {
        if(p->mpirank==0)
        cout<<"\n!!! X 330 membrane: requires the non-hydrostatic pressure scheme A 520 1 or A 520 2 !!!\n"<<endl;
        MPI_Abort(pgc->mpi_comm,1);
    }

    check(p,d,pgc);
    
    if(prm.structure>0 && p->X10==0 && prm.structure==1)
    {
        if(p->mpirank==0)
        cout<<"Membrane "<<nMem<<": structure rigid without floating body (X 10), the membrane stays in place"<<endl;
    }
    
    // default coupling of a flexible membrane: iterated. The staggered scheme gives the fabric an extra inertia
    // ~ rho R_n dt per area, so its dynamics depend on the time step (mobility sharp: the added mass addedmass); it stays
    // available as 'coupling staggered'
    if(prm.coupling<0)
    prm.coupling = prm.structure==2 && prm.link!=1 ? 1 : 0;
    
    if(prm.coupling==1 && prm.structure!=2 && p->mpirank==0)
    cout<<"Membrane "<<nMem<<": coupling iterated applies to flexible membranes only, ignored"<<endl;
    
    if(prm.structure==2 && p->X10==1 && prm.coupling==0 && p->mpirank==0)
    cout<<"Membrane "<<nMem<<": WARNING flexible membrane on a freely floating body (X 10 1): the collar coupling is "
        <<"implicit, but the flexible membrane follows the fluid only with an extra inertia ~ rho R_n dt per area "
        <<"(implicit porous coupling); in waves the collar is held by the bag and surge was unstable in the tests. "
        <<"Use coupling iterated, a prescribed collar motion (X 10 2) or structure rigid"<<endl;
    
    // tangential resistance: a moving membrane carries the fluid of its layer along (the Poisson mobility beta is
    // isotropic, so the layer can not be moved tangentially by pressure); a fixed one only blocks the normal flow
    // link mode: the pressure moves the layer fluid along the membrane, no tangential resistance by default
    if(prm.Rt<0.0)
    prm.Rt = (moving() && prm.link==0) ? prm.Rn : 0.0;
    
    if(prm.link==1 && iterated())
    {
        if(p->mpirank==0)
        cout<<"\n!!! X 330 membrane "<<nMem<<": mobility link with coupling iterated is not implemented, use coupling staggered !!!\n"<<endl;
        MPI_Abort(pgc->mpi_comm,1);
    }
    
    // defaults of the iterated coupling
    if(prm.crobin<0.0)
    prm.crobin = prm.link==2 ? 0.5 : 16.0;
    
    if(prm.crtol<0.0)
    prm.crtol = prm.link==2 ? 5.0e-2 : 1.0e-3;
    
    if(prm.catol<0.0)
    prm.catol = prm.link==2 ? 1.0e-2 : 1.0e-5;
    
    // sharp mode: the blocked links carry the membrane alone (no layer forcing), leakage (dp/rho)/R_n
    if(prm.link==2)
    {
        if(p->A520!=1)
        {
            if(p->mpirank==0)
            cout<<"\n!!! X 330 membrane "<<nMem<<": mobility sharp needs the pressure scheme A 520 1 !!!\n"<<endl;
            MPI_Abort(pgc->mpi_comm,1);
        }
        
        // a flexible membrane gets its loads from the pressure jumps alone, without the implicit damping of a layer.
        // Staggered coupling with an added mass in the structure step (advance_structure): the light fabric is
        // integrated with the inertia m + m_a against the load of the last fluid step (added-mass instability of the
        // explicit coupling for m_a = 0)
        if(prm.structure==2)
        {
            if(prm.ma<0.0)
            {
                // the water around the bag (L) and the inner water column above the floor (H): the floor of a closed
                // bag carries the inner water (Strand et al. cage: m_a = 2 rho (0.38 + 0.6) m; 2 rho R alone oscillated
                // up at the floor with a growth factor of -1.45 per step, i.e. an added mass of ~1100 kg/m^2)
                const double L = prm.shape>=2 ? prm.R : 0.5*(p->j_dir==1 ? MIN(prm.x1-prm.x0,prm.y1-prm.y0) : prm.x1-prm.x0);
                const double H = MAX(0.0, p->wd - prm.zb);
                prm.ma = 2.0*p->W1*(L + H);
            }
            
            if(prm.smooth<0)
            prm.smooth = 2;
            
            if(p->mpirank==0 && iterated())
            cout<<"Membrane "<<nMem<<": mobility sharp, flexible: iterated coupling (Robin matrix "<<prm.crobin*prm.ma<<" kg/m^2 / dt)"
                <<", geometry of the fluid smoothed with "<<prm.smooth<<" passes"<<endl;
            
            if(p->mpirank==0 && !iterated())
            cout<<"Membrane "<<nMem<<": mobility sharp, flexible: staggered coupling with an added mass of "<<prm.ma<<" kg/m^2"
                <<", geometry of the fluid smoothed with "<<prm.smooth<<" passes"<<endl;
        }
        
        if(prm.structure==1 && p->mpirank==0)
        cout<<"Membrane "<<nMem<<": WARNING mobility sharp with a moving rigid membrane is not validated"<<endl;
        
        if(!prm.Rngiven)
        prm.Rn = 1.0e5;
    }
    
    // floorpressure 3 matches the discrete free-surface ramp in grid coordinates, a moving membrane uses 0
    if(prm.floorp<0)
    prm.floorp = moving() ? 0 : 3;
    
    if(moving() && prm.floorp!=0)
    {
        if(p->mpirank==0)
        cout<<"Membrane "<<nMem<<": floorpressure "<<prm.floorp<<" needs a fixed membrane, using floorpressure 0"<<endl;
        
        prm.floorp=0;
    }

    if(p->B60>0 && p->A511==1 && p->mpirank==0)
    cout<<"Membrane "<<nMem<<": WARNING inflow with the HLL flux (A 511 1): in a current HLL smears the shear at the membrane "
        <<"layer and the drag comes out several times too high, use HLLC (A 511 2)"<<endl;
    
    if(prm.shape>=2 && p->j_dir==0)
    {
        if(p->mpirank==0)
        cout<<"\n!!! X 330 membrane: cylinder bag in a 2D simulation, use a box bag !!!\n"<<endl;
        MPI_Abort(pgc->mpi_comm,1);
    }

    // default layer half width: 1.5 times the largest cell size in any direction,
    // so that the layer is at least ~3 cells thick across walls (dx) and floor (sigma layers)
    double dmax, hmin, hhmax;
    cell_sizes(p,d,pgc,dmax,hmin,hhmax);

    delta = prm.delta>0.0 ? prm.delta : 1.5*dmax;

    // triangle size: fixed membrane the smallest cell size (geometry), moving membrane the largest, so that every
    // node of the structure receives loads from the cells of the layer
    // strong coupling: elements as large as the coupling layer (1.5 delta); shorter structural modes are not seen by the
    // smeared layer, are nearly free and make the coupled fixed point slow to converge (3D: 7 instead of > 100 iterations)
    // mobility sharp, moving: the largest horizontal cell size (the loads come from the links between cell centres)
    if(prm.h>0.0 && moving() && prm.link==2 && (prm.h<0.5*hhmax || prm.h>2.5*hhmax) && p->mpirank==0)
    cout<<"Membrane "<<nMem<<": WARNING mesh "<<prm.h<<" m: the panels of a moving sharp membrane should be about as large as the cells ("<<hhmax<<" m)"<<endl;
    
    if(prm.h<=0.0)
    prm.h = (iterated() && prm.link!=2) ? 1.5*delta : (moving() ? (prm.link==2 ? hhmax : dmax) : hmin);
    
    // hysteresis of the sides of a moving sharp membrane
    hyst_ = 0.02*hmin;

    // link mode: the map has to reach the end points of every link that crosses the membrane
    rmap_ = prm.link>=1 ? MAX(delta, 1.01*dmax) : delta;
    
    // the integral of the indicator across the layer is 1.5 delta (plateau delta, two tapers delta/4)
    Kn = prm.Rn/(1.5*delta);
    Kt = prm.Rt/(1.5*delta);

    mesh(p);
    
    tn0_ = tn_;
    
    // filling level: the water missing from the full bag (below the still water level) is taken from the inner level
    if(prm.filling>0.0)
    prm.fill = -(1.0-prm.filling)*MAX(0.0, p->wd - zbag());
    
    // drain: start full, pump the missing water out over the drain time (quasi-static deflation of a flexible bag)
    if(prm.filling>0.0 && prm.drain>0.0)
    {
        dVdrain_ = -prm.fill*Abag(p);
        prm.fill = 0.0;
    }
    
    wp_ = {prm.link, prm.Rn, prm.smooth, moving(), iterated(), prm.h, prm.crobin*prm.ma};
    
    if(prm.structure!=2)
    wp_.smooth = 0;
    
    ini_structure(p,pgc);
    
    if(prm.link>=1)
    link_ini(p);

    cell_centres(p);

    tf_.assign(3*tri_.size(),0.0);
    nf_.assign(3*x_.size(),0.0);
    zf_.assign(p->imax*p->jmax,prm.zb);
    zfx_.assign(p->imax*p->jmax,0.0);
    zfy_.assign(p->imax*p->jmax,0.0);
    
    floor_geometry(p);

    if(p->mpirank==0)
    {
        mkdir(outdir.c_str(),0777);
        

        cout<<"Membrane "<<nMem<<" ("<<prm.name<<"): "<<(prm.shape==1?"box":(prm.shape==2?"cylinder":"cylinder on a cone"))<<", "<<tri_.size()<<" triangles, "
            <<"delta = "<<delta<<" m, R_n = "<<prm.Rn<<" m/s (K_n = "<<Kn<<" 1/s), R_t = "<<prm.Rt<<" m/s, "
            <<"floor area = "<<Afloor<<" m^2, fill = "<<prm.fill<<" m"
            <<(prm.filling>0.0 ? " (filling "+to_string(prm.filling)+" of "+to_string(Abag(p)*MAX(0.0,p->wd-zbag()))+" m^3"
              +(prm.drain>0.0 ? ", "+to_string(dVdrain_)+" m^3 pumped out over "+to_string(prm.drain)+" s" : string(""))+")" : string(""))
            <<", floorpressure "<<prm.floorp
            <<", projections "<<prm.projections<<(prm.poisson==1?"":", Poisson mobility OFF")<<endl;
        
        const char *sname[3] = {"fixed","rigid","flexible"};
        cout<<"Membrane "<<nMem<<": structure "<<sname[prm.structure]<<", "<<x_.size()<<" nodes";
        
        if(prm.structure==2)
        {
            int na=0;
            for(size_t q=0; q<att_.size(); ++q)
            na += att_[q];
            
            cout<<", "<<edge_.size()<<" edges, "<<na<<" attached nodes, mass "<<prm.mA<<" kg/m^2, density "<<prm.rhom
                <<" kg/m^3, E t = "<<prm.EA<<" N/m, damping "<<prm.zeta<<", sinker "<<prm.sinker<<" N/m";
        }
        cout<<endl;

        if(delta < 1.5*dmax && prm.link==0)
        cout<<"Membrane "<<nMem<<": delta < 1.5 max(dx,dy,dz) - the smeared layer may leave gaps between cells"<<endl;
        
        if(prm.link==1)
        cout<<"Membrane "<<nMem<<": mobility link (porous-jump mobility on the links crossing the membrane, R_t = "<<prm.Rt<<")"
            <<", map radius "<<rmap_<<" m"<<endl;
        
        if(prm.link==2)
        cout<<"Membrane "<<nMem<<": mobility sharp (blocked links with wall fluxes, no layer forcing, R_n = "<<prm.Rn<<" m/s)"
            <<", map radius "<<rmap_<<" m"<<endl;

        // a restart (I 45 1) goes on behind the checkpoint
        ofstream ts;
        if(reefckpt_open(ts,(outdir+"/REEF3D_NHFLOW_Membrane_"+to_string(nMem)+".dat").c_str(),p->I45))
        {
        ts<<"# membrane "<<nMem<<" "<<prm.name<<"  delta "<<delta<<"  Rn "<<prm.Rn<<"  Rt "<<prm.Rt<<"  Afloor "<<Afloor<<"\n";
        ts<<"# time  eta_in  eta_out  dh  Q_leak[m3/s]  Fx  Fy  Fz  Fz_floor  Fz_floor_hydrostatic(-rho g dh A)  max|u_n,rel|_layer  max|U|  water_volume"
            <<"  Fx_body  Fy_body  Fz_body  floor_z_mean  floor_z_min  max|u_node|  max_tension[N/m]"
            <<(iterated() ? "  coupling_iterations  coupling_residual" : "")
            <<(prm.link==2 ? "  water_volume_inside" : "")
            <<(prm.link==2 && iterated() ? "  Fx_grid  Fy_grid  Fz_grid" : "");
        
        if(collar())
        {
            ts<<"  collar_x  collar_y  collar_z  collar_zmin  collar_zmax  collar_Mbend_max[Nm]  collar_Naxial_max[N]";
            for(size_t m=0; m<prm.moor.size(); ++m)
            ts<<"  T_mooring"<<m;
        }
        ts<<"\n";
        }
        ts.close();
    }
}

void coral_membrane::check(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // membrane.dat against itself and against the grid
    const bool d3 = p->j_dir==1;
    const string head = "membrane.dat: ";
    
    if(prm.shape==1 && (prm.x1<=prm.x0 || (d3 && prm.y1<=prm.y0) || prm.zt<=prm.zb))
    stop(p,head+"a box needs x0 < x1, y0 < y1 and z_bottom < z_top");
    
    if(prm.shape>=2 && (prm.R<=0.0 || prm.zt<=prm.zb))
    stop(p,head+"a cylinder needs R > 0 and z_bottom < z_top");
    
    if(prm.fill<0.0 && prm.filling<=0.0 && prm.fill <= prm.zb - p->wd)
    stop(p,head+"fill "+to_string(prm.fill)+" m puts the inner level below the floor of the bag");
    
    if(prm.collar==1 && prm.structure!=2)
    stop(p,head+"collar needs structure flexible (a rigid bag: a floating body, X 10 1)");
    
    if(!prm.moor.empty() && prm.collar==0)
    stop(p,head+"mooring needs a collar, the springs are fixed to it");
    
    if(prm.structure==2 && prm.collar==0 && prm.zattach>prm.zt + 1.0e-6*(prm.zt-prm.zb))
    stop(p,head+"attach "+to_string(prm.zattach)+" m is above the top edge ("+to_string(prm.zt)+" m), nothing would hold the bag");
    
    // the grid and the bed below the footprint
    double lo[3] = {p->XN[0+marge], p->YN[0+marge], 1.0e20}, hi[3] = {p->XN[p->knox+marge], p->YN[p->knoy+marge], -1.0e20};
    
    const double bx0 = prm.shape==1 ? prm.x0 : prm.xc-prm.R, bx1 = prm.shape==1 ? prm.x1 : prm.xc+prm.R;
    const double by0 = prm.shape==1 ? prm.y0 : prm.yc-prm.R, by1 = prm.shape==1 ? prm.y1 : prm.yc+prm.R;
    
    SLICELOOP4
    {
        const double x = p->XP[IP], y = p->YP[JP];
        
        if(prm.shape==1 ? (x>bx0 && x<bx1 && (!d3 || (y>by0 && y<by1))) : hypot(x-prm.xc,y-prm.yc)<prm.R)
        {
            // the cone is highest at its rim
            const double zf = prm.shape==3 ? prm.zb + (prm.zc-prm.zb)*hypot(x-prm.xc,y-prm.yc)/prm.R : prm.zb;
            lo[2] = MIN(lo[2], zf - d->bed(i,j));
            hi[2] = MAX(hi[2], d->bed(i,j));
        }
    }
    
    MPI_Allreduce(MPI_IN_PLACE,lo,3,MPI_DOUBLE,MPI_MIN,pgc->mpi_comm);
    MPI_Allreduce(MPI_IN_PLACE,hi,3,MPI_DOUBLE,MPI_MAX,pgc->mpi_comm);
    
    if(lo[2]>1.0e19)
    stop(p,head+"no column of the grid is inside of the bag (outside of the grid, or smaller than a cell)");
    
    if(lo[2]<=0.0 && prm.structure>0)
    stop(p,head+"the floor of the bag is below the bed (bed up to "+to_string(hi[2])+" m, z_bottom "+to_string(prm.zb)+" m)");
    
    if(p->mpirank!=0)
    return;
    
    if(lo[2]<=0.0)
    cout<<"Membrane "<<nMem<<": WARNING the bag reaches below the bed, it stands open there"<<endl;
    
    const double eps = 1.0e-6*(hi[0]-lo[0]);
    if(bx0<lo[0]-eps || bx1>hi[0]+eps || (d3 && (by0<lo[1]-eps || by1>hi[1]+eps)))
    cout<<"Membrane "<<nMem<<": WARNING a part of the bag is outside of the grid"<<endl;
    
    if(prm.zt<=p->wd && prm.collar==0)
    cout<<"Membrane "<<nMem<<": WARNING the top edge ("<<prm.zt<<" m) is not above the still water level ("<<p->wd<<" m), the bag is open to the water there"<<endl;
    
    if(prm.filling>0.0 && prm.fill!=0.0)
    cout<<"Membrane "<<nMem<<": filling given, fill is not used"<<endl;
    
    if(prm.drain>0.0 && prm.filling<0.0)
    cout<<"Membrane "<<nMem<<": WARNING drain without filling, nothing is pumped out"<<endl;
}

// ---------------------------------------------------------------------------------------------
// geometry
// ---------------------------------------------------------------------------------------------

void coral_membrane::mesh(lexer *p)
{
    x_.clear();
    tri_.clear();
    tn_.clear();
    tc_.clear();
    ta_.clear();
    ttag_.clear();

    const double h = prm.h;
    const double lz = prm.zt - (prm.shape==3 ? prm.zc : prm.zb);
    const int nz = MAX(1,(int)ceil(lz/h));

    if(prm.shape==1)
    {
        // in 2D the panels span the single cell row, so masses and loads refer to the same width
        j=0;
        const double ylo = p->j_dir==1 ? prm.y0 : p->YN[JP];
        const double yhi = p->j_dir==1 ? prm.y1 : p->YN[JP1];
        const double lx = prm.x1 - prm.x0;
        const double ly = yhi - ylo;
        const int nx = MAX(1,(int)ceil(lx/h));
        const int ny = p->j_dir==1 ? MAX(1,(int)ceil(ly/h)) : 1;

        using V3 = Eigen::Vector3d;

        // walls x = x0, x = x1
        add_panel(V3(prm.x0,ylo,prm.zb), V3(0.0,ly,0.0), V3(0.0,0.0,lz), ny, nz, V3(-1.0,0.0,0.0), 0);
        add_panel(V3(prm.x1,ylo,prm.zb), V3(0.0,ly,0.0), V3(0.0,0.0,lz), ny, nz, V3( 1.0,0.0,0.0), 0);

        // walls y = y0, y = y1
        if(p->j_dir==1)
        {
        add_panel(V3(prm.x0,prm.y0,prm.zb), V3(lx,0.0,0.0), V3(0.0,0.0,lz), nx, nz, V3(0.0,-1.0,0.0), 0);
        add_panel(V3(prm.x0,prm.y1,prm.zb), V3(lx,0.0,0.0), V3(0.0,0.0,lz), nx, nz, V3(0.0, 1.0,0.0), 0);
        }

        // floor
        add_panel(V3(prm.x0,ylo,prm.zb), V3(lx,0.0,0.0), V3(0.0,ly,0.0), nx, ny, V3(0.0,0.0,-1.0), 1);
    }

    if(prm.shape==2)
    {
        const int nt = MAX(16,(int)ceil(2.0*PI*prm.R/h));
        const int nr = MAX(1,(int)ceil(prm.R/h));

        add_cylinder_wall(nt,nz,prm.zb);
        add_disk(nt,nr,prm.zb,prm.zb);
    }

    if(prm.shape==3)
    {
        // cylinder wall from the cone base up, cone from the tip to the base (the floor, tag 1)
        const int nt = MAX(16,(int)ceil(2.0*PI*prm.R/h));
        const double ls = sqrt(prm.R*prm.R + (prm.zc-prm.zb)*(prm.zc-prm.zb));
        const int nr = MAX(1,(int)ceil(ls/h));

        add_cylinder_wall(nt,nz,prm.zc);
        add_disk(nt,nr,prm.zb,prm.zc);
    }

    merge_nodes();
    
    xdot_.assign(x_.size(),Eigen::Vector3d::Zero());

    // floor area projected on the horizontal (sloped cone floor)
    Afloor=0.0;
    for(size_t t=0; t<tri_.size(); ++t)
    if(ttag_[t]==1)
    Afloor += ta_[t]*fabs(tn_[t](2));

    // 2D: loads act on the width of the single cell row
    if(p->j_dir==0)
    {
    j=0;
    Afloor = (prm.x1 - prm.x0)*p->DYN[JP];
    }
}

void coral_membrane::add_panel(const Eigen::Vector3d &o, const Eigen::Vector3d &a, const Eigen::Vector3d &b, int na, int nb,
                             const Eigen::Vector3d &nout, int tag)
{
    const int n0 = x_.size();

    for(int ib=0; ib<=nb; ++ib)
    for(int ia=0; ia<=na; ++ia)
    x_.push_back(o + a*(double(ia)/double(na)) + b*(double(ib)/double(nb)));

    for(int ib=0; ib<nb; ++ib)
    for(int ia=0; ia<na; ++ia)
    {
        const int q0 = n0 + ib*(na+1) + ia;
        const int q1 = q0 + 1;
        const int q2 = q0 + (na+1);
        const int q3 = q2 + 1;

        add_tri(q0,q1,q3,nout,tag);
        add_tri(q0,q3,q2,nout,tag);
    }
}

void coral_membrane::add_cylinder_wall(int nt, int nz, double z0)
{
    const int n0 = x_.size();

    for(int iz=0; iz<=nz; ++iz)
    for(int it=0; it<nt; ++it)
    {
        const double th = 2.0*PI*double(it)/double(nt);
        x_.push_back(Eigen::Vector3d(prm.xc + prm.R*cos(th), prm.yc + prm.R*sin(th), z0 + (prm.zt-z0)*double(iz)/double(nz)));
    }

    for(int iz=0; iz<nz; ++iz)
    for(int it=0; it<nt; ++it)
    {
        const int q0 = n0 + iz*nt + it;
        const int q1 = n0 + iz*nt + (it+1)%nt;
        const int q2 = q0 + nt;
        const int q3 = q1 + nt;

        const double th = 2.0*PI*(double(it)+0.5)/double(nt);
        const Eigen::Vector3d nout(cos(th),sin(th),0.0);

        add_tri(q0,q1,q3,nout,0);
        add_tri(q0,q3,q2,nout,0);
    }
}

void coral_membrane::add_disk(int nt, int nr, double z0, double z1)
{
    // floor disk, flat (z0 = z1) or a cone from the tip z0 at the centre to the rim z1; the outward normal points down
    const Eigen::Vector3d nout(0.0,0.0,-1.0);
    const int nc = x_.size();

    x_.push_back(Eigen::Vector3d(prm.xc,prm.yc,z0));

    const int n0 = x_.size();

    for(int ir=1; ir<=nr; ++ir)
    for(int it=0; it<nt; ++it)
    {
        const double th = 2.0*PI*double(it)/double(nt);
        const double r = prm.R*double(ir)/double(nr);
        x_.push_back(Eigen::Vector3d(prm.xc + r*cos(th), prm.yc + r*sin(th), z0 + (z1-z0)*double(ir)/double(nr)));
    }

    // centre fan
    for(int it=0; it<nt; ++it)
    add_tri(nc, n0 + it, n0 + (it+1)%nt, nout, 1);

    // rings
    for(int ir=1; ir<nr; ++ir)
    for(int it=0; it<nt; ++it)
    {
        const int q0 = n0 + (ir-1)*nt + it;
        const int q1 = n0 + (ir-1)*nt + (it+1)%nt;
        const int q2 = q0 + nt;
        const int q3 = q1 + nt;

        add_tri(q0,q2,q3,nout,1);
        add_tri(q0,q3,q1,nout,1);
    }
}

void coral_membrane::add_tri(int a, int b, int c, const Eigen::Vector3d &nout, int tag)
{
    Eigen::Vector3d n = (x_[b]-x_[a]).cross(x_[c]-x_[a]);
    const double A2 = n.norm();

    if(A2<1.0e-20)
    return;

    n/=A2;

    // orient outward (towards the outside of the bag)
    if(n.dot(nout)<0.0)
    {
        swap(b,c);
        n = -n;
    }

    tri_.push_back({a,b,c});
    tn_.push_back(n);
    tc_.push_back((x_[a]+x_[b]+x_[c])/3.0);
    ta_.push_back(0.5*A2);
    ttag_.push_back(tag);
}

void coral_membrane::merge_nodes()
{
    // the panels are meshed separately: merge coincident nodes along the edges, so the structure is connected
    double lmin=1.0e20;
    for(const auto &t : tri_)
    for(int q=0; q<3; ++q)
    lmin = MIN(lmin, (x_[t[q]]-x_[t[(q+1)%3]]).norm());
    
    const double tol = 1.0e-3*lmin;
    
    vector<int> order(x_.size());
    for(size_t q=0; q<order.size(); ++q)
    order[q]=q;
    
    sort(order.begin(),order.end(),[&](int a, int b){return x_[a](0)<x_[b](0);});
    
    vector<int> newid(x_.size(),-1);
    vector<Eigen::Vector3d> xn;
    
    for(size_t qa=0; qa<order.size(); ++qa)
    {
        const int a = order[qa];
        
        if(newid[a]>=0)
        continue;
        
        newid[a] = xn.size();
        xn.push_back(x_[a]);
        
        for(size_t qb=qa+1; qb<order.size() && x_[order[qb]](0)-x_[a](0)<tol; ++qb)
        {
            const int b = order[qb];
            
            if(newid[b]<0 && (x_[b]-x_[a]).norm()<tol)
            newid[b] = newid[a];
        }
    }
    
    x_ = xn;
    
    for(auto &t : tri_)
    for(int q=0; q<3; ++q)
    t[q] = newid[t[q]];
}

bool coral_membrane::inside_footprint(double xp, double yp, double margin) const
{
    xp -= offx_;
    yp -= offy_;

    if(prm.shape==1)
    {
        if(xp<=prm.x0+margin || xp>=prm.x1-margin)
        return false;

        if(yc_.size()>1 && (yp<=prm.y0+margin || yp>=prm.y1-margin))
        return false;

        return true;
    }

    const double r = sqrt((xp-prm.xc)*(xp-prm.xc) + (yp-prm.yc)*(yp-prm.yc));

    return r < prm.R - margin;
}

bool coral_membrane::outside_footprint(double xp, double yp, double margin) const
{
    xp -= offx_;
    yp -= offy_;

    if(prm.shape==1)
    {
        if(xp<prm.x0-margin || xp>prm.x1+margin)
        return true;

        if(yc_.size()>1 && (yp<prm.y0-margin || yp>prm.y1+margin))
        return true;

        return false;
    }

    const double r = sqrt((xp-prm.xc)*(xp-prm.xc) + (yp-prm.yc)*(yp-prm.yc));

    return r > prm.R + margin;
}

void coral_membrane::drain_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // pump: lower the free surface inside the bag at a constant volume rate dV/drain until the missing water is out; the
    // velocities of the columns are kept. Mobility sharp: the columns whose free surface is inside (a slack bag leaves its
    // first footprint); layer: more than 2 delta from the wall, in a small bag delta, or all inside of the wall
    if(dVdrain_<=0.0 || Vdrained_>=(1.0-1.0e-10)*dVdrain_)
    return;
    
    const bool sharp = prm.link==2 && tb_!=nullptr;
    double A=0.0, smin=0.0, gx, gy;
    
    auto interior = [&](int i, int j)
    {
        const double s = footprint_distance(p->XP[IP],p->YP[JP],gx,gy);
        return sharp ? s>-delta && tb_->inside_column(i,j) : s>smin;
    };
    
    for(int pass=0; pass<(sharp ? 1 : 3) && A<=0.0; ++pass)
    {
        smin = double(2-pass)*delta;
        
        SLICELOOP4
        if(p->wet[IJ]==1 && interior(i,j))
        A += p->DXN[IP]*p->DYN[JP];
        
        A = pgc->globalsum(A);
    }
    
    if(A<=0.0)
    {
        if(!nodrain_ && p->mpirank==0)
        cout<<"Membrane "<<nMem<<": WARNING drain: no column of the grid has its free surface inside of the bag (t = "<<p->simtime
            <<"), "<<dVdrain_-Vdrained_<<" m^3 are still to be pumped out"<<endl;
        
        nodrain_ = true;
        return;
    }
    
    // not more than half of a column in one step
    const double de = MIN(dVdrain_/prm.drain*p->dt, dVdrain_-Vdrained_)/A;
    double dV=0.0;
    
    SLICELOOP4
    if(p->wet[IJ]==1 && interior(i,j))
    {
        const double WLo = d->WL(i,j);
        const double dc = MIN(de,0.5*WLo);
        const double f = (WLo - dc)/WLo;
        
        d->WL(i,j) -= dc;
        d->eta(i,j) -= dc;
        dV += dc*p->DXN[IP]*p->DYN[JP];
        
        KLOOP
        {
        d->UH[IJK] *= f;
        d->VH[IJK] *= f;
        d->WH[IJK] *= f;
        }
    }
    
    dV = pgc->globalsum(dV);
    Vdrained_ += dV;
    
    pgc->gcsl_start4(p,d->WL,50);
    pgc->gcsl_start4(p,d->eta,50);
    pgc->start4V(p,d->UH,14);
    pgc->start4V(p,d->VH,15);
    pgc->start4V(p,d->WH,16);
}

void coral_membrane::fill_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // sharp mode: the water in the bag starts at rest (a potential-flow start, I 11 1, passes through the bag; the
    // blocked walls would trap that flow inside)
    if(prm.link==2)
    {
        LOOP
        if(inside_footprint(p->XP[IP],p->YP[JP],0.0) && p->ZSP[IJK]>zfloor(p,i,j))
        {
            d->U[IJK]=d->V[IJK]=d->W[IJK]=0.0;
            d->UH[IJK]=d->VH[IJK]=d->WH[IJK]=0.0;
        }
        
        pgc->start4V(p,d->U,10);
        pgc->start4V(p,d->V,11);
        pgc->start4V(p,d->W,12);
        pgc->start4V(p,d->UH,14);
        pgc->start4V(p,d->VH,15);
        pgc->start4V(p,d->WH,16);
    }
    
    if(fabs(prm.fill)<1.0e-20)
    return;

    SLICELOOP4
    if(inside_footprint(p->XP[IP],p->YP[JP],0.0))
    {
        d->eta(i,j) += prm.fill;
        d->eta_n(i,j) = d->eta(i,j);
        d->WL(i,j) = d->eta(i,j) + d->depth(i,j);
    }

    pgc->gcsl_start4(p,d->eta,50);
    pgc->gcsl_start4(p,d->eta_n,50);
    pgc->gcsl_start4(p,d->WL,50);
}

// ---------------------------------------------------------------------------------------------
// cell map: cells within delta of the triangulation
// ---------------------------------------------------------------------------------------------

void coral_membrane::layer_matrix(const cellentry &e, const vector<Eigen::Vector3d> &v, Eigen::Matrix3d &A, Eigen::Vector3d &b) const
{
    // resistance of a layer cell, f = -(A u - b): each surface orientation with the velocity of its own closest
    // triangle (at the floor edge the floor and the wall move differently), tangential with the closest triangle
    const Eigen::Matrix3d I = Eigen::Matrix3d::Identity();
    const Eigen::Vector3d &nc = tn_[e.tc];
    const Eigen::Matrix3d Pt = Kt*e.Hc*(I - nc*nc.transpose());
    const double wc[3] = {e.w0,e.w1,e.w2};

    A = Pt;
    b = Pt*membrane_vel(v,e.tc,wc);

    for(int r=0; r<e.ns; ++r)
    {
        const Eigen::Vector3d &nr = tn_[e.t[r]];
        const Eigen::Matrix3d Pr = Kn*e.H[r]*(nr*nr.transpose());
        
        A += Pr;
        b += Pr*membrane_vel(v,e.t[r],e.bw[r]);
    }
}

// ---------------------------------------------------------------------------------------------
// coupling
// ---------------------------------------------------------------------------------------------

void coral_membrane::mobility_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha)
{
    build_map(p,d,pgc);
    
    if(prm.poisson==0)
    return;
    
    const double a = alpha*p->dt;
    
    if(prm.link>=1)
    {
        link_mobility(p,d,pgc,a);
        return;
    }
    
    // mobility in the pressure Poisson equation and velocity correction
    for(const auto &e : cells_)
    {
        i=e.i; j=e.j; k=e.k;
        d->MBETA[IJK] = MIN(d->MBETA[IJK], 1.0/(1.0 + a*Kn*e.Hmax));
    }
}

void coral_membrane::forcing_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, double *UH, double *VH, double *WH, slice &WL)
{
    const double a = alpha*p->dt;
    const Eigen::Matrix3d I = Eigen::Matrix3d::Identity();

    // node velocities of this forcing (strong coupling: reforce_nhflow adds the response to their change)
    if(iterated())
    xdotf_ = xdot_;
    
    // link mode: force of the forcing on the membrane per layer cell (loads)
    if(prm.link>=1)
    fimp_.assign(cells_.size(),Eigen::Vector3d::Zero());
    
    // sharp mode: no layer forcing, the blocked links and the cut cells carry the membrane (nhflow_thinbody)
    if(prm.link==2)
    return;
    
    size_t s=0;

    for(const auto &e : cells_)
    {
        i=e.i; j=e.j; k=e.k;
        ++s;

        // f = -sum_r K_n H_r n_r n_r^T (u - u_m,r) - K_t H_c (I - n_c n_c^T)(u - u_m,c)
        Eigen::Matrix3d A;
        Eigen::Vector3d b;
        
        // link mode: cells of the map beyond delta (the map reaches the end points of all crossing links) have H = 0
        if(e.Hmax<=0.0 && e.Hc<=0.0)
        continue;
        
        layer_matrix(e,xdot_,A,b);

        Eigen::Vector3d u(d->U[IJK], d->V[IJK], d->W[IJK]);

        if(p->j_dir==0)
        u(1)=0.0;

        // implicit resistance over the stage: (I + a A) u^new = u^* + a b
        const Eigen::Vector3d unew = (I + a*A).ldlt().solve(u + a*b);
        Eigen::Vector3d du = unew - u;
        
        if(p->j_dir==0)
        du(1)=0.0;

        d->U[IJK] += du(0);
        UH[IJK]   += du(0)*WL(i,j);

        if(p->j_dir==1)
        {
        d->V[IJK] += du(1);
        VH[IJK]   += du(1)*WL(i,j);
        }

        d->W[IJK] += du(2);
        WH[IJK]   += du(2)*WL(i,j);
        
        // the forcing takes rho du/a dV out of the fluid, the membrane gets it
        if(prm.link==1)
        fimp_[s-1] = -p->W1*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j)/a*du;
    }
}

void coral_membrane::reaction_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, slice &WL, bool finalize)
{
    compute_loads(p,d,pgc,WL);

    // structure: the flexible membrane is advanced once per time step, in the final stage, with the loads
    // of the final velocity; the load on the floating body is updated with it and held over the next step.
    // The rigid membrane passes its load to the body in every stage.
    // Strong coupling: the structure was solved together with the fluid in this stage (couple_nhflow), its
    // result is taken over here.
    if(iterated())
    {
        if(pending_)
        stage_commit(p);
    }
    else
    if(prm.structure==2 && finalize)
    {
        // the structure works on its own geometry (not the smoothed one of the fluid)
        restore_geometry();
        
        sample_collar(p,d,pgc);
        sample_bed(p,d,pgc);
        advance_structure(p,p->dt);
        update_geometry();
        update_body_load(p);
        
        if(body_)
        attach_response(p,p->dt);
    }
    
    if(prm.structure==1)
    update_body_load(p);
    
    if(prm.structure==2)
    update_body_fluid_load(p);

    if(finalize)
    {
        collar_step_end(p);
        print_timeseries(p,d,pgc);

        if(print_now(p))
        print_vtp(p);
        
        drain_nhflow(p,d,pgc);
    }
}

void coral_membrane::compute_loads(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
    // load on the membrane from the final (projected) velocity: F = rho H A (u^{n+1} - u_m) dV,
    // per triangle and per node (barycentric weights of the closest point)
    fill(tf_.begin(),tf_.end(),0.0);
    fill(nf_.begin(),nf_.end(),0.0);
    
    auto addnode = [&](int t, const double *w, const Eigen::Vector3d &f)
    {
        for(int q=0; q<3; ++q)
        {
            const int nd = tri_[t][q];
            nf_[3*nd+0] += w[q]*f(0);
            nf_[3*nd+1] += w[q]*f(1);
            nf_[3*nd+2] += w[q]*f(2);
        }
    };

    double Q=0.0, urm=0.0;
    const double rho = p->W1;

    for(const auto &e : cells_)
    {
        i=e.i; j=e.j; k=e.k;

        if(p->wet[IJ]==0)
        continue;

        const Eigen::Vector3d um = membrane_vel(e.tc,e.w0,e.w1,e.w2);

        Eigen::Vector3d rel(d->U[IJK]-um(0), d->V[IJK]-um(1), d->W[IJK]-um(2));

        if(p->j_dir==0)
        rel(1)=0.0;

        const double dV = p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);

        // normal resistance, per surface orientation
        double hun=0.0;
        
        for(int r=0; r<e.ns; ++r)
        {
            const Eigen::Vector3d &nr = tn_[e.t[r]];
            const Eigen::Vector3d umr = moving() ? membrane_vel(e.t[r],e.bw[r][0],e.bw[r][1],e.bw[r][2]) : um;
            const double un = nr.dot(Eigen::Vector3d(d->U[IJK]-umr(0), p->j_dir==1 ? d->V[IJK]-umr(1) : 0.0, d->W[IJK]-umr(2)));
            const Eigen::Vector3d f = rho*dV*e.H[r]*Kn*un*nr;

            // layer mode: the projected velocity in the layer is consistent with the implicit forcing
            if(prm.link==0)
            {
            tf_[3*e.t[r]+0] += f(0);
            tf_[3*e.t[r]+1] += f(1);
            tf_[3*e.t[r]+2] += f(2);
            
            addnode(e.t[r],e.bw[r],f);
            }
            
            hun += e.H[r]*un;
            
            if(e.H[r]>0.5)
            urm = MAX(urm,fabs(un));
        }
        
        // tangential resistance, closest triangle
        if(Kt>0.0 && prm.link==0)
        {
            const Eigen::Vector3d &nc = tn_[e.tc];
            const Eigen::Vector3d f = rho*dV*e.Hc*Kt*(rel - nc.dot(rel)*nc);

            tf_[3*e.tc+0] += f(0);
            tf_[3*e.tc+1] += f(1);
            tf_[3*e.tc+2] += f(2);
            
            const double w[3] = {e.w0,e.w1,e.w2};
            addnode(e.tc,w,f);
        }

        // flux through the membrane: int u_n dA = (1/(1.5 delta)) int H u_n dV, outward positive
        Q += hun*dV/(1.5*delta);
    }
    
    // link mode: momentum taken out by the forcing (normal and tangential) + pressure across the blocked links
    if(prm.link>=1)
    link_loads(p,d,pgc,WL,[&](int t, const double *w, const Eigen::Vector3d &f)
    {
        tf_[3*t+0] += f(0);
        tf_[3*t+1] += f(1);
        tf_[3*t+2] += f(2);
        addnode(t,w,f);
    });

    MPI_Allreduce(MPI_IN_PLACE,tf_.data(),(int)tf_.size(),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    MPI_Allreduce(MPI_IN_PLACE,nf_.data(),(int)nf_.size(),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    
    if(prm.link==2 && iterated())
    sharp_loads(p,d,pgc);

    Qleak = pgc->globalsum(Q);
    urelmax = pgc->globalmax(urm);

    Fx=Fy=Fz=Fzfloor=0.0;

    for(size_t t=0; t<tri_.size(); ++t)
    {
        Fx += tf_[3*t+0];
        Fy += tf_[3*t+1];
        Fz += tf_[3*t+2];

        if(ttag_[t]==1)
        Fzfloor += tf_[3*t+2];
    }
    
    // the force the fabric gets; the momentum per second that the water loses is lf_
    if(prm.link==2 && iterated())
    {
        Fx=Fy=Fz=0.0;
        for(size_t q=0; q<nf_.size(); q+=3)
        {
            Fx += nf_[q];
            Fy += nf_[q+1];
            Fz += nf_[q+2];
        }
    }
}

void coral_membrane::kinematics_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // node positions and velocities for this stage: with a floating body the rigid membrane moves with it
    // entirely, the flexible one at its attached nodes (the free nodes move in advance_structure)
    if(!moving())
    return;
    
    restore_geometry();
    
    if(body_)
    for(size_t q=0; q<x_.size(); ++q)
    if(prm.structure==1 || att_[q])
    {
        x_[q] = attached_position(q);
        xdot_[q] = body_velocity(x_[q]);
    }
    
    // mobility sharp, flexible: the fluid sees the membrane with its displacement smoothed at the scale of the mesh
    smooth_geometry();
    
    update_geometry();
    floor_geometry(p);
    
    if(prm.link==2 && iterated())
    seen(fluidgeo_ ? vst_ : xdot_);
}

void coral_membrane::floor_geometry(lexer *p)
{
    // footprint offset from the floor edge and floor height (and slope) per column for a moving membrane or a
    // sloped (cone) floor
    if((!moving() && !sloped()) || ring_.empty())
    return;
    
    Eigen::Vector3d c = Eigen::Vector3d::Zero();
    for(int q : ring_)
    c += x_[q];
    c /= double(ring_.size());
    
    if(moving())
    {
    offx_ = c(0) - ringc0_(0);
    offy_ = p->j_dir==1 ? c(1) - ringc0_(1) : 0.0;
    }
    zring_ = c(2);
    
    fill(zf_.begin(),zf_.end(),zring_);
    fill(zfx_.begin(),zfx_.end(),0.0);
    fill(zfy_.begin(),zfy_.end(),0.0);
    
    // floor triangles: height at the column centres inside their horizontal projection
    for(size_t t=0; t<tri_.size(); ++t)
    {
        if(ttag_[t]!=1)
        continue;
        
        const Eigen::Vector3d &a = x_[tri_[t][0]];
        const Eigen::Vector3d &b = x_[tri_[t][1]];
        const Eigen::Vector3d &e = x_[tri_[t][2]];
        
        const double bxmin = min(a(0),min(b(0),e(0))), bxmax = max(a(0),max(b(0),e(0)));
        const double bymin = min(a(1),min(b(1),e(1))), bymax = max(a(1),max(b(1),e(1)));
        
        const int ia = lower_bound(xc_.begin(),xc_.end(),bxmin) - xc_.begin();
        const int ib = int(upper_bound(xc_.begin(),xc_.end(),bxmax) - xc_.begin()) - 1;
        
        int ja=0, jb=0;
        if(p->j_dir==1)
        {
        ja = lower_bound(yc_.begin(),yc_.end(),bymin) - yc_.begin();
        jb = int(upper_bound(yc_.begin(),yc_.end(),bymax) - yc_.begin()) - 1;
        }
        
        const double det = (b(0)-a(0))*(e(1)-a(1)) - (e(0)-a(0))*(b(1)-a(1));
        
        if(fabs(det)<1.0e-20)
        continue;
        
        for(i=ia; i<=ib; ++i)
        for(j=ja; j<=jb; ++j)
        {
            const double xp = p->XP[IP];
            const double yp = p->YP[JP];
            
            const double l1 = ((xp-a(0))*(e(1)-a(1)) - (e(0)-a(0))*(yp-a(1)))/det;
            const double l2 = ((b(0)-a(0))*(yp-a(1)) - (xp-a(0))*(b(1)-a(1)))/det;
            
            if(l1<-1.0e-10 || l2<-1.0e-10 || l1+l2>1.0+1.0e-10)
            continue;
            
            const int q = (i-p->imin)*p->jmax + (j-p->jmin);
            zf_[q] = a(2) + l1*(b(2)-a(2)) + l2*(e(2)-a(2));
            
            // slope of the triangle plane: dl1/dx = (e1-a1)/det, dl1/dy = -(e0-a0)/det, dl2/dx = -(b1-a1)/det, dl2/dy = (b0-a0)/det
            zfx_[q] = ((e(1)-a(1))*(b(2)-a(2)) - (b(1)-a(1))*(e(2)-a(2)))/det;
            zfy_[q] = (-(e(0)-a(0))*(b(2)-a(2)) + (b(0)-a(0))*(e(2)-a(2)))/det;
        }
    }
}

double coral_membrane::zfloor(lexer *p, int ii, int jj) const
{
    return (moving() || sloped()) ? zf_[(ii-p->imin)*p->jmax + (jj-p->jmin)] : prm.zb;
}

double coral_membrane::Abag(lexer *p) const
{
    if(prm.shape>=2)
    return PI*prm.R*prm.R;
    
    return (prm.x1-prm.x0)*(p->j_dir==1 ? prm.y1-prm.y0 : p->DYN[0+marge]);
}

// ---------------------------------------------------------------------------------------------
// static overpressure of the bag below the floor
// ---------------------------------------------------------------------------------------------

double coral_membrane::smoothstep(double s) const
{
    // integral of the layer indicator, normalised to go from 0 (s <= -delta) to 1 (s >= delta):
    // the pressure drop of a uniform Darcy flux through the layer has exactly this shape
    const double h = 0.5*delta;
    const double u = fabs(s);
    double G;
    
    if(u<=h)
    G = u;
    else if(u<delta)
    G = h + 0.5*(u-h) + h/(2.0*PI)*sin(PI*(u-h)/h);
    else
    G = 0.75*delta;
    
    return 0.5 + (s>=0.0 ? 1.0 : -1.0)*G/(1.5*delta);
}

double coral_membrane::footprint_distance(double xp, double yp, double &gx, double &gy) const
{
    // signed horizontal distance to the footprint boundary, positive inside, and its gradient
    gx=gy=0.0;
    xp -= offx_;
    yp -= offy_;
    
    if(prm.shape==1)
    {
        double s = xp-prm.x0;   gx = 1.0;
        
        if(prm.x1-xp<s) {s = prm.x1-xp; gx=-1.0;}
        
        if(yc_.size()>1)
        {
            if(yp-prm.y0<s) {s = yp-prm.y0; gx=0.0; gy= 1.0;}
            if(prm.y1-yp<s) {s = prm.y1-yp; gx=0.0; gy=-1.0;}
        }
        
        return s;
    }
    
    const double rx = xp-prm.xc, ry = yp-prm.yc;
    const double r = sqrt(rx*rx + ry*ry);
    
    if(r>1.0e-12)
    {
        gx = -rx/r;
        gy = -ry/r;
    }
    
    return prm.R - r;
}

void coral_membrane::footprint_weight(double xp, double yp, double &A, double &Ax, double &Ay) const
{
    // Smoothed footprint indicator, 1 inside, 0 outside, with the Darcy profile across the walls.
    // Box: tensor product of the 1D steps across the four walls - smooth at the vertical corners,
    // where a distance function min(x-x0, x1-x, ...) has a kink along the diagonal that leaves a
    // spurious torque below the floor. Cylinder: step in the radial distance.
    Ax=Ay=0.0;
    xp -= offx_;
    yp -= offy_;
    
    if(prm.shape==1)
    {
        const double sx0 = xp-prm.x0, sx1 = prm.x1-xp;
        const double Sx = smoothstep(sx0)*smoothstep(sx1);
        const double dSx = dstep(sx0)*smoothstep(sx1) - smoothstep(sx0)*dstep(sx1);
        
        double Sy=1.0, dSy=0.0;
        
        if(yc_.size()>1)
        {
            const double sy0 = yp-prm.y0, sy1 = prm.y1-yp;
            Sy  = smoothstep(sy0)*smoothstep(sy1);
            dSy = dstep(sy0)*smoothstep(sy1) - smoothstep(sy0)*dstep(sy1);
        }
        
        A  = Sx*Sy;
        Ax = dSx*Sy;
        Ay = Sx*dSy;
        return;
    }
    
    const double rx = xp-prm.xc, ry = yp-prm.yc;
    const double r = sqrt(rx*rx + ry*ry);
    const double s = prm.R - r;
    
    A = smoothstep(s);
    
    if(r>1.0e-12)
    {
        Ax = -dstep(s)*rx/r;
        Ay = -dstep(s)*ry/r;
    }
}

void coral_membrane::footprint_weight_ext(double xp, double yp, double &A, double &Ax, double &Ay) const
{
    // footprint weight widened across the whole wall layer: 1 for s > -delta, 0 for s < -2 delta
    auto W  = [this](double s) {return smoothstep(2.0*(s + 1.5*delta));};
    auto dW = [this](double s) {return 2.0*dstep(2.0*(s + 1.5*delta));};
    
    Ax=Ay=0.0;
    xp -= offx_;
    yp -= offy_;
    
    if(prm.shape==1)
    {
        const double sx0 = xp-prm.x0, sx1 = prm.x1-xp;
        const double Sx  = W(sx0)*W(sx1);
        const double dSx = dW(sx0)*W(sx1) - W(sx0)*dW(sx1);
        
        double Sy=1.0, dSy=0.0;
        
        if(yc_.size()>1)
        {
            const double sy0 = yp-prm.y0, sy1 = prm.y1-yp;
            Sy  = W(sy0)*W(sy1);
            dSy = dW(sy0)*W(sy1) - W(sy0)*dW(sy1);
        }
        
        A  = Sx*Sy;
        Ax = dSx*Sy;
        Ay = Sx*dSy;
        return;
    }
    
    const double rx = xp-prm.xc, ry = yp-prm.yc;
    const double r = sqrt(rx*rx + ry*ry);
    const double s = prm.R - r;
    
    A = W(s);
    
    if(r>1.0e-12)
    {
        Ax = -dW(s)*rx/r;
        Ay = -dW(s)*ry/r;
    }
}

void coral_membrane::footprint_weight_int(double xp, double yp, double &A, double &Ax, double &Ay) const
{
    // interior weight: 0 for s < delta, 1 for s > 3 delta
    auto W  = [this](double s) {return smoothstep(s - 2.0*delta);};
    auto dW = [this](double s) {return dstep(s - 2.0*delta);};
    
    Ax=Ay=0.0;
    xp -= offx_;
    yp -= offy_;
    
    if(prm.shape==1)
    {
        const double sx0 = xp-prm.x0, sx1 = prm.x1-xp;
        const double Sx  = W(sx0)*W(sx1);
        const double dSx = dW(sx0)*W(sx1) - W(sx0)*dW(sx1);
        
        double Sy=1.0, dSy=0.0;
        
        if(yc_.size()>1)
        {
            const double sy0 = yp-prm.y0, sy1 = prm.y1-yp;
            Sy  = W(sy0)*W(sy1);
            dSy = dW(sy0)*W(sy1) - W(sy0)*dW(sy1);
        }
        
        A  = Sx*Sy;
        Ax = dSx*Sy;
        Ay = Sx*dSy;
        return;
    }
    
    const double rx = xp-prm.xc, ry = yp-prm.yc;
    const double r = sqrt(rx*rx + ry*ry);
    const double s = prm.R - r;
    
    A = W(s);
    
    if(r>1.0e-12)
    {
        Ax = -dW(s)*rx/r;
        Ay = -dW(s)*ry/r;
    }
}

double coral_membrane::dindicator(double dist) const
{
    // d H / d dist
    const double h = 0.5*delta;
    
    if(dist<=h || dist>=delta)
    return 0.0;
    
    return -0.5*PI/h*sin(PI*(dist-h)/h);
}

double coral_membrane::dstep(double s) const
{
    return fabs(s)<delta ? indicator(fabs(s))/(1.5*delta) : 0.0;
}

void coral_membrane::static_pressure_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, double *UH, double *VH, double *WH, slice &WL)
{
    // NHFLOW carries one free surface per column, so a column below the bag floor sees the inner
    // water level in its hydrostatic pressure, while the water there is connected to the outside.
    // The non-hydrostatic pressure would have to jump by -rho g dh across the floor, and that sharp
    // jump on the sloping sigma levels at the bag edge leaves pressure gradient errors that drive a
    // spurious circulation under the floor. The static part is therefore prescribed, below the floor
    // (B) and over the footprint (A or W), as
    //
    //   floorpressure 0:  p_m = -rho g dh A B                A = Darcy profile across the walls
    //   floorpressure 1:  p_m = -rho g (eta - eta_out) W B   local excess head, W = 1 for s > -delta
    //   floorpressure 3:  p_m = -rho g dh S W B              S = (eta_avg - eta_out,avg)/dh_avg, the shape
    //                                                         of the free-surface ramp, running average
    //                                                         (tau) frozen at t = 2 tau
    //
    // On a Cartesian grid the discrete free-surface ramp across the wall layer of a curved bag differs
    // between the axis and the diagonal directions; with the analytic profile A (0) the mismatch drives a
    // slowly growing, grid-aligned circulation below the bag edge. 3 matches the actual ramp; it is frozen
    // after the start, since a shape that keeps following the free surface also absorbs slow drifts of the
    // levels in the wall columns, which then lose their restoring pressure below the floor (unstable with
    // A 520 2). 3 is the default for a fixed membrane, 0 for a moving one (the ramp moves with it).
    // 1 follows the instantaneous level and is kept for comparison only.
    // Deep inside the footprint (s > 3 delta) the uniform dh is used. eta_out is the mean level in a
    // ring 1 - 3 delta outside the footprint. The gradient of p_m is added as a body force in the stage.
    double ein=0.0, ain=0.0, eout=0.0, aout=0.0, gx, gy;
    
    // sharp mode: the static jump across the floor is carried by the blocked vertical links (nhflow_thinbody,
    // head eta_L below the floor); the levels are still evaluated for the time series
    SLICELOOP4
    if(p->wet[IJ]==1)
    {
        const double A = p->DXN[IP]*p->DYN[JP];
        const double s = footprint_distance(p->XP[IP],p->YP[JP],gx,gy);
        
        if(s>delta)
        {
            ein += d->eta(i,j)*A;
            ain += A;
        }
        
        if(s<-delta && s>-3.0*delta)
        {
            eout += d->eta(i,j)*A;
            aout += A;
        }
    }
    
    ein  = pgc->globalsum(ein);
    ain  = pgc->globalsum(ain);
    eout = pgc->globalsum(eout);
    aout = pgc->globalsum(aout);
    
    if(ain<=0.0 || aout<=0.0)
    return;
    
    dh = ein/ain - eout/aout;
    etaref = eout/aout;
    
    if(prm.link==2)
    return;
    
    // floorpressure 3: shape of the discrete free-surface ramp, running average (relaxation time tau) until
    // t = 2 tau, frozen afterwards. A shape that keeps following the free surface also absorbs slow drifts of the
    // levels in the wall columns, which then have no restoring pressure below the floor; with A 520 2 these
    // drifts grow.
    if(prm.floorp==3 && p->simtime<=2.0*prm.tau)
    {
        const double r = etab_.empty() ? 1.0 : MIN(1.0, alpha*p->dt/prm.tau);
        
        if(etab_.empty())
        etab_.assign(p->imax*p->jmax,0.0);
        
        for(int ii=-1; ii<=p->knox; ++ii)
        for(int jj=(p->j_dir==1?-1:0); jj<=(p->j_dir==1?p->knoy:0); ++jj)
        {
            double &e = etab_[(ii-p->imin)*p->jmax + (jj-p->jmin)];
            e += r*(d->eta(ii,jj) - e);
        }
        
        erefb += r*(etaref - erefb);
        dhb   += r*(dh - dhb);
    }
    
    const double a = alpha*p->dt;
    const double g = fabs(p->W22);
    
    LOOP
    WETDRYDEEP
    {
        const double sz = zfloor(p,i,j) - p->ZSP[IJK];
        
        if(sz<=-delta)
        continue;
        
        // slope of the floor (cone): B = B(z_f(x,y) - z) also varies horizontally
        double zfx=0.0, zfy=0.0;
        
        if(moving() || sloped())
        {
            zfx = zfx_[(i-p->imin)*p->jmax + (j-p->jmin)];
            zfy = zfy_[(i-p->imin)*p->jmax + (j-p->jmin)];
        }
        
        double A, Ax, Ay, fx, fy, fz;
        
        if(prm.floorp==1 || prm.floorp==3)
        {
            // local excess head of the column over the outside level, applied over the footprint and
            // across the whole wall ramp (W = 1 for s > -delta): below the floor the hydrostatic head is
            // then eta_out everywhere, whatever the shape of the discrete free-surface ramp
            footprint_weight_ext(p->XP[IP],p->YP[JP],A,Ax,Ay);
            
            if(A<=0.0)
            continue;
            
            // excess head: local (eta - eta_out) across the wall ramp, blended into the uniform dh
            // deeper inside (I = 1 for s > 3 delta), where the local value would decouple the columns
            // below the floor from the inner free surface and let slow modes grow
            double I, Ix, Iy;
            footprint_weight_int(p->XP[IP],p->YP[JP],I,Ix,Iy);
            
            double E, Ex, Ey;
            
            if(prm.floorp==3)
            {
                // floorpressure 3: shape of the ramp from the averaged level, normalised with the averaged
                // head, S = (eta_avg - eta_ref,avg)/dh_avg; amplitude from the current head dh.
                // The discrete (grid-dependent) ramp across the wall layer is matched as in 1, but neither the
                // amplitude nor the shape feeds back on the local free surface.
                auto EV = [&](int ii, int jj) {return etab_[(ii-p->imin)*p->jmax + (jj-p->jmin)];};
                const double sc = fabs(dhb)>1.0e-8 ? 1.0/dhb : 0.0;
                
                double S  = (EV(i,j) - erefb)*sc;
                double Sx = (EV(i+1,j) - EV(i-1,j))/(p->XP[IP+1] - p->XP[IM1])*sc;
                double Sy = p->j_dir==1 ? (EV(i,j+1) - EV(i,j-1))/(p->YP[JP+1] - p->YP[JM1])*sc : 0.0;
                
                E  = dh*((1.0-I)*S + I);
                Ex = dh*((1.0-I)*Sx + Ix*(1.0 - S));
                Ey = dh*((1.0-I)*Sy + Iy*(1.0 - S));
            }
            else
            {
                const double El = d->eta(i,j) - etaref;
                const double Elx = (d->eta(i+1,j) - d->eta(i-1,j))/(p->XP[IP+1] - p->XP[IM1]);
                const double Ely = p->j_dir==1 ? (d->eta(i,j+1) - d->eta(i,j-1))/(p->YP[JP+1] - p->YP[JM1]) : 0.0;
                
                E  = (1.0-I)*El + I*dh;
                Ex = (1.0-I)*Elx + Ix*(dh - El);
                Ey = (1.0-I)*Ely + Iy*(dh - El);
            }
            const double B  = smoothstep(sz);
            const double dB = sz<delta ? indicator(fabs(sz))/(1.5*delta) : 0.0;
            
            // the continuity dissipation is switched off below the floor inside the wall only (as for 0):
            // the widened weight W reaches into outside columns, whose free surface needs it
            {
                double A0, A0x, A0y;
                footprint_weight(p->XP[IP],p->YP[JP],A0,A0x,A0y);
                d->MCHI[IJK] = MAX(d->MCHI[IJK], A0*B);
            }
            
            // f = -grad(p_m)/rho,  p_m = -rho g (eta - eta_ref) W B
            fx =  g*B*(A*Ex + E*Ax) + g*E*A*dB*zfx;
            fy =  g*B*(A*Ey + E*Ay) + g*E*A*dB*zfy;
            fz = -g*E*A*dB;
        }
        else
        {
            // uniform head difference dh over the smoothed footprint
            footprint_weight(p->XP[IP],p->YP[JP],A,Ax,Ay);
            
            if(A<=0.0)
            continue;
            
            const double B  = smoothstep(sz);
            const double dB = sz<delta ? indicator(fabs(sz))/(1.5*delta) : 0.0;
            
            d->MCHI[IJK] = MAX(d->MCHI[IJK], A*B);
            
            // f = -grad(p_m)/rho
            fx =  g*dh*Ax*B + g*dh*A*dB*zfx;
            fy =  g*dh*Ay*B + g*dh*A*dB*zfy;
            fz = -g*dh*A*dB;
        }
        
        d->U[IJK] += a*fx;
        UH[IJK]   += a*fx*WL(i,j);
        
        if(p->j_dir==1)
        {
        d->V[IJK] += a*fy;
        VH[IJK]   += a*fy*WL(i,j);
        }
        
        d->W[IJK] += a*fz;
        WH[IJK]   += a*fz*WL(i,j);
    }
}
