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

#include"dem_f.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"field1.h"
#include"field2.h"
#include"field3.h"
#include"field4a.h"
#include"levelset_solid_extend.h"
#include<mpi.h>

// ---------------------------------------------------------------------------------------------
// fluid data at the particles: velocity, density, viscosity, voidage at the centroid,
// buoyancy from the volume quadrature (unresolved particles)
// ---------------------------------------------------------------------------------------------

// The density of the fluid for the loads. Single phase (F 81 1, F 41 1, 2): the air has the density of the water
// there (driver_logic_cfd.cpp), and a particle in the air took the inertia of the water: it hung in it (an aluminium
// cylinder fell with 0.04 m/s). So the density of the water times the part of the cell below the free surface,
// 0 without water. Two phases: a->ro
field& dem_f::density_cfd(lexer *p, fdm *a)
{
    if(p->F30==0 || (p->F81!=1 && p->F41==0))
    return a->ro;

    if(ROW==nullptr)
    ROW = new field4a(p);

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    for(k=p->kmin; k<p->kmin+p->kmax; ++k)
    (*ROW)(i,j,k) = a->ro(i,j,k)*std::max(0.0,std::min(1.0,0.5 + a->phi(i,j,k)/dxs));

    // No water in the solids and the bed: the level set goes on into them (levelset_solid_extend), far from the water with
    // values above 0. The band of the indicator of a particle that lies on them (E 18) reaches into them, and a dry floor
    // took the particle for one in the water: a container on it was thrown about with up to 20 times its weight
    const bool sol = p->solidread==1, bed = p->toporead>0 || p->S10>0;

    if(sol || bed)
    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    for(k=p->kmin; k<p->kmin+p->kmax; ++k)
    {
    const double d = std::min(sol ? double(a->solid(i,j,k)) : dxs, bed ? double(a->topo(i,j,k)) : dxs);
    (*ROW)(i,j,k) *= std::max(0.0,std::min(1.0,0.5 + d/dxs));
    }

    return *ROW;
}

// The distance to the surface of a resolved particle, < 0 inside, r from its centre. In 2D (one cell across) without the
// end faces of a box or a cylinder that lies across: a particle as long as the cell is wide is nowhere deeper than half
// a cell, inside the band of the indicator (E 18), and the forcing then left 3 % of the velocity in the middle of the
// particle. Where the water surface goes on into a particle (PIC) the projection made more of it from stage to stage,
// up to 500 m/s (dam break with 10 layers of cylinders)
double dem_f::bodydist(const dem_body &B, const dem_vec &r) const
{
    const dem_shape &S = core.shapes[B.shape];
    const dem_vec y = B.R.transpose()*r;

    if(core.plane2D && S.type==DEM_CYLINDER && std::fabs(B.R(1,2))>0.999999)
    return std::sqrt(y(0)*y(0)+y(1)*y(1)) - S.dim(0);

    if(core.plane2D && S.type==DEM_BOX)
    for(int q=0; q<3; ++q)
    if(std::fabs(B.R(1,q))>0.999999)
    {
        const int q1 = (q+1)%3, q2 = (q+2)%3;
        const double d1 = std::fabs(y(q1)) - S.dim(q1), d2 = std::fabs(y(q2)) - S.dim(q2);
        return std::hypot(std::max(d1,0.0),std::max(d2,0.0)) + std::min(std::max(d1,d2),0.0);
    }

    return S.sdf(y);
}

// PIC (F 81 1, 2): the level set a->fb of the resolved particles (E 11 2, 3), < 0 inside. The particles of the water
// stay out of them, and the level set of the water continues into them (pic_dem_bodies, levelset_solid_extend.cpp)
void dem_f::bodies_cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    if(!pic_dem_bodies(p))
    return;

    const double far = 10.0*dxs;

    for(int q=0; q<p->imax*p->jmax*p->kmax; ++q)
    a->fb.V[q] = far;

    int i0,i1,j0,j1,k0,k1;

    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];
        if(!B.active || B.mode!=1)
        continue;

        const dem_shape &S = core.shapes[B.shape];
        cellrange(p,n,S.rbound+4.0*dxs,i0,i1,j0,j1,k0,k1);

        for(i=i0; i<=i1; ++i)
        for(j=j0; j<=j1; ++j)
        for(k=k0; k<=k1; ++k)
        a->fb(i,j,k) = std::min(a->fb(i,j,k),bodydist(B,relpos(p,p->pos_x(),p->pos_y(),p->pos_z(),B.x)));
    }

    pgc->start4a(p,a->fb,50);
}

void dem_f::ini_bodies_cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    if(!pic_dem_bodies(p))
    return;

    if(!initialized)
    {
        solver = 6;
        ini(p,pgc);
        ini_cfd(p,pgc);
        initialized = true;
        started = false;
    }

    bodies_cfd(p,a,pgc);
}

void dem_f::fluid_cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    const int nv = 14 + nlift + nacc;      // 14-22: lift samples (E 32, E 33); 23-25 (u - v).grad u (E 22)
    vector<double> buf(nb*nv,0.0);
    dem_vec g(p->W20,p->W21,p->W22);
    bool dolift = liftmodel>0 || magnus>0;
    field &rho = density_cfd(p,a);

    // fluid velocity for the lift samples: zero inside the bed and solids, and within half a cell of
    // them linear to zero at the wall (the interpolation across the wall would take the velocities of
    // the cells inside the bed): the velocity half a cell from the wall along its normal, scaled
    auto ucc = [&](const dem_vec &x) -> dem_vec
    {
        return dem_vec(p->ccipol1(a->u,x(0),x(1),x(2)),
                       p->j_dir==1 ? p->ccipol2(a->v,x(0),x(1),x(2)) : 0.0,
                       p->ccipol3(a->w,x(0),x(1),x(2)));
    };
    auto uat = [&](const dem_vec &x) -> dem_vec
    {
        // topo and solid level sets, and the wall planes of dem.txt
        dem_vec np = upvec;
        double phig = wallphi_cfd(p,a,x(0),x(1),x(2));
        double phip = planephi(x,np);
        double phi = std::min(phig,phip);
        if(phi<=0.0)
        return dem_vec::Zero();
        double del = 0.5*dxs;
        if(phi>=del)
        return ucc(x);
        dem_vec nw = np;
        if(phig<phip)
        {
            double h = 0.25*dxs;
            nw = dem_vec(wallphi_cfd(p,a,x(0)+h,x(1),x(2)) - wallphi_cfd(p,a,x(0)-h,x(1),x(2)),
                         p->j_dir==1 ? wallphi_cfd(p,a,x(0),x(1)+h,x(2)) - wallphi_cfd(p,a,x(0),x(1)-h,x(2)) : 0.0,
                         wallphi_cfd(p,a,x(0),x(1),x(2)+h) - wallphi_cfd(p,a,x(0),x(1),x(2)-h));
            double nn = nw.norm();
            nw = nn>1.0e-14 ? dem_vec(nw/nn) : upvec;
        }
        return (phi/del)*ucc(x + (del-phi)*nw);
    };

    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];
        if(!B.active || B.fixed || coupling==0)
        continue;

        double *b = &buf[n*nv];

        if(owns(p,B.x(0),B.x(1),B.x(2)))
        {
            b[0] = p->ccipol1(a->u,B.x(0),B.x(1),B.x(2));
            b[1] = p->j_dir==1 ? p->ccipol2(a->v,B.x(0),B.x(1),B.x(2)) : 0.0;
            b[2] = p->ccipol3(a->w,B.x(0),B.x(1),B.x(2));
            b[3] = p->ccipol4a(rho,B.x(0),B.x(1),B.x(2));
            b[4] = p->ccipol4a(a->visc,B.x(0),B.x(1),B.x(2));
            b[5] = 1.0 - std::max(0.0,p->ccipol4a(*ALPHA,B.x(0),B.x(1),B.x(2)) - core.bodies[n].cpl.aself);
            b[6] = 1.0;

            if(dolift && B.mode==0)
            lift_sample(n,uat,1.0e20,&b[14]);

            if(fluidacc==1 && B.mode==0 && core.bodies[n].cpl.fluidcount>0)
            acc_sample(n,uat,selfcorrected(B) ? undisturbed(n,B.cpl.ufl) : B.cpl.ufl,1.0e20,&b[14+nlift]);
        }

        if(B.mode==0)
        {
            const dem_shape &S = core.shapes[B.shape];
            for(size_t q=0; q<S.qp.size(); ++q)
            {
                dem_vec r = B.R*S.qp[q];
                dem_vec xq = B.x + r;
                if(!owns(p,xq(0),xq(1),xq(2)))
                continue;

                double ro = p->ccipol4a(rho,xq(0),xq(1),xq(2));
                dem_vec F = -S.qw[q]*ro*g;
                dem_vec T = r.cross(F);
                b[7]+=F(0); b[8]+=F(1); b[9]+=F(2);
                b[10]+=T(0); b[11]+=T(1); b[12]+=T(2);
                b[13]+=S.qw[q];
            }
        }
    }

    reduce_owner(pgc,buf,nv,false,false);

    for(int n=0; n<nb; ++n)
    {
        const double *b = &buf[n*nv];
        int cnt = int(b[6]+0.5);

        core.bodies[n].cpl.ufl_old = core.bodies[n].cpl.ufl;
        bool wasvalid = core.bodies[n].cpl.fluidcount>0;
        core.bodies[n].cpl.fluidcount = cnt;

        if(cnt>0)
        {
            core.bodies[n].cpl.rhof = b[3]/double(cnt);
            core.bodies[n].cpl.nuf = b[4]/double(cnt);
            core.bodies[n].cpl.epsf = std::max(0.0,std::min(1.0,b[5]/double(cnt)));

            core.bodies[n].cpl.ufl = dem_vec(b[0],b[1],b[2])/double(cnt);

            // unresolved: without the particle's own disturbance (E 36), for the drag and the lift of
            // this step. The fluid acceleration of E 22 keeps the change of the sampled velocity: the
            // estimate of the disturbance is steady and jumps with the reaction (a sphere landing on
            // the floor was thrown up again and again)
            if(selfcorrected(core.bodies[n]))
            core.bodies[n].cpl.uund = undisturbed(n,core.bodies[n].cpl.ufl);
        }
        core.bodies[n].cpl.ufl_valid = wasvalid && cnt>0;

        core.bodies[n].cpl.Fb = dem_vec(b[7],b[8],b[9]);
        core.bodies[n].cpl.Tb = dem_vec(b[10],b[11],b[12]);
        core.bodies[n].cpl.vsub = b[13];

        if(dolift)
        lift_store(n,&b[14],cnt);

        core.bodies[n].cpl.aconv = cnt>0 ? dem_vec(dem_vec(b[14+nlift],b[15+nlift],b[16+nlift])/double(cnt)) : dem_vec(dem_vec::Zero());

        // E 36: without the particle's own disturbance
        const dem_body &Bc = core.bodies[n];
        if(cnt>0 && fluidacc==1 && selfcorrected(Bc))
        core.bodies[n].cpl.aconv -= self_convective(n,Bc.cpl.uund - Bc.v);
    }
}

// ---------------------------------------------------------------------------------------------
// unresolved particles: reaction force and solid fraction spread to the grid
// ---------------------------------------------------------------------------------------------

void dem_f::feedback_cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    ULOOP
    (*Sx)(i,j,k) = 0.0;
    VLOOP
    (*Sy)(i,j,k) = 0.0;
    WLOOP
    (*Sz)(i,j,k) = 0.0;
    LOOP
    (*ALPHA)(i,j,k) = 0.0;

    if(coupling==0 || coupling==2)
    return;

    int i0,i1,j0,j1,k0,k1;
    vector<double> sw(4*nb,0.0);
    field &rho = density_cfd(p,a);

    // The reaction is shared among the cells by their mass: at the water surface the same acceleration for the water
    // and the air in the reach of the particle. Shared by volume, the air got forces made in the water, 800 times
    // its acceleration (a pile of spheres that stands out of the water: 500 m/s after two steps, with any time step)

    // pass 1: kernel sums, for the reaction with the density
    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];
        if(!B.active || B.fixed || B.mode!=0)
        continue;

        double R = kradius(n), Ra = vradius(n);
        cellrange(p,n,Ra,i0,i1,j0,j1,k0,k1);

        for(i=i0; i<=i1; ++i)
        for(j=j0; j<=j1; ++j)
        for(k=k0; k<=k1; ++k)
        {
            if(p->flag1[IJK]>0)
            sw[4*n+0] += 0.5*(rho(i,j,k)+rho(i+1,j,k))*kernel(relpos(p,p->pos1_x(),p->pos1_y(),p->pos1_z(),B.x).norm(),R)*p->DXP[IP]*p->DYN[JP]*p->DZN[KP];
            if(p->flag2[IJK]>0)
            sw[4*n+1] += 0.5*(rho(i,j,k)+rho(i,j+1,k))*kernel(relpos(p,p->pos2_x(),p->pos2_y(),p->pos2_z(),B.x).norm(),R)*p->DXN[IP]*p->DYP[JP]*p->DZN[KP];
            if(p->flag3[IJK]>0)
            sw[4*n+2] += 0.5*(rho(i,j,k)+rho(i,j,k+1))*kernel(relpos(p,p->pos3_x(),p->pos3_y(),p->pos3_z(),B.x).norm(),R)*p->DXN[IP]*p->DYN[JP]*p->DZP[KP];
            if(p->flag4[IJK]>0)
            sw[4*n+3] += kernel(relpos(p,p->pos_x(),p->pos_y(),p->pos_z(),B.x).norm(),Ra)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP];
        }
    }

    // kernel sums at the owners, then back to the ghosts
    reduce_owner(pgc,sw,4,true,false);

    // reaction force (drag and added mass) at the owners, sent to the ghosts
    vector<double> ffp(3*nb,0.0);
    for(int n=0; n<nb; ++n)
    {
        dem_body &B = core.bodies[n];
        if(B.ghost || !B.active || B.fixed || B.mode!=0)
        continue;
        dem_vec ap = (B.v - B.cpl.vprev)/p->dt;
        B.cpl.Ffp = -(B.K*(B.uf - B.v) + B.madd*(B.af - ap) + B.cpl.Flift);
        for(int q=0; q<3; ++q)
        ffp[3*n+q] = B.cpl.Ffp(q);
    }
    owner_to_ghosts(pgc,ffp,3);
    for(int n=0; n<nb; ++n)
    if(core.bodies[n].ghost)
    core.bodies[n].cpl.Ffp = dem_vec(ffp[3*n],ffp[3*n+1],ffp[3*n+2]);

    // pass 2: spread the reaction force and the solid volume on every copy of the particle
    for(int n=0; n<nb; ++n)
    {
        dem_body &B = core.bodies[n];
        B.cpl.aself = 0.0;
        if(!B.active || B.fixed || B.mode!=0)
        continue;

        const dem_shape &S = core.shapes[B.shape];

        double R = kradius(n), Ra = vradius(n);
        cellrange(p,n,Ra,i0,i1,j0,j1,k0,k1);

        // solid fraction with the wider kernel (E 25), own share at the centroid
        if(sw[4*n+3]>0.0)
        B.cpl.aself = S.volume*kernel(0.0,Ra)/sw[4*n+3];

        for(i=i0; i<=i1; ++i)
        for(j=j0; j<=j1; ++j)
        for(k=k0; k<=k1; ++k)
        {
            double wk;

            if(p->flag1[IJK]>0 && sw[4*n+0]>0.0)
            {
                wk = kernel(relpos(p,p->pos1_x(),p->pos1_y(),p->pos1_z(),B.x).norm(),R);
                (*Sx)(i,j,k) += core.bodies[n].cpl.Ffp(0)*wk/sw[4*n+0];
            }

            if(p->flag2[IJK]>0 && sw[4*n+1]>0.0 && p->j_dir==1)
            {
                wk = kernel(relpos(p,p->pos2_x(),p->pos2_y(),p->pos2_z(),B.x).norm(),R);
                (*Sy)(i,j,k) += core.bodies[n].cpl.Ffp(1)*wk/sw[4*n+1];
            }

            if(p->flag3[IJK]>0 && sw[4*n+2]>0.0)
            {
                wk = kernel(relpos(p,p->pos3_x(),p->pos3_y(),p->pos3_z(),B.x).norm(),R);
                (*Sz)(i,j,k) += core.bodies[n].cpl.Ffp(2)*wk/sw[4*n+2];
            }

            if(p->flag4[IJK]>0 && sw[4*n+3]>0.0)
            {
                wk = kernel(relpos(p,p->pos_x(),p->pos_y(),p->pos_z(),B.x).norm(),Ra);
                (*ALPHA)(i,j,k) += S.volume*wk/sw[4*n+3];
            }
        }
    }

    LOOP
    (*ALPHA)(i,j,k) = std::min((*ALPHA)(i,j,k),0.8);

    pgc->start4a(p,*ALPHA,1);
}

// ---------------------------------------------------------------------------------------------
// forcing inside the RK stages of the CFD momentum step
// ---------------------------------------------------------------------------------------------

void dem_f::forcing_cfd(lexer *p, fdm *a, ghostcell *pgc, int iter, double alpha, field &u, field &v, field &w, bool finalize)
{
    if(!initialized || coupling==0)
    return;

    double starttime = pgc->timer();
    field &rho = density_cfd(p,a);

    // unresolved: momentum source
    if(coupling==1 || coupling==3)
    {
        ULOOP
        u(i,j,k) += alpha*p->dt*(*Sx)(i,j,k);

        if(p->j_dir==1)
        VLOOP
        v(i,j,k) += alpha*p->dt*(*Sy)(i,j,k);

        WLOOP
        w(i,j,k) += alpha*p->dt*(*Sz)(i,j,k);
    }

    // single phase: the velocity at the start of the step, for internal_cfd
    if(iter==0 && coupling>=2 && &rho!=&a->ro)
    {
        const int size = p->imax*p->jmax*p->kmax;
        un[0].assign(a->u.V,a->u.V+size);
        un[1].assign(a->v.V,a->v.V+size);
        un[2].assign(a->w.V,a->w.V+size);
    }

    // resolved: direct forcing of the rigid body velocity, here the interior of the particle; single phase: the band of the
    // indicator with the interior (dem_f_markers.cpp)
    const bool band = &rho!=&a->ro;
    int i0,i1,j0,j1,k0,k1;
    double eps = hs_factor*dxs;
    int st = std::min(std::max(iter,0),2);

    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];
        if(!B.active || B.mode!=1 || coupling==1)
        continue;

        const dem_shape &S = core.shapes[B.shape];
        double rlim = S.rbound + eps;
        cellrange(p,n,rlim+dxs,i0,i1,j0,j1,k0,k1);

        auto forcepoint = [&](double xf, double yf, double zf, int comp, double uval, double &fval, double &Hval)
        {
            dem_vec r = relpos(p,xf,yf,zf,B.x);
            fval = 0.0;
            Hval = 0.0;
            if(r.squaredNorm()>rlim*rlim)
            return;
            Hval = band ? heaviside(bodydist(B,r),eps) : forced(B,r);
            if(Hval<=0.0)
            return;
            dem_vec ub = B.v + B.w.cross(r);
            fval = Hval*(ub(comp) - uval)/(alpha*p->dt);
        };

        for(i=i0; i<=i1; ++i)
        for(j=j0; j<=j1; ++j)
        for(k=k0; k<=k1; ++k)
        {
            double f,H;

            if(p->flag1[IJK]>0)
            {
                double xf=p->pos1_x(), yf=p->pos1_y(), zf=p->pos1_z();
                forcepoint(xf,yf,zf,0,u(i,j,k),f,H);
                if(H>0.0)
                {
                    u(i,j,k) += alpha*p->dt*f;
                    double dF = -0.5*(rho(i,j,k)+rho(i+1,j,k))*f*p->DXP[IP]*p->DYN[JP]*p->DZN[KP];
                    core.bodies[n].cpl.Fs[st](0) += dF;
                    core.bodies[n].cpl.Ts[st] += relpos(p,xf,yf,zf,B.x).cross(dem_vec(dF,0.0,0.0));
                }
            }

            if(p->flag2[IJK]>0 && p->j_dir==1)
            {
                double xf=p->pos2_x(), yf=p->pos2_y(), zf=p->pos2_z();
                forcepoint(xf,yf,zf,1,v(i,j,k),f,H);
                if(H>0.0)
                {
                    v(i,j,k) += alpha*p->dt*f;
                    double dF = -0.5*(rho(i,j,k)+rho(i,j+1,k))*f*p->DXN[IP]*p->DYP[JP]*p->DZN[KP];
                    core.bodies[n].cpl.Fs[st](1) += dF;
                    core.bodies[n].cpl.Ts[st] += relpos(p,xf,yf,zf,B.x).cross(dem_vec(0.0,dF,0.0));
                }
            }

            if(p->flag3[IJK]>0)
            {
                double xf=p->pos3_x(), yf=p->pos3_y(), zf=p->pos3_z();
                forcepoint(xf,yf,zf,2,w(i,j,k),f,H);
                if(H>0.0)
                {
                    w(i,j,k) += alpha*p->dt*f;
                    double dF = -0.5*(rho(i,j,k)+rho(i,j,k+1))*f*p->DXN[IP]*p->DYN[JP]*p->DZP[KP];
                    core.bodies[n].cpl.Fs[st](2) += dF;
                    core.bodies[n].cpl.Ts[st] += relpos(p,xf,yf,zf,B.x).cross(dem_vec(0.0,0.0,dF));
                }
            }

            if(finalize && p->flag4[IJK]>0)
            {
                dem_vec r = relpos(p,p->pos_x(),p->pos_y(),p->pos_z(),B.x);
                if(r.squaredNorm()<=rlim*rlim)
                {
                    double Hc = heaviside(bodydist(B,r),eps);
                    core.bodies[n].cpl.mfl += rho(i,j,k)*Hc*p->DXN[IP]*p->DYN[JP]*p->DZN[KP];
                    core.bodies[n].cpl.hvol += Hc*p->DXN[IP]*p->DYN[JP]*p->DZN[KP];
                }
            }
        }
    }

    // the surface of the particles (halo exchange: on all ranks)
    if((coupling==2 || coupling==3) && !band)
    markers_cfd(p,a,pgc,alpha*p->dt,st,rho,u,v,w);

    // global condition: combine_stages communicates
    if(finalize && (coupling==2 || coupling==3))
    combine_stages(p,pgc,iter,alpha);

    pgc->start1(p,u,10);
    pgc->start2(p,v,11);
    pgc->start3(p,w,12);

    p->fbtime += pgc->timer()-starttime;
}

// ---------------------------------------------------------------------------------------------
// contacts with the REEF3D topo and solid level sets
// ---------------------------------------------------------------------------------------------

double dem_f::wallphi_cfd(lexer *p, fdm *a, double x, double y, double z, int surf)
{
    double phi = 1.0e20;

    if((p->toporead>0 || p->S10>0) && surf!=2)
    phi = std::min(phi,p->ccipol4a(a->topo,x,y,z));

    if(p->solidread==1 && surf!=1)
    phi = std::min(phi,p->ccipol4a(a->solid,x,y,z));

    return phi;
}

void dem_f::walls_cfd(lexer *p, fdm *a, ghostcell *pgc, double margin, vector<dem_contact> &cts)
{
    const bool has[3] = {false,p->toporead>0 || p->S10>0,p->solidread==1};
    walls_grid(p,pgc,margin,cts,has,[&](double x, double y, double z, int surf) {return wallphi_cfd(p,a,x,y,z,surf);});
}

// ---------------------------------------------------------------------------------------------
// resolved particles: fluid momentum and angular momentum inside the smoothed particle indicator
// ---------------------------------------------------------------------------------------------

void dem_f::internal_cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    if(coupling==0 || coupling==1)
    return;

    int i0,i1,j0,j1,k0,k1;
    double eps = hs_factor*dxs;
    vector<double> buf(6*nb,0.0);
    field &rho = density_cfd(p,a);

    // Single phase (density_cfd): the change of the velocity over the step on the faces of the forcing, with the
    // particle and the water where they were in it. The difference of the momenta before and after has the water
    // as well that the level set puts into the particle or takes from it between two steps (v dm/dt)
    if(&rho!=&a->ro)
    {
        for(int n=0; n<nb && un[0].size()>0; ++n)
        {
            const dem_body &B = core.bodies[n];
            if(!B.active || B.mode!=1)
            continue;

            const dem_shape &S = core.shapes[B.shape];
            double rlim = S.rbound + eps;
            cellrange(p,n,rlim+dxs,i0,i1,j0,j1,k0,k1);

            auto face = [&](int c, double xf, double yf, double zf, double dv, double ro, double du)
            {
                dem_vec r = relpos(p,xf,yf,zf,B.x);
                if(r.squaredNorm()>rlim*rlim)
                return;
                dem_vec dI = dem_vec::Zero();
                dI(c) = heaviside(bodydist(B,r),eps)*ro*dv*du;
                dem_vec dL = r.cross(dI);
                for(int q=0; q<3; ++q)
                {
                    buf[6*n+q] += dI(q);
                    buf[6*n+3+q] += dL(q);
                }
            };

            for(i=i0; i<=i1; ++i)
            for(j=j0; j<=j1; ++j)
            for(k=k0; k<=k1; ++k)
            {
                if(p->flag1[IJK]>0)
                face(0,p->pos1_x(),p->pos1_y(),p->pos1_z(),p->DXP[IP]*p->DYN[JP]*p->DZN[KP],0.5*(rho(i,j,k)+rho(i+1,j,k)),a->u(i,j,k)-un[0][IJK]);
                if(p->flag2[IJK]>0 && p->j_dir==1)
                face(1,p->pos2_x(),p->pos2_y(),p->pos2_z(),p->DXN[IP]*p->DYP[JP]*p->DZN[KP],0.5*(rho(i,j,k)+rho(i,j+1,k)),a->v(i,j,k)-un[1][IJK]);
                if(p->flag3[IJK]>0)
                face(2,p->pos3_x(),p->pos3_y(),p->pos3_z(),p->DXN[IP]*p->DYN[JP]*p->DZP[KP],0.5*(rho(i,j,k)+rho(i,j,k+1)),a->w(i,j,k)-un[2][IJK]);
            }
        }

        reduce_owner(pgc,buf,6,false,false);

        for(int n=0; n<nb; ++n)
        {
            dem_cpl &c = core.bodies[n].cpl;
            if(core.bodies[n].ghost || !core.bodies[n].active || core.bodies[n].mode!=1)
            continue;
            c.Ifl_old = dem_vec::Zero();
            c.Lfl_old = dem_vec::Zero();
            c.Ifl = dem_vec(buf[6*n],buf[6*n+1],buf[6*n+2]);
            c.Lfl = dem_vec(buf[6*n+3],buf[6*n+4],buf[6*n+5]);
            c.Ifl_valid = un[0].size()>0;
        }
        return;
    }

    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];
        if(!B.active || B.mode!=1)
        continue;

        const dem_shape &S = core.shapes[B.shape];
        double rlim = S.rbound + eps;
        cellrange(p,n,rlim+dxs,i0,i1,j0,j1,k0,k1);

        for(i=i0; i<=i1; ++i)
        for(j=j0; j<=j1; ++j)
        for(k=k0; k<=k1; ++k)
        {
            if(p->flag4[IJK]<=0)
            continue;

            dem_vec r = relpos(p,p->pos_x(),p->pos_y(),p->pos_z(),B.x);
            if(r.squaredNorm()>rlim*rlim)
            continue;

            double H = heaviside(bodydist(B,r),eps);
            if(H<=0.0)
            continue;

            dem_vec uc(0.5*(a->u(i,j,k)+a->u(i-1,j,k)), 0.5*(a->v(i,j,k)+a->v(i,j-1,k)), 0.5*(a->w(i,j,k)+a->w(i,j,k-1)));
            if(p->j_dir==0)
            uc(1) = 0.0;

            dem_vec mom = rho(i,j,k)*H*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*uc;
            dem_vec ang = r.cross(mom);
            for(int q=0; q<3; ++q)
            {
                buf[6*n+q] += mom(q);
                buf[6*n+3+q] += ang(q);
            }
        }
    }

    reduce_owner(pgc,buf,6,false,false);

    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];
        if(B.ghost || !B.active || B.mode!=1)
        continue;

        core.bodies[n].cpl.Ifl_old = core.bodies[n].cpl.Ifl;
        core.bodies[n].cpl.Lfl_old = core.bodies[n].cpl.Lfl;
        core.bodies[n].cpl.Ifl = dem_vec(buf[6*n],buf[6*n+1],buf[6*n+2]);
        core.bodies[n].cpl.Lfl = dem_vec(buf[6*n+3],buf[6*n+4],buf[6*n+5]);

        // first step: no history
        if(!core.bodies[n].cpl.Ifl_valid)
        {
            core.bodies[n].cpl.Ifl_old = core.bodies[n].cpl.Ifl;
            core.bodies[n].cpl.Lfl_old = core.bodies[n].cpl.Lfl;
            core.bodies[n].cpl.Ifl_valid = true;
        }
    }
}
