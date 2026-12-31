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

#include"dem_f.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice.h"
#include"vrans_definitions.h"
#include<mpi.h>

// ---------------------------------------------------------------------------------------------
// fluid data at the particles: velocity and voidage at the centroid, submerged volume and
// hydrostatic buoyancy from the volume quadrature against the NHFLOW free surface
// ---------------------------------------------------------------------------------------------

void dem_f::fluid_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const int nv = 24 + nlift + nacc;     // 0-13 the base sums; E 26: 14-16 sum qw u_q, 17 sum qw, 18-20 sum qw r x u_q, 21-23 sum qw r; 24-32 lift samples (E 32, E 33); 33-35 (u - v).grad u (E 22)
    bool dolift = liftmodel>0 || magnus>0;

    // fluid velocity for the lift samples: zero inside the bed and the solids, and between the bed and
    // the centre of the first sigma layer linear to zero at the bed (no-slip; the interpolation alone
    // holds the value of the first layer down to the bed)
    auto uat = [&](const dem_vec &x) -> dem_vec
    {
        dem_vec np;
        if(wallphi_nhflow(p,d,x(0),x(1),x(2))<=0.0 || planephi(x,np)<=0.0)
        return dem_vec::Zero();
        double zb = p->ccslipol4(d->bed,x(0),x(1));
        double zc = zb + 0.5*p->DZN[0+marge]*p->ccslipol4(d->WL,x(0),x(1));
        double f = 1.0, z = x(2);
        if(z<zc && zc>zb)
        {
            f = std::max(0.0,(z-zb)/(zc-zb));
            z = zc;
        }
        return f*dem_vec(p->ccipol4V(d->U,d->WL,d->bed,x(0),x(1),z),
                         p->j_dir==1 ? p->ccipol4V(d->V,d->WL,d->bed,x(0),x(1),z) : 0.0,
                         p->ccipol4V(d->W,d->WL,d->bed,x(0),x(1),z));
    };
    vector<double> buf(nb*nv,0.0);
    dem_vec g(p->W20,p->W21,p->W22);

    // Ambient water level around a particle, from a ring of samples around it (sums for the mean and
    // the least-squares plane):
    // - resolved particles force the fluid inside them, including the free surface in their footprint;
    //   their hydrostatic buoyancy uses the mean level of the ring
    // - floating unresolved particles act on the fluid with their reaction force (two-way). The water
    //   level this makes at the particle rises with the particle's own upward velocity, and a
    //   buoyancy taken from it feeds the heave (measured for a floe of 0.1 m in still water: the level
    //   at the floe has a part of 0.0099 s x its velocity, a force of +0.48 kg/s x velocity against
    //   -0.36 kg/s from the fluid acceleration: the heave grows). Their buoyancy uses the plane
    //   through rings outside the exchange kernel: the level and the slope of the waves without the
    //   particle's own disturbance. Fully submerged particles need no level and are left out
    const int nrv = 18;
    vector<double> ring(nrv*nb,0.0);
    vector<double> ringrad(nb,0.0);
    vector<char> afloat(nb,0);
    const int nring = 24;
    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];
        if(!B.active || B.fixed || coupling==0)
        continue;

        const dem_shape &S = core.shapes[B.shape];
        bool large = core.bodies[n].cpl.basemode==1;
        // unresolved, two-way and not fully submerged at the last step (all particles at the first step)
        afloat[n] = !large && fluidcoupled(B) && core.bodies[n].cpl.vsub < 0.999999*S.volume;
        if(!large && !afloat[n])
        continue;

        // resolved: two cells outside the particle; floating: one cell outside the exchange kernel
        double rr = large ? S.rbound + 2.0*dxs : std::max(S.rbound,kradius(n)) + dxs;
        ringrad[n] = rr;
        // floating particles: a second ring of twice the radius (see ringplane)
        for(int ir=0; ir<(afloat[n] ? 2 : 1); ++ir)
        {
            double *r = &ring[nrv*n + 9*ir];
            double ra = (ir+1)*rr;
            for(int m=0; m<nring; ++m)
            {
                double phi = 2.0*3.14159265358979323846*m/nring;
                double ex = ra*cos(phi);
                double ey = p->j_dir==1 ? ra*sin(phi) : 0.0;
                double xr = B.x(0) + ex;
                double yr = B.x(1) + ey;
                if(p->j_dir==0 && m%(nring/2)!=0)
                continue;
                if(!owns(p,xr,yr,B.x(2)))
                continue;
                double eta = p->ccslipol4(d->WL,xr,yr) + p->ccslipol4(d->bed,xr,yr);
                r[0] += eta;
                r[1] += 1.0;
                r[2] += ex;      r[3] += ey;
                r[4] += ex*ex;   r[5] += ex*ey;   r[6] += ey*ey;
                r[7] += ex*eta;  r[8] += ey*eta;
            }
        }
    }
    reduce_owner(pgc,ring,nrv,true,false);

    // water level at the horizontal offset (ex,ey) from the centroid of particle n: least-squares plane
    // through the samples of a ring. The mean and the slope of a ring of radius r in a wave are low by
    // (k r)^2/4 and (k r)^2/8 of their values (in a flume (k r)^2/2 and (k r)^2/6); with the second
    // ring of radius 2 r, (4 P_r - P_2r)/3 takes this error out
    auto plane = [&](const double *r, double rad, double ex, double ey)
    {
        double N = r[1];
        double mean = r[0]/N, mx = r[2]/N, my = r[3]/N;
        double sxx = r[4]-N*mx*mx, sxy = r[5]-N*mx*my, syy = r[6]-N*my*my;
        double bx = r[7]-mx*r[0], by = r[8]-my*r[0];
        double tol = 1.0e-6*N*rad*rad;
        double gx=0.0, gy=0.0;
        double det = sxx*syy - sxy*sxy;
        if(det>tol*tol)
        {
            gx = (bx*syy - by*sxy)/det;
            gy = (by*sxx - bx*sxy)/det;
        }
        else if(sxx>tol)
        gx = bx/sxx;
        else if(syy>tol)
        gy = by/syy;
        return mean + gx*(ex-mx) + gy*(ey-my);
    };
    auto ringplane = [&](int n, double ex, double ey)
    {
        const double *r = &ring[nrv*n];
        double p1 = plane(r,ringrad[n],ex,ey);
        // the second ring only when it is as complete as the first (walls, dry cells)
        if(r[9+1]<r[1]-0.5 || r[9+1]<0.5)
        return p1;
        return (4.0*p1 - plane(r+9,2.0*ringrad[n],ex,ey))/3.0;
    };

    // NHFLOW has no free surface inside a forced particle: resolved forcing is used only while the
    // particle is fully submerged, surface-piercing particles are treated as unresolved
    for(int n=0; n<nb; ++n)
    {
        dem_body &B = core.bodies[n];
        if(B.ghost || core.bodies[n].cpl.basemode!=1 || ring[nrv*n+1]<0.5)
        continue;

        double eta = ring[nrv*n]/ring[nrv*n+1];
        int mode = (B.x(2) + core.shapes[B.shape].rbound < eta - dxs) ? 1 : 0;
        if(mode!=B.mode)
        {
            B.mode = mode;
            core.bodies[n].cpl.Ifl_valid = false;
            if((B.tier==1 && p->mpirank==0) || (B.tier==0 && B.owner==p->mpirank))
            cout<<"DEM: particle "<<B.id<<(mode==1 ? " submerged, resolved coupling" : " surface-piercing, unresolved coupling")<<endl;
        }
    }

    // ghosts need the new mode before the forcing and the internal momentum of this step
    {
        vector<double> md(2*nb,0.0);
        for(int n=0; n<nb; ++n)
        {
            md[2*n]   = core.bodies[n].mode;
            md[2*n+1] = core.bodies[n].cpl.Ifl_valid ? 1.0 : 0.0;
        }
        owner_to_ghosts(pgc,md,2);
        for(int n=0; n<nb; ++n)
        if(core.bodies[n].ghost)
        {
            core.bodies[n].mode = int(llround(md[2*n]));
            core.bodies[n].cpl.Ifl_valid = md[2*n+1]>0.5;
        }
    }

    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];
        // fixed particles need fluid data only for their drag (E 29) or porosity (E 28 2), and resolved
        // ones for the buoyancy in their force output
        if(!B.active || coupling==0 || (B.fixed && fixeddrag==0 && pormode!=2 && B.mode!=1))
        continue;

        double *b = &buf[n*nv];

        if(owns(p,B.x(0),B.x(1),B.x(2)))
        {
            b[0] = p->ccipol4V(d->U,d->WL,d->bed,B.x(0),B.x(1),B.x(2));
            b[1] = p->j_dir==1 ? p->ccipol4V(d->V,d->WL,d->bed,B.x(0),B.x(1),B.x(2)) : 0.0;
            b[2] = p->ccipol4V(d->W,d->WL,d->bed,B.x(0),B.x(1),B.x(2));
            b[3] = p->W1;
            b[4] = p->W2;
            b[5] = 1.0 - std::max(0.0,p->ccipol4V(ALPHAV,d->WL,d->bed,B.x(0),B.x(1),B.x(2)) - core.bodies[n].cpl.aself);
            b[6] = 1.0;

            // water level above the particle: the velocity gradient is sampled in the water
            double etac = p->ccslipol4(d->WL,B.x(0),B.x(1)) + p->ccslipol4(d->bed,B.x(0),B.x(1));

            if(dolift && !B.fixed && B.mode==0)
            lift_sample(n,uat,etac,&b[24]);

            if(fluidacc==1 && !B.fixed && B.mode==0 && core.bodies[n].cpl.fluidcount>0)
            acc_sample(n,uat,selfcorrected(B) ? undisturbed(n,B.cpl.ufl) : B.cpl.ufl,etac,&b[24+nlift]);
        }

        // resolved particles (large and fully submerged) force the fluid in their footprint: ambient
        // water level from the ring, avoids self-interaction. A large surface-piercing particle is
        // coupled one-way and does not disturb the water level, so it takes the local level at each
        // quadrature point: it follows the slope of waves longer than itself and averages shorter ones
        bool useRing = core.bodies[n].cpl.basemode==1 && B.mode==1 && ring[nrv*n+1]>0.5;
        double etaring = useRing ? ring[nrv*n]/ring[nrv*n+1] : 0.0;
        bool usePlane = afloat[n] && ring[nrv*n+1]>0.5;

        const dem_shape &S = core.shapes[B.shape];
        for(size_t q=0; q<S.qp.size(); ++q)
        {
            dem_vec r = B.R*S.qp[q];
            dem_vec xq = B.x + r;
            if(!owns(p,xq(0),xq(1),xq(2)))
            continue;

            double eta = useRing ? etaring : usePlane ? ringplane(n,r(0),r(1)) : p->ccslipol4(d->WL,xq(0),xq(1)) + p->ccslipol4(d->bed,xq(0),xq(1));

            // the quadrature cell counts with its wet fraction: the submerged volume follows the water
            // level continuously (a point in/out test moves it in steps of a layer of cells)
            double hz;
            double wet = S.wet_fraction(B.R,xq(2),eta,hz);
            if(wet<=0.0)
            continue;
            double wq = wet*S.qw[q];

            dem_vec F = -wq*p->W1*g;
            dem_vec T = r.cross(F);
            b[7]+=F(0); b[8]+=F(1); b[9]+=F(2);
            b[10]+=T(0); b[11]+=T(1); b[12]+=T(2);
            b[13]+=wq;

            // E 26: fluid velocity at the submerged quadrature points (at the centre of the wet part)
            if(multipoint==1 && !useRing)
            {
                double zs = xq(2) - 0.5*(1.0-wet)*hz;
                dem_vec uq(p->ccipol4V(d->U,d->WL,d->bed,xq(0),xq(1),zs),
                           p->j_dir==1 ? p->ccipol4V(d->V,d->WL,d->bed,xq(0),xq(1),zs) : 0.0,
                           p->ccipol4V(d->W,d->WL,d->bed,xq(0),xq(1),zs));
                dem_vec rq = p->j_dir==1 ? r : dem_vec(r(0),0.0,r(2));
                dem_vec m = rq.cross(uq);
                for(int c=0; c<3; ++c)
                {
                    b[14+c] += wq*uq(c);
                    b[18+c] += wq*m(c);
                    b[21+c] += wq*rq(c);
                }
                b[17] += wq;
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
            core.bodies[n].cpl.ufl = dem_vec(b[0],b[1],b[2])/double(cnt);
            core.bodies[n].cpl.rhof = b[3]/double(cnt);
            core.bodies[n].cpl.nuf = b[4]/double(cnt);
            core.bodies[n].cpl.epsf = std::max(0.0,std::min(1.0,b[5]/double(cnt)));
        }
        core.bodies[n].cpl.ufl_valid = wasvalid && cnt>0;

        core.bodies[n].cpl.Fb = dem_vec(b[7],b[8],b[9]);
        core.bodies[n].cpl.Tb = dem_vec(b[10],b[11],b[12]);
        core.bodies[n].cpl.vsub = b[13];

        if(dolift)
        lift_store(n,&b[24],cnt);

        core.bodies[n].cpl.aconv = cnt>0 ? dem_vec(dem_vec(b[24+nlift],b[25+nlift],b[26+nlift])/double(cnt)) : dem_vec(dem_vec::Zero());

        // E 36: the fluid velocity and the convective acceleration without the particle's own
        // disturbance (as in fluid_cfd; centroid exchange only, see selfcorrected)
        if(cnt>0 && selfcorrected(core.bodies[n]))
        {
            core.bodies[n].cpl.uund = undisturbed(n,core.bodies[n].cpl.ufl);
            if(fluidacc==1)
            core.bodies[n].cpl.aconv -= self_convective(n,core.bodies[n].cpl.uund - core.bodies[n].v);
        }

        // E 26: volume-averaged fluid velocity over the submerged part, and the moment of the
        // velocity variation over the particle (gives the drag torque of a non-uniform flow)
        core.bodies[n].cpl.vq = b[17];
        core.bodies[n].cpl.Aq.setZero();
        if(multipoint==1 && b[17]>0.0)
        {
            dem_vec um = dem_vec(b[14],b[15],b[16])/b[17];
            core.bodies[n].cpl.ufl = um;
            core.bodies[n].cpl.Aq = dem_vec(b[18],b[19],b[20]) - dem_vec(b[21],b[22],b[23]).cross(um);
        }
    }
}

// ---------------------------------------------------------------------------------------------
// 4-point Peskin kernel (Peskin 2002), spreading of a point load onto the sigma grid (E 26):
// horizontal weights normalised over the wet columns of the 4 x 4 stencil, vertical weights
// normalised within each column (as in the rodtree coupling). The functor is called for every
// interior cell with the weight of the cell (sum 1 over all ranks) and the cell volume.
// ---------------------------------------------------------------------------------------------

double dem_f::peskin(double r) const
{
    r = fabs(r);
    if(r<1.0)
    return 0.125*(3.0 - 2.0*r + sqrt(std::max(0.0,1.0 + 4.0*r - 4.0*r*r)));
    if(r<2.0)
    return 0.125*(5.0 - 2.0*r - sqrt(std::max(0.0,-7.0 + 12.0*r - 4.0*r*r)));
    return 0.0;
}

template<class F> void dem_f::peskin_spread(lexer *p, fdm_nhf *d, const dem_vec &x, F &&add)
{
    int ic = p->posc_i(x(0));
    int jc = p->j_dir==1 ? p->posc_j(x(1)) : 0;
    int nj = p->j_dir==1 ? 5 : 1;

    double wx[5], wy[5];
    int ii[5], jj[5];
    for(int a=0; a<5; ++a)
    {
        ii[a] = ic - 2 + a;
        wx[a] = 0.0;
        if(ii[a]>=-marge && ii[a]<p->knox+marge)
        wx[a] = peskin((p->XP[ii[a]+marge] - x(0))/p->DXN[ii[a]+marge]);
    }
    for(int b=0; b<nj; ++b)
    {
        jj[b] = p->j_dir==1 ? jc - 2 + b : 0;
        wy[b] = 1.0;
        if(p->j_dir==1)
        {
            wy[b] = 0.0;
            if(jj[b]>=-marge && jj[b]<p->knoy+marge)
            wy[b] = peskin((p->YP[jj[b]+marge] - x(1))/p->DYN[jj[b]+marge]);
        }
    }

    // horizontal normalisation over the wet columns (ghost columns included, same on all ranks)
    double wsum = 0.0;
    for(int a=0; a<5; ++a)
    for(int b=0; b<nj; ++b)
    {
        if(wx[a]*wy[b]<=0.0)
        continue;
        i = ii[a]; j = jj[b];
        if(p->wet[IJ]>0)
        wsum += wx[a]*wy[b];
    }
    if(wsum<=1.0e-12)
    return;

    for(int a=0; a<5; ++a)
    for(int b=0; b<nj; ++b)
    {
        double wh = wx[a]*wy[b]/wsum;
        if(wh<=0.0 || ii[a]<0 || ii[a]>=p->knox || jj[b]<0 || jj[b]>=p->knoy)
        continue;
        i = ii[a]; j = jj[b];
        if(p->wet[IJ]==0)
        continue;

        // vertical weights within the column
        double wz[512];
        int nk = std::min(p->knoz,512);
        double zsum = 0.0;
        for(k=0; k<nk; ++k)
        {
            wz[k] = 0.0;
            if(p->flag4[IJK]<=0)
            continue;
            double dz = p->DZN[KP]*d->WL(i,j);
            if(dz<=1.0e-12)
            continue;
            wz[k] = peskin((p->ZSP[IJK] - x(2))/dz);
            zsum += wz[k];
        }
        if(zsum<=1.0e-12)
        continue;

        for(k=0; k<nk; ++k)
        if(wz[k]>0.0)
        {
            double vol = p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*d->WL(i,j);
            add(wh*wz[k]/zsum, vol);
        }
    }
}

bool dem_f::fluidcoupled(const dem_body &B) const
{
    // unresolved momentum exchange: moving particles, fixed ones with E 29 (fixed particles larger
    // than E 12 cells, e.g. boxes that only give a contact surface, stay out)
    return B.active && B.mode==0 && B.cpl.basemode!=1
        && (!B.fixed || (fixeddrag==1 && core.shapes[B.shape].deq<=hybrid_ratio*dxs));
}

// ---------------------------------------------------------------------------------------------
// unresolved particles: reaction force and solid fraction spread to the sigma grid
// ---------------------------------------------------------------------------------------------

void dem_f::feedback_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    LOOP
    {
        SX[IJK] = 0.0;
        SY[IJK] = 0.0;
        SZ[IJK] = 0.0;
        SD[IJK] = 0.0;
        ALPHAV[IJK] = 0.0;
    }

    // velocities the reaction is evaluated with, for the point-implicit drag in the RK stages
    if(fimplicit==1)
    LOOP
    {
        UFB[IJK] = d->U[IJK];
        VFB[IJK] = d->V[IJK];
        WFB[IJK] = d->W[IJK];
    }

    if(coupling==0 || coupling==2)
    return;

    // which particles take part: momentum exchange, voidage for the drag law, porosity
    auto voidb = [&](const dem_body &B) {return B.active && !B.fixed && B.mode==0 && B.cpl.basemode!=1;};
    auto porb  = [&](const dem_body &B) {return pormode>0 && B.active && B.mode==0 && B.cpl.basemode!=1
                                          && (!B.fixed || (pormode==2 && core.shapes[B.shape].deq<=hybrid_ratio*dxs));};

    int i0,i1,j0,j1,k0,k1;
    vector<double> sw(nb,0.0);       // kernel sums: momentum kernel

    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];

        // surface-piercing particles larger than the grid are coupled one-way (fluid to particle)
        if(!fluidcoupled(B))
        continue;

        double R = kradius(n);
        cellrange(p,n,R,i0,i1,j0,j1,k0,k1);

        for(i=i0; i<=i1; ++i)
        for(j=j0; j<=j1; ++j)
        for(k=k0; k<=k1; ++k)
        if(p->flag4[IJK]>0 && p->wet[IJ]>0)
        {
            double r = relpos(p,p->pos_x(),p->pos_y(),p->pos_z(),B.x).norm();
            double vol = p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*d->WL(i,j);
            sw[n] += kernel(r,R)*vol;
        }
    }

    reduce_owner(pgc,sw,1,true,false);

    // reaction force, submerged volume and drag coefficient at the owners, sent to the ghosts
    const int nf = 5;
    vector<double> ffp(nf*nb,0.0);
    for(int n=0; n<nb; ++n)
    {
        dem_body &B = core.bodies[n];
        if(B.ghost || !B.active || B.mode!=0)
        continue;
        dem_vec ap = (B.v - B.cpl.vprev)/p->dt;
        // with the particle volume as porosity (E 28) the flow has n grad p: the pressure gradient of the resistance is
        // on the solids already, and the reaction is the drag without it (n with the particle itself, aself)
        const double ec = std::max(0.2,std::min(1.0,B.cpl.epsf));
        const double K = porb(B) && PORFLOWNH ? std::max(0.2,ec-B.cpl.aself)*B.K : B.K;
        if(B.fixed)
        B.cpl.Ffp = fixeddrag==1 ? dem_vec(-K*B.uf) : dem_vec(dem_vec::Zero());
        else
        B.cpl.Ffp = -(K*(B.uf - B.v) + B.madd*(B.af - ap) + B.cpl.Flift);
        for(int q=0; q<3; ++q)
        ffp[nf*n+q] = B.cpl.Ffp(q);
        ffp[nf*n+3] = B.cpl.vsub;
        // drag coefficient with respect to the (superficial) fluid velocity
        ffp[nf*n+4] = K/ec;
    }
    owner_to_ghosts(pgc,ffp,nf);
    vector<double> kd(nb,0.0);
    for(int n=0; n<nb; ++n)
    {
        dem_body &B = core.bodies[n];
        if(B.ghost)
        {
            B.cpl.Ffp = dem_vec(ffp[nf*n],ffp[nf*n+1],ffp[nf*n+2]);
            B.cpl.vsub = ffp[nf*n+3];
        }
        kd[n] = ffp[nf*n+4];
    }

    const double rho = p->W1;
    for(int n=0; n<nb; ++n)
    {
        dem_body &B = core.bodies[n];
        if(!fluidcoupled(B) || sw[n]<=0.0)
        continue;

        double R = kradius(n);

        if(multipoint==0)
        {
            cellrange(p,n,R,i0,i1,j0,j1,k0,k1);

            for(i=i0; i<=i1; ++i)
            for(j=j0; j<=j1; ++j)
            for(k=k0; k<=k1; ++k)
            if(p->flag4[IJK]>0 && p->wet[IJ]>0)
            {
                double r = relpos(p,p->pos_x(),p->pos_y(),p->pos_z(),B.x).norm();
                double wk = kernel(r,R);
                if(wk>0.0)
                {
                    SX[IJK] += B.cpl.Ffp(0)*wk/(rho*sw[n]);
                    SY[IJK] += p->j_dir==1 ? B.cpl.Ffp(1)*wk/(rho*sw[n]) : 0.0;
                    SZ[IJK] += B.cpl.Ffp(2)*wk/(rho*sw[n]);
                    if(fimplicit==1)
                    {
                        double vol = p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*d->WL(i,j);
                        double sc = wk*vol/sw[n];
                        SD[IJK] += kd[n]*sc*sc/(rho*vol);
                    }
                }
            }
        }

        // E 26: the reaction is shared by the submerged quadrature points (by volume) and spread
        // from each of them with the Peskin kernel
        if(multipoint==1 && B.cpl.vsub>0.0)
        {
            const dem_shape &S = core.shapes[B.shape];
            for(size_t q=0; q<S.qp.size(); ++q)
            {
                dem_vec xq = B.x + B.R*S.qp[q];
                double eta = p->ccslipol4(d->WL,xq(0),xq(1)) + p->ccslipol4(d->bed,xq(0),xq(1));
                double hz;
                double wet = S.wet_fraction(B.R,xq(2),eta,hz);
                if(wet<=0.0)
                continue;
                xq(2) -= 0.5*(1.0-wet)*hz;
                double share = wet*S.qw[q]/B.cpl.vsub;
                dem_vec fq = share*B.cpl.Ffp;
                double kq = share*kd[n];
                peskin_spread(p,d,xq,[&](double wc, double vol)
                {
                    SX[IJK] += fq(0)*wc/(rho*vol);
                    SY[IJK] += p->j_dir==1 ? fq(1)*wc/(rho*vol) : 0.0;
                    SZ[IJK] += fq(2)*wc/(rho*vol);
                    if(fimplicit==1)
                    SD[IJK] += kq*wc*wc/(rho*vol);
                });
            }
        }
    }

    // solid fraction for the voidage in the drag law, with the wider kernel (E 25)
    vector<char> use(nb,0);
    for(int n=0; n<nb; ++n)
    use[n] = voidb(core.bodies[n]) ? 1 : 0;
    solidfraction_nhflow(p,d,pgc,use,ALPHAV,true);
    LOOP
    ALPHAV[IJK] = std::min(ALPHAV[IJK],0.8);

    pgc->start4V(p,ALPHAV,1);

    // E 28: particle volume as porosity of the NHFLOW flow (VRANS terms of NHFLOW). With VRANS porous structures (B 200 1)
    // the porosities multiply in the VRANS update, otherwise POR is set here
    if(pormode>0)
    {
        for(int n=0; n<nb; ++n)
        use[n] = porb(core.bodies[n]) ? 1 : 0;
        solidfraction_nhflow(p,d,pgc,use,ALPHAP,false);

        porinit = 1;
        LOOP
        d->PORDEM[IJK] = 1.0 - std::min(ALPHAP[IJK],0.7);

        if(p->B200==0)
        {
            LOOP
            d->POR[IJK] = d->PORDEM[IJK];
            pgc->start5Vfull(p,d->POR,1);
        }
    }
}

// ---------------------------------------------------------------------------------------------
// forcing inside the RK stages of the NHFLOW momentum step
// ---------------------------------------------------------------------------------------------

// The porosity follows a moving particle with the relaxation time E 30: NHFLOW has no dn/dt term (moving particles
// displace water), and a porosity that jumps with the particles makes spurious flow, which moves the particles further
// (stones in an armour layer displaced: 23 of 36 with the porosity at once, 1 of 36 with a frozen one). The delay is that
// of the place of the particle, at most one cell
void dem_f::porosity_place(lexer *p)
{
    if(pormode==0 || solver!=5)
    return;

    const double r = p->E30<=0.0 ? 1.0 : std::min(1.0,p->dt/p->E30);
    for(auto &B : core.bodies)
    {
        if(B.ghost)
        continue;
        dem_vec lag = (1.0-r)*(B.cpl.xpor - B.x);
        const double l = lag.norm();
        if(l>dxs)
        lag *= dxs/l;
        B.cpl.xpor = B.x + lag;
    }
}

// The solid fraction of the particles in the cells: the whole volume of a particle spread with the kernel, in
// proportion to the part of the kernel in each cell above the bed. So particles at rest give a solid fraction that is
// fixed in space, whatever the water level is. (Before, the submerged volume was spread over the cells below the water level,
// and the delay E 30 of the porosity was that of the sigma layers. In the thin water between the stones of a slope at
// run-down a few drops of water then carried the volume of the stones: the voidage in the drag law fell to its lower limit,
// and a column that sank from 30 to 3 mm kept the porosity of its layers, from 0.8 to 0.45 within 3 mm. Jets of up to
// 13 m/s threw the armour off.)
// voidage true: the solid fraction for the drag law, at the place of the particle; the
// own share of the particle at its centre goes to dem_cpl::aself. false: the porosity of the flow, at dem_cpl::xpor
void dem_f::solidfraction_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, const vector<char> &use, double *A, bool voidage)
{
    LOOP
    A[IJK] = 0.0;

    // integral of the kernel (1 - (h2 + z^2)/R^2)^2 between the heights z0 and z1 above the centre
    auto part = [&](double h2, double z0, double z1, double R)
    {
        if(h2>=R*R)
        return 0.0;
        const double c = sqrt(R*R-h2);
        z0 = std::max(z0,-c);
        z1 = std::min(z1,c);
        if(z1<=z0)
        return 0.0;
        const double a = 1.0 - h2/(R*R), b = 1.0/(R*R);
        auto F = [&](double z) {return z*(a*a + z*z*(-2.0*a*b/3.0 + z*z*b*b/5.0));};
        return F(z1) - F(z0);
    };

    int i0,i1,j0,j1,k0,k1;
    vector<double> all(nb,0.0), own(nb,0.0);
    for(int turn=0; turn<2; ++turn)
    {
        for(int n=0; n<nb; ++n)
        {
            if(!use[n] || (turn==1 && all[n]<=0.0))
            continue;
            const dem_body &B = core.bodies[n];
            const dem_vec &x = voidage ? B.x : B.cpl.xpor;
            const double R = vradius(n);
            const bool here = voidage && owns(p,B.x(0),B.x(1),B.x(2));
            const int ic = here ? p->posc_i(B.x(0)) : -1, jc = here && p->j_dir==1 ? p->posc_j(B.x(1)) : 0;
            cellrange(p,n,R+dxs,i0,i1,j0,j1,k0,k1);
            for(i=i0; i<=i1; ++i)
            for(j=j0; j<=j1; ++j)
            {
                k = p->knoz-1;
                if(p->flag4[IJK]<=0)
                continue;
                const dem_vec c = relpos(p,p->pos_x(),p->pos_y(),0.0,x);
                const double h2 = c(0)*c(0) + c(1)*c(1), zb = d->bed(i,j) + c(2);
                if(h2>=R*R)
                continue;
                if(turn==0)
                {
                    all[n] += p->DXN[IP]*p->DYN[JP]*part(h2,zb,R,R);
                    continue;
                }
                const double WL = d->WL(i,j);
                for(k=0; k<p->knoz; ++k)
                {
                    const double z0 = zb + p->ZN[KP]*WL, dz = p->DZN[KP]*WL;
                    if(dz<=0.0)
                    continue;
                    const double a = core.shapes[B.shape].volume*part(h2,z0,z0+dz,R)/(dz*all[n]);
                    A[IJK] += a;
                    if(i==ic && j==jc && (z0+dz>0.0 || k==p->knoz-1) && (z0<=0.0 || k==0))
                    own[n] = a;
                }
            }
        }
        if(turn==0)
        reduce_owner(pgc,all,1,true,false);
    }

    if(voidage)
    {
        reduce_owner(pgc,own,1,true,false);
        for(int n=0; n<nb; ++n)
        core.bodies[n].cpl.aself = own[n];
    }
}

void dem_f::forcing_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, double alpha,
                           double *UH, double *VH, double *WH, slice &WL, bool finalize, bool reforce)
{
    if(!initialized || coupling==0)
    return;

    double starttime = pgc->timer();

    // unresolved: momentum source (once per stage, not in the re-forcing after the projection)
    if((coupling==1 || coupling==3) && !reforce)
    LOOP
    {
        // with the particle porosity (E 28) the source is a force per total volume and gets the
        // VRANS inertia factor of NHFLOW per fluid volume: CPOR/n (1 without VRANS structures)
        double fp = pormode>0 ? CPORNH/PORVALNH : 1.0;
        double a = alpha*p->dt*fp;

        if(fimplicit==1 && SD[IJK]>0.0)
        {
            // point-implicit drag: f(u) = S - D (u - u_fb)
            double den = 1.0 + a*SD[IJK];
            double un = (d->U[IJK] + a*(SX[IJK] + SD[IJK]*UFB[IJK]))/den;
            double vn = (d->V[IJK] + a*(SY[IJK] + SD[IJK]*VFB[IJK]))/den;
            double wn = (d->W[IJK] + a*(SZ[IJK] + SD[IJK]*WFB[IJK]))/den;
            if(p->j_dir==0)
            vn = d->V[IJK];

            UH[IJK] += (un - d->U[IJK])*WL(i,j);
            VH[IJK] += (vn - d->V[IJK])*WL(i,j);
            WH[IJK] += (wn - d->W[IJK])*WL(i,j);
            d->U[IJK] = un;
            d->V[IJK] = vn;
            d->W[IJK] = wn;
            continue;
        }

        d->U[IJK] += a*SX[IJK];
        UH[IJK]   += a*SX[IJK]*WL(i,j);

        d->V[IJK] += a*SY[IJK];
        VH[IJK]   += a*SY[IJK]*WL(i,j);

        d->W[IJK] += a*SZ[IJK];
        WH[IJK]   += a*SZ[IJK]*WL(i,j);
    }

    // resolved: direct forcing, here the interior of the particle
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

        for(i=i0; i<=i1; ++i)
        for(j=j0; j<=j1; ++j)
        for(k=k0; k<=k1; ++k)
        {
            if(p->flag4[IJK]<=0 || p->wet[IJ]==0)
            continue;

            dem_vec r = relpos(p,p->pos_x(),p->pos_y(),p->pos_z(),B.x);
            if(r.squaredNorm()>rlim*rlim)
            continue;

            double H = heaviside(bodydist(B,r),eps);
            if(H<=0.0)
            continue;

            dem_vec ub = B.v + B.w.cross(r);
            const double Hf = forced(B,r);
            dem_vec f;
            f(0) = Hf*(ub(0) - d->U[IJK])/(alpha*p->dt);
            f(1) = p->j_dir==1 ? Hf*(ub(1) - d->V[IJK])/(alpha*p->dt) : 0.0;
            f(2) = Hf*(ub(2) - d->W[IJK])/(alpha*p->dt);

            d->U[IJK] += alpha*p->dt*f(0);
            d->V[IJK] += alpha*p->dt*f(1);
            d->W[IJK] += alpha*p->dt*f(2);
            UH[IJK] += alpha*p->dt*f(0)*WL(i,j);
            VH[IJK] += alpha*p->dt*f(1)*WL(i,j);
            WH[IJK] += alpha*p->dt*f(2)*WL(i,j);

            // forcing before the projection and re-forcing after it (the latter carries the
            // non-hydrostatic pressure impulse) both belong to the hydrodynamic force
            {
                double dV = p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*WL(i,j);
                dem_vec dF = -p->W1*f*dV;
                core.bodies[n].cpl.Fs[st] += dF;
                core.bodies[n].cpl.Ts[st] += r.cross(dF);
                if(finalize && !reforce)
                {
                    core.bodies[n].cpl.mfl += p->W1*H*dV;
                    core.bodies[n].cpl.hvol += H*dV;
                }
            }
        }
    }

    // the surface of the particles (halo exchange: on all ranks)
    if(coupling==2 || coupling==3)
    markers_nhflow(p,d,pgc,alpha*p->dt,st,UH,VH,WH,WL);

    // global condition: combine_stages communicates
    if(finalize && reforce && (coupling==2 || coupling==3))
    combine_stages(p,pgc,iter,alpha);

    pgc->start4V(p,d->U,10);
    pgc->start4V(p,d->V,11);
    pgc->start4V(p,d->W,12);
    pgc->start4V(p,UH,14);
    pgc->start4V(p,VH,15);
    pgc->start4V(p,WH,16);

    p->dftime += pgc->timer()-starttime;
}

// ---------------------------------------------------------------------------------------------
// contacts with the NHFLOW bed and solid level set
// ---------------------------------------------------------------------------------------------

// lowest point of the bed (it may move, sediment transport), or of a wall plane of dem.txt under the
// domain that lies lower and carries particles: far below it a particle is lost (outside)
void dem_f::floor_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    double z = 1.0e30;
    SLICELOOP4
    z = std::min(z,double(d->bed(i,j)));
    z = pgc->globalmin(z);

    for(const auto &P : core.planes)
    if(P.n(2)>0.1)
    for(int c=0; c<4; ++c)
    {
        double x = c%2==0 ? p->global_xmin : p->global_xmax;
        double y = c/2==0 ? p->global_ymin : p->global_ymax;
        z = std::min(z,(P.d - P.n(0)*x - P.n(1)*y)/P.n(2));
    }
    zfloor = z;
}

// SOLID is a level set only with the NHFLOW solid forcing (A 581-590); DIVEMesh solids
// (solidread) are part of the bed in NHFLOW and SOLID is not set
bool dem_f::solid_nhflow(lexer *p) const
{
    return (p->A581>0 || p->A583>0 || p->A584>0 || p->A585>0 || p->A586>0 || p->A587>0
         || p->A588>0 || p->A589>0 || p->A590>0) && p->A599!=1;
}

double dem_f::wallphi_nhflow(lexer *p, fdm_nhf *d, double x, double y, double z, int surf)
{
    if(surf==2)
    return p->ccipol4V(d->SOLID,d->WL,d->bed,x,y,z);

    // bed as a level set: vertical distance scaled by the slope
    double h = 0.5*dxs;
    double bed = p->ccslipol4(d->bed,x,y);
    double bx = (p->ccslipol4(d->bed,x+h,y) - p->ccslipol4(d->bed,x-h,y))/(2.0*h);
    double by = p->j_dir==1 ? (p->ccslipol4(d->bed,x,y+h) - p->ccslipol4(d->bed,x,y-h))/(2.0*h) : 0.0;
    double phi = (z-bed)/sqrt(1.0 + bx*bx + by*by);

    if(surf==0 && solid_nhflow(p))
    phi = std::min(phi,p->ccipol4V(d->SOLID,d->WL,d->bed,x,y,z));

    return phi;
}

void dem_f::walls_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double margin, vector<dem_contact> &cts)
{
    const bool has[3] = {false,true,solid_nhflow(p)};
    walls_grid(p,pgc,margin,cts,has,[&](double x, double y, double z, int surf) {return wallphi_nhflow(p,d,x,y,z,surf);});
}

// ---------------------------------------------------------------------------------------------
// resolved particles: fluid momentum and angular momentum inside the smoothed particle indicator
// ---------------------------------------------------------------------------------------------

void dem_f::internal_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(coupling==0 || coupling==1)
    return;

    int i0,i1,j0,j1,k0,k1;
    double eps = hs_factor*dxs;
    vector<double> buf(6*nb,0.0);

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
            if(p->flag4[IJK]<=0 || p->wet[IJ]==0)
            continue;

            dem_vec r = relpos(p,p->pos_x(),p->pos_y(),p->pos_z(),B.x);
            if(r.squaredNorm()>rlim*rlim)
            continue;

            double H = heaviside(bodydist(B,r),eps);
            if(H<=0.0)
            continue;

            dem_vec uc(d->U[IJK], p->j_dir==1 ? d->V[IJK] : 0.0, d->W[IJK]);
            dem_vec mom = p->W1*H*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]*d->WL(i,j)*uc;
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

        if(!core.bodies[n].cpl.Ifl_valid)
        {
            core.bodies[n].cpl.Ifl_old = core.bodies[n].cpl.Ifl;
            core.bodies[n].cpl.Lfl_old = core.bodies[n].cpl.Lfl;
            core.bodies[n].cpl.Ifl_valid = true;
        }
    }
}
