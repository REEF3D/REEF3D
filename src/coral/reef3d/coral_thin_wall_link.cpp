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

#include"coral/reef3d/coral_thin_wall.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice.h"
#include"nhflow_thinbody.h"
#include<mpi.h>
#include<cmath>
#include<iostream>
#include<algorithm>

// Link mode (membrane.dat 'mobility link').
//
// In the default layer mode the implicit porous factor beta = 1/(1 + a K_n H) is the mobility of every cell of the
// smeared layer in the pressure Poisson equation. It is isotropic, so the pressure can not move the layer fluid along
// the membrane either, and that fluid has to be held with the membrane (R_t = R_n): the flow sees a body that is
// thicker by the layer, with a no-slip surface smeared over ~1.5 delta (rigid cage of Strand et al. 2013 in current:
// C_D 1.26 at delta = 1.5 dx, 0.96 at 1.0 dx, measured 0.66).
//
// Link mode keeps the normal resistance of the layer in the momentum forcing, but in the projection only the links
// whose two end points lie on opposite sides of the membrane are restricted:
//   horizontal links  between the cell centres (i,j,k) and (i+1,j,k) / (i,j+1,k)      d->MBX, d->MBY
//   vertical links    between the nodes k and k+1 of a column (through cell k)        d->MBZ
// with the porous-jump mobility beta = 1/(1 + a R_n / l) (l: link length), i.e. a flux (dp/rho)/R_n across the link.
// All other links keep mobility 1, so the pressure acts on the tangential velocity in the layer as anywhere else and
// the layer fluid slides along the membrane (R_t = 0 by default). Every path from inside to outside crosses a blocked
// link, so the sealing does not depend on the layer width. Sides: closest point on the membrane and the angle-weighted
// pseudo normal (Baerentzen & Aanaes 2005), robust at the floor edge and other corners.
//
// Loads: the momentum the forcing takes out of the layer cells (normal resistance) plus the pressure difference across
// the blocked links times the link face area, F = (P_a - P_b) A e on the membrane.
//
// Sharp mode ('mobility sharp'): the same blocked links, but no layer forcing at all. The links are passed to the
// thin-body service (nhflow_thinbody.h: wall fluxes, wall velocity in the projection, cut cells, head below the floor),
// the cell centre sides are written directly into its side field. Loads: total pressure jump (hydrostatic + P) across
// the blocked links. Moving membrane: the wall velocity of a blocked link is the normal part (u_m . n) n of the membrane
// velocity at the closest point; a cell centre or node changes its side only when it lies more than a hysteresis distance
// (2 % of the smallest cell size) beyond the membrane; a node whose two cells lie on the other side (a fold thinner than
// a cell) takes their side.

void coral_thin_wall::link_ini(lexer *p)
{
    if(wp_.link==2 && tb_!=nullptr)
    sideC_ = tb_->sideC;
    else
    p->Darray(sideC_,p->imax*p->jmax*(p->kmax+2));
    sideN_.assign(p->imax*p->jmax*p->kmaxF,0);
    
    freeN_.assign(x_.size(),0);
    for(size_t e=0; e<edge_.size(); ++e)
    if(etri_[e][1]<0)
    freeN_[edge_[e][0]] = freeN_[edge_[e][1]] = 1;

    pseudonormals();
    
    // the links of the initial state: fabric at rest
    if(wp_.work)
    {
        neighbours();
        vector<Eigen::Vector3d> v(x_.size(),Eigen::Vector3d::Zero());
        seen(v);
    }
}

void coral_thin_wall::pseudonormals()
{
    vpn_.assign(x_.size(),Eigen::Vector3d::Zero());
    epn_.assign(edge_.size(),Eigen::Vector3d::Zero());

    for(size_t t=0; t<tri_.size(); ++t)
    for(int q=0; q<3; ++q)
    {
        const int a = tri_[t][q], b = tri_[t][(q+1)%3], c = tri_[t][(q+2)%3];
        const Eigen::Vector3d e1 = x_[b]-x_[a], e2 = x_[c]-x_[a];
        const double n1 = e1.norm(), n2 = e2.norm();

        if(n1<1.0e-20 || n2<1.0e-20)
        continue;

        const double ang = acos(MAX(-1.0,MIN(1.0,e1.dot(e2)/(n1*n2))));
        vpn_[a] += ang*tn_[t];

        epn_[tedge_[t][q]] += tn_[t];
    }

    for(auto &v : vpn_)
    if(v.norm()>1.0e-20)
    v.normalize();

    for(auto &v : epn_)
    if(v.norm()>1.0e-20)
    v.normalize();
}

int coral_thin_wall::side_of(const Eigen::Vector3d &P, int t, double u, double v, double w) const
{
    return sdist_of(P,t,u,v,w)>=0.0 ? 1 : -1;
}

double coral_thin_wall::sdist_of(const Eigen::Vector3d &P, int t, double u, double v, double w) const
{
    // closest point u a + v b + w c on triangle t; signed distance along the normal of the feature it lies on
    const Eigen::Vector3d C = u*x_[tri_[t][0]] + v*x_[tri_[t][1]] + w*x_[tri_[t][2]];
    const double eps = 1.0e-9;

    Eigen::Vector3d N = tn_[t];

    if(v<eps && w<eps)      N = vpn_[tri_[t][0]];
    else if(u<eps && w<eps) N = vpn_[tri_[t][1]];
    else if(u<eps && v<eps) N = vpn_[tri_[t][2]];
    else if(w<eps)          N = epn_[tedge_[t][0]];
    else if(u<eps)          N = epn_[tedge_[t][1]];
    else if(v<eps)          N = epn_[tedge_[t][2]];

    return (P-C).dot(N);
}

bool coral_thin_wall::beyond(const Eigen::Vector3d &P, int t, double u, double v, double w) const
{
    // the closest point u a + v b + w c lies on a free edge of the wall and P not above or below the triangle there
    const double eps = 1.0e-9;
    const double c[3] = {u,v,w};
    bool edge=false;
    
    for(int q=0; q<3 && !edge; ++q)
    {
        // edge q: from vertex q to q+1, the opposite weight 0; a vertex: any of its edges in this triangle or another one
        if(c[(q+2)%3]<eps && etri_[tedge_[t][q]][1]<0)
        edge = true;
        
        if(c[q]>1.0-2.0*eps && freeN_[tri_[t][q]])
        edge = true;
    }
    
    if(!edge)
    return false;
    
    const Eigen::Vector3d d = P - (u*x_[tri_[t][0]] + v*x_[tri_[t][1]] + w*x_[tri_[t][2]]);
    const double dn = d.dot(tn_[t]);
    
    return (d - dn*tn_[t]).norm() > 1.0e-6*wp_.h + 1.0e-3*fabs(dn);
}

bool coral_thin_wall::beyond_near(const Eigen::Vector3d &P, const cellentry &e) const
{
    double u, v, w;
    const int t = nearest(P,e,u,v,w);
    return beyond(P,t,u,v,w);
}

int coral_thin_wall::side_near(const Eigen::Vector3d &P, const cellentry &e) const
{
    return sdist_near(P,e)>=0.0 ? 1 : -1;
}

double coral_thin_wall::sdist_near(const Eigen::Vector3d &P, const cellentry &e) const
{
    double u, v, w;
    const int t = nearest(P,e,u,v,w);
    return sdist_of(P,t,u,v,w);
}

int coral_thin_wall::nearest(const Eigen::Vector3d &P, const cellentry &e, double &ub, double &vb, double &wb) const
{
    // a point next to a layer cell (its nodes): closest among the triangles closest to the cell
    double dbest=1.0e20, u, v, w;
    int tb=e.tc;
    ub=1.0;
    vb=wb=0.0;

    auto test = [&](int t)
    {
        const Eigen::Vector3d C = closest_point(P,x_[tri_[t][0]],x_[tri_[t][1]],x_[tri_[t][2]],u,v,w);
        const double dd = (P-C).squaredNorm();

        if(dd<dbest)
        {
            dbest=dd; tb=t; ub=u; vb=v; wb=w;
        }
    };

    test(e.tc);

    for(int r=0; r<e.ns; ++r)
    test(e.t[r]);

    return tb;
}

void coral_thin_wall::link_mobility(lexer *p, fdm_nhf *d, ghostcell *pgc, double a)
{
    if(wp_.moving)
    pseudonormals();

    // moving sharp membrane: a point changes its side only when it is more than hyst_ beyond the membrane (no
    // flickering of cells and nodes that sit on the moving fabric); memory of the sides of the last stage
    const bool hyst = wp_.link==2 && wp_.moving;
    
    if(hyst)
    {
        if(hC_.empty())
        {
            hC_.assign(p->imax*p->jmax*(p->kmax+2),0);
            hN_.assign(p->imax*p->jmax*p->kmaxF,0);
        }
        
        for(int q : hCq_)
        hC_[q]=0;
        
        for(int q : hNq_)
        hN_[q]=0;
        
        hCq_ = sideCq_;
        hNq_ = sideNq_;
        
        for(int q : sideCq_)
        hC_[q] = sideC_[q]>0.0 ? 1 : (sideC_[q]<0.0 ? -1 : 0);
        
        for(int q : sideNq_)
        hN_[q] = sideN_[q];
    }
    
    auto keep = [&](double sd, signed char old)
    {
        const int s = sd>=0.0 ? 1 : -1;
        return (hyst && old!=0 && s!=old && fabs(sd)<hyst_) ? int(old) : s;
    };

    // sides of the cell centres and nodes of the layer cells
    for(int q : sideCq_)
    sideC_[q]=0.0;

    for(int q : sideNq_)
    sideN_[q]=0;

    sideCq_.clear();
    sideNq_.clear();

    for(const auto &e : cells_)
    {
        i=e.i; j=e.j; k=e.k;

        const Eigen::Vector3d P(p->XP[IP], p->YP[JP], p->ZSP[IJK]);
        
        // past a free edge of an open wall: no side
        if(wp_.open && beyond(P,e.tc,e.w0,e.w1,e.w2))
        continue;
        
        sideC_[IJK] = hyst ? keep(sdist_of(P,e.tc,e.w0,e.w1,e.w2),hC_[IJK]) : side_of(P,e.tc,e.w0,e.w1,e.w2);
        sideCq_.push_back(IJK);

        for(int kk=k; kk<=k+1; ++kk)
        {
            const int qf = (i-p->imin)*p->jmax*p->kmaxF + (j-p->jmin)*p->kmaxF + kk-p->kmin;

            if(sideN_[qf]!=0)
            continue;

            const Eigen::Vector3d N(p->XP[IP], p->YP[JP], p->ZSN[qf]);
            
            if(wp_.open && beyond_near(N,e))
            continue;
            
            sideN_[qf] = hyst ? keep(sdist_near(N,e),hN_[qf]) : side_near(N,e);
            sideNq_.push_back(qf);
        }
    }

    // nodes inside a fold thinner than a cell: a node whose two cells (k-1, k of its column) lie both on the other side
    // would be a pressure node enclosed by the membrane (no open link, a pressure spike); it takes the side of its cells
    if(wp_.link==2)
    for(int qf : sideNq_)
    {
        const int ii = qf/(p->jmax*p->kmaxF), rem = qf - ii*p->jmax*p->kmaxF;
        const int jj = rem/p->kmaxF, kk = rem - jj*p->kmaxF;
        const int ic = ii+p->imin, jc = jj+p->jmin, kc = kk+p->kmin;
        
        if(kc<=0 || kc>=p->knoz)
        continue;
        
        const int qa = (ic-p->imin)*p->jmax*p->kmax + (jc-p->jmin)*p->kmax + kc-1-p->kmin;
        const int qb = qa+1;
        
        if(sideC_[qa]!=0.0 && sideC_[qa]*sideC_[qb]>0.0 && double(sideN_[qf])*sideC_[qa]<0.0)
        sideN_[qf] = sideC_[qa]>0.0 ? 1 : -1;
    }

    // neighbours across subdomain borders
    pgc->start4V(p,sideC_,1);
    
    // sharp mode: node sides to the thin-body service (cell pressure next to the floor)
    if(wp_.link==2 && tb_!=nullptr)
    for(int q : sideNq_)
    tb_->sideN[q] = sideN_[q];

    // blocked links: porous-jump mobility 1/(1 + a R_n/l)
    blocked_.clear();

    auto beta = [&](double l) {return 1.0/(1.0 + a*wp_.Rn/MAX(l,1.0e-20));};
    
    const bool sharp = wp_.link==2 && tb_!=nullptr;

    for(const auto &e : cells_)
    {
        i=e.i; j=e.j; k=e.k;

        if(p->wet[IJ]==0)
        continue;

        const double s = sideC_[IJK];
        double bmin=1.0;
        
        // wall velocity at the closest point of the cell centre (sharp mode): the normal part (u_m . n) n of the membrane
        // velocity. Along a blocked link of direction d the swept volume of the staircase is then (u_m . n) n_d per face
        // area, which adds up to (u_m . n) A over the faces that represent a surface element A; the tangential motion
        // of the fabric (sliding, in-plane compression of a slack membrane) moves no water
        Eigen::Vector3d um = Eigen::Vector3d::Zero();
        
        if(sharp)
        {
            const Eigen::Vector3d &nt = tn_[e.tc];
            um = membrane_vel(e.tc,e.w0,e.w1,e.w2).dot(nt)*nt;
        }

        // +x, -x
        if(sideC_[Ip1JK]*s<0.0 && p->flag4[Ip1JK]>0)
        {
            const double b = beta(p->DXP[IP]);
            d->MBX[IJK] = MIN(d->MBX[IJK],b);
            bmin = MIN(bmin,b);
            blocked_.push_back({i,j,k,0,e.tc,{e.w0,e.w1,e.w2},s<0.0 ? 1.0 : -1.0});
            
            if(sharp)
            {
            tb_->bx[IJK] = 1.0;
            tb_->ux[IJK] = um(0);
            }
        }

        if(sideC_[Im1JK]*s<0.0 && p->flag4[Im1JK]>0)
        {
            const double b = beta(p->DXP[IM1]);
            bmin = MIN(bmin,b);

            if(i-1>=0)
            d->MBX[Im1JK] = MIN(d->MBX[Im1JK],b);
            
            if(sharp && i-1>=0)
            {
            tb_->bx[Im1JK] = 1.0;
            tb_->ux[Im1JK] = um(0);
            }
        }

        // +y, -y
        if(p->j_dir==1)
        {
            if(sideC_[IJp1K]*s<0.0 && p->flag4[IJp1K]>0)
            {
                const double b = beta(p->DYP[JP]);
                d->MBY[IJK] = MIN(d->MBY[IJK],b);
                bmin = MIN(bmin,b);
                blocked_.push_back({i,j,k,1,e.tc,{e.w0,e.w1,e.w2},s<0.0 ? 1.0 : -1.0});
                
                if(sharp)
                {
                tb_->by[IJK] = 1.0;
                tb_->uy[IJK] = um(1);
                }
            }

            if(sideC_[IJm1K]*s<0.0 && p->flag4[IJm1K]>0)
            {
                const double b = beta(p->DYP[JM1]);
                bmin = MIN(bmin,b);

                if(j-1>=0)
                d->MBY[IJm1K] = MIN(d->MBY[IJm1K],b);
                
                if(sharp && j-1>=0)
                {
                tb_->by[IJm1K] = 1.0;
                tb_->uy[IJm1K] = um(1);
                }
            }
        }

        // vertical link through the cell: nodes k and k+1
        {
            const int qf  = (i-p->imin)*p->jmax*p->kmaxF + (j-p->jmin)*p->kmaxF + k-p->kmin;

            if(sideN_[qf]*sideN_[qf+1]<0)
            {
                const double b = beta(p->DZN[KP]*d->WL(i,j));
                d->MBZ[IJK] = MIN(d->MBZ[IJK],b);
                bmin = MIN(bmin,b);
                blocked_.push_back({i,j,k,2,e.tc,{e.w0,e.w1,e.w2},sideN_[qf]<0 ? 1.0 : -1.0});
                
                if(sharp)
                {
                tb_->bz[IJK] = 1.0;
                tb_->uz[IJK] = um(2);
                }
            }
        }

        // cells next to a blocked link: face corrections, Rhie-Chow continuity flux (nhflow_membrane_beta.h)
        d->MBETA[IJK] = MIN(d->MBETA[IJK],bmin);
    }
    
    // the wall velocities the loads are the partners of
    if(wp_.work)
    {
        sharp_weights(p,d,pgc);
        sharp_walls(p,xdot_);
    }
}

void coral_thin_wall::link_loads(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL,
                              const function<void(int,const double*,const Eigen::Vector3d&)> &add)
{
    // sharp mode: total pressure jump across the blocked links, no layer forcing
    if(wp_.link==2 && tb_!=nullptr)
    {
        for(const auto &b : blocked_)
        {
            Eigen::Vector3d f = Eigen::Vector3d::Zero();
            // (iterated coupling: the force in the power balance of the projection, whose loads on the nodes are sharp_loads)
            f(b.dir) = wp_.work ? tb_->link_work(p,d,b.dir,b.i,b.j,b.k) : tb_->link_force(p,d,b.dir,b.i,b.j,b.k);
            add(b.t,b.w,f);
        }
        return;
    }
    
    // 1. momentum taken out of the layer cells by the forcing in this stage
    for(size_t s=0; s<cells_.size() && s<fimp_.size(); ++s)
    {
        const cellentry &e = cells_[s];
        const double w[3] = {e.w0,e.w1,e.w2};
        add(e.tc,w,fimp_[s]);
    }

    // 2. pressure difference across the blocked links (cell level of the nodes, as in the velocity correction)
    const double *P = d->P;

    for(const auto &b : blocked_)
    {
        i=b.i; j=b.j; k=b.k;

        Eigen::Vector3d f = Eigen::Vector3d::Zero();

        if(b.dir==0)
        {
            const double Pa = 0.5*(P[FIJK]+P[FIJKp1]);
            const double Pb = 0.5*(P[FIp1JK]+P[FIp1JKp1]);
            f(0) = (Pa-Pb)*p->DYN[JP]*p->DZN[KP]*WL(i,j);
        }

        if(b.dir==1)
        {
            const double Pa = 0.5*(P[FIJK]+P[FIJKp1]);
            const double Pb = 0.5*(P[FIJp1K]+P[FIJp1Kp1]);
            f(1) = (Pa-Pb)*p->DXN[IP]*p->DZN[KP]*WL(i,j);
        }

        if(b.dir==2)
        f(2) = (P[FIJK]-P[FIJKp1])*p->DXN[IP]*p->DYN[JP];

        add(b.t,b.w,f);
    }
}
