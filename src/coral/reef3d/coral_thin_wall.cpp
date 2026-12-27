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
#include<algorithm>
#include<cmath>
#include<map>

void coral_thin_wall::edges()
{
    // edges of the triangles in the order they first appear, the two triangles of each (-1: free edge)
    map<pair<int,int>,int> eid;
    
    edge_.clear();
    etri_.clear();
    tedge_.assign(tri_.size(),{-1,-1,-1});
    
    for(size_t t=0; t<tri_.size(); ++t)
    for(int q=0; q<3; ++q)
    {
        int a = tri_[t][q], b = tri_[t][(q+1)%3];
        if(a>b)
        swap(a,b);
        
        const auto r = eid.insert({{a,b},(int)edge_.size()});
        const int e = r.first->second;
        
        if(r.second)
        {
            edge_.push_back({a,b});
            etri_.push_back({(int)t,-1});
        }
        else
        etri_[e][1] = t;
        
        tedge_[t][q] = e;
    }
}

void coral_thin_wall::update_geometry()
{
    // normals, centroids and areas of the (moved) triangles; the vertex order keeps the outward orientation
    for(size_t t=0; t<tri_.size(); ++t)
    {
        const Eigen::Vector3d &a = x_[tri_[t][0]];
        const Eigen::Vector3d &b = x_[tri_[t][1]];
        const Eigen::Vector3d &c = x_[tri_[t][2]];
        
        Eigen::Vector3d n = (b-a).cross(c-a);
        const double A2 = n.norm();
        
        if(A2>1.0e-20)
        {
        tn_[t] = n/A2;
        ta_[t] = 0.5*A2;
        }
        
        tc_[t] = (a+b+c)/3.0;
    }
}

Eigen::Vector3d coral_thin_wall::closest_point(const Eigen::Vector3d &P, const Eigen::Vector3d &a, const Eigen::Vector3d &b,
                                            const Eigen::Vector3d &c, double &u, double &v, double &w)
{
    // closest point on triangle abc to P, barycentric weights (u,v,w) for (a,b,c); Ericson, RTCD 5.1.5
    const Eigen::Vector3d ab = b-a, ac = c-a, ap = P-a;
    const double d1 = ab.dot(ap), d2 = ac.dot(ap);
    if(d1<=0.0 && d2<=0.0) {u=1.0; v=0.0; w=0.0; return a;}

    const Eigen::Vector3d bp = P-b;
    const double d3 = ab.dot(bp), d4 = ac.dot(bp);
    if(d3>=0.0 && d4<=d3) {u=0.0; v=1.0; w=0.0; return b;}

    const double vc = d1*d4 - d3*d2;
    if(vc<=0.0 && d1>=0.0 && d3<=0.0)
    {
        const double t = d1/(d1-d3);
        u=1.0-t; v=t; w=0.0;
        return a + t*ab;
    }

    const Eigen::Vector3d cp = P-c;
    const double d5 = ab.dot(cp), d6 = ac.dot(cp);
    if(d6>=0.0 && d5<=d6) {u=0.0; v=0.0; w=1.0; return c;}

    const double vb = d5*d2 - d1*d6;
    if(vb<=0.0 && d2>=0.0 && d6<=0.0)
    {
        const double t = d2/(d2-d6);
        u=1.0-t; v=0.0; w=t;
        return a + t*ac;
    }

    const double va = d3*d6 - d5*d4;
    if(va<=0.0 && (d4-d3)>=0.0 && (d5-d6)>=0.0)
    {
        const double t = (d4-d3)/((d4-d3)+(d5-d6));
        u=0.0; v=1.0-t; w=t;
        return b + t*(c-b);
    }

    const double denom = 1.0/(va+vb+vc);
    v = vb*denom;
    w = vc*denom;
    u = 1.0-v-w;
    return a + ab*v + ac*w;
}

double coral_thin_wall::indicator(double dist) const
{
    // plateau of full resistance for dist < delta/2, cosine taper to zero at dist = delta.
    // With a uniform resistance across most of the layer the pressure (and free surface) drop over
    // the membrane is a linear ramp over the layer, which the wide collocated gradients of the
    // pressure correction and the compact hydrostatic gradient see alike. A peaked indicator
    // concentrates the jump in one cell, where the two gradients disagree and drive a spurious
    // circulation under the bag floor.
    const double h = 0.5*delta;
    
    if(dist<=h)
    return 1.0;
    
    if(dist>=delta)
    return 0.0;
    
    return 0.5*(1.0 + cos(PI*(dist-h)/h));
}

Eigen::Vector3d coral_thin_wall::membrane_vel(int t, double w0, double w1, double w2) const
{
    return w0*xdot_[tri_[t][0]] + w1*xdot_[tri_[t][1]] + w2*xdot_[tri_[t][2]];
}

Eigen::Vector3d coral_thin_wall::membrane_vel(const vector<Eigen::Vector3d> &v, int t, const double *w) const
{
    return w[0]*v[tri_[t][0]] + w[1]*v[tri_[t][1]] + w[2]*v[tri_[t][2]];
}

void coral_thin_wall::build_map(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // The sigma grid moves with the free surface, so the map is rebuilt in every stage.
    // Cost ~ (triangles) x (cells in the delta-expanded bounding box of a triangle).
    cells_.clear();

    const double rm = rmap_>0.0 ? rmap_ : delta;
    const double xs = p->XN[0+marge]-rm;
    const double xe = p->XN[p->knox+marge]+rm;
    const double ys = p->YN[0+marge]-rm;
    const double ye = p->YN[p->knoy+marge]+rm;

    // normals closer than this are treated as the same surface
    const double samenormal = 0.9;

    double u,v,w;

    for(size_t t=0; t<tri_.size(); ++t)
    {
        const Eigen::Vector3d &a = x_[tri_[t][0]];
        const Eigen::Vector3d &b = x_[tri_[t][1]];
        const Eigen::Vector3d &c = x_[tri_[t][2]];

        const double bxmin = min(a(0),min(b(0),c(0)))-rm;
        const double bxmax = max(a(0),max(b(0),c(0)))+rm;
        const double bymin = min(a(1),min(b(1),c(1)))-rm;
        const double bymax = max(a(1),max(b(1),c(1)))+rm;
        const double bzmin = min(a(2),min(b(2),c(2)))-rm;
        const double bzmax = max(a(2),max(b(2),c(2)))+rm;

        if(bxmax<xs || bxmin>xe)
        continue;

        if(p->j_dir==1 && (bymax<ys || bymin>ye))
        continue;

        const int ia = lower_bound(xc_.begin(),xc_.end(),bxmin) - xc_.begin();
        const int ib = int(upper_bound(xc_.begin(),xc_.end(),bxmax) - xc_.begin()) - 1;

        int ja=0, jb=0;
        if(p->j_dir==1)
        {
        ja = lower_bound(yc_.begin(),yc_.end(),bymin) - yc_.begin();
        jb = int(upper_bound(yc_.begin(),yc_.end(),bymax) - yc_.begin()) - 1;
        }

        for(i=ia; i<=ib; ++i)
        for(j=ja; j<=jb; ++j)
        {
            if(p->wet[IJ]==0)
            continue;

            for(k=0; k<p->knoz; ++k)
            {
                if(p->flag4[IJK]<=0)
                continue;

                // inside a floating body (X 10, level set FB < 0): the direct forcing of the body sets the velocity
                // there and the part of the membrane inside the body (the edge clamped in the collar) is carried by
                // it. A membrane resistance in these cells acts against the body forcing: the projected velocity
                // differs from the body velocity before the reforcing, the layer turns that into a load K (u - u_m)
                // on the attached nodes, which goes to the body (3D ring collar: diverged in the first steps)
                if(p->X10>0 && d->FB[IJK]<0.0)
                continue;

                const double zp = p->ZSP[IJK];

                if(zp<bzmin || zp>bzmax)
                continue;

                const Eigen::Vector3d P(p->XP[IP], p->YP[JP], zp);
                const Eigen::Vector3d C = closest_point(P,a,b,c,u,v,w);
                const double dist = (P-C).norm();

                if(dist>=rm)
                continue;
                
                // moving membrane, beyond a corner edge (the cell projects outside the triangle across an edge
                // to a panel of different orientation): the panel ends there. The layers of the two panels meet
                // on the inner side of the corner and seal it; on the outer side the water has to pass freely
                // below the edge of a moving floor, the rounded outer layer would have to be dragged along.
                // A fixed membrane keeps the rounded corner (it steadies the wall columns below the floor edge).
                if(wp_.moving && !cornerE_.empty() && wp_.link==0)
                {
                    const Eigen::Vector3d dP = P-C;
                    const Eigen::Vector3d dtan = dP - dP.dot(tn_[t])*tn_[t];
                    
                    if(dtan.norm()>1.0e-6*delta)
                    {
                        const double eps = 1.0e-9;
                        int q=-1, vtx=-1;
                        
                        if(u<eps && v<eps)      vtx = tri_[t][2];
                        else if(v<eps && w<eps) vtx = tri_[t][0];
                        else if(u<eps && w<eps) vtx = tri_[t][1];
                        else if(w<eps)          q = 0;
                        else if(u<eps)          q = 1;
                        else if(v<eps)          q = 2;
                        
                        if((vtx>=0 && cornerN_[vtx]) || (q>=0 && cornerE_[tedge_[t][q]]))
                        continue;
                    }
                }

                int &s = slot_[IJK];

                if(s<0)
                {
                    s = cells_.size();
                    cellentry e;
                    e.i=i; e.j=j; e.k=k;
                    e.ns=1;
                    e.t[0]=t; e.dd[0]=dist; e.H[0]=0.0;
                    e.bw[0][0]=u; e.bw[0][1]=v; e.bw[0][2]=w;
                    e.tc=t; e.w0=u; e.w1=v; e.w2=w;
                    e.dc=dist;
                    cells_.push_back(e);
                    continue;
                }

                cellentry &e = cells_[s];

                // closest triangle overall: membrane velocity and tangential resistance
                if(dist<e.dc)
                {
                    e.dc=dist; e.tc=t; e.w0=u; e.w1=v; e.w2=w;
                }

                // closest triangle of each distinct surface orientation (up to three: walls meeting
                // the floor at the bottom corners of a box need all three normals)
                // (orientation of the panel in the undeformed mesh: wrinkles of a flexible membrane must not split
                // a wall into several orientations, which would switch the resistance of its cells)
                int q=-1;
                for(int r=0; r<e.ns; ++r)
                if(fabs(tn0_[t].dot(tn0_[e.t[r]]))>=samenormal)
                q=r;

                if(q>=0)
                {
                    if(dist<e.dd[q])
                    {
                        e.t[q]=t;
                        e.dd[q]=dist;
                        e.bw[q][0]=u; e.bw[q][1]=v; e.bw[q][2]=w;
                    }
                }
                else if(e.ns<3)
                {
                    e.t[e.ns]=t;
                    e.dd[e.ns]=dist;
                    e.bw[e.ns][0]=u; e.bw[e.ns][1]=v; e.bw[e.ns][2]=w;
                    ++e.ns;
                }
                else
                {
                    int f=0;
                    for(int r=1; r<3; ++r)
                    if(e.dd[r]>e.dd[f])
                    f=r;

                    if(dist<e.dd[f])
                    {
                        e.t[f]=t;
                        e.dd[f]=dist;
                        e.bw[f][0]=u; e.bw[f][1]=v; e.bw[f][2]=w;
                    }
                }
            }
        }
    }

    for(auto &e : cells_)
    {
        i=e.i; j=e.j; k=e.k;
        slot_[IJK] = -1;

        e.Hmax=0.0;
        for(int r=0; r<e.ns; ++r)
        {
            e.H[r] = indicator(e.dd[r]);
            e.Hmax = MAX(e.Hmax,e.H[r]);
        }
        
        e.Hc = indicator(e.dc);
    }
}

void coral_thin_wall::neighbours()
{
    if(!nbr_.empty())
    return;
    
    nbr_.assign(x_.size(),vector<int>());
    for(const auto &e : edge_)
    {
        nbr_[e[0]].push_back(e[1]);
        nbr_[e[1]].push_back(e[0]);
    }
}

void coral_thin_wall::smooth_geometry()
{
    // displacement d = x - x0 and velocity of the free nodes, smooth passes d_i <- (d_i + mean_j d_j)/2 (removes the mode
    // of wavelength two elements, keeps the rest shape): folds and wrinkles at the scale of a cell would split the sharp
    // walls into pockets; the structure keeps its own positions (restore_geometry before its step)
    if(wp_.link!=2 || wp_.smooth<=0)
    return;
    
    const size_t nn = x_.size();
    
    neighbours();
    
    xst_ = x_;
    vst_ = xdot_;
    fluidgeo_ = true;
    
    vector<Eigen::Vector3d> dx(nn);
    
    for(size_t q=0; q<nn; ++q)
    dx[q] = x_[q] - x0_[q];
    
    for(int it=0; it<wp_.smooth; ++it)
    {
        vector<Eigen::Vector3d> dn = dx, wn = xdot_;
        
        for(size_t q=0; q<nn; ++q)
        if(!att_[q] && !nbr_[q].empty())
        {
            Eigen::Vector3d md = Eigen::Vector3d::Zero(), mw = Eigen::Vector3d::Zero();
            
            for(int r : nbr_[q])
            {
                md += dx[r];
                mw += xdot_[r];
            }
            
            dn[q] = 0.5*(dx[q] + md/double(nbr_[q].size()));
            wn[q] = 0.5*(xdot_[q] + mw/double(nbr_[q].size()));
        }
        
        dx = dn;
        xdot_ = wn;
    }
    
    for(size_t q=0; q<nn; ++q)
    x_[q] = x0_[q] + dx[q];
}

void coral_thin_wall::restore_geometry()
{
    if(!fluidgeo_)
    return;
    
    x_ = xst_;
    xdot_ = vst_;
    fluidgeo_ = false;
    update_geometry();
}

void coral_thin_wall::cell_sizes(lexer *p, fdm_nhf *d, ghostcell *pgc, double &dmax, double &hmin, double &hhmax)
{
    dmax = hhmax = 0.0;
    hmin = 1.0e20;
    
    for(i=0; i<p->knox; ++i)
    {
        hhmax = MAX(hhmax, p->DXN[IP]);
        hmin = MIN(hmin, p->DXN[IP]);
    }
    
    if(p->j_dir==1)
    for(j=0; j<p->knoy; ++j)
    {
        hhmax = MAX(hhmax, p->DYN[JP]);
        hmin = MIN(hmin, p->DYN[JP]);
    }
    
    dmax = hhmax;
    
    LOOP
    if(p->wet[IJ]==1)
    dmax = MAX(dmax, p->DZN[KP]*d->WL(i,j));
    
    dmax = pgc->globalmax(dmax);
    hhmax = pgc->globalmax(hhmax);
    hmin = pgc->globalmin(hmin);
}

void coral_thin_wall::cell_centres(lexer *p)
{
    slot_.assign(p->imax*p->jmax*(p->kmax+2),-1);

    xc_.resize(p->knox);
    for(i=0; i<p->knox; ++i)
    xc_[i] = p->XP[IP];

    yc_.resize(p->knoy);
    for(j=0; j<p->knoy; ++j)
    yc_[j] = p->YP[JP];
}

void coral_thin_wall::grid_fields(lexer *p, fdm_nhf *d, bool links)
{
    const int n = p->imax*p->jmax*(p->kmax+2);
    
    auto field = [&](double *&f, double v)
    {
        if(f==nullptr)
        p->Darray(f,n);
        
        for(int q=0; q<n; ++q)
        f[q] = v;
    };
    
    field(d->MBETA,1.0);
    field(d->MCHI,0.0);
    field(d->MRCX,0.0);
    field(d->MRCY,0.0);
    
    if(links)
    {
    field(d->MBX,1.0);
    field(d->MBY,1.0);
    field(d->MBZ,1.0);
    }
}

void coral_thin_wall::grid_links(lexer *p, fdm_nhf *d, ghostcell *pgc, const function<void()> &walls)
{
    const int n = p->imax*p->jmax*(p->kmax+2);
    
    for(int q=0; q<n; ++q)
    d->MBETA[q] = 1.0;
    
    if(d->MBX!=nullptr)
    for(int q=0; q<n; ++q)
    d->MBX[q]=d->MBY[q]=d->MBZ[q]=1.0;
    
    if(d->thinbody!=nullptr)
    d->thinbody->begin(p);
    
    walls();
    
    pgc->start4V(p,d->MBETA,1);
    
    if(d->MBX!=nullptr)
    {
    pgc->start4V(p,d->MBX,1);
    pgc->start4V(p,d->MBY,1);
    pgc->start4V(p,d->MBZ,1);
    }
    
    if(d->thinbody!=nullptr)
    d->thinbody->finish(p,d,pgc);
}
