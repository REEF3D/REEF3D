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

#include"fnpf_ice.h"
#include"lexer.h"
#include"ghostcell.h"
#include"seastate_ice.h"
#include<algorithm>

void fnpf_ice::kinematics(fnpf_ice_floe &fl)
{
    quat_to_matrix(fl.q,fl.R);

    // bottom face: normal R*e_z, centre x - h/2*nb
    for(int q=0;q<3;++q)
    {
    fl.nb[q] = fl.R[q][2];
    fl.pb[q] = fl.x[q] - 0.5*fl.h*fl.nb[q];
    }

    const int nv = int(fl.bx.size());
    fl.wx.resize(nv);
    fl.wy.resize(nv);

    fl.bbox[0]=fl.bbox[2]= 1.0e20;
    fl.bbox[1]=fl.bbox[3]=-1.0e20;

    const double zb = (fl.type==0 || fl.type==3) ? -0.5*fl.h : 0.0;

    for(int q=0; q<nv; ++q)
    {
    fl.wx[q] = fl.x[0] + fl.R[0][0]*fl.bx[q] + fl.R[0][1]*fl.by[q] + fl.R[0][2]*zb;
    fl.wy[q] = fl.x[1] + fl.R[1][0]*fl.bx[q] + fl.R[1][1]*fl.by[q] + fl.R[1][2]*zb;

    fl.bbox[0] = MIN(fl.bbox[0],fl.wx[q]);
    fl.bbox[1] = MAX(fl.bbox[1],fl.wx[q]);
    fl.bbox[2] = MIN(fl.bbox[2],fl.wy[q]);
    fl.bbox[3] = MAX(fl.bbox[3],fl.wy[q]);
    }
}

double fnpf_ice::zbottom(const fnpf_ice_floe &fl, double xp, double yp) const
{
    const double nz = MAX(fl.nb[2],1.0e-6);
    return fl.pb[2] - (fl.nb[0]*(xp-fl.pb[0]) + fl.nb[1]*(yp-fl.pb[1]))/nz;
}

double fnpf_ice::zbottom_t(const fnpf_ice_floe &fl, double xp, double yp, double zp) const
{
    // Eulerian rate of the bottom plane height at fixed (x,y):
    // dz_b/dt = u_z - dz_b/dx*u_x - dz_b/dy*u_y,  u = v + w x r
    const double rx = xp-fl.x[0], ry = yp-fl.x[1], rz = zp-fl.x[2];
    const double ux = fl.v[0] + fl.w[1]*rz - fl.w[2]*ry;
    const double uy = fl.v[1] + fl.w[2]*rx - fl.w[0]*rz;
    const double uz = fl.v[2] + fl.w[0]*ry - fl.w[1]*rx;

    const double nz = MAX(fl.nb[2],1.0e-6);
    const double sx = -fl.nb[0]/nz;
    const double sy = -fl.nb[1]/nz;

    return uz - sx*ux - sy*uy;
}

double fnpf_ice::ramp(double d, double taper) const
{
    // smooth, area preserving edge taper: 0 at d = -taper, 1/2 on the edge, 1 at d = +taper
    if(taper<=0.0)
    return d>=0.0 ? 1.0 : 0.0;
    
    const double t = d/taper;
    
    if(t<=-1.0)
    return 0.0;
    
    if(t>=1.0)
    return 1.0;
    
    return 0.5 + 0.5*sin(0.5*PI*t);
}

double fnpf_ice::edge_distance(const fnpf_ice_floe &fl, double xp, double yp) const
{
    // signed distance to the convex footprint, positive inside (outside: exact away from corners)
    const int nv = int(fl.wx.size());
    double d = 1.0e20;
    
    for(int q=0; q<nv; ++q)
    {
    const int q2=(q+1)%nv;
    const double ex = fl.wx[q2]-fl.wx[q];
    const double ey = fl.wy[q2]-fl.wy[q];
    const double len = sqrt(ex*ex + ey*ey);
    
    if(len>0.0)
    d = MIN(d, (-ey*(xp-fl.wx[q]) + ex*(yp-fl.wy[q]))/len);
    }
    return d;
}

double fnpf_ice::coverage(lexer *p, const fnpf_ice_floe &fl, int ii, int jj) const
{
    const double taper = fl.tap;
    const double x0 = p->XN[ii+marge], x1 = p->XN[ii+1+marge];
    
    // 2D flume: taper along x
    if(is2D)
    {
    if(x1<=fl.bbox[0]-taper || x0>=fl.bbox[1]+taper)
    return 0.0;
    
    if(x0>=fl.bbox[0]+taper && x1<=fl.bbox[1]-taper)
    return 1.0;
    
    const int ns = 4*nsub;
    double sum=0.0;
    for(int a=0; a<ns; ++a)
    {
    const double xs = x0 + (a+0.5)*(x1-x0)/double(ns);
    sum += ramp(MIN(xs-fl.bbox[0], fl.bbox[1]-xs),taper);
    }
    return sum/double(ns);
    }
    
    const double y0 = p->YN[jj+marge], y1 = p->YN[jj+1+marge];
    
    if(x1<=fl.bbox[0]-taper || x0>=fl.bbox[1]+taper || y1<=fl.bbox[2]-taper || y0>=fl.bbox[3]+taper)
    return 0.0;
    
    // Pieces broken off the sheet are about as large as a cell. Their area is spread with a quadratic B-spline
    // of the width of a cell (or of the piece), so that close pieces add up to a smooth cover.
    if(fl.upright)
    {
    const double H = taper/1.5;
    auto W = [&](double x)
    {
        const double d = fabs(x)/H;
        return d<0.5 ? 0.75-d*d : (d<1.5 ? 0.5*(1.5-d)*(1.5-d) : 0.0);
    };
    double sx=0.0, sy=0.0;
    for(int a=0; a<nsub; ++a)
    {
    sx += W(x0 + (a+0.5)*(x1-x0)/double(nsub) - fl.x[0]);
    sy += W(y0 + (a+0.5)*(y1-y0)/double(nsub) - fl.x[1]);
    }
    return fl.area/(H*H)*sx*sy/double(nsub*nsub);
    }

    // the distance is concave inside a convex polygon: its minimum over the cell sits on a corner
    if(MIN(MIN(edge_distance(fl,x0,y0),edge_distance(fl,x1,y0)),MIN(edge_distance(fl,x1,y1),edge_distance(fl,x0,y1))) >= taper)
    return 1.0;
    
    // product of the edge ramps: smooth (C1) also at the corners, where the distance function has a
    // crease; a 90 deg corner is rounded instead of pointed (area deficit is taken up by the rescaling)
    const int nv = int(fl.wx.size());
    double sum=0.0;
    for(int a=0; a<nsub; ++a)
    for(int b=0; b<nsub; ++b)
    {
    const double xs = x0 + (a+0.5)*(x1-x0)/double(nsub);
    const double ys = y0 + (b+0.5)*(y1-y0)/double(nsub);
    
    double prod=1.0;
    for(int q=0; q<nv && prod>0.0; ++q)
    {
    const int q2=(q+1)%nv;
    const double ex = fl.wx[q2]-fl.wx[q];
    const double ey = fl.wy[q2]-fl.wy[q];
    const double len = sqrt(ex*ex + ey*ey);
    if(len>0.0)
    prod *= ramp((-ey*(xs-fl.wx[q]) + ex*(ys-fl.wy[q]))/len, taper);
    }
    sum += prod;
    }
    
    return sum/double(nsub*nsub);
}

double fnpf_ice::coverage_exact(lexer *p, const fnpf_ice_floe &fl, int ii, int jj, double &xc, double &yc) const
{
    // share of the cell area under the floe: the footprint polygon cut to the cell, and the centroid of that part, where
    // its loads act (the cell centre can lie far outside of a small floe)
    const double x0 = p->XN[ii+marge], x1 = p->XN[ii+1+marge];

    if(is2D)
    {
    const double a = MAX(x0,fl.bbox[0]), b = MIN(x1,fl.bbox[1]);
    xc = 0.5*(a+b);
    return MAX(0.0,b-a)/(x1-x0);
    }

    const double y0 = p->YN[jj+marge], y1 = p->YN[jj+1+marge];

    if(x1<=fl.bbox[0] || x0>=fl.bbox[1] || y1<=fl.bbox[2] || y0>=fl.bbox[3])
    return 0.0;

    vector<double> ax,ay,bx,by;
    clip_halfplane(fl.wx,fl.wy,1.0,0.0,x1, 1.0,ax,ay);
    clip_halfplane(ax,ay,1.0,0.0,x0,-1.0,bx,by);
    clip_halfplane(bx,by,0.0,1.0,y1, 1.0,ax,ay);
    clip_halfplane(ax,ay,0.0,1.0,y0,-1.0,bx,by);

    // relative to the first vertex: small areas far from the origin
    double A=0.0, sx=0.0, sy=0.0;
    const int n=int(bx.size());
    for(int q=1; q+1<n; ++q)
    {
    const double ax_ = bx[q]-bx[0], ay_ = by[q]-by[0];
    const double cx_ = bx[q+1]-bx[0], cy_ = by[q+1]-by[0];
    const double t = 0.5*(ax_*cy_-cx_*ay_);
    A  += t;
    sx += t*(ax_+cx_)/3.0;
    sy += t*(ay_+cy_)/3.0;
    }
    if(A==0.0)
    return 0.0;

    xc = bx[0] + sx/A;
    yc = by[0] + sy/A;
    return fabs(A)/((x1-x0)*(y1-y0));
}

void fnpf_ice::footprint(lexer *p)
{
    cell.clear();
    
    const double *xn = p->XN + marge;
    const double *yn = p->YN + marge;
    
    for(size_t f=0; f<floe.size(); ++f)
    {
        fnpf_ice_floe &fl = floe[f];
        
        if(fl.type!=0 && fl.type!=3)
        continue;
        
        // taper at most a quarter of the floe width, small floes keep a sharper edge
        // level ice: sharp edges, the parts of the sheet fill the cells between them exactly
        fl.tap = fl.frozen ? 0.0 : MIN(taper, 0.25*fl.wmin);
        if(fl.upright)
        fl.tap = 1.5*MAX(dxmean,sqrt(fl.area));

        // planar floes of a few cells and less: no taper, the exact share of every cell
        const bool exact = planar==1 && (is2D ? fl.area/fl.width2D : fl.wmin) < 4.0*dxmean;
        if(exact)
        fl.tap = 0.0;
        const double tp = fl.tap;
        
        // local cell range of the bounding box
        const int is = MAX(0, int(upper_bound(xn, xn+p->knox+1, fl.bbox[0]-tp) - xn) - 1);
        const int ie = MIN(p->knox-1, int(lower_bound(xn, xn+p->knox+1, fl.bbox[1]+tp) - xn));
        
        int js=0, je=0;
        if(!is2D)
        {
        js = MAX(0, int(upper_bound(yn, yn+p->knoy+1, fl.bbox[2]-tp) - yn) - 1);
        je = MIN(p->knoy-1, int(lower_bound(yn, yn+p->knoy+1, fl.bbox[3]+tp) - yn));
        }
        
        if(is>ie || js>je)
        continue;
        
        for(i=is; i<=ie; ++i)
        for(j=js; j<=je; ++j)
        {
            PSLICECHECK4
            {
            double xc = p->XP[IP];
            double yc = is2D ? fl.x[1] : p->YP[JP];
            const double phi = exact ? coverage_exact(p,fl,i,j,xc,yc) : coverage(p,fl,i,j);
            
            if(phi>1.0e-12)
            {
            lidcell e;
            e.i = i;
            e.j = j;
            e.f = int(f);
            e.phi = phi;
            e.pl = 0.0;
            e.pl1 = 0.0;
            e.off = 0.0;
            e.ks = 1.0;
            e.area = is2D ? p->DXN[IP]*fl.width2D : p->DXN[IP]*p->DYN[JP];
            
            e.xc = xc;
            e.yc = yc;
            cell.push_back(e);
            }
            }
        }
    }
    
    // per floe: sum phi*A and the second moments sum phi*A*r_b^2 about the body axes, over all ranks
    const int nv = 3;
    vector<double> sum(nv*floe.size(),0.0);
    
    for(auto &e : cell)
    {
    const fnpf_ice_floe &fl = floe[e.f];
    const double A = e.phi*e.area;
    const double rx = e.xc-fl.x[0], ry = e.yc-fl.x[1];
    const double rbx = fl.R[0][0]*rx + fl.R[1][0]*ry;
    const double rby = fl.R[0][1]*rx + fl.R[1][1]*ry;
    sum[nv*e.f]   += A;
    sum[nv*e.f+1] += A*rby*rby;     // roll, about the body x axis
    sum[nv*e.f+2] += A*rbx*rbx;     // pitch, about the body y axis
    }
    
    if(p->mpi_size>1 && !sum.empty())
    MPI_Allreduce(MPI_IN_PLACE, sum.data(), int(sum.size()), MPI_DOUBLE, MPI_SUM, comm);
    
    // The taper preserves the area of straight edges, not at corners: rescale phi so the footprint
    // carries the floe area exactly (weight = buoyancy at rest). Floes cut by the domain boundary or
    // over dry cells are left as they are.
    vector<double> scale(floe.size(),1.0);
    
    for(size_t f=0; f<floe.size(); ++f)
    {
        fnpf_ice_floe &fl = floe[f];
        
        if(fl.type!=0 && fl.type!=3)
        continue;
        
        const double S0 = sum[nv*f];
        const double tp = fl.tap;
        
        const int inside = fl.bbox[0]-tp>p->global_xmin && fl.bbox[1]+tp<p->global_xmax
                        && (is2D || (fl.bbox[2]-tp>p->global_ymin && fl.bbox[3]+tp<p->global_ymax));
        
        if(inside && S0>0.0 && fl.frozen==0)
        scale[f] = MAX(0.5, MIN(2.0, fl.area/S0));
        
        // spalled rubble: lid pressure and surface depression fade out together
        if(fl.type==3)
        scale[f] *= fl.fade;
        
        // lid-spring frequencies of the footprint (heave, roll, pitch), for the time step; each spring
        // moment with the inertia about the same body axis
        const double Kz  = fl.klid*scale[f]*S0;
        const double Kxx = fl.klid*scale[f]*sum[nv*f+1];
        const double Kyy = fl.klid*scale[f]*sum[nv*f+2];
        const double wr  = sqrt(Kxx/MAX(fl.Ib[0][0],1.0e-20));
        const double wp  = sqrt(Kyy/MAX(fl.Ib[1][1],1.0e-20));
        fl.omega = fl.upright ? sqrt(Kz/MAX(fl.mass,1.0e-20)) : MAX(sqrt(Kz/MAX(fl.mass,1.0e-20)), is2D ? wp : MAX(wr,wp));
        fl.Afp = scale[f]*S0;
    }
    
    for(auto &e : cell)
    e.phi *= scale[e.f];
    
    // spalled rubble fills only what the floes leave of a cell: a floe crushing on into the chip does
    // not add its weight on top of the chip's (the crushed ice is not counted twice)
    int nrub=0;
    for(auto &fl : floe)
    if(fl.type==3)
    ++nrub;
    
    if(nrub>0)
    {
    SLICELOOP4
    dtot(i,j) = 0.0;
    
    for(auto &e : cell)
    if(floe[e.f].type==0)
    dtot(e.i,e.j) += e.phi;
    
    for(auto &e : cell)
    if(floe[e.f].type==3)
    e.phi = MIN(e.phi, MAX(0.0, 1.0 - dtot(e.i,e.j)));
    }
    
    // ice cover of the cells (floes and fading rubble), for the wind
    SLICELOOP4
    cover(i,j) = 0.0;
    for(auto &e : cell)
    cover(e.i,e.j) = MIN(1.0, cover(e.i,e.j) + e.phi);

    // Ice in layers (broken pieces under a hull): the lid springs of the layers add up, the time step limit is
    // made for one. Above 1.5 layers they share the stiffness, each still carries its weight.
    SLICELOOP4
    dtot(i,j) = 0.0;

    for(auto &e : cell)
    dtot(e.i,e.j) += e.phi;

    for(auto &e : cell)
    if(dtot(e.i,e.j)>1.5)
    e.ks = 1.5/dtot(e.i,e.j);

    // equilibrium depression of the surface, sum over the floes sharing a cell
    SLICELOOP4
    dtot(i,j) = 0.0;
    
    for(auto &e : cell)
    {
    i=e.i;
    j=e.j;
    dtot(i,j) += e.phi*draft_eff(floe[e.f]);
    }
    
    for(auto &e : cell)
    {
    i=e.i;
    j=e.j;
    e.off = draft_eff(floe[e.f]) - dtot(i,j);
    }
    
    // ghost values for the equilibrium surface gradient in stage_forces
    pgc_->gcsl_start4(p,dtot,50);
}

void fnpf_ice::stage_forces(lexer *p, slice &K, slice &eta)
{
    // per floe: F[3], M[3], Awet, net overwash inflow
    // planar floes: and the moments of the surface plane under the floe
    const int nv = planar ? 20 : 10;
    vector<double> sum(nv*floe.size(),0.0);
    const double wrk = (stage<=nstage) ? rkweight() : 0.0;
    
    // drag of the floes on the water, where the model carries it
    if(tauwx!=nullptr)
    SLICELOOP4
    {
    (*tauwx)(i,j) = 0.0;
    (*tauwy)(i,j) = 0.0;
    }

    for(auto &e : cell)
    {
        i=e.i;
        j=e.j;
        
        WETDRY
        {
        const fnpf_ice_floe &fl = floe[e.f];
        double *s = &sum[nv*e.f];
        
        // overwash water on the top: its weight is carried by the lid like the floe weight, but only the
        // part that stands above the surrounding sea (fl.hoe); water on an awash floe is part of the sea
        const double ho  = owflag ? fl.hoe : 0.0;
        const double pwe = fl.pw + rhow*g*ho;
        
        // bottom plane of the stage floe state at the cell centre; in the edge taper and in cells shared
        // by several floes the bottom is shifted by draft_f - sum_g phi_g*draft_g, so every floe is in
        // equilibrium with the depressed surface (single floe: (1-phi)*draft)
        const double zb  = zbottom(fl,e.xc,e.yc) + e.off;
        const double zbt = zbottom_t(fl,e.xc,e.yc,zb);
        
        double arg = pwe + e.ks*(fl.klid*(wd + eta(i,j) - zb) + fl.clid*(etat(i,j) - zbt));
        
        // planar floes: the weight, on the surface as it is
        if(planar==1)
        {
        arg = pwe;

        const double w = e.phi*e.area;
        const double rx = e.xc - fl.x[0];
        const double ry = is2D ? 0.0 : e.yc - fl.x[1];
        const double ze = wd + eta(i,j) + dtot(i,j);
        s[10] += w;
        s[11] += w*rx;
        s[12] += w*ry;
        s[13] += w*rx*rx;
        s[14] += w*rx*ry;
        s[15] += w*ry*ry;
        s[16] += w*ze;
        s[17] += w*ze*rx;
        s[18] += w*ze*ry;

        // grounded: the part of the weight the water is too shallow to carry
        const double dgr = draft_eff(fl) - (water_depth(p,i,j) + eta(i,j) + dtot(i,j));
        if(dgr>0.0)
        s[19] += rhow*g*MIN(dgr,draft_eff(fl))*w;
        }

        // Coriolis force on the floe (W 211), spread over its footprint as its mass
        if(!is2D && fl.type==0)
        {
        const double fc = coriolis(i,j);
        if(fc!=0.0)
        {
        const double me = (fl.rho*fl.h + rhow*ho)*e.phi*e.area;
        s[0] += me*fc*fl.v[1];
        s[1] -= me*fc*fl.v[0];
        }
        }

        // force of the waves on the ice (SEASTATE)
        {
        if(fl.type==0 && pwaves!=nullptr)
        {
        const double wx = pwaves->tx(i,j), wy = pwaves->ty(i,j);
        const double A = e.phi*e.area;
        s[0] += A*wx;
        s[1] += is2D ? 0.0 : A*wy;
        s[5] += (e.xc - fl.x[0])*A*wy - (e.yc - fl.x[1])*A*wx;
        }
        }

        // The net load a floe can carry is its full-submergence buoyancy (plus the water on its top):
        // where the surface stands above the floe top (a pitching edge under a crest), the stiff lid
        // spring would otherwise press the surface down by k*(eta - z_b) >> rho_w*g*h and squeeze out a
        // spike in front of the edge; on fine grids this lifted the floe off (A 416, 0: no cap).
        // The cap is the buoyancy of the whole floe spread over its loaded footprint: per projected area
        // h/cos(tilt), and the full floe area over the part of the footprint inside the domain. Without
        // the two factors a strongly tilted floe, or one cut by the domain side wall, could not carry its
        // weight under the cap and sank (MIZ strip, floes drifted against the side walls).
        if(pcap>0.0)
        {
        const double cz   = MAX(fabs(fl.nb[2]), 0.3);
        const double acut = (fl.Afp>0.0) ? MAX(1.0, fl.area/fl.Afp) : 1.0;
        arg = MIN(arg, pcap*rhow*g*(fl.h/cz + ho)*acut);
        }
        
        e.pl = MAX(arg,0.0);
        if(stage==1)
        e.pl1 = e.pl;
        
        // The floe weight is carried by the footprint, i.e. distributed like phi, not concentrated at the
        // centre of mass: its moment is taken with the same cells (also where the floe lifts off). The
        // tapered and rescaled footprint centroid differs slightly from the polygon centroid; without this
        // every floe starts with a moment, tilts, and a tilted floe slides in still water.
        {
        const double Aw = e.phi*e.area*pwe;
        s[3] -= (e.yc - fl.x[1])*Aw;
        s[4] += (e.xc - fl.x[0])*Aw;
        }
        
        {
        // Static part p_eq*grad(eta_eq) of the lid force (p_eq = phi*rho_i*g*h, eta_eq = -sum phi*draft),
        // removed on all footprint cells, also where the floe lifts off. It sums to zero for a single
        // floe, but where the edge tapers of neighbouring floes overlap it pulls them together (the water
        // between two floes at rest is flat). Removing it only on loaded cells, as before, broke the
        // zero sum whenever part of a floe lifted off and gave a mean up-wave force (~0.6 N on a
        // 134 kg floe in H = 0.2 m waves). What remains is exactly zero at rest and keeps the
        // wave-induced terms p_eq*grad(eta'), p'*grad(eta_eq) (side/waterline force), p'*grad(eta').
        const double Aw = pwe*e.phi*e.area;
        const double dxc0 = p->XP[IP1]-p->XP[IM1];
        const double exq0 = -(dtot(i+1,j)-dtot(i-1,j))/dxc0;
        double eyq0 = 0.0;
        if(!is2D)
        eyq0 = -(dtot(i,j+1)-dtot(i,j-1))/(p->YP[JP1]-p->YP[JM1]);
        s[0] += Aw*exq0;
        s[1] += Aw*eyq0;
        const double rz0 = zbottom(fl,e.xc,e.yc) + e.off - fl.x[2];
        s[3] -= rz0*Aw*eyq0;
        s[4] += rz0*Aw*exq0;
        s[5] += (e.xc-fl.x[0])*Aw*eyq0 - (e.yc-fl.x[1])*Aw*exq0;
        }
        // air-ice skin drag on the top surface, relative to the floe (also where the floe lifts off)
        if(Cai>0.0 && fl.type==0)
        if(windarea!=1 || (e.xc>=wxs && e.xc<=wxe && (is2D || (e.yc>=wys && e.yc<=wye))))
        {
        const double A = e.phi*e.area;
        const double rx = e.xc - fl.x[0];
        const double ry = e.yc - fl.x[1];
        const double rz = zbottom(fl,e.xc,e.yc) + e.off + fl.h - fl.x[2];
        const double upx = fl.v[0] + fl.w[1]*rz - fl.w[2]*ry;
        const double upy = is2D ? 0.0 : fl.v[1] + fl.w[2]*rx - fl.w[0]*rz;
        double ua,va;
        air_velocity(p,i,j,ua,va);
        const double du = ua - upx;
        const double dv = is2D ? 0.0 : va - upy;
        const double mag = sqrt(du*du + dv*dv);
        const double fx = rhoa*Cai*A*mag*du;
        const double fy = rhoa*Cai*A*mag*dv;
        s[0] += fx;
        s[1] += fy;
        s[3] += -rz*fy;
        s[4] +=  rz*fx;
        s[5] += rx*fy - ry*fx;
        }
        
        // Form drag of the submerged edges (A 417): the outer half of the edge taper carries the edge length
        // A/tap; the edge normal is the gradient of the footprint depression, the submerged height the
        // draft. F = 1/2 rho_w C_e d len |du_n| du_n n with the relative surface velocity du.
        if(Ce>0.0 && fl.type==0 && fl.upright==0 && e.phi<=0.5 && fl.tap>0.0)
        {
        const double dxc = p->XP[IP1]-p->XP[IM1];
        double nx = (dtot(i+1,j)-dtot(i-1,j))/dxc;
        double ny = is2D ? 0.0 : (dtot(i,j+1)-dtot(i,j-1))/(p->YP[JP1]-p->YP[JM1]);
        const double nn = sqrt(nx*nx + ny*ny);
        if(nn>1.0e-12)
        {
        nx/=nn;
        ny/=nn;
        const double d   = draft_eff(fl);
        const double len = e.area/fl.tap;
        const double rx = e.xc - fl.x[0];
        const double ry = e.yc - fl.x[1];
        const double rz = zbottom(fl,e.xc,e.yc) + e.off + 0.5*d - fl.x[2];
        double us,vs;
        surface_velocity(p,i,j,us,vs);
        if(pwaves!=nullptr)
        {
        us += pwaves->us(i,j);
        vs += pwaves->vs(i,j);
        }
        const double upx = fl.v[0] + fl.w[1]*rz - fl.w[2]*ry;
        const double upy = is2D ? 0.0 : fl.v[1] + fl.w[2]*rx - fl.w[0]*rz;
        const double dun = (us - upx)*nx + (vs - upy)*ny;
        const double fn  = 0.5*rhow*Ce*d*len*fabs(dun)*dun;
        const double fx = fn*nx;
        const double fy = fn*ny;
        if(tauwx!=nullptr)
        {
        (*tauwx)(i,j) -= fx/e.area;
        (*tauwy)(i,j) -= fy/e.area;
        }
        s[0] += fx;
        s[1] += fy;
        s[3] += -rz*fy;
        s[4] +=  rz*fx;
        s[5] += rx*fy - ry*fx;
        }
        }
        
        // Form drag of floes smaller than a few cells (no taper): the same edge pressure integrated around a disc of the
        // floe area, F = 1/2 rho_w C_e d (4/3) D |du| du, spread over the footprint
        if(Ce>0.0 && fl.type==0 && fl.frozen==0 && fl.tap<=0.0 && fl.area>0.0)
        {
        double us,vs;
        surface_velocity(p,i,j,us,vs);
        if(pwaves!=nullptr)
        {
        us += pwaves->us(i,j);
        vs += pwaves->vs(i,j);
        }
        const double du = us - fl.v[0], dv = is2D ? 0.0 : vs - fl.v[1];
        const double le = is2D ? 2.0*fl.width2D : 4.0/3.0*2.0*sqrt(fl.area/PI);
        const double cf_ = 0.5*rhow*Ce*draft_eff(fl)*le/fl.area*e.phi*sqrt(du*du + dv*dv);
        const double A = e.area;
        s[0] += cf_*A*du;
        s[1] += cf_*A*dv;
        s[5] += (e.xc - fl.x[0])*cf_*A*dv - (e.yc - fl.x[1])*cf_*A*du;
        if(tauwx!=nullptr)
        {
        (*tauwx)(i,j) -= cf_*du;
        (*tauwy)(i,j) -= cf_*dv;
        }
        }

        // Overwash over the outer half of the edge taper (phi <= 1/2, a band of width tap along the edge,
        // so each cell carries the edge length A/tap). Outside level: surface without the equilibrium
        // depression of the footprint. Weir flow onto the top when it stands above top + h_o, off the
        // top when the water on it stands higher; the inflow is brought to the floe velocity.
        if(owflag && fl.type==0 && e.phi<=0.5 && fl.tap>0.0)
        {
        const double zt = zbottom(fl,e.xc,e.yc) + fl.h;
        const double zo = wd + eta(i,j) + dtot(i,j);
        const double len = e.area/fl.tap;
        const double hw = (fl.area>0.0) ? fl.Vo/fl.area : 0.0;   // water depth on the top
        const double dh = zo - (zt + hw);
        double q = 0.0;
        
        if(dh>0.0)
        q = Cw*sqrt(2.0*g)*dh*sqrt(dh)*len;
        
        if(dh<=0.0 && hw>0.0)
        {
        const double hd = MIN(hw, MAX(0.0, zt + hw - MAX(zo,zt)));
        q = -Cw*sqrt(2.0*g)*hd*sqrt(hd)*len;
        }
        
        if(q>0.0)
        {
        const double rx = e.xc - fl.x[0];
        const double ry = e.yc - fl.x[1];
        const double rz = zt - fl.x[2];
        double us,vs;
        surface_velocity(p,i,j,us,vs);
        if(pwaves!=nullptr)
        {
        us += pwaves->us(i,j);
        vs += pwaves->vs(i,j);
        }
        const double upx = fl.v[0] + fl.w[1]*rz - fl.w[2]*ry;
        const double upy = is2D ? 0.0 : fl.v[1] + fl.w[2]*rx - fl.w[0]*rz;
        const double fx = rhow*q*(us - upx);
        const double fy = rhow*q*(vs - upy);
        s[0] += fx;
        s[1] += fy;
        s[3] += -rz*fy;
        s[4] +=  rz*fx;
        s[5] += rx*fy - ry*fx;
        }
        
        s[7] += q;
        s[8] += len*zo;
        s[9] += len;
        owr(i,j) += wrk*q/e.area;
        }
        
        if(arg<=0.0)
        continue;
        
        // lid pressure into the dynamic FSBC: dFi/dt = ... - p/rho_w
        K(i,j) -= e.phi*arg/rhow;
        
        const double A = e.phi*e.area;
        const double pA = arg*A;
        
        const double rx = e.xc - fl.x[0];
        const double ry = e.yc - fl.x[1];
        const double rz = zb - fl.x[2];
        
        // Lid pressure on the loaded surface z = eta: dF = p*A_h*(-deta/dx, -deta/dy, 1).
        // This is exactly the reaction of the pressure given to the fluid, so horizontal momentum is
        // conserved. Under the rigid part eta follows the floe bottom (slope force); in the edge taper
        // the surface gradient carries the side (waterline) pressure of the floe, which gives the
        // relative-elevation part of the mean wave drift force. The bottom tilt alone misses it and
        // lets floes drift up-wave in reflected wave fields.
        // (The static part p_eq*grad(eta_eq) is removed above on all footprint cells.)
        const double ex = (eta(i+1,j)-eta(i-1,j))/(p->XP[IP1]-p->XP[IM1]);
        const double ey = is2D ? 0.0 : (eta(i,j+1)-eta(i,j-1))/(p->YP[JP1]-p->YP[JM1]);
        double fx = -pA*ex;
        double fy = -pA*ey;
        double fz = pA;
        
        // pieces of the size of a cell: the surface slope between them is not resolved; plates stay level
        if(fl.upright || fl.plate>0)
        fx = fy = 0.0;

        // ice-water skin drag on the relative horizontal velocity at the surface
        if(Cd>0.0)
        {
        double us,vs;
        surface_velocity(p,i,j,us,vs);
        if(pwaves!=nullptr)
        {
        us += pwaves->us(i,j);
        vs += pwaves->vs(i,j);
        }
        
        const double upx = fl.v[0] + fl.w[1]*rz - fl.w[2]*ry;
        const double upy = fl.v[1] + fl.w[2]*rx - fl.w[0]*rz;
        
        const double du = us - upx;
        const double dv = vs - upy;
        const double mag = sqrt(du*du + dv*dv);
        
        fx += rhow*Cd*A*mag*du;
        fy += rhow*Cd*A*mag*dv;
        if(tauwx!=nullptr)
        {
        (*tauwx)(i,j) -= rhow*Cd*e.phi*mag*du;
        (*tauwy)(i,j) -= rhow*Cd*e.phi*mag*dv;
        }
        }
        
        s[0] += fx;
        s[1] += fy;
        s[2] += fz;
        s[3] += ry*fz - rz*fy;
        s[4] += rz*fx - rx*fz;
        s[5] += rx*fy - ry*fx;
        s[6] += A;
        }
    }
    
    if(p->mpi_size>1 && !sum.empty())
    MPI_Allreduce(MPI_IN_PLACE, sum.data(), int(sum.size()), MPI_DOUBLE, MPI_SUM, comm);
    
    for(size_t f=0; f<floe.size(); ++f)
    {
        fnpf_ice_floe &fl = floe[f];
        const double *s = &sum[nv*f];
        
        for(int q=0;q<3;++q)
        {
        fl.F[q] = s[q];
        fl.M[q] = s[3+q];
        }
        fl.Awet = s[6];
        fl.qo += wrk*s[7];
        
        // form drag (A 417) of the piece as a whole, width sqrt(area), in still water
        if(fl.upright && fl.type==0)
        {
        const double b = sqrt(fl.area);
        const double kd = 0.5*rhow*Ce*draft_eff(fl)*b;
        const double vm = sqrt(fl.v[0]*fl.v[0] + fl.v[1]*fl.v[1]);
        fl.F[0] -= kd*vm*fl.v[0];
        fl.F[1] -= kd*vm*fl.v[1];
        fl.M[2] -= kd*b*b*b/16.0*fabs(fl.w[2])*fl.w[2];
        }

        // Overwash load: the water on the top loads the floe only where it stands above the surrounding sea
        // (edge-mean outside level zo). Water above the top of an awash floe is part of the sea and is
        // carried by the sea; counting it as dead weight sank thin floes in steep waves: the extra load
        // pushed the floe down, more water flowed on, and the floe went under (McGovern b 2.5, lambda/L 4.7).
        if(owflag && fl.type==0)
        {
        const double ho = (fl.area>0.0) ? fl.Vo/fl.area : 0.0;
        if(s[9]>0.0)
        {
        const double zt = zbottom(fl,fl.x[0],fl.x[1]) + fl.h;
        fl.hoe = MAX(0.0, MIN(ho, zt + ho - s[8]/s[9]));
        }
        else
        fl.hoe = ho;
        }

        if(planar==1 && fl.type==0)
        {
        surface_plane(p,s+10,fl);
        fl.Ngr = s[19];
        }
    }
}

void fnpf_ice::attach_waves(lexer *p, seastate_f *pwave)
{
    if(pwaves==nullptr)
    pwaves = new ice_waves(p,pwave,true);
}

void fnpf_ice::wave_fields(lexer *p)
{
    // concentration (the sum of the coverages, at most 1), mean thickness and floe diameter of the ice in the cells
    if(pwaves==nullptr)
    return;

    SLICELOOP4
    {
    pwaves->c(i,j) = 0.0;
    pwaves->h(i,j) = 0.0;
    pwaves->D(i,j) = 0.0;
    }

    for(auto &e : cell)
    if(floe[e.f].type==0)
    {
    pwaves->c(e.i,e.j) += e.phi;
    pwaves->h(e.i,e.j) += e.phi*floe[e.f].h;
    pwaves->D(e.i,e.j) += e.phi*(is2D ? floe[e.f].area/floe[e.f].width2D : 2.0*sqrt(floe[e.f].area/PI));
    }

    SLICELOOP4
    if(pwaves->c(i,j)>0.0)
    {
    pwaves->h(i,j) /= pwaves->c(i,j);
    pwaves->D(i,j) /= pwaves->c(i,j);
    if(pwaves->D(i,j) >= (is2D ? p->DXN[IP] : MIN(p->DXN[IP],p->DYN[JP])))
    pwaves->D(i,j) = 0.0;
    pwaves->c(i,j) = MIN(1.0,pwaves->c(i,j));
    }
}

void fnpf_ice::surface_plane(lexer *p, const double *m, fnpf_ice_floe &fl)
{
    // Planar floes: the plane z = z0 + a rx + b ry of the surface (without the depression of the floes) under
    // the footprint by weighted least squares; m: sum w, w rx, w ry, w rx^2, w rx ry, w ry^2, w z, w z rx, w z ry
    if(m[0]<=0.0)
    return;

    const double xm = m[1]/m[0], ym = m[2]/m[0], zm = m[6]/m[0];
    const double cxx = m[3]/m[0] - xm*xm;
    const double cxy = m[4]/m[0] - xm*ym;
    const double cyy = m[5]/m[0] - ym*ym;
    const double czx = m[7]/m[0] - zm*xm;
    const double czy = m[8]/m[0] - zm*ym;

    double a=0.0, b=0.0;
    const double det = cxx*cyy - cxy*cxy;

    // a floe in one or two cells has no plane (the centroids of its parts in one point or on one line): level only
    const double r2 = 1.0e-3*fl.rbound*fl.rbound;

    if(is2D)
    a = (cxx>r2) ? czx/cxx : 0.0;

    else if(cxx+cyy>r2 && det>1.0e-3*(cxx+cyy)*(cxx+cyy))
    {
    a = (czx*cyy - czy*cxy)/det;
    b = (czy*cxx - czx*cxy)/det;
    }

    fl.sf[0] = zm - a*xm - b*ym;
    fl.sf[1] = MAX(-0.5,MIN(0.5,a));
    fl.sf[2] = MAX(-0.5,MIN(0.5,b));
}

void fnpf_ice::quat_to_matrix(const double *q, double (*R)[3])
{
    const double w=q[0], x=q[1], y=q[2], z=q[3];

    R[0][0] = 1.0 - 2.0*(y*y + z*z);
    R[0][1] = 2.0*(x*y - w*z);
    R[0][2] = 2.0*(x*z + w*y);
    R[1][0] = 2.0*(x*y + w*z);
    R[1][1] = 1.0 - 2.0*(x*x + z*z);
    R[1][2] = 2.0*(y*z - w*x);
    R[2][0] = 2.0*(x*z - w*y);
    R[2][1] = 2.0*(y*z + w*x);
    R[2][2] = 1.0 - 2.0*(x*x + y*y);
}

void fnpf_ice::quat_to_euler(const double *q, double &roll, double &pitch, double &yaw)
{
    const double w=q[0], x=q[1], y=q[2], z=q[3];

    roll  = atan2(2.0*(w*x + y*z), 1.0 - 2.0*(x*x + y*y));
    const double sp = 2.0*(w*y - z*x);
    pitch = fabs(sp)>=1.0 ? copysign(0.5*PI,sp) : asin(sp);
    yaw   = atan2(2.0*(w*z + x*y), 1.0 - 2.0*(y*y + z*z));
}

void fnpf_ice::quat_normalize(double *q)
{
    const double n = sqrt(q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3]);
    for(int a=0;a<4;++a)
    q[a]/=n;
}
