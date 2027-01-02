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

#include"6DOF_obj_fnpf.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include<algorithm>

// Water on the decks with freeboard (X 27): fnpf_deck_layer in the frame of the body, once per time step on every rank
// alike. The columns of such a deck hold no water (ray_cast_fnpf); what a crest leaves on it loads the body here.
//
// The water comes out of the waves next to the hull and goes back there when it runs off (deck_source).
//
// Not in it: water that falls onto the deck from above, the pressure on the sides of a step in the deck.

void sixdof_obj_fnpf::deck_ini(lexer *p, ghostcell *pgc)
{
    // the cells of the deck: the highest face of the body over the cell looks up and lies above still water when the
    // body floats upright at its starting height (freeboard)
    dk_ini = true;
    dk = fnpf_deck_layer();
    
    if(p->X27<=0 || tricount==0)
    return;
    
    double lo[2]={1.0e20,1.0e20}, hi[2]={-1.0e20,-1.0e20}, top=-1.0e20;
    for(int m=0; m<tricount; ++m)
    for(int q=0; q<3; ++q)
    {
        lo[0] = MIN(lo[0],tri_x0[m][q]); hi[0] = MAX(hi[0],tri_x0[m][q]);
        lo[1] = MIN(lo[1],tri_y0[m][q]); hi[1] = MAX(hi[1],tri_y0[m][q]);
        top = MAX(top,tri_z0[m][q]);
    }
    
    if(c0z+top<=p->wd)
    return;
    
    // half the cells of the grid, 200 along and across at most
    const bool d3 = p->j_dir==1;
    const int nx = MIN(MAX(int(ceil((hi[0]-lo[0])/(0.5*p->DXM))),4),200);
    const int ny = d3 ? MIN(MAX(int(ceil((hi[1]-lo[1])/(0.5*p->DXM))),4),200) : 1;
    const double dx = (hi[0]-lo[0])/nx, dy = (hi[1]-lo[1])/ny;
    
    if(dx<=0.0 || dy<=0.0)
    return;
    
    std::vector<signed char> deck(nx*ny,0);
    std::vector<double> z(nx*ny,-1.0e20);
    
    for(int m=0; m<tricount; ++m)
    {
        const double *const X=tri_x0[m], *const Y=tri_y0[m], *const Z=tri_z0[m];
        const Eigen::Vector3d a(X[1]-X[0],Y[1]-Y[0],Z[1]-Z[0]), b(X[2]-X[0],Y[2]-Y[0],Z[2]-Z[0]), nv = a.cross(b);
        if(fabs(nv(2))<=1.0e-12*nv.norm() || nv.norm()<=0.0)
        continue;
        
        const bool up = nv(2)>0.7*nv.norm();
        const int i0 = MAX(0,int((std::min({X[0],X[1],X[2]})-lo[0])/dx-0.5)), i1 = MIN(nx-1,int((std::max({X[0],X[1],X[2]})-lo[0])/dx+0.5));
        const int j0 = MAX(0,int((std::min({Y[0],Y[1],Y[2]})-lo[1])/dy-0.5)), j1 = MIN(ny-1,int((std::max({Y[0],Y[1],Y[2]})-lo[1])/dy+0.5));
        
        for(int jj=j0; jj<=j1; ++jj)
        for(int ii=i0; ii<=i1; ++ii)
        {
            // slightly off the centre: no hits on the edges of faces
            const double x = lo[0]+(ii+0.5+1.234e-7)*dx-X[0], y = lo[1]+(jj+0.5+3.142e-7)*dy-Y[0];
            const double s = (x*b(1)-y*b(0))/nv(2), t = (y*a(0)-x*a(1))/nv(2);
            if(s<0.0 || t<0.0 || s+t>1.0)
            continue;
            
            const double h = Z[0] + s*a(2) + t*b(2);
            const int q = jj*nx+ii;
            if(h>z[q])
            {
            z[q] = h;
            deck[q] = up && c0z+h>p->wd ? 1 : 0;
            }
        }
    }
    
    std::vector<double> h, hu, hv;     // of a checkpoint
    h.swap(dk_h); hu.swap(dk_hu); hv.swap(dk_hv);
    
    dk.set(nx,ny,lo[0],lo[1],dx,dy,deck,z);
    
    if((int)h.size()==dk.cells() && hu.size()==h.size() && hv.size()==h.size())
    {
    dk.h = h; dk.hu = hu; dk.hv = hv;
    }
    
    // the grid
    double lim[4] = {-p->XN[marge],p->XN[marge+p->knox],-p->YN[marge],p->YN[marge+p->knoy]};
    pgc->globalmax(lim,4);
    dk_lim[0]=-lim[0]; dk_lim[1]=lim[1]; dk_lim[2]=-lim[2]; dk_lim[3]=lim[3];
}

void sixdof_obj_fnpf::deck_step(lexer *p, fdm_fnpf *c, ghostcell *pgc, const double *psi0)
{
    if(!dk_ini)
    deck_ini(p,pgc);
    
    for(double &f : dk_F)
    f = 0.0;
    
    std::fill(dk_w.begin(),dk_w.end(),0.0);
    dk_s.clear();
    
    if(!dk.on())
    return;
    
    const bool d3 = p->j_dir==1;
    const std::vector<fnpf_deck_layer::face> &rim = dk.rim();
    const int ne = (int)rim.size();
    const Eigen::Vector3d vb(u_fb(0),u_fb(1),u_fb(2)), wb(u_fb(3),u_fb(4),u_fb(5));
    
    // the water around the hull next to the rim: the first column with a free surface outwards
    const int np = 5, nv = 6;
    std::vector<double> v(size_t(ne)*np*nv,0.0);
    std::vector<Eigen::Vector3d> P(ne);
    std::vector<char> wall(ne,0);
    const double *const X = &p->XN[marge], *const Y = &p->YN[marge];
    
    // a grid wall through the middle of a body (half a ship) mirrors what lies beyond it
    auto mirror = [&](double a, double b0, double b1) {return a<b0 ? 2.0*b0-a : (a>b1 ? 2.0*b1-a : a);};
    auto inside = [&](double x, double y) {return x>=dk_lim[0] && x<=dk_lim[1] && (!d3 || (y>=dk_lim[2] && y<=dk_lim[3]));};
    
    for(int e=0; e<ne; ++e)
    {
        double xb[3];
        dk.rim_point(e,xb);
        P[e] = c_ + R_*Eigen::Vector3d(xb[0],xb[1],xb[2]);
        
        Eigen::Vector3d o = R_.col(rim[e].d/2)*(rim[e].d%2==0 ? -1.0 : 1.0);
        o(2) = 0.0;
        if(!d3)
        o(1) = 0.0;
        o /= MAX(o.norm(),1.0e-10);
        
        double xc[3];
        dk.cell_point(rim[e].q,xc);
        const Eigen::Vector3d C = c_ + R_*Eigen::Vector3d(xc[0],xc[1],xc[2]);
        const Eigen::Vector3d N = P[e] + 0.5*p->DXM*o;
        
        if(inside(C(0),C(1)) && !inside(N(0),N(1)))
        {
        wall[e] = 1;
        continue;
        }
        
        for(int m=0; m<np; ++m)
        {
            const Eigen::Vector3d S = P[e] + (0.25+0.5*m)*p->DXM*o;
            const double x = mirror(S(0),dk_lim[0],dk_lim[1]), y = d3 ? mirror(S(1),dk_lim[2],dk_lim[3]) : 0.0;
            i = int(std::upper_bound(X,X+p->knox+1,x)-X)-1;
            j = d3 ? int(std::upper_bound(Y,Y+p->knoy+1,y)-Y)-1 : 0;
            
            if(i<0 || i>=p->knox || j<0 || j>=p->knoy || p->flagslice4[IJ]<=0 || p->wet[IJ]==0)
            continue;
            
            k = p->knoz;
            if(c->FBF[FIJK]>0.5)
            continue;
            
            double *const w = &v[(size_t(e)*np+m)*nv];
            w[0] = 1.0;
            w[1] = p->wd + c->eta(i,j);
            w[2] = (c->Fx(i,j) - c->Ex(i,j)*c->Fz(i,j))*(x!=S(0) ? -1.0 : 1.0);
            w[3] = d3 ? (c->Fy(i,j) - c->Ey(i,j)*c->Fz(i,j))*(y!=S(1) ? -1.0 : 1.0) : 0.0;
            w[4] = c->Fz(i,j);
            
            // the pressure at the height of the edge over that of the water's depth: in a crest the water accelerates
            // downwards and presses less (phi_t of the last solve of the loads, face_data_fnpf)
            const double ho = w[1]-P[e](2);
            if(ho>0.0)
            {
                for(k=p->knoz-1; k>0; --k)
                if(p->ZSN[FIJK]<=P[e](2))
                break;
                
                const int q = FIJK;
                const double s = MAX(0.0,MIN(1.0,(P[e](2)-p->ZSN[q])/MAX(p->ZSN[q+1]-p->ZSN[q],1.0e-20)));
                auto at = [&](const double *f) {return (1.0-s)*f[q] + s*f[q+1];};
                const double U = at(c->U), V = at(c->V), W = at(c->W);
                double ft = at(psi0);
                
                if(chi_on)
                {
                const Eigen::Vector3d Vh = vb + wb.cross(Eigen::Vector3d(x,y,P[e](2))-c_);
                ft -= Vh(0)*U + Vh(1)*V + Vh(2)*W;
                }
                
                const double g = fabs(p->W22);
                w[5] = MAX(0.0,MIN(1.5,(-ft - 0.5*(U*U+V*V+W*W) + g*(p->wd-P[e](2)))/(g*ho)));
            }
        }
    }
    
    if(ne>0)
    pgc->globalsum(v.data(),int(v.size()));
    
    std::vector<fnpf_deck_layer::state> out(ne);
    std::vector<double> pe(ne,0.0);
    bool water = !dk.dry();
    
    for(int e=0; e<ne; ++e)
    {
        out[e].wall = wall[e];
        
        for(int m=0; m<np; ++m)
        {
            const double *const w = &v[(size_t(e)*np+m)*nv];
            if(w[0]<0.5)
            continue;
            
            const double ho = MAX(0.0,w[1]/w[0]-P[e](2))/MAX(R_(2,2),0.1);
            pe[e] = fabs(p->W22)*w[5]/w[0];     // the pressure over the depth, by the density
            out[e].h = ho;
            const Eigen::Vector3d ur = R_.transpose()*(Eigen::Vector3d(w[2],w[3],w[4])/w[0] - vb - wb.cross(P[e]-c_));
            out[e].u = ur(0);
            out[e].v = ur(1);
            break;
        }
        
        water = water || out[e].h>0.0;
    }
    
    // the acceleration of the body over the last step
    const double dt = dk_t>-1.0e19 ? p->simtime-dk_t : 0.0;
    Eigen::Matrix<double,6,1> a = Eigen::Matrix<double,6,1>::Zero();
    if(dt>1.0e-12)
    a = (u_fb.head<6>()-dk_v)/dt;
    
    dk_t = p->simtime;
    dk_v = u_fb.head<6>();
    
    if(!water)
    return;
    
    // apparent gravity in the frame of the body: along the deck and into it
    const int n = dk.cells();
    const Eigen::Vector3d ac = a.head<3>(), al = a.tail<3>(), gv(p->W20,p->W21,p->W22);
    std::vector<double> g(3*size_t(n));
    for(int q=0; q<n; ++q)
    {
        double xc[3];
        dk.cell_point(q,xc);
        const Eigen::Vector3d r = R_*Eigen::Vector3d(xc[0],xc[1],xc[2]);
        const Eigen::Vector3d f = R_.transpose()*(gv - ac - al.cross(r) - wb.cross(wb.cross(r)));
        g[3*q]   = f(0);
        g[3*q+1] = d3 ? f(1) : 0.0;
        g[3*q+2] = -f(2);
    }
    
    std::vector<double> ho(ne);
    for(int e=0; e<ne; ++e)
    ho[e] = out[e].h;
    
    // the depth that gives the push of the water outside in the apparent gravity on the deck
    for(int e=0; e<ne; ++e)
    if(out[e].h>0.0)
    out[e].h *= sqrt(pe[e]/MAX(g[3*rim[e].q+2],0.05*fabs(p->W22)));
    
    dk.step(dt,out,g);
    deck_source_ini(p,c,pgc,wall,P,ho,p->dt);
    
    // the load: the weight of the water in the apparent gravity, normal to the deck, on the part of the body in the grid
    dk_w.assign(n,0.0);
    
    for(int q=0; q<n; ++q)
    if(dk.depth(q)>0.0 && g[3*q+2]>0.0)
    {
        double xc[3];
        dk.cell_point(q,xc);
        const Eigen::Vector3d r = R_*Eigen::Vector3d(xc[0],xc[1],xc[2]);
        if(!inside(c_(0)+r(0),c_(1)+r(1)))
        continue;
        
        dk_w[q] = p->W1*g[3*q+2]*dk.depth(q)*dk.area();
        const Eigen::Vector3d f = -dk_w[q]*R_.col(2), mo = r.cross(f);
        for(int m=0; m<3; ++m)
        {
        dk_F[m]   += f(m);
        dk_F[3+m] += mo(m);
        }
    }
    
    // the largest since the last line in the log
    dk_max = MAX(dk_max,dk.volume());
}

// The points of the source in the water of a grid: f(face, weight), for the column of i,j
template<class F> void sixdof_obj_fnpf::deck_samples(lexer *p, fdm_fnpf *c, F f)
{
    const bool d3 = p->j_dir==1;
    const double *const X = &p->XN[marge], *const Y = &p->YN[marge];
    const double ds = 0.25*p->DXM;
    
    for(int e=0; e<(int)dk_s.size(); ++e)
    {
        const deck_face &s = dk_s[e];
        const int nl = MAX(1,int(ceil(s.L/ds))), nt = d3 ? MAX(1,int(ceil(s.len/ds))) : 1;
        
        for(int a=0; a<nl; ++a)
        for(int b=0; b<nt; ++b)
        {
            const double r = (a+0.5)/nl, t = ((b+0.5)/nt-0.5)*s.len;
            const double x = s.x + r*s.L*s.ox - t*s.oy, y = s.y + r*s.L*s.oy + t*s.ox;
            if(x<dk_lim[0] || x>dk_lim[1] || (d3 && (y<dk_lim[2] || y>dk_lim[3])))
            continue;
            
            i = int(std::upper_bound(X,X+p->knox+1,x)-X)-1;
            j = d3 ? int(std::upper_bound(Y,Y+p->knoy+1,y)-Y)-1 : 0;
            
            if(i<0 || i>=p->knox || j<0 || j>=p->knoy || p->flagslice4[IJ]<=0 || p->wet[IJ]==0)
            continue;
            
            k = p->knoz;
            if(c->FBF[FIJK]>0.5)
            continue;
            
            // from the edge to zero at the width of the source
            f(e,(1.0-r)/double(nl*nt));
        }
    }
}

void sixdof_obj_fnpf::deck_source_ini(lexer *p, fdm_fnpf *c, ghostcell *pgc, const std::vector<char> &wall, const std::vector<Eigen::Vector3d> &P, const std::vector<double> &ho, double dt)
{
    // the strip along the edge that gives the water: twice as wide as the water is deep over the edge, 2.5 cells at least
    const std::vector<fnpf_deck_layer::face> &rim = dk.rim();
    const bool d3 = p->j_dir==1;
    
    if(dt<=0.0)
    return;
    
    for(int e=0; e<(int)rim.size(); ++e)
    {
        const double V = dk.rim_inflow(e);
        if(V==0.0 || wall[e] || P[e](0)<dk_lim[0] || P[e](0)>dk_lim[1] || (d3 && (P[e](1)<dk_lim[2] || P[e](1)>dk_lim[3])))
        continue;
        
        Eigen::Vector3d o = R_.col(rim[e].d/2)*(rim[e].d%2==0 ? -1.0 : 1.0);
        o(2) = 0.0;
        if(!d3)
        o(1) = 0.0;
        o /= MAX(o.norm(),1.0e-10);
        
        // in 2D per width of the slice
        dk_s.push_back({P[e](0),P[e](1),o(0),o(1),dk.rim_length(e),MAX(2.5*p->DXM,2.0*ho[e]),V/dt*(d3 ? 1.0 : p->DYN[marge]/dk.rim_length(e))});
    }
    
    if(dk_s.empty())
    return;
    
    // the weights in the water of level 0
    std::vector<double> w(dk_s.size(),0.0);
    deck_samples(p,c,[&](int e, double a) {w[e] += a;});
    pgc->globalsum(w.data(),int(w.size()));
    
    for(size_t e=0; e<w.size(); ++e)
    dk_s[e].q = w[e]>1.0e-3 ? dk_s[e].q/w[e] : 0.0;
    
    dk_S.assign(size_t(p->imax)*p->jmax,0.0);
    deck_samples(p,c,[&](int e, double a) {dk_S[IJ] += a*dk_s[e].q/(p->DXN[IP]*p->DYN[JP]);});
}

void sixdof_obj_fnpf::deck_source(lexer *p, fdm_fnpf *c, slice &eta, slice &Fifsf, double dt, bool l0)
{
    if(dk_s.empty())
    return;
    
    // the surface moves by de, its potential with it: phi(eta+de) = phi(eta) + phi_z de
    if(l0)
    {
        SLICELOOP4
        if(dk_S[IJ]!=0.0)
        {
        eta(i,j)   -= dt*dk_S[IJ];
        Fifsf(i,j) -= dt*dk_S[IJ]*c->Fz(i,j);
        }
    }
    
    else
    deck_samples(p,c,[&](int e, double a)
    {
        const double de = dt*a*dk_s[e].q/(p->DXN[IP]*p->DYN[JP]);
        eta(i,j)   -= de;
        Fifsf(i,j) -= de*c->Fz(i,j);
    });
}

void sixdof_obj_fnpf::deck_strips()
{
    // the load along the strips (fluid_member), on one rank: they are summed over the ranks afterwards
    if(strip_n_<=0 || !dk.on() || dk_F[0]*dk_F[0]+dk_F[1]*dk_F[1]+dk_F[2]*dk_F[2]<=0.0)
    return;
    
    double w=0.0;
    std::vector<double> s(strip_n_,0.0);
    for(int q=0; q<(int)dk_w.size(); ++q)
    if(dk_w[q]>0.0)
    {
        double xc[3];
        dk.cell_point(q,xc);
        const Eigen::Vector3d x = c_ + R_*Eigen::Vector3d(xc[0],xc[1],xc[2]);
        const int ks = int(floor((x - strip_a_).dot(strip_e_)*strip_n_/strip_L_));
        s[MAX(0,MIN(ks,strip_n_-1))] += dk_w[q];
        w += dk_w[q];
    }
    
    if(w>0.0)
    for(int ks=0; ks<strip_n_; ++ks)
    for(int m=0; m<3; ++m)
    strip_F_[3*ks+m] += dk_F[m]*s[ks]/w;
}
