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

// The part rho/2 |u|^2 of the pressure in the loads of a body in FNPF, from the momentum of the water around it.
//
// At a sharp edge the velocity of a potential flow grows without bound, |u|^2 as r^(-2/3) at a right angle. A large
// part of the suction lies within the last cell and is missed: the mean force of waves on a floating box comes out
// several times too high. The gradient of a harmonic potential has a stress without divergence,
//     T = |u|^2/2 I - u u,   div T = 0,
// so that, with a weight w that is 1 at the hull and falls to 0 some cells away from it, and a rigid motion
// xi = e_i or e_i x r (T is symmetric), n into the water at the hull, out of it at the free surface and the bed:
//     int_hull |u|^2/2 xi.n dS = int_hull (xi.u) V.n dS + int_fsf+bed w xi.T.n dS - int_water xi.T.grad(w) dV .
// Nothing of second order in u is left at the hull but the product with its own velocity V. w depends on x and y only:
// 1 in the rectangle around the hull, down to 0 across a strip of a few cells outside it; the columns of the grid
// give the integral over the water.

namespace
{
    const double mz_gap = 1.5, mz_width = 5.0;    // cells: from the hull to the strip, the strip
}

bool sixdof_obj_fnpf::hull_frame(lexer *p, double *z) const
{
    if(tricount==0)
    return false;
    
    double c = p->j_dir==1 ? R_(0,0) : 1.0;
    double s = p->j_dir==1 ? R_(1,0) : 0.0;
    const double l = sqrt(c*c + s*s);
    if(l>1.0e-6) {c/=l; s/=l;} else {c=1.0; s=0.0;}
    
    double a0=1.0e20, a1=-1.0e20, b0=1.0e20, b1=-1.0e20;
    for(int n=0; n<tricount; ++n)
    for(int q=0; q<3; ++q)
    {
        const double a =  c*tri_x[n][q] + s*tri_y[n][q];
        const double b = -s*tri_x[n][q] + c*tri_y[n][q];
        a0 = MIN(a0,a); a1 = MAX(a1,a);
        b0 = MIN(b0,b); b1 = MAX(b1,b);
    }
    
    z[0] = 0.5*(a0+a1);
    z[1] = 0.5*(b0+b1);
    z[2] = c;
    z[3] = s;
    z[4] = 0.5*(a1-a0);
    z[5] = 0.5*(b1-b0);
    
    return true;
}

void sixdof_obj_fnpf::momentum_zone(lexer *p, double h)
{
    mz_h = 0.0;
    double z[6];
    
    // curvilinear grid (G 50): the pressure on the hull
    if(p->geo_curv==1 || !hull_frame(p,z))
    return;
    
    mz_x0 = z[0];
    mz_y0 = z[1];
    mz_c = z[2];
    mz_s = z[3];
    mz_a = z[4] + mz_gap*h;
    mz_b = z[5] + mz_gap*h;
    mz_h = h;
}

bool sixdof_obj_fnpf::momentum_box(lexer *p, int cells, int *box) const
{
    // the rectangle of momentum_zone with its strip: momentum_weight is 0 outside
    if(mz_h<=0.0)
    return false;
    
    const double cx = mz_c*mz_x0 - mz_s*mz_y0, cy = mz_s*mz_x0 + mz_c*mz_y0;
    const double a = mz_a + mz_width*mz_h, b = mz_b + mz_width*mz_h;
    const double lx = p->j_dir==1 ? fabs(mz_c)*a + fabs(mz_s)*b : a, ly = fabs(mz_s)*a + fabs(mz_c)*b;
    
    columns_box(p,cx-lx,cx+lx,cy-ly,cy+ly,box);
    
    box[0] = MAX(box[0]-cells,0); box[1] = MIN(box[1]+cells,p->knox-1);
    box[2] = MAX(box[2]-cells,0); box[3] = MIN(box[3]+cells,p->knoy-1);
    
    return box[1]>=box[0] && box[3]>=box[2];
}

double sixdof_obj_fnpf::momentum_weight(const double *z, double x, double y, bool plane) const
{
    if(mz_h<=0.0)
    return 0.0;
    
    if(plane)
    y = z[1];
    
    const double a = MAX(fabs( z[2]*x + z[3]*y - z[0]) - z[4],0.0);
    const double b = MAX(fabs(-z[3]*x + z[2]*y - z[1]) - z[5],0.0);
    const double d = sqrt(a*a + b*b)/(mz_width*mz_h);
    
    return d<1.0 ? 0.5*(1.0 + cos(PI*d)) : 0.0;
}

void sixdof_obj_fnpf::momentum_sum(lexer *p, fdm_fnpf *c, const std::function<bool(double,double)> *own, fnpf_force_sum &S)
{
    if(mz_h<=0.0 || !S.own)
    return;
    
    int i=0, j=0, k=0;     // not those of increment: several bodies at the same time (hull_threads)
    const double rho = p->W1, id = double(n6DOF+1);
    const bool d3 = (p->j_dir==1);
    const int sI = p->jmax*p->kmaxF, sJ = p->kmaxF;
    
    const double cx = mz_c*mz_x0 - mz_s*mz_y0, cy = mz_s*mz_x0 + mz_c*mz_y0;
    const double r1 = sqrt(mz_a*mz_a + (d3 ? mz_b*mz_b : 0.0)) + (mz_width+1.0)*mz_h + p->DXM, r2 = r1*r1;
    
    auto w2 = [&](double x, double y) {return momentum_weight(x,y,!d3);};
    
    // w at the centre and the faces of a column
    int box[4];
    if(!momentum_box(p,1,box))
    return;
    
    for(i=box[0]; i<=box[1]; ++i)
    for(j=box[2]; j<=box[3]; ++j)
    PSLICECHECK4
    {
        const double x = p->XP[IP], y = p->YP[JP];
        
        // outside the circle around the strip
        const double ax = x-cx, ay = d3 ? y-cy : 0.0;
        if(ax*ax + ay*ay > r2)
        continue;
        
        const double w = w2(x,y);
        const double wx = w2(p->XN[IP1],y) - w2(p->XN[IP],y);
        const double wy = d3 ? w2(x,p->YN[JP1]) - w2(x,p->YN[JP]) : 0.0;
        
        if(w<=0.0 && wx==0.0 && wy==0.0)
        continue;
        
        // several grids: the finest one that holds the column
        if(own!=nullptr && !(*own)(x,p->YP[JP]))
        continue;
        
        k=0;
        const int q0 = FIJK, qt = q0+p->knoz;
        
        if(p->flag7[q0]<=0 || p->wet[IJ]==0)
        continue;
        
        const double dx = p->DXN[IP], dy = p->DYN[JP], dA = dx*dy;
        const double gx = wx/dx, gy = wy/dy;
        const double *const F = c->FBF;
        
        // a column with another body
        bool other=false;
        for(int q=q0; q<=qt && !other; ++q)
        other = F[q]!=0.0 && fabs(fabs(F[q])-id)>0.5;
        
        if(other)
        continue;
        
        S.area += w*dA;
        
        const double rx = x-c_(0), ry = d3 ? y-c_(1) : 0.0;
        double G[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
        
        auto add = [&](double tx, double ty, double tz, double rz, double f)
        {
            G[0] += f*tx;
            G[1] += f*ty;
            G[2] += f*tz;
            G[3] += f*(ry*tz - rz*ty);
            G[4] += f*(rz*tx - rx*tz);
            G[5] += f*(rx*ty - ry*tx);
        };
        
        // T.n for a normal n (not of unit length)
        auto stress = [&](int q, double nx, double ny, double nz, double rz, double f)
        {
            const double u=c->U[q], v=c->V[q], ww=c->W[q];
            const double e = 0.5*(u*u + v*v + ww*ww), un = u*nx + v*ny + ww*nz;
            add(e*nx - u*un, e*ny - v*un, e*nz - ww*un, rz, f);
        };
        
        // the free surface: the open part of the column
        if(w>0.0)
        {
            const double open = F[qt-1]>0.5 ? 0.0 : (F[qt-1]!=0.0 ? 1.0-c->FBz[qt-1] : 1.0);
            const double ex = (c->eta(i+1,j)-c->eta(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);
            const double ey = d3 ? (c->eta(i,j+1)-c->eta(i,j-1))/(p->DYP[JP]+p->DYP[JM1]) : 0.0;
            
            // next to the hull the component across it holds the velocity of the hull (hull_velocities), which the
            // water has at the waterline only: that of the next column
            auto side = [&](const double *U, int s) -> double
            {
                const bool a = F[qt-s]>0.5, b = F[qt+s]>0.5;
                return a==b || F[qt]>0.5 ? U[qt] : (a ? U[qt+s] : U[qt-s]);
            };
            
            if(open>0.0)
            {
            const double u = side(c->U,sI), v = d3 ? side(c->V,sJ) : 0.0, ww = c->W[qt];
            const double e = 0.5*(u*u + v*v + ww*ww), un = ww - u*ex - v*ey;
            add(-e*ex - u*un, -e*ey - v*un, e - ww*un, p->ZSN[qt]-c_(2), w*open*dA);
            }
            
            // the bed
            const double bx = (c->bed(i+1,j)-c->bed(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);
            const double by = d3 ? (c->bed(i,j+1)-c->bed(i,j-1))/(p->DYP[JP]+p->DYP[JM1]) : 0.0;
            
            if(F[q0]<0.5)
            {
            stress(q0,bx,by,-1.0,p->ZSN[q0]-c_(2),w*dA);
            
            const double u=c->U[q0], v=c->V[q0], ww=c->W[q0], e=0.5*(u*u+v*v+ww*ww), un=u*bx+v*by-ww;
            S.Rw[0] += rho*(e*bx-u*un)*w*dA;
            S.Rw[1] += rho*(e*by-v*un)*w*dA;
            }
        }
        
        // the whole horizontal load from the water around the body (momentum_rate)
        if(mr_first)
        {
            const double u=c->U[qt], v=c->V[qt], fi=c->Fi[qt], e=c->eta(i,j);
            const double ex = (c->eta(i+1,j)-c->eta(i-1,j))/(p->DXP[IP]+p->DXP[IM1]);
            const double ey = d3 ? (c->eta(i,j+1)-c->eta(i,j-1))/(p->DYP[JP]+p->DYP[JM1]) : 0.0;
            const double open = F[qt-1]>0.5 ? 0.0 : (F[qt-1]!=0.0 ? 1.0-c->FBz[qt-1] : 1.0);
            const double wt = mr_b>0.0 && p->simtime>mr_t ? (w - momentum_weight(mr_z,x,y,!d3))/(p->simtime-mr_t) : 0.0;
            const double q = rho*fi*(c->W[qt]-u*ex-v*ey)*dA, s = 0.5*rho*fabs(p->W22)*e*e*dA, m = rho*fi*dA;
            
            S.Rw[0] += q*gx - s*gx - m*wt*ex;
            S.Rw[1] += q*gy - s*gy - m*wt*ey;
            S.Mw[0] -= m*w*open*ex;
            S.Mw[1] -= m*w*open*ey;
        }
        
        // the water in the strip
        if(gx!=0.0 || gy!=0.0)
        for(int kk=0; kk<=p->knoz; ++kk)
        {
            const int q = q0+kk;
            const double dz = 0.5*(p->ZSN[MIN(q+1,qt)] - p->ZSN[MAX(q-1,q0)]);
            
            if(F[q]<0.5)
            {
            stress(q,gx,gy,0.0,p->ZSN[q]-c_(2),-dz*dA);
            
            if(mr_first)
            {
                const double u=c->U[q], v=c->V[q], ww=c->W[q], e=0.5*(u*u+v*v+ww*ww), un=u*gx+v*gy;
                S.Rw[0] += rho*(u*un-e*gx)*dz*dA;
                S.Rw[1] += rho*(v*un-e*gy)*dz*dA;
            }
            }
        }
        
        for(int m=0; m<6; ++m)
        S.Fm[m] += rho*G[m];
    }
}

bool sixdof_obj_fnpf::momentum_line_on(lexer *p) const
{
    return chi_on && mz_h>0.0 && p->geo_curv==0;
}

void sixdof_obj_fnpf::momentum_line(lexer *p, fdm_fnpf *c, const Eigen::Vector3d &x0, const Eigen::Vector3d &x1, const Eigen::Vector3d &nh,
                                    double sgn, fnpf_force_sum &S)
{
    // sgn rho int phi (xi x V).dl along the edge x0 - x1 of the wetted hull (two points of Gauss)
    const Eigen::Vector3d dl = x1-x0, ub(u_fb(0),u_fb(1),u_fb(2)), wb(u_fb(3),u_fb(4),u_fb(5));
    hull_point H;
    
    for(int q=0; q<2; ++q)
    {
        const Eigen::Vector3d x = x0 + (q==0 ? 0.21132486540518712 : 0.78867513459481288)*dl, r = x-c_;
        const Eigen::Vector3d V = ub + wb.cross(r);
        
        hull_point_set(p,c,x,nh,H);
        const double fi = H.value(c->Fi,V);
        
        // (e_m x V).dl = e_m.(V x dl), ((e_m x r) x V).dl = e_m.(r x (V x dl))
        const Eigen::Vector3d a = 0.5*sgn*p->W1*V.cross(dl), b = r.cross(a);
        
        for(int m=0; m<3; ++m)
        {
        S.Fm[m]   += fi*a(m);
        S.Fm[3+m] += fi*b(m);
        S.F1[m]   += a(m);
        S.F1[3+m] += b(m);
        }
    }
}

void sixdof_obj_fnpf::momentum_hold(const Eigen::Matrix<double,6,1> &Fa)
{
    for(int m=0; m<6; ++m)
    mr_Fc[m] += Fa(m);
    
    for(int m=0; m<2; ++m)
    mr_F[m] += Fa(m);
}

void sixdof_obj_fnpf::momentum_rate(lexer *p, ghostcell *pgc, fnpf_force_sum &S, double beta)
{
    // The derivative of phi at a point of the hull, chi = phi_t + V.grad(phi), is the change of phi there over the step.
    // The chi of the psi solve is not in the mean: the columns that the waterline uncovers start from continued values,
    // which the tendencies of the free surface do not hold. The mean of the difference in the loads
    //     int chi n dS + (loads from the accelerations) - int (d phi/dt) n dS
    // is taken off, a running mean of two stages; it is 0 for the exact chi at any time, so the time constant only has to
    // be long enough for the noise of single columns: the period of a wave of the length 2 pi L, L the size of the body.
    //
    // Horizontal loads: with forward speed and large motions the load on the hull stays a small difference of large parts
    // at the waterline, and errors there do not average out. The same load follows from the water within the weight w:
    //     F = R - dM/dt,  M = rho int w grad(phi) dV
    // where the volume integrals are taken to the hull and the free surface as far as possible: M = - int_hull phi n dS -
    // int_fsf w phi grad(zeta) dA, and R holds the flux of momentum and the pressure in the strip, where w falls to 0,
    // with the motion of the strip only at the free surface. Its mean is that of the waves the body leaves, without
    // the waterline. The mean of the whole load less F is taken off then.
    if(!mr_first)
    return;
    
    pgc->globalsum(S.Fc,6);
    pgc->globalsum(S.Q,6);
    pgc->globalsum_n(S.tri.data(),S.tri.size());
    pgc->globalsum(S.Rw,2);
    pgc->globalsum(S.Mw,2);
    
    const double bw = momentum_line_on(p) ? beta : 0.0;
    
    const double dt = p->simtime-mr_t;
    
    if(mr_phi.size()==S.tri.size() && dt>0.0)
    {
        const double tau = 2.0*PI*sqrt(2.0*(p->j_dir==1 ? MAX(mz_a,mz_b) : mz_a)/MAX(fabs(p->W22),1.0e-10));
        
        // The mean has to hold from the first waves on and not only after several tau: it leaves out the start (tau/4: a
        // launch, waves on a hull at rest), its time constant grows with half the time since then, up to tau/2, and it
        // comes in over 3/4 tau
        mr_age += dt;
        const double g = mr_age - 0.25*tau;
        const double tc = MIN(0.5*tau,MAX(0.5*g,0.1*tau));
        const double a = g>0.0 ? dt/(tc+dt) : 0.0;
        const double s = MAX(0.0,MIN(1.0,g/(0.75*tau)));
        mr_w = s*s*(3.0-2.0*s);
        
        for(int m=0; m<6; ++m)
        {
        double d = mr_Fc[m] - S.Q[m]/dt;
        
        if(m<2)
        {
        const double b = MIN(bw,mr_b);
        d = b*(mr_F[m] - mr_Rw[m] + (S.Mw[m]-mr_Mw[m])/dt) + (1.0-b)*d;
        }
        
        mr_E1[m] += a*(d - mr_E1[m]);
        mr_E2[m] += a*(mr_E1[m] - mr_E2[m]);
        }
        
        if(p->j_dir==0)
        for(int m=1; m<6; m+=2)
        mr_E1[m] = mr_E2[m] = 0.0;
    }
    
    mr_t = p->simtime;
    mr_b = bw;
    
    for(int m=0; m<2; ++m)
    {
    mr_F[m]  = S.F[m] + beta*(S.Fm[m]-S.Fs[m]);
    mr_Rw[m] = S.Rw[m];
    mr_Mw[m] = S.Mw[m];
    }
    
    const double z[6] = {mz_x0,mz_y0,mz_c,mz_s,mz_a,mz_b};
    for(int m=0; m<6; ++m)
    mr_z[m] = z[m];
    
    mr_phi.swap(S.tri);
    
    for(int m=0; m<6; ++m)
    mr_Fc[m] = S.Fc[m];
}

double sixdof_obj_fnpf::momentum_blend(lexer *p, const fnpf_force_sum &S) const
{
    // The columns that momentum_sum did not visit (another body, land, the end of the grid) are missed in the area:
    // the pressure on the hull from there on
    if(mz_h<=0.0)
    return 0.0;
    
    const double L = mz_width*mz_h;
    double full, strip;
    
    if(p->j_dir==1)
    {
    strip = 2.0*L*(mz_a+mz_b) + PI*L*L*(1.0-4.0/(PI*PI))*0.5;
    full = 4.0*mz_a*mz_b + strip;
    }
    else
    {
    strip = L*p->DYN[marge];
    full = 2.0*mz_a*p->DYN[marge] + strip;
    }
    
    const double miss = (full-S.area)/strip;
    
    return 1.0 - MAX(0.0,MIN(1.0,(miss-0.02)/0.2));
}
