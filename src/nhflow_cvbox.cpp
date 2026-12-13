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
Author: Ahmet Soydan
--------------------------------------------------------------------*/

#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice.h"
#include"increment.h"
#include"nhflow_srchull.h"
#include<cmath>
#include<cstdlib>
#include<fstream>
#include<iomanip>
#include<iostream>
#include<string>
#include<vector>

// NHF_CV=x0,x1,y0,y1:x0,x1:...  momentum budget in x of boxes of water, for the force on a body inside a box from the
// flow around it instead of from the pressure at the body (up to 8 boxes, separated by : or ; a box given by x0,x1
// alone runs from wall to wall and has no side faces).
//
// A box is the set of cell columns with the centre in x0 <= x < x1 and y0 <= y < y1, from the bed to the free surface.
// Once per time step, with the fields at the end of the step (values on a face: mean of the two cells):
//
//   H    hydrostatic thrust  1/2 rho g h^2 dy              front face minus back face           [N]
//   P    non-hydrostatic pressure  p dz dy                 front minus back                     [N]
//   K    momentum flux  rho u u dz dy                      front minus back                     [N]
//   S    momentum flux  rho u v dz dx                      out through the two side faces       [N]
//   Qx   volume flux  u dz dy                              in through the front minus out through the back   [m3/s]
//   Qs   volume flux  v dz dx                              out through the side faces           [m3/s]
//   M    momentum  rho u dV  of all cells of the box       (the forced cells of a hull included) [kg m/s]
//   V    volume of water of the box  h dx dy                                                    [m3]
//
// Force in x on everything in the box that is not water (flat bed, no friction on bed and walls):
//
//   F_x = H + P + K - S - dM/dt
//
// In a periodic state the mean of dM/dt over whole periods is zero whatever the forced cells hold, so the mean force
// needs the four flux terms only; Cases/KCS/cvmom.py evaluates the file. The diagnostic changes nothing in the run.
// Output: REEF3D_NHFLOW_6DOF/REEF3D_cvbox.dat (./REEF3D_cvbox.dat without that folder), one line per time step.
//
// The pressure is no state of the flow but the multiplier of each Runge-Kutta stage, and the one left at the end of the
// step is that of the last stage only. Its mean differs from the mean of the pressure that acted over the step (empty
// wave tank, 7 Dec 2026: mean of the stored pressure at fixed sigma off by about +0.84 rho <eta_t^2> (sigma - exp(kz))
// with SSP-RK2 and -1.2 times that with SSP-RK3, whatever the grid, the flux and the time step). nhflow_cvbox_stage,
// called after the pressure solve of every stage, takes P of that stage with the depth of that stage; the file holds
// these values behind the last box (three per box, 0 for a stage the scheme does not have). The pressure of the step is
// their mean with the weights of the stages in the step: 1/2, 1/2 (SSP-RK2), 1/6, 1/6, 2/3 (SSP-RK3).
//
// NHF_CV_M=xc,zc (11 Dec 2026): also the budgets of vertical momentum and of angular momentum about the y axis through
// (xc, zc) (tank axes, x downstream, z up; M_y = int (z-zc) f_x - (x-xc) f_z), eight more values per box at the end of the
// line, with p = rho g (eta - z) + p_nh the full pressure, r = (x-xc, z-zc), outward normal n:
//
//   Zb   int p dA over the bed                                       [N]
//   Zk   rho w (u.n) dA out through front, back and side faces        [N]
//   Wz   rho w dV                                                     [kg m/s]
//   Lp   -int (z-zc) p n_x dA over front and back face                [N m]
//   Lb   -int (x-xc) p dA over the bed                                [N m]
//   Lg   int rho g (x-xc) dV                                          [N m]
//   Lk   rho ((z-zc) u - (x-xc) w) (u.n) dA out through the faces     [N m]
//   Lm   rho ((z-zc) u - (x-xc) w) dV                                 [kg m2/s]
//   Qv   int q dV, the volume source of the hull model (nhflow_srchull::q, last stage)   [m3/s]
//   Qm   int (x-xc) q dV                                              [m4/s]
//   Sx, Sz, SL  momentum and angular momentum the source water brings, rho q u_q dV as nhflow_HLL adds it   [N, N, N m]
//
// and on everything in the box that is not water (zero pressure at the free surface, flat bed):
//
//   F_z = Zb - rho g V - Zk - dWz/dt + Sz          M_y = Lp + Lb + Lg - Lk - dLm/dt + SL
//
// The hull model makes the change of its displacement with water from its sources instead of pushing water aside; the weight
// of that water, rho g int Qv dt (moment -rho g int Qm dt), is buoyancy of a real hull and belongs to the hull load. The
// buoyancy at rest is not in the box (the hull cells are water there).
//
// Terms in phase with the position or the acceleration of a body (its own water, weight, buoyancy) drop out of the
// damping, which needs only the part in phase with the velocity. The pressure is that of the last stage (a phase error
// of about omega dt, below 1 % here). Without NHF_CV_M the file is as before.
namespace
{
int nb = -1;
bool mom = false;
double xcen = 0.0, zcen = 0.0;

// box 1 for the loads of the 6DOF (NHF_LOAD_BOX): the values of the last sample and the result
struct boxload
{
    int n = 0;
    bool ok = false;
    double t = 0.0, mx = 0.0, wz = 0.0, lm = 0.0, qv = 0.0, qm = 0.0, vq = 0.0, mq = 0.0;
    double fx = 0.0, fz = 0.0, my = 0.0, fz0 = 0.0, my0 = 0.0;
};
boxload lb;
std::vector<double> box;   // x0, x1, y0, y1 of every box
std::vector<int> wide;     // 1: wall to wall, no side faces
std::ofstream out;
std::vector<double> stg;   // P of every box after the pressure solve of the stages of the running step
int ns = 0;
const int nsmax = 3;

inline bool inx(int b, double x) { return x>=box[4*b] && x<box[4*b+1]; }
inline bool iny(int b, double y) { return wide[b]==1 || (y>=box[4*b+2] && y<box[4*b+3]); }

void init(lexer *p, ghostcell *pgc)
{
    const int marge = increment::marge;

    if(nb<0)
    {
        nb = 0;

        const char *env = getenv("NHF_CV");

        if(env!=nullptr)
        {
            const std::string s(env);
            size_t a = 0;

            while(a<s.size() && nb<8)
            {
                size_t b = s.find_first_of(";:",a);
                if(b==std::string::npos)
                b = s.size();

                const std::string t = s.substr(a,b-a);
                double v[4] = {0.0,0.0,0.0,0.0};
                int n = 0;
                size_t c = 0;

                while(c<t.size() && n<4)
                {
                    size_t e = t.find(',',c);
                    if(e==std::string::npos)
                    e = t.size();

                    v[n++] = atof(t.substr(c,e-c).c_str());
                    c = e+1;
                }

                if((n==2 || n==4) && v[1]>v[0])
                {
                    for(int q=0;q<4;++q)
                    box.push_back(v[q]);

                    wide.push_back((n==2 || p->j_dir==0) ? 1 : 0);
                    ++nb;
                }

                a = b+1;
            }
        }

        const char *envm = getenv("NHF_CV_M");

        if(nb>0 && envm!=nullptr)
        {
            const std::string s(envm);
            const size_t c = s.find(',');
            xcen = atof(s.substr(0,c).c_str());
            zcen = c==std::string::npos ? 0.0 : atof(s.substr(c+1).c_str());
            mom = true;
        }

        if(nb>0)
        {
            // the faces of the boxes as the grid has them: (-x front, x back, -y side, y side), largest over all ranks
            std::vector<double> ext(4*nb,-1.0e20);

            for(int i=0;i<p->knox;++i)
            for(int j=0;j<p->knoy;++j)
            for(int b=0;b<nb;++b)
            if(inx(b,p->XP[i+marge]) && iny(b,p->YP[j+marge]))
            {
                ext[4*b]   = std::max(ext[4*b],-p->XN[i+marge]);
                ext[4*b+1] = std::max(ext[4*b+1],p->XN[i+1+marge]);
                ext[4*b+2] = std::max(ext[4*b+2],-p->YN[j+marge]);
                ext[4*b+3] = std::max(ext[4*b+3],p->YN[j+1+marge]);
            }

            pgc->globalmax(ext.data(),4*nb);

            if(p->mpirank==0)
            {
                out.open("./REEF3D_NHFLOW_6DOF/REEF3D_cvbox.dat");

                if(!out.is_open())
                out.open("./REEF3D_cvbox.dat");

                out<<std::setprecision(13);
                out<<"# NHF_CV: momentum budget in x of "<<nb<<" boxes of water, bed to free surface; rho "<<p->W1<<" g "<<fabs(p->W22)<<std::endl;

                for(int b=0;b<nb;++b)
                {
                    out<<"# box "<<b+1<<": x "<<-ext[4*b]<<" "<<ext[4*b+1]<<" y "<<-ext[4*b+2]<<" "<<ext[4*b+3]<<(wide[b]==1 ? " wall to wall" : " side faces")<<std::endl;
                    std::cout<<"NHF_CV: box "<<b+1<<" x "<<-ext[4*b]<<" .. "<<ext[4*b+1]<<" m, y "<<-ext[4*b+2]<<" .. "<<ext[4*b+3]<<" m"<<(wide[b]==1 ? " (wall to wall)" : "")<<", momentum budget in x every time step"<<std::endl;
                }

                out<<"# time, then for every box: H P K S Qx Qs M V"<<std::endl;
                out<<"# stages: behind the last box, for every box: P after the pressure solve of stage 1, 2, 3 of the step"<<std::endl;

                if(mom)
                out<<"# NHF_CV_M: behind the stages, for every box: Zb Zk Wz Lp Lb Lg Lk Lm Qv Qm Sx Sz SL, moments about x "<<xcen<<" z "<<zcen<<std::endl;
            }

            stg.assign(nsmax*nb,0.0);
        }
    }
}
}

// P of the boxes with the pressure and the depth of a stage; called by the pressure classes after their solve
void nhflow_cvbox_stage(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
    init(p,pgc);

    if(nb==0 || ns>=nsmax)
    return;

    const int marge = increment::marge;
    auto f3 = [&](int ii, int jj, int kk) { return (ii-p->imin)*p->jmax*p->kmaxF + (jj-p->jmin)*p->kmaxF + kk-p->kmin; };

    double *a = &stg[nb*ns];

    for(int b=0;b<nb;++b)
    a[b] = 0.0;

    for(int i=0;i<p->knox;++i)
    for(int j=0;j<p->knoy;++j)
    {
        if(p->flagslice4[(i-p->imin)*p->jmax + (j-p->jmin)]<=0)
        continue;

        const double xc = p->XP[i+marge];
        const double yc = p->YP[j+marge];
        const double dy = p->DYN[j+marge];

        for(int b=0;b<nb;++b)
        {
            if(!inx(b,xc) || !iny(b,yc))
            continue;

            for(int s=-1;s<=1;s+=2)
            {
                if(inx(b,p->XP[i+s+marge]))
                continue;

                const double hf = 0.5*(WL(i,j) + WL(i+s,j));

                for(int k=0;k<p->knoz;++k)
                a[b] -= double(s)*0.25*(d->P[f3(i,j,k)] + d->P[f3(i,j,k+1)] + d->P[f3(i+s,j,k)] + d->P[f3(i+s,j,k+1)])*p->DZN[k+marge]*hf*dy;
            }
        }
    }

    pgc->globalsum(a,nb);
    ++ns;
}

void nhflow_cvbox_sample(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    init(p,pgc);

    if(nb==0)
    return;

    const int marge = increment::marge;
    const int nc = 8;

    const double rho = p->W1;
    const double g = fabs(p->W22);

    auto i3 = [&](int ii, int jj, int kk) { return (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin; };
    auto f3 = [&](int ii, int jj, int kk) { return (ii-p->imin)*p->jmax*p->kmaxF + (jj-p->jmin)*p->kmaxF + kk-p->kmin; };

    std::vector<double> acc(nc*nb,0.0);
    const int nm = 13;
    std::vector<double> acm(mom ? nm*nb : 0,0.0);

    for(int i=0;i<p->knox;++i)
    for(int j=0;j<p->knoy;++j)
    {
        if(p->flagslice4[(i-p->imin)*p->jmax + (j-p->jmin)]<=0)
        continue;

        const double xc = p->XP[i+marge];
        const double yc = p->YP[j+marge];
        const double dx = p->DXN[i+marge];
        const double dy = p->DYN[j+marge];
        const double h = d->WL(i,j);

        for(int b=0;b<nb;++b)
        {
            if(!inx(b,xc) || !iny(b,yc))
            continue;

            if(mom)
            {
                double *m = &acm[nm*b];
                const double xr = xc - xcen;
                const double zb = d->bed(i,j);
                const double pb = rho*g*h + d->P[f3(i,j,0)];

                m[0] += pb*dx*dy;
                m[4] -= xr*pb*dx*dy;
                m[5] += rho*g*xr*h*dx*dy;

                for(int k=0;k<p->knoz;++k)
                {
                    const double dv = p->DZN[k+marge]*h*dx*dy;
                    const double zr = zb + p->ZP[k+marge]*h - zcen;
                    m[2] += rho*d->W[i3(i,j,k)]*dv;
                    m[7] += rho*(zr*d->U[i3(i,j,k)] - xr*d->W[i3(i,j,k)])*dv;

                    // volume source of the hull model and the momentum its water brings (as nhflow_HLL: q WL u)
                    const double qs = nhflow_srchull::at(i3(i,j,k));
                    if(qs!=0.0)
                    {
                        const double th = nhflow_srchull::qv();
                        const double ui = (1.0-th)*d->U[i3(i,j,k)] + th*(1.0+nhflow_srchull::k1())*nhflow_srchull::stream();
                        const double wi = (1.0-th)*d->W[i3(i,j,k)];
                        m[8]  += qs*dv;
                        m[9]  += xr*qs*dv;
                        m[10] += rho*qs*ui*dv;
                        m[11] += rho*qs*wi*dv;
                        m[12] += rho*qs*(zr*ui - xr*wi)*dv;
                    }
                }

                // front and back face: pressure moment and fluxes, outward normal n_x = s
                for(int s=-1;s<=1;s+=2)
                {
                    if(inx(b,p->XP[i+s+marge]))
                    continue;

                    const double hf = 0.5*(h + d->WL(i+s,j));
                    const double bf = 0.5*(zb + d->bed(i+s,j));
                    const double xrf = (s<0 ? p->XN[i+marge] : p->XN[i+1+marge]) - xcen;

                    for(int k=0;k<p->knoz;++k)
                    {
                        const double dz = p->DZN[k+marge]*hf;
                        const double zr = bf + p->ZP[k+marge]*hf - zcen;
                        const double uf = 0.5*(d->U[i3(i,j,k)] + d->U[i3(i+s,j,k)]);
                        const double wf = 0.5*(d->W[i3(i,j,k)] + d->W[i3(i+s,j,k)]);
                        const double pf = rho*g*(1.0 - p->ZP[k+marge])*hf
                                        + 0.25*(d->P[f3(i,j,k)] + d->P[f3(i,j,k+1)] + d->P[f3(i+s,j,k)] + d->P[f3(i+s,j,k+1)]);
                        const double qn = double(s)*uf*dz*dy;

                        m[3] -= double(s)*zr*pf*dz*dy;
                        m[1] += rho*wf*qn;
                        m[6] += rho*(zr*uf - xrf*wf)*qn;
                    }
                }

                // side faces, outward normal n_y = s
                if(wide[b]==0)
                for(int s=-1;s<=1;s+=2)
                {
                    if(iny(b,p->YP[j+s+marge]))
                    continue;

                    const double hf = 0.5*(h + d->WL(i,j+s));
                    const double bf = 0.5*(zb + d->bed(i,j+s));

                    for(int k=0;k<p->knoz;++k)
                    {
                        const double dz = p->DZN[k+marge]*hf;
                        const double zr = bf + p->ZP[k+marge]*hf - zcen;
                        const double uf = 0.5*(d->U[i3(i,j,k)] + d->U[i3(i,j+s,k)]);
                        const double vf = 0.5*(d->V[i3(i,j,k)] + d->V[i3(i,j+s,k)]);
                        const double wf = 0.5*(d->W[i3(i,j,k)] + d->W[i3(i,j+s,k)]);
                        const double qn = double(s)*vf*dz*dx;

                        m[1] += rho*wf*qn;
                        m[6] += rho*(zr*uf - xr*wf)*qn;
                    }
                }
            }

            double *a = &acc[nc*b];

            a[7] += h*dx*dy;

            for(int k=0;k<p->knoz;++k)
            a[6] += rho*d->U[i3(i,j,k)]*p->DZN[k+marge]*h*dx*dy;

            // front (s = -1) and back (s = +1) face
            for(int s=-1;s<=1;s+=2)
            {
                if(inx(b,p->XP[i+s+marge]))
                continue;

                const double hf = 0.5*(h + d->WL(i+s,j));
                const double sg = -double(s);

                a[0] += sg*0.5*rho*g*hf*hf*dy;

                for(int k=0;k<p->knoz;++k)
                {
                    const double dz = p->DZN[k+marge]*hf;
                    const double uf = 0.5*(d->U[i3(i,j,k)] + d->U[i3(i+s,j,k)]);
                    const double pf = 0.25*(d->P[f3(i,j,k)] + d->P[f3(i,j,k+1)] + d->P[f3(i+s,j,k)] + d->P[f3(i+s,j,k+1)]);

                    a[1] += sg*pf*dz*dy;
                    a[2] += sg*rho*uf*uf*dz*dy;
                    a[4] += sg*uf*dz*dy;
                }
            }

            // side faces, outward
            if(wide[b]==0)
            for(int s=-1;s<=1;s+=2)
            {
                if(iny(b,p->YP[j+s+marge]))
                continue;

                const double hf = 0.5*(h + d->WL(i,j+s));

                for(int k=0;k<p->knoz;++k)
                {
                    const double dz = p->DZN[k+marge]*hf;
                    const double uf = 0.5*(d->U[i3(i,j,k)] + d->U[i3(i,j+s,k)]);
                    const double vf = 0.5*(d->V[i3(i,j,k)] + d->V[i3(i,j+s,k)]);

                    a[3] += double(s)*rho*uf*vf*dz*dx;
                    a[5] += double(s)*vf*dz*dx;
                }
            }
        }
    }

    pgc->globalsum(acc.data(),nc*nb);

    if(mom)
    pgc->globalsum(acm.data(),nm*nb);

    if(p->mpirank==0 && out.is_open())
    {
        out<<p->simtime;

        for(int q=0;q<nc*nb;++q)
        out<<" "<<acc[q];

        for(int b=0;b<nb;++b)
        for(int s=0;s<nsmax;++s)
        out<<" "<<(s<ns ? stg[nb*s+b] : 0.0);

        for(size_t q=0;q<acm.size();++q)
        out<<" "<<acm[q];

        out<<"\n";

        if(p->count%50==0)
        out.flush();
    }

    // loads of box 1 for the 6DOF (NHF_LOAD_BOX, nhflow_cvbox_load): the budgets with backward differences in time and the
    // source volume integrated over the steps; the same on all ranks (global sums)
    if(mom)
    {
        const double *a = &acc[0];
        const double *m = &acm[0];
        const double t = p->simtime;

        if(lb.n>0 && t>lb.t)
        {
            const double dt = t - lb.t;
            lb.vq += 0.5*(m[8] + lb.qv)*dt;
            lb.mq += 0.5*(m[9] + lb.qm)*dt;
            lb.fx = a[0] + a[1] + a[2] - a[3] - (a[6] - lb.mx)/dt + m[10];
            lb.fz = m[0] - rho*g*a[7] - m[1] - (m[2] - lb.wz)/dt + m[11] + rho*g*lb.vq;
            lb.my = m[3] + m[4] + m[5] - m[6] - (m[7] - lb.lm)/dt + m[12] - rho*g*lb.mq;
            lb.fz0 = lb.fz - rho*g*lb.vq;
            lb.my0 = lb.my + rho*g*lb.mq;
            lb.ok = true;
        }

        lb.t = t;
        lb.mx = a[6];
        lb.wz = m[2];
        lb.lm = m[7];
        lb.qv = m[8];
        lb.qm = m[9];
        ++lb.n;
    }

    ns = 0;
}

// box 1 of NHF_CV with NHF_CV_M: force in x and z and moment about y through (x0, z0) on what is not water, after the last
// time step (false before two steps have been sampled or without NHF_CV_M)
bool nhflow_cvbox_load(double &fx, double &fz, double &my, double &x0, double &z0)
{
    if(!lb.ok)
    return false;

    fx = lb.fx;
    fz = lb.fz;
    my = lb.my;
    x0 = xcen;
    z0 = zcen;
    return true;
}

// the same F_z and M_y without the integrated source terms rho g int Qv dt, rho g int Qm dt (NHF_LOAD_BOX=2)
void nhflow_cvbox_load_noq(double &fz, double &my)
{
    fz = lb.fz0;
    my = lb.my0;
}
