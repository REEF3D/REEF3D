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

#include"fnpf_ice.h"
#include"lexer.h"
#include"ice_contact.h"
#include<iomanip>

namespace
{
    // 3x3 solve by Cramer's rule, A x = b
    void solve3(const double (*A)[3], const double *b, double *x)
    {
        const double det = A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])
                         - A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
                         + A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);

        if(fabs(det)<1.0e-300)
        {
        x[0]=x[1]=x[2]=0.0;
        return;
        }

        for(int c=0; c<3; ++c)
        {
            double M[3][3];
            for(int r=0;r<3;++r)
            for(int s=0;s<3;++s)
            M[r][s] = (s==c) ? b[r] : A[r][s];

            x[c] = ( M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
                   - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
                   + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]) )/det;
        }
    }
}

void fnpf_ice::derivative(const fnpf_ice_floe &fl, double *D) const
{
    // dx/dt = v,  dq/dt = 0.5*(0,w)*q,  m dv/dt = F - m g e_z,  I dw/dt = M - w x I w   (world frame)
    const double *q = fl.q;
    const double *w = fl.w;

    for(int a=0;a<3;++a)
    D[a] = fl.v[a];

    D[3] = 0.5*(-w[0]*q[1] - w[1]*q[2] - w[2]*q[3]);
    D[4] = 0.5*( w[0]*q[0] + w[1]*q[3] - w[2]*q[2]);
    D[5] = 0.5*(-w[0]*q[3] + w[1]*q[0] + w[2]*q[1]);
    D[6] = 0.5*( w[0]*q[2] - w[1]*q[1] + w[2]*q[0]);

    // the overwash water moves with the floe: its mass is added to the translational inertia, its
    // weight (in the lid pressure) is balanced by the same gravity (A 414)
    const double me = fl.mass + (owflag ? rhow*fl.hoe*fl.area : 0.0);
    D[7] = fl.F[0]/me;
    D[8] = fl.F[1]/me;
    D[9] = fl.F[2]/me - g;

    double I[3][3];
    for(int a=0;a<3;++a)
    for(int b=0;b<3;++b)
    {
    I[a][b]=0.0;
    for(int k1=0;k1<3;++k1)
    for(int k2=0;k2<3;++k2)
    I[a][b] += fl.R[a][k1]*fl.Ib[k1][k2]*fl.R[b][k2];
    }

    double Iw[3], rhs[3];
    for(int a=0;a<3;++a)
    Iw[a] = I[a][0]*w[0] + I[a][1]*w[1] + I[a][2]*w[2];

    rhs[0] = fl.M[0] - (w[1]*Iw[2] - w[2]*Iw[1]);
    rhs[1] = fl.M[1] - (w[2]*Iw[0] - w[0]*Iw[2]);
    rhs[2] = fl.M[2] - (w[0]*Iw[1] - w[1]*Iw[0]);

    solve3(I,rhs,&D[10]);

    if(fl.upright)
    D[10] = D[11] = 0.0;

    // 2D flume: surge, heave, pitch only
    if(is2D)
    {
    D[8]  = 0.0;
    D[10] = 0.0;
    D[12] = 0.0;
    }

    // planar floes: surge, sway and yaw; the level and the tilt follow the surface (ride)
    if(planar==1)
    {
    double Izz=0.0;
    for(int k1=0;k1<3;++k1)
    for(int k2=0;k2<3;++k2)
    Izz += fl.R[2][k1]*fl.Ib[k1][k2]*fl.R[2][k2];

    D[2]  = 0.0;
    D[9]  = 0.0;
    D[10] = 0.0;
    D[11] = 0.0;
    D[12] = (is2D || Izz<=0.0) ? 0.0 : fl.M[2]/Izz;
    }
}

void fnpf_ice::ground(lexer *p, const fnpf_ice_floe &fl, double *Y) const
{
    // planar floes: Coulomb friction (A 384) of the weight on the bed, at most to rest
    if(planar==0 || fl.Ngr<=0.0)
    return;

    const double v = sqrt(Y[7]*Y[7] + Y[8]*Y[8]);
    const double f = v>0.0 ? MAX(0.0, 1.0 - p->dt*p->A384_mu*fl.Ngr/(fl.mass*v)) : 0.0;
    Y[7]  *= f;
    Y[8]  *= f;
    Y[12] *= f;
}

void fnpf_ice::ride(fnpf_ice_floe &fl)
{
    // planar floes: the yaw of the floe, its level and tilt from the surface plane under it (surface_plane)
    double roll,pitch,yaw;
    quat_to_euler(fl.q,roll,pitch,yaw);

    const double sx = fl.sf[1], sy = fl.sf[2];
    const double nz = 1.0/sqrt(1.0 + sx*sx + sy*sy);
    fl.x[2] = fl.sf[0] - draft_eff(fl) + 0.5*fl.h*nz;
    fl.v[2] = fl.w[0] = fl.w[1] = 0.0;

    // q = q_tilt*q_yaw, q_tilt the shortest rotation of e_z to the surface normal n = (-sx,-sy,1)/|.|
    double qt[4] = {1.0 + nz, sy*nz, -sx*nz, 0.0};
    quat_normalize(qt);
    const double c = cos(0.5*yaw), s = sin(0.5*yaw);
    fl.q[0] = qt[0]*c - qt[3]*s;
    fl.q[1] = qt[1]*c + qt[2]*s;
    fl.q[2] = qt[2]*c - qt[1]*s;
    fl.q[3] = qt[3]*c + qt[0]*s;
    quat_normalize(fl.q);
}

// Models that move the free surface before the momentum in every stage (CFD): the floes in the same order,
// position_step with the velocity of the stage input, the loads on the new surface, velocity_step
void fnpf_ice::position_step(lexer *p, double a, double b)
{
    double D[NY], Y[NY];

    for(size_t n=0; n<floe.size(); ++n)
    {
        fnpf_ice_floe &fl = floe[n];

        if(fl.type!=0 || fl.frozen)
        continue;

        derivative(fl,D);
        get_state(fl,Y);

        for(int q=0;q<7;++q)
        Y[q] = a*Yn[n][q] + b*(Y[q] + p->dt*D[q]);

        set_state(fl,Y);
        quat_normalize(fl.q);

        if(planar==1)
        ride(fl);
    }
}

void fnpf_ice::velocity_step(lexer *p, double a, double b)
{
    double D[NY], Y[NY];

    for(size_t n=0; n<floe.size(); ++n)
    {
        fnpf_ice_floe &fl = floe[n];

        if(fl.type!=0 || fl.frozen)
        continue;

        derivative(fl,D);
        get_state(fl,Y);

        for(int q=0;q<3;++q)
        {
        fl.acc[q] = D[7+q];
        fl.alp[q] = D[10+q];
        if(stage==1)
        {
        fl.acc1[q] = D[7+q];
        fl.alp1[q] = D[10+q];
        }
        }

        for(int q=7;q<NY;++q)
        Y[q] = a*Yn[n][q] + b*(Y[q] + p->dt*D[q]);

        ground(p,fl,Y);

        set_state(fl,Y);
    }
}

void fnpf_ice::rk_stage(lexer *p)
{
    // Same stage combination as the free surface (fnpf_RK3: SSP-RK3, fnpf_RK4: classical RK4),
    // called once per stage after the stage loads F, M are known. On exit the floes hold the state
    // of the next stage, after the last stage the state at t^n+1.
    //
    // SSP-RK2 (NHFLOW, SFLOW) as the free surface there. One stage (the semi-implicit steps): the velocity
    // first, then the position with the new velocity (symplectic Euler): the lid spring is neither damped nor
    // amplified by the step, the forward Euler step would amplify it.
    if(nstage==1)
    {
    velocity_step(p,0.0,1.0);
    position_step(p,0.0,1.0);
    return;
    }

    const double dt = p->dt;
    double D[NY], Y[NY];

    for(size_t n=0; n<floe.size(); ++n)
    {
        fnpf_ice_floe &fl = floe[n];

        if(fl.type!=0 || fl.frozen)
        continue;

        derivative(fl,D);
        get_state(fl,Y);
        
        // stage accelerations, the first stage (accepted state) feeds the bending moments
        for(int a=0;a<3;++a)
        {
        fl.acc[a] = D[7+a];
        fl.alp[a] = D[10+a];
        if(stage==1)
        {
        fl.acc1[a] = D[7+a];
        fl.alp1[a] = D[10+a];
        }
        }

        const double *Y0 = Yn[n].data();

        if(nstage==2)
        {
            if(stage==1)
            for(int a=0;a<NY;++a) Y[a] = Y0[a] + dt*D[a];

            if(stage==2)
            for(int a=0;a<NY;++a) Y[a] = 0.5*Y0[a] + 0.5*(Y[a] + dt*D[a]);
        }

        if(nstage==3)
        {
            if(stage==1)
            for(int a=0;a<NY;++a) Y[a] = Y0[a] + dt*D[a];

            if(stage==2)
            for(int a=0;a<NY;++a) Y[a] = 0.75*Y0[a] + 0.25*(Y[a] + dt*D[a]);

            if(stage==3)
            for(int a=0;a<NY;++a) Y[a] = (1.0/3.0)*Y0[a] + (2.0/3.0)*(Y[a] + dt*D[a]);
        }

        if(nstage==4)
        {
            if(stage==1)
            for(int a=0;a<NY;++a) {D1[n][a]=D[a]; Y[a] = Y0[a] + 0.5*dt*D[a];}

            if(stage==2)
            for(int a=0;a<NY;++a) {D2[n][a]=D[a]; Y[a] = Y0[a] + 0.5*dt*D[a];}

            if(stage==3)
            for(int a=0;a<NY;++a) {D3[n][a]=D[a]; Y[a] = Y0[a] + dt*D[a];}

            if(stage==4)
            for(int a=0;a<NY;++a) Y[a] = Y0[a] + (dt/6.0)*(D1[n][a] + 2.0*D2[n][a] + 2.0*D3[n][a] + D[a]);
        }

        ground(p,fl,Y);

        set_state(fl,Y);
        quat_normalize(fl.q);

        if(planar==1)
        ride(fl);
    }
}

void fnpf_ice::contact(lexer *p)
{
    // Rank 0, after the RK step. Planar non-smooth contact on (u, v, w_z) of floes and obstacles,
    // applied as a velocity jump; positions follow the corrected velocities over the step
    // (x += dt*du), as in Moreau-Jean time stepping.
    const double dt = p->dt;

    // moving obstacles (vel after an obstacle in ice_floes.dat) to t^n+1 at their constant velocity,
    // where the floes are after the RK step; the contact sees them as bodies of infinite mass moving at v
    for(auto &fl : floe)
    if(fl.type==1)
    {
    fl.x[0] += dt*fl.v[0];
    fl.x[1] += dt*fl.v[1];
    }

    // floes that left the domain are taken out (type 2)
    for(auto &fl : floe)
    if(fl.type==0 && fl.Awet<=0.0)
    if(fl.x[0]<p->global_xmin || fl.x[0]>p->global_xmax || (!is2D && (fl.x[1]<p->global_ymin || fl.x[1]>p->global_ymax)))
    {
    fl.type=2;
    cout<<mdl<<" ice: floe "<<fl.id<<" left the domain at t = "<<p->simtime+dt<<" and is removed"<<endl;
    }

    // large loose floes that the hull has cut: free motion over the step
    map<int,ice_plate> pl;
    plates(pl);
    if(!pl.empty())
    plate_free(p,pl);

    // a hull with a sloping bow breaks level ice and presses free ice down, it is not part of the planar contact
    hull_loads(p);

    cmap.clear();
    for(size_t n=0; n<floe.size(); ++n)
    if(floe[n].type==0 || (floe[n].type==1 && floe[n].Th<=0.0))
    cmap.push_back(int(n));
    
    const vector<int> &map = cmap;

    vector<ice_body2D> body(map.size());

    for(size_t nb=0; nb<map.size(); ++nb)
    {
        fnpf_ice_floe &fl = floe[map[nb]];
        ice_body2D &b = body[nb];

        quat_to_matrix(fl.q,fl.R);

        b.x  = fl.x[0];
        b.y  = fl.x[1];
        b.vx = fl.v[0];
        b.vy = fl.v[1];
        b.w  = fl.w[2];
        b.rb = fl.rbound;
        b.id = fl.id;
        b.h  = (fl.type==0) ? fl.h : 0.0;

        if(fl.type==0 && fl.frozen==0)
        {
        b.im = 1.0/fl.mass;
        double Izz=0.0;
        for(int k1=0;k1<3;++k1)
        for(int k2=0;k2<3;++k2)
        Izz += fl.R[2][k1]*fl.Ib[k1][k2]*fl.R[2][k2];
        b.iI = (is2D || Izz<=0.0) ? 0.0 : 1.0/Izz;
        }

        // planform at the level of the centre of mass (obstacles: as given)
        const int nv = int(fl.bx.size());
        b.px.resize(nv);
        b.py.resize(nv);
        for(int q=0; q<nv; ++q)
        {
        b.px[q] = fl.x[0] + fl.R[0][0]*fl.bx[q] + fl.R[0][1]*fl.by[q];
        b.py[q] = fl.x[1] + fl.R[1][0]*fl.bx[q] + fl.R[1][1]*fl.by[q];
        }
    }

    // plates: one body for the parts together, behind the bodies of the floes
    plates(pl);
    if(!pl.empty())
    {
        std::map<int,int> own;
        for(size_t nb=0; nb<map.size(); ++nb)
        own[map[nb]] = int(nb);
        for(auto &kv : pl)
        {
        const ice_plate &P = kv.second;
        ice_body2D m;
        m.x  = P.x;
        m.y  = P.y;
        m.vx = P.u;
        m.vy = P.v;
        m.w  = P.w;
        m.im = 1.0/P.m;
        m.iI = 1.0/P.I;
        for(int f : P.part)
        {
        ice_body2D &b = body[own[f]];
        b.ma = int(body.size());
        b.im = m.im;
        b.iI = m.iI;
        }
        body.push_back(m);
        }
    }

    pcontact->solve(body,dt,is2D);

    {
    size_t nb=map.size();
    for(auto &kv : pl)
    {
    const ice_body2D &m = body[nb++];
    if(m.ncontact>0)
    plate_move(kv.second,m.vx,m.vy,m.w,dt);
    }
    }

    if(crushout.is_open())
    for(const auto &rc : pcontact->records())
    if(rc.Fcap>0.0 && (rc.pen>0.0 || rc.Fn>=0.999*rc.Fcap))
    {
        const fnpf_ice_floe &fa = floe[map[rc.a]];
        const int idb = (rc.b>=0) ? floe[map[rc.b]].id : rc.b;
        double hc = (fa.type==0) ? fa.h : 0.0;
        if(rc.b>=0 && floe[map[rc.b]].type==0)
        hc = (hc>0.0) ? MIN(hc,floe[map[rc.b]].h) : floe[map[rc.b]].h;

        crushout<<setprecision(9)<<p->simtime+dt<<" "<<fa.id<<" "<<idb<<" "<<rc.Fn<<" "<<rc.Fcap<<" "
                <<rc.pen<<" "<<rc.wc<<" "<<hc*rc.wc*rc.pen<<endl;
    }

    for(size_t nb=0; nb<map.size(); ++nb)
    {
        fnpf_ice_floe &fl = floe[map[nb]];
        const ice_body2D &b = body[nb];

        fl.Fc[0] = b.fx;
        fl.Fc[1] = b.fy;
        fl.ncontact = b.ncontact;

        if(fl.type!=0 || fl.frozen || b.ncontact==0)
        continue;

        const double du = b.vx - fl.v[0];
        const double dv = b.vy - fl.v[1];
        const double dw = b.w  - fl.w[2];

        fl.v[0] = b.vx;
        fl.v[1] = b.vy;
        fl.w[2] = b.w;

        fl.x[0] += dt*du;
        fl.x[1] += dt*dv;

        // yaw correction: rotate about the vertical by dt*dw
        const double ha = 0.5*dt*dw;
        const double rq[4] = {cos(ha), 0.0, 0.0, sin(ha)};
        const double q0=fl.q[0], q1=fl.q[1], q2=fl.q[2], q3=fl.q[3];
        fl.q[0] = rq[0]*q0 - rq[3]*q3;
        fl.q[1] = rq[0]*q1 - rq[3]*q2;
        fl.q[2] = rq[0]*q2 + rq[3]*q1;
        fl.q[3] = rq[0]*q3 + rq[3]*q0;
        quat_normalize(fl.q);
    }
}
