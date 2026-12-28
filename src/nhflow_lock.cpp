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

#include"nhflow_lock.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice.h"
#include<cmath>
#include<iomanip>
#include<sys/stat.h>

nhflow_lock::nhflow_lock(lexer *p, fdm_nhf *d, ghostcell *pgc) : have_ports(false),have_gates(false),rank(p->mpirank),
                                                                 grav(fabs(p->W22)),dtout(0.0),tout(0.0),vol0(0.0),volin(0.0),levmean(0.0),tauv(0.0),cv(0.0),volcorr(0.0),volgate(0.0)
{
    const int n3 = p->imax*p->jmax*(p->kmax+2);
    p->Darray(SQ,n3);
    p->Darray(PX,p->imax*p->jmax);
    p->Darray(PY,p->imax*p->jmax);
    p->Darray(SU,n3);
    p->Darray(SV,n3);
    p->Darray(SW,n3);

    if(p->A510!=2 && p->A510!=3)
    error("the lock needs the explicit NHFLOW (A 510 2 or 3)");

    if(p->G1>0)
    error("the lock does not work with mesh refinement (G 1)");

    if(p->P48>0 || p->I45>0)
    error("no checkpoints (P 48, I 45) with the lock");

    if(p->N60>0)
    error("the lock does not run on a device (N 60)");

    if(p->geo_curv==1 || p->G50>0)
    error("the lock needs a rectilinear grid with one block");

    read(p,pgc);
    locate(p,pgc);
}

nhflow_lock::~nhflow_lock()
{
    delete [] SQ;
    delete [] SU;
    delete [] SV;
    delete [] SW;
}

void nhflow_lock::error(const string &s) const
{
    if(rank==0)
    cout<<endl<<"!!! REEF3D::NHFLOW lock: "<<s<<endl<<endl;
    MPI_Abort(MPI_COMM_WORLD,1);
    exit(1);
}

// the columns of the openings on this rank
void nhflow_lock::locate(lexer *p, ghostcell *pgc)
{
    for(auto &t : T)
    {
        double found=0.0;
        t.c.clear();
        
        for(const auto &o : t.o)
        SLICELOOP4
        if(o.x>=p->XN[IP] && o.x<p->XN[IP1] && (p->j_dir==0 || (o.y>=p->YN[JP] && o.y<p->YN[JP1])))
        {
        bool add=true;
            for(auto &c : t.c)
            if(c.i==i && c.j==j)
            {
            c.w += o.w;
            add=false;
            }
        if(add)
        t.c.push_back({i,j,o.w});
        found += o.w;
        }
        
        found = pgc->globalsum(found);
        
        if(fabs(found-1.0)>1.0e-9)
        error("ports "+t.name+": openings outside the grid");
    }
    
    for(auto &g : G)
    {
        g.ci.clear();
        g.cj.clear();
        
        SLICELOOP4
        if(p->XP[IP]>=g.x0 && p->XP[IP]<g.x1 && p->YP[JP]>=g.y0 && p->YP[JP]<g.y1)
        {
        g.ci.push_back(i);
        g.cj.push_back(j);
        }
        
        if(pgc->globalsum(double(g.ci.size()))<0.5)
        error("gate "+g.name+": no column of the grid");
    }
}

double nhflow_lock::table(const vector<double> &t, const vector<double> &s, double x)
{
    if(t.empty())
    return 0.0;
    if(x<=t.front())
    return s.front();
    for(size_t q=1; q<t.size(); ++q)
    if(x<=t[q])
    return t[q]>t[q-1] ? s[q-1] + (s[q]-s[q-1])*(x-t[q-1])/(t[q]-t[q-1]) : s[q];
    return s.back();
}

// free surface (z) at a point, bed level where dry
double nhflow_lock::level(lexer *p, fdm_nhf *d, ghostcell *pgc, double x, double y)
{
    double s=0.0,w=0.0;
    
    SLICELOOP4
    if(x>=p->XN[IP] && x<p->XN[IP1] && (p->j_dir==0 || (y>=p->YN[JP] && y<p->YN[JP1])))
    {
    s += d->eta(i,j) + p->wd;
    w += 1.0;
    }
    
    s = pgc->globalsum(s);
    w = pgc->globalsum(w);
    
    return w>0.0 ? s/w : 0.0;
}

void nhflow_lock::ini(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // the reservoirs that are not given a level start at that of the water at their ports: not needed, read() asks for it
    for(auto &g : G)
    {
    g.crest = table(g.t,g.z,p->simtime);
    g.bed0.clear();
    g.sill = 1.0e10;
        for(size_t q=0; q<g.ci.size(); ++q)
        {
        i=g.ci[q];
        j=g.cj[q];
        g.bed0.push_back(d->bed(i,j));
        g.sill = MIN(g.sill,d->bed(i,j));
        }
    g.sill = pgc->globalmin(g.sill);
    }
    
    gates(p,d,pgc,true);
    port_heads(p,d,pgc);
    
    for(auto &n : N)
    if(!n.reservoir)
    n.z = levmean;
    
    vol0 = volume(p,d,pgc);
    
    if(p->mpirank==0)
    {
        mkdir("./REEF3D_NHFLOW_Lock",0777);
        
        out.open("./REEF3D_NHFLOW_Lock/REEF3D-NHFLOW-Lock.dat");
        out<<"time \t level_ports [m] \t Q_ports [m3/s] \t volume_in [m3] \t volume_grid [m3]";
        if(tauv>0.0) out<<" \t volume_correction [m3]";
        for(const auto &n : N) if(n.reservoir) out<<" \t z_"<<n.name;
        for(const auto &l : C) if(l.culvert)   out<<" \t Q_"<<l.name;
        for(const auto &v : V)                 out<<" \t s_"<<v.name;
        for(const auto &g : G)                 out<<" \t crest_"<<g.name;
        for(size_t q=0; q<M.size(); ++q)       out<<" \t gauge_"<<q+1;
        out<<endl<<endl;
        
        outp.open("./REEF3D_NHFLOW_Lock/REEF3D-NHFLOW-Lock-Ports.dat");
        outp<<"% discharge of the ports [m3/s] and their heads [m]; first line x"<<endl;
        outp<<"x";
        for(const auto &t : T) outp<<" \t "<<t.x;
        outp<<endl;
        
        cout<<"NHFLOW lock: "<<N.size()<<" nodes, "<<C.size()<<" conduits, "<<T.size()<<" groups of ports, "
            <<V.size()<<" valves, "<<G.size()<<" gates"<<endl;
    }
}

// closed chamber: rate of the level that takes the error of the volume out in tauv seconds
void nhflow_lock::balance(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    double v=0.0,a=0.0;
    
    LOOP
    if(p->wet[IJ]==1)
    v += (1.0-d->FHB[IJK])*d->WL(i,j)*p->DZN[KP]*p->DXN[IP]*p->DYN[JP];
    
    SLICELOOP4
    if(p->wet[IJ]==1)
    a += p->DXN[IP]*p->DYN[JP];
    
    v = pgc->globalsum(v) - pgc->globalsum(volgate);
    a = pgc->globalsum(a);
    
    if(!volset && p->simtime>0.0)       // the hull is on the grid after the first step
    {
    volw0 = v - volin - volcorr;
    volset = true;
    }
    
    cv = volset ? -(v - volw0 - volin)/(MAX(tauv,p->dt)*MAX(a,1.0e-10)) : 0.0;
    volcorr += cv*a*p->dt;
}

// volume of the water on the grid (all ranks), the volume of a floating body included
double nhflow_lock::volume(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    double v=0.0;
    
    SLICELOOP4
    if(p->wet[IJ]==1)
    v += d->WL(i,j)*p->DXN[IP]*p->DYN[JP];
    
    return pgc->globalsum(v);
}

void nhflow_lock::step(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(tauv>0.0)
    balance(p,d,pgc);
    
    port_heads(p,d,pgc);
    valves(p,d,pgc);
    solve(p->dt,p->simtime+p->dt);
    sources(p,d,pgc);
    
    if(have_gates)
    gates(p,d,pgc,false);
}

// head of the water at the ports: free surface + non-hydrostatic pressure at the height of the opening
void nhflow_lock::port_heads(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    double a=0.0,s=0.0;
    
    for(auto &t : T)
    {
    double h=0.0;
        
        for(const auto &c : t.c)
        {
        i=c.i;
        j=c.j;
        const double zm = t.z1>t.z0 ? 0.5*(t.z0+t.z1) : d->bed(i,j);
        const double sg = MIN(MAX((zm-d->bed(i,j))/MAX(d->WL(i,j),p->A544),0.0),1.0);
        k=0;
            while(k<p->knoz-1 && p->ZN[KP1]<=sg) ++k;
        const double f = MIN(MAX((sg-p->ZN[KP])/p->DZN[KP],0.0),1.0);
        const double pn = t.z1>t.z0 ? (1.0-f)*d->P[FIJK] + f*d->P[FIJKp1] : d->P[FIJK];
        
        h += c.w*(d->eta(i,j) + p->wd + (p->deep[IJ]==1 ? pn/(p->W1*grav) : 0.0));
        }
    
    t.head = pgc->globalsum(h);
    a += t.A;
    s += t.A*t.head;
    }
    
    levmean = a>0.0 ? s/a : 0.0;
}

// valve openings at the end of the step
void nhflow_lock::valves(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const double tn = p->simtime + p->dt;
    
    for(auto &v : V)
    if(v.seq<0 && !v.limited)
    v.open = table(v.t,v.s,tn);
    
    // as fast as the slope of the water surface allows: full rate up to half the allowed difference between the gauges, 0 at the
    // allowed difference, closing above it
    for(auto &v : V)
    if(v.limited)
    {
        v.dh = level(p,d,pgc,v.x1,v.y1) - level(p,d,pgc,v.x2,v.y2);
        
        if(tn>v.tstart && v.seq<0)
        v.open += p->dt*v.rate*MIN(MAX(2.0*(1.0-fabs(v.dh)/v.dhmax),-1.0),1.0);
        
        v.open = MIN(MAX(v.open,0.0),1.0);
    }
    
    // saving basins, one after the other
    for(auto &q : S)
    {
        if(q.state==3)
        continue;
        
        valve &v = V[q.v[q.now]];
        
        // difference of level that drives the conduits of the valve (largest over its reservoirs)
        double dz=-1.0e10;
        for(const auto &l : C)
        if(l.v==q.v[q.now])
        {
        if(N[l.a].reservoir) dz = MAX(dz, fabs(N[l.a].z-levmean));
        if(N[l.b].reservoir) dz = MAX(dz, fabs(N[l.b].z-levmean));
        }
        
        if(q.state==0 && tn>=q.t0)
        {
        q.state=1;
        q.t0=tn-p->dt;
        }
        
        if(q.state==1)
        {
            if(v.limited)
            v.open += p->dt/MAX(q.topen[q.now],1.0e-6)*MIN(MAX(2.0*(1.0-fabs(v.dh)/v.dhmax),-1.0),1.0);
            else
            v.open = (tn-q.t0)/MAX(q.topen[q.now],1.0e-6);
            v.open = MIN(MAX(v.open,0.0),1.0);
            
            if(dz<=q.residual)
            {
            q.state=2;
            q.t0=tn;
            q.s0=v.open;
            }
        }
        
        else
        if(q.state==2)
        {
            v.open = MAX(q.s0 - (tn-q.t0)/MAX(q.tclose,1.0e-6),0.0);
            
            // the next valve 'pause' seconds after this one started to close; the last one stays as it is
            if(tn>=q.t0+q.pause && q.now+1<q.v.size() && V[q.v[q.now+1]].open<=0.0)
            {
                // this valve goes on closing on its own
                v.t = {tn, tn + v.open*q.tclose};
                v.s = {v.open, 0.0};
                v.seq=-1;
                v.limited=false;
                ++q.now;
                q.state=0;
                q.t0=tn;
            }
            else
            if(v.open<=0.0 && q.now+1>=q.v.size())
            q.state=3;
        }
    }
}

// backward Euler of the network: heads of the nodes with Newton, the discharge of a conduit from
//      I Q + R Q|Q| = H_a - H_b + I Q^n,     I = L/(g A dt),  R = (k + k_valve)/(2 g A^2)
void nhflow_lock::solve(double dt, double tn)
{
    const int n = int(N.size());
    if(n==0)
    return;
    
    vector<double> I(C.size()),R(C.size()),z(n),r(n),J(n*n);
    
    for(size_t q=0; q<C.size(); ++q)
    {
        link &l = C[q];
        l.Qn = l.Q;
        double kv=0.0;
        
        if(l.v>=0)
        {
        const double s = MAX(V[l.v].open,1.0e-6);
        const double cc = 0.62 + 0.38*s*s*s;
        kv = pow(1.0/(cc*s) - 1.0,2.0);
        }
        
        I[q] = MAX(l.L,1.0e-3)/(grav*l.A*dt);
        R[q] = MAX(l.k + kv,1.0e-6)/(2.0*grav*l.A*l.A);
    }
    
    for(int q=0; q<n; ++q)
    z[q] = N[q].z;
    
    auto head = [&](int a, int port) {return a>=0 ? z[a] : T[port].head;};
    
    for(int it=0; it<60; ++it)
    {
        fill(J.begin(),J.end(),0.0);
        
        for(int q=0; q<n; ++q)
        {
        const double c = N[q].reservoir ? N[q].area/dt : 0.0;
        r[q] = -c*(z[q]-N[q].z);
        J[q*n+q] = c + 1.0e-12;
        }
        
        for(const auto &f : P)
        r[f.node] += table(f.t,f.q,tn);
        
        double qmax=0.0;
        for(size_t q=0; q<C.size(); ++q)
        {
            link &l = C[q];
            const bool closed = l.v>=0 && V[l.v].open<=0.0;
            const double c = head(l.a,l.port) - head(l.b,l.port) + I[q]*l.Qn;
            l.Q = closed ? 0.0 : (c>=0.0 ? 1.0 : -1.0)*2.0*fabs(c)/(I[q] + sqrt(I[q]*I[q] + 4.0*R[q]*fabs(c)));
            const double g = closed ? 0.0 : 1.0/(I[q] + 2.0*R[q]*fabs(l.Q));
            qmax = MAX(qmax,fabs(l.Q));
            
            if(l.a>=0) { r[l.a] -= l.Q; J[l.a*n+l.a] += g; }
            if(l.b>=0) { r[l.b] += l.Q; J[l.b*n+l.b] += g; }
            if(l.a>=0 && l.b>=0) { J[l.a*n+l.b] -= g; J[l.b*n+l.a] -= g; }
        }
        
        double rm=0.0;
        for(int q=0; q<n; ++q)
        {
            if(N[q].fixed)
            {
                for(int s=0; s<n; ++s) J[q*n+s]=J[s*n+q]=0.0;
                J[q*n+q]=1.0;
                r[q]=0.0;
            }
            rm = MAX(rm,fabs(r[q]));
        }
        
        if(rm<=1.0e-13*MAX(qmax,1.0e-3))
        break;
        
        // J dz = r (symmetric, positive definite): Cholesky
        for(int a=0; a<n; ++a)
        for(int b=0; b<=a; ++b)
        {
            double s=J[a*n+b];
            for(int c=0; c<b; ++c) s -= J[a*n+c]*J[b*n+c];
            J[a*n+b] = a==b ? sqrt(MAX(s,1.0e-300)) : s/J[b*n+b];
        }
        for(int a=0; a<n; ++a)
        {
            for(int c=0; c<a; ++c) r[a] -= J[a*n+c]*r[c];
            r[a] /= J[a*n+a];
        }
        for(int a=n-1; a>=0; --a)
        {
            for(int c=a+1; c<n; ++c) r[a] -= J[c*n+a]*r[c];
            r[a] /= J[a*n+a];
        }
        for(int q=0; q<n; ++q)
        z[q] += r[q];
    }
    
    // reservoirs: the volume from the discharges, so that nothing is lost by the iteration
    for(auto &q : N)
    q.out=0.0;
    for(const auto &l : C)
    {
    if(l.a>=0) N[l.a].out += l.Q;
    if(l.b>=0) N[l.b].out -= l.Q;
    }
    for(int q=0; q<n; ++q)
    if(!N[q].fixed)
    N[q].z = N[q].reservoir ? N[q].z - dt*N[q].out/N[q].area : z[q];
}

// the discharges of the ports as sources of the cells
void nhflow_lock::sources(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const int n3 = p->imax*p->jmax*(p->kmax+2);
    for(int q=0; q<n3; ++q)
    SQ[q]=SU[q]=SV[q]=SW[q]=0.0;
    
    for(const auto &t : T)
    {
        const double Q = C[t.link].Q;               // > 0: into the grid
        double uj = Q>0.0 ? Q/t.A : 0.0;            // velocity of the jet
        double z1 = t.z1;                           // top of the opening
        
        // a valve in the opening: the jet leaves under it, contracted (not thinner than 2 % of the opening)
        if(t.v>=0)
        {
        const double s = MAX(V[t.v].open,0.0);
        z1 = t.z0 + MAX(s,0.02)*(t.z1-t.z0);
        
        // not faster than the difference of the heads allows, sqrt(2 g dH): the discharge comes from the losses of the
        // conduit, with the contracted jet spreading over the whole opening behind the valve; the jet in the grid does not
        const link &l = C[t.link];
        const double dH = fabs((l.a>=0 ? N[l.a].z : T[l.port].head) - (l.b>=0 ? N[l.b].z : T[l.port].head));
        uj = MAX(uj, MIN(uj/MAX(s*(0.62 + 0.38*s*s*s),0.02), sqrt(2.0*grav*dH)));
        }
        volin += p->dt*Q;
        
        for(const auto &c : t.c)
        {
            i=c.i;
            j=c.j;
            const double q = Q*c.w/(p->DXN[IP]*p->DYN[JP]);
            
            auto put = [&](double f)
            {
                const double s = f*q;
                SQ[IJK] += s;
                SU[IJK] += s*(Q>0.0 ? uj*t.nx : d->U[IJK]);
                SV[IJK] += s*(Q>0.0 ? uj*t.ny : d->V[IJK]);
                SW[IJK] += s*(Q>0.0 ? uj*t.nz : d->W[IJK]);
            };
            
            if(z1<=t.z0)
            {
            k=0;
            put(1.0);
            continue;
            }
            
            double sum=0.0;
            KLOOP
            sum += MAX(MIN(z1,p->ZSN[FIJKp1]) - MAX(t.z0,p->ZSN[FIJK]),0.0);
            
            if(sum>1.0e-10)
            KLOOP
            {
            const double o = MAX(MIN(z1,p->ZSN[FIJKp1]) - MAX(t.z0,p->ZSN[FIJK]),0.0);
            if(o>0.0)
            put(o/sum);
            }
            
            else        // the opening is above the water
            {
            k=p->knoz-1;
            put(1.0);
            }
        }
    }
}

// gates: the bed of their columns follows the crest; the water over a gate below the level on both sides keeps this level (the
// volume of the gate is exchanged in place). A gate whose crest is above the water on both sides is held dry (dry()): the
// water left on it goes back to the columns beside it. Without this a film of water on a gate that came up through the
// surface stayed wet, and the flux at the edge of the gate, with the depth at the face, took more water from it than it held.
void nhflow_lock::gates(lexer *p, fdm_nhf *d, ghostcell *pgc, bool start)
{
    for(auto &g : G)
    {
        const double zn = table(g.t,g.z,start ? p->simtime : p->simtime + p->dt);
        const double ym = 0.5*(g.y0+g.y1);
        const bool alongy = g.x1-g.x0<=g.y1-g.y0 || p->j_dir==0;
        
        // the levels on the two sides, along the shorter direction of the gate
        double la,lb;
        if(alongy)
        {
        const double e = 1.5*p->DXM;
        la = level(p,d,pgc,g.x0-e,ym);
        lb = level(p,d,pgc,g.x1+e,ym);
        }
        else
        {
        const double xm = 0.5*(g.x0+g.x1), e = 1.5*p->DXM;
        la = level(p,d,pgc,xm,g.y0-e);
        lb = level(p,d,pgc,xm,g.y1+e);
        }
        g.lev = MIN(la,lb);
        g.held = zn>=MAX(la,lb);
        
        double rest = 0.0;      // water that the gate columns give to those beside them
        
        for(size_t q=0; q<g.ci.size(); ++q)
        {
            i=g.ci[q];
            j=g.cj[q];
            const double bn = d->bed(i,j);
            const double b  = MAX(g.bed0[q],zn);
            const double w0 = MAX(g.lev-bn,0.0), w1 = MAX(g.lev-b,0.0);
            const double wold = d->WL(i,j);
            const double dA = p->DXN[IP]*p->DYN[JP];
            
            d->bed(i,j) = b;
            
            if(start)
            {
            d->WL(i,j) = MAX(w1,p->A544);
            d->depth(i,j) = p->wd - b;
            d->eta(i,j) = d->WL(i,j) - d->depth(i,j);
            p->wet[IJ] = w1<=p->A544 ? 0 : 1;
            }
            
            else
            if(b!=bn || (g.held && p->wet[IJ]==1))
            {
            // the water over the gate up to that level comes from (goes into) the volume that the gate leaves (takes)
            const double wn = wold + w1 - w0;
            d->WL(i,j) = g.held ? p->A544 : MAX(wn,p->A544);
            d->depth(i,j) = p->wd - b;
            d->eta(i,j) = d->WL(i,j) - d->depth(i,j);
            volgate += (w1-w0)*dA;
            rest += (wn - d->WL(i,j))*dA;
            
            const double f = (wold>10.0*p->A544 && !g.held) ? d->WL(i,j)/wold : 0.0;
                KLOOP
                {
                d->UH[IJK] *= f;
                d->VH[IJK] *= f;
                d->WH[IJK] *= f;
                }
                
                if(g.held)
                FKLOOP
                d->P[FIJK] = 0.0;
            }
        }
        
        g.crest = zn;
        
        if(start)
        continue;
        
        rest = pgc->globalsum(rest);
        
        if(fabs(rest)>0.0)
        {
            // the wet columns within three cells of the two sides
            auto beside = [&]()
            {
            const double x = p->XP[IP], y = p->YP[JP], e = 3.0*p->DXM;
            if(p->wet[IJ]==0 || d->WL(i,j)<=10.0*p->A544)
            return false;
            
            if(alongy)
            return ((x<g.x0 && x>g.x0-e) || (x>g.x1 && x<g.x1+e)) && (p->j_dir==0 || (y>g.y0 && y<g.y1));
            
            return ((y<g.y0 && y>g.y0-e) || (y>g.y1 && y<g.y1+e)) && x>g.x0 && x<g.x1;
            };
            
            double a=0.0;
            SLICELOOP4
            if(beside())
            a += p->DXN[IP]*p->DYN[JP];
            
            a = pgc->globalsum(a);
            
            if(a>0.0)
            SLICELOOP4
            if(beside())
            {
            d->WL(i,j) = MAX(d->WL(i,j) + rest/a,p->A544);
            d->eta(i,j) = d->WL(i,j) - d->depth(i,j);
            }
        }
    }
    
    if(have_gates)
    {
    pgc->gcsl_start4(p,d->bed,50);
    pgc->gcsl_start4(p,d->depth,50);
    pgc->gcsl_start4(p,d->eta,50);
    pgc->gcsl_start4(p,d->WL,50);
    pgc->start4V(p,d->UH,14);
    pgc->start4V(p,d->VH,15);
    pgc->start4V(p,d->WH,16);
    dry(p);
    pgc->gcsl_start4Vint(p,p->wet,50);
    }
}

// is the column (i,j), also of the halo, in the gate
bool nhflow_lock::inside(lexer *p, const gate &g, int ii, int jj)
{
    const double x = p->XP[ii+marge], y = p->YP[jj+marge];
    
    return x>=g.x0 && x<g.x1 && y>=g.y0 && y<g.y1;
}

// the faces at the edge of a gate under water: the depth over the higher bed, the level and the velocity of each side
// (nhflow_lock.h, 3.); after the reconstruction, before the wave speeds
void nhflow_lock::faces(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &E, double *U, double *V, double *W)
{
    if(!have_gates)
    return;
    
    const double tol = 1.0e-3;      // steps of the bed below this are none
    
    // pressure of the depth a of a side over the crest (negative: the level lies below it) without that of the depth of the face
    auto below = [&](double a, double D) {return a<0.0 ? 0.5*grav*(a*a - D*D) : 0.0;};
    
    for(int q=0; q<p->imax*p->jmax; ++q)
    PX[q] = PY[q] = 0.0;
    
    for(const auto &g : G)
    {
    if(g.held || g.crest<=g.sill+tol)
    continue;
    
        for(i=-1; i<p->knox; ++i)
        for(j=0; j<p->knoy; ++j)
        if(p->flagslice4[IJ]>0 && p->flagslice4[Ip1J]>0 && p->wet[IJ]==1 && p->wet[Ip1J]==1 && inside(p,g,i,j)!=inside(p,g,i+1,j) && fabs(d->depth(i+1,j)-d->depth(i,j))>tol)
        {
        const double h = MIN(d->depth(i,j),d->depth(i+1,j));
        
        d->dfx(i,j) = h;
        d->Ds(i,j) = MAX(E(i,j) + h,p->A544);
        d->Dn(i,j) = MAX(E(i+1,j) + h,p->A544);
        d->ETAs(i,j) = d->Ds(i,j) - h;
        d->ETAn(i,j) = d->Dn(i,j) - h;
        
        // water below the crest: its pressure on the gate, which the clipped level of the face does not have
        PX[IJ]   -= below(E(i,j) + h,d->Ds(i,j))/p->DXN[IP];
        PX[Ip1J] += below(E(i+1,j) + h,d->Dn(i,j))/p->DXN[IP1];
        
            KLOOP
            {
            d->Us[IJK] = U[IJK];
            d->Un[IJK] = U[Ip1JK];
            d->UHs[IJK] = d->Ds(i,j)*U[IJK];
            d->UHn[IJK] = d->Dn(i,j)*U[Ip1JK];
            d->VHs[IJK] = d->Ds(i,j)*V[IJK];
            d->VHn[IJK] = d->Dn(i,j)*V[Ip1JK];
            d->WHs[IJK] = d->Ds(i,j)*W[IJK];
            d->WHn[IJK] = d->Dn(i,j)*W[Ip1JK];
            
            if(d->Vs!=nullptr) {d->Vs[IJK] = V[IJK]; d->Vn[IJK] = V[Ip1JK];}
            if(d->Ws!=nullptr) {d->Ws[IJK] = W[IJK]; d->Wn[IJK] = W[Ip1JK];}
            }
        }
        
        if(p->j_dir==1)
        for(i=0; i<p->knox; ++i)
        for(j=-1; j<p->knoy; ++j)
        if(p->flagslice4[IJ]>0 && p->flagslice4[IJp1]>0 && p->wet[IJ]==1 && p->wet[IJp1]==1 && inside(p,g,i,j)!=inside(p,g,i,j+1) && fabs(d->depth(i,j+1)-d->depth(i,j))>tol)
        {
        const double h = MIN(d->depth(i,j),d->depth(i,j+1));
        
        d->dfy(i,j) = h;
        d->De(i,j) = MAX(E(i,j) + h,p->A544);
        d->Dw(i,j) = MAX(E(i,j+1) + h,p->A544);
        d->ETAe(i,j) = d->De(i,j) - h;
        d->ETAw(i,j) = d->Dw(i,j) - h;
        
        PY[IJ]   -= below(E(i,j) + h,d->De(i,j))/p->DYN[JP];
        PY[IJp1] += below(E(i,j+1) + h,d->Dw(i,j))/p->DYN[JP1];
        
            KLOOP
            {
            d->Ve[IJK] = V[IJK];
            d->Vw[IJK] = V[IJp1K];
            d->UHe[IJK] = d->De(i,j)*U[IJK];
            d->UHw[IJK] = d->Dw(i,j)*U[IJp1K];
            d->VHe[IJK] = d->De(i,j)*V[IJK];
            d->VHw[IJK] = d->Dw(i,j)*V[IJp1K];
            d->WHe[IJK] = d->De(i,j)*W[IJK];
            d->WHw[IJK] = d->Dw(i,j)*W[IJp1K];
            
            if(d->Ue!=nullptr) {d->Ue[IJK] = U[IJK]; d->Uw[IJK] = U[IJp1K];}
            if(d->We!=nullptr) {d->We[IJK] = W[IJK]; d->Ww[IJK] = W[IJp1K];}
            }
        }
    }
    
    // the bed slope source reads the faces of the neighbour ranks
    pgc->gcsl_start1(p,d->dfx,1);
    pgc->gcsl_start2(p,d->dfy,1);
}

// no non-hydrostatic pressure within two cells of a gate whose opening is less than half of the open one: the sigma layers of
// a column of 4 m and of one of 0.4 m next to it have nothing in common
void nhflow_lock::shallow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(!have_gates)
    return;
    
    for(const auto &g : G)
    {
    if(g.held || g.lev-g.crest>=0.5*(g.lev-g.sill))
    continue;
    
        SLICELOOP4
        if(p->deep[IJ]==1)
        {
        bool near = false;
        
            for(int a=-2; a<=2; ++a)
            for(int b=(p->j_dir==1 ? -2 : 0); b<=(p->j_dir==1 ? 2 : 0); ++b)
            near = near || inside(p,g,i+a,j+b);
            
            if(near)
            {
            p->deep[IJ] = 0;
            
                FKLOOP
                d->P[FIJK] = 0.0;
            }
        }
    
    pgc->start7P(p,d->P,540);
    }
}

// the columns of the gates with the crest above the water on both sides stay dry (nhflow_fsf_f::wetdry)
void nhflow_lock::dry(lexer *p)
{
    for(const auto &g : G)
    if(g.held)
    for(size_t q=0; q<g.ci.size(); ++q)
    {
    i=g.ci[q];
    j=g.cj[q];
    p->wet[IJ] = 0;
    }
}

void nhflow_lock::mass_source(lexer *p, slice &K)
{
    if(have_ports)
    LOOP
    K(i,j) += SQ[IJK];
}

void nhflow_lock::mass_correction(lexer *p, slice &K)
{
    if(cv!=0.0)
    SLICELOOP4
    if(p->wet[IJ]==1)
    K(i,j) += cv;
}

// flux through the sigma faces: the layer below a face keeps  - dsigma (D_t + div) + S,  from the bed up
void nhflow_lock::omega(lexer *p, fdm_nhf *d)
{
    if(have_ports)
    SLICELOOP4
    {
    double s=0.0;
        KLOOP
        {
        s += SQ[IJK];
        d->omegaF[FIJKp1] += s;
        }
    }
    
    if(cv!=0.0)
    LOOP
    if(p->wet[IJ]==1)
    d->omegaF[FIJKp1] += p->ZN[KP1]*cv;
}

// - (div(u) - s)/(alpha dt) at the pressure nodes, s = S_k/(D dsigma_k), with the layer weights of the horizontal divergence
void nhflow_lock::projection(lexer *p, fdm_nhf *d, double adt)
{
    if(!have_ports)
    return;
    
    int n=0;
    LOOP
    {
        if(p->wet[IJ]==1 && p->deep[IJ]==1 && p->flag7[FIJK]>0)
        {
        const double fac = p->DZN[KM1]/(p->DZN[KP]+p->DZN[KM1]);
        double s = (1.0-fac)*SQ[IJK]/p->DZN[KP];
        
        if(k>0)
        s += fac*SQ[IJKm1]/p->DZN[KM1];
        
        d->rhsvec.V[n] += p->sigz[IJ]*s/adt;
        }
    ++n;
    }
}

void nhflow_lock::momentum(lexer *p, fdm_nhf *d, int comp, double *F)
{
    if(have_gates && comp<2)
    LOOP
    F[IJK] += comp==0 ? PX[IJ] : PY[IJ];
    
    if(!have_ports)
    return;
    
    const double *s = comp==0 ? SU : (comp==1 ? SV : SW);
    
    LOOP
    F[IJK] += s[IJK]/p->DZN[KP];
}

void nhflow_lock::print(lexer *p, fdm_nhf *d, ghostcell *pgc, bool force)
{
    if(!force && p->simtime<tout-1.0e-10)
    return;
    
    while(tout<=p->simtime+1.0e-10)
    tout += MAX(dtout,1.0e-9);
    
    const double v = volume(p,d,pgc) - pgc->globalsum(volgate);
    vector<double> m;
    for(const auto &g : M)
    m.push_back(level(p,d,pgc,g.x,g.y));
    
    if(p->mpirank!=0)
    return;
    
    double q=0.0;
    for(const auto &t : T)
    q += C[t.link].Q;
    
    out<<setprecision(9)<<p->simtime<<" \t "<<levmean<<" \t "<<q<<" \t "<<volin<<" \t "<<v-vol0;
    if(tauv>0.0) out<<" \t "<<volcorr;
    for(const auto &n : N) if(n.reservoir) out<<" \t "<<n.z;
    for(const auto &l : C) if(l.culvert)   out<<" \t "<<l.Q;
    for(const auto &s : V)                 out<<" \t "<<s.open;
    for(const auto &g : G)                 out<<" \t "<<g.crest;
    for(double x : m)                      out<<" \t "<<x;
    out<<endl;
    
    outp<<setprecision(6)<<p->simtime;
    for(const auto &t : T) outp<<" \t "<<C[t.link].Q;
    outp<<" \t |";
    for(const auto &t : T) outp<<" \t "<<t.head;
    outp<<endl;
}
