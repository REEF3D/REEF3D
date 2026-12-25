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

#include"hydro_sewer.h"
#include<algorithm>
#include<cmath>

namespace
{
const double dry = 1.0e-9;                      // depth without flow [m]
const double tol = 1.0e-10;                     // residual of the continuity of a head point [m3]
const double wmin = 1.0e-10;                    // smallest width in the Newton matrix: regular when a group of heads has none [m2]
const double aspill = 1000.0;                   // plan area above the ground of a node without a pond [m2]
const double rmax = 0.95;                       // free fall: the part of the depth kept at the end, below 1: the outflow
}                                               // then depends on the head and cannot take more than the water there

double hydro_sewer::series::at(double tt) const
{
    if(t.empty())
    return 0.0;

    if(tt<=t.front())
    return v.front();

    if(tt>=t.back())
    return v.back();

    const size_t k = std::upper_bound(t.begin(),t.end(),tt) - t.begin();
    return v[k-1] + (v[k]-v[k-1])*(tt-t[k-1])/(t[k]-t[k-1]);
}

int hydro_sewer::find_node(const std::string &id) const
{
    for(size_t k=0;k<nodes.size();++k)
    if(nodes[k].id==id)
    return (int)k;

    return -1;
}

int hydro_sewer::find_link(const std::string &id) const
{
    for(size_t k=0;k<links.size();++k)
    if(links[k].id==id)
    return (int)k;

    return -1;
}

// the grid of the network, the initial state from the initial depths of the nodes
bool hydro_sewer::ini(std::string &error)
{
    const int nn = (int)nodes.size();

    n = 0;
    nid.clear();
    bed.clear();
    parts.clear();
    faces.clear();
    cell.assign(nn,-1);

    auto unknown = [&](int k, double z)
    {
        nid.push_back(k);
        bed.push_back(z);
        parts.push_back({});
        return n++;
    };

    for(int k=0;k<nn;++k)
    if(nodes[k].type!=OUTFALL)
    {
        node &nd = nodes[k];
        cell[k] = unknown(k,nd.z);

        if(nd.type==SURFACE)
        continue;

        if(nd.ground<=nd.z)
        {
            error = "node '" + nd.id + "': the ground level is not above the invert";
            return false;
        }

        if(nd.type==JUNCTION && nd.A<=0.0)
        {
            error = "node '" + nd.id + "': a manhole needs a plan area";
            return false;
        }

        if(nd.type==STORAGE)
        {
            bool ok = nd.sh.size()>=1 && nd.sh.size()==nd.sa.size() && nd.sh[0]<=0.0;

            for(size_t m=0;ok && m<nd.sh.size();++m)
            ok = nd.sa[m]>=0.0 && (m==0 || nd.sh[m]>nd.sh[m-1]);

            if(!ok || nd.sa.back()<=0.0)
            {
                error = "storage '" + nd.id + "': the areas need increasing depths from 0 and an area > 0 at the top";
                return false;
            }
        }
    }

    lf0.assign(links.size(),-1);
    lf1.assign(links.size(),-1);
    std::vector<double> ini_eta(n,0.0);

    for(int k=0;k<nn;++k)
    if(cell[k]>=0)
    ini_eta[cell[k]] = nodes[k].z + std::max(nodes[k].h0,0.0);

    for(size_t l=0;l<links.size();++l)
    {
        link &lk = links[l];

        if(lk.a<0 || lk.b<0 || lk.a>=nn || lk.b>=nn || lk.a==lk.b)
        {
            error = "link '" + lk.id + "': it needs two different nodes";
            return false;
        }

        const int a = cell[lk.a]>=0 ? cell[lk.a] : -1-lk.a;
        const int b = cell[lk.b]>=0 ? cell[lk.b] : -1-lk.b;

        if(a<0 && b<0)
        {
            error = "link '" + lk.id + "' joins two outfalls";
            return false;
        }

        face f = {};
        f.l = (int)l;
        f.fa = f.fb = f.edge = -1;
        lf0[l] = (int)faces.size();

        if(lk.type!=PIPE)
        {
            f.a = a;
            f.b = b;
            f.na = f.nb = true;
            f.za = f.zb = lk.za;
            lf1[l] = lf0[l];
            faces.push_back(f);
            continue;
        }

        if(lk.L<=0.0 || lk.n<=0.0 || lk.sec.H<=0.0 || (lk.sec.type!=hydro_sewer_section::CIRCULAR && lk.sec.B<=0.0
        && lk.sec.s1+lk.sec.s2<=0.0))
        {
            error = "pipe '" + lk.id + "': length, Manning n and size need to be > 0";
            return false;
        }

        const bool sa = nodes[lk.a].type==SURFACE, sb = nodes[lk.b].type==SURFACE;

        if((a>=0 && !sa && lk.za<nodes[lk.a].z-1.0e-6) || (b>=0 && !sb && lk.zb<nodes[lk.b].z-1.0e-6))
        {
            error = "pipe '" + lk.id + "': its end is below the invert of the node";
            return false;
        }

        const int M = std::max(1,(int)std::ceil(lk.L/dx - 1.0e-9));
        const double ds = lk.L/M;
        int prev = a;
        double zprev = lk.za;

        if(a>=0 && !sa)
        parts[a].push_back({(int)l,0.5*ds,lk.za});

        if(b>=0 && !sb)
        parts[b].push_back({(int)l,0.5*ds,lk.zb});

        for(int m=0;m<M;++m)
        {
            const double z = lk.za + (lk.zb-lk.za)*(m+1)/M;
            int next = b;

            if(m<M-1)
            {
                next = unknown(-1,z);
                parts[next].push_back({(int)l,ds,z});

                // water between two nodes that hold it
                const double ea = a>=0 ? ini_eta[a] : -1.0e10, eb = b>=0 ? ini_eta[b] : -1.0e10;
                ini_eta.push_back(!sa && !sb && ea>lk.za && eb>lk.zb ? std::max(z,ea+(eb-ea)*(m+1)/M) : z);
            }

            f.a = prev;
            f.b = next;
            f.dx = ds;
            f.za = zprev;
            f.zb = m<M-1 ? z : lk.zb;
            f.na = m==0;
            f.nb = m==M-1;
            f.fa = m>0 ? (int)faces.size()-1 : -1;
            f.fb = m<M-1 ? (int)faces.size()+1 : -1;
            f.k = (m==0 ? lk.ka : 0.0) + (m==M-1 ? lk.kb : 0.0) + lk.kavg*ds/lk.L;
            faces.push_back(f);
            prev = next;
            zprev = z;
        }
        lf1[l] = (int)faces.size()-1;
    }

    std::vector<std::pair<int,int>> edges;

    for(face &f : faces)
    if(f.a>=0 && f.b>=0)
    {
        f.edge = (int)edges.size();
        edges.push_back({f.a,f.b});
    }

    lu.pattern(n,edges);
    eta = ini_eta;
    V.assign(n,0.0);
    Td.assign(n,0.0);
    rhs.assign(n,0.0);
    x.assign(n,0.0);
    r.assign(n,0.0);
    solo.assign(n,1);
    mom.assign(nn,0.0);
    qmom.assign(nn,0.0);

    for(int i=0;i<n;++i)
    V[i] = volume_at(i,eta[i]);

    for(int k=0;k<nn;++k)
    {
        if(cell[k]>=0)
        nodes[k].eta = eta[cell[k]];

        nodes[k].etamax = nodes[k].eta;
        nodes[k].Vspill = 0.0;
    }

    Vin = Vout = Vspill = Vsurf = 0.0;
    V0 = volume();
    return true;
}

void hydro_sewer::set_level(double level)
{
    for(int i=0;i<n;++i)
    {
        eta[i] = std::max(bed[i],level);
        V[i] = volume_at(i,eta[i]);

        if(nid[i]>=0)
        nodes[nid[i]].eta = eta[i];
    }

    for(face &f : faces)
    f.u = f.Q = 0.0;

    V0 = volume() - Vin - Vsurf + Vout + Vspill;
}

double hydro_sewer::volume() const
{
    double s = 0.0;

    for(int i=0;i<n;++i)
    if(!surface(i))
    s += V[i];

    return s;
}

void hydro_sewer::set_surface(int k, double A, double z, double vol)
{
    const int i = cell[k];

    nodes[k].A = A;
    nodes[k].z = z;
    bed[i] = z;
    V[i] = std::max(vol,0.0);
    eta[i] = nodes[k].eta = z + V[i]/A;
}

void hydro_sewer::get_state(std::vector<double> &s) const
{
    s = {t,Vin,Vout,Vspill,V0,Vsurf,(double)n,(double)faces.size(),(double)nodes.size(),(double)links.size()};
    s.insert(s.end(),eta.begin(),eta.end());
    s.insert(s.end(),V.begin(),V.end());

    for(const face &f : faces)
    {
        s.push_back(f.u);
        s.push_back(f.Q);
    }

    for(const node &nd : nodes)
    {
        s.push_back(nd.Vspill);
        s.push_back(nd.etamax);
        s.push_back(nd.qin);
    }

    for(const link &lk : links)
    {
        s.push_back(lk.shut ? 1.0 : 0.0);
        s.push_back(lk.Q);
        s.push_back(lk.u);
        s.push_back(lk.Qmax);
    }
}

bool hydro_sewer::set_state(const std::vector<double> &s)
{
    if(s.size()!=10+2*(size_t)n+2*faces.size()+3*nodes.size()+4*links.size() || s[6]!=n || s[7]!=(double)faces.size()
    || s[8]!=(double)nodes.size() || s[9]!=(double)links.size())
    return false;

    t = s[0];
    Vin = s[1];
    Vout = s[2];
    Vspill = s[3];
    V0 = s[4];
    Vsurf = s[5];
    size_t m = 10;

    for(double &e : eta)
    e = s[m++];

    for(double &v : V)
    v = s[m++];

    for(face &f : faces)
    {
        f.u = s[m++];
        f.Q = s[m++];
    }

    for(size_t k=0;k<nodes.size();++k)
    {
        node &nd = nodes[k];
        nd.Vspill = s[m++];
        nd.etamax = s[m++];
        nd.qin = s[m++];

        if(cell[k]>=0)
        nd.eta = eta[cell[k]];
    }

    for(link &lk : links)
    {
        lk.shut = s[m++]>0.5;
        lk.Q = s[m++];
        lk.u = s[m++];
        lk.Qmax = s[m++];
    }
    return true;
}

double hydro_sewer::pipe_depth(int l, double s) const
{
    const int f0 = lf0[l], M = lf1[l]-lf0[l]+1;
    const double p = std::max(0.0,std::min(1.0,s))*M;
    const int m = std::min((int)p,M-1);
    const face &f = faces[f0+m];
    const double ha = std::max(head(f.a)-f.za,0.0), hb = std::max(head(f.b)-f.zb,0.0);

    return ha + (hb-ha)*(p-m);
}

// V1 - V2 of a head point, both convex: the widths W1 and W2 never decrease with the head
void hydro_sewer::volume_parts(int i, double e, double &V1, double &W1, double &V2, double &W2) const
{
    V1 = W1 = V2 = W2 = 0.0;

    for(const piece &p : parts[i])
    {
        double a1,w1,a2,w2;
        links[p.sec].sec.split(e-p.z,a1,w1,a2,w2);
        V1 += p.len*a1;
        W1 += p.len*w1;
        V2 += p.len*a2;
        W2 += p.len*w2;
    }

    if(nid[i]<0 || e<bed[i])
    return;

    const node &nd = nodes[nid[i]];
    const double h = e-nd.z;

    if(nd.type==JUNCTION || nd.type==SURFACE)
    {
        V1 += nd.A*h;
        W1 += nd.A;
    }

    else
    {
        // storage: the area piecewise linear in the depth, constant above the last one
        double up = nd.sa[0], down = 0.0;

        for(size_t m=1;m<nd.sh.size() && nd.sh[m-1]<h;++m)
        {
            const double len = nd.sh[m]-nd.sh[m-1], s = std::min(h,nd.sh[m])-nd.sh[m-1];
            const double k = (nd.sa[m]-nd.sa[m-1])/len, ku = std::max(k,0.0), kd = std::max(-k,0.0);

            V1 += (up + 0.5*ku*s)*s;
            V2 += (down + 0.5*kd*s)*s;
            up += ku*s;
            down += kd*s;
        }

        const double top = std::max(h-nd.sh.back(),0.0);
        V1 += up*top;
        V2 += down*top;
        W1 += up;
        W2 += down;
    }

    if(e>nd.ground && nd.type!=SURFACE)
    {
        const double a = nd.pond>0.0 ? nd.pond : aspill;
        V1 += a*(e-nd.ground);
        W1 += a;
    }
}

double hydro_sewer::volume_at(int i, double e) const
{
    double V1,W1,V2,W2;
    volume_parts(i,e,V1,W1,V2,W2);
    return V1-V2;
}

void hydro_sewer::step(double dt)
{
    const int m = std::max(1,(int)std::ceil(dt/dtmax - 1.0e-9));

    for(node &nd : nodes)
    nd.qin = 0.0;

    for(int k=0;k<m;++k)
    advance(dt/m,0);

    if(dt>0.0)
    for(node &nd : nodes)
    nd.qin /= dt;
}

// a step whose iteration does not converge is taken again in two halves
void hydro_sewer::advance(double dt, int level)
{
    if(substep(dt,level>=8))
    return;

    ++halved;
    advance(0.5*dt,level+1);
    advance(0.5*dt,level+1);
}

// weir and orifice: no inertia, linear in the heads with the coefficient of the old heads
void hydro_sewer::coefficients_structure(face &f)
{
    const link &lk = links[f.l];
    double ea = head(f.a), eb = head(f.b);
    const bool back = eb>ea;

    f.th = 1.0;
    f.A = f.qo = f.c0 = f.ca = f.cb = 0.0;

    if(back)
    std::swap(ea,eb);

    const double z = lk.za, hu = ea-z, hd = std::max(eb-z,0.0);

    if(hu<=dry || (back && lk.gate))
    return;

    // Q = K (up - low), low: the water below or the crest
    double K, low;
    bool drowned = false;

    if(lk.type==WEIR || hu<lk.sec.H)
    {
        // weir, also an orifice whose opening is not submerged (the same discharge as the orifice at hu = H)
        double q = lk.type==WEIR ? lk.cd*lk.width*std::pow(hu,1.5)
                 : lk.cd*lk.sec.area(lk.sec.H)*std::sqrt(g*lk.sec.H)*std::pow(hu/lk.sec.H,1.5);

        low = z;

        if(hd>0.0)
        {
            // Villemonte
            q *= std::pow(std::max(1.0-std::pow(hd/hu,1.5),0.0),0.385);
            drowned = true;
            low = eb;
        }

        K = q/std::max(ea-low,0.02*hu);
    }

    else
    {
        const double zc = z + 0.5*lk.sec.H;

        drowned = eb>zc;
        low = drowned ? eb : zc;
        K = lk.cd*lk.sec.area(lk.sec.H)*std::sqrt(2.0*g/std::max(ea-low,0.01*lk.sec.H));
    }

    // from a: Q = K ea - K low; back: Q = -(K eb - K low)
    if(drowned)
    f.ca = f.cb = K;

    else
    if(!back)
    {
        f.ca = K;
        f.c0 = -K*low;
    }

    else
    {
        f.cb = K;
        f.c0 = K*low;
    }
}

// gully or manhole: the smaller of the weir over the rim and the orifice, a is the surface
void hydro_sewer::coefficients_opening(face &f)
{
    link &lk = links[f.l];
    double up = head(f.a), low = head(f.b);

    f.th = 1.0;
    f.A = f.qo = f.c0 = f.ca = f.cb = 0.0;

    // a closed lid holds until the pressure under it lifts it
    if(lk.shut && low-std::max(up,lk.za)>lk.lid)
    lk.shut = false;

    if(lk.shut || lk.area<=0.0)
    return;

    const bool back = low>up;

    if(back)
    std::swap(up,low);

    const double h = up-lk.za;

    if(h<=dry)
    return;

    const bool drowned = low>lk.za;
    const double base = drowned ? low : lk.za, dh = std::max(up-base,0.02*h);
    double qw = 2.0/3.0*lk.cw*lk.width*std::sqrt(2.0*g*h)*h;

    if(drowned)
    qw *= std::pow(std::max(1.0-std::pow((low-lk.za)/h,1.5),0.03),0.385);

    // Q = K (up - base)
    const double K = std::min(qw,lk.cd*lk.area*std::sqrt(2.0*g*dh))/dh;

    if(drowned)
    f.ca = f.cb = K;

    else
    if(!back)
    {
        f.ca = K;
        f.c0 = -K*base;
    }

    else
    {
        f.cb = K;
        f.c0 = K*base;
    }
}

// pipe: Q = c0 + ca eta_a - cb eta_b from the momentum at the face
void hydro_sewer::coefficients(face &f, double dt)
{
    const link &lk = links[f.l];
    const double ea = head(f.a), eb = head(f.b);
    const double sill = std::max(f.za,f.zb);

    f.th = 1.0;
    f.A = f.qo = f.c0 = f.ca = f.cb = 0.0;

    // donor: by the velocity, at rest or with a dry donor by the heads
    int s = f.u>1.0e-6 ? 1 : (f.u<-1.0e-6 ? -1 : 0);

    if(s==0 || (s>0 ? ea : eb)<=sill+dry)
    {
        s = ea>=eb ? 1 : -1;
        f.u = 0.0;
    }

    const double ed = s>0 ? ea : eb, er = s>0 ? eb : ea;
    const double zr = s>0 ? f.zb : f.za;
    const bool rnode = s>0 ? f.nb : f.na;
    const int d = s>0 ? f.a : f.b, rc = s>0 ? f.b : f.a;
    const int fp = s>0 ? f.fa : f.fb;           // the face behind the donor
    // a pipe that ends at the surface takes in at most the depth of the water there
    const double h = surface(d) ? std::min(ed-sill,ed-bed[d]) : ed-sill;

    if(h<=dry)
    {
        f.u = 0.0;
        return;
    }

    const double u = s*f.u;                     // >= 0

    // the velocity behind the face: in the pipe, or what a junction hands on from its inflows
    const int kd = fp<0 ? (d>=0 ? nid[d] : -1-d) : -1;
    double ub = 0.0;

    if(fp>=0)
    ub = std::max(s*faces[fp].u,0.0);

    else
    if(nodes[kd].type==JUNCTION && qmom[kd]>0.0)
    ub = mom[kd]/qmom[kd];

    // end of the pipe in a node: free fall when the node is lower than the critical depth of the energy head there;
    // supercritical flow keeps its depth
    double y = h, keep = 0.0;
    bool fall = false;

    if(rnode && er-zr<h)
    {
        const bool normal = rc<0 && nodes[-1-rc].stage==NORMAL;

        keep = normal ? rmax : std::min(rmax,lk.sec.critical(h+0.5*ub*ub/g)/h);
        fall = er-zr<keep*h;
        y = std::min(h,std::max(normal ? h : std::min(h,lk.sec.critical(h+0.5*ub*ub/g)),er-zr));
    }

    const double A = lk.sec.area(y);
    const double R = lk.sec.hydraulic_radius(y);

    // advection: c (u_behind - u)
    double c = 0.0;

    if(fp>=0)
    {
        const double qb = 0.5*s*(faces[fp].Q + f.Q);
        const double Ad = lk.sec.area(ed-(s>0?f.za:f.zb)), Ar = lk.sec.area(er-zr);

        if(qb>0.0)
        c = dt*qb/(std::max(0.5*(Ad+Ar),0.5*A)*f.dx);
    }

    else
    if(velocity_head)
    c = u>ub ? 0.5*dt*(u+ub)/f.dx : dt*u/f.dx;          // into the pipe: energy head kept where the flow speeds up

    const double den = 1.0 + c + dt*g*lk.n*lk.n*u/std::pow(R,4.0/3.0) + 0.5*dt*f.k*u/f.dx;

    // the donor would be dry after a step at the old velocity: theta = 1
    if(!fall && d>=0 && V[d]>4.0*dt*A*u)
    f.th = theta;

    const double kap = A*g*dt/(f.dx*den);
    const double drive = fall ? ed-zr-keep*h : ed-er;       // head difference in the flow direction, old heads
    double q0 = A*(u + c*ub)/den + kap*(1.0-f.th)*drive;    // in the flow direction, without the implicit heads

    f.A = A;
    f.qo = A*f.u;

    // a steep pipe takes from its node at most the critical discharge of the energy head there (inlet control)
    if(velocity_head && kd>=0)
    {
        const double E = h + 0.5*ub*ub/g, yc = lk.sec.critical(E);
        const double qc = lk.sec.area(yc)*std::sqrt(2.0*g*(E-yc));

        if(yc<lk.sec.H*(1.0-1.0e-6) && q0+kap*f.th*drive>qc)
        {
            f.th = 1.0;
            (s>0 ? f.ca : f.cb) = qc/h;
            f.c0 = -s*qc/h*sill;
            return;
        }
    }

    const double ki = kap*f.th;

    if(fall)
    {
        // drive = (1-keep) ed + keep sill - zr
        q0 += ki*(keep*sill - zr);
        (s>0 ? f.ca : f.cb) = ki*(1.0-keep);
    }

    else
    f.ca = f.cb = ki;

    f.c0 = s*q0;
}

// a head point without exchange with its neighbours: V(eta) = b
void hydro_sewer::alone(int i)
{
    if(std::fabs(rhs[i]-volume_at(i,eta[i]))<=tol)
    {
        x[i] = eta[i];
        return;
    }

    if(rhs[i]<=0.0)
    {
        x[i] = bed[i];
        return;
    }

    double a = bed[i], b = bed[i]+1.0;

    while(volume_at(i,b)<rhs[i] && b<bed[i]+1.0e6)
    b = bed[i] + 2.0*(b-bed[i]);

    for(int k=0;k<200 && b-a>1.0e-15*(1.0+std::fabs(b));++k)
    {
        const double m = 0.5*(a+b);
        (volume_at(i,m)<rhs[i] ? a : b) = m;
    }
    x[i] = 0.5*(a+b);
}

// V(x) + T x = b, x holds the first guess. nest: the nested iteration, converges from any state
bool hydro_sewer::newton(bool nest)
{
    double V1,W1,V2,W2;
    std::vector<double> v2, w2, xo;

    // r = b - T x - V, V given by its parts below
    auto exchange = [&]()
    {
        r = rhs;

        for(const face &f : faces)
        {
            double q = 0.0;

            if(f.a>=0) q += f.ca*x[f.a];
            if(f.b>=0) q -= f.cb*x[f.b];

            q *= dts*f.th;

            if(f.a>=0) r[f.a] -= q;
            if(f.b>=0) r[f.b] += q;
        }
    };

    if(!nest)
    {
        for(int it=0;it<12;++it)
        {
            double big = 0.0;
            exchange();
            lu.restore();

            for(int i=0;i<n;++i)
            {
                if(solo[i])
                {
                    lu.add_diag(i,1.0);
                    r[i] = 0.0;
                    continue;
                }
                volume_parts(i,x[i],V1,W1,V2,W2);
                r[i] -= V1-V2;
                big = std::isfinite(r[i]) ? std::max(big,std::fabs(r[i])) : HUGE_VAL;
                lu.add_diag(i,std::max(W1-W2,wmin+1.0e-6*Td[i])+Td[i]);
            }

            worst_newton = std::max(worst_newton,it);

            if(big<=tol)
            return true;

            if(!std::isfinite(big))
            return false;

            lu.solve(r);
            ++solves;

            for(int i=0;i<n;++i)
            x[i] += r[i];
        }
        return false;
    }

    // outer iteration from below on V2, inner iteration from above on V1
    ++nested;
    v2.resize(n);
    w2.resize(n);
    std::vector<double> top(n);

    for(int i=0;i<n;++i)
    if(!solo[i])
    {
        x[i] = bed[i];
        top[i] = nid[i]>=0 ? std::max(bed[i],std::min(nodes[nid[i]].ground,bed[i]+1.0e3)) + 1.0e-3 : bed[i];

        for(const piece &p : parts[i])
        top[i] = std::max(top[i],p.z + links[p.sec].sec.full_width_depth() + 1.0e-6);

        if(nid[i]>=0 && nodes[nid[i]].type==STORAGE)
        top[i] = std::max(top[i],bed[i]+nodes[nid[i]].sh.back());
    }

    for(int o=0;o<100;++o)
    {
        for(int i=0;i<n;++i)
        {
            volume_parts(i,x[i],V1,W1,V2,W2);
            v2[i] = V2;
            w2[i] = W2;
        }
        xo = x;

        for(int i=0;i<n;++i)
        if(!solo[i])
        x[i] = std::max(x[i],top[i]);

        for(int it=0;it<100;++it)
        {
            double big = 0.0;
            exchange();
            lu.restore();

            for(int i=0;i<n;++i)
            {
                if(solo[i])
                {
                    lu.add_diag(i,1.0);
                    r[i] = 0.0;
                    continue;
                }
                volume_parts(i,x[i],V1,W1,V2,W2);
                r[i] -= V1 - v2[i] - w2[i]*(x[i]-xo[i]);
                big = std::isfinite(r[i]) ? std::max(big,std::fabs(r[i])) : HUGE_VAL;
                lu.add_diag(i,std::max(W1-w2[i],wmin+1.0e-6*Td[i])+Td[i]);
            }

            if(big<=0.5*tol)
            break;

            if(!std::isfinite(big))
            return false;

            lu.solve(r);
            ++solves;

            for(int i=0;i<n;++i)
            x[i] += r[i];
        }

        double big = 0.0;
        exchange();

        for(int i=0;i<n;++i)
        if(!solo[i])
        big = std::max(big,std::fabs(r[i]-volume_at(i,x[i])));

        if(big<=tol)
        return true;
    }
    return false;
}

// last: the step is taken whatever the residual, false: nothing has changed
bool hydro_sewer::substep(double dt, bool last)
{
    dts = dt;
    const double tm = t + 0.5*dt;

    // outfalls: the level outside, a flap gate shuts it out
    for(node &nd : nodes)
    if(nd.type==OUTFALL)
    {
        nd.eta = nd.stage==FIXED ? nd.level : (nd.stage==SERIES ? table[nd.tser].at(t+dt) : -1.0e10);
        nd.etamax = std::max(nd.etamax,nd.eta);
    }

    // inflows of the nodes, momentum they receive from their pipes
    std::fill(mom.begin(),mom.end(),0.0);
    std::fill(qmom.begin(),qmom.end(),0.0);
    std::vector<double> q(nodes.size(),0.0);

    for(size_t k=0;k<nodes.size();++k)
    if(cell[k]>=0)
    {
        const node &nd = nodes[k];
        q[k] = nd.q + nd.qbase + (nd.qser>=0 ? nd.qfac*table[nd.qser].at(tm) : 0.0);
        q[k] = std::max(q[k],-V[cell[k]]/dt);
        qmom[k] = std::max(q[k],0.0);
    }

    for(const face &f : faces)
    {
        if(links[f.l].type!=PIPE)
        {
            // no momentum along the pipes from a weir, an orifice or the surface
            if(f.Q>0.0)
            qmom[links[f.l].b] += f.Q;

            else
            qmom[links[f.l].a] -= f.Q;

            continue;
        }

        if(f.nb && f.Q>0.0)
        {
            mom[links[f.l].b] += f.Q*f.u;
            qmom[links[f.l].b] += f.Q;
        }

        if(f.na && f.Q<0.0)
        {
            mom[links[f.l].a] += f.Q*f.u;
            qmom[links[f.l].a] -= f.Q;
        }
    }

    for(face &f : faces)
    {
        if(links[f.l].type==PIPE)
        coefficients(f,dt);

        else
        if(links[f.l].type==OPENING)
        coefficients_opening(f);

        else
        coefficients_structure(f);

        // the head of an outfall is known
        if(f.a<0 && f.ca!=0.0)
        {
            f.c0 += f.ca*nodes[-1-f.a].eta;
            f.ca = 0.0;
        }

        if(f.b<0 && f.cb!=0.0)
        {
            f.c0 -= f.cb*nodes[-1-f.b].eta;
            f.cb = 0.0;
        }
    }

    // the system; a gate that would pass water backwards shuts and the system is solved again
    std::vector<double> qn(faces.size(),0.0);

    for(int pass=0;pass<20;++pass)
    {
        for(int i=0;i<n;++i)
        {
            Td[i] = 0.0;
            solo[i] = 1;
            rhs[i] = V[i] + (nid[i]>=0 ? dt*q[nid[i]] : 0.0);
        }

        for(const face &f : faces)
        {
            const double e = dt*(f.th*f.c0 + (1.0-f.th)*f.qo);

            if(f.a>=0)
            {
                Td[f.a] += dt*f.th*f.ca;
                rhs[f.a] -= e;
            }

            if(f.b>=0)
            {
                Td[f.b] += dt*f.th*f.cb;
                rhs[f.b] += e;
            }

            // a node below a free fall has no term in Td, but its inflow depends on the head above
            if(f.ca!=0.0 || f.cb!=0.0)
            {
                if(f.a>=0) solo[f.a] = 0;
                if(f.b>=0) solo[f.b] = 0;
            }
        }

        for(int i=0;i<n;++i)
        {
            x[i] = eta[i];

            if(solo[i])
            alone(i);

            else
            if(Td[i]==0.0)
            x[i] = std::max(eta[i],bed[i]+0.01);
        }

        lu.clear();

        for(const face &f : faces)
        if(f.edge>=0)
        {
            lu.add(f.edge,f.a,-dt*f.th*f.cb);
            lu.add(f.edge,f.b,-dt*f.th*f.ca);
        }
        lu.keep();

        if(!newton(false) && !newton(true))
        {
            if(!last)
            return false;

            converged = false;
        }

        bool again = false;

        for(size_t k=0;k<faces.size();++k)
        {
            face &f = faces[k];
            const link &lk = links[f.l];

            qn[k] = f.c0 + (f.a>=0 ? f.ca*x[f.a] : 0.0) - (f.b>=0 ? f.cb*x[f.b] : 0.0);

            const bool ga = f.nb && (lk.gate || (nodes[lk.b].type==OUTFALL && nodes[lk.b].gate));
            const bool gb = f.na && nodes[lk.a].type==OUTFALL && nodes[lk.a].gate;

            if((ga && qn[k]<0.0) || (gb && qn[k]>0.0))
            {
                f.c0 = f.ca = f.cb = f.qo = 0.0;
                f.u = 0.0;
                qn[k] = 0.0;
                again = true;
            }
        }

        if(!again)
        break;
    }

    // discharges, volumes from the discharges: the mass is conserved whatever the residual of the iteration
    for(size_t k=0;k<nodes.size();++k)
    if(cell[k]>=0 && nodes[k].type!=SURFACE)
    {
        V[cell[k]] += dt*q[k];
        Vin += dt*q[k];
        nodes[k].qin += dt*q[k];
    }

    for(size_t k=0;k<faces.size();++k)
    {
        face &f = faces[k];
        const double Q = f.th*qn[k] + (1.0-f.th)*f.qo;

        f.u = f.A>0.0 ? qn[k]/f.A : 0.0;
        f.Q = Q;

        // from and to the surface
        if(surface(f.a) && !surface(f.b))
        Vsurf += dt*Q;

        if(surface(f.b) && !surface(f.a))
        Vsurf -= dt*Q;

        if(f.a>=0)
        V[f.a] -= dt*Q;

        else
        {
            Vout -= dt*Q;
            nodes[-1-f.a].qin -= dt*Q;
        }

        if(f.b>=0)
        V[f.b] += dt*Q;

        else
        {
            Vout += dt*Q;
            nodes[-1-f.b].qin += dt*Q;
        }
    }

    for(int i=0;i<n;++i)
    {
        eta[i] = std::max(x[i],bed[i]);

        const int k = nid[i];

        if(k<0)
        continue;

        node &nd = nodes[k];
        nd.etamax = std::max(nd.etamax,eta[i]);

        // water above the ground of a node without a pond leaves the network
        if(nd.type!=SURFACE && nd.pond<=0.0 && eta[i]>nd.ground)
        {
            const double s = std::max(V[i]-volume_at(i,nd.ground),0.0);
            V[i] -= s;
            nd.Vspill += s;
            Vspill += s;
            eta[i] = nd.ground;
        }
        nd.eta = eta[i];
    }

    for(size_t l=0;l<links.size();++l)
    {
        const face &f = faces[(lf0[l]+lf1[l])/2];
        links[l].Q = f.Q;
        links[l].u = f.u;
        links[l].Qmax = std::fabs(f.Q)>std::fabs(links[l].Qmax) ? f.Q : links[l].Qmax;
    }

    t += dt;
    return true;
}
