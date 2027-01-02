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

#include"hydro_sewer.h"
#include<algorithm>
#include<cmath>

namespace
{
const double dry = 1.0e-5;                      // depth without flow [m]
const double tol = 1.0e-10;                     // residual of the continuity of a head point [m3]
const double wmin = 1.0e-10;                    // smallest width in the Newton matrix: regular when a group of heads has none [m2]
const double aspill = 1000.0;                   // plan area above the ground of a node without a pond [m2]
const double ramp = 0.01;                       // an outlet reaches the discharge of its rating curve at this head [m]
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
            bool ok = lk.cx.size()==lk.cy.size() && (lk.type!=PUMP || lk.law==ALL || !lk.cx.empty());

            for(size_t m=0;ok && m<lk.cx.size();++m)
            ok = lk.cy[m]>=0.0 && (m==0 || lk.cx[m]>=lk.cx[m-1]);

            if(lk.type==PUMP && a<0)
            {
                error = "pump '" + lk.id + "': it cannot take water from an outfall";
                return false;
            }

            if(!ok && (lk.type==PUMP || lk.type==OUTLET))
            {
                error = "link '" + lk.id + "': its curve needs increasing values and discharges >= 0";
                return false;
            }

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

        const int M = std::max(1,(int)std::ceil(lk.L/(lk.distant ? std::max(dx,50.0) : dx) - 1.0e-9));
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

    for(link &lk : links)
    {
        lk.target = lk.setting;
        lk.tset = t;
    }

    switched = 0;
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
        s.push_back(lk.setting);
        s.push_back(lk.target);
        s.push_back(lk.tset);
        s.push_back(lk.caught);
        s.push_back(lk.passed);
        s.push_back(lk.tfull);
        s.push_back(lk.back);
    }
}

bool hydro_sewer::set_state(const std::vector<double> &s)
{
    if(s.size()!=10+2*(size_t)n+2*faces.size()+3*nodes.size()+11*links.size() || s[6]!=n || s[7]!=(double)faces.size()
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
        lk.setting = s[m++];
        lk.target = s[m++];
        lk.tset = s[m++];
        lk.caught = s[m++];
        lk.passed = s[m++];
        lk.tfull = s[m++];
        lk.back = s[m++];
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

double hydro_sewer::full_discharge(int l) const
{
    const link &lk = links[l];

    if(lk.type!=PIPE || lk.za==lk.zb)
    return 0.0;

    return lk.sec.area(lk.sec.H)*std::pow(lk.sec.hydraulic_radius(lk.sec.H),2.0/3.0)*std::sqrt(std::fabs(lk.za-lk.zb)/lk.L)/lk.n;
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

    if(nid[i]>=0)
    node_parts(nid[i],e,V1,W1,V2,W2);
}

// the shaft, basin or surface cells of a node and the pond on its ground, added to the parts
void hydro_sewer::node_parts(int k, double e, double &V1, double &W1, double &V2, double &W2) const
{
    const node &nd = nodes[k];
    const double h = e-nd.z;

    if(h<0.0)
    return;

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

double hydro_sewer::node_volume(int k) const
{
    double V1 = 0.0, W1 = 0.0, V2 = 0.0, W2 = 0.0;
    node_parts(k,nodes[k].eta,V1,W1,V2,W2);
    return V1-V2;
}

void hydro_sewer::step(double dt)
{
    const int m = std::max(1,(int)std::ceil(dt/dtmax - 1.0e-9));

    for(node &nd : nodes)
    nd.qin = 0.0;

    for(link &lk : links)
    lk.vol = 0.0;

    for(int k=0;k<m;++k)
    {
        settings(dt/m);
        advance(dt/m,0);
    }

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
    const double H = lk.type==ORIFICE ? lk.sec.H*lk.setting : lk.sec.H;     // of the opening

    if(hu<=dry || (back && lk.gate) || (lk.type==ORIFICE && H<=0.0))
    return;

    // Q = K (up - low), low: the water below or the crest
    double K, low;
    bool drowned = false;

    if(hu<H || (lk.type==WEIR && lk.top!=SUBMERGED))
    {
        // weir, also an orifice whose opening is not submerged (the same discharge as the orifice at hu = H)
        double q = lk.type==WEIR ? lk.cd*lk.width*std::pow(lk.top==CAPPED ? std::min(hu,H) : hu,1.5)
                 : lk.cd*lk.sec.area(H)*std::sqrt(g*H)*std::pow(hu/H,1.5);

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
        // orifice, for a weir with the discharge of the weir at hu = H
        const double zc = z + 0.5*H;
        const double c = lk.type==WEIR ? lk.cd*lk.width*H*std::sqrt(2.0) : lk.cd*lk.sec.area(H)*std::sqrt(2.0*g);

        drowned = eb>zc;
        low = drowned ? eb : zc;
        K = c/std::sqrt(std::max(ea-low,0.01*H));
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

// pump and outlet: discharge at the heads ea and eb, > 0 from a to b, and its slope k >= 0 with ea and with -eb. most: the largest
// discharge of the curve between these heads and ea1, eb1
double hydro_sewer::device(const link &lk, double ea, double eb, double &k, double *most, double ea1, double eb1) const
{
    k = 0.0;

    // piecewise linear, constant beyond the ends
    auto curve = [&](double xx, double &slope)
    {
        slope = 0.0;

        if(lk.cx.empty())
        {
            const double q = lk.cd*std::pow(xx,lk.cw);
            slope = xx>0.0 ? lk.cw*q/xx : 0.0;
            return q;
        }

        if(xx<=lk.cx.front())
        return lk.cy.front();

        if(xx>=lk.cx.back())
        return lk.cy.back();

        const size_t m = std::upper_bound(lk.cx.begin(),lk.cx.end(),xx) - lk.cx.begin();
        slope = (lk.cy[m]-lk.cy[m-1])/(lk.cx[m]-lk.cx[m-1]);
        return lk.cy[m-1] + slope*(xx-lk.cx[m-1]);
    };

    // the largest value of the curve between two arguments
    auto largest = [&](double x0, double x1)
    {
        double sl;

        if(x0>x1)
        std::swap(x0,x1);

        double v = std::max(curve(x0,sl),curve(x1,sl));

        for(size_t m=0;m<lk.cx.size();++m)
        if(lk.cx[m]>x0 && lk.cx[m]<x1)
        v = std::max(v,lk.cy[m]);

        return v;
    };

    if(lk.setting<=0.0)
    return 0.0;

    double sl;

    if(lk.type==PUMP)
    {
        const double z = nodes[lk.a].z, s = lk.setting;    // an empty node: substep() leaves the pump what arrives

        // steps: the value of the first point above the argument
        if(lk.law==VOLUME_STEP || lk.law==DEPTH_STEP)
        {
            const double xx = lk.law==VOLUME_STEP ? node_volume(lk.a) : ea-z;
            const size_t m = std::upper_bound(lk.cx.begin(),lk.cx.end(),xx) - lk.cx.begin();
            const double q = s*lk.cy[std::min(m,lk.cy.size()-1)];

            if(most)
            *most = q;

            return q;
        }

        // the head at the speed s: H/s2, the discharge s Q
        if(lk.law==LIFT)
        {
            const double q = s*curve(std::max(eb-ea,0.0)/(s*s),sl);
            k = eb>ea ? std::max(-sl,0.0)/s : 0.0;

            if(most)
            *most = s*largest(std::max(eb-ea,0.0)/(s*s),std::max(eb1-ea1,0.0)/(s*s));

            return q;
        }

        const double q = s*curve(ea-z,sl);
        k = s*std::max(sl,0.0);

        if(most)
        *most = s*largest(ea-z,ea1-z);

        return q;
    }

    // outlet: the curve from its head on, below the ramp a part of it, so that it closes with the head
    auto rating = [&](double ha, double hb)
    {
        return std::max(ha,hb) - std::max(lk.law==HEAD ? std::min(ha,hb) : -1.0e10,lk.za);
    };

    const double h = rating(ea,eb), dir = ea>=eb ? 1.0 : -1.0;

    if(h<=dry || (dir<0.0 && lk.gate))
    return 0.0;

    const double q = curve(h,sl), r = std::min(h/ramp,1.0);
    k = lk.setting*(r*std::max(sl,0.0) + (h<ramp ? q/ramp : 0.0));

    if(most)
    *most = lk.setting*largest(h,std::max(rating(ea1,eb1),0.0));

    return dir*lk.setting*r*q;
}

void hydro_sewer::coefficients_device(face &f)
{
    const link &lk = links[f.l];
    const double ea = head(f.a), eb = head(f.b);
    double k;

    f.th = 1.0;
    f.A = f.qo = f.c0 = f.ca = f.cb = 0.0;

    // all that arrives: the limit of substep() leaves the water of the node
    f.q0 = lk.type==PUMP && lk.law==ALL ? (lk.setting>0.0 ? 1.0e10 : 0.0) : device(lk,ea,eb,k);

    if(f.q0==0.0 || lk.law==ALL)
    {
        f.c0 = f.q0;
        return;
    }

    // Q = q0 + k (change of the head that drives it)
    f.c0 = f.q0;

    if(k<=0.0)
    return;

    const bool both = lk.type==PUMP ? lk.law==LIFT : (lk.law==HEAD && std::min(ea,eb)>lk.za);

    if(both || f.q0>0.0)
    {
        f.ca = k;
        f.c0 -= k*ea;
    }

    if(both || f.q0<0.0)
    {
        f.cb = k;
        f.c0 += k*eb;
    }
}

double hydro_sewer::free_share(const link &lk)
{
    return lk.plate>0.0 ? lk.least + (1.0-lk.least)*std::exp(-lk.caught/lk.plate) : 1.0;
}

void hydro_sewer::catch_leaves(int l, double area)
{
    link &lk = links[l];
    const double k = lk.plate>0.0 ? lk.keep : 0.0;
    lk.caught += k*area;
    lk.passed += (1.0-k)*area;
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

    const double open = free_share(lk);
    const bool drowned = low>lk.za;
    const double base = drowned ? low : lk.za, dh = std::max(up-base,0.02*h);
    double qw = 2.0/3.0*lk.cw*open*lk.width*std::sqrt(2.0*g*h)*h;

    if(drowned)
    qw *= std::pow(std::max(1.0-std::pow((low-lk.za)/h,1.5),0.03),0.385);

    // Q = K (up - base)
    const double K = std::min(qw,lk.cd*open*lk.area*std::sqrt(2.0*g*dh))/dh;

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

// free fall at the end of a pipe with subcritical flow: a critical section, its energy head and the losses of the last segment add
// up to the energy head there. Linear in the head of the donor, with the true slope: a full pipe has no storage behind it, the
// discharge has to follow the head within the step. false: supercritical or full to the end
bool hydro_sewer::control(face &f, int s, double ed, double ub)
{
    const link &lk = links[f.l];
    const double sill = std::max(f.za,f.zb), h = ed-sill;
    const double hd = ed-(s>0 ? f.za : f.zb), E = ed-(s>0 ? f.zb : f.za) + 0.5*ub*ub/g;
    const double top = std::min(h,0.95*lk.sec.H);

    if(h<=dry)
    return false;

    // friction over the segment by Simpson's rule, the depth linear between hd and y
    const double c = f.dx*lk.n*lk.n/6.0;
    auto conveyance = [&](double y)
    {
        const double A = lk.sec.area(y);
        return 1.0/(A*A*std::pow(lk.sec.hydraulic_radius(y),4.0/3.0));
    };
    const double cd = c*conveyance(hd);

    // energy head that the critical depth y needs, its discharge
    double Q = 0.0;
    auto need = [&](double y)
    {
        const double A = lk.sec.area(y), Q2 = g*A*A*A/lk.sec.width(y);
        Q = std::sqrt(Q2);
        return y + 0.5*Q2/(g*A*A)*(1.0+f.k) + Q2*(cd + 4.0*c*conveyance(0.5*(hd+y)) + c*conveyance(y));
    };

    double lo = 1.0e-3*h, hi = top;
    double dl = need(lo)-E, dh = need(hi)-E;

    if(dl>=0.0 || dh<=0.0)
    return false;

    double y = lo, d = dl;

    for(int k=0;k<30 && std::fabs(d)>1.0e-6*h;++k)
    {
        y = (lo*dh-hi*dl)/(dh-dl);
        d = need(y)-E;

        // the end that stays loses half of its weight
        if(d<0.0)
        {
            lo = y;
            dl = d;
            dh *= 0.5;
        }

        else
        {
            hi = y;
            dh = d;
            dl *= 0.5;
        }
    }

    const double y1 = 0.999*y, e1 = need(y1), q1 = Q, e0 = need(y), q0 = Q;
    const double k = std::max((q0-q1)/(e0-e1),q0/h);        // not below the secant: nothing flows from under the sill

    f.th = 1.0;
    f.A = lk.sec.area(y);
    f.qo = f.A*f.u;
    f.ca = f.cb = 0.0;
    (s>0 ? f.ca : f.cb) = k;
    f.c0 = s*(q0 - k*ed);
    f.way = s;
    f.ub = ub;
    return true;
}

// pipe: Q = c0 + ca eta_a - cb eta_b from the momentum at the face
void hydro_sewer::coefficients(face &f, double dt)
{
    const link &lk = links[f.l];
    const double ea = head(f.a), eb = head(f.b);
    const double sill = std::max(f.za,f.zb);

    f.th = 1.0;
    f.A = f.qo = f.c0 = f.ca = f.cb = 0.0;
    f.way = 0;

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

    // subcritical flow to a free fall. Not through the momentum of the face: below a full pipe its area would follow the head a
    // step late and the outflow would pulse
    if(fall && (rc>=0 || nodes[-1-rc].stage!=NORMAL) && control(f,s,ed,ub))
    {
        // not more than the node lets in
        if(velocity_head && kd>=0)
        {
            const double E = h + 0.5*ub*ub/g, yi = lk.sec.critical(E);
            const double qi = lk.sec.area(yi)*std::sqrt(2.0*g*std::max(E-yi,0.0));

            if(s*f.c0+(s>0 ? f.ca : f.cb)*ed>qi)
            {
                (s>0 ? f.ca : f.cb) = qi/h;
                f.c0 = -s*qi/h*sill;
                f.way = 0;
            }
        }
        return;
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

// a head point whose head acts on no discharge: V(x) = b. Newton iteration kept inside an interval that holds the solution
void hydro_sewer::alone(int i, double b)
{
    if(std::fabs(b-volume_at(i,eta[i]))<=tol)
    {
        x[i] = eta[i];
        return;
    }

    if(b<=0.0)
    {
        x[i] = bed[i];
        return;
    }

    double lo = bed[i], hi = bed[i]+1.0;

    while(volume_at(i,hi)<b && hi<bed[i]+1.0e6)
    hi = bed[i] + 2.0*(hi-bed[i]);

    double e = eta[i]>lo && eta[i]<hi ? eta[i] : 0.5*(lo+hi);

    for(int k=0;k<200 && hi-lo>1.0e-15*(1.0+std::fabs(hi));++k)
    {
        double V1,W1,V2,W2;
        volume_parts(i,e,V1,W1,V2,W2);
        const double d = b-(V1-V2);

        if(std::fabs(d)<=1.0e-4*tol)
        break;

        (d>0.0 ? lo : hi) = e;
        e = W1>W2 ? e + d/(W1-W2) : lo;

        // the bisection where Newton leaves the interval, and now and then: it may creep along one side
        if(!(e>lo && e<hi) || k%8==7)
        e = 0.5*(lo+hi);
    }
    x[i] = e;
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

    // what the residual cannot resolve: a basin of a hectare, heads far above zero
    auto round_off = [&](int i, double W)
    {
        return 1.0e-15*(W+Td[i])*(std::fabs(bed[i])+100.0);
    };

    // the diagonal. A head at or below the bed that water lifts above it: there is no width at the bed to divide by, a small
    // residual would throw the head up by metres. The secant to the depth that holds the water instead
    auto diagonal = [&](int i, double W)
    {
        const double low = bed[i]-x[i], D = std::max(W,wmin+1.0e-6*Td[i])+Td[i];
        const double rest = r[i]-Td[i]*low;

        if(low<0.0 || rest<=0.0)
        return D;

        double d = 1.0e-8;

        while(d<1.0 && volume_at(i,bed[i]+d)<rest)
        d *= 3.0;

        return std::max(D,r[i]/(low + rest/(Td[i]+rest/d)));
    };

    if(!nest)
    {
        // the same few states in turn at a point (a pipe that fills and empties, a kink of its width): from the seventh round on
        // its step is halved whenever it turns back, and grows again where it does not
        std::vector<double> before, part;

        for(int it=0;it<40;++it)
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
                big = std::isfinite(r[i]) ? std::max(big,std::fabs(r[i])-round_off(i,W1+W2)) : HUGE_VAL;
                lu.add_diag(i,diagonal(i,W1-W2));
            }

            worst_newton = std::max(worst_newton,it);

            if(big<=tol)
            return true;

            if(!std::isfinite(big))
            return false;

            lu.solve(r);
            ++solves;

            if(it>=6)
            for(int i=0;i<n;++i)
            if(!solo[i])
            {
                part[i] = r[i]*before[i]<0.0 ? 0.5*part[i] : std::min(1.0,1.5*part[i]);
                r[i] *= part[i];
            }

            if(it==5)
            part.assign(n,1.0);

            if(it>=5)
            before = r;

            for(int i=0;i<n;++i)
            if(!solo[i])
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
                big = std::isfinite(r[i]) ? std::max(big,std::fabs(r[i])-round_off(i,W1+W2)) : HUGE_VAL;
                lu.add_diag(i,diagonal(i,W1-w2[i]));
            }

            if(big<=0.5*tol)
            break;

            if(!std::isfinite(big))
            return false;

            lu.solve(r);
            ++solves;

            double most = 0.0;

            for(int i=0;i<n;++i)
            if(!solo[i])
            {
                x[i] += r[i];
                most = std::max(most,x[i]-bed[i]);
            }

            // no head holds the water
            if(most>1.0e5)
            return false;
        }

        double big = 0.0;
        exchange();

        for(int i=0;i<n;++i)
        if(!solo[i])
        {
            volume_parts(i,x[i],V1,W1,V2,W2);
            big = std::max(big,std::fabs(r[i]-V1+V2)-round_off(i,W1+W2));
        }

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

        if(!nd.dry.empty())
        q[k] += dry_flow(nd,tm);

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
        if(links[f.l].type==PUMP || links[f.l].type==OUTLET)
        coefficients_device(f);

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

    // pumps and outlets take no more than the water of their node, with its inflow of the step
    std::vector<double> need;

    for(const face &f : faces)
    if(f.q0!=0.0)
    {
        const int i = f.q0>0.0 ? f.a : f.b;
        need.resize(n,0.0);

        if(i>=0)
        need[i] += dt*std::fabs(f.q0);
    }

    if(!need.empty())
    for(face &f : faces)
    if(f.q0!=0.0)
    {
        const int i = f.q0>0.0 ? f.a : f.b;
        const double there = i>=0 ? V[i] + (nid[i]>=0 ? dt*q[nid[i]] : 0.0) : HUGE_VAL;

        if(i>=0 && need[i]>there)
        {
            f.c0 = f.q0*(there/need[i]);
            f.ca = f.cb = 0.0;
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

            // below a free fall: the inflow depends on the head above, not on the own one
            if(f.ca!=0.0 || f.cb!=0.0)
            {
                if(f.a>=0) solo[f.a] = 2;
                if(f.b>=0) solo[f.b] = 2;
            }
        }

        for(int i=0;i<n;++i)
        {
            if(pass==0 || solo[i])
            x[i] = eta[i];

            if(solo[i]==1)
            alone(i,rhs[i]);

            else
            if(Td[i]>0.0)
            solo[i] = 0;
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
            // a pipe that fills up from both ends, the inflow of each set by the head outside alone: there is no head that holds
            // the water. What runs uphill into it is drowned, Q = k (head outside - head in the pipe), and the system is solved again
            bool drowned = false;

            for(face &f : faces)
            if(f.a>=0 && f.b>=0 && (f.ca!=0.0)!=(f.cb!=0.0) && links[f.l].type==PIPE)
            {
                const double k = f.ca + f.cb;

                if(f.ca!=0.0 ? (solo[f.b]==0 && !(x[f.b]<=x[f.a])) : (solo[f.a]==0 && !(x[f.a]<=x[f.b])))
                {
                    f.c0 = 0.0;
                    f.ca = f.cb = k;
                    f.way = 0;
                    drowned = true;
                }
            }

            if(drowned && pass<19)
            {
                x = eta;
                continue;
            }

            if(!last)
            return false;

            converged = false;
        }

        // the points that only receive water
        for(int i=0;i<n;++i)
        if(solo[i]==2)
        r[i] = rhs[i];

        for(const face &f : faces)
        {
            const double Q = dt*f.th*((f.a>=0 ? f.ca*x[f.a] : 0.0) - (f.b>=0 ? f.cb*x[f.b] : 0.0));

            if(f.a>=0 && solo[f.a]==2) r[f.a] -= Q;
            if(f.b>=0 && solo[f.b]==2) r[f.b] += Q;
        }

        // more water taken from them than there is (a fall whose upper end is overdrawn): a shorter step
        bool enough = true;

        for(int i=0;i<n;++i)
        if(solo[i]==2)
        {
            enough = enough && r[i]>=-tol;
            alone(i,r[i]);
        }

        // a point without water gives none, however short the step: the sewer below a dry side pipe that rises and falls
        // within the step. The faces that took from it shut and the system is solved again. With water in it a shorter
        // step, and at the last halving the same
        if(!enough)
        {
            bool shut = false;

            for(face &f : faces)
            {
                const double Q = f.c0 + (f.a>=0 ? f.ca*x[f.a] : 0.0) - (f.b>=0 ? f.cb*x[f.b] : 0.0);
                const int i = Q>0.0 ? f.a : f.b;

                if(Q==0.0 || i<0 || solo[i]!=2 || r[i]>=-tol)
                continue;

                if(last || V[i] + (nid[i]>=0 ? dt*q[nid[i]] : 0.0)<=tol)
                {
                    f.c0 = f.ca = f.cb = 0.0;
                    f.way = 0;
                    shut = true;
                }
            }

            if(shut && pass<19)
            continue;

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

            // a free fall: its line at the new head, and no water back. From an outfall the head is given, its line holds
            if(f.way!=0 && (f.way>0 ? f.a : f.b)>=0)
            {
                const double e = f.way>0 ? x[f.a] : x[f.b], qo = f.way*qn[k];
                const double c0 = f.c0, ca = f.ca, cb = f.cb, A = f.A;
                const int way = f.way;

                // where the point above it stores less than the fall takes, else the line of the old head will do
                double V1,W1,V2,W2;
                volume_parts(way>0 ? f.a : f.b,e,V1,W1,V2,W2);

                if(qo<0.0 || (pass<4 && W1-W2<dt*(way>0 ? ca : cb)))
                {
                    const bool wet = e>std::max(f.za,f.zb)+dry;

                    if(!wet || !control(f,way,e,f.ub))
                    {
                        f.c0 = c0;
                        f.ca = ca;
                        f.cb = cb;
                        f.A = A;

                        if(qo<0.0)
                        {
                            f.c0 = f.ca = f.cb = qn[k] = 0.0;
                            f.way = 0;
                            again = true;
                        }
                    }

                    else
                    {
                        const double q = way*(f.c0 + (way>0 ? f.ca : -f.cb)*e);

                        if(std::fabs(q-qo)>0.05*q+1.0e-5)
                        again = true;

                        else
                        {
                            f.c0 = c0;
                            f.ca = ca;
                            f.cb = cb;
                            f.A = A;
                        }
                    }
                }
            }

            // the straight line of a pump or an outlet must not turn its flow or pass the largest value of its curve
            if(f.q0!=0.0 && (f.ca!=0.0 || f.cb!=0.0))
            {
                double sl, most = 0.0;
                device(lk,head(f.a),head(f.b),sl,&most,f.a>=0 ? x[f.a] : head(f.a),f.b>=0 ? x[f.b] : head(f.b));
                const double dir = f.q0>0.0 ? 1.0 : -1.0, qd = dir*qn[k];

                if(qd<0.0 || qd>most*(1.0+1.0e-9))
                {
                    f.c0 = qn[k] = qd<0.0 ? 0.0 : dir*most;
                    f.ca = f.cb = 0.0;
                    again = true;
                }
            }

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
        links[l].vol += dt*f.Q;
        links[l].u = f.u;
        links[l].Qmax = std::fabs(f.Q)>std::fabs(links[l].Qmax) ? f.Q : links[l].Qmax;

        if(links[l].type==OPENING)
        links[l].back += dt*std::max(-f.Q,0.0);

        if(links[l].type==PIPE && links[l].sec.closed() && std::min(pipe_depth((int)l,0.0),pipe_depth((int)l,1.0))>=links[l].sec.H)
        links[l].tfull += dt;
    }

    t += dt;
    return true;
}
