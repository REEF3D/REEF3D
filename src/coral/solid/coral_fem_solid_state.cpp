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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"coral/solid/coral_fem_solid.h"
#include<cstdint>

// The state of the solid for a restart: everything that changes after build(), as a vector of doubles. What follows from it (surface,
// bodies, gather lists) is made again; the lists of the contact are kept, so that the run goes on bit by bit.

namespace coral
{

namespace
{
    struct out
    {
        static const bool in = false;
        std::vector<double>& d;
        bool ok = true;
        void num(double& a) {d.push_back(a);}
        template<class T> void whole(T& a) {d.push_back(double(a));}
        size_t count(size_t n) {d.push_back(double(n)); return n;}
    };
    struct in_
    {
        static const bool in = true;
        const std::vector<double>& d;
        size_t k;
        bool ok = true;
        double next() {if(k>=d.size()) {ok = false; return 0.0;} return d[k++];}
        void num(double& a) {a = next();}
        template<class T> void whole(T& a) {a = T(next());}
        size_t count(size_t) {const double n = next(); if(!(n>=0.0) || n>double(d.size())*8.0) {ok = false; return 0;} return size_t(n);}
    };

    template<class A> void put(A& s,double& a) {s.num(a);}
    template<class A> void put(A& s,int& a) {s.whole(a);}
    template<class A> void put(A& s,bool& a) {s.whole(a);}
    template<class A> void put(A& s,unsigned char& a) {s.whole(a);}
    template<class A> void put(A& s,Eigen::Vector3d& a) {for(int i=0; i<3; ++i) s.num(a(i));}
    template<class A> void put(A& s,Eigen::Matrix3d& a) {for(int i=0; i<9; ++i) s.num(a(i));}
    template<class A,class T> void put(A& s,std::vector<T>& a)
    {
        const size_t n = s.count(a.size());
        if(A::in) a.resize(n);
        for(size_t i=0; i<n && s.ok; ++i) put(s,a[i]);
    }
    template<class A,class... T> void all(A& s,T&... a) {(put(s,a),...);}
    template<class A> void put(A& s,fem_solid::gpstate& g)
    {
        // most points have no history: one number
        bool any = false;
        if(!A::in)
        {
            any = g.kt!=0.0 || g.kc!=0.0 || g.d!=0.0 || g.ep!=0.0 || g.sfail || g.crack || g.rt!=0.0 || g.rc!=0.0 || g.gt!=1.0 || g.gc!=1.0;
            for(double a : g.Ep) any = any || a!=0.0;
            for(double a : g.es) any = any || a!=0.0;
        }
        put(s,any);
        if(!any) {if(A::in) g = fem_solid::gpstate(); return;}
        all(s,g.kt,g.kc,g.d,g.ep,g.sfail,g.crack,g.rt,g.rc,g.gt,g.gc);
        for(double& a : g.Ep) s.num(a);
        for(double* q : {g.es,g.nc,g.slip}) for(int i=0; i<3; ++i) s.num(q[i]);
    }
    template<class A> void put(A& s,fem_solid::rigid_body& b)
    {
        all(s,b.nodes,b.r0,b.M,b.c0,b.c,b.V,b.L,b.w,b.R,b.I0,b.vmax,b.dmax,b.fcmax,b.fcstep,b.Vol,b.Aunit,b.A,b.Aw,b.Aface,b.nlimit);
        all(s,b.V0,b.w0,b.a_prev,b.al_prev,b.k,b.Fcap,b.Lbar,b.ksrc,b.fragment,b.Jc,b.Hc);
    }
    // large integers in two halves
    template<class A> void put(A& s,long long& a)
    {
        double hi = double(a>>32), lo = double(a & 0xffffffffLL);
        s.num(hi); s.num(lo);
        if(A::in) a = ((long long)hi<<32) | (long long)lo;
    }
}

template<class A> void fem_solid::state(A& s)
{
    int n[3] = {nnode(),nelem(),ngp};
    for(int& a : n) put(s,a);
    if(!s.ok || n[0]!=nnode() || n[1]!=nelem() || n[2]!=ngp) {s.ok = false; return;}
    all(s,x,v,fint,fext,fcon,vbar,m,vnode,fixed,mfl,Mcpl,Mu_cpl,fcpl,cnode,cp_contact);
    for(element& e : elems) all(s,e.alive,e.rigid,e.full,e.svm,e.util,e.J,e.sutil);
    put(s,gps);
    all(s,t,dtcrit,dtcrit_el,dtcrit_rig,dt_last,dts_cur,nsub_last,wdiss,wde,alpha_struct,f_damp,base_c);
    all(s,rbs,rnode,tspring,touched);
    for(holder& h : hold) all(s,h.c,h.V,h.W,h.R,h.ct,h.Vt,h.Wt,h.Rt,h.F,h.M,h.J,h.H,h.dte);
    all(s,nl_cand,nl_start,nl_nb,nl_x0,nl_builds,nl_neroded,nl_nrigid);
    const size_t nr = s.count(rset.size());
    if(A::in)
    {
        rset.clear();
        for(size_t i=0; i<nr && s.ok; ++i)
        {
            long long a = 0, b = 0;
            double q = 0.0;
            all(s,a,b,q);
            rset[{a,b}] = q;
        }
    }
    else
    for(auto& q : rset)
    {
        long long a = q.first.first, b = q.first.second;
        all(s,a,b,q.second);
    }
    all(s,surf_version,surf_dirty);
}

void fem_solid::save_state(std::vector<double>& d) const
{
    out s{d};
    const_cast<fem_solid*>(this)->state(s);
}

bool fem_solid::load_state(const std::vector<double>& d,size_t& k)
{
    in_ s{d,k};
    state(s);
    k = s.k;
    if(!s.ok || (int)x.size()!=nnode() || gps.size()!=(size_t)nelem()*ngp)
    return false;
    const int version = surf_version;
    const bool dirty = surf_dirty;
    build_surface();
    count_bodies();
    surf_version = version;
    surf_dirty = dirty;
    act_dirty = true;
    return true;
}

}
