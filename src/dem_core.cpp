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

#include"dem_core.h"
#include<cmath>
#include<algorithm>
#include<iostream>

namespace
{
    inline dem_mat skew(const dem_vec &r)
    {
        dem_mat S;
        S <<    0.0, -r(2),  r(1),
               r(2),   0.0, -r(0),
              -r(1),  r(0),   0.0;
        return S;
    }

    inline uint64_t mix64(uint64_t z)
    {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
}

uint64_t dem_core::make_key(int a, int b, int feature) const
{
    uint64_t h = mix64(uint64_t(a) + 0x9E3779B97F4A7C15ULL);
    h = mix64(h ^ (uint64_t(int64_t(b)+1024) * 0xC2B2AE3D27D4EB4FULL));
    h = mix64(h ^ (uint64_t(feature) * 0x165667B19E3779F9ULL));
    return h;
}

void dem_core::initialize()
{
    for(auto &B : bodies)
    {
        const dem_shape &S = shapes[B.shape];
        B.m  = mats[B.mat].rho*S.volume;
        B.Ib = mats[B.mat].rho*S.inertia_unit;
        B.q.normalize();
        B.R = B.q.toRotationMatrix();
        B.vold = B.v;
        B.wold = B.w;
    }

    // the allowed penetration follows the smallest moving particle below a bounding radius of 1 mm. The gaps
    // within it count as contact, and as the tolerance for equal contact points: with 1e-5 m for all
    // sizes, cubes of 0.1 mm came to rest up to 0.15 of their size above each other, and two of
    // 0.05 mm on a slope sank into the floor by 0.67 of their size
    double rmin = 1.0e20;
    for(const auto &B : bodies)
    if(!B.fixed)
    rmin = std::min(rmin,shapes[B.shape].rbound);
    slop = std::min(slop,1.0e-2*rmin);
}

double dem_core::kinetic_energy() const
{
    double E=0.0;
    for(auto &B : bodies)
    if(B.active && !B.fixed && !B.ghost)
    {
        dem_vec wb = B.R.transpose()*B.w;
        E += 0.5*B.m*B.v.squaredNorm() + 0.5*wb.dot(B.Ib.cwiseProduct(wb));
    }
    return E;
}

double dem_core::max_velocity() const
{
    double vmax=0.0;
    for(auto &B : bodies)
    if(B.active && !B.fixed)
    vmax = std::max(vmax, B.v.norm() + shapes[B.shape].rbound*B.w.norm());
    return vmax;
}

double dem_core::min_rbound() const
{
    double r=1.0e20;
    for(auto &B : bodies)
    if(B.active)
    r = std::min(r,shapes[B.shape].rbound);
    return r;
}

// ---------------------------------------------------------------------------------------------
// time step
// ---------------------------------------------------------------------------------------------

void dem_core::step(double dt, const wallfunc &walls, const dem_hooks *hooks)
{
    hk = hooks;
    update_mass(dt);

    // contact margin from the pre-step velocities
    double vm = max_velocity();
    if(hk)
    vm = std::max(vm,vmax_ext);     // distributed: particles arriving from other ranks
    double margin = 1.5*vm*dt + gravity.norm()*dt*dt + 2.0*slop;

    // free velocities: gravity, external loads, implicit drag and added mass, implicit gyroscopic term
    for(auto &B : bodies)
    {
        if(B.ghost)
        continue;

        B.vold = B.v;
        B.wold = B.w;

        if(!B.active || B.fixed)
        continue;

        if(B.structure)
        {
            B.v += dt*B.acc;
            B.w += dt*B.alp;
            continue;
        }

        double meff = B.m + B.madd + dt*B.K + B.me;
        B.v = ((B.m + B.madd + B.me)*B.v + dt*(B.F + B.Fe + B.m*gravity + B.K*B.uf + B.madd*B.af))/meff;

        dem_vec wg = gyro_free(B,dt);
        dem_mat Iw = B.R*B.Ib.asDiagonal()*B.R.transpose();
        B.w = B.invI*(Iw*wg + dt*(B.T + B.Te));

        if(plane2D)
        {
            B.v(1) = 0.0;
            B.w(0) = 0.0;
            B.w(2) = 0.0;
        }
    }

    // ghosts receive the free velocities, masses and positions of their owners
    if(hk && hk->ghosts)
    hk->ghosts(*this);

    dtstep = dt;
    marginstep = margin;
    vmaxstep = vm;
    if(marginmode==0)
    vbound.clear();
    contacts.clear();
    detect(margin);
    planes_contacts(margin);
    if(walls)
    walls(*this,margin,contacts);

    reduce();

    // mass splitting for particles whose contacts are solved on several ranks
    if(hk && hk->split)
    hk->split(*this);

    vfree.resize(bodies.size());
    wfree.resize(bodies.size());
    for(size_t n=0; n<bodies.size(); ++n)
    {
        vfree[n] = bodies[n].v;
        wfree[n] = bodies[n].w;
    }

    prepare(dt);
    colour();
    solve_checked(dt);
    int its = iterations, pol = polished;
    double pen = maxpen;
    // (a large bed ends at the iteration limit: the few added points need only some more sweeps from there)
    const int limit = maxiter;
    for(int round=0; round<4 && complete(dt); ++round)
    {
        colour();
        if(!colours.empty())
        maxiter = std::max(20,limit/5);
        solve_checked(dt);
        maxiter = limit;
        its += iterations;
        pol += polished;
    }
    iterations = its;
    polished = pol;
    maxpen = pen;
    integrate(dt);

    hk = nullptr;
}

void dem_core::update_mass(double dt)
{
    for(auto &B : bodies)
    {
        if(B.ghost)
        continue;

        B.R = B.q.toRotationMatrix();

        if(!B.active || B.fixed)
        {
            B.invm.setZero();
            B.invI.setZero();
            continue;
        }

        if(B.structure)
        {
            // only the free directions: the inverse of the inertia about the free axes
            B.invm = B.mov/B.m;
            dem_mat Iw = B.R*B.Is*B.R.transpose();
            for(int q=0; q<3; ++q)
            if(B.mow(q)==0.0)
            {
                Iw.row(q).setZero();
                Iw.col(q).setZero();
                Iw(q,q) = 1.0;
            }
            B.invI = Iw.inverse();
            for(int q=0; q<3; ++q)
            if(B.mow(q)==0.0)
            B.invI(q,q) = 0.0;
            continue;
        }

        double meff = B.m + B.madd + dt*B.K + B.me;
        B.invm = dem_vec::Constant(1.0/meff);

        dem_mat Iw = B.R*B.Ib.asDiagonal()*B.R.transpose() + dt*(B.Kr + B.Kre)*dem_mat::Identity();
        B.invI = Iw.inverse();

        if(plane2D)
        {
            B.invm(1) = 0.0;
            B.invI.setZero();
            B.invI(1,1) = 1.0/Iw(1,1);
        }
    }
}

dem_vec dem_core::gyro_free(const dem_body &B, double dt) const
{
    // torque-free rotation over the step with the implicit midpoint rule in the body frame:
    //   Ib (w1 - w0) + dt wm x Ib wm = 0,  wm = (w0 + w1)/2
    // It keeps the rotational energy and the magnitude of the angular momentum for any time step
    // (both are quadratic in w). Solved with Newton, which ends after one step for equal principal
    // moments (spheres).
    dem_vec w0 = B.R.transpose()*B.w;
    dem_mat Ib = B.Ib.asDiagonal();
    dem_vec w1 = w0;
    bool converged = false;

    for(int it=0; it<8 && !converged; ++it)
    {
        dem_vec wm = 0.5*(w0+w1);
        dem_vec f = Ib*(w1-w0) + dt*wm.cross(Ib*wm);
        dem_mat J = Ib + 0.5*dt*(skew(wm)*Ib - skew(Ib*wm));
        dem_vec d = J.inverse()*f;
        w1 -= d;

        converged = d.norm()<1.0e-14*(1.0+w1.norm());
    }

    // no convergence (more than about one radian per step): one implicit Euler step, which is
    // dissipative and stable for any time step (Catto 2015)
    if(!converged)
    {
        dem_vec f = dt*w0.cross(Ib*w0);
        dem_mat J = Ib + dt*(skew(w0)*Ib - skew(Ib*w0));
        w1 = w0 - J.inverse()*f;
    }

    // w1 is the rate in the body frame at the end of the step; integrate() turns the body about this
    // vector, which leaves its body-frame components unchanged
    return B.R*w1;
}

// ---------------------------------------------------------------------------------------------
// non-smooth contact dynamics: Moreau-Jean with projected Gauss-Seidel on the Coulomb cone
// ---------------------------------------------------------------------------------------------


void dem_core::prepare(double dt)
{
    maxpen = 0.0;

    // drop contacts that cannot carry impulse (both sides immovable)
    vector<dem_contact> keep;
    keep.reserve(contacts.size());

    for(auto &C : contacts)
    {
        const dem_body &A = bodies[C.a];
        bool amov = A.active && !A.fixed;
        bool bmov = C.b>=0 && bodies[C.b].active && !bodies[C.b].fixed;
        if(amov || bmov)
        keep.push_back(C);
    }
    contacts.swap(keep);

    for(size_t c=0; c<contacts.size(); ++c)
    prepare_contact(c,dt,true);

    ncontacts = contacts.size();
}

// solve, and a second look at impacts that throw a particle away. A particle wedged between others can
// have impacts on both sides whose rebound velocities (Newton's law) exclude each other. No velocity meets
// both, the impulses grow with every sweep up to the iteration limit, and the particle leaves the pile
// like a bullet (a tetrahedron of 12 mm in a heap that moves with 0.6 m/s: 5 m/s and 2400 rad/s).
// In milder cases several rebounds at one particle together give more energy than the impacts had: single
// steps of a heap of polyhedra raised its total energy by up to 38 %.
// Signs of it, for a particle with a rebound in its contacts: it is more than three times as fast as its velocity
// bound (the largest velocity that its neighbours can pass on to it, detect), or the impulses of its
// contacts do positive work, more than 20 % of impulse times velocity (one impact with e <= 1 takes energy). The
// state before the solution is restored, and the contacts of such particles and of their neighbours are
// solved without rebound; if that does not help, all contacts of the step.
void dem_core::solve_checked(double dt)
{
    const int N = bodies.size();
    bool rebound = false;
    for(const auto &C : contacts)
    rebound = rebound || C.target>0.0;
    if(hk && hk->maxall)
    rebound = hk->maxall(rebound ? 1.0 : 0.0)>0.5;

    if(!rebound)
    {
        solve(dt);
        return;
    }

    vector<dem_vec> sv(4*N);
    vector<dem_vec> sp(2*contacts.size());
    for(int n=0; n<N; ++n)
    {
        const dem_body &B = bodies[n];
        sv[4*n] = B.v; sv[4*n+1] = B.w; sv[4*n+2] = B.vs; sv[4*n+3] = B.ws;
    }
    for(size_t c=0; c<contacts.size(); ++c)
    {
        sp[2*c] = contacts[c].P;
        sp[2*c+1] = contacts[c].M;
    }

    int its = 0;
    vector<char> mark;
    for(int round=0; ; ++round)
    {
        solve(dt);
        its += iterations;
        iterations = its;
        if(round==2)
        return;

        // particles thrown away, with a rebound in one of their contacts
        mark.assign(N,0);
        double count = 0.0;

        // work of the impulses on the two bodies of each contact, P.(u + u_free)/2 with the relative velocity u
        // (their sum is the change of the kinetic energy); a particle with contacts on several
        // ranks has only a part of them here
        work.assign(2*N,0.0);
        vimp.assign(N,0.0);
        for(const auto &C : contacts)
        {
            if(C.P(0)<=0.0)
            continue;
            dem_vec uf = vfree[C.a] + wfree[C.a].cross(C.ra);
            if(C.b>=0)
            uf -= vfree[C.b] + wfree[C.b].cross(C.rb);
            else
            uf -= C.vwall;
            // the impact may have been slowed down to the surface in the step before (speculative contact,
            // cacheU); its approach velocity is at least the rebound velocity
            if(C.target>0.0)
            uf += std::min(0.0,-C.target - C.n.dot(uf))*C.n;
            dem_vec ur = relvel(C);
            double wk = 0.5*(C.n*C.P(0) + C.t1*C.P(1) + C.t2*C.P(2)).dot(ur + uf);
            double wt = 0.5*C.P(0)*(ur.norm() + uf.norm());
            for(int side=0; side<2; ++side)
            {
                int n = side==0 ? C.a : C.b;
                if(n<0)
                continue;
                work[2*n] += wk;
                work[2*n+1] += wt;
                vimp[n] = std::max(vimp[n],C.target);
            }
        }
        for(const auto &C : contacts)
        if(C.target>0.0)
        for(int side=0; side<2; ++side)
        {
            int n = side==0 ? C.a : C.b;
            if(n<0 || mark[n] || bodies[n].fixed)
            continue;
            const dem_body &B = bodies[n];
            double vb = std::max(vimp[n],vbound.size()==bodies.size() ? vbound[n] : vmaxstep);
            if(B.v.norm() + shapes[B.shape].rbound*B.w.norm() > 3.0*(vb + gravity.norm()*dt)
               || (B.split<1.5 && work[2*n]>0.2*work[2*n+1]))
            {
                mark[n] = 1;
                count += 1.0;
            }
        }
        if(hk && hk->maxall)
        count = hk->maxall(count);
        if(count<0.5)
        return;

        vector<char> near(mark);
        for(const auto &C : contacts)
        if(C.b>=0 && (mark[C.a] || mark[C.b]))
        near[C.a] = near[C.b] = 1;

        for(int n=0; n<N; ++n)
        {
            dem_body &B = bodies[n];
            B.v = sv[4*n]; B.w = sv[4*n+1]; B.vs = sv[4*n+2]; B.ws = sv[4*n+3];
        }
        for(size_t c=0; c<contacts.size(); ++c)
        {
            dem_contact &C = contacts[c];
            C.P = sp[2*c];
            C.M = sp[2*c+1];
            C.idle = 0;
            if(C.target>0.0 && (round==1 || near[C.a] || (C.b>=0 && near[C.b])))
            C.target = C.gap<=slop ? 0.0 : -C.gap/dt;
        }
    }
}

// the points left out by the manifold reduction, against the velocities the solver has found: one that passes
// into the other body in this step (by more than the band in which reduce() counts points as equal)
// joins the contacts, and the solver goes on from its present state. A box on one edge, 0.1 mm in
// the floor, had all its places taken by the points of that edge, and the opposite corner, 0.1 mm above
// the floor, went 0.5 mm into it in one step. Returns true if a contact was added on any rank
bool dem_core::complete(double dt)
{
    size_t n0 = contacts.size();
    size_t w = 0;

    // the points of one pair are neighbours in the list: of each pair the one that goes deepest
    size_t s0 = 0;
    while(s0<dropped.size())
    {
        size_t e0 = s0;
        int best = -1;
        double worst = 0.0;
        const int pa = std::min(dropped[s0].a,dropped[s0].b), pb = std::max(dropped[s0].a,dropped[s0].b);
        for(; e0<dropped.size() && std::min(dropped[e0].a,dropped[e0].b)==pa && std::max(dropped[e0].a,dropped[e0].b)==pb; ++e0)
        {
            dem_contact &C = dropped[e0];
            const dem_body &A = bodies[C.a];
            bool amov = A.active && !A.fixed;
            bool bmov = C.b>=0 && bodies[C.b].active && !bodies[C.b].fixed;
            if(!amov && !bmov)
            continue;

            C.ra = C.x - A.x;
            C.rb = C.b>=0 ? dem_vec(C.x - bodies[C.b].x) : dem_vec(dem_vec::Zero());
            double rb = shapes[A.shape].rbound;
            if(C.b>=0)
            rb = std::min(rb,shapes[bodies[C.b].shape].rbound);

            double depth = -(std::max(C.gap,0.0) + dt*C.n.dot(relvel(C)));
            if(depth>std::max(2.0*slop,1.0e-3*rb) && depth>worst)
            {
                worst = depth;
                best = int(e0);
            }
        }
        for(size_t k=s0; k<e0; ++k)
        if(int(k)==best)
        contacts.push_back(dropped[k]);
        else
        {
            if(w!=k)
            dropped[w] = dropped[k];
            ++w;
        }
        s0 = e0;
    }
    dropped.resize(w);

    for(size_t c=n0; c<contacts.size(); ++c)
    prepare_contact(c,dt,false);
    ncontacts = contacts.size();

    double added = double(contacts.size()-n0);
    if(hk && hk->maxall)
    added = hk->maxall(added);
    return added>0.5;
}

// geometry, target and warm start (warm) of one contact
void dem_core::prepare_contact(int c, double dt, bool warm)
{
    {
        dem_contact &C = contacts[c];
        const dem_body &A = bodies[C.a];

        C.ra = C.x - A.x;
        C.rb = C.b>=0 ? dem_vec(C.x - bodies[C.b].x) : dem_vec(dem_vec::Zero());

        // tangent basis
        dem_vec aux = fabs(C.n(0))<0.57 ? dem_vec(dem_vec::UnitX()) : dem_vec(dem_vec::UnitY());
        C.t1 = C.n.cross(aux).normalized();
        C.t2 = C.n.cross(C.t1);

        dem_mat W = dem_mat(A.invm.asDiagonal()) - skew(C.ra)*A.invI*skew(C.ra);
        if(C.b>=0)
        {
            const dem_body &B = bodies[C.b];
            W += dem_mat(B.invm.asDiagonal()) - skew(C.rb)*B.invI*skew(C.rb);
        }

        dem_mat Cm;
        Cm.row(0) = C.n.transpose();
        Cm.row(1) = C.t1.transpose();
        Cm.row(2) = C.t2.transpose();
        C.Wl = Cm*W*Cm.transpose();

        // pre-step normal velocity
        dem_vec u0 = A.vold + A.wold.cross(C.ra);
        if(C.b>=0)
        u0 -= bodies[C.b].vold + bodies[C.b].wold.cross(C.rb);
        else
        u0 -= C.vwall;

        C.un0 = C.n.dot(u0);

        double uimp = C.un0;
        auto itu = cacheU.find(C.key);
        if(itu!=cacheU.end())
        uimp = std::min(uimp,itu->second);

        double pred = C.gap + theta*dt*C.un0;

        // a contact that touches within the allowed penetration (gap up to slop) is active with the
        // target 0 (no restitution). The resting contacts of a stack or a pile have gaps of +-1e-8 m;
        // as speculative contacts their target -gap/dt differed from the target 0 of their
        // neighbours on the same face, which no rigid motion of the two bodies meets, and the sweeps
        // stalled (40 boxes: at the iteration limit in every step; tutorial 6: 62 iterations a step)
        if(C.gap<=slop || pred<=0.0)
        {
            // active: Newton impact law plus penetration stabilisation
            C.speculative = false;
            C.target = (C.e>0.0 && uimp<-vrest) ? -C.e*uimp : (C.gap<=slop ? 0.0 : -C.gap/dt);
            if(wetrest && C.e>0.0 && uimp<-vrest)
            C.target = -C.e*wet_restitution(C,-uimp)*uimp;

            // penetration is removed by split impulses, which change positions but not velocities
            C.stab = std::min(beta*std::max(0.0,-(C.gap+slop))/dt, vstab_max);
        }
        else
        {
            // speculative: no penetration within this step
            C.speculative = true;
            C.target = -C.gap/dt;
            C.stab = 0.0;
        }

        maxpen = std::max(maxpen,-C.gap);

        // warm start
        C.idle = 0;
        C.P.setZero();
        auto itp = cacheP.find(C.key);
        // also for a contact that is speculative in this step: a contact at rest has a gap of +-1e-8 m,
        // and without its impulse of the last step a stack is solved from zero whenever a gap is positive
        if(warm && itp!=cacheP.end())
        {
            // the force of the last step, not its impulse: a step of another length (adaptive time step, another
            // number of substeps) starts from the impulse of that force over its own length
            dem_vec Pw = itp->second;
            if(cachedt>0.0 && dt!=cachedt)
            Pw *= dt/cachedt;
            dem_vec Pl = Cm*(warmstart*Pw);
            Pl(0) = std::max(Pl(0),0.0);
            double pt = sqrt(Pl(1)*Pl(1)+Pl(2)*Pl(2));
            if(pt > C.mu*Pl(0) && pt>0.0)
            {
                Pl(1) *= C.mu*Pl(0)/pt;
                Pl(2) *= C.mu*Pl(0)/pt;
            }
            C.P = Pl;
            apply(c,C.n*Pl(0) + C.t1*Pl(1) + C.t2*Pl(2));
        }

        // rolling and twisting friction: mean of the two materials as for the friction, the reduced
        // radius of the two particles from their volume-equivalent diameters
        const dem_material &MA = mats[A.mat];
        const dem_material &MB = C.b>=0 ? mats[bodies[C.b].mat] : wallmat;
        C.M.setZero();
        C.rr = C.rt = 0.0;
        if(MA.rolling+MB.rolling>0.0 || MA.twisting+MB.twisting>0.0)
        {
            double r = 0.5*shapes[A.shape].deq;
            if(C.b>=0)
            {
                double rb = 0.5*shapes[bodies[C.b].shape].deq;
                r = r*rb/(r+rb);
            }
            C.reff = r;
            C.rr = 0.5*(MA.rolling + MB.rolling)*r;
            C.rt = 0.5*(MA.twisting + MB.twisting)*r;

            auto itm = cacheM.find(C.key);
            if(warm && itm!=cacheM.end() && C.P(0)>0.0)
            {
                dem_vec Ml = Cm*(warmstart*((cachedt>0.0 && dt!=cachedt) ? dt/cachedt : 1.0)*itm->second);
                Ml(0) = std::max(-C.rt*C.P(0),std::min(C.rt*C.P(0),Ml(0)));
                double mt = sqrt(Ml(1)*Ml(1)+Ml(2)*Ml(2));
                if(mt > C.rr*C.P(0))
                {
                    Ml(1) *= mt>0.0 ? C.rr*C.P(0)/mt : 0.0;
                    Ml(2) *= mt>0.0 ? C.rr*C.P(0)/mt : 0.0;
                }
                C.M = Ml;
                apply_moment(C,C.n*Ml(0) + C.t1*Ml(1) + C.t2*Ml(2));
            }
        }
    }
}

double dem_core::sweep(const vector<int> &idx, bool reverse, bool full)
{
    double res = 0.0;
    int nc = idx.size();

    // the contacts of one body pair are neighbours in idx (reduce): inner passes over each pair
    int s0 = 0;
    while(s0<nc)
    {
        auto at = [&](int k) -> int {return reverse ? idx[nc-1-k] : idx[k];};
        const dem_contact &K0 = contacts[at(s0)];
        int e0 = s0+1;
        while(e0<nc && inner>1 && contacts[at(e0)].a+contacts[at(e0)].b==K0.a+K0.b
              && std::min(contacts[at(e0)].a,contacts[at(e0)].b)==std::min(K0.a,K0.b))
        ++e0;

    for(int pass=0; pass<(e0-s0>1 ? inner : 1); ++pass)
    for(int cc=s0; cc<e0; ++cc)
    {
        int c = at(cc);
        dem_contact &C = contacts[c];

        // a contact without impulse for some sweeps (speculative, not reached): only in the full sweeps
        if(!full && C.idle>=3)
        continue;

        dem_vec u = relvel(C);
        double un = C.n.dot(u);
        Eigen::Vector2d ut(C.t1.dot(u),C.t2.dot(u));

        // normal
        double Wnn = C.Wl(0,0);
        if(Wnn<=1.0e-20)
        continue;

        double Pn = std::max(0.0, C.P(0) + sor*(C.target - un)/Wnn);
        double dPn = Pn - C.P(0);

        // tangential, projected on the friction disc
        ut += C.Wl.block<2,1>(1,0)*dPn;
        Eigen::Matrix2d Wt = C.Wl.block<2,2>(1,1);
        Eigen::Vector2d Pt = C.P.tail<2>();
        Eigen::Vector2d Ptn = Pt;

        // isotropic tangential effective mass: the fixed point then satisfies maximum dissipation
        // (friction impulse anti-parallel to the slip velocity); a full 2x2 solve would not
        double wt = std::max(Wt(0,0),Wt(1,1));
        if(wt>1.0e-20)
        Ptn = Pt - sor*ut/wt;

        double pt = Ptn.norm();
        double lim = C.mu*Pn;
        if(pt>lim && pt>0.0)
        Ptn *= lim/pt;

        Eigen::Vector2d dPt = Ptn - Pt;

        dem_vec dP = C.n*dPn + C.t1*dPt(0) + C.t2*dPt(1);
        apply(c,dP);

        C.idle = (Pn==0.0 && C.P(0)==0.0) ? C.idle+1 : 0;

        C.P(0) = Pn;
        C.P(1) = Ptn(0);
        C.P(2) = Ptn(1);

        res = std::max(res, fabs(dPn)*Wnn + dPt.norm()*std::max(Wt(0,0),Wt(1,1)));

        if(C.rr>0.0 || C.rt>0.0)
        res = std::max(res, sweep_rolling(C));
    }
        s0 = e0;
    }
    return res;
}

// restitution in water: the factor on the dry coefficient for an impact with the normal velocity un.
// The fluid between the surfaces is squeezed out before the impact and takes energy; the rebound
// depends on the Stokes number of the impact only (Gondret et al. 2002), with the fit
// e/e_dry = exp(-35/St) of Legendre et al. (2005). A particle without fluid around it (fluidcount 0)
// counts as dry; in air the Stokes number is large and the factor is 1.
double dem_core::wet_restitution(const dem_contact &C, double un) const
{
    double minv = 0.0, rinv = 0.0, mu = 0.0;
    int nf = 0;

    auto side = [&](const dem_body &B)
    {
        const dem_shape &S = shapes[B.shape];
        bool wet = B.cpl.fluidcount>0 && B.cpl.rhof>0.0;
        if(wet)
        {
            mu += B.cpl.rhof*B.cpl.nuf;
            ++nf;
        }
        rinv += 2.0/S.deq;
        if(B.active && !B.fixed)
        minv += 1.0/(B.m + (wet ? wetrest_ca*B.cpl.rhof*S.volume : 0.0));
    };

    side(bodies[C.a]);
    if(C.b>=0)
    side(bodies[C.b]);

    if(nf==0 || minv<=0.0)
    return 1.0;
    mu /= double(nf);
    if(mu<=0.0)
    return 1.0;

    double St = un/(minv*6.0*3.14159265358979323846*mu)*rinv*rinv;
    return St>1.0e-10 ? exp(-35.0/St) : 0.0;
}

// rolling and twisting friction of one contact, after its normal and friction rows: the relative
// angular velocity is brought towards zero by an angular impulse, about the normal within
// +-rt P_n (twisting) and in the tangent plane within the disc of radius rr P_n (rolling). Returns the
// change as a velocity at the distance reff.
double dem_core::sweep_rolling(dem_contact &C)
{
    const dem_body &A = bodies[C.a];
    dem_mat J = A.invI;
    if(C.b>=0)
    J += bodies[C.b].invI;

    auto wrel = [&]() -> dem_vec
    {
        dem_vec w = A.w;
        if(C.b>=0)
        w -= bodies[C.b].w;
        return w;
    };

    double res = 0.0;
    double Pn = C.P(0);

    // twisting
    if(C.rt>0.0 || C.M(0)!=0.0)
    {
        double Wn = C.n.dot(J*C.n);
        if(Wn>1.0e-20)
        {
            double lim = C.rt*Pn;
            double Mn = std::max(-lim,std::min(lim, C.M(0) - sor*C.n.dot(wrel())/Wn));
            double dM = Mn - C.M(0);
            if(dM!=0.0)
            apply_moment(C,C.n*dM);
            C.M(0) = Mn;
            res = std::max(res,fabs(dM)*Wn*C.reff);
        }
    }

    // rolling
    if(C.rr>0.0 || C.M(1)!=0.0 || C.M(2)!=0.0)
    {
        double W1 = C.t1.dot(J*C.t1), W2 = C.t2.dot(J*C.t2);
        double Wr = std::max(W1,W2);
        if(Wr>1.0e-20)
        {
            dem_vec w = wrel();
            Eigen::Vector2d Mt = C.M.tail<2>();
            Eigen::Vector2d Mtn = Mt - sor*Eigen::Vector2d(C.t1.dot(w),C.t2.dot(w))/Wr;
            double mt = Mtn.norm();
            double lim = C.rr*Pn;
            if(mt>lim && mt>0.0)
            Mtn *= lim/mt;
            Eigen::Vector2d dM = Mtn - Mt;
            if(dM(0)!=0.0 || dM(1)!=0.0)
            apply_moment(C,C.t1*dM(0) + C.t2*dM(1));
            C.M(1) = Mtn(0);
            C.M(2) = Mtn(1);
            res = std::max(res,dM.norm()*Wr*C.reff);
        }
    }

    return res;
}

double dem_core::sweep_pseudo(const vector<int> &idx, bool reverse)
{
    double res=0.0;
    int nc = idx.size();

    for(int cc=0; cc<nc; ++cc)
    {
        int c = reverse ? idx[nc-1-cc] : idx[cc];
        dem_contact &C = contacts[c];
        double Wnn = C.Wl(0,0);
        if(Wnn<=1.0e-20)
        continue;

        const dem_body &A = bodies[C.a];
        dem_vec u = A.vp + A.wp.cross(C.ra);
        if(C.b>=0)
        u -= bodies[C.b].vp + bodies[C.b].wp.cross(C.rb);

        double Pn = std::max(0.0, C.Pp + (C.stab - C.n.dot(u))/Wnn);
        double dPn = Pn - C.Pp;
        C.Pp = Pn;
        apply_pseudo(c,dPn);
        res = std::max(res,fabs(dPn)*Wnn);
    }
    return res;
}

// one sweep over all contacts of idx
double dem_core::sweep_all(const vector<int> &idx, bool reverse, bool full, bool pseudo)
{
    if(colours.empty())
    return pseudo ? sweep_pseudo(idx,reverse) : sweep(idx,reverse,full);

    double res = 0.0;
    vector<double> r;
    const int nc = colours.size();
    for(int k=0; k<nc; ++k)
    {
        const vector<vector<int>> &P = colours[reverse ? nc-1-k : k];
        r.assign(P.size(),0.0);
        auto f = [&](int q) {r[q] = pseudo ? sweep_pseudo(P[q],reverse) : sweep(P[q],reverse,full);};
        each(int(P.size()),f);
        for(double x : r)
        res = std::max(res,x);
    }
    return res;
}

// groups of body pairs without a common movable body, each cut into pieces of some 60 contacts
void dem_core::colour()
{
    colours.clear();
    if(!coloured || contacts.size()<500 || (hk && hk->sync))
    return;

    vector<int> idx(contacts.size());
    for(size_t c=0; c<idx.size(); ++c)
    idx[c] = c;

    const int nmax = 63;
    vector<uint64_t> used(bodies.size(),0);
    const size_t nc = idx.size();
    for(size_t s=0; s<nc; )
    {
        const dem_contact &K = contacts[idx[s]];
        size_t e = s+1;
        while(e<nc && contacts[idx[e]].a+contacts[idx[e]].b==K.a+K.b
              && std::min(contacts[idx[e]].a,contacts[idx[e]].b)==std::min(K.a,K.b))
        ++e;
        const bool ma = !bodies[K.a].fixed, mb = K.b>=0 && !bodies[K.b].fixed;
        const uint64_t u = (ma ? used[K.a] : 0) | (mb ? used[K.b] : 0);
        int c = 0;
        while(c<nmax && (u>>c & 1))
        ++c;
        // (a body with more than 63 neighbours: the last group is one piece)
        if(c<nmax)
        {
            if(ma) used[K.a] |= uint64_t(1)<<c;
            if(mb) used[K.b] |= uint64_t(1)<<c;
        }
        if(int(colours.size())<=c)
        colours.resize(c+1);
        if(colours[c].empty() || (c<nmax && colours[c].back().size()>=60))
        colours[c].emplace_back();
        for(; s<e; ++s)
        colours[c].back().push_back(idx[s]);
    }

    // the contacts in memory in the order of the sweeps
    vector<dem_contact> ordered;
    ordered.reserve(contacts.size());
    for(auto &P : colours)
    for(auto &q : P)
    for(int &c : q)
    {
        ordered.push_back(contacts[c]);
        c = int(ordered.size())-1;
    }
    contacts.swap(ordered);
}

void dem_core::solve(double dt)
{
    iterations = 0;
    residual = 0.0;

    bool dist = hk && hk->sync;

    for(auto &B : bodies)
    {
        B.vp.setZero();
        B.wp.setZero();
        B.vps.setZero();
        B.wps.setZero();
    }

    if(contacts.empty() && !dist)
    return;

    // contacts of particles solved on one rank only are swept freely, contacts of shared particles
    // in the colour phases (distributed runs only)
    vector<int> freec, sharedc;
    for(size_t c=0; c<contacts.size(); ++c)
    {
        const dem_contact &C = contacts[c];
        bool shared = dist && (bodies[C.a].split>1.5 || (C.b>=0 && bodies[C.b].split>1.5));
        if(shared)
        sharedc.push_back(c);
        else
        freec.push_back(c);
    }

    int ncol = dist ? std::max(1,hk->ncolors) : 1;

    // no particle is touched by contacts on more than one rank: the ranks are decoupled and iterate
    // independently, only the corrections of ghosts go back to their owners at the end
    bool decoupled = dist && hk->maxall && hk->maxall(double(sharedc.size()))<0.5;

    // residual scale: current velocities with a floor of 1 mm/s (resting stacks need a strict tolerance)
    double vref = vref_ext>0.0 ? vref_ext : std::max(max_velocity(),1.0e-3);

    // distributed: make the warm-start impulses of all ranks visible before the first sweep
    if(dist)
    hk->sync(*this,0,0.0,false);

    bool confirm = false;
    polished = 0;
    int nextpolish = polishstart, npolish = 0;

    // stalled sweeps: in a bed of stones under a changing load the residual falls to a few times the
    // tolerance within some ten sweeps and then creeps (a factor of 2 to 5 over the next 1000 sweeps), and
    // the motion of the bed is the same whether the step ends after 100 or after 3000 sweeps. The step ends
    // when the residual is below 10 times the tolerance and its lowest value of the last 20 sweeps is not
    // below 0.7 of that of the 20 sweeps before; two sweeps over all contacts follow
    const int stallwin = 20;
    const double stallguard = 10.0;
    double rcur = 1.0e300, rprev = 1.0e300;
    int stopat = -1;
    auto stall = [&](int it, double r) -> bool
    {
        rcur = std::min(rcur,r);
        if((it+1)%stallwin!=0)
        return false;
        bool st = it+1>=2*stallwin && r<stallguard*tol && rcur>0.7*rprev;
        rprev = rcur;
        rcur = 1.0e300;
        return st;
    };

    for(int it=0; it<maxiter; ++it)
    {
        bool rev = (it%2==1);   // symmetric Gauss-Seidel: alternate the order

        if(!dist || decoupled)
        {
            // contacts without impulse are visited in every idleskip-th sweep; convergence is accepted
            // from a sweep over all contacts
            // the last two sweeps go over all contacts: a step that ends at the iteration limit must
            // not leave a contact unvisited whose gap the sweeps since its last visit have closed
            bool full = idleskip<=1 || it%idleskip==0 || confirm || it>=maxiter-2 || stopat>=0;
            double res = sweep_all(freec,rev,full,false);
            iterations = it+1;
            residual = res/vref;
            if(residual<tol && full)
            break;
            if(it==stopat)
            break;
            confirm = residual<tol;
            if(stopat<0 && stall(it,residual))
            stopat = it+2;

            // resting contacts: the exact solution of the sticking contacts (polish), confirmed by the
            // next sweep, which goes over all contacts. Attempts after polishstart sweeps, then after
            // polishevery, 2 polishevery, 4 polishevery, ... more
            if(!confirm && polishevery>0 && it+1==nextpolish && it<maxiter-3)
            {
                nextpolish += polishevery*(1<<std::min(npolish,10));
                ++npolish;
                if(polish(freec,tol*vref))
                {
                    ++polished;
                    confirm = true;
                }
            }
            continue;
        }

        double res = 0.0, gres;
        if(!rev)
        res = std::max(res,sweep(freec,false));

        for(int cc=0; cc<ncol; ++cc)
        {
            int col = rev ? ncol-1-cc : cc;
            if(col==hk->mycolor)
            res = std::max(res,sweep(sharedc,rev));
            if(cc<ncol-1)
            hk->sync(*this,0,res,false);
        }

        if(rev)
        res = std::max(res,sweep(freec,true));

        gres = hk->sync(*this,0,res,true);

        iterations = it+1;
        residual = gres/vref;
        if(residual<tol)
        break;
        if(stall(it,residual))
        break;
    }

    if(decoupled)
    {
        hk->sync(*this,0,0.0,false);
        residual = hk->maxall(residual);
        iterations = int(hk->maxall(double(iterations)));
    }

    // split impulse: normal-only projected Gauss-Seidel on the pseudo velocities
    bool anypen=false;
    for(auto &C : contacts)
    {
        C.Pp = 0.0;
        if(C.stab>0.0)
        anypen=true;
    }

    if(!anypen && !dist)
    return;

    for(int it=0; it<pseudoiter; ++it)
    {
        bool rev = (it%2==1);

        if(!dist || decoupled)
        {
            double res = sweep_all(freec,rev,true,true);
            if(res<1.0e-3*vstab_max)
            break;
            continue;
        }

        double res = sweep_pseudo(freec,rev);
        for(int cc=0; cc<ncol; ++cc)
        {
            int col = rev ? ncol-1-cc : cc;
            if(col==hk->mycolor)
            res = std::max(res,sweep_pseudo(sharedc,rev));
            if(cc<ncol-1)
            hk->sync(*this,1,res,false);
        }

        double g = hk->sync(*this,1,res,true);
        if(g<1.0e-3*vstab_max)
        break;
    }

    if(decoupled)
    hk->sync(*this,1,0.0,false);
}

// ---------------------------------------------------------------------------------------------
// resting contacts (polish): projected Gauss-Seidel converges slowly where many contacts share a load
// (stacks and piles: long load paths, statically indeterminate supports). If every loaded contact sticks,
// the solution for this set of contacts is that of a linear system: the relative velocity at the loaded
// contacts is the target along the normal and zero in the tangent plane. It is solved with conjugate
// gradients, preconditioned with the diagonal of the Delassus operator W = J M^-1 J^T (symmetric and
// positive semi-definite; the iteration stays in the range of W, so an indeterminate support keeps the
// load distribution of the Gauss-Seidel iterate in its null space). A contact whose normal impulse turns
// negative leaves the set (impulse zero) and the system is solved again (up to four passes). The result
// is accepted if the impulses are in their friction cones and no contact without impulse approaches
// faster than its target; otherwise the state before the attempt is restored. Not tried if a loaded
// contact slides (impulse on the cone and a slip velocity above 1000 times the tolerance) or has rolling
// or twisting friction. The sweeps continue in both cases; the next sweep confirms an accepted result.
// ---------------------------------------------------------------------------------------------

bool dem_core::polish(const vector<int> &idx, double vtol)
{
    // loaded contacts; rolling and twisting friction are not part of the linear system
    vector<int> S;
    for(int c : idx)
    {
        const dem_contact &C = contacts[c];
        if(C.rr>0.0 || C.rt>0.0)
        return false;
        if(C.P(0)<=0.0)
        continue;
        // a sliding contact (impulse on the cone, slipping): not a resting set
        if(sqrt(C.P(1)*C.P(1) + C.P(2)*C.P(2))>=(1.0-1.0e-6)*C.mu*C.P(0))
        {
            dem_vec u = relvel(C);
            u -= C.n.dot(u)*C.n;
            if(u.norm()>1000.0*vtol)
            return false;
        }
        S.push_back(c);
    }
    if(S.size()<2)
    return false;

    // the state before the attempt
    vector<dem_vec> vsave(bodies.size()), wsave(bodies.size()), Psave(idx.size());
    for(size_t n=0; n<bodies.size(); ++n)
    {
        vsave[n] = bodies[n].v;
        wsave[n] = bodies[n].w;
    }
    for(size_t k=0; k<idx.size(); ++k)
    Psave[k] = contacts[idx[k]].P;

    auto restore = [&]()
    {
        for(size_t n=0; n<bodies.size(); ++n)
        {
            bodies[n].v = vsave[n];
            bodies[n].w = wsave[n];
        }
        for(size_t k=0; k<idx.size(); ++k)
        contacts[idx[k]].P = Psave[k];
        return false;
    };

    vector<dem_vec> dv(bodies.size(),dem_vec::Zero()), dw(bodies.size(),dem_vec::Zero());
    vector<dem_vec> x, r, z, p, q, dinv;

    // equality solve on S; contacts whose normal impulse turns negative leave S (impulse zero) and the
    // system is solved again (a few passes)
    for(int pass=0; pass<4; ++pass)
    {
        int ns = S.size();
        if(ns==0)
        break;

        // W y for the impulses y (local frames) of S: body velocity changes, then the contacts
        auto Wx = [&](const vector<dem_vec> &y, vector<dem_vec> &out)
        {
            for(int k=0; k<ns; ++k)
            {
                const dem_contact &C = contacts[S[k]];
                dv[C.a].setZero();
                dw[C.a].setZero();
                if(C.b>=0)
                {
                    dv[C.b].setZero();
                    dw[C.b].setZero();
                }
            }
            for(int k=0; k<ns; ++k)
            {
                const dem_contact &C = contacts[S[k]];
                dem_vec Pw = C.n*y[k](0) + C.t1*y[k](1) + C.t2*y[k](2);
                const dem_body &A = bodies[C.a];
                dv[C.a] += A.invm.cwiseProduct(Pw);
                dw[C.a] += A.invI*(C.ra.cross(Pw));
                if(C.b>=0)
                {
                    const dem_body &B = bodies[C.b];
                    dv[C.b] -= B.invm.cwiseProduct(Pw);
                    dw[C.b] -= B.invI*(C.rb.cross(Pw));
                }
            }
            for(int k=0; k<ns; ++k)
            {
                const dem_contact &C = contacts[S[k]];
                dem_vec u = dv[C.a] + dw[C.a].cross(C.ra);
                if(C.b>=0)
                u -= dv[C.b] + dw[C.b].cross(C.rb);
                out[k] = dem_vec(C.n.dot(u),C.t1.dot(u),C.t2.dot(u));
            }
        };

        x.assign(ns,dem_vec::Zero());
        r.resize(ns); z.resize(ns); p.resize(ns); q.resize(ns); dinv.resize(ns);
        double rz = 0.0, rmax = 0.0;
        for(int k=0; k<ns; ++k)
        {
            const dem_contact &C = contacts[S[k]];
            dem_vec u = relvel(C);
            r[k] = -dem_vec(C.n.dot(u) - C.target, C.t1.dot(u), C.t2.dot(u));
            for(int m=0; m<3; ++m)
            dinv[k](m) = C.Wl(m,m)>1.0e-20 ? 1.0/C.Wl(m,m) : 0.0;
            z[k] = dinv[k].cwiseProduct(r[k]);
            p[k] = z[k];
            rz += r[k].dot(z[k]);
            rmax = std::max(rmax,r[k].cwiseAbs().maxCoeff());
        }

        int kmax = std::min(3*ns+10,500);
        for(int it=0; it<kmax && rmax>=0.1*vtol; ++it)
        {
            Wx(p,q);
            double pq = 0.0;
            for(int k=0; k<ns; ++k)
            pq += p[k].dot(q[k]);
            if(pq<=1.0e-300)
            break;
            double alpha = rz/pq;
            rmax = 0.0;
            for(int k=0; k<ns; ++k)
            {
                x[k] += alpha*p[k];
                r[k] -= alpha*q[k];
                rmax = std::max(rmax,r[k].cwiseAbs().maxCoeff());
            }
            double rznew = 0.0;
            for(int k=0; k<ns; ++k)
            {
                z[k] = dinv[k].cwiseProduct(r[k]);
                rznew += r[k].dot(z[k]);
            }
            double beta = rznew/rz;
            rz = rznew;
            for(int k=0; k<ns; ++k)
            p[k] = z[k] + beta*p[k];
        }
        if(rmax>=vtol)
        return restore();

        for(int k=0; k<ns; ++k)
        {
            dem_contact &C = contacts[S[k]];
            C.P += x[k];
            apply(S[k],C.n*x[k](0) + C.t1*x[k](1) + C.t2*x[k](2));
        }

        // contacts that would pull: no impulse, out of the set
        vector<int> keep;
        for(int c : S)
        {
            dem_contact &C = contacts[c];
            if(C.P(0)>=0.0)
            {
                keep.push_back(c);
                continue;
            }
            apply(c,-(C.n*C.P(0) + C.t1*C.P(1) + C.t2*C.P(2)));
            C.P.setZero();
        }
        if(keep.size()==S.size())
        break;
        S.swap(keep);
        if(pass==3)
        return restore();
    }

    // accepted if the impulses are in their cones and no contact without impulse approaches faster than
    // its target
    for(int c : idx)
    {
        const dem_contact &C = contacts[c];
        if(C.P(0)>0.0)
        {
            if(sqrt(C.P(1)*C.P(1) + C.P(2)*C.P(2))>C.mu*C.P(0))
            return restore();
        }
        else if(C.n.dot(relvel(C)) < C.target - vtol)
        return restore();
    }
    return true;
}

void dem_core::apply_pseudo(int c, double Pn)
{
    dem_contact &C = contacts[c];
    dem_vec Pw = C.n*Pn;
    dem_body &A = bodies[C.a];
    if(!A.fixed)
    {
        A.vp += A.invm.cwiseProduct(Pw);
        A.wp += A.invI*(C.ra.cross(Pw));
    }

    if(C.b>=0)
    {
        dem_body &B = bodies[C.b];
        if(!B.fixed)
        {
            B.vp -= B.invm.cwiseProduct(Pw);
            B.wp -= B.invI*(C.rb.cross(Pw));
        }
    }
}

void dem_core::integrate(double dt)
{
    for(auto &B : bodies)
    {
        if(!B.active || B.fixed || B.ghost)
        continue;

        B.x += dt*(B.v + B.vp);
        if(B.structure)
        {
            B.shift += dt*B.vp;
            B.turn += dt*B.wp;
        }

        dem_vec wt = B.w + B.wp;
        double wn = wt.norm();
        if(wn*dt>1.0e-14)
        {
            dem_quat dq(Eigen::AngleAxisd(wn*dt,wt/wn));
            B.q = dq*B.q;
            B.q.normalize();
        }
        B.R = B.q.toRotationMatrix();
    }

    // impulse cache for warm starting, approach velocity of binding speculative contacts
    cachedt = dt;
    cacheP.clear();
    cacheU.clear();
    cacheM.clear();
    for(auto &C : contacts)
    {
        if(C.M(0)!=0.0 || C.M(1)!=0.0 || C.M(2)!=0.0)
        cacheM[C.key] = C.n*C.M(0) + C.t1*C.M(1) + C.t2*C.M(2);

        if(C.P(0)>0.0)
        cacheP[C.key] = C.n*C.P(0) + C.t1*C.P(1) + C.t2*C.P(2);

        if(C.speculative && C.P(0)>0.0)
        cacheU[C.key] = C.un0;
    }
}

bool dem_core::mine(int a, int b) const
{
    const dem_body &A = bodies[a], &B = bodies[b];

    if(A.ghost && B.ghost)
    return false;

    // replicated - replicated: rank 0
    if(A.tier==1 && B.tier==1)
    return myrank==0;

    // replicated - distributed: owner of the distributed particle
    if(A.tier==1)
    return B.owner==myrank;
    if(B.tier==1)
    return A.owner==myrank;

    // distributed - distributed: owner of the lower global id
    return (A.id<B.id ? A.owner : B.owner)==myrank;
}

// ---------------------------------------------------------------------------------------------
// checkpoints (P 48, I 45): the warm-start caches, in the order of the keys
// ---------------------------------------------------------------------------------------------

void dem_core::cache_state(vector<double> &v) const
{
    vector<uint64_t> kp, ku;
    for(const auto &e : cacheP) kp.push_back(e.first);
    for(const auto &e : cacheU) ku.push_back(e.first);
    std::sort(kp.begin(),kp.end());
    std::sort(ku.begin(),ku.end());

    v.push_back(double(kp.size()));
    for(uint64_t k : kp)
    {
        const dem_vec &P = cacheP.at(k);
        v.push_back(double(k>>32)); v.push_back(double(k&0xffffffffULL));
        v.push_back(P(0)); v.push_back(P(1)); v.push_back(P(2));
    }
    v.push_back(double(ku.size()));
    for(uint64_t k : ku)
    {
        v.push_back(double(k>>32)); v.push_back(double(k&0xffffffffULL));
        v.push_back(cacheU.at(k));
    }

    // angular impulses of the rolling and twisting friction: only if there are any, so that the
    // checkpoint of a run without them is unchanged
    if(cacheM.empty())
    return;
    vector<uint64_t> km;
    for(const auto &e : cacheM) km.push_back(e.first);
    std::sort(km.begin(),km.end());
    v.push_back(double(km.size()));
    for(uint64_t k : km)
    {
        const dem_vec &M = cacheM.at(k);
        v.push_back(double(k>>32)); v.push_back(double(k&0xffffffffULL));
        v.push_back(M(0)); v.push_back(M(1)); v.push_back(M(2));
    }
}

void dem_core::cache_restore(const vector<double> &v, size_t &pos)
{
    auto key = [&](){ const uint64_t hi = uint64_t(v[pos]), lo = uint64_t(v[pos+1]); pos += 2; return (hi<<32)|lo; };
    cacheP.clear();
    cacheU.clear();
    const size_t np = size_t(v[pos++]);
    for(size_t n=0; n<np; ++n)
    {
        const uint64_t k = key();
        cacheP[k] = dem_vec(v[pos],v[pos+1],v[pos+2]);
        pos += 3;
    }
    const size_t nu = size_t(v[pos++]);
    for(size_t n=0; n<nu; ++n)
    {
        const uint64_t k = key();
        cacheU[k] = v[pos++];
    }
    cacheM.clear();
    if(pos>=v.size())
    return;
    const size_t nm = size_t(v[pos++]);
    for(size_t n=0; n<nm; ++n)
    {
        const uint64_t k = key();
        cacheM[k] = dem_vec(v[pos],v[pos+1],v[pos+2]);
        pos += 3;
    }
}
