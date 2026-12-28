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

// contact detection of the DEM core: broad phase, narrow phase of a body pair, wall planes, and the
// reduction of the contact points of a patch. A file of its own beside the solver (dem_core.cpp): with
// both in one file GCC stopped inlining the 3 x 3 operations of the solver sweeps (2.5 times the time
// in dem_core::sweep).

// ---------------------------------------------------------------------------------------------
// contact detection
// ---------------------------------------------------------------------------------------------

// contact margin of a particle velocity bound
double dem_core::margin_of(double vb) const
{
    return 1.5*vb*dtstep + gravity.norm()*dtstep*dtstep + 2.0*slop;
}

// margin of the contacts of a pair, of a particle with a wall plane (b = -2-plane); other walls: the
// margin of the step
double dem_core::pair_margin(int a, int b) const
{
    if(marginmode==0 || vbound.size()!=bodies.size() || b==-1)
    return marginstep;
    return margin_of(b>=0 ? std::max(vbound[a],vbound[b]) : vbound[a]);
}

void dem_core::detect(double margin)
{
    int N = bodies.size();

    // contact margin per pair (marginmode 1). The margin has to cover what two particles can close in this
    // step, with the velocities after the impulses of the step. One margin from the fastest particle of the
    // case does that for all pairs, but a single falling stone then gives every pair of a pile at rest the
    // margin of its fall, and most contacts of the step are pairs that cannot touch. Here each particle has a
    // velocity bound: its own velocity, and what a neighbour within reach can pass on to it in a collision,
    // (1+e) m_a/(m_a+m_b) of the bound of the neighbour (the velocity change of b in a central impact; all of
    // it for e = 1 and equal masses, so a row of elastic spheres has the bound of the striker throughout,
    // and it falls from neighbour to neighbour otherwise). The pairs come from the broad phase with the
    // margin of the step; a pair is within reach if its bounding spheres are closer than its margin.
    if(marginmode==1 && !pairlist)
    {
        vbound.assign(N,0.0);
        // distributed: a ghost or replicated particle may have been reached on another rank
        for(int n=0; n<N; ++n)
        {
            const dem_body &B = bodies[n];
            if(!B.active)
            continue;
            vbound[n] = B.fixed ? 0.0 : B.v.norm() + shapes[B.shape].rbound*B.w.norm();
            if(hk && (B.ghost || B.tier==1))
            vbound[n] = std::max(vbound[n],vmaxstep);
        }

        if(N<2)
        return;

        pairs.clear();
        pairlist = true;
        detect(margin);
        pairlist = false;

        const size_t np = pairs.size();
        vector<double> sg(np), fab(np), fba(np);
        for(size_t k=0; k<np; ++k)
        {
            const dem_body &A = bodies[pairs[k].first], &B = bodies[pairs[k].second];
            sg[k] = (A.x-B.x).norm() - shapes[A.shape].rbound - shapes[B.shape].rbound;
            double e = 0.5*(mats[A.mat].restitution + mats[B.mat].restitution);
            // share of the bound of a that b can get, and of b that a can get
            fab[k] = B.fixed ? 0.0 : (A.fixed ? 0.0 : (1.0+e)*A.m/(A.m+B.m));
            fba[k] = A.fixed ? 0.0 : (B.fixed ? 0.0 : (1.0+e)*B.m/(A.m+B.m));
            fab[k] = std::min(fab[k],1.0);
            fba[k] = std::min(fba[k],1.0);
        }
        for(int it=0; it<1000; ++it)
        {
            bool changed = false;
            for(size_t k=0; k<np; ++k)
            {
                int a = pairs[k].first, b = pairs[k].second;
                if(sg[k] >= margin_of(std::max(vbound[a],vbound[b])))
                continue;
                if(fab[k]*vbound[a] > vbound[b]*(1.0+1.0e-12)) {vbound[b] = fab[k]*vbound[a]; changed = true;}
                if(fba[k]*vbound[b] > vbound[a]*(1.0+1.0e-12)) {vbound[a] = fba[k]*vbound[b]; changed = true;}
            }
            if(!changed)
            break;
        }

        // in pieces, whose contacts are put together in the order of the pairs
        const int piece = parfor ? 64 : std::max(int(np),1), npc = (int(np)+piece-1)/piece;
        if(npc<=1)
        {
            for(size_t k=0; k<np; ++k)
            {
                int a = pairs[k].first, b = pairs[k].second;
                double pm = pair_margin(a,b);
                if(sg[k] < pm)
                narrow(a,b,pm,contacts,nwork);
            }
            return;
        }
        vector<vector<dem_contact>> found(npc);
        each(npc,[&](int q)
        {
            narrow_work w;
            for(size_t k=size_t(q)*piece; k<std::min(np,size_t(q+1)*piece); ++k)
            {
                int a = pairs[k].first, b = pairs[k].second;
                double pm = pair_margin(a,b);
                if(sg[k] < pm)
                narrow(a,b,pm,found[q],w);
            }
        });
        for(auto &f : found)
        contacts.insert(contacts.end(),f.begin(),f.end());
        return;
    }

    if(N<2)
    return;

    double rmax=0.0;
    for(auto &B : bodies)
    if(B.active)
    rmax = std::max(rmax,shapes[B.shape].rbound);

    auto test = [&](int a, int b)
    {
        const dem_body &A = bodies[a], &Bb = bodies[b];
        if(!A.active || !Bb.active)
        return;
        if(A.fixed && Bb.fixed)
        return;
        // a floating body (6DOF): not with another one, and with a fixed particle only if it can move
        if(A.structure || Bb.structure)
        {
            const dem_body &S = A.structure ? A : Bb, &O = A.structure ? Bb : A;
            if(O.structure || (O.fixed && S.mov.isZero() && S.mow.isZero()))
            return;
        }
        if(!mine(a,b))
        return;
        double rs = shapes[A.shape].rbound + shapes[Bb.shape].rbound + margin;
        if((A.x-Bb.x).squaredNorm() < rs*rs)
        {
            if(pairlist)
            pairs.push_back({a,b});
            else
            narrow(a,b,margin,contacts,nwork);
        }
    };

    if(N<=64 || broadphase==0)
    {
        for(int a=0; a<N; ++a)
        for(int b=a+1; b<N; ++b)
        test(a,b);
        return;
    }

    // sizes: particles with a bounding radius above twice the median are "large". The cell of the hash
    // grid follows the small ones; without large ones this is the grid of all particles as before.
    vector<double> rad;
    rad.reserve(N);
    for(auto &B : bodies)
    if(B.active)
    rad.push_back(shapes[B.shape].rbound);

    double rcut = rmax;
    if(rad.size()>0)
    {
        std::nth_element(rad.begin(),rad.begin()+rad.size()/2,rad.end());
        rcut = 2.0*rad[rad.size()/2];
    }

    vector<int> large;
    double rsmall = 0.0;
    if(rmax>rcut)
    {
        for(int a=0; a<N; ++a)
        if(bodies[a].active)
        {
            double r = shapes[bodies[a].shape].rbound;
            if(r>rcut)
            large.push_back(a);
            else
            rsmall = std::max(rsmall,r);
        }
    }
    else
    rsmall = rmax;

    vector<char> islarge;
    if(large.size()>0)
    {
        islarge.assign(N,0);
        for(int a : large)
        islarge[a] = 1;
    }

    // uniform hash grid of the small particles
    double h = 2.0*rsmall + margin;
    unordered_map<uint64_t,vector<int>> cells;
    auto ckey = [](long long ix, long long iy, long long iz)
    {
        return uint64_t((ix & 0x1FFFFF) | ((iy & 0x1FFFFF)<<21) | ((iz & 0x1FFFFF)<<42));
    };

    vector<long long> cx(N),cy(N),cz(N);
    int nsmall = 0;
    for(int a=0; a<N; ++a)
    {
        if(large.size()>0 && (islarge[a] || !bodies[a].active))
        continue;
        cx[a] = (long long)floor(bodies[a].x(0)/h);
        cy[a] = (long long)floor(bodies[a].x(1)/h);
        cz[a] = (long long)floor(bodies[a].x(2)/h);
        cells[ckey(cx[a],cy[a],cz[a])].push_back(a);
        ++nsmall;
    }

    for(int a=0; a<N; ++a)
    {
        if(large.size()>0 && (islarge[a] || !bodies[a].active))
        continue;
        for(int di=-1; di<=1; ++di)
        for(int dj=-1; dj<=1; ++dj)
        for(int dk=-1; dk<=1; ++dk)
        {
            auto it = cells.find(ckey(cx[a]+di,cy[a]+dj,cz[a]+dk));
            if(it==cells.end())
            continue;
            for(int b : it->second)
            if(b>a)
            test(a,b);
        }
    }

    if(large.size()==0)
    return;

    // large - small: the cells in the bounding box of the large particle, or all small particles if
    // that is the shorter list.
    for(int a : large)
    {
        double R = shapes[bodies[a].shape].rbound + rsmall + margin;
        long long lo[3],hi[3];
        double ncell = 1.0;
        for(int d=0; d<3; ++d)
        {
            lo[d] = (long long)floor((bodies[a].x(d)-R)/h);
            hi[d] = (long long)floor((bodies[a].x(d)+R)/h);
            ncell *= double(hi[d]-lo[d]+1);
        }

        if(ncell > double(nsmall) || ncell > double(cells.size()))
        {
            for(auto &cl : cells)
            for(int b : cl.second)
            test(std::min(a,b),std::max(a,b));
            continue;
        }

        for(long long ix=lo[0]; ix<=hi[0]; ++ix)
        for(long long iy=lo[1]; iy<=hi[1]; ++iy)
        for(long long iz=lo[2]; iz<=hi[2]; ++iz)
        {
            auto it = cells.find(ckey(ix,iy,iz));
            if(it==cells.end())
            continue;
            for(int b : it->second)
            test(std::min(a,b),std::max(a,b));
        }
    }

    // large - large: a second grid with the cell of the largest particle
    int NL = large.size();
    if(NL<=64)
    {
        for(int i=0; i<NL; ++i)
        for(int j=i+1; j<NL; ++j)
        test(large[i],large[j]);
        return;
    }

    double hl = 2.0*rmax + margin;
    unordered_map<uint64_t,vector<int>> lcells;
    for(int a : large)
    {
        cx[a] = (long long)floor(bodies[a].x(0)/hl);
        cy[a] = (long long)floor(bodies[a].x(1)/hl);
        cz[a] = (long long)floor(bodies[a].x(2)/hl);
        lcells[ckey(cx[a],cy[a],cz[a])].push_back(a);
    }

    for(int a : large)
    for(int di=-1; di<=1; ++di)
    for(int dj=-1; dj<=1; ++dj)
    for(int dk=-1; dk<=1; ++dk)
    {
        auto it = lcells.find(ckey(cx[a]+di,cy[a]+dj,cz[a]+dk));
        if(it==lcells.end())
        continue;
        for(int b : it->second)
        if(b>a)
        test(a,b);
    }
}

void dem_core::each(int n, const std::function<void(int)> &f) const
{
    if(parfor && n>1)
    parfor(n,f);
    else
    for(int i=0; i<n; ++i)
    f(i);
}

void dem_core::narrow(int a, int b, double margin, vector<dem_contact> &contacts, narrow_work &w)
{
    vector<double> &edgephi = w.edgephi, &nodephi = w.nodephi;
    vector<dem_vec> &nodey = w.nodey;
    vector<char> &nodeyset = w.nodeyset;
    const dem_body &A = bodies[a], &B = bodies[b];
    const dem_shape &SA = shapes[A.shape], &SB = shapes[B.shape];

    double mu = 0.5*(mats[A.mat].friction + mats[B.mat].friction);
    double e  = 0.5*(mats[A.mat].restitution + mats[B.mat].restitution);

    auto add = [&](int ca, int cb, int feature, const dem_vec &x, const dem_vec &n, double gap, bool keep=false)
    {
        dem_contact C;
        C.a = ca;
        C.b = cb;
        C.key = make_key(bodies[ca].id,bodies[cb].id,feature);
        C.x = x;
        C.n = n;
        C.gap = gap;
        C.mu = mu;
        C.e = e;
        C.keep = keep;
        contacts.push_back(C);
    };

    // sphere - sphere
    if(SA.type==DEM_SPHERE && SB.type==DEM_SPHERE)
    {
        dem_vec d = A.x - B.x;
        double dist = d.norm();
        double gap = dist - SA.dim(0) - SB.dim(0);
        if(gap<margin)
        {
            // (nearly) coincident centres: no direction from the centres, separate along z as the
            // sphere level set does (sdf_grad); the sign from the particle ids, so that every rank
            // and either order of the pair give the same normal
            dem_vec n;
            if(dist>1.0e-12*(SA.dim(0)+SB.dim(0)))
            n = d/dist;
            else
            n = A.id>B.id ? dem_vec(dem_vec::UnitZ()) : dem_vec(-dem_vec::UnitZ());
            
            add(a,b,0,B.x + n*(SB.dim(0)+0.5*gap),n,gap);
        }
        return;
    }

    // sphere - general: sphere centre against the level set of the other body
    if(SA.type==DEM_SPHERE || SB.type==DEM_SPHERE)
    {
        int s = SA.type==DEM_SPHERE ? a : b;
        int g = SA.type==DEM_SPHERE ? b : a;
        const dem_body &Bs = bodies[s], &Bg = bodies[g];
        const dem_shape &Ss = shapes[Bs.shape], &Sg = shapes[Bg.shape];
        double r = Ss.dim(0);

        dem_vec y = Bg.R.transpose()*(Bs.x - Bg.x);
        if(y.norm() > Sg.rbound + r + margin)
        return;

        if(Sg.hull() && Sg.box_distance(y) > r + margin)
        return;

        double gap = Sg.sdf(y) - r;

        // a hull: every face and edge that the sphere touches (in the corner between a deck and a wall
        // there are two). With the centre inside the hull the shortest way out, as for the other shapes
        if(Sg.hull() && gap<margin && gap>-r)
        {
            Sg.hull_touch(y,r+margin,w.touch);
            for(const dem_shape::hull_point &H : w.touch)
            {
                dem_vec n = Bg.R*H.n;
                add(s,g,H.feature,Bs.x - n*(r+0.5*(H.d-r)),n,H.d-r);
            }
            if(!w.touch.empty())
            return;
        }

        if(gap<margin)
        {
            // hollow STL shape: in an inner corner the sphere touches several faces
            dem_vec nf[3];
            double gf[3];
            int nc = Sg.hollow_faces(y,r,margin,nf,gf);
            for(int q=0; q<nc; ++q)
            {
                dem_vec n = Bg.R*nf[q];
                // feature: the direction of the face in the body frame, which stays with the face
                int k = 0;
                for(int d=1; d<3; ++d)
                if(fabs(nf[q](d))>fabs(nf[q](k)))
                k = d;
                add(s,g,1 + 6*q + 2*k + (nf[q](k)>0.0 ? 0 : 1),Bs.x - n*(r+0.5*gf[q]),n,gf[q]);
            }
            if(nc!=0)
            return;

            dem_vec n = Bg.R*Sg.sdf_grad(y);
            add(s,g,0,Bs.x - n*(r+0.5*gap),n,gap);
        }
        return;
    }

    // a hull: most particles within its bounding sphere are far from its surface
    if(SA.hull() || SB.hull())
    {
        const dem_body &H = SA.hull() ? A : B, &O = SA.hull() ? B : A;
        const dem_shape &SH = SA.hull() ? SA : SB, &SO = SA.hull() ? SB : SA;
        dem_vec y = H.R.transpose()*(O.x - H.x);
        if(SH.box_distance(y) > SO.rbound + margin || SH.sdf(y) > SO.rbound + margin)
        return;
    }

    // two STL shapes: their boxes (body frames) farther apart than the margin along one of the six box
    // axes
    if(SA.type==DEM_MESH && SB.type==DEM_MESH)
    {
        dem_vec ca = 0.5*(SA.bblo+SA.bbhi), ea = 0.5*(SA.bbhi-SA.bblo);
        dem_vec cb = 0.5*(SB.bblo+SB.bbhi), eb = 0.5*(SB.bbhi-SB.bblo);
        dem_mat Rab = A.R.transpose()*B.R;            // frame of B in the frame of A
        dem_vec t = A.R.transpose()*(B.x - A.x) + Rab*cb - ca;   // centre of the box of B in the frame of A, from the centre of the box of A
        dem_mat Q = Rab.cwiseAbs();
        for(int q=0; q<3; ++q)
        {
            // axis q of A, axis q of B
            if(fabs(t(q)) - ea(q) - Q.row(q).dot(eb) > margin)
            return;
            if(fabs(Rab.col(q).dot(t)) - eb(q) - Q.col(q).dot(ea) > margin)
            return;
        }
    }

    bool boxmanifold = false;

    // box - box: separating axes. The axis of the largest separation (least penetration) tells what
    // touches: a face of one box (the face of the other box that looks at it is clipped against it: the
    // contact polygon, all points with the face normal), or two crossing edges. Node contacts are not
    // used for box pairs: a node on an edge of the other box has no defined normal there (the edges of
    // two stacked boxes coincide), and crossing edges meet only after they have passed each other.
    if(SA.type==DEM_BOX && SB.type==DEM_BOX)
    {
        size_t nbefore = contacts.size();
        dem_vec t = B.x - A.x;
        const dem_mat &RA = A.R, &RB = B.R;

        auto sep = [&](const dem_vec &L)
        {
            double ra = SA.dim(0)*fabs(L.dot(RA.col(0))) + SA.dim(1)*fabs(L.dot(RA.col(1))) + SA.dim(2)*fabs(L.dot(RA.col(2)));
            double rb = SB.dim(0)*fabs(L.dot(RB.col(0))) + SB.dim(1)*fabs(L.dot(RB.col(1))) + SB.dim(2)*fabs(L.dot(RB.col(2)));
            return fabs(t.dot(L)) - ra - rb;
        };

        double sface = -1.0e30, sedge = -1.0e30;
        int fbest = 0;
        for(int f=0; f<6; ++f)
        {
            double sf = sep(f<3 ? dem_vec(RA.col(f)) : dem_vec(RB.col(f-3)));
            // the faces of A first: a tie (aligned boxes) goes to the same box at every step
            if(sf>sface+1.0e-9*(SA.rbound+SB.rbound))
            {
                sface = sf;
                fbest = f;
            }
        }
        for(int ia=0; ia<3; ++ia)
        for(int ib=0; ib<3; ++ib)
        {
            dem_vec L = RA.col(ia).cross(RB.col(ib));
            double ln = L.norm();
            if(ln<1.0e-6)
            continue;
            sedge = std::max(sedge,sep(L/ln));
        }

        if(std::max(sface,sedge)>=margin)
        return;

        // an edge axis only when it separates clearly better than the best face
        bool edgecase = sedge > sface + 1.0e-3*std::min(SA.dim.minCoeff(),SB.dim.minCoeff());

        // boxes that still approach each other (apart by more than the allowed penetration): the
        // feature that will touch need not be the closest one now (a corner swinging in), so all
        // nodes within the margin are taken as before, and the crossing edges
        bool touching = std::max(sface,sedge) < 2.0*slop;

        if(!edgecase && touching)
        {
            // reference box Rb with its face along nr, incident box Ob
            bool refA = fbest<3;
            int kr = refA ? fbest : fbest-3;
            const dem_body &Rb = refA ? A : B, &Ob = refA ? B : A;
            const dem_shape &SR = refA ? SA : SB, &SO = refA ? SB : SA;
            int ir = refA ? a : b, io = refA ? b : a;
            dem_vec nr = Rb.R.col(kr);
            if(nr.dot(Ob.x - Rb.x)<0.0)
            nr = -nr;

            int ko = 0;
            double amax = -1.0;
            for(int m=0; m<3; ++m)
            if(fabs(Ob.R.col(m).dot(nr))>amax)
            {
                amax = fabs(Ob.R.col(m).dot(nr));
                ko = m;
            }
            double so = Ob.R.col(ko).dot(nr)>0.0 ? -1.0 : 1.0;
            int po = (ko+1)%3, qo = (ko+2)%3;

            // incident face, clipped against the four sides of the reference face
            struct cpt {dem_vec x; int tag;};
            vector<cpt> poly, tmp;
            static const double sp[4] = {1.0,-1.0,-1.0,1.0}, sq[4] = {1.0,1.0,-1.0,-1.0};
            for(int v=0; v<4; ++v)
            poly.push_back({dem_vec(Ob.x + so*SO.dim(ko)*Ob.R.col(ko) + sp[v]*SO.dim(po)*Ob.R.col(po) + sq[v]*SO.dim(qo)*Ob.R.col(qo)),v});

            // the sides of the reference face are moved out by a thousandth of its half widths: the
            // corners of an incident face of the same size (stacked boxes) lie on them, and a drift of
            // 1e-9 m to either side swapped a corner for two clipped points with other feature numbers
            // in every other step, so that the warm start missed half of the contacts (a stack of 40
            // boxes drifted 0.3 mm sideways in 0.2 s)
            int ax[2] = {(kr+1)%3,(kr+2)%3};
            double cliptol = 1.0e-3*std::min(SR.dim(ax[0]),SR.dim(ax[1]));
            for(int pl=0; pl<4 && !poly.empty(); ++pl)
            {
                dem_vec np = (pl%2==0 ? 1.0 : -1.0)*Rb.R.col(ax[pl/2]);
                double hp = SR.dim(ax[pl/2]) + cliptol;
                tmp.clear();
                int nv = poly.size();
                for(int v=0; v<nv; ++v)
                {
                    const cpt &P0 = poly[v], &P1 = poly[(v+1)%nv];
                    double d0 = np.dot(P0.x - Rb.x) - hp, d1 = np.dot(P1.x - Rb.x) - hp;
                    if(d0<=0.0)
                    tmp.push_back(P0);
                    if((d0<=0.0) != (d1<=0.0))
                    tmp.push_back({dem_vec(P0.x + (d0/(d0-d1))*(P1.x-P0.x)), 16 + 2*pl + (d0<=0.0 ? 1 : 0)});
                }
                poly.swap(tmp);
            }

            int fref = ((refA ? 0 : 6) + 2*kr + (nr.dot(Rb.R.col(kr))>0.0 ? 0 : 1))*6 + 2*ko + (so>0.0 ? 0 : 1);
            for(const cpt &P : poly)
            {
                double gap = nr.dot(P.x - Rb.x) - SR.dim(kr);
                if(gap<margin)
                add(io,ir,dem_shape::support_feature + 256 + 32*fref + P.tag,P.x - 0.5*gap*nr,nr,gap);
            }
        }
        else
        {
            // crossing edges: an edge pair is a contact when its closest points lie inside both edges
            // and the direction between them, n = eA x eB, is one that both edges support: -n between
            // the normals of the two faces of A's edge, n between those of B's edge
            double dlim = 0.5*std::min(SA.dim.minCoeff(),SB.dim.minCoeff());
            for(int ea=0; ea<12; ++ea)
            for(int eb=0; eb<12; ++eb)
            {
                // edge: along the axis k, at the signs s1, s2 of the half extents of the other two axes
                int ka = ea/4, ia = (ka+1)%3, ja = (ka+2)%3;
                int kb = eb/4, ib = (kb+1)%3, jb = (kb+2)%3;
                double sa1 = (ea&1) ? 1.0 : -1.0, sa2 = (ea&2) ? 1.0 : -1.0;
                double sb1 = (eb&1) ? 1.0 : -1.0, sb2 = (eb&2) ? 1.0 : -1.0;

                dem_vec dA = A.R.col(ka), dB = B.R.col(kb);
                dem_vec n = dA.cross(dB);
                double nn = n.norm();
                if(nn<1.0e-6)
                continue;
                n /= nn;

                dem_vec fa1 = sa1*A.R.col(ia), fa2 = sa2*A.R.col(ja);
                dem_vec fb1 = sb1*B.R.col(ib), fb2 = sb2*B.R.col(jb);
                // n points from B to A
                if(n.dot(fb1)<0.0 || n.dot(fb2)<0.0)
                n = -n;
                if(n.dot(fb1)<0.0 || n.dot(fb2)<0.0 || n.dot(fa1)>0.0 || n.dot(fa2)>0.0)
                continue;

                dem_vec cA = A.x + SA.dim(ia)*fa1 + SA.dim(ja)*fa2;
                dem_vec cB = B.x + SB.dim(ib)*fb1 + SB.dim(jb)*fb2;
                dem_vec w = cA - cB;
                double bb = dA.dot(dB), dd = dA.dot(w), ee = dB.dot(w);
                double den = 1.0 - bb*bb;
                double sA = (bb*ee - dd)/den, sB = (ee - bb*dd)/den;
                // inside both edges; the ends belong to the corners, which are nodes
                if(fabs(sA)>=(1.0-1.0e-6)*SA.dim(ka) || fabs(sB)>=(1.0-1.0e-6)*SB.dim(kb))
                continue;

                dem_vec pA = cA + sA*dA, pB = cB + sB*dB;
                double gap = n.dot(pA - pB);
                if(gap<margin && gap>-dlim)
                add(a,b,dem_shape::support_feature + 16 + 12*ea + eb,0.5*(pA+pB),n,gap,true);
            }
        }

        // in contact: the polygon or the edge pair is the manifold, and of the nodes only those that
        // are still apart (speculative: a face turning onto the other box within the step). Nothing
        // found (corner to corner), or still apart: all nodes
        boxmanifold = touching && contacts.size()>nbefore;
    }

    // general - general: surface nodes of one body against the level set of the other, both ways
    for(int side=0; side<2; ++side)
    {
        int na = side==0 ? a : b;     // node body, receives +P
        int nb = side==0 ? b : a;     // level-set body
        const dem_body &Bn = bodies[na], &Bl = bodies[nb];
        const dem_shape &Sn = shapes[Bn.shape], &Sl = shapes[Bl.shape];

        dem_mat Rrel = Bl.R.transpose()*Bn.R;
        dem_vec trel = Bl.R.transpose()*(Bn.x - Bl.x);
        double rlim = Sl.rbound + margin;

        // STL level-set body: nothing of the node body within the margin of the box around it
        if(Sl.type==DEM_MESH && Sl.box_distance(trel) > Sn.rbound + margin)
        continue;

        // where only "within the margin" is asked, the level set of an STL shape is not evaluated
        // far from its box (dem_shape::sdf_cut). The corners of an STL node body are also the ends of
        // its edges below, which ask up to one interval beyond the margin
        double cutn = margin + Sn.edgehmax;

        // a curved convex body (ellipsoid, side of a cylinder) touches another convex body in one point
        // or along one line. There its surface nodes only find the contact: the deepest of them starts
        // the search for the deepest point of the surface below, and that point is the contact. As
        // contacts of their own they would act like the corners of a polygon (a node ahead of the rolling
        // point takes the load) and give several contacts where one is exact. Against a mesh they stay.
        bool curved = (Sn.type==DEM_ELLIPSOID || Sn.type==DEM_CYLINDER) && Sl.type!=DEM_MESH;
        int qdeep = -1;
        double phideep = 1.0e30;

        if(Sn.type==DEM_MESH)
        {
            nodephi.assign(Sn.nodes.size(),1.0e30);
            nodeyset.assign(Sn.nodes.size(),0);
            nodey.resize(Sn.nodes.size());
        }

        // STL node body: only its corners (dem_shape::corners). The sharp edges are searched below, and
        // the nodes inside its flat faces make no contacts with another body
        bool cornersonly = Sn.type==DEM_MESH && Sn.nodeside.size()==Sn.nodes.size();
        // of a hull the corners and edges near the other body
        const bool hulln = Sn.hull();
        if(hulln)
        Sn.hull_near(Rrel.transpose()*(-trel),rlim,w.cor,w.edg);
        const vector<int> &cor = hulln ? w.cor : Sn.corners;
        size_t nq = cornersonly ? cor.size() : Sn.nodes.size();
        for(size_t iq=0; iq<nq; ++iq)
        {
            size_t q = cornersonly ? size_t(cor[iq]) : iq;

            dem_vec y = trel + Rrel*Sn.nodes[q];
            if(y.squaredNorm() > rlim*rlim)
            continue;

            // ellipsoid as the level-set body: its exact distance costs an iteration. A node outside the
            // ellipsoid scaled by k is at least (k-1) times the smallest semi-axis away from it.
            if(Sl.type==DEM_ELLIPSOID)
            {
                double k2 = (y(0)/Sl.dim(0))*(y(0)/Sl.dim(0)) + (y(1)/Sl.dim(1))*(y(1)/Sl.dim(1)) + (y(2)/Sl.dim(2))*(y(2)/Sl.dim(2));
                double far = (sqrt(k2)-1.0)*Sl.dim.minCoeff();
                if(far>margin && (!curved || far>phideep))
                continue;
            }

            double phi = curved ? Sl.sdf(y) : Sl.sdf_cut(y,cutn);
            if(Sn.type==DEM_MESH)
            {
                nodephi[q] = phi;
                nodey[q] = y;
                nodeyset[q] = 1;
            }
            if(curved && phi<phideep && !Sn.node_contact(q,dem_vec::UnitX()))
            {
                phideep = phi;
                qdeep = int(q);
            }
            if(phi<margin && !(boxmanifold && phi<2.0*slop))
            {
                dem_vec n = Bl.R*Sl.sdf_grad(y);
                if(curved && !Sn.node_contact(q,Bn.R.transpose()*n))
                continue;
                if((Sn.type==DEM_BOX || Sn.type==DEM_CYLINDER) && !Sn.node_normal(q,Bn.R.transpose()*n))
                continue;
                dem_vec xw = Bn.x + Bn.R*Sn.nodes[q];
                add(na,nb,int(q) | (side<<23),xw - 0.5*phi*n,n,phi);
            }
        }

        // STL node body, sharp edges: an edge touches a convex body in one point, and where it lies along
        // a flat face its two corners carry it. So an edge makes a contact only where the level set has
        // a minimum along it, between its corners: at that point, and only if the point is deeper than
        // the straight line between the two corners by more than the slop. The level set is sampled at
        // the ends of the ns intervals of the edge and the minimum is searched between the samples; the
        // sample itself may be farther than the margin while the edge already crosses the other body
        // between two samples, so a sample within the margin plus one interval is searched.
        // The nodes on the edges as contacts gave 19 contacts per stone, and missed such crossings.
        if(Sn.type==DEM_MESH)
        for(size_t ie=0; ie<(hulln ? w.edg.size() : Sn.edgens.size()); ++ie)
        {
            const size_t ed = hulln ? size_t(w.edg[ie]) : ie;
            const dem_vec &ea = Sn.edgeend[2*ed], &eb = Sn.edgeend[2*ed+1];
            int ns = Sn.edgens[ed];

            // the ends in the frame of the level-set body: once per corner (several edges meet there)
            dem_vec ya, yb;
            for(int en=0; en<2; ++en)
            {
                int qn = Sn.edgenode[2*ed+en];
                dem_vec &ye = en==0 ? ya : yb;
                if(qn<0)
                ye = trel + Rrel*(en==0 ? ea : eb);
                else
                {
                    if(!nodeyset[qn])
                    {
                        nodey[qn] = trel + Rrel*Sn.nodes[qn];
                        nodeyset[qn] = 1;
                    }
                    ye = nodey[qn];
                }
            }

            double len = (yb-ya).norm();
            double h = len/double(ns);
            if((0.5*(ya+yb)).squaredNorm() > (rlim + 0.5*len)*(rlim + 0.5*len))
            continue;

            // STL level-set body: the edge on one side of its box, farther than the margin and half an interval
            if(Sl.type==DEM_MESH)
            {
                double far = margin + 0.5*h;
                bool out = false;
                for(int q=0; q<3; ++q)
                if(std::min(ya(q),yb(q)) > Sl.bbhi(q)+far || std::max(ya(q),yb(q)) < Sl.bblo(q)-far)
                out = true;
                if(out)
                continue;
            }

            vector<double> &p = edgephi;
            p.resize(ns+1);

            // far from the other body: the level set in the middle of the edge tells. It changes by at
            // most the distance, so between two samples a and b it is not below (a + b - h)/2, and a
            // minimum below the margin needs a sample between the corners, not above its neighbours,
            // within the margin and half an interval. The corners have their level set from the nodes above
            int sm = ns/2;
            double farm = margin + 0.5*h + double(std::max(sm-1,ns-1-sm))*h;
            // the edge of a hull can be long against the other body: only the part that passes it is sampled
            int s0 = 0, s1 = ns;
            if(hulln)
            {
                std::fill(p.begin(),p.end(),1.0e30);
                double tm = -ya.dot(yb-ya)/(len*len);
                double d2 = (ya + tm*(yb-ya)).squaredNorm(), rr = rlim + 2.0*h;
                if(d2>=rr*rr)
                continue;
                double dt = sqrt(rr*rr-d2)/len;
                s0 = int(std::max(0.0,floor((tm-dt)*double(ns))));
                s1 = int(std::min(double(ns),ceil((tm+dt)*double(ns))));
                sm = -1;
            }
            else
            {
                p[sm] = Sl.sdf_cut(ya + (double(sm)/double(ns))*(yb-ya),farm);
                if(p[sm] >= farm)
                continue;
            }

            bool close = false;
            for(int si=s0; si<=s1; ++si)
            {
                if(si==0 || si==ns)
                {
                    int qn = Sn.edgenode[2*ed + (si==0 ? 0 : 1)];
                    p[si] = (qn>=0 && nodephi[qn]<1.0e29) ? nodephi[qn] : Sl.sdf_cut(si==0 ? ya : yb,cutn);
                    if(qn>=0)
                    nodephi[qn] = p[si];
                }
                else
                if(si!=sm)
                p[si] = Sl.sdf_cut(ya + (double(si)/double(ns))*(yb-ya),margin+0.5*h);

                if(si>0 && si<ns && p[si] < margin+0.5*h)
                close = true;
            }
            if(!close)
            continue;

            int found = 0;
            for(int si=std::max(1,s0); si<std::min(ns,s1+1); ++si)
            {
                if(p[si]>=margin+0.5*h || p[si]>p[si-1] || p[si]>=p[si+1])
                continue;
                if(std::min(p[si-1],p[si+1]) + p[si] - h >= 2.0*margin)
                continue;
                double lo = double(si-1)/double(ns), hi = double(si+1)/double(ns);

                // golden section: one level set per step. Ended when the minimum cannot come below the
                // margin any more (it is not lower than the lower of the two values by more than the
                // length of the bracket)
                const double gr = 0.6180339887498949;
                double m1 = hi - gr*(hi-lo), m2 = lo + gr*(hi-lo);
                double f1 = Sl.sdf(ya + m1*(yb-ya)), f2 = Sl.sdf(ya + m2*(yb-ya));
                bool reach = true;
                for(int it=0; it<16; ++it)
                {
                    if(std::min(f1,f2) - (hi-lo)*len >= margin)
                    {
                        reach = false;
                        break;
                    }
                    if(f1<f2)
                    {
                        hi = m2;
                        m2 = m1;
                        f2 = f1;
                        m1 = hi - gr*(hi-lo);
                        f1 = Sl.sdf(ya + m1*(yb-ya));
                    }
                    else
                    {
                        lo = m1;
                        m1 = m2;
                        f1 = f2;
                        m2 = lo + gr*(hi-lo);
                        f2 = Sl.sdf(ya + m2*(yb-ya));
                    }
                }
                if(!reach)
                continue;
                double t = 0.5*(lo+hi);
                dem_vec y = ya + t*(yb-ya);
                double phi = Sl.sdf(y);
                if(phi<margin && phi < p[0] + t*(p[ns]-p[0]) - slop && !(boxmanifold && phi<2.0*slop))
                {
                    // an edge lying along a flat face: the level set is the same along a part of the
                    // edge, and the place of the minimum on it is arbitrary. The part within the slop of
                    // the minimum is searched (to each side: over the samples to the first above it,
                    // then by bisection). Longer than a quarter of an interval: its two ends are the
                    // contacts; an end at a corner of the edge is left to the corner
                    double level = phi + slop;
                    double tend[2] = {t,t};
                    bool corner[2] = {false,false};
                    // (first an eighth of an interval to each side: the level set rises away from a
                    // minimum, so above the level at both the part is shorter than a quarter)
                    bool wide = false;
                    for(int dir=0; dir<2 && !wide; ++dir)
                    {
                        double tq = t + (dir==0 ? -0.125 : 0.125)/double(ns);
                        if(tq<=0.0 || tq>=1.0 || Sl.sdf(ya + tq*(yb-ya))<=level)
                        wide = true;
                    }
                    for(int dir=0; dir<2 && wide; ++dir)
                    {
                        int k = dir==0 ? int(floor(t*double(ns))) : int(ceil(t*double(ns)));
                        while(k>0 && k<ns && p[k]<=level)
                        k += dir==0 ? -1 : 1;
                        corner[dir] = p[k]<=level;
                        tend[dir] = double(k)/double(ns);
                        if(!corner[dir])
                        {
                            double in = t, out = tend[dir];
                            for(int it=0; it<16; ++it)
                            {
                                double m = 0.5*(in+out);
                                if(Sl.sdf(ya + m*(yb-ya))<=level)
                                in = m;
                                else
                                out = m;
                            }
                            tend[dir] = in;
                        }
                    }
                    bool line = (tend[1]-tend[0])*double(ns) > 0.25;

                    for(int dir=0; dir<(line ? 2 : 1); ++dir)
                    {
                        if(line && corner[dir])
                        continue;
                        double tc = line ? tend[dir] : t;
                        dem_vec yc = ya + tc*(yb-ya);
                        double phic = line ? Sl.sdf(yc) : phi;

                        // normal: a minimum along the edge lies where the level set has a kink (the edge
                        // crosses an edge of the other body: one face normal on each side; grid level
                        // set: at the cell faces), and there the gradient jumps with the last digit of t.
                        // The gradients a little to both sides are combined so that the normal is across
                        // the edge, as it is in a smooth minimum (for two edges: across both)
                        dem_vec e1 = (yb-ya)/double(ns);
                        dem_vec gp = Sl.sdf_grad(yc + 0.05*e1), gm = Sl.sdf_grad(yc - 0.05*e1);
                        double dp = std::max(gp.dot(e1),0.0), dm = std::max(-gm.dot(e1),0.0);
                        dem_vec g = dp+dm > 1.0e-9*h ? dem_vec(dp*gm + dm*gp) : dem_vec(gp+gm);
                        if(g.norm()>1.0e-12)
                        g.normalize();
                        else
                        g = Sl.sdf_grad(yc);

                        dem_vec n = Bl.R*g;
                        dem_vec xw = Bn.x + Bn.R*(ea + tc*(eb-ea));
                        // feature: the edge and the end (it stays while the point moves along the edge);
                        // a second minimum of the same edge (other body not convex): its sample
                        int id = int(Sn.nodes.size()) + 2*(found==0 ? int(ed) : int(Sn.edgens.size()) + int(ed)*8 + si%8) + dir;
                        add(na,nb,id | (side<<23),xw - 0.5*phic*n,n,phic);
                    }
                    ++found;
                }
            }
        }

        // deepest point of a curved or meshed node body on the other body (dem_shape::support): where
        // its surface is farthest against the normal of the level set. Started with the normal at the
        // centroid of the node body and repeated with the normal at the point found; exact after one
        // step on a flat face. Between the nodes the body would rest on two of them
        dem_vec ys[2];
        int fs[2];
        // (not for an STL polyhedron: its deepest point is a corner or lies on an edge, see above)
        // (nor for a hull, all its edges are searched)
        if(trel.squaredNorm() <= (rlim+Sn.rbound)*(rlim+Sn.rbound) && !(Sn.type==DEM_MESH && (Sn.polyhedron || hulln)))
        {
            // a line of support (cylinder on its side): on a curved body the deepest point lies between
            // its ends (crossed cylinders); the level set is convex along the line for a convex body
            auto linemin = [&]()
            {
                dem_vec y0 = trel + Rrel*ys[0], y1 = trel + Rrel*ys[1];
                double lo=0.0, hi=1.0;
                for(int it=0; it<24; ++it)
                {
                    double m1 = lo + (hi-lo)/3.0, m2 = hi - (hi-lo)/3.0;
                    if(Sl.sdf(y0 + m1*(y1-y0)) < Sl.sdf(y0 + m2*(y1-y0)))
                    hi = m2;
                    else
                    lo = m1;
                }
                return 0.5*(lo+hi);
            };

            dem_vec g = Sl.sdf_grad(trel);
            int ns = 0;
            double sm = 0.5;

            if(curved)
            {
                // deepest point of the surface of the node body in the level set: the surface point with
                // the outward normal d (dem_shape::support), d towards -grad phi there. Fixed-point steps
                // with a step length that is halved until the point is deeper, started from the better of
                // the direction at the centroid and the normal of the deepest node. So the result is
                // never above the deepest node, whatever the two curvatures are.
                auto depth = [&](const dem_vec &d, double &s) -> double
                {
                    int n2 = Sn.support(d,ys,fs);
                    if(n2==0)
                    return 1.0e30;
                    ns = n2;
                    s = 0.5;
                    if(n2==2)
                    s = linemin();
                    return Sl.sdf(n2==2 ? dem_vec(trel + Rrel*(ys[0] + s*(ys[1]-ys[0]))) : dem_vec(trel + Rrel*ys[0]));
                };
                auto point = [&](const dem_vec &d, double s) -> dem_vec
                {
                    int n2 = Sn.support(d,ys,fs);
                    return n2==2 ? dem_vec(trel + Rrel*(ys[0] + s*(ys[1]-ys[0]))) : dem_vec(trel + Rrel*ys[0]);
                };

                dem_vec d = -(Rrel.transpose()*g);
                double s = 0.5;
                double f = depth(d,s);
                if(qdeep>=0)
                {
                    dem_vec dn = Sn.sdf_grad(Sn.nodes[qdeep]);
                    double s2 = 0.5;
                    double f2 = depth(dn,s2);
                    if(f2<f)
                    {
                        d = dn;
                        f = f2;
                        s = s2;
                    }
                }

                for(int it=0; it<12 && f<1.0e29; ++it)
                {
                    dem_vec t = -(Rrel.transpose()*Sl.sdf_grad(point(d,s)));
                    bool better = false;
                    double al = 1.0;
                    for(int ls=0; ls<6 && !better; ++ls)
                    {
                        dem_vec dt = d + al*(t-d);
                        double nrm = dt.norm();
                        if(nrm>1.0e-12)
                        {
                            dt /= nrm;
                            double s2 = 0.5;
                            double f2 = depth(dt,s2);
                            if(f2 < f - 1.0e-14*Sn.rbound)
                            {
                                d = dt;
                                f = f2;
                                s = s2;
                                better = true;
                            }
                        }
                        al *= 0.5;
                    }
                    if(!better)
                    break;
                }

                ns = f<1.0e29 ? Sn.support(d,ys,fs) : 0;
                sm = s;
                if(ns==2)
                sm = linemin();

                // the deepest node below the point found (it should not happen): the node is the contact
                if(qdeep>=0 && phideep<margin && phideep < f - 1.0e-9*Sn.rbound)
                {
                    dem_vec y = trel + Rrel*Sn.nodes[qdeep];
                    dem_vec n = Bl.R*Sl.sdf_grad(y);
                    dem_vec xw = Bn.x + Bn.R*Sn.nodes[qdeep];
                    add(na,nb,qdeep | (side<<23),xw - 0.5*phideep*n,n,phideep,true);
                }
            }
            else
            for(int it=0; it<4; ++it)
            {
                ns = Sn.support(-(Rrel.transpose()*g),ys,fs);
                if(ns==0)
                break;
                if(ns==2)
                sm = linemin();
                dem_vec ym = ns==2 ? dem_vec(trel + Rrel*(ys[0] + sm*(ys[1]-ys[0]))) : dem_vec(trel + Rrel*ys[0]);
                dem_vec gn = Sl.sdf_grad(ym);
                bool same = gn.dot(g)>1.0-1.0e-12;
                g = gn;
                if(same)
                break;
            }

            if(ns==2)
            {
                dem_vec y0 = trel + Rrel*ys[0], y1 = trel + Rrel*ys[1];
                dem_vec y = y0 + sm*(y1-y0);
                double phi = Sl.sdf(y);
                if(phi<margin && sm>1.0e-3 && sm<1.0-1.0e-3 && phi<std::min(Sl.sdf(y0),Sl.sdf(y1))-1.0e-9*Sn.rbound)
                {
                    dem_vec n = Bl.R*Sl.sdf_grad(y);
                    dem_vec xw = Bn.x + Bn.R*(ys[0] + sm*(ys[1]-ys[0]));
                    add(na,nb,dem_shape::support_feature + 2 + (side<<26),xw - 0.5*phi*n,n,phi,true);
                }
            }

            for(int q=0; q<ns; ++q)
            {
                dem_vec y = trel + Rrel*ys[q];
                double phi = Sl.sdf(y);
                if(phi<margin)
                {
                    dem_vec n = Bl.R*Sl.sdf_grad(y);
                    dem_vec xw = Bn.x + Bn.R*ys[q];
                    add(na,nb,fs[q] + (side<<26),xw - 0.5*phi*n,n,phi,true);
                }
            }
        }
    }
}

void dem_core::planes_contacts(double marginall)
{
    for(size_t pl=0; pl<planes.size(); ++pl)
    {
        const dem_plane &P = planes[pl];

        for(size_t nb=0; nb<bodies.size(); ++nb)
        {
            const dem_body &B = bodies[nb];
            if(!B.active || B.fixed || B.ghost || B.structure)
            continue;
            if(B.tier==1 && myrank!=0)
            continue;

            const double margin = pair_margin(nb,-2-int(pl));
            const dem_shape &S = shapes[B.shape];
            double dc = P.n.dot(B.x) - P.d;
            if(dc > S.rbound + margin)
            continue;

            double mu = 0.5*(mats[B.mat].friction + wallmat.friction);
            double e  = 0.5*(mats[B.mat].restitution + wallmat.restitution);

            auto add = [&](int feature, const dem_vec &x, double gap, bool keep=false)
            {
                dem_contact C;
                C.a = nb;
                C.b = -2-int(pl);
                C.key = make_key(B.id,C.b,feature);
                C.x = x;
                C.n = P.n;
                C.gap = gap;
                C.mu = mu;
                C.e = e;
                C.keep = keep;
                contacts.push_back(C);
            };

            if(S.type==DEM_SPHERE)
            {
                double gap = dc - S.dim(0);
                if(gap<margin)
                add(0,B.x - P.n*(S.dim(0)+0.5*gap),gap);
                continue;
            }

            dem_vec nbody = B.R.transpose()*P.n;
            for(size_t q=0; q<S.nodes.size(); ++q)
            {
                if(!S.node_contact(q,nbody,true))
                continue;
                dem_vec xw = B.x + B.R*S.nodes[q];
                double gap = P.n.dot(xw) - P.d;
                if(gap<margin)
                add(q,xw - 0.5*gap*P.n,gap);
            }

            // deepest point of a curved or meshed shape: between the nodes the body would rest on two
            // of them, like a polygon (a cylinder then rolls with half its acceleration)
            dem_vec ys[2];
            int fs[2];
            int ns = S.support(-(B.R.transpose()*P.n),ys,fs);
            for(int q=0; q<ns; ++q)
            {
                dem_vec xw = B.x + B.R*ys[q];
                double gap = P.n.dot(xw) - P.d;
                if(gap<margin)
                add(fs[q],xw - 0.5*gap*P.n,gap,true);
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// contact manifold reduction
// ---------------------------------------------------------------------------------------------

void dem_core::reduce()
{
    // contact manifold reduction: node-based detection gives many redundant points per patch.
    // Per body pair (or body-wall), contacts are clustered by normal and each cluster is reduced to
    // the deepest point plus farthest-point samples. This keeps the patch extent (and so the
    // moment arm) but removes most of the static indeterminacy that slows projected Gauss-Seidel.
    dropped.clear();
    if(manifold<=0 || contacts.size()<2)
    return;

    // one manifold per body pair: the nodes of A on B and the nodes of B on A are the two sides of the
    // same contact patch (a = the node body, normals opposite). The pair is taken in the order of the
    // body indices, the normals of the second side reversed for the clustering
    auto lo = [](const dem_contact &c) {return c.b>=0 ? std::min(c.a,c.b) : c.a;};
    auto hi = [](const dem_contact &c) {return c.b>=0 ? std::max(c.a,c.b) : c.b;};
    auto pn = [](const dem_contact &c) {return (c.b>=0 && c.a>c.b) ? dem_vec(-c.n) : c.n;};

    std::stable_sort(contacts.begin(),contacts.end(),[&](const dem_contact &c1, const dem_contact &c2)
    {
        if(lo(c1)!=lo(c2)) return lo(c1)<lo(c2);
        return hi(c1)<hi(c2);
    });

    vector<dem_contact> out;
    out.reserve(contacts.size());

    // in pieces of whole pairs, put together in their order
    const size_t nc = contacts.size();
    const size_t piece = parfor ? 512 : nc;
    vector<size_t> start(1,0);
    while(start.back()<nc)
    {
        size_t e = std::min(nc,start.back()+piece);
        while(e<nc && lo(contacts[e])==lo(contacts[e-1]) && hi(contacts[e])==hi(contacts[e-1]))
        ++e;
        start.push_back(e);
    }
    if(start.size()<=2)
    reduce_pairs(0,nc,out,dropped);
    else
    {
        vector<vector<dem_contact>> part(start.size()-1), left(start.size()-1);
        each(int(part.size()),[&](int q) {reduce_pairs(start[q],start[q+1],part[q],left[q]);});
        for(size_t q=0; q<part.size(); ++q)
        {
            out.insert(out.end(),part[q].begin(),part[q].end());
            dropped.insert(dropped.end(),left[q].begin(),left[q].end());
        }
    }

    contacts.swap(out);
}

// the contacts s to send of whole body pairs, reduced, appended to out, the ones left out to left
void dem_core::reduce_pairs(size_t s, size_t send, vector<dem_contact> &out, vector<dem_contact> &left)
{
    auto lo = [](const dem_contact &c) {return c.b>=0 ? std::min(c.a,c.b) : c.a;};
    auto hi = [](const dem_contact &c) {return c.b>=0 ? std::max(c.a,c.b) : c.b;};
    auto pn = [](const dem_contact &c) {return (c.b>=0 && c.a>c.b) ? dem_vec(-c.n) : c.n;};

    while(s<send)
    {
        size_t e=s;
        while(e<send && lo(contacts[e])==lo(contacts[s]) && hi(contacts[e])==hi(contacts[s]))
        ++e;

        // the same contact point twice: from both sides of a pair (two curved bodies touch in one point,
        // which is the deepest point of each in the other; aligned boxes share corners), or as a node
        // and as the support point of the same body (the corner of a stone on a plane). Once is enough,
        // and twice the two friction cones at one point can keep the sweeps from converging. The
        // first one stays (in a pair the point of the body with the lower index).
        if(e-s>1)
        {
            double rmin = shapes[bodies[contacts[s].a].shape].rbound;
            if(contacts[s].b>=0)
            rmin = std::min(rmin,shapes[bodies[contacts[s].b].shape].rbound);
            double tol2 = std::max(4.0*slop,1.0e-3*rmin);
            tol2 *= tol2;
            size_t w = s;
            for(size_t c=s; c<e; ++c)
            {
                bool twice = false;
                bool second = contacts[c].a!=lo(contacts[c]);
                for(size_t d=s; d<w && !twice; ++d)
                if(contacts[d].a==contacts[c].a && (contacts[c].x-contacts[d].x).squaredNorm()<tol2
                   && contacts[c].n.dot(contacts[d].n)>0.999)
                twice = true;
                if(second)
                for(size_t d=s; d<e && !twice; ++d)
                if(contacts[d].a==lo(contacts[d]) && (contacts[c].x-contacts[d].x).squaredNorm()<tol2
                   && contacts[c].n.dot(contacts[d].n)<-0.999)
                twice = true;
                if(!twice)
                {
                    if(w!=c)
                    contacts[w] = contacts[c];
                    ++w;
                }
            }
            // the removed ones are skipped below
            for(size_t c=w; c<e; ++c)
            contacts[c].a = -1;
            size_t e2 = w;
            if(int(e2-s)<=manifold)
            {
                for(size_t c=s; c<e2; ++c)
                out.push_back(contacts[c]);
                s=e;
                continue;
            }
        }

        if(int(e-s)<=manifold)
        {
            for(size_t c=s; c<e; ++c)
            if(contacts[c].a>=0)
            out.push_back(contacts[c]);
            s=e;
            continue;
        }

        // cluster by normal
        vector<int> cl(e-s,-1);
        vector<dem_vec> cn;
        for(size_t c=s; c<e; ++c)
        {
            if(contacts[c].a<0)
            continue;
            int found=-1;
            for(size_t q=0; q<cn.size(); ++q)
            if(cn[q].dot(pn(contacts[c]))>0.95)
            {
                found=q;
                break;
            }
            if(found<0)
            {
                found=cn.size();
                cn.push_back(pn(contacts[c]));
            }
            cl[c-s]=found;
        }

        for(size_t q=0; q<cn.size(); ++q)
        {
            vector<size_t> mem;
            for(size_t c=s; c<e; ++c)
            if(cl[c-s]==int(q))
            mem.push_back(c);

            if(int(mem.size())<=manifold)
            {
                for(size_t c : mem)
                out.push_back(contacts[c]);
                continue;
            }

            // the points that can touch within this step come first: those that close with the
            // velocities before the contacts (gap plus dt times the normal velocity not above zero), and
            // those within a third of the contact margin, which the impulses of the step can still
            // close. A corner next to a face must not lose its place to points that are farther out
            // but several millimetres away. A patch at rest has all its points in this set.
            // Before them the points that touch: those within a small band above the smallest gap,
            // now or at the end of the step with the velocities before the contacts. With a large
            // step the margin and the closing distance (gravity) reach beyond the particle, and the
            // nodes on the sides of a box resting on its face took the places of the corners of that
            // face (a box on an incline tipped over with steps of 50 ms)
            vector<size_t> near, touch;
            vector<double> pgap(mem.size());
            double gmin = 1.0e30, pmin = 1.0e30;
            for(size_t m=0; m<mem.size(); ++m)
            {
                const dem_contact &C = contacts[mem[m]];
                const dem_body &A = bodies[C.a];
                dem_vec u = A.v + A.w.cross(C.x - A.x);
                if(C.b>=0)
                u -= bodies[C.b].v + bodies[C.b].w.cross(C.x - bodies[C.b].x);
                else
                u -= C.vwall;
                pgap[m] = C.gap + dtstep*C.n.dot(u);
                gmin = std::min(gmin,C.gap);
                pmin = std::min(pmin,pgap[m]);
            }
            double rb = shapes[bodies[contacts[mem[0]].a].shape].rbound;
            if(contacts[mem[0]].b>=0)
            rb = std::min(rb,shapes[bodies[contacts[mem[0]].b].shape].rbound);
            double band = std::max(2.0*slop,1.0e-3*rb);
            for(size_t m=0; m<mem.size(); ++m)
            {
                const dem_contact &C = contacts[mem[m]];
                if(pgap[m] <= 0.0 || C.gap <= pair_margin(C.a,C.b)/3.0)
                near.push_back(mem[m]);
                if(C.gap <= gmin + band || pgap[m] <= pmin + band)
                touch.push_back(mem[m]);
            }

            // farthest point sampling started from the point farthest from the centroid of the set
            // (geometric, hence stable between steps for warm starting), plus the deepest point:
            // first in the closing points, then, if places are left, in all points of the patch
            vector<size_t> sel;
            auto sample = [&](const vector<size_t> &set)
            {
                if(set.empty() || int(sel.size())>=manifold)
                return;

                vector<double> dmin(set.size(),1.0e30);
                for(size_t m=0; m<set.size(); ++m)
                for(size_t c : sel)
                dmin[m] = std::min(dmin[m],(contacts[set[m]].x - contacts[c].x).squaredNorm());

                if(sel.empty())
                {
                    dem_vec cen = dem_vec::Zero();
                    for(size_t c : set)
                    cen += contacts[c].x;
                    cen /= double(set.size());

                    size_t first = set[0];
                    double dfar=-1.0;
                    for(size_t c : set)
                    {
                        double d = (contacts[c].x-cen).squaredNorm();
                        if(d>dfar+1.0e-14*(1.0+d))
                        {
                            dfar=d;
                            first=c;
                        }
                    }
                    sel.push_back(first);
                }

                while(int(sel.size())<manifold)
                {
                    size_t last = sel.back();
                    double best=-1.0;
                    size_t bi=set[0];
                    for(size_t m=0; m<set.size(); ++m)
                    {
                        dmin[m] = std::min(dmin[m],(contacts[set[m]].x - contacts[last].x).squaredNorm());
                        if(dmin[m]>best+1.0e-14*(1.0+dmin[m]))
                        {
                            best=dmin[m];
                            bi=set[m];
                        }
                    }
                    if(best<=0.0)
                    break;
                    sel.push_back(bi);
                }
            };

            // each side of the pair on its own: the nodes of one body are a rigid set against the face
            // of the other, and the outermost of them hold all of them. In the points of both sides
            // together a corner of one body in the middle of a face of the other is an inner point and
            // was left out. Points of the second side that coincide with a chosen point of the first
            // (aligned boxes: the same corners from both sides) are not taken twice.
            vector<size_t> chosen;
            double rmin = shapes[bodies[contacts[mem[0]].a].shape].rbound;
            if(contacts[mem[0]].b>=0)
            rmin = std::min(rmin,shapes[bodies[contacts[mem[0]].b].shape].rbound);
            double tol2 = std::max(4.0*slop,1.0e-3*rmin);
            tol2 *= tol2;

            for(int side=0; side<2; ++side)
            {
                vector<size_t> smem, snear, stouch;
                for(size_t c : mem)
                if((contacts[c].a==lo(contacts[c])) == (side==0))
                smem.push_back(c);
                for(size_t c : near)
                if((contacts[c].a==lo(contacts[c])) == (side==0))
                snear.push_back(c);
                for(size_t c : touch)
                if((contacts[c].a==lo(contacts[c])) == (side==0))
                stouch.push_back(c);
                if(smem.empty())
                continue;

                sel.clear();
                if(stouch.size()<snear.size())
                sample(stouch);
                if(snear.size()<smem.size())
                sample(snear);
                sample(smem);

                size_t sdeep = smem[0];
                for(size_t c : smem)
                if(contacts[c].gap<contacts[sdeep].gap)
                sdeep=c;
                if(std::find(sel.begin(),sel.end(),sdeep)==sel.end())
                sel.push_back(sdeep);

                for(size_t c : sel)
                {
                    bool twice = false;
                    for(size_t d : chosen)
                    if((contacts[c].x-contacts[d].x).squaredNorm()<tol2)
                    {
                        twice = true;
                        break;
                    }
                    if(!twice)
                    chosen.push_back(c);
                }
            }
            sel = chosen;

            size_t deep = mem[0];
            for(size_t c : mem)
            if(contacts[c].gap<contacts[deep].gap)
            deep=c;
            if(std::find(sel.begin(),sel.end(),deep)==sel.end())
            sel.push_back(deep);

            // support points stay
            for(size_t c : mem)
            if(contacts[c].keep && std::find(sel.begin(),sel.end(),c)==sel.end())
            sel.push_back(c);

            for(size_t c : sel)
            out.push_back(contacts[c]);

            std::sort(sel.begin(),sel.end());
            for(size_t c : mem)
            if(!std::binary_search(sel.begin(),sel.end(),c))
            left.push_back(contacts[c]);
        }
        s=e;
    }
}
