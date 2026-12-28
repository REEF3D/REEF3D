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

// contacts of the particles with the floating bodies of the 6DOF module (X 10)
//
// The motion of a body belongs to the 6DOF module: position, velocities and hull at the start of the fluid step are
// taken from there. For the DEM step of the fluid step the body is a member of the contact problem (dem_body::structure)
// with its mass and inertia, in its free directions, and with the acceleration that the fluid, its weight and its
// moorings gave it in the last step. So the contact impulses follow for particles and body together: a stone that lands
// on a light float throws it down, and momentum is kept. The impulses of the step go to the 6DOF module as a force
// that acts over the same time step, and the body itself is taken out of the DEM again.
//
// The body moves with what the fluid does to it in this step (added mass, buoyancy), so it is not exactly where the
// contact problem had it: the difference is met by the contacts of the next step, and a penetration is taken out by
// the split impulses of the contacts, whose displacement of the body is passed on too.

#include"dem_f.h"
#include"lexer.h"
#include"ghostcell.h"
#include"6DOF.h"
#include<iostream>
#include<algorithm>
#include<cmath>

void dem_f::structures(sixdof *pb)
{
    p6dof = pb;
}

void dem_f::hull_setup(lexer *p, ghostcell *pgc)
{
    hullini = true;
    if(p6dof==nullptr || p->X10==0)
    return;

    // the edges of the hulls are searched in intervals that follow the smallest particle with corners
    double spacing = 1.0e30;
    for(const auto &S : core.shapes)
    if(S.type!=DEM_SPHERE)
    spacing = std::min(spacing,node_spacing_factor*S.deq);

    const int nbody = p6dof->body_count();
    const int mat = int(core.mats.size());
    for(int n=0; n<nbody; ++n)
    {
        sixdof::contact_hull G;
        string err = "it changes its shape";
        dem_shape S;
        bool ok = p6dof->contact_body(n,G) && p->X10!=4 && p->X170==0 && p->X171==0 && p->X172==0;
        if(ok)
        {
            vector<double> xyz;
            vector<int> group(G.tricount,0);
            xyz.reserve(9*size_t(G.tricount));
            for(int t=0; t<G.tricount; ++t)
            for(int m=0; m<3; ++m)
            for(double v : {G.x[t][m],G.y[t][m],G.z[t][m]})
            xyz.push_back(v);
            // (after a refinement of the triangles all belong to the first object)
            if(G.entities>1 && G.tend[G.entities-1]==G.tricount && G.tend[0]<G.tricount)
            for(int e=0; e<G.entities; ++e)
            for(int t=G.tstart[e]; t<G.tend[e] && t<G.tricount; ++t)
            group[t] = e;
            ok = S.build_hull(xyz,group,spacing,err);
        }
        if(!ok)
        {
            if(p->mpirank==0)
            cout<<endl<<"DEM: warning, no contacts between the particles and floating body "<<n+1<<": "<<err<<endl<<endl;
            continue;
        }

        hullbody H;
        H.nb = n;
        H.shape = int(core.shapes.size());
        core.shapes.push_back(S);
        hulls.push_back(H);
        if(p->mpirank==0)
        cout<<"DEM: contacts with floating body "<<n+1<<": "<<S.tri.size()/3<<" triangles, "<<S.corners.size()<<" corners, "
            <<S.edgens.size()<<" edges, V: "<<S.volume<<" r_bound: "<<S.rbound<<", friction and restitution of the walls (wall_material)"<<endl;
    }
    if(hulls.empty())
    return;

    core.mats.push_back(core.wallmat);
    for(auto &H : hulls)
    H.mat = mat;
    cload.resize(6*(core.planes.size()+1+fixedid.size()+hulls.size()),0.0);

    // restart: velocities and loads of the last step
    if(hullstate.size()==13*hulls.size())
    {
        dem_reader r(hullstate,0);
        for(auto &H : hulls)
        {
            H.seen = r.i()==1;
            H.v = r.v();
            H.w = r.v();
            H.F = r.v();
            H.T = r.v();
        }
    }
    hullstate.clear();
}

// the bodies into the contact problem; a body that no particle can reach in this step stays out, and the step is
// the same as without it
void dem_f::hull_insert(lexer *p, ghostcell *pgc)
{
    if(!hullini)
    hull_setup(p,pgc);

    for(size_t h=0; h<hulls.size(); ++h)
    {
        hullbody &H = hulls[h];
        sixdof::contact_hull G;
        double s[18];
        p6dof->contact_body(H.nb,G);
        p6dof->body_state(H.nb,s);

        dem_body B;
        B.structure = true;
        B.id = nglobal + int(h);
        B.shape = H.shape;
        B.mat = H.mat;
        B.tier = nproc>1 ? 1 : 0;
        B.owner = nproc>1 ? -1 : myrank;
        B.x = dem_vec(s[0],s[1],s[2]);
        B.v = dem_vec(s[3],s[4],s[5]);
        B.w = dem_vec(s[6],s[7],s[8]);
        dem_mat R;
        for(int q=0; q<9; ++q)
        {
            R(q/3,q%3) = s[9+q];
            B.Is(q/3,q%3) = G.I[q];
        }
        B.q = dem_quat(R).normalized();
        B.R = B.q.toRotationMatrix();
        B.vs = B.v;
        B.ws = B.w;

        // free directions. Prescribed and fixed ones do not give way (X 10 2, 3, 4: the whole motion is prescribed)
        bool any = false;
        for(int q=0; q<3; ++q)
        {
            const bool in = !(G.twoD || p->j_dir==0);
            B.mov(q) = (p->X10==1 && G.dof[q]==1 && (in || q!=1)) ? 1.0 : 0.0;
            B.mow(q) = (p->X10==1 && G.dof[3+q]==1 && (in || q==1)) ? 1.0 : 0.0;
            any = any || B.mov(q)>0.0;
        }
        B.m = any ? G.mass : 1.0e30;

        // acceleration of the last step without the contacts
        if(H.seen && dt_old>0.0)
        {
            dem_mat Iw = B.R*B.Is*B.R.transpose();
            for(int q=0; q<3; ++q)
            if(B.mow(q)==0.0)
            {
                Iw.row(q).setZero();
                Iw.col(q).setZero();
                Iw(q,q) = 1.0;
            }
            B.acc = B.mov.cwiseProduct((B.v-H.v)/dt_old - H.F/B.m);
            B.alp = B.mow.cwiseProduct((B.w-H.w)/dt_old - Iw.inverse()*B.mow.cwiseProduct(H.T));
        }
        H.v = B.v;
        H.w = B.w;
        H.seen = true;

        const dem_shape &S = core.shapes[H.shape];
        const double vb = B.v.norm() + S.rbound*B.w.norm(), g2 = core.gravity.norm()*p->dt*p->dt;
        int near = 0;
        for(const auto &O : core.bodies)
        {
            if(near || O.ghost || !O.active || O.structure)
            continue;
            const double rb = core.shapes[O.shape].rbound;
            const double reach = 1.1*rb + 2.0*p->dt*(vb + (O.fixed ? 0.0 : O.v.norm() + rb*O.w.norm()) + B.acc.norm()*p->dt) + 2.0*g2 + 1.0e-3*rb;
            const dem_vec y = B.R.transpose()*(O.x-B.x);
            if(S.box_distance(y)<reach && S.sdf(y)<reach)
            near = 1;
        }
        H.in = pgc->globalimax(near)>0;
        if(H.in)
        core.bodies.push_back(B);
    }
    rebuild_maps();
}

// the bodies out of the contact problem, their loads to the 6DOF module
void dem_f::hull_remove(lexer *p, ghostcell *pgc)
{
    if(hulls.empty())
    return;

    const size_t s0 = 6*(core.planes.size()+1+fixedid.size());
    vector<double> P(cload.begin()+s0,cload.end());
    MPI_Allreduce(MPI_IN_PLACE,P.data(),int(P.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    for(size_t h=0; h<hulls.size(); ++h)
    {
        hullbody &H = hulls[h];
        H.F = dem_vec(P[6*h],P[6*h+1],P[6*h+2])/p->dt;
        H.T = dem_vec(P[6*h+3],P[6*h+4],P[6*h+5])/p->dt;
        double shift[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
        for(const auto &B : core.bodies)
        if(B.structure && B.id==nglobal+int(h))
        for(int q=0; q<3; ++q)
        {
            shift[q] = B.shift(q);
            shift[3+q] = B.turn(q);
        }
        MPI_Bcast(shift,6,MPI_DOUBLE,0,pgc->mpi_comm);
        const double F[6] = {H.F(0),H.F(1),H.F(2),H.T(0),H.T(1),H.T(2)};
        p6dof->contact_load(H.nb,F,shift);
    }

    core.bodies.erase(std::remove_if(core.bodies.begin(),core.bodies.end(),[](const dem_body &B) {return B.structure;}),core.bodies.end());
    rebuild_maps();
}
