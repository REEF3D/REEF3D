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


#include"human_coupling.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice.h"
#include<mpi.h>
#include<cmath>
#include<cstdio>
#include<fstream>
#include<iomanip>
#include<iostream>
#include<algorithm>
#include<array>
#include"runlog.h"
#include"lagoon_store.h"
#include"output_folder.h"
#include"reefckpt.h"

namespace
{
    // the ring around a car: points per side
    const int nl = 6, nb = 4, nr = 2*(nl+nb), nv = 5;
}

void human_coupling::cars_ini(lexer *p, bool again)
{
    if(!again)
    std::cout<<"Z 50: "<<C.size()<<(C.size()==1 ? " car" : " cars")<<(reaction && !oneway ? "" : ", with a drag coefficient")<<std::endl;
    for(auto &c : C)
    {
        std::ofstream f;
        if(!reefckpt_open(f,(outdir + "/REEF3D-Car-" + c->name + ".dat").c_str(),again ? 1 : 0)) continue;
        f<<"# "<<c->name<<": "<<car_body::name(c->body.type)<<", "<<c->body.L<<" x "<<c->body.B<<" x "<<c->body.H<<" m, "<<c->body.M<<" kg"<<std::endl;
        f<<"# time  x y z(middle, on the road)  vx vy vz  heading pitch roll[deg]  depth[m]  u v(water around)  Fx Fy(push of the water)[N]  buoyancy[N]"
         <<"  load front_right front_left rear_right rear_left[N]  water_inside[m3]  way[m]  bump[N]  state(0 stands 1 moves 2 floats)"<<std::endl;
    }
}

// -----------------------------------------------------------------------------------------------------------------
// the cars over the time step: the level around them, the push of the water of the last step, the contacts
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::cars_advance(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const size_t N = C.size();

    std::vector<double> r(size_t(nr*nv)*N,0.0);
    for(size_t n=0; n<N; ++n)
    {
        const car_body &b = C[n]->body;
        if(!C[n]->alive) continue;
        const double o = std::max(0.35,1.2*hmin), a = 0.5*b.L+o, c = 0.5*b.B+o;
        const car_body::vec x0 = b.world(car_body::vec::Zero());
        const double ch = std::cos(b.heading()), sh = std::sin(b.heading());
        for(int m=0; m<nr; ++m)
        {
            double xl, yl;
            if(m<2*nl) {xl = -a+2.0*a*(m%nl)/(nl-1); yl = m<nl ? c : -c;}
            else {const int k = m-2*nl; yl = -c+2.0*c*(k%nb+1)/(nb+1); xl = k<nb ? a : -a;}
            const double x = x0(0)+ch*xl-sh*yl, y = x0(1)+sh*xl+ch*yl;
            if(x<p->originx || x>=p->endx || y<p->originy || y>=p->endy) continue;
            i = std::max(0,std::min(p->posc_i(x),p->knox-1));
            j = std::max(0,std::min(p->posc_j(y),p->knoy-1));
            k = p->knoz-1;
            // not in a building, nor on the other side of a wall
            if(p->flagslice4[IJ]<0 || p->DF[IJK]<0 || d->bed(i,j)>x0(2)+1.0) continue;
            double *q = &r[nv*(nr*n+m)];
            q[4] = d->bed(i,j);
            if(p->wet[IJ]==0 || d->WL(i,j)<1.0e-3) {q[0] = 1.0; continue;}
            q[0] = 2.0;
            q[1] = d->bed(i,j)+d->WL(i,j);
            for(k=0; k<p->knoz; ++k) {q[2] += d->U[IJK]*p->DZN[KP]; q[3] += d->V[IJK]*p->DZN[KP];}
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,r.data(),int(r.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    MPI_Allreduce(MPI_IN_PLACE,cf.data(),int(cf.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    // what the people pushed in the last step
    if(!P.empty())
    {
        std::vector<double> f(6*N);
        for(size_t n=0; n<N; ++n) for(int c=0; c<3; ++c) {f[6*n+c] = C[n]->Fp(c); f[6*n+3+c] = C[n]->Tp(c); C[n]->Fp(c) = C[n]->Tp(c) = 0.0;}
        MPI_Allreduce(MPI_IN_PLACE,f.data(),int(f.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
        for(size_t n=0; n<N; ++n) for(int c=0; c<3; ++c) {C[n]->body.Fp(c) = dtcf>0.0 ? f[6*n+c]/dtcf : 0.0; C[n]->body.Tp(c) = dtcf>0.0 ? f[6*n+3+c]/dtcf : 0.0;}
    }

    // the drivers
    for(size_t n=0; n<N; ++n)
    if(C[n]->driver && C[n]->alive)
    {
        car_driver &D = *C[n]->driver;
        D.cars.clear(); D.people.clear();
        for(size_t o=0; o<N; ++o)
        if(o!=n && C[o]->alive)
        {
            const car_body &k = C[o]->body;
            const Eigen::Vector2d e = k.R.col(0).head<2>().normalized();
            D.cars.push_back({k.com.head<2>()-k.cg(0)*e,e(0),e(1),0.5*k.L,0.5*k.B,k.v.head<2>()});
        }
        for(size_t o=0; o<P.size(); ++o) if(P[o]->alive && !P[o]->exit.inside()) D.people.push_back(Eigen::Vector2d(es[NS*o*ne],es[NS*o*ne+1]));
        D.decide(p->simtime);
    }

    if(p->mpirank==0)
    {
        std::vector<car_body*> B;
        for(size_t n=0; n<N; ++n)
        {
            car_body &b = C[n]->body;
            if(!C[n]->alive) continue;
            B.push_back(&b);

            // the plane of the level; where the ring is dry the ground, as far as it is not above the water beside
            double zm = 0.0, us = 0.0, vs = 0.0; int nw = 0;
            const double *q0 = &r[nv*nr*n];
            for(int m=0; m<nr; ++m)
            {
                const double *q = q0+nv*m;
                if(q[0]>1.5) {zm += q[1]; us += q[2]; vs += q[3]; ++nw;}
            }
            b.w.wet = nw>0;
            b.measured = reaction && !oneway;
            if(nw>0)
            {
                zm /= nw;
                b.w.u = car_body::vec(us/nw,vs/nw,0.0);
                const double o = std::max(0.35,1.2*hmin), a = 0.5*b.L+o, c = 0.5*b.B+o;
                const car_body::vec x0 = b.world(car_body::vec::Zero());
                const double ch = std::cos(b.heading()), sh = std::sin(b.heading());
                double S = 0.0, Sz = 0.0, Sx = 0.0, Sy = 0.0, Sxx = 0.0, Syy = 0.0, Sxz = 0.0, Syz = 0.0, Sxy = 0.0;
                for(int m=0; m<nr; ++m)
                {
                    const double *q = q0+nv*m;
                    if(q[0]<0.5) continue;
                    double xl, yl;
                    if(m<2*nl) {xl = -a+2.0*a*(m%nl)/(nl-1); yl = m<nl ? c : -c;}
                    else {const int k = m-2*nl; yl = -c+2.0*c*(k%nb+1)/(nb+1); xl = k<nb ? a : -a;}
                    const double z = q[0]>1.5 ? q[1] : std::min(q[4],zm);
                    S += 1.0; Sz += z; Sx += xl; Sy += yl; Sxx += xl*xl; Syy += yl*yl; Sxy += xl*yl; Sxz += xl*z; Syz += yl*z;
                }
                const double ex = Sx/S, ey = Sy/S, ez = Sz/S, xx = Sxx/S-ex*ex, yy = Syy/S-ey*ey, xy = Sxy/S-ex*ey, xz = Sxz/S-ex*ez, yz = Syz/S-ey*ez;
                const double det = xx*yy-xy*xy;
                double sa = 0.0, sb = 0.0;
                if(S>5.5 && det>0.05*xx*yy && xx>1.0e-6 && yy>1.0e-6) {sa = (xz*yy-yz*xy)/det; sb = (yz*xx-xz*xy)/det;}
                sa = std::max(-0.4,std::min(0.4,sa)); sb = std::max(-0.4,std::min(0.4,sb));
                b.w.sx = ch*sa-sh*sb; b.w.sy = sh*sa+ch*sb;
                const double z0 = ez-sa*ex-sb*ey;
                b.w.z0 = z0+b.w.sx*(b.com(0)-x0(0))+b.w.sy*(b.com(1)-x0(1));
            }
            // the push
            const double *f = &cf[NCF*n];
            if(b.measured && dtcf>0.0)
            {
                b.Fm = car_body::vec(f[0],f[1],0.0)/dtcf;
                b.Tm = car_body::vec(f[2],f[3],f[4])/dtcf;
                b.Cm = f[5]; b.Cz = f[6];
                b.Kd = b.Fm.norm()/std::max(0.3,(b.w.u-b.v).head<2>().norm());
            }
        }

        const int ns = std::max(1,int(std::ceil(p->dt/0.002-1.0e-9)));
        for(car_body *b : B) b->begin();
        for(int s=0; s<ns; ++s) car_body::step(B,map,p->dt/ns);
        for(car_body *b : B) b->finish(p->dt);
    }

    std::vector<double> s;
    for(auto &c : C) c->body.pack(s);
    MPI_Bcast(s.data(),int(s.size()),MPI_DOUBLE,0,pgc->mpi_comm);
    const double *q = s.data();
    for(auto &c : C)
    {
        c->body.unpack(q);
        const car_body &b = c->body;
        if(!std::isfinite(b.com.sum()) || !map.inside(b.com(0),b.com(1))) c->alive = false;
    }
    std::fill(cf.begin(),cf.end(),0.0);
    dtcf = p->dt;
}

// -----------------------------------------------------------------------------------------------------------------
// who sits in a car: the reason to leave it, the door, the way out; the same on every rank
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::cars_people(lexer *p, ghostcell *pgc)
{
    note.clear();
    std::vector<double> al(P.size(),0.0);
    int riding = 0;
    for(size_t n=0; n<P.size(); ++n)
    if(P[n]->exit.inside())
    {
        ++riding;
        if(P[n]->owner==p->mpirank && P[n]->alive) al[n] = P[n]->brain.alarm(p->simtime) ? 1.0 : 0.0;
    }
    if(riding==0) return;
    MPI_Allreduce(MPI_IN_PLACE,al.data(),int(al.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    // the openings in use
    std::vector<std::array<bool,8>> busy(C.size());
    for(auto &b : busy) b.fill(false);
    for(auto &q : P)
    if(q->exit.inside() && q->exit.stage!=human_exit::SEATED) busy[q->exit.car][q->exit.way()] = true;

    for(size_t n=0; n<P.size(); ++n)
    {
        person &q = *P[n];
        if(!q.exit.inside()) continue;
        vehicle &v = *C[q.exit.car];
        car_body &c = v.body;
        if(!v.alive) {q.alive = false; continue;}

        // lost: the engine dead, afloat, water at the feet; standing, by a driver or not: once the water is at the wheels, or a flood comes
        const int act = v.driver ? v.driver->act() : int(car_driver::EMPTY);
        bool lost = act==car_driver::STALLED || v.state==2 || c.cabin()>0.03;
        if(act==car_driver::EMPTY || act==car_driver::THERE) lost = lost || al[n]>0.5 || c.depth>0.10;
        if(act==car_driver::WATER) lost = lost || c.depth>0.10;
        if(q.brain.task==human_brain::STAND) lost = false;

        std::vector<human_exit::box> O;
        for(size_t o=0; o<C.size(); ++o)
        if(int(o)!=q.exit.car && C[o]->alive)
        {
            const car_body &k = C[o]->body;
            const Eigen::Vector2d e = k.R.col(0).head<2>().normalized();
            O.push_back({k.com.head<2>()-k.cg(0)*e,e(0),e(1),0.5*k.L,0.5*k.B});
        }
        q.exit.afloat = v.state==2;
        const int ev = q.exit.step(p->simtime,p->dt,lost,c,map,O,busy[q.exit.car].data());
        static const char *what[] = {"","wants_out_of_","cannot_get_out_of_","opens_the_door_of_","climbs_out_of_the_window_of_","is_out_of_"};
        if(ev!=human_exit::NONE) {note.push_back(std::to_string(n)); note.push_back(what[ev]+v.name);}
        if(q.exit.stage!=human_exit::SEATED && q.exit.seat==1 && v.driver && v.driver->act()!=car_driver::EMPTY) v.driver->leave();

        if(ev==human_exit::OUT) cars_release(p,q);
        else if(q.owner==p->mpirank)
        {
            human_body &b = q.body;
            q.exit.pose(b,c,map,p->simtime+p->dt);
            // the air: under the level in the car, on the way out under the one outside
            const human_body::vec a = b.airway();
            const bool under = q.exit.stage==human_exit::STEP || q.exit.stage==human_exit::CLIMB ? (c.w.wet && a(2)<c.level(a(0),a(1)))
                             : c.cabin()>0.0 && a(2)<c.world(car_body::vec(c.sit(q.exit.seat)(0),0.0,c.gc+0.02+c.cabin()))(2);
            const double h = p->dt;
            if(under) {q.under += h; q.undersum += h; q.reserve = std::max(0.0,q.reserve-h/60.0);}
            else {q.under = 0.0; q.reserve = std::min(1.0,q.reserve+h/10.0);}
            q.undermax = std::max(q.undermax,q.under);
            q.way += (b.com-q.last).head<2>().norm();
            q.last = b.com;
        }
    }

    // a door that nobody uses falls to in the water, not quite shut
    for(size_t n=0; n<C.size(); ++n)
    for(int k=0; k<4; ++k)
    if(!busy[n][k] && C[n]->body.door[k]>0.12 && C[n]->body.depth>C[n]->body.gc+0.1)
    C[n]->body.door[k] = std::max(0.12,C[n]->body.door[k]-0.5*p->dt);
}

void human_coupling::cars_release(lexer *p, person &q)
{
    // beside the car, on its feet or, where it is too deep, afloat; with the velocity of the car
    q.brain.go(q.exit.tout);
    if(q.owner!=p->mpirank) return;
    const car_body &c = C[q.exit.car]->body;
    const human_body::vec x = human_exit::beside(c,q.exit.way()%4);
    const double hd = c.heading()+(q.exit.way()%2==0 ? -0.5 : 0.5)*PI, deep = map.depth(map.at(x(0),x(1)));
    q.body.place(x(0),x(1),map.ground(x(0),x(1)),hd);
    if(deep>0.86*q.body.H) q.body.pos(2) += deep-0.86*q.body.H;
    q.body.vel = car_body::vec(c.v(0),c.v(1),0.0);
    q.body.kinematics();
    q.motor.place(hd);
    q.last = q.body.com;
}

// -----------------------------------------------------------------------------------------------------------------
// the water where the cars are, in a stage of the momentum
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::cars_forcing(lexer *p, fdm_nhf *d, double alpha, double *UH, double *VH, slice &WL)
{
    typedef car_body::vec vec;

    for(size_t n=0; n<C.size(); ++n)
    {
        double *f = &cf[NCF*n];
        for(int c=0; c<5; ++c) f[c] *= alpha;
        f[5] = f[6] = 0.0;
        const car_body &b = C[n]->body;
        if(!C[n]->alive) continue;
        const double R = b.radius()+0.1;
        if(b.com(0)+R<p->originx || b.com(0)-R>p->endx || b.com(1)+R<p->originy || b.com(1)-R>p->endy) continue;
        const int is = std::max(0,p->posc_i(b.com(0)-R)-1), ie = std::min(p->knox-1,p->posc_i(b.com(0)+R)+1);
        const int js = std::max(0,p->posc_j(b.com(1)-R)-1), je = std::min(p->knoy-1,p->posc_j(b.com(1)+R)+1);

        for(int ia=is; ia<=ie; ++ia)
        for(int ja=js; ja<=je; ++ja)
        {
            i = ia; j = ja;
            const double dx = p->DXN[IP], dy = p->DYN[JP], wl = WL(i,j), zb = d->bed(i,j);
            if(p->wet[IJ]==0 || wl<1.0e-3) continue;
            if(std::hypot(p->XP[IP]-b.com(0),p->YP[JP]-b.com(1))>R+0.5*std::hypot(dx,dy)) continue;
            const int mx = std::max(2,std::min(10,int(std::ceil(dx/0.10)))), my = std::max(2,std::min(10,int(std::ceil(dy/0.10))));

            for(int ka=0; ka<p->knoz; ++ka)
            {
                i = ia; j = ja; k = ka;
                if(p->DF[IJK]<0) break;
                const double z0 = zb+p->ZN[KP]*wl, dz = p->DZN[KP]*wl;
                const int mz = std::max(1,std::min(6,int(std::ceil(dz/0.06))));
                int in = 0;
                for(int a=0; a<mx; ++a) for(int c=0; c<my; ++c) for(int e=0; e<mz; ++e)
                in += b.inside(b.local(vec(p->XP[IP]+((a+0.5)/mx-0.5)*dx,p->YP[JP]+((c+0.5)/my-0.5)*dy,z0+(e+0.5)/mz*dz)));
                if(in==0) continue;
                const double chi = double(in)/(mx*my*mz);

                const vec x(p->XP[IP],p->YP[JP],z0+0.5*dz), v = b.vel(x);
                const double du = v(0)-d->U[IJK], dv = v(1)-d->V[IJK];
                // a cell that the car fills takes its velocity, one that it fills in part as much as the drag of that part asks
                const double kp = alpha*p->dt*(std::hypot(du,dv)+0.05)/std::min(dx,dy)*chi*chi/(1.02-chi);
                const double be = kp/(1.0+kp);
                d->U[IJK] += be*du; d->V[IJK] += be*dv;
                UH[IJK] += be*du*wl; VH[IJK] += be*dv*wl;

                const double m = rho*dx*dy*dz;
                const vec F(-m*be*du,-m*be*dv,0.0), T = (x-b.com).cross(F);
                f[0] += F(0); f[1] += F(1); f[2] += T(0); f[3] += T(1); f[4] += T(2);
                f[5] += m*be; f[6] += m*be*(x-b.com).head<2>().squaredNorm();
            }
        }
    }
}

// -----------------------------------------------------------------------------------------------------------------
// a car as a wall, or as ground, for the contact point of a person; back: the time before the end of the step
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::cars_contact(const human_body::vec &x, human_body::ground &g, const std::vector<int> &near, double back) const
{
    for(int c : near)
    {
        const car_body &b = C[c]->body;
        double d; car_body::vec n; bool roof;
        if(!b.near(b.local(x+back*b.v),0.25,d,n,roof)) continue;
        n = b.R*n;
        if(roof)
        {
            const car_body::vec q = x-d*n;
            if(q(2)<g.p(2)) continue;
            g.p = q; g.n = n; g.roof = true; g.dw = 1.0e20;
        }
        else
        {
            if(d>=g.dw) continue;
            g.dw = d; g.nw = n; g.pw = x; g.roof = false;
        }
        g.car = c; g.vc = b.vel(x);
    }
}

// -----------------------------------------------------------------------------------------------------------------
// output
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::cars_events(lexer *p)
{
    std::ofstream ev;
    const double t = p->simtime + p->dt;
    for(auto &q : C)
    {
        const car_body &b = q->body;
        auto write = [&](const char *what)
        {
            if(p->mpirank!=0) return;
            if(!ev.is_open()) ev.open((outdir + "/REEF3D-Human-events.dat").c_str(),std::ios::app);
            const double U = b.w.wet ? b.w.u.head<2>().norm() : 0.0;
            ev<<std::fixed<<std::setprecision(3)<<t<<" \t "<<q->name<<" \t "<<what<<" \t "<<b.com(0)<<" \t "<<b.com(1)<<" \t "<<b.depth<<" \t "<<U<<" \t "<<b.depth*U<<std::endl;
            std::cout<<"Z 50: "<<std::fixed<<std::setprecision(2)<<t<<" s, "<<q->name<<" "<<what<<" (depth "<<b.depth<<" m, "<<U<<" m/s)"<<std::defaultfloat<<std::setprecision(6)<<std::endl;
        };
        if(q->state<0) continue;
        if(!q->alive) {write("swept_out"); q->state = -1; continue;}

        double load = 0.0; for(double x : b.load) load += x;
        const double V = b.v.head<2>().norm(), W = b.M*std::fabs(grav);
        const bool afloat = load<0.03*W && b.sub>0.0;
        q->tstill = V<0.05 ? q->tstill+p->dt : 0.0;
        if(q->state!=2 && afloat && b.bump<0.3*W) {q->state = 2; write("floats");}
        else if(q->state==0 && V>0.15 && b.locked) {q->state = 1; write("slides");}
        else if(q->state==2 && load>0.25*W) {q->state = 1; write("aground");}
        else if(q->state==1 && q->tstill>1.0) {q->state = 0; write("stands");}
        if(q->driver && q->driver->act()!=q->lastact)
        {
            q->lastact = q->driver->act();
            static const char *what[] = {"waits","drives","stopped_by_the_water","engine_dead","arrives","left_by_its_driver"};
            write(what[q->lastact]);
        }
        if(!q->over && b.R(2,2)<0.35) {q->over = true; write("overturns");}
        if(!q->full && b.in[car_body::CABIN]>1.0*b.L*b.B*0.25) {q->full = true; write("full_of_water");}
    }
}

void human_coupling::cars_log(lexer *p)
{
    const double t = p->simtime + p->dt;
    for(auto &q : C)
    {
        if(!q->alive) continue;
        const car_body &b = q->body;
        const car_body::vec x = b.world(car_body::vec::Zero());
        std::ofstream f((outdir + "/REEF3D-Car-" + q->name + ".dat").c_str(),std::ios::app);
        const double g = 180.0/PI;
        f<<std::setprecision(7)<<t;
        for(double v : {x(0),x(1),x(2),b.v(0),b.v(1),b.v(2),b.heading()*g,std::asin(std::max(-1.0,std::min(1.0,b.R(2,0))))*g,std::atan2(b.R(2,1),b.R(2,2))*g,
                        b.depth,b.w.wet ? b.w.u(0) : 0.0,b.w.wet ? b.w.u(1) : 0.0,b.Fd(0),b.Fd(1),b.Fb(2),b.load[0],b.load[1],b.load[2],b.load[3],b.in[1]+b.in[2],b.slid,b.bump}) f<<" "<<v;
        f<<" "<<q->state<<"\n";
    }
}

void human_coupling::cars_surface(lexer *p, double t)
{
    std::vector<int32_t> conn, offs, id, part, type;
    std::vector<float> xo, vo;
    for(size_t n=0; n<C.size(); ++n)
    {
        if(cskin.size()<=n) cskin.push_back(std::make_unique<car_skin>(C[n]->body));
        if(!C[n]->alive) continue;
        const car_skin &S = *cskin[n];
        const int32_t base = int32_t(id.size());
        xo.resize(xo.size()+3*S.pt.size()); vo.resize(xo.size());
        S.pose(C[n]->body,&xo[3*size_t(base)],&vo[3*size_t(base)]);
        for(const car_skin::point &q : S.pt) {id.push_back(int32_t(n+1)); part.push_back(int32_t(q.part)); type.push_back(int32_t(C[n]->body.type));}
        for(const auto &q : S.tri)
        {
            for(int c=0; c<3; ++c) conn.push_back(base+q[c]);
            offs.push_back(int32_t(conn.size()));
        }
    }

    bool stored = false;
    if(p->P18>0)
    {
        static lagoon_particles *writer = nullptr;
        if(writer==nullptr)
        writer = new lagoon_particles("./REEF3D_NHFLOW.lagoon","NHFLOW","nhflow_cars","dem","REEF3D_NHFLOW_Human",
                                      p->plog ? "{\"type\": \"run\", \"run\": " + lagoon_store::json_string(p->plog->id()) + "}" : "",
                                      {{"velocity",3,false},{"car",1,true},{"part",1,true},{"type",1,true}},1,"polys");
        stored = writer->output(t,count,id.size(),xo.data(),{vo.data(),id.data(),part.data(),type.data()},conn,offs);
    }
    if(!(stored && p->P18==1))
    {
        char name[256];
        std::snprintf(name,sizeof(name),"%s/REEF3D-Car-%08d.vtp",outdir.c_str(),count);
        vtp(name,t,id.size(),xo.data(),{{"velocity",3,vo.data(),nullptr},{"car",1,nullptr,id.data()},{"part",1,nullptr,part.data()},{"type",1,nullptr,type.data()}},conn,offs);
        if(p->plog)
        p->plog->written(p,count,"cars","dem",name,0);
    }
}

// -----------------------------------------------------------------------------------------------------------------
// checkpoints
// -----------------------------------------------------------------------------------------------------------------
void human_coupling::cars_pack(ghostcell *pgc, std::vector<double> &v)
{
    std::vector<double> f(cf.size());
    MPI_Allreduce(cf.data(),f.data(),int(cf.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    v.insert(v.end(),f.begin(),f.end());
    v.push_back(dtcf);
    f.assign(6*C.size(),0.0);
    for(size_t n=0; n<C.size(); ++n) for(int c=0; c<3; ++c) {f[6*n+c] = C[n]->Fp(c); f[6*n+3+c] = C[n]->Tp(c);}
    MPI_Allreduce(MPI_IN_PLACE,f.data(),int(f.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    v.insert(v.end(),f.begin(),f.end());
    for(auto &c : C)
    {
        c->body.pack(v);
        for(double x : {double(c->alive),double(c->state),double(c->over),double(c->full),c->tstill,double(c->lastact)}) v.push_back(x);
        if(c->driver) c->driver->pack(v);
    }
}

void human_coupling::cars_unpack(const double *&b, bool first)
{
    for(double &x : cf) {x = first ? *b : 0.0; ++b;}
    dtcf = *b++;
    for(auto &c : C) {for(int k=0; k<3; ++k) c->Fp(k) = first ? b[k] : 0.0; for(int k=0; k<3; ++k) c->Tp(k) = first ? b[3+k] : 0.0; b += 6;}
    for(auto &c : C)
    {
        c->body.unpack(b);
        c->alive = *b++>0.5; c->state = int(std::lround(*b++)); c->over = *b++>0.5; c->full = *b++>0.5; c->tstill = *b++; c->lastact = int(std::lround(*b++));
        if(c->driver) c->driver->unpack(b);
    }
}
