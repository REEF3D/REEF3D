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

#include"iowave.h"
#include"host_threads.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"wave_lib.h"
#include<fstream>

/*--------------------------------------------------------------------
Open sides of a coast (NHFLOW)

A relaxation zone with the waves of B 92 along y- or y+ (B 520 method 1,
B 521 edge 3 or 4) whose depth changes from the offshore side to the
shore is the open side of a coast. Before, it imposed the waves of the
offshore depth up to the shoreline, together with still water and no
current, behind a wall: it stopped the set-up and the longshore current.

The coast outside is taken as uniform along the side, with the depth
profile averaged over the width of the zone.

Waves. Each component is carried from the offshore side towards the
shore over this profile: its alongshore wave number k_y stays constant
(Snell), k from the local depth, phase = int k_x dx + k_y y - omega t;
the amplitude from the energy flux (shoaling, refraction); the velocities
from continuity over the local depth; regular waves with their bound
second harmonic. The energy they have lost and the phase they have gained
in the domain next to the zone (a strip of a quarter of its width) goes
into them (nhflow_lateral_strip). Regular waves are given up to H/h = 0.25
and free from 0.4 on, before they break; from there to the shore they
follow the first four harmonics of the strip. Irregular waves are given
through the outer surf zone, up to Hs/h = 0.6, and free from 0.8 on.

Mean flow. The zone nudges the state only in the band of the waves
(nhflow_lateral_relax). Set-up, undertow and longshore current are those
of the momentum balance, held to the mean of the strip, so that there is
no difference along the coast; offshore of the breaker zone the level of
the two sides is the same, with irregular waves the flux of alongshore
momentum (waves and mean level together) as far as they are given. The turbulence of the breaking waves stays
(turb_relax_nhflow; the zones along x- take it out).

Tide and current. A background (B 510 - 515, B 523) of the zone, or else
that of the zone along x-, gives the current along the coast offshore of
the breaking waves and the level, to which the mean of the strip is
added. Without one there is no current in the outer half of the region
without breaking waves. When the level or the current of the strip has
changed (nhflow_lateral_state), the waves are carried over the profile
again, on this level and with sigma = omega - k_y V.

Edge. The waves pass the edge behind the zone with their speed along the
coast, irregular waves component by component (nhflow_lateral_ghost), the
mean flow with zero gradient (nhflow_lateral_edge). The sides
need to be outflow sides in DIVEMesh (C 12 2, C 13 2). In the corner with
the generation zone along x- that zone acts with its own weight.

The semi-implicit step (A 510 11 - 13) takes the edges as Riemann faces
and relaxes the zones at its end. The device (N 60) leaves the columns
of the zones and the edges to the host (iowave_nhflow_device.cpp).

The coast outside has no other source than the profile: where the bed
varies along the shore, the longshore current needs about h/c_f behind
the up-wave side to adjust to the coast inside.

REEF3D_Log/REEF3D-NHFLOW-iowave-open-side-3.dat, -4.dat: the waves of the
side y-, y+ over x.
--------------------------------------------------------------------*/

// before the open edges are set (iowave::ini): the edge behind such a zone
void iowave::nhflow_lateral_ini(lexer *p)
{
    if(p->A10!=5 || p->j_dir!=1 || !relax_gen)
    return;

    // the components of irregular waves are fixed but for k (on a background, B 530)
    wave_harm h;
    double wd = 0.0;
    const bool waves = wave_harmonics_c(h,wd) || wave_irregular_c(lat_ir,wd);

    std::vector<bc_zone> add;

    for(const bc_zone &z : zones.relax)
    {
        if(!z.user || (z.edge!=3 && z.edge!=4) || z.block>0 || zones.open_edge(z.edge)!=nullptr)
        continue;

        // the waves of B 92 only
        bool own = true;
        for(int s : z.sources)
        if(s!=1)
        own = false;

        if(z.sources.empty() && p->B500>0)
        own = false;

        const int bc = z.edge==3 ? p->bcside3 : p->bcside2;

        if(!own || bc!=2)
        continue;

        if(!waves)
        {
            if(p->mpirank==0)
            cout<<"iowave: zone "<<z.id<<" at "<<(z.edge==3 ? "y-" : "y+")<<": the open side of a coast works with regular waves (B 92 2, 4, 5) and first-order irregular waves, not with B 92 "<<p->B92<<endl;
            continue;
        }

        bc_zone e = z;
        e.method = bc_method::lateral;
        e.sources.clear();
        add.push_back(e);

        lateral_side s;
        s.zone = z.id;
        s.edge = z.edge;

        // the background of the side: its own or that of the generation zone along x-
        int ib = z.bg;
        for(const bc_zone &q : zones.relax)
        if(ib<=0 && q.edge==1)
        ib = q.bg;
        s.bg = ib>0 ? bgs.index(ib) : -1;
        s.cur = bgs.carries_current(s.bg);
        lat.push_back(s);
    }

    for(const bc_zone &z : add)
    zones.edges.push_back(z);
}

// k of omega^2 = g k tanh(k h)
static double disp_k(double w, double g, double h)
{
    const double a = w*w*h/g;
    double x = a<1.0 ? sqrt(a)*(1.0+a/6.0) : a;

    for(int q=0; q<50; ++q)
    {
        const double t = tanh(x);
        const double dx = (x*t-a)/(t + x*(1.0-t*t));
        x -= dx;

        if(fabs(dx)<1.0e-12*x)
        break;
    }

    return x/h;
}

// the components of the B 92 waves in the global frame: eta = a cos(kx x + ky y - w t + f)
void iowave::nhflow_lateral_components(lexer *p)
{
    wave_harm h;
    double wd = 0.0;
    lat_A.clear(); lat_w.clear(); lat_kx.clear(); lat_ky.clear(); lat_F.clear();
    lat_harm = 1;

    if(wave_harmonics_c(h,wd) && h.nh>0)
    {
        lat_A.push_back(h.E[0]); lat_w.push_back(h.omega);
        lat_kx.push_back(h.k*cos(gamma)); lat_ky.push_back(h.k*sin(gamma));
        lat_F.push_back(h.phase0 - h.k*(p->B105_2*cos(gamma) + p->B105_3*sin(gamma)));
        lat_wd = h.depth;
        lat_harm = h.nh>1 ? 2 : 1;
    }
    else
    {
        // k, the amplitude factor and the depth on a background (B 530) from the library
        int id, type;
        double rot;
        const wave_lib *lib = p->B530>0 ? wave_source_lib(0,id,type,rot) : nullptr;
        const wave_irr &q = lat_ir;
        lat_wd = lib!=nullptr ? lib->wave_depth() : q.d;

        for(int m=0; m<q.M; ++m)
        {
            double k = q.k[m], af = 1.0, om, sg, b;
            if(lib!=nullptr)
            lib->wave_comp(m,k,om,sg,b,af);

            const double kx = k*(q.cb[m]*cos(gamma) - q.sb[m]*sin(gamma));
            const double ky = k*(q.cb[m]*sin(gamma) + q.sb[m]*cos(gamma));
            lat_A.push_back(q.A[m]*af); lat_w.push_back(q.w[m]);
            lat_kx.push_back(kx); lat_ky.push_back(ky);
            lat_F.push_back(-q.e[m] - kx*p->B105_2 - ky*p->B105_3);
        }
    }

    // omega/k_y, the same from the offshore side to the shore (irregular waves: energy mean)
    double sw = 0.0, sk = 0.0;
    for(size_t m=0; m<lat_w.size(); ++m)
    {
        sw += lat_A[m]*lat_A[m]*lat_w[m];
        sk += lat_A[m]*lat_A[m]*lat_ky[m];
    }
    lat_cy = fabs(sk)>1.0e-6*sw ? sw/sk : 0.0;
}

void iowave::nhflow_lateral_build(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    lat_built = true;
    const double g = fabs(p->W22);

    // such a zone in front of a wall: the waves of the offshore depth, no current
    if(p->A10==5 && p->j_dir==1)
    for(const bc_zone &z : zones.relax)
    {
        if(!z.user || (z.edge!=3 && z.edge!=4) || z.block>0 || zones.open_edge(z.edge)!=nullptr)
        continue;

        double hd = 0.0;
        for(size_t q=0; q<gen_i.size(); ++q)
        {
            i = gen_i[q];
            j = gen_j[q];
            const bc_zone *b = zones.relax_zone_at(p->pos_x(),p->pos_y());

            if(b!=nullptr && b->user && b->id==z.id)
            hd = MAX(hd,1.0-d->depth(i,j)/p->wd);
        }
        hd = pgc->globalmax(hd);

        if(hd>0.5 && p->mpirank==0)
        cout<<"iowave: zone "<<z.id<<" at "<<(z.edge==3 ? "y-" : "y+")<<" reaches from the wave depth to shallow water, but this side is a wall: for the open side of a coast it needs to be an outflow side in DIVEMesh ("
            <<(z.edge==3 ? "C 13 2" : "C 12 2")<<")"<<endl;
    }

    if(lat.empty())
    return;
    const int nx = p->gknox;

    nhflow_lateral_components(p);

    const int M = int(lat_w.size());
    const double wd = lat_wd;
    lat_T = p->wTp>0.0 ? p->wTp : p->wT;

    // the column map: the side of a column of the generation zone, -1 none
    lat_col.assign(size_t(p->imax)*size_t(p->jmax),-1);

    for(size_t s=0; s<lat.size(); ++s)
    {
        lateral_side &S = lat[s];

        std::vector<double> v(3*size_t(nx),0.0);

        for(size_t q=0; q<gen_i.size(); ++q)
        {
            i = gen_i[q];
            j = gen_j[q];
            const bc_zone *z = zones.relax_zone_at(p->pos_x(),p->pos_y());

            if(z==nullptr || z->id!=S.zone || !z->user)
            continue;

            const size_t gi = size_t(p->origin_i+i);
            v[3*gi]   += 1.0;
            v[3*gi+1] += p->XP[IP];
            v[3*gi+2] += d->depth(i,j);
        }

        pgc->globalsum(v.data(),int(v.size()));

        std::vector<double> x(nx,0.0), hs(nx,0.0);
        int n0=-1, n1=-1;

        for(int q=0; q<nx; ++q)
        if(v[3*size_t(q)]>0.5)
        {
            if(n0<0)
            n0 = q;
            n1 = q;
            x[q] = v[3*size_t(q)+1]/v[3*size_t(q)];
            hs[q] = v[3*size_t(q)+2]/v[3*size_t(q)];
        }

        // a level bed at the wave depth: the zone as before
        double dev = 0.0;
        for(int q=n0; q<=n1 && n0>=0; ++q)
        dev = MAX(dev,fabs(hs[q]-wd)/wd);

        S.on = n0>=0 && dev>0.01;

        if(!S.on)
        continue;

        S.n0 = n0; S.n1 = n1;
        S.xx = x; S.hs = hs;
        S.r.assign(nx,1.0); S.ph.assign(nx,0.0); S.st.assign(6*size_t(nx),0.0);
        S.mw.assign(size_t(nx)*(1+4*p->knoz),0.0); S.mm = S.mw; S.mn = 0;
        S.lv.assign(nx,0.0); S.sb.assign(nx,0.0); S.fs.assign(nx,0.0); S.fy.assign(nx,0.0); S.vc.assign(nx,0.0); S.Lo = 0.0;
        S.d = 0.0;
        for(const bc_zone &z : zones.relax)
        if(z.user && z.id==S.zone)
        S.d = z.d;

        if(M==1)
        {
            S.hw.assign(size_t(nx)*(1+6*p->knoz)*8,0.0);
            S.hh = S.hw;
            S.hn.assign(nx,0.0);
        }

        // the generation zone along x-: its weight also acts in the corner with the open side, with the same waves
        S.xz = p->xcoormin;
        S.wx.assign(nx,0.0);
        for(const bc_zone &z : zones.relax)
        if(z.d>0.0 && (z.edge==1 || (!z.user && fabs(z.xs-z.xe)<1.0e-6*z.d && fabs(z.xs-p->xcoormin)<z.d)))
        {
            S.xz = MAX(S.xz,p->xcoormin+z.d);
            for(int q=0; q<nx; ++q)
            S.wx[q] = MAX(S.wx[q],(exp(pow(MAX(1.0-fabs(x[q]-p->xcoormin)/z.d,0.0),3.5))-1.0)/(EE-1.0));
        }

        S.A0 = lat_A; S.kx0 = lat_kx; S.ky = lat_ky; S.F0 = lat_F; S.wd = lat_wd;
        nhflow_lateral_carry(p,S);

        if(p->mpirank==0)
        {
            int qm=n0;
            for(int q=n0; q<=n1; ++q)
            if(S.fade[q]>0.0)
            qm = q;

            cout<<"iowave: zone "<<S.zone<<" at "<<(S.edge==3 ? "y-" : "y+")<<" is the open side of a coast: "<<M<<(M==1 ? " wave" : " wave components")
                <<" over the depth from "<<hs[n0]<<" m to "<<hs[qm]<<" m"<<(M==1 ? ", from there to the shore those inside the domain" : ", free from there to the shore")<<"; the mean flow is free"<<endl;

            nhflow_lateral_print(p,S);
        }
    }

    // the columns
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];
        const bc_zone *z = zones.relax_zone_at(p->pos_x(),p->pos_y());

        if(z==nullptr || !z->user)
        continue;

        for(size_t s=0; s<lat.size(); ++s)
        if(lat[s].on && z->id==lat[s].zone)
        {
        lat_col[IJ] = int(s);
        lat_on = true;
        }
    }

    const size_t ns = size_t(p->imax)*size_t(p->jmax);
    lat_h0.assign(ns,0.0); lat_be.assign(ns,0.0); lat_bu.assign(ns,0.0); lat_bv.assign(ns,0.0);

    lat_ta = 0.0;
    for(const lateral_side &S : lat)
    if(S.on)
    lat_ta = MAX(lat_ta,S.ta);

    if(lat_on)
    nhflow_lateral_restore(p);

    for(lateral_side &S : lat)
    if(S.on)
    nhflow_lateral_tables(p,S,true);
}

// The level of the water (tide, surge) and the current along the coast of the strip, offshore of the breaking waves:
// when they have changed by 1% of the depth and 2% of the wave speed, the waves are carried over the profile again
bool iowave::nhflow_lateral_state(lexer *p, lateral_side &S, const std::vector<double> &v, const std::vector<double> &bv)
{
    const int nx = p->gknox;
    const int nm = 1+4*p->knoz;
    const double g = fabs(p->W22);

    double lo=0.0, nl=0.0, hm=1.0e20, dv=0.0;
    std::vector<double> vc(nx,0.0);

    for(int q=S.n0; q<=S.n1; ++q)
    if(S.off[q]>=0.5 && S.xx[q]>S.xz && v[6*size_t(q)]>0.5)
    {
        lo += S.lv[q] + bv[q] - S.eb[q];
        nl += 1.0;
        hm = MIN(hm,S.hs[q]);

        for(int m=0; m<p->knoz; ++m)
        vc[q] += S.mm[size_t(q)*nm+1+4*m+2]*p->DZN[m+marge];

        dv = MAX(dv,fabs(vc[q]-S.vc[q])/sqrt(g*S.D[q]));
    }

    if(nl<0.5)
    return false;

    lo /= nl;

    if(fabs(lo-S.Lo)<0.01*hm && dv<0.02)
    return false;

    // the generation zone along x- : the current of the first column behind it; to the shore that of the last one
    int q0=-1, q1=-1;
    for(int q=S.n0; q<=S.n1; ++q)
    if(S.off[q]>=0.5 && S.xx[q]>S.xz && v[6*size_t(q)]>0.5)
    {
        q0 = q0<0 ? q : q0;
        q1 = q;
    }

    for(int q=S.n0; q<=S.n1; ++q)
    S.vc[q] = vc[q<q0 ? q0 : q>q1 ? q1 : q];

    S.Lo = lo;
    nhflow_lateral_components(p);
    S.A0 = lat_A; S.kx0 = lat_kx; S.ky = lat_ky; S.F0 = lat_F; S.wd = lat_wd;
    nhflow_lateral_carry(p,S);

    return true;
}

// The waves from the offshore side to the shore over the depth profile of the side, with the mean level Lo of the water
// (tide, surge) and the current vc along the coast
void iowave::nhflow_lateral_carry(lexer *p, lateral_side &S)
{
    const double g = fabs(p->W22);
    const int nx = p->gknox;
    const int M = int(lat_w.size());
    const int n0 = S.n0, n1 = S.n1;
    const bool reg = M==1;
    const std::vector<double> &x = S.xx, &W = lat_w, &A = S.A0, &KX = S.kx0, &KY = S.ky, &F = S.F0;

    S.D.assign(nx,0.0); S.fade.assign(nx,0.0); S.off.assign(nx,0.0); S.wn.assign(nx,0.0); S.H.assign(nx,0.0); S.eb.assign(nx,0.0);
    S.a.assign(size_t(M)*nx,0.0f); S.k.assign(size_t(M)*nx,0.0f); S.kx.assign(size_t(M)*nx,0.0f); S.psi.assign(size_t(M)*nx,0.0);
    S.r2.assign(nx,0.0); S.b2.assign(nx,0.0); S.sg.assign(size_t(M)*nx,0.0f);
    S.ta = 0.0;

    std::vector<double> hs = S.hs;
    for(double &q : hs)
    q += S.Lo;

    // the state at the offshore end: the waves of the theory
    std::vector<double> fl(M), ps(M), k(M), kx(M), am(A);
    double Et = 0.0;
    for(int m=0; m<M; ++m)
    {
        const double kk = sqrt(KX[m]*KX[m]+KY[m]*KY[m]);
        const double kh2 = MIN(2.0*kk*S.wd,700.0);
        // the flux of the wave action, sigma = omega - k_y V
        const double cg = 0.5/kk*(1.0+kh2/sinh(kh2));
        fl[m] = KX[m]>0.0 ? 0.5*g*A[m]*A[m]*cg*KX[m]/kk : 0.0;
        ps[m] = KX[m]*x[n0] + F[m];
        k[m] = kk;
        kx[m] = KX[m];
        Et += 0.5*A[m]*A[m];
    }

    double H = sqrt(8.0*Et), eb = 0.0, Sx = 0.0;
    const double Hin = H;
    const double xz = S.xz;
    bool first = true, dry = false;
    const int ns = 8;

    for(int q=n0; q<=n1; ++q)
    {
        const int nq = first ? 1 : ns;

        for(int r=1; r<=nq && !dry; ++r)
        {
            const double w = double(r)/double(nq);
            const double dx = first ? 0.0 : (x[q]-x[q-1])/double(nq);
            const double D = (first ? hs[q] : (1.0-w)*hs[q-1] + w*hs[q]) + eb;

            // the end: the waves break before
            if(D<Hin)
            {
                dry = true;
                break;
            }

            // the phase speed with the wave height (Booij 1981): from the generation zone on
            const double xx = first ? x[q] : (1.0-w)*x[q-1] + w*x[q];
            const double De = D + (xx>xz ? 0.5*H : 0.0);
            const double vc = first ? S.vc[q] : (1.0-w)*S.vc[q-1] + w*S.vc[q];

            double E = 0.0, Sn = 0.0;
            for(int m=0; m<M; ++m)
            {
                const double sg = W[m] - KY[m]*vc;

                // stopped by the current
                if(sg<=0.05*W[m])
                {
                    am[m] = 0.0;
                    continue;
                }

                const double kn = disp_k(sg,g,De);
                const double k2 = kn*kn - KY[m]*KY[m];
                const double kxn = k2>0.0 ? sqrt(k2) : 0.0;
                ps[m] += 0.5*(kx[m]+kxn)*dx;
                kx[m] = kxn;
                k[m] = kn;

                if(kxn<=0.05*kn)
                {
                    am[m] = 0.0;
                    continue;
                }

                const double kh2 = MIN(2.0*kn*D,700.0);
                const double nn = 0.5*(1.0+kh2/sinh(kh2));
                const double cg = nn*sg/kn;
                const double ct = kxn/kn;
                if(m==0)
                S.ta += dx/(cg*ct);
                const double e = fl[m]*sg/(g*cg*ct);
                am[m] = sqrt(2.0*e);
                E += e;
                Sn += g*e*(nn*(1.0+ct*ct)-0.5);
            }

            H = sqrt(8.0*E);

            // set-up and set-down
            if(!first)
            eb -= (Sn-Sx)/(g*D);
            Sx = Sn;

        }

        first = false;

        if(dry)
        break;

        const double D = hs[q]+eb;
        S.D[q] = D;
        S.H[q] = H;
        S.eb[q] = eb;
        // given up to H/h = 0.25, free from 0.4 on (Hs/h for irregular waves), well before they break: the waves
        // steepen and break in the zone as inside the domain, regular waves with the harmonics of the strip. This is
        // also where the current along the coast and the level are held (off)
        const double fd = MIN(MAX((0.4 - (reg ? 1.0 : sqrt(2.0))*H/D)/0.15,0.0),1.0);
        S.off[q] = MIN(fd*fd*(3.0-2.0*fd), q>n0 ? S.off[q-1] : 1.0);

        // irregular waves are given through the outer surf zone, with the height they have left in the strip, up to
        // Hs/h = 0.6 (Hs without breaking), free from 0.8 on: where the up-wave side gives no waves, those from its
        // direction are missing inside, and the others arrive nearly normal to the shore
        const double fw = MIN(MAX((0.8 - sqrt(2.0)*H/D)/0.2,0.0),1.0);
        S.fade[q] = reg ? S.off[q] : MIN(fw*fw*(3.0-2.0*fw), q>n0 ? S.fade[q-1] : 1.0);

        S.wn[q] = S.fade[q];

        // regular waves: the bound second harmonic a2 = r a1 and its phase (Stokes; Doering & Bowen 1995)
        double r = 0.0, b2 = 0.0;
        if(reg && lat_harm==2)
        {
            const double c1 = 1.0/tanh(k[0]*D);
            r = MIN(0.25*k[0]*am[0]*c1*(3.0*c1*c1-1.0),0.35);
            const double Ur = 0.75*am[0]*k[0]/pow(k[0]*D,3.0);
            b2 = Ur>1.0e-3 ? 0.5*PI*(tanh(0.73/Ur)-1.0) : 0.0;
        }
        S.r2[q] = r;
        S.b2[q] = b2;

        for(int m=0; m<M; ++m)
        {
            const size_t t = size_t(m)*nx+q;
            S.a[t] = float(am[m]/sqrt(1.0+r*r));
            S.k[t] = float(k[m]);
            S.kx[t] = float(kx[m]);
            S.psi[t] = ps[m];
            S.sg[t] = float(W[m] - KY[m]*S.vc[q]);
        }
    }

    // the outer half of the region without breaking waves (between the zone along x- and the last column with the full
    // weight), to 0 over the inner half
    int q1 = n0;
    for(int q=n0; q<=n1; ++q)
    if(S.off[q]>=1.0)
    q1 = q;

    S.an.assign(nx,0.0);
    for(int q=n0; q<=n1; ++q)
    S.an[q] = MIN(MAX(2.0*(x[q1]-x[q])/MAX(x[q1]-xz,1.0e-6),0.0),1.0);
}

// REEF3D_Log: the waves of an open side of the coast
void iowave::nhflow_lateral_print(lexer *p, const lateral_side &S)
{
    std::ofstream o("./REEF3D_Log/REEF3D-NHFLOW-iowave-open-side-"+std::to_string(S.edge)+".dat");
    o<<"# the waves of the open side of the coast at "<<(S.edge==3 ? "y-" : "y+")<<" at t "<<p->simtime<<endl
     <<"# x  depth  H  direction [deg]  weight  H over H of the theory  phase ahead of the theory [rad]"<<endl;

    for(size_t q=0; q<S.D.size(); ++q)
    if(S.D[q]>0.0)
    o<<S.xx[q]<<" "<<S.D[q]<<" "<<S.H[q]*S.r[q]<<" "<<atan2(S.ky[0],S.kx[q])*180.0/PI<<" "<<S.fade[q]<<" "<<S.r[q]<<" "<<S.ph[q]<<endl;
}

// the rows of the strip inside the domain next to the zone of a side
std::vector<int> iowave::nhflow_lateral_rows(lexer *p, const lateral_side &S)
{
    std::vector<int> r;

    JLOOP
    {
        const double s = S.edge==3 ? p->YP[JP]-p->ycoormin : p->ycoormax-p->YP[JP];

        if(s>=S.d && s<=1.25*S.d)
        r.push_back(j);
    }

    return r;
}

// parts of 0 .. n-1: next to a device in the threads of the machine, else in one
void iowave::nhflow_lateral_par(int n, const std::function<void(int,int)> &f)
{
    if(lat_dev)
    host_par(n,f);

    else
    f(0,n);
}

// The waves inside the domain next to the zone (a strip of a quarter of its width) against the waves carried
// over the profile: the energy they have lost and the phase they have gained by their height, per grid column in x.
// Both go into the waves of the zone, so that the zone and the domain have the same waves (and no alongshore
// difference of the radiation stress, which would drive a current through the side).
void iowave::nhflow_lateral_strip(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const int nx = p->gknox;
    const int M = int(lat_w.size());
    const double t = p->simtime;
    const double T = lat_T;

    // once per step (a restart calls the targets again for the step of the checkpoint)
    if(lat_sc==p->count)
    return;

    lat_sc = p->count;

    if(lat_t0<0.0)
    {
        lat_t0 = t;
        lat_ts = t;
    }

    // regular waves: the first four harmonics of all fields over the period, in the phase k_y y - omega t
    if(M==1)
    for(lateral_side &S : lat)
    {
        if(!S.on)
        continue;

        const int nf = 1+6*p->knoz;
        const std::vector<int> jr = nhflow_lateral_rows(p,S);
        std::vector<double> cr(8*jr.size());

        for(size_t r=0; r<jr.size(); ++r)
        for(int n1=0; n1<4; ++n1)
        {
            const double th = double(n1+1)*(S.ky[0]*p->YP[jr[r]+marge] - lat_w[0]*t);
            cr[8*r+2*n1] = 2.0*p->dt*cos(th);
            cr[8*r+2*n1+1] = 2.0*p->dt*sin(th);
        }

        // the columns in x write their own sums
        nhflow_lateral_par(p->knox,[&](int i0, int i1)
        {
            for(int i=i0; i<i1; ++i)
            for(size_t r=0; r<jr.size(); ++r)
            {
            const int j = jr[r];
            const double *cs = &cr[8*r];

            PSLICECHECK4
            {
                const int gi = p->origin_i+i;
                S.hn[size_t(gi)] += p->dt;

                if(p->wet[IJ]==0 || S.hs[gi]+S.Lo<0.05*S.H[0])
                continue;

                double *h = &S.hw[size_t(gi)*nf*8];
                const double e = d->WL(i,j) - d->depth(i,j);
                for(int m=0; m<8; ++m)
                h[m] += e*cs[m];

                for(int k=0; k<p->knoz; ++k)
                {
                    const double f[6] = {d->U[IJK],d->UH[IJK],d->V[IJK],d->VH[IJK],d->W[IJK],d->WH[IJK]};
                    h = &S.hw[(size_t(gi)*nf + 1 + 6*k)*8];
                    for(int n1=0; n1<6; ++n1)
                    for(int m=0; m<8; ++m)
                    h[8*n1+m] += f[n1]*cs[m];
                }
            }
            }
        });
    }

    // samples: 16 per period. The level as difference to the background of the side (B 523)
    if(t>=lat_ts)
    {
        lat_ts = t + T/16.0;

        for(lateral_side &S : lat)
        {
            if(!S.on)
            continue;

            // cos, sin of k_y y - omega t per row
            const std::vector<int> jr = nhflow_lateral_rows(p,S);
            std::vector<double> cr(M*jr.size()), sr(M*jr.size());

            for(size_t r=0; r<jr.size(); ++r)
            for(int m=0; m<M; ++m)
            {
                const double th = S.ky[m]*p->YP[jr[r]+marge] - lat_w[m]*t;
                cr[r*M+m] = cos(th);
                sr[r*M+m] = sin(th);
            }

            nhflow_lateral_par(p->knox,[&](int i0, int i1)
            {
                for(int i=i0; i<i1; ++i)
                for(size_t r=0; r<jr.size(); ++r)
                {
                const int j = jr[r];

                PSLICECHECK4
                {
                    const int gi = p->origin_i+i;
                    double *q = &S.st[6*size_t(gi)];
                    double *mq = &S.mw[size_t(gi)*(1+4*p->knoz)];
                    q[0] += 1.0;

                    // the mean flow: level, U, U h, V, V h of the layers
                    const double e0 = S.bg>=0 ? bgs.eta(S.bg,p->XP[IP],p->YP[JP]) : 0.0;
                    mq[0] += d->WL(i,j) - d->depth(i,j) - e0;
                    S.sb[size_t(gi)] += e0;
                    if(p->wet[IJ]==1)
                    for(int k=0; k<p->knoz; ++k)
                    {
                        mq[1+4*k]   += d->U[IJK];
                        mq[1+4*k+1] += d->UH[IJK];
                        mq[1+4*k+2] += d->V[IJK];
                        mq[1+4*k+3] += d->VH[IJK];
                    }

                    // the flux of alongshore momentum through the section, without g d e of the mean level (added below)
                    if(M>1)
                    {
                        const double e = d->WL(i,j) - d->depth(i,j) - e0;
                        double fy = 0.5*9.81*e*e;
                        for(int k=0; k<p->knoz; ++k)
                        fy += p->DZN[k+marge]*d->WL(i,j)*(d->V[IJK]*d->V[IJK] - d->W[IJK]*d->W[IJK]);
                        S.fs[size_t(gi)] += fy;
                    }

                    if(S.D[gi]<=0.0 || p->wet[IJ]==0)
                    continue;

                    const double *pc = &S.pc[size_t(i)*M], *ps = &S.ps[size_t(i)*M], *cj = &cr[r*M], *sj = &sr[r*M];
                    double c1=0.0, s1=0.0;
                    for(int m=0; m<M; ++m)
                    {
                        c1 += pc[m]*cj[m] - ps[m]*sj[m];
                        s1 += ps[m]*cj[m] + pc[m]*sj[m];
                    }

                    const double et = d->WL(i,j) - d->depth(i,j);
                    q[1] += et;
                    q[2] += et*et;
                    q[3] += et*c1;
                    q[4] += et*s1;
                    q[5] += c1*c1;
                }
                }
            });
        }
    }

    // over whole periods: one for regular waves, five for irregular waves
    const double Tw = M==1 ? T : 5.0*T;

    if(t-lat_t0<Tw)
    return;

    lat_t0 += Tw;

    for(lateral_side &S : lat)
    {
        if(!S.on)
        continue;

        std::vector<double> v = S.st;
        std::fill(S.st.begin(),S.st.end(),0.0);
        pgc->globalsum(v.data(),int(v.size()));

        std::vector<double> mv = S.mw;
        std::fill(S.mw.begin(),S.mw.end(),0.0);
        pgc->globalsum(mv.data(),int(mv.size()));
        const int nm = 1+4*p->knoz;
        ++S.mn;

        std::vector<double> bv = S.sb;
        std::fill(S.sb.begin(),S.sb.end(),0.0);
        pgc->globalsum(bv.data(),nx);
        for(int q=0; q<nx; ++q)
        if(v[6*size_t(q)]>0.5)
        bv[q] /= v[6*size_t(q)];
        const double fm = MAX(1.0/double(S.mn),M==1 ? 0.33 : 1.0);

        S.fy = S.fs;
        std::fill(S.fs.begin(),S.fs.end(),0.0);
        pgc->globalsum(S.fy.data(),nx);
        for(int q=0; q<nx; ++q)
        S.fy[q] = v[6*size_t(q)]>0.5 ? S.fy[q]/v[6*size_t(q)] : 0.0;

        for(int q=0; q<nx; ++q)
        if(v[6*size_t(q)]>0.5)
        for(int m=0; m<nm; ++m)
        S.mm[size_t(q)*nm+m] += fm*(mv[size_t(q)*nm+m]/v[6*size_t(q)] - S.mm[size_t(q)*nm+m]);

        S.lv.assign(nx,0.0);
        for(int q=0; q<nx; ++q)
        S.lv[q] = S.mm[size_t(q)*nm];

        const bool nw = nhflow_lateral_state(p,S,v,bv);

        for(int q=0; q<nx; ++q)
        {
            const double *u = &v[6*size_t(q)];

            if(u[0]<10.0 || S.fade[q]<=0.0 || S.xx[q]<S.xz)
            continue;

            const double ve = u[2]/u[0] - pow(u[1]/u[0],2.0);
            const double vt = u[5]/u[0]*(1.0+S.r2[q]*S.r2[q]);
            const double c = u[3]/u[0], s1 = u[4]/u[0];

            // no waves of the side there yet, or others
            if(vt<=0.0 || ve<0.1*vt || (c*c+s1*s1)<0.25*ve*vt)
            continue;

            const double f = 0.2;
            const double rn = MIN(MAX(sqrt(ve/vt),0.3),1.1);
            S.r[q] += f*(rn - S.r[q]);
            S.ph[q] += f*remainder(atan2(-s1,c) - S.ph[q],2.0*PI);
        }

        if(M==1)
        {
            std::vector<double> hv = S.hw, hm = S.hn;
            std::fill(S.hw.begin(),S.hw.end(),0.0);
            std::fill(S.hn.begin(),S.hn.end(),0.0);
            pgc->globalsum_n(hv.data(),hv.size());
            pgc->globalsum(hm.data(),nx);
            const size_t n8 = size_t(1+6*p->knoz)*8;

            for(int q=0; q<nx; ++q)
            if(hm[q]>0.0)
            for(size_t m=0; m<n8; ++m)
            S.hh[size_t(q)*n8+m] += fm*(hv[size_t(q)*n8+m]/hm[q] - S.hh[size_t(q)*n8+m]);

            // from the time on when the waves have reached the shore and settled
            const double w1 = MIN(MAX((t-S.ta-5.0*T)/(10.0*T),0.0),1.0);
            for(int q=0; q<nx; ++q)
            S.wn[q] = S.fade[q] + (1.0-S.fade[q])*w1*MIN(MAX(((S.hs[q]+S.Lo)/S.H[0]-0.1)/0.2,0.0),1.0);
        }

        nhflow_lateral_tables(p,S,nw);

        if(p->mpirank==0)
        nhflow_lateral_print(p,S);
    }

    // irregular waves: as far as the sides give waves, also where these break, the flux of alongshore momentum is the same
    // through both, as along a uniform coast: that of the waves and the pressure of the mean level together. The zones
    // follow the current of the domain, so that a difference can stand against the force of the breaking waves and hold
    // the current at any speed: a level 1 cm higher, or waves 10 % higher, on one side are enough. The level takes out
    // what remains of the difference, averaged over the depth in x, by its sum lat_di
    if(M>1 && lat.size()==2 && lat[0].on && lat[1].on && lat[0].mn>0 && lat[1].mn>0)
    {
        std::vector<double> df(nx,0.0);
        lat_di.resize(nx,0.0);

        for(int q=0; q<nx; ++q)
        if(lat[0].fade[q]>0.0 && lat[1].fade[q]>0.0 && lat[0].D[q]>0.0 && lat[1].D[q]>0.0)
        df[q] = (lat[1].fy[q]-lat[0].fy[q])/(0.5*9.81*(lat[0].D[q]+lat[1].D[q])) + lat[1].lv[q]-lat[0].lv[q];

        for(int q=0; q<nx; ++q)
        {
            const double w = MIN(lat[0].fade[q],lat[1].fade[q]);
            const double D = MAX(0.5*(lat[0].D[q]+lat[1].D[q]),0.0);
            double a=0.0, n1=0.0;

            for(int r=q; r>=0 && lat[0].xx[q]-lat[0].xx[r]<=D; --r)
            {a += df[r]; n1 += 1.0;}
            for(int r=q+1; r<nx && lat[0].xx[r]-lat[0].xx[q]<=D; ++r)
            {a += df[r]; n1 += 1.0;}

            if(lat[0].mn>2)
            lat_di[q] = w>0.0 ? MIN(MAX(lat_di[q] + 0.3*a/n1,-0.02*D),0.02*D) : 0.0;

            const double l0 = lat[0].lv[q], l1 = lat[1].lv[q];
            lat[0].lv[q] = (1.0-0.5*w)*l0 + 0.5*w*(l1+lat_di[q]);
            lat[1].lv[q] = (1.0-0.5*w)*l1 + 0.5*w*(l0-lat_di[q]);
        }
    }

    // offshore of the breaking waves the two sides have the same level: a slope along the coast would drive a current
    // through the domain, with little friction to stop it. What remains of the difference is taken out by its sum lat_dl
    if(M==1 && lat.size()==2 && lat[0].on && lat[1].on && lat[0].mn>0 && lat[1].mn>0 && !(lat[0].cur && lat[1].cur))
    {
        double dl=0.0, nd=0.0;
        for(int q=0; q<nx; ++q)
        if(lat[0].xx[q]>lat[0].xz && MIN(lat[0].off[q],lat[1].off[q])>=1.0)
        {
            dl += lat[1].lv[q]-lat[0].lv[q];
            nd += 1.0;
        }

        const double lm = 0.05*lat[0].H[0];
        lat_dl = MIN(MAX(lat_dl + (nd>0.0 ? 0.3*dl/nd : 0.0),-lm),lm);

        for(int q=0; q<nx; ++q)
        {
            const double w = 0.5*MIN(lat[0].off[q],lat[1].off[q]);
            const double l0 = lat[0].lv[q], l1 = lat[1].lv[q];
            lat[0].lv[q] = (1.0-w)*l0 + w*(l1+lat_dl);
            lat[1].lv[q] = (1.0-w)*l1 + w*(l0-lat_dl);
        }
    }
}

// the amplitudes and velocities of the waves of the sides at the columns of this rank: per column in x and mode (component,
// harmonic) a cos, a sin of the phase at y = 0, t = 0, and u, v, w of the layers over eta; again when r and ph change;
// sv: the transport of the waves along the coast per layer
void iowave::nhflow_lateral_tables(lexer *p, lateral_side &S, bool vel)
{
    const int nx = p->gknox;
    const int M = int(lat_w.size());
    const int Q = M*lat_harm;
    const int nz = p->knoz;

    S.ac.resize(size_t(p->knox)*Q);
    S.as.resize(size_t(p->knox)*Q);
    S.sv.resize(size_t(p->knox)*nz);
    S.pc.resize(size_t(p->knox)*M);
    S.ps.resize(size_t(p->knox)*M);

    if(vel)
    S.tv.assign(size_t(p->knox)*Q*3*nz,0.0f);

    ILOOP
    {
        const int gi = p->origin_i+i;
        const double D = S.D[gi];

        for(int m=0; m<M; ++m)
        {
            const size_t e = size_t(m)*nx+gi;
            S.pc[size_t(i)*M+m] = S.a[e]*cos(S.psi[e]);
            S.ps[size_t(i)*M+m] = S.a[e]*sin(S.psi[e]);
        }

        for(int m=0; m<M; ++m)
        for(int h=1; h<=lat_harm; ++h)
        {
            const size_t e = size_t(m)*nx+gi;
            const int q = m*lat_harm+h-1;
            const double a = D>0.0 ? S.a[e]*S.r[gi]*(h==1 ? 1.0 : S.r2[gi]) : 0.0;
            const double f = double(h)*(S.psi[e] + S.ph[gi]) + (h==1 ? 0.0 : S.b2[gi]);
            S.ac[size_t(i)*Q+q] = a*cos(f);
            S.as[size_t(i)*Q+q] = a*sin(f);

            if(!vel || S.a[e]<=0.0f || D<=0.0)
            continue;

            // u = c kd cosh(kd s)/sinh(kd)/D, w = n omega sinh(kd s)/sinh(kd)
            const double k1 = S.k[e];
            const double kd = MIN(double(h)*k1*D,300.0);
            const double sh = 1.0/sinh(kd);

            for(k=0; k<nz; ++k)
            {
                float *v = &S.tv[size_t(i)*Q*3*nz + size_t(3*k)*Q + q];
                const double uh = S.sg[e]/k1*kd/D*sh*cosh(kd*p->ZP[KP]);
                v[0]   = float(uh*S.kx[e]/k1);
                v[Q]   = float(uh*S.ky[m]/k1);
                v[2*Q] = float(double(h)*S.sg[e]*sh*sinh(kd*p->ZP[KP]));
            }
        }

        // the mean of eta v, the transport of the waves along the coast
        for(k=0; k<nz; ++k)
        {
            const float *v = &S.tv[size_t(i)*Q*3*nz + size_t(3*k+1)*Q];
            double q1 = 0.0;
            for(int m=0; m<Q; ++m)
            q1 += 0.5*v[m]*(pow(S.ac[size_t(i)*Q+m],2.0) + pow(S.as[size_t(i)*Q+m],2.0));
            S.sv[size_t(i)*nz+k] = q1;
        }
    }
}

namespace
{
    // the sum of a b in 32 parts (the compiler makes vectors of it, eight of four parts that do not wait for each other;
    // the same for every machine)
    inline double lat_dot(const float *a, const float *b, int n)
    {
        constexpr int P=32;
        float s[P] = {};
        int m=0;
        for(; m+P<=n; m+=P)
        for(int q=0; q<P; ++q)
        s[q] += a[m+q]*b[m+q];

        double r=0.0;
        for(; m<n; ++m)
        r += double(a[m]*b[m]);

        for(int q=0; q<P; ++q)
        r += double(s[q]);

        return r;
    }
}

// the waves of the open sides into the target arrays of the generation zone, after nhflow_precalc_relax
void iowave::nhflow_lateral_targets(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(!lat_built)
    nhflow_lateral_build(p,d,pgc);

    if(!lat_on)
    return;

    // the background of the columns of the sides (B 523): level and current along the coast
    for(size_t q=0; q<gen_i.size(); ++q)
    {
        i = gen_i[q];
        j = gen_j[q];
        const int s = lat_col[IJ];
        lat_h0[IJ] = d->depth(i,j);

        if(s<0 || lat[size_t(s)].bg<0)
        continue;

        const int b = lat[size_t(s)].bg;
        lat_be[IJ] = bgs.eta(b,p->XP[IP],p->YP[JP]);
        bgs.vel(b,d->depth(i,j),p->XP[IP],p->YP[JP],lat_bu[IJ],lat_bv[IJ]);
    }

    nhflow_lateral_strip(p,d,pgc);

    // the start: the current along the coast offshore of the breaking waves
    lat_w0 = MIN(MAX(2.0-(p->simtime-lat_ta)/(10.0*lat_T),0.0),1.0);

    const double t = p->simtime;
    const int M = int(lat_w.size());
    const int Q = M*lat_harm;
    const int nz = p->knoz;
    const int nf = 1+6*nz;

    // cos, sin of n (k_y y - omega t) per row
    std::vector<double> ce(size_t(p->knoy)*Q), se(size_t(p->knoy)*Q);
    std::vector<char> row(size_t(p->knoy),0);

    // the columns of the sides, the first index of their targets in uval .. WHval
    if(lat_cl.empty())
    {
        count=0;
        for(size_t q=0; q<gen_i.size(); ++q)
        {
            i = gen_i[q];
            j = gen_j[q];

            if(lat_col[IJ]>=0)
            {
            lat_cl.push_back(i);
            lat_cl.push_back(j);
            lat_cl.push_back(count);
            }

            KLOOP
            PCHECK
            ++count;
        }
    }

    for(size_t q=0; q<lat_cl.size(); q+=3)
    {
        i = lat_cl[q];
        j = lat_cl[q+1];

        if(row[size_t(j)]==0)
        {
            const lateral_side &S = lat[size_t(lat_col[IJ])];
            double *cj = &ce[size_t(j)*Q], *sj = &se[size_t(j)*Q];
            row[size_t(j)] = 1;
            for(int m=0; m<M; ++m)
            for(int h=1; h<=lat_harm; ++h)
            {
                const double th = double(h)*(S.ky[m]*p->YP[JP] - lat_w[m]*t);
                cj[m*lat_harm+h-1] = cos(th);
                sj[m*lat_harm+h-1] = sin(th);
            }
        }
    }

    nhflow_lateral_par(int(lat_cl.size()/3),[&](int q0, int q1)
    {
    std::vector<double> co(Q), si(Q), rc(nf);
    std::vector<float> cf(Q), sf(Q);

    for(int q=q0; q<q1; ++q)
    {
        const int i = lat_cl[3*size_t(q)], j = lat_cl[3*size_t(q)+1], c0 = lat_cl[3*size_t(q)+2];
        const lateral_side &S = lat[size_t(lat_col[IJ])];
        const int gi = p->origin_i+i;
        const double *cj = &ce[size_t(j)*Q], *sj = &se[size_t(j)*Q];

        const double *ac = &S.ac[size_t(i)*Q], *as = &S.as[size_t(i)*Q];
        double et = 0.0;
        for(int m=0; m<Q; ++m)
        {
            co[m] = ac[m]*cj[m] - as[m]*sj[m];
            si[m] = as[m]*cj[m] + ac[m]*sj[m];
            et += co[m];
        }

        for(int m=0; m<Q; ++m)
        {
            cf[m] = float(co[m]);
            sf[m] = float(si[m]);
        }

        // regular waves nearer to the shore: the harmonics of the strip
        const double wn = S.wn[gi];
        const double wt = wn>0.0 ? S.fade[gi]/wn : 0.0;
        if(wt<1.0 && S.hh.size()>0)
        {
            const double *h = &S.hh[size_t(gi)*nf*8];
            std::fill(rc.begin(),rc.end(),0.0);
            for(int n1=0; n1<4; ++n1)
            {
                const double th = double(n1+1)*(S.ky[0]*p->YP[JP] - lat_w[0]*t);
                const double c1 = cos(th), s1 = sin(th);
                for(int m=0; m<nf; ++m)
                rc[m] += h[8*m+2*n1]*c1 + h[8*m+2*n1+1]*s1;
            }
        }

        eta(i,j) = wt*et + (1.0-wt)*rc[0];
        const double hv = MAX(d->depth(i,j) + S.Lo + S.eb[gi] + et,0.0);

        int c=c0;
        for(int k=0; k<nz; ++k)
        PCHECK
        {
            const float *v = &S.tv[size_t(i)*Q*3*nz + size_t(3*k)*Q];
            const float *v1 = v+Q, *v2 = v+2*Q;
            const double u1 = lat_dot(v,cf.data(),Q), u2 = lat_dot(v1,cf.data(),Q), u3 = lat_dot(v2,sf.data(),Q);

            const double *r = &rc[1+6*size_t(k)];
            uval[c]  = wt*u1    + (1.0-wt)*r[0];
            UHval[c] = wt*hv*u1 + (1.0-wt)*r[1];
            vval[c]  = wt*u2    + (1.0-wt)*r[2];
            VHval[c] = wt*hv*u2 + (1.0-wt)*r[3];
            wval[c]  = wt*u3    + (1.0-wt)*r[4];
            WHval[c] = wt*hv*u3 + (1.0-wt)*r[5];
            ++c;
        }
    }
    });

    if(M>1)
    for(lateral_side &S : lat)
    if(S.on)
    nhflow_lateral_ghost(p,d,S);

    pgc->gcsl_start4(p,eta,50);
}

// Irregular waves: every component has its own speed along the coast, c_y = omega/k_y, from all directions of the
// spectrum. The waves of the zone with their weight in the edge cell and in the three cells behind the edge, per column:
// eta and U, V, W, U h, V h, W h of the layers (nhflow_lateral_edge)
void iowave::nhflow_lateral_ghost(lexer *p, fdm_nhf *d, lateral_side &S)
{
    const int j0 = S.edge==3 ? 0 : p->knoy-1;
    const double yb = S.edge==3 ? p->YN[marge]-p->ycoormin : p->ycoormax-p->YN[p->knoy+marge];

    if(fabs(yb)>0.01*p->DYN[j0+marge])
    return;

    const double dj = S.edge==3 ? -1.0 : 1.0;
    const double t = p->simtime;
    const double rp = ramp(p);
    const int M = int(lat_w.size());
    const int nz = p->knoz;
    const size_t nf = size_t(1+6*nz);
    S.eg.assign(4*nf*size_t(p->knox),0.0);

    std::vector<double> cj(4*size_t(M)), sj(4*size_t(M));
    for(int s=0; s<4; ++s)
    for(int m=0; m<M; ++m)
    {
        const double th = S.ky[m]*(p->YP[j0+marge] + dj*double(s)*p->DYN[j0+marge]) - lat_w[m]*t;
        cj[size_t(s)*M+m] = cos(th);
        sj[size_t(s)*M+m] = sin(th);
    }

    nhflow_lateral_par(p->knox,[&](int i0, int i1)
    {
    std::vector<float> cf(M), sf(M);

    for(int i=i0; i<i1; ++i)
    {
        const int gi = p->origin_i+i;
        const int j = j0;

        if(S.fade[gi]<=0.0 || lat_col[IJ]<0)
        continue;

        const double *ac = &S.ac[size_t(i)*M], *as = &S.as[size_t(i)*M];

        for(int s=0; s<4; ++s)
        {
            const double *c = &cj[size_t(s)*M], *q = &sj[size_t(s)*M];
            double *g = &S.eg[(4*size_t(i)+size_t(s))*nf];
            double et = 0.0;
            for(int m=0; m<M; ++m)
            {
                const double a = ac[m]*c[m] - as[m]*q[m];
                et += a;
                cf[m] = float(a);
                sf[m] = float(as[m]*c[m] + ac[m]*q[m]);
            }

            const double hv = MAX(d->depth(i,j) + S.Lo + S.eb[gi] + et,0.0);
            g[0] = et;

            for(int k=0; k<nz; ++k)
            {
                const float *v = &S.tv[size_t(i)*M*3*nz + size_t(3*k)*M];
                double *u = &g[1+6*size_t(k)];
                u[0] = lat_dot(v,cf.data(),M);
                u[1] = lat_dot(v+M,cf.data(),M);
                u[2] = lat_dot(v+2*M,sf.data(),M);
                for(int m=0; m<3; ++m)
                u[3+m] = hv*u[m];
            }
        }

        for(size_t m=0; m<4*nf; ++m)
        S.eg[4*size_t(i)*nf+m] *= rp*S.fade[gi];
    }
    });
}

// those of the column i, j of the edge, s cells behind it
const double* iowave::nhflow_lateral_ghost(lexer *p, int s) const
{
    if(!lat_on || lat_col[IJ]<0)
    return nullptr;

    const lateral_side &S = lat[size_t(lat_col[IJ])];

    return S.eg.empty() ? nullptr : &S.eg[(4*size_t(i)+size_t(s))*size_t(1+6*p->knoz)];
}

// the filters of a field (nhflow_lateral_relax)
void iowave::nhflow_lateral_filter(lowpass &lp, int n)
{
    if(lp.f.empty())
    {
        lp.f.assign(3*size_t(n),0.0);
        lp.c.assign(n,-1);
    }
}

// f nudged to the target f_t at the rate 4/T, but only what is left of the difference d = f - f_t after two
// high-pass filters of the time T/2 (updated once per step and cell): the waves are given, a slowly varying
// or steadily growing d (set-up, undertow, longshore current) passes. One filter is not enough, it holds a
// growing current back as an added mass (rate times filter time), and a full relaxation to the low-passed
// difference stops it.
// The mean of f (over 2 T) follows the mean flow inside the domain next to the zone at the rate 1/T: no
// alongshore difference of level and current. Field m of the strip (nhflow_lateral_strip): 0 level (f the depth
// h), 1 - 4 U, U h, V, V h of the layer k, -1 none.
// Offshore of the breaking waves next to nothing stops a current along the coast: what the start of the waves leaves
// there stays, and a difference in level of 0.1 mm between the two sides drives one. V is held to zero (V h: to the
// transport of the waves) in the outer half of this region, and in all of it until 10 periods after the waves have
// reached the shore, free there after 20. With a background (B 523) that carries a current, V is held to it in all of
// this region, and the level is that of the background plus the difference to it in the strip.
double iowave::nhflow_lateral_relax(lexer *p, lowpass &lp, int n, int idx, double tg, double f, int m, double h, int i, int j, int k)
{
    nhflow_lateral_filter(lp,n);

    const lateral_side &S = lat[size_t(lat_col[IJ])];
    const int gi = p->origin_i+i;

    // the background, V and V h offshore of the breaking waves
    const double hb = (m==0 ? h : lat_h0[IJ]) + lat_be[IJ];
    const double fp = m>0 && bgs.profiled(S.bg) ? bg_prof(p,S.bg,hb,k) : 1.0;
    const double ub = lat_bu[IJ]*fp, vb = lat_bv[IJ]*fp;

    const double aw = m>=3 ? S.off[gi]*(S.cur ? 1.0 : MAX(lat_w0,S.an[gi])) : 0.0;
    const double av = m==3 ? vb : m==4 ? vb*hb + S.sv[size_t(i)*size_t(p->knoz)+k] : 0.0;

    if(m==0)
    h = hb;

    double &l1 = lp.f[size_t(idx)];
    double &l2 = lp.f[size_t(n)+size_t(idx)];
    double &fm = lp.f[2*size_t(n)+size_t(idx)];
    const double d = f-tg;

    if(lp.c[idx]!=p->count)
    {
        const double r = MIN(2.0*p->dt/lat_T,1.0);
        l1 += r*(d-l1);
        l2 += r*(d-l1-l2);
        fm += MIN(0.5*p->dt/lat_T,1.0)*(f-h - fm);
        lp.c[idx] = p->count;
    }

    // irregular waves: over the whole width of the zone. Oblique ones pass its outer part in less than a period, and the
    // slow waves along the shore (edge waves) that the wave groups make would go to and fro between the two sides
    const double w = lat_w.size()>1 ? sqrt(MAX(1.0-relax4_wg(i,j),0.0)) : 1.0-relax4_wg(i,j);

    f -= w*S.wn[gi]*MIN(4.0*p->dt/lat_T,1.0)*(d-l1-l2);

    const double rm = w*MIN((m==0 ? 1.0+3.0*S.fade[gi] : 1.0)*p->dt/lat_T,1.0);

    if(m>=0 && S.mn>2 && S.hs[gi]+S.Lo>0.1*S.H[0])
    f -= rm*(1.0-aw)*(fm - (m==0 ? S.lv[gi] : S.mm[size_t(gi)*(1+4*p->knoz) + 4*k+m]));

    if(aw>0.0)
    f -= rm*aw*(fm-av);

    // the corner with the generation zone along x-
    const double tb = m==0 ? lat_be[IJ] : m==1 ? ub : m==2 ? ub*hb : m==3 ? vb : m==4 ? vb*hb : 0.0;
    return (1.0-S.wx[gi])*f + S.wx[gi]*(tg+tb);
}

// The ghost cells of the edge behind an open side. Along a uniform coast the waves are a function of x and
// t - y/c_y, c_y = omega/k_y (Snell: the same from the offshore side to the shore, also for broken waves), so the
// state at the distance s outside is that of the edge cell at the time t - s/c_y at the side the waves leave (from
// its last states) and t + s/c_y at the side they come from: the deviation from the mean is turned ahead by
// a = omega s/c_y with its value a quarter of a period ago, f' = cos(a) f'(t) - sin(a) f'(t-T/4), exact for the
// period T and without growth. The mean flow has a zero gradient. With a zero gradient of the waves themselves they
// turn to the shore at the edge, and the current has no wave force there.
void iowave::nhflow_lateral_edge(lexer *p, fdm_nhf *d, int side, int sc, int dj, double *U, double *V, double *W, double *UH, double *VH, double *WH, slice &WL)
{
    double *F[6] = {U,V,W,UH,VH,WH};
    std::deque<lateral_hist> &H = lat_hist[side];
    std::vector<double> &mean = lat_mean[side];
    const double T = p->wTp>0.0 ? p->wTp : p->wT;
    const double t = p->simtime;

    lateral_hist now;
    now.t = t;

    for(int list=0; list<2; ++list)
    {
    const int cnt = list==0 ? p->gcin_count : p->gcout_count;
    int **gc = list==0 ? p->gcin : p->gcout;

    for(n=0;n<cnt;++n)
    if(gc[n][3]==sc)
    {
        i=gc[n][0]; j=gc[n][1]; k=gc[n][2];
        const double *e = nhflow_lateral_ghost(p,0);
        for(int m=0; m<6; ++m)
        now.f.push_back(F[m][IJK] - (e!=nullptr ? e[1+6*size_t(k)+m] : 0.0));
        now.f.push_back(WL(i,j) - (e!=nullptr ? e[0] : 0.0));
    }
    }

    if(mean.size()!=now.f.size())
    mean = now.f;

    // the states of the last quarter of a period
    if(H.empty() || H.back().t<t-1.0e-12)
    {
        const double r = H.empty() ? 0.0 : MIN(0.5*(t-H.back().t)/T,1.0);
        for(size_t m=0; m<mean.size(); ++m)
        mean[m] += r*(now.f[m]-mean[m]);

        H.push_back(now);
    }
    while(H.size()>2 && H[1].t<=t-0.25*T)
    H.pop_front();

    // the state of the history at the time tt <= t: b of H[r], 1-b of H[r-1]
    auto at = [&](double tt, size_t &r, double &b)
    {
        r = H.size()-1;
        while(r>1 && H[r-1].t>tt)
        --r;
        b = MIN(MAX((tt-H[r-1].t)/(H[r].t-H[r-1].t),0.0),1.0);
    };

    const bool on = lat_on && lat_cy!=0.0 && H.size()>1 && H.front().t<=t-0.25*T+1.0e-9;
    size_t r1=0, r2[4]={0,0,0,0};
    double b1=0.0, b2[4]={0.0,0.0,0.0,0.0}, ca[4], sa[4];

    size_t q=0;
    for(int list=0; list<2; ++list)
    {
    const int cnt = list==0 ? p->gcin_count : p->gcout_count;
    int **gc = list==0 ? p->gcin : p->gcout;

    for(n=0;n<cnt;++n)
    if(gc[n][3]==sc)
    {
        i=gc[n][0]; j=gc[n][1]; k=gc[n][2];
        const int jj=j;
        const size_t c0 = 7*q;
        const double dt = on ? -double(dj)*p->DYN[JP]/lat_cy : 0.0;     // one cell: > 0 ahead

        if(on && q==0)
        {
            at(t-0.25*T,r1,b1);
            for(int s=1; s<=3; ++s)
            {
            if(dt<0.0)
            at(t+double(s)*dt,r2[s],b2[s]);
            ca[s] = cos(2.0*PI*double(s)*dt/T);
            sa[s] = sin(2.0*PI*double(s)*dt/T);
            }
        }
        ++q;

        // no swash
        const bool wv = on && WL(i,j)>0.05*MAX(p->wH,p->wHs);

        for(int s=1; s<=3; ++s)
        {
            double v[7];
            for(int m=0; m<7; ++m)
            {
                const size_t c = c0+m;
                v[m] = now.f[c];

                if(wv && dt<0.0)
                v[m] = b2[s]*H[r2[s]].f[c] + (1.0-b2[s])*H[r2[s]-1].f[c];

                if(wv && dt>0.0)
                v[m] = mean[c] + ca[s]*(now.f[c]-mean[c]) - sa[s]*(b1*H[r1].f[c] + (1.0-b1)*H[r1-1].f[c] - mean[c]);
            }

            // the irregular waves of the zone, component by component; the above is what the state has beside them
            if(const double *e = nhflow_lateral_ghost(p,s))
            {
                for(int m=0; m<6; ++m)
                v[m] += e[1+6*size_t(k)+m];
                v[6] += e[0];
            }

            v[6] = MAX(v[6],p->A544);

            // not faster than the long wave speed along the coast: in the swash a fast inflow would feed itself
            const double cv = sqrt(fabs(p->W22)*v[6]);
            if(fabs(v[1])>cv)
            {
            v[4] *= cv/fabs(v[1]);
            v[1] *= cv/fabs(v[1]);
            }

            j = jj + s*dj;
            for(int m=0; m<6; ++m)
            F[m][IJK] = v[m];
            j = jj;

            if(s==1)
            edge_h[size_t(side-1)*size_t(p->imax*p->jmax) + IJ] = v[6];
        }
    }
    }
}
