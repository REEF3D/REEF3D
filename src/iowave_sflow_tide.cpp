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
#include"met_provider.h"
#include"sflow_device_waves.h"
#include"wave_lib.h"
#include"lexer.h"
#include"fdm2D.h"
#include"sflow_subgrid.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include<iomanip>

/*--------------------------------------------------------------------
Tidal / current backgrounds and open edges in SFLOW (as NHFLOW,
iowave_nhflow_tide.cpp), for the depth-averaged cell-centred HLL scheme:

- relaxation zones with a background (B 523) target background + waves,
  beach zones relax to the background (iowave_sflow_relax.cpp)
- Riemann (B 520 method 3), Flather (4), clamped level (5) and clamped
  discharge (6, B 525) edges set U, V, W and eta in the three ghost cells of
  the in- / outflow lists; sflow_momentum_func::vel_bc leaves open sides alone
  and ghostcell (gcsl_epol4) leaves their eta to iowave
- waves of the edge's sources (B 524) at a Riemann edge: eta and the velocities
  averaged over B 160 + 1 levels, as the SFLOW precalc
- waves on the background (B 530) and the edge mass balance (B 529)

The ghost water level of a Riemann / clamped level edge comes from the step's
characteristics (edge_h) and is set again after every water level update
(waterlevel2D -> sflow_open_edges_eta).
--------------------------------------------------------------------*/

// side code of the ghostcell lists (1: x-, 2: y+, 3: y-, 4: x+) and ghost offset of an edge (1: x-, 2: x+, 3: y-, 4: y+)
static void sflow_edge_geometry(int e, int &sc, int &di, int &dj, double &nx, double &ny)
{
    sc = e==1 ? 1 : e==2 ? 4 : e==3 ? 3 : 2;
    di = e==1 ? -1 : e==2 ? 1 : 0;
    dj = e==3 ? -1 : e==4 ? 1 : 0;
    nx = -double(di);    // inward normal
    ny = -double(dj);
}

static int sflow_edge_open(const lexer *p, int e)
{
    return e==1 ? p->open_xm : e==2 ? p->open_xp : e==3 ? p->open_ym : p->open_yp;
}

void iowave::sflow_bg_update(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(!bg_on)
    return;

    if(!bg_built)
    bg_build(p);

    bgs.update(p,p->simtime);

    // still water depth per column
    col_h0.assign(size_t(p->imax)*size_t(p->jmax),0.0);

    SLICELOOP4
    col_h0[IJ] = b->depth(i,j);

    // waves on the background (B 530): k on h_eff, Doppler
    if(p->B530>0)
    nhflow_wave_background(p,pgc);

    // edge mass balance (B 529)
    if(p->B529>0)
    sflow_mass_balance(p,b,pgc);
}

void iowave::sflow_open_edges(lexer *p, fdm2D *b, ghostcell *pgc, slice &U, slice &V)
{
    if(p->open_xm==0 && p->open_xp==0 && p->open_ym==0 && p->open_yp==0)
    return;

    // the ghost depth of each edge apart (side 1..4): the cell in the corner of two open edges has two
    if(edge_h.size()!=4*size_t(p->imax)*size_t(p->jmax))
    edge_h.assign(4*size_t(p->imax)*size_t(p->jmax),0.0);

    const double g = fabs(p->W22);

    for(int side : {1,2,3,4})
    {
        const bc_zone *z = zones.open_edge(side);
        if(z==nullptr || sflow_edge_open(p,side)==0)
        continue;

        int sc, di, dj;
        double nx, ny;
        sflow_edge_geometry(side,sc,di,dj,nx,ny);
        const bool xedge = side<=2;

        const int bi = z->bg>0 ? bgs.index(z->bg) : -1;

        // clamped discharge edge with B 525: normal velocity Q / (sum of h ds along the edge), ramped
        double uq = 0.0;

        if(z->method==bc_method::clamp_q && z->has_Q)
        {
            double area = 0.0;

            for(int list=0; list<2; ++list)
            {
            const int cs = list==0 ? p->gcslin_count : p->gcslout_count;
            int **gs = list==0 ? p->gcslin : p->gcslout;

            for(n=0;n<cs;++n)
            if(gs[n][3]==sc)
            {
                i=gs[n][0];
                j=gs[n][1];

                if(p->wet[IJ]==1)
                area += b->WL(i,j)*(xedge ? p->DYN[JP] : p->DXN[IP]);
            }
            }

            area = pgc->globalsum(area);

            const double pi = 3.14159265358979323846;
            const double r = (z->Q_tramp>0.0 && p->simtime<z->Q_tramp) ? 0.5*(1.0-cos(pi*fmax(p->simtime,0.0)/z->Q_tramp)) : 1.0;

            uq = area>1.0e-12 ? r*z->Q/area : 0.0;
        }

        // waves of the edge's sources (B 524, Riemann only)
        const bool waves = z->method==bc_method::riemann && !z->sources.empty();

        if(waves)
        select_sources(&z->sources);

        for(int list=0; list<2; ++list)
        {
        const int cs = list==0 ? p->gcslin_count : p->gcslout_count;
        int **gs = list==0 ? p->gcslin : p->gcslout;

        for(n=0;n<cs;++n)
        {
        i=gs[n][0];
        j=gs[n][1];

        if(gs[n][3]!=sc)
        continue;

            double h0 = b->depth(i,j);
            double hi = b->eta(i,j) + b->depth(i,j);
            bool dry = false;

            // subgrid bathymetry (A 237 1): the depth of the wet part of the boundary face, the mean bed of the cell can lie
            // above the water. Dry face: the level of the background alone, it floods the face once it reaches its ground
            if(b->sg!=nullptr)
            {
            hi = p->wet[IJ]==1 ? b->sg->edge_depth(di,dj,b->eta(i,j)) : 0.0;
            dry = hi<=p->A244;
            hi = fmax(hi,p->A244);
            h0 = hi - b->eta(i,j);
            }

            else
            if(p->wet[IJ]==0 || hi<=1.0e-6 || h0<=1.0e-6)
            continue;

            // background at the boundary face
            const double xf = side==1 ? p->XN[IP] : side==2 ? p->XN[IP1] : p->XP[IP];
            const double yf = side==3 ? p->YN[JP] : side==4 ? p->YN[JP1] : p->YP[JP];
            double eb = bi>=0 ? bgs.eta(bi,xf,yf) : 0.0;
            if(met_provider::ib_on(p))
            eb += eta_ib(p,pgc,xf,yf);
            double ub=0.0, vb=0.0;
            if(bi>=0)
            bgs.vel(bi,h0,xf,yf,ub,vb);

            const double nn = xedge ? nx : ny;
            const double ui = xedge ? U(i,j) : V(i,j);

            // waves (ramped): eta and velocities averaged over B 160 + 1 levels
            double ewc=0.0, uwc=0.0, vwc=0.0, wwc=0.0;

            if(waves)
            {
                xg = xgen(p);
                yg = ygen(p);
                const double rw = (side==2 && z->id==-99) ? ramp_beach(p,xg) : ramp(p);
                const double ew = wave_eta(p,pgc,xg,yg);
                const double dz = (eb + ew + p->wd - b->bed(i,j))/double(p->B160);

                double su=0.0, sv=0.0, sw=0.0;
                double zl = b->bed(i,j) - p->wd;
                for(int qn=0; qn<=p->B160; ++qn)
                {
                su += wave_u(p,pgc,xg,yg,zl);
                if(p->j_dir==1)
                sv += wave_v(p,pgc,xg,yg,zl);
                sw += wave_w(p,pgc,xg,yg,zl);
                zl += dz;
                }

                ewc = rw*ew;
                uwc = rw*su/double(p->B160+1);
                vwc = rw*sv/double(p->B160+1);
                wwc = rw*sw/double(p->B160+1);
            }

            const double unb = xedge ? nn*(ub + uwc) : nn*(vb + vwc);   // target, normal
            const double uni = nn*ui;                                  // interior, normal
            double ung, hg;

            if(z->method==bc_method::riemann)
            {
                const double hb = fmax(h0+eb+ewc,1.0e-6);
                const double Rin  = unb + 2.0*sqrt(g*hb);
                const double Rout = uni - 2.0*sqrt(g*hi);

                hg  = pow(Rin-Rout,2.0)/(16.0*g);
                ung = 0.5*(Rin+Rout);
            }
            else
            if(z->method==bc_method::flather)
            {
                hg = hi;
                ung = (xedge ? nn*ub : nn*vb) - sqrt(g/hi)*((hi-h0) - eb);
            }
            else
            if(z->method==bc_method::clamp_level)
            {
                // inflow: the prescribed level is the total head of the water outside, the level at the edge is lower
                // by the velocity head of an inflow faster than the background current (Bernoulli). With the full level and
                // the velocity of the interior, the inflow gained energy with its own speed: jets at the edge that grew
                // over hours until the run failed
                const double ubi = fmax(unb,0.0);
                const double vh = uni>ubi ? fmin((uni*uni - ubi*ubi)/(2.0*g), 0.5*fmax(h0+eb,0.0)) : 0.0;

                hg = fmax(h0+eb-vh,1.0e-6);
                ung = uni;
            }
            else
            {
                hg = hi;
                ung = z->has_Q ? uq : (xedge ? nn*ub : nn*vb);
            }

            if(dry)
            {
            hg = hi;
            ung = 0.0;
            }

            edge_h[size_t(side-1)*size_t(p->imax*p->jmax) + IJ] = hg;

            // inflow: tangential velocity of the background (+ waves), outflow: of the interior
            const bool in = ung>0.0;

            double ug, vg;

            if(xedge)
            {
            ug = nn*ung;
            vg = in ? vb + vwc : V(i,j);
            }
            else
            {
            vg = nn*ung;
            ug = in ? ub + uwc : U(i,j);
            }

            const double wg = in ? wwc : b->W(i,j);
            double eg = (z->method==bc_method::riemann || z->method==bc_method::clamp_level) ? hg - h0 : b->eta(i,j);

            if(b->sg!=nullptr)
            {
            if(dry)
            eg = eb;

            // a level of its own: Riemann and clamped level edges, a dry face (sflow_momentum_SI::bc_setup)
            b->sg->set_edge(p,di,dj,(dry || z->method==bc_method::riemann || z->method==bc_method::clamp_level) ? eg : -1.0e20);
            }

            for(int q=1; q<=3; ++q)
            {
                const int ii = i + q*di;
                const int jj = j + q*dj;

                U(ii,jj) = ug;
                V(ii,jj) = vg;
                b->W(ii,jj) = wg;
                b->UA(ii,jj) = ug;
                b->VA(ii,jj) = vg;
                b->eta(ii,jj) = eg;
            }
        }
        }

        if(waves)
        select_sources(nullptr);
    }
}

void iowave::sflow_open_edges_eta(lexer *p, fdm2D *b, slice &eta)
{
    if(p->open_xm==0 && p->open_xp==0 && p->open_ym==0 && p->open_yp==0)
    return;

    for(int side : {1,2,3,4})
    {
        const bc_zone *z = zones.open_edge(side);
        if(z==nullptr || sflow_edge_open(p,side)==0)
        continue;

        int sc, di, dj;
        double nx, ny;
        sflow_edge_geometry(side,sc,di,dj,nx,ny);

        for(int list=0; list<2; ++list)
        {
        const int cs = list==0 ? p->gcslin_count : p->gcslout_count;
        int **gs = list==0 ? p->gcslin : p->gcslout;

        for(n=0;n<cs;++n)
        {
        i=gs[n][0];
        j=gs[n][1];

        if(gs[n][3]!=sc)
        continue;

            // Riemann, clamped level: h_g of this step; Flather, clamped discharge: zero gradient
            const bool own_h = z->method==bc_method::riemann || z->method==bc_method::clamp_level;
            const size_t e = size_t(side-1)*size_t(p->imax*p->jmax) + IJ;
            double eg = (own_h && e<edge_h.size() && edge_h[e]>0.0) ? edge_h[e] - b->depth(i,j) : eta(i,j);

            if(b->sg!=nullptr)
            eg = b->sg->edge(p,di,dj)>-1.0e19 ? b->sg->edge(p,di,dj) : eta(i,j);

            for(int q=1; q<=3; ++q)
            eta(i+q*di,j+q*dj) = eg;
        }
        }
    }
}

// SFLOW on a device (N 60, sflow_device.h): the open edges of this file are in - the ghost cells are set here once
// per step from the cells at the edges (sflow_f::device_edges), the device holds them over the stages.
std::string iowave::device_unsupported(lexer *p)
{
    //  the relaxation wave generation (B 98 2): the targets of the wave theory come from the host every step
    if(p->B98!=0 && p->B98!=2)
    return "wave generation B 98 "+std::to_string(p->B98)+" (B 98 2 only)";
    if(p->B98==2)
    {
        if(bg_on)
        return "the relaxation wave generation (B 98 2) on a background (B 523)";
        if(met_provider::ib_on(p))
        return "the relaxation wave generation (B 98 2) with the inverse barometer (W 210 1)";
        if(h_switch!=1 && (u_switch==1 || v_switch==1 || w_switch==1))
        return "the relaxation wave generation (B 98 2) of the velocities without the level";
        if(p->A220==4)
        return "the relaxation wave generation (B 98 2) with the Boussinesq terms (A 220 4)";

        if(!rz4_built)
        relaxzone4_build(p);

        for(size_t rzq=0; rzq<rz4_i.size(); ++rzq)
        if(rz4_dg[rzq]<1.0e20 && rz4_db[rzq]<1.0e20)
        return "the relaxation wave generation (B 98 2) with a cell in both the generation and the beach zone";
    }
    if(p->B99!=0 && p->B99!=1 && p->B99!=2)
    return "numerical beaches other than B 99 1 and 2";
    if(beach_relax==1 && (bg_on || beach_lp))
    return "the numerical beach (B 99, B 107) with a background (B 523) or the low-pass beach";
    if(zones.user_relax() || zones.user_beach())
    return "relaxation and beach zones (B 520 methods 1 and 2)";
    if(zones.has_sources())
    return "waves at the open edges (B 524)";
    if(p->B529>0)
    return "the edge mass balance (B 529)";
    if(p->B530>0)
    return "waves on the background (B 530)";
    if(p->B95!=0.0)
    return "relaxation targets at the stage time (B 95)";
    return "";
}

// SFLOW on a device (N 60): the relaxation wave generation (B 98 2), the cells of the generation zone in the order of the
// relaxation functions (iowave::eta_relax, um_relax: the count of uval, vval, wval), their weights relax4_wg and the
// switches (1 level, 2 u, 4 v, 8 w); false without generation
bool iowave::device_gen(lexer *p, std::vector<int> &ci, std::vector<int> &cj, std::vector<double> &w, int &sw)
{
    ci.clear();
    cj.clear();
    w.clear();
    sw = 0;

    if(p->B98!=2)
    return false;

    if(!rz4_built)
    relaxzone4_build(p);

    for(size_t rzq=0; rzq<rz4_i.size(); ++rzq)
    if(rz4_dg[rzq]<1.0e20)
    {
        i = rz4_i[rzq];
        j = rz4_j[rzq];
        ci.push_back(i);
        cj.push_back(j);
        w.push_back(relax4_wg(i,j));
    }

    sw = ((relax_gen && h_switch==1) ? 1 : 0) | (u_switch==1 ? 2 : 0) | ((v_switch==1 && p->j_dir==1) ? 4 : 0) | (w_switch==1 ? 8 : 0);

    return !ci.empty() && sw!=0;
}

// ... the targets of the step (wavegen_2D_precalc has run): the level and the depth-averaged velocities of the wave
// theory of each cell (4 numbers each), and the ramp
double iowave::device_gen_targets(lexer *p, std::vector<double> &t)
{
    if(!rz4_built)
    relaxzone4_build(p);

    t.clear();
    int k = 0;

    for(size_t rzq=0; rzq<rz4_i.size(); ++rzq)
    if(rz4_dg[rzq]<1.0e20)
    {
        i = rz4_i[rzq];
        j = rz4_j[rzq];
        t.push_back(h_switch==1 ? eta(i,j) : 0.0);
        t.push_back(u_switch==1 ? uval[k] : 0.0);
        t.push_back((v_switch==1 && p->j_dir==1) ? vval[k] : 0.0);
        t.push_back(w_switch==1 ? wval[k] : 0.0);
        ++k;
    }

    return ramp(p);
}

// ... the wave theory for the device to evaluate the targets itself (sflow_device_waves.h): a first-order irregular wave
// (B 92 31, 41, 51) alone, without a background (B 523, B 530), zone sources (B 524) and additional sources (B 500), its
// depth not below that of the velocities (wave_interface: z >= -wD)
bool iowave::device_gen_waves(lexer *p, sflow_device_waves &w)
{
    wave_irr ir;
    double wdepth = 0.0;

    if(p->B98!=2 || h_switch!=1 || p->A220==4 || p->B89!=0 || p->B530>0 || bg_on || zones.has_sources() || !wave_irregular_c(ir,wdepth))
    return false;

    if(ir.M<1 || p->B160<1 || wdepth<p->wd)
    return false;

    if(!rz4_built)
    relaxzone4_build(p);

    size_t n = 0;
    for(size_t rzq=0; rzq<rz4_i.size(); ++rzq)
    if(rz4_dg[rzq]<1.0e20)
    ++n;

    // the phases of the zone up to 1.5 GB
    if(n==0 || 8.0*double(n)*double(ir.M)>1.5e9)
    return false;

    w.M = ir.M;
    w.levels = p->B160;
    w.wd = p->wd;
    w.ts = p->wts;
    w.te = p->wte;

    w.comp.clear();
    w.we.clear();
    w.ph.clear();
    w.ph.reserve(2*n*size_t(ir.M));

    const double nl = double(p->B160+1);

    for(int m=0; m<ir.M; ++m)
    {
    const double c[7] = {ir.k[m], exp(-2.0*ir.k[m]*ir.d + ir.k[m]*p->wd), 1.0/(1.0 - exp(-2.0*ir.k[m]*ir.d)), ir.A[m],
                         ir.mu*ir.w[m]*ir.A[m]*ir.cb[m]/nl, ir.mv*ir.w[m]*ir.A[m]*ir.sb[m]/nl, ir.w[m]*ir.A[m]/nl};
    w.comp.insert(w.comp.end(),c,c+7);
    w.we.push_back(ir.w[m]);
    w.we.push_back(ir.e[m]);
    }

    for(size_t rzq=0; rzq<rz4_i.size(); ++rzq)
    if(rz4_dg[rzq]<1.0e20)
    {
        i = rz4_i[rzq];
        j = rz4_j[rzq];
        const double x = xgen(p), y = ygen(p);

        for(int m=0; m<ir.M; ++m)
        {
        const double a = ir.k[m]*(ir.cb[m]*x + ir.sb[m]*y);
        w.ph.push_back(float(cos(a)));
        w.ph.push_back(float(sin(a)));
        }
    }

    return true;
}

double iowave::device_gen_ramp(lexer *p)
{
    return ramp(p);
}

// the numerical beach of SFLOW applies (B 99 1/2, the zones of B 107): towards still water, weights of the cells
bool iowave::device_beach(lexer *p)
{
    return beach_relax==1 && p->A10==2;
}

// the background at p->simtime (sflow_bg_update without the still water depth of all columns, which only the
// waves on the background read)
void iowave::device_background(lexer *p)
{
    p->wavetime = p->simtime;

    if(!bg_on)
    return;

    if(!bg_built)
    bg_build(p);

    bgs.update(p,p->simtime);
}

bool iowave::device_edge_level(lexer *p, int side, int ci, int cj, double &hg)
{
    const bc_zone *z = zones.open_edge(side);

    if(z==nullptr || sflow_edge_open(p,side)==0)
    return false;

    if(z->method!=bc_method::riemann && z->method!=bc_method::clamp_level)
    return false;

    const size_t e = size_t(side-1)*size_t(p->imax*p->jmax) + size_t((ci-p->imin)*p->jmax + (cj-p->jmin));

    if(e>=edge_h.size() || edge_h[e]<=0.0)
    return false;

    hg = edge_h[e];
    return true;
}

void iowave::sflow_mass_balance(lexer *p, fdm2D *b, ghostcell *pgc)
{
    const double t = p->simtime;

    if(t==mb_t)
    return;

    // flux into the domain through each open edge [m3/s] in the last step: the continuity fluxes
    // of its RK stages with the stage weights (sflow_mass_flux_stage)
    double q[5]={0.0,0.0,0.0,0.0,0.0};
    
    for(int side : {1,2,3,4})
    {
    q[side] = mb_qs[side];
    mb_qs[side] = 0.0;
    }
    
    double V = 0.0;
    SLICELOOP4
    V += b->WL(i,j)*p->DXN[IP]*p->DYN[JP];
    V = pgc->globalsum(V);

    if(mb_t<0.0)
    {
        if(p->mpirank==0)
        {
            if(reefckpt_open(mb_out,"./REEF3D_SFLOW_Log/REEF3D-SFLOW-iowave-mass-balance.dat",p->I45))
            {
            mb_out<<"# iowave edge mass balance (B 529 "<<p->B529<<"): flux into the domain [m3/s], mean over the interval"<<std::endl;
            mb_out<<"# residual = dV/dt - sum of the edges: relaxation / beach zones and time discretisation"<<std::endl;
            mb_out<<"# t  V  dV/dt";
            for(int side : {1,2,3,4})
            if(zones.open_edge(side)!=nullptr && sflow_edge_open(p,side)==1)
            mb_out<<"  Q_edge"<<side<<"(zone "<<zones.open_edge(side)->id<<")";
            mb_out<<"  sum  residual"<<std::endl;
            }
        }

        mb_t = mb_t0 = t;
        mb_V0 = V;
        mb_n = 0;
        return;
    }

    const double dt = t - mb_t;
    for(int side : {1,2,3,4})
    mb_int[side] += q[side]*dt;

    mb_t = t;
    ++mb_n;

    if(mb_n<p->B529)
    return;

    const double T = t - mb_t0;

    if(p->mpirank==0 && T>0.0)
    {
        double sum = 0.0;
        mb_out<<std::setprecision(10)<<t<<"  "<<V<<"  "<<(V-mb_V0)/T;
        for(int side : {1,2,3,4})
        if(zones.open_edge(side)!=nullptr && sflow_edge_open(p,side)==1)
        {
            mb_out<<"  "<<mb_int[side]/T;
            sum += mb_int[side]/T;
        }
        mb_out<<"  "<<sum<<"  "<<(V-mb_V0)/T - sum<<std::endl;
    }

    for(int side : {1,2,3,4})
    mb_int[side] = 0.0;

    mb_t0 = t;
    mb_V0 = V;
    mb_n = 0;
}

// boundary fluxes of one RK stage (called after the stage's water level update), weighted so
// that their sum over the step is the flux of the step: RK3 1/6, 1/6, 2/3; RK2 1/2, 1/2
void iowave::sflow_mass_flux_stage(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(p->count!=mb_scount)
    {
    mb_scount = p->count;
    mb_stage = 0;
    }
    else
    ++mb_stage;
    
    const double w3[3] = {1.0/6.0, 1.0/6.0, 2.0/3.0};
    const double w2[2] = {0.5, 0.5};
    const double w = p->A210==2 ? (mb_stage<2 ? w2[mb_stage] : 0.0) : (mb_stage<3 ? w3[mb_stage] : 0.0);
    
    for(int side : {1,2,3,4})
    {
        const bc_zone *z = zones.open_edge(side);
        if(z==nullptr || sflow_edge_open(p,side)==0)
        continue;
        
        int sc, di, dj;
        double nx, ny;
        sflow_edge_geometry(side,sc,di,dj,nx,ny);
        
        double q = 0.0;
        
        for(int list=0; list<2; ++list)
        {
        const int cs = list==0 ? p->gcslin_count : p->gcslout_count;
        int **gs = list==0 ? p->gcslin : p->gcslout;
        
        for(int m=0; m<cs; ++m)
        if(gs[m][3]==sc)
        {
            i = gs[m][0];
            j = gs[m][1];
            
            double f = 0.0;
            if(side==1) f =  b->FEx(i-1,j);
            if(side==2) f = -b->FEx(i,j);
            if(side==3) f =  b->FEy(i,j-1);
            if(side==4) f = -b->FEy(i,j);
            
            q += f*(side<=2 ? p->DYN[JP] : p->DXN[IP]);
        }
        }
        
        mb_qs[side] += w*pgc->globalsum(q);
    }
}
