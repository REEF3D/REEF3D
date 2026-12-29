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

#include"CPM.h"
#include<algorithm>
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"sediment_fdm.h"
#include"turbulence.h"
#include"bedshear.h"
#include<vector>

/*--------------------------------------------------------------------
sub-grid bedload layer (Q 58 1, S 10 1)

The bedload layer is a few grains thick, far below the grid scale. The parcels of the
layer are not moved by the resolved drag and the grid-limited step, but by a sub-grid
closure for each bed column, while they still carry the sediment mass (bed evolution,
grading, slopes and exchange with the suspension follow from the parcels):

  Shields vector of a grain d in a bed column, with the bed slope (gravity along the bed):
      theta = tau_b/((rho_s-rho_f) g d) - theta_c,d/mu_s grad(z_b)
      tau_b       : bed shear stress, log law at the first fluid cell at least 0.5 h above the bed
                    (distance from the bed level set, ks = S 21 d50); Q 68 1: at least 0.3 rho k, with k
                    at 3.5 d50 above the wall of the fluid at the bed (at least one cell above it), as the Eulerian S 16 10
      theta_c,d   : Q 60 (d/d50)^(-0.8)  (hiding of the small grains, equal mobility tendency)
                    graded sediment (S 51): Q 60 times the hiding and exposure factor of Wu, Wang & Jia
                    (2000) with the composition of the surface of the column (S 54, S 55)
      mu_s        : static friction Q 36
      the slope term is limited to tan(beta) = 0.9 mu_s: without flow the layer stays at rest,
      slopes beyond the angle of repose avalanche through the packed-bed stress
      grad(z_b)   : central difference over the two neighbour columns. It does not see a bed level that
                    alternates from column to column, and the pickup and deposition of whole parcels
                    make one: 1.2 mm rms on 5 mm cells after 40 min near the threshold (validation 55).
                    Q 90 1: the difference to the column the bed shear stress points to. A grain on a
                    high column descends to the next one and is picked up sooner, a grain in a low
                    column has to climb and is picked up later

  grain velocity (Lajeunesse, Malverti & Charru 2010: the mean velocity of the moving grains grows linearly with
  sqrt(theta) - sqrt(theta_c) and vanishes at the threshold):
      u_b = Q 59 sqrt(R g d) (sqrt|theta| - sqrt(theta_c,d)),  along theta

  moving volume per bed area at equilibrium (Bagnold 1956: the moving grains carry the excess
  shear stress with the dynamic friction mu_d = mu_s):
      V_m* = (|theta| - theta_c,d) d/mu_s

  pickup and deposition (Einstein 1950): a grain is picked up from the exposed top layer, travels
  a hop of length L (exponential distribution, mean Q 62 d) with u_b and is deposited on the
  bed; a grain in a column below the threshold is deposited at once. Pickup rate per bed area
      E = V_m* u_b/L     ->  equilibrium V_m = V_m*,  q = V_m* u_b,
  out of equilibrium the transport adapts over the hop length L. With Q 59 = 8.3, mu_s = 0.63
  the equilibrium rate follows Meyer-Peter & Mueller (theta_c 0.047) within -13 to +20 % for
  0.15 < theta < 0.5 and falls below it towards the threshold (-30 % at 2.1 theta_c, -48 % at
  1.5 theta_c). The earlier grain velocity of Fernandez Luque & van Beek (1976),
  Q 59 (sqrt|theta| - 0.7 sqrt(theta_c)) with Q 59 = 6.5, followed Meyer-Peter & Mueller within 8 %
  for 0.06 < theta < 0.5 but did not vanish at the threshold: at 1.1 theta_c the layer carried 12
  times the van Rijn rate (0.85 mm sand), and with the probabilistic pickup the TUM submerged weir
  scoured 1.6 times too deep at 3 h.

  The exposed grains of a column (exposure_update) share the pickup of the column by their
  share of the bed area, expo V_parcel/(theta_0 d). A parcel holds many grains, a column holds
  a fraction of a parcel at the equilibrium: the pickup is accumulated per column and a parcel
  is picked up when the accumulated volume reaches the parcel volume.

  Q 58 2, pickup into the suspension: where u* > w_s (Bagnold's criterion), parcels of the
  bedload layer are released into the resolved flow 0.5 h above the bed with the van Rijn (1984)
  reference concentration,
      E_s = w_s c_a,   c_a = 0.015 d50 T^1.5/(a D*^0.3),  a = 0.5 h,  T = theta/theta_c - 1
  the resolved suspension (drag, settling, turbulent dispersion Q 52) brings them back to the bed.

The flow moves the bed through the layer only:
  - the exposed grains are fully sheltered (fluid at rest at the grain level, Q 57 off), grains
    resting within one cell above the bed level see no resolved flow and no turbulent dispersion;
    moving grains near the bed (settling, avalanches) see the resolved flow reduced as delta/h
  - the jumps of the layer parcels (pickup, hops, deposition) bypass the grid-limited step and
    are placed into the first cell with free volume (capacity as in the grid-limited step)
  - bed surfaces (CPM_bedchange.cpp): the layer uses a single valued bed level per column from the
    resting parcels of the top cells (no staircase of the iso-surface); the fluid sees this level
    relaxed in time (Q 63, 10 s), so that single parcels moving in and out of the top cells do not
    switch fluid cells on and off; the parcels keep the iso-surface of the solid fraction for
    exposure, the near-bed closure, the pressure and their own forcing inside the bed
--------------------------------------------------------------------*/

// bed column of a position: periodic sides wrap, beyond the local domain the edge column
void CPM::bedload_column(lexer *p, double x, double y, int &ic, int &jc, int q)
{
    if(perx==1)
    {
        double Lx = p->global_xmax - p->global_xmin;
        if(x>=p->global_xmax) x-=Lx;
        if(x<p->global_xmin) x+=Lx;
    }

    if(pery==1)
    {
        double Ly = p->global_ymax - p->global_ymin;
        if(y>=p->global_ymax) y-=Ly;
        if(y<p->global_ymin) y+=Ly;
    }

    ic = MAX(0, MIN(p->knox-1, pci(p,q,x)));
    jc = p->j_dir==1 ? MAX(0, MIN(p->knoy-1, pcj(p,q,y))) : 0;
}

// true if a position lies in another subdomain: beyond a side with a neighbour subdomain (also a periodic end
// between two subdomains). ic, jc: the column whose bed level holds there, counted from this subdomain: beyond a
// side between two subdomains inside the domain one of the three columns of the slices beyond it (-3 ... -1,
// knox ... knox+2: blZb is exchanged there); else, and beyond two sides at once (a corner), as bedload_column
bool CPM::bedload_away(lexer *p, double x, double y, int &ic, int &jc, int q)
{
    if(perx==1)
    {
        double Lx = p->global_xmax - p->global_xmin;
        if(x>=p->global_xmax) x-=Lx;
        if(x<p->global_xmin) x+=Lx;
    }

    if(pery==1)
    {
        double Ly = p->global_ymax - p->global_ymin;
        if(y>=p->global_ymax) y-=Ly;
        if(y<p->global_ymin) y+=Ly;
    }
    
    // one direction: the cell c of the coordinate xs (below 0 or from kn on: beyond the subdomain), the nodes XN,
    // the kn cells of the subdomain from cell o of the gkn cells of the domain, the neighbours nbm and nbp, per = 1:
    // periodic within this subdomain. away: in another subdomain; col: the column beyond the side, if exchanged
    auto column = [&](int c, double xs, const double *XN, int kn, int o, int gkn, int nbm, int nbp, int per, bool &away, int &col)
    {
        away = false;
        col = MAX(0, MIN(kn-1, c));
        
        if((c>=0 && c<kn) || per==1)
        return;
        
        if(c<0 && nbm>=0)
        {
            away = true;
            
            if(o>0)
            {
                col = -1;
                
                while(col>-3 && xs<XN[col+marge])
                --col;
            }
        }
        
        if(c>=kn && nbp>=0)
        {
            away = true;
            
            if(o+kn<gkn)
            {
                col = kn;
                
                while(col<kn+2 && xs>=XN[col+1+marge])
                ++col;
            }
        }
    };
    
    bool ax=false, ay=false;
    
    column(pci(p,q,x),x,p->XN,p->knox,p->origin_i,p->gknox,p->nb1,p->nb4,perx,ax,ic);
    jc = 0;
    
    if(p->j_dir==1)
    column(pcj(p,q,y),y,p->YN,p->knoy,p->origin_j,p->gknoy,p->nb3,p->nb2,pery,ay,jc);
    
    // beyond two sides: the slices are not exchanged across the corners
    if(ax && ay)
    {
        ic = MAX(0, MIN(p->knox-1, ic));
        jc = MAX(0, MIN(p->knoy-1, jc));
    }
    
    return ax || ay;
}

// bed shear stress vector and bed slope per column
//   log law of the wall at the centre of the first fluid cell at least 0.5 h above the bed, with the distance
//   from the wall of the fluid's wall law (Q 79 1) or from the topo level set (Q 79 0); the linear
//   interpolation towards the solid cells below must not be used
void CPM::bedload_columns(lexer *p, fdm *a, ghostcell *pgc, sediment_fdm *s)
{
    // the bed shear stress of the column, shared with the Eulerian bed shear stress S 16 10 (bedshear::column_tau):
    // log law at the first cell centre at least half a cell above the bed level set, or Q 66 cells above the bed,
    // the distance measured from the face under the first fluid cell (Q 79 1: the wall of the fluid's k-omega wall
    // law; Q 79 0: from the bed level set); Q 68 1: max(log law, 0.3 rho k) with k at 3.5 d50 above the wall of the
    // fluid at the bed (at least one cell above it)
    for(i=0;i<p->knox;++i)
    for(j=0;j<p->knoy;++j)
    {
        double tx=0.0, ty=0.0, hc=0.0;
        bool rest=false;
        
        // roughness: S 21 d50; graded sediment: the grain size S 56 of the surface of the column
        const double ks = MAX(mx_nf>0 ? mixture_ks(p,i,j) : p->S21*p->S20, 1.0e-6);
        
        if(mx_nf>0 && p->S56>0)
        ksbed(i,j) = ks;
        
        // CPM on the mesh refinement: where the fluid comes from a coarser grid, the velocity and k at least at its
        // first cell. k is taken at the reference height only where that first cell sets it (above Q 66): with a
        // higher Q 66 the stress is that of one grid, with k of the first fluid cell as without refinement (k at the
        // reference height 2 cells above the bed, with Q 68 1, scoured the pipeline 0.09 D deeper with G 27 than with
        // a static box, validation 32). Q 86 1 (the second cell of the coarser grid): k of the first fluid cell
        const double ha = amr_href.empty() ? 0.0 : amr_href[(size_t)i*p->knoy+j];
        const double href = MAX(p->Q66, ha);
        
        bedshear::column_tau(p,a,pturb_,i,j,s->bedzh(i,j),ks,href,(p->Q68==1||p->Q68==2)?p->Q68:0,p->W1,tx,ty,hc,rest,p->Q79==1?1:0,(ha>p->Q66 && p->Q86!=1)?1:0);
        
        blTx(i,j) = tx;
        blTy(i,j) = ty;
        blH(i,j) = hc;
    }

    // bed slope, central differences; periodic sides wrap, walls one-sided
    auto zb = [&](int ii, int jj, bool &ok) -> double
    {
        ok = true;

        if(ii<0 || ii>=p->knox)
        {
            if(perx==1)
            ii = ii<0 ? ii+p->knox : ii-p->knox;

            else if((ii<0 && p->nb1<0) || (ii>=p->knox && p->nb4<0))
            ok = false;
        }

        if(jj<0 || jj>=p->knoy)
        {
            if(pery==1)
            jj = jj<0 ? jj+p->knoy : jj-p->knoy;

            else if((jj<0 && p->nb3<0) || (jj>=p->knoy && p->nb2<0))
            ok = false;
        }

        return ok ? zbl(s,ii,jj) : 0.0;
    };

    const size_t njc = size_t(p->knoy+2);
    
    if(p->Q90==1)
    {
        const size_t nc = size_t(p->knox+2)*njc;
        blGxp.assign(nc,0.0);
        blGxm.assign(nc,0.0);
        blGyp.assign(nc,0.0);
        blGym.assign(nc,0.0);
    }

    for(i=0;i<p->knox;++i)
    for(j=0;j<p->knoy;++j)
    {
        bool okm,okp;
        double zc = zbl(s,i,j);
        double zm = zb(i-1,j,okm);
        double zp = zb(i+1,j,okp);

        // the top of a weir beside the column is a wall, no bed
        okm = okm && !body_above(p,a,i-1,j,zm,zc);
        okp = okp && !body_above(p,a,i+1,j,zp,zc);

        double dx = (okm ? p->DXP[IM1] : 0.0) + (okp ? p->DXP[IP] : 0.0);

        blGx(i,j) = dx>0.0 ? ((okp ? zp : zc) - (okm ? zm : zc))/dx : 0.0;
        
        if(p->Q90==1)
        {
            const size_t c = size_t(i+1)*njc + j+1;
            
            blGxp[c] = okp ? (zp-zc)/p->DXP[IP] : 0.0;
            blGxm[c] = okm ? (zc-zm)/p->DXP[IM1] : 0.0;
            
            if(p->j_dir==1)
            {
                bool okm2,okp2;
                double zm2 = zb(i,j-1,okm2);
                double zp2 = zb(i,j+1,okp2);
                
                okm2 = okm2 && !body_above(p,a,i,j-1,zm2,zc);
                okp2 = okp2 && !body_above(p,a,i,j+1,zp2,zc);

                blGyp[c] = okp2 ? (zp2-zc)/p->DYP[JP] : 0.0;
                blGym[c] = okm2 ? (zc-zm2)/p->DYP[JM1] : 0.0;
            }
        }

        blGy(i,j) = 0.0;

        if(p->j_dir==1)
        {
            zm = zb(i,j-1,okm);
            zp = zb(i,j+1,okp);
            okm = okm && !body_above(p,a,i,j-1,zm,zc);
            okp = okp && !body_above(p,a,i,j+1,zp,zc);
            double dy = (okm ? p->DYP[JM1] : 0.0) + (okp ? p->DYP[JP] : 0.0);

            blGy(i,j) = dy>0.0 ? ((okp ? zp : zc) - (okm ? zm : zc))/dy : 0.0;
        }
    }
}

// grain velocity (ub,vb) and excess Shields number te of a grain d in the column (ic,jc), true if mobile
bool CPM::bedload_grain(lexer *p, int ic, int jc, double d, double &ub, double &vb, double &te)
{
    const double gmag = sqrt(p->W20*p->W20 + p->W21*p->W21 + p->W22*p->W22);
    const double R = (p->S22 - p->W1)/p->W1;

    d = MAX(d,1.0e-9);

    double rg = (p->S22 - p->W1)*gmag*d;
    // graded sediment: hiding and exposure with the composition of the surface of the column (S 54)
    double tc = mx_nf>0 ? p->Q60*mixture_hiding(p,ic,jc,d) : p->Q60*pow(d/p->S20,-0.8);

    // bed slope, at most 0.9 mu_s: beyond the angle of repose the packed bed avalanches by itself,
    // the layer only adds the slope effect to the transport by the flow
    double gx = blGx(ic,jc), gy = p->j_dir==1 ? blGy(ic,jc) : 0.0;
    
    // Q 90: the slope to the column the bed shear stress points to
    if(p->Q90==1 && !blGxp.empty())
    {
        const size_t c = size_t(ic+1)*size_t(p->knoy+2) + jc+1;
        
        if(blTx(ic,jc)>0.0)
        gx = blGxp[c];
        
        else if(blTx(ic,jc)<0.0)
        gx = blGxm[c];
        
        if(p->j_dir==1 && blTy(ic,jc)>0.0)
        gy = blGyp[c];
        
        else if(p->j_dir==1 && blTy(ic,jc)<0.0)
        gy = blGym[c];
    }
    
    double gm = sqrt(gx*gx + gy*gy);
    
    if(gm>0.9*mu_s)
    {
        gx *= 0.9*mu_s/gm;
        gy *= 0.9*mu_s/gm;
    }
    
    double tx = blTx(ic,jc)/rg - tc/mu_s*gx;
    double ty = p->j_dir==1 ? blTy(ic,jc)/rg - tc/mu_s*gy : 0.0;
    double tm = sqrt(tx*tx + ty*ty);

    te = tm - tc;

    double sp = p->Q59*sqrt(R*gmag*d)*MAX(0.0, sqrt(tm) - sqrt(tc));

    ub = tm>1.0e-12 ? sp*tx/tm : 0.0;
    vb = tm>1.0e-12 ? sp*ty/tm : 0.0;

    // Q 68 1 and 2: the grains move with the instantaneous bed shear stress, tau' ~ N(tau, (0.4 tau)^2) on a flat bed
    // (Grass 1970), as the probabilistic bed load of S 16 10 and 11 (bedload_stochastic): the pickup rate takes the
    // mean of V_m* u_b = (theta'-theta_c) d/mu_s u_b(theta') over the distribution (quadrature over 33 points in -4..4
    // standard deviations, the slope term unchanged), the grains hop with the mean speed of the moving grains.
    // TUM submerged weir, k at 3.5 d50: with the sharp threshold 4.4 mm at 1 h against 7 mm measured; with this
    // pickup and the grain velocity that vanishes at the threshold 5.5, 7.8 and 11.7 mm at 0.5, 1 and 2.9 h against
    // 4, 7 and 10 mm measured (with the earlier grain velocity 6.5, 9.3 and 16.5 mm)
    if(p->Q68==1 || p->Q68==2)
    {
        // quadrature nodes and weights (initialised once, thread-safe)
        struct nodes
        {
            double x[33], w[33];

            nodes()
            {
                double wsum=0.0;

                for(int q=0;q<33;++q)
                {
                    x[q] = -4.0 + 8.0*double(q)/32.0;
                    w[q] = exp(-0.5*x[q]*x[q]);
                    wsum += w[q];
                }

                for(int q=0;q<33;++q)
                w[q] /= wsum;
            }
        };

        static const nodes nq;
        const double *xq = nq.x, *wq = nq.w;

        const double txf = blTx(ic,jc)/rg, tyf = p->j_dir==1 ? blTy(ic,jc)/rg : 0.0;
        const double sx = tx - txf, sy = ty - tyf;
        double sw=0.0, ssp=0.0, sq=0.0, qx=0.0, qy=0.0;

        for(int q=0;q<33;++q)
        {
            if(wq[q]<1.0e-6)
            continue;

            const double fac = MAX(0.0, 1.0 + 0.4*xq[q]);
            const double tqx = fac*txf + sx, tqy = fac*tyf + sy;
            const double tqm = sqrt(tqx*tqx + tqy*tqy);
            const double teq = tqm - tc;
            const double spq = p->Q59*sqrt(R*gmag*d)*MAX(0.0, sqrt(tqm) - sqrt(tc));

            if(teq<=0.0 || spq<=0.0)
            continue;

            sw += wq[q];
            ssp += wq[q]*spq;
            sq += wq[q]*teq*spq;
            qx += wq[q]*teq*spq*tqx/tqm;
            qy += wq[q]*teq*spq*tqy/tqm;
        }

        const double qm = sqrt(qx*qx + qy*qy);

        if(sw<=0.0 || sq<=0.0 || qm<=0.0)
        {
            ub = vb = 0.0;
            return false;
        }

        const double spc = ssp/sw;

        te = sq/spc;
        ub = spc*qx/qm;
        vb = spc*qy/qm;

        return true;
    }

    return te>0.0 && sp>0.0;
}

// settling velocity, Ferguson & Church (2004) for spheres
double CPM::settling_velocity(lexer *p, double d)
{
    const double gmag = sqrt(p->W20*p->W20 + p->W21*p->W21 + p->W22*p->W22);
    const double R = (p->S22 - p->W1)/p->W1;

    return R*gmag*d*d/(18.0*p->W2 + sqrt(0.75*0.4*R*gmag*d*d*d));
}

// occupancy of the cells (nearest cell, as the grid-limited step) for the jumps of the layer parcels:
// pickup to the bed surface, deposition into the bed and the hops bypass the grid-limited step and must
// keep the cells within their capacity
void CPM::bedload_occupancy(lexer *p)
{
    const double vpar = P.ParcelFactor*Vp;

    for(i=-1;i<p->knox+1;++i)
    for(j=-1;j<p->knoy+1;++j)
    for(k=-1;k<p->knoz+1;++k)
    Locc(i,j,k) = 0.0;

    for(n=0;n<P.index;++n)
    if(P.Flag[n]>=ACTIVE)
    {
        int ic,jc;
        bedload_column(p,P.X[n],P.Y[n],ic,jc,n);
        int kc = MAX(0, MIN(p->knoz-1, pck(p,n,P.Z[n])));
        Locc(ic,jc,kc) += vpar*P.Wt[n];
    }
}

// a layer parcel leaves its cell at (x,y,z) and is placed at the level zl of the column (ic,jc):
// the cell of zl if it has room, else the next cell above with room; returns the new z
double CPM::bedload_place(lexer *p, fdm *a, double x, double y, double z, int ic, int jc, double zl, double d, double w)
{
    const double vbase = P.ParcelFactor*Vp;
    const double vpar = vbase*w;
    int is,js;

    bedload_column(p,x,y,is,js);
    int ks = MAX(0, MIN(p->knoz-1, p->posc_k(z)));
    Locc(is,js,ks) -= vpar;

    int kc = MAX(0, MIN(p->knoz-1, p->posc_k(zl)));

    // a level inside a solid body (half a grain below the bed level on a fixed floor, a column of a pier) goes up to the
    // first cell above the solid; the parcel stayed in the solid cell without a capacity check (37 parcels and growing in
    // a cell at the top of a fixed floor behind the sand). A column that is solid up to the top keeps the old rule.
    if(p->solidread>0)
    {
        int ks0 = kc;

        while(kc<p->knoz-1 && a->solid(ic,jc,kc)<0.0)
        ++kc;

        if(a->solid(ic,jc,kc)<0.0)
        kc = ks0;

        else if(kc>ks0)
        zl = MAX(zl, p->ZN[kc+marge] + 0.5*MIN(d, p->DZN[kc+marge]));
    }

    const int kc1 = kc;
    const double zl1 = zl;

    while(kc<p->knoz-1)
    {
        int ii=ic, jj=jc, kk=kc;

        // never into a solid body: the parcel stays at the bed level (cell over-filled)
        if(p->solidread>0 && a->solid(ii,jj,kk)<0.0)
        {
            kc = kc1;
            zl = zl1;
            break;
        }
        
        double V = p->DXN[ii+marge]*p->DYN[jj+marge]*p->DZN[kk+marge];
        double t0 = p->Q12==2 ? T0e(ii,jj,kk) : theta_0;
        double cap = MAX((t0 + theta_max - theta_0)*V, t0*V + vbase*wcell(p,ii,jj,kk)*(1.0+1.0e-6));

        if(Locc(ii,jj,kk) + vpar <= cap)
        break;

        ++kc;
        zl = MAX(zl, p->ZN[kc+marge] + 0.5*MIN(d, p->DZN[kc+marge]));
    }

    Locc(ic,jc,kc) += vpar;

    return zl;
}

// true if a parcel of the weight w finds room on the bed of the column (ic,jc): the cell of its level zl or one of
// the two cells above it has capacity left. Without room the parcel stays where it is: a grain of the bed is not picked
// up and does not slide in this sub-step, a hop ends. Before, bedload_place went on to the next free cell however far above the bed it was:
// where slides and hops met in one column faster than its grains settled, the grains stood in a tower in the
// flow, from which the flow carried them away, up to a solid body above (then all further grains were stacked in the
// cell at the bed level) or up to the top of the domain. The bed level counts a cell as full at most, so the column
// with the stack looked too low and the slide went on to feed it (piano key weir, 12.5 mm cells: 536 parcels in a
// cell for 8, grains at the top of the domain)
bool CPM::bedload_room(lexer *p, fdm *a, int ic, int jc, double zl, double w)
{
    const double vbase = P.ParcelFactor*Vp;
    const double vpar = vbase*w;

    int kc = MAX(0, MIN(p->knoz-1, p->posc_k(zl)));

    // a level inside a solid body: from the first cell above it, as bedload_place
    if(p->solidread>0)
    {
        while(kc<p->knoz-1 && a->solid(ic,jc,kc)<0.0)
        ++kc;
    }

    for(int kk=kc; kk<=MIN(kc+2,p->knoz-1); ++kk)
    {
        if(p->solidread>0 && a->solid(ic,jc,kk)<0.0)
        return false;

        const double V = p->DXN[ic+marge]*p->DYN[jc+marge]*p->DZN[kk+marge];
        const double t0 = p->Q12==2 ? T0e(ic,jc,kk) : theta_0;
        const double cap = MAX((t0 + theta_max - theta_0)*V, t0*V + vbase*wcell(p,ic,jc,kk)*(1.0+1.0e-6));

        if(Locc(ic,jc,kk) + vpar <= cap)
        return true;
    }

    return false;
}

// Q 75: sand slide of the bed surface. Where the bed level of the layer drops from a column to its neighbour by more
// than Q75 (tan of the angle of repose) times their distance, the top grains of the higher column (at rest in
// the bed, not hopping, not released) are moved onto the bed of the lower column until the slope is Q75. The
// packed bed alone held a deposition face of 40-45 degrees at the crest of a pipeline mound (validation 21):
// grains deposited by the layer come to rest on the face and the jammed bed below the mobile layer (Q 64) does
// not fail. The slide is instantaneous (no time scale, also with Q 65).
// The pairs of columns are taken in a fixed order (in x from the first column on, then in y), each pair with the
// levels the pairs before it left. Across a side with a neighbour subdomain the sweep goes on:
//   - the filter of the slope takes the bed levels of the columns beyond the side,
//   - the subdomain of the higher column moves its grains into the first column beyond the side: the parcel exchange
//     of the sub-step takes them there, and the neighbour gets the rise of its column for its next sub-steps,
//   - the first column starts with the level the sweep of the neighbour left in the column before it: each
//     subdomain runs its sweep without moving grains first (the three columns before its first one included) and
//     hands the level and the number of surface grains left in its last column to the neighbour.
// Not across the ends of a periodic domain (as before, on any number of subdomains).
// Before, the filter repeated the end column of the subdomain and no grain crossed: a slope across the side between
// two subdomains kept a kink (pipeline on 2 ranks, the side at 0.75 D on the flank of the scour hole: 38-50 degrees
// there against 25 around it, and a plane of 30 degrees on 1 rank; a 40 degree wedge with the side on its face: a
// sawtooth of 10-20 mm in the four columns before the side, validation 64)
void CPM::bedload_slide(lexer *p, fdm *a, ghostcell *pgc, sediment_fdm *s)
{
    sl_exp.clear();
    
    if(p->Q75<=0.0 || p->S10==2)
    return;
    
    const int nj = p->knoy;
    const double vpar = P.ParcelFactor*Vp;
    
    // the bed levels of the columns are computed from the parcels once per fluid step (topo_update), the slide runs
    // in every sub-step: the moves of the earlier sub-steps are kept in bl_dz (without them the same excess slope
    // was relaxed again in every sub-step, and the slide moved more grains the more sub-steps a fluid step had:
    // pipeline mound 16, 20 and 24 mm with 10, 5 and 3 sub-steps, validation 61)
    if(bl_dz_nx!=p->knox || bl_dz_ny!=nj)
    {
        bl_dz_nx = p->knox;
        bl_dz_ny = nj;
        bl_dz.assign(size_t(p->knox)*nj, 0.0);
    }
    
    // the sides of the subdomain with a neighbour subdomain beyond them. Not the ends of the domain: a wall, an
    // inflow or an outflow, and a periodic end (no slide across the ends of a periodic domain, on any number of
    // subdomains: the slices are not exchanged across them)
    const bool xch = p->mpi_size>1;
    const bool sW = xch && p->nb1>=0 && p->origin_i>0;
    const bool sE = xch && p->nb4>=0 && p->origin_i+p->knox<p->gknox;
    const bool sS = xch && p->j_dir==1 && p->nb3>=0 && p->origin_j>0;
    const bool sN = xch && p->j_dir==1 && p->nb2>=0 && p->origin_j+nj<p->gknoy;
    
    // values of the columns with nh columns around the subdomain, filled beyond these sides (the exchange is made
    // by all subdomains or by none)
    const int nh = 3;
    const int ngj = nj+2*nh;
    auto G = [&](int ii, int jj) { return size_t(ii+nh)*ngj + size_t(jj+nh); };
    
    auto halo = [&](std::vector<double> &v)
    {
        if(!xch)
        return;
        
        for(int ii=0;ii<p->knox;++ii)
        for(int jj=0;jj<nj;++jj)
        slX(ii,jj) = v[G(ii,jj)];
        
        // a column beyond a side that the exchange does not fill keeps the value of the end column, as at a wall
        for(int q=1;q<=nh;++q)
        {
            for(int jj=0;jj<nj;++jj)
            {
                slX(-q,jj) = v[G(0,jj)];
                slX(p->knox-1+q,jj) = v[G(p->knox-1,jj)];
            }
            
            for(int ii=0;ii<p->knox;++ii)
            {
                slX(ii,-q) = v[G(ii,0)];
                slX(ii,nj-1+q) = v[G(ii,nj-1)];
            }
        }
        
        pgc->gcslparax(p,slX,4);
        
        for(int q=1;q<=nh;++q)
        for(int jj=0;jj<nj;++jj)
        {
            if(sW)
            v[G(-q,jj)] = slX(-q,jj);
            
            if(sE)
            v[G(p->knox-1+q,jj)] = slX(p->knox-1+q,jj);
        }
        
        for(int q=1;q<=nh;++q)
        for(int ii=0;ii<p->knox;++ii)
        {
            if(sS)
            v[G(ii,-q)] = slX(ii,-q);
            
            if(sN)
            v[G(ii,nj-1+q)] = slX(ii,nj-1+q);
        }
    };
    
    // bed level of the columns (updated by the moves) and the bed grains of each column, top first
    const size_t ncol = size_t(p->knox)*nj;
    const size_t nhal = size_t(p->knox+2*nh)*ngj;
    std::vector<double> zc(ncol), zcg(nhal, 0.0);
    
    for(i=0;i<p->knox;++i)
    for(j=0;j<nj;++j)
    zc[size_t(i)*nj + j] = zcg[G(i,j)] = zbl(s,i,j);
    
    halo(zcg);
    
    // the slope is taken from the bed level smoothed over the columns (two passes of a 1-2-1 filter, at a wall with
    // the end column repeated): between single columns the parcel noise alone makes slopes of 0.5 on 2.5 mm columns,
    // and the slide reshuffled hundreds of grains per step on a bed far below the angle of repose
    // the top of a weir beside a column is a wall, as the end of the domain (body_above)
    std::vector<double> zs(zcg), tmp(zcg);
    
    auto nbc = [&](bool in, int ii, int jj, size_t c)
    {
        return (in && !body_above(p,a,ii,jj,zcg[G(ii,jj)],zcg[c])) ? G(ii,jj) : c;
    };

    for(int qn=0;qn<2;++qn)
    {
        for(i=0;i<p->knox;++i)
        for(j=0;j<nj;++j)
        {
            const size_t c = G(i,j);
            double v = 0.25*zs[nbc(i>0 || sW,i-1,j,c)] + 0.5*zs[c] + 0.25*zs[nbc(i<p->knox-1 || sE,i+1,j,c)];
            
            if(p->j_dir==1)
            v = 0.5*(v + 0.25*zs[nbc(j>0 || sS,i,j-1,c)] + 0.5*zs[c] + 0.25*zs[nbc(j<nj-1 || sN,i,j+1,c)]);
            
            tmp[c] = v;
        }
        
        zs = tmp;
        halo(zs);
    }
    
    // the brink at an outflow (Q 92): the end column of the bed and the brink level beyond it are a pair, at the
    // distance of half a column; the grains that slide over the brink leave the domain
    // with the open bed (Q 93 1) there is no brink: the end of the domain is a wall for the slide, the bed beyond it
    // is taken at the level of the end column
    const bool bW = out_side[0]==1 && p->nb1<0 && perx!=1 && p->Q93!=1;
    const bool bE = out_side[3]==1 && p->nb4<0 && perx!=1 && p->Q93!=1;
    auto over = [&](int ii, int jj) { return zs[G(ii,jj)] - p->Q92 > p->Q75*0.5*p->DXN[ii+marge]; };
    
    // no pair above the angle of repose in any subdomain: nothing slides (a pair across a side is seen by both
    // subdomains)
    int steep=0;
    
    for(i=0;i<p->knox && steep==0;++i)
    for(j=0;j<nj;++j)
    if(((i+1<p->knox || sE) && fabs(zs[G(i,j)]-zs[G(i+1,j)]) > p->Q75*p->DXP[i+marge])
    || (i==0 && bW && over(i,j)) || (i==p->knox-1 && bE && over(i,j))
    || (i==0 && sW && fabs(zs[G(-1,j)]-zs[G(0,j)]) > p->Q75*p->DXP[-1+marge])
    || (p->j_dir==1 && (j+1<nj || sN) && fabs(zs[G(i,j)]-zs[G(i,j+1)]) > p->Q75*p->DYP[j+marge])
    || (p->j_dir==1 && j==0 && sS && fabs(zs[G(i,-1)]-zs[G(i,0)]) > p->Q75*p->DYP[-1+marge]))
    {
        steep=1;
        break;
    }
    
    if(xch)
    steep = pgc->globalimax(steep);
    
    if(steep==0)
    return;
    
    int ic,jc;
    
    // the cell height at the bed level of each column
    std::vector<double> &hz = sl_hz;
    hz.resize(ncol);
    
    for(size_t c=0;c<ncol;++c)
    hz[c] = p->DZN[MAX(0, MIN(p->knoz-1, p->posc_k(zc[c])))+marge];
    
    // the grains of the bed surface of each column (within a cell of its bed level), in flat lists in the order
    // of the parcels, then sorted from the top; a column's list is used from its head on
    std::vector<int> &cn = sl_cn;
    cn.assign(P.index,-1);
    sl_off.assign(ncol+1,0);
    
    for(n=0;n<P.index;++n)
    if(P.Flag[n]==ACTIVE && P.Hop[n]==0.0)
    {
        bedload_column(p,P.X[n],P.Y[n],ic,jc,n);
        
        if(ic<0 || ic>=p->knox || jc<0 || jc>=nj)
        continue;
        
        const size_t c = size_t(ic)*nj + jc;
        
        // grains of the bed surface: within a cell below the bed level of the column
        double zb = zc[c];
        
        if(P.Z[n] > zb - hz[c] && P.Z[n] < zb + hz[c])
        {
            cn[n] = int(c);
            ++sl_off[c+1];
        }
    }
    
    for(size_t c=0;c<ncol;++c)
    sl_off[c+1] += sl_off[c];
    
    sl_list.resize(sl_off[ncol]);
    sl_head.assign(sl_off.begin(), sl_off.end()-1);
    
    for(n=0;n<P.index;++n)
    if(cn[n]>=0)
    sl_list[sl_head[cn[n]]++] = int(n);
    
    sl_head.assign(sl_off.begin(), sl_off.end()-1);
    
    for(size_t c=0;c<ncol;++c)
    std::sort(sl_list.begin()+sl_off[c], sl_list.begin()+sl_off[c+1], [&](int q1, int q2){return P.Z[q1]!=P.Z[q2] ? P.Z[q1]>P.Z[q2] : q1<q2;});
    
    // beyond the sides: the number of surface grains left in the columns, the occupancy of the cells for the grains
    // placed there, and the rise of the columns by these grains (kept in the end column of this subdomain, read by
    // the neighbour beyond its side)
    std::vector<double> nav;
    
    auto left = [&](std::vector<double> &v, const std::vector<size_t> &head)
    {
        for(size_t c=0;c<ncol;++c)
        v[G(int(c/nj),int(c%nj))] = double(sl_off[c+1]-head[c]);
        
        halo(v);
    };
    
    if(xch)
    {
        nav.assign(nhal, 0.0);
        left(nav,sl_head);
        
        pgc->start4a(p,Locc,1);
        
        for(int ii=-1;ii<=p->knox;++ii)
        for(int jj=-1;jj<=nj;++jj)
        slDx(ii,jj) = slDy(ii,jj) = 0.0;
    }
    
    auto local = [&](int ii, int jj) { return ii>=0 && ii<p->knox && jj>=0 && jj<nj; };
    
    // a pair of columns, with the levels Z, the heads of the lists and the surface grains beyond the sides nq;
    // dry: the levels and the lists only, no grain is moved
    auto pair = [&](std::vector<double> &Z, std::vector<size_t> &head, std::vector<double> &nq, bool dry,
                    int i1, int j1, int i2, int j2, double dist, slice4 *rise)
    {
        double &z1 = Z[G(i1,j1)];
        double &z2 = Z[G(i2,j2)];
        
        int ih = z1>=z2 ? i1 : i2, jh = z1>=z2 ? j1 : j2;
        int il = z1>=z2 ? i2 : i1, jl = z1>=z2 ? j2 : j1;
        double &zh = z1>=z2 ? z1 : z2;
        double &zl = z1>=z2 ? z2 : z1;
        
        const bool highin = local(ih,jh);
        
        // no slide into or out of a solid body (a pipeline resting on the bed)
        if(p->solidread>0)
        {
            int kh = MAX(0, MIN(p->knoz-1, p->posc_k(zh)));
            int kl = MAX(0, MIN(p->knoz-1, p->posc_k(zl)));
            
            if(a->solid(ih,jh,kh)<0.0 || a->solid(il,jl,kl)<0.0)
            return;
        }
        
        const double Ah = p->DXN[ih+marge]*p->DYN[jh+marge];
        const double Al = p->DXN[il+marge]*p->DYN[jl+marge];
        
        // the higher column beyond a side: its subdomain moves the grains, here the two levels follow
        if(!highin)
        {
            double &nl = nq[G(ih,jh)];
            
            while(zh - zl > p->Q75*dist && nl>0.5)
            {
                nl -= 1.0;
                zh -= 0.375*vpar/(theta_0*Ah);
                zl += 0.375*vpar/(theta_0*Al);
            }
            
            return;
        }
        
        const bool lowin = local(il,jl);
        const double zlc = zcg[G(il,jl)];
        const size_t ch = size_t(ih)*nj + jh;
        
        while(zh - zl > p->Q75*dist && head[ch]<sl_off[ch+1])
        {
            int q = sl_list[head[ch]];

            // no room on the bed of the lower column: the slide goes on in the next sub-step
            if(!dry && !bedload_room(p,a,il,jl,zlc+0.5*P.D[q],P.Wt[q]))
            break;

            ++head[ch];
            
            if(!dry)
            {
            double xs = p->XN[il+marge] + (0.25 + 0.5*double(q%97)/96.0)*p->DXN[il+marge];
            double ys = p->j_dir==1 ? p->YN[jl+marge] + (0.25 + 0.5*double(q%89)/88.0)*p->DYN[jl+marge] : P.Y[q];
            
            P.Z[q] = P.ZRK1[q] = bedload_place(p,a,P.X[q],P.Y[q],P.Z[q],il,jl,zlc+0.5*P.D[q],P.D[q],P.Wt[q]);
            P.X[q] = P.XRK1[q] = xs;
            P.Y[q] = P.YRK1[q] = ys;
            P.U[q] = P.V[q] = P.W[q] = 0.0;
            P.URK1[q] = P.VRK1[q] = P.WRK1[q] = 0.0;
            ++bl_nslide;
            
            // the raw levels for the next sub-steps of this fluid step
            bl_dz[ch] -= (vpar*P.Wt[q])/(theta_0*Ah);
            
            if(lowin)
            bl_dz[size_t(il)*nj + jl] += (vpar*P.Wt[q])/(theta_0*Al);
            
            else
            {
            (*rise)(ih,jh) += (vpar*P.Wt[q])/(theta_0*Al);
            sl_exp.push_back(q);
            }
            }
            
            // the smoothed level of a column changes by 0.375 of its raw level (weight 0.5 per pass, two passes)
            zh -= 0.375*(vpar*P.Wt[q])/(theta_0*Ah);
            zl += 0.375*(vpar*P.Wt[q])/(theta_0*Al);
        }
    };
    
    // the sweep in x (dir 0) or in y (dir 1): the pair across the first side, the columns of the subdomain, the pair
    // across the far side.
    // dry: with the three columns before the first one, up to the pair across the far side
    auto sweep = [&](int dir, std::vector<double> &Z, std::vector<size_t> &head, std::vector<double> &nq, bool dry)
    {
        const bool s1 = dir==0 ? sW : sS;
        const bool s2 = dir==0 ? sE : sN;
        const int n1 = dir==0 ? p->knox : nj;
        const int n2 = dir==0 ? nj : p->knox;
        slice4 *rise = dir==0 ? &slDx : &slDy;
        double *DP = dir==0 ? p->DXP : p->DYP;
        
        auto pr = [&](int m, int q)
        {
            if(dir==0)
            pair(Z,head,nq,dry,m,q,m+1,q,DP[m+marge],rise);
            
            else
            pair(Z,head,nq,dry,q,m,q,m+1,DP[m+marge],rise);
        };
        
        if(s1)
        for(int q=0;q<n2;++q)
        {
            if(dry)
            for(int m=-nh;m<-1;++m)
            pr(m,q);
            
            pr(-1,q);
        }
        
        // in x the columns first, in y the rows first (the order of the pairs of one line is the same)
        if(dir==0)
        {
            for(int m=0;m+1<n1;++m)
            for(int q=0;q<n2;++q)
            pr(m,q);
        }
        
        else
        {
            for(int q=0;q<n2;++q)
            for(int m=0;m+1<n1;++m)
            pr(m,q);
        }
        
        if(dry)
        return;
        
        if(s2)
        for(int q=0;q<n2;++q)
        pr(n1-1,q);
    };
    
    // the level and the surface grains left in the column before the first one, from the sweep of the neighbour
    // without grains
    auto before = [&](int dir)
    {
        if(!xch)
        return;
        
        std::vector<double> zd(zs), nd(nav), ld(nhal,0.0);
        std::vector<size_t> hd(sl_head);
        
        sweep(dir,zd,hd,nd,true);
        
        halo(zd);
        left(ld,hd);
        
        if(dir==0 && sW)
        for(int jj=0;jj<nj;++jj)
        {
            zs[G(-1,jj)] = zd[G(-1,jj)];
            nav[G(-1,jj)] = ld[G(-1,jj)];
        }
        
        if(dir==1 && sS)
        for(int ii=0;ii<p->knox;++ii)
        {
            zs[G(ii,-1)] = zd[G(ii,-1)];
            nav[G(ii,-1)] = ld[G(ii,-1)];
        }
    };
    
    before(0);
    sweep(0,zs,sl_head,nav,false);
    
    // over the brink at an outflow: the surface grains of the end column, from the top, until its level is within
    // the angle of repose of the brink
    auto brink = [&](int ie)
    {
        for(int jj=0;jj<nj;++jj)
        {
            const size_t ch = size_t(ie)*nj + jj;
            const double Ah = p->DXN[ie+marge]*p->DYN[jj+marge];
            
            while(over(ie,jj) && sl_head[ch]<sl_off[ch+1])
            {
                int q = sl_list[sl_head[ch]];
                ++sl_head[ch];
                
                const double vq = vpar*P.Wt[q];
                const int ks = MAX(0, MIN(p->knoz-1, p->posc_k(P.Z[q])));
                
                Locc(ie,jj,ks) -= vq;
                outvol += vq;
                bl_dz[ch] -= vq/(theta_0*Ah);
                zs[G(ie,jj)] -= 0.375*vq/(theta_0*Ah);
                P.remove(q);
                ++bl_nslide;
            }
        }
    };
    
    if(bW)
    brink(0);
    
    if(bE)
    brink(p->knox-1);
    
    // in y, from the levels and the lists the pairs in x left, also beyond the sides
    if(p->j_dir==1)
    {
        if(xch)
        {
            halo(zs);
            left(nav,sl_head);
        }
        
        before(1);
        sweep(1,zs,sl_head,nav,false);
    }
    
    // the rise of the columns of this subdomain by the grains from beyond its sides
    if(xch)
    {
        pgc->gcslparax(p,slDx,4);
        
        if(p->j_dir==1)
        pgc->gcslparax(p,slDy,4);
        
        for(int jj=0;jj<nj;++jj)
        {
            if(sW)
            bl_dz[size_t(0)*nj + jj] += slDx(-1,jj);
            
            if(sE)
            bl_dz[size_t(p->knox-1)*nj + jj] += slDx(p->knox,jj);
        }
        
        for(int ii=0;ii<p->knox;++ii)
        {
            if(sS)
            bl_dz[size_t(ii)*nj + 0] += slDy(ii,-1);
            
            if(sN)
            bl_dz[size_t(ii)*nj + nj-1] += slDy(ii,nj);
        }
    }
}

// pickup from the exposed top layer and release into the suspension, once per sub-step
void CPM::bedload_exchange(lexer *p, fdm *a, ghostcell *pgc, sediment_fdm *s, double dt)
{
    const int nj = p->knoy+2;
    const int nc = (p->knox+2)*nj;
    const double vpar = P.ParcelFactor*Vp;
    const bool hasexpo = expo.size()==size_t(P.index);

    // per column: the exposed candidates with their pickup rates and the moving parcels (kept between the
    // sub-steps, emptied here)
    if(bx_cand.size()!=size_t(nc))
    {
        bx_cand.assign(nc,std::vector<int>());
        bx_mov.assign(nc,std::vector<int>());
        bx_rate.assign(nc,std::vector<double>());
    }
    
    std::vector<std::vector<int>> &cand = bx_cand, &mov = bx_mov;
    std::vector<std::vector<double>> &rate = bx_rate;
    
    for(int c=0;c<nc;++c)
    {
        cand[c].clear();
        mov[c].clear();
        rate[c].clear();
    }

    int ic,jc;
    double ub,vb,te;

    bedload_occupancy(p);
    
    bedload_slide(p,a,pgc,s);

    for(n=0;n<P.index;++n)
    if(P.Flag[n]==ACTIVE)
    {
        bedload_column(p,P.X[n],P.Y[n],ic,jc,n);
        int c = (ic+1)*nj + jc+1;

        if(P.Hop[n]>0.0)
        {
            mov[c].push_back(n);
            continue;
        }

        if(!hasexpo || expo[n]<=0.0)
        continue;

        if(!bedload_grain(p,ic,jc,P.D[n],ub,vb,te))
        continue;

        // share of the bed area times V_m* u_b/L
        double r = expo[n]*(vpar*P.Wt[n])/(theta_0*P.D[n]) * (te*P.D[n]/mu_s) * sqrt(ub*ub + vb*vb)/(p->Q62*P.D[n]);

        cand[c].push_back(n);
        rate[c].push_back(r);
    }

    std::uniform_real_distribution<double> uni(0.0,1.0);

    // suspension
    const double ws = settling_velocity(p,p->S20);
    const double gmag = sqrt(p->W20*p->W20 + p->W21*p->W21 + p->W22*p->W22);
    const double R = (p->S22 - p->W1)/p->W1;
    const double Dst = p->S20*pow(R*gmag/(p->W2*p->W2), 1.0/3.0);

    for(i=0;i<p->knox;++i)
    for(j=0;j<p->knoy;++j)
    {
        int c = (i+1)*nj + j+1;
        auto &cn = cand[c];
        auto &rn = rate[c];

        double rsum = 0.0;
        for(double r : rn)
        rsum += r;

        // morphological factor Q 65: the bed evolves Q 65 times faster than the flow (bedload only)
        blC(i,j) += p->Q65*rsum*dt;

        while(blC(i,j)>=vpar && !cn.empty())
        {
            // weighted choice among the exposed parcels
            double tot = 0.0;
            for(double r : rn)
            tot += r;

            double u = uni(rng)*tot;
            size_t q=0;

            for(q=0; q+1<cn.size(); ++q)
            {
                u -= rn[q];
                if(u<=0.0)
                break;
            }

            n = cn[q];

            // no room on the bed surface: the grain stays in the bed
            if(!bedload_room(p,a,i,j,zbl(s,i,j)+0.5*P.D[n],P.Wt[n]))
            break;

            // hop length, exponential with the mean Q 62 d
            P.Hop[n] = -p->Q62*P.D[n]*log(MAX(1.0-uni(rng), 1.0e-12));
            P.Z[n] = bedload_place(p,a,P.X[n],P.Y[n],P.Z[n],i,j,zbl(s,i,j)+0.5*P.D[n],P.D[n],P.Wt[n]);
            P.U[n] = P.V[n] = P.W[n] = 0.0;
            mov[c].push_back(n);
            ++bl_npick;

            cn.erase(cn.begin()+q);
            rn.erase(rn.begin()+q);

            blC(i,j) -= vpar*P.Wt[n];
        }

        // no grains to pick up: no credit beyond one parcel
        blC(i,j) = MIN(blC(i,j), vpar);

        // below the threshold the remainder decays (1 s)
        if(rsum<=0.0)
        blC(i,j) *= MAX(0.0, 1.0-dt/1.0);

        // erodible parcels of the column (hybrid suspension Q 58 3: no erosion without them)
        blNc(i,j) = double(cn.size() + mov[c].size());

        // hybrid suspension (Q 58 3): the net exchange with the concentration (susp_flux) moves
        // whole parcels between the bed and the suspension
        // graded sediment: per fraction, the parcels of that fraction leave the layer, parcels of its grain size settle
        if(p->Q58>=3 && !mxC.empty())
        for(int qf=0;qf<mx_nf;++qf)
        {
            slice4 &Cs = *mxCs[qf];
            
            Cs(i,j) += (*mxSr[qf])(i,j)*dt;
            
            // erosion: a parcel of the fraction in the layer (moving, else exposed) goes into its concentration
            while(Cs(i,j)>=vpar)
            {
                auto &mn = mov[c];
                std::vector<size_t> mq;
                int q=-1;
                
                for(size_t qq=0;qq<mn.size();++qq)
                if(mixture_fraction(P.D[mn[qq]])==qf)
                mq.push_back(qq);
                
                if(!mq.empty())
                {
                    size_t qq = mq[MIN(mq.size()-1, size_t(uni(rng)*mq.size()))];
                    q = mn[qq];
                    mn.erase(mn.begin()+qq);
                }
                else
                {
                    for(size_t qq=0;qq<cn.size();++qq)
                    if(mixture_fraction(P.D[cn[qq]])==qf)
                    mq.push_back(qq);
                    
                    if(!mq.empty())
                    {
                        size_t qq = mq[MIN(mq.size()-1, size_t(uni(rng)*mq.size()))];
                        q = cn[qq];
                        cn.erase(cn.begin()+qq);
                        rn.erase(rn.begin()+qq);
                    }
                }
                
                if(q<0)
                break;
                
                int is,js;
                bedload_column(p,P.X[q],P.Y[q],is,js,q);
                int ks = MAX(0, MIN(p->knoz-1, p->posc_k(P.Z[q])));
                Locc(is,js,ks) -= vpar*P.Wt[q];
                Cs(i,j) -= vpar*P.Wt[q];
                
                P.remove(q);
                ++bl_nsus;
            }
            
            // no parcel to give: no credit beyond one parcel
            Cs(i,j) = MIN(Cs(i,j), vpar);
            
            // deposition: a parcel of the fraction settles on the bed of the column, at rest
            while(Cs(i,j)<=-vpar)
            {
                if(P.index_empty<=0)
                P.resize(p,P.capacity+1000);
                
                --P.index_empty;
                n = P.Empty[P.index_empty];
                
                double xs = p->XN[IP] + p->DXN[IP]*uni(rng);
                double ys = p->j_dir==1 ? p->YN[JP] + p->DYN[JP]*uni(rng) : p->YP[JP];
                
                P.X[n] = P.XRK1[n] = xs;
                P.Y[n] = P.YRK1[n] = ys;
                P.D[n] = mx_d[qf];
                P.RO[n] = p->S22;
                P.Z[n] = zbl(s,i,j) + 0.5*P.D[n];
                Locc(i,j,MAX(0, MIN(p->knoz-1, p->posc_k(P.Z[n])))) += vpar;
                P.Z[n] = P.ZRK1[n] = bedload_place(p,a,xs,ys,P.Z[n],i,j,P.Z[n],P.D[n],1.0);
                P.U[n] = P.V[n] = P.W[n] = 0.0;
                P.URK1[n] = P.VRK1[n] = P.WRK1[n] = 0.0;
                P.Uf[n] = P.Vf[n] = P.Wf[n] = 0.0;
                P.Test[n] = 0.0;
                P.Hop[n] = 0.0;
                P.Wt[n] = 1.0;
                P.Flag[n] = ACTIVE;
                
                if(size_t(n)<expo.size())
                expo[n] = 0.0;
                
                ++bl_nset;
                Cs(i,j) += vpar;
            }
        }
        
        if(p->Q58>=3 && mxC.empty())
        {
            blCs(i,j) += blSr(i,j)*dt;

            // erosion: a parcel of the layer (moving, else exposed) goes into the concentration
            while(blCs(i,j)>=vpar)
            {
                auto &mn = mov[c];
                int q=-1;

                if(!mn.empty())
                {
                    size_t qq = MIN(mn.size()-1, size_t(uni(rng)*mn.size()));
                    q = mn[qq];
                    mn.erase(mn.begin()+qq);
                }
                else
                if(!cn.empty())
                {
                    size_t qq = MIN(cn.size()-1, size_t(uni(rng)*cn.size()));
                    q = cn[qq];
                    cn.erase(cn.begin()+qq);
                    rn.erase(rn.begin()+qq);
                }

                if(q<0)
                break;

                int is,js;
                bedload_column(p,P.X[q],P.Y[q],is,js,q);
                int ks = MAX(0, MIN(p->knoz-1, p->posc_k(P.Z[q])));
                Locc(is,js,ks) -= vpar*P.Wt[q];
                blCs(i,j) -= vpar*P.Wt[q];

                P.remove(q);
                ++bl_nsus;
            }

            // no parcel to give: no credit beyond one parcel
            blCs(i,j) = MIN(blCs(i,j), vpar);

            // deposition: a parcel settles on the bed of the column, at rest
            while(blCs(i,j)<=-vpar)
            {
                if(P.index_empty<=0)
                P.resize(p,P.capacity+1000);

                --P.index_empty;
                n = P.Empty[P.index_empty];

                double xs = p->XN[IP] + p->DXN[IP]*uni(rng);
                double ys = p->j_dir==1 ? p->YN[JP] + p->DYN[JP]*uni(rng) : p->YP[JP];

                P.X[n] = P.XRK1[n] = xs;
                P.Y[n] = P.YRK1[n] = ys;
                P.D[n] = p->S20;
                P.RO[n] = p->S22;
                P.Z[n] = zbl(s,i,j) + 0.5*P.D[n];
                Locc(i,j,MAX(0, MIN(p->knoz-1, p->posc_k(P.Z[n])))) += vpar;
                P.Z[n] = P.ZRK1[n] = bedload_place(p,a,xs,ys,P.Z[n],i,j,P.Z[n],P.D[n],1.0);
                P.U[n] = P.V[n] = P.W[n] = 0.0;
                P.URK1[n] = P.VRK1[n] = P.WRK1[n] = 0.0;
                P.Uf[n] = P.Vf[n] = P.Wf[n] = 0.0;
                P.Test[n] = 0.0;
                P.Hop[n] = 0.0;
                P.Wt[n] = 1.0;
                P.Flag[n] = ACTIVE;

                if(size_t(n)<expo.size())
                expo[n] = 0.0;

                ++bl_nset;
                blCs(i,j) += vpar;
            }
        }

        // release into the suspension, graded sediment: per fraction with its grain size, its threshold and its
        // share F_q of the bed surface, c_a,q = F_q c_a(d_q); the moving parcels of the fraction are released
        if(p->Q58==2 && mx_nf>0)
        {
            const double tm = sqrt(blTx(i,j)*blTx(i,j) + blTy(i,j)*blTy(i,j));
            const double ustar = sqrt(tm/p->W1);
            const double ha = 0.5*blH(i,j);
            auto &mn = mov[c];
            
            for(int qf=0;qf<mx_nf;++qf)
            {
                slice4 &Cs = *mxCs[qf];
                const double d = mx_d[qf];
                const double wsq = settling_velocity(p,d);
                const double Dsq = d*pow(R*gmag/(p->W2*p->W2), 1.0/3.0);
                const double T = tm/((p->S22-p->W1)*gmag*d*p->Q60*mixture_hiding(p,i,j,d)) - 1.0;
                const double ucs = (Dsq<=10.0 ? 4.0/MAX(Dsq,1.0) : 0.4)*wsq;
                
                if(ustar>ucs && T>0.0)
                {
                    double ca = MIN(0.05, 0.015*d*pow(T,1.5)/(ha*pow(Dsq,0.3)));
                    
                    Cs(i,j) += p->Q65*mx_F[size_t(c)*mx_nf+qf]*wsq*ca*p->DXN[IP]*p->DYN[JP]*dt;
                    
                    while(Cs(i,j)>=vpar)
                    {
                        // the moving parcels of the fraction
                        std::vector<size_t> mq;
                        
                        for(size_t q=0;q<mn.size();++q)
                        if(mixture_fraction(P.D[mn[q]])==qf)
                        mq.push_back(q);
                        
                        if(mq.empty())
                        break;
                        
                        size_t q = mq[MIN(mq.size()-1, size_t(uni(rng)*mq.size()))];
                        n = mn[q];
                        
                        double zr = zbl(s,i,j) + ha;
                        
                        P.Hop[n] = -1.0;   // in the flow, deposited when it settles back onto the bed
                        P.Z[n] = bedload_place(p,a,P.X[n],P.Y[n],P.Z[n],i,j,zr,P.D[n],P.Wt[n]);
                        P.U[n] = p->ccipol1c(a->u,P.X[n],P.Y[n],zr);
                        P.V[n] = p->j_dir==1 ? p->ccipol2c(a->v,P.X[n],P.Y[n],zr) : 0.0;
                        P.W[n] = 0.0;
                        ++bl_nsus;
                        
                        mn.erase(mn.begin()+q);
                        Cs(i,j) -= vpar*P.Wt[n];
                    }
                    
                    Cs(i,j) = MIN(Cs(i,j), vpar);
                }
            }
        }
        
        // release into the suspension
        if(p->Q58==2 && mx_nf==0)
        {
            double tm = sqrt(blTx(i,j)*blTx(i,j) + blTy(i,j)*blTy(i,j));
            double ustar = sqrt(tm/p->W1);
            double T = tm/((p->S22-p->W1)*gmag*p->S20*p->Q60) - 1.0;

            // onset of suspension after van Rijn (1984): u* > 4 w_s/D* (1 < D* <= 10), 0.4 w_s (D* > 10)
            double ucs = (Dst<=10.0 ? 4.0/MAX(Dst,1.0) : 0.4)*ws;
            
            if(ustar>ucs && T>0.0)
            {
                double ha = 0.5*blH(i,j);
                double ca = MIN(0.05, 0.015*p->S20*pow(T,1.5)/(ha*pow(Dst,0.3)));

                // morphological factor Q 65: the suspended parcels act on the bed only (no feedback on the
                // flow with S 10 1), so the release is scaled as the pickup, the deposition follows
                blCs(i,j) += p->Q65*ws*ca*p->DXN[IP]*p->DYN[JP]*dt;

                auto &mn = mov[c];

                while(blCs(i,j)>=vpar && !mn.empty())
                {
                    size_t q = MIN(mn.size()-1, size_t(uni(rng)*mn.size()));
                    n = mn[q];

                    double zr = zbl(s,i,j) + ha;

                    P.Hop[n] = -1.0;   // in the flow, deposited when it settles back onto the bed
                    P.Z[n] = bedload_place(p,a,P.X[n],P.Y[n],P.Z[n],i,j,zr,P.D[n],P.Wt[n]);
                    P.U[n] = p->ccipol1c(a->u,P.X[n],P.Y[n],zr);
                    P.V[n] = p->j_dir==1 ? p->ccipol2c(a->v,P.X[n],P.Y[n],zr) : 0.0;
                    P.W[n] = 0.0;
                    ++bl_nsus;

                    mn.erase(mn.begin()+q);
                    blCs(i,j) -= vpar*P.Wt[n];
                }

                blCs(i,j) = MIN(blCs(i,j), vpar);
            }
        }
    }
}

// a parcel of the bedload layer: hop along the bed with the grain velocity, deposition at the end of the hop
// or below the threshold; tentative position and velocity in XRK1, URK1 (Test = -1 marks the parcel as done);
// a hop into a solid body (solid level set < d/2 at the target) ends where the parcel is
void CPM::bedload_move(lexer *p, fdm *a, sediment_fdm *s, int q, double dt)
{
    int ic,jc;
    double ub,vb,te;

    bedload_column(p,P.X[q],P.Y[q],ic,jc,q);

    bool mob = bedload_grain(p,ic,jc,P.D[q],ub,vb,te);
    
    // morphological factor Q 65: the pickup is Q 65 times faster (bedload_exchange), and so is the hop:
    // the bed evolves on the clock Q 65 t for both. With the pickup alone the volume of the grains in transit
    // (q/u_b) was Q 65 times the physical one and was missing from the bed level seen by the fluid
    // (pipeline, Q 65 50: 40 times more grains in the layer, 9 mm of bed over 1.5 D)
    const double mf = p->Q65>0.0 ? p->Q65 : 1.0;
    double sp = mf*sqrt(ub*ub + vb*vb);
    double f = 1.0;

    bool dep = !mob || P.Hop[q] <= sp*dt;

    if(mob && dep && sp*dt>1.0e-20)
    f = P.Hop[q]/(sp*dt);

    if(!mob)
    f = 0.0;

    P.XRK1[q] = P.X[q] + f*dt*mf*ub;
    P.YRK1[q] = p->j_dir==1 ? P.Y[q] + f*dt*mf*vb : P.Y[q];

    // the column the step ends in. In another subdomain (away): the bed level of that column from the columns beyond
    // the side, the neighbour places the parcel after the exchange (bedload_arrivals)
    bool away = bedload_away(p,P.XRK1[q],P.YRK1[q],ic,jc,q);
    
    double zb = zbl(s,ic,jc);

    if(p->solidread>0 && bedload_solid(p,a,P.XRK1[q],P.YRK1[q],zb+0.5*P.D[q],P.D[q],ic,jc))
    {
        P.XRK1[q] = P.X[q];
        P.YRK1[q] = P.Y[q];
        bedload_column(p,P.X[q],P.Y[q],ic,jc,q);
        zb = zbl(s,ic,jc);
        dep = true;
        away = false;
    }

    P.Test[q] = -1.0;
    
    // no room on the bed of the column the step ends in: the hop ends where the parcel is, as at a solid body. It is
    // bed again (a parcel that waited in its hop would be missing from the bed level)
    if(!bedload_room(p,a,MAX(-1,MIN(ic,p->knox)),MAX(-1,MIN(jc,p->knoy)),dep ? zb - deposit_depth(P.D[q]) : zb + 0.5*P.D[q],P.Wt[q]))
    {
        P.XRK1[q] = P.X[q];
        P.YRK1[q] = P.Y[q];
        P.ZRK1[q] = P.Z[q];
        P.Hop[q] = 0.0;
        P.URK1[q] = P.VRK1[q] = P.WRK1[q] = 0.0;
        ++bl_ndep;
        return;
    }

    // the parcel leaves its cell here, the cell it goes to is one of the neighbour: the room there is not known here.
    // Placed here, with the bed level and the cells of the end column of this subdomain, it came to rest below or above
    // the bed surface of its own column (pipeline on 2 ranks, the side on the flank of the scour hole: up to 9 mm
    // below, validation 69) and filled the cells there beyond their capacity (validation 70)
    if(away)
    {
        int is,js;
        bedload_column(p,P.X[q],P.Y[q],is,js,q);
        Locc(is,js,MAX(0, MIN(p->knoz-1, p->posc_k(P.Z[q])))) -= P.ParcelFactor*Vp*P.Wt[q];
        
        P.Test[q] = -2.0;
        P.ZRK1[q] = MAX(p->global_zmin, MIN(p->global_zmax, dep ? zb - deposit_depth(P.D[q]) : zb + 0.5*P.D[q]));
        
        if(dep)
        {
            P.Hop[q] = 0.0;
            P.URK1[q] = P.VRK1[q] = P.WRK1[q] = 0.0;
            ++bl_ndep;
        }
        else
        {
            P.Hop[q] -= sp*dt;
            P.URK1[q] = ub;
            P.VRK1[q] = vb;
            P.WRK1[q] = 0.0;
        }
        
        return;
    }

    if(dep)
    {
        // deposited on the bed, just inside the bed surface (or the first cell above with room)
        double zl = zb - deposit_depth(P.D[q]);

        if(p->nb5<0)
        zl = MAX(zl, p->ZN[0+marge] + 0.5*P.D[q]);

        P.Hop[q] = 0.0;
        P.ZRK1[q] = bedload_place(p,a,P.X[q],P.Y[q],P.Z[q],ic,jc,zl,P.D[q],P.Wt[q]);
        P.URK1[q] = P.VRK1[q] = P.WRK1[q] = 0.0;
        ++bl_ndep;
    }
    else
    {
        P.Hop[q] -= sp*dt;
        P.ZRK1[q] = bedload_place(p,a,P.X[q],P.Y[q],P.Z[q],ic,jc,zb + 0.5*P.D[q],P.D[q],P.Wt[q]);
        P.URK1[q] = ub;
        P.VRK1[q] = vb;
        P.WRK1[q] = 0.0;
    }
}

// a parcel settling from the flow onto the bed (suspension, ejected grains) is deposited where its
// tentative step reaches the bed level of the layer, as at the end of a hop (placed just inside the
// bed surface, at rest). The bed absorbs the arriving grains: the deposition flux is the settling
// flux at the bed, w_s c_b, as for the Eulerian suspension. Without it a grain that reached the bed
// stayed in the flow above the top cell when that cell was full: it skated with the near-bed flow
// (u delta/h), was not at rest and was dispersed into the flow again (the suspension of rung 8 was
// 3.6 x van Rijn's c_a). The rule holds for the parcels released into the suspension (Hop = -1 from
// the release until they settle back); grains of the bed, of the surface layer and of avalanches are
// not affected (on a steep face a grain is more than a cell above the bed level of the next column).
bool CPM::bedload_settle(lexer *p, fdm *a, sediment_fdm *s, int q)
{
    if(P.Hop[q]>=0.0 || P.Test[q]<0.0)
    return false;
    
    int ic,jc;
    
    const bool away = bedload_away(p,P.XRK1[q],P.YRK1[q],ic,jc,q);
    
    double zb = zbl(s,ic,jc);
    
    // the bed level, or a quarter cell above it: the top cell of the bed can be full above the
    // level, the grid-limited step then holds the grain there (released half a cell above the level)
    if(P.ZRK1[q] - 0.5*P.D[q] > zb + 0.25*blH(MAX(0,MIN(ic,p->knox-1)),MAX(0,MIN(jc,p->knoy-1))))
    return false;
    
    // no room on the bed: it settles on in the flow
    if(!bedload_room(p,a,MAX(-1,MIN(ic,p->knox)),MAX(-1,MIN(jc,p->knoy)),zb - deposit_depth(P.D[q]),P.Wt[q]))
    return false;

    P.Hop[q] = 0.0;
    
    // never into a solid body
    if(p->solidread>0 && bedload_solid(p,a,P.XRK1[q],P.YRK1[q],zb+0.5*P.D[q],P.D[q],ic,jc))
    return false;
    
    double zl = zb - deposit_depth(P.D[q]);
    
    if(p->nb5<0)
    zl = MAX(zl, p->ZN[0+marge] + 0.5*P.D[q]);
    
    P.URK1[q] = P.VRK1[q] = P.WRK1[q] = 0.0;
    ++bl_ndep;
    
    // beyond a side of the subdomain: placed by the neighbour after the exchange
    if(away)
    {
        int is,js;
        bedload_column(p,P.X[q],P.Y[q],is,js,q);
        Locc(is,js,MAX(0, MIN(p->knoz-1, p->posc_k(P.Z[q])))) -= P.ParcelFactor*Vp*P.Wt[q];
        P.ZRK1[q] = zl;
        P.Test[q] = -2.0;
        return true;
    }
    
    P.ZRK1[q] = bedload_place(p,a,P.X[q],P.Y[q],P.Z[q],ic,jc,zl,P.D[q],P.Wt[q]);
    P.Test[q] = -1.0;
    
    return true;
}

// a grain d at (x,y,z) in the column (ic,jc) is in a solid body: closer to it than its radius, or in a cell with its
// centre in the solid. Such a cell, cut by the wall of a pier, has no capacity for the grid-limited step either; the
// hops that ended in its open corner filled it without limit (cylinder on 10 mm cells: solid fraction 4.6)
bool CPM::bedload_solid(lexer *p, fdm *a, double x, double y, double z, double d, int ic, int jc)
{
    if(p->ccipol4_b(a->solid,x,y,z) < 0.5*d)
    return true;
    
    return a->solid(ic,jc,MAX(0, MIN(p->knoz-1, p->posc_k(z)))) < 0.0;
}

// the parcels the layer or the sand slide moved here from a neighbour subdomain (Test = -2), after the exchange: placed on
// the bed of their column, in a cell with room, as within a subdomain. Before, the neighbour placed them with the bed
// level of its own last column and without a look at the cells here: the solid fraction of the cells along the sides
// between subdomains went up to 1.0-2.2 (capacity 0.7), and the overfilled cells pushed the bed apart
void CPM::bedload_arrivals(lexer *p, fdm *a, sediment_fdm *s)
{
    bool any=false;
    
    for(n=0;n<P.index && !any;++n)
    any = P.Flag[n]==ACTIVE && P.Test[n]==-2.0;
    
    if(!any)
    return;
    
    bedload_occupancy(p);
    
    for(n=0;n<P.index;++n)
    if(P.Flag[n]==ACTIVE && P.Test[n]==-2.0)
    {
        int ic,jc;
        
        bedload_column(p,P.X[n],P.Y[n],ic,jc,n);

        // the neighbour does not know the room here: a parcel that finds none on its column goes to the nearest column
        // with room (of two at the same distance the lower one)
        if(!bedload_room(p,a,ic,jc,zbl(s,ic,jc),P.Wt[n]))
        {
            int ib=ic, jb=jc;

            for(int nd=1; nd<=6 && ib==ic && jb==jc; ++nd)
            for(int di=-nd; di<=nd; ++di)
            for(int qs=-1; qs<=1; qs+=2)
            {
                const int ii = ic+di, jj = jc + qs*(nd-abs(di));

                if(ii<0 || ii>=p->knox || jj<0 || jj>=p->knoy)
                continue;

                if(!bedload_room(p,a,ii,jj,zbl(s,ii,jj),P.Wt[n])
                || (p->solidread>0 && bedload_solid(p,a,p->XP[ii+marge],p->YP[jj+marge],zbl(s,ii,jj)+0.5*P.D[n],P.D[n],ii,jj)))
                continue;

                if((ib==ic && jb==jc) || zbl(s,ii,jj)<zbl(s,ib,jb))
                {
                    ib=ii;
                    jb=jj;
                }
            }

            // bedload_place takes the parcel out of its cell
            if(ib!=ic || jb!=jc)
            {
                const int kc = MAX(0, MIN(p->knoz-1, p->posc_k(P.Z[n])));
                const double vq = P.ParcelFactor*Vp*P.Wt[n];

                Locc(ic,jc,kc) -= vq;
                P.X[n] = P.XRK1[n] = p->XN[ib+marge] + (P.X[n]-p->XN[ic+marge])/p->DXN[ic+marge]*p->DXN[ib+marge];

                if(p->j_dir==1)
                P.Y[n] = P.YRK1[n] = p->YN[jb+marge] + (P.Y[n]-p->YN[jc+marge])/p->DYN[jc+marge]*p->DYN[jb+marge];

                ic = ib;
                jc = jb;
                Locc(ic,jc,kc) += vq;
            }
        }
        
        const double zb = zbl(s,ic,jc);
        double zl = P.Hop[n]>0.0 ? zb + 0.5*P.D[n] : zb - deposit_depth(P.D[n]);
        
        if(p->nb5<0)
        zl = MAX(zl, p->ZN[0+marge] + 0.5*P.D[n]);
        
        P.Z[n] = P.ZRK1[n] = bedload_place(p,a,P.X[n],P.Y[n],P.Z[n],ic,jc,zl,P.D[n],P.Wt[n]);
        P.Test[n] = -1.0;
    }
}

// no turbulent dispersion: grains at rest, and with the suspension of the layer the grains within one cell
// above the bed level that were not released into the suspension (Hop = 0): the release (Q 58 2) is the
// only path into the suspension. Without it the grains of the top cell that move with the near-bed flow
// were dispersed into the flow as a second, uncontrolled pickup, and never deposited by bedload_settle.
// resting grains of the jammed bed sleep (validation 22). With the bedload layer (Q 58, S 10 1) the parcel
// update multiplies the new velocity of a grain by 1 - Hjam, Hjam = 1 below the mobile surface layer
// (topo + 1.5 psi <= -0.5 psi, psi = Q 64 h; the solid level set only lowers it). Such a grain gets zero
// velocity and stays in place whatever the drag, stress and friction are, and it is not dispersed (below
// the bed surface). The update is skipped for it: the result is the same, up to the sign of a zero velocity.
// Not with the seepage (Q 69), which makes Hjam smaller than 1 in the bed. With the column yield (Q 67) Hjam is
// 1 where the yield weight of the grain is 1 (yield ratio Yr <= 0.95). With Q 91 > 0 a grain sleeps as well where
// the yield ratio is at most Q 91, otherwise (Q 91 0) every grain is updated with Q 67. With the friction on the
// grid (Q 88) the horizontal motion of the packed bed comes from the friction solve, where the sleeping grains are
// rigid: the yield ratio of the column does not see the thrust from upslope, so a margin below the yield is needed
// (0.95: the 50 degree wedge collapsed in 4 s instead of 1 s; 0.5 as without Q 91, validation 59).
bool CPM::bed_asleep(lexer *p, fdm *a, int q, double xp, double yp, double zp)
{
    ++bl_nupd;
    
    if(p->Q58<=0 || p->S10!=1 || (p->Q67>0 && p->Q91<=0.0) || p->Q69>0 || P.Hop[q]!=0.0)
    return false;
    
    i = pci(p,q,xp);
    j = pcj(p,q,yp);
    k = pck(p,q,zp);
    
    double psi = p->Q64*p->DZN[KP];
    double phi = ptopo_p(p,a,q,xp,yp,zp);
    
    if(phi + 1.5*psi <= -0.5*psi)
    {
        // Q 67, Q 91: only where the yield ratio of the column is at most Q 91 (and the jam weight 1)
        if(p->Q67>0 && (yield_weight(p,xp,yp,zp)<1.0 || cip4a(p,Yr,xp,yp,zp)>p->Q91))
        return false;
        
        ++bl_nsleep;
        return true;
    }
    
    return false;
}

bool CPM::bedload_nodisp(lexer *p, fdm *a, int q)
{
    if(bedload_rest(p,a,q))
    return true;
    
    if(P.Hop[q]<0.0)
    return false;
    
    // Q 74 1: bed grains that were not released are not dispersed at any height
    if(p->Q74==1)
    return true;
    
    i = pci(p,q,P.X[q]);
    j = pcj(p,q,P.Y[q]);
    k = pck(p,q,P.Z[q]);
    
    double h = p->DZN[KP];
    
    return ptopo_p(p,a,q,P.X[q],P.Y[q],P.Z[q]) < h;
}

// a grain at rest in the bed or on the bed surface (within one cell above the bed level): with the
// bedload layer it is moved by the layer only (no resolved drag, no turbulent dispersion)
bool CPM::bedload_rest(lexer *p, fdm *a, int q)
{
    double topo = ptopo_p(p,a,q,P.X[q],P.Y[q],P.Z[q]);

    if(topo<0.0)
    return true;

    i = pci(p,q,P.X[q]);
    j = pcj(p,q,P.Y[q]);
    k = pck(p,q,P.Z[q]);

    double h = p->DZN[KP];
    double sp = sqrt(P.U[q]*P.U[q] + P.V[q]*P.V[q] + P.W[q]*P.W[q]);

    return topo<h && sp<0.1*settling_velocity(p,P.D[q]);
}

// bed level of a column for the layer: the actual level from the parcels (the fluid sees it relaxed in time, Q 63)
double CPM::zbl(sediment_fdm *s, int ic, int jc)
{
    const double dz = (ic>=0 && ic<bl_dz_nx && jc>=0 && jc<bl_dz_ny) ? bl_dz[size_t(ic)*bl_dz_ny + jc] : 0.0;
    
    return (zbl_ok ? blZb(ic,jc) : s->bedzh(ic,jc)) + dz;
}

// a column whose bed level is the top of a solid body (no bed grains: the top of a weir or of a wall through the bed)
// and lies above the level of its neighbour is no bed for that neighbour. Taken as a bed, the top of a weir 30 mm
// above the sand entered the 1-2-1 filters of the slide and of the level seen by the fluid and the slope of the
// neighbouring columns: the slide emptied the column next to the weir down to the floor and piled its grains into the
// next one, a groove of one column at the weir (TUM submerged weir, both sides of the weir within 5 min of bed time;
// piano key weir, at the weir wall)
bool CPM::body_above(lexer *p, fdm *a, int in, int jn, double zn, double zc)
{
    if(p->solidread<=0 || zn<=zc)
    return false;

    int kn = MAX(0, MIN(p->knoz-1, p->posc_k(zn)));
    int kq = MAX(0, MIN(p->knoz-1, p->posc_k(zn - 1.0e-3*p->DZN[kn+marge])));

    return a->solid(in,jn,kq)<0.0;
}
