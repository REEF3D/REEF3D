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

#ifndef SFLOW_DEVICE_SUB_KERNELS_H_
#define SFLOW_DEVICE_SUB_KERNELS_H_

//  SFLOW with subgrid bathymetry (A 237 1, sflow_subgrid.h) on a device: the semi-implicit step with its momentum on the
//  faces (sflow_momentum_SI: face_depth_sub, friction_sub, sub_velocity, sub_faces, cell_update_sub; sflow_subgrid::solve).
//  A fourth kernel text, included by sflow_device_si_kernels.h (sfl_par, the helpers and the eta solve are those before it).
//
//    sgs_xface, sgs_yface   flow area of the faces from the raster, friction with one energy slope, q^n
//    sgs_src                wind (on the wet share of a cell), air pressure, Coriolis force of the cells
//    sgs_xvel, sgs_yvel     velocities of the faces after the advection
//    sgs_xasm, sgs_yasm     q^E, the coefficients of the eta system (the mass flux dissipation A 231)
//    sgs_rows               the eta system linearised at the last iterate: V(eta) of the cells
//    sgs_count              cells whose volume the linearisation missed, dry cells
//    sgs_eta                eta^{n+1} from the conservative divergence, water of the cell, wet flags, largest level
//    sgs_xuf, sgs_yuf       velocities of the faces at the end of the step
//    sgs_struc              ... over a hydraulic structure (A 238 1)
//    sgs_cell               discharge and velocity of the cells
//
//  The tables of the raster (sflow_subgrid_table) of the cells, the x- and the y-faces: ti six numbers per cell or face -
//  where its levels start (two numbers, a float holds whole numbers to 2^24), their number, its lowest level relative to the
//  still water level (two numbers), the variance of the bed - and tv three numbers per level: z above the lowest one, the
//  shares and the shares times z up to it.
//
//  The level is the state, in two numbers as in the other steps.  The water V(eta) of a cell is not: its changes are formed
//  from the change of the level within the pieces of V, and the other way round, so that single precision carries a small
//  change of a deep cell.

#define SFL_DEVICE_SOURCE_SG(...)                                            \
    static const char *const sfl_sg_kernel_source = #__VA_ARGS__;            \
    namespace sfk32 { __VA_ARGS__ }                                          \
    namespace sfk64 { __VA_ARGS__ }

SFL_DEVICE_SOURCE_SG(

//  the level e, l above the lowest point of table entry c
SFL_INL sfr sgt_h(const device sfr *ti, int c, sfr e, sfr l)
{
    return (e - ti[6*c+3]) + (l - ti[6*c+4]);
}

SFL_INL int sgt_off(const device sfr *ti, int c)
{
    return 3*(int(ti[6*c])*4096 + int(ti[6*c+1]));
}

//  the last level at or below h, -1: none
SFL_INL int sgt_below(const device sfr *tv, int o, int n, sfr h)
{
    int a = -1, b = n;

    while(b-a>1)
    {
        const int m = (a+b)/2;
        if(tv[o+3*m]<=h)
        a = m;
        else
        b = m;
    }
    return a;
}

SFL_INL sfr sgt_volume(const device sfr *ti, const device sfr *tv, int c, sfr h)
{
    const int o = sgt_off(ti,c);
    const int m = sgt_below(tv,o,int(ti[6*c+2]),h);
    return m<0 ? 0.0f : tv[o+3*m+1]*h - tv[o+3*m+2];
}

SFL_INL sfr sgt_share(const device sfr *ti, const device sfr *tv, int c, sfr h)
{
    const int o = sgt_off(ti,c);
    const int m = sgt_below(tv,o,int(ti[6*c+2]),h);
    return m<0 ? 0.0f : tv[o+3*m+1];
}

SFL_INL sfr sgt_p53(sfr x)
{
    const sfr c = sfl_cbrt(x);
    return x*c*c;
}

SFL_INL sfr sgt_convey(const device sfr *ti, const device sfr *tv, int c, sfr h)
{
    const int o = sgt_off(ti,c), n = int(ti[6*c+2]);
    const sfr r = tv[o+3*(n-1)];

    if(h - r>3.0f*r)
    {
        const sfr d = h - tv[o+3*(n-1)+2];
        return sgt_p53(d)*(1.0f + (5.0f/sfr(9.0f))*ti[6*c+5]/(d*d));
    }

    sfr s = 0.0f, w0 = 0.0f;
    for(int k=0; k<n && tv[o+3*k]<h; ++k)
    {
        s += (tv[o+3*k+1] - w0)*sgt_p53(h - tv[o+3*k]);
        w0 = tv[o+3*k+1];
    }
    return s;
}

//  the volume function of the eta system (sflow_subgrid: Ve, Pe): below its lowest point a cell holds no water, with a small
//  slope P.sge.  Its change from h0 to h0 + d
SFL_INL sfr sgt_dvol(const sfl_par P, const device sfr *ti, const device sfr *tv, int c, sfr h0, sfr d)
{
    const int o = sgt_off(ti,c), n = int(ti[6*c+2]);
    const sfr h1 = h0 + d;
    const int m0 = sgt_below(tv,o,n,h0), m1 = sgt_below(tv,o,n,h1);

    if(m0<0 && m1<0)
    return P.sge*d;

    if(m0<0)
    return (tv[o+3*m1+1]*h1 - tv[o+3*m1+2]) - P.sge*h0;

    if(m1<0)
    return P.sge*h1 - (tv[o+3*m0+1]*h0 - tv[o+3*m0+2]);

    if(m0==m1)
    return tv[o+3*m0+1]*d;

    return tv[o+3*m1+1]*d + ((tv[o+3*m1+1] - tv[o+3*m0+1])*h0 - (tv[o+3*m1+2] - tv[o+3*m0+2]));
}

SFL_INL sfr sgt_slope(const sfl_par P, const device sfr *ti, const device sfr *tv, int c, sfr h)
{
    return sfl_max(sgt_share(ti,tv,c,h),P.sge);
}

//  the inverse: the change of the level above the lowest point h0 >= 0 for the change r of the water, piece by piece; left:
//  what is missing when the cell runs dry (<= 0)
struct sgt_lev {sfr d, left;};

SFL_INL sgt_lev sgt_dlevel(const device sfr *ti, const device sfr *tv, int c, sfr h0, sfr r)
{
    const int o = sgt_off(ti,c), n = int(ti[6*c+2]);
    int k = sgt_below(tv,o,n,h0);
    sgt_lev s;
    s.d = 0.0f;
    s.left = 0.0f;

    k = k<0 ? 0 : k;
    sfr h = h0;

    if(r>=0.0f)
    {
        while(k<n-1)
        {
            const sfr cap = tv[o+3*k+1]*(tv[o+3*(k+1)] - h);

            if(r<=cap)
            break;

            r -= cap;
            ++k;
            h = tv[o+3*k];
            s.d = h - h0;
        }
        s.d += r/tv[o+3*k+1];
        return s;
    }

    while(k>=0)
    {
        const sfr cap = tv[o+3*k+1]*(h - tv[o+3*k]);

        if(-r<=cap)
        {
            s.d += r/tv[o+3*k+1];
            return s;
        }

        r += cap;
        h = tv[o+3*k];
        s.d = h - h0;
        --k;
    }

    s.left = r;
    return s;
}

//  1/(1 + dt gamma) of a face (sflow_momentum_SI::sub_alpha): km the roughness height, A the flow area, C the conveyance times n,
//  cv [1/m] what the plants add (A 239 1)
SFL_INL sfr sgs_alpha(const sfl_par P, sfr km, sfr A, sfr C, sfr u, sfr grad, sfr v, sfr cv)
{
    const sfr r = C>0.0f ? A/C : 0.0f;
    const sfr k = P.dt*(P.g*sfl_cbrt(km)/400.0f)*r*r + P.dt*cv;
    const sfr w = sfl_abs(u - P.dt*P.g*grad);
    sfr s = k>1.0e-12f ? 2.0f*w/(1.0f + sfl_sqrt(1.0f + 4.0f*k*w)) : w;

    for(int q=0; q<4; ++q)
    s = 0.5f*(s + w/(1.0f + k*sfl_sqrt(s*s + v*v)));

    return 1.0f/(1.0f + k*sfl_sqrt(s*s + v*v));
}

//  one face, direction x (st = nj) or y (st = 1): q the lower cell (sflow_momentum_SI::face_depth_sub, ::friction_sub)
SFL_INL void sgs_face(const sfl_par P, int q, int st, sfr dp,
                      const device sfr *eta, const device sfr *el, const device sfl_u8 *fl,
                      const device sfr *fi, const device sfr *fv, const device sfr *ci, const device sfr *ks,
                      const device sfr *uf, const device sfr *T, const device sfr *mh,
                      device sfr *qf, device sfr *hf, device sfr *alf, device sfr *qfn)
{
    const int qr = q + st;
    sfr H = 0.0f, al = 1.0f;

    if(int(fl[q])==1 && int(fl[qr])==1)
    {
        const sfr h1 = sgt_h(fi,q,eta[q],el[q]), h2 = sgt_h(fi,q,eta[qr],el[qr]);
        const int first = (P.first==0 && sfl_abs(qf[q])>P.sgq) ? (qf[q]>0.0f ? 1 : 0) : (sis_de(eta,el,q,qr)>=0.0f ? 1 : 0);
        const int qu = first==1 ? q : qr;
        const sfr hu = first==1 ? h1 : h2;
        const int both = sfl_min(h1,h2)>0.0f ? 1 : 0;
        const sfr hm = 0.5f*(h1 + h2);

        if(hu>P.a244 && sgt_h(ci,qu,eta[qu],el[qu])>(sfr(101.0f)/sfr(100.0f))*P.a244)
        H = sgt_volume(fi,fv,q,both==1 ? hm : hu);

        if(P.fric!=0 && H>0.0f)
        {
            const sfr km = 0.5f*(ks[2*q] + ks[2*qr]), he = both==1 ? hm : sfl_max(h1,h2);
            sfr cv = 0.0f;

            //  vegetation: with the mean depth of the wet part of the face (sflow_momentum_SI::friction_sub)
            if(P.vg>0)
            {
                const sfr h = H/sfl_max(sgt_share(fi,fv,q,he),sfr(1.0f)/sfr(1000.0f));
                const sfr cb = P.g*sfl_cbrt(km)/(400.0f*sfl_cbrt(h));
                cv = (sfl_veg_face(P,ks,q,qr,cb,h) - cb)/h;
            }

            al = sgs_alpha(P,km,H,sgt_convey(fi,fv,q,he),uf[q],sis_de(eta,el,qr,q)/dp,0.5f*(T[q] + T[qr]),cv);
        }
    }

    //  first step: the discharge from the cells
    const sfr qq = P.first!=0 ? (H>0.0f ? 0.5f*(mh[q] + mh[qr]) : 0.0f) : qf[q];

    hf[q] = H;
    alf[q] = al;
    qf[q] = qq;
    qfn[q] = H>0.0f ? qq : 0.0f;
}

SFL_INL void sgs_xface(const sfl_par P, int j, int gi,
                       const device sfr *eta, const device sfr *el, const device sfl_u8 *fl,
                       const device sfr *fi, const device sfr *fv, const device sfr *ci, const device sfr *ks,
                       const device sfr *uf, const device sfr *T, const device sfr *mh,
                       device sfr *qf, device sfr *hf, device sfr *alf, device sfr *qfn,
                       const device sfr *dpx, const device sfr *ed, device sfr *t1, device sfr *t2, device sfr *t3)
{
    const int i = gi-1;
    const int q = sfl_q(i,j,P.nj);

    if(i>=0 && i<P.nx-1)
    sgs_face(P,q,P.nj,dpx[i+3],eta,el,fl,fi,fv,ci,ks,uf,T,mh,qf,hf,alf,qfn);
    else
    sis_face_e(q,ed,P.ny,i<0 ? 0 : 1,j,qf,t1,hf,alf,t2,t3,qfn);
}

SFL_INL void sgs_yface(const sfl_par P, int gj, int i,
                       const device sfr *eta, const device sfr *el, const device sfl_u8 *fl,
                       const device sfr *fi, const device sfr *fv, const device sfr *ci, const device sfr *ks,
                       const device sfr *uf, const device sfr *T, const device sfr *mh,
                       device sfr *qf, device sfr *hf, device sfr *alf, device sfr *qfn,
                       const device sfr *dpy, const device sfr *ed, device sfr *t1, device sfr *t2, device sfr *t3)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);

    if(j>=0 && j<P.ny-1)
    sgs_face(P,q,1,dpy[j+3],eta,el,fl,fi,fv,ci,ks,uf,T,mh,qf,hf,alf,qfn);
    else
    sis_face_e(q,ed,P.nx,j<0 ? 0 : 1,i,qf,t1,hf,alf,t2,t3,qfn);
}

//  the sources of the cells (met_forcing::source_sflow with the wet share)
SFL_INL void sgs_src(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfl_u8 *wet,
                     const device sfr *uh, const device sfr *vh, const device sfr *fc, const device sfr *wl,
                     const device sfr *owe, const device sfr *ci, const device sfr *cv, device sfr *fsx, device sfr *fsy)
{
    const int q = sfl_q(i,j,P.nj);
    const int w = int(wet[q]);
    sfr sx = 0.0f, sy = 0.0f;

    if((P.mw & 13)!=0 && w==1)
    {
        const sfr s = sgt_share(ci,cv,q,sgt_h(ci,q,eta[q],el[q]));
        sx += s*fc[5*q+1];
        sy += s*fc[5*q+2];
    }
    if((P.mw & 2)!=0 && w==1)
    {
        sx -= (wl[q] + owe[q])*fc[5*q+3];
        sy -= (wl[q] + owe[q])*fc[5*q+4];
    }
    if(P.cor!=0 && w==1)
    {
        sx += fc[5*q]*vh[q];
        sy -= fc[5*q]*uh[q];
    }

    fsx[q] = sx;
    fsy[q] = sy;
}

//  a discharge into the control volume of a face (sflow_momentum_SI::sub_velocity): a the sum of the weights times the
//  velocities, d the sum of the weights
struct sgs_ad {sfr a, d;};

SFL_INL sgs_ad sgs_in(sgs_ad s, sfr u, sfr q, sfr un, int open, sfr c, sfr en)
{
    if(open==0)
    return s;

    //  en > 0: along the flow. Where it speeds up at least the rate of the energy head, (u_in + u)/2 dt/dx
    const sfr w = ((q>0.0f && un*u>=0.0f && sfl_abs(u)>sfl_abs(un)) ? sfl_max(q,0.5f*sfl_abs(u + un)*en) : sfl_max(q,0.0f)) + c;
    s.a += w*un;
    s.d += w;
    return s;
}

//  the velocity of face q after the advection; tt: the step to the next face across; dp the distance of its two cells, dt1
//  the width of the cells across; qn, qt the discharges of t^n of its direction and of the other one
SFL_INL sfr sgs_vel(const sfl_par P, int q, int st, int tt, sfr dp, sfr dw, const device sfr *uf, const device sfr *hf,
                    const device sfr *qn, const device sfr *qt, const device sfr *wl, const device sfr *owe,
                    const device sfl_u8 *fl, const device sfr *nut)
{
    if(hf[q]<=0.0f)
    return 0.0f;

    const int qr = q + st;
    const sfr u = uf[q];
    const sfr v = 1.0f/sfl_max(0.5f*((wl[q] + owe[q]) + (wl[qr] + owe[qr])),1.0e-6f);
    const sfr rn = P.dt/dp*v, rt = P.dt/dw*v;
    //  the molecular viscosity and that of the turbulence model (A 260)
    const sfr nu = P.nu + (P.tu!=0 ? 0.5f*(nut[q] + nut[qr]) : 0.0f);
    const sfr cn = P.dt*nu/(dp*dp), ct = P.dt*nu/(dw*dw), en = P.dt/dp;
    sgs_ad s;
    s.a = u;
    s.d = 1.0f;

    s = sgs_in(s,u, rn*0.5f*(qn[q-st] + qn[q]),uf[q-st],sfl_abs(qn[q-st])>0.0f ? 1 : 0,cn,en);
    s = sgs_in(s,u,-rn*0.5f*(qn[q] + qn[q+st]),uf[q+st],sfl_abs(qn[q+st])>0.0f ? 1 : 0,cn,en);
    s = sgs_in(s,u, rt*0.5f*(qt[q-tt] + qt[q+st-tt]),uf[q-tt],(hf[q-tt]>0.0f && int(fl[q-tt])==1) ? 1 : 0,ct,0.0f);
    s = sgs_in(s,u,-rt*0.5f*(qt[q] + qt[q+st]),uf[q+tt],(hf[q+tt]>0.0f && int(fl[q+tt])==1) ? 1 : 0,ct,0.0f);

    return s.a/s.d;
}

SFL_INL void sgs_xvel(const sfl_par P, int j, int i, const device sfr *uf, const device sfr *hx, const device sfr *qx,
                      const device sfr *qy, const device sfr *wl, const device sfr *owe, const device sfl_u8 *fl,
                      const device sfr *dpx, const device sfr *rdy, device sfr *us, const device sfr *nut)
{
    const int q = sfl_q(i,j,P.nj);
    us[q] = i<P.nx-1 ? sgs_vel(P,q,P.nj,1,dpx[i+3],1.0f/rdy[j+3],uf,hx,qx,qy,wl,owe,fl,nut) : 0.0f;
}

SFL_INL void sgs_yvel(const sfl_par P, int j, int i, const device sfr *vf, const device sfr *hy, const device sfr *qy,
                      const device sfr *qx, const device sfr *wl, const device sfr *owe, const device sfl_u8 *fl,
                      const device sfr *dpy, const device sfr *rdx, device sfr *vs, const device sfr *nut)
{
    const int q = sfl_q(i,j,P.nj);
    vs[q] = j<P.ny-1 ? sgs_vel(P,q,1,P.nj,dpy[j+3],1.0f/rdx[i+3],vf,hy,qy,qx,wl,owe,fl,nut) : 0.0f;
}

//  the mass flux dissipation of a face (sis_diss) with the step of the ground the water runs over
SFL_INL sis_kj sgs_diss(const sfl_par P, int q, int st, sfr H, sfr dl, sfr dp, sfr dr, sfr cl, sfr cr,
                        const device sfr *eta, const device sfr *el, const device sfr *qn, const device sfr *dep,
                        const device sfr *wl, const device sfl_u8 *wet, const device sfl_u8 *fl,
                        const device sfr *fi, const device sfr *ci)
{
    sis_kj r;
    r.k = r.j = 0.0f;

    if(P.adis<=0.0f || H<=P.a244)
    return r;

    const sfr u = sfl_abs(qn[q])/H, c = sfl_sqrt(P.g*H);
    const sfr fr = u/c;

    if(fr<=0.5f)
    return r;

    const int qm = q-st, qr = q+st, qp = q+2*st;
    const sfr hd = 10.0f*P.a244;

    if(int(wet[q])!=1 || int(wet[qr])!=1 || wl[q]<=hd || wl[qr]<=hd)
    return r;

    sfr sd = sfl_abs(dep[q] - dep[qr])/sfl_min(wl[q],wl[qr]);
    const sfr h1 = sfl_min(sgt_h(fi,q,eta[q],el[q]),sgt_h(fi,q,eta[qr],el[qr]));

    if(h1<=0.0f)
    return r;

    //  the lowest points of the cells below that of the face
    const sfr z1 = (ci[6*q+3] - fi[6*q+3]) + (ci[6*q+4] - fi[6*q+4]), z2 = (ci[6*qr+3] - fi[6*q+3]) + (ci[6*qr+4] - fi[6*q+4]);
    sd = sfl_max(sd,sfl_max(-sfl_min(z1,z2),sfl_abs(z1 - z2))/h1);

    const sfr wd = sfl_max(sfl_min(2.0f - 2.0f*sd,1.0f),0.0f);

    if(wd<=0.0f)
    return r;

    const int om = (int(fl[qm])==1 && int(wet[qm])==1 && wl[qm]>hd) ? 1 : 0;
    const int op = (int(fl[qp])==1 && int(wet[qp])==1 && wl[qp]>hd) ? 1 : 0;
    const sfr em = sis_de(eta,el,qm,q), er = sis_de(eta,el,qr,q), ep = sis_de(eta,el,qp,q);
    const sfr sl = int(fl[qm])==1 ? sis_slope(em,0.0f,er,dl,dp,om,1) : er/dp;
    const sfr sr = int(fl[qp])==1 ? sis_slope(0.0f,er,ep,dp,dr,1,op) : er/dp;

    r.j = 0.5f*(sl*cl + sr*cr);
    r.k = P.adis*0.5f*(u + c)*dp*sfl_min((fr - 0.5f)/0.5f,1.0f)*wd;

    return r;
}

//  one face of the eta system; k: the coefficient of the dissipation over the distance of the cells, kj: its difference of eta
SFL_INL void sgs_asm(const sfl_par P, int q, int st, sfr len, sfr dl, sfr dp, sfr dr, sfr cl, sfr cr,
                     const device sfr *eta, const device sfr *el, const device sfr *us, const device sfr *fs, const device sfr *hf,
                     const device sfr *alf, const device sfr *qn, const device sfr *dep, const device sfr *wl,
                     const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *fi, const device sfr *ci,
                     device sfr *qe, device sfr *af, device sfr *as, device sfr *k, device sfr *kj)
{
    const int qr = q + st;
    const sfr H = hf[q];
    sfr e = 0.0f, a = 0.0f, kk = 0.0f, jj = 0.0f;

    if(H>0.0f)
    {
        const sfr g = sis_de(eta,el,qr,q)/dp;
        const sis_kj K = sgs_diss(P,q,st,H,dl,dp,dr,cl,cr,eta,el,qn,dep,wl,wet,fl,fi,ci);

        kk = K.k/dp;
        jj = K.j;
        e = alf[q]*(H*us[q] + 0.5f*P.dt*(fs[q] + fs[qr]) - P.dt*P.g*H*(1.0f - P.th)*g) + kk*jj;
        a = P.th*P.dt*(P.g*P.th*P.dt*alf[q]*H + K.k)/dp;
    }

    qe[q] = e;
    af[q] = a;
    as[q] = a*len;
    k[q] = kk;
    kj[q] = jj;
}

//  the face of an edge (sis_asm_e): s = 1 at the lower edge, qc its cell, qi the next face inside, w the width of the cell;
//  a level: the velocity after the advection from the next face inside (sflow_momentum_SI::sub_edge)
SFL_INL void sgs_asm_e(const sfl_par P, int q, int qc, int qi, sfr s, sfr w, const device sfr *ed, int n, int side, int c,
                       const device sfr *uf, const device sfr *q0, const device sfr *wl, const device sfr *owe,
                       device sfr *qe, device sfr *af, device sfr *as, device sfr *k, device sfr *kj)
{
    const int t = int(sis_ed(ed,n,side,0,c));
    const sfr H = sis_ed(ed,n,side,4,c), al = sis_ed(ed,n,side,5,c), g = sis_ed(ed,n,side,6,c);
    sfr e = 0.0f, a = 0.0f;

    if(t==3 && H>0.0f)
    {
        const sfr r = sfl_max(-s*0.5f*(q0[q] + q0[qi]),0.0f)*P.dt/(0.5f*w*sfl_max(wl[qc] + owe[qc],1.0e-6f));
        const sfr u = (uf[q] + r*uf[qi])/(1.0f + r);

        e = al*(H*u - P.dt*P.g*H*(1.0f - P.th)*g);
        a = P.th*P.dt*P.g*P.th*P.dt*al*H*sis_ed(ed,n,side,8,c);
    }

    e = t==4 ? s*sis_ed(ed,n,side,3,c) : e;
    e = (t==1 || t==2) ? s*sis_ed(ed,n,side,1,c) : e;

    qe[q] = e;
    af[q] = a;
    as[q] = 0.0f;
    k[q] = 0.0f;
    kj[q] = 0.0f;
}

SFL_INL void sgs_xasm(const sfl_par P, int j, int gi,
                      const device sfr *eta, const device sfr *el, const device sfr *us, const device sfr *fsx, const device sfr *hx,
                      const device sfr *alx, const device sfr *qxn, const device sfr *dep, const device sfr *wl,
                      const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *fi, const device sfr *ci,
                      device sfr *qxe, device sfr *ax, device sfr *axs, device sfr *kx, device sfr *kjx,
                      const device sfr *rdx, const device sfr *rdy, const device sfr *dpx, const device sfr *ed,
                      const device sfr *uf, const device sfr *qx, const device sfr *owe)
{
    const int i = gi-1;
    const int q = sfl_q(i,j,P.nj);

    if(i>=0 && i<P.nx-1)
    sgs_asm(P,q,P.nj,1.0f/rdy[j+3],dpx[i+2],dpx[i+3],dpx[i+4],1.0f/rdx[i+3],1.0f/rdx[i+4],eta,el,us,fsx,hx,alx,qxn,dep,wl,wet,fl,
            fi,ci,qxe,ax,axs,kx,kjx);
    else
    sgs_asm_e(P,q,i<0 ? q+P.nj : q,i<0 ? q+P.nj : q-P.nj,i<0 ? 1.0f : -1.0f,1.0f/rdx[i<0 ? 3 : i+3],ed,P.ny,i<0 ? 0 : 1,j,
              uf,qx,wl,owe,qxe,ax,axs,kx,kjx);
}

SFL_INL void sgs_yasm(const sfl_par P, int gj, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *vs, const device sfr *fsy, const device sfr *hy,
                      const device sfr *aly, const device sfr *qyn, const device sfr *dep, const device sfr *wl,
                      const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *fi, const device sfr *ci,
                      device sfr *qye, device sfr *ay, device sfr *ays, device sfr *ky, device sfr *kjy,
                      const device sfr *rdx, const device sfr *rdy, const device sfr *dpy, const device sfr *ed,
                      const device sfr *vf, const device sfr *qy, const device sfr *owe)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);

    if(j>=0 && j<P.ny-1)
    sgs_asm(P,q,1,1.0f/rdx[i+3],dpy[j+2],dpy[j+3],dpy[j+4],1.0f/rdy[j+3],1.0f/rdy[j+4],eta,el,vs,fsy,hy,aly,qyn,dep,wl,wet,fl,
            fi,ci,qye,ay,ays,ky,kjy);
    else
    sgs_asm_e(P,q,j<0 ? q+1 : q,j<0 ? q+1 : q-1,j<0 ? 1.0f : -1.0f,1.0f/rdy[j<0 ? 3 : j+3],ed,P.nx,j<0 ? 0 : 1,i,
              vf,qy,wl,owe,qye,ay,ays,ky,kjy);
}

//  the eta system of a cell at the iterate d of the increment of the level (sflow_subgrid::rows, Casulli 2009):
//      area (V(eta0 + d) - V(eta0)) + bd d - sum a (d_nb - d) = r1 + area owe
//  with r1, bd of sis_rhs; its row for the change of d: rr = area V'(eta0 + d) + bd and the residual r at d
SFL_INL void sgs_rows(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el,
                      const device sfr *r1, const device sfr *bd, const device sfr *owe,
                      device sfr *pe, device sfr *dk, const device sfr *d, const device sfr *ax, const device sfr *ay,
                      device sfr *r, device sfr *rr, const device sfr *rdx, const device sfr *rdy,
                      const device sfr *ci, const device sfr *cv, const device sfl_u8 *fl)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(int(fl[q])!=1)
    {
        r[q] = 0.0f;
        rr[q] = 1.0f;
        pe[q] = 1.0f;
        dk[q] = 0.0f;
        return;
    }

    const sfr area = 1.0f/(rdx[i+3]*rdy[j+3]);
    const sfr h0 = sgt_h(ci,q,eta[q],el[q]);
    const sfr p = sgt_slope(P,ci,cv,q,h0 + d[q]);
    const sfr ad = (bd[q] + ax[q] + ax[q-nj] + ay[q] + ay[q-1])*d[q] - ax[q]*d[q+nj] - ax[q-nj]*d[q-nj] - ay[q]*d[q+1] - ay[q-1]*d[q-1];

    r[q] = (r1[q] + area*owe[q]) - area*sgt_dvol(P,ci,cv,q,h0,d[q]) - ad;
    rr[q] = area*p + bd[q];
    pe[q] = p;
    dk[q] = d[q];
}

//  P.nb blocks of 64 cells per row: the cells whose volume the rows missed by more than 1e-6 m (sflow_subgrid::change), those
//  without water
SFL_INL void sgs_count(const sfl_par P, int jb, int i, const device sfr *eta, const device sfr *el, const device sfr *pe,
                       const device sfr *dk, const device sfr *d, const device sfr *ci, const device sfr *cv, const device sfl_u8 *fl,
                       device sfr *part, device sfr *part2)
{
    const int j0 = 64*jb;
    const int j1 = j0+64<P.ny ? j0+64 : P.ny;
    const int q0 = sfl_q(i,0,P.nj);
    sfr s = 0.0f, t = 0.0f;

    for(int j=j0; j<j1; ++j)
    {
        const int q = q0 + j;

        if(int(fl[q])==1)
        {
            const sfr h0 = sgt_h(ci,q,eta[q],el[q]);
            const sfr dd = d[q] - dk[q];
            const sfr e = sfl_abs(sgt_dvol(P,ci,cv,q,h0 + dk[q],dd) - pe[q]*dd);

            s += e>=1.0e-6f ? 1.0f : 0.0f;
            t += h0 + d[q]<=0.0f ? 1.0f : 0.0f;
        }
    }

    part[i*P.nb + jb] = s;
    part2[i*P.nb + jb] = t;
}

//  the end of the step: the water of the cell from the discharges, its level (sflow_momentum_SI::eta_update); what a drained
//  cell owes goes into its next step.  wl: the water V(eta), dpe: wl - eta (the depth of the kernels that take one), em: the
//  largest level of the run
SFL_INL void sgs_eta(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el,
                     const device sfr *qx, const device sfr *qy, const device sfr *qxn, const device sfr *qyn,
                     device sfr *etao, device sfr *elo, device sfr *deta, const device sfr *rdx, const device sfr *rdy,
                     const device sfr *stq, device sfr *owe, device sfr *wl, device sfr *dpe, device sfr *em,
                     const device sfr *ci, const device sfr *cv, const device sfl_u8 *fl, device sfl_u8 *w0, device sfl_u8 *w1,
                     const device sfr *hsr)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(int(fl[q])!=1)
    {
        etao[q] = eta[q];
        elo[q] = el[q];
        w0[q] = sfl_u8(0);
        w1[q] = sfl_u8(0);
        return;
    }

    const sfr d1 = (qx[q] - qx[q-nj])*rdx[i+3] + (qy[q] - qy[q-1])*rdy[j+3];
    const sfr d0 = (qxn[q] - qxn[q-nj])*rdx[i+3] + (qyn[q] - qyn[q-1])*rdy[j+3];
    sfr inc = owe[q] - P.dt*(P.th*d1 + (1.0f - P.th)*d0);
    inc = P.nst>0 ? inc + P.dt*stq[q] : inc;
    //  REEF3D::HYDRO: rain and sources
    inc = P.hyd!=0 ? inc + P.dt*sfl_hsrc(P,hsr,q) : inc;

    const sfr h0 = sfl_max(sgt_h(ci,q,eta[q],el[q]),0.0f);
    const sgt_lev s = sgt_dlevel(ci,cv,q,h0,inc);
    const sfr a = eta[q];
    const sfr t = a + s.d;
    const sfr bb = t - a;
    const sfr e = (a - (t - bb)) + (s.d - bb);
    const int dry = (s.left<0.0f || h0 + s.d<=0.0f) ? 1 : 0;
    const sfr lo = (P.mode&2)!=0 ? el[q] + e : 0.0f;
    const sfr so = dry==1 ? ci[6*q+3] : t;
    const sfr lq = dry==1 ? ci[6*q+4] : lo;
    const sfr h = dry==1 ? 0.0f : sgt_h(ci,q,so,lq);
    const sfr v = sgt_volume(ci,cv,q,h);
    const int w = (dry==0 && h>P.hop) ? 1 : 0;

    etao[q] = so;
    elo[q] = lq;
    deta[q] = (so - a) + (lq - el[q]);
    owe[q] = s.left;
    wl[q] = v;
    dpe[q] = (v - so) - lq;
    //  (with the losses of REEF3D::HYDRO after them, sfl_hsink)
    em[q] = (w==1 && P.hsg!=2) ? sfl_max(em[q],so + lq) : em[q];
    w0[q] = sfl_u8(w);
    w1[q] = sfl_u8(w);
}

//  the velocity of a face at the end of the step (sflow_momentum_SI::sub_faces) without the mass flux of the dissipation (kj:
//  in its difference of eta, out this flux); films: at most the velocity of the head between the cells or the one it had
SFL_INL void sgs_uf(const sfl_par P, int q, int st, const device sfr *qf, const device sfr *hf, const device sfr *k, device sfr *kj,
                    const device sfr *d, const device sfr *eta, const device sfr *el, const device sfr *en, const device sfr *ln,
                    device sfr *uf, const device sfr *us)
{
    const int qr = q + st;
    const sfr H = hf[q];
    sfr u = 0.0f, m = 0.0f;

    if(H>0.0f)
    {
        m = k[q]>0.0f ? k[q]*(kj[q] - (sis_de(eta,el,qr,q) + (d[qr] - d[q]))) : 0.0f;
        u = (qf[q] - m)/H;

        if(P.first==0 && H<=P.a232)
        {
            const sfr de = sfl_max(sfl_abs(sis_de(en,ln,qr,q)),sfl_abs(sis_de(eta,el,qr,q)));
            const sfr um = sfl_max(sfl_abs(us[q]),sfl_sqrt(2.0f*P.g*de));
            u = sfl_max(-um,sfl_min(um,u));
        }
    }

    uf[q] = u;
    kj[q] = m;
}

//  ... of an open edge: over its area at the level of the cell; inflow over at least the area of its level
SFL_INL void sgs_uf_e(const sfl_par P, int q, int qc, sfr s, const device sfr *ed, int n, int side, int c, const device sfr *qf,
                      const device sfr *hf, device sfr *kj, const device sfr *en, const device sfr *ln, device sfr *uf,
                      const device sfr *fi, const device sfr *fv)
{
    const int t = int(sis_ed(ed,n,side,0,c));

    kj[q] = 0.0f;

    if(t>0 && t<8)
    {
        sfr A = sgt_volume(fi,fv,q,sgt_h(fi,q,en[qc],ln[qc]));
        A = s*qf[q]>0.0f ? sfl_max(A,hf[q]) : A;
        uf[q] = A>P.a244 ? qf[q]/A : 0.0f;
    }
}

SFL_INL void sgs_xuf(const sfl_par P, int j, int gi, const device sfr *qx, const device sfr *hx, const device sfr *kx, device sfr *kjx,
                     const device sfr *d, const device sfr *eta, const device sfr *el, const device sfr *en, const device sfr *ln,
                     device sfr *uf, const device sfr *us, const device sfr *ed, const device sfr *fi, const device sfr *fv)
{
    const int i = gi-1;
    const int q = sfl_q(i,j,P.nj);

    if(i>=0 && i<P.nx-1)
    sgs_uf(P,q,P.nj,qx,hx,kx,kjx,d,eta,el,en,ln,uf,us);
    else
    sgs_uf_e(P,q,i<0 ? q+P.nj : q,i<0 ? 1.0f : -1.0f,ed,P.ny,i<0 ? 0 : 1,j,qx,hx,kjx,en,ln,uf,fi,fv);
}

SFL_INL void sgs_yuf(const sfl_par P, int gj, int i, const device sfr *qy, const device sfr *hy, const device sfr *ky, device sfr *kjy,
                     const device sfr *d, const device sfr *eta, const device sfr *el, const device sfr *en, const device sfr *ln,
                     device sfr *vf, const device sfr *vs, const device sfr *ed, const device sfr *fi, const device sfr *fv)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);

    if(j>=0 && j<P.ny-1)
    sgs_uf(P,q,1,qy,hy,ky,kjy,d,eta,el,en,ln,vf,vs);
    else
    sgs_uf_e(P,q,j<0 ? q+1 : q,j<0 ? 1.0f : -1.0f,ed,P.nx,j<0 ? 0 : 1,i,qy,hy,kjy,en,ln,vf,fi,fv);
}

//  ... over a hydraulic structure: the one the water has in the cell it comes from, over the section below the level there
SFL_INL void sgs_struc(const sfl_par P, int k, const device sfr *stf, const device sfr *qx, const device sfr *qy,
                       const device sfr *en, const device sfr *ln, const device sfr *xi, const device sfr *xv,
                       const device sfr *yi, const device sfr *yv, device sfr *uf, device sfr *vf)
{
    if(stf[5*k+3]>0.5f)
    {
        const int q = sfl_q(int(stf[5*k]),int(stf[5*k+1]),P.nj);

        if(stf[5*k+2]<0.5f)
        {
            const int qu = qx[q]>=0.0f ? q : q+P.nj;
            const sfr A = sgt_volume(xi,xv,q,sgt_h(xi,q,en[qu],ln[qu]));
            uf[q] = A>P.a244 ? qx[q]/A : 0.0f;
        }
        else
        {
            const int qu = qy[q]>=0.0f ? q : q+1;
            const sfr A = sgt_volume(yi,yv,q,sgt_h(yi,q,en[qu],ln[qu]));
            vf[q] = A>P.a244 ? qy[q]/A : 0.0f;
        }
    }
}

//  the discharge of a cell: the mean of its faces; its velocity: that discharge over the mean of their areas, without the mass
//  flux of the dissipation (sflow_momentum_SI::cell_update_sub)
SFL_INL sfr sgs_ar(sfr m, sfr u, sfr H)
{
    return sfl_abs(u)>1.0e-12f ? m/u : H;
}

SFL_INL void sgs_cell(const sfl_par P, int j, int i, const device sfl_u8 *wet, const device sfr *qx, const device sfr *qy,
                      const device sfr *kjx, const device sfr *kjy, const device sfr *uf, const device sfr *vf,
                      const device sfr *hx, const device sfr *hy, device sfr *uh, device sfr *vh, device sfr *U, device sfr *V)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    sfr a = 0.0f, b = 0.0f, u = 0.0f, v = 0.0f;

    if(int(wet[q])==1)
    {
        const sfr m1 = qx[q-nj] - kjx[q-nj], m2 = qx[q] - kjx[q], n1 = qy[q-1] - kjy[q-1], n2 = qy[q] - kjy[q];
        const sfr A = sgs_ar(m1,uf[q-nj],hx[q-nj]) + sgs_ar(m2,uf[q],hx[q]);
        const sfr B = sgs_ar(n1,vf[q-1],hy[q-1]) + sgs_ar(n2,vf[q],hy[q]);

        a = 0.5f*(qx[q-nj] + qx[q]);
        b = 0.5f*(qy[q-1] + qy[q]);
        u = A>0.0f ? (m1 + m2)/A : 0.0f;
        v = B>0.0f ? (n1 + n2)/B : 0.0f;
    }

    uh[q] = a;
    vh[q] = b;
    U[q] = u;
    V[q] = v;
}

//  ------------------------------------------------------------------------------------------------------------------
//  REEF3D::HYDRO (sflow_device_hydro.cpp; hydro_sflow::grid_sinks): evaporation, infiltration and abstraction after the
//  continuity of the step, limited to the water above the film.  hyp: 11 numbers per cell, 0 the infiltration rate R 31 or
//  the conductivity of Green-Ampt [m/s], 1 psi dtheta [m], 2 the sealed fraction, 3 and 4 the cumulative infiltration of the
//  soil [m] in two numbers, 5 and 6 the cumulative evaporation, 7 the abstraction rate [m/s], 8 and 9 its sum, 10 the rain
//  rate without the uniform one [m/s]

//  v[k] + x, the round-off in v[k+1]
SFL_INL void sfl_hacc(device sfr *v, int k, sfr x)
{
    const sfr a = v[k], y = x + v[k+1];
    const sfr s = a + y;
    const sfr bb = s - a;
    v[k+1] = (a - (s - bb)) + (y - bb);
    v[k] = s;
}

//  Green-Ampt: the potential infiltration x of the step from the cumulative infiltration F (hydro_sflow::ga_step): with
//  s = F + R, R = psi dtheta, x = s u the root of F u + R (u - ln(1 + u)) = K dt, which stays accurate in single precision
//  for small steps (u - ln(1 + u) by its series); Newton from above, the function is convex
SFL_INL sfr sfl_hga(sfr F, sfr R, sfr K)
{
    if(K<=0.0f)
    return 0.0f;

    if(R<=0.0f)
    return K;

    const sfr s = F + R;
    sfr u = (2.0f*K + 2.0f*sfl_sqrt(2.0f*R*K))/s;

    for(int it=0; it<40; ++it)
    {
        sfr p;

        if(u<0.2f)
        {
            sfr t = 0.0f;
            for(int n=24; n>=2; --n)
            t = (n%2==0 ? 1.0f : -1.0f)/sfr(n) + u*t;
            p = u*u*t;
        }
        else
        p = u - sfl_log(1.0f + u);

        const sfr un = u - (F*u + R*p - K)/(F + R*u/(1.0f + u));

        if(!(un<u) || !(un>0.0f))
        break;

        u = un;
    }

    return s*u;
}

//  ... one cell of the fluid
SFL_INL void sfl_hloss(const sfl_par P, int q, device sfr *eta, device sfr *el, const device sfr *dep,
                       device sfr *hyp, device sfr *wl, device sfr *dpe, const device sfr *ci, const device sfr *cv)
{
    const int o = 11*q;


    //  subgrid bathymetry (A 237 1): the water per cell area, only the share pw of the cell is under water
    const sfr h = P.hsg!=0 ? sfl_max(sgt_h(ci,q,eta[q],el[q]),0.0f) : 0.0f;
    const sfr pw = P.hsg!=0 ? sgt_share(ci,cv,q,h) : 1.0f;
    const sfr avail = (P.hsg!=0 ? wl[q] : sfl_wl(eta[q],el[q],dep[q])) - P.a244*pw;

    if(avail<=0.0f)
    return;

    const sfr rd = (P.hrr + hyp[o+10])*P.dt;
    const sfr e = P.hev*P.dt*pw;
    const sfr fs = P.inf==1 ? hyp[o]*P.dt : (P.inf==2 ? sfl_hga(hyp[o+3] + hyp[o+4],hyp[o+1],hyp[o]*P.dt) : 0.0f);
    //  the dry share takes the rain that falls on it, up to the same infiltration
    const sfr fm = P.hsg!=0 ? pw*fs + (1.0f - pw)*sfl_min(fs,rd) : fs;
    const sfr f = (1.0f - hyp[o+2])*fm;
    const sfr a = hyp[o+7]*P.dt;
    const sfr tot = e + f + a;

    if(tot<=0.0f)
    return;

    const sfr take = sfl_min(tot,avail);
    const sfr s = take/tot;
    const sfr dh = P.hsg!=0 ? sgt_dlevel(ci,cv,q,h,-take).d : -take;

    //  the level in two numbers
    const sfr b = eta[q];
    const sfr t = b + dh;
    const sfr bb = t - b;
    const sfr r = (b - (t - bb)) + (dh - bb);

    eta[q] = t;
    el[q] = (P.mode&2)!=0 ? el[q] + r : 0.0f;

    if(P.hsg!=0)
    {
        const sfr v = sgt_volume(ci,cv,q,sgt_h(ci,q,eta[q],el[q]));
        wl[q] = v;
        dpe[q] = (v - eta[q]) - el[q];
    }

    sfl_hacc(hyp,o+3,fm*s);
    sfl_hacc(hyp,o+5,e*s);
    sfl_hacc(hyp,o+8,a*s);
}

SFL_INL void sfl_hsink(const sfl_par P, int j, int i, device sfr *eta, device sfr *el, const device sfr *dep,
                       const device sfr *hsr, device sfr *hyp, device sfr *wl, device sfr *dpe,
                       const device sfr *ci, const device sfr *cv, device sfr *em, device sfl_u8 *wt,
                       device sfr *uh, device sfr *vh, device sfr *U, device sfr *V, device sfr *us, device sfr *vs)
{
    const int q = sfl_q(i,j,P.nj);

    if(hsr[2*q]<0.5f)
    return;

    //  subgrid bathymetry: the velocities before the losses, for the face velocities of the outputs (sflow_device::faces_before)
    if(P.hsg!=0)
    {
        us[q] = U[q];
        vs[q] = V[q];
    }

    sfl_hloss(P,q,eta,el,dep,hyp,wl,dpe,ci,cv);

    //  subgrid bathymetry: the wet flag and the largest level with the water that is left, no velocity where none is left
    //  (sflow_eta::depth_update)
    if(P.hsg!=0)
    {
        const int w = sgt_h(ci,q,eta[q],el[q])>P.hop ? 1 : 0;
        em[q] = w==1 ? sfl_max(em[q],eta[q] + el[q]) : em[q];
        wt[q] = sfl_u8(w);

        if(w==0)
        {
            uh[q] = 0.0f;
            vh[q] = 0.0f;
            U[q] = 0.0f;
            V[q] = 0.0f;
        }
    }
}

//  the exchange with the pipe network (R 120; hydro_sflow_sewer::step): the cells of the list hx get the water hx[2] [m], what
//  leaves takes its momentum with it (the factor hx[3])
SFL_INL void sfl_hadd(const sfl_par P, int k, const device sfr *hx, device sfr *eta, device sfr *el, device sfr *uh, device sfr *vh,
                      device sfr *wh, device sfr *wl, device sfr *dpe, const device sfr *ci, const device sfr *cv, device sfr *em,
                      device sfl_u8 *wt, device sfr *U, device sfr *V)
{
    const int q = sfl_q(int(hx[4*k]),int(hx[4*k+1]),P.nj);
    const sfr v = hx[4*k+2], f = hx[4*k+3];
    const sfr dh = P.hsg!=0 ? sgt_dlevel(ci,cv,q,sfl_max(sgt_h(ci,q,eta[q],el[q]),0.0f),v).d : v;

    //  the level in two numbers
    const sfr b = eta[q];
    const sfr t = b + dh;
    const sfr bb = t - b;
    const sfr r = (b - (t - bb)) + (dh - bb);

    eta[q] = t;
    el[q] = (P.mode&2)!=0 ? el[q] + r : 0.0f;

    uh[q] = f*uh[q];
    vh[q] = f*vh[q];
    if(P.pass!=0) wh[q] = f*wh[q];

    //  subgrid bathymetry: the water of the cell, the wet flag and the largest level (sflow_eta::depth_update)
    if(P.hsg!=0)
    {
        const sfr h = sgt_h(ci,q,eta[q],el[q]);
        const sfr w = sgt_volume(ci,cv,q,h);
        const int s = h>P.hop ? 1 : 0;

        wl[q] = w;
        dpe[q] = (w - eta[q]) - el[q];
        em[q] = s==1 ? sfl_max(em[q],eta[q] + el[q]) : em[q];
        wt[q] = sfl_u8(s);

        if(s==0)
        {
            uh[q] = 0.0f;
            vh[q] = 0.0f;
            U[q] = 0.0f;
            V[q] = 0.0f;
        }
    }
}

)

#endif
