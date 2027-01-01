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


#include"6DOF_obj_cfd.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"reinidisc_f.h"
#include"forcing_share.h"
#include"heaviside.h"
#include"host_threads.h"
#include"cfd_share.h"
#include"6DOF_prof.h"
#include<atomic>
#include<cstdlib>

// One moving body on a grid without solids and bed, N 60 on one rank: the level set, the shares of the forcing and the
// flags change around the hull only.  The ray cast, the reinitialisation and the forcing work in a box of cells around
// the triangles, in the threads of the host: a small body costs its own size, not that of the grid (the
// reinitialisation of fb over the whole grid took ten times the time of the projection on the GPU).
//
//   band box: the cells within 11 cells of the triangles.  Outside fb is 10 dx, to which the ray cast clamps it
//   hull box: the cells the forcing can reach (Hsolidface: X 41), with a layer around them
//
// The first cast, forcing and flags of a run are those of the whole grid.  The values near the hull are those of the
// whole grid but for the reinitialisation, which here takes the cells within 6 cells of the hull.
//
// The forcing of the stage is made as a list of the faces of the body, their weights w and the velocities ub of the
// body there: u += w (ub - u).  With the velocities on the device (momentum_forcing, the state BODY) it goes there
// as it is (idiff2_FS_device::force_body), else into fx, fy, fz.
//
// The reinitialisation runs on the device of N 60 (6DOF_reini_device.h).
//
// REEF3D_CFD_BODY_BOX=0: the whole grid at every stage

namespace
{
const int box_band = 11;
const int box_near = 6;

bool box_none(const int *b)
{
    return b[1]<=b[0] || b[3]<=b[2] || b[5]<=b[4];
}

void box_union(const int *b, const int *c, int *u)
{
    for(int d=0; d<3; ++d)
    {
        u[2*d]   = box_none(c) ? b[2*d]   : (box_none(b) ? c[2*d]   : MIN(b[2*d],c[2*d]));
        u[2*d+1] = box_none(c) ? b[2*d+1] : (box_none(b) ? c[2*d+1] : MAX(b[2*d+1],c[2*d+1]));
    }
}

// f(0,n) in threads from less work on than host_par_if, which is for plain copies: a cell costs more here
template<class F> void box_par(int n, long work, F &&f)
{
    if(host_par_on() && work>=16384)
    {
        // (host_par leaves less than 32 parts to one core)
        const int m = MAX(n,32);

        host_par(m,[&](int q0, int q1)
        {
            const int a = int(long(n)*q0/m), b = int(long(n)*q1/m);

            if(b>a)
            f(a,b);
        });
    }

    else
    f(0,n);
}

// m0 .. m1 of a list, in parts of 512
template<class F> void box_list(long n, F &&f)
{
    const long grain = 512;
    box_par(int((n+grain-1)/grain),16*n,[&](int q0, int q1){f(long(q0)*grain,MIN(n,long(q1)*grain));});
}

// f(q,i,j,k) for the cells of the box in threads, i, j, k local
template<class F> void box_loop(lexer *p, const int *b, F &&f)
{
    const int ni = b[1]-b[0], nj = b[3]-b[2], nk = b[5]-b[4];
    if(ni<=0 || nj<=0 || nk<=0)
    return;

    box_par(ni,long(ni)*nj*nk,[&](int i0, int i1)
    {
        for(int i=b[0]+i0; i<b[0]+i1; ++i)
        for(int j=b[2]; j<b[3]; ++j)
        {
            const int q0 = (i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax - p->kmin;

            for(int k=b[4]; k<b[5]; ++k)
            f(q0+k,i,j,k);
        }
    });
}
}

bool sixdof_obj_cfd::box_on(lexer *p) const
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_BODY_BOX"); return !(e!=nullptr && e[0]=='0');}();

    return on && p->N60>0 && p->mpi_size==1 && p->G1==0 && p->amr_patch==0 && p->X10==1 && p->X20==1 && p->X188==1
        && p->X198==0 && p->G505==0 && p->solidread==0 && p->toporead==0 && p->topoforcing==0
        && p->periodic1==0 && p->periodic2==0 && p->periodic3==0 && p->F81==0 && p->Z10==0 && p->E10==0
        && fish_==nullptr && pload.empty() && amr_cover==nullptr && dynamic_cast<reinidisc_f*>(prdisc)!=nullptr;
}

bool sixdof_obj_cfd::box_ready(lexer *p, fdm *a) const
{
    return box_a==a && box_state==2 && box_on(p);
}

// the boxes of the triangles: band and hull
void sixdof_obj_cfd::box_place(lexer *p, int *band, int *hull)
{
    double xs[3] = {1.0e20,1.0e20,1.0e20}, xe[3] = {-1.0e20,-1.0e20,-1.0e20};

    for(int qn=0; qn<entity_sum; ++qn)
    for(int n=tstart[qn]; n<tend[qn]; ++n)
    for(int q=0; q<3; ++q)
    {
        xs[0] = MIN(xs[0],tri_x[n][q]);  xe[0] = MAX(xe[0],tri_x[n][q]);
        xs[1] = MIN(xs[1],tri_y[n][q]);  xe[1] = MAX(xe[1],tri_y[n][q]);
        xs[2] = MIN(xs[2],tri_z[n][q]);  xe[2] = MAX(xe[2],tri_z[n][q]);
    }

    // the first and last cell with its centre on the hull side of x0, x1, and m cells more
    auto range = [](const double *X, int n, double x0, double x1, int m, int &s, int &e)
    {
        int a = 0, b = n;
        while(a<n && X[a+marge]<x0)
        ++a;
        while(b>0 && X[b-1+marge]>x1)
        --b;
        s = MAX(0,MIN(a-m,n));
        e = MIN(n,MAX(b+m,0));
    };

    const int mh = 3 + int(ceil(p->X41));
    int *box[2] = {band,hull};
    const int m[2] = {MAX(box_band,mh+1),mh};

    for(int c=0; c<2; ++c)
    {
        range(p->XP,p->knox,xs[0],xe[0],m[c],box[c][0],box[c][1]);
        range(p->YP,p->knoy,xs[1],xe[1],m[c],box[c][2],box[c][3]);
        range(p->ZP,p->knoz,xs[2],xe[2],m[c],box[c][4],box[c][5]);

        if(p->j_dir==0)
        {
        box[c][2] = 0;
        box[c][3] = p->knoy;
        }

        if(box_none(box[c]))
        for(int d=0; d<6; ++d)
        box[c][d] = 0;
    }
}

// do the ghost cells of a field see the cells of the box
bool sixdof_obj_cfd::box_sides(lexer *p, const int *b, int m) const
{
    return !box_none(b) && (p->j_dir==0 || b[0]<m || b[1]>p->knox-m || b[2]<m || b[3]>p->knoy-m || b[4]<m || b[5]>p->knoz-m);
}

// after a cast of the whole grid: where the body is
void sixdof_obj_cfd::box_begin(lexer *p, fdm *a)
{
    box_a = a;
    box_state = 1;
    box_place(p,box_b,box_h);
    box_shell(p,a);
    cfd_body_box::drop();
}

// the cells whose velocities the loads on the triangles read (forces_stl: X 43 cells off the hull and their neighbours),
// next to the sides of the grid with the three layers of ghost cells (a triangle on a wall reads beyond it)
void sixdof_obj_cfd::box_shell(lexer *p, fdm *a)
{
    const double w = (MAX(p->X42,p->X43)+3.0)*p->DXM;
    const double *fb = a->fb.V;
    const int nn[3] = {p->knox,p->knoy,p->knoz};
    int r[6];

    for(int d=0; d<3; ++d)
    {
        r[2*d]   = box_b[2*d]   - (box_b[2*d]==0 ? 3 : 0);
        r[2*d+1] = box_b[2*d+1] + (box_b[2*d+1]==nn[d] ? 3 : 0);
    }

    // (a grid of one cell has no such layers in y)
    r[2] = MAX(r[2],p->jmin);
    r[3] = MIN(r[3],p->jmin+p->jmax);

    shell_.clear();

    if(box_none(box_b))
    return;

    const int ni = r[1]-r[0];
    std::vector<std::vector<int>> part(static_cast<size_t>(ni));

    box_par(ni,long(ni)*(r[3]-r[2])*(r[5]-r[4]),[&](int i0, int i1)
    {
        for(int i=r[0]+i0; i<r[0]+i1; ++i)
        for(int j=r[2]; j<r[3]; ++j)
        {
            const int q0 = (i-p->imin)*p->jmax*p->kmax + (j-p->jmin)*p->kmax - p->kmin;
            // (a ghost cell: as the cell next to it)
            const int f0 = (MAX(MIN(i,p->knox-1),0)-p->imin)*p->jmax*p->kmax + (MAX(MIN(j,p->knoy-1),0)-p->jmin)*p->kmax - p->kmin;

            for(int k=r[4]; k<r[5]; ++k)
            if(fabs(fb[f0+MAX(MIN(k,p->knoz-1),0)])<w)
            part[size_t(i-r[0])].push_back(q0+k);
        }
    });

    for(const std::vector<int> &v : part)
    shell_.insert(shell_.end(),v.begin(),v.end());
}

// ray_cast and reini_RK2 in the band box
void sixdof_obj_cfd::cast_box(lexer *p, fdm *a, ghostcell *pgc)
{
    int old[6], oldh[6], all[6], band[6], hull[6];
    std::copy(box_b,box_b+6,old);
    std::copy(box_h,box_h+6,oldh);
    box_place(p,band,hull);

    double *fb = a->fb.V;
    int *io = fbio.V;

    {
    sixdof_prof::scope ps_(sixdof_prof::ray_rest);
    sixdof_prof::cast();

    // where the body was: far from it
    box_loop(p,old,[&](int q, int, int, int){fb[q] = 10.0*p->DXM; io[q] = 1;});
    box_loop(p,band,[&](int q, int, int, int){if(p->flag4[q]>0){fb[q] = 1.0e8; io[q] = 1;}});

    geo_cart g = geo_raycast::interior(p);
    g.is = band[0]; g.ie = band[1];
    g.js = band[2]; g.je = band[3];
    g.ks = band[4]; g.ke = band[5];

    // the cells under each triangle in the three directions, for the slabs below
    if(!box_none(band))
    {
        const double *const *tri[3] = {tri_x,tri_y,tri_z};
        const int nt = entity_sum>0 ? tend[entity_sum-1] : 0;

        // (the first lookup makes the table of the grid: not in a thread)
        p->posc_i(p->XP[marge]);
        p->posc_j(p->YP[marge]);
        p->posc_k(p->ZP[marge]);

        for(int d=0; d<3; ++d)
        trng_[d].resize(size_t(2*nt));

        box_list(nt,[&](long m0, long m1)
        {
            for(int d=0; d<3; ++d)
            for(long m=m0; m<m1; ++m)
            georay.footprint(p,d,tri[d][m],g,trng_[d][size_t(2*m)],trng_[d][size_t(2*m+1)]);
        });
    }

    // (in slabs across the rays: a slab writes its own cells only, and takes the triangles above them only)
    if(!box_none(band))
    for(int it=0; it<2; ++it)
    {
        sixdof_prof::scope ps_c_(it==0 ? sixdof_prof::ray_io : sixdof_prof::ray_dist);

        for(int qn=0; qn<entity_sum; ++qn)
        for(int d=0; d<3; ++d)
        if(d!=1 || p->j_dir==1)
        {
            // the longer of the two other directions
            int c = (d==0) ? 1 : 0;
            const int c2 = (d==2) ? 1 : 2;
            if(band[2*c2+1]-band[2*c2] > band[2*c+1]-band[2*c])
            c = c2;

            const int n = band[2*c+1]-band[2*c];
            const int ns = host_par_on() ? MAX(MIN(n/2,32),1) : 1;
            const int c0 = band[2*c];

            // the triangles of each slab, in their order
            const std::vector<int> &rg = trng_[c];
            auto slab = [&](int cell){return int((long(cell-c0)*ns + ns - 1)/n);};      // the first slab that starts at or after
            auto first = [&](int s){return c0 + int(long(n)*s/ns);};
            tfirst_.assign(size_t(ns+1),0);

            auto slabs = [&](int m, int &s0, int &s1)
            {
                s0 = s1 = 0;

                if(rg[size_t(2*m+1)]<=rg[size_t(2*m)])
                return;

                s0 = MAX(MIN(slab(rg[size_t(2*m)]),ns-1),0);
                while(s0>0 && first(s0)>rg[size_t(2*m)])
                --s0;

                s1 = s0+1;
                while(s1<ns && first(s1)<rg[size_t(2*m+1)])
                ++s1;
            };

            int s0, s1;
            for(int m=tstart[qn]; m<tend[qn]; ++m)
            {
                slabs(m,s0,s1);
                for(int s=s0; s<s1; ++s)
                ++tfirst_[size_t(s+1)];
            }

            for(int s=0; s<ns; ++s)
            tfirst_[size_t(s+1)] += tfirst_[size_t(s)];

            tlist_.resize(size_t(tfirst_[size_t(ns)]));
            std::vector<int> at(tfirst_.begin(),tfirst_.end()-1);

            for(int m=tstart[qn]; m<tend[qn]; ++m)
            {
                slabs(m,s0,s1);
                for(int s=s0; s<s1; ++s)
                tlist_[size_t(at[size_t(s)]++)] = m;
            }

            box_par(ns,long(tend[qn]-tstart[qn])*64 + long(n)*(band[1]-band[0]),[&](int m0, int m1)
            {
                for(int s=m0; s<m1; ++s)
                {
                    geo_cart h = g;
                    int *lo[3] = {&h.is,&h.js,&h.ks}, *hi[3] = {&h.ie,&h.je,&h.ke};
                    *lo[c] = first(s);
                    *hi[c] = first(s+1);
                    h.list = tlist_.data();

                    for(int q=0; q<3; ++q)
                    h.foot[q] = trng_[q].data();


                    if(it==0)
                    georay.cart_io(p,d,tri_x,tri_y,tri_z,tfirst_[size_t(s)],tfirst_[size_t(s+1)],h,io,cutl.V,cutr.V);
                    else
                    georay.cart_dist(p,d,tri_x,tri_y,tri_z,tfirst_[size_t(s)],tfirst_[size_t(s+1)],h,io,fb);
                }
            });
        }
    }

    const double eps = 1.0e-10*p->DXM, far = 10.0*p->DXM;

    box_loop(p,band,[&](int q, int, int, int)
    {
        if(p->flag4[q]<=0)
        return;

        if(io[q]==-1)
        fb[q] = -fabs(fb[q]);

        if(io[q]==1)
        fb[q] = fabs(fb[q]);

        if(fabs(fb[q])<eps)
        fb[q] = 0.0;

        fb[q] = MAX(MIN(fb[q],far),-far);
    });

    if(box_sides(p,old,1) || box_sides(p,band,1))
    pgc->start4a(p,a->fb,50);
    }

    std::copy(band,band+6,box_b);
    std::copy(hull,hull+6,box_h);

    {
    sixdof_prof::scope ps_(sixdof_prof::reini);
    reini_box(p,a,pgc);
    }

    box_union(oldh,hull,all);
    cfd_body_box::moved(fb,all,hull);
    std::copy(all,all+6,box_w);

    box_shell(p,a);
}

void sixdof_obj_cfd::reini_box(lexer *p, fdm *a, ghostcell *pgc)
{
    const reinidisc_f *prd = dynamic_cast<reinidisc_f*>(prdisc);
    const int ni = box_b[1]-box_b[0];
    const int sj = p->kmax, si = p->jmax*p->kmax;

    if(box_none(box_b))
    return;

    double *fb = a->fb.V, *fr = frk1.V;

    // the cells within box_near cells of the surface in every direction.  (Not those with a small fb: next to an edge of
    // the hull no ray along the grid meets it, the cast leaves 10 dx there, and it is the reinitialisation that gives
    // these cells their distance, with it the normal of the hull at the edge and the share of the forcing)
    const int nj = box_b[3]-box_b[2], nk = box_b[5]-box_b[4];
    const long nb = long(ni)*nj*nk;
    const double w = 1.5*p->DXM;
    mark_.assign(size_t(nb),0);
    unsigned char *mk = mark_.data();

    std::vector<std::vector<int>> part;
    part.resize(size_t(ni));

    // the surface, spread along k and j
    box_par(ni,nb,[&](int i0, int i1)
    {
        std::vector<unsigned char> t(static_cast<size_t>(nj)*nk);

        for(int ii=i0; ii<i1; ++ii)
        {
            unsigned char *m = mk + long(ii)*nj*nk;
            std::fill(t.begin(),t.end(),0);
            bool any = false;

            for(int jj=0; jj<nj; ++jj)
            {
                const int q0 = (ii+box_b[0]-p->imin)*si + (jj+box_b[2]-p->jmin)*sj + box_b[4]-p->kmin;

                for(int kk=0; kk<nk; ++kk)
                if(fabs(fb[q0+kk])<w)
                {
                any = true;
                for(int r=MAX(kk-box_near,0); r<=MIN(kk+box_near,nk-1); ++r)
                t[size_t(jj)*nk+r] = 1;
                }
            }

            if(any)
            for(int jj=0; jj<nj; ++jj)
            for(int r=MAX(jj-box_near,0); r<=MIN(jj+box_near,nj-1); ++r)
            for(int kk=0; kk<nk; ++kk)
            m[long(r)*nk+kk] |= t[size_t(jj)*nk+kk];
        }
    });

    // ... and along i
    box_par(ni,nb,[&](int i0, int i1)
    {
        std::vector<unsigned char> t(static_cast<size_t>(nk));

        for(int ii=i0; ii<i1; ++ii)
        for(int jj=0; jj<nj; ++jj)
        {
            std::fill(t.begin(),t.end(),0);

            for(int r=MAX(ii-box_near,0); r<=MIN(ii+box_near,ni-1); ++r)
            {
                const unsigned char *m = mk + (long(r)*nj+jj)*nk;
                for(int kk=0; kk<nk; ++kk)
                t[size_t(kk)] |= m[kk];
            }

            const int q0 = (ii+box_b[0]-p->imin)*si + (jj+box_b[2]-p->jmin)*sj + box_b[4]-p->kmin;

            for(int kk=0; kk<nk; ++kk)
            if(t[size_t(kk)] && p->flag4[q0+kk]>0)
            part[size_t(ii)].push_back(q0+kk);
        }
    });

    rcell_.clear();
    for(const std::vector<int> &v : part)
    rcell_.insert(rcell_.end(),v.begin(),v.end());

    // on the device of N 60
    if(rdev_.run(p,prd,fb,box_b,rcell_,5))
    {
        if(box_sides(p,box_b,1))
        pgc->start4a(p,a->fb,50);

        return;
    }

    // (with the three cells around the box, which the stencil reads)
    int r[6] = {box_b[0]-3,box_b[1]+3,box_b[2]-3,box_b[3]+3,box_b[4]-3,box_b[5]+3};
    r[0] = MAX(r[0],p->imin); r[1] = MIN(r[1],p->imin+p->imax);
    r[2] = MAX(r[2],p->jmin); r[3] = MIN(r[3],p->jmin+p->jmax);
    r[4] = MAX(r[4],p->kmin); r[5] = MIN(r[5],p->kmin+p->kmax);
    box_loop(p,r,[&](int q, int, int, int){fr[q] = fb[q];});

    const bool sides = box_sides(p,box_b,1);     // (zero gradient: of the last cell)
    const long nc = long(rcell_.size());

    auto dtau = [&](int q)
    {
        const int i = q/si + p->imin, j = (q/sj)%p->jmax + p->jmin, k = q%sj + p->kmin;

        return p->j_dir==0 ? p->F43*MIN(p->DXP[IP],p->DZP[KP]) : p->F43*MIN3(p->DXP[IP],p->DYP[JP],p->DZP[KP]);
    };

    for(int it=0; it<5; ++it)
    {
        prd->start_list(p,a->fb,rcell_,rval_);

        box_list(nc,[&](long m0, long m1)
        {
            for(long m=m0; m<m1; ++m)
            {
                const int q = rcell_[size_t(m)];
                fr[q] = fb[q] + dtau(q)*rval_[size_t(m)];
            }
        });

        if(sides)
        pgc->start4a(p,frk1,50);

        prd->start_list(p,frk1,rcell_,rval_);

        box_list(nc,[&](long m0, long m1)
        {
            for(long m=m0; m<m1; ++m)
            {
                const int q = rcell_[size_t(m)];
                fb[q] = 0.5*fb[q] + 0.5*fr[q] + 0.5*dtau(q)*rval_[size_t(m)];
            }
        });

        if(sides)
        pgc->start4a(p,a->fb,50);
    }
}

// setup of sixdof_cfd and update_forcing in the hull box: the shares fbh1-5, fbw1-3 and the list of the forcing
void sixdof_obj_cfd::forcing_box(lexer *p, fdm *a, ghostcell *pgc)
{
    sixdof_prof::scope ps_(sixdof_prof::forcing);

    const int st[3] = {p->jmax*p->kmax, p->kmax, 1};
    const int *fl[3] = {p->flag1, p->flag2, p->flag3};
    const int nn[3] = {p->knox-p->ulast, p->knoy-p->vlast, p->knoz-p->wlast};
    const double *fb = a->fb.V;
    double *hh[3] = {a->fbh1.V,a->fbh2.V,a->fbh3.V}, *ww[3] = {a->fbw1.V,a->fbw2.V,a->fbw3.V};
    double *h4 = a->fbh4.V, *h5 = a->fbh5.V;

    const int *b = box_w;
    const int ni = b[1]-b[0];

    // (the band of fbh5 of the whole grid: the spacing at its end)
    const double psi5 = (p->j_dir==0) ? 1.1*0.5*(p->DXN[p->knox+marge]+p->DZN[p->knoz+marge])
                                      : 1.1*(1.0/3.0)*(p->DXN[p->knox+marge]+p->DYN[p->knoy+marge]+p->DZN[p->knoz+marge]);

    // ghost cells to set: a share next to a side of the grid, before or now
    bool ghosts = box_sides(p,b) && p->j_dir==0;

    auto shares = [&]()
    {
        if(ghosts || !box_sides(p,b))
        return;

        std::atomic<bool> any{false};

        box_loop(p,b,[&](int q, int i, int j, int k)
        {
            if((i<4 || i>=p->knox-4 || j<4 || j>=p->knoy-4 || k<4 || k>=p->knoz-4)
               && (h4[q]!=0.0 || hh[0][q]!=0.0 || hh[1][q]!=0.0 || hh[2][q]!=0.0 || ww[0][q]!=0.0 || ww[1][q]!=0.0 || ww[2][q]!=0.0))
            any.store(true,std::memory_order_relaxed);
        });

        ghosts = any.load();
    };

    shares();

    if(!box_none(b))
    box_loop(p,b,[&](int q, int i, int j, int k)
    {
        for(int d=0; d<3; ++d)
        hh[d][q] = ww[d][q] = 0.0;

        if(p->flag4[q]<=0)
        return;

        h4[q] = MIN(heaviside(-fb[q],forcing_psi(p,i,j,k)),1.0);

        double dirac = 0.0;
        if(fabs(fb[q])<psi5)
        dirac = (0.5/psi5)*(1.0 + cos((PI*fb[q])/psi5));

        h5[q] = 1.0-MIN(dirac,1.0);
    });

    for(int d=0; d<3; ++d)
    {
        flist_[d].clear();
        fwgt_[d].clear();
        fvel_[d].clear();

        if(box_none(b) || (d==1 && p->j_dir==0 && p->X14>=1))
        continue;

        std::vector<std::vector<int>> pl(static_cast<size_t>(ni));
        std::vector<std::vector<double>> pw(static_cast<size_t>(ni)), pu(static_cast<size_t>(ni));

        box_par(ni,8L*ni*(b[3]-b[2])*(b[5]-b[4]),[&](int i0, int i1)
        {
            for(int i=b[0]+i0; i<b[0]+i1; ++i)
            for(int j=b[2]; j<b[3]; ++j)
            for(int k=b[4]; k<b[5]; ++k)
            {
                const int q = IJK;

                if(fl[d][q]<=0 || (d==0 && i>=nn[0]) || (d==1 && j>=nn[1]) || (d==2 && k>=nn[2]))
                continue;

                const double phi = 0.5*(fb[q] + fb[q+st[d]]);
                const double psi = forcing_psi(p,i,j,k);
                const double H = MIN(heaviside(-phi,psi),1.0);

                if(H<=0.0)
                continue;

                double w = H;

                if(p->X14>=1)
                {
                    double nx = -(fb[q+st[0]] - fb[q-st[0]])/(2.0*p->DXN[IP]);
                    double ny = -(fb[q+st[1]] - fb[q-st[1]])/(2.0*p->DYN[JP]);
                    double nz = -(fb[q+st[2]] - fb[q-st[2]])/(2.0*p->DZN[KP]);

                    // (face_normal)
                    if(p->X14==2)
                    {
                        const int r = q + st[d];
                        nx = 0.5*(nx - (fb[r+st[0]] - fb[r-st[0]])/(2.0*p->DXN[i+(d==0)+marge]));
                        ny = 0.5*(ny - (fb[r+st[1]] - fb[r-st[1]])/(2.0*p->DYN[j+(d==1)+marge]));
                        nz = 0.5*(nz - (fb[r+st[2]] - fb[r-st[2]])/(2.0*p->DZN[k+(d==2)+marge]));
                    }

                    const double norm = sqrt(nx*nx + ny*ny + nz*nz);
                    const double an = fabs(d==0 ? nx : (d==1 ? ny : nz))/(norm>1.0e-20 ? norm : 1.0e20);

                    if(p->X46>=1)
                    w = forcing_weight_smooth(H,an,phi,psi);

                    else if(phi>0.0)
                    w = an*H;

                    w = forcing_share_whole(p,w);
                }

                hh[d][q] = H;
                ww[d][q] = MIN(w,1.0);

                // the velocity of the body at the face
                const double x = (d==0) ? p->XN[IP1] : p->XP[IP];
                const double y = (d==1) ? p->YN[JP1] : p->YP[JP];
                const double z = (d==2) ? p->ZN[KP1] : p->ZP[KP];

                const double ub = (d==0) ? u_fb(0) + u_fb(4)*(z - c_(2)) - u_fb(5)*(y - c_(1))
                                : (d==1) ? u_fb(1) + u_fb(5)*(x - c_(0)) - u_fb(3)*(z - c_(2))
                                         : u_fb(2) + u_fb(3)*(y - c_(1)) - u_fb(4)*(x - c_(0));

                pl[size_t(i-b[0])].push_back(q);
                pw[size_t(i-b[0])].push_back(w);
                pu[size_t(i-b[0])].push_back(ub);
            }
        });

        for(int m=0; m<ni; ++m)
        {
            flist_[d].insert(flist_[d].end(),pl[size_t(m)].begin(),pl[size_t(m)].end());
            fwgt_[d].insert(fwgt_[d].end(),pw[size_t(m)].begin(),pw[size_t(m)].end());
            fvel_[d].insert(fvel_[d].end(),pu[size_t(m)].begin(),pu[size_t(m)].end());
        }
    }

    shares();

    if(ghosts)
    {
    pgc->start1(p,a->fbh1,10);
    pgc->start2(p,a->fbh2,11);
    pgc->start3(p,a->fbh3,12);
    pgc->start4(p,a->fbh4,40);

    pgc->start1(p,a->fbw1,10);
    pgc->start2(p,a->fbw2,11);
    pgc->start3(p,a->fbw3,12);
    }
}

// the list into the forcing terms of the stage
void sixdof_obj_cfd::forcing_fields(lexer *p, field &uvel, field &vvel, field &wvel, field &fx, field &fy, field &fz, int iter)
{
    const double dts = alpha[iter]*p->dt;
    field *u[3] = {&uvel,&vvel,&wvel}, *f[3] = {&fx,&fy,&fz};

    for(int d=0; d<3; ++d)
    for(size_t m=0; m<flist_[d].size(); ++m)
    {
        const int q = flist_[d][m];
        f[d]->V[q] += fwgt_[d][m]*(fvel_[d][m] - u[d]->V[q])/dts;
    }
}
