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

#include"pic_f.h"
#include"cell_index.h"
#include"cfd_ghost_device.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"levelset_solid_extend.h"
#include"field1.h"
#include"field2.h"
#include"field3.h"
#include"pic_gfm.h"
#include"solid_closed.h"
#include<algorithm>
#include<vector>

// Phase 2 (F 81 1, 2): the momentum of the water from the particles (F 81 2: the air Eulerian).
// step_begin, before the momentum step: the particle velocities go to the velocity faces in
// the water (phi at the face >= 0), weighted with the trilinear weights of the interpolation
// (the particles of the neighbours near the subdomain boundary come as a halo); faces in the water
// that no particle reaches and the faces in the air keep the CFD velocity. The momentum step then
// leaves out the convection on the faces in the water (mask_convection, from momentum_rk): the
// particles carry it. After the step (pic_f::start) the particles take the change of the water
// velocity (FLIP) and, by F 82, the velocity itself (PIC):
//     v_p = F82 (v_p + I(u_new - u_old)) + (1 - F82) I(u_new)
// with I the interpolation of the water velocity extended into the air (pic_f_extend.cpp)
// (Brackbill & Ruppel 1986, Zhu & Bridson 2005; Chen et al. 2018: F 82 = 0.96).
// F 77 1 (the default): APIC (Jiang et al. 2015). Each particle carries the velocity of the water
// at it, I(u_new), and its gradients, b = grad I(u_new) (for the trilinear weights the gradient
// of the interpolation), and gives a face the velocity
//     v_p + b . (x_face - x_p)
// instead of v_p. The transfer to the faces keeps so the linear part of the velocity field that
// the weighted mean of the particle velocities smooths away. F 77 2: the affine velocities with
// the FLIP/PIC update (F 82). Sloshing tank, first mode, 1 / 2 / 4 cells per wave height: decay
// per period 4.3 / 2.8 / 1.7 % with FLIP/PIC, 1.2 / 1.4 / 0.9 % with APIC, 2.7 / 1.3 / 0.9 % with
// F 77 2, 0.5 / 0.3 / 0.4 % with the level set; 1.5 % at 2 cells with the Eulerian momentum and
// the surface from the particles (the F 81 1 of patches 0004-0008), so what remains there comes
// from the free surface of the particles, not the transfer.
// F 81 1 (single phase): the faces next to a cell in the water take the particle velocities (as
// for the projection, pic_gfm.cpp), those in the air come from the water after each projection
// (pic_f::air_velocity), and the grid has no convection; a particle more than 2 cells away from
// the water flies on under gravity (pic_f::g2p).
// In the relaxation zones of the waves the update is the same as elsewhere: the PIC update there
// (patch 0005) damped the waves of the generation by 8 %.

void pic_f::step_begin(lexer *p, fdm *a, ghostcell *pgc)
{
    pic_lap lap(pic_lap::TOFACES);

    solids(p,a);
    solid_exact(p,a,pgc);
    order(p);

    if(!flipmode)
    return;

    std::vector<double> H;
    halo(p,pgc,H,true);

    for(int c=0; c<3; ++c)
    {
        if(c==1 && p->j_dir==0)
        continue;

        field &f = c==0 ? static_cast<field&>(a->u) : (c==1 ? static_cast<field&>(a->v) : static_cast<field&>(a->w));

        p2g(p,a,c,H);

        rows(p,[&](int s, int e)
        {
        for(int n=s; n<e; ++n)
        conv[c][n] = f.V[n] - conv[c][n];
        });

        if(c==0)
        cfd_host_start(p,pgc,f,10,0);
        if(c==1)
        cfd_host_start(p,pgc,f,11,1);
        if(c==2)
        cfd_host_start(p,pgc,f,12,2);
    }

    // the velocity of the start of the step, extended into the air, for the FLIP update
    water_velocity(p,a,pgc);

    // single phase: at the faces next to the water (in the air, in a solid) that took the velocity of
    // particles, its difference to the extended one: they keep it over the step (pic_f::extend; not with F 75 1, whose
    // faces at the surface have no velocity of the particles)
    if(single && p->F75!=1)
    for(int c=0; c<3; ++c)
    {
        if(c==1 && p->j_dir==0)
        continue;

        excess_begin(p,a,c);

        if(c==0)
        cfd_host_start(p,pgc,*uw,10,0);
        if(c==1)
        cfd_host_start(p,pgc,*vw,11,1);
        if(c==2)
        cfd_host_start(p,pgc,*ww,12,2);
    }

    wall_velocity(p,a,pgc);

    rows(p,[&](int s, int e)
    {
        std::copy(uw->V+s,uw->V+e,uo->V+s);
        std::copy(vw->V+s,vw->V+e,vo->V+s);
        std::copy(ww->V+s,ww->V+e,wo->V+s);
    });
}

// the sums of the particles at the faces of the three components: the weights and the momentum, single phase with APIC
// also the lowest and highest velocity of the particles around a face
void pic_f::p2g_sums(lexer *p, const std::vector<double> &H)
{
    const bool limit = single && apic, d3 = p->j_dir==1;
    const int sx = p->jmax*p->kmax, sy = p->kmax, ny = d3 ? 2 : 1;

    for(int c=0; c<3; ++c)
    if(c!=1 || d3)
    {
        clear(p,gsw[c],0.0);
        clear(p,gsv[c],0.0);

        if(limit)
        {
        clear(p,glo[c],1.0e20);
        clear(p,ghi[c],-1.0e20);
        }
    }

    // APIC (F 77 1): the velocity of the particle plus its gradient times the distance to the face
    // weighted with the volume of the particle; to the faces lo ... hi-1 along x
    auto scatter = [&](int lo, int hi, double x, double y, double z, double vol, const double *vel, const double *grad) __attribute__((noinline))
    {
        const places q = locate(p,x,y,z);

        if(std::max(q.in,q.ic)+1<lo || std::min(q.in,q.ic)>=hi)
        return;

        for(int c=0; c<3; ++c)
        {
        if(c==1 && !d3)
        continue;

        const int i0 = c==0 ? q.in : q.ic, j0 = c==1 ? q.jn : q.jc, k0 = c==2 ? q.kn : q.kc;
        const double tx = c==0 ? q.tx : q.sx, ty = c==1 ? q.ty : q.sy, tz = c==2 ? q.tz : q.sz;
        const double wx[2] = {1.0-tx, tx}, wy[2] = {1.0-ty, ty}, wz[2] = {1.0-tz, tz};
        const double *X = c==0 ? p->XN+i0+1+marge : p->XP+i0+marge;
        const double *Y = c==1 ? p->YN+j0+1+marge : p->YP+j0+marge;
        const double *Z = c==2 ? p->ZN+k0+1+marge : p->ZP+k0+marge;
        const double *b = grad+3*c;
        const double val = vel[c];
        const int g0 = cell_index(p,i0,j0,k0);
        double *SW = gsw[c].data(), *SV = gsv[c].data(), *LO = glo[c].data(), *HI = ghi[c].data();

            for(int ia=0; ia<2; ++ia)
            if(i0+ia>=lo && i0+ia<hi)
            for(int ib=0; ib<ny; ++ib)
            for(int ic=0; ic<2; ++ic)
            {
                const int g = g0 + ia*sx + ib*sy + ic;
                const double w = wx[ia]*wy[ib]*wz[ic];
                double v = val;

                if(apic)
                v += b[0]*(X[ia]-x) + b[1]*(Y[ib]-y) + b[2]*(Z[ic]-z);

                SW[g] += vol*w;
                SV[g] += vol*w*v;

                if(limit && w>0.0)
                {
                LO[g] = std::min(LO[g],val);
                HI[g] = std::max(HI[g],val);
                }
            }
        }
    };

    // on the device (N 60)
    if(H.empty() && dev_faces(p))
    {
        // (those in the ghost cells of the boundary)
        dev_beside(p,[&](const pic_data &q) { scatter(-fmarg,p->knox+fmarg,q.x,q.y,q.z,q.vol,&q.u,q.b); });

        if(!dev_check())
        return;

        std::vector<double> d[12];
        for(int c=0; c<3; ++c)
        {
        d[4*c].swap(gsw[c]);
        d[4*c+1].swap(gsv[c]);
        d[4*c+2].swap(glo[c]);
        d[4*c+3].swap(ghi[c]);
        clear(p,gsw[c],0.0);
        clear(p,gsv[c],0.0);
        clear(p,glo[c],1.0e20);
        clear(p,ghi[c],-1.0e20);
        }

        for(const pic_data &q : dev_copy())
        scatter(-fmarg,p->knox+fmarg,q.x,q.y,q.z,q.vol,&q.u,q.b);

        const char *what[4] = {"volume at the faces","momentum at the faces","lowest velocity","highest velocity"};
        for(int c=0; c<3; ++c)
        {
        const std::vector<double> *h[4] = {&gsw[c],&gsv[c],&glo[c],&ghi[c]};
        for(int n=0; n<4; ++n)
        dev_say(what[n],d[4*c+n],*h[n]);
        gsw[c].swap(d[4*c]);
        gsv[c].swap(d[4*c+1]);
        glo[c].swap(d[4*c+2]);
        ghi[c].swap(d[4*c+3]);
        }
        return;
    }

    slabs(p,-fmarg,p->knox+fmarg,2,0.0,[&](int lo, int hi, auto part)
    {
        part([&](const pic_data *q, const pic_data *e)
        {
            for(; q<e; ++q)
            scatter(lo,hi,q->x,q->y,q->z,q->vol,&q->u,q->b);
        });
    });

    for(size_t m=0; m+NH+12<=H.size(); m+=NH+12)
    scatter(-fmarg,p->knox+fmarg,H[m],H[m+1],H[m+2],H[m+3],&H[m+NH],&H[m+NH+3]);
}

// component c of the velocity of the faces from the particles (conv: the velocity before)
void pic_f::p2g(lexer *p, fdm *a, int c, const std::vector<double> &H)
{
    const int size = p->imax*p->jmax*p->kmax;

    // the sums of the three components in one go
    if(c==0)
    p2g_sums(p,H);

    const std::vector<double> &sw = gsw[c], &sv = gsv[c], &vlo = glo[c], &vhi = ghi[c];
    const bool limit = single && apic;

    field &f = c==0 ? static_cast<field&>(a->u) : (c==1 ? static_cast<field&>(a->v) : static_cast<field&>(a->w));
    const int *flag = c==0 ? p->flag1 : (c==1 ? p->flag2 : p->flag3);
    const int di = c==0, dj = c==1, dk = c==2;

    excess[c].clear();

    copy(p,f.V,conv[c]);

    if(limit)
    clear(p,clip[c],0.0);

    if(single)
    clear(p,carried[c],char(0));

    if(single)
    copy(p,sw.data(),fmass[c]);

    // (a patch of the mesh refinement: with the faces at its low edge, which lie in the margin)
    planes(p,[&](int i0, int i1)
    {
    for(int i=(patch && i0==0 ? -di : i0); i<i1; ++i)
    for(int j=(patch ? -dj : 0); j<p->knoy; ++j)
    for(int k=(patch ? -dk : 0); k<p->knoz; ++k)
    {
        const int g = cell_index(p,i,j,k);

        if(flag[g]<=0 || sw[g]<=1.0e-12*cellvolume(p,i,j,k))
        continue;

        // the faces in the water: phi >= 0 at the face (the mean of its two cells); single phase
        // (F 81 1) all faces next to a cell in the water, as for the projection (pjm_corr) and
        // the extension (pic_f::air_velocity); those in the air see below
        const double f0 = a->phi(i,j,k), f1 = a->phi(i+di,j+dj,k+dk);

        const double wet = PIC_GFM_WET*p->DXM;

        if(!single && 0.5*(f0+f1) < 0.0)
        continue;

        // single phase: the particles too few for a cell in the water (a drop, the tip of a jet, a thin
        // sheet) give their velocity to the faces in the air around them too, and these keep it
        // (pic_f::extend): they fall with gravity. Without it such particles took the velocity of
        // the air, 0: a drop of two cells hung in the air
        if(single)
        carried[c][g] = 1;

        // F 75 1 (single phase): a face at the free surface (one cell in the air) keeps the
        // velocity of the grid, from the projection of the step before. The particles there have
        // the water on one side only; their velocity on these faces damped the sloshing tank
        // (2 cells per wave height, CFL 0.25) by 1.1 % of its energy per period, without it
        // 0.0 %. These faces then get no convection (none on the grid with F 81 1): the
        // spilling breaker overshoots (H at breaking 0.191 m against 0.177 m, measured 0.163 m)
        // and the dam break gains twice as many particles from the reseeding (F 86)
        if(single && p->F75==1 && (f0<wet || f1<wet))
        continue;

        f(i,j,k) = sv[g]/sw[g];

        // a face in the air: not beyond the velocities of the particles around it. The gradient of APIC
        // goes on past the last particle of a jet or a thin sheet, and as these faces keep their velocity,
        // the tips tore into twice as many drops (dam break of Kelly et al. 2015, H/40). The momentum the
        // limit takes away goes back to the column of the face (clip, pic_f::column_sum)
        if(limit && f0<wet && f1<wet)
        {
        f(i,j,k) = std::max(vlo[g],std::min(vhi[g],f(i,j,k)));
        clip[c][g] = sv[g] - sw[g]*f(i,j,k);
        }
    }
    });
}

// the difference of the velocity of the particles to the extended one in the first layer around the water
void pic_f::excess_begin(lexer *p, fdm *a, int c)
{
    field &f = c==0 ? static_cast<field&>(a->u) : (c==1 ? static_cast<field&>(a->v) : static_cast<field&>(a->w));
    field &e = ext(c);

    clear(p,excess[c],0.0);

    planes(p,[&](int i0, int i1)
    {
    for(int i=i0; i<i1; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    {
        const int g = cell_index(p,i,j,k);

        if(!carried[c][g] || layer[c][g]!=1)
        continue;

        excess[c][g] = f.V[g] - e.V[g];
        e.V[g] = f.V[g];
    }
    });
}

// the convection of the particles in the stages of the SSP step (pic.h)
void pic_f::stage_convection(lexer *p, int c, double w, field &f)
{
    if(w==0.0 || conv[c].empty())
    return;

    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int n=cell_index(p,i,j,0), e=n+p->knoz; n<e; ++n)
    f.V[n] += w*conv[c][n];
}

// single phase: the horizontal momentum of the water columns. The projection gives a face with the acceleration d
// the force theta V d (V its volume, theta V up to the free surface, pic_gfm.cpp), and these forces add up to
// the difference of the pressure between the ends of the tank. The particles take m d, m the water of the particles
// around the face, and at a plane surface the two are the same over the depth, but not at the front of a bore: 2 m
// behind the dam (0.2 m of water into 0.05 m, 8 and 2 cells) 3.6 % of the momentum were missing, 1.5 % into 0.1 m.
// Of the faces at the surface (next to the air and in it) the difference
//     sum (theta V d - m d)
// (d without the part of the body force along the component, W 20 and the motion of the tank B 181, B 191: it acts on the
// water of the particles, m; with it the water of a channel on a tilted bed went 26 % too fast at a depth of 1.6 cells)
// goes back to its column of faces, at the surface (column_weight); not in the relaxation zones, around floating
// bodies, at the faces of the direct forcing (D 1 1) and in columns of less than half a cell of water
void pic_f::column_momentum(lexer *p, fdm *a, ghostcell *pgc)
{
    pic_lap lap(pic_lap::COLUMNS);

    if(!single || !flipmode)
    return;

    for(int c=0; c<2; ++c)
    {
        if((c==1 && p->j_dir==0) || fmass[c].empty())
        continue;

        field &e = c==0 ? static_cast<field&>(*uw) : static_cast<field&>(*vw);
        const int *flag = c==0 ? p->flag1 : p->flag2;
        const int di = c==0, dj = c==1;

        // the columns of faces (column_share)
        const size_t nc = NCOL*size_t(p->gknox)*p->gknoy;
        std::vector<double> loc(nc,0.0), col(nc,0.0);

        for(int i=0; i<p->knox; ++i)
        for(int j=0; j<p->knoy; ++j)
        {
            const size_t g = NCOL*(size_t(i+p->origin_i)*p->gknoy + (j+p->origin_j));

            if(inzone(p,p->XP[i+marge],p->YP[j+marge]) || (!per[0] && i+p->origin_i+di>=p->gknox) || (!per[1] && j+p->origin_j+dj>=p->gknoy))
            loc[g+2] = 1.0;

            loc[g+4] = cellvolume(p,i,j,0);
        }

        column_sum(p,a,c,[&](int i, int j, int, double d, double m, double mw, bool out)
        {
            const size_t g = NCOL*(size_t(i+p->origin_i)*p->gknoy + (j+p->origin_j));

            if(out)
            loc[g+2] = 1.0;

            loc[g] += d;
            loc[g+1] += mw;
            loc[g+3] += m;
        });

        MPI_Allreduce(loc.data(),col.data(),int(nc),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

        std::vector<double> dc;
        column_share(col,dc,p->gknox,p->gknoy,c,0.2*std::fabs(p->W22)*p->dt,per[0],per[1]);

        planes(p,[&](int i0, int i1)
        {
        for(int i=i0; i<i1; ++i)
        for(int j=0; j<p->knoy; ++j)
        {
            const double d = dc[size_t(i+p->origin_i)*p->gknoy + (j+p->origin_j)];

            if(d!=0.0)
            for(int k=0; k<p->knoz; ++k)
            if(flag[cell_index(p,i,j,k)]>0)
            e.V[cell_index(p,i,j,k)] += d*column_weight(p,a,i,j,k,di,dj);
        }
        });

        if(c==0)
        cfd_host_start(p,pgc,e,10,0);
        if(c==1)
        cfd_host_start(p,pgc,e,11,1);
    }

    wall_ghost(p);
    inflow_ghost(p,a);
}

// col: NCOL values per column of faces: the momentum it is to take, its water times column_weight, whether it is left out, its
// water, the volume of its lowest cell; d: the velocity it gets, times column_weight at each face, the force not more than a
// fifth of the weight of the column (dmax a fifth of gravity over the step), the
// acceleration of a face not more than gravity. What a column cannot take, or has less than half
// a cell of water for, goes to the columns next to it in the direction of the component: at the front of a bore the columns
// met the limit most of the time
void pic_f::column_share(std::vector<double> &col, std::vector<double> &d, int nx, int ny, int c, double dmax, bool perx, bool pery)
{
    const int npass = 20;

    d.assign(size_t(nx)*ny,0.0);
    std::vector<double> next(size_t(nx)*ny,0.0);

    // (periodic sides: the column on the other side)
    auto at = [&](int i, int j)
    {
        if(perx)
        i = (i+nx)%nx;
        if(pery)
        j = (j+ny)%ny;
        return size_t(i)*ny+j;
    };
    auto open = [&](int i, int j) { return (perx || (i>=0 && i<nx)) && (pery || (j>=0 && j<ny)) && col[NCOL*at(i,j)+2]==0.0 && col[NCOL*at(i,j)+1]>0.0; };

    // along the component first smoothed over some columns, the sum the same: where a gently sloping surface goes from one
    // layer of cells to the next the parts of the columns change sign and nearly cancel, and at the surface they fed short waves
    for(int s=0; s<8; ++s)
    {
        std::fill(next.begin(),next.end(),0.0);

        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        if(open(i,j))
        {
            const double r = 0.25*col[NCOL*at(i,j)];
            const bool lo = open(i-(c==0),j-(c==1)), hi = open(i+(c==0),j+(c==1));

            next[at(i,j)] += r*(2.0 + (lo ? 0.0 : 1.0) + (hi ? 0.0 : 1.0));
            if(lo)
            next[at(i-(c==0),j-(c==1))] += r;
            if(hi)
            next[at(i+(c==0),j+(c==1))] += r;
        }

        for(size_t n=0; n<next.size(); ++n)
        col[NCOL*n] = next[n];
    }

    for(int s=0; s<npass; ++s)
    {
        bool more = false;
        std::fill(next.begin(),next.end(),0.0);

        for(int i=0; i<nx; ++i)
        for(int j=0; j<ny; ++j)
        {
            const size_t n = at(i,j);
            double &rest = col[NCOL*n];

            if(rest==0.0 || !open(i,j))
            continue;

            const double w = col[NCOL*n+1], m = col[NCOL*n+3];

            if(m>=0.5*col[NCOL*n+4])
            {
            const double vm = dmax*std::min(5.0,m/w);
            const double v = std::max(-vm,std::min(vm,d[n]+rest/w));
            const double r = rest - (v-d[n])*w;
            const bool full = std::fabs(v)>=vm;
            d[n] = v;

                if(!full)
                continue;

            rest = r;
            }

            const int il=i-(c==0), jl=j-(c==1), ih=i+(c==0), jh=j+(c==1);
            const bool lo = open(il,jl), hi = open(ih,jh);

            if(lo)
            next[at(il,jl)] += hi ? 0.5*rest : rest;
            if(hi)
            next[at(ih,jh)] += lo ? 0.5*rest : rest;

            more = true;
        }

        if(!more)
        break;

        for(size_t n=0; n<next.size(); ++n)
        col[NCOL*n] = next[n];
    }
}

// the share of a face in the momentum of its column: 1 at the surface (and in the air), 0 from 4 cells below it. It is the
// momentum of the breaking front, which lies at the surface. With the same velocity over the depth it pushed the water at
// the bed to the shore: the undertow of the spilling breaker of Ting & Kirby was strongest below the trough in place of
// near the bed, and the breaking point moved to the shore with it (H 0.7 m behind breaking 0.12 m after 10 s, 0.17 m
// after 25 s, measured 0.126 m)
double pic_f::column_weight(lexer *p, fdm *a, int i, int j, int k, int di, int dj)
{
    return std::max(0.0,std::min(1.0,1.0 - 0.5*(a->phi(i,j,k)+a->phi(i+di,j+dj,k))/(4.0*p->DXM)));
}

// a rotating tank (B 191: q 0, B 192: q 1): the acceleration of the rotation, as in ioflow_gravity, along the floor and
// up; s and z the distance from the axis, v the velocity across
inline double tank_s(const lexer *p, int q, double s, double z, double v)
{
    const double *r = p->tank_rot[q];
    return r[2]*z + r[1]*r[1]*s + 2.0*r[1]*v;
}

inline double tank_z(const lexer *p, int q, double s, double z, double v)
{
    const double *r = p->tank_rot[q];
    return -r[2]*s + r[1]*r[1]*z - 2.0*r[1]*v;
}

// per face of component c (i, j, k): its part of the difference, its water, that times column_weight; out: next to a
// floating body, its column is left out
void pic_f::column_sum(lexer *p, fdm *a, int c, const std::function<void(int,int,int,double,double,double,bool)> &add)
{
    const double wet = PIC_GFM_WET*p->DXM;
    field &e = ext(c);
    field &o = old(c);
    field &fbh = c==0 ? static_cast<field&>(a->fbh1) : static_cast<field&>(a->fbh2);
    const int *flag = c==0 ? p->flag1 : p->flag2;
    const int di = c==0, dj = c==1;

    // the body force over the step (momentum_rk::isource, jsource)
    const double dg = (c==0 ? a->gi + p->W29_x : a->gj + p->W29_y)*(dtvelocity>0.0 ? dtvelocity : p->dt);

    // D 1 2: the closed part of the column of faces in cells, the height of the wall
    const bool walls = p->D1==2 && solid_walls(p);
    auto wall = [&](int i, int j)
    {
        double h = 0.0;
        for(int k=0; k<p->knoz; ++k)
        h += 1.0 - solid_face_aperture(p,a,i,j,k,di,dj,0);
        return h;
    };

    auto part = [&](int i0, int i1)
    {
    for(int i=(patch && i0==0 ? -di : i0); i<i1; ++i)
    for(int j=(patch ? -dj : 0); j<p->knoy; ++j)
    {
    // a thin layer on a sloping wall: the part of the wall in the pressure force is that of the pressure in the cell
    // centres, and with the surface and the wall in the same cells theta times the open part is not the water of the
    // face. All of the water of a layer that slides down has the acceleration d, m d is its force. The difference
    // held a layer of one cell back, on 1:3 it was 17 % too slow.
    // Nothing up to 1.5 cells of water, all from 2.5 (a step or a vertical wall next to the column: as before)
    double thin = 1.0;

    if(walls)
    {
        const double dh = std::fabs(wall(i+di,j+dj) - wall(i-di,j-dj));

        if(dh>1.0e-6 && dh<3.0)
        {
            double h = 0.0;
            for(int k=0; k<p->knoz; ++k)
            h += fmass[c][cell_index(p,i,j,k)]/cellvolume(p,i,j,k);

            thin = std::max(0.0,std::min(1.0,h-1.5));
        }
    }

    for(int k=0; k<p->knoz; ++k)
    {
        const int n = cell_index(p,i,j,k);
        const double m = fmass[c][n];
        const double mb = (k==0 && p->ZN[marge]<=zglo_s) ? fmass[c][cell_index(p,i,j,-1)] : 0.0;

        if(flag[n]<=0)
        {
        add(i,j,k,0.0,m+mb,(m+mb)*column_weight(p,a,i,j,k,di,dj),false);
        continue;
        }

        const bool out = (p->X10>0 || pic_dem_bodies(p)) && std::min(a->fb(i,j,k),a->fb(i+di,j+dj,k))<p->DXM;
        double s = 0.0;

        if(!(p->D1!=2 && fbh(i,j,k)>1.0e-6))
        {
            const double f0 = a->phi(i,j,k), f1 = a->phi(i+di,j+dj,k);
            const bool w0 = f0>=wet, w1 = f1>=wet;
            // in a rotating tank also without the acceleration of the rotation
            const double rt = c==0 ? (p->B192==1 ? tank_s(p,1,p->XN[i+1+marge]-p->B192_3,p->ZP[k+marge]-p->B192_4,
                                                          0.25*(a->w(i,j,k)+a->w(i+1,j,k)+a->w(i,j,k-1)+a->w(i+1,j,k-1))) : 0.0)
                                   : (p->B191==1 ? tank_s(p,0,p->YN[j+1+marge]-p->B191_3,p->ZP[k+marge]-p->B191_4,
                                                          0.25*(a->w(i,j,k)+a->w(i,j+1,k)+a->w(i,j,k-1)+a->w(i,j+1,k-1))) : 0.0);
            const double d = e.V[n] - o.V[n] - dg - rt*(dtvelocity>0.0 ? dtvelocity : p->dt);

            if(!w0 && !w1)
            s = -m*d;
            else
            if(!(w0 && w1 && a->phi(i,j,k+1)>=wet && a->phi(i+di,j+dj,k+1)>=wet
                          && a->phi(i,j,k-1)>=wet && a->phi(i+di,j+dj,k-1)>=wet))
            {
            const double theta = (w0 && w1) ? 1.0 : std::max(1.0e-3, w0 ? f0/(f0-f1) : f1/(f1-f0));
            const double V = (c==0 ? p->DXP[i+marge] : p->DXN[i+marge])*p->DZN[k+marge]
                           *(p->j_dir==1 ? (c==1 ? p->DYP[j+marge] : p->DYN[j+marge]) : 1.0);

            s = (theta*V*solid_face_aperture(p,a,i,j,k,di,dj,0) - m)*d;
            }
        }

        add(i,j,k,thin*s+(clip[c].empty() ? 0.0 : clip[c][n]),m+mb,(m+mb)*column_weight(p,a,i,j,k,di,dj),out);
    }
    }
    };

    // (add writes to the column of the face only; with the mesh refinement to those of level 0, of several planes)
    if(amr)
    one(part,0,p->knox);
    else
    planes(p,part);
}

// after the momentum step, before the particles move: the FLIP / PIC update of their velocity
void pic_f::g2p(lexer *p, fdm *a)
{
    pic_lap lap(pic_lap::TOPARTICLES);

    // the time over which the velocities went (N 40 5: momentum_rk::step_ssp)
    const double dtv = dtvelocity>0.0 ? dtvelocity : p->dt;

    const double far = -2.0*p->DXM;

    // on the device (N 60), with the displacements for pic_f::move
    std::vector<pic_data> Q;
    if(dev_check() && dev_use(p))
    Q = dev_copy();

    if(dev_g2p(p,a,dtv))
    {
        if(dev_check())
        {
        for(auto &q : Q)
        g2p_one(p,a,q,dtv,far);
        dev_say("faces to particles",dev_copy(),Q);
        }
        return;
    }

    dev_host();

    each([&](size_t s, size_t e)
    {
    for(size_t n=s; n<e; ++n)
    g2p_one(p,a,P[n],dtv,far);
    });
}

void pic_f::g2p_one(lexer *p, fdm *a, pic_data &q, double dtv, double far)
{
    const places at = locate(p,q.x,q.y,q.z);

    // single phase (F 81 1): a particle more than 2 cells away from the water (spray, a drop) is
    // beyond the velocities extended into the air (3 layers, 0 beyond, pic_f::air_velocity): it
    // flies on under gravity with its own velocity (pic_f::move) until it comes back to the water
    if(single ? (q.d>0.0 || value(p,a->phi,4,at)<far) : ballistic(p,a,q))
    {
    const double qu = q.u, qv = q.v, qw = q.w;
    q.u += dtv*(a->gi + tank_s(p,1,q.x-p->B192_3,q.z-p->B192_4,qw));
    q.v = p->j_dir==1 ? q.v + dtv*(a->gj + tank_s(p,0,q.y-p->B191_3,q.z-p->B191_4,qw)) : 0.0;
    q.w += dtv*(a->gk + tank_z(p,1,q.x-p->B192_3,q.z-p->B192_4,qu) + tank_z(p,0,q.y-p->B191_3,q.z-p->B191_4,qv));
    const bool rest = drop_stop(p,a,q);

        // the drops for pic_air: one lump of the water of the particle when it leaves the water
        if(inair)
        {
        q.d = std::fabs(q.d);

        if(q.d==0.0)
        q.d = p->j_dir==1 ? std::cbrt(6.0*q.vol/PI) : std::sqrt(4.0*q.vol/PI);

        if(rest)
        q.d = -q.d;
        }

        for(int m=0; m<9; ++m)
        q.b[m] = 0.0;

    return;
    }

    q.d = 0.0;

    double un,vn,wn;
    if(single)
    value3(p,*uw,*vw,*ww,at,un,vn,wn);
    else
    velocity(p,a,q.x,q.y,q.z,un,vn,wn);

    // F 77 1: APIC, the velocity of the water at the particle and its gradients
    const double c = p->F77==1 ? 0.0 : p->F82;

    const double du = c>0.0 ? un - value(p,*uo,1,at) : 0.0;
    const double dv = (c>0.0 && p->j_dir==1) ? vn - value(p,*vo,2,at) : 0.0;
    const double dw = c>0.0 ? wn - value(p,*wo,3,at) : 0.0;

    q.u = c*(q.u + du) + (1.0-c)*un;
    q.v = p->j_dir==1 ? c*(q.v + dv) + (1.0-c)*vn : 0.0;
    q.w = c*(q.w + dw) + (1.0-c)*wn;

    if(apic)
    affine(p,q,at);

    // a drop at a solid: no gradient (from its own velocity on the open faces and that extended to the closed ones),
    // and no velocity into the wall
    double fd, nd[3];

    if(drop_at_solid(p,a,q,at,fd,nd))
    {
        for(int m=0; m<9; ++m)
        q.b[m] = 0.0;

        if(fd<0.5*p->DXM)
        {
        const double vn = std::min(0.0, q.u*nd[0] + q.v*nd[1] + q.w*nd[2]);

        q.u -= vn*nd[0];
        q.v -= vn*nd[1];
        q.w -= vn*nd[2];
        }
    }

    // a thin film on a wall, without a cell in the water over it: no pressure holds it there, and
    // its velocity into the wall grew with gravity from step to step (2.5 m/s at the dry beach
    // after 3 s, the time step with it). It is stopped at the wall
    if(single && solid_walls(p))
    {
        const int ci = std::min(std::max(cell(p->XN,p->knox,q.x),0),p->knox-1);
        const int cj = p->j_dir==1 ? std::min(std::max(cell(p->YN,p->knoy,q.y),0),p->knoy-1) : 0;
        const int ck = std::min(std::max(cell(p->ZN,p->knoz,q.z),0),p->knoz-1);
        double f, nn[3];

        if(!pic_gfm_water(p,a,ci,cj,ck) && !pic_gfm_water(p,a,ci,cj,ck+1)
           && solid_distance(p,a,q.x,q.y,q.z,f,nn) && f<0.5*p->DXM)
        {
        const double vn = std::min(0.0, q.u*nn[0] + q.v*nn[1] + q.w*nn[2]);

        q.u -= vn*nn[0];
        q.v -= vn*nn[1];
        q.w -= vn*nn[2];

            for(int m=0; m<3; ++m)
            {
            const double bn = nn[0]*q.b[m] + nn[1]*q.b[3+m] + nn[2]*q.b[6+m];

            q.b[m] -= bn*nn[0];
            q.b[3+m] -= bn*nn[1];
            q.b[6+m] -= bn*nn[2];
            }
        }
    }
}

// F 81 1: a particle within a cell of a solid and more than a cell away from the water, a drop on the brace of a jacket.
// The faces around it have its own velocity where they are open, and that extended from there where the solid
// closes them. The step from the one to the other is no gradient of the water: with it, and with the difference of the
// two at its place before and after the volume correction (pic_f::volume_move), its velocity grew by a factor of 1.3
// per step (250 m/s). f, n: the distance to the solid and its normal
bool pic_f::drop_at_solid(lexer *p, fdm *a, const pic_data &q, const places &at, double &f, double *n)
{
    return single && (insolid || intopo) && value(p,a->phi,4,at)<-p->DXM && solid_distance(p,a,q.x,q.y,q.z,f,n);
}

// F 81 1: a drop that flies on its own (pic_f::ballistic) and has come down on the floor of the domain, a solid or a
// floating body stays there: no velocity into it. Its position is held outside (pic_f::domain, slide, push_out), but
// its velocity grew with gravity from step to step, and the time step went down with it (a drop left on the crest of
// a low structure after the overtopping: 11 m/s after 1.2 s, 14 times smaller steps)
bool pic_f::drop_stop(lexer *p, fdm *a, pic_data &q)
{
    const double h = 0.5*p->DXM;
    bool rest = q.z-zglo_s<h;

    if(q.z-zglo_s<h)
    q.w = std::max(q.w,0.0);
    if(zglo_e-q.z<h)
    q.w = std::min(q.w,0.0);

    auto stop = [&](const double *nn)
    {
        const double vn = std::min(0.0, q.u*nn[0] + q.v*nn[1] + q.w*nn[2]);

        q.u -= vn*nn[0];
        q.v -= vn*nn[1];
        q.w -= vn*nn[2];
    };

    double f, nn[3];

    // (with the direct forcing of the solids, D 1 1, as with the cut cells, D 1 2: pic_f::slide holds the drop
    // outside of both)
    if(solid_distance(p,a,q.x,q.y,q.z,f,nn) && f<h)
    {
    stop(nn);
    rest = true;
    }

    if((p->X10>0 || pic_dem_bodies(p)) && ipol(p,a->fb,4,q.x,q.y,q.z)<h)
    {
        const double d = 0.5*p->DXM;
        nn[0] = ipol(p,a->fb,4,q.x+d,q.y,q.z) - ipol(p,a->fb,4,q.x-d,q.y,q.z);
        nn[1] = p->j_dir==1 ? ipol(p,a->fb,4,q.x,q.y+d,q.z) - ipol(p,a->fb,4,q.x,q.y-d,q.z) : 0.0;
        nn[2] = ipol(p,a->fb,4,q.x,q.y,q.z+d) - ipol(p,a->fb,4,q.x,q.y,q.z-d);
        const double l = std::sqrt(nn[0]*nn[0] + nn[1]*nn[1] + nn[2]*nn[2]);

        if(l>1.0e-12)
        {
        nn[0] /= l;
        nn[1] /= l;
        nn[2] /= l;
        stop(nn);
        rest = true;
        }
    }

    return rest;
}

// F 81 1: a particle more than 2 cells away from the water
bool pic_f::ballistic(lexer *p, fdm *a, const pic_data &q) const
{
    if(single)
    return q.d>0.0 || ipol(p,a->phi,4,q.x,q.y,q.z) < -2.0*p->DXM;

    // F 81 2: a drop too small for a face in the water, and away from the velocity of the water extended into the
    // air. With the velocity of the grid there, that of the air, it came back to the water with the speed of the air
    // blown out between the fragments and the mass of the water: a dam break in a closed box went to hundreds of m/s
    for(int c=0; c<3; ++c)
    if((c!=1 || p->j_dir==1) && !reach[c].empty())
    {
        int ii[8], jj[8], kk[8];
        double ww[8];
        const int n = stencil(p,c+1,q.x,q.y,q.z,ii,jj,kk,ww);
        double w = 0.0;

        for(int m=0; m<n; ++m)
        if(reach[c][cell_index(p,ii[m],jj[m],kk[m])]==1)
        w += ww[m];

        if(w<=1.0e-6)
        return true;
    }

    return false;
}

// APIC: the gradients of the water velocity (extended into the air) at the particle
void pic_f::affine(lexer *p, pic_data &q, const places &at)
{
    field &fu = *uw;
    field &fv = *vw;
    field &fw = *ww;

    gradient(p,fu,1,at,q.b);

    if(p->j_dir==1)
    gradient(p,fv,2,at,q.b+3);
    else
    q.b[3] = q.b[4] = q.b[5] = 0.0;

    gradient(p,fw,3,at,q.b+6);

    // F 81 2: next to a face with the velocity of the air no gradient (pic_f::ipol_water)
    if(!single)
    for(int c=0; c<3; ++c)
    if((c!=1 || p->j_dir==1) && !reach[c].empty())
    {
        int ii[8], jj[8], kk[8];
        double ww[8];
        const int n = stencil(p,c+1,q.x,q.y,q.z,ii,jj,kk,ww);
        bool all = true;

        for(int m=0; m<n; ++m)
        if(reach[c][cell_index(p,ii[m],jj[m],kk[m])]==0)
        all = false;

        if(!all)
        q.b[3*c] = q.b[3*c+1] = q.b[3*c+2] = 0.0;
    }
}

// momentum_rk: no convection on the faces in the water (the particles carry the momentum there)
void pic_f::mask_convection(lexer *p, fdm *a, int c, const double *before, field &F)
{
    const int di = c==0, dj = c==1, dk = c==2;

    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    if(0.5*(a->phi(i,j,k) + a->phi(i+di,j+dj,k+dk)) >= 0.0)
    {
        const int g = cell_index(p,i,j,k);
        F.V[g] = before[g];
    }
}
