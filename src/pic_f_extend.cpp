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
#include<cstdint>
#include<cstring>
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"field1.h"
#include"field2.h"
#include"field3.h"
#include"pic_gfm.h"
#include"solid_closed.h"
#include<algorithm>
#include<utility>
#include<vector>

// The velocity of the water for the particles (F 81 1, 2; Kelly et al. 2015, section 3.3):
// a velocity face is in the water when phi at the face (the mean of its two cells) is >= 0;
// the faces in the air get, layer by layer (3 layers), the mean over the directions in which the
// neighbour face of the same component is in the water or got a value in an earlier layer: the
// linear extrapolation from that face and the next one, if that has a value too, else the
// neighbour's value (a constant extension moved the surface of a rotating disk by a cell per turn). The particles
// close to the surface then move with the water, not with the light air of the two-phase
// velocity, whose spurious velocities at the interface would otherwise move the surface.
// The layers run over the faces of the subdomain; after each the values (gcval 10, 11, 12) and the
// marks of the faces of the ghost cells come from the neighbours, so the layers do not depend on the
// decomposition (marked from phi in the ghost cells alone, the third layer at a subdomain boundary
// lacked the cells beyond the margin).

// eight marks at once
namespace
{
inline uint64_t get8(const char *c)
{
    uint64_t w;
    std::memcpy(&w,c,8);
    return w;
}

inline bool any8(const char *c)
{
    return get8(c)!=0;
}
}

void pic_f::water_velocity(lexer *p, fdm *a, ghostcell *pgc)
{
    // single phase: the faces next to the water from the projection, the others as in air_velocity
    extend(p,a,pgc,a->u,*uw,0,3,single);
    extend(p,a,pgc,a->v,*vw,1,3,single);
    extend(p,a,pgc,a->w,*ww,2,3,single);
    wall_velocity(p,a,pgc);
}

// F 81 1 with closed solids and bed (D 1 2, D 32): the velocity extended into them (pic_f::extend) along
// the wall only, v - (v.n) n with the normal n of the wall. With its normal part the particles at a bed
// kept a velocity into it, and in the thin film at the water line of a beach it grew to 2 m/s in 2 s
//
// The walls of the domain: the velocity along them goes on unchanged into their ghost faces. The particles in
// the half cell at a wall take up to half of their velocity from there; with the ghost values of the
// no-slip wall that part of the pressure force was lost, 1/8 of a cell of water at the bottom (a bore of
// 0.2 m into 0.05 m of water: 2.5 % of its momentum with 8 cells of 25 mm). The friction of the wall
// stays in the diffusion and the wall law of the grid
void pic_f::wall_velocity(lexer *p, fdm *a, ghostcell *pgc)
{
    if(!single)
    return;

    wall_ghost(p);
    inflow_ghost(p,a);

    if(!solid_walls(p))
    return;

    std::vector<std::pair<int,double>> val[3];
    wall_values(p,a,val);

    for(int c=0; c<3; ++c)
    {
        if(c==1 && p->j_dir==0)
        continue;

        field &e = c==0 ? static_cast<field&>(*uw) : (c==1 ? static_cast<field&>(*vw) : static_cast<field&>(*ww));

        for(const auto &q : val[c])
        e.V[q.first] = q.second;

        if(c==0)
        cfd_host_start(p,pgc,e,10,0);
        if(c==1)
        cfd_host_start(p,pgc,e,11,1);
        if(c==2)
        cfd_host_start(p,pgc,e,12,2);
    }

    wall_ghost(p);
    inflow_ghost(p,a);
}

// component m of the velocity at the closed face (i,j,k) of component c: the mean of the four faces of m around it. Those
// closed and not next to an open face at the water lie deeper in the solid and have no velocity of the water (layers 2, 3 of
// the extension), but one of the four is such a face at every wall across the grid. With it the part taken out as the normal
// one was off by up to a tenth of the velocity along the wall. The particles at the wall took this over in every step,
// with the same sign in all cells of a wall at 45 degrees: a sheet of 2 cells went down it 15 % too slow to 22 % too fast.
// In its place the value that makes the four linear: at 45 degrees v is then the mean of the two at the same distance
void pic_f::wall_mean(lexer *p, fdm *a, int i, int j, int k, int c, int m, double &v)
{
    const field &e = ext(m);
    const int C[3] = {c==0, c==1, c==2}, M[3] = {m==0, m==1, m==2};
    const double wet = PIC_GFM_WET*p->DXM;

    // the face of component m of cell (x,y,z) is in the water
    auto open = [&](int x, int y, int z)
    {
        return !solid_face_closed(p,a,x,y,z,M[0],M[1],M[2])
            && (a->phi(x,y,z)>=wet || a->phi(x+M[0],y+M[1],z+M[2])>=wet);
    };

    double val[2][2];
    bool use[2][2];
    int cnt=0;

    // the cells on both sides of the face, their faces at the low and the high side in m
    for(int q=0; q<2; ++q)
    for(int r=0; r<2; ++r)
    {
        const int x = i+q*C[0]-(1-r)*M[0], y = j+q*C[1]-(1-r)*M[1], z = k+q*C[2]-(1-r)*M[2];

        val[q][r] = e.V[cell_index(p,x,y,z)];
        use[q][r] = !solid_face_closed(p,a,x,y,z,M[0],M[1],M[2])
                 || open(x-1,y,z) || open(x+1,y,z) || open(x,y,z-1) || open(x,y,z+1)
                 || (p->j_dir==1 && (open(x,y-1,z) || open(x,y+1,z)));
        cnt += use[q][r];
    }

    if(cnt==0 || cnt==4)
    return;

    const double w1 = c==0 ? 0.5*p->DXN[i+marge]/p->DXP[i+marge]
                   : (c==1 ? 0.5*p->DYN[j+marge]/p->DYP[j+marge] : 0.5*p->DZN[k+marge]/p->DZP[k+marge]);
    const double w[2] = {0.5*(1.0-w1), 0.5*w1};

    double sum=0.0, sw=0.0;

    for(int q=0; q<2; ++q)
    for(int r=0; r<2; ++r)
    if(use[q][r] || cnt==3)
    {
        sum += w[q]*(use[q][r] ? val[q][r] : val[1-q][r] + val[q][1-r] - val[1-q][1-r]);
        sw += w[q];
    }

    v = sum/sw;
}

// the velocities along the wall at the closed faces: index and value per component.
// Next to a cell in the air the water may leave the wall, as no pressure holds it there (pic_f::wall_release): only
// the velocity into the wall is taken out. The particles in the upper half cell of a jet take a part of their velocity
// from the face of the wall above the edge it leaves (a gate): with 0 there they were slowed down, and
// the momentum of the jet depended on the time step
void pic_f::wall_values(lexer *p, fdm *a, std::vector<std::pair<int,double>> *val)
{
    for(int c=0; c<3; ++c)
    {
        if(c==1 && p->j_dir==0)
        continue;

        const int di = c==0, dj = c==1, dk = c==2;
        std::vector<std::vector<std::pair<int,double>>> row(p->knox);

        planes(p,[&](int i0, int i1)
        {
        for(int i=i0; i<i1; ++i)
        for(int j=0; j<p->knoy; ++j)
        for(int k=0; k<p->knoz; ++k)
        {
            const int g = cell_index(p,i,j,k);

            if(layer[c].empty() || layer[c][g]==0 || !solid_face_closed(p,a,i,j,k,di,dj,dk))
            continue;

            double X[3], f, n[3];
            node(p,c+1,i,j,k,X);

            if(!solid_distance(p,a,X[0],X[1],X[2],f,n,true))
            continue;

            double v[3];
            velocity(p,a,X[0],X[1],X[2],v[0],v[1],v[2]);

            for(int m=0; m<3; ++m)
            if(m!=c && (m!=1 || p->j_dir==1))
            wall_mean(p,a,i,j,k,c,m,v[m]);

            double vn = v[0]*n[0] + v[1]*n[1] + v[2]*n[2];

            // the cell on the side of the fluid
            if(a->phi.V[n[c]>0.0 ? cell_index(p,i+di,j+dj,k+dk) : g]<PIC_GFM_WET*p->DXM)
            vn = std::min(vn,0.0);

            row[i].push_back(std::make_pair(g,v[c]-vn*n[c]));
        }
        });

        for(const auto &r : row)
        val[c].insert(val[c].end(),r.begin(),r.end());
    }
}

// the tangential velocities in the ghost faces of the walls of the domain: bottom, top, the sides in y and,
// where they are walls (C 11, C 14: 3, 21), the ends in x. A drop at an end wall hung there with the ghost
// values of the no-slip wall
void pic_f::wall_ghost(lexer *p)
{
    const int i0 = -fmarg, i1 = p->knox+fmarg;
    const int j0 = p->j_dir==1 ? -fmarg : 0, j1 = p->j_dir==1 ? p->knoy+fmarg : 1;

    const bool bottom = p->ZN[marge]<=zglo_s && p->periodic3==0;
    const bool top = p->ZN[p->knoz+marge]>=zglo_e && p->periodic3==0;

    for(int c=0; c<2; ++c)
    {
        if(c==1 && p->j_dir==0)
        continue;

        field &e = c==0 ? static_cast<field&>(*uw) : static_cast<field&>(*vw);

        for(int i=i0; i<i1; ++i)
        for(int j=j0; j<j1; ++j)
        {
            if(bottom)
            e.V[cell_index(p,i,j,-1)] = e.V[cell_index(p,i,j,0)];
            if(top)
            e.V[cell_index(p,i,j,p->knoz)] = e.V[cell_index(p,i,j,p->knoz-1)];
        }
    }

    const bool end_s = p->XN[marge]<=xglo_s && p->periodic1==0 && (p->bcside1==3 || p->bcside1==21);
    const bool end_e = p->XN[p->knox+marge]>=xglo_e && p->periodic1==0 && (p->bcside4==3 || p->bcside4==21);

    for(int c=1; c<3; ++c)
    {
        if(c==1 && p->j_dir==0)
        continue;

        field &e = c==1 ? static_cast<field&>(*vw) : static_cast<field&>(*ww);

        for(int j=j0; j<j1; ++j)
        for(int k=-fmarg; k<p->knoz+fmarg; ++k)
        {
            if(end_s)
            e.V[cell_index(p,-1,j,k)] = e.V[cell_index(p,0,j,k)];
            if(end_e)
            e.V[cell_index(p,p->knox,j,k)] = e.V[cell_index(p,p->knox-1,j,k)];
        }
    }

    if(p->j_dir==0 || p->periodic2==1)
    return;

    const bool side_s = p->YN[marge]<=yglo_s, side_e = p->YN[p->knoy+marge]>=yglo_e;

    for(int c=0; c<3; c+=2)
    {
        field &e = c==0 ? static_cast<field&>(*uw) : static_cast<field&>(*ww);

        for(int i=i0; i<i1; ++i)
        for(int k=-fmarg; k<p->knoz+fmarg; ++k)
        {
            if(side_s)
            e.V[cell_index(p,i,-1,k)] = e.V[cell_index(p,i,0,k)];
            if(side_e)
            e.V[cell_index(p,i,p->knoy,k)] = e.V[cell_index(p,i,p->knoy-1,k)];
        }
    }
}

// F 81 1 (single phase): after a projection the faces between two cells in the air take the
// velocity of the water extended into them (3 layers) and 0 beyond; the faces next to a cell in the
// water keep theirs, the projection (p = 0 at the surface, pic_gfm.cpp) set them. The extension is
// the mean of the neighbour faces, not linear: these velocities go back into the water through the
// particles (pic_f::step_begin), and a linear one grows at the tip of a thin layer step by step.
// 2D dam break: the front ran away at 20 m/s with it (with the wall faces as second faces); without
// those, and limited (minmod) or in the first layer only, still 4-9 m/s spikes in the splashes,
// against 3 m/s with the mean. Sloshing tank at 2 cells per wave height: 2.5 % decay per period
// with the mean, 2.0-2.2 % with the linear variants.
void pic_f::air_velocity(lexer *p, fdm *a, ghostcell *pgc, field &u, field &v, field &w)
{
    if(!single)
    return;

    extend(p,a,pgc,u,u,0,3,true);
    extend(p,a,pgc,v,v,1,3,true);
    extend(p,a,pgc,w,w,2,3,true);
}

// dst = src on the known faces, extended layer by layer into the others (see above). zero (single
// phase): the known faces are those next to a cell in the water (phi >= 0 there), the extension is
// the mean of the neighbours and the rest beyond the layers 0 (the faces in the air that particles
// carry, pic_f::step_begin, keep their velocity there); else the known faces are those with
// phi >= 0 at the face (the mean of its two cells), extended linearly.
void pic_f::extend(lexer *p, fdm *a, ghostcell *pgc, field &src, field &dst, int c, int layers, bool zero)
{
    pic_lap lap(pic_lap::EXTEND);

    const int size = p->imax*p->jmax*p->kmax;

    if(c==1 && p->j_dir==0)
    {
        rows(p,[&](int s, int e) { std::fill(dst.V+s,dst.V+e,0.0); });
        return;
    }

    ext_known(p,a,src,dst,c,zero,zero && &dst!=&src);

    std::vector<char> &known = kn1;
    field &km = marks(c);
    const bool alone = p->M10==1 && p->periodic1==0 && p->periodic2==0 && p->periodic3==0;

    for(int L=0; L<layers; ++L)
    {
        ext_layer(p,dst,c,L,zero);

        if(!alone)
        {
        for(int n=0; n<size; ++n)
        km.V[n] = known[n] ? 1.0 : 0.0;

        pgc->gcparax(p,km,c+1);

        // one rank between two periodic sides
        if(p->periodic1==1)
        pgc->gc_periodic(p,km,c+1,1);
        if(p->periodic2==1 && p->j_dir==1)
        pgc->gc_periodic(p,km,c+1,2);

        for(int n=0; n<size; ++n)
        known[n] = km.V[n]>0.5 ? 1 : 0;
        }

        // (after the first layer only the faces of the new one have changed)
        cfd_host_start(p,pgc,dst,10+c,c,L>0 ? layer[c].data() : nullptr,char(L+1));
    }

    if(!zero && &dst==&ext(c))
    {
        reach[c] = known;

        // 2: beyond the domain, the values of its boundary conditions
        for(int i=-fmarg; i<p->knox+fmarg; ++i)
        for(int j=(p->j_dir==1 ? -fmarg : 0); j<(p->j_dir==1 ? p->knoy+fmarg : 1); ++j)
        for(int k=-fmarg; k<p->knoz+fmarg; ++k)
        {
            const double x = c==0 ? p->XN[i+1+marge] : p->XP[i+marge];
            const double y = c==1 ? p->YN[j+1+marge] : p->YP[j+marge];
            const double z = c==2 ? p->ZN[k+1+marge] : p->ZP[k+marge];
            const double e = 1.0e-6*p->DXM;

            if(x<=xglo_s+e || x>=xglo_e-e || z<=zglo_s+e || z>=zglo_e-e || (p->j_dir==1 && (y<=yglo_s+e || y>=yglo_e-e)))
            reach[c][cell_index(p,i,j,k)] = 2;
        }
    }

    // single phase: the faces around the water that took the velocity of particles (step_begin). The
    // particles in the half cell below the surface and at the front of a breaker give a part of
    // their momentum to the faces in the air next to the water (at a wall: to the faces in the solid).
    // With the extended velocity in place of theirs this part was lost in every step: the front was slowed
    // down to the water behind it, and in the spilling breaker of Ting & Kirby the momentum lost was
    // all that the breaking waves give off, the set-up of the mean water level at the beach was missing.
    // In the first layer they keep the difference (excess) and get the change of the water over the step
    // from the extension; in the others they keep the velocity of the particles and fall with gravity
    if(zero)
    ext_carried(p,a,dst,c,&dst!=&src);

    // the air beyond the layers at rest, but not the faces of the particles: drops and thin sheets
    // without a cell in the water keep their velocity and fall with gravity
    if(zero)
    {
        ext_rest(p,dst,c);

        if(c==0)
        cfd_host_start(p,pgc,dst,10,0);
        if(c==1)
        cfd_host_start(p,pgc,dst,11,1);
        if(c==2)
        cfd_host_start(p,pgc,dst,12,2);
    }
}

field& pic_f::marks(int c)
{
    return c==0 ? static_cast<field&>(*km1) : (c==1 ? static_cast<field&>(*km2) : static_cast<field&>(*km3));
}

field& pic_f::ext(int c)
{
    return c==0 ? static_cast<field&>(*uw) : (c==1 ? static_cast<field&>(*vw) : static_cast<field&>(*ww));
}

field& pic_f::old(int c)
{
    return c==0 ? static_cast<field&>(*uo) : (c==1 ? static_cast<field&>(*vo) : static_cast<field&>(*wo));
}

// dst = src and the known faces (kn1). sol: into the closed solids too
void pic_f::ext_known(lexer *p, fdm *a, field &src, field &dst, int c, bool zero, bool sol)
{
    const int fm = fmarg;
    const int jlo = p->j_dir==1 ? -fm : 0;
    const int jhi = p->j_dir==1 ? p->knoy+fm-1 : 0;
    const int di = c==0, dj = c==1, dk = c==2;

    if(&dst!=&src)
    rows(p,[&](int s, int e) { std::copy(src.V+s,src.V+e,dst.V+s); });

    // the faces closed by the solids and the bed (D 1 2, D 32) are 0 for the projection. The particles
    // take the velocity of the water there as in the air, extended from the open faces: interpolated
    // between the water and 0, a particle at the wall was slowed down and took the momentum out of
    // the water next to it. The way through the wall is closed by pic_f::slide, the friction comes from
    // the wall law and the diffusion
    const bool walls = sol && solid_walls(p);

    // the steps between the neighbours in the arrays
    const int sx = p->jmax*p->kmax, sy = p->kmax, sz = 1;
    const int up = di*sx + dj*sy + dk*sz;
    const double *phi = a->phi.V;

    // the known faces, with the margin (phi is known there); single phase: the cells in the water as
    // for the pressure (pic_gfm_water)
    const double wet = PIC_GFM_WET*p->DXM;
    std::vector<char> &known = kn1;
    clear(p,known,char(0));

    const int ni = p->knox+2*fm-di;

    host_par_if(ni,long(ni)*p->jmax*p->kmax,[&](int i0, int i1)
    {
    for(int i=i0-fm; i<i1-fm; ++i)
    for(int j=jlo; j<=jhi-(p->j_dir==1 ? dj : 0); ++j)
    {
        const int row = cell_index(p,i,j,0);

        // all but the patches of the mesh refinement
        if(!patch)
        {
            const double *f0 = phi+row, *f1 = phi+row+up;
            char *kn = known.data()+row;

            if(zero)
            for(int k=-fm; k<p->knoz+fm-dk; ++k)
            kn[k] = char((f0[k]>=wet) | (f1[k]>=wet));
            else
            for(int k=-fm; k<p->knoz+fm-dk; ++k)
            kn[k] = char(0.5*(f0[k]+f1[k])>=0.0);

            if(walls)
            for(int k=-fm; k<p->knoz+fm-dk; ++k)
            if(kn[k] && solid_face_closed(p,a,i,j,k,di,dj,dk))
            kn[k] = 0;

            continue;
        }

        for(int k=-fm; k<p->knoz+fm-dk; ++k)
        {
            const double f0 = phi[row+k], f1 = phi[row+k+up];

            // a patch of the mesh refinement: the faces around it between two fluid cells have the
            // extended velocity of the coarser level (pic_f_amr::extend)
            const bool around = patch && (i<0 || i>=p->knox || j<0 || j>=p->knoy || k<0 || k>=p->knoz)
                             && p->flag4[row+k]>0 && p->flag4[row+k+up]>0;

            if(!around && (zero ? !(f0>=wet || f1>=wet) : !(0.5*(f0+f1) >= 0.0)))
            continue;

            if(walls && solid_face_closed(p,a,i,j,k,di,dj,dk))
            continue;

            known[row+k] = 1;
        }
    }
    });

    // single phase: what the particles gave to the faces around the water (see below)
    if(zero && !carried[c].empty())
    {
        ext0.resize(size_t(p->imax)*p->jmax*p->kmax);
        const char *cr = carried[c].data();

        rows(p,[&](int s, int e)
        {
        for(int n=s; n<e; n+=8)
        if(n+8>e || any8(cr+n))
        for(int m=n; m<std::min(n+8,e); ++m)
        if(cr[m])
        ext0[m] = dst.V[m];
        });
    }

    clear(p,layer[c],char(0));
}

// layer L of the extension: the faces of this grid next to known ones
void pic_f::ext_layer(lexer *p, field &dst, int c, int L, bool zero)
{
    const int fm = fmarg;
    const int jlo = p->j_dir==1 ? -fm : 0;
    const int jhi = p->j_dir==1 ? p->knoy+fm-1 : 0;
    const int sx = p->jmax*p->kmax, sy = p->kmax, sz = 1;
    double *D = dst.V;
    std::vector<char> &known = kn1;
    std::vector<char> &next = kn2;

    const int st[6] = {-sx, sx, -sz, sz, -sy, sy};      // x, z, y: the order of the sum
    const int nd = p->j_dir==1 ? 6 : 4;

    copy(p,known.data(),next);

    // F 81 2: the largest difference from face to face that goes on into the air
    const double dmax = 0.2*std::sqrt(std::sqrt(p->W20*p->W20 + p->W21*p->W21 + p->W22*p->W22)*p->DXM);

    // the faces of this subdomain; those of the ghost cells, value and mark, from the neighbours
    // (it writes the faces that are not known, and takes values of known ones only)
    planes(p,[&](int i0, int i1)
    {
    for(int i=i0; i<i1; ++i)
    for(int j=0; j<p->knoy; ++j)
    {
        const int row = cell_index(p,i,j,0);

        // eight faces at once: those not known with a known neighbour, a byte each
        for(int k8=0; k8<p->knoz; k8+=8)
        {
        const char *kn = known.data()+row+k8;
        uint64_t w = get8(kn-sx) | get8(kn+sx) | get8(kn-sz) | get8(kn+sz);

        if(nd==6)
        w |= get8(kn-sy) | get8(kn+sy);

        w &= ~get8(kn);

        for(int b=0; w!=0 && b<8 && k8+b<p->knoz; ++b, w>>=8)
        {
            if((w&255)==0)
            continue;

            const int k = k8+b;
            const int f = row+k;

            double sum=0.0;
            int cnt=0;

            // from the neighbour in a direction: linear from the two faces there (F 81 2), else its value
            for(int q=0; q<nd; ++q)
            {
                const int g1 = f+st[q];

                if(!known[g1])
                continue;

                bool two = false;

                if(!zero)
                {
                const int sg = q%2==0 ? -2 : 2;
                const int i2 = i + (q<2 ? sg : 0), k2 = k + (q==2 || q==3 ? sg : 0), j2 = j + (q>3 ? sg : 0);
                two = i2>=-fm && i2<p->knox+fm && k2>=-fm && k2<p->knoz+fm
                   && (p->j_dir==0 || (j2>=jlo && j2<=jhi)) && known[g1+st[q]];
                }

                // the difference to the next face goes on by at most 0.2 sqrt(g dx): below that in waves, the whole of
                // it at the surface of theirs (constant, a sloshing tank lost 0.3 % of its amplitude per period, so
                // nothing). At the front of a dam break and in a splash it is several times that, and with all of it
                // the particles ahead of the water were faster than the water, took it with them, and were faster
                // again in the next step: the energy grew tenfold, hundreds of m/s in 3D with a small time step
                sum += D[g1] + (two ? std::max(-dmax,std::min(dmax,D[g1]-D[g1+st[q]])) : 0.0);
                ++cnt;
            }

            D[f] = sum/double(cnt);
            next[f] = 1;
            layer[c][f] = L+1;
        }
        }
    }
    });

    known.swap(next);
}

void pic_f::ext_carried(lexer *p, fdm *a, field &dst, int c, bool sol)
{
    if(carried[c].empty())
    return;

    const bool walls = sol && solid_walls(p);
    const int di = c==0, dj = c==1, dk = c==2;

    planes(p,[&](int i0, int i1)
    {
    for(int i=i0; i<i1; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0, row=cell_index(p,i,j,0); k<p->knoz; ++k)
    {
        const int f = row+k;

        if(k+8<=p->knoz && k%8==0 && (!any8(carried[c].data()+f) || !any8(layer[c].data()+f)))
        {
        k += 7;
        continue;
        }

        if(!carried[c][f] || layer[c][f]==0)
        continue;

        if(layer[c][f]==1)
        dst.V[f] += excess[c].empty() ? 0.0 : excess[c][f];
        else
        if(!walls || !solid_face_closed(p,a,i,j,k,di,dj,dk))
        dst.V[f] = ext0[f];
    }
    });
}

void pic_f::ext_rest(lexer *p, field &dst, int c)
{
    planes(p,[&](int i0, int i1)
    {
    for(int i=i0; i<i1; ++i)
    for(int j=0; j<p->knoy; ++j)
    {
        const int row = cell_index(p,i,j,0);

        const char *kn = kn1.data()+row, *cr = carried[c].empty() ? kn : carried[c].data()+row;
        double *D = dst.V+row;

        for(int k=0; k<p->knoz; ++k)
        D[k] = (kn[k] | cr[k]) ? D[k] : 0.0;
    }
    });
}
