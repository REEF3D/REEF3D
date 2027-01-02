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
#include"cfd_ghost_device.h"
#include"cfd_share.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"reini.h"
#include"fluid_update.h"
#include"levelset_solid_extend.h"
#include"pic_gfm.h"
#include"cell_index.h"
#include"ioflow.h"
#include<algorithm>
#include<cmath>
#include<iostream>
#include<vector>

// The free surface from the particles (F 81 1, 2): at every cell centre X the particles within
// the kernel radius R = 2 h (h the cell size), kernel k = (1 - d^2/R^2)^3, give the water fraction
//     c(X) = sum_particles k / sum_fluid k
// (each particle and each position with its volume, pic_data::vol) where the sum below runs over the sub-cell positions of the seeding (F 83 per cell and
// direction) around X that are not in a solid: c = 1 in water seeded as at the start, also next
// to solids (they are not counted as air); at the walls of the domain the particles within 3 cells
// have mirror images beyond them, which make c there as away from walls. c = 0.5 at the
// surface of a half-space of particles (the edge of their last layer), whatever the position of
// the surface in the cell. Near the surface (0.01 < c < 0.99, within about 1.7 h of it)
//     phi = h d(c)
// with d(c) the signed distance at which a flat surface gives the water fraction c (a table,
// pic_f::fraction_table): a distance for a flat surface on the lattice of the particles.
// Deeper in the water (c >= 0.99) phi keeps its old value, at least the distance of the edge of
// the band, higher in the air (c <= 0.01) likewise, and cells without particles within R the
// smaller of the old value and -R. In the band the signed distance comes then directly from the zero
// of h d(c) (pic_f::redistance), the reinitialisation of the level set (F 40, F 44 iterations) continues
// it beyond the band (in the narrow band F 48, 6 cells, set in driver_logic_cfd.cpp: on all cells it
// was a third of the time of the 2D dam break), and the density and viscosity follow (the fluid update of the level set). The
// particles of the neighbours near the subdomain boundary come in as a halo (pic_f::halo), so phi
// does not depend on the decomposition.
// (The mean position of the particles, Zhu & Bridson 2005, Chen 2017 eq. 3.21, was tried first:
// it falls off nonlinearly across the surface, so its zero between the cell centres and after
// the reinitialisation moved by up to 0.2 h with the position of the surface in the cell; a linear
// map of c, (c - 0.5) h / slope, was off by up to 2 % of a distance next to the surface, which in
// still water started currents.)

namespace
{
const double KR = 2.0;      // kernel radius in cells
const double FULL = 0.99;   // water fraction from which a cell is in the water
const double EMPTY = 0.01;  // water fraction up to which a cell is in the air

double cellsize(lexer *p, int m, int i, int j, int k)
{
    if(p->j_dir==1)
    return std::cbrt(p->DXN[i+m]*p->DYN[j+m]*p->DZN[k+m]);

    return std::sqrt(p->DXN[i+m]*p->DZN[k+m]);
}
}

int pic_f::lid(lexer *p, int i, int j, int k) const
{
    return (i*p->knoy + j)*p->knoz + k;
}

// The water fraction across the surface of a half-space of particles (F 83 per cell and
// direction, below z = 0) at the height z0 (in cells) above the surface, the mean over the
// lateral position in the lattice of the particles: ctab_c falls from 1 to 0 as ctab_d = z0
// goes from -R to R
void pic_f::fraction_table(lexer *p)
{
    const double R2 = KR*KR;
    const double s = 1.0/double(npd);
    const int m = int(KR/s) + 3;
    const bool d3 = p->j_dir==1;
    const int nd = 161;

    ctab_d.assign(nd,0.0);
    ctab_c.assign(nd,0.0);

    for(int q=0; q<nd; ++q)
    {
        const double z0 = -KR + 2.0*KR*double(q)/double(nd-1);
        double sum=0.0;
        int count=0;

        for(int oa=0; oa<4; ++oa)
        for(int ob=0; ob<(d3?4:1); ++ob)
        {
            const double ox = 0.25*double(oa)*s;
            const double oy = 0.25*double(ob)*s;
            double w=0.0, wf=0.0;

            for(int ix=-m; ix<=m; ++ix)
            for(int iy=(d3?-m:0); iy<=(d3?m:0); ++iy)
            for(int iz=-2*m; iz<=2*m; ++iz)
            {
                const double x = (double(ix)+0.5)*s - ox;
                const double y = d3 ? (double(iy)+0.5)*s - oy : 0.0;
                const double z = (double(iz)+0.5)*s;
                const double kw = kernel(x*x+y*y+(z-z0)*(z-z0), R2);

                wf += kw;

                if(z<0.0)
                w += kw;
            }

            sum += w/wf;
            ++count;
        }

        ctab_d[q] = z0;
        ctab_c[q] = sum/double(count);
    }
}

// the signed distance (in cells, water > 0) at which a flat surface gives the water fraction c
double pic_f::fraction_distance(double c) const
{
    const int nd = int(ctab_c.size());

    if(c>=ctab_c[0])
    return -ctab_d[0];

    if(c<=ctab_c[nd-1])
    return -ctab_d[nd-1];

    int lo=0, hi=nd-1;
    while(hi-lo>1)
    {
        const int mid = (lo+hi)/2;
        if(ctab_c[mid]>c)
        lo = mid;
        else
        hi = mid;
    }

    const double t = (ctab_c[lo]-c)/(ctab_c[lo]-ctab_c[hi]);
    return -(ctab_d[lo] + t*(ctab_d[hi]-ctab_d[lo]));
}

// the table of the water fraction and the kernel sums
void pic_f::phi_ini(lexer *p, fdm *a, ghostcell *pgc)
{
    const double starttime = pgc->timer();

    fraction_table(p);
    dfull = fraction_distance(FULL);
    support(p,a);

    if(p->mpirank==0)
    cout<<"PIC free surface: water fraction of the particles, kernel radius "<<KR<<" cells ("
        <<pgc->timer()-starttime<<" s)"<<endl;
}

// per cell the kernel radius and the kernel sum over the fluid: the sub-cell positions of the
// seeding in the cells around that are not in a solid (pic_f::blocked; with floating bodies,
// X 10, again at every step); beyond the walls of the domain all count (the mirror images)
void pic_f::support(lexer *p, fdm *a)
{
    const int fm = fmarg;
    const int ny = p->j_dir==1 ? npd : 1;
    const int nx_g = p->knox + 2*fm;
    const int ny_g = p->j_dir==1 ? p->knoy + 2*fm : 1;
    const int nz_g = p->knoz + 2*fm;
    const int jlo = p->j_dir==1 ? -fm : 0;
    const int jhi = p->j_dir==1 ? p->knoy+fm-1 : 0;

    // the sub-cell positions in the fluid, cells with the margin
    auto gid = [&](int ci, int cj, int ck) { return ((ci+fm)*ny_g + (cj-jlo))*nz_g + (ck+fm); };
    const size_t ng = size_t(nx_g)*ny_g*nz_g;

    // with floating bodies again in every stage, but only the cells that one of them reaches now or
    // reached the last time (a value of its level set below 0 in the cells the interpolation in
    // pic_f::blocked takes), and the kernel sums of the cells around those that changed. (All cells
    // each time took more than the rest of the step in 3D.) A moving bed: all
    const bool all = fluid.size()!=ng*npc || p->S10>0;

    if(all)
    {
    fluid.assign(ng*npc,0);
    atbody.assign(ng,0);
    }

    std::vector<char> changed(ng,all ? 1 : 0);
    fluidnew = all;

    for(int ci=-fm; ci<p->knox+fm; ++ci)
    for(int cj=jlo; cj<=jhi; ++cj)
    for(int ck=-fm; ck<p->knoz+fm; ++ck)
    {
    const size_t g = size_t(gid(ci,cj,ck));
    char body = 0;

    if(p->X10>0 || pic_dem_bodies(p))
    for(int ni=std::max(ci-1,-fm); ni<=std::min(ci+1,p->knox+fm-1) && !body; ++ni)
    for(int nj=std::max(cj-1,jlo); nj<=std::min(cj+1,jhi) && !body; ++nj)
    for(int nk=std::max(ck-1,-fm); nk<=std::min(ck+1,p->knoz+fm-1); ++nk)
    if(a->fb(ni,nj,nk)<0.0)
    {
    body = 1;
    break;
    }

    const bool todo = all || body || atbody[g];
    atbody[g] = body;

    if(!todo)
    continue;

    for(int qi=0; qi<npd; ++qi)
    for(int qj=0; qj<ny; ++qj)
    for(int qk=0; qk<npd; ++qk)
    {
        const double x = p->XN[ci+marge] + (double(qi)+0.5)/double(npd)*p->DXN[ci+marge];
        const double y = p->j_dir==1 ? p->YN[cj+marge] + (double(qj)+0.5)/double(npd)*p->DYN[cj+marge] : p->YP[cj+marge];
        const double z = p->ZN[ck+marge] + (double(qk)+0.5)/double(npd)*p->DZN[ck+marge];

        // outside the domain: the mirror images of the particles (pic_f::phi_build) fill it
        const bool outside = x<xglo_s || x>xglo_e || z<zglo_s || z>zglo_e || (p->j_dir==1 && (y<yglo_s || y>yglo_e));

        const char in = (!outside && blocked(p,a,x,y,z)) ? 0 : 1;
        char &f = fluid[g*npc + (qi*ny + qj)*npd + qk];

        if(f!=in)
        {
        f = in;
        changed[g] = 1;
        fluidnew = true;
        }
    }
    }

    if(!fluidnew)
    return;

    halfnew = true;
    radmax = -1.0;

    const int n = p->knox*p->knoy*p->knoz;

    if(all)
    {
    cnorm.assign(n,0.0);
    crad.assign(n,0.0);
    }

    // the cells within 3 of a changed one, along one axis after the other
    if(!all)
    {
        const size_t st[3] = {size_t(ny_g)*nz_g, size_t(nz_g), 1};
        const int len[3] = {nx_g,ny_g,nz_g};

        for(int ax=0; ax<3; ++ax)
        {
            const std::vector<char> old = changed;

            for(size_t g=0; g<ng; ++g)
            if(old[g])
            {
                const int at = int((g/st[ax])%len[ax]);

                for(int m=std::max(-3,-at); m<=std::min(3,len[ax]-1-at); ++m)
                changed[g + m*std::ptrdiff_t(st[ax])] = 1;
            }
        }
    }

    for(int ci=0; ci<p->knox; ++ci)
    for(int cj=0; cj<p->knoy; ++cj)
    for(int ck=0; ck<p->knoz; ++ck)
    {
        if(!changed[gid(ci,cj,ck)])
        continue;

        const double h = cellsize(p,marge,ci,cj,ck);
        const double R = KR*h;
        const double R2 = R*R;
        const double X = p->XP[ci+marge];
        const double Y = p->YP[cj+marge];
        const double Z = p->ZP[ck+marge];
        double sw=0.0;

        for(int ni=std::max(ci-3,-fm); ni<=std::min(ci+3,p->knox+fm-1); ++ni)
        for(int nj=(p->j_dir==1 ? std::max(cj-3,-fm) : 0); nj<=(p->j_dir==1 ? std::min(cj+3,p->knoy+fm-1) : 0); ++nj)
        for(int nk=std::max(ck-3,-fm); nk<=std::min(ck+3,p->knoz+fm-1); ++nk)
        {
            const size_t base = size_t(gid(ni,nj,nk))*npc;
            const double vq = cellvolume(p,ni,nj,nk)/double(npc);

            for(int qi=0; qi<npd; ++qi)
            for(int qj=0; qj<ny; ++qj)
            for(int qk=0; qk<npd; ++qk)
            {
                if(!fluid[base + (qi*ny + qj)*npd + qk])
                continue;

                const double x = p->XN[ni+marge] + (double(qi)+0.5)/double(npd)*p->DXN[ni+marge];
                const double y = p->j_dir==1 ? p->YN[nj+marge] + (double(qj)+0.5)/double(npd)*p->DYN[nj+marge] : Y;
                const double z = p->ZN[nk+marge] + (double(qk)+0.5)/double(npd)*p->DZN[nk+marge];

                sw += vq*pore(p,a,x,y,z)*kernel((x-X)*(x-X) + (y-Y)*(y-Y) + (z-Z)*(z-Z), R2);
            }
        }

        const int l = lid(p,ci,cj,ck);
        crad[l] = R;
        cnorm[l] = sw;
    }
}

// first: the first of the two builds of the step with N 40 5, before the volume correction: that needs phi in the band
// around the surface only: the reinitialisation within 3 cells of it (without it a sloshing tank lost 1.5 % of its energy
// per period, with it nothing)
void pic_f::phi_build(lexer *p, fdm *a, ghostcell *pgc, bool stage, bool first)
{
    const double starttime = pgc->timer();

    phi_band(p,a,pgc);
    phi_rest(p,a,pgc,stage,first);

    // N 60: the level set the schemes have on the device is the one before
    cfd_share::drop(cfd_share::PHI);

    phitime += pgc->timer() - starttime;
}

double pic_f::largest_radius()
{
    if(radmax<0.0)
    {
    radmax = 0.0;
    for(double r : crad)
    radmax = std::max(radmax,r);
    }

    return radmax;
}

void pic_f::phi_band(lexer *p, fdm *a, ghostcell *pgc)
{
    pic_lap lap(pic_lap::FRACTION);

    // floating bodies (X 10): the fluid around them changes
    if((p->X10>0 || pic_dem_bodies(p)) && p->count>0)
    support(p,a);

    const int n = p->knox*p->knoy*p->knoz;
    std::vector<double> &sw = tmp_sw;
    filled(sw,size_t(n),0.0);

    // the largest kernel radius
    const double rm = largest_radius();
    const double rm2 = rm*rm;

    std::vector<double> &crad2 = tmp_r2;
    crad2.resize(n);
    host_range(long(n),[&](long s, long e)
    {
    for(long l=s; l<e; ++l)
    crad2[l] = crad[l]>0.0 ? crad[l]*crad[l] : 1.0e-300;
    });

    std::vector<double> H;
    halo(p,pgc,H);

    // the cells deep in the water, and the cells whose particles only reach such cells
    phi_deep(p,a,H);
    const int fm = fmarg, nyg = p->j_dir==1 ? p->knoy+2*fm : 1, nzg = p->knoz+2*fm, fj = p->j_dir==1 ? fm : 0;

    auto clampc = [&](int c, int nc) { return std::max(-fm,std::min(c,nc+fm-1)); };

    // the particles of this rank and the halo: their kernel weights at the cell centres around
    // (of the cells lo ... hi-1 along x)
    auto deposit = [&](int lo, int hi, double x, double y, double z, double vol) __attribute__((noinline))
    {
        const int ci = clampc(cellat(p,0,x),p->knox);

        if(ci+3<lo || ci-3>=hi)
        return;

        const int cj = p->j_dir==1 ? clampc(cellat(p,1,y),p->knoy) : 0;
        const int ck = clampc(cellat(p,2,z),p->knoz);

        if(!inner.empty() && inner[(size_t(ci+fm)*nyg + cj+fj)*nzg + ck+fm])
        return;

        // the cells within the largest radius
        int k0 = std::max(ck-3,0), k1 = std::min(ck+3,p->knoz-1);
        while(k0<k1 && z-p->ZP[k0+marge]>=rm)
        ++k0;
        while(k1>k0 && p->ZP[k1+marge]-z>=rm)
        --k1;
        const int nk = k1-k0+1;
        double dz2[7];

        for(int tk=k0; tk<=k1; ++tk)
        {
        const double dz = z - p->ZP[tk+marge];
        dz2[tk-k0] = dz*dz;
        }

        for(int ti=std::max(ci-3,lo); ti<=std::min(ci+3,hi-1); ++ti)
        {
            const double dx = x - p->XP[ti+marge];

            if(dx*dx>=rm2)
            continue;

            for(int tj=(p->j_dir==1 ? std::max(cj-3,0) : 0); tj<=(p->j_dir==1 ? std::min(cj+3,p->knoy-1) : 0); ++tj)
            {
                const double dy = p->j_dir==1 ? y - p->YP[tj+marge] : 0.0;
                const double dh2 = dx*dx + dy*dy;

                if(dh2>=rm2)
                continue;

                const int l0 = lid(p,ti,tj,k0);
                double *s = &sw[l0];
                const double *R2 = &crad2[l0];

                #pragma omp simd
                for(int m=0; m<nk; ++m)
                {
                    const double q = 1.0 - (dh2 + dz2[m])/R2[m];
                    s[m] += q>0.0 ? vol*(q*q*q) : 0.0;
                }
            }
        }
    };

    // with the mirror images across the walls of the domain within 3 cells of them: the water
    // fraction of a flat surface is then the same next to a wall as away from it
    double band[3] = {0.0,0.0,0.0};
    for(int ci=0; ci<p->knox; ++ci)
    band[0] = std::max(band[0], 3.0*p->DXN[ci+marge]);
    for(int cj=0; cj<p->knoy; ++cj)
    band[1] = std::max(band[1], 3.0*p->DYN[cj+marge]);
    for(int ck=0; ck<p->knoz; ++ck)
    band[2] = std::max(band[2], 3.0*p->DZN[ck+marge]);

    auto images = [&](int lo, int hi, double x, double y, double z, double vol)
    {
        double xs[2] = {x,x}, ys[2] = {y,y}, zs[2] = {z,z};
        int nx=1, ny=1, nz=1;

        if(x-xglo_s<band[0])
        {
        // B 60: no images across the inflow, its particles are in the ghost cells (pic_f_inflow.cpp)
        if(!inflowsrc)
        xs[nx++] = 2.0*xglo_s - x;
        }
        else if(xglo_e-x<band[0])
        {
        if(!outflowsrc)
        xs[nx++] = 2.0*xglo_e - x;
        }

        if(p->j_dir==1)
        {
        if(y-yglo_s<band[1])
        ys[ny++] = 2.0*yglo_s - y;
        else if(yglo_e-y<band[1])
        ys[ny++] = 2.0*yglo_e - y;
        }

        if(z-zglo_s<band[2])
        zs[nz++] = 2.0*zglo_s - z;
        else if(zglo_e-z<band[2])
        zs[nz++] = 2.0*zglo_e - z;

        for(int a1=0; a1<nx; ++a1)
        for(int a2=0; a2<ny; ++a2)
        for(int a3=0; a3<nz; ++a3)
        deposit(lo,hi,xs[a1],ys[a2],zs[a3],vol);
    };

    // F 76 1: in the stages of the step a particle may be beyond an open boundary (pic_f::stage),
    // it has left the water of the domain (the particles of the inflow in its ghost cells, B 60, count)
    auto beyond = [&](double x)
    {
        return (x>=xglo_e && (!outflowsrc || x>p->XN[p->knox+marge+3])) || (x<xglo_s && (!inflowsrc || x<p->XN[marge-3]));
    };

    auto sums = [&]()
    {
    slabs(p,0,p->knox,4,band[0],[&](int lo, int hi, auto part)
    {
        part([&](const pic_data *q, const pic_data *e)
        {
            for(; q<e; ++q)
            if(!beyond(q->x))
            images(lo,hi,q->x,q->y,q->z,q->vol);
        });
    });
    };

    // on the device (N 60)
    if(H.empty() && dev_fraction(p,sw,kernel_reach(p)))
    {
        // (those in the ghost cells of the boundary)
        dev_beside(p,[&](const pic_data &q)
        {
            if(!beyond(q.x))
            images(0,p->knox,q.x,q.y,q.z,q.vol);
        });

        if(dev_check())
        {
        std::vector<double> d(n,0.0);
        d.swap(sw);
        sums();
        for(int l=0; l<n; ++l)
        if(!deep.empty() && deep[l])
        sw[l] = d[l] = 0.0;
        dev_say("water fraction",d,sw);
        d.swap(sw);
        }
    }
    else
    sums();

    for(size_t m=0; m+NH<=H.size(); m+=NH)
    if(!beyond(H[m]))
    images(0,p->knox,H[m],H[m+1],H[m+2],H[m+3]);

    // the new level set: near the surface from the water fraction, the old one extended elsewhere
    std::vector<char> &inband = sband;
    filled(inband,size_t(n),char(0));

    planes(p,[&](int i0, int i1)
    {
    for(int ci=i0; ci<i1; ++ci)
    for(int cj=0; cj<p->knoy; ++cj)
    for(int ck=0; ck<p->knoz; ++ck)
    {
        if(p->flag4[(ci-p->imin)*p->jmax*p->kmax + (cj-p->jmin)*p->kmax + ck-p->kmin]<0)
        continue;

        const int l = lid(p,ci,cj,ck);
        const double R = crad[l];
        const double h = R/KR;
        double &phi = a->phi(ci,cj,ck);

        if(!deep.empty() && deep[l])
        {
        phi = std::max(phi,h*dfull);
        continue;
        }

        if(sw[l]<=0.0 || cnorm[l]<=0.0)
        {
        phi = std::min(phi,-R);
        continue;
        }

        const double c = sw[l]/cnorm[l];
        const double val = h*fraction_distance(c);

        // beyond the band at least as deep in the water / high in the air as its edge (a fixed
        // value: the particles' value there would ratchet the old one up with their noise)
        if(c>=FULL)
        phi = std::max(phi,h*dfull);
        else if(c<=EMPTY)
        phi = std::min(phi,-h*dfull);
        else
        {
        phi = val;
        inband[l] = 1;
        }
    }
    });
}

// the cells around a particle its kernel can reach: it ends 2 mean spacings from the particle, which is up to half a cell off
// the centre of its cell
int pic_f::kernel_reach(lexer *p)
{
    const double rm = largest_radius();
    double dm=1.0e30;
    for(int ci=0; ci<p->knox; ++ci)
    dm = std::min(dm,p->DXN[ci+marge]);
    for(int cj=0; cj<p->knoy && p->j_dir==1; ++cj)
    dm = std::min(dm,p->DYN[cj+marge]);
    for(int ck=0; ck<p->knoz; ++ck)
    dm = std::min(dm,p->DZN[ck+marge]);

    return rm<=2.4*dm ? 2 : 3;
}

// The cells deep in the water: phi of the step before at least 3 cells there (a particle moves less than one in a step),
// and the cell and its neighbours hold at least half of the water of the seeding. Their water fraction is not needed:
// phi keeps its value, as for c >= FULL. inner (with the margin): the cells whose particles, 2 cells away from the centres
// they reach (3 where the spacings differ), only reach such cells. (Not with the mesh refinement, whose particles have several sizes)
void pic_f::phi_deep(lexer *p, fdm *a, const std::vector<double> &H)
{
    if(deepkeep && !deep.empty())
    return;

    deep.clear();
    inner.clear();

    if(amr || p->count==0)
    return;

    const int fm = fmarg;
    const bool d3 = p->j_dir==1;
    const int nx = p->knox+2*fm, ny = d3 ? p->knoy+2*fm : 1, nz = p->knoz+2*fm, fj = d3 ? fm : 0;
    const size_t ng = size_t(nx)*ny*nz;
    auto gid = [&](int ci, int cj, int ck) { return (size_t(ci+fm)*ny + cj+fj)*nz + ck+fm; };

    // half of the water of the seeding (beyond the walls of the domain the mirror images, not in P: 0)
    if(halfcell.size()!=ng || halfnew || porous)
    {
        halfcell.assign(ng,0.0);
        halfnew = false;

        for(int ci=-fm; ci<p->knox+fm; ++ci)
        for(int cj=-fj; cj<(d3 ? p->knoy+fm : 1); ++cj)
        for(int ck=-fm; ck<p->knoz+fm; ++ck)
        {
            const double x = p->XP[ci+marge], y = p->YP[cj+marge], z = p->ZP[ck+marge];

            if(x<xglo_s || x>xglo_e || z<zglo_s || z>zglo_e || (d3 && (y<yglo_s || y>yglo_e)))
            continue;

            const size_t g = gid(ci,cj,ck);
            const int nf = int(std::count(fluid.begin()+g*npc,fluid.begin()+(g+1)*npc,1));
            halfcell[g] = 0.5*cellvolume(p,ci,cj,ck)*double(nf)/double(npc)*pore(p,a,x,y,z);
        }
    }

    // the water of the particles per cell
    std::vector<double> vc(ng,0.0);
    auto add = [&](int lo, int hi, double x, double y, double z, double vol)
    {
        const int ci = std::max(-fm,std::min(cellat(p,0,x),p->knox+fm-1));

        if(ci<lo || ci>=hi)
        return;

        const int cj = d3 ? std::max(-fm,std::min(cellat(p,1,y),p->knoy+fm-1)) : 0;
        const int ck = std::max(-fm,std::min(cellat(p,2,z),p->knoz+fm-1));
        vc[gid(ci,cj,ck)] += vol;
    };

    // on the device (N 60) it is known already, in single precision
    double tie = 1.0e-9;

    if(const std::vector<double> *w = H.empty() ? dev_water(p) : nullptr)
    {
    tie = 1.0e-5;
    planes(p,[&](int i0, int i1)
    {
        for(int ci=i0; ci<i1; ++ci)
        for(int cj=0; cj<p->knoy; ++cj)
        std::copy(w->begin()+lid(p,ci,cj,0),w->begin()+lid(p,ci,cj,0)+p->knoz,vc.begin()+gid(ci,cj,0));
    });
    }
    else
    slabs(p,-fm,p->knox+fm,1,0.0,[&](int lo, int hi, auto part)
    {
        part([&](const pic_data *q, const pic_data *e)
        {
            for(; q<e; ++q)
            add(lo,hi,q->x,q->y,q->z,q->vol);
        });
    });

    for(size_t m=0; m+NH<=H.size(); m+=NH)
    add(-fm,p->knox+fm,H[m],H[m+1],H[m+2],H[m+3]);

    // (half to the last digits: four of eight particles of a cell are exactly half of it, and the last bit of their sum, that is
    // the order of the particles in P, must not decide)
    std::vector<char> &low = tmp_low, old;
    low.resize(ng);
    host_range(long(ng),[&](long s, long e)
    {
    for(long g=s; g<e; ++g)
    low[g] = vc[g]<halfcell[g]*(1.0-tie);
    });

    // f: 1 where a cell within r cells of it has 1, along one axis after the other
    auto spread = [&](std::vector<char> &f, int r)
    {
        const size_t st[3] = {size_t(ny)*nz, size_t(nz), 1};
        const int len[3] = {nx,ny,nz};

        for(int ax=0; ax<3; ++ax)
        if(len[ax]>1)
        {
            old.resize(ng);
            host_range(long(ng),[&](long s, long e) { std::copy(f.begin()+s,f.begin()+e,old.begin()+s); });
            const size_t block = size_t(len[ax])*st[ax];

            // the entries s0 ... e0-1
            host_range(long(ng),[&](long s0, long e0)
            {
            for(size_t b=size_t(s0)/block*block; b<size_t(e0); b+=block)
            for(int m=1; m<=std::min(r,len[ax]-1); ++m)
            {
                const size_t s = size_t(m)*st[ax];
                char *to = f.data()+b;
                const char *from = old.data()+b;
                const size_t g0 = size_t(s0)>b ? size_t(s0)-b : 0, g1 = std::min(block,size_t(e0)-b);

                for(size_t g=g0; g<std::min(g1,block-s); ++g)
                to[g] |= from[g+s];
                for(size_t g=std::max(g0,s); g<g1; ++g)
                to[g] |= from[g-s];
            }
            });
        }
    };

    spread(low,1);

    filled(deep,size_t(p->knox)*p->knoy*p->knoz,char(0));
    filled(inner,size_t(ng),char(0));

    planes(p,[&](int i0, int i1)
    {
    for(int ci=i0; ci<i1; ++ci)
    for(int cj=0; cj<p->knoy; ++cj)
    for(int ck=0; ck<p->knoz; ++ck)
    {
        const int l = lid(p,ci,cj,ck);
        const size_t g = gid(ci,cj,ck);

        if(!low[g] && a->phi(ci,cj,ck)>=3.0*crad[l]/KR && cnorm[l]>0.0)
        deep[l] = 1;
        else
        inner[g] = 1;
    }
    });

    spread(inner,kernel_reach(p));

    host_range(long(ng),[&](long s, long e)
    {
    for(long g=s; g<e; ++g)
    inner[g] = !inner[g];
    });
}

void pic_f::phi_rest(lexer *p, fdm *a, ghostcell *pgc, bool stage, bool first)
{
    pic_lap lap(pic_lap::SURFACE);

    cfd_host_start4(p,pgc,a->phi,gcval_phi);

    // the signed distance in the band from the zero of h d(c) (pic_f_redist.cpp)
    redistance(p,a,sband);
    cfd_host_start4(p,pgc,a->phi,gcval_phi);

    // the relaxation zones of the waves (B 98 2, B 99 1, 2): phi relaxed towards that of the waves,
    // as for the level set; the columns of the particles there follow it (pic_f::zone_stretch)
    // (in the stages of the step, F 76 1: phi relaxed as for the level set in its stages; the surfaces
    // of the columns, which the stretch of the particles needs, at the end of the step only)
    if(relaxzones && stage)
    {
    pflow->phi_relax(p,pgc,a->phi);
    cfd_host_start4(p,pgc,a->phi,gcval_phi);
    }

    if(relaxzones && !stage)
    {
    // the surface of the particles near the relaxed one of the step before, the relaxed one near it
    if(etar.empty())
    etar.assign(size_t(p->gknox)*p->gknoy, p->phimean);

    zone_surface(p,a,pgc,etap,etar);
    pflow->phi_relax(p,pgc,a->phi);
    cfd_host_start4(p,pgc,a->phi,gcval_phi);
    zone_surface(p,a,pgc,etar,etap);
    }

    // inside the solids of the direct forcing (and the 6DOF bodies with X 48 3) the level set is
    // continued from the fluid around, as for the level set (levelset_solid_extend.cpp)
    levelset_solid_extend(p,a,pgc,a->phi,gcval_phi);

    // the signed distance (at the start, count 0: the iterations of the level set's initialisation)
    const double F48 = p->F48;

    if(first && F48>0.0)
    p->F48 = std::min(F48,3.0);

    p->reini_iter = p->F44;
    {
    pic_lap lapr(pic_lap::REINI);
    preini->start(a,p,a->phi,pgc,pflow);
    cfd_host_start4(p,pgc,a->phi,gcval_phi);
    }
    p->F48 = F48;

    // B 60: phi in the ghost cells of the inflow, as for the level set
    if(inflowsrc)
    {
    pflow->fsfinflow(p,a,pgc);
    inflow_level(p,a,pgc);
    }

    // D 1 2: the water lets go of the edges of the solids
    if(single && !first)
    wall_release(p,a,pgc);

    // (single phase: they stay those of the water)
    if(first)
    return;

    // density and viscosity
    pupdate->start(p,a,pgc,a->u,a->v,a->w);

    // F 81 1, single phase: those of the water everywhere (the air is not in the momentum; the
    // pressure is 0 at the surface, pic_gfm.cpp)
    if(single)
    phi_water(p,a);
}

void pic_f::phi_water(lexer *p, fdm *a)
{
    auto water = [&](int s, int e)
    {
        std::fill(a->ro.V+s,a->ro.V+e,p->W1);
        std::fill(a->visc.V+s,a->visc.V+e,p->W2);
    };

    if(p->count==0)
    water(0,p->imax*p->jmax*p->kmax);
    else
    rows(p,water);
}

// F 81 1 with D 1 2: the water lets go of a wall that ends.
//
// Behind the edge of a solid (the lip of a flip bucket, a step, the crest of a sharp weir) the water leaves the wall and
// the air comes in under it. The cell at the edge is cut by the solid and more than half full of the last particles, so
// it counted as water: the projection had to fill it through its open faces, and as the wall gives nothing it took the
// water out of the jet above, with a suction of 0.5 m of water. That kept the particles in the cell, and the cell water.
// The jet of a flip bucket (30 degrees, Heller et al. 2005) turned from 22 to 16 degrees within two cells.
// Where the air can reach the wall the pressure of the water at it is not below that of the air: p >= 0 with the velocities
// free of divergence, or p = 0 and the water goes away from the wall. So a cell in the water with a face closed by the
// solid (in part) and an open face to the air counts as air if its pressure was below 0, and stays so while more water
// leaves it than comes in. A wall under a layer of water keeps its suction (the crest of an ogee weir above its design
// head): no air there
void pic_f::wall_release(lexer *p, fdm *a, ghostcell *pgc)
{
    if(p->D1!=2 || p->solidread==0)
    return;

    const double wet = pic_gfm_wet_level(p);
    std::vector<int> go;

    const int di[6] = {-1,1,0,0,0,0}, dj[6] = {0,0,-1,1,0,0}, dk[6] = {0,0,0,0,-1,1};

    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    {
        const int g = cell_index(p,i,j,k);

        if(p->flag4[g]<=0 || a->phi.V[g]<wet || a->press.V[g]>0.0)
        continue;

        // the open fractions of the faces; at the edges of the domain they are whole
        double ap[6];
        bool cut = false, air = false;

        for(int s=0; s<6; ++s)
        {
            ap[s] = 0.0;

            if((s==2 || s==3) && p->j_dir==0)
            continue;

            const int gn = cell_index(p,i+di[s],j+dj[s],k+dk[s]);
            ap[s] = 1.0;

            if(!pic_gfm_fluid(p,i+di[s],j+dj[s],k+dk[s]))
            continue;

            const int gf = s%2==0 ? gn : g;
            ap[s] = s<2 ? a->apx.V[gf] : (s<4 ? a->apy.V[gf] : a->apz.V[gf]);

            cut = cut || ap[s]<1.0-1.0e-6;      // (the edge of a solid on a grid node: 1 - 1e-8)
            air = air || (ap[s]>0.0 && a->phi.V[gn]<0.0);
        }

        if(!cut || !air)
        continue;

        // released before (or new water at the wall): the pressure comes back when more water comes in than leaves
        if(a->press.V[g]==0.0)
        {
            const double out = (ap[1]*a->u.V[g] - ap[0]*a->u.V[cell_index(p,i-1,j,k)])/p->DXN[i+marge]
                             + (p->j_dir==1 ? (ap[3]*a->v.V[g] - ap[2]*a->v.V[cell_index(p,i,j-1,k)])/p->DYN[j+marge] : 0.0)
                             + (ap[5]*a->w.V[g] - ap[4]*a->w.V[cell_index(p,i,j,k-1)])/p->DZN[k+marge];

            if(out<=0.0)
            continue;
        }

        go.push_back(g);
    }

    for(int g : go)
    a->phi.V[g] = -0.1*p->DXM;

    if(pgc->globalisum(int(go.size()))>0)
    pic_gfm_exchange(p,pgc,a->phi,gcval_phi);
}
