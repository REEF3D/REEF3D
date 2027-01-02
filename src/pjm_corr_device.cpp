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

#include"pjm_corr_device.h"
#include"host_threads.h"
#include"cfd_share.h"
#include"outflow_pressure.h"
#include"cfd_device_kernels.h"
#include"reefmg_device.h"
#include<sstream>
#include"idiff2_FS_device.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"density_f.h"
#include"density_df.h"
#include"bc_noflux.h"
#include"pic_gfm.h"
#include"solid_closed.h"
#include"forcing_share.h"
#include"CPM.h"
#include"rheology_cfd_3phase.h"
#include<climits>
#include<cstring>
#include<cstdlib>
#include<cmath>
#include<unistd.h>

pjm_corr_device *pjm_corr_device::self = nullptr;

pjm_corr_device::pjm_corr_device(lexer *p)
{
    self = this;

    if(const char *e=getenv("REEF3D_CFD_DEVICE_PCHECK"))
    chk = (e[0]=='1');

    ptol = MAX(p->N44,1.0e-6);

    if(const char *e=getenv("REEF3D_CFD_DEVICE_PTOL"))
    if(atof(e)>0.0)
    ptol = atof(e);

    sweeps = p->N19>0 ? p->N19 : 2;

    if(const char *e=getenv("REEF3D_CFD_DEVICE_PSOLVE"))
    minres = (e[0]!='0');
}

pjm_corr_device::~pjm_corr_device()
{
    if(self==this)
    self = nullptr;

    delete rmg;
    delete dev;
}

bool pjm_corr_device::use(lexer *p, density *pd)
{
    if(p->N60<=0)
    return false;

    const char *e = getenv("REEF3D_CFD_DEVICE_PROJECTION");

    if(e!=nullptr && e[0]=='0')
    return false;

    // the reference device in double keeps the numbers of the CPU code: the solve of the host
    if(p->N60==3 && !(e!=nullptr && e[0]=='1'))
    return false;

    const char *why = nullptr;

    if(p->M10>1)
    why = "more than one rank";
    else if(p->j_dir==0)
    why = "a 2D grid";
    else if(p->G1>0 || p->amr_patch>0)
    why = "the mesh refinement (G 1)";
    else if(p->periodic1>0 || p->periodic2>0 || p->periodic3>0)
    why = "periodic sides";
    // (with floating bodies, X 10 1: density_df, the same density of the level set)
    else if(dynamic_cast<density_f*>(pd)==nullptr && dynamic_cast<density_df*>(pd)==nullptr)
    why = "another density than the two-phase density of the level set";
    else if(p->W30>0 || p->W32>0)
    why = "compressible air (W 30, W 32)";
    else if(p->F41==2)
    why = "the pressure of closed air pockets (F 41 2)";
    else if(gfm_single(p) && p->X10>0)
    why = "the single phase (F 41 1, F 81 1) with floating bodies";
    else if(p->X49>1)
    why = "the share of the direct forcing of the solids in the faces (X 49 2)";
    else if(CPM::coupled!=nullptr)
    why = "the two-way coupling of CPM";
    else if(rheology_cfd_3phase::self!=nullptr)
    why = "the three-phase slide";

    if(why!=nullptr)
    {
        static bool said = false;
        if(!said && p->mpirank==0)
        cout<<"N 60: "<<why<<" is not in the projection of the device - the projection runs on the CPU"<<endl;
        said = true;
        return false;
    }

    return true;
}

void pjm_corr_device::off(lexer *p, const char *why)
{
    failed = true;

    if(p->mpirank==0)
    cout<<"N 60: "<<why<<" - the projection runs on the CPU"<<endl;
}

// the levels of the hierarchy of the whole grid, as reefmg_core::device_setup makes them for one rank; deep: on to one
// column, which a sweep solves (7 cells take more than 16)
static void pjm_rmg_levels(lexer *p, bool deep, std::vector<rmg_level_desc> &rdesc, std::vector<std::vector<double> > &rhx,
                           std::vector<std::vector<double> > &rhy)
{
    const int gx0 = p->knox, gy0 = p->knoy, nz = p->knoz;
    std::vector<double> gx(gx0+2,1.0), gy(gy0+2,1.0);

    for(int ii=0; ii<gx0+2; ++ii)
    gx[ii] = p->DXN[p->marge-1+ii];
    for(int jj=0; jj<gy0+2; ++jj)
    gy[jj] = p->DYN[p->marge-1+jj];
    gx[0] = gx[1]; gx[gx0+1] = gx[gx0];
    gy[0] = gy[1]; gy[gy0+1] = gy[gy0];

    double Hx=0.0, Hy=0.0;
    for(int ii=0; ii<gx0; ++ii) Hx += gx[ii+1];
    for(int jj=0; jj<gy0; ++jj) Hy += gy[jj+1];
    Hx /= MAX(gx0,1);
    Hy /= MAX(gy0,1);

    rmg_level_desc d0 = {gx0,gy0,nz,1,1,1};
    rdesc.push_back(d0);
    rhx.push_back(gx);
    rhy.push_back(gy);

    int ax=gx0, ay=gy0;

    while(true)
    {
        bool cx = ax>=8 || (ax>=2 && ay>=8);
        bool cy = ay>=8 || (ay>=2 && ax>=8);

        if(deep && !cx && !cy)
        {
        cx = ax>1;
        cy = ay>1;
        }

        int rx = cx ? 2 : 1, ry = cy ? 2 : 1;

        if(cx && cy)
        {
        const double r = Hx/Hy;
        if(r> 1.41421356) rx=1;
        if(r< 0.70710678) ry=1;
        }

        if(rx==1 && ry==1)
        break;

        const int bx = (rx==2) ? (ax+1)/2 : ax;
        const int by = (ry==2) ? (ay+1)/2 : ay;
        if(rx==2) Hx *= 2.0;
        if(ry==2) Hy *= 2.0;

        const std::vector<double> px = rhx.back(), py = rhy.back();
        std::vector<double> cxw(bx+2,1.0), cyw(by+2,1.0);

        for(int I0=0; I0<bx; ++I0)
        {
            double w=0.0;
            for(int q=0; q<rx; ++q) if(rx*I0+q<ax) w += px[rx*I0+q+1];
            cxw[I0+1] = (w>0.0 ? w : 1.0);
        }

        for(int J0=0; J0<by; ++J0)
        {
            double w=0.0;
            for(int q=0; q<ry; ++q) if(ry*J0+q<ay) w += py[ry*J0+q+1];
            cyw[J0+1] = (w>0.0 ? w : 1.0);
        }

        cxw[0] = cxw[1]; cxw[bx+1] = cxw[bx];
        cyw[0] = cyw[1]; cyw[by+1] = cyw[by];

        rmg_level_desc d = {bx,by,nz,rx,ry,0};
        rdesc.push_back(d);
        rhx.push_back(cxw);
        rhy.push_back(cyw);
        ax = bx;
        ay = by;
    }
}

bool pjm_corr_device::build(lexer *p, fdm *a)
{
    ncell = long(p->imax)*p->jmax*p->kmax;
    nbox = long(p->knox)*p->knoy*p->knoz;

    const int kno[3] = {p->knox, p->knoy, p->knoz};
    long len[3];
    for(int d=0; d<3; ++d)
    len[d] = kno[d] + 2*marge;

    long o = 0;
    oU = o;   o += ncell;
    oV = o;   o += ncell;
    oW = o;   o += ncell;
    oPHI = o; o += ncell;
    oPR = o;  o += ncell;
    for(int d=0; d<3; ++d)
    {
    oN[d] = o; o += len[d];
    oP[d] = o; o += len[d];
    oS[d] = o; o += len[d];
    }
    walls = solid_walls(p);
    if(walls)
    for(int d=0; d<3; ++d)
    {
    oAP[d] = o; o += ncell;
    }
    capo = long(p->knoy)*p->knoz + 64;
    oOV = o; o += capo;

    // level 0 of the hierarchy: the smoother's couplings in half precision unless N 21 32, the vectors of
    // the Krylov solve
    const bool h16 = (p->N21!=32);
    std::vector<rmg_level_desc> rdesc;
    std::vector<std::vector<double> > rhx, rhy;
    pjm_rmg_levels(p,minres,rdesc,rhx,rhy);

    const rmg_layout lay(p->knox,p->knoy,p->knoz,h16,true);
    const long page = sysconf(_SC_PAGESIZE)>0 ? sysconf(_SC_PAGESIZE) : 16384;

    rsk = lay.sk; rsi = lay.si; rhh = lay.hh;
    rP = lay.off[RMG_P]/4;
    rD = (lay.off[RMG_N]-lay.off[RMG_P])/4;
    rF = lay.off[RMG_F]/4;
    rU = lay.off[RMG_U]/4;
    rA = lay.off[RMG_ACT];
    bM = ((lay.bytes+page-1)/page)*page;
    bO = ((bM + 3*nbox + 15)/16)*16;

    bool even = (lay.off[RMG_N]-lay.off[RMG_P])%4==0 && lay.off[RMG_P]%4==0 && lay.off[RMG_F]%4==0 && lay.off[RMG_U]%4==0;
    for(int m=1; m<7; ++m)
    if(lay.off[RMG_P+m]-lay.off[RMG_P] != m*(lay.off[RMG_N]-lay.off[RMG_P]))
    even = false;

    std::string err;

    if(o>=long(INT_MAX) || bO+4*capo>=long(INT_MAX) || lay.sk*long(p->knoz)>=long(INT_MAX))
    err = "the grid is too large for the offsets of the kernels";
    else if(!even)
    err = "the rows of the REEFMG level are not evenly spaced";
    else
    dev = cfd_device::shared(p->N60,err);

    if(dev==nullptr)
    {
        off(p,err.c_str());
        return false;
    }

    dev->build(o,16);

    fx = dev->fixed(bO+4*capo);

    if(fx==nullptr)
    {
        off(p,"the device has no block of memory to share with the REEFMG device");
        return false;
    }

    rmg = reefmg_device_create(p->N60==1 ? 1 : 2,err);

    if(rmg!=nullptr && !rmg->build(rdesc,0,0,h16,fx,err))
    {
    delete rmg;
    rmg = nullptr;
    }

    if(rmg==nullptr)
    {
        err = "the REEFMG device: "+err;
        off(p,err.c_str());
        return false;
    }

    // the small levels in one launch (reefmg_device::k_tail) from 150 columns of a colour on, as the NHFLOW device: that
    // launch runs on one core of the GPU, and with the default of 2048 it took 27 % of the solve, more than the level
    // above it with four times the cells (Metal GPU/CFD/validation/27). REEFMG_DEVICE_TAIL wins
    if(getenv("REEFMG_DEVICE_TAIL")==nullptr)
    rmg->set_tail_columns(150);

    nlev = int(rdesc.size());

    for(int l=0; l<nlev; ++l)
    {
    float *hx = (float*)rmg->arr(l,RMG_HX), *hy = (float*)rmg->arr(l,RMG_HY);
    for(int ii=0; ii<rdesc[l].nx+2; ++ii) hx[ii] = float(rhx[l][ii]);
    for(int jj=0; jj<rdesc[l].ny+2; ++jj) hy[jj] = float(rhy[l][jj]);
    }

    // the spacings, entry idx + marge: DXN[IP], DXP[IP], and DXP[IP] + DXP[IM1] (interface_width.h)
    double *DN[3] = {p->DXN, p->DYN, p->DZN};
    double *DP[3] = {p->DXP, p->DYP, p->DZP};

    for(int d=0; d<3; ++d)
    {
        std::vector<double> dn(len[d],0.0), dp(len[d],0.0), sp(len[d],0.0);

        for(int idx=-marge; idx<kno[d]+marge; ++idx)
        {
        dn[idx+marge] = DN[d][idx+marge];
        dp[idx+marge] = DP[d][idx+marge];
        }

        for(int idx=-marge+1; idx<kno[d]+marge; ++idx)
        sp[idx+marge] = DP[d][idx+marge] + DP[d][idx-1+marge];

        dev->put(oN[d],dn.data(),len[d]);
        dev->put(oP[d],dp.data(),len[d]);
        dev->put(oS[d],sp.data(),len[d]);
    }

    if(p->mpirank==0)
    cout<<"N 60 "<<p->N60<<": the projection on the device: "<<dev->name()<<" - the rows from the level set by a kernel, "
        <<nlev<<" levels of REEFMG on "<<rmg->name()<<(minres ? ", one V-cycle per iteration" : ", BiCGStab")<<" in single precision to "<<ptol
        <<", the correction of the pressure and the velocities by a kernel"<<endl;

    return true;
}

// The bytes of the kernels from the flags, as poisson_pcorr::start treats the faces of a cell: byte 0 the
// faces with a zero normal gradient (the coupling leaves the diagonal), byte 1 the faces with the correction
// 0 outside (the coupling stays in the diagonal), byte 2 the loops of the cell. Bit of a face: 0 x+, 1 x-,
// 2 y+, 3 y-, 4 z+, 5 z-. false with the reason printed: a grid the kernels do not cover
bool pjm_corr_device::masks(lexer *p, fdm *a)
{
    const int *fl[4] = {p->flag4, p->flag1, p->flag2, p->flag3};

    for(int m=0; m<4; ++m)
    {
    sf[m].assign(fl[m],fl[m]+ncell);
    in[m].assign(size_t(ncell),0);
    }

    std::vector<int> noflux, outlet;
    bc_noflux_mask(p,noflux,BC_NOFLUX_WALLS|BC_NOFLUX_INFLOW);
    bc_noflux_mask(p,outlet,BC_PATCH_OUTLET);

    // the sides in the order of the bits; cs the side of bc_noflux_mask (1 x-, 2 y+, 3 y-, 4 x+, 5 z-, 6 z+)
    const int di[6] = {1,-1,0,0,0,0};
    const int dj[6] = {0,0,1,-1,0,0};
    const int dk[6] = {0,0,0,0,1,-1};
    const int cs[6] = {4,1,2,3,6,5};

    // outflow_pressure.h gives another value than the pressure of the cell
    const bool pfix = ((p->B77==1 || p->B77==3 || p->B77==4 || p->B77==5) && (p->F50==2 || p->F50==3) && !(p->B90>0 && (p->B99==1 || p->B99==2)))
                      || p->B77==10;

    unsigned char *M = fx + bM;
    std::memset(M,0,size_t(3*nbox));
    outc.clear();
    outg.clear();
    sides = 0;
    sidesnew = true;

    const char *why = nullptr;
    long ndirichlet = 0;
    long pin_g = -1, top_g = -1;
    int pin_bit = 0, pin_side = 0, top_bit = 0;

    LOOP
    {
        const long g = (long(i)*p->knoy + j)*p->knoz + k;
        int mn = 0, md = 0;

        if(outlet[IJK]!=0)
        why = "a patch outlet";

        if(a->porosity(i,j,k)!=1.0)
        why = "a porous medium";

        for(int q=0; q<6; ++q)
        {
            const int nb = p->flag4[(i+di[q]-p->imin)*p->jmax*p->kmax + (j+dj[q]-p->jmin)*p->kmax + k+dk[q]-p->kmin];

            if(a->porosity(i+di[q],j+dj[q],k+dk[q])!=1.0)
            why = "a porous medium";

            if(nb>0)
            continue;

            if(nb==0)
            {
            why = "a cell without a flag next to the fluid";
            continue;
            }

            if(noflux[IJK] & (1<<(cs[q]-1)))
            {
                mn |= 1<<q;

                // the face that keeps the correction 0 in a closed domain, as poisson_pcorr chooses it: the
                // first face z+ in the order of the loop, without one the first face (the sides 1 to 6
                // of a cell)
                if(pin_g<0 || (pin_g==g && cs[q]<pin_side))
                {
                pin_g = g;
                pin_bit = q;
                pin_side = cs[q];
                }

                if(cs[q]==6 && top_g<0)
                {
                top_g = g;
                top_bit = q;
                }
            }

            else
            {
            md |= 1<<q;
            ++ndirichlet;

            // on a side of the grid (x+, x-, y+, y-)
            if(q==0 && i==p->knox-1) sides |= 2;
            if(q==1 && i==0)         sides |= 1;
            if(q==2 && j==p->knoy-1) sides |= 8;
            if(q==3 && j==0)         sides |= 4;

            if(q==0 && p->IO[Ip1JK]==2)
            for(int l=1; l<4; ++l)
            outg.push_back(int(IJK + long(l)*p->jmax*p->kmax));

            // an outflow face whose pressure is not that of the cell: the value of the correction there
            // is outflow_pressure() - p, not 0
            if(q==0 && p->IO[Ip1JK]==2 && pfix)
            {
                const long m = long(outc.size())/3;

                if(m>=capo)
                {
                why = "more outflow faces with a fixed pressure (B 77) than a cross section";
                continue;
                }

                for(int l=0; l<4; ++l)
                fx[bO + 4*m + l] = (unsigned char)((g>>(8*l))&255);

                outc.push_back(i);
                outc.push_back(j);
                outc.push_back(k);
            }
            }
        }

        M[3*g] = (unsigned char)mn;
        M[3*g+1] = (unsigned char)md;
        M[3*g+2] = 1;
        in[0][IJK] = 1;
    }

    noopen = (ndirichlet==0);

    // a closed domain: one face keeps the fixed value as the level of the pressure (the single phase has it at
    // the free surface)
    if(ndirichlet==0 && !gfm_single(p))
    {
        if(pin_g<0)
        why = "a domain without a boundary face";
        else
        {
        if(top_g>=0)
        {
        pin_g = top_g;
        pin_bit = top_bit;
        }

        M[3*pin_g] = (unsigned char)(M[3*pin_g] & ~(1<<pin_bit));
        M[3*pin_g+1] = (unsigned char)(M[3*pin_g+1] | (1<<pin_bit));

        const int sbit[6] = {2,1,8,4,0,0};
        sides |= sbit[pin_bit];
        }
    }

    // the velocities of the loops: both cells of the face are cells of the level
    ULOOP
    {
        if(p->flag4[IJK]<=0 || p->flag4[Ip1JK]<=0)
        why = "a velocity of the loop at a cell outside the fluid";

        fx[bM + 3*((long(i)*p->knoy + j)*p->knoz + k) + 2] |= 2;
        in[1][IJK] = 1;
    }

    VLOOP
    {
        if(p->flag4[IJK]<=0 || p->flag4[IJp1K]<=0)
        why = "a velocity of the loop at a cell outside the fluid";

        fx[bM + 3*((long(i)*p->knoy + j)*p->knoz + k) + 2] |= 4;
        in[2][IJK] = 1;
    }

    WLOOP
    {
        if(p->flag4[IJK]<=0 || p->flag4[IJKp1]<=0)
        why = "a velocity of the loop at a cell outside the fluid";

        fx[bM + 3*((long(i)*p->knoy + j)*p->knoz + k) + 2] |= 8;
        in[3][IJK] = 1;
    }

    if(why!=nullptr)
    {
        std::string s = std::string(why)+" is not in the projection of the device";
        off(p,s.c_str());
        return false;
    }

    return true;
}

// The open fraction of every face to a cell of the domain (solid_closed.h; the faces at the sides are whole), and the regions
// of cells connected through open faces that have no boundary face with a fixed pressure. Made again when the bytes of the
// cells or the solids change: these stay, but for a moving bed
void pjm_corr_device::fractions(lexer *p, fdm *a)
{
    const bool bed = p->topoforcing>0;

    if(!wallsnew && (p->D1!=2 || a->ap_sum==apsum)
       && (!bed || p->D1==2 || (long(bedn.size())==ncell && host_same(bedn.data(),a->topo.V,size_t(ncell)*sizeof(double)))))
    return;

    wallsnew = false;
    apsum = a->ap_sum;

    if(bed && p->D1!=2)
    bedn.assign(a->topo.V,a->topo.V+ncell);

    const int nx = p->knox, ny = p->knoy, nz = p->knoz;
    const long sj = p->kmax, si = long(p->jmax)*p->kmax;
    const long st[3] = {si,sj,1};
    auto cell = [&](int ci, int cj, int ck) { return long(ci-p->imin)*si + long(cj-p->jmin)*sj + ck-p->kmin; };

    std::vector<double> ap[3];

    for(int d=0; d<3; ++d)
    {
        ap[d].assign(size_t(ncell),1.0);

        host_par_if(nx,nbox*8,[&](int i0, int i1)
        {
            for(int ci=i0; ci<i1; ++ci)
            for(int cj=0; cj<ny; ++cj)
            for(int ck=0; ck<nz; ++ck)
            {
                const long q = cell(ci,cj,ck);

                if(p->flag4[q]>0 && p->flag4[q+st[d]]>0)
                ap[d][q] = solid_face_aperture(p,a,ci,cj,ck,d==0,d==1,d==2);
            }
        });

        dev->put(oAP[d],ap[d].data(),ncell);
    }

    // the regions, by the neighbours through the open faces
    region.clear();
    dry.clear();

    std::vector<char> seen(size_t(nbox),0);
    std::vector<long> todo;
    const unsigned char *M = fx + bM;
    const long sg[3] = {long(ny)*nz,nz,1};

    for(long g0=0; g0<nbox; ++g0)
    {
        if(seen[g0]!=0 || (M[3*g0+2]&1)==0)
        continue;

        bool fixed = false;
        todo.assign(1,g0);
        seen[g0] = 1;

        for(size_t m=0; m<todo.size(); ++m)
        {
            const long g = todo[m];
            const long q = cell(int(g/sg[0]),int((g/nz)%ny),int(g%nz));
            const int edge = M[3*g] | M[3*g+1];

            fixed = fixed || M[3*g+1]!=0;

            for(int s=0; s<6; ++s)
            {
                const int d = s/2;

                if(((edge>>s)&1)==1 || !(ap[d][s%2==0 ? q : q-st[d]]>0.0))
                continue;

                const long o = s%2==0 ? g+sg[d] : g-sg[d];

                if(seen[o]==0)
                {
                seen[o] = 1;
                todo.push_back(o);
                }
            }
        }

        // (one cell alone with all its faces closed has the row 1 x = 0)
        if(!fixed && todo.size()>1)
        {
        region.push_back(todo);
        dry.push_back(0);
        }
    }
}

// The level of the pressure in every closed region that has none: in the single phase those full of water, else all. In one
// cell, the lightest fluid and there the highest, the largest coupling once more on the diagonal (poisson_regions_pin)
void pjm_corr_device::pins(lexer *p, fdm *a)
{
    float *G = (float*)fx;
    const unsigned char *A = fx + rA;
    const bool single = gfm_single(p);
    const double wet = single ? pic_gfm_wet_level(p) : 0.0;
    const int ny = p->knoy, nz = p->knoz;
    int num = 0;

    auto air = [&](long g)
    {
        const long q = (((g/nz)/ny-p->imin)*p->jmax + (g/nz)%ny-p->jmin)*p->kmax + g%nz-p->kmin;
        return a->phi.V[q]<wet;
    };

    for(size_t n=0; n<region.size(); ++n)
    {
        const std::vector<long> &c = region[n];

        if(single)
        {
            if(air(c[dry[n]]))
            continue;

            size_t m = 0;
            while(m<c.size() && !air(c[m]))
            ++m;

            if(m<c.size())
            {
            dry[n] = m;
            continue;
            }
        }

        long at = -1, kat = 0, gat = 0;
        int eat = 0;

        for(const long g : c)
        {
            const long ci = (g/nz)/ny, cj = (g/nz)%ny, ck = g%nz;
            const long r = ck*rsk + (ci+1)*rsi + ((ci+cj)&1)*rhh + ((cj+1)>>1);

            if(A[r]==0)
            continue;

            const int e = std::ilogb(G[rP + r]);

            if(at<0 || e>eat || (e==eat && (ck>kat || (ck==kat && g<gat))))
            {
            at = r;
            eat = e;
            kat = ck;
            gat = g;
            }
        }

        if(at<0)
        continue;

        float most = 0.0f;
        for(int e=1; e<7; ++e)
        most = std::max(most,std::fabs(G[rP + e*rD + at]));

        G[rP + at] += most;
        ++num;
    }

    if(num!=npin && ++npinsaid<=10 && p->mpirank==0)
    cout<<"N 60 "<<p->N60<<": pressure: "<<num<<" closed region"<<(num==1 ? "" : "s")<<" without an open boundary"
        <<(num>0 ? ", the pressure level of each set in one cell" : "")<<endl;

    npin = num;
}

void pjm_corr_device::par(lexer *p, cfd_host_par &H, double alpha) const
{
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.ulast=p->ulast; H.vlast=p->vlast; H.wlast=p->wlast;
    H.jdir=p->j_dir; H.mg=marge;

    // with the velocities the diffusion holds, the kernels run on the device of the rank and every
    // array is counted from its start
    const long b = abs ? dev->view_base() : 0;

    H.aU=int(b+oU); H.aV=int(b+oV); H.aW=int(b+oW); H.aPHI=int(b+lPHI); H.aPG=int(b+lPR);
    H.aN0=int(b+oN[0]); H.aN1=int(b+oN[1]); H.aN2=int(b+oN[2]);
    H.aP0=int(b+oP[0]); H.aP1=int(b+oP[1]); H.aP2=int(b+oP[2]);
    H.aNX=int(b+oN[0]); H.aNY=int(b+oN[1]); H.aNZ=int(b+oN[2]);
    H.aPX=int(b+oS[0]); H.aPY=int(b+oS[1]); H.aPZ=int(b+oS[2]);

    if(abs)
    {
    H.aU=int(hd->held_at(0)); H.aV=int(hd->held_at(1)); H.aW=int(hd->held_at(2));
    }

    H.psirho=p->psi_rho;
    H.f45=p->F45;
    H.w1=p->W1;
    H.w3=p->W3;
    H.pi=PI;

    H.dtu=alpha*p->dt;
    H.rdt=1.0/(alpha*p->dt);

    if(gfm_single(p))
    {
    H.pgr = 3;
    H.q0 = pic_gfm_wet_level(p);
    H.q1 = pic_gfm_theta(p,0.0,-1.0);      // its lower limit
    }

    if(walls)
    {
    H.dapp = 1;
    H.aSX=int(b+oAP[0]); H.aSY=int(b+oAP[1]); H.aSZ=int(b+oAP[2]);
    }

    H.bM=int(bM);
    H.rP=int(rP); H.rD=int(rD); H.rF=int(rF); H.rU=int(rU); H.rA=int(rA);
    H.rsk=int(rsk); H.rsi=int(rsi); H.rhh=int(rhh);
}

bool pjm_corr_device::rows(lexer *p, fdm *a, ghostcell *pgc, field &u, field &v, field &w, double alpha)
{
    if(failed)
    return false;

    const bool tm = cfd_device_clock::on();
    t0 = tm ? cfd_device_clock::now() : 0.0;

    if(dev==nullptr && !build(p,a))
    return false;

    // the bytes again when a flag changed
    const int *fl[4] = {p->flag4, p->flag1, p->flag2, p->flag3};
    bool same = (long(sf[0].size())==ncell);

    for(int m=0; m<4 && same; ++m)
    same = cfd_flags_same(sf[m],fl[m],size_t(ncell),sfgen,m==3);

    std::string err;

    if(!same)
    {
        // nothing of the devices is at work on the block
        dev->sync(err);

        if(!masks(p,a))
        return false;

        wallsnew = true;
    }

    if(walls)
    fractions(p,a);

    // the single phase in a closed domain full of water: nothing holds the level of the pressure
    // (the host sets it in a cell, poisson_regions.h)
    if(gfm_single(p) && noopen && !walls)
    {
        const double wet = pic_gfm_wet_level(p);
        bool air = false;

        for(int ci=0; ci<p->knox && !air; ++ci)
        for(int cj=0; cj<p->knoy && !air; ++cj)
        for(int ck=p->knoz-1; ck>=0 && !air; --ck)
        {
        const long q = (long(ci-p->imin)*p->jmax + cj-p->jmin)*p->kmax + ck-p->kmin;
        air = (p->flag4[q]>0 && a->phi.V[q]<wet);
        }

        if(!air)
        {
        off(p,"a closed domain full of water is not in the projection of the device");
        return false;
        }
    }

    const double t1 = tm ? cfd_device_clock::now() : 0.0;

    // the velocities: where the diffusion holds them on the device of the rank (the host sends its ghost
    // cells, set by pjm_corr::vel_setup), else from the host
    hd = chk ? nullptr : idiff2_FS_device::holding(u.V,v.V,w.V);

    if(hd!=nullptr && (dev->root()==dev || hd->held_root()!=dev->root()
       || dev->view_base()+oOV+capo>=long(INT_MAX) || MAX(hd->held_at(0),MAX(hd->held_at(1),hd->held_at(2)))+ncell>=long(INT_MAX)))
    hd = nullptr;

    if(hd==nullptr)
    idiff2_FS_device::flush_held();

    abs = (hd!=nullptr);

    if(abs)
    {
    // by the kernel: queued below, after what is sent
    if(!hd->device_ghosts())
    for(int c=0; c<3; ++c)
    hd->held_ghost(p,c);

    static bool said = false;
    if(p->mpirank==0 && !said)
    cout<<"N 60 "<<p->N60<<": the velocities stay on the device from the diffusion to the projection"<<endl;
    said = true;
    }

    else
    {
    dev->put(oU,u.V,ncell);
    dev->put(oV,v.V,ncell);
    dev->put(oW,w.V,ncell);
    }

    if(!cfd_share::take(cfd_share::PHI,a->phi.V,dev,ncell,p->count,lPHI))
    {
    dev->put(oPHI,a->phi.V,ncell);
    lPHI = oPHI;
    }

    phicount = p->count;

    // the pressure beyond the outflow is new (ioflow::pressure_io); the kernel of the correction writes the new
    // pressure of the cells there
    cfd_share::patch(cfd_share::PRESS,outg);
    if(!cfd_share::take(cfd_share::PRESS,a->press.V,dev,ncell,p->count,lPR))
    {
    dev->put(oPR,a->press.V,ncell);
    lPR = oPR;
    }

    cfd_share::drop(cfd_share::PRESS);

    // the correction beyond the outflow faces: to the pressure of B 77 there
    const int nout = int(outc.size()/3);

    if(nout>0)
    {
    outv.resize(size_t(nout));

        for(int m=0; m<nout; ++m)
        {
        i = outc[3*m];
        j = outc[3*m+1];
        k = outc[3*m+2];
        outv[m] = outflow_pressure(p,a,i,j,k) - a->press(i,j,k);
        }

    dev->put(oOV,outv.data(),nout);
    }

    const double t2 = tm ? cfd_device_clock::now() : 0.0;

    if(abs && hd->device_ghosts())
    for(int c=0; c<3; ++c)
    hd->held_ghost(p,c);

    cfd_host_par H;
    par(p,H,alpha);
    (abs ? dev->root() : dev)->launch_fixed(CFK_prow,H);

    if(nout>0)
    {
        cfd_host_par O = H;
        O.ni = nout;
        O.bM = int(bO);
        O.aX0 = int((abs ? dev->view_base() : 0) + oOV);
        (abs ? dev->root() : dev)->launch_fixed(CFK_pout,O);
    }

    // the REEFMG device works on level 0 next
    if(!dev->sync(err))
    {
        err = "the device failed ("+err+")";
        off(p,err.c_str());
        return false;
    }

    if(p->X49>0)
    {
    shares(p,a);
    share_rows(p,a);
    }

    if(walls)
    pins(p,a);

    if(tm)
    {
    const double t3 = cfd_device_clock::now();
    tmask += t1-t0;
    tput += t2-t1;
    trow += t3-t2;
    t0 = t3;
    }

    return true;
}

// X 49: the faces of the loops of u, v, w that the bodies forced, with their open shares (forcing_share.h)
void pjm_corr_device::shares(lexer *p, fdm *a)
{
    const double *W[3] = {a->fbw1.V, a->fbw2.V, a->fbw3.V};

    // (one body in a box of cells: no weights beyond it)
    int b[6] = {0,p->knox,0,p->knoy,0,p->knoz};
    cfd_body_box::hull(a->fb.V,b);

    for(int d=0; d<3; ++d)
    {
        scell[d].clear();
        sopen[d].clear();

        for(i=b[0]; i<b[1]; ++i)
        for(j=b[2]; j<b[3]; ++j)
        {
            const double *c = W[d] + (long(i-p->imin)*p->jmax + j-p->jmin)*p->kmax - p->kmin;

            for(k=b[4]; k<b[5]; ++k)
            if(c[k]>0.0 && in[d+1][IJK])
            {
                const double o = forcing_open_face(p,a,i,j,k,d);

                if(o<1.0)
                {
                scell[d].push_back(IJK);
                sopen[d].push_back(o);
                }
            }
        }
    }
}

// the coefficients of these faces times the open share in the rows of both cells; a cell without an open face to a cell
// of the domain: the row 1 x = 0, the boundary faces dropped (poisson_pcorr)
void pjm_corr_device::share_rows(lexer *p, fdm *a)
{
    float *G = (float*)fx;
    unsigned char *A = fx + rA;
    const long sj = p->kmax, si = long(p->jmax)*p->kmax;
    const long st[3] = {si,sj,1};

    auto row = [&](long q)
    {
        const long ii = q/si + p->imin, jj = (q/sj)%p->jmax + p->jmin, kk = q%p->kmax + p->kmin;
        return kk*rsk + (ii+1)*rsi + ((ii+jj)&1)*rhh + ((jj+1)>>1);
    };

    // (the rows of the kernel: the diagonal, x+, x-, y+, y-, z+, z-)
    for(int d=0; d<3; ++d)
    for(size_t m=0; m<scell[d].size(); ++m)
    {
        const double o = sopen[d][m];
        const long q[2] = {scell[d][m], scell[d][m]+st[d]};

        for(int s=0; s<2; ++s)
        {
            const long r = row(q[s]);
            float &c = G[rP + (2*d+1+s)*rD + r];

            G[rP + r] = float(double(G[rP + r]) + (1.0-o)*double(c));
            c = float(o*double(c));
        }
    }

    for(int d=0; d<3; ++d)
    for(size_t m=0; m<scell[d].size(); ++m)
    if(sopen[d][m]==0.0)
    for(int s=0; s<2; ++s)
    {
        const long q = scell[d][m] + s*st[d];
        const long r = row(q);
        const long nb[6] = {q+si,q-si,q+sj,q-sj,q+1,q-1};
        bool open = false;

        for(int e=0; e<6; ++e)
        open = open || (p->flag4[nb[e]]>0 && G[rP + (e+1)*rD + r]!=0.0f);

        if(open || p->flag4[q]<=0)
        continue;

        G[rP + r] = 1.0f;
        for(int e=1; e<7; ++e)
        G[rP + e*rD + r] = 0.0f;
        G[rF + r] = 0.0f;
        A[r] = 0;
    }
}

// the velocity of these faces before the kernel of the correction, and after it the open share of what it did
void pjm_corr_device::share_velocities(bool after)
{
    cfd_device *r = abs ? dev->root() : dev;
    const long at[3] = {abs ? hd->held_at(0) : oU, abs ? hd->held_at(1) : oV, abs ? hd->held_at(2) : oW};

    // (one array of the grid for the three components, one after the other: the old values are kept in lists)
    snew.resize(size_t(ncell));

    if(!after)
    sold.clear();

    size_t o0 = 0;

    for(int d=0; d<3; ++d)
    {
        const std::vector<int> &c = scell[d];

        if(c.empty())
        continue;

        r->get_list(at[d],c.data(),long(c.size()),snew.data());

        if(!after)
        for(const int q : c)
        sold.push_back(snew[size_t(q)]);

        else
        {
        for(size_t m=0; m<c.size(); ++m)
        {
        const double b = sold[o0+m];
        double &x = snew[size_t(c[m])];
        x = b + sopen[d][m]*(x-b);
        }
        o0 += c.size();

        r->put_list(at[d],c.data(),long(c.size()),snew.data());
        }
    }
}

void pjm_corr_device::compare(lexer *p, fdm *a)
{
    const float *G = (const float*)fx;
    const unsigned char *A = fx + rA;
    double dmax[8] = {}, vmax[8] = {};
    long nact = 0;

    n=0;
    LOOP
    {
        const long r = long(k)*rsk + long(i+1)*rsi + ((i+j)&1)*rhh + ((j+1)>>1);
        const double hm[8] = {a->M.p[n], a->M.n[n], a->M.s[n], a->M.w[n], a->M.e[n], a->M.t[n], a->M.b[n], a->rhsvec.V[n]};

        for(int m=0; m<8; ++m)
        {
        const double d = double(m<7 ? G[rP + m*rD + r] : G[rF + r]);
        dmax[m] = MAX(dmax[m],fabs(d-hm[m]));
        vmax[m] = MAX(vmax[m],fabs(hm[m]));
        }

        nact += A[r];
        ++n;
    }

    if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
    {
        const char *nm[8] = {"p","n","s","w","e","t","b","rhs"};
        cout<<"N 60 projection check: the rows of the kernel against the matrix of the host, largest difference / largest value:";
        for(int m=0; m<8; ++m)
        cout<<" "<<nm[m]<<" "<<dmax[m]<<" / "<<vmax[m];
        cout<<"; "<<nact<<" of "<<n<<" rows active"<<endl;
    }
}

bool pjm_corr_device::takes_unit(lexer *p)
{
    return self!=nullptr && !self->failed && self->rmg!=nullptr && self->solved==p->count && p->X49==1;
}

int pjm_corr_device::unit_solve(lexer *p, fdm *a, ghostcell *pgc, int qn, const unit_vel &unit, field &P, field *const *own)
{
    const int it = self->unit_run(p,a,qn,unit,P,own);

    if(self->ubox[0]<4 || self->ubox[1]>p->knox-4 || self->ubox[2]<4 || self->ubox[3]>p->knoy-4 || self->ubox[4]<4 || self->ubox[5]>p->knoz-4)
    pgc->start4(p,P,40);

    return it;
}

int pjm_corr_device::unit_run(lexer *p, fdm *a, int qn, const unit_vel &unit, field &P, field *const *own)
{
    float *G = (float*)fx;
    const unsigned char *A = fx + rA;
    const long sj = p->kmax, si = long(p->jmax)*p->kmax;
    const long nr = rsk*p->knoz;
    std::string err;

    // (A stands on both sides of the equations of motion: 1e-4 and 1e-5 give the same motion of a box in heave)
    const double utol = MAX(1.0e-4,ptol);

    if(!rmg->sync(err) || !dev->sync(err))
    return -1;

    auto row = [&](long ii, long jj, long kk) {return kk*rsk + (ii+1)*rsi + ((ii+jj)&1)*rhh + ((jj+1)>>1);};

    // the right-hand side: the divergence of the shares of the faces times the unit velocity
    host_range(nr,[&](long q0, long q1){std::fill(G+rF+q0,G+rF+q1,0.0f);});

    int *b = ubox;
    b[0] = b[2] = b[4] = INT_MAX;
    b[1] = b[3] = b[5] = 0;

    for(int d=0; d<3; ++d)
    for(size_t m=0; m<scell[d].size(); ++m)
    {
        const long q = scell[d][m];
        i = int(q/si) + p->imin;
        j = int((q/sj)%p->jmax) + p->jmin;
        k = int(q%p->kmax) + p->kmin;

        const double x = (d==0) ? p->pos1_x() : ((d==1) ? p->pos2_x() : p->pos3_x());
        const double y = (d==0) ? p->pos1_y() : ((d==1) ? p->pos2_y() : p->pos3_y());
        const double z = (d==0) ? p->pos1_z() : ((d==1) ? p->pos2_z() : p->pos3_z());
        // (D 1 2: through the open fraction of the face)
        const double ap = (walls && p->D1==2) ? solid_face_aperture(p,a,i,j,k,d==0,d==1,d==2) : 1.0;
        const double f = ap*(own!=nullptr ? (*own[d])(i,j,k) : 1.0-sopen[d][m])*unit(x,y,z,d);

        // (a face of another body)
        if(own!=nullptr && f==0.0)
        continue;

        const double h0 = (d==0) ? p->DXN[IP] : ((d==1) ? p->DYN[JP] : p->DZN[KP]);
        const double h1 = (d==0) ? p->DXN[IP1] : ((d==1) ? p->DYN[JP1] : p->DZN[KP1]);

        G[rF + row(i,j,k)] -= float(f/h0);
        G[rF + row(i+(d==0),j+(d==1),k+(d==2))] += float(f/h1);

        b[0] = MIN(b[0],i); b[1] = MAX(b[1],i+2);
        b[2] = MIN(b[2],j); b[3] = MAX(b[3],j+2);
        b[4] = MIN(b[4],k); b[5] = MAX(b[5],k+2);
    }

    // the hull is not in the grid
    if(b[1]==0)
    {
    for(int e=0; e<6; ++e)
    b[e] = 0;
    return 0;
    }

    // inside the body the row is 1 x = 0; the norm of the right-hand side
    double bn = 0.0;
    for(i=b[0]; i<MIN(b[1],p->knox); ++i)
    for(j=b[2]; j<MIN(b[3],p->knoy); ++j)
    for(k=b[4]; k<MIN(b[5],p->knoz); ++k)
    {
        const long r = row(i,j,k);
        if(A[r]==0)
        G[rF + r] = 0.0f;
        bn += double(G[rF + r])*double(G[rF + r]);
    }
    bn = sqrt(bn);

    const int kno[3] = {p->knox,p->knoy,p->knoz};
    for(int d=0; d<3; ++d)
    {
    b[2*d] = MAX(b[2*d]-6,0);
    b[2*d+1] = MIN(b[2*d+1]+6,kno[d]);
    }

    if(!(bn>0.0))
    return 0;

    // from the last pressure
    std::vector<float> &K = ukeep[qn];
    const bool from = (long(K.size())==nr);

    if(from)
    rmg->start_from([&](float *y)
    {
        host_range(nr,[&](long q0, long q1)
        {
            for(long r=q0; r<q1; ++r)
            y[r] = A[r]!=0 ? K[size_t(r)] : 0.0f;
        });
    });
    else
    K.assign(size_t(nr),0.0f);

    if(from)
    rmg->set_floor(float(utol));

    // one V-cycle per iteration with the residual minimised. Where that does not get on (reefmg_device_kernels.h, RMG_KOP_MR:
    // the heave of a box at the surface), BiCGStab from the start as in krylov(), and for the next solves of this direction at once
    const double tol = from ? 0.0 : utol;
    const bool mr = minres && ustall[qn]==0;
    double rel = 1.0;
    int it = 0;

    if(mr)
    {
    rmg->set_batch(ubatch[qn]);
    rmg->set_method(1);
    it = rmg->krylov_gpu(nlev,sweeps,sweeps,0,2,1,tol,20,rel);
    ubatch[qn] = rmg->batch();
    }

    if(!mr || !(rel*rmg->krylov_start()<=1.0001*utol*bn))
    {
    rmg->set_batch(ustall[qn]>0 ? ubicg[qn] : 2);
    rmg->set_method(0);
    it += rmg->krylov_gpu(nlev,sweeps,sweeps,0,minres ? 2 : 16,1,tol,20,rel);
    ubicg[qn] = rmg->batch();
    ustall[qn] = mr ? 20 : MAX(ustall[qn]-1,0);
    }

    rmg->set_floor(0.0f);

    if(!rmg->sync(err))
    return -1;

    const double rn = rel*rmg->krylov_start();
    uiter += it;

    if(!(rn<=1.0e-3*bn))
    {
    K.clear();
    return -1;
    }

    const float *U = G + rU;
    host_range(nr,[&](long q0, long q1)
    {
        for(long r=q0; r<q1; ++r)
        K[size_t(r)] = A[r]!=0 ? K[size_t(r)] + U[r] : 0.0f;
    });

    for(i=b[0]; i<b[1]; ++i)
    for(j=b[2]; j<b[3]; ++j)
    for(k=b[4]; k<b[5]; ++k)
    P(i,j,k) = double(K[size_t(row(i,j,k))]);

    static bool said = false;
    if(p->mpirank==0 && !said)
    cout<<"N 60 "<<p->N60<<": the added mass of the floating body (X 14 11) with the solve of the projection on the device"<<endl;
    said = true;

    return it;
}

// the coarse levels and the solve of what lies on level 0
int pjm_corr_device::krylov(lexer *p, double tol, int &bt, double &rel)
{
    rmg->coarsen(nlev);
    rmg->set_batch(bt);
    rel = 1.0;
    rmg->set_method(minres ? 1 : 0);
    int it = rmg->krylov_gpu(nlev,sweeps,sweeps,0,minres ? 2 : 16,1,tol,MIN(MAX(p->N46,1),PMAXIT),rel);
    bt = rmg->batch();

    // it did not get on: BiCGStab from the start, on the same levels
    if(minres && !(rel<=1.0001*tol))
    {
    ++nbicg;
    rmg->set_method(0);
    it += rmg->krylov_gpu(nlev,sweeps,sweeps,0,2,1,tol,MIN(MAX(p->N46,1),PMAXIT),rel);
    }

    return it;
}

// The volume correction of PIC (pic_f::volume_correct, F 81 1): the matrix of the projection with the current level set
// and the right-hand side a->rhsvec, solved to tol; the solution in the cells of the water into q, 0 in the air
bool pjm_corr_device::volume(lexer *p, fdm *a, field &q, double tol)
{
    return takes_volume(p) && self->volume_solve(p,a,q,tol);
}

long pjm_corr_device::phi_at(lexer *p, const cfd_device *r)
{
    if(self==nullptr || self->dev==nullptr || self->dev->root()!=r || self->phicount!=p->count
       || self->dev->view_base()+self->lPHI+self->ncell>=long(INT_MAX))
    return -1;

    return self->dev->view_base()+self->lPHI;
}

bool pjm_corr_device::takes_volume(lexer *p)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_PICVOL"); return !(e!=nullptr && e[0]=='0');}();

    // the projection of this run has made the levels and the bytes of the cells
    return on && self!=nullptr && !self->failed && !self->chk && self->rmg!=nullptr && gfm_single(p);
}

bool pjm_corr_device::volume_solve(lexer *p, fdm *a, field &q, double tol)
{
    const int *fl[4] = {p->flag4, p->flag1, p->flag2, p->flag3};

    for(int m=0; m<4; ++m)
    if(!host_same(sf[m].data(),fl[m],size_t(ncell)*sizeof(int)))
    return false;

    volrhs.assign(size_t(ncell),0.0);
    n=0;
    LOOP
    {
    volrhs[IJK] = a->rhsvec.V[n];
    ++n;
    }

    // the right-hand side where the projection has the velocity u, sent again by every projection
    // (the level set of now, not the one the projection took from another scheme)
    abs = false;

    if(walls)
    fractions(p,a);

    dev->put(oPHI,a->phi.V,ncell);
    lPHI = oPHI;
    lPR = oPR;
    dev->put(oU,volrhs.data(),ncell);

    cfd_host_par H;
    par(p,H,1.0);
    H.first = 1;
    H.aX0 = H.aU;
    dev->launch_fixed(CFK_prow,H);

    std::string err;
    double rel = 1.0;

    if(sidesnew)
    {
    rmg->set_sides(minres ? sides : -1);
    sidesnew = false;
    }

    // (a device that failed: the projection says so)
    if(!dev->sync(err))
    return false;

    if(walls)
    pins(p,a);

    krylov(p,tol,vbatch,rel);

    if(!rmg->sync(err))
    return false;

    const double bn = rmg->krylov_start();

    if(!(rel<=0.1) || !(bn==bn))
    return false;

    const float *G = (const float*)fx;
    const double wet = pic_gfm_wet_level(p);

    LOOP
    q(i,j,k) = a->phi(i,j,k)<wet ? 0.0 : double(G[rU + long(k)*rsk + long(i+1)*rsi + ((i+j)&1)*rhh + ((j+1)>>1)]);

    static bool said = false;
    if(p->mpirank==0 && !said)
    cout<<"N 60 "<<p->N60<<": the volume correction of PIC with the solve of the projection on the device"<<endl;
    said = true;

    return true;
}

bool pjm_corr_device::solve(lexer *p, fdm *a, ghostcell *pgc, field &u, field &v, field &w, double alpha, int &iter, double &relres)
{
    const bool tm = cfd_device_clock::on();
    std::string err;

    if(tm)
    t0 = cfd_device_clock::now();

    if(sidesnew)
    {
    rmg->set_sides(minres ? sides : -1);
    sidesnew = false;
    }

    double rel = 1.0;
    int it = krylov(p,ptol,batch,rel);

    if(!rmg->sync(err))
    {
        err = "the REEFMG device failed ("+err+")";
        off(p,err.c_str());
        return false;
    }

    // a solve that broke down or diverged (single precision, BiCGStab): nothing of it is used, the
    // projection of this stage and of the rest of the run is that of the CPU, with REEFMG's guarded
    // solve in double and the pressure level of every closed region (poisson_regions.h).  Before, a NaN
    // stopped the run and a diverged correction went into the velocities
    // (krylov_start: the norm of the right-hand side; a NaN there leaves rel at 0)
    const double bn = rmg->krylov_start();
    if(!(rel<=0.1) || !(bn==bn))
    {
        std::ostringstream m;
        m<<"the pressure solve on the device did not converge (res "<<rel<<" after "<<it<<" iterations)";
        err = m.str();
        off(p,err.c_str());
        return false;
    }

    iter = it;
    relres = rel;
    solved = p->count;

    const double t1 = tm ? cfd_device_clock::now() : 0.0;

    cfd_host_par H;
    par(p,H,alpha);

    if(p->X49>0)
    share_velocities(false);

    (abs ? dev->root() : dev)->launch_fixed(CFK_pvel,H);

    if(!dev->sync(err))
    {
        err = "the device failed ("+err+")";
        off(p,err.c_str());
        return false;
    }

    if(p->X49>0)
    share_velocities(true);

    const double t2 = tm ? cfd_device_clock::now() : 0.0;

    // held velocities stay held, corrected: the caller relaxes them there if it can and brings them to
    // the host (momentum_rk::amr_project_after)
    if(abs)
    {
    hd = nullptr;
    abs = false;
    }

    else
    {
    dev->get_where(oU,in[1].data(),ncell,u.V);
    dev->get_where(oV,in[2].data(),ncell,v.V);
    dev->get_where(oW,in[3].data(),ncell,w.V);
    }
    dev->get_where(lPR,in[0].data(),ncell,a->press.V);

    ++nstep;
    niter += it;
    worst = MAX(worst,rel);

    if(tm)
    {
        const double t3 = cfd_device_clock::now();
        tsol += t1-t0;
        tvel += t2-t1;
        tget += t3-t2;

        if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
        {
            const double g = dev->gpu_time(), rg = rmg->gpu_time();
            const double s = double(nstep);
            cout<<"N 60 time projection on the device: per step "<<(tmask+tput+trow+tsol+tvel+tget)/s<<" s = flags "<<tmask/s
                <<" + send "<<tput/s<<" + rows "<<trow/s<<" + solve "<<tsol/s<<" + correction "<<tvel/s<<" + read "<<tget/s
                <<"  (GPU "<<(g-gpu0+rg-rgpu0)/s<<" s: kernels "<<(g-gpu0)/s<<", solve "<<(rg-rgpu0)/s<<"; "<<double(niter)/s<<" iterations, "
                <<double(rmg->vcycles())/s<<" V-cycles per step, the worst residual reduction "<<worst;
            if(nbicg>0)
            cout<<", "<<nbicg<<" solves by BiCGStab since the start";
            cout<<")"<<endl;

            // REEFMG_DEVICE_PROFILE=1 (Metal): the GPU time of the solves by kernel and level, since the start
            const std::string prof = rmg->profile_report();
            if(!prof.empty())
            cout<<"N 60 the pressure solve by kernel, all steps:"<<endl<<prof<<endl;
            tmask = tput = trow = tsol = tvel = tget = 0.0;
            gpu0 = g;
            rgpu0 = rg;
            nstep = niter = 0;
            worst = 0.0;
            rmg->reset_vcycles();
        }
    }

    return true;
}
