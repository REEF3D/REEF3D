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

#include"sflow_device.h"
#include"outflow_level.h"
#include"sflow_subgrid.h"
#include"sflow_vegetation.h"
#include"seastate_sflow.h"
#include"sflow_curv.h"
#include"sflow_device_si_kernels.h"
#include"lexer.h"
#include"patchBC_codes.h"
#include"host_threads.h"
#include"gcsl_side.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"weno_nug_func.h"
#include"met_forcing.h"
#include<limits>
#include"met_provider.h"
#include"met_file.h"
#include"met_drag.h"
#include"ioflow.h"
#include<chrono>
#include<unordered_map>
#include<cmath>
#include<cstdlib>
#include<cstring>

namespace
{
    double now()
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    }

    //  ------------------------------------------------ reference backends
    //  the kernels in loops on the CPU, one thread, run at once
    template<class PAR,class REAL,void (*RUN)(const PAR&,const sfl_launch&,char*,const long*,int,int)>
    class sfl_reference final : public sflow_device_backend
    {
    public:
        ~sfl_reference() override {std::free(mem);}

        std::string name() const override
        {
            return sizeof(REAL)==4 ? "reference (CPU, single precision)" : "reference (CPU, double precision)";
        }

        int bits() const override {return 8*(int)sizeof(REAL);}

        char* alloc(long bytes,std::string &err) override
        {
            std::free(mem);
            mem=(char*)std::calloc((size_t)bytes,1);
            if(mem==nullptr) err="no memory for "+std::to_string(bytes)+" bytes";
            return mem;
        }

        void launch(const sfl_host_par &H,const sfl_launch &L,const long *off) override
        {
            PAR Q;
            sfl_par_from<PAR,REAL>(Q,H);

            //  one group of work items: one work item that does all of it, in order
            if(L.one!=0)
            {
                sfl_launch M=L;
                M.gx=1;
                M.gy=1;
                Q.tg=1;
                RUN(Q,M,mem,off,0,1);
                return;
            }

            long gx,gy;
            sfl_grid(L.k,H.nx,H.ny,H.rb,gx,gy);
            RUN(Q,L,mem,off,0,L.k>=SFK_N ? L.gy : (int)gy);
        }

        bool sync(std::string&) override {return true;}

        //  the arrays of other grids (multi-block): their offsets from this memory
        void launch_x(const sfl_host_par &H,const sfl_launch &L,const long *aoff,sflow_device_backend *const *own) override
        {
            sfl_launch M=L;
            long o[32];
            for(int n=0;n<L.na;++n)
            {
                const char *b=own[n]!=nullptr ? static_cast<const sfl_reference*>(own[n])->mem : mem;
                o[n]=(long)(b-mem)+aoff[n];
                M.a[n]=n;
            }
            launch(H,M,o);
        }

    private:
        char *mem=nullptr;
    };

    //  the tables of the WENO coefficients of the grid
    struct sfl_weno_tables : public weno_nug_func
    {
        explicit sfl_weno_tables(lexer *p) : weno_nug_func(p) {}
    };
}

//  ---------------------------------------------------------- what is in
//  the sides (1 x-, 2 x+, 4 y-, 8 y+) on which vel_bc gives the velocities of the ghost cells zero gradient: the inflow
//  sides (boundary condition 1, 6) of the relaxation wave generation (B 98 2) that are no open edge; -1 a side that is
//  that over part of its length only
static int sfl_neumann_sides(lexer *p)
{
    if(p->B98!=2)
    return 0;

    int in[5]={0,0,0,0,0}, all[5]={0,0,0,0,0};

    for(int n=0;n<p->gcbsl4_count;++n)
    {
        const int cs=p->gcbsl4[n][3], bc=p->gcbsl4[n][4];

        if(cs<1 || cs>4)
        continue;

        const bool open=(cs==1 && p->open_xm==1) || (cs==4 && p->open_xp==1) || (cs==3 && p->open_ym==1) || (cs==2 && p->open_yp==1);

        ++all[cs];
        if((bc==1 || bc==6) && !open)
        ++in[cs];
    }

    const int bit[5]={0,1,8,4,2};
    int m=0;

    for(int cs=1;cs<=4;++cs)
    if(in[cs]>0)
    {
        if(in[cs]!=all[cs])
        return -1;
        m|=bit[cs];
    }

    return m;
}

//  a boundary condition of B 60: 2 inflow, 3 outflow, 0 neither
static int sfl_iobc(int bc)
{
    return (bc==1 || bc==6) ? 2 : ((bc==2 || bc==7 || bc==8) ? 3 : 0);
}

static bool sfl_open_side(lexer *p,int cs)
{
    return (cs==1 && p->open_xm==1) || (cs==4 && p->open_xp==1) || (cs==3 && p->open_ym==1) || (cs==2 && p->open_yp==1);
}

//  the kinds of the cells along the edges (sflow_device::edge_kind) of the sides 1 x-, 2 x+, 3 y-, 4 y+: 0 a wall, 1 an open
//  edge of B 520, 2 the inflow (boundary condition 1, 6) and 3 the outflow (2, 7, 8) of B 60, 4 a patch outlet and 5 a patch
//  inlet (B 440-442, patchBC_codes.h); f: the patches with a given water level.  io the cells left out at -i, nx, ny the
//  grid of the device.  Per side: its kind, or 9 a side with several of them
static void sfl_edge_kinds(lexer *p,int io,int nx,int ny,std::vector<int> k[5],std::vector<int> f[5],int ks[5])
{
    const int sd[5]={0,1,4,3,2};
    const int open[5]={0,p->open_xm,p->open_xp,p->open_ym,p->open_yp};
    std::vector<char> in[5];

    for(int s=1;s<=4;++s)
    {
        k[s].assign(s<=2 ? ny : nx,open[s]==1 ? 1 : 0);
        f[s].assign(k[s].size(),0);
        in[s].assign(k[s].size(),0);
    }

    for(int n=0;n<p->gcbsl4_count;++n)
    {
        const int i=p->gcbsl4[n][0]-io, j=p->gcbsl4[n][1], cs=p->gcbsl4[n][3], bc=p->gcbsl4[n][4];

        if(cs<1 || cs>4)
        continue;

        const int s=sd[cs], m=s<=2 ? j : i;

        //  (not a solid inside the grid)
        if(m<0 || m>=(int)k[s].size() || (s==1 && i!=0) || (s==2 && i!=nx-1) || (s==3 && j!=0) || (s==4 && j!=ny-1))
        continue;

        in[s][m]=1;

        if(open[s]==1)
        continue;

        if(patch_bc(bc))
        {
            k[s][m]=patch_inlet(bc) ? 5 : 4;
            f[s][m]=patch_fsf(bc) ? 1 : 0;
        }
        else
        if(p->B60>=1 && (bc==1 || bc==6))
        k[s][m]=2;
        else
        if(p->B60>=1 && (bc==2 || bc==7 || bc==8))
        k[s][m]=3;
    }

    for(int s=1;s<=4;++s)
    {
        ks[s]=open[s]==1 ? 1 : -1;

        for(size_t m=0;m<k[s].size() && ks[s]!=9;++m)
        if(in[s][m]==1)
        ks[s]=ks[s]<0 ? k[s][m] : (ks[s]==k[s][m] ? ks[s] : 9);

        ks[s]=std::max(ks[s],0);
    }
}

static bool sfl_patches(lexer *p)
{
    for(int n=0;n<p->gcbsl4_count;++n)
    if(patch_bc(p->gcbsl4[n][4]))
    return true;

    return false;
}

std::string sflow_device::unsupported(lexer *p,fdm2D *b,ioflow *pflow)
{
    if(p->mpi_size>1)
    return "more than one rank (M 10): the device holds the whole grid, run it on one rank";
    if(p->periodic1>0 || p->periodic2>0)
    return "periodic sides (DIVEMesh C 21, C 22)";
    if(p->A380>0)
    return "ice floes (A 380)";
    if(p->P167>0)
    return "discharge gauges (P 167)";
    if(outflow_open(p))
    return "the outflow B 77 5";
    //  the semi-implicit step (sflow_device_si.cpp)
    const bool sim=(p->A226==1);

    if(sim && p->A210!=1 && (p->A211<4 || p->A213!=1))
    return "A 210 "+std::to_string(10+p->A210)+" with A 211 "+std::to_string(p->A211)+", A 213 "+std::to_string(p->A213)+": WENO5 with the WENO-Z weights only (A 211 4, A 213 1)";
    if(!sim && p->A210!=2 && p->A210!=3)
    return "A 210 "+std::to_string(p->A210)+": the explicit schemes A 210 2 and 3 and the semi-implicit A 210 11, 12 and 13 only";
    if(p->A220!=0 && p->A220!=2 && p->A220!=3)
    return "A 220 "+std::to_string(p->A220)+": the hydrostatic model A 220 0 and the non-hydrostatic pressure A 220 2 and 3";
    //  the explicit step with the non-hydrostatic pressure (sflow_device_ex.cpp): the flux of WH (A 214 1), a uniform grid
    //  (the rows of the pressure divided by the depth are symmetric), closed edges
    if(!sim && p->A220!=0)
    {
        //  A 221 0: off within two cells of a dry cell (sflow_eta::wetdrydeep); the device has the rule of A 221 1 and 2
        if(p->A221!=1 && p->A221!=2)
        return "A 221 "+std::to_string(p->A221)+" with the explicit step and the non-hydrostatic pressure: A 221 1 and 2 only";
        if(p->A214!=1)
        return "the non-hydrostatic pressure with the explicit step and A 214 "+std::to_string(p->A214)+" (A 214 1 only)";
        const int mg=increment::marge;
        for(int q=1;q<p->knox;++q)
        if(fabs(p->DXN[q+mg] - p->DXN[mg])>1.0e-10*p->DXN[mg] || fabs(p->DXP[q+mg] - p->DXP[mg])>1.0e-10*p->DXP[mg])
        return "the non-hydrostatic pressure with the explicit step on a grid with a varying cell size in x";
        for(int q=1;q<p->knoy;++q)
        if(fabs(p->DYN[q+mg] - p->DYN[mg])>1.0e-10*p->DYN[mg] || fabs(p->DYP[q+mg] - p->DYP[mg])>1.0e-10*p->DYP[mg])
        return "the non-hydrostatic pressure with the explicit step on a grid with a varying cell size in y";
        if(p->open_xm==1 || p->open_xp==1 || p->open_ym==1 || p->open_yp==1)
        return "the non-hydrostatic pressure with the explicit step and open edges (B 520)";
    }
    if(p->A220!=0 && p->A210==1)
    return "the non-hydrostatic pressure (A 220 "+std::to_string(p->A220)+") with A 210 11: A 210 12 and 13 only";
    //  the free stream outflow: the CPU step marks its cells as breaking (sflow_eta::breaking)
    if(!sim && p->A220!=0 && p->B77==10 && p->gcslout_count>0)
    return "the outflow B 77 10 with the explicit step and the non-hydrostatic pressure";
    if(!sim && (p->A211<4 || p->A213!=1))
    return "A 211 "+std::to_string(p->A211)+", A 213 "+std::to_string(p->A213)+": WENO5 with the WENO-Z weights only (A 211 4, A 213 1)";
    if(!sim && p->A225!=1)
    return "A 225 "+std::to_string(p->A225)+": the HLL flux A 225 1 only";
    if(sim && p->A221!=1 && p->A221!=2)
    return "A 221 "+std::to_string(p->A221)+" with the semi-implicit step: A 221 1 and 2 only";
    if(sim && p->A221==2 && p->A210==1)
    return "A 221 2 with A 210 11: A 210 12 and 13 only";
    if(sim && p->A220!=0 && p->A231>0.0)
    return "the mass flux dissipation A 231 of the semi-implicit step with the non-hydrostatic pressure";
    if(sim && p->W120!=0)
    return "the rheology core (W 120)";
    //  subgrid bathymetry (A 237 1; sflow_device_sub.cpp)
    if(p->A237==1)
    {
        if(p->geo_curv==1 || p->geo_mb>0)
        return "subgrid bathymetry (A 237 1) on curvilinear and multi-block grids (G 50)";
        if(p->A750>0)
        return "subgrid bathymetry (A 237 1) with REEF3D::SEASTATE (A 750)";
    }
    //  turbulence and the horizontal diffusion (sflow_device_turb.cpp)
    if(p->A260<0 || p->A260>4)
    return "the turbulence model A 260 "+std::to_string(p->A260);
    if(p->A212<0 || p->A212>2)
    return "diffusion A 212 "+std::to_string(p->A212);
    if(p->A218!=0 && p->A218!=1)
    return "A 218 "+std::to_string(p->A218);
    if(p->A243<0 || p->A243>2)
    return "A 243 "+std::to_string(p->A243);
    if(p->A246==4 || p->A242!=0)
    return "the breaking models A 246 4 and A 242";
    if(p->A219==2)
    return "the advective time step limit A 219 2";
    if(p->N48==0)
    return "a fixed time step (N 48 0)";
    if(p->G1>0)
    return "mesh refinement (G 1)";
    //  multi-block grids (G 50 1): the explicit hydrostatic step on one rank, every block on its own device
    //  (sflow_f_device_mb.cpp)
    if(p->geo_mb>0 && ((p->A210!=3 && p->A226!=1) || p->A220!=0 || p->A212!=0 || p->A260!=0 || p->mpi_size>1))
    return "multi-block grids (G 50 1) other than with the hydrostatic explicit step (A 210 3) or semi-implicit step (A 210 11/12/13), A 212 0 and A 260 0, on one rank";
    //  curvilinear grids (G 50, sflow_curv): the explicit step (A 210 2/3) and the semi-implicit step (A 210 11/12/13),
    //  both with the non-hydrostatic pressure (A 220 2/3)
    if(p->geo_curv==1)
    {
        if(sim && p->B98>0)
        return "curvilinear grids (G 50) with the semi-implicit step and the relaxation wave generation (B 98)";
        if(sim && p->A221==2)
        return "curvilinear grids (G 50) with the semi-implicit step and A 221 2";
        if(p->X10>0)
        return "curvilinear grids (G 50) with 6DOF bodies and ships (X 10)";
        if(p->B99>0)
        return "curvilinear grids (G 50) with a numerical beach (B 99)";

        for(int i=0;i<p->knox;++i)
        for(int j=0;j<p->knoy;++j)
        if(p->flagslice4[(i-p->imin)*p->jmax + (j-p->jmin)]<0)
        return "curvilinear grids (G 50) with solids inside the grid";

        //  B 60: the inflow on the x- side, the outflow on the x+ side (vel_bc: ioside_in, ioside_out)
        if(p->B60>0)
        for(int n=0;n<p->gcbsl4_count;++n)
        if((sfl_iobc(p->gcbsl4[n][4])==2 && p->gcbsl4[n][3]!=1) || (sfl_iobc(p->gcbsl4[n][4])==3 && p->gcbsl4[n][3]!=4))
        return "curvilinear grids (G 50) with in- or outflow (B 60) other than the inflow at x- and the outflow at x+";
    }
    if(p->j_dir!=1 || p->knox<4 || p->knoy<4)
    return "grids with fewer than 4 cells in x or y";
    if(p->X10>0 && p->X10!=3)
    return "6DOF bodies (X 10 1, 2)";
    //  the ship pressure (X 10 3): the semi-implicit step, the pressure of the hull of an STL file at its draft
    if(p->X10==3 && p->A226!=1 && p->X402<1)
    return "the ship pressure (X 10 3) with the explicit step and X 402 "+std::to_string(p->X402)+" (X 402 1, 2 and 3 only)";
    if(p->X10==3 && p->X400!=2 && p->X400!=10)
    return "pressure patches other than the box (X 400 2) and the draft of an STL hull (X 400 10)";
    //  X 410 1: the pressure from the level at the hull, which the host does not have (X 402: the HLL fluxes of the
    //  explicit step, not in the semi-implicit one)
    if(p->X10==3 && p->X410!=0)
    return "the ship pressure with the level at the hull (X 410 1)";
    //  sediment: the bed update on the host at its interval (S 44, S 46; sflow_f_device_sed.cpp)
    if(p->S10>0 && p->S120>0)
    return "the depth-averaged suspended load (S 120)";
    if(p->S10>0 && p->X10>0)
    return "sediment transport (S 10) with bodies and ships (X 10)";
    if(p->S98>0.0)
    return "the dispersion by the spiral flow (S 98)";
    //  in- and outflow (B 60) and the patches (B 440-442): the discharge and the ghost cells of the inflow from the host
    //  (ioflow_f, patchBC_2D)
    if(p->B60>0)
    {
        if(p->B90>0)
        return "in- and outflow (B 60) with waves (B 90)";
        if(p->A220!=0 && !sim)
        return "in- and outflow (B 60) with the explicit step and the non-hydrostatic pressure (A 220 "+std::to_string(p->A220)+")";
        for(int n=0;n<p->gcbsl4_count;++n)
        if(sfl_iobc(p->gcbsl4[n][4])!=0 && sfl_open_side(p,p->gcbsl4[n][3]))
        return "in- and outflow (B 60) on an open edge (B 520)";
    }
    if(sfl_patches(p))
    {
        if(p->B90>0 || p->B98>0)
        return "patch in- and outlets (B 440-442) with waves (B 90)";
        if(p->A220!=0 && !sim)
        return "patch in- and outlets (B 440-442) with the explicit step and the non-hydrostatic pressure (A 220 "+std::to_string(p->A220)+")";
        if(p->geo_mb>0)
        return "patch in- and outlets (B 440-442) on multi-block grids (G 50 1)";
        if(p->S10>0)
        return "patch in- and outlets (B 440-442) with sediment transport (S 10)";
        for(int n=0;n<p->gcbsl4_count;++n)
        if(patch_bc(p->gcbsl4[n][4]))
        {
            const int i=p->gcbsl4[n][0], j=p->gcbsl4[n][1], cs=p->gcbsl4[n][3];
            if(sfl_open_side(p,cs))
            return "patch in- and outlets (B 440-442) on an open edge (B 520)";
            if((cs==1 && i!=0) || (cs==4 && i!=p->knox-1) || (cs==3 && j!=0) || (cs==2 && j!=p->knoy-1))
            return "patch in- and outlets (B 440-442) on a solid inside the grid";
        }
    }

    //  waves and tides (B 90): the open edges are in
    {
        const std::string w=pflow->device_unsupported(p);
        if(!w.empty())
        return w;
    }
    {
        const std::string h=hydro_unsupported(p,b);
        if(!h.empty())
        return h;
    }
    if((b->wave!=nullptr || p->A750>0) && p->A770==1)
    return "the surfbeat of REEF3D::SEASTATE (A 770 1)";
    if(b->slide!=nullptr || p->W150>0)
    return "the slide layer (W 150)";
    if(p->W120>0 || p->W90>0)
    return "rheology (W 90, W 120)";
    if(p->F74>0)
    return "the staged release (F 74)";
    if(p->imin!=-3 || p->jmin!=-3 || p->imax!=p->knox+6 || p->jmax!=p->knoy+6)
    return "this layout of the slices";

    if(sfl_neumann_sides(p)<0)
    return "the relaxation wave generation (B 98 2) on a side that is an inflow side over part of its length";

    //  an open edge (iowave) is open along its whole length
    for(int n=0;n<p->gcbsl4_count;++n)
    {
        const int cs=p->gcbsl4[n][3], bc=p->gcbsl4[n][4];
        //  open: an open edge of B 520 or the in- and outflow of B 60
        const bool open=(cs==1 && p->open_xm==1) || (cs==4 && p->open_xp==1) || (cs==3 && p->open_ym==1) || (cs==2 && p->open_yp==1)
                     || (p->B60>=1 && (bc==1 || bc==6 || bc==2 || bc==7 || bc==8)) || patch_bc(bc);
        //  an in- or outflow side that is not open (no B 98 3+, B 99 3+, B 60): a wall, as the CPU (vel_bc, bc_setup)
        const bool ioin=(bc==1 || bc==6) && p->B98<3 && p->B60<1;
        const bool ioout=(bc==2 || bc==7 || bc==8) && p->B99<3 && p->B60<1;
        const bool wall=(bc==21 || bc==3);

        if(!open && !wall && !ioin && !ioout)
        return "an in- or outflow edge that is not an open edge of B 520 (boundary condition "+std::to_string(bc)+")";
        if(open && wall)
        return "an open edge (B 520) with wall segments";
    }

    return "";
}

//  the ghost cells of the solids inside the grid, from the boundary list of the cells (gcbsl4) in its order: an entry
//  whose first ghost cell lies inside the grid (the edges of the grid are the edge kernels'); ghost depth as
//  sflow_momentum_func::ghost_depth
void sflow_device::solid_list(lexer *p)
{
    gl.clear();
    gn.clear();

    for(int n=0;n<p->gcbsl4_count;++n)
    {
        const int li=p->gcbsl4[n][0], i=li-io, j=p->gcbsl4[n][1], cs=p->gcbsl4[n][3];
        const int di=(cs==1) ? -1 : (cs==4 ? 1 : 0), dj=(cs==3) ? -1 : (cs==2 ? 1 : 0);

        if(i+di<0 || i+di>=nx || j+dj<0 || j+dj>=ny)
        continue;

        const int d=p->gcbsl4[n][2];
        gl.push_back((double)((long)(i+3)*nj + j+3));
        gl.push_back((double)(di*nj + dj));
        gl.push_back((double)((d>0 && d<3) ? d : 3));
        gl.push_back(di!=0 ? 1.0 : 2.0);

        //  curvilinear grid: the normal of the wall face of the cell (sflow_curv::wall_mirror)
        double nxw=(di!=0) ? 1.0 : 0.0, nyw=(di!=0) ? 0.0 : 1.0, len;
        if(p->geo_curv==1)
        {
            if(cs==1) sflow_curv::normal(p,1,li-1,j,nxw,nyw,len);
            if(cs==4) sflow_curv::normal(p,1,li,j,nxw,nyw,len);
            if(cs==2) sflow_curv::normal(p,2,li,j,nxw,nyw,len);
            if(cs==3) sflow_curv::normal(p,2,li,j-1,nxw,nyw,len);
        }
        gn.push_back(nxw);
        gn.push_back(nyw);
    }

    ngl=(int)gl.size()/4;

    //  the corners (ghostcell::dgcslpol4 after the list in gcsl_start4, Y 40 1/3): the diagonal ghost cell of a cell at
    //  a corner takes the level of the cell (the explicit step: sfl_solid_ghost_e); entries after the list
    std::vector<long> dgd, dgs;
    if(p->Y40==1 || p->Y40==3)
    for(int n=0;n<p->dgcsl4_count;++n)
    {
        const int i=p->dgcsl4[n][0]-io, j=p->dgcsl4[n][1], c=p->dgcsl4[n][2];
        const int di=(c==1 || c==4) ? -1 : 1, dj=(c==1 || c==2) ? -1 : 1;

        if(c<1 || c>4 || i+di<0 || i+di>=nx || j+dj<0 || j+dj>=ny)
        continue;

        const long q=(long)(i+3)*nj + j+3;
        gl.push_back((double)q);
        gl.push_back((double)(di*nj + dj));
        gl.push_back(0.0);
        gl.push_back(0.0);
        gn.push_back(0.0);
        gn.push_back(0.0);
        dgd.push_back(q + di*nj + dj);
        dgs.push_back(q);
    }
    ndg=(int)dgd.size();

    //  the copies of the list in its order, each ghost cell with its last one; if no copy reads a cell another one
    //  writes, the order does not matter and each copy is a work item of its own (sis_solid_ghost_p)
    std::vector<long> dst, src;
    std::vector<double> sgn;
    std::vector<long> cel, ent;
    std::unordered_map<long,long> last;

    for(int n=0;n<ngl;++n)
    {
        const long q=(long)gl[4*n], d=(long)gl[4*n+1];
        const int gd=(int)gl[4*n+2];
        const double su=((int)gl[4*n+3]==1) ? -1.0 : 1.0;

        for(int k=0;k<gd;++k)
        {
            last[q+(k+1)*d]=(long)dst.size();
            dst.push_back(q+(k+1)*d);
            src.push_back(q-k*d);
            sgn.push_back(su);
            cel.push_back(q);
            ent.push_back(n);
        }
    }

    gpar=true;
    for(long s : src)
    if(last.count(s)>0)
    gpar=false;

    //  the level of a ghost cell: of its last corner if it has one, else of the cell of its last entry
    std::unordered_map<long,long> dlast;
    for(long c=0;c<(long)dgd.size();++c)
    dlast[dgd[c]]=dgs[c];

    gt.clear();
    gx.clear();
    std::vector<double> gnx;
    for(long c=0;c<(long)dst.size();++c)
    if(last[dst[c]]==c)
    {
        gt.push_back((double)dst[c]);
        gt.push_back((double)src[c]);
        gt.push_back(sgn[c]);
        gx.push_back((double)dst[c]);
        gx.push_back((double)src[c]);
        gx.push_back((double)(dlast.count(dst[c])>0 ? dlast[dst[c]] : cel[c]));
        gx.push_back(sgn[c]);
        gnx.push_back(gn[2*ent[c]]);
        gnx.push_back(gn[2*ent[c]+1]);
    }

    //  corners whose diagonal cell no entry of the list writes: the level alone
    for(auto &e : dlast)
    if(last.count(e.first)==0)
    {
        gx.push_back((double)e.first);
        gx.push_back((double)e.first);
        gx.push_back((double)e.second);
        gx.push_back(0.0);
        gnx.push_back(0.0);
        gnx.push_back(0.0);
    }
    ngx=(int)gx.size()/4;
    gn.insert(gn.end(),gnx.begin(),gnx.end());

    ngt=(int)gt.size()/3;
    gpar=gpar && ngt>0;
}

//  the weights of the numerical beach (B 99 1/2) of the cells, from the ioflow of the CPU (sflow_f::device_ini)
void sflow_device::set_outlevel(double v)
{
    P.lvo=v;
    P.lvl=bits==32 ? v - (double)(float)v : 0.0;
}

void sflow_device::set_walls(lexer *p,const std::vector<double> &dx,const std::vector<double> &dy)
{
    host_range(N,[&](long q0,long q1)
    {
    for(long q=q0;q<q1;++q)
    {
        set(SFA_DWX,q,dx[q+qo]);
        set(SFA_DWY,q,dy[q+qo]);
    }
    });
}

void sflow_device::set_beach(lexer *p,const std::vector<double> &w)
{
    beach=true;
    P.xbeach=xnh ? 1 : 0;
    for(long q=0;q<N;++q)
    set(SIA_NB,q,q<(long)w.size() ? w[q] : 1.0);
}

//  the relaxation wave generation (B 98 2): the cells of the generation zone (sflow_f::device_ini, iowave::device_gen).
//  Without a numerical beach its weights are 1 (the relaxation of the semi-implicit step, sis_relax, then only clamps
//  the level and clears duh, dvh for the face discharges, as the CPU's relax does every step)
void sflow_device::set_gen(lexer *p,const std::vector<int> &ci,const std::vector<int> &cj,const std::vector<double> &w,int sw,const sflow_device_waves *gw)
{
    const int n=std::min((int)ci.size(),ngen);

    if(n<=0 || sw==0)
    return;

    gen=true;
    P.ngen=n;
    P.gsw=(sw & ((xnh || nh) ? 15 : 7)) | (P.gsw & 240);

    for(int k=0;k<n;++k)
    {
        set(SIA_GEN,6L*k,(double)((long)(ci[k]+3)*nj + cj[k]+3));
        set(SIA_GEN,6L*k+1,w[k]);
        for(int m=2;m<6;++m)
        set(SIA_GEN,6L*k+m,0.0);
    }

    if(gwn>0 && gw!=nullptr && (long)gw->ph.size()==2L*n*gwn)
    {
        P.gwm=gwn;
        P.gwl=gw->levels;
        P.gwd=gw->wd;
        gwts=gw->ts;
        gwte=gw->te;
        gwe=gw->we;

        for(long k=0;k<(long)gw->ph.size();++k)
        set(SIA_GWP,k,gw->ph[k]);

        for(long k=0;k<(long)gw->comp.size();++k)
        set(SIA_GWK,k,gw->comp[k]);
    }

    if(!beach && si)
    set_beach(p,std::vector<double>(N,1.0));
}

void sflow_device::gen_targets(const std::vector<double> &t,double ramp)
{
    if(!gen)
    return;

    P.gr=ramp;

    for(int k=0;k<P.ngen;++k)
    for(int m=0;m<4;++m)
    set(SIA_GEN,6L*k+2+m,4L*k+m<(long)t.size() ? t[4L*k+m] : 0.0);
}

//  the wave theory of the zone on the device: the phases of the components in time, in double on the host
void sflow_device::gen_waves(double t,double ramp)
{
    if(!gen || gwn==0)
    return;

    P.gr=ramp;

    //  outside its time window: still water
    const double on=(t>=gwts && t<=gwte) ? 1.0 : 0.0;

    for(int m=0;m<gwn;++m)
    {
        const double b=-gwe[2*m]*t - gwe[2*m+1];
        set(SIA_GWT,2L*m,on*cos(b));
        set(SIA_GWT,2L*m+1,on*sin(b));
    }

    const int a[5]={SIA_GEN,SFA_DEP,SIA_GWP,SIA_GWK,SIA_GWT};
    launch(SIK_GWAVE,a,5,P.ngen,1);
}

//  X 10 3: the level of the ship pressure of the step in a window of cells (sflow_f::device_ship)
void sflow_device::set_ship(lexer *p,int i0,int i1,int j0,int j1,const std::vector<double> &v,const std::vector<double> &vn)
{
    const double rg=p->W1*fabs(p->W22);
    long k=0;

    for(int i=i0;i<i1;++i)
    for(int j=j0;j<j1;++j)
    {
        const long q=(long)(i+3)*nj + j+3;
        set(SIA_SPS,q,-v[k]/rg);

        if(shn_on)
        set(SIA_SPN,q,-vn[k]/rg);

        ++k;
    }
}

void sflow_device::set_ship_end()
{
    //  the explicit step: the ghost cells of the grid and of the solids take the level of their cell (pressure_head:
    //  gcsl_start4 with 50)
    if(!si)
    ex_neu(SIA_SPS);
}

//  ------------------------------------------------------------- set-up
sflow_device::sflow_device(lexer *p,fdm2D *b,std::string &err,int ng,int tlo,int thi,const sflow_device_waves *gw)
{
    if(p->N60==1)
    {
#if REEF3D_SFLOW_METAL
    be=sflow_device_metal_create(err);
#else
    err="the Metal GPU (N 60 1) is in the macOS builds only; N 60 2 is the reference device on the CPU";
#endif
    }
    else if(p->N60==2)
    be=new sfl_reference<sfk32::sfl_par,float,&sfk32::sfl_run>();
    else if(p->N60==3)
    be=new sfl_reference<sfk64::sfl_par,double,&sfk64::sfl_run>();
    else
    err="N 60 "+std::to_string(p->N60)+": 1 Metal GPU, 2 reference device, 3 reference device in double";

    if(be==nullptr)
    return;

    bits=be->bits();
    ngen=std::max(ng,0);
    gwn=(gw!=nullptr && ngen>0) ? gw->M : 0;
    io=std::max(tlo,0);
    nx=p->knox - io - std::max(thi,0);
    ny=p->knoy;
    ni=nx+6;
    nj=ny+6;
    qo=(long)io*nj;
    N=(long)ni*nj;
    rk=(p->A210==2) ? 2 : 3;

    const int rb=SFL_RB;
    nb=(ny+rb-1)/rb;

    si=(p->A226==1);
    //  a free outfall (the level of the outflow at or below the bed of the cell): the explicit step on Cartesian grids too
    P.fall=(si || p->geo_curv!=1) ? 1 : 0;
    P.bri=(!si && p->B60>0 && (p->F50==2 || p->F50==3) && p->geo_curv!=1) ? 1 : 0;
    nh=si && (p->A220==2 || p->A220==3);
    //  hydraulic structures (A 238 1): their faces and cells
    if(si && b->struc!=nullptr)
    struc_lists(p,b);
    //  subgrid bathymetry (A 237 1): the levels of its tables, one more for the entries without any
    if(si && b->sg!=nullptr)
    {
        sgh=b->sg;
        for(int d=0;d<3;++d)
        {
            const sflow_subgrid_table &t=sgh->table(d);
            sgl[d]=1;
            for(int c=0;c<t.size();++c)
            sgl[d]+=t.levels(c);
        }
    }
    xnh=!si && (p->A220==2 || p->A220==3);
    P.xps=(!si && p->X10==3 && p->X402>=1) ? 1 : 0;
    P.rig=(!si && p->X10==3 && p->X402>=2) ? 1 : 0;
    hull=(p->X10==3 && p->X402>=2 && !nh) ? 1 : 0;
    shn_on=(p->X10==3 && si);
    xdf=!si && p->A212!=0;
    P.xfd=xdf ? 1 : 0;
    idiff=si && p->A212!=0;
    //  turbulence (A 260) and the diffusion with a viscosity of the cells (sflow_device_turb.cpp)
    tum=p->A260;
    dexp=(p->A212==1);
    town=(p->geo_curv==1 && tum>=3 && dexp);
    tdf=(tum>0 || dexp || (p->A212!=0 && p->geo_curv==1));
    //  wave breaking (sflow_eta::breaking): with the non-hydrostatic pressure; the hydrostatic explicit step: for the
    //  viscosity of the breaking cells only (A 246 2 with A 212 2)
    brk=(p->A246>=1 && p->A246!=4 && (nh || xnh || (xdf && p->A246==2))) ? (p->A246==2 ? 2 : 1) : 0;
    //  the maxima of the run (P 112, P 115) on the device (sflow_f::device_max decides whether it uses them)
    mxon=(p->P112>0 || p->P115>0);
    //  W 200 evaluated on the device: the file of W 200 2 (not moving, its records loaded: sflow_f::device_ini), not the
    //  drag of the sea state; REEF3D_SFLOW_DEVICE_METHOST=1 keeps it on the host (met_set)
    mev=false;
    mnw=0;
    mfo=b->met;
    if(b->met!=nullptr && b->met->wind && getenv("REEF3D_SFLOW_DEVICE_METHOST")==nullptr)
    {
        met_file *mf=b->met->provider()->file();
        if(mf!=nullptr && mf->device_ok())
        {
            mev=true;
            mnw=mf->window_nodes();
        }
    }
    P.mev=mev ? 1 : 0;
    P.mnw=mnw;
    P.mcurv=(p->geo_curv==1) ? 1 : 0;
    P.mlaw=met_drag_law(p->W207,p->W200);
    P.mcap=p->W213;
    //  REEF3D::SEASTATE (A 750): the wave force, the Stokes mass source (A 751 2), the drag of the sea state (W 207 7), the
    //  mixing by the breaking waves (A 748 1)
    P.wvf=(b->wave!=nullptr) ? (1 | (p->A751==2 ? 2 : 0) | (p->A770!=1 && p->A748==1 ? 8 : 0)
          | (b->met!=nullptr && b->met->wind && P.mlaw==7 && b->met->wave_roughness()!=nullptr ? 4 : 0)) : 0;
    P.mzc=p->W228;
    P.mzf=(p->W229==1) ? 1 : 0;
    P.mflo=p->W214;
    //  REEF3D::HYDRO (sflow_device_hydro.cpp)
    hydro_begin(p,b);
    prof=getenv("REEF3D_SFLOW_DEVICE_PROFILE")!=nullptr;
    ktime.assign(SIK_N,0.0);
    kcnt.assign(SIK_N,0);
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_NHM"))
    nhm=std::max(atoi(e),2);
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_NHSYNC"))
    nhgs=atoi(e)==0;
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_CFUSE"))
    cfuse=atoi(e)!=0;
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_CMAX"))
    cmax=std::max(atol(e),16L);
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_WDMERGE"))
    wdmerge=atoi(e)!=0;
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_NHPAD"))
    nhpad=std::max(atoi(e),0);
    P.nhm=nhm;

    const long w=bits/8;
    long o=0;
    off.assign(SFA_N+1,0);
    for(int a=0;a<SFA_N;++a)
    {
        off[a]=o;
        long n=N*w;
        if(a==SFA_CX)  n=36L*ni*w;
        if(a==SFA_CY)  n=36L*nj*w;
        if(a==SFA_RDX) n=ni*w;
        if(a==SFA_RDY) n=nj*w;
        if(a==SFA_RED) n=4L*nx*nb*w;
        if(a==SFA_EDX) n=10L*ny*w;
        if(a==SFA_EDY) n=10L*nx*w;
        if(a==SFA_MET) n=(p->geo_curv==1 ? 7L*N : 1L)*w;
        if(a==SFA_FC) n=5L*N*w;
        if(a==SFA_KS2) n=(b->veg!=nullptr ? 5L : 2L)*N*w;
        if(a==SFA_HSR || a==SFA_HYP || a==SFA_HXC) n=hydro_bytes(a,w);
        if(a==SFA_QOS || a==SFA_QOA) n=std::max((a==SFA_QOS ? 7 : 1)*nqo,1)*w;
        if(a>=SFA_WET0) n=N;
        o+=(n+255)/256*256;
    }
    off[SFA_N]=o;

    //  the ghost cells of the solids inside the grid
    solid_list(p);

    //  the cells of the outflow sides that take the level of F 50 2/3 (sflow_eta::depth_update; the semi-implicit
    //  step: for the wetting and drying sweep after the step only, each cell once, a corner of two outflow sides is in
    //  the list of both: its level is restored after the sweep, the second entry would save the level of the outflow)
    std::vector<double> ol;
    std::vector<char> olseen(si ? N : 0,0);
    if(p->F50==2 || p->F50==3)
    for(int n=0;n<p->gcslout_count;++n)
    {
        const int i=p->gcslout[n][0]-io, j=p->gcslout[n][1], cs=p->gcslout[n][3];

        if((cs==4 && p->open_xp==1) || (cs==3 && p->open_ym==1) || (cs==2 && p->open_yp==1) || (cs==1 && p->open_xm==1))
        continue;

        if(si)
        {
            const long q=(long)(i+3)*nj + j+3;
            if(!(i>=0 && i<nx && j>=0 && j<ny) || olseen[q])
            continue;
            olseen[q]=1;
        }

        if(i>=0 && i<nx && j>=0 && j<ny)
        ol.push_back((double)((long)(i+3)*nj + j+3));
        olq.push_back((long)(i+3)*nj + j+3);
    }
    //  subgrid bathymetry (A 237 1): the level of the outflow acts at the face only (sflow_eta::depth_update)
    if(sgh!=nullptr)
    ol.clear();
    nout=(int)ol.size();
    nqo=(!si && p->B60>0 && p->geo_mb==0) ? p->gcslout_count : 0;

    //  the explicit step: the arrays above and the lists of the ghost cells of the solids (the other arrays of the
    //  semi-implicit step empty); with the non-hydrostatic pressure its arrays and the solver of the semi-implicit step
    if(!si)
    {
        int na=SIA_N;
        if(xnh)
        {
            slx.push_back(nx); sly.push_back(ny);
            for(int l=1;l<6 && slx.back()>=8 && sly.back()>=8;++l)
            {
                slx.push_back((slx.back()+1)/2);
                sly.push_back((sly.back()+1)/2);
            }
            snb=(ny+63)/64;
            na=NHA_N + 6*((int)slx.size()-1);
        }
        else
        if(xdf || tdf)
        na=NHA_N;
        off.assign(na+1,0);
        o=0;
        for(int a=0;a<na;++a)
        {
            off[a]=o;
            long n=N*w;
            if(a==SFA_CX)  n=36L*ni*w;
            if(a==SFA_CY)  n=36L*nj*w;
            if(a==SFA_RDX) n=ni*w;
            if(a==SFA_RDY) n=nj*w;
            if(a==SFA_RED) n=4L*nx*nb*w;
            if(a==SFA_EDX) n=10L*ny*w;
            if(a==SFA_EDY) n=10L*nx*w;
            if(a==SFA_MET) n=(p->geo_curv==1 ? 7L*N : 1L)*w;
            if(a==SFA_FC) n=5L*N*w;
            if(a==SFA_KS2 || a==SIA_KS) n=(b->veg!=nullptr ? 5L : 2L)*N*w;
            if(a==SFA_HSR || a==SFA_HYP || a==SFA_HXC) n=hydro_bytes(a,w);
            if(a==SFA_QOS || a==SFA_QOA) n=std::max((a==SFA_QOS ? 7 : 1)*nqo,1)*w;
            if(a>=SFA_WET0) n=N;
            if(a>=SFA_N) n=0;
            if(a==SIA_NB) n=N*w;
            if(a==SIA_GEN) n=6L*std::max(ngen,1)*w;
            if(a==SIA_GWP) n=2L*std::max((long)ngen*gwn,1L)*w;
            if(a==SIA_GWK) n=7L*std::max(gwn,1)*w;
            if(a==SIA_GWT) n=2L*std::max(gwn,1)*w;
            if(a==SIA_SPS && P.xps!=0) n=N*w;
            if(a==SIA_LID && P.rig!=0) n=N*w;
            //  A 212 2: the arrays of the diffusion of the semi-implicit step, its increments in fdx, fdy
            if(xdf)
            {
                if(a>=SIA_DCE && a<=SIA_VHD) n=N*w;
                if(a==SIA_DPX) n=ni*w;
                if(a==SIA_DPY) n=nj*w;
                if(a==XNA_FDX || a==XNA_FDY) n=N*w;
            }
            if(xnh)
            {
                if(a==SIA_AXS || a==SIA_AYS || a==SIA_RR || a==SIA_DG || a==SIA_Z || a==SIA_R || a==SIA_D || a==SIA_PP
                   || a==SIA_AP || a==NHA_WH || a==NHA_P || a==NHA_PHI || (a>=XNA_WH1 && a<=XNA_GS) || (a>=XNA_S0 && a<=XNA_S8)) n=N*w;
                if(a==SIA_DPX) n=ni*w;
                if(a==SIA_DPY) n=nj*w;
                if(a==SIA_PART1 || a==SIA_PART2) n=(long)nx*snb*w;
                if(a==SIA_ROW1 || a==SIA_ROW2) n=(nx+64)*w;
                if(a==SIA_SC) n=32*w;
                if(a==XNA_RD) n=(long)nx*nb*w;
                if(a==XNA_ACT || a==XNA_XW || a==XNA_SW0 || a==XNA_SW1) n=N;
                //  curvilinear grid: the Jacobian of the cell gradients (as the semi-implicit step), the vectors of kflux
                if(a==SIA_CG) n=(p->geo_curv==1 ? 7L*N : 1L)*w;
                if(a==XNA_KV) n=(p->geo_curv==1 ? 4L*N : 1L)*w;
                if(a>=NHA_N)
                {
                    const int l=1 + (a-NHA_N)/6;
                    n=((long)(slx[l]+3)*(sly[l]+2) + 2)*w;
                }
            }
            if(tdf)
            {
                if(a==SIA_DPX) n=ni*w;
                if(a==SIA_DPY) n=nj*w;
                if(a==SIA_CG) n=(p->geo_curv==1 ? 7L*N : 1L)*w;
                if(a==XNA_KV) n=(p->geo_curv==1 ? 4L*N : 1L)*w;
            }
            if(a>=TUA_NUT && a<=TUA_SN) n=tubytes(a,w);
            if(brk>0 && a>=XNA_BRK && a<=XNA_BL1) n=(a<=XNA_SBK) ? N : (p->A248==1 ? N*w : 0);
            if(brk>0 && a==XNA_GS) n=N*w;
            if(a==SIA_GL) n=4L*std::max(ngl+ndg,1)*w;
            if(a==SIA_GX) n=4L*std::max(ngx,1)*w;
            if(a==SIA_GN) n=2L*std::max(ngl+ndg+ngx,1)*w;
            if(a==SIA_MBM) n=N;
            if(a>=SIA_MXE && a<=SIA_MXC) n=mxon ? N*w : w;
            if(a==SIA_MXW || a==SIA_MXPA) n=(mxon && mev) ? N*w : w;
            if(a==SIA_MST) n=mev ? 6L*N*w : w;
            if(a==SIA_WVF) n=P.wvf!=0 ? 7L*N*w : w;
            if(a==SIA_WVJ) n=(P.wvf&10)!=0 ? 2L*N*w : w;
            if(a==SIA_WVS) n=(P.wvf&2)!=0 ? N*w : w;
            if(a==SIA_Z0C) n=((P.wvf&4)!=0 ? 3001L : 1L)*w;
            if(a==SIA_MGG) n=mev ? 5L*N*w : w;
            if(a==SIA_MUV) n=mev ? 3L*N*w : w;
            if(a==SIA_MR0 || a==SIA_MR1) n=mev ? 3L*std::max(mnw,1L)*w : w;
            if(a==SIA_XQD || a==SIA_XQS || a==SIA_RU || a==SIA_RV || a==SIA_RW) n=w;
            if(a==SIA_OL) n=std::max(nout,1)*w;
            if(a==SIA_OLV) n=2L*std::max(nout,1)*w;
            o+=(n+255)/256*256;
        }
        off[na]=o;
    }

    //  the arrays of the semi-implicit step and the levels of its eta solve
    if(si)
    {
        slx.push_back(nx); sly.push_back(ny);
        for(int l=1;l<6 && slx.back()>=8 && sly.back()>=8;++l)
        {
            slx.push_back((slx.back()+1)/2);
            sly.push_back((sly.back()+1)/2);
        }
        snb=(ny+63)/64;

        //  the multigrid of the coupled solve (A 220 2/3): at most nhl levels of the eta solve, four, more on large
        //  grids until the coarsest has at most nhcoarse cells.  With its two sweeps a larger coarsest level is a poor
        //  solve: the iterations grew with the grid (river bend, 916 000 cells: 8.1 per step against 5.3 on the CPU;
        //  229 000 cells: 5.4 and 5.3).  REEF3D_SFLOW_DEVICE_NHCOARSE sets another size
        if(const char *e=getenv("REEF3D_SFLOW_DEVICE_NHCOARSE"))
        nhcoarse=std::max(atol(e),16L);
        while(nhl<(int)slx.size() && (long)slx[nhl-1]*sly[nhl-1]>nhcoarse)
        ++nhl;
        nhl=std::min(nhl,(int)slx.size());
        nhc0=NHA_N + 6*((int)slx.size()-1);
        nhp0=nhc0 + 3*(nhl-1);
        nhv0=nhp0 + nhl + 1;

        const int na=nhv0 + (nh ? 4*nhm+2 : 0);
        off.assign(na+1,0);
        o=0;
        for(int a=0;a<na;++a)
        {
            off[a]=o;
            long n=N*w;
            if(a==SFA_CX)  n=36L*ni*w;
            if(a==SFA_CY)  n=36L*nj*w;
            if(a==SFA_RDX || a==SIA_DPX) n=ni*w;
            if(a==SFA_RDY || a==SIA_DPY) n=nj*w;
            if(a==SFA_RED) n=4L*nx*nb*w;
            if(a==SFA_EDX) n=10L*ny*w;
            if(a==SFA_EDY) n=10L*nx*w;
            if(a==SFA_MET) n=(p->geo_curv==1 ? 7L*N : 1L)*w;
            if(a==SFA_FC) n=5L*N*w;
            if(a==SFA_KS2 || a==SIA_KS) n=(b->veg!=nullptr ? 5L : 2L)*N*w;
            if(a==SFA_HSR || a==SFA_HYP || a==SFA_HXC) n=hydro_bytes(a,w);
            if(a==SFA_QOS || a==SFA_QOA) n=std::max((a==SFA_QOS ? 7 : 1)*nqo,1)*w;
            if(a>=SFA_WET0 && a<SFA_N) n=N;
            if(a==SIA_CG) n=(p->geo_curv==1 ? 7L*N : 1L)*w;
            if(a==SIA_LID) n=w;
            if(a==SIA_HK || a==SIA_HS) n=hull!=0 ? N*w : w;
            if(a==SIA_SPN) n=shn_on ? N*w : w;
            //  hydraulic structures (A 238 1)
            if(a>=SIA_STF && a<=SIA_STQ) n=0;
            if(sth!=nullptr)
            {
            if(a==SIA_STF) n=5L*P.nst*w;
            if(a==SIA_STV) n=(long)P.nst*w;
            if(a==SIA_STC) n=struc_bytes(w);
            if(a==SIA_STS) n=N;
            if(a==SIA_STQ) n=N*w;
            }
            //  subgrid bathymetry (A 237 1)
            if(a>=SIA_SGCI && a<=SIA_SGJY) n=sub_bytes(a,w);
            if(a==SIA_SEX) n=28L*ny*w;
            if(a==SIA_SEY) n=28L*nx*w;
            if(a==SIA_RED) n=8L*nx*nb*w;
            if(a==SIA_PART1 || a==SIA_PART2) n=(long)nx*snb*w;
            if(a==SIA_ROW1 || a==SIA_ROW2) n=(nx+64)*w;
            if(a==SIA_SC) n=32*w;
            if(a==SIA_GL) n=4L*std::max(ngl+ndg,1)*w;
            if(a==SIA_GT) n=3L*std::max(ngt,1)*w;
            if(a==SIA_GX) n=0;
            if(a==SIA_GN) n=2L*std::max(ngl+ndg+ngx,1)*w;
            if(a==SIA_MBM) n=N;
            if(a>=SIA_MXE && a<=SIA_MXC) n=mxon ? N*w : w;
            if(a==SIA_MXW || a==SIA_MXPA) n=(mxon && mev) ? N*w : w;
            if(a==SIA_MST) n=mev ? 6L*N*w : w;
            if(a==SIA_WVF) n=P.wvf!=0 ? 7L*N*w : w;
            if(a==SIA_WVJ) n=(P.wvf&10)!=0 ? 2L*N*w : w;
            if(a==SIA_WVS) n=(P.wvf&2)!=0 ? N*w : w;
            if(a==SIA_Z0C) n=((P.wvf&4)!=0 ? 3001L : 1L)*w;
            if(a==SIA_MGG) n=mev ? 5L*N*w : w;
            if(a==SIA_MUV) n=mev ? 3L*N*w : w;
            if(a==SIA_MR0 || a==SIA_MR1) n=mev ? 3L*std::max(mnw,1L)*w : w;
            if(a==SIA_XQD || a==SIA_XQS || a==SIA_RU || a==SIA_RV) n=N*w;
            if(a==SIA_RW) n=N;
            if(a==SIA_OL) n=std::max(nout,1)*w;
            if(a==SIA_OLV) n=2L*std::max(nout,1)*w;
            if(a==SIA_GEN) n=6L*std::max(ngen,1)*w;
            if(a==SIA_GWP) n=2L*std::max((long)ngen*gwn,1L)*w;
            if(a==SIA_GWK) n=7L*std::max(gwn,1)*w;
            if(a==SIA_GWT) n=2L*std::max(gwn,1)*w;
            if(a==SIA_HOC || a==SIA_BCA || a==SIA_DWC) n=N;
            if(a>=SIA_DCE && a<=SIA_VHD) n=idiff ? N*w : 0;
            if(a>=SIA_N && a<NHA_N)
            {
                n=(nh && !(a>=XNA_WH1 && a<=XNA_BL1)) ? N*w : 0;
                if(brk>0 && a>=XNA_BRK && a<=XNA_SBK) n=N;
                if(brk>0 && a==XNA_GS) n=N*w;
                if(a>=TUA_NUT && a<=TUA_SN) n=tubytes(a,w);
                if(a==XNA_KV && tdf && p->geo_curv==1) n=4L*N*w;
                if(a==NHA_CC) n*=18;
                if(a==NHA_CX || a==NHA_CY || a==NHA_M5 || a==NHA_M2) n*=5;
                if(a==NHA_SC) n=nh ? (nhm+16 + 16 + (nhm+1)*nhm + 4*nhm + 2)*w : 0;
            }
            if(a>=NHA_N && a<nhc0)
            {
                const int l=1 + (a-NHA_N)/6;
                n=((long)(slx[l]+3)*(sly[l]+2) + 2)*w;
            }
            //  the matrices of the smoother by colour (nhs_pack): those of the levels, then the one of A 220 3
            if(a>=nhp0 && a<nhv0)
            {
                const int l=(a-nhp0<nhl) ? a-nhp0 : 0;
                n=nh ? 10L*slx[l]*((sly[l]+1)/2)*w : 0;
            }
            if(a>=nhc0 && a<nhp0)
            {
                const int l=1 + (a-nhc0)/3;
                n=nh ? ((long)(slx[l]+3)*(sly[l]+2) + 2)*w*((a-nhc0)%3==0 ? 5 : 1) : 0;
            }
            o+=(n+255)/256*256;
        }
        off[na]=o;
    }
    bytes=o;

    base=be->alloc(o,err);
    if(base==nullptr)
    {
        delete be;
        be=nullptr;
        return;
    }

    P.nx=nx; P.ny=ny; P.nj=nj;
    //  eta as two numbers in both precisions: the film of a dry cell, level wdc above its bed, is then a depth of
    //  exactly wdc, as on the CPU, where the depth is the prognostic variable (the comparisons with A 244 in
    //  velcalc and wetdry are decided by it).  Single precision: also the mass-flux dissipation from eta
    P.mode=(bits==32) ? 3 : 2;
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_MODE"))
    P.mode=atoi(e);
    //  the WENO states of a face with a dry cell computed although not used, as before (sfl_face; for timing)
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_DRYSKIP"))
    if(atoi(e)==0)
    P.mode|=4;
    P.a243=p->A243;
    P.fric=(p->A218==1) ? 1 : 0;
    P.vg=b->veg!=nullptr ? (int)(2L*N) : 0;
    P.rb=rb;
    P.cor=(b->met!=nullptr && b->met->coriolis) ? 1 : 0;
    P.mw=((b->met!=nullptr && b->met->wind) ? (1 | (b->met->pressure ? 2 : 0)) : 0) | (P.wvf!=0 ? 4 : 0) | ((p->X10==3 && p->A218==1) ? 8 : 0);
    P.oxm=p->open_xm; P.oxp=p->open_xp; P.oym=p->open_ym; P.oyp=p->open_yp;
    //  in- and outflow (B 60) and the patches (B 440-442): open edges of other kinds, a side with several of them is 9
    {
        int k[5];
        sfl_edge_kinds(p,io,nx,ny,ekind,efsf,k);
        P.oxm=k[1]; P.oxp=k[2]; P.oym=k[3]; P.oyp=k[4];
        epatch=sfl_patches(p);
        P.io=(p->B60>=1) ? 1 : 0;
        P.curv=(p->geo_curv==1) ? 1 : 0;
        P.a232=p->A232;
    }
    P.pass=0;
    //  the inflow sides with the relaxation wave generation (B 98 2): velocities of zero gradient in their ghost cells
    //  (sflow_momentum_func::vel_bc)
    P.gsw=sfl_neumann_sides(p)<<4;
    anyopen=(P.oxm+P.oxp+P.oym+P.oyp)>0;
    P.g=fabs(p->W22);
    P.dt=0.0;
    P.a=0.0;
    P.a244=p->A244;
    P.a531=p->A531;
    P.psi=1.0e-6;       // weno_nug_func
    P.hof=p->A244*(1.0 + 1.0e-6);
    P.wdc=p->A244;      // sflow_eta: wd_criterion, eps
    P.eps=1.0e-6;

    //  curvilinear grid: the face vectors, face lengths and areas of the cells (sflow_curv), 7 numbers per cell
    if(P.curv!=0)
    for(long q=0;q<N;++q)
    {
        set(SFA_MET,7*q,p->SX1[q+qo]);
        set(SFA_MET,7*q+1,p->SY1[q+qo]);
        set(SFA_MET,7*q+2,p->LEN1[q+qo]);
        set(SFA_MET,7*q+3,p->SX2[q+qo]);
        set(SFA_MET,7*q+4,p->SY2[q+qo]);
        set(SFA_MET,7*q+5,p->LEN2[q+qo]);
        set(SFA_MET,7*q+6,p->AREA2D[q+qo]);
    }

    //  WENO coefficients of the faces (weno_nug_func, set 0: cell values; the order of sflow_weno5: left state, right state, each 9
    //  smoothness coefficients, 3 linear weights, 6 of the candidates), one array per coefficient; the walls and
    //  the halo take the nearest face, their values are not used
    {
        sfl_weno_tables T(p);
        const int mg=increment::marge;     // the offset of the grid tables (IP, JP)

        for(int n=0;n<ni;++n)
        {
            const int ip=std::min(std::max(n-3,0),nx-1) + io + mg;
            for(int s=0;s<2;++s)
            {
                for(int r=0;r<3;++r) for(int c=0;c<3;++c) set(SFA_CX,(long)(18*s+3*r+c)*ni+n,T.isfx[ip][0][3*s+r][c]);
                for(int r=0;r<3;++r) set(SFA_CX,(long)(18*s+9+r)*ni+n,T.cfx[ip][0][3*s+r]);
                for(int r=0;r<3;++r) for(int c=0;c<2;++c) set(SFA_CX,(long)(18*s+12+2*r+c)*ni+n,T.qfx[ip][0][3*s+r][c]);
            }
            set(SFA_RDX,n,1.0/p->DXN[ip]);
        }

        for(int n=0;n<nj;++n)
        {
            const int jp=std::min(std::max(n-3,0),ny-1) + mg;
            for(int s=0;s<2;++s)
            {
                for(int r=0;r<3;++r) for(int c=0;c<3;++c) set(SFA_CY,(long)(18*s+3*r+c)*nj+n,T.isfy[jp][0][3*s+r][c]);
                for(int r=0;r<3;++r) set(SFA_CY,(long)(18*s+9+r)*nj+n,T.cfy[jp][0][3*s+r]);
                for(int r=0;r<3;++r) for(int c=0;c<2;++c) set(SFA_CY,(long)(18*s+12+2*r+c)*nj+n,T.qfy[jp][0][3*s+r][c]);
            }
            set(SFA_RDY,n,1.0/p->DYN[jp]);
        }
    }

    //  no limit and wet until the kernels say otherwise, the halo for good
    for(long q=0;q<N;++q) set(SFA_KL,q,1.0);
    std::memset(base+off[SFA_WET0],1,(size_t)N);
    std::memset(base+off[SFA_WET1],1,(size_t)N);
    std::memset(base+off[SFA_TMP],1,(size_t)N);
    std::memset(base+off[SFA_EWT],0,(size_t)N);

    //  the kinds of the cells of a side with several of them, before the host sets its edges
    for(int side=1;side<=4;++side)
    if((side==1 ? P.oxm : side==2 ? P.oxp : side==3 ? P.oym : P.oyp)==9)
    for(int n=0;n<edge_cells(side);++n)
    edge_set(side,n,0,0.0,0.0,0.0);

    //  the cells of the fluid (solids and the halo 0); a solid is dry for good (sflow_eta::wetdry)
    {
        unsigned char *fl=(unsigned char*)(base+off[SFA_FL]);
        for(long q=0;q<N;++q)
        {
            const int i=int(q/nj)-3, j=int(q%nj)-3;
            fl[q]=(i>=0 && i<nx && j>=0 && j<ny && p->flagslice4[q+qo]>0) ? 1 : 0;

            if(i>=0 && i<nx && j>=0 && j<ny && fl[q]==0)
            for(int a=SFA_WET0;a<=SFA_TMP;++a)
            ((unsigned char*)(base+off[a]))[q]=0;
        }
    }

    P.ngl=ngl;
    P.ndg=si ? 0 : ndg;
    P.gno=ngl+ndg;
    for(long k=0;k<(long)gl.size();++k) set(SIA_GL,k,gl[k]);
    for(long k=0;k<(long)ol.size();++k) set(SIA_OL,k,ol[k]);

    //  the faces of the outflow side (sfl_qout)
    for(int k=0;k<nqo;++k)
    {
        const int i=p->gcslout[k][0], j=p->gcslout[k][1];
        const gcsl_side sd(p->gcslout[k][3]);
        const int fi=sd.fi(i), fj=sd.fj(j);
        const double len=p->geo_curv==1 ? (sd.xdir() ? p->LEN1 : p->LEN2)[(fi-p->imin)*p->jmax + fj-p->jmin]
                                        : (sd.xdir() ? p->DYN[j+increment::marge] : p->DXN[i+increment::marge]);
        //  (a cell with two outflow sides: its level counts once)
        bool twice=false;
        for(int l=0;l<k;++l)
        twice=twice || (p->gcslout[l][0]==i && p->gcslout[l][1]==j);

        const double v[7]={(double)((long)(i+3)*nj + j+3),(double)((long)(fi+3)*nj + fj+3),sd.xdir() ? 0.0 : 1.0,-sd.inward()*len,
                           twice ? 0.0 : p->cellarea(i,j),0.0,0.0};
        for(int m=0;m<7;++m)
        set(SFA_QOS,7*k+m,v[m]);
        set(SFA_QOA,k,0.0);
    }
    if(si)
    for(long k=0;k<(long)gt.size();++k) set(SIA_GT,k,gt[k]);
    else
    for(long k=0;k<(long)gx.size();++k) set(SIA_GX,k,gx[k]);
    for(long k=0;k<(long)gn.size();++k) set(SIA_GN,k,gn[k]);

    if(si)
    si_ini(p,b);

    if(xnh)
    ex_ini(p,b);

    if(brk>0)
    brk_ini(p,b);

    //  A 212 2 with the explicit step: the distances of the cell centres, W 2
    if(xdf)
    {
        const int mg=increment::marge;
        for(int n=0;n<ni;++n) set(SIA_DPX,n,p->DXP[std::min(std::max(n-3,-3),nx+2)+io+mg]);
        for(int n=0;n<nj;++n) set(SIA_DPY,n,p->DYP[std::min(std::max(n-3,-3),ny+2)+mg]);
        P.nu=p->W2;
        for(long q=0;q<N;++q)
        {
            set(SIA_DF0,q,0.0);
            set(SIA_DF1,q,0.0);
            set(XNA_FDX,q,0.0);
            set(XNA_FDY,q,0.0);
        }
    }

    if(tdf)
    tu_ini(p,b);

    hydro_ini(p,b);
}

sflow_device::~sflow_device()
{
    delete be;
}

std::string sflow_device::name() const
{
    return be!=nullptr ? be->name() : std::string("none");
}

double sflow_device::busy_time() const
{
    return be!=nullptr ? be->busy() : 0.0;
}

double sflow_device::get(int a,long q) const
{
    return bits==32 ? (double)((const float*)(base+off[a]))[q] : ((const double*)(base+off[a]))[q];
}

void sflow_device::set(int a,long q,double v)
{
    if(bits==32) ((float*)(base+off[a]))[q]=(float)v;
    else ((double*)(base+off[a]))[q]=v;
}

//  ------------------------------------------------------ host -> device
//  ------------------------------------------------------------ checkpoints
//  the state as doubles: a header (version, precision, cells, bytes of the arrays and of the parameters, wc, le, the
//  first semi-implicit step), the parameters of the step (sfl_host_par), the arrays, the bytes packed eight to a
//  double
namespace
{
    void sfl_pack(std::vector<double> &v,const void *src,size_t n)
    {
        const size_t m=(n+7)/8, o=v.size();
        v.resize(o+m,0.0);
        std::memcpy(&v[o],src,n);
    }
}

void sflow_device::save(std::vector<double> &v)
{
    const double t0=now();
    be->sync(fail);
    twait+=now()-t0;
    ++nsync;

    v.clear();
    const double h[10]={1.0,double(bits),double(nx),double(ny),double(bytes),double(sizeof(sfl_host_par)),double(wc),double(le),
                        sfirst ? 1.0 : 0.0,double(off.size())};
    v.insert(v.end(),h,h+10);
    sfl_pack(v,&P,sizeof(sfl_host_par));

    for(const auto &r : kept())
    sfl_pack(v,base+r.first,r.second-r.first);
}

//  the arrays a checkpoint holds: without the phases of an irregular wave, which the restart forms again (set_gen), and the tables
//  of the subgrid bathymetry, which it has from the raster (sub_ini)
std::vector<std::pair<size_t,size_t>> sflow_device::kept() const
{
    std::vector<std::pair<size_t,size_t>> r;
    size_t o=0;

    if(gwn>0)
    {
        r.push_back({o,size_t(off[SIA_GWP])});
        o=size_t(off[SIA_GWK]);
    }
    if(sgh!=nullptr)
    {
        r.push_back({o,size_t(off[SIA_SGCI])});
        o=size_t(off[SIA_SGW]);
    }
    r.push_back({o,size_t(bytes)});
    return r;
}

bool sflow_device::restore(const std::vector<double> &v,std::string &msg)
{
    const std::vector<std::pair<size_t,size_t>> kr=kept();
    const size_t hp=(sizeof(sfl_host_par)+7)/8;
    size_t hb=0;
    for(const auto &r : kr)
    hb+=(r.second-r.first+7)/8;

    if(v.size()<10 || v[0]!=1.0)
    {
        msg="the state of the device in the checkpoint is of another version";
        return false;
    }
    if(int(v[1])!=bits || int(v[2])!=nx || int(v[3])!=ny || long(v[4])!=bytes || size_t(v[5])!=sizeof(sfl_host_par)
       || size_t(v[9])!=off.size() || v.size()!=10+hp+hb)
    {
        msg="the state of the device in the checkpoint is of another precision (N 60), grid or set of arrays";
        return false;
    }

    const double t0=now();
    be->sync(fail);
    twait+=now()-t0;
    ++nsync;

    wc=int(v[6]);
    le=int(v[7]);
    sfirst=(v[8]!=0.0);
    std::memcpy(&P,&v[10],sizeof(sfl_host_par));
    size_t o=10+hp;
    for(const auto &r : kr)
    if(r.second>r.first)
    {
        std::memcpy(base+r.first,&v[o],r.second-r.first);
        o+=(r.second-r.first+7)/8;
    }
    qostep=nqo>0;
    return true;
}

void sflow_device::push(lexer *p,fdm2D *b)
{
    std::string e;
    be->sync(e);

    const bool two=(P.mode&2)!=0;
    const double g=fabs(p->W22);
    unsigned char *wet=(unsigned char*)(base+off[SFA_WET0]);

    //  the slices and the device arrays share the layout (unsupported() checks it): the halo comes along
    for(long q=0;q<N;++q)
    {
        const long h=q+qo;
        const double d=b->depth.V[h];
        set(SFA_DEP,q,d);
        const double dd=get(SFA_DEP,q);
        double eta=b->eta.V[h];

        //  a dry cell holds the film above its bed: exact with the depth as the device holds it
        if(p->wet[h]==0)
        eta=P.wdc - dd;

        set(SFA_ETA0,q,eta);
        set(SFA_EL0,q,two ? eta - get(SFA_ETA0,q) : 0.0);

        set(SFA_UH0,q,b->UH.V[h]);
        set(SFA_VH0,q,b->VH.V[h]);
        set(SFA_U,q,b->U.V[h]);
        set(SFA_V,q,b->V.V[h]);

        //  g n^2, n = ks^(1/6)/20 (sflow_rough_manning)
        const double mn=pow(std::max(b->ks.V[h],0.0),1.0/6.0)/20.0;
        set(SFA_KS2,2*q,g*mn*mn);
        set(SFA_KS2,2*q+1,b->wave!=nullptr ? 1.16*1.16*b->wave->orbital().V[h]*b->wave->orbital().V[h] : 0.0);

        //  vegetation (A 239 1; sflow_vegetation)
        if(b->veg!=nullptr)
        {
            set(SFA_KS2,P.vg+3*q,b->veg->K.V[h]);
            set(SFA_KS2,P.vg+3*q+1,b->veg->hv.V[h]);
            set(SFA_KS2,P.vg+3*q+2,b->veg->pl.V[h]);
        }

        set(SFA_FC,5*q,P.cor!=0 ? b->met->Fc.V[h] : 0.0);
        for(int k=1;k<5;++k)
        set(SFA_FC,5*q+k,0.0);
    }

    mild_beds(p,b);

    //  W 200 on the device: the stencils of the cells in the records of the file
    met_ini(p);

    //  open edges: the ghost cells as the host holds them, the level of the cell at the edge
    for(int side=1;side<=4;++side)
    for(int n=0;n<edge_cells(side);++n)
    {
        const long qg=edge_q(side,n) + (side==1 ? -nj : side==2 ? nj : side==3 ? -1 : 1);
        edge_set(side,n,false,0.0,b->U.V[qg+qo],b->V.V[qg+qo]);
    }

    for(int i=0;i<nx;++i)
    for(int j=0;j<ny;++j)
    {
        const long q=(long)(i+3)*nj + j+3;
        wet[q]=(unsigned char)(p->wet[q+qo]==1 ? 1 : 0);
    }

    wc=0;

    if(brk>0)
    brk_push(p,b);

    if(si)
    {
        si_push(p,b);
        return;
    }

    edges(0,0);
    solid_ghosts_e(0);

    //  a free outfall: the level of its ghost cells as the host holds it, in the states of all stages (sfl_edge_x, _y: hold)
    if(P.bri!=0)
    {
        wait();
        for(int k=0;k<nqo;++k)
        for(int m=1;m<=3;++m)
        {
            const gcsl_side sd(p->gcslout[k][3]);
            const long q=(long)(sd.gi(p->gcslout[k][0],m)+3)*nj + sd.gj(p->gcslout[k][1],m)+3;

            for(int l=0;l<3;++l)
            {
                set(SFA_ETA0+l,q,b->eta.V[q+qo]);
                set(SFA_EL0+l,q,two ? b->eta.V[q+qo] - get(SFA_ETA0+l,q) : 0.0);
            }
        }
    }

    //  the ship pressure of X 402 1: the pressure head of the hull as the CPU holds it (sixdof_sflow::pressure_head, its
    //  ghost cells with it)
    if(P.xps!=0)
    for(long q=0;q<N;++q)
    set(SIA_SPS,q,-b->pbh.V[q+qo]);

    if(xnh)
    {
        ex_push(p,b);
        ex_wghost(0);
        ex_neu(NHA_P);
    }
}

//  ------------------------------------------------------------ the step
void sflow_device::launch(int k,const int *a,int na)
{
    sfl_launch L;
    L.k=k;
    L.na=na;
    L.gx=L.gy=0;
    for(int n=0;n<na;++n) L.a[n]=a[n];
    counted_launch(L);
}

//  a launch, counted with the time the host takes to queue it; with the profile each waited for and timed
void sflow_device::counted_launch(const sfl_launch &L)
{
    const double t0=now();

    if(prof)
    {
        const double g0=be->busy();
        std::string e;
        be->launch(P,L,off.data());
        be->sync(e);
        const double g1=be->busy();
        ktime[L.k]+=(g1>0.0) ? g1-g0 : now()-t0;
        ++kcnt[L.k];
    }

    else
    be->launch(P,L,off.data());

    tlaunch+=now()-t0;
    ++nlaunch;
}

std::string sflow_device::profile(int steps) const
{
    if(!prof)
    return "";

    std::vector<int> o;
    double tot=0.0;
    for(int k=0;k<SIK_N;++k)
    if(kcnt[k]>0)
    {
        o.push_back(k);
        tot+=ktime[k];
    }

    std::sort(o.begin(),o.end(),[&](int a,int b){return ktime[a]>ktime[b];});

    char line[200];
    std::string s="SFLOW device profile (REEF3D_SFLOW_DEVICE_PROFILE): kernels by time, "+std::string(be->busy()>0.0 ? "on the device" : "on the host")+"\n";
    snprintf(line,sizeof(line),"  %-22s %10s %10s %10s %7s\n","kernel","launches","per step","ms/step","share");
    s+=line;

    for(int k : o)
    {
        snprintf(line,sizeof(line),"  %-22s %10ld %10.1f %10.3f %6.1f%%\n",sfl_kernel_names[k],kcnt[k],double(kcnt[k])/std::max(steps,1),
                 1.0e3*ktime[k]/std::max(steps,1),100.0*ktime[k]/std::max(tot,1.0e-30));
        s+=line;
    }

    snprintf(line,sizeof(line),"  %-22s %10ld %10.1f %10.3f\n","all",nlaunch,double(nlaunch)/std::max(steps,1),1.0e3*tot/std::max(steps,1));
    s+=line;
    return s;
}

//  ghost cells of level lv; pass (sfl_edge_x): 0 all, 1 the level of the open edges, 2 the rest
//  (src: the state before, whose ghost cells at a free outfall stay beside a dry cell)
void sflow_device::edges(int lv,int pass,int src)
{
    if(src<0)
    src=lv;
    P.pass=pass;
    const int ax[12]={SFA_ETA0+lv,SFA_EL0+lv,SFA_UH0+lv,SFA_VH0+lv,SFA_U,SFA_V,SFA_DEP,SFA_EDX,SFA_MET,SFA_WET0+wc,SFA_ETA0+src,SFA_EL0+src};
    launch(SFK_WALLX,ax,12);
    const int ay[12]={SFA_ETA0+lv,SFA_EL0+lv,SFA_UH0+lv,SFA_VH0+lv,SFA_U,SFA_V,SFA_DEP,SFA_EDY,SFA_MET,SFA_WET0+wc,SFA_ETA0+src,SFA_EL0+src};
    launch(SFK_WALLY,ay,12);
    P.pass=0;
}

//  ------------------------------------------------------------ open edges
bool sflow_device::edge_open(int side) const
{
    return (side==1 ? P.oxm : side==2 ? P.oxp : side==3 ? P.oym : P.oyp)!=0;
}

void sflow_device::set_edgewet(const std::vector<int> &c)
{
    unsigned char *w=(unsigned char*)(base+off[SFA_EWT]);

    for(long q : ewl)
    w[q]=0;

    ewl.clear();

    //  (the index of the lexer, that of the device without the cells left out at -i)
    for(int l : c)
    {
        const long q=l - (long)io*nj;

        if(q>=0 && q<N)
        {
            w[q]=1;
            ewl.push_back(q);
        }
    }

    P.ewt=ewl.empty() ? 0 : (si ? 2 : 1);
}

//  cell n along the edge
long sflow_device::edge_q(int side,int n) const
{
    const int i=side==1 ? 0 : side==2 ? nx-1 : n;
    const int j=side==3 ? 0 : side==4 ? ny-1 : n;
    return (long)(i+3)*nj + j+3;
}

void sflow_device::edge_get(int side,int n,double &eta,double &wl,double &u,double &v,int &wet) const
{
    const long q=edge_q(side,n);
    eta=get(SFA_ETA0,q) + get(SFA_EL0,q);
    wl=std::max((get(SFA_ETA0,q) + get(SFA_DEP,q)) + get(SFA_EL0,q),0.0);
    u=get(SFA_U,q);
    v=get(SFA_V,q);
    wet=((const unsigned char*)(base+off[SFA_WET0+wc]))[q];
}

void sflow_device::edge_set(int side,int n,int own,double eg,double ug,double vg)
{
    const int a=side<=2 ? SFA_EDX : SFA_EDY;
    const long m=edge_cells(side);
    const long o=5L*((side-1)%2)*m + n;
    const bool two=(P.mode&2)!=0;

    //  (a side with several kinds: the kind of the cell with it, sfl_kind)
    const int ks=side==1 ? P.oxm : side==2 ? P.oxp : side==3 ? P.oym : P.oyp;
    set(a,o,double(own + (ks==9 ? 4*edge_kind(side,n) : 0)));
    set(a,o+m,eg);
    set(a,o+2*m,two ? eg - get(a,o+m) : 0.0);
    set(a,o+3*m,ug);
    set(a,o+4*m,vg);
}

//  one stage: level in -> level out, a the weight of the state at the start of the step (level 0)
void sflow_device::stage(int in,int out,double a)
{
    P.a=a;
    const int W=SFA_WET0+wc, Wn=SFA_WET0+1-wc;
    const int E=SFA_ETA0, L=SFA_EL0, UH=SFA_UH0, VH=SFA_VH0;

    //  the friction of the hulls from the velocities of the stage state (the wind of the step is queued before the first stage;
    //  the non-hydrostatic pressure changes the velocities after the wait of the stage)
    if(hull_fric)
    {
        if((hstg==0 && P.mw!=8) || xnh)
        wait();

        hull_fric(hstg);
    }

    //  the non-hydrostatic pressure: Un, Vn, the flux of WH, the dispersion term (sflow_device_ex.cpp)
    if(xnh)
    ex_pre(in);

    {
        const int ax[19]={E+in,L+in,SFA_U,UH+in,VH+in,SFA_DEP,W,SFA_CX,SFA_FEX,SFA_FUX,SFA_FVX,SFA_FL,SFA_DWX,shp(),SFA_V,SFA_MET,shl(),SFA_EDX,SFA_MLD};
        launch(SFK_XFACE,ax,19);
        const int ay[19]={E+in,L+in,SFA_V,UH+in,VH+in,SFA_DEP,W,SFA_CY,SFA_FEY,SFA_FUY,SFA_FVY,SFA_FL,SFA_DWY,shp(),SFA_U,SFA_MET,shl(),SFA_EDY,SFA_MLD};
        launch(SFK_YFACE,ay,19);
    }

    //  A 212 1/2 (sflow_ediff, sflow_idiff): the stage momenta with the diffusion of the stage velocities, as increments of
    //  the momenta per time (fdx, fdy, after the dispersion term); with the non-hydrostatic pressure WH as well (diff_w)
    if(xdf)
    {
        diffusion(lxp,E+in,L+in,W,UH+in,VH+in);
        {const int a[6]={SIA_UHD,SIA_VHD,UH+in,VH+in,XNA_FDX,XNA_FDY}; launch(XK_DADD,a,6,ny,nx);}

        if(xnh)
        diffusion(lxp,E+in,L+in,W,ex_wh(in),ex_wh(in),3,3,XNA_W);
    }

    if(P.a243>0 || P.hyd!=0)
    {
        const int al[10]={E+in,L+in,SFA_DEP,SFA_FEX,SFA_FEY,SFA_RDX,SFA_RDY,SFA_KL,SFA_MET,SFA_HSR};
        launch(SFK_LIMIT,al,10);
    }

    {
        const int ae[15]={E,L,E+in,L+in,E+out,L+out,W,SFA_FEX,SFA_FEY,SFA_KL,SFA_RDX,SFA_RDY,SFA_MET,P.wvf!=0 ? SIA_WVF : SFA_FC,SFA_HSR};
        launch(SFK_ETA,ae,15);
    }

    //  B 60: the level of the wet cells of the outflow sides in every stage (ioflow_f::waterlevel2D in sflow_eta::update,
    //  before the relaxation); the discharge over the outflow side
    const int aq[7]={SFA_QOS,E+out,L+out,W,SFA_FEX,SFA_FEY,SFA_QOA};
    if(nqo>0)
    {
        P.pass=0;
        launch(SFK_QOUT,aq,7,nqo,1);
        qostep=true;
    }
    if(P.io!=0 && nout>0)
    {
        {const int ao[6]={SIA_OL,E+out,L+out,W,SIA_OLV,SFA_DEP}; launch(SFK_OUTLV,ao,6,nout,1);}
        if(nqo>0)
        {
            P.pass=1;
            launch(SFK_QOUT,aq,7,nqo,1);
            P.pass=0;
        }
    }

    //  the relaxation wave generation (B 98 2): the level of the cells of the generation zone (sflow_eta::update: eta_relax)
    if(gen && (P.gsw&1)!=0)
    {const int a[3]={SIA_GEN,E+out,L+out}; launch(SFK_GENE,a,3,P.ngen,1);}

    //  the numerical beach: the level of the wet cells of the zones (sflow_eta::update: eta_relax)
    if(beach)
    {const int a[4]={SIA_NB,E+out,L+out,W}; launch(SFK_RLXE,a,4,ny,nx);}

    //  the level of the ghost cells of the open edges, before wetdry (sflow_eta::update: waterlevel2D)
    if(anyopen)
    edges(out,1,in);

    {
        const int aa[7]={E+out,L+out,SFA_DEP,W,SFA_TMP,SFA_FL,SFA_EWT};
        launch(SFK_WETDRY_A,aa,7);
        const int ab[8]={E+out,L+out,SFA_DEP,W,SFA_TMP,Wn,SFA_FL,SFA_EWT};
        launch(SFK_WETDRY_B,ab,8);

        //  wave breaking: the rise of the level over the stage (sflow_eta::breaking)
        if(brk>0)
        brk_flag(E+out,L+out,E+in,L+in);

        waves_vortex(E+in,L+in,W);

        const int am[30]={E+in,L+in,E+out,L+out,UH,UH+in,UH+out,VH,VH+in,VH+out,SFA_U,SFA_V,SFA_DEP,W,Wn,
                          SFA_FUX,SFA_FVX,SFA_FUY,SFA_FVY,SFA_RDX,SFA_RDY,SFA_KS2,SFA_FC,SFA_FL,SFA_DWX,SFA_DWY,
                          (xnh || xdf) ? XNA_FDX : SFA_KL,(xnh || xdf) ? XNA_FDY : SFA_KL,shp(),SFA_MET};
        launch(SFK_MOM,am,30);
    }

    //  X 402 2/3: the cross flow below the hulls, then their position on the water for the next stage (on the host)
    if(hull_stage)
    {
        if(xmid && hstg==0)
        {
            be->flush();
            xmid();
            xmid=nullptr;
        }

        wait();
        hull_stage(hstg,out,a,hstg==rk-1);
    }

    //  the non-hydrostatic pressure: WH, the projection, the velocities, the beach, the ghost cells
    if(xnh)
    ex_post(in,out);
    else
    {
        //  the numerical beach (B 99 1/2, B 107): the momenta and velocities of the stage output (sflow_momentum_func::
        //  stage_finish: um_relax, vm_relax, then velcalc)
        if(beach)
        {const int a[9]={SIA_NB,UH+out,VH+out,SFA_U,SFA_V,E+out,L+out,SFA_DEP,Wn}; launch(SFK_RLXM,a,9,ny,nx);}

        //  the relaxation wave generation (B 98 2): the momenta and velocities of the wet cells of the generation zone
        if(gen && (P.gsw&6)!=0)
        {const int a[11]={SIA_GEN,UH+out,VH+out,UH+out,SFA_U,SFA_V,SFA_U,E+out,L+out,SFA_DEP,Wn}; launch(SFK_GENM,a,11,P.ngen,1);}

        solid_ghosts_e(out);
    }

    edges(out,2);
    wc=1-wc;
}

void sflow_device::step(lexer *p)
{
    step(p,nullptr);
}

//  ... mid: host work of the step (the ship of X 10 3) while the device runs it: at the first wait of the step (the
//  pressure solve of the first stage when it waits), else after the step is queued
void sflow_device::step(lexer *p,const std::function<void()> &mid)
{
    step_begin(p);

    //  (X 402 2/3, friction: the ships move once all stages have had their pressure and velocity, or in the first stage, and the
    //  stages take them where they were: hull_ahead)
    if(!hull_stage || hull_ahead)
    xmid=mid;

    for(int s=0;s<rk;++s)
    step_stage(s);

    step_finish();

    if(hull_stage && !hull_ahead)
    xmid=mid;

    if(xmid)
    {
        be->flush();
        xmid();
        xmid=nullptr;
    }
}

void sflow_device::step_begin(lexer *p)
{
    tu_begin();
    P.dt=p->dt;
    lxp=p;
    xmid=nullptr;
    xns=0;

    //  the pressure solves without waits: the state of the start, to run the step again if one of them ended above the
    //  tolerance
    xsaved=false;
    if(xnh && !xsync && !xredo && !xhist.empty() && !hull_stage && !bed_step && !hydro_step)
    {
        ex_save(false);
        xsaved=true;
    }

    //  the ghost cells of the open edges of this step (edge_set)
    if(anyopen)
    edges(0,0);
}

//  SSP-RK2 and SSP-RK3 (sflow_momentum_RK2, sflow_momentum_RK3)
void sflow_device::step_stage(int s)
{
    hstg=s;

    if(rk==2)
    {
        if(s==0) stage(0,1,0.0);
        if(s==1) stage(1,0,0.5);
    }
    else
    {
        if(s==0) stage(0,1,0.0);
        if(s==1) stage(1,2,0.75);
        if(s==2) stage(2,0,1.0/3.0);
    }
}

void sflow_device::step_finish()
{
    //  wave breaking: the flags of the output, their persistence (A 248)
    if(brk>0)
    brk_step_end();

    //  REEF3D::HYDRO: evaporation, infiltration, abstraction
    hydro_sink(SFA_ETA0,SFA_EL0);
    hydro_here(false);

    //  turbulence (A 260)
    tu_step(SFA_ETA0,SFA_EL0,SFA_WET0+wc);

    bed_here();
    step_sweep();
}

//  sediment transport: the bed update (the host) between the last stage and the sweep; the semi-implicit step with the level
//  of the end of the step as the current one
void sflow_device::bed_here()
{
    if(!bed_step)
    return;

    if(si)
    le=1-le;

    bed_step();

    if(si)
    le=1-le;
}

void sflow_device::step_sweep()
{
    //  the wetting and drying sweep at the end of the step (sflow_eta::depth_update): a cell that got wet in the
    //  last stage and holds no more than the film is dry again, the front can take one more cell
    {
        const int W=SFA_WET0+wc, Wn=SFA_WET0+1-wc;
        //  B 60: the level of the outflow sides before the sweep, as sflow_eta::depth_update sets it (the sweep can dry
        //  a cell whose level lies at its bed); without B 60 after it as before (the outflow cells stay wet there)
        if(P.io!=0 && nout>0)
        {const int ao[6]={SIA_OL,SFA_ETA0,SFA_EL0,W,SIA_OLV,SFA_DEP}; launch(SFK_OUTLV,ao,6,nout,1);}
        const int aa[7]={SFA_ETA0,SFA_EL0,SFA_DEP,W,SFA_TMP,SFA_FL,SFA_EWT};
        launch(SFK_WETDRY_A,aa,7);
        const int ab[8]={SFA_ETA0,SFA_EL0,SFA_DEP,W,SFA_TMP,Wn,SFA_FL,SFA_EWT};
        launch(SFK_WETDRY_B,ab,8);
        //  (the velocities before it in the momenta of a stage, free until the next step)
        const int ad[7]={SFA_UH0,SFA_VH0,SFA_U,SFA_V,Wn,SFA_UH2,SFA_VH2};
        P.pass=1;
        launch(SFK_DRY,ad,7);
        P.pass=0;

        if(xnh)
        ex_end();

        //  the level of the outflow sides (F 50 2/3, sflow_eta::depth_update)
        if(P.io==0 && nout>0)
        {const int ao[6]={SIA_OL,SFA_ETA0,SFA_EL0,Wn,SIA_OLV,SFA_DEP}; launch(SFK_OUTLV,ao,6,nout,1);}

        edges(0,2);

        //  the vertical momentum of the ghost cells from the level the outflow sides took (sflow_momentum_func::inflow:
        //  ghostcells at the start of the next step, WH = W WL of the ghost cell)
        if(xnh && nout>0)
        ex_wghost(0);
        wc=1-wc;
        swept=true;
    }

    solid_ghosts_e(0);
}

bool sflow_device::outflow(double &q) const
{
    if(nqo==0 || !qostep)
    return false;

    q=0.0;
    for(int k=0;k<nqo;++k)
    q+=get(SFA_QOA,k);

    return true;
}

void sflow_device::flush()
{
    be->flush();
}

bool sflow_device::wait()
{
    const double t0=now();
    const bool good=be->sync(fail);
    twait+=now()-t0;
    ++nsync;
    return good;
}

//  multi-block grids: the state of the explicit step of cells of another device (the same precision, waited for)
void sflow_device::mb_copy(const sflow_device &src,const std::vector<long> &dq,const std::vector<long> &sq)
{
    static const int fa[14]={SFA_ETA0,SFA_ETA1,SFA_ETA2,SFA_EL0,SFA_EL1,SFA_EL2,SFA_UH0,SFA_UH1,SFA_UH2,
                             SFA_VH0,SFA_VH1,SFA_VH2,SFA_U,SFA_V};
    const size_t w=bits/8, n=dq.size();

    for(int k=0;k<14;++k)
    {
        char *d=base+off[fa[k]];
        const char *s=src.base+src.off[fa[k]];
        for(size_t m=0;m<n;++m)
        std::memcpy(d+w*dq[m],s+w*sq[m],w);
    }

    for(int k=0;k<2;++k)
    {
        unsigned char *d=(unsigned char*)(base+off[SFA_WET0+k]);
        const unsigned char *s=(const unsigned char*)(src.base+src.off[SFA_WET0+k]);
        for(size_t m=0;m<n;++m)
        d[dq[m]]=s[sq[m]];
    }
}

void sflow_device::mb_cells(const std::vector<long> &q,std::vector<double> &u,std::vector<double> &v,std::vector<int> &w) const
{
    //  the flags of the end of the last stage: the explicit step has not made its sweep yet, the semi-implicit one has
    const unsigned char *wn=(const unsigned char*)(base+off[SFA_WET0+(si ? 1-wc : wc)]);
    u.resize(q.size());
    v.resize(q.size());
    w.resize(q.size());
    for(size_t m=0;m<q.size();++m)
    {
        u[m]=get(SFA_U,q[m]);
        v[m]=get(SFA_V,q[m]);
        w[m]=wn[q[m]];
    }
}

void sflow_device::mb_cells_keep()
{
    {const int a[2]={SFA_U,SIA_RU}; launch(XK_COPY,a,2,nj,ni);}
    {const int a[2]={SFA_V,SIA_RV}; launch(XK_COPY,a,2,nj,ni);}
    {const int a[2]={SFA_WET0+1-wc,SIA_RW}; launch(XK_COPYB,a,2,nj,ni);}
}

void sflow_device::mb_cells_kept(const std::vector<long> &q,std::vector<double> &u,std::vector<double> &v,std::vector<int> &w) const
{
    const unsigned char *wn=(const unsigned char*)(base+off[SIA_RW]);
    u.resize(q.size());
    v.resize(q.size());
    w.resize(q.size());
    for(size_t m=0;m<q.size();++m)
    {
        u[m]=get(SIA_RU,q[m]);
        v[m]=get(SIA_RV,q[m]);
        w[m]=wn[q[m]];
    }
}

void sflow_device::mb_outside(const std::vector<long> &dq,const std::vector<double> &eta)
{
    for(size_t m=0;m<dq.size();++m)
    {
        const long q=dq[m];
        for(int k=0;k<3;++k)
        {
            set(SFA_ETA0+k,q,eta[m]);
            set(SFA_EL0+k,q,0.0);
            set(SFA_UH0+k,q,0.0);
            set(SFA_VH0+k,q,0.0);
        }
        set(SFA_U,q,0.0);
        set(SFA_V,q,0.0);
        ((unsigned char*)(base+off[SFA_WET0]))[q]=0;
        ((unsigned char*)(base+off[SFA_WET1]))[q]=0;
    }
}

//  the explicit step: the ghost cells of the solids inside the grid of the state lv (sfl_solid_ghost_e)
void sflow_device::solid_ghosts_e(int lv)
{
    if(ngl==0)
    return;

    if(gpar)
    {const int a[9]={SIA_GX,SFA_ETA0+lv,SFA_EL0+lv,SFA_U,SFA_V,SFA_UH0+lv,SFA_VH0+lv,SFA_DEP,SIA_GN}; launch(SFK_SGHOST_EP,a,9,ngx,1);}
    else
    {const int a[9]={SIA_GL,SFA_ETA0+lv,SFA_EL0+lv,SFA_U,SFA_V,SFA_UH0+lv,SFA_VH0+lv,SFA_DEP,SIA_GN}; launch(SFK_SGHOST_E,a,9,1,1);}
}

//  ------------------------------------------------------- the time step
bool sflow_device::timestep(lexer *p,ghostcell *pgc)
{
    {
        const int a[11]={SFA_ETA0,SFA_EL0,SFA_DEP,SFA_U,SFA_V,SFA_WET0+wc,SFA_RDX,SFA_RDY,SFA_RED,SFA_MET,shl()};
        launch(SFK_REDUCE,a,11);
    }

    //  the dispersion term of A 220 3 (sflow_etimestep)
    if(xnh && P.bdisp>0.0)
    {const int a[9]={SFA_ETA0,SFA_EL0,SFA_DEP,SFA_WET0+wc,SFA_RDX,SFA_RDY,XNA_RD,SFA_MET,shl()}; launch(XK_DTD,a,9,nb,nx);}

    //  the viscosity of A 212 1, the solves of A 260 1/2 in the next step
    if(tdf)
    tu_reduce(SFA_WET0+wc);

    const double t0=now();
    const bool good=be->sync(fail);
    twait+=now()-t0;
    ++nsync;

    double sg=0.0, um=0.0, vm=0.0, bad=0.0;
    const long nr=(long)nx*nb;
    for(long r=0;r<nr;++r)
    {
        sg=std::max(sg,get(SFA_RED,4*r));
        um=std::max(um,get(SFA_RED,4*r+1));
        vm=std::max(vm,get(SFA_RED,4*r+2));
        bad+=get(SFA_RED,4*r+3);
    }

    p->dt_old=p->dt;
    p->umax=um;
    p->vmax=vm;
    p->viscmax=0.0;

    //  the pressure solves of the step without waits (sflow_device_ex.cpp: ex_cg): one above the tolerance, the step
    //  again from its start with waits
    if(xnh && !xsync && xns>0)
    {
        const int c=ex_check();

        if(c==2)
        {
            p->umax=p->vmax=NAN;
            return false;
        }

        if(c==1)
        {
            ex_save(true);
            xredo=true;
            step(p,nullptr);
            xredo=false;
            ++xredos;
            return timestep(p,pgc);
        }
    }

    tsg=sg;

    if(!good || bad>0.0 || !(sg==sg))
    {
        p->umax=p->vmax=NAN;
        return false;
    }

    //  sflow_etimestep: dt = N 47 * 2 / max( (|u|+c)/dx + (|v|+c)/dy )
    double cmin=sg>0.0 ? 1.0/sg : 1.0e20;

    //  the dispersion term of A 220 3: dt <= 1.2/((1/dx^2+1/dy^2) sqrt(g B h^3)), cmin is scaled by 2 N 47 below
    if(xnh && P.bdisp>0.0)
    cmin=std::min(cmin,ex_dtd()/(2.0*p->N47));

    //  A 212 1: dt <= 0.2/(nu (1/dx^2 + 1/dy^2))
    if(dexp)
    cmin=std::min(cmin,tu_dtv(p)/(2.0*p->N47));

    if(cmin>1.0e19)
    cmin=p->DXM/sqrt(P.g*std::max(p->wd,P.wdc));

    p->dt=p->N47*2.0*cmin;
    p->dt=pgc->timesync(p->dt);

    return true;
}

//  ------------------------------------------------------ device -> host
void sflow_device::pull(lexer *p,fdm2D *b,bool pre)
{
    const double t0=now();
    be->sync(fail);
    twait+=now()-t0;
    ++nsync;

    if(bits==32)
    pull_range<float>(p,b,0,nx-1,0,ny-1,pre);
    else
    pull_range<double>(p,b,0,nx-1,0,ny-1,pre);

    if(sgh!=nullptr)
    sub_pull(b);

    //  (B 60: the level is set in every stage and before the sweep at the end of the step, the fields as they are)
    if(!si && nout>0 && P.io==0)
    {
        if(bits==32)
        pull_out<float>(b,0,nx-1,0,ny-1);
        else
        pull_out<double>(b,0,nx-1,0,ny-1);
    }
}

//  The fields of the cells i0..i1, j0..j1 only (clipped to the grid), as pull gives them after a step: for outputs
//  that read a few cells every step (wave gauges).  The device memory is the one of the host (shared), so this costs
//  the cells it reads; the device has been waited for by the time step of the step.
//  sediment transport (S 10, sflow_f_device_sed.cpp)
void sflow_device::bed_pull(lexer *p,fdm2D *b)
{
    wait();

    if(bits==32)
    pull_range<float>(p,b,0,nx-1,0,ny-1,si);
    else
    pull_range<double>(p,b,0,nx-1,0,ny-1,si);
}

//  the bed between two cells not steeper than 1:1 (sflow_reconstruct_weno::prepare), from the host in double precision
void sflow_device::mild_beds(lexer *p,fdm2D *b)
{
    unsigned char *m=(unsigned char*)(base+off[SFA_MLD]);
    const double *const d=b->depth.V;

    host_range(N,[&](long q0,long q1)
    {
    for(long q=q0;q<q1;++q)
    {
        const long h=q+qo;
        int k=0;

        if(q+nj<N && fabs(d[h+nj]-d[h])<=hypot(p->XC2D[h+nj]-p->XC2D[h],p->YC2D[h+nj]-p->YC2D[h]))
        k|=1;

        if(q+1<N && fabs(d[h+1]-d[h])<=hypot(p->XC2D[h+1]-p->XC2D[h],p->YC2D[h+1]-p->YC2D[h]))
        k|=2;

        m[q]=(unsigned char)k;
    }
    });
}

void sflow_device::bed_set(lexer *p,fdm2D *b)
{
    mild_beds(p,b);

    const bool two=(P.mode&2)!=0;
    const int E=SFA_ETA0+(si ? le : 0), L=SFA_EL0+(si ? le : 0);

    host_range(N,[&](long q0,long q1)
    {
    for(long q=q0;q<q1;++q)
    {
        const double d0=get(SFA_DEP,q);
        set(SFA_DEP,q,b->depth.V[q+qo]);
        const double d=get(SFA_DEP,q);

        if(d==d0)
        continue;

        //  the level follows the bed (sflow_eta::depth_update), the round-off in its second part
        const double eta=((get(E,q) + d0) + get(L,q)) - d;
        set(E,q,eta);
        set(L,q,two ? eta - get(E,q) : 0.0);
    }
    });
}

void sflow_device::bed_sweep()
{
    if(!si)
    {
        step_sweep();
        return;
    }

    //  the flags before the first sweep stay in the other array (pull, si_begin)
    unsigned char *w=(unsigned char*)(base+off[SFA_WET0+wc]), *wp=(unsigned char*)(base+off[SFA_WET0+1-wc]);
    const std::vector<unsigned char> keep(wp,wp+N);
    const int E=SFA_ETA0+le, L=SFA_EL0+le;

    //  a cell the sweep of the step dried has no momentum any more, also where this sweep makes it wet again
    //  (sflow_eta::wetdry; without it the next step finds it dry: sis_cell_a)
    wait();
    host_range(N,[&](long q0,long q1)
    {
    for(long q=q0;q<q1;++q)
    if(w[q]==0)
    {
        set(SFA_UH0,q,0.0);
        set(SFA_VH0,q,0.0);
        set(SFA_U,q,0.0);
        set(SFA_V,q,0.0);
        if(nh)
        set(NHA_WH,q,0.0);
    }
    });

    if(nout>0)
    {const int a[6]={SIA_OL,E,L,SFA_WET0+wc,SIA_OLV,SFA_DEP}; launch(SFK_OUTLV,a,6,nout,1);}
    P.nofilm=1;
    {const int a[7]={E,L,SFA_DEP,SFA_WET0+wc,SFA_TMP,SFA_FL,SFA_EWT}; launch(SFK_WETDRY_A,a,7);}
    {const int a[8]={E,L,SFA_DEP,SFA_WET0+wc,SFA_TMP,SFA_WET0+1-wc,SFA_FL,SFA_EWT}; launch(SFK_WETDRY_B,a,8);}
    P.nofilm=0;
    if(nout>0)
    {const int a[4]={SIA_OL,E,L,SIA_OLV}; launch(SFK_OUTRS,a,4,nout,1);}

    wait();
    std::copy(wp,wp+N,w);
    std::copy(keep.begin(),keep.end(),wp);
}

//  Explicit step: the face velocities of the outputs are those of the end of the last stage, before the sweep at the end of
//  the step (sflow_momentum_func::face_velocities, sflow_eta::depth_update).  The faces of the cells whose flag the sweep
//  changed, with the flags and the velocities before it (sfl_dry: us, vs).  Subgrid bathymetry with losses of REEF3D::HYDRO: of
//  the cells the soil has dried (sfl_hsink)
void sflow_device::faces_before(lexer *p,fdm2D *b,int i0,int i1,int j0,int j1)
{
    if(si ? (sgh==nullptr || !hloss) : !swept)
    return;

    const unsigned char *w=(const unsigned char*)(base+off[SFA_WET0+wc]), *wp=(const unsigned char*)(base+off[SFA_WET0+1-wc]);
    i0=std::max(i0,0); i1=std::min(i1,nx-1);
    j0=std::max(j0,0); j1=std::min(j1,ny-1);

    host_par_if(i1-i0+1,8L*(i1-i0+1)*(j1-j0+1),[&](int n0,int n1)
    {
    for(int i=i0+n0;i<i0+n1;++i)
    {
        long q=(long)(i+3)*nj + j0+3;

        for(int j=j0;j<=j1;++j,++q)
        {
            const long h=q+qo;

            if(i<nx-1 && p->flagslice1[h]>0 && (w[q]!=wp[q] || w[q+nj]!=wp[q+nj]))
            b->P.V[h]=(wp[q]==1 && wp[q+nj]==1) ? 0.5*(get(SFA_UH2,q) + get(SFA_UH2,q+nj)) : 0.0;

            if(j<ny-1 && p->flagslice2[h]>0 && (w[q]!=wp[q] || w[q+1]!=wp[q+1]))
            b->Q.V[h]=(wp[q]==1 && wp[q+1]==1) ? 0.5*(get(SFA_VH2,q) + get(SFA_VH2,q+1)) : 0.0;
        }
    }
    });
}

void sflow_device::pull_box(lexer *p,fdm2D *b,int i0,int i1,int j0,int j1,bool pre)
{
    const double t0=now();
    be->sync(fail);
    twait+=now()-t0;
    ++nsync;

    if(bits==32)
    pull_range<float>(p,b,std::max(i0,0),std::min(i1,nx-1),std::max(j0,0),std::min(j1,ny-1),pre && si);
    else
    pull_range<double>(p,b,std::max(i0,0),std::min(i1,nx-1),std::max(j0,0),std::min(j1,ny-1),pre && si);
}

//  The arrays of the device in its precision R, row by row (a call per value took 20 ms per million cells on the
//  main thread at every output of the fields)
//  the explicit step with the level of the outflow sides (F 50 2/3): the pulled fields show the level of the step before
//  it (the CPU takes the face discharges of an output from them, then sets the level: sflow_f::device_pull)
template<class R> void sflow_device::pull_out(fdm2D *b,int i0,int i1,int j0,int j1)
{
    const R *O=(const R*)(base+off[SIA_OLV]), *D=(const R*)(base+off[SFA_DEP]);
    const unsigned char *wet=(const unsigned char*)(base+off[SFA_WET0+wc]);

    for(int k=0;k<nout;++k)
    {
        const long q=olq[k];
        const int i=int(q/nj)-3, j=int(q%nj)-3;

        if(i<i0 || i>i1 || j<j0 || j>j1 || wet[q]==0)
        continue;

        const double wl=std::max((double(O[2*k]) + double(D[q])) + double(O[2*k+1]),0.0);
        b->eta.V[q+qo]=double(O[2*k]) + double(O[2*k+1]);
        b->WL.V[q+qo]=wl;
        b->hp.V[q+qo]=wl;
    }
}

//  ------------------------------------------------------------ wind and air pressure (W 200)
//  the wind stress and the air pressure gradient of met_forcing (after its update at the start of the step) into the
//  device: Tx, Ty, Gx, Gy of every cell of the grid (met_forcing::source_sflow: Ty, Gy only with j_dir 1)
void sflow_device::met_set(lexer *p,fdm2D *b)
{
    if((P.mw&3)==0 || b->met==nullptr)
    return;

    std::string e;
    be->sync(e);

    met_forcing *m=b->met;
    const bool jd=(p->j_dir==1);
    for(int i=-1;i<=nx;++i)
    for(int j=-1;j<=ny;++j)
    {
        const long q=(long)(i+3)*nj + j+3;
        const long h=q+qo;
        set(SFA_FC,5*q+1,m->Tx.V[h]);
        set(SFA_FC,5*q+2,jd ? m->Ty.V[h] : 0.0);
        set(SFA_FC,5*q+3,(P.mw & 2)!=0 ? m->Gx.V[h] : 0.0);
        set(SFA_FC,5*q+4,(P.mw & 2)!=0 && jd ? m->Gy.V[h] : 0.0);
    }
}

//  W 200 evaluated on the device (mev): the stencil of every cell in the records of the file (met_file::stencil, at the
//  centre of the cell as met_forcing::update), the geometry of the pressure gradient (lexer::geo_grad, else the central
//  differences); -1: no cell of the slice
void sflow_device::met_ini(lexer *p)
{
    if(!mev)
    return;

    met_file *mf=mfo->provider()->file();
    const long S=(long)p->imax*p->jmax;
    for(long q=0;q<N;++q)
    {
        const long h=q+qo;
        for(int k=0;k<6;++k)
        set(SIA_MST,6*q+k,k==0 ? -1.0 : 0.0);
        for(int k=0;k<5;++k)
        set(SIA_MGG,5*q+k,0.0);
        if(h<0 || h>=S)
        continue;

        const int ii=int(h/p->jmax)+p->imin, jj=int(h%p->jmax)+p->jmin;
        const double x=(p->geo_curv==1) ? p->XC2D[h] : p->XP[ii+p->marge];
        const double y=(p->geo_curv==1) ? p->YC2D[h] : p->YP[jj+p->marge];
        int a,ai,aj,aij;
        double wx,wy;
        mf->stencil(x,y,a,ai,aj,aij,wx,wy);
        set(SIA_MST,6*q,a);
        set(SIA_MST,6*q+1,ai);
        set(SIA_MST,6*q+2,aj);
        set(SIA_MST,6*q+3,aij);
        set(SIA_MST,6*q+4,wx);
        set(SIA_MST,6*q+5,wy);

        //  the gradient: the interior cells (their four neighbours in the slice)
        if(ii<=p->imin || ii>=p->imin+p->imax-1 || jj<=p->jmin || jj>=p->jmin+p->jmax-1)
        continue;
        if(p->geo_curv==1)
        {
            const long J=p->jmax;
            const double xe=p->XC2D[h+J]-p->XC2D[h-J], ye=p->YC2D[h+J]-p->YC2D[h-J];
            const double xn=p->XC2D[h+1]-p->XC2D[h-1], yn=p->YC2D[h+1]-p->YC2D[h-1];
            set(SIA_MGG,5*q,xe);
            set(SIA_MGG,5*q+1,ye);
            set(SIA_MGG,5*q+2,xn);
            set(SIA_MGG,5*q+3,yn);
            set(SIA_MGG,5*q+4,xe*yn - ye*xn);
        }
        else
        {
            set(SIA_MGG,5*q,p->DXP[ii+p->marge] + p->DXP[ii-1+p->marge]);
            set(SIA_MGG,5*q+3,p->DYP[jj+p->marge] + p->DYP[jj-1+p->marge]);
        }
    }
    mrec[0]=mrec[1]=-2;
}

//  ... every step: the records to the device when they change, the weights of the step (met_forcing::update: the ramp,
//  rho_a/rho_w, rho_w), then u10, v10, pa, the stress (sis_mcell) and the pressure gradient (sis_mgrad); the provider is
//  at the time of the step (met_provider::update by the caller)
void sflow_device::met_step(lexer *p)
{
    if(!mev)
    return;

    met_provider *pm=mfo->provider();
    met_file *mf=pm->file();

    if(mf->rec_number(0)!=mrec[0] || mf->rec_number(1)!=mrec[1])
    {
        std::string e;
        be->sync(e);
        for(int r=0;r<2;++r)
        {
            const int a=(r==0) ? SIA_MR0 : SIA_MR1;
            for(int v=0;v<3;++v)
            {
                const std::vector<float> &f=mf->rec_field(r,v);
                const bool has=(long)f.size()>=mnw;
                for(long k=0;k<mnw;++k)
                set(a,(long)v*mnw+k,has ? double(f[k]) : 0.0);
            }
            mrec[r]=mf->rec_number(r);
        }
    }

    const double r=pm->ramp(p,p->simtime);
    P.mtw=mf->time_weight(pm->tref + pm->now());
    P.mra=r*p->W3/p->W1;
    P.mrp=r/p->W1;

    {const int a[7]={SIA_MST,SIA_MR0,SIA_MR1,SFA_FC,SIA_MUV,P.wvf!=0 ? SIA_WVF : SFA_FC,P.wvf!=0 ? SIA_Z0C : SFA_FC};
     launch(SIK_MCELL,a,7,nj,ni);}
    if((P.mw & 2)!=0)
    {const int a[3]={SIA_MGG,SIA_MUV,SFA_FC}; launch(SIK_MGRAD,a,3,ny,nx);}
}

//  ------------------------------------------------------------ the maxima of the run
void sflow_device::max_step(double t,double dtw,bool start,double p114,double ydir)
{
    if(!mxon)
    return;
    set(SIA_SC,24,t);
    set(SIA_SC,25,dtw);
    set(SIA_SC,26,start ? 1.0 : 0.0);
    set(SIA_SC,27,p114);
    set(SIA_SC,28,ydir);
    const int a[20]={SFA_ETA0+le,SFA_EL0+le,dpa(),SFA_U,SFA_V,SFA_WET0+wc,SFA_FL,SIA_SC,
                     SIA_MXE,SIA_MXTE,SIA_MXH,SIA_MXU,SIA_MXTU,SIA_MXD,SIA_MXDL,SIA_MXF,SIA_MXC,SIA_MUV,SIA_MXW,SIA_MXPA};
    launch(SIK_MAX,a,20,ny,nx);
}

void sflow_device::max_pull(const std::function<void(long,const double*)> &f)
{
    if(!mxon)
    return;

    std::string e;
    be->sync(e);

    const unsigned char *fl=(const unsigned char*)(base+off[SFA_FL]);
    const double unset=-1.0e30;
    auto tm=[&](double v) { return v<=0.5*unset ? unset : v; };

    for(int i=0;i<nx;++i)
    for(int j=0;j<ny;++j)
    {
        const long q=(long)(i+3)*nj + j+3;
        if(fl[q]==0)
        continue;
        double v[10];
        v[8]=mev ? get(SIA_MXW,q) : std::numeric_limits<double>::quiet_NaN();
        v[9]=mev ? get(SIA_MXPA,q) : std::numeric_limits<double>::quiet_NaN();
        v[0]=tm(get(SIA_MXE,q));
        v[1]=tm(get(SIA_MXTE,q));
        v[2]=get(SIA_MXH,q);
        v[3]=get(SIA_MXU,q);
        v[4]=tm(get(SIA_MXTU,q));
        v[5]=get(SIA_MXD,q) + get(SIA_MXDL,q);
        v[6]=tm(get(SIA_MXF,q));
        v[7]=get(SIA_MXC,q);
        f(q+qo,v);
    }
}

//  the water of a step, summed with the weights a over the cells q (sflow_amr::mass). Semi-implicit step: without the film
//  that pull_range puts on the dry cells for the other modules
template<class R> static double sfl_mb_mass(const char *base,const std::vector<long> &off,int le,const std::vector<long> &qs,
                                            const std::vector<double> &as)
{
    const R *E=(const R*)(base+off[SFA_ETA0+le]), *L=(const R*)(base+off[SFA_EL0+le]), *D=(const R*)(base+off[SFA_DEP]);
    double m=0.0;

    for(size_t k=0;k<qs.size();++k)
    {
        const long q=qs[k];
        m+=std::max((double(E[q]) + double(D[q])) + double(L[q]),0.0)*as[k];
    }
    return m;
}

double sflow_device::mb_mass(const std::vector<long> &q,const std::vector<double> &a) const
{
    if(bits==32)
    return sfl_mb_mass<float>(base,off,le,q,a);
    return sfl_mb_mass<double>(base,off,le,q,a);
}

template<class R> void sflow_device::pull_range(lexer *p,fdm2D *b,int i0,int i1,int j0,int j1,bool pre)
{
    const unsigned char *wet=(const unsigned char*)(base+off[SFA_WET0+wc]);
    const unsigned char *wetp=(const unsigned char*)(base+off[SFA_WET0+1-wc]);
    const R *E=(const R*)(base+off[SFA_ETA0+le]), *L=(const R*)(base+off[SFA_EL0+le]), *D=(const R*)(base+off[SFA_DEP]);
    const R *dUH=(const R*)(base+off[SFA_UH0]), *dVH=(const R*)(base+off[SFA_VH0]);
    const R *dU=(const R*)(base+off[SFA_U]), *dV=(const R*)(base+off[SFA_V]);
    const R *SW=sgh!=nullptr ? (const R*)(base+off[SIA_SGW]) : nullptr;
    const R *dWH=(nh || xnh) ? (const R*)(base+off[NHA_WH]) : nullptr, *dP=(nh || xnh) ? (const R*)(base+off[NHA_P]) : nullptr;
    const double *depth=b->depth.V+qo;
    double *beta=b->eta.V+qo, *bWL=b->WL.V+qo, *bhp=b->hp.V+qo, *bUH=b->UH.V+qo, *bVH=b->VH.V+qo, *bWH=b->WH.V+qo;
    double *bU=b->U.V+qo, *bV=b->V.V+qo, *bW=b->W.V+qo;
    double *bpress=b->press.V+qo;
    int *pwet=p->wet+qo, *pwetn=p->wet_n+qo;
    const double lim=P.wdc + P.eps;
    const bool sifin=(si && !pre), sipre=(si && pre);

    host_par_if(i1-i0+1,16L*(i1-i0+1)*(j1-j0+1),[&](int n0,int n1)
    {
    for(int i=i0+n0;i<i0+n1;++i)
    {
        long q=(long)(i+3)*nj + j0+3;

        for(int j=j0;j<=j1;++j,++q)
        {
            const double d=depth[q];
            const int w=sipre ? wetp[q] : wet[q];

            //  the water depth as the device holds it (the kernels: sfl_wl), so that the film of a cell is A 244 to
            //  the last digit here too; in single precision it differs from eta + depth by the rounding of the depth
            //  (3e-8 of it).  The level of a dry cell is its bed plus the film
            double eta=double(E[q]) + double(L[q]);
            double wl=std::max((double(E[q]) + double(D[q])) + double(L[q]),0.0);

            //  subgrid bathymetry (A 237 1): the water of the cell, no film
            if(SW!=nullptr)
            wl=double(SW[q]);

            else
            //  the semi-implicit step keeps the water of a cell that dries; the fields of the CPU step show the film
            //  there (the wetting and drying sweep after the step: sflow_eta::wetdry)
            if(sifin)
            {
                const int wp=wetp[q];
                const bool dried=(P.a243==2) ? (wp==1 && wl<=lim) : (P.a243==1 ? wl<lim : wl<P.wdc);

                if(dried && (P.a243!=2 || wl<P.wdc))
                wl=P.wdc;
            }

            if(w==0 && SW==nullptr)
            eta=wl - d;

            beta[q]=eta;
            bWL[q]=wl;
            bhp[q]=wl;

            //  semi-implicit step: a cell the sweep after the step dried has no momentum
            const double mk=(sifin && w==0) ? 0.0 : 1.0;

            bUH[q]=mk*double(dUH[q]);
            bVH[q]=mk*double(dVH[q]);
            bWH[q]=(nh || xnh) ? mk*double(dWH[q]) : 0.0;
            bU[q]=mk*double(dU[q]);
            bV[q]=mk*double(dV[q]);
            bW[q]=((nh || xnh) && wl>p->A244) ? bWH[q]/wl : 0.0;

            //  non-hydrostatic pressure (A 220 2/3): p = W 1 P, zero in the hydrostatic cells
            if(nh || xnh)
            bpress[q]=p->W1*double(dP[q]);

            if(!pre)
            pwetn[q]=pwet[q];

            pwet[q]=w;
        }
    }
    });
}
