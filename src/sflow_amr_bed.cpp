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

#include"sflow_amr.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"geo_mesh.h"
#include<algorithm>
#include<cmath>
#include<fstream>
#include<iostream>
#include<limits>
#include<string>

/*--------------------------------------------------------------------
Fine bed of the refined levels (G 60 1).

Without it a patch cell takes the bed of level 0, prolonged limited-linearly level by level: a
harbour, a pier or a street the level-0 cells do not resolve does not exist on the patches either.
With G 60 1 the file amr-bed.dat gives one or more tiles of bed samples on regular grids in the model
coordinates. A cell of level l >= 1 whose parent has all its children inside a tile (spacing not larger
than the children) takes

    bed = bed of the parent + (sample mean of the cell - mean of the sample means of the 2 x 2 children)

from the finest such tile: the detail below the parent comes from the tile, and the children average to
the parent as with the prolonged bed (the composite system stays well balanced: a lake at rest stays at
rest). Cells whose siblings are not all inside a tile keep the prolonged bed.

amr-bed.dat (text; '#' lines are comments):

    tile nx ny x0 y0 dx
    z(0,0) z(1,0) ... z(nx-1,0) z(0,1) ...        nx*ny values, x fastest, the same z as geo.dat

  sample (i,j) at x0 + (i+0.5) dx, y0 + (j+0.5) dy (dy = dx); nan: no data (the cell falls back to
  the next tile or to the prolongation). Several tiles in one file, in any order.

The mean over a parent comes from the coarser level, down to level 0, whose cells inside a tile take the
mean of their samples (fbed_level0, before the water is set, after the bed sweeps of A 209): the finest
level then carries the samples themselves.

DIVEMesh G 70 r writes amr-bed.dat from geo.dat (r samples per grid cell and direction, r = 2^G 1; a regular
lattice bilinear, scattered points with the interpolation of G 15) and gives the grid cells the mean of their
samples (geo.dat interpolated to the cell centres before: Monai valley, 0.056 m cells, 2-3 mm off the mean of the
0.014 m data). With fbed_level0 the finest level carries the samples themselves: the 0.014 m data on the
0.014 m level of a 0.056 m grid, the same bed as a uniform 0.014 m grid with G 60 1 (without refinement,
G 1 0, the grid takes the means of its samples: with one sample per cell, DIVEMesh G 70 1, the samples).

G 60 2: the samples from the geometry of the grid file instead of amr-bed.dat, at the cell centres of the finest
level over the whole domain: the highest crossing of a vertical ray with the solids and the topography (S and T keys
of DIVEMesh: STL, boxes, cylinders, cones ...), as REEF3D finds the bed of the level-0 cells from them
(lexer_grid_solids, geo_raycast::cart_dist, the same ray and crossing test), above the geodat bed: from amr-bed.dat
where the file has a tile there (DIVEMesh G 70 r), otherwise bilinear between the level-0 cell centres.  A cone
(S 43) on the flat bed of LeVeque's lake had its level-0 bed on the patches, prolonged; with G 60 2 the 0.0017 m
level carries the cone as a uniform 0.0017 m grid does.  Uniform grids in x and y (B 1, B 2).

Cartesian grids only (not G 50, not multi-block); not with the sediment transport (S 10 1), whose bed
evolves.
--------------------------------------------------------------------*/

namespace
{
    // vertical ray through (x,y) against ABC (geo_raycast_cart.cpp: cross, tolerance 1e-20 in z): the height of the
    // crossing
    inline bool vcross(double x, double y, double zs, double ze,
                       double Ax, double Ay, double Az, double Bx, double By, double Bz,
                       double Cx, double Cy, double Cz, double &z)
    {
        const double tol = 1.0e-20;
        const double PQz = ze-zs;
        const double Mx = -PQz*y;
        const double My = PQz*x;

        double u = PQz*(Cx*By - Cy*Bx) + Mx*(Cx-Bx) + My*(Cy-By);
        double v = PQz*(Ax*Cy - Ay*Cx) + Mx*(Ax-Cx) + My*(Ay-Cy);
        double w = PQz*(Bx*Ay - By*Ax) + Mx*(Bx-Ax) + My*(By-Ay);

        if(fabs(u)<=tol && fabs(v)<=tol && fabs(w)<=tol)
        return false;

        if(!((u>tol && v>tol && w>tol) || (u<-tol && v<-tol && w<-tol)))
        return false;

        const double d = 1.0/(u+v+w);
        z = (u*Az + v*Bz + w*Cz)*d;
        return true;
    }

    // bilinear between the sample centres of a tile; false outside its centres or next to a missing sample
    bool tile_bilinear(const sflow_amr::fbed_tile &t, double x, double y, bool onerow, double &z)
    {
        const double fx = (x - t.x0)/t.dx - 0.5;
        const double fy = onerow ? 0.0 : (y - t.y0)/t.dx - 0.5;

        if(fx<-1.0e-9 || fx>t.nx-1+1.0e-9 || fy<-1.0e-9 || fy>t.ny-1+1.0e-9)
        return false;

        const int i0 = MAX(0,MIN((int)floor(fx),t.nx-2>0?t.nx-2:0)), j0 = MAX(0,MIN((int)floor(fy),t.ny-2>0?t.ny-2:0));
        const int i1 = MIN(i0+1,t.nx-1), j1 = MIN(j0+1,t.ny-1);
        const double a = MAX(0.0,MIN(1.0,fx-i0)), c = MAX(0.0,MIN(1.0,fy-j0));

        const double z00 = t.z[(size_t)j0*t.nx+i0], z10 = t.z[(size_t)j0*t.nx+i1];
        const double z01 = t.z[(size_t)j1*t.nx+i0], z11 = t.z[(size_t)j1*t.nx+i1];

        if(!(std::isfinite(z00) && std::isfinite(z10) && std::isfinite(z01) && std::isfinite(z11)))
        return false;

        z = (1.0-a)*(1.0-c)*z00 + a*(1.0-c)*z10 + (1.0-a)*c*z01 + a*c*z11;
        return true;
    }
}

// the fine bed applies: G 60 1 or 2 on a Cartesian grid (not G 50, not multi-block).  With sediment transport (S 10 1)
// G 60 1 only: the samples are the initial erodible bed (sed_bed_regrid); those of G 60 2 hold the solids as well
bool sflow_amr::fbed_on(lexer *p)
{
    return (p->G60==1 || p->G60==2) && p->geo_curv==0 && p->geo_mb==0 && (p->S10==0 || (p->S10==1 && p->G60==1));
}

void sflow_amr::fbed_read(lexer *p, ghostcell *pgc)
{
    fbed.clear();

    if(!fbed_on(p) || nblk>0 || p->G1==0)
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW AMR fine bed (G 60 "<<p->G60<<"): only on a Cartesian grid (not G 50, not multi-block), with S 10 only G 60 1 and S 10 1 -- fine bed off !!!"<<endl;
        return;
    }

    fbed_load(p,pgc,fbed);

    if(p->mpirank==0)
    {
        cout<<"SFLOW AMR fine bed (G 60 "<<p->G60<<"): "<<fbed.size()<<" tile(s) "<<(p->G60==2 ? "from the geometry of the grid file" : "from amr-bed.dat")<<endl;

        for(const fbed_tile &t : fbed)
        cout<<"   "<<t.nx<<" x "<<t.ny<<" samples of "<<t.dx<<" m from ("<<t.x0<<", "<<t.y0<<")"<<endl;
    }
}

void sflow_amr::fbed_load(lexer *p, ghostcell *pgc, vector<fbed_tile> &fb)
{
    if(p->G60==2)
    {
    fbed_geometry(p,pgc,fb);
    return;
    }

    fbed_file(p,fb,true);
}

void sflow_amr::fbed_file(lexer *p, vector<fbed_tile> &fb, bool needed)
{
    fb.clear();

    ifstream in("amr-bed.dat");

    if(!in.good() && !needed)
    return;

    if(!in.good())
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW AMR fine bed (G 60 1): amr-bed.dat cannot be opened (DIVEMesh G 70 writes it) !!!"<<endl;
        exit(1);
    }

    auto fail = [&](const string &what)
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW AMR fine bed (G 60 1): amr-bed.dat, tile "<<fb.size()+1<<": "<<what<<" !!!"<<endl;
        exit(1);
    };

    string tok;
    while(in>>tok)
    {
        if(tok[0]=='#')
        {
            getline(in,tok);
            continue;
        }

        if(tok!="tile")
        fail("expected 'tile nx ny x0 y0 dx', found '"+tok+"'");

        fbed_tile t;
        if(!(in>>t.nx>>t.ny>>t.x0>>t.y0>>t.dx) || t.nx<1 || t.ny<1 || !(t.dx>0.0))
        fail("bad header");

        t.z.resize((size_t)t.nx*t.ny);

        for(size_t n=0; n<t.z.size(); ++n)
        {
            if(!(in>>tok))
            fail("fewer than nx*ny values");

            if(tok[0]=='#')
            {
                getline(in,tok);
                --n;
                continue;
            }

            char *e = nullptr;
            const double v = strtod(tok.c_str(),&e);

            if(e==tok.c_str())
            fail("not a number: '"+tok+"'");

            t.z[n] = float(v);
        }

        fb.push_back(std::move(t));
    }

    // finest tile first
    stable_sort(fb.begin(),fb.end(),[](const fbed_tile &a, const fbed_tile &b){ return a.dx<b.dx; });
}

// mean of the samples of the finest tile that covers the cell [xa,xb] x [ya,yb] and resolves it (spacing <= cell);
// false where no tile does or a sample is missing (nan).  One cell in y (j_dir 0): the cell stands for every row
bool sflow_amr::fbed_box(lexer *p, const vector<fbed_tile> &fb, double xa, double xb, double ya, double yb, double &z, double *zmin, double *zmax)
{
    if(p->j_dir==0)
    {
        ya = -numeric_limits<double>::max();
        yb =  numeric_limits<double>::max();
    }

    const double w = MIN(xb-xa, p->j_dir==0 ? xb-xa : yb-ya);

    for(const fbed_tile &t : fb)
    {
        const double tol = 1.0e-6*t.dx;

        if(t.dx>w*(1.0+1.0e-9))
        continue;

        // the cell inside the tile
        if(xa<t.x0-tol || xb>t.x0+t.nx*t.dx+tol)
        continue;

        if(p->j_dir==1 && (ya<t.y0-tol || yb>t.y0+t.ny*t.dx+tol))
        continue;

        // samples with their centre in [xa,xb) x [ya,yb)
        const int i0 = MAX(0, (int)ceil((xa-t.x0)/t.dx - 0.5 - 1.0e-9));
        const int i1 = MIN(t.nx, (int)ceil((xb-t.x0)/t.dx - 0.5 - 1.0e-9));
        const int j0 = p->j_dir==0 ? 0 : MAX(0, (int)ceil((ya-t.y0)/t.dx - 0.5 - 1.0e-9));
        const int j1 = p->j_dir==0 ? t.ny : MIN(t.ny, (int)ceil((yb-t.y0)/t.dx - 0.5 - 1.0e-9));

        if(i1<=i0 || j1<=j0)
        continue;

        double s = 0.0, lo = numeric_limits<double>::max(), hi = -numeric_limits<double>::max();
        bool ok = true;

        for(int j=j0; j<j1 && ok; ++j)
        for(int i=i0; i<i1; ++i)
        {
            const float v = t.z[(size_t)j*t.nx + i];

            if(!std::isfinite(v))
            {
                ok = false;
                break;
            }

            s += v;
            lo = MIN(lo,double(v));
            hi = MAX(hi,double(v));
        }

        if(!ok)
        continue;

        z = s/double((i1-i0)*(j1-j0));
        if(zmin) *zmin = lo;
        if(zmax) *zmax = hi;
        return true;
    }

    return false;
}

bool sflow_amr::fbed_mean(int l, int I, int J, double &z)
{
    return fbed_box(p0,fbed,gnode(0,l,I),gnode(0,l,I+1),gnode(1,l,J),gnode(1,l,J+1),z);
}

// the level-0 bed from the tiles: a cell inside a tile takes the mean of its samples, after the sweeps of A 209 and
// before the water is set (sflow_f::ini).  The refined cells take the bed of their parent plus their deviation in the
// tile (bed_at): with the mean on level 0 the finest level carries the samples themselves.  Before, level 0 kept the
// bed of the grid (an interpolated point value of geo.dat at the cell centre) smoothed by A 209, and every refined
// cell inherited the difference to the sample mean: Monai valley, 0.056 m cells, 2-3 mm on the 0.014 m level.
// Without refinement (G 1 0) the grid is level 0: G 60 1 on the uniform grid of the finest spacing gives the same bed
// as the finest level, for a comparison of the two.
void sflow_amr::fbed_level0(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(!fbed_on(p))
    return;

    vector<fbed_tile> fb;
    fbed_load(p,pgc,fb);

    if(fb.empty())
    return;

    int n = 0;
    double z;

    SLICELOOP4
    if(fbed_box(p,fb,p->XN[IP],p->XN[IP1],p->YN[JP],p->YN[JP1],z))
    {
        b->bed(i,j) = b->bed0(i,j) = z;

        // S 10: the samples are the erodible bed (the solids on top of it in sflow_f::ini)
        if(p->S10>0)
        b->topobed(i,j) = z;

        ++n;
    }

    pgc->gcsl_start4(p,b->bed,50);
    pgc->gcsl_start4(p,b->bed0,50);

    if(p->S10>0)
    pgc->gcsl_start4(p,b->topobed,50);

    n = pgc->globalisum(n);

    if(p->mpirank==0)
    cout<<"SFLOW AMR fine bed (G 60 "<<p->G60<<"): "<<n<<" level-0 cells take the mean of their samples as their bed"<<endl;
}

// G 60 2: the samples of the finest level from the geometry of the grid file (header).  Built once (the level-0 bed and
// the patches take the same tile)
void sflow_amr::fbed_geometry(lexer *p, ghostcell *pgc, vector<fbed_tile> &fb)
{
    static vector<fbed_tile> cache;
    static bool built = false;

    if(built)
    {
    fb = cache;
    return;
    }

    built = true;
    cache.clear();
    fb.clear();

    const int r = 1<<MAX(0,p->G1);
    const bool onerow = (p->j_dir==0);

    // uniform grid, square cells (the spacing of the global extent; DXM is a mean over x, y and z)
    const double lx = p->global_xmax - p->global_xmin, ly = p->global_ymax - p->global_ymin;
    const double dxm = lx/double(p->gknox);
    if(fabs(p->XN[marge+1]-p->XN[marge] - dxm)>1.0e-6*dxm
    || (!onerow && (fabs(ly/double(p->gknoy) - dxm)>1.0e-6*dxm || fabs(p->YN[marge+1]-p->YN[marge] - dxm)>1.0e-6*dxm)))
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW AMR fine bed (G 60 2): the grid is not uniform with square cells -- fine bed off !!!"<<endl;
        return;
    }

    fbed_tile t;
    t.dx = dxm/double(r);
    t.nx = p->gknox*r;
    t.ny = onerow ? 1 : p->gknoy*r;
    t.x0 = p->global_xmin;
    t.y0 = p->global_ymin;
    t.z.assign((size_t)t.nx*t.ny,-numeric_limits<float>::max());

    const double ymid = 0.5*(p->global_ymin + p->global_ymax);
    auto xs = [&](int i){ return t.x0 + (i+0.5)*t.dx; };
    auto ys = [&](int j){ return onerow ? ymid : t.y0 + (j+0.5)*t.dx; };

    geo_mesh *G = p->gridgeo;

    // the geodat bed: amr-bed.dat where the file has a tile (DIVEMesh G 70 r), otherwise bilinear between the
    // level-0 cell centres of the grid file (all ranks: the geodat bed of the whole grid)
    if(G==nullptr || G->geodat>0)
    {
        vector<fbed_tile> ft;
        fbed_file(p,ft,false);

        vector<double> gb((size_t)p->gknox*p->gknoy,0.0);
        for(int i=0; i<p->knox; ++i)
        for(int j=0; j<p->knoy; ++j)
        gb[(size_t)(i+p->origin_i)*p->gknoy + (j+p->origin_j)] = (G==nullptr) ? p->bed[(i-p->imin)*p->jmax + (j-p->jmin)]
                                                                                : p->geobed[(i-p->imin)*p->jmax + (j-p->jmin)];
        pgc->globalsum_n(gb.data(),gb.size());

        for(int j=0; j<t.ny; ++j)
        for(int i=0; i<t.nx; ++i)
        {
            const double x = xs(i), y = ys(j);
            double z = 0.0;
            bool got = false;

            for(const fbed_tile &f : ft)
            if(f.dx<=dxm*(1.0+1.0e-9) && tile_bilinear(f,x,y,onerow,z))
            {
            got = true;
            break;
            }

            if(!got)
            {
                const double fx = MAX(0.0,MIN(p->gknox-1.0,(x - p->global_xmin)/dxm - 0.5));
                const double fy = onerow ? 0.0 : MAX(0.0,MIN(p->gknoy-1.0,(y - p->global_ymin)/dxm - 0.5));
                const int i0 = MIN((int)fx,MAX(0,p->gknox-2)), j0 = MIN((int)fy,MAX(0,p->gknoy-2));
                const int i1 = MIN(i0+1,p->gknox-1), j1 = MIN(j0+1,p->gknoy-1);
                const double a = MIN(1.0,fx-i0), c = MIN(1.0,fy-j0);
                auto g = [&](int a1, int b1){ return gb[(size_t)a1*p->gknoy + b1]; };
                z = (1.0-a)*(1.0-c)*g(i0,j0) + a*(1.0-c)*g(i1,j0) + (1.0-a)*c*g(i0,j1) + a*c*g(i1,j1);
            }

            t.z[(size_t)j*t.nx + i] = float(z);
        }
    }

    // the solids and the topography: the highest crossing of the vertical ray inside the domain, shifted by psi
    // against rays through edges and vertices (geo_raycast::extended, setray)
    int nobj = 0;
    if(G!=nullptr)
    {
        const double gdx = (G->dxm>0.0) ? G->dxm : dxm;
        const double psi = 1.0e-8*gdx, ext = 10.0*gdx;
        const double zs = p->global_zmin - ext, ze = p->global_zmax + ext;

        for(const geo_object &ob : G->obj)
        {
            if((ob.role!=geo_mesh::role_solid && ob.role!=geo_mesh::role_topo) || ob.te<=ob.ts)
            continue;

            ++nobj;

            for(int n=ob.ts; n<ob.te; ++n)
            {
                const double Ax=G->tri_x[n][0], Ay=G->tri_y[n][0], Az=G->tri_z[n][0];
                const double Bx=G->tri_x[n][1], By=G->tri_y[n][1], Bz=G->tri_z[n][1];
                const double Cx=G->tri_x[n][2], Cy=G->tri_y[n][2], Cz=G->tri_z[n][2];

                const double xa = MIN(Ax,MIN(Bx,Cx)), xb = MAX(Ax,MAX(Bx,Cx));
                const double ya = MIN(Ay,MIN(By,Cy)), yb = MAX(Ay,MAX(By,Cy));

                const int i0 = MAX(0,(int)floor((xa - psi - t.x0)/t.dx - 0.5));
                const int i1 = MIN(t.nx-1,(int)ceil((xb - psi - t.x0)/t.dx - 0.5));
                const int j0 = onerow ? 0 : MAX(0,(int)floor((ya - psi - t.y0)/t.dx - 0.5));
                const int j1 = onerow ? 0 : MIN(t.ny-1,(int)ceil((yb - psi - t.y0)/t.dx - 0.5));

                for(int j=j0; j<=j1; ++j)
                for(int i=i0; i<=i1; ++i)
                {
                    double z;
                    if(vcross(xs(i)+psi,ys(j)+psi,zs,ze,Ax,Ay,Az,Bx,By,Bz,Cx,Cy,Cz,z))
                    if(z>p->global_zmin && z<p->global_zmax-1.0e-10)
                    {
                    float &s = t.z[(size_t)j*t.nx + i];
                    s = MAX(s,float(z));
                    }
                }
            }
        }
    }

    for(float &s : t.z)
    s = MAX(s,float(p->global_zmin));

    if(p->mpirank==0)
    cout<<"SFLOW AMR fine bed (G 60 2): "<<t.nx<<" x "<<t.ny<<" samples of "<<t.dx<<" m from the geometry of the grid file ("
        <<nobj<<" solid and topography objects"<<(G==nullptr ? ", none: grid format without geometry" : "")<<")"<<endl;

    cache.push_back(std::move(t));
    fb = cache;
}

// G 60 2: the solid flags of the refined levels from the geometry of the grid file.  The patches took the flag of their
// level-0 cell (reefamr::flagl), so a solid stood on every level as the staircase of the level-0 cells: in the rotated
// city of Soares-Frazao & Zech (blocks turned by 22.5 degrees, 0.10 m streets, 0.05 m level-0 cells) the 0.0125 m
// level carried the 0.05 m staircase, the streets were partly closed and the bore reached the gauges in the city late
// and lower than on a uniform 0.0125 m grid.  Here each level takes, around the solids (S keys of DIVEMesh), the flag a
// uniform grid of its spacing gets from DIVEMesh (slice.cpp, B 7 2): a column is solid where the centres of all its
// layers lie inside a solid and the solid reaches the top of the domain (a surface below the top is a bed, G 60 2
// takes it into the fine bed).  The test is the parity of the crossings of the vertical ray above each layer centre,
// per object (objects may overlap), with the shift psi of fbed_geometry; the cells within one level-0 cell of the
// bounding box of a solid are tested, the others keep the flag of their level-0 cell.  The topography (T keys) is left
// at the level-0 flags.
// Architect: Hans Bihs
void sflow_amr::fsolid_build(lexer *p, ghostcell *pgc)
{
    fsol.assign(maxlev+1,unordered_map<uint64_t,signed char>());

    geo_mesh *G = p->gridgeo;

    if(fbed.empty() || G==nullptr || nblk>0 || p->geo_curv==1 || maxlev<1)
    return;

    const bool onerow = (p->j_dir==0);
    const double dxm = (p->global_xmax - p->global_xmin)/double(p->gknox);
    const double gdx = (G->dxm>0.0) ? G->dxm : dxm;
    const double psi = 1.0e-8*gdx, ext = 10.0*gdx;
    const double zs = p->global_zmin - ext, ze = p->global_zmax + ext;

    // the test heights: the layer centres of the grid (at most 63) and just below the top of the domain
    vector<double> zt;
    const int nk = p->knoz;
    const int kst = MAX(1,(nk+62)/63);
    for(int k=0; k<nk; k+=kst)
    zt.push_back(p->ZP[k+marge]);
    const double ztop = p->global_zmax;
    zt.push_back(ztop - 1.0e-9*MAX(fabs(ztop),1.0));
    const int nt = (int)zt.size();
    const uint64_t full = (nt>=64) ? ~uint64_t(0) : ((uint64_t(1)<<nt)-1);

    long nsolid = 0, nfluid = 0, ntest = 0;

    for(int l=1; l<=maxlev; ++l)
    {
        const double dl = dxm/double(1<<l);
        const int NXl = GNX<<l, NYl = onerow ? 1 : (GNY<<ysh(l));
        const double ymid = 0.5*(p->global_ymin + p->global_ymax);
        auto xc = [&](int I){ return p->global_xmin + (I+0.5)*dl; };
        auto yc = [&](int J){ return onerow ? ymid : p->global_ymin + (J+0.5)*dl; };

        unordered_map<uint64_t,uint64_t> inside;

        for(const geo_object &ob : G->obj)
        {
            if(ob.role!=geo_mesh::role_solid || ob.te<=ob.ts)
            continue;

            double xa=1.0e30, xb=-1.0e30, ya=1.0e30, yb=-1.0e30;
            for(int n=ob.ts; n<ob.te; ++n)
            for(int v=0; v<3; ++v)
            {
                xa = MIN(xa,G->tri_x[n][v]); xb = MAX(xb,G->tri_x[n][v]);
                ya = MIN(ya,G->tri_y[n][v]); yb = MAX(yb,G->tri_y[n][v]);
            }

            const int i0 = MAX(0,(int)floor((xa - dxm - p->global_xmin)/dl));
            const int i1 = MIN(NXl-1,(int)ceil((xb + dxm - p->global_xmin)/dl));
            const int j0 = onerow ? 0 : MAX(0,(int)floor((ya - dxm - p->global_ymin)/dl));
            const int j1 = onerow ? 0 : MIN(NYl-1,(int)ceil((yb + dxm - p->global_ymin)/dl));

            if(i1<i0 || j1<j0)
            continue;

            const int ni = i1-i0+1, nj = j1-j0+1;
            vector<uint64_t> par((size_t)ni*nj,0);

            for(int n=ob.ts; n<ob.te; ++n)
            {
                const double Ax=G->tri_x[n][0], Ay=G->tri_y[n][0], Az=G->tri_z[n][0];
                const double Bx=G->tri_x[n][1], By=G->tri_y[n][1], Bz=G->tri_z[n][1];
                const double Cx=G->tri_x[n][2], Cy=G->tri_y[n][2], Cz=G->tri_z[n][2];

                const double txa = MIN(Ax,MIN(Bx,Cx)), txb = MAX(Ax,MAX(Bx,Cx));
                const double tya = MIN(Ay,MIN(By,Cy)), tyb = MAX(Ay,MAX(By,Cy));

                const int a0 = MAX(i0,(int)floor((txa - psi - p->global_xmin)/dl - 0.5));
                const int a1 = MIN(i1,(int)ceil((txb - psi - p->global_xmin)/dl - 0.5));
                const int b0 = onerow ? 0 : MAX(j0,(int)floor((tya - psi - p->global_ymin)/dl - 0.5));
                const int b1 = onerow ? 0 : MIN(j1,(int)ceil((tyb - psi - p->global_ymin)/dl - 0.5));

                for(int I=a0; I<=a1; ++I)
                for(int J=b0; J<=b1; ++J)
                {
                    double z;
                    if(vcross(xc(I)+psi,yc(J)+psi,zs,ze,Ax,Ay,Az,Bx,By,Bz,Cx,Cy,Cz,z))
                    {
                        uint64_t m = 0;
                        for(int k=0; k<nt; ++k)
                        if(z>zt[k])
                        m |= uint64_t(1)<<k;
                        par[(size_t)(I-i0)*nj + (J-j0)] ^= m;
                    }
                }
            }

            for(int I=i0; I<=i1; ++I)
            for(int J=j0; J<=j1; ++J)
            inside[(uint64_t(uint32_t(I))<<32) | uint64_t(uint32_t(J))] |= par[(size_t)(I-i0)*nj + (J-j0)];
        }

        for(const auto &e : inside)
        {
            const bool solid = (e.second & full)==full;
            fsol[l][e.first] = solid ? -10 : 1;
            ++ntest;
            if(solid)
            ++nsolid;
            else
            ++nfluid;
        }
    }

    if(p->mpirank==0)
    cout<<"SFLOW AMR solids (G 60 2): the flags of "<<ntest<<" refined cells around the solids from the geometry, "
        <<nsolid<<" solid, "<<nfluid<<" fluid ("<<nt-1<<" layer centres)"<<endl;
}
