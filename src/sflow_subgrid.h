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


#ifndef SFLOW_SUBGRID_H_
#define SFLOW_SUBGRID_H_

#include"increment.h"
#include"slice4.h"
#include"sflow_subgrid_table.h"
#include<functional>
#include<string>
#include<utility>
#include<vector>

class lexer;
class fdm2D;
class ghostcell;
class si_eta2D;
class solver2D;
class slice;
class hydro_raster;

/*--------------------------------------------------------------------
SFLOW: subgrid bathymetry in the semi-implicit step (A 237 1, A 210 11/12/13, hydrostatic)

Input: subgrid-topo.asc in the case folder, bed levels on a raster finer than the grid (ESRI ASCII grid, world coordinates,
the datum of geo.dat, hydro_raster.h). Where it has no data the bed of the grid counts.

The water level is one value per cell, the bed is not (Casulli 2009, Casulli and Stelling 2011):
  cell   volume per area V(eta) from all raster values in the cell. WL is V, no longer eta + depth; the bed of the grid is
         the mean of the raster values, so that both agree where the cell is wet all over
  face   flow area per length A(eta) from the raster values along the face, the higher one of its two sides: a dike on the
         face holds the water back until it is overtopped. A dike inside a cell does not: put a face on it (B 1, B 101) or a
         structure (A 238)
  eta    V(eta^{n+1}) - div(a grad eta^{n+1}) = rhs, Newton iteration: V is convex and piecewise linear, the iterates fall
         from the second one on to the solution. The volume is exact, any part of a cell may be wet
  bed    friction of a section with one energy slope: gamma = g n^2 |u| (A / sum(h^{5/3}))^2 with the local depths h
         (deep channel and shallow banks each with their own velocity) and the speed at the end of the step
  flow   the momentum lives on the faces, u = q/A (sflow_momentum_SI::sub_velocity): advection of first order, implicit in
         each face, energy conserving where the flow speeds up (gaps, contractions), momentum conserving where it slows down
         (Stelling and Duinmeijer 2003). A 210 11, 12 and 13 are the same here. U, V of the cells: the discharges of its
         faces over their areas. (A predictor from the cell means, as without A 237, is unstable where a channel only clips a
         cell: large faces, little water)

Rule for the grid: the bed should not fall by more than the water depth over one cell, the level is flat in a cell.

Output at the end of the run: REEF3D_SFLOW_Subgrid/max-depth.asc and depth.asc, the largest and the last water depth on the
raster of the input
Limits: near structures and gaps the losses are those of the coarse cells; the bed shear and the turbulence models see cell
means
Curvilinear grid (G 50): the raster values at points between the four nodes of a cell and along its faces. The momentum of
         a face is that of its normal velocity, the velocities of the faces around it are vectors (the normal velocity of the
         face, the tangential one of its cells) turned into this normal
Multi-block grid (G 50 1 with blocks): one Newton iteration over the cells of all blocks; the velocities and discharges of
         the faces around a block come from the block that holds them (sflow_amr::si_subfaces)
Open edges of the tide (B 520 methods 3-6): the area and the depth of the wet part of the boundary face from the raster, on
         the edges of the grid (B 90 1 without waves, B 92 0) and of the blocks (B 522). A dry face takes the level of the
         background and is flooded by it once it is above its ground
Wind (W 200): on the wet share of a cell
SEASTATE (A 750 1, 2): the wave force on the faces with the wet share of the face (sflow_momentum_SI::sub_wave), with the
         vortex force (A 751 2) the Stokes transport through the faces (sub_stokes), so that no water is made or lost. The
         waves get the volume per area of the cells; on a wave grid finer than the cells their own bed below the level
Not with mesh refinement, the non-hydrostatic pressure, wave generation (B 92, B 98) and relaxation zones, surfbeat (A 770 1),
sediment; groundwater (R 130 1) not on multi-block grids. On the device (N 60, sflow_device_sub.cpp) on Cartesian grids
--------------------------------------------------------------------*/

class sflow_subgrid : public increment
{
public:
    sflow_subgrid(lexer*, fdm2D*, ghostcell*);
    sflow_subgrid(lexer*, fdm2D*, const hydro_raster&, double wd);     // a block of a multi-block grid
    static bool on(const lexer*);

    // cells with the first ghost cells. Levels eta relative to the still water level p->wd, as everywhere in SFLOW
    double volume(int ii, int jj, double eta) const {return cells.volume(id(ii,jj),eta+wd);}
    double share(int ii, int jj, double eta) const {return cells.share(id(ii,jj),eta+wd);}
    double level(int ii, int jj, double WL) const {return cells.level(id(ii,jj),WL)-wd;}
    double convey(int ii, int jj, double eta) const {return cells.convey(id(ii,jj),eta+wd);}
    double low(int ii, int jj) const {return cells.low(id(ii,jj))-wd;}
    double local(int ii, int jj, double WL) const                           // mean depth of the wet part
    {
        const double e = level(ii,jj,WL);
        return WL/std::max(share(ii,jj,e),1.0e-12);
    }

    // face between (i,j) and (i+1,j) (dir 1) or (i,j+1) (dir 2), i, j from -1
    double area(int dir, int ii, int jj, double eta) const {return tab(dir).volume(fid(dir,ii,jj),eta+wd);}
    double fconvey(int dir, int ii, int jj, double eta) const {return tab(dir).convey(fid(dir,ii,jj),eta+wd);}
    double fshare(int dir, int ii, int jj, double eta) const {return tab(dir).share(fid(dir,ii,jj),eta+wd);}
    double face_bot(int dir, int ii, int jj) const {return tab(dir).low(fid(dir,ii,jj))-wd;}
    double face_low(const lexer*, int dir, int ii, int jj) const {return tab(dir).low(fid(dir,ii,jj));}

    // WL and eta of all cells consistent: from eta (the start), from WL
    void from_eta(lexer*, fdm2D*, ghostcell*);
    void from_WL(lexer*, fdm2D*, slice &WL, slice &eta);

    // V(eta) + bdiag eta - div(a grad eta) = rhs; returns the number of solves
    int solve(lexer*, ghostcell*, si_eta2D*, solver2D*, slice &ax, slice &ay, slice &rhs, slice &bdiag, slice &eta, int &dry);

    // the parts of it for one system over all blocks (reefamr::rsi_solve): the rows linearised at eta, and what the
    // linearisation left of the volume of a cell at the new level [m]
    static const int ITMAX = 30;
    static constexpr double TOL = 1.0e-6;
    void rows(lexer*, slice &rhs, slice &bdiag, slice &eta, slice &r, slice &react);
    double change(int ii, int jj, double eta);

    void maximum(lexer*, fdm2D*);
    // the raster of the depth at the end of the run from all grids of this rank, own(k,i,j): the cell belongs to grid k
    void finish(lexer*, ghostcell*, const std::vector<std::pair<lexer*,fdm2D*>>&, const std::function<bool(int,int,int)> &own);

    void set_datum(double w) {wd = w;}

    // SFLOW on a device (N 60, sflow_device_sub.cpp): the tables of the cells (0), the x-faces (1) and the y-faces (2), the
    // entry of a cell or face in them (the grid with one cell around it; faces from -1 in their direction), the datum
    const sflow_subgrid_table& table(int dir) const {return dir==0 ? cells : tab(dir);}
    int entry(int dir, int ii, int jj) const {return dir==0 ? id(ii,jj) : fid(dir,ii,jj);}
    double datum() const {return wd;}

    // open edges (B 520 methods 3-6, ioflow_amr_block::edges2D, iowave::sflow_open_edges), the edge towards (di,dj) of the
    // cell (i,j): the mean depth of the wet part of the boundary face at eta (0: dry), and the level behind the edge of the
    // step (edge_eta; -1e20: none of its own)
    double edge_depth(int di, int dj, double eta) const;
    void set_edge(lexer*, int di, int dj, double eta);
    double edge(lexer*, int di, int dj) const;

    slice4 emax;                    // largest level of the run (-1e20: never wet)

private:
    std::vector<double> edge_eta;
    std::size_t edge_id(lexer*, int di, int dj) const;
    int id(int ii, int jj) const {return (ii+1)*(ny+2)+jj+1;}      // with one cell around the grid (neighbouring ranks)
    int fid(int dir, int ii, int jj) const {return dir==1 ? (ii+1)*ny+jj : ii*(ny+1)+jj+1;}
    const sflow_subgrid_table& tab(int dir) const {return dir==1 ? fx : fy;}
    void stop(lexer*, ghostcell*, const std::string&) const;
    void build(lexer*, fdm2D*, const hydro_raster&);
    void raster(lexer*, fdm2D*, const hydro_raster&, std::vector<float>&, std::vector<float>&, const std::function<bool(int,int)>&);
    double Ve(int ii, int jj, double e) const;
    double Pe(int ii, int jj, double e) const;
    long long miss = 0, all = 0;    // points without data, all points

    int nx, ny;
    double wd;
    sflow_subgrid_table cells, fx, fy;
    slice4 react, r, ek;
};

#endif
