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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef REEFAMR_H_
#define REEFAMR_H_

#include"increment.h"
#include"amr_grid_lookup.h"
#include"amr_load.h"
#include"bc_zone.h"
#include"background_state.h"
#include<vector>
#include<array>
#include<cstddef>
#include<algorithm>
#include<limits>
#include<deque>
#include<functional>
#include<string>

class lexer;
class ghostcell;
class slice;
class sixdof_obj;
class reefckpt;
class si_eta2D;
class sflow_subgrid;
class matrix2D;
class vec2D;

using namespace std;

//  REEFAMR: the module-independent part of the patch-based mesh refinement of REEF3D.
//
//  Level 0 is the native grid of the module.  Every refined patch is a small domain of
//  its own: its own lexer (control keys copied, patch geometry, solid flags from level 0),
//  and, owned by the module, its own fdm and solver objects, so the kernels of the module
//  run unchanged on every grid.  A patch computes EXT cells beyond its box on every side;
//  these cells are filled before each stage from a patch of the same level, prolonged from
//  the next coarser level, or received from the rank that holds them.
//
//  The core owns everything that does not depend on the equations:
//   - the hierarchy: global tile maps per level, tagging (tag_cell), buffer, hysteresis
//     (keep), proper nesting, merging the marked tiles into rectangles cut at the
//     partition edges, regridding with reuse of unchanged patches
//   - the patch lexers: horizontal geometry subdividing the level-0 nodes, solid flags,
//     2D wall lists, the vertical grid (vref: vertical refinement per level)
//   - index conventions, owners, the fill descriptors of the cells around the patches
//     and their exchange plans, the restriction map (2x2 blocks to their coarse cell),
//     the registry of coarse faces next to finer patches (flux matching) and the
//     exchange of the fine face values across partition edges
//   - refinement boxes, no-refinement boxes and in/outflow margins, and the refinement
//     zone that follows moving bodies (margin around the hull, wake wedge)
//   - the point-to-point MPI plans (xsetup/xrun) and a BiCGStab driver for composite
//     elliptic solves on the leaf cells (reefamr_krylov.h)
//
//  The module derives from reefamr and supplies what depends on its equations through the
//  hooks below: its patch objects, the refinement criteria, the state of new patches, the
//  values of the filled cells (prolongation), the restriction, the flux matching of its
//  fluxes, output.  sflow_amr (REEF3D::SFLOW) is the first module.
//
//  Index conventions: every level has a global cell index space, level l+1 refines level l
//  by 2 in x and y.  A patch covers the global box [I0,I1]x[J0,J1] of its level; its lexer
//  index is i = I-I0+EXT.  Grid id -1 is level 0, otherwise an index into P.  Per grid
//  arrays of the core (match, rmatch) are indexed with id+1.
//
//  Ownership: holder(l,I,J) is the rank that holds cell (I,J) of level l: the rank of the
//  level-l patch there (the global patch table GP), else the holder of its parent cell, down to
//  the owner of the level-0 cell.  Patches are cut at the level-0 rank boxes, so this is the
//  owner of the level-0 cell below.  All plans ask holder(), and the parent cells of the 2x2
//  blocks of a patch are reached through the block plans (block_up, block_down), so that patches
//  can be placed on other ranks (load balancing) by changing the patch placement only.

// a cell outside the patch interior, filled before each stage
struct reefamr_fill
{
    int di,dj;          // destination cell (patch lexer index)
    int kind;           // 0: copy from grid g, 1: prolong from grid g (coarser level), 2: remote, 3: served without data
    int g;              // grid id (-1: level 0)
    int si,sj;          // source cell on grid g; remote: receive peer index in si
    int ox,oy;          // prolongation: quadrant of the fine cell (-1/+1)
    int slot;           // remote: position in the receive buffer of the level
    double aux;         // module value of the destination cell (SFLOW: still water depth)
};

// the parent cell of a 2x2 block of a patch, on the rank that holds it: grid id, local cell
struct reefamr_block
{
    int g, ic, jc;
};

// a patch of the hierarchy, known to all ranks: level, global box, rank, index into P on that rank
struct reefamr_gpatch
{
    int lev, I0, I1, J0, J1, rank, lid;
};

// placement on several ranks (level_shares): a rectangle of tiles (t: first and last tile along x, along y), whole: not to be
// cut (at a body), and a cut of the tree: a line before tile pos along ax (0 x, 1 y), s1 of the ranks before it (ax -1: none)
struct reefamr_trect
{
    std::array<int,4> t;
    bool whole;
    bool operator==(const reefamr_trect &o) const { return t==o.t && whole==o.whole; }
};
struct reefamr_cut
{
    int ax, pos, s1;
};

// base of the module patches
struct reefamr_patch
{
    virtual ~reefamr_patch(){}

    int lev;
    int blk = 0;                    // block of the multi-block grid (reefamr_block.cpp)
    int I0,I1,J0,J1;                // global box of the patch on its level
    int nx,ny;

    lexer *pp = nullptr;

    // cells filled before each stage
    vector<reefamr_fill> fill;

    // restriction: coarse target (grid id, i, j) for every 2x2 block (-2: wall, -3: on another
    // rank, served through the block plans: block_up, block_down)
    vector<int> rgrid, ric, rjc;

    // par.sibs, for a restriction with a 4x4 stencil: the entries of fill one cell around the patch that another patch
    // of the level holds; per 2x2 block, whether the 4x4 cells around it all lie in patches of the level
    vector<int> fillsib;
    vector<char> rin;

    bool fresh;                     // created by the current regrid
    bool bc2D = false;              // 2D wall lists built (build_bc2D)
    bool zown = false;              // own vertical grid arrays (vref)
};

// a coarse face next to a finer patch, overridden with fine values
struct reefamr_match
{
    static const int NVAL = 6;
    int dir;          // 0: x face, 1: y face
    int fi,fj;        // local face index on the target grid
    int child;        // patch that recorded the fine faces (-1: remote)
    int side,r;       // recorded side (0: low x, 1: high x, 2: low y, 3: high y) and first fine index
    int side2 = -1;   // the side of the outside cell as seen from it on the target grid (multi-block: in a
                      // turned neighbour block it differs from side; rmatch: side itself), -1 unset
    int sgn = 1;      // multi-block: -1 where the target face points against the fine faces (the fluxes
                      // change sign, the face depth not)
    double val[NVAL]; // remote: averaged fine values (module layout)
};

// point-to-point exchange with a fixed set of peers
struct reefamr_xplan
{
    vector<int> speer, rpeer;            // ranks
    vector<vector<int>> sitem;           // per send peer: item indices (meaning depends on the plan)
    vector<int> rcount;                  // per receive peer: number of items
    vector<vector<double>> sbuf, rbuf;
};

// refinement zone of a moving body
struct reefamr_zone
{
    double cx,cy,ex,ey,smin,smax,nmin,nmax,sfront,wake,bx0,bx1,by0,by1;
    double sback,nlo,nhi;       // hull rectangle in (s,n): [sback,sfront] x [nlo,nhi]
};

// parameters set by the module (configure)
struct reefamr_param
{
    const char *name = "AMR";   // prefix of the messages
    int maxlev = 0;             // levels above level 0
    int regrid = 0;             // steps between regrids, 0: static
    int nbuf = 0;               // buffer cells around flagged cells
    int tile = 8;               // tile width (even, >= 4)
    int nest = 3;               // proper nesting width in coarse cells
    int keep = 0;               // regrids a refined tile is kept after its last flag (<= 250)
    int ext = 2;                // computed cells beyond the patch box on every side
    int rects = 0;              // rectangles of the marked tiles (tile_rects): 0 row by row, 1 the largest rectangle first,
                                // 2 the largest rectangle first, then merged over unmarked tiles where the box computes
                                // fewer cells than the rectangles it replaces (cluster_tiles), 3 the rectangles of the
                                // patches stay while all their tiles are marked (keep_rects; place 0 only)
    vector<int> vref;           // vertical refinement (1 or 2) of level l over l-1, index l; empty: 1
    vector<double> rbox;        // refinement boxes: xs,xe,ys,ye
    vector<double> fbox;        // no-refinement boxes: xs,xe,ys,ye
    int ioband = 4;             // no refinement within this many level-0 cells of in- and outflow
    int perband[2] = {0,0};     // no refinement within this many level-0 cells of the periodic sides in x, y (0: off)
    bool zones = false;         // refinement zone around the moving bodies (zone_bodies)
    double zr = 0.0;            // zone: margin around the hull
    double zL = 0.0;            // zone: length of the wake wedge (at most)
    double za = 0.0;            // zone: half angle of the wake wedge in degrees
    bool sibs = false;          // fillsib, rin of the patches and sib_any (sib_fill)
    bool ring = false;          // flux matching also on the grids that compute the coarse face in the
                                // cells around their box (xmatch, xrmatch), not only on the holder of
                                // the outside coarse cell: their outer cells then see the fine fluxes
                                // as the holder does (no flux registers)
    bool zalign = false;        // zone: rectangle aligned with x and y around the wetted hull, grown by
                                // the distance travelled until the next regrid (moored and
                                // oscillating bodies), instead of aligned with the direction of motion
    double lazy = 0.0;          // regrid: the refined tiles of the current layout are kept as long as
                                // the union with the flagged tiles has at most lazy times the flagged
                                // tiles, an unchanged layout skips the regrid (0: off)
    int dryband = 0;            // regrid: no refinement within this many level-0 cells of a cell the
                                // module reports as unfit for a patch (cell_unfit, e.g. dry), 0: off
    int place = 0;              // patches on several ranks: 0 cut at the rank boxes, on the rank of the
                                // level-0 cells below; 1 not cut, split to the work per rank and placed
                                // for the load of the ranks (the module must reach parents through the
                                // block plans and old patches through old_run); 2 test of 1: small
                                // pieces, placed anew at every regrid without the preference for the
                                // rank below, so that parents and old patches are mostly on other ranks
    double rebalance = 0.1;     // place 1: a new placement when it lowers the predicted maximum load by
                                // more than this fraction, else the patches keep their ranks
    bool place_whole_zones = false; // place 1/2: a rectangle that reaches the hull of a body (its box
                                // grown by zr) is placed whole, not split (FNPF: the footprint
                                // extension of the body is local to a patch)
    bool body_whole = false;    // zones with zalign: the hull of every body in one patch per level (body_boxes)
};

// switches the MPI exchange of the ghostcell class off while patch kernels run
struct reefamr_comms_off
{
    ghostcell *g;
    bool old;
    reefamr_comms_off(ghostcell *gg);
    ~reefamr_comms_off();
};

class reefamr : public increment
{
    friend class nhflow_device_mb;     // the multi-block grid on a device (N 60): the grids, their fills
public:
    reefamr(lexer*, ghostcell*);
    virtual ~reefamr();

    int patches_total;
    // checkpoints (P 48, I 45; reefamr_ckpt.cpp): the patches of this rank with the module's list of
    // arrays per patch: visit(name, kind S/F/C, double array or nullptr, int array or nullptr)
    using ckpt_visit = std::function<void(const char*, char, double*, int*)>;
    using ckpt_fields_fn = std::function<void(reefamr_patch*, const ckpt_visit&)>;
    void ckpt_write_patches(reefckpt&, const char*, const ckpt_fields_fn&);
    bool ckpt_read_patches(reefckpt&, const char*, const ckpt_fields_fn&, std::string&);
    // the layout of the hierarchy (tile maps, hysteresis, placement): write; read sets it up for the
    // next regrid (ckpt_layout_pending), which the module runs (it rebuilds the patches of the checkpoint)
    void ckpt_write_layout(reefckpt&);
    bool ckpt_read_layout(reefckpt&, std::string&);
    // the load map now (a rebalance stop, G 46)
    void write_loadmap(lexer *p) { if(nblk==0 && maxlev>=1 && lmap_steps>0) lmap_write(p); }

protected:
    void configure(const reefamr_param&);

    // ---- module hooks
    // allocate an (empty) module patch
    virtual reefamr_patch* patch_new() = 0;
    // module objects of a new patch (lexer set up, comms off); usually build_bc2D first
    virtual void patch_objects(reefamr_patch*, ghostcell*) = 0;
    // delete the module objects of a patch
    virtual void patch_delete(reefamr_patch*) = 0;
    // cells of level l on this rank that need level l+1: tag_cell(l+1,...)
    virtual void tag(int, vector<unsigned char>&) = 0;
    // regrid: final state of the current hierarchy with filled cells, before the tagging
    virtual void regrid_prepare(ghostcell*) = 0;
    virtual void regrid_change(ghostcell*) {}       // the layout changes: before the first new patch
    // regrid: the patch list is new (grid ids changed)
    virtual void regrid_ids() {}
    // regrid: time-independent data of the fresh patches, before the plans
    virtual void regrid_static(ghostcell*) = 0;
    // regrid: state of the fresh patches (coarse to fine), old patches still alive
    virtual void regrid_state(ghostcell*, vector<reefamr_patch*>&) = 0;
    // regrid: end, old patches freed, counts updated (restriction to level 0, halo)
    virtual void regrid_finish(ghostcell*, int) = 0;
    // aux value of a filled cell of a patch (reefamr_fill::aux) and of a cell served to another rank
    virtual double fill_aux(reefamr_patch*, int, int) {return 0.0;}
    virtual double serve_aux(int, int, int) {return 0.0;}
    // moving bodies of the refinement zone
    virtual void zone_bodies(vector<sixdof_obj*>&) {}
    // the water level up to which a body counts as wetted for its refinement zone, for the body in the plan box
    // x0..x1, y0..y1 (the same on all ranks): the still water level, a module with waves takes the crest there
    virtual double zone_level(double x0, double x1, double y0, double y1);
    // level-0 cell (ii,jj) of this rank that no patch may cover at this regrid (par.dryband > 0)
    virtual bool cell_unfit(int, int) {return false;}
    // multi-block: as cell_unfit for a cell of a level-0 block (its patch, lexer index)
    virtual bool cell_unfit_patch(reefamr_patch*, int, int) {return false;}

    // ---- hierarchy
    void setup(lexer*, ghostcell*);
    void regrid(lexer*, ghostcell*, bool);
    // load statistics of the ranks (G 43, amr_load.h) and the measured cost model of the placement
    // (G 41 0, reefamr_load.cpp): the module calls load_step once per step
    void load_step(lexer*);
    amr_load lstat;
    // G 40 1, G 41 0 with a static refinement (no regrid): true at the step when the patches are placed
    // once more with the measured cost model; the module regrids then
    bool replace_due(lexer*);
    void free_patches();                    // all patches (module destructor)
    int patch_at(int, int, int);            // level, I, J: interior patch on this rank, -1: level 0 (l==0), -2: none, -3: outside the rank box
    int owner(int, int);                    // rank of the level-0 cell (I,J), -1: outside the domain
    int holder(int, int, int);              // rank that holds cell (I,J) of level l (the patch of level l there, else its parent)
    int gpatch_at(int, int, int);           // level, I, J: index into GP of the patch of that level there, -1: none
    bool covered(int l, int I, int J) { return l>=1 && gpatch_at(l,I,J)>=0; }   // a level-l patch (any rank) holds (I,J)
    double gnode(int, int, int);            // place 1: x (dir 0) or y (dir 1) of global node N of level l
    int finest_rank(double, double);        // place 1: rank of the finest grid at (x,y), -1 outside
    // the output on the finest grid (amr_column_lookup): the finest local patch whose interior holds
    // (x,y) with the cells within two of the point's cell its own (interior) or boundary values,
    // not taken from another grid (fill kinds 0-2); its level (0: none), id its index in P.  With
    // fills_current() the cells a patch of the same level fills (a sibling on this rank, kind 0, or
    // across a partition edge, kind 2 where a level-l patch holds the cell) count as its own: a point
    // on a partition edge through a patch is read on the patch, not on level 0
    int finest_point(double x, double y, int &id) const;
    // the cells around the patches that a patch of the same level fills hold the values of the end
    // of the step when the outputs read them (the module fills them then)
    virtual bool fills_current() const {return false;}
    int flag0(int, int);                    // level-0 flagslice4 of the global cell (I,J), from the rank box + halo
    // the solid flag of the cell (ii,jj) of level 0 (lexer indices), also two and three cells outside the rank box
    int flag00(int ii, int jj)
    {
        const int I = ii+O0i, J = jj+O0j;
        if(I<0 || I>=GNX || J<0 || J>=GNY)
        return flag_ghost(ii,jj);
        return flag0(I,J);
    }
    int flag_ghost(int,int) const;
    // a cell of level 0 whose 4 x 4 stencil reaches behind a corner of the rank box
    bool at_corner0(int ii, int jj) const { return (ii<2 || ii>=NX0-2) && (jj<2 || jj>=NY0-2); }
    bool need_c0 = true;                    // corners0 has work on a rank (build_plans)
    // flagslice4 of cell (I,J) of level l: that of its level-0 cell; a module may take it from a finer geometry
    // (sflow_amr, G 60 2: the solids that reach the top of the domain at the cell centre of the level)
    virtual int flagl(int, int, int);
    void goff(int, int&, int&);             // grid id: local index = global index - offset
    lexer* glex(int);                       // grid id: lexer
    void tag_cell(int, int, int, int, vector<unsigned char>&);   // level lf, coarse cell I,J of level lf-1, buffer
    void global_or(vector<unsigned char>&);
    void build_bc2D(ghostcell*, reefamr_patch&);

    // ---- exchange
    void xsetup(vector<vector<int>>&, vector<vector<int>>&, int);
    void xrun(reefamr_xplan&, int, int);
    void xrun_rev(reefamr_xplan&, int, int);     // the reverse of xrun: rbuf to the receive peers, sbuf from the send peers

    // local patches left out of the fills and the block transfers of their level (fill_run, fill_run_sub,
    // block_down_if, block_up: the local loops; the items served to other ranks are all evaluated):
    // nullptr, or a flag per patch (FNPF X 36: the patches outside the window of a unit-mode solve)
    const vector<char> *skip = nullptr;
    bool skipped(int id) const { return skip!=nullptr && (*skip)[id]; }

    // cells around the level-l patches: eval(const reefamr_fill&, double*) gives nv values of a
    // local source (kind 0, 1, 3), store(reefamr_patch*, int id, const reefamr_fill&, const double*)
    // puts them into the patch
    template<class EV, class ST>
    void fill_run(int l, int nv, int tag, EV &&eval, ST &&store)
    {
        reefamr_xplan &X = gplan[l];

        for(size_t k=0; k<X.speer.size(); ++k)
        {
            vector<double> &sb = X.sbuf[k];
            sb.resize(X.sitem[k].size()*nv);
            for(size_t m=0; m<X.sitem[k].size(); ++m)
            eval(gserve[l][X.sitem[k][m]],&sb[m*nv]);
        }

        xrun(X,nv,tag);

        fillv.resize(nv);
        for(int id : lev[l])
        {
            if(skipped(id))
            continue;
            reefamr_patch *c = P[id];
            for(auto &f : c->fill)
            {
                if(f.kind==2)
                {
                    store(c,id,f,&X.rbuf[f.si][(size_t)f.slot*nv]);
                    continue;
                }
                eval(f,&fillv[0]);
                store(c,id,f,&fillv[0]);
            }
        }
    }

    // as fill_run, but stores only the fill entries sel(reefamr_patch*) lists (a const vector<int>*
    // of indices into its fill, nullptr: none); all served cells are still evaluated and sent
    template<class EV, class ST, class SEL>
    void fill_run_sub(int l, int nv, int tag, EV &&eval, ST &&store, SEL &&sel)
    {
        reefamr_xplan &X = gplan[l];

        for(size_t k=0; k<X.speer.size(); ++k)
        {
            vector<double> &sb = X.sbuf[k];
            sb.resize(X.sitem[k].size()*nv);
            for(size_t m=0; m<X.sitem[k].size(); ++m)
            eval(gserve[l][X.sitem[k][m]],&sb[m*nv]);
        }

        xrun(X,nv,tag);

        fillv.resize(nv);
        for(int id : lev[l])
        {
            if(skipped(id))
            continue;
            reefamr_patch *c = P[id];
            const vector<int> *E = sel(c);
            if(E==nullptr)
            continue;
            for(int e : *E)
            {
                const reefamr_fill &f = c->fill[e];
                if(f.kind==2)
                {
                    store(c,id,f,&X.rbuf[f.si][(size_t)f.slot*nv]);
                    continue;
                }
                eval(f,&fillv[0]);
                store(c,id,f,&fillv[0]);
            }
        }
    }

    // par.sibs: the cells one deep around the level-l patches that another patch of the level holds, from it: nv values,
    // get and put (grid, ii, jj, values).  Nothing to do where no two patches of the level adjoin.  Before a restriction
    // with a 4x4 stencil, so that the covered cells do not depend on how a level is cut into patches, and with that on
    // the ranks
    template<class GT, class PT>
    void sib_fill(int l, int nv, int tag, GT &&get, PT &&put)
    {
        if(l>=(int)sib_any.size() || !sib_any[l])
        return;

        fill_run_sub(l,nv,tag,
                     [&](const reefamr_fill &f, double *v)
                     {
                         if(f.kind==0 && !(f.g>=0 && skipped(f.g)))
                         get(f.g,f.si,f.sj,v);
                         else
                         for(int m=0; m<nv; ++m)
                         v[m] = 0.0;
                     },
                     [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w) { put(id,f.di,f.dj,w); },
                     [&](reefamr_patch *c) -> const vector<int>* { return &c->fillsib; });
    }
    void build_sibs(ghostcell*);
    vector<char> sib_any;           // per level: two patches adjoin (any rank)

    // fine face values of the level-l patches on the partition edges, to the rank of the coarse
    // cell: pack(reefamr_patch*, side, r, double*) gives nv values of the fine faces r, r+1,
    // unpack(reefamr_match&, const double*) stores them in the remote match entry
    template<class PK, class UP>
    void face_run(int l, int nv, int tag, PK &&pack, UP &&unpack)
    {
        reefamr_xplan &F = fplan[l];

        for(size_t k=0; k<F.speer.size(); ++k)
        {
            vector<double> &sb = F.sbuf[k];
            sb.resize(F.sitem[k].size()*nv);
            for(size_t m=0; m<F.sitem[k].size(); ++m)
            {
                int it = F.sitem[k][m];
                reefamr_patch *c = P[fsend[l][3*it]];
                pack(c,fsend[l][3*it+1],fsend[l][3*it+2],&sb[m*nv]);
            }
        }

        xrun(F,nv,tag);

        size_t it=0;
        for(size_t k=0; k<F.rpeer.size(); ++k)
        for(int m=0; m<F.rcount[k]; ++m)
        {
            int tgt = frecv[l][2*it], idx = frecv[l][2*it+1];
            if(tgt>=0)
            unpack(rmatch[tgt][idx],&F.rbuf[k][(size_t)m*nv]);
            ++it;
        }
    }

    // as face_run for the faces of par.ring on other ranks (xrmatch)
    template<class PK, class UP>
    void face_run_ring(int l, int nv, int tag, PK &&pack, UP &&unpack)
    {
        if(!par.ring)
        return;

        reefamr_xplan &F = xfplan[l];

        for(size_t k=0; k<F.speer.size(); ++k)
        {
            vector<double> &sb = F.sbuf[k];
            sb.resize(F.sitem[k].size()*nv);
            for(size_t m=0; m<F.sitem[k].size(); ++m)
            {
                int it = F.sitem[k][m];
                reefamr_patch *c = P[xfsend[l][3*it]];
                pack(c,xfsend[l][3*it+1],xfsend[l][3*it+2],&sb[m*nv]);
            }
        }

        xrun(F,nv,tag);

        size_t it=0;
        for(size_t k=0; k<F.rpeer.size(); ++k)
        for(int m=0; m<F.rcount[k]; ++m)
        {
            int tgt = xfrecv[l][2*it], idx = xfrecv[l][2*it+1];
            if(tgt>=0)
            unpack(xrmatch[tgt][idx],&F.rbuf[k][(size_t)m*nv]);
            ++it;
        }
    }

    // as face_run, unpack(int tgt, int idx, const double*) gets the remote match entry by its
    // target grid (id+1) and its index in rmatch[tgt] (module arrays parallel to rmatch)
    template<class PK, class UP>
    void face_run_at(int l, int nv, int tag, PK &&pack, UP &&unpack)
    {
        reefamr_xplan &F = fplan[l];

        for(size_t k=0; k<F.speer.size(); ++k)
        {
            vector<double> &sb = F.sbuf[k];
            sb.resize(F.sitem[k].size()*nv);
            for(size_t m=0; m<F.sitem[k].size(); ++m)
            {
                int it = F.sitem[k][m];
                reefamr_patch *c = P[fsend[l][3*it]];
                pack(c,fsend[l][3*it+1],fsend[l][3*it+2],&sb[m*nv]);
            }
        }

        xrun(F,nv,tag);

        size_t it=0;
        for(size_t k=0; k<F.rpeer.size(); ++k)
        for(int m=0; m<F.rcount[k]; ++m)
        {
            int tgt = frecv[l][2*it], idx = frecv[l][2*it+1];
            if(tgt>=0)
            unpack(tgt,idx,&F.rbuf[k][(size_t)m*nv]);
            ++it;
        }
    }

    // parent cells of the 2x2 blocks of the level-l patches.  Every block has a key, unique on the
    // rank for the level and fixed for the layout: the blocks of the local patches (lev[l], block
    // order) first, then the blocks this rank serves to other ranks; block_keys(l) is their number.
    //
    // down: eval(const reefamr_block&, int key, double*) gives nv values of the parent on its rank,
    // store(reefamr_patch*, int id, int k, const double*) puts them into block k of patch id
    template<class EV, class ST>
    void block_down(int l, int nv, int tag, EV &&eval, ST &&store)
    {
        block_down_if(l,nv,tag,[](reefamr_patch*) { return true; },eval,store);
    }

    // as block_down, for the local patches with need(reefamr_patch*) only (the served parents are
    // all evaluated and sent)
    template<class ND, class EV, class ST>
    void block_down_if(int l, int nv, int tag, ND &&need, EV &&eval, ST &&store)
    {
        reefamr_xplan &X = bdn[l];

        for(size_t k=0; k<X.speer.size(); ++k)
        {
            vector<double> &sb = X.sbuf[k];
            sb.resize(X.sitem[k].size()*nv);
            for(size_t m=0; m<X.sitem[k].size(); ++m)
            {
                const int it = X.sitem[k][m];
                if(bsrv[l][it].g<-1)
                {
                    for(int v=0; v<nv; ++v)
                    sb[m*nv+v] = 0.0;
                    continue;
                }
                eval(bsrv[l][it],bnloc[l]+it,&sb[m*nv]);
            }
        }

        xrun(X,nv,tag);

        blockv.resize(nv);
        int key=0;
        for(int id : lev[l])
        {
            reefamr_patch *c = P[id];
            const bool nd = need(c) && !skipped(id);
            for(size_t k=0; k<c->rgrid.size(); ++k)
            if(c->rgrid[k]>=-1)
            {
                if(nd)
                {
                    eval(reefamr_block{c->rgrid[k],c->ric[k],c->rjc[k]},key,&blockv[0]);
                    store(c,id,(int)k,&blockv[0]);
                }
                ++key;
            }
        }

        size_t it=0;
        for(size_t k=0; k<X.rpeer.size(); ++k)
        for(int m=0; m<X.rcount[k]; ++m)
        {
            const int id = bloc[l][2*it], kb = bloc[l][2*it+1];
            if(need(P[id]) && !skipped(id))
            store(P[id],id,kb,&X.rbuf[k][(size_t)m*nv]);
            ++it;
        }
    }

    // up: compute(reefamr_patch*, int id, int k, double*) gives nv values of block k of patch id,
    // store(const reefamr_block&, int key, const double*) puts them into the parent on its rank
    template<class CP, class ST>
    void block_up(int l, int nv, int tag, CP &&compute, ST &&store)
    {
        reefamr_xplan &X = bup[l];

        for(size_t k=0; k<X.speer.size(); ++k)
        {
            vector<double> &sb = X.sbuf[k];
            sb.resize(X.sitem[k].size()*nv);
            for(size_t m=0; m<X.sitem[k].size(); ++m)
            {
                const int it = X.sitem[k][m];
                const int id = bloc[l][2*it], kb = bloc[l][2*it+1];
                // (a skipped patch sends NaN: the parent keeps its value, restrict_col)
                if(skipped(id))
                {
                    for(int v=0; v<nv; ++v)
                    sb[m*nv+v] = std::numeric_limits<double>::quiet_NaN();
                    continue;
                }
                compute(P[id],id,kb,&sb[m*nv]);
            }
        }

        xrun(X,nv,tag);

        blockv.resize(nv);
        int key=0;
        for(int id : lev[l])
        {
            reefamr_patch *c = P[id];
            const bool sk = skipped(id);
            for(size_t k=0; k<c->rgrid.size(); ++k)
            if(c->rgrid[k]>=-1)
            {
                if(sk)
                {
                    ++key;
                    continue;
                }
                compute(c,id,(int)k,&blockv[0]);
                store(reefamr_block{c->rgrid[k],c->ric[k],c->rjc[k]},key++,&blockv[0]);
            }
        }

        size_t it=0;
        for(size_t k=0; k<X.rpeer.size(); ++k)
        for(int m=0; m<X.rcount[k]; ++m)
        {
            if(bsrv[l][it].g>=-1)
            store(bsrv[l][it],bnloc[l]+(int)it,&X.rbuf[k][(size_t)m*nv]);
            ++it;
        }
    }

    int block_keys(int l) const { return bnloc[l] + (int)bsrv[l].size(); }

    // rank and number of ranks (lexer is incomplete in this header: the templates use these)
    int my_rank() const;
    int n_ranks() const;

    // nv values of the level-0 cells of the rank box and of w cells around it, corners included, as the ranks that
    // hold the cells have them (the slices of level 0 get one corner cell only: gcslparacox): H[((ii+w)*(NY0+2w)+jj+w)*nv],
    // pack(int ii, int jj, double*) gives the values of a cell of this rank.  The cells outside the domain are those of
    // the rank whose box they adjoin, so that the refinement flags do not depend on the ranks.  w: at most the ghost
    // cells of level 0
    template<class PK>
    void corner_halo0(int w, int nv, int tag, vector<double> &H, PK &&pack)
    {
        const int me = my_rank();
        const int np = n_ranks();
        const int ny = NY0+2*w;
        H.resize((size_t)(NX0+2*w)*ny*nv);
        for(int ii=-w; ii<NX0+w; ++ii)
        for(int jj=-w; jj<NY0+w; ++jj)
        pack(ii,jj,&H[((size_t)(ii+w)*ny+jj+w)*nv]);
        if(np<2)
        return;

        // the box of rank r with the cells outside the domain next to it (ext) or with the w cells around it
        auto box = [&](int r, bool ext, int *b)
        {
            b[0] = (!ext || rbx0[r]==0) ? rbx0[r]-w : rbx0[r];
            b[1] = (!ext || rbx1[r]==GNX-1) ? rbx1[r]+w : rbx1[r];
            b[2] = (!ext || rby0[r]==0) ? rby0[r]-w : rby0[r];
            b[3] = (!ext || rby1[r]==GNY-1) ? rby1[r]+w : rby1[r];
        };
        auto cut = [&](const int *a, const int *b, int *c)
        {
            c[0] = std::max(a[0],b[0]); c[1] = std::min(a[1],b[1]);
            c[2] = std::max(a[2],b[2]); c[3] = std::min(a[3],b[3]);
            return c[0]<=c[1] && c[2]<=c[3];
        };

        reefamr_xplan X;
        vector<std::array<int,4>> rb;
        int mg[4], mx[4], b[4], c[4];
        box(me,false,mg);
        box(me,true,mx);
        for(int r=0; r<np; ++r)
        if(r!=me)
        {
            box(r,false,b);
            if(cut(mx,b,c))
            {
                vector<double> sb;
                sb.reserve((size_t)(c[1]-c[0]+1)*(c[3]-c[2]+1)*nv);
                for(int I=c[0]; I<=c[1]; ++I)
                for(int J=c[2]; J<=c[3]; ++J)
                {
                    const double *h = &H[((size_t)(I-O0i+w)*ny+J-O0j+w)*nv];
                    sb.insert(sb.end(),h,h+nv);
                }
                X.speer.push_back(r);
                X.sitem.push_back(vector<int>());
                X.sbuf.push_back(sb);
            }
            box(r,true,b);
            if(cut(mg,b,c))
            {
                X.rpeer.push_back(r);
                X.rcount.push_back((c[1]-c[0]+1)*(c[3]-c[2]+1));
                rb.push_back({c[0],c[1],c[2],c[3]});
            }
        }

        xrun(X,nv,tag);

        for(size_t k=0; k<X.rpeer.size(); ++k)
        {
            const double *v = X.rbuf[k].data();
            for(int I=rb[k][0]; I<=rb[k][1]; ++I)
            for(int J=rb[k][2]; J<=rb[k][3]; ++J)
            {
                std::copy(v,v+nv,&H[((size_t)(I-O0i+w)*ny+J-O0j+w)*nv]);
                v += nv;
            }
        }
    }

    // the cells (I,J) of rank b behind the corners of the box of rank a, w deep; sides: beside the box as well
    void corner_cells0(int a, int b, int w, bool sides, vector<int> &c) const
    {
        c.clear();
        for(int I=std::max(rbx0[a]-w,rbx0[b]); I<=std::min(rbx1[a]+w,rbx1[b]); ++I)
        for(int J=std::max(rby0[a]-w,rby0[b]); J<=std::min(rby1[a]+w,rby1[b]); ++J)
        {
            const bool oi = (I<rbx0[a] || I>rbx1[a]), oj = (J<rby0[a] || J>rby1[a]);
            if(sides ? (oi || oj) : (oi && oj))
            {
                c.push_back(I); c.push_back(J);
            }
        }
    }

    // the cells of this rank that corners0 sends (lexer indices ii,jj,..): G 7 1 interpolates them in time as the others
    vector<int> corner_send0(int w, bool sides) const
    {
        vector<int> r, c;
        const int me = my_rank();
        for(int a=0; a<(int)rbx0.size(); ++a)
        if(a!=me)
        {
            corner_cells0(a,me,w,sides,c);
            for(size_t m=0; m<c.size(); m+=2)
            {
                r.push_back(c[m]-O0i); r.push_back(c[m+1]-O0j);
            }
        }
        return r;
    }

    // the w x w cells of level 0 behind the four corners of the rank box, as the ranks that hold them have them: the
    // exchange of the slices and of the 3D fields gives one corner cell only, the 4 x 4 stencil of the bicubic
    // interpolation reaches two.  Only where such a corner is next to a patch of any rank (need_c0).  pack(int ii, int jj, double*) gives nv values of a cell of this rank,
    // store(int ii, int jj, const double*) puts them into the ghost cell (lexer indices).  sides: the cells beside the box as
    // well, for values without an exchange of that depth
    template<class PK, class ST>
    void corners0(int w, int nv, int tag, PK &&pack, ST &&store, bool sides=false)
    {
        const int me = my_rank();
        const int np = n_ranks();
        if(np<2 || (!need_c0 && !sides))
        return;

        auto cells = [&](int a, int b, vector<int> &c) { corner_cells0(a,b,w,sides,c); };

        reefamr_xplan X;
        vector<vector<int>> rc;
        vector<int> c;
        for(int r=0; r<np; ++r)
        if(r!=me)
        {
            cells(r,me,c);
            if(!c.empty())
            {
                vector<double> sb(c.size()/2*nv);
                for(size_t k=0; k<c.size(); k+=2)
                pack(c[k]-O0i,c[k+1]-O0j,&sb[k/2*nv]);
                X.speer.push_back(r);
                X.sitem.push_back(vector<int>());
                X.sbuf.push_back(sb);
            }
            cells(me,r,c);
            if(!c.empty())
            {
                X.rpeer.push_back(r);
                X.rcount.push_back((int)c.size()/2);
                rc.push_back(c);
            }
        }

        xrun(X,nv,tag);

        for(size_t m=0; m<X.rpeer.size(); ++m)
        for(size_t k=0; k<rc[m].size(); k+=2)
        store(rc[m][k]-O0i,rc[m][k+1]-O0j,&X.rbuf[m][k/2*nv]);
    }

    // the cells of the fresh level-l patches that an old patch of the same level held (regrid_state,
    // old patches still alive): pack(reefamr_patch *old, int io, int jo, double*) gives nv values of
    // the old patch on its rank, unpack(reefamr_patch*, int id, int ii, int jj, const double*) puts
    // them into the fresh patch (lexer indices)
    template<class PK, class UP>
    void old_run(int l, int nv, int tag, vector<reefamr_patch*> &oldP, PK &&pack, UP &&unpack)
    {
        const int me = my_rank();
        const int np = n_ranks();
        vector<vector<int>> req(np), srv, dst(np);
        vector<double> v(nv);

        for(int id : lev[l])
        {
            reefamr_patch *c = P[id];
            if(!c->fresh)
            continue;

            for(const reefamr_gpatch &G : GPold)
            {
                if(G.lev!=l)
                continue;
                const int I0 = std::max(c->I0,G.I0), I1 = std::min(c->I1,G.I1);
                const int J0 = std::max(c->J0,G.J0), J1 = std::min(c->J1,G.J1);
                if(I0>I1 || J0>J1)
                continue;

                if(G.rank==me)
                {
                    reefamr_patch *o = oldP[G.lid];
                    if(o==c)
                    continue;
                    for(int I=I0; I<=I1; ++I)
                    for(int J=J0; J<=J1; ++J)
                    {
                        pack(o,I-o->I0+EXT,J-o->J0+EY,&v[0]);
                        unpack(c,id,I-c->I0+EXT,J-c->J0+EY,&v[0]);
                    }
                    continue;
                }

                for(int I=I0; I<=I1; ++I)
                for(int J=J0; J<=J1; ++J)
                {
                    req[G.rank].push_back(G.lid); req[G.rank].push_back(I); req[G.rank].push_back(J);
                    dst[G.rank].push_back(id); dst[G.rank].push_back(I-c->I0+EXT); dst[G.rank].push_back(J-c->J0+EY);
                }
            }
        }

        xsetup(req,srv,3);

        reefamr_xplan X;
        for(int r=0; r<np; ++r)
        {
            if(!srv[r].empty())
            {
                X.speer.push_back(r);
                X.sitem.push_back(vector<int>());
                vector<double> sb(srv[r].size()/3*nv);
                for(size_t k=0; k<srv[r].size(); k+=3)
                {
                    reefamr_patch *o = oldP[srv[r][k]];
                    pack(o,srv[r][k+1]-o->I0+EXT,srv[r][k+2]-o->J0+EY,&sb[k/3*nv]);
                }
                X.sbuf.push_back(sb);
            }
            if(!req[r].empty())
            {
                X.rpeer.push_back(r);
                X.rcount.push_back((int)req[r].size()/3);
            }
        }

        xrun(X,nv,tag);

        for(size_t k=0; k<X.rpeer.size(); ++k)
        {
            const vector<int> &D = dst[X.rpeer[k]];
            for(size_t m=0; m<D.size(); m+=3)
            unpack(P[D[m]],D[m],D[m+1],D[m+2],&X.rbuf[k][m/3*nv]);
        }
    }

    // ---- multi-block level 0 (reefamr_block.cpp)
    //  Block 0 is the native grid of the module, its box holds a ring of cells around the faces with
    //  an interface (DIVEMesh R 20 1).  Blocks 1.. are level-0 grids of REEFAMR: one patch of level 0
    //  each (lev[0]), placed for the load of the ranks, the cells beyond their faces filled from
    //  the neighbour blocks before every stage like the cells around a patch, the ring of the native
    //  grid as well.  Index space of level 0: the native box (0..GNX-1, 0..GNY-1), then the blocks
    //  side by side with gaps (virtual indices; nothing is allocated there).  A cell of block b at
    //  level l in its own indices (i,j) is (i,j) + ring*2^l (block 0) or + (vi,vj)*2^l.
    struct rseg { int face, lo, hi, nbr, nface, perm[2], sign[2], off[2]; };
    struct rblock
    {
        int ni=0, nj=0, vi=0, vj=0, rank=-1, lid=-1;
        int ring[4] = {0,0,0,0};
        vector<rseg> seg;
    };
    vector<rblock> blk;                 // empty: one block, the native grid
    int nblk = 0;
    vector<int> bopen[2];               // G 54: per block the line of its -i face (inflow) [0] / +i face (outflow) [1], -1 none
    vector<bc_zone> bzones;             // B 522: the zones on the faces of the blocks 1..
    vector<int> bzone[4];               // per block the edge zone of its -i [0], +i [1], -j [2], +j [3] face (index in bzones), -1 none
    vector<int> bzr[4];                 // per block the relaxation or beach zone of its faces (index in bzones), -1 none
    background_state bzbg;              // their backgrounds (B 510-515)
    void blocks_open(lexer*);           // the open faces of the blocks 1.. (G 54) and their edge zones (B 522), checked
    int GNXV = 0, GNYV = 0;             // extent of the level-0 index space with the blocks
    static const int BGAP = 64;         // level-0 cells between the blocks in the index space
    void blocks_topology(lexer*);
    void blocks_setup(lexer*, ghostcell*);
    void blocks_plans(ghostcell*);
    int block_near(int, int) const;     // level-0 index: block whose box (+ a margin) holds it, -1
    bool block_resolve(int, int, int, int, int&, int&, int&, int=0) const;   // level, block, own i, j -> block, own cell
    bool canon(int, int, int, int, int&, int&) const;   // level, block, index (around the block) -> index of the cell
    void block_own(int, int, int, int, int&, int&) const;   // level, block, index -> own index
    void block_virt(int, int, int, int, int&, int&) const;  // level, block, own index -> index
    bool block_node(int, int, int, double&, double&, double&, int=0) const;   // level-0 node of a block (own index)
    void block_node_any(int, int, int, double&, double&, double&) const;      // ... reflected at walls
    void block_node_reflect(int, int, int, double&, double&, double&) const;  // ... reflected in this block
    bool native_ring(int, int) const;   // native global cell outside block 0 (the ring)
    amr_rim native_rim() const;         // the ring of the native grid on this rank (amr_column_lookup::block_rim)
    bool block_cross(int, int, int, int, int, int&, int&, int&) const;   // level, block, face, own i, j -> through that face first
    bool block_face_map(int, int, int, int&, int&, int, int, int&, int&) const;   // flux matching across a block face
    int block_at(int, int, int) const;  // level, index: block whose own cells hold it, -1 (ring, gap, outside)
    bool vcanon(int, int, int, int&, int&) const;       // level, index -> index of the cell (identity inside a block)
    void block_region(int, int, int&, int&, int&, int&) const;   // level, block: own cells in the index space
    void blocks_refine_setup(lexer*);   // tile maps and no-refinement cells over the index space with the blocks
    void blocks_propagate(int, vector<unsigned char>&, bool);   // level, tile map: tiles around a block <-> the tiles of the cells
    vector<vector<int>> hmap;           // [l]: pairs (tile around a block, tile of a cell it stands for)
    int nsing = 0;                      // singular vertices (no refinement around them)
    vector<reefamr_fill> nfill;         // ring cells of the native grid on this rank
    vector<char> nring;                 // native slice cells of the ring (lij)

    // the cells around the level-0 blocks and the ring of the native grid; store(c,id,f,w) for the
    // blocks, nstore(f,w) for the native grid
    template<class EV, class ST, class NS>
    void fill_run0(int nv, int tag, EV &&eval, ST &&store, NS &&nstore)
    {
        reefamr_xplan &X = gplan[0];

        for(size_t k=0; k<X.speer.size(); ++k)
        {
            vector<double> &sb = X.sbuf[k];
            sb.resize(X.sitem[k].size()*nv);
            for(size_t m=0; m<X.sitem[k].size(); ++m)
            eval(gserve[0][X.sitem[k][m]],&sb[m*nv]);
        }

        xrun(X,nv,tag);

        fillv.resize(nv);
        for(int id : lev[0])
        {
            reefamr_patch *c = P[id];
            for(auto &f : c->fill)
            {
                if(f.kind==2)
                {
                    store(c,id,f,&X.rbuf[f.si][(size_t)f.slot*nv]);
                    continue;
                }
                eval(f,&fillv[0]);
                store(c,id,f,&fillv[0]);
            }
        }
        for(auto &f : nfill)
        {
            if(f.kind==2)
            {
                nstore(f,&X.rbuf[f.si][(size_t)f.slot*nv]);
                continue;
            }
            eval(f,&fillv[0]);
            nstore(f,&fillv[0]);
        }
    }

public:
    // ---- slice fields over all grids of the same level (sediment: filter, sand slide; reefamr_sed.h)
    void native_gc4(slice&);            // halo of the native grid (gcsl_start4, cval 1)
    void native_fh(slice&);             // halo contributions of the native grid to their owners (gcslparax_fh)

    // the cells around the level-0 blocks, the ring of the native grid, the halo of the native grid and the
    // cells around the patches take the values of nv fields from the grid of the same level that holds them;
    // a cell with a source of a coarser level keeps its value. F(g,k): field k of grid g (-1 the native grid)
    template<class FG>
    void xslice(int nv, int tag, FG &&F)
    {
        const double nan = std::numeric_limits<double>::quiet_NaN();

        auto ev = [&](const reefamr_fill &f, double *v)
        {
            for(int k=0; k<nv; ++k)
            v[k] = (f.kind==0) ? (*F(f.g,k))(f.si,f.sj) : nan;
        };
        auto put = [&](int g, const reefamr_fill &f, const double *w)
        {
            if(w[0]==w[0])
            for(int k=0; k<nv; ++k)
            (*F(g,k))(f.di,f.dj) = w[k];
        };

        if(nblk>0)
        fill_run0(nv,tag,ev,
                  [&](reefamr_patch *q, int id, const reefamr_fill &f, const double *w) { put(id,f,w); },
                  [&](const reefamr_fill &f, const double *w) { put(-1,f,w); });

        for(int k=0; k<nv; ++k)
        native_gc4(*F(-1,k));

        for(int l=1; l<=maxlev; ++l)
        fill_run(l,nv,tag+1+l,ev,
                 [&](reefamr_patch *q, int id, const reefamr_fill &f, const double *w) { put(id,f,w); });
    }

    // the reverse of xslice for one field: the values in the cells around the grids (and the halo and the ring
    // of the native grid) are added to the cells of the same level they stand for (sand slide transfers)
    template<class FG>
    void xslice_add(int tag, FG &&F)
    {
        native_fh(*F(-1));

        for(int l=0; l<=maxlev && l<(int)gplan.size(); ++l)
        {
            reefamr_xplan &X = gplan[l];

            X.rbuf.resize(X.rpeer.size());
            for(size_t k=0; k<X.rpeer.size(); ++k)
            X.rbuf[k].assign((size_t)X.rcount[k],0.0);

            auto one = [&](int g, const reefamr_fill &f)
            {
                const double v = (*F(g))(f.di,f.dj);
                if(f.kind==0)
                (*F(f.g))(f.si,f.sj) += v;
                else if(f.kind==2)
                X.rbuf[f.si][(size_t)f.slot] += v;
            };

            for(int id : lev[l])
            for(auto &f : P[id]->fill)
            one(id,f);

            if(l==0)
            for(auto &f : nfill)
            one(-1,f);

            xrun_rev(X,1,tag+l);

            for(size_t k=0; k<X.speer.size(); ++k)
            for(size_t m=0; m<X.sitem[k].size(); ++m)
            {
                const reefamr_fill &s = gserve[l][X.sitem[k][m]];
                if(s.kind==0)
                (*F(s.g))(s.si,s.sj) += X.sbuf[k][m];
            }
        }
    }

    // ---- semi-implicit free surface (SFLOW A 210 12/13, NHFLOW A 510 12/13; reefamr_si.cpp)
    //  One eta system over the leaf cells of all grids: the level-0 grids (the native grid without its
    //  ring, the blocks 1.. of a multi-block grid) and the refined patches.  Every grid assembles its own
    //  rows (si_eta2D, the module's semi-implicit object); a row of the composite system is the row of the
    //  grid that holds the cell as a leaf.  The cells around a grid take the values of the cells they stand
    //  for (blocks, ring, halo, siblings) or are interpolated from the coarser level (linear, as the
    //  composite non-hydrostatic solves); a coarse face next to a finer patch takes the mean of the fine
    //  face fluxes a_f (eta_R - eta_L) of the two fine faces (with the sign of the coarse face on a
    //  multi-block grid), so that the system is the divergence of the fluxes the face update takes.
    //  BiCGStab (reefamr_krylov.h), preconditioned by one sweep over the levels: on level 0 one REEFMG2D
    //  V-cycle per grid on its own rows, restricted additive Schwarz (G 57: with the coarse space across the
    //  grids first), then level by level the correction interpolated into the patches and patch-local
    //  multigrid V-cycles on the residual it leaves (FAC).  The wetting and drying iteration of si_eta2D
    //  (Casulli 2009) runs over all grids together.  Without patches the arithmetic is that of the
    //  multi-block solve of nhflow_amr_si.cpp before this layer, bit for bit.
    struct rsi_rows
    {
        lexer *q = nullptr;
        si_eta2D *e = nullptr;
        slice *ax = nullptr, *ay = nullptr, *etaI = nullptr, *rhsW = nullptr, *depth = nullptr, *bdiag = nullptr;
        sflow_subgrid *sg = nullptr;    // SFLOW A 237 1: the volume of the cells from their tables, not max(eta + d, 0)
    };
    struct rsi_result { int iter = 0, wd_iter = 0, dry = 0; double time = 0.0; };
    // the eta system of all grids (the rows and right-hand sides assembled by the grids): wetting and drying
    // iterations at most itmax; eta^{n+1} in the etaI of every grid, on the leaf cells, the covered cells (mean of
    // the children) and the cells around the grids
    void rsi_solve(lexer*, ghostcell*, int itmax, rsi_result&);
    bool rsi_own(int g, int ii, int jj);                    // a cell of grid g that the grid holds
    bool rsi_leaf(int g, int ii, int jj);                   // ... and no finer patch covers
    const vector<int>& rsi_grids();                         // the grids of the system (-1, blocks, patches by level)
    // a field of every grid (F(g) -> slice&): the covered cells take the mean of their children, the cells around
    // the grids the values of the cells they stand for or the linear interpolation of the coarser level
    void rsi_fill(int tag, const std::function<slice&(int)> &F);

    // vector space of reefamr_bicgstab (public for the solver struct)
    void rsi_apply(int, int);
    void rsi_prec(int, int);
    double rsi_dot(int, int);
    void rsi_opstart();
    void rsi_op_p(double, double);
    void rsi_op_s(double);
    void rsi_op_x(double, double);
    void rsi_restart();

    // ---- face matching of module values on the patch boxes (the semi-implicit steps: discharges, advective
    //      fluxes): nv values per fine face, recorded by the module on the box faces of the patches
    //      (rsm_slot), sent level by level to the ranks of the coarse faces (rsm_send, finest level first),
    //      taken by the coarse grids (rsm_take: the mean of the two fine faces of a coarse face, sgn -1
    //      where a multi-block face points against them)
    void rsm_begin(int nv);
    double* rsm_slot(int id, int side, int r);
    void rsm_face(int id, int side, int r, int &dir, int &fi, int &fj);     // the fine face: dir 1 x, 2 y
    int rsm_count(int id, int side);                                     // faces along the side
    void rsm_send(int l, int tag);
    void rsm_take(int g, const std::function<void(int, int, int, const double*, int)> &f);

protected:
    // ---- moving bodies
    void zone_setup(lexer*);
    bool zone_test(double, double);
    vector<reefamr_zone> zones;
    vector<vector<int>> ztri;       // per body: triangles reaching below the still water level

    // ---- data
    lexer *p0;
    ghostcell *pgc0;
    reefamr_param par;
    vector<reefamr_patch*> P;
    vector<vector<int>> lev;        // patch ids per level (index 0 unused)
    vector<int> nlevg;              // patches per level, all ranks
    int maxlev, nest, tile, nbuf, regrid_int, keep;
    int EXT;                        // extra computed cells on each side of a patch
    // y on a 2D grid (j_dir 0, one cell in y): the levels refine x only, a patch is one cell wide
    // in y without extra cells there.  sy: the refinement shift in y (1, 0 on a 2D grid), EY: the
    // extra cells in y (EXT, 0 on a 2D grid)
    int sy = 1;
    int EY = 0;
    int ysh(int l) const { return l*sy; }                                           // y shift from level 0 to level l
    int ychild(int J) const { return J<<sy; }                                       // first child in y of cell J
    int yparent(int J) const { return (J>=0) ? (J>>sy) : -(((-J)-1)>>sy)-1; }        // parent in y of cell J
    int fr1(int side) const { return (sy==0 && side<2) ? 0 : 1; }                    // the second fine face of a coarse face
                                                                                     // along a patch side (r+fr1): r itself
                                                                                     // on the -x/+x sides of a 2D grid
    int regrids;
    int regrids_skipped = 0;        // regrids with an unchanged layout (par.lazy)
    long cells_total;
    long plan_gen = 0;              // counts the builds of the fill plans (build_plans, the plans of the blocks)
    // profile of a run (REEF3D_AMR_PROFILE=1 prints it): time in the parts of the regrid [s] (0 the hierarchy before it,
    // 1 flags, tile maps, layout and the objects of the new patches, 2 their time-independent data, 3 the plans,
    // 4 their state, 5 the levels consistent again), patches made new and kept
    bool prof = false;
    double rgt[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
    long rg_fresh = 0, rg_kept = 0;
    long cells_local = 0;           // refined columns of the patches on this rank

    // rank boxes of level 0 (global cell indices), all ranks
    int O0i,O0j,NX0,NY0,GNX,GNY;
    vector<int> rbx0,rbx1,rby0,rby1;
    int bxlo(int l) const { return O0i<<l; }
    int bxhi(int l) const { return ((O0i+NX0)<<l)-1; }
    int bylo(int l) const { return O0j<<ysh(l); }
    int byhi(int l) const { return ((O0j+NY0)<<ysh(l))-1; }

    // flux matching entries per target grid (index id+1): local and remote
    vector<vector<reefamr_match>> match;
    vector<vector<reefamr_match>> rmatch;

    // ghost service per level: items are reefamr_fill descriptors of the cells served
    vector<reefamr_xplan> gplan;
    vector<vector<reefamr_fill>> gserve;        // [l]: served cells (kind 0/1/3)
    vector<vector<reefamr_fill*>> grecv;        // [l]: receive slot -> fill entry

    // patches of all ranks (built at every regrid, the same on every rank) and, per level and
    // global tile, the patches that overlap the tile; the table of the previous layout
    vector<reefamr_gpatch> GP, GPold;
    vector<vector<int>> gtoff, gtlist;          // [l]: per global tile the range gtoff[t]..gtoff[t+1]-1 of gtlist

    // block plans per level: on the rank of a patch the blocks whose parent is on another rank
    // ((id,k) pairs, in the order of the peers), on the rank of the parent the blocks it serves
    vector<reefamr_xplan> bup, bdn;
    vector<vector<int>> bloc;
    vector<vector<reefamr_block>> bsrv;
    vector<int> bnloc;                          // [l]: blocks of the local patches with a local parent

    // fine face records sent across partition edges, per level
    vector<reefamr_xplan> fplan;
    vector<vector<int>> fsend;                  // [l]: (patch, side, r) triplets
    vector<vector<int>> frecv;                  // [l]: target grid id+1 and index into rmatch, -1: skip

    // par.ring: the same coarse faces on the grids whose cells around the box hold them (local:
    // xmatch, other ranks: xrmatch through xfplan)
    vector<vector<reefamr_match>> xmatch, xrmatch;
    vector<reefamr_xplan> xfplan;
    vector<vector<int>> xfsend, xfrecv;

    // ---- semi-implicit free surface (reefamr_si.cpp): module hooks and data
    // the eta system of grid g (false: none)
    virtual bool rsi_rows_of(int, rsi_rows&) { return false; }
    // eta^{n+1} of the water level boundaries of every grid in their ghost cells (after each solve)
    virtual void rsi_bound() {}
    // f on grid g alone (g >= 0: a block or a patch, the MPI exchange of the ghostcell class off)
    virtual void rsi_run(int g, const std::function<void()> &f);
    struct rsi_g;
    vector<rsi_g*> rsg;             // the grids of the eta system
    //  the V-cycles of the restricted additive Schwarz preconditioner on a device (NHFLOW N 60, nhflow_device_mb): per
    //  level-0 grid g its rows (M, rebuild: changed since the last cycle), the residual rv on its own rows (0 elsewhere),
    //  z of all its cells; false: the CPU's V-cycles
    struct rsi_vjob { int g; lexer *q; const matrix2D *M; bool rebuild; const vec2D *rv; slice *z; };
    std::function<bool(std::vector<rsi_vjob>&)> rsi_vdev;
    //  the whole eta system of the level-0 grids on a device (NHFLOW N 60 1/2, nhflow_device_mb, without patches and
    //  G 57): A d = r over all grids to the reduction tol (single precision, the scalars on the device), rebuild: the
    //  rows changed since the last call. r on the own rows of every grid, d written there. Returns the iterations, -1
    //  if the device cannot (the host solves)
    struct rsi_kgrid { int g; lexer *q; const matrix2D *M; const vector<int> *own; slice *r; slice *d; };
    std::function<int(std::vector<rsi_kgrid>&,bool,double,int,double&)> rsi_kdev;
    long rsi_kfall = 0;             // the solves the host finished after the device
    vector<int> rsig;               // their ids: -1, lev[0], lev[1], ...
    int rsi_layout = -1;            // regrids at the setup
    ghostcell *rsipgc = nullptr;
    struct rsi_csi;
    rsi_csi *rsics = nullptr;       // G 57: the coarse space of the level-0 grids
    int rsics_n = 0;
    bool rsi_lev = false;           // patches in the system: the composite solve over the levels
    void rsi_setup();
    void rsi_free();
    void rsi_fillv(int v, bool all=true);       // Krylov vector v of all grids (all: the levels as well)
    void rsi_restrict(int tag, const std::function<slice&(int)> &F);
    double rsi_interp(int g, slice&, int, int, int, int);
    double rsi_interp(lexer*, slice&, int, int, int, int);
    vector<int> rsi_ix;                         // [g+1]: the position of grid g in rsg, -1 none
    void rsi_rows0(int x, int y);               // y = A x on the own rows of the level-0 grids (level-0 fill)
    void rsi_ras(int, int);
    bool rsi_ksolve(lexer*, double &bn, double &rn, int &iter);  // rsi_kdev: corrections until |r| <= N 44 |b|
    void rsi_grids_par(bool lev0, const std::function<void(rsi_g*)>&);   // the grids in threads (reefamr_si.cpp)
    // the rows of the grids (own or leaf) in pieces of a fixed size, in threads: f(grid, first, end) of the row list
    void rsi_rows_par(bool lev0, bool leaf, const std::function<void(rsi_g*,size_t,size_t)>&);
    // the 2x2 blocks of the level-l patches with their parent on this rank, in threads (one rank only: false with
    // several, the callers then use block_down / block_up): f(patch, id, block)
    bool rsi_blocks_par(int l, const std::function<void(reefamr_patch*,int,int)>&);
    // n jobs in threads
    void rsi_jobs_par(int n, const std::function<void(int)>&);
    void rsi_cs_build();
    void rsi_cs_correct(int, int);
    void rsi_pmg();                             // the patch multigrids of this pass
    void rsi_tiles();                           // REEF3D_SI_TILE: the tile multigrids of the level-0 grids of this pass
    int rsi_tile = -1, rsi_tile_ov = 2;         // the tile size (0: none), the overlap
    void rsi_prolong(int l, int v);
    void rsi_couple();                          // the coarse faces next to the patches: the mean fine coefficient
    vector<vector<double>> rsm_rec;             // [patch id]: nv values per box face, sides x-, x+, y-, y+
    vector<vector<double>> rsm_val;             // [grid id+1]: rmatch index * nv, the fine values from other ranks
    vector<vector<double>> rsm_xval;            // as rsm_val for xrmatch (par.ring)
    int rsm_nv = 0;

private:
    // ---- measured cost model of the placement (G 41 0, reefamr_load.cpp)
    //  The work of a rank per step: busy = a (x1 + wp x2 + ws x3), x1 the level-0 cells that are not
    //  solid (with the level-0 blocks of the rank), x2 the cells of its patches (EXT cells and
    //  layers), x3 the parent blocks it serves to patches on other ranks; busy the wall-clock time
    //  without the MPI calls and the regrids (amr_clock).  wp and ws are fitted over the ranks and the
    //  windows between the regrids (ridge towards the last weights).
    struct lsample { double y, x1, x2, x3; };
    std::deque<std::vector<lsample>> lwin;  // the last windows, the samples of all ranks
    bool lmeas = false;                     // G 41 0 with placement on several ranks
    double lwp = 1.0, lws = 0.0;            // patch cell, served parent block in level-0 cells
    double lmeasL = 1.0;                    // measured busy max/mean of the last window
    double lmu = 0.0;                       // G 44: weight of the patch phase in the placement
    int lfits = 0;
    bool lw_open = false, lw_first = true, force_place = false;
    double lw_t0 = 0.0, lw_m0 = 0.0, lw_r0 = 0.0, lw_rm0 = 0.0;
    int lw_c0 = 0;
    vector<double> lbase;                   // x1 of all ranks
    // G 40 1, 2 with the fixed model, one block: per level the cuts of the shares, the rank of every share and the
    // rectangles they were made for (level_shares, place_patches; the cuts and ranks are in the checkpoint)
    vector<vector<reefamr_cut>> ptree;
    vector<vector<int>> pshare;
    vector<vector<reefamr_trect>> prect;
    void level_shares(int, const vector<reefamr_trect>&, int, vector<reefamr_trect>&, vector<int>&);
    // restart (I 45): the tile maps of the checkpoint for the next regrid, the ranks of its patches kept
    vector<vector<unsigned char>> layoutM;
    bool keep_ranks = false;
    vector<reefamr_gpatch> GPckpt;          // the patch table of the checkpoint (keep_ranks)
    // load map (G 45): patch cells per level-0 column of the rank box, of the current layout and summed
    // over the steps; written as the work per step of every column for DIVEMesh (M 20 5, M 35 1)
    vector<double> lmap_cur, lmap_acc;
    long lmap_steps = 0;
    bool lmap_dirty = true;
    void lmap_layout(lexer*);
    void lmap_step(lexer*);
    void lmap_write(lexer*);
    void load_window(lexer*, bool);         // closes the window (true: a sample, the fit), opens the next
    void load_fit();
    void load_counts(lexer*, double&, double&, double&);   // x1, x2, x3 of this rank
    void load_base(lexer*);                 // lbase
    reefamr_patch* make_patch(lexer*, ghostcell*, int, int, int, int, int, int=0);
    void free_patch(reefamr_patch*);
    void build_lexer(lexer*, reefamr_patch&);
    void build_vertical(lexer*, reefamr_patch&);
    void build_flags(lexer*);
    void build_tiles();
    void build_gtable();
    void place_patches(lexer*, ghostcell*, vector<vector<unsigned char>>&, vector<reefamr_patch*>&, vector<char>&,
                       vector<reefamr_patch*>&, vector<vector<int>>&);
    // rects 2: the merged rectangles of every level in tiles (a0,a1,b0,b1), global; the tile maps grow by them
    void cluster_tiles(vector<vector<unsigned char>>&, const std::function<bool(int,int,int)>&);
    vector<vector<std::array<int,4>>> crect;
    long clu_tiles = 0, clu_merges = 0;     // tiles added and merges (profile)
    // body_whole: the box of every body per level, whole in one patch (tiles a0,a1,b0,b1; global).  body_now: of the current
    // layout, body_new: of this regrid; body_zone, body_hull: the zones and hulls; body_ok: the tiles that a level may refine
    std::array<int,4> nest_tiles(int, const std::array<int,4>&) const;
    bool body_tile(int, int, int, const std::function<bool(int,int,int)>&);
    void body_boxes_ini();
    void body_boxes(int, vector<unsigned char>&, const std::function<bool(int,int,int)>&);
    void body_rects(const vector<vector<unsigned char>>&);
    vector<vector<std::array<int,4>>> body_now, body_new, body_zone, body_hull;
    vector<vector<unsigned char>> body_ok;
    bool body_on = false, body_told = false;
    bool body_keep = false;                 // restart from a layout without the boxes: every patch whole
    // the rectangles of level l in the tile range [t0i,t1i] x [t0j,t1j]: clipped from crect (rects 2, body_whole) or tile_rects
    void level_rects(int, const vector<unsigned char>&, int, int, int, int, vector<std::array<int,4>>&);
    // rects 3: the same with the patches of the block (arg. 7) on this rank that stay (args 9, 10: initial, restart)
    void keep_rects(int, const vector<unsigned char>&, int, int, int, int, int, const vector<reefamr_patch*>&, bool, bool,
                    vector<std::array<int,4>>&);
    void build_plans(ghostcell*);

    vector<int> fl0;
    static const int FH = 8;
    int last_owner;

    // global tile maps per level (1 = refined), and the local tile -> patch map
    vector<vector<unsigned char>> gtile;
    vector<vector<unsigned char>> tage;     // regrids since a tile was last flagged (keep)
    vector<int> gtnx,gtny;
    vector<vector<int>> tmap;
    vector<int> tti0,ttj0,tnx,tny;

    // vertical refinement factor of each level over level 0
    vector<int> vfac;

    // no refinement: global level-0 cells, static and (dryband) at the current regrid
    vector<unsigned char> forbid0;
    vector<unsigned char> forbidd;

    // initial position of every body of the refinement zone
    vector<double> zx0, zy0;

    vector<double> fillv, blockv;

    // place 1: global level-0 nodes (index K+marge) and solid flags
    vector<double> gxn, gyn;
    vector<short> gfl0;
    double x0g(int) const;
    double y0g(int) const;
};

#endif
