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

#ifndef PIC_F_AMR_H_
#define PIC_F_AMR_H_

#include"pic.h"
#include"increment.h"
#include<fstream>
#include<functional>
#include<unordered_map>
#include<vector>

class pic_f;
class cfd_amr;
class reini;
class ioflow;
class field;
class lexer;
class fdm;
class ghostcell;
struct r3patch;
struct pic_data;

// The PIC particles with the mesh refinement (G 1 > 0, cfd_amr): single phase, F 81 1, with one time step
// for all levels (G 7 0) and the particles in the stages of SSP-RK3 (N 40 3, F 76 1)
// or once per step with the projected velocity (N 40 5).
//
// Every grid (level 0 of this rank, each patch) has its own pic_f with the particles in its leaf cells,
// the cells that no finer patch covers. A particle stands for the water of its seeding (pic_data::vol),
// F 83^dim of them per cell of its level:
//  - a particle that enters a finer patch splits into 2 per direction, each with its part of the water, the
//    velocity from the gradients of APIC and the same gradients; the seeding of a level splits into that of
//    the next one,
//  - one that leaves a patch stays as small as it is: as long as it is within 4 cells of the coarser level of the
//    patch it may come back. Further away, and deeper than a cell under the surface, the small particles of a
//    sub-cell (2 per direction from an undisturbed patch) merge into one, with their water, their centre of
//    mass and their momentum, at every redistribution (F 78).
// The kernel sums (phi, the density), the velocities of the faces and the redistribution of a grid take the
// particles within 4 cells around it from the others (ghosts), those of a coarser level split. All of them go
// with the volumes of the particles, so particles of two sizes next to each other count right.
//
// The fields go level by level as those of the level set (cfd_amr::step_comp): phi of a grid in its leaf
// cells from the particles, restricted onto the cells under the patches, the signed distance with the cells
// around a patch from the coarser level; the velocity of the water extended into the air with the faces
// around a patch from the coarser level after its extension (and its siblings after every layer); the volume of
// the water by the composite Poisson solve of the projection (cfd_amr::pr_project), so the displacement of
// the particles is free of jumps at the patch edges.
// The relaxation zones of the waves stay on level 0.

class pic_f_amr : public pic, public increment
{
public:
    pic_f_amr(pic_f *base, reini*, ioflow*);
    virtual ~pic_f_amr();

    void ini(lexer*, fdm*, ghostcell*) override;
    void refinement(lexer*, fdm*, ghostcell*, cfd_amr*) override;
    void start(lexer*, fdm*, ghostcell*) override;
    void step_begin(lexer*, fdm*, ghostcell*) override;
    void pockets(lexer*, fdm*, ghostcell*) override;
    bool flip() const override { return true; }
    bool singlephase() const override { return true; }
    void stage_convection(lexer*, int, double, field&) override;
    void ckpt_state(lexer*, std::vector<double>&, std::vector<double>&) override;
    bool ckpt_restore(lexer*, fdm*, ghostcell*, const std::vector<double>&, const std::vector<std::vector<double> >&, bool) override;

    // called by cfd_amr::step_comp, pr_project, free_patch
    void stage(int s);          // the particles before the stages 1, 2 and to the end of the step (3), as pic_f::stage
    void air(int s);            // the velocity of the water extended into the air after the projection of stage s
    void drop(r3patch*);        // the patch goes (regrid): its particles are kept and placed anew
    void ckpt_grids();          // a restart: the patches of the checkpoint are there, their fields not yet (cfd_amr::ckpt_read)

    static const char* why(lexer*);     // what the run needs for F 81 with G 1 (nullptr: covered)

private:
    typedef std::function<field&(int,int)> vfield;      // of grid and component

    pic_f& F(int g);
    template<class T> void each(T &&f);
    template<class T> void level(int l, T &&f);
    void bc(int g, field&, int c);

    void sync_grids();          // the objects of the patches there are now, the tables
    void tables();

    // the particles
    void ghosts(bool vel);
    void rehome(bool all);
    void still_level();
    int parent(int g, int l, const int *c) const;
    void field_at(int g, const double *x, double *v, double *b);
    void merge();
    void place(const pic_data&, int depth, std::vector<std::vector<pic_data> >&, std::vector<std::vector<double> >&, const double*);
    void children(const pic_data&, std::vector<pic_data>&, const double*);
    const double* layer(int g, const int *c, const pic_data&, double *h);
    bool leaf(double x, double y, double z, int &l, int *I) const;
    double volref(int l, const int *I) const;   // the water of a particle of level l in cell I

    // the fields
    void velocity(const vfield &src, const vfield &dst, bool walls);
    void sync(const vfield &v, bool wall);
    void siblings(int l, const vfield &v);
    void phi(bool stage);
    void restrict_phi();
    void water();
    void column_momentum();
    void count_lost();
    void redistribute();
    void volume();
    void wall_velocity(int l);

    pic_f *g0;
    reini *preini;
    ioflow *pflow;
    cfd_amr *pamr = nullptr;
    lexer *p0 = nullptr;
    fdm *a0 = nullptr;
    ghostcell *pgc0 = nullptr;
    std::unordered_map<r3patch*,pic_f*> gp;
    std::vector<pic_data> pool;         // the particles of the patches that went

    // the grids a particle in a cell of grid g is a ghost of: per cell of g a list (ghead, gnext, gdest);
    // a grid: rank r (level 0) or nranks + the global patch
    struct gtable
    {
        std::vector<int> head, next, dest;
        std::vector<char> over;         // periodic sides: the image of the grid the particle is near, 0 itself, else 1 + (sx+1)*3 + sy+1
        std::vector<char> cov;          // the cell is covered by a finer patch
        std::vector<char> edge;         // a finer patch within 4 cells
        std::vector<char> rim;          // within 2 cells of an edge to the coarser or the finer level
    };
    std::vector<gtable> tab;
    std::vector<int> sib;               // per level: 1 when patches of it lie next to each other (over all ranks)
    int dim = 2;
    double idnext = 0.0;
    int idstep = 1;
    long long nsplit = 0, nmerge = 0;

    // REEF3D_CFD_PIC/REEF3D-CFD-PIC-AMR-Log.dat, every P 12 steps
    void log();
    std::ofstream logout;
};

#endif
