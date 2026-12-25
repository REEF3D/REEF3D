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

#ifndef LAGOON_OUTPUT_H_
#define LAGOON_OUTPUT_H_

// LAGOON store output of a solver's VTU volume (P 18; FNPF and NHFLOW σ-grids, CFD
// Cartesian grids): every rank takes the arrays
// of its VTU piece, as the printer has just put them together, and writes them to
// its block of ./REEF3D_<SOLVER>.lagoon (see lagoon_store.h). The VTU points are
// columns of knoz+1 σ-levels, written x fastest, then y, then the level, which is
// exactly the store's block layout. On a curvilinear grid (G 50; NHFLOW, SFLOW) the
// output also has xc and yc, where every grid point lies (lexer::curv_node); so have
// the free surface and bed (lagoon_surface).

#include"lagoon_store.h"
#include"increment.h"
#include<atomic>
#include<string>
#include<thread>
#include<utility>
#include<vector>

class lexer;
class ghostcell;

// how long the store's outputs took: writing them (in the background) and waiting
// for them (the solver, at the next output); reported at the end of the run
struct lagoon_timing
{
    int outputs = 0;
    int threads = 1;
    double writing = 0.0;
    double waited = 0.0;

    // the threads that compress a rank's chunks: the cores of its node that its
    // ranks leave free, shared among them (at least 1, at most 8)
    static int compress_threads(ghostcell*);

    // rank 0 prints the slowest rank's times (all ranks call it)
    void report(lexer*, ghostcell*, const std::string &what);
};

class lagoon_output : public increment
{
public:
    lagoon_output(lexer*, ghostcell*, const char *solver);

    // one output of this rank's VTU piece: buffer holds the whole piece, its XML
    // header (point arrays, their offsets) before data_start, the appended data after
    // The arrays are copied and compressed and written by a thread of this rank
    // while the solver goes on; an output is counted (its time committed) as soon
    // as every rank has written it (poll_all, every iteration), at the latest at the
    // next output or at finish().
    void vtu_piece(lexer*, ghostcell*, const std::vector<char> &buffer, size_t data_start, int num);

    // one output of a σ-volume the solver makes itself, not a VTU piece (the FNPF
    // two-layer model, A 450, with its own vertical grid): levels holds the nominal σ
    // of its nz levels (0 at the bed, 1 at the surface), z the height of every point
    // and fields the arrays, nz*ny*nx points each (x fastest, then y, then the level,
    // the components of a point together). The level heights go in as z_offset.
    // Taken over (moved), written in the background as vtu_piece.
    void sigma_piece(lexer*, ghostcell*, const std::vector<double> &levels, std::vector<float> &z,
                     std::vector<std::pair<lagoon_store::variable, std::vector<float> > > &fields,
                     int num, const std::string &source);

    // the end of the run: wait for the last output and count it
    void finish(lexer*, ghostcell*);

    // the end of the run (all ranks; the drivers at the end of their loop, the
    // printers' print_stop): finish every volume, free surface and bed of the store
    static void finish_all(lexer*, ghostcell*);

    // every rank, every iteration (the drivers, after the printers): the outputs
    // every rank has finished writing are counted, volume and surfaces, so the store
    // has an output (the first, iteration 0, too) a few iterations after it was
    // made, not only at the next output. One reduction while an output is pending.
    static void poll_all(lexer*, ghostcell*);

    // P 18 1: the VTU files are left out (P 18 2: written as well)
    static bool vtu_files(lexer*);


    // set when any LAGOON output of this run gave up (on every rank alike): from then
    // on the VTU/VTP files are written again, also with P 18 1
    static inline bool failed = false;

private:
    std::string solver;
    lagoon_store store;
    bool ready;
    bool usable;
    bool cartesian;  // CFD: levels at fixed heights
    bool moving;     // a moving tank (B 181 - B 183, B 192): a rigid motion with every output
    int t;
    int nx, ny, nz;
    int rank;
    std::vector<double> sigma;

    // levels: the σ-levels of a volume of its own (sigma_piece), else those of p->ZN
    bool start(lexer*, ghostcell*, const std::vector<lagoon_store::variable> &fields,
               const std::vector<double> *levels=nullptr, const std::string &source="");

    // the output being written in the background
    struct job
    {
        int t = -1;
        int num = 0;
        double time = 0.0;
        long long iteration = 0;
        std::vector<float> z;  // σ-grids: heights of the points, levels outermost
        double translation[3] = {0.0, 0.0, 0.0}, rotation[4] = {1.0, 0.0, 0.0, 0.0};  // a moving tank
        std::vector<std::pair<std::string, std::vector<float> > > fields;
        bool ok = true;
    };
    job pending;
    std::thread worker;
    std::atomic<bool> written{true};  // the worker is done with the pending output
    lagoon_timing timing;
    bool finished = false;

    void write_job(job *j);
    bool settle(lexer*, ghostcell*);  // wait for the pending output, count it if all ranks wrote it
    bool waiting() const;  // an output is pending (the same on every rank)
    static std::vector<lagoon_output*> &all();
};

// LAGOON store output of a solver's free surface or bed VTP (P 18; FNPF, NHFLOW, SFLOW,
// CFD topography): each rank's piece, just written, goes into its block of the output
// "free_surface" or "bed" (grid "surface": the point heights z and the point arrays).
// The VTP points are the grid nodes, x outermost (TPSLICELOOP); the store's blocks
// have x fastest. As for the volume, a thread of each rank writes its block while
// the solver goes on; at the next LAGOON output of any stream (or finish_all), once
// every rank has written it, rank 0 counts the output.
class lagoon_surface
{
public:
    lagoon_surface(lexer*, ghostcell*, const char *solver, const char *output, const char *source);

    // after a rank's VTP piece of an output was written to file (all ranks call it):
    // into the store with P 18; with P 18 1 the file is removed again once every
    // rank has the output in the store
    static void piece_written(lexer*, ghostcell*, lagoon_surface *&writer, const char *solver,
                              const char *output, const char *source, const char *file, int num);

    // a rank's VTP piece of an output made in memory (all ranks call it): written to the file
    // where files are wanted (P 18 0 and 2, or once the store has failed), into the store with
    // P 18 - with P 18 1 straight from memory, no file is written and read back
    static void piece(lexer*, ghostcell*, lagoon_surface *&writer, const char *solver,
                      const char *output, const char *source, const char *file, int num, std::string &buffer);

    // the piece goes into the background writer (moved from buffer) or, if the store cannot
    // take it, stays in buffer
    void vtp_piece(lexer*, ghostcell*, std::string &buffer, int num, const std::string &file);

    // every rank, at each LAGOON output (volume or surface): the surfaces' outputs
    // written so far are counted, so a surface written once (the bed) is counted
    // soon after the start, not only at the end of the run
    static void settle_all(lexer*, ghostcell*);

    // the end of the run (all ranks, from lagoon_output::finish_all): wait for the
    // last output of every surface and count it
    static void finish_all(lexer*, ghostcell*);

    // every rank (from lagoon_output::poll_all): the surfaces' outputs that every
    // rank has written are counted
    static void poll_all(lexer*, ghostcell*);

private:
    std::string solver, output, source;
    lagoon_store store;
    bool ready, usable;
    int t, nx, ny, rank;

    bool start(lexer*, ghostcell*, const std::vector<lagoon_store::variable> &fields);

    // the output being written in the background: the piece as read from file
    struct job
    {
        int t = -1;
        int num = 0;
        double time = 0.0;
        long long iteration = 0;
        std::string file;    // the VTP piece, removed once the output is counted (P 18 1)
        std::string buffer;
        size_t data = 0;  // where the appended data start, after the '_'
        long long points = -1;
        std::vector<lagoon_store::vtu_array> parsed;
        bool ok = true;
    };
    job pending;
    std::thread worker;
    std::atomic<bool> written{true};  // the worker is done with the pending output
    lagoon_timing timing;
    bool finished = false;

    void write_job(job *j);
    bool settle(lexer*, ghostcell*);
    bool waiting() const;
    static std::vector<lagoon_surface*> &all();
};

// LAGOON store output of an AMR solver's free surface (P 18; FNPF, NHFLOW, SFLOW with
// G 1): the grids of every rank (its level 0 and its patches, as its .vtr files have
// them) are gathered on rank 0, which writes them to the AMR set <solver>_amr of
// ./REEF3D_<SOLVER>.lagoon (lagoon_store.h, lagoon_amr): level 0 of all ranks first,
// then the patches, rank by rank, as the .vtm lists them.
class lagoon_amr_output
{
public:
    // solver: "FNPF", "NHFLOW", "SFLOW", "SEASTATE", "CFD"; fields: the cell fields of every grid, in order.
    // what: the set <solver>_<what>, its role in LAGOON; folder: where its files go (REEF3D_<SOLVER>_AMR when
    // empty); latest: the set holds the newest output alone (lagoon_amr)
    lagoon_amr_output(const char *solver, const std::vector<lagoon_amr::field> &fields, const char *what="amr",
                      const char *folder="", bool latest=false);

    // every rank, at every AMR output, with its grids. True on every rank when the output
    // is in the store; false (on every rank) when the .vtr and .vtm files are needed
    // instead: from then on nothing more goes to the store.
    bool write(lexer*, ghostcell*, const std::vector<lagoon_amr::grid> &grids, int printcount);

    // with P 18 1, an output in the store has no .vtr and .vtm files
    static bool files_needed(lexer*, bool stored);

private:
    std::string solver, what, folder;
    std::vector<lagoon_amr::field> fields;
    bool latest;
    lagoon_amr *writer;
    bool usable;
};

#endif
