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

#include"lagoon_output.h"
#include"output_folder.h"
#include"lagoon_nets.h"
#include"lagoon_membranes.h"
#include"lexer.h"
#include"ghostcell.h"
#include"runlog.h"
#include<algorithm>
#include<cctype>
#include<chrono>
#include<cmath>
#include<cstdio>
#include<cstdlib>
#include<cstring>
#include<fstream>
#include<iomanip>
#include<iostream>
#include<iterator>
#include<limits>
#include<sstream>
#include<stdexcept>
#include<sys/stat.h>

#ifndef LAGOON_GATHER_PIECE
#define LAGOON_GATHER_PIECE (size_t(1)<<26)     // values of a message of the AMR grids (512 MB)
#endif

namespace
{
std::string store_path(const char *solver)
{
    return std::string("./REEF3D_") + solver + ".lagoon";
}

// rank 0, once an output is counted in the store: into the run log (stream
// "lagoon_<output>"; group: where in the store, "volume", "free_surface", "bed",
// "amr/<solver>_amr"), so the run log lists the outputs also when no file is written
void log_stored(lexer *p, const std::string &output, const std::string &group, const std::string &solver,
                int num, double time, long long iteration, int pieces)
{
    if(p->mpirank!=0 || !p->plog)
        return;
    const std::string path = store_path(solver.c_str());
    // (an AMR set: <solver>_<role>)
    const std::string role = group.rfind("amr/", 0)==0 ? output.substr(output.find('_')+1) : output;
    p->plog->stored(p, num, time, iteration, ("lagoon_" + output).c_str(), role.c_str(),
                    path.c_str(), group.c_str(), pieces);
}

// the run log's run record for a store's root, or "" without a run log
std::string run_record(lexer *p)
{
    if(!p->plog)
        return "";
    return "{\"type\": \"run\", \"run\": " + lagoon_store::json_string(p->plog->id()) + "}";
}

double seconds_since(std::chrono::steady_clock::time_point start)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

// a moving tank (B 181 - B 183: the accelerations' motion in x, y, z; B 192: the rotation about an axis along y): the
// points of the VTU volume move with it (vtu3D::structureWrite: CFD all of it, FNPF the rotation; NHFLOW's do not, nor
// the points of the surfaces). The store keeps the grid at rest and the motion of every output (SPEC 2.4)
bool grid_moves(lexer *p, const std::string &solver)
{
    if(solver=="CFD")
        return p->B192==1 || p->B181_1!=0.0 || p->B182_1!=0.0 || p->B183_1!=0.0;
    return solver=="FNPF" && p->B192==1;
}

// the motion at the time of the output: x = R x0 + c; the angle about the y axis (from x towards z) is returned.
// The phases B 181 - B 183 are in degrees, as in ioflow_gravity
double grid_motion(lexer *p, const std::string &solver, double c[3], double q[4])
{
    double angle = 0.0;
    if(p->B192==1 && p->simtime>=p->B194_s && p->simtime<=p->B194_e)
        angle = (solver=="CFD" && p->B192_2==0.0) ? p->tank_rot[1][0] : p->B192_1*(PI/180.0)*std::sin(2.0*PI*p->B192_2*p->simtime);
    const double x0 = p->B192_3, z0 = p->B192_4;
    c[0] = x0 - (x0*std::cos(angle) - z0*std::sin(angle));
    c[1] = 0.0;
    c[2] = z0 - (x0*std::sin(angle) + z0*std::cos(angle));
    if(solver=="CFD")
    {
        c[0] += p->B181_1*std::sin((2.0*PI*p->B181_2)*p->simtime + p->B181_3*(PI/180.0));
        c[1] += p->B182_1*std::sin((2.0*PI*p->B182_2)*p->simtime + p->B182_3*(PI/180.0));
        c[2] += p->B183_1*std::sin((2.0*PI*p->B183_2)*p->simtime + p->B183_3*(PI/180.0));
    }
    const double R[9] = {std::cos(angle), 0.0, -std::sin(angle), 0.0, 1.0, 0.0, std::sin(angle), 0.0, std::cos(angle)};
    lagoon_bodies::quaternion(R, q);
    return angle;
}

// the global grid lines: each rank gives its own, an elementwise maximum joins them
void grid_lines(lexer *p, ghostcell *pgc, std::vector<double> &x, std::vector<double> &y)
{
    const int gnx = p->gknox + 1;
    const int gny = p->gknoy + 1;
    x.assign(gnx, -1.0e300);
    y.assign(gny, -1.0e300);
    const int marge = increment::marge;  // for IP1, JP1
    int i,j;
    for(i=-1; i<p->knox; ++i)
        x[p->origin_i + i + 1] = p->XN[IP1];
    for(j=-1; j<p->knoy; ++j)
        y[p->origin_j + j + 1] = p->YN[JP1];
    pgc->globalmax(x.data(), gnx);
    pgc->globalmax(y.data(), gny);
}

// a curvilinear grid (G 50): the x and y of every grid point, x fastest, as the VTU
// and VTP points have them (lexer::curv_node: every rank has the global nodes); false
// for a rectilinear grid
bool curvilinear_nodes(lexer *p, std::vector<double> &xc, std::vector<double> &yc)
{
    if(p->geo_curv!=1)
        return false;
    const int gnx = p->gknox + 1;
    const int gny = p->gknoy + 1;
    xc.assign(size_t(gnx)*gny, 0.0);
    yc.assign(size_t(gnx)*gny, 0.0);
    double z;
    for(int L=0; L<gny; ++L)
        for(int K=0; K<gnx; ++K)
            p->curv_node(K, L, xc[size_t(L)*gnx + K], yc[size_t(L)*gnx + K], z);
    return true;
}
}

// ======================================================================== timing
int lagoon_timing::compress_threads(ghostcell *pgc)
{
    static int threads = 0;  // the same for every output of the run
    if(threads==0)
    {
        MPI_Comm node;
        MPI_Comm_split_type(pgc->mpi_comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
        int ranks = 1;
        MPI_Comm_size(node, &ranks);
        MPI_Comm_free(&node);
        const int cores = int(std::thread::hardware_concurrency());
        // each rank goes on computing on its own core while its output is written
        threads = std::max(1, std::min(8, cores/std::max(ranks,1) - 1));
    }
    return threads;
}

void lagoon_timing::report(lexer *p, ghostcell *pgc, const std::string &what)
{
    const double slowest = pgc->globalmax(outputs>0 ? writing/outputs : 0.0);
    const double wait = pgc->globalmax(waited);
    if(p->mpirank==0 && outputs>0)
        std::cout<<"LAGOON "<<what<<": "<<outputs<<(outputs==1 ? " output, " : " outputs, ")<<std::fixed<<std::setprecision(3)<<slowest
                 <<" s each to write ("<<threads<<(threads==1 ? " thread" : " threads")<<" per rank, while the solver goes on), the solver waited "
                 <<std::setprecision(2)<<wait<<" s for them"<<std::defaultfloat<<std::endl;
}

lagoon_output::lagoon_output(lexer *p, ghostcell *pgc, const char *solver_)
    : solver(solver_), store(store_path(solver_)), ready(false), usable(true), cartesian(false), moving(false), t(0), nx(0), ny(0), nz(0), rank(p->mpirank)
{
    // a store holds one run: the store of an earlier run in this folder is moved aside
    if(p->mpirank==0)
        store.begin_run(solver, run_record(p));
    timing.threads = lagoon_timing::compress_threads(pgc);
    store.set_threads(timing.threads);
    all().push_back(this);
    MPI_Barrier(pgc->mpi_comm);
}

std::vector<lagoon_output*> &lagoon_output::all()
{
    static std::vector<lagoon_output*> writers;  // made on every rank alike
    return writers;
}

void lagoon_output::finish_all(lexer *p, ghostcell *pgc)
{
    lagoon_nets::finish(p);  // the nets' and mooring lines' last output (rank 0)
    lagoon_moorings::finish(p);
    lagoon_membranes::finish(p);  // the membranes' last output (rank 0)
    for(lagoon_output *writer : all())
        writer->finish(p, pgc);
    lagoon_surface::finish_all(p, pgc);
}

bool lagoon_output::vtu_files(lexer *p)
{
    return p->P18!=1 || failed;
}

bool lagoon_output::start(lexer *p, ghostcell *pgc, const std::vector<lagoon_store::variable> &fields,
                          const std::vector<double> *given, const std::string &given_source)
{
    nx = p->knox + 1;
    ny = p->knoy + 1;
    nz = given ? int(given->size()) : p->knoz + 1;
    std::vector<double> x, y;
    grid_lines(p, pgc, x, y);
    int k;
    moving = !given && grid_moves(p, solver);

    // FNPF and NHFLOW: σ-levels, the same in every rank; CFD: Cartesian levels at
    // fixed heights, the grid split in z as well
    cartesian = solver=="CFD";
    std::vector<double> levels;
    if(cartesian)
    {
        levels.assign(p->gknoz + 1, -1.0e300);
        for(k=-1; k<p->knoz; ++k)
            levels[p->origin_k + k + 1] = p->ZN[KP1];
        pgc->globalmax(levels.data(), int(levels.size()));
    }
    else if(given)
    {
        sigma = *given;
        levels = sigma;
    }
    else
    {
        sigma.resize(nz);
        for(k=-1; k<p->knoz; ++k)
            sigma[k+1] = p->ZN[KP1];
        levels = sigma;
    }

    if(p->mpirank==0)
    {
        std::vector<double> xc, yc;
        const bool curvilinear = curvilinear_nodes(p, xc, yc);
        store.create_output("volume", cartesian ? "cartesian" : "sigma", x, y, levels, fields,
                            p->M10>0 ? p->M10 : 1,
                            given_source.empty() ? std::string("REEF3D_") + solver + "_VTU" : given_source,
                            curvilinear ? &xc : nullptr, curvilinear ? &yc : nullptr, moving);
    }
    store.create_block("volume", p->mpirank, p->origin_i, p->origin_j, nx, ny, nz, fields, p->mpirank,
                       cartesian, cartesian ? p->origin_k : 0);
    MPI_Barrier(pgc->mpi_comm);
    return true;
}

void lagoon_output::write_job(job *j)
{
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    try
    {
        if(!j->z.empty())  // σ-grids: the heights of the levels in every column
        {
            const size_t column = size_t(nx)*ny;
            std::vector<float> offsets;
            lagoon_store::level_offsets(j->z.data(), nz, int(column), sigma, offsets);
            store.write("volume", rank, j->t, "z_bed", &j->z[0]);
            store.write("volume", rank, j->t, "z_surface", &j->z[(nz-1)*column]);
            store.write("volume", rank, j->t, "z_offset", offsets.data());
        }
        for(const std::pair<std::string, std::vector<float> > &f : j->fields)
            store.write("volume", rank, j->t, f.first, f.second.data());
    }
    catch(std::exception &error)
    {
        std::cout<<"LAGOON rank "<<rank<<": "<<error.what()<<std::endl;
        j->ok = false;
    }
    timing.writing += seconds_since(start);
    ++timing.outputs;
    written = true;
}

bool lagoon_output::settle(lexer *p, ghostcell *pgc)
{
    if(pending.t<0)
        return true;
    if(worker.joinable())
    {
        const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
        worker.join();
        timing.waited += seconds_since(start);
    }
    // every block has the output (also a barrier): only then is it counted
    if(pgc->globalmax(pending.ok ? 0.0 : 1.0) > 0.0)
    {
        if(p->mpirank==0)
            std::cout<<"LAGOON: a rank could not write its block; no more LAGOON output"<<std::endl;
        usable = false;
        failed = true;
        pending = job();
        return false;
    }
    if(p->mpirank==0)
    {
        if(moving)
            store.write_motion("volume", pending.t, pending.translation, pending.rotation);
        store.commit("volume", pending.t, pending.time, pending.num);
        log_stored(p, "volume", "volume", solver, pending.num, pending.time, pending.iteration, p->M10);
    }
    pending = job();
    return true;
}

bool lagoon_output::waiting() const
{
    return usable && !finished && pending.t>=0;
}

void lagoon_output::poll_all(lexer *p, ghostcell *pgc)
{
    if(p->P18<=0)
        return;
    // an output pending on this rank is pending on every rank (outputs are made by
    // all ranks alike): then one reduction says whether every rank has written it
    bool any = false, done = true;
    for(lagoon_output *writer : all())
        if(writer->waiting())
        {
            any = true;
            done = done && writer->written.load();
        }
    if(any && pgc->globalmax(done ? 0.0 : 1.0) <= 0.0)
        for(lagoon_output *writer : all())
            if(writer->waiting())
                writer->settle(p, pgc);
    lagoon_surface::poll_all(p, pgc);
}

void lagoon_output::finish(lexer *p, ghostcell *pgc)
{
    if(finished)
        return;
    finished = true;
    if(usable)
        settle(p, pgc);
    if(ready)
        timing.report(p, pgc, "volume");
}

void lagoon_output::vtu_piece(lexer *p, ghostcell *pgc, const std::vector<char> &buffer, size_t data_start, int num)
{
    lagoon_surface::settle_all(p, pgc);  // a surface written once (the bed) is counted now
    if(!usable)
        return;
    std::vector<lagoon_store::vtu_array> parsed;
    long long points_offset = -1;
    const bool readable = lagoon_store::parse_vtu_header(std::string(buffer.data(), data_start), parsed, points_offset);
    std::vector<lagoon_store::variable> fields;
    for(const lagoon_store::vtu_array &a : parsed)
        fields.push_back(a.var);
    if(!ready)
    {
        usable = start(p, pgc, fields);
        if(!usable)
            failed = true;
        ready = true;
        if(!usable)
            return;
    }
    // the previous output: written by every rank?
    if(!settle(p, pgc))
        return;

    // copy what this output needs, then write it in the background
    const size_t n = size_t(nx)*ny*nz;
    pending.t = t;
    pending.num = num;
    pending.time = p->simtime;
    pending.iteration = p->count;
    pending.ok = readable && size_t(p->pointnum)==n;
    const double angle = moving ? grid_motion(p, solver, pending.translation, pending.rotation) : 0.0;
    if(pending.ok)
    {
        if(!cartesian)
        {
            const float *points = reinterpret_cast<const float*>(&buffer[data_start + points_offset + sizeof(int)]);
            pending.z.resize(n);
            for(size_t q=0; q<n; ++q)
                pending.z[q] = points[3*q+2];
            if(moving)  // the heights in the tank: the rotation of the points taken back
            {
                const double x0 = p->B192_3, z0 = p->B192_4;
                for(size_t q=0; q<n; ++q)
                    pending.z[q] = float(z0 + (points[3*q+2]-z0)*std::cos(angle) - (points[3*q]-x0)*std::sin(angle));
            }
        }
        for(const lagoon_store::vtu_array &a : parsed)
        {
            const float *values = reinterpret_cast<const float*>(&buffer[data_start + a.offset + sizeof(int)]);
            pending.fields.emplace_back(a.var.name, std::vector<float>(values, values + n*a.var.components));
        }
        written = false;
        worker = std::thread(&lagoon_output::write_job, this, &pending);
    }
    ++t;
}

void lagoon_output::sigma_piece(lexer *p, ghostcell *pgc, const std::vector<double> &levels, std::vector<float> &z,
                                std::vector<std::pair<lagoon_store::variable, std::vector<float> > > &fields,
                                int num, const std::string &source)
{
    lagoon_surface::settle_all(p, pgc);  // a surface written once (the bed) is counted now
    if(!usable)
        return;
    std::vector<lagoon_store::variable> vars;
    for(const std::pair<lagoon_store::variable, std::vector<float> > &f : fields)
        vars.push_back(f.first);
    if(!ready)
    {
        usable = start(p, pgc, vars, &levels, source);
        if(!usable)
            failed = true;
        ready = true;
        if(!usable)
            return;
    }
    // the previous output: written by every rank?
    if(!settle(p, pgc))
        return;

    const size_t n = size_t(nx)*ny*nz;
    pending.t = t;
    pending.num = num;
    pending.time = p->simtime;
    pending.iteration = p->count;
    pending.ok = int(levels.size())==nz && z.size()==n;
    for(const std::pair<lagoon_store::variable, std::vector<float> > &f : fields)
        pending.ok = pending.ok && f.second.size()==n*size_t(f.first.components);
    if(pending.ok)
    {
        pending.z = std::move(z);
        for(std::pair<lagoon_store::variable, std::vector<float> > &f : fields)
            pending.fields.emplace_back(f.first.name, std::move(f.second));
        written = false;
        worker = std::thread(&lagoon_output::write_job, this, &pending);
    }
    ++t;
}

// ======================================================================== surfaces
lagoon_surface::lagoon_surface(lexer *p, ghostcell *pgc, const char *solver_, const char *output_, const char *source_)
    : solver(solver_), output(output_), source(source_), store(store_path(solver_)),
      ready(false), usable(true), t(0), nx(0), ny(0), rank(p->mpirank)
{
    timing.threads = lagoon_timing::compress_threads(pgc);
    store.set_threads(timing.threads);
    all().push_back(this);
}

std::vector<lagoon_surface*> &lagoon_surface::all()
{
    static std::vector<lagoon_surface*> writers;  // made on every rank alike
    return writers;
}

void lagoon_surface::piece_written(lexer *p, ghostcell *pgc, lagoon_surface *&writer, const char *solver,
                                   const char *output, const char *source, const char *file, int num)
{
    if(p->P18<=0)
        return;
    settle_all(p, pgc);  // the outputs before this one, also of the other surfaces (the bed)
    if(writer==nullptr)
        writer = new lagoon_surface(p, pgc, solver, output, source);
    std::ifstream in(file, std::ios::binary);
    std::stringstream text;
    text << in.rdbuf();
    in.close();
    std::string buffer = text.str();
    writer->vtp_piece(p, pgc, buffer, num, file);
}

namespace
{
bool write_piece_file(const char *file, const std::string &buffer)
{
    std::ofstream out(file, std::ios::binary);
    out.write(buffer.data(), std::streamsize(buffer.size()));
    return bool(out);
}
}

void lagoon_surface::piece(lexer *p, ghostcell *pgc, lagoon_surface *&writer, const char *solver,
                           const char *output, const char *source, const char *file, int num, std::string &buffer)
{
    const bool files = lagoon_output::vtu_files(p);
    if(files)
    {
        output_folder_of(file);  // the folder with the first file
        write_piece_file(file, buffer);
    }
    if(p->P18<=0)
        return;
    settle_all(p, pgc);  // the outputs before this one, also of the other surfaces (the bed)
    if(writer==nullptr)
        writer = new lagoon_surface(p, pgc, solver, output, source);
    // (no file to remove once the store has the output when none was written)
    writer->vtp_piece(p, pgc, buffer, num, files ? std::string(file) : std::string());
    // the store did not take it (it cannot read the piece, or a rank failed before): the file after all
    if(!files && !buffer.empty())
    {
        output_folder_of(file);
        write_piece_file(file, buffer);
    }
}

void lagoon_surface::settle_all(lexer *p, ghostcell *pgc)
{
    // not an output of this iteration (the free surface just before the volume): it
    // goes on being written while the solver computes
    for(lagoon_surface *writer : all())
        if(writer->usable && !writer->finished && writer->pending.t>=0 && writer->pending.iteration<p->count)
            writer->settle(p, pgc);
}

bool lagoon_surface::waiting() const
{
    return usable && !finished && pending.t>=0;
}

void lagoon_surface::poll_all(lexer *p, ghostcell *pgc)
{
    bool any = false, done = true;
    for(lagoon_surface *writer : all())
        if(writer->waiting())
        {
            any = true;
            done = done && writer->written.load();
        }
    if(any && pgc->globalmax(done ? 0.0 : 1.0) <= 0.0)
        for(lagoon_surface *writer : all())
            if(writer->waiting())
                writer->settle(p, pgc);
}

void lagoon_surface::finish_all(lexer *p, ghostcell *pgc)
{
    for(lagoon_surface *writer : all())
    {
        if(writer->finished)
            continue;
        writer->finished = true;
        if(writer->usable)
            writer->settle(p, pgc);
        if(writer->ready)
            writer->timing.report(p, pgc, writer->output);
    }
}

bool lagoon_surface::start(lexer *p, ghostcell *pgc, const std::vector<lagoon_store::variable> &fields)
{
    nx = p->knox + 1;
    ny = p->knoy + 1;
    std::vector<double> x, y;
    grid_lines(p, pgc, x, y);
    if(p->mpirank==0)
    {
        store.begin_run(solver, run_record(p));  // a new run: a new store (the volume's, if any)
        std::vector<double> xc, yc;
        const bool curvilinear = curvilinear_nodes(p, xc, yc);
        store.create_output(output, "surface", x, y, std::vector<double>(), fields, p->M10>0 ? p->M10 : 1, source,
                            curvilinear ? &xc : nullptr, curvilinear ? &yc : nullptr);
    }
    MPI_Barrier(pgc->mpi_comm);
    store.create_block(output, p->mpirank, p->origin_i, p->origin_j, nx, ny, 1, fields, p->mpirank);
    MPI_Barrier(pgc->mpi_comm);
    return true;
}

void lagoon_surface::vtp_piece(lexer *p, ghostcell *pgc, std::string &buffer, int num, const std::string &file)
{
    if(!usable)
        return;
    const size_t appended = buffer.find("<AppendedData");
    const size_t data_start = appended==std::string::npos ? std::string::npos : buffer.find('_', appended);
    std::vector<lagoon_store::vtu_array> parsed;
    long long points_offset = -1;
    bool readable = data_start!=std::string::npos
                    && lagoon_store::parse_vtu_header(buffer.substr(0, data_start), parsed, points_offset);
    long long npoints = -1;
    {
        const size_t at = buffer.find("NumberOfPoints=\"");
        if(at!=std::string::npos)
            npoints = std::atoll(buffer.c_str() + at + 16);
    }
    std::vector<lagoon_store::variable> fields;
    for(const lagoon_store::vtu_array &a : parsed)
        fields.push_back(a.var);
    if(!ready)
    {
        // the first output decides the variables; a piece that cannot be read stops it on every rank
        const bool fine = pgc->globalmax(readable ? 0.0 : 1.0) <= 0.0;
        usable = fine && start(p, pgc, fields);
        if(!usable)
            lagoon_output::failed = true;
        ready = true;
        if(!usable)
        {
            if(p->mpirank==0 && !fine)
                std::cout<<"LAGOON: the "<<output<<" VTP cannot be read for the store; no LAGOON "<<output<<std::endl;
            return;
        }
    }
    // the previous output: written by every rank?
    if(!settle(p, pgc))
        return;

    // the points are the grid nodes, x outermost; the worker puts z and the arrays
    // x fastest and writes them
    const size_t n = size_t(nx)*ny;
    pending.t = t;
    pending.num = num;
    pending.time = p->simtime;
    pending.iteration = p->count;
    pending.file = file;
    pending.ok = readable && npoints==(long long)n && data_start + 1 + size_t(points_offset) + 4 + 12*n <= buffer.size();
    if(pending.ok)
    {
        pending.data = data_start + 1;
        pending.points = points_offset;
        pending.parsed = parsed;
        pending.buffer = std::move(buffer);
        buffer.clear();  // taken: the caller's piece is empty
        written = false;
        worker = std::thread(&lagoon_surface::write_job, this, &pending);
    }
    ++t;
}

void lagoon_surface::write_job(job *j)
{
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    const size_t n = size_t(nx)*ny;
    try
    {
        const char *data = j->buffer.data() + j->data;
        std::vector<float> values;
        auto arranged = [&](long long offset, int components, int component)
        {
            values.assign(n, 0.0f);
            const float *from = reinterpret_cast<const float*>(data + offset + sizeof(int));
            for(int i=0; i<nx; ++i)
                for(int jj=0; jj<ny; ++jj)
                    values[size_t(jj)*nx + i] = from[(size_t(i)*ny + jj)*components + component];
        };
        arranged(j->points, 3, 2);
        store.write(output, rank, j->t, "z", values.data());
        for(const lagoon_store::vtu_array &a : j->parsed)
        {
            if(j->data + size_t(a.offset) + 4 + size_t(4)*a.var.components*n > j->buffer.size())
                throw std::runtime_error("the VTP piece is shorter than its arrays");
            std::vector<float> all(n*a.var.components);
            for(int c=0; c<a.var.components; ++c)
            {
                arranged(a.offset, a.var.components, c);
                for(size_t q=0; q<n; ++q)
                    all[q*a.var.components + c] = values[q];
            }
            store.write(output, rank, j->t, a.var.name, all.data());
        }
    }
    catch(std::exception &error)
    {
        std::cout<<"LAGOON rank "<<rank<<": "<<error.what()<<std::endl;
        j->ok = false;
    }
    j->buffer = std::string();  // the piece is not needed any more
    timing.writing += seconds_since(start);
    ++timing.outputs;
    written = true;
}

bool lagoon_surface::settle(lexer *p, ghostcell *pgc)
{
    if(pending.t<0)
        return true;
    if(worker.joinable())
    {
        const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
        worker.join();
        timing.waited += seconds_since(start);
    }
    // every block has the output (also a barrier): only then is it counted
    if(pgc->globalmax(pending.ok ? 0.0 : 1.0) > 0.0)
    {
        if(p->mpirank==0)
            std::cout<<"LAGOON: a rank could not write its "<<output<<" block; no more LAGOON "<<output<<std::endl;
        usable = false;
        lagoon_output::failed = true;
        pending = job();
        return false;
    }
    if(p->mpirank==0)
    {
        store.commit(output, pending.t, pending.time, pending.num);
        log_stored(p, output, output, solver, pending.num, pending.time, pending.iteration, p->M10);
    }
    if(p->P18==1 && !pending.file.empty())  // the store has it: no VTP file
        std::remove(pending.file.c_str());
    pending = job();
    return true;
}

// ======================================================================== AMR surfaces
lagoon_amr_output::lagoon_amr_output(const char *solver_, const std::vector<lagoon_amr::field> &fields_, const char *what_,
                                     const char *folder_, bool latest_)
    : solver(solver_), what(what_), folder(folder_), fields(fields_), latest(latest_), writer(nullptr), usable(true)
{
    if(folder.empty())
        folder = "REEF3D_" + solver + "_AMR";
}

bool lagoon_amr_output::files_needed(lexer *p, bool stored)
{
    return !(stored && p->P18==1);
}

bool lagoon_amr_output::write(lexer *p, ghostcell *pgc, const std::vector<lagoon_amr::grid> &grids, int printcount)
{
    if(!usable || lagoon_output::failed)  // the same on every rank
        return false;

    int ok = 1;
    std::vector<double> mine;
    try
    {
        lagoon_amr::pack(grids, int(fields.size()), mine);
    }
    catch(std::exception &problem)
    {
        std::cout<<"LAGOON: "<<problem.what()<<std::endl;
        mine.clear();
        ok = 0;
    }
    int ok_all = 0;
    MPI_Allreduce(&ok,&ok_all,1,MPI_INT,MPI_MIN,pgc->mpi_comm);

    // every rank's grids to rank 0, one rank after another (a gather counts its values in int: a large refined volume
    // of CFD has more; the values of a rank are unpacked and dropped before the next rank's come), in pieces
    const size_t piece = LAGOON_GATHER_PIECE;
    long long count = (long long)mine.size();
    std::vector<long long> counts(p->mpi_size,0);
    MPI_Gather(&count,1,MPI_LONG_LONG,counts.data(),1,MPI_LONG_LONG,0,pgc->mpi_comm);
    const int tag = 1808;
    if(p->mpirank!=0 && ok_all==1)
        for(size_t at=0; at<mine.size(); at+=piece)
            MPI_Send(mine.data()+at,int(std::min(piece,mine.size()-at)),MPI_DOUBLE,0,tag,pgc->mpi_comm);

    if(p->mpirank==0 && ok_all==1)
    {
        // level 0 of every rank, then the patches, rank by rank (as the .vtm lists them)
        std::vector<lagoon_amr::grid> level0, patches;
        std::vector<double> all;
        for(int r=0; r<p->mpi_size; ++r)
        {
            if(r==0)
                all.swap(mine);
            else
            {
                all.resize(size_t(counts[r]));
                for(size_t at=0; at<all.size(); at+=piece)
                    MPI_Recv(all.data()+at,int(std::min(piece,all.size()-at)),MPI_DOUBLE,r,tag,pgc->mpi_comm,MPI_STATUS_IGNORE);
            }
            std::vector<lagoon_amr::grid> one;
            if(!lagoon_amr::unpack(all.data(), all.size(), int(fields.size()), r, one))
            {
                std::cout<<"LAGOON: the AMR grids of rank "<<r<<" did not arrive whole"<<std::endl;
                ok_all = 0;   // (the other ranks' values are received all the same)
            }
            for(lagoon_amr::grid &g : one)
                (g.level==0 ? level0 : patches).push_back(std::move(g));
        }
        if(ok_all==1)
        {
            if(writer==nullptr)
            {
                const std::string run = run_record(p);
                std::string key = solver;
                for(char &c : key)
                    c = char(std::tolower((unsigned char)c));
                writer = new lagoon_amr(store_path(solver.c_str()), solver, key + "_" + what, folder, run, fields, 1, what,
                                        latest);
            }
            level0.insert(level0.end(), std::make_move_iterator(patches.begin()), std::make_move_iterator(patches.end()));
            ok_all = writer->output(p->simtime, printcount, level0) ? 1 : 0;
            if(ok_all==1)
            {
                std::string key = solver;
                for(char &c : key)
                    c = char(std::tolower((unsigned char)c));
                log_stored(p, key + "_" + what, "amr/" + key + "_" + what, solver, printcount, p->simtime, p->count, 0);
            }
        }
    }
    MPI_Bcast(&ok_all,1,MPI_INT,0,pgc->mpi_comm);
    if(ok_all!=1)
    {
        usable = false;
        lagoon_output::failed = true;
        if(p->mpirank==0)
            std::cout<<"LAGOON: no more "<<solver<<" "<<(what=="amr" ? "AMR" : what)<<" output in the store; its files are written ("<<folder<<")"<<std::endl;
    }
    return ok_all==1;
}
