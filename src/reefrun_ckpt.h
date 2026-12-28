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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef REEFRUN_CKPT_H_
#define REEFRUN_CKPT_H_

//  Checkpoints of a run on any decomposition (P 48: write every P 48 steps, I 45 1: restart from the
//  latest; the files: reefckpt.h) and the rebalance on the measured load (G 46, G 47), for every
//  module that hands its state over (hooks): FNPF and NHFLOW (driver_ckpt.cpp), SFLOW
//  (sflow_f_ckpt.cpp).  The run part is here: the counters and times of the run, the counters of the
//  outputs, the rebalance (load map, the weighted partition it gives, checkpoint, the marker
//  REEF3D_Checkpoint/rebalance, exit code 3; tools/reef3d_rebalance.sh starts again).
//
//  Settings on a restart: ctrl.txt and control.txt are copied into every checkpoint, and a restart lists
//  the settings that differ (I 45 left out) with what is known of them:
//    P ...                  outputs: safe (a new gauge starts at the restart)
//    M 10                   any number of ranks (the fields are mapped to the new decomposition)
//    N 41, N 45             the end of the run: safe
//    N 47, N 48, N 49       the time step: used in practice (FNPF, a halved N 49 after an instability)
//    G 45, G 46, G 47       the rebalance: safe
//    A 10, X 10, Z 40       the model and its bodies: the restart is refused or does not fit
//    the grid (DIVEMesh)    refused when its size differs; other changes of control.txt are listed only
//    everything else        not checked: the state comes from the checkpoint; a new setting may act from the
//                           restart on (read every step) or be ignored (used only at the set-up), or not fit

#include<functional>
#include<string>
#include<vector>

class lexer;
class ghostcell;
class reefckpt;

class reefrun_ckpt
{
public:
    struct hooks
    {
        std::function<std::string()> unsupported;                        // what the checkpoints do not cover, empty: all
        std::function<void(reefckpt&)> write;                            // the arrays (level 0 and the patches)
        std::function<bool(reefckpt&, std::string&)> read;               // the same, false with a message: no restart
        std::function<void(std::vector<double>&)> printer_state;         // the counters of the outputs
        std::function<void(const std::vector<double>&)> printer_restore;
        std::function<void()> flush;                                     // the outputs before the stop of a rebalance
        std::function<void(lexer*)> loadmap;                             // the load map of the mesh refinement (G 45)
        // the load max/mean of the ranks since the last call (collective), 0 at the first; empty: amr_window_imbalance
        // (busy time, the MPI waits taken out). SEASTATE: its measured cell work (its pipeline waits outside MPI)
        std::function<double()> imbalance;
        // rank 0, after loadmap: the load max/mean the weighted partition (boxes: origin i, j, k, cells i, j, k per rank) would
        // give by the load map; the run stops only if it is at least 10 % below the present one (empty: always)
        std::function<double(const std::vector<int>&)> predict;
        // rank 0, after predict: whether the restart pays, the gain of the lower load over the rest of the run against the
        // cost of the stop, the checkpoint and the new start; why: the numbers for the log (empty: always)
        std::function<bool(double L, double Lnew, std::string &why)> pays;
        // the default of P 49 (not given): only the latest checkpoint is kept (large states: SEASTATE), else the two newest
        bool keep_last = false;
    };

    reefrun_ckpt(lexer*, ghostcell*, hooks);

    bool write();               // false: no checkpoint (a case not covered, or not written completely: disk full)
    void read();                // I 45 1, exits on a failure
    void step();                // after the outputs of a step: P 48, a stop signal and G 46
    void finish();              // the end of the run: a checkpoint, unless the last step wrote one
    // the state of the run kept in memory and taken back (the repeat of a time step, N 66): what a
    // checkpoint holds, without files; false: the case is not covered by the checkpoints (why: the
    // reason), or the state did not fit
    bool mem_save(std::string &why);
    bool mem_restore(std::string &why);
    long long mem_bytes() const;
    // SIGTERM or SIGUSR1 to a rank (collective): a checkpoint at this step boundary, then the run stops;
    // false: no signal
    bool signal_stop();
    void rebalance_check();
    // the same within a step of k_max iterations (SEASTATE stationary): every G 47 iterations, at iteration k
    void rebalance_check_iter(int k, int kmax);

    double rebal_L = 0.0;       // the load max/mean that stopped the run before (restart), 0 none
    int rebal_n = 0;            // rebalance restarts so far
    bool rebal_off = false;     // no further rebalance (the last one did not help)
    double write_s = 0.0;       // the time of the last checkpoint written [s], 0 none yet
    int sub = 0;                // SEASTATE stationary: the iteration within the step (folder <count>_<sub>), 0 at the end of a step

    // the checkpoints kept (P 49; the default of the model), 0: all
    int keep() const;
    // checkpoints are asked for (P 48)
    bool enabled() const;

private:
    void rebalance(bool due, bool last);
    // a decomposition lowers the load max/mean enough: the excess over 1 at least 10 % less
    static bool lowers(double Lold, double Lnew) { return Lnew-1.0 <= 0.9*(Lold-1.0); }
    lexer *p;
    ghostcell *pgc;
    hooks h;
    bool told = false;          // a case not covered: said at the first checkpoint
    double next_t = 0.0;        // P 48 N dt: the time of the next checkpoint (0: from the simulated time)
    double next_time() const;
    int last_count = -1;        // the step (and sub) of the last checkpoint written or read
    int last_sub = -1;
    reefckpt *memck = nullptr;  // mem_save
};

#endif
