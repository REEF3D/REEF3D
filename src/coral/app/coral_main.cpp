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
// REEF3D::CORAL standalone executable: runs a CORAL model without a fluid grid.
//   CORAL [input file]                       (default coral.txt)
//   CORAL <input file> check                 the input is read and the model built, nothing runs
//   CORAL <input file> expand                the input with collars, frame moorings, longlines, ... written out
//                                            (io/coral_input_farm.h)
//   CORAL <input file> replay <journal>      the fluid input recorded by a coupled REEF3D run
//                                            (fluid_coupling record), output in this folder
//   CORAL <site file> ns9415 <folder> [evaluate]     the load cases of a fish farm after NS 9415
//                                            (loadcase/coral_ns9415.h): written to the folder, evaluated after their runs
//   CORAL <input file> fmu <name.fmu>        the case as an FMU for co-simulation, FMI 2.0 (io/coral_fmu_export.h)
//   CORAL <input file> live <measurements|->  the model beside measurements, unknowns estimated (io/coral_live.h)
//   CORAL <results> post <channel> [from <t>] [m <m>] [n_eq <n>] [blocks <n>] [curve <name> <size>]
//                                            extremes and fatigue of the channels (a name with * and ?) of a run
//   CORAL <table> fatigue <share> [<table> <share> ...]     the fatigue life of cables over several sea states: the tables
//                                            of cable_fatigue with the share of the time of each

#include"coral/core/coral_version.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_timeint.h"
#include"coral/io/coral_checkpoint.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_input_farm.h"
#include"coral/io/coral_output.h"
#include"coral/io/coral_vtp.h"
#include"coral/core/coral_static.h"
#include"coral/linear/coral_modes.h"
#include"coral/io/coral_modes_out.h"
#include"coral/io/coral_coupling.h"
#include"coral/io/coral_fmu_export.h"
#include"coral/io/coral_live.h"
#include"coral/loadcase/coral_ns9415.h"
#include"coral/post/coral_extremes.h"
#include"coral/post/coral_fatigue.h"
#include"coral/post/coral_results.h"
#include"coral/rock/coral_rock_bed.h"
#include<algorithm>
#include<chrono>
#include<sys/stat.h>
#include<cmath>
#include<cstdio>
#include<exception>
#include<fstream>
#include<memory>
#include<iostream>
#include<string>
#include<thread>

int main(int argc, char **argv)
{
    using namespace coral;
    const std::string file = argc > 1 ? argv[1] : "coral.txt";
    if(argc < 3 || std::string(argv[2]) != "expand") std::printf("%s\n", banner());
    // CORAL <file> check: the input read and the model built, nothing run (the panel solver's work left out)
    const bool check = argc > 2 && std::string(argv[2]) == "check";
    try
    {
        if(argc > 2 && std::string(argv[2]) == "expand")
        {
            for(const auto &l : expand_farm(coral_case::split_file(file)))
            {
                for(size_t i=0; i<l.second.size(); ++i) std::printf(i ? " %s" : "%s", l.second[i].c_str());
                std::printf("\n");
            }
            return 0;
        }
        if(argc > 3 && std::string(argv[2]) == "ns9415")
        {
            const ns9415 lc(file);
            if(argc > 4 && std::string(argv[4]) == "evaluate") lc.evaluate(argv[3], std::cout);
            else lc.generate(argv[3], std::cout);
            return 0;
        }
        if(argc > 3 && std::string(argv[2]) == "fmu")
        {
            write_fmu(file, argv[3], argv[0], std::cout);
            return 0;
        }
        if(argc > 3 && std::string(argv[2]) == "live")
        {
            const std::string f = argv[3];
            std::ifstream s;
            if(f != "-")
            {
                s.open(f);
                if(!s) throw std::runtime_error("live: cannot open " + f);
            }
            run_live(file, f == "-" ? std::cin : s, "", std::cout);
            return 0;
        }
        if(argc > 3 && std::string(argv[2]) == "fatigue")
        {
            // CORAL <table> fatigue <share> [<table> <share> ...]: the damage of several sea states
            std::vector<std::pair<std::string, double>> st{{file, std::stod(argv[3])}};
            if(argc%2 != 0) throw std::runtime_error("fatigue: <table> fatigue <share of the time> [<table> <share> ...]");
            for(int i=4; i+1<argc; i+=2) st.push_back({argv[i], std::stod(argv[i+1])});
            std::printf("%-20s %-16s %12s %10s %10s   share of the damage per sea state\n", "line", "component", "life [years]", "s [m]", "theta [deg]");
            for(const auto &q : sum_cable_damage(st))
            {
                std::printf("%-20s %-16s %12.4g %10.2f %10.1f  ", q.line.c_str(), q.component.c_str(), q.life, q.s, q.theta);
                for(double x : q.share) std::printf(" %.3f", x);
                std::printf("\n");
            }
            return 0;
        }
        if(argc > 3 && std::string(argv[2]) == "post")
        {
            double from = -1.0e300, m = 3.0, neq = 0.0;
            int blocks = 6;
            sn_curve sn;
            bool curve = false;
            for(int i=4; i+1<argc; i+=2)
            {
                const std::string k = argv[i];
                if(k == "from") from = std::stod(argv[i+1]);
                else if(k == "m") m = std::stod(argv[i+1]);
                else if(k == "n_eq") neq = std::stod(argv[i+1]);
                else if(k == "blocks") blocks = std::stoi(argv[i+1]);
                else if(k == "curve" && i+2 < argc) {sn = sn_curve::named(argv[i+1], std::stod(argv[i+2])); curve = true; ++i;}
                else throw std::runtime_error("post: unknown option '" + k + "'");
            }
            const result_series r = result_series::read(file);
            const auto t = r.from(0, from);
            if(t.size() < 3) throw std::runtime_error("post: no samples");
            const double T = t.back() - t.front();
            std::printf("%zu samples, %.1f s\n%-24s %12s %12s %12s %12s %14s %14s%s\n", t.size(), T, "channel", "mean", "std", "max", "min",
                        "Gumbel 90 %", "equiv. range", curve ? "    life [years]" : "");
            for(int k : r.match(argv[3]))
            {
                const auto x = r.from(k, from);
                double mean = 0.0, var = 0.0;
                for(double v : x) mean += v/(double)x.size();
                for(double v : x) var += (v - mean)*(v - mean)/(double)x.size();
                const auto c = rainflow(x);
                // the largest value of the whole length, from its blocks
                const gumbel g = gumbel::fit(block_maxima(x, blocks));
                std::printf("%-24s %12.5g %12.5g %12.5g %12.5g %14.5g %14.5g", r.names[k].c_str(), mean, std::sqrt(var), *std::max_element(x.begin(), x.end()),
                            *std::min_element(x.begin(), x.end()), g.quantile(std::pow(0.9, 1.0/blocks)), equivalent_range(c, m, neq > 0.0 ? neq : T));
                if(curve) std::printf(" %15.4g", T/(fatigue_damage(c, sn)*365.25*86400.0));
                std::printf("\n");
            }
            return 0;
        }
        coral_case c;
        c.check_only = check;
        c.read(file);
        if(check)
        {
            std::printf("input %s read: %d bodies, %d constraint equations, %d loads\n", file.c_str(), c.m.nbody(),
                        c.m.ncon(), (int)c.m.load_list.size());
            return 0;
        }
        if(argc > 3 && std::string(argv[2]) == "replay")
        {
            const auto w0 = std::chrono::steady_clock::now();
            // output vtp <dt>: the VTP of the structure (lines, members) during the replay
            const double vdt = c.run.vtp_dt;
            if(vdt >= 0.0)
            {
                mkdir("coral_vtp", 0777);
                std::ofstream("coral_vtp/times.txt")<<"# file number, time [s]\n";
            }
            int nvtp = 0;
            double tnext = 0.0;
            auto after = [&](double t)
            {
                if(vdt < 0.0 || t < tnext - 1.0e-9)
                    return;
                char b[64];
                std::snprintf(b, sizeof(b), "coral_vtp/structure_%05d.vtp", nvtp++);
                write_vtp(c.m, b);
                std::ofstream("coral_vtp/times.txt", std::ios::app)<<nvtp-1<<" "<<t<<"\n";
                tnext = (vdt > 0.0) ? t + vdt : t;
            };
            const long nev = coupling::replay(c, argv[3], ".", std::cout, after);
            const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - w0).count();
            std::printf("replay of %s: %ld events, %.2f s\n", argv[3], nev, wall);
            return 0;
        }
        std::printf("input %s: %d bodies, %d constraint equations, %d loads, %s waves\n", file.c_str(),
                    c.m.nbody(), c.m.ncon(), (int)c.m.load_list.size(), c.waves ? std::to_string(c.waves->components().size()).c_str() : "no");
        if(c.fluid)
            std::printf("fluid_body: no resolved fluid in the standalone run, the fluid loads are zero\n");
        const run_settings &r = c.run;
        // threads: one for every net system with its own work, at most 8 of the cores
        int own = 0;
        for(const auto &l : c.m.load_list) own += l->threading() == 2 ? 1 : 0;
        // a bed of rocks has work for many
        for(const auto &l : c.m.load_list)
            if(const auto *r = dynamic_cast<const rock_bed*>(l.get()); r && r->moving() > 200) own = 8;
        set_threads(r.threads > 0 ? r.threads : std::min({own, 8, (int)std::thread::hardware_concurrency()}));
        if(threads() > 1) std::printf("threads: %d\n", threads());
        const auto w0 = std::chrono::steady_clock::now();
        // a restart: from the time of the checkpoint on, no static equilibrium, no modes
        const bool again = !r.restart_file.empty();
        const double t0 = again ? checkpoint_time(r.restart_file) : r.t_start;
        c.m.restarting = again;
        if(r.static_ini && !again)
        {
            std::vector<std::string> held;
            const static_settings ss = c.static_settings_for(&held);
            for(const auto &n : held)
                std::printf("static equilibrium: rotor %s held at its speed, %s\n", n.c_str(),
                            r.static_thrust ? "with its aerodynamic loads at the initial speed" : "without its aerodynamic loads");
            const static_result sr = static_solve(c.m, r.t_start, ss);
            std::printf("static equilibrium: %s after %d iterations, max |residual| %.2e\n",
                        sr.converged ? "converged" : "NOT converged", sr.iterations, sr.residual);
        }
        if(r.modes > 0 && !again)
        {
            const mode_result mr = modes(c.m, r.t_start, r.modes, r.modes_damped);
            print_modes(c.m, mr, r.modes_damped);
            write_modes("", c.m, mr);
        }
        if(r.vtp_dt >= 0.0)
            mkdir("coral_vtp", 0777);
        int nvtp = 0;
        auto vtp = [&]() {char b[64]; std::snprintf(b, sizeof(b), "coral_vtp/structure_%05d.vtp", nvtp++); write_vtp(c.m, b);};
        if(again && !(r.t_end > t0))
        {
            std::fprintf(stderr, "CORAL: restart at t = %g s, the run ends at %g s: nothing to do\n", t0, r.t_end);
            return 1;
        }
        if(r.t_end <= r.t_start)
        {
            if(r.vtp_dt >= 0.0) vtp();
            return 0;
        }
        timeint ti(r.ti);
        ti.initialize(c.m, t0);
        // what the run writes, as it was
        std::vector<double> ex;
        size_t ke = 0;
        if(again)
        {
            read_checkpoint(r.restart_file, c.m, ti, ex);
            c.m.restarting = false;
            nvtp = ex.empty() ? 0 : (int)ex[ke++];
            std::printf("restart from %s, t = %g s\n", r.restart_file.c_str(), t0);
        }
        if(r.vtp_dt >= 0.0 && !again) vtp();
        const long nvtp_every = r.vtp_dt > 0.0 ? std::max(1L, std::lround(r.vtp_dt/r.dt)) : 1L;
        time_series out;
        std::vector<std::string> cols{"t"};
        bool more = false;
        if(again)
        {
            std::vector<std::string> names;
            column_names(c.m, names);
            for(const std::string &q : names)
                if(r.out_only.empty() || column_selected(q, r.out_only)) cols.push_back(q);
            more = cut_results(r.out_file, t0 - r.out_shift, cols.size());
        }
        out.open(r.out_file, c.m, more, r.out_only, r.out_shift, t0);
        if(!more) out.write(c.m, t0);
        std::unique_ptr<channel_statistics> stats;
        const bool had_stats = ke < ex.size() && ex[ke++] > 0.5;
        if(!r.stats_file.empty())
        {
            stats = std::make_unique<channel_statistics>();
            stats->interval = r.stats_every;
            stats->open(r.stats_file, c.m, r.stats_only, r.stats_from, r.out_shift);
            if(!had_stats) stats->sample(c.m, t0);
            else if(!stats->load_state(ex, ke)) throw std::runtime_error("restart: the statistics of the checkpoint are others");
        }
        else if(had_stats) throw std::runtime_error("restart: the checkpoint has statistics, the input none");
        std::unique_ptr<cable_fatigue> fat;
        const bool had_fat = ke < ex.size() && ex[ke++] > 0.5;
        if(!r.fatigue.empty())
        {
            fat = std::make_unique<cable_fatigue>();
            fat->open(r.fatigue_file, c.m, r.fatigue, r.fatigue_from, r.fatigue_every, r.out_shift);
            if(!had_fat) fat->sample(c.m, t0);
            else if(!fat->load_state(ex, ke)) throw std::runtime_error("restart: the cable fatigue of the checkpoint is another");
        }
        const auto checkpoint = [&](const std::string &f, double t)
        {
            std::vector<double> v{(double)nvtp, stats ? 1.0 : 0.0};
            if(stats) stats->save_state(v);
            v.push_back(fat ? 1.0 : 0.0);
            if(fat) fat->save_state(v);
            out.flush();
            write_checkpoint(f, c.m, ti, t, v);
        };
        // the same steps as without the stop where they fit: t = start + i dt
        const long i0 = again ? std::lround((t0 - r.t_start)/r.dt) : 0;
        const bool grid = !again || (i0 >= 0 && std::fabs(r.t_start + i0*r.dt - t0) < 1.0e-6*r.dt);
        const double ts = grid ? r.t_start : t0;
        const long n = std::lround((r.t_end - ts)/r.dt);
        const long nout = r.out_dt > 0.0 ? std::max(1L, std::lround(r.out_dt/r.dt)) : 1L;
        long next_report = n/10;
        while(n >= 10 && grid && next_report <= i0) next_report += n/10;
        long k = 1;                                          // steps of dt in one (time ... then)
        for(long i=grid ? i0 : 0; i<n; i+=k)
        {
            const double t = ts + i*r.dt;
            if(r.dt_then > 0.0 && t > r.t_then - 1.0e-6*r.dt) k = std::min(n - i, std::max(1L, std::lround(r.dt_then/r.dt)));
            if(!ti.advance(c.m, t, k*r.dt))
            {
                std::fprintf(stderr, "CORAL: the time step at t = %g s failed, stopping\n", t);
                out.close();
                if(stats) stats->write();
                if(fat) fat->write();
                return 2;
            }
            if((i+k)/nout != i/nout)
                out.write(c.m, ts + (i+k)*r.dt);
            if(stats)
            {
                const double t1 = ts + (i+k)*r.dt;
                stats->sample(c.m, t1);
                if(stats->due(t1)) {stats->write(); stats->written(t1);}
            }
            if(fat)
            {
                const double t1 = ts + (i+k)*r.dt;
                fat->sample(c.m, t1);
                if(fat->due(t1)) {fat->write(); fat->written(t1);}
            }
            if(r.vtp_dt >= 0.0 && (i+k)/nvtp_every != i/nvtp_every)
                vtp();
            if(!r.ckpt_file.empty())
            {
                const double a = ts + i*r.dt, b = ts + (i+k)*r.dt, e = 1.0e-6*r.dt;
                if(r.ckpt_every > 0.0 && i+k < n && std::floor((b - r.t_start + e)/r.ckpt_every) > std::floor((a - r.t_start + e)/r.ckpt_every)) checkpoint(r.ckpt_file, b);
                for(const double q : r.ckpt_at)
                    if(q > a + e && q <= b + e)
                    {
                        char w[40];
                        std::snprintf(w, sizeof(w), "_%g", q);
                        checkpoint(r.ckpt_file + w, b);
                        std::printf("checkpoint %s%s, t = %g s\n", r.ckpt_file.c_str(), w, b);
                    }
            }
            if(n >= 10 && i+k >= next_report)
            {
                std::printf("  t = %10.4f s  (%3.0f%%)\n", ts + (i+k)*r.dt, 100.0*(i+k)/n);
                std::fflush(stdout);
                next_report += n/10;
            }
        }
        if(!r.ckpt_file.empty() && r.ckpt_every > 0.0) checkpoint(r.ckpt_file, ts + n*r.dt);
        out.close();
        if(stats)
        {
            stats->write();
            std::printf("statistics: %s (%ld samples)\n", r.stats_file.c_str(), stats->samples());
        }
        if(fat)
        {
            fat->write();
            std::fflush(stdout);
            fat->summary(std::cout);
            std::cout<<"cable fatigue: "<<r.fatigue_file<<" ("<<fat->time()<<" s)"<<std::endl;
        }
        const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - w0).count();
        std::printf("done: %ld steps, %ld Newton iterations, %ld Jacobians, %ld retries, %ld failures, max |g| %.1e, %.2f s\n",
                    ti.stats.steps, ti.stats.iterations, ti.stats.jacobians, ti.stats.retries, ti.stats.failures,
                    ti.stats.max_constraint, wall);
        std::printf("results: %s\n", r.out_file.c_str());
    }
    catch(const std::exception &e)
    {
        std::fprintf(stderr, "CORAL: %s\n", e.what());
        return 1;
    }
    return 0;
}
