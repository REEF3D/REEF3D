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
#include"coral/io/coral_live.h"
#include"coral/io/coral_output.h"
#include"coral/io/coral_runner.h"
#include<algorithm>
#include<cmath>
#include<exception>
#include<fstream>
#include<functional>
#include<istream>
#include<limits>
#include<memory>
#include<ostream>
#include<sstream>
#include<stdexcept>
#include<thread>

namespace coral
{

live_result run_live(const std::string &input, std::istream &meas, const std::string &out_dir, std::ostream &log)
{
    // the model, and a copy for every unknown
    std::vector<std::unique_ptr<case_runner>> r;
    r.push_back(std::make_unique<case_runner>(input, &log));
    const live_settings s = r[0]->c.live;
    const int nx = (int)s.x.size(), ny = (int)s.y.size();
    if(nx == 0 || ny == 0) throw std::runtime_error("live: the input needs 'estimate' and 'measure' lines");
    for(int i=0; i<nx; ++i) r.push_back(std::make_unique<case_runner>(input));
    std::vector<int> in(nx), ch(ny);
    for(int i=0; i<nx; ++i)
        if((in[i] = r[0]->input(s.x[i].input)) < 0) throw std::runtime_error("live: no input '" + s.x[i].input + "' to estimate");
    std::vector<int> fed;
    for(const auto &q : s.u)
    {
        fed.push_back(r[0]->input(q.input));
        if(fed.back() < 0) throw std::runtime_error("live: no input '" + q.input + "' to follow a column");
        if(std::count(in.begin(), in.end(), fed.back())) throw std::runtime_error("live: the input '" + q.input + "' is estimated and measured");
    }
    for(int j=0; j<ny; ++j)
    {
        const auto &n = r[0]->names();
        const auto q = std::find(n.begin(), n.end(), s.y[j].channel);
        if(q == n.end()) throw std::runtime_error("live: no channel '" + s.y[j].channel + "' in the model");
        ch[j] = (int)(q - n.begin());
    }
    live_result e;
    VecX x(nx), h(nx);
    MatX P = MatX::Zero(nx, nx), R = MatX::Zero(ny, ny);
    for(int i=0; i<nx; ++i)
    {
        x(i) = s.x[i].has_start ? s.x[i].start : r[0]->c.inputs[in[i]].value;
        h(i) = s.x[i].step > 0.0 ? s.x[i].step : 0.25*s.x[i].sigma;
        P(i,i) = s.x[i].sigma*s.x[i].sigma;
    }
    for(int j=0; j<ny; ++j) R(j,j) = s.y[j].sigma*s.y[j].sigma;
    auto give = [&]()
    {
        for(int k=0; k<=nx; ++k)
            for(int i=0; i<nx; ++i)
                r[k]->c.inputs[in[i]].set(x(i) + (k == i+1 ? h(i) : 0.0));
    };
    // all copies at the same time, each on its own thread
    auto all = [&](const std::function<void(case_runner&)> &f)
    {
        std::vector<std::exception_ptr> err(r.size());
        std::vector<std::thread> th;
        auto job = [&](size_t k) {try {f(*r[k]);} catch(...) {err[k] = std::current_exception();}};
        for(size_t k=1; k<r.size(); ++k) th.emplace_back(job, k);
        job(0);
        for(auto &t : th) t.join();
        for(auto &q : err) if(q) std::rethrow_exception(q);
    };
    give();
    all([](case_runner &c) {c.start();});

    const std::string dir = out_dir.empty() ? "" : out_dir + "/";
    time_series res;
    res.open(dir + r[0]->c.run.out_file, r[0]->c.m, false, r[0]->c.run.out_only);
    std::ofstream est(dir + "live_estimate.txt");
    est<<"# t";
    for(const auto &q : s.x) est<<" "<<q.input<<" sigma("<<q.input<<")";
    for(const auto &q : s.y) est<<" "<<q.channel<<"_measured "<<q.channel;
    est<<"\n";
    est.precision(8);

    // sums over the window: of the model and its copies, of the measurements, with the length of time of each
    MatX sy = MatX::Zero(ny, nx + 1);
    VecX sm = VecX::Zero(ny), sw = VecX::Zero(ny);
    double t0 = std::numeric_limits<double>::quiet_NaN(), tlast = 0.0, tupd = 0.0;      // start of the window
    std::string line;
    std::vector<double> v;
    while(std::getline(meas, line))
    {
        const size_t c = line.find('#');
        if(c != std::string::npos) line = line.substr(0, c);
        std::istringstream ls(line);
        std::vector<double> q;
        std::string w;
        while(ls >> w)
        {
            double a = std::numeric_limits<double>::quiet_NaN();
            if(w != "-" && w != "nan" && w != "NaN")
                try {a = std::stod(w);} catch(...) {throw std::runtime_error("live: not a number in the measurements: '" + w + "'");}
            q.push_back(a);
        }
        if(q.empty()) continue;
        const double t = q[0];
        if(!std::isfinite(t)) throw std::runtime_error("live: a line of measurements without its time");
        if(t < r[0]->time() - 1.0e-9) continue;              // before the start of the model
        if(std::isnan(t0)) {t0 = r[0]->time() + s.settle; tupd = t0; tlast = r[0]->time();}
        for(size_t i=0; i<fed.size(); ++i)
            if((size_t)s.u[i].column < q.size() && std::isfinite(q[s.u[i].column]))
                for(auto &k : r) k->c.inputs[fed[i]].set(s.u[i].factor*q[s.u[i].column] + s.u[i].offset);
        all([&](case_runner &k) {k.advance(t);});
        res.write(r[0]->c.m, t);
        const double dt = t - tlast;
        tlast = t;
        if(t <= t0 || dt <= 0.0) continue;
        std::vector<std::vector<double>> y(nx + 1);
        for(int k=0; k<=nx; ++k) r[k]->values(y[k]);
        for(int j=0; j<ny; ++j)
        {
            const size_t col = (size_t)(s.y[j].column > 0 ? s.y[j].column : j + 1);
            if(col >= q.size() || !std::isfinite(q[col])) continue;
            sw(j) += dt;
            sm(j) += dt*(s.y[j].factor*q[col] + s.y[j].offset);
            for(int k=0; k<=nx; ++k) sy(j,k) += dt*y[k][ch[j]];
        }
        if(t < t0 + s.window - 1.0e-9) continue;
        // the channels with measurements in at least half of the window
        std::vector<int> have;
        for(int j=0; j<ny; ++j) if(sw(j) >= 0.5*s.window) have.push_back(j);
        const int n = (int)have.size();
        for(int i=0; i<nx; ++i) P(i,i) += s.x[i].drift*s.x[i].drift*(t - tupd)/3600.0;
        tupd = t;
        if(n > 0)
        {
            MatX S(n, nx), Rn = MatX::Zero(n, n);
            VecX d(n);
            for(int a=0; a<n; ++a)
            {
                const int j = have[a];
                d(a) = (sm(j) - sy(j,0))/sw(j);
                Rn(a,a) = R(j,j);
                for(int i=0; i<nx; ++i) S(a,i) = (sy(j,i+1) - sy(j,0))/(sw(j)*h(i));
            }
            const MatX K = P*S.transpose()*(S*P*S.transpose() + Rn).inverse();
            const VecX dx = K*d;
            x += dx;
            // the change just made stays part of the uncertainty: a start far off, where the sensitivities were those of
            // another state, is corrected again by the next windows
            P = (MatX::Identity(nx, nx) - K*S)*P + dx*dx.transpose();
            P = (0.5*(P + P.transpose())).eval();
            for(int i=0; i<nx; ++i) x(i) = std::clamp(x(i), s.x[i].min, s.x[i].max);
            give();
            ++e.updates;
        }
        est<<t;
        for(int i=0; i<nx; ++i) est<<" "<<x(i)<<" "<<std::sqrt(P(i,i));
        for(int j=0; j<ny; ++j)
        {
            if(sw(j) > 0.0) est<<" "<<sm(j)/sw(j)<<" "<<sy(j,0)/sw(j);
            else est<<" nan nan";
        }
        est<<"\n";
        est.flush();
        res.flush();
        sy.setZero();
        sm.setZero();
        sw.setZero();
        t0 = t + s.settle;
    }
    e.t = tlast;
    for(int i=0; i<nx; ++i)
    {
        e.x.push_back(x(i));
        e.sigma.push_back(std::sqrt(P(i,i)));
        log<<"live: "<<s.x[i].input<<" = "<<x(i)<<" +- "<<std::sqrt(P(i,i))<<" "<<r[0]->c.inputs[in[i]].unit<<std::endl;
    }
    log<<"live: "<<e.updates<<" estimates up to t = "<<e.t<<" s, "<<dir<<"live_estimate.txt"<<std::endl;
    return e;
}

}
