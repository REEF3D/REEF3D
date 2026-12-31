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

#include "coral/io/coral_output.h"
#include "coral/core/coral_model.h"
#include "coral/core/coral_rotation.h"
#include "coral/core/coral_state.h"
#include "coral/core/coral_version.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace coral {

namespace {
// the whole name against a pattern with * (any characters) and ? (one character)
bool glob_match(const char *p, const char *s)
{
    const char *star = nullptr, *ss = s;
    while(*s)
    {
        if(*p == '?' || *p == *s)
        {
            ++p;
            ++s;
        }
        else if(*p == '*')
        {
            star = p++;
            ss = s;
        }
        else if(star)
        {
            p = star + 1;
            s = ++ss;
        }
        else
            return false;
    }
    while(*p == '*')
        ++p;
    return *p == 0;
}
}  // namespace

bool column_selected(const std::string &name, const std::vector<std::string> &only)
{
    if(only.empty())
        return true;
    for(const auto &p : only)
        if(p.find_first_of("*?") != std::string::npos ? glob_match(p.c_str(), name.c_str()) : name.compare(0, p.size(), p) == 0)
            return true;
    return false;
}

void column_names(const model &m, std::vector<std::string> &cols)
{
    for(const auto &b : m.bodies)
        for(const char *c : {"x", "y", "z", "roll", "pitch", "yaw", "vx", "vy", "vz", "wx", "wy", "wz"})
            cols.push_back(b.name + "_" + c);
    for(const auto &l : m.load_list)
        l->channel_names(cols);
}

void time_series::open(const std::string &file, const model &m, bool append, const std::vector<std::string> &only,
                       double shift, double t0)
{
    shift_ = shift;
    t0_ = t0;
    // a restart continues an existing file (no new header)
    if(append)
    {
        std::ifstream test(file);
        append = test.good();
    }
    if(append)
        out_.open(file, std::ios::app);
    else
        out_.open(file);
    if(!out_)
        throw std::runtime_error("CORAL: cannot write " + file);
    cols_.clear();
    cols_.push_back("t");
    column_names(m, cols_);
    keep_.assign(cols_.size(), 1);
    if(!only.empty())
    {
        std::vector<std::string> kept;
        for(size_t i = 0; i < cols_.size(); ++i)
        {
            const bool k = i == 0 || column_selected(cols_[i], only);
            keep_[i] = k;
            if(k)
                kept.push_back(cols_[i]);
        }
        cols_ = kept;
    }
    if(append)
        return;
    out_ << "# " << banner() << "\n";
    if(shift_ != 0.0)
        out_ << "# t: the time of the fluid = CORAL's time - " << shift_ << " s (the bodies follow the sampled fluid by that lag)\n";
    out_ << "#";
    for(const auto &c : cols_)
        out_ << " " << c;
    out_ << "\n";
}

void time_series::write(const model &m, double t)
{
    if(t - shift_ < t0_ - 1.0e-9 * std::max(1.0, std::fabs(t0_)))
        return;
    std::vector<double> v;
    v.push_back(t - shift_);
    for(const auto &b : m.bodies)
    {
        const Vec3 e = euler_from_matrix(b.R) * 180.0 / M_PI;
        const Vec3 w = b.omega_global();
        for(int i = 0; i < 3; ++i)
            v.push_back(b.x(i));
        for(int i = 0; i < 3; ++i)
            v.push_back(e(i));
        for(int i = 0; i < 3; ++i)
            v.push_back(b.v(i));
        for(int i = 0; i < 3; ++i)
            v.push_back(w(i));
    }
    for(const auto &l : m.load_list)
        l->channel_values(m, t, v);
    char buf[32];
    for(size_t i = 0; i < v.size(); ++i)
    {
        if(i < keep_.size() && !keep_[i])
            continue;
        std::snprintf(buf, sizeof(buf), i ? " %.10e" : "%.10e", v[i]);
        out_ << buf;
    }
    // flushed per line: the file is complete when a coupled run ends without closing it
    out_ << "\n"
         << std::flush;
}

// ---- statistics of the channels

void channel_statistics::open(const std::string &file, const model &m, const std::vector<std::string> &only, double from,
                              double shift)
{
    file_ = file;
    from_ = from;
    shift_ = shift;
    next_write_ = from + interval;
    std::vector<std::string> all;
    column_names(m, all);
    // which load owns which columns
    std::vector<int> owner(12 * m.bodies.size(), -1);
    nchan_.assign(m.load_list.size(), 0);
    for(size_t l = 0; l < m.load_list.size(); ++l)
    {
        std::vector<std::string> c;
        m.load_list[l]->channel_names(c);
        owner.insert(owner.end(), c.size(), int(l));
        nchan_[l] = int(c.size());
    }
    names_.clear();
    col_.clear();
    angle_.clear();
    load_on_.assign(m.load_list.size(), 0);
    for(size_t i = 0; i < all.size(); ++i)
        if(column_selected(all[i], only))
        {
            names_.push_back(all[i]);
            col_.push_back(int(i));
            angle_.push_back(i < 12 * m.bodies.size() && (i % 12 >= 3 && i % 12 <= 5));
            if(owner[i] >= 0)
                load_on_[owner[i]] = 1;
        }
    const size_t n = names_.size();
    n_ = 0;
    mean_.assign(n, 0.0);
    m2_.assign(n, 0.0);
    first_.assign(n, 0.0);
    min_.assign(n, 0.0);
    tmin_.assign(n, 0.0);
    max_.assign(n, 0.0);
    tmax_.assign(n, 0.0);
}

void channel_statistics::sample(const model &m, double t)
{
    const double ts = t - shift_;
    if(ts < from_ - 1.0e-9 * std::max(1.0, std::fabs(from_)))
        return;
    // all columns, the loads without a kept column left out (their values zero)
    std::vector<double> v;
    v.reserve(col_.empty() ? 0 : size_t(col_.back()) + 1);
    for(const auto &b : m.bodies)
    {
        const Vec3 e = euler_from_matrix(b.R) * 180.0 / M_PI;
        const Vec3 w = b.omega_global();
        for(int i = 0; i < 3; ++i)
            v.push_back(b.x(i));
        for(int i = 0; i < 3; ++i)
            v.push_back(e(i));
        for(int i = 0; i < 3; ++i)
            v.push_back(b.v(i));
        for(int i = 0; i < 3; ++i)
            v.push_back(w(i));
    }
    for(size_t l = 0; l < m.load_list.size(); ++l)
    {
        if(load_on_[l])
            m.load_list[l]->channel_values(m, t, v);
        else
            v.insert(v.end(), size_t(nchan_[l]), 0.0);
    }
    ++n_;
    for(size_t k = 0; k < col_.size(); ++k)
    {
        double x = v[col_[k]];
        if(angle_[k])
        {
            // unwrapped about the first sample
            if(n_ == 1)
                first_[k] = x;
            else
                x = first_[k] + std::remainder(x - first_[k], 360.0);
        }
        if(n_ == 1 || x < min_[k])
        {
            min_[k] = x;
            tmin_[k] = ts;
        }
        if(n_ == 1 || x > max_[k])
        {
            max_[k] = x;
            tmax_[k] = ts;
        }
        const double d = x - mean_[k];
        mean_[k] += d / double(n_);
        m2_[k] += d * (x - mean_[k]);
    }
}

void channel_statistics::column(size_t i, double &mean, double &std, double &mn, double &tmn, double &mx, double &tmx) const
{
    mean = mean_[i];
    std = n_ > 1 ? std::sqrt(std::max(0.0, m2_[i] / double(n_ - 1))) : 0.0;
    mn = min_[i];
    tmn = tmin_[i];
    mx = max_[i];
    tmx = tmax_[i];
}

void channel_statistics::written(double t)
{
    while(next_write_ <= t - shift_)
        next_write_ += interval;
}

void channel_statistics::write() const
{
    const std::string tmp = file_ + ".tmp";
    {
        std::ofstream o(tmp);
        if(!o)
            throw std::runtime_error("CORAL: cannot write " + tmp);
        o << "# " << banner() << "\n";
        o << "# statistics of the channels from t = " << from_ << " s, " << n_ << " samples (every step)";
        if(shift_ != 0.0)
            o << "; t: the time of the fluid = CORAL's time - " << shift_ << " s";
        o << "\n# angles unwrapped about their first sample (deg); t_min, t_max: the first time of the extreme\n";
        o << "# channel n mean std min t_min max t_max\n";
        char buf[256];
        for(size_t i = 0; i < names_.size(); ++i)
        {
            double mean, sd, mn, tmn, mx, tmx;
            column(i, mean, sd, mn, tmn, mx, tmx);
            std::snprintf(buf, sizeof(buf), " %ld %.8e %.8e %.8e %.6f %.8e %.6f\n", n_, mean, sd, mn, tmn, mx, tmx);
            o << names_[i] << buf;
        }
    }
    std::rename(tmp.c_str(), file_.c_str());
}

void channel_statistics::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.d(1.0);
    o.d(next_write_);
    o.i(n_);
    o.vd(mean_);
    o.vd(m2_);
    o.vd(min_);
    o.vd(tmin_);
    o.vd(max_);
    o.vd(tmax_);
    o.vd(first_);
}

bool channel_statistics::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    double version = 0.0;
    in.d(version);
    in.d(next_write_);
    in.i(n_);
    for(auto *a : {&mean_, &m2_, &min_, &tmin_, &max_, &tmax_, &first_})
    {
        const size_t n = a->size();
        in.vd(*a);
        if(a->size() != n)
            in.ok = false;
    }
    if(!in.ok || int(version) != 1)
        return false;
    k = in.k;
    return true;
}

}  // namespace coral
