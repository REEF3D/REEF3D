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
// REEF3D::CORAL: time-series output. One line per output time: t, per body the CoG position, the
// Euler angles (roll, pitch, yaw in degrees), the CoG velocity and the angular velocity (global), then
// the output channels of all loads (or those that output ... only selects). The header line names the columns.
// With a time shift (output in fluid time: the bodies follow the sampled fluid by a lag, excitation fluid) the
// column t is CORAL's time minus the shift, and the lines before the start in that time are left out.
// channel_statistics: per column (all, or those of statistics ... only) over the run, sampled every step: the number
// of samples, mean, standard deviation, min and max and their first times; angles unwrapped (a yaw near +-180 deg).
// The file is written anew from time to time and at the end; the sums go with the checkpoints.

#ifndef CORAL_OUTPUT_H_
#define CORAL_OUTPUT_H_

#include<fstream>
#include<string>
#include<vector>

namespace coral
{
    class model;

    class time_series
    {
    public:
        // append: continue the file (restart); only: the columns whose names start with one of these, or match them
        // when they have * or ? (t always; empty: all); shift: the column t is CORAL's time minus shift, lines before
        // t0 in that time are left out
        void open(const std::string &file, const model&, bool append=false, const std::vector<std::string> &only={},
                  double shift=0.0, double t0=-1.0e300);
        void write(const model&, double t);
        void set_start(double t0) {t0_ = t0;}
        void close() {out_.close();}
        void flush() {out_.flush();}
        const std::vector<std::string> &columns() const {return cols_;}

    private:
        std::ofstream out_;
        std::vector<std::string> cols_;
        std::vector<char> keep_;        // per column of all channels
        double shift_ = 0.0, t0_ = -1.0e300;
    };

    // the names of all columns after t (bodies, then the loads' channels) and whether a name is selected by only
    void column_names(const model&, std::vector<std::string>&);
    void column_values(const model&, double t, std::vector<double>&);       // the values of column_names, appended
    bool column_selected(const std::string &name, const std::vector<std::string> &only);

    class channel_statistics
    {
    public:
        // only as for time_series (empty: all columns); from: the first time (in the shifted time) that counts
        void open(const std::string &file, const model&, const std::vector<std::string> &only, double from, double shift);
        // the state of the model at CORAL's time t (counted at t - shift >= from)
        void sample(const model&, double t);
        // the file anew (through a temporary file)
        void write() const;
        // written every interval of the shifted time: true when t has passed the next one
        bool due(double t) const {return t - shift_ >= next_write_;}
        void written(double t);
        long samples() const {return n_;}
        const std::vector<std::string> &columns() const {return names_;}
        // per column: mean, std, min, t_min, max, t_max
        void column(size_t i, double &mean, double &std, double &mn, double &tmn, double &mx, double &tmx) const;

        void save_state(std::vector<double>&) const;
        bool load_state(const std::vector<double>&, size_t &k);

        double interval = 60.0;     // of the writes
    private:
        std::string file_;
        double from_ = 0.0, shift_ = 0.0, next_write_ = 0.0;
        std::vector<std::string> names_;
        std::vector<int> col_;          // the index of each kept column among all columns (after t)
        std::vector<char> angle_;       // unwrapped
        std::vector<char> load_on_;     // per load: a column of it is kept
        std::vector<int> nchan_;        // per load: its number of channels
        long n_ = 0;
        std::vector<double> mean_, m2_, min_, tmin_, max_, tmax_, first_;
    };
}

#endif
