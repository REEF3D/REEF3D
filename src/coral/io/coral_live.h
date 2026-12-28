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
// REEF3D::CORAL: a model that runs beside the structure it describes. CORAL <input> live <measurements> reads measurements
// (a file, or - for the standard input as they arrive), estimates the values that are not measured (the current, the
// marine growth of a net, ...) and gives all channels of the model with them: forces and motions where there is no sensor.
//
// Keywords of the input (the unknowns are declared with input, io/coral_input_farm.h):
//   estimate <input> sigma <s> [start <v>] [drift <d>] [min <a>] [max <b>] [step <h>]
//        an unknown: its uncertainty at the start, how much it wanders [per square root of an hour], its limits, the
//        difference with which its effect is found (default sigma/4)
//   measure <channel> sigma <s> [column <n>] [factor <f>] [offset <o>]
//        a measured channel of the model: the uncertainty of its mean over a window (of the sensor and of the model), the
//        column of the measurements (default: in the order of these lines, column 1 the first after the time), units
//   follow <input> column <n> [factor <f>] [offset <o>]
//        an input that is measured itself (the current by a current meter, the wind) takes its values from this column
//   live window <T> [settle <T>]
//        the means over T (60 s) are compared; after a change of the unknowns the first T of the settling (30 s) is left out
// Measurements: lines with the time [s] and the columns, # comments; 'nan' or '-' for a missing value.
//
// Method: beside the model runs a copy for every unknown, with that unknown h larger. The differences of their means over
// a window are the sensitivities S. With the means y of the measurements and y0 of the model, the covariance P of the
// unknowns and R of the measurements (sigma^2 on the diagonal), at the end of each window
//     P = P + Q T,   K = P S^T (S P S^T + R)^-1,   dx = K (y - y0),   x = x + dx,   P = (1 - K S) P + dx dx^T
// (an extended Kalman filter for slow unknowns; the model carries the dynamics; dx dx^T keeps it open while the unknowns
// still move, because the sensitivities are those of the present state). All copies go on with the new values.
//
// Output: the channels of the model in its result file, live_estimate.txt: the time, each unknown and its standard
// deviation, then for each measured channel measurement and model (means over the window).

#ifndef CORAL_LIVE_H_
#define CORAL_LIVE_H_

#include<iosfwd>
#include<string>
#include<vector>

namespace coral
{
    struct live_settings
    {
        struct unknown {std::string input; double sigma = 1.0, start = 0.0, drift = 0.0, min = -1.0e300, max = 1.0e300, step = 0.0; bool has_start = false;};
        struct sensor {std::string channel; double sigma = 1.0, factor = 1.0, offset = 0.0; int column = 0;};
        struct feed {std::string input; int column = 1; double factor = 1.0, offset = 0.0;};
        std::vector<feed> u;
        std::vector<unknown> x;
        std::vector<sensor> y;
        double window = 60.0, settle = 30.0;
    };

    struct live_result {std::vector<double> x, sigma; int updates = 0; double t = 0.0;};
    // the last estimate
    live_result run_live(const std::string &input, std::istream &measurements, const std::string &out_dir, std::ostream &log);
}

#endif
