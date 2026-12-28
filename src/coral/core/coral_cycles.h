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
// REEF3D::CORAL: cycle counting and fatigue curves.
//
// cycle_counter  rainflow counting after ASTM E1049-85, 5.4.4 (three points) of a history that comes value by value: push
//                hands over every cycle as soon as it is closed, rest what is left at the ends (half cycles; the
//                counter goes on unchanged)
// sn_curve       N(R) = a R^-m for the range R of a load divided by ref (the breaking load of a rope: R is then a share of
//                it; the area of a chain, 1e6 for a stress in Pa: a stress in MPa), with a second slope m2 above N_knee
//                where given
//
// Named curves (DNV-OS-E301, tension-tension): stud, studless (chain, stress in MPa on both legs), six_strand, spiral
// (steel wire, MPa on the metallic area), polyester (range over breaking strength).

#ifndef CORAL_CYCLES_H_
#define CORAL_CYCLES_H_

#include<cmath>
#include<string>
#include<vector>

namespace coral
{
    struct load_cycle {double range = 0.0, mean = 0.0, count = 0.0;};

    class cycle_counter
    {
    public:
        // put(range, mean, count) for the cycles that v closes
        template<class F>
        void push(double v, F &&put)
        {
            if(!any_) {reversal(v, put); last_ = v; any_ = true; return;}
            if(v == last_) return;
            const int d = v > last_ ? 1 : -1;
            if(dir_ != 0 && d != dir_) reversal(last_, put);
            dir_ = d;
            last_ = v;
        }
        // the cycles left when the history ends here
        template<class F>
        void rest(F &&put) const
        {
            cycle_counter c = *this;
            if(c.dir_ != 0) c.reversal(c.last_, put);
            for(size_t i=1; i<c.s_.size(); ++i) half(c.s_[i-1], c.s_[i], 0.5, put);
        }
        // checkpoints: the turning points not counted yet, the last value and the direction
        std::vector<double> state() const
        {
            std::vector<double> v(s_);
            v.push_back(last_);
            v.push_back(any_ ? 2.0 + dir_ : 0.0);
            return v;
        }
        void set_state(const std::vector<double> &v)
        {
            if(v.size() < 2) return;
            s_.assign(v.begin(), v.end() - 2);
            last_ = v[v.size()-2];
            any_ = v.back() > 0.5;
            dir_ = any_ ? (int)std::lround(v.back()) - 2 : 0;
        }

    private:
        template<class F>
        static void half(double a, double b, double n, F &put) {if(a != b) put(std::fabs(b - a), 0.5*(a + b), n);}
        template<class F>
        void reversal(double v, F &put)
        {
            s_.push_back(v);
            while(s_.size() >= 3)
            {
                const size_t n = s_.size();
                const double X = std::fabs(s_[n-1] - s_[n-2]), Y = std::fabs(s_[n-2] - s_[n-3]);
                if(X < Y) break;
                if(n == 3)
                {
                    // Y holds the start of the history: a half cycle
                    half(s_[0], s_[1], 0.5, put);
                    s_.erase(s_.begin());
                }
                else
                {
                    half(s_[n-3], s_[n-2], 1.0, put);
                    s_.erase(s_.end() - 3, s_.end() - 1);
                }
            }
        }
        std::vector<double> s_;         // the turning points not counted yet
        double last_ = 0.0;
        bool any_ = false;
        int dir_ = 0;
    };

    struct sn_curve
    {
        double a = 1.0, m = 3.0;
        double m2 = 0.0, N_knee = 0.0;
        double ref = 1.0;
        double cycles(double range) const;                      // to failure
        // ref: d [m] (chain: nominal diameter; steel rope: diameter with the metallic fill 0.6 or 0.8), MBL [N] (polyester)
        static sn_curve named(const std::string &name, double size);
    };
}

#endif
