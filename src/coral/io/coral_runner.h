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
// REEF3D::CORAL: a case that is advanced from outside, piece by piece: the exported FMU (app/coral_fmu.cpp) and the
// estimation from measurements (io/coral_live.h). The step is that of the input (time dt), cut so that it ends at the time
// asked for; a step that fails is repeated in smaller ones, as in the standalone program.

#ifndef CORAL_RUNNER_H_
#define CORAL_RUNNER_H_

#include"coral/core/coral_timeint.h"
#include"coral/io/coral_input.h"
#include<memory>
#include<string>
#include<vector>

namespace coral
{
    class case_runner
    {
    public:
        // the input is read; msg: its messages (nullptr: none)
        explicit case_runner(const std::string &file, std::ostream *msg=nullptr);
        // static equilibrium (if the input asks for it) and the initial accelerations with the present inputs
        void start();
        bool started() const {return ti_ != nullptr;}
        // to the time t1; throws if the time step fails
        void advance(double t1);
        double time() const {return t_;}
        const std::vector<std::string> &names() const {return names_;}
        void values(std::vector<double>&) const;             // of names(), at the present time
        // the channels a user looks at: those of output ... only, else all but the motions of the nodes of beams (names with ':')
        std::vector<int> selected() const;
        int input(const std::string &name) const;             // its index in c.inputs, -1: none
        void save_state(std::vector<double>&) const;
        bool load_state(const std::vector<double>&);

        coral_case c;

    private:
        std::unique_ptr<timeint> ti_;
        double t_ = 0.0;
        std::vector<std::string> names_;
    };
}

#endif
