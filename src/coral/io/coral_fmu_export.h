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
// REEF3D::CORAL: a case as a Functional Mock-up Unit, FMI 2.0 for co-simulation (fmi-standard.org), for Simulink, OpenModelica,
// FMPy, the Open Simulation Platform, ...:
//
//   CORAL <input file> fmu <name.fmu>
//
// The FMU holds the input file with the files it names (resources/), the CORAL library (binaries/<platform>/coral.so or
// .dylib; built by make coral_fmu, looked for beside the executable, or in the variable CORAL_FMU_LIB) and the description of
// its variables (modelDescription.xml):
//   inputs    the values declared with the keyword input (io/coral_input_farm.h): current, wind, forces, hauling speeds,
//             drag of a net, the wanted position of a vehicle; held over a communication step
//   outputs   the channels of output ... only, else all but the motions of the nodes of beams
// The library is that of the machine it was built on (one platform per FMU). The state can be saved, set back and serialized.
// The archive is a zip without compression.

#ifndef CORAL_FMU_EXPORT_H_
#define CORAL_FMU_EXPORT_H_

#include<iosfwd>
#include<string>

namespace coral
{
    // value references: inputs from 0, outputs from this
    constexpr unsigned fmu_first_output = 100000;
    // names the case and the build: in the description, checked when the FMU is loaded
    std::string fmu_guid(const std::string &input);
    void write_fmu(const std::string &input, const std::string &fmu, const std::string &executable, std::ostream &log);
}

#endif
