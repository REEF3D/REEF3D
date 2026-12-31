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

#ifndef OUTPUT_FOLDER_H_
#define OUTPUT_FOLDER_H_

// An output folder is made when the first file goes into it, not at the start of the
// run: a run leaves no empty folders behind (outputs that are off, the LAGOON store
// instead of the files with P 18 1).

#include <string>
#include <sys/stat.h>
#include <sys/types.h>

// the folder, every level of it ("./A/B": ./A, then ./A/B); one that is there already stays as it is
inline void output_folder(const std::string &dir)
{
    for(size_t slash = dir.find('/', 1);; slash = dir.find('/', slash + 1))
    {
        const std::string level = dir.substr(0, slash);
        if(!level.empty() && level != "." && level != "..")
            mkdir(level.c_str(), 0777);
        if(slash == std::string::npos)
            break;
    }
}

// the folder of a file, before the file is opened (nothing for a file in the case folder)
inline void output_folder_of(const std::string &file)
{
    const size_t slash = file.find_last_of('/');
    if(slash == std::string::npos || slash == 0)
        return;
    output_folder(file.substr(0, slash));
}

#endif
