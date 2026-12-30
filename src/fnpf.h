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

#ifndef FNPF_H_
#define FNPF_H_

#include<functional>
#include<vector>

class lexer;
class fdm_fnpf;
class ghostcell;
class solver;
class convection;
class ioflow;
class reini;
class fnpf_amr;
class fnpf_body;
class fnpf_fsf;

using namespace std;

class fnpf
{
public:
	virtual void start(lexer*, fdm_fnpf*, ghostcell*, solver*, convection*, ioflow*, reini*)=0;
    virtual void ini(lexer*, fdm_fnpf*, ghostcell*, ioflow*, reini*)=0;
    virtual void inidisc_step1(lexer*, fdm_fnpf*, ghostcell*, ioflow*, solver*)=0;
    virtual void inidisc_step2(lexer*, fdm_fnpf*, ghostcell*, ioflow*, solver*)=0;
    virtual void ini_wetdry(lexer*, fdm_fnpf*, ghostcell*)=0;
    
    // mesh refinement (G 1): the time stepping couples level 0 with the patches
    virtual void attach_amr(fnpf_amr*) {}
    // the resolved bodies (X 10), nullptr without (checkpoints)
    virtual fnpf_body* body() {return nullptr;}
    // checkpoints (P 48, I 45): what the time scheme takes from the step before; before writing the arrays (ckpt_pull:
    // from the device), its numbers
    virtual void ckpt_pull() {}
    virtual void ckpt_fields(const std::function<void(const char*, char, double*)>&) {}
    virtual void ckpt_state(std::vector<double>&) const {}
    virtual void ckpt_restore(const std::vector<double>&) {}
    // the free surface conditions with the breaking model of level 0 (checkpoints)
    virtual fnpf_fsf* fsf() {return nullptr;}

};

#endif
