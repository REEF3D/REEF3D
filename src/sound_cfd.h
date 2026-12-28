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

#ifndef SOUND_CFD_H_
#define SOUND_CFD_H_

#include"sound_field.h"
#include"increment.h"
#include<fstream>
#include<string>
#include<vector>

class lexer;
class fdm;
class ghostcell;
class reefckpt;
class sixdof;

//  Underwater sound in REEF3D::CFD (W 60 1): the acoustic solver sound_field on its own grid, over every time step of the
//  flow in steps of the sound, with the sources of sound_sources.dat (keywords in sound_field.h; and "water c rho",
//  "grid x0 x1 y0 y1 z0 z1 dx", "surface z | none", "bed z rho c", "probe x y z", "ear a_lo a_hi", "bodies rigid | soft | moving | none"). Without a "grid" it has the
//  extent of the flow and its cell size; it may be much larger (a pile far from the fish).
//  The flow gives it, where the two overlap, the free surface (p = 0), the solids (rigid) and the topography (the
//  sea bed of "bed", else rigid), at the start of a sound and every tenth of a second while it lasts; the sources of the kind
//  "force" are the forces of a structure in the flow. The floating bodies (X 10) are in the sound at every step of the
//  flow: rigid (default), "soft" for a thin hull full of air, or "moving": rigid, and the water hears their motion all the
//  time (a hull that heaves; the sound is then computed throughout). Their velocity is that at the start of the step: it
//  follows the flow by one step. Slow motions (w^2 r/g not >> 1) also make waves, which are in the flow, not in the sound. A fish (X 195) is transparent to the sound: its tissue is as dense as water, and the
//  wavelengths are longer than it.
//  A body with a brain (X 193) hears it: an ear at its head (sound_ear), the senses of 6DOF_brain.
//  Output: REEF3D_CFD_Sound/REEF3D_sound_probe_<n>.dat every step of the sound, REEF3D_sound_probes.dat the levels of the
//  probes and of the ears so far, at the end of every sound and of the run; REEF3D_sound_map_<rank>.dat at the end of the run

class sound_cfd : public increment
{
public:
    sound_cfd(lexer*, fdm*, ghostcell*, sixdof*);
    virtual ~sound_cfd() = default;

    void step(lexer*, fdm*, ghostcell*);                             // over the time step that the flow is about to do
    void finish(lexer*);                                     // the end of the run

    // the ear of a body: its number, its place, what it heard
    int add_ear();
    void move_ear(int n, double x, double y, double z) {field_->move_probe(ear_id_[n],x,y,z);}
    sound_ear &ear(int n) {return ears_[n];}
    // the levels a fish flees from [m/s^2], in the infrasound (< 20 Hz) and in the audible band (0: it does not)
    double flee_lo() const {return flo_;}
    double flee_hi() const {return fhi_;}

    void ckpt_write(reefckpt&) const;
    void ckpt_read(lexer*, reefckpt&);

    static sound_cfd *inst;                                  // the sound of the run (nullptr: W 60 0)

private:
    void geometry(lexer*, fdm*, ghostcell*);
    void bodies(lexer*);
    void levels(lexer*);

    sound_field *field_ = nullptr;
    sixdof *p6dof_;                                          // the bodies of the flow
    std::vector<sound_ear> ears_, hydro_;
    std::vector<int> ear_id_, hyd_id_;
    std::vector<std::ofstream*> out_;
    std::vector<std::array<double,3> > hpos_;
    double flo_ = 0.01, fhi_ = 0.0, tgeo_ = -1.0e30;
    bool sounding_ = false, bed_ = false;
    int nsteps_ = 0, kind_ = 0;
    bool told_ = false;
};

#endif
