/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

#ifndef REINIDISC_F_H_
#define REINIDISC_F_H_

#include"reinidisc.h"
#include"weno_row.h"
#include"ddweno_nug.h"
#include"field.h"
#include<vector>

using namespace std;

class reinidisc_f final : public reinidisc, public ddweno_nug
{
public:
	// tie > 0: one-sided slopes below tie count as zero (the upwind direction of a cell on a
	// symmetry plane of the level set does not follow the round-off of its neighbours)
	reinidisc_f(lexer* p, bool fixed_interface=false, double tie=0.0);
	virtual ~reinidisc_f();
	void start(lexer*, fdm*, ghostcell*, field&, field&, int) override final;
	// the fluid cells (flag4 > 0) of the box b = is, ie, js, je, ks, ke only; L elsewhere untouched
	void start_box(lexer*, fdm*, ghostcell*, field&, field&, const int*);
	// the cells of start with ipol 4 that the mask marks; L 0 in the others
	void start_mask(lexer*, fdm*, ghostcell*, field&, field&, const unsigned char*);
	// One stage of the reinitialisation (reini_RK3) in one pass over the cells of start with ipol 4,
	// L not stored: s 0: fo = f0 + dt L(fs),  s 1: fo = 3/4 f0 + 1/4 fs + 1/4 dt L(fs),
	// s 2: fo = 1/3 f0 + 2/3 fs + 2/3 dt L(fs) (fo may be f0: of f0 only the cell itself is read).
	// m: the cells the mask marks (F 48), L 0 in the others; nullptr: all.  The values are bitwise
	// those of start or start_mask followed by the update.
	void stage(lexer*, fdm*, ghostcell*, field &f0, field &fs, field &fo, field &dt, int s, const unsigned char *m);
	// F 99: the zero level of f (the field before the reinitialisation, with its ghost cells) is held in
	// lval: the forcing HCR-2 (Hartmann et al. 2010); nullptr: not
	void hold(const double *f) {held=f;}
	double tie_slope() const {return tie;}
	// L of the cells of a list (their numbers in the field), in threads (host_threads.h)
	void start_list(lexer*, const field &f, const std::vector<int> &cell, std::vector<double> &L) const;
	
private:
	// L of a cell, and of the row of cells i,j,k0..k1-1 into rL (the same values; after row_begin)
	double lval(lexer*, fdm*, field&);
	double lval_at(lexer*, const double *F, int i, int j, int k) const;
	void row_begin(lexer*, const field&, int k0, int k1);
	void lrow(lexer*, field&, int k0, int k1);
	bool flat_row(lexer*, const double*, int n);
	template<class W, class O> void column(lexer*, field&, int k0, int k1, const W &want, const O &out);
	std::vector<double> rL, rwork, rcz;
	bool zsame = false;
	weno_row::differences diff;
    
    const bool fixed_interface;
    const double *held=nullptr;
    double hold_term(lexer*, const double *F, const double *H) const;
    const double tie;
};

#endif
