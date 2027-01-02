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
Authors: Hans Bihs, Tobias Martin
--------------------------------------------------------------------*/

#ifndef WENO_HJ_DF_NUG_H_
#define WENO_HJ_DF_NUG_H_

#include"convection.h"
#include<vector>
#include"weno_nug_func.h"
#include"weno_row.h"

class flux;

using namespace std;

class weno_hj_df_nug final : public convection, public weno_nug_func
{
public:
	weno_hj_df_nug(lexer*);
	virtual ~weno_hj_df_nug();

	void start(lexer*,fdm*,field&,int,field&,field&,field&) override final;

private:
    void rows4(lexer*, fdm*, field&, field&, field&, field&, const unsigned char*);
    std::vector<double> work, rcz;
    weno_row::differences diff;

    double aij(lexer*, fdm*, field&, int,field&,field&,field&,double*,double*,double*);

	double fx(lexer*, fdm*, field&, field&, int, double);
	double fy(lexer*, fdm*, field&, field&, int, double);
	double fz(lexer*, fdm*, field&, field&, int, double);
    
    void iqmin_0(lexer*, fdm*, field&, field&, int);
	void jqmin_0(lexer*, fdm*, field&, field&, int);
	void kqmin_0(lexer*, fdm*, field&, field&, int);
	void iqmax_0(lexer*, fdm*, field&, field&, int);
	void jqmax_0(lexer*, fdm*, field&, field&, int);
	void kqmax_0(lexer*, fdm*, field&, field&, int);
    
	void iqmin_1(lexer*, fdm*, field&, field&, int);
	void jqmin_1(lexer*, fdm*, field&, field&, int);
	void kqmin_1(lexer*, fdm*, field&, field&, int);
	void iqmax_1(lexer*, fdm*, field&, field&, int);
	void jqmax_1(lexer*, fdm*, field&, field&, int);
	void kqmax_1(lexer*, fdm*, field&, field&, int);
    
    void iqmin_2(lexer*, fdm*, field&, field&, int);
	void jqmin_2(lexer*, fdm*, field&, field&, int);
	void kqmin_2(lexer*, fdm*, field&, field&, int);
	void iqmax_2(lexer*, fdm*, field&, field&, int);
	void jqmax_2(lexer*, fdm*, field&, field&, int);
	void kqmax_2(lexer*, fdm*, field&, field&, int);
    
    void iqmin_3(lexer*, fdm*, field&, field&, int);
	void jqmin_3(lexer*, fdm*, field&, field&, int);
	void kqmin_3(lexer*, fdm*, field&, field&, int);
	void iqmax_3(lexer*, fdm*, field&, field&, int);
	void jqmax_3(lexer*, fdm*, field&, field&, int);
	void kqmax_3(lexer*, fdm*, field&, field&, int);
    
    void iqmin_4(lexer*, fdm*, field&, field&, int);
	void jqmin_4(lexer*, fdm*, field&, field&, int);
	void kqmin_4(lexer*, fdm*, field&, field&, int);
	void iqmax_4(lexer*, fdm*, field&, field&, int);
	void jqmax_4(lexer*, fdm*, field&, field&, int);
	void kqmax_4(lexer*, fdm*, field&, field&, int);
    
    void iqmin_5(lexer*, fdm*, field&, field&, int);
	void jqmin_5(lexer*, fdm*, field&, field&, int);
	void kqmin_5(lexer*, fdm*, field&, field&, int);
	void iqmax_5(lexer*, fdm*, field&, field&, int);
	void jqmax_5(lexer*, fdm*, field&, field&, int);
	void kqmax_5(lexer*, fdm*, field&, field&, int);
    
    void iqmin_6(lexer*, fdm*, field&, field&, int);
	void jqmin_6(lexer*, fdm*, field&, field&, int);
	void kqmin_6(lexer*, fdm*, field&, field&, int);
	void iqmax_6(lexer*, fdm*, field&, field&, int);
	void jqmax_6(lexer*, fdm*, field&, field&, int);
	void kqmax_6(lexer*, fdm*, field&, field&, int);


	double L,grad;

    
    double ivel2,jvel2,kvel2;
    double iadvec,jadvec,kadvec;
    
    double *DX,*DY,*DZ;
    
    flux *pflux;
    
    //---
    void is();
	void alpha();
	void weight();
    
    double is1,is2,is3;
	double alpha1,alpha2,alpha3;
	double w1,w2,w3;
    
    const double tttw,fourth,tenth;
	const double sixten,treten;
	const double epsilon;
};

#endif
