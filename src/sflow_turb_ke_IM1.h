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

#ifndef SFLOW_TURB_KE_IM1_H_
#define SFLOW_TURB_KE_IM1_H_
#include <vector>

#include "sflow_turb_io.h"
#include "slice4.h"
#include "sliceint4.h"

class sflow_convection;
class sflow_diffusion;

using namespace std;

class sflow_turb_ke_IM1 final : public sflow_turb_io
{

public:
    void ckpt_fields(const std::function<void(const char *, char, double *)> &fd, const std::function<void(const char *, char, int *)> &fi) override
    {
        sflow_turb_io::ckpt_fields(fd, fi);
        fd("turb_ke_IM1_kn", 'S', kn.V);
        fd("turb_ke_IM1_en", 'S', en.V);
        fd("turb_ke_IM1_Pk", 'S', Pk.V);
        fd("turb_ke_IM1_S", 'S', S.V);
        fd("turb_ke_IM1_ustar", 'S', ustar.V);
        fd("turb_ke_IM1_cf", 'S', cf.V);
        fi("turb_ke_IM1_wallf", 'S', wallf.V);
    }
    sflow_turb_ke_IM1(lexer *);
    virtual ~sflow_turb_ke_IM1();

    void start(lexer *, fdm2D *, ghostcell *, sflow_diffusion *, solver2D *, ioflow *) override final;
    void ktimesave(lexer *, fdm2D *, ghostcell *) override final;
    void etimesave(lexer *, fdm2D *, ghostcell *) override final;

private:
    void Pk_update(lexer *, fdm2D *, ghostcell *);
    void ustar_update(lexer *, fdm2D *, ghostcell *);
    void fresh_cells(lexer *, fdm2D *);
    void turbulence_rate(lexer *);
    void kin_source(lexer *, fdm2D *);
    void eps_source(lexer *, fdm2D *);
    void eddyvisc(lexer *, fdm2D *, ghostcell *);
    void clearrhs(lexer *, fdm2D *);

    slice4 kn, en, Pk, S, ustar, cf, rk;
    sliceint4 wallf;
    double const ce1, ce2, sigk, sige, ceg;

    int gcval_kin, gcval_eps;
    const double pass1_max = 0.1;  // one pass of the k and eps solves when ce2 dt eps/k stays below this everywhere
    long npass1 = 0, nsteps = 0;
    std::vector<double> tk, te;  // transport part of the k and eps rows of the first pass
    void transport_save(lexer *, fdm2D *, std::vector<double> &);
    void transport_load(lexer *, fdm2D *, const std::vector<double> &);
    int count;
    double starttime;

    sflow_convection *pconvec;
    sflow_diffusion *pdiff;
};

#endif
