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
Author: Ahmet Soydan
--------------------------------------------------------------------*/

#include"nhflow_srchull.h"
#include"lexer.h"
#include"ghostcell.h"
#include<cstdlib>
#include<iostream>

namespace nhflow_srchull
{
    std::vector<double> q;
    std::vector<double> cv1, cv2, cv3;
    std::vector<double> wfx, wfy, fcx, fcy;
    std::vector<double> gb;
    std::vector<double> held;
    std::vector<double> sw1, sw2, sm1, sm2, sl1, sl2, sr1, sr2, sh, sb;
    double x13_mx = 0.0, x13_mz = 0.0, x13_adt = 1.0, x13_dv = 0.0;
    
    bool active()
    {
        static const bool on = getenv("NHF_SRC")!=nullptr;
        return on;
    }
    
    // the sources stand in the water level, the sigma velocity, the momentum and the pressure; without one of them the run
    // goes on with a wrong balance of the water and no other sign of it
    void check(lexer *p, ghostcell *pgc)
    {
        if(!active())
        return;
        
        const bool curv = p->geo_curv==1;
        const bool rk3 = p->A510==3 && p->A534!=1;
        
        if(curv && p->mpirank==0)
        std::cout<<"!!! NHFLOW source hull (NHF_SRC): not available on a curvilinear grid (G 50), the sigma velocity has no source term there !!!"<<std::endl;
        
        if(rk3 && p->mpirank==0)
        std::cout<<"!!! NHFLOW source hull (NHF_SRC): not available with RK3 (A 510 3), the water level has no source term there; use A 510 2 !!!"<<std::endl;
        
        if(curv || rk3)
        pgc->final(true);
    }
    
    double stream()
    {
        static const double us = getenv("NHF_SRC")!=nullptr ? atof(getenv("NHF_SRC")) : 0.0;
        return us;
    }
    
    int feedback()
    {
        static const int o = getenv("NHF_SRC_FB")!=nullptr ? atoi(getenv("NHF_SRC_FB")) : 0;
        return o;
    }
    
    int opt()
    {
        static const int o = getenv("NHF_SRC_OPT")!=nullptr ? atoi(getenv("NHF_SRC_OPT")) : 0;
        return o;
    }
    
    double k1()
    {
        static const double k = getenv("NHF_SRC_K")!=nullptr ? atof(getenv("NHF_SRC_K")) : 0.0;
        return k;
    }
    
    bool water()
    {
        static const bool w = getenv("NHF_SRC")!=nullptr && getenv("NHF_SRC_WATER")!=nullptr && atoi(getenv("NHF_SRC_WATER"))>0;
        return w;
    }
    
    bool mirror()
    {
        static const bool m = getenv("NHF_SRC")!=nullptr && getenv("NHF_SRC_FORCE")!=nullptr && atoi(getenv("NHF_SRC_FORCE"))==3;
        return m;
    }
    
    int wallp()
    {
        static const int w = (getenv("NHF_SRC")!=nullptr && getenv("NHF_SRC_WALL")!=nullptr && atoi(getenv("NHF_SRC_WALL"))==5)
                             ? (getenv("NHF_SRC_WALLP")!=nullptr ? atoi(getenv("NHF_SRC_WALLP")) : 1) : 0;
        return w;
    }

    int wallu()
    {
        static const int w = wallp()!=0 ? (getenv("NHF_SRC_WALLU")!=nullptr ? atoi(getenv("NHF_SRC_WALLU")) : 1) : -1;
        return w;
    }
    
    bool pheld()
    {
        static const bool h = getenv("NHF_SRC")!=nullptr && getenv("NHF_SRC_PHELD")!=nullptr && atoi(getenv("NHF_SRC_PHELD"))>0;
        return h;
    }

    int pheldm()
    {
        static const int m = pheld() ? atoi(getenv("NHF_SRC_PHELD")) : 0;
        return m;
    }

    int wallm()
    {
        static const int m = (pheld() && getenv("NHF_SRC_WALL")!=nullptr && atoi(getenv("NHF_SRC_WALL"))==4
                              && getenv("NHF_SRC_WALLM")!=nullptr) ? atoi(getenv("NHF_SRC_WALLM")) : 0;
        return m;
    }

    bool wrel()
    {
        static const bool w = pheld() && getenv("NHF_SRC_WALL")!=nullptr && atoi(getenv("NHF_SRC_WALL"))==4
                              && getenv("NHF_SRC_WREL")!=nullptr && atoi(getenv("NHF_SRC_WREL"))>0;
        return w;
    }

    double qv()
    {
        static const double t = getenv("NHF_SRC_QV")!=nullptr ? atof(getenv("NHF_SRC_QV")) : 0.0;
        return t;
    }
}
