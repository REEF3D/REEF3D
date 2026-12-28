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

// The drag of vegetation (src/vegetation_law.h) against Baptist et al. (2007), written out as in the paper
//   g++ -std=c++20 -O2 -I src Regression/unit/vegetation_law_test.cpp -o t && ./t

#include"vegetation_law.h"
#include<cstdio>
#include<initializer_list>

static int bad = 0;

static void check(const char *what, double a, double b, double tol)
{
    const bool ok = std::fabs(a-b)<=tol*(std::fabs(b)+1.0e-300);
    if(!ok) ++bad;
    std::printf("%-58s %14.8g %14.8g %s\n",what,a,b,ok ? "ok" : "FAILED");
}

int main()
{
    using namespace vegetation_law;
    const double g = 9.81, n = 0.03, CD = 1.0, D = 0.01, m = 100.0, hv = 1.0, K = 0.5*CD*m*D;
    auto cb = [&](double h) {return g*n*n/std::cbrt(h);};

    // emergent: C_r = sqrt(1/(1/C_b^2 + C_D m D h/(2g)))
    double h = 0.6, Cb = std::cbrt(std::sqrt(h))/n;
    double Cr = std::sqrt(1.0/(1.0/(Cb*Cb) + CD*m*D*h/(2.0*g)));
    check("emergent: Chezy of Baptist",std::sqrt(g/resistance(cb(h),h,K,hv,false)),Cr,1.0e-12);

    // submerged: with sqrt(g)/kappa ln(h/hv)
    for(double q : {1.2,2.0,5.0,20.0})
    {
    h = q;
    Cb = std::pow(h,1.0/6.0)/n;
    Cr = std::sqrt(1.0/(1.0/(Cb*Cb) + CD*m*D*hv/(2.0*g))) + std::sqrt(g)/0.4*std::log(h/hv);
    check("submerged: Chezy of Baptist",std::sqrt(g/resistance(cb(h),h,K,hv,false)),std::fmin(Cr,Cb),1.0e-12);
    }

    // continuous at the tops, no plants: the bed, plain: K hv
    check("continuous at h = hv",resistance(cb(1.0),1.0+1.0e-9,K,hv,false),resistance(cb(1.0),1.0,K,hv,false),1.0e-7);
    check("no plants",resistance(0.004,2.0,0.0,1.0,false),0.004,0.0);
    check("plain law",resistance(0.004,3.0,K,hv,true),0.004+K*hv,1.0e-15);

    // the bed below the plants: tau_b = rho g h i (c_b/(c_b + K hv)) for the slope i of uniform flow, h > hv in the part
    // of the depth the plants carry:  u_v^2 = h g i/(c_b + K hv), U^2 = h g i/c
    h = 3.0;
    const double i = 1.0e-3, c = resistance(cb(h),h,K,hv,false), U2 = h*g*i/c, uv2 = h*g*i/(cb(h)+K*hv);
    check("bed shear stress below the plants",cb(h)*U2*bed_share(cb(h),h,K,hv,false),cb(h)*uv2,1.0e-12);
    check("bed share, emergent",bed_share(cb(0.5),0.5,K,hv,false),1.0,0.0);

    check("layer below the tops",layer_share(0.1,0.3,1.0),1.0,0.0);
    check("layer with the tops",layer_share(0.8,1.2,1.0),0.5,1.0e-12);
    check("layer above the tops",layer_share(1.0,1.2,1.0),0.0,0.0);

    std::printf("%s\n",bad==0 ? "all ok" : "FAILED");
    return bad;
}
