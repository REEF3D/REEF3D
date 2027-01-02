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

// The laws of water quality and mud (src/water_quality_laws.h) against published values and exact solutions
//   g++ -std=c++20 -O2 -I src Regression/unit/water_quality_laws_test.cpp -o t && ./t

#include"water_quality_laws.h"
#include<cstdio>

static int bad = 0;

static void check(const char *what, double a, double b, double tol)
{
    const bool ok = std::fabs(a-b)<=tol*(std::fabs(b)+1.0e-300);
    if(!ok) ++bad;
    std::printf("%-62s %14.8g %14.8g %s\n",what,a,b,ok ? "ok" : "FAILED");
}

int main()
{
    using namespace water_quality;

    // APHA Standard Methods, table 4500-O:I: 14.62 (0 C), 11.29 (10), 9.09 (20), 7.56 (30) mg/l in fresh water, and at a
    // chlorinity of 20 (S 36.1): 7.35 at 20 C (1 % of it)
    check("oxygen saturation 0 C",oxygen_saturation(0.0,0.0),14.62,1.0e-3);
    check("oxygen saturation 10 C",oxygen_saturation(10.0,0.0),11.29,1.0e-3);
    check("oxygen saturation 20 C",oxygen_saturation(20.0,0.0),9.09,1.0e-3);
    check("oxygen saturation 30 C",oxygen_saturation(30.0,0.0),7.56,1.0e-3);
    check("oxygen saturation 20 C, sea water",oxygen_saturation(20.0,36.1),7.35,1.0e-2);

    // Covar: the three formulas meet at the borders within the scatter; the choice itself
    check("Covar, shallow",covar(0.5,0.4),owens_gibbs(0.5,0.4),0.0);
    check("Covar, slow and deep",covar(0.3,2.0),oconnor_dobbins(0.3,2.0),0.0);
    check("Covar, fast",covar(1.5,2.0),churchill(1.5,2.0),0.0);

    // Mancini at 20 C in fresh water without light: 0.8 per day; sea water 1.4
    check("bacteria, dark, fresh",mancini(20.0,0.0,0.0,1.0,2.0),0.8,1.0e-12);
    check("bacteria, dark, sea",mancini(20.0,35.0,0.0,1.0,2.0),1.4,1.0e-12);

    // vapour pressure: 17.54 mmHg at 20 C, 4.58 at 0 C
    check("vapour pressure 20 C (the formula: 0.3 %)",vapour(20.0),17.54,4.0e-3);

    // the heat budget: the implicit step ends at the temperature without a net flux, and follows the exchange coefficient near it
    weather w;
    w.Ta = 18.0; w.rh = 0.6; w.cloud = 0.4; w.W = 3.0; w.sun = 200.0;
    double T = 5.0;
    for(int k=0; k<4000; ++k)
    T = heat_step(T,2.0,3600.0,w,4.184e6);
    check("heat: flux at the equilibrium temperature (W/m2)",1.0+heat_flux(T,w),1.0,1.0e-6);

    const double Kx = -heat_flux_dT(T,w), a = Kx/(4.184e6*2.0);
    double Tn = T+0.01;
    for(int k=0; k<1000; ++k)
    Tn = heat_step(Tn,2.0,360.0,w,4.184e6);
    check("heat: decay towards it",(Tn-T)/0.01,std::exp(-a*360000.0),2.0e-3);

    // mud
    mud q;
    q.k = 1.0e-3; q.m = 1.0;
    check("flocs: k C^m",settling(q,2.0,0.0),2.0e-3,1.0e-12);
    check("flocs: continuous at the start of the hindered range",settling(q,5.0+1.0e-9,0.0),settling(q,5.0,0.0),1.0e-6);
    check("flocs: none settles at the gelling concentration",1.0+settling(q,80.0,0.0),1.0,0.0);
    check("erosion of Partheniades",erosion(0.6,0.2,1.0e-4),2.0e-4,1.0e-12);
    q = mud();
    q.ws = 1.0e-3; q.taud = 0.1;
    check("deposition of Krone",deposition(q,0.1,0.05,0.007,2.0,0.0),0.5e-3,1.0e-12);

    // waves on the bed
    const double kw = wave_number(5.0,3.0,9.81), om = 2.0*3.14159265358979/5.0;
    check("dispersion relation",9.81*kw*std::tanh(3.0*kw),om*om,1.0e-10);
    check("... shallow",wave_number(200.0,1.0,9.81),2.0*3.14159265358979/200.0/std::sqrt(9.81),1.0e-3);
    check("wave stress of Soulsby",wave_stress(0.5,6.0,1.0e-4,1000.0),0.5*1000.0*1.39*std::pow(0.5*6.0/(2.0*3.14159265358979)/1.0e-4,-0.52)*0.25,1.0e-6);
    check("waves alone, across, no waves",wave_current(0.0,1.5,0.3),1.5,1.0e-12);
    check("... across the current",wave_current(1.0,1.0,0.0),std::sqrt(1.0+std::pow(1.0+1.2*std::pow(0.5,3.2),2.0)),1.0e-12);
    check("... no waves",wave_current(0.7,0.0,1.0),0.7,0.0);

    std::printf("%s\n",bad==0 ? "all ok" : "FAILED");
    return bad;
}
