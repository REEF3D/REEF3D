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

#ifndef WATER_QUALITY_LAWS_H_
#define WATER_QUALITY_LAWS_H_

#include<algorithm>
#include<cmath>

/*--------------------------------------------------------------------
Water quality and mud: the laws of sflow_transport (A 245). No lexer, no MPI: unit test
Regression/unit/water_quality_laws_test.cpp. Rates per day, temperatures in deg C, concentrations in g/m3 (= mg/l) unless noted
--------------------------------------------------------------------*/

namespace water_quality
{
    // rate at the temperature T from the rate at 20 deg C
    inline double arrhenius(double k20, double theta, double T) {return k20*std::pow(theta,T-20.0);}

    // -- oxygen ------------------------------------------------------------------------------------------------------
    // saturation [g/m3] at one atmosphere, S in psu (Benson and Krause 1984, as in APHA Standard Methods)
    inline double oxygen_saturation(double T, double S)
    {
        const double K = T+273.15;
        return std::exp(-139.34411 + 1.575701e5/K - 6.642308e7/(K*K) + 1.243800e10/(K*K*K) - 8.621949e11/(K*K*K*K)
                        - S*(1.7674e-2 - 10.754/K + 2140.7/(K*K)));
    }

    // reaeration by the flow at 20 deg C [1/day], U [m/s], h [m]
    inline double oconnor_dobbins(double U, double h) {return 3.93*std::sqrt(U)/std::pow(h,1.5);}
    inline double churchill(double U, double h)       {return 5.026*U/std::pow(h,1.67);}
    inline double owens_gibbs(double U, double h)     {return 5.32*std::pow(U,0.67)/std::pow(h,1.85);}

    // the choice of Covar (1976)
    inline double covar(double U, double h)
    {
        if(h<0.61)
        return owens_gibbs(U,h);

        return h>3.45*std::pow(U,2.5) ? oconnor_dobbins(U,h) : churchill(U,h);
    }

    // reaeration by the wind, transfer velocity [m/day], W [m/s] at 10 m (Banks and Herrera 1977)
    inline double banks_herrera(double W) {return std::max(0.728*std::sqrt(W) - 0.317*W + 0.0372*W*W,0.0);}

    // -- bacteria ----------------------------------------------------------------------------------------------------
    // decay of coliforms [1/day] (Mancini 1978): S in psu (35: sea water), I0 the light at the surface [W/m2] (his langley
    // per hour is 11.63 W/m2), ke the extinction [1/m], over the depth h [m]
    inline double mancini(double T, double S, double I0, double ke, double h)
    {
        const double x = ke*h;
        const double f = x>1.0e-6 ? (1.0-std::exp(-x))/x : 1.0;
        return (0.8 + 0.6*S/35.0)*std::pow(1.07,T-20.0) + I0/11.63*f;
    }

    // -- heat --------------------------------------------------------------------------------------------------------
    struct weather
    {
        double Ta = 15.0;       // air temperature [deg C]
        double rh = 0.8;        // relative humidity [-]
        double cloud = 0.0;     // cloud cover [0..1]
        double W = 0.0;         // wind [m/s]
        double sun = 0.0;       // solar radiation at the surface [W/m2]
    };

    // saturation vapour pressure [mmHg]
    inline double vapour(double T) {return 4.596*std::exp(17.27*T/(237.3+T));}

    // heat into the water [W/m2] at its surface temperature T: sun (albedo 0.06), long waves from the sky (Swinbank 1963,
    // clouds 1 + 0.17 C^2, 3 % reflected) and back, evaporation and conduction with the wind function of Edinger et al. (1974)
    inline double heat_flux(double T, const weather &m)
    {
        const double sig = 5.67e-8, Ka = m.Ta+273.15, Kw = T+273.15;
        const double f = 9.2 + 0.46*m.W*m.W;    // [W/m2/mmHg]
        const double sun = 0.94*m.sun;
        const double sky = 0.97*9.37e-6*Ka*Ka*sig*Ka*Ka*Ka*Ka*(1.0 + 0.17*m.cloud*m.cloud);
        const double back = 0.97*sig*Kw*Kw*Kw*Kw;
        const double evap = f*(vapour(T) - m.rh*vapour(m.Ta));
        const double cond = 0.47*f*(T-m.Ta);
        return sun + sky - back - evap - cond;
    }

    inline double heat_flux_dT(double T, const weather &m) {return (heat_flux(T+0.05,m) - heat_flux(T-0.05,m))/0.1;}

    // the temperature after dt of a water column of depth h: rho c h dT/dt = Q(T), implicit
    inline double heat_step(double T0, double h, double dt, const weather &m, double rhoc)
    {
        double T = T0;
        const double a = dt/(rhoc*std::max(h,1.0e-3));

        for(int q=0; q<20; ++q)
        {
            const double r = T - T0 - a*heat_flux(T,m);
            const double d = r/(1.0 - a*std::min(heat_flux_dT(T,m),0.0));
            T -= d;
            if(std::fabs(d)<1.0e-9)
            break;
        }

        return T;
    }

    // -- mud: concentrations in kg/m3, stresses in N/m2 --------------------------------------------------------------
    struct mud
    {
        double ws = 1.0e-3;                 // settling velocity [m/s], or with floc:
        double k = 0.0, m = 1.0;            // flocs: ws = k C^m [m/s] ...
        double cf = 5.0, cgel = 80.0;       // ... up to C = cf, above it hindered to zero at the gelling concentration
        double a = 0.0, b = 0.0;            // turbulence (van Leussen 1994): (1 + a G)/(1 + b G^2), G [1/s]
        double taud = 1.0e10;               // critical stress for deposition (Krone); large: deposition always (Winterwerp)
        bool teeter = false;                // near-bed concentration of Teeter (1986)
    };

    inline double settling(const mud &q, double C, double G)
    {
        if(C>=q.cgel)
        return 0.0;

        double w = q.k>0.0 ? q.k*std::pow(std::max(std::min(C,q.cf),0.0),q.m) : q.ws;

        if(C>q.cf)
        w *= std::pow((1.0-C/q.cgel)/(1.0-q.cf/q.cgel),4.65);

        return w*(1.0 + q.a*G)/(1.0 + q.b*G*G);
    }

    // deposition velocity: D = vd C
    inline double deposition(const mud &q, double C, double tau, double us, double h, double G)
    {
        const double pd = std::max(1.0-tau/q.taud,0.0), ws = settling(q,C,G);

        if(!q.teeter)
        return ws*pd;

        // near-bed over mean concentration 1 + Pe/(1.25 + 4.75 pd^2.5), Pe = 6 ws/(kappa u*)
        const double Pe = 6.0*ws/(0.4*std::max(us,1.0e-4));
        return ws*pd*std::min(1.0 + Pe/(1.25 + 4.75*std::pow(pd,2.5)),std::max(h/0.05,1.0));
    }

    // wave number of linear theory: omega^2 = g k tanh(k h)
    inline double wave_number(double T, double h, double g)
    {
        const double w = 6.283185307179586/T, a = w*w*h/g;
        double x = a<1.0 ? std::sqrt(a) : a;                // x = k h, Newton

        for(int q=0; q<30; ++q)
        {
            const double t = std::tanh(x), d = (x*t-a)/(t + x*(1.0-t*t));
            x -= d;
            if(std::fabs(d)<1.0e-12*x)
            break;
        }

        return x/h;
    }

    // stress of waves on the bed: amplitude U of the orbital velocity [m/s], period T, z0 (Soulsby 1997: fw = 1.39 (A/z0)^-0.52)
    inline double wave_stress(double U, double T, double z0, double rho)
    {
        if(!(U>0.0) || !(T>0.0))
        return 0.0;

        return 0.5*rho*std::min(1.39*std::pow(std::max(U*T/6.283185307179586/z0,1.0e-6),-0.52),0.3)*U*U;
    }

    // the largest stress of a wave cycle with a current (Soulsby 1997, DATA13), c the cosine between them
    inline double wave_current(double tc, double tw, double c)
    {
        if(!(tw>0.0))
        return tc;

        const double tm = tc*(1.0 + 1.2*std::pow(tw/(tc+tw),3.2));
        const double a = tm + tw*std::fabs(c), b = tw*std::sqrt(std::max(1.0-c*c,0.0));
        return std::sqrt(a*a + b*b);
    }

    // erosion [kg/m2/s] (Partheniades): M (tau/taue - 1)
    inline double erosion(double tau, double taue, double M) {return tau>taue ? M*(tau/taue-1.0) : 0.0;}
}

#endif
