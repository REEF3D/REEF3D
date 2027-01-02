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

#ifndef WEATHER_SERIES_H_
#define WEATHER_SERIES_H_

#include"water_quality_laws.h"
#include<algorithm>
#include<fstream>
#include<sstream>
#include<string>
#include<vector>

/*--------------------------------------------------------------------
The weather over the water for the heat budget (water_quality::heat_flux): a file with lines
  t [s]   air temperature [deg C]   relative humidity [0..1]   cloud cover [0..1]   wind at 10 m [m/s]   sun [W/m2]
# comment. Linear in time, constant before the first and after the last line
SFLOW: sflow_transport (A 245, 'weather file'); NHFLOW: the tracers (A 600 2, A 615), file weather.dat
--------------------------------------------------------------------*/

class weather_series
{
public:
    bool read(const std::string &file)
    {
        std::ifstream f(file);
        std::string r;

        while(std::getline(f,r))
        {
            std::istringstream e(r.substr(0,r.find('#')));
            double a;
            water_quality::weather q;

            if(e>>a>>q.Ta>>q.rh>>q.cloud>>q.W>>q.sun)
            {
                if(!t.empty() && a<=t.back())
                return false;

                t.push_back(a);
                w.push_back(q);
            }
        }

        return !t.empty();
    }

    bool empty() const {return t.empty();}

    water_quality::weather at(double x) const
    {
        if(x<=t.front())
        return w.front();

        if(x>=t.back())
        return w.back();

        const size_t k = size_t(std::upper_bound(t.begin(),t.end(),x)-t.begin());
        const double f = (x-t[k-1])/(t[k]-t[k-1]);
        const water_quality::weather &a = w[k-1], &b = w[k];
        water_quality::weather m;
        m.Ta = a.Ta + f*(b.Ta-a.Ta);
        m.rh = a.rh + f*(b.rh-a.rh);
        m.cloud = a.cloud + f*(b.cloud-a.cloud);
        m.W = a.W + f*(b.W-a.W);
        m.sun = a.sun + f*(b.sun-a.sun);
        return m;
    }

private:
    std::vector<double> t;
    std::vector<water_quality::weather> w;
};

#endif
