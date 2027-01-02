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

// The NetCDF writer (src/netcdf_file.h): writes netcdf_file_test.nc, continues it and reads it back byte by byte;
// Regression/unit/netcdf_file_check.py reads the same file with scipy (an independent reader)
//   g++ -std=c++20 -O2 -I src Regression/unit/netcdf_file_test.cpp src/netcdf_file.cpp -o t && ./t && python3 Regression/unit/netcdf_file_check.py

#include"netcdf_file.h"
#include<cstdio>

static void define(netcdf_file &f, int &t, int &x, int &h, int &d)
{
    f.att(-1,"Conventions","CF-1.8");
    const int dt = f.dim("time",0), dy = f.dim("y",3), dx = f.dim("x",5);
    t = f.var("time",'d',{dt});
    f.att(t,"units","seconds since 2000-01-01 00:00:00");
    x = f.var("x",'d',{dx});
    h = f.var("water_level",'f',{dt,dy,dx});
    f.att(h,"_FillValue",9.969209968386869e36,'f');
    f.att(h,"units","m");
    d = f.var("odd",'f',{dt,dx});
}

int main()
{
    int t,x,h,d,bad=0;

    {
        netcdf_file f;
        define(f,t,x,h,d);
        if(!f.create("netcdf_file_test.nc")) ++bad;
        double X[5] = {0.5,1.5,2.5,3.5,600000.123456789};
        f.put(x,-1,X,5);

        for(int r=0; r<3; ++r)
        {
            float v[15], w[5];
            for(int q=0; q<15; ++q) v[q] = float(100*r+q);
            for(int q=0; q<5; ++q) w[q] = float(-r-0.1*q);
            const double s = 60.0*r;
            f.put(h,r,v,15);
            f.put(d,r,w,5);
            f.put(t,r,&s,1);
            f.end_record(r);
        }
    }

    {
        // a second run goes on from t = 100: records 0 and 1 stay
        netcdf_file f;
        define(f,t,x,h,d);
        if(!f.reopen("netcdf_file_test.nc")) ++bad;
        if(f.records()!=3 || f.get(t,2)!=120.0 || f.get(h,2)!=200.0) ++bad;

        int r = 0;
        while(r<f.records() && f.get(t,r)<100.0) ++r;
        if(r!=2) ++bad;

        for(; r<5; ++r)
        {
            float v[15], w[5];
            for(int q=0; q<15; ++q) v[q] = float(1000*r+q);
            for(int q=0; q<5; ++q) w[q] = float(r);
            const double s = 60.0*r+1.0;
            f.put(h,r,v,15);
            f.put(d,r,w,5);
            f.put(t,r,&s,1);
            f.end_record(r);
        }
    }

    {
        // other definitions: not the same file
        netcdf_file f;
        f.dim("time",0);
        if(f.reopen("netcdf_file_test.nc")) ++bad;
    }

    std::printf("%s\n",bad==0 ? "all ok" : "FAILED");
    return bad;
}
