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


#ifndef SFLOW_SUBGRID_TABLE_H_
#define SFLOW_SUBGRID_TABLE_H_

#include<algorithm>
#include<cmath>
#include<vector>

/*--------------------------------------------------------------------
Subgrid bathymetry of SFLOW (sflow_subgrid.h): the fine bed levels of the cells and of the faces, sorted. No lexer or
MPI dependency.

A table is the set of bed levels z_k with the share w_k of the cell area (of the face length), sorted from the lowest up:
  volume   V(e) = sum_k w_k max(e - z_k, 0)     water per area [m] at the level e (face: flow area per length)
  share    p(e) = sum of w_k with z_k <= e      wet share, dV/de; V is convex and piecewise linear
  level    e(V)                                 its exact inverse
  convey   sum_k w_k max(e - z_k, 0)^(5/3)      conveyance times n per length (Manning), one slope over the section

More than LEV levels are joined: the lowest one on its own, the others in groups of the same area, each with its mean: the volume of a cell
that is wet all over stays exact
--------------------------------------------------------------------*/

class sflow_subgrid_table
{
public:
    static const int LEV = 50;

    void clear() {off.assign(1,0); z.clear(); W.clear(); S.clear(); z0.clear(); var.clear();}
    int size() const {return int(z0.size());}

    // the next table from its samples (sorted here)
    void add(std::vector<double> &s)
    {
        std::sort(s.begin(),s.end());
        const int N = int(s.size());
        const int ng = std::min(N,int(LEV));
        const double base = s[0];
        std::vector<double> gz, gw;

        for(int k=0; k<ng; ++k)
        {
            // the lowest value on its own: no cell or face is deeper or shallower than its raster
            const int a = k==0 ? 0 : 1+int((long long)(k-1)*(N-1)/(ng-1)), e = k==0 ? 1 : 1+int((long long)k*(N-1)/(ng-1));
            double m = 0.0;
            for(int q=a; q<e; ++q)
            m += s[q]-base;
            m /= double(e-a);

            if(!gz.empty() && m-gz.back()<=1.0e-9)
            gw.back() += double(e-a)/double(N);

            else
            {
            gz.push_back(m);
            gw.push_back(double(e-a)/double(N));
            }
        }

        // the mean of the joined equal levels moves by less than 1e-9 m
        double wa=0.0, sa=0.0, v2=0.0;
        for(size_t k=0; k<gz.size(); ++k)
        {
            wa = k+1==gz.size() ? 1.0 : wa+gw[k];
            sa += gw[k]*gz[k];
            v2 += gw[k]*gz[k]*gz[k];
            z.push_back(gz[k]);
            W.push_back(wa);
            S.push_back(sa);
        }

        z0.push_back(base);
        var.push_back(std::max(v2-sa*sa,0.0));
        off.push_back(int(z.size()));
    }

    // the levels of a table as they are (SFLOW on a device, sflow_device_sub.cpp): above base, cumulative shares, share times level
    int levels(int c) const {return off[c+1]-off[c];}
    double base(int c) const {return z0[c];}
    double variance(int c) const {return var[c];}
    void get(int c, int k, double &zk, double &Wk, double &Sk) const {zk = z[off[c]+k]; Wk = W[off[c]+k]; Sk = S[off[c]+k];}

    double low(int c) const {return z0[c]+z[off[c]];}
    double high(int c) const {return z0[c]+z[off[c+1]-1];}
    double mean(int c) const {return z0[c]+S[off[c+1]-1];}

    double volume(int c, double e) const
    {
        const double h = e-z0[c];
        const int m = below(c,h);
        return m<0 ? 0.0 : W[m]*h - S[m];
    }

    double share(int c, double e) const
    {
        const int m = below(c,e-z0[c]);
        return m<0 ? 0.0 : W[m];
    }

    double level(int c, double V) const
    {
        if(V<=0.0)
        return low(c);

        // the last level k with V(z_k) <= V
        int a = off[c], b = off[c+1];
        while(b-a>1)
        {
            const int m = (a+b)/2;
            const double vz = W[m-1]*z[m] - S[m-1];
            if(vz<=V) a = m; else b = m;
        }
        return z0[c] + (V+S[a])/W[a];
    }

    double convey(int c, double e) const
    {
        const double h = e-z0[c];
        const int a = off[c], b = off[c+1];
        const double r = z[b-1]-z[a];

        // far above all levels: the mean depth with the variance of the bed (error below 1e-3)
        if(h-z[b-1]>3.0*r)
        {
            const double d = h-S[b-1];
            return p53(d)*(1.0 + 5.0/9.0*var[c]/(d*d));
        }

        double s=0.0, w0=0.0;
        for(int k=a; k<b && z[k]<h; ++k)
        {
            s += (W[k]-w0)*p53(h-z[k]);
            w0 = W[k];
        }
        return s;
    }

private:
    static double p53(double x) {const double c = std::cbrt(x); return x*c*c;}

    // the last level at or below h, -1: none
    int below(int c, double h) const
    {
        const auto a = z.begin()+off[c], b = z.begin()+off[c+1];
        const auto it = std::upper_bound(a,b,h);
        return it==a ? -1 : int(it-z.begin())-1;
    }

    std::vector<int> off = std::vector<int>(1,0);
    std::vector<double> z, W, S;        // levels above z0, cumulative shares and share times level
    std::vector<double> z0, var;
};

#endif
