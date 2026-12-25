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

#include"hydro_sewer.h"
#include<algorithm>
#include<cmath>
#include<cctype>
#include<fstream>
#include<map>
#include<set>
#include<sstream>

/*--------------------------------------------------------------------
REEF3D::HYDRO sewer: reader of a SWMM 5 network file (.inp)

Read:     OPTIONS (FLOW_UNITS, LINK_OFFSETS, MIN_SURFAREA, ALLOW_PONDING),
          JUNCTIONS, OUTFALLS (FREE, NORMAL, FIXED, TIMESERIES), STORAGE
          (TABULAR, FUNCTIONAL), CONDUITS, WEIRS (TRANSVERSE), ORIFICES,
          XSECTIONS (CIRCULAR, RECT_CLOSED, RECT_OPEN, TRAPEZOIDAL; barrels 1),
          LOSSES, INFLOWS (FLOW), DWF (FLOW, the average), TIMESERIES,
          CURVES (STORAGE), COORDINATES
Refused:  PUMPS, OUTLETS, DIVIDERS and what is not in the lists above
Skipped, with a note: every other section with entries (subcatchments,
          rain gages, water quality, controls: the surface is SFLOW's)
Units:    metric flow units CMS, LPS, MLD (lengths in m, pipe sizes in m) or
          US ones CFS, GPM, MGD (ft); everything is held in SI units
Times of the series are hours or h:mm from the start; dates are refused
--------------------------------------------------------------------*/

namespace
{
typedef std::vector<std::string> row;

std::string upper(std::string s)
{
    std::transform(s.begin(),s.end(),s.begin(),[](unsigned char c){return (char)std::toupper(c);});
    return s;
}

bool number(const std::string &s, double &v)
{
    try
    {
        size_t k = 0;
        v = std::stod(s,&k);
        return k==s.size() && std::isfinite(v);
    }
    catch(...)
    {
        return false;
    }
}

// hours or h:mm(:ss) -> s
bool clock_time(const std::string &s, double &v)
{
    if(s.find(':')==std::string::npos)
    {
        if(!number(s,v))
        return false;

        v *= 3600.0;
        return true;
    }

    std::stringstream ss(s);
    std::string p;
    double f = 3600.0, c;
    v = 0.0;

    while(std::getline(ss,p,':'))
    {
        if(!number(p,c))
        return false;

        v += f*c;
        f /= 60.0;
    }
    return true;
}
}

bool hydro_sewer::read_inp(const std::string &file, std::string &error, std::vector<std::string> &notes)
{
    std::ifstream in(file);

    if(!in)
    {
        error = "no sewer network file '" + file + "'";
        return false;
    }

    nodes.clear();
    links.clear();
    table.clear();

    // the rows of every section
    std::map<std::string,std::vector<row>> sec;
    std::string line, cur;

    while(std::getline(in,line))
    {
        const size_t c = line.find(';');

        if(c!=std::string::npos)
        line.erase(c);

        std::stringstream ss(line);
        row w;
        std::string s;

        while(ss>>s)
        {
            if(s[0]=='"')
            {
                while(s.size()<2 || s.back()!='"')
                {
                    std::string more;

                    if(!(ss>>more))
                    break;

                    s += " " + more;
                }
                s = s.substr(1,s.size()>1 && s.back()=='"' ? s.size()-2 : std::string::npos);
            }
            w.push_back(s);
        }

        if(w.empty())
        continue;

        if(w[0][0]=='[')
        {
            cur = upper(w[0]);
            continue;
        }
        sec[cur].push_back(w);
    }

    auto fail = [&](const std::string &where, const row &w, const std::string &why)
    {
        error = file + " " + where + " '" + (w.empty() ? "" : w[0]) + "': " + why;
        return false;
    };

    bool bad = false;

    // number k of a row, its default where the row is shorter or holds *
    auto val = [&](const row &w, size_t k, double def)
    {
        double v = def;

        if(k<w.size() && w[k]!="*" && !number(w[k],v))
        bad = true;

        return v;
    };

    // options
    double qf = 0.028316846592, lf = 0.3048;    // CFS
    double amin = -1.0;
    bool elevation = false, ponding = false;

    for(const row &w : sec["[OPTIONS]"])
    if(w.size()>1)
    {
        const std::string k = upper(w[0]), v = upper(w[1]);

        if(k=="FLOW_UNITS")
        {
            const std::map<std::string,double> si = {{"CMS",1.0},{"LPS",1.0e-3},{"MLD",1000.0/86400.0}};
            const std::map<std::string,double> us = {{"CFS",0.028316846592},{"GPM",6.30901964e-5},{"MGD",0.0438126364}};

            if(si.count(v))
            {
                qf = si.at(v);
                lf = 1.0;
            }

            else
            if(us.count(v))
            qf = us.at(v);

            else
            return fail("[OPTIONS]",w,"unknown flow unit " + v);
        }

        if(k=="LINK_OFFSETS")
        elevation = v=="ELEVATION";

        if(k=="ALLOW_PONDING")
        ponding = v=="YES";

        if(k=="MIN_SURFAREA")
        amin = val(w,1,0.0);
    }

    const double shaft = amin>0.0 ? amin*lf*lf : 1.167;

    for(const char *s : {"[PUMPS]","[OUTLETS]","[DIVIDERS]"})
    if(!sec[s].empty())
    return fail(s,sec[s][0],"not available in the sewer network");

    // time series
    std::map<std::string,int> ts;

    for(const row &w : sec["[TIMESERIES]"])
    {
        if(w.size()<3 || upper(w[1])=="FILE")
        return fail("[TIMESERIES]",w,"needs pairs of time and value");

        if(!ts.count(w[0]))
        {
            ts[w[0]] = (int)table.size();
            table.push_back({w[0],{},{}});
        }
        series &sr = table[ts[w[0]]];

        for(size_t k=1;k<w.size();k+=2)
        {
            double tt,v;

            if(k+1>=w.size() || !clock_time(w[k],tt) || !number(w[k+1],v))
            return fail("[TIMESERIES]",w,"needs pairs of time (hours or h:mm, no dates) and value");

            if(!sr.t.empty() && tt<=sr.t.back())
            return fail("[TIMESERIES]",w,"the times need to increase");

            sr.t.push_back(tt);
            sr.v.push_back(v);
        }
    }

    // curves: name (type) x y ...
    std::map<std::string,std::vector<double>> curve;

    for(const row &w : sec["[CURVES]"])
    {
        double v;

        for(size_t k=1;k<w.size();++k)
        if(number(w[k],v))
        curve[w[0]].push_back(v);
    }

    // nodes
    for(const row &w : sec["[JUNCTIONS]"])
    {
        node nd;
        nd.id = w[0];
        nd.z = val(w,1,0.0)*lf;
        const double dm = val(w,2,0.0)*lf, sur = val(w,4,0.0)*lf, pd = val(w,5,0.0)*lf*lf;
        nd.h0 = val(w,3,0.0)*lf;
        nd.ground = dm>0.0 ? nd.z + dm + sur : -1.0e10;     // no depth: the highest crown of its pipes, below
        nd.pond = ponding ? pd : 0.0;
        nd.A = shaft;

        if(bad || w.size()<2)
        return fail("[JUNCTIONS]",w,"not a number");

        nodes.push_back(nd);
    }

    for(const row &w : sec["[OUTFALLS]"])
    {
        node nd;
        nd.id = w[0];
        nd.type = OUTFALL;
        nd.z = val(w,1,0.0)*lf;
        const std::string k = w.size()>2 ? upper(w[2]) : "FREE";
        size_t g1 = 3;

        if(k=="FREE")
        nd.stage = FREE;

        else
        if(k=="NORMAL")
        nd.stage = NORMAL;

        else
        if(k=="FIXED")
        {
            nd.stage = FIXED;
            nd.level = val(w,3,0.0)*lf;
            g1 = 4;
        }

        else
        if(k=="TIMESERIES")
        {
            nd.stage = SERIES;

            if(w.size()<4 || !ts.count(w[3]))
            return fail("[OUTFALLS]",w,"no such time series");

            // the levels of an outfall in m: a series of its own
            series sr = table[ts[w[3]]];

            for(double &v : sr.v)
            v *= lf;

            nd.tser = (int)table.size();
            table.push_back(sr);
            g1 = 4;
        }

        else
        return fail("[OUTFALLS]",w,"type " + k + " is not available");

        nd.gate = w.size()>g1 && upper(w[g1])=="YES";

        if(bad || w.size()<2)
        return fail("[OUTFALLS]",w,"not a number");

        nodes.push_back(nd);
    }

    for(const row &w : sec["[STORAGE]"])
    {
        node nd;
        nd.id = w[0];
        nd.type = STORAGE;

        if(w.size()<6)
        return fail("[STORAGE]",w,"needs elevation, depth, initial depth and its shape");

        nd.z = val(w,1,0.0)*lf;
        const double dm = val(w,2,0.0);
        nd.h0 = val(w,3,0.0)*lf;
        nd.ground = nd.z + dm*lf;
        const std::string k = upper(w[4]);

        if(k=="TABULAR")
        {
            const std::vector<double> &c = curve[w[5]];

            if(c.size()<2 || c.size()%2!=0)
            return fail("[STORAGE]",w,"no curve '" + w[5] + "'");

            for(size_t m=0;m+1<c.size();m+=2)
            {
                nd.sh.push_back(c[m]*lf);
                nd.sa.push_back(c[m+1]*lf*lf);
            }

            if(nd.sh[0]>0.0)
            {
                nd.sh.insert(nd.sh.begin(),0.0);
                nd.sa.insert(nd.sa.begin(),nd.sa[0]);
            }
        }

        else
        if(k=="FUNCTIONAL")
        {
            // A = a h^b + c
            const double a = val(w,5,0.0), b = val(w,6,0.0), c = val(w,7,0.0);
            const int m = a!=0.0 && b!=0.0 ? 100 : 1;

            for(int j=0;j<=m;++j)
            {
                const double h = dm*j/m;
                nd.sh.push_back(h*lf);
                nd.sa.push_back((c + (b==0.0 ? a : a*std::pow(h,b)))*lf*lf);
            }
        }

        else
        return fail("[STORAGE]",w,"shape " + k + " is not available");

        if(bad)
        return fail("[STORAGE]",w,"not a number");

        nodes.push_back(nd);
    }

    std::map<std::string,int> nm, lm;

    for(size_t k=0;k<nodes.size();++k)
    {
        if(nm.count(nodes[k].id))
        return fail("nodes",{nodes[k].id},"exists twice");

        nm[nodes[k].id] = (int)k;
    }

    auto ends = [&](const row &w, link &lk)
    {
        if(w.size()<3 || !nm.count(w[1]) || !nm.count(w[2]))
        return false;

        lk.id = w[0];
        lk.a = nm[w[1]];
        lk.b = nm[w[2]];
        return true;
    };

    // offset above the invert of the node or an elevation
    auto offset = [&](const row &w, size_t k, int nd)
    {
        if(k>=w.size() || w[k]=="*")
        return nodes[nd].z;

        const double v = val(w,k,0.0)*lf;
        return elevation ? v : nodes[nd].z + v;
    };

    for(const row &w : sec["[CONDUITS]"])
    {
        link lk;

        if(!ends(w,lk) || w.size()<5)
        return fail("[CONDUITS]",w,"needs two known nodes, length and roughness");

        lk.L = val(w,3,0.0)*lf;
        lk.n = val(w,4,0.0);
        lk.za = offset(w,5,lk.a);
        lk.zb = offset(w,6,lk.b);

        if(bad)
        return fail("[CONDUITS]",w,"not a number");

        links.push_back(lk);
    }

    for(const row &w : sec["[WEIRS]"])
    {
        link lk;

        if(!ends(w,lk) || w.size()<6 || upper(w[3])!="TRANSVERSE")
        return fail("[WEIRS]",w,"needs two known nodes, the type TRANSVERSE, crest and coefficient");

        lk.type = WEIR;
        lk.za = lk.zb = offset(w,4,lk.a);
        lk.cd = val(w,5,0.0)*std::sqrt(lf);
        lk.gate = w.size()>6 && upper(w[6])=="YES";

        if(bad)
        return fail("[WEIRS]",w,"not a number");

        links.push_back(lk);
    }

    for(const row &w : sec["[ORIFICES]"])
    {
        link lk;

        if(!ends(w,lk) || w.size()<6 || upper(w[3])!="SIDE")
        return fail("[ORIFICES]",w,"needs two known nodes, the type SIDE, crest and coefficient");

        lk.type = ORIFICE;
        lk.za = lk.zb = offset(w,4,lk.a);
        lk.cd = val(w,5,0.0);
        lk.gate = w.size()>6 && upper(w[6])=="YES";

        if(bad)
        return fail("[ORIFICES]",w,"not a number");

        links.push_back(lk);
    }

    for(size_t k=0;k<links.size();++k)
    {
        if(lm.count(links[k].id))
        return fail("links",{links[k].id},"exists twice");

        lm[links[k].id] = (int)k;
    }

    std::set<std::string> done;

    for(const row &w : sec["[XSECTIONS]"])
    {
        if(!lm.count(w[0]) || w.size()<3)
        return fail("[XSECTIONS]",w,"no such link or no size");

        link &lk = links[lm[w[0]]];
        const std::string k = upper(w[1]);

        lk.sec.H = val(w,2,0.0)*lf;
        lk.sec.B = val(w,3,0.0)*lf;

        if(k=="CIRCULAR")
        lk.sec.type = hydro_sewer_section::CIRCULAR;

        else
        if(k=="RECT_CLOSED")
        lk.sec.type = hydro_sewer_section::RECT_CLOSED;

        else
        if(k=="RECT_OPEN")
        lk.sec.type = hydro_sewer_section::RECT_OPEN;

        else
        if(k=="TRAPEZOIDAL")
        {
            lk.sec.type = hydro_sewer_section::TRAPEZOIDAL;
            lk.sec.s1 = val(w,4,0.0);
            lk.sec.s2 = val(w,5,0.0);
        }

        else
        return fail("[XSECTIONS]",w,"shape " + k + " is not available");

        if(lk.type==WEIR)
        lk.width = lk.sec.B;

        if(lk.type==PIPE && val(w,6,1.0)>1.0)
        return fail("[XSECTIONS]",w,"more than one barrel is not available");

        if(bad)
        return fail("[XSECTIONS]",w,"not a number");

        done.insert(w[0]);
    }

    for(const link &lk : links)
    if(!done.count(lk.id))
    return fail("[XSECTIONS]",{lk.id},"missing");

    for(const row &w : sec["[LOSSES]"])
    {
        if(!lm.count(w[0]))
        return fail("[LOSSES]",w,"no such link");

        link &lk = links[lm[w[0]]];
        lk.ka = val(w,1,0.0);
        lk.kb = val(w,2,0.0);
        lk.kavg = val(w,3,0.0);
        lk.gate = w.size()>4 && upper(w[4])=="YES";

        if(bad)
        return fail("[LOSSES]",w,"not a number");
    }

    // inflows: node FLOW series type mfactor sfactor base
    for(const row &w : sec["[INFLOWS]"])
    {
        if(!nm.count(w[0]) || w.size()<3)
        return fail("[INFLOWS]",w,"no such node");

        if(upper(w[1])!="FLOW")
        {
            notes.push_back("[INFLOWS] '" + w[0] + "' " + w[1] + ": skipped");
            continue;
        }

        node &nd = nodes[nm[w[0]]];

        if(nd.type==OUTFALL || nd.qser>=0)
        return fail("[INFLOWS]",w,"an outfall or a second inflow");

        if(!w[2].empty())
        {
            if(!ts.count(w[2]))
            return fail("[INFLOWS]",w,"no time series '" + w[2] + "'");

            nd.qser = ts[w[2]];
        }

        nd.qfac = val(w,5,1.0)*qf;
        nd.qbase += val(w,6,0.0)*qf;

        if(bad)
        return fail("[INFLOWS]",w,"not a number");

        if(w.size()>7)
        notes.push_back("[INFLOWS] '" + w[0] + "': the pattern of the base flow is skipped");
    }

    for(const row &w : sec["[DWF]"])
    if(w.size()>2 && upper(w[1])=="FLOW")
    {
        if(!nm.count(w[0]))
        return fail("[DWF]",w,"no such node");

        nodes[nm[w[0]]].qbase += val(w,2,0.0)*qf;

        if(bad)
        return fail("[DWF]",w,"not a number");

        if(w.size()>3)
        notes.push_back("[DWF] '" + w[0] + "': the patterns are skipped");
    }

    for(const row &w : sec["[COORDINATES]"])
    if(nm.count(w[0]))
    {
        nodes[nm[w[0]]].x = val(w,1,0.0);       // world coordinates, no unit
        nodes[nm[w[0]]].y = val(w,2,0.0);

        if(bad)
        return fail("[COORDINATES]",w,"not a number");
    }

    // junctions without a depth: the ground at the highest crown of their pipes
    for(size_t k=0;k<nodes.size();++k)
    if(nodes[k].ground<=-1.0e9)
    {
        for(const link &lk : links)
        if(lk.type==PIPE)
        {
            if(lk.a==(int)k) nodes[k].ground = std::max(nodes[k].ground,lk.za+lk.sec.H);
            if(lk.b==(int)k) nodes[k].ground = std::max(nodes[k].ground,lk.zb+lk.sec.H);
        }
    }

    const std::set<std::string> known = {"","[TITLE]","[OPTIONS]","[JUNCTIONS]","[OUTFALLS]","[STORAGE]","[CONDUITS]","[WEIRS]",
        "[ORIFICES]","[XSECTIONS]","[LOSSES]","[INFLOWS]","[DWF]","[TIMESERIES]","[CURVES]","[COORDINATES]","[PUMPS]","[OUTLETS]",
        "[DIVIDERS]","[REPORT]","[MAP]","[VERTICES]","[POLYGONS]","[SYMBOLS]","[LABELS]","[BACKDROP]","[TAGS]","[PROFILES]"};

    for(const auto &s : sec)
    if(!known.count(s.first) && !s.second.empty())
    notes.push_back(s.first + ": skipped (" + std::to_string(s.second.size()) + " rows)");

    if(links.empty())
    {
        error = file + ": no links";
        return false;
    }
    return true;
}
