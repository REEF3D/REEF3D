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
          (TABULAR, FUNCTIONAL), CONDUITS, WEIRS (TRANSVERSE), ORIFICES (SIDE),
          PUMPS (PUMP1 to PUMP5, ideal), OUTLETS (TABULAR, FUNCTIONAL),
          XSECTIONS (CIRCULAR, RECT_CLOSED, RECT_OPEN, TRAPEZOIDAL, CUSTOM;
          barrels 1), LOSSES, INFLOWS (FLOW), DWF (FLOW), PATTERNS, TIMESERIES,
          CURVES (STORAGE, SHAPE, PUMP1 to PUMP5, RATING), COORDINATES
          CONTROLS: IF, AND, OR with NODE DEPTH HEAD VOLUME, links FLOW, PUMP
          ORIFICE OUTLET STATUS SETTING TIMEOPEN TIMECLOSED, SIMULATION TIME
          CLOCKTIME; THEN, ELSE with PUMP STATUS SETTING, ORIFICE and OUTLET
          SETTING; PRIORITY. Read at every step, whatever RULE_STEP says
Refused:  DIVIDERS and what is not in the lists above
Skipped, with a note: every other section with entries (subcatchments,
          rain gages, water quality: the surface is SFLOW's)
Names:    upper and lower case are the same, as in SWMM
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

// mm/dd/yyyy -> days since 1970-01-01, proleptic Gregorian calendar
bool date(const std::string &s, int &d)
{
    std::stringstream ss(s);
    int m,dd,y;
    char c1 = 0, c2 = 0;

    if(!(ss>>m>>c1>>dd>>c2>>y) || (c1!='/' && c1!='-') || c2!=c1 || m<1 || m>12 || dd<1 || dd>31)
    return false;

    y -= m<=2;
    const int era = (y>=0 ? y : y-399)/400, e = y - era*400;
    const int doy = (153*(m + (m>2 ? -3 : 9)) + 2)/5 + dd - 1;
    d = era*146097 + e*365 + e/4 - e/100 + doy - 719468;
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
    patterns.clear();
    rules.clear();
    day0 = 0;
    clock0 = 0.0;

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

        if(k=="START_DATE" && !date(w[1],day0))
        return fail("[OPTIONS]",w,"needs a date mm/dd/yyyy");

        if(k=="START_TIME" && !clock_time(w[1],clock0))
        return fail("[OPTIONS]",w,"needs a time h:mm");

        if(k=="ALLOW_PONDING")
        ponding = v=="YES";

        if(k=="MIN_SURFAREA")
        amin = val(w,1,0.0);
    }

    const double shaft = amin>0.0 ? amin*lf*lf : 1.167;

    if(!sec["[DIVIDERS]"].empty())
    return fail("[DIVIDERS]",sec["[DIVIDERS]"][0],"not available in the sewer network");

    // time series
    std::map<std::string,int> ts;

    for(const row &w : sec["[TIMESERIES]"])
    {
        if(w.size()<3 || upper(w[1])=="FILE")
        return fail("[TIMESERIES]",w,"needs pairs of time and value");

        if(!ts.count(upper(w[0])))
        {
            ts[upper(w[0])] = (int)table.size();
            table.push_back({w[0],{},{}});
        }
        series &sr = table[ts[upper(w[0])]];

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
    std::map<std::string,std::string> kind;

    for(const row &w : sec["[CURVES]"])
    {
        double v;

        if(w.size()>1 && !number(w[1],v))
        kind[upper(w[0])] = upper(w[1]);

        for(size_t k=1;k<w.size();++k)
        if(number(w[k],v))
        curve[upper(w[0])].push_back(v);
    }

    // a curve of the given kind in SI units
    auto xy = [&](const std::string &id, const std::string &what, double fx, double fy, std::vector<double> &cx, std::vector<double> &cy)
    {
        const std::string u = upper(id);
        cx.clear();
        cy.clear();

        if(!curve.count(u) || curve[u].size()%2!=0 || (kind.count(u) && kind[u]!=what))
        return false;

        for(size_t m=0;m+1<curve[u].size();m+=2)
        {
            cx.push_back(curve[u][m]*fx);
            cy.push_back(curve[u][m+1]*fy);
        }
        return !cx.empty();
    };

    // patterns
    std::map<std::string,int> pm;

    for(const row &w : sec["[PATTERNS]"])
    {
        const std::string u = upper(w[0]);
        size_t k = 1;

        if(!pm.count(u))
        {
            const std::vector<std::string> types = {"MONTHLY","DAILY","HOURLY","WEEKEND"};
            const size_t m = std::find(types.begin(),types.end(),w.size()>1 ? upper(w[1]) : "") - types.begin();

            if(m==types.size())
            return fail("[PATTERNS]",w,"needs the type MONTHLY, DAILY, HOURLY or WEEKEND");

            pm[u] = (int)patterns.size();
            patterns.push_back({w[0],(int)m,{}});
            k = 2;
        }

        for(;k<w.size();++k)
        patterns[pm[u]].f.push_back(val(w,k,1.0));

        if(bad)
        return fail("[PATTERNS]",w,"not a number");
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

            if(w.size()<4 || !ts.count(upper(w[3])))
            return fail("[OUTFALLS]",w,"no such time series");

            // the levels of an outfall in m: a series of its own
            series sr = table[ts[upper(w[3])]];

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
            const std::vector<double> &c = curve[upper(w[5])];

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
        if(nm.count(upper(nodes[k].id)))
        return fail("nodes",{nodes[k].id},"exists twice");

        nm[upper(nodes[k].id)] = (int)k;
    }

    auto ends = [&](const row &w, link &lk)
    {
        if(w.size()<3 || !nm.count(upper(w[1])) || !nm.count(upper(w[2])))
        return false;

        lk.id = w[0];
        lk.a = nm[upper(w[1])];
        lk.b = nm[upper(w[2])];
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
        lk.top = w.size()>9 && upper(w[9])=="NO" ? CAPPED : SUBMERGED;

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
        lk.rate = val(w,7,0.0)*3600.0;

        if(bad)
        return fail("[ORIFICES]",w,"not a number");

        links.push_back(lk);
    }

    // pumps: node node curve status start stop
    for(const row &w : sec["[PUMPS]"])
    {
        link lk;

        if(!ends(w,lk))
        return fail("[PUMPS]",w,"needs two known nodes");

        lk.type = PUMP;
        lk.za = lk.zb = nodes[lk.a].z;
        const std::string cv = w.size()>3 ? w[3] : "*", c = upper(cv);

        if(c!="*")
        {
            const std::map<std::string,curve_type> laws = {{"PUMP1",VOLUME_STEP},{"PUMP2",DEPTH_STEP},{"PUMP3",LIFT},{"PUMP4",DEPTH},{"PUMP5",LIFT}};

            if(!kind.count(c) || !laws.count(kind[c]))
            return fail("[PUMPS]",w,"no pump curve '" + cv + "'");

            lk.law = laws.at(kind[c]);

            if(!xy(cv,kind[c],lk.law==VOLUME_STEP ? lf*lf*lf : lf,qf,lk.cx,lk.cy))
            return fail("[PUMPS]",w,"the curve '" + cv + "' needs pairs of numbers");
        }

        lk.setting = w.size()>4 && upper(w[4])=="OFF" ? 0.0 : 1.0;
        lk.on = val(w,5,0.0)*lf;
        lk.off = val(w,6,0.0)*lf;

        if(bad)
        return fail("[PUMPS]",w,"not a number");

        links.push_back(lk);
    }

    // outlets: node node offset type (curve | coefficient exponent) gate
    for(const row &w : sec["[OUTLETS]"])
    {
        link lk;
        const std::string k = w.size()>4 ? upper(w[4]) : "";
        const bool tab = k.compare(0,7,"TABULAR")==0, fun = k.compare(0,10,"FUNCTIONAL")==0;
        const size_t c = k.find('/');

        if(!ends(w,lk) || w.size()<6 || (!tab && !fun))
        return fail("[OUTLETS]",w,"needs two known nodes, offset, the type TABULAR or FUNCTIONAL (/DEPTH or /HEAD) and its curve");

        lk.type = OUTLET;
        lk.law = c!=std::string::npos && k.substr(c)=="/HEAD" ? HEAD : DEPTH;
        lk.za = lk.zb = offset(w,3,lk.a);

        if(tab && !xy(w[5],"RATING",lf,qf,lk.cx,lk.cy))
        return fail("[OUTLETS]",w,"no rating curve '" + w[5] + "'");

        if(fun)
        {
            lk.cw = val(w,6,0.0);
            lk.cd = val(w,5,0.0)*qf/std::pow(lf,lk.cw);

            if(lk.cd<0.0 || lk.cw<0.0)
            return fail("[OUTLETS]",w,"the coefficient and the exponent cannot be negative");
        }

        lk.gate = w.size()>(tab ? 6 : 7) && upper(w[tab ? 6 : 7])=="YES";

        if(bad)
        return fail("[OUTLETS]",w,"not a number");

        links.push_back(lk);
    }

    for(size_t k=0;k<links.size();++k)
    {
        if(lm.count(upper(links[k].id)))
        return fail("links",{links[k].id},"exists twice");

        lm[upper(links[k].id)] = (int)k;
    }

    std::set<std::string> done;

    for(const row &w : sec["[XSECTIONS]"])
    {
        if(!lm.count(upper(w[0])) || w.size()<3)
        return fail("[XSECTIONS]",w,"no such link or no size");

        link &lk = links[lm[upper(w[0])]];
        const std::string k = upper(w[1]);

        lk.sec.H = val(w,2,0.0)*lf;

        if(k!="CUSTOM")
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
        if(k=="CUSTOM")
        {
            std::vector<double> y,wd;

            if(w.size()<4 || !xy(w[3],"SHAPE",1.0,1.0,y,wd) || !lk.sec.custom(lk.sec.H,y,wd))
            return fail("[XSECTIONS]",w,"needs a height and a curve of the kind SHAPE: width at the height, both as parts of the full height");
        }

        else
        return fail("[XSECTIONS]",w,"shape " + k + " is not available");

        if(lk.type==WEIR)
        {
            lk.width = lk.sec.B;

            if(lk.sec.H<=0.0)
            return fail("[XSECTIONS]",w,"a weir needs the height of its opening");
        }

        if(lk.type==PIPE && val(w,6,1.0)>1.0)
        return fail("[XSECTIONS]",w,"more than one barrel is not available");

        if(bad)
        return fail("[XSECTIONS]",w,"not a number");

        done.insert(upper(w[0]));
    }

    for(const link &lk : links)
    if(lk.type!=PUMP && lk.type!=OUTLET && !done.count(upper(lk.id)))
    return fail("[XSECTIONS]",{lk.id},"missing");

    for(const row &w : sec["[LOSSES]"])
    {
        if(!lm.count(upper(w[0])))
        return fail("[LOSSES]",w,"no such link");

        link &lk = links[lm[upper(w[0])]];
        lk.ka = val(w,1,0.0);
        lk.kb = val(w,2,0.0);
        lk.kavg = val(w,3,0.0);
        lk.gate = w.size()>4 && upper(w[4])=="YES";

        if(bad)
        return fail("[LOSSES]",w,"not a number");
    }

    // a flow with the patterns from word k on
    auto daily = [&](node &nd, double q, const row &w, size_t k)
    {
        dryflow d;
        d.q = q;

        for(;k<w.size();++k)
        if(!w[k].empty() && w[k]!="*")
        {
            if(!pm.count(upper(w[k])))
            return false;

            const int p = pm[upper(w[k])];

            if(d.pat[patterns[p].type]>=0)
            return false;

            d.pat[patterns[p].type] = p;
        }
        nd.dry.push_back(d);
        return true;
    };

    // inflows: node FLOW series type mfactor sfactor base
    for(const row &w : sec["[INFLOWS]"])
    {
        if(!nm.count(upper(w[0])) || w.size()<3)
        return fail("[INFLOWS]",w,"no such node");

        if(upper(w[1])!="FLOW")
        {
            notes.push_back("[INFLOWS] '" + w[0] + "' " + w[1] + ": skipped");
            continue;
        }

        node &nd = nodes[nm[upper(w[0])]];

        if(nd.type==OUTFALL || nd.qser>=0)
        return fail("[INFLOWS]",w,"an outfall or a second inflow");

        if(!w[2].empty())
        {
            if(!ts.count(upper(w[2])))
            return fail("[INFLOWS]",w,"no time series '" + w[2] + "'");

            nd.qser = ts[upper(w[2])];
        }

        nd.qfac = val(w,5,1.0)*qf;
        const double base = val(w,6,0.0)*qf;

        if(bad)
        return fail("[INFLOWS]",w,"not a number");

        if(w.size()<=7)
        nd.qbase += base;

        else
        if(!daily(nd,base,w,7))
        return fail("[INFLOWS]",w,"no such pattern or two of one type");
    }

    for(const row &w : sec["[DWF]"])
    if(w.size()>2 && upper(w[1])=="FLOW")
    {
        if(!nm.count(upper(w[0])))
        return fail("[DWF]",w,"no such node");

        node &nd = nodes[nm[upper(w[0])]];
        const double q = val(w,2,0.0)*qf;

        if(bad)
        return fail("[DWF]",w,"not a number");

        if(nd.type==OUTFALL)
        return fail("[DWF]",w,"an outfall");

        if(w.size()<=3)
        nd.qbase += q;

        else
        if(!daily(nd,q,w,3))
        return fail("[DWF]",w,"no such pattern or two of one type");
    }

    for(node &nd : nodes)
    nd.placed = false;

    for(const row &w : sec["[COORDINATES]"])
    if(nm.count(upper(w[0])))
    {
        nodes[nm[upper(w[0])]].placed = true;
        nodes[nm[upper(w[0])]].x = val(w,1,0.0);       // world coordinates, no unit
        nodes[nm[upper(w[0])]].y = val(w,2,0.0);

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

    // and nowhere below it: a manhole spills after its pipes are full
    for(const link &lk : links)
    if(lk.type==PIPE)
    {
        node &na = nodes[lk.a], &nb = nodes[lk.b];

        if(na.type==JUNCTION && lk.sec.closed()) na.ground = std::max(na.ground,lk.za+lk.sec.H);
        if(nb.type==JUNCTION && lk.sec.closed()) nb.ground = std::max(nb.ground,lk.zb+lk.sec.H);
    }

    // control rules, one clause per row
    {
        const std::map<std::string,rule_relation> rels = {{"<",LT},{"<=",LE},{">",GT},{">=",GE},{"=",EQ},{"<>",NE}};
        int part = 0;                           // 1 IF, 2 THEN, 3 ELSE

        for(const row &w : sec["[CONTROLS]"])
        {
            const std::string k = upper(w[0]);
            const std::string at = "[CONTROLS] " + (rules.empty() ? std::string("") : rules.back().id);
            double v = 0.0;

            if(k=="RULE" && w.size()>1)
            {
                rules.push_back({w[1],0.0,{},{},{}});
                part = 0;
                continue;
            }

            if(rules.empty())
            return fail(at,w,"a clause before the first RULE");

            rule &ru = rules.back();

            if(k=="PRIORITY" && w.size()>1 && number(w[1],v))
            {
                ru.priority = v;
                continue;
            }

            if(k=="IF")
            part = 1;

            if(k=="THEN")
            part = 2;

            if(k=="ELSE")
            part = 3;

            if(part==0 || (k!="IF" && k!="THEN" && k!="ELSE" && k!="AND" && (k!="OR" || part!=1)))
            return fail(at,w,"a clause that is not available");

            std::string all;

            for(const std::string &x : w)
            all += (all.empty() ? "" : " ") + x;

            const row what = {all};
            const std::string ob = w.size()>1 ? upper(w[1]) : "";
            const bool time = part==1 && ob=="SIMULATION";
            const size_t r = time ? 3 : 4;          // the place of the relation

            if(w.size()!=r+2 || !rels.count(w[r]))
            return fail(at,what,"needs an object, its name, a property, a relation and a value");

            const std::string id = upper(w[2]), pr = upper(w[r-1]), value = upper(w[r+1]);
            const bool on = value=="ON" || value=="OPEN", off = value=="OFF" || value=="CLOSED";
            const std::map<std::string,std::set<link_type>> kinds = {{"LINK",{PIPE,WEIR,ORIFICE,PUMP,OUTLET}},{"CONDUIT",{PIPE}},{"PIPE",{PIPE}},
                {"WEIR",{WEIR}},{"ORIFICE",{ORIFICE}},{"PUMP",{PUMP}},{"OUTLET",{OUTLET}}};
            int l = -1;

            if(!time && ob!="NODE")
            {
                if(!kinds.count(ob) || !lm.count(id) || !kinds.at(ob).count(links[lm[id]].type))
                return fail(at,what,"no such link");

                l = lm[id];
            }

            const bool device = l>=0 && (links[l].type==PUMP || links[l].type==ORIFICE || links[l].type==OUTLET);

            if(part>1)
            {
                if(!device || w[r]!="=" || (pr!="SETTING" && (pr!="STATUS" || links[l].type!=PUMP)) || (!on && !off && !number(value,v))
                || v<0.0 || (links[l].type==ORIFICE && v>1.0))
                return fail(at,what,"an action needs PUMP STATUS or SETTING, ORIFICE SETTING or OUTLET SETTING and a number, ON or OFF");

                (part==2 ? ru.then : ru.otherwise).push_back({l,on ? 1.0 : (off ? 0.0 : v)});
                continue;
            }

            condition c;
            c.either = k=="OR";
            c.rel = rels.at(w[r]);
            c.k = l;
            bool ok = number(value,v);

            if(time)
            {
                c.what = pr=="TIME" ? TIME : CLOCK;
                ok = (pr=="TIME" || pr=="CLOCKTIME") && clock_time(value,v);
            }

            else
            if(ob=="NODE")
            {
                if(!nm.count(id))
                return fail(at,what,"no such node");

                c.k = nm[id];
                c.what = pr=="DEPTH" ? NODE_DEPTH : (pr=="HEAD" ? NODE_HEAD : NODE_VOLUME);
                v *= pr=="VOLUME" ? lf*lf*lf : lf;
                ok = ok && (pr=="DEPTH" || pr=="HEAD" || (pr=="VOLUME" && nodes[c.k].type!=OUTFALL));
            }

            else
            if(pr=="FLOW")
            {
                c.what = LINK_FLOW;
                v *= qf;
            }

            else
            if(pr=="STATUS" || pr=="SETTING")
            {
                c.what = LINK_SETTING;

                if(on || off)
                {
                    v = on ? 1.0 : 0.0;
                    ok = true;
                }
                ok = ok && device;
            }

            else
            {
                c.what = pr=="TIMEOPEN" ? TIME_OPEN : TIME_CLOSED;
                ok = (pr=="TIMEOPEN" || pr=="TIMECLOSED") && clock_time(value,v) && device;
            }

            if(!ok)
            return fail(at,what,"a condition that is not available");

            c.v = v;
            ru.when.push_back(c);
        }

        for(const rule &ru : rules)
        if(ru.when.empty() || ru.then.empty())
        return fail("[CONTROLS]",{ru.id},"needs IF and THEN");
    }

    const std::set<std::string> known = {"","[TITLE]","[OPTIONS]","[JUNCTIONS]","[OUTFALLS]","[STORAGE]","[CONDUITS]","[WEIRS]",
        "[ORIFICES]","[XSECTIONS]","[LOSSES]","[INFLOWS]","[DWF]","[TIMESERIES]","[CURVES]","[COORDINATES]","[PUMPS]","[OUTLETS]",
        "[DIVIDERS]","[PATTERNS]","[CONTROLS]","[REPORT]","[MAP]","[VERTICES]","[POLYGONS]","[SYMBOLS]","[LABELS]","[BACKDROP]","[TAGS]","[PROFILES]"};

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
