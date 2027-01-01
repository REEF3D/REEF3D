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
// The farm keywords that stand for many lines (coral_input_farm.h, first group), written out in the general keywords.

#include"coral/io/coral_input_farm.h"
#include"coral/mooring/coral_catenary.h"
#include"coral/structure/coral_beam.h"
#include<cmath>
#include<cstdio>
#include<map>

namespace coral
{

namespace
{
    using item = input_item;
    using words = std::vector<std::string>;

    std::string num(double x)
    {
        char b[40];
        std::snprintf(b, sizeof(b), "%.12g", x);
        return b;
    }
    std::string idx(const std::string &p, int k) {return p + std::to_string(k);}

    // collects the words of a line (strings, numbers, points) and appends it when it goes out of scope
    struct writer
    {
        input_lines &out;
        int line;
        words w;
        writer(input_lines &o, int l) : out(o), line(l) {}
        ~writer() {out.push_back({line, w});}
        writer &operator<<(const std::string &s) {w.push_back(s); return *this;}
        writer &operator<<(const char *s) {w.push_back(s); return *this;}
        writer &operator<<(double x) {w.push_back(num(x)); return *this;}
        writer &operator<<(int x) {w.push_back(std::to_string(x)); return *this;}
        writer &operator<<(const Vec3 &p) {for(int i=0; i<3; ++i) w.push_back(num(p(i))); return *this;}
    };

    // the corners of a ring of n nodes about c: a circle of radius R, or a rectangle whose sides share the nodes by length
    std::vector<Vec3> ring_nodes(const item &it, const Vec3 &c, int n, double out)
    {
        std::vector<Vec3> x;
        if(it.has("R"))
        {
            const double R = it.need("R") + out;
            if(!(R > 0.0)) it.fail("R must be > 0");
            for(int i=0; i<n; ++i) x.push_back(c + Vec3(R*std::cos(2.0*M_PI*i/n), R*std::sin(2.0*M_PI*i/n), 0.0));
            return x;
        }
        const int i = it.find("box");
        if(i < 0) it.fail("R <R> or box <Lx> <Ly> is required");
        const double Lx = it.num(i+1) + 2.0*out, Ly = it.num(i+2) + 2.0*out;
        const int nx = std::max(1, (int)std::lround(0.5*n*it.num(i+1)/(it.num(i+1) + it.num(i+2)))), ny = n/2 - nx;
        if(n%2 || ny < 1) it.fail("n: an even number, at least one segment on each side of the box");
        for(int k=0; k<nx; ++k) x.push_back(c + Vec3(-0.5*Lx + Lx*k/nx, -0.5*Ly, 0.0));
        for(int k=0; k<ny; ++k) x.push_back(c + Vec3(0.5*Lx, -0.5*Ly + Ly*k/ny, 0.0));
        for(int k=0; k<nx; ++k) x.push_back(c + Vec3(0.5*Lx - Lx*k/nx, 0.5*Ly, 0.0));
        for(int k=0; k<ny; ++k) x.push_back(c + Vec3(-0.5*Lx, 0.5*Ly - Ly*k/ny, 0.0));
        return x;
    }

    void section(input_lines &out, int line, const std::string &name, double D, double t, double E, double rho, double extra)
    {
        beam_section s = beam_section::tube(D, t, E, E/(2.0*(1.0 + 0.4)), rho);
        writer(out, line)<<"section"<<name<<"EA"<<s.EA<<"EIy"<<s.EIy<<"EIz"<<s.EIz<<"GJ"<<s.GJ<<"m"<<s.m + extra<<"D"<<D
                         <<"rIx"<<s.rIx<<"rIy"<<s.rIy<<"rIz"<<s.rIz;
    }

    void ring_members(input_lines &out, int line, const std::string &prefix, const std::vector<Vec3> &x, const std::string &sec, double beta)
    {
        const int n = (int)x.size();
        for(int k=0; k<n; ++k)
            writer(out, line)<<"member"<<idx(prefix, k)<<"p1"<<x[k]<<"p2"<<x[(k+1)%n]<<"n"<<1<<"section"<<sec<<"beta"<<beta;
    }

    void collar(input_lines &out, const item &it, bool sinker, bool wind, double rho_w)
    {
        const std::string name = it.word(1);
        const Vec3 c = it.need_vec("center");
        const int n = (int)it.need("n");
        if(n < 6) it.fail("n: at least 6 segments");
        const int ip = it.find("pipe");
        if(ip < 0) it.fail("'pipe <D> <t>' is required");
        const double D = it.num(ip+1), t = it.num(ip+2), E = it.get("E", 8.0e8), rho = it.get("rho", 953.0), beta = it.get("beta", 0.002);
        if(!(D > 0.0) || !(t > 0.0) || 2.0*t > D) it.fail("pipe <D> <t>: the wall t between 0 and D/2");
        double extra = it.get("extra", 0.0);
        const double Di = D - 2.0*t;
        // a flooded sinker tube carries its water
        if(sinker && !it.has("dry")) extra += rho_w*0.25*M_PI*Di*Di;
        const int pipes = sinker ? 1 : (int)it.get("pipes", 2);
        if(pipes < 1 || pipes > 2) it.fail("pipes: 1 or 2");
        const double s = pipes==2 ? it.get("spacing", 2.0*D) : 0.0;
        section(out, it.line, name + ".pipe", D, t, E, rho, extra);
        const std::vector<Vec3> x0 = ring_nodes(it, c, n, 0.0);
        std::vector<Vec3> x1;
        ring_members(out, it.line, name + ".p", x0, name + ".pipe", beta);
        if(pipes==2)
        {
            x1 = ring_nodes(it, c, n, s);
            ring_members(out, it.line, name + ".q", x1, name + ".pipe", beta);
        }
        const bool shelter = pipes==2 && !it.has("no_shelter");
        auto water = [&](const std::string &ln, const std::string &pre, const std::string &other)
        {
            writer w(out, it.line);
            w<<"float_pipe"<<ln<<"members"<<pre<<n<<"D"<<D;
            if(shelter) w<<"beside"<<other;
            w<<"Cd"<<it.get("Cd", 1.0)<<"Cdt"<<it.get("Cdt", 0.02)<<"Ca"<<it.get("Ca", 1.0);
        };
        water(pipes==2 ? name + "_inner" : name, name + ".p", name + ".q");
        if(pipes==2) water(name + "_outer", name + ".q", name + ".p");
        writer(out, it.line)<<"pipe_ring"<<name<<"members"<<name + ".p"<<n;
        if(pipes==2) writer(out, it.line)<<"pipe_ring"<<name + ".outer"<<"members"<<name + ".q"<<n;
        {
            writer w(out, it.line);
            w<<"pipe_check"<<name + "_pipe"<<"members"<<name + ".p"<<n;
            if(pipes==2) w<<"members"<<name + ".q"<<n;
            w<<"D"<<D<<"t"<<t<<"E"<<E;
        }

        const int nb = (int)it.get("brackets", pipes==2 ? n/2 : 0), ih = it.find("handrail");
        if(nb == 0)
        {
            if(pipes==2) it.fail("two pipes need brackets");
            if(ih >= 0) it.fail("a handrail needs brackets");
            return;
        }
        if(nb < 3 || n%nb) it.fail("brackets: at least 3, and n a multiple of their number");
        const int ib = it.find("bracket"), q = n/nb;
        const double bD = ib >= 0 ? it.num(ib+1) : 0.6*D, bt = ib >= 0 ? it.num(ib+2) : t;
        section(out, it.line, name + ".bracket", bD, bt, E, rho, 0.0);
        if(pipes==2)
            for(int k=0; k<nb; ++k)
                writer(out, it.line)<<"member"<<idx(name + ".b", k)<<"p1"<<x0[k*q]<<"p2"<<x1[k*q]<<"n"<<1<<"section"<<name + ".bracket"<<"beta"<<beta;
        // the parts above the water with the drag of the wind (and of the crests that reach them)
        auto top = [&](bool rail)
        {
            if(!wind || (!rail && pipes==1)) return;
            writer w(out, it.line);
            w<<"float_pipe"<<name + "_top";
            if(rail) w<<"members"<<name + ".r"<<nb<<"D"<<it.num(ih+2)<<"members"<<name + ".s"<<nb<<"D"<<bD;
            if(rail && pipes==2) w<<"members"<<name + ".t"<<nb<<"D"<<bD;
            if(pipes==2) w<<"members"<<name + ".b"<<nb<<"D"<<bD;
        };
        if(ih < 0)
        {
            top(false);
            return;
        }
        // the handrail over the inner pipe (or the only one) on posts, braced from the outer pipe
        const double h = it.num(ih+1);
        section(out, it.line, name + ".rail", it.num(ih+2), it.num(ih+3), E, rho, 0.0);
        std::vector<Vec3> xr;
        for(int k=0; k<nb; ++k) xr.push_back(x0[k*q] + Vec3(0.0, 0.0, h));
        ring_members(out, it.line, name + ".r", xr, name + ".rail", beta);
        for(int k=0; k<nb; ++k)
        {
            writer(out, it.line)<<"member"<<idx(name + ".s", k)<<"p1"<<x0[k*q]<<"p2"<<xr[k]<<"n"<<1<<"section"<<name + ".bracket"<<"beta"<<beta;
            if(pipes==2)
                writer(out, it.line)<<"member"<<idx(name + ".t", k)<<"p1"<<x1[k*q]<<"p2"<<xr[k]<<"n"<<1<<"section"<<name + ".bracket"<<"beta"<<beta;
        }
        writer(out, it.line)<<"pipe_ring"<<name + ".rail"<<"members"<<name + ".r"<<nb;
        top(true);
    }

    // the handrail of the collar a net hangs on: its nodes and its height over the pipes
    int rail_of(const item &it, const std::map<std::string, item> &collars, const item **c, double *h)
    {
        const auto q = collars.find(it.word("collar"));
        if(q == collars.end()) it.fail("unknown collar '" + it.word("collar") + "'");
        *c = &q->second;
        const int ih = (*c)->find("handrail");
        if(ih < 0) it.fail("the collar '" + it.word("collar") + "' has no handrail");
        if(!(*c)->has("R")) it.fail("a circular collar is needed");
        *h = (*c)->num(ih+1);
        const int n = (int)(*c)->need("n");
        return (int)(*c)->get("brackets", (int)(*c)->get("pipes", 2)==2 ? n/2 : 0);
    }

    void jump_net(input_lines &out, const item &it, const std::map<std::string, item> &collars)
    {
        const item *c;
        double h;
        const int nb = rail_of(it, collars, &c, &h);
        const Vec3 x = c->need_vec("center");
        const std::string n = it.word(1);
        writer(out, it.line)<<"net"<<n<<"type"<<it.word("type")<<"circular"<<x(0)<<x(1)<<"R"<<c->need("R")<<"top"<<x(2) + h<<"depth"<<h<<"n"<<nb
                            <<(int)it.get("n", 1)<<"attach"<<c->word(1) + ".rail"<<"no_wake";
        writer(out, it.line)<<"tie"<<n<<"ring"<<c->word(1);
    }

    void bird_net(input_lines &out, const item &it, const std::map<std::string, item> &collars, bool wind)
    {
        const item *c;
        double h;
        const int nb = rail_of(it, collars, &c, &h), k = (int)it.get("segments", 12), ip = it.find("pipe");
        const Vec3 x = c->need_vec("center");
        const std::string n = it.word(1);
        const double R = it.need("R"), H = it.need("height"), D = ip >= 0 ? it.num(ip+1) : 0.2, t = ip >= 0 ? it.num(ip+2) : 0.012;
        if(!(R < c->need("R"))) it.fail("R: smaller than the radius of the collar");
        item s = it;
        s.t = {"collar", n + ".stand", "center", num(x(0)), num(x(1)), num(x(2)), "R", num(R), "n", num(k), "pipe", num(D), num(t), "pipes", "1", "brackets",
               num(k/2), "bracket", num(0.5*D), num(0.5*t), "handrail", num(H), num(0.5*D), num(0.5*t)};
        collar(out, s, false, wind, 0.0);
        writer(out, it.line)<<"net"<<n<<"type"<<it.word("type")<<"circular"<<x(0)<<x(1)<<"R"<<c->need("R")<<"R_bottom"<<R<<"top"<<x(2) + h<<"depth"<<h - H
                            <<"n"<<nb<<(int)it.get("n", 4)<<"attach"<<c->word(1) + ".rail"<<"no_wake";
        writer(out, it.line)<<"tie"<<n<<"ring"<<n + ".stand.rail";
    }

    struct line_weight {double w = 0.0, EA = 0.0;};      // mass per length less the displaced water

    void mooring_grid(input_lines &out, const item &it, const std::map<std::string, item> &collars, const std::map<std::string, line_weight> &types,
                      const item *current)
    {
        const std::string g = it.word(1);
        const int ic = it.find("cages");
        if(ic < 0) it.fail("'cages <nx> <ny>' is required");
        const int nx = (int)it.num(ic+1), ny = (int)it.num(ic+2);
        if(nx < 1 || ny < 1) it.fail("cages: at least 1 x 1");
        const int io = it.find("center");
        if(io < 0) it.fail("'center <x y>' is required");
        const double x0 = it.num(io+1), y0 = it.num(io+2), Sx = it.need("spacing"), Sy = it.get("spacing_y", Sx);
        const double d = it.need("frame_depth"), zb = it.need("seabed"), La = it.need("anchor_length");
        const int nseg = (int)it.get("nseg", 10), nb = (int)it.need("bridles");
        if(!(Sx > 0.0) || !(Sy > 0.0) || !(d > 0.0) || !(-d > zb)) it.fail("spacing and frame_depth > 0, the frame above the seabed");
        const bool impl = !it.has("lumped");
        // the horizontal reach of an anchor line: given, or that of a line 2 % slack
        const double dz = -d - zb;
        const double reach = it.get("anchor_reach", std::sqrt(std::max(0.0, La*La*0.96 - dz*dz)));
        if(!(reach > 0.0) || La*La < reach*reach + dz*dz) it.fail("anchor_length: shorter than the way from the plate to the anchor");
        const int icol = it.find("collars");
        if(icol < 0) it.fail("'collars <names>' is required");
        std::vector<const item*> cage;
        for(int k=0; k<nx*ny; ++k)
        {
            const auto q = collars.find(it.word(icol + 1 + k));
            if(q == collars.end()) it.fail("unknown collar '" + it.word(icol + 1 + k) + "'");
            cage.push_back(&q->second);
        }
        words cu;
        if(current)
        {
            cu = {"current", current->word(1), current->word(2), current->word(3)};
            if(current->has("profile")) {cu.push_back("current_profile"); cu.push_back(current->word("profile"));}
        }
        auto plate = [&](int i, int j) {return g + ".n" + std::to_string(i) + "_" + std::to_string(j);};
        auto pos = [&](int i, int j) {return Vec3(x0 + (i - 0.5*nx)*Sx, y0 + (j - 0.5*ny)*Sy, -d);};
        const double mp = it.get("plate", 100.0);
        const int iu = it.find("buoy");
        std::string first;               // the implicit system: of the first rope
        auto rope = [&](const std::string &n, const std::string &type, double L, int ns, const words &a, const words &b)
        {
            writer w(out, it.line);
            if(impl)
            {
                w<<"rope"<<n<<"type"<<type<<"n"<<ns<<"L"<<L;
                if(first.empty()) {first = n; w<<"seabed"<<zb;} else w<<"in"<<first;
                w<<"a"; for(const auto &x : a) w<<x;
                w<<"b"; for(const auto &x : b) w<<x;
                return;
            }
            w<<"mooring"<<n<<"dynamic"<<"type"<<type<<"nseg"<<ns;
            w<<"L"<<L;
            w<<"a"; for(const auto &x : a) w<<x;
            w<<"b"; for(const auto &x : b) w<<x;
            for(const auto &x : cu) w<<x;
        };
        auto pt = [&](const Vec3 &p) {return words{num(p(0)), num(p(1)), num(p(2))};};
        auto body_at = [&](const std::string &b, const Vec3 &p) {words w{b}; for(const auto &x : pt(p)) w.push_back(x); return w;};
        // frame ropes a little shorter than the distance: the frame is taut
        const std::string ft = it.word("frame"), at = it.word("anchor"), bt = it.word("bridle");
        const double strain = it.get("frame_strain", 0.0);
        if(!impl)
            for(int j=0; j<=ny; ++j)
                for(int i=0; i<=nx; ++i)
                    writer(out, it.line)<<"point"<<plate(i, j)<<pos(i, j)<<"mass"<<mp<<"volume"<<mp/7850.0<<"CdA"<<0.5<<"no_seabed";
        // the implicit system: a node is made by the first rope that ends there
        std::map<std::string, std::string> node;
        auto end = [&](int i, int j, const std::string &rope_name, int k) -> words
        {
            if(!impl) return {plate(i, j)};
            const std::string p = plate(i, j);
            if(node.count(p)) return {node[p]};
            node[p] = rope_name + ":" + std::to_string(k);
            const Vec3 x = pos(i, j);
            words w{"at"};
            for(const auto &q : pt(x)) w.push_back(q);
            return w;
        };
        auto frame = [&](int i, int j, int i1, int j1, const std::string &n)
        {
            const double L = (pos(i1, j1) - pos(i, j)).norm()/(1.0 + strain);
            const words a = end(i, j, n, 0), b = end(i1, j1, n, nseg);
            rope(n, ft, L, nseg, a, b);
        };
        for(int j=0; j<=ny; ++j) for(int i=0; i<nx; ++i) frame(i, j, i+1, j, g + ".fx" + std::to_string(i) + "_" + std::to_string(j));
        for(int j=0; j<ny; ++j) for(int i=0; i<=nx; ++i) frame(i, j, i, j+1, g + ".fy" + std::to_string(i) + "_" + std::to_string(j));
        // anchors
        const int ih = it.find("chain");
        auto anchor = [&](int i, int j, const Vec3 &dir, const std::string &n)
        {
            const Vec3 p = pos(i, j), q = p + reach*dir + Vec3(0.0, 0.0, zb - p(2));
            const words a = body_at("ground", q);
            if(ih < 0) {rope(n, at, La, 2*nseg, a, end(i, j, n, 2*nseg)); return;}
            const std::string ct = it.word(ih+1);
            const double Lc = it.num(ih+2);
            if(!(Lc > 0.0) || Lc >= La) it.fail("chain <type> <L>: shorter than anchor_length");
            if(impl)
            {
                if(!types.count(ct) || !types.count(at)) it.fail("implicit: chain and anchor are rope types");
                // where the chain ends on the catenary of the whole line, with its mean weight in water
                Vec3 mid = q + (p - q)*(Lc/La);
                catenary_line c;
                c.L = La;
                c.EA = std::min(types.at(ct).EA, types.at(at).EA);
                c.w = 9.81*(types.at(ct).w*Lc + types.at(at).w*(La - Lc))/La;
                double H = 0.0, V = 0.0;
                if(c.w > 0.0 && catenary_solve(c, reach, p(2) - zb, H, V) && H > 0.0)
                {
                    double x = 0.0, z = 0.0;
                    catenary_profile(c, H, V, Lc, x, z);
                    mid = q - x*dir + Vec3(0.0, 0.0, z);
                }
                words w{"at"};
                for(const auto &x : pt(mid)) w.push_back(x);
                rope(n + "c", ct, Lc, nseg, a, w);
                rope(n, at, La - Lc, nseg, {n + "c:" + std::to_string(nseg)}, end(i, j, n, nseg));
                return;
            }
            writer w(out, it.line);
            w<<"mooring"<<n<<"dynamic"<<"section"<<ct<<Lc<<nseg<<"section"<<at<<La - Lc<<nseg<<"a";
            for(const auto &x : a) w<<x;
            w<<"b"; for(const auto &x : end(i, j, n, nseg)) w<<x;
            for(const auto &x : cu) w<<x;
        };
        for(int j=0; j<=ny; ++j)
        {
            anchor(0, j, Vec3(-1,0,0), g + ".ax0_" + std::to_string(j));
            anchor(nx, j, Vec3(1,0,0), g + ".ax1_" + std::to_string(j));
        }
        for(int i=0; i<=nx; ++i)
        {
            anchor(i, 0, Vec3(0,-1,0), g + ".ay0_" + std::to_string(i));
            anchor(i, ny, Vec3(0,1,0), g + ".ay1_" + std::to_string(i));
        }
        // buoys over the plates
        if(iu >= 0)
        {
            const double V = it.num(iu+1), mb = it.num(iu+2), CdA = it.num(iu+3);
            const std::string lt = it.has("buoy_line") ? it.word("buoy_line") : ft;
            for(int j=0; j<=ny; ++j)
                for(int i=0; i<=nx; ++i)
                {
                    const std::string s = std::to_string(i) + "_" + std::to_string(j), b = g + ".buoy" + s, l = g + ".bl" + s;
                    const Vec3 p = pos(i, j) + Vec3(0.0, 0.0, d);
                    if(impl)
                    {
                        words w{"at"};
                        for(const auto &x : pt(p)) w.push_back(x);
                        rope(l, lt, d, 2, end(i, j, l, 0), w);
                        writer(out, it.line)<<"node_weight"<<b<<"at"<<l + ":2"<<"mass"<<mb<<"volume"<<V<<"CdA"<<CdA;
                    }
                    else
                    {
                        writer(out, it.line)<<"point"<<b<<p<<"mass"<<mb<<"volume"<<V<<"CdA"<<CdA<<"no_seabed";
                        rope(l, lt, d, 2, {plate(i, j)}, {b});
                    }
                }
        }
        if(impl)
            for(const auto &q : node)
                writer(out, it.line)<<"node_weight"<<q.first<<"at"<<q.second<<"mass"<<mp<<"volume"<<mp/7850.0<<"CdA"<<0.5;
        // bridles: from every plate to the n nodes of the collar that face it
        for(int cj=0; cj<ny; ++cj)
            for(int ci=0; ci<nx; ++ci)
            {
                const item &co = *cage[cj*nx + ci];
                const Vec3 c = co.need_vec("center");
                const int n = (int)co.need("n");
                const bool two = co.get("pipes", 2) == 2;
                const int ip = co.find("pipe");
                const std::vector<Vec3> x = ring_nodes(co, c, n, two ? co.get("spacing", 2.0*co.num(ip+1)) : 0.0);
                const std::string pre = co.word(1) + (two ? ".q" : ".p");
                for(int q=0; q<4; ++q)
                {
                    const int i = ci + (q%2), j = cj + (q/2);
                    const Vec3 p = pos(i, j);
                    // the node nearest to the plate and its neighbours, at a spread of 90 deg over the bridles
                    int k0 = 0;
                    for(int k=1; k<n; ++k) if((x[k] - p).norm() < (x[k0] - p).norm()) k0 = k;
                    for(int b=0; b<nb; ++b)
                    {
                        const int off = nb==1 ? 0 : (int)std::lround(((double)b/(nb - 1) - 0.5)*n/6.0);
                        const int k = ((k0 + off)%n + n)%n;
                        const std::string body = k==0 ? idx(pre, 0) + ":0" : idx(pre, k-1) + ":1";
                        const std::string nm = g + ".b" + std::to_string(ci) + "_" + std::to_string(cj) + "_" + std::to_string(q) + "_" + std::to_string(b);
                        const double L = (x[k] - p).norm()*(1.0 + it.get("bridle_slack", 0.005));
                        rope(nm, bt, L, std::max(2, nseg/2), end(i, j, nm, 0), body_at(body, x[k]));
                    }
                }
            }
    }

    void barge(input_lines &out, const item &it, double rho)
    {
        const std::string n = it.word(1);
        const int ia = it.find("at"), is = it.find("size");
        if(ia < 0 || is < 0) it.fail("'at <x y>' and 'size <Lx> <Ly> <draft>' are required");
        const double x = it.num(ia+1), y = it.num(ia+2), Lx = it.num(is+1), Ly = it.num(is+2), T = it.num(is+3), h = it.get("height", 2.0*T);
        if(!(Lx > 0.0) || !(Ly > 0.0) || !(T > 0.0) || h < T) it.fail("size: lengths > 0; height at least the draft");
        const double mass = rho*Lx*Ly*T, zg = 0.5*h - T;
        writer(out, it.line)<<"body"<<n<<"mass"<<mass<<"inertia"<<mass*(Ly*Ly + h*h)/12.0<<mass*(Lx*Lx + h*h)/12.0<<mass*(Lx*Lx + Ly*Ly)/12.0
                            <<"cog"<<x<<y<<zg;
        const int ip = it.find("panels"), iw = it.find("frequencies");
        writer w(out, it.line);
        w<<"hydro"<<n + "_hydro"<<"panel"<<"box"<<Lx<<Ly<<T;
        if(ip >= 0) w<<it.word(ip+1)<<it.word(ip+2)<<it.word(ip+3); else w<<10<<5<<3;
        w<<"at"<<x<<y<<0.0<<"bodies"<<n<<"frequencies";
        if(iw >= 0) w<<it.word(iw+1)<<it.word(iw+2)<<it.word(iw+3); else w<<0.2<<2.6<<13;
        if(it.has("damping")) for(int k : {1, 2, 4, 5}) w<<"damping"<<k<<it.need("damping")*mass;
    }

    // backbone of a longline or growth line, its buoys and anchor lines; the names of its nodes: <name>:<i>
    int backbone(input_lines &out, const item &it)
    {
        const std::string n = it.word(1);
        const Vec3 a = it.need_vec("a"), b = it.need_vec("b");
        const int ns = (int)it.need("n");
        if(ns < 2) it.fail("n: at least two segments");
        const int ia = it.find("anchors");
        {
            const char *e = ia < 0 ? "ground" : "at";
            writer w(out, it.line);
            w<<"rope"<<n<<"type"<<it.word("type")<<"n"<<ns;
            if(it.has("L")) w<<"L"<<it.need("L");
            w<<"a"<<e<<a<<"b"<<e<<b;
        }
        if(ia >= 0)
        {
            const std::string rt = it.word(ia+7);
            const double L = it.num(ia+8);
            writer(out, it.line)<<"rope"<<n + "_anchor0"<<"type"<<rt<<"n"<<10<<"L"<<L<<"a"<<"ground"<<it.vec(ia+1)<<"b"<<n + ":0";
            writer(out, it.line)<<"rope"<<n + "_anchor1"<<"type"<<rt<<"n"<<10<<"L"<<L<<"a"<<"ground"<<it.vec(ia+4)<<"b"<<n + ":" + std::to_string(ns);
        }
        const int iu = it.find("buoys");
        if(iu >= 0)
        {
            const int nb = (int)it.num(iu+1);
            if(nb < 1 || nb > ns + 1) it.fail("buoys: from 1 to the number of nodes of the line");
            for(int k=0; k<nb; ++k)
            {
                const int i = nb==1 ? ns/2 : (int)std::lround((double)k*ns/(nb - 1));
                writer(out, it.line)<<"node_weight"<<n + "_buoy" + std::to_string(k)<<"at"<<n + ":" + std::to_string(i)
                                    <<"volume"<<it.num(iu+2)<<"mass"<<it.num(iu+3)<<"CdA"<<it.num(iu+4);
            }
        }
        return ns;
    }

    void longline(input_lines &out, const item &it)
    {
        const std::string n = it.word(1);
        const int ns = backbone(out, it), id = it.find("droppers");
        if(id < 0) return;
        const int nd = (int)it.num(id+1), k = (int)it.num(id+4);
        const double L = it.num(id+2);
        if(nd < 1 || nd > ns - 1) it.fail("droppers: from 1 to the number of inner nodes of the backbone (n - 1)");
        const Vec3 a = it.need_vec("a"), b = it.need_vec("b");
        const int iw = it.find("dropper_weight");
        for(int q=0; q<nd; ++q)
        {
            const int i = 1 + (nd==1 ? (ns - 2)/2 : (int)std::lround((double)q*(ns - 2)/(nd - 1)));
            const std::string dn = n + "_d" + std::to_string(q);
            const Vec3 p = a + (b - a)*((double)i/ns);
            writer(out, it.line)<<"rope"<<dn<<"type"<<it.word(id+3)<<"n"<<k<<"L"<<L<<"a"<<n + ":" + std::to_string(i)<<"b"<<"at"<<p(0)<<p(1)<<p(2) - L;
            if(iw >= 0)
                writer(out, it.line)<<"node_weight"<<dn + "_w"<<"at"<<dn + ":" + std::to_string(k)<<"mass"<<it.num(iw+1)<<"volume"<<it.num(iw+2)<<"CdA"<<0.0;
        }
    }
}

input_lines expand_farm(const input_lines &in)
{
    check_farm(in);
    static const std::set<std::string> macros = {"collar", "sinker_tube", "jump_net", "bird_net", "mooring_grid", "barge", "longline", "seaweed"};
    bool any = false;
    for(const auto &l : in) any = any || (!l.second.empty() && macros.count(l.second[0]));
    if(!any)
        return in;
    input_lines out;
    std::map<std::string, item> collars;
    item current;
    std::map<std::string, line_weight> types;
    double rho = 1025.0;
    bool wind = false;
    for(const auto &l : in) wind = wind || l.second[0]=="wind";
    for(const auto &l : in) if(l.second[0]=="rho") rho = item{l.first, l.second}.num(1);
    std::vector<item> items;
    for(const auto &l : in)
    {
        item it{l.first, l.second};
        it.first = 2;
        items.push_back(it);
        if(it.t[0]=="collar") collars[it.word(1)] = it;
        if(it.t[0]=="current") {current = it; current.first = 1;}
        if(it.t[0]=="rope_type") types[it.word(1)] = {it.need("mass") - rho*0.25*M_PI*it.need("d")*it.need("d"), it.need("EA")};
    }
    for(const item &it : items)
    {
        const std::string &k = it.t[0];
        if(k=="collar") collar(out, it, false, wind, rho);
        else if(k=="sinker_tube") collar(out, it, true, false, rho);
        else if(k=="jump_net") jump_net(out, it, collars);
        else if(k=="bird_net") bird_net(out, it, collars, wind);
        else if(k=="mooring_grid") mooring_grid(out, it, collars, types, current.t.empty() ? nullptr : &current);
        else if(k=="barge") barge(out, it, rho);
        else if(k=="longline") longline(out, it);
        else if(k=="seaweed")
        {
            const int ns = backbone(out, it), f = it.find("fronds");
            if(f < 0) it.fail("'fronds <per node> <length> <width> <thickness>' is required");
            writer w(out, it.line);
            w<<"fronds"<<it.word(1) + "_fronds"<<"on"<<it.word(1)<<"nodes"<<ns + 1;
            for(size_t i=f; i<it.t.size() && it.t[i] != "buoys" && it.t[i] != "anchors"; ++i) w<<it.word((int)i);
        }
        else out.push_back({it.line, it.t});
    }
    // no word passed over in silence; the lines written here and the others are checked where they are read
    for(const item &it : items)
        if(macros.count(it.t[0])) it.finish();
    return out;
}

}
