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
// REEF3D::CORAL: the lines of fish farms checked word by word before anything is built from them. Every word is a key of its
// line or the value of the key before it. A misspelt key (which would otherwise leave its default in place without a word), a
// value that is not a finite number, out of range, of the wrong sign or not whole, a key given twice and a name that is a key of its line
// as well (it would be taken for the key) end the run with the line and the word.

#include"coral/io/coral_input_farm.h"
#include<algorithm>
#include<cmath>

namespace coral
{

namespace
{
    using item = input_item;

    // the values after a key, one letter each: n number, + number > 0, 0 number >= 0, i whole number > 0, j whole number >= 0,
    // w word, e end of a rope (a node, or a word and a point), A what a net is attached to, C names up to the next key,
    // N one to three whole numbers > 0; *: the key may be given several times
    struct key {const char *name, *values;};
    struct line {const char *word, *head; std::vector<key> keys;};       // head: the values between the name and the keys

    const std::vector<line> &lines()
    {
        static const std::vector<line> L = {
            {"collar", "w", {{"center","nnn"}, {"R","+"}, {"box","++"}, {"n","i"}, {"pipe","++"}, {"pipes","i"}, {"spacing","+"}, {"E","+"}, {"rho","+"},
                {"extra","0"}, {"brackets","j"}, {"bracket","++"}, {"handrail","+++"}, {"Cd","0"}, {"Cdt","0"}, {"Ca","0"}, {"beta","0"}, {"no_shelter",""}}},
            {"sinker_tube", "w", {{"center","nnn"}, {"R","+"}, {"box","++"}, {"n","i"}, {"pipe","++"}, {"E","+"}, {"rho","+"}, {"extra","0"}, {"dry",""},
                {"Cd","0"}, {"Cdt","0"}, {"Ca","0"}, {"beta","0"}}},
            {"jump_net", "w", {{"type","w"}, {"collar","w"}, {"n","i"}}},
            {"bird_net", "w", {{"type","w"}, {"collar","w"}, {"R","+"}, {"height","+"}, {"n","i"}, {"segments","i"}, {"pipe","++"}}},
            // (implicit: the word of earlier versions for what is the default now)
            {"mooring_grid", "w", {{"cages","ii"}, {"center","nn"}, {"spacing","+"}, {"spacing_y","+"}, {"frame_depth","+"}, {"seabed","n"}, {"collars","C"},
                {"bridles","i"}, {"frame","w"}, {"anchor","w"}, {"bridle","w"}, {"anchor_length","+"}, {"anchor_reach","+"}, {"chain","w+"}, {"plate","0"},
                {"buoy","000"}, {"buoy_line","w"}, {"frame_strain","n"}, {"bridle_slack","n"}, {"nseg","i"}, {"lumped",""}, {"implicit",""}}},
            {"barge", "w", {{"at","nn"}, {"size","+++"}, {"height","+"}, {"panels","iii"}, {"frequencies","++i"}, {"damping","0"}}},
            {"longline", "w", {{"a","nnn"}, {"b","nnn"}, {"type","w"}, {"n","i"}, {"L","+"}, {"droppers","i+wi"}, {"dropper_weight","00"}, {"buoys","i000"},
                {"anchors","nnnnnnw+"}}},
            {"seaweed", "w", {{"a","nnn"}, {"b","nnn"}, {"type","w"}, {"n","i"}, {"L","+"}, {"fronds","++++"}, {"rho","+"}, {"E","+"}, {"Cd","0"}, {"Cdt","0"},
                {"Ca","0"}, {"beta","0"}, {"segments","i"}, {"buoys","i000"}, {"anchors","nnnnnnw+"}}},
            {"current", "nnn", {{"profile","w"}, {"ramp","0"}}},
            {"water", "", {{"nu","+"}}},
            {"net_type", "w", {{"d","+"}, {"l","+"}, {"EA","+"}, {"E","+"}, {"Sn","+"}, {"rho","+"}, {"k2","n"}, {"beta","0"}, {"Ca","0"}, {"break","0"},
                {"drag","w"}, {"lift","w"}, {"Cd_scale","0"}, {"cd_max","+"}, {"Sn_max","+"}, {"sag","n"}}},
            {"rope_type", "w", {{"d","+"}, {"mass","+"}, {"EA","+"}, {"k2","n"}, {"beta","0"}, {"D","0"}, {"Cd","0"}, {"Cdt","0"}, {"Ca","0"}, {"break","0"},
                {"contact","0"}, {"compression",""}, {"EI","0"}}},
            {"cloth_type", "w", {{"Et","+"}, {"mass","+"}, {"nu","0"}, {"rho","+"}, {"beta","0"}, {"Cd","0"}, {"Cdt","0"}, {"Ca","0"}, {"sag","n"}, {"break","0"}}},
            {"net", "w", {{"type","w"}, {"circular","nn"}, {"R","+"}, {"R_bottom","+"}, {"top","n"}, {"depth","n"}, {"cone","ni"}, {"n","N"}, {"box","nn++"},
                {"open",""}, {"sheet","nnnnnnnnn"}, {"attach","A"}, {"tol","0"}, {"in","w"}, {"rigid",""}, {"no_wake",""}, {"wake_recovery","0"}}},
            {"bag", "w", {{"type","w"}, {"circular","nn"}, {"R","+"}, {"R_bottom","+"}, {"top","n"}, {"depth","n"}, {"cone","ni"}, {"n","N"}, {"box","nn++"},
                {"open",""}, {"sheet","nnnnnnnnn"}, {"attach","A"}, {"tol","0"}, {"in","w"}, {"rigid",""}, {"head","n"}, {"filling","+"}, {"pump","nnn"},
                {"leak","0"}, {"no_sloshing",""}, {"wall",""}}},
            {"skirt", "w", {{"type","w"}, {"net","w"}, {"depth","+"}, {"wall",""}}},
            {"rope", "w", {{"type","w"}, {"a","e"}, {"b","e"}, {"n","i"}, {"L","+"}, {"in","w"}, {"seabed","n"}, {"break_time","n"}}},
            {"tie", "w", {{"ring","w"}, {"type","w"}, {"L","+"}, {"n","i"}}},
            {"hang", "w", {{"ring","w"}, {"from","w"}, {"n","i"}, {"type","w"}, {"segments","i"}, {"L","+"}, {"in","w"}}},
            {"node_weight", "w", {{"at","w"}, {"mass","0"}, {"volume","0"}, {"CdA","0"}, {"Ca","0"}, {"height","+"}}},
            {"sinkers", "w", {{"net","w"}, {"n","i"}, {"mass","0"}, {"volume","0"}, {"CdA","0"}, {"Ca","0"}, {"height","+"}}},
            {"fronds", "w", {{"on","w"}, {"nodes","i"}, {"fronds","++++"}, {"rho","+"}, {"E","+"}, {"Cd","0"}, {"Cdt","0"}, {"Ca","0"}, {"beta","0"}, {"segments","i"}}},
            {"net_contact", "w", {{"ring","w*"}, {"D","+"}, {"k","+"}, {"c","0"}, {"mu","0"}, {"v_eps","+"}}},
            {"fouling", "w", {{"logistic",""}, {"dSn","0"}, {"mass","0"}, {"d50","n"}, {"tau","+"}, {"file","w"}, {"day","n"}, {"rate","0"}, {"depth","0"},
                {"rho","+"}, {"wash","n0*"}}},
            {"fish", "w", {}},
            {"ballast", "w", {{"body","w"}, {"at","nnn"}, {"mass","n"}, {"t0","n"}, {"t1","n"}}},
            {"float_pipe", "w", {{"members","wi*"}, {"D","+*"}, {"beside","w*"}, {"Cd","0"}, {"Cdt","0"}, {"Ca","0"}, {"Cda","0"}, {"strips","i"}}},
            {"pipe_ring", "w", {{"members","wi"}}},
            {"pipe_check", "w", {{"members","wi*"}, {"D","+"}, {"t","+"}, {"E","+"}}},
            {"ship_side", "w", {{"ship","w"}, {"collar","w"}, {"at","nnn"}, {"normal","nnn"}, {"D","+"}, {"size","++"}, {"stiffness","+"}, {"damping","0"},
                {"friction","0"}}},
            {"haul", "w", {{"speed","n"}, {"from","n"}, {"until","n"}, {"min","+"}}},
            {"crowd", "w", {{"mass","+"}, {"packed","+"}, {"stiffness","0"}}},
            {"feeding", "w", {{"net","w"}, {"rate","+"}, {"sink","+"}, {"tau","+"}, {"at","nn"}, {"ring","0+"}, {"fish","nn"}, {"from","n"}, {"until","n"},
                {"diffusivity","0"}, {"parcels","i"}, {"seed","j"}}},
            {"rov", "w", {{"body","w"}, {"volume","+"}, {"CdA","000"}, {"added","000"}, {"thrust","0000"}, {"zb","n"}, {"turning","000"}, {"added_inertia","000"},
                {"lag","0"}, {"wn","+"}, {"zeta","0"}, {"ff","0"}, {"way","nnnnn*"}, {"inspect","w"}, {"distance","+"}, {"depths","nn+"}, {"speed","+"},
                {"from","n"}, {"outside",""}}},
            {"input", "w", {{"current","nnn"}, {"wind",""}, {"force","wnnnnnn"}, {"haul","w"}, {"drag","w"}, {"rov","ww"}, {"start","n"}}},
            {"estimate", "w", {{"sigma","+"}, {"start","n"}, {"drift","0"}, {"min","n"}, {"max","n"}, {"step","0"}}},
            {"measure", "w", {{"sigma","+"}, {"column","j"}, {"factor","n"}, {"offset","n"}}},
            {"follow", "w", {{"column","i"}, {"factor","n"}, {"offset","n"}}},
            {"live", "", {{"window","+"}, {"settle","0"}}}};
        return L;
    }

    bool number(const std::string &w)
    {
        try {size_t n; std::stod(w, &n); return n == w.size();} catch(...) {return false;}
    }

    // letters to change from one word to the other
    int distance(const std::string &a, const std::string &b)
    {
        std::vector<int> d(b.size() + 1);
        for(size_t j=0; j<=b.size(); ++j) d[j] = (int)j;
        for(size_t i=1; i<=a.size(); ++i)
        {
            int left = d[0];
            d[0] = (int)i;
            for(size_t j=1; j<=b.size(); ++j)
            {
                const int up = d[j];
                d[j] = std::min({up + 1, d[j-1] + 1, left + (std::tolower(a[i-1]) != std::tolower(b[j-1]) ? 1 : 0)});
                left = up;
            }
        }
        return d[b.size()];
    }

    void check_line(const item &it, const line &L)
    {
        const int size = (int)it.t.size();
        std::string last = it.t[0];                 // the key whose values are read
        int i = 1;
        auto find = [&](const std::string &w) -> const key*
        {
            for(const key &k : L.keys) if(w == k.name) return &k;
            return nullptr;
        };
        auto value = [&](char c)
        {
            if(i >= size) it.fail("a value is missing after '" + last + "'");
            const std::string &w = it.t[i];
            if(c != 'w')
            {
                if(!number(w)) it.fail(find(w) ? "a value is missing after '" + last + "', before '" + w + "'" : "'" + w + "' after '" + last + "' is not a number");
                const double x = std::stod(w);
                const bool whole = c == 'i' || c == 'j';
                const char *s = !std::isfinite(x) ? "is not a finite number"
                              : std::fabs(x) > 1.0e15 ? "is out of range"
                              : whole && (x != std::floor(x) || std::fabs(x) > (c == 'i' ? 1.0e6 : 1.0e9)) ? (c == 'i' ? "is not a whole number up to 1000000" : "is not a whole number")
                              : (c == '+' || c == 'i') && !(x > 0.0) ? "must be > 0"
                              : (c == '0' || c == 'j') && x < 0.0 ? "must not be negative" : nullptr;
                if(s) it.fail("'" + last + "': " + w + " " + s);
            }
            ++i;
        };
        for(const char *c=L.head; *c; ++c) value(*c);
        std::vector<std::pair<const key*, int>> seen;
        while(i < size)
        {
            const std::string w = it.t[i];
            const key *k = find(w);
            if(!k)
            {
                // the key it looks like
                std::string near;
                int best = 1 + (int)w.size()/4;
                for(const key &q : L.keys)
                {
                    const int d = distance(w, q.name);
                    if(d <= best && d < (int)std::string(q.name).size()) {best = d - 1; near = q.name;}
                }
                it.fail((number(w) ? "the number " + w + " after the values of '" + last + "' belongs to nothing"
                                   : "unknown word '" + w + "'") + (near.empty() || number(w) ? "" : ", is it '" + near + "'?"));
            }
            const std::string v = k->values;
            const bool many = !v.empty() && v.back() == '*';
            for(const auto &q : seen) if(q.first == k && !many) it.fail("'" + w + "' is given twice");
            seen.push_back({k, i});
            last = w;
            ++i;
            for(const char c : v)
            {
                if(c == '*') break;
                if(c == 'N')
                {
                    double most = 1.0;                  // the size of the net: beyond this a slip, not a mesh
                    for(int n=0; n<3 && (n == 0 || (i < size && number(it.t[i]))); ++n)
                    {
                        value('i');
                        most *= std::stod(it.t[i-1]);
                    }
                    if(most > 1.0e6) it.fail("'" + last + "': more than 1000000 meshes");
                }
                else if(c == 'C')
                {
                    value('w');
                    while(i < size && !find(it.t[i])) ++i;
                }
                else if(c == 'A')
                {
                    const std::string to = i < size ? it.t[i] : "";
                    value('w');
                    if(to == "body" || to == "frame") value('w');
                }
                else if(c == 'e')
                {
                    const std::string to = i < size ? it.t[i] : "";
                    value('w');
                    // a node <net>:<i>, or a body or place with its point
                    if(to.find(':') == std::string::npos || (i < size && number(it.t[i]))) for(int n=0; n<3; ++n) value('n');
                }
                else
                    value(c);
            }
        }
        // a name that is a key of its line: the reader would find the name first ('sinkers' looks behind the name of the net)
        if(std::string(L.word) == "sinkers") return;
        for(const key &k : L.keys)
        {
            const int p = it.find(k.name);
            if(p < 0) continue;
            int first = -1;
            for(const auto &q : seen) if(q.first == &k) {first = q.second; break;}
            if(p != first) it.fail("'" + it.t[p] + "' is a name here and a word of this line as well: choose another name");
        }
    }
}

void check_farm(const input_lines &in)
{
    for(const auto &l : in)
        for(const line &L : lines())
            if(!l.second.empty() && l.second[0] == L.word)
            {
                item it{l.first, l.second};
                it.first = L.head[0] == 'w' ? 2 : 1;
                check_line(it, L);
                break;
            }
}

}
