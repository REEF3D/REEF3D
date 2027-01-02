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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"coral/io/coral_checkpoint.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include<cmath>
#include<cstdint>
#include<cstdio>
#include<cstdlib>
#include<cstring>
#include<fstream>
#include<sstream>
#include<stdexcept>

namespace coral
{

namespace
{
    const char magic[9] = "CORALCP1";

    // one line per part of the model
    std::string describe(const model &m)
    {
        std::ostringstream o;
        o<<m.nbody()<<" bodies\n"<<m.ncoord()<<" coordinates\n"<<m.ncon()<<" constraint equations\n";
        for(const auto &l : m.load_list) o<<"load "<<l->name()<<"\n";
        return o.str();
    }
    void put(std::ofstream &f, const std::vector<double> &v)
    {
        const int64_t n = (int64_t)v.size();
        f.write(reinterpret_cast<const char*>(&n), sizeof(n));
        f.write(reinterpret_cast<const char*>(v.data()), (std::streamsize)(n*sizeof(double)));
    }
    void get(std::ifstream &f, std::vector<double> &v)
    {
        int64_t n = 0;
        f.read(reinterpret_cast<char*>(&n), sizeof(n));
        if(!f || n < 0) throw std::runtime_error("the file is not complete");
        const std::streampos p = f.tellg();
        f.seekg(0, std::ios::end);
        if(f.tellg() - p < (std::streamoff)(n*(int64_t)sizeof(double))) throw std::runtime_error("the file is not complete");
        f.seekg(p);
        v.resize((size_t)n);
        f.read(reinterpret_cast<char*>(v.data()), (std::streamsize)(n*sizeof(double)));
    }
    double start(std::ifstream &f, const std::string &file, std::string &what)
    {
        if(!f) throw std::runtime_error("restart: cannot read " + file);
        char m[8];
        f.read(m, 8);
        if(!f || std::memcmp(m, magic, 8)!=0) throw std::runtime_error("restart: " + file + " is not a checkpoint of CORAL");
        double t = 0.0;
        int64_t n = 0;
        f.read(reinterpret_cast<char*>(&t), sizeof(t));
        f.read(reinterpret_cast<char*>(&n), sizeof(n));
        if(!f || n < 0 || n > 100000000) throw std::runtime_error("restart: " + file + " is not complete");
        what.resize((size_t)n);
        f.read(&what[0], (std::streamsize)n);
        return t;
    }
}

void write_checkpoint(const std::string &file, const model &m, const timeint &ti, double t, const std::vector<double> &extra)
{
    const std::string tmp = file + ".new", what = describe(m);
    {
        std::ofstream f(tmp, std::ios::binary);
        const int64_t n = (int64_t)what.size();
        f.write(magic, 8);
        f.write(reinterpret_cast<const char*>(&t), sizeof(t));
        f.write(reinterpret_cast<const char*>(&n), sizeof(n));
        f.write(what.data(), (std::streamsize)n);
        put(f, extra);
        std::vector<double> v;
        ti.save_state(v);
        put(f, v);
        v.clear();
        m.save_state(v);
        put(f, v);
        f.close();
        if(!f) throw std::runtime_error("checkpoint: cannot write " + tmp);
    }
    std::remove(file.c_str());
    if(std::rename(tmp.c_str(), file.c_str())!=0) throw std::runtime_error("checkpoint: cannot write " + file);
}

double checkpoint_time(const std::string &file)
{
    std::ifstream f(file, std::ios::binary);
    std::string what;
    return start(f, file, what);
}

double read_checkpoint(const std::string &file, model &m, timeint &ti, std::vector<double> &extra)
{
    std::ifstream f(file, std::ios::binary);
    std::string what;
    const double t = start(f, file, what);
    const std::string now = describe(m);
    if(what!=now)
    {
        // the first line that differs
        std::istringstream a(what), b(now);
        std::string x, y;
        do
        {
            if(!std::getline(a, x)) x = "nothing more";
            if(!std::getline(b, y)) y = "nothing more";
        } while(x==y);
        throw std::runtime_error("restart: another model in " + file + ": '" + x + "' there, '" + y + "' in the input");
    }
    try
    {
        get(f, extra);
        std::vector<double> v;
        size_t k = 0;
        get(f, v);
        if(!ti.load_state(m, v, k)) throw std::runtime_error("the state of the time integration does not fit");
        get(f, v);
        k = 0;
        if(!m.load_state(v, k)) throw std::runtime_error("the state of a load does not fit (or it has none for a restart)");
    }
    catch(const std::runtime_error &e) {throw std::runtime_error("restart: " + file + ": " + e.what());}
    return t;
}

bool cut_results(const std::string &file, double t, size_t columns)
{
    const std::string tmp = file + ".new";
    bool fits = false;
    {
        std::ifstream in(file);
        if(!in) return false;
        std::ofstream out(tmp);
        std::string l;
        while(std::getline(in, l))
        {
            if(l.compare(0, 3, "# t")==0)
            {
                std::istringstream w(l);
                size_t n = 0;
                for(std::string q; w>>q; ) ++n;
                fits = n==columns + 1;
            }
            if(!l.empty() && l[0]!='#' && std::strtod(l.c_str(), nullptr) > t + 1.0e-9*(1.0 + std::fabs(t))) break;
            out<<l<<"\n";
        }
        out.close();
        if(!out) throw std::runtime_error("CORAL: cannot write " + tmp);
    }
    if(!fits) {std::remove(tmp.c_str()); return false;}
    std::remove(file.c_str());
    if(std::rename(tmp.c_str(), file.c_str())!=0) throw std::runtime_error("CORAL: cannot write " + file);
    return true;
}

}
