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

#include"netcdf_file.h"
#include<cstring>

using namespace std;

namespace
{
    // big endian, as the format asks for
    template<class T> void big(string &s, T v)
    {
        unsigned char b[sizeof(T)];
        memcpy(b,&v,sizeof(T));
        const uint16_t one = 1;
        const bool little = *reinterpret_cast<const unsigned char*>(&one)==1;

        for(size_t k=0; k<sizeof(T); ++k)
        s.push_back(char(b[little ? sizeof(T)-1-k : k]));
    }

    template<class T> T small(const char *c)
    {
        unsigned char b[sizeof(T)];
        const uint16_t one = 1;
        const bool little = *reinterpret_cast<const unsigned char*>(&one)==1;

        for(size_t k=0; k<sizeof(T); ++k)
        b[little ? sizeof(T)-1-k : k] = (unsigned char)(c[k]);

        T v;
        memcpy(&v,b,sizeof(T));
        return v;
    }

    void name(string &s, const string &n)
    {
        big(s,int32_t(n.size()));
        s += n;
        while(s.size()%4!=0)
        s.push_back('\0');
    }
}

int netcdf_file::dim(const string &n, int len)
{
    dm.push_back({n,len});
    return int(dm.size())-1;
}

int netcdf_file::var(const string &n, char type, const vector<int> &dims)
{
    variable v;
    v.name = n;
    v.type = type;
    v.dims = dims;
    v.rec = !dims.empty() && dm[dims[0]].second==0;
    vr.push_back(v);
    return int(vr.size())-1;
}

void netcdf_file::att(int v, const string &n, const string &text)
{
    attribute a;
    a.name = n;
    a.text = text;
    (v<0 ? ga : vr[v].at).push_back(a);
}

void netcdf_file::att(int v, const string &n, double x, char type)
{
    attribute a;
    a.name = n;
    a.v = x;
    a.type = type;
    (v<0 ? ga : vr[v].at).push_back(a);
}

string netcdf_file::header(bool)
{
    string s = "CDF\x02";
    big(s,int32_t(nrec));

    big(s,int32_t(dm.empty() ? 0 : 10));
    big(s,int32_t(dm.size()));
    for(auto &d : dm)
    {
    name(s,d.first);
    big(s,int32_t(d.second));
    }

    auto list = [&](const vector<attribute> &at)
    {
        big(s,int32_t(at.empty() ? 0 : 12));
        big(s,int32_t(at.size()));

        for(const attribute &a : at)
        {
            name(s,a.name);

            if(a.type=='c')
            {
            big(s,int32_t(2));
            name(s,a.text);
            }

            else
            {
            big(s,int32_t(a.type=='f' ? 5 : 6));
            big(s,int32_t(1));
            if(a.type=='f') big(s,float(a.v)); else big(s,a.v);
            }
        }
    };

    list(ga);

    big(s,int32_t(vr.empty() ? 0 : 11));
    big(s,int32_t(vr.size()));

    for(const variable &v : vr)
    {
        name(s,v.name);
        big(s,int32_t(v.dims.size()));
        for(int d : v.dims)
        big(s,int32_t(d));
        list(v.at);
        big(s,int32_t(v.type=='f' ? 5 : 6));
        big(s,uint32_t(v.size>int64_t(0xfffffffcLL) ? 0xffffffffu : uint32_t(v.size)));
        big(s,int64_t(v.begin));
    }

    return s;
}

void netcdf_file::layout()
{
    for(variable &v : vr)
    {
        v.size = v.type=='f' ? 4 : 8;
        for(size_t k=v.rec ? 1 : 0; k<v.dims.size(); ++k)
        v.size *= dm[v.dims[k]].second;
        v.size = (v.size+3)/4*4;
    }

    int64_t at = int64_t(header(true).size());

    for(variable &v : vr)
    if(!v.rec)
    {
    v.begin = at;
    at += v.size;
    }

    recsize = 0;

    for(variable &v : vr)
    if(v.rec)
    {
    v.begin = at;
    at += v.size;
    recsize += v.size;
    }
}

bool netcdf_file::create(const string &file)
{
    nrec = 0;
    layout();
    io.open(file,ios::in | ios::out | ios::binary | ios::trunc);
    const string s = header(true);
    io.write(s.data(),streamsize(s.size()));
    io.flush();
    return bool(io);
}

bool netcdf_file::reopen(const string &file)
{
    nrec = 0;
    layout();
    const string s = header(true);
    io.open(file,ios::in | ios::out | ios::binary);

    if(!io)
    {
    io.clear();
    return false;
    }

    string f(s.size(),'\0');
    io.read(&f[0],streamsize(f.size()));

    if(!io || f.compare(0,4,s,0,4)!=0 || f.compare(8,string::npos,s,8,string::npos)!=0)
    {
    io.close();
    io.clear();
    return false;
    }

    nrec = small<int32_t>(f.data()+4);
    return true;
}

template<class T> void netcdf_file::write(int v, int rec, const T *x, size_t n)
{
    string s;
    s.reserve(n*sizeof(double));

    if(vr[v].type=='f')
    for(size_t k=0; k<n; ++k)
    big(s,float(x[k]));

    else
    for(size_t k=0; k<n; ++k)
    big(s,double(x[k]));

    io.seekp(place(v,rec));
    io.write(s.data(),streamsize(s.size()));
}

void netcdf_file::put(int v, int rec, const float *x, size_t n) {write(v,rec,x,n);}
void netcdf_file::put(int v, int rec, const double *x, size_t n) {write(v,rec,x,n);}

double netcdf_file::get(int v, int rec)
{
    char c[8];
    io.seekg(place(v,rec));
    io.read(c,vr[v].type=='f' ? 4 : 8);
    return vr[v].type=='f' ? double(small<float>(c)) : small<double>(c);
}

void netcdf_file::end_record(int rec)
{
    nrec = rec+1;
    string s;
    big(s,int32_t(nrec));
    io.seekp(4);
    io.write(s.data(),4);
    io.flush();
}
