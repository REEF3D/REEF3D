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

#ifndef NETCDF_FILE_H_
#define NETCDF_FILE_H_

#include<cstdint>
#include<fstream>
#include<string>
#include<vector>

/*--------------------------------------------------------------------
Writer of a NetCDF classic file (64-bit offset format, CDF-2) without a library: fixed dimensions, one unlimited dimension
(the records), variables of type float and double, text and number attributes. No lexer or MPI dependency: unit test
Regression/unit/netcdf_file_test.cpp

  netcdf_file f;
  int t = f.dim("time",0), x = f.dim("x",100);          0: the unlimited one
  int v = f.var("depth",'f',{t,x}); f.att(v,"units","m");
  f.create("out.nc");                                   writes the header; after it no new definitions
  f.put(v,-1,data,n);                                   a variable without the record dimension
  f.put(v,rec,data,n);                                  record rec (0, 1, ...); f.end_record(rec) counts it in the header
A run that continues: f.reopen("out.nc") is true where the file has the same definitions; records() and get give what is there
--------------------------------------------------------------------*/

class netcdf_file
{
public:
    int dim(const std::string &name, int len);
    int var(const std::string &name, char type, const std::vector<int> &dims);      // type 'f' or 'd'
    void att(int var, const std::string &name, const std::string &text);            // var -1: of the file
    void att(int var, const std::string &name, double v, char type);

    bool create(const std::string &file);
    bool reopen(const std::string &file);
    void put(int var, int rec, const float *v, size_t n);
    void put(int var, int rec, const double *v, size_t n);
    double get(int var, int rec);                                                   // the first value
    void end_record(int rec);
    int records() const {return nrec;}
    bool good() const {return bool(io);}

private:
    struct attribute {std::string name, text; double v = 0.0; char type = 'c';};
    struct variable {std::string name; char type = 'f'; std::vector<int> dims; std::vector<attribute> at; int64_t begin = 0, size = 0; bool rec = false;};

    std::string header(bool offsets);
    void layout();
    template<class T> void write(int var, int rec, const T *v, size_t n);
    int64_t place(int var, int rec) const {return vr[var].begin + (rec<0 ? 0 : int64_t(rec)*recsize);}

    std::vector<std::pair<std::string,int>> dm;
    std::vector<variable> vr;
    std::vector<attribute> ga;
    int64_t recsize = 0;
    int nrec = 0;
    std::fstream io;
};

#endif
