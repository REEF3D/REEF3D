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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef GRIDFILE_V2_H_
#define GRIDFILE_V2_H_

// DIVEMesh -> REEF3D grid format, version 2 (reader; the writer as in DIVEMesh, for dmpart)
//
// file     = magic[8] | int32 version | int32 endian marker | section* | "END "
// section  = char tag[4] | int64 nbytes | payload[nbytes]
//
// DIVEMesh_Grid/grid-geometry.dat (one file, all ranks)
//   GHDR  int32 nint, int32[nint], int32 ndbl, double[ndbl]
//   OBJS  int32 nobj, per object: int32 role, keyword, index, raymode, invert,
//                                 int64 tri offset, int64 tri count, int32 npar, double[npar]
//   VERT  int64 nvert, double[3*nvert]  unique vertices x y z
//   TIDX  table(ntri x 3)                vertex indices of the triangles
//   CURV  int32 nint=3, int32 layout version, ni, nj, int32 ndbl, double[ndbl] (R 2, R 3 wl,
//         R 3 margin, R 5, raster spacing), double x[n], y[n], zbed[n] with n = (ni+1)(nj+1),
//         node (i,j) at i + (ni+1)*j: river corridor grid (R 1 1), i along the river from the
//         inflow, j across from the right bank; optional (geo_mesh::curv_*)
//
// DIVEMesh_Grid/grid-%06i.dat (one file per rank)
//   HEAD  int32 nint, int32[nint], int32 ndbl, double[ndbl]
//   FLAG  run-length coded int32 cell flags, i-j-k order: int64 nrun, (int32 value, int32 length)[nrun]
//   NODE  double XN[knox+1+2*marge], YN[...], ZN[...]
//   SURF  table(nsurf x 5)               i j k side group
//   PARA  6 x table(n x 3)               i j k
//   PACO  6 x table(n x 3)               i j k
//   SLFL  run-length coded int32 column flags, i-j order
//   SLPA  4 x table(n x 2)               i j
//   SLPC  4 x table(n x 2)               i j
//
// table(n x c): int64 n, int32 c, then column by column the differences to the
//               previous row, zigzag and varint coded (1 byte for |difference| < 64)
//   GEOB  double[knox*knoy]              geodat bed level (if G 10 > 0)
//   DATA  double[knox*knoy]              interpolated data (if D 10 > 0)

#include<vector>
#include<string>
#include<cstring>
#include<cstdint>
#include<fstream>
#include<iostream>
#include<cstdlib>
#include<climits>
#include<limits>
#include<sys/mman.h>
#include<sys/stat.h>
#include<fcntl.h>
#include<unistd.h>

namespace gridv2
{
    const char magic_grid[8] = {'D','M','G','R','I','D','0','2'};
    const char magic_geom[8] = {'D','M','G','E','O','M','0','2'};
    const char magic_glob[8] = {'D','M','G','L','O','B','0','2'};   // DIVEMesh M 50 1, 2: grid-global.dat
    const int version = 2;
    const int endian = 0x01020304;

    struct section
    {
        const char *data = nullptr;
        size_t size = 0;
        size_t pos = 0;
        bool good = true;

        bool get(void *val, size_t bytes)
        {
            if(pos+bytes>size)
            {
                good = false;
                std::memset(val,0,bytes);
                return false;
            }

            std::memcpy(val,data+pos,bytes);
            pos += bytes;
            return true;
        }

        int get_int()          { int v=0; get(&v,sizeof(int)); return v; }
        long long get_i64()    { int64_t v=0; get(&v,sizeof(int64_t)); return (long long)v; }
        double get_double()    { double v=0.0; get(&v,sizeof(double)); return v; }

        void get_list(std::vector<int> &iv, std::vector<double> &dv)
        {
            const int ni = get_int();
            iv.resize(ni>0 ? ni : 0);
            for(int &v : iv)
            v = get_int();

            const int nd = get_int();
            dv.resize(nd>0 ? nd : 0);
            for(double &v : dv)
            v = get_double();
        }

        uint64_t get_varint()
        {
            uint64_t v=0;
            int shift=0;

            while(pos<size && shift<64)
            {
                const unsigned char b = (unsigned char)data[pos++];
                v |= uint64_t(b & 127u) << shift;

                if((b & 128u)==0)
                return v;

                shift += 7;
            }

            good = false;
            return 0;
        }

        // integer table of nrow x ncol, row-major result; false if the shape differs
        bool get_table(std::vector<int> &out, long long nrow, int ncol)
        {
            return get_table_rows(out,nrow,ncol);
        }

        // as get_table; the row count of record is the int64 count stored with the table: a header count of
        // -1 or INT_MAX (DIVEMesh writes min(count, INT_MAX) into the int32 header lists) takes it, nrow returns it
        bool get_table_rows(std::vector<int> &out, long long &nrow, int ncol)
        {
            const long long n = get_i64();
            const int c = get_int();

            if(c!=ncol || n<0 || (nrow>=0 && nrow!=INT_MAX && n!=nrow) || (nrow==INT_MAX && n<nrow))
            {
                good = false;
                return false;
            }

            nrow = n;
            out.assign(size_t(nrow)*size_t(ncol),0);

            for(int cc=0; cc<ncol; ++cc)
            {
                long long prev=0;

                for(long long r=0; r<nrow; ++r)
                {
                    const uint64_t z = get_varint();
                    const long long d = (long long)(z >> 1) ^ -(long long)(z & 1u);
                    prev += d;
                    out[size_t(r)*size_t(ncol)+cc] = int(prev);
                }
            }

            return good;
        }

        // run-length coded ints, expanded to num values
        bool get_rle(std::vector<int> &out, size_t num)
        {
            return get_rle_as(out,num);
        }

        // the same into a narrower integer type (flags in one byte): false if a value does not fit
        template<class T>
        bool get_rle_as(std::vector<T> &out, size_t num)
        {
            out.resize(num);

            const long long nrun = get_i64();
            size_t q=0;

            for(long long r=0; r<nrun; ++r)
            {
                const int val = get_int();
                const int len = get_int();

                if(len<0 || q+size_t(len)>num || val<int(std::numeric_limits<T>::min()) || val>int(std::numeric_limits<T>::max()))
                {
                    good = false;
                    return false;
                }

                for(int l=0; l<len; ++l)
                out[q++] = T(val);
            }

            if(q!=num)
            good = false;

            return good;
        }

        bool done() const { return pos==size; }
    };

    struct reader
    {
        std::vector<char> buf;
        std::vector<std::string> tag;
        std::vector<size_t> off, len;
        std::string error;
        std::string name;
        bool good = true;

        // the bytes of the file: mapped read-only (large global grid files: the pages are file-backed and can
        // be dropped by the system, instead of a copy in memory), else buf
        const char *base = nullptr;
        size_t nbytes = 0;
        void *mapped = nullptr;
        size_t mapsize = 0;

        reader() = default;
        reader(const reader&) = delete;
        reader& operator=(const reader&) = delete;
        ~reader() { release(); }

        // frees the bytes of the file; sections found before are no longer valid
        void release()
        {
            if(mapped!=nullptr)
            munmap(mapped,mapsize);
            mapped = nullptr;
            mapsize = 0;
            std::vector<char>().swap(buf);
            base = nullptr;
            nbytes = 0;
            tag.clear();
            off.clear();
            len.clear();
        }

        bool open(const char *fname, const char magic[8])
        {
            release();
            name = fname;

            const int fd = ::open(fname,O_RDONLY);
            struct stat st;

            if(fd>=0 && fstat(fd,&st)==0 && st.st_size>0)
            {
                void *m = mmap(nullptr,size_t(st.st_size),PROT_READ,MAP_PRIVATE,fd,0);

                if(m!=MAP_FAILED)
                {
                    mapped = m;
                    mapsize = size_t(st.st_size);
                    base = static_cast<const char*>(m);
                    nbytes = mapsize;
                    ::close(fd);
                    return parse(magic);
                }
            }

            if(fd>=0)
            ::close(fd);

            std::ifstream in(fname, std::ios_base::binary | std::ios_base::ate);

            if(!in)
            {
                error = "Could not open DIVEMesh grid file: " + name;
                return false;
            }

            const std::streamsize n = in.tellg();
            in.seekg(0);

            buf.resize(size_t(n>0 ? n : 0));

            if(n>0 && !in.read(buf.data(),n))
            {
                error = "Could not read DIVEMesh grid file: " + name;
                return false;
            }

            base = buf.data();
            nbytes = buf.size();
            return parse(magic);
        }

        // a grid file in memory (REEF3D M 40: built by dmpart from the global grid file)
        bool open_buffer(std::vector<char> &&b, const char *nm, const char magic[8])
        {
            release();
            name = nm;
            buf = std::move(b);
            base = buf.data();
            nbytes = buf.size();
            return parse(magic);
        }

        bool parse(const char magic[8])
        {
            tag.clear();
            off.clear();
            len.clear();

            if(nbytes<16 || std::memcmp(base,magic,8)!=0)
            {
                error = "DIVEMesh grid file " + name + " is not in grid format v2";
                return false;
            }

            int ver=0, end=0;
            std::memcpy(&ver,base+8,sizeof(int));
            std::memcpy(&end,base+12,sizeof(int));

            if(end!=endian)
            {
                error = "DIVEMesh grid file " + name + " has a different byte order";
                return false;
            }

            if(ver!=version)
            {
                error = "DIVEMesh grid file " + name + ": unsupported grid format version " + std::to_string(ver);
                return false;
            }

            // section index
            size_t pos = 16;
            bool closed = false;

            while(pos+12<=nbytes)
            {
                std::string t(base+pos,4);
                int64_t nb=0;
                std::memcpy(&nb,base+pos+4,sizeof(int64_t));
                pos += 12;

                if(nb<0 || pos+size_t(nb)>nbytes)
                {
                    error = "DIVEMesh grid file " + name + " is truncated";
                    return false;
                }

                if(t=="END ")
                {
                    closed = true;
                    break;
                }

                tag.push_back(t);
                off.push_back(pos);
                len.push_back(size_t(nb));

                pos += size_t(nb);
            }

            if(!closed)
            {
                error = "DIVEMesh grid file " + name + " is truncated";
                return false;
            }

            return true;
        }

        bool find(const char *t, section &sc)
        {
            for(size_t q=0; q<tag.size(); ++q)
            if(tag[q]==std::string(t,4))
            {
                sc.data = base+off[q];
                sc.size = len[q];
                sc.pos = 0;
                sc.good = true;
                return true;
            }

            return false;
        }

        void check(const section &sc)
        {
            if(!sc.good)
            good = false;
        }

        bool ok() const { return good; }

        template<class L>
        void fail(L *p, const char *msg)
        {
            std::cout<<std::endl<<"!!! rank "<<p->mpirank<<": "<<name<<": "<<msg<<" !!!"<<std::endl<<std::endl;
            std::exit(1);
        }
    };

    // the writer of DIVEMesh (REEF3D M 40: dmpart builds the grid files of the ranks in memory)
    struct writer
    {
        std::vector<char> buf;

        void put(const void *val, size_t bytes)
        {
            const size_t m = buf.size();
            buf.resize(m+bytes);
            std::memcpy(&buf[m],val,bytes);
        }

        void put_int(int val)          { put(&val,sizeof(int)); }
        void put_i64(long long val)    { int64_t v=val; put(&v,sizeof(int64_t)); }
        void put_double(double val)    { put(&val,sizeof(double)); }

        void start(const char magic[8])
        {
            put(magic,8);
            put_int(version);
            put_int(endian);
        }

        // returns the position of the length field
        size_t begin(const char tag[4])
        {
            put(tag,4);
            const size_t pos = buf.size();
            put_i64(0);
            return pos;
        }

        void end(size_t pos)
        {
            const int64_t n = int64_t(buf.size() - pos - sizeof(int64_t));
            std::memcpy(&buf[pos],&n,sizeof(int64_t));
        }

        void finish()
        {
            end(begin("END "));
        }

        void put_varint(uint64_t v)
        {
            while(v>=128u)
            {
                const unsigned char b = (unsigned char)(v & 127u) | 128u;
                put(&b,1);
                v >>= 7;
            }

            const unsigned char b = (unsigned char)v;
            put(&b,1);
        }

        // integer table, column by column: zigzag varint of the difference to the previous row
        template<class Get>
        void put_table(long long nrow, int ncol, Get get)
        {
            put_i64(nrow);
            put_int(ncol);

            for(int c=0; c<ncol; ++c)
            {
                long long prev=0;

                for(long long r=0; r<nrow; ++r)
                {
                    const long long v = get(r,c);
                    const long long d = v - prev;
                    prev = v;

                    put_varint((uint64_t(d) << 1) ^ uint64_t(d >> 63));
                }
            }
        }

        // run-length coding of an int sequence
        template<class Get>
        void put_rle(size_t num, Get get)
        {
            const size_t pos = buf.size();
            put_i64(0);

            long long nrun=0;
            size_t q=0;

            while(q<num)
            {
                const int val = get(q);
                size_t len=1;

                while(q+len<num && get(q+len)==val && len<2147483647u)
                ++len;

                put_int(val);
                put_int(int(len));
                ++nrun;
                q+=len;
            }

            const int64_t n = nrun;
            std::memcpy(&buf[pos],&n,sizeof(int64_t));
        }
    };
}

#endif
