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


#ifndef CFD_DEVICE_H_
#define CFD_DEVICE_H_

#include <string>

struct cfd_host_par;

//  REEF3D::CFD on a device (N 68): the backend that holds arrays and runs the
//  kernels of cfd_device_kernels.h on them.
//
//    N 68 2  reference - the kernels in loops on the CPU, single precision;
//            for testing the device path on any machine
//    N 68 3  reference in double - the numbers of the CPU code; tells a
//            difference of the scheme from one of the precision
//    N 68 1  Metal, the GPU of an Apple Silicon Mac: not built yet.  It comes
//            with the step that stays on the device; a kernel launched from
//            the CPU step with its fields converted in and out would cost
//            more than it saves.
//
//  One device per rank, with the layout of the fields of the rank.  The
//  arrays are one block of numbers (single or double precision) and one block
//  of bytes; a kernel takes the offsets of its arrays in its parameters.

class cfd_device
{
public:
    virtual ~cfd_device(){}

    //  N 68 2 and 3; nullptr with a message for a kind that is not available
    static cfd_device* create(int kind,std::string &err);

    //  "reference (CPU, single precision)"
    virtual std::string name() const=0;

    //  1: single precision, 2: double
    virtual int precision() const=0;

    //  the two blocks, zeroed; the entries of the block of numbers, the bytes
    virtual void build(long nreal,long nbyte)=0;

    //  n numbers from the host to the entries off .. off+n-1 of the block, and back
    virtual void put(long off,const double *src,long n)=0;
    virtual void get(long off,double *dst,long n)=0;

    //  the block of bytes, host-visible
    virtual unsigned char* bytes()=0;

    //  a kernel of cfk_kernel on all its work items
    virtual void launch(int kernel,const cfd_host_par &H)=0;

    //  wait for everything launched; false with a message if the device failed
    virtual bool sync(std::string &err)=0;
};

#endif
