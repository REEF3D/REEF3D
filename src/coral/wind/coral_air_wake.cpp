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

#include"coral/wind/coral_air_wake.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<bit>
#include<cmath>
#include<fstream>
#include<sstream>
#include<stdexcept>

namespace coral
{

bool air_wake::read(const std::string &file, std::string &msg)
{
    std::ifstream in(file, std::ios::binary);
    if(!in) {msg = "cannot open " + file; return false;}
    std::string l0, l1, l2;
    std::getline(in, l0); std::getline(in, l1); std::getline(in, l2);
    if(l0.rfind("CORAL_AIR_WAKE 1", 0) != 0) {msg = file + " is not an air wake (CORAL_AIR_WAKE 1)"; return false;}
    std::istringstream s1(l1), s2(l2);
    if(!(s1 >> nx >> ny >> nz >> nt) || nx < 2 || ny < 2 || nz < 2 || nt < 1) {msg = file + ": nx ny nz (2 or more), nt"; return false;}
    if(!(s2 >> x0 >> y0 >> z0 >> dx >> dy >> dz >> dt >> U_f) || !(std::min({dx, dy, dz, dt, U_f}) > 0.0))
    {
        msg = file + ": x0 y0 z0 dx dy dz dt U_f, the last five positive";
        return false;
    }
    const size_t n = size_t(3)*nx*ny*nz*nt;
    data.resize(n);
    in.read(reinterpret_cast<char*>(data.data()), std::streamsize(n*sizeof(float)));
    if(size_t(in.gcount()) != n*sizeof(float)) {msg = file + ": shorter than its header says"; return false;}
    if constexpr(std::endian::native == std::endian::big)
        for(float &v : data)
        {
            char *b = reinterpret_cast<char*>(&v);
            std::swap(b[0], b[3]); std::swap(b[1], b[2]);
        }
    for(float v : data)
        if(!std::isfinite(v)) {msg = file + ": not a number in the velocities"; return false;}
    return true;
}

bool air_wake::write(const std::string &file, std::string &msg) const
{
    std::ofstream out(file, std::ios::binary);
    out.precision(12);
    out << "CORAL_AIR_WAKE 1\n" << nx << " " << ny << " " << nz << " " << nt << "\n"
        << x0 << " " << y0 << " " << z0 << " " << dx << " " << dy << " " << dz << " " << dt << " " << U_f << "\n";
    out.write(reinterpret_cast<const char*>(data.data()), std::streamsize(data.size()*sizeof(float)));
    if(!out) {msg = "cannot write " + file; return false;}
    return true;
}

void air_wake::place(const model &m, int body, const Vec3 &at, const Vec3 &along, const Vec3 &up, double U, double start, double taper)
{
    if(body < 0) throw std::runtime_error("coral::air_wake " + name_ + ": it needs a body that carries it");
    const rigid_body &b = m.body(body);
    body_ = body;
    at_ = b.to_body(at);
    Vec3 z = up.normalized(), x = along - along.dot(z)*z;
    if(!(x.norm() > 1.0e-9)) throw std::runtime_error("coral::air_wake " + name_ + ": along must not be up");
    x.normalize();
    Mat3 Q;
    Q.col(0) = x; Q.col(1) = z.cross(x); Q.col(2) = z;
    Q_ = b.R.transpose()*Q;
    U_ = U; start_ = start; taper_ = std::max(taper, 0.0);
}

Vec3 air_wake::local(const Vec3 &q, double tau) const
{
    const double L[3] = {(nx - 1)*dx, (ny - 1)*dy, (nz - 1)*dz}, a[3] = {q(0) - x0, q(1) - y0, q(2) - z0};
    double f = 1.0;
    for(int d=0; d<3; ++d)
    {
        const double e = std::min(a[d], L[d] - a[d]);
        if(e <= 0.0) return Vec3::Zero();
        if(taper_ > 0.0) f *= std::min(1.0, e/taper_);
    }
    const double h[3] = {dx, dy, dz};
    const int n[3] = {nx, ny, nz};
    int i[3];
    double w[3];
    for(int d=0; d<3; ++d)
    {
        i[d] = std::min(int(a[d]/h[d]), n[d] - 2);
        w[d] = a[d]/h[d] - i[d];
    }
    double s = std::fmod(tau/dt, double(nt));
    if(s < 0.0) s += nt;
    const int t0 = std::min(int(s), nt - 1), t1 = (t0 + 1)%nt;
    const double wt = s - t0;
    Vec3 u = Vec3::Zero();
    for(int l=0; l<2; ++l)
    {
        const double cl = l ? wt : 1.0 - wt;
        if(cl == 0.0) continue;
        for(int k=0; k<8; ++k)
        {
            const int p = k&1, r = (k>>1)&1, o = (k>>2)&1;
            const double c = cl*(p ? w[0] : 1.0 - w[0])*(r ? w[1] : 1.0 - w[1])*(o ? w[2] : 1.0 - w[2]);
            const size_t j = 3*(size_t(i[0] + p) + size_t(nx)*(size_t(i[1] + r) + size_t(ny)*(size_t(i[2] + o) + size_t(nz)*size_t(l ? t1 : t0))));
            u += c*Vec3(data[j], data[j+1], data[j+2]);
        }
    }
    return f*u;
}

Vec3 air_wake::velocity(const model &m, const Vec3 &p, double t) const
{
    const rigid_body &b = m.body(body_);
    return U_*(b.R*(Q_*local(Q_.transpose()*(b.to_body(p) - at_), (t + start_)*U_/U_f)));
}

}
