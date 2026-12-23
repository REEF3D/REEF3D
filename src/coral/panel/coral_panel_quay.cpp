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

#include"coral/panel/coral_panel_quay.h"
#include"coral/hydro/coral_waves.h"
#include<cmath>
#include<complex>
#include<stdexcept>

namespace coral
{

hydro_db solve_beside_quay(const panel_mesh &mesh, const panel_options &opt, double y0, bool lid)
{
    if(opt.drift || opt.qtf || opt.interaction || !opt.modes.empty())
        throw std::runtime_error("coral: a quay with the panel solver goes with the first-order database only (no drift, QTF, "
                                 "interaction or generalized modes)");
    const int N = mesh.nbody();
    // the bodies with the wall at y = 0, and their images
    double lo = 1.0e300, hi = -1.0e300;
    panel_mesh pm;
    for(const panel &q : mesh.p)
    {
        std::vector<Vec3> v;
        for(int i=0; i<q.nv; ++i)
        {
            v.push_back(q.v[i] - Vec3(0.0, y0, 0.0));
            lo = std::min(lo, v.back()(1));
            hi = std::max(hi, v.back()(1));
        }
        pm.add(v, q.body, false, q.warp);
    }
    if(lo < 0.0 && hi > 0.0)
        throw std::runtime_error("coral: the hull reaches through the quay (y = " + std::to_string(y0) + ")");
    for(const panel &q : mesh.p)
    {
        // mirrored: the order of the vertices reversed, the normal stays outward
        std::vector<Vec3> v;
        for(int i=q.nv-1; i>=0; --i)
            v.push_back(Vec3(q.v[i](0), y0 - q.v[i](1), q.v[i](2)));
        pm.add(v, N + q.body, false, q.warp);
    }
    if(lid) pm.add_lid();

    panel_options o = opt;
    o.name.resize(N);
    o.ref.resize(N, Vec3::Zero());
    for(int b=0; b<N; ++b)
        o.ref[b](1) -= y0;
    for(int b=0; b<N; ++b)
    {
        o.name.push_back(o.name[b] + "_image");
        o.ref.push_back(Vec3(o.ref[b](0), -o.ref[b](1), o.ref[b](2)));
    }
    std::vector<double> beta = opt.beta;
    if(beta.empty()) beta.push_back(0.0);
    o.beta = beta;
    for(double b : beta)
        o.beta.push_back(-b);
    const hydro_db d = panel_solver(pm, o).solve();

    const int nh = (int)beta.size(), n = 6*N;
    hydro_db r;
    r.resize(N, d.nfreq(), nh);
    r.rho = d.rho;
    r.g = d.g;
    r.depth = d.depth;
    r.w = d.w;
    r.beta = beta;
    for(int b=0; b<N; ++b)
    {
        r.body[b] = d.body[b];
        r.body[b].ref(1) += y0;
        r.body[b].cob(1) += y0;
    }
    auto reduce = [&](const MatX &M)
    {
        MatX R = M.topLeftCorner(n, n);
        for(int j=0; j<n; ++j)
            R.col(j) += (j%2 ? -1.0 : 1.0)*M.block(0, n + j, n, 1);
        return R;
    };
    r.C = d.C.topLeftCorner(n, n);
    for(int k=0; k<d.nfreq(); ++k)
    {
        r.A[k] = reduce(d.A[k]);
        r.B[k] = reduce(d.B[k]);
        const double kw = wave_field::wavenumber(d.w[k], d.depth, d.g);
        for(int j=0; j<nh; ++j)
            r.X[k][j] = std::exp(std::complex<double>(0.0, -kw*y0*std::sin(beta[j])))*(d.X[k][j] + d.X[k][nh + j]).head(n);
    }
    r.has_ainf = d.has_ainf;
    if(d.has_ainf)
        r.Ainf = reduce(d.Ainf);
    r.check();
    return r;
}

}
