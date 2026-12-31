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

hydro_db solve_beside_quay(const panel_mesh &mesh, const panel_options &opt, double y0, bool lid, const std::string &gap_file)
{
    if(opt.interaction || !opt.modes.empty() || opt.qtf_potential || opt.qtf_sum > 0.0)
        throw std::runtime_error("coral: a quay with the panel solver goes with the first-order database, the near-field mean drift and "
                                 "the quadratic part of the difference-frequency QTF (no interaction, generalized modes, "
                                 "qtf_potential or qtf_sum)");
    const int N = mesh.nbody();
    // the bodies with the wall at y = 0, and their images
    double lo = 1.0e300, hi = -1.0e300;
    panel_mesh pm;
    auto add = [&](const std::vector<Vec3> &v, const panel &q, int body)
    {
        const size_t n0 = pm.p.size();
        pm.add(v, body, q.lid, q.warp);
        for(size_t k=n0; k<pm.p.size(); ++k) pm.p[k].gap = q.gap;       // a damping lid in the gap
    };
    for(const panel &q : mesh.p)
    {
        std::vector<Vec3> v;
        for(int i=0; i<q.nv; ++i)
        {
            v.push_back(q.v[i] - Vec3(0.0, y0, 0.0));
            lo = std::min(lo, v.back()(1));
            hi = std::max(hi, v.back()(1));
        }
        add(v, q, q.body);
    }
    if(lo < 0.0 && hi > 0.0)
        throw std::runtime_error("coral: the hull (or its gap_lid) reaches through the quay (y = " + std::to_string(y0) + ")");
    for(const panel &q : mesh.p)
    {
        // mirrored: the order of the vertices reversed, the normal stays outward
        std::vector<Vec3> v;
        for(int i=q.nv-1; i>=0; --i)
            v.push_back(Vec3(q.v[i](0), y0 - q.v[i](1), q.v[i](2)));
        add(v, q, N + q.body);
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
    const bool second = opt.drift > 0 || opt.qtf;
    if(second)
    {
        // the QTF of the pair for all pairs of the headings +-beta; without qtf its diagonal (the mean drift) only
        o.drift = std::max(opt.drift, 1);
        o.drift_method = 1;
        o.qtf = true;
        o.qtf_heading_band = -1.0;          // the pairs of a heading and its mirror image are needed
        if(!opt.qtf) o.qtf_band = 1.0e-9;   // the mean drift only: the diagonal in frequency
        if((int)opt.mass.size() == N && (int)opt.cog.size() == N && (int)opt.inertia.size() == N)
        {
            // the image moves as the mirror image
            const Mat3 S = Vec3(1.0, -1.0, 1.0).asDiagonal();
            for(int b=0; b<N; ++b)
                o.cog.at(b)(1) -= y0;
            for(int b=0; b<N; ++b)
            {
                o.mass.push_back(opt.mass.at(b));
                o.cog.push_back(S*o.cog[b]);
                o.inertia.push_back(S*opt.inertia.at(b)*S);
            }
            for(MatX *M : {&o.c_ext, &o.b_ext})
            {
                if(M->size() == 0) continue;
                MatX E = MatX::Zero(12*N, 12*N);
                for(int i=0; i<6*N; ++i)
                    for(int j=0; j<6*N; ++j)
                    {
                        E(i, j) = (*M)(i, j);
                        E(6*N + i, 6*N + j) = ((i + j)%2 ? -1.0 : 1.0)*(*M)(i, j);
                    }
                *M = E;
            }
        }
    }
    std::vector<double> beta = opt.beta;
    if(beta.empty()) beta.push_back(0.0);
    o.beta = beta;
    for(double b : beta)
        o.beta.push_back(-b);
    o.gap_pairs = true;                     // the elevation on a damping lid: of the incident and the reflected wave together
    panel_solver ps(pm, o);
    const hydro_db d = ps.solve();
    if(!gap_file.empty()) ps.write_gap(gap_file);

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
    // the phase at the wall of the incident wave with unit amplitude and phase zero at the origin
    auto phase = [&](int k, int j)
    {
        return std::exp(std::complex<double>(0.0, -wave_field::wavenumber(d.w[k], d.depth, d.g)*y0*std::sin(beta[j])));
    };
    for(int k=0; k<d.nfreq(); ++k)
    {
        r.A[k] = reduce(d.A[k]);
        r.B[k] = reduce(d.B[k]);
        for(int j=0; j<nh; ++j)
            r.X[k][j] = phase(k, j)*(d.X[k][j] + d.X[k][nh + j]).head(n);
    }
    if(second)
    {
        // quadratic in the waves: the incident and the reflected wave of the one with those of the other
        const int nf = d.nfreq();
        auto quad = [&](int k, int l, int j1, int j2)
        {
            VecXc T = VecXc::Zero(12*N);
            for(int s1 : {0, nh})
                for(int s2 : {0, nh})
                    T += d.qtf_at(k, l, j1 + s1, j2 + s2);
            return VecXc(phase(k, j1)*std::conj(phase(l, j2))*T.head(n));
        };
        r.D.assign(nf, std::vector<VecX>(nh, VecX::Zero(n)));
        r.has_drift = true;
        for(int k=0; k<nf; ++k)
            for(int j=0; j<nh; ++j)
                r.D[k][j] = quad(k, k, j, j).real();
        if(opt.qtf)
        {
            r.clear_qtf(d.Q.band);
            r.has_qtf = true;
            for(int j1=0; j1<nh; ++j1)
                for(int j2=0; j2<nh; ++j2)
                {
                    if(opt.qtf_heading_band >= 0.0 && std::fabs(std::remainder(beta[j1] - beta[j2], 2.0*M_PI)) > opt.qtf_heading_band + 1.0e-9)
                        continue;
                    for(int k=0; k<nf; ++k)
                        for(int l=0; l<nf; ++l)
                        {
                            if(d.Q.band >= 0 && std::abs(k - l) > d.Q.band) continue;
                            VecXc T = quad(k, l, j1, j2);
                            if(k == l && j1 == j2) T = T.real().cast<std::complex<double>>();
                            r.qtf_at(k, l, j1, j2) = T;
                        }
                }
        }
    }
    r.has_ainf = d.has_ainf;
    if(d.has_ainf)
        r.Ainf = reduce(d.Ainf);
    r.check();
    return r;
}

}
