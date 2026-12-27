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
// REEF3D::CORAL: movable rocks, see coral_rock_bed.h.

#include"coral/rock/coral_rock_bed.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>
#include<limits>
#include<map>
#include<random>
#include<sstream>
#include<stdexcept>

namespace coral
{

rock_bed::rock_bed(const std::string &name, const std::string &file, const rock_props &p, const Vec3 &gravity) : name_(name), pr_(p)
{
    core_.gravity = gravity;
    core_.tol = 1.0e-4;
    core_.maxiter = pr_.iterations;
    core_.polishevery = pr_.iterations>1000 ? core_.polishevery : 0;   // the exact solve of resting contacts seldom succeeds under waves, and is most of the time
    read(file);
    core_.initialize();
    const size_t n = core_.bodies.size();
    J_.assign(n, Vec3::Zero());
    H_.assign(n, Vec3::Zero());
    u_.assign(n, Vec3::Zero());
    du_.assign(n, Vec3::Zero());
    e_.assign(n, 0.0);
    p_.assign(n, 0.0);
    ztop_.assign(n, 0.0);
    Fl_.assign(n, 0.0);
    x0_.resize(n);
    for(size_t i=0; i<n; ++i)
        x0_[i] = core_.bodies[i].x;
    index_bodies();
}

void rock_bed::set_current_profile(const std::vector<double> &z, const std::vector<Vec3> &u)
{
    if(z.size() != u.size() || z.empty())
        throw std::runtime_error("coral::rock_bed: a current profile needs a velocity per height");
    for(size_t i=1; i<z.size(); ++i)
        if(!(z[i] > z[i-1])) throw std::runtime_error("coral::rock_bed: the heights of the current profile must increase");
    cz_ = z;
    cu_ = u;
}

Vec3 rock_bed::current_at(double z) const
{
    if(cz_.empty())
        return cur_;
    if(z <= cz_.front()) return cur_ + cu_.front();
    if(z >= cz_.back()) return cur_ + cu_.back();
    const size_t j = std::upper_bound(cz_.begin(), cz_.end(), z) - cz_.begin();
    const double f = (z - cz_[j-1])/(cz_[j] - cz_[j-1]);
    return cur_ + (1.0 - f)*cu_[j-1] + f*cu_[j];
}

void rock_bed::set_output(const std::string &file, double dt)
{
    outfile_ = file;
    odt_ = dt;
}

// the format of REEF3D::DEM (dem_f::read_input); what belongs to the flow grid is passed over
void rock_bed::read(const std::string &file)
{
    std::ifstream in(file);
    if(!in) throw std::runtime_error("rocks: cannot open " + file);
    const size_t sl = file.find_last_of('/');
    const std::string dir = sl == std::string::npos ? "" : file.substr(0, sl + 1);
    struct spec {std::string type, file; std::vector<double> par;};
    std::map<int, spec> shapes;
    std::map<int, int> shape_of, mat_of;
    struct placed {dem_body B; int shape, mat;};
    std::vector<placed> pl;
    double spacing = 0.15, rt0 = 0.0, rdt = 0.0;
    int res = 32, rn = 1, rc = 0;
    std::mt19937 rng(12345);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::string line;
    int ln = 0;
    std::vector<std::string> t;
    auto fail = [&](const std::string &m) {throw std::runtime_error(file + ", line " + std::to_string(ln) + ": " + m);};
    auto num = [&](size_t k)
    {
        if(k >= t.size()) fail("a value is missing");
        size_t q = 0;
        double v = 0.0;
        try {v = std::stod(t[k], &q);} catch(...) {q = 0;}
        if(q != t[k].size() || !std::isfinite(v)) fail("'" + t[k] + "' is not a number");
        return v;
    };
    auto release_time = [&]() {const double x = rt0 + rdt*double(rc/std::max(rn, 1)); ++rc; return std::max(x, 0.0);};
    auto rotation = [](double a, double b, double c)
    {
        const double g = M_PI/180.0;
        return dem_quat(Eigen::AngleAxisd(c*g, dem_vec::UnitZ())*Eigen::AngleAxisd(b*g, dem_vec::UnitY())*Eigen::AngleAxisd(a*g, dem_vec::UnitX()));
    };
    auto material = [&](dem_material &m, size_t k)
    {
        m.friction = num(k);
        m.restitution = num(k+1);
        if(t.size() > k+2) m.rolling = num(k+2);
        if(t.size() > k+3) m.twisting = num(k+3);
    };
    while(std::getline(in, line))
    {
        ++ln;
        line = line.substr(0, line.find('#'));
        std::istringstream ls(line);
        t.clear();
        for(std::string w; ls >> w;) t.push_back(w);
        if(t.empty()) continue;
        const std::string &k = t[0];
        if(k=="material")
        {
            dem_material m;
            m.rho = num(2);
            material(m, 3);
            mat_of[(int)num(1)] = (int)core_.mats.size();
            core_.mats.push_back(m);
        }
        else if(k=="wall_material") material(core_.wallmat, 1);
        else if(k=="shape")
        {
            if(t.size() < 4) fail("shape <id> <type> <dimensions>");
            spec s;
            s.type = t[2];
            if(s.type=="stl")
            {
                s.file = t[3];
                s.par.push_back(t.size() > 4 ? num(4) : 1.0);
            }
            else
            {
                for(size_t q=3; q<t.size(); ++q) s.par.push_back(num(q));
                const size_t need = s.type=="sphere" ? 1 : s.type=="cylinder" ? 2 : s.type=="box" || s.type=="ellipsoid" ? 3 : 0;
                if(need==0 || s.par.size() != need) fail("shape sphere <r> | box <lx> <ly> <lz> | cylinder <r> <l> | ellipsoid <a> <b> <c> | stl <file> [<scale>]");
            }
            shapes[(int)num(1)] = s;
        }
        else if(k=="node_spacing") spacing = num(1);
        else if(k=="sdf_resolution") res = (int)num(1);
        else if(k=="quadrature" || k=="grid_walls") {}
        else if(k=="wall")
        {
            const dem_vec n(num(1), num(2), num(3)), x(num(4), num(5), num(6));
            if(!(n.norm() > 0.0)) fail("the normal of the wall is zero");
            dem_plane p;
            p.n = n.normalized();
            p.d = p.n.dot(x);
            core_.planes.push_back(p);
        }
        else if(k=="particle" || k=="fixed")
        {
            double v[14] = {0};
            for(size_t q=3; q<t.size() && q<15; ++q) v[q-1] = num(q);
            if(t.size() < 6) fail(k + " <shape> <material> <x> <y> <z> [<rx> <ry> <rz> [<u> <v> <w> [<wx> <wy> <wz>]]]");
            placed p;
            p.shape = (int)num(1);
            p.mat = (int)num(2);
            p.B.fixed = k=="fixed";
            p.B.x = dem_vec(v[2], v[3], v[4]);
            p.B.q = rotation(v[5], v[6], v[7]);
            if(!p.B.fixed)
            {
                p.B.v = dem_vec(v[8], v[9], v[10]);
                p.B.w = dem_vec(v[11], v[12], v[13]);
            }
            trel_.push_back(p.B.fixed ? 0.0 : release_time());
            pl.push_back(p);
        }
        else if(k=="release")
        {
            rt0 = t.size() > 1 ? num(1) : 0.0;
            rdt = t.size() > 2 ? num(2) : 0.0;
            rn = t.size() > 3 ? (int)num(3) : 1;
            rc = 0;
        }
        else if(k=="block")
        {
            const int nx = (int)num(3), ny = (int)num(4), nz = (int)num(5);
            const dem_vec x0(num(6), num(7), num(8)), d(num(9), num(10), num(11));
            const bool turn = t.size() > 12 && num(12) > 0.0;
            if(t.size() > 13) rng.seed((unsigned)num(13));
            for(int c=0; c<nz; ++c)
                for(int b=0; b<ny; ++b)
                    for(int a=0; a<nx; ++a)
                    {
                        placed p;
                        p.shape = (int)num(1);
                        p.mat = (int)num(2);
                        p.B.x = x0 + dem_vec(a*d(0), b*d(1), c*d(2));
                        if(turn)
                        {
                            const double u1 = uni(rng), u2 = uni(rng), u3 = uni(rng), w = 2.0*M_PI;
                            p.B.q = dem_quat(std::sqrt(u1)*std::cos(w*u3), std::sqrt(1.0-u1)*std::sin(w*u2), std::sqrt(1.0-u1)*std::cos(w*u2), std::sqrt(u1)*std::sin(w*u3));
                        }
                        trel_.push_back(release_time());
                        pl.push_back(p);
                    }
        }
        else fail("unknown keyword " + k);
    }
    if(pl.empty()) throw std::runtime_error("rocks: " + file + " has no particle");
    ln = 0;
    for(const auto &q : shapes)
    {
        dem_shape S;
        const spec &s = q.second;
        if(s.type=="sphere") S.build_sphere(s.par[0]);
        else if(s.type=="box") S.build_box(s.par[0], s.par[1], s.par[2]);
        else if(s.type=="cylinder") S.build_cylinder(s.par[0], s.par[1]);
        else if(s.type=="ellipsoid") S.build_ellipsoid(s.par[0], s.par[1], s.par[2], res);
        else if(!S.build_mesh(s.file.front()=='/' ? s.file : dir + s.file, s.par[0], res, pr_.reach))
            throw std::runtime_error("rocks: cannot read a closed surface from " + s.file);
        S.make_nodes(spacing*S.deq);
        S.make_quadrature(4);
        shape_of[q.first] = (int)core_.shapes.size();
        core_.shapes.push_back(S);
    }
    for(size_t i=0; i<pl.size(); ++i)
    {
        dem_body B = pl[i].B;
        if(!shape_of.count(pl[i].shape) || !mat_of.count(pl[i].mat))
            throw std::runtime_error("rocks: " + file + ": a particle of an unknown shape or material");
        B.shape = shape_of[pl[i].shape];
        B.mat = mat_of[pl[i].mat];
        if(core_.shapes[B.shape].type==DEM_MESH)
            B.q = dem_quat(dem_mat(B.q.toRotationMatrix()*core_.shapes[B.shape].frame));
        B.id = (int)i;
        B.active = !(trel_[i] > 0.0);
        core_.bodies.push_back(B);
    }
}

void rock_bed::release(double t)
{
    for(size_t i=0; i<trel_.size(); ++i)
        if(!core_.bodies[i].active && trel_[i] > 0.0 && trel_[i] <= t + 1.0e-9)
        {
            core_.bodies[i].active = true;
            x0_[i] = core_.bodies[i].x;
        }
}

long rock_bed::cell(double x, double y) const
{
    const int i = (int)std::floor((x - xc_)/hc_), j = (int)std::floor((y - yc_)/hc_);
    return i < 0 || j < 0 || i >= nx_ || j >= ny_ ? -1 : (long)j*nx_ + i;
}

void rock_bed::index_bodies()
{
    double x0 = 1.0e30, x1 = -1.0e30, y0 = 1.0e30, y1 = -1.0e30, rm = 0.0;
    for(const dem_body &B : core_.bodies)
    {
        if(!B.active) continue;
        const double r = core_.shapes[B.shape].rbound;
        x0 = std::min(x0, B.x(0) - r);
        x1 = std::max(x1, B.x(0) + r);
        y0 = std::min(y0, B.x(1) - r);
        y1 = std::max(y1, B.x(1) + r);
        rm = std::max(rm, r);
    }
    for(auto &c : cells_) c.clear();
    if(!(x1 > x0))
    {
        nx_ = ny_ = 0;
        return;
    }
    hc_ = std::max({rm, (x1 - x0)/1000.0, (y1 - y0)/1000.0});
    // a tube beside the outermost rocks still finds them
    xc_ = x0 - 2.0*hc_;
    yc_ = y0 - 2.0*hc_;
    nx_ = (int)((x1 - x0)/hc_) + 5;
    ny_ = (int)((y1 - y0)/hc_) + 5;
    cells_.resize(std::max(cells_.size(), (size_t)nx_*ny_));
    for(size_t i=0; i<core_.bodies.size(); ++i)
        if(core_.bodies[i].active)
            cells_[cell(core_.bodies[i].x(0), core_.bodies[i].x(1))].push_back((int)i);
}

void rock_bed::find(const Vec3 &x, double r, double margin, std::vector<obstacle_contact> &out) const
{
    if(nx_ == 0) return;
    const int m = (int)std::ceil((hc_ + r + margin)/hc_);
    const int i0 = (int)std::floor((x(0) - xc_)/hc_), j0 = (int)std::floor((x(1) - yc_)/hc_);
    for(int j=std::max(0, j0-m); j<=std::min(ny_-1, j0+m); ++j)
        for(int i=std::max(0, i0-m); i<=std::min(nx_-1, i0+m); ++i)
            for(int b : cells_[(size_t)j*nx_ + i])
            {
                const dem_body &B = core_.bodies[b];
                const dem_shape &S = core_.shapes[B.shape];
                const Vec3 d = x - B.x;
                if(d.norm() > S.rbound + r + margin) continue;
                const Vec3 y = B.R.transpose()*d;
                const double f = S.sdf(y);
                if(f - r > margin) continue;
                Vec3 n = B.R*S.sdf_grad(y);
                const double nn = n.norm();
                if(!(nn > 0.0)) continue;
                obstacle_contact c;
                c.id = b;
                c.n = n/nn;
                c.gap = f - r;
                c.xb = x - f*c.n;
                if(!pr_.frozen && !B.fixed) c.v = B.v + B.w.cross(Vec3(c.xb - B.x));
                out.push_back(c);
            }
}

double rock_bed::top(double x, double y, double r) const
{
    if(nx_ == 0) return -1.0e30;
    const int m = (int)std::ceil((hc_ + r)/hc_);
    const int i0 = (int)std::floor((x - xc_)/hc_), j0 = (int)std::floor((y - yc_)/hc_);
    std::vector<int> near;
    double z = -1.0e30, zl = 1.0e30;
    for(int j=std::max(0, j0-m); j<=std::min(ny_-1, j0+m); ++j)
        for(int i=std::max(0, i0-m); i<=std::min(nx_-1, i0+m); ++i)
            for(int b : cells_[(size_t)j*nx_ + i])
            {
                const dem_body &B = core_.bodies[b];
                const double R = core_.shapes[B.shape].rbound + r;
                if(std::hypot(B.x(0) - x, B.x(1) - y) >= R) continue;
                near.push_back(b);
                z = std::max(z, B.x(2) + R);
                zl = std::min(zl, B.x(2) - R);
            }
    // down in steps of the distance to the nearest rock
    while(z > zl)
    {
        double d = 1.0e30;
        for(int b : near)
        {
            const dem_body &B = core_.bodies[b];
            d = std::min(d, core_.shapes[B.shape].sdf(B.R.transpose()*(Vec3(x, y, z) - B.x)) - r);
        }
        if(d < 1.0e-4) return z;
        z -= d;
    }
    return -1.0e30;
}

void rock_bed::push(int id, const Vec3 &P, const Vec3 &xb, double)
{
    if(id < 0 || id >= (int)J_.size()) return;
    J_[id] += P;
    H_[id] += (xb - core_.bodies[id].x).cross(P);
}

// what the water sees of each rock: the heights of the surface on a grid of d/4 from the points of the rocks' surfaces
void rock_bed::exposure()
{
    const size_t n = core_.bodies.size();
    double dm = 0.0;
    size_t na = 0;
    double x0 = 1.0e30, x1 = -1.0e30, y0 = 1.0e30, y1 = -1.0e30;
    std::vector<char> rest(n, 0);
    for(size_t i=0; i<n; ++i)
    {
        const dem_body &B = core_.bodies[i];
        if(!B.active) continue;
        dm += core_.shapes[B.shape].deq;
        ++na;
        rest[i] = B.v.norm() < 0.3;
        if(!rest[i]) continue;
        x0 = std::min(x0, B.x(0)); x1 = std::max(x1, B.x(0));
        y0 = std::min(y0, B.x(1)); y1 = std::max(y1, B.x(1));
    }
    std::fill(e_.begin(), e_.end(), 1.0);
    std::fill(p_.begin(), p_.end(), 1.0);
    if(na == 0) return;
    dm /= double(na);
    for(size_t i=0; i<n; ++i) ztop_[i] = core_.bodies[i].x(2) + 0.5*core_.shapes[core_.bodies[i].shape].deq;
    if(!(x1 >= x0)) return;
    const double h = 0.25*dm;
    x0 -= dm; y0 -= dm;
    const int nx = (int)((x1 + dm - x0)/h) + 1, ny = (int)((y1 + dm - y0)/h) + 1;
    std::vector<double> z((size_t)nx*ny, -1.0e30);
    std::vector<int> who(z.size(), -1), mark(z.size(), -1);
    std::vector<int> cover(n, 0), seen(n, 0);
    for(int pass=0; pass<2; ++pass)
        for(size_t i=0; i<n; ++i)
        {
            if(!rest[i]) continue;
            const dem_body &B = core_.bodies[i];
            const dem_shape &S = core_.shapes[B.shape];
            const double c = S.type==DEM_SPHERE ? S.dim(0) : 0.0;
            auto point = [&](const Vec3 &q)
            {
                const int a = (int)((q(0) - x0)/h), b = (int)((q(1) - y0)/h);
                if(a < 0 || b < 0 || a >= nx || b >= ny) return;
                const size_t k = (size_t)b*nx + a;
                if(pass == 0)
                {
                    ztop_[i] = std::max(ztop_[i], q(2));
                    if(q(2) > z[k]) {z[k] = q(2); who[k] = (int)i;}
                }
                else if(mark[k] != (int)i)
                {
                    mark[k] = (int)i;
                    ++cover[i];
                    if(who[k] == (int)i) ++seen[i];
                }
            };
            if(pass == 0) ztop_[i] = B.x(2);
            if(c > 0.0)
                for(int a=0; a<6; ++a)
                    for(int b=0; b<12; ++b)
                    {
                        const double th = (a + 0.5)*M_PI/12.0, ph = b*M_PI/6.0;
                        point(B.x + c*Vec3(std::sin(th)*std::cos(ph), std::sin(th)*std::sin(ph), std::cos(th)));
                    }
            else
                for(const dem_vec &y : S.nodes)
                    point(B.x + B.R*y);
        }
    // the bed around a rock: the mean height of the surface within 1.5 d
    const int m = 6;
    for(size_t i=0; i<n; ++i)
    {
        if(!rest[i]) continue;
        const dem_body &B = core_.bodies[i];
        e_[i] = cover[i] > 0 ? double(seen[i])/cover[i] : 0.0;
        if(e_[i] <= 0.0) {p_[i] = 0.0; continue;}
        const int a = (int)((B.x(0) - x0)/h), b = (int)((B.x(1) - y0)/h);
        double s = 0.0;
        int c = 0;
        for(int q=std::max(0, b-m); q<=std::min(ny-1, b+m); ++q)
            for(int r=std::max(0, a-m); r<=std::min(nx-1, a+m); ++r)
                if(z[(size_t)q*nx + r] > -1.0e29) {s += z[(size_t)q*nx + r]; ++c;}
        const double zb = c > 0 ? s/c : ztop_[i];
        p_[i] = std::clamp((ztop_[i] - zb)/core_.shapes[B.shape].deq + 0.5, 0.0, 1.0);
    }
}

void rock_bed::water_loads(double t)
{
    if(t - te_ > 0.05 - 1.0e-9)
    {
        exposure();
        te_ = t;
    }
    for(size_t i=0; i<core_.bodies.size(); ++i)
    {
        dem_body &B = core_.bodies[i];
        if(!B.active || B.fixed) continue;
        const dem_shape &S = core_.shapes[B.shape];
        const double A = 0.25*M_PI*S.deq*S.deq;
        Vec3 u = Vec3::Zero(), du = Vec3::Zero();
        const bool in = e_[i] > 0.0;
        if(in)
        {
            const bool rest = B.v.norm() < 0.3;
            const Vec3 x(B.x(0), B.x(1), rest ? ztop_[i] : B.x(2));
            if(waves_)
            {
                double pr;
                waves_->kinematics(x, t, u, du, pr);
            }
            u += current_at(x(2));
            if(pile_) pile_->around(x, u, du);
        }
        u_[i] = u;
        du_[i] = du;
        B.F = -pr_.rho*S.volume*core_.gravity + pr_.rho*S.volume*du;
        B.T.setZero();
        B.K = 0.5*pr_.rho*pr_.Cd*A*p_[i]*e_[i]*(u - B.v).norm();
        B.Kr = 0.0;
        B.uf = u;
        B.madd = pr_.rho*S.volume*pr_.Ca;
        B.af = du;
        if(B.v.norm() < 0.3 && in)
            B.F(2) += 0.5*pr_.rho*pr_.Cl*A*e_[i]*(u(0)*u(0) + u(1)*u(1));
    }
}

void rock_bed::initialize(const model&, double t0)
{
    release(t0);
    for(dem_body &B : core_.bodies) B.R = B.q.toRotationMatrix();
    index_bodies();
    exposure();
    te_ = t0;
    if(odt_ > 0.0)
    {
        out_.open(outfile_, std::ios::binary);
        if(!out_) throw std::runtime_error("rocks: cannot write " + outfile_);
        tout_ = t0;
        write(t0);
    }
}

void rock_bed::write(double t)
{
    if(!(odt_ > 0.0) || t < tout_ - 1.0e-9) return;
    tout_ += odt_*std::max(1.0, std::floor((t - tout_)/odt_ + 1.0 + 1.0e-9));
    out_.write((const char*)&t, sizeof(double));
    std::vector<float> v;
    v.reserve(7*core_.bodies.size());
    const float nan = std::numeric_limits<float>::quiet_NaN();
    for(const dem_body &B : core_.bodies)
    {
        // the rotation of the shape as in its file
        const dem_quat q = dem_quat(dem_mat(B.q.toRotationMatrix()*core_.shapes[B.shape].frame.transpose()));
        for(int a=0; a<3; ++a) v.push_back(B.active ? float(B.x(a)) : nan);
        v.push_back(float(q.w())); v.push_back(float(q.x())); v.push_back(float(q.y())); v.push_back(float(q.z()));
    }
    out_.write((const char*)v.data(), v.size()*sizeof(float));
    out_.flush();
}

void rock_bed::commit(const model&, double t, double dt)
{
    Fline_ = 0.0;
    if(dt > 0.0)
        for(size_t i=0; i<J_.size(); ++i)
        {
            const double F = J_[i].norm()/dt;
            Fline_ = std::max(Fline_, F);
            Fl_[i] = std::max(Fl_[i], F);
        }
    if(!pr_.frozen && dt > 0.0)
    {
        release(t - dt);
        water_loads(t);
        for(size_t i=0; i<J_.size(); ++i)
            if(J_[i].squaredNorm() > 0.0)
            {
                core_.bodies[i].F += J_[i]/dt;
                core_.bodies[i].T += H_[i]/dt;
            }
        // no rock moves more than a quarter of the smallest one per step
        const double v = core_.max_velocity() + core_.gravity.norm()*dt;
        const int n = std::max({1, (int)std::ceil(dt/pr_.dt - 1.0e-9), (int)std::ceil(v*dt/(0.25*core_.min_rbound()))});
        for(int k=0; k<n; ++k)
            core_.step(dt/n, nullptr);
        for(dem_body &B : core_.bodies) B.R = B.q.toRotationMatrix();
        index_bodies();
    }
    for(size_t i=0; i<J_.size(); ++i)
    {
        J_[i].setZero();
        H_[i].setZero();
    }
    write(t);
}

void rock_bed::channel_names(std::vector<std::string> &n) const
{
    for(const char *c : {"vmax", "nmoved", "dmax", "Fline", "pen", "iter"})
        n.push_back(name_ + "_" + c);
}

void rock_bed::channel_values(const model&, double, std::vector<double> &v) const
{
    // the fastest rock, the number of rocks moved by more than half their size since the start (the release), the largest
    // displacement, the largest force of the lines on one rock (mean over the step), the largest overlap, the iterations
    double dm = 0.0;
    int n = 0;
    for(size_t i=0; i<x0_.size(); ++i)
        if(core_.bodies[i].active && !core_.bodies[i].fixed)
        {
            const double d = (core_.bodies[i].x - x0_[i]).norm();
            dm = std::max(dm, d);
            n += d > 0.5*core_.shapes[core_.bodies[i].shape].deq;
        }
    for(double x : {pr_.frozen ? 0.0 : core_.max_velocity(), double(n), dm, Fline_, core_.maxpen, double(core_.iterations)})
        v.push_back(x);
}

void rock_bed::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.list(core_.bodies, [&](const dem_body &B)
    {
        o.b(B.active); o.m(B.x); o.m(B.v); o.m(B.w);
        o.d(B.q.w()); o.d(B.q.x()); o.d(B.q.y()); o.d(B.q.z());
    });
    o.list(x0_, [&](const Vec3 &x){o.m(x);});
    o.vd(e_); o.vd(p_); o.vd(ztop_); o.vd(Fl_);
    o.d(te_); o.d(tout_); o.d(core_.cachedt);
    std::vector<double> c;
    core_.cache_state(c);
    o.vd(c);
}

bool rock_bed::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    size_t n = 0;
    in.i(n);
    if(n != core_.bodies.size()) return false;
    for(dem_body &B : core_.bodies)
    {
        double q[4] = {1, 0, 0, 0};
        in.b(B.active); in.m(B.x); in.m(B.v); in.m(B.w);
        for(double &c : q) in.d(c);
        B.q = dem_quat(q[0], q[1], q[2], q[3]);
        B.R = B.q.toRotationMatrix();
        B.vold = B.v;
        B.wold = B.w;
    }
    in.list(x0_, [&](Vec3 &x){in.m(x);});
    for(std::vector<double> *q : {&e_, &p_, &ztop_, &Fl_}) in.list(*q, [&](double &x){in.d(x);});
    in.d(te_); in.d(tout_); in.d(core_.cachedt);
    std::vector<double> c;
    in.list(c, [&](double &x){in.d(x);});
    size_t m = 0;
    if(in.ok) core_.cache_restore(c, m);
    index_bodies();
    k = in.k;
    return in.ok;
}

}
