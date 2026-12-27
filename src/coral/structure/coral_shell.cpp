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
#include"coral/structure/coral_shell.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include<algorithm>
#include<cmath>
#include<limits>
#include<set>
#include<stdexcept>

namespace coral
{

shell_section shell_section::isotropic(double E, double nu, double t, double rho)
{
    shell_section s;
    s.Cm = E*t/(1.0 - nu*nu);
    s.D = E*t*t*t/(12.0*(1.0 - nu*nu));
    s.nu = nu;
    s.t = t;
    s.m = rho*t;
    return s;
}

double shell_resultants::von_mises(double t) const
{
    if(t <= 0.0)
        return 0.0;
    double r = 0.0;
    for(int side=-1; side<=1; side+=2)
    {
        const Vec3 s = N/t + side*6.0/(t*t)*M;
        r = std::max(r, s(0)*s(0) - s(0)*s(1) + s(1)*s(1) + 3.0*s(2)*s(2));
    }
    return std::sqrt(r);
}

// ---- the flat triangle

// Felippa, A study of optimal membrane triangles with drilling freedoms, CMAME 192 (2003): the basic stiffness with
// alpha_b = 3/2 plus the higher-order stiffness with the optimal parameters
void shell::membrane_stiffness(const double x[3], const double y[3], const shell_section &s, Mat9 &K, Eigen::Matrix<double,3,9> &N)
{
    const double x12 = x[0]-x[1], x23 = x[1]-x[2], x31 = x[2]-x[0], y12 = y[0]-y[1], y23 = y[1]-y[2], y31 = y[2]-y[0];
    const double x21 = -x12, x32 = -x23, x13 = -x31, y21 = -y12, y32 = -y23, y13 = -y31;
    const double A = 0.5*(x21*y31 - x31*y21), A2 = 2.0*A;
    const double l21 = x21*x21 + y21*y21, l32 = x32*x32 + y32*y32, l13 = x13*x13 + y13*y13;
    // plane stress: E h -> Cm (1, nu, (1-nu)/2)
    Mat3 C = Mat3::Zero();
    C(0,0) = C(1,1) = s.Cm;
    C(0,1) = C(1,0) = s.Cm*s.nu;
    C(2,2) = 0.5*s.Cm*(1.0 - s.nu);
    const double ab = s.fabric ? 0.0 : 1.5;
    Eigen::Matrix<double,9,3> L;
    L << y23, 0.0, x32,
         0.0, x32, y23,
         ab/6.0*y23*(y13 - y21), ab/6.0*x32*(x31 - x12), ab/3.0*(x31*y13 - x12*y21),
         y31, 0.0, x13,
         0.0, x13, y31,
         ab/6.0*y31*(y21 - y32), ab/6.0*x13*(x12 - x23), ab/3.0*(x12*y21 - x23*y32),
         y12, 0.0, x21,
         0.0, x21, y12,
         ab/6.0*y12*(y32 - y13), ab/6.0*x21*(x23 - x31), ab/3.0*(x23*y32 - x31*y13);
    L *= 0.5;
    K = L*C*L.transpose()/A;
    N = C*L.transpose()/A;
    // higher-order part: the corner rotations against the mean rotation
    const double b0 = s.fabric ? 0.01 : std::max(0.5*(1.0 - 4.0*s.nu*s.nu), 0.01);
    const double b[10] = {0.0, 1.0, 2.0, 1.0, 0.0, 1.0, -1.0, -1.0, -1.0, -2.0};
    Eigen::Matrix<double,3,9> T;
    for(int r=0; r<3; ++r)
    {
        T.row(r) << x32, y32, 0.0, x13, y13, 0.0, x21, y21, 0.0;
        T(r, 3*r+2) = 4.0*A;
    }
    T /= 4.0*A;
    Mat3 Te;
    Te << y23*y13*l21, y31*y21*l32, y12*y32*l13,
          x23*x13*l21, x31*x21*l32, x12*x32*l13,
          (y23*x31 + x32*y13)*l21, (y31*x12 + x13*y21)*l32, (y12*x23 + x21*y32)*l13;
    Te /= 4.0*A*A;
    const Mat3 Cn = Te.transpose()*C*Te;
    Mat3 Q1, Q2, Q3;
    Q1 << b[1]/l21, b[2]/l21, b[3]/l21, b[4]/l32, b[5]/l32, b[6]/l32, b[7]/l13, b[8]/l13, b[9]/l13;
    Q2 << b[9]/l21, b[7]/l21, b[8]/l21, b[3]/l32, b[1]/l32, b[2]/l32, b[6]/l13, b[4]/l13, b[5]/l13;
    Q3 << b[5]/l21, b[6]/l21, b[4]/l21, b[8]/l32, b[9]/l32, b[7]/l32, b[2]/l13, b[3]/l13, b[1]/l13;
    const double q = A2/3.0;
    const Mat3 Q4 = 0.5*q*(Q1 + Q2), Q5 = 0.5*q*(Q2 + Q3), Q6 = 0.5*q*(Q3 + Q1);
    const Mat3 Kt = Q4.transpose()*Cn*Q4 + Q5.transpose()*Cn*Q5 + Q6.transpose()*Cn*Q6;
    K += 0.75*b0*A*T.transpose()*Kt*T;
}

// Batoz, Bathe & Ho, A study of three-node triangular plate bending elements, IJNME 15 (1980): rotations theta_x = dw/dy,
// theta_y = -dw/dx
void shell::bending_stiffness(const double x[3], const double y[3], const shell_section &s, Mat9 &K, Eigen::Matrix<double,3,9> &M)
{
    // sides 4: 2-3, 5: 3-1, 6: 1-2
    const double xs[3] = {x[1]-x[2], x[2]-x[0], x[0]-x[1]}, ys[3] = {y[1]-y[2], y[2]-y[0], y[0]-y[1]};
    double P[3], t[3], q[3], r[3];
    for(int k=0; k<3; ++k)
    {
        const double l2 = xs[k]*xs[k] + ys[k]*ys[k];
        P[k] = -6.0*xs[k]/l2;
        t[k] = -6.0*ys[k]/l2;
        q[k] = 3.0*xs[k]*ys[k]/l2;
        r[k] = 3.0*ys[k]*ys[k]/l2;
    }
    const double P4=P[0], P5=P[1], P6=P[2], t4=t[0], t5=t[1], t6=t[2], q4=q[0], q5=q[1], q6=q[2], r4=r[0], r5=r[1], r6=r[2];
    const double x31 = xs[1], x12 = xs[2], y31 = ys[1], y12 = ys[2];
    const double A2 = x31*y12 - x12*y31;       // twice the area
    Mat3 C = Mat3::Zero();
    C(0,0) = C(1,1) = s.D;
    C(0,1) = C(1,0) = s.D*s.nu;
    C(2,2) = 0.5*s.D*(1.0 - s.nu);
    auto strain = [&](double xi, double eta)
    {
        Eigen::Matrix<double,9,1> Hxx, Hyx, Hxe, Hye;
        Hxx << P6*(1-2*xi) + (P5-P6)*eta, q6*(1-2*xi) - (q5+q6)*eta, -4 + 6*(xi+eta) + r6*(1-2*xi) - eta*(r5+r6),
               -P6*(1-2*xi) + eta*(P4+P6), q6*(1-2*xi) - eta*(q6-q4), -2 + 6*xi + r6*(1-2*xi) + eta*(r4-r6),
               -eta*(P5+P4), eta*(q4-q5), -eta*(r5-r4);
        Hyx << t6*(1-2*xi) + eta*(t5-t6), 1 + r6*(1-2*xi) - eta*(r5+r6), -q6*(1-2*xi) + eta*(q5+q6),
               -t6*(1-2*xi) + eta*(t4+t6), -1 + r6*(1-2*xi) + eta*(r4-r6), -q6*(1-2*xi) - eta*(q4-q6),
               -eta*(t4+t5), eta*(r4-r5), -eta*(q4-q5);
        Hxe << -P5*(1-2*eta) - xi*(P6-P5), q5*(1-2*eta) - xi*(q5+q6), -4 + 6*(xi+eta) + r5*(1-2*eta) - xi*(r5+r6),
               xi*(P4+P6), xi*(q4-q6), -xi*(r6-r4),
               P5*(1-2*eta) - xi*(P4+P5), q5*(1-2*eta) + xi*(q4-q5), -2 + 6*eta + r5*(1-2*eta) + xi*(r4-r5);
        Hye << -t5*(1-2*eta) - xi*(t6-t5), 1 + r5*(1-2*eta) - xi*(r5+r6), -q5*(1-2*eta) + xi*(q5+q6),
               xi*(t4+t6), xi*(r4-r6), -xi*(q4-q6),
               t5*(1-2*eta) - xi*(t4+t5), -1 + r5*(1-2*eta) + xi*(r4-r5), -q5*(1-2*eta) - xi*(q4-q5);
        Eigen::Matrix<double,3,9> B;
        B.row(0) = (y31*Hxx + y12*Hxe).transpose()/A2;
        B.row(1) = (-x31*Hyx - x12*Hye).transpose()/A2;
        B.row(2) = (-x31*Hxx - x12*Hxe + y31*Hyx + y12*Hye).transpose()/A2;
        return B;
    };
    K.setZero();
    const double g[3][2] = {{0.5, 0.0}, {0.5, 0.5}, {0.0, 0.5}};
    for(const auto &p : g)
    {
        const Eigen::Matrix<double,3,9> B = strain(p[0], p[1]);
        K += A2/6.0*B.transpose()*C*B;
    }
    M = C*strain(1.0/3.0, 1.0/3.0);
}

// ---- the mesh

shell::shell(const model &m, const std::vector<shell_node> &nodes, const std::vector<std::vector<int>> &cells,
             const shell_section &s, double beta, const std::string &name)
    : name_(name), node_(nodes), cell_(cells), s_(s), beta_(beta)
{
    X_.resize(node_.size());
    for(size_t i=0; i<node_.size(); ++i)
        X_[i] = m.body(node_[i].body).point(node_[i].s);
    auto add = [&](int a, int b, int c, int cell, double w)
    {
        triangle T;
        T.n[0] = a; T.n[1] = b; T.n[2] = c;
        T.cell = cell;
        T.w = w;
        const Vec3 e = X_[b] - X_[a], n = e.cross(X_[c] - X_[a]);
        if(!(n.norm() > 1.0e-12*e.squaredNorm()))
            throw std::runtime_error("coral::shell " + name_ + ": cell " + std::to_string(cell+1) + " has no area");
        Mat3 E;
        E.col(0) = e.normalized();
        E.col(2) = n.normalized();
        E.col(1) = E.col(2).cross(E.col(0));
        const Vec3 xc = (X_[a] + X_[b] + X_[c])/3.0;
        double x[3], y[3];
        for(int k=0; k<3; ++k)
        {
            const Vec3 l = E.transpose()*(X_[T.n[k]] - xc);
            T.X[k][0] = x[k] = l(0);
            T.X[k][1] = y[k] = l(1);
            T.Q[k] = m.body(node_[T.n[k]].body).R.transpose()*E;
        }
        membrane_stiffness(x, y, s_, T.Km, T.Nm);
        bending_stiffness(x, y, s_, T.Kb, T.Mb);
        T.Km *= w;
        T.Kb *= w;
        tri_.push_back(T);
    };
    for(size_t c=0; c<cell_.size(); ++c)
    {
        const std::vector<int> &v = cell_[c];
        for(int i : v)
            if(i < 0 || i >= (int)node_.size())
                throw std::runtime_error("coral::shell " + name_ + ": cell " + std::to_string(c+1) + " has a node that does not exist");
        if(v.size()==3)
            add(v[0], v[1], v[2], (int)c, 1.0);
        else if(v.size()==4)
        {
            add(v[0], v[1], v[2], (int)c, 0.5);
            add(v[0], v[2], v[3], (int)c, 0.5);
            add(v[0], v[1], v[3], (int)c, 0.5);
            add(v[1], v[2], v[3], (int)c, 0.5);
        }
        else
            throw std::runtime_error("coral::shell " + name_ + ": cells have 3 or 4 nodes");
    }
}

void shell::coupled_bodies(std::vector<int> &b) const
{
    std::set<int> s;
    for(const auto &n : node_)
        s.insert(n.body);
    b.insert(b.end(), s.begin(), s.end());
}

Vec3 shell::position(const model &m, int i) const
{
    return m.body(node_[i].body).point(node_[i].s);
}

Vec3 shell::velocity(const model &m, int i) const
{
    const rigid_body &b = m.body(node_[i].body);
    return b.v + b.R*b.w.cross(node_[i].s);
}

void shell::get_pose(const model &m, const triangle &T, pose &p) const
{
    for(int k=0; k<3; ++k)
    {
        const rigid_body &b = m.body(node_[T.n[k]].body);
        p.R[k] = b.R;
        p.x[k] = b.point(node_[T.n[k]].s);
    }
}

namespace
{
    // inverse of the left Jacobian of SO(3) (as in coral_beam)
    Mat3 jl_inv(const Vec3 &psi)
    {
        const double th2 = psi.squaredNorm();
        const Mat3 S = skew(psi);
        double c;
        if(th2 < 1.0e-8)
            c = 1.0/12.0 + th2/720.0;
        else
        {
            const double th = std::sqrt(th2);
            c = 1.0/th2 - (1.0 + std::cos(th))/(2.0*th*std::sin(th));
        }
        return Mat3::Identity() - 0.5*S + c*S*S;
    }

    // logarithm of a rotation near the identity from its antisymmetric part (accurate for the small rotations of the
    // elements), the general one beyond
    Vec3 log_small(const Mat3 &R)
    {
        const Vec3 a(0.5*(R(2,1) - R(1,2)), 0.5*(R(0,2) - R(2,0)), 0.5*(R(1,0) - R(0,1)));
        const double s2 = a.squaredNorm();
        if(s2 > 0.25 || R.trace() < 1.0)
            return log_so3(R);
        if(s2 < 1.0e-8)
            return (1.0 + s2/6.0)*a;
        const double s = std::sqrt(s2);
        return std::asin(s)/s*a;
    }
}

void shell::kinematics(const triangle &T, const pose &p, kin &k) const
{
    const Vec3 xc = (p.x[0] + p.x[1] + p.x[2])/3.0;
    const Vec3 e = p.x[1] - p.x[0], n = e.cross(p.x[2] - p.x[0]);
    Mat3 E;
    E.col(0) = e.normalized();
    E.col(2) = n.normalized();
    E.col(1) = E.col(2).cross(E.col(0));
    // in-plane rotation that fits the reference corners best: sum X x x' = 0 in the turned frame
    double c = 0.0, s = 0.0, x[3][2];
    for(int a=0; a<3; ++a)
    {
        const Vec3 d = p.x[a] - xc;
        x[a][0] = E.col(0).dot(d);
        x[a][1] = E.col(1).dot(d);
        c += T.X[a][0]*x[a][0] + T.X[a][1]*x[a][1];
        s += T.X[a][0]*x[a][1] - T.X[a][1]*x[a][0];
    }
    const double r = std::sqrt(c*c + s*s);
    c /= r;
    s /= r;
    k.sxx = r;
    k.E.col(0) = c*E.col(0) + s*E.col(1);
    k.E.col(1) = -s*E.col(0) + c*E.col(1);
    k.E.col(2) = E.col(2);
    for(int a=0; a<3; ++a)
    {
        k.x[a][0] = c*x[a][0] + s*x[a][1];
        k.x[a][1] = -s*x[a][0] + c*x[a][1];
    }
    // the initial strain of the pretension, as displacements of the corners from the unstressed triangle
    const double e0 = s_.T0/(s_.Cm*(1.0 + s_.nu));
    const double A2 = (k.x[1][0]-k.x[0][0])*(k.x[2][1]-k.x[0][1]) - (k.x[2][0]-k.x[0][0])*(k.x[1][1]-k.x[0][1]);
    for(int a=0; a<3; ++a)
    {
        const int b = (a+1)%3, g = (a+2)%3;
        k.dN[a][0] = (k.x[b][1] - k.x[g][1])/A2;
        k.dN[a][1] = (k.x[g][0] - k.x[b][0])/A2;
        k.th[a] = log_small(k.E.transpose()*p.R[a]*T.Q[a]);
        k.d.segment<3>(6*a) = Vec3(k.x[a][0] - T.X[a][0] + e0*T.X[a][0], k.x[a][1] - T.X[a][1] + e0*T.X[a][1], 0.0);
        k.d.segment<3>(6*a+3) = k.th[a];
    }
}

// the spin of the element frame (in the frame): the tilt of its plane, w = (dw/dy, -dw/dx), and the in-plane fit
void shell::rates(const triangle &T, const kin &k, const Vec3 v[3], const Vec3 om[3], Vec18 &dd) const
{
    Vec3 u[3], w = Vec3::Zero(), uc = Vec3::Zero();
    for(int a=0; a<3; ++a)
    {
        u[a] = k.E.transpose()*v[a];
        uc += u[a]/3.0;
    }
    for(int a=0; a<3; ++a)
    {
        u[a] -= uc;
        w(0) += k.dN[a][1]*u[a](2);
        w(1) -= k.dN[a][0]*u[a](2);
        w(2) += (T.X[a][0]*u[a](1) - T.X[a][1]*u[a](0))/k.sxx;
    }
    for(int a=0; a<3; ++a)
    {
        dd.segment<3>(6*a) = Vec3(u[a](0) + w(2)*k.x[a][1], u[a](1) - w(2)*k.x[a][0], 0.0);
        dd.segment<3>(6*a+3) = jl_inv(k.th[a])*(k.E.transpose()*om[a] - w);
    }
}

void shell::local_force(const triangle &T, const Vec18 &d, Vec18 &f)
{
    Eigen::Matrix<double,9,1> dm, db;
    for(int a=0; a<3; ++a)
    {
        dm(3*a) = d(6*a);     dm(3*a+1) = d(6*a+1); dm(3*a+2) = d(6*a+5);
        db(3*a) = d(6*a+2);   db(3*a+1) = d(6*a+3); db(3*a+2) = d(6*a+4);
    }
    const Eigen::Matrix<double,9,1> fm = T.Km*dm, fb = T.Kb*db;
    for(int a=0; a<3; ++a)
    {
        f(6*a) = fm(3*a);     f(6*a+1) = fm(3*a+1); f(6*a+5) = fm(3*a+2);
        f(6*a+2) = fb(3*a);   f(6*a+3) = fb(3*a+1); f(6*a+4) = fb(3*a+2);
    }
}

// the transpose of rates(): f.dd = sum F.v + M.om for all v, om
void shell::transpose(const triangle &T, const kin &k, const Vec18 &f, Vec3 F[3], Vec3 M[3]) const
{
    Vec3 mw = Vec3::Zero(), l[3], lc = Vec3::Zero();      // mw: the moment on the spin of the frame
    for(int a=0; a<3; ++a)
    {
        const Vec3 mt = jl_inv(k.th[a]).transpose()*f.segment<3>(6*a+3);
        M[a] = k.E*mt;
        mw -= mt;
        l[a] = Vec3(f(6*a), f(6*a+1), 0.0);
        mw(2) += f(6*a)*k.x[a][1] - f(6*a+1)*k.x[a][0];
    }
    for(int a=0; a<3; ++a)
    {
        l[a](2) += k.dN[a][1]*mw(0) - k.dN[a][0]*mw(1);
        l[a](0) -= T.X[a][1]*mw(2)/k.sxx;
        l[a](1) += T.X[a][0]*mw(2)/k.sxx;
        lc += l[a]/3.0;
    }
    for(int a=0; a<3; ++a)
        F[a] = k.E*(l[a] - lc);
}

void shell::eval(const model &m, double, VecX &f) const
{
    pose p;
    kin k;
    Vec18 g, dd, gd;
    Vec3 F[3], M[3], v[3], om[3];
    for(const triangle &T : tri_)
    {
        get_pose(m, T, p);
        kinematics(T, p, k);
        local_force(T, k.d, g);
        if(beta_ > 0.0)
        {
            for(int a=0; a<3; ++a)
            {
                v[a] = velocity(m, T.n[a]);
                const rigid_body &b = m.body(node_[T.n[a]].body);
                om[a] = b.R*b.w;
            }
            rates(T, k, v, om, dd);
            local_force(T, dd, gd);
            g += beta_*gd;
        }
        transpose(T, k, g, F, M);
        for(int a=0; a<3; ++a)
        {
            const shell_node &n = node_[T.n[a]];
            if(n.body < 0)
                continue;
            f.segment<3>(6*n.body) -= F[a];
            f.segment<3>(6*n.body+3) -= p.R[a].transpose()*M[a] + n.s.cross(p.R[a].transpose()*F[a]);
        }
    }
}

double shell::potential(const model &m) const
{
    pose p;
    kin k;
    Vec18 g;
    double e = 0.0;
    for(const triangle &T : tri_)
    {
        get_pose(m, T, p);
        kinematics(T, p, k);
        local_force(T, k.d, g);
        e += 0.5*k.d.dot(g);
    }
    return e;
}

void shell::tangent(const model &m, double, double cK, double cC, double, std::vector<triplet> &out) const
{
    const bool damp = beta_ > 0.0;
    pose p0, p;
    kin k;
    Vec18 g, dd, gd;
    Vec3 F[3], M[3], v0[3], om0[3], v[3], om[3];
    Mat18 K;
    // the forces on the 18 coordinates (dx global, dtheta body frame of the corner bodies)
    auto force = [&](const triangle &T, const pose &q, const Vec3 sg[3], Vec18 &r)
    {
        kinematics(T, q, k);
        local_force(T, k.d, g);
        if(damp)
        {
            rates(T, k, v, om, dd);
            local_force(T, dd, gd);
            g += beta_*gd;
        }
        transpose(T, k, g, F, M);
        for(int a=0; a<3; ++a)
        {
            r.segment<3>(6*a) = -F[a];
            r.segment<3>(6*a+3) = -(q.R[a].transpose()*M[a] + sg[a].cross(q.R[a].transpose()*F[a]));
        }
    };
    std::vector<iterate> iter;
    for(const triangle &T : tri_)
    {
        Vec3 s[3];
        int b[3];
        get_pose(m, T, p0);
        for(int a=0; a<3; ++a)
        {
            const shell_node &n = node_[T.n[a]];
            b[a] = n.body;
            s[a] = n.s;
            v0[a] = velocity(m, T.n[a]);
            om0[a] = p0.R[a]*m.body(n.body).w;
        }
        K.setZero();
        const double L = std::sqrt(std::fabs(T.X[1][0]*T.X[2][1] - T.X[2][0]*T.X[1][1])), ex = 1.0e-5*L, er = 1.0e-5;
        // the pose with coordinate c moved by e (in units of ex, er)
        auto moved = [&](int c, double e)
        {
            const int a = c/6, j = c%6;
            p = p0;
            for(int q=0; q<3; ++q) {v[q] = v0[q]; om[q] = om0[q];}
            if(j < 3)
                p.x[a](j) += e*ex;
            else
            {
                const Vec3 xb = p0.x[a] - p0.R[a]*s[a];
                p.R[a] = p0.R[a]*exp_so3(e*er*Vec3::Unit(j-3));
                p.x[a] = xb + p.R[a]*s[a];
                if(damp)
                {
                    const rigid_body &bd = m.body(b[a]);
                    om[a] = p.R[a]*bd.w;
                    v[a] = bd.v + p.R[a]*bd.w.cross(s[a]);
                }
            }
        };
        // unit rate of coordinate c
        auto unit = [&](int c)
        {
            const int a = c/6, j = c%6;
            for(int q=0; q<3; ++q) {v[q].setZero(); om[q].setZero();}
            if(j < 3)
                v[a](j) = 1.0;
            else
            {
                om[a] = p0.R[a].col(j-3);
                v[a] = p0.R[a]*Vec3::Unit(j-3).cross(s[a]);
            }
        };
        if(cK != 0.0 && !newton_)
            for(int c=0; c<18; ++c)
            {
                if(b[c/6] < 0)
                    continue;
                Vec18 r[2];
                for(int sgn=0; sgn<2; ++sgn)
                {
                    moved(c, sgn ? 1.0 : -1.0);
                    force(T, p, s, r[sgn]);
                }
                K.col(c) = cK*(r[1] - r[0])/(2.0*(c%6 < 3 ? ex : er));
            }
        else if(cK != 0.0)
        {
            kinematics(T, p0, k);
            iterate now;
            now.p = p0;
            for(int a=0; a<3; ++a)
                now.d.segment<3>(3*a) = Vec3(k.d(6*a), k.d(6*a+1), k.d(6*a+5));
            // material part -B^T K B
            for(int c=0; c<18; ++c)
            {
                if(b[c/6] < 0) {now.B.col(c).setZero(); continue;}
                unit(c);
                rates(T, k, v, om, dd);
                for(int a=0; a<3; ++a)
                    now.B.col(c).segment<3>(3*a) = Vec3(dd(6*a), dd(6*a+1), dd(6*a+5));
                local_force(T, dd, gd);
                transpose(T, k, gd, F, M);
                for(int q=0; q<3; ++q)
                {
                    K.block<3,1>(6*q, c) -= cK*F[q];
                    K.block<3,1>(6*q+3, c) -= cK*(p0.R[q].transpose()*M[q] + s[q].cross(p0.R[q].transpose()*F[q]));
                }
            }
            // geometric part: the change of B^T with fixed forces, the membrane's from the strains predicted from the last
            // iterate
            Vec18 ds = k.d;
            const size_t qt = &T - tri_.data();
            if(qt < last_.size())
            {
                const iterate &o = last_[qt];
                Vec18 dq;
                for(int a=0; a<3; ++a)
                {
                    dq.segment<3>(6*a+3) = log_small(o.p.R[a].transpose()*p0.R[a]);
                    dq.segment<3>(6*a) = (p0.x[a] - p0.R[a]*s[a]) - (o.p.x[a] - o.p.R[a]*s[a]);
                }
                const Eigen::Matrix<double,9,1> dm = o.d + o.B*dq;
                for(int a=0; a<3; ++a) {ds(6*a) = dm(3*a); ds(6*a+1) = dm(3*a+1); ds(6*a+5) = dm(3*a+2);}
            }
            Vec18 gs;
            local_force(T, ds, gs);
            if(damp)
            {
                rates(T, k, v0, om0, dd);
                local_force(T, dd, gd);
                gs += beta_*gd;
            }
            for(int c=0; c<18; ++c)
            {
                if(b[c/6] < 0)
                    continue;
                Vec18 r[2];
                for(int sgn=0; sgn<2; ++sgn)
                {
                    moved(c, sgn ? 1.0 : -1.0);
                    kinematics(T, p, k);
                    transpose(T, k, gs, F, M);
                    for(int a=0; a<3; ++a)
                    {
                        r[sgn].segment<3>(6*a) = -F[a];
                        r[sgn].segment<3>(6*a+3) = -(p.R[a].transpose()*M[a] + s[a].cross(p.R[a].transpose()*F[a]));
                    }
                }
                K.col(c) += cK*(r[1] - r[0])/(2.0*(c%6 < 3 ? ex : er));
            }
            iter.push_back(now);
        }
        if(cC != 0.0 && damp)
        {
            kinematics(T, p0, k);
            for(int c=0; c<18; ++c)
            {
                if(b[c/6] < 0)
                    continue;
                unit(c);
                rates(T, k, v, om, dd);
                local_force(T, dd, gd);
                transpose(T, k, gd, F, M);
                for(int q=0; q<3; ++q)
                {
                    K.block<3,1>(6*q, c) -= cC*beta_*F[q];
                    K.block<3,1>(6*q+3, c) -= cC*beta_*(p0.R[q].transpose()*M[q] + s[q].cross(p0.R[q].transpose()*F[q]));
                }
            }
        }
        for(int c=0; c<18; ++c)
        {
            if(b[c/6] < 0) continue;
            for(int r=0; r<18; ++r)
                if(b[r/6] >= 0)
                    out.emplace_back(6*b[r/6] + r%6, 6*b[c/6] + c%6, K(r, c));
        }
    }
    if(cK != 0.0 && newton_)
        last_.swap(iter);
}

// ---- results

std::vector<Vec3> shell::normals(const model &m) const
{
    std::vector<Vec3> x(node_.size()), n(node_.size(), Vec3::Zero());
    for(int i=0; i<nnode(); ++i)
        x[i] = position(m, i);
    for(const triangle &T : tri_)
    {
        const Vec3 a = 0.5*T.w*(x[T.n[1]] - x[T.n[0]]).cross(x[T.n[2]] - x[T.n[0]]);
        for(int k=0; k<3; ++k)
            n[T.n[k]] += a;
    }
    for(Vec3 &a : n)
        if(a.norm() > 0.0)
            a.normalize();
    return n;
}

std::vector<shell_resultants> shell::resultants(const model &m) const
{
    std::vector<shell_resultants> out(cell_.size());
    std::vector<double> ws(cell_.size(), 0.0);
    pose p;
    kin k;
    auto turn = [](const Vec3 &t, double c, double s)       // tensor (xx, yy, xy) in the axes turned by the angle (c, s)
    {
        return Vec3(c*c*t(0) + s*s*t(1) + 2.0*c*s*t(2), s*s*t(0) + c*c*t(1) - 2.0*c*s*t(2), c*s*(t(1) - t(0)) + (c*c - s*s)*t(2));
    };
    for(const triangle &T : tri_)
    {
        get_pose(m, T, p);
        kinematics(T, p, k);
        Eigen::Matrix<double,9,1> dm, db;
        for(int a=0; a<3; ++a)
        {
            dm(3*a) = k.d(6*a);     dm(3*a+1) = k.d(6*a+1); dm(3*a+2) = k.d(6*a+5);
            db(3*a) = k.d(6*a+2);   db(3*a+1) = k.d(6*a+3); db(3*a+2) = k.d(6*a+4);
        }
        // the angle from the element's x axis to the projection of global x (global y for a shell normal to x)
        Vec3 g = k.E.transpose()*Vec3::UnitX();
        if(std::hypot(g(0), g(1)) < 0.1)
            g = k.E.transpose()*Vec3::UnitY();
        const double r = std::hypot(g(0), g(1)), c = g(0)/r, s = g(1)/r;
        const double A = 0.5*((k.x[1][0]-k.x[0][0])*(k.x[2][1]-k.x[0][1]) - (k.x[2][0]-k.x[0][0])*(k.x[1][1]-k.x[0][1]));
        out[T.cell].N += T.w*A*turn(T.Nm*dm, c, s);
        out[T.cell].M += T.w*A*turn(T.Mb*db, c, s);
        ws[T.cell] += T.w*A;
    }
    for(size_t i=0; i<out.size(); ++i)
    {
        out[i].N /= ws[i];
        out[i].M /= ws[i];
    }
    return out;
}

void shell::sensor(const std::string &sensor_name, const Vec3 &P)
{
    // the nearest point of the undeformed triangles
    double best = std::numeric_limits<double>::max();
    int tb = 0;
    Vec3 wb = Vec3::Zero();
    for(size_t q=0; q<tri_.size(); ++q)
    {
        const triangle &T = tri_[q];
        const Vec3 &a = X_[T.n[0]], e1 = X_[T.n[1]] - a, e2 = X_[T.n[2]] - a, d = P - a;
        const double a11 = e1.dot(e1), a12 = e1.dot(e2), a22 = e2.dot(e2), b1 = d.dot(e1), b2 = d.dot(e2), D = a11*a22 - a12*a12;
        double r = (a22*b1 - a12*b2)/D, s = (a11*b2 - a12*b1)/D;
        if(r < 0.0 || s < 0.0 || r + s > 1.0)
        {
            // the nearest point of the three sides
            const Vec3 c[3] = {a, X_[T.n[1]], X_[T.n[2]]};
            double dm = std::numeric_limits<double>::max();
            for(int k=0; k<3; ++k)
            {
                const Vec3 e = c[(k+1)%3] - c[k];
                const double t = std::max(0.0, std::min(1.0, (P - c[k]).dot(e)/e.squaredNorm()));
                const double dk = (P - c[k] - t*e).norm();
                if(dk < dm)
                {
                    dm = dk;
                    double w[3] = {0.0, 0.0, 0.0};
                    w[k] = 1.0 - t;
                    w[(k+1)%3] = t;
                    r = w[1];
                    s = w[2];
                }
            }
        }
        const double dq = (P - (a + r*e1 + s*e2)).norm();
        if(dq < best - 1.0e-12*(1.0 + best))
        {
            best = dq;
            tb = (int)q;
            wb = Vec3(1.0 - r - s, r, s);
        }
    }
    sname_.push_back(sensor_name);
    spt_.emplace_back(tb, wb);
    Vec3 x0 = Vec3::Zero();
    for(int k=0; k<3; ++k)
        x0 += wb(k)*X_[tri_[tb].n[k]];
    sx0_.push_back(x0);
}

void shell::channel_names(std::vector<std::string> &c) const
{
    c.push_back(name_ + "_vonMises_max");
    for(const std::string &s : sname_)
        for(const char *x : {"x", "y", "z"})
            c.push_back(name_ + "_" + s + "_" + x);
}

void shell::channel_values(const model &m, double, std::vector<double> &v) const
{
    double sm = 0.0;
    for(const shell_resultants &r : resultants(m))
        sm = std::max(sm, r.von_mises(s_.t));
    v.push_back(sm);
    for(size_t q=0; q<spt_.size(); ++q)
    {
        Vec3 x = -sx0_[q];
        for(int k=0; k<3; ++k)
            x += spt_[q].second(k)*position(m, tri_[spt_[q].first].n[k]);
        for(int k=0; k<3; ++k)
            v.push_back(x(k));
    }
}

}
