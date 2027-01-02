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

#include"human_skin.h"
#include<cmath>
#include<algorithm>
#include<unordered_map>
#include<cstdint>

namespace
{
typedef human_body HB;
typedef human_skin::vec vec;
typedef human_skin::mat mat;

const double pi = 3.14159265358979323846;

double ramp(double x) {x = std::min(1.0,std::max(0.0,x)); return x*x*(3.0-2.0*x);}

// smooth union, the smooth difference is the union of the negative
double join(double a, double b, double k)
{
    if(k<=0.0) return std::min(a,b);
    const double h = std::max(k-std::fabs(a-b),0.0)/k;
    return std::min(a,b)-h*h*k*0.25;
}

mat about(const vec &axis, double a) {return Eigen::AngleAxisd(a,axis).toRotationMatrix();}
}

// -----------------------------------------------------------------------------------------------------------------
// the shapes
// -----------------------------------------------------------------------------------------------------------------
human_skin::human_skin(int type, double d) : kind(type)
{
    // the standing pose: the arms 40 degrees from the body, the elbows a little bent, the legs 7 degrees apart
    const double sho = 0.112, hip = 0.050, ua = 0.186, th = 0.245, sh = 0.246;
    const vec X = vec::UnitX();
    for(int s=0; s<HB::NSEG; ++s) {R0[s] = mat::Identity(); x0[s] = vec::Zero(); len[s] = 0.1;}
    x0[HB::PELVIS] = vec(0.0,0.0,0.530);
    x0[HB::THORAX] = vec(0.0,0.0,0.600);
    x0[HB::HEAD] = vec(0.0,0.0,0.835);
    for(int k=0; k<2; ++k)
    {
        const double s = k==0 ? -1.0 : 1.0;                       // right, left
        const int U = k==0 ? HB::UARM_R : HB::UARM_L, F = k==0 ? HB::FARM_R : HB::FARM_L;
        const int T = k==0 ? HB::THIGH_R : HB::THIGH_L, S = k==0 ? HB::SHANK_R : HB::SHANK_L, O = k==0 ? HB::FOOT_R : HB::FOOT_L;
        R0[U] = about(X,s*40.0*pi/180.0);
        R0[F] = R0[U]*about(vec::UnitY(),-20.0*pi/180.0);
        x0[U] = x0[HB::THORAX]+vec(0.0,s*sho,0.218);
        x0[F] = x0[U]+R0[U]*vec(0.0,0.0,-ua);
        R0[T] = R0[S] = R0[O] = about(X,s*7.0*pi/180.0);
        x0[T] = x0[HB::PELVIS]+vec(0.0,s*hip,0.0);
        x0[S] = x0[T]+R0[T]*vec(0.0,0.0,-th);
        x0[O] = x0[S]+R0[S]*vec(0.0,0.0,-sh);
        len[U] = ua; len[F] = 0.146; len[T] = th; len[S] = sh; len[O] = 0.152;
    }
    len[HB::PELVIS] = 0.070; len[HB::THORAX] = 0.235; len[HB::HEAD] = 0.165;

    head(type,d);
    trunk(type,d);
    legs(type,d);
    hands(type,d);
    shoes(d);
}

// from a to b in the frame of a segment, with the radii ra and rb, stretched by ex and ey across
void human_skin::cone(shape &S, int s, const vec &a, const vec &b, double ra, double rb, double ex, double ey, double k, int sign)
{
    prim P;
    vec z = b-a, x = std::fabs(z.normalized()(0))<0.9 ? vec::UnitX() : vec::UnitZ();
    if(z.norm()<1.0e-9) z = vec::UnitZ();
    const vec zn = z.normalized(), xn = (x-zn*x.dot(zn)).normalized();
    mat F; F.col(0) = xn; F.col(1) = zn.cross(xn); F.col(2) = zn;
    P.a = x0[s]+R0[s]*a; P.b = vec(0.0,0.0,z.norm()); P.ra = ra; P.rb = rb; P.F = (R0[s]*F).transpose(); P.e = vec(ex,ey,0.0); P.k = k; P.sign = sign;
    P.c = x0[s]+R0[s]*(0.5*(a+b)); P.R = 0.5*z.norm()+std::max(ra,rb)*std::max(1.0,std::max(ex,ey));
    S.p.push_back(P);
}

void human_skin::ball(shape &S, int s, const vec &c, const vec &r, double k, int sign)
{
    prim P;
    P.a = x0[s]+R0[s]*c; P.b = vec::Zero(); P.ra = P.rb = 0.0; P.F = R0[s].transpose(); P.e = r; P.k = k; P.sign = sign;
    P.c = P.a; P.R = r.maxCoeff();
    S.p.push_back(P);
}

double human_skin::one(const prim &P, const vec &x) const
{
    vec q = P.F*(x-P.a);
    if(P.ra==0.0 && P.rb==0.0)
    {
        const double k0 = q.cwiseQuotient(P.e).norm(), k1 = q.cwiseQuotient(P.e.cwiseProduct(P.e)).norm();
        return k1>1.0e-12 ? k0*(k0-1.0)/k1 : -P.e.minCoeff();
    }
    q(0) /= P.e(0); q(1) /= P.e(1);
    const double h = P.b(2), r = std::hypot(q(0),q(1)), bb = h>1.0e-9 ? (P.ra-P.rb)/h : 0.0;
    double d;
    if(h<1.0e-9 || std::fabs(bb)>=1.0) d = std::hypot(r,q(2))-std::max(P.ra,P.rb);
    else
    {
        const double a = std::sqrt(1.0-bb*bb), t = -bb*r+a*q(2);
        if(t<0.0) d = std::hypot(r,q(2))-P.ra;
        else if(t>a*h) d = std::hypot(r,q(2)-h)-P.rb;
        else d = r*a+q(2)*bb-P.ra;
    }
    return d*std::min(1.0,std::min(P.e(0),P.e(1)));
}

double human_skin::eval(const shape &S, const vec &x) const
{
    double d = 1.0;
    for(const prim &P : S.p)
    {
        if((x-P.c).norm()-P.R>std::max(d,0.0)+0.06 && P.sign>0) continue;
        const double e = one(P,x);
        if(P.sign>0) d = join(d,e,P.k);
        else d = -join(-d,e,P.k);
    }
    return d;
}

// -----------------------------------------------------------------------------------------------------------------
// the surface: one point in every cell of a grid that it crosses, moved onto it, joined over the edges that it cuts
// -----------------------------------------------------------------------------------------------------------------
void human_skin::mesh(const shape &S)
{
    vec lo(1e9,1e9,1e9), hi(-1e9,-1e9,-1e9);
    for(const prim &P : S.p)
    if(P.sign>0)
    for(int c=0; c<3; ++c) {lo(c) = std::min(lo(c),P.c(c)-P.R); hi(c) = std::max(hi(c),P.c(c)+P.R);}
    const double h = S.size;
    lo.array() -= 2.5*h; hi.array() += 2.5*h;
    // symmetric about the middle
    const double my = std::max(-lo(1),hi(1));
    if(lo(1)<0.0 && hi(1)>0.0) {const int m = int(std::ceil(my/h)); lo(1) = -(m+0.5)*h; hi(1) = (m+0.5)*h;}
    int n[3];
    for(int c=0; c<3; ++c) n[c] = int(std::ceil((hi(c)-lo(c))/h))+1;
    std::vector<float> f(size_t(n[0])*n[1]*n[2]);
    auto id = [&](int i, int j, int k) {return (size_t(k)*n[1]+j)*n[0]+i;};
    auto at = [&](int i, int j, int k) {return vec(lo(0)+i*h,lo(1)+j*h,lo(2)+k*h);};
    // blocks far from the surface need one value only
    const int B = 6;
    for(int k0=0; k0<n[2]; k0+=B) for(int j0=0; j0<n[1]; j0+=B) for(int i0=0; i0<n[0]; i0+=B)
    {
        const double far = eval(S,vec(lo(0)+(i0+0.5*B)*h,lo(1)+(j0+0.5*B)*h,lo(2)+(k0+0.5*B)*h));
        const bool skip = std::fabs(far)>2.2*B*h;
        for(int k=k0; k<std::min(n[2],k0+B); ++k) for(int j=j0; j<std::min(n[1],j0+B); ++j) for(int i=i0; i<std::min(n[0],i0+B); ++i)
        f[id(i,j,k)] = float(skip ? far : eval(S,at(i,j,k)));
    }
    std::unordered_map<size_t,int> cell;
    const size_t first = pt.size();
    for(int k=0; k+1<n[2]; ++k) for(int j=0; j+1<n[1]; ++j) for(int i=0; i+1<n[0]; ++i)
    {
        double v[8]; int in = 0;
        for(int q=0; q<8; ++q) {v[q] = f[id(i+(q&1),j+((q>>1)&1),k+(q>>2))]; in += v[q]<0.0;}
        if(in==0 || in==8) continue;
        vec x = vec::Zero(); int m = 0;
        for(int a=0; a<8; ++a) for(int c=0; c<3; ++c)
        {
            const int b = a|(1<<c);
            if(b==a || (v[a]<0.0)==(v[b]<0.0)) continue;
            const double t = v[a]/(v[a]-v[b]);
            vec p(a&1,(a>>1)&1,a>>2); p(c) += t;
            x += p; ++m;
        }
        x = lo+h*(vec(i,j,k)+x/m);
        for(int it=0; it<3; ++it)
        {
            const double e = 0.2*h, d = eval(S,x);
            vec g;
            for(int c=0; c<3; ++c) {vec p = x, q = x; p(c) += e; q(c) -= e; g(c) = (eval(S,p)-eval(S,q))/(2.0*e);}
            const double g2 = std::max(g.squaredNorm(),0.05);
            vec dx = -d*g/g2;
            if(dx.norm()>0.5*h) dx *= 0.5*h/dx.norm();
            x += dx;
        }
        point P; P.x = x; P.part = S.part; P.s = {0,0,0}; P.w = {1.0,0.0,0.0};
        cell[id(i,j,k)] = int(pt.size());
        pt.push_back(P);
    }
    for(int k=1; k+1<n[2]; ++k) for(int j=1; j+1<n[1]; ++j) for(int i=1; i+1<n[0]; ++i)
    for(int c=0; c<3; ++c)
    {
        const int d[3] = {c==0,c==1,c==2};
        const double a = f[id(i,j,k)], b = f[id(i+d[0],j+d[1],k+d[2])];
        if((a<0.0)==(b<0.0)) continue;
        const int u[3] = {c==2,c==0,c==1}, w[3] = {c==1,c==2,c==0};     // the two directions across
        const int q0 = cell[id(i,j,k)], q1 = cell[id(i-u[0],j-u[1],k-u[2])];
        const int q2 = cell[id(i-u[0]-w[0],j-u[1]-w[1],k-u[2]-w[2])], q3 = cell[id(i-w[0],j-w[1],k-w[2])];
        std::array<int,4> q = {q0,q1,q2,q3};
        if(b<0.0) std::swap(q[1],q[3]);
        // along the shorter diagonal
        if((pt[q[0]].x-pt[q[2]].x).squaredNorm()<(pt[q[1]].x-pt[q[3]].x).squaredNorm())
        {tri.push_back({q[0],q[1],q[2]}); tri.push_back({q[0],q[2],q[3]});}
        else
        {tri.push_back({q[0],q[1],q[3]}); tri.push_back({q[1],q[2],q[3]});}
    }
    bind(first,S.seg);
}

// a small closed ellipsoid
void human_skin::bead(int s, const vec &c, const vec &r, int part, int nu, int nv)
{
    const int o = int(pt.size());
    const size_t first = pt.size();
    auto add = [&](const vec &q) {point P; P.x = x0[s]+R0[s]*(c+q.cwiseProduct(r)); P.part = part; P.s = {0,0,0}; P.w = {1.0,0.0,0.0}; pt.push_back(P);};
    add(vec::UnitX());
    for(int i=1; i<nv; ++i) for(int j=0; j<nu; ++j)
    {
        const double a = pi*i/nv, b = 2.0*pi*j/nu;
        add(vec(std::cos(a),std::sin(a)*std::cos(b),std::sin(a)*std::sin(b)));
    }
    add(-vec::UnitX());
    const int e = int(pt.size())-1;
    for(int j=0; j<nu; ++j)
    {
        const int k = (j+1)%nu;
        tri.push_back({o,o+1+j,o+1+k});
        for(int i=0; i+2<nv; ++i)
        {
            const int a = o+1+i*nu;
            tri.push_back({a+j,a+nu+j,a+nu+k}); tri.push_back({a+j,a+nu+k,a+k});
        }
        tri.push_back({e,e-nu+k,e-nu+j});
    }
    bind(first,{s});
}

// to which segments a point belongs: by the distance to their axes, soft over the joints
void human_skin::bind(size_t first, const std::vector<int> &seg)
{
    auto axis = [&](int s, const vec &x)
    {
        vec a = vec::Zero(), b(0.0,0.0,-len[s]);
        double r = 0.03;
        if(s==HB::PELVIS) {a = vec(0.0,0.0,-0.02); b = vec(0.0,0.0,0.060); r = 0.085;}
        if(s==HB::THORAX) {a = vec(0.0,0.0,0.020); b = vec(0.0,0.0,0.190); r = 0.085;}
        if(s==HB::HEAD) {a = vec(0.0,0.0,0.030); b = vec(0.0,0.0,0.120); r = 0.05;}
        if(s==HB::FARM_R || s==HB::FARM_L) {b(2) = -0.254; r = 0.022;}
        if(s==HB::UARM_R || s==HB::UARM_L) {a(2) = -0.015; r = 0.030;}
        if(s==HB::THIGH_R || s==HB::THIGH_L) {a(2) = -0.030; r = 0.048;}
        if(s==HB::SHANK_R || s==HB::SHANK_L) r = 0.032;
        if(s==HB::FOOT_R || s==HB::FOOT_L) {a = vec(-0.03,0.0,-0.02); b = vec(0.10,0.0,-0.025); r = 0.02;}
        const vec q = R0[s].transpose()*(x-x0[s]);
        const double t = std::min(1.0,std::max(0.0,(q-a).dot(b-a)/(b-a).squaredNorm()));
        return (q-a-t*(b-a)).norm()/r;
    };
    for(size_t n=first; n<pt.size(); ++n)
    {
        point &P = pt[n];
        std::vector<std::pair<double,int>> d;
        for(int s : seg) d.push_back({axis(s,P.x),s});
        std::sort(d.begin(),d.end());
        double sum = 0.0;
        for(int k=0; k<3; ++k)
        {
            const bool on = k<int(d.size());
            P.s[k] = on ? d[k].second : d[0].second;
            P.w[k] = on ? std::exp(-(d[k].first*d[k].first-d[0].first*d[0].first)/0.45) : 0.0;
            if(P.w[k]<0.02) P.w[k] = 0.0;
            sum += P.w[k];
        }
        // knees and elbows: the share of the lower segment goes over a band across the joint
        for(int i=0; i<3; ++i) for(int k=0; k<3; ++k)
        {
            const int U = P.s[i], L = P.s[k];
            const bool knee = (U==HB::THIGH_R && L==HB::SHANK_R) || (U==HB::THIGH_L && L==HB::SHANK_L);
            if(i==k || !(knee || (U==HB::UARM_R && L==HB::FARM_R) || (U==HB::UARM_L && L==HB::FARM_L))) continue;
            const double z = (R0[L].transpose()*(P.x-x0[L]))(2), e = knee ? 0.042 : 0.030, w = P.w[i]+P.w[k];
            P.w[k] = w*ramp(0.5-0.5*z/e);
            P.w[i] = w-P.w[k];
        }
        for(int k=0; k<3; ++k)
        {
            P.w[k] /= sum;
            P.l[k] = R0[P.s[k]].transpose()*(P.x-x0[P.s[k]]);
        }
    }
}

// -----------------------------------------------------------------------------------------------------------------
// shirt: the trunk and the sleeves
// -----------------------------------------------------------------------------------------------------------------
void human_skin::trunk(int type, double d)
{
    shape S; S.part = SHIRT; S.size = 0.0125*d;
    S.seg = {HB::PELVIS,HB::THORAX,HB::UARM_R,HB::FARM_R,HB::UARM_L,HB::FARM_L};
    const int T = HB::THORAX, P = HB::PELVIS;
    const bool w = type==WOMAN, c = type==CHILD;
    // ribs, waist, the hem over the hips
    ball(S,T,vec(0.000,0.0,0.140),vec(0.066,w ? 0.086 : 0.096,0.100),0.0);
    ball(S,T,vec(0.004,0.0,0.030),vec(0.058,w ? 0.074 : 0.084,0.080),0.05);
    ball(S,P,vec(-0.002,0.0,0.030),vec(w ? 0.066 : 0.063,w ? 0.094 : 0.091,0.048),0.05);
    // shoulders, the slope to the neck
    for(double s : {-1.0,1.0})
    {
        cone(S,T,vec(-0.008,0.016*s,0.236),vec(-0.002,0.084*s,0.203),0.022,0.021,1.0,1.0,0.034);
        ball(S,T,vec(-0.028,0.048*s,0.150),vec(0.036,0.040,0.060),0.030);
        if(w) ball(S,T,vec(0.046,0.038*s,0.122),vec(0.034,0.033,0.034),0.022);
        else if(!c) ball(S,T,vec(0.034,0.042*s,0.150),vec(0.032,0.044,0.034),0.030);
    }
    if(!w) ball(S,T,vec(0.018,0.0,0.030),vec(0.046,0.060,0.055),0.040);
    // sleeves
    for(int k=0; k<2; ++k)
    {
        const int U = k==0 ? HB::UARM_R : HB::UARM_L, F = k==0 ? HB::FARM_R : HB::FARM_L;
        const double r = w ? 0.90 : (c ? 0.95 : 1.0);
        cone(S,U,vec(0.0,(k==0 ? 1.0 : -1.0)*0.011,-0.020),vec(0.002,(k==0 ? 1.0 : -1.0)*0.003,-0.080),0.0265*r,0.0275*r,1.0,1.0,0.034);
        cone(S,U,vec(0.002,(k==0 ? 1.0 : -1.0)*0.003,-0.080),vec(0.0,0.0,-0.186),0.0275*r,0.0235*r,1.0,1.0,0.020);
        cone(S,F,vec(0.0,0.0,0.0),vec(0.0,0.0,-0.050),0.0245*r,0.0245*r,1.0,1.0,0.012);
        cone(S,F,vec(0.0,0.0,-0.050),vec(0.0,0.0,-0.136),0.0245*r,0.0180*r,1.0,0.95,0.012);
    }
    // the neck of the shirt
    cone(S,T,vec(0.004,0.0,0.290),vec(0.002,0.0,0.236),0.040,0.030,1.0,1.0,0.010,-1);
    mesh(S);
}

// -----------------------------------------------------------------------------------------------------------------
// trousers
// -----------------------------------------------------------------------------------------------------------------
void human_skin::legs(int type, double d)
{
    shape S; S.part = TROUSERS; S.size = 0.0130*d;
    S.seg = {HB::PELVIS,HB::THIGH_R,HB::SHANK_R,HB::THIGH_L,HB::SHANK_L};
    const int P = HB::PELVIS;
    const bool w = type==WOMAN;
    ball(S,P,vec(-0.002,0.0,0.004),vec(0.060,w ? 0.095 : 0.088,0.052),0.0);
    for(double s : {-1.0,1.0}) ball(S,P,vec(-0.030,0.040*s,-0.018),vec(0.042,0.043,0.046),0.030);
    for(int k=0; k<2; ++k)
    {
        const int T = k==0 ? HB::THIGH_R : HB::THIGH_L, N = k==0 ? HB::SHANK_R : HB::SHANK_L;
        const double r = w ? 0.98 : 1.0;
        cone(S,T,vec(0.0,0.0,-0.020),vec(0.004,0.0,-0.120),0.053*r,0.046*r,1.0,0.94,k==0 ? 0.030 : 0.012);
        cone(S,T,vec(0.004,0.0,-0.120),vec(0.002,0.0,-0.245),0.046*r,0.0350*r,1.0,0.95,0.020);
        cone(S,N,vec(0.002,0.0,0.0),vec(-0.004,0.0,-0.085),0.0345*r,0.0345*r,1.0,0.95,0.015);
        cone(S,N,vec(-0.004,0.0,-0.085),vec(-0.001,0.0,-0.215),0.0345*r,0.0275*r,1.0,0.95,0.015);
        cone(S,N,vec(-0.001,0.0,-0.215),vec(0.002,0.0,-0.236),0.0275*r,0.0285*r,1.05,0.95,0.010);
    }
    mesh(S);
}

// -----------------------------------------------------------------------------------------------------------------
// shoes: the sole flat on the ground
// -----------------------------------------------------------------------------------------------------------------
void human_skin::shoes(double d)
{
    for(int O : {HB::FOOT_R,HB::FOOT_L})
    {
        shape S; S.part = SHOES; S.size = 0.0085*d; S.seg = {O,O==HB::FOOT_R ? HB::SHANK_R : HB::SHANK_L};
        const double s = O==HB::FOOT_R ? -1.0 : 1.0;
        cone(S,O,vec(0.0,0.0,0.030),vec(-0.004,0.0,-0.008),0.021,0.024,1.0,0.9,0.0);
        ball(S,O,vec(-0.018,0.0,-0.022),vec(0.027,0.0225,0.022),0.016);
        cone(S,O,vec(0.002,0.0,-0.008),vec(0.060,0.004*s,-0.022),0.022,0.0175,1.0,1.15,0.016);
        cone(S,O,vec(0.055,0.003*s,-0.0245),vec(0.094,0.002*s,-0.0265),0.0165,0.0135,1.0,1.65,0.014);
        cone(S,O,vec(-0.020,0.0,-0.033),vec(0.090,0.003*s,-0.033),0.0065,0.0065,1.0,3.6,0.004);
        mesh(S);
    }
}

// -----------------------------------------------------------------------------------------------------------------
// hands: the palm towards the body, the thumb ahead, the fingers bent as in rest
// -----------------------------------------------------------------------------------------------------------------
void human_skin::hands(int type, double d)
{
    const double r = type==WOMAN ? 0.90 : 1.0;
    for(int F : {HB::FARM_R,HB::FARM_L})
    {
        shape S; S.part = SKIN; S.size = 0.0042*d; S.seg = {F};
        const double in = F==HB::FARM_R ? 1.0 : -1.0, z0 = -0.146;       // towards the body
        cone(S,F,vec(0.0,0.0,-0.115),vec(0.0,0.0,z0-0.008),0.0150*r,0.0145*r,1.0,0.80,0.0);
        cone(S,F,vec(0.001,0.0,z0-0.012),vec(0.003,0.001*in,z0-0.048),0.0085*r,0.0080*r,2.05,1.0,0.010);
        // the relaxed hand: every finger bent at its three joints, the little one most
        const double fx[4] = {0.0170,0.0062,-0.0046,-0.0148}, fl[4] = {0.041,0.045,0.042,0.034}, fz[4] = {-0.050,-0.053,-0.051,-0.047};
        const double fr = d>1.4 ? 1.12 : 1.0;
        for(int k=0; k<4; ++k)
        {
            const double part[3] = {0.46,0.31,0.23}, bend[3] = {0.52+0.07*k,0.70+0.07*k,0.42+0.04*k};
            vec a(fx[k]*r,0.0,z0+fz[k]);
            double q = 0.0;
            for(int m=0; m<3; ++m)
            {
                q += bend[m];
                const vec b = a+fl[k]*part[m]*vec(m==0 ? -0.04*(k-1.5) : 0.0,std::sin(q)*in,-std::cos(q));
                cone(S,F,a,b,(0.0056-0.0005*m)*r*fr,(0.0051-0.0005*m)*r*fr,1.0,1.0,m==0 ? 0.0035 : 0.0018);
                a = b;
            }
        }
        const vec t0(0.012,0.002*in,z0-0.014), t1(0.0265,0.009*in,z0-0.033), t2(0.0265,0.018*in,z0-0.053);
        cone(S,F,t0,t1,0.0085*r,0.0066*r,1.0,1.0,0.006);
        cone(S,F,t1,t2,0.0064*r,0.0050*r,1.0,1.0,0.003);
        mesh(S);
    }
}

// -----------------------------------------------------------------------------------------------------------------
// head: skull, jaw, nose, ears, neck; the hair over it
// -----------------------------------------------------------------------------------------------------------------
void human_skin::head(int type, double d)
{
    const int h = HB::HEAD;
    const bool w = type==WOMAN, c = type==CHILD;
    const double q = w ? 0.97 : 1.0;
    shape S; S.part = SKIN; S.size = 0.0055*d; S.seg = {h,HB::THORAX};
    ball(S,h,vec(0.000,0.0,0.107),vec(0.0565*q,0.0445*q,0.0510*q),0.0);
    cone(S,h,vec(0.024,0.0,0.082),vec(0.028,0.0,0.050),0.0310*q,(w ? 0.0200 : 0.0225)*q,1.0,w ? 1.02 : 1.14,0.020);                    // face, jaw
    if(!c) ball(S,h,vec(0.048,0.0,0.0385),vec(0.0085,w ? 0.0080 : 0.0115,0.0070),0.012);                    // chin
    for(double s : {-1.0,1.0})
    {
        ball(S,h,vec(0.038,0.0200*s,0.072),vec(0.0135,0.0110,0.0100),0.012);                                 // cheeks
        ball(S,h,vec(0.0585,0.0165*s,0.0915),vec(0.0085,0.0090,0.0062),0.008,-1);                            // eye sockets
        ball(S,h,vec(-0.004,0.0460*q*s,0.0840),vec(0.0095,0.0035,0.0165),0.003);                             // ears
        ball(S,h,vec(-0.001,0.0492*q*s,0.0850),vec(0.0052,0.0022,0.0100),0.002,-1);
    }
    cone(S,h,vec(0.0515,0.0,0.0930),vec(0.0640,0.0,0.0725),0.0042,0.0060,1.0,1.0,0.006);                      // nose
    for(double s : {-1.0,1.0}) ball(S,h,vec(0.0590,0.0052*s,0.0715),vec(0.0050,0.0042,0.0040),0.003);
    ball(S,h,vec(0.0510,0.0,0.0580),vec(0.0085,0.0135,0.0075),0.007);                                          // mouth
    ball(S,h,vec(0.0615,0.0,0.0572),vec(0.0040,0.0120,0.0009),0.0015,-1);
    cone(S,h,vec(-0.006,0.0,0.060),vec(-0.002,0.0,-0.010),w || c ? 0.0275 : 0.0320,w || c ? 0.0300 : 0.0345,1.0,1.0,0.012);   // neck
    ball(S,HB::THORAX,vec(0.0,0.0,0.210),vec(0.036,0.050,0.022),0.020);
    mesh(S);

    // eyes, brows, lips
    for(double s : {-1.0,1.0})
    {
        bead(h,vec(0.0466,0.0170*s,0.0910),vec(0.0066,0.0074,0.0043),EYES,10,6);
        bead(h,vec(0.0516,0.0170*s,0.0911),vec(0.0021,0.0031,0.0033),HAIR,8,4);
        for(int q=0; q<3; ++q) bead(h,vec(0.0550-0.0026*q*(0.5+0.5*q),(0.0115+0.0062*q)*s,0.1000+(q==1 ? 0.0009 : 0.0)-(q==2 ? 0.0004 : 0.0)),vec(0.0030,0.0048,w ? 0.0010 : 0.0017),HAIR,6,3);
    }
    bead(h,vec(0.0563,0.0,0.0592),vec(0.0024,0.0098,0.0017),LIPS,10,4);
    bead(h,vec(0.0556,0.0,0.0554),vec(0.0026,0.0086,0.0021),LIPS,10,4);

    // the hair
    shape Q; Q.part = HAIR; Q.size = 0.0060*d; Q.seg = {h};
    ball(Q,h,vec(-0.0045,0.0,w ? 0.1125 : 0.1145),vec((w ? 0.0575 : 0.0590)*q,(w ? 0.0485 : 0.0475)*q,(w ? 0.0535 : 0.0540)*q),0.0);
    if(!w) ball(Q,h,vec(0.030,0.010,0.1480),vec(0.0270,0.0300,0.0140),0.015);
    ball(Q,h,vec(-0.0300,0.0,0.0850),vec(0.0320*q,0.0415*q,0.0400*q),0.015);
    if(w)
    {
        // tied behind the head
        cone(Q,h,vec(-0.055,0.0,0.100),vec(-0.074,0.0,0.088),0.016,0.013,1.0,1.0,0.010);
        cone(Q,h,vec(-0.074,0.0,0.088),vec(-0.070,0.0,0.030),0.013,0.0065,1.0,1.0,0.008);
    }
    // the face and the ears are free
    ball(Q,h,vec(0.070,0.0,0.0700),vec(0.0560,0.0600,0.0560),0.008,-1);
    for(double s : {-1.0,1.0}) ball(Q,h,vec(0.004,0.054*s,0.0780),vec(0.0220,0.0150,0.0200),0.006,-1);
    mesh(Q);
}

// -----------------------------------------------------------------------------------------------------------------
// the present state
// -----------------------------------------------------------------------------------------------------------------
void human_skin::pose(const human_body &b, float *x, float *u) const
{
    // width by the mass
    const double H = b.H, w = std::min(1.35,std::max(0.80,std::sqrt(b.M/(24.0*H*H))));
    for(size_t n=0; n<pt.size(); ++n)
    {
        const point &P = pt[n];
        vec q = vec::Zero(), v = vec::Zero();
        for(int k=0; k<3; ++k)
        if(P.w[k]>0.0)
        {
            const int s = P.s[k];
            vec l = P.l[k];
            if(s==HB::HEAD)
            {
                if(kind==CHILD) {const double e = 1.0+0.20*ramp((l(2)-0.005)/0.04); l(0) *= e; l(1) *= e; l(2) = 0.02+(l(2)-0.02)*(l(2)>0.02 ? 1.16 : 1.0);}
            }
            else if(P.part==SHIRT || P.part==TROUSERS)
            {
                const double f = s==HB::THORAX ? 1.0+(w-1.0)*(1.0-0.75*ramp((l(2)-0.08)/0.10)) : w;
                l(0) *= f; l(1) *= f;
            }
            vec p = b.seg[s].x+b.seg[s].R*(H*l);
            // (the links of the arms turn a little outside of the joints of the shoulders: the picture shows them where people have them)
            if(s>=HB::UARM_R && s<=HB::FARM_L) p += b.seg[HB::THORAX].R.col(1)*(s<=HB::FARM_R ? 1.0 : -1.0)*(kind==WOMAN ? 0.016 : 0.012)*H;
            q += P.w[k]*p;
            v += P.w[k]*b.point_vel(s,p);
        }
        for(int c=0; c<3; ++c) {x[3*n+c] = float(q(c)); u[3*n+c] = float(v(c));}
    }
}
