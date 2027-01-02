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

#include"human_body.h"
#include<cmath>
#include<algorithm>

namespace
{
    typedef human_body::vec vec;
    typedef human_body::mat mat;

    const double pi = 3.14159265358979323846;
    const double deg = pi/180.0;

    inline mat cross(const vec &r)
    {
        mat X;
        X <<    0.0, -r(2),  r(1),
              r(2),    0.0, -r(0),
             -r(1),   r(0),   0.0;
        return X;
    }

    inline vec unit(int ax) {return ax==0 ? vec::UnitX() : (ax==1 ? vec::UnitY() : vec::UnitZ());}

    // the 6 x 6 matrix (at the point O) of a 3 x 3 matrix C at the point r from O: J^T C J, J = [1, -[r]]
    inline void add6(human_body::mat6 &A, const mat &C, const vec &r)
    {
        const mat X = cross(r);
        const mat CX = C*X;
        A.topLeftCorner<3,3>() += C;
        A.topRightCorner<3,3>() -= CX;
        A.bottomLeftCorner<3,3>() += X*C;
        A.bottomRightCorner<3,3>() -= X*CX;
    }

    inline void add6v(human_body::vec6 &F, const vec &f, const vec &r)
    {
        F.head<3>() += f;
        F.tail<3>() += r.cross(f);
    }
}

void human_body::add_elements(int s, const vec &x0, const vec &x1, double a0, double b0, double a1, double b1, const vec &ea, int n,
                              double V, double cap0, double cap1, double ccd)
{
    const vec e = (x1-x0).normalized();
    const double L = (x1-x0).norm();
    double sum = 0.0;
    const size_t first = elem.size();

    for(int i=0; i<n; ++i)
    {
        const double t = (i+0.5)/n;
        element E;
        E.seg = s;
        E.x = x0 + t*(x1-x0);
        E.e = e;
        E.ea = ea;
        E.eb = e.cross(ea);
        E.a = a0 + t*(a1-a0);
        E.b = b0 + t*(b1-b0);
        E.l = L/n;
        // the drag of an elliptical section: the broad side above, the narrow side below the one of the circle
        E.ca = ccd*cd*std::pow(E.a/E.b,0.35);      // flow along eb, on the width 2a
        E.cb = ccd*cd*std::pow(E.b/E.a,0.35);
        E.ct = ct;
        E.cap = 0.0;
        if(i==0) E.cap += cap0*pi*a0*b0;
        if(i==n-1) E.cap += cap1*pi*a1*b1;
        E.V = pi*E.a*E.b*E.l;
        sum += E.V;
        elem.push_back(E);
    }

    // the section areas scaled to the volume of the segment
    const double f = std::sqrt(V/sum);
    for(size_t i=first; i<elem.size(); ++i)
    {
        elem[i].a *= f;
        elem[i].b *= f;
        elem[i].V *= f*f;
        elem[i].cap *= f*f;
    }
}

void human_body::setup(double height, double mass, bool female, double density_ratio, double rho_, double grav_, double cd_, double ct_)
{
    H = height; M = mass; rho = rho_; g = grav_; cd = cd_; ct = ct_;

    seg.assign(NSEG,segment());
    jnt.assign(NJ,joint());
    elem.clear();
    cp.clear();

    // masses (de Leva 1996), the middle trunk a third to the pelvis, the hands with the forearms
    const double fm[NSEG] = {0.1661,0.2685,0.0694,0.0271,0.0223,0.0271,0.0223,0.1416,0.0433,0.0137,0.1416,0.0433,0.0137};
    const double ff[NSEG] = {0.1735,0.2523,0.0668,0.0255,0.0194,0.0255,0.0194,0.1478,0.0481,0.0129,0.1478,0.0481,0.0129};
    double fs = 0.0;
    for(int s=0; s<NSEG; ++s) fs += female ? ff[s] : fm[s];
    for(int s=0; s<NSEG; ++s) seg[s].m = M*(female ? ff[s] : fm[s])/fs;

    // volumes from the densities; the thorax with the lungs closes the density of the body
    const double dens[NSEG] = {1010.0,0.0,1110.0,1070.0,1130.0,1070.0,1130.0,1050.0,1090.0,1100.0,1050.0,1090.0,1100.0};
    double V[NSEG];
    volume = M/(density_ratio*1000.0);
    V[THORAX] = volume;
    for(int s=0; s<NSEG; ++s)
    if(s!=THORAX)
    {
        V[s] = seg[s].m/dens[s];
        V[THORAX] -= V[s];
    }

    // lengths (fractions of the stature): sole 0, ankle 0.039, knee 0.285, hip 0.530, waist 0.60, shoulder 0.818, neck 0.835
    ankle_h = 0.039*H;
    shank_l = 0.246*H;
    thigh_l = 0.245*H;
    leg = ankle_h + shank_l + thigh_l;
    hip_y = 0.050*H;
    const double pel_l = 0.070*H, tho_l = 0.235*H, head_l = 0.165*H, ua_l = 0.186*H, fa_l = 0.146*H, hand_l = 0.108*H, foot_l = 0.152*H;

    auto link = [&](int s, int parent, const vec &off, double len)
    {
        seg[s].parent = parent; seg[s].off = off; seg[s].len = len;
    };

    link(PELVIS,-1,vec::Zero(),pel_l);
    link(THORAX,PELVIS,vec(0.0,0.0,pel_l),tho_l);
    link(HEAD,THORAX,vec(0.0,0.0,tho_l),head_l);
    link(UARM_R,THORAX,vec(0.0,-0.112*H,0.218*H),ua_l);
    link(FARM_R,UARM_R,vec(0.0,0.0,-ua_l),fa_l+hand_l);
    link(UARM_L,THORAX,vec(0.0, 0.112*H,0.218*H),ua_l);
    link(FARM_L,UARM_L,vec(0.0,0.0,-ua_l),fa_l+hand_l);
    link(THIGH_R,PELVIS,vec(0.0,-hip_y,0.0),thigh_l);
    link(SHANK_R,THIGH_R,vec(0.0,0.0,-thigh_l),shank_l);
    link(FOOT_R,SHANK_R,vec(0.0,0.0,-shank_l),foot_l);
    link(THIGH_L,PELVIS,vec(0.0, hip_y,0.0),thigh_l);
    link(SHANK_L,THIGH_L,vec(0.0,0.0,-thigh_l),shank_l);
    link(FOOT_L,SHANK_L,vec(0.0,0.0,-shank_l),foot_l);

    // centres of mass
    seg[PELVIS].c = vec(0.0,0.0,0.3*pel_l);
    seg[THORAX].c = vec(0.0,0.0,0.52*tho_l);
    seg[HEAD].c = vec(0.01*H,0.0,0.52*head_l);
    for(int s : {UARM_R,UARM_L}) seg[s].c = vec(0.0,0.0,-0.577*ua_l);
    for(int s : {FARM_R,FARM_L}) seg[s].c = vec(0.0,0.0,-0.682*fa_l);
    for(int s : {THIGH_R,THIGH_L}) seg[s].c = vec(0.0,0.0,-0.41*thigh_l);
    for(int s : {SHANK_R,SHANK_L}) seg[s].c = vec(0.0,0.0,-0.446*shank_l);
    for(int s : {FOOT_R,FOOT_L}) seg[s].c = vec(0.19*foot_l,0.0,-0.55*ankle_h);

    // elements
    const vec Y = vec::UnitY(), Z = vec::UnitZ();
    const double w = 0.105*H;
    add_elements(PELVIS,vec(0.0,0.0,-0.035*H),vec(0.0,0.0,pel_l),w,w/1.4,0.92*w,w/1.55,Y,3,V[PELVIS],0.3,0.0,1.0);
    add_elements(THORAX,vec(0.0,0.0,0.0),vec(0.0,0.0,tho_l),0.92*w,w/1.55,1.08*w,w/1.45,Y,5,V[THORAX],0.0,0.45,1.0);
    add_elements(HEAD,vec(0.01*H,0.0,0.0),vec(0.01*H,0.0,head_l),0.036*H,0.040*H,0.044*H,0.055*H,Y,3,V[HEAD],0.0,0.35,0.6);
    for(int s : {UARM_R,UARM_L})
    add_elements(s,vec::Zero(),vec(0.0,0.0,-ua_l),0.028*H,0.028*H,0.023*H,0.023*H,Y,4,V[s],0.0,0.0,1.0);
    for(int s : {FARM_R,FARM_L})
    {
        const double fh = 0.0061/0.0223;
        add_elements(s,vec::Zero(),vec(0.0,0.0,-fa_l),0.025*H,0.025*H,0.017*H,0.017*H,Y,3,(1.0-fh)*V[s],0.0,0.0,1.0);
        // the hand: a flat paddle, its palm towards the body
        add_elements(s,vec(0.0,0.0,-fa_l),vec(0.0,0.0,-fa_l-hand_l),0.026*H,0.0075*H,0.022*H,0.006*H,vec::UnitX(),2,fh*V[s],0.0,1.0,0.75);
    }
    for(int s : {THIGH_R,THIGH_L})
    add_elements(s,vec::Zero(),vec(0.0,0.0,-thigh_l),0.056*H,0.056*H,0.036*H,0.036*H,Y,5,V[s],0.0,0.0,1.0);
    for(int s : {SHANK_R,SHANK_L})
    add_elements(s,vec::Zero(),vec(0.0,0.0,-shank_l),0.036*H,0.036*H,0.020*H,0.020*H,Y,6,V[s],0.0,0.0,1.0);
    const double heel = -0.27*foot_l, toe = 0.73*foot_l;
    for(int s : {FOOT_R,FOOT_L})
    add_elements(s,vec(heel,0.0,-0.6*ankle_h),vec(toe,0.0,-0.75*ankle_h),0.021*H,0.018*H,0.026*H,0.010*H,Y,3,V[s],0.8,0.5,0.8);

    // inertia: solid elliptical cylinders about the centre of mass
    for(int s=0; s<NSEG; ++s)
    {
        double a=0.0, b=0.0, L=0.0, VV=0.0;
        vec e = Z, ea = Y;
        for(const element &E : elem)
        if(E.seg==s)
        {
            a += E.a*E.V; b += E.b*E.V; L += E.l; VV += E.V;
            if(VV==E.V) {e = E.e; ea = E.ea;}
        }
        a /= VV; b /= VV;
        const vec eb = e.cross(ea);
        const double m = seg[s].m;
        const double Ie = 0.25*m*(a*a+b*b), Iea = m*(0.25*b*b + L*L/12.0), Ieb = m*(0.25*a*a + L*L/12.0);
        seg[s].I = Ie*e*e.transpose() + Iea*ea*ea.transpose() + Ieb*eb*eb.transpose();
    }

    // joints: axis, sign (positive: flexion, abduction, rotation to the left), range [deg], strength of a trained
    // adult man of 75 kg and 1.75 m [Nm] in the positive and the negative direction, the fastest rotation [rad/s]
    // women: 0.91 of it at hip, knee and ankle, 0.79 at shoulder and elbow, for the same mass and height (from the isometric
    // torques of 93 men and 85 women, Harbo et al. 2012); the trunk as the legs
    const double str = (M/75.0)*(H/1.75), sf[2] = {female ? 0.91 : 1.0, female ? 0.79 : 1.0};
    auto J = [&](int k, int s, int axis, double sign, double lo, double hi, double tp, double tn, double wm)
    {
        jnt[k].seg = s; jnt[k].axis = axis; jnt[k].sign = sign;
        jnt[k].lo = lo*deg; jnt[k].hi = hi*deg; jnt[k].tmax_p = tp*str*sf[k>=SHO_R_P && k<=ELB_L]; jnt[k].tmax_n = tn*str*sf[k>=SHO_R_P && k<=ELB_L]; jnt[k].wmax = wm;
        seg[s].dof.push_back(k);
    };

    J(WAIST_P,THORAX,1, 1.0,-30.0, 75.0,220.0,320.0,10.0);
    J(WAIST_R,THORAX,0,-1.0,-35.0, 35.0,200.0,200.0,10.0);
    J(WAIST_Y,THORAX,2, 1.0,-45.0, 45.0,120.0,120.0,12.0);
    J(NECK_P,HEAD,1, 1.0,-65.0, 50.0, 35.0, 50.0,15.0);
    J(NECK_R,HEAD,0,-1.0,-40.0, 40.0, 35.0, 35.0,15.0);
    J(NECK_Y,HEAD,2, 1.0,-70.0, 70.0, 20.0, 20.0,15.0);
    for(int k=0; k<2; ++k)
    {
        const int d = k==0 ? 0 : SHO_L_P-SHO_R_P, l = k==0 ? 0 : HIP_L_P-HIP_R_P;
        const int ua = k==0 ? UARM_R : UARM_L, fa = k==0 ? FARM_R : FARM_L;
        const int th = k==0 ? THIGH_R : THIGH_L, sh = k==0 ? SHANK_R : SHANK_L, fo = k==0 ? FOOT_R : FOOT_L;
        const double sg = k==0 ? 1.0 : -1.0;       // abduction, outward rotation: mirrored on the left side
        J(SHO_R_P+d,ua,1,-1.0,-55.0,180.0, 95.0,110.0,18.0);
        J(SHO_R_R+d,ua,0,-sg,-40.0,175.0, 80.0,100.0,18.0);
        J(SHO_R_Y+d,ua,2,-sg,-90.0, 90.0, 40.0, 50.0,20.0);
        J(ELB_R+d,fa,1,-1.0,  0.0,145.0, 80.0, 55.0,20.0);
        J(HIP_R_P+l,th,1,-1.0,-25.0,125.0,190.0,260.0,20.0);
        J(HIP_R_R+l,th,0,-sg,-30.0, 50.0,140.0,140.0,15.0);
        J(HIP_R_Y+l,th,2,-sg,-45.0, 45.0, 60.0, 60.0,15.0);
        J(KNEE_R+l,sh,1, 1.0,  0.0,145.0,120.0,240.0,20.0);
        J(ANK_R_P+l,fo,1,-1.0,-50.0, 40.0, 50.0,170.0,15.0);
        J(ANK_R_R+l,fo,0,-sg,-30.0, 30.0, 40.0, 40.0,15.0);
    }

    // which joints carry which segments
    for(int k=0; k<NJ; ++k)
    for(int s=0; s<NSEG; ++s)
    {
        int t = s;
        while(t>=0 && t!=jnt[k].seg) t = seg[t].parent;
        anc[k][s] = (t==jnt[k].seg);
    }

    // contact points: the soles (four corners), and the rest of the body as spheres
    auto C = [&](int s, const vec &x, double r, bool sole)
    {
        contact c; c.seg = s; c.x = x; c.r = r; c.sole = sole; cp.push_back(c);
    };

    solec = vec(0.5*(heel+toe)-0.02*foot_l,0.0,-ankle_h);
    sole_l = 0.40*foot_l; sole_w = 0.023*H;
    for(int s : {FOOT_R,FOOT_L})
    {
        for(double x : {-1.0,1.0})
        for(double y : {-1.0,1.0})
        C(s,solec + vec(x*sole_l,y*sole_w,0.0),0.0,true);
    }
    for(int s : {SHANK_R,SHANK_L}) C(s,vec(0.01*H,0.0,-0.01*H),0.033*H,false);
    for(int s : {THIGH_R,THIGH_L}) C(s,vec(0.0,0.0,-0.45*thigh_l),0.045*H,false);
    for(int s : {FARM_R,FARM_L}) {C(s,vec(0.0,0.0,0.0),0.025*H,false); C(s,vec(0.0,0.0,-fa_l-0.45*hand_l),0.012*H,false);}
    C(PELVIS,vec(-0.01*H,-0.045*H,-0.01*H),0.060*H,false);
    C(PELVIS,vec(-0.01*H, 0.045*H,-0.01*H),0.060*H,false);
    C(THORAX,vec(0.0,-0.070*H,0.19*H),0.055*H,false);
    C(THORAX,vec(0.0, 0.070*H,0.19*H),0.055*H,false);
    C(THORAX,vec(0.0,0.0,0.08*H),0.065*H,false);
    C(HEAD,vec(0.01*H,0.0,0.62*head_l),0.055*H,false);

    mouth = vec(0.06*H,0.0,0.055*H);
    lam.assign(6*cp.size(),0.0);

    qt.setZero(); qdt.setZero(); kp.setZero(); kd.setZero(); tff.setZero(); tau.setZero();
    q.setZero(); qd.setZero();
    vel.setZero(); om.setZero(); pos.setZero(); quat.setIdentity();
    Mm.setZero();
    Fw.setZero(); Mw.setZero(); Fb.setZero(); Fground.setZero(); Tcom.setZero();
    power = workpos = subm = bodyload = 0.0;
    footload[0] = footload[1] = 0.0;
}

void human_body::place(double x, double y, double zground, double heading_)
{
    q.setZero(); qd.setZero();
    for(int l : {0,HIP_L_P-HIP_R_P})
    {
        q(HIP_R_P+l) = 0.12; q(KNEE_R+l) = 0.24; q(ANK_R_P+l) = 0.12;
        q(HIP_R_R+l) = 0.05; q(ANK_R_R+l) = -0.05;
    }
    q(SHO_R_R) = q(SHO_L_R) = 0.1;
    q(ELB_R) = q(ELB_L) = 0.2;
    vel.setZero(); om.setZero();
    quat = Eigen::Quaterniond(Eigen::AngleAxisd(heading_,vec::UnitZ()));
    pos = vec(x,y,0.0);
    kinematics();
    double zmin = 1.0e20;
    for(const contact &c : cp) zmin = std::min(zmin,c.xw(2)-c.r);
    pos(2) = zground - zmin - 0.0015;
    kinematics();
    for(element &E : elem) {E.chi = 0.0; E.I.setZero();}
}

double human_body::grip(int s) const
{
    // (measured for shoes on asphalt and cement: 0.59 to 0.80; less is taken for the ground under the water, with mud and algae)
    for(const element &E : elem)
    if(E.seg==s && E.w.wet && E.w.zs-E.w.zb>0.01) return mu;
    return mudry;
}

double human_body::heading() const
{
    // the pelvis; lying down: the direction of its long axis (the head ahead)
    const mat R = quat.toRotationMatrix();
    const vec f = R.col(0), u = R.col(2);
    if(std::fabs(u(2))>0.5)
    return std::atan2(f(1),f(0));
    return std::atan2(u(1),u(0));
}

void human_body::kinematics()
{
    for(int s=0; s<NSEG; ++s)
    {
        segment &S = seg[s];
        if(S.parent<0)
        {
            S.R = quat.toRotationMatrix();
            S.x = pos; S.v = vel; S.w = om;
        }
        else
        {
            const segment &P = seg[S.parent];
            S.x = P.x + P.R*S.off;
            S.v = P.v + P.w.cross(S.x-P.x);
            S.w = P.w;
            mat R = P.R;
            for(int k : S.dof)
            {
                const joint &j = jnt[k];
                jnt[k].aw = j.sign*R.col(j.axis);
                S.w += jnt[k].aw*qd(k);
                R = R*Eigen::AngleAxisd(j.sign*q(k),unit(j.axis)).toRotationMatrix();
            }
            S.R = R;
        }
        S.xc = S.x + S.R*S.c;
        S.vc = S.v + S.w.cross(S.xc-S.x);
    }

    com.setZero(); vcom.setZero();
    for(const segment &S : seg) {com += S.m*S.xc; vcom += S.m*S.vc;}
    com /= M; vcom /= M;
    hang.setZero();
    for(const segment &S : seg)
    hang += S.m*(S.xc-com).cross(S.vc-vcom) + S.R*(S.I*(S.R.transpose()*S.w));

    for(element &E : elem)
    {
        E.xw = point(E.seg,E.x);
        E.vw = point_vel(E.seg,E.xw);
    }
    for(contact &c : cp)
    c.xw = point(c.seg,c.x);
}

void human_body::clear_impulse()
{
    for(element &E : elem) E.I.setZero();
}

void human_body::step(double h)
{
    const vec O = pos;
    const vec grav(0.0,0.0,-g);

    // ----------------------------------------------------------------------------------------------------
    // the segments: inertia, forces; and the elements in the water
    // ----------------------------------------------------------------------------------------------------
    mat6 A[NSEG], Mt[NSEG];             // implicit matrix, inertia with added mass
    vec6 f[NSEG];                       // forces at the end of the step without the implicit parts
    vec wb[NSEG], ab[NSEG], alb[NSEG];  // the accelerations of the segments at zero joint acceleration

    for(int s=0; s<NSEG; ++s)
    {
        const segment &S = seg[s];
        if(S.parent<0) {wb[s] = S.w; alb[s].setZero(); ab[s].setZero();}
        else
        {
            const int P = S.parent;
            const vec r = S.x - seg[P].x;
            ab[s] = ab[P] + alb[P].cross(r) + seg[P].w.cross(seg[P].w.cross(r));
            vec w = seg[P].w, al = alb[P];
            for(int k : S.dof)
            {
                const vec dw = jnt[k].aw*qd(k);
                al += w.cross(dw);
                w += dw;
            }
            alb[s] = al; wb[s] = w;
        }

        const vec r = S.xc-S.x;
        const vec ac = ab[s] + alb[s].cross(r) + S.w.cross(S.w.cross(r));
        const mat Iw = S.R*S.I*S.R.transpose();

        Mt[s].setZero();
        add6(Mt[s],S.m*mat::Identity(),S.xc-O);
        Mt[s].bottomRightCorner<3,3>() += Iw;

        f[s].setZero();
        add6v(f[s],S.m*(grav-ac),S.xc-O);
        f[s].tail<3>() -= Iw*alb[s] + S.w.cross(Iw*S.w);
        A[s].setZero();
    }

    add6v(f[PELVIS],Fsup,seg[PELVIS].xc-O);
    f[PELVIS].tail<3>() += Tsup;
    add6v(f[THORAX],Fhand,seg[THORAX].xc-O);
    if(Fext.squaredNorm()>0.0)
    add6v(f[THORAX],Fext,point(THORAX,xext)-O);

    struct wetel {int e; mat D, Ma; vec up;};
    static thread_local std::vector<wetel> we;
    we.clear();
    Fb.setZero();
    double Vs = 0.0;
    vec Mb = vec::Zero();

    for(size_t n=0; n<elem.size(); ++n)
    {
        element &E = elem[n];
        E.F.setZero();
        double chi = 0.0;

        const mat &R = seg[E.seg].R;
        const vec e = R*E.e, ea = R*E.ea, eb = R*E.eb;

        if(E.w.wet)
        {
            const double he = 0.5*E.l*std::fabs(e(2)) + std::sqrt(E.a*E.a*ea(2)*ea(2) + E.b*E.b*eb(2)*eb(2));
            chi = std::min(1.0,std::max(0.0,(E.w.zs - E.xw(2) + he)/(2.0*he)));
        }

        const double dchi = std::max(0.0,chi-E.chi);
        E.chi = chi;

        if(chi<=0.0)
        continue;

        const double m = rho*E.V*chi;
        Vs += E.V*chi;

        // the pressure gradient: buoyancy, and the slope of the surface
        const vec dp(-g*E.w.sx,-g*E.w.sy,g);       // -grad p / rho
        const vec fb = m*dp;
        add6v(f[E.seg],fb,E.xw-O);
        Fb += fb;
        Mb += (E.xw-com).cross(fb);

        // relative velocity, drag
        const vec ur = E.w.u - E.vw;
        const double ua = ur.dot(ea), ub = ur.dot(eb), ue = ur.dot(e);
        const double un = std::sqrt(ua*ua+ub*ub);
        const double q0 = 0.5*rho*chi;
        const double Db = q0*E.ca*2.0*E.a*E.l*un;  // along eb: the wide side
        const double Da = q0*E.cb*2.0*E.b*E.l*un;
        const double De = q0*(E.ct*pi*(E.a+E.b)*E.l + E.cap)*std::fabs(ue);
        const mat Paa = ea*ea.transpose(), Pbb = eb*eb.transpose(), Pee = e*e.transpose();

        // added mass per element (strip theory: rho pi a^2 for the motion along b)
        const double ma = rho*pi*E.l*E.b*E.b, mb = rho*pi*E.l*E.a*E.a, me = 0.05*rho*E.V;
        const mat Ma1 = ma*Paa + mb*Pbb + me*Pee;

        wetel W;
        W.e = int(n);
        W.Ma = chi*Ma1;
        W.D = Da*Paa + Db*Pbb + De*Pee + (dchi/h)*Ma1;      // the impact: d(Ma)/dt
        W.up = h*vec(dp(0),dp(1),0.0);             // the acceleration of the water of the pressure gradient acts on the added mass

        const vec r = E.xw-O;
        add6(Mt[E.seg],W.Ma,r);
        add6(A[E.seg],h*W.D,r);

        const segment &S = seg[E.seg];
        const vec rs = E.xw-S.x;
        const vec ae = ab[E.seg] + alb[E.seg].cross(rs) + S.w.cross(S.w.cross(rs));
        add6v(f[E.seg],W.D*E.w.u + W.Ma*(vec(dp(0),dp(1),0.0) - ae),r);
        we.push_back(W);
    }
    subm = Vs/volume;

    // ----------------------------------------------------------------------------------------------------
    // composite bodies: the mass matrix, the generalised momentum and force
    // ----------------------------------------------------------------------------------------------------
    vec6 S6[NJ];
    for(int k=0; k<NJ; ++k)
    {
        S6[k].head<3>() = jnt[k].aw.cross(O-seg[jnt[k].seg].x);
        S6[k].tail<3>() = jnt[k].aw;
    }

    vec6 V6[NSEG], pm[NSEG];
    for(int s=0; s<NSEG; ++s)
    {
        V6[s].head<3>() = seg[s].v + seg[s].w.cross(O-seg[s].x);
        V6[s].tail<3>() = seg[s].w;
        pm[s] = Mt[s]*V6[s] + h*f[s];
        A[s] += Mt[s];
    }
    for(int s=NSEG-1; s>0; --s)
    {
        A[seg[s].parent] += A[s];
        pm[seg[s].parent] += pm[s];
    }

    Mm.setZero();
    vecN rhs = vecN::Zero();
    Mm.topLeftCorner<6,6>() = A[0];
    rhs.head<6>() = pm[0];

    for(int k=0; k<NJ; ++k)
    {
        const int s = jnt[k].seg;
        const vec6 F = A[s]*S6[k];
        rhs(6+k) = S6[k].dot(pm[s]);
        Mm.block<1,6>(6+k,0) = F.transpose();
        Mm.block<6,1>(0,6+k) = F;
        for(int j=0; j<=k; ++j)
        if(anc[j][s])
        {
            const double v = S6[j].dot(F);
            Mm(6+j,6+k) = v;
            Mm(6+k,6+j) = v;
        }
    }

    // ----------------------------------------------------------------------------------------------------
    // contacts: ground and walls
    // ----------------------------------------------------------------------------------------------------
    struct row {int c; vec n, t1, t2, x; double phi, mu; bool wall, car;};
    static thread_local std::vector<row> rows;
    rows.clear();
    for(size_t n=0; n<cp.size(); ++n)
    {
        contact &c = cp[n];
        c.F.setZero(); c.Fc.setZero(); c.on = false; c.slip = 0.0;
        const double phi = (c.xw-c.g.p).dot(c.g.n) - c.r;
        if(phi<0.004)
        {
            row w; w.c = int(n); w.mu = grip(c.seg); w.n = c.g.n; w.phi = phi; w.wall = false; w.car = c.g.car>=0 && c.g.roof; w.x = c.xw - c.r*c.g.n;
            w.t1 = w.n.cross(vec::UnitY()).normalized(); w.t2 = w.n.cross(w.t1);
            rows.push_back(w);
        }
        const double dw = c.g.dw + (c.xw-c.g.pw).dot(c.g.nw) - c.r;
        if(dw<0.004)
        {
            row w; w.c = int(n); w.mu = grip(c.seg); w.n = c.g.nw; w.phi = dw; w.wall = true; w.car = c.g.car>=0 && !c.g.roof; w.x = c.xw - c.r*c.g.nw;
            w.t1 = w.n.cross(vec::UnitZ()).normalized(); w.t2 = w.n.cross(w.t1);
            rows.push_back(w);
        }
    }

    const int nr = int(rows.size());
    typedef Eigen::Matrix<double,N,Eigen::Dynamic,Eigen::ColMajor,N,192> matNR;
    const int nc = std::min(3*nr,192);
    matNR Jt(N,nc);
    Jt.setZero();
    for(int r=0; r<nc/3; ++r)
    {
        const row &w = rows[r];
        const int s = cp[w.c].seg;
        for(int d=0; d<3; ++d)
        {
            const vec &dir = d==0 ? w.n : (d==1 ? w.t1 : w.t2);
            Jt.block<3,1>(0,3*r+d) = dir;
            Jt.block<3,1>(3,3*r+d) = (w.x-O).cross(dir);
            for(int k=0; k<NJ; ++k)
            if(anc[k][s])
            Jt(6+k,3*r+d) = jnt[k].aw.dot((w.x-seg[jnt[k].seg].x).cross(dir));
        }
    }
    // the sole and the heel pad: a stiff spring-damper; the rest of the body softer
    Eigen::VectorXd bias(nc), reg(nc), lm(nc);
    for(int r=0; r<nc/3; ++r)
    {
        const row &w = rows[r];
        const double ks = (cp[w.c].sole ? 6.0e4 : 4.0e4)*M/75.0, ds = (cp[w.c].sole ? 1.2e3 : 1.5e3)*M/75.0;
        if(w.phi>0.0) {bias(3*r) = w.phi/h; reg(3*r) = 1.0/(h*(h*ks+ds));}
        else {bias(3*r) = w.phi*ks/(h*ks+ds); reg(3*r) = 1.0/(h*(h*ks+ds));}
        bias(3*r+1) = bias(3*r+2) = 0.0;
        if(w.car)
        {
            const vec &vc = cp[w.c].g.vc;
            bias(3*r) -= vc.dot(w.n); bias(3*r+1) -= vc.dot(w.t1); bias(3*r+2) -= vc.dot(w.t2);
        }
        reg(3*r+1) = reg(3*r+2) = 1.0e-6;
        for(int d=0; d<3; ++d) lm(3*r+d) = lam[(w.wall ? 3 : 0) + 6*w.c + d];
    }

    // ----------------------------------------------------------------------------------------------------
    // the muscles: implicit PD, limited to the strength (less at a fast shortening: Hill); solved again with the
    // limit where a muscle reaches it
    // ----------------------------------------------------------------------------------------------------
    bool sat[NJ]; double tsat[NJ];
    double lim_p[NJ], lim_n[NJ];
    for(int k=0; k<NJ; ++k)
    {
        const joint &j = jnt[k];
        auto hill = [&](double w) {return w>0.0 ? std::max(0.0,(1.0-w/j.wmax)/(1.0+w/j.wmax)) : std::min(1.3,1.0-0.6*w/j.wmax);};
        lim_p[k] = strength*j.tmax_p*hill(qd(k));
        lim_n[k] = strength*j.tmax_n*hill(-qd(k));
        // (running: the Achilles tendon gives back what the landing has stretched, the calf itself hardly shortens)
        if(tendon>0.0 && (k==ANK_R_P || k==ANK_L_P)) lim_n[k] = std::max(lim_n[k],tendon*strength*j.tmax_n);
        sat[k] = false; tsat[k] = 0.0;
        // predicted with the state at the start of the sub-step
        const double t0 = tff(k) + kp(k)*(qt(k)-q(k)) + kd(k)*(qdt(k)-qd(k));
        if(t0>1.5*lim_p[k]) {sat[k] = true; tsat[k] = lim_p[k];}
        if(t0<-1.5*lim_n[k]) {sat[k] = true; tsat[k] = -lim_n[k];}
    }

    vecN v1, v0 = vecN::Zero();
    for(int pass=0; pass<3; ++pass)
    {
        matN Mp = Mm;
        vecN b = rhs;
        for(int k=0; k<NJ; ++k)
        {
            const joint &j = jnt[k];
            // passive: the ligaments at the ends of the range, a little damping
            double kpp = 0.0, kdp = 0.3, ql = q(k);
            if(q(k)<j.lo) {kpp = 600.0; kdp = 12.0; ql = j.lo;}
            if(q(k)>j.hi) {kpp = 600.0; kdp = 12.0; ql = j.hi;}
            double K = kpp, D = kdp, t = kpp*(ql-q(k));
            if(sat[k]) t += tsat[k];
            else {K += kp(k); D += kd(k); t += tff(k) + kp(k)*(qt(k)-q(k)) + kd(k)*qdt(k);}
            Mp(6+k,6+k) += h*(D + h*K);
            b(6+k) += h*t;
        }
        llt.compute(Mp);
        v1 = llt.solve(b);

        if(nc>0)
        {
            matNR Y = llt.matrixL().solve(Jt);
            Eigen::MatrixXd G = Y.transpose()*Y;
            Eigen::VectorXd c = Jt.transpose()*v1 + bias;
            Eigen::VectorXd res = c + G*lm;
            for(int it=0; it<40; ++it)
            {
                double ch = 0.0;
                for(int r=0; r<nc/3; ++r)
                {
                    const int i0 = 3*r;
                    double l = std::max(0.0,lm(i0) - (res(i0)+reg(i0)*lm(i0))/(G(i0,i0)+reg(i0)));
                    double d = l-lm(i0);
                    if(d!=0.0) {res += G.col(i0)*d; lm(i0) = l; ch = std::max(ch,std::fabs(d));}
                    const double gt = std::max(G(i0+1,i0+1),G(i0+2,i0+2)) + reg(i0+1);
                    double l1 = lm(i0+1) - (res(i0+1)+reg(i0+1)*lm(i0+1))/gt, l2 = lm(i0+2) - (res(i0+2)+reg(i0+2)*lm(i0+2))/gt;
                    const double mx = rows[r].mu*lm(i0), mg = std::sqrt(l1*l1+l2*l2);
                    if(mg>mx) {const double fc = mg>0.0 ? mx/mg : 0.0; l1 *= fc; l2 *= fc;}
                    const double d1 = l1-lm(i0+1), d2 = l2-lm(i0+2);
                    if(d1!=0.0) {res += G.col(i0+1)*d1; lm(i0+1) = l1;}
                    if(d2!=0.0) {res += G.col(i0+2)*d2; lm(i0+2) = l2;}
                    ch = std::max(ch,std::max(std::fabs(d1),std::fabs(d2)));
                }
                if(ch<1.0e-5*M*g*h) break;
            }
            v1 += llt.matrixL().transpose().solve(Y*lm);
        }

        bool again = false;
        for(int k=0; k<NJ; ++k)
        if(!sat[k])
        {
            const double t = tff(k) + kp(k)*(qt(k)-q(k)-h*v1(6+k)) + kd(k)*(qdt(k)-v1(6+k));
            tau(k) = t;
            if(t>lim_p[k]+1.0) {sat[k] = true; tsat[k] = lim_p[k]; again = true;}
            if(t<-lim_n[k]-1.0) {sat[k] = true; tsat[k] = -lim_n[k]; again = true;}
        }
        else tau(k) = tsat[k];
        if(!again) break;
    }

    // ----------------------------------------------------------------------------------------------------
    // the loads
    // ----------------------------------------------------------------------------------------------------
    std::fill(lam.begin(),lam.end(),0.0);
    footload[0] = footload[1] = bodyload = 0.0;
    Fground.setZero();
    for(int r=0; r<nc/3; ++r)
    {
        const row &w = rows[r];
        contact &c = cp[w.c];
        const vec F = (w.n*lm(3*r) + w.t1*lm(3*r+1) + w.t2*lm(3*r+2))/h;
        c.F += F;
        if(w.car) c.Fc += F;
        c.on = c.on || lm(3*r)>0.0;
        if(lm(3*r)>0.0)
        {
            const vec vc = Jt.block<3,1>(0,3*r).isZero() ? vec::Zero() : vec(w.t1*Jt.col(3*r+1).dot(v1) + w.t2*Jt.col(3*r+2).dot(v1));
            c.slip = std::max(c.slip,vc.norm());
        }
        for(int d=0; d<3; ++d) lam[(w.wall ? 3 : 0) + 6*w.c + d] = lm(3*r+d);
        Fground += F;
        if(c.sole) footload[c.seg==FOOT_R ? 0 : 1] += F(2);
        else bodyload += F(2);
    }

    power = 0.0;
    for(int k=0; k<NJ; ++k)
    {
        const double pk = tau(k)*v1(6+k);
        power += pk;
        workpos += h*std::max(0.0,pk);
    }

    // the force of the relative motion of the water, at the new velocity
    {
        const vec vr = v1.head<3>(), wr = v1.segment<3>(3);
        vec6 W6[NSEG];
        for(int s=0; s<NSEG; ++s)
        {
            if(seg[s].parent<0) {W6[s].head<3>() = vr; W6[s].tail<3>() = wr;}
            else
            {
                W6[s] = W6[seg[s].parent];
                for(int k : seg[s].dof) W6[s] += S6[k]*v1(6+k);
            }
        }
        Fw.setZero();
        Mw = Mb;
        for(const wetel &W : we)
        {
            element &E = elem[W.e];
            const vec r = E.xw-O;
            const vec vn = W6[E.seg].head<3>() + W6[E.seg].tail<3>().cross(r);
            const segment &S = seg[E.seg];
            const vec rs = E.xw-S.x;
            const vec ae = ab[E.seg] + alb[E.seg].cross(rs) + S.w.cross(S.w.cross(rs));
            E.F = W.D*(E.w.u-vn) + W.Ma*((W.up + E.vw - vn)/h - ae);
            E.I += h*E.F;
            Fw += E.F;
            Mw += (E.xw-com).cross(E.F);
        }
        Fw(0) += Fb(0); Fw(1) += Fb(1);
        Fb(0) = Fb(1) = 0.0;
    }

    // ----------------------------------------------------------------------------------------------------
    // the new state
    // ----------------------------------------------------------------------------------------------------
    vel = v1.head<3>();
    om = v1.segment<3>(3);
    qd = v1.tail<NJ>();
    pos += h*vel;
    const double wn = om.norm();
    if(wn>1.0e-12)
    quat = Eigen::Quaterniond(Eigen::AngleAxisd(wn*h,om/wn))*quat;
    quat.normalize();
    q += h*qd;
    time += h;
    kinematics();
}

void human_body::pack(std::vector<double> &b) const
{
    for(int n=0; n<3; ++n) b.push_back(pos(n));
    for(int n=0; n<3; ++n) b.push_back(vel(n));
    for(int n=0; n<3; ++n) b.push_back(om(n));
    b.push_back(quat.w()); b.push_back(quat.x()); b.push_back(quat.y()); b.push_back(quat.z());
    for(int k=0; k<NJ; ++k) b.push_back(q(k));
    for(int k=0; k<NJ; ++k) b.push_back(qd(k));
    for(double l : lam) b.push_back(l);
    for(const element &E : elem)
    {
        b.push_back(E.chi);
        for(int n=0; n<3; ++n) b.push_back(E.F(n));
    }
    // the inertia of the joints of the last sub-step: the swing leg takes it
    for(int j=0; j<NJ; ++j)
    for(int k=0; k<=j; ++k) b.push_back(Mm(6+j,6+k));
    b.push_back(power); b.push_back(bodyload);
    b.push_back(workpos); b.push_back(time); b.push_back(strength);
}

void human_body::unpack(const double *&b)
{
    for(int n=0; n<3; ++n) pos(n) = *b++;
    for(int n=0; n<3; ++n) vel(n) = *b++;
    for(int n=0; n<3; ++n) om(n) = *b++;
    quat.w() = *b++; quat.x() = *b++; quat.y() = *b++; quat.z() = *b++;
    for(int k=0; k<NJ; ++k) q(k) = *b++;
    for(int k=0; k<NJ; ++k) qd(k) = *b++;
    for(double &l : lam) l = *b++;
    for(element &E : elem)
    {
        E.chi = *b++;
        for(int n=0; n<3; ++n) E.F(n) = *b++;
    }
    for(int j=0; j<NJ; ++j)
    for(int k=0; k<=j; ++k) Mm(6+j,6+k) = Mm(6+k,6+j) = *b++;
    power = *b++; bodyload = *b++;
    workpos = *b++; time = *b++; strength = *b++;
    kinematics();
}
