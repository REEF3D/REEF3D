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

// REEF3D::CORAL: mooring systems: set-up (lines, points, start shapes, sub-step), start, settling, outputs and
// checkpoints (the dynamics in coral_mooring.cpp, the static equilibrium in coral_mooring_static.cpp)

#include"coral/mooring/coral_mooring.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<ostream>
#include<cmath>
#include<limits>
#include<stdexcept>

namespace coral
{

mooring_system::mooring_system(const model &m, std::shared_ptr<const wave_kinematics> waves, const Vec3 &current,
                               const std::string &name)
    : name_(name), waves_(std::move(waves)), current_(current), g_(m.gravity)
{
}

int mooring_system::find_point(const std::string &n) const
{
    for(size_t j=0; j<points_.size(); ++j)
        if(points_[j].name==n)
            return (int)j;
    return -1;
}

// the node layout: the nodes of the lines (N + 1 each) in their order, then the points; the attachments
// of the body ends; the nodes the scheme advances
void mooring_system::break_line(int k, int e, double t)
{
    line_t &L = lines_[k];
    const int i = L.off + (e==0 ? 0 : L.N);
    const Vec3 r = r_[i], v = v_[i];
    // the end leaves its attachment or point
    if(L.att[e] >= 0)
    {
        const int a = L.att[e];
        att_.erase(att_.begin() + a);
        for(line_t &M : lines_)
            for(int f=0; f<2; ++f)
                if(M.att[f] > a) --M.att[f];
        L.att[e] = -1;
    }
    std::vector<Vec3> lr(r_.begin(), r_.begin() + (r_.size() - points_.size())), pr, lv(v_.begin(), v_.begin() + (v_.size() - points_.size())), pv;
    for(const point_t &P : points_)
    {
        pr.push_back(r_[P.idx]);
        pv.push_back(v_[P.idx]);
    }
    point_t P;
    P.name = L.name + (e==0 ? ".a" : ".b");
    P.zbed = L.zbed;
    P.surf = L.surf;
    P.fbed = L.fbed;
    P.free_end = true;
    points_.push_back(P);
    pr.push_back(r);
    pv.push_back(v);
    L.pt[e] = (int)points_.size() - 1;
    L.broken = e;
    L.t_broken = t;
    layout(lr, pr);
    // the VIV phases of the lines stay (the new point is appended)
    if(viv_)
        viv_start();
    // the velocities stay
    for(size_t q=0; q<lv.size(); ++q) v_[q] = lv[q];
    for(size_t j=0; j<points_.size(); ++j) v_[points_[j].idx] = pv[j];
    update_dt();
}

void mooring_system::layout(const std::vector<Vec3> &line_r, const std::vector<Vec3> &point_r)
{
    int n = 0;
    for(line_t &L : lines_)
    {
        L.off = n;
        n += L.N + 1;
    }
    for(point_t &P : points_)
        P.idx = n++;
    r_ = line_r;
    r_.insert(r_.end(), point_r.begin(), point_r.end());
    v_.assign(r_.size(), Vec3::Zero());
    free_.clear();
    for(const line_t &L : lines_)
        for(int i=1; i<L.N; ++i)
            free_.push_back(L.off + i);
    for(const point_t &P : points_)
        free_.push_back(P.idx);
    for(attach_t &a : att_)
        a.idx = lines_[a.line].off + (a.end==0 ? 0 : lines_[a.line].N);
    for(point_t &P : points_)
        P.ends.clear();
    for(size_t k=0; k<lines_.size(); ++k)
        for(int e=0; e<2; ++e)
            if(lines_[k].pt[e] >= 0)
                points_[lines_[k].pt[e]].ends.push_back({(int)k, e});
    if(flow_)
        update_open_ends();
    ++gen_;
    cvalid_ = false;
}

int mooring_system::add_point(const std::string &name, const Vec3 &p, const mooring_point_props &pp, double z_seabed)
{
    std::vector<Vec3> lr(r_.begin(), r_.begin() + (r_.size() - points_.size())), pr;
    for(const point_t &P : points_)
        pr.push_back(r_[P.idx]);
    point_t P;
    P.name = name;
    P.p = pp;
    P.zbed = z_seabed;
    P.surf = sb_ && z_seabed > -1.0e29;
    P.fbed = fbed_ && z_seabed > -1.0e29;
    if(pp.mu > 0.0 && !(pp.v_eps > 0.0))
        stick_ = true;
    st_ = stick_t();
    vv_ = viv_t();
    ar_ = armour_t();
    points_.push_back(P);
    pr.push_back(p);
    layout(lr, pr);
    update_dt();
    return (int)points_.size() - 1;
}

// the elastic catenary of line L between pa and pb (seabed portion at the lower end if it lies on the line's
// seabed, else hanging free): forces of the line on its ends and the nodes along it; straight without
// gravity or for a line that floats (false: no catenary, the forces zero)
bool mooring_system::line_catenary(const line_t &L, const Vec3 &pa, const Vec3 &pb, double gm, Vec3 &Fa, Vec3 &Fb,
                                   std::vector<Vec3> *nodes) const
{
    const mooring_props &p = L.p;
    const int N = L.N;
    const double l_ = L.l;
    const double A = 0.25*M_PI*p.d*p.d;
    // a floating line (buoyancy above its weight) is the catenary of its net buoyancy upside down
    const double wn = (p.mass - p.rho*A)*gm;
    if(wn < 0.0 && gm > 0.0)
    {
        line_t M = L;
        M.p.mass = 2.0*p.rho*A - p.mass;    // the mirrored line weighs what the line lifts
        M.zbed = -1.0e30;
        const Vec3 fa(pa(0), pa(1), -pa(2)), fb(pb(0), pb(1), -pb(2));
        const bool ok = line_catenary(M, fa, fb, gm, Fa, Fb, nodes);
        Fa(2) = -Fa(2);
        Fb(2) = -Fb(2);
        if(nodes)
            for(Vec3 &x : *nodes) x(2) = -x(2);
        return ok;
    }
    // initial shape: catenary between the lower and the upper end (seabed at the lower end), straight
    // without gravity
    const bool a_low = pa(2) <= pb(2);
    const Vec3 lo = a_low ? pa : pb, up = a_low ? pb : pa;
    Vec3 dh = up - lo;
    const double zF = dh(2);
    dh(2) = 0.0;
    const double xF = dh.norm();
    const Vec3 eh = xF > 0.0 ? Vec3(dh/xF) : Vec3::UnitX();
    catenary_line cl;
    cl.L = p.L;
    cl.EA = p.EA_secant();
    cl.CB = (L.zbed > lo(2) - 1.0e-6*p.L) ? std::max(p.CB, 0.0) : -1.0;
    cl.w = wn;     // no gravity: straight
    double H = -1.0, V = 0.0;
    const bool ok = cl.w > 0.0 && xF > 1.0e-6*p.L && catenary_solve(cl, xF, zF, H, V);
    Fa.setZero();
    Fb.setZero();
    if(ok)
    {
        double HA, VA;
        catenary_anchor(cl, H, V, HA, VA);
        const Vec3 Fup = -H*eh - V*Vec3::UnitZ(), Flo = HA*eh + VA*Vec3::UnitZ();
        Fa = a_low ? Flo : Fup;
        Fb = a_low ? Fup : Flo;
    }
    if(!nodes)
        return ok;
    std::vector<Vec3> &rl = *nodes;
    rl.assign(N+1, Vec3::Zero());
    // the profile's horizontal extent is scaled to the span (exact for a taut catenary; a slack line
    // is spread over the span with slack segments)
    double xend = xF, zend = zF;
    if(ok)
        catenary_profile(cl, H, V, p.L, xend, zend);
    const double sx = (ok && xend > 0.0) ? xF/xend : 1.0;
    for(int i=0; i<=N; ++i)
    {
        const double s = i*l_;
        Vec3 q;
        if(ok)
        {
            double x, z;
            catenary_profile(cl, H, V, s, x, z);
            q = lo + sx*x*eh + z*Vec3::UnitZ();
        }
        else
            q = lo + (up - lo)*(s/p.L);
        rl[a_low ? i : N - i] = q;
    }
    rl[0] = pa;
    rl[N] = pb;
    return ok;
}

std::vector<Vec3> mooring_junctions(const Vec3 &pa, const Vec3 &pb, const std::vector<mooring_props> &sec, double z_seabed, double g)
{
    // one catenary of the whole line: the mean weight per length, the series axial stiffness
    double Lt = 0.0, wl = 0.0, c = 0.0;
    for(const mooring_props &p : sec)
    {
        Lt += p.L;
        wl += (p.mass - p.rho*0.25*M_PI*p.d*p.d)*g*p.L;
        c += p.L/p.EA_secant();
    }
    std::vector<double> sa;          // arc length of the junctions from end a
    double acc = 0.0;
    for(size_t k=0; k+1<sec.size(); ++k)
    {
        acc += sec[k].L;
        sa.push_back(acc);
    }
    const bool a_low = pa(2) <= pb(2);
    const Vec3 lo = a_low ? pa : pb, up = a_low ? pb : pa;
    Vec3 dh = up - lo;
    const double zF = dh(2);
    dh(2) = 0.0;
    const double xF = dh.norm();
    const Vec3 eh = xF > 0.0 ? Vec3(dh/xF) : Vec3::UnitX();
    catenary_line cl;
    cl.L = Lt;
    cl.EA = Lt/c;
    cl.CB = (z_seabed > lo(2) - 1.0e-6*Lt) ? 0.0 : -1.0;
    cl.w = wl/Lt;
    double H = -1.0, V = 0.0;
    const bool ok = cl.w > 0.0 && xF > 1.0e-6*Lt && catenary_solve(cl, xF, zF, H, V);
    double xend = xF, zend = zF;
    if(ok)
        catenary_profile(cl, H, V, Lt, xend, zend);
    const double sx = (ok && xend > 0.0) ? xF/xend : 1.0;
    std::vector<Vec3> J;
    for(double s : sa)
    {
        const double sl = a_low ? s : Lt - s;
        if(ok)
        {
            double x, z;
            catenary_profile(cl, H, V, sl, x, z);
            J.push_back(lo + sx*x*eh + z*Vec3::UnitZ());
        }
        else
            J.push_back(pa + (pb - pa)*(s/Lt));
    }
    return J;
}

double mooring_pretension_length(const Vec3 &pa, const Vec3 &pb, const mooring_props &p, double T, int e, double z_seabed,
                                 double g)
{
    const double EA = p.EA_secant();
    const double w = (p.mass - p.rho*0.25*M_PI*p.d*p.d)*g;
    const double S = (pb - pa).norm();
    const bool a_low = pa(2) <= pb(2);
    const bool at_up = (e==0) != a_low;      // the tension is asked at the upper end
    const Vec3 lo = a_low ? pa : pb, up = a_low ? pb : pa;
    Vec3 dh = up - lo;
    const double zF = dh(2);
    dh(2) = 0.0;
    const double xF = dh.norm();
    // the straight elastic line: S = L (1 + Tm/EA), Tm the mean tension (T less or more half the weight along it)
    double Ls = S/(1.0 + T/EA);
    const double wa = S > 0.0 ? w*zF/S : 0.0;
    for(int i=0; i<100; ++i)
    {
        const double Tm = std::max(at_up ? T - 0.5*wa*Ls : T + 0.5*wa*Ls, 1.0e-3*T);
        const double Ln = S/(1.0 + Tm/EA);
        if(std::fabs(Ln - Ls) <= 1.0e-14*S) {Ls = Ln; break;}
        Ls = Ln;
    }
    if(!(w > 0.0) || !(xF > 1.0e-3*S))
        return Ls;
    // the elastic catenary: the tension at the end decreases with L; bisection between the straight line with twice
    // the tension (tauter) and a length that gives less
    catenary_line cl;
    cl.EA = EA;
    cl.w = w;
    cl.CB = (z_seabed > lo(2) - 1.0e-6*S) ? std::max(p.CB, 0.0) : -1.0;
    auto tension = [&](double L, double &Te)
    {
        cl.L = L;
        double H = -1.0, V = 0.0;
        if(!catenary_solve(cl, xF, zF, H, V))
            return false;
        double HA, VA;
        catenary_anchor(cl, H, V, HA, VA);
        Te = at_up ? std::hypot(H, V) : std::hypot(HA, VA);
        return std::isfinite(Te);
    };
    double lo_L = S/(1.0 + 2.0*T/EA), hi_L = std::max(Ls, lo_L), Th = 0.0;
    bool ok = false;
    for(int i=0; i<60 && !ok; ++i)
    {
        if(tension(hi_L, Th) && Th < T)
            ok = true;
        else
            hi_L *= 1.25;
        if(hi_L > 50.0*S)
            break;
    }
    double Tl = 0.0;
    if(!ok || !tension(lo_L, Tl) || Tl < T)
        return Ls;
    for(int i=0; i<200 && hi_L - lo_L > 1.0e-13*hi_L; ++i)
    {
        const double Lm = 0.5*(lo_L + hi_L);
        double Tm;
        if(!tension(Lm, Tm))
            return Ls;
        (Tm > T ? lo_L : hi_L) = Lm;
    }
    return 0.5*(lo_L + hi_L);
}

int mooring_system::add_line(const model &m, const std::string &name, const mooring_end &a, const mooring_end &b,
                             const mooring_props &p, int nseg, double z_seabed)
{
    line_t L;
    L.name = name;
    L.p = p;
    L.N = std::max(nseg, 2);
    L.l = p.L/L.N;
    // BA < 0: the damping ratio -BA of the axial mode of a segment, BA = -BA l sqrt(EA m) (MoorDyn's BA/-zeta)
    if(p.BA < 0.0)
    {
        L.zeta = -p.BA;
        L.p.BA = L.zeta*L.l*std::sqrt(p.EA_secant()*p.mass);
    }
    L.zbed = z_seabed;
    L.surf = sb_ && z_seabed > -1.0e29;
    L.fbed = fbed_ && z_seabed > -1.0e29;
    // stick-slip friction: the shear spring and damper of the anchors (only where stiffer than the seabed's)
    const double mua = p.mu_axial >= 0.0 ? p.mu_axial : p.mu;
    if((p.mu > 0.0 || mua > 0.0) && !(p.v_eps > 0.0))
        stick_ = true;
    st_ = stick_t();
    // vortex-induced vibration: the phases start in initialize()
    if(p.Cl > 0.0)
    {
        viv_ = true;
        viv2_ = viv2_ || p.viv_coupled;
    }
    if(p.EI_stick > 0.0)
    {
        if(!(p.EI > 0.0) || p.EI_stick < p.EI || p.M_slip < 0.0 || p.M_slip_T < 0.0 || !(p.M_slip + p.M_slip_T > 0.0))
            throw std::runtime_error("coral::mooring_system: line " + name + ": stick and slip of the armour needs EI > 0, EI_stick >= EI "
                                     "and a friction moment M_slip or M_slip_T > 0");
        armour_ = armour_ || p.EI_stick > p.EI;
    }
    vv_ = viv_t();
    ar_ = armour_t();
    if(p.mdot != 0.0 || p.slug.on())
    {
        if(!(p.contents() > 0.0) || p.mdot == 0.0 || (p.slug.on() && (!(p.slug.rho >= 0.0) || !(p.slug.T >= p.slug.Ts))))
            throw std::runtime_error("coral::mooring_system: line " + name + ": a flow needs contents (density and inner area), slugs a flow and a period "
                                     "not shorter than they are");
        if(!(p.mass_min() > 0.0)) throw std::runtime_error("coral::mooring_system: line " + name + ": no mass left with these slugs");
        flow_ = true;
    }
    L.dt = line_dt(L);
    // the ends: global positions
    const mooring_end *ends[2] = {&a, &b};
    Vec3 pe[2];
    for(int e=0; e<2; ++e)
    {
        const mooring_end &E = *ends[e];
        if(E.point >= 0)
        {
            if(E.point >= (int)points_.size())
                throw std::runtime_error("coral::mooring_system: line " + name + " ends on an unknown point");
            L.pt[e] = E.point;
            pe[e] = r_[points_[E.point].idx];
        }
        else
            pe[e] = E.p;
    }
    std::vector<Vec3> rl;
    Vec3 Fa, Fb;
    line_catenary(L, pe[0], pe[1], m.gravity.norm(), Fa, Fb, &rl);
    // the new layout: this line's nodes after the other lines'
    std::vector<Vec3> lr(r_.begin(), r_.begin() + (r_.size() - points_.size())), pr;
    for(const point_t &P : points_)
        pr.push_back(r_[P.idx]);
    lr.insert(lr.end(), rl.begin(), rl.end());
    lines_.push_back(L);
    const int k = (int)lines_.size() - 1;
    for(int e=0; e<2; ++e)
        if(lines_[k].pt[e] < 0)
        {
            attach_t at;
            at.body = ends[e]->body;
            at.s = m.body(at.body).to_body(pe[e]);
            at.line = k;
            at.end = e;
            at.r = at.r0 = pe[e];
            lines_[k].att[e] = (int)att_.size();
            att_.push_back(at);
        }
    layout(lr, pr);
    update_dt();
    return k;
}

// explicit RK4: the sub-step of a line from the axial and seabed frequencies, the damping, bending and the
// stick-slip anchors
double mooring_system::line_dt(const line_t &L) const
{
    const mooring_props &p = L.p;
    const double l_ = L.l;
    const double mn0 = p.mass_min()*l_;
    double dtc = 0.5*std::sqrt(mn0/(p.EA_max()/l_));
    const double nc = obst_ ? 2.0 : 1.0;        // between two rocks: both at the same place of the line
    if(p.kb > 0.0) dtc = std::min(dtc, 0.5*std::sqrt(mn0/(nc*p.kb*p.d*l_)));
    const double cmax = 2.0*p.BA/l_ + nc*p.cb*p.d*l_;
    if(cmax > 0.0) dtc = std::min(dtc, 0.5*mn0/cmax);
    // bending: the zig-zag mode of the nodes, omega = 4 sqrt(EI/m)/l^2 (clamped ends: twice the end stiffness)
    if(p.EI > 0.0 && p.mass > 0.0)
    {
        double EIm = p.EI;
        for(double k : L.kn) EIm = std::max(EIm, 0.5*k*l_);     // bend stiffeners (the end nodes: half a segment)
        EIm += std::max(0.0, p.EI_stick - p.EI);                // the armour while it sticks
        dtc = std::min(dtc, 0.25*l_*l_*std::sqrt(p.mass_min()/(2.0*EIm)));
    }
    const double mua = p.mu_axial >= 0.0 ? p.mu_axial : p.mu;
    if((p.mu > 0.0 || mua > 0.0) && !(p.v_eps > 0.0))
    {
        if(p.ks > p.kb) dtc = std::min(dtc, 0.5*std::sqrt(mn0/(p.ks*p.d*l_)));
        if(p.cs > p.cb) dtc = std::min(dtc, 0.5*mn0/(2.0*p.BA/l_ + p.cs*p.d*l_));
    }
    return dtc;
}

void mooring_system::set_length(int k, double Ln)
{
    line_t &L = lines_[k];
    L.p.L = Ln;
    L.l = Ln/L.N;
    if(L.zeta > 0.0)
        L.p.BA = L.zeta*L.l*std::sqrt(L.p.EA_secant()*L.p.mass);
    update_bending(L);
    update_joints();
    L.dt = line_dt(L);
    update_dt();
}

// the pretension solve: the unstretched lengths of the lines with a pretension, so that their end segments carry it in
// the static equilibrium of the system between the start positions of the body ends (the same lengths after a restart,
// whatever the bodies' pose then). Per line a bracketed secant (Illinois) on T(L), decreasing in L; the lines of a
// system with points are updated together, each from its own bracket, until all are within 1e-9 T
void mooring_system::pretension(const model &m, double t)
{
    if(pre_done_)
        return;
    pre_done_ = true;
    std::vector<int> K;
    for(size_t k=0; k<lines_.size(); ++k)
        if(lines_[k].preT > 0.0)
            K.push_back((int)k);
    if(K.empty())
        return;
    if(!static_start_)
        throw std::runtime_error("coral::mooring_system: the pretension of line " + lines_[K[0]].name + " needs the static start (no no_static)");
    // the state stays as it was (a restart has its own)
    const std::vector<Vec3> r0 = r_, v0 = v_;
    const std::vector<attach_t> a0 = att_;
    const stick_t s0 = st_;
    const int kmode0 = kmode_;
    // the pretension is that of the line on its own: without the contact with others and their wakes
    const bool touch0 = touch_, wake0 = wake_;
    touch_ = wake_ = false;
    // the elastic tension of the end segment at end e of line k in the converged shape
    auto end_tension = [&](int k)
    {
        const line_t &L = lines_[k];
        const int i = L.pre_end==0 ? L.off : L.off + L.N - 1;
        const double e = (r_[i+1] - r_[i]).norm()/L.l - 1.0;
        return e > 0.0 ? L.p.elastic(e) : 0.0;
    };
    // the straight distance of the ends: the longest sensible line hangs 20 times it onto the seabed
    auto chord = [&](int k)
    {
        const line_t &L = lines_[k];
        return (r_[L.off + L.N] - r_[L.off]).norm();
    };
    // T(top) - T(bottom) = w (z_top - z_bottom) along a catenary: the upper end of a line between fixed ends carries at
    // least the weight of the line over the height between them
    for(int k : K)
    {
        const line_t &L = lines_[k];
        if(L.pt[0] >= 0 || L.pt[1] >= 0)
            continue;
        const double w = (L.p.mass - L.p.rho*0.25*M_PI*L.p.d*L.p.d)*m.gravity.norm();
        const double dz = r_[L.off + (L.pre_end==0 ? 0 : L.N)](2) - r_[L.off + (L.pre_end==0 ? L.N : 0)](2);
        if(w*dz > 0.0 && L.preT <= w*dz)
            throw std::runtime_error("coral::mooring_system: line " + L.name + ": the pretension " + std::to_string(L.preT)
                                     + " N is below the weight in water of the line over the height between its ends, "
                                     + std::to_string(w*dz) + " N");
    }
    struct bracket {double lo = -1.0, Tlo = 0.0, hi = -1.0, Thi = 0.0; int side = 0; double L1 = -1.0, T1 = 0.0;};
    std::vector<bracket> br(K.size());
    std::vector<double> S(K.size());
    bool conv = false;
    int it = 0;
    for(; it<200 && !conv; ++it)
    {
        if(!equilibrium_at(m, t, true))
        {
            std::string n;
            for(int k : K) n += (n.empty() ? "" : ", ") + lines_[k].name;
            throw std::runtime_error("coral::mooring_system: the pretension solve of " + n + " found no static equilibrium "
                                     "(length " + std::to_string(lines_[K[0]].p.L) + " m)");
        }
        if(it==0)
            for(size_t q=0; q<K.size(); ++q) S[q] = chord(K[q]);
        conv = true;
        for(size_t q=0; q<K.size(); ++q)
        {
            const int k = K[q];
            line_t &L = lines_[k];
            const double T = end_tension(k), Tt = L.preT, Lc = L.p.L;
            if(std::fabs(T - Tt) <= 1.0e-9*Tt)
                continue;
            conv = false;
            bracket &b = br[q];
            // T(L) decreases: too taut, the length is a lower bound; too slack, an upper one
            int side;
            if(T > Tt) {b.lo = Lc; b.Tlo = T - Tt; side = -1;}
            else {b.hi = Lc; b.Thi = T - Tt; side = 1;}
            double Ln;
            if(b.lo > 0.0 && b.hi > 0.0)
            {
                // Illinois: halve the weight of the end that stays twice
                if(side==b.side) {if(side < 0) b.Thi *= 0.5; else b.Tlo *= 0.5;}
                Ln = b.lo + (b.hi - b.lo)*b.Tlo/(b.Tlo - b.Thi);
                if(!(Ln > b.lo && Ln < b.hi)) Ln = 0.5*(b.lo + b.hi);
            }
            else
            {
                // no bracket yet: secant through the last two lengths, else the taut line's dT/dL = -(EA + T)/L,
                // a factor of at most 1.5 per iteration
                double s = -(L.p.EA_secant() + T)/Lc;
                bool stall = false;
                if(b.L1 > 0.0 && std::fabs(Lc - b.L1) > 0.0)
                {
                    const double sc = (T - b.T1)/(Lc - b.L1);
                    if(sc < 0.0) s = sc;
                    // T(L) rising (a line lying on its seabed, its nodes sinking into it; a heavy line hanging between
                    // two ends): a factor 1.5 towards the target (a flat T(L) takes the factor through the limit below)
                    stall = !(sc < 0.0);
                }
                Ln = Lc - (T - Tt)/s;
                Ln = std::min(std::max(Ln, Lc/1.5), Lc*1.5);
                if(stall)
                    Ln = side < 0 ? 1.5*Lc : Lc/1.5;
                if(side < 0 && Ln > 20.0*std::max(S[q], 1.0e-12))
                    throw std::runtime_error("coral::mooring_system: line " + L.name + " cannot reach the pretension "
                                             + std::to_string(Tt) + " N (below the weight of the line hanging from that end)");
            }
            b.side = side;
            b.L1 = Lc;
            b.T1 = T;
            set_length(k, Ln);
        }
    }
    if(!conv)
        throw std::runtime_error("coral::mooring_system: the pretension solve of line " + lines_[K[0]].name + " did not converge");
    if(msg_)
        for(int k : K)
        {
            const std::streamsize pr = msg_->precision(10);
            (*msg_)<<"CORAL: mooring line "<<lines_[k].name<<": pretension "<<lines_[k].preT<<" N at end "
                   <<(lines_[k].pre_end==0 ? "a" : "b")<<", unstretched length "<<lines_[k].p.L<<" m ("<<it<<" static solves)"<<std::endl;
            msg_->precision(pr);
        }
    touch_ = touch0;
    wake_ = wake0;
    r_ = r0;
    v_ = v0;
    att_ = a0;
    st_ = s0;
    kmode_ = kmode0;
    ++gen_;
    cvalid_ = false;
}

void mooring_system::set_seabed(std::shared_ptr<const seabed_surface> sb, bool fluid_bed)
{
    sb_ = std::move(sb);
    fbed_ = fluid_bed;
    for(line_t &L : lines_)
    {
        L.surf = sb_ && L.zbed > -1.0e29;
        L.fbed = fbed_ && L.zbed > -1.0e29;
    }
    for(point_t &P : points_)
    {
        P.surf = sb_ && P.zbed > -1.0e29;
        P.fbed = fbed_ && P.zbed > -1.0e29;
    }
    ++gen_;
    cvalid_ = false;
}

void mooring_system::set_clamp(int k, int e, const model &m, const Vec3 &dir)
{
    line_t &L = lines_[k];
    if(L.att[e] < 0)
        throw std::runtime_error("coral::mooring_system: line " + L.name + ": only an end on a body or the ground can be clamped");
    attach_t &a = att_[L.att[e]];
    Vec3 d = dir;
    if(d.norm() <= 0.0)
        d = r_[L.off + (e==0 ? 1 : L.N - 1)] - r_[a.idx];
    if(d.norm() <= 0.0)
        throw std::runtime_error("coral::mooring_system: line " + L.name + ": no clamp direction");
    d.normalize();
    a.ds = m.body(a.body).R.transpose()*d;
    a.d = d;
    L.clamp[e] = true;
    L.cd[e] = d;
    clamped_ = true;
    cvalid_ = false;
}

void mooring_system::set_dt_line(double dt)
{
    dt_set_ = dt;
    update_dt();
}

void mooring_system::set_current_profile(const std::vector<double> &z, const std::vector<Vec3> &u)
{
    if(z.size() != u.size())
        throw std::runtime_error("coral::mooring_system " + name_ + ": current profile with " + std::to_string(z.size())
                                 + " heights and " + std::to_string(u.size()) + " velocities");
    for(size_t j=1; j<z.size(); ++j)
        if(!(z[j] > z[j-1]))
            throw std::runtime_error("coral::mooring_system " + name_ + ": the heights of the current profile must increase");
    cz_ = z;
    cu_ = u;
}

Vec3 mooring_system::current_at(double z) const
{
    const size_t n = cz_.size();
    if(n==0)
        return current_;
    if(n==1 || z <= cz_[0])
        return current_ + cu_[0];
    if(z >= cz_[n-1])
        return current_ + cu_[n-1];
    size_t j = 1;
    while(z > cz_[j]) ++j;
    const double f = (z - cz_[j-1])/(cz_[j] - cz_[j-1]);
    return current_ + cu_[j-1] + f*(cu_[j] - cu_[j-1]);
}

void mooring_system::update_dt()
{
    double dt = 1.0e300;
    for(const line_t &L : lines_)
        dt = std::min(dt, L.dt);
    // points on the seabed: the contact frequency of the point with the end nodes of its lines
    for(const point_t &P : points_)
    {
        const mooring_point_props &p = P.p;
        double M = p.mass;
        for(const auto &e : P.ends)
            M += 0.5*lines_[e.first].p.mass*lines_[e.first].l;
        const double rv = std::cbrt(0.75*p.volume/M_PI);
        const double rc = p.radius >= 0.0 ? p.radius : rv;
        if(rc <= 0.0)
            continue;
        const double Ac = M_PI*rc*rc;
        // the stick-slip anchor's shear spring and damper where stiffer than the contact's
        const bool st = p.mu > 0.0 && !(p.v_eps > 0.0);
        const double kc = st ? std::max(p.kb, p.ks) : p.kb, cc = st ? std::max(p.cb, p.cs) : p.cb;
        if(kc > 0.0 && M > 0.0)
            dt = std::min(dt, 0.5*std::sqrt(M/(kc*Ac)));
        if(cc > 0.0 && M > 0.0)
            dt = std::min(dt, 0.5*M/(cc*Ac));
    }
    // contacts of a given stiffness, both nodes of the lighter line on one other
    for(const contact_t &c : contacts_)
        if(c.touch && c.k > 0.0)
            for(const auto &q : c.pairs)
                for(int k : {q.first, q.second})
                {
                    const double m = lines_[k].p.mass_min()*lines_[k].l;
                    dt = std::min(dt, 0.5*std::sqrt(m/(2.0*c.k)));
                    if(c.c > 0.0) dt = std::min(dt, 0.25*m/c.c);
                }
    dt_ = dt_set_ > 0.0 ? dt_set_ : dt;
    if(touch_)
        update_contacts();
}

void mooring_system::coupled_bodies(std::vector<int> &b) const
{
    for(const attach_t &a : att_)
        b.push_back(a.body);
}

std::vector<Vec3> mooring_system::line_nodes(int k) const
{
    const line_t &L = lines_[k];
    return std::vector<Vec3>(r_.begin() + L.off, r_.begin() + L.off + L.N + 1);
}

double mooring_system::line_tension(int k, int j) const
{
    const line_t &L = lines_[k];
    if(j < 0 || j >= (int)L.Tc.size())
        return 0.0;
    // negative: a segment that pushes (BA_slack)
    const double T = L.Tc[j].norm();
    return L.Tc[j].dot(r_[L.off+j+1] - r_[L.off+j]) < 0.0 ? -T : T;
}

void mooring_system::keep_converged()
{
    bool ok = true;
    for(line_t &L : lines_)
    {
        L.Tc = L.T;
        for(int e=0; e<2; ++e)
        {
            L.Fc[e] = L.att[e] >= 0 ? att_[L.att[e]].F : L.F[e];
            ok = ok && L.Fc[e].allFinite();
        }
    }
    for(size_t i=0; i<r_.size() && ok; ++i)
        ok = r_[i].allFinite() && v_[i].allFinite();
    if(!ok)
    {
        std::string n = name_;
        for(const line_t &L : lines_)
        {
            bool f = L.Fc[0].allFinite() && L.Fc[1].allFinite();
            for(int i=0; i<=L.N && f; ++i)
                f = r_[L.off+i].allFinite() && v_[L.off+i].allFinite();
            if(!f) {n = L.name; break;}
        }
        throw std::runtime_error("coral::mooring_line " + n + ": the line state is not finite (the explicit "
                                 "scheme became unstable): set a smaller dt_line (now " + std::to_string(dt_) + " s)");
    }
}

void mooring_system::initialize(const model &m, double t0)
{
    pretension(m, t0);
    if(static_start_ && !started_)
        equilibrium(m, t0);
    started_ = true;
    t_ = t0;
    if(viv_ && vv_.phi.size() != r_.size())
        viv_start();
    for(attach_t &a : att_)
    {
        const rigid_body &B = m.body(a.body);
        a.r = B.point(a.s);
        a.v = B.point_velocity(a.s);
        r_[a.idx] = a.r;
        v_[a.idx] = a.v;
        if(!a.ds.isZero())
            lines_[a.line].cd[a.end] = a.d = B.R*a.ds;
    }
    {
        state p{r_, v_};
        point_ends(p);
        r_ = p.r;
        v_ = p.v;
    }
    ++gen_;
    state s{r_, v_};
    std::vector<Vec3> a;
    if(waves_ && !exact_kin_)
    {
        kinematics(0, t0);
        kinematics(1, t0);
        kt0_ = kt1_ = t0;
        kmode_ = 2;
    }
    else
        kmode_ = waves_ ? 1 : 0;
    update_wakes();
    slugs_ = flow_;
    accel(s, t0, a, 0.0);
    slugs_ = false;
    for(attach_t &at : att_)
    {
        const line_t &L = lines_[at.line];
        at.F = L.F[at.end] - L.M[at.end]*m.body(at.body).point_acceleration(at.s);
    }
    keep_converged();
    for(contact_t &c : contacts_) c.w = contact_result();
    if(touch_)
    {
        contacts_find(s, 0.0);
        contact_forces(s, true);
    }
    if(!contacts_.empty()) contacts_keep(s);
    cvalid_ = false;
}

void mooring_system::settle(const model &m, double T)
{
    pretension(m, t_);
    std::vector<end_motion> em;
    for(attach_t &a : att_)
    {
        a.r = m.body(a.body).point(a.s);
        r_[a.idx] = a.r;
        em.push_back(end_motion{a.r, Vec3::Zero(), a.r, Vec3::Zero()});
        if(!a.ds.isZero())
            em.back().d0 = em.back().d1 = a.d = m.body(a.body).R*a.ds;
    }
    ++gen_;
    state s{r_, v_};
    // critical-type damping of the slowest pendulum mode of the line, about 1/s; the water at rest (the
    // surface at the start time t_)
    integrate(s, em, t_, t_ + T, 2.0, true);
    for(auto &x : s.v) x.setZero();
    for(attach_t &a : att_)
    {
        a.v.setZero();
        a.F = lines_[a.line].F[a.end];
    }
    r_ = s.r;
    v_ = s.v;
    // the settled shape without stick-slip anchors (the nodes stick where they lie when the run starts)
    st_ = stick_t();
    ar_ = armour_t();
    keep_converged();
    ++gen_;
    cvalid_ = false;
}

void mooring_system::channel_names(std::vector<std::string> &c) const
{
    for(const line_t &L : lines_)
    {
        for(const char *x : {"Fa_x", "Fa_y", "Fa_z", "Fb_x", "Fb_y", "Fb_z", "Tmax", "Ta", "Tb"})
            c.push_back(L.name + "_" + x);
        if(L.has_break)
            c.push_back(L.name + "_broken");
        if(L.out_p)
            for(int i=0; i<=L.N; ++i)
                for(const char *x : {"_x", "_y", "_z"})
                    c.push_back(L.name + "_n" + std::to_string(i) + x);
        if(L.out_t)
            for(int j=0; j<L.N; ++j)
                c.push_back(L.name + "_T" + std::to_string(j));
        if(L.out_v && L.p.viv_coupled)
        {
            c.push_back(L.name + "_ay");
            c.push_back(L.name + "_ax");
            for(int i=0; i<=L.N; ++i)
                c.push_back(L.name + "_ay" + std::to_string(i));
            for(int i=0; i<=L.N; ++i)
                c.push_back(L.name + "_ax" + std::to_string(i));
        }
        if(L.out_s)
        {
            for(int i=0; i<=L.N; ++i)
                c.push_back(L.name + "_s" + std::to_string(i));
            for(int i=0; i<=L.N; ++i)
                c.push_back(L.name + "_w" + std::to_string(i));
        }
        if(L.p.MBR > 0.0)
            c.push_back(L.name + "_MBR");
        if(L.out_c)
        {
            c.push_back(L.name + "_cmax");
            c.push_back(L.name + "_cs");
            for(int i=0; i<=L.N; ++i)
                c.push_back(L.name + "_c" + std::to_string(i));
        }
        if(L.out_m)
            for(int i=0; i<=L.N; ++i)
                c.push_back(L.name + "_m" + std::to_string(i));
    }
    for(const point_t &P : points_)
        if(!P.free_end)
            for(const char *x : {"x", "y", "z"})
                c.push_back(P.name + "_" + x);
    for(const contact_t &q : contacts_)
        for(const char *x : {"gap", "F", "hits", "speed", "sa", "sb"})
            c.push_back(q.name + "_" + x);
}

void mooring_system::channel_values(const model&, double, std::vector<double> &v) const
{
    for(size_t k=0; k<lines_.size(); ++k)
    {
        const line_t &L = lines_[k];
        for(int i=0; i<3; ++i) v.push_back(L.Fc[0](i));
        for(int i=0; i<3; ++i) v.push_back(L.Fc[1](i));
        double tm = 0.0;
        for(int j=0; j<L.N; ++j) tm = std::max(tm, line_tension((int)k, j));
        v.push_back(tm);
        v.push_back(line_tension((int)k, 0));
        v.push_back(line_tension((int)k, L.N - 1));
        if(L.has_break)
            v.push_back(L.broken >= 0 ? 1.0 : 0.0);
        if(L.out_p)
            for(int i=0; i<=L.N; ++i)
                for(int d=0; d<3; ++d) v.push_back(r_[L.off + i](d));
        if(L.out_t)
            for(int j=0; j<L.N; ++j)
                v.push_back(line_tension((int)k, j));
        if(L.out_v && L.p.viv_coupled)
        {
            // (none before the start)
            const bool have = vv_.ay.size()==r_.size();
            for(const std::vector<double> *q : {&vv_.ay, &vv_.ax})
                v.push_back(have ? *std::max_element(q->begin() + L.off, q->begin() + L.off + L.N + 1) : 0.0);
            for(const std::vector<double> *q : {&vv_.ay, &vv_.ax})
                for(int i=0; i<=L.N; ++i)
                    v.push_back(have ? (*q)[L.off+i] : 0.0);
        }
        if(L.out_s)
        {
            for(int i=0; i<=L.N; ++i)
                v.push_back(slid((int)k, i));
            for(int i=0; i<=L.N; ++i)
                v.push_back(slid_work((int)k, i));
        }
        if(L.p.MBR > 0.0 || L.out_c || L.out_m)
        {
            std::vector<Vec3> dir;
            const std::vector<double> c = line_curvature((int)k, L.out_m ? &dir : nullptr);
            const size_t im = std::max_element(c.begin(), c.end()) - c.begin();
            if(L.p.MBR > 0.0)
                v.push_back(c[im]*L.p.MBR);
            if(L.out_c)
            {
                v.push_back(c[im]);
                v.push_back(L.l*im);
                v.insert(v.end(), c.begin(), c.end());
            }
            if(L.out_m)
            {
                const std::vector<Vec3> mf = line_friction_moment((int)k);
                for(int i=0; i<=L.N; ++i)
                    v.push_back((line_EI(L, L.l*i)*c[i]*dir[i] + mf[i]).norm());
            }
        }
    }
    for(const point_t &P : points_)
        if(!P.free_end)
            for(int i=0; i<3; ++i) v.push_back(r_[P.idx](i));
    for(const contact_t &q : contacts_)
        for(double x : {q.r.gap, q.r.F, (double)q.r.hits, q.r.v, q.r.sa, q.r.sb})
            v.push_back(x);
}

// ---- restart from a checkpoint: the converged nodes, tensions and end forces, the attachments

void mooring_system::save_state(std::vector<double> &v) const
{
    state_out o{v};
    // the breaks in their order (they change the layout)
    std::vector<std::pair<double,int>> br;
    for(size_t k=0; k<lines_.size(); ++k)
        if(lines_[k].broken >= 0)
            br.push_back({lines_[k].t_broken, 2*(int)k + lines_[k].broken});
    std::sort(br.begin(), br.end());
    o.list(br, [&](const std::pair<double,int> &b){o.d(b.first); o.i(b.second);});
    o.list(r_, [&](const Vec3 &x){o.m(x);});
    o.list(v_, [&](const Vec3 &x){o.m(x);});
    o.d(t_);
    o.list(lines_, [&](const line_t &L){o.list(L.Tc, [&](const Vec3 &x){o.m(x);}); o.m(L.Fc[0]); o.m(L.Fc[1]);});
    o.list(att_, [&](const attach_t &a){o.m(a.r); o.m(a.v); o.m(a.F); o.m(a.d);});
    // stick-slip friction: the anchors and sliding flags
    if(stick_)
    {
        o.list(st_.a, [&](const Vec3 &x){o.m(x);});
        o.list(st_.slip, [&](signed char c){o.i((int)c);});
        o.list(st_.path, [&](double x){o.d(x);});
        o.list(st_.work, [&](double x){o.d(x);});
    }
    // vortex-induced vibration: the phases, mean squares and accelerations
    if(viv_)
    {
        o.list(vv_.phi, [&](double x){o.d(x);});
        o.list(vv_.y2, [&](double x){o.d(x);});
        o.list(vv_.a2, [&](double x){o.d(x);});
        o.list(vv_.acc, [&](const Vec3 &x){o.m(x);});
        if(viv2_)
        {
            o.list(vv_.vm, [&](const Vec3 &x){o.m(x);});
            for(const std::vector<double> *q : {&vv_.phx, &vv_.x2, &vv_.b2, &vv_.ay, &vv_.ax})
                o.list(*q, [&](double x){o.d(x);});
        }
    }
    // stick and slip of the armour
    if(armour_)
        for(const std::vector<Vec3> *q : {&ar_.t, &ar_.cp[0], &ar_.cp[1], &ar_.cp[2], &ar_.m})
            o.list(*q, [&](const Vec3 &x){o.m(x);});
    // contacts with movable bodies: the shear springs
    if(obst_)
    {
        std::vector<std::pair<obst_key, obst_spring>> sp(oc_.spring.begin(), oc_.spring.end());
        o.list(sp, [&](const std::pair<obst_key, obst_spring> &q){for(int i : q.first) o.i(i); o.m(q.second.d); o.i(q.second.slip);});
        o.d(oc_.Fmax);
    }
    // lines on lines: the results (they have no other state), the wakes follow from the nodes
    for(const contact_t &c : contacts_)
    {
        for(double x : {c.r.gap, c.r.F, c.r.v, c.r.sa, c.r.sb}) o.d(x);
        for(long x : {(long)c.r.a, (long)c.r.b, c.r.hits, (long)c.near}) o.i(x);
    }
}

bool mooring_system::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    std::vector<std::pair<double,int>> br;
    in.list(br, [&](std::pair<double,int> &b){in.d(b.first); in.i(b.second);});
    for(const auto &b : br)
    {
        const int q = b.second/2, e = b.second%2;
        if(q < 0 || q >= (int)lines_.size()) {in.ok = false; break;}
        if(lines_[q].broken < 0)
            break_line(q, e, b.first);
    }
    std::vector<Vec3> r, vv;
    in.list(r, [&](Vec3 &x){in.m(x);});
    in.list(vv, [&](Vec3 &x){in.m(x);});
    in.d(t_);
    if(r.size() != r_.size() || vv.size() != v_.size())
        in.ok = false;
    else
    {
        r_ = r;
        v_ = vv;
    }
    size_t nl = 0;
    in.i(nl);
    if(nl != lines_.size())
        in.ok = false;
    for(size_t q=0; q<nl && in.ok; ++q)
    {
        line_t &L = lines_[q];
        in.list(L.Tc, [&](Vec3 &x){in.m(x);});
        in.m(L.Fc[0]);
        in.m(L.Fc[1]);
    }
    size_t na = 0;
    in.i(na);
    if(na != att_.size())
        in.ok = false;
    for(size_t q=0; q<na && in.ok; ++q)
    {
        in.m(att_[q].r);
        in.m(att_[q].v);
        in.m(att_[q].F);
        in.m(att_[q].d);
    }
    if(stick_ && in.ok)
    {
        in.list(st_.a, [&](Vec3 &x){in.m(x);});
        in.list(st_.slip, [&](signed char &c){int q = 0; in.i(q); c = (signed char)q;});
        in.list(st_.path, [&](double &x){in.d(x);});
        in.list(st_.work, [&](double &x){in.d(x);});
        if(st_.a.size() != st_.slip.size() || st_.a.size() != st_.path.size() || st_.a.size() != st_.work.size() || st_.a.size() > r_.size())
            in.ok = false;
    }
    if(viv_ && in.ok)
    {
        viv_t &V = vv_;
        in.list(V.phi, [&](double &x){in.d(x);});
        in.list(V.y2, [&](double &x){in.d(x);});
        in.list(V.a2, [&](double &x){in.d(x);});
        in.list(V.acc, [&](Vec3 &x){in.m(x);});
        const size_t n = r_.size();
        bool same = V.phi.size()==n && V.y2.size()==n && V.a2.size()==n && V.acc.size()==n;
        if(viv2_)
        {
            in.list(V.vm, [&](Vec3 &x){in.m(x);});
            same = same && V.vm.size()==n;
            for(std::vector<double> *q : {&V.phx, &V.x2, &V.b2, &V.ay, &V.ax})
            {
                in.list(*q, [&](double &x){in.d(x);});
                same = same && q->size()==n;
            }
        }
        if(!same)
            in.ok = false;
        else
            viv_resize(V);
    }
    if(armour_ && in.ok)
    {
        const size_t n = r_.size();
        for(std::vector<Vec3> *q : {&ar_.t, &ar_.cp[0], &ar_.cp[1], &ar_.cp[2], &ar_.m})
        {
            in.list(*q, [&](Vec3 &x){in.m(x);});
            if(q->size() > n || q->size() != ar_.t.size())
                in.ok = false;
        }
    }
    if(obst_ && in.ok)
    {
        std::vector<std::pair<obst_key, obst_spring>> sp;
        in.list(sp, [&](std::pair<obst_key, obst_spring> &q){for(int &i : q.first) in.i(i); in.m(q.second.d); in.b(q.second.slip);});
        in.d(oc_.Fmax);
        oc_.spring.clear();
        oc_.spring.insert(sp.begin(), sp.end());
    }
    for(contact_t &c : contacts_)
    {
        for(double *x : {&c.r.gap, &c.r.F, &c.r.v, &c.r.sa, &c.r.sb}) in.d(*x);
        in.i(c.r.a);
        in.i(c.r.b);
        in.i(c.r.hits);
        in.b(c.near);
    }
    if(in.ok)
        update_wakes();
    started_ = true;
    ++gen_;
    cvalid_ = false;
    k = in.k;
    return in.ok;
}

// ---------------------------------------------------------------- a single line

mooring_line::mooring_line(const model &m, const mooring_end &a, const mooring_end &b, const mooring_props &p, int nseg,
                           std::shared_ptr<const wave_kinematics> waves, const Vec3 &current, double z_seabed, double dt_line,
                           const std::string &name)
    : mooring_system(m, std::move(waves), current, name)
{
    add_line(m, name, a, b, p, nseg, z_seabed);
    set_dt_line(dt_line);
}

}
