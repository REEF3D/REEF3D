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

#include"ship.h"
#include"reef3d_mpmd.h"
#include"reefckpt.h"
#include"ship_hull.h"
#include"ship_models.h"
#include"6DOF_rigidbody.h"
#include"6DOF_geometry.h"
#include"6DOF_output_dir.h"
#include"lexer.h"
#include"increment.h"
#include"output_folder.h"
#include<algorithm>
#include<iostream>
#include<sstream>
#include<cstdio>
#include<cmath>
#include<mpi.h>

namespace
{
const double DEG = 3.14159265358979323846/180.0;

double wrap_angle(double a)
{
    const double pi = 3.14159265358979323846;
    while(a> pi) a -= 2.0*pi;
    while(a<-pi) a += 2.0*pi;
    return a;
}
}

ship::ship(lexer *p, int number) : id(number), initialized(false),
                                   lpp(0.0), S(0.0), k(0.0), nu(p->W2), B44(0.0), B44q(0.0), Cd(0.0),
                                   thrust(0.0), xthrust(0.0), zthrust(0.0),
                                   friction(1), nstrip(40), lpp_in(false), S_in(false),
                                   xa(0.0), xf(0.0), zw(0.0),
                                   prop(false), xp(0.0), yp(0.0), zp(0.0), Dp(0.0), hub(0.2), nrps(0.0), thick(0.0),
                                   wake(0.0), sample_d(0.0), tded(0.0),
                                   sense(1), inflow_mode(0), psource((p->A10==5 || p->A10==6) ? 1 : 0),
                                   Va(0.0), J(0.0), KT(0.0), KQ(0.0), Tp(0.0), Qp(0.0),
                                   rud(false), rmmg_in(false), rmode(0), rcmd(0.0), zz_d(0.0), zz_psi(0.0), zz_t0(0.0),
                                   ap_psi(0.0), ap_Kp(0.0), ap_Kd(0.0), ap_Ki(0.0),
                                   rrate(15.0*DEG), rmax(35.0*DEG),
                                   delta(0.0), tlast(-1.0), psi_c(0.0), psi_last(0.0), psi0(0.0), eint(0.0),
                                   zz_sign(1), zz_started(false),
                                   alphaR(0.0), UR(0.0), FN(0.0), XR(0.0), YR(0.0), NR(0.0), KR(0.0),
                                   mmg(false), mmg_am(false), pwake_mmg(false), mmg_draft_in(false), mmg_fluid(1),
                                   mmg_mx(0.0), mmg_my(0.0), mmg_Jz(0.0), mmg_d(0.0), xm(0.0), Umin(0.0), rho_am(1000.0), hyb_dm(-1.0), hyb_surge(0),
                                   wC1(0.0), wC2p(1.0), wC2n(1.0), wxP(0.0),
                                   hTm(0.0), hTmin(0.0), depth_uniform(false), depth_warned(false), XH(0.0), YH(0.0), NH(0.0), NM(0.0), appr(false), appr_done(false), appr_U(0.0), appr_tr(0.0), appr_tf(0.0), Xc(0.0), Yc(0.0), Nc(0.0),
                                   ub(0.0), vb(0.0), wb(0.0), pb(0.0), qb(0.0), rb_(0.0),
                                   Re(0.0), CF(0.0), XF(0.0), Ycf(0.0), Ncf(0.0), Kroll(0.0)
{
    for(int q=0; q<3; ++q)
    kt[q] = kq[q] = 0.0;
    
    Ucur[0] = Ucur[1] = 0.0;
    
    // MMG defaults (KVLCC2, Yasukawa & Yoshimura 2015); xH, lR in units of L until ini
    rp.AR = rp.Lambda = rp.xR = rp.zR = 0.0;
    rp.tR = 0.39;
    rp.aH = 0.3;
    rp.xH = -0.45;
    rp.eps = 1.1;
    rp.kappa = 0.5;
    rp.lR = -0.9;
    rp.gammaR = 0.4;
    rp.gammaRp = -1.0;
    rp.falpha = 0.0;
    
    for(int q=0; q<17; ++q)
    mmgc[q] = 0.0;
    
    // CFD resolves the wall shear (viscous momentum equations): no correlation-line friction by default
    if(p->A10==6)
    friction = 0;
    
    read(p);
    depth_table(p);
    
    // NHFLOW X 38 1: the hull loads already contain a local skin friction
    if(friction==1 && p->X38==1)
    {
        friction = 0;
        
        if(p->mpirank==0)
        cout<<"ship: X 38 1 (local skin friction in the hull loads), ITTC-1957 friction switched off"<<endl;
    }
    
    // the actuator disk is coupled to NHFLOW and CFD
    if(psource==1 && p->A10!=5 && p->A10!=6)
    {
        psource = 0;
        
        if(p->mpirank==0)
        cout<<"ship: propeller_source 1 needs NHFLOW or CFD, the thrust acts on the hull only"<<endl;
    }
    
    // the current of the solver and the hull that does not act on the water: NHFLOW with the direct forcing
    if((cur_field==1 || hull_flow==0) && (p->A10!=5 || p->X10!=1 || p->X13>1 || p->X15>7 || p->X16==1))
    {
        cur_field = 0;
        hull_flow = 1;
        
        if(p->mpirank==0)
        cout<<"ship: current_field 1 and hull_in_flow 0 need NHFLOW with X 10 1, X 13 0 or 1, X 15 0-7 and X 16 0, both are switched off"<<endl;
    }
    
    if(cur_field==1 && hull_flow!=0)
    {
        hull_flow = 0;
        
        if(p->mpirank==0)
        cout<<"ship: current_field 1: hull_in_flow 0 is set (the water inside a hull in the flow moves with the hull)"<<endl;
    }
    
    if(cur_field==1 && (Ucur[0]!=0.0 || Ucur[1]!=0.0))
    {
        Ucur[0] = Ucur[1] = 0.0;
        
        if(p->mpirank==0)
        cout<<"ship: current_field 1: the constant of current is not used"<<endl;
    }
    
    if(hull_flow==0 && prop && psource==1)
    {
        psource = 0;
        
        if(p->mpirank==0)
        cout<<"ship: hull_in_flow 0: propeller_source 0 is set, the thrust acts on the hull only"<<endl;
    }
}

ship::~ship()
{
    if(out.is_open())
    out.close();
}

void ship::read(lexer *p)
{
    ifstream f("ship.dat");
    
    if(!f.is_open())
    {
        if(p->mpirank==0)
        cout<<"ship: X 350 1 but no ship.dat, defaults are used"<<endl;
        
        return;
    }
    
    string line;
    
    while(getline(f,line))
    {
        const size_t c = line.find('#');
        
        if(c!=string::npos)
        line = line.substr(0,c);
        
        istringstream ls(line);
        string key;
        
        if(!(ls>>key))
        continue;
        
        // hull
        if(key=="lpp")
        {
            ls>>lpp;
            lpp_in = true;
        }
        else if(key=="wetted_surface")
        {
            ls>>S;
            S_in = true;
        }
        else if(key=="form_factor")
        ls>>k;
        
        else if(key=="friction")
        ls>>friction;
        
        else if(key=="viscosity")
        ls>>nu;
        
        else if(key=="roll_damping")
        ls>>B44>>B44q;
        
        else if(key=="crossflow")
        ls>>Cd;
        
        else if(key=="strips")
        ls>>nstrip;
        
        else if(key=="current")
        ls>>Ucur[0]>>Ucur[1];
        
        else if(key=="current_field")
        ls>>cur_field;
        
        else if(key=="hull_in_flow")
        ls>>hull_flow;
        
        else if(key=="approach")
        {
            ls>>appr_U>>appr_tr>>appr_tf;
            appr = true;
        }
        
        else if(key=="thrust")
        {
            ls>>thrust;
            
            if(!(ls>>xthrust>>zthrust))
            xthrust = zthrust = 0.0;
        }
        
        // propeller
        else if(key=="propeller")
        {
            ls>>xp>>yp>>zp>>Dp;
            prop = Dp>0.0;
        }
        
        else if(key=="propeller_hub")
        ls>>hub;
        
        else if(key=="propeller_kt")
        ls>>kt[0]>>kt[1]>>kt[2];
        
        else if(key=="propeller_kq")
        ls>>kq[0]>>kq[1]>>kq[2];
        
        else if(key=="propeller_rps")
        ls>>nrps;
        
        else if(key=="propeller_sense")
        ls>>sense;
        
        else if(key=="propeller_thickness")
        ls>>thick;
        
        else if(key=="propeller_inflow")
        {
            string mode;
            ls>>mode;
            
            if(mode=="sample")
            {
                inflow_mode = 1;
                ls>>sample_d;
            }
            else
            {
                inflow_mode = 0;
                ls>>wake;
            }
        }
        
        else if(key=="propeller_source")
        ls>>psource;
        
        else if(key=="thrust_deduction")
        ls>>tded;
        
        // rudder
        else if(key=="rudder")
        {
            ls>>rp.xR>>rp.zR>>rp.AR>>rp.Lambda;
            rud = rp.AR>0.0 && rp.Lambda>0.0;
        }
        
        else if(key=="rudder_mmg")
        {
            ls>>rp.tR>>rp.aH>>rp.xH>>rp.eps>>rp.kappa>>rp.lR>>rp.gammaR;
            rmmg_in = true;
        }
        
        else if(key=="rudder_angle")
        {
            string mode;
            ls>>mode;
            
            if(mode=="zigzag")
            {
                rmode = 1;
                ls>>zz_d>>zz_psi;
                
                if(!(ls>>zz_t0))
                zz_t0 = 0.0;
                
                zz_d *= DEG;
                zz_psi *= DEG;
            }
            else if(mode=="autopilot")
            {
                rmode = 2;
                ls>>ap_psi>>ap_Kp>>ap_Kd;
                
                if(!(ls>>ap_Ki))
                ap_Ki = 0.0;
                
                ap_psi *= DEG;
            }
            else
            {
                rmode = 0;
                ls>>rcmd;
                rcmd *= DEG;
            }
        }
        
        else if(key=="rudder_rate")
        {
            ls>>rrate;
            rrate *= DEG;
        }
        
        else if(key=="rudder_max")
        {
            ls>>rmax;
            rmax *= DEG;
        }
        
        else if(key=="rudder_falpha")
        ls>>rp.falpha;
        
        else if(key=="rudder_gamma")
        ls>>rp.gammaR>>rp.gammaRp;
        
        // MMG manoeuvring model
        else if(key=="mmg_hull")
        {
            for(int q=0; q<17; ++q)
            ls>>mmgc[q];
            
            mmg = true;
        }
        
        else if(key=="mmg_added_mass")
        {
            ls>>mmg_mx>>mmg_my>>mmg_Jz;
            mmg_am = true;
        }
        
        else if(key=="mmg_hull_depth" || key=="mmg_added_mass_depth")
        {
            // {h/T, values}; a line that is too short is caught in depth_table
            vector<double> row;
            double val;
            
            while(ls>>val)
            row.push_back(val);
            
            (key=="mmg_hull_depth" ? hull_rows : am_rows).push_back(row);
        }
        
        else if(key=="mmg_fluid")
        ls>>mmg_fluid;
        
        else if(key=="hybrid_munk")
        ls>>hyb_dm;
        
        else if(key=="hybrid_surge")
        ls>>hyb_surge;
        
        else if(key=="mmg_draft")
        {
            ls>>mmg_d;
            mmg_draft_in = true;
        }
        
        else if(key=="propeller_wake_mmg")
        {
            ls>>wC1>>wC2p>>wC2n>>wxP;
            pwake_mmg = true;
        }
        
        else if(p->mpirank==0)
        cout<<"ship: unknown keyword in ship.dat: "<<key<<endl;
    }
}

// MMG coefficients over the water depth: checks and sorts the rows, mmg_hull and mmg_added_mass become
// the row of deep water
void ship::depth_table(lexer *p)
{
    for(int t=0; t<2; ++t)
    {
        vector<vector<double> > &rows = t==0 ? hull_rows : am_rows;
        vector<double> &hT = t==0 ? hull_hT : am_hT;
        const char *key = t==0 ? "mmg_hull_depth" : "mmg_added_mass_depth";
        const size_t nv = t==0 ? 17 : 3;
        
        if(rows.empty())
        continue;
        
        if(t==0 ? mmg : mmg_am)
        {
            vector<double> deep(1,ship_models::deep_row);
            
            if(t==0)
            deep.insert(deep.end(),mmgc,mmgc+17);
            else
            deep.insert(deep.end(),{mmg_mx,mmg_my,mmg_Jz});
            
            rows.push_back(deep);
        }
        
        std::sort(rows.begin(),rows.end());
        
        bool ok = true;
        
        for(size_t q=0; q<rows.size(); ++q)
        ok = ok && rows[q].size()==nv+1 && rows[q][0]>1.0 && (q==0 || rows[q][0]>rows[q-1][0]);
        
        if(!ok)
        {
            if(p->mpirank==0)
            cout<<endl<<"ship.dat: "<<key<<" needs h/T and "<<nv<<" values on each line, h/T > 1, each depth once"<<endl<<endl;
            
            exit(1);
        }
        
        for(size_t q=0; q<rows.size(); ++q)
        hT.push_back(rows[q][0]);
        
        (t==0 ? mmg : mmg_am) = true;
    }
}

// MMG coefficients of the water depth under the ship: the mean over points along the hull, each with the
// coefficients of its own depth. All ranks call it (from add_load).
void ship::depth_set(lexer *p, const sixdof_rigidbody &b, sixdof_fluid *fluid)
{
    const int n = 21;
    double xy[2*n], h[n];
    int in[n];
    
    for(int q=0; q<n; ++q)
    {
        const Eigen::Vector3d x = b.c + b.R*Eigen::Vector3d(xa + (xf - xa)*(double(q) + 0.5)/double(n),0.0,zw);
        
        xy[2*q] = x(0);
        xy[2*q+1] = x(1);
    }
    
    if(depth_uniform || fluid==nullptr || !fluid->depth(n,xy,h,in))
    {
        depth_uniform = true;
        
        for(int q=0; q<n; ++q)
        {
            h[q] = p->F60 - p->global_zmin;
            in[q] = 1;
        }
    }
    
    double hs[17], as[3], hTs=0.0, hTl=ship_models::deep_row;
    int m=0;
    
    for(double &v : hs) v = 0.0;
    for(double &v : as) v = 0.0;
    
    for(int q=0; q<n; ++q)
    if(in[q]!=0)
    {
        const double r = h[q]/mmg_d;
        size_t k;
        double s;
        
        hTs += r;
        hTl = MIN(hTl,r);
        ++m;
        
        if(!hull_rows.empty())
        {
            ship_models::depth_row(hull_hT,r,k,s);
            const vector<double> &c0 = hull_rows[k], &c1 = hull_rows[s>0.0 ? k+1 : k];
            
            for(int c=0; c<17; ++c)
            hs[c] += c0[c+1] + s*(c1[c+1] - c0[c+1]);
        }
        
        if(!am_rows.empty())
        {
            ship_models::depth_row(am_hT,r,k,s);
            const vector<double> &c0 = am_rows[k], &c1 = am_rows[s>0.0 ? k+1 : k];
            
            for(int c=0; c<3; ++c)
            as[c] += c0[c+1] + s*(c1[c+1] - c0[c+1]);
        }
    }
    
    // the whole hull outside the domain: the last coefficients stay
    if(m==0)
    return;
    
    hTm = hTs/double(m);
    hTmin = hTl;
    
    if(!hull_rows.empty())
    for(int c=0; c<17; ++c)
    mmgc[c] = hs[c]/double(m);
    
    if(!am_rows.empty())
    {
        mmg_mx = as[0]/double(m);
        mmg_my = as[1]/double(m);
        mmg_Jz = as[2]/double(m);
    }
    
    const double low = MAX(hull_hT.empty() ? 0.0 : hull_hT.front(), am_hT.empty() ? 0.0 : am_hT.front());
    
    if(hTmin<low && !depth_warned)
    {
        depth_warned = true;
        
        if(p->mpirank==0)
        cout<<"ship "<<id<<": h/T = "<<hTmin<<" under the hull is below the shallowest row of the depth table (h/T = "<<low
            <<"), the coefficients of that row are used"<<endl;
    }
}

// current_field 1: the water velocity of the solver along the hull as a straight line. Mean over the draft at 21
// points along the hull (three Gauss points each); the mean of both components and the slope of the cross
// component over the length. The water then moves relative to the ship as a rigid body does: Uf at the CoG and
// the rate of turn kf. Dc: rate of change of the line at midship as the ship meets it, from the last two time
// steps (the added mass acts on the acceleration relative to the water, the coupling solves it with the
// absolute acceleration)
void ship::current_set(lexer *p, const sixdof_rigidbody &b, sixdof_fluid *fluid)
{
    if(fluid==nullptr)
    return;
    
    const int n = 21, m = 3;
    const double zg[m] = {0.5*(1.0 - sqrt(0.6)), 0.5, 0.5*(1.0 + sqrt(0.6))}, wg[m] = {5.0/18.0, 8.0/18.0, 5.0/18.0};
    double xl[n], xy[2*n], h[n], xyz[3*n*m], uvw[3*n*m];
    int in[n];
    
    for(int q=0; q<n; ++q)
    {
        xl[q] = xa + (xf - xa)*(double(q) + 0.5)/double(n);
        
        for(int c=0; c<m; ++c)
        {
            const Eigen::Vector3d x = b.c + b.R*Eigen::Vector3d(xl[q],0.0,zw - mmg_d*zg[c]);
            
            for(int e=0; e<3; ++e)
            xyz[3*(m*q + c) + e] = x(e);
        }
        
        xy[2*q] = xyz[3*m*q];
        xy[2*q+1] = xyz[3*m*q+1];
    }
    
    if(!fluid->depth(n,xy,h,in))
    for(int q=0; q<n; ++q)
    in[q] = 1;
    
    fluid->velocity(n*m,xyz,uvw);
    
    // horizontal axes of the ship
    const double ax = sqrt(b.R(0,0)*b.R(0,0) + b.R(1,0)*b.R(1,0));
    const double cp = b.R(0,0)/ax, sp = b.R(1,0)/ax;
    
    double U[n], V[n], x0, U0, V0;
    
    for(int q=0; q<n; ++q)
    {
        U[q] = V[q] = 0.0;
        
        for(int c=0; c<m; ++c)
        {
            U[q] += wg[c]*uvw[3*(m*q + c)];
            V[q] += wg[c]*uvw[3*(m*q + c) + 1];
        }
    }
    
    // the whole hull outside the domain: the last current stays
    if(!ship_models::current_line(n,xl,U,V,in,cp,sp,x0,U0,V0,kf))
    return;
    
    // the line at the CoG (x = 0) and at midship (x = xm)
    Uf[0] = U0 + kf*x0*sp;
    Uf[1] = V0 - kf*x0*cp;
    
    if(p->simtime!=tCl)
    {
        const double C[3] = {Uf[0] - kf*xm*sp, Uf[1] + kf*xm*cp, kf};
        
        for(int c=0; c<3; ++c)
        {
            Dc[c] = tCl>=0.0 ? (C[c] - Cl[c])/(p->simtime - tCl) : 0.0;
            Cl[c] = C[c];
        }
        
        tCl = p->simtime;
    }
}

void ship::ini(lexer *p, const sixdof_rigidbody &b, const sixdof_geometry &g, sixdof_fluid *fluid)
{
    // still water level in the body frame of the initial position (level hull; a restart from a
    // checkpoint keeps that of the run's start)
    if(!ck_restored)
    zw = p->F60 - b.c(2);
    
    ship_hull::waterline_extent(g.tri_x0,g.tri_y0,g.tri_z0,g.tricount,zw,xa,xf);
    
    if(!lpp_in)
    lpp = xf - xa;
    
    if(!S_in)
    S = ship_hull::wetted_surface(g.tri_x0,g.tri_y0,g.tri_z0,g.tricount,zw,p->j_dir==0);
    
    if(Cd>0.0)
    ship_hull::draft_strips(g.tri_x0,g.tri_y0,g.tri_z0,g.tricount,zw,xa,xf,nstrip,xs,dx,T);
    
    // midship: middle of the waterline, in the CoG frame
    xm = 0.5*(xa + xf);
    
    // MMG positions in units of L; xH from midship
    rp.xH = rp.xH*lpp + xm;
    rp.lR *= lpp;
    
    // MMG draft: deepest hull point below the still water level
    if(!mmg_draft_in)
    {
        double zmin = zw;
        
        for(int n=0; n<g.tricount; ++n)
        for(int q=0; q<3; ++q)
        zmin = g.tri_z0[n][q]<zmin ? g.tri_z0[n][q] : zmin;
        
        mmg_d = zw - zmin;
    }
    
    rho_am = p->W1;
    
    const bool over_depth = !hull_rows.empty() || !am_rows.empty();
    
    if(over_depth)
    depth_set(p,b,fluid);
    
    // velocity limit in the denominators of the MMG polynomials
    Umin = 0.01*sqrt(9.81*(lpp>0.0 ? lpp : 1.0));
    
    // actuator disk thickness: resolved by at least 4 cells, with the horizontal cell size at the
    // disk (DXM, the mean cell size, is far too large on a stretched sigma grid)
    if(prop && thick<=0.0)
    {
        const double h = cell_size_at(p,b.c + b.R*Eigen::Vector3d(xp,yp,zp));
        thick = 0.2*Dp>4.0*h ? 0.2*Dp : 4.0*h;
    }
    
    // heading (a restart from a checkpoint keeps the unwrapped heading of the checkpoint)
    if(!ck_restored)
    psi_last = psi_c = b.psi;
    
    if(p->mpirank==0)
    {
        cout<<"ship "<<id<<": L = "<<lpp<<" m, S = "<<S<<" m^2, waterline x = "<<xa<<" .. "<<xf<<" m (from the CoG)"<<endl;
        cout<<"ship "<<id<<": friction "<<friction<<" (1+k) = "<<1.0+k<<", nu = "<<nu
            <<", roll damping "<<B44<<" "<<B44q<<", cross-flow Cd = "<<Cd<<", thrust "<<thrust<<endl;
        
        if(prop)
        cout<<"ship "<<id<<": propeller D = "<<Dp<<" m at ("<<xp<<", "<<yp<<", "<<zp<<"), n = "<<nrps<<" 1/s, disk thickness "<<thick
            <<" m, inflow "<<(inflow_mode==1 ? "sampled" : "wake fraction")<<", actuator disk in the fluid "<<psource<<endl;
        
        if(rud)
        cout<<"ship "<<id<<": rudder AR = "<<rp.AR<<" m^2, Lambda = "<<rp.Lambda<<" at xR = "<<rp.xR<<" m, mode "
            <<(rmode==0 ? "fixed" : (rmode==1 ? "zigzag" : "autopilot"))<<endl;
        
        if(mmg || mmg_am)
        cout<<"ship "<<id<<": MMG hull "<<mmg<<", added mass "<<mmg_am<<", L = "<<lpp<<" m, d = "<<mmg_d
            <<" m, midship at x = "<<xm<<" m from the CoG, fluid loads in surge/sway/yaw "
            <<(mmg_fluid==1 ? "on" : (mmg_fluid==2 ? "on, hybrid (ideal-fluid loads from the solver, Munk moment out of N'v)" : "off"))<<endl;
        
        if(over_depth)
        cout<<"ship "<<id<<": MMG coefficients over the water depth: "<<hull_rows.size()<<" rows of the hull, "<<am_rows.size()
            <<" of the added mass; h/T = "<<hTm<<" at the start"
            <<(depth_uniform ? ", one depth for the whole run (still water level above the bottom of the grid)" : "")<<endl;
        
        if(hull_flow==0)
        cout<<"ship "<<id<<": the hull does not act on the water (hull_in_flow 0), current of the ship models "
            <<(cur_field==1 ? "from the solver, along the hull (current_field 1)" : "constant")<<endl;
        
        if(over_depth && mmg_fluid==2 && hyb_dm>=0.0)
        cout<<"ship "<<id<<": hybrid_munk is one value for the whole run, it does not follow the water depth"<<endl;
        
        if(mmg_fluid==2 && mmg && !mmg_am)
        cout<<"ship "<<id<<": mmg_fluid 2 without mmg_added_mass: the Munk moment stays in N'v and is counted twice"<<endl;
        
        if(mmg_fluid==2 && mmg && mmg_am)
        {
            const double fm = 0.5*p->W1*lpp*lpp*mmg_d;
            cout<<"ship "<<id<<": Munk moment taken out of N'v with A22 - A11 = "<<(hyb_dm>=0.0 ? hyb_dm : (mmg_my - mmg_mx)*fm)<<" kg"
                <<(hyb_dm>=0.0 ? " (hybrid_munk)" : " (my - mx of mmg_added_mass)")<<endl;
            
            if(hyb_surge==1)
            cout<<"ship "<<id<<": hybrid_surge 1: the MMG surge velocity term my vm r - mx v r is added (v at the CoG)"<<endl;
        }
    }
    
    initialized = true;
}

// horizontal cell size at the point x (inertial frame): the larger of dx and dy of the cell that
// holds x, found by the rank that owns it; the mean cell size DXM outside the grid or on a
// curvilinear grid (G 50). All ranks call it (ini, from add_load).
double ship::cell_size_at(lexer *p, const Eigen::Vector3d &x) const
{
    double h = 0.0;
    const int m = increment::marge;     // the node arrays XN, YN
    
    if(p->geo_curv!=1 && p->knox>0)
    {
        int ci=-1, cj=0;
        
        for(int ii=0; ii<p->knox; ++ii)
        if(x(0)>=p->XN[ii+m] && x(0)<p->XN[ii+1+m])
        ci = ii;
        
        if(p->j_dir==1)
        {
            cj=-1;
            
            for(int jj=0; jj<p->knoy; ++jj)
            if(x(1)>=p->YN[jj+m] && x(1)<p->YN[jj+1+m])
            cj = jj;
        }
        
        if(ci>=0 && cj>=0)
        {
            h = p->XN[ci+1+m] - p->XN[ci+m];
            
            if(p->j_dir==1)
            h = MAX(h, p->YN[cj+1+m] - p->YN[cj+m]);
        }
    }
    
    MPI_Allreduce(MPI_IN_PLACE,&h,1,MPI_DOUBLE,MPI_MAX,reef3d_comm());
    
    return h>0.0 ? h : p->DXM;
}

void ship::steering(lexer *p, double psi, double r)
{
    // rudder machine: once per time step
    if(!rud || p->simtime==tlast)
    return;
    
    const double dt = tlast<0.0 ? 0.0 : p->simtime - tlast;
    tlast = p->simtime;
    
    double cmd = 0.0;
    
    // rudder at 0 during the approach phase
    const bool hold = appr && p->simtime<appr_tf;
    
    if(rmode==0 && !hold)
    cmd = rcmd;
    
    if(rmode==1 && p->simtime>=zz_t0 && !hold)
    {
        // zig-zag: first rudder with the sign of d (d > 0 starboard, heading decreases; d < 0 port),
        // counter rudder when the heading change reaches psi against the rudder
        if(!zz_started)
        {
            zz_started = true;
            psi0 = psi;
            zz_sign = zz_d<0.0 ? -1 : 1;
        }
        
        const double dpsi = psi - psi0;
        
        if(double(zz_sign)*dpsi<=-fabs(zz_psi))
        zz_sign = -zz_sign;
        
        cmd = double(zz_sign)*fabs(zz_d);
    }
    
    if(rmode==2 && !hold)
    {
        // heading error > 0: turn to port, i.e. rudder to port (delta < 0)
        const double e = wrap_angle(ap_psi - psi);
        eint += e*dt;
        cmd = -ap_Kp*e + ap_Kd*r - ap_Ki*eint;
    }
    
    cmd = cmd> rmax ?  rmax : cmd;
    cmd = cmd<-rmax ? -rmax : cmd;
    
    // rudder rate
    const double dmax = rrate*dt;
    const double dd = cmd - delta;
    
    delta += dd>dmax ? dmax : (dd<-dmax ? -dmax : dd);
}

double ship::propeller_inflow(const sixdof_rigidbody &b, sixdof_fluid *fluid, const Eigen::Vector3d &centre, const Eigen::Vector3d &axis)
{
    // relative axial inflow on three rings (0.4, 0.7, 0.9 R) of 8 points, sample_d ahead of the disk
    Eigen::Matrix<double,6,1> u6;
    b.velocity(u6);
    const Eigen::Vector3d U(u6(0),u6(1),u6(2)), W(u6(3),u6(4),u6(5));
    
    // two unit vectors normal to the axis
    Eigen::Vector3d e1 = axis.cross(Eigen::Vector3d(0.0,0.0,1.0));
    
    if(e1.norm()<1.0e-6)
    e1 = axis.cross(Eigen::Vector3d(0.0,1.0,0.0));
    
    e1.normalize();
    const Eigen::Vector3d e2 = axis.cross(e1);
    
    const double rr[3] = {0.4,0.7,0.9};
    const int npt = 24;
    double xyz[3*npt], uvw[3*npt];
    
    for(int qr=0; qr<3; ++qr)
    for(int qa=0; qa<8; ++qa)
    {
        const double ang = 2.0*3.14159265358979323846*double(qa)/8.0;
        const Eigen::Vector3d x = centre + sample_d*axis + 0.5*Dp*rr[qr]*(cos(ang)*e1 + sin(ang)*e2);
        const int q = 8*qr + qa;
        
        xyz[3*q] = x(0);
        xyz[3*q+1] = x(1);
        xyz[3*q+2] = x(2);
    }
    
    fluid->velocity(npt,xyz,uvw);
    
    double va=0.0;
    
    for(int q=0; q<npt; ++q)
    {
        const Eigen::Vector3d x(xyz[3*q],xyz[3*q+1],xyz[3*q+2]);
        const Eigen::Vector3d ubody = U + W.cross(x - b.c);
        const Eigen::Vector3d uf(uvw[3*q],uvw[3*q+1],uvw[3*q+2]);
        
        va += (ubody - uf).dot(axis);
    }
    
    return va/double(npt);
}

void ship::add_load(lexer *p, const sixdof_rigidbody &b, const sixdof_geometry &g, sixdof_fluid *fluid, double *F)
{
    if(!initialized)
    ini(p,b,g,fluid);
    
    // MMG coefficients of the water depth under the ship at this stage (added_mass uses them as well)
    if(!hull_rows.empty() || !am_rows.empty())
    depth_set(p,b,fluid);
    
    // velocity of the CoG and angular velocity in the ship frame
    Eigen::Matrix<double,6,1> u6;
    b.velocity(u6);
    
    // velocity relative to the water: a uniform current (inertial frame) is subtracted, or that of the solver
    if(cur_field==1)
    {
        current_set(p,b,fluid);
        Ucur[0] = Uf[0];
        Ucur[1] = Uf[1];
    }
    
    const Eigen::Vector3d uI(u6(0) - Ucur[0], u6(1) - Ucur[1], u6(2));
    const Eigen::Vector3d wI(u6(3),u6(4),u6(5));
    const Eigen::Vector3d u = b.R.transpose()*uI;
    const Eigen::Vector3d w = b.R.transpose()*wI;
    
    ub = u(0); vb = u(1); wb = u(2);
    pb = w(0); qb = w(1); rb_ = w(2);
    
    // yaw rate relative to the water: for the forces of the hull, the propeller wake and the rudder
    const double rw = cur_field==1 ? rb_ - kf : rb_;
    
    // continuous heading
    psi_c += wrap_angle(b.psi - psi_last);
    psi_last = b.psi;
    
    // loads in the ship frame
    Eigen::Vector3d Fs(0.0,0.0,0.0), Ms(0.0,0.0,0.0);
    
    // hull
    XF = 0.0;
    if(friction==1 && S>0.0 && lpp>0.0)
    XF = ship_models::friction(p->W1,nu,S,lpp,k,ub,Re,CF);
    
    Ycf = Ncf = 0.0;
    if(Cd>0.0)
    ship_models::crossflow(p->W1,Cd,xs,dx,T,vb,rw,Ycf,Ncf);
    
    Kroll = ship_models::roll_damping(B44,B44q,pb);
    
    Fs(0) = XF + thrust;
    Fs(1) = Ycf;
    
    // approach phase: the speed relative to the water follows a smooth ramp 0 -> U (sin^2 over
    // t_ramp) and is held until t_free by a controller with feed-forward; sway and yaw are held
    // at 0. The rudder stays at 0 until t_free. No impulsive start (no start-up transient of
    // the flow, no surge oscillation of the free surface)
    Xc = Yc = Nc = 0.0;
    
    if(appr && p->simtime<appr_tf)
    {
        const double tau = MAX(1.0, 10.0*p->dt);
        const double tr = MAX(appr_tr,1.0e-10);
        const double sr = MIN(p->simtime/tr,1.0);
        const double Ur = appr_U*pow(sin(0.5*PI*sr),2.0);
        const double dUr = p->simtime<tr ? appr_U*0.5*PI/tr*sin(PI*sr) : 0.0;
        const double fm = 0.5*p->W1*lpp*lpp*mmg_d;
        const double mx = (mmg_am ? mmg_mx*fm : 0.0), my = (mmg_am ? mmg_my*fm : 0.0);
        const double Jz = (mmg_am ? mmg_Jz*fm*lpp*lpp : 0.0);
        
        Xc = (b.mass + mx)*(dUr + (Ur - ub)/tau);
        Yc = -(b.mass + my)*vb/tau;
        Nc = -(b.I(2,2) + Jz)*rb_/tau;
        
        Fs(0) += Xc;
        Fs(1) += Yc;
    }
    else if(appr && !appr_done)
    {
        appr_done = true;
        
        if(p->mpirank==0)
        cout<<"ship "<<id<<": approach ended at t = "<<p->simtime<<" s, u = "<<ub<<" m/s, the ship is free"<<endl;
    }
    
    Ms(0) = Kroll;
    // r x F with r = (x, 0, z), F = (T, 0, 0): only the pitch moment z T (x is on the line of action)
    Ms(1) = zthrust*thrust;
    Ms(2) = Ncf + Nc;
    
    // MMG hull forces about midship (xG = -xm: CoG ahead of midship), moved to the CoG
    const double xG = -xm;
    const double vm = vb - xG*rw;
    
    XH = YH = NH = NM = 0.0;
    
    if(mmg)
    {
        ship_models::mmg_hull(p->W1,lpp,mmg_d,mmgc,ub,vm,rw,Umin,XH,YH,NH);
        
        Fs(0) += XH;
        Fs(1) += YH;
        Ms(2) += NH - xG*YH;
    }
    
    // MMG added mass: velocity terms of the equations of motion (the acceleration terms are
    // solved by the coupling with added_mass()); the Munk moment is part of N'v
    if(mmg_am && mmg_fluid!=2)
    {
        const double fm = 0.5*p->W1*lpp*lpp*mmg_d;
        const double mx = mmg_mx*fm, my = mmg_my*fm;
        
        Fs(0) += my*vm*rb_ - mx*vb*rb_;
        Fs(1) += (my - mx)*ub*rb_;
        Ms(2) += xG*(mx - my)*ub*rb_;
        
        // a current that changes along the way of the ship: the acceleration relative to the water
        if(cur_field==1)
        {
            const Eigen::Vector3d D = b.R.transpose()*Eigen::Vector3d(Dc[0],Dc[1],0.0);
            
            Fs(0) += mx*D(0);
            Fs(1) += my*D(1);
            Ms(2) += mmg_Jz*fm*lpp*lpp*Dc[2] - xG*my*D(1);
        }
    }
    
    // hybrid with a potential-flow solver (mmg_fluid 2): the solver has the ideal-fluid loads
    // (added mass, its velocity terms, the Munk moment -(my - mx) u vm about midship, waves),
    // so the Munk moment contained in N'v is taken out of the MMG hull moment
    if(mmg && mmg_am && mmg_fluid==2)
    {
        const double fm = 0.5*p->W1*lpp*lpp*mmg_d;
        const double mx = mmg_mx*fm, my = mmg_my*fm;
        const double dm = hyb_dm>=0.0 ? hyb_dm : my - mx;
        
        NM = -dm*ub*vm;
        Ms(2) -= NM;
        
        // hybrid_surge 1: the ideal-fluid surge force in a turn, my vm r - mx v r from the MMG model
        // (vm at midship, v at the CoG: the -mx v r takes the mx part out of the rigid-body Coriolis
        // term of the implicit added mass, as for mmg_added_mass above; the solver's surge force from
        // the combined sway and yaw is grid-sensitive, validation 12)
        if(hyb_surge==1)
        Fs(0) += my*vm*rb_ - mx*vb*rb_;
    }
    
    // propeller
    if(prop)
    {
        const Eigen::Vector3d pos(xp,yp,zp), axb(1.0,0.0,0.0);
        const Eigen::Vector3d centre = b.c + b.R*pos;
        const Eigen::Vector3d axis = b.R*axb;
        
        if(inflow_mode==1 && fluid!=nullptr)
        Va = propeller_inflow(b,fluid,centre,axis);
        
        else if(pwake_mmg)
        {
            const double U = sqrt(ub*ub + vm*vm);
            const double betaP = U>1.0e-10 ? atan2(vm,ub) + wxP*rw*lpp/U : 0.0;
            
            Va = (1.0 - ship_models::mmg_wake(wake,wC1,wC2p,wC2n,betaP))*ub;
        }
        
        else
        Va = (1.0-wake)*ub;
        
        ship_models::propeller(p->W1,nrps,Dp,kt,kq,Va,J,KT,KQ,Tp,Qp);
        
        // thrust on the hull: with the actuator disk the thrust deduction comes from the flow
        const double Th = psource==1 ? Tp : (1.0-tded)*Tp;
        const Eigen::Vector3d Fp = Th*axb;
        
        Fs += Fp;
        Ms += pos.cross(Fp);
        
        // shaft torque reaction on the hull
        Ms += -double(sense)*Qp*axb;
        
        disk.centre = centre;
        disk.axis = axis;
        disk.R = 0.5*Dp;
        disk.Rh = hub*0.5*Dp;
        disk.thickness = thick;
        disk.T = Tp;
        disk.Q = Qp;
        disk.sense = sense;
    }
    
    // rudder
    if(rud)
    {
        steering(p,psi_c,rb_);
        
        const double uP = prop ? Va : (1.0-wake)*ub;
        
        ship_models::rudder_mmg(p->W1,rp,ub,vm,rw,delta,prop ? Dp : 0.0,nrps,KT,uP,XR,YR,NR,KR,alphaR,UR,FN);
        
        Fs(0) += XR;
        Fs(1) += YR;
        Ms(0) += KR;
        Ms(2) += NR;
    }
    
    // inertial frame
    const Eigen::Vector3d FI = b.R*Fs;
    const Eigen::Vector3d MI = b.R*Ms;
    
    for(int n=0; n<3; ++n)
    {
        F[n]   += FI(n);
        F[n+3] += MI(n);
    }
}

bool ship::added_mass(const sixdof_rigidbody &b, Eigen::Matrix<double,6,6> &A) const
{
    // MMG added masses about midship moved to the CoG (kinetic energy with vm = v - xG r):
    // surge mx, sway my, yaw Jz + my xG^2, sway-yaw -my xG
    if(!mmg_am || !initialized || mmg_fluid==2)
    return false;
    
    const double f = 0.5*rho_am*lpp*lpp*mmg_d;
    const double mx = mmg_mx*f, my = mmg_my*f, Jz = mmg_Jz*f*lpp*lpp;
    const double xG = -xm;
    
    A(0,0) += mx;
    A(1,1) += my;
    A(5,5) += Jz + my*xG*xG;
    A(1,5) += -my*xG;
    A(5,1) += -my*xG;
    
    return true;
}

void ship::fluid_mask(double *w) const
{
    if((mmg || mmg_am) && mmg_fluid==0)
    w[0] = w[1] = w[5] = 0.0;
}

bool ship::in_flow() const
{
    return hull_flow!=0;
}

void ship::actuator_disks(vector<sixdof_actuator_disk> &d) const
{
    if(prop && psource==1 && (initialized || ck_restored))     // (a restart: the disk of the checkpoint)
    d.push_back(disk);
}

void ship::print(lexer *p)
{
    if(p->mpirank!=0 || p->count%p->X19!=0)
    return;
    
    if(!out.is_open())
    {
        char name[1000];
        snprintf(name,sizeof(name),"%s/REEF3D_ship_%i.dat",sixdof_output_dir(p),id);
        output_folder_of(name);
        if(reefckpt_open(out,name,p->I45))
        {
        out<<"time \t u [m/s] \t v [m/s] \t r [rad/s] \t psi [deg] \t Re \t C_F \t X_F [N] \t Y_cf [N] \t N_cf [Nm] \t K_roll [Nm] \t T_const [N]"
           <<" \t n [1/s] \t Va [m/s] \t J \t KT \t KQ \t T [N] \t Q [Nm]"
           <<" \t delta [deg] \t alpha_R [deg] \t U_R [m/s] \t F_N [N] \t X_R [N] \t Y_R [N] \t N_R [Nm]";
        
        if(mmg)
        out<<" \t X_H [N] \t Y_H [N] \t N_H [Nm] (midship)";
        
        if(mmg && mmg_fluid==2)
        out<<" \t N_Munk [Nm] (taken out)";
        
        if(!hull_rows.empty() || !am_rows.empty())
        out<<" \t h/T (mean) \t h/T (min) \t Y'v \t N'v \t N'r \t m'x \t m'y \t J'z";
        
        if(cur_field==1)
        out<<" \t U_c [m/s] \t V_c [m/s] (current at the CoG, inertial frame) \t dv_c/dx [1/s] (cross component along the hull)";
        
        out<<endl;
        }
    }
    
    out<<p->simtime<<" \t "<<ub<<" \t "<<vb<<" \t "<<rb_<<" \t "<<psi_c/DEG<<" \t "<<Re<<" \t "<<CF<<" \t "<<XF<<" \t "<<Ycf<<" \t "<<Ncf<<" \t "<<Kroll<<" \t "<<thrust
       <<" \t "<<nrps<<" \t "<<Va<<" \t "<<J<<" \t "<<KT<<" \t "<<KQ<<" \t "<<Tp<<" \t "<<Qp
       <<" \t "<<delta/DEG<<" \t "<<alphaR/DEG<<" \t "<<UR<<" \t "<<FN<<" \t "<<XR<<" \t "<<YR<<" \t "<<NR;
    
    if(mmg)
    out<<" \t "<<XH<<" \t "<<YH<<" \t "<<NH;
    
    if(mmg && mmg_fluid==2)
    out<<" \t "<<NM;
    
    if(!hull_rows.empty() || !am_rows.empty())
    out<<" \t "<<hTm<<" \t "<<hTmin<<" \t "<<mmgc[5]<<" \t "<<mmgc[11]<<" \t "<<mmgc[12]<<" \t "<<mmg_mx<<" \t "<<mmg_my<<" \t "<<mmg_Jz;
    
    if(cur_field==1)
    out<<" \t "<<Uf[0]<<" \t "<<Uf[1]<<" \t "<<kf;
    
    out<<endl;
}

// checkpoints (P 48, I 45): the rudder machine, the autopilot and zig-zag state, the unwrapped heading,
// the approach phase, the thickness of the actuator disk and the still water level in the body frame
// (both set at the first load from the position then), and the loads of the last evaluation with the
// actuator disk (the fluid source of the next stage uses them before the next evaluation)
void ship::ckpt_state(std::vector<double> &v) const
{
    for(double x : {delta,tlast,psi_c,psi_last,psi0,eint,double(zz_sign),zz_started?1.0:0.0,appr_done?1.0:0.0,thick,Xc,Yc,Nc,zw,
                    Va,J,KT,KQ,Tp,Qp,alphaR,UR,FN,XR,YR,NR,KR,XH,YH,NH,NM,ub,vb,wb,pb,qb,rb_,Re,CF,XF,Ycf,Ncf,Kroll,
                    disk.centre(0),disk.centre(1),disk.centre(2),disk.axis(0),disk.axis(1),disk.axis(2),
                    disk.R,disk.Rh,disk.thickness,disk.T,disk.Q,double(disk.sense)})
    v.push_back(x);
    
    // current_field 1: the current of the last time step, for its rate of change
    if(cur_field==1)
    for(double x : {Uf[0],Uf[1],kf,Cl[0],Cl[1],Cl[2],tCl,Dc[0],Dc[1],Dc[2]})
    v.push_back(x);
}

void ship::ckpt_restore(const std::vector<double> &v, size_t &k)
{
    if(k+55>v.size())
    {
        k = v.size();
        return;
    }
    delta=v[k++]; tlast=v[k++]; psi_c=v[k++]; psi_last=v[k++]; psi0=v[k++]; eint=v[k++];
    zz_sign=int(v[k++]); zz_started=v[k++]>0.5; appr_done=v[k++]>0.5; thick=v[k++];
    Xc=v[k++]; Yc=v[k++]; Nc=v[k++]; zw=v[k++];
    for(double *x : {&Va,&J,&KT,&KQ,&Tp,&Qp,&alphaR,&UR,&FN,&XR,&YR,&NR,&KR,&XH,&YH,&NH,&NM,&ub,&vb,&wb,&pb,&qb,&rb_,
                     &Re,&CF,&XF,&Ycf,&Ncf,&Kroll,&disk.centre(0),&disk.centre(1),&disk.centre(2),
                     &disk.axis(0),&disk.axis(1),&disk.axis(2),&disk.R,&disk.Rh,&disk.thickness,&disk.T,&disk.Q})
    *x = v[k++];
    disk.sense = int(v[k++]);
    
    if(cur_field==1 && k+10<=v.size())
    for(double *x : {&Uf[0],&Uf[1],&kf,&Cl[0],&Cl[1],&Cl[2],&tCl,&Dc[0],&Dc[1],&Dc[2]})
    *x = v[k++];
    
    ck_restored = true;
}
