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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include<sstream>
#include<vector>
#include<deque>
#include<algorithm>
#include<array>
#include<fstream>
#include"6DOF_obj_nhflow.h"
#include<array>
#include<vector>
#include"gradient.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"nhflow_fsf_hull.h"
#include"nhflow_hullbody.h"
#include"nhflow_thinbody.h"
#include"6DOF_prof.h"
#include"nhflow_bodyflux_fixed.h"

bool nhflow_cvbox_load(double &fx, double &fz, double &my, double &x0, double &z0);   // nhflow_cvbox.cpp (NHF_LOAD_BOX)
void nhflow_cvbox_load_noq(double &fz, double &my);                                     // the same without rho g int Q dt (=2)

// NHF_BL: the loads on the hull itself while the solver runs with its displacement body (nhflow_shipbl_apply.cpp)
int nhflow_shipbl_loads(const Eigen::Matrix3d&, const Eigen::Vector3d&, int&);
void nhflow_shipbl_loadtri(int, double*, double*, double*, double&);

void sixdof_obj_nhflow::hydrodynamic_forces_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL, bool finalize)
{
    sixdof_prof::scope ps_(sixdof_prof::forces);
	// forcecalc
    // X 13 2: the hull is the top of the water columns, the loads are the column integrals
    if(d->hull!=nullptr)
    {
    d->hull->forces(p,d,pgc,WL,this,finalize);
    return;
    }
    
    // X 15 8: the hull is a sharp thin body, the loads are the outer pressure on the blocked links
    // mesh refinement: every grid holds the hull, every blocked face counts on the finest grid at its centre
    // (and with placed patches, G 40 1, on the rank of that grid)
    if(d->hullbody!=nullptr && amr_grids_nhflow)
    {
    double F[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
    double S[3] = {0.0,0.0,0.0};
    
    amr_grids_nhflow([&](const nhflow_grid &g)
    {
        if(g.d->hullbody==nullptr)
        return;
        
        const std::function<bool(double,double)> keep = [&](double x, double y)
        {
            if(amr_owner_nhflow && !amr_owner_nhflow(x,y))
            return false;
            return amr_grid_nhflow(x,y).d==g.d;
        };
        
        g.d->hullbody->loads(g.p,g.d,*g.WL,&keep,F,S);
        S[1] += double(g.d->hullbody->thinbody()->nlower_local(g.p,keep));
        S[2] += g.d->hullbody->thinbody()->inner_volume_local(g.p,g.d,keep);
    });
    
    d->hullbody->finish_loads(p,d,pgc,F,finalize,S);
    return;
    }
    
    if(d->hullbody!=nullptr)
    {
    d->hullbody->forces(p,d,pgc,WL,finalize);
    return;
    }
    
    // porous body (X 16) always uses the STL integration: the (1-n) scaled envelope pressure
    // plus the volume drag from update_forcing_nhflow_porous()
    if(p->X60==1 || p->X16==1)
    force_calc_stl(p,d,pgc,WL,finalize);
    
    
    if(p->X60==2 && p->X16==0)
    {
    triangulation(p,d,pgc);
	reconstruct(p,d);
    force_calc_lsm(p,d,pgc,WL);
        
    deallocate(p,d,pgc);
    }
} 


void sixdof_obj_nhflow::force_calc_stl(lexer* p, fdm_nhf *d, ghostcell *pgc, slice &WL, bool finalize)
{
    // Pressure + viscous load on the wetted part of the STL surface.
    //
    // Each triangle is clipped against the local free surface z = wd + eta (Sutherland-Hodgman,
    // so vertices lying exactly on the surface are handled), the wetted polygon is fan-triangulated
    // and every sub-triangle is integrated with the 3-point edge-midpoint rule. That rule is exact
    // for quadratic integrands, so for a planar facet both the force (linear hydrostatic pressure)
    // and the moment (lever arm x pressure) are integrated exactly, independent of STL resolution.
    // Moment arms are the quadrature points, not the centroid of the unclipped triangle.
    
    double Fv_x,Fv_y,Fv_z;
    double Xe_p,Ye_p,Ze_p,Xe_v,Ye_v,Ze_v;
    double A;
    double vx[3],vy[3],vz[3];
    double px[4],py[4],pz[4];   // wetted polygon: a triangle clipped by a plane has at most 4 vertices
    
    A=0.0;
    Xe=Ye=Ze=Ke=Me=Ne=0.0;
    double Zh = 0.0, Mh = 0.0;  // hydrostatic part of Ze and Me alone (NHF_LOAD_BOX=2)

    // distributed loads (fluid_member): the hull forces binned along the member, this rank's part
    external_strips_zero();
    
    // porous body (X 16): the pressure acts on the solid fraction only.
    // -int_V (1-n) grad p dV = -(1-n_fb) oint p n dA  (divergence theorem, n_fb const inside)
    // -> buoyancy and Froude-Krylov load on the skeleton
    const double pfac = (p->X16==1) ? (1.0 - p->X16_n) : 1.0;
    Xe_p=Ye_p=Ze_p=Xe_v=Ye_v=Ze_v=0.0;
    
    // X 15 11: the pressure sampled in the water, one and two cells off the hull (X 42 cells, if given), and brought
    // to the hull with a parabola through the two samples with the normal pressure gradient of the wall,
    // dp/dn = -rho a_b.n. The cells cut by the hull and the cells of the body hold no pressure of the water. With one
    // sample and the gradient of the wall the heave added mass of a box grew with the sample distance (the
    // acceleration of the water falls off from the hull): 1.10, 1.13, 1.17, 1.22 of the displaced mass for 0.5, 1,
    // 1.5, 2 cells.
    // The parabola is taken at the depth of the centre of the cell that holds the hull point, s doff from the hull,
    // s = |FB| of that cell / doff (at most 1/2): the discrete momentum balance of the water acts with the pressure of
    // that cell on the closed part of its faces, not with the pressure at the hull. With p(x) = p_w + g x + c x^2,
    // g = -rho a_b.n, through p(doff) = p1 and p(2 doff) = p2:
    //    p(s doff) = (4 - s^2)/3 p1 - (1 - s^2)/3 p2 + (2/3 - s + s^2/3) rho doff a_b.n
    // The last term is the load -G a_b, G the mass of the water layer of thickness (2/3 - s + s^2/3) doff (kept in
    // Gdf_). At the hull (s = 0) the heave added mass of the 2D box of B 1 m, T 0.4 m in forced heave (dx 0.1 / 0.05 m,
    // the faces of the box on the cell faces, s = 1/2) was 1.10 / 1.04 of the displaced mass (Frank 0.975), now 1.00 /
    // 1.00; a semicircle R 0.5 m (KR 0.62, R/dx 5 / 10, limit 0.69): 0.743 / 0.716, now 0.696 / 0.693; the hemisphere
    // decay (R/dx 5): a33/M 0.50, now 0.45 (Hulme 0.43); the KCS in forced heave (dx 2 m): A33/(rho V) 1.13, now 1.06
    // (strip theory 0.96). Ship Hydrodynamics validation 54.
    // Where the cell of the hull point is a cut cell with its centre in the body, the depth is taken from the water side
    // of that cell (cell_depth_nhflow). The 2D box with its bottom 0.3 / 0.5 / 0.7 of a layer into a cell had A/m
    // 1.231 / 1.219 / 1.156 (Frank 1.033 / 1.082 / 1.138), now 1.114 / 1.129 / 1.135; on the cell faces 0.980 and 1.242
    // (0.970, 1.238). The semicircle (Frank 0.611) R/dx 5 / 10: 0.640 / 0.661 (were 0.687 / 0.686); the KCS 0.94 (strip
    // theory 0.96; was 1.05); the KVLCC2-like hull at dx 0.15 m, zero speed, 4.02 rad/s: A33/m 1.03 (strip theory 0.92;
    // was 1.09). Ship Hydrodynamics validation 58.
    // That depth made up for the pressure below a body in heave, too high by the wide pressure stencil of the faces. Beside a hull
    // in sway it left out the water between the hull and the centre of the cell: 0.41 to 0.64 of the added mass of a box of
    // 28 x 6.5 m (dx 3 and 1.5 m). With the history of the face velocities (nhflow_bodyflux::rc_carry, explicit step) the pressure
    // in the water is right in both, and the loads are taken at the hull, s = 0: the same box 0.84 to 0.92 in sway and 0.99 to
    // 1.03 in heave. The semi-implicit step (A 534) keeps the depth.
    // load_P: the loads of the pressure field load_P alone (added mass, 6DOF_obj_nhflow_addedmass.cpp)
    const bool frac = (p->X15==11);
    // the semi-implicit NHFLOW (A 510 11/12/13) samples the water level and the pressure at the sides of the hull from the
    // water side as well (ws): its columns covered by the body carry a water level of their own (the mass of the column
    // with the body in it) and in the cells of the body the pressure that holds the body velocity on the hull bottom
    // (nhflow_momentum_SI::fb_wcell); the two belong together below the keel but not at the sides of the hull, where
    // the interpolation mixed them with the water outside (floating box in waves: a mean surge force of 0.1 N against
    // 0.002 N of the explicit step, the box drifted with the waves)
    const bool ws = frac || p->A534==1;
    double Gl[6][6];
    double Cl[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};   // NHF_LOAD_COR
    
    // NHF_LOAD_D = d [m] (3 Dec 2026): the loads of the source hull from the water outside its band of sources. The band
    // (half width NHF_SRC_PSI around the hull) holds the sources, and with NHF_SRC_WALL the cells inside the hull surface
    // are held to the velocity of the hull: the pressure there is not that of the water at the hull (2D cylinder in forced
    // heave, Cases/forcing_tests/gen_osc2d.py: added mass 0.85 of the exact one with the sample at the hull, and noisy
    // with NHF_SRC_WALL). As X 15 11 does: the non-hydrostatic pressure at the distance d along the normal (d = the band
    // half width or more), the water level for the hydrostatic part and for the wetted surface above that point, and the
    // pressure brought to the hull with the normal gradient of the wall, dp/dn = -rho a_b.n: the load -G a_b, G = rho d
    // int N N^T dS the mass of the water layer between hull and sample points (Gdf_), a_b the acceleration of the hull
    // (prescribed degrees of freedom: from the velocities of the last two steps; free ones: the layer on both sides of the
    // equation of motion, 6DOF_obj_solve.cpp - used by the free runs of 3-4 Dec 2026, Cases/WIGLEY/wwave.py).
    // NHF_LOAD_PAR=1: two samples, at d and 2 d, and the parabola of X 15 11, p_wall = (4 p1 - p2)/3 + (2/3) rho d a_b.n.
    static const double ldist = getenv("NHF_LOAD_D")!=nullptr ? atof(getenv("NHF_LOAD_D")) : 0.0;
    static const bool lpar = getenv("NHF_LOAD_PAR")!=nullptr && atoi(getenv("NHF_LOAD_PAR"))==1;
    // NHF_LOAD_DN = c (5 Dec 2026): the distance is at least c cells in the direction of the normal, c (|n_x| dx + |n_y| dy +
    // |n_z| dz) at the point (sample_dist_nhflow), and d where that is less. Why: with the held cells in the projection
    // (NHF_SRC_WALL=4 and 5 with NHF_SRC_WALLU=3) the pressure of the first cell and a half in front of a wall that faces
    // a coarse grid direction is not that of the water (2D box in waves: first harmonic of F_x 0.50 of the exact one at
    // 0.8 dx, 0.89 at 2 dx; with the samples at 2 and 4 dx 0.93 of what the reflection gives, and the added mass and damping
    // of the 2D cylinder as with 0.8 dx; jobs 1849867, 1849873). Ship grids have the band at 0.8 dx but 1.4 dy and 2-3 dz.
    static const double ldn = getenv("NHF_LOAD_DN")!=nullptr ? atof(getenv("NHF_LOAD_DN")) : 0.0;
    const bool lsrc = (!frac && ldist>0.0 && load_P==nullptr && !amr_point_grid);
    layer_load_ = lsrc;

    // NHF_LOAD_HYB="a,b" (13 Dec 2026, with NHF_LOAD_D and NHF_LOAD_PAR): the reading at the hull surface (pressure and
    // water level at the hull, no layer) in the bow region, the parabola of NHF_LOAD_PAR elsewhere. Weight of the surface
    // reading w = 1 at x - x_CoG = a, 0 at x - x_CoG = b, linear between and held beyond. Why: Wigley III forced at
    // Fn 0.40 with the box budgets per section (NHF_CV, Betzy job 1891466): 80-100 % of the pitch damping that the
    // parabola misses is in the forward quarter (x_CoG - 2 to - 1 m), where the damping pressure falls off with the
    // distance from the hull and the surface pressure matches the box; midship and aft the surface over-reads and the
    // parabola matches. Offline, surface in the bow quarter and parabola elsewhere: b55 +7/+12/-4/-8 % of Journée
    // against -20/-20/-31/-37 % (Cases/WIGLEY/RESULTS_2026-12-13_sec40_probes.txt).
    static double hyba = 0.0, hybb = 0.0;
    static bool hyb = false, hyb_read = false;

    if(!hyb_read)
    {
        hyb_read = true;

        if(getenv("NHF_LOAD_HYB")!=nullptr)
        {
            const std::string s(getenv("NHF_LOAD_HYB"));
            const size_t c = s.find(',');

            if(c!=std::string::npos)
            {
                hyba = atof(s.substr(0,c).c_str());
                hybb = atof(s.substr(c+1).c_str());
                hyb = fabs(hybb - hyba)>1.0e-12;
            }

            if(p->mpirank==0)
            cout<<"NHF_LOAD_HYB: "<<(hyb ? "surface reading at x - x_CoG = " : "IGNORED (needs a,b with a != b) ")<<hyba<<", parabola from "<<hybb<<(getenv("NHF_LOAD_HYB_SYM")!=nullptr && atoi(getenv("NHF_LOAD_HYB_SYM"))==1 ? ", mirrored about x_CoG (NHF_LOAD_HYB_SYM)" : "")<<endl;
        }
    }

    // NHF_LOAD_HYB_T = T [s] (13 Dec 2026, with NHF_LOAD_HYB): the mean loads from the parabola, the oscillation from the
    // hybrid. D = (hybrid - parabola) of the pressure and the hydrostatic part, summed over the quadrature points where the
    // surface reading has weight; the loads are hybrid - trailing mean of D over T (the encounter period, or a multiple):
    // the periodic part of D at 1/T and its harmonics stays, its mean goes. Why: Wigley III Fn 0.40 (Betzy jobs 1892540,
    // 1895080): the hybrid gives the damping (b55 +5/+6/-5/-10 % of Journée, parabola -24 % at resonance) but adds 3.6 N
    // (+20 %) of calm-water drag and its own sinkage and trim, the surface reading at the bow being off in the mean. The
    // wetted surface is clipped at the hybrid level for both (the difference is of second order in the level difference);
    // the layer -G a_b is the hybrid one (no mean). Mean over [max(t0, t - T), t] from the first step on, so the loads start
    // as the parabola's and nothing jumps; updated once per step (finalize). Record REEF3D_6DOF_hybmean_<n>.dat.
    static const double hybt = getenv("NHF_LOAD_HYB_T")!=nullptr ? atof(getenv("NHF_LOAD_HYB_T")) : 0.0;
    const bool hybm = hyb && lsrc && lpar && hybt>0.0;

    // NHF_LOAD_HYB_SYM=1 (20 Dec 2026, with NHF_LOAD_HYB): the same weight mirrored about x_CoG, so the surface reading is
    // used at both ends and the reading is symmetric fore and aft. Why: Wigley III forced at zero speed (Cases/WIGLEY
    // oh00s500, op00s193, 19 Dec 2026): the one-sided hybrid gives b53' = -0.012 and b35' = -0.013 where symmetry asks
    // for 0, each single reading and the box give 0; at Fn 0.20 this is the excess of b53. Offline with the surface reading
    // in the bow and stern quarter (RESULTS_2026-12-19_oh20s500s.txt, _op20s500s.txt): b53' -0.087, b35' 0.086 without
    // NHF_LOAD_COR (Journee -0.089, 0.089), b33' 1.228 (1.254). At Fn 0.40 b55' is 17 % high; no gain in free waves.
    static const bool hybsym = getenv("NHF_LOAD_HYB_SYM")!=nullptr && atoi(getenv("NHF_LOAD_HYB_SYM"))==1;

    // NHF_LOAD_COR=1 (14 Dec 2026, with NHF_LOAD_D): the layer of NHF_LOAD_D carries the normal pressure gradient of a slip
    // wall in full, dp/dn = -rho [a_b.n + 2 (Omega x u_r).n - kappa u_r^2], not only its acceleration part: the Coriolis term
    // with the angular velocity Omega of the hull and the water velocity relative to it, u_r = (NHF_SRC, 0, 0) - v_b(point),
    // tangential part. Load -rho gl int 2 (Omega x u_r).n N dS (gl the layer thickness of the point, 2/3 d with NHF_LOAD_PAR,
    // times 1 - w with NHF_LOAD_HYB). Why: Wigley III forced pitch at Fn 0.40, b35' 25-45 % of Journee with every reading,
    // the box budget right (+3 to +14 %); the missing part ~ 2 U G33 (Cases/WIGLEY/lin400h.py, 14 Dec 2026). In heave the
    // term is 0; in pitch it acts on b35 (and on b55 only through int n_z N5, about 0 for a hull symmetric fore and aft).
    // The curvature term (steady to first order) is left out.
    static const bool lcor = getenv("NHF_LOAD_COR")!=nullptr && atoi(getenv("NHF_LOAD_COR"))==1;
    static const double ucor = getenv("NHF_SRC")!=nullptr ? atof(getenv("NHF_SRC")) : 0.0;
    const bool cor = lcor && lsrc;
    double hd[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    auto hyb_w = [&](double x) -> double
    {
        if(!(hyb && lsrc && lpar))
        return 0.0;

        const double w = MAX(0.0, MIN(1.0, (x - c_(0) - hybb)/(hyba - hybb)));

        if(!hybsym)
        return w;

        return MAX(w, MAX(0.0, MIN(1.0, (c_(0) - x - hybb)/(hyba - hybb))));
    };
    
    // NHF_LOAD_PROBE="d1,d2,..." (metres, at most 8; 3 Dec 2026): the loads of the non-hydrostatic pressure taken at these
    // distances from the hull along its normal, beside the loads of the run (X 42), to REEF3D_6DOF_probe_<n>.dat:
    // F_x, F_z, M_y (r_z F_x - r_x F_z about the origin of the body) per distance, first of the non-hydrostatic pressure
    // at the sample point, then of the hydrostatic pressure of the water level above the sample point (at the hull the
    // level is that of the columns the hull covers, off the hull that of the water at its side); then rho int n_z^2 dS,
    // rho int n_z N_5 dS, rho int N_5^2 dS of the wet hull (N_5 = r_z n_x - r_x n_z): times the distance the mass of the
    // water layer between hull and sample points. The source hull has its sources in a band around the hull: the
    // pressure of the water outside is found at the outer edge of the band, not at the hull. No effect on the run.
    static std::vector<double> probe;
    static bool probe_read = false;
    
    if(!probe_read)
    {
        probe_read = true;
        
        if(getenv("NHF_LOAD_PROBE")!=nullptr)
        {
            std::stringstream ss(getenv("NHF_LOAD_PROBE"));
            std::string tok;
            
            while(std::getline(ss,tok,',') && probe.size()<8)
            if(!tok.empty())
            probe.push_back(atof(tok.c_str()));
        }
    }
    
    const int nprobe = (load_P==nullptr && !frac) ? int(probe.size()) : 0;
    double prl[51];
    
    // NHF_LOAD_FLUX=1 (10 Dec 2026, test hook, needs NHF_LOAD_PROBE): the normal velocity of the water at the probe
    // distances, u.n of the cell-centred velocity at the sample point, integrated over the wet hull as int u.n dS,
    // int u.n n_z dS, int u.n N_5 dS (N_5 = r_z n_x - r_x n_z about the origin of the body), to
    // REEF3D_6DOF_flux_<n>.dat. The rigid hull has u.n = w_b n_z + q N_5 (heave velocity w_b, pitch rate q about y in tank
    // axes), so the last two against (G33 w_b + G35 q)/rho and (G35 w_b + G55 q)/rho of the probe file say how much of the
    // hull motion reaches the water outside the band (Wigley forced pitch: is the damping low because the band passes on
    // too little of the motion?). No effect on the run.
    static const bool lflux = getenv("NHF_LOAD_FLUX")!=nullptr && atoi(getenv("NHF_LOAD_FLUX"))==1;
    const int nflux = lflux ? nprobe : 0;
    double fxl[24];
    
    for(int qa=0; qa<24; ++qa)
    fxl[qa] = 0.0;
    
    // NHF_LOAD_BINS="n,x0,x1" (test hook, 5 Dec 2026; at most 40 bins): the vertical force of the run's own loads split
    // into n sections of equal length between the tank positions x0 and x1 [m], to REEF3D_6DOF_bins_<n>.dat: per
    // section first the force of the non-hydrostatic pressure, then that of the hydrostatic pressure. Where along the
    // hull a load comes from (the release of the free 5512 with NHF_SRC_WALL=5). No effect on the run.
    static int nbin = 0;
    static double binx0 = 0.0, binx1 = 1.0;
    static bool bin_read = false;
    
    if(!bin_read)
    {
        bin_read = true;
        
        if(getenv("NHF_LOAD_BINS")!=nullptr)
        {
            double v[3] = {0.0,0.0,1.0};
            std::stringstream ss(getenv("NHF_LOAD_BINS"));
            std::string tok;
            int nt = 0;
            
            while(std::getline(ss,tok,',') && nt<3)
            v[nt++] = atof(tok.c_str());
            
            if(nt==3 && v[2]>v[1])
            {
                nbin = MAX(0,MIN(40,int(v[0])));
                binx0 = v[1];
                binx1 = v[2];
            }
        }
    }
    
    const int nb = (load_P==nullptr && !frac) ? nbin : 0;
    double binl[80];
    
    for(int qa=0; qa<80; ++qa)
    binl[qa] = 0.0;
    
    // 12 Dec 2026: with NHF_LOAD_PROBE as well, the vertical force of the full pressure (non-hydrostatic + hydrostatic of
    // the level above the sample) at every probe distance per section, after the columns above (probe by probe, sections
    // inside): where along the hull the reading at a distance loses the damping the box budgets of NHF_CV sections hold.
    double binp[320];
    
    for(int qa=0; qa<320; ++qa)
    binp[qa] = 0.0;
    
    // NHF_LOAD_MASK=1 (5 Dec 2026, off by default): the non-hydrostatic pressure of the loads interpolated from the nodes of
    // the water only. With the slip wall inside the projection (NHF_SRC_WALL=5) the cells inside the hull are closed
    // (d->MBETA < 0.5) and a node between two closed cells holds no pressure of the water. The eight-point interpolation of
    // a sample less than about a cell from the hull takes such nodes in: on the free DTMB 5512 the loads at the hull
    // surface answered a heave acceleration with the wrong sign and the hull went unstable at its release, at 0.8 / 1.6
    // cells there was no answer for ten steps, at two cells the right one (Betzy jobs 1850092, 1850101; the Wigley hull
    // with its steep sides did not show it). A node counts if the cell below or the cell above it is open; the others
    // are dropped and the weights scaled. No node left: the plain interpolation. Curvilinear grids: plain.
    static const int lmask = getenv("NHF_LOAD_MASK")!=nullptr ? atoi(getenv("NHF_LOAD_MASK")) : 0;
    
    auto psample = [&](lexer *p, fdm_nhf *d, slice &WLs, double *f, double xp, double yp, double zp) -> double
    {
        if(lmask==0 || d->MBETA==nullptr || p->geo_curv==1)
        return p->ccipol7V(f, WLs, d->bed, xp, yp, zp);
        
        int i = p->posf_i(xp);
        int j = p->posf_j(yp);
        int k = p->posc_sig(i,j,xp,yp,zp);
        
        if(zp >= p->ccslipol4(WLs,xp,yp) + p->ccslipol4(d->bed,xp,yp) || k>p->knoz)
        return 0.0;
        
        double wa = (p->XP[IP1]-xp)/p->DXP[IP];
        double wb = (p->YP[JP1]-yp)/p->DYP[JP];
        double Z1,Z2;
        
        if(p->j_dir==0)
        {
            j = 0;
            Z1 = ((p->ZSN[FIp1JK] - p->ZSN[FIJK])/p->DXP[IP])*(xp - p->XP[IP]) + p->ZSN[FIJK];
            Z2 = ((p->ZSN[FIp1JKp1] - p->ZSN[FIJKp1])/p->DXP[IP])*(xp - p->XP[IP]) + p->ZSN[FIJKp1];
        }
        
        else
        {
            Z1 = ((p->ZSN[FIp1JK] - p->ZSN[FIJK])/p->DXP[IP])*(xp - p->XP[IP])
               + ((p->ZSN[FIJp1K] - p->ZSN[FIJK])/p->DYP[JP])*(yp - p->YP[JP]) + p->ZSN[FIJK];
            Z2 = ((p->ZSN[FIp1JKp1] - p->ZSN[FIJKp1])/p->DXP[IP])*(xp - p->XP[IP])
               + ((p->ZSN[FIJp1Kp1] - p->ZSN[FIJKp1])/p->DYP[JP])*(yp - p->YP[JP]) + p->ZSN[FIJKp1];
        }
        
        double wc = (Z2-zp)/(Z2-Z1);
        
        wa = MAX(0.0,MIN(1.0,wa));
        wb = p->j_dir==0 ? 1.0 : MAX(0.0,MIN(1.0,wb));
        wc = MAX(0.0,MIN(1.0,wc));
        
        double sum = 0.0, wsum = 0.0, plain = 0.0;
        
        for(int di=0; di<2; ++di)
        for(int dj=0; dj<(p->j_dir==0 ? 1 : 2); ++dj)
        for(int dk=0; dk<2; ++dk)
        {
            const int ic = i+di, jc = j+dj, kn = k+dk;
            const double w = (di==0 ? wa : 1.0-wa)*(dj==0 ? wb : 1.0-wb)*(dk==0 ? wc : 1.0-wc);
            const double fv = f[(ic-p->imin)*p->jmax*p->kmaxF + (jc-p->jmin)*p->kmaxF + kn-p->kmin];
            const int klo = MAX(kn-1,0), khi = MIN(kn,p->knoz-1);
            const bool open = d->MBETA[(ic-p->imin)*p->jmax*p->kmax + (jc-p->jmin)*p->kmax + klo-p->kmin]>=0.5
                           || d->MBETA[(ic-p->imin)*p->jmax*p->kmax + (jc-p->jmin)*p->kmax + khi-p->kmin]>=0.5;
            
            plain += w*fv;
            
            if(open)
            {
                sum += w*fv;
                wsum += w;
            }
        }
        
        return wsum>1.0e-6 ? sum/wsum : plain;
    };
    
    for(int qa=0; qa<51; ++qa)
    prl[qa] = 0.0;
    
    for(int qa=0; qa<6; ++qa)
    for(int qb=0; qb<6; ++qb)
    Gl[qa][qb] = 0.0;
    
    // Set new time
    // the loads of the last stage belong to the end of the step (simtime is advanced after it)
    curr_time = finalize ? p->simtime + p->dt : p->simtime;
    
    // NHF_BL: the solver runs with the displacement body of the hull, the loads act on the hull itself: its kept
    // triangles (after the bl_ts triangles before the hull), the pressure taken bloff along the normal, at the body
    int bl_ts = tricount;
    const int bl_n = (n6DOF==0) ? nhflow_shipbl_loads(R_,c_,bl_ts) : 0;
    const int ntri = bl_n>0 ? bl_ts+bl_n : tricount;
    
    // Triangles longer than two cells are halved at their longest edge until they are not (the smallest cells of each
    // direction, the same on all ranks, vertically the smaller of the two; at least 0.5 % of the size of the hull). A
    // triangle belongs to the rank of its centroid and is integrated with the fields there: the quadrature points of a long
    // one (X 185 0 with an STL of few triangles, 30 m along the side of a barge) lay far beyond the halo, where the
    // interpolation is held at the edge of the subdomain, and the loads depended on the partition (barge in a lock chamber,
    // 2 ranks against 1: 1 % along, 5 % across the ship). Three points on 30 m do not see the pressure on the hull either:
    // the transverse force was off by a quarter. The triangles of the remeshing (X 185 4, default) are shorter on grids
    // of one cell size and are not touched.
    if(dtri_[0]<0.0)
    {
        double hx = 1.0e20, hy = 1.0e20;
        
        if(p->geo_curv==1)
        hx = hy = p->DXM;
        
        else
        {
        ILOOP
        hx = MIN(hx,p->DXN[IP]);
        
        JLOOP
        hy = MIN(hy,p->DYN[JP]);
        }
        
        double Astl = 0.0;
        for(int n=0; n<tricount; ++n)
        {
            const double ax = tri_x[n][1]-tri_x[n][0], ay = tri_y[n][1]-tri_y[n][0], az = tri_z[n][1]-tri_z[n][0];
            const double bx = tri_x[n][2]-tri_x[n][0], by = tri_y[n][2]-tri_y[n][0], bz = tri_z[n][2]-tri_z[n][0];
            Astl += 0.5*sqrt(pow(ay*bz-az*by,2.0) + pow(az*bx-ax*bz,2.0) + pow(ax*by-ay*bx,2.0));
        }
        
        hx = MAX(amr_hfac*pgc->globalmin(hx), 0.005*sqrt(Astl));
        hy = MAX(amr_hfac*pgc->globalmin(hy), 0.005*sqrt(Astl));
        
        dtri_[0] = 1.0/hx;
        dtri_[1] = p->j_dir==1 ? 1.0/hy : 0.0;       // 2D: the width of the STL does not count
        dtri_[2] = 1.0/(p->j_dir==1 ? MIN(hx,hy) : hx);
    }
    
    const double Lmax = 2.0;
    std::vector<std::array<double,9>> part;
    
    // the columns inside a fixed solid (open faces, nhflow_forcing_open.cpp) hold no water and no pressure, and the samples two
    // cells off the hull reach them where the gap is narrow: for the loads they take the values of the water next to them
    nhflow_bodyflux::fixed_fill fill(p,d,WL,load_P!=nullptr ? load_P : d->P,load_P==nullptr);
    
    loads_halo(p,d,pgc,WL);
    
    for(int n=0; n<ntri; ++n)
    {
    double bloff = 0.0;
    part.clear();
    
    if(n<bl_ts)
    part.push_back({tri_x[n][0],tri_y[n][0],tri_z[n][0], tri_x[n][1],tri_y[n][1],tri_z[n][1], tri_x[n][2],tri_y[n][2],tri_z[n][2]});
    
    else
    {
    nhflow_shipbl_loadtri(n-bl_ts,vx,vy,vz,bloff);
    part.push_back({vx[0],vy[0],vz[0], vx[1],vy[1],vz[1], vx[2],vy[2],vz[2]});
    }
    
    while(!part.empty())
    {     
        const std::array<double,9> T = part.back();
        part.pop_back();
        
        double lm=0.0;
        int qm=0;
        for(int q=0; q<3; ++q)
        {
            const int r = 3*((q+1)%3);
            const double l = sqrt(pow(dtri_[0]*(T[r]-T[3*q]),2.0) + pow(dtri_[1]*(T[r+1]-T[3*q+1]),2.0) + pow(dtri_[2]*(T[r+2]-T[3*q+2]),2.0));
            
            if(l>lm)
            {
            lm = l;
            qm = q;
            }
        }
        
        if(lm>Lmax)
        {
            // no part of it on this rank
            if(!amr_owner_nhflow && p->geo_curv==0)
            if(MAX(T[0],MAX(T[3],T[6]))<p->originx || MIN(T[0],MIN(T[3],T[6]))>p->endx
            || (p->j_dir==1 && (MAX(T[1],MAX(T[4],T[7]))<p->originy || MIN(T[1],MIN(T[4],T[7]))>p->endy)))
            continue;
            
            // the edge qm - qr halved, the orientation kept
            const int qr = (qm+1)%3;
            std::array<double,9> T1 = T, T2 = T;
            
            for(int c=0; c<3; ++c)
            T1[3*qr+c] = T2[3*qm+c] = 0.5*(T[3*qm+c] + T[3*qr+c]);
            
            part.push_back(T2);
            part.push_back(T1);
            continue;
        }
        
        for(int q=0; q<3; ++q)
        {
            vx[q] = T[3*q];
            vy[q] = T[3*q+1];
            vz[q] = T[3*q+2];
        }
        
		// Center of triangle
		const double xc = (vx[0] + vx[1] + vx[2])/3.0;
		const double yc = (vy[0] + vy[1] + vy[2])/3.0;
        
        // Ownership by the triangle centroid.
        // NHFLOW is decomposed in x and y only, and originz/endz are the bounds of the (sigma)
        // mesh, not physical heights -> no z test. In 2D the STL may be wider than the one-cell
        // strip -> no y test either (same convention as ray_cast_z and band_distance).
        if(amr_owner_nhflow)
        {
            if(!amr_owner_nhflow(xc,yc))
            continue;
        }
        else if(p->geo_curv==1)
        {
            // curvilinear grid (G 50): the rank of the cell that holds the centroid (grid_locate.cpp)
            int ci,cj;
            if(!p->geo_cell(xc,yc,ci,cj))
            continue;
        }
        else
        {
        if(!(xc >= p->originx && xc < p->endx))
        continue;
        
        if(p->j_dir==1 && !(yc >= p->originy && yc < p->endy))
        continue;
        }
        
        // mesh refinement (nhflow_amr): the triangle is sampled on the finest grid at its centroid
        lexer *pl = p;
        fdm_nhf *dl = d;
        slice *WLl = &WL;
        double dsm = DSM;
        if(amr_grid_nhflow)
        {
            nhflow_grid g = amr_grid_nhflow(xc,yc);
            pl = g.p;
            dl = g.d;
            WLl = g.WL;
            dsm = (g.hr>0.0) ? DSM*g.hr : DSM*pl->DXM/p->DXM;
        }
        lexer *plc = pl;
        fdm_nhf *dlc = dl;
        slice *WLc = WLl;
        
        // Normal vector (pointing outwards)
        double nx = (vy[1] - vy[0])*(vz[2] - vz[0]) - (vy[2] - vy[0])*(vz[1] - vz[0]);
        double ny = (vx[2] - vx[0])*(vz[1] - vz[0]) - (vx[1] - vx[0])*(vz[2] - vz[0]); 
        double nz = (vx[1] - vx[0])*(vy[2] - vy[0]) - (vx[2] - vx[0])*(vy[1] - vy[0]);
        const double norm = sqrt(nx*nx + ny*ny + nz*nz);
        
        if(norm<1.0e-20)
        continue;
        
        nx /= norm;
        ny /= norm;
        nz /= norm;
        
        // 2D: the y-normal end caps carry no load
        if(p->j_dir==0)
        {
            if(fabs(ny)>0.9)
            continue;
            
            ny = 0.0;
        }
        
        // X 15 11: the water level at the hull from the water side, as the pressure: at one and two cells off the hull
        // along the horizontal part of the normal, (4 eta1 - eta2)/3. At the hull itself the interpolation takes in
        // the level of the columns covered by the body, the surface extended from all around the body, which at a
        // side of the hull in waves is not the level of the water at that side. Below the keel (vertical normal)
        // it is the level of the column.
        // paronly: without the surface reading of NHF_LOAD_HYB (NHF_LOAD_HYB_T)
        auto eta_hull = [&](double x, double y, double z, bool paronly = false)
        {
            if(lsrc)
            {
                const double off = (ldn>0.0 ? MAX(ldist, ldn*sample_dist_nhflow(pl,*WLl,x,y,z,nx,ny,nz)/(pl->X42>0.0 ? pl->X42 : 1.0)) : ldist) + bloff;
                const double e1 = pl->ccslipol4(dl->eta,x + nx*off,y + ny*off);
                const double ep = lpar ? (4.0*e1 - pl->ccslipol4(dl->eta,x + 2.0*nx*off,y + 2.0*ny*off))/3.0 : e1;
                const double wh = paronly ? 0.0 : hyb_w(x);

                return wh>0.0 ? wh*pl->ccslipol4(dl->eta,x + nx*bloff,y + ny*bloff) + (1.0 - wh)*ep : ep;
            }

            if(!ws)
            return pl->ccslipol4(dl->eta,x,y);
            
            const double off = sample_dist_nhflow(pl,*WLl,x,y,z,nx,ny,nz);
            
            return (4.0*pl->ccslipol4(dl->eta,x + nx*off,y + ny*off) - pl->ccslipol4(dl->eta,x + 2.0*nx*off,y + 2.0*ny*off))/3.0;
        };
        
        const double fsf_z = p->wd + eta_hull(xc,yc,(vz[0] + vz[1] + vz[2])/3.0);
        
        // Clip the triangle to the wetted side z <= fsf_z
        int np=0;
        for(int q=0; q<3; ++q)
        {
            const int r = (q+1)%3;
            const bool in_q = (vz[q] <= fsf_z);
            const bool in_r = (vz[r] <= fsf_z);
            
            if(in_q)
            {
                px[np] = vx[q];
                py[np] = vy[q];
                pz[np] = vz[q];
                ++np;
            }
            
            if(in_q != in_r)   // edge crosses the surface; vz[r]!=vz[q] is guaranteed here
            {
                const double t = (fsf_z - vz[q])/(vz[r] - vz[q]);
                px[np] = vx[q] + t*(vx[r] - vx[q]);
                py[np] = vy[q] + t*(vy[r] - vy[q]);
                pz[np] = vz[q] + t*(vz[r] - vz[q]);
                ++np;
            }
        }
        
        if(np<3)
        continue;
        
        // Fan triangulation of the wetted polygon
        for(int s=1; s<np-1; ++s)
        {
            const double ax = px[0],   ay = py[0],   az = pz[0];
            const double bx = px[s],   by = py[s],   bz = pz[s];
            const double cx = px[s+1], cy = py[s+1], cz = pz[s+1];
            
            const double crx = (by - ay)*(cz - az) - (cy - ay)*(bz - az);
            const double cry = (cx - ax)*(bz - az) - (bx - ax)*(cz - az);
            const double crz = (bx - ax)*(cy - ay) - (cx - ax)*(by - ay);
            const double A_sub = 0.5*sqrt(crx*crx + cry*cry + crz*crz);
            
            if(A_sub<1.0e-30)
            continue;
            
            // Pressure: 3-point edge-midpoint rule
            const double mx[3] = {0.5*(ax + bx), 0.5*(bx + cx), 0.5*(cx + ax)};
            const double my[3] = {0.5*(ay + by), 0.5*(by + cy), 0.5*(cy + ay)};
            const double mz[3] = {0.5*(az + bz), 0.5*(bz + cz), 0.5*(cz + az)};
            double pq[3];       // pfac p at the quadrature points, for the strips
            
            // multi-block grid: every quadrature point on the grid of this rank that holds it (amr_point_nhflow)
            if(amr_point_grid)
            {
            for(int q=0; q<3; ++q)
            {
                const double sx = mx[q] + (p->X42*dsm + bloff)*nx, sy = my[q] + (p->X42*dsm + bloff)*ny;
                amr_point_nhflow(p,sx,sy,plc,dlc,WLc,pl,dl,WLl);
                
                const double pval = pl->ccipol7V(dl->P, *WLl, dl->bed, sx, sy, mz[q] + (p->X42*dsm + bloff)*nz);
                const double hsp = MAX(0.0, (p->wd + pl->ccslipol4(dl->eta,mx[q],my[q]) - mz[q])*p->W1*fabs(p->W22));
                
                const double w  = A_sub/3.0;
                pq[q] = pfac*(pval + hsp);
                const double fx = -pfac*(pval + hsp)*w*nx;
                const double fy = -pfac*(pval + hsp)*w*ny;
                const double fz = -pfac*(pval + hsp)*w*nz;
                
                const double rx = mx[q] - c_(0);
                const double ry = my[q] - c_(1);
                const double rz = mz[q] - c_(2);
                
                Xe += fx;
                Ye += fy;
                Ze += fz;
                Ke += ry*fz - rz*fy;
                Me += rz*fx - rx*fz;
                Ne += rx*fy - ry*fx;
                Zh += -pfac*hsp*w*nz;
                Mh += -pfac*hsp*w*(rz*nx - rx*nz);

                Xe_p += fx;
                Ye_p += fy;
                Ze_p += fz;
            }
            pl = plc;
            dl = dlc;
            WLl = WLc;
            }
            
            else
            for(int q=0; q<3; ++q)
            {
                // non-hydrostatic pressure, optionally sampled X42 mean cell sizes off the wall
                // source hull (NHF_LOAD_D) before the semi-implicit step: its samples are those of NHF_LOAD_D
                const double ldq = (lsrc && ldn>0.0) ? MAX(ldist, ldn*sample_dist_nhflow(pl,*WLl,mx[q],my[q],mz[q],nx,ny,nz)/(pl->X42>0.0 ? pl->X42 : 1.0)) : ldist;
                const double doff = frac ? sample_dist_nhflow(pl,*WLl,mx[q],my[q],mz[q],nx,ny,nz)
                                  : (lsrc ? ldq + bloff : (ws ? sample_dist_nhflow(pl,*WLl,mx[q],my[q],mz[q],nx,ny,nz) : p->X42*dsm + bloff));
                const bool two = frac || (lsrc ? lpar : ws);

                double pval = psample(pl, dl, *WLl, load_P!=nullptr ? load_P : dl->P, mx[q] + nx*doff, 
                                                                    my[q] + ny*doff, 
                                                                    mz[q] + nz*doff);
                
                // X 15 11 (and the semi-implicit step, NHF_LOAD_PAR): second sample at twice the distance, p_wall = (4 p1 - p2)/3
                // - (2/3) doff dp/dn; X 15 11 at the depth s doff of the centre of the cell of the hull point (above)
                double sq = 0.0;

                if(two)
                {
                const double p2 = psample(pl, dl, *WLl, load_P!=nullptr ? load_P : dl->P, mx[q] + 2.0*nx*doff,
                                                    my[q] + 2.0*ny*doff, 
                                                                    mz[q] + 2.0*nz*doff);
                
                if(frac)
                {
                sq = p->A534==1 ? cell_depth_nhflow(pl,dl,*WLl,mx[q],my[q],mz[q],nx,ny,nz,doff) : 0.0;
                pval = ((4.0 - sq*sq)*pval - (1.0 - sq*sq)*p2)/3.0;
                }
                
                else
                pval = (4.0*pval - p2)/3.0;
                }

                // NHF_LOAD_HYB: the surface pressure in the bow region
                const double whq = lsrc ? hyb_w(mx[q]) : 0.0;
                const double pval_par = pval;

                if(whq>0.0)
                pval = whq*psample(pl, dl, *WLl, dl->P, mx[q] + nx*bloff, my[q] + ny*bloff, mz[q] + nz*bloff) + (1.0 - whq)*pval;
                // hydrostatic pressure at the quadrature point
                const double hsp = load_P!=nullptr ? 0.0 : MAX(0.0, (p->wd + eta_hull(mx[q],my[q],mz[q]) - mz[q])*p->W1*fabs(p->W22));

                // NHF_LOAD_HYB_T: hybrid - parabola at this point
                if(hybm && whq>0.0)
                {
                    const double hsp_par = MAX(0.0, (p->wd + eta_hull(mx[q],my[q],mz[q],true) - mz[q])*p->W1*fabs(p->W22));
                    const double dp = -pfac*((pval + hsp) - (pval_par + hsp_par))*(A_sub/3.0);
                    const double rdx = mx[q] - c_(0), rdy = my[q] - c_(1), rdz = mz[q] - c_(2);

                    hd[0] += dp*nx;
                    hd[1] += dp*ny;
                    hd[2] += dp*nz;
                    hd[3] += dp*(rdy*nz - rdz*ny);
                    hd[4] += dp*(rdz*nx - rdx*nz);
                    hd[5] += dp*(rdx*ny - rdy*nx);
                }

                if(nprobe>0)
                {
                    const double rxq = mx[q] - c_(0), rzq = mz[q] - c_(2);
                    const double wq = pfac*A_sub/3.0;
                    const double N5 = rzq*nx - rxq*nz;
                    
                    for(int m=0; m<nprobe; ++m)
                    {
                        const double dm = probe[m] + bloff;
                        const double pm = psample(pl, dl, *WLl, dl->P, mx[q] + nx*dm, my[q] + ny*dm, mz[q] + nz*dm);
                        
                        const double hm = MAX(0.0, (p->wd + pl->ccslipol4(dl->eta, mx[q] + nx*dm, my[q] + ny*dm) - mz[q])*p->W1*fabs(p->W22));
                        
                        prl[6*m]   -= pm*wq*nx;
                        prl[6*m+1] -= pm*wq*nz;
                        prl[6*m+2] -= pm*wq*N5;
                        prl[6*m+3] -= hm*wq*nx;
                        prl[6*m+4] -= hm*wq*nz;
                        prl[6*m+5] -= hm*wq*N5;
                        
                        if(nb>0)
                        {
                            const int ibp = MAX(0,MIN(nb-1,int(double(nb)*(mx[q]-binx0)/(binx1-binx0))));
                            binp[m*nb + ibp] -= (pm + hm)*wq*nz;
                        }
                        
                        if(nflux>0)
                        {
                            const double xs = mx[q] + nx*dm, ys = my[q] + ny*dm, zs = mz[q] + nz*dm;
                            const double un = nx*pl->ccipol4V(dl->U, *WLl, dl->bed, xs, ys, zs)
                                            + ny*pl->ccipol4V(dl->V, *WLl, dl->bed, xs, ys, zs)
                                            + nz*pl->ccipol4V(dl->W, *WLl, dl->bed, xs, ys, zs);
                            fxl[3*m]   += un*wq;
                            fxl[3*m+1] += un*wq*nz;
                            fxl[3*m+2] += un*wq*N5;
                        }
                    }
                    
                    prl[48] += p->W1*wq*nz*nz;
                    prl[49] += p->W1*wq*nz*N5;
                    prl[50] += p->W1*wq*N5*N5;
                }
                
                if(frac || lsrc)
                {
                    const double rgx = mx[q] - c_(0), rgy = my[q] - c_(1), rgz = mz[q] - c_(2);
                    const double N[6] = {nx, ny, nz, rgy*nz - rgz*ny, rgz*nx - rgx*nz, rgx*ny - rgy*nx};
                    const double gl = (1.0 - whq)*(lpar ? 2.0/3.0 : 1.0)*ldq;

                    // X 15 11: the product in the order of hans_dev (bitwise the same loads)
                    for(int qa=0; qa<6; ++qa)
                    for(int qb=0; qb<6; ++qb)
                    Gl[qa][qb] += frac ? p->W1*(2.0/3.0 - sq + sq*sq/3.0)*doff*(A_sub/3.0)*N[qa]*N[qb]
                                       : p->W1*gl*(A_sub/3.0)*N[qa]*N[qb];

                    // NHF_LOAD_COR: 2 (Omega x u_r).n at the point
                    if(cor && !frac)
                    {
                        const double vbx = u_fb(0) + u_fb(4)*rgz - u_fb(5)*rgy;
                        const double vby = u_fb(1) + u_fb(5)*rgx - u_fb(3)*rgz;
                        const double vbz = u_fb(2) + u_fb(3)*rgy - u_fb(4)*rgx;
                        double urx = ucor - vbx, ury = -vby, urz = -vbz;
                        const double un = urx*nx + ury*ny + urz*nz;
                        urx -= un*nx;
                        ury -= un*ny;
                        urz -= un*nz;
                        const double cn = 2.0*((u_fb(4)*urz - u_fb(5)*ury)*nx + (u_fb(5)*urx - u_fb(3)*urz)*ny + (u_fb(3)*ury - u_fb(4)*urx)*nz);

                        for(int qa=0; qa<6; ++qa)
                        Cl[qa] += p->W1*gl*(A_sub/3.0)*cn*N[qa];
                    }
                }
                
                const double w  = A_sub/3.0;
                pq[q] = pfac*(pval + hsp);
                
                if(nb>0)
                {
                    const int ib = MAX(0,MIN(nb-1,int(double(nb)*(mx[q]-binx0)/(binx1-binx0))));
                    binl[ib]    -= pfac*pval*w*nz;
                    binl[nb+ib] -= pfac*hsp*w*nz;
                }
                
                const double fx = -pfac*(pval + hsp)*w*nx;
                const double fy = -pfac*(pval + hsp)*w*ny;
                const double fz = -pfac*(pval + hsp)*w*nz;
                
                const double rx = mx[q] - c_(0);
                const double ry = my[q] - c_(1);
                const double rz = mz[q] - c_(2);
                
                Xe += fx;
                Ye += fy;
                Ze += fz;
                Ke += ry*fz - rz*fy;
                Me += rz*fx - rx*fz;
                Ne += rx*fy - ry*fx;
                Zh += -pfac*hsp*w*nz;
                Mh += -pfac*hsp*w*(rz*nx - rx*nz);

                Xe_p += fx;
                Ye_p += fy;
                Ze_p += fz;
            }

            if(external_strips_on())
            {
                const double ta[3] = {ax,ay,az}, tb[3] = {bx,by,bz}, tc[3] = {cx,cy,cz};
                external_strips_tri(ta,tb,tc,pq,nx,ny,nz);
            }
            
            A += A_sub;
            
            // Viscous forces at the sub-triangle centroid
            // (not for a porous body: the envelope is not a wall, the volume drag replaces it)
            if(p->X16==1 || load_P!=nullptr)
            continue;
            
            const double gx = (ax + bx + cx)/3.0;
            const double gy = (ay + by + cy)/3.0;
            const double gz = (az + bz + cz)/3.0;
            
            hydrodynamic_viscous_forces_nhflow(pl, dl, pgc, *WLl, Fv_x, Fv_y, Fv_z, A_sub, gx, gy, gz, nx, ny, nz);
            
            Xe += Fv_x;
            Ye += Fv_y;
            Ze += Fv_z;
            external_strips_add(gx,gy,gz,Fv_x,Fv_y,Fv_z);
            Ke += (gy - c_(1))*Fv_z - (gz - c_(2))*Fv_y;
            Me += (gz - c_(2))*Fv_x - (gx - c_(0))*Fv_z;
            Ne += (gx - c_(0))*Fv_y - (gy - c_(1))*Fv_x;
            
            Xe_v += Fv_x;
            Ye_v += Fv_y;
            Ze_v += Fv_z;
        }
    }
	}
    
	fill.restore();
    
	// Communication with other processors
    A = pgc->globalsum(A);
    
	Xe = pgc->globalsum(Xe);
	Ye = pgc->globalsum(Ye);
	Ze = pgc->globalsum(Ze);
	Ke = pgc->globalsum(Ke);
	Me = pgc->globalsum(Me);
	Ne = pgc->globalsum(Ne);
    
	Xe_p = pgc->globalsum(Xe_p);
	Ye_p = pgc->globalsum(Ye_p);
	Ze_p = pgc->globalsum(Ze_p);
	Xe_v = pgc->globalsum(Xe_v);
	Ye_v = pgc->globalsum(Ye_v);
	Ze_v = pgc->globalsum(Ze_v);
    Zh = pgc->globalsum(Zh);
    Mh = pgc->globalsum(Mh);

    // X 15 11, NHF_LOAD_D: the layer of water between the hull and the sample points
    if(frac || lsrc)
    {
        for(int qa=0; qa<6; ++qa)
        for(int qb=0; qb<6; ++qb)
        Gdf_(qa,qb) = pgc->globalsum(Gl[qa][qb]);
        
        // the loads of a pressure field alone: no layer, no weight, no output
        if(load_P!=nullptr)
        {
            if(p->j_dir==0)
            Ye = Ke = Ne = 0.0;
            
            return;
        }
        
        // the acceleration of the body in the projection of this stage (the one of its last RK stage)
        // (prescribed degrees of freedom: from the velocities of the last two time steps)
        Eigen::Matrix<double,6,1> ab = am_prev_;
        
        for(int qa=0; qa<6; ++qa)
        if(rb.fixed(qa))
        ab(qa) = afd_(qa);
        
        Eigen::Matrix<double,6,1> Fg = -Gdf_*ab;

        // NHF_LOAD_COR: the Coriolis part of the gradient
        if(cor)
        {
            pgc->globalsum(Cl,6);

            for(int qa=0; qa<6; ++qa)
            Fg(qa) -= Cl[qa];
        }

        Xe += Fg(0);
        Ye += Fg(1);
        Ze += Fg(2);
        Ke += Fg(3);
        Me += Fg(4);
        Ne += Fg(5);

        Xe_p += Fg(0);
        Ye_p += Fg(1);
        Ze_p += Fg(2);
    }
    
    // porous body: add the Darcy-Forchheimer drag reaction (already global sums).
    // It is written to the viscous columns of the force file.
    if(p->X16==1)
    {
        Xe += Xd;
        Ye += Yd;
        Ze += Zd;
        Ke += Kd;
        Me += Md;
        Ne += Nd;
        
        Xe_v = Xd;
        Ye_v = Yd;
        Ze_v = Zd;
    }
    
    // 2D: only surge, heave and pitch exist. Out-of-plane moments from an asymmetric STL
    // triangulation would otherwise enter h_ and tilt the trimesh out of the x-z plane,
    // although u_fb(3) and u_fb(5) are zeroed in update_fbvel.
    if(p->j_dir==0)
    {
        Ye = Ke = Ne = 0.0;
        Ye_p = Ye_v = 0.0;
    }
    
	// Add gravity force
	Xe += p->W20*Mass_fb;
	Ye += p->W21*Mass_fb;
	Ze += p->W22*Mass_fb;

    // NHF_LOAD_HYB_T: loads = hybrid - trailing mean of (hybrid - parabola)
    if(hybm)
    {
        pgc->globalsum(hd,6);

        if(p->j_dir==0)
        hd[1] = hd[3] = hd[5] = 0.0;

        // history: t and the integrals of D since t0
        static std::deque<std::array<double,7> > hh;
        static double ci[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        static std::ofstream *hout = nullptr;

        // value of column k at time tw by linear interpolation in the history
        auto at = [&](double tw, int k)
        {
            if(tw<=hh.front()[0]) return hh.front()[k];
            for(size_t i=hh.size()-1; i>0; --i)
            if(hh[i-1][0]<=tw)
            {
                const double a = (tw - hh[i-1][0])/std::max(hh[i][0]-hh[i-1][0],1.0e-12);
                return hh[i-1][k] + a*(hh[i][k] - hh[i-1][k]);
            }
            return hh.front()[k];
        };

        const double tn = p->simtime + p->dt;

        if(finalize)
        {
            if(hh.empty())
            hh.push_back({tn,0.0,0.0,0.0,0.0,0.0,0.0});

            else if(tn>hh.back()[0])
            {
                const double dtn = tn - hh.back()[0];

                for(int k=0; k<6; ++k)
                ci[k] += dtn*hd[k];

                hh.push_back({tn,ci[0],ci[1],ci[2],ci[3],ci[4],ci[5]});

                while(hh.size()>2 && hh[1][0]<=tn-hybt-1.0e-9)
                hh.pop_front();
            }
        }

        // the mean over the window; the current D until the history holds an interval
        double hm[6];

        for(int k=0; k<6; ++k)
        hm[k] = hd[k];

        if(hh.size()>=2)
        {
            const double tl = hh.back()[0];
            const double tw = std::max(tl - hybt, hh.front()[0]);

            if(tl - tw>1.0e-12)
            for(int k=0; k<6; ++k)
            hm[k] = (hh.back()[k+1] - at(tw,k+1))/(tl - tw);
        }

        Xe -= hm[0];
        Ye -= hm[1];
        Ze -= hm[2];
        Ke -= hm[3];
        Me -= hm[4];
        Ne -= hm[5];

        Xe_p -= hm[0];
        Ye_p -= hm[1];
        Ze_p -= hm[2];

        if(p->mpirank==0 && finalize)
        {
            if(hout==nullptr)
            {
                char name[200];
                snprintf(name,200,"./REEF3D_NHFLOW_6DOF/REEF3D_6DOF_hybmean_%i.dat",n6DOF);
                hout = new std::ofstream(name);
                hout->precision(9);
                *hout<<"time \t DX \t DY \t DZ \t DK \t DM \t DN \t mDX \t mDY \t mDZ \t mDK \t mDM \t mDN"<<endl;
                cout<<"NHF_LOAD_HYB_T: mean loads from the parabola, trailing mean over "<<hybt<<" s"<<endl;
            }

            *hout<<curr_time;
            for(int k=0; k<6; ++k)
            *hout<<" \t "<<hd[k];
            for(int k=0; k<6; ++k)
            *hout<<" \t "<<hm[k];
            *hout<<endl;
        }
    }

    // NHF_LOAD_BOX=1 (11 Dec 2026, test): the heave force and the pitch moment from the momentum budget of box 1 of NHF_CV
    // (with NHF_CV_M; nhflow_cvbox.cpp), after the last time step, instead of the pressure read at the hull: the forced runs
    // (Cases/WIGLEY op20c, op00c) give the damping of the flow there, which the readings miss. F = F_box + offset; the offset
    // (buoyancy at rest, which the box does not see, the weight and the mean of the flow) is the mean of (loads - box) over the
    // NHF_LOAD_BOX_T seconds (default 1) before NHF_HOLD, frozen then; before NHF_HOLD the loads of the reading act. The box
    // moment is taken to the centre of gravity with its x force.
    // NHF_LOAD_BOX=2 (11 Dec 2026, evening): the box without the integrated source terms rho g int Qv dt, rho g int Qm dt, plus
    // the hydrostatic part of the reading (rho g (eta - z) over the wetted hull = buoyancy of the submerged volume). The
    // integrals drift without end in a stream (Qm = -U V of the source dipole, about -5000 N m/s for Wigley Fn 0.40; Qv after
    // the release about +100 N/s), which a frozen offset cannot take: the wb138/wb150 runs with =1 blew up 1.4-2.6 s after it.
    // =2 is stable but changes the physics: the hydrostatic reading is not the buoyancy of the source volume (Wigley Fn 0.40
    // heave -20 %).
    // NHF_LOAD_BOX=3 (12 Dec 2026): the full box, but the source integrals take Q - (mean of Q over the last NHF_LOAD_BOX_TE
    // seconds, the encounter period) instead of Q: the constant source goes, the periodic part stays untouched. Then the
    // loads are complementary: box - mean_Te(box) + mean_Te(reading), i.e. the oscillation from the box and the slow part
    // (sinkage, trim) from the reading. No offset. The means are trailing means over exactly NHF_LOAD_BOX_TE (from the
    // cumulative integrals, linear interpolation at the start of the window), updated once per step (finalize); before one
    // window of history the reading acts alone.
    if(getenv("NHF_LOAD_BOX")!=nullptr && atoi(getenv("NHF_LOAD_BOX"))==3)
    {
        static const double bte = getenv("NHF_LOAD_BOX_TE")!=nullptr ? atof(getenv("NHF_LOAD_BOX_TE")) : 0.0;
        static const double bscal = getenv("NHF_LOAD_BOX_S")!=nullptr ? atof(getenv("NHF_LOAD_BOX_S")) : 1.0;
        // history: t, qz, qm (source integrals), Cbz, Cbm (int of the box loads), Cpz, Cpm (int of the reading)
        static std::deque<std::array<double,7> > hist;
        static double dz = 0.0, dm = 0.0;           // integrated trailing mean of the source terms
        static double cbz = 0.0, cbm = 0.0, cpz = 0.0, cpm = 0.0;
        static double t0 = -1.0;
        static bool told = false, tact = false;

        double bfx, bfz, bmy, bx0, bz0, fz0, my0;

        if(bte<=0.0)
        {
            if(!told && p->mpirank==0)
            cout<<"NHF_LOAD_BOX=3: NHF_LOAD_BOX_TE (encounter period) not set, box loads off"<<endl;
            told = true;
        }
        else if(nhflow_cvbox_load(bfx,bfz,bmy,bx0,bz0))
        {
            nhflow_cvbox_load_noq(fz0,my0);
            const double qz = bfz - fz0;    //  rho g int Qv dt
            const double qm = bmy - my0;    // -rho g int Qm dt

            // value of column k at time tw by linear interpolation in the history (first entry if older)
            auto at = [&](double tw, int k)
            {
                if(hist.empty()) return 0.0;
                if(tw<=hist.front()[0]) return hist.front()[k];
                for(size_t i=hist.size()-1; i>0; --i)
                if(hist[i-1][0]<=tw)
                {
                    const double a = (tw - hist[i-1][0])/std::max(hist[i][0]-hist[i-1][0],1.0e-12);
                    return hist[i-1][k] + a*(hist[i][k] - hist[i-1][k]);
                }
                return hist.front()[k];
            };

            // drift-free box loads with the source integrals of the history so far
            double z3 = (bfz - dz)*bscal;
            double m3 = (bmy - dm)*bscal;
            double fx3 = bfx*bscal;
            double mc3 = m3 - ((c_(2) - bz0)*fx3 - (c_(0) - bx0)*z3);

            if(finalize)
            {
                const double tn = p->simtime + p->dt;

                if(t0<0.0)
                {
                    t0 = tn;
                    hist.push_back({tn,qz,qm,0.0,0.0,0.0,0.0});
                }
                else
                {
                    const double dtn = tn - hist.back()[0];
                    const double tw = std::max(tn - bte, t0);
                    const double w = tn - tw;

                    if(w>0.0)
                    {
                        dz += dtn*(qz - at(tw,1))/w;
                        dm += dtn*(qm - at(tw,2))/w;
                    }

                    z3 = (bfz - dz)*bscal;
                    m3 = (bmy - dm)*bscal;
                    mc3 = m3 - ((c_(2) - bz0)*fx3 - (c_(0) - bx0)*z3);

                    cbz += dtn*z3;  cbm += dtn*mc3;
                    cpz += dtn*Ze;  cpm += dtn*Me;
                    hist.push_back({tn,qz,qm,cbz,cbm,cpz,cpm});

                    while(hist.size()>2 && hist[1][0]<=tn-bte-1.0e-9)
                    hist.pop_front();
                }
            }

            const double tl = hist.empty() ? 0.0 : hist.back()[0];

            if(t0>=0.0 && tl-t0>=bte)
            {
                const double tw = tl - bte;
                const double mbz = (cbz - at(tw,3))/bte, mbm = (cbm - at(tw,4))/bte;
                const double mpz = (cpz - at(tw,5))/bte, mpm = (cpm - at(tw,6))/bte;

                if(!tact && p->mpirank==0)
                cout<<"NHF_LOAD_BOX=3: from "<<p->simtime<<" s box oscillation + reading mean (T_e "<<bte<<" s); mean box "<<mbz<<" N, "<<mbm<<" N m, mean reading "<<mpz<<" N, "<<mpm<<" N m"<<endl;
                tact = true;

                Ze = z3 - mbz + mpz;
                Me = mc3 - mbm + mpm;
            }
        }
        else if(!told && p->mpirank==0)
        {
            told = true;
            cout<<"NHF_LOAD_BOX=3: no box loads yet (NHF_CV and NHF_CV_M needed)"<<endl;
        }
    }

    {
        static const int lboxm = getenv("NHF_LOAD_BOX")!=nullptr ? atoi(getenv("NHF_LOAD_BOX")) : 0;
        static const bool lbox = lboxm==1 || lboxm==2;
        static const double thold = getenv("NHF_HOLD")!=nullptr ? atof(getenv("NHF_HOLD")) : 0.0;
        static const double tavg = getenv("NHF_LOAD_BOX_T")!=nullptr ? atof(getenv("NHF_LOAD_BOX_T")) : 1.0;
        // NHF_LOAD_BOX_S: factor on the box loads, for 2D (width of the loads of the hull / width of the box slab)
        static const double bscal = getenv("NHF_LOAD_BOX_S")!=nullptr ? atof(getenv("NHF_LOAD_BOX_S")) : 1.0;
        static double sz = 0.0, sm = 0.0, sw = 0.0, oz = 0.0, om = 0.0;
        static bool frozen = false, told = false;

        double bfx, bfz, bmy, bx0, bz0;

        if(lbox && nhflow_cvbox_load(bfx,bfz,bmy,bx0,bz0))
        {
            if(lboxm==2)
            {
                double fz0, my0;
                nhflow_cvbox_load_noq(fz0,my0);
                bfz = fz0;
                bmy = my0;
            }

            bfx *= bscal;
            bfz *= bscal;
            bmy *= bscal;

            double bmc = bmy - ((c_(2) - bz0)*bfx - (c_(0) - bx0)*bfz);
            const double tn = p->simtime;

            // =2: buoyancy from the reading (already global sums, about the centre of gravity, full width)
            if(lboxm==2)
            {
                bfz += Zh;
                bmc += Mh;
            }

            if(!frozen)
            {
                if(finalize && tn>=thold-tavg)
                {
                    sz += (Ze - bfz)*p->dt;
                    sm += (Me - bmc)*p->dt;
                    sw += p->dt;
                }

                if(tn>=thold && sw>0.0)
                {
                    oz = sz/sw;
                    om = sm/sw;
                    frozen = true;

                    if(p->mpirank==0)
                    cout<<"NHF_LOAD_BOX: from "<<tn<<" s heave force and pitch moment of the box; offsets "<<oz<<" N, "<<om<<" N m (mean over "<<sw<<" s)"<<endl;
                }
            }

            if(frozen)
            {
                Ze = bfz + oz;
                Me = bmc + om;
            }
        }
        else if(lbox && !told && p->mpirank==0)
        {
            told = true;
            cout<<"NHF_LOAD_BOX: no box loads yet (NHF_CV and NHF_CV_M needed)"<<endl;
        }
    }

    
    // NHF_LOAD_PROBE
    if(nprobe>0)
    {
        pgc->globalsum(prl,51);
        
        if(p->mpirank==0 && finalize==1)
        {
            static std::vector<std::ofstream*> pout;
            
            if(int(pout.size())<=n6DOF)
            pout.resize(n6DOF+1,nullptr);
            
            if(pout[n6DOF]==nullptr)
            {
                char name[200];
                snprintf(name,200,"./REEF3D_NHFLOW_6DOF/REEF3D_6DOF_probe_%i.dat",n6DOF);
                pout[n6DOF] = new std::ofstream(name);
                pout[n6DOF]->precision(9);
                
                *pout[n6DOF]<<"time";
                for(int m=0; m<nprobe; ++m)
                *pout[n6DOF]<<" \t Fx_"<<probe[m]<<" \t Fz_"<<probe[m]<<" \t My_"<<probe[m]<<" \t Fxh_"<<probe[m]<<" \t Fzh_"<<probe[m]<<" \t Myh_"<<probe[m];
                *pout[n6DOF]<<" \t G33 \t G35 \t G55"<<endl;
            }
            
            *pout[n6DOF]<<curr_time;
            for(int m=0; m<6*nprobe; ++m)
            *pout[n6DOF]<<" \t "<<prl[m];
            *pout[n6DOF]<<" \t "<<prl[48]<<" \t "<<prl[49]<<" \t "<<prl[50]<<endl;
        }
    }
    
    // NHF_LOAD_FLUX
    if(nflux>0)
    {
        pgc->globalsum(fxl,24);
        
        if(p->mpirank==0 && finalize==1)
        {
            static std::vector<std::ofstream*> fout;
            
            if(int(fout.size())<=n6DOF)
            fout.resize(n6DOF+1,nullptr);
            
            if(fout[n6DOF]==nullptr)
            {
                char name[200];
                snprintf(name,200,"./REEF3D_NHFLOW_6DOF/REEF3D_6DOF_flux_%i.dat",n6DOF);
                fout[n6DOF] = new std::ofstream(name);
                fout[n6DOF]->precision(9);
                
                *fout[n6DOF]<<"time";
                for(int m=0; m<nflux; ++m)
                *fout[n6DOF]<<" \t Q_"<<probe[m]<<" \t Qz_"<<probe[m]<<" \t Q5_"<<probe[m];
                *fout[n6DOF]<<endl;
            }
            
            *fout[n6DOF]<<curr_time;
            for(int m=0; m<3*nflux; ++m)
            *fout[n6DOF]<<" \t "<<fxl[m];
            *fout[n6DOF]<<endl;
        }
    }
    
    // NHF_LOAD_BINS
    if(nb>0)
    {
        pgc->globalsum(binl,2*nb);
        
        if(nprobe>0)
        pgc->globalsum(binp,nprobe*nb);
        
        if(p->mpirank==0 && finalize==1)
        {
            static std::vector<std::ofstream*> bout;
            
            if(int(bout.size())<=n6DOF)
            bout.resize(n6DOF+1,nullptr);
            
            if(bout[n6DOF]==nullptr)
            {
                char name[200];
                snprintf(name,200,"./REEF3D_NHFLOW_6DOF/REEF3D_6DOF_bins_%i.dat",n6DOF);
                bout[n6DOF] = new std::ofstream(name);
                bout[n6DOF]->precision(9);
                *bout[n6DOF]<<"time \t "<<nb<<" sections from x = "<<binx0<<" to "<<binx1<<" m: Fz of the non-hydrostatic pressure, then Fz of the hydrostatic pressure";
                for(int m=0; m<nprobe; ++m)
                *bout[n6DOF]<<", then Fz at the probe distance "<<probe[m];
                *bout[n6DOF]<<endl;
            }
            
            *bout[n6DOF]<<curr_time;
            for(int m=0; m<2*nb; ++m)
            *bout[n6DOF]<<" \t "<<binl[m];
            for(int m=0; m<nprobe*nb; ++m)
            *bout[n6DOF]<<" \t "<<binp[m];
            *bout[n6DOF]<<endl;
        }
    }
    
    // NHF_LOAD_STAGE=1 (test hook, 7 Dec 2026): the loads of every Runge-Kutta stage of the step and their mean with
    // the weights of the scheme (1/2, 1/2 with two stages; 1/6, 1/6, 2/3 with three), to REEF3D_6DOF_stage_<n>.dat.
    // The pressure left at the end of a step is the one of the last stage alone, and its mean is off at second order
    // in the wave amplitude (nhflow_cvbox.cpp); the momentum the water gave to the hull over the step is the weighted
    // mean. Columns: time; mean Fx, Fz, My; Fx of stage 1, 2, 3; Fz of stage 1, 2, 3; the means of the probe columns.
    // No effect on the run.
    static const bool lstage = (getenv("NHF_LOAD_STAGE")!=nullptr && atoi(getenv("NHF_LOAD_STAGE"))>0);

    if(lstage && load_P==nullptr)
    {
        struct stage_rec
        {
            int count = -1, n = 0;
            double v[3][51];
            std::ofstream *out = nullptr;
        };

        static std::vector<stage_rec> rec;

        if(int(rec.size())<=n6DOF)
        rec.resize(n6DOF+1);

        stage_rec &r = rec[n6DOF];

        if(r.count!=p->count)
        {
            r.count = p->count;
            r.n = 0;
        }

        if(r.n<3)
        {
            r.v[r.n][0] = Xe;
            r.v[r.n][1] = Ze;
            r.v[r.n][2] = Me;

            for(int m=0; m<48; ++m)
            r.v[r.n][3+m] = m<6*nprobe ? prl[m] : 0.0;

            ++r.n;
        }

        if(p->mpirank==0 && finalize==1)
        {
            if(r.out==nullptr)
            {
                char name[200];
                snprintf(name,200,"./REEF3D_NHFLOW_6DOF/REEF3D_6DOF_stage_%i.dat",n6DOF);
                r.out = new std::ofstream(name);
                r.out->precision(9);

                *r.out<<"time \t Fx \t Fz \t My \t Fx_1 \t Fx_2 \t Fx_3 \t Fz_1 \t Fz_2 \t Fz_3";
                for(int m=0; m<nprobe; ++m)
                *r.out<<" \t Fx_"<<probe[m]<<" \t Fz_"<<probe[m]<<" \t My_"<<probe[m]<<" \t Fxh_"<<probe[m]<<" \t Fzh_"<<probe[m]<<" \t Myh_"<<probe[m];
                *r.out<<endl;
            }

            double w[3] = {1.0,0.0,0.0};

            if(r.n==2)
            w[0] = w[1] = 0.5;

            if(r.n==3)
            {
                w[0] = w[1] = 1.0/6.0;
                w[2] = 2.0/3.0;
            }

            auto mean = [&](int m) { double s = 0.0; for(int q=0; q<r.n; ++q) s += w[q]*r.v[q][m]; return s; };

            *r.out<<curr_time<<" \t "<<mean(0)<<" \t "<<mean(1)<<" \t "<<mean(2);

            for(int m=0; m<2; ++m)
            for(int q=0; q<3; ++q)
            *r.out<<" \t "<<(q<r.n ? r.v[q][m] : 0.0);

            for(int m=0; m<6*nprobe; ++m)
            *r.out<<" \t "<<mean(3+m);

            *r.out<<endl;
        }
    }

    // Print results
    if (p->mpirank==0 && finalize==1)
    {
        printforce<<curr_time<<" \t "<<Xe<<" \t "<<Ye<<" \t "<<Ze<<" \t "<<Ke
        <<" \t "<<Me<<" \t "<<Ne<<" \t "<<Xe_p<<" \t "<<Ye_p<<" \t "<<Ze_p<<" \t "<<Xe_v<<" \t "<<Ye_v<<" \t "<<Ze_v<<endl;   
    }
}

// The ghost cells of the fields that the loads sample, three layers with the corners, as on one rank. The halo of P has two
// current layers, and the ghost cells of the neighbour beyond a wall are in no halo: beside a wall (a ship in a lock, a body in
// a flume) the samples at the boundary of two ranks took old values or zeros from there.
void sixdof_obj_nhflow::loads_halo(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
    if(p->mpi_size==1 || amr_owner_nhflow || p->geo_curv==1 || loads_halo_==0)
    return;
    
    const int h = 3;
    const int nbm[2] = {p->nb1, p->j_dir==1 ? p->nb3 : -1};
    const int nbp[2] = {p->nb4, p->j_dir==1 ? p->nb2 : -1};
    
    auto rank = [](int q) {return q<0 ? MPI_PROC_NULL : q;};
    
    // only for neighbours with the same extent along the boundary
    if(loads_halo_<0)
    {
        const int own[2][2] = {{p->origin_j,p->knoy},{p->origin_i,p->knox}};
        int ok=1;
        
        for(int dir=0; dir<2; ++dir)
        for(int side=0; side<2; ++side)
        {
            int nb[2] = {own[dir][0],own[dir][1]};
            MPI_Sendrecv(own[dir],2,MPI_INT,rank(side==0 ? nbm[dir] : nbp[dir]),7710+2*dir+side,
                         nb,2,MPI_INT,rank(side==0 ? nbp[dir] : nbm[dir]),7710+2*dir+side,pgc->mpi_comm,MPI_STATUS_IGNORE);
            
            if(nb[0]!=own[dir][0] || nb[1]!=own[dir][1])
            ok=0;
        }
        
        loads_halo_ = pgc->globalimin(ok);
        
        if(loads_halo_==0)
        return;
    }
    
    // field, values per column
    std::vector<std::pair<double*,int>> F;
    
    if(load_P!=nullptr)
    F.push_back({load_P,p->kmaxF});
    
    else
    F = {{d->P,p->kmaxF},{p->ZSN,p->kmaxF},{d->U,p->kmax},{d->V,p->kmax},{d->W,p->kmax},{d->eta.V,1},{WL.V,1},{d->bed.V,1}};
    
    int nv=0;
    for(auto &f : F)
    nv += f.second;
    
    std::vector<double> sb,rb;
    
    // x with the rows beyond the walls, then y with the new halo of x: the corners come with it
    for(int dir=0; dir<2; ++dir)
    {
        if(dir==1 && p->j_dir==0)
        break;
        
        const int nd = dir==0 ? p->knox : p->knoy;
        const int nt = dir==0 ? p->knoy : p->knox;
        const int ht = (dir==0 && p->j_dir==0) ? 0 : h;
        const int len = h*(nt+2*ht)*nv;
        
        sb.resize(len);
        rb.resize(len);
        
        auto pack = [&](std::vector<double> &b, int i0, bool put)
        {
            size_t c=0;
            
            for(auto &f : F)
            for(int a=i0; a<i0+h; ++a)
            for(int t=-ht; t<nt+ht; ++t)
            {
                const int ia = dir==0 ? a : t;
                const int ja = dir==0 ? t : a;
                double *v = f.first + ((ia-p->imin)*p->jmax + (ja-p->jmin))*f.second;
                
                for(int q=0; q<f.second; ++q, ++c)
                {
                    if(put)
                    v[q] = b[c];
                    
                    else
                    b[c] = v[q];
                }
            }
        };
        
        for(int side=0; side<2; ++side)
        {
            const int to = rank(side==0 ? nbm[dir] : nbp[dir]);
            const int from = rank(side==0 ? nbp[dir] : nbm[dir]);
            
            pack(sb,side==0 ? 0 : nd-h,false);
            MPI_Sendrecv(sb.data(),len,MPI_DOUBLE,to,7720+2*dir+side,rb.data(),len,MPI_DOUBLE,from,7720+2*dir+side,pgc->mpi_comm,MPI_STATUS_IGNORE);
            
            if(from!=MPI_PROC_NULL)
            pack(rb,side==0 ? nd : -h,true);
        }
    }
}

// multi-block grid (amr_point_grid): the grid of this rank that holds the quadrature point (x,y): a patch or block piece,
// level 0 (the native grid with its ring) where it holds the point, else the grid of the centroid (plc, dlc, WLc)
void sixdof_obj_nhflow::amr_point_nhflow(lexer *p, double x, double y, lexer *plc, fdm_nhf *dlc, slice *WLc,
                                         lexer *&pl, fdm_nhf *&dl, slice *&WLl)
{
    nhflow_grid g = amr_grid_nhflow(x,y);
    int a,b;
    
    if(g.p!=p || plc==p || p->geo_cell(x,y,a,b))
    {
        pl = g.p;
        dl = g.d;
        WLl = g.WL;
        return;
    }
    
    pl = plc;
    dl = dlc;
    WLl = WLc;
}

// X 15 11 with the semi-implicit step: the depth s (in units of doff) at which the hull pressure is taken, for the hull point (x,y,z) with the normal n
// into the water. In the water the discrete momentum balance acts with the pressure of the cell that holds the hull
// point: s = FB/doff at its centre (at most 1/2). A cut cell whose centre lies in the body (kap > 1/2) is forced with the
// body, and its water with it: the flow sees the body at the water side of that cell, as if the hull lay on the cell
// face (the pressure below a 2D box whose bottom is 0.3 of a layer into a cell is that of the box with its bottom on the
// face). There the pressure is taken at the centre of the next cell along the normal, s = (FB + w)/doff, w the width of
// the cell along the normal. The two are blended in with L = (kap - 0.35)/0.35, the range in which the flow goes over
// from the one to the other (the forcing tau = 2 kap - 1 starts at kap = 1/2; below the box at 2.63 / 2.65 / 2.67 m,
// kap 0.7 / 0.5 / 0.3, the pressure 0.1 m below the bottom was that of the box on the face / halfway / 0.1 of the way).
double sixdof_obj_nhflow::cell_depth_nhflow(lexer *pl, fdm_nhf *dl, slice &WLl, double x, double y, double z,
                                             double nx, double ny, double nz, double doff)
{
    const int marge = increment::marge;
    const int ii = MAX(0, MIN(pl->knox-1, pl->posc_i(x)));
    const int jj = (pl->j_dir==1) ? MAX(0, MIN(pl->knoy-1, pl->posc_j(y))) : 0;
    const int kk = MAX(0, MIN(pl->knoz-1, pl->posc_sig(ii,jj,z)));
    const int q = (ii-pl->imin)*pl->jmax*pl->kmax + (jj-pl->jmin)*pl->kmax + kk-pl->kmin;
    
    const double fb = dl->FB[q];
    const double dd = MAX(doff,1.0e-12);
    const double so = MIN(fabs(fb)/dd, 0.5);
    
    if(dl->MBETA==nullptr)
    return so;
    
    const double kap = 1.0 - (dl->openship ? dl->HMB[q] : dl->MBETA[q]);
    const double L = MIN(MAX((kap - 0.35)/0.35, 0.0), 1.0);
    
    if(L<=0.0)
    return so;
    
    const double w = sqrt(pow(nx*pl->DXN[ii+marge],2.0) + (pl->j_dir==1 ? pow(ny*pl->DYN[jj+marge],2.0) : 0.0)
                        + pow(nz*pl->DZN[kk+marge]*MAX(WLl(ii,jj),1.0e-6),2.0));
    
    const double sn = (fb + w)/dd;
    
    return MIN(MAX((1.0 - L)*(fb>0.0 ? so : 0.0) + L*sn, 0.0), 1.0);
}

// X 15 11: distance of the pressure sample point from the hull at (x,y,z) with the outward normal n: X 42 cells
// (1 if not given) in the direction of the normal, the cell of the point with its height in the water column
double sixdof_obj_nhflow::sample_dist_nhflow(lexer *pl, slice &WLl, double x, double y, double z, double nx, double ny, double nz)
{
    const int marge = increment::marge;
    const double c = pl->X42>0.0 ? pl->X42 : 1.0;
    
    if(pl->geo_curv==1)
    return c*DSM;
    
    const int ii = MAX(0, MIN(pl->knox-1, pl->posc_i(x)));
    const int jj = (pl->j_dir==1) ? MAX(0, MIN(pl->knoy-1, pl->posc_j(y))) : 0;
    const int kk = MAX(0, MIN(pl->knoz-1, pl->posc_sig(ii,jj,z)));
    
    return c*(fabs(nx)*pl->DXN[ii+marge] + (pl->j_dir==1 ? fabs(ny)*pl->DYN[jj+marge] : 0.0) + fabs(nz)*pl->DZN[kk+marge]*MAX(WLl(ii,jj),1.0e-6));
}
