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
Authors: Hans Bihs, Tobias Martin
--------------------------------------------------------------------*/

#include"6DOF_sflow.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include<cstdio>
#include<string>
   
sixdof_sflow::sixdof_sflow(lexer *p, ghostcell *pgc) : press(p), press_n(p), press_l(p)
{
    if(p->mpirank==0)
    cout<<"6DOF startup ..."<<endl;
    
    // ship waves (X 10 3): several ships (X 20), the hulls from floating.stl, floating-1.stl, ..., or one box X 110 each
    // (X 400 2); prescribed motions from 6DOF_motion.dat, 6DOF_motion-1.dat, ... (X 240), the DOF of single ships with X 111
    number6DOF = p->X10==3 ? MAX(p->X20,1) : 1;

    if(p->X411==3 && p->X10==3 && p->mpirank==0 && !sixdof_obj::soft_draft(p))
    cout<<"6DOF SFLOW: X 411 3 (the hull smoothed with its depth) only with an STL hull (X 400 10) and X 402 1: as X 411 2"<<endl;

    if(p->X20>1 && (p->X10!=3 || p->X400==3))
    {
        if(p->mpirank==0)
        cout<<"6DOF SFLOW: X 20 "<<p->X20<<" - several bodies only as ship waves (X 10 3) with a hull (X 400 2 or 10)"<<endl;

        pgc->final(true);
        exit(1);
    }

    if(number6DOF>1 && p->X400==2 && p->X110!=number6DOF)
    {
        if(p->mpirank==0)
        cout<<"6DOF SFLOW: X 400 2 with X 20 "<<p->X20<<" needs one box X 110 for each ship"<<endl;

        pgc->final(true);
        exit(1);
    }
    
    // X 402 2: the hull rigid on the water (6DOF_sflow_rigid.cpp)
    rigid_on = p->X10==3 && p->X402>=2 && (p->X400==2 || p->X400==10) && (p->A226!=1 || p->A220==0) && p->geo_mb==0 && (p->G1==0 || p->G7==0);

    // X 402 3: ... and the cross flow below it (6DOF_sflow_cross.cpp)
    cross_on = rigid_on && p->X402==3 && p->j_dir==1;

    if(p->X10==3 && p->X402>=2 && !rigid_on && p->mpirank==0)
    cout<<"6DOF SFLOW: X 402 "<<p->X402<<" (rigid hull) not on multi-block grids, with G 7 1, with the semi-implicit non-hydrostatic step (A 210 11/12/13, A 220 2/3) or X 400 3: as X 402 1"<<endl;

    for (int nb = 0; nb < number6DOF; nb++)
    fb_obj.push_back(new sixdof_obj_2D(p,pgc,nb));
}

sixdof_sflow::~sixdof_sflow()
{
}

void sixdof_sflow::start_sflow(lexer *p, fdm2D *b, ghostcell *pgc, int iter, slice &fsglobal, slice &P, slice &Q, slice &w, slice &fx, slice &fy, slice &eta, bool finalize)
{
    starttime = pgc->timer();
    
    if(p->X10==2)
    start_oneway(p,pgc,iter,fsglobal,P,Q,w,fx,fy,eta,finalize);
    
    if(p->X10==3)
    {
    start_shipwave(p,pgc,iter,fsglobal,P,Q,fx,fy,eta,finalize);
    
    // well-balanced pressure patch (X 402 1, 2): the pressure head enters the HLL hydrostatic flux
    if(finalize==1)
    pressure_head(p,b,pgc);
    }
    
    p->fbtime+=pgc->timer()-starttime;
}

void sixdof_sflow::start_oneway(lexer *p, ghostcell *pgc, int iter, slice &fsglobal, slice &P, slice &Q, slice &w, slice &fx, slice &fy, slice &eta, bool finalize)
{
    for (int nb=0; nb<number6DOF;++nb)
    {
        // Advance body in time; the semi-implicit step (sflow_midpoint): once per step, after the step
        if(mid)
        fb_obj[nb]->solve_eqmotion_oneway_onestep(p,pgc,finalize);

        else
        fb_obj[nb]->solve_eqmotion_oneway_sflow(p,pgc,iter,finalize);
        
        // Update transformation matrices
        fb_obj[nb]->quat_matrices(p);
        
        // Update position and trimesh
        fb_obj[nb]->update_position_2D(p,pgc,fsglobal);  
        
        // Save
        fb_obj[nb]->update_fbvel(p,pgc);
        
        // Update forcing terms
        fb_obj[nb]->update_forcing_sflow(p,pgc,P,Q,w,fx,fy,eta,iter);
        
            // Print
        if(finalize==true)
        {
            fb_obj[nb]->saveTimeStep(p,iter);
            
            if(p->X50==1)
            fb_obj[nb]->print_vtp(p,pgc);
            
            if(p->X50==2)
            fb_obj[nb]->print_stl(p,pgc);
            
            fb_obj[nb]->print_parameter(p,pgc);
        }
    }
}

void sixdof_sflow::start_shipwave(lexer *p, ghostcell *pgc, int iter, slice &fsglobal, slice &P, slice&Q, slice &fx, slice &fy, slice &eta, bool finalize)
{
    if(win)
    for(int nb=0; nb<number6DOF; ++nb)
    fb_obj[nb]->window_si(mid || rigid_on || p->A218==1);

    // the semi-implicit step: the pressure of the start of the step, before the body moves to its end
    if(finalize==1 && mid)
    {
        // the windows around the hulls (SFLOW on a device): the pressure is zero outside them
        if(win)
        for(int nb=0; nb<number6DOF; ++nb)
        {
        const sflow_cells w = cells_of(p,nb);

        for(i=w.i0; i<w.i1; ++i)
        for(j=w.j0; j<w.j1; ++j)
        PSLICECHECK4
        press_n(i,j) = press(i,j);
        }

        else
        SLICELOOP4
        press_n(i,j) = press(i,j);

        if(win)
        for(int nb=0; nb<number6DOF; ++nb)
        fb_obj[nb]->wgcsl(p,pgc,press_n);

        else
        pgc->gcsl_start4(p,press_n,50);
    }

    // the explicit step: the pressure that acted in this step, for the loads (press_loads)
    if(finalize==1 && !mid && win)
    for(int nb=0; nb<number6DOF; ++nb)
    {
    sflow_cells w = cells_of(p,nb);
    window_edge(p,w);

    for(int ii=w.i0; ii<w.i1; ++ii)
    for(int jj=w.j0; jj<w.j1; ++jj)
    press_n(ii,jj) = press(ii,jj);
    }

    if(finalize==1 && !mid && !win)
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    press_n(ii,jj) = press(ii,jj);

    // SFLOW on a device: the place of the ships before their motion (sflow_hold)
    if(win)
    for(int nb=0; nb<number6DOF; ++nb)
    fb_obj[nb]->keep_place();

    // external dynamics (REEF3D::CORAL): the ship is connected before its first step
    if(finalize==1 && !ext_checked)
    ext_connect(p,pgc);
    
    if(finalize==1)
    for (int nb=0; nb<number6DOF;++nb)
    {
        // Advance body in time
        if(ext_drives(nb))
        ext_stage(p,nb);

        else
        fb_obj[nb]->solve_eqmotion_oneway_onestep(p,pgc,finalize);
        
        // Update transformation matrices
        fb_obj[nb]->quat_matrices(p);
        
        // Update position and trimesh
        fb_obj[nb]->update_position_2D(p,pgc,fsglobal);  
        
        // Save
        fb_obj[nb]->update_fbvel(p,pgc);
        
        // Update forcing terms
        hull_forcing(nb,p,pgc,eta);
        
            // Print
            if(p->X50==1)
            fb_obj[nb]->print_vtp(p,pgc);
            
            if(p->X50==2)
            fb_obj[nb]->print_stl(p,pgc);
            
            fb_obj[nb]->print_parameter(p,pgc);
    }

    if(finalize==1)
    started = true;

    if(finalize==1 && number6DOF>1)
    {
        hull_sum(p,pgc);

        // the level set of the nearest hull (the windows of SFLOW on a device: far from all hulls outside them; the first
        // time the whole grid)
        for(int mb=0; mb<(win && !fsall ? number6DOF : 1); ++mb)
        {
        const sflow_cells w = win && !fsall ? cells_of(p,mb,true) : sflow_cells{0,p->knox,0,p->knoy};

            for(i=w.i0; i<w.i1; ++i)
            for(j=w.j0; j<w.j1; ++j)
            PSLICECHECK4
            {
            double v = 1.0e20;
            for(int nb=0; nb<number6DOF; ++nb)
            v = MIN(v,fb_obj[nb]->amr_fs()(i,j));
            fsglobal(i,j) = v;
            }
        }

        if(win && !fsall)
        for(int nb=0; nb<number6DOF; ++nb)
        fb_obj[nb]->wgcsl(p,pgc,fsglobal);

        else
        pgc->gcsl_start4(p,fsglobal,50);

        fsall = false;

        // the time step (sflow_timestep_SI, sflow_amr): the largest speed of the ships
        double um=0.0, vm=0.0;
        for(int nb=0; nb<number6DOF; ++nb)
        {
        um = MAX(um,fabs(fb_obj[nb]->amr_u(0)));
        vm = MAX(vm,fabs(fb_obj[nb]->amr_u(1)));
        }
        p->ufbi = p->ufbmax = um;
        p->vfbi = p->vfbmax = vm;
    }
}

// the pressure of one hull; several ships: in the slice of the hull, hull_sum adds them up
void sixdof_sflow::hull_forcing(int nb, lexer *p, ghostcell *pgc, slice &eta)
{
    slice &f = number6DOF>1 ? fb_obj[nb]->own_press() : press;

    if(p->X400==2)
    fb_obj[nb]->updateForcing_box(p,pgc,f);

    if(p->X400==3)
    fb_obj[nb]->updateForcing_oned(p,pgc,f);

    if(p->X400==10)
    fb_obj[nb]->updateForcing_stl(p,pgc,f,eta);
}

void sixdof_sflow::hull_sum(lexer *p, ghostcell *pgc)
{
    // the windows of SFLOW on a device: each hull has no pressure outside its own
    for(int mb=0; mb<(win ? number6DOF : 1); ++mb)
    {
    const sflow_cells w = cells_of(p,mb);

        for(i=w.i0; i<w.i1; ++i)
        for(j=w.j0; j<w.j1; ++j)
        PSLICECHECK4
        {
        double v = 0.0;
        for(int nb=0; nb<number6DOF; ++nb)
        v += fb_obj[nb]->own_press()(i,j);
        press(i,j) = v;
        }
    }

    if(sixdof_obj_2D::shape_on(p))
    {
        if(!shape)
        shape = std::make_unique<slice4>(p);

        SLICELOOP4
        {
        double v = 0.0;
        for(int nb=0; nb<number6DOF; ++nb)
        v += fb_obj[nb]->hull_shape()(i,j);
        (*shape)(i,j) = v;
        }

        pgc->gcsl_start4(p,*shape,50);
    }

    if(win)
    for(int nb=0; nb<number6DOF; ++nb)
    fb_obj[nb]->wgcsl(p,pgc,press);

    else
    pgc->gcsl_start4(p,press,50);
}

sixdof_sflow::sflow_cells sixdof_sflow::cells_of(lexer *p, int nb, bool all) const
{
    sflow_cells w = {0,p->knox,0,p->knoy};

    if(win && all)
    fb_obj[nb]->window(w.i0,w.i1,w.j0,w.j1);

    else
    if(win)
    fb_obj[nb]->window_hull(w.i0,w.i1,w.j0,w.j1);

    return w;
}

std::vector<sixdof_sflow::sflow_cells> sixdof_sflow::cells_all(lexer *p) const
{
    if(!win)
    return {{p->imin,p->imin+p->imax,p->jmin,p->jmin+p->jmax}};

    std::vector<sflow_cells> v;
    for(int nb=0; nb<number6DOF; ++nb)
    {
    v.push_back(cells_of(p,nb));
    window_edge(p,v.back());
    }

    return v;
}

void sixdof_sflow::window_edge(lexer *p, sflow_cells &w) const
{
    if(w.i1<=w.i0 || w.j1<=w.j0)
    return;

    if(w.i0==0)
    w.i0 = p->imin;

    if(w.i1==p->knox)
    w.i1 = p->imin + p->imax;

    if(w.j0==0)
    w.j0 = p->jmin;

    if(w.j1==p->knoy)
    w.j1 = p->jmin + p->jmax;
}

// the motion of a ship over the step depends on the loads at the end of the last one, so it can be done before the water has
// its stages; not in the first step (the stations of the cross flow, the external dynamics), with the level at the hull
// in the pressure (X 410 1) or with friction (A 218 1), which take the water or the ship of the stage
bool sixdof_sflow::sflow_ahead(lexer *p) const
{
    return win && rigid_on && !mid && started && (cr_ini || !cross()) && p->X410==0 && p->A218!=1;
}

void sixdof_sflow::sflow_hold(bool on)
{
    if(on==held)
    return;

    held = on;

    for(int nb=0; nb<number6DOF; ++nb)
    fb_obj[nb]->hold(on);
}

void sixdof_sflow::hull_boxes(lexer *p)
{
    // (the ships have moved already, the step still takes them where they were: those of its start)
    if(held)
    return;

    // one ship: once, for its length (friction)
    if(number6DOF==1 && !hbox.empty())
    return;

    hbox.clear();
    for(int nb=0; nb<number6DOF; ++nb)
    hbox.push_back(fb_obj[nb]->hull_box(p));

    if(number6DOF>1)
    for(int nb=0; nb<number6DOF; ++nb)
    {
    fb_obj[nb]->set_boxes(hbox);
    fb_obj[nb]->set_ships(fb_obj);
    }
}

// checkpoints (P 48, I 45)
void sixdof_sflow::ckpt_state(lexer *p, std::vector<double> &v)
{
    v.push_back(double(number6DOF));
    for(int nb=0; nb<number6DOF; ++nb)
    {
        std::vector<double> s;
        fb_obj[nb]->ckpt_state(p,s);
        v.push_back(double(s.size()));
        v.insert(v.end(),s.begin(),s.end());
    }

    // X 402 3: the stations of the hulls
    if(cross_on)
    for(int nb=0; nb<number6DOF; ++nb)
    {
        const std::vector<double> s = nb<int(cr.size()) ? cr[nb].state() : std::vector<double>();
        v.push_back(double(s.size()));
        v.insert(v.end(),s.begin(),s.end());
    }
}

bool sixdof_sflow::ckpt_restore(lexer *p, ghostcell *pgc, const std::vector<double> &v)
{
    size_t k=0;
    if(v.empty() || int(v[k++])!=number6DOF)
    return false;

    for(int nb=0; nb<number6DOF; ++nb)
    {
        const size_t n = (k<v.size()) ? size_t(v[k++]) : 0;
        if(n==0 || k+n>v.size())
        return false;
        if(!fb_obj[nb]->ckpt_restore(p,pgc,std::vector<double>(v.begin()+k,v.begin()+k+n)))
        return false;
        k += n;
    }

    if(cross_on && k<v.size())
    {
        cr.assign(number6DOF,sflow_cross());
        cr_ini = true;
        for(int nb=0; nb<number6DOF; ++nb)
        {
            const size_t n = k<v.size() ? size_t(v[k++]) : 0;
            if(n==0)     // (before the first step)
            {
            cr_ini = false;
            continue;
            }

            if(k+n>v.size() || !cr[nb].restore(std::vector<double>(v.begin()+k,v.begin()+k+n)))
            return false;
            k += n;
        }
    }

    return true;
}

void sixdof_sflow::ckpt_fields(const std::function<void(const char*,char,double*)> &fd, const std::function<void(const char*,char,int*)> &fi)
{
    for(int nb=0; nb<number6DOF; ++nb)
    {
        char pre[32];
        snprintf(pre,sizeof(pre),"sixdof%d_",nb);
        fb_obj[nb]->ckpt_2D_fields(pre,fd,fi);
    }
}

void sixdof_obj_2D::ckpt_2D_fields(const char *pre, const std::function<void(const char*,char,double*)> &fd, const std::function<void(const char*,char,int*)> &fi)
{
    struct { const char *n; slice4 *s; } sl[] = {{"press",&press},{"lrk1",&lrk1},{"lrk2",&lrk2},{"K",&K},{"dts",&dts},{"fs",&fs},
        {"Ls",&Ls},{"Bs",&Bs},{"Rxmin",&Rxmin},{"Rxmax",&Rxmax},{"Rymin",&Rymin},{"Rymax",&Rymax},{"draft",&draft}};
    for(auto &e : sl)
    {
        const std::string n = std::string(pre) + e.n;
        fd(n.c_str(),'S',e.s->V);
    }
    struct { const char *n; sliceint5 *s; } si[] = {{"cl",&cl},{"cr",&cr},{"fsio",&fsio}};
    for(auto &e : si)
    {
        const std::string n = std::string(pre) + e.n;
        fi(n.c_str(),'S',e.s->V);
    }
}

void sixdof_sflow::update_press(lexer *p, ghostcell *pgc, slice &eta)
{
    for (int nb=0; nb<number6DOF;++nb)
    hull_forcing(nb,p,pgc,eta);

    if(number6DOF>1)
    hull_sum(p,pgc);
}

void sixdof_sflow::pressure_head(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // pressure head of the hull, press/(rho g) <= 0; with X 402 1 the momentum equation uses
    // g h grad(eta - pbh) in the pre-balanced HLL form (flux 0.5 g zeta^2 + g zeta (d + pbh)),
    // so the depression eta = pbh under a hull at rest is an exact discrete steady state
    const double rg = p->W1*fabs(p->W22);
    
    // the windows around the hulls (SFLOW on a device): the pressure is zero outside them
    if(win)
    for(int nb=0; nb<number6DOF; ++nb)
    {
    const sflow_cells w = cells_of(p,nb);

    for(i=w.i0; i<w.i1; ++i)
    for(j=w.j0; j<w.j1; ++j)
    PSLICECHECK4
    b->pbh(i,j) = p->X402>=1 ? press(i,j)/rg : 0.0;
    }

    else
    if(p->X402>=1)
    {
    SLICELOOP4
    b->pbh(i,j) = press(i,j)/rg;
    }
    
    else
    {
    SLICELOOP4
    b->pbh(i,j) = 0.0;
    }
    
    if(win)
    for(int nb=0; nb<number6DOF; ++nb)
    fb_obj[nb]->wgcsl(p,pgc,b->pbh);

    else
    pgc->gcsl_start4(p,b->pbh,50);
}

bool sixdof_sflow::sflow_window(lexer *p, bool on)
{
    if(on && (p->X10!=3 || (p->X400!=2 && p->X400!=10) || p->geo_curv==1))
    return false;

    // the second call, before the first step: the windows at the place of the ships (a restart)
    const bool was = win;

    fsall = fsall || (on && !win);
    win = on;

    for(int nb=0; nb<number6DOF; ++nb)
    {
    fb_obj[nb]->window_on(on);

        if(on && was)
        fb_obj[nb]->window_here(p);
    }

    pw.assign(number6DOF,{0,0,0,0});

    return true;
}

bool sixdof_sflow::sflow_press_window(lexer *p, int nb, int &i0, int &i1, int &j0, int &j1, std::vector<double> &v, std::vector<double> &vn)
{
    if(p->X10!=3 || !win || nb>=number6DOF)
    return false;

    // the window of the step and the one of the step before (its cells keep a pressure of zero now)
    const sflow_cells w = cells_of(p,nb), o = pw[nb];

    const bool cur = w.i1>w.i0 && w.j1>w.j0, pre = o.i1>o.i0 && o.j1>o.j0;

    i0 = cur ? w.i0 : o.i0;
    i1 = cur ? w.i1 : o.i1;
    j0 = cur ? w.j0 : o.j0;
    j1 = cur ? w.j1 : o.j1;

    if(cur && pre)
    {
    i0 = MIN(w.i0,o.i0);
    i1 = MAX(w.i1,o.i1);
    j0 = MIN(w.j0,o.j0);
    j1 = MAX(w.j1,o.j1);
    }

    pw[nb] = w;

    v.resize(size_t(MAX(i1-i0,0))*size_t(MAX(j1-j0,0)));
    vn.resize(v.size());
    size_t k = 0;

    for(int ii=i0; ii<i1; ++ii)
    for(int jj=j0; jj<j1; ++jj)
    {
    v[k] = mid ? p->A227*press(ii,jj) + (1.0-p->A227)*press_n(ii,jj) : press(ii,jj);
    vn[k++] = mid ? press_n(ii,jj) : press(ii,jj);
    }

    return true;
}
