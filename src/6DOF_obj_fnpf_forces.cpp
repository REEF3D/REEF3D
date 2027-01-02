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

#include"6DOF_obj_fnpf.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include<algorithm>

bool sixdof_obj_fnpf::freeboard(lexer *p, double x, double y, double z) const
{
    return c0z + R_.col(2).dot(Eigen::Vector3d(x,y,z) - c_) > p->wd;
}

void sixdof_obj_fnpf::columns_box(lexer *p, double x0, double x1, double y0, double y1, int *box) const
{
    // the columns i box[0] .. box[1], j box[2] .. box[3] of the rank whose centres lie in the rectangle, and one more on
    // every side; none: box[1] < box[0]. Curvilinear grid (G 50): all columns
    box[0] = 0; box[1] = p->knox-1;
    box[2] = 0; box[3] = p->knoy-1;
    
    if(p->geo_curv==1)
    return;
    
    const double *const X = &p->XP[marge], *const Y = &p->YP[marge];
    
    box[0] = int(std::lower_bound(X,X+p->knox,x0)-X) - 1;
    box[1] = int(std::upper_bound(X,X+p->knox,x1)-X);
    
    if(p->j_dir==1)
    {
    box[2] = int(std::lower_bound(Y,Y+p->knoy,y0)-Y) - 1;
    box[3] = int(std::upper_bound(Y,Y+p->knoy,y1)-Y);
    }
    
    box[0] = MAX(box[0],0); box[1] = MIN(box[1],p->knox-1);
    box[2] = MAX(box[2],0); box[3] = MIN(box[3],p->knoy-1);
}

// The columns of the array (ghost columns too) that the hull can change: its rectangle and m more on every side, as
// indices of the rank. A hull beyond the rank leaves a strip at its edge. false: curvilinear grid (G 50)
bool sixdof_obj_fnpf::hull_window(const lexer *p, int m, int *box) const
{
    if(p->geo_curv==1)
    return false;
    
    double x0=1.0e20, x1=-1.0e20, y0=1.0e20, y1=-1.0e20;
    for(int n=0; n<tricount; ++n)
    for(int q=0; q<3; ++q)
    {
        x0 = MIN(x0,tri_x[n][q]); x1 = MAX(x1,tri_x[n][q]);
        y0 = MIN(y0,tri_y[n][q]); y1 = MAX(y1,tri_y[n][q]);
    }
    
    const double *const X = &p->XP[marge], *const Y = &p->YP[marge];
    
    box[0] = int(std::lower_bound(X,X+p->knox,x0)-X) - m;
    box[1] = int(std::upper_bound(X,X+p->knox,x1)-X) + m;
    box[2] = (p->j_dir==1) ? int(std::lower_bound(Y,Y+p->knoy,y0)-Y) - m : p->jmin;
    box[3] = (p->j_dir==1) ? int(std::upper_bound(Y,Y+p->knoy,y1)-Y) + m : p->jmin+p->jmax-1;
    
    box[0] = MAX(box[0],p->imin); box[1] = MIN(box[1],p->imin+p->imax-1);
    box[2] = MAX(box[2],p->jmin); box[3] = MIN(box[3],p->jmin+p->jmax-1);
    
    return true;
}

int sixdof_obj_fnpf::ray_cast_fnpf(lexer *p, fdm_fnpf *c, ghostcell *pgc, double *FBF, slice &foot, int lim, bool ghosts)
{
    // Vertical ray per sigma column: the z-crossings with the trimesh give an exact
    // inside/outside test (parity) for every sigma node of the column.
    // Marks FBF = n6DOF+1 inside the body (then face_cuts_fnpf: the parts of the cell faces that the hull
    // closes, -(n6DOF+1) at the nodes next to it) and foot = n6DOF+1 where the top node
    // (the free-surface node k=knoz) lies inside, i.e. the body footprint
    // (with X 27 n also columns with a body node within n layers below the top node and the
    // columns over a flooded deck with freeboard).
    // The caller zeroes FBF/foot beforehand and exchanges them afterwards.
    
    const double id = double(n6DOF+1);
    
    // the columns under the hull and one more on every side: with many bodies each covers a small part of the grid
    double x0=1.0e20, x1=-1.0e20, y0=1.0e20, y1=-1.0e20;
    for(int n=0; n<tricount; ++n)
    for(int q=0; q<3; ++q)
    {
        x0 = MIN(x0,tri_x[n][q]); x1 = MAX(x1,tri_x[n][q]);
        y0 = MIN(y0,tri_y[n][q]); y1 = MAX(y1,tri_y[n][q]);
    }
    
    int box[4];
    columns_box(p,x0,x1,y0,y1,box);
    const int ny = box[3]-box[2]+1;
    
    // sorted, unique crossings of the column rays (geometry core)
    vector<vector<double> > &hits = col_hits;
    
    georay.column_hits(p,tri_x,tri_y,tri_z,0,tricount,p->DXM,hits,box);
    
    const signed char *bm = (lim>=0) ? c->colmask : nullptr;
    int outside = 0;
    vector<int> forced;     // the nodes of X 27
    
    for(i=box[0]; i<=box[1]; ++i)
    for(j=box[2]; j<=box[3]; ++j)
    {
        vector<double> &h = hits[(i-box[0])*ny+j-box[2]];
        
        if(h.empty())
        continue;
        
        // a column beyond lim of the body columns of the last geometry that gets a body node (counted after the
        // column is done, below)
        const bool far = (bm!=nullptr && bm[IJ]>lim);
        
        FKLOOP
        if(p->flag7[FIJK]>0)
        {
            const double z = p->ZSN[FIJK];
            
            int cnt=0;
            for(size_t m=0; m<h.size(); ++m)
            if(h[m]>z)
            ++cnt;
            
            if(cnt%2==1)
            FBF[FIJK] = id;
        }
        
        // X 27 n: a body node within n sigma layers below the free-surface node puts the column
        // into the footprint, the nodes above it become body nodes. Where the hull side passes
        // (almost) through a column centre, the vertical ray grazes the wall: the free-surface
        // node lies just outside, a node one or two layers below just inside (sections that curve
        // in, a slight roll, pitch or yaw). Such a column carries the free surface one or two
        // nodes above a body node; its Fz and the kinematic condition are not resolved there:
        // W of 1-3 m/s, eta rises, the sigma nodes move into the sliver and the column blows up
        // within a few steps (smooth hull on a straight course at 1.18 m/s, the side of the
        // parallel midbody on a row of column centres after a slow sway and yaw drift).
        if(p->X27>0)
        {
            k = p->knoz;
            
            if(fabs(FBF[FIJK]-id)>0.5)
            for(int n=1; n<=p->X27; ++n)
            {
                k = p->knoz-n;
                
                if(k<0)
                break;
                
                if(p->flag7[FIJK]>0 && fabs(FBF[FIJK]-id)<0.5)
                {
                    for(k=p->knoz-n+1; k<=p->knoz; ++k)
                    if(p->flag7[FIJK]>0)
                    {
                    FBF[FIJK] = id;
                    forced.push_back(FIJK);
                    }
                    
                    break;
                }
            }
        }
        
        // X 27: a crest over a deck with freeboard (the forecastle of a ship that dives into a wave).
        // Opened, the column would hold a thin sheet of water that starts from the continuation of
        // the free surface and runs over the deck edge: a jet the potential flow on one column of
        // water cannot follow, the run ends in velocities of 100 m/s. The column stays a body
        // column, as if the sides of the hull went on upwards: no green water.
        if(p->X27>0)
        {
            k = p->knoz;
            
            if(fabs(FBF[FIJK]-id)>0.5)
            {
                double ztop = h[0];
                for(size_t m=1; m<h.size(); ++m)
                ztop = MAX(ztop,h[m]);
                
                if(p->ZSN[FIJK]>=ztop && freeboard(p,p->XP[IP],p->YP[JP],ztop))
                FKLOOP
                if(p->flag7[FIJK]>0 && p->ZSN[FIJK]>=ztop)
                {
                FBF[FIJK] = id;
                forced.push_back(FIJK);
                }
            }
        }
        
        // without X 27 the column opens: the height of the water over the deck, for the warning of fnpf_6DOF::geometry
        else if(deck_water>=0.0)
        {
            k = p->knoz;
            const double ztop = *std::max_element(h.begin(),h.end());
            
            if(p->flag7[FIJK]>0 && p->ZSN[FIJK]>ztop && freeboard(p,p->XP[IP],p->YP[JP],ztop))
            deck_water = MAX(deck_water,p->ZSN[FIJK]-ztop);
        }
        
        k = p->knoz;
        if(fabs(FBF[FIJK]-id)<0.5)
        foot(i,j) = id;
        
        if(far)
        FKLOOP
        if(fabs(FBF[FIJK]-id)<0.5)
        {
        ++outside;
        break;
        }
    }
    
    face_cuts_fnpf(p,c,FBF,forced,ghosts);
    
    return outside;
}

void sixdof_obj_fnpf::face_data_fnpf(lexer *p, fdm_fnpf *c, ghostcell *pgc, int mode, double *FBF, double *U, double *V, double *W, int lim, const int *box)
{
    // Neumann data of the hull, stored at the body nodes and the nodes next to it: the Laplace
    // assembly imposes d(f)/dx_face = (U,V,W).e_face on the closed part of every face (fnpf_body_bc).
    //  mode -1: rigid-body velocity           u_c + w x r     (Laplace for phi)
    //  mode -2: psi_0, the velocity-dependent part of the time derivative of phi:
    //           chi_on (one body): psi_0 = chi = phi_t + V.grad(phi), V = u_c + w x r, the time
    //           derivative following the body points. Its Neumann data on the rigid body are
    //           exactly  w x (w x r) + V x w  (from d/dt (grad(phi).n - V.n) = 0 along the body,
    //           grad(V.grad(phi)) = (V.grad)grad(phi) - w x grad(phi) for a rigid V): no second
    //           derivatives of phi, no m-terms to neglect
    //           otherwise psi_0 = phi_t with  w x (w x r)  (m-terms neglected)
    //           both with the acceleration of the prescribed DOFs (X 11 2), a + alpha x r: known, so it
    //           needs no unit mode; that of the free DOFs comes with the added mass
    //  mode 0-2: unit translation             e_j             (added-mass modes)
    //  mode 3-5: unit rotation                e_j x r
    
    const double id = double(n6DOF+1);
    const Eigen::Vector3d w(u_fb(3),u_fb(4),u_fb(5));
    const Eigen::Vector3d uc(u_fb(0),u_fb(1),u_fb(2));
    
    const signed char *bm = (lim>=0) ? c->colmask : nullptr;
    
    // box: the columns with a node of the body (fnpf_6DOF::geometry), nullptr: not known
    const int i0 = box!=nullptr ? box[0] : 0, i1 = box!=nullptr ? box[1] : p->knox-1;
    const int j0 = box!=nullptr ? box[2] : 0, j1 = box!=nullptr ? box[3] : p->knoy-1;
    
    for(i=i0; i<=i1; ++i)
    for(j=j0; j<=j1; ++j)
    if(bm==nullptr || bm[IJ]<=lim)
    FKLOOP
    if(fabs(fabs(FBF[FIJK])-id)<0.5)
    {
        const Eigen::Vector3d r(p->XP[IP]-c_(0), p->YP[JP]-c_(1), p->ZSN[FIJK]-c_(2));
        Eigen::Vector3d v;
        
        if(mode==-1)
        v = uc + w.cross(r);
        
        else if(mode==-2)
        {
        v = apre_.head<3>() + Eigen::Vector3d(apre_.tail<3>()).cross(r) + w.cross(w.cross(r));
        
        if(chi_on)
        v += (uc + w.cross(r)).cross(w);
        }
        
        else if(mode<3)
        {
        v.setZero();
        v(mode) = 1.0;
        }
        
        else
        {
        Eigen::Vector3d e = Eigen::Vector3d::Zero();
        e(mode-3) = 1.0;
        v = e.cross(r);
        }
        
        U[FIJK] = v(0);
        V[FIJK] = v(1);
        W[FIJK] = v(2);
    }
}

bool sixdof_obj_fnpf::chi_on = false;

void sixdof_obj_fnpf::chi_fsf(lexer *p, fdm_fnpf *c, slice &D, slice &foot, const signed char *mask, int lim)
{
    if(!chi_on)
    return;
    
    const Eigen::Vector3d w(u_fb(3),u_fb(4),u_fb(5));
    const Eigen::Vector3d uc(u_fb(0),u_fb(1),u_fb(2));
    
    FFILOOP4
    if((mask==nullptr || mask[IJ]<=lim) && foot(i,j)<0.5)
    {
        const Eigen::Vector3d r(p->XP[IP]-c_(0), p->YP[JP]-c_(1), p->ZSN[FIJK]-c_(2));
        const Eigen::Vector3d V = uc + w.cross(r);
        
        D(i,j) += V(0)*c->U[FIJK] + V(1)*c->V[FIJK] + V(2)*c->W[FIJK];
    }
}

void sixdof_obj_fnpf::chi_mean(lexer *p, ghostcell *pgc, slice &D, slice &foot)
{
    // X 18 tau: in a statistically steady state (steady manoeuvre, regular waves) the time mean
    // of the exact chi = d phi/dt following a body point is zero. Next to a moving
    // surface-piercing hull the free-surface data psi_D + V.grad(phi) are not: columns entering
    // and leaving the footprint leave a mean residual near the waterline, which biases the hull
    // pressure (in a steady turn a spurious drift-yaw interaction). The running mean of chi is kept on a body-frame grid around the
    // body (horizontal extent of the body plus 5 cells) and removed from the free-surface data
    // there. The mean is a second-order low-pass (two exponential stages with time constant
    // tau each): the oscillating part (waves, heave and pitch) is kept, at a frequency w the mean
    // takes up about 1/(w tau)^2 of it with a phase near 180 deg, i.e. no spurious damping. (A
    // first-order mean takes up 1/(w tau) at 90 deg, which acts as negative damping in heave and
    // pitch and made a free hull unstable.)
    if(!chi_on || p->X18<=0.0)
    return;
    
    const double psi = atan2(R_(1,0),R_(0,0));
    const double cp = cos(psi), sp = sin(psi);
    
    if(chim_nx==0)
    {
        // horizontal extent of the body in the body frame
        double xmin=1.0e20, xmax=-1.0e20, ymin=1.0e20, ymax=-1.0e20;
        for(int n=0; n<tricount; ++n)
        for(int q=0; q<3; ++q)
        {
            const double rx = tri_x[n][q]-c_(0), ry = tri_y[n][q]-c_(1);
            const double xb =  cp*rx + sp*ry;
            const double yb = -sp*rx + cp*ry;
            xmin = MIN(xmin,xb); xmax = MAX(xmax,xb);
            ymin = MIN(ymin,yb); ymax = MAX(ymax,yb);
        }
        xmin = pgc->globalmin(xmin); ymin = pgc->globalmin(ymin);
        xmax = pgc->globalmax(xmax); ymax = pgc->globalmax(ymax);
        
        chim_bx0 = xmin; chim_bx1 = xmax;
        chim_by0 = ymin; chim_by1 = ymax;
        
        chim_h = p->DXM;
        const double margin = 5.0*chim_h;
        chim_x0 = xmin - margin;
        chim_y0 = ymin - margin;
        chim_nx = int((xmax - xmin + 2.0*margin)/chim_h) + 2;
        chim_ny = int((ymax - ymin + 2.0*margin)/chim_h) + 2;
        chim_.assign(chim_nx*chim_ny,0.0);
        chim2_.assign(chim_nx*chim_ny,0.0);
    }
    
    // update once per time step (forces() is called in every stage)
    const bool update = (p->count != chim_count);
    chim_count = p->count;
    const double alpha = MIN(1.0, p->dt/p->X18);
    
    SLICELOOP4
    if(foot(i,j)<0.5)
    {
        const double rx = p->XP[IP]-c_(0), ry = p->YP[JP]-c_(1);
        const double xb =  cp*rx + sp*ry;
        const double yb = -sp*rx + cp*ry;
        const int bi = int(floor((xb - chim_x0)/chim_h + 0.5));
        const int bj = int(floor((yb - chim_y0)/chim_h + 0.5));
        
        if(bi<0 || bj<0 || bi>=chim_nx || bj>=chim_ny)
        continue;
        
        double &m1 = chim_[bj*chim_nx + bi];
        double &m2 = chim2_[bj*chim_nx + bi];
        
        if(update)
        {
        m1 += alpha*(D(i,j) - m1);
        m2 += alpha*(m1 - m2);
        }
        
        D(i,j) -= m2;
    }
    
    pgc->gcsl_start4(p,D,50);
}

void sixdof_obj_fnpf::chi_mean_patch(lexer *p, ghostcell *pgc, slice &D, slice &foot, int lev)
{
    // X 18 on a patch of level lev of FNPF mesh refinement: as chi_mean, with one body-frame grid
    // per level (cell size of the level, so it survives regridding) and the update once per time
    // step of the level (subcycling: once per finest step). Needs the body extent from the base
    // grid (chi_mean, called before the patches).
    if(!chi_on || p->X18<=0.0 || chim_nx==0 || lev<1)
    return;
    
    if((int)chim_lev_.size()<=lev)
    chim_lev_.resize(lev+1);
    
    chim_level &g = chim_lev_[lev];
    
    if(g.nx==0)
    {
        g.h = p->DXM;
        const double margin = 5.0*chim_h;
        g.x0 = chim_bx0 - margin;
        g.y0 = chim_by0 - margin;
        g.nx = int((chim_bx1 - chim_bx0 + 2.0*margin)/g.h) + 2;
        g.ny = int((chim_by1 - chim_by0 + 2.0*margin)/g.h) + 2;
        g.m1.assign(g.nx*g.ny,0.0);
        g.m2.assign(g.nx*g.ny,0.0);
    }
    
    const bool update = (p->simtime != g.t);
    const double dtu = (g.t>-1.0e19) ? p->simtime - g.t : p->dt;
    
    if(update)
    g.t = p->simtime;
    
    const double alpha = MIN(1.0, MAX(dtu,0.0)/p->X18);
    
    const double psi = atan2(R_(1,0),R_(0,0));
    const double cp = cos(psi), sp = sin(psi);
    
    SLICELOOP4
    if(foot(i,j)<0.5)
    {
        const double rx = p->XP[IP]-c_(0), ry = p->YP[JP]-c_(1);
        const double xb =  cp*rx + sp*ry;
        const double yb = -sp*rx + cp*ry;
        const int bi = int(floor((xb - g.x0)/g.h + 0.5));
        const int bj = int(floor((yb - g.y0)/g.h + 0.5));
        
        if(bi<0 || bj<0 || bi>=g.nx || bj>=g.ny)
        continue;
        
        double &m1 = g.m1[bj*g.nx + bi];
        double &m2 = g.m2[bj*g.nx + bi];
        
        if(update)
        {
        m1 += alpha*(D(i,j) - m1);
        m2 += alpha*(m1 - m2);
        }
        
        D(i,j) -= m2;
    }
    
    pgc->gcsl_start4(p,D,50);
}

void sixdof_obj_fnpf::forces_fnpf(lexer *p, fdm_fnpf *c, ghostcell *pgc, double *psi0, double **psi, bool computeA)
{
    // Pressure from Bernoulli with psi = phi_t split as psi = psi_0 + sum_j a_j psi_j:
    //   p = -rho*(psi_0 + 0.5|grad phi|^2) + rho*g*(wd - z)  - rho*sum_j a_j psi_j
    // (chi_on: psi_0 - V.grad(phi) instead of psi_0, see face_data_fnpf mode -2)
    // F_0 = -int p_0 N dS goes to Xe..Ne (with the acceleration of the prescribed DOFs, which psi_0 has; a_j: the
    // free DOFs only), the last term is -A a with
    //   A_ij = -rho int psi_j N_i dS,   N = (n, r x n),  n pointing into the fluid.
    // Integration over the trimesh clipped at the local free surface (as NHFLOW),
    // fluid quantities at the hull, from the water on its side (hull_point_set).
    
    fnpf_force_sum S;
    
    forces_fnpf_part(p,c,psi0,psi,computeA,S);
    forces_fnpf_set(p,pgc,S,computeA);
}

void sixdof_obj_fnpf::forces_fnpf_part(lexer *p, fdm_fnpf *c, double *psi0, double **psi, bool computeA, fnpf_force_sum &S)
{
    forces_fnpf_zero(p,S);
    
    // distributed loads (fluid_member): the hull forces binned along the member, this rank's part
    strips_collect_fnpf(true,computeA);
    
    forces_fnpf_sum(p,c,psi0,psi,computeA,nullptr,S);
    
    strips_collect_fnpf(false,false);
}

void sixdof_obj_fnpf::strips_collect_fnpf(bool on, bool computeA)
{
    strip_collect_ = on;
    
    if(on)
    external_strips_zero();
    
    if(on)
    strip_q_.assign(strip_n_>0 ? strip_n_ : 0,0.0);
    
    if(on && computeA)
    std::fill(strip_A_.begin(),strip_A_.end(),0.0);
}

void sixdof_obj_fnpf::forces_fnpf_zero(lexer *p, fnpf_force_sum &S)
{
    curr_time = p->simtime;
    
    for(int m=0; m<3; ++m)
    S.F[m] = S.Mo[m] = 0.0;
    
    for(int m=0; m<6; ++m)
    S.Fs[m] = S.Fm[m] = S.F1[m] = 0.0;
    
    S.area = S.phi = 0.0;
    
    for(int m=0; m<6; ++m)
    S.Fc[m] = S.Q[m] = 0.0;
    
    S.Rw[0] = S.Rw[1] = S.Mw[0] = S.Mw[1] = 0.0;
    
    S.tri.assign(mr_first ? 2*tricount : 0,0.0);
    
    for(int m=0; m<36; ++m)
    S.Am[m]=0.0;
    
    S.Atot=0.0;
    S.own=true;
}

void sixdof_obj_fnpf::forces_fnpf_sum(lexer *p, fdm_fnpf *c, double *psi0, double **psi, bool computeA,
                                 const std::function<bool(double,double)> *own, fnpf_force_sum &S)
{
    const double rho = p->W1;
    const double grav = fabs(p->W22);
    int i=0, j=0, k=0, n=0;     // not those of increment: several bodies at the same time (hull_threads)
    
    double *F = S.F;
    double *Mo = S.Mo;
    double *Am = S.Am;
    double &Atot = S.Atot;
    
    double vx[3],vy[3],vz[3];
    double px[4],py[4],pz[4];
    hull_point H;
    const bool mline = momentum_line_on(p);
    const Eigen::Vector3d ub(u_fb(0),u_fb(1),u_fb(2)), wb(u_fb(3),u_fb(4),u_fb(5)), none = Eigen::Vector3d::Zero();
    
    for(n=0; n<tricount; ++n)
    {     
        for(int q=0; q<3; ++q)
        {
            vx[q] = tri_x[n][q];
            vy[q] = tri_y[n][q];
            vz[q] = tri_z[n][q];
        }
        
		const double xc = (vx[0] + vx[1] + vx[2])/3.0;
		const double yc = (vy[0] + vy[1] + vy[2])/3.0;
        
        // ownership by the triangle centroid (decomposition in x and y only); with several
        // grids own() decides (rank box and the finest grid that holds the centroid)
        if(own!=nullptr)
        {
            if(!(*own)(xc,yc))
            continue;
        }
        else
        {
            if(!(xc >= p->originx && xc < p->endx))
            continue;
            
            if(p->j_dir==1 && !(yc >= p->originy && yc < p->endy))
            continue;
        }
        
        double nx = (vy[1] - vy[0])*(vz[2] - vz[0]) - (vy[2] - vy[0])*(vz[1] - vz[0]);
        double ny = (vx[2] - vx[0])*(vz[1] - vz[0]) - (vx[1] - vx[0])*(vz[2] - vz[0]); 
        double nz = (vx[1] - vx[0])*(vy[2] - vy[0]) - (vx[2] - vx[0])*(vy[1] - vy[0]);
        const double norm = sqrt(nx*nx + ny*ny + nz*nz);
        
        if(norm<1.0e-20)
        continue;
        
        nx /= norm;
        ny /= norm;
        nz /= norm;
        
        if(p->j_dir==0)
        {
            if(fabs(ny)>0.9)
            continue;
            
            ny = 0.0;
        }
        
        // A deck in the footprint (X 27): the free-surface node of its column lies above the deck, less
        // than X 27 layers or, for a deck with freeboard, at any height, and the column is a body
        // column up to the top: no water is solved there. eta is only the continuation of the free
        // surface around the body, e.g. of a crest higher than the deck, and Bernoulli with the filled
        // values gives a suction that lifts the body. Such a deck carries no load. Not concerned: a
        // deck under water in an open column, a face with fluid nodes or more of the body above it,
        // the sides of the hull (nz).
        bool deck = false;
        
        if(p->X27>0 && nz>0.7)
        {
            const double zc = (vz[0] + vz[1] + vz[2])/3.0;
            const int mmax = freeboard(p,xc,yc,zc) ? p->knoz : MIN(p->X27,p->knoz);
            
            // posc_i, posc_j
            const double *const XN = &p->XN[marge], *const YN = &p->YN[marge];
            if(xc>=XN[0] && xc<XN[p->knox] && (p->j_dir==0 || (yc>=YN[0] && yc<YN[p->knoy])))
            {
            i = int(std::upper_bound(XN,XN+p->knox,xc)-XN) - 1;
            j = p->j_dir==1 ? int(std::upper_bound(YN,YN+p->knoy,yc)-YN) - 1 : 0;
            }
            else if(!hull_par)
            {
            i = p->posc_i(xc);
            j = p->j_dir==1 ? p->posc_j(yc) : 0;
            }
            else
            {
            hull_odd = true;
            return;
            }
            
            for(int m=0; m<=mmax; ++m)
            {
                k = p->knoz-m;
                
                if(p->ZSN[FIJK]<=zc)
                {
                deck = (m>0);
                break;
                }
                
                if(c->FBF[FIJK]<0.5)
                break;
            }
            
            if(deck && !mline)
            continue;
        }
        
        const double fsf_z = p->wd + hull_slice(p,c->eta,xc,yc);
        
        // wetted part z <= fsf_z; wl: the corner where its boundary leaves the triangle along the free surface
        int np=0, wl=-1;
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
            
            if(in_q != in_r)
            {
                const double t = (fsf_z - vz[q])/(vz[r] - vz[q]);
                px[np] = vx[q] + t*(vx[r] - vx[q]);
                py[np] = vy[q] + t*(vy[r] - vy[q]);
                pz[np] = vz[q] + t*(vz[r] - vz[q]);
                
                if(in_q)
                wl = np;
                
                ++np;
            }
        }
        
        if(np<3)
        continue;
        
        // momentum_line: the potential times the motions along the waterline, for a deck without load along its other edges
        if(mline)
        {
            for(int e=0; e<np; ++e)
            if((e==wl)!=deck)
            {
                const int r = (e+1)%np;
                momentum_line(p,c,Eigen::Vector3d(px[e],py[e],pz[e]),Eigen::Vector3d(px[r],py[r],pz[r]),
                              Eigen::Vector3d(nx,ny,nz),deck ? 1.0 : -1.0,S);
            }
            
            if(deck)
            continue;
        }
        
        // momentum_rate: the potential at the centroid
        const Eigen::Vector3d nt(nx,ny,nz), xt(xc,yc,(vz[0]+vz[1]+vz[2])/3.0), rt = xt-c_;
        const bool wet = mr_first && p->geo_curv==0 && xt(2)<=fsf_z;
        double fit = 0.0, chit = 0.0;
        
        if(wet)
        {
            hull_point_set(p,c,xt,nt,H);
            fit = H.value(c->Fi,ub + wb.cross(rt));
            S.tri[2*n] = fit;
            S.tri[2*n+1] = 1.0;
            fit = (int)mr_phi.size()==2*tricount && mr_phi[2*n+1]>0.5 ? fit-mr_phi[2*n] : 0.0;
            
            // the derivative at the same point
            const Eigen::Vector3d Vt = ub + wb.cross(rt);
            Eigen::Vector3d dV = apre_.head<3>() + Eigen::Vector3d(apre_.tail<3>()).cross(rt) + wb.cross(wb.cross(rt));
            
            if(chi_on)
            dV += Vt.cross(wb);
            
            chit = H.value(psi0,dV);
            
            if(!chi_on)
            chit += Vt(0)*H.value(c->U,none) + Vt(1)*H.value(c->V,none) + Vt(2)*H.value(c->W,none);
        }
        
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
            
            const double mx[3] = {0.5*(ax + bx), 0.5*(bx + cx), 0.5*(cx + ax)};
            const double my[3] = {0.5*(ay + by), 0.5*(by + cy), 0.5*(cy + ay)};
            const double mz[3] = {0.5*(az + bz), 0.5*(bz + cz), 0.5*(cz + az)};
            double pq[3];
            double pqm[6][3];   // strips: the pressure of the unit accelerations
            
            for(int q=0; q<3; ++q)
            {
                const Eigen::Vector3d xh(mx[q],my[q],mz[q]), rh = xh - c_, nh(nx,ny,nz);
                const Eigen::Vector3d Vh = ub + wb.cross(rh);       // the hull
                Eigen::Vector3d dV = apre_.head<3>() + Eigen::Vector3d(apre_.tail<3>()).cross(rh) + wb.cross(wb.cross(rh));
                
                if(chi_on)
                dV += Vh.cross(wb);
                
                if(p->geo_curv==0)
                hull_point_set(p,c,xh,nh,H);
                
                // f at the hull, G: the gradient that the hull prescribes (face_data_fnpf)
                auto at = [&](double *f, const Eigen::Vector3d &G) -> double
                {
                    return p->geo_curv==0 ? H.value(f,G) : p->ccipol7V(f, c->WL, c->bed, mx[q], my[q], mz[q]);
                };
                
                // the velocity, with the normal component of the hull
                double uval = at(c->U,none);
                double vval = at(c->V,none);
                double wval = at(c->W,none);
                
                if(p->geo_curv==0 && H.n>0)
                {
                const double dn = Vh.dot(nh) - (uval*nx + vval*ny + wval*nz);
                uval += dn*nx;
                vval += dn*ny;
                wval += dn*nz;
                }
                
                const double ps0  = at(psi0,dV);
                
                // chi_on: phi_t = chi - V.grad(phi) with V the rigid-body velocity at the hull
                const double vgp = chi_on ? Vh(0)*uval + Vh(1)*vval + Vh(2)*wval : 0.0;
                
                const double pres = -rho*(ps0 - vgp + 0.5*(uval*uval + vval*vval + wval*wval)) 
                                  + rho*grav*(p->wd - mz[q]);
                
                const double wgt = A_sub/3.0;
                pq[q] = pres;
                
                const double fx = -pres*wgt*nx;
                const double fy = -pres*wgt*ny;
                const double fz = -pres*wgt*nz;
                
                const double rx = mx[q] - c_(0);
                const double ry = my[q] - c_(1);
                const double rz = mz[q] - c_(2);
                
                F[0] += fx;
                F[1] += fy;
                F[2] += fz;
                
                Mo[0] += ry*fz - rz*fy;
                Mo[1] += rz*fx - rx*fz;
                Mo[2] += rx*fy - ry*fx;
                
                if(wet)
                {
                    const Eigen::Vector3d g = rho*wgt*chit*nh;
                    const Eigen::Vector3d h = rho*wgt*fit*nh, b = rh.cross(g), e = rh.cross(h);
                    
                    for(int m=0; m<3; ++m)
                    {
                    S.Fc[m]   += g(m);
                    S.Fc[3+m] += b(m);
                    S.Q[m]    += h(m);
                    S.Q[3+m]  += e(m);
                    }
                }
                
                // the part that momentum_sum replaces, rho/2 |u|^2 (chi_on: rho (|u|^2/2 - V.u)), and what stays of
                // it at the hull
                {
                    const double q2 = 0.5*rho*(uval*uval + vval*vval + wval*wval)*wgt;
                    const double qs = q2 - (mline ? rho*vgp*wgt : 0.0);
                    
                    if(strip_collect_ && strip_n_>0)
                    {
                    const int ks = int(floor((xh - strip_a_).dot(strip_e_)*strip_n_/strip_L_));
                    strip_q_[MAX(0,MIN(ks,strip_n_-1))] += q2;
                    }
                    
                    for(int m=0; m<3; ++m)
                    {
                    S.Fs[m]   += qs*nh(m);
                    S.Fs[3+m] += qs*rh.cross(nh)(m);
                    }
                    
                    if(mline)
                    {
                        // phi n.rot(xi x V) for the motions xi = e_m and e_m x r
                        const double fi = at(c->Fi,Vh);
                        const Eigen::Vector3d a = wb.cross(nh), b = Vh.cross(nh) + rh.cross(a);
                        S.phi += fi*wgt;
                        S.Mw[0] -= rho*fi*wgt*nx;
                        S.Mw[1] -= rho*fi*wgt*ny;
                        
                        for(int m=0; m<3; ++m)
                        {
                        S.Fm[m]   += rho*fi*wgt*a(m);
                        S.Fm[3+m] += rho*fi*wgt*b(m);
                        S.F1[m]   += rho*wgt*a(m);
                        S.F1[3+m] += rho*wgt*b(m);
                        }
                    }
                    
                    else
                    {
                        const Eigen::Vector3d g = rho*Vh.dot(nh)*wgt*Eigen::Vector3d(uval,vval,wval), b = rh.cross(g);
                        
                        for(int m=0; m<3; ++m)
                        {
                        S.Fm[m]   += g(m);
                        S.Fm[3+m] += b(m);
                        }
                    }
                }
                
                if(computeA)
                {
                    const double N[6] = {nx, ny, nz, ry*nz - rz*ny, rz*nx - rx*nz, rx*ny - ry*nx};
                    
                    for(int jj=0; jj<6; ++jj)
                    if(psi[jj]!=nullptr)
                    {
                        Eigen::Vector3d e = Eigen::Vector3d::Zero();
                        e(jj%3) = 1.0;
                        const double pj = at(psi[jj],!S.own ? none : (jj<3 ? e : Eigen::Vector3d(e.cross(rh))));
                        pqm[jj][q] = -rho*pj;
                        
                        for(int ii=0; ii<6; ++ii)
                        Am[ii*6+jj] += -rho*pj*N[ii]*wgt;
                    }
                }
            }
            
            if(strip_collect_)
            {
                const double ta[3] = {ax,ay,az}, tb[3] = {bx,by,bz}, tc[3] = {cx,cy,cz};
                external_strips_tri(ta,tb,tc,pq,nx,ny,nz);
                
                if(computeA && strip_n_>0)
                for(int jj=0; jj<6; ++jj)
                if(psi[jj]!=nullptr)
                external_strips_tri(ta,tb,tc,pqm[jj],nx,ny,nz,strip_A_.data()+jj*3*strip_n_);
            }
            
            Atot += A_sub;
        }
	}
    
    momentum_sum(p,c,own,S);
}

void sixdof_obj_fnpf::forces_fnpf_set(lexer *p, ghostcell *pgc, fnpf_force_sum &S, bool computeA)
{
    double *F = S.F;
    double *Mo = S.Mo;
    double *Am = S.Am;
    double Atot = S.Atot;
    
    Atot = pgc->globalsum(Atot);
    
    for(int m=0; m<3; ++m)
    {
    F[m]  = pgc->globalsum(F[m]);
    Mo[m] = pgc->globalsum(Mo[m]);
    }
    
    // rho/2 |u|^2 from the momentum of the water around the body instead of the pressure on the hull
    for(int m=0; m<6; ++m)
    {
    S.Fs[m] = pgc->globalsum(S.Fs[m]);
    S.Fm[m] = pgc->globalsum(S.Fm[m]);
    S.F1[m] = pgc->globalsum(S.F1[m]);
    }
    S.area = pgc->globalsum(S.area);
    S.phi  = pgc->globalsum(S.phi);
    
    // a constant in phi has no part in the loads: without its mean over the hull
    if(Atot>0.0)
    for(int m=0; m<6; ++m)
    S.Fm[m] -= S.phi/Atot*S.F1[m];
    
    const double beta = momentum_blend(p,S);
    double dF[6];
    
    momentum_rate(p,pgc,S,beta);
    
    for(int m=0; m<6; ++m)
    dF[m] = beta*(S.Fm[m]-S.Fs[m]) - mr_w*mr_E2[m];
    
    for(int m=0; m<3; ++m)
    {
    F[m]  += dF[m];
    Mo[m] += dF[3+m];
    }
    
    // the strips: the difference in proportion to their part of rho/2 |u|^2
    if(strip_n_>0 && (int)strip_q_.size()==strip_n_)
    {
        double qs=0.0;
        for(double q : strip_q_)
        qs += q;
        qs = pgc->globalsum(qs);
        
        if(qs>0.0)
        for(int ks=0; ks<strip_n_; ++ks)
        for(int m=0; m<3; ++m)
        strip_F_[3*ks+m] += dF[m]*strip_q_[ks]/qs;
        
        strip_q_.clear();
    }
    
    // X 27: the water on the decks
    for(int m=0; m<3; ++m)
    {
    F[m]  += dk_F[m];
    Mo[m] += dk_F[3+m];
    }
    
    if(p->mpirank==0)
    deck_strips();
    
    if(p->j_dir==0)
    F[1] = Mo[0] = Mo[2] = 0.0;
    
    Fx = F[0];
    Fy = F[1];
    Fz = F[2];
    
    Xe = F[0] + p->W20*Mass_fb;
    Ye = F[1] + p->W21*Mass_fb;
    Ze = F[2] + p->W22*Mass_fb;
    Ke = Mo[0];
    Me = Mo[1];
    Ne = Mo[2];
    
    if(computeA)
    {
        for(int m=0; m<36; ++m)
        Am[m] = pgc->globalsum(Am[m]);
        
        for(int ii=0; ii<6; ++ii)
        for(int jj=0; jj<6; ++jj)
        {
        Aadd_(ii,jj) = 0.5*(Am[ii*6+jj] + Am[jj*6+ii]);
        Araw_(ii,jj) = (p->j_dir==0 && (ii==1 || ii==3 || ii==5)) ? 0.0 : Am[ii*6+jj];
        }
        
        am_on_ = true;
    }
    
    for(int ii=0; ii<6; ++ii)
    amfree_[ii] = !p_fixed_dof(p,ii);
    
    (void)Atot;
}

void sixdof_obj_fnpf::added_mass_block_fnpf(lexer *p, fdm_fnpf *c, ghostcell *pgc, double *zero, double **psi,
                                            Eigen::Matrix<double,6,6> &A)
{
    // A_ij(ii,jj) = -rho int_{S_i} psi_jj N_ii dS: load on this body (rows) from the unit
    // acceleration jj of another body (psi), with the hull sampling of forces_fnpf; the
    // pressure part is evaluated with psi_0 = 0 and not used
    fnpf_force_sum S;
    forces_fnpf_zero(p,S);

    S.own = false;
    
    forces_fnpf_sum(p,c,zero,psi,true,nullptr,S);

    added_mass_from_sum(pgc,S,A);
}

void sixdof_obj_fnpf::added_mass_from_sum(ghostcell *pgc, fnpf_force_sum &S, Eigen::Matrix<double,6,6> &A)
{
    for(int m=0; m<36; ++m)
    S.Am[m] = pgc->globalsum(S.Am[m]);

    for(int ii=0; ii<6; ++ii)
    for(int jj=0; jj<6; ++jj)
    A(ii,jj) = S.Am[ii*6+jj];
}
