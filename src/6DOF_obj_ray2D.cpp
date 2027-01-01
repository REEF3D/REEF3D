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

#include"6DOF_obj_2D.h"
#include"6DOF_geometry.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"fieldint.h"
#include<algorithm>
#include<array>
#include<atomic>
#include<cstdlib>
#include<thread>

void sixdof_obj_2D::ray_cast_2D(lexer *p, ghostcell *pgc)
{
    // X 411 3 (SFLOW, X 402 1): the hull of the pressure, smoothed with its depth, for the cells of all grids
    soft_on = soft_draft(p);
    if(soft_on)
    soft_build(p,pgc);

    // the cells of the level set, the draft and the pressure: the whole grid, or the window around the hull
    // (SFLOW on a device, ship_window); with the window the extent of the hull and the triangles the rays can hit come
    // from the transformation of the triangles (update_trimesh_2D: sixdof_geometry::transform_window)
    ship_window(p);

    // curvilinear grid (G 50): no rays along the grid lines (6DOF_obj_ray2D_curv.cpp)
    if(p->geo_curv==1)
    {
    ray_cast_2D_curv(p,pgc);
    return;
    }

	WSLICELOOP4
	{
        fsio(i,j)=1;
	    fs(i,j)=1.0e9;
        Rxmin(i,j)=1.0e9;
        Rxmax(i,j)=-1.0e9;
        Rymin(i,j)=1.0e9;
        Rymax(i,j)=-1.0e9;
        Ls(i,j) = 1.0e-6;
        Bs(i,j) = 1.0e-6;
        draft(i,j) = 0.0;
	}
	
    for(int rayiter=0; rayiter<2; ++rayiter)
    {
        if(rayiter==0)
        {
            ray_pass([&](int ts,int te){ray_cast_2D_io_x(p,pgc,ts,te);});
            ray_pass([&](int ts,int te){ray_cast_2D_io_ycorr(p,pgc,ts,te);});
        }
    
        if(rayiter==1)
        {
            pgc->gcslparax_int(p,fsio,1);
            
            ray_pass([&](int ts,int te){ray_cast_2D_x(p,pgc,ts,te);});
            ray_pass([&](int ts,int te){ray_cast_2D_y(p,pgc,ts,te);});
            // the draft: with X 411 2 from the volume of the hull (draft_volume), not from the rays
            if(volume_draft(p))
            continue;

            if(rbb)
            ray_cast_2D_z_window(p);

            else
            ray_cast_2D_z(p,pgc,0,tricount);
        }
    }
    
	WSLICELOOP4
    {
        if(fsio(i,j)==-1)
        fs(i,j) = -fabs(fs(i,j));
        
        if(fsio(i,j)==1)
        fs(i,j) = fabs(fs(i,j));
    }
    
	WSLICELOOP4
	{
		if(fs(i,j) > 10.0*p->DXM)
		fs(i,j) = 10.0*p->DXM;
		
		if(fs(i,j) < -10.0*p->DXM)
		fs(i,j) = -10.0*p->DXM;
	}
    
    WSLICELOOP4
	{
    if(Rxmax(i,j)>-1.0e9 && Rxmin(i,j)<1.0e9)
    Ls(i,j) = Rxmax(i,j)-Rxmin(i,j);
    
    if(Rymax(i,j)>-1.0e8 && Rymin(i,j)<1.0e8)
    Bs(i,j) = Rymax(i,j)-Rymin(i,j);
    }
    
	wgcsl(p,pgc,fs);

    if(!volume_draft(p))
    wgcsl(p,pgc,draft);

    // X 411 1: the draft continued outside the hull outline over the smoothing width of the patch
    if(p->X411==1)
    draft_extension(p,pgc);

    // X 411 2: the draft as the displaced volume of the hull on the cells
    if(volume_draft(p))
    draft_volume(p,pgc);

    rbb = false;
}

bool sixdof_obj::volume_draft(lexer *p)
{
    // X 411 2 and 3: ship waves (X 10 3) with the STL hull (X 400 10) on a Cartesian grid; else the draft at the cell centre
    return (p->X411==2 || p->X411==3) && p->X10==3 && p->X400==10 && p->j_dir==1 && p->geo_curv!=1;
}

void sixdof_obj_2D::draft_volume(lexer *p, ghostcell *pgc)
{
    for(i=wi0; i<wi1; ++i)
    for(j=wj0; j<wj1; ++j)
    draft(i,j) = 0.0;

    hull_volume(p,p->wd,wi0,wi1,wj0,wj1,rbb ? int(rlz.size()) : tricount,rbb ? rlz.data() : nullptr,draft,rbb ? ship_threads() : 0);

    // the friction: the hull as it is
    if(shape_on(p))
    {
        if(!draft0)
        draft0 = std::make_unique<slice4>(p);

        for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
        for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
        (*draft0)(ii,jj) = 0.0;

        soft_on = false;
        hull_volume(p,p->wd,wi0,wi1,wj0,wj1,rbb ? int(rlz.size()) : tricount,rbb ? rlz.data() : nullptr,*draft0,rbb ? ship_threads() : 0);
        soft_on = true;
    }

    wgcsl(p,pgc,draft);
}

void sixdof_obj::hull_volume(lexer *p, double wl, int a0, int a1, int b0, int b1, int num, const int *list,
                             slice &d, int threads)
{
    // X 411 2: the draft of a cell is the volume of the hull below the still water level on it, divided by the cell area,
    // instead of the draft at the cell centre times the smoothed step at the outline. The cells [a0,a1) x [b0,b1) of the
    // grid p (level 0 or a refinement patch) get the volume of the triangles added to d; list: the triangles below the
    // still water level, or nullptr for all.
    //
    // A hull sampled at the cell centres changes its volume and shape with its position between the grid lines. A moving
    // ship then sends out a wave with each grid line it passes: the frequency is U/dx, the wave length (c-U) dx/U ahead
    // and (c+U) dx/U astern, long waves on the grid for a slow ship. Here each element of the hull surface gives its
    // share of the volume to the 3 x 3 cells around it with the quadratic B-spline weights. Their sum is one, so the
    // displacement does not depend on the position, and the draft of a cell is a smooth function of time (C1).
    //
    // soft_on (X 411 3): the volume smoothed with the depth of the hull, 6DOF_obj_soft_draft.cpp; the same weights
    if(soft_on)
    {
    soft_volume(p,a0,a1,b0,b1,d);
    return;
    }

    if(a1<=a0 || b1<=b0 || num<=0)
    return;

    double **tx = tri_x, **ty = tri_y, **tz = tri_z;

    // the lower face of cell q is N[q]; beyond the cells the widths of the first and last cell go on
    const double *XN = p->XN + marge, *YN = p->YN + marge;

    auto cell = [](const double *N, int q0, int q1, double x, int &q, double &s)
    {
        if(x<N[q0])
        {
        const double f = (x-N[q0])/(N[q0+1]-N[q0]);
        const double r = floor(MAX(f,-9.0));
        q = q0 + int(r);
        s = f - r - 0.5;
        return;
        }

        if(x>=N[q1])
        {
        const double f = (x-N[q1])/(N[q1]-N[q1-1]);
        const double r = floor(MIN(f,9.0));
        q = q1 + int(r);
        s = f - r - 0.5;
        return;
        }

        q = MAX(MIN(q,q1-1),q0);
        while(x<N[q])
        --q;
        while(x>=N[q+1])
        ++q;
        s = (x-N[q])/(N[q+1]-N[q]) - 0.5;
    };

    struct pt {double x,y,d;};

    // the triangles that reach the cells: one cell outside them is far enough for the weights
    const double xs = XN[a0] - (XN[a0+1]-XN[a0]), xe = XN[a1] + (XN[a1]-XN[a1-1]);
    const double ys = YN[b0] - (YN[b0+1]-YN[b0]), ye = YN[b1] + (YN[b1]-YN[b1-1]);

    // the part of a triangle below the still water level, with the draft d at its corners
    auto wet = [&](int n, pt *g)
    {
        pt q[3];
        int m=0;

        for(int k=0; k<3; ++k)
        q[k] = {tx[n][k], ty[n][k], wl-tz[n][k]};

        if(q[0].d<=0.0 && q[1].d<=0.0 && q[2].d<=0.0)
        return 0;

        for(int k=0; k<3; ++k)
        {
            const pt &A=q[k], &B=q[(k+1)%3];

            if(A.d>=0.0)
            g[m++] = A;

            if((A.d>0.0 && B.d<0.0) || (A.d<0.0 && B.d>0.0))
            {
            const double f = A.d/(A.d-B.d);
            g[m++] = {A.x+f*(B.x-A.x), A.y+f*(B.y-A.y), 0.0};
            }
        }
        return m;
    };

    // projected area with the sign of the surface: outward normal down positive
    auto area = [](const pt &A, const pt &B, const pt &C)
    {
        return -0.5*((B.x-A.x)*(C.y-A.y) - (C.x-A.x)*(B.y-A.y));
    };

    // the sign of the volume, once: -1 for a surface with the normals inward
    pt g[4];

    if(volume_sign==0.0)
    {
        double sum=0.0;

        for(int n=0; n<tricount; ++n)
        {
            const int ng = wet(n,g);

            for(int k=1; k+1<ng; ++k)
            sum += area(g[0],g[k],g[k+1])*(g[0].d+g[k].d+g[k+1].d)/3.0;
        }

        if(sum==0.0)
        return;

        volume_sign = sum<0.0 ? -1.0 : 1.0;
    }

    // one over the widths of the cells
    std::vector<double> rx(a1-a0), ry(b1-b0);
    for(int q=a0; q<a1; ++q)
    rx[q-a0] = 1.0/(XN[q+1]-XN[q]);
    for(int q=b0; q<b1; ++q)
    ry[q-b0] = volume_sign/(YN[q+1]-YN[q]);

    auto out = [&](const pt &A, const pt &B, const pt &C)
    {
        return MAX3(A.x,B.x,C.x)<xs || MIN3(A.x,B.x,C.x)>xe || MAX3(A.y,B.y,C.y)<ys || MIN3(A.y,B.y,C.y)>ye;
    };

    typedef std::array<pt,3> elem;

    // the cells the volumes go to, V their first one, nj from one row to the next
    struct cells {int a0,a1,b0,b1; double *V; int nj;};

    // the elements of the stack, the last one first; those longer than lmax cells in halves (lmax 0.5: to the quadrature,
    // else to the list big in the same order, with their size in cells)
    auto run = [&](std::vector<elem> &stack, const cells &w, double lmax, std::vector<elem> *big, std::vector<double> *size)
    {
        int ic=a0, jc=b0;
        double s,t;

        // volume v at (x,y)
        auto put = [&](double x, double y, double v)
        {
            cell(XN,a0,a1,x,ic,s);
            cell(YN,b0,b1,y,jc,t);

            const double wx[3] = {0.5*(0.5-s)*(0.5-s), 0.75-s*s, 0.5*(0.5+s)*(0.5+s)};
            const double wy[3] = {0.5*(0.5-t)*(0.5-t), 0.75-t*t, 0.5*(0.5+t)*(0.5+t)};

            const int k0 = MAX(w.a0-ic+1,0), k1 = MIN(w.a1-ic+1,3);
            const int m0 = MAX(w.b0-jc+1,0), m1 = MIN(w.b1-jc+1,3);

            for(int a=k0; a<k1; ++a)
            {
            const int ii = ic+a-1;
            const double vx = v*wx[a]*rx[ii-a0];
            double *const D = w.V + long(ii-w.a0)*w.nj + (jc-1-w.b0);

            for(int c=m0; c<m1; ++c)
            D[c] += vx*wy[c]*ry[jc+c-1-b0];
            }
        };

        while(!stack.empty())
        {
            const elem T = stack.back();
            stack.pop_back();

            const double ar = area(T[0],T[1],T[2]);

            if(ar==0.0 || out(T[0],T[1],T[2]))
            continue;

            // the size of the cells at the element
            cell(XN,a0,a1,T[0].x,ic,s);
            cell(YN,b0,b1,T[0].y,jc,t);
            const int ix = MAX(MIN(ic,a1-1),a0), jy = MAX(MIN(jc,b1-1),b0);
            const double ex = rx[ix-a0], ey = fabs(ry[jy-b0]);

            // the longest edge in cells
            double lm=-1.0;
            int e=0;
            for(int k=0; k<3; ++k)
            {
            const pt &A=T[k], &B=T[(k+1)%3];
            const double l = MAX(fabs(B.x-A.x)*ex,fabs(B.y-A.y)*ey);

            if(l>lm)
            {
            lm = l;
            e = k;
            }
            }

            if(lm>lmax)
            {
            const pt &A=T[e], &B=T[(e+1)%3], &C=T[(e+2)%3];
            const pt M = {0.5*(A.x+B.x), 0.5*(A.y+B.y), 0.5*(A.d+B.d)};
            stack.push_back({A,M,C});
            stack.push_back({M,B,C});
            continue;
            }

            if(big!=nullptr)
            {
            big->push_back(T);
            size->push_back(size->back() + fabs(ar)*ex*ey + 0.1);
            continue;
            }

            // quadrature: three points inside; the centroid for a small element
            if(lm>0.15)
            for(int k=0; k<3; ++k)
            {
            const pt &A=T[k], &B=T[(k+1)%3], &C=T[(k+2)%3];
            put((4.0*A.x+B.x+C.x)/6.0, (4.0*A.y+B.y+C.y)/6.0, ar*(4.0*A.d+B.d+C.d)/18.0);
            }

            else
            put((T[0].x+T[1].x+T[2].x)/3.0, (T[0].y+T[1].y+T[2].y)/3.0, ar*(T[0].d+T[1].d+T[2].d)/3.0);
        }
    };

    std::vector<elem> stack, big;
    std::vector<double> size(1,0.0);
    const cells whole = {a0,a1,b0,b1,&d.V[(a0-p->imin)*p->jmax + b0-p->jmin],p->jmax};

    for(int m=0; m<num; ++m)
    {
        const int n = list!=nullptr ? list[m] : m;

        if(MAX3(tx[n][0],tx[n][1],tx[n][2])<xs || MIN3(tx[n][0],tx[n][1],tx[n][2])>xe
        || MAX3(ty[n][0],ty[n][1],ty[n][2])<ys || MIN3(ty[n][0],ty[n][1],ty[n][2])>ye)
        continue;

        const int ng = wet(n,g);

        for(int k=1; k+1<ng; ++k)
        stack.push_back({g[0],g[k],g[k+1]});

        if(threads<=0)
        run(stack,whole,0.5,nullptr,nullptr);

        else
        run(stack,whole,8.0,&big,&size);
    }

    if(threads<=0 || big.empty())
    return;

    // on threads: the elements in parts of the same size, each with its own cells, and the sum of the parts in their order.
    // The parts do not depend on the number of threads, nor does the sum
    const int NP = 16;

    double bx0=1.0e20, bx1=-1.0e20, by0=1.0e20, by1=-1.0e20;
    for(const elem &T : big)
    for(const pt &A : T)
    {
    bx0 = MIN(bx0,A.x);
    bx1 = MAX(bx1,A.x);
    by0 = MIN(by0,A.y);
    by1 = MAX(by1,A.y);
    }

    int q0=a0, q1=a0, m0=b0, m1=b0;
    double s;
    cell(XN,a0,a1,bx0,q0,s);
    cell(XN,a0,a1,bx1,q1,s);
    cell(YN,b0,b1,by0,m0,s);
    cell(YN,b0,b1,by1,m1,s);
    cells part = {MAX(q0-1,a0),MIN(q1+2,a1),MAX(m0-1,b0),MIN(m1+2,b1),nullptr,0};

    if(part.a1<=part.a0 || part.b1<=part.b0)
    return;

    part.nj = part.b1-part.b0;
    const size_t nc = size_t(part.a1-part.a0)*size_t(part.nj);
    vbuf.resize(nc*NP);

    const int T = MIN(threads,NP);
    std::atomic<int> next(0);

    sixdof_geometry::parallel(T,[&](int)
    {
        std::vector<elem> st;

        for(int q=next++; q<NP; q=next++)
        {
        cells w = part;
        w.V = vbuf.data() + nc*q;
        std::fill(w.V,w.V+nc,0.0);

        const double S = size.back();
        const size_t k0 = std::lower_bound(size.begin(),size.end()-1,S*double(q)/double(NP)) - size.begin();
        const size_t k1 = q==NP-1 ? big.size() : std::lower_bound(size.begin(),size.end()-1,S*double(q+1)/double(NP)) - size.begin();

            for(size_t k=k0; k<k1; ++k)
            {
            st.push_back(big[k]);
            run(st,w,0.5,nullptr,nullptr);
            }
        }
    });

    for(int ii=part.a0; ii<part.a1; ++ii)
    {
    double *const D = whole.V + long(ii-a0)*whole.nj + (part.b0-b0);
    const double *const B = vbuf.data() + size_t(ii-part.a0)*part.nj;

    for(int q=0; q<NP; ++q)
    for(int c=0; c<part.nj; ++c)
    D[c] += B[nc*q+c];
    }
}

void sixdof_obj_2D::draft_extension(lexer *p, ghostcell *pgc)
{
    // X 411 1 (STL draft, X 400 10): the cells outside the hull outline (fs > 0) within the smoothing width of the
    // pressure patch (fs < psi, psi = X41 dx as in Hsolidface_2D) take the draft of their neighbour closest to the
    // hull. The patch H(-fs,psi)*draft then goes to zero without the jump of about draft/2 at the hull side, and the
    // smoothing adds outside what it removes inside, so the hull section stays the same on grids of different
    // resolution (with draft = 0 outside, the section a grid sees changes by O(dx) with the position of the cell
    // centres relative to the hull side). Cartesian grids without mesh refinement (not in sflow_amr_ship).
    const int sweeps = int(p->X41) + 2;
    double psi,fmin,val;
    int changed;

    for(int q=0; q<sweeps; ++q)
    {
        changed = 0;

        WSLICELOOP4
        {
        psi = p->X41*(1.0/2.0)*(p->DXN[IP] + p->DYN[JP]);

            if(fs(i,j)>0.0 && fs(i,j)<psi && draft(i,j)<=0.0)
            {
            fmin = fs(i,j);
            val = 0.0;

            // the neighbour closest to the hull that has a draft
            if(draft(i-1,j)>0.0 && fs(i-1,j)<fmin)
            {
            fmin = fs(i-1,j);
            val = draft(i-1,j);
            }

            if(draft(i+1,j)>0.0 && fs(i+1,j)<fmin)
            {
            fmin = fs(i+1,j);
            val = draft(i+1,j);
            }

                if(p->j_dir==1)
                {
                if(draft(i,j-1)>0.0 && fs(i,j-1)<fmin)
                {
                fmin = fs(i,j-1);
                val = draft(i,j-1);
                }

                if(draft(i,j+1)>0.0 && fs(i,j+1)<fmin)
                {
                fmin = fs(i,j+1);
                val = draft(i,j+1);
                }
                }

                if(val>0.0)
                {
                draft(i,j) = val;
                ++changed;
                }
            }
        }

    pgc->gcsl_start4(p,draft,50);

    if(pgc->globalisum(changed)==0)
    break;
    }
}






//  a pass of the ray casting (io_x, io_ycorr, x, y) with the window over the triangles across the still water level, else
//  over all triangles
void sixdof_obj_2D::ray_pass(const std::function<void(int,int)> &f)
{
    if(rbb)
    {
    rl = &rlw;
    f(0,int(rl->size()));
    rl = nullptr;
    }

    else
    f(0,tricount);
}

//  the threads of the ship of the window (the transformation of the triangles, ray_cast_2D_z_window):
//  REEF3D_SFLOW_SHIP_THREADS; default with the semi-implicit step the cores, at most 4 (more were slower on the M3 Max),
//  so too with the explicit step where the ship moves after its stages (X 402 2/3, A 218 1), otherwise one (the ship runs while the device runs the whole step; with more threads the M3 Max ran
//  the ship and the step slower)
int sixdof_obj_2D::ship_threads() const
{
    static int n = -2;

    if(n==-2)
    {
    const char *e = getenv("REEF3D_SFLOW_SHIP_THREADS");
    n = e!=nullptr ? MAX(atoi(e),1) : -1;
    }

    if(n>0)
    return n;

    if(!wsi)
    return 1;

    const int hw = int(std::thread::hardware_concurrency());
    return MIN(MAX(hw,1),4);
}
