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

#include"6DOF_geometry.h"
#include"6DOF_deform.h"
#include"lexer.h"
#include"ghostcell.h"
#include"geo_primitive.h"
#include<math.h>
#include<algorithm>
#include<condition_variable>
#include<functional>
#include<mutex>
#include<thread>
#include<vector>

sixdof_geometry::sixdof_geometry(int number) : id(number), tri_x(nullptr), tri_y(nullptr), tri_z(nullptr),
                                               tri_x0(nullptr), tri_y0(nullptr), tri_z0(nullptr),
                                               tricount(0), entity_count(0), entity_sum(0),
                                               tstart(nullptr), tend(nullptr), holes_closed(false), amr_hfac(1.0), amr_vfac(1.0),
                                               tri_switch(nullptr), tri_switch_local(nullptr),
                                               tricount_local(0), tricount_local_list(nullptr), tricount_local_displ(nullptr),
                                               tricount_switch_total(0), n(0), q(0)
{
}

sixdof_geometry::~sixdof_geometry()
{
}

// ---------------------------------------------------------------------------------------------
// set-up
// ---------------------------------------------------------------------------------------------

void sixdof_geometry::allocate(lexer *p)
{
    double U,ds,r,snum,trisum;
    
    entity_sum = p->X110 + p->X131 + p->X132 + p->X133 + p->X153 + p->X163 + p->X164 + p->X170 + p->X171 + p->X172;
    
	tricount=0;
    entity_count=0;
    trisum=0;
    
    // box
    trisum+=12*p->X110;
    
    // cylinder_x   
    r=p->X131_rad;
	U = 2.0 * PI * r;
	ds = 0.75*p->dx;      // segment length 0.75 dx
	snum = MAX(int(U/ds),8);
	trisum+=5*(snum+1)*p->X131;
    
    // cylinder_y
    r=p->X132_rad;
	U = 2.0 * PI * r;
	ds = 0.75*p->dx;      // segment length 0.75 dx
	snum = MAX(int(U/ds),8);
	trisum+=5*(snum+1)*p->X132;
    
    // cylinder_z
    r=p->X133_rad;
	U = 2.0 * PI * r;
	ds = 0.75*p->dx;      // segment length 0.75 dx
	snum = MAX(int(U/ds),8);
    trisum+=5*(snum+1)*p->X133;
    
    // wedge sym
    trisum+=12*p->X153;
    
    // wedge
    trisum+=8*p->X163;
    
    // hexahedron
    trisum+=12*p->X164;
    
    // piston
    trisum+=12*p->X170;
    
    // double flap
    trisum+=28*p->X172;
    
    // STL
    if(p->X180==1)
    entity_sum=1;
    
    p->Darray(tri_x,trisum,3);
	p->Darray(tri_y,trisum,3);
	p->Darray(tri_z,trisum,3);
    p->Darray(tri_x0,trisum,3);
	p->Darray(tri_y0,trisum,3);
	p->Darray(tri_z0,trisum,3);    	
	
	p->Iarray(tstart,entity_sum);
	p->Iarray(tend,entity_sum);
}

void sixdof_geometry::primitives(lexer *p, ghostcell *pgc)
{
    int qn;
    int entity=0;
    
    // Several bodies (X 20 > 1) without STL files: as many shapes as bodies, one for each, in the order X 110, X 131, X 132,
    // X 133, X 153, X 163, X 164, and the shapes of one kind in the order of the control file. Every body took all of the
    // shapes before (but for the ship waves of SFLOW), so two boxes were two bodies of both boxes in the same place
    const bool ships = ((p->A10==2 || p->A10==5) && p->X10==3);
    const int shapes = p->X110 + p->X131 + p->X132 + p->X133 + p->X153 + p->X163 + p->X164;
    const bool several = (p->X20>1 && shapes>0 && p->X180!=1 && !ships);
    
    if(several && shapes!=p->X20)
    {
        if(p->mpirank==0 && id==0)
        cout<<endl<<"!!! 6DOF: X 20 "<<p->X20<<" bodies need as many shapes (X 110, X 131-133, X 153, X 163, X 164), one for each: "
            <<shapes<<" given; bodies of several shapes with STL files (X 180 1) !!!"<<endl<<endl;
        
        pgc->final(true);
    }
    
    auto mine = [&]() {return !several || entity++==id;};
    
	for(qn=0;qn<p->X110;++qn)
    // ship waves with several ships (X 10 3, X 20): one box each
    if((!ships || p->X20<=1 || qn==id) && mine())
    {
        box(p,qn);
        ++entity_count;
    }
	
    for(qn=0;qn<p->X131;++qn)
    if(mine())
    {
        cylinder_x(p,qn);
        ++entity_count;
    }
	
	for(qn=0;qn<p->X132;++qn)
    if(mine())
    {
        cylinder_y(p,qn);
        ++entity_count;
    }
	
	for(qn=0;qn<p->X133;++qn)
    if(mine())
    {
        cylinder_z(p,qn);
        ++entity_count;
    }
	
	for(qn=0;qn<p->X153;++qn)
    if(mine())
    {
        wedge_sym(p,qn);
        ++entity_count;
    }
	
    for(qn=0;qn<p->X163;++qn)
    if(mine())
    {
        wedge(p,qn);
        ++entity_count;
    }
    
    for(qn=0;qn<p->X164;++qn)
    if(mine())
    {
        hexahedron(p,qn);
        ++entity_count;
    }
    
    if(several)
    entity_sum = entity_count;
}

void sixdof_geometry::refine(lexer *p, ghostcell *pgc)
{
    // X 185 1-3: split triangles larger than the grid
    // X 185 4  : re-triangulation towards the local grid spacing that keeps the shape of the STL (flat
    //            faces and straight edges are remeshed, curved parts keep their triangles)
    // X 185 5  : re-triangulation matching the local grid spacing, the surface approximated; a remeshed
    //            surface that does not keep the volume of the closed body (thin walls) is rejected, the
    //            input triangles are then split as with X 185 1
    if(p->X185==4 || p->X185==5)
    {
        if(geometry_remesh(p,pgc))
        geometry_refinement(p,pgc);
    }
    
    else
    geometry_refinement(p,pgc);
}

// ---------------------------------------------------------------------------------------------
// primitives
// ---------------------------------------------------------------------------------------------

void sixdof_geometry::box(lexer *p, int qn)
{
	tstart[entity_count]=tricount;
    geo_primitive::box(tri_x,tri_y,tri_z,tricount,p->X110_xs[qn],p->X110_xe[qn],p->X110_ys[qn],p->X110_ye[qn],p->X110_zs[qn],p->X110_ze[qn]);
	tend[entity_count]=tricount;
}

void sixdof_geometry::cylinder_x(lexer *p, int qn)
{
    // segment length 0.75 dx
	const int snum = geo_primitive::segments(p->X131_rad,0.75*p->dx,8);
	tstart[entity_count]=tricount;
	geo_primitive::cylinder_x(tri_x,tri_y,tri_z,tricount,p->X131_yc,p->X131_zc,p->X131_xc-0.5*p->X131_h,p->X131_xc+0.5*p->X131_h,p->X131_rad,snum);
	tend[entity_count]=tricount;
}

void sixdof_geometry::cylinder_y(lexer *p, int qn)
{
	const int snum = geo_primitive::segments(p->X132_rad,0.75*p->dx,8);
	tstart[entity_count]=tricount;
	geo_primitive::cylinder_y(tri_x,tri_y,tri_z,tricount,p->X132_xc,p->X132_zc,p->X132_yc-0.5*p->X132_h,p->X132_yc+0.5*p->X132_h,p->X132_rad,snum);
	tend[entity_count]=tricount;
}

void sixdof_geometry::cylinder_z(lexer *p, int qn)
{
	const int snum = geo_primitive::segments(p->X133_rad,0.75*p->dx,8);
	tstart[entity_count]=tricount;
	geo_primitive::cylinder_z(tri_x,tri_y,tri_z,tricount,p->X133_xc,p->X133_yc,p->X133_zc-0.5*p->X133_h,p->X133_zc+0.5*p->X133_h,p->X133_rad,snum);
	tend[entity_count]=tricount;
}

void sixdof_geometry::wedge_sym(lexer *p, int qn)
{
	tstart[entity_count]=tricount;
    geo_primitive::wedge_sym(tri_x,tri_y,tri_z,tricount,p->X153_xs,p->X153_xe,p->X153_ys,p->X153_ye,p->X153_zs,p->X153_ze);
	tend[entity_count]=tricount;
}

void sixdof_geometry::wedge(lexer *p, int qn)
{
    const double v[18] = {p->X163_x1[qn], p->X163_y1[qn], p->X163_z1[qn], p->X163_x2[qn], p->X163_y2[qn], p->X163_z2[qn], p->X163_x3[qn], p->X163_y3[qn], p->X163_z3[qn], p->X163_x4[qn], p->X163_y4[qn], p->X163_z4[qn], p->X163_x5[qn], p->X163_y5[qn], p->X163_z5[qn], p->X163_x6[qn], p->X163_y6[qn], p->X163_z6[qn]};
	tstart[entity_count]=tricount;
    geo_primitive::wedge(tri_x,tri_y,tri_z,tricount,v);
    tend[entity_count]=tricount;
}

void sixdof_geometry::hexahedron(lexer *p, int qn)
{
    const double v[24] = {p->X164_x1[qn], p->X164_y1[qn], p->X164_z1[qn], p->X164_x2[qn], p->X164_y2[qn], p->X164_z2[qn], p->X164_x3[qn], p->X164_y3[qn], p->X164_z3[qn], p->X164_x4[qn], p->X164_y4[qn], p->X164_z4[qn], p->X164_x5[qn], p->X164_y5[qn], p->X164_z5[qn], p->X164_x6[qn], p->X164_y6[qn], p->X164_z6[qn], p->X164_x7[qn], p->X164_y7[qn], p->X164_z7[qn], p->X164_x8[qn], p->X164_y8[qn], p->X164_z8[qn]};
	tstart[entity_count]=tricount;
    geo_primitive::hexahedron(tri_x,tri_y,tri_z,tricount,v);
    tend[entity_count]=tricount;
}

// ---------------------------------------------------------------------------------------------
// pose
// ---------------------------------------------------------------------------------------------

void sixdof_geometry::store_body_frame(const Eigen::Vector3d &c)
{
	for(n=0; n<tricount; ++n)
	{
        for(int q=0; q<3; q++)
        {        
            tri_x0[n][q] = tri_x[n][q] - c(0);
            tri_y0[n][q] = tri_y[n][q] - c(1);
            tri_z0[n][q] = tri_z[n][q] - c(2);
        }
    }
}

void sixdof_geometry::rotate(double phi, double theta, double psi, const Eigen::Vector3d &c)
{
    for (n=0; n<tricount; ++n)
    for (int q=0; q<3; ++q)
    rotation_tri(phi,theta,psi,tri_x[n][q],tri_y[n][q],tri_z[n][q],c(0),c(1),c(2));
}

void sixdof_geometry::transform(const Eigen::Matrix3d &R, const Eigen::Vector3d &c)
{
	for(n=0; n<tricount; ++n)
	{
        for(int q=0; q<3; q++)
        {
            Eigen::Vector3d point(tri_x0[n][q], tri_y0[n][q], tri_z0[n][q]);
            
            // displacement of the deformation in the body frame (axial and lateral)
            if(deform!=nullptr)
            {
            const int l = deform->lateral();
            double dx, dl;
            deform->displacement(point(0),point(l),dx,dl);
            point(0) += dx;
            point(l) += dl;
            }
					
            point = R*point;
        
            tri_x[n][q] = point(0) + c(0);
            tri_y[n][q] = point(1) + c(1);
            tri_z[n][q] = point(2) + c(2);
        }
	}
}

namespace
{
    //  threads that stay for the run: job(k) on k = 0..n-1, 0 on the calling thread
    class geometry_pool
    {
    public:
        ~geometry_pool()
        {
            {
                std::lock_guard<std::mutex> g(m);
                stop=true;
            }
            cv.notify_all();
            for(std::thread &t : th) t.join();
        }

        void run(int n, const std::function<void(int)> &job)
        {
            if(n<=1)
            {
                job(0);
                return;
            }

            while((int)th.size()<n-1)
            {
                const int k=(int)th.size()+1;
                th.emplace_back([this,k](){work(k);});
            }

            {
                std::lock_guard<std::mutex> g(m);
                fn=&job;
                active=n;
                left=n-1;
                ++gen;
            }
            cv.notify_all();

            job(0);

            std::unique_lock<std::mutex> g(m);
            cvd.wait(g,[this](){return left==0;});
            fn=nullptr;
        }

    private:
        void work(int k)
        {
            int seen=0;

            for(;;)
            {
                const std::function<void(int)> *f=nullptr;
                {
                    std::unique_lock<std::mutex> g(m);
                    cv.wait(g,[&](){return stop || gen!=seen;});
                    if(stop)
                    return;
                    seen=gen;
                    if(k<active)
                    f=fn;
                }

                if(f!=nullptr)
                {
                    (*f)(k);
                    std::lock_guard<std::mutex> g(m);
                    if(--left==0)
                    cvd.notify_all();
                }
            }
        }

        std::vector<std::thread> th;
        std::mutex m;
        std::condition_variable cv, cvd;
        const std::function<void(int)> *fn=nullptr;
        int gen=0, active=0, left=0;
        bool stop=false;
    };

    geometry_pool &pool()
    {
        static geometry_pool p;
        return p;
    }
}

void sixdof_geometry::parallel(int n, const std::function<void(int)> &job)
{
    pool().run(n,job);
}

void sixdof_geometry::transform_window(const Eigen::Matrix3d &R, const Eigen::Vector3d &c, double wl, double wu, int threads,
                                       double &xs, double &xe, double &ys, double &ye, std::vector<int> &lw, std::vector<int> &lz)
{
    const int T=std::max(1,std::min(threads,tricount/1000+1));
    const bool id=(R==Eigen::Matrix3d::Identity());
    std::vector<double> bb(4*T);
    std::vector<std::vector<int>> pw(T), pz(T);

    pool().run(T,[&](int t)
    {
        const int n0=int((long)tricount*t/T), n1=int((long)tricount*(t+1)/T);
        double x0=1.0e20, x1=-1.0e20, y0=1.0e20, y1=-1.0e20;
        std::vector<int> &w=pw[t], &z=pz[t];
        w.clear();
        z.clear();

        for(int n=n0; n<n1; ++n)
        {
            for(int q=0; q<3; ++q)
            {
                if(id)
                {
                    tri_x[n][q] = tri_x0[n][q] + c(0);
                    tri_y[n][q] = tri_y0[n][q] + c(1);
                    tri_z[n][q] = tri_z0[n][q] + c(2);
                }
                else
                {
                    Eigen::Vector3d point(tri_x0[n][q], tri_y0[n][q], tri_z0[n][q]);
                    point = R*point;
                    tri_x[n][q] = point(0) + c(0);
                    tri_y[n][q] = point(1) + c(1);
                    tri_z[n][q] = point(2) + c(2);
                }

                x0 = std::min(x0,tri_x[n][q]);
                x1 = std::max(x1,tri_x[n][q]);
                y0 = std::min(y0,tri_y[n][q]);
                y1 = std::max(y1,tri_y[n][q]);
            }

            const double Az = tri_z[n][0], Bz = tri_z[n][1], Cz = tri_z[n][2];

            if(!(Az>wl && Bz>wl && Cz>wl) && !(Az<wu && Bz<wu && Cz<wu))
            w.push_back(n);

            if(!(Az>wu && Bz>wu && Cz>wu))
            z.push_back(n);
        }

        bb[4*t]=x0;
        bb[4*t+1]=x1;
        bb[4*t+2]=y0;
        bb[4*t+3]=y1;
    });

    xs=1.0e20;
    xe=-1.0e20;
    ys=1.0e20;
    ye=-1.0e20;
    lw.clear();
    lz.clear();

    for(int t=0; t<T; ++t)
    {
        xs=std::min(xs,bb[4*t]);
        xe=std::max(xe,bb[4*t+1]);
        ys=std::min(ys,bb[4*t+2]);
        ye=std::max(ye,bb[4*t+3]);
        lw.insert(lw.end(),pw[t].begin(),pw[t].end());
        lz.insert(lz.end(),pz[t].begin(),pz[t].end());
    }
}

void sixdof_geometry::rotation_tri(double phi_, double theta_, double psi_, 
                                   double &xvec, double &yvec, double &zvec, 
                                   const double& x0, const double& y0, const double& z0)
{
	// Distance to origin
    double dx = xvec - x0;
    double dy = yvec - y0;
    double dz = zvec - z0;
	
	// Rotation using Goldstein page 603 (but there is wrong result)
    xvec = dx*(cos(psi_)*cos(theta_)) + dy*(cos(theta_)*sin(psi_)) - dz*sin(theta_);
    yvec = dx*(cos(psi_)*sin(phi_)*sin(theta_)-cos(phi_)*sin(psi_)) + dy*(cos(phi_)*cos(psi_)+sin(phi_)*sin(psi_)*sin(theta_)) + dz*(cos(theta_)*sin(phi_));
    zvec = dx*(sin(phi_)*sin(psi_)+cos(phi_)*cos(psi_)*sin(theta_)) + dy*(cos(phi_)*sin(psi_)*sin(theta_)-cos(psi_)*sin(phi_)) + dz*(cos(phi_)*cos(theta_));
	
	// Moving back
    xvec += x0;
    yvec += y0;
    zvec += z0;
}

// ---------------------------------------------------------------------------------------------
// properties
// ---------------------------------------------------------------------------------------------

double sixdof_geometry::volume() const
{
    double x1, x2, x3, y1, y2, y3, z1, z2, z3;
    double V=0.0;
    
    for (int n = 0; n < tricount; ++n)
    {
        x1 = tri_x[n][0];
        x2 = tri_x[n][1];
        x3 = tri_x[n][2];
        
        y1 = tri_y[n][0];
        y2 = tri_y[n][1];
        y3 = tri_y[n][2];
        
        z1 = tri_z[n][0];
        z2 = tri_z[n][1];
        z3 = tri_z[n][2];  
    
        V += (1.0/6.0)*(-x3*y2*z1 + x2*y3*z1 + x3*y1*z2 - x1*y3*z2 - x2*y1*z3 + x1*y2*z3);
    }
    
    return V;
}
