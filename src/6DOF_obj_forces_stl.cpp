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

#include"6DOF_waterline.h"
#include"6DOF_obj_cfd.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"amr_grid_lookup.h"
#include"pic_gfm.h"
#include"host_threads.h"
#include<vector>
#include <math.h>

// the triangles of this rank: in its level-0 box (mine empty); with the placement of the CFD patches (G 40) the rank of
// the finest grid at the triangle
void sixdof_obj_cfd::amr_loads_mine(lexer *p, std::vector<char> &mine)
{
    mine.clear();
    
    if(amr_loads==nullptr || !amr_loads->placed())
    return;
    
    std::vector<double> cx(tricount), cy(tricount), cz(tricount);
    std::vector<int> fl(tricount);
    
    for(int n=0; n<tricount; ++n)
    {
        cx[n] = (tri_x[n][0]+tri_x[n][1]+tri_x[n][2])/3.0;
        cy[n] = (tri_y[n][0]+tri_y[n][1]+tri_y[n][2])/3.0;
        cz[n] = (tri_z[n][0]+tri_z[n][1]+tri_z[n][2])/3.0;
        fl[n] = (cx[n]>=p->originx && cx[n]<p->endx && cy[n]>=p->originy && cy[n]<p->endy && cz[n]>=p->originz && cz[n]<p->endz) ? 1 : 0;
    }
    
    amr_cfd_mine(amr_loads,tricount,cx.data(),cy.data(),cz.data(),fl.data(),mine);
}

void sixdof_obj_cfd::forces_stl(lexer* p, fdm *a, ghostcell *pgc,field& uvel, field& vvel, field& wvel, int iter, bool finalize)
{
    double A;
    double Xe_p,Ye_p,Ze_p,Xe_v,Ye_v,Ze_v;

    A=0.0;
    Xe=Ye=Ze=Ke=Me=Ne=0.0;
    Xe_p=Ye_p=Ze_p=Xe_v=Ye_v=Ze_v=0.0;
    
    // deforming body (X 195): power of the deformation on the fluid, -sum F . u_def
    double Pdef = 0.0;
    
    // distributed loads (REEF3D::CORAL fluid_member): the hull forces binned along the member, this rank's part
    external_strips_zero();
    
    // Set new time
    curr_time = p->simtime;

    // X 34 2: the acceleration of the body over the last time step, from its velocities (free,
    // prescribed and external motion alike); once per time step, at its first stage
    if((p->X34==2 || p->X34==3 || (p->X49>0 && p->X34==0)) && p->simtime>x34_time_)
    {
        if(x34_time_>-1.0e19 && p->simtime-x34_time_>1.0e-14)
        x34_acc_ = (u_fb - x34_uprev_)/(p->simtime-x34_time_);

        // deforming body (X 195): the acceleration of the deformation at the triangles
        if(fish_!=nullptr)
        {
            const bool have = (int(x34_vdef_.size())==tricount && x34_time_>-1.0e19 && p->simtime-x34_time_>1.0e-14);
            
            x34_adef_.assign(tricount,Eigen::Vector3d::Zero());
            
            if(!have)
            x34_vdef_.assign(tricount,Eigen::Vector3d::Zero());
            
            for(int n=0; n<tricount; ++n)
            {
                const Eigen::Vector3d vd = deform_vel((tri_x[n][0]+tri_x[n][1]+tri_x[n][2])/3.0,(tri_y[n][0]+tri_y[n][1]+tri_y[n][2])/3.0,(tri_z[n][0]+tri_z[n][1]+tri_z[n][2])/3.0);
                
                if(have)
                x34_adef_[n] = (vd - x34_vdef_[n])/(p->simtime-x34_time_);
                
                x34_vdef_[n] = vd;
            }
        }

        x34_uprev_ = u_fb;
        x34_time_ = p->simtime;
    }

    // the triangles of this rank
    std::vector<char> mine;
    amr_loads_mine(p,mine);

    // the loads of each triangle, then the sums in the order of the triangles. In threads next to a device (N 60 on one
    // rank) for X 38 0: the same values for any number of them
    struct tri_load
    {
        int on = 0;
        double xc,yc,zc, nx,ny,nz, A, p, Fp[3], Fv[3];
    };

    std::vector<tri_load> load(static_cast<size_t>(tricount));

    // two phases with the plain smeared density: the loads at the waterline from the sharp free surface
    const bool sharp = p->F30>0 && p->F80==0 && p->F300==0 && p->W90==0 && p->W30==0 && p->H10==0 && p->C10==0 && !gfm_single(p);

    auto loads = [&](int n0, int n1)
    {
    int i,j,k;
	double x0,x1,x2,y0,y1,y2,z0,z1,z2;
	double xc,yc,zc;
	double at,bt,ct,st;
	double nx,ny,nz,norm;
	double A_triang;
	double p_int,rho_int,nu_int,enu_int;
	double dudx, dudy, dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz;
	double xlocvel,ylocvel,zlocvel,xlocp,ylocp,zlocp;
	double Fp_x,Fp_y,Fp_z,Fv_x,Fv_y,Fv_z;

    for (int n = n0; n < n1; ++n)
    {     
		// Vertices of triangle
        x0 = tri_x[n][0];
        y0 = tri_y[n][0];
        z0 = tri_z[n][0];
        
        x1 = tri_x[n][1];
        y1 = tri_y[n][1];
        z1 = tri_z[n][1];
        
        x2 = tri_x[n][2];
        y2 = tri_y[n][2];
        z2 = tri_z[n][2];  
		   
		// Center of triangle
		xc = (x0 + x1 + x2)/3.0;
		yc = (y0 + y1 + y2)/3.0;
		zc = (z0 + z1 + z2)/3.0;
        
        
		if (mine.empty() ? (xc >= p->originx && xc < p->endx &&
			yc >= p->originy && yc < p->endy &&
			zc >= p->originz && zc < p->endz) : mine[n]!=0)
		{
            // the grid of the loads: with the mesh refinement the finest grid at the triangle
            // (its pressure, density, viscosity, velocities and spacing), else level 0
            lexer *q = p;
            fdm *fa = a;
            field *U = &uvel, *V = &vvel, *W = &wvel;
            if(amr_loads!=nullptr && amr_loads->finest_grid(xc,yc,zc,q,fa))
            {
                U = &fa->u;
                V = &fa->v;
                W = &fa->w;
            }

            // Position of triangle
            i = q->posc_i(xc);
            j = q->posc_j(yc);
            k = q->posc_k(zc);
			
            // Area of triangle using Heron's formula
			at = sqrt(pow(x1-x0,2.0) + pow(y1-y0,2.0) + pow(z1-z0,2.0));
			bt = sqrt(pow(x1-x2,2.0) + pow(y1-y2,2.0) + pow(z1-z2,2.0));
			ct = sqrt(pow(x2-x0,2.0) + pow(y2-y0,2.0) + pow(z2-z0,2.0));
				
			st = 0.5*(at+bt+ct);
				
			A_triang = sqrt(MAX(0.0,st*(st-at)*(st-bt)*(st-ct)));
				

			// Normal vectors (always pointing outwards)      
				
			nx = (y1 - y0) * (z2 - z0) - (y2 - y0) * (z1 - z0);
			ny = (x2 - x0) * (z1 - z0) - (x1 - x0) * (z2 - z0); 
			nz = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);

			norm = sqrt(nx*nx + ny*ny + nz*nz);
			
			nx /= norm > 1.0e-20 ? norm : 1.0e20;
			ny /= norm > 1.0e-20 ? norm : 1.0e20;
			nz /= norm > 1.0e-20 ? norm : 1.0e20;
            
            if(q->j_dir==0)
            ny=0.0;
            
            // Add normal stress contributions
            // with X 49 (the pressure inside the body is not solved) the probe points lie off the hull
            // and their pressure is taken to the hull: X 34 3 where it is not set (driver_logic_cfd), deforming bodies
            // X 34 2 with X 42 1.5
            // X 34 3: two probe points, X 42 and twice X 42 cells off the hull (1 and 2 cells where X 42 is not
            // set; at most 1.25 and 2.5 cells, the reach of the ghost cells of a rank)
            const int x34 = (q->X49>0 && q->X34==0) ? 2 : q->X34;
            const double x42 = (x34==3) ? (q->X42<=0.0 ? 1.0 : MIN(q->X42,1.25)) : ((q->X49>0 && q->X42<=0.0) ? 1.5 : q->X42);

            xlocp = xc + x42*nx*q->DXP[IP];
            ylocp = yc + x42*ny*q->DYP[JP];
            zlocp = zc + x42*nz*q->DZP[KP];

            p_int = sixdof_probe(p,q,fa->press,xlocp,ylocp,zlocp) - p->pressgage;

            // X 34: the pressure of the probe point (X 42 cells off the hull) taken to the hull along the
            // normal with the pressure gradient of the fluid there, dp/dn = rho n.(g - a): 1 the fluid at
            // rest relative to the body (g alone), 2 with the acceleration of the hull over the last time step.  With X 49 the pressure inside the body is not
            // solved (the faces are closed) and the interpolation at the hull would reach into it
            // X 34 3: as 2 with a second probe point at twice the distance and a parabola through the two with
            // the gradient of the wall, p_wall = (4 p1 - p2)/3 - (2/3) d dp/dn.  With one point the gradient of
            // the wall is taken over the whole distance, where the acceleration of the fluid falls off from the
            // hull: the layer weighs too much (heave decay of a sphere, 12 cells per diameter: the period 4.5 %
            // long with 1.5 cells, 3.3 % with 0.75; NHFLOW X 15 11 takes the two points for the same reason).
            // Where the two points lie on different sides of the free surface the pressure has a kink between
            // them: there the first point alone, as X 34 2
            if(x34>0 && x42>0.0)
            {
                const double ddx = x42*nx*q->DXP[IP], ddy = x42*ny*q->DYP[JP], ddz = x42*nz*q->DZP[KP];
                const double rho_m = pic_gfm_density(q,fa,xc+0.5*ddx,yc+0.5*ddy,zc+0.5*ddz);
                double ax = a->gi, ay = a->gj, az = a->gk;

                if(x34>=2)
                {
                    // the acceleration of the hull at the triangle: dU/dt + dw/dt x r + w x (w x r)
                    const double rx = xc - c_(0), ry = yc - c_(1), rz = zc - c_(2);
                    const double wx = u_fb(3), wy = u_fb(4), wz = u_fb(5);
                    const double vx = wy*rz - wz*ry, vy = wz*rx - wx*rz, vz = wx*ry - wy*rx;

                    ax -= x34_acc_(0) + x34_acc_(4)*rz - x34_acc_(5)*ry + wy*vz - wz*vy;
                    ay -= x34_acc_(1) + x34_acc_(5)*rx - x34_acc_(3)*rz + wz*vx - wx*vz;
                    az -= x34_acc_(2) + x34_acc_(3)*ry - x34_acc_(4)*rx + wx*vy - wy*vx;

                    if(fish_!=nullptr && int(x34_adef_.size())==tricount)
                    {
                        ax -= x34_adef_[n](0);
                        ay -= x34_adef_[n](1);
                        az -= x34_adef_[n](2);
                    }
                }

                bool two = (x34==3);
                bool waterline = false;
                double f0=0.0, f1=0.0, f2=0.0;
                
                if(two)
                {
                    f1 = sixdof_probe(p,q,fa->phi,xlocp,ylocp,zlocp);
                    f2 = sixdof_probe(p,q,fa->phi,xc+2.0*ddx,yc+2.0*ddy,zc+2.0*ddz);
                    two = (f1*f2 > 0.0);
                    
                    // the triangle or a probe point within the smeared free surface: the pressure of the sharp one
                    // (6DOF_waterline.h)
                    if(sharp)
                    {
                        const double d = sqrt(ddx*ddx + ddy*ddy + ddz*ddz);
                        f0 = f1 + MAX(-d,MIN(d,f1-f2));
                        i = q->posc_i(xc);
                        j = q->posc_j(yc);
                        k = q->posc_k(zc);
                        const double band = interface_band_widest(q,i,j,k) + q->DXP[IP];
                        waterline = (fabs(f0)<band || fabs(f1)<band || fabs(f2)<band || f0*f1<0.0 || f1*f2<0.0);
                    }
                }
                
                if(waterline)
                {
                    // the weight of the fluid between the hull and the points with the sharp density, the rest of the
                    // pressure as below
                    const double gd = ddx*a->gi + ddy*a->gj + ddz*a->gk;
                    const double ad = rho_m*(ddx*(ax-a->gi) + ddy*(ay-a->gj) + ddz*(az-a->gk));
                    const double r1 = p_int - sixdof_press_excess(p,q,fa,xlocp,ylocp,zlocp) - sixdof_density_way(q,f0,f1)*gd;
                    
                    if(two)
                    {
                        const double x2p = xc+2.0*ddx, y2p = yc+2.0*ddy, z2p = zc+2.0*ddz;
                        const double r2 = sixdof_probe(p,q,fa->press,x2p,y2p,z2p) - p->pressgage - sixdof_press_excess(p,q,fa,x2p,y2p,z2p)
                                        - 2.0*sixdof_density_way(q,f0,f2)*gd;
                        
                        p_int = (4.0*r1 - r2)/3.0 - (2.0/3.0)*ad;
                    }
                    
                    else
                    p_int = r1 - ad;
                }
                
                else if(two)
                {
                    const double p2 = sixdof_probe(p,q,fa->press,xc+2.0*ddx,yc+2.0*ddy,zc+2.0*ddz) - p->pressgage;
                    
                    p_int = (4.0*p_int - p2)/3.0 - (2.0/3.0)*rho_m*(ddx*ax + ddy*ay + ddz*az);
                }
                
                else
                p_int -= rho_m*(ddx*ax + ddy*ay + ddz*az);
            }
            
            Fp_x = -nx*p_int*A_triang;
            Fp_y = -ny*p_int*A_triang;
            Fp_z = -nz*p_int*A_triang;
             
            if(q->j_dir==0)
            Fp_y = 0.0;
             
		   
    // Add viscous stress contributions
        
            double uplus, dist;
            double vplus,wplus;
            double uval, vval, wval;
            double kappa = 0.4;
            double u_abs, tau, density;
            double ks;
            double dir;
            
            // the viscous force of the triangle is set by the branch of X 38 (0-3); without one, or where a branch
            // leaves the gradients unset (X 38 3 uses those of X 38 0/1), it was a value of the previous triangle
            Fv_x = Fv_y = Fv_z = 0.0;
            dudx = dudy = dudz = dvdx = dvdy = dvdz = dwdx = dwdy = dwdz = 0.0;
            density = 0.0;


            if(q->X38==0)
            {
            xlocvel = xc + q->X43*nx*q->DXP[IP];
            ylocvel = yc + q->X43*ny*q->DYP[JP];
            zlocvel = zc + q->X43*nz*q->DZP[KP];
            
             nu_int = q->ccipol4a(fa->visc,xlocvel,ylocvel,zlocvel);
			enu_int = 0.0; //q->ccipol4a(fa->eddyv,xlocvel,ylocvel,zlocvel);
			rho_int = q->ccipol4a(fa->ro,xlocvel,ylocvel,zlocvel);
	        
             i = q->posc_i(xlocvel);
			j = q->posc_j(ylocvel);
			k = q->posc_k(zlocvel);
            
            dudx = ((*U)(i+1,j,k) - (*U)(i-1,j,k))/(q->DXP[IP] + q->DXP[IM1]);
            dudy = ((*U)(i,j+1,k) - (*U)(i,j-1,k))/(q->DYP[JP] + q->DYP[JM1]);
            dudz = ((*U)(i,j,k+1) - (*U)(i,j,k-1))/(q->DZP[KP] + q->DZP[KM1]);
                                                                           
            dvdx = ((*V)(i+1,j,k) - (*V)(i-1,j,k))/(q->DXP[IP] + q->DXP[IM1]);
            dvdy = ((*V)(i,j+1,k) - (*V)(i,j-1,k))/(q->DYP[JP] + q->DYP[JM1]);
            dvdz = ((*V)(i,j,k+1) - (*V)(i,j,k-1))/(q->DZP[KP] + q->DZP[KM1]);
                                                                            
            dwdx = ((*W)(i+1,j,k) - (*W)(i-1,j,k))/(q->DXP[IP] + q->DXP[IM1]);
            dwdy = ((*W)(i,j+1,k) - (*W)(i,j-1,k))/(q->DYP[JP] + q->DYP[JM1]);
            dwdz = ((*W)(i,j,k+1) - (*W)(i,j,k-1))/(q->DZP[KP] + q->DZP[KM1]);

            Fv_x = rho_int*(nu_int + enu_int)*A_triang*(2.0*dudx*nx + (dudy + dvdx)*ny + (dudz + dwdx)*nz);
            Fv_y = rho_int*(nu_int + enu_int)*A_triang*((dudy + dvdx)*nx + 2.0*dvdy*ny + (dvdz + dwdy)*nz);
            Fv_z = rho_int*(nu_int + enu_int)*A_triang*((dudz + dwdx)*nx + (dvdz + dwdy)*ny + 2.0*dwdz*nz);
            }
            
            
            if(q->X38==1)
            {
            xlocvel = xc + q->X43*nx*q->DXP[IP];
            ylocvel = yc + q->X43*ny*q->DYP[JP];
            zlocvel = zc + q->X43*nz*q->DZP[KP];
            
            nu_int  = q->ccipol4a(fa->visc,xlocvel,ylocvel,zlocvel);
            enu_int = q->ccipol4a(fa->eddyv,xlocvel,ylocvel,zlocvel);
            rho_int = q->ccipol4a(fa->ro,xlocvel,ylocvel,zlocvel);
            
            uval=q->ccipol1(*U,xlocvel,ylocvel,zlocvel);
            vval=q->ccipol2(*V,xlocvel,ylocvel,zlocvel);
            wval=q->ccipol3(*W,xlocvel,ylocvel,zlocvel);
	        
            i = q->posc_i(xlocvel);
            j = q->posc_j(ylocvel);
            k = q->posc_k(zlocvel);
            
            double delta = sqrt(pow(xc-xlocvel,2.0) + pow(yc-ylocvel,2.0) + pow(zc-zlocvel,2.0));
            
            dudx = (uval)/delta;
            dudy = (uval)/delta;
            dudz = (uval)/delta;
                                                                           
            dvdx = (vval)/delta;
            dvdy = (vval)/delta;
            dvdz = (vval)/delta;
                                                                            
            dwdx = (wval)/delta;
            dwdy = (wval)/delta;
            dwdz = (wval)/delta;
            
            u_abs = sqrt(uval*uval + vval*vval + wval*wval);

            Fv_x = -rho_int*(nu_int + enu_int)*A_triang*(2.0*dudx*nx + (dudy + dvdx)*ny + (dudz + dwdx)*nz);
            Fv_y = -rho_int*(nu_int + enu_int)*A_triang*((dudy + dvdx)*nx + 2.0*dvdy*ny + (dvdz + dwdy)*nz);
            Fv_z = -rho_int*(nu_int + enu_int)*A_triang*((dudz + dwdx)*nx + (dvdz + dwdy)*ny + 2.0*dwdz*nz);
            }
            
            
            if(q->X38==2)
            {
            xlocvel = xc + q->X43*nx*q->DXP[IP];
            ylocvel = yc + q->X43*ny*q->DYP[JP];
            zlocvel = zc + q->X43*nz*q->DZP[KP];
            
            nu_int  = q->ccipol4a(fa->visc,xlocvel,ylocvel,zlocvel);
            enu_int = q->ccipol4a(fa->eddyv,xlocvel,ylocvel,zlocvel);
            rho_int = q->ccipol4a(fa->ro,xlocvel,ylocvel,zlocvel);
	        
            i = q->posc_i(xlocvel);
            j = q->posc_j(ylocvel);
            k = q->posc_k(zlocvel);
            
            uval=q->ccipol1(*U,xlocvel,ylocvel,zlocvel);
            vval=q->ccipol2(*V,xlocvel,ylocvel,zlocvel);
            wval=q->ccipol3(*W,xlocvel,ylocvel,zlocvel);
            
            dist = fabs(q->ccipol4(fa->fb,xlocvel,ylocvel,zlocvel));
            
            ks = 0.00001;
            
        
        // x-dir            
            uplus = (1.0/kappa)*log(30.0*(dist/ks));
            
            dir = uval/(fabs(uval)>0.0?uval:1.0e20);
  
            Fv_x =  dir*fabs(sqrt(ny*ny + nz*nz)*A_triang*rho_int*(uval*uval)/pow((uplus>0.0?uplus:1.0e20),2.0));

        // y-dir
            vplus = (1.0/kappa)*log(30.0*(dist/ks));
            
            dir = vval/(fabs(vval)>0.0?vval:1.0e20);
  
            Fv_y =  dir*fabs(sqrt(nx*nx + nz*nz)*A_triang*rho_int*(vval*vval)/pow((vplus>0.0?vplus:1.0e20),2.0));
            
        // z-dir
            wplus = (1.0/kappa)*log(30.0*(dist/ks));
            
            dir = wval/(fabs(wval)>0.0?wval:1.0e20);
  
            Fv_z = dir*fabs(sqrt(nx*nx + ny*ny)*A_triang*rho_int*(wval*wval)/pow((wplus>0.0?wplus:1.0e20),2.0));
            }
            
            
            if(q->X38==3)
            {
            xlocvel = xc + q->X43*nx*q->DXP[IP];
            ylocvel = yc + q->X43*ny*q->DYP[JP];
            zlocvel = zc + q->X43*nz*q->DZP[KP];
            
            nu_int  = q->ccipol4a(fa->visc,xlocvel,ylocvel,zlocvel);
            enu_int = q->ccipol4a(fa->eddyv,xlocvel,ylocvel,zlocvel);
            rho_int = q->ccipol4a(fa->ro,xlocvel,ylocvel,zlocvel);
            
            uval=q->ccipol1(*U,xlocvel,ylocvel,zlocvel);
            vval=q->ccipol2(*V,xlocvel,ylocvel,zlocvel);
            wval=q->ccipol3(*W,xlocvel,ylocvel,zlocvel);
	        
            i = q->posc_i(xlocvel);
            j = q->posc_j(ylocvel);
            k = q->posc_k(zlocvel);
            
            double delta = sqrt(pow(xc-xlocvel,2.0) + pow(yc-ylocvel,2.0) + pow(zc-zlocvel,2.0));
            
                
            nu_int  = q->ccipol4a(fa->visc,xlocvel,ylocvel,zlocvel);
            enu_int = q->ccipol4a(fa->eddyv,xlocvel,ylocvel,zlocvel);
            rho_int = q->ccipol4a(fa->ro,xlocvel,ylocvel,zlocvel);


            u_abs = sqrt(uval*uval + vval*vval + wval*wval);
            
            tau=density*(nu_int + enu_int)*(u_abs/delta);
            
            Fv_x = -rho_int*(nu_int + enu_int)*A_triang*(2.0*dudx*nx + (dudy + dvdx)*ny + (dudz + dwdx)*nz);
            Fv_y = -rho_int*(nu_int + enu_int)*A_triang*((dudy + dvdx)*nx + 2.0*dvdy*ny + (dvdz + dwdy)*nz);
            Fv_z = -rho_int*(nu_int + enu_int)*A_triang*((dudz + dwdx)*nx + (dvdz + dwdy)*ny + 2.0*dwdz*nz);
            }
            
            
            if(q->X38==4)
            {
            
            }


            tri_load &l = load[size_t(n)];
            l.on = 1;
            l.xc = xc;  l.yc = yc;  l.zc = zc;
            l.nx = nx;  l.ny = ny;  l.nz = nz;
            l.A = A_triang;
            l.p = p_int;
            l.Fp[0] = Fp_x;  l.Fp[1] = Fp_y;  l.Fp[2] = Fp_z;
            l.Fv[0] = Fv_x;  l.Fv[1] = Fv_y;  l.Fv[2] = Fv_z;
		}
	}
    };

    if(host_par_on() && p->X38==0 && amr_loads==nullptr && tricount>=1024)
    {
        // (the first lookups make the tables of the grid: not in a thread)
        p->posc_i(p->XP[marge]);  p->posc_j(p->YP[marge]);  p->posc_k(p->ZP[marge]);
        p->posf_i(p->XP[marge]);  p->posf_j(p->YP[marge]);  p->posf_k(p->ZP[marge]);

        const int part = 64, m = MAX((tricount+part-1)/part,32);
        host_par(m,[&](int q0, int q1){loads(MIN(q0*part,tricount),MIN(q1*part,tricount));});
    }

    else
    loads(0,tricount);

    for(int n=0; n<tricount; ++n)
    if(load[size_t(n)].on)
    {
        const tri_load &l = load[size_t(n)];

        // Total forces
        const double Fx = l.Fp[0] + l.Fv[0];
        const double Fy = l.Fp[1] + l.Fv[1];
        const double Fz = l.Fp[2] + l.Fv[2];

        // Add forces to global forces
        Xe += Fx;
        Ye += Fy;
        Ze += Fz;

        if(fish_!=nullptr)
        {
        const Eigen::Vector3d vd = deform_vel(l.xc,l.yc,l.zc);
        Pdef -= Fx*vd(0) + Fy*vd(1) + Fz*vd(2);
        }

        // strips: the pressure of the triangle (constant) split at the strip boundaries, the viscous
        // force at its centre
        if(external_strips_on())
        {
            const double ta[3] = {tri_x[n][0],tri_y[n][0],tri_z[n][0]};
            const double tb[3] = {tri_x[n][1],tri_y[n][1],tri_z[n][1]};
            const double tc[3] = {tri_x[n][2],tri_y[n][2],tri_z[n][2]};
            const double pm[3] = {l.p,l.p,l.p};
            external_strips_tri(ta,tb,tc,pm,l.nx,l.ny,l.nz);
            external_strips_add(l.xc,l.yc,l.zc,l.Fv[0],l.Fv[1],l.Fv[2]);
        }

        Ke += (l.yc - c_(1))*Fz - (l.zc - c_(2))*Fy;
        Me += (l.zc - c_(2))*Fx - (l.xc - c_(0))*Fz;
        Ne += (l.xc - c_(0))*Fy - (l.yc - c_(1))*Fx;

        Xe_p += l.Fp[0];
        Ye_p += l.Fp[1];
        Ze_p += l.Fp[2];

        Xe_v += l.Fv[0];
        Ye_v += l.Fv[1];
        Ze_v += l.Fv[2];

        A += l.A;
    }

	// Communication with other processors
	
    A = pgc->globalsum(A);
	
	Xe = pgc->globalsum(Xe);
	Ye = pgc->globalsum(Ye);
	Ze = pgc->globalsum(Ze);
	Ke = pgc->globalsum(Ke);
	Me = pgc->globalsum(Me);
	Ne = pgc->globalsum(Ne);
    
    if(fish_!=nullptr)
    fish_power_ = pgc->globalsum(Pdef);

	Xe_p = pgc->globalsum(Xe_p);
	Ye_p = pgc->globalsum(Ye_p);
	Ze_p = pgc->globalsum(Ze_p);
	Xe_v = pgc->globalsum(Xe_v);
	Ye_v = pgc->globalsum(Ye_v);
	Ze_v = pgc->globalsum(Ze_v);

	// Add gravity force
	
	Xe += a->gi*Mass_fb;
	Ye += a->gj*Mass_fb;
	Ze += a->gk*Mass_fb;

    // G 7 1: the loads of the pressure of the synchronisation (cfd_amr::sync_loads)
    Xe += amr_sync_(0);
    Ye += amr_sync_(1);
    Ze += amr_sync_(2);
    Ke += amr_sync_(3);
    Me += amr_sync_(4);
    Ne += amr_sync_(5);

    Xe_p += amr_sync_(0);
    Ye_p += amr_sync_(1);
    Ze_p += amr_sync_(2);

    // Print results
	
    if (p->mpirank==0 && finalize==1) 
    {

        printforce<<curr_time<<" \t "<<Xe<<" \t "<<Ye<<" \t "<<Ze<<" \t "<<Ke
        <<" \t "<<Me<<" \t "<<Ne<<" \t "<<Xe_p<<" \t "<<Ye_p<<" \t "<<Ze_p<<" \t "<<Xe_v<<" \t "<<Ye_v<<" \t "<<Ze_v<<endl;   

    }

}
