/*--------------------------------------------------------------------
REEF3D
Copyright 2018-2026 Tobias Martin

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
Author: Tobias Martin
--------------------------------------------------------------------*/

#include"net_barDyn.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"ghostcell.h"	
#include"ckpt_pack.h"

net_barDyn::net_barDyn(int number, lexer *p):nNet(number)
{
    // the first line of the force log is printed before the first drag force (count 0)
    Tne = Fx = Fy = Fz = 0.0;
}

net_barDyn::~net_barDyn()
{
}

void net_barDyn::start_cfd(lexer *p, fdm *a, ghostcell *pgc, double alpha, Eigen::Matrix3d &quatRotMat, bool finalize)
{
    if(p->mpirank==0)
    cout<<"dynamic net"<<endl;
    
    double starttime1 = pgc->timer();    

    //- Advance the net once per fluid time step, in the final RK stage.
    //  alpha holds the RK stage weights (e.g. 1, 1/4, 2/3 for SSP-RK3), not stage
    //  times, so simtime + alpha*dt must not be used as the net time: it made the
    //  net step backwards in stage 2. In the intermediate stages only the fluid
    //  loads are updated with the current stage velocities (coupling_dlm).
    if(finalize==true)
    {
        Eigen::MatrixXd uOld = knotVelocity();
        
        update_velocity_cfd(p,a,pgc);
        
        advanceNet(p,pgc,uOld);
    }

    //- Coupling forces for vrans model
    coupling_dlm_cfd(p,a,pgc);

	//- Build and save net
    if(finalize==true)
	print(p);	
}

void net_barDyn::start_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, Eigen::Matrix3d &quatRotMat, bool finalize)
{
    double starttime1 = pgc->timer();    

    //- Advance the net once per fluid time step, in the final RK stage.
    //  alpha holds the RK stage weights (e.g. 1, 1/4, 2/3 for SSP-RK3), not stage
    //  times, so simtime + alpha*dt must not be used as the net time: it made the
    //  net step backwards in stage 2. In the intermediate stages only the fluid
    //  loads are updated with the current stage velocities (coupling_dlm).
    if(finalize==true)
    {
        Eigen::MatrixXd uOld = knotVelocity();
        
        update_velocity_nhflow(p,d,pgc);
        
        advanceNet(p,pgc,uOld);
    }

    //- Coupling forces for vrans model
    coupling_dlm_nhflow(p,d,pgc);

	//- Build and save net
    if(finalize==true)
	print(p);	
}

Eigen::MatrixXd net_barDyn::knotVelocity()
{
    Eigen::MatrixXd u(nK,3);
    
    for (int i = 0; i < nK; i++)
    for (int c = 0; c < 3; c++)
    u(i,c) = coupledField[i][c];
    
    return u;
}

void net_barDyn::advanceNet(lexer *p, ghostcell *pgc, const Eigen::MatrixXd& uOld)
{
    // Called after coupledField holds the fluid velocity at t^n+1.
    // uOld: fluid velocity at the knots at t^n (end of the previous step).
    const Eigen::MatrixXd uNew = knotVelocity();
    Eigen::MatrixXd u0 = uOld;
    
    // first step: no fluid velocity history, start with zero fluid acceleration
    if (fluidVelInit_==false)
    {
        u0 = uNew;
        fluidVelInit_ = true;
    }
    
    //- Net time step: one fluid time step, optionally sub-cycled with X 325
    const double dtm = p->dt;
    
    if (dtm <= 0.0)
    return;
    
    dt_ = p->X325_dt > 0.0 ? min(dtm, p->X325_dt) : dtm;
    
    int loops = int(ceil(dtm/dt_ - 1.0e-10));
    loops = max(loops,1);
    dt_ = dtm/loops;
    
    //- Sub-cycle with the fluid velocity interpolated linearly in time,
    //  i.e. a constant fluid acceleration (uNew-uOld)/dtm for the inertia force
    for (int loop = 0; loop < loops; loop++)
    {
        const double s0 = double(loop)/double(loops);
        const double s1 = double(loop+1)/double(loops);
        
        for (int i = 0; i < nK; i++)
        for (int c = 0; c < 3; c++)
        {
            coupledFieldn[i][c] = u0(i,c) + s0*(uNew(i,c) - u0(i,c));
            coupledField[i][c]  = u0(i,c) + s1*(uNew(i,c) - u0(i,c));
        }
        
        int iter = loop;
        startLoop(p,pgc,iter);
    }
}

void net_barDyn::startLoop(lexer *p, ghostcell *pgc, int& iter)
{
          
    //- Get time weights for finite differences
    coeffs_ = timeWeight(p);

    //- Calculate force vector
    getForces(p);

    //- Solve dynamics
    if (p->count < 1 && iter==0)
    {
        //- Solve linear system
        
        // Fill system of equations in A_
        fillLinSystem(p, pgc);

        // Fill RHS in B_
        fillLinRhs(p, pgc);

        // Solve system for tension forces
        T_ = A_.partialPivLu().solve(B_.transpose());
	    limitTension();

        iter = 1;
    }

    else
    {
        //- Solve non-linear system
        
        double norm_error;
       
        T_backup = T_;
        iter = 0;

        for (int it = 0; it < 10; it++)
        {
            // Fill Jacobian and invert
            fillNonLinSystem(p, pgc); 

            Eigen::PartialPivLU<MatrixXd> inv(A_);
            
            // Fill non-linear function
            fillNonLinRhs(p, pgc);

	        // Store tension forces
	        T_old = T_;

            // Solve system for intermediate tension forces
            T_ -= inv.solve(B_.transpose());
	        limitTension();

	        // Accelerated Newton step
	        fillNonLinRhs(p, pgc);
	        
            T_ -= inv.solve(B_.transpose());
            limitTension();

            // Check convergence
            norm_error = (T_ - T_old).norm();

            iter++;

            // relative to the tensions (it was 1e-10 N: below the rounding of tensions of order 100 N, so the iteration
            // never converged and the tensions of the step before were always kept)
            if (norm_error < 1e-10*max(1.0, T_.norm())) 
	        { 
		        break;
            }
        }

        if (iter >= 9)
        {
            T_ = T_backup;
        }
        // the tensions did not converge: those of the step before are kept, and the bars are not held to their
        // lengths in this sub-step; reported once a second
        static int nNonConv = 0, nSub = 0;
        static double tWarn = -1.0e20;
        ++nSub;
        if (iter >= 9)
        ++nNonConv;
        if (p->mpirank==0 && nNonConv > 0 && p->simtime - tWarn >= 1.0)
        {
            cout<<"dynamic net "<<nNet<<": the tensions did not converge in "<<nNonConv<<" of "<<nSub
                <<" sub-steps before t = "<<p->simtime<<" s"<<endl;
            tWarn = p->simtime;
            nNonConv = nSub = 0;
        }
    }
    
    //- Calculate accelerations
    updateAcc(p, pgc); 


    //- Advance velocitie
    xdot_ = 
        1.0/coeffs_(0)*
        (
            xdotdot_ - coeffs_(1)*xdot_ - coeffs_(2)*xdotn_ - coeffs_(3)*xdotnn_
        );

    if (p->X320==13)  // 2D solution
    {
        xdot_.col(1) *= 0.0;
    }

    x_ =         
        1.0/coeffs_(0)*
        (
            xdot_ - coeffs_(1)*x_ - coeffs_(2)*xn_ - coeffs_(3)*xnn_
        );
    /*
    x_new =         
        1.0/coeffs_(0)*
        (
            xdot_new - coeffs_(1)*x_ - coeffs_(2)*xn_ - coeffs_(3)*xnn_
        );
    */

    //- Save old velocity and position vectors
    xnn_ = xn_;    
    xn_ = x_;
    xdotnn_ = xdotn_;    
    xdotn_ = xdot_;
    //xdot_ = xdot_new;
    
    //- Save old time steps
    dtnn_ = dtn_;
    dtn_ = dt_;
    
}


void net_barDyn::limitTension()
{ 
    // Avoid unphysical tension forces: in every bar (nf; it was the first nK only, so the other bars could take
    // a compression, and sqrt(C1^2 + 4 C2 T) of the elastic law gave NaN)
    for (int barI = 0; barI < nf; barI++)
    {
        T_(barI) = max(T_(barI), 0.0);
    }
}

Eigen::VectorXd net_barDyn::timeWeight(lexer* p)
{	
    // 3rd-order finite difference weights for first derivative and varying time step
    
	double c2, c3, c5;
	int mn;	

	int nd = 4;    
    double c1 = 1.0;
    double c4 = 0.0;

    if (p->count==1)
    {
        dtn_ = dt_;
        dtnn_ = dt_;
    }
    
    VectorXd ti(nd);

	ti(0) = 0.0;
    ti(1) = ti(0) - dt_;
    ti(2) = ti(1) - dtn_;
    ti(3) = ti(2) - dtnn_;
    
    MatrixXd coeff = MatrixXd::Zero(nd,nd);    
            
    coeff(0,0) = 1.0;

    for(int r = 1; r < nd; ++r)
    {
        int mn = MIN(r,1);
        
        c2 = 1.0;
        c5 = c4;
        c4 = ti(r) - ti(0);

        for(int s = 0; s < r; ++s)
        {
            c3 = ti(r) - ti(s);
            c2 *= c3;
                
            if(s==r-1) 
            {
                for(int t = mn; t >= 1; t--)
                {
                    coeff(r,t) = c1*(double(t)*coeff(r-1,t-1) - c5*coeff(r-1,t))/c2;
                }
         
                coeff(r,0) = -c1*c5*coeff(r-1,0)/c2;
            }
                
            for(int t = mn; t >= 1; t--)
            {
                coeff(s,t) = (c4*coeff(s,t) - double(t)*coeff(s,t-1))/c3;
            }
           
            coeff(s,0) *= c4/c3;
        }
        c1 = c2;
    }
    
    return coeff.col(1);    
}

// checkpoints (P 48, I 45): the knots with their history (third-order time weights over the last three
// steps), the tensions (the Newton start), the fluid at the knots (t^n for the next step), the print state
void net_barDyn::ckpt_state(std::vector<double> &v) const
{
    ckpt_put w{v};
    for(const MatrixXd *a : {&x_,&xn_,&xnn_,&xdot_,&xdotn_,&xdotnn_,&xdotdot_,&top_xdot_,&top_xdotdot_,&forces_knot})
    w.md(*a);
    for(const VectorXd *a : {&B_,&T_,&T_old,&T_backup,&coeffs_})
    w.md(*a);
    for(double x : {dt_,dtn_,dtnn_,t_net,t_net_n,printtime,Tne,Fx,Fy,Fz})
    w.d(x);
    w.b(fluidVelInit_);
    for(int n=0; n<nK; ++n)
    {
        w.ad(coupledField[n],4);
        w.ad(coupledFieldn[n],4);
        w.ad(K[n],3);
    }
}

void net_barDyn::ckpt_restore(const std::vector<double> &v, size_t &k)
{
    ckpt_get r{v};
    r.k = k;
    for(MatrixXd *a : {&x_,&xn_,&xnn_,&xdot_,&xdotn_,&xdotnn_,&xdotdot_,&top_xdot_,&top_xdotdot_,&forces_knot})
    r.md(*a);
    for(VectorXd *a : {&B_,&T_,&T_old,&T_backup,&coeffs_})
    r.md(*a);
    for(double *x : {&dt_,&dtn_,&dtnn_,&t_net,&t_net_n,&printtime,&Tne,&Fx,&Fy,&Fz})
    r.d(*x);
    r.b(fluidVelInit_);
    for(int n=0; n<nK; ++n)
    {
        r.ad(coupledField[n],4);
        r.ad(coupledFieldn[n],4);
        r.ad(K[n],3);
    }
    k = r.k;
}
