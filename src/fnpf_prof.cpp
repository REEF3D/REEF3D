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

#include"fnpf_prof.h"
#include"lexer.h"
#include"ghostcell.h"
#include<iostream>
#include<iomanip>
#include<cstdio>
#include<vector>

namespace fnpf_prof
{
    double t[N] = {0.0};
    double tstep = 0.0;
    int steps = 0;
    int active = N;
    int bpart = N;
    double bpart_t = 0.0;
    const double *amr = nullptr;
    double amr_device[4] = {0.0,0.0,0.0,0.0};
    std::string amr_text;
    
    namespace
    {
        int reported = -1;
        
        // the last step: t[] and the step time at its end, and what the step added
        double tmark[N] = {0.0};
        double tlast[N] = {0.0};
        double steplast = 0.0;
        
        const char *label[rk_end] =
        {
            "wave generation (precalc)", "RK stages (total)", "printer + LAGOON poll", "time step",
            "kfsfbc + dfsfbc", "fsfdisc (WENO, metrics)", "sigma_update", "fsfbc_sig + bedbc_sig",
            "Fi halo exchange (start7V)", "Laplace solve", "fsfwvel", "velcalc_sig (+U,V,W halos)",
            "eta/Fifsf relaxation", "damping (vb: breaking, coastline)", "wetdry", "coastline", "breaking", "inflow_fnpf",
            "slice halo exchange (gcsl)", "body (6DOF/ALE)"
        };
        
        const char *blabel[N-bd_velocity] =
        {
            "velocities", "loads without the psi solves", "psi solves", "CORAL (external dynamics)",
            "motion of the hulls", "footprint extension", "geometry (ray cast, faces)", "extrapolation into the bodies"
        };
        
        // the rows nested in the Laplace scope, from the times of one rank: values that are differences
        // of two timers are formed per rank, before the mean and the max over the ranks
        enum nid
        {
            n_assembly, n_mg, n_fill, n_coarsen, n_upload, n_solve,
            n_precond, n_dwait, n_dtrans, n_dbar, n_operator, n_halo, n_reduce, n_update, n_mgrest,
            NN
        };
        
        const char *nlabel[NN] =
        {
            "assembly, BC (Laplace - REEFMG)", "REEFMG (startF)", "copy of the rows (fill)", "coarse operators",
            "upload to the device", "solve (outer iteration)", "preconditioner (V-cycles)", "wait for the device",
            "transfers to/from device", "barriers", "operator products (A x)", "halo exchanges", "reductions (+ waiting)",
            "vector updates, rest", "fill back, print"
        };
        
        const int ndepth[NN] = {0,0,1,1,2,1,2,3,3,3,2,2,2,2,1};
        
        void nested(const double *x, double *v)
        {
            v[n_assembly] = x[laplace] - x[mg_total];
            v[n_mg]       = x[mg_total];
            v[n_fill]     = x[mg_fill];
            v[n_coarsen]  = x[mg_coarsen];
            v[n_upload]   = x[mg_upload];
            v[n_solve]    = x[mg_solve];
            v[n_precond]  = x[kr_precond];
            v[n_dwait]    = x[dev_wait];
            v[n_dtrans]   = x[dev_transfers];
            v[n_dbar]     = x[dev_barriers];
            v[n_operator] = x[kr_operator];
            v[n_halo]     = x[kr_halo];
            v[n_reduce]   = x[kr_reduce];
            v[n_update]   = x[mg_solve] - x[kr_precond] - x[kr_operator] - x[kr_halo] - x[kr_reduce];
            v[n_mgrest]   = x[mg_total] - x[mg_fill] - x[mg_coarsen] - x[mg_solve];
        }
        
        // all rows of one rank: t[], the nested rows, the rest of the stages, the rest of the step, the step
        const int NA = N + NN + 3;
        
        void rows(const double *x, double step, double *v)
        {
            for(int k=0; k<N; ++k)
            v[k] = x[k];
            
            nested(x,v+N);
            
            double rkparts = 0.0;
            for(int k=fsfbc; k<rk_end; ++k)
            rkparts += x[k];
            
            v[N+NN]   = x[rk_total] - rkparts;
            v[N+NN+1] = step - x[wavegen] - x[rk_total] - x[print] - x[timestep];
            v[N+NN+2] = step;
        }
        
        // mean over the ranks and slowest rank of every row (two reductions)
        void reduce(lexer *p, ghostcell *pgc, const double *v, double *avg, double *mx)
        {
            for(int k=0; k<NA; ++k)
            avg[k] = mx[k] = v[k];
            
            pgc->globalsum(avg,NA);
            pgc->globalmax(mx,NA);
            
            const double nr = double(p->mpi_size);
            for(int k=0; k<NA; ++k)
            avg[k] /= nr;
        }
    }
    
    void step_end(double steptime)
    {
        tstep += steptime;
        ++steps;
        
        for(int k=0; k<N; ++k)
        {
        tlast[k] = t[k] - tmark[k];
        tmark[k] = t[k];
        }
        steplast = steptime;
    }
    
    // the split of the last step, mean over the ranks (the wait for the device: rank 0, the slowest rank)
    void step_line(lexer *p, ghostcell *pgc)
    {
        if(steps==0)
        return;
        
        double v[NA], a[NA], m[NA];
        rows(tlast,steplast,v);
        reduce(p,pgc,v,a,m);
        
        if(p->mpirank!=0)
        return;
        
        const double *n = a + N;
        const double step = a[N+NN+2];
        const double outside = step - a[laplace];
        char s[512];
        
        snprintf(s,sizeof(s),"FNPF step split [s, mean of the ranks]: step %.3g = Laplace %.3g + outside the Laplace scope %.3g",
                 step,a[laplace],outside);
        std::cout<<s<<std::endl;
        
        if(a[mg_total]>0.0)
        {
        snprintf(s,sizeof(s),"  Laplace: assembly/BC %.3g  REEFMG %.3g = fill %.3g + coarsen %.3g (upload %.3g) + solve %.3g + fill back %.3g",
                 n[n_assembly],n[n_mg],n[n_fill],n[n_coarsen],n[n_upload],n[n_solve],n[n_mgrest]);
        std::cout<<s<<std::endl;
        
        snprintf(s,sizeof(s),"  solve: preconditioner %.3g (device wait %.3g [max], transfers %.3g, barriers %.3g)  A x %.3g  halos %.3g  reductions %.3g  updates %.3g",
                 n[n_precond],m[N+n_dwait],n[n_dtrans],n[n_dbar],n[n_operator],n[n_halo],n[n_reduce],n[n_update]);
        std::cout<<s<<std::endl;
        }
        
        // outside the Laplace scope: the parts with at least 0.1 ms
        std::cout<<"  outside:";
        const int ord[] = {wavegen, fsfbc, fsfdisc, sigma, bc3d, gc3d, fsfwvel, velcalc, relax, damping,
                           wetdry, coastline, breaking, inflow, gc2d, body, print, timestep};
        const char *shortname[rk_end] =
        {
            "wavegen", "", "print", "timestep", "fsfbc", "fsfdisc", "sigma", "bc_sig", "Fi_halos", "",
            "fsfwvel", "velcalc", "relax", "damping", "wetdry", "coastline", "breaking", "inflow", "gcsl", "body"
        };
        for(int k : ord)
        if(a[k]>=1.0e-4)
        {
        snprintf(s,sizeof(s)," %s %.3g",shortname[k],a[k]);
        std::cout<<s;
        }
        snprintf(s,sizeof(s),"  RK rest %.3g  step rest %.3g",a[N+NN],a[N+NN+1]);
        std::cout<<s<<std::endl;
    }
    
    void report(lexer *p, ghostcell *pgc, bool final)
    {
        if(steps==0 || steps==reported)
        return;
        
        reported = steps;
        
        double v[NA], avg[NA], mx[NA];
        rows(t,tstep,v);
        reduce(p,pgc,v,avg,mx);
        
        // mesh refinement: the rows of the refined grids, differences of timers formed per rank
        const int NR = 11;
        double ra[NR] = {0.0}, rm[NR] = {0.0};
        if(amr!=nullptr)
        {
            const double r[NR] = {amr[1], amr[7], amr[2], amr[9], amr[10], amr[2]-amr[9]-amr[10], amr[3],
                                  amr[1]-amr[7]-amr[2]-amr[3], amr[6], amr[0], amr[4]};
            for(int k=0; k<NR; ++k)
            ra[k] = rm[k] = r[k];
            pgc->globalsum(ra,NR);
            pgc->globalmax(rm,NR);
            for(int k=0; k<NR; ++k)
            ra[k] /= double(p->mpi_size);
        }
        
        // at the end of the run every rank's rows to rank 0, for the table by rank below (where a rank
        // works longer than the others, the others wait at the next collective: the mean hides it)
        std::vector<double> all;
        if(final)
        {
            if(p->mpirank==0)
            all.resize(size_t(NA)*size_t(p->mpi_size));
            MPI_Gather(v,NA,MPI_DOUBLE,p->mpirank==0 ? all.data() : nullptr,NA,MPI_DOUBLE,0,pgc->mpi_comm);
        }
        
        if(p->mpirank!=0)
        return;
        
        const double ns = double(steps);
        const double avg_step = avg[N+NN+2];
        
        const std::streamsize pr = std::cout.precision();
        const std::ios::fmtflags fl = std::cout.flags();
        
        auto row = [&](const char *name, double a, double m, int depth)
        {
            const int ind = 2 + 2*depth;
            std::cout<<std::string(ind,' ')<<std::left<<std::setw(44-ind)<<name<<std::right
                     <<std::fixed<<std::setprecision(1)
                     <<std::setw(10)<<1000.0*a/ns
                     <<std::setw(10)<<1000.0*m/ns
                     <<std::setw(8)<<100.0*a/avg_step<<" %"<<std::endl;
        };
        
        std::cout<<std::endl<<"FNPF step profile, "<<steps<<" steps"<<(final ? " (end of run)" : "")
                 <<"  [ms/step: mean over ranks, slowest rank, % of the mean step]"<<std::endl;
        
        row("wave generation (precalc)",avg[wavegen],mx[wavegen],0);
        row("RK stages (total)",avg[rk_total],mx[rk_total],0);
        
        for(int k=fsfbc; k<rk_end; ++k)
        {
        row(label[k],avg[k],mx[k],1);
        
        // the split of the Laplace solve by REEFMG
        if(k==laplace && avg[mg_total]>0.0)
        for(int q=0; q<NN; ++q)
        if(q==n_assembly || q==n_mg || mx[N+q]>0.0)
        row(nlabel[q],avg[N+q],mx[N+q],2+ndepth[q]);
        }
        
        row("rest of the stages",avg[N+NN],mx[N+NN],1);
        row("printer + LAGOON poll",avg[print],mx[print],0);
        row("time step",avg[timestep],mx[timestep],0);
        row("rest of the step",avg[N+NN+1],mx[N+NN+1],0);
        row("step",avg_step,mx[N+NN+2],0);
        std::cout<<std::endl;
        
        // the floating bodies: their work in the parts above (the motion and the loads in body, the geometry and the
        // extrapolation in the Laplace solve)
        double bsum = 0.0, bmax = 0.0;
        for(int k=bd_velocity; k<N; ++k)
        {
        bsum += avg[k];
        bmax = mx[k]>bmax ? mx[k] : bmax;
        }
        
        if(bmax>0.0)
        {
        std::cout<<"FNPF floating bodies, in the parts above  [ms/step, as above]"<<std::endl;
        for(int k=bd_velocity; k<N; ++k)
        row(blabel[k-bd_velocity],avg[k],mx[k],0);
        row("all parts of the bodies",bsum,bsum,0);
        std::cout<<std::endl;
        }
        
        // the refined grids
        if(rm[0]>0.0)
        {
        const char *rlabel[NR] = {"composite Laplace solve","assembly, coarse operators","preconditioner","V-cycles of level 0",
                                  "V-cycles of the patches","between the levels, rest","operator products (A x)","reductions, vectors, rest",
                                  "of the solves: psi (bodies)","free surface of the patches","regrid"};
        const int rdepth[NR] = {0,1,1,2,2,2,1,1,0,0,0};
        std::cout<<"FNPF mesh refinement, in the parts above  [ms/step, as above]"<<std::endl;
        for(int k=0; k<NR; ++k)
        if(k<8 || rm[k]>0.0)
        row((amr_device[0]>0.0 && k==5) ? "on the device, transfers" : rlabel[k],ra[k],rm[k],rdepth[k]);
        if(amr_device[0]>0.0)
        std::cout<<"  on the device: "<<std::fixed<<std::setprecision(1)<<amr_device[0]/ns<<" solves per step, "
                 <<amr_device[1]/amr_device[0]<<" FAC sweeps and "<<1000.0*amr_device[2]/amr_device[0]<<" ms per solve ("<<1000.0*amr_device[3]/amr_device[0]<<" ms busy)"<<std::endl;
        if(final && !amr_text.empty())
        std::cout<<amr_text<<std::endl;
        std::cout<<std::endl;
        }
        
        // by rank [ms/step]: the parts outside the Laplace scope, the CPU parts of the Laplace solve and the
        // waiting in it (barriers: the ranks' wait for the device and for each other)
        if(final && !all.empty())
        {
            struct col {const char *name; int k;};
            const col cols[] =
            {
                {"wavegen",wavegen}, {"fsfbc",fsfbc}, {"fsfdisc",fsfdisc}, {"bc_sig",bc3d}, {"Fi_halo",gc3d},
                {"fsfwvel",fsfwvel}, {"velcalc",velcalc}, {"relax",relax}, {"damping",damping}, {"wetdry",wetdry},
                {"breaking",breaking}, {"gcsl",gc2d}, {"assembly",N+n_assembly}, {"fill",N+n_fill},
                {"coarsen",N+n_coarsen}, {"transfer",N+n_dtrans}, {"barriers",N+n_dbar}, {"dev_wait",N+n_dwait},
                {"RK_rest",N+NN}, {"step",N+NN+2}
            };
            std::cout<<"FNPF step profile by rank [ms/step]"<<std::endl<<"rank";
            for(const col &c : cols)
            std::cout<<std::setw(9)<<c.name;
            std::cout<<std::endl;
            for(int r=0; r<p->mpi_size; ++r)
            {
                std::cout<<std::setw(4)<<r;
                for(const col &c : cols)
                std::cout<<std::fixed<<std::setprecision(1)<<std::setw(9)<<1000.0*all[size_t(r)*NA+c.k]/ns;
                std::cout<<std::endl;
            }
            std::cout<<std::endl;
        }
        
        std::cout.precision(pr);
        std::cout.flags(fl);
    }
}
