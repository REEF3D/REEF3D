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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"fnpf_iwave.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include<cmath>
#include<cstdio>
#include<sys/stat.h>
#include<sstream>
#include<string>
#include"lagoon_output.h"
#include"output_folder.h"
#include<sys/types.h>

//  Output in ./REEF3D_FNPF_IW
//    REEF3D-FNPF-IW-Gauges.dat   eta and eta_l at the P 51 gauges, every step
//    REEF3D-FNPF-IW-Energy.dat   energy and displaced volumes, every step
//    REEF3D-FNPF-IW-Slice-<n>-<rank>.dat   surface and interface fields, every A 464 s
//    REEF3D-FNPF-IW-Section-<n>-<rank>.dat node positions, potential and velocity of
//                                          both layers (A 466 1), every A 464 s
//  and in ./REEF3D_FNPF_IW_VTP (P 180 1, interval P 181 / P 182 as for the FNPF FSF)
//    REEF3D-FNPF-IW-FSF-<n>.pvtp         free surface: eta, Phi_s, velocity
//    REEF3D-FNPF-IW-Interface-<n>.pvtp   interface: eta_l, phi_u^I, phi_l^I, psi,
//                                        velocity of the upper and of the lower layer
void fnpf_iwave::print_ini(lexer *p, ghostcell *pgc)
{
    if(p->mpirank==0)
    mkdir("./REEF3D_FNPF_IW",0777);

    MPI_Barrier(pgc->mpi_comm);

    ngauge = p->P51;
    giloc.assign(ngauge,0);
    gjloc.assign(ngauge,0);
    gflag.assign(ngauge,0);

    for(int n=0; n<ngauge; ++n)
    {
        giloc[n] = p->posc_i(p->P51_x[n]);
        gjloc[n] = (p->j_dir==0 ? 0 : p->posc_j(p->P51_y[n]));

        if(giloc[n]>=0 && giloc[n]<p->knox && gjloc[n]>=0 && gjloc[n]<p->knoy)
        gflag[n]=1;
    }

    if(p->mpirank==0)
    {
        if(ngauge>0)
        {
        if(reefckpt_open(gout,"./REEF3D_FNPF_IW/REEF3D-FNPF-IW-Gauges.dat",p->I45))   // I 45: continued
        {
        gout<<"number of gauges: "<<ngauge<<endl;
        for(int n=0; n<ngauge; ++n)
        gout<<n+1<<"\t"<<p->P51_x[n]<<"\t"<<p->P51_y[n]<<endl;
        gout<<"time";
        for(int n=0; n<ngauge; ++n)
        gout<<"\t eta_P"<<n+1<<"\t etal_P"<<n+1;
        gout<<endl;
        }
        }

        if(reefckpt_open(eout,"./REEF3D_FNPF_IW/REEF3D-FNPF-IW-Energy.dat",p->I45))
        {
        eout<<"h_u "<<hu<<" R "<<R<<" Nl "<<Nl<<" Nu "<<Nu<<endl;
        eout<<"time\t E/rho_l\t KE/rho_l\t PE/rho_l\t vol_eta\t vol_etal\t mean_iter"<<endl;
        }

        // parameters for the post-processing
        ofstream par("./REEF3D_FNPF_IW/REEF3D-FNPF-IW-Parameters.dat");
        par<<setprecision(12);
        par<<"hu "<<hu<<endl<<"hl "<<hlth<<endl<<"R "<<R<<endl<<"g "<<g<<endl<<"wd "<<wd<<endl;
        par<<"Nu "<<Nu<<endl<<"Nl "<<Nl<<endl<<"stretch "<<stretch<<endl;
        par<<"wtype "<<wtype<<endl<<"mode "<<mode<<endl<<"amp "<<amp<<endl;
        par<<"T "<<wT<<endl<<"k "<<kw<<endl<<"omega "<<ww<<endl<<"c "<<cw<<endl;
        par<<"a_surf "<<asurf<<endl<<"a_int "<<ai<<endl;
        par<<"c0 "<<c0<<endl<<"alpha "<<alpha<<endl<<"beta "<<beta<<endl<<"lambda "<<lam<<endl;
        par<<"gamma "<<gam<<endl<<"xs "<<xs<<endl<<"xmin "<<p->xcoormin<<endl<<"xmax "<<p->xcoormax<<endl;
        par<<"Lgen "<<p->B96_1<<endl<<"Lbeach "<<p->B96_2<<endl;
        par<<"procs "<<p->M10<<endl;
        par.close();
    }

    tprint = 0.0;
    nprint = 0;

    tvtp = 0.0;
    nvtp = 0;
    nvol = 0;

}

void fnpf_iwave::print(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    print_gauges(p,pgc);

    const bool slice_due = (dtprint>0.0 && p->simtime >= tprint - 1.0e-9*MAX(dtprint,1.0));

    // VTP of the free surface and the interface with the FNPF FSF print keys:
    // P 180 1, every P 181 iterations or every P 182 seconds
    bool vtp_due = false;
    if(p->P180==1)
    {
        if(p->P182>0.0 && p->simtime >= tvtp - 1.0e-9*MAX(p->P182,1.0))
        vtp_due = true;

        if(p->P182<=0.0 && p->P181>0 && p->count%p->P181==0)
        vtp_due = true;
    }

    if(!slice_due && !vtp_due)
    return;

    // diagnostics (phi_u^I, w, velocities) of the new state itself, not of
    // the last RK stage: one extra solve per output
    if(p->count>0)
    {
    geometry(p,pgc,eta,etal);
    laplace(p,pgc,eta,fis,etal,psi);
    }

    if(slice_due)
    {
        print_slice(p,pgc);

        if(p->A466==1)
        print_section(p,pgc);

        ++nprint;
        tprint += dtprint;
    }

    if(vtp_due)
    {
        print_vtp(p,c,pgc);

        if(p->P182>0.0)
        tvtp += p->P182;
    }
}

void fnpf_iwave::print_gauges(lexer *p, ghostcell *pgc)
{
    if(ngauge<=0)
    return;

    std::vector<double> v(2*ngauge,-1.0e20);

    for(int n=0; n<ngauge; ++n)
    if(gflag[n]==1)
    {
        i=giloc[n];
        j=gjloc[n];
        v[2*n]   = eta(i,j);
        v[2*n+1] = etal(i,j);
    }

    pgc->globalmax(&v[0],2*ngauge);

    if(p->mpirank==0)
    {
        gout<<setprecision(10)<<p->simtime;
        for(int n=0; n<2*ngauge; ++n)
        gout<<"\t"<<v[n];
        gout<<endl;
    }
}

void fnpf_iwave::print_slice(lexer *p, ghostcell *pgc)
{
    char name[256];
    snprintf(name,sizeof(name),"./REEF3D_FNPF_IW/REEF3D-FNPF-IW-Slice-%06d-%04d.dat",nprint,p->mpirank);

    ofstream out(name);
    out<<setprecision(10);
    out<<"time "<<p->simtime<<endl;
    out<<"x y bed eta eta_l Phi_s phi_uI psi w_s w_I"<<endl;

    SLICELOOP4
    out<<p->XP[IP]<<" "<<p->YP[JP]<<" "<<bed(i,j)<<" "<<eta(i,j)<<" "<<etal(i,j)<<" "
       <<fis(i,j)<<" "<<X(i,j)<<" "<<psi(i,j)<<" "<<ws(i,j)<<" "<<0.5*(wu(i,j)+wl(i,j))<<endl;

    out.close();
}

//  Both layers at the nodes, with u = Phi_x + sigma_x Phi_sigma and
//  w = sigma_z Phi_sigma, from the solve of the printed state.
void fnpf_iwave::print_section(lexer *p, ghostcell *pgc)
{
    char name[256];
    snprintf(name,sizeof(name),"./REEF3D_FNPF_IW/REEF3D-FNPF-IW-Section-%06d-%04d.dat",nprint,p->mpirank);

    ofstream out(name);
    out<<setprecision(8);
    out<<"time "<<p->simtime<<endl;
    out<<"x y z phi u w layer"<<endl;

    slice &f = fis;
    slice &s = psi;
    slice &e = eta;
    slice &l = etal;

    SLICELOOP4
    {
        const double dxc = p->DXP[IP]+p->DXP[IM1];
        const double dyc = p->DYP[JP]+p->DYP[JM1];
        const double ydir = p->j_dir==1 ? 1.0 : 0.0;

        const double zb = bed(i,j);
        const double zi = wd - hu + l(i,j);
        const double zs = wd + e(i,j);
        const double Dl = zi-zb, Du = zs-zi;

        for(int jl=0; jl<=Nl; ++jl)
        {
            const double sg=sgl[jl];
            double ds;
            if(jl==0)      { ds=0.0; for(int q=0;q<nB;++q)  ds+=wB[q]*phiL(i,j,q,s); }
            else if(jl==Nl){ ds=0.0; for(int q=0;q<nIL;++q) ds+=wIL[q]*phiL(i,j,Nl-q,s); }
            else ds = l1m[jl]*phiL(i,j,jl-1,s) + l10[jl]*phiL(i,j,jl,s) + l1p[jl]*phiL(i,j,jl+1,s);

            const double sx = -((1.0-sg)*bx(i,j) + sg*lx(i,j))/Dl;
            const double sy = -((1.0-sg)*by(i,j) + sg*ly(i,j))/Dl;
            const double px = (phiL(i+1,j,jl,s)-phiL(i-1,j,jl,s))/dxc;
            const double py = (phiL(i,j+1,jl,s)-phiL(i,j-1,jl,s))/dyc*ydir;

            out<<p->XP[IP]<<" "<<p->YP[JP]<<" "<<zb+sg*Dl<<" "<<phiL(i,j,jl,s)<<" "
               <<px+sx*ds<<" "<<ds/Dl<<" 0"<<endl;
            (void)sy; (void)py;
        }

        for(int ju=0; ju<=Nu; ++ju)
        {
            const double sg=sgu[ju];
            double ds;
            if(ju==0)       { ds=0.0; for(int q=0;q<nIU;++q) ds+=wIU[q]*phiU(i,j,q,f); }
            else if(ju==Nu) { ds=0.0; for(int q=0;q<nS;++q)  ds+=wS[q]*phiU(i,j,Nu-q,f); }
            else ds = u1m[ju]*phiU(i,j,ju-1,f) + u10[ju]*phiU(i,j,ju,f) + u1p[ju]*phiU(i,j,ju+1,f);

            const double sx = -((1.0-sg)*lx(i,j) + sg*ex(i,j))/Du;
            const double px = (phiU(i+1,j,ju,f)-phiU(i-1,j,ju,f))/dxc;

            out<<p->XP[IP]<<" "<<p->YP[JP]<<" "<<zi+sg*Du<<" "<<phiU(i,j,ju,f)<<" "
               <<px+sx*ds<<" "<<ds/Du<<" 1"<<endl;
        }
    }

    out.close();
}

//  Energy per unit lower-layer density (Latheef & Kong Yi Ting 2026, eq. 51,
//  written with psi = R phi_u^I - phi_l^I):
//    E/rho_l = R/2 int(g eta^2 + Phi_s eta_t) + 1/2 int((1-R) g eta_l^2 - psi eta_l_t)
//  eta_t and eta_l_t are the tendencies of the current state (RK stage 1).
void fnpf_iwave::energy(lexer *p, ghostcell *pgc)
{
    double ke=0.0, pe=0.0, ve=0.0, vl=0.0;

    SLICELOOP4
    {
        const double A = p->DXN[IP]*(p->j_dir==1 ? p->DYN[JP] : 1.0);

        pe += 0.5*A*(R*g*eta(i,j)*eta(i,j) + (1.0-R)*g*etal(i,j)*etal(i,j));
        ke += 0.5*A*(R*fis(i,j)*Ke(i,j) - psi(i,j)*Kl(i,j));
        ve += A*eta(i,j);
        vl += A*etal(i,j);
    }

    double v[4]={ke,pe,ve,vl};
    MPI_Allreduce(MPI_IN_PLACE,v,4,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    if(p->mpirank==0)
    eout<<setprecision(10)<<p->simtime<<"\t"<<v[0]+v[1]<<"\t"<<v[0]<<"\t"<<v[1]
        <<"\t"<<v[2]<<"\t"<<v[3]<<"\t"<<double(itsum)/double(MAX(nsolve,1))<<endl;
}

//  Free surface and interface as VTP polydata on the FNPF surface mesh,
//  with the FNPF FSF print keys (P 180, P 181, P 182).  Values are cell
//  centred and averaged to the nodes as in fnpf_vtp_fsf.
//    surface:   z = d + eta,          eta, Phi_s, velocity (u, v, w)
//    interface: z = d - h_u + eta_l,  eta_l, phi_u^I, phi_l^I, psi,
//               velocity of the upper and of the lower layer at the interface
//  Horizontal velocity of a trace: grad phi = grad phi^trace - grad z_trace * w.
void fnpf_iwave::print_vtp(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    SLICELOOP4
    {
        const double fx = ddx(p,fis,i,j), fy = ddy(p,fis,i,j);
        const double Xx = ddx(p,X,i,j),   Xy = ddy(p,X,i,j);
        const double sx = ddx(p,psi,i,j), sy = ddy(p,psi,i,j);
        const double Ex = ex(i,j), Ey = ey(i,j), Lx = lx(i,j), Ly = ly(i,j);

        // free surface
        vx1(i,j) = fx - Ex*ws(i,j);
        vy1(i,j) = fy - Ey*ws(i,j);
        vz1(i,j) = ws(i,j);

        // upper layer at the interface
        vx2(i,j) = Xx - Lx*wu(i,j);
        vy2(i,j) = Xy - Ly*wu(i,j);
        vz2(i,j) = wu(i,j);

        // lower layer at the interface, phi_l^I = R X - psi
        phl(i,j) = R*X(i,j) - psi(i,j);
        vx3(i,j) = (R*Xx - sx) - Lx*wl(i,j);
        vy3(i,j) = (R*Xy - sy) - Ly*wl(i,j);
        vz3(i,j) = wl(i,j);
    }

    slice *sl[]={&vx1,&vy1,&vz1,&vx2,&vy2,&vz2,&vx3,&vy3,&vz3,&phl};
    for(slice *f : sl)
    bc_slice(p,pgc,*f);

    std::vector<vtpfield> fs = { {"eta",{&eta,0,0},1}, {"Phi_s",{&fis,0,0},1}, {"velocity",{&vx1,&vy1,&vz1},3} };
    vtp_write(p,c,pgc,"FSF",wd,eta,fs);

    std::vector<vtpfield> fi = { {"eta_l",{&etal,0,0},1}, {"phi_u_I",{&X,0,0},1}, {"phi_l_I",{&phl,0,0},1},
                                 {"psi",{&psi,0,0},1}, {"velocity_upper",{&vx2,&vy2,&vz2},3},
                                 {"velocity_lower",{&vx3,&vy3,&vz3},3} };
    vtp_write(p,c,pgc,"Interface",wd-hu,etal,fi);

    ++nvtp;
}

namespace
{
lagoon_surface *lagoon_iw_surface = nullptr;    // P 18
lagoon_surface *lagoon_iw_interface = nullptr;
}

//  One surface of the two-layer model as VTP: the free surface or the interface at its
//  real elevation zbase + zf.  The piece is made in memory; lagoon_surface::piece writes
//  the file where files are wanted (P 18 0, 2) and puts it into the LAGOON store (P 18 1, 2).
void fnpf_iwave::vtp_write(lexer *p, fdm_fnpf *c, ghostcell *pgc, const char *stem, double zbase, slice &zf,
                           const std::vector<vtpfield> &fields)
{
    char name[256];
    const int num = (p->P15==2 ? p->count : nvtp);
    const int np  = p->pointnum2D;
    const bool fsf = (stem[0]=='F');

    // parallel header (P 18 1: the store instead)
    if(p->mpirank==0 && lagoon_output::vtu_files(p))
    {
        output_folder("./REEF3D_FNPF_IW_VTP");  // the folder with the first file
        snprintf(name,sizeof(name),"./REEF3D_FNPF_IW_VTP/REEF3D-FNPF-IW-%s-%08i.pvtp",stem,num);
        ofstream result(name);

        vtp3D::beginningParallel(p,result);
        vtp3D::pointsParallel(result);
        result<<"<PPointData>\n";
        for(const vtpfield &q : fields)
        {
            result<<"<PDataArray type=\"Float32\" Name=\""<<q.name<<"\"";
            if(q.nc==3) result<<" NumberOfComponents=\"3\"";
            result<<"/>\n";
        }
        result<<"</PPointData>\n";

        char pname[256];
        for(int r=0; r<p->M10; ++r)
        {
            snprintf(pname,sizeof(pname),"REEF3D-FNPF-IW-%s-%08i-%06i.vtp",stem,num,r+1);
            result<<"<Piece Source=\""<<pname<<"\"/>\n";
        }
        vtp3D::endingParallel(result);
        result.close();
    }

    // offsets: points, fields, connectivity, offsets
    std::vector<int> off;
    off.push_back(0);
    off.push_back(off.back() + int(sizeof(float))*np*3 + int(sizeof(int)));
    for(const vtpfield &q : fields)
    off.push_back(off.back() + int(sizeof(float))*np*q.nc + int(sizeof(int)));
    off.push_back(off.back() + int(sizeof(int))*p->polygon_sum*3 + int(sizeof(int)));
    off.push_back(off.back() + int(sizeof(int))*p->polygon_sum + int(sizeof(int)));

    snprintf(name,sizeof(name),"./REEF3D_FNPF_IW_VTP/REEF3D-FNPF-IW-%s-%08i-%06i.vtp",stem,num,p->mpirank+1);
    std::ostringstream result(std::ios::out | std::ios::binary);

    vtp3D::beginning(p,result,np,0,0,0,p->polygon_sum);

    int m=0;
    vtp3D::points(result,&off[0],m);

    result<<"<PointData>\n";
    for(const vtpfield &q : fields)
    {
        result<<"<DataArray type=\"Float32\" Name=\""<<q.name<<"\"";
        if(q.nc==3) result<<" NumberOfComponents=\"3\"";
        result<<" format=\"appended\" offset=\""<<off[m]<<"\"/>\n";
        ++m;
    }
    result<<"</PointData>\n";

    vtp3D::polys(result,&off[0],m);
    vtp3D::ending(result);

    // every array made in a buffer and written at once
    std::vector<float> fb;
    fb.reserve(size_t(np)*3);
    auto put_size = [&](int bytes){ result.write((char*)&bytes, sizeof(int)); };
    auto put_floats = [&](){ result.write((char*)fb.data(), std::streamsize(sizeof(float)*fb.size())); fb.clear(); };

    // points
    put_size(int(sizeof(float))*np*3);
    TPSLICELOOP
    {
        fb.push_back(float(p->Xout(p->XN[IP1],p->YN[JP1])));
        fb.push_back(float(p->Yout(p->XN[IP1],p->YN[JP1])));
        fb.push_back(float(zbase + p->sl_ipol4(zf)));
    }
    put_floats();

    // fields
    for(const vtpfield &q : fields)
    {
        put_size(int(sizeof(float))*np*q.nc);
        TPSLICELOOP
        for(int cc=0; cc<q.nc; ++cc)
        fb.push_back(float(p->sl_ipol4(*q.f[cc])));
        put_floats();
    }

    // connectivity, as fnpf_vtp_fsf
    std::vector<int> ib;
    ib.reserve(size_t(p->polygon_sum)*3);
    put_size(int(sizeof(int))*p->polygon_sum*3);
    SLICEBASELOOP
    {
        ib.push_back(int(c->nodeval2D(i-1,j-1))-1);
        ib.push_back(int(c->nodeval2D(i,j-1))-1);
        ib.push_back(int(c->nodeval2D(i,j))-1);

        ib.push_back(int(c->nodeval2D(i-1,j-1))-1);
        ib.push_back(int(c->nodeval2D(i,j))-1);
        ib.push_back(int(c->nodeval2D(i-1,j))-1);
    }
    result.write((char*)ib.data(), std::streamsize(sizeof(int)*ib.size()));

    ib.clear();
    put_size(int(sizeof(int))*p->polygon_sum);
    for(int q=0; q<p->polygon_sum; ++q)
    ib.push_back((q+1)*3);
    result.write((char*)ib.data(), std::streamsize(sizeof(int)*ib.size()));

    vtp3D::footer(result);

    // the file (P 18 0, 2) and the piece in the LAGOON store (P 18 1: instead of the file, P 18 2: as well)
    std::string piece = std::move(result).str();
    if(fsf)
    lagoon_surface::piece(p,pgc,lagoon_iw_surface,"FNPF","free_surface","REEF3D_FNPF_IW_VTP",name,num,piece);
    else
    lagoon_surface::piece(p,pgc,lagoon_iw_interface,"FNPF","interface","REEF3D_FNPF_IW_VTP",name,num,piece);
}

//  The volume of the two-layer grid into the LAGOON store (P 18 1, 2), at the FNPF
//  volume print times (P 20, P 30, P 35): every column from the bed to the interface
//  (Nl+1 levels of the lower layer) and from the interface to the surface (Nu+1 levels
//  of the upper layer). The interface is there twice, at the same height: as the top
//  of the lower layer and the bottom of the upper one, so the jump of the potential and
//  of the tangential velocity across it stays a jump. Values are cell centred and
//  averaged to the nodes as the surfaces (print_vtp).
//    Fi         the potential of the layer (phi_l, phi_u), named as the single-layer FNPF volume
//    velocity   grad phi (u, v, w), as print_section
//    layer      0 lower, 1 upper
//    density    rho / rho_l: 1 lower, R upper
//  Nominal sigma of a level: its height above a flat bed at rest over wd; the
//  real heights go into the store's level offsets.
void fnpf_iwave::print_volume(lexer *p, ghostcell *pgc, lagoon_output *store)
{
    if(store==nullptr)
    {
        if(p->mpirank==0 && nvol==0)
        cout<<"FNPF-IW: the two-layer volume is written to the LAGOON store only (P 18 1 or 2)"<<endl;
        ++nvol;
        return;
    }

    // the state itself, not the last RK stage (as print)
    if(p->count>0)
    {
    geometry(p,pgc,eta,etal);
    laplace(p,pgc,eta,fis,etal,psi);
    }

    const int nx = p->knox+1, ny = p->knoy+1;
    const int nzl = Nl+1, nzu = Nu+1, nz = nzl+nzu;
    const size_t column = size_t(nx)*ny, n = column*nz;

    std::vector<double> levels(nz);
    const double rest = wd>0.0 ? (wd-hu)/wd : 0.0;
    for(int k=0; k<nzl; ++k) levels[k]     = rest*sgl[k];
    for(int k=0; k<nzu; ++k) levels[nzl+k] = rest + (1.0-rest)*sgu[k];

    std::vector<float> z(n), phi(n), vel(3*n), layer(n), dens(n);

    slice4 tz(p), tf(p), tu(p), tv(p), tw(p);
    slice &s = psi;
    slice &f = fis;
    const double ydir = p->j_dir==1 ? 1.0 : 0.0;

    for(int k=0; k<nz; ++k)
    {
        const bool upper = k>=nzl;
        const int jl = k, ju = k-nzl;

        SLICELOOP4
        {
            const double dxc = p->DXP[IP]+p->DXP[IM1];
            const double dyc = p->DYP[JP]+p->DYP[JM1];
            const double zb = bed(i,j);
            const double zi = wd - hu + etal(i,j);
            const double zs = wd + eta(i,j);

            if(!upper)
            {
                const double Dl = zi-zb, sg = sgl[jl];
                double ds;
                if(jl==0)       { ds=0.0; for(int q=0;q<nB;++q)  ds+=wB[q]*phiL(i,j,q,s); }
                else if(jl==Nl) { ds=0.0; for(int q=0;q<nIL;++q) ds+=wIL[q]*phiL(i,j,Nl-q,s); }
                else ds = l1m[jl]*phiL(i,j,jl-1,s) + l10[jl]*phiL(i,j,jl,s) + l1p[jl]*phiL(i,j,jl+1,s);

                const double sx = -((1.0-sg)*bx(i,j) + sg*lx(i,j))/Dl;
                const double sy = -((1.0-sg)*by(i,j) + sg*ly(i,j))/Dl;
                const double px = (phiL(i+1,j,jl,s)-phiL(i-1,j,jl,s))/dxc;
                const double py = (phiL(i,j+1,jl,s)-phiL(i,j-1,jl,s))/dyc*ydir;

                tz(i,j) = zb + sg*Dl;
                tf(i,j) = phiL(i,j,jl,s);
                tu(i,j) = px + sx*ds;
                tv(i,j) = (py + sy*ds)*ydir;
                tw(i,j) = ds/Dl;
            }
            else
            {
                const double Du = zs-zi, sg = sgu[ju];
                double ds;
                if(ju==0)       { ds=0.0; for(int q=0;q<nIU;++q) ds+=wIU[q]*phiU(i,j,q,f); }
                else if(ju==Nu) { ds=0.0; for(int q=0;q<nS;++q)  ds+=wS[q]*phiU(i,j,Nu-q,f); }
                else ds = u1m[ju]*phiU(i,j,ju-1,f) + u10[ju]*phiU(i,j,ju,f) + u1p[ju]*phiU(i,j,ju+1,f);

                const double sx = -((1.0-sg)*lx(i,j) + sg*ex(i,j))/Du;
                const double sy = -((1.0-sg)*ly(i,j) + sg*ey(i,j))/Du;
                const double px = (phiU(i+1,j,ju,f)-phiU(i-1,j,ju,f))/dxc;
                const double py = (phiU(i,j+1,ju,f)-phiU(i,j-1,ju,f))/dyc*ydir;

                tz(i,j) = zi + sg*Du;
                tf(i,j) = phiU(i,j,ju,f);
                tu(i,j) = px + sx*ds;
                tv(i,j) = (py + sy*ds)*ydir;
                tw(i,j) = ds/Du;
            }
        }

        slice *sl[]={&tz,&tf,&tu,&tv,&tw};
        for(slice *q : sl)
        bc_slice(p,pgc,*q);

        TPSLICELOOP
        {
            const size_t m = size_t(k)*column + size_t(j+1)*nx + size_t(i+1);
            z[m]       = float(p->sl_ipol4(tz));
            phi[m]     = float(p->sl_ipol4(tf));
            vel[3*m]   = float(p->sl_ipol4(tu));
            vel[3*m+1] = float(p->sl_ipol4(tv));
            vel[3*m+2] = float(p->sl_ipol4(tw));
            layer[m]   = upper ? 1.0f : 0.0f;
            dens[m]    = upper ? float(R) : 1.0f;
        }
    }

    std::vector<std::pair<lagoon_store::variable, std::vector<float> > > fields;
    fields.push_back({{"velocity",3,"m/s"}, std::move(vel)});
    fields.push_back({{"Fi",1,"m2/s"}, std::move(phi)});
    fields.push_back({{"layer",1,""}, std::move(layer)});
    fields.push_back({{"density",1,""}, std::move(dens)});

    const int num = (p->P15==2 ? p->count : nvol);
    store->sigma_piece(p,pgc,levels,z,fields,num,"REEF3D_FNPF_IW");
    ++nvol;
}
