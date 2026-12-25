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

#include"surfer_coupling.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"output_folder.h"
#include<mpi.h>
#include<cmath>
#include<iostream>
#include<fstream>
#include<algorithm>

// the window: the cells of the grid that lie in it (a uniform map with the smallest cell of the grid)
void surfer_coupling::ini(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    double h = 1.0e20, hy = 1.0e20;
    for(int ii=0; ii<p->knox; ++ii) h = std::min(h,p->DXN[ii+marge]);
    for(int jj=0; jj<p->knoy; ++jj) hy = std::min(hy,p->DYN[jj+marge]);
    h = pgc->globalmin(h); hy = pgc->globalmin(hy);

    if(wx1<=wx0) {wx0 = p->global_xmin; wx1 = p->global_xmax;}
    if(wy1<=wy0) {wy0 = p->global_ymin; wy1 = p->global_ymax;}
    wx0 = std::max(wx0,p->global_xmin); wx1 = std::min(wx1,p->global_xmax);
    wy0 = std::max(wy0,p->global_ymin); wy1 = std::min(wy1,p->global_ymax);
    // on the cells of a uniform grid
    wx0 = p->global_xmin+h*std::floor((wx0-p->global_xmin)/h+1.0e-6);
    const int nx = std::max(8,int(std::lround((wx1-wx0)/h)));
    int ny = 1;
    if(p->j_dir==1)
    {
        wy0 = p->global_ymin+hy*std::floor((wy0-p->global_ymin)/hy+1.0e-6);
        ny = std::max(1,int(std::lround((wy1-wy0)/hy)));
    }
    W.size(nx,ny,wx0,wy0,(wx1-wx0)/nx,(wy1-wy0)/ny);

    // the bed
    std::vector<float> zb(size_t(nx)*ny,0.0f);
    for(int jj=0; jj<ny; ++jj)
    for(int ii=0; ii<nx; ++ii)
    {
        const double x = W.x0+(ii+0.5)*W.dx, y = W.y0+(jj+0.5)*W.dy;
        if(x<p->originx || x>=p->endx || (p->j_dir==1 && (y<p->originy || y>=p->endy))) continue;
        i = std::max(0,std::min(p->posc_i(x),p->knox-1));
        j = p->j_dir==1 ? std::max(0,std::min(p->posc_j(y),p->knoy-1)) : 0;
        zb[W.id(ii,jj)] = float(d->bed(i,j)-p->wd);
    }
    MPI_Allreduce(MPI_IN_PLACE,zb.data(),int(zb.size()),MPI_FLOAT,MPI_SUM,pgc->mpi_comm);
    W.bed(zb);

    // the line-ups: outside only
    if(doutside>0.0)
    {
        std::vector<std::unique_ptr<surfer>> keep;
        for(auto &q : S) if(q->single || W.depth(q->b.hx,q->b.hy)>=doutside) keep.push_back(std::move(q));
        S.swap(keep);
        for(size_t n=0; n<S.size(); ++n) S[n]->owner = int(n)%p->mpi_size;
    }
    tlast.assign(ny,-1.0e20);
    xlast.assign(ny,0.0);

    if(p->mpirank==0)
    {
        output_folder(outdir);
        std::cout<<"Z 60: "<<S.size()<<(S.size()==1 ? " surfer" : " surfers")<<" on a window of "<<nx<<" x "<<ny<<" cells"
                 <<std::endl;
        std::ofstream f((outdir+"/REEF3D-Surfer-rides.dat").c_str());
        for(size_t n=0; n<S.size(); ++n) if(S[n]->single) f<<"# surfer "<<n+1<<": "<<S[n]->b.name<<"\n";
        f<<"# end: 1 missed, 2 washed (white water before it stood), 3 caught (by the white water), 4 dived (nose), 5 fell, 6 lost (off the back of the wave),"
         <<" 7 faded, 8 ashore, 9 rode out of the window\n";
        f<<"# surfer  skill  place_x place_y  end  t_paddle t_stand t_end[s]  x y stand  x y end[m]  length[m]  along_crest[m]  time[s]  v_mean v_max[m/s]"
         <<"  wave_height[m]  steepest_slope  time_in_pocket[s]  max_load  turns  direction(1 right -1 left)"<<std::endl;
        for(auto &q : S) if(q->single)
        {
            std::ofstream g((outdir+"/REEF3D-Surfer-"+q->b.name+".dat").c_str());
            g<<"# time  x y z  vx vy vz[m/s]  state(0 waiting 1 paddling 2 standing up 3 riding 4 resting)  lean[deg]  load  speed_through_water[m/s]  drag[N]"
             <<"  trim[deg]  broken_water_left right[m]  height_on_the_face(0 trough 1 crest)  crest_speed[m/s]  wave_height[m]  lines_tried"<<std::endl;
        }
    }
    started = true;
}

void surfer_coupling::gather(lexer *p, fdm_nhf *d, ghostcell *pgc, double t)
{
    const size_t n = size_t(W.nx)*W.ny;
    buf.assign(5*n,0.0f);

    for(int jj=0; jj<W.ny; ++jj)
    {
        const double y = W.y0+(jj+0.5)*W.dy;
        if(p->j_dir==1 && (y<p->originy || y>=p->endy)) continue;
        for(int ii=0; ii<W.nx; ++ii)
        {
            const double x = W.x0+(ii+0.5)*W.dx;
            if(x<p->originx || x>=p->endx) continue;
            i = std::max(0,std::min(p->posc_i(x),p->knox-1));
            j = p->j_dir==1 ? std::max(0,std::min(p->posc_j(y),p->knoy-1)) : 0;
            k = p->knoz-1;
            float *q = &buf[5*W.id(ii,jj)];
            q[0] = float(p->wet[IJ]>0 ? d->eta(i,j) : d->bed(i,j)-p->wd);
            if(p->wet[IJ]==0) continue;
            q[1] = float(d->U[IJK]);
            q[2] = p->j_dir==1 ? float(d->V[IJK]) : 0.0f;
            q[3] = float(d->W[IJK]);
            // the flag of the breaking model; what is white water: surfer_wave::whitewater
            q[4] = float(p->A550>0 && d->breaking(i,j)>0);
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,buf.data(),int(buf.size()),MPI_FLOAT,MPI_SUM,pgc->mpi_comm);

    surfer_wave::frame &f = W.next();
    for(size_t c=0; c<n; ++c)
    {
        const float *q = &buf[5*c];
        f.eta[c] = q[0]; f.u[c] = q[1]; f.v[c] = q[2]; f.w[c] = q[3]; f.brk[c] = q[4];
    }
    W.push(t);
}
