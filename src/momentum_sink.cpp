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

#include"momentum_sink.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include<algorithm>

namespace
{
    double kernel(double r)
    {
        r = fabs(r);
        return r < 2.0 ? 0.25*(1.0 + cos(0.5*PI*r)) : 0.0;
    }

    double ramp(double s)
    {
        return s <= 0.0 ? 0.0 : s >= 1.0 ? 1.0 : s;
    }

    // the kernel around a point in one direction: a 2D grid has one row of cells, which takes all
    struct row
    {
        int a = 0, b = -1;
        std::vector<double> w;
        double operator()(int q) const {return w[q-a];}
    };
}

momentum_sink::momentum_sink()
{
    sets().push_back(this);
}

momentum_sink::~momentum_sink()
{
    auto &s = sets();
    s.erase(std::remove(s.begin(),s.end(),this),s.end());
}

std::vector<momentum_sink*> &momentum_sink::sets()
{
    static std::vector<momentum_sink*> all;
    return all;
}

bool momentum_sink::any()
{
    return !sets().empty();
}

void momentum_sink::set(std::vector<double> x, std::vector<double> f)
{
    x_ = std::move(x);
    f_ = std::move(f);
}

void momentum_sink::normalize(ghostcell *pgc, std::vector<double> &sum)
{
    scale_.assign(sum.size(),0.0);
    if(sum.empty())
    return;

    MPI_Allreduce(sum.data(),scale_.data(),int(sum.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    for(double &s : scale_)
    s = s > 0.25 ? 1.0/s : s > 0.0 ? 4.0 : 0.0;
}

// ---- CFD

void momentum_sink::cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    for(momentum_sink *s : sets())
    {
        std::vector<double> sum(s->x_.size(),0.0);
        s->spread(p,a,s->x_,s->f_,1,nullptr,&sum);
        s->normalize(pgc,sum);
        s->spread(p,a,s->x_,s->f_,1,nullptr,nullptr);
        if(p->G1>0)
        {
            s->xs_ = s->x_;
            s->fs_ = s->f_;
        }
    }
}

void momentum_sink::cfd_patch(lexer *p, fdm *a, int fmax, const std::function<void(const double*,int*)> &width)
{
    for(momentum_sink *s : sets())
    if(s->scale_.size()==s->xs_.size())
    s->spread(p,a,s->xs_,s->fs_,fmax,&width,nullptr);
}

void momentum_sink::spread(lexer *p, fdm *a, const std::vector<double> &xq, const std::vector<double> &fq, int fmax, const std::function<void(const double*,int*)> *width, std::vector<double> *sum)
{
    const bool surface = p->F30>0 || p->F40>0 || p->F80>0;
    const bool solid = p->solidread>0, topo = p->toporead>0, body = p->X10==1;
    const double rho = p->W1;
    const int n[3] = {p->knox,p->knoy,p->knoz};

    field *ext[3] = {&a->Fext,&a->Gext,&a->Hext};
    int *flag[3] = {p->flag1,p->flag2,p->flag3};
    const int di[3] = {1,0,0}, dj[3] = {0,1,0}, dk[3] = {0,0,1};
    double *XN[3] = {p->XN,p->YN,p->ZN}, *XP[3] = {p->XP,p->YP,p->ZP};
    double *DN[3] = {p->DXN,p->DYN,p->DZN};
    const int last[3] = {p->knox-p->ulast,p->knoy-p->vlast,p->knoz-p->wlast};

    row face[3], cell[3];

    for(int q=0; q<int(xq.size()/3); ++q)
    {
        const double *x = &xq[3*q], *f = &fq[3*q];
        if(f[0]==0.0 && f[1]==0.0 && f[2]==0.0)
        continue;

        // the cell of the point, or the nearest one of this grid
        const int at[3] = {std::clamp(p->posc_i(x[0]),0,n[0]-1), p->j_dir==1 ? std::clamp(p->posc_j(x[1]),0,n[1]-1) : 0,
                           std::clamp(p->posc_k(x[2]),0,n[2]-1)};

        bool away = false;
        for(int d=0; d<3; ++d)
        {
            const double r = (2.0*double(fmax)+1.0)*DN[d][at[d]+marge];
            if((d!=1 || p->j_dir==1) && (x[d] < XN[d][marge]-r || x[d] > XN[d][n[d]+marge]+r))
            away = true;
        }
        if(away)
        continue;

        int w[3] = {1,1,1};
        if(width!=nullptr)
        {
            (*width)(x,w);
            if(w[0]<=0 || w[1]<=0 || w[2]<=0)
            continue;
        }

        double vol = 1.0;
        for(int d=0; d<3; ++d)
        {
            const double h = DN[d][at[d]+marge]*double(w[d]);
            vol *= h;
            row &F = face[d], &C = cell[d];
            const bool one = d==1 && p->j_dir==0;
            F.a = C.a = one ? 0 : std::max(at[d]-2*w[d]-1,0);
            F.b = C.b = one ? 0 : std::min(at[d]+2*w[d]+1,n[d]-1);
            F.w.assign(F.b-F.a+1,1.0);
            C.w.assign(C.b-C.a+1,1.0);
            if(!one)
            for(int m=F.a; m<=F.b; ++m)
            {
                F.w[m-F.a] = kernel((XN[d][m+1+marge]-x[d])/h);
                C.w[m-C.a] = kernel((XP[d][m+marge]-x[d])/h);
            }
        }

        for(int c=0; c<3; ++c)
        {
            if(f[c]==0.0 || (c==1 && p->j_dir==0) || (sum==nullptr && scale_[3*q+c]==0.0))
            continue;

            const row &rx = c==0 ? face[0] : cell[0], &ry = c==1 ? face[1] : cell[1], &rz = c==2 ? face[2] : cell[2];
            const double acc = sum==nullptr ? f[c]*scale_[3*q+c]/(rho*vol) : 0.0;
            field &E = *ext[c];
            double share = 0.0;

            for(i=rx.a; i<=std::min(rx.b,c==0 ? last[0]-1 : n[0]-1); ++i)
            {
                if(rx(i)==0.0)
                continue;
                for(j=ry.a; j<=std::min(ry.b,c==1 ? last[1]-1 : n[1]-1); ++j)
                {
                    const double wxy = rx(i)*ry(j);
                    if(wxy==0.0)
                    continue;
                    for(k=rz.a; k<=std::min(rz.b,c==2 ? last[2]-1 : n[2]-1); ++k)
                    {
                        double wf = wxy*rz(k);
                        if(wf==0.0 || flag[c][IJK]<=0)
                        continue;
                        const int in = i+di[c], jn = j+dj[c], kn = k+dk[c];
                        if((solid && (a->solid(i,j,k)<0.0 || a->solid(in,jn,kn)<0.0)) || (topo && (a->topo(i,j,k)<0.0 || a->topo(in,jn,kn)<0.0))
                           || (body && (a->fb(i,j,k)<0.0 || a->fb(in,jn,kn)<0.0)))
                        continue;
                        // the surface: from no weight to the full one over a cell
                        if(surface)
                        wf *= ramp(0.5 + 0.5*(a->phi(i,j,k)+a->phi(in,jn,kn))/p->DZN[KP]);

                        if(sum!=nullptr)
                        share += wf*p->DXN[IP]*p->DYN[JP]*p->DZN[KP];
                        else
                        E(i,j,k) += acc*wf;
                    }
                }
            }
            if(sum!=nullptr)
            (*sum)[3*q+c] = share/vol;
        }
    }
}

// ---- NHFLOW: the cells of the sigma grid; Fext enters d(UH)/dt, the acceleration times the water depth

void momentum_sink::nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(d->Fext==nullptr)
    return;

    for(momentum_sink *s : sets())
    {
        std::vector<double> sum(s->x_.size()/3,0.0);
        s->weights(p,d,sum);
        s->normalize(pgc,sum);

        for(const column &c : s->cols_)
        {
            if(s->scale_[c.q]==0.0)
            continue;

            const double *f = &s->f_[3*size_t(c.q)], *w = &s->wz_[c.w];
            const double fac = s->scale_[c.q]*c.wh/c.vol*c.WL/p->W1;
            for(int m=0; m<c.n; ++m)
            {
                d->Fext[c.at+m] += f[0]*fac*w[m];
                if(p->j_dir==1)
                d->Gext[c.at+m] += f[1]*fac*w[m];
                d->Hext[c.at+m] += f[2]*fac*w[m];
            }
        }
    }
}

void momentum_sink::nhflow_points(std::vector<double> &xyz)
{
    xyz.clear();
    for(momentum_sink *s : sets())
    xyz.insert(xyz.end(),s->x_.begin(),s->x_.end());
}

void momentum_sink::nhflow_cells(std::vector<std::pair<int,int>> &c)
{
    c.clear();
    for(momentum_sink *s : sets())
    for(const column &m : s->cols_)
    c.emplace_back(m.at,m.n);
}

// The water columns that take a part of the force of every point (cols_), in the order of the points, their kernel values (wz_);
// sum: the share of the kernel in the water of this rank per point. Nearly all of the time of a net with some thousand
// points is here: every cosine once, no column outside the kernel.
void momentum_sink::weights(lexer *p, fdm_nhf *d, std::vector<double> &sum)
{
    const bool d3 = p->j_dir==1;
    const int nk = p->knoz;
    double wx[7], wy[7], wz[7];

    cols_.clear();
    wz_.clear();

    for(int q=0; q<points(); ++q)
    {
        const double *x = &x_[3*q], *f = &f_[3*q];
        if(f[0]==0.0 && f[1]==0.0 && f[2]==0.0)
        continue;

        const int ii = p->posc_i(x[0]), jj = d3 ? p->posc_j(x[1]) : 0;
        const double dx = p->DXN[std::clamp(ii,0,p->knox-1)+marge], dy = p->DYN[std::clamp(jj,0,p->knoy-1)+marge];
        const int i0 = std::max(ii-3,0), i1 = std::min(ii+3,p->knox-1);
        const int j0 = d3 ? std::max(jj-3,0) : 0, j1 = d3 ? std::min(jj+3,p->knoy-1) : 0;

        // the kernel in x and y: none of it on this rank for most points of a net far away
        bool any = false;
        for(i=i0; i<=i1; ++i)
        {
            wx[i-i0] = kernel((p->XP[IP]-x[0])/dx);
            any = any || wx[i-i0]!=0.0;
        }
        if(!any)
        continue;

        any = false;
        for(j=j0; j<=j1; ++j)
        {
            wy[j-j0] = d3 ? kernel((p->YP[JP]-x[1])/dy) : 1.0;
            any = any || wy[j-j0]!=0.0;
        }
        if(!any)
        continue;

        double share = 0.0;

        for(i=i0; i<=i1; ++i)
        for(j=j0; j<=j1; ++j)
        {
            const double wh = wx[i-i0]*wy[j-j0];
            if(wh==0.0 || p->wet[IJ]==0 || p->flagslice4[IJ]<=0)
            continue;

            const double WL = d->WL(i,j);
            if(WL<1.0e-12)
            continue;

            // the kernel over the cells of the column, as wide as the cell nearest to the point (of two the lower); the
            // whole force stays in the water of the column (a point more than two cells above the surface or below the
            // bed: none)
            k = 0;
            const int at = IJK;
            const double *const z = &p->ZSP[at];
            int kc = int(std::lower_bound(z,z+nk,x[2])-z);
            if(kc==nk || (kc>0 && fabs(z[kc-1]-x[2])<=fabs(z[kc]-x[2])))
            --kc;

            const double dz = p->DZN[kc+marge]*WL;
            const int k0 = std::max(kc-3,0), k1 = std::min(kc+3,nk-1);
            double sumz = 0.0;
            for(k=k0; k<=k1; ++k)
            {
                wz[k-k0] = kernel((z[k]-x[2])/dz);
                sumz += wz[k-k0]*p->DZN[KP]*WL;
            }
            if(sumz<1.0e-20)
            continue;

            share += wh*p->DXN[IP]*p->DYN[JP]/(dx*dy);

            // the cells with a part
            int a = 0, b = k1-k0;
            while(a<b && wz[a]==0.0)
            ++a;
            while(b>a && wz[b]==0.0)
            --b;

            cols_.push_back({q,at+k0+a,b-a+1,wz_.size(),wh,WL,dx*dy*sumz});
            wz_.insert(wz_.end(),wz+a,wz+b+1);
        }
        sum[q] = share;
    }
}
