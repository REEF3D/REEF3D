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

//  The maxima of the run (P 112, P 115, sflow_print_max) on the blocks 1.. of a multi-block grid (G 50 1).
//  sflow_print_max keeps them for the native grid (block 0); the blocks keep the same fields here, on their own cells,
//  with the same rule (sflow_print_max::update): from P 113 on, a cell is wet when its wet flag is set and its depth
//  exceeds P 114. The ring of the native grid (copies of block cells) is left out of the native maxima.
//  Output with the native maxima (sflow_print_max::write):
//    REEF3D_SFLOW_MAX/REEF3D-SFLOW-MAX-B-<rank>-<grid>.vts   the cells of a block on this rank (structured grid on
//                                                            the nodes at the bed), the fields as the native .vtp
//    REEF3D_SFLOW_MAX/REEF3D-SFLOW-MAX.vtm                   the native pieces and all blocks (open this in ParaView)
//  the points P 115 in a block, and the highest level of the domain over all grids. The fields are in the checkpoints
//  of the patches (sflow_amr_ckpt.cpp). On a device (N 60) the blocks keep them on their devices (max_set).

#include"sflow_amr.h"
#include"sflow_print_max.h"
#include"reef3d_mpmd.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"met_forcing.h"
#include<cmath>
#include<limits>
#include<fstream>
#include<cstdio>
#include<mpi.h>

using namespace std;

namespace
{
    enum {ETA=0, TETA, DEPTH, SPEED, TSPEED, DUR, FIRST, CLASS, WIND, PA, NF};

    inline int mlij(const lexer *q, int ii, int jj) { return (ii-q->imin)*q->jmax + (jj-q->jmin); }
}

bool sflow_amr::max_on(lexer *p) const
{
    return nblk>0 && (p->P112>0 || p->P115>0);
}

void sflow_amr::max_attach(lexer *p, sflow_print_max *pm)
{
    if(pm==nullptr || !max_on(p))
    return;

    for(int id : lev[0])
    {
        sflow_amr_patch *c = SP(id);
        const size_t n = size_t(c->pp->imax)*size_t(c->pp->jmax);
        for(int k=0; k<NF; ++k)
        c->mx[k].assign(n,0.0);
    }

    pm->hide = nring.empty() ? nullptr : nring.data();
    pm->also_write = [this](lexer *q, ghostcell *pgc, bool w, bool pa) { max_write(q,pgc,w,pa); };
    pm->also_store = [this](lexer *q, vector<lagoon_amr::grid> &g, bool w, bool pa) { max_store(q,g,w,pa); };
    pm->also_point = [this,p](double x, double y, double *v) { return max_point(p,x,y,v); };
    pm->also_emax = [this,p](double &e, double &x, double &y, double &t) { max_emax(p,e,x,y,t); };
}

void sflow_amr::max_update(lexer *p)
{
    if(!max_on(p) || p->simtime<p->P113)
    return;

    // N 60: the devices keep the fields of the water; the host the largest wind and the lowest air pressure (W 200),
    // unless the devices evaluate W 200 themselves (max_device_wp: they keep those too)
    if(max_device && max_device_wp)
    return;
    if(max_device)
    {
        for(int id : lev[0])
        {
            sflow_amr_patch *c = SP(id);
            lexer *pp = c->pp;
            met_forcing *mf = c->b->met;
            if(c->mx[0].empty() || mf==nullptr || (!mf->wind && !mf->pressure))
            continue;
            if(!c->mxwp)
            {
                for(int ii=EXT; ii<EXT+c->nx; ++ii)
                for(int jj=EY; jj<EY+c->ny; ++jj)
                {
                    c->mx[WIND][mlij(pp,ii,jj)] = 0.0;
                    c->mx[PA][mlij(pp,ii,jj)] = -sflow_print_max::unset();
                }
                c->mxwp = true;
            }
            for(int ii=EXT; ii<EXT+c->nx; ++ii)
            for(int jj=EY; jj<EY+c->ny; ++jj)
            {
                const int q = mlij(pp,ii,jj);
                if(pp->flagslice4[q]<=0)
                continue;
                if(mf->wind)
                c->mx[WIND][q] = MAX(c->mx[WIND][q], sqrt(mf->U10(ii,jj)*mf->U10(ii,jj) + mf->V10(ii,jj)*mf->V10(ii,jj)));
                if(mf->pressure)
                c->mx[PA][q] = MIN(c->mx[PA][q], mf->Pa(ii,jj));
            }
        }
        return;
    }

    const double un = sflow_print_max::unset();
    const double t = p->simtime;
    const double dtw = MIN(p->dt_old, t - p->P113);

    for(int id : lev[0])
    {
        sflow_amr_patch *c = SP(id);
        lexer *pp = c->pp;
        fdm2D *pb = c->b;
        if(c->mx[0].empty())
        continue;
        vector<double> *m = c->mx;

        met_forcing *mf = pb->met;
        const bool hw = mf!=nullptr && mf->wind;
        const bool hp = mf!=nullptr && mf->pressure;

        auto wet = [&](int ii, int jj, int q) { return pp->wet[q]==1 && pb->hp(ii,jj)>p->P114; };

        // the window starts (a continued run, I 45: the fields of the checkpoint have started it)
        if(!c->mxst)
        {
            for(int ii=EXT; ii<EXT+c->nx && !c->mxst; ++ii)
            for(int jj=EY; jj<EY+c->ny; ++jj)
            if(m[CLASS][mlij(pp,ii,jj)]>0.5)
            {
                c->mxst = true;
                break;
            }

            if(!c->mxst)
            for(int ii=EXT; ii<EXT+c->nx; ++ii)
            for(int jj=EY; jj<EY+c->ny; ++jj)
            {
                const int q = mlij(pp,ii,jj);
                m[ETA][q] = m[TETA][q] = m[TSPEED][q] = m[FIRST][q] = un;
                m[DEPTH][q] = m[SPEED][q] = m[DUR][q] = m[WIND][q] = 0.0;
                m[PA][q] = -un;
                m[CLASS][q] = (pp->flagslice4[q]>0 && wet(ii,jj,q)) ? 2.0 : 1.0;
            }

            c->mxst = true;
        }

        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        for(int jj=EY; jj<EY+c->ny; ++jj)
        {
            const int q = mlij(pp,ii,jj);
            if(pp->flagslice4[q]<=0)
            continue;

            if(hw)
            m[WIND][q] = MAX(m[WIND][q], sqrt(mf->U10(ii,jj)*mf->U10(ii,jj) + mf->V10(ii,jj)*mf->V10(ii,jj)));

            if(hp)
            m[PA][q] = MIN(m[PA][q], mf->Pa(ii,jj));

            if(!wet(ii,jj,q))
            continue;

            const double e = pb->eta(ii,jj);
            const double h = pb->hp(ii,jj);
            const double u = sqrt(pb->U(ii,jj)*pb->U(ii,jj) + p->y_dir*pb->V(ii,jj)*pb->V(ii,jj));

            if(e>m[ETA][q])
            {
                m[ETA][q] = e;
                m[TETA][q] = t;
            }

            m[DEPTH][q] = MAX(m[DEPTH][q], h);

            if(u>m[SPEED][q] || m[TSPEED][q]<=0.5*un)
            {
                m[SPEED][q] = MAX(u,m[SPEED][q]);
                m[TSPEED][q] = t;
            }

            m[DUR][q] += dtw;

            if(m[CLASS][q]<1.5)
            {
                m[CLASS][q] = 3.0;
                m[FIRST][q] = t;
            }
        }
    }
}

// N 60: a cell of the block from its device (sflow_device::max_pull): v the fields max_eta .. class
void sflow_amr::max_set(int id, long q, const double *v)
{
    sflow_amr_patch *c = SP(id);
    if(c->mx[0].empty() || q<0 || q>=long(c->mx[0].size()))
    return;
    for(int k=0; k<=CLASS; ++k)
    c->mx[k][q] = v[k];
    if(max_device_wp && v[8]==v[8])
    {
        c->mx[WIND][q] = v[8];
        c->mx[PA][q] = v[9];
    }
    c->mxst = true;
}

void sflow_amr::max_write(lexer *p, ghostcell *pgc, bool hw, bool hpa)
{
    if(!max_on(p) || p->P112<=0)
    return;

    vector<int> fk;
    for(int k=0; k<NF; ++k)
    if(k<WIND || (k==WIND && hw) || (k==PA && hpa))
    fk.push_back(k);

    // the blocks of this rank
    int nw = 0;
    vector<int> ids;
    for(int id : lev[0])
    if(!SP(id)->mx[0].empty())
    ids.push_back(id);

    for(int id : ids)
    {
        sflow_amr_patch *c = SP(id);
        lexer *pp = c->pp;
        const int nx = c->nx, ny = c->ny;
        const long ncell = long(nx)*ny, npt = long(nx+1)*(ny+1);

        char name[256];
        snprintf(name,sizeof(name),"./REEF3D_SFLOW_MAX/REEF3D-SFLOW-MAX-B-%04i-%04i.vts",p->mpirank+1,nw+1);
        ofstream out(name,ios::binary);

        long off = 0;
        out<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"StructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt32\">\n";
        out<<"<StructuredGrid WholeExtent=\"0 "<<nx<<" 0 "<<ny<<" 0 0\">\n";
        out<<"<FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">"<<p->simtime
           <<"</DataArray></FieldData>\n";
        out<<"<Piece Extent=\"0 "<<nx<<" 0 "<<ny<<" 0 0\">\n<CellData>\n";
        for(int k : fk)
        {
            out<<"<DataArray type=\"Float32\" Name=\""<<sflow_print_max::field_name(k)<<"\" format=\"appended\" offset=\""<<off<<"\"/>\n";
            off += 4 + 4*ncell;
        }
        out<<"</CellData>\n<Points>\n<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"appended\" offset=\""<<off<<"\"/>\n";
        out<<"</Points>\n</Piece>\n</StructuredGrid>\n<AppendedData encoding=\"raw\">\n_";

        // the cell values (x fastest)
        double mv[NF], ov[NF];
        vector<float> buf(ncell);
        for(int k : fk)
        {
            long n = 0;
            for(int jj=EY; jj<EY+ny; ++jj)
            for(int ii=EXT; ii<EXT+nx; ++ii)
            {
                const int q = mlij(pp,ii,jj);
                for(int f=0; f<NF; ++f)
                mv[f] = c->mx[f][q];
                sflow_print_max::outvalues(mv, c->mxst && pp->flagslice4[q]>0, ov);
                buf[n++] = float(ov[k]);
            }
            unsigned int nb = 4*ncell;
            out.write((char*)&nb,4);
            out.write((char*)buf.data(),nb);
        }

        // the nodes: x, y of the grid, z the bed of the node (as the native .vtp: its points at the bed)
        vector<float> pts(3*npt);
        long n = 0;
        for(int jj=EY; jj<=EY+ny; ++jj)
        for(int ii=EXT; ii<=EXT+nx; ++ii)
        {
            double x,y,z;
            block_node_any(c->blk,ii-EXT,jj-EY,x,y,z);
            if(pp->geo_curv==1 && pp->XN2D!=nullptr)
            {
                x = pp->XN2D[pp->nij(ii,jj)];
                y = pp->YN2D[pp->nij(ii,jj)];
            }
            pts[n++] = float(x);
            pts[n++] = float(y);
            pts[n++] = float(z);
        }
        unsigned int nb = 4*3*npt;
        out.write((char*)&nb,4);
        out.write((char*)pts.data(),nb);
        out<<"\n</AppendedData>\n</VTKFile>\n";
        out.close();
        ++nw;
    }

    // the index of all grids: the native pieces (sflow_print_max::write_vtp) and the blocks of every rank
    vector<int> all(p->mpi_size,0);
    MPI_Allgather(&nw,1,MPI_INT,&all[0],1,MPI_INT,reef3d_comm());

    if(p->mpirank==0)
    {
        ofstream out("./REEF3D_SFLOW_MAX/REEF3D-SFLOW-MAX.vtm");
        out<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"vtkMultiBlockDataSet\" version=\"1.0\">\n<vtkMultiBlockDataSet>\n";
        out<<"<Block index=\"0\" name=\"block 0 (native grid)\">\n";
        for(int r=0; r<p->M10; ++r)
        {
            char f[64];
            snprintf(f,sizeof(f),"REEF3D-SFLOW-MAX-%06i.vtp",r+1);
            out<<"<DataSet index=\""<<r<<"\" file=\""<<f<<"\"/>\n";
        }
        out<<"</Block>\n<Block index=\"1\" name=\"blocks\">\n";
        int idx = 0;
        for(int r=0; r<p->mpi_size; ++r)
        for(int q=0; q<all[r]; ++q)
        {
            char f[64];
            snprintf(f,sizeof(f),"REEF3D-SFLOW-MAX-B-%04i-%04i.vts",r+1,q+1);
            out<<"<DataSet index=\""<<idx++<<"\" file=\""<<f<<"\"/>\n";
        }
        out<<"</Block>\n</vtkMultiBlockDataSet>\n</VTKFile>\n";
        out.close();
    }
}

// P 18: the maxima of the blocks of this rank as grids of the LAGOON store (sflow_print_max::store has the native grid)
void sflow_amr::max_store(lexer *p, vector<lagoon_amr::grid> &grids, bool hw, bool hpa)
{
    if(!max_on(p) || p->P112<=0)
    return;

    for(int id : lev[0])
    {
        sflow_amr_patch *c = SP(id);
        if(c->mx[0].empty())
        continue;
        lexer *pp = c->pp;

        // (blocks are there on a curvilinear grid only: G 50 1)
        lagoon_amr::grid g;
        g.nx = c->nx;
        g.ny = c->ny;
        g.curvilinear = true;
        for(int jj=EY; jj<=EY+c->ny; ++jj)
        for(int ii=EXT; ii<=EXT+c->nx; ++ii)
        {
            g.x.push_back(pp->XN2D[pp->nij(ii,jj)]);
            g.y.push_back(pp->YN2D[pp->nij(ii,jj)]);
        }

        const long nc = long(g.nx)*g.ny;
        g.values.assign(size_t(sflow_print_max::store_count(hw,hpa,true))*nc,0.0);     // (covered: 0)
        double mv[NF], ov[NF];
        long n = 0;
        for(int jj=EY; jj<EY+c->ny; ++jj)
        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        {
            const int q = mlij(pp,ii,jj);
            for(int f=0; f<NF; ++f)
            mv[f] = c->mx[f][q];
            sflow_print_max::outvalues(mv, c->mxst && pp->flagslice4[q]>0, ov);
            sflow_print_max::store_cell(g,n++,ov,c->b->bed(ii,jj),p->wd,hw,hpa);
        }
        grids.push_back(std::move(g));
    }
}

// a point of P 115 in a block of this rank: v[0] the bed below the still water level, v[1..] the output values
bool sflow_amr::max_point(lexer *p, double x, double y, double *v)
{
    for(int id : lev[0])
    {
        sflow_amr_patch *c = SP(id);
        if(c->mx[0].empty())
        continue;
        int ii, jj;
        if(!find_cell(c->pp,EXT,EXT+c->nx-1,EY,EY+c->ny-1,x,y,ii,jj))
        continue;
        const int q = mlij(c->pp,ii,jj);
        if(c->pp->flagslice4[q]<=0)
        continue;
        double mv[NF];
        for(int f=0; f<NF; ++f)
        mv[f] = c->mx[f][q];
        v[0] = c->b->bed(ii,jj) - p->wd;
        sflow_print_max::outvalues(mv, c->mxst, v+1);
        return true;
    }
    return false;
}

// the highest level of the blocks of this rank, if above e (x, y, t: the cell centre and the time)
void sflow_amr::max_emax(lexer *p, double &e, double &x, double &y, double &t)
{
    for(int id : lev[0])
    {
        sflow_amr_patch *c = SP(id);
        lexer *pp = c->pp;
        if(c->mx[0].empty() || !c->mxst)
        continue;
        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        for(int jj=EY; jj<EY+c->ny; ++jj)
        {
            const int q = mlij(pp,ii,jj);
            if(pp->flagslice4[q]>0 && c->mx[ETA][q]>e)
            {
                e = c->mx[ETA][q];
                x = pp->geo_curv==1 ? pp->XC2D[q] : pp->XP[ii+marge];
                y = pp->geo_curv==1 ? pp->YC2D[q] : pp->YP[jj+marge];
                t = c->mx[TETA][q];
            }
        }
    }
}
