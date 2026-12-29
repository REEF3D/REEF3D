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


#include"idiff2_FS_device.h"
#include"host_threads.h"
#include"cfd_ghost_device.h"
#include"weno_hj_df_device.h"
#include"weno_hj_df_nug.h"
#include"cfd_device.h"
#include"cfd_device_kernels.h"
#include"levelset_band.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include<cstdlib>
#include<climits>
#include<cstring>
#include<iostream>

weno_hj_df_device::weno_hj_df_device(lexer *p) : weno_nug_func(p)
{
    cpu = new weno_hj_df_nug(p);
    cpu->set_weno_weights(p->F37,p->F38);
}

weno_hj_df_device::~weno_hj_df_device()
{
    delete dev;
    delete cpu;
}

bool weno_hj_df_device::use(lexer *p)
{
    if(p->N60<=0 || !(p->N40==5 || p->N40==6) || p->N63<1 || p->F35!=5 || p->F30<=0)
    return false;

    const char *why = nullptr;

    if(p->F37==1 || p->F37==2)
    why = "the WENO-Z and TENO weights (F 37) are not on the device";
    else if(p->X45!=0)
    why = "the divided differences of X 45 are not on the device";
    else if(p->B200>=1 || p->S10==2)
    why = "the convection through a porous medium (B 200, S 10 2) is not on the device";
    else if(p->G1>0)
    why = "the mesh refinement (G 1) is not on the device";

    if(why!=nullptr)
    {
        static bool said = false;
        if(!said && p->mpirank==0)
        cout<<"N 60: "<<why<<" - the level set convection runs on the CPU"<<endl;
        said = true;
        return false;
    }

    return true;
}

// the device of the rank, its arrays, the spacings DXP, DYP, DZP and the coefficient tables of the level
// set (the staggering index 0 of qfx, cfx, isfx and those of y and z)
void weno_hj_df_device::build(lexer *p)
{
    ncell = long(p->imax)*p->jmax*p->kmax;

    const int kno[3] = {p->knox, p->knoy, p->knoz};
    long len[3], lent[3];
    for(int d=0; d<3; ++d)
    {
    len[d] = kno[d] + 2*marge;
    lent[d] = kno[d] + 8;        // the tables of weno_nug_func
    }

    long o = 0;
    oF = o;   o += ncell;
    oU = o;   o += ncell;
    oV = o;   o += ncell;
    oW = o;   o += ncell;
    oOUT = o; o += ncell;
    oRK = o;  o += ncell;
    for(int d=0; d<3; ++d)
    {
    oXP[d] = o; o += len[d];
    oQ[d] = o;  o += 12*lent[d];
    oC[d] = o;  o += 6*lent[d];
    oI[d] = o;  o += 18*lent[d];
    }

    // the ghost cells of the level set by a kernel, on one rank
    long nb = 2*ncell;
    capg = (p->mpi_size==1) ? p->gcb4_count+64 : 0;

    if(capg>0)
    {
    bG = nb; nb += 6*capg;
    oG = o;  o += long(cfd_ghost_map::TYPE)*cfd_ghost_map::TMAX;
    }

    std::string err;

    if(o>=long(INT_MAX) || nb>=long(INT_MAX))
    err = "the grid of the rank is too large for the offsets of the kernels";
    else
    dev = cfd_device::shared(p->N60,err);

    if(dev==nullptr)
    {
        if(p->mpirank==0)
        cout<<"N 60: "<<err<<" - the level set convection runs on the CPU"<<endl;
        failed = true;
        return;
    }

    dev->build(o,nb);

    double *DP[3] = {p->DXP, p->DYP, p->DZP};
    double ****QF[3] = {qfx, qfy, qfz};
    double ***CF[3] = {cfx, cfy, cfz};
    double ****IS[3] = {isfx, isfy, isfz};

    for(int d=0; d<3; ++d)
    {
        if(d==1 && p->j_dir==0)
        continue;

        std::vector<double> xp(len[d],0.0), q(12*lent[d],0.0), c(6*lent[d],0.0), is(18*lent[d],0.0);

        for(long n=0; n<len[d]; ++n)
        xp[n] = DP[d][n];

        for(long n=0; n<lent[d]; ++n)
        {

            for(int r=0; r<6; ++r)
            {
                c[6*n+r] = CF[d][n][0][r];

                for(int m=0; m<2; ++m)
                q[12*n+2*r+m] = QF[d][n][0][r][m];

                for(int m=0; m<3; ++m)
                is[18*n+3*r+m] = IS[d][n][0][r][m];
            }
        }

        dev->put(oXP[d],xp.data(),len[d]);
        dev->put(oQ[d],q.data(),12*lent[d]);
        dev->put(oC[d],c.data(),6*lent[d]);
        dev->put(oI[d],is.data(),18*lent[d]);
    }

    static bool said = false;

    if(p->mpirank==0 && !said)
    cout<<"N 60 "<<p->N60<<": the level set convection of F 35 5 (N 63 "<<p->N63<<") on the device: "<<dev->name()
        <<" - the loop of weno_hj_df_nug as a kernel"<<endl;

    said = true;
}

void weno_hj_df_device::start(lexer *p, fdm *a, field &f, int ipol, field &U, field &V, field &W)
{
    if(ipol!=4 || failed)
    {
    cpu->start(p,a,f,ipol,U,V,W);
    return;
    }

    if(dev==nullptr)
    {
        build(p);

        if(failed)
        {
        cpu->start(p,a,f,ipol,U,V,W);
        return;
        }
    }

    const bool ydir = (p->j_dir==1);
    const unsigned char *m = levelset_band_active;

    dev->put(oF,f.V,ncell);
    dev->put(oU,U.V,ncell);
    if(ydir)
    dev->put(oV,V.V,ncell);
    dev->put(oW,W.V,ncell);

    unsigned char *fb = dev->bytes();
    for(long n=0; n<ncell; ++n)
    fb[n] = p->flag4[n]>0 ? 1 : 0;

    if(m!=nullptr)
    for(long n=0; n<ncell; ++n)
    fb[ncell+n] = m[n];

    cfd_host_par H;
    par(p,H,m!=nullptr);

    dev->launch(CFK_lshj,H);

    std::string err;
    if(!dev->sync(err))
    {
        if(p->mpirank==0)
        cout<<"N 60: "<<err<<" - the level set convection runs on the CPU from here on"<<endl;
        failed = true;
        cpu->start(p,a,f,ipol,U,V,W);
        return;
    }

    buf.resize(size_t(ncell));
    dev->get(oOUT,buf.data(),ncell);

    if(m!=nullptr)
    {
    LOOP
    if(m[IJK])
    a->L(i,j,k) += buf[IJK];
    }
    else
    LOOP
    a->L(i,j,k) += buf[IJK];
}

// the parameters of a launch
void weno_hj_df_device::par(lexer *p, cfd_host_par &H, bool band)
{
    H.imin=p->imin; H.jmin=p->jmin; H.kmin=p->kmin;
    H.imax=p->imax; H.jmax=p->jmax; H.kmax=p->kmax;
    H.si=p->jmax*p->kmax; H.sj=p->kmax;
    H.knox=p->knox; H.knoy=p->knoy; H.knoz=p->knoz;
    H.jdir=p->j_dir; H.mg=marge; H.ipol=4;
    H.aF=int(oF); H.aU=int(oU); H.aV=int(oV); H.aW=int(oW); H.aOUT=int(oOUT);
    H.aXP=int(oXP[0]); H.aYP=int(oXP[1]); H.aZP=int(oXP[2]);
    H.aQX=int(oQ[0]); H.aQY=int(oQ[1]); H.aQZ=int(oQ[2]);
    H.aCX=int(oC[0]); H.aCY=int(oC[1]); H.aCZ=int(oC[2]);
    H.aIX=int(oI[0]); H.aIY=int(oI[1]); H.aIZ=int(oI[2]);
    H.bFLAG=0;
    H.band=band ? 1 : 0;
    H.bBAND=int(ncell);
    H.wpsi=psi;
    H.weps=weno_nug_func::epsilon;
}

// the cells that go back and forth between two stages. A fluid cell is a cell of the loop (flag4 > 0
// inside the grid of the rank). The host sets the ghost cells from fluid cells next to them (boundary
// conditions, the exchange with the neighbours, periodic copies): pull has the fluid cells with a cell
// that is none within four cells, push the cells that are no fluid cell with a fluid cell within three
// (the reach of the scheme). 2D: the plane of the grid only.
void weno_hj_df_device::shells(lexer *p)
{
    const long nx=p->imax, ny=p->jmax, nz=p->kmax;
    const bool ydir = (p->j_dir==1);

    const std::vector<unsigned char> &in = cur;

    shellflag = cur;

    // the spread of a mask by r cells in every direction of the grid, direction by direction
    auto spread = [&](const std::vector<unsigned char> &src, int r)
    {
        std::vector<unsigned char> m = src, t;

        const long st[3] = {ny*nz, nz, 1};
        const long nn[3] = {nx, ny, nz};

        for(int d=0; d<3; ++d)
        {
            if(d==1 && !ydir)
            continue;

            t = m;
            for(long n=0; n<ncell; ++n)
            if(m[n])
            {
                const long c = (n/st[d])%nn[d];

                for(int q=-r; q<=r; ++q)
                if(c+q>=0 && c+q<nn[d])
                t[n+q*st[d]] = 1;
            }
            m.swap(t);
        }

        return m;
    };

    std::vector<unsigned char> out(size_t(ncell),0);
    for(long n=0; n<ncell; ++n)
    out[n] = in[n] ? 0 : 1;

    const std::vector<unsigned char> nearin = spread(in,3);
    const std::vector<unsigned char> nearout = spread(out,4);

    // 2D: the plane j = 0
    const long j0 = ydir ? -1 : long(0 - p->jmin);

    pull.clear();
    push.clear();

    for(long n=0; n<ncell; ++n)
    {
        if(j0>=0 && (n/nz)%ny!=j0)
        continue;

        if(in[n] && nearout[n])
        pull.push_back(int(n));

        if(!in[n] && nearin[n])
        push.push_back(int(n));
    }

    static bool said = false;

    if(p->mpirank==0 && !said)
    cout<<"N 60 "<<p->N60<<": the stages of the level set stay on the device; between two stages "<<pull.size()<<" cells come back for the ghost cells and "
        <<push.size()<<" ghost cells go out, of "<<ncell<<" (rank 0)"<<endl;

    said = true;
}

bool weno_hj_df_device::ls_stages(lexer *p, fdm *a, ghostcell *pgc, field &ls, field &U, field &V, field &W, int nstage, int gcv)
{
    // REEF3D_CFD_DEVICE_STAGES=0: the stages of the host, the kernel called stage by stage
    static const bool off = [](){const char *e=getenv("REEF3D_CFD_DEVICE_STAGES"); return e!=nullptr && e[0]=='0';}();

    if(failed || off || nstage<2 || nstage>3)
    return false;

    if(dev==nullptr)
    {
        build(p);

        if(failed)
        return false;
    }

    static const double a2[2] = {0.0, 0.5},           b2[2] = {1.0, 0.5};
    static const double a3[3] = {0.0, 0.75, 1.0/3.0}, b3[3] = {1.0, 0.25, 2.0/3.0};

    const bool ydir = (p->j_dir==1);
    const unsigned char *m = levelset_band_active;

    const bool tm = cfd_device_clock::on();
    double tput=0.0, trun=0.0, tgc=0.0;
    double t0 = tm ? cfd_device_clock::now() : 0.0;
    auto lap = [&](double &acc){if(tm){const double t=cfd_device_clock::now(); acc+=t-t0; t0=t;}};

    // the flags of the loop, the mask of F 48; the lists of the shells follow the flags
    // (with the flags of the last call: they are there already)
    if(long(kflag.size())!=ncell || !host_same(kflag.data(),p->flag4,size_t(ncell)*sizeof(int)))
    {
    kflag.assign(p->flag4,p->flag4+ncell);
    ++kgen;

    unsigned char *fb = dev->bytes();
    for(long n=0; n<ncell; ++n)
    fb[n] = p->flag4[n]>0 ? 1 : 0;

    cur.assign(size_t(ncell),0);
    LOOP
    cur[IJK] = 1;

    if(cur!=shellflag)
    shells(p);
    }

    if(m!=nullptr)
    {
    unsigned char *fb = dev->bytes();
    for(long n=0; n<ncell; ++n)
    fb[ncell+n] = m[n];
    }

    dev->put(oF,ls.V,ncell);

    // the velocities: where the diffusion still has them on the device of the rank, else from the host
    long at[3] = {0,0,0};
    const bool there = dev->root()!=dev && idiff2_FS_device::mirror(p,U.V,V.V,W.V,dev->root(),at)
                       && dev->view_base()+oG+long(cfd_ghost_map::TYPE)*cfd_ghost_map::TMAX<long(INT_MAX)
                       && dev->view_bytes()+bG+6*capg<long(INT_MAX);

    if(!there)
    {
    dev->put(oU,U.V,ncell);
    if(ydir)
    dev->put(oV,V.V,ncell);
    dev->put(oW,W.V,ncell);
    }

    const bool devgc = ghosts(p,pgc,gcv);

    cfd_host_par H;
    par(p,H,m!=nullptr);
    H.aRK=int(oRK);
    H.dtu=p->dt;

    cfd_device *ldev = dev;

    if(there)
    {
    const int b = int(dev->view_base()), bb = int(dev->view_bytes());

    for(int *e : {&H.aF, &H.aOUT, &H.aRK, &H.aXP, &H.aYP, &H.aZP, &H.aQX, &H.aQY, &H.aQZ, &H.aCX, &H.aCY, &H.aCZ, &H.aIX, &H.aIY, &H.aIZ})
    *e += b;

    H.aU=int(at[0]); H.aV=int(at[1]); H.aW=int(at[2]);
    H.bFLAG += bb;
    H.bBAND += bb;
    ldev = dev->root();
    }

    std::string err;
    bool ok = true;

    for(int st=0; st<nstage && ok; ++st)
    {
        // the ghost cells by the kernel: the stages in one queue
        if(st>0 && devgc)
        {
            cfd_host_par Q;
            par(p,Q,false);
            Q.ni=int(ng);
            Q.aU=int(oF);
            Q.aX0=int(oG);
            Q.bM=int(bG);
            dev->launch(CFK_gface,Q);
        }

        else if(st>0)
        {
            ok = dev->sync(err);
            lap(trun);
            if(!ok)
            break;

            dev->get_list(oF,pull.data(),long(pull.size()),ls.V);
            lap(tput);
            pgc->start4(p,ls,gcv);
            lap(tgc);
            dev->put_list(oF,push.data(),long(push.size()),ls.V);
            lap(tput);
        }
        else
        lap(tput);

        H.first = (st==0) ? 1 : 0;
        H.ak = (nstage==3) ? a3[st] : a2[st];
        H.bk = (nstage==3) ? b3[st] : b2[st];

        ldev->launch(CFK_lshj,H);
        ldev->launch(CFK_lscomb,H);
    }

    if(ok)
    ok = dev->sync(err);
    lap(trun);

    if(!ok)
    {
        if(p->mpirank==0)
        cout<<"N 60: "<<err<<" - the level set convection runs on the CPU from here on"<<endl;
        failed = true;

        // back to the level set at the start of the stages (a->phi, as momentum_rk::ls_rk_begin set it)
        LOOP
        ls(i,j,k) = a->phi(i,j,k);
        pgc->start4(p,ls,gcv);

        return false;
    }

    // the level set of the last stage in the cells of the loop; the ghost cells are those of the host
    dev->get_where(oF,cur.data(),ncell,ls.V);

    if(tm)
    {
    clock.put += tput;
    clock.run += trun;
    clock.gc += tgc;
    clock.get += cfd_device_clock::now()-t0;
    clock.step(p,"level set stages",dev);
    }

    return true;
}

// the map of the ghost cells of the level set for the loops as they are now; false: the ghost cells of the host.
// The edges between two sides (Y 40) are not read by the scheme, which goes along the lines of the grid
bool weno_hj_df_device::ghosts(lexer *p, ghostcell *pgc, int gcv)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_GHOST"); return !(e!=nullptr && e[0]=='0');}();

    if(!on || capg<=0)
    return false;

    if(ggen==kgen && ggcv==gcv && gcount==p->gcb4_count)
    return gok;

    ggen = kgen;
    ggcv = gcv;
    gcount = p->gcb4_count;
    gok = false;

    cfd_ghost_map M;

    if(!M.build(p,pgc,3,gcv) || M.n>capg)
    return false;

    // every cell the host sends between two stages is one of the map or none the scheme reads: those next to a
    // cell of the loop along a line of the grid
    std::vector<unsigned char> has(size_t(ncell),0);
    for(int q : M.set)
    has[size_t(q)] = 1;

    const long st[3] = {long(p->jmax)*p->kmax, long(p->kmax), 1};

    for(long n=0; n<ncell; ++n)
    if(cur[size_t(n)])
    for(int d=0; d<3; ++d)
    if(d!=1 || p->j_dir==1)
    for(int s=-3; s<=3; ++s)
    if(n+s*st[d]<0 || n+s*st[d]>=ncell || (!cur[size_t(n+s*st[d])] && !has[size_t(n+s*st[d])]))
    return false;

    ng = M.n;

    if(ng>0)
    {
    memcpy(dev->bytes()+bG,M.item.data(),M.item.size());
    dev->put(oG,M.table.data(),long(M.table.size()));
    }

    gok = true;

    static bool said = false;
    if(p->mpirank==0 && !said)
    cout<<"N 60 "<<p->N60<<": the ghost cells of the level set on the device between its stages"<<endl;
    said = true;

    return true;
}
