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

//  Ships of SFLOW on a device (N 60, X 10 3) with X 402 2 and 3: the hull rigid on the water and the cross flow below it.
//
//  What a hull needs from the water are sums over its cells (the plane it floats at, the flow across its stations), what
//  it gives back changes only these cells.  The host does both with the code of the CPU step, in the windows around the
//  hulls, on the memory it shares with the device.  The rest of the step does not leave the device: the wave speeds and the
//  mass flux with the draft (sfl_face), the storage of the hulls in the eta system (sis_hull).
//
//  Explicit step (A 210 2/3): one wait per stage, after its momentum (sflow_f::device_hull_stage).  The ships move while
//  the device ends the step.  Semi-implicit step (A 210 11/12/13, A 220 0): the pressure head of the hulls while the device
//  runs the predictor, a wait after the first solve and one after the momentum of the step.
//
//  Friction between hull and water (A 218 1, with any X 402): from the velocities of every stage, on the host as well.
//
//  Here: the windows between the arrays of the device, in its precision, and those of the host (the layout of the slices).

#include"sflow_device.h"
#include"lexer.h"
#include"fdm2D.h"
#include<algorithm>

namespace
{
template<class F> void hull_cells(const sflow_device::win &w,long nj,const F &f)
{
    for(int i=w.i0;i<w.i1;++i)
    {
        const long q=(long)(i+3)*nj + 3;
        for(int j=w.j0;j<w.j1;++j)
        f(q+j);
    }
}

//  the arrays of the device in their precision
template<class F> void with_bits(int bits,const F &f)
{
    if(bits==32)
    f(float(0));
    else
    f(double(0));
}
}

void sflow_device::hull_get(lexer *p,fdm2D *b,const win &w,int lv,double *WL,double *UH,double *VH) const
{
    with_bits(bits,[&](auto r)
    {
        typedef decltype(r) R;
        const R *E=(const R*)(base+off[SFA_ETA0+lv]), *L=(const R*)(base+off[SFA_EL0+lv]), *D=(const R*)(base+off[SFA_DEP]);
        const R *M=(const R*)(base+off[SFA_UH0+lv]), *K=(const R*)(base+off[SFA_VH0+lv]);
        const unsigned char *wn=(const unsigned char*)(base+off[SFA_WET0+1-wc]);

        hull_cells(w,nj,[&](long q)
        {
            WL[q+qo]=std::max((double(E[q]) + double(D[q])) + double(L[q]),0.0);
            UH[q+qo]=M[q];
            VH[q+qo]=K[q];
            b->eta.V[q+qo]=double(E[q]) + double(L[q]);
            p->wet[q+qo]=wn[q];
        });
    });
}

void sflow_device::hull_put(const win &w,int lv,const double *WL,double *UH,double *VH)
{
    const double a244=P.a244;

    with_bits(bits,[&](auto r)
    {
        typedef decltype(r) R;
        R *M=(R*)(base+off[SFA_UH0+lv]), *K=(R*)(base+off[SFA_VH0+lv]), *U=(R*)(base+off[SFA_U]), *V=(R*)(base+off[SFA_V]);

        hull_cells(w,nj,[&](long q)
        {
            const double du=UH[q+qo] - double(M[q]), dv=VH[q+qo] - double(K[q]);

            if(du==0.0 && dv==0.0)
            return;

            M[q]=R(UH[q+qo]);
            K[q]=R(VH[q+qo]);
            UH[q+qo]=M[q];          // (windows that overlap: once)
            VH[q+qo]=K[q];

            if(WL[q+qo]>a244)
            {
                U[q]=R(double(U[q]) + du/WL[q+qo]);
                V[q]=R(double(V[q]) + dv/WL[q+qo]);
            }
        });
    });
}

void sflow_device::hull_head(const win &w,const double *pbh,const double *lid)
{
    with_bits(bits,[&](auto r)
    {
        typedef decltype(r) R;
        R *S=(R*)(base+off[SIA_SPS]), *D=(R*)(base+off[SIA_LID]);

        hull_cells(w,nj,[&](long q)
        {
            S[q]=R(-pbh[q+qo]);
            D[q]=R(lid[q+qo]);
        });
    });
}

void sflow_device::hull_head_end()
{
    ex_neu(SIA_SPS);
    ex_neu(SIA_LID);
}

void sflow_device::hull_store(const win &w,const double *e,const double *en,const double *k,const double *s)
{
    with_bits(bits,[&](auto r)
    {
        typedef decltype(r) R;
        R *S=(R*)(base+off[SIA_SPS]), *Sn=(R*)(base+off[SIA_SPN]), *K=(R*)(base+off[SIA_HK]), *H=(R*)(base+off[SIA_HS]);

        hull_cells(w,nj,[&](long q)
        {
            S[q]=R(e[q+qo]);
            Sn[q]=R(en[q+qo]);
            K[q]=R(k[q+qo]);
            H[q]=R(s[q+qo]);
        });
    });
}

void sflow_device::hull_phi(fdm2D *b,const win &w,double *d) const
{
    with_bits(bits,[&](auto r)
    {
        typedef decltype(r) R;
        const R *X=(const R*)(base+off[SIA_D]), *U=(const R*)(base+off[SFA_U]), *V=(const R*)(base+off[SFA_V]);

        //  ... and the velocities of the last stage of the predictor, which the CPU step has at the cross flow (hull_get_si)
        hull_cells(w,nj,[&](long q)
        {
            d[q+qo]=X[q];
            b->U.V[q+qo]=U[q];
            b->V.V[q+qo]=V[q];
        });
    });
}

void sflow_device::hull_shift(const win &w,double *ds)
{
    with_bits(bits,[&](auto r)
    {
        typedef decltype(r) R;
        R *X=(R*)(base+off[SIA_R1]);
        const R *rx=(const R*)(base+off[SFA_RDX]), *ry=(const R*)(base+off[SFA_RDY]);

        hull_cells(w,nj,[&](long q)
        {
            if(ds[q+qo]!=0.0)
            X[q]=R(double(X[q]) - ds[q+qo]/(double(rx[q/nj])*double(ry[q%nj])));
            ds[q+qo]=0.0;       // (windows that overlap: once)
        });
    });
}

void sflow_device::hull_get_si(lexer *p,fdm2D *b,const win &w) const
{
    with_bits(bits,[&](auto r)
    {
        typedef decltype(r) R;
        //  (le: the level of the end of the step; the flags before the sweep: si_sweep; the velocities: hull_phi)
        const R *E=(const R*)(base+off[SFA_ETA0+le]), *L=(const R*)(base+off[SFA_EL0+le]), *D=(const R*)(base+off[SFA_DEP]);
        const R *M=(const R*)(base+off[SFA_UH0]), *K=(const R*)(base+off[SFA_VH0]);
        const unsigned char *wn=(const unsigned char*)(base+off[SFA_WET0+1-wc]);

        hull_cells(w,nj,[&](long q)
        {
            const long h=q+qo;
            b->eta.V[h]=double(E[q]) + double(L[q]);
            b->WL.V[h]=std::max((double(E[q]) + double(D[q])) + double(L[q]),0.0);
            b->UH.V[h]=M[q];
            b->VH.V[h]=K[q];
            p->wet[h]=wn[q];
        });
    });
}

void sflow_device::hull_put_si(const win &w,const double *WL,double *UH,double *VH)
{
    const double a244=P.a244;

    with_bits(bits,[&](auto r)
    {
        typedef decltype(r) R;
        R *M=(R*)(base+off[SFA_UH0]), *K=(R*)(base+off[SFA_VH0]), *U=(R*)(base+off[SFA_U]), *V=(R*)(base+off[SFA_V]);
        R *X=(R*)(base+off[SIA_QX]), *Y=(R*)(base+off[SIA_QY]);
        const R *hx=(const R*)(base+off[SIA_HX]), *hy=(const R*)(base+off[SIA_HY]);

        for(int i=w.i0;i<w.i1;++i)
        for(int j=w.j0;j<w.j1;++j)
        {
            const long q=(long)(i+3)*nj + j+3;
            const double du=UH[q+qo] - double(M[q]), dv=VH[q+qo] - double(K[q]);

            if(du==0.0 && dv==0.0)
            continue;

            M[q]=R(UH[q+qo]);
            K[q]=R(VH[q+qo]);
            UH[q+qo]=M[q];          // (windows that overlap: once)
            VH[q+qo]=K[q];

            if(WL[q+qo]>a244)
            {
                U[q]=R(double(U[q]) + du/WL[q+qo]);
                V[q]=R(double(V[q]) + dv/WL[q+qo]);
            }

            //  the faces follow the cells (sflow_momentum_SI::cell_faces)
            if(i<nx-1 && hx[q]>R(0))
            X[q]=R(double(X[q]) + 0.5*du);
            if(i>0 && hx[q-nj]>R(0))
            X[q-nj]=R(double(X[q-nj]) + 0.5*du);
            if(j<ny-1 && hy[q]>R(0))
            Y[q]=R(double(Y[q]) + 0.5*dv);
            if(j>0 && hy[q-1]>R(0))
            Y[q-1]=R(double(Y[q-1]) + 0.5*dv);
        }
    });
}

//  friction between hull and water (A 218 1, sixdof_sflow::hull_stress): the velocities and wet flags of the stage state
void sflow_device::hull_vel(lexer *p,fdm2D *b,const win &w) const
{
    with_bits(bits,[&](auto r)
    {
        typedef decltype(r) R;
        const R *U=(const R*)(base+off[SFA_U]), *V=(const R*)(base+off[SFA_V]);
        const unsigned char *wt=(const unsigned char*)(base+off[SFA_WET0+wc]);

        hull_cells(w,nj,[&](long q)
        {
            b->U.V[q+qo]=U[q];
            b->V.V[q+qo]=V[q];
            p->wet[q+qo]=wt[q];
        });
    });
}

//  ... the stress in the sources of the stage, on top of the wind of the step (as its first stage finds it)
void sflow_device::hull_friction(const std::vector<win> &w,int s,const double *tx,const double *ty)
{
    const bool wind=(P.mw&7)!=0;

    if(hfc.empty())
    hfc.assign(size_t(2*N),0.0);

    with_bits(bits,[&](auto r)
    {
        typedef decltype(r) R;
        R *F=(R*)(base+off[SFA_FC]);

        if(wind && s==0)
        for(const win &v : w)
        hull_cells(v,nj,[&](long q)
        {
            hfc[2*q]=F[5*q+1];
            hfc[2*q+1]=F[5*q+2];
        });

        for(const win &v : w)
        hull_cells(v,nj,[&](long q)
        {
            F[5*q+1]=R(hfc[2*q] + tx[q+qo]);
            F[5*q+2]=R(hfc[2*q+1] + ty[q+qo]);

            //  the stress is set anew: without the part of the vortex force (sfx_wvj adds that of the stage)
            if((P.wvf&10)!=0)
            {
                set(SIA_WVJ,2*q,0.0);
                set(SIA_WVJ,2*q+1,0.0);
            }
        });
    });
}

void sflow_device::si_hull_fric(int s)
{
    if(s>0 || P.mw!=8)
    wait();

    hull_fric(s);
}
