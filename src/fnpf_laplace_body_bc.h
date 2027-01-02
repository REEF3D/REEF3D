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

#ifndef FNPF_LAPLACE_BODY_BC_H_
#define FNPF_LAPLACE_BODY_BC_H_

// Resolved bodies (fnpf_6DOF) in the FNPF Laplace assembly.
// Body nodes (FBF > 0) are decoupled identity rows. The hull closes a part a of a face of the other
// nodes (FBx, FBy, FBz, sixdof_obj_fnpf::face_cuts_fnpf; 1 next to a body node); that part carries the normal
// velocity of the hull and the open part the gradient between the nodes,
//     d(f)/dx_face = (1 - a) (f_r - f_q)/dx + a (FBu,FBv,FBw).e_face,
// vertical faces with d(f)/dz = sigz*d(f)/dsig.
// The free-surface node of a footprint column is a body node. Where the hull leaves a part of the cell below it
// open (the waterline runs through the column) the free surface there has the value of the columns next to it.
// Called after the KBEDBC block, which would otherwise re-couple the bed-slope terms.

struct fnpf_body_bc
{
    // a node whose faces are open to less than this is a body node
    static constexpr double open_min = 0.25;
    
    const bool on;
    const double *const FBF;
    const double *const FBu;
    const double *const FBv;
    const double *const FBw;
    const double *const FBx;
    const double *const FBy;
    const double *const FBz;
    const int *const flag7;
    
    fnpf_body_bc(bool on_, const double *F, const double *U, const double *V, const double *W,
                 const double *X, const double *Y, const double *Z, const int *fl)
        : on(on_), FBF(F), FBu(U), FBv(V), FBw(W), FBx(X), FBy(Y), FBz(Z), flag7(fl) {}
    
    inline bool body(int q) const
    {
        return on && FBF[q]>0.5;
    }
    
    // the closed part of the face between the row's node q and its neighbour r, A: that of the grid
    inline double closed(int r, double A) const
    {
        return flag7[r]>0 ? (FBF[r]>0.5 ? 1.0 : A) : 0.0;
    }
    
    // the velocity of the hull at the face: the mean of the two nodes, or that of the one with data
    inline double vel(int q, int r, const double *V) const
    {
        if(FBF[r]==0.0)
        return V[q];
        
        if(FBF[q]==0.0 || (FBF[r]>0.5 && FBF[r]!=-FBF[q]))
        return V[r];
        
        return 0.5*(V[q] + V[r]);
    }
    
    // the part of the cross-derivatives (sigma lines not level: d2f/dxdsig, d2f/dydsig) that a cut cell keeps: they are
    // differences across the faces of the cell in both directions, taken explicitly. Where the hull closes the faces on
    // both sides, they read values that hardly belong to the water of the cell, and the potential of an almost closed cell
    // grew from stage to stage through its own values in the hull and in the cells above and below (yacht heeled in a
    // gale, cells along the side open to 30 % on one side only: -6, 16, -13, -16, then 24, -19, -61 m2/s up the column).
    // The sum of the open parts of the two faces, at most 1: a cell with one side open keeps them in full
    inline double cross(int q, int sH, const double *FBh) const
    {
        const double oh = 2.0 - closed(q-sH,FBh[q-sH]) - closed(q+sH,FBh[q]);
        const double oz = 2.0 - closed(q-1,FBz[q-1]) - closed(q+1,FBz[q]);
        
        return (oh<1.0 ? oh : 1.0)*(oz<1.0 ? oz : 1.0);
    }
    
    // dxs/dxn/dye/dyw: node distances to the i-1/i+1/j-1/j+1 neighbours,
    // dzt/dzb: sigma distances to k+1/k-1, sz: sigz of the column
    // f: the solution (free-surface nodes), fm, sbm_row: the part of rv that a constant fm in f takes away (A 430)
    inline void faces(int q, int sI, int sJ, const double *f, double fm, double &sbm_row,
                      double dxs, double dxn, double dye, double dyw, double dzt, double dzb, double sz,
                      double &mp, double &ms, double &mn, double &me, double &mw, double &mt, double &mb,
                      double &rv) const
    {
        if(!on)
        return;
        
        double a;
        
        if((a = closed(q-sI,FBx[q-sI]))>0.0)
        {
        rv += a*ms*vel(q,q-sI,FBu)*dxs;
        mp += a*ms;
        ms *= 1.0-a;
        }
        
        if((a = closed(q+sI,FBx[q]))>0.0)
        {
        rv -= a*mn*vel(q,q+sI,FBu)*dxn;
        mp += a*mn;
        mn *= 1.0-a;
        }
        
        if((a = closed(q-sJ,FBy[q-sJ]))>0.0)
        {
        rv += a*me*vel(q,q-sJ,FBv)*dye;
        mp += a*me;
        me *= 1.0-a;
        }
        
        if((a = closed(q+sJ,FBy[q]))>0.0)
        {
        rv -= a*mw*vel(q,q+sJ,FBv)*dyw;
        mp += a*mw;
        mw *= 1.0-a;
        }
        
        // a footprint column: the open part of the top face
        if(FBF[q+1]>0.5 && flag7[q+1]>0 && flag7[q+2]<0 && FBF[q]<0.0 && FBz[q]<1.0)
        {
            const int r[4] = {q+1-sI, q+1+sI, q+1-sJ, q+1+sJ};
            double fs=0.0;
            int nf=0;
            
            for(int m=0; m<4; ++m)
            if(flag7[r[m]]>0 && FBF[r[m]]<0.5)
            {
            fs += f[r[m]];
            ++nf;
            }
            
            if(nf>0)
            {
            a = FBz[q];
            rv -= a*mt*vel(q,q+1,FBw)*dzt/sz;
            mp += a*mt;
            mt *= 1.0-a;
            rv -= mt*fs/double(nf);
            sbm_row += mt*fm;
            mt = 0.0;
            }
        }
        
        if((a = closed(q+1,FBz[q]))>0.0)
        {
        rv -= a*mt*vel(q,q+1,FBw)*dzt/sz;
        mp += a*mt;
        mt *= 1.0-a;
        }
        
        if((a = closed(q-1,FBz[q-1]))>0.0)
        {
        rv += a*mb*vel(q,q-1,FBw)*dzb/sz;
        mp += a*mb;
        mb *= 1.0-a;
        }
    }
};

#endif
