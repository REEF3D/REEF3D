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

#include<cstring>
#include<cstdlib>
#include<vector>
#include"ghostcell.h"
#include"host_threads.h"
#include"cfd_share.h"
#include"lexer.h"
#include"fdm.h"

// The flag rebuild (solid_forcing_flag_update, gcdf_update, gcb_velflagio) depends on the geometry
// only through these comparisons: solid, topo against 0 and against psi = -X41*dx (G5), fb against 0.
// geometry_changed() stores them per cell and returns true when any of them changed on any rank
// since the last call (always true on the first call), so the rebuild can be skipped otherwise.
bool ghostcell::geometry_changed(lexer *p, fdm *a, const int *box)
{
    // the patches of the mesh refinement (rank-local work, comms off) share this ghostcell: no
    // signature per grid, always rebuild. A run on one rank has the exchanges off as well
    // (do_comms) and is no patch: with the signature, as on several ranks (until now it made the
    // flags again at every step)
    if(p->G1>0 || p->amr_patch!=0 || (!do_comms && p->mpi_size>1))
    return true;

    const int size = p->imax*p->jmax*p->kmax;
    int changed = 0;

    // The three level sets are, bit for bit, those of the last call: so are their signs, and the loop
    // over the cells is not needed (it was a tenth of a CFD step on one rank for a geometry that does
    // not move). REEF3D_GEOMETRY_KEEP=0: the loop at every call
    static const bool keepon = [](){const char *e=getenv("REEF3D_GEOMETRY_KEEP"); return !(e!=nullptr && e[0]=='0');}();
    static std::vector<double> ks, kt, kf;
    static const fdm *kowner = nullptr;
    const size_t nb = size_t(size)*sizeof(double);

    // one body that moves, no solids and no bed: the cells it has written since the last call (cfd_body_box)
    if(box!=nullptr && (int)geo_sig.size()==size)
    {
        for(i=box[0]; i<box[1]; ++i)
        for(j=box[2]; j<box[3]; ++j)
        for(k=box[4]; k<box[5]; ++k)
        PBASECHECK
        {
            const double f = a->fb.V[IJK];
            const uint16_t sig = (geo_sig[IJK] & 0xff) | (f<0.0)<<8 | (f>0.0)<<9;

            if(geo_sig[IJK]!=sig)
            {
            geo_sig[IJK]=sig;
            changed=1;
            }
        }

        // (the copies of the level sets are not kept up)
        kowner = nullptr;

    return changed>0;
    }

    // nothing in the run moves them (N 60 on one rank)
    if(keepon && kowner==a && (int)geo_sig.size()==size && cfd_geometry_fixed(p))
    {
        if(cfd_share_mode()==2 && !(host_same(ks.data(),a->solid.V,nb) && host_same(kt.data(),a->topo.V,nb) && host_same(kf.data(),a->fb.V,nb)))
        cfd_share_complain("the level sets of the solids, the bed or the bodies have changed in a run taken for fixed");

    return globalimax(changed)>0;
    }

    if(keepon && kowner==a && (int)geo_sig.size()==size && (int)ks.size()==size
       && host_same(ks.data(),a->solid.V,nb) && host_same(kt.data(),a->topo.V,nb) && host_same(kf.data(),a->fb.V,nb))
    return globalimax(changed)>0;

    if((int)geo_sig.size()!=size)
    {
    geo_sig.assign(size,0xffff);
    changed=1;
    }

    double psi;

    BASELOOP
    {
    if(p->j_dir==0)
    psi = -p->X41*(1.0/2.0)*(p->DXN[IP] + p->DZN[KP]);

    if(p->j_dir==1)
    psi = -p->X41*(1.0/3.0)*(p->DXN[IP]+p->DYN[JP]+p->DZN[KP]);

    const double s = a->solid(i,j,k);
    const double t = a->topo(i,j,k);
    const double f = a->fb(i,j,k);

    const uint16_t sig = (s<0.0) | (s>0.0)<<1 | (s<psi)<<2 | (s>=psi)<<3
                       | (t<0.0)<<4 | (t>0.0)<<5 | (t<psi)<<6 | (t>=psi)<<7
                       | (f<0.0)<<8 | (f>0.0)<<9;

    if(geo_sig[IJK]!=sig)
    {
    geo_sig[IJK]=sig;
    changed=1;
    }
    }

    if(keepon)
    {
    ks.assign(a->solid.V,a->solid.V+size);
    kt.assign(a->topo.V,a->topo.V+size);
    kf.assign(a->fb.V,a->fb.V+size);
    kowner = a;
    }

    return globalimax(changed)>0;
}
