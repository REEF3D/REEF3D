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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"force.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"amr_grid_lookup.h"
#include"cfd_press_time.h"
#include"host_threads.h"
#include <math.h>


void force::force_calc(lexer* p, fdm *a, ghostcell *pgc)
{
    // this rank's pieces of the surface; with the mesh refinement those of its patches
    double F[8] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0};
    
    force_sum(p,a,F);
    
    if(amr!=nullptr)
    amr->solid_forces(ID,F);
    
    Fx = pgc->globalsum(F[0]);
    Fy = pgc->globalsum(F[1]);
    Fz = pgc->globalsum(F[2]);
    
    A_tot = pgc->globalsum(F[3]);
    
    // the time of the pressure: with the subcycling (G 7 1) the mean over the pieces of the levels
    tpress = cfd_press_time(p);
    if(amr!=nullptr && A_tot>0.0)
    tpress = p->simtime + (tpress-p->simtime)*pgc->globalsum(F[7])/A_tot;
}

// The pressure of a piece of the surface at the point xs on it, from the sample point xp (P 91 cells off the
// surface, in the fluid): linear between the cell centres around the sample point where all of them lie in
// the fluid.  With the direct forcing the pressure of the cells inside a solid is not that of the fluid: the
// projection runs through the solid, whose cells hold no gravity (a block on the bed in still water, 1 cm
// cells: 2712 Pa in the first cell inside against 2892 Pa outside, at the bed).  So from the cells of the
// stencil in the fluid only (the solid and the bed positive, no wall cell), their weights kept.  No fluid
// cell in the stencil: all of them, and false.
// From there to the surface with the weight of the fluid (rho g): a sample above a horizontal face has
// less water over it than the face.  Without that the force up on a block of n cells was 2 P 91/n too
// high (5 % with 10 cells), on every grid
bool force::press_fluid(lexer *p, fdm *a, const double *xp, const double *xs, double &val)
{
    const int is = i, js = j, ks = k;

    i = p->posf_i(xp[0]);
    j = p->posf_j(xp[1]);
    k = p->posf_k(xp[2]);

    const double wa = (p->XP[IP1]-xp[0])/p->DXP[IP];
    const double wb = (p->j_dir==1) ? (p->YP[JP1]-xp[1])/p->DYP[JP] : 1.0;
    const double wc = (p->ZP[KP1]-xp[2])/p->DZP[KP];
    const int c[3] = {i,j,k};

    i = is;
    j = js;
    k = ks;

    return press_cells(p,a,c,wa,wb,wc,xs,val);
}

// The same for the first cell c of the stencil and its weights (no static index: called in threads)
bool force::press_cells(lexer *p, fdm *a, const int *c, double wa, double wb, double wc, const double *xs, double &val)
{
    const int i0 = c[0], j0 = c[1], k0 = c[2];
    const int nb = (p->j_dir==1) ? 2 : 1;

    // sums over the cells in the fluid (0) and over all cells (1): weight, p, rho, centre
    double S[2][6] = {{0.0,0.0,0.0,0.0,0.0,0.0},{0.0,0.0,0.0,0.0,0.0,0.0}};
    for(int qa=0; qa<2; ++qa)
    for(int qb=0; qb<nb; ++qb)
    for(int qc=0; qc<2; ++qc)
    {
        const int i = i0+qa, j = j0+qb, k = k0+qc;
        const double w = (qa==0 ? wa : 1.0-wa)*(qb==0 ? wb : 1.0-wb)*(qc==0 ? wc : 1.0-wc);
        const bool wet = a->solid(i,j,k)>0.0 && a->topo(i,j,k)>0.0 && p->flag4[IJK]>0;
        const double v[6] = {1.0,a->press(i,j,k),a->ro(i,j,k),p->XP[IP],p->YP[JP],p->ZP[KP]};
        for(int s=(wet ? 0 : 1); s<2; ++s)
        for(int q=0; q<6; ++q)
        S[s][q] += w*v[q];
    }

    const bool fluid = S[0][0]>1.0e-6;
    const double *s = fluid ? S[0] : S[1];
    const double ro = s[2]/s[0];

    val = s[1]/s[0] + ro*(p->W20*(xs[0]-s[3]/s[0]) + p->W22*(xs[2]-s[5]/s[0]));
    if(p->j_dir==1)
    val += ro*p->W21*(xs[1]-s[4]/s[0]);
    return fluid;
}

// The part of a cell face inside the solid, from the node values of the grid: S = area, area times the
// centroid (x,y,z).  Cell c, the face normal to d on its low (side 0) or high (1) side, split along the
// diagonal of the tetrahedra of triangulation, so its outline is the edge of the surface of this grid
void force::face_section(lexer *p, fdm *a, const int *c, int d, int side, double *S)
{
    const double *XN[3] = {p->XN,p->YN,p->ZN};
    const int e = (d+1)%3, f = (d+2)%3;

    // the corners (e,f) of the two triangles; the diagonal: x, z faces (0,1)-(1,0), y faces (0,0)-(1,1)
    static const int ta[2][3][2] = {{{0,0},{1,0},{0,1}},{{1,1},{1,0},{0,1}}};
    static const int tb[2][3][2] = {{{0,0},{1,1},{1,0}},{{0,0},{1,1},{0,1}}};

    for(int q=0; q<4; ++q)
    S[q] = 0.0;

    for(int t=0; t<2; ++t)
    {
        double X[3][3], L[3];
        for(int q=0; q<3; ++q)
        {
            const int *o = (d==1) ? tb[t][q] : ta[t][q];
            int n[3];
            n[d] = c[d]-1+side;
            n[e] = c[e]-1+o[0];
            n[f] = c[f]-1+o[1];
            L[q] = node_ls(p,a,n[0],n[1],n[2]);
            for(int g=0; g<3; ++g)
            X[q][g] = XN[g][n[g]+1+marge];
        }

        // the polygon with the level set below 0
        double P[4][3];
        int np = 0;
        for(int q=0; q<3; ++q)
        {
            const int r = (q+1)%3;
            if(L[q]<0.0)
            {
                for(int g=0; g<3; ++g)
                P[np][g] = X[q][g];
                ++np;
            }
            if((L[q]<0.0)!=(L[r]<0.0))
            {
                const double w = L[q]/(L[q]-L[r]);
                for(int g=0; g<3; ++g)
                P[np][g] = X[q][g] + w*(X[r][g]-X[q][g]);
                ++np;
            }
        }

        for(int q=1; q+1<np; ++q)
        {
            const double A = 0.5*fabs((P[q][e]-P[0][e])*(P[q+1][f]-P[0][f]) - (P[q][f]-P[0][f])*(P[q+1][e]-P[0][e]));
            S[0] += A;
            for(int g=0; g<3; ++g)
            S[g+1] += A*(P[0][g]+P[q][g]+P[q+1][g])/3.0;
        }
    }
}

// A face of the patch edge through the solid (cfd_amr::patch_forces): the fine cell fi of the patch pf, the
// coarse cell ci of the grid pc beyond it at d, dir; share: the fine face in parts of the coarse one.  The
// sections of the solid in the plane of the edge from the two grids are not the same (each surface is
// linear between its own nodes, a coarse grid cuts more off a corner), so the surfaces of the two levels do
// not meet: the step between them, a ring in this plane, belongs to the surface of the solid.  Without it
// the surface is open there, and the whole pressure, not its differences, times the area of the ring is an
// error of the force normal to the edge that grows with the depth.  The coarse part of the ring faces the
// patch, the fine part the coarse cell; where both are solid they cancel
void force::edge_sum(lexer *pf, fdm *af, const int *fi, lexer *pc, fdm *ac, const int *ci, int d, int dir, double share, double *F)
{
    // no surface within two cells: no solid there, or both cells inside it.  First, for most faces
    double h = MAX(pc->DXN[ci[0]+marge],pc->DZN[ci[2]+marge]);
    if(pc->j_dir==1)
    h = MAX(h,pc->DYN[ci[1]+marge]);
    if(fabs(ac->solid(ci[0],ci[1],ci[2]))>2.0*h)
    return;

    // the coarse cell in the box (as triangulation)
    if(ci[0]<pc->posc_i(xs) || ci[0]>pc->posc_i(xe) || ci[1]<pc->posc_j(ys) || ci[1]>pc->posc_j(ye) || ci[2]<pc->posc_k(zs) || ci[2]>pc->posc_k(ze))
    return;

    double Sc[4], Sf[4];
    face_section(pc,ac,ci,d,dir>0 ? 0 : 1,Sc);
    face_section(pf,af,fi,d,dir>0 ? 1 : 0,Sf);
    if(Sc[0]<=0.0 && Sf[0]<=0.0)
    return;
    for(int q=0; q<4; ++q)
    Sc[q] *= share;

    // the pressure in the plane, linear with the weight of the fluid: from the fluid cells of the coarse
    // grid on both sides of the plane next to the face and around it (at the corner of a solid both cells
    // of the face itself lie in the solid), the nearest ones first.  No fluid cell there: the face lies
    // inside the solid on both grids
    const double *XN[3] = {pc->XN,pc->YN,pc->ZN};
    const double *XP[3] = {pc->XP,pc->YP,pc->ZP};
    const double g[3] = {pc->W20,pc->j_dir==1 ? pc->W21 : 0.0,pc->W22};
    const int nc[3] = {pc->gknox-1-pc->origin_i,pc->gknoy-1-pc->origin_j,pc->gknoz-1-pc->origin_k};
    const int n0[3] = {-pc->origin_i,-pc->origin_j,-pc->origin_k};
    const int e1 = (d+1)%3, e2 = (d+2)%3;
    double x0[3];
    for(int e=0; e<3; ++e)
    x0[e] = 0.5*(XN[e][ci[e]+marge]+XN[e][ci[e]+1+marge]);
    x0[d] = XN[d][ci[d]+(dir>0 ? 0 : 1)+marge];

    double sw=0.0, sp=0.0, sr=0.0, sf=0.0, sx[3]={0.0,0.0,0.0};
    for(int qd=0; qd<2; ++qd)
    for(int q1=-1; q1<2; ++q1)
    for(int q2=-1; q2<2; ++q2)
    {
        int c[3];
        c[d]  = ci[d]-qd*dir;
        c[e1] = ci[e1]+q1;
        c[e2] = ci[e2]+q2;
        if(c[0]<n0[0] || c[0]>nc[0] || c[1]<n0[1] || c[1]>nc[1] || c[2]<n0[2] || c[2]>nc[2])
        continue;
        if(!(ac->solid(c[0],c[1],c[2])>0.0 && ac->topo(c[0],c[1],c[2])>0.0))
        continue;
        double r2=0.0;
        for(int e=0; e<3; ++e)
        r2 += pow((XP[e][c[e]+marge]-x0[e])/(XN[e][ci[e]+1+marge]-XN[e][ci[e]+marge]),2.0);
        const double w = 1.0/(r2*r2);
        sw += w;
        sp += w*ac->press(c[0],c[1],c[2]);
        sr += w*ac->ro(c[0],c[1],c[2]);
        sf += w*ac->phi(c[0],c[1],c[2]);
        for(int e=0; e<3; ++e)
        sx[e] += w*XP[e][c[e]+marge];
    }

    // the conditions of a piece (force_sum)
    if(sw<=0.0 || ac->topo(ci[0],ci[1],ci[2])<=0.0 || (sf/sw<=-1.6*pc->DXM && pc->P92!=1))
    return;

    auto part = [&](const double *S) -> double
    {
        double val = S[0]*(sp/sw - pc->pressgage);
        for(int e=0; e<3; ++e)
        val += sr/sw*g[e]*(S[e+1] - S[0]*sx[e]/sw);
        return val;
    };

    const double sg = (dir>0) ? 1.0 : -1.0;
    F[d] += sg*(part(Sc) - part(Sf));
    if(d<2)
    F[4+d] -= sg*(Sc[0]-Sf[0]);
}

// the pieces of this grid: F = Fx, Fy, Fz, area, Ax, Ay, Px, area times the lag of the level (added)
// What of the pieces does not change over the run: the surface is made once (ini) and the grid stays, so the area, the
// normal and the centroid of every piece, the cells and the weights of its sample points are worked out once
void force::make_pieces(lexer *p)
{
    piece.clear();
    piece.reserve(polygon_num);

    // the point (x,y,z) in the cells of u (c 0), v (1), w (2), of the cell centres (3): interpolation::ccipol1_a to
    // ccipol4a
    auto sten = [&](int c, double x, double y, double z)
    {
        stencil s;
        i = (c==0) ? p->posc_i(x)-1 : p->posf_i(x);
        j = (c==1) ? p->posc_j(y)-1 : p->posf_j(y);
        k = (c==2) ? p->posc_k(z)-1 : p->posf_k(z);
        s.c[0] = i;
        s.c[1] = j;
        s.c[2] = k;
        s.wa = (c==0) ? (p->XN[IP2]-x)/p->DXN[IP2] : (p->XP[IP1]-x)/p->DXP[IP];
        s.wb = (c==1) ? (p->YN[JP2]-y)/p->DYN[JP2] : (p->YP[JP1]-y)/p->DYP[JP];
        s.wc = (c==2) ? (p->ZN[KP2]-z)/p->DZN[KP2] : (p->ZP[KP1]-z)/p->DZP[KP];
        return s;
    };

    for(n=0;n<polygon_num;++n)
    {
            if(numpt[n]!=3 && numpt[n]!=4)
            continue;
            
            // the cell of the piece: that of its tetrahedron, the centre of which lies in it.  Not the cell at
            // the centre of the piece: a surface in a plane of cell faces has its centres between two cells,
            // and the rounding decided which one it was (at a patch edge which grid took it, or none)
            const int *tt = tri[factri[n]];
            double xt[3];
            for(q=0;q<3;++q)
            xt[q] = 0.25*(pt[tt[0]][q] + pt[tt[1]][q] + pt[tt[2]][q] + pt[tt[3]][q]);
            
            // the triangles (0,1,2) and, with four points, (0,2,3): the order of the points around the piece
            // is 0, 1, 3, 2.  Vector area and centroid (area weighted)
            const double *P[4];
            P[0] = ccpt[facet[n][0]];
            P[1] = ccpt[facet[n][1]];
            P[2] = numpt[n]==4 ? ccpt[facet[n][3]] : ccpt[facet[n][2]];
            P[3] = numpt[n]==4 ? ccpt[facet[n][2]] : nullptr;
            
            nx = ny = nz = 0.0;
            xc = yc = zc = 0.0;
            at = 0.0;
            for(q=1;q<numpt[n]-1;++q)
            {
                const double *Q0=P[0], *Q1=P[q], *Q2=P[q+1];
                const double ax=Q1[0]-Q0[0], ay=Q1[1]-Q0[1], az=Q1[2]-Q0[2];
                const double bx=Q2[0]-Q0[0], by=Q2[1]-Q0[1], bz=Q2[2]-Q0[2];
                const double cx=0.5*(ay*bz-az*by), cy=0.5*(az*bx-ax*bz), cz=0.5*(ax*by-ay*bx);
                const double ar = sqrt(cx*cx+cy*cy+cz*cz);
                
                nx += cx;
                ny += cy;
                nz += cz;
                xc += ar*(Q0[0]+Q1[0]+Q2[0])/3.0;
                yc += ar*(Q0[1]+Q1[1]+Q2[1])/3.0;
                zc += ar*(Q0[2]+Q1[2]+Q2[2])/3.0;
                at += ar;
            }
            
            // points of the piece coincide (a surface through grid nodes): no area
            A = sqrt(nx*nx + ny*ny + nz*nz);
            if(A<=1.0e-14*p->DXM*p->DXM || at<=0.0)
            continue;
            
            xc /= at;
            yc /= at;
            zc /= at;
            
            // the normal out of the solid: from the nodes of the tetrahedron in the solid to those in the
            // fluid (the level set is linear in it).  All pieces of a closed surface then add up to a vector
            // area of 0, also on a wall one or two cells thick, where the slope of the level set over the
            // neighbour cells has no sign
            double dp[3]={0.0,0.0,0.0}, dm[3]={0.0,0.0,0.0};
            int np=0, nm=0;
            for(int r=0;r<4;++r)
            {
                const bool pos = ls[tt[r]]>=0.0;
                (pos ? np : nm)++;
                for(q=0;q<3;++q)
                (pos ? dp : dm)[q] += pt[tt[r]][q];
            }
            const double sgn = nx*(dp[0]/np-dm[0]/nm) + ny*(dp[1]/np-dm[1]/nm) + nz*(dp[2]/np-dm[2]/nm) < 0.0 ? -1.0 : 1.0;
            
            nx *= sgn/A;
            ny *= sgn/A;
            nz *= sgn/A;
            
            i = p->posc_i(xt[0]);
            j = p->posc_j(xt[1]);
            k = p->posc_k(xt[2]);
            
            surface_piece s;
            s.A = A;
            s.nv[0] = nx;
            s.nv[1] = ny;
            s.nv[2] = nz;
            s.xc[0] = xc;
            s.xc[1] = yc;
            s.xc[2] = zc;
            s.h[0] = p->DXP[IP];
            s.h[1] = p->DYP[JP];
            s.h[2] = p->DZP[KP];
            for(q=0;q<3;++q)
            s.xt[q] = xt[q];
            
            // the sample point of the pressure, P 91 cells off the surface
            const double xloc = xc + nx*p->DXP[IP]*p->P91;
            const double yloc = yc + ny*p->DYP[JP]*p->P91;
            const double zloc = zc + nz*p->DZP[KP]*p->P91;
            
            // that of the velocity, one cell off it
            const double xlocvel = xc + nx*p->DXP[IP];
            const double ylocvel = yc + ny*p->DYP[JP];
            const double zlocvel = zc + nz*p->DZP[KP];
            
            // and its distance from the wall
            const double dn = sqrt(pow(nx*p->DXP[IP],2.0) + pow(ny*p->DYP[JP],2.0) + pow(nz*p->DZP[KP],2.0));
            s.dn = dn>1.0e-20?dn:1.0e20;
            
            const double x2 = xc + 2.0*nx*p->DXP[IP], y2 = yc + 2.0*ny*p->DYP[JP], z2 = zc + 2.0*nz*p->DZP[KP];
            
            // (without the wall law only)
            if(p->B10==0)
            for(q=0;q<3;++q)
            {
            s.vel[q] = sten(q,xlocvel,ylocvel,zlocvel);
            s.vel2[q] = sten(q,x2,y2,z2);
            }
            
            s.x2 = sten(3,x2,y2,z2);
            s.loc = sten(3,xloc,yloc,zloc);
            s.cell[0] = p->posc_i(xloc);
            s.cell[1] = p->posc_j(yloc);
            s.cell[2] = p->posc_k(zloc);
            
            piece.push_back(s);
    }
    
    made = true;
}

// the pieces and the friction of the wall law. N 60 on one rank: in threads, the sums in the order of the pieces, so the
// same numbers for any number of threads
void force::force_sum(lexer* p, fdm *a, double *F)
{
    if(!made)
    make_pieces(p);
    
    const int np = int(piece.size());
    
    part.resize(size_t(np)*4);
    
    // the pieces without a cell in the fluid at the first sample point search on (press_fluid: static indices), after
    // the others
    host_par_if(np,128L*np,[&](int n0, int n1)
    {
        for(int m=n0; m<n1; ++m)
        piece_force(p,a,piece[m],false,&part[size_t(m)*4]);
    });
    
    const double pt7 = cfd_press_part(p,amr_lev);
    
    for(int m=0; m<np; ++m)
    {
        const surface_piece &s = piece[m];
        double *R = &part[size_t(m)*4];
        
        // the mesh refinement: the pieces of the leaf cells
        if(amr!=nullptr && !amr_own(s.xt[0],s.xt[1],s.xt[2]))
        continue;
        
        if(R[3]>=1.0e300)
        piece_force(p,a,s,true,R);
        
        F[0] += R[0];
        F[1] += R[1];
        F[2] += R[2];
        
        F[4] += s.A*s.nv[0];
        F[5] += s.A*s.nv[1];
        F[6] += s.nv[0]>0.0 ? R[3] : (s.nv[0]<0.0 ? -R[3] : 0.0);
        F[3] += s.A;
        F[7] += s.A*pt7;
    }
    
    if(p->B10!=0)
    wall_law_sum(p,a,F);
}

// The force on one piece, R[0] to R[2], and the pressure on it, R[3]. search false: no static index is used, and R[3] is
// 1e300 where the first sample point of the pressure has no cell in the fluid; the piece is then done again with true
void force::piece_force(lexer *p, fdm *a, const surface_piece &s, bool search, double *R)
{
    const double nx = s.nv[0], ny = s.nv[1], nz = s.nv[2], A = s.A;
    
    // interpolation::lint_a, lint_a_2D
    auto lint = [p](field &f, const stencil &t, bool centre)
    {
        const int i = t.c[0], j = t.c[1], k = t.c[2];
        const double wa = t.wa, wb = t.wb, wc = t.wc;
        
        if(centre && p->j_dir==0)
        {
        const double x1 = wa*f(i,0,k)   + (1.0-wa)*f(i+1,0,k);
        const double x2 = wa*f(i,0,k+1) + (1.0-wa)*f(i+1,0,k+1);
        return wc*x1 +(1.0-wc)*x2;
        }
        
        const double x1 = wa*f(i,j,k)   + (1.0-wa)*f(i+1,j,k);
        const double x2 = wa*f(i,j+1,k) + (1.0-wa)*f(i+1,j+1,k);
        const double x3 = wa*f(i,j,k+1)   + (1.0-wa)*f(i+1,j,k+1);
        const double x4 = wa*f(i,j+1,k+1) + (1.0-wa)*f(i+1,j+1,k+1);
        const double y1 = wb*x1 +(1.0-wb)*x2;
        const double y2 = wb*x3 +(1.0-wb)*x4;
        return wc*y1 + (1.0-wc)*y2;
    };
    
    R[0] = R[1] = R[2] = 0.0;
    
    // the pressure.  No fluid around the sample point (the pieces that cut an edge or a corner of a body lie up to
    // half a cell under its surface): further out along the normal, a quarter of a cell at a time.  With
    // D 32 2 the closed cells hold no pressure (0 Pa), and these pieces took none
    double pval = 0.0;
    
    if(!search)
    {
        if(!press_cells(p,a,s.loc.c,s.loc.wa,p->j_dir==1 ? s.loc.wb : 1.0,s.loc.wc,s.xc,pval))
        {
        R[3] = 1.0e300;
        return;
        }
    }
    else
    {
        bool fluid = false;
        double pfirst = 0.0;
        for(int m=0; m<=6 && !fluid; ++m)
        {
            const double xsam[3] = {s.xc[0] + nx*s.h[0]*p->P91 + 0.25*m*nx*s.h[0], s.xc[1] + ny*s.h[1]*p->P91 + 0.25*m*ny*s.h[1],
                                    s.xc[2] + nz*s.h[2]*p->P91 + 0.25*m*nz*s.h[2]};
            fluid = press_fluid(p,a,xsam,s.xc,pval);
            if(m==0)
            pfirst = pval;
        }
        if(!fluid)
        pval = pfirst;
    }
    
    pval -= p->pressgage;
    R[3] = pval;
    
    const double phival = lint(a->phi,s.loc,true);
    
    if(!((phival>-1.6*p->DXM || p->P92==1) && a->topo(s.cell[0],s.cell[1],s.cell[2])>0.0))
    return;
    
    // the wall law: its stress at the direct forcing faces is the friction (wall_law_sum)
    if(p->B10!=0)
    {
    R[0] = -(pval)*A*nx;
    R[1] = -(pval)*A*ny;
    R[2] = -(pval)*A*nz;
    return;
    }
    
    // wall shear tau = mu * u_t/dn: tangential velocity at the sample
    // point (u = 0 on the fixed wall) over its distance from the wall
    const double uval = lint(a->u,s.vel[0],false);
    const double vval = lint(a->v,s.vel[1],false);
    const double wval = lint(a->w,s.vel[2],false);
    const double dn = s.dn;
    const double un = uval*nx + vval*ny + wval*nz;
    
    double du = (uval - un*nx)/dn;
    double dv = (vval - un*ny)/dn;
    double dw = (wval - un*nz)/dn;
    
    // no-slip walls in the diffusion (D 22 other than 1, no wall law): the slope at the wall of the parabola
    // through 0 at the surface and the velocities one and two cells off it.  The slope to the first of them
    // alone is that half a cell off the surface (a tenth less with 20 cells over a cylinder)
    if(p->D22!=1)
    if(lint(a->solid,s.x2,true)>0.0 && lint(a->topo,s.x2,true)>0.0)
    {
    const double u2 = lint(a->u,s.vel2[0],false);
    const double v2 = lint(a->v,s.vel2[1],false);
    const double w2 = lint(a->w,s.vel2[2],false);
    const double u2n = u2*nx + v2*ny + w2*nz;
    
    du = 2.0*du - 0.5*(u2 - u2n*nx)/dn;
    dv = 2.0*dv - 0.5*(v2 - u2n*ny)/dn;
    dw = 2.0*dw - 0.5*(w2 - u2n*nz)/dn;
    }
    
    const double density = lint(a->ro,s.loc,true);
    double viscosity = lint(a->visc,s.loc,true);
    
    if(p->P82==1)
    viscosity += lint(a->eddyv,s.loc,true);
    
    R[0] = -(pval)*A*nx + density*viscosity*A*du;
    R[1] = -(pval)*A*ny + density*viscosity*A*dv;
    R[2] = -(pval)*A*nz + density*viscosity*A*dw;
}
