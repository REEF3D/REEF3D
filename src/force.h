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

#ifndef FORCE_H_
#define FORCE_H_

#include"fieldint5.h"
#include"field5.h"
#include"increment.h"
#include"vtp3D.h"
#include<iostream>
#include<fstream>
#include<vector>

class lexer;
class fdm;
class ghostcell;
class amr_grid_lookup;

using namespace std;

class force :  public increment, private vtp3D
{

public:
	force(lexer*,fdm*,ghostcell*,int,bool=true);    // false: no output files (a patch of the mesh refinement)
	virtual ~force();
	void start(lexer*,fdm*,ghostcell*);
    void ini(lexer*,fdm*,ghostcell*,bool=true);   // false: the surface only (restart from a checkpoint)

    // CFD mesh refinement (cfd_amr_force.cpp): every piece of the solid surface lies in one cell of its
    // grid (the tetrahedra of triangulation) and counts where that cell is a leaf cell.  Level 0
    // (amr_level0): its pieces under a patch are left out, the patches of this rank add theirs
    // (amr_grid_lookup::solid_forces) before the sums over the ranks.  A patch (amr_patch, its level and
    // the box of its interior): its pieces in the box on the finest grid there, summed into F (Fx, Fy,
    // Fz, area ..) by patch_sum (rank-local).  edge_sum: the step between the surfaces of the two levels in
    // a face of the patch edge, which closes the stitched surface
    void amr_level0(const amr_grid_lookup*);
    void amr_patch(const amr_grid_lookup*, int lev, const double *box);
    void patch_sum(lexer*,fdm*,double *F);
    void edge_sum(lexer *pf, fdm *af, const int *fi, lexer *pc, fdm *ac, const int *ci, int d, int dir, double share, double *F);

private:
	void triangulation(lexer*, fdm*, ghostcell*, field&);
	void reconstruct(lexer*, fdm*, field&);
	void addpoint(lexer*,fdm*,int,int);
	
	int **tri, **facet, *confac, *numfac,*numpt;
    int *factri;    // the tetrahedron of a piece
	double **ccpt, **pt, *ls;
	double   dV1,dV2,C1,C2,mi;
	int numtri,numvert, numtri_mem, numvert_mem;
	int count,countM,n,nn,q;
	int ccptcount,facount,check;
	int polygon_sum,polygon_num,vertice_num;
	const double zero,interfac;
    double epsi;
	

	fieldint5 vertice, nodeflag;
    field5 eta;
	
	
    void force_calc(lexer*,fdm*,ghostcell*);
    // the pressure on the surface (second point) from the cells in the fluid around the sample point (first);
    // false: no cell in the fluid there
    bool press_fluid(lexer*,fdm*,const double*,const double*,double&);
    static bool press_cells(lexer*,fdm*,const int *c,double,double,double,const double*,double&);
    static double node_ls(lexer*,fdm*,int,int,int);         // the level set of the solid at a grid node
    static void face_section(lexer*,fdm*,const int *c,int d,int side,double *S);  // the solid part of a cell face
    void force_sum(lexer*,fdm*,double *F);      // this rank's pieces: Fx, Fy, Fz, area; Ax, Ay, Px, area times the lag of the level
    // the pieces of the surface, their part that does not change (make_pieces, at the first force_sum)
    struct stencil {int c[3]; double wa,wb,wc;};    // the first of the eight cells around a point and the weights
    struct surface_piece
    {
        double A,dn;                // area, distance of the velocity point from the wall
        double nv[3],xc[3];         // normal out of the solid, centroid
        double h[3],xt[3];          // the cell of the piece: its widths, the centre of the tetrahedron
        stencil vel[3],vel2[3];     // u, v, w one and two cells off the surface
        stencil loc,x2;             // the points of the pressure and two cells off, at the cell centres
        int cell[3];                // the cell with the point of the pressure
    };
    std::vector<surface_piece> piece;
    std::vector<double> part;       // force and pressure of each
    bool made = false;
    void make_pieces(lexer*);
    void piece_force(lexer*,fdm*,const surface_piece&,bool search,double *R);
    void wall_law_sum(lexer*,fdm*,double *F);   // B 10: the friction of the wall law on the solids in the box
    
    const amr_grid_lookup *amr = nullptr;
    int amr_lev = 0;
    double amr_box[6];
    bool amr_own(double,double,double) const;
    void free_arrays();
    
	void print_force(lexer*,fdm*,ghostcell*);
    void print_ini(lexer*,fdm*,ghostcell*);
    void print_vtp(lexer*,fdm*,ghostcell*);
    void pvtp(lexer*,int);

    char name[100];
    int iin,offset[100];
    float ffn;
    int gcval_phi;
    double printtime,printtime2;
	int forceprintcount;
    int gcval_press;
    
    // force: pressure + wall shear on the solid surface in the box
    double Fx,Fy,Fz;
    
    // rod trees (Z 20): the loads of the colonies rooted in the box (coral_rodtree_link::root_force_box)
    double Fxr,Fyr,Fzr;
    int nroot;
    bool rodmsg;
    void rod_force(lexer*);
    double A_tot,A;
    double tpress;      // the time of the pressure on the surface (cfd_press_time.h), that of the row
    
    double xc,yc,zc;
    double nx,ny,nz;
    double at;
    
    ofstream fout;
    
    double xs,xe,ys,ye,zs,ze;
    double xm,ym,zm;
	int is,ie,js,je,ks,ke;
    const int ID;
	

};

#endif


