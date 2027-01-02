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

// A thin impermeable wall in the sigma grid of NHFLOW: any triangulated surface whose nodes move. The grid side of the
// membranes of X 330 (coral_membrane) and of the closed cages, bags and skirts of coral.txt (coral_cage_wall).
//
// Map (build_map): the cells near the surface with the closest point on it, rebuilt in every stage, as the grid moves with
// the free surface and the surface with the fabric.
// Links (coral_thin_wall_link.cpp): the side of the cell centres and pressure nodes, the links between cells on opposite
// sides, blocked for the pressure and for the flow; their wall velocity from the nodes. The thin-body service
// (nhflow_thinbody.h) uses them in the fluxes, the projection and the walls of the diffusion and turbulence.
// Work (coral_thin_wall_work.cpp): the loads on the nodes as the exact partner of the wall velocities in the power of the
// discrete projection, for a coupling that converges without artificial added mass.
// Smoothing: the fluid sees the fabric with its displacement and velocity smoothed at the scale of the mesh.
//
// The surface is the same on all ranks, each rank maps its own cells.

#ifndef CORAL_THIN_WALL_H_
#define CORAL_THIN_WALL_H_

#include"increment.h"
#include<Eigen/Dense>
#include<array>
#include<functional>
#include<string>
#include<vector>

class lexer;
class fdm_nhf;
class ghostcell;
class slice;
class nhflow_thinbody;

using namespace std;

struct coral_wall_param
{
    int link=2;                             // 0 porous layer, 1 porous links, 2 sharp (coral_membrane.h)
    double Rn=1.0e5;                        // hydraulic resistance [m/s]
    int smooth=0;                           // passes of the smoothing of the geometry the fluid sees
    bool moving=true;
    bool work=false;                        // the loads as the partner of the wall velocities
    double h=0.0;                           // size of the elements [m]
    double robin=0.0;                       // added mass per area of the Robin matrix [kg/m^2]
    bool open=false;                        // free edges in the water (a skirt): the wall ends there
};

class coral_thin_wall : public increment
{
public:
    nhflow_thinbody *tb_=nullptr;           // sharp mode: thin-body service (blocked links, wall fluxes)
    
    // the fields of the grid for the mobilities, once for all walls of a run
    static void grid_fields(lexer*, fdm_nhf*, bool links);
    // all walls of a stage: the mobilities to 1, then every wall its own (wall), then the neighbours and the service
    static void grid_links(lexer*, fdm_nhf*, ghostcell*, const function<void()> &walls);
    
    // checkpoints (coral_membrane_ckpt.cpp): a field on the grid by name and kind (S slice, F nodes, C cells), written or read
    typedef std::function<void(const char*,char,double*)> ckpt_field;

protected:
    coral_thin_wall() = default;
    ~coral_thin_wall() = default;
    
    coral_wall_param wp_;
    
    // the surface
    void edges();
    void update_geometry();
    void neighbours();
    void smooth_geometry();
    void restore_geometry();
    void smooth(vector<Eigen::Vector3d>&, bool transposed) const;
    
    vector<Eigen::Vector3d> x_, xdot_;
    vector<Eigen::Vector3d> x0_;            // initial node positions
    vector<array<int,3> > tri_;
    vector<Eigen::Vector3d> tn_, tc_;       // outward unit normal, centroid
    vector<Eigen::Vector3d> tn0_;           // outward unit normal of the undeformed mesh (orientation classes)
    vector<double> ta_;                     // area
    vector<char> att_;                      // attached to a body (or fixed): not smoothed
    vector<array<int,2> > edge_;
    vector<array<int,2> > etri_;            // triangles of each edge (-1: free edge)
    vector<array<int,3> > tedge_;           // edges of each triangle
    vector<char> cornerE_, cornerN_;        // edges between panels of different orientation (floor edge, box corners), their nodes
    vector<vector<int> > nbr_;              // node neighbours (edges)
    vector<Eigen::Vector3d> vpn_, epn_;     // angle-weighted vertex and edge pseudo normals
    vector<Eigen::Vector3d> xst_, vst_;     // structure positions and velocities while x_, xdot_ hold the smoothed geometry
    bool fluidgeo_=false;                   //   of the fluid (mobility sharp, flexible)
    
    // the map
    struct cellentry
    {
        int i,j,k;
        int ns;             // distinct surface orientations within delta (up to 3)
        int t[3];           // closest triangle of each orientation
        double dd[3], H[3];
        double bw[3][3];    // barycentric weights of the closest point on t[r]
        double Hmax;
        int tc;             // closest triangle overall
        double dc, Hc;
        double w0,w1,w2;    // barycentric weights of the closest point on tc
    };
    void cell_centres(lexer*);
    void cell_sizes(lexer*, fdm_nhf*, ghostcell*, double &dmax, double &hmin, double &hhmax);   // largest cell size of all
                                            // directions, smallest and largest horizontal one
    void build_map(lexer*, fdm_nhf*, ghostcell*);
    static Eigen::Vector3d closest_point(const Eigen::Vector3d&, const Eigen::Vector3d&, const Eigen::Vector3d&,
                                         const Eigen::Vector3d&, double&, double&, double&);
    double indicator(double) const;
    Eigen::Vector3d membrane_vel(int, double, double, double) const;
    Eigen::Vector3d membrane_vel(const vector<Eigen::Vector3d>&, int, const double*) const;
    vector<cellentry> cells_;
    vector<int> slot_;
    vector<double> xc_, yc_;                // local cell centres for the bounding box search
    double delta=0.0;                       // half width of the layer
    double rmap_=-1.0;                      // radius of the cell map (delta; link mode: at least the longest link)
    
    // the links: sides of the cell centres and nodes, mobilities, loads from the forcing impulse and the pressure
    // difference across the blocked links
    void link_ini(lexer*);
    void pseudonormals();
    int side_of(const Eigen::Vector3d&, int, double, double, double) const;
    int side_near(const Eigen::Vector3d&, const cellentry&) const;
    double sdist_of(const Eigen::Vector3d&, int, double, double, double) const;
    double sdist_near(const Eigen::Vector3d&, const cellentry&) const;
    int nearest(const Eigen::Vector3d&, const cellentry&, double&, double&, double&) const;
    bool beyond(const Eigen::Vector3d&, int, double, double, double) const;     // past a free edge
    bool beyond_near(const Eigen::Vector3d&, const cellentry&) const;
    vector<char> freeN_;                    // nodes on a free edge
    void link_mobility(lexer*, fdm_nhf*, ghostcell*, double);
    void link_loads(lexer*, fdm_nhf*, ghostcell*, slice&, const function<void(int,const double*,const Eigen::Vector3d&)>&);
    double *sideC_=nullptr;                 // side of the cell centres in the layer: +1 outside, -1 inside, 0 not set
    vector<signed char> sideN_;             // side of the nodes (FIJK) in the layer
    vector<int> sideCq_, sideNq_;           // indices set in this stage
    vector<Eigen::Vector3d> fimp_;          // per layer cell: force of the forcing on the membrane in this stage [N]
    vector<signed char> hC_, hN_;           // moving sharp membrane: sides of the last stage (hysteresis)
    vector<int> hCq_, hNq_;
    double hyst_=0.0;                       // hysteresis distance of a side change [m]
    void ckpt_sides(lexer*, const string &name, const ckpt_field&, bool restore);
    struct blockedlink {int i,j,k,dir,t; double w[3]; double s, g=0.0, a=1.0;};  // s: +1 when dir points out; g, a: sharp_weights
    vector<blockedlink> blocked_;           // links crossing the membrane in this stage
    
    // the coupling
    void sharp_weights(lexer*, fdm_nhf*, ghostcell*);
    void sharp_walls(lexer*, const vector<Eigen::Vector3d>&);
    void spread(vector<double>&, bool transposed) const;
    vector<Eigen::Vector3d> av_;            // vector area of the nodes, a third of their triangles
    vector<double> Aw_;                     // their wet area over the sum of the weights
    void sharp_loads(lexer*, fdm_nhf*, ghostcell*);
    void sharp_robin(lexer*, double);
    void seen(vector<Eigen::Vector3d> &v);  // the start of the iterations from the velocities of the structure
    vector<Eigen::Vector3d> vit_;           // iterate of the velocities the water sees, P v (smoothed: xdot_)
    vector<Eigen::Matrix3d> P_;             // projection of a node velocity on its normal
    vector<int> same_;                      // representative of the nodes that move together (empty: none)
    vector<double> nf_;                     // 3 per node, reaction on the membrane [N]
    Eigen::Vector3d lf_=Eigen::Vector3d::Zero();    // sum of the pressure forces on the blocked links [N] (sharp_loads)
    vector<Eigen::Matrix3d> Cr_;            // Robin matrix per node: local response of the layer fluid
    vector<Eigen::Matrix3d> Ms_;            // mobility sharp: mass of the water the mesh of the fluid does not resolve
};

#endif
