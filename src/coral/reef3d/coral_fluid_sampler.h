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
// REEF3D::CORAL inside REEF3D: sampling of the resolved fluid at points for CORAL's sampled wave
// kinematics (fluid_kinematics in coral.txt; coral/hydro/coral_sampled_kinematics.h).
// Each rank fills the points that lie in its own cells (columns of level 0), the caller sums over the
// ranks. Per point (REEF3D frame): u, v, w, z of the free surface, 1 if the point was sampled (0
// elsewhere), z of the bed, 1 if the fluid flags breaking in the point's column (FNPF's breaking model, A 350;
// 0 elsewhere), the velocity potential and 1 if the fluid has one (FNPF: Fi, for the dynamic pressure in CORAL; 0 for
// NHFLOW and SFLOW). Above the free surface the velocity and the potential of the surface are taken, below the bed zero.

#ifndef CORAL_FLUID_SAMPLER_H_
#define CORAL_FLUID_SAMPLER_H_

#include<functional>
#include<vector>
#include<Eigen/Dense>

class lexer;
class fdm2D;
class fdm_fnpf;
class fdm_nhf;
class fdm;
class ghostcell;

class coral_fluid_sampler
{
public:
    virtual ~coral_fluid_sampler() = default;
    // xyz: 3 per point; out: nval per point (u, v, w, surface z, sampled, bed z, breaking, potential, has a
    // potential), filled for the own points only
    static constexpr int nval = 9;
    virtual void sample(const std::vector<double> &xyz, std::vector<double> &out) = 0;
    virtual const char* name() const = 0;
};

// the samples of all ranks at the points: velocity, surface height, inside (0 no, 1 yes, 2 breaking there), bed height
// (NaN outside of the fluid), velocity potential (empty: the fluid has none); the same on all ranks. Returns how many
// points lie in the fluid domain
struct coral_fluid_sample
{
    std::vector<Eigen::Vector3d> u;
    std::vector<double> eta, bed, phi;
    std::vector<int> in;
};
int coral_sample_fluid(coral_fluid_sampler&, ghostcell*, const std::vector<Eigen::Vector3d> &points, coral_fluid_sample&);

// FNPF: velocities of the sigma grid (U, V, W of the last velcalc), free surface WL + bed, breaking flag, potential Fi
// (sample() is collective: it first exchanges the heights of the sigma nodes ZSN, which fnpf_sigma_update sets in the
// interior columns only, so that the interpolation next to a subdomain boundary reads the ghost columns at the present
// free surface, not at the still water level).  With mesh refinement (G 1; amr: the fnpf_amr of the run) a point reads
// the finest patch that holds it two cells inside its interior, on the rank of that patch, else level 0 (amr_points,
// as the probes P 65); the patches have their own U, V, W, WL, bed and Fi from the end of the step (fnpf_amr::step_end).
// Before, the points inside a refined zone read level 0 (moored box, 0.04 m base + 1 level against the uniform 0.02 m
// grid: the drag of the Morison members on the box -23 % and +170 %, pitch +9 %).
class amr_column_lookup;

class coral_sampler_fnpf : public coral_fluid_sampler
{
public:
    coral_sampler_fnpf(lexer *p, fdm_fnpf *c, ghostcell *pgc, const amr_column_lookup *amr = nullptr)
        : p_(p), c_(c), pgc_(pgc), amr_(amr) {}
    void sample(const std::vector<double>&, std::vector<double>&) override;
    const char* name() const override {return "FNPF";}
private:
    lexer *p_;
    fdm_fnpf *c_;
    ghostcell *pgc_;
    const amr_column_lookup *amr_;
};

// NHFLOW: cell-centred velocities of the sigma grid, free surface WL + bed. fill: NHFLOW on a device (N 60) brings the
// cells around the points to the host first
class coral_sampler_nhflow : public coral_fluid_sampler
{
public:
    using filler = std::function<void(const std::vector<double> &xyz)>;
    coral_sampler_nhflow(lexer *p, fdm_nhf *d, filler fill = nullptr) : p_(p), d_(d), fill_(std::move(fill)) {}
    void sample(const std::vector<double>&, std::vector<double>&) override;
    const char* name() const override {return "NHFLOW";}
private:
    lexer *p_;
    fdm_nhf *d_;
    filler fill_;
};

// CFD: velocities of the staggered grid of level 0 (under a patch of the mesh refinement the restricted ones). The free
// surface over a point: the highest zero of the level set in its column, on all ranks of the column (collective); a
// column of water only: the top of the domain, of air only: the bed. Without a free surface (F 30 0): the top of the domain.
class coral_sampler_cfd : public coral_fluid_sampler
{
public:
    coral_sampler_cfd(lexer *p, fdm *a, ghostcell *pgc) : p_(p), a_(a), pgc_(pgc) {}
    void sample(const std::vector<double>&, std::vector<double>&) override;
    const char* name() const override {return "CFD";}
private:
    lexer *p_;
    fdm *a_;
    ghostcell *pgc_;
};

// SFLOW: the depth-averaged velocities of the cells (U, V, the same at every height, W = 0), free surface WL + bed. With
// mesh refinement or a multi-block grid (amr: the sflow_amr of the run) a point reads the finest grid that holds it, on a
// curvilinear grid the quadrilateral of cell centres around it. fill: SFLOW on a device (N 60) brings the cells around the
// points to the host first
class coral_sampler_sflow : public coral_fluid_sampler
{
public:
    using filler = std::function<void(const std::vector<double> &xyz)>;
    coral_sampler_sflow(lexer *p, fdm2D *b, const amr_column_lookup *amr = nullptr, filler fill = nullptr)
        : p_(p), b_(b), amr_(amr), fill_(std::move(fill)) {}
    void sample(const std::vector<double>&, std::vector<double>&) override;
    const char* name() const override {return "SFLOW";}
private:
    lexer *p_;
    fdm2D *b_;
    const amr_column_lookup *amr_;
    filler fill_;
};

#endif
