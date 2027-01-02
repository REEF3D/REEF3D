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

#ifndef PJM_CORR_DEVICE_H_
#define PJM_CORR_DEVICE_H_

#include"increment.h"
#include"cfd_device.h"
#include<vector>
#include<string>
#include<functional>

class lexer;
class fdm;
class ghostcell;
class field;
class density;
class reefmg_device;
class idiff2_FS_device;
struct cfd_host_par;

using namespace std;

// The projection of pjm_corr on a device (N 60 1 Metal, 2 the reference device; 3, the reference device
// in double, only with REEF3D_CFD_DEVICE_PROJECTION=1: the solve is in single precision on every device):
//
//   rows()   the velocities with their ghost cells, the level set and the pressure go out; the kernel
//            cfk_prow writes the row of poisson_pcorr and the right-hand side -div(u*)/(alpha dt) of
//            every cell straight into level 0 of a REEFMG device hierarchy (reefmg_device.h). The
//            density of the faces is worked out from the level set in the kernel (density_f::roface):
//            no face densities and no matrix are made on the host
//   solve()  the coarse levels and factorisations, BiCGStab in single precision with its scalars and
//            its stop on the device, preconditioned by one V-cycle (reefmg_device::krylov_gpu); the
//            kernel cfk_pvel adds the correction to the pressure and corrects the velocities; the
//            three velocities and the pressure come back
//
// Level 0 of the hierarchy and the bytes of the two kernels lie in the fixed block of the device of the
// rank (cfd_device::fixed), which both devices work on without a copy.
//
// What the host still does around it (pjm_corr::start): the ghost cells of the velocities before, the
// reference of the pressure (B 30) and its ghost cells after.
//
// The boundary conditions of the correction are two bytes per cell, made on the host from the flags as
// poisson_pcorr sets them (bc_noflux_mask: zero normal gradient at walls, inflow and wave generation; the
// correction 0 outside every other face; one face of a closed domain pinned) and made again when the flags
// change. An outflow with a fixed pressure (B 77 1, 3, 4, 10; outflow_pressure.h): the value of the correction
// beyond the face is outflow_pressure() - p, worked out on the host for the cells next to the outflow and sent;
// the kernel cfk_pout adds it to their right-hand sides.
//
// The single phase (F 41 1, F 81 1; pic_gfm.h): p = 0 at the free surface in the rows and in the corrections (pgr 3 of the
// kernels), the cells in the air are not active, no level of the pressure is set.
//
// Floating bodies (X 10 1): the share of a face the direct forcing took to the velocity of the body is not corrected
// (X 49 1, forcing_share.h). The faces with such a share are a few next to and in the body: the host changes their rows on
// level 0 after the kernel (share_rows, as poisson_pcorr), and takes their velocity back by that share after the
// correction (share_velocities, as pjm_corr::ucorr).
//
// Closed solids and bed (D 32 1, 2; the open fractions of D 1 2): the host makes the open fraction of every face
// (solid_closed.h) when the solids change and sends it, 0 a closed face. The kernels take it in the couplings and the
// divergence, and set the velocity of a closed face to 0 (dapp 1). A region the solids close off, without a fixed pressure or a
// free surface, gets its level in one cell (pins, as poisson_regions.h).
//
// The solve is one V-cycle per iteration with the residual minimised (reefmg_device::set_method), on levels down to one
// column whose coarse rows keep the distance of a fixed pressure (set_sides); where it does not get on,
// BiCGStab from the start. REEF3D_CFD_DEVICE_PSOLVE=0: BiCGStab on the levels of REEFMG, as on the CPU.
//
// The solve stops at the residual reduction N 44, but not below 1e-6: single precision does not reach the
// 1e-8 of the CPU solve (REEF3D_CFD_DEVICE_PTOL sets another value).
//
// Not covered, the projection of the host runs (use() and masks() print the reason once): more than one
// rank, 2D, the mesh refinement, periodic sides, another density than the two-phase one of the level set,
// compressible air (W 30, W 32), the closed air pockets F 41 2, the single phase with floating bodies, X 49 2, a
// porous medium, patch outlets, CPM coupling, the three-phase slide.
// REEF3D_CFD_DEVICE_PROJECTION=0: the projection of the host.
// REEF3D_CFD_DEVICE_PCHECK=1: the host makes its matrix and right-hand side as well, and the largest
// differences to the rows of the kernel are printed at the steps of P 12.
class pjm_corr_device final : public increment
{
public:
    explicit pjm_corr_device(lexer*);
    ~pjm_corr_device();

    // N 60 asks for the device and the run is one the kernels cover; if not, the reason once on rank 0
    static bool use(lexer*, density*);

    // false: nothing of the host is changed and the projection of the host runs, from now on
    bool rows(lexer*, fdm*, ghostcell*, field &u, field &v, field &w, double alpha);
    bool solve(lexer*, fdm*, ghostcell*, field &u, field &v, field &w, double alpha, int &iter, double &relres);

    // the solve of the volume correction of PIC (pic_f_volume.cpp) with the levels of the projection; false: nothing is
    // changed, the host solves (REEF3D_CFD_DEVICE_PICVOL=0: always)
    static bool volume(lexer*, fdm*, field &q, double tol);
    static bool takes_volume(lexer*);
    // where the level set the projection of this step sent is on the device r of the rank (from its start), -1: nowhere
    static long phi_at(lexer*, const cfd_device *r);

    // The added mass of a floating body (X 14 11, sixdof_obj_cfd::added_mass_cfd) with the rows the projection of this
    // step left on level 0: M P = -div(share x unit velocity), from the pressure of the last solve of the degree of freedom
    // qn. unit(x,y,z,c): the unit velocity. P: the solution in the cells around the body, with ghost cells where these
    // reach the sides. The iterations; -1: failed. takes_unit: is the projection of this step the one of the device
    typedef std::function<double(double,double,double,int)> unit_vel;
    static bool takes_unit(lexer*);
    // (own: the shares of the faces of this body, u, v, w, with several bodies; nullptr: those of the projection)
    static int unit_solve(lexer*, fdm*, ghostcell*, int qn, const unit_vel&, field &P, field *const *own=nullptr);

    // REEF3D_CFD_DEVICE_PCHECK=1: a->M and a->rhsvec of the host against level 0
    // rows() takes the velocities where the diffusion holds them on the device (not with the check)
    bool takes_held() const {return !failed && !chk;}
    bool check() const {return chk;}
    void compare(lexer*, fdm*);

private:
    bool build(lexer*, fdm*);
    bool masks(lexer*, fdm*);
    void par(lexer*, cfd_host_par&, double alpha) const;
    void off(lexer*, const char *why);
    int krylov(lexer*, double tol, int &bt, double &rel);
    bool volume_solve(lexer*, fdm*, field&, double tol);

    // X 49: the faces with a share of the direct forcing and their open shares
    std::vector<int> scell[3];
    std::vector<double> sopen[3], sold, snew;
    void shares(lexer*, fdm*);
    void share_rows(lexer*, fdm*);
    void share_velocities(bool after);

    // D 32, D 1 2: the open fraction of the faces on the device, the closed regions without a fixed pressure
    void fractions(lexer*, fdm*);
    void pins(lexer*, fdm*);
    bool walls = false, wallsnew = true;
    long oAP[3]={};
    unsigned long long apsum = 0;
    std::vector<double> bedn;
    std::vector<std::vector<long> > region;   // the cells of these regions, in the order of the kernels
    std::vector<size_t> dry;                  // the single phase: a cell of the region that was in the air
    int npin = 0, npinsaid = 0;

    int unit_run(lexer*, fdm*, int qn, const unit_vel&, field &P, field *const *own);
    std::vector<float> ukeep[6];          // the pressures of the last unit solves on level 0
    int ubatch[6] = {4,4,4,4,4,4}, ubox[6] = {0,0,0,0,0,0};
    int ubicg[6] = {2,2,2,2,2,2}, ustall[6] = {0,0,0,0,0,0};
    long uiter = 0;
    long solved = -1;                     // the step whose rows are on level 0

    static pjm_corr_device *self;
    long phicount = -1;
    std::vector<double> volrhs;
    int vbatch = 1;

    idiff2_FS_device *hd = nullptr;       // the velocities of this projection are held by the diffusion
    bool abs = false;                     // the kernels run on the device of the rank, offsets from its start
    cfd_device *dev = nullptr;
    reefmg_device *rmg = nullptr;
    unsigned char *fx = nullptr;          // the fixed block: level 0, then the bytes of the kernels
    bool failed = false;
    bool chk = false;
    long ncell = 0, nbox = 0;

    long oU=0, oV=0, oW=0, oPHI=0, oPR=0;
    long oN[3]={}, oP[3]={}, oS[3]={};
    long bM = 0;                          // the bytes of the kernels in the fixed block
    long bO = 0, oOV = 0, capo = 0;       // the outflow faces with a fixed pressure: their cells, the values
    std::vector<int> outg;                // the pressure beyond them
    std::vector<int> outc;                // (i, j, k) of these cells
    std::vector<double> outv;

    int nlev = 0;
    long rsk=0, rsi=0, rhh=0;
    long rP=0, rD=0, rF=0, rU=0, rA=0;
    double ptol = 1.0e-6;
    int sweeps = 2;
    bool minres = true;                   // REEF3D_CFD_DEVICE_PSOLVE
    int sides = 0;                        // the sides with a fixed correction beyond the domain (set_sides)
    bool sidesnew = false;
    bool noopen = false;                  // no face with a fixed correction: the single phase needs a free surface
    int batch = 2;
    enum {PMAXIT=50};                     // at most so many iterations of a solve (and N 46)

    // the flags the bytes were made from, the cells of the four loops (for reading back)
    std::vector<int> sf[4];
    long sfgen = -1;                    // cfd_flags_same
    long lPHI = 0, lPR = 0;             // where the kernels read the level set and the pressure
    std::vector<unsigned char> in[4];

    // REEF3D_CFD_DEVICE_TIME=1
    double tput=0.0, trow=0.0, tsol=0.0, tvel=0.0, tget=0.0, tmask=0.0, gpu0=0.0, rgpu0=0.0;
    long nstep=0, niter=0, nbicg=0;
    double worst=0.0;
    double t0=0.0;
};

#endif
