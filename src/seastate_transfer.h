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

#ifndef SEASTATE_TRANSFER_H_
#define SEASTATE_TRANSFER_H_

#include<fstream>
#include<functional>
#include<string>
#include<vector>

class seastate_grid;

/*--------------------------------------------------------------------
REEF3D::SEASTATE - diffraction from an FNPF transfer function (A 718 3,
file seastate-transfer.r3k)

One linear REEF3D::FNPF run (A 314 1) over a box of the domain, with one
component per pair of frequency band n and direction k, gives the complex
transfer function K(x,y;f_n,theta_k): the surface elevation of a wave of
unit amplitude from the offshore edge of the box. For a random sea with
the incident spectrum E_in(f,theta) (random phases)

  S(x,y;f) = int |K|^2 E_in(f,theta) dtheta

E_in is the spectrum SEASTATE computes at the reference points of the
file (the offshore edge of the box), brought to the depth h0 of the wave
generation of the FNPF run by the energy flux (E cg constant), the mean
over the points; of it the part that K covers (its band and its sector of
directions). The same part enters the box in a second solution of
SEASTATE, G (seastate_f::companion: the numerics, depth and obstacles of
the run, no source terms, no diffraction, no current): what SEASTATE
makes of the waves K stands for, which know no current either (A 718 4
does: then G has it too, see flow). They enter through the edges of the box
as the incident spectrum, at the sides and behind with the energy that K
has at the nearest point of the box where that is lower; in the shadow
(less than half of the incident energy) at most as the run has them
there, which does not know the waves diffracted into it. The waves
reflected to an edge, which K contains, do not enter. With E_K = sum_nk |K_nk|^2 E_in dtheta
the spectrum E of SEASTATE becomes in a cell of the box, per frequency l,

  E_new(l) = E_K(l) min(1, E(l)/G(l)) + max(E(l) - G(l), 0)

- waves of SEASTATE beyond G stay (other directions and frequencies,
  wind sea, incident waves that are higher than their mean at this part
  of the edge), also what the current of the run adds to the waves, by
  refraction towards a rip current or shoaling against it;
- where E is lower than G (breaking, friction, ice, lower incident
  waves) E_K is lower by the same factor. In a deep shadow neither E nor
  G has the diffracted waves, which came past the lit cells around it:
  the factor is (E + e R)/(G + e), e 5 % of the incident energy, R the
  factor of the surroundings (loss_...): the same expression with the
  means over squares of the box, from the whole box (R = 1 above it) by
  halves down to 1/64 of its longer side, linear between their centres.
  In lit cells R does not matter, in the shadow the factor is that of
  the nearest lit water at a like distance;
- E = G: E_K alone.

The energy of a component goes to its local direction of propagation (the
energy flux of K, in the file). With depth-induced breaking (A 740 1)
E_new is limited to Hs <= gamma d (A 741): a linear K does not know
breaking. The weight w of the file (1 inside the box, falling to 0 at its
edges, 0 on land) leads over to the spectrum around the box (E, or with
the corrected waves carried on: seastate_f::wake).

The spectra of the solver are not changed: the correction acts on the
wave parameters and spectra that SEASTATE gives out (seastate_f::
transfer).

File (little endian), written by tools/fnpf_transfer.py:

  char[4] "R3KT", int32 version (1)
  int32   nx ny nf nd nref
  float64 x0 y0 dx dy alpha     point (0,0) in the model frame, spacing,
                                direction of the first axis [rad]
  float64 f0 df                 centre of the first band, width [Hz]
  float64 th0 dth               first direction, step [rad], model frame,
                                propagation, ccw from +x
  float64 h0                    depth of the generation zone of the FNPF run
                                [m]: the incident wave of K (0: the depth of
                                the reference points)
  float64 x y                   nref reference points, model frame
  float32 per point (first index slowest): w, nf*nd |K|^2, nf*nd local
          directions [rad], model frame (n slowest)
Version 2 (Phase 49):
  after h0  float64 zlev    the still water level of the FNPF run [m], model
                            frame
            float64 hsmax   the largest Hs at the reference points for which
                            a linear K is taken as valid [m], 0: no limit
  float32 per point: w, water depth [m], nf*nd |K|^2, nf*nd jx, nf*nd jy
          (n slowest): the energy flux of the component over the flux of a
          wave with its energy, model frame, |j| <= 1

|j| = 1 is one wave, |j| < 1 more than one: in front of a wall or a steep coast
K holds the wave and its reflection, next to the shadow of a breakwater the
wave and the diffracted one. With d0 the incident direction of the component
its energy is split in two waves, a in d0 and 1-a in another direction d1, with
the energy and the energy flux of K:

  a d0 + (1-a) d1 = j ,  |d1| = 1   ->   a = (1-|j|^2)/(2 (1 - j.d0))

(a = 0 for one wave, whatever its direction). With a compact sector (A 717) and
in version 1 all of it goes to the direction of j.

Several water levels: a file per level with the same points, bands and
directions; blend makes the transfer function of a level between two of them,
|K|^2 and the energy flux linear in the level.

  open        header and size of the file
  map         K on the cells of a rank: the mean over the points of the
              file in a cell (4 or more), else bilinear at its centre;
              for the cells next to the box (ring) K at the nearest point
              of its edge
  incident    the spectrum at the reference points, energy E_in(l,m)
              [m^2 s/rad^2]; covered: the part of it that K covers
  waves       the action density sum_nk |K_nk|^2 E_in of a cell
  loss_start  the squares over the box, X0..X1, Y0..Y1 of its cells
  loss_add    a cell of the rank into the squares
  loss_finish the factor R of all cells from the squares, their sums over
              the ranks in loss_sum. Without these three R = 1
  merge       the action density of a cell with the correction

No lexer or MPI dependency (unit test Regression/unit/seastate_transfer_test.cpp).
--------------------------------------------------------------------*/

class seastate_transfer
{
public:
    bool open(const std::string &name, std::string &err);

    // cells i = 0..ni-1, j = 0..nj-1 with the faces xf (ni+1), yf (nj+1); use(i,j): the cell takes part; ring(i,j): a
    // cell outside the box that gets K of its edge. Returns false when the file cannot be read
    bool map(const std::vector<double> &xf, const std::vector<double> &yf, const std::function<bool(int,int)> &use,
             const std::function<bool(int,int)> &ring, std::string &err);

    // Phase 49: the same points, bands and directions
    bool same(const seastate_transfer &o) const;
    // the transfer function of the level (1-a) A + a B, both mapped on the same cells; a cell that has K at one of the
    // levels only (dry at the lower one) takes that one, with its share of the weight
    void blend(const seastate_transfer &A, const seastate_transfer &B, double a);
    // the depth of the FNPF run in the cell [m], negative: not known (version 1, no K)
    double depth(int i, int j) const {const long s = slot(i,j); return (s>=0 && ver>1 && wc[size_t(s)]>0.0f) ? double(dK[size_t(s)]) : -1.0;}

    // A 718 4, K of waves on a current (absolute frequencies): that of the reference points, U, V per cell of map (i slowest) and
    // its depth. The bins of SEASTATE are intrinsic frequencies: incident takes the absolute one of each, and the waves of K come
    // into the bins of the intrinsic one that they have in the cell
    void flow(double U0, double V0, const std::vector<float> &U, const std::vector<float> &V, const std::vector<float> &d);
    bool flows() const {return !Uc.empty();}

    void incident(const seastate_grid &g, const std::vector<double> &Ein);
    // Phase 50: the incident spectrum of another object of the same file (the patches of the mesh refinement)
    void incident(const seastate_transfer &o) {pl = o.pl; covered = o.covered; ecov = o.ecov; share = o.share; mk = o.mk; mt = o.mt;}

    bool covers(int i, int j) const {const long s = slot(i,j); return s>=0 && wc[size_t(s)]>0.0f;}
    // its share in the spectrum given out
    double weight(int i, int j) const {const long s = slot(i,j); return s>=0 ? double(wc[size_t(s)]) : 0.0;}
    // the correction alone, no share of the spectrum around the box (the weight of the file is 1)
    bool whole(int i, int j) const {const long s = slot(i,j); return s>=0 && wc[size_t(s)]>0.999f;}

    // the point lies between the first and the last point of the file
    bool inside(double X, double Y) const;
    // the point lies offshore of the box (before its first row)
    bool offshore(double X, double Y) const;
    // the point lies in the box or within d of it [m]
    bool near(double X, double Y, double d) const;

    // the waves of K in a cell of the box or of its ring; false where the file has none (land)
    bool waves(const seastate_grid &g, int i, int j, std::vector<float> &out) const;

    // the loss of the surroundings: E and G of the cells (without the halo) into the squares; loss_sum is to be summed over
    // the ranks between loss_add and loss_finish
    void loss_start(const seastate_grid &g, double X0, double Y0, double X1, double Y1);
    void loss_add(const seastate_grid &g, int i, int j, double area, const float *N, const float *G);
    void loss_finish(const seastate_grid &g);
    std::vector<double> loss_sum;       // per square: area, then per frequency min(E,G) and G times the area

    // N: the action density of SEASTATE in the cell, G: that of the waves K stands for; out: with the correction;
    // hlim: the largest Hs (0: no limit); Nout: the spectrum around the box, to which the weight of the file leads over
    void merge(const seastate_grid &g, int i, int j, const float *N, const float *G, const float *Nout, double hlim, std::vector<float> &out) const;

    int cells() const {return int(wc.size());}
    const std::string &name() const {return fname;}
    double megabytes() const {return double(K2.size()+Ct.size()+St.size())*4.0/1048576.0;}

    int ver = 1, nx = 0, ny = 0, nf = 0, nd = 0;
    double zlev = 0.0, hsmax = 0.0;     // version 2
    double x0 = 0.0, y0 = 0.0, dx = 0.0, dy = 0.0, alpha = 0.0, f0 = 0.0, df = 0.0, th0 = 0.0, dth = 0.0, h0 = 0.0;
    std::vector<double> xref, yref;
    std::vector<double> ecov;           // ... its sum over the directions per frequency [m^2 s/rad]
    std::vector<double> share;          // ... over the energy of the frequency
    std::vector<double> covered;        // of the last incident(): the part of E_in that K covers, E(l,m) [m^2 s/rad^2]

    // of the last incident(): the energy K covers and the whole energy [m^2]
    double mk = 0.0, mt = 0.0;

private:
    long slot(int i, int j) const {return (i<0 || j<0 || i>=ni || j>=nj) ? -1 : cell[size_t(i)*nj+j];}

    // the energy of frequency l of the waves of K, times f, into the bins o of that frequency
    void deposit(const seastate_grid &g, long s, int l, double f, float *o) const;

    std::string fname;
    std::streamoff data = 0;
    int ni = 0, nj = 0;
    std::vector<long> cell;             // cell -> slot, -1: not in the box
    std::vector<float> wc;              // weight of the slot
    std::vector<double> xc, yc;         // centre of its cell
    std::vector<float> dK;              // depth of the FNPF run (version 2)
    std::vector<float> K2, Ct, St;      // nf*nd per slot: |K|^2, the energy flux over that of one wave (version 1: the unit vector)

    double lx = 0.0, ly = 0.0, ls = 0.0;    // the squares of the loss: corner, side of the finest
    int ln = 0;                         // ln*ln of them, a power of 2
    std::vector<float> lossr;           // R, nsig per slot

    // the same with a current, all frequencies at once: into the spectrum o
    void deposit(const seastate_grid &g, long s, std::vector<float> &o) const;
    double u0 = 0.0, v0 = 0.0;          // flow: the current of the reference points, that of the slots and their depth
    std::vector<float> Uc, Vc, Dc;

    struct part {int c; double e; double om = 0.0;};    // component and its energy density in sigma [m^2 s/rad]; the absolute frequency
    std::vector<std::vector<part>> pl;  // per frequency bin
};

#endif
