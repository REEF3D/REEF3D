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


#ifndef SEASTATE_MILDSLOPE_H_
#define SEASTATE_MILDSLOPE_H_

#include<complex>
#include<vector>

/*--------------------------------------------------------------------
REEF3D::SEASTATE - the waves around structures, islands and shoals for the
transfer function of the diffraction (A 718 4)

Linear waves of one frequency over a sloping bed, the mild-slope equation
(Berkhoff 1972) for the complex amplitude phi of the surface elevation,

  div(c cg grad phi) + k^2 c cg phi = 0 ,

with refraction, diffraction, shoaling and reflection together. Exact for
linear waves in front of and behind vertical walls in constant depth.
nx x ny square cells of the side dx, a five-point scheme, k^2 and c cg
taken so that the scheme carries a wave with its own length and energy flux
(mean over the directions), the incident waves with the length that the
scheme gives their direction: otherwise the scattered waves do not cancel
them in a shadow many wave lengths long. One factorisation per frequency
holds for all directions.

depth       still water depth [m] of the cells (i nx slowest), 0 or
            less: land
shape       the shoreline, optional: positive on water, its zero line between
            the centres of the cells cuts them (open part of the faces, water
            in the cell, length and normal of the shoreline). Without it the
            shoreline follows the faces of the cells, a staircase, with
            errors of the first order in dx that are large at a reflecting
            round or oblique shore
walls       closed faces between wet cells, e.g. the obstacle lines of the
            spectral model: bx[(nx+1)*ny] between i-1 and i, by[nx*(ny+1)]
            between j-1 and j; the reflection coefficient, -1: open
shore       the reflection of the shore, Kr = a xi^2/(b + xi^2) with
            xi = tan(beta)/sqrt(Hs/L0), L0 = 2 pi g/omega^2 (Seelig and
            Ahrens 1981), of every frequency; a rough natural shore a 0.6,
            b 6.6, from a slope of 1:2 over to a smooth wall at 1:1, a 1,
            b 5.5; tan(beta) the mean slope from the shore to the first cell
            with 1.5 Hs of water. Hs of the sea there, one value or per
            cell. Hs = 0: Kr = 1
            Hs per cell also sets the speed of the waves, k by Kirby and Dalrymple
            (1986) with the amplitude Hs/2: high waves are faster over a
            shoal, and it bundles them less. The energy flux stays linear
loss        the loss rate w of the energy [1/s] per cell, e.g. the breaking
            of the sea, and the coefficient Cb of the JONSWAP friction:
            i omega w phi on the left side
h0          the depth outside of the box, in which the incident plane waves
            of unit amplitude run. Eight cells around the box lead over to
            it, then an absorbing layer (PML) takes the scattered waves
low, high   the coast goes on beyond this side (low: y < 0): the profile of
            its last cells, a beach, a reef or a breakwater, without an end.
            Its waves are those of the one-dimensional equation with the
            phase of the incident waves along the side; the two-dimensional
            solution is the difference to them (background), that alone goes
            into the absorbing layer. Else what ends at the side ends in
            water of the depth h0 eight cells further on
solve       frequency f [Hz], directions th [rad] (propagation, ccw from
            the first axis): per direction and cell |phi|^2 and the energy
            flux over that of a wave with this energy (jx,jy); 0 on land
            Shallow water is not taken below the depth in which the grid
            holds four cells per wave length.

The matrix is complex symmetric; nested dissection, multifrontal LDL^T
without pivoting, one step of iterative refinement. residual: the largest
relative residual of the last solve.
No lexer or MPI dependency (unit test Regression/unit/seastate_mildslope_test.cpp).
--------------------------------------------------------------------*/

class seastate_mildslope
{
public:
    typedef std::complex<double> cplx;

    seastate_mildslope(int nx, int ny, double dx, const std::vector<double> &depth, double h0,
                       const std::vector<double> &shape = std::vector<double>(), bool low = false, bool high = false);

    void walls(const std::vector<float> &bx, const std::vector<float> &by);
    void shore(double Hs) {hshore = Hs; Hsea.clear(); Asea.clear();}
    void shore(const std::vector<float> &Hs);
    void loss(const std::vector<float> &w, double Cb);

    // K2, jx, jy: [direction][cell of the box]
    void solve(double f, const std::vector<double> &th, std::vector<std::vector<float>> &K2,
               std::vector<std::vector<float>> &jx, std::vector<std::vector<float>> &jy);

    double residual = 0.0;
    double seconds = 0.0;
    long unknowns = 0;

private:
    struct front
    {
        int c0 = -1, c1 = -1;
        std::vector<int> S, B;      // eliminated here, its neighbours above
        std::vector<cplx> L;        // (|S|+|B|) x |S|, unit lower part, the inverse diagonal on the diagonal
    };

    void shoreline(const std::vector<double> &shape);
    int dissect(int i0, int i1, int j0, int j1);
    void factor(int n, std::vector<cplx> &U);
    void substitute(std::vector<cplx> &b, int nrhs) const;
    void apply(const std::vector<cplx> &x, std::vector<cplx> &y, int nrhs) const;
    double outside(int i, int j) const;     // cells outside of the box, but not beyond a side where the coast goes on
    std::vector<cplx> profile(int j, int nrhs, const std::vector<cplx> &b, const std::vector<cplx> &e) const;

    int nx, ny, m, ramp, pml, Nx, Ny;
    bool low = false, high = false;
    double dx, h0, hshore = 0.0;
    std::vector<double> H;          // with the layer around the box
    std::vector<float> Hsea, Asea;  // Hs of the sea and the amplitude for the speed of the waves, with the layer
    std::vector<float> W;           // loss rate of the energy, with the layer
    double cfr = 0.0;
    std::vector<float> wx, wy;      // closed faces, with the layer
    std::vector<char> wet;
    bool cut = false;
    std::vector<float> vol, ofx, ofy;   // the water in the cells, the open part of the faces

    // the matrix: diagonal, coupling to i+1 and to j+1
    std::vector<cplx> D, Ax, Ay;
    std::vector<front> tree;
    int root = -1;
};

#endif
