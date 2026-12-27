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
// REEF3D::CORAL: hydrodynamic database of linear potential flow for N bodies (6N modes, and M generalized modes after them):
// hydrostatic restoring C, added mass A(w), radiation damping B(w), infinite-frequency added mass,
// wave excitation X(w, beta) per unit wave amplitude, about one reference point per body, in the
// global frame at equilibrium, time convention exp(i w t) (F = Re{a X exp(i (w t + phase))}).
//
// Sources: CORAL's own text format (read/write, below), WAMIT output (.1, .3, .hst), and later the
// CORAL panel solver and REEF3D forced-oscillation runs.
//
// CORAL format (tokens separated by white space, # starts a comment):
//   coral_hydro_db 1
//   rho <rho>  g <g>  depth <d>                       (d <= 0: infinite depth)
//   bodies <N>
//   body <i> name <name> ref <x y z> [volume <V>] [cob <x y z>]      (i = 1..N)
//   [modes <M>]                                        (generalized modes: the matrices are (6N + M) x (6N + M))
//   [mode <j> name <name> body <i> [frequency <Hz>] [mass <modal mass>]]     (j = 1..M)
//   hydrostatics <6N x 6N>
//   frequencies <n> <w_1 .. w_n>                       (rad/s, ascending)
//   headings <m> <beta_1 .. beta_m>                    (degrees, ascending)
//   [added_mass_inf <6N x 6N>]
//   frequency <k>  added_mass <6N x 6N>  damping <6N x 6N>
//                  excitation <j> <6N pairs re im>  (one per heading)       (k = 1..n)
//                  [drift <j> <6N values>]           (mean drift force per unit wave amplitude squared, one per heading)
// Interpolation in w is linear; outside the frequency range A is kept at the end values and B and X
// are zero.

#ifndef CORAL_HYDRO_DB_H_
#define CORAL_HYDRO_DB_H_

#include"coral/core/coral_types.h"
#include<string>
#include<stdexcept>
#include<vector>

namespace coral
{
    using VecXc = Eigen::VectorXcd;

    class hydro_db
    {
    public:
        struct body_info
        {
            std::string name;
            Vec3 ref = Vec3::Zero();     // reference point of the coefficients (global, equilibrium)
            double volume = -1.0;        // displaced volume; < 0: unknown (buoyancy = weight)
            Vec3 cob = Vec3::Zero();     // centre of buoyancy (global, equilibrium)
            bool has_cob = false;        // cob known (panel solver, CORAL format); else buoyancy at the reference point
        };

        int nbody() const {return (int)body.size();}
        int ndof() const {return 6*nbody() + nmode();}
        int nmode() const {return (int)mode.size();}
        int nfreq() const {return (int)w.size();}
        int nheading() const {return (int)beta.size();}

        // set up empty arrays for N bodies, n frequencies, m headings, and nm generalized modes
        void resize(int N, int n, int m, int nm=0);

        MatX added_mass(double omega) const;
        MatX damping(double omega) const;
        // heading [rad]; linear in frequency and heading with the incident wave's phase at each body's reference point
        // taken out (ref_phase) and put back at (omega, heading): a body away from the origin (a farm) keeps its phase
        VecXc excitation(double omega, double heading) const;
        // the incident wave's phase at body b's reference point, exp(-i k (x cos heading + y sin heading)) (exp(i w t),
        // k from the database's depth and g; forward speed: k of the wave's own frequency omega0(omega, heading)): the
        // excitation of the body turns with it, the QTF with ref_phase(w1, b1) conj ref_phase(w2, b2) (difference) or
        // ref_phase(w1, b1) ref_phase(w2, b2) (sum)
        std::complex<double> ref_phase(int b, double omega, double heading) const;
        // the wave's own frequency of the encounter frequency we at heading [rad] (we itself without speed): we = w0 - k(w0)
        // U cos(heading) at the database's depth (wave_field::own_frequency); for cos(heading) > 0 the longest of the waves, NaN
        // above their largest encounter frequency (deep water: g/(4 U cos), tau = 1/4)
        double omega0(double we, double heading) const;
        VecX drift(double omega, double heading) const;         // zero without drift coefficients
        // the difference-frequency QTF at (w1, w2), heading [rad]: F(t) = Re sum_ij A_i conj(A_j) T(w_i, w_j)
        // exp(i (w_i - w_j) t) (WAMIT's convention, A_i = a_i exp(i phase_i)); bilinear on the frequency grid, zero outside,
        // Hermitian (T(w2, w1) = conj T(w1, w2))
        VecXc qtf(double w1, double w2, double heading) const {return qtf(w1, w2, heading, heading);}
        // waves from two headings (b1 with w1, b2 with w2; nearest headings of the database, the incident waves' phase at
        // each body's reference point taken out on the grid and put back at (w1, b1), (w2, b2), as the excitation)
        VecXc qtf(double w1, double w2, double b1, double b2) const;
        // the entry (k, l) for the headings (j1, j2); the non-const access creates a missing heading pair (not thread-safe:
        // resize_qtf first for parallel writes), the const access gives zero for it
        VecXc &qtf_at(int k, int l, int j1, int j2) {return Q.at(k, l, j1, j2);}
        const VecXc &qtf_at(int k, int l, int j1, int j2) const {return Q.at(k, l, j1, j2);}
        VecXc &qtf_at(int k, int l, int j) {return qtf_at(k, l, j, j);}
        const VecXc &qtf_at(int k, int l, int j) const {return qtf_at(k, l, j, j);}
        void resize_qtf();                 // all heading pairs (zero)
        void clear_qtf(int band = -1);     // none yet: heading pairs added by writing them (qtf_at); band >= 0: only the
                                           // frequency pairs |k - l| <= band are stored
        // the sum-frequency QTF: F(t) = Re sum_ij A_i A_j T+(w_i, w_j) exp(i (w_i + w_j) t) (WAMIT's convention),
        // T+(l, k, j2, j1) = T+(k, l, j1, j2); bilinear on the frequency grid, zero outside
        VecXc qtf_sum(double w1, double w2, double b1, double b2) const;
        VecXc &qtfs_at(int k, int l, int j1, int j2) {return Qs.at(k, l, j1, j2);}
        const VecXc &qtfs_at(int k, int l, int j1, int j2) const {return Qs.at(k, l, j1, j2);}
        void resize_qtf_sum();
        void clear_qtf_sum();

        void read(const std::string &file);
        void write(const std::string &file) const;

        // the database moved: its frame turned by psi [rad] about z and moved by at (global = R(psi) x + at), e.g. one
        // hull's database at every berth. Reference points and centres of buoyancy moved; A, B, C, A_inf turned
        // (T M T^T, T = diag(R, R) per body); X, D and the QTFs turned (the heading of the waves relative to the hull is
        // beta - psi: the headings shift by psi, wrapped to [-180, 180) deg and sorted again) and given the incident
        // waves' phase at the new place, exp(-i k (at_x cos beta + at_y sin beta)) (QTF: of both waves)
        hydro_db placed(const Vec3 &at, double psi) const;

        // WAMIT output root.1, root.3 (optional), root.hst (optional), root.12d (optional: the difference-frequency QTF
        // for the pairs of headings, its diagonal the mean drift), root.12s (optional: the sum-frequency QTF), nondimensional with the length ulen; periods in the first
        // column (PER = 0: infinite frequency, PER < 0: zero frequency)
        void read_wamit(const std::string &root, int N, double ulen, double rho, double g, double depth=-1.0);

        // consistency of the sizes (throws)
        void check() const;

        double rho = 1025.0;
        double g = 9.81;
        double depth = -1.0;
        std::vector<body_info> body;
        // generalized (flexible) modes after the 6 per body (panel solver, coral_panel_modes.h): rows and columns
        // 6 nbody + j of C, A, B, A_inf and X; each on the surface of one body (the incident wave's phase at that body's
        // reference point); frequency [Hz] and modal mass of the dry mode where known (0: not)
        struct mode_info
        {
            std::string name;
            int body = 0;
            double frequency = 0.0, mass = 0.0;
        };
        std::vector<mode_info> mode;
        MatX C;                          // hydrostatic restoring
        std::vector<double> w;           // rad/s, ascending
        std::vector<double> beta;        // rad
        std::vector<MatX> A, B;          // per frequency
        MatX Ainf;
        bool has_ainf = false;
        // forward speed (a ship's seakeeping database, coral_panel_rankine): the frequencies are encounter frequencies of a
        // body advancing at speed along +x through waves of the headings (180 deg: head waves); the radiation force
        // -A_inf xi'' - B_inf xi' - C_speed xi - int K (B - B_inf) xi', T(w) -> w^2 A_inf + i w B_inf - C_speed for large w
        double speed = 0.0;
        MatX Binf, Cspeed;               // empty without forward speed
        bool has_speed() const {return speed > 0.0;}
        std::vector<std::vector<VecXc>> X;    // [frequency][heading]
        // mean drift forces per unit wave amplitude squared [frequency][heading] (the diagonal of the difference-frequency
        // QTF), global frame at the reference points
        std::vector<std::vector<VecX>> D;
        bool has_drift = false;
        // a QTF stored per heading pair (j1, j2) that has values: n x n entries (k n + l) each, or with band >= 0 only
        // the frequency pairs |k - l| <= band (n (2 band + 1) entries; the others zero); a WAMIT database with many
        // headings of .3 and a QTF for one heading keeps only that pair
        struct qtf_store
        {
            int n = 0, m = 0, band = -1;
            std::vector<int> pair;                     // m x m: the block of the heading pair, -1 none
            std::vector<std::vector<VecXc>> blk;
            VecXc zero;
            void reset(int n_, int m_, int nd, int band_ = -1)
            {
                n = n_; m = m_; band = (band_ >= 0 && band_ < n_ - 1) ? band_ : -1;
                pair.assign((size_t)m*m, -1); blk.clear(); zero = VecXc::Zero(nd);
            }
            size_t len() const {return band < 0 ? (size_t)n*n : (size_t)n*(2*band + 1);}
            // the entry's index in a block, -1 outside the band
            long idx(int k, int l) const
            {
                if(band < 0) return (long)k*n + l;
                return std::abs(k - l) > band ? -1 : (long)k*(2*band + 1) + (l - k + band);
            }
            void add(int p) {pair[p] = (int)blk.size(); blk.emplace_back(len(), zero);}
            void all() {for(int p = 0; p < m*m; ++p) if(pair[p] < 0) add(p);}
            bool has(int j1, int j2) const {return !pair.empty() && pair[j1*m + j2] >= 0;}
            VecXc &at(int k, int l, int j1, int j2)
            {
                const int p = j1*m + j2;
                const long i = idx(k, l);
                if(i < 0) throw std::runtime_error("coral::hydro_db: QTF entry outside the stored frequency band");
                if(pair[p] < 0) add(p);
                return blk[pair[p]][(size_t)i];
            }
            const VecXc &at(int k, int l, int j1, int j2) const
            {
                const int p = j1*m + j2;
                const long i = idx(k, l);
                return (pair[p] < 0 || i < 0) ? zero : blk[pair[p]][(size_t)i];
            }
        };
        // the difference-frequency QTF for the frequency pairs (w_k, w_l) and the headings (j1, j2) of the two waves,
        // WAMIT's convention (see qtf), T(l, k, j2, j1) = conj T(k, l, j1, j2); has_qtf false: none
        qtf_store Q;
        bool has_qtf = false;
        // the sum-frequency QTF, the same layout (has_qtf_sum false: none)
        qtf_store Qs;
        bool has_qtf_sum = false;
    };
}

#endif
