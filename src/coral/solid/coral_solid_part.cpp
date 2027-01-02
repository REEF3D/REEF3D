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
#include"coral/solid/coral_solid_part.h"
#include"coral/solid/coral_solid_mesh.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include<Eigen/Eigenvalues>
#include<Eigen/Sparse>
#include<algorithm>
#include<cmath>
#include<memory>
#include<random>
#include<stdexcept>

namespace coral
{

namespace
{
    const double xin[8] = {-1, 1, 1,-1,-1, 1, 1,-1}, eta[8] = {-1,-1, 1, 1,-1,-1, 1, 1}, zet[8] = {-1,-1,-1,-1, 1, 1, 1, 1};

    using Mat6 = Eigen::Matrix<double,6,6>;
    using Mat24 = Eigen::Matrix<double,24,24>;
    using MatB = Eigen::Matrix<double,6,24>;
    using MatA = Eigen::Matrix<double,6,9>;

    Mat6 elasticity(double E, double nu)
    {
        const double la = E*nu/((1.0 + nu)*(1.0 - 2.0*nu)), mu = 0.5*E/(1.0 + nu);
        Mat6 D = Mat6::Zero();
        D.topLeftCorner<3,3>().setConstant(la);
        for(int i=0; i<3; ++i) {D(i, i) += 2.0*mu; D(i+3, i+3) = mu;}
        return D;
    }
    // strains (xx yy zz, shear angles xy yz zx) of the displacement c N(x) with the gradient g of N: column c
    template<class M> void strain_column(M &B, int col, const Vec3 &g)
    {
        B(0, col) = g(0);  B(3, col) = g(1);  B(5, col) = g(2);
        B(1, col+1) = g(1);  B(3, col+1) = g(0);  B(4, col+1) = g(2);
        B(2, col+2) = g(2);  B(4, col+2) = g(1);  B(5, col+2) = g(0);
    }

    // the matrices of an element: stiffness, strains at the integration points per nodal displacement, and the way from
    // the points to the nodes (linear in the element)
    struct element_matrices
    {
        MatX K, ex;                              // ex: node, point
        std::vector<Eigen::Matrix<double,6,Eigen::Dynamic>> B;
    };

    // hex8 with incompatible modes (QM6)
    struct hex_element
    {
        Mat24 K;
        std::array<MatB,8> B;                    // the incompatible modes condensed into them
        hex_element(const Vec3 *X, const Mat6 &D)
        {
            const auto jacobian = [&](double x, double e, double z, Eigen::Matrix<double,8,3> &dN)
            {
                for(int a=0; a<8; ++a)
                {
                    dN(a, 0) = 0.125*xin[a]*(1.0 + eta[a]*e)*(1.0 + zet[a]*z);
                    dN(a, 1) = 0.125*eta[a]*(1.0 + xin[a]*x)*(1.0 + zet[a]*z);
                    dN(a, 2) = 0.125*zet[a]*(1.0 + xin[a]*x)*(1.0 + eta[a]*e);
                }
                Mat3 J = Mat3::Zero();
                for(int a=0; a<8; ++a) J += X[a]*dN.row(a);
                return J;
            };
            Eigen::Matrix<double,8,3> dN;
            const Mat3 J0 = jacobian(0.0, 0.0, 0.0, dN);
            const double det0 = J0.determinant();
            const Mat3 J0i = J0.inverse();
            const double p = 1.0/std::sqrt(3.0);
            Mat24 Kuu = Mat24::Zero();
            Eigen::Matrix<double,9,24> Kau = Eigen::Matrix<double,9,24>::Zero();
            Eigen::Matrix<double,9,9> Kaa = Eigen::Matrix<double,9,9>::Zero();
            std::array<MatA,8> A;
            for(int q=0; q<8; ++q)
            {
                const double x = p*xin[q], e = p*eta[q], z = p*zet[q];
                const Mat3 J = jacobian(x, e, z, dN);
                const double det = J.determinant();
                if(!(det > 0.0)) throw std::runtime_error("an element is turned inside out: another element size, or 'snap off'");
                const Mat3 Ji = J.inverse();
                B[q].setZero();
                A[q].setZero();
                for(int a=0; a<8; ++a) strain_column(B[q], 3*a, Vec3((dN.row(a)*Ji).transpose()));
                // 1 - x^2, 1 - e^2, 1 - z^2 with the Jacobian of the centre: constant stresses do no work on them
                const Vec3 dm(-2.0*x, -2.0*e, -2.0*z);
                for(int k=0; k<3; ++k) strain_column(A[q], 3*k, Vec3(det0/det*dm(k)*J0i.row(k).transpose()));
                Kuu += det*B[q].transpose()*D*B[q];
                Kau += det*A[q].transpose()*D*B[q];
                Kaa += det*A[q].transpose()*D*A[q];
            }
            const Eigen::Matrix<double,9,24> C = -Kaa.ldlt().solve(Kau);
            K = Kuu + Kau.transpose()*C;
            K = 0.5*(K + K.transpose()).eval();
            for(int q=0; q<8; ++q) B[q] += A[q]*C;
        }
    };

    element_matrices hexahedron(const Vec3 *X, const Mat6 &D)
    {
        const hex_element h(X, D);
        element_matrices m;
        m.K = h.K;
        for(const MatB &b : h.B) m.B.push_back(b);
        m.ex.resize(8, 8);                       // trilinear, the points sit at 1/sqrt(3)
        const double g = std::sqrt(3.0);
        for(int a=0; a<8; ++a)
            for(int q=0; q<8; ++q)
                m.ex(a, q) = 0.125*(1.0 + g*xin[a]*xin[q])*(1.0 + g*eta[a]*eta[q])*(1.0 + g*zet[a]*zet[q]);
        return m;
    }

    // tetrahedron with 10 nodes, four points
    element_matrices tetrahedron(const Vec3 *X, const Mat6 &D)
    {
        element_matrices m;
        m.K = MatX::Zero(30, 30);
        const double p = 0.1381966011250105, r = 1.0 - 3.0*p;
        for(int q=0; q<4; ++q)
        {
            Eigen::Matrix<double,10,3> dN;
            tet10_derivatives(q==1 ? r : p, q==2 ? r : p, q==3 ? r : p, dN);
            Mat3 J = Mat3::Zero();
            for(int a=0; a<10; ++a) J += X[a]*dN.row(a);
            const double det = J.determinant();
            if(!(det > 0.0)) throw std::runtime_error("an element is turned inside out (gmsh: Mesh.HighOrderOptimize = 2)");
            const Mat3 Ji = J.inverse();
            Eigen::Matrix<double,6,30> B = Eigen::Matrix<double,6,30>::Zero();
            for(int a=0; a<10; ++a) strain_column(B, 3*a, Vec3((dN.row(a)*Ji).transpose()));
            m.K += det/24.0*B.transpose()*D*B;
            m.B.push_back(B);
        }
        static const int e[6][2] = {{0,1}, {1,2}, {2,0}, {0,3}, {1,3}, {2,3}};
        m.ex.resize(10, 4);
        for(int a=0; a<4; ++a)
            for(int q=0; q<4; ++q) m.ex(a, q) = ((a==q ? 1.0 : 0.0) - p)/(r - p);
        for(int k=0; k<6; ++k) m.ex.row(4+k) = 0.5*(m.ex.row(e[k][0]) + m.ex.row(e[k][1]));
        return m;
    }

    // K x = b for many right hand sides at a time: the factor goes through them row by row
    class spd_solver
    {
    public:
        explicit spd_solver(const Eigen::SparseMatrix<double> &K) : llt_(K) {}
        bool ok() const {return llt_.info()==Eigen::Success;}
        MatX solve(const MatX &b) const
        {
            const auto &L = llt_.matrixL().nestedExpression();
            const auto *p = L.outerIndexPtr();
            const auto *i = L.innerIndexPtr();
            const double *v = L.valuePtr();
            Eigen::Matrix<double,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor> x = llt_.permutationP()*b;
            const index n = x.rows();
            for(index j=0; j<n; ++j)                     // the diagonal is the first entry of a column
            {
                x.row(j) /= v[p[j]];
                for(auto k=p[j]+1; k<p[j+1]; ++k) x.row(i[k]).noalias() -= v[k]*x.row(j);
            }
            for(index j=n-1; j>=0; --j)
            {
                for(auto k=p[j]+1; k<p[j+1]; ++k) x.row(j).noalias() -= v[k]*x.row(i[k]);
                x.row(j) /= v[p[j]];
            }
            return llt_.permutationPinv()*x;
        }
    private:
        Eigen::SimplicialLLT<Eigen::SparseMatrix<double>, Eigen::Lower, Eigen::AMDOrdering<int>> llt_;
    };

    // the n lowest modes of K x = w^2 M x (M diagonal), x^T M x = 1: block Lanczos on K^-1 M with full orthogonalization
    bool lowest_modes(const spd_solver &K, const VecX &M, int n, MatX &X, VecX &w2)
    {
        const int N = (int)M.size(), nb = std::min(N, 8), most = std::min(N, 10*n + 80);
        std::mt19937 rng(1);
        MatX Q(N, 0), KQ(N, 0), V(N, nb);
        for(int j=0; j<nb; ++j)
            for(int i=0; i<N; ++i) V(i, j) = (double)rng()/4294967296.0 - 0.5;
        VecX last;
        for(;;)
        {
            // the new block, orthogonal to the basis and in itself (in M); directions that are in it already are left out
            for(int pass=0; pass<2; ++pass)
                if(Q.cols()) V -= Q*(Q.transpose()*(M.asDiagonal()*V));
            int k = 0;
            for(int j=0; j<V.cols() && (int)Q.cols() + k < N; ++j)
            {
                VecX v = V.col(j);
                const double n0 = std::sqrt(v.dot(M.cwiseProduct(v)));
                for(int pass=0; pass<2; ++pass)
                    if(k) v -= V.leftCols(k)*(V.leftCols(k).transpose()*M.cwiseProduct(v));
                const double n1 = std::sqrt(v.dot(M.cwiseProduct(v)));
                if(n1 > 1.0e-10*n0 && n1 > 0.0) V.col(k++) = v/n1;
            }
            if(k==0 && Q.cols() < n) return false;
            const int q = (int)Q.cols();
            if(k > 0)
            {
                Q.conservativeResize(N, q + k);
                KQ.conservativeResize(N, q + k);
                Q.rightCols(k) = V.leftCols(k);
                KQ.rightCols(k) = K.solve(M.asDiagonal()*V.leftCols(k));
            }
            const MatX T = Q.transpose()*(M.asDiagonal()*KQ);
            Eigen::SelfAdjointEigenSolver<MatX> es(0.5*(T + T.transpose()));
            const int m = (int)Q.cols();
            if(m >= n)
            {
                const VecX th = es.eigenvalues().tail(n).reverse();
                const bool done = last.size()==n && ((th - last).cwiseAbs().cwiseQuotient(th)).maxCoeff() < 1.0e-9;
                last = th;
                if(done || k==0 || m >= most)
                {
                    if(!(th.minCoeff() > 0.0)) return false;
                    w2 = th.cwiseInverse();
                    X = Q*es.eigenvectors().rightCols(n).rowwise().reverse();
                    return true;
                }
            }
            V = KQ.rightCols(k);
        }
    }
}

// what the reduction leaves for the static shapes of further loads (load_shapes), until the run starts
struct solid_part::setup
{
    solid_mesh mesh;
    std::vector<Mat6> D;
    std::vector<int> tie, num, sid;              // interface of a node, its first inner unknown, its number on the surface
    std::unique_ptr<spd_solver> K;
    MatX Psi;
    std::vector<std::unique_ptr<element_matrices>> regular;     // regular elements of a material share their matrices
    std::unique_ptr<element_matrices> own;

    const element_matrices &matrices(int e)
    {
        const solid_mesh::element &el = mesh.elements[e];
        std::unique_ptr<element_matrices> &h = el.regular ? regular[el.mat] : own;
        if(el.regular && h) return *h;
        Vec3 X[10];
        for(int a=0; a<el.nn; ++a) X[a] = mesh.X[el.n[a]] - mesh.X[el.n[0]];
        h = std::make_unique<element_matrices>(el.nn==8 ? hexahedron(X, D[el.mat]) : tetrahedron(X, D[el.mat]));
        return *h;
    }
    // u(node): displacements (3 x n), the stresses at the surface nodes (6 per node x n); held: nodes of elements at interfaces
    template<class F> MatX stresses(const F &u, int n, int ns, std::vector<char> *inner)
    {
        MatX S = MatX::Zero(6*ns, n);
        std::vector<int> cnt(ns, 0);
        for(int e=0; e<(int)mesh.elements.size(); ++e)
        {
            const solid_mesh::element &el = mesh.elements[e];
            bool any = false, held = false;
            for(int a=0; a<el.nn; ++a) {any = any || sid[el.n[a]] >= 0; held = held || tie[el.n[a]] >= 0;}
            if(!any) continue;
            MatX ue(3*el.nn, n);
            for(int a=0; a<el.nn; ++a) ue.middleRows<3>(3*a) = u(el.n[a]);
            const element_matrices &h = matrices(e);
            std::vector<MatX> sg;
            for(const auto &B : h.B) sg.push_back(D[el.mat]*(B*ue));
            for(int a=0; a<el.nn; ++a)
            {
                const int k = sid[el.n[a]];
                if(k < 0) continue;
                for(size_t q=0; q<sg.size(); ++q) S.middleRows<6>(6*k) += h.ex(a, q)*sg[q];
                ++cnt[k];
                if(held && inner) (*inner)[k] = 0;
            }
        }
        for(int k=0; k<ns; ++k)
            if(cnt[k] > 0) S.middleRows<6>(6*k) /= cnt[k];
        return S;
    }
};

solid_part::~solid_part() = default;

void solid_part::initialize(const model&, double) {set_.reset();}

solid_part::solid_part(model &m, const std::string &name, const solid_mesh &mesh, const std::vector<solid_interface> &interfaces,
                       int nmode, double zeta, double beta, const Vec3 &g)
    : name_(name), beta_(beta), g_(g)
{
    const auto fail = [&](const std::string &s) {throw std::runtime_error("solid '" + name + "': " + s);};
    if(interfaces.empty()) fail("no interface");
    const int nn = (int)mesh.X.size(), ni = (int)interfaces.size();
    ne_ = (int)mesh.elements.size();
    if(nn==0 || ne_==0) fail("no elements");
    nR_ = 6*ni;
    X_ = mesh.X;
    const std::vector<double> &mn = mesh.mass;
    for(int i=0; i<nn; ++i)
    {
        mass_ += mn[i];
        cog_ += mn[i]*X_[i];
    }
    cog_ /= mass_;

    // interfaces; the frame goes with the ground if the solid is held, else with the first body
    const double tol = 0.01*mesh.h;
    set_ = std::make_unique<setup>();
    setup &st = *set_;
    st.mesh = mesh;
    std::vector<int> &tie = st.tie, &num = st.num;
    tie.assign(nn, -1);
    for(int k=0; k<ni; ++k)
    {
        const solid_interface &s = interfaces[k];
        const rigid_body &b = m.body(s.body);
        for(int j=0; j<k; ++j)
            if(ib_[j]==s.body) fail("two interfaces on '" + (s.body < 0 ? std::string("ground") : b.name) + "'");
        ib_.push_back(s.body);
        ibname_.push_back(s.body < 0 ? "ground" : b.name);
        xr_.push_back(b.x);
        Rr_.push_back(b.R);
        if(s.body < 0) frame_ = k;
        int n = 0;
        std::vector<Vec3> P;
        for(int i=0; i<nn; ++i)
            if(((X_[i] - s.lo).array() >= -tol).all() && ((s.hi - X_[i]).array() >= -tol).all())
            {
                if(tie[i] >= 0) fail("the interfaces of '" + ibname_[tie[i]] + "' and '" + ibname_[k] + "' share a node");
                tie[i] = k;
                ++n;
                P.push_back(X_[i]);
            }
        // three nodes that are not on a line hold a body
        double area = 0.0;
        for(size_t i=1; i<P.size() && area <= 0.0; ++i)
            for(size_t j=i+1; j<P.size(); ++j)
            {
                const double a = (P[i] - P[0]).cross(P[j] - P[0]).norm();
                if(a > 1.0e-3*mesh.h*mesh.h) {area = a; break;}
            }
        if(area <= 0.0) fail("the interface of '" + ibname_[k] + "' has " + std::to_string(n) + " nodes; it needs three that are not on a line");
        nif_.push_back(n);
    }

    // numbering of the inner nodes, stiffness by blocks
    num.assign(nn, -1);
    int nI = 0;
    for(int i=0; i<nn; ++i)
        if(tie[i] < 0) {num[i] = nI; nI += 3;}
    // rigid tie of node i: u = u_b + th x (X - x_b)
    const auto rigid = [&](int i)
    {
        Eigen::Matrix<double,3,6> T;
        T.leftCols<3>().setIdentity();
        T.rightCols<3>() = -skew(X_[i] - xr_[tie[i]]);
        return T;
    };
    std::vector<Mat6> &D = st.D;
    D.resize(mesh.materials.size());
    st.regular.resize(D.size());
    for(size_t k=0; k<D.size(); ++k)
    {
        const solid_mesh::material &mt = mesh.materials[k];
        if(!(mt.E > 0.0) || !(mt.nu > -1.0) || !(mt.nu < 0.5)) fail("material '" + mt.name + "': E > 0 and -1 < nu < 0.5 needed");
        D[k] = elasticity(mt.E, mt.nu);
        if(mt.fy > 0.0) fy_ = fy_ > 0.0 ? std::min(fy_, mt.fy) : mt.fy;
    }
    std::vector<triplet> T;
    T.reserve((size_t)ne_*(mesh.elements[0].nn==8 ? 300 : 465));
    MatX KIR = MatX::Zero(nI, nR_), KRR = MatX::Zero(nR_, nR_);
    for(int e=0; e<ne_; ++e)
    {
        const solid_mesh::element &el = mesh.elements[e];
        const element_matrices *h = nullptr;
        try {h = &st.matrices(e);} catch(const std::exception &ex) {fail(ex.what());}
        const MatX &K = h->K;
        for(int a=0; a<el.nn; ++a)
            for(int b=0; b<el.nn; ++b)
            {
                const int i = el.n[a], j = el.n[b];
                const Mat3 Kab = K.block<3,3>(3*a, 3*b);
                if(tie[i] < 0 && tie[j] < 0)
                {
                    if(num[i] < num[j]) continue;
                    for(int r=0; r<3; ++r)
                        for(int c=0; c<3; ++c)
                            if(num[i] + r >= num[j] + c) T.emplace_back(num[i] + r, num[j] + c, Kab(r, c));
                }
                else if(tie[i] < 0)
                    KIR.block<3,6>(num[i], 6*tie[j]) += Kab*rigid(j);
                else if(tie[j] >= 0)
                    KRR.block<6,6>(6*tie[i], 6*tie[j]) += rigid(i).transpose()*Kab*rigid(j);
            }
    }

    // the modes with the interfaces held
    nm_ = std::max(0, std::min(nmode, nI));
    MatX Phi = MatX::Zero(nI, nR_), Cs = MatX::Zero(nI, nR_);
    MatX &Psi = st.Psi;
    Psi = MatX::Zero(nI, nm_);
    om2_ = VecX::Zero(nm_);
    if(nI > 0)
    {
        Eigen::SparseMatrix<double> K(nI, nI);
        K.setFromTriplets(T.begin(), T.end());
        std::vector<triplet>().swap(T);
        st.K = std::make_unique<spd_solver>(K);
        const spd_solver &llt = *st.K;
        if(!llt.ok()) fail("a part of the solid is not connected to an interface");
        VecX M(nI);
        for(int i=0; i<nn; ++i)
            if(tie[i] < 0) M.segment<3>(num[i]).setConstant(mn[i]);
        Phi = -llt.solve(KIR);
        if(!Phi.allFinite()) fail("a part of the solid is not connected to an interface");
        if(nm_ > 0)
        {
            if(!lowest_modes(llt, M, nm_, Psi, om2_)) fail("the vibration modes were not found");
        }
        // static correction of the modes left out for inertia loads M (unit motions of the interfaces)
        const MatX F = M.asDiagonal()*Phi;
        Cs = llt.solve(F);
        if(nm_ > 0) Cs -= Psi*(om2_.cwiseInverse().asDiagonal()*(Psi.transpose()*F));
    }
    KR_ = KRR + KIR.transpose()*Phi;
    KR_ = 0.5*(KR_ + KR_.transpose()).eval();
    fmode_.resize(nm_);
    cm_.resize(nm_);
    for(int k=0; k<nm_; ++k)
    {
        const double w = std::sqrt(std::max(om2_(k), 0.0));
        fmode_(k) = w/(2.0*M_PI);
        cm_(k) = 2.0*zeta*w;
    }

    // S: displacement of every node per unit of the interface motion and the modes; mass, gyroscopic matrices, weight
    const int nr = nR_ + nm_;
    const auto shape = [&](int i)
    {
        MatX s = MatX::Zero(3, nr);
        if(tie[i] >= 0) s.block<3,6>(0, 6*tie[i]) = rigid(i);
        else
        {
            s.leftCols(nR_) = Phi.middleRows<3>(num[i]);
            s.rightCols(nm_) = Psi.middleRows<3>(num[i]);
        }
        return s;
    };
    Mr_ = MatX::Zero(nr, nr);
    Fg_ = MatX::Zero(nr, 3);
    for(MatX &G : Gr_) G = MatX::Zero(nr, nr);
    for(int i=0; i<nn; ++i)
    {
        const MatX s = shape(i), ms = mn[i]*s.transpose();
        Mr_.noalias() += ms*s;
        Fg_ += ms;
        for(int k=0; k<3; ++k) Gr_[k].noalias() += ms*(skew(Vec3::Unit(k))*s);
    }

    // surface: displacements and stresses per unit of (interface motion, modes, static correction)
    std::vector<int> &sid = st.sid;
    sid.assign(nn, -1);
    for(const auto &f : mesh.faces)
    {
        std::array<int,4> q;
        for(int a=0; a<4; ++a)
        {
            if(f[a] < 0) {q[a] = -1; continue;}
            if(sid[f[a]] < 0) {sid[f[a]] = (int)snode_.size(); snode_.push_back(f[a]);}
            q[a] = sid[f[a]];
        }
        faces_.push_back(q);
    }
    for(int i : snode_) stie_.push_back(tie[i]);
    for(const auto &q : mesh.middles) middles_.push_back({sid[q[0]], sid[q[1]], sid[q[2]]});
    const int ns = (int)snode_.size(), nc = nr + nR_;
    inner_.assign(ns, 1);
    Us_ = MatX::Zero(3*ns, nc);
    const auto full = [&](int i)
    {
        MatX s = MatX::Zero(3, nc);
        s.leftCols(nr) = shape(i);
        if(tie[i] < 0) s.rightCols(nR_) = Cs.middleRows<3>(num[i]);
        return s;
    };
    for(int k=0; k<ns; ++k) Us_.middleRows<3>(3*k) = full(snode_[k]);
    Ss_ = st.stresses(full, nc, ns, &inner_);

    c0_ = m.add_coordinates(nm_, name);
    for(int k=0; k<nm_; ++k)
    {
        const double mx = Psi.col(k).cwiseAbs().maxCoeff();
        m.cscale(c0_ + k) = mx > 0.0 ? mx : 1.0;
    }
}

void solid_part::load_shapes(const MatX &F, std::function<VecX()> amplitudes)
{
    if(!set_) throw std::runtime_error("solid '" + name_ + "': load shapes after the start of the run");
    if(shapes_) throw std::runtime_error("solid '" + name_ + "': two loads with shapes of their own");
    setup &st = *set_;
    const int n = (int)F.cols(), ns = nsurface(), nI = (int)st.Psi.rows();
    MatX f = MatX::Zero(nI, n);
    for(int k=0; k<ns; ++k)
        if(st.tie[snode_[k]] < 0) f.middleRows<3>(st.num[snode_[k]]) = F.middleRows<3>(3*k);
    // K_II^-1 f less what the kept modes give
    MatX u = MatX::Zero(nI, n);
    if(nI > 0) u = st.K->solve(f);
    if(nm_ > 0) u -= st.Psi*(om2_.cwiseInverse().asDiagonal()*(st.Psi.transpose()*f));
    const auto at = [&](int i) {return st.tie[i] < 0 ? MatX(u.middleRows<3>(st.num[i])) : MatX(MatX::Zero(3, n));};
    const MatX S = st.stresses(at, n, ns, nullptr);
    const int nc = (int)Us_.cols();
    Us_.conservativeResize(Eigen::NoChange, nc + n);
    Ss_.conservativeResize(Eigen::NoChange, nc + n);
    for(int k=0; k<ns; ++k) Us_.block(3*k, nc, 3, n) = at(snode_[k]);
    Ss_.rightCols(n) = S;
    shapes_ = std::move(amplitudes);
}

bool solid_part::interface_face(int f) const
{
    // all nodes of the face are tied to the same body
    int k = -1;
    for(int a : faces_[f])
    {
        if(a < 0) continue;
        if(stie_[a] < 0 || (k >= 0 && stie_[a] != k)) return false;
        k = stie_[a];
    }
    return true;
}

Mat3 solid_part::frame(const model &m) const
{
    return ib_[frame_] < 0 ? Mat3(Mat3::Identity()) : Mat3(m.body(ib_[frame_]).R*Rr_[frame_].transpose());
}

Vec3 solid_part::frame_origin(const model &m) const
{
    return ib_[frame_] < 0 ? xr_[frame_] : m.body(ib_[frame_]).x;
}

void solid_part::surface_motion(const model &m, std::vector<Vec3> &x, std::vector<Vec3> *v, std::vector<Vec3> *a) const
{
    std::vector<bstate> s;
    gather(m, s);
    frame_state f;
    to_frame(s, m.cv.segment(c0_, nm_), m.ca.segment(c0_, nm_), f);
    const int n = nsurface(), nr = nR_ + nm_;
    VecX c(nr);
    c<<f.d, m.cq.segment(c0_, nm_);
    const VecX u = Us_.leftCols(nr)*c;
    x.resize(n);
    for(int k=0; k<n; ++k) x[k] = s[frame_].x + f.R*(X_[snode_[k]] - xr_[frame_] + u.segment<3>(3*k));
    if(!v && !a) return;
    const VecX vs = Us_.leftCols(nr)*f.vt;
    if(v)
    {
        v->resize(n);
        for(int k=0; k<n; ++k) (*v)[k] = f.R*vs.segment<3>(3*k);
    }
    if(a)
    {
        const VecX as = Us_.leftCols(nr)*f.at;
        a->resize(n);
        for(int k=0; k<n; ++k) (*a)[k] = f.R*(as.segment<3>(3*k) + f.w.cross(Vec3(vs.segment<3>(3*k))));
    }
}

void solid_part::add_surface_forces(const model &m, const std::vector<Vec3> &F, VecX &q) const
{
    std::vector<bstate> s;
    gather(m, s);
    const Mat3 R = s[frame_].R*Rr_[frame_].transpose();
    const int n = nsurface(), nr = nR_ + nm_;
    VecX fl(3*n);
    for(int k=0; k<n; ++k) fl.segment<3>(3*k) = R.transpose()*F[k];
    const VecX g = Us_.leftCols(nr).transpose()*fl;
    for(size_t i=0; i<ib_.size(); ++i)
    {
        if(ib_[i] < 0) continue;
        q.segment<3>(6*ib_[i]) += R*g.segment<3>(6*i);
        q.segment<3>(6*ib_[i]+3) += s[i].R.transpose()*(R*g.segment<3>(6*i+3));
    }
    if(nm_) q.segment(m.coord_dof(c0_), nm_) += g.tail(nm_);
}

VecX solid_part::interface_forces(const model &m) const
{
    std::vector<bstate> s;
    gather(m, s);
    VecX fb, fq;
    compute(s, m.cq.segment(c0_, nm_), m.cv.segment(c0_, nm_), m.ca.segment(c0_, nm_), fb, fq);
    return fb;
}

VecX solid_part::interface_forces(const model &m, const std::vector<Vec3> &F) const
{
    std::vector<bstate> s;
    gather(m, s);
    const Mat3 R = s[frame_].R*Rr_[frame_].transpose();
    VecX fl(3*nsurface());
    for(int k=0; k<nsurface(); ++k) fl.segment<3>(3*k) = R.transpose()*F[k];
    VecX g = Us_.leftCols(nR_).transpose()*fl;
    for(size_t i=0; i<ib_.size(); ++i)
    {
        g.segment<3>(6*i) = R*g.segment<3>(6*i);
        g.segment<3>(6*i+3) = s[i].R.transpose()*(R*g.segment<3>(6*i+3));
    }
    return g;
}

int solid_part::surface_node(const Vec3 &p) const
{
    int k = 0;
    for(size_t i=1; i<snode_.size(); ++i)
        if((X_[snode_[i]] - p).squaredNorm() < (X_[snode_[k]] - p).squaredNorm()) k = (int)i;
    return k;
}

void solid_part::stress_point(const std::string &name, const Vec3 &p)
{
    points_.push_back({name, surface_node(p)});
}

void solid_part::gather(const model &m, std::vector<bstate> &s) const
{
    s.resize(ib_.size());
    for(size_t i=0; i<ib_.size(); ++i)
    {
        const rigid_body &b = m.body(ib_[i]);
        s[i] = ib_[i] < 0 ? bstate{xr_[i], Vec3::Zero(), Vec3::Zero(), Rr_[i], Vec3::Zero(), Vec3::Zero()}
                          : bstate{b.x, b.v, b.vd, b.R, b.w, b.wd};
    }
}

void solid_part::to_frame(const std::vector<bstate> &s, const VecX &qd, const VecX &qdd, frame_state &f) const
{
    const int ni = (int)s.size();
    f.R = s[frame_].R*Rr_[frame_].transpose();
    f.w = f.R.transpose()*(s[frame_].R*s[frame_].w);
    f.d.resize(nR_);
    f.vt.resize(nR_ + nm_);
    f.at.resize(nR_ + nm_);
    f.Ri.resize(ni);
    for(int i=0; i<ni; ++i)
    {
        f.d.segment<3>(6*i) = f.R.transpose()*(s[i].x - s[frame_].x) - (xr_[i] - xr_[frame_]);
        f.d.segment<3>(6*i+3) = i==frame_ ? Vec3::Zero() : log_so3(f.R.transpose()*s[i].R*Rr_[i].transpose());
        const Vec3 v = f.R.transpose()*s[i].v, w = f.R.transpose()*(s[i].R*s[i].w);
        f.vt.segment<3>(6*i) = v;
        f.vt.segment<3>(6*i+3) = w;
        f.at.segment<3>(6*i) = f.R.transpose()*s[i].a - f.w.cross(v);
        f.at.segment<3>(6*i+3) = f.R.transpose()*(s[i].R*s[i].wd) - f.w.cross(w);
    }
    f.vt.tail(nm_) = qd;
    f.at.tail(nm_) = qdd;
}

void solid_part::compute(const std::vector<bstate> &s, const VecX &q, const VecX &qd, const VecX &qdd, VecX &fb, VecX &fq) const
{
    frame_state f;
    to_frame(s, qd, qdd, f);
    const int ni = (int)s.size();
    // inertia and weight
    VecX r = Fg_*(f.R.transpose()*g_) - Mr_*f.at;
    for(int k=0; k<3; ++k)
        if(f.w(k) != 0.0) r.noalias() -= f.w(k)*(Gr_[k]*f.vt);
    fq = r.tail(nm_) - om2_.cwiseProduct(q) - cm_.cwiseProduct(qd);
    // elastic forces (and their damping): on the frame's body what balances the others where they are now
    VecX e = f.d;
    if(beta_ != 0.0)
        for(int i=0; i<ni; ++i)
        {
            const Vec3 arm = f.R.transpose()*(s[i].x - s[frame_].x);
            e.segment<3>(6*i) += beta_*(f.vt.segment<3>(6*i) - f.vt.segment<3>(6*frame_) - f.w.cross(arm));
            e.segment<3>(6*i+3) += beta_*(f.vt.segment<3>(6*i+3) - f.w);
        }
    const VecX ke = KR_*e;
    Vec3 F0 = Vec3::Zero(), M0 = Vec3::Zero();
    for(int i=0; i<ni; ++i)
    {
        if(i==frame_) continue;
        const Vec3 F = ke.segment<3>(6*i);
        const Vec3 M = tangent_so3(f.d.segment<3>(6*i+3)).partialPivLu().solve(Vec3(ke.segment<3>(6*i+3)));
        const Vec3 arm = f.R.transpose()*(s[i].x - s[frame_].x);
        r.segment<3>(6*i) -= F;
        r.segment<3>(6*i+3) -= M;
        F0 += F;
        M0 += arm.cross(F) + M;
    }
    r.segment<3>(6*frame_) += F0;
    r.segment<3>(6*frame_+3) += M0;
    fb.resize(nR_);
    for(int i=0; i<ni; ++i)
    {
        fb.segment<3>(6*i) = f.R*r.segment<3>(6*i);
        fb.segment<3>(6*i+3) = s[i].R.transpose()*(f.R*r.segment<3>(6*i+3));
    }
}

void solid_part::eval(const model &m, double, VecX &f) const
{
    std::vector<bstate> s;
    gather(m, s);
    VecX fb, fq;
    compute(s, m.cq.segment(c0_, nm_), m.cv.segment(c0_, nm_), m.ca.segment(c0_, nm_), fb, fq);
    for(size_t i=0; i<ib_.size(); ++i)
        if(ib_[i] >= 0) f.segment<6>(6*ib_[i]) += fb.segment<6>(6*i);
    if(nm_) f.segment(m.coord_dof(c0_), nm_) += fq;
}

void solid_part::tangent(const model &m, double, double cK, double cC, double cM, std::vector<triplet> &Tr) const
{
    const int nr = nR_ + nm_;
    std::vector<bstate> s0;
    gather(m, s0);
    const VecX q = m.cq.segment(c0_, nm_), qd = m.cv.segment(c0_, nm_), qdd = m.ca.segment(c0_, nm_);
    MatX J = MatX::Zero(nr, nr);
    VecX fbp, fqp, fbm, fqm;
    // columns of the bodies: central differences through the map of their states
    const double e = 1.0e-6;
    for(int j=0; j<nR_; ++j)
    {
        const int i = j/6, c = j%6;
        if(ib_[i] < 0) continue;
        for(int kind=0; kind<3; ++kind)
        {
            const double cf = kind==0 ? cK : kind==1 ? cC : cM;
            if(cf==0.0) continue;
            std::vector<bstate> sp = s0, sm = s0;
            for(int sg=-1; sg<=1; sg+=2)
            {
                bstate &b = (sg < 0 ? sm : sp)[i];
                if(kind==0) {if(c < 3) b.x(c) += sg*e; else b.R = b.R*exp_so3(sg*e*Vec3::Unit(c-3));}
                else if(kind==1) (c < 3 ? b.v(c) : b.w(c-3)) += sg*e;
                else (c < 3 ? b.a(c) : b.wd(c-3)) += sg*e;
            }
            compute(sp, q, qd, qdd, fbp, fqp);
            compute(sm, q, qd, qdd, fbm, fqm);
            J.block(0, j, nR_, 1) += cf*(fbp - fbm)/(2.0*e);
            if(nm_) J.block(nR_, j, nm_, 1) += cf*(fqp - fqm)/(2.0*e);
        }
    }
    // columns of the modes: linear
    if(nm_)
    {
        frame_state f;
        to_frame(s0, qd, qdd, f);
        MatX C = -cM*Mr_.rightCols(nm_);
        for(int k=0; k<3; ++k)
            if(f.w(k) != 0.0) C -= cC*f.w(k)*Gr_[k].rightCols(nm_);
        for(size_t i=0; i<ib_.size(); ++i)
        {
            C.middleRows<3>(6*i) = (f.R*C.middleRows<3>(6*i)).eval();
            C.middleRows<3>(6*i+3) = (s0[i].R.transpose()*f.R*C.middleRows<3>(6*i+3)).eval();
        }
        for(int k=0; k<nm_; ++k) C(nR_ + k, k) -= cK*om2_(k) + cC*cm_(k);
        J.rightCols(nm_) += C;
    }
    const auto dof = [&](int i) {return i < nR_ ? (ib_[i/6] < 0 ? -1 : 6*ib_[i/6] + i%6) : m.coord_dof(c0_ + i - nR_);};
    for(int j=0; j<nr; ++j)
        for(int i=0; i<nr; ++i)
            if(J(i, j) != 0.0 && dof(i) >= 0 && dof(j) >= 0) Tr.emplace_back(dof(i), dof(j), J(i, j));
}

double solid_part::potential(const model &m) const
{
    std::vector<bstate> s;
    gather(m, s);
    const VecX q = m.cq.segment(c0_, nm_), z = VecX::Zero(nm_);
    frame_state f;
    to_frame(s, z, z, f);
    // the weight does its work on the place of the undeformed solid in the frame and on the deformation
    const Vec3 c = s[frame_].x + f.R*(cog_ - xr_[frame_]), gl = f.R.transpose()*g_;
    VecX dq(nR_ + nm_);
    dq<<f.d, q;
    return 0.5*f.d.dot(KR_*f.d) + 0.5*q.dot(om2_.cwiseProduct(q)) - mass_*g_.dot(c - cog_) - (Fg_*gl).dot(dq);
}

VecX solid_part::stress_coordinates(const model &m) const
{
    std::vector<bstate> s;
    gather(m, s);
    frame_state f;
    to_frame(s, m.cv.segment(c0_, nm_), m.ca.segment(c0_, nm_), f);
    VecX c = VecX::Zero(Us_.cols());
    c.head(nR_) = f.d;
    c.segment(nR_, nm_) = m.cq.segment(c0_, nm_);
    // static correction: gravity less the acceleration of the interfaces (their shapes add up to a rigid motion)
    VecX p = -f.at.head(nR_);
    const Vec3 gl = f.R.transpose()*g_;
    for(size_t i=0; i<ib_.size(); ++i)
        p.segment<3>(6*i) += gl - f.w.cross(Vec3(f.vt.segment<3>(6*i)));
    c.segment(nR_ + nm_, nR_) = p;
    if(shapes_)
    {
        const VecX b = shapes_();
        c.tail(b.size()) = b;
    }
    return c;
}

Eigen::Matrix<double,6,1> solid_part::stress(const model &m, int k) const
{
    return Ss_.middleRows<6>(6*k)*stress_coordinates(m);
}

double solid_part::von_mises(const Eigen::Matrix<double,6,1> &s)
{
    return std::sqrt(0.5*((s(0)-s(1))*(s(0)-s(1)) + (s(1)-s(2))*(s(1)-s(2)) + (s(2)-s(0))*(s(2)-s(0)))
                     + 3.0*(s(3)*s(3) + s(4)*s(4) + s(5)*s(5)));
}

double solid_part::max_von_mises(const model &m, int *node) const
{
    const VecX s = Ss_*stress_coordinates(m);
    double mx = 0.0;
    int at = 0;
    for(size_t k=0; k<snode_.size(); ++k)
        if(inner_[k])
        {
            const double v = von_mises(s.segment<6>(6*k));
            if(v > mx) {mx = v; at = (int)k;}
        }
    if(node) *node = at;
    return mx;
}

void solid_part::surface_state(const model &m, std::vector<Vec3> &x, std::vector<Vec3> &u, std::vector<double> &vm) const
{
    std::vector<bstate> s;
    gather(m, s);
    const VecX c = stress_coordinates(m), d = Us_*c, sg = Ss_*c;
    const Mat3 R = s[frame_].R*Rr_[frame_].transpose();
    const int n = nsurface();
    x.resize(n); u.resize(n); vm.resize(n);
    for(int k=0; k<n; ++k)
    {
        const Vec3 &X = X_[snode_[k]];
        x[k] = s[frame_].x + R*(X - xr_[frame_] + d.segment<3>(3*k));
        u[k] = x[k] - X;
        vm[k] = von_mises(sg.segment<6>(6*k));
    }
}

void solid_part::channel_names(std::vector<std::string> &n) const
{
    n.push_back(name_ + "_svm_max");
    if(fy_ > 0.0) n.push_back(name_ + "_util");
    for(const std::string &b : ibname_)
        for(const char *c : {"Fx", "Fy", "Fz", "Mx", "My", "Mz"}) n.push_back(name_ + "_" + b + "_" + c);
    for(const spoint &p : points_)
        for(const char *c : {"svm", "sxx", "syy", "szz", "sxy", "syz", "szx"}) n.push_back(name_ + "_" + p.name + "_" + c);
}

void solid_part::channel_values(const model &m, double, std::vector<double> &v) const
{
    const VecX sg = Ss_*stress_coordinates(m);
    double mx = 0.0;
    for(size_t k=0; k<snode_.size(); ++k)
        if(inner_[k]) mx = std::max(mx, von_mises(sg.segment<6>(6*k)));
    v.push_back(mx);
    if(fy_ > 0.0) v.push_back(mx/fy_);
    // forces and moments (global axes, moments about the body's centre) of the solid on its interfaces
    std::vector<bstate> s;
    gather(m, s);
    VecX fb, fq;
    compute(s, m.cq.segment(c0_, nm_), m.cv.segment(c0_, nm_), m.ca.segment(c0_, nm_), fb, fq);
    for(size_t i=0; i<ib_.size(); ++i)
    {
        const Vec3 M = s[i].R*fb.segment<3>(6*i+3);
        for(int c=0; c<3; ++c) v.push_back(fb(6*i+c));
        for(int c=0; c<3; ++c) v.push_back(M(c));
    }
    for(const spoint &p : points_)
    {
        const Eigen::Matrix<double,6,1> t = sg.segment<6>(6*p.k);
        v.push_back(von_mises(t));
        for(int c=0; c<6; ++c) v.push_back(t(c));
    }
}

}
