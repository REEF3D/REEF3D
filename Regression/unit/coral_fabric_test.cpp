// Standalone tests of the time step of the fabric of closed cages (src/coral/structure/coral_fabric_step): no MPI, no REEF3D.
// Build:  see coral_tests.sh (links all CORAL objects)
// Run:    ./coral_fabric_test
//
// Tests: a slack edge that is pulled tight within one step (the linearised step overshoots, this one stops at the length of
// the edge); a hanging net against its static equilibrium; random slack nets under random loads, with the
// guess and the old matrix of another load as in the iterations with the water; no energy made without load; a floor; the
// two-dimensional net without motion across; a load that is not a number is reported; a checkpoint: the object read back goes on
// with the same factors and the same bits.
// Architect: Hans Bihs
#include"coral/structure/coral_fabric_step.h"
#include<cmath>
#include<cstdio>
#include<iostream>
#include<limits>
#include<random>
#include<string>

using namespace Eigen;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0)
{
    char s[256];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}

// a square net of n x n nodes with diagonals, edge length l, its corners held
struct net
{
    int n;
    double l, k, m;
    std::vector<Vector3d> x, v;
    std::vector<int> id;
    std::vector<std::pair<int,int> > e;
    std::vector<double> L0;
    int nf = 0;
    
    net(int n_, double l_, double k_, double m_) : n(n_), l(l_), k(k_), m(m_)
    {
        for(int j=0; j<n; ++j)
        for(int i=0; i<n; ++i)
        {
            const bool corner = (i==0 || i==n-1) && (j==0 || j==n-1);
            x.push_back(Vector3d(i*l,j*l,0.0));
            v.push_back(Vector3d::Zero());
            id.push_back(corner ? -1 : nf++);
            
            if(i+1<n) e.push_back({j*n+i,j*n+i+1});
            if(j+1<n) e.push_back({j*n+i,(j+1)*n+i});
            if(i+1<n && j+1<n) e.push_back({j*n+i,(j+1)*n+i+1});
        }
        for(auto &q : e)
        L0.push_back((x[q.second]-x[q.first]).norm());
    }
    void springs(coral_fabric_step &s) const
    {
        s.springs.clear();
        for(size_t q=0; q<e.size(); ++q)
        s.springs.push_back({id[e[q].first],id[e[q].second],x[e[q].first],x[e[q].second],Vector3d::Zero(),Vector3d::Zero(),k,L0[q]});
    }
    VectorXd get() const
    {
        VectorXd u(3*nf);
        for(size_t q=0; q<x.size(); ++q)
        if(id[q]>=0)
        u.segment<3>(3*id[q]) = v[q];
        return u;
    }
    void move(const VectorXd &u, double h)
    {
        for(size_t q=0; q<x.size(); ++q)
        if(id[q]>=0)
        {
            v[q] = u.segment<3>(3*id[q]);
            x[q] += h*v[q];
        }
    }
    double strain() const
    {
        double s=0.0;
        for(size_t q=0; q<e.size(); ++q)
        s = std::max(s,(x[e[q].second]-x[e[q].first]).norm()/L0[q]-1.0);
        return s;
    }
    double energy(double comp) const
    {
        double E=0.0;
        for(size_t q=0; q<e.size(); ++q)
        {
            const double d = (x[e[q].second]-x[e[q].first]).norm()-L0[q];
            E += 0.5*(d>0.0 ? 1.0 : comp)*k*d*d;
        }
        for(size_t q=0; q<x.size(); ++q)
        if(id[q]>=0)
        E += 0.5*m*v[q].squaredNorm();
        return E;
    }
};

static SparseMatrix<double> diag(int n, double a)
{
    SparseMatrix<double> A(n,n);
    A.setIdentity();
    A *= a;
    return A;
}

int main()
{
    std::cout<<"slack edge pulled tight in one step"<<std::endl;
    {
        // a node of 5 kg 1.5 m from its anchor on an edge of 2 m, k 1e6 N/m, pulled away with 2 kN over 0.05 s
        coral_fabric_step s;
        s.springs.push_back({-1,0,Vector3d(0,0,0),Vector3d(1.5,0,0),Vector3d::Zero(),Vector3d::Zero(),1.0e6,2.0});
        const double h = 0.05, m = 5.0, F = 2000.0;
        const SparseMatrix<double> A = diag(3,m);
        VectorXd b = VectorXd::Zero(3), v;
        b(0) = h*F;
        const double lin = 1.5 + h*b(0)/m;
        const bool ok = s.solve(A,b,VectorXd::Zero(3),h,v,false);
        const double x = 1.5 + h*v(0);
        // m v/h = F - k (x-L0)
        const double ex = (F + m*1.5/(h*h) + 1.0e6*2.0)/(m/(h*h) + 1.0e6);
        check(ok && s.converged() && std::fabs(x-ex)<1e-9, fmt("x %.6f, exact %.6f m (the linearised step %.3f m), %.0f iterations",x,ex,lin,s.iterations()));
    }
    
    std::cout<<"hanging net"<<std::endl;
    {
        net w(9,0.25,2.0e5,0.05);
        coral_fabric_step s;
        const double h = 0.02;
        const SparseMatrix<double> A = diag(3*w.nf,w.m + h*2.0);
        int its=0;
        bool ok=true;
        for(int t=0; t<3000; ++t)
        {
            w.springs(s);
            VectorXd b = w.m*w.get(), v;
            for(int q=0; q<w.nf; ++q)
            b(3*q+2) -= h*1.0;
            ok = s.solve(A,b,w.get(),h,v,false) && s.converged() && ok;
            its = std::max(its,s.iterations());
            w.move(v,h);
        }
        // equilibrium: the springs carry the weight
        w.springs(s);
        VectorXd b = VectorXd::Zero(3*w.nf);
        for(int q=0; q<w.nf; ++q)
        b(3*q+2) = -1.0;
        const double r = s.residual(diag(3*w.nf,0.0),b,1.0,VectorXd::Zero(3*w.nf)).cwiseAbs().maxCoeff();
        double zmin=0.0;
        for(auto &x : w.x) zmin = std::min(zmin,x(2));
        check(ok && r<1.0e-3 && zmin<-0.01, fmt("rest of the load %.1e N of 1 N per node, sag %.4f m, at most %.0f iterations in a step",r,-zmin,its));
    }
    
    std::cout<<"slack nets under random loads"<<std::endl;
    {
        std::mt19937 gen(7);
        std::normal_distribution<double> nd;
        double worst=0.0, slin=0.0, snew=0.0;
        int its=0, nf=0, ns=0, open=0;
        bool ok=true;
        for(int c=0; c<60; ++c)
        {
            net w(10,0.3,5.0e5,0.09);
            for(size_t q=0; q<w.x.size(); ++q)
            if(w.id[q]>=0)
            w.x[q] = 0.85*w.x[q] + 0.02*Vector3d(nd(gen),nd(gen),nd(gen));
            else
            w.x[q] *= 0.85;
            coral_fabric_step s;
            s.compression = c%2 ? 0.01 : 0.0;
            w.springs(s);
            const double h = c%3 ? 0.01 : 0.03;
            const SparseMatrix<double> A = diag(3*w.nf,w.m);
            VectorXd v, F(3*w.nf);
            for(int q=0; q<F.size(); ++q)
            F(q) = 5.0*nd(gen);
            
            // the linearised step
            {
                coral_fabric_step l;
                l.springs = s.springs;
                l.compression = s.compression;
                l.itmax = 1;
                net w1 = w;
                VectorXd vl;
                l.solve(A,h*F,VectorXd::Zero(F.size()),h,vl,false);
                // (its first Newton step without line search is A^-1 h F here, all edges slack at the start)
                w1.move(h/w.m*F,h);
                slin = std::max(slin,w1.strain());
            }
            // the loads change by a few per cent from one iteration with the water to the next
            for(int it=0; it<6; ++it)
            {
                ok = s.solve(A,h*F,VectorXd::Zero(F.size()),h,v,it>0) && ok;
                open += !s.converged();
                its = std::max(its,s.iterations());
                // without stiffness in compression there is one solution: against that to the last digits
                if(c%2==0 && h<0.02)
                {
                coral_fabric_step e;
                e.springs = s.springs;
                e.compression = s.compression;
                e.rtol = 1.0e-9;
                e.atol = 1.0e-12;
                e.itmax = 2000;
                VectorXd ve;
                ok = e.solve(A,h*F,VectorXd::Zero(F.size()),h,ve,false) && ok;
                worst = std::max(worst,(v-ve).norm()/ve.norm());
                }
                ++ns;
                for(int q=0; q<F.size(); ++q)
                F(q) *= 1.0 + 0.05*nd(gen);
            }
            nf += s.factorisations();
            net w2 = w;
            w2.move(v,h);
            snew = std::max(snew,w2.strain());
        }
        check(ok && worst<5.0e-2 && open<=2, fmt("largest error of the velocities %.1e, at most %.0f iterations, %.1f factorisations per solve, %.0f not to the end",worst,its,double(nf)/ns,open));
        check(snew<0.02 && slin>0.1, fmt("largest strain %.4f (all edges as slack as at the start: %.2f)",snew,slin));
    }
    
    std::cout<<"energy"<<std::endl;
    {
        std::mt19937 gen(3);
        std::normal_distribution<double> nd;
        net w(8,0.3,2.0e5,0.1);
        for(size_t q=0; q<w.x.size(); ++q)
        if(w.id[q]>=0)
        w.v[q] = 2.0*Vector3d(nd(gen),nd(gen),nd(gen));
        coral_fabric_step s;
        const double E0 = w.energy(0.0), h = 0.01;
        double E = E0;
        bool down=true, ok=true;
        for(int t=0; t<400; ++t)
        {
            w.springs(s);
            VectorXd v;
            ok = s.solve(diag(3*w.nf,w.m),w.m*w.get(),w.get(),h,v,false) && ok;
            w.move(v,h);
            const double e = w.energy(0.0);
            down = down && e<=E*(1.0+1e-6)+1e-9;
            E = e;
        }
        check(ok && down, fmt("never grows, %.3f to %.3f J",E0,E));
    }
    
    std::cout<<"floor"<<std::endl;
    {
        // a node of 2 kg in water (weight 10 N) on a floor of 1e4 N/m: 1 mm deep
        coral_fabric_step s;
        double z = 0.3, v0 = 0.0, zmin = 1.0;
        const double h = 0.05;
        for(int t=0; t<400; ++t)
        {
            s.floors = {{0,z,0.0,1.0e4}};
            VectorXd v, vn = VectorXd::Zero(3);
            vn(2) = v0;
            VectorXd b = 2.0*vn;
            b(2) -= h*10.0;
            s.solve(diag(3,2.0),b,vn,h,v,false);
            v0 = v(2);
            z += h*v0;
            zmin = std::min(zmin,z);
        }
        check(std::fabs(z+1.0e-3)<1.0e-6 && zmin>-0.05, fmt("rests at %.3f mm, lowest %.1f mm",1e3*z,1e3*zmin));
    }
    
    std::cout<<"two-dimensional"<<std::endl;
    {
        coral_fabric_step s;
        s.twod = true;
        s.springs.push_back({-1,0,Vector3d(0,0,0),Vector3d(1.0,0.2,0),Vector3d::Zero(),Vector3d::Zero(),1.0e5,0.9});
        VectorXd v, b = VectorXd::Zero(3);
        b(2) = -1.0;
        const bool ok = s.solve(diag(3,1.0),b,VectorXd::Zero(3),0.01,v,false);
        check(ok && s.converged() && v(1)==0.0 && v(0)<0.0, fmt("v %.3f %.3f %.3f",v(0),v(1),v(2)));
    }
    
    std::cout<<"checkpoint"<<std::endl;
    {
        std::mt19937 gen(5);
        std::normal_distribution<double> nd;
        net w(8,0.3,2.0e5,0.1);
        for(size_t q=0; q<w.x.size(); ++q)
        if(w.id[q]>=0)
        w.v[q] = Vector3d(nd(gen),nd(gen),nd(gen));
        coral_fabric_step s, r;
        const double h = 0.01;
        bool ok=true, same=true, read=false;
        for(int t=0; t<60; ++t)
        {
            VectorXd v, u;
            w.springs(s);
            ok = s.solve(diag(3*w.nf,w.m),w.m*w.get(),w.get(),h,v,false) && ok;
            if(t>=30)
            {
                w.springs(r);
                ok = r.solve(diag(3*w.nf,w.m),w.m*w.get(),w.get(),h,u,false) && ok;
                same = same && u==v && r.factorisations()==s.factorisations();
            }
            w.move(v,h);
            if(t==29)
            {
                std::vector<double> c;
                s.save_state(c);
                read = r.load_state(c);
                c.pop_back();
                coral_fabric_step q;
                ok = ok && !q.load_state(c);
            }
        }
        check(ok && read && same, fmt("30 steps bit by bit after the restart, %.0f matrices made",s.factorisations()));
    }
    
    std::cout<<"not a number"<<std::endl;
    {
        coral_fabric_step s;
        s.springs.push_back({-1,0,Vector3d(0,0,0),Vector3d(1.0,0.0,0),Vector3d::Zero(),Vector3d::Zero(),1.0e5,0.9});
        VectorXd v, b = VectorXd::Zero(3);
        b(1) = std::numeric_limits<double>::quiet_NaN();
        check(!s.solve(diag(3,1.0),b,VectorXd::Zero(3),0.01,v,false), "a load that is not a number is reported");
        b(1) = 0.0;
        SparseMatrix<double> A = diag(3,0.0);
        s.springs.clear();
        check(!s.solve(A,b,VectorXd::Zero(3),0.01,v,false) , "a singular matrix is reported");
    }
    
    std::cout<<(nfail==0 ? "all passed" : std::to_string(nfail)+" failed")<<std::endl;
    return nfail;
}
