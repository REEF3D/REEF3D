// Standalone check of the search for fluid pockets enclosed by the hull (src/fnpf_pockets.h, the core of
// fnpf_6DOF::close_pockets): no MPI, no REEF3D solver. Two ranks are two blocks of one grid, split in i,
// with two ghost layers; the ghost exchange is a copy between the blocks.
// Build:  g++ -O2 -std=c++17 -I../../src fnpf_pockets_test.cpp -o fnpf_pockets_test
// Run:    ./fnpf_pockets_test
// Checks:
//  - a single fluid node with six body neighbours inside one rank is closed,
//  - the same node on the last i-layer of rank 0, its i+1 body neighbour on rank 1 (Windmoor decay U2_dyn,
//    t = 13.42 s): closed; with the old rule (a rank side counts as open) it stays fluid,
//  - a two-node pocket across the rank boundary is closed on both ranks,
//  - a channel across the rank boundary that reaches the free surface on rank 1 only stays open on both,
//  - a channel to the edge of the grid stays open, a pocket larger than maxp stays open,
//  - the body id of a closed pocket is the one of the body next to it,
//  - with a start filter (block::start, the device's band in fnpf_6DOF::close_pockets) a pocket in a column
//    outside it stays fluid, one inside is closed, also where it reaches outside; no filter = every column.
//  - a face closed by the hull between two fluid nodes is no way out: a node behind such faces is closed, inside
//    a rank, towards the neighbour rank and across the rank boundary; one open face keeps the pocket fluid.
// Architect: Hans Bihs

#include<cstdio>
#include<functional>
#include<vector>
#include"fnpf_pockets.h"

namespace
{
int fails=0;

void check(bool ok, const char *what)
{
    printf("%s  %s\n", ok ? "ok  " : "FAIL", what);
    if(!ok) ++fails;
}

// global grid NX x NY x (NZ+1) nodes (k = NZ: free surface), split at i = NX/2
const int NX=8, NY=12, NZ=8, G=2;

struct rank_block
{
    int i0, nx;
    std::vector<double> fbf, opn;
    std::vector<char> face[3];      // the face between a node and the next one in x, y, z closed by the hull
    std::vector<int> seen;
    int stamp=0;
    fnpf_pockets::block B;
    int sy() const {return NZ+1+2;}
    int sx() const {return (NY+2*G)*sy();}
    int idx(int i, int j, int k) const {return (i+G)*sx() + (j+G)*sy() + k+1;}
    int size() const {return (nx+2*G)*sx();}
};

// global body marker: id > 0 body, 0 fluid, -id fluid with faces closed by the hull
struct grid
{
    std::vector<double> f;
    std::vector<char> face[3];
    grid() : f(NX*NY*(NZ+1),0.0) {for(auto &a : face) a.assign(f.size(),0);}
    // the face from a fluid node in the direction d (0..5) closed by body id, the marker of both fluid nodes
    void shut(int i, int j, int k, int d, double id)
    {
        using namespace fnpf_pockets;
        const int a=i+di[d], b=j+dj[d], e=k+dk[d];
        const bool lo = d%2==0;
        face[d/2][((lo ? a : i)*NY+(lo ? b : j))*(NZ+1)+(lo ? e : k)] = 1;
        if(at(i,j,k)<0.5) at(i,j,k)=-id;
        if(at(a,b,e)<0.5) at(a,b,e)=-id;
    }
    double &at(int i, int j, int k) {return f[(i*NY+j)*(NZ+1)+k];}
    // a box of body nodes
    void box(int i0, int i1, int j0, int j1, int k0, int k1, double id)
    {
        for(int i=i0;i<=i1;++i) for(int j=j0;j<=j1;++j) for(int k=k0;k<=k1;++k)
        if(i>=0 && i<NX && j>=0 && j<NY && k>=0 && k<=NZ) at(i,j,k)=id;
    }
};

// start columns of a search in global (i,j); empty: every column
std::function<bool(int,int)> start_cols;

// the side j = 0 of the grid is a wall (flag7 <= 0 beyond it in the solver), the other sides are open
bool wall_j0=false;

rank_block make(grid &g, int i0, int nx, bool newrule)
{
    rank_block r;
    r.i0=i0; r.nx=nx;
    r.fbf.assign(r.size(),0.0);
    for(auto &a : r.face) a.assign(r.size(),0);
    r.opn.assign(r.size(),0.0);
    r.seen.assign(r.size(),0);
    r.B.nx=nx; r.B.ny=NY; r.B.nz=NZ; r.B.maxp=64;
    // side i- is a rank boundary for rank 1, side i+ for rank 0; the j-sides are grid edges
    const bool lo = i0>0, hi = i0+nx<NX;
    r.B.edge[0] = (newrule && lo) ? 1 : 0;
    r.B.edge[1] = (newrule && hi) ? 1 : 0;
    if(start_cols)
    r.B.start = [i0](int i, int j) {return start_cols(i0+i,j);};
    if(wall_j0)
    {
    const int sx=r.sx(), sy=r.sy();
    r.B.wall = [sx,sy](int q) {return (q%sx)/sy<G;};
    }
    // interior and ghost nodes along i from the global marker (the exchange of FBF before the search)
    for(int i=-G;i<nx+G;++i) for(int j=0;j<NY;++j) for(int k=0;k<=NZ;++k)
    {
        const int gi=i0+i;
        if(gi>=0 && gi<NX)
        {
        r.fbf[r.idx(i,j,k)] = g.at(gi,j,k);
        for(int m=0;m<3;++m) r.face[m][r.idx(i,j,k)] = g.face[m][(gi*NY+j)*(NZ+1)+k];
        }
    }
    return r;
}

// the face from q in the direction d closed (FBx, FBy, FBz >= 1 in the solver)
bool shut(const rank_block &r, int q, int d)
{
    const int st[3] = {r.sx(),r.sy(),1};
    return r.face[d/2][d%2==0 ? q-st[d/2] : q]!=0;
}

// one rank's local pass; fluid: inside the global grid and no body (flag7 > 0 in the solver)
int pass(rank_block &r, std::vector<fnpf_pockets::undecided> &und)
{
    auto idx = [&](int i, int j, int k) {return r.idx(i,j,k);};
    auto fluid = [&](int q) {return r.fbf[q]<0.5;};
    auto fbf = [&](int q) {return r.fbf[q];};
    auto set = [&](int q, double bid) {r.fbf[q]=bid;};
    auto sh = [&](int q, int d) {return shut(r,q,d);};
    return fnpf_pockets::local_pass(r.B,idx,fluid,fbf,sh,set,r.seen,r.stamp,und);
}

// ghost copy of opn between the two blocks (gcparax7)
void exchange(rank_block &a, rank_block &b, std::vector<double> rank_block::*f)
{
    for(int j=0;j<NY;++j) for(int k=0;k<=NZ;++k) for(int g=0;g<G;++g)
    {
        (b.*f)[b.idx(-1-g,j,k)] = (a.*f)[a.idx(a.nx-1-g,j,k)];
        (a.*f)[a.idx(a.nx+g,j,k)] = (b.*f)[b.idx(g,j,k)];
    }
}

// the whole close_pockets on two ranks; returns the global marker afterwards
grid run(grid g, bool newrule)
{
    rank_block r0 = make(g,0,NX/2,newrule), r1 = make(g,NX/2,NX-NX/2,newrule);
    std::vector<fnpf_pockets::undecided> u0, u1;
    pass(r0,u0);
    pass(r1,u1);

    if(!u0.empty() || !u1.empty())
    {
        rank_block *rs[2] = {&r0,&r1};
        std::vector<fnpf_pockets::undecided> *us[2] = {&u0,&u1};
        for(int n=0;n<2;++n)
        {
            rank_block &r=*rs[n];
            for(int i=0;i<r.nx;++i) for(int j=0;j<NY;++j) for(int k=0;k<=NZ;++k)
            r.opn[r.idx(i,j,k)] = r.fbf[r.idx(i,j,k)]<0.5 ? 1.0 : 0.0;
            for(auto &u : *us[n]) r.opn[u.q]=0.0;
        }
        for(int it=0; it<100; ++it)
        {
            exchange(r0,r1,&rank_block::opn);
            int opened=0;
            for(int n=0;n<2;++n)
            {
                rank_block &r=*rs[n];
                auto idx = [&](int i, int j, int k) {return r.idx(i,j,k);};
                auto sh = [&](int q, int d) {return shut(r,q,d);};
                opened += fnpf_pockets::resolve_sweep(r.B,idx,sh,r.opn.data(),*us[n]);
            }
            if(opened==0) break;
        }
        for(int n=0;n<2;++n)
        for(auto &u : *us[n])
        if(rs[n]->opn[u.q]<0.5) rs[n]->fbf[u.q]=u.bid;
    }

    grid out;
    for(int n=0;n<2;++n)
    {
        rank_block &r = n==0 ? r0 : r1;
        for(int i=0;i<r.nx;++i) for(int j=0;j<NY;++j) for(int k=0;k<=NZ;++k)
        out.at(r.i0+i,j,k) = r.fbf[r.idx(i,j,k)];
    }
    return out;
}

// a body block around the nodes (i0..i1, j0..j1, k0..k1) of fluid, one node thick
grid shell(int i0, int i1, int j0, int j1, int k0, int k1, double id)
{
    grid g;
    g.box(i0-1,i1+1,j0-1,j1+1,k0-1,k1+1,id);
    for(int i=i0;i<=i1;++i) for(int j=j0;j<=j1;++j) for(int k=k0;k<=k1;++k) g.at(i,j,k)=0.0;
    return g;
}
}

int main()
{
    {
        grid g = shell(1,1,2,2,2,2,1.0);
        grid o = run(g,true);
        check(o.at(1,2,2)==1.0, "single enclosed node inside rank 0: closed");
    }
    {
        // node on the last layer of rank 0 (i = 3), its i+1 neighbour on rank 1
        grid g = shell(3,3,2,2,2,2,1.0);
        grid o = run(g,true);
        check(o.at(3,2,2)==1.0, "enclosed node at the rank boundary: closed");
        grid old = run(g,false);
        check(old.at(3,2,2)==0.0, "same node, old rule (rank side open): left fluid");
    }
    {
        grid g = shell(3,4,2,2,2,2,2.0);
        grid o = run(g,true);
        check(o.at(3,2,2)==2.0 && o.at(4,2,2)==2.0, "two-node pocket across the rank boundary: closed on both ranks, body id 2");
    }
    {
        // channel i = 2..5 at (j,k) = (2,2), closed except an opening up to the free surface over i = 5
        grid g = shell(2,5,2,2,2,2,1.0);
        for(int k=3;k<=NZ;++k) g.at(5,2,k)=0.0;
        grid o = run(g,true);
        bool open=true;
        for(int i=2;i<=5;++i) open = open && o.at(i,2,2)==0.0;
        check(open, "channel across the boundary, open to the free surface on rank 1: fluid on both ranks");
    }
    {
        // pocket open to the j = 0 edge of the grid
        grid g = shell(2,2,1,1,2,2,1.0);
        g.at(2,0,2)=0.0;
        grid o = run(g,true);
        check(o.at(2,1,2)==0.0, "pocket open to the edge of the grid: fluid");

        // the same edge a wall, e.g. the symmetry plane of half a hull: no way out; the edge j = NY-1 stays open
        grid h = shell(6,6,NY-2,NY-2,2,2,1.0);
        h.at(6,NY-1,2)=0.0;
        h.box(1,3,0,2,1,3,1.0);
        h.at(2,1,2)=0.0;
        h.at(2,0,2)=0.0;
        wall_j0=true;
        o = run(h,true);
        wall_j0=false;
        check(o.at(2,1,2)==1.0 && o.at(2,0,2)==1.0, "same pocket at a wall: closed");
        check(o.at(6,NY-2,2)==0.0, "same time, pocket at an open edge: fluid");
    }
    {
        // enclosed in rank 0, 2 x 10 x 6 = 120 nodes > maxp (64)
        grid g = shell(1,2,1,10,1,6,1.0);
        grid o = run(g,true);
        int fl=0;
        for(int i=1;i<=2;++i) for(int j=1;j<=10;++j) for(int k=1;k<=6;++k) fl += o.at(i,j,k)==0.0;
        check(fl==120, "enclosed region larger than maxp: left fluid");
    }
    {
        // two pockets: one at the boundary, one open; only the enclosed one closes
        grid g = shell(3,3,1,1,1,1,1.0);
        g.box(3,5,4,4,0,1,1.0);
        grid o = run(g,true);
        check(o.at(3,1,1)==1.0 && o.at(4,3,1)==0.0, "enclosed node closed, fluid next to another hull part left");
    }

    {
        // start filter: columns j <= 4 only (the device's band); pockets at j = 2 and j = 8, and one over j = 4..5
        grid g = shell(1,1,2,2,2,2,1.0);
        g.box(0,2,7,9,1,3,1.0); g.at(1,8,2)=0.0;
        grid h = shell(2,2,4,5,2,2,1.0);
        start_cols = [](int, int j) {return j<=4;};
        grid o = run(g,true);
        grid oh = run(h,true);
        start_cols = nullptr;
        check(o.at(1,2,2)==1.0 && o.at(1,8,2)==0.0, "start filter: pocket in a start column closed, one outside left fluid");
        check(oh.at(2,4,2)==1.0 && oh.at(2,5,2)==1.0, "start filter: pocket started inside, reaching outside: closed whole");
        grid oa = run(g,true);
        check(oa.at(1,2,2)==1.0 && oa.at(1,8,2)==1.0, "no filter: both pockets closed");
    }

    // faces closed between two fluid nodes (no body node near)
    {
        grid g;
        for(int d=0;d<6;++d) g.shut(1,5,3,d,3.0);
        grid o = run(g,true);
        check(o.at(1,5,3)==3.0 && o.at(1,6,3)==-3.0, "six closed faces inside rank 0: closed, body id 3, its neighbours fluid");
        for(int d=0;d<6;++d) if(d!=3) g.shut(1,8,3,d,3.0);
        o = run(g,true);
        check(o.at(1,8,3)==-3.0, "five closed faces: fluid");
    }
    {
        // body nodes on five sides; the sixth, a closed face, is the rank boundary, open water behind it
        grid g = shell(3,3,2,2,2,2,1.0);
        g.box(4,4,1,3,1,3,0.0);
        grid a = run(g,true);
        g.shut(3,2,2,1,1.0);
        grid o = run(g,true);
        check(a.at(3,2,2)==0.0, "node open to the neighbour rank: fluid");
        check(o.at(3,2,2)==1.0 && o.at(4,2,2)==-1.0, "same node, that face closed: closed, the water behind it fluid");
    }
    {
        // two nodes across the rank boundary, open to each other, closed faces to the open water around them
        grid g;
        for(int d=0;d<6;++d) {if(d!=1) g.shut(3,5,3,d,2.0); if(d!=0) g.shut(4,5,3,d,2.0);}
        grid o = run(g,true);
        check(o.at(3,5,3)==2.0 && o.at(4,5,3)==2.0 && o.at(3,6,3)==-2.0 && o.at(5,5,3)==-2.0, "two nodes across the rank boundary behind closed faces: closed on both ranks");
        grid h;
        for(int d=0;d<6;++d) {if(d!=1) h.shut(3,5,3,d,2.0); if(d!=0 && d!=5) h.shut(4,5,3,d,2.0);}
        o = run(h,true);
        check(o.at(3,5,3)==-2.0 && o.at(4,5,3)==-2.0, "same with one open face on rank 1: fluid on both ranks");
    }
    {
        // the node at the edge of the grid and the one below the free surface
        grid g;
        for(int d=0;d<6;++d) if(d!=2) g.shut(1,0,3,d,1.0);
        for(int d=0;d<6;++d) g.shut(1,5,NZ-1,d,1.0);
        grid o = run(g,true);
        check(o.at(1,0,3)==-1.0 && o.at(1,5,NZ-1)==1.0, "open to the edge of the grid: fluid; closed face to the free surface: closed");
    }

    printf(fails ? "%d FAILED\n" : "all passed\n", fails);
    return fails ? 1 : 0;
}
