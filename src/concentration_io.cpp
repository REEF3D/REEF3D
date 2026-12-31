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

#include"concentration_io.h"
#include"fish_cage.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include<cstring>
#include<algorithm>

field4 *concentration_io::scent = nullptr;

concentration_io::concentration_io(lexer *p, fdm *a) : C(p), S(p), S_on(0), S_crit(0.0)
{
    // the oxygen of the fish (C 30) is read from fish_oxygen.dat at every start: not in the checkpoints, so a
    // restart takes the file as it is then (a coupled run writes a new one for each segment), and its number of
    // time blocks may change
    S.ckpt_skip();
}

concentration_io::~concentration_io()
{
    if(scent==&C)
    scent = nullptr;
    for(field4 *f : Sb)
    delete f;
}

void concentration_io::print_3D(lexer* p, fdm *a, ghostcell *pgc, std::vector<char> &buffer, size_t &m)
{
	
	iin=4*(p->pointnum);
    std::memcpy(&buffer[m],&iin,sizeof(int));
    m+=sizeof(int);
	
	TPLOOP
	{
	ffn=float(p->ipol4(C));
	std::memcpy(&buffer[m],&ffn,sizeof(float));
	m+=sizeof(float);
	}	
	
	iin=4*(p->pointnum);
    std::memcpy(&buffer[m],&iin,sizeof(int));
    m+=sizeof(int);

	TPLOOP
	{
	ffn=float(p->ipol4(a->ro));
	std::memcpy(&buffer[m],&ffn,sizeof(float));
	m+=sizeof(float);
	}
}

double concentration_io::val(int ii, int jj, int kk)
{
    double val;

    val=C(ii,jj,kk);

    return val;
}

void concentration_io::name_ParaView_parallel(lexer *p, ofstream &result)
{
    result<<"<PDataArray type=\"Float32\" Name=\"C\"/>\n";
	result<<"<PDataArray type=\"Float32\" Name=\"rho\"/>\n";
}

void concentration_io::name_ParaView(lexer *p, ostream &result, int *offset, int &n)
{
    result<<"<DataArray type=\"Float32\" Name=\"C\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
	result<<"<DataArray type=\"Float32\" Name=\"rho\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
}

void concentration_io::offset_ParaView(lexer *p, int *offset, int &n)
{
    offset[n]=offset[n-1]+4*(p->pointnum)+4;
	++n;
	offset[n]=offset[n-1]+4*(p->pointnum)+4;
	++n;
}

// C 30 > 0: the oxygen taken by a school of fish (fish_oxygen.dat, written by tools/fish_agents/fish_agents3d.py,
// "oxygen"): lines "x y z m", m the oxygen taken at the point [kg/s]; "#" lines are comments.  Each point takes
// m/C 30 of saturated water per second, spread onto the cell centres with the Peskin kernel of the nets
// (momentum_sink): the sink S [1/s] of the concentration, which is then the oxygen over its saturation.
// Without "crit" it does not depend on the concentration (the fish take what they need, also below saturation).
// "factor t f" lines (t in s, ascending) multiply the sink by f, linear in the simulation time between them and
// constant beyond them: feeding, the day.  "crit c" (the concentration over saturation, e.g. 0.35): below c the sink
// falls in proportion to the local concentration, as the uptake of fish below their critical oxygen.
// "time t" (t in s, ascending): the points after it, up to the next "time" line, are the uptake at the time t; the
// sink between two such times is linear between theirs, held before the first and after the last (the agents' uptake
// over a tide, fish_agents3d.py "oxygen_every"). Points before the first "time" line are taken at all times.
void concentration_io::source_ini(lexer *p, ghostcell *pgc)
{
    // (without C 30: the sources of a scent, scent_sources.dat, the same lines with m the scent released; and "hold")
    const bool o2 = p->C30>0.0;
    const string name = o2 ? "fish_oxygen.dat" : "scent_sources.dat", key = o2 ? "C 30" : "scent";
    const double unit = o2 ? -1.0/p->C30 : 1.0;      // the sink of the oxygen, over the saturation; the source of the scent
    ifstream in(name);

    if(!in.good())
    {
        if(p->mpirank==0)
        cout<<"C 30: fish_oxygen.dat not found"<<endl;

        pgc->final(true);
        exit(1);
    }

    Sp.assign(1,vector<double>());

    double mtot = 0.0, mloc = 0.0;
    int np = 0;
    vector<double> btot;            // the oxygen of each block in the file [kg/s]
    string line;
    while(getline(in,line))
    {
        istringstream ss(line);
        double x, y, z, m;

        if(line.empty() || line[0]=='#')
        continue;

        string key;
        istringstream sk(line);
        sk>>key;
        if(key=="factor")
        {
            double t, f;
            if(sk>>t>>f)
            {
                S_t.push_back(t);
                S_f.push_back(f);
            }
            continue;
        }
        if(key=="hold" && !o2)
        {
            held h;
            if(sk>>h.b[0]>>h.b[1]>>h.b[2]>>h.b[3]>>h.b[4]>>h.b[5]>>h.c)
            S_hold.push_back(h);
            continue;
        }
        if(key=="crit")
        {
            sk>>S_crit;
            continue;
        }
        if(key=="time")
        {
            double t;
            if(sk>>t)
            {
                Sb_t.push_back(t);
                Sb.push_back(new field4(p));
                Sb.back()->ckpt_skip();
                Sp.push_back(vector<double>());
                btot.push_back(0.0);
            }
            continue;
        }

        if(!(ss>>x>>y>>z>>m))
        continue;

        if(Sb.size()>0)
        btot.back() += m;
        else
        mtot += m;
        ++np;
        
        vector<double> &P = Sp[Sb.size()];
        P.insert(P.end(),{x,y,z,m});
    }

    source_spread(p,S,Sp[0]);
    for(size_t q=0; q<Sb.size(); ++q)
    source_spread(p,*Sb[q],Sp[q+1]);

    // the oxygen taken on the grid, against the file (a point near the edge of the domain loses a part)
    LOOP
    mloc += S(i,j,k)*p->DXN[IP]*p->DYN[JP]*p->DZN[KP]/unit;
    mloc = pgc->globalsum(mloc);

    S_on = 1;

    if(p->mpirank==0 && !o2)
    cout<<"scent: "<<np<<" points in scent_sources.dat, "<<mtot<<" m3/s, "<<mloc<<" on the grid, "<<S_hold.size()<<" boxes that hold it"<<endl;

    if(p->mpirank==0 && o2)
    cout<<"C 30: the oxygen of the fish, "<<np<<" points in fish_oxygen.dat, "<<mtot<<" kg/s, "<<mloc
        <<" kg/s on the grid; the concentration is the oxygen over "<<p->C30<<" kg/m3"<<endl;

    if(p->mpirank==0 && S_t.size()>0)
    cout<<key<<": the sources times f(t) from "<<S_t.size()<<" factor lines, "<<S_t.front()<<" s to "<<S_t.back()<<" s"<<endl;

    if(p->mpirank==0 && S_crit>0.0)
    cout<<"C 30: below the concentration "<<S_crit<<" the sink falls in proportion to it"<<endl;
    
    if(p->mpirank==0 && Sb.size()>0)
    {
        double bmin = btot[0], bmax = btot[0];
        for(double b : btot)
        {
            bmin = MIN(bmin, b);
            bmax = MAX(bmax, b);
        }
        cout<<"C 30: "<<Sb.size()<<" time blocks from "<<Sb_t.front()<<" s to "<<Sb_t.back()<<" s, "<<bmin<<" to "<<bmax
            <<" kg/s in the file (the points before the first: "<<mtot<<" kg/s, at all times)"<<endl;
    }
}

// the points of a school onto the grid, where their cage has them now
void concentration_io::source_spread(lexer *p, field4 &T, const vector<double> &P)
{
    auto kernel = [](double d) { return (d <= 2.0) ? 0.25*(1.0 + cos(PI*d/2.0)) : 0.0; };
    const bool o2 = p->C30>0.0;                                             // the sink of the oxygen, else a scent, which stays
    const fish_cage *cage = o2 ? fish_cage::instance() : nullptr;

    LOOP
    T(i,j,k) = 0.0;

    for(size_t q=0; q<P.size(); q+=4)
    {
        double xc[3] = {P[q],P[q+1],P[q+2]};
        if(cage!=nullptr)
        cage->carry(xc);
        const double x = xc[0], y = xc[1], z = xc[2], m = P[q+3];

        const int ii = p->posc_i(x);
        const int jj = p->posc_j(y);
        const int kk = p->posc_k(z);

        const int i0 = MAX(ii - 2, 0), i1 = MIN(ii + 2, p->knox - 1);
        const int j0 = MAX(jj - 2, 0), j1 = MIN(jj + 2, p->knoy - 1);
        const int k0 = MAX(kk - 2, 0), k1 = MIN(kk + 2, p->knoz - 1);

        if(i0>i1 || j0>j1 || k0>k1)
        continue;

        const double dx = p->DXN[MAX(MIN(ii,p->knox - 1),0) + marge];
        const double dy = p->DYN[MAX(MIN(jj,p->knoy - 1),0) + marge];
        const double dz = p->DZN[MAX(MIN(kk,p->knoz - 1),0) + marge];

        for(int i_it=i0; i_it<=i1; ++i_it)
        for(int j_it=j0; j_it<=j1; ++j_it)
        for(int k_it=k0; k_it<=k1; ++k_it)
        {
            // (2D: the slice has the whole of it)
            const double w = kernel(fabs(p->XP[i_it + marge] - x)/dx)*(p->j_dir==0 ? 1.0 : kernel(fabs(p->YP[j_it + marge] - y)/dy))
                           * kernel(fabs(p->ZP[k_it + marge] - z)/dz);
            const double vol = p->DXN[i_it + marge]*p->DYN[j_it + marge]*p->DZN[k_it + marge];

            T(i_it,j_it,k_it) += o2 ? -(m/p->C30*w/vol) : m*w/vol;
        }
    }
}

// the sink of the time blocks at the time t: linear between the two blocks around t, held beyond them
static void block_weights(const vector<double> &tb, double t, int &q0, int &q1, double &w1)
{
    const int n = tb.size();
    q0 = q1 = 0;
    w1 = 0.0;
    
    if(n==0)
    return;
    
    if(t<=tb[0])
    return;
    
    if(t>=tb[n-1])
    {
        q0 = q1 = n-1;
        return;
    }
    
    for(int q=1; q<n; ++q)
    if(t<=tb[q])
    {
        q0 = q-1;
        q1 = q;
        w1 = (t - tb[q-1])/MAX(tb[q] - tb[q-1], 1.0e-20);
        return;
    }
}

double concentration_io::source_factor(double t)
{
    const int n = S_t.size();

    if(n==0)
    return 1.0;

    if(t<=S_t[0])
    return S_f[0];

    for(int q=1; q<n; ++q)
    if(t<=S_t[q])
    return S_f[q-1] + (S_f[q] - S_f[q-1])*(t - S_t[q-1])/MAX(S_t[q] - S_t[q-1], 1.0e-20);

    return S_f[n-1];
}

void concentration_io::add_source(lexer *p, fdm *a)
{
    add_source(p,a->solid,C,a->L,p->dt);
}

void concentration_io::source_boxes(lexer *p, field &solid, field &C0, field &L, double f, double dt)
{
    // the boxes that hold the scent: towards c over two time steps (every stage takes it at the start of the step)
    for(const held &h : S_hold)
    LOOP
    if(p->XP[IP]>=h.b[0] && p->XP[IP]<=h.b[1] && (p->j_dir==0 || (p->YP[JP]>=h.b[2] && p->YP[JP]<=h.b[3])) && p->ZP[KP]>=h.b[4] && p->ZP[KP]<=h.b[5])
    L(i,j,k) += (f*h.c - C0(i,j,k))/(2.0*dt);

    // a scent does not get into the solids: their cells are emptied the same way (the transport does not know them, and
    // what seeps into a wall came out behind it, where a nose smells it)
    if(p->C30<=0.0 && p->solidread>0)
    LOOP
    if(solid(i,j,k)<0.0)
    L(i,j,k) -= C0(i,j,k)/(2.0*dt);
}

// a patch of the mesh refinement: the points with the kernel of the cells of level 0, sampled in its finer cells, so that
// the source is the same on all grids and does not depend on where the patch ends
void concentration_io::add_source_patch(lexer *p, field &solid, field &C0, field &L, double dt, double t, double r)
{
    if(S_on==0)
    return;

    auto kernel = [](double d) { return (d < 2.0) ? 0.25*(1.0 + cos(PI*d/2.0)) : 0.0; };
    const bool o2 = p->C30>0.0;
    const fish_cage *cage = o2 ? fish_cage::instance() : nullptr;
    const double f = source_factor(t), u = o2 ? -1.0/p->C30 : 1.0;
    int q0 = 0, q1 = 0;
    double w1 = 0.0;
    block_weights(Sb_t,t,q0,q1,w1);

    source_boxes(p,solid,C0,L,f,dt);

    for(int n=0; n<(Sb.size()>0 ? 3 : 1); ++n)
    {
        const vector<double> &P = Sp[n==0 ? 0 : (n==1 ? q0 + 1 : q1 + 1)];
        const double wt = f*u*(n==0 ? 1.0 : (n==1 ? 1.0 - w1 : w1));
        if(wt==0.0)
        continue;

        for(size_t q=0; q<P.size(); q+=4)
        {
            double x[3] = {P[q],P[q+1],P[q+2]};
            if(cage!=nullptr)
            cage->carry(x);

            const double *X[3] = {p->XP + marge, p->YP + marge, p->ZP + marge}, *D[3] = {p->DXN + marge, p->DYN + marge, p->DZN + marge};
            const int nn[3] = {p->knox, p->knoy, p->knoz};
            int lo[3], hi[3];
            double h[3];
            for(int d=0; d<3; ++d)
            {
                // the width of the cells of level 0 here; the cells of the patch within two of them
                h[d] = r*D[d][x[d]<X[d][0] ? 0 : (x[d]>X[d][nn[d]-1] ? nn[d]-1 : int(std::lower_bound(X[d], X[d]+nn[d], x[d]) - X[d]))];
                lo[d] = int(std::lower_bound(X[d], X[d]+nn[d], x[d] - 2.0*h[d]) - X[d]);
                hi[d] = int(std::upper_bound(X[d], X[d]+nn[d], x[d] + 2.0*h[d]) - X[d]) - 1;
            }
            if(p->j_dir==0)
            {
                h[1] = D[1][0];
                lo[1] = hi[1] = 0;
            }

            for(i=lo[0]; i<=hi[0]; ++i)
            for(j=lo[1]; j<=hi[1]; ++j)
            for(k=lo[2]; k<=hi[2]; ++k)
            if(p->flag4[IJK]>0)
            {
                const double w = kernel(fabs(X[0][i] - x[0])/h[0])*(p->j_dir==0 ? 1.0 : kernel(fabs(X[1][j] - x[1])/h[1]))*kernel(fabs(X[2][k] - x[2])/h[2]);
                L(i,j,k) += wt*P[q+3]*w/(h[0]*h[1]*h[2])*(S_crit>0.0 ? MIN(MAX(C0(i,j,k),0.0)/S_crit, 1.0) : 1.0);
            }
        }
    }
}

void concentration_io::add_source(lexer *p, field &solid, field &C0, field &L, double dt)
{
    if(S_on==0)
    return;

    // a school in a cage that has moved
    const fish_cage *cage = p->C30>0.0 ? fish_cage::instance() : nullptr;
    if(cage!=nullptr && cage->moves()!=S_moves)
    {
        S_moves = cage->moves();
        source_spread(p,S,Sp[0]);
        for(size_t q=0; q<Sb.size(); ++q)
        source_spread(p,*Sb[q],Sp[q+1]);
    }

    const double f = source_factor(p->simtime);

    source_boxes(p,solid,C0,L,f,dt);
    
    if(Sb.size()>0)
    {
        int q0, q1;
        double w1;
        block_weights(Sb_t, p->simtime, q0, q1, w1);
        field4 &B0 = *Sb[q0];
        field4 &B1 = *Sb[q1];
        
        LOOP
        {
            const double s = S(i,j,k) + (1.0 - w1)*B0(i,j,k) + w1*B1(i,j,k);
            L(i,j,k) += f*s*(S_crit>0.0 ? MIN(MAX(C0(i,j,k),0.0)/S_crit, 1.0) : 1.0);
        }
        return;
    }

    if(S_crit<=0.0)
    {
        LOOP
        L(i,j,k) += f*S(i,j,k);
    }

    if(S_crit>0.0)
    {
        LOOP
        L(i,j,k) += f*S(i,j,k)*MIN(MAX(C0(i,j,k),0.0)/S_crit, 1.0);
    }
}
