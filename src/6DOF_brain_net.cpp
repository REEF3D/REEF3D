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

#include"6DOF_brain_net.h"
#include<cmath>
#include<cstdio>
#include<cstdlib>
#include<fstream>
#include<sstream>
#include<algorithm>

void sixdof_brain_net::set(const std::vector<double> &genes, bool learn, unsigned long long seed)
{
    g_ = genes;
    g_.resize(n_genes,0.0);
    dC_.assign(nz*(nh + 1),0.0);
    e_.assign(nz*(nh + 1),0.0);
    std::fill(h_,h_+nh,0.0);
    rm_ = 0.0;
    learn_ = learn;
    first_ = true;
    s_ = seed*2862933555777941757ULL + 3037000493ULL;
}

double sixdof_brain_net::gauss()
{
    // xorshift64*, twelve uniform numbers (the same bits on every machine and rank)
    double u = -6.0;
    for(int k=0; k<12; ++k)
    {
        s_ ^= s_>>12;
        s_ ^= s_<<25;
        s_ ^= s_>>27;
        u += double((s_*2685821657736338717ULL)>>11)/9007199254740992.0;
    }
    return u;
}

void sixdof_brain_net::decide(const double *x, double r, double &turn, double &speed)
{
    const double *A = g_.data(), *B = A + nh*nx, *C = B + nh*nh, *L = C + nz*(nh + 1);
    // the genes of the learning: its rate 0-0.5, the size of the trials 0-0.5, how long a trial is remembered 0-0.95
    auto sig = [](double q) {return 1.0/(1.0 + std::exp(-q));};
    const double eta = 0.5*sig(L[0] - 2.0), sx = 0.5*sig(L[1] - 2.0), la = 0.95*sig(L[2]);

    if(learn_ && !first_)
    {
        for(size_t k=0; k<dC_.size(); ++k)
        dC_[k] = std::max(-2.0, std::min(2.0, dC_[k] + eta*(r - rm_)*e_[k]));
        rm_ += 0.1*(r - rm_);
    }
    first_ = false;

    double h[nh + 1];
    for(int i=0; i<nh; ++i)
    {
        double s = 0.0;
        for(int j=0; j<nx; ++j) s += A[i*nx + j]*x[j];
        for(int j=0; j<nh; ++j) s += B[i*nh + j]*h_[j];
        h[i] = std::tanh(s);
    }
    h[nh] = 1.0;
    std::copy(h,h+nh,h_);

    double z[nz];
    for(int o=0; o<nz; ++o)
    {
        z[o] = 0.0;
        for(int j=0; j<=nh; ++j)
        z[o] += (C[o*(nh + 1) + j] + dC_[o*(nh + 1) + j])*h[j];
        if(learn_)
        {
            const double xi = sx*gauss();
            z[o] += xi;
            for(int j=0; j<=nh; ++j)
            e_[o*(nh + 1) + j] = la*e_[o*(nh + 1) + j] + (sx>0.0 ? xi/sx : 0.0)*h[j];
        }
    }
    turn = std::tanh(z[0]);
    speed = 1.15 + 0.85*std::tanh(z[1]);
}

double sixdof_brain_net::learnt() const
{
    double s = 0.0;
    for(double d : dC_) s += d*d;
    return dC_.empty() ? 0.0 : std::sqrt(s/double(dC_.size()));
}

bool sixdof_brain_net::read(const std::string &file, std::vector<double> &g, std::string &msg)
{
    std::ifstream in(file);
    if(!in.good())
    {
        msg = file + " not found";
        return false;
    }
    g.clear();
    std::string line;
    int d[3] = {0,0,0};
    bool head = false;
    while(std::getline(in,line))
    {
        std::istringstream s(line);
        std::string k;
        if(!(s>>k) || k[0]=='#')
        continue;
        if(k=="net")
        {
            head = bool(s>>d[0]>>d[1]>>d[2]);
            continue;
        }
        double v = std::strtod(k.c_str(),nullptr);
        do g.push_back(v);
        while(s>>v);
    }
    if(!head || d[0]!=nx || d[1]!=nh || d[2]!=nz || g.size()!=size_t(n_genes))
    {
        msg = file + ": not a network of " + std::to_string(nx) + " senses, " + std::to_string(nh) + " neurons and " + std::to_string(nz) + " outputs with "
            + std::to_string(n_genes) + " genes";
        return false;
    }
    return true;
}

bool sixdof_brain_net::write(const std::string &file, const std::vector<double> &g, const std::string &note)
{
    std::ofstream f(file);
    if(!f.good())
    return false;
    f<<"# the learnt goal of a fish brain (X 213, 6DOF_brain_net.h): "<<note<<std::endl<<"net "<<nx<<" "<<nh<<" "<<nz<<std::endl;
    char b[40];
    for(size_t k=0; k<g.size(); ++k)
    {
        std::snprintf(b,sizeof(b),"%.17g%s",g[k],(k%8==7 || k+1==g.size()) ? "\n" : " ");
        f<<b;
    }
    return true;
}

void sixdof_brain_net::state(std::vector<double> &v) const
{
    v.push_back(on() ? 1.0 : 0.0);
    if(!on())
    return;
    v.insert(v.end(), dC_.begin(), dC_.end());
    v.insert(v.end(), e_.begin(), e_.end());
    v.insert(v.end(), h_, h_+nh);
    v.push_back(rm_);
    v.push_back(first_ ? 1.0 : 0.0);
    v.push_back(double(s_>>32));                             // (a double holds 53 bits)
    v.push_back(double(s_&0xffffffffULL));
}

bool sixdof_brain_net::restore(const std::vector<double> &v, size_t &k)
{
    if(k>=v.size())
    return false;
    const bool was = v[k++]!=0.0;
    if(!was)
    return true;
    const size_t n = nz*(nh + 1);
    if(v.size()<k + 2*n + nh + 4)
    return false;
    std::vector<double> a(v.begin()+k, v.begin()+k+n), b(v.begin()+k+n, v.begin()+k+2*n);
    k += 2*n;
    if(on()) {dC_ = a; e_ = b;}
    for(int i=0; i<nh; ++i) h_[i] = v[k++];
    rm_ = v[k++];
    first_ = v[k++]!=0.0;
    s_ = ((unsigned long long)(v[k])<<32) | (unsigned long long)(v[k+1]);
    k += 2;
    return true;
}
