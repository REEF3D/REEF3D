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

#include"seastate_transfer.h"
#include"seastate_dispersion.h"
#include"seastate_grid.h"
#include<algorithm>
#include<cmath>
#include<cstdint>
#include<cstring>

namespace
{
    const double pi = 3.14159265358979323846;

    // the share of the incident energy below which the loss of a cell is that of its surroundings
    const double loss_eps = 0.05;

    // a cell with its centre on the edge of the box is inside whatever the rounding [spacing of the points]
    const double edge_eps = 1.0e-6;

    // 1-|j|^2 up to which a component of version 2 is one wave: the mean over a cell of a curved wave stays a little below 1
    const double one_wave = 0.06;

    template<class T> bool get(std::ifstream &in, T *v, size_t n)
    {
        in.read(reinterpret_cast<char*>(v),std::streamsize(n*sizeof(T)));
        return bool(in);
    }
}

bool seastate_transfer::open(const std::string &name, std::string &err)
{
    fname = name;
    std::ifstream in(name,std::ios::binary);

    if(!in)
    {
    err = "cannot open "+name+" (tools/fnpf_transfer.py writes it)";
    return false;
    }

    char tag[4];
    int32_t h[6];
    double v[10];

    if(!get(in,tag,4) || std::memcmp(tag,"R3KT",4)!=0 || !get(in,h,6) || h[0]<1 || h[0]>2)
    {
    err = name+" is not a transfer function file of version 1 or 2";
    return false;
    }

    ver = h[0];

    nx = h[1];
    ny = h[2];
    nf = h[3];
    nd = h[4];
    const int nref = h[5];

    if(nx<2 || ny<2 || nf<1 || nd<1 || nref<1 || nx>1000000 || ny>1000000 || nf>10000 || nd>10000 || nref>1000000 || !get(in,v,10))
    {
    err = name+": the header is out of range";
    return false;
    }

    x0 = v[0]; y0 = v[1]; dx = v[2]; dy = v[3]; alpha = v[4];
    f0 = v[5]; df = v[6]; th0 = v[7]; dth = v[8]; h0 = v[9];

    if(!(dx>0.0) || !(dy>0.0) || !(df>0.0) || !(f0>0.0) || !(dth>0.0) || !(h0>=0.0) || double(nd)*dth>2.0*pi*(1.0+1.0e-9))
    {
    err = name+": the spacing, the frequencies, the directions or the depth are out of range";
    return false;
    }

    zlev = hsmax = 0.0;
    if(ver>1)
    {
        double q[2];
        if(!get(in,q,2) || !std::isfinite(q[0]) || !(q[1]>=0.0))
        {
        err = name+": the water level or the largest Hs is out of range";
        return false;
        }
    zlev = q[0];
    hsmax = q[1];
    }

    std::vector<double> r(size_t(nref)*2);
    if(!get(in,r.data(),r.size()))
    {
    err = name+": the reference points are missing";
    return false;
    }

    xref.resize(nref);
    yref.resize(nref);
    for(int n=0; n<nref; ++n)
    {
    xref[n] = r[2*size_t(n)];
    yref[n] = r[2*size_t(n)+1];
    }

    data = in.tellg();
    in.seekg(0,std::ios::end);
    const std::streamoff need = data + std::streamoff(nx)*ny*(ver+(ver+1)*std::streamoff(nf)*nd)*4;

    if(std::streamoff(in.tellg())!=need)
    {
    err = name+": the size of the file does not fit its header";
    return false;
    }

    return true;
}

bool seastate_transfer::map(const std::vector<double> &xf, const std::vector<double> &yf, const std::function<bool(int,int)> &use,
                            const std::function<bool(int,int)> &ring, std::string &err)
{
    ni = int(xf.size())-1;
    nj = int(yf.size())-1;
    cell.assign(size_t(ni)*nj,-1);
    wc.clear();
    xc.clear();
    yc.clear();
    lossr.clear();
    K2.clear();
    Ct.clear();
    St.clear();
    dK.clear();

    const size_t nc = size_t(nf)*nd, rec = size_t(ver)+size_t(ver+1)*nc;
    const double ca = std::cos(alpha), sa = std::sin(alpha);

    std::ifstream in(fname,std::ios::binary);
    if(!in)
    {
    err = "cannot open "+fname;
    return false;
    }

    // the points of the file in every cell: number, the sum of w and of w |K|^2, w |K|^2 cos, w |K|^2 sin
    std::vector<int> npt(cell.size(),0);
    std::vector<float> row(rec*size_t(ny));

    auto find = [&](double X, double Y, int &i, int &j)
    {
        if(X<xf.front() || X>=xf.back() || Y<yf.front() || Y>=yf.back())
        return false;
        i = int(std::upper_bound(xf.begin(),xf.end(),X)-xf.begin())-1;
        j = int(std::upper_bound(yf.begin(),yf.end(),Y)-yf.begin())-1;
        return use(i,j);
    };

    auto newslot = [&](size_t c)
    {
        cell[c] = long(wc.size());
        wc.push_back(0.0f);
        dK.push_back(0.0f);
        xc.push_back(0.5*(xf[c/size_t(nj)]+xf[c/size_t(nj)+1]));
        yc.push_back(0.5*(yf[c%size_t(nj)]+yf[c%size_t(nj)+1]));
        K2.resize(K2.size()+nc,0.0f);
        Ct.resize(Ct.size()+nc,0.0f);
        St.resize(St.size()+nc,0.0f);
    };

    auto add = [&](long s, const float *q, float f)
    {
        const float w = q[0]*f;
        wc[s] += w;
        const float *k = q+ver, *t = k+nc;
        float *a = &K2[size_t(s)*nc], *b = &Ct[size_t(s)*nc], *d = &St[size_t(s)*nc];
            if(ver>1)
            {
            const float *u = t+nc;
            dK[s] += w*q[1];
                for(size_t c=0; c<nc; ++c)
                {
                const float e = w*k[c];
                a[c] += e;
                b[c] += e*t[c];
                d[c] += e*u[c];
                }
            return;
            }
        for(size_t c=0; c<nc; ++c)
        {
        const float e = w*k[c];
        a[c] += e;
        b[c] += e*std::cos(t[c]);
        d[c] += e*std::sin(t[c]);
        }
    };

    // the number of points per cell first, no reading
    std::vector<char> need(nx,0);
    for(int a=0; a<nx; ++a)
    for(int b=0; b<ny; ++b)
    {
    int i,j;
        if(find(x0+ca*a*dx-sa*b*dy,y0+sa*a*dx+ca*b*dy,i,j))
        {
        ++npt[size_t(i)*nj+j];
        need[a] = 1;
        }
    }

    // cells with 4 points or more: the mean over them
    for(int a=0; a<nx; ++a)
    if(need[a])
    {
    bool any = false;
        for(int b=0; b<ny && !any; ++b)
        {
        int i,j;
        any = find(x0+ca*a*dx-sa*b*dy,y0+sa*a*dx+ca*b*dy,i,j) && npt[size_t(i)*nj+j]>=4;
        }
        if(!any)
        continue;

        in.seekg(data + std::streamoff(a)*std::streamoff(row.size())*4);
        if(!get(in,row.data(),row.size()))
        {
        err = fname+": cannot be read";
        return false;
        }

        for(int b=0; b<ny; ++b)
        {
        int i,j;
        const float *q = &row[rec*size_t(b)];
            if(q[0]>0.0f && find(x0+ca*a*dx-sa*b*dy,y0+sa*a*dx+ca*b*dy,i,j))
            {
            const size_t c = size_t(i)*nj+j;
                if(npt[c]<4)
                continue;
            if(cell[c]<0)
            newslot(c);
            add(cell[c],q,1.0f/float(npt[c]));
            }
        }
    }

    // the others: bilinear at the centre of the cell, the rows of the file kept two at a time
    std::vector<std::vector<size_t>> of(nx);
    std::vector<size_t> edge;

    // the centre of the cell in the points of the file, outside the box the nearest point of its edge (false)
    auto place = [&](int i, int j, double &u, double &v)
    {
        const double X = 0.5*(xf[i]+xf[i+1])-x0, Y = 0.5*(yf[j]+yf[j+1])-y0;
        u = (ca*X+sa*Y)/dx;
        v = (-sa*X+ca*Y)/dy;
        const double u1 = std::min(std::max(u,0.0),double(nx-1)), v1 = std::min(std::max(v,0.0),double(ny-1));
        const bool in = (std::fabs(u1-u)<=edge_eps && std::fabs(v1-v)<=edge_eps);
        u = u1;
        v = v1;
        return in;
    };

    for(int i=0; i<ni; ++i)
    for(int j=0; j<nj; ++j)
    {
    const size_t c = size_t(i)*nj+j;
        if(npt[c]>=4 || !use(i,j))
        continue;
    double u, v;
    const bool in = place(i,j,u,v);
        if(!in && !ring(i,j))
        continue;
        if(!in)
        edge.push_back(c);
    of[std::min(int(u),nx-2)].push_back(c);
    }

    std::vector<float> row2(row.size());
    int have = -1;
    for(int a=0; a<nx-1; ++a)
    if(!of[a].empty())
    {
        if(have==a)
        row.swap(row2);
        else
        {
        in.seekg(data + std::streamoff(a)*std::streamoff(row.size())*4);
        if(!get(in,row.data(),row.size()))
        {
        err = fname+": cannot be read";
        return false;
        }
        }
        in.seekg(data + std::streamoff(a+1)*std::streamoff(row.size())*4);
        if(!get(in,row2.data(),row2.size()))
        {
        err = fname+": cannot be read";
        return false;
        }
    have = a+1;

        for(size_t c : of[a])
        {
        const int i = int(c/size_t(nj)), j = int(c%size_t(nj));
        double u, v;
        place(i,j,u,v);
        const int b = std::min(int(v),ny-2);
        const float fu = float(u-a), fv = float(v-b);
        const float *q[4] = {&row[rec*size_t(b)],&row[rec*size_t(b+1)],&row2[rec*size_t(b)],&row2[rec*size_t(b+1)]};
        const float f[4] = {(1.0f-fu)*(1.0f-fv),(1.0f-fu)*fv,fu*(1.0f-fv),fu*fv};

            for(int s=0; s<4; ++s)
            if(q[s][0]*f[s]>0.0f)
            {
            if(cell[c]<0)
            newslot(c);
            add(cell[c],q[s],f[s]);
            }
        }
    }

    // sums -> means, the direction as a unit vector
    for(size_t s=0; s<wc.size() && ver>1; ++s)
    {
    dK[s] /= wc[s];
        for(size_t c=s*nc; c<(s+1)*nc; ++c)
        {
        const float r = K2[c]>0.0f ? 1.0f/std::max(K2[c],std::sqrt(Ct[c]*Ct[c]+St[c]*St[c])) : 0.0f;
        K2[c] /= wc[s];
        Ct[c] *= r;
        St[c] *= r;
        }
    }

    for(size_t s=0; s<wc.size() && ver==1; ++s)
    for(size_t c=s*nc; c<(s+1)*nc; ++c)
    {
    const float r = std::sqrt(Ct[c]*Ct[c]+St[c]*St[c]);
    K2[c] /= wc[s];
    Ct[c] = r>0.0f ? Ct[c]/r : 1.0f;
    St[c] = r>0.0f ? St[c]/r : 0.0f;
    }

    // the ring only feeds the companion solution
    for(size_t c : edge)
    if(cell[c]>=0)
    wc[size_t(cell[c])] = 0.0f;

    return true;
}

bool seastate_transfer::same(const seastate_transfer &o) const
{
    auto eq = [](double a, double b, double s) {return std::fabs(a-b)<=1.0e-6*s;};
    return ver==o.ver && nx==o.nx && ny==o.ny && nf==o.nf && nd==o.nd && eq(x0,o.x0,dx) && eq(y0,o.y0,dy) && eq(dx,o.dx,dx)
           && eq(dy,o.dy,dy) && eq(alpha,o.alpha,1.0) && eq(f0,o.f0,df) && eq(df,o.df,df) && eq(th0,o.th0,dth) && eq(dth,o.dth,dth);
}

void seastate_transfer::blend(const seastate_transfer &A, const seastate_transfer &B, double a)
{
    const float fa = float(1.0-a), fb = float(a);
    const size_t nc = size_t(nf)*nd;

    zlev = (1.0-a)*A.zlev + a*B.zlev;
    h0 = (1.0-a)*A.h0 + a*B.h0;
    hsmax = (A.hsmax>0.0 && B.hsmax>0.0) ? (1.0-a)*A.hsmax + a*B.hsmax : std::max(A.hsmax,B.hsmax);
    ni = A.ni;
    nj = A.nj;
    cell.assign(A.cell.size(),-1);
    wc.clear();
    dK.clear();
    xc.clear();
    yc.clear();
    lossr.clear();
    long n = 0;
    for(size_t c=0; c<cell.size(); ++c)
    if(A.cell[c]>=0 || B.cell[c]>=0)
    cell[c] = n++;
    K2.assign(size_t(n)*nc,0.0f);
    Ct.assign(size_t(n)*nc,0.0f);
    St.assign(size_t(n)*nc,0.0f);

    for(size_t c=0; c<cell.size(); ++c)
    if(cell[c]>=0)
    {
    const long p = A.cell[c], q = B.cell[c];
    const bool both = (p>=0 && q>=0 && fa>0.0f && fb>0.0f);
    const bool first = p>=0 && (q<0 || fa>0.0f);
    const seastate_transfer &M = first ? A : B;
    const long m = first ? p : q;
    wc.push_back((p>=0 ? fa*A.wc[p] : 0.0f) + (q>=0 ? fb*B.wc[q] : 0.0f));
    dK.push_back(both ? fa*A.dK[p]+fb*B.dK[q] : M.dK[m]);
    xc.push_back(M.xc[m]);
    yc.push_back(M.yc[m]);

    float *k = &K2[size_t(cell[c])*nc], *x = &Ct[size_t(cell[c])*nc], *y = &St[size_t(cell[c])*nc];
        for(size_t s=0; s<nc; ++s)
        {
            if(!both)
            {
            k[s] = M.K2[size_t(m)*nc+s];
            x[s] = M.Ct[size_t(m)*nc+s];
            y[s] = M.St[size_t(m)*nc+s];
            continue;
            }
        const float ea = fa*A.K2[size_t(p)*nc+s], eb = fb*B.K2[size_t(q)*nc+s];
        k[s] = ea+eb;
            if(k[s]>0.0f)
            {
            x[s] = (ea*A.Ct[size_t(p)*nc+s]+eb*B.Ct[size_t(q)*nc+s])/k[s];
            y[s] = (ea*A.St[size_t(p)*nc+s]+eb*B.St[size_t(q)*nc+s])/k[s];
            }
        }
    }
}

void seastate_transfer::flow(double U0, double V0, const std::vector<float> &U, const std::vector<float> &V, const std::vector<float> &d)
{
    u0 = U0;
    v0 = V0;
    Uc.assign(wc.size(),0.0f);
    Vc = Dc = Uc;
    for(size_t n=0; n<cell.size(); ++n)
    if(cell[n]>=0)
    {
    Uc[cell[n]] = U[n];
    Vc[cell[n]] = V[n];
    Dc[cell[n]] = d[n];
    }
}

void seastate_transfer::incident(const seastate_grid &g, const std::vector<double> &Ein)
{
    const int sub = 8;
    const double r = std::sqrt(g.ratio);
    pl.assign(g.nsig,std::vector<part>());
    covered.assign(g.nbin,0.0);
    ecov.assign(g.nsig,0.0);
    share.assign(g.nsig,0.0);
    mk = mt = 0.0;

    // the share of direction m on the directions of K: linear between them, the sector ends half a step outside
    std::vector<double> b(size_t(g.ndir)*nd,0.0);
    for(int m=0; m<g.ndir; ++m)
    for(int s=0; s<sub; ++s)
    {
    const double th = g.theta[m] + ((double(s)+0.5)/sub-0.5)*g.dth[m];
    double u = std::remainder(th-th0-0.5*double(nd-1)*dth,2.0*pi)/dth + 0.5*double(nd-1);
        if(u<-0.5 || u>double(nd)-0.5)
        continue;
    u = std::min(std::max(u,0.0),double(nd-1));
    const int k = std::min(int(u),std::max(nd-2,0));
    const double f = u-double(k);
    b[size_t(m)*nd+k] += (1.0-f)/sub;
    if(k+1<nd)
    b[size_t(m)*nd+k+1] += f/sub;
    }

    std::vector<double> bm(g.ndir,0.0);         // the share of direction m in the sector
    for(int m=0; m<g.ndir; ++m)
    for(int k=0; k<nd; ++k)
    bm[m] += b[size_t(m)*nd+k];

    std::vector<double> ek(nd), a(nf);

    // with a current at the reference points the absolute frequency depends on the direction
    for(int l=0; l<g.nsig && flows(); ++l)
    {
    std::vector<double> en(size_t(nf)*nd,0.0), eo(en.size(),0.0);
    double et = 0.0, es = 0.0;
        for(int m=0; m<g.ndir; ++m)
        {
        const double e = Ein[size_t(l)*g.ndir+m]*g.dth[m], u = u0*g.costh[m]+v0*g.sinth[m];
        // that of the centre of the bin for its energy: without a change of the current it stays in the bin
        const double oc = g.sig[l]+seastate_wavenumber(g.sig[l],h0)*u;
        double al = 0.0;
        et += e;
            if(!(e>0.0) || !(bm[m]>0.0))
            continue;
            for(int s=0; s<sub; ++s)
            {
            const double f = g.f[l]/r + (g.f[l]*r-g.f[l]/r)*(double(s)+0.5)/sub, om = 2.0*pi*f + seastate_wavenumber(2.0*pi*f,h0)*u;
            double v = (om/(2.0*pi)-f0)/df;
                if(v<-0.5 || v>double(nf)-0.5)
                continue;
            v = std::min(std::max(v,0.0),double(nf-1));
            const int n = std::min(int(v),std::max(nf-2,0));
            al += 1.0/sub;
                for(int k=0; k<nd; ++k)
                for(int q=0; q<2; ++q)
                {
                const double w = e*b[size_t(m)*nd+k]*(q==0 ? 1.0-(v-n) : v-n)/sub;
                    if(!(w>0.0) || n+q>=nf)
                    continue;
                en[size_t(n+q)*nd+k] += w;
                eo[size_t(n+q)*nd+k] += w*oc;
                }
            }
        covered[size_t(l)*g.ndir+m] = al*bm[m]*Ein[size_t(l)*g.ndir+m];
        es += al*bm[m]*e;
        }
        for(size_t c=0; c<en.size(); ++c)
        if(en[c]>1.0e-7*et)
        pl[l].push_back({int(c),en[c],eo[c]/en[c]});
    ecov[l] = es;
    share[l] = et>0.0 ? es/et : 0.0;
    mk += es*g.dsig[l];
    mt += et*g.dsig[l];
    }

    for(int l=0; l<g.nsig && !flows(); ++l)
    {
    // the bin on the bands of K
    std::fill(a.begin(),a.end(),0.0);
    const double fl = g.f[l]/r, fh = g.f[l]*r;
    double al = 0.0;

        for(int s=0; s<sub; ++s)
        {
        double u = (fl + (fh-fl)*(double(s)+0.5)/sub - f0)/df;
            if(u<-0.5 || u>double(nf)-0.5)
            continue;
        u = std::min(std::max(u,0.0),double(nf-1));
        const int n = std::min(int(u),std::max(nf-2,0));
        const double f = u-double(n);
        a[n] += (1.0-f)/sub;
        if(n+1<nf)
        a[n+1] += f/sub;
        al += 1.0/sub;
        }

    double et = 0.0, es = 0.0;
    std::fill(ek.begin(),ek.end(),0.0);
        for(int m=0; m<g.ndir; ++m)
        {
        const double e = Ein[size_t(l)*g.ndir+m]*g.dth[m];
        et += e;
        for(int k=0; k<nd; ++k)
        ek[k] += e*b[size_t(m)*nd+k];
        }
    mt += et*g.dsig[l];

        if(!(al>0.0) || !(et>0.0))
        continue;

        for(int n=0; n<nf; ++n)
        for(int k=0; k<nd; ++k)
        {
        const double e = a[n]*ek[k];
        es += e;
        if(e>1.0e-7*et)
        pl[l].push_back({n*nd+k,e,0.0});
        }

    for(int m=0; m<g.ndir; ++m)
    covered[size_t(l)*g.ndir+m] = al*bm[m]*Ein[size_t(l)*g.ndir+m];
    ecov[l] = es;
    share[l] = es/et;
    mk += es*g.dsig[l];
    }
}

bool seastate_transfer::inside(double X, double Y) const
{
    const double ca = std::cos(alpha), sa = std::sin(alpha);
    const double u = (ca*(X-x0)+sa*(Y-y0))/dx, v = (-sa*(X-x0)+ca*(Y-y0))/dy;
    return u>=-edge_eps && v>=-edge_eps && u<=double(nx-1)+edge_eps && v<=double(ny-1)+edge_eps;
}

bool seastate_transfer::near(double X, double Y, double d) const
{
    const double ca = std::cos(alpha), sa = std::sin(alpha);
    const double u = ca*(X-x0)+sa*(Y-y0), v = -sa*(X-x0)+ca*(Y-y0);
    return u>=-d && v>=-d && u<=double(nx-1)*dx+d && v<=double(ny-1)*dy+d;
}

bool seastate_transfer::offshore(double X, double Y) const
{
    return std::cos(alpha)*(X-x0)+std::sin(alpha)*(Y-y0)<0.0;
}

void seastate_transfer::deposit(const seastate_grid &g, long s, int l, double f, float *o) const
{
    const size_t nc = size_t(nf)*nd;
    const float *k = &K2[size_t(s)*nc], *ct = &Ct[size_t(s)*nc], *st = &St[size_t(s)*nc];
    const int nfull = g.uniform ? int(std::lround(2.0*pi/g.dtheta)) : g.ndir;

    for(const part &q : pl[l])
    {
    double e = f*q.e*double(k[q.c])/g.sig[l];
    double th = std::atan2(double(st[q.c]),double(ct[q.c]));

    // version 2: the incident wave of the component, a, and one other wave (the one diffracted or reflected)
    double b = 0.0, tb = 0.0;
        if(ver>1 && g.uniform && g.ndir==nfull)
        {
        const double x = ct[q.c], y = st[q.c], ti = th0+double(q.c%nd)*dth, c = std::cos(ti), s = std::sin(ti);
        const double up = 1.0-x*x-y*y, dn = 2.0*(1.0-x*c-y*s);
        const double a = up>one_wave ? std::min(up/std::max(dn,1.0e-12),1.0) : 0.0;
            if(a>0.0)
            {
            b = (1.0-a)*e;
            tb = std::atan2(y-a*s,x-a*c);
            e *= a;
            th = ti;
            }
        }

    for(int s=0; s<2; ++s, e=b, th=tb)
    {
        if(s==1 && !(b>0.0))
        break;

        // uniform directions: shared between the two next to it; a compact sector (A 717) takes what lies
        // outside at its nearer end
        if(g.uniform)
        {
        double u = (th-g.theta0)/g.dtheta;
        u -= double(nfull)*std::floor(u/double(nfull));
        int m1 = int(u);
        const double r = u-double(m1);
        m1 %= nfull;
        const int m2 = (m1+1)%nfull;
        auto in = [&](int m) {return m<g.ndir ? m : (m-(g.ndir-1)<=nfull-m ? g.ndir-1 : 0);};
        o[in(m1)] += float(e*(1.0-r)/g.dth[0]);
        o[in(m2)] += float(e*r/g.dth[0]);
        }
        else
        {
        const int m = g.direction_bin(th);
        o[m] += float(e/g.dth[m]);
        }
    }
    }
}

// with a current: the energy of a wave of the absolute frequency om goes to the two bins next to the intrinsic frequency that it
// has here, by its own direction; the two waves of a component as above
void seastate_transfer::deposit(const seastate_grid &g, long s, std::vector<float> &o) const
{
    const size_t nc = size_t(nf)*nd;
    const float *k = &K2[size_t(s)*nc], *ct = &Ct[size_t(s)*nc], *st = &St[size_t(s)*nc];
    const int nfull = g.uniform ? int(std::lround(2.0*pi/g.dtheta)) : g.ndir;
    const double U = Uc[size_t(s)], V = Vc[size_t(s)], d = Dc[size_t(s)];
    o.assign(g.nbin,0.0f);

    for(int l=0; l<g.nsig; ++l)
    for(const part &q : pl[l])
    {
    double e[2] = {q.e*g.dsig[l]*double(k[q.c]),0.0}, th[2] = {std::atan2(double(st[q.c]),double(ct[q.c])),0.0};
        if(!(e[0]>0.0))
        continue;
        if(g.uniform && g.ndir==nfull)
        {
        const double x = ct[q.c], y = st[q.c], ti = th0+double(q.c%nd)*dth, c = std::cos(ti), z = std::sin(ti);
        const double up = 1.0-x*x-y*y, dn = 2.0*(1.0-x*c-y*z);
        const double a = up>one_wave ? std::min(up/std::max(dn,1.0e-12),1.0) : 0.0;
            if(a>0.0)
            {
            e[1] = (1.0-a)*e[0];
            th[1] = std::atan2(y-a*z,x-a*c);
            e[0] *= a;
            th[0] = ti;
            }
        }

        for(int n=0; n<2; ++n)
        if(e[n]>0.0)
        {
        const double sig = seastate_intrinsic(q.om,d,U*std::cos(th[n])+V*std::sin(th[n]));
        const double w = std::min(std::max(std::log(sig/g.sig[0])/std::log(g.ratio),0.0),double(g.nsig-1));
        const int l0 = std::min(int(w),g.nsig-2);
            for(int a=0; a<2; ++a)
            {
            const int lb = l0+a;
            const double E = e[n]*(a==0 ? 1.0-(w-l0) : w-l0)/(g.sig[lb]*g.dsig[lb]);
                if(!(E>0.0))
                continue;
                if(g.uniform)
                {
                double u = (th[n]-g.theta0)/g.dtheta;
                u -= double(nfull)*std::floor(u/double(nfull));
                int m1 = int(u);
                const double r = u-double(m1);
                m1 %= nfull;
                const int m2 = (m1+1)%nfull;
                auto in = [&](int m) {return m<g.ndir ? m : (m-(g.ndir-1)<=nfull-m ? g.ndir-1 : 0);};
                o[g.bin(lb,in(m1))] += float(E*(1.0-r)/g.dth[0]);
                o[g.bin(lb,in(m2))] += float(E*r/g.dth[0]);
                }
                else
                {
                const int m = g.direction_bin(th[n]);
                o[g.bin(lb,m)] += float(E/g.dth[m]);
                }
            }
        }
    }
}

bool seastate_transfer::waves(const seastate_grid &g, int i, int j, std::vector<float> &out) const
{
    out.assign(g.nbin,0.0f);

    const long s = slot(i,j);
    if(s<0)
    return false;

    if(flows())
    {
    deposit(g,s,out);
    return true;
    }

    for(int l=0; l<g.nsig; ++l)
    deposit(g,s,l,1.0,&out[g.bin(l,0)]);

    return true;
}

void seastate_transfer::loss_start(const seastate_grid &g, double X0, double Y0, double X1, double Y1)
{
    ln = 64;
    ls = std::max(std::max(X1-X0,Y1-Y0),1.0e-9)/double(ln);
    lx = X0;
    ly = Y0;
    loss_sum.assign(size_t(ln)*ln*(1+2*g.nsig),0.0);
}

void seastate_transfer::loss_add(const seastate_grid &g, int i, int j, double area, const float *N, const float *G)
{
    const long s = slot(i,j);
    if(s<0 || N==nullptr || G==nullptr)
    return;

    const int a = std::min(std::max(int((xc[s]-lx)/ls),0),ln-1), b = std::min(std::max(int((yc[s]-ly)/ls),0),ln-1);
    double *q = &loss_sum[(size_t(a)*ln+b)*(1+2*g.nsig)];
    q[0] += area;

    for(int l=0; l<g.nsig; ++l)
    {
    double en = 0.0, eg = 0.0;
        for(int m=0; m<g.ndir; ++m)
        {
        en += double(N[g.bin(l,m)])*g.dth[m];
        eg += double(G[g.bin(l,m)])*g.dth[m];
        }
    q[1+2*l] += area*std::min(en,eg);
    q[2+2*l] += area*eg;
    }
}

void seastate_transfer::loss_finish(const seastate_grid &g)
{
    const int nv = 1+2*g.nsig;

    // R at a point from the squares of a level (n*n, side d), linear between their centres
    auto at = [&](const std::vector<double> &R, int n, double d, double X, double Y, int l)
    {
    const double u = std::min(std::max((X-lx)/d-0.5,0.0),double(n-1)), v = std::min(std::max((Y-ly)/d-0.5,0.0),double(n-1));
    const int a = std::min(int(u),std::max(n-2,0)), b = std::min(int(v),std::max(n-2,0));
    const int a1 = std::min(a+1,n-1), b1 = std::min(b+1,n-1);
    const double fu = u-double(a), fv = v-double(b);
    return (1.0-fu)*((1.0-fv)*R[(size_t(a)*n+b)*g.nsig+l] + fv*R[(size_t(a)*n+b1)*g.nsig+l])
         + fu*((1.0-fv)*R[(size_t(a1)*n+b)*g.nsig+l] + fv*R[(size_t(a1)*n+b1)*g.nsig+l]);
    };

    // from the whole box down to the finest squares
    std::vector<double> R, Rc, S;
    int nc = 0;
        for(int n=1; n<=ln; n*=2)
        {
        const int r = ln/n;
        const double d = ls*double(r);
        S.assign(size_t(n)*n*nv,0.0);
            for(int a=0; a<ln; ++a)
            for(int b=0; b<ln; ++b)
            for(int v=0; v<nv; ++v)
            S[(size_t(a/r)*n+b/r)*nv+v] += loss_sum[(size_t(a)*ln+b)*nv+v];

        R.assign(size_t(n)*n*g.nsig,1.0);
            for(int a=0; a<n; ++a)
            for(int b=0; b<n; ++b)
            for(int l=0; l<g.nsig; ++l)
            {
            const double *q = &S[(size_t(a)*n+b)*nv];
            const double e = loss_eps*ecov[l]/g.sig[l];
            const double Rl = nc>0 ? at(Rc,nc,2.0*d,lx+(double(a)+0.5)*d,ly+(double(b)+0.5)*d,l) : 1.0;
            R[(size_t(a)*n+b)*g.nsig+l] = (q[0]>0.0 && e>0.0) ? (q[1+2*l]/q[0]+e*Rl)/(q[2+2*l]/q[0]+e) : Rl;
            }
        Rc = R;
        nc = n;
        }

    lossr.resize(wc.size()*g.nsig);
    for(size_t s=0; s<wc.size(); ++s)
    for(int l=0; l<g.nsig; ++l)
    lossr[s*g.nsig+l] = float(at(R,ln,ls,xc[s],yc[s],l));
}

void seastate_transfer::merge(const seastate_grid &g, int i, int j, const float *N, const float *G, const float *Nout, double hlim, std::vector<float> &out) const
{
    const long s = slot(i,j);
    if(!covers(i,j) || G==nullptr)
    {
    out.assign(Nout,Nout+g.nbin);
    return;
    }

    out.assign(N,N+g.nbin);

    const float w = wc[s];
    std::vector<float> ew;
    if(flows())
    deposit(g,s,ew);

    for(int l=0; l<g.nsig; ++l)
    {
        if(pl[l].empty() && !flows())
        continue;

    float *o = &out[g.bin(l,0)];
    const float *n = &N[g.bin(l,0)], *c = &G[g.bin(l,0)];

    // the energy of the frequency in SEASTATE and of the waves K stands for, and the bins with more than those
    double en = 0.0, eg = 0.0, ep = 0.0;
        for(int m=0; m<g.ndir; ++m)
        {
        en += double(n[m])*g.dth[m];
        eg += double(c[m])*g.dth[m];
        ep += std::max(double(n[m])-double(c[m]),0.0)*g.dth[m];
        }
    const double eps = loss_eps*ecov[l]/g.sig[l];
    const double R = lossr.empty() ? 1.0 : double(lossr[size_t(s)*g.nsig+l]);
    const double low = eg+eps>0.0 ? (std::min(en,eg)+eps*R)/(eg+eps) : R;
    const double more = (en>eg && ep>0.0) ? (en-eg)/ep : 0.0;

        for(int m=0; m<g.ndir; ++m)
        o[m] = float(more*std::max(double(n[m])-double(c[m]),0.0));

        if(flows())
        {
            for(int m=0; m<g.ndir; ++m)
            o[m] += float(low)*ew[g.bin(l,m)];
        continue;
        }
    deposit(g,s,l,low,o);
    }

    // breaking: Hs <= hlim
    if(hlim>0.0)
    {
    double m0 = 0.0;
        for(int l=0; l<g.nsig; ++l)
        {
        double e = 0.0;
        for(int m=0; m<g.ndir; ++m)
        e += double(out[g.bin(l,m)])*g.dth[m];
        m0 += e*g.sig[l]*g.dsig[l];
        }
    const double lim = hlim*hlim/16.0;
        if(m0>lim)
        for(float &v : out)
        v *= float(lim/m0);
    }

    // the edge of the box: over to the spectrum around it
    if(w<1.0f)
    for(int b=0; b<g.nbin; ++b)
    out[b] = w*out[b] + (1.0f-w)*Nout[b];
}
