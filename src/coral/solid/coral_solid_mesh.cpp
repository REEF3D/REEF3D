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
#include"coral/solid/coral_solid_mesh.h"
#include"coral/solid/coral_fem_solid.h"
#include<algorithm>
#include<cmath>
#include<istream>
#include<map>
#include<sstream>
#include<stdexcept>
#include<unordered_map>

namespace coral
{

void tet10_derivatives(double r, double s, double t, Eigen::Matrix<double,10,3> &dN)
{
    // barycentric coordinates l0 = 1 - r - s - t, l1 = r, l2 = s, l3 = t; corners l (2 l - 1), edges 4 la lb
    const double l[4] = {1.0 - r - s - t, r, s, t};
    static const double dl[4][3] = {{-1,-1,-1}, {1,0,0}, {0,1,0}, {0,0,1}};
    static const int e[6][2] = {{0,1}, {1,2}, {2,0}, {0,3}, {1,3}, {2,3}};
    for(int d=0; d<3; ++d)
    {
        for(int a=0; a<4; ++a) dN(a, d) = (4.0*l[a] - 1.0)*dl[a][d];
        for(int k=0; k<6; ++k) dN(4+k, d) = 4.0*(l[e[k][0]]*dl[e[k][1]][d] + l[e[k][1]]*dl[e[k][0]][d]);
    }
}

solid_mesh solid_mesh::from(const fem_solid &f)
{
    solid_mesh s;
    s.X.resize(f.nnode());
    s.mass.resize(f.nnode());
    for(int i=0; i<f.nnode(); ++i) {s.X[i] = f.ref_pos(i); s.mass[i] = f.mass(i);}
    for(int k=0; k<f.material_count(); ++k)
    {
        const fem_solid::material &m = f.mat(k);
        s.materials.push_back({m.name, m.rho, m.E, m.nu, m.type==fem_solid::MAT_J2 ? m.sigy : 0.0});
    }
    for(int e=0; e<f.nelem(); ++e)
    {
        element q;
        q.n.fill(-1);
        for(int a=0; a<8; ++a) q.n[a] = f.elem(e).n[a];
        q.mat = f.elem(e).mat;
        q.regular = f.elem(e).geo < 0;
        s.elements.push_back(q);
    }
    for(const auto &q : f.surface()) s.faces.push_back({q.n[0], q.n[1], q.n[2], q.n[3]});
    s.h = f.hmin();
    return s;
}

namespace
{
    // node tags and element node tags of a Gmsh file
    struct gmsh_file
    {
        std::unordered_map<long,int> node;
        std::vector<Vec3> X;
        std::vector<std::pair<int,std::vector<long>>> vol;      // type, nodes
    };
    int nodes_of(int type)
    {
        static const std::map<int,int> n = {{1,2},{2,3},{3,4},{4,4},{5,8},{6,6},{7,5},{8,3},{9,6},{10,9},{11,10},{12,27},{13,18},{14,14},{15,1},
                                            {16,8},{17,20},{18,15},{19,13}};
        const auto i = n.find(type);
        return i==n.end() ? -1 : i->second;
    }
    [[noreturn]] void bad(const std::string &s) {throw std::runtime_error("Gmsh file: " + s);}
    bool volume(int type) {return (type >= 4 && type <= 7) || (type >= 11 && type <= 14) || (type >= 17 && type <= 19);}

    gmsh_file read_file(std::istream &in)
    {
        gmsh_file g;
        double version = 0.0;
        std::string w;
        const auto end = [&](const char *s) {in>>w; if(w != s) bad(std::string("'") + s + "' expected, found '" + w + "'");};
        while(in>>w)
        {
            if(w=="$MeshFormat")
            {
                int type = 0, size = 0;
                in>>version>>type>>size;
                if(type != 0) bad("binary; write it as text (Mesh.Binary = 0)");
                if(!(std::fabs(version - 2.2) < 0.15 || (version > 4.05 && version < 4.25))) bad("format " + std::to_string(version) + "; 2.2, 4.1 and 4.2 are read");
                end("$EndMeshFormat");
            }
            else if(w=="$Nodes" && version < 3.0)
            {
                long n = 0, tag;
                in>>n;
                for(long i=0; i<n; ++i) {Vec3 x; in>>tag>>x(0)>>x(1)>>x(2); g.node[tag] = (int)g.X.size(); g.X.push_back(x);}
                end("$EndNodes");
            }
            else if(w=="$Nodes")
            {
                long nb = 0, n, lo, hi;
                in>>nb>>n>>lo>>hi;
                for(long b=0; b<nb; ++b)
                {
                    int dim, tag, par;
                    long k;
                    in>>dim>>tag>>par>>k;
                    if(!in) bad("nodes cannot be read");
                    std::vector<long> t(k);
                    for(long &q : t) in>>q;
                    for(long q : t)
                    {
                        Vec3 x;
                        in>>x(0)>>x(1)>>x(2);
                        for(int d=0; par && d<dim; ++d) {double u; in>>u;}
                        g.node[q] = (int)g.X.size();
                        g.X.push_back(x);
                    }
                }
                end("$EndNodes");
            }
            else if(w=="$Elements" && version < 3.0)
            {
                long n = 0, tag;
                in>>n;
                for(long i=0; i<n && in; ++i)
                {
                    int type, nt, dummy;
                    in>>tag>>type>>nt;
                    for(int k=0; k<nt; ++k) in>>dummy;
                    const int nn = nodes_of(type);
                    if(nn < 0) bad("element type " + std::to_string(type));
                    std::vector<long> v(nn);
                    for(long &q : v) in>>q;
                    if(volume(type)) g.vol.emplace_back(type, v);
                }
                end("$EndElements");
            }
            else if(w=="$Elements")
            {
                long nb = 0, n, lo, hi;
                in>>nb>>n>>lo>>hi;
                for(long b=0; b<nb && in; ++b)
                {
                    int dim, tag, type;
                    long k, et;
                    in>>dim>>tag>>type>>k;
                    const int nn = nodes_of(type);
                    if(nn < 0) bad("element type " + std::to_string(type));
                    for(long i=0; i<k; ++i)
                    {
                        std::vector<long> v(nn);
                        in>>et;
                        for(long &q : v) in>>q;
                        if(volume(type)) g.vol.emplace_back(type, v);
                    }
                }
                end("$EndElements");
            }
            else if(!w.empty() && w[0]=='$')                        // sections that are not needed
            {
                const std::string e = "$End" + w.substr(1);
                while(in>>w && w != e) {}
            }
        }
        if(g.X.empty() || g.vol.empty()) bad("no volume elements (gmsh -3 -order 2)");
        return g;
    }
}

solid_mesh solid_mesh::read_gmsh(std::istream &in, const material &mt, double scale)
{
    const gmsh_file g = read_file(in);
    solid_mesh s;
    s.materials.push_back(mt);
    std::vector<int> num(g.X.size(), -1);                           // the nodes of volume elements only
    const auto node = [&](long tag)
    {
        const auto i = g.node.find(tag);
        if(i==g.node.end()) bad("an element has the unknown node " + std::to_string(tag));
        int &k = num[i->second];
        if(k < 0) {k = (int)s.X.size(); s.X.push_back(scale*g.X[i->second]);}
        return k;
    };
    s.h = 1.0e300;
    static const double xin[8] = {-1, 1, 1,-1,-1, 1, 1,-1}, eta[8] = {-1,-1, 1, 1,-1,-1, 1, 1}, zet[8] = {-1,-1,-1,-1, 1, 1, 1, 1};
    std::map<std::array<int,4>, std::pair<std::array<int,4>,int>> face;       // sorted corners: the face and how often
    std::map<std::pair<int,int>,int> mid;
    for(const auto &v : g.vol)
    {
        element q;
        q.n.fill(-1);
        if(v.first==4) bad("tetrahedra of first order are too stiff: mesh with 'gmsh -3 -order 2'");
        if(v.first != 5 && v.first != 11) bad("element type " + std::to_string(v.first) + "; tetrahedra of second order and 8-node hexahedra are read");
        q.nn = v.first==5 ? 8 : 10;
        for(int a=0; a<q.nn; ++a) q.n[a] = node(v.second[a]);
        if(q.nn==10) std::swap(q.n[8], q.n[9]);                     // Gmsh: edges 2-3, 1-3 at the end
        const int nc = q.nn==8 ? 8 : 4;
        // orientation: positive volume
        const auto x = [&](int a) {return s.X[q.n[a]];};
        if(q.nn==10 && (x(1) - x(0)).cross(x(2) - x(0)).dot(x(3) - x(0)) < 0.0)
        {
            std::swap(q.n[1], q.n[2]);                              // edges 0-1/2-0 and 1-3/2-3 change places
            std::swap(q.n[4], q.n[6]);
            std::swap(q.n[8], q.n[9]);
        }
        if(q.nn==8 && (x(1) - x(0)).cross(x(3) - x(0)).dot(x(4) - x(0)) < 0.0)
            for(int a=0; a<4; ++a) std::swap(q.n[a], q.n[a+4]);
        for(int a=0; a<nc; ++a)
            for(int b=0; b<a; ++b) s.h = std::min(s.h, (x(a) - x(b)).norm());
        // faces: those of one element only are the surface
        static const int ht[4][3] = {{0,2,1}, {0,1,3}, {1,2,3}, {0,3,2}};
        static const int hh[6][4] = {{0,4,7,3}, {1,2,6,5}, {0,1,5,4}, {3,7,6,2}, {0,3,2,1}, {4,5,6,7}};
        for(int f=0; f<(nc==8 ? 6 : 4); ++f)
        {
            std::array<int,4> c;
            for(int a=0; a<4; ++a) c[a] = nc==8 ? q.n[hh[f][a]] : a < 3 ? q.n[ht[f][a]] : -1;
            std::array<int,4> k = c;
            std::sort(k.begin(), k.end());
            auto &p = face[k];
            p.first = c;
            ++p.second;
        }
        if(q.nn==10)
        {
            static const int e[6][2] = {{0,1}, {1,2}, {2,0}, {0,3}, {1,3}, {2,3}};
            for(int k=0; k<6; ++k) mid[std::minmax(q.n[e[k][0]], q.n[e[k][1]])] = q.n[4+k];
        }
        s.elements.push_back(q);
    }
    // masses of the nodes: the diagonal of the consistent mass, scaled to the mass of the element (all positive)
    s.mass.assign(s.X.size(), 0.0);
    for(const element &q : s.elements)
    {
        double d[10] = {0.0}, V = 0.0;
        if(q.nn==8)
        {
            const double p = 1.0/std::sqrt(3.0);
            for(int k=0; k<8; ++k)
            {
                const double x = p*xin[k], y = p*eta[k], z = p*zet[k];
                Mat3 J = Mat3::Zero();
                double N[8];
                for(int a=0; a<8; ++a)
                {
                    N[a] = 0.125*(1.0 + xin[a]*x)*(1.0 + eta[a]*y)*(1.0 + zet[a]*z);
                    J += s.X[q.n[a]]*Eigen::RowVector3d(0.125*xin[a]*(1.0 + eta[a]*y)*(1.0 + zet[a]*z), 0.125*eta[a]*(1.0 + xin[a]*x)*(1.0 + zet[a]*z),
                                                        0.125*zet[a]*(1.0 + xin[a]*x)*(1.0 + eta[a]*y));
                }
                const double w = J.determinant();
                V += w;
                for(int a=0; a<8; ++a) d[a] += w*N[a]*N[a];
            }
        }
        else
        {
            // the diagonal of a straight tetrahedron (int N^2: corners V/70, edges 8 V/105), the volume of the curved one
            const double p = 0.1381966011250105, r = 1.0 - 3.0*p;
            for(int k=0; k<4; ++k)
            {
                Eigen::Matrix<double,10,3> dN;
                tet10_derivatives(k==1 ? r : p, k==2 ? r : p, k==3 ? r : p, dN);
                Mat3 J = Mat3::Zero();
                for(int a=0; a<10; ++a) J += s.X[q.n[a]]*dN.row(a);
                V += J.determinant()/24.0;
            }
            for(int a=0; a<10; ++a) d[a] = a < 4 ? 1.0 : 16.0/3.0;
        }
        if(!(V > 0.0)) bad("an element is turned inside out");
        double sum = 0.0;
        for(int a=0; a<q.nn; ++a) sum += d[a];
        for(int a=0; a<q.nn; ++a) s.mass[q.n[a]] += mt.rho*V*d[a]/sum;
    }
    std::vector<char> known(s.X.size(), 0);
    const auto middle = [&](int m, int a, int b) {if(!known[m]) {known[m] = 1; s.middles.push_back({m, a, b});}};
    for(const auto &f : face)
    {
        if(f.second.second != 1) continue;
        const std::array<int,4> &c = f.second.first;
        if(c[3] >= 0) {s.faces.push_back(c); continue;}
        const int a = c[0], b = c[1], d = c[2];
        const int ab = mid[std::minmax(a, b)], bd = mid[std::minmax(b, d)], da = mid[std::minmax(d, a)];
        middle(ab, a, b);
        middle(bd, b, d);
        middle(da, d, a);
        s.faces.push_back({a, ab, da, -1});
        s.faces.push_back({ab, b, bd, -1});
        s.faces.push_back({da, bd, d, -1});
        s.faces.push_back({ab, bd, da, -1});
    }
    return s;
}

}
