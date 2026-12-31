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

#include"coral/io/coral_vtp.h"
#include"coral/core/coral_model.h"
#include"coral/structure/coral_beam.h"
#include"coral/structure/coral_shell.h"
#include"coral/hydro/coral_sheet_fluid.h"
#include"coral/structure/coral_superelement.h"
#include"coral/solid/coral_breaking_solid.h"
#include"coral/solid/coral_solid_part.h"
#include"coral/mooring/coral_mooring.h"
#include"coral/aqua/coral_net.h"
#include"coral/aero/coral_lifting.h"
#include"coral/rock/coral_rock_bed.h"
#include<algorithm>
#include<array>
#include<fstream>
#include<iomanip>
#include<vector>

namespace coral
{

bool write_vtp(const model &m, const std::string &file, const Vec3 &origin)
{
    std::vector<Vec3> pts;
    std::vector<std::vector<int>> lines;
    std::vector<int> kind;
    std::vector<double> tension;            // per line and triangle
    std::vector<std::array<int,3>> tri;
    std::vector<double> fabric;
    for(const auto &b : m.bodies)
        pts.push_back(b.x);
    const int nverts = (int)pts.size();
    for(const auto &l : m.load_list)
    {
        if(const auto *be = dynamic_cast<const beam_element*>(l.get()))
        {
            Vec3 pa, pb;
            be->frame(m, pa, pb);
            const int i0 = (int)pts.size();
            pts.push_back(pa);
            pts.push_back(pb);
            lines.push_back({i0, i0+1});
            kind.push_back(1);
        }
        else if(const auto *se = dynamic_cast<const superelement*>(l.get()))
        {
            std::vector<Vec3> np;
            se->node_positions(m, np);
            const int i0 = (int)pts.size();
            pts.insert(pts.end(), np.begin(), np.end());
            for(const auto &e : se->elements())
            {
                lines.push_back({i0 + e.first, i0 + e.second});
                kind.push_back(3);
            }
        }
        else if(const auto *ms = dynamic_cast<const mooring_system*>(l.get()))
        {
            for(int k=0; k<ms->nlines(); ++k)
            {
                std::vector<int> ln;
                for(const Vec3 &p : ms->line_nodes(k))
                {
                    ln.push_back((int)pts.size());
                    pts.push_back(p);
                }
                lines.push_back(ln);
                kind.push_back(2);
            }
        }
        else if(const auto *ns = dynamic_cast<const net_system*>(l.get()))
        {
            const int i0 = (int)pts.size();
            for(int i=0; i<ns->nnodes(); ++i) pts.push_back(ns->position(m, i));
            tension.resize(lines.size(), 0.0);
            for(int b=0; b<ns->nbars(); ++b)
            {
                const auto &q = ns->bars()[b];
                lines.push_back({i0 + q.a, i0 + q.b});
                kind.push_back(ns->part_kind(q.part) == net_system::kind::net ? 5 : 6);
                tension.push_back(ns->twine_tension(m, b));
            }
            for(size_t k=0; k<ns->cloths().size(); ++k)
            {
                const auto &q = ns->cloths()[k];
                tri.push_back({i0 + q.n[0], i0 + q.n[1], i0 + q.n[2]});
                fabric.push_back(ns->fabric_force(m, (int)k));
            }
        }
    }
    tension.resize(lines.size(), 0.0);
    // shells: their cells as polygons (kind 4) with the displacement of the nodes, the largest von Mises stress and the
    // normal forces and moments of the cells, and the pressure of the water under them (fluid_sheet)
    std::vector<std::vector<int>> polys;
    std::vector<Vec3> disp(pts.size(), Vec3::Zero());
    std::vector<double> vm, pr;
    std::vector<shell_resultants> res;
    for(int i=0; i<nverts; ++i)
        disp[i] = m.bodies[i].x - m.bodies[i].x0;
    for(const auto &l : m.load_list)
        if(const auto *sh = dynamic_cast<const shell*>(l.get()))
        {
            const int i0 = (int)pts.size();
            for(int i=0; i<sh->nnode(); ++i)
            {
                pts.push_back(sh->position(m, i));
                disp.push_back(pts.back() - sh->position0(i));
            }
            const auto r = sh->resultants(m);
            for(int c=0; c<sh->ncell(); ++c)
            {
                std::vector<int> v = sh->cell(c);
                for(int &i : v) i += i0;
                polys.push_back(v);
                res.push_back(r[c]);
                vm.push_back(r[c].von_mises(sh->section().t));
            }
        }
    pr.assign(polys.size(), 0.0);
    for(const auto &l : m.load_list)
        if(const auto *sf = dynamic_cast<const sheet_fluid*>(l.get()))
            if(sf->pressure().size()==(index)polys.size())
                for(size_t c=0; c<polys.size(); ++c)
                    pr[c] = sf->pressure()(c);
    // fabric (closed cages, skirts): triangles after the cells of the shells
    const size_t nshell = polys.size();
    for(const auto &q : tri) polys.push_back({q[0], q[1], q[2]});
    // soft sails with their shape, and the pressure over them
    const size_t nfab = polys.size();
    std::vector<double> sail;
    for(const auto &l : m.load_list)
        if(const auto *ls = dynamic_cast<const lifting_system*>(l.get()))
        {
            std::vector<sail_sheet> s;
            ls->pressures(m, ls->time(), s);
            for(const sail_sheet &q : s)
            {
                const int i0 = (int)pts.size(), M = q.nc + 1;
                pts.insert(pts.end(), q.node.begin(), q.node.end());
                for(int k=0; k<q.ns; ++k)
                    for(int j=0; j<q.nc; ++j)
                    {
                        const int a = i0 + k*M + j;
                        polys.push_back({a, a + 1, a + M + 1, a + M});
                    }
                sail.insert(sail.end(), q.dp.begin(), q.dp.end());
            }
        }
    // the rocks that are there
    const size_t nsail = polys.size();
    for(const auto &l : m.load_list)
        if(const auto *rb = dynamic_cast<const rock_bed*>(l.get()))
        {
            std::vector<std::array<int,3>> s;
            rb->surface(pts, s);
            for(const auto &q : s) polys.push_back({q[0], q[1], q[2]});
        }
    // the surfaces of the elastic solids (kind 10), displacement of the nodes, von Mises stress of the faces
    const size_t nrock = polys.size();
    disp.resize(pts.size(), Vec3::Zero());
    std::vector<double> svm;
    for(const auto &l : m.load_list)
        if(const auto *sp = dynamic_cast<const solid_part*>(l.get()))
        {
            std::vector<Vec3> x, u;
            std::vector<double> v;
            sp->surface_state(m, x, u, v);
            const int i0 = (int)pts.size();
            pts.insert(pts.end(), x.begin(), x.end());
            disp.insert(disp.end(), u.begin(), u.end());
            for(const auto &q : sp->surface())
            {
                std::vector<int> p;
                double a = 0.0;
                for(int k : q)
                    if(k >= 0) {p.push_back(i0 + k); a += v[k];}
                svm.push_back(a/p.size());
                polys.push_back(p);
            }
        }
    // those that break, with the damage of the elements at the surface
    std::vector<double> dmg;
    for(const auto &l : m.load_list)
        if(const auto *bs = dynamic_cast<const breaking_solid*>(l.get()))
        {
            std::vector<Vec3> x, u;
            std::vector<std::array<int,4>> fc;
            dmg.resize(svm.size(), 0.0);
            bs->surface(x, u, fc, svm, dmg);
            const int i0 = (int)pts.size();
            pts.insert(pts.end(), x.begin(), x.end());
            disp.insert(disp.end(), u.begin(), u.end());
            for(const auto &q : fc) polys.push_back({i0 + q[0], i0 + q[1], i0 + q[2], i0 + q[3]});
        }
    dmg.resize(dmg.empty() ? 0 : svm.size(), 0.0);
    std::ofstream out(file);
    if(!out)
        return false;
    int nconn = 0;
    for(const auto &l : lines) nconn += (int)l.size();
    out<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n<PolyData>\n";
    out<<"<Piece NumberOfPoints=\""<<pts.size()<<"\" NumberOfVerts=\""<<nverts<<"\" NumberOfLines=\""<<lines.size()
       <<"\" NumberOfStrips=\"0\" NumberOfPolys=\""<<polys.size()<<"\">\n";
    out<<std::setprecision(10);
    out<<"<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for(const Vec3 &q : pts)
    {
        const Vec3 p = q + origin;
        out<<p(0)<<" "<<p(1)<<" "<<p(2)<<"\n";
    }
    out<<"</DataArray>\n</Points>\n";
    if(nshell > 0 || !svm.empty())
    {
        out<<"<PointData Vectors=\"displacement\">\n<DataArray type=\"Float64\" Name=\"displacement\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for(const Vec3 &p : disp) out<<p(0)<<" "<<p(1)<<" "<<p(2)<<"\n";
        out<<"</DataArray>\n</PointData>\n";
    }
    out<<"<CellData Scalars=\"kind\">\n<DataArray type=\"Int32\" Name=\"kind\" format=\"ascii\">\n";
    for(int i=0; i<nverts; ++i) out<<"0\n";
    for(int k : kind) out<<k<<"\n";
    for(size_t i=0; i<polys.size(); ++i) out<<(i < nshell ? "4\n" : (i < nfab ? "7\n" : (i < nsail ? "8\n" : (i < nrock ? "9\n" : "10\n"))));
    out<<"</DataArray>\n";
    if(nshell > 0 || !svm.empty())
    {
        const size_t n0 = nverts + lines.size();
        auto scalar = [&](const char *name, const std::vector<double> &v, bool solids)
        {
            out<<"<DataArray type=\"Float64\" Name=\""<<name<<"\" format=\"ascii\">\n";
            for(size_t i=0; i<n0; ++i) out<<"0\n";
            for(double a : v) out<<a<<"\n";
            for(size_t i=nshell; i<nrock; ++i) out<<"0\n";
            for(double a : svm) out<<(solids ? a : 0.0)<<"\n";
            out<<"</DataArray>\n";
        };
        auto vector = [&](const char *name, Vec3 shell_resultants::*q)
        {
            out<<"<DataArray type=\"Float64\" Name=\""<<name<<"\" NumberOfComponents=\"3\" format=\"ascii\">\n";
            for(size_t i=0; i<n0; ++i) out<<"0 0 0\n";
            for(const auto &r : res) out<<(r.*q)(0)<<" "<<(r.*q)(1)<<" "<<(r.*q)(2)<<"\n";
            for(size_t i=nshell; i<polys.size(); ++i) out<<"0 0 0\n";
            out<<"</DataArray>\n";
        };
        scalar("von_Mises", vm, true);
        if(!dmg.empty())
        {
            out<<"<DataArray type=\"Float64\" Name=\"damage\" format=\"ascii\">\n";
            for(size_t i=0; i<n0 + nrock; ++i) out<<"0\n";
            for(double a : dmg) out<<a<<"\n";
            out<<"</DataArray>\n";
        }
        if(nshell > 0) scalar("pressure", pr, false);
        if(nshell > 0) vector("membrane_force_xx_yy_xy", &shell_resultants::N);
        if(nshell > 0) vector("moment_xx_yy_xy", &shell_resultants::M);
    }
    // only with nets, ropes or fabric: the files of other structures stay as they are
    if(!tri.empty() || std::find_if(kind.begin(), kind.end(), [](int k) {return k > 3;}) != kind.end())
    {
        out<<"<DataArray type=\"Float64\" Name=\"tension\" format=\"ascii\">\n";
        for(int i=0; i<nverts; ++i) out<<"0\n";
        for(double t : tension) out<<t<<"\n";
        for(size_t i=0; i<nshell; ++i) out<<"0\n";
        for(double t : fabric) out<<t<<"\n";
        for(size_t i=nfab; i<polys.size(); ++i) out<<"0\n";
        out<<"</DataArray>\n";
    }
    if(!sail.empty())
    {
        out<<"<DataArray type=\"Float64\" Name=\"sail_pressure\" format=\"ascii\">\n";
        for(size_t i=0; i<nverts + lines.size() + nfab; ++i) out<<"0\n";
        for(double p : sail) out<<p<<"\n";
        for(size_t i=nsail; i<polys.size(); ++i) out<<"0\n";
        out<<"</DataArray>\n";
    }
    out<<"</CellData>\n";
    out<<"<Verts>\n<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for(int i=0; i<nverts; ++i) out<<i<<"\n";
    out<<"</DataArray>\n<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    for(int i=0; i<nverts; ++i) out<<i+1<<"\n";
    out<<"</DataArray>\n</Verts>\n";
    out<<"<Lines>\n<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for(const auto &l : lines) {for(int i : l) out<<i<<" "; out<<"\n";}
    out<<"</DataArray>\n<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    int off = 0;
    for(const auto &l : lines) {off += (int)l.size(); out<<off<<"\n";}
    (void)nconn;
    out<<"</DataArray>\n</Lines>\n";
    if(!polys.empty())
    {
        out<<"<Polys>\n<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
        for(const auto &c : polys) {for(int i : c) out<<i<<" "; out<<"\n";}
        out<<"</DataArray>\n<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
        int o = 0;
        for(const auto &c : polys) {o += (int)c.size(); out<<o<<"\n";}
        out<<"</DataArray>\n</Polys>\n";
    }
    out<<"</Piece>\n</PolyData>\n</VTKFile>\n";
    return true;
}

}
