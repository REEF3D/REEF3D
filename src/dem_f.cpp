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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"dem_f.h"
#include"lexer.h"
#include"ghostcell.h"
#include"field1.h"
#include"field2.h"
#include"field3.h"
#include"field4a.h"
#include<fstream>
#include<sstream>
#include<map>
#include<set>
#include<random>
#include<tuple>
#include<cstdlib>
#include<sys/stat.h>
#include<mpi.h>

dem_f::dem_f(lexer *p, ghostcell *pgc)
{
    if(p->mpirank==0)
    cout<<"DEM startup ..."<<endl;

    {
        string msg;
        if(p->E11<0 || p->E11>3)
        msg = "E 11 (fluid coupling) is not 0, 1, 2 or 3";
        else if(p->E13<1 || !(p->E14>0.0))
        msg = "E 13 (iterations) or E 14 (tolerance) of the contact solver is not positive";
        else if(!(p->E19>=0.0 && p->E19<=1.0))
        msg = "E 19 (penetration stabilisation) is not between 0 and 1";
        else if(!(p->E17>=0.0) || !(p->E34>=0.0))
        msg = "E 17 (added mass) or E 34 (lift coefficient) is negative";
        // what the coupling does not know: the run went on with particles that did not act on the water, resolved ones without
        // any drag, or with particles that were looked for in the wrong cells
        else if(p->A10==5 && p->A534==1 && p->E11>0)
        msg = "the particles are not coupled to the semi-implicit NHFLOW (A 510 11, 12, 13) yet. Use the explicit one (A 510 2, 3) or E 11 0 (dry)";
        else if(p->geo_curv==1 || p->geo_mb>0)
        msg = "the DEM needs one Cartesian grid, not a curvilinear (G 50) or multi-block grid";
        if(!msg.empty())
        {
            if(p->mpirank==0)
            cout<<endl<<"DEM: error: "<<msg<<endl<<endl;
            pgc->final(true);
        }
    }

    solver = 0;
    coupling = p->E11;
    initialized = false;
    started = false;
    nb = 0;

    infile = "dem.txt";
    node_spacing_factor = 0.15;
    sdf_res = 32;
    quad_res = 6;
    gridwalls = 1;

    hybrid_ratio = p->E12*(1.0-1.0e-6);     // a particle of exactly E 12 cells is resolved, whatever the round-off of dx
    Ca = p->E17;
    hs_factor = p->E18>0.0 ? std::max(p->E18,0.1) : -1.0;   // E 18 -1: set by the flow solver at start
    travel = std::max(p->E20,0.01);
    flight = std::max(p->E37,0.0);
    fluidacc = p->E22;
    kernel_cells = p->E23;
    void_factor = std::max(p->E25,0.0);
    minsub = std::max(1,p->E16);
    nsub = 1;

    core.maxiter = p->E13;
    core.tol = p->E14;
    core.beta = p->E19;
    core.manifold = p->E21;

    Sx = nullptr;
    Sy = nullptr;
    Sz = nullptr;
    ALPHA = nullptr;
    ROW = nullptr;
    SX = SY = SZ = ALPHAV = nullptr;
    SD = UFB = VFB = WFB = ALPHAP = nullptr;
    multipoint = p->E26;
    fimplicit = p->E27;
    pormode = p->E28;
    fixeddrag = p->E29;
    liftmodel = p->E32;
    magnus = p->E33;
    liftcoef = p->E34;
    core.wetrest = p->E35==1;
    selfcorr = p->E36;
    {
        dem_vec g(p->W20,p->W21,p->W22);
        upvec = g.norm()>1.0e-12 ? dem_vec(-g/g.norm()) : dem_vec(dem_vec::UnitZ());
    }
    if(p->mpirank==0 && (liftmodel>0 || magnus>0))
    cout<<"DEM: lift of unresolved particles: shear lift "<<(liftmodel==1 ? "Saffman-Mei" : liftmodel==2 ? "bed grains" : "off")
        <<(liftmodel==2 ? " (C_L "+std::to_string(liftcoef)+")" : std::string(""))<<", rotational lift (Magnus) "<<(magnus==1 ? "on" : "off")<<endl;
    porinit = 0;

    dt_old = 0.0;
    printtime = 0.0;
    printcount = 0;
    steptime = 0.0;
    maxiter_used = 0;

    read_input(p,pgc);

    // the arrays on the grid, allocated (zero) before a restart reads the checkpoint (CFD: the registry,
    // NHFLOW: ckpt_alpha)
    if(p->A10==6)
    ini_cfd(p,pgc);
    if(p->A10==5)
    ini_nhflow(p,pgc);
}

dem_f::~dem_f()
{
    delete Sx;
    delete Sy;
    delete Sz;
    delete ALPHA;
    delete [] SX;
    delete [] SY;
    delete [] SZ;
    delete [] ALPHAV;
    delete [] SD;
    delete [] UFB;
    delete [] VFB;
    delete [] WFB;
    delete [] ALPHAP;
}

// ---------------------------------------------------------------------------------------------
// input
// ---------------------------------------------------------------------------------------------

void dem_f::read_input(lexer *p, ghostcell *pgc)
{
    ifstream in(infile.c_str());

    if(!in.is_open())
    {
        if(p->mpirank==0)
        cout<<"DEM: input file "<<infile<<" not found"<<endl;
        pgc->final(true);
    }

    struct shapespec {string type; vector<double> par; string file;};
    map<int,shapespec> shapedef;
    map<int,int> shapeindex, matindex;
    vector<dem_body> bodies;
    vector<int> bshape, bmat, brandom, bline;
    // release <t0> [<dt> [<n>]]: the particles of the following lines wait until t0, in groups of n
    // (in the order of the lines and of a block) every dt
    vector<double> brelease;
    double rel_t0=0.0, rel_dt=0.0;
    int rel_n=1, rel_count=0;
    auto release_time = [&](bool fixed)
    {
        if(fixed)
        return 0.0;
        double t = rel_t0 + rel_dt*double(rel_count/std::max(rel_n,1));
        ++rel_count;
        return std::max(t,0.0);
    };

    mt19937 rng(12345);
    uniform_real_distribution<double> uni(0.0,1.0);

    auto rotation = [](double rx, double ry, double rz)
    {
        const double deg = 3.14159265358979323846/180.0;
        return dem_quat(Eigen::AngleAxisd(rz*deg,dem_vec::UnitZ())*Eigen::AngleAxisd(ry*deg,dem_vec::UnitY())*Eigen::AngleAxisd(rx*deg,dem_vec::UnitX()));
    };

    auto random_rotation = [&]()
    {
        // uniform random unit quaternion (Shoemake)
        double u1=uni(rng), u2=uni(rng), u3=uni(rng);
        const double tp = 2.0*3.14159265358979323846;
        dem_quat q(sqrt(u1)*cos(tp*u3), sqrt(1.0-u1)*sin(tp*u2), sqrt(1.0-u1)*cos(tp*u2), sqrt(u1)*sin(tp*u3));
        q.normalize();
        return q;
    };

    // every line is checked: the number of the values, that they are finite numbers, and their range. A
    // comma in a number, a forgotten value or a misspelled keyword would otherwise give a case with
    // zeros in the place of the values, or without the particles of that line
    string line;
    int lineno=0;
    vector<string> tok;
    auto stop = [&](const string &msg)
    {
        if(p->mpirank==0)
        cout<<endl<<"DEM: error in "<<infile<<", line "<<lineno<<": "<<msg<<endl<<"     "<<line<<endl<<endl;
        pgc->final(true);
    };
    auto num = [&](size_t k) -> double
    {
        const char *c = tok[k].c_str();
        char *end = nullptr;
        double v = strtod(c,&end);
        if(end==c || *end!='\0' || !std::isfinite(v))
        stop("'"+tok[k]+"' is not a number");
        return v;
    };
    auto integer = [&](size_t k) -> int
    {
        double v = num(k);
        if(v!=floor(v) || fabs(v)>2.0e9)
        stop("'"+tok[k]+"' is not an integer");
        return int(v);
    };
    // number of the values after the keyword: one of the allowed ones
    auto count = [&](std::initializer_list<int> allowed, const string &usage)
    {
        for(int n : allowed)
        if(int(tok.size())-1==n)
        return;
        stop(to_string(tok.size()-1)+" values, expected: "+usage);
    };
    auto readmat = [&](dem_material &m, size_t k)
    {
        m.friction = num(k);
        m.restitution = num(k+1);
        // optional: rolling and twisting friction
        if(tok.size()>k+2)
        m.rolling = num(k+2);
        if(tok.size()>k+3)
        m.twisting = num(k+3);
        if(m.friction<0.0 || m.rolling<0.0 || m.twisting<0.0)
        stop("negative friction coefficient");
        if(m.restitution<0.0 || m.restitution>1.0)
        stop("the restitution coefficient is not between 0 and 1");
    };

    while(getline(in,line))
    {
        ++lineno;
        size_t hash = line.find('#');
        if(hash!=string::npos)
        line = line.substr(0,hash);

        istringstream ss(line);
        tok.clear();
        string word;
        while(ss>>word)
        tok.push_back(word);
        if(tok.empty())
        continue;
        const string &key = tok[0];

        if(key=="material")
        {
            count({4,5,6},"material <id> <density> <friction> <restitution> [<rolling> [<twisting>]]");
            int id = integer(1);
            dem_material m;
            m.rho = num(2);
            if(m.rho<=0.0)
            stop("the density is not positive");
            readmat(m,3);
            if(matindex.count(id)>0)
            stop("material "+tok[1]+" is defined twice");
            matindex[id] = core.mats.size();
            core.mats.push_back(m);
        }
        else if(key=="wall_material")
        {
            count({2,3,4},"wall_material <friction> <restitution> [<rolling> [<twisting>]]");
            readmat(core.wallmat,1);
        }

        else if(key=="shape")
        {
            if(tok.size()<3)
            stop("expected: shape <id> <type> <dimensions>");
            int id = integer(1);
            shapespec s;
            s.type = tok[2];
            if(s.type=="stl")
            {
                count({3,4},"shape <id> stl <file> [<scale>]");
                s.file = tok[3];
                s.par.push_back(tok.size()>4 ? num(4) : 1.0);
            }
            else
            {
                if(s.type=="sphere")
                count({3},"shape <id> sphere <radius>");
                else if(s.type=="box")
                count({5},"shape <id> box <lx> <ly> <lz>");
                else if(s.type=="cylinder")
                count({4},"shape <id> cylinder <radius> <length>");
                else if(s.type=="ellipsoid")
                count({5},"shape <id> ellipsoid <a> <b> <c>");
                else
                stop("unknown shape type '"+s.type+"'");
                for(size_t k=3; k<tok.size(); ++k)
                s.par.push_back(num(k));
            }
            for(double v : s.par)
            if(v<=0.0)
            stop("the dimensions (scale) of a shape are not positive");
            if(shapedef.count(id)>0)
            stop("shape "+tok[1]+" is defined twice");
            shapedef[id] = s;
        }
        else if(key=="node_spacing")
        {
            count({1},"node_spacing <factor>");
            node_spacing_factor = num(1);
            if(node_spacing_factor<=0.0)
            stop("the node spacing is not positive");
        }

        else if(key=="sdf_resolution")
        {
            count({1},"sdf_resolution <cells>");
            sdf_res = integer(1);
            if(sdf_res<1)
            stop("the resolution is not positive");
        }

        else if(key=="quadrature")
        {
            count({1},"quadrature <points>");
            quad_res = integer(1);
            if(quad_res<1)
            stop("the number of points is not positive");
        }

        else if(key=="grid_walls")
        {
            count({1},"grid_walls <0|1>");
            gridwalls = integer(1);
        }

        else if(key=="wall")
        {
            count({6},"wall <nx> <ny> <nz> <x> <y> <z>");
            dem_vec n(num(1),num(2),num(3)), x(num(4),num(5),num(6));
            if(n.norm()<=1.0e-12)
            stop("the normal of the wall is zero");
            dem_plane pl;
            pl.n = n.normalized();
            pl.d = pl.n.dot(x);
            core.planes.push_back(pl);
        }
        else if(key=="particle" || key=="fixed")
        {
            // optional: angles, velocity, angular velocity (world frame); the velocities of a fixed
            // particle are not used
            count({5,8,11,14},key+" <shape> <material> <x> <y> <z> [<rx> <ry> <rz> [<u> <v> <w> [<wx> <wy> <wz>]]]");
            dem_body B;
            double val[14] = {0,0,0,0,0,0,0,0,0,0,0,0,0,0};
            for(size_t k=3; k<tok.size(); ++k)
            val[k-1] = num(k);
            B.fixed = (key=="fixed");
            B.x = dem_vec(val[2],val[3],val[4]);
            B.q = rotation(val[5],val[6],val[7]);
            if(!B.fixed)
            {
                B.v = dem_vec(val[8],val[9],val[10]);
                B.w = dem_vec(val[11],val[12],val[13]);
            }
            brelease.push_back(release_time(B.fixed));
            bodies.push_back(B);
            brandom.push_back(0);
            bshape.push_back(integer(1));
            bmat.push_back(integer(2));
            bline.push_back(lineno);
        }
        else if(key=="release")
        {
            count({0,1,2,3},"release [<t0> [<dt> [<n>]]]");
            rel_t0 = tok.size()>1 ? num(1) : 0.0;
            rel_dt = tok.size()>2 ? num(2) : 0.0;
            rel_n = tok.size()>3 ? integer(3) : 1;
            rel_count = 0;
            if(rel_dt<0.0 || rel_n<1)
            stop("the interval is negative or the group has no particle");
        }
        else if(key=="block")
        {
            count({11,12,13},"block <shape> <material> <nx> <ny> <nz> <x> <y> <z> <dx> <dy> <dz> [<random rotation> [<seed>]]");
            int sid = integer(1), mid = integer(2), nx = integer(3), ny = integer(4), nz = integer(5);
            dem_vec x0(num(6),num(7),num(8)), dx(num(9),num(10),num(11));
            int randrot = tok.size()>12 ? integer(12) : 0;
            if(tok.size()>13)
            rng.seed((unsigned int)(integer(13)));
            if(nx<1 || ny<1 || nz<1)
            stop("the block has no particles");

            for(int k=0; k<nz; ++k)
            for(int j=0; j<ny; ++j)
            for(int i=0; i<nx; ++i)
            {
                dem_body B;
                B.x = x0 + dem_vec(i*dx(0),j*dx(1),k*dx(2));
                B.q = randrot ? random_rotation() : dem_quat::Identity();
                brelease.push_back(release_time(false));
                bodies.push_back(B);
                brandom.push_back(randrot ? 1 : 0);
                bshape.push_back(sid);
                bmat.push_back(mid);
                bline.push_back(lineno);
            }
        }
        else
        stop("unknown keyword '"+key+"'");
    }

    if(bodies.empty() && p->mpirank==0)
    cout<<"DEM: warning, "<<infile<<" has no particles"<<endl;

    if(core.mats.empty())
    {
        matindex[0]=0;
        core.mats.push_back(dem_material());
    }

    // the largest sphere of the case: the level-set grids of the STL shapes reach that far from their
    // surfaces, since the centre of a sphere is tested against them
    double rsphere_max = 0.0;
    for(auto &sd : shapedef)
    if(sd.second.type=="sphere" && sd.second.par.size()>=1)
    rsphere_max = std::max(rsphere_max,sd.second.par[0]);
    // and the lines of CORAL
    rsphere_max = std::max(rsphere_max,linereach);

    // build shapes
    for(auto &sd : shapedef)
    {
        const shapespec &s = sd.second;
        dem_shape S;
        bool ok=true;

        if(s.type=="sphere" && s.par.size()>=1)
        S.build_sphere(s.par[0]);

        else if(s.type=="box" && s.par.size()>=3)
        S.build_box(s.par[0],s.par[1],s.par[2]);

        else if(s.type=="cylinder" && s.par.size()>=2)
        S.build_cylinder(s.par[0],s.par[1]);

        else if(s.type=="ellipsoid" && s.par.size()>=3)
        S.build_ellipsoid(s.par[0],s.par[1],s.par[2],sdf_res);

        else if(s.type=="stl")
        ok = S.build_mesh(s.file,s.par[0],sdf_res,rsphere_max);

        else
        ok=false;

        if(!ok)
        {
            if(p->mpirank==0)
            cout<<"DEM: invalid shape "<<sd.first<<" ("<<s.type<<")"<<endl;
            pgc->final(true);
        }

        S.make_nodes(node_spacing_factor*S.deq);
        S.make_quadrature(quad_res);

        shapeindex[sd.first] = core.shapes.size();
        core.shapes.push_back(S);
    }

    for(size_t n=0; n<bodies.size(); ++n)
    {
        if(shapeindex.find(bshape[n])==shapeindex.end() || matindex.find(bmat[n])==matindex.end())
        {
            if(p->mpirank==0)
            cout<<"DEM: error in "<<infile<<", line "<<bline[n]<<": the particle refers to an undefined shape ("<<bshape[n]
                <<") or material ("<<bmat[n]<<")"<<endl;
            pgc->final(true);
        }
        bodies[n].shape = shapeindex[bshape[n]];
        // STL shapes: the angles of dem.txt turn the particle from its orientation in the file (random
        // orientations of a block stay as they are)
        if(core.shapes[bodies[n].shape].type==DEM_MESH && !(n<brandom.size() && brandom[n]))
        bodies[n].q = (bodies[n].q*dem_quat(core.shapes[bodies[n].shape].frame)).normalized();
        bodies[n].mat = matindex[bmat[n]];
        bodies[n].id = n;
        bodies[n].active = !(brelease[n]>0.0);
    }
    trelease = brelease;
    for(auto &B : bodies)
    {
        idshape.push_back(B.shape);
        idmat.push_back(B.mat);
    }

    // particles in the same place from the start (a line twice, a block with the spacing 0)
    {
        vector<int> order;
        for(size_t n=0; n<bodies.size(); ++n)
        if(bodies[n].active)
        order.push_back(n);
        auto xyz = [&](int n) {const dem_vec &x = bodies[n].x; return std::make_tuple(x(0),x(1),x(2));};
        std::sort(order.begin(),order.end(),[&](int a, int b) {return xyz(a)<xyz(b);});
        int twins=0, first=-1;
        for(size_t k=1; k<order.size(); ++k)
        {
            int a = order[k-1], b = order[k];
            if(xyz(a)!=xyz(b) || (bodies[a].fixed && bodies[b].fixed))
            continue;
            ++twins;
            if(first<0)
            first = std::max(a,b);
        }
        if(twins>0 && p->mpirank==0)
        cout<<"DEM: warning, "<<twins<<" particles are in the place of another one (the first in line "<<bline[first]<<" of "<<infile<<")"<<endl;
    }

    core.bodies = bodies;

    // targets of the contact load output
    for(auto &B : bodies)
    if(B.fixed)
    {
        fixedslot[B.id] = fixedid.size();
        fixedid.push_back(B.id);
        fixedx.push_back(B.x);
    }
    cload.assign(6*(core.planes.size()+1+fixedid.size()),0.0);
}

// impulses of the contacts of the last DEM step on the walls and the fixed particles. The moment is
// taken about the origin for the walls and about the centroid for a fixed particle. A contact is solved
// on one rank, so the sum over the ranks (print_contact) has every contact once.
void dem_f::contact_loads()
{
    const int np = core.planes.size();

    auto add = [&](int slot, const dem_vec &P, const dem_vec &M)
    {
        for(int k=0; k<3; ++k)
        {
            cload[6*slot+k] += P(k);
            cload[6*slot+3+k] += M(k);
        }
    };

    for(auto &C : core.contacts)
    {
        if(C.P(0)<=0.0)
        continue;

        // impulse on body a, angular impulse of the rolling and twisting friction on a
        dem_vec P = C.n*C.P(0) + C.t1*C.P(1) + C.t2*C.P(2);
        dem_vec M = C.n*C.M(0) + C.t1*C.M(1) + C.t2*C.M(2);

        if(C.b<0)
        {
            int slot = C.b<=-2 ? -2-C.b : np;
            if(slot<=np)
            add(slot,-P,-C.x.cross(P)-M);
            continue;
        }

        const dem_body &A = core.bodies[C.a], &B = core.bodies[C.b];
        const int nf = np+1+int(fixedid.size());
        if(A.structure)
        add(nf+A.id-nglobal,P,C.ra.cross(P)+M);
        if(B.structure)
        add(nf+B.id-nglobal,-P,-C.rb.cross(P)-M);
        if(B.fixed)
        {
            auto it = fixedslot.find(B.id);
            if(it!=fixedslot.end())
            add(np+1+it->second,-P,-(C.x-fixedx[it->second]).cross(P)-M);
        }
        if(A.fixed)
        {
            auto it = fixedslot.find(A.id);
            if(it!=fixedslot.end())
            add(np+1+it->second,P,(C.x-fixedx[it->second]).cross(P)+M);
        }
    }
}

// ---------------------------------------------------------------------------------------------
// initialisation
// ---------------------------------------------------------------------------------------------

void dem_f::ini(lexer *p, ghostcell *pgc)
{
    // E 18 -1: Heaviside half width of the resolved forcing. CFD 0.75 cells: resolved settling at
    // d/dx 4.8 within 2 % of experiment at Re 4, 1.5 cells is 16 % slow (docs/DEM.md). NHFLOW keeps 1.5
    // (floating bodies on sigma layers, not re-validated)
    if(hs_factor<0.0)
    hs_factor = solver==6 ? 0.75 : 1.5;

    // grid length scale: CFD mean cell size; NHFLOW horizontal cell size only
    if(solver==6)
    dxs = p->DXM;
    else
    {
        double sum=0.0, cnt=0.0;
        for(i=0; i<p->knox; ++i)
        {
            sum += p->DXN[IP];
            cnt += 1.0;
        }
        if(p->j_dir==1)
        for(j=0; j<p->knoy; ++j)
        {
            sum += p->DYN[JP];
            cnt += 1.0;
        }
        sum = pgc->globalsum(sum);
        cnt = pgc->globalsum(cnt);
        dxs = cnt>0.0 ? sum/cnt : p->DXM;
    }

    core.gravity = dem_vec(p->W20,p->W21,p->W22);
    core.plane2D = (p->j_dir==0);
    core.initialize();

    nglobal = core.bodies.size();

    for(auto &B : core.bodies)
    {
        B.cpl.vprev = B.v;
        B.cpl.wprev = B.w;
        B.cpl.xpor = B.x;
    }

    // NHFLOW, all particles resolved (E 11 2): the forcing band is 1.5 cells wide on both sides of the surface, and
    // a particle of less than 2.5 cells is band only. Grains of 0.8 cells in a dam break of 2.8 m/s
    // drove the flow to 12 m/s, of 2 cells to 4.1 m/s, from 2.5 cells on there is no effect. Such
    // particles are coupled unresolved, as with E 11 3
    if(solver==5 && coupling==2)
    {
        const double cells = 2.5;
        int small=0;
        for(auto &B : core.bodies)
        if(core.shapes[B.shape].deq<cells*dxs)
        ++small;
        if(small>0)
        {
            coupling = 3;
            hybrid_ratio = cells;
            if(p->mpirank==0)
            cout<<"DEM: "<<small<<" particles are smaller than "<<cells<<" cells, too small for the resolved coupling (E 11 2): unresolved as with E 11 3, E 12 "<<cells<<endl;
        }
    }

    // coupling mode per particle
    int nres=0;
    for(auto &B : core.bodies)
    {
        double ratio = core.shapes[B.shape].deq/dxs;

        if(coupling==2)
        B.mode = 1;
        else if(coupling==3)
        B.mode = ratio>=hybrid_ratio ? 1 : 0;
        else
        B.mode = 0;

        nres += B.mode;
    }

    for(auto &B : core.bodies)
    B.cpl.basemode = B.mode;

    if(p->mpirank==0)
    {
        mkdir("./REEF3D_DEM",0777);

        cout<<"DEM: "<<core.shapes.size()<<" shapes, "<<core.mats.size()<<" materials, "<<nglobal<<" particles, "<<core.planes.size()<<" walls"<<endl;
        for(size_t s=0; s<core.shapes.size(); ++s)
        {
            const dem_shape &S = core.shapes[s];
            cout<<"DEM: shape "<<s<<" type "<<S.type<<" V: "<<S.volume<<" d_eq: "<<S.deq<<" r_bound: "<<S.rbound
                <<" sphericity: "<<S.sphericity<<" nodes: "<<S.nodes.size()<<" quadrature points: "<<S.qp.size()<<endl;
        }
        cout<<"DEM: coupling "<<coupling<<", resolved particles: "<<nres<<", unresolved: "<<nglobal-nres<<endl;
    }

    printtime = p->simtime;

    // distribute the particles over the ranks
    decomp_ini(p,pgc);
}

void dem_f::ini_cfd(lexer *p, ghostcell *pgc)
{
    if(Sx!=nullptr)
    return;
    Sx = new field1(p);
    Sy = new field2(p);
    Sz = new field3(p);
    ALPHA = new field4a(p);

    ULOOP
    (*Sx)(i,j,k) = 0.0;
    VLOOP
    (*Sy)(i,j,k) = 0.0;
    WLOOP
    (*Sz)(i,j,k) = 0.0;
    LOOP
    (*ALPHA)(i,j,k) = 0.0;
}

void dem_f::ini_nhflow(lexer *p, ghostcell *pgc)
{
    if(SX!=nullptr)
    return;
    p->Darray(SX,p->imax*p->jmax*(p->kmax+2));
    p->Darray(SY,p->imax*p->jmax*(p->kmax+2));
    p->Darray(SZ,p->imax*p->jmax*(p->kmax+2));
    p->Darray(ALPHAV,p->imax*p->jmax*(p->kmax+2));
    p->Darray(SD,p->imax*p->jmax*(p->kmax+2));
    p->Darray(UFB,p->imax*p->jmax*(p->kmax+2));
    p->Darray(VFB,p->imax*p->jmax*(p->kmax+2));
    p->Darray(WFB,p->imax*p->jmax*(p->kmax+2));
    p->Darray(ALPHAP,p->imax*p->jmax*(p->kmax+2));

    if(p->mpirank==0 && (multipoint || fimplicit || pormode || fixeddrag))
    cout<<"DEM: NHFLOW coupling: exchange at "<<(multipoint ? "quadrature points (Peskin kernel)" : "centroid")
        <<", fluid-side drag "<<(fimplicit ? "point-implicit" : "explicit")
        <<", porosity "<<(pormode==0 ? "off" : pormode==1 ? "moving particles" : "moving and fixed particles")
        <<", fixed particles "<<(fixeddrag ? "with" : "without")<<" drag"<<endl;
    if(p->mpirank==0 && pormode>0 && p->B200==1 && p->B265==0)
    cout<<"DEM: note, E 28 with B 265 0: the NHFLOW VRANS inertia factor makes long waves in the particle layer too fast"<<endl;
}

// ---------------------------------------------------------------------------------------------
// driver entry points
// ---------------------------------------------------------------------------------------------

// the particles of dem.txt, or those of the checkpoint after a restart (I 45), whose outputs continue
void dem_f::setup(lexer *p, ghostcell *pgc)
{
    if(!initialized)
    {
        solver = p->A10==5 ? 5 : 6;
        ini(p,pgc);
        if(solver==5)
        ini_nhflow(p,pgc);
        else
        ini_cfd(p,pgc);
        initialized = true;
        started = false;
    }

    // (PIC: initialized before the water is seeded, ini_bodies_cfd)
    if(!started)
    {
        started = true;
        if(ckpt_pending)
        ckpt_apply(p,pgc);
        else
        print(p,pgc,false);
    }
}

void dem_f::start_cfd(lexer *p, fdm *a, ghostcell *pgc)
{
    setup(p,pgc);

    double starttime = pgc->timer();

    fluid_cfd(p,a,pgc);
    internal_cfd(p,a,pgc);
    set_loads(p,pgc);

    dem_core::wallfunc wf = nullptr;
    if(gridwalls==1 && (p->toporead>0 || p->S10>0 || p->solidread==1))
    wf = [&](dem_core &c, double margin, vector<dem_contact> &cts) {walls_cfd(p,a,pgc,margin,cts);};

    run_step(p,pgc,wf);

    bodies_cfd(p,a,pgc);

    feedback_cfd(p,a,pgc);

    for(int n=0; n<nb; ++n)
    {
        core.bodies[n].cpl.Fibm.setZero();
        core.bodies[n].cpl.Tibm.setZero();
        core.bodies[n].cpl.mfl = 0.0;
        core.bodies[n].cpl.hvol = 0.0;
    }
    dt_old = p->dt;

    steptime = pgc->timer()-starttime;
    print(p,pgc,true);
}

void dem_f::start_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    setup(p,pgc);

    double starttime = pgc->timer();

    floor_nhflow(p,d,pgc);
    fluid_nhflow(p,d,pgc);
    internal_nhflow(p,d,pgc);
    set_loads(p,pgc);

    dem_core::wallfunc wf = nullptr;
    if(gridwalls==1)
    wf = [&](dem_core &c, double margin, vector<dem_contact> &cts) {walls_nhflow(p,d,pgc,margin,cts);};

    run_step(p,pgc,wf);

    feedback_nhflow(p,d,pgc);

    for(int n=0; n<nb; ++n)
    {
        core.bodies[n].cpl.Fibm.setZero();
        core.bodies[n].cpl.Tibm.setZero();
        core.bodies[n].cpl.mfl = 0.0;
        core.bodies[n].cpl.hvol = 0.0;
    }
    dt_old = p->dt;

    steptime = pgc->timer()-starttime;
    print(p,pgc,true);
}

// ---------------------------------------------------------------------------------------------
// loads
// ---------------------------------------------------------------------------------------------

void dem_f::set_loads(lexer *p, ghostcell *pgc)
{
    dem_vec g(p->W20,p->W21,p->W22);

    for(int n=0; n<nb; ++n)
    {
        dem_body &B = core.bodies[n];
        const dem_shape &S = core.shapes[B.shape];

        if(B.ghost)
        continue;

        // acceleration and angular acceleration of the last step by the loads alone, without the contacts
        // (resolved particles, below; the loads of the last step are still in the body). With the contacts an
        // impact would act again in the next step, through the virtual mass
        dem_vec aold = dem_vec::Zero(), alold = dem_vec::Zero();
        if(B.madd>0.0 && B.mode==1 && B.m>0.0)
        {
            aold = (B.F + B.m*g + B.madd*B.af)/(B.m + B.madd);
            alold = B.invI*B.T;

            // a particle that a contact holds, slows down or carries: the acceleration it had. With that
            // of the loads alone the virtual mass pressed a resting particle on its support with 1 + m_v/m times
            // its weight in the water. Only where it is the smaller one: no impact
            if(dt_old>0.0)
            {
                dem_vec ap = (B.v - B.cpl.vprev)/dt_old;
                if(ap.squaredNorm()<aold.squaredNorm() && (ap-aold).squaredNorm()>1.0e-12*aold.squaredNorm())
                aold = ap;
            }
        }

        core.bodies[n].cpl.Flift.setZero();
        B.F.setZero();
        B.T.setZero();
        B.K = 0.0;
        B.Kr = 0.0;
        B.madd = 0.0;
        B.uf.setZero();
        B.af.setZero();

        // lagged particle acceleration over the last fluid step
        core.bodies[n].cpl.vprev = B.v;
        core.bodies[n].cpl.wprev = B.w;

        if(!B.active || coupling==0 || (B.fixed && !(fixeddrag==1 && solver==5)))
        continue;

        if(B.mode==0)
        {
            // unresolved
            if(core.bodies[n].cpl.fluidcount==0 || core.bodies[n].cpl.rhof<=0.0)
            continue;

            double fsub = solver==5 ? std::min(1.0,core.bodies[n].cpl.vsub/S.volume) : 1.0;

            // fixed particles (E 29): only the drag coefficient, for the reaction on the fluid
            if(B.fixed)
            {
                if(fsub>0.0)
                {
                    drag(p,n,core.bodies[n].cpl.rhof,core.bodies[n].cpl.nuf,core.bodies[n].cpl.epsf);
                    B.K *= fsub;
                }
                continue;
            }

            B.F += core.bodies[n].cpl.Fb;
            B.T += core.bodies[n].cpl.Tb;

            if(fsub>0.0)
            {
                drag(p,n,core.bodies[n].cpl.rhof,core.bodies[n].cpl.nuf,core.bodies[n].cpl.epsf);
                B.K *= fsub;
                B.Kr *= fsub;

                // lift (E 32, E 33), explicit over the fluid step
                if(liftmodel>0 || magnus>0)
                {
                    core.bodies[n].cpl.Flift = fsub*lift(n);
                    B.F += core.bodies[n].cpl.Flift;
                }

                // E 26: drag torque of the flow variation over the particle (of the drag without the
                // pressure gradient in it, eps B.K, for the interstitial velocity Aq/eps)
                if(multipoint==1 && solver==5 && core.bodies[n].cpl.vq>0.0)
                B.T += B.K/core.bodies[n].cpl.vq*core.bodies[n].cpl.Aq;

                // added mass; the fluid acceleration terms use the local fluid acceleration, which
                // contains the particle's self-induced flow, hence optional (E 22). Du/Dt is the change
                // of the fluid velocity along the particle path plus (u - v).grad u (acc_sample)
                B.madd = Ca*core.bodies[n].cpl.rhof*S.volume*fsub;
                if(fluidacc==1 && core.bodies[n].cpl.ufl_valid && dt_old>0.0)
                {
                    dem_vec af = (core.bodies[n].cpl.ufl-core.bodies[n].cpl.ufl_old)/dt_old + core.bodies[n].cpl.aconv;
                    B.af = af;
                    B.F += core.bodies[n].cpl.rhof*S.volume*fsub*af;
                }
            }
        }
        else
        {
            // resolved: forcing integral, rate of change of the fluid momentum inside the particle
            // (evaluated from the fluid field, Kempe & Froehlich 2012), buoyancy
            B.F = core.bodies[n].cpl.Fibm;
            B.T = core.bodies[n].cpl.Tibm;

            if(core.bodies[n].cpl.Ifl_valid && dt_old>0.0)
            {
                B.F += (core.bodies[n].cpl.Ifl - core.bodies[n].cpl.Ifl_old)/dt_old;
                B.T += (core.bodies[n].cpl.Lfl - core.bodies[n].cpl.Lfl_old)/dt_old;
            }

            if(solver==6)
            B.F -= core.bodies[n].cpl.mfl*g;         // gravity acts on the forced fluid in CFD, Uhlmann (2005)

            // CFD, first step: no forcing has been done yet, so there is no forcing integral and no forced
            // fluid mass, and the particle would fall freely for one step (g dt for every density). Its
            // buoyancy in the fluid at its centre instead
            if(solver==6 && dt_old<=0.0 && core.bodies[n].cpl.mfl<=0.0 && core.bodies[n].cpl.fluidcount>0)
            B.F -= core.bodies[n].cpl.rhof*S.volume*g;

            if(solver==5)
            {
                B.F += core.bodies[n].cpl.Fb;        // hydrostatic pressure is not part of the NHFLOW pressure
                B.T += core.bodies[n].cpl.Tb;
            }

            // virtual mass and inertia (Schwarz, Kempe & Froehlich 2015). The forcing integral of this step
            // answers the motion of the particle in the step before: the fluid that is forced to move with
            // the particle acts one step late. If that fluid outweighs the particle, the particle overshoots
            // more in every step (CFD, density ratio 0.94: 17 m/s after 0.3 s instead of rising slowly;
            // NHFLOW, density ratio 1.05: the sphere spun up from round-off to 5000 rad/s in 0.76 s). The
            // inertia of the forced fluid is added on both sides, on the right with the acceleration of the
            // last step: (m + m_v) a = F + m g + m_v a_old, and the same for the rotation. The equation is
            // unchanged once the acceleration changes slowly, and the lagged load can no longer exceed the
            // inertia. The forced fluid is that of the particle with the band of the indicator around it
            // (half width eps): its mass is taken as (1 + 2 eps/d)^3 and its moment of inertia as
            // (1 + 2 eps/d)^5 of those of the displaced fluid, which is all of the band and so on the safe side.
            // Single phase (CFD, F 81 1, F 41): the density at the centre of the particle goes to 0 as the centre comes out
            // of the water, and a floating particle lost its virtual mass there while the water below still moved
            // with it: the loads changed sign from step to step and threw it up (a cylinder of half the density of
            // the water: jumps of its own size). The density of the water as long as the particle has some
            double rhov = core.bodies[n].cpl.rhof;
            const bool sph = solver==6 && p->F30>0 && (p->F81==1 || p->F41>0);

            if(sph)
            rhov = core.bodies[n].cpl.mfl>0.0 ? p->W1 : 0.0;

            if(core.bodies[n].cpl.fluidcount>0 && rhov>0.0 && B.m>0.0)
            {
                double fsub = solver==5 ? std::min(1.0,core.bodies[n].cpl.vsub/S.volume) : 1.0;
                double band = 1.0 + 2.0*hs_factor*dxs/S.deq;
                double mdis = rhov*S.volume*fsub;

                B.madd = band*band*band*mdis;
                B.af = aold;

                // rotation: (I + I_v) alpha = T + I_v alpha_old with I_v = k I, as a torque on the particle
                double k = band*band*band*band*band*mdis/B.m;
                dem_mat Iw = B.R*B.Ib.asDiagonal()*B.R.transpose();

                // Single phase: these loads are those of the middle of the last step, and the particle takes them over
                // the next one, a step late. For a floating particle that is a force along its velocity: a
                // cylinder of 10 cells across kept bobbing with 1/10 of its diameter, with a quarter of the
                // time step it came to rest. To the middle of the next step with the change since the step before
                if(sph)
                {
                    dem_cpl &c = core.bodies[n].cpl;
                    const dem_vec G = B.F + B.madd*B.af, GT = B.T + k*(Iw*alold);

                    if(c.Gsteps>=2)
                    {
                    B.F += G - c.Gold;
                    B.T += GT - c.GTold;
                    }

                    c.Gold = G;
                    c.GTold = GT;
                    c.Gsteps = std::min(c.Gsteps+1,2);
                }

                B.T = (B.T + k*(Iw*alold))/(1.0 + k);
            }
        }
    }
}

void dem_f::drag(lexer *p, int n, double rho, double nu, double eps)
{
    dem_body &B = core.bodies[n];
    const dem_shape &S = core.shapes[B.shape];

    const double pi = 3.14159265358979323846;
    double d = S.deq;
    double A = 0.25*pi*d*d;
    double phi = std::max(0.1,std::min(1.0,S.sphericity));
    eps = std::max(0.2,std::min(1.0,eps));
    nu = std::max(nu,1.0e-12);

    // the REEF3D flow equations carry no porosity, so the fluid velocity is a superficial velocity;
    // the drag law (Di Felice) is written for the interstitial velocity u/eps
    // The voidage function gives the drag without the pressure gradient that the resistance of the
    // neighbours makes in the pores (settling suspension: eps^-3.7 belongs to u ~ eps^2.4 only with it). The
    // buoyancy and the fluid acceleration (E 22) do not contain that gradient, so it is added to the drag, which
    // is 1/eps of it then: the seepage force in an armour layer. Without it the stones of a dam in NHFLOW
    // got half of the pressure difference between its sides (E 28 1)
    dem_vec ui = ufluid(n)/eps;
    double ur = (ui-B.v).norm();
    double Re = eps*ur*d/nu;

    // Haider & Levenspiel (1989), non-spherical particles; Cd*|u_rel|
    double cdu;
    if(Re<1.0e-8)
    cdu = 24.0*nu/(eps*d);
    else
    {
        double a1 = exp(2.3288 - 6.4581*phi + 2.4486*phi*phi);
        double b1 = 0.0964 + 0.5565*phi;
        double c1 = exp(4.905 - 13.8944*phi + 18.4222*phi*phi - 10.2599*phi*phi*phi);
        double d1 = exp(1.4681 + 12.2584*phi - 20.7322*phi*phi + 15.8855*phi*phi*phi);
        double cd = 24.0/Re*(1.0 + a1*pow(Re,b1)) + c1/(1.0 + d1/Re);
        cdu = cd*ur;
    }

    // Di Felice (1994) voidage function
    double chi = 3.7;
    if(Re>1.0e-8)
    chi = 3.7 - 0.65*exp(-0.5*pow(1.5 - log10(Re),2.0));

    B.K  = 0.5*rho*A*pow(eps,1.0-chi)*cdu;
    B.Kr = pi*rho*nu*d*d*d;
    B.uf = ui;
}

// ---------------------------------------------------------------------------------------------
// the particle's own disturbance in the fluid velocity at an unresolved particle (CFD, E 36)
//
// The reaction F' of the particle (drag, added mass, lift), spread to the fluid with the kernel
// k(r) = (1 - r^2/R^2)^2, drags the fluid at the particle along. The velocity sampled at the centroid is
// the undisturbed velocity plus this self-induced velocity, which reduces the slip: a particle that is
// not small against the cells settles too fast (sphere of ten Cate et al. 2002, Re 32: +3 % at d/dx 0.6,
// +10 % at 1.2, +31 to 37 % at 2.4 to 4.8, without E 22).
// The self-induced velocity at the centre of a Gaussian force of width s in steady Oseen flow
// (Balachandar, Liu & Lakhote 2019, J. Comput. Phys. 376, 160-185):
//     u_s = F'/(6 pi mu s) sqrt(2/pi) Psi(Re_s),   Re_s = s |u/eps - v|/nu
//     Psi = 3/(sqrt(2 pi) Re_s^3) [pi - sqrt(2 pi) Re_s + pi/2 Re_s^2 - pi exp(Re_s^2/2) erfc(Re_s/sqrt(2))]
// Psi is 1 in Stokes flow and about 1.88/Re_s for Re_s >> 1, where the disturbance is carried away.
// The kernel of the DEM (R the kernel radius, kradius) gives the velocity of a Gaussian with
// s = 96 R/(105 sqrt(2 pi)) = 0.365 R at its centre in Stokes flow, and with s = 0.378 R for Re_s >> 1
// (the same integral of the force along the stream line). In the computed flow the disturbance at the
// particle is larger (the numerical diffusion of the grid keeps it there longer than the Oseen flow
// does), and on coarse grids the interpolation smooths it: s^2 = (0.30 R)^2 + 0.25 dx^2 in CFD, fitted to
// the settling sphere at d/dx 0.6 to 4.8 and Re 1.6 to 32 (ten Cate et al. 2002, cases 1 to 4), and
// s^2 = (0.21 R)^2 + 1.43 dx^2 in NHFLOW (exchange at the centroid, E 26 0), fitted at d/dx 1.2 to 3.75
// (validation in dem_review/validation/01_settling_self_disturbance).
// The undisturbed velocity (cpl.uund) is the sampled one (cpl.ufl) minus u_s, with the quasi-steady part
// of F' of the last fluid step (drag and lift, quasi_reaction; zero at the first step), Re_s from the
// corrected slip (fixed point, a few iterations) and the gain limit of selflimit. It is used by the
// drag and the lift. (The same fixed point solved implicitly with the drag coefficient, slip/(1 - g),
// amplifies every error of the model where g is near 1: +51 % at Re 4, d/dx 2.4; the reaction, which
// balances the weight, keeps the error of u_s an absolute one.) The fluid
// acceleration of E 22 keeps the change of the sampled velocity along the path: u_s is a steady
// estimate and jumps where the reaction does (a sphere landing on the floor was thrown up again and
// again); its convective part is corrected (self_convective).
// ---------------------------------------------------------------------------------------------

double dem_f::oseen_factor(double re)
{
    if(re<1.0e-3)
    return 1.0;

    const double pi = 3.14159265358979323846;
    double x = re/sqrt(2.0);
    double ex;      // exp(x^2) erfc(x), asymptotic series where exp(x^2) would overflow
    if(x<20.0)
    ex = exp(x*x)*erfc(x);
    else
    {
        double x2 = x*x;
        ex = (1.0 - 0.5/x2 + 0.75/(x2*x2) - 1.875/(x2*x2*x2))/(x*sqrt(pi));
    }
    double br = pi - sqrt(2.0*pi)*re + 0.5*pi*re*re - pi*ex;
    return std::max(0.0,std::min(1.0,3.0*br/(sqrt(2.0*pi)*re*re*re)));
}

// the quasi-steady part of the reaction of the last step (drag and lift): without the added mass
// reaction of the change of the particle velocity, which spikes at a contact
dem_vec dem_f::quasi_reaction(const dem_body &B) const
{
    dem_vec Fq = B.cpl.Ffp;
    if(dt_old>0.0)
    Fq += B.madd*(B.af - (B.v - B.cpl.vprev)/dt_old);
    return Fq;
}

bool dem_f::selfcorrected(const dem_body &B) const
{
    // CFD; NHFLOW with the exchange at the centroid (E 26 0: the same kernel; at the quadrature points
    // the reaction is spread with the Peskin kernel instead), two-way coupled particles only
    if(selfcorr!=1 || (coupling!=1 && coupling!=3) || B.mode!=0 || !B.active || B.fixed)
    return false;
    if(solver==6)
    return true;
    return solver==5 && multipoint==0 && fluidcoupled(B);
}

// width s of the Gaussian for the disturbance of a particle of the shape sh: s^2 = (a R)^2 + b dx^2,
// fitted per flow solver (validation/01): CFD a = 0.30, b = 0.25; NHFLOW a = 0.21, b = 1.43 (the
// disturbance on the sigma grid is smoothed more on coarse grids, less on fine ones)
double dem_f::selfwidth(int sh)
{
    double R = std::max(core.shapes[sh].deq,kernel_cells*dxs);    // kradius
    if(solver==5)
    return sqrt(0.0441*R*R + 1.43*dxs*dxs);
    return sqrt(0.09*R*R + 0.25*dxs*dxs);
}

dem_vec dem_f::undisturbed(int n, const dem_vec &u)
{
    const dem_body &B = core.bodies[n];
    const dem_cpl &c = B.cpl;
    const double pi = 3.14159265358979323846;

    double nu = std::max(c.nuf,1.0e-12);
    double mu = c.rhof*nu;
    if(mu<=0.0)
    return u;

    double eps = std::max(0.2,std::min(1.0,c.epsf));
    double s = selfwidth(B.shape);

    dem_vec us = sqrt(2.0/pi)/(6.0*pi*mu*s)*quasi_reaction(B);

    dem_vec uc = u;
    for(int it=0; it<4; ++it)
    uc = u - selflimit(B,s*(uc/eps - B.v).norm()/nu,s,mu,eps)*us;

    return uc;
}

// Oseen factor, limited by the gain of the feedback. The disturbance comes from the reaction of the
// last step, F' = -K (u/eps - v) for the drag, so the corrected slip of the next step is the sampled one
// plus g times the last corrected one, g = Psi sqrt(2/pi)/(6 pi mu s) K/eps. The sampled slip is (1 - g)
// times the true one, so g < 1 in the computed flow (about 0.9 at Re 1.6, d/dx 2.4); where the model
// gives g >= 1 (Stokes flow, s small against d: 1.5 at Re 1.6, d/dx 3.75) there is no fixed point and the
// settling velocity swung between 0.024 and 0.053 m/s. g is limited to 0.9.
double dem_f::selflimit(const dem_body &B, double re, double s, double mu, double eps) const
{
    const double pi = 3.14159265358979323846;
    double psi = oseen_factor(re);
    double g = psi*sqrt(2.0/pi)/(6.0*pi*mu*s)*B.K/eps;
    return g>0.9 ? psi*0.9/g : psi;
}

// The convective part of the fluid acceleration (E 22), (u - v).grad u, is sampled with central
// differences over h = d/2 at the centroid (velgrad), inside the particle's own disturbance. Its Oseen
// wake makes the gradient along the slip U = u - v one-sided: the sphere above got a force along its
// own drag reaction of a quarter of its submerged weight, and settled 43 % too fast at d/dx 2.4 even
// with the velocity corrected. The part of the disturbance is, for the Gaussian of width s in Oseen
// flow (the Fourier integral of the regularised Oseenlet, central difference over h along U):
//     a_s = |U| (F'_par I_h(Re_s) + F'_perp J_h(Re_s)) Re_s/(mu s^2)
//     Re_s I_h = Re_s/(4 pi^2) int_-1^1 dc (1 - c^2)       int_0^inf k c sin(k c h/s)/(h/s) exp(-k^2/2)/(k^2 + Re_s^2 c^2) dk
//     Re_s J_h = Re_s/(4 pi^2) int_-1^1 dc (1 + c^2)/2     (same inner integral)
// with F'_par the component of F' along U (I) and F'_perp the rest (J); a_s is taken off the sample.
// Both integrals depend on Re_s and h/s only, which is fixed per shape: tables of Re_s I_h and Re_s J_h
// at 8 points per decade from Re_s = 1e-3 to 1e4 (Gauss-Legendre in c and k), made once.
void dem_f::self_tables()
{
    const double pi = 3.14159265358979323846;

    // Gauss-Legendre nodes and weights on [0,1]
    auto gauss = [&](int m, vector<double> &x, vector<double> &w)
    {
        x.assign(m,0.0);
        w.assign(m,0.0);
        for(int i=0; i<m; ++i)
        {
            double z = cos(pi*(i+0.75)/(m+0.5)), pp = 0.0;
            for(int it=0; it<100; ++it)
            {
                double p1 = 1.0, p2 = 0.0;
                for(int j=0; j<m; ++j)
                {
                    double p3 = p2;
                    p2 = p1;
                    p1 = ((2.0*j+1.0)*z*p2 - j*p3)/(j+1.0);
                }
                pp = m*(z*p1 - p2)/(z*z - 1.0);
                double z1 = z;
                z = z1 - p1/pp;
                if(fabs(z-z1)<1.0e-15)
                break;
            }
            x[i] = 0.5*(1.0 - z);
            w[i] = 1.0/((1.0 - z*z)*pp*pp);
        }
    };

    vector<double> xc, wc, xk, wk;
    gauss(32,xc,wc);
    gauss(96,xk,wk);
    const double kmax = 10.0;

    selftab.assign(core.shapes.size(),vector<double>());
    for(size_t sh=0; sh<core.shapes.size(); ++sh)
    {
        double s = selfwidth(sh);
        double h = std::max(0.5*core.shapes[sh].deq,0.01*dxs);
        double eta = h/s;

        vector<double> &t = selftab[sh];
        for(int i=0; i<=56; ++i)
        {
            double re = pow(10.0,-3.0 + i/8.0);
            double si = 0.0, sj = 0.0;
            for(size_t a=0; a<xc.size(); ++a)
            {
                double c = xc[a];
                double in = 0.0;
                for(size_t b=0; b<xk.size(); ++b)
                {
                    double k = kmax*xk[b];
                    in += kmax*wk[b]*k*c*sin(k*c*eta)/eta*exp(-0.5*k*k)/(k*k + re*re*c*c);
                }
                si += wc[a]*(1.0 - c*c)*in;
                sj += wc[a]*0.5*(1.0 + c*c)*in;
            }
            // c over [-1,1]: twice the half
            t.push_back(2.0*re*si/(4.0*pi*pi));
            t.push_back(2.0*re*sj/(4.0*pi*pi));
        }
    }
}

dem_vec dem_f::self_convective(int n, const dem_vec &U)
{
    const dem_body &B = core.bodies[n];
    const dem_cpl &c = B.cpl;

    if(selftab.empty())
    self_tables();

    const vector<double> &t = selftab[B.shape];
    double nu = std::max(c.nuf,1.0e-12);
    double mu = c.rhof*nu;
    double un = U.norm();
    if(t.empty() || mu<=0.0 || un<1.0e-12)
    return dem_vec::Zero();

    double s = selfwidth(B.shape);
    double re = s*un/nu;

    // Re_s I_h and Re_s J_h: linear in log10 Re_s between the table points, proportional to Re_s below
    // and to 1/Re_s above the table
    double vi, vj;
    double lr = log10(std::max(re,1.0e-300));
    if(lr<=-3.0)
    {
        vi = t[0]*re/1.0e-3;
        vj = t[1]*re/1.0e-3;
    }
    else if(lr>=4.0)
    {
        vi = t[2*56]*1.0e4/re;
        vj = t[2*56+1]*1.0e4/re;
    }
    else
    {
        double f = (lr + 3.0)*8.0;
        int i = std::min(55,int(f));
        double w = f - i;
        vi = (1.0-w)*t[2*i] + w*t[2*i+2];
        vj = (1.0-w)*t[2*i+1] + w*t[2*i+3];
    }

    dem_vec e = U/un;
    dem_vec Fq = quasi_reaction(B);
    dem_vec Fpar = e.dot(Fq)*e;
    dem_vec a = un*(vi*Fpar + vj*(Fq - Fpar))/(mu*s*s);
    if(core.plane2D)
    a(1) = 0.0;
    return a;
}

// ---------------------------------------------------------------------------------------------
// lift of unresolved particles (E 32, E 33)
//
//  flow samples (on the rank that owns the centroid; uat returns zero inside the bed and solids):
//    vorticity w = curl u at the centroid, central differences over h = d/2
//    velocity at the top and bottom of the particle, x +- d/2 e_up, e_up = -g/|g|
//
//  E 32 1  shear lift, Saffman (1965) with the correction of Mei (1992):
//          F = 1.615 rho nu^1/2 d^2 f (u_r x w)/|w|^1/2,  u_r = u/eps - v,
//          f = (1 - 0.3314 b^1/2) exp(-Re_p/10) + 0.3314 b^1/2   (Re_p <= 40)
//          f = 0.0524 (b Re_p)^1/2                             (Re_p > 40)
//          b = Re_s/(2 Re_p), Re_s = |w| d^2/nu, Re_p = |u_r| d/nu, b limited to the range of
//          the fit, 0.005-0.4
//  E 32 2  lift of bed grains from the velocity difference over the grain (Wiberg & Smith 1985):
//          F = 1/2 rho C_L A (|u_T,t|^2 - |u_B,t|^2) e_up, u_t the velocity relative to the grain
//          normal to e_up, C_L = E 34 (0.2); the velocity at the bottom is zero inside the bed
//  E 33 1  rotational lift (Magnus), Rubinow & Keller (1961) with C_LR of Oesterle & Bui Dinh (1998):
//          F = 1/2 rho A C_LR |u_r| (W x u_r)/|W|,  W = w/2 - omega_p (slip spin),
//          C_LR = 0.45 + (Re_r/Re_p - 0.45) exp(-0.05684 Re_r^0.4 Re_p^0.3), Re_r = |W| d^2/nu
//
//  The lift acts at the centroid (no torque), is explicit over the fluid step and is scaled by the
//  submerged fraction as the drag; its reaction goes to the fluid with the drag reaction.
//  E 32 1 and 2 are alternatives for the shear lift (2 for grains resting on or in a bed).
// ---------------------------------------------------------------------------------------------

// velocity gradient of the fluid at the centroid, G(i,c) = du_i/dx_c, central differences over h = d/2.
// zmax is the water level above the particle (NHFLOW; 1.0e20: none): the upper sample of the vertical
// difference stays in the water, so a particle at the surface gets a one-sided difference
dem_mat dem_f::velgrad(int n, const std::function<dem_vec(const dem_vec&)> &uat, double zmax)
{
    const dem_body &B = core.bodies[n];
    // the interpolated field is piecewise linear, so the half diameter is small enough
    double h = std::max(0.5*core.shapes[B.shape].deq,0.01*dxs);
    dem_mat G = dem_mat::Zero();
    for(int c=0; c<3; ++c)
    {
        if(c==1 && core.plane2D)
        continue;
        dem_vec e = dem_vec::Zero();
        e(c) = h;
        if(c==2 && B.x(2)+h>zmax)
        {
            double hp = std::max(zmax-B.x(2),0.0);
            dem_vec ep = dem_vec::Zero();
            ep(2) = hp;
            G.col(c) = (uat(B.x + ep) - uat(B.x - e))/(hp + h);
            continue;
        }
        G.col(c) = (uat(B.x + e) - uat(B.x - e))/(2.0*h);
    }
    return G;
}

// fluid acceleration (E 22): the particle sees du/dt = d/dt u(x_p(t)) = du/dt|x + v.grad u along its
// path; the pressure gradient force and the added mass need Du/Dt = du/dt|x + u.grad u. The sample is
// the difference (u - v).grad u (on the rank that owns the centroid). u is the fluid velocity the
// particle saw at the last step: the particle velocity is that of the last DEM step, one fluid step
// older than the flow field sampled now, and u_now - v would contain dt dv/dt (measured for floes in
// waves: a mean force of -dt <du/dt du/dx> that takes away most of their drift)
void dem_f::acc_sample(int n, const std::function<dem_vec(const dem_vec&)> &uat, const dem_vec &u, double zmax, double *b)
{
    dem_vec c = velgrad(n,uat,zmax)*(u - core.bodies[n].v);
    if(core.plane2D)
    c(1) = 0.0;
    for(int q=0; q<3; ++q)
    b[q] = c(q);
}

void dem_f::lift_sample(int n, const std::function<dem_vec(const dem_vec&)> &uat, double zmax, double *b)
{
    const dem_body &B = core.bodies[n];
    double d = core.shapes[B.shape].deq;

    if(liftmodel==1 || magnus==1)
    {
        dem_mat G = velgrad(n,uat,zmax);
        b[0] = G(2,1) - G(1,2);
        b[1] = G(0,2) - G(2,0);
        b[2] = G(1,0) - G(0,1);
    }

    if(liftmodel==2)
    {
        dem_vec uT = uat(B.x + 0.5*d*upvec);
        dem_vec uB = uat(B.x - 0.5*d*upvec);
        for(int c=0; c<3; ++c)
        {
            b[3+c] = uT(c);
            b[6+c] = uB(c);
        }
    }
}

// distance to the nearest wall plane of dem.txt (walls of the flume that are not part of the grid),
// with its normal
double dem_f::planephi(const dem_vec &x, dem_vec &nw) const
{
    double phi = 1.0e20;
    for(const auto &P : core.planes)
    {
        double dp = P.n.dot(x) - P.d;
        if(dp<phi)
        {
            phi = dp;
            nw = P.n;
        }
    }
    return phi;
}

void dem_f::lift_store(int n, const double *b, int cnt)
{
    dem_cpl &c = core.bodies[n].cpl;
    if(cnt<=0)
    return;
    c.wfl = dem_vec(b[0],b[1],b[2])/double(cnt);
    c.uT = dem_vec(b[3],b[4],b[5])/double(cnt);
    c.uB = dem_vec(b[6],b[7],b[8])/double(cnt);
}

dem_vec dem_f::lift(int n)
{
    const dem_body &B = core.bodies[n];
    const dem_cpl &c = B.cpl;
    const double pi = 3.14159265358979323846;
    double d = core.shapes[B.shape].deq;
    double A = 0.25*pi*d*d;
    double rho = c.rhof;
    double nu = std::max(c.nuf,1.0e-12);
    double eps = std::max(0.2,std::min(1.0,c.epsf));

    dem_vec F = dem_vec::Zero();
    dem_vec ur = ufluid(n)/eps - B.v;
    dem_vec w = c.wfl/eps;
    double urn = ur.norm();
    double Rep = urn*d/nu;

    // shear lift, Saffman-Mei
    if(liftmodel==1)
    {
        double wn = w.norm();
        if(wn>1.0e-12 && urn>1.0e-12)
        {
            double Res = wn*d*d/nu;
            double beta = std::max(0.005,std::min(0.4,0.5*Res/Rep));
            double f = Rep<=40.0 ? (1.0 - 0.3314*sqrt(beta))*exp(-0.1*Rep) + 0.3314*sqrt(beta)
                                 : 0.0524*sqrt(beta*Rep);
            F += 1.615*rho*sqrt(nu)*d*d*f*ur.cross(w)/sqrt(wn);
        }
    }

    // bed grains: velocity difference over the grain
    if(liftmodel==2)
    {
        dem_vec tT = c.uT - B.v;
        dem_vec tB = c.uB - B.v;
        tT -= tT.dot(upvec)*upvec;
        tB -= tB.dot(upvec)*upvec;
        F += 0.5*rho*liftcoef*A*(tT.squaredNorm() - tB.squaredNorm())*upvec;
    }

    // rotational lift, Magnus
    if(magnus==1)
    {
        dem_vec W = 0.5*w - B.w;
        double Wn = W.norm();
        if(Wn>1.0e-12 && urn>1.0e-12)
        {
            double Rer = Wn*d*d/nu;
            double clr = 0.45 + (Rer/Rep - 0.45)*exp(-0.05684*pow(Rer,0.4)*pow(Rep,0.3));
            F += 0.5*rho*A*clr*urn*W.cross(ur)/Wn;
        }
    }

    if(core.plane2D)
    F(1) = 0.0;

    return F;
}

// ---------------------------------------------------------------------------------------------
// parallel helpers
// ---------------------------------------------------------------------------------------------

bool dem_f::owns(lexer *p, double x, double y, double z)
{
    auto in = [](double v, double lo, double hi, double gmax)
    {
        return v>=lo && (v<hi || (hi>=gmax-1.0e-12 && v<=hi));
    };

    if(!in(x,p->originx,p->endx,p->global_xmax))
    return false;

    if(p->j_dir==1 && !in(y,p->originy,p->endy,p->global_ymax))
    return false;

    if(solver==6 && !in(z,p->originz,p->endz,p->global_zmax))
    return false;

    return true;
}

// contacts with the grid walls, used by walls_cfd and walls_nhflow. The bed and the solid are two surfaces with their
// own contacts. As one level set (the smaller distance of the two) they gave a sphere one contact, where
// the bed meets a pier with the bed in one step and with the pier in the next: a sphere of 30 mm
// radius rocked there without end, 3.4 mm deep in the walls
void dem_f::walls_grid(lexer *p, ghostcell *pgc, double margin, vector<dem_contact> &cts, const bool *has,
                       const std::function<double(double,double,double,int)> &dist)
{
    // wall distance at the particle centres for a quick rejection
    vector<double> phic(nb,1.0e20);
    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];
        if(B.active && !B.fixed && !B.structure && owns(p,B.x(0),B.x(1),B.x(2)))
        phic[n] = dist(B.x(0),B.x(1),B.x(2),0);
    }
    reduce_owner(pgc,phic,1,true,true);

    double h = 0.5*dxs;
    vector<double> loc;

    auto normal = [&](const dem_vec &x, int surf)
    {
        dem_vec g;
        g(0) = dist(x(0)+h,x(1),x(2),surf) - dist(x(0)-h,x(1),x(2),surf);
        g(1) = p->j_dir==1 ? dist(x(0),x(1)+h,x(2),surf) - dist(x(0),x(1)-h,x(2),surf) : 0.0;
        g(2) = dist(x(0),x(1),x(2)+h,surf) - dist(x(0),x(1),x(2)-h,surf);
        double nn = g.norm();
        return nn>1.0e-14 ? dem_vec(g/nn) : dem_vec(dem_vec::UnitZ());
    };

    auto push = [&](int n, int feature, const dem_vec &x, const dem_vec &nrm, double gap)
    {
        loc.insert(loc.end(),{double(n),double(feature),x(0),x(1),x(2),nrm(0),nrm(1),nrm(2),gap});
    };

    for(int n=0; n<nb; ++n)
    {
        const dem_body &B = core.bodies[n];
        const dem_shape &S = core.shapes[B.shape];

        if(!B.active || B.fixed || phic[n]>1.0e19 || phic[n]-S.rbound>margin)
        continue;

        for(int surf=1; surf<=2; ++surf)
        {
        if(!has[surf])
        continue;
        const int fsurf = surf==2 ? solid_feature : 0;

        if(S.type==DEM_SPHERE)
        {
            if(owns(p,B.x(0),B.x(1),B.x(2)))
            {
                double gap = dist(B.x(0),B.x(1),B.x(2),surf) - S.dim(0);
                if(gap<margin)
                {
                    dem_vec nrm = normal(B.x,surf);
                    push(n,fsurf,B.x - nrm*(S.dim(0)+0.5*gap),nrm,gap);
                }
            }
            continue;
        }

        for(size_t q=0; q<S.nodes.size(); ++q)
        {
            dem_vec xw = B.x + B.R*S.nodes[q];
            if(!owns(p,xw(0),xw(1),xw(2)))
            continue;

            double phi = dist(xw(0),xw(1),xw(2),surf);
            if(phi<margin)
            {
                dem_vec nrm = normal(xw,surf);
                // (all nodes of an STL shape stay: a grid wall can have a ridge under a flat face)
                if(S.type!=DEM_MESH && !S.node_contact(q,B.R.transpose()*nrm))
                continue;
                push(n,int(q)+fsurf,xw - 0.5*phi*nrm,nrm,phi);
            }
        }

        // deepest point of a curved or meshed shape against the wall (dem_shape::support), as for the
        // wall planes: found with the wall normal at the centroid, once more with the normal at the
        // point found, on the rank that owns the centroid
        if(owns(p,B.x(0),B.x(1),B.x(2)))
        {
            dem_vec ys[2];
            int fs[2];
            int ns = S.support(-(B.R.transpose()*normal(B.x,surf)),ys,fs);
            if(ns>0)
            {
                dem_vec xm = dem_vec::Zero();
                for(int q=0; q<ns; ++q)
                xm += (B.x + B.R*ys[q])/double(ns);
                ns = owns(p,xm(0),xm(1),xm(2)) ? S.support(-(B.R.transpose()*normal(xm,surf)),ys,fs) : 0;
            }
            for(int q=0; q<ns; ++q)
            {
                dem_vec xw = B.x + B.R*ys[q];
                if(!owns(p,xw(0),xw(1),xw(2)))
                continue;

                double phi = dist(xw(0),xw(1),xw(2),surf);
                if(phi<margin)
                {
                    dem_vec nrm = normal(xw,surf);
                    push(n,fs[q]+fsurf,xw - 0.5*phi*nrm,nrm,phi);
                }
            }
        }
        }
    }

    route_walls(p,pgc,loc,cts);
}

void dem_f::release(lexer *p, ghostcell *pgc)
{
    // the particles whose release time (dem.txt) has come. A waiting particle lies inside the domain
    // (one that left it was deactivated there and stays so), so the flag and the place tell, also
    // after a restart
    double count = 0.0;
    for(auto &B : core.bodies)
    {
        if(B.active || B.ghost || B.fixed || B.id<0 || size_t(B.id)>=trelease.size())
        continue;
        if(!(trelease[B.id]>0.0) || trelease[B.id]>p->simtime+1.0e-9*std::max(p->dt,1.0e-12))
        continue;

        if(outside(p,B))
        continue;

        B.active = true;
        B.vold = B.v;
        B.wold = B.w;
        B.cpl.vprev = B.v;
        B.cpl.wprev = B.w;
        if(B.tier==0 || p->mpirank==0)
        count += 1.0;
    }

    count = pgc->globalsum(count);
    if(count>0.5 && p->mpirank==0)
    cout<<"DEM: "<<int(count+0.5)<<" particles released at "<<p->simtime<<" s"<<endl;
}

// two bounding radii out of the domain. NHFLOW: also that far below the floor (floor_nhflow). There is no bed
// beyond the open end of a flume, and a particle that had just passed it fell without an end: its
// velocity set the number of DEM steps for all particles (63 after 1.5 s, up to the limit of 1000)
bool dem_f::outside(lexer *p, const dem_body &B) const
{
    double r = 2.0*core.shapes[B.shape].rbound;
    if(B.x(0)<p->global_xmin-r || B.x(0)>p->global_xmax+r)
    return true;
    if(p->j_dir==1 && (B.x(1)<p->global_ymin-r || B.x(1)>p->global_ymax+r))
    return true;
    if(solver==6)
    return B.x(2)<p->global_zmin-r || B.x(2)>p->global_zmax+r;
    return B.x(2)<zfloor-r;
}

// a particle whose state or load is not a finite number: the run stops and names it. Comparisons with NaN
// are false, so such a particle was in no contact, never left the domain, and its reaction took the
// NaN to the flow, while the DEM line of the log looked normal
void dem_f::check_state(lexer *p, ghostcell *pgc, const string &when)
{
    int bad = 0;
    for(const auto &B : core.bodies)
    {
        if(B.ghost || !B.active)
        continue;
        bool state = B.x.allFinite() && B.q.coeffs().allFinite() && B.v.allFinite() && B.w.allFinite();
        bool load = B.F.allFinite() && B.T.allFinite() && B.uf.allFinite() && B.af.allFinite()
                 && std::isfinite(B.K) && std::isfinite(B.Kr) && std::isfinite(B.madd);
        if(state && load)
        continue;
        if(bad==0 && (B.tier==0 || p->mpirank==0))
        cout<<endl<<"!!! EMERGENCY STOP  --  DEM: the "<<(state ? "fluid force" : "position or velocity")<<" of particle "<<B.id
            <<" is not a finite number ("<<when<<", t "<<p->simtime<<" s, x "<<B.x.transpose()<<")  !!!"<<endl<<endl;
        bad = 1;
    }
    if(pgc->globalimax(bad)>0)
    pgc->final(true);
}

void dem_f::deactivate(lexer *p)
{
    for(auto &B : core.bodies)
    {
        if(!B.active || B.ghost)
        continue;

        if(outside(p,B))
        {
            B.active = false;
            B.v.setZero();
            B.w.setZero();
            if((B.tier==1 && p->mpirank==0) || (B.tier==0 && B.owner==p->mpirank))
            cout<<"DEM: particle "<<B.id<<" left the domain and is deactivated"<<endl;
        }
    }
}

double dem_f::heaviside(double phi, double eps)
{
    if(phi<-eps)
    return 1.0;
    if(phi>eps)
    return 0.0;
    return 0.5*(1.0 - phi/eps - sin(3.14159265358979323846*phi/eps)/3.14159265358979323846);
}

double dem_f::kradius(int n)
{
    return std::max(core.shapes[core.bodies[n].shape].deq,kernel_cells*dxs);
}

double dem_f::vradius(int n)
{
    return std::max(void_factor*core.shapes[core.bodies[n].shape].deq,kradius(n));
}

double dem_f::kernel(double r, double R)
{
    if(r>=R)
    return 0.0;
    double s = 1.0 - (r*r)/(R*R);
    return s*s;
}

void dem_f::cellrange(lexer *p, int n, double R, int &i0, int &i1, int &j0, int &j1, int &k0, int &k1)
{
    const dem_vec &x = core.bodies[n].x;

    i0=0; i1=-1; j0=0; j1=-1; k0=0; k1=-1;

    if(x(0)+R<p->originx || x(0)-R>p->endx)
    return;
    if(p->j_dir==1 && (x(1)+R<p->originy || x(1)-R>p->endy))
    return;
    if(solver==6 && (x(2)+R<p->originz || x(2)-R>p->endz))
    return;

    i0 = std::max(0,std::min(p->knox-1,p->posc_i(x(0)-R)-1));
    i1 = std::max(0,std::min(p->knox-1,p->posc_i(x(0)+R)+1));

    if(p->j_dir==1)
    {
        j0 = std::max(0,std::min(p->knoy-1,p->posc_j(x(1)-R)-1));
        j1 = std::max(0,std::min(p->knoy-1,p->posc_j(x(1)+R)+1));
    }
    else
    {
        j0=0;
        j1=0;
    }

    if(solver==6)
    {
        k0 = std::max(0,std::min(p->knoz-1,p->posc_k(x(2)-R)-1));
        k1 = std::max(0,std::min(p->knoz-1,p->posc_k(x(2)+R)+1));
    }
    else
    {
        k0 = 0;
        k1 = p->knoz-1;
    }
}

void dem_f::combine_stages(lexer *p, ghostcell *pgc, int iter, double alpha)
{
    // time average of the stage forcing with the Runge-Kutta weights:
    // SSP-RK3 (alpha 1, 1/4, 2/3): 1/6, 1/6, 2/3; RK2 (alpha 1, 1/2): 1/2, 1/2; otherwise final stage only
    double wgt[3] = {0.0,0.0,0.0};

    if(iter==2 && fabs(alpha-2.0/3.0)<1.0e-8)
    {
        wgt[0]=1.0/6.0;
        wgt[1]=1.0/6.0;
        wgt[2]=2.0/3.0;
    }
    else if(iter==2 && fabs(alpha-1.0/3.0)<1.0e-8)
    {
        // low-storage RK3 (N 40 4, alpha 8/15, 2/15, 1/3): additive stages
        wgt[0]=8.0/15.0;
        wgt[1]=2.0/15.0;
        wgt[2]=1.0/3.0;
    }
    else if(iter==1 && fabs(alpha-0.5)<1.0e-8)
    {
        wgt[0]=0.5;
        wgt[1]=0.5;
    }
    else if(iter==0)
    wgt[0]=1.0;
    else
    {
        wgt[std::min(std::max(iter,0),2)]=1.0;
        if(p->mpirank==0 && !rkwarn)
        cout<<"DEM: warning, unknown Runge-Kutta stage weights (final stage "<<iter<<", alpha "<<alpha<<"), resolved forces use the final stage only"<<endl;
        rkwarn=true;
    }

    vector<double> buf(8*nb);
    for(int q=0; q<nb; ++q)
    {
        dem_vec F = dem_vec::Zero(), T = dem_vec::Zero();
        for(int s=0; s<3; ++s)
        {
            F += wgt[s]*core.bodies[q].cpl.Fs[s];
            T += wgt[s]*core.bodies[q].cpl.Ts[s];
            core.bodies[q].cpl.Fs[s].setZero();
            core.bodies[q].cpl.Ts[s].setZero();
        }
        buf[8*q+0]=F(0); buf[8*q+1]=F(1); buf[8*q+2]=F(2);
        buf[8*q+3]=T(0); buf[8*q+4]=T(1); buf[8*q+5]=T(2);
        buf[8*q+6]=core.bodies[q].cpl.mfl;
        buf[8*q+7]=core.bodies[q].cpl.hvol;
    }

    reduce_owner(pgc,buf,8,false,false);

    for(int q=0; q<nb; ++q)
    {
        core.bodies[q].cpl.Fibm = dem_vec(buf[8*q+0],buf[8*q+1],buf[8*q+2]);
        core.bodies[q].cpl.Tibm = dem_vec(buf[8*q+3],buf[8*q+4],buf[8*q+5]);

        // fluid mass of the particle volume: mean density over the smoothed indicator times the exact
        // volume (the smoothed indicator overestimates the volume by O(eps^2/r)); NHFLOW: submerged volume
        const dem_body &B = core.bodies[q];
        double vol = solver==5 ? core.bodies[q].cpl.vsub : core.shapes[B.shape].volume;
        core.bodies[q].cpl.mfl = buf[8*q+7]>0.0 ? buf[8*q+6]/buf[8*q+7]*vol : 0.0;
    }
}

int dem_f::substeps(lexer *p, ghostcell *pgc)
{
    // particles must not travel more than a fraction of their size per DEM step (contact detection)
    double vmax, rmin, aflight;
    global_stats(pgc,vmax,rmin,aflight);
    // distributed: global residual scale and contact margin; single rank: as before (local)
    core.vref_ext = nproc>1 ? std::max(vmax,1.0e-3) : 0.0;
    core.vmax_ext = nproc>1 ? vmax : 0.0;
    double ns = rmin<1.0e19 ? ceil(vmax*p->dt/(travel*rmin)) : 1.0;

    // free flight (E 37): the position update of the DEM step (x += dt v at the end of the step) leaves
    // out a dt^2/2 of the acceleration a of a particle without contact, so that a parabola comes out too
    // low by g dt t/2 after the time t. The step is limited to a dt^2/2 <= E 37 r_bound with the free
    // acceleration of the particle (gravity, loads, drag; global_stats). A sphere of 10 mm radius dropped
    // by 0.2 m with restitution 0.5, apex of the rebound: -4 % with fluid steps of 10 ms, -7.5 % with
    // 50 ms; with E 37 0.01 (DEM steps up to 4.5 ms) -2 % and -0.7 %. Particles in contact are not
    // limited by it: their acceleration is taken by the contact impulses.
    if(flight>0.0 && aflight>0.0)
    ns = std::max(ns,ceil(p->dt*sqrt(aflight/(2.0*flight))));
    int n = std::max(minsub,int(std::min(ns,1.0e6)));

    if(n>1000)
    {
        if(p->mpirank==0)
        cout<<"DEM: warning, "<<n<<" substeps required, limited to 1000 (max particle velocity "<<vmax<<" m/s)"<<endl;
        n=1000;
    }
    return n;
}

dem_vec dem_f::relpos(lexer *p, double x, double y, double z, const dem_vec &c)
{
    return dem_vec(x-c(0), p->j_dir==1 ? y-c(1) : 0.0, z-c(2));
}

void dem_f::run_step(lexer *p, ghostcell *pgc, const dem_core::wallfunc &wf)
{
    core.gravity = dem_vec(p->W20,p->W21,p->W22);

    // distributed solver hooks
    bool dist = nproc>1;
    dem_hooks hk;
    if(dist)
    {
        hk.ghosts = [&](dem_core &c) {ghost_exchange(p,pgc);};
        hk.sync = [&](dem_core &c, int mode, double res, bool final) {return sync_solver(pgc,mode,res,final);};
        hk.maxall = [&](double v) {MPI_Allreduce(MPI_IN_PLACE,&v,1,MPI_DOUBLE,MPI_MAX,pgc->mpi_comm); return v;};
        hk.ncolors = ncolors;
        hk.mycolor = mycolor;
        hk.split = [&](dem_core &c) {mass_split(pgc);};
    }

    release(p,pgc);
    check_state(p,pgc,"before the DEM step");

    // CORAL's lines, from its last step
    for(auto &B : core.bodies)
    line_apply(B,p->dt);

    hull_insert(p,pgc);
    nsub = substeps(p,pgc);
    maxiter_used = 0;
    std::fill(cload.begin(),cload.end(),0.0);
    for(int s=0; s<nsub; ++s)
    {
        if(dist && s>0)
        migrate(p,pgc);

        core.step(p->dt/double(nsub),wf,dist ? &hk : nullptr);
        contact_loads();
        maxiter_used = std::max(maxiter_used,core.iterations);
    }

    lineload.clear();
    mark_loaded(pgc);
    hull_remove(p,pgc);
    check_state(p,pgc,"after the DEM step");

    // hydrodynamic force over the step (drag and added mass evaluated with the new velocity)
    for(auto &B : core.bodies)
    {
        if(B.ghost)
        continue;
        dem_vec ap = (B.v - B.cpl.vprev)/p->dt;
        B.cpl.Fhyd = B.F + B.K*(B.uf - B.v) + B.madd*(B.af - ap);
        // resolved: the load itself, the virtual mass is not a force of the fluid
        if(B.mode==1)
        B.cpl.Fhyd = B.F;

        // a fixed resolved particle takes no load in set_loads; its output is the force of the fluid on it,
        // with the terms of a moving resolved particle: forcing integral, rate of change of the fluid
        // momentum inside the indicator, CFD: gravity on the forced fluid, NHFLOW: buoyancy
        if(B.fixed && B.active && B.mode==1 && coupling!=0 && coupling!=1)
        {
            B.cpl.Fhyd = B.cpl.Fibm + (solver==6 ? dem_vec(-B.cpl.mfl*core.gravity) : B.cpl.Fb);
            if(B.cpl.Ifl_valid && dt_old>0.0)
            B.cpl.Fhyd += (B.cpl.Ifl - B.cpl.Ifl_old)/dt_old;
        }
    }

    sync(p,pgc);
    porosity_place(p);
    deactivate(p);

    // new owners and ghosts for the fluid coupling of the next momentum step
    if(dist)
    {
        migrate(p,pgc);
        ghost_exchange(p,pgc);
    }
    rebuild_maps();
}

// ---------------------------------------------------------------------------------------------
// checkpoints (P 48, I 45)
// ---------------------------------------------------------------------------------------------
//  global blob (the same on all ranks): the print state, the last time step, the porosity start (E 28)
//  rank blob: every particle of the rank as it is at the end of the step (owned, replicated and ghosts,
//  with the coupling data and the ghost destinations) and the warm-start caches of the contacts.  On the
//  same decomposition the list is taken as it is (the run continues bitwise); on another one the owned
//  and replicated particles of all pieces are distributed again by their centroids and the ghosts are
//  exchanged anew.

void dem_f::ckpt_pack_full(vector<double> &v, const dem_body &B, const vector<int> &dest)
{
    pack_body(v,B);
    dem_writer w(v);
    w.d(B.tier); w.d(B.owner); w.d(B.ghost?1:0); w.v(B.vs); w.v(B.ws); w.v(B.vps); w.v(B.wps); w.d(B.split);
    w.v(B.vp); w.v(B.wp); w.v(B.invm); w.m(B.invI); w.m(B.R);
    w.d(B.cpl.aself); w.v(B.cpl.Aq); w.d(B.cpl.vq);
    w.d(double(dest.size()));
    for(int k : dest)
    w.d(k);
    w.d(B.loaded?1:0);
    w.v(B.cpl.xpor);
}

void dem_f::ckpt_unpack_full(dem_reader &r, dem_body &B, vector<int> &dest)
{
    unpack_body(r,B);
    B.tier = r.i(); B.owner = r.i(); B.ghost = r.i()==1; B.vs = r.v(); B.ws = r.v(); B.vps = r.v(); B.wps = r.v(); B.split = r.d();
    B.vp = r.v(); B.wp = r.v(); B.invm = r.v(); B.invI = r.m(); B.R = r.m();
    B.cpl.aself = r.d(); B.cpl.Aq = r.v(); B.cpl.vq = r.d();
    dest.assign(size_t(r.i()),0);
    for(int &k : dest)
    k = r.i();
    if(ckpt_version>=2)
    B.loaded = r.i()==1;
    B.cpl.xpor = ckpt_version>=4 ? r.v() : B.x;
}

void dem_f::ckpt_state(lexer *p, vector<double> &g, vector<double> &rk)
{
    // a checkpoint before the first step: the particles of dem.txt are not set up yet
    if(!started)
    {
        g.push_back(0.0);
        return;
    }

    g.push_back(4.0);   // version (ckpt_version)
    for(double x : {printtime,double(printcount),dt_old,double(porinit),rkwarn?1.0:0.0,double(nsub),double(maxiter_used)})
    g.push_back(x);
    // floating bodies: velocities and contact loads of the last step
    dem_writer w(g);
    for(const auto &H : hulls)
    {
        w.d(H.seen?1:0);
        w.v(H.v);
        w.v(H.w);
        w.v(H.F);
        w.v(H.T);
    }

    rk.push_back(double(core.bodies.size()));
    for(size_t n=0; n<core.bodies.size(); ++n)
    ckpt_pack_full(rk,core.bodies[n],n<ghostdest.size() ? ghostdest[n] : vector<int>());
    core.cache_state(rk);
}

bool dem_f::ckpt_restore(lexer *p, const vector<double> &g, const vector<vector<double>> &ranks, bool same)
{
    if(g.empty())
    return false;
    // a checkpoint before the first step: the run starts from dem.txt
    if(g[0]==0.0)
    return true;
    if((g[0]!=1.0 && g[0]!=2.0 && g[0]!=3.0 && g[0]!=4.0) || g.size()<8 || ranks.empty())
    return false;

    ckpt_version = int(g[0]);
    ckpt_global = g;
    ckpt_ranks = ranks;
    ckpt_same = same;
    ckpt_pending = true;
    return true;
}

// the particles of the checkpoint against those of dem.txt: their number, and for each one its shape and material
// with the mass and inertia that follow from them. With another dem.txt the run went on with the wrong
// masses, or read outside the list of the shapes
void dem_f::ckpt_check(ghostcell *pgc, const vector<dem_body> &bodies)
{
    int count = 0, bad = 0, first = nglobal;
    for(const auto &B : bodies)
    {
        if(B.ghost)
        continue;
        if(B.tier==0 || myrank==0)
        ++count;

        bool ok = B.id>=0 && B.id<int(idshape.size()) && B.shape==idshape[B.id] && B.mat==idmat[B.id];
        if(ok)
        {
            const dem_shape &S = core.shapes[B.shape];
            double rho = core.mats[B.mat].rho;
            ok = fabs(B.m - rho*S.volume)<=1.0e-9*rho*S.volume
              && (B.Ib - rho*S.inertia_unit).norm()<=1.0e-9*rho*S.inertia_unit.norm();
        }
        if(!ok)
        {
            bad = 1;
            first = std::min(first,std::max(B.id,0));
        }
    }
    count = pgc->globalisum(count);
    bad = pgc->globalimax(bad);
    first = pgc->globalimin(first);
    if(count==nglobal && bad==0)
    return;

    if(myrank==0)
    {
        cout<<endl<<"DEM: error, the checkpoint does not belong to this "<<infile<<": ";
        if(count!=nglobal)
        cout<<count<<" particles in the checkpoint, "<<nglobal<<" in "<<infile;
        else
        cout<<"particle "<<first<<" has another shape, size or density";
        cout<<endl<<endl;
    }
    pgc->final(true);
}

void dem_f::ckpt_apply(lexer *p, ghostcell *pgc)
{
    ckpt_pending = false;

    printtime = ckpt_global[1];
    printcount = int(ckpt_global[2]);
    dt_old = ckpt_global[3];
    porinit = int(ckpt_global[4]);
    rkwarn = ckpt_global[5]>0.5;
    nsub = int(ckpt_global[6]);
    // length of the last DEM step, for the warm start of the first step after the restart
    core.cachedt = nsub>0 ? dt_old/double(nsub) : 0.0;
    maxiter_used = int(ckpt_global[7]);
    hullstate.assign(ckpt_global.begin()+8,ckpt_global.end());

    // the replicated particles after the set-up (tier 1 on this decomposition)
    std::set<int> tier1;
    for(auto &B : core.bodies)
    if(B.tier==1)
    tier1.insert(B.id);

    if(ckpt_same)
    {
        // the list of the rank as it was, the ghosts with their destinations, the caches
        const vector<double> &v = ckpt_ranks[0];
        dem_reader r(v,0);
        const size_t n = size_t(r.i());
        core.bodies.assign(n,dem_body());
        ghostdest.assign(n,vector<int>());
        for(size_t q=0; q<n; ++q)
        ckpt_unpack_full(r,core.bodies[q],ghostdest[q]);
        size_t pos = r.pos;
        ckpt_check(pgc,core.bodies);
        core.cache_restore(v,pos);
        rebuild_maps();
    }
    else
    {
        // all pieces: the owned particles of every piece, the replicated ones of piece 0
        std::map<int,dem_body> t1, t0;
        for(size_t piece=0; piece<ckpt_ranks.size(); ++piece)
        {
            const vector<double> &v = ckpt_ranks[piece];
            if(v.empty())
            continue;
            dem_reader r(v,0);
            const size_t n = size_t(r.i());
            vector<int> dest;
            for(size_t q=0; q<n; ++q)
            {
                dem_body B;
                ckpt_unpack_full(r,B,dest);
                if(B.ghost)
                continue;
                if(B.tier==1 && piece!=0)
                continue;
                (B.tier==1 ? t1 : t0)[B.id] = B;
            }
        }

        // tiers of this decomposition (set-up), owners by the centroid
        vector<dem_body> keep;
        auto put = [&](dem_body B, bool replicated)
        {
            B.ghost = false;
            B.vs = B.v;
            B.ws = B.w;
            if(replicated)
            {
                B.tier = 1;
                B.owner = -1;
                keep.push_back(B);
                return;
            }
            B.tier = 0;
            if(nearest_owner(B.x)==myrank)
            {
                B.owner = myrank;
                keep.push_back(B);
            }
        };
        for(auto &e : t1) put(e.second,tier1.count(e.first)>0);
        for(auto &e : t0) put(e.second,tier1.count(e.first)>0);
        // replicated first (as the set-up orders them)
        std::stable_sort(keep.begin(),keep.end(),[](const dem_body &a, const dem_body &b){ return a.tier>b.tier; });
        core.bodies.swap(keep);
        ckpt_check(pgc,core.bodies);
        ghostdest.clear();
        rebuild_maps();
        if(nproc>1)
        ghost_exchange(p,pgc);

        // the caches of all pieces (looked up by the key of the contact only)
        vector<double> all;
        size_t np=0, nu=0, nm=0;
        vector<double> cp, cu, cm;
        for(const vector<double> &v : ckpt_ranks)
        {
            if(v.empty())
            continue;
            dem_reader r(v,0);
            const size_t n = size_t(r.i());
            vector<int> dest;
            dem_body B;
            for(size_t q=0; q<n; ++q)
            ckpt_unpack_full(r,B,dest);
            size_t pos = r.pos;
            const size_t a = size_t(v[pos++]);
            cp.insert(cp.end(),v.begin()+pos,v.begin()+pos+5*a);
            pos += 5*a;
            np += a;
            const size_t b = size_t(v[pos++]);
            cu.insert(cu.end(),v.begin()+pos,v.begin()+pos+3*b);
            pos += 3*b;
            nu += b;
            // rolling and twisting friction (only written if there are any)
            if(pos<v.size())
            {
                const size_t c = size_t(v[pos++]);
                cm.insert(cm.end(),v.begin()+pos,v.begin()+pos+5*c);
                nm += c;
            }
        }
        all.push_back(double(np));
        all.insert(all.end(),cp.begin(),cp.end());
        all.push_back(double(nu));
        all.insert(all.end(),cu.begin(),cu.end());
        if(nm>0)
        {
            all.push_back(double(nm));
            all.insert(all.end(),cm.begin(),cm.end());
        }
        size_t pos = 0;
        core.cache_restore(all,pos);
    }

    ckpt_ranks.clear();
    ckpt_global.clear();

    int nown = 0;
    for(auto &B : core.bodies)
    if(!B.ghost && (B.tier==0 || myrank==0))
    ++nown;
    nown = pgc->globalisum(nown);
    if(p->mpirank==0)
    cout<<"DEM: restart from the checkpoint, "<<nown<<" particles"<<(ckpt_same ? "" : " (distributed again)")<<endl;
}
