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

#include "6DOF_geometry.h"
#include "6DOF_obj_2D.h"
#include "ghostcell.h"
#include "lexer.h"
#include "slice.h"
#include <cmath>

void sixdof_obj_2D::ray_cast_2D_z(lexer *p, ghostcell *pgc, int ts, int te)
{
    double ys, ye, zs, ze;
    double Px, Py, Pz;
    double Qx, Qy, Qz;
    double Rx, Ry, Rz;
    double Ax, Ay, Az;
    double Bx, By, Bz;
    double Cx, Cy, Cz;
    double PQx, PQy, PQz;
    double PAx, PAy, PAz;
    double PBx, PBy, PBz;
    double PCx, PCy, PCz;
    double Mx, My, Mz;
    int is, ie, js, je, ks, ke;
    double u, v, w;
    double denom;
    int checkin;
    double psi = 1.0e-8 * p->DXM;

    for(n = ts; n < te; ++n)
    {

        Ax = tri_x[n][0];
        Ay = tri_y[n][0];
        Az = tri_z[n][0];

        Bx = tri_x[n][1];
        By = tri_y[n][1];
        Bz = tri_z[n][1];

        Cx = tri_x[n][2];
        Cy = tri_y[n][2];
        Cz = tri_z[n][2];

        checkin = 0;

        if(Ax >= p->global_xmin && Ax <= p->global_xmax && Ay >= p->global_ymin && Ay <= p->global_ymax)
            checkin = 1;

        if(Bx >= p->global_xmin && Bx <= p->global_xmax && By >= p->global_ymin && By <= p->global_ymax)
            checkin = 1;

        if(Cx >= p->global_xmin && Cx <= p->global_xmax && Cy >= p->global_ymin && Cy <= p->global_ymax)
            checkin = 1;

        if(Az > p->wd + psi && Bz > p->wd + psi && Cz > p->wd + psi)
            checkin = 0;

        if(checkin == 1)
        {
            xs = MIN3(Ax, Bx, Cx);
            xe = MAX3(Ax, Bx, Cx);

            ys = MIN3(Ay, By, Cy);
            ye = MAX3(Ay, By, Cy);

            is = p->posc_i(xs);
            ie = p->posc_i(xe);

            js = p->posc_j(ys);
            je = p->posc_j(ye);

            xs = MIN3(Ax, Bx, Cx) - epsi * p->DXP[is + marge];
            xe = MAX3(Ax, Bx, Cx) + epsi * p->DXP[ie + marge];

            ys = MIN3(Ay, By, Cy) - epsi * p->DYP[js + marge];
            ye = MAX3(Ay, By, Cy) + epsi * p->DYP[je + marge];

            is = p->posc_i(xs);
            ie = p->posc_i(xe);

            js = p->posc_j(ys);
            je = p->posc_j(ye);

            is = MAX(is, 0);
            ie = MIN(ie, p->knox);

            js = MAX(js, 0);
            je = MIN(je, p->knoy);

            for(i = is; i < ie; i++)
                for(j = js; j < je; j++)
                {
                    Px = p->XP[IP] - psi;
                    Py = p->YP[JP] + psi;
                    Pz = p->global_zmin - 10.0 * p->DXM;

                    Qx = p->XP[IP] - psi;
                    Qy = p->YP[JP] + psi;
                    Qz = p->global_zmax + 10.0 * p->DXM;

                    PQx = Qx - Px;
                    PQy = Qy - Py;
                    PQz = Qz - Pz;

                    PAx = Ax - Px;
                    PAy = Ay - Py;
                    PAz = Az - Pz;

                    PBx = Bx - Px;
                    PBy = By - Py;
                    PBz = Bz - Pz;

                    PCx = Cx - Px;
                    PCy = Cy - Py;
                    PCz = Cz - Pz;

                    // uvw
                    Mx = PQy * Pz - PQz * Py;
                    My = PQz * Px - PQx * Pz;
                    Mz = PQx * Py - PQy * Px;

                    u = PQx * (Cy * Bz - Cz * By) + PQy * (Cz * Bx - Cx * Bz) + PQz * (Cx * By - Cy * Bx) + Mx * (Cx - Bx) + My * (Cy - By) + Mz * (Cz - Bz);

                    v = PQx * (Ay * Cz - Az * Cy) + PQy * (Az * Cx - Ax * Cz) + PQz * (Ax * Cy - Ay * Cx) + Mx * (Ax - Cx) + My * (Ay - Cy) + Mz * (Az - Cz);

                    w = PQx * (By * Az - Bz * Ay) + PQy * (Bz * Ax - Bx * Az) + PQz * (Bx * Ay - By * Ax) + Mx * (Bx - Ax) + My * (By - Ay) + Mz * (Bz - Az);

                    int check = 1;
                    if(u == 0.0 && v == 0.0 && w == 0.0)
                        check = 0;

                    if((u > 0.0 && v > 0.0 && w > 0.0) || (u < 0.0 && v < 0.0 && w < 0.0))  //&& check==1)
                    {
                        denom = 1.0 / (u + v + w);
                        u *= denom;
                        v *= denom;
                        w *= denom;

                        Rz = u * Az + v * Bz + w * Cz;

                        k = p->posc_k(Rz);

                        int distcheck = 1;

                        if(Rz < p->ZP[KP])
                            if(k >= 0 && k < p->knoz)
                                if(fsio(i, j) < 0)
                                    distcheck = 0;

                        if(Rz >= p->ZP[KP])
                            if(k >= 0 && k < p->knoz)
                                if(fsio(i, j) < 0)
                                    distcheck = 0;

                        if(p->wd - Rz > 0.0)
                            draft(i, j) = MAX(p->wd - Rz, draft(i, j));
                    }
                }
        }
    }
}

//  ray_cast_2D_z with the window (ray_cast_2D): over the triangles not above the still water level (rlz) on threads
//  (REEF3D_SFLOW_SHIP_THREADS), each thread the largest draft of its triangles per cell, then the largest of the threads:
//  the same numbers as ray_cast_2D_z (the largest of the same values). The cells of a triangle from the position lookup
//  of the grid inside it (read only, on the threads), outside it afterwards on this thread (ray_z_tri, as ray_cast_2D_z)
void sixdof_obj_2D::ray_cast_2D_z_window(lexer *p)
{
    const int nw = wi1 - wi0, nh = wj1 - wj0;

    if(nw <= 0 || nh <= 0)
        return;

    // the lookup tables of the grid set up before the threads use them
    p->posc_i(p->XN[marge]);
    p->posc_j(p->YN[marge]);

    const int nt = int(rlz.size());
    const int T = MAX(1, MIN(ship_threads(), nt / 2000 + 1));
    const size_t nc = size_t(nw) * size_t(nh);
    zbuf.assign(nc * T, -HUGE_VAL);
    std::vector<std::vector<int>> later(T);

    sixdof_geometry::parallel(T, [&](int t)
                              {
    double *zb = zbuf.data() + nc*t;
    const int k0 = int((long)nt*t/T), k1 = int((long)nt*(t+1)/T);

    for(int kk=k0; kk<k1; ++kk)
    if(!ray_z_tri(p,rlz[kk],zb,true))
    later[t].push_back(rlz[kk]); });

    for(int t = 0; t < T; ++t)
        for(const int n : later[t])
            ray_z_tri(p, n, zbuf.data(), false);

    // the largest of the threads (-HUGE_VAL: no ray of the thread hit the cell)
    for(int t = 0; t < T; ++t)
    {
        const double *zb = zbuf.data() + nc * t;

        for(int ii = wi0; ii < wi1; ++ii)
            for(int jj = wj0; jj < wj1; ++jj)
            {
                const double d = zb[size_t(ii - wi0) * nh + (jj - wj0)];

                if(d > -HUGE_VAL)
                    draft(ii, jj) = MAX(d, draft(ii, jj));
            }
    }
}

//  ... one triangle n into zb (the cells of the window): the arithmetic of ray_cast_2D_z; fast: only with the positions
//  inside the grid (false back without anything done if one is outside)
bool sixdof_obj_2D::ray_z_tri(lexer *p, int n, double *zb, bool fast)
{
    const double psi = 1.0e-8 * p->DXM;
    const int nh = wj1 - wj0;

    const double Ax = tri_x[n][0], Ay = tri_y[n][0], Az = tri_z[n][0];
    const double Bx = tri_x[n][1], By = tri_y[n][1], Bz = tri_z[n][1];
    const double Cx = tri_x[n][2], Cy = tri_y[n][2], Cz = tri_z[n][2];

    int checkin = 0;

    if(Ax >= p->global_xmin && Ax <= p->global_xmax && Ay >= p->global_ymin && Ay <= p->global_ymax)
        checkin = 1;

    if(Bx >= p->global_xmin && Bx <= p->global_xmax && By >= p->global_ymin && By <= p->global_ymax)
        checkin = 1;

    if(Cx >= p->global_xmin && Cx <= p->global_xmax && Cy >= p->global_ymin && Cy <= p->global_ymax)
        checkin = 1;

    if(Az > p->wd + psi && Bz > p->wd + psi && Cz > p->wd + psi)
        checkin = 0;

    if(checkin == 0)
        return true;

    const double x0 = p->XN[marge], x1 = p->XN[p->knox + marge];
    const double y0 = p->YN[marge], y1 = p->YN[p->knoy + marge];
    auto in = [&](double x, double y)
    { return x >= x0 && x < x1 && y >= y0 && y < y1; };

    if(fast && !(in(MIN3(Ax, Bx, Cx), MIN3(Ay, By, Cy)) && in(MAX3(Ax, Bx, Cx), MAX3(Ay, By, Cy))))
        return false;

    int is = p->posc_i(MIN3(Ax, Bx, Cx));
    int ie = p->posc_i(MAX3(Ax, Bx, Cx));
    int js = p->posc_j(MIN3(Ay, By, Cy));
    int je = p->posc_j(MAX3(Ay, By, Cy));

    const double xs = MIN3(Ax, Bx, Cx) - epsi * p->DXP[is + marge];
    const double xe = MAX3(Ax, Bx, Cx) + epsi * p->DXP[ie + marge];
    const double ys = MIN3(Ay, By, Cy) - epsi * p->DYP[js + marge];
    const double ye = MAX3(Ay, By, Cy) + epsi * p->DYP[je + marge];

    if(fast && !(in(xs, ys) && in(xe, ye)))
        return false;

    // (the window holds the hull and a margin of 37 cells and more, ship_window)
    is = MAX(p->posc_i(xs), wi0);
    ie = MIN(p->posc_i(xe), wi1);
    js = MAX(p->posc_j(ys), wj0);
    je = MIN(p->posc_j(ye), wj1);

    for(int ii = is; ii < ie; ++ii)
        for(int jj = js; jj < je; ++jj)
        {
            const double Px = p->XP[ii + marge] - psi;
            const double Py = p->YP[jj + marge] + psi;
            const double Pz = p->global_zmin - 10.0 * p->DXM;

            const double Qx = p->XP[ii + marge] - psi;
            const double Qy = p->YP[jj + marge] + psi;
            const double Qz = p->global_zmax + 10.0 * p->DXM;

            const double PQx = Qx - Px;
            const double PQy = Qy - Py;
            const double PQz = Qz - Pz;

            const double Mx = PQy * Pz - PQz * Py;
            const double My = PQz * Px - PQx * Pz;
            const double Mz = PQx * Py - PQy * Px;

            double u = PQx * (Cy * Bz - Cz * By) + PQy * (Cz * Bx - Cx * Bz) + PQz * (Cx * By - Cy * Bx) + Mx * (Cx - Bx) + My * (Cy - By) + Mz * (Cz - Bz);

            double v = PQx * (Ay * Cz - Az * Cy) + PQy * (Az * Cx - Ax * Cz) + PQz * (Ax * Cy - Ay * Cx) + Mx * (Ax - Cx) + My * (Ay - Cy) + Mz * (Az - Cz);

            double w = PQx * (By * Az - Bz * Ay) + PQy * (Bz * Ax - Bx * Az) + PQz * (Bx * Ay - By * Ax) + Mx * (Bx - Ax) + My * (By - Ay) + Mz * (Bz - Az);

            if((u > 0.0 && v > 0.0 && w > 0.0) || (u < 0.0 && v < 0.0 && w < 0.0))
            {
                const double denom = 1.0 / (u + v + w);
                u *= denom;
                v *= denom;
                w *= denom;

                const double Rz = u * Az + v * Bz + w * Cz;

                if(p->wd - Rz > 0.0)
                {
                    double &d = zb[size_t(ii - wi0) * nh + (jj - wj0)];
                    d = MAX(p->wd - Rz, d);
                }
            }
        }

    return true;
}
