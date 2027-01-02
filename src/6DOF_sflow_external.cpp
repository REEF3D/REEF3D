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

// SFLOW ship waves (X 10 3) with the external rigid-body dynamics (6DOF_external.h, REEF3D::CORAL, coral.txt fluid_body).
//
// The ship is a pressure on the water surface, the weight of the hull (X 400). SFLOW moves it once per step, at its end.
// Two-way (fluid_body): CORAL owns the horizontal motion of the ship (surge, sway, yaw). It steps from t^n to t^n + dt
// with the loads of the committed samples (extrapolated, no predictor: the pressure of the patch does not answer the
// acceleration of the ship within the step, so the coupling is stable without an added mass); the patch takes the pose
// at t^n + dt. The loads at the end of the step (sixdof_obj_2D::squat_sflow) are committed.
// X 402 3: the water in the cross flow below the hull answers the acceleration of the ship at once; that added mass goes to
// CORAL with the loads (6DOF_sflow_cross.cpp).
// The semi-implicit step (A 210 11/12/13) solves the water level with the ship at its new place, and the loads act on the ship
// in the next step. In large steps a moored ship swayed up by itself: stable where a wave crosses 0.7 of the beam in a step,
// not at 1.7 (with 30 % of the displaced mass 0.35 and 0.7; a barge of 0.6 m beam, validation 67). The time step is therefore
// at most 0.4 B/sqrt(g h), B the beam of the narrowest ship that CORAL moves (for a lighter one than its displaced water times
// the root of the ratio), h the largest depth beside it (ext_dt).
// The vertical force on the ship is its weight: heave, roll and pitch follow the water surface at rest in CORAL, their
// quasi-static values are the squat of the hull (REEF3D_6DOF_squat). A force off the centre of gravity in height needs a
// planar or prismatic joint in coral.txt.
// One-way (fluid_body ... one_way): the ship moves as prescribed (X 210, X 240), CORAL gets its horizontal loads.
//
// Mass and inertia: X 22 and X 24, without them those of the displaced water. Not with checkpoints. SFLOW on a device (N 60):
// on the host, in the windows around the hulls (sflow_f::device_loads).

#include"6DOF_sflow.h"
#include"6DOF_external.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"

bool sixdof_sflow::ext_drives(int nb) const
{
    return pext!=nullptr && pext->drives(nb) && !pext->one_way(nb);
}

void sixdof_sflow::ext_connect(lexer *p, ghostcell *pgc)
{
    ext_checked = true;

    sixdof_external *e = sixdof_external::instance();

    if(e==nullptr)
    return;

    bool any = false;

    for(int nb=0; nb<number6DOF; ++nb)
    any = any || e->drives(nb);

    if(!any)
    return;

    hull_boxes(p);

    string why;

    if(p->X400!=2 && p->X400!=10)
    why = "needs a hull (X 400 2 or 10)";

    if(p->I45==1 || p->P48>0 || p->P48_dt>0.0)
    why = "not with checkpoints (P 48, I 45)";

    if(p->X350==1 && p->mpirank==0)
    cout<<"6DOF SFLOW: the ship module X 350 is not used with ship waves (X 10 3): propeller, rudder and drag in the external model"<<endl;

    pext = e;
    ext_time = p->simtime;
    ext_mass.assign(number6DOF,0.0);

    for(int nb=0; nb<number6DOF && why.empty(); ++nb)
    if(pext->drives(nb))
    {
        double m;
        Eigen::Vector3d cg;
        Eigen::Matrix3d R, I, Id;

        fb_obj[nb]->external_properties(m,cg,R,I);
        fb_obj[nb]->external_displacement(p,pgc,hull_parts(p,nullptr,press,nb),m,Id);

        ext_light.resize(number6DOF,1.0);
        if(p->X22==1 && m>0.0)
        ext_light[nb] = MIN(p->X22_m/m,1.0);

        if(p->X22==1)
        {
        Id *= p->X22_m/(m>0.0 ? m : p->X22_m);
        m = p->X22_m;
        }

        if(p->X24!=1)
        I = Id;

        if(m<=0.0)
        {
        why = "the ship has no draft at the start (X 207): give its mass (X 22) and inertia (X 24)";
        break;
        }

        ext_mass[nb] = m;
        pext->connect(nb,m,cg,R,I);

        if(p->mpirank==0)
        cout<<"6DOF SFLOW: the ship "<<(pext->one_way(nb) ? "gives its loads to" : "follows")<<" the external dynamics, mass "
        <<m<<" kg, Izz "<<I(2,2)<<" kg m2"<<endl;
    }

    if(!why.empty())
    {
        if(p->mpirank==0)
        cout<<"6DOF SFLOW: external dynamics (fluid_body): "<<why<<endl;

        pgc->final(true);
        exit(1);
    }

    // the ship at rest at the start: its weight, no horizontal load
    std::vector<sixdof_external::vec6> F(number6DOF,sixdof_external::vec6::Zero());

    for(int nb=0; nb<number6DOF; ++nb)
    F[nb](2) = ext_mass[nb]*fabs(p->W22);

    pext->fluid_loads(p->simtime,F,std::vector<sixdof_external::mat6>(),false);
}

void sixdof_sflow::ext_stage(lexer *p, int nb)
{
    const double t1 = p->simtime + p->dt;

    // the first ship steps the model
    if(ext_time<t1)
    {
    pext->advance(p->simtime,t1);
    ext_time = t1;
    }

    Eigen::Vector3d xc, v, w;
    Eigen::Matrix3d R;

    pext->state(nb,t1,xc,R,v,w);
    fb_obj[nb]->external_set_state(xc,R,v,w);
}

void sixdof_sflow::ext_loads(lexer *p)
{
    std::vector<sixdof_external::vec6> F(number6DOF);

    for(int nb=0; nb<number6DOF; ++nb)
    fb_obj[nb]->external_horizontal_load(ext_mass[nb],p,F[nb]);

    // X 402 3: the added mass of the cross flow below the hull goes over as such, the loads without its part
    std::vector<sixdof_external::mat6> A;
    if(cross())
    {
        A.assign(number6DOF*number6DOF,sixdof_external::mat6::Zero());

        const int id[3] = {0,1,5};
        for(int nb=0; nb<number6DOF; ++nb)
        if(ext_drives(nb))
        {
            const Eigen::Vector3d f = fb_obj[nb]->crossm*fb_obj[nb]->crossa;
            for(int q=0; q<3; ++q)
            {
            F[nb](id[q]) += f(q);
            for(int m=0; m<3; ++m)
            A[nb*number6DOF+nb](id[q],id[m]) = fb_obj[nb]->crossm(q,m);
            }
        }
    }

    pext->fluid_loads(p->simtime,F,A,false);

    // one-way: the model follows to the time of the loads
    if(ext_time<p->simtime)
    {
    pext->advance(ext_time,p->simtime);
    ext_time = p->simtime;
    }
}

double sixdof_sflow::ext_dt(lexer *p, fdm2D *b, ghostcell *pgc)
{
    double B = 1.0e20;

    if(mid && !hbox.empty())
    for(int nb=0; nb<number6DOF; ++nb)
    if(ext_drives(nb))
    B = MIN(B,(hbox[nb].y1 - hbox[nb].y0)*sqrt(ext_light[nb]));

    if(B>1.0e19 || p->N48==0)
    return 1.0e20;

    double h = 0.0;
    const double rg = p->W1*fabs(p->W22);

    for(int nb=0; nb<(win ? number6DOF : 1); ++nb)
    {
    const sflow_cells w = cells_of(p,nb);

        for(i=w.i0; i<w.i1; ++i)
        for(j=w.j0; j<w.j1; ++j)
        PSLICECHECK4
        WETDRY
        if(press(i,j)<0.0)
        h = MAX(h,b->WL(i,j) - press(i,j)/rg);
    }

    h = pgc->globalmax(h);

    return h>0.0 ? 0.4*B/sqrt(fabs(p->W22)*h) : 1.0e20;
}

void sixdof_obj_2D::external_displacement(lexer *p0, ghostcell *pgc, const std::vector<sflow_hull_part> &parts, double &m,
                                          Eigen::Matrix3d &I)
{
    double s[5] = {0.0,0.0,0.0,0.0,0.0};

    for(const sflow_hull_part &g : parts)
    {
    lexer *p = g.p;
    slice &press = *g.press;

    for(i=g.i0; i<g.i1; ++i)
    for(j=g.j0; j<g.j1; ++j)
    PSLICECHECK4
    if(g.hide==nullptr || g.hide[IJ]!=1)
    {
        const double xc = p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP], yc = p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP];

        // (several ships with the smoothed pressure: each its part of it)
        const double part = boxes.empty() ? 1.0 : soft_on ? own_part(xc,yc) : (own_cell(xc,yc) ? 1.0 : 0.0);

        if(part==0.0)
        continue;

        const double d = -press(i,j)/(p0->W1*fabs(p0->W22));
        const double dm = p0->W1*d*part*p->cellarea(i,j);
        const double rx = (p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP]) - c_(0);
        const double ry = (p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP]) - c_(1);
        const double rz = p0->wd - 0.5*d - c_(2);

        s[0] += dm;
        s[1] += dm*(ry*ry + rz*rz + d*d/12.0);
        s[2] += dm*(rx*rx + rz*rz + d*d/12.0);
        s[3] += dm*(rx*rx + ry*ry);
        s[4] -= dm*rx*ry;
    }
    }

    for(int q=0; q<5; ++q)
    s[q] = pgc->globalsum(s[q]);

    m = s[0];

    // in the axes of the body
    I << s[1],s[4],0.0, s[4],s[2],0.0, 0.0,0.0,s[3];
    I = R_.transpose()*I*R_;
}

void sixdof_obj_2D::external_horizontal_load(double m, lexer *p, Eigen::Matrix<double,6,1> &F) const
{
    F << Xe, Ye, m*fabs(p->W22), 0.0, 0.0, Ne;
}
