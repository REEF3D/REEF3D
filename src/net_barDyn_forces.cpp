/*--------------------------------------------------------------------
REEF3D
Copyright 2018-2026 Tobias Martin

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
Author: Tobias Martin
--------------------------------------------------------------------*/

#include "fdm.h"
#include "ghostcell.h"
#include "lexer.h"
#include "net_barDyn.h"

void net_barDyn::getForces(lexer *p)
{
    // Reset matrix
    for(int i = 0; i < nK; i++)
    {
        forces_knot(i, 0) = 0.0;
        forces_knot(i, 1) = 0.0;
        forces_knot(i, 2) = 0.0;
    }

    // Add gravity
    gravityForce(p);

    // Add inertia
    inertiaForce(p);

    // Add drag; its share of the knots' forces is the hydrodynamic force on them (hydro_)
    hydro_ = forces_knot;
    dragForce(p);
    hydro_ = forces_knot - hydro_;

    // Relax forces
    forces_knot.col(0) -= xdot_.col(0) * p->X325_relX;
    forces_knot.col(1) -= xdot_.col(1) * p->X325_relY;
    forces_knot.col(2) -= xdot_.col(2) * p->X325_relZ;
}

void net_barDyn::gravityForce(lexer *p)
{
    for(int i = 0; i < nK; i++)
    {
        // Assign gravity force to knot
        forces_knot(i, 2) += -9.81 * (mass_knot(i) - weight_knot(i));
    }
}

void net_barDyn::inertiaForce(lexer *p)
{
    int index = 0;

    double c_a = 1.0;

    for(int i = 0; i < nK; i++)
    {
        if(i >= nfK[0][0])  // then i is an inner knot
        {
            int *&barsiKI = nfK[index];
            int &kI = barsiKI[0];

            // Assign inertia force to knot
            forces_knot(kI, 0) += (1.0 + c_a) * weight_knot(kI) * (coupledField[kI][0] - coupledFieldn[kI][0]) / dt_;
            forces_knot(kI, 1) += (1.0 + c_a) * weight_knot(kI) * (coupledField[kI][1] - coupledFieldn[kI][1]) / dt_;
            forces_knot(kI, 2) += (1.0 + c_a) * weight_knot(kI) * (coupledField[kI][2] - coupledFieldn[kI][2]) / dt_;

            index++;

            // cout<<weight_knot(kI)<<endl;
        }
    }
}

void net_barDyn::dragForce(lexer *p)
{
    // Screen force model of Kristiansen (2012)
    // Assign hydrodynamic forces to knot from each adjoint screen

    Fx = 0.0;
    Fy = 0.0;
    Fz = 0.0;

    int nBars;
    int index = 0;

    Vector3d v_rel(1, 3);
    Vector3d n_v(1, 3);
    Vector3d Fadd(1, 3);
    double v_mag, rho;

    for(int i = 0; i < nK; i++)
    {
        if(i >= nfK[0][0])  // then i is an inner knot
        {
            int *&barsiKI = nfK[index];
            int &kI = barsiKI[0];

            //- Count number of screens

            nBars = 4;

            for(int k = 1; k < 5; k++)
            {
                if(barsiKI[k] == -1)
                    nBars--;
            }

            //- Calculate relative velocity at knot

            v_rel << coupledField[kI][0] - xdot_(kI, 0),
                coupledField[kI][1] - xdot_(kI, 1),
                coupledField[kI][2] - xdot_(kI, 2);

            v_mag = v_rel.norm();
            n_v = v_rel / (v_mag + 1e-10);

            //- Access density at knot

            rho = coupledField[kI][3];

            //- Add hydrodynamic force contributions from each screen

            if(nBars == 2)  // Corner screens
            {
                forces_knot.row(i) += screenForce(p, rho, v_rel, n_v, v_mag, barsiKI[1], barsiKI[2]);
            }
            else if(nBars == 3)  // Edge screens
            {
                forces_knot.row(i) += screenForce(p, rho, v_rel, n_v, v_mag, barsiKI[1], barsiKI[3]);
                forces_knot.row(i) += screenForce(p, rho, v_rel, n_v, v_mag, barsiKI[2], barsiKI[3]);
            }
            else  // Inner screens
            {
                forces_knot.row(i) += screenForce(p, rho, v_rel, n_v, v_mag, barsiKI[1], barsiKI[4]);
                forces_knot.row(i) += screenForce(p, rho, v_rel, n_v, v_mag, barsiKI[4], barsiKI[2]);
                forces_knot.row(i) += screenForce(p, rho, v_rel, n_v, v_mag, barsiKI[2], barsiKI[3]);
                forces_knot.row(i) += screenForce(p, rho, v_rel, n_v, v_mag, barsiKI[1], barsiKI[3]);
            }

            // Sinker drag
            if(sinker_knot(i) > 0.0)  // the knots with a sinker (it was nK - nd - 1 on: the bottom ring of a wall, but
                                      // one knot too many on a cylinder or a cone, with nd knots in a ring)
            {
                double Re = sinker_d * v_mag / p->W2;

                double logRe = log10(Re);

                double cd_circ = min(1.45 + 8.55 * pow(Re, -0.9), 7.0);
                if(Re > 32)
                {
                    cd_circ =
                        -78.46675 + 254.73878 * logRe - 327.8864 * pow(logRe, 2.0) + 223.64577 * pow(logRe, 3.0) - 87.92234 * pow(logRe, 4.0) + 20.00769 * pow(logRe, 5.0) - 2.44894 * pow(logRe, 6.0) + 0.12479 * pow(logRe, 7.0);
                }

                Fadd = 0.5 * rho * sinker_d * sinker_l * v_rel * v_mag * cd_circ;

                forces_knot.row(i) += Fadd;

                Fx += Fadd(0);
                Fy += Fadd(1);
                Fz += Fadd(2);
            }

            // Knot drag
            Fadd = 0.5 * rho * PI / 4.0 * knot_d * knot_d * v_rel * v_mag * 1.5;
            forces_knot.row(i) += Fadd;
            Fx += Fadd(0);
            Fy += Fadd(1);
            Fz += Fadd(2);

            index++;
        }
    }
}

Eigen::Vector3d net_barDyn::screenForce(lexer *p, const double &rho, const Vector3d &v_rel, const Vector3d &n_d,
                                        const double &v_mag, const int b1, const int b2)
{
    //- Normal vector of screen n_s

    Vector3d s1 = x_.row(Ni[b1]) - x_.row(Pi[b1]);

    Vector3d s2 = x_.row(Ni[b2]) - x_.row(Pi[b2]);

    Vector3d n_s = s1.cross(s2);

    double A_panel = n_s.norm();

    // a panel folded to no area, or no flow through it, takes no force (and would divide by zero)
    if(A_panel < 1.0e-12 || v_mag < 1.0e-12)
    {
        return Vector3d::Zero();
    }

    n_s /= A_panel;
    n_s = SIGN(n_d.dot(n_s)) * n_s;

    //- Area and solidity of screen (Lader, 2003)

    double As, Sn;

    if(b1 <= nd)  // add one screen to the upper row of meshes
    {
        As = 0.5 * A_panel;

        Sn = p->X321_Sn[nNet] * 0.5 * l0[b1] * l0[b2] / As;
    }
    else
    {
        As = 0.25 * A_panel;

        Sn = p->X321_Sn[nNet] * 0.25 * l0[b1] * l0[b2] / As;
    }

    // a sheared panel has less area for the same twine: its solidity rises; held below 0.9, where the screen model
    // (1 - Sn)^2 in the drag coefficient) ends.  X 326 1: held at 0.45, where the drag coefficient of the screen
    // face-on reaches that of a solid plate (cd_circ Sn (2 - Sn)/(2 (1 - Sn)^2) = 1.15 cd_circ). Above, the drag of
    // a folding mesh grew without bound as its area shrank (4.6 times that of the undeformed mesh as a model cage
    // at 0.52 m/s folded its meshes to a third of their area, 37 times on a cage of 12 m swept flat at 1 m/s); the
    // drag folded the meshes further, and the knots' explicit drag failed within one sub-step.
    Sn = std::min(Sn, (p->X326 == 1) ? 0.45 : 0.9);

    //- Angle between velocity and normal vector

    // the dot product of two unit vectors can come out just above 1 in floating point: acos would give NaN
    double thetan = acos(std::max(-1.0, std::min(1.0, double(n_d.dot(n_s)))));

    //- Normal vector of lift force

    Vector3d n_l = (n_d.cross(n_s)).cross(n_d).normalized();

    //- Get drag and lift force coefficients

    double cd, cl;

    double v_mag_corr = v_mag;

    double error = 1.0;
    int nIt = 0;

    while(error > 1e-3 && nIt < 10)
    {
        error = v_mag_corr;

        screenForceCoeff(p, cd, cl, v_mag_corr, thetan, Sn);

        // Froude momentum theory: v cd/(2 (sqrt(1 + cd) - 1)), written as v (sqrt(1 + cd) + 1)/2, the same without the
        // division by zero of a panel along the flow (cd -> 0)
        v_mag_corr = v_mag * 0.5 * (sqrt(1.0 + std::max(cd, -1.0)) + 1.0);

        error = fabs(v_mag_corr - error);

        nIt++;
    }

    if(std::isnan(v_mag_corr))
    {
        v_mag_corr = v_mag;
        screenForceCoeff(p, cd, cl, v_mag_corr, thetan, Sn);
    }

    //- Calculate local forces

    double Fd = 0.5 * rho * As * pow(v_mag_corr, 2.0) * cd;
    double Fl = 0.5 * rho * As * pow(v_mag_corr, 2.0) * cl;

    //- Calculate global forces

    Fx += Fd * n_d(0) + Fl * n_l(0);
    Fy += Fd * n_d(1) + Fl * n_l(1);
    Fz += Fd * n_d(2) + Fl * n_l(2);

    return (Fd * n_d + Fl * n_l);
}

void net_barDyn::screenForceCoeff(
    lexer *p,
    double &cd,
    double &cl,
    const double &v_mag,
    const double &thetan,
    const double &Sn)
{
    //- Drag and lift force coefficients according to Kristiansen (2012)

    double a3 = 0.01387;
    double a5 = 0.01361;

    double b2 = 1.45;      // 1.22905;
    double b4 = 0.05369;   // 0.11155;
    double b6 = 0.000367;  // 0.0;

    // X 328 1: the lift of Martin, Kamath and Bihs (2020), the Fourier series of Kristiansen & Faltinsen (2012) fitted to
    // net panels at angles (with a3, a5 above). The set before took 20-30 % more lift than measured on the model cage
    // of Lader & Enerhaug (2005), 16 x 0.6 kg, at 0.33 and 0.52 m/s (13.0 and 35.2 N against about 10 and 29 N), this
    // one 10.8 and 28.1 N (Fish Swimming validation 45); the lift deforms the cage.
    if(p->X328 == 1)
    {
        b2 = 1.22905;
        b4 = 0.11155;
        b6 = 0.0;
    }

    double Re = d_c * v_mag / (p->W2 * (1 - Sn));

    double logRe = log10(Re);

    // double cd_circ = 1.1 + 4.0*pow(Re, -0.5);

    double cd_circ = min(1.45 + 8.55 * pow(Re, -0.9), 7.0);
    if(Re > 32)
    {
        cd_circ =
            -78.46675 + 254.73878 * logRe - 327.8864 * pow(logRe, 2.0) + 223.64577 * pow(logRe, 3.0) - 87.92234 * pow(logRe, 4.0) + 20.00769 * pow(logRe, 5.0) - 2.44894 * pow(logRe, 6.0) + 0.12479 * pow(logRe, 7.0);
    }

    double cd0 = cd_circ * Sn * (2.0 - Sn) / (2.0 * pow(1.0 - Sn, 2.0));

    double cn_piFourth =
        cd_circ * Sn * (2.0 - Sn) / (2.0 * pow(1.0 - Sn, 2.0)) * pow(cos(PI / 4.0), 2.0);

    double ct_piFourth = PI / 4.0 * 4.0 * cn_piFourth / (8.0 + cn_piFourth);

    double cl0 = (0.5 * cd0 - ct_piFourth) / sqrt(2.0);

    cd = cd0 * ((1.0 - a3 - a5) * cos(thetan) + a3 * cos(3.0 * thetan) + a5 * cos(5.0 * thetan));

    cl = cl0 * (b2 * sin(2.0 * thetan) + b4 * sin(4.0 * thetan) + b6 * sin(6.0 * thetan));

    // Y 1 1: the simulation-based model of Martin et al. (2022), fitted for 0.1 < u < 1 m/s, 0.5 < d < 3 mm and
    // 0.01 < l < 0.03 m. Outside, its polynomials have no bound (25 to 40 times the drag of flat panels with bars of
    // 78-80 mm, Balash 2007; Fish Swimming validation 43): a net whose twine or bar is outside keeps the screen model
    // above (with a warning, once), and the velocity is held in the range of the fit.
    const bool y1Fit = d_c >= 0.5e-3 * (1.0 - 1.0e-9) && d_c <= 3.0e-3 * (1.0 + 1.0e-9) && l_c >= 0.01 * (1.0 - 1.0e-9) && l_c <= 0.03 * (1.0 + 1.0e-9);

    if(p->Y1 == 1 && !y1Fit)
    {
        static bool warned = false;

        if(!warned && p->mpirank == 0)
            cout << "Y 1 1: the twine (" << d_c * 1000.0 << " mm) or the bar (" << l_c * 1000.0 << " mm) of a net is outside the fit of the simulation-based screen model (0.5-3 mm, 10-30 mm): it keeps the screen model of Kristiansen & Faltinsen" << endl;

        warned = true;
    }

    if(p->Y1 == 1 && y1Fit)
    {
        const double vY = std::max(0.1, std::min(1.0, v_mag));  // the velocity held in the fit

        // Simulation-based screen force model

        double theta = thetan * 180 / PI;
        vector<double> p0{-0.132, 340.797, -59.643, -9.129, 2.245, -12473.957, 0.063, 27831.591, 1458.245, 0.619};
        vector<double> p45{-0.123, 205.486, -40.789, -22.592, -10.21, -12828.831, 0.297, 60436.89, 1787.102, -0.121, -24020.784, 706.455, 3775.06, 253.464, -9.623, 128457.65, -0.025, -21641.925, -9227634.55, 0.368};
        vector<double> pl{-0.063, 66.287, -10.840, -11.374, 1.386, -2605.979, 0.036, 9838.141, 267.245, 0.113};

        cd0 = p0[0] * vY + p0[1] * d_c + p0[2] * l_c + p0[3] * vY * d_c + p0[4] * vY * l_c + p0[5] * d_c * l_c + p0[6] * vY * vY + p0[7] * d_c * d_c + p0[8] * l_c * l_c + p0[9];

        double cd45 = p45[0] * vY + p45[1] * d_c + p45[2] * l_c + p45[3] * vY * d_c + p45[4] * vY * l_c + p45[5] * d_c * l_c + p45[6] * vY * vY + p45[7] * d_c * d_c + p45[8] * l_c * l_c + p45[9] * vY * vY * vY + p45[10] * l_c * l_c * l_c + p45[11] * vY * d_c * l_c + p45[12] * vY * d_c * d_c + p45[13] * vY * l_c * l_c + p45[14] * d_c * vY * vY + p45[15] * d_c * l_c * l_c + p45[16] * l_c * vY * vY + p45[17] * l_c * d_c * d_c + p45[18] * d_c * d_c * d_c + p45[19];

        double cl45 = pl[0] * vY + pl[1] * d_c + pl[2] * l_c + pl[3] * vY * d_c + pl[4] * vY * l_c + pl[5] * d_c * l_c + pl[6] * vY * vY + pl[7] * d_c * d_c + pl[8] * l_c * l_c + pl[9];

        double a = -0.000493827160494 * (cd45 - cd0) - 0.000246913580247 * cd0;
        double b = 0.044444444444444 * (cd45 - cd0) + 0.011111111111111 * cd0;
        cd = cd0 + a * theta * theta + b * theta;

        a = -0.000493827160494 * cl45;
        b = 0.044444444444444 * cl45;
        cl = a * theta * theta + b * theta;
    }
}

void net_barDyn::netForces(lexer *p, double &Xne, double &Yne, double &Zne, double &Kne, double &Mne, double &Nne)
{
    Xne = 0.0;
    Yne = 0.0;
    Zne = 0.0;
    Kne = 0.0;
    Mne = 0.0;
    Nne = 0.0;

    double Xne_i, Yne_i, Zne_i;
    Vector3d T_knot, x_ij;
    int knotJ, barI;

    Tne = 0.0;

    // Calculate force distribution from vertical twines at the top
    for(int knotI = 0; knotI < nbK; knotI++)
    {
        barI = nfbK[knotI];
        // Find bar vector
        if(Pi[barI] == knotI)
        {
            knotJ = Ni[barI];
        }
        else
        {
            knotJ = Pi[barI];
        }

        // Normal vector
        x_ij = (x_.row(knotJ) - x_.row(knotI)).normalized();

        // Calculate force contributions
        Xne_i = T_(barI) * x_ij(0);
        Yne_i = T_(barI) * x_ij(1);
        Zne_i = T_(barI) * x_ij(2);

        // Add force distribution
        Tne += T_(barI);
        Xne += Xne_i;
        Yne += Yne_i;
        Zne += Zne_i;

        // Add moment distribution
        Kne += (x_(knotI, 1) - p->yg) * Zne_i - (x_(knotI, 2) - p->zg) * Yne_i;
        Mne += (x_(knotI, 2) - p->zg) * Xne_i - (x_(knotI, 0) - p->xg) * Zne_i;
        Nne += (x_(knotI, 0) - p->xg) * Yne_i - (x_(knotI, 1) - p->yg) * Xne_i;
    }
}
