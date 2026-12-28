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

#include"hydro_sewer_section.h"
#include<algorithm>
#include<cmath>

namespace
{
const double pi = 3.14159265358979323846;

// half of the angle of the wetted arc
double half_angle(double h, double D)
{
    return std::acos(std::max(-1.0,std::min(1.0,1.0-2.0*h/D)));
}
}

bool hydro_sewer_section::custom(double height, const std::vector<double> &y, const std::vector<double> &w)
{
    type = CUSTOM;
    H = height;
    B = 0.0;
    cy.clear();
    cw.clear();

    if(y.empty() || y.size()!=w.size() || y[0]<0.0 || y[0]>=1.0 || H<=0.0)
    return false;

    // closed at the bottom when the first width stands above it, the last width goes on to the crown
    if(y[0]>0.0)
    {
        cy.push_back(0.0);
        cw.push_back(0.0);
    }

    for(size_t k=0;k<y.size() && (k==0 || y[k-1]<1.0);++k)
    {
        if(w[k]<0.0 || (k>0 && y[k]<y[k-1]))
        return false;

        cy.push_back(std::min(y[k],1.0)*H);
        cw.push_back(w[k]*H);
        B = std::max(B,cw.back());
    }

    if(cy.back()<H)
    {
        cy.push_back(H);
        cw.push_back(cw.back());
    }

    const size_t m = cy.size();
    ca.assign(m,0.0);
    cp.assign(m,cw[0]);
    ca1.assign(m,0.0);
    ca2.assign(m,0.0);
    cw1.assign(m,cw[0]);
    cw2.assign(m,0.0);

    for(size_t k=1;k<m;++k)
    {
        const double d = cy[k]-cy[k-1], e = cw[k]-cw[k-1];
        ca[k] = ca[k-1] + 0.5*(cw[k-1]+cw[k])*d;
        cp[k] = cp[k-1] + 2.0*std::sqrt(d*d + 0.25*e*e);
        cw1[k] = cw1[k-1] + std::max(e,0.0);
        cw2[k] = cw2[k-1] + std::max(-e,0.0);
        ca1[k] = ca1[k-1] + 0.5*(cw1[k-1]+cw1[k])*d;
        ca2[k] = ca2[k-1] + 0.5*(cw2[k-1]+cw2[k])*d;
    }
    return ca.back()>0.0;
}

// CUSTOM: the corner below the depth 0 < h < H
int hydro_sewer_section::part(double h) const
{
    return (int)(std::upper_bound(cy.begin(),cy.end(),h) - cy.begin()) - 1;
}

double hydro_sewer_section::area(double h) const
{
    if(h<=0.0)
    return 0.0;

    if(type==CUSTOM)
    {
        if(h>=H)
        return ca.back();

        const int k = part(h);
        return ca[k] + 0.5*(cw[k]+width(h))*(h-cy[k]);
    }

    if(type==CIRCULAR)
    {
        if(h>=H)
        return 0.25*pi*H*H;

        const double a = half_angle(h,H);
        return 0.25*H*H*(a - 0.5*std::sin(2.0*a));
    }

    if(type==RECT_CLOSED)
    return B*std::min(h,H);

    if(type==RECT_OPEN)
    return B*h;

    const double hh = std::min(h,H);
    return (B + 0.5*(s1+s2)*hh)*hh + (B + (s1+s2)*H)*std::max(h-H,0.0);
}

double hydro_sewer_section::width(double h) const
{
    if(h<=0.0 || (closed() && h>=H))
    return 0.0;

    if(type==CIRCULAR)
    return 2.0*std::sqrt(h*(H-h));

    if(type==CUSTOM)
    {
        const int k = part(h);
        return cw[k] + (cw[k+1]-cw[k])*(h-cy[k])/(cy[k+1]-cy[k]);
    }

    if(type==TRAPEZOIDAL)
    return B + (s1+s2)*std::min(h,H);

    return B;
}

double hydro_sewer_section::hydraulic_radius(double h) const
{
    if(h<=0.0)
    return 0.0;

    double P;

    if(type==CUSTOM)
    {
        if(h>=H)
        P = cp.back() + cw.back();

        else
        {
            const int k = part(h);
            P = cp[k] + (cp[k+1]-cp[k])*(h-cy[k])/(cy[k+1]-cy[k]);
        }
    }

    else
    if(type==CIRCULAR)
    P = h>=H ? pi*H : H*half_angle(h,H);

    else
    if(type==RECT_CLOSED)
    P = h>=H ? 2.0*(B+H) : B + 2.0*h;

    else
    if(type==RECT_OPEN)
    P = B + 2.0*h;

    else
    P = B + std::min(h,H)*(std::sqrt(1.0+s1*s1) + std::sqrt(1.0+s2*s2)) + 2.0*std::max(h-H,0.0);

    return area(h)/P;
}

double hydro_sewer_section::critical(double E) const
{
    if(E<=0.0)
    return 0.0;

    // E = h + A/(2 W), monotone in h; at the crown of a closed section W = 0: the pipe runs full
    double lo = 0.0, hi = closed() ? std::min(E,H) : E;

    for(int k=0;k<50 && hi-lo>1.0e-9*E;++k)
    {
        const double h = 0.5*(lo+hi), W = width(h);

        if(W>0.0 && h + 0.5*area(h)/W < E)
        lo = h;

        else
        hi = h;
    }

    return 0.5*(lo+hi);
}

double hydro_sewer_section::full_width_depth() const
{
    if(type==CIRCULAR)
    return 0.5*H;

    if(type==TRAPEZOIDAL || type==CUSTOM)
    return H;

    return 0.0;
}

void hydro_sewer_section::split(double h, double &A1, double &W1, double &A2, double &W2) const
{
    A1 = W1 = A2 = W2 = 0.0;

    if(h<=0.0)
    return;

    if(type==CIRCULAR)
    {
        const double w = h<H ? 2.0*std::sqrt(h*(H-h)) : 0.0;
        const double A = h<H ? 0.25*H*H*half_angle(h,H) - 0.5*(0.5*H-h)*w : 0.25*pi*H*H;

        if(h<=0.5*H)
        {
            A1 = A;
            W1 = w;
            return;
        }

        A1 = 0.125*pi*H*H + H*(h-0.5*H);
        W1 = H;
        A2 = A1 - A;
        W2 = W1 - w;
        return;
    }

    if(type==CUSTOM)
    {
        if(h>=H)
        {
            W1 = cw1.back();
            W2 = W1;                            // a width at the crown ends there
            A1 = ca1.back() + W1*(h-H);
            A2 = ca2.back() + W2*(h-H);
            return;
        }

        const int k = part(h);
        const double d = h-cy[k], f = d/(cy[k+1]-cy[k]);
        W1 = cw1[k] + (cw1[k+1]-cw1[k])*f;
        W2 = cw2[k] + (cw2[k+1]-cw2[k])*f;
        A1 = ca1[k] + 0.5*(cw1[k]+W1)*d;
        A2 = ca2[k] + 0.5*(cw2[k]+W2)*d;
        return;
    }

    if(type==RECT_CLOSED)
    {
        A1 = B*h;
        W1 = B;
        A2 = B*std::max(h-H,0.0);
        W2 = h>H ? B : 0.0;
        return;
    }

    A1 = area(h);
    W1 = width(h);
}
