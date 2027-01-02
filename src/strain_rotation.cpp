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

#include"strain.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"fieldint.h"

double strain::qij(lexer *p, fdm *a, int ii, int jj)
{
	double q=0.0;

    if((ii==1 && jj==1) || (ii==2 && jj==2) || (ii==3 && jj==3))
        q = 0.0;

    if(ii==1 && jj==2)
        q = pudy(p,a) - pvdx(p,a);

    if(ii==2 && jj==1)
        q = -pudy(p,a) + pvdx(p,a);

    if(ii==1 && jj==3)
        q = pudz(p,a) - pwdx(p,a);

    if(ii==3 && jj==1)
        q = -pudz(p,a) + pwdx(p,a);

    if(ii==2 && jj==3)
        q = pvdz(p,a) - pwdy(p,a);

    if(ii==3 && jj==2)
        q = -pvdz(p,a) + pwdy(p,a);

	return q;
}

double strain::Qij2(lexer *p, fdm *a)
{    
    skewSymmetricStrainRateTensor(p,a->u,a->v,a->w);

    double r = sqrt(r12*r12 + r13*r13 + r23*r23);
    
    r=r*r;

	return r;
}

// T 41 1: stabilization of the two-equation models under waves (Larsen & Fuhrman 2018, J. Fluid Mech. 853). In the nearly
// irrotational flow under waves that do not break the models are unstable: k and the eddy viscosity grow without bound,
// as the production follows the strain and there is no rotation. The eddy viscosity gets the upper bound
//   k-omega:    nu_t <= k/omega      cmu alpha/(lambda2 beta) Omega^2/S^2
//   k-epsilon:  nu_t <= cmu k^2/eps  c1/(lambda2 c2)          Omega^2/S^2
// with S^2 = 2 Sij Sij, Omega^2 = 2 Omegaij Omegaij and lambda2 = T 42: k decays where Omega^2/S^2 < lambda2. In a shear flow
// Omega^2 = S^2 and the bound is 13 (k-omega) and 15 times the value of the model: no effect. The production of omega
// and epsilon keeps the unbounded value (epssource), which makes k decay.
// Returns the factor of k/omega, cmu k^2/eps; coeff: cmu alpha/beta, c1/c2. Water at rest: no bound.
double strain::stab_ratio(lexer *p, fdm *a, double coeff)
{
    const double S2 = Sij2(p,a);

    if(S2<=1.0e-20)
    return 1.0e20;

    return coeff*Qij2(p,a)/(p->T42*S2);
}

double strain::rotationterm(lexer *p, field &u, field &v, field &w)
{    
    skewSymmetricStrainRateTensor(p,u,v,w);

    double r = sqrt(r12*r12 + r13*r13 + r23*r23);

	return r;
}

void strain::skewSymmetricStrainRateTensor(lexer *p, field &u, field &v, field &w)
{
    if(p->j_dir==1)
    {
        r11 = 0.0;
        r22 = 0.0;
        r33 = 0.0;
        r12 = (pudy(p,u) - pvdx(p,v));
        r13 = (pudz(p,u) - pwdx(p,w));
        r23 = (pvdz(p,v) - pwdy(p,w));
    }
    
    if(p->j_dir==0)
    {
        r11 = 0.0;
        r22 = 0.0;
        r33 = 0.0;
        r12 = 0.0;
        r13 = (pudz(p,u) - pwdx(p,w)); 
        r23 = 0.0;
    }
}

