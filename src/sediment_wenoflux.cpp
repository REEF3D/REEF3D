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

#include"sediment_wenoflux.h"
#include"lexer.h"
#include"slice.h"
#include"vec.h"
#include"fnpf_discrete_weights.h"

sediment_wenoflux::sediment_wenoflux(lexer* p) :  weno_nug_func(p)
{
    p->Darray(ckz,p->knoz+1+4*marge,5);
    
    fnpf_discrete_weights dw(p);

    dw.ck_weights(p, ckz, p->ZN, p->knoz+1, 1, 4, 6);
    
    uf=vf=0;
}

sediment_wenoflux::~sediment_wenoflux()
{
}

double sediment_wenoflux::sx(lexer *p, slice &f, double ivel1, double ivel2)
{
    // every interior face uses the WENO face value, from both sides, so the face flux is unique
    // (conservative); only the domain boundary faces use the first-order upwind value.
    // (The boundary cells used to switch both faces to FOU and average the face directions,
    // so the face between the first two cells had two different fluxes.)
    grad=0.0;
    
    // face i-1/2
    if(i+p->origin_i==0)
    fu1 = upwind(p,f(i-1,j),f(i,j),ivel1);
    
    if(i+p->origin_i>0)
    {
    i-=1;
    fu1 = face_x(p,f,ivel1);
    i+=1;
    }
    
    // face i+1/2
    if(i+p->origin_i>=p->gknox-1)
    fu2 = upwind(p,f(i,j),f(i+1,j),ivel2);
    
    if(i+p->origin_i<p->gknox-1)
    fu2 = face_x(p,f,ivel2);
    
    grad = (fu2-fu1)/p->DXN[IP];
        
    return grad;
}

double sediment_wenoflux::sy(lexer *p, slice &f, double jvel1, double jvel2)
{
    grad=0.0;
    
    // face j-1/2
    if(j+p->origin_j==0)
    fv1 = upwind(p,f(i,j-1),f(i,j),jvel1);
    
    if(j+p->origin_j>0)
    {
    j-=1;
    fv1 = face_y(p,f,jvel1);
    j+=1;
    }
    
    // face j+1/2
    if(j+p->origin_j>=p->gknoy-1)
    fv2 = upwind(p,f(i,j),f(i,j+1),jvel2);
    
    if(j+p->origin_j<p->gknoy-1)
    fv2 = face_y(p,f,jvel2);

    grad = (fv2-fv1)/p->DYN[JP];
        
    return grad;  
}

// the flux through a face between the values fl and fr of its two cells or their reconstructions, advec: the transport
// direction of the face (0: closed)
//   S 31 1: the upwind value of qb times the direction
//   S 31 2: f is the flux component of the cells; flux splitting max(f_left,0) + min(f_right,0) as sediment_fou: the upwind
//           side by the sign of the face velocity gave the flux of the one or the other cell at symmetry lines and
//           stagnation points, where that velocity is round-off (symmetric beds became asymmetric)
//   S 31 3: the upwind value of qb
double sediment_wenoflux::upwind(lexer *p, double fl, double fr, double advec)
{
    if(advec==0.0)
    return 0.0;

    if(p->S31==2)
    return MAX(fl,0.0) + MIN(fr,0.0);

    return (advec>=0.0 ? fl : fr)*(p->S31==1 ? advec : 1.0);
}

// a reconstruction at the face, bounded by 0 and twice the value of the cell it belongs to: a cell without bed load
// (not active, below the threshold of motion) sends none through its faces, next to a front the reconstruction did
double sediment_wenoflux::bound(double rec, double fc)
{
    return fc>=0.0 ? MAX(0.0,MIN(rec,2.0*fc)) : MIN(0.0,MAX(rec,2.0*fc));
}

// face i+1/2, j+1/2
double sediment_wenoflux::face_x(lexer *p, slice &f, double advec)
{
    if(advec==0.0)
    return 0.0;

    double fl=0.0, fr=0.0;

    if(p->S31==2 || advec>0.0)
    fl = bound(ffx(p,f,1.0),f(i,j));

    if(p->S31==2 || advec<0.0)
    fr = bound(ffx(p,f,-1.0),f(i+1,j));

    return upwind(p,fl,fr,advec);
}

double sediment_wenoflux::face_y(lexer *p, slice &f, double advec)
{
    if(advec==0.0)
    return 0.0;

    double fl=0.0, fr=0.0;

    if(p->S31==2 || advec>0.0)
    fl = bound(ffy(p,f,1.0),f(i,j));

    if(p->S31==2 || advec<0.0)
    fr = bound(ffy(p,f,-1.0),f(i,j+1));

    return upwind(p,fl,fr,advec);
}

double sediment_wenoflux::ffx(lexer *p, slice &f, double advec)
{
    grad = 0.0;

	if(advec>=0.0)
	{
	iqmin(p,f);
	is_min_x();
	weight_min_x();
    
	grad = w1x*(q4 + qfx[IP][uf][0][0]*(q3-q4) - qfx[IP][uf][0][1]*(q5-q4))
    
         + w2x*(q3 + qfx[IP][uf][1][0]*(q4-q3) - qfx[IP][uf][1][1]*(q2-q3))
          
         + w3x*(q2 + qfx[IP][uf][2][0]*(q1-q2) + qfx[IP][uf][2][1]*(q3-q2));
	}

	if(advec<0.0)
	{
	iqmax(p,f);
	is_max_x();
	weight_max_x();
    
    
    
	grad = w1x*(q4 + qfx[IP][uf][3][0]*(q3-q4) + qfx[IP][uf][3][1]*(q5-q4))
    
         + w2x*(q3 + qfx[IP][uf][4][0]*(q2-q3) - qfx[IP][uf][4][1]*(q4-q3))
          
         + w3x*(q2 + qfx[IP][uf][5][0]*(q3-q2) - qfx[IP][uf][5][1]*(q1-q2));
	}
    
	return grad;
}

double sediment_wenoflux::ffy(lexer *p, slice &f, double advec)
{
    grad = 0.0;

	if(advec>=0.0)
	{
	jqmin(p,f);
	is_min_y();
	weight_min_y();
	
	grad = w1y*(q4 + qfy[JP][vf][0][0]*(q3-q4) - qfy[JP][vf][0][1]*(q5-q4))
    
         + w2y*(q3 + qfy[JP][vf][1][0]*(q4-q3) - qfy[JP][vf][1][1]*(q2-q3))
          
         + w3y*(q2 + qfy[JP][vf][2][0]*(q1-q2) + qfy[JP][vf][2][1]*(q3-q2));
	}

	if(advec<0.0)
	{
	jqmax(p,f);
	is_max_y();
	weight_max_y();
	
	grad = w1y*(q4 + qfy[JP][vf][3][0]*(q3-q4) + qfy[JP][vf][3][1]*(q5-q4))
    
         + w2y*(q3 + qfy[JP][vf][4][0]*(q2-q3) - qfy[JP][vf][4][1]*(q4-q3))
          
         + w3y*(q2 + qfy[JP][vf][5][0]*(q3-q2) - qfy[JP][vf][5][1]*(q1-q2));
	}
	
	return grad;
}

void sediment_wenoflux::iqmin(lexer *p, slice &f)
{	
	q1 = f(i-2,j);
	q2 = f(i-1,j);
	q3 = f(i,j);
	q4 = f(i+1,j);
	q5 = f(i+2,j);
}

void sediment_wenoflux::jqmin(lexer *p, slice &f)
{
	q1 = f(i,j-2);
	q2 = f(i,j-1);
	q3 = f(i,j);
	q4 = f(i,j+1);
	q5 = f(i,j+2);
}

void sediment_wenoflux::iqmax(lexer *p, slice &f)
{
    q1 = f(i-1,j);
	q2 = f(i,j);
	q3 = f(i+1,j);
	q4 = f(i+2,j);
	q5 = f(i+3,j);
}

void sediment_wenoflux::jqmax(lexer *p, slice &f)
{
	q1 = f(i,j-1);
	q2 = f(i,j);
	q3 = f(i,j+1);
	q4 = f(i,j+2);
	q5 = f(i,j+3);
}

