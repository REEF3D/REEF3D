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

#include"control.h"

void control::ctrlsend()
{
    int n;
    int ii,dd;

    ii=dd=0;

    for(n=0;n<ctrlsize;++n)
    {
        ictrl[n]=0;
        dctrl[n]=0.0;
    }

    ictrl[ii] = A10;
    ii++;
    ictrl[ii] = A209;
    ii++;
    ictrl[ii] = A210;
    ii++;
    ictrl[ii] = A211;
    ii++;
    ictrl[ii] = A212;
    ii++;
    ictrl[ii] = A213;
    ii++;
    ictrl[ii] = A214;
    ii++;
    ictrl[ii] = A225;
    ii++;
    ictrl[ii] = A217;
    ii++;
    ictrl[ii] = A218;
    ii++;
    ictrl[ii] = A219;
    ii++;
    ictrl[ii] = A220;
    ii++;
    ictrl[ii] = A221;
    ii++;
    dctrl[dd] = A222;
    dd++;
    dctrl[dd] = A224;
    dd++;
    ictrl[ii] = A240;
    ii++;
    ictrl[ii] = A242;
    ii++;
    ictrl[ii] = A243;
    ii++;
    dctrl[dd] = A244;
    dd++;
    ictrl[ii] = A246;
    ii++;
    dctrl[dd] = A247;
    dd++;
    ictrl[ii] = A248;
    ii++;
    dctrl[dd] = A249;
    dd++;
    dctrl[dd] = A250;
    dd++;
    ictrl[ii] = A226;
    ii++;
    dctrl[dd] = A227;
    dd++;
    dctrl[dd] = A228;
    dd++;
    ictrl[ii] = A229;
    ii++;
    ictrl[ii] = A233;
    ii++;
    ictrl[ii] = A234;
    ii++;
    dctrl[dd] = A231;
    dd++;
    dctrl[dd] = A232;
    dd++;
    dctrl[dd] = A235;
    dd++;
    ictrl[ii] = A236;
    ii++;
    ictrl[ii] = A237;
    ii++;
    ictrl[ii] = A238;
    ii++;
    ictrl[ii] = A239;
    ii++;
    ictrl[ii] = A245;
    ii++;
    ictrl[ii] = A251;
    ii++;
    dctrl[dd] = A251_val;
    dd++;
    ictrl[ii] = A260;
    ii++;
    dctrl[dd] = A261;
    dd++;
    dctrl[dd] = A262;
    dd++;
    dctrl[dd] = A263;
    dd++;
    dctrl[dd] = A264;
    dd++;
    ictrl[ii] = G1;
    ii++;
    ictrl[ii] = G2;
    ii++;
    ictrl[ii] = G3;
    ii++;
    dctrl[dd] = G20;
    dd++;
    dctrl[dd] = G61;
    dd++;
    ictrl[ii] = G4;
    ii++;
    ictrl[ii] = G10;
    ii++;
    ictrl[ii] = G11;
    ii++;
    ictrl[ii] = G15;
    ii++;
    ictrl[ii] = G16;
    ii++;
    ictrl[ii] = G12;
    ii++;
    dctrl[dd] = G12_r;
    dd++;
    dctrl[dd] = G13_L;
    dd++;
    dctrl[dd] = G13_a;
    dd++;
    ictrl[ii] = G5;
    ii++;
    ictrl[ii] = G6;
    ii++;
    dctrl[dd] = G21;
    dd++;
    ictrl[ii] = G30;
    ii++;
    ictrl[ii] = G22;
    ii++;
    ictrl[ii] = G23;
    ii++;
    dctrl[dd] = G24;
    dd++;
    ictrl[ii] = G25;
    ii++;
    ictrl[ii] = G29;
    ii++;
    dctrl[dd] = G26;
    dd++;
    dctrl[dd] = G27;
    dd++;
    dctrl[dd] = G41;
    dd++;
    dctrl[dd] = G42;
    dd++;
    dctrl[dd] = G44;
    dd++;
    dctrl[dd] = G46;
    dd++;
    ictrl[ii] = G47;
    ii++;
    ictrl[ii] = G48;
    ii++;
    ictrl[ii] = G40;
    ii++;
    ictrl[ii] = G43;
    ii++;
    ictrl[ii] = G45;
    ii++;
    ictrl[ii] = G50;
    ii++;
    ictrl[ii] = G31;
    ii++;
    ictrl[ii] = G51;
    ii++;
    ictrl[ii] = G52;
    ii++;
    ictrl[ii] = G55;
    ii++;
    ictrl[ii] = G57;
    ii++;
    ictrl[ii] = G58;
    ii++;
    ictrl[ii] = G56;
    ii++;
    dctrl[dd] = G56_a;
    dd++;
    dctrl[dd] = G56_z;
    dd++;
    ictrl[ii] = G53;
    ii++;
    ictrl[ii] = G54;
    ii++;
    ictrl[ii] = G7;
    ii++;
    ictrl[ii] = G8;
    ii++;
    ictrl[ii] = G9;
    ii++;
    ictrl[ii] = G17;
    ii++;
    ictrl[ii] = G18;
    ii++;
    ictrl[ii] = G19;
    ii++;
    ictrl[ii] = G14;
    ii++;
    ictrl[ii] = G60;
    ii++;

    dctrl[dd] = A305;
    dd++;
    dctrl[dd] = A301_1;
    dd++;
    dctrl[dd] = A301_2;
    dd++;
    ictrl[ii] = A302;
    ii++;
    dctrl[dd] = A303;
    dd++;
    dctrl[dd] = A333;
    dd++;
    dctrl[dd] = A379_1;
    dd++;
    dctrl[dd] = A379_2;
    dd++;
    dctrl[dd] = A405;
    dd++;
    dctrl[dd] = A404;
    dd++;
    dctrl[dd] = A407;
    dd++;
    dctrl[dd] = A408;
    dd++;
    dctrl[dd] = A409;
    dd++;
    dctrl[dd] = A411;
    dd++;
    dctrl[dd] = A304;
    dd++;
    ictrl[ii] = A306;
    ii++;
    dctrl[dd] = A307;
    dd++;
    dctrl[dd] = A308;
    dd++;
    ictrl[ii] = A309;
    ii++;
    ictrl[ii] = A310;
    ii++;
    ictrl[ii] = A311;
    ii++;
    ictrl[ii] = A312;
    ii++;
    ictrl[ii] = A313;
    ii++;
    ictrl[ii] = A314;
    ii++;
    ictrl[ii] = A316;
    ii++;
    ictrl[ii] = A318;
    ii++;
    dctrl[dd] = A319;
    dd++;
    ictrl[ii] = A320;
    ii++;
    ictrl[ii] = A324;
    ii++;
    dctrl[dd] = A325;
    dd++;
    dctrl[dd] = A430;
    dd++;
    ictrl[ii] = A321;
    ii++;
    ictrl[ii] = A328;
    ii++;
    ictrl[ii] = A329;
    ii++;
    ictrl[ii] = A330;
    ii++;
    dctrl[dd] = A331;
    dd++;
    ictrl[ii] = A332;
    ii++;
    ictrl[ii] = A334;
    ii++;
    dctrl[dd] = A335;
    dd++;
    ictrl[ii] = A336;
    ii++;
    dctrl[dd] = A326;
    dd++;
    ictrl[ii] = A337;
    ii++;
    ictrl[ii] = A338;
    ii++;
    ictrl[ii] = A339;
    ii++;
    ictrl[ii] = A358;
    ii++;
    dctrl[dd] = A341;
    dd++;
    dctrl[dd] = A342;
    dd++;
    ictrl[ii] = A343;
    ii++;
    dctrl[dd] = A344;
    dd++;
    dctrl[dd] = A346;
    dd++;
    ictrl[ii] = A347;
    ii++;
    ictrl[ii] = A348;
    ii++;
    dctrl[dd] = A349;
    dd++;
    ictrl[ii] = A350;
    ii++;
    ictrl[ii] = A351;
    ii++;
    ictrl[ii] = A352;
    ii++;
    dctrl[dd] = A354;
    dd++;
    dctrl[dd] = A355;
    dd++;
    dctrl[dd] = A356;
    dd++;
    ictrl[ii] = A357;
    ii++;
    ictrl[ii] = A361;
    ii++;
    ictrl[ii] = A362;
    ii++;
    dctrl[dd] = A365;
    dd++;
    dctrl[dd] = A366;
    dd++;
    dctrl[dd] = A359;
    dd++;
    dctrl[dd] = A360;
    dd++;
    dctrl[dd] = A364;
    dd++;
    dctrl[dd] = A369;
    dd++;
    ictrl[ii] = A367;
    ii++;
    ictrl[ii] = A370;
    ii++;
    dctrl[dd] = A371_u;
    dd++;
    dctrl[dd] = A371_dir;
    dd++;
    ictrl[ii] = A372;
    ii++;
    dctrl[dd] = A372_xs;
    dd++;
    dctrl[dd] = A372_xe;
    dd++;
    dctrl[dd] = A372_ys;
    dd++;
    dctrl[dd] = A372_ye;
    dd++;
    ictrl[ii] = A373;
    ii++;
    ictrl[ii] = A374;
    ii++;
    dctrl[dd] = A375;
    dd++;
    dctrl[dd] = A376_s;
    dd++;
    dctrl[dd] = A376_sc;
    dd++;
    dctrl[dd] = A376_c;
    dd++;
    dctrl[dd] = A377;
    dd++;
    ictrl[ii] = A378;
    ii++;
    ictrl[ii] = A380;
    ii++;
    dctrl[dd] = A381;
    dd++;
    dctrl[dd] = A382;
    dd++;
    dctrl[dd] = A383;
    dd++;
    dctrl[dd] = A384_mu;
    dd++;
    dctrl[dd] = A384_e;
    dd++;
    ictrl[ii] = A385;
    ii++;
    ictrl[ii] = A386;
    ii++;
    dctrl[dd] = A387;
    dd++;
    ictrl[ii] = A388;
    ii++;
    dctrl[dd] = A389;
    dd++;
    ictrl[ii] = A390;
    ii++;
    dctrl[dd] = A391;
    dd++;
    dctrl[dd] = A392_K;
    dd++;
    dctrl[dd] = A392_C;
    dd++;
    dctrl[dd] = A393;
    dd++;
    ictrl[ii] = A394;
    ii++;
    ictrl[ii] = A395_dir;
    ii++;
    ictrl[ii] = A395_off;
    ii++;
    dctrl[dd] = A396;
    dd++;
    dctrl[dd] = A397_E;
    dd++;
    dctrl[dd] = A397_nu;
    dd++;
    dctrl[dd] = A398;
    dd++;
    dctrl[dd] = A399_m;
    dd++;
    dctrl[dd] = A399_A;
    dd++;
    ictrl[ii] = A399_seed;
    ii++;
    ictrl[ii] = A406;
    ii++;
    ictrl[ii] = A412;
    ii++;
    ictrl[ii] = A414;
    ii++;
    ictrl[ii] = A400;
    ii++;
    ictrl[ii] = A401;
    ii++;
    dctrl[dd] = A402_L;
    dd++;
    dctrl[dd] = A402_C;
    dd++;
    dctrl[dd] = A402_T;
    dd++;
    dctrl[dd] = A403;
    dd++;
    dctrl[dd] = A413;
    dd++;
    dctrl[dd] = A415;
    dd++;
    dctrl[dd] = A416;
    dd++;
    dctrl[dd] = A417;
    dd++;
    dctrl[dd] = A418_Hs;
    dd++;
    dctrl[dd] = A418_Tp;
    dd++;

    ictrl[ii] = A450;
    ii++;
    dctrl[dd] = A451;
    dd++;
    dctrl[dd] = A452;
    dd++;
    ictrl[ii] = A453;
    ii++;
    ictrl[ii] = A454;
    ii++;
    ictrl[ii] = A455;
    ii++;
    ictrl[ii] = A456;
    ii++;
    dctrl[dd] = A457;
    dd++;
    dctrl[dd] = A458;
    dd++;
    dctrl[dd] = A459;
    dd++;
    ictrl[ii] = A460;
    ii++;
    ictrl[ii] = A461;
    ii++;
    dctrl[dd] = A462;
    dd++;
    ictrl[ii] = A463;
    ii++;
    dctrl[dd] = A464;
    dd++;
    ictrl[ii] = A465;
    ii++;
    ictrl[ii] = A466;
    ii++;
    dctrl[dd] = A467;
    dd++;
    dctrl[dd] = A468;
    dd++;
    dctrl[dd] = A469;
    dd++;
    ictrl[ii] = A470;
    ii++;

    ictrl[ii] = A509;
    ii++;
    ictrl[ii] = A510;
    ii++;
    ictrl[ii] = A511;
    ii++;
    ictrl[ii] = A512;
    ii++;
    ictrl[ii] = A513;
    ii++;
    ictrl[ii] = A514;
    ii++;
    ictrl[ii] = A515;
    ii++;
    ictrl[ii] = A516;
    ii++;
    ictrl[ii] = A517;
    ii++;
    ictrl[ii] = A518;
    ii++;
    ictrl[ii] = A519;
    ii++;
    ictrl[ii] = A520;
    ii++;
    ictrl[ii] = A521;
    ii++;
    ictrl[ii] = A524;
    ii++;
    dctrl[dd] = A526;
    dd++;
    ictrl[ii] = A527;
    ii++;
    ictrl[ii] = A529;
    ii++;
    ictrl[ii] = A530;
    ii++;
    dctrl[dd] = A528;
    dd++;
    dctrl[dd] = A531;
    dd++;
    ictrl[ii] = A532;
    ii++;
    ictrl[ii] = A533;
    ii++;
    ictrl[ii] = A534;
    ii++;
    dctrl[dd] = A535;
    dd++;
    dctrl[dd] = A536;
    dd++;
    ictrl[ii] = A537;
    ii++;
    dctrl[dd] = A538;
    dd++;
    dctrl[dd] = A506;
    dd++;
    ictrl[ii] = A539;
    ii++;
    ictrl[ii] = A540;
    ii++;
    ictrl[ii] = A507;
    ii++;
    ictrl[ii] = A508;
    ii++;
    ictrl[ii] = A505;
    ii++;
    dctrl[dd] = A544;
    dd++;
    dctrl[dd] = A546;
    dd++;
    dctrl[dd] = A547_c;
    dd++;
    dctrl[dd] = A547_nu0;
    dd++;
    ictrl[ii] = A548;
    ii++;
    ictrl[ii] = A600;
    ii++;
    ictrl[ii] = A602;
    ii++;
    ictrl[ii] = A603;
    ii++;
    ictrl[ii] = A609;
    ii++;
    ictrl[ii] = A610;
    ii++;
    ictrl[ii] = A630;
    ii++;
    ictrl[ii] = A611;
    ii++;
    ictrl[ii] = A612;
    ii++;
    ictrl[ii] = A620;
    ii++;
    ictrl[ii] = A622;
    ii++;
    ictrl[ii] = A613;
    ii++;
    ictrl[ii] = A614;
    ii++;
    ictrl[ii] = A623;
    ii++;
    ictrl[ii] = A549;
    ii++;
    dctrl[dd] = A624;
    dd++;
    dctrl[dd] = A625_am;
    dd++;
    dctrl[dd] = A625_pm;
    dd++;
    dctrl[dd] = A625_ah;
    dd++;
    dctrl[dd] = A625_ph;
    dd++;
    dctrl[dd] = A626_kmin;
    dd++;
    dctrl[dd] = A626_clim;
    dd++;
    dctrl[dd] = A627_c;
    dd++;
    dctrl[dd] = A627_h;
    dd++;
    dctrl[dd] = A549_c;
    dd++;
    dctrl[dd] = A621_rho0;
    dd++;
    dctrl[dd] = A621_t0;
    dd++;
    dctrl[dd] = A621_s0;
    dd++;
    dctrl[dd] = A621_alpha;
    dd++;
    dctrl[dd] = A621_beta;
    dd++;
    dctrl[dd] = A614_a;
    dd++;
    dctrl[dd] = A614_l;
    dd++;
    dctrl[dd] = A614_x0;
    dd++;
    dctrl[dd] = A615;
    dd++;
    dctrl[dd] = A601_s;
    dd++;
    dctrl[dd] = A601_t;
    dd++;
    dctrl[dd] = A602_x1;
    dd++;
    dctrl[dd] = A602_y1;
    dd++;
    dctrl[dd] = A602_c1;
    dd++;
    dctrl[dd] = A602_x2;
    dd++;
    dctrl[dd] = A602_y2;
    dd++;
    dctrl[dd] = A602_c2;
    dd++;
    dctrl[dd] = A603_x1;
    dd++;
    dctrl[dd] = A603_y1;
    dd++;
    dctrl[dd] = A603_c1;
    dd++;
    dctrl[dd] = A603_x2;
    dd++;
    dctrl[dd] = A603_y2;
    dd++;
    dctrl[dd] = A603_c2;
    dd++;
    dctrl[dd] = A604;
    dd++;
    dctrl[dd] = A605_sig;
    dd++;
    dctrl[dd] = A605_k0;
    dd++;
    dctrl[dd] = A606_s;
    dd++;
    dctrl[dd] = A606_t;
    dd++;
    dctrl[dd] = A607_s;
    dd++;
    dctrl[dd] = A607_t;
    dd++;
    dctrl[dd] = A608;
    dd++;
    dctrl[dd] = A545;
    dd++;
    dctrl[dd] = A541;
    dd++;
    dctrl[dd] = A542;
    dd++;
    dctrl[dd] = A543;
    dd++;
    ictrl[ii] = A550;
    ii++;
    ictrl[ii] = A551;
    ii++;
    ictrl[ii] = A552;
    ii++;
    dctrl[dd] = A553;
    dd++;
    dctrl[dd] = A554;
    dd++;
    dctrl[dd] = A555;
    dd++;
    dctrl[dd] = A556;
    dd++;
    dctrl[dd] = A557;
    dd++;
    dctrl[dd] = A558;
    dd++;
    dctrl[dd] = A501;
    dd++;
    dctrl[dd] = A502;
    dd++;
    dctrl[dd] = A503;
    dd++;
    dctrl[dd] = A504;
    dd++;
    ictrl[ii] = A560;
    ii++;
    ictrl[ii] = A564;
    ii++;
    ictrl[ii] = A565;
    ii++;
    ictrl[ii] = A566;
    ii++;
    ictrl[ii] = A567;
    ii++;
    dctrl[dd] = A568;
    dd++;
    ictrl[ii] = A561;
    ii++;
    dctrl[dd] = A562_cs;
    dd++;
    dctrl[dd] = A562_nub;
    dd++;
    dctrl[dd] = A563;
    dd++;
    ictrl[ii] = A559;
    ii++;
    ictrl[ii] = A570;
    ii++;
    dctrl[dd] = A571_u;
    dd++;
    dctrl[dd] = A571_dir;
    dd++;
    ictrl[ii] = A572;
    ii++;
    dctrl[dd] = A572_xs;
    dd++;
    dctrl[dd] = A572_xe;
    dd++;
    dctrl[dd] = A572_ys;
    dd++;
    dctrl[dd] = A572_ye;
    dd++;
    ictrl[ii] = A573;
    ii++;
    ictrl[ii] = A574;
    ii++;
    dctrl[dd] = A575;
    dd++;
    dctrl[dd] = A576_s;
    dd++;
    dctrl[dd] = A576_sc;
    dd++;
    dctrl[dd] = A576_c;
    dd++;
    dctrl[dd] = A577;
    dd++;
    ictrl[ii] = A578;
    ii++;
    dctrl[dd] = A579;
    dd++;
    ictrl[ii] = A582;
    ii++;
    dctrl[dd] = A595;
    dd++;
    dctrl[dd] = A596;
    dd++;
    dctrl[dd] = A597;
    dd++;
    dctrl[dd] = A598;
    dd++;
    ictrl[ii] = A580;
    ii++;
    ictrl[ii] = A581;
    ii++;
    ictrl[ii] = A583;
    ii++;
    ictrl[ii] = A584;
    ii++;
    ictrl[ii] = A585;
    ii++;
    ictrl[ii] = A586;
    ii++;
    ictrl[ii] = A587;
    ii++;
    ictrl[ii] = A588;
    ii++;
    ictrl[ii] = A589;
    ii++;
    ictrl[ii] = A590;
    ii++;
    ictrl[ii] = A591;
    ii++;
    dctrl[dd] = A591_x;
    dd++;
    dctrl[dd] = A591_y;
    dd++;
    dctrl[dd] = A591_z;
    dd++;
    ictrl[ii] = A592;
    ii++;
    dctrl[dd] = A592_dx;
    dd++;
    dctrl[dd] = A592_dy;
    dd++;
    dctrl[dd] = A592_dz;
    dd++;
    ictrl[ii] = A593;
    ii++;
    dctrl[dd] = A593_x;
    dd++;
    dctrl[dd] = A593_y;
    dd++;
    dctrl[dd] = A593_z;
    dd++;
    dctrl[dd] = A593_phi;
    dd++;
    dctrl[dd] = A593_theta;
    dd++;
    dctrl[dd] = A593_psi;
    dd++;
    ictrl[ii] = A599;
    ii++;
    ictrl[ii] = A700;
    ii++;
    ictrl[ii] = A701;
    ii++;
    dctrl[dd] = A702_fmin;
    dd++;
    dctrl[dd] = A702_fmax;
    dd++;
    ictrl[ii] = A703;
    ii++;
    ictrl[ii] = A784;
    ii++;
    ictrl[ii] = A704;
    ii++;
    dctrl[dd] = A705;
    dd++;
    dctrl[dd] = A706;
    dd++;
    ictrl[ii] = A707;
    ii++;
    dctrl[dd] = A708;
    dd++;
    ictrl[ii] = A710;
    ii++;
    ictrl[ii] = A711;
    ii++;
    ictrl[ii] = A712_xm;
    ii++;
    ictrl[ii] = A712_xp;
    ii++;
    ictrl[ii] = A712_ym;
    ii++;
    ictrl[ii] = A712_yp;
    ii++;
    ictrl[ii] = A713;
    ii++;
    ictrl[ii] = A714;
    ii++;
    ictrl[ii] = A720;
    ii++;
    dctrl[dd] = A721_us;
    dd++;
    dctrl[dd] = A721_ue;
    dd++;
    dctrl[dd] = A721_xs;
    dd++;
    dctrl[dd] = A721_xe;
    dd++;
    dctrl[dd] = A727_x0;
    dd++;
    dctrl[dd] = A727_x1;
    dd++;
    dctrl[dd] = A727_y0;
    dd++;
    dctrl[dd] = A727_y1;
    dd++;
    dctrl[dd] = A777;
    dd++;
    dctrl[dd] = A779;
    dd++;
    dctrl[dd] = A782;
    dd++;
    ictrl[ii] = A730;
    ii++;
    ictrl[ii] = A729;
    ii++;
    ictrl[ii] = A728;
    ii++;
    ictrl[ii] = A785;
    ii++;
    dctrl[dd] = A786;
    dd++;
    dctrl[dd] = A731_u10;
    dd++;
    dctrl[dd] = A731_dir;
    dd++;
    ictrl[ii] = A732;
    ii++;
    ictrl[ii] = A733;
    ii++;
    dctrl[dd] = A734;
    dd++;
    dctrl[dd] = A735;
    dd++;
    ictrl[ii] = A740;
    ii++;
    dctrl[dd] = A741_alpha;
    dd++;
    dctrl[dd] = A741_gamma;
    dd++;
    ictrl[ii] = A742;
    ii++;
    dctrl[dd] = A743;
    dd++;
    ictrl[ii] = A744;
    ii++;
    dctrl[dd] = A745;
    dd++;
    dctrl[dd] = A736_cutfr;
    dd++;
    dctrl[dd] = A736_urcrit;
    dd++;
    dctrl[dd] = A736_urslim;
    dd++;
    ictrl[ii] = A737;
    ii++;
    ictrl[ii] = A750;
    ii++;
    ictrl[ii] = A751;
    ii++;
    dctrl[dd] = A752;
    dd++;
    ictrl[ii] = A753;
    ii++;
    ictrl[ii] = A760;
    ii++;
    dctrl[dd] = A761;
    dd++;
    dctrl[dd] = A746;
    dd++;
    dctrl[dd] = A747;
    dd++;
    ictrl[ii] = A748;
    ii++;
    dctrl[dd] = A749;
    dd++;
    ictrl[ii] = A770;
    ii++;
    dctrl[dd] = A771;
    dd++;
    dctrl[dd] = A772;
    dd++;
    ictrl[ii] = A773;
    ii++;
    ictrl[ii] = A774;
    ii++;
    ictrl[ii] = A775;
    ii++;
    dctrl[dd] = A780;
    dd++;
    ictrl[ii] = A790;
    ii++;
    dctrl[dd] = A709;
    dd++;
    dctrl[dd] = A791;
    dd++;
    ictrl[ii] = A792;
    ii++;
    dctrl[dd] = A793;
    dd++;
    ictrl[ii] = A794;
    ii++;
    dctrl[dd] = A795;
    dd++;
    ictrl[ii] = A796;
    ii++;
    ictrl[ii] = A797;
    ii++;
    ictrl[ii] = A738;
    ii++;
    ictrl[ii] = A718;
    ii++;
    ictrl[ii] = A719;
    ii++;
    ictrl[ii] = A722;
    ii++;
    dctrl[dd] = A723_kr;
    dd++;
    dctrl[dd] = A723_pown;
    dd++;
    ictrl[ii] = A724;
    ii++;
    ictrl[ii] = A725;
    ii++;
    ictrl[ii] = A726;
    ii++;
    ictrl[ii] = A754;
    ii++;
    dctrl[dd] = A755_h;
    dd++;
    dctrl[dd] = A755_d;
    dd++;
    dctrl[dd] = A755_n;
    dd++;
    dctrl[dd] = A755_cd;
    dd++;
    ictrl[ii] = A756;
    ii++;
    dctrl[dd] = A715_th1;
    dd++;
    dctrl[dd] = A715_th2;
    dd++;
    ictrl[ii] = A715_k;
    ii++;
    dctrl[dd] = A739;
    dd++;
    ictrl[ii] = A798;
    ii++;
    ictrl[ii] = A799;
    ii++;
    ictrl[ii] = A781;
    ii++;
    ictrl[ii] = A783;
    ii++;
    ictrl[ii] = A767;
    ii++;
    ictrl[ii] = A769;
    ii++;
    ictrl[ii] = A776;
    ii++;
    ictrl[ii] = A778;
    ii++;
    ictrl[ii] = A758_m;
    ii++;
    ictrl[ii] = A758_n;
    ii++;
    ictrl[ii] = A762;
    ii++;
    dctrl[dd] = A757_br;
    dd++;
    dctrl[dd] = A757_cds2;
    dd++;
    dctrl[dd] = A716_m;
    dd++;
    dctrl[dd] = A716_w;
    dd++;
    ictrl[ii] = A717;
    ii++;
    dctrl[dd] = A717_th1;
    dd++;
    dctrl[dd] = A717_th2;
    dd++;
    dctrl[dd] = A763;
    dd++;
    dctrl[dd] = A764;
    dd++;
    ictrl[ii] = A765;
    ii++;
    ictrl[ii] = A766;
    ii++;
    ictrl[ii] = A768;
    ii++;
    ictrl[ii] = A787;
    ii++;
    dctrl[dd] = A788;
    dd++;
    dctrl[dd] = A789;
    dd++;

    ictrl[ii] = B10;
    ii++;
    ictrl[ii] = B11;
    ii++;
    ictrl[ii] = B20;
    ii++;
    ictrl[ii] = B21;
    ii++;
    ictrl[ii] = B22;
    ii++;
    ictrl[ii] = B23;
    ii++;
    dctrl[dd] = B29;
    dd++;
    ictrl[ii] = B30;
    ii++;
    dctrl[dd] = B31;
    dd++;
    ictrl[ii] = B32;
    ii++;
    dctrl[dd] = B32_x;
    dd++;
    dctrl[dd] = B32_y;
    dd++;
    dctrl[dd] = B32_z;
    dd++;
    ictrl[ii] = B33;
    ii++;
    dctrl[dd] = B50;
    dd++;
    dctrl[dd] = B51;
    dd++;
    dctrl[dd] = B52;
    dd++;
    dctrl[dd] = B53;
    dd++;
    dctrl[dd] = B54;
    dd++;
    dctrl[dd] = B55;
    dd++;
    dctrl[dd] = B56;
    dd++;
    dctrl[dd] = B57;
    dd++;
    ictrl[ii] = B58;
    ii++;
    ictrl[ii] = B60;
    ii++;
    ictrl[ii] = B61;
    ii++;
    ictrl[ii] = B62;
    ii++;
    ictrl[ii] = B71;
    ii++;
    ictrl[ii] = B75;
    ii++;
    ictrl[ii] = B76;
    ii++;
    ictrl[ii] = B77;
    ii++;
    ictrl[ii] = B81;
    ii++;
    dctrl[dd] = B81_1;
    dd++;
    dctrl[dd] = B81_2;
    dd++;
    dctrl[dd] = B81_3;
    dd++;
    ictrl[ii] = B82;
    ii++;
    dctrl[dd] = B83;
    dd++;
    ictrl[ii] = B84;
    ii++;
    ictrl[ii] = B85;
    ii++;
    ictrl[ii] = B86;
    ii++;
    ictrl[ii] = B87;
    ii++;
    dctrl[dd] = B87_1;
    dd++;
    dctrl[dd] = B87_2;
    dd++;
    dctrl[dd] = B88;
    dd++;
    ictrl[ii] = B89;
    ii++;
    ictrl[ii] = B90;
    ii++;
    ictrl[ii] = B91;
    ii++;
    dctrl[dd] = B91_1;
    dd++;
    dctrl[dd] = B91_2;
    dd++;
    ictrl[ii] = B92;
    ii++;
    ictrl[ii] = B93;
    ii++;
    dctrl[dd] = B93_1;
    dd++;
    dctrl[dd] = B93_2;
    dd++;
    ictrl[ii] = B94;
    ii++;
    dctrl[dd] = B94_wdt;
    dd++;
    dctrl[dd] = B95;
    dd++;
    dctrl[dd] = B96_1;
    dd++;
    dctrl[dd] = B96_2;
    dd++;
    ictrl[ii] = B97;
    ii++;
    ictrl[ii] = B98;
    ii++;
    ictrl[ii] = B99;
    ii++;
    ictrl[ii] = B100;
    ii++;
    ictrl[ii] = B101;
    ii++;
    dctrl[dd] = B102;
    dd++;
    ictrl[ii] = B105;
    ii++;
    dctrl[dd] = B105_1;
    dd++;
    dctrl[dd] = B105_2;
    dd++;
    dctrl[dd] = B105_3;
    dd++;
    ictrl[ii] = B106;
    ii++;
    ictrl[ii] = B107;
    ii++;
    ictrl[ii] = B500;
    ii++;
    ictrl[ii] = B501;
    ii++;
    ictrl[ii] = B502;
    ii++;
    ictrl[ii] = B504;
    ii++;
    ictrl[ii] = B520;
    ii++;
    ictrl[ii] = B521;
    ii++;
    ictrl[ii] = B524;
    ii++;
    ictrl[ii] = B510;
    ii++;
    ictrl[ii] = B511;
    ii++;
    ictrl[ii] = B514;
    ii++;
    ictrl[ii] = B515;
    ii++;
    ictrl[ii] = B523;
    ii++;
    ictrl[ii] = B505;
    ii++;
    ictrl[ii] = B513;
    ii++;
    ictrl[ii] = B525;
    ii++;
    ictrl[ii] = B522;
    ii++;
    ictrl[ii] = B530;
    ii++;
    ictrl[ii] = B530_N;
    ii++;
    ictrl[ii] = B529;
    ii++;
    dctrl[dd] = B526;
    dd++;
    dctrl[dd] = B527;
    dd++;
    dctrl[dd] = B528;
    dd++;
    dctrl[dd] = B534_d;
    dd++;
    dctrl[dd] = B534_dx;
    dd++;
    dctrl[dd] = B534_fl;
    dd++;
    dctrl[dd] = B534_fh;
    dd++;
    dctrl[dd] = B535_d;
    dd++;
    dctrl[dd] = B535_dx;
    dd++;
    dctrl[dd] = B535_fl;
    dd++;
    dctrl[dd] = B535_fh;
    dd++;
    ictrl[ii] = B536;
    ii++;
    dctrl[dd] = B538_fl;
    dd++;
    dctrl[dd] = B538_fh;
    dd++;
    dctrl[dd] = B538_tf;
    dd++;
    dctrl[dd] = B538_a;
    dd++;
    dctrl[dd] = B539_fl;
    dd++;
    dctrl[dd] = B539_fh;
    dd++;
    dctrl[dd] = B539_tf;
    dd++;
    dctrl[dd] = B539_a;
    dd++;
    ictrl[ii] = B531;
    ii++;
    ictrl[ii] = B537;
    ii++;
    ictrl[ii] = B532;
    ii++;
    ictrl[ii] = B533;
    ii++;
    ictrl[ii] = B110;
    ii++;
    dctrl[dd] = B110_zs;
    dd++;
    dctrl[dd] = B110_ze;
    dd++;
    ictrl[ii] = B108;
    ii++;
    dctrl[dd] = B111_zs;
    dd++;
    dctrl[dd] = B111_ze;
    dd++;
    dctrl[dd] = B112_zs;
    dd++;
    dctrl[dd] = B112_z2;
    dd++;
    dctrl[dd] = B112_ze;
    dd++;
    ictrl[ii] = B115;
    ii++;
    ictrl[ii] = B116;
    ii++;
    dctrl[dd] = B117;
    dd++;
    dctrl[dd] = B118;
    dd++;
    ictrl[ii] = B113;
    ii++;
    ictrl[ii] = B113_J;
    ii++;
    dctrl[dd] = B114_fmin;
    dd++;
    dctrl[dd] = B114_fmax;
    dd++;
    dctrl[dd] = B114_f2min;
    dd++;
    ictrl[ii] = B119;
    ii++;
    dctrl[dd] = B120;
    dd++;
    dctrl[dd] = B123;
    dd++;
    ictrl[ii] = B125;
    ii++;
    dctrl[dd] = B125_y;
    dd++;
    ictrl[ii] = B124;
    ii++;
    ictrl[ii] = B127;
    ii++;
    ictrl[ii] = B130;
    ii++;
    dctrl[dd] = B131;
    dd++;
    dctrl[dd] = B132_s;
    dd++;
    dctrl[dd] = B132_e;
    dd++;
    ictrl[ii] = B133;
    ii++;
    dctrl[dd] = B134;
    dd++;
    dctrl[dd] = B135;
    dd++;
    ictrl[ii] = B136;
    ii++;
    dctrl[dd] = B137;
    dd++;
    ictrl[ii] = B138;
    ii++;
    ictrl[ii] = B138_1;
    ii++;
    ictrl[ii] = B138_2;
    ii++;
    ictrl[ii] = B139;
    ii++;
    ictrl[ii] = B140;
    ii++;
    ictrl[ii] = B141;
    ii++;
    dctrl[dd] = B141_x;
    dd++;
    dctrl[dd] = B141_y;
    dd++;
    ictrl[ii] = B142;
    ii++;
    ictrl[ii] = B143;
    ii++;
    dctrl[dd] = B144;
    dd++;
    ictrl[ii] = B145;
    ii++;
    ictrl[ii] = B146;
    ii++;
    ictrl[ii] = B160;
    ii++;
    ictrl[ii] = B170;
    ii++;
    ictrl[ii] = B180;
    ii++;
    ictrl[ii] = B181;
    ii++;
    dctrl[dd] = B181_1;
    dd++;
    dctrl[dd] = B181_2;
    dd++;
    dctrl[dd] = B181_3;
    dd++;
    ictrl[ii] = B182;
    ii++;
    dctrl[dd] = B182_1;
    dd++;
    dctrl[dd] = B182_2;
    dd++;
    dctrl[dd] = B182_3;
    dd++;
    ictrl[ii] = B183;
    ii++;
    dctrl[dd] = B183_1;
    dd++;
    dctrl[dd] = B183_2;
    dd++;
    dctrl[dd] = B183_3;
    dd++;
    ictrl[ii] = B191;
    ii++;
    dctrl[dd] = B191_1;
    dd++;
    dctrl[dd] = B191_2;
    dd++;
    dctrl[dd] = B191_3;
    dd++;
    dctrl[dd] = B191_4;
    dd++;
    ictrl[ii] = B192;
    ii++;
    dctrl[dd] = B192_1;
    dd++;
    dctrl[dd] = B192_2;
    dd++;
    dctrl[dd] = B192_3;
    dd++;
    dctrl[dd] = B192_4;
    dd++;
    dctrl[dd] = B194_s;
    dd++;
    dctrl[dd] = B194_e;
    dd++;
    ictrl[ii] = B200;
    ii++;
    ictrl[ii] = B201;
    ii++;
    dctrl[dd] = B201_n;
    dd++;
    dctrl[dd] = B201_d50;
    dd++;
    dctrl[dd] = B201_alpha;
    dd++;
    dctrl[dd] = B201_beta;
    dd++;
    ictrl[ii] = B202;
    ii++;
    ictrl[ii] = B203;
    ii++;
    ictrl[ii] = B204;
    ii++;
    ictrl[ii] = B205;
    ii++;
    ictrl[ii] = B206;
    ii++;
    ictrl[ii] = B221;
    ii++;
    ictrl[ii] = B208;
    ii++;
    dctrl[dd] = B209;
    dd++;
    ictrl[ii] = B210;
    ii++;
    ictrl[ii] = B212;
    ii++;
    ictrl[ii] = B213;
    ii++;
    ictrl[ii] = B214;
    ii++;
    ictrl[ii] = B215;
    ii++;
    ictrl[ii] = B217;
    ii++;
    ictrl[ii] = B218;
    ii++;
    ictrl[ii] = B219;
    ii++;
    ictrl[ii] = B230;
    ii++;
    ictrl[ii] = B231;
    ii++;
    dctrl[dd] = B231_x;
    dd++;
    dctrl[dd] = B231_y;
    dd++;
    dctrl[dd] = B231_z;
    dd++;
    ictrl[ii] = B232;
    ii++;
    dctrl[dd] = B232_dx;
    dd++;
    dctrl[dd] = B232_dy;
    dd++;
    dctrl[dd] = B232_dz;
    dd++;
    ictrl[ii] = B233;
    ii++;
    dctrl[dd] = B233_x;
    dd++;
    dctrl[dd] = B233_y;
    dd++;
    dctrl[dd] = B233_z;
    dd++;
    dctrl[dd] = B233_phi;
    dd++;
    dctrl[dd] = B233_theta;
    dd++;
    dctrl[dd] = B233_psi;
    dd++;
    ictrl[ii] = B240;
    ii++;
    ictrl[ii] = B241;
    ii++;
    ictrl[ii] = B242;
    ii++;
    ictrl[ii] = B243;
    ii++;
    dctrl[dd] = B260;
    dd++;
    dctrl[dd] = B264;
    dd++;
    ictrl[ii] = B265;
    ii++;
    ictrl[ii] = B266;
    ii++;
    ictrl[ii] = B268;
    ii++;
    ictrl[ii] = B270;
    ii++;
    ictrl[ii] = B274;
    ii++;
    ictrl[ii] = B281;
    ii++;
    ictrl[ii] = B282;
    ii++;
    ictrl[ii] = B291;
    ii++;
    ictrl[ii] = B295;
    ii++;
    ictrl[ii] = B307;
    ii++;
    ictrl[ii] = B308;
    ii++;
    dctrl[dd] = B309;
    dd++;
    ictrl[ii] = B310;
    ii++;
    ictrl[ii] = B321;
    ii++;
    ictrl[ii] = B322;
    ii++;
    ictrl[ii] = B411;
    ii++;
    ictrl[ii] = B412;
    ii++;
    ictrl[ii] = B413;
    ii++;
    ictrl[ii] = B414;
    ii++;
    ictrl[ii] = B415;
    ii++;
    ictrl[ii] = B416;
    ii++;
    ictrl[ii] = B417;
    ii++;
    ictrl[ii] = B418;
    ii++;
    ictrl[ii] = B421;
    ii++;
    ictrl[ii] = B422;
    ii++;
    ictrl[ii] = B440;
    ii++;
    ictrl[ii] = B441;
    ii++;
    ictrl[ii] = B442;
    ii++;


    dctrl[dd] = C1;
    dd++;
    dctrl[dd] = C2;
    dd++;
    dctrl[dd] = C3;
    dd++;
    dctrl[dd] = C4;
    dd++;
    ictrl[ii] = C10;
    ii++;
    ictrl[ii] = C15;
    ii++;
    ictrl[ii] = C20;
    ii++;
    dctrl[dd] = C30;
    dd++;
    dctrl[dd] = C50_1;
    dd++;
    dctrl[dd] = C50_2;
    dd++;
    dctrl[dd] = C51;
    dd++;
    dctrl[dd] = C52;
    dd++;
    dctrl[dd] = C53;
    dd++;
    dctrl[dd] = C54;
    dd++;
    dctrl[dd] = C55;
    dd++;
    dctrl[dd] = C56;
    dd++;
    dctrl[dd] = C57_1;
    dd++;
    dctrl[dd] = C57_2;
    dd++;
    dctrl[dd] = C57_3;
    dd++;
    dctrl[dd] = C57_4;
    dd++;
    dctrl[dd] = C58_1;
    dd++;
    dctrl[dd] = C58_2;
    dd++;
    dctrl[dd] = C58_3;
    dd++;
    dctrl[dd] = C58_4;
    dd++;
    ictrl[ii] = C75;
    ii++;

    ictrl[ii] = D10;
    ii++;
    ictrl[ii] = D11;
    ii++;
    ictrl[ii] = D12;
    ii++;
    dctrl[dd] = D13;
    dd++;
    ictrl[ii] = D20;
    ii++;
    ictrl[ii] = D21;
    ii++;
    ictrl[ii] = D22;
    ii++;
    ictrl[ii] = D23;
    ii++;
    ictrl[ii] = D24;
    ii++;
    ictrl[ii] = D30;
    ii++;
    ictrl[ii] = D32;
    ii++;
    ictrl[ii] = D1;
    ii++;

    ictrl[ii] = F30;
    ii++;
    ictrl[ii] = F35;
    ii++;
    ictrl[ii] = F37;
    ii++;
    dctrl[dd] = F38;
    dd++;
    ictrl[ii] = F40;
    ii++;
    ictrl[ii] = F41;
    ii++;
    ictrl[ii] = F67;
    ii++;
    ictrl[ii] = F69;
    ii++;
    ictrl[ii] = F99;
    ii++;
    dctrl[dd] = F42;
    dd++;
    dctrl[dd] = F43;
    dd++;
    ictrl[ii] = F44;
    ii++;
    dctrl[dd] = F45;
    dd++;
    dctrl[dd] = F66;
    dd++;
    ictrl[ii] = F46;
    ii++;
    ictrl[ii] = F47;
    ii++;
    dctrl[dd] = F48;
    dd++;
    ictrl[ii] = F49;
    ii++;
    ictrl[ii] = F50;
    ii++;
    ictrl[ii] = F50_flag;
    ii++;
    dctrl[dd] = F51;
    dd++;
    dctrl[dd] = F52;
    dd++;
    dctrl[dd] = F53;
    dd++;
    dctrl[dd] = F54;
    dd++;
    dctrl[dd] = F55;
    dd++;
    dctrl[dd] = F56;
    dd++;
    dctrl[dd] = F57_1;
    dd++;
    dctrl[dd] = F57_2;
    dd++;
    dctrl[dd] = F57_3;
    dd++;
    dctrl[dd] = F57_4;
    dd++;
    dctrl[dd] = F58_1;
    dd++;
    dctrl[dd] = F58_2;
    dd++;
    dctrl[dd] = F58_3;
    dd++;
    dctrl[dd] = F58_4;
    dd++;
    dctrl[dd] = F59_xm;
    dd++;
    dctrl[dd] = F59_ym;
    dd++;
    dctrl[dd] = F59_zs;
    dd++;
    dctrl[dd] = F59_ze;
    dd++;
    dctrl[dd] = F59_r;
    dd++;
    ictrl[ii] = F60_flag;
    ii++;
    dctrl[dd] = F60;
    dd++;
    dctrl[dd] = F61;
    dd++;
    dctrl[dd] = F62;
    dd++;
    dctrl[dd] = F63;
    dd++;
    dctrl[dd] = F64;
    dd++;
    ictrl[ii] = F65;
    ii++;
    ictrl[ii] = F68;
    ii++;
    dctrl[dd] = F68_x;
    dd++;
    dctrl[dd] = F68_y;
    dd++;
    dctrl[dd] = F68_z;
    dd++;
    ictrl[ii] = F70;
    ii++;
    ictrl[ii] = F71;
    ii++;
    ictrl[ii] = F72;
    ii++;
    ictrl[ii] = F73;
    ii++;
    ictrl[ii] = F74;
    ii++;
    ictrl[ii] = F75;
    ii++;
    ictrl[ii] = F76;
    ii++;
    ictrl[ii] = F77;
    ii++;
    ictrl[ii] = F78;
    ii++;
    dctrl[dd] = F79;
    dd++;
    ictrl[ii] = F80;
    ii++;
    ictrl[ii] = F81;
    ii++;
    ictrl[ii] = F83;
    ii++;
    dctrl[dd] = F82;
    dd++;
    ictrl[ii] = F85;
    ii++;
    ictrl[ii] = F86;
    ii++;
    dctrl[dd] = F87;
    dd++;
    ictrl[ii] = F88;
    ii++;
    ictrl[ii] = F90;
    ii++;
    dctrl[dd] = F91;
    dd++;
    ictrl[ii] = F92;
    ii++;
    dctrl[dd] = F93;
    dd++;
    dctrl[dd] = F94;
    dd++;
    dctrl[dd] = F95;
    dd++;
    ictrl[ii] = F96;
    ii++;
    dctrl[dd] = F96_xs;
    dd++;
    dctrl[dd] = F96_xe;
    dd++;
    ictrl[ii] = F97;
    ii++;
    dctrl[dd] = F97_ys;
    dd++;
    dctrl[dd] = F97_ye;
    dd++;
    ictrl[ii] = F98;
    ii++;
    ictrl[ii] = F100;
    ii++;
    dctrl[dd] = F101_nx;
    dd++;
    dctrl[dd] = F101_ny;
    dd++;
    dctrl[dd] = F101_nz;
    dd++;
    dctrl[dd] = F101_s;
    dd++;
    dctrl[dd] = F101_e;
    dd++;
    ictrl[ii] = F112;
    ii++;
    ictrl[ii] = F113;
    ii++;
    ictrl[ii] = F114;
    ii++;
    ictrl[ii] = F115;
    ii++;
    ictrl[ii] = F150;
    ii++;
    ictrl[ii] = F151;
    ii++;
    ictrl[ii] = F300;
    ii++;
    ictrl[ii] = F305;
    ii++;
    ictrl[ii] = F310;
    ii++;
    dctrl[dd] = F321;
    dd++;
    dctrl[dd] = F322;
    dd++;
    dctrl[dd] = F323;
    dd++;
    dctrl[dd] = F360;
    dd++;
    dctrl[dd] = F361;
    dd++;
    dctrl[dd] = F362;
    dd++;
    ictrl[ii] = F369;
    ii++;
    ictrl[ii] = F370;
    ii++;
    ictrl[ii] = F371;
    ii++;
    ictrl[ii] = F374;
    ii++;
    ictrl[ii] = F375;
    ii++;
    ictrl[ii] = F378;
    ii++;
    ictrl[ii] = F379;
    ii++;
    dctrl[dd] = F380;
    dd++;
    dctrl[dd] = F381;
    dd++;
    dctrl[dd] = F382;
    dd++;
    ictrl[ii] = F390;
    ii++;
    ictrl[ii] = F391;
    ii++;
    ictrl[ii] = F394;
    ii++;
    ictrl[ii] = F395;
    ii++;
    ictrl[ii] = F398;
    ii++;
    ictrl[ii] = F399;
    ii++;


    ictrl[ii] = G501;
    ii++;
    ictrl[ii] = G502;
    ii++;
    ictrl[ii] = G505;
    ii++;
    ictrl[ii] = G540;
    ii++;
    ictrl[ii] = G541;
    ii++;

    dctrl[dd] = H1;
    dd++;
    dctrl[dd] = H2;
    dd++;
    ictrl[ii] = H3;
    ii++;
    ictrl[ii] = H4;
    ii++;
    dctrl[dd] = H4_beta1;
    dd++;
    dctrl[dd] = H4_beta2;
    dd++;
    ictrl[ii] = H9;
    ii++;
    ictrl[ii] = H10;
    ii++;
    ictrl[ii] = H15;
    ii++;
    dctrl[dd] = H50_1;
    dd++;
    dctrl[dd] = H50_2;
    dd++;
    dctrl[dd] = H51;
    dd++;
    dctrl[dd] = H52;
    dd++;
    dctrl[dd] = H53;
    dd++;
    dctrl[dd] = H54;
    dd++;
    dctrl[dd] = H55;
    dd++;
    dctrl[dd] = H56;
    dd++;
    dctrl[dd] = H57_1;
    dd++;
    dctrl[dd] = H57_2;
    dd++;
    dctrl[dd] = H57_3;
    dd++;
    dctrl[dd] = H57_4;
    dd++;
    dctrl[dd] = H58_1;
    dd++;
    dctrl[dd] = H58_2;
    dd++;
    dctrl[dd] = H58_3;
    dd++;
    dctrl[dd] = H58_4;
    dd++;
    ictrl[ii] = H61;
    ii++;
    dctrl[dd] = H61_T;
    dd++;
    ictrl[ii] = H62;
    ii++;
    dctrl[dd] = H62_T;
    dd++;
    ictrl[ii] = H63;
    ii++;
    dctrl[dd] = H63_T;
    dd++;
    ictrl[ii] = H64;
    ii++;
    dctrl[dd] = H64_T;
    dd++;
    ictrl[ii] = H65;
    ii++;
    dctrl[dd] = H65_T;
    dd++;
    ictrl[ii] = H66;
    ii++;
    dctrl[dd] = H66_T;
    dd++;

    ictrl[ii] = I10;
    ii++;
    ictrl[ii] = I11;
    ii++;
    ictrl[ii] = I12;
    ii++;
    ictrl[ii] = I13;
    ii++;
    ictrl[ii] = I21;
    ii++;
    ictrl[ii] = I30;
    ii++;
    dctrl[dd] = I31;
    dd++;
    ictrl[ii] = I32;
    ii++;
    dctrl[dd] = I33;
    dd++;
    dctrl[dd] = I34;
    dd++;
    dctrl[dd] = I35;
    dd++;
    ictrl[ii] = I40;
    ii++;
    ictrl[ii] = I41;
    ii++;
    ictrl[ii] = I44;
    ii++;
    ictrl[ii] = I45;
    ii++;
    dctrl[dd] = I50;
    dd++;
    dctrl[dd] = I55;
    dd++;
    ictrl[ii] = I56;
    ii++;
    dctrl[dd] = I58_1;
    dd++;
    dctrl[dd] = I58_2;
    dd++;
    dctrl[dd] = I16_1;
    dd++;
    dctrl[dd] = I16_2;
    dd++;
    dctrl[dd] = I16_3;
    dd++;
    dctrl[dd] = I16_4;
    dd++;
    dctrl[dd] = P170_1;
    dd++;
    dctrl[dd] = P170_2;
    dd++;
    dctrl[dd] = P170_3;
    dd++;
    dctrl[dd] = P171_1;
    dd++;
    dctrl[dd] = P171_2;
    dd++;
    dctrl[dd] = P171_3;
    dd++;
    dctrl[dd] = P171_4;
    dd++;
    ictrl[ii] = I230;
    ii++;
    dctrl[dd] = I231;
    dd++;
    dctrl[dd] = I232;
    dd++;
    dctrl[dd] = I233;
    dd++;
    dctrl[dd] = I241;
    dd++;
    ictrl[ii] = I242;
    ii++;
    ictrl[ii] = I243;
    ii++;
    ictrl[ii] = I244;
    ii++;
    dctrl[dd] = I244_xs;
    dd++;
    dctrl[dd] = I244_xe;
    dd++;
    dctrl[dd] = I244_ys;
    dd++;
    dctrl[dd] = I244_ye;
    dd++;
    dctrl[dd] = I245;
    dd++;
    ictrl[ii] = I246;
    ii++;

    ictrl[ii] = M10;
    ii++;
    ictrl[ii] = M40;
    ii++;
    ictrl[ii] = M41;
    ii++;

    ictrl[ii] = N10;
    ii++;
    ictrl[ii] = N11;
    ii++;
    ictrl[ii] = N12;
    ii++;
    ictrl[ii] = N13;
    ii++;
    ictrl[ii] = N14;
    ii++;
    ictrl[ii] = N15;
    ii++;
    ictrl[ii] = N16;
    ii++;
    ictrl[ii] = N17;
    ii++;
    ictrl[ii] = N19;
    ii++;
    ictrl[ii] = N21;
    ii++;
    ictrl[ii] = N27;
    ii++;
    ictrl[ii] = N28;
    ii++;
    ictrl[ii] = N18;
    ii++;
    ictrl[ii] = N20;
    ii++;
    ictrl[ii] = N22;
    ii++;
    ictrl[ii] = N23;
    ii++;
    ictrl[ii] = N25;
    ii++;
    ictrl[ii] = N26;
    ii++;
    ictrl[ii] = N40;
    ii++;
    dctrl[dd] = N41;
    dd++;
    dctrl[dd] = N43;
    dd++;
    dctrl[dd] = N44;
    dd++;
    ictrl[ii] = N45;
    ii++;
    ictrl[ii] = N46;
    ii++;
    dctrl[dd] = N47;
    dd++;
    ictrl[ii] = N48;
    ii++;
    dctrl[dd] = N49;
    dd++;
    ictrl[ii] = N50;
    ii++;
    ictrl[ii] = N59;
    ii++;
    ictrl[ii] = N63;
    ii++;
    ictrl[ii] = N64;
    ii++;
    ictrl[ii] = N65;
    ii++;
    dctrl[dd] = N66;
    dd++;
    ictrl[ii] = N67;
    ii++;
    ictrl[ii] = N70;
    ii++;
    ictrl[ii] = N60;
    ii++;
    ictrl[ii] = N62;
    ii++;
    dctrl[dd] = N56;
    dd++;
    dctrl[dd] = N52;
    dd++;
    dctrl[dd] = N53;
    dd++;
    dctrl[dd] = N54;
    dd++;
    dctrl[dd] = N55;
    dd++;
    dctrl[dd] = N57;
    dd++;
    dctrl[dd] = N58;
    dd++;
    dctrl[dd] = N61;
    dd++;


    ictrl[ii] = P10;
    ii++;
    ictrl[ii] = P12;
    ii++;
    ictrl[ii] = P15;
    ii++;
    ictrl[ii] = P16;
    ii++;
    ictrl[ii] = P18;
    ii++;
    ictrl[ii] = P19;
    ii++;
    ictrl[ii] = P20;
    ii++;
    ictrl[ii] = P21;
    ii++;
    dctrl[dd] = P22;
    dd++;
    ictrl[ii] = P23;
    ii++;
    ictrl[ii] = P24;
    ii++;
    ictrl[ii] = P25;
    ii++;
    ictrl[ii] = P26;
    ii++;
    ictrl[ii] = P27;
    ii++;
    ictrl[ii] = P28;
    ii++;
    ictrl[ii] = P29;
    ii++;
    dctrl[dd] = P17;
    dd++;
    dctrl[dd] = P30;
    dd++;
    dctrl[dd] = P34;
    dd++;
    ictrl[ii] = P35;
    ii++;
    ictrl[ii] = P37;
    ii++;
    ictrl[ii] = P38;
    ii++;
    ictrl[ii] = P40;
    ii++;
    ictrl[ii] = P41;
    ii++;
    dctrl[dd] = P42;
    dd++;
    ictrl[ii] = P43;
    ii++;
    dctrl[dd] = P43_xs;
    dd++;
    dctrl[dd] = P43_xe;
    dd++;
    dctrl[dd] = P43_ys;
    dd++;
    dctrl[dd] = P43_ye;
    dd++;
    ictrl[ii] = P44;
    ii++;
    ictrl[ii] = P45;
    ii++;
    ictrl[ii] = P46;
    ii++;
    ictrl[ii] = P46_is;
    ii++;
    ictrl[ii] = P46_ie;
    ii++;
    ictrl[ii] = P47;
    ii++;
    ictrl[ii] = P48;
    ii++;
    ictrl[ii] = P49;
    ii++;
    dctrl[dd] = P48_dt;
    dd++;
    dctrl[dd] = P47_ts;
    dd++;
    dctrl[dd] = P47_te;
    dd++;
    ictrl[ii] = P50;
    ii++;
    ictrl[ii] = P51;
    ii++;
    ictrl[ii] = P52;
    ii++;
    ictrl[ii] = P53;
    ii++;
    ictrl[ii] = P54;
    ii++;
    dctrl[dd] = P55;
    dd++;
    ictrl[ii] = P56;
    ii++;
    ictrl[ii] = P57;
    ii++;
    ictrl[ii] = P58;
    ii++;
    ictrl[ii] = P59;
    ii++;
    ictrl[ii] = P61;
    ii++;
    ictrl[ii] = P62;
    ii++;
    ictrl[ii] = P63;
    ii++;
    ictrl[ii] = P64;
    ii++;
    ictrl[ii] = P65;
    ii++;
    ictrl[ii] = P66;
    ii++;
    ictrl[ii] = P67;
    ii++;
    ictrl[ii] = P68;
    ii++;
    ictrl[ii] = P69;
    ii++;
    ictrl[ii] = P71;
    ii++;
    ictrl[ii] = P72;
    ii++;
    ictrl[ii] = P73;
    ii++;
    ictrl[ii] = P74;
    ii++;
    ictrl[ii] = P75;
    ii++;
    ictrl[ii] = P76;
    ii++;
    ictrl[ii] = P77;
    ii++;
    ictrl[ii] = P78;
    ii++;
    ictrl[ii] = P79;
    ii++;
    ictrl[ii] = P80;
    ii++;
    ictrl[ii] = P81;
    ii++;
    ictrl[ii] = P82;
    ii++;
    ictrl[ii] = P85;
    ii++;
    ictrl[ii] = P88;
    ii++;
    ictrl[ii] = P83;
    ii++;
    ictrl[ii] = P84;
    ii++;
    ictrl[ii] = P89;
    ii++;
    dctrl[dd] = P90_Sc;
    dd++;
    dctrl[dd] = P90_u0;
    dd++;
    dctrl[dd] = P86_Tw;
    dd++;
    dctrl[dd] = P86_Tp;
    dd++;
    dctrl[dd] = P86_cb;
    dd++;
    dctrl[dd] = P86_dt;
    dd++;
    dctrl[dd] = P87_amax;
    dd++;
    dctrl[dd] = P87_beta;
    dd++;
    dctrl[dd] = P87_k;
    dd++;
    dctrl[dd] = P91;
    dd++;
    ictrl[ii] = P92;
    ii++;
    ictrl[ii] = P101;
    ii++;
    dctrl[dd] = P101_xm;
    dd++;
    dctrl[dd] = P101_ym;
    dd++;
    dctrl[dd] = P101_zs;
    dd++;
    dctrl[dd] = P101_ze;
    dd++;
    dctrl[dd] = P101_r1;
    dd++;
    dctrl[dd] = P101_r2;
    dd++;
    ictrl[ii] = P110;
    ii++;
    dctrl[dd] = P111;
    dd++;
    ictrl[ii] = P112;
    ii++;
    dctrl[dd] = P113;
    dd++;
    dctrl[dd] = P114;
    dd++;
    ictrl[ii] = P115;
    ii++;
    ictrl[ii] = P121;
    ii++;
    ictrl[ii] = P122;
    ii++;
    ictrl[ii] = P123;
    ii++;
    ictrl[ii] = P124;
    ii++;
    ictrl[ii] = P125;
    ii++;
    ictrl[ii] = P126;
    ii++;
    ictrl[ii] = P131;
    ii++;
    ictrl[ii] = P133;
    ii++;
    ictrl[ii] = P134;
    ii++;
    ictrl[ii] = P140;
    ii++;
    dctrl[dd] = P141;
    dd++;
    ictrl[ii] = P144;
    ii++;
    ictrl[ii] = P145;
    ii++;
    ictrl[ii] = P146;
    ii++;
    ictrl[ii] = P147;
    ii++;
    ictrl[ii] = P148;
    ii++;
    ictrl[ii] = P151;
    ii++;
    ictrl[ii] = P152;
    ii++;
    ictrl[ii] = P160;
    ii++;
    dctrl[dd] = P160_ts;
    dd++;
    dctrl[dd] = P160_dt;
    dd++;
    dctrl[dd] = P161;
    dd++;
    ictrl[ii] = P162;
    ii++;
    ictrl[ii] = P162_y;
    ii++;
    ictrl[ii] = P162_mo;
    ii++;
    ictrl[ii] = P162_d;
    ii++;
    ictrl[ii] = P162_h;
    ii++;
    ictrl[ii] = P162_mi;
    ii++;
    ictrl[ii] = P166;
    ii++;
    ictrl[ii] = P167;
    ii++;
    ictrl[ii] = P168;
    ii++;
    ictrl[ii] = P180;
    ii++;
    ictrl[ii] = P181;
    ii++;
    dctrl[dd] = P182;
    dd++;
    dctrl[dd] = P183;
    dd++;
    ictrl[ii] = P184;
    ii++;
    ictrl[ii] = P185;
    ii++;
    ictrl[ii] = P186;
    ii++;
    ictrl[ii] = P187;
    ii++;
    dctrl[dd] = P188_D;
    dd++;
    dctrl[dd] = P188_ts;
    dd++;
    dctrl[dd] = P188_T;
    dd++;
    dctrl[dd] = P189_U;
    dd++;
    dctrl[dd] = P189_dir;
    dd++;
    ictrl[ii] = P196;
    ii++;
    dctrl[dd] = P197_d;
    dd++;
    dctrl[dd] = P197_rho;
    dd++;
    dctrl[dd] = P197_aamp;
    dd++;
    dctrl[dd] = P197_kt;
    dd++;
    dctrl[dd] = P197_gE;
    dd++;
    dctrl[dd] = P197_nr;
    dd++;
    ictrl[ii] = P193;
    ii++;
    ictrl[ii] = P198;
    ii++;
    dctrl[dd] = P199_dt;
    dd++;
    dctrl[dd] = P199_Tw;
    dd++;
    ictrl[ii] = P199_m;
    ii++;
    ictrl[ii] = P190;
    ii++;
    ictrl[ii] = P191;
    ii++;
    dctrl[dd] = P192;
    dd++;
    ictrl[ii] = P194;
    ii++;
    ictrl[ii] = P195;
    ii++;
    ictrl[ii] = P230;
    ii++;
    ictrl[ii] = P240;
    ii++;
    ictrl[ii] = P250;
    ii++;
    ictrl[ii] = P310;
    ii++;
    ictrl[ii] = P311;
    ii++;
    ictrl[ii] = P351;
    ii++;
    ictrl[ii] = P352;
    ii++;


    ictrl[ii] = E10;
    ii++;
    ictrl[ii] = E11;
    ii++;
    dctrl[dd] = E12;
    dd++;
    ictrl[ii] = E13;
    ii++;
    dctrl[dd] = E14;
    dd++;
    dctrl[dd] = E15;
    dd++;
    ictrl[ii] = E16;
    ii++;
    dctrl[dd] = E17;
    dd++;
    dctrl[dd] = E18;
    dd++;
    dctrl[dd] = E19;
    dd++;
    dctrl[dd] = E20;
    dd++;
    ictrl[ii] = E21;
    ii++;
    ictrl[ii] = E22;
    ii++;
    ictrl[ii] = E26;
    ii++;
    ictrl[ii] = E27;
    ii++;
    ictrl[ii] = E28;
    ii++;
    ictrl[ii] = E29;
    ii++;
    ictrl[ii] = E32;
    ii++;
    ictrl[ii] = E33;
    ii++;
    ictrl[ii] = E35;
    ii++;
    ictrl[ii] = E36;
    ii++;
    dctrl[dd] = E23;
    dd++;
    dctrl[dd] = E24;
    dd++;
    dctrl[dd] = E25;
    dd++;
    dctrl[dd] = E37;
    dd++;
    dctrl[dd] = E30;
    dd++;
    dctrl[dd] = E34;
    dd++;

    ictrl[ii] = Q10;
    ii++;
    ictrl[ii] = Q11;
    ii++;
    ictrl[ii] = Q12;
    ii++;
    ictrl[ii] = Q13;
    ii++;
    dctrl[dd] = Q14;
    dd++;
    dctrl[dd] = Q15;
    dd++;
    dctrl[dd] = Q16;
    dd++;
    dctrl[dd] = Q17;
    dd++;
    dctrl[dd] = Q18;
    dd++;
    ictrl[ii] = Q19;
    ii++;
    dctrl[dd] = Q26;
    dd++;
    ictrl[ii] = Q27;
    ii++;
    ictrl[ii] = Q28;
    ii++;
    dctrl[dd] = Q32;
    dd++;
    dctrl[dd] = Q33;
    dd++;
    dctrl[dd] = Q34;
    dd++;
    dctrl[dd] = Q35;
    dd++;
    dctrl[dd] = Q36;
    dd++;
    dctrl[dd] = Q37;
    dd++;
    dctrl[dd] = Q38;
    dd++;
    ictrl[ii] = Q24;
    ii++;
    dctrl[dd] = Q25;
    dd++;
    ictrl[ii] = Q29;
    ii++;
    dctrl[dd] = Q30;
    ++dd;
    dctrl[dd] = Q45;
    ++dd;
    dctrl[dd] = Q53;
    ++dd;
    dctrl[dd] = Q54;
    ++dd;
    dctrl[dd] = Q55;
    ++dd;
    dctrl[dd] = Q56;
    dd++;
    dctrl[dd] = Q41;
    dd++;
    ictrl[ii] = Q44;
    ++ii;
    ictrl[ii] = Q52;
    ++ii;
    ictrl[ii] = Q57;
    ii++;
    ictrl[ii] = Q58;
    ii++;
    dctrl[dd] = Q59;
    dd++;
    dctrl[dd] = Q60;
    dd++;
    dctrl[dd] = Q62;
    dd++;
    dctrl[dd] = Q63;
    dd++;
    dctrl[dd] = Q64;
    dd++;
    dctrl[dd] = Q65;
    dd++;
    dctrl[dd] = Q66;
    dd++;
    ictrl[ii] = Q67;
    ii++;
    ictrl[ii] = Q68;
    ii++;
    ictrl[ii] = Q69;
    ii++;
    dctrl[dd] = Q70;
    dd++;
    dctrl[dd] = Q75;
    dd++;
    dctrl[dd] = Q76;
    dd++;
    dctrl[dd] = Q77;
    dd++;
    ictrl[ii] = Q85;
    ii++;
    dctrl[dd] = Q85_xs;
    dd++;
    dctrl[dd] = Q85_xe;
    dd++;
    dctrl[dd] = Q85_ys;
    dd++;
    dctrl[dd] = Q85_ye;
    dd++;
    dctrl[dd] = Q85_zs;
    dd++;
    dctrl[dd] = Q85_ze;
    dd++;
    ictrl[ii] = Q86;
    ii++;
    ictrl[ii] = Q87;
    ii++;
    dctrl[dd] = Q88;
    dd++;
    dctrl[dd] = Q89;
    dd++;
    ictrl[ii] = Q90;
    ii++;
    ictrl[ii] = Q93;
    ii++;
    ictrl[ii] = Q94;
    ii++;
    ictrl[ii] = Q95;
    ii++;
    dctrl[dd] = Q91;
    dd++;
    dctrl[dd] = Q92;
    dd++;
    ictrl[ii] = Q50;
    ii++;
    ictrl[ii] = Q72;
    ii++;
    ictrl[ii] = Q74;
    ii++;
    ictrl[ii] = Q78;
    ii++;
    ictrl[ii] = Q79;
    ii++;
    ictrl[ii] = Q51;
    ii++;
    ictrl[ii] = Q61;
    ii++;
    ictrl[ii] = Q73;
    ii++;
    ictrl[ii] = Q110;
    ii++;
    ictrl[ii] = Q111;
    ii++;
    ictrl[ii] = Q180;
    ii++;
    ictrl[ii] = Q181;
    ii++;
    dctrl[dd] = Q182;
    dd++;


    ictrl[ii] = S10;
    ii++;
    ictrl[ii] = S11;
    ii++;
    ictrl[ii] = S12;
    ii++;
    dctrl[dd] = S13;
    dd++;
    dctrl[dd] = S14;
    dd++;
    ictrl[ii] = S15;
    ii++;
    ictrl[ii] = S16;
    ii++;
    dctrl[dd] = S17;
    dd++;
    dctrl[dd] = S18;
    dd++;
    dctrl[dd] = S19;
    dd++;
    dctrl[dd] = S20;
    dd++;
    dctrl[dd] = S21;
    dd++;
    dctrl[dd] = S22;
    dd++;
    dctrl[dd] = S23;
    dd++;
    dctrl[dd] = S24;
    dd++;
    ictrl[ii] = S25;
    ii++;
    dctrl[dd] = S26_a;
    dd++;
    dctrl[dd] = S26_b;
    dd++;
    ictrl[ii] = S27;
    ii++;
    ictrl[ii] = S28;
    ii++;
    ictrl[ii] = S29;
    ii++;
    dctrl[dd] = S29_ts;
    dd++;
    dctrl[dd] = S29_te;
    dd++;
    dctrl[dd] = S29_dts;
    dd++;
    dctrl[dd] = S29_dte;
    dd++;
    dctrl[dd] = S30;
    dd++;
    ictrl[ii] = S31;
    ii++;
    ictrl[ii] = S32;
    ii++;
    ictrl[ii] = S33;
    ii++;
    ictrl[ii] = S34;
    ii++;
    dctrl[dd] = S35;
    dd++;
    ictrl[ii] = S36;
    ii++;
    ictrl[ii] = S37;
    ii++;
    ictrl[ii] = S38;
    ii++;
    dctrl[dd] = S39;
    dd++;
    dctrl[dd] = S40;
    dd++;
    ictrl[ii] = S41;
    ii++;
    ictrl[ii] = S42;
    ii++;
    ictrl[ii] = S43;
    ii++;
    ictrl[ii] = S44;
    ii++;
    dctrl[dd] = S45;
    dd++;
    dctrl[dd] = S46;
    dd++;
    dctrl[dd] = S47;
    dd++;
    dctrl[dd] = S48;
    dd++;
    ictrl[ii] = S49;
    ii++;
    ictrl[ii] = S50;
    ii++;
    dctrl[dd] = S57;
    dd++;
    dctrl[dd] = S58;
    dd++;
    ictrl[ii] = S59;
    ii++;
    dctrl[dd] = S59_phi;
    dd++;
    ictrl[ii] = S61;
    ii++;
    ictrl[ii] = S62;
    ii++;
    dctrl[dd] = S63;
    dd++;
    dctrl[dd] = S70;
    dd++;
    dctrl[dd] = S71;
    dd++;
    dctrl[dd] = S72;
    dd++;
    ictrl[ii] = S73;
    ii++;
    ictrl[ii] = S74;
    ii++;
    ictrl[ii] = S76;
    ii++;
    ictrl[ii] = S75;
    ii++;
    ictrl[ii] = S77;
    ii++;
    dctrl[dd] = S77_xs;
    dd++;
    dctrl[dd] = S77_xe;
    dd++;
    ictrl[ii] = S78;
    ii++;
    ictrl[ii] = S80;
    ii++;
    dctrl[dd] = S81;
    dd++;
    dctrl[dd] = S82;
    dd++;
    ictrl[ii] = S84;
    ii++;
    ictrl[ii] = S85;
    ii++;
    ictrl[ii] = S86;
    ii++;
    dctrl[dd] = S87;
    dd++;
    dctrl[dd] = S88;
    dd++;
    dctrl[dd] = S89;
    dd++;
    ictrl[ii] = S95;
    ii++;
    dctrl[dd] = S96;
    dd++;
    dctrl[dd] = S97;
    dd++;
    dctrl[dd] = S98;
    dd++;
    dctrl[dd] = S64;
    dd++;
    dctrl[dd] = S65;
    dd++;
    dctrl[dd] = S67;
    dd++;
    ictrl[ii] = S90;
    ii++;
    ictrl[ii] = S91;
    ii++;
    dctrl[dd] = S92;
    dd++;
    dctrl[dd] = S93;
    dd++;
    ictrl[ii] = S94;
    ii++;
    ictrl[ii] = S100;
    ii++;
    ictrl[ii] = S101;
    ii++;
    dctrl[dd] = S102;
    dd++;
    dctrl[dd] = S103;
    dd++;
    dctrl[dd] = S104;
    dd++;
    dctrl[dd] = S105;
    dd++;
    ictrl[ii] = S110;
    ii++;
    dctrl[dd] = S111;
    dd++;
    dctrl[dd] = S112;
    dd++;
    dctrl[dd] = S113;
    dd++;
    dctrl[dd] = S114;
    dd++;
    ictrl[ii] = S115;
    ii++;
    ictrl[ii] = S116;
    ii++;
    dctrl[dd] = S117;
    dd++;
    ictrl[ii] = S118;
    ii++;
    ictrl[ii] = S119;
    ii++;
    ictrl[ii] = S120;
    ii++;
    dctrl[dd] = S121;
    dd++;
    dctrl[dd] = S122;
    dd++;
    dctrl[dd] = S123;
    dd++;
    dctrl[dd] = S124;
    dd++;
    ictrl[ii] = S125;
    ii++;
    dctrl[dd] = S126;
    dd++;
    ictrl[ii] = S127;
    ii++;
    dctrl[dd] = S128;
    dd++;
    ictrl[ii] = S129;
    ii++;
    ictrl[ii] = S134;
    ii++;
    ictrl[ii] = S145;
    ii++;
    dctrl[dd] = S130;
    dd++;
    dctrl[dd] = S131;
    dd++;
    dctrl[dd] = S132;
    dd++;
    dctrl[dd] = S133;
    dd++;
    dctrl[dd] = S135;
    dd++;
    dctrl[dd] = S136;
    dd++;
    dctrl[dd] = S137;
    dd++;
    dctrl[dd] = S138;
    dd++;
    dctrl[dd] = S139;
    dd++;
    dctrl[dd] = S142;
    dd++;
    dctrl[dd] = S143;
    dd++;
    dctrl[dd] = S144;
    dd++;
    dctrl[dd] = S146;
    dd++;
    dctrl[dd] = S147;
    dd++;
    dctrl[dd] = S148;
    dd++;
    dctrl[dd] = S140;
    dd++;
    dctrl[dd] = S141;
    dd++;
    ictrl[ii] = S150;
    ii++;
    dctrl[dd] = S151;
    dd++;
    dctrl[dd] = S152;
    dd++;
    dctrl[dd] = S153;
    dd++;
    dctrl[dd] = S154;
    dd++;
    dctrl[dd] = S155;
    dd++;
    dctrl[dd] = S156;
    dd++;
    dctrl[dd] = S157;
    dd++;
    dctrl[dd] = S158;
    dd++;
    dctrl[dd] = S159;
    dd++;
    ictrl[ii] = S200;
    ii++;
    dctrl[dd] = S201;
    dd++;
    dctrl[dd] = S202_hh;
    dd++;
    dctrl[dd] = S202_vh;
    dd++;
    dctrl[dd] = S203_O;
    dd++;
    dctrl[dd] = S203_L;
    dd++;
    dctrl[dd] = S204_x;
    dd++;
    dctrl[dd] = S204_y;
    dd++;
    dctrl[dd] = S204_z;
    dd++;
    dctrl[dd] = S205;
    dd++;
    dctrl[dd] = S206;
    dd++;
    dctrl[dd] = S207;
    dd++;
    dctrl[dd] = S208;
    dd++;
    dctrl[dd] = S209;
    dd++;
    dctrl[dd] = S210;
    dd++;
    ictrl[ii] = S211;
    ii++;
    ictrl[ii] = S212;
    ii++;
    dctrl[dd] = S213;
    dd++;
    ictrl[ii] = S214_n;
    ii++;
    dctrl[dd] = S214_tol;
    dd++;
    ictrl[ii] = S215;
    ii++;
    ictrl[ii] = S216;
    ii++;
    ictrl[ii] = S217;
    ii++;
    dctrl[dd] = S217_p0;
    dd++;
    dctrl[dd] = S217_L;
    dd++;
    dctrl[dd] = S217_T;
    dd++;
    ictrl[ii] = S218;
    ii++;
    ictrl[ii] = S219;
    ii++;
    dctrl[dd] = S219_xs;
    dd++;
    dctrl[dd] = S219_xe;
    dd++;
    dctrl[dd] = S219_ys;
    dd++;
    dctrl[dd] = S219_ye;
    dd++;
    dctrl[dd] = S219_zs;
    dd++;
    dctrl[dd] = S219_ze;
    dd++;
    ictrl[ii] = S220;
    ii++;
    ictrl[ii] = S221;
    ii++;
    dctrl[dd] = S221_T;
    dd++;
    dctrl[dd] = S221_Dr;
    dd++;
    ictrl[ii] = S225;
    ii++;
    dctrl[dd] = S225_H;
    dd++;
    dctrl[dd] = S226;
    dd++;
    ictrl[ii] = S51;
    ii++;
    dctrl[dd] = S52;
    dd++;
    dctrl[dd] = S53;
    dd++;
    ictrl[ii] = S54;
    ii++;
    dctrl[dd] = S55;
    dd++;
    ictrl[ii] = S56;
    ii++;
    ictrl[ii] = S68;
    ii++;
    ictrl[ii] = S69;
    ii++;

    ictrl[ii] = T10;
    ii++;
    ictrl[ii] = T12;
    ii++;
    ictrl[ii] = T21;
    ii++;
    dctrl[dd] = T23;
    dd++;
    dctrl[dd] = T31;
    dd++;
    ictrl[ii] = T33;
    ii++;
    ictrl[ii] = T34;
    ii++;
    ictrl[ii] = T36;
    ii++;
    dctrl[dd] = T37;
    dd++;
    dctrl[dd] = T38;
    dd++;
    ictrl[ii] = T39;
    ii++;
    ictrl[ii] = T41;
    ii++;
    dctrl[dd] = T42;
    dd++;
    dctrl[dd] = T44;
    dd++;
    ictrl[ii] = T45;
    ii++;
    dctrl[dd] = T46_I;
    dd++;
    dctrl[dd] = T46_L;
    dd++;

    dctrl[dd] = W1;
    dd++;
    dctrl[dd] = W2;
    dd++;
    dctrl[dd] = W3;
    dd++;
    dctrl[dd] = W4;
    dd++;
    dctrl[dd] = W5;
    dd++;
    dctrl[dd] = W6;
    dd++;
    dctrl[dd] = W7;
    dd++;
    dctrl[dd] = W10;
    dd++;
    ictrl[ii] = W11;
    ii++;
    dctrl[dd] = W11_u;
    dd++;
    dctrl[dd] = W11_v;
    dd++;
    dctrl[dd] = W11_w;
    dd++;
    ictrl[ii] = W12;
    ii++;
    dctrl[dd] = W12_u;
    dd++;
    dctrl[dd] = W12_v;
    dd++;
    dctrl[dd] = W12_w;
    dd++;
    ictrl[ii] = W13;
    ii++;
    dctrl[dd] = W13_u;
    dd++;
    dctrl[dd] = W13_v;
    dd++;
    dctrl[dd] = W13_w;
    dd++;
    ictrl[ii] = W14;
    ii++;
    dctrl[dd] = W14_u;
    dd++;
    dctrl[dd] = W14_v;
    dd++;
    dctrl[dd] = W14_w;
    dd++;
    ictrl[ii] = W15;
    ii++;
    dctrl[dd] = W15_u;
    dd++;
    dctrl[dd] = W15_v;
    dd++;
    dctrl[dd] = W15_w;
    dd++;
    ictrl[ii] = W16;
    ii++;
    dctrl[dd] = W16_u;
    dd++;
    dctrl[dd] = W16_v;
    dd++;
    dctrl[dd] = W16_w;
    dd++;
    dctrl[dd] = W20;
    dd++;
    dctrl[dd] = W21;
    dd++;
    dctrl[dd] = W22;
    dd++;
    dctrl[dd] = W29_x;
    dd++;
    dctrl[dd] = W29_y;
    dd++;
    dctrl[dd] = W29_z;
    dd++;
    ictrl[ii] = W30;
    ii++;
    dctrl[dd] = W31;
    dd++;
    ictrl[ii] = W32;
    ii++;
    dctrl[dd] = W33;
    dd++;
    dctrl[dd] = W34;
    dd++;
    dctrl[dd] = W35;
    dd++;
    dctrl[dd] = W36;
    dd++;
    ictrl[ii] = W60;
    ii++;
    ictrl[ii] = W41;
    ii++;
    dctrl[dd] = W50;
    dd++;
    ictrl[ii] = W50_air;
    ii++;
    ictrl[ii] = W90;
    ii++;
    dctrl[dd] = W95;
    dd++;
    dctrl[dd] = W96;
    dd++;
    dctrl[dd] = W97;
    dd++;
    dctrl[dd] = W98;
    dd++;
    ictrl[ii] = W101;
    ii++;
    dctrl[dd] = W102_phi;
    dd++;
    dctrl[dd] = W102_c;
    dd++;
    dctrl[dd] = W103;
    dd++;
    dctrl[dd] = W104;
    dd++;
    dctrl[dd] = W105_tau_00;
    dd++;
    dctrl[dd] = W105_C_total;
    dd++;
    dctrl[dd] = W105_C_kaolinite_chlorite;
    dd++;
    dctrl[dd] = W105_C_illite;
    dd++;
    dctrl[dd] = W105_C_montmorillonite;
    dd++;
    dctrl[dd] = W106_b;
    dd++;
    dctrl[dd] = W106_m_y;
    dd++;
    dctrl[dd] = W107_mu_min;
    dd++;
    dctrl[dd] = W107_delta;
    dd++;
    dctrl[dd] = W107_mu_0;
    dd++;
    dctrl[dd] = W108_a_2;
    dd++;
    ictrl[ii] = W110;
    ii++;
    ictrl[ii] = W111;
    ii++;
    dctrl[dd] = W112;
    dd++;
    ictrl[ii] = W120;
    ii++;
    dctrl[dd] = W121;
    dd++;
    dctrl[dd] = W122;
    dd++;
    dctrl[dd] = W123_z1;
    dd++;
    dctrl[dd] = W123_z2;
    dd++;
    dctrl[dd] = W123_z3;
    dd++;
    dctrl[dd] = W123_beta;
    dd++;
    dctrl[dd] = W123_L;
    dd++;
    dctrl[dd] = W124_ds;
    dd++;
    dctrl[dd] = W124_d2;
    dd++;
    dctrl[dd] = W124_I0;
    dd++;
    dctrl[dd] = W124_d;
    dd++;
    dctrl[dd] = W124_phis;
    dd++;
    dctrl[dd] = W125_tauy;
    dd++;
    dctrl[dd] = W125_K;
    dd++;
    dctrl[dd] = W125_n;
    dd++;
    ictrl[ii] = W126;
    ii++;
    dctrl[dd] = W127_lambda;
    dd++;
    dctrl[dd] = W127_lambdah;
    dd++;
    dctrl[dd] = W127_D;
    dd++;
    ictrl[ii] = W128;
    ii++;
    ictrl[ii] = W129;
    ii++;
    ictrl[ii] = W130;
    ii++;
    ictrl[ii] = W131;
    ii++;
    dctrl[dd] = W132;
    dd++;
    dctrl[dd] = W133_min;
    dd++;
    dctrl[dd] = W133_max;
    dd++;
    dctrl[dd] = W134;
    dd++;
    dctrl[dd] = W135_dw;
    dd++;
    dctrl[dd] = W135_b;
    dd++;
    dctrl[dd] = W136_S0;
    dd++;
    dctrl[dd] = W136_v;
    dd++;
    ictrl[ii] = W140;
    ii++;
    dctrl[dd] = W141;
    dd++;
    dctrl[dd] = W142;
    dd++;
    ictrl[ii] = W143;
    ii++;
    dctrl[dd] = W144_lambda;
    dd++;
    dctrl[dd] = W144_k;
    dd++;
    dctrl[dd] = W144_beta;
    dd++;
    dctrl[dd] = W145_phi0;
    dd++;
    dctrl[dd] = W145_K3;
    dd++;
    dctrl[dd] = W145_phic;
    dd++;
    dctrl[dd] = W146_J0;
    dd++;
    dctrl[dd] = W146_aK;
    dd++;
    ictrl[ii] = W147;
    ii++;
    ictrl[ii] = W148;
    ii++;
    ictrl[ii] = W149;
    ii++;
    ictrl[ii] = W150;
    ii++;
    ictrl[ii] = W151;
    ii++;
    ictrl[ii] = W152;
    ii++;
    ictrl[ii] = W153;
    ii++;
    dctrl[dd] = W154;
    dd++;
    dctrl[dd] = W155;
    dd++;
    dctrl[dd] = W156;
    dd++;
    dctrl[dd] = W157;
    dd++;
    dctrl[dd] = W158;
    dd++;
    ictrl[ii] = W159;
    ii++;
    ictrl[ii] = W161;
    ii++;
    ictrl[ii] = W163;
    ii++;
    dctrl[dd] = W160_u;
    dd++;
    dctrl[dd] = W160_v;
    dd++;
    dctrl[dd] = W162;
    dd++;
    dctrl[dd] = W164;
    dd++;
    ictrl[ii] = W170;
    ii++;
    dctrl[dd] = W171_A;
    dd++;
    dctrl[dd] = W171_L;
    dd++;
    dctrl[dd] = W171_xi;
    dd++;
    ictrl[ii] = W200;
    ii++;
    dctrl[dd] = W201_u;
    dd++;
    dctrl[dd] = W201_dir;
    dd++;
    dctrl[dd] = W202;
    dd++;
    dctrl[dd] = W203;
    dd++;
    dctrl[dd] = W204;
    dd++;
    ictrl[ii] = W205;
    ii++;
    dctrl[dd] = W205_lon;
    dd++;
    dctrl[dd] = W205_lat;
    dd++;
    dctrl[dd] = W205_rot;
    dd++;
    dctrl[dd] = W206_x;
    dd++;
    dctrl[dd] = W206_y;
    dd++;
    ictrl[ii] = W207;
    ii++;
    ictrl[ii] = W208;
    ii++;
    dctrl[dd] = W209;
    dd++;
    ictrl[ii] = W210;
    ii++;
    ictrl[ii] = W211;
    ii++;
    dctrl[dd] = W212;
    dd++;
    dctrl[dd] = W213;
    dd++;
    dctrl[dd] = W214;
    dd++;
    ictrl[ii] = W215;
    ii++;
    dctrl[dd] = W216;
    dd++;
    dctrl[dd] = W217;
    dd++;
    ictrl[ii] = W218;
    ii++;
    ictrl[ii] = W219;
    ii++;
    ictrl[ii] = W220_n;
    ii++;
    ictrl[ii] = W220_v;
    ii++;
    dctrl[dd] = W221_w;
    dd++;
    dctrl[dd] = W221_t;
    dd++;
    ictrl[ii] = W222;
    ii++;
    dctrl[dd] = W222_r1;
    dd++;
    dctrl[dd] = W222_r2;
    dd++;
    ictrl[ii] = W223;
    ii++;
    dctrl[dd] = W224;
    dd++;
    ictrl[ii] = W225;
    ii++;
    ictrl[ii] = W226;
    ii++;
    ictrl[ii] = W227;
    ii++;
    dctrl[dd] = W228;
    dd++;
    ictrl[ii] = W229;
    ii++;

    ictrl[ii] = X10;
    ii++;
    ictrl[ii] = X11_u;
    ii++;
    ictrl[ii] = X11_v;
    ii++;
    ictrl[ii] = X11_w;
    ii++;
    ictrl[ii] = X11_p;
    ii++;
    ictrl[ii] = X11_q;
    ii++;
    ictrl[ii] = X11_r;
    ii++;
    ictrl[ii] = X12;
    ii++;
    ictrl[ii] = X13;
    ii++;
    ictrl[ii] = X14;
    ii++;
    ictrl[ii] = X15;
    ii++;
    ictrl[ii] = X16;
    ii++;
    dctrl[dd] = X16_n;
    dd++;
    dctrl[dd] = X16_d50;
    dd++;
    dctrl[dd] = X16_alpha;
    dd++;
    dctrl[dd] = X16_beta;
    dd++;
    ictrl[ii] = X19;
    ii++;
    ictrl[ii] = X20;
    ii++;
    ictrl[ii] = X21;
    ii++;
    dctrl[dd] = X21_d;
    dd++;
    ictrl[ii] = X22;
    ii++;
    dctrl[dd] = X22_m;
    dd++;
    ictrl[ii] = X23;
    ii++;
    dctrl[dd] = X23_x;
    dd++;
    dctrl[dd] = X23_y;
    dd++;
    dctrl[dd] = X23_z;
    dd++;
    ictrl[ii] = X24;
    ii++;
    dctrl[dd] = X24_Ix;
    dd++;
    dctrl[dd] = X24_Iy;
    dd++;
    dctrl[dd] = X24_Iz;
    dd++;
    dctrl[dd] = X25_Cp;
    dd++;
    dctrl[dd] = X25_Cq;
    dd++;
    dctrl[dd] = X25_Cr;
    dd++;
    dctrl[dd] = X26_Cu;
    dd++;
    dctrl[dd] = X26_Cv;
    dd++;
    dctrl[dd] = X26_Cw;
    dd++;
    dctrl[dd] = X17;
    dd++;
    dctrl[dd] = X18;
    dd++;
    ictrl[ii] = X27;
    ii++;
    ictrl[ii] = X28;
    ii++;
    dctrl[dd] = X29_d;
    dd++;
    dctrl[dd] = X29_a;
    dd++;
    dctrl[dd] = X30;
    dd++;
    dctrl[dd] = X47;
    dd++;
    ictrl[ii] = X47_n;
    ii++;
    ictrl[ii] = X35;
    ii++;
    ictrl[ii] = X36;
    ii++;
    ictrl[ii] = X37;
    ii++;
    ictrl[ii] = X31;
    ii++;
    ictrl[ii] = X32;
    ii++;
    ictrl[ii] = X33;
    ii++;
    ictrl[ii] = X34;
    ii++;
    ictrl[ii] = X38;
    ii++;
    ictrl[ii] = X39;
    ii++;
    ictrl[ii] = X40;
    ii++;
    dctrl[dd] = X41;
    dd++;
    dctrl[dd] = X42;
    dd++;
    dctrl[dd] = X43;
    dd++;
    dctrl[dd] = X44;
    dd++;
    dctrl[dd] = X51;
    dd++;
    ictrl[ii] = X45;
    ii++;
    ictrl[ii] = X46;
    ii++;
    ictrl[ii] = X48;
    ii++;
    ictrl[ii] = X49;
    ii++;
    ictrl[ii] = X50;
    ii++;
    ictrl[ii] = X60;
    ii++;
    ictrl[ii] = X100;
    ii++;
    dctrl[dd] = X100_x;
    dd++;
    dctrl[dd] = X100_y;
    dd++;
    dctrl[dd] = X100_z;
    dd++;
    ictrl[ii] = X101;
    ii++;
    dctrl[dd] = X101_phi;
    dd++;
    dctrl[dd] = X101_theta;
    dd++;
    dctrl[dd] = X101_psi;
    dd++;
    ictrl[ii] = X102;
    ii++;
    ictrl[ii] = X103;
    ii++;
    dctrl[dd] = X103_p;
    dd++;
    dctrl[dd] = X103_q;
    dd++;
    dctrl[dd] = X103_r;
    dd++;
    ictrl[ii] = X110;
    ii++;
    ictrl[ii] = X111;
    ii++;
    ictrl[ii] = X120;
    ii++;
    dctrl[dd] = X120_rad;
    dd++;
    dctrl[dd] = X120_xc;
    dd++;
    dctrl[dd] = X120_yc;
    dd++;
    dctrl[dd] = X120_zc;
    dd++;
    ictrl[ii] = X131;
    ii++;
    dctrl[dd] = X131_rad;
    dd++;
    dctrl[dd] = X131_h;
    dd++;
    dctrl[dd] = X131_xc;
    dd++;
    dctrl[dd] = X131_yc;
    dd++;
    dctrl[dd] = X131_zc;
    dd++;
    ictrl[ii] = X132;
    ii++;
    dctrl[dd] = X132_rad;
    dd++;
    dctrl[dd] = X132_h;
    dd++;
    dctrl[dd] = X132_xc;
    dd++;
    dctrl[dd] = X132_yc;
    dd++;
    dctrl[dd] = X132_zc;
    dd++;
    ictrl[ii] = X133;
    ii++;
    dctrl[dd] = X133_rad;
    dd++;
    dctrl[dd] = X133_h;
    dd++;
    dctrl[dd] = X133_xc;
    dd++;
    dctrl[dd] = X133_yc;
    dd++;
    dctrl[dd] = X133_zc;
    dd++;
    ictrl[ii] = X153;
    ii++;
    dctrl[dd] = X153_xs;
    dd++;
    dctrl[dd] = X153_xe;
    dd++;
    dctrl[dd] = X153_ys;
    dd++;
    dctrl[dd] = X153_ye;
    dd++;
    dctrl[dd] = X153_zs;
    dd++;
    dctrl[dd] = X153_ze;
    dd++;
    ictrl[ii] = X163;
    ii++;
    ictrl[ii] = X164;
    ii++;
    ictrl[ii] = X170;
    ii++;
    dctrl[dd] = X170_xs;
    dd++;
    dctrl[dd] = X170_xe;
    dd++;
    dctrl[dd] = X170_ys;
    dd++;
    dctrl[dd] = X170_ye;
    dd++;
    dctrl[dd] = X170_zs;
    dd++;
    dctrl[dd] = X170_ze;
    dd++;
    ictrl[ii] = X171;
    ii++;
    dctrl[dd] = X171_xs;
    dd++;
    dctrl[dd] = X171_xe;
    dd++;
    dctrl[dd] = X171_ys;
    dd++;
    dctrl[dd] = X171_ye;
    dd++;
    dctrl[dd] = X171_zs;
    dd++;
    dctrl[dd] = X171_z1;
    dd++;
    dctrl[dd] = X171_ze;
    dd++;
    ictrl[ii] = X172;
    ii++;
    dctrl[dd] = X172_xs;
    dd++;
    dctrl[dd] = X172_xe;
    dd++;
    dctrl[dd] = X172_ys;
    dd++;
    dctrl[dd] = X172_ye;
    dd++;
    dctrl[dd] = X172_zs;
    dd++;
    dctrl[dd] = X172_z1;
    dd++;
    dctrl[dd] = X172_z2;
    dd++;
    dctrl[dd] = X172_ze;
    dd++;
    ictrl[ii] = X180;
    ii++;
    ictrl[ii] = X181;
    ii++;
    dctrl[dd] = X181_x;
    dd++;
    dctrl[dd] = X181_y;
    dd++;
    dctrl[dd] = X181_z;
    dd++;
    ictrl[ii] = X182;
    ii++;
    dctrl[dd] = X182_dx;
    dd++;
    dctrl[dd] = X182_dy;
    dd++;
    dctrl[dd] = X182_dz;
    dd++;
    ictrl[ii] = X183;
    ii++;
    dctrl[dd] = X183_x;
    dd++;
    dctrl[dd] = X183_y;
    dd++;
    dctrl[dd] = X183_z;
    dd++;
    dctrl[dd] = X183_phi;
    dd++;
    dctrl[dd] = X183_theta;
    dd++;
    dctrl[dd] = X183_psi;
    dd++;
    ictrl[ii] = X184;
    ii++;
    ictrl[ii] = X185;
    ii++;
    dctrl[dd] = X179;
    dd++;
    dctrl[dd] = X186;
    dd++;
    dctrl[dd] = X187;
    dd++;
    ictrl[ii] = X188;
    ii++;
    ictrl[ii] = X189;
    ii++;
    ictrl[ii] = X190;
    ii++;
    ictrl[ii] = X195;
    ii++;
    ictrl[ii] = X196;
    ii++;
    ictrl[ii] = X191;
    ii++;
    ictrl[ii] = X192;
    ii++;
    ictrl[ii] = X193;
    ii++;
    ictrl[ii] = X200;
    ii++;
    ictrl[ii] = X201;
    ii++;
    ictrl[ii] = X202;
    ii++;
    ictrl[ii] = X203;
    ii++;
    ictrl[ii] = X204;
    ii++;
    ictrl[ii] = X208;
    ii++;
    ictrl[ii] = X209;
    ii++;
    ictrl[ii] = X212;
    ii++;
    ictrl[ii] = X213;
    ii++;
    ictrl[ii] = X194;
    ii++;
    ictrl[ii] = X199;
    ii++;
    dctrl[dd] = X197;
    dd++;
    ictrl[ii] = X198;
    ii++;
    dctrl[dd] = X198_c;
    dd++;
    ictrl[ii] = X205;
    ii++;
    ictrl[ii] = X206;
    ii++;
    dctrl[dd] = X206_ts;
    dd++;
    dctrl[dd] = X206_te;
    dd++;
    ictrl[ii] = X207;
    ii++;
    dctrl[dd] = X207_ts;
    dd++;
    dctrl[dd] = X207_te;
    dd++;
    ictrl[ii] = X210;
    ii++;
    dctrl[dd] = X210_u;
    dd++;
    dctrl[dd] = X210_v;
    dd++;
    dctrl[dd] = X210_w;
    dd++;
    ictrl[ii] = X211;
    ii++;
    dctrl[dd] = X211_p;
    dd++;
    dctrl[dd] = X211_q;
    dd++;
    dctrl[dd] = X211_r;
    dd++;
    ictrl[ii] = X240;
    ii++;
    dctrl[dd] = X241;
    dd++;
    dctrl[dd] = X242_x;
    dd++;
    dctrl[dd] = X242_y;
    dd++;
    dctrl[dd] = X242_z;
    dd++;
    dctrl[dd] = X243;
    dd++;
    ictrl[ii] = X310;
    ii++;
    ictrl[ii] = X311;
    ii++;
    ictrl[ii] = X312;
    ii++;
    ictrl[ii] = X313;
    ii++;
    ictrl[ii] = X314;
    ii++;
    ictrl[ii] = X315;
    ii++;
    ictrl[ii] = X320;
    ii++;
    ictrl[ii] = X321;
    ii++;
    dctrl[dd] = X323_m;
    dd++;
    dctrl[dd] = X323_d;
    dd++;
    dctrl[dd] = X323_l;
    dd++;
    ictrl[ii] = X324;
    ii++;
    ictrl[ii] = X326;
    ii++;
    ictrl[ii] = X327;
    ii++;
    ictrl[ii] = X328;
    ii++;
    ictrl[ii] = X330;
    ii++;
    ictrl[ii] = X340;
    ii++;
    ictrl[ii] = X350;
    ii++;
    dctrl[dd] = X325_dt;
    dd++;
    dctrl[dd] = X325_relX;
    dd++;
    dctrl[dd] = X325_relY;
    dd++;
    dctrl[dd] = X325_relZ;
    dd++;
    ictrl[ii] = X400;
    ii++;
    dctrl[dd] = X401_p0;
    dd++;
    dctrl[dd] = X401_cl;
    dd++;
    dctrl[dd] = X401_cb;
    dd++;
    dctrl[dd] = X401_a;
    dd++;
    ictrl[ii] = X410;
    ii++;
    ictrl[ii] = X402;
    ii++;
    ictrl[ii] = X411;
    ii++;
    ictrl[ii] = X500;
    ii++;
    ictrl[ii] = X501;
    ii++;
    ictrl[ii] = X502;
    ii++;
    ictrl[ii] = X503;
    ii++;
    ictrl[ii] = X504;
    ii++;
    dctrl[dd] = X501_ax;
    dd++;
    dctrl[dd] = X501_ay;
    dd++;
    dctrl[dd] = X501_az;
    dd++;
    dctrl[dd] = X501_xa;
    dd++;
    dctrl[dd] = X501_ya;
    dd++;
    dctrl[dd] = X501_za;
    dd++;
    dctrl[dd] = X502_B;
    dd++;
    dctrl[dd] = X503_K;
    dd++;
    dctrl[dd] = X503_B;
    dd++;
    dctrl[dd] = X504_qmin;
    dd++;
    dctrl[dd] = X504_qmax;
    dd++;
    dctrl[dd] = X504_K;
    dd++;
    dctrl[dd] = X504_C;
    dd++;
    ictrl[ii] = X505;
    ii++;
    ictrl[ii] = X506;
    ii++;
    ictrl[ii] = X507;
    ii++;
    ictrl[ii] = X508;
    ii++;
    ictrl[ii] = X510;
    ii++;
    dctrl[dd] = X505_Fmax;
    dd++;
    dctrl[dd] = X505_Pmax;
    dd++;
    dctrl[dd] = X506_T;
    dd++;
    dctrl[dd] = X506_C;
    dd++;
    dctrl[dd] = X507_t;
    dd++;
    dctrl[dd] = X507_K;
    dd++;
    dctrl[dd] = X507_C;
    dd++;
    dctrl[dd] = X508_t;
    dd++;
    dctrl[dd] = X510_B;
    dd++;
    dctrl[dd] = X510_Fc;
    dd++;
    dctrl[dd] = X510_veps;
    dd++;

    ictrl[ii] = Y1;
    ii++;
    ictrl[ii] = Y2;
    ii++;
    ictrl[ii] = Y3;
    ii++;
    ictrl[ii] = Y4;
    ii++;
    ictrl[ii] = Y40;
    ii++;
    ictrl[ii] = Y60;
    ii++;
    ictrl[ii] = Y71;
    ii++;
    ictrl[ii] = Y72;
    ii++;
    ictrl[ii] = Y73;
    ii++;
    ictrl[ii] = Y74;
    ii++;

    ictrl[ii] = Z10;
    ii++;
    ictrl[ii] = Z11;
    ii++;
    dctrl[dd] = Z12_cdx;
    dd++;
    dctrl[dd] = Z12_cdy;
    dd++;
    dctrl[dd] = Z12_cdz;
    dd++;
    dctrl[dd] = Z12_ckx;
    dd++;
    dctrl[dd] = Z12_cky;
    dd++;
    dctrl[dd] = Z12_ckz;
    dd++;
    ictrl[ii] = Z20;
    ii++;
    dctrl[dd] = Z21;
    dd++;
    ictrl[ii] = Z30;
    ii++;
    ictrl[ii] = Z60;
    ii++;
    dctrl[dd] = Z31;
    dd++;
    ictrl[ii] = Z40;
    ii++;
    ictrl[ii] = Z50;
    ii++;


// --------------------------

    for(n=0;n<A581;++n)
    {
        dctrl[dd] = A581_xs[n];
        dd++;
        dctrl[dd] = A581_xe[n];
        dd++;
        dctrl[dd] = A581_ys[n];
        dd++;
        dctrl[dd] = A581_ye[n];
        dd++;
        dctrl[dd] = A581_zs[n];
        dd++;
        dctrl[dd] = A581_ze[n];
        dd++;
    }

    for(n=0;n<A583;++n)
    {
        dctrl[dd] = A583_xc[n];
        dd++;
        dctrl[dd] = A583_zc[n];
        dd++;
        dctrl[dd] = A583_ys[n];
        dd++;
        dctrl[dd] = A583_ye[n];
        dd++;
        dctrl[dd] = A583_r[n];
        dd++;
    }

    for(n=0;n<A584;++n)
    {
        dctrl[dd] = A584_xc[n];
        dd++;
        dctrl[dd] = A584_yc[n];
        dd++;
        dctrl[dd] = A584_zs[n];
        dd++;
        dctrl[dd] = A584_ze[n];
        dd++;
        dctrl[dd] = A584_r[n];
        dd++;
    }

    for(n=0;n<A585;++n)
    {
        dctrl[dd] = A585_xm1[n];
        dd++;
        dctrl[dd] = A585_ym1[n];
        dd++;
        dctrl[dd] = A585_zm1[n];
        dd++;
        dctrl[dd] = A585_r1[n];
        dd++;
        dctrl[dd] = A585_xm2[n];
        dd++;
        dctrl[dd] = A585_ym2[n];
        dd++;
        dctrl[dd] = A585_zm2[n];
        dd++;
        dctrl[dd] = A585_r2[n];
        dd++;
    }

    for(n=0;n<A586;++n)
    {
        dctrl[dd] = A586_xm[n];
        dd++;
        dctrl[dd] = A586_ym[n];
        dd++;
        dctrl[dd] = A586_zm[n];
        dd++;
        dctrl[dd] = A586_r[n];
        dd++;
    }

    for(n=0;n<A587;++n)
    {
        dctrl[dd] = A587_xs[n];
        dd++;
        dctrl[dd] = A587_xe[n];
        dd++;
        dctrl[dd] = A587_ys[n];
        dd++;
        dctrl[dd] = A587_ye[n];
        dd++;
        dctrl[dd] = A587_zs[n];
        dd++;
        dctrl[dd] = A587_ze[n];
        dd++;
    }

    for(n=0;n<A588;++n)
    {
        dctrl[dd] = A588_xs[n];
        dd++;
        dctrl[dd] = A588_xe[n];
        dd++;
        dctrl[dd] = A588_ys[n];
        dd++;
        dctrl[dd] = A588_ye[n];
        dd++;
        dctrl[dd] = A588_zs[n];
        dd++;
        dctrl[dd] = A588_ze[n];
        dd++;
    }

    for(n=0;n<A589;++n)
    {
        dctrl[dd] = A589_xs[n];
        dd++;
        dctrl[dd] = A589_xe[n];
        dd++;
        dctrl[dd] = A589_ys[n];
        dd++;
        dctrl[dd] = A589_ye[n];
        dd++;
        dctrl[dd] = A589_zs[n];
        dd++;
        dctrl[dd] = A589_ze[n];
        dd++;
    }

    for(n=0;n<B71;++n)
    {
        dctrl[dd] = B71_val[n];
        dd++;
        dctrl[dd] = B71_dist[n];
        dd++;
        dctrl[dd] = B71_b[n];
        dd++;
        dctrl[dd] = B71_x[n];
        dd++;
        dctrl[dd] = B71_y[n];
        dd++;
    }

    for(n=0;n<B106;++n)
    {
        dctrl[dd] = B106_b[n];
        dd++;
        dctrl[dd] = B106_x[n];
        dd++;
        dctrl[dd] = B106_y[n];
        dd++;
    }

    for(n=0;n<B107;++n)
    {
        dctrl[dd] = B107_xs[n];
        dd++;
        dctrl[dd] = B107_xe[n];
        dd++;
        dctrl[dd] = B107_ys[n];
        dd++;
        dctrl[dd] = B107_ye[n];
        dd++;
        dctrl[dd] = B107_d[n];
        dd++;
    }

    for(n=0;n<B108;++n)
    {
        dctrl[dd] = B108_xs[n];
        dd++;
        dctrl[dd] = B108_xe[n];
        dd++;
        dctrl[dd] = B108_ys[n];
        dd++;
        dctrl[dd] = B108_ye[n];
        dd++;
        dctrl[dd] = B108_d[n];
        dd++;
    }
    for(n=0;n<B500;++n)
    {
        ictrl[ii] = B500_id[n];
        ii++;
        ictrl[ii] = B500_type[n];
        ii++;
        dctrl[dd] = B500_H[n];
        dd++;
        dctrl[dd] = B500_T[n];
        dd++;
    }
    for(n=0;n<B501;++n)
    {
        ictrl[ii] = B501_id[n];
        ii++;
        dctrl[dd] = B501_dir[n];
        dd++;
        dctrl[dd] = B501_phase[n];
        dd++;
        dctrl[dd] = B501_ts[n];
        dd++;
        dctrl[dd] = B501_te[n];
        dd++;
        dctrl[dd] = B501_tramp[n];
        dd++;
    }
    for(n=0;n<B502;++n)
    {
        ictrl[ii] = B502_id[n];
        ii++;
        dctrl[dd] = B502_x[n];
        dd++;
        dctrl[dd] = B502_y[n];
        dd++;
    }
    for(n=0;n<B504;++n)
    {
        ictrl[ii] = B504_id[n];
        ii++;
        ictrl[ii] = B504_seed[n];
        ii++;
    }
    for(n=0;n<B520;++n)
    {
        ictrl[ii] = B520_id[n];
        ii++;
        ictrl[ii] = B520_method[n];
        ii++;
        ictrl[ii] = B520_prio[n];
        ii++;
    }
    for(n=0;n<B521;++n)
    {
        ictrl[ii] = B521_id[n];
        ii++;
        ictrl[ii] = B521_edge[n];
        ii++;
        dctrl[dd] = B521_s0[n];
        dd++;
        dctrl[dd] = B521_s1[n];
        dd++;
        dctrl[dd] = B521_w[n];
        dd++;
    }
    for(n=0;n<B524;++n)
    {
        ictrl[ii] = B524_id[n];
        ii++;
        ictrl[ii] = B524_src[n];
        ii++;
    }
    for(n=0;n<B510;++n)
    {
        ictrl[ii] = B510_id[n];
        ii++;
        ictrl[ii] = B510_mode[n];
        ii++;
        dctrl[dd] = B510_dir[n];
        dd++;
        dctrl[dd] = B510_tramp[n];
        dd++;
    }
    for(n=0;n<B511;++n)
    {
        ictrl[ii] = B511_id[n];
        ii++;
        dctrl[dd] = B511_a[n];
        dd++;
        dctrl[dd] = B511_T[n];
        dd++;
        dctrl[dd] = B511_phase[n];
        dd++;
    }
    for(n=0;n<B514;++n)
    {
        ictrl[ii] = B514_id[n];
        ii++;
        dctrl[dd] = B514_eta0[n];
        dd++;
        dctrl[dd] = B514_U[n];
        dd++;
        dctrl[dd] = B514_V[n];
        dd++;
    }
    for(n=0;n<B515;++n)
    {
        ictrl[ii] = B515_id[n];
        ii++;
        dctrl[dd] = B515_x0[n];
        dd++;
        dctrl[dd] = B515_y0[n];
        dd++;
        dctrl[dd] = B515_href[n];
        dd++;
    }
    for(n=0;n<B523;++n)
    {
        ictrl[ii] = B523_id[n];
        ii++;
        ictrl[ii] = B523_bg[n];
        ii++;
    }

    for(n=0;n<B505;++n)
    {
        ictrl[ii] = B505_id[n];
        ii++;
        ictrl[ii] = B505_frame[n];
        ii++;
    }

    for(n=0;n<B513;++n)
    {
        ictrl[ii] = B513_id[n];
        ii++;
        ictrl[ii] = B513_profile[n];
        ii++;
        dctrl[dd] = B513_par[n];
        dd++;
    }

    for(n=0;n<B525;++n)
    {
        ictrl[ii] = B525_id[n];
        ii++;
        dctrl[dd] = B525_Q[n];
        dd++;
        dctrl[dd] = B525_tramp[n];
        dd++;
    }
    for(n=0;n<B522;++n)
    {
        ictrl[ii] = B522_id[n];
        ii++;
        ictrl[ii] = B522_b[n];
        ii++;
    }
    for(n=0;n<B202;++n)
    {
        dctrl[dd] = B202_t[n];
        dd++;
        dctrl[dd] = B202_n[n];
        dd++;
        dctrl[dd] = B202_d50[n];
        dd++;
        dctrl[dd] = B202_alpha[n];
        dd++;
        dctrl[dd] = B202_beta[n];
        dd++;
    }
    for(n=0;n<B210;++n)
    {
        dctrl[dd] = B210_xs[n];
        dd++;
        dctrl[dd] = B210_xe[n];
        dd++;
        dctrl[dd] = B210_ys[n];
        dd++;
        dctrl[dd] = B210_ye[n];
        dd++;
        dctrl[dd] = B210_zs[n];
        dd++;
        dctrl[dd] = B210_ze[n];
        dd++;
    }
    
    for(n=0;n<B212;++n)
    {
        dctrl[dd] = B212_xc[n];
        dd++;
        dctrl[dd] = B212_zc[n];
        dd++;
        dctrl[dd] = B212_ys[n];
        dd++;
        dctrl[dd] = B212_ye[n];
        dd++;
        dctrl[dd] = B212_r[n];
        dd++;
    }
    
    for(n=0;n<B213;++n)
    {
        dctrl[dd] = B213_xc[n];
        dd++;
        dctrl[dd] = B213_yc[n];
        dd++;
        dctrl[dd] = B213_zs[n];
        dd++;
        dctrl[dd] = B213_ze[n];
        dd++;
        dctrl[dd] = B213_r[n];
        dd++;
    }
    
    for(n=0;n<B214;++n)
    {
        dctrl[dd] = B214_xm1[n];
        dd++;
        dctrl[dd] = B214_ym1[n];
        dd++;
        dctrl[dd] = B214_zm1[n];
        dd++;
        dctrl[dd] = B214_r1[n];
        dd++;
        dctrl[dd] = B214_xm2[n];
        dd++;
        dctrl[dd] = B214_ym2[n];
        dd++;
        dctrl[dd] = B214_zm2[n];
        dd++;
        dctrl[dd] = B214_r2[n];
        dd++;
    }
    
    for(n=0;n<B215;++n)
    {
        dctrl[dd] = B215_xm[n];
        dd++;
        dctrl[dd] = B215_ym[n];
        dd++;
        dctrl[dd] = B215_zm[n];
        dd++;
        dctrl[dd] = B215_r[n];
        dd++;
    }
    
    for(n=0;n<B217;++n)
    {
        dctrl[dd] = B217_xs[n];
        dd++;
        dctrl[dd] = B217_xe[n];
        dd++;
        dctrl[dd] = B217_ys[n];
        dd++;
        dctrl[dd] = B217_ye[n];
        dd++;
        dctrl[dd] = B217_zs[n];
        dd++;
        dctrl[dd] = B217_ze[n];
        dd++;
    }
    
    for(n=0;n<B218;++n)
    {
        dctrl[dd] = B218_xs[n];
        dd++;
        dctrl[dd] = B218_xe[n];
        dd++;
        dctrl[dd] = B218_ys[n];
        dd++;
        dctrl[dd] = B218_ye[n];
        dd++;
        dctrl[dd] = B218_zs[n];
        dd++;
        dctrl[dd] = B218_ze[n];
        dd++;
    }
    
    for(n=0;n<B219;++n)
    {
        dctrl[dd] = B219_xs[n];
        dd++;
        dctrl[dd] = B219_xe[n];
        dd++;
        dctrl[dd] = B219_ys[n];
        dd++;
        dctrl[dd] = B219_ye[n];
        dd++;
        dctrl[dd] = B219_zs[n];
        dd++;
        dctrl[dd] = B219_ze[n];
        dd++;
    }

    for(n=0;n<B240;++n)
    {
        dctrl[dd] = B240_C[n];
        dd++;
        dctrl[dd] = B240_D[n];
        dd++;
        dctrl[dd] = B240_xs[n];
        dd++;
        dctrl[dd] = B240_xe[n];
        dd++;
        dctrl[dd] = B240_ys[n];
        dd++;
        dctrl[dd] = B240_ye[n];
        dd++;
        dctrl[dd] = B240_zs[n];
        dd++;
        dctrl[dd] = B240_ze[n];
        dd++;
    }

    for(n=0;n<B270;++n)
    {
        dctrl[dd] = B270_xs[n];
        dd++;
        dctrl[dd] = B270_xe[n];
        dd++;
        dctrl[dd] = B270_ys[n];
        dd++;
        dctrl[dd] = B270_ye[n];
        dd++;
        dctrl[dd] = B270_zs[n];
        dd++;
        dctrl[dd] = B270_ze[n];
        dd++;
        dctrl[dd] = B270_n[n];
        dd++;
        dctrl[dd] = B270_d50[n];
        dd++;
        dctrl[dd] = B270_alpha[n];
        dd++;
        dctrl[dd] = B270_beta[n];
        dd++;
    }

    for(n=0;n<B274;++n)
    {
        dctrl[dd] = B274_xc[n];
        dd++;
        dctrl[dd] = B274_yc[n];
        dd++;
        dctrl[dd] = B274_zs[n];
        dd++;
        dctrl[dd] = B274_ze[n];
        dd++;
        dctrl[dd] = B274_r[n];
        dd++;
        dctrl[dd] = B274_n[n];
        dd++;
        dctrl[dd] = B274_d50[n];
        dd++;
        dctrl[dd] = B274_alpha[n];
        dd++;
        dctrl[dd] = B274_beta[n];
        dd++;
    }

    for(n=0;n<B281;++n)
    {
        dctrl[dd] = B281_xs[n];
        dd++;
        dctrl[dd] = B281_xe[n];
        dd++;
        dctrl[dd] = B281_ys[n];
        dd++;
        dctrl[dd] = B281_ye[n];
        dd++;
        dctrl[dd] = B281_zs[n];
        dd++;
        dctrl[dd] = B281_ze[n];
        dd++;
        dctrl[dd] = B281_n[n];
        dd++;
        dctrl[dd] = B281_d50[n];
        dd++;
        dctrl[dd] = B281_alpha[n];
        dd++;
        dctrl[dd] = B281_beta[n];
        dd++;
    }

    for(n=0;n<B282;++n)
    {
        dctrl[dd] = B282_xs[n];
        dd++;
        dctrl[dd] = B282_xe[n];
        dd++;
        dctrl[dd] = B282_ys[n];
        dd++;
        dctrl[dd] = B282_ye[n];
        dd++;
        dctrl[dd] = B282_zs[n];
        dd++;
        dctrl[dd] = B282_ze[n];
        dd++;
        dctrl[dd] = B282_n[n];
        dd++;
        dctrl[dd] = B282_d50[n];
        dd++;
        dctrl[dd] = B282_alpha[n];
        dd++;
        dctrl[dd] = B282_beta[n];
        dd++;
    }

    for(n=0;n<B291;++n)
    {
        dctrl[dd] = B291_xs[n];
        dd++;
        dctrl[dd] = B291_xe[n];
        dd++;
        dctrl[dd] = B291_ys[n];
        dd++;
        dctrl[dd] = B291_ye[n];
        dd++;
        dctrl[dd] = B291_zs[n];
        dd++;
        dctrl[dd] = B291_ze[n];
        dd++;
        dctrl[dd] = B291_d[n];
        dd++;
        dctrl[dd] = B291_n[n];
        dd++;
        dctrl[dd] = B291_d50[n];
        dd++;
        dctrl[dd] = B291_alpha[n];
        dd++;
        dctrl[dd] = B291_beta[n];
        dd++;
    }

    for(n=0;n<B310;++n)
    {
        dctrl[dd] = B310_xs[n];
        dd++;
        dctrl[dd] = B310_xe[n];
        dd++;
        dctrl[dd] = B310_ys[n];
        dd++;
        dctrl[dd] = B310_ye[n];
        dd++;
        dctrl[dd] = B310_zs[n];
        dd++;
        dctrl[dd] = B310_ze[n];
        dd++;
        dctrl[dd] = B310_N[n];
        dd++;
        dctrl[dd] = B310_D[n];
        dd++;
        dctrl[dd] = B310_Cd[n];
        dd++;
    }

    for(n=0;n<B321;++n)
    {
        dctrl[dd] = B321_xs[n];
        dd++;
        dctrl[dd] = B321_xe[n];
        dd++;
        dctrl[dd] = B321_ys[n];
        dd++;
        dctrl[dd] = B321_ye[n];
        dd++;
        dctrl[dd] = B321_zs[n];
        dd++;
        dctrl[dd] = B321_ze[n];
        dd++;
        dctrl[dd] = B321_N[n];
        dd++;
        dctrl[dd] = B321_D[n];
        dd++;
        dctrl[dd] = B321_Cd[n];
        dd++;
    }

    for(n=0;n<B322;++n)
    {
        dctrl[dd] = B322_xs[n];
        dd++;
        dctrl[dd] = B322_xe[n];
        dd++;
        dctrl[dd] = B322_ys[n];
        dd++;
        dctrl[dd] = B322_ye[n];
        dd++;
        dctrl[dd] = B322_zs[n];
        dd++;
        dctrl[dd] = B322_ze[n];
        dd++;
        dctrl[dd] = B322_N[n];
        dd++;
        dctrl[dd] = B322_D[n];
        dd++;
        dctrl[dd] = B322_Cd[n];
        dd++;
    }

    for(n=0;n<B411;++n)
    {
        ictrl[ii] = B411_ID[n];
        ii++;
        dctrl[dd] = B411_Q[n];
        dd++;
    }

    for(n=0;n<B412;++n)
    {
        ictrl[ii] = B412_ID[n];
        ii++;
        dctrl[dd] = B412_pressBC[n];
        dd++;
    }

    for(n=0;n<B413;++n)
    {
        ictrl[ii] = B413_ID[n];
        ii++;
        dctrl[dd] = B413_h[n];
        dd++;
    }

    for(n=0;n<B414;++n)
    {
        ictrl[ii] = B414_ID[n];
        ii++;
        dctrl[dd] = B414_Uio[n];
        dd++;
    }

    for(n=0;n<B415;++n)
    {
        ictrl[ii] = B415_ID[n];
        ii++;
        dctrl[dd] = B415_U[n];
        dd++;
        dctrl[dd] = B415_V[n];
        dd++;
        dctrl[dd] = B415_W[n];
        dd++;
    }

    for(n=0;n<B416;++n)
    {
        ictrl[ii] = B416_ID[n];
        ii++;
        dctrl[dd] = B416_alpha[n];
        dd++;
    }

    for(n=0;n<B417;++n)
    {
        ictrl[ii] = B417_ID[n];
        ii++;
        dctrl[dd] = B417_Nx[n];
        dd++;
        dctrl[dd] = B417_Ny[n];
        dd++;
        dctrl[dd] = B417_Nz[n];
        dd++;
    }

    for(n=0;n<B418;++n)
    {
        ictrl[ii] = B418_ID[n];
        ii++;
        ictrl[ii] = B418_pio[n];
        ii++;
    }

    for(n=0;n<B421;++n)
    {
        ictrl[ii] = B421_ID[n];
        ii++;
        ictrl[ii] = B421_Q[n];
        ii++;
    }

    for(n=0;n<B422;++n)
    {
        ictrl[ii] = B422_ID[n];
        ii++;
        ictrl[ii] = B422_FSF[n];
        ii++;
    }

    for(n=0;n<B440;++n)
    {
        ictrl[ii] = B440_ID[n];
        ii++;
        ictrl[ii] = B440_face[n];
        ii++;
        dctrl[dd] = B440_xs[n];
        dd++;
        dctrl[dd] = B440_xe[n];
        dd++;
        dctrl[dd] = B440_ys[n];
        dd++;
        dctrl[dd] = B440_ye[n];
        dd++;
    }

    for(n=0;n<B441;++n)
    {
        ictrl[ii] = B441_ID[n];
        ii++;
        ictrl[ii] = B441_face[n];
        ii++;
        dctrl[dd] = B441_xs[n];
        dd++;
        dctrl[dd] = B441_xe[n];
        dd++;
        dctrl[dd] = B441_ys[n];
        dd++;
        dctrl[dd] = B441_ye[n];
        dd++;
        dctrl[dd] = B441_zs[n];
        dd++;
        dctrl[dd] = B441_ze[n];
        dd++;
    }

    for(n=0;n<B442;++n)
    {
        ictrl[ii] = B442_ID[n];
        ii++;
        ictrl[ii] = B442_face[n];
        ii++;
        dctrl[dd] = B442_xm[n];
        dd++;
        dctrl[dd] = B442_ym[n];
        dd++;
        dctrl[dd] = B442_zm[n];
        dd++;
        dctrl[dd] = B442_r[n];
        dd++;
    }

    for(n=0;n<C75;++n)
    {
        dctrl[dd] = C75_x[n];
        dd++;
        dctrl[dd] = C75_z[n];
        dd++;
        dctrl[dd] = C75_a[n];
        dd++;
        dctrl[dd] = C75_s[n];
        dd++;
        dctrl[dd] = C75_l[n];
        dd++;
        dctrl[dd] = C75_v[n];
        dd++;
    }

    for(n=0;n<F70;++n)
    {
        dctrl[dd] = F70_xs[n];
        dd++;
        dctrl[dd] = F70_xe[n];
        dd++;
        dctrl[dd] = F70_ys[n];
        dd++;
        dctrl[dd] = F70_ye[n];
        dd++;
        dctrl[dd] = F70_zs[n];
        dd++;
        dctrl[dd] = F70_ze[n];
        dd++;
    }

    for(n=0;n<F71;++n)
    {
        dctrl[dd] = F71_xs[n];
        dd++;
        dctrl[dd] = F71_xe[n];
        dd++;
        dctrl[dd] = F71_ys[n];
        dd++;
        dctrl[dd] = F71_ye[n];
        dd++;
        dctrl[dd] = F71_zs[n];
        dd++;
        dctrl[dd] = F71_ze[n];
        dd++;
    }

    for(n=0;n<F72;++n)
    {
        dctrl[dd] = F72_xs[n];
        dd++;
        dctrl[dd] = F72_xe[n];
        dd++;
        dctrl[dd] = F72_ys[n];
        dd++;
        dctrl[dd] = F72_ye[n];
        dd++;
        dctrl[dd] = F72_h[n];
        dd++;
    }

    for(n=0;n<G54;++n)
    {
        ictrl[ii] = G54_b[n];
        ii++;
        ictrl[ii] = G54_t[n];
        ii++;
        dctrl[dd] = G54_v[n];
        dd++;
    }

    for(n=0;n<G10;++n)
    {
        dctrl[dd] = G10_xs[n];
        dd++;
        dctrl[dd] = G10_xe[n];
        dd++;
        dctrl[dd] = G10_ys[n];
        dd++;
        dctrl[dd] = G10_ye[n];
        dd++;
    }

    for(n=0;n<G11;++n)
    {
        dctrl[dd] = G11_xs[n];
        dd++;
        dctrl[dd] = G11_xe[n];
        dd++;
        dctrl[dd] = G11_ys[n];
        dd++;
        dctrl[dd] = G11_ye[n];
        dd++;
    }

    for(n=0;n<G15;++n)
    {
        dctrl[dd] = G15_xs[n];
        dd++;
        dctrl[dd] = G15_xe[n];
        dd++;
        dctrl[dd] = G15_ys[n];
        dd++;
        dctrl[dd] = G15_ye[n];
        dd++;
        dctrl[dd] = G15_zs[n];
        dd++;
        dctrl[dd] = G15_ze[n];
        dd++;
    }

    for(n=0;n<G16;++n)
    {
        dctrl[dd] = G16_l[n];
        dd++;
        dctrl[dd] = G16_xs[n];
        dd++;
        dctrl[dd] = G16_xe[n];
        dd++;
        dctrl[dd] = G16_ys[n];
        dd++;
        dctrl[dd] = G16_ye[n];
        dd++;
        dctrl[dd] = G16_zs[n];
        dd++;
        dctrl[dd] = G16_ze[n];
        dd++;
    }

    for(n=0;n<A611;++n)
    {
        dctrl[dd] = A611_z[n];
        dd++;
        dctrl[dd] = A611_c[n];
        dd++;
    }

    for(n=0;n<A630;++n)
    {
        dctrl[dd] = A630_x1[n];
        dd++;
        dctrl[dd] = A630_x2[n];
        dd++;
        dctrl[dd] = A630_y1[n];
        dd++;
        dctrl[dd] = A630_y2[n];
        dd++;
        dctrl[dd] = A630_l[n];
        dd++;
    }

    for(n=0;n<A612;++n)
    {
        dctrl[dd] = A612_z[n];
        dd++;
        dctrl[dd] = A612_c[n];
        dd++;
    }

    for(n=0;n<A760;++n)
    {
        dctrl[dd] = A760_x[n];
        dd++;
        dctrl[dd] = A760_y[n];
        dd++;
    }

    for(n=0;n<A722;++n)
    {
        dctrl[dd] = A722_xs[n];
        dd++;
        dctrl[dd] = A722_ys[n];
        dd++;
        dctrl[dd] = A722_xe[n];
        dd++;
        dctrl[dd] = A722_ye[n];
        dd++;
        dctrl[dd] = A722_kt[n];
        dd++;
        dctrl[dd] = A722_kr[n];
        dd++;
        dctrl[dd] = A722_zc[n];
        dd++;
    }

    for(n=0;n<A725;++n)
    {
        dctrl[dd] = A725_n[n];
        dd++;
        dctrl[dd] = A725_t[n];
        dd++;
        dctrl[dd] = A725_a[n];
        dd++;
        dctrl[dd] = A725_b[n];
        dd++;
        dctrl[dd] = A725_c[n];
        dd++;
    }

    for(n=0;n<A726;++n)
    {
        dctrl[dd] = A726_n[n];
        dd++;
        dctrl[dd] = A726_p[n];
        dd++;
    }

    for(n=0;n<F112;++n)
    {
        dctrl[dd] = F112_xs[n];
        dd++;
        dctrl[dd] = F112_xe[n];
        dd++;
        dctrl[dd] = F112_ys[n];
        dd++;
        dctrl[dd] = F112_ye[n];
        dd++;
        dctrl[dd] = F112_zs[n];
        dd++;
        dctrl[dd] = F112_ze[n];
        dd++;
    }

    for(n=0;n<F113;++n)
    {
        dctrl[dd] = F113_xs[n];
        dd++;
        dctrl[dd] = F113_xe[n];
        dd++;
        dctrl[dd] = F113_ys[n];
        dd++;
        dctrl[dd] = F113_ye[n];
        dd++;
        dctrl[dd] = F113_zs[n];
        dd++;
        dctrl[dd] = F113_ze[n];
        dd++;
    }

    for(n=0;n<F114;++n)
    {
        dctrl[dd] = F114_xs[n];
        dd++;
        dctrl[dd] = F114_xe[n];
        dd++;
        dctrl[dd] = F114_ys[n];
        dd++;
        dctrl[dd] = F114_ye[n];
        dd++;
        dctrl[dd] = F114_zs[n];
        dd++;
        dctrl[dd] = F114_ze[n];
        dd++;
    }

    for(n=0;n<F115;++n)
    {
        dctrl[dd] = F115_xs[n];
        dd++;
        dctrl[dd] = F115_xe[n];
        dd++;
        dctrl[dd] = F115_ys[n];
        dd++;
        dctrl[dd] = F115_ye[n];
        dd++;
        dctrl[dd] = F115_zs[n];
        dd++;
        dctrl[dd] = F115_ze[n];
        dd++;
    }

    for(n=0;n<F369;++n)
    {
        dctrl[dd] = F369_x[n];
        dd++;
        dctrl[dd] = F369_z[n];
        dd++;
        dctrl[dd] = F369_a[n];
        dd++;
        dctrl[dd] = F369_s[n];
        dd++;
        dctrl[dd] = F369_l[n];
        dd++;
        dctrl[dd] = F369_v[n];
        dd++;
    }

    for(n=0;n<F370;++n)
    {
        dctrl[dd] = F370_xs[n];
        dd++;
        dctrl[dd] = F370_xe[n];
        dd++;
        dctrl[dd] = F370_ys[n];
        dd++;
        dctrl[dd] = F370_ye[n];
        dd++;
        dctrl[dd] = F370_zs[n];
        dd++;
        dctrl[dd] = F370_ze[n];
        dd++;
    }

    for(n=0;n<F371;++n)
    {
        dctrl[dd] = F371_xs[n];
        dd++;
        dctrl[dd] = F371_xe[n];
        dd++;
        dctrl[dd] = F371_ys[n];
        dd++;
        dctrl[dd] = F371_ye[n];
        dd++;
        dctrl[dd] = F371_zs[n];
        dd++;
        dctrl[dd] = F371_ze[n];
        dd++;
    }

    for(n=0;n<F374;++n)
    {
        dctrl[dd] = F374_xc[n];
        dd++;
        dctrl[dd] = F374_zc[n];
        dd++;
        dctrl[dd] = F374_r[n];
        dd++;
    }

    for(n=0;n<F375;++n)
    {
        dctrl[dd] = F375_xc[n];
        dd++;
        dctrl[dd] = F375_zc[n];
        dd++;
        dctrl[dd] = F375_r[n];
        dd++;
    }

    for(n=0;n<F378;++n)
    {
        dctrl[dd] = F378_xc[n];
        dd++;
        dctrl[dd] = F378_yc[n];
        dd++;
        dctrl[dd] = F378_zc[n];
        dd++;
        dctrl[dd] = F378_r[n];
        dd++;
    }

    for(n=0;n<F379;++n)
    {
        dctrl[dd] = F379_xc[n];
        dd++;
        dctrl[dd] = F379_yc[n];
        dd++;
        dctrl[dd] = F379_zc[n];
        dd++;
        dctrl[dd] = F379_r[n];
        dd++;
    }

    for(n=0;n<F390;++n)
    {
        dctrl[dd] = F390_xs[n];
        dd++;
        dctrl[dd] = F390_xe[n];
        dd++;
        dctrl[dd] = F390_ys[n];
        dd++;
        dctrl[dd] = F390_ye[n];
        dd++;
        dctrl[dd] = F390_zs[n];
        dd++;
        dctrl[dd] = F390_ze[n];
        dd++;
    }

    for(n=0;n<F391;++n)
    {
        dctrl[dd] = F391_xs[n];
        dd++;
        dctrl[dd] = F391_xe[n];
        dd++;
        dctrl[dd] = F391_ys[n];
        dd++;
        dctrl[dd] = F391_ye[n];
        dd++;
        dctrl[dd] = F391_zs[n];
        dd++;
        dctrl[dd] = F391_ze[n];
        dd++;
    }

    for(n=0;n<F394;++n)
    {
        dctrl[dd] = F394_xc[n];
        dd++;
        dctrl[dd] = F394_zc[n];
        dd++;
        dctrl[dd] = F394_r[n];
        dd++;
    }

    for(n=0;n<F395;++n)
    {
        dctrl[dd] = F395_xc[n];
        dd++;
        dctrl[dd] = F395_zc[n];
        dd++;
        dctrl[dd] = F395_r[n];
        dd++;
    }

    for(n=0;n<F398;++n)
    {
        dctrl[dd] = F398_xc[n];
        dd++;
        dctrl[dd] = F398_yc[n];
        dd++;
        dctrl[dd] = F398_zc[n];
        dd++;
        dctrl[dd] = F398_r[n];
        dd++;
    }

    for(n=0;n<F399;++n)
    {
        dctrl[dd] = F399_xc[n];
        dd++;
        dctrl[dd] = F399_yc[n];
        dd++;
        dctrl[dd] = F399_zc[n];
        dd++;
        dctrl[dd] = F399_r[n];
        dd++;
    }

    for(n=0;n<P35;++n)
    {
        dctrl[dd] = P35_ts[n];
        dd++;
        dctrl[dd] = P35_te[n];
        dd++;
        dctrl[dd] = P35_dt[n];
        dd++;
    }

    for(n=0;n<P50;++n)
    {
        dctrl[dd] = P50_x[n];
        dd++;
        dctrl[dd] = P50_y[n];
        dd++;
    }

    for(n=0;n<P51;++n)
    {
        dctrl[dd] = P51_x[n];
        dd++;
        dctrl[dd] = P51_y[n];
        dd++;
    }

    for(n=0;n<P198;++n)
    {
        dctrl[dd] = P198_x[n];
        dd++;
        dctrl[dd] = P198_y[n];
        dd++;
    }

    for(n=0;n<P193;++n)
    {
        dctrl[dd] = P193_x[n];
        dd++;
        dctrl[dd] = P193_y[n];
        dd++;
    }

    for(n=0;n<P52;++n)
    {
        dctrl[dd] = P52_y[n];
        dd++;
    }

    for(n=0;n<P56;++n)
    {
        dctrl[dd] = P56_x[n];
        dd++;
    }

    for(n=0;n<P58;++n)
    {
        dctrl[dd] = P58_x[n];
        dd++;
        dctrl[dd] = P58_y[n];
        dd++;
        dctrl[dd] = P58_T[n];
        dd++;
    }

    for(n=0;n<P61;++n)
    {
        dctrl[dd] = P61_x[n];
        dd++;
        dctrl[dd] = P61_y[n];
        dd++;
        dctrl[dd] = P61_z[n];
        dd++;
    }

    for(n=0;n<P62;++n)
    {
        dctrl[dd] = P62_xs[n];
        dd++;
        dctrl[dd] = P62_xe[n];
        dd++;
        dctrl[dd] = P62_ys[n];
        dd++;
        dctrl[dd] = P62_ye[n];
        dd++;
        dctrl[dd] = P62_zs[n];
        dd++;
        dctrl[dd] = P62_ze[n];
        dd++;
    }

    for(n=0;n<P63;++n)
    {
        dctrl[dd] = P63_x[n];
        dd++;
        dctrl[dd] = P63_y[n];
        dd++;
    }

    for(n=0;n<P115;++n)
    {
        dctrl[dd] = P115_x[n];
        dd++;
        dctrl[dd] = P115_y[n];
        dd++;
    }

    for(n=0;n<P64;++n)
    {
        dctrl[dd] = P64_x[n];
        dd++;
        dctrl[dd] = P64_y[n];
        dd++;
        dctrl[dd] = P64_z[n];
        dd++;
    }

    for(n=0;n<P65;++n)
    {
        dctrl[dd] = P65_x[n];
        dd++;
        dctrl[dd] = P65_y[n];
        dd++;
        dctrl[dd] = P65_z[n];
        dd++;
    }

    for(n=0;n<P66;++n)
    {
        dctrl[dd] = P66_x[n];
        dd++;
        dctrl[dd] = P66_y[n];
        dd++;
        dctrl[dd] = P66_z[n];
        dd++;
    }

    for(n=0;n<P67;++n)
    {
        dctrl[dd] = P67_x[n];
        dd++;
        dctrl[dd] = P67_y[n];
        dd++;
    }

    for(n=0;n<P68;++n)
    {
        dctrl[dd] = P68_x[n];
        dd++;
        dctrl[dd] = P68_y[n];
        dd++;
    }

    for(n=0;n<P69;++n)
    {
        dctrl[dd] = P69_x[n];
        dd++;
        dctrl[dd] = P69_y[n];
        dd++;
    }

    for(n=0;n<P81;++n)
    {
        dctrl[dd] = P81_xs[n];
        dd++;
        dctrl[dd] = P81_xe[n];
        dd++;
        dctrl[dd] = P81_ys[n];
        dd++;
        dctrl[dd] = P81_ye[n];
        dd++;
        dctrl[dd] = P81_zs[n];
        dd++;
        dctrl[dd] = P81_ze[n];
        dd++;
    }

    for(n=0;n<P85;++n)
    {
        dctrl[dd] = P85_x[n];
        dd++;
        dctrl[dd] = P85_y[n];
        dd++;
        dctrl[dd] = P85_r[n];
        dd++;
        dctrl[dd] = P85_cd[n];
        dd++;
        dctrl[dd] = P85_cm[n];
        dd++;
    }

    for(n=0;n<P88;++n)
    {
        dctrl[dd] = P88_x[n];
        dd++;
        dctrl[dd] = P88_y[n];
        dd++;
    }

    for(n=0;n<P83;++n)
    {
        dctrl[dd] = P83_x[n];
        dd++;
        dctrl[dd] = P83_y[n];
        dd++;
        dctrl[dd] = P83_D[n];
        dd++;
    }

    for(n=0;n<P84;++n)
    {
        dctrl[dd] = P84_x[n];
        dd++;
        dctrl[dd] = P84_y[n];
        dd++;
        dctrl[dd] = P84_D[n];
        dd++;
    }

    for(n=0;n<P121;++n)
    {
        dctrl[dd] = P121_x[n];
        dd++;
        dctrl[dd] = P121_y[n];
        dd++;
    }

    for(n=0;n<P123;++n)
    {
        dctrl[dd] = P123_y[n];
        dd++;
    }

    for(n=0;n<P124;++n)
    {
        dctrl[dd] = P124_x[n];
        dd++;
    }

    for(n=0;n<P125;++n)
    {
        dctrl[dd] = P125_x[n];
        dd++;
        dctrl[dd] = P125_y[n];
        dd++;
    }

    for(n=0;n<P133;++n)
    {
        dctrl[dd] = P133_y[n];
        dd++;
    }

    for(n=0;n<P134;++n)
    {
        dctrl[dd] = P134_y[n];
        dd++;
    }

    for(n=0;n<P140;++n)
    {
        dctrl[dd] = P140_x[n];
        dd++;
        dctrl[dd] = P140_y[n];
        dd++;
    }
    
    for(n=0;n<P144;++n)
    {
        dctrl[dd] = P144_xs[n];
        dd++;
        dctrl[dd] = P144_xe[n];
        dd++;
        dctrl[dd] = P144_ys[n];
        dd++;
        dctrl[dd] = P144_ye[n];
        dd++;
        ictrl[ii] = P144_n[n];
        ii++;
    }

    for(n=0;n<P145;++n)
    {
        dctrl[dd] = P145_xs[n];
        dd++;
        dctrl[dd] = P145_xe[n];
        dd++;
        dctrl[dd] = P145_ys[n];
        dd++;
        dctrl[dd] = P145_ye[n];
        dd++;
        ictrl[ii] = P145_n[n];
        ii++;
        dctrl[dd] = P145_tbegin[n];
        dd++;
        dctrl[dd] = P145_tend[n];
        dd++;
    }

    for(n=0;n<P146;++n)
    {
        dctrl[dd] = P146_y[n];
        dd++;
        dctrl[dd] = P146_tbegin[n];
        dd++;
        dctrl[dd] = P146_tend[n];
        dd++;
    }

    for(n=0;n<P147;++n)
    {
        dctrl[dd] = P147_x[n];
        dd++;
        dctrl[dd] = P147_tbegin[n];
        dd++;
        dctrl[dd] = P147_tend[n];
        dd++;
    }

    for(n=0;n<P148;++n)
    {
        dctrl[dd] = P148_x[n];
        dd++;
        dctrl[dd] = P148_y[n];
        dd++;
        dctrl[dd] = P148_tbegin[n];
        dd++;
        dctrl[dd] = P148_tend[n];
        dd++;
    }

    for(n=0;n<P184;++n)
    {
        ictrl[ii] = P184_its[n];
        ii++;
        ictrl[ii] = P184_ite[n];
        ii++;
        ictrl[ii] = P184_dit[n];
        ii++;
    }

    for(n=0;n<P167;++n)
    {
        dctrl[dd] = P167_x[n];
        dd++;
    }

    for(n=0;n<P168;++n)
    {
        dctrl[dd] = P168_x[n];
        dd++;
        dctrl[dd] = P168_zs[n];
        dd++;
        dctrl[dd] = P168_ze[n];
        dd++;
    }

    for(n=0;n<P185;++n)
    {
        dctrl[dd] = P185_ts[n];
        dd++;
        dctrl[dd] = P185_te[n];
        dd++;
        dctrl[dd] = P185_dt[n];
        dd++;
    }

    for(n=0;n<P186;++n)
    {
        dctrl[dd] = P186_tstart[n];
        dd++;
        dctrl[dd] = P186_tend[n];
        dd++;
    }

    for(n=0;n<P194;++n)
    {
        ictrl[ii] = P194_its[n];
        ii++;
        ictrl[ii] = P194_ite[n];
        ii++;
        ictrl[ii] = P194_dit[n];
        ii++;
    }

    for(n=0;n<P195;++n)
    {
        dctrl[dd] = P195_ts[n];
        dd++;
        dctrl[dd] = P195_te[n];
        dd++;
        dctrl[dd] = P195_dt[n];
        dd++;
    }

    for(n=0;n<P230;++n)
    {
        dctrl[dd] = P230_x[n];
        dd++;
    }

    for(n=0;n<P240;++n)
    {
        dctrl[dd] = P240_x[n];
        dd++;
    }

    for(n=0;n<P351;++n)
    {
        dctrl[dd] = P351_x[n];
        dd++;
        dctrl[dd] = P351_y[n];
        dd++;
    }

    for(n=0;n<P352;++n)
    {
        dctrl[dd] = P352_x[n];
        dd++;
        dctrl[dd] = P352_y[n];
        dd++;
    }

    for(n=0;n<Q61;++n)
    {
        dctrl[dd] = Q61_x[n];
        dd++;
        dctrl[dd] = Q61_y[n];
        dd++;
        dctrl[dd] = Q61_z[n];
        dd++;
        ictrl[ii] = Q61_i[n];
        ii++;
    }

    for(n=0;n<Q110;++n)
    {
        dctrl[dd] = Q110_xs[n];
        dd++;
        dctrl[dd] = Q110_xe[n];
        dd++;
        dctrl[dd] = Q110_ys[n];
        dd++;
        dctrl[dd] = Q110_ye[n];
        dd++;
        dctrl[dd] = Q110_zs[n];
        dd++;
        dctrl[dd] = Q110_ze[n];
        dd++;
    }

    for(n=0;n<Q111;++n)
    {
        dctrl[dd] = Q111_xs[n];
        dd++;
        dctrl[dd] = Q111_xe[n];
        dd++;
        dctrl[dd] = Q111_ys[n];
        dd++;
        dctrl[dd] = Q111_ye[n];
        dd++;
        dctrl[dd] = Q111_zs[n];
        dd++;
        dctrl[dd] = Q111_ze[n];
        dd++;
    }

    for(n=0;n<Q73;++n)
    {
        dctrl[dd] = Q73_val[n];
        dd++;
        dctrl[dd] = Q73_dist[n];
        dd++;
        dctrl[dd] = Q73_b[n];
        dd++;
        dctrl[dd] = Q73_x[n];
        dd++;
        dctrl[dd] = Q73_y[n];
        dd++;
    }

    for(n=0;n<S73;++n)
    {
        dctrl[dd] = S73_val[n];
        dd++;
        dctrl[dd] = S73_dist[n];
        dd++;
        dctrl[dd] = S73_b[n];
        dd++;
        dctrl[dd] = S73_x[n];
        dd++;
        dctrl[dd] = S73_y[n];
        dd++;
    }

    for(n=0;n<S74;++n)
    {
        dctrl[dd] = S74_xs[n];
        dd++;
        dctrl[dd] = S74_xe[n];
        dd++;
        dctrl[dd] = S74_ys[n];
        dd++;
        dctrl[dd] = S74_ye[n];
        dd++;
    }

    for(n=0;n<S76;++n)
    {
        dctrl[dd] = S76_xs[n];
        dd++;
        dctrl[dd] = S76_xe[n];
        dd++;
        dctrl[dd] = S76_ys[n];
        dd++;
        dctrl[dd] = S76_ye[n];
        dd++;
    }

    for(n=0;n<S216;++n)
    {
        dctrl[dd] = S216_x[n];
        dd++;
        dctrl[dd] = S216_y[n];
        dd++;
        dctrl[dd] = S216_z[n];
        dd++;
    }
    
    for(n=0;n<S75;++n)
    {
        dctrl[dd] = S75_x[n];
        dd++;
        dctrl[dd] = S75_dist[n];
        dd++;
    }

    for(n=0;n<S51;++n)
    {
        dctrl[dd] = S51_d[n];
        dd++;
        dctrl[dd] = S51_fa[n];
        dd++;
        dctrl[dd] = S51_fs[n];
        dd++;
    }

    for(n=0;n<W41;++n)
    {
        dctrl[dd] = W41_xc[n];
        dd++;
        dctrl[dd] = W41_yc[n];
        dd++;
        dctrl[dd] = W41_zs[n];
        dd++;
        dctrl[dd] = W41_ze[n];
        dd++;
        dctrl[dd] = W41_vel[n];
        dd++;
        dctrl[dd] = W41_beta[n];
        dd++;
    }

    for(n=0;n<W147;++n)
    {
        dctrl[dd] = W147_xs[n];
        dd++;
        dctrl[dd] = W147_xe[n];
        dd++;
        dctrl[dd] = W147_ys[n];
        dd++;
        dctrl[dd] = W147_ye[n];
        dd++;
        dctrl[dd] = W147_zs[n];
        dd++;
        dctrl[dd] = W147_ze[n];
        dd++;
    }

    for(n=0;n<W148;++n)
    {
        dctrl[dd] = W148_x1[n];
        dd++;
        dctrl[dd] = W148_z1[n];
        dd++;
        dctrl[dd] = W148_x2[n];
        dd++;
        dctrl[dd] = W148_z2[n];
        dd++;
        dctrl[dd] = W148_x3[n];
        dd++;
        dctrl[dd] = W148_z3[n];
        dd++;
    }

    for(n=0;n<W151;++n)
    {
        dctrl[dd] = W151_xs[n];
        dd++;
        dctrl[dd] = W151_xe[n];
        dd++;
        dctrl[dd] = W151_ys[n];
        dd++;
        dctrl[dd] = W151_ye[n];
        dd++;
        dctrl[dd] = W151_z[n];
        dd++;
    }

    for(n=0;n<W152;++n)
    {
        dctrl[dd] = W152_xs[n];
        dd++;
        dctrl[dd] = W152_xe[n];
        dd++;
        dctrl[dd] = W152_ys[n];
        dd++;
        dctrl[dd] = W152_ye[n];
        dd++;
        dctrl[dd] = W152_d[n];
        dd++;
    }

    for(n=0;n<W153;++n)
    {
        dctrl[dd] = W153_xc[n];
        dd++;
        dctrl[dd] = W153_yc[n];
        dd++;
        dctrl[dd] = W153_Lx[n];
        dd++;
        dctrl[dd] = W153_Ly[n];
        dd++;
        dctrl[dd] = W153_T[n];
        dd++;
    }

    for(n=0;n<X102;++n)
    {
        dctrl[dd] = X102_u[n];
        dd++;
        dctrl[dd] = X102_v[n];
        dd++;
        dctrl[dd] = X102_w[n];
        dd++;
    }

    for(n=0;n<X195;++n)
    {
        ictrl[ii] = X195_id[n];
        ii++;
        ictrl[ii] = X195_type[n];
        ii++;
        dctrl[dd] = X195_a[n];
        dd++;
        dctrl[dd] = X195_lambda[n];
        dd++;
        dctrl[dd] = X195_f[n];
        dd++;
        dctrl[dd] = X195_tramp[n];
        dd++;
    }
    
    for(n=0;n<X191;++n)
    {
        ictrl[ii] = X191_id[n];
        ii++;
        ictrl[ii] = X191_port[n];
        ii++;
    }
    
    for(n=0;n<X192;++n)
    {
        ictrl[ii] = X192_id[n];
        ii++;
        for(double x : {X192_t[n], X192_x[n], X192_y[n], X192_z[n]})
        {
        dctrl[dd] = x;
        dd++;
        }
    }
    
    for(n=0;n<X193;++n)
    {
        ictrl[ii] = X193_id[n];
        ii++;
        for(double x : {X193_U[n], X193_b[n], X193_D[n], X193_the[n]})
        {
        dctrl[dd] = x;
        dd++;
        }
    }
    
    for(n=0;n<X200;++n)
    {
        ictrl[ii] = X200_id[n];
        ii++;
        for(double x : {X200_s[n], X200_k[n], X200_w[n]})
        {
        dctrl[dd] = x;
        dd++;
        }
    }
    
    for(n=0;n<X201;++n)
    {
        ictrl[ii] = X201_id[n];
        ii++;
        for(double x : {X201_u[n], X201_d[n]})
        {
        dctrl[dd] = x;
        dd++;
        }
    }
    
    for(n=0;n<X202;++n)
    {
        ictrl[ii] = X202_id[n];
        ii++;
        for(double x : {X202_u[n], X202_d[n]})
        {
        dctrl[dd] = x;
        dd++;
        }
    }
    
    for(n=0;n<X203;++n)
    {
        ictrl[ii] = X203_id[n];
        ii++;
        dctrl[dd] = X203_s[n];
        dd++;
    }
    
    for(n=0;n<X204;++n)
    {
        ictrl[ii] = X204_id[n];
        ii++;
        dctrl[dd] = X204_t[n];
        dd++;
    }
    
    for(n=0;n<X208;++n)
    {
        ictrl[ii] = X208_id[n];
        ii++;
        dctrl[dd] = X208_k[n];
        dd++;
    }
    
    for(n=0;n<X209;++n)
    {
        ictrl[ii] = X209_id[n];
        ii++;
        dctrl[dd] = X209_c[n];
        dd++;
    }
    for(n=0;n<X212;++n)
    {
        ictrl[ii] = X212_id[n];
        ii++;
        dctrl[dd] = X212_c[n];
        dd++;
    }
    for(n=0;n<X213;++n)
    {
        ictrl[ii] = X213_id[n];
        ii++;
        dctrl[dd] = X213_l[n];
        dd++;
    }
    
    for(n=0;n<X194;++n)
    {
        ictrl[ii] = X194_id[n];
        ii++;
        ictrl[ii] = X194_n[n];
        ii++;
        dctrl[dd] = X194_d[n];
        dd++;
    }
    
    for(n=0;n<X199;++n)
    {
        ictrl[ii] = X199_id[n];
        ii++;
        dctrl[dd] = X199_t[n];
        dd++;
        dctrl[dd] = X199_f[n];
        dd++;
        dctrl[dd] = X199_a[n];
        dd++;
        dctrl[dd] = X199_b[n];
        dd++;
        dctrl[dd] = X199_ts[n];
        dd++;
    }

    for(n=0;n<X111;++n)
    {
        ictrl[ii] = X111_id[n];
        ii++;
        ictrl[ii] = X111_u[n];
        ii++;
        ictrl[ii] = X111_v[n];
        ii++;
        ictrl[ii] = X111_w[n];
        ii++;
        ictrl[ii] = X111_p[n];
        ii++;
        ictrl[ii] = X111_q[n];
        ii++;
        ictrl[ii] = X111_r[n];
        ii++;
    }

    for(n=0;n<X110;++n)
    {
        dctrl[dd] = X110_xs[n];
        dd++;
        dctrl[dd] = X110_xe[n];
        dd++;
        dctrl[dd] = X110_ys[n];
        dd++;
        dctrl[dd] = X110_ye[n];
        dd++;
        dctrl[dd] = X110_zs[n];
        dd++;
        dctrl[dd] = X110_ze[n];
        dd++;
    }

    for(n=0;n<X163;++n)
    {
        dctrl[dd] = X163_x1[n];
        dd++;
        dctrl[dd] = X163_y1[n];
        dd++;
        dctrl[dd] = X163_z1[n];
        dd++;
        dctrl[dd] = X163_x2[n];
        dd++;
        dctrl[dd] = X163_y2[n];
        dd++;
        dctrl[dd] = X163_z2[n];
        dd++;
        dctrl[dd] = X163_x3[n];
        dd++;
        dctrl[dd] = X163_y3[n];
        dd++;
        dctrl[dd] = X163_z3[n];
        dd++;
        dctrl[dd] = X163_x4[n];
        dd++;
        dctrl[dd] = X163_y4[n];
        dd++;
        dctrl[dd] = X163_z4[n];
        dd++;
        dctrl[dd] = X163_x5[n];
        dd++;
        dctrl[dd] = X163_y5[n];
        dd++;
        dctrl[dd] = X163_z5[n];
        dd++;
        dctrl[dd] = X163_x6[n];
        dd++;
        dctrl[dd] = X163_y6[n];
        dd++;
        dctrl[dd] = X163_z6[n];
        dd++;
    }

    for(n=0;n<X164;++n)
    {
        dctrl[dd] = X164_x1[n];
        dd++;
        dctrl[dd] = X164_y1[n];
        dd++;
        dctrl[dd] = X164_z1[n];
        dd++;
        dctrl[dd] = X164_x2[n];
        dd++;
        dctrl[dd] = X164_y2[n];
        dd++;
        dctrl[dd] = X164_z2[n];
        dd++;
        dctrl[dd] = X164_x3[n];
        dd++;
        dctrl[dd] = X164_y3[n];
        dd++;
        dctrl[dd] = X164_z3[n];
        dd++;
        dctrl[dd] = X164_x4[n];
        dd++;
        dctrl[dd] = X164_y4[n];
        dd++;
        dctrl[dd] = X164_z4[n];
        dd++;
        dctrl[dd] = X164_x5[n];
        dd++;
        dctrl[dd] = X164_y5[n];
        dd++;
        dctrl[dd] = X164_z5[n];
        dd++;
        dctrl[dd] = X164_x6[n];
        dd++;
        dctrl[dd] = X164_y6[n];
        dd++;
        dctrl[dd] = X164_z6[n];
        dd++;
        dctrl[dd] = X164_x7[n];
        dd++;
        dctrl[dd] = X164_y7[n];
        dd++;
        dctrl[dd] = X164_z7[n];
        dd++;
        dctrl[dd] = X164_x8[n];
        dd++;
        dctrl[dd] = X164_y8[n];
        dd++;
        dctrl[dd] = X164_z8[n];
        dd++;
    }

    for(n=0;n<X311;++n)
    {
        dctrl[dd] = X311_xs[n];
        dd++;
        dctrl[dd] = X311_xe[n];
        dd++;
        dctrl[dd] = X311_ys[n];
        dd++;
        dctrl[dd] = X311_ye[n];
        dd++;
        dctrl[dd] = X311_zs[n];
        dd++;
        dctrl[dd] = X311_ze[n];
        dd++;

        dctrl[dd] = X311_w[n];
        dd++;
        dctrl[dd] = X311_rho_c[n];
        dd++;
        dctrl[dd] = X311_EA[n];
        dd++;
        dctrl[dd] = X311_d[n];
        dd++;
        dctrl[dd] = X311_l[n];
        dd++;
        dctrl[dd] = X311_H[n];
        dd++;
        dctrl[dd] = X311_P[n];
        dd++;
        dctrl[dd] = X311_facT[n];
        dd++;
    }

    for(n=0;n<X312;++n)
    {
        dctrl[dd] = X311_xs[n];
        dd++;
        dctrl[dd] = X311_xe[n];
        dd++;
        dctrl[dd] = X311_ys[n];
        dd++;
        dctrl[dd] = X311_ye[n];
        dd++;
        dctrl[dd] = X311_zs[n];
        dd++;
        dctrl[dd] = X311_ze[n];
        dd++;

        dctrl[dd] = X312_k[n];
        dd++;
        dctrl[dd] = X312_T0[n];
        dd++;
    }

    if (X314 > 0)
    {
        for(n=0;n<X311;++n)
        {
            dctrl[dd] = X314_T[n];
            dd++;
        }

        for(n=0;n<X312;++n)
        {
            dctrl[dd] = X314_T[n];
            dd++;
        }
    }

    if (X315 > 0)
    {
        for(n=0;n<X311;++n)
        {
            dctrl[dd] = X315_t[n];
            dd++;
        }

        for(n=0;n<X312;++n)
        {
            dctrl[dd] = X315_t[n];
            dd++;
        }
    }

    for(n=0;n<X320;++n)
    {
        ictrl[ii] = X320_type[n];
        ii++;
    }

    for(n=0;n<X321;++n)
    {
        dctrl[dd] = X321_Sn[n];
        dd++;
        dctrl[dd] = X321_d[n];
        dd++;
        dctrl[dd] = X321_lambda[n];
        dd++;
        dctrl[dd] = X321_dk[n];
        dd++;
        dctrl[dd] = X321_rho[n];
        dd++;
        dctrl[dd] = X321_nd[n];
        dd++;
        dctrl[dd] = X321_nl[n];
        dd++;

        dctrl[dd] = X322_D[n];
        dd++;
        dctrl[dd] = X322_L[n];
        dd++;
        dctrl[dd] = X322_x0[n];
        dd++;
        dctrl[dd] = X322_y0[n];
        dd++;
        dctrl[dd] = X322_z0[n];
        dd++;
        dctrl[dd] = X322_phi[n];
        dd++;
        dctrl[dd] = X322_theta[n];
        dd++;
        dctrl[dd] = X322_psi[n];
        dd++;
    }

    for(n=0;n<X324;++n)
    {
        dctrl[dd] = X324_x[n];
        dd++;
        dctrl[dd] = X324_y[n];
        dd++;
        dctrl[dd] = X324_z[n];
        dd++;
    }

    for(n=0;n<Z11;++n)
    {
        dctrl[dd] = Z11_x[n];
        dd++;
        dctrl[dd] = Z11_y[n];
        dd++;
        dctrl[dd] = Z11_z[n];
        dd++;
        dctrl[dd] = Z11_l[n];
        dd++;
        dctrl[dd] = Z11_w[n];
        dd++;
        dctrl[dd] = Z11_t[n];
        dd++;
        dctrl[dd] = Z11_rho[n];
        dd++;
        dctrl[dd] = Z11_e[n];
        dd++;
        dctrl[dd] = Z11_ix[n];
        dd++;
        dctrl[dd] = Z11_iy[n];
        dd++;
        dctrl[dd] = Z11_iz[n];
        dd++;
        dctrl[dd] = Z11_nu[n];
        dd++;
        dctrl[dd] = Z11_n[n];
        dd++;
    }

    // NHFLOW Lagrangian particles
    ictrl[ii] = L10;
    ii++;
    ictrl[ii] = L11;
    ii++;
    ictrl[ii] = L21;
    ii++;
    ictrl[ii] = L22;
    ii++;
    ictrl[ii] = L23;
    ii++;
    dctrl[dd] = L31;
    dd++;
    ictrl[ii] = L32;
    ii++;
    dctrl[dd] = L33;
    dd++;
    dctrl[dd] = L34;
    dd++;
    ictrl[ii] = L41;
    ii++;
    dctrl[dd] = L41_u;
    dd++;
    dctrl[dd] = L41_dir;
    dd++;
    ictrl[ii] = L51;
    ii++;
    ictrl[ii] = L52;
    ii++;
    ictrl[ii] = L53;
    ii++;
    dctrl[dd] = L61;
    dd++;
    ictrl[ii] = L62;
    ii++;

    for(n=0;n<9*L21;++n)
    {
        dctrl[dd] = L21_val[n];
        dd++;
    }
    for(n=0;n<12*L22;++n)
    {
        dctrl[dd] = L22_val[n];
        dd++;
    }
    for(n=0;n<12*L23;++n)
    {
        dctrl[dd] = L23_val[n];
        dd++;
    }


    // HYDRO (R)
    ictrl[ii] = R10;
    ii++;
    ictrl[ii] = R12;
    ii++;
    ictrl[ii] = R30;
    ii++;
    ictrl[ii] = R40;
    ii++;
    ictrl[ii] = R41;
    ii++;
    ictrl[ii] = R50;
    ii++;
    dctrl[dd] = R11;
    dd++;
    dctrl[dd] = R20;
    dd++;
    dctrl[dd] = R31;
    dd++;
    dctrl[dd] = R32_Ks;
    dd++;
    dctrl[dd] = R32_psi;
    dd++;
    dctrl[dd] = R32_dth;
    dd++;
    dctrl[dd] = R90;
    dd++;
    for(n=0;n<R40;++n)
    {
        ictrl[ii] = R40_ID[n];
        ii++;
        dctrl[dd] = R40_x[n];
        dd++;
        dctrl[dd] = R40_y[n];
        dd++;
        dctrl[dd] = R40_Q[n];
        dd++;
    }
    for(n=0;n<R41;++n)
    {
        ictrl[ii] = R41_ID[n];
        ii++;
    }

    // HYDRO (R), rasters of the soil
    ictrl[ii] = R33;
    ii++;
    ictrl[ii] = R35;
    ii++;
    dctrl[dd] = R34;
    dd++;

    // HYDRO (R), catchment model
    ictrl[ii] = R100;
    ii++;
    ictrl[ii] = R106;
    ii++;
    dctrl[dd] = R101;
    dd++;
    dctrl[dd] = R102;
    dd++;
    dctrl[dd] = R103;
    dd++;
    dctrl[dd] = R104;
    dd++;
    dctrl[dd] = R105;
    dd++;
    ictrl[ii] = R107;
    ii++;
    ictrl[ii] = R108;
    ii++;
    dctrl[dd] = R109;
    dd++;
    ictrl[ii] = R110;
    ii++;
    ictrl[ii] = R120;
    ii++;
    ictrl[ii] = R130;
    ii++;

    ii_send=ii;
    dd_send=dd;
}
