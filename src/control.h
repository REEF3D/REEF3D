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
Author: Alexander Hanke
--------------------------------------------------------------------*/

#ifndef CONTROL_H_
#define CONTROL_H_

#include "resize.h"
#include <fstream>

class lexer;

class control : public virtual resize_class
{
public:
    control() = default;
    virtual ~control() = default;

protected:
    void read_control(lexer *);
    void ctrlsend();
    void ctrlrecv();
    void ini_default();
    void parse(lexer *);

private:
    void clear(char &, int &);
    void retired_key(std::ifstream &, lexer *, char, int);
    int grading_classes(lexer *);
    void read_grading(lexer *);
    void missing_parameter();

public:
    // Hydrodynamics Models
    int A10;

    // SFLOW
    int A209, A210, A211, A212, A213, A214, A225, A217, A218, A219, A220, A221, A240, A242, A243, A246, A248;
    int A251, A260;
    double A261, A262, A263, A264;
    double A222, A224, A247, A249, A244, A251_val;
    double A250;
    int A233;        // SFLOW semi-implicit: solver of the eta system (ini.cpp)
    int A234;        // SFLOW semi-implicit, coupled eta-P solve: steps a preconditioner is kept (ini.cpp)
    int A226, A229;  // SFLOW semi-implicit free surface (A226: from A 210 12 / 13, A229: from A 243; not read from ctrl.txt)
    double A227, A228, A231, A232, A235;
    int A236;  // SFLOW semi-implicit, RK predictors: stage state of fast flow (ini.cpp)
    int A270;  // SFLOW on a device: 0 CPU, 1 Metal GPU, 2 reference device, 3 reference in double (ini.cpp)
    int A500;  // NHFLOW on a device: 0 CPU, 1 Metal GPU, 2 reference device, 3 reference in double (ini.cpp)

    // FNPF
    int A302, A306, A309, A310, A311, A312, A313, A314, A316, A318, A320, A324, A328, A329, A330, A332, A334, A336, A337, A338, A339, A343, A347, A348, A358;
    double A301_1, A301_2, A303, A304, A305, A307, A308, A333, A379_1, A379_2, A404, A405, A407, A408, A409, A411, A319, A325, A326, A331, A335, A341, A342, A344, A346, A349;
    double A430;
    int A321;
    int A350, A351, A352, A357, A361, A362;
    double A354, A355, A356, A365, A366, A359, A360, A364, A369;
    int A367;
    int A370, A372, A373, A374, A378;
    double A371_u, A371_dir, A375, A376_s, A376_sc, A376_c, A377;
    double A372_xs, A372_xe, A372_ys, A372_ye;
    int A380, A385, A386, A388;
    int A390, A394, A395_dir, A395_off;
    double A391, A392_K, A392_C, A393, A396, A397_E, A397_nu, A398, A399_m, A399_A;
    int A399_seed;
    int A400, A401, A406, A412, A414;
    double A402_L, A402_C, A402_T;
    double A403, A413, A415, A416, A417;
    int A450, A453, A454, A455, A456, A460, A461, A463, A465, A466, A470;
    double A451, A452, A457, A458, A459, A462, A464, A467, A468, A469;
    double A381, A382, A383, A384_mu, A384_e, A387, A389;

    // NSEWAVE

    // NHFLOW
    int A509, A510, A511, A512, A513, A514, A515, A516, A517, A518, A519;
    int A520, A521, A524, A527, A529, A530;
    double A526, A528;
    double A531;
    int A532, A533;
    int A505, A507, A508, A534, A537, A539;  // NHFLOW hydrostatic semi-implicit free surface
    double A506, A535, A536, A538;
    int A540;
    double A541, A542, A543, A544, A545, A546;
    int A548;                          // NHFLOW semi-implicit: still water depth of a face between wet cells, 1 the smaller
    double A547_c, A547_nu0;           // NHFLOW semi-implicit: algebraic vertical eddy viscosity (A 547 c nu0)
    int A600, A602, A603, A609, A610;  // NHFLOW semi-implicit: tracers (salinity, temperature), A 600 - 610
    int A549, A611, A612, A613, A614, A620, A622, A623;
    double A614_a, A614_l, A614_x0;
    double A624, A625_am, A625_pm, A625_ah, A625_ph, A626_kmin, A626_clim, A627_c, A627_h, A549_c;  // NHFLOW semi-implicit: vertical initial profiles, density and its pressure gradient
    double *A611_z, *A611_c, *A612_z, *A612_c;
    double A621_rho0, A621_t0, A621_s0, A621_alpha, A621_beta;
    double A601_s, A601_t, A602_x1, A602_y1, A602_c1, A602_x2, A602_y2, A602_c2, A603_x1, A603_y1, A603_c1, A603_x2, A603_y2, A603_c2;
    double A604, A605_sig, A605_k0, A606_s, A606_t, A607_s, A607_t, A608;
    int A550, A551, A552;
    double A553, A554, A555, A556, A557, A558;
    double A501, A502, A503, A504;
    int A560;
    int A564, A565, A566, A567;
    int A561;
    double A562_cs, A562_nub, A563;
    int A559;
    int A570, A573, A574, A578, A580, A582;
    double A568, A571_u, A571_dir, A575, A576_s, A576_sc, A576_c, A577, A579, A595, A596, A597, A598;
    int A572;
    double A572_xs, A572_xe, A572_ys, A572_ye;
    int A581;
    double *A581_xs, *A581_xe, *A581_ys, *A581_ye, *A581_zs, *A581_ze;
    int A583;
    double *A583_xc, *A583_zc, *A583_ys, *A583_ye, *A583_r;
    int A584;
    double *A584_xc, *A584_yc, *A584_zs, *A584_ze, *A584_r;
    int A585;
    double *A585_xm1, *A585_ym1, *A585_zm1, *A585_r1, *A585_xm2, *A585_ym2, *A585_zm2, *A585_r2;
    int A586;
    double *A586_xm, *A586_ym, *A586_zm, *A586_r;
    int A587;
    double *A587_xs, *A587_xe, *A587_ys, *A587_ye, *A587_zs, *A587_ze;
    int A588;
    double *A588_xs, *A588_xe, *A588_ys, *A588_ye, *A588_zs, *A588_ze;
    int A589;
    double *A589_xs, *A589_xe, *A589_ys, *A589_ye, *A589_zs, *A589_ze;

    int A590, A591, A592, A593, A599;
    double A591_x, A591_y, A591_z;
    double A592_dx, A592_dy, A592_dz;
    double A593_x, A593_y, A593_z, A593_phi, A593_theta, A593_psi;

    // Spectral
    int A700, A701, A703, A704, A707, A710, A711, A712_xm, A712_xp, A712_ym, A712_yp, A713, A714, A720;
    int A784;
    double A702_fmin, A702_fmax, A705, A706, A708, A721_us, A721_ue, A721_xs, A721_xe, A727_x0, A727_x1, A727_y0, A727_y1, A777, A779, A782;
    int A728, A729, A730, A785, A732, A733, A740, A742, A744;
    double A731_u10, A731_dir, A734, A735, A741_alpha, A741_gamma, A743, A745;
    int A737;
    double A736_cutfr, A736_urcrit, A736_urslim;
    int A750, A751, A753, A760;
    double A752, A761;
    int A748, A770, A773, A774, A775;
    double A746, A747, A749, A771, A772, A780, A786;
    int A790, A792, A794, A796, A797, A738, A798, A799, A781, A767, A769, A776, A778, A715_k, A718, A719, A722, A783;
    int A758_m;
    int A759;
    int A758_n;
    int A762;
    double A715_th1, A715_th2;
    double A757_br;
    double A757_cds2;
    double A716_m;
    double A716_w;
    int A717;
    double A717_th1, A717_th2;
    double A763, A764;
    int A765, A766, A768, A787;
    double A788, A789;
    double A709, A791, A793, A795, A739;
    double *A760_x, *A760_y;
    double *A722_xs, *A722_ys, *A722_xe, *A722_ye, *A722_kt, *A722_kr, *A722_zc;
    int A724, A725, A726, A754, A756;
    double A723_kr, A723_pown, A755_h, A755_d, A755_n, A755_cd;
    double *A725_n, *A725_t, *A725_a, *A725_b, *A725_c, *A726_n, *A726_p;

    // NHFLOW Lagrangian particles
    int L10, L11;
    int L21, L22, L23;
    double *L21_val, *L22_val, *L23_val;
    double L31, L33, L34;
    int L32;
    int L41;
    double L41_u, L41_dir;
    int L51, L52, L53;
    double L61;
    int L62;

    // boundary conditions
    int B10, B11, B20, B21, B22, B23;
    int B30, B32, B33;
    double B31, B32_x, B32_y, B32_z;
    int B58, B60, B61, B62, B71, B75, B76, B77, B84, B85, B81, B82, B86, B87, B89, B90, B91, B92, B93, B94, B97, B98, B99, B100, B101, B105, B106, B107;
    int B136, B138, B138_1, B138_2, B139, B140, B141, B142, B143, B145, B146;
    double B141_x, B141_y, B144;
    int B180, B191, B192, B240, B241, B242, B243;
    double B29, B50, B51, B52, B53, B54, B55, B56, B57, B81_1, B81_2, B81_3, B83, B117, B118, B87_1, B87_2, B88;
    double B91_1, B91_2, B93_1, B93_2, B94_wdt, B95, B96_1, B96_2, B102, B105_1, B105_2, B105_3;
    double *B71_val, *B71_dist, *B71_b, *B71_x, *B71_y;
    double *B106_b, *B106_x, *B106_y;
    double *B107_xs, *B107_xe, *B107_ys, *B107_ye, *B107_d;

    // iowave redesign: wave sources (B 500-504) and boundary zones (B 520-524), repeatable
    int B500, B501, B502, B504, B520, B521, B524;
    int *B500_id, *B500_type;
    double *B500_H, *B500_T;
    int *B501_id;
    double *B501_dir, *B501_phase, *B501_ts, *B501_te, *B501_tramp;
    int *B502_id;
    double *B502_x, *B502_y;
    int *B504_id, *B504_seed;
    int *B520_id, *B520_method, *B520_prio;
    int *B521_id, *B521_edge;
    double *B521_s0, *B521_s1, *B521_w;
    int *B524_id, *B524_src;
    // iowave redesign: tidal / current background (B 510-514) and zone background (B 523), repeatable
    int B510, B511, B514, B515, B523;
    int B530, B530_N;                          // iowave redesign: waves on the background (B 530 mode N)
    int B529;                                  // iowave redesign: edge mass balance log every B 529 steps (0: off)
    double B526;                               // iowave: low-pass time scale [s] of the combined beach B 99 6 (0: Tp / 4 of the B 92 wave)
    double B527;                               // iowave: low-pass time scale [s] of the combined generation B 98 6 and of B 98 7 (0: Tp / 4 of the B 92 wave)
    double B528;                               // iowave: reference (peak) period [s] of the two-band absorption B 98 7 / B 99 7 (0: Tp of the B 92 wave)
    double B534_d, B534_dx, B534_fl, B534_fh;  // iowave: SIRW absorption at x- (B 98 8): gauge distance, spacing, band [Hz] (0: from B 528)
    double B535_d, B535_dx, B535_fl, B535_fh;  // iowave: SIRW absorption at x+ (B 99 8): gauge distance, spacing, band [Hz] (0: from B 528)
    int B537;                                  // iowave: mean set-down -sum a^2 k / (2 sinh 2kh) and return current of the 2nd-order irregular waves, 0 off, 1 on (FNPF, or with B 532 1)
    int B532;                                  // iowave: active beach x+ (B 99 3 / 4 / 7) absorbs the deviation from the wave theory instead of from still water, 0 off, 1 on
    int B533;                                  // iowave: NHFLOW generating edge with A 515 2 without the mean mass flux of the waves (return current), 0 off, 1 on
    int B536;                                  // iowave NHFLOW: active absorption target of the piston wavemaker, 0 shallow water (legacy), 1 linear paddle theory
    double B538_fl, B538_fh, B538_tf, B538_a;  // iowave NHFLOW: paddle absorption at x- (B 98 9): band [Hz] (0: from B 528), filter length [s] (0: 6/fl), amplification
    double B539_fl, B539_fh, B539_tf, B539_a;  // iowave NHFLOW: paddle absorption at x+ (B 99 9): band [Hz] (0: from B 528), filter length [s] (0: 6/fl), amplification
    int B531;                                  // iowave NHFLOW: 1 start with the background current of the zones (B 510-514, B 523) in the whole domain
    int *B515_id;
    double *B515_x0, *B515_y0, *B515_href;
    int *B510_id, *B510_mode;
    double *B510_dir, *B510_tramp;
    int *B511_id;
    double *B511_a, *B511_T, *B511_phase;
    int *B514_id;
    double *B514_eta0, *B514_U, *B514_V;
    int *B523_id, *B523_bg;
    int B505;
    int *B505_id, *B505_frame;  // iowave: frame of a wave source (B 505 id frame; 0: B 92 generation frame, 1: global)
    int B513;
    int *B513_id, *B513_profile;
    double *B513_par;  // iowave redesign: vertical profile of the background current (B 513 id profile par), repeatable
    int B525;
    int *B525_id;
    double *B525_Q, *B525_tramp;  // iowave redesign: discharge of a clamped discharge edge (B 525 id Q t_ramp), repeatable
    int B522;
    int *B522_id, *B522_b;  // multi-block grid: zone id on a face of block b (B 522 id b), repeatable
    int B108;
    double *B108_xs, *B108_xe, *B108_ys, *B108_ye, *B108_d;
    int B110;
    double B110_zs, B110_ze;
    double B111_zs, B111_ze;
    double B112_zs, B112_z2, B112_ze;
    int B113, B113_J, B115, B116, B119, B125, B127;
    double B114_fmin, B114_fmax, B114_f2min;
    double B120, B123, B125_y;
    int B130, B133;
    double B131, B132_s, B132_e;
    double B134, B135, B137;
    int B160, B170;
    int B181, B182, B183;
    double B181_1, B181_2, B181_3, B182_1, B182_2, B182_3, B183_1, B183_2, B183_3;
    double B191_1, B191_2, B191_3, B191_4, B192_1, B192_2, B192_3, B192_4;
    double B194_s, B194_e;

    int B200, B201, B208;
    double B201_n, B201_d50, B201_alpha, B201_beta;
    int B202, B203, B204, B205, B206, B221;
    double *B202_t, *B202_n, *B202_d50, *B202_alpha, *B202_beta;
    double B209;
    int B210;
    double *B210_xs, *B210_xe, *B210_ys, *B210_ye, *B210_zs, *B210_ze;
    int B212;
    double *B212_xc, *B212_zc, *B212_ys, *B212_ye, *B212_r;
    int B213;
    double *B213_xc, *B213_yc, *B213_zs, *B213_ze, *B213_r;
    int B214;
    double *B214_xm1, *B214_ym1, *B214_zm1, *B214_r1, *B214_xm2, *B214_ym2, *B214_zm2, *B214_r2;
    int B215;
    double *B215_xm, *B215_ym, *B215_zm, *B215_r;
    int B217;
    double *B217_xs, *B217_xe, *B217_ys, *B217_ye, *B217_zs, *B217_ze;
    int B218;
    double *B218_xs, *B218_xe, *B218_ys, *B218_ye, *B218_zs, *B218_ze;
    int B219;
    double *B219_xs, *B219_xe, *B219_ys, *B219_ye, *B219_zs, *B219_ze;

    int B230, B231, B232, B233;
    double B231_x, B231_y, B231_z;
    double B232_dx, B232_dy, B232_dz;
    double B233_x, B233_y, B233_z, B233_phi, B233_theta, B233_psi;

    double *B240_D, *B240_C, *B240_xs, *B240_xe, *B240_ys, *B240_ye, *B240_zs, *B240_ze;
    double B260, B264;
    int B265, B266, B268;
    int B270;
    double *B270_xs, *B270_xe, *B270_ys, *B270_ye, *B270_zs, *B270_ze, *B270_n, *B270_d50, *B270_alpha, *B270_beta;
    int B274;
    double *B274_xc, *B274_yc, *B274_zs, *B274_ze, *B274_r, *B274_n, *B274_d50, *B274_alpha, *B274_beta;
    int B281;
    double *B281_xs, *B281_xe, *B281_ys, *B281_ye, *B281_zs, *B281_ze, *B281_n, *B281_d50, *B281_alpha, *B281_beta;
    int B282;
    double *B282_xs, *B282_xe, *B282_ys, *B282_ye, *B282_zs, *B282_ze, *B282_n, *B282_d50, *B282_alpha, *B282_beta;
    int B291;
    double *B291_xs, *B291_xe, *B291_ys, *B291_ye, *B291_zs, *B291_ze, *B291_d, *B291_n, *B291_d50, *B291_alpha, *B291_beta;
    int B295;
    int B307, B308, B310, B311;
    double B309;
    double *B310_xs, *B310_xe, *B310_ys, *B310_ye, *B310_zs, *B310_ze, *B310_N, *B310_D, *B310_Cd;
    double *B311_xm, *B311_ym, *B311_r, *B311_zs, *B311ze, *B311_N, *B311_D, *B311_Cd;
    int B321;
    double *B321_xs, *B321_xe, *B321_ys, *B321_ye, *B321_zs, *B321_ze, *B321_N, *B321_D, *B321_Cd;
    int B322;
    double *B322_xs, *B322_xe, *B322_ys, *B322_ye, *B322_zs, *B322_ze, *B322_N, *B322_D, *B322_Cd;

    int B411, B412, B413, B414, B415, B416, B417, B418, B421, B422;
    int *B411_ID;
    double *B411_Q;
    int *B412_ID;
    double *B412_pressBC;
    int *B413_ID;
    double *B413_h;
    int *B414_ID;
    double *B414_Uio;
    int *B415_ID;
    double *B415_U, *B415_V, *B415_W;
    int *B416_ID;
    double *B416_alpha;
    int *B417_ID;
    double *B417_Nx, *B417_Ny, *B417_Nz;
    int *B418_ID;
    int *B418_pio;
    int *B421_ID, *B421_Q;
    int *B422_ID, *B422_FSF;
    int B440;
    int *B440_ID, *B440_face;
    double *B440_xs, *B440_xe, *B440_ys, *B440_ye;
    int B441;
    int *B441_ID, *B441_face;
    double *B441_xs, *B441_xe, *B441_ys, *B441_ye, *B441_zs, *B441_ze;
    int B442;
    int *B442_ID, *B442_face;
    double *B442_xm, *B442_ym, *B442_zm, *B442_r;

    // Concentration Options
    double C1, C2, C3, C4;
    double C30;
    int C10, C15, C20;
    double C50_1, C50_2;
    double C51, C52, C53, C54, C55, C56;
    double C57_1, C57_2, C57_3, C57_4;
    double C58_1, C58_2, C58_3, C58_4;
    int C75;
    double *C75_x, *C75_z, *C75_a, *C75_s, *C75_l, *C75_v;

    // discretization
    int D1, D10, D11, D12, D20, D21, D22, D23, D24, D30, D32;
    double D13;

    // Free Surface
    int F30, F35, F37, F40, F41, F44, F46, F47, F49, F50, F150, F151;
    double F38, F42, F43, F45, F48;
    int F67;     // F 41 1: the layers of cells in the air next to the water whose extended velocities are made free of divergence
    int F69;     // level set: 1 the water a step loses against a conservative transport put back locally, where the surface is curved
    double F66;  // F 41 1: a cell counts as water in the ghost fluid method from phi >= F 66 times the mean spacing
    double F51, F52, F53, F54, F55, F56;
    int F50_flag;
    double F57_1, F57_2, F57_3, F57_4;
    double F58_1, F58_2, F58_3, F58_4;
    double F59_xm, F59_ym, F59_zs, F59_ze, F59_r;
    int F60_flag;
    double F60, F61, F62, F63;
    int F64, F65;
    int F68;
    double F68_x, F68_y, F68_z;
    int F70;
    double *F70_xs, *F70_xe, *F70_ys, *F70_ye, *F70_zs, *F70_ze;
    int F71;
    double *F71_xs, *F71_xe, *F71_ys, *F71_ye, *F71_zs, *F71_ze;
    int F72;
    int F73;
    int F74;
    double *F72_xs, *F72_xe, *F72_ys, *F72_ye, *F72_h;
    int F75, F76, F77, F78, F80, F81, F83, F85, F86;
    double F79, F82, F87;

    int F88, F90;
    double F91;
    int F92;
    double F93, F94, F95;
    int F96;
    double F96_xs, F96_xe;
    int F97;
    double F97_ys, F97_ye;
    int F98;
    int F112;

    int F100;
    double F101_nx, F101_ny, F101_nz, F101_s, F101_e;

    double *F112_xs, *F112_xe, *F112_ys, *F112_ye, *F112_zs, *F112_ze;
    int F113;
    double *F113_xs, *F113_xe, *F113_ys, *F113_ye, *F113_zs, *F113_ze;
    int F114;
    double *F114_xs, *F114_xe, *F114_ys, *F114_ye, *F114_zs, *F114_ze;
    int F115;
    double *F115_xs, *F115_xe, *F115_ys, *F115_ye, *F115_zs, *F115_ze;

    int F300, F305, F310;
    double F321, F322, F323, F360, F361, F362;
    int F369, F370, F371, F374, F375, F378, F379;
    double *F369_x, *F369_z, *F369_a, *F369_s, *F369_l, *F369_v;
    double *F370_xs, *F370_xe, *F370_ys, *F370_ye, *F370_zs, *F370_ze;
    double *F371_xs, *F371_xe, *F371_ys, *F371_ye, *F371_zs, *F371_ze;
    double *F374_xc, *F374_zc, *F374_r;
    double *F375_xc, *F375_zc, *F375_r;
    double *F378_xc, *F378_yc, *F378_zc, *F378_r;
    double *F379_xc, *F379_yc, *F379_zc, *F379_r;
    double F380, F381, F382;
    int F390, F391, F394, F395, F398, F399;
    double *F390_xs, *F390_xe, *F390_ys, *F390_ye, *F390_zs, *F390_ze;
    double *F391_xs, *F391_xe, *F391_ys, *F391_ye, *F391_zs, *F391_ze;
    double *F394_xc, *F394_zc, *F394_r;
    double *F395_xc, *F395_zc, *F395_r;
    double *F398_xc, *F398_yc, *F398_zc, *F398_r;
    double *F399_xc, *F399_yc, *F399_zc, *F399_r;

    // Grid Options
    // mesh refinement (SFLOW, FNPF, NHFLOW): G 1-G 40
    double G61;
    int G1, G2, G3, G4, G5, G6, G7, G10, G60, G11, G12, G22, G23, G30, G31, G40, G43, G45, G50, G51, G52, G53, G55, G57, G58;
    int G54, *G54_b, *G54_t;  // open boundaries on the blocks 1.. of a multi-block grid: block, type (1 discharge in, 2 level out,
                              // 3 discharge time series in, 4 level time series out)
    double *G54_v;            // discharge (m3/s), water level (m) or the id of the time series file (3, 4)
    double G12_r, G13_L, G13_a, G20, G21;
    double *G10_xs, *G10_xe, *G10_ys, *G10_ye;
    int G15, G25;
    int G8;   // CFD mesh refinement: the coarse value at a fine cell of a patch edge from the level set of the coarse column
    int G14;  // SFLOW mesh refinement: the rectangles of the marked tiles (0 row by row, 1 the largest rectangle first)
    int G9;   // CFD mesh refinement: the density of the faces of a patch edge with the interface width of both levels (1 the mean, 2 that of the coarse level)
    int G17;  // CFD mesh refinement: 1 the hydrostatic columns of the patch edges start at the coarse cell above the patch (the free surface near the top of a patch)
    int G19;  // CFD mesh refinement with F 41: 1 the faces around a patch in the air take the extended velocities of the coarser level before the extension of the patch
    int G18;  // CFD mesh refinement with F 41 1: 1 the coarse value at a fine cell of a patch edge from the water cells, with the ghost values of the ghost fluid method for its neighbours in the air
    int G28;  // CFD mesh refinement: one interface width of the fluid properties on all levels (1 that of level 0, 2 that of the finest level, 3 the mean of the levels)
    int G29;  // CFD mesh refinement: 1 the pressure under the patches restricted relative to the discrete hydrostatic pressure of each grid
    double G24, G26, G27, G41, G42, G44, G46;
    int G56;              // multi-block grid: G 56 a dz given (load-balanced placement of the blocks, the cut of G 55 by load)
    double G56_a, G56_z;  // the load of a dry cell a, dz (m)
    int G47;
    int G48;
    double *G15_xs, *G15_xe, *G15_ys, *G15_ye, *G15_zs, *G15_ze;
    int G16;  // CFD mesh refinement: static boxes refined up to a given level (G 16 l xs xe ys ye zs ze)
    double *G16_l, *G16_xs, *G16_xe, *G16_ys, *G16_ye, *G16_zs, *G16_ze;
    double *G11_xs, *G11_xe, *G11_ys, *G11_ye;
    // grid
    int G501, G502, G505;

    int G540, G541;

    // Heat Options
    double H1, H2;
    int H3, H4, H9, H10, H15;
    double H4_beta1, H4_beta2, H50_1, H50_2;
    double H51, H52, H53, H54, H55, H56;
    double H57_1, H57_2, H57_3, H57_4;
    double H58_1, H58_2, H58_3, H58_4;
    int H61, H62, H63, H64, H65, H66;
    double H61_T, H62_T, H63_T, H64_T, H65_T, H66_T;

    // Initialize Options
    int I10, I11, I12, I13, I30, I40, I41, I44, I45, I56;
    double I31, I33, I34, I35;  // I 30 2 (FNPF): exposure mask smoothing length [m], coarse mask cell size [m] (< 0: automatic), diffraction spreading coefficient, angular blur [deg]
    int I32;                    // I 30 2 (FNPF): number of direction bins of the exposure masks
    int I45_count;              // I 45 <count> (> 1): the restart from REEF3D_Checkpoint/<count>, 0 the latest
    double I16_1, I16_2, I16_3, I16_4, I21, I50, I55, I58_1, I58_2;
    int I230;
    double I231, I232, I233;

    double I241;
    int I242;
    int I243, I244;
    double I244_xs, I244_xe, I244_ys, I244_ye, I245;
    int I246;

    // Numerical Options of the one-step scheme (N 40 5)
    double N56;

    // Numerical Options
    int N10, N11, N12, N13, N14, N15, N16, N17, N18, N19, N40, N45, N46, N48, N59, N63, N64, N65, N67;
    int N20, N21, N22, N23, N25, N26, N27, N28;
    double N41, N43, N44, N47, N49, N50, N52, N53, N54, N55, N57, N58, N61, N66;

    // MPI Options
    int M10, M40, M41;

    // Print options
    int P10, P12, P15, P16, P18, P19, P20, P21, P23, P24, P25, P26, P27, P28, P29, P35, P37, P38, P40, P41, P43, P44, P45, P50, P51, P52, P53, P54, P56, P57, P58, P59;
    int P61, P62, P63, P64, P65, P66, P67, P68, P69, P71, P72, P73, P74, P75, P76, P77, P78, P79, P80, P81, P82, P85, P88, P92, P101, P121, P122, P123, P124, P125, P126;
    int P144, P145, P146, P147, P148, P140, P150, P151, P152, P166, P167, P168, P180, P181, P184, P185, P186, P190, P191, P194, P195;
    double P22, P30, P34, P42;
    double *P35_ts, *P35_te, *P35_dt;
    double P43_xs, P43_xe, P43_ys, P43_ye;
    int P46, P46_is, P46_ie;
    int P47;
    int P48;        // checkpoints every P 48 steps (reefckpt)
    double P48_dt;  // and every P48_dt seconds of simulated time (P 48 N dt), 0 off
    int P49;        // the checkpoints kept (the newest), 0 all, -1 the default of the model
    double P47_ts, P47_te;
    int P160;
    double P160_ts, P160_dt, P161;
    double P170_1, P170_2, P170_3, P171_1, P171_2, P171_3, P171_4;  // P 170, P 171: statistics of an atmospheric boundary layer (les_abl_stats)
    int P162, P162_y, P162_mo, P162_d, P162_h, P162_mi;             // P 162: the start of the run (UTC) for Greenwich phases
    double *P50_x, *P50_y;
    double *P51_x, *P51_y;
    double *P52_y, *P56_x;
    double P55;
    double *P58_x, *P58_y, *P58_T;
    double *P61_x, *P61_y, *P61_z;
    double *P62_xs, *P62_ys, *P62_zs, *P62_xe, *P62_ye, *P62_ze;
    double *P63_x, *P63_y;
    double *P64_x, *P64_y, *P64_z;
    double *P65_x, *P65_y, *P65_z;
    double *P66_x, *P66_y, *P66_z;
    double *P67_x, *P67_y;
    double *P68_x, *P68_y;
    double *P69_x, *P69_y;
    double *P81_xs, *P81_xe, *P81_ys, *P81_ye, *P81_zs, *P81_ze;
    double *P85_x, *P85_y, *P85_r, *P85_cd, *P85_cm;
    int P83, P84;                                           // scour gauges: P 83 Sumer-Fredsoe incremental, P 84 sediment balance
    double *P83_x, *P83_y, *P83_D, *P84_x, *P84_y, *P84_D;  // x y and pile diameter D of each gauge
    double P86_Tw, P86_Tp, P86_cb, P86_dt;                  // P 86: statistics window, Tp, backfilling factor, output interval
    double P87_amax, P87_beta, P87_k;                       // P 87: sediment balance amplification, decay, rate coefficient
    int P89;                                                // P 89: equilibrium scour of P 83, P 84: 0 Sumer & Fredsoe 2001, 1 Hoballah Jalloul et al. 2026
    double P90_Sc, P90_u0;                                  // P 90: current-dominated limit of S_eq/D, 1.3 at Ucw = u0 rising to Sc at Ucw = 1
    double *P88_x, *P88_y;
    double P91;
    double P101_xm, P101_ym, P101_zs, P101_ze, P101_r1, P101_r2;
    int P110;
    int P187, P196;                               // P 187: FNPF scour parameters in the bed output, P 196: ambient current from scour_current.dat
    double P188_D, P188_ts, P188_T;               // P 188: structure diameter, start of the statistics, wave period (<= 0: wave input)
    double P189_U, P189_dir;                      // P 189: ambient current speed and direction (deg, towards, from the x-axis)
    double P197_d, P197_rho;                      // P 197: armour stone size and density,
    double P197_aamp, P197_kt, P197_gE, P197_nr;  // velocity amplification, kt, environmental factor gamma_E, roughness ks/D50 (REEF_Tools)
    int P193;                                     // P 193: FNPF/NHFLOW scour protection gauges
    double *P193_x, *P193_y;
    int P198;  // P 198: FNPF scour gauges
    double *P198_x, *P198_y;
    double P199_dt, P199_Tw;  // P 199: scour gauge output interval, statistics time window,
    int P199_m;               //        U_m: 0 sqrt(2) sigma_u (irregular waves), 1 maximum (regular waves)
    double P111;
    int P112, P115;
    double P113, P114;
    double *P115_x, *P115_y;
    double *P121_x, *P121_y;
    double *P123_y, *P124_x;
    double *P125_x, *P125_y;
    int P131, P133, P134;
    double *P133_y;
    double *P134_y;
    double *P140_x, *P140_y;
    double P141;
    double *P144_xs, *P144_xe, *P144_ys, *P144_ye;
    int *P144_n;
    double *P145_xs, *P145_xe, *P145_ys, *P145_ye, *P145_tbegin, *P145_tend;
    int *P145_n;
    double *P146_y, *P146_tbegin, *P146_tend;
    double *P147_x, *P147_tbegin, *P147_tend;
    double *P148_x, *P148_y, *P148_tbegin, *P148_tend;
    double *P167_x;
    double *P168_x, *P168_zs, *P168_ze;
    double P182, P183;
    int *P184_its, *P184_ite, *P184_dit;
    double *P185_ts, *P185_te, *P185_dt;
    double *P186_tstart, *P186_tend;
    double P192;
    int *P194_its, *P194_ite, *P194_dit;
    double *P195_ts, *P195_te, *P195_dt;
    int P230, P240, P250;
    int P310, P311, P351, P352;
    double *P230_x, *P240_x;
    double *P351_x, *P351_y;
    double *P352_x, *P352_y;

    // DEM
    int E10, E11, E13, E16, E21, E22, E26, E27, E28, E29, E32, E33, E35, E36;
    double E12, E14, E15, E17, E18, E19, E20, E23, E24, E25, E30, E34, E37;

    // REEF3D::HYDRO, SFLOW (A 10 2): rain-on-grid, point sources, evaporation, infiltration, roughness raster
    int R10, R12, R30, R40, R41, R50;
    double R11, R20, R31, R32_Ks, R32_psi, R32_dth, R90;
    int R33, R35;                      // HYDRO: infiltration and sealed fraction from rasters
    double R34;                        // HYDRO: sealed fraction
    int R100, R106, R107, R108, R110;  // HYDRO catchment model
    double R101, R102, R103, R104, R105, R109;
    int *R40_ID, *R41_ID;
    double *R40_x, *R40_y, *R40_Q;

    // Particles
    int Q10;
    int Q11;
    int Q12;
    int Q13;

    int Q24;
    int Q29;

    double Q14;
    double Q15;
    double Q16;
    double Q17;
    double Q18;
    double Q26;
    int Q19, Q27, Q28, Q44, Q50, Q51, Q52, Q57, Q58, Q67, Q68, Q69;
    double Q32, Q33, Q34, Q35, Q36, Q37, Q38;

    double Q25, Q30, Q45, Q53, Q54, Q55, Q56, Q59, Q60, Q62, Q63, Q64, Q65, Q66, Q70, Q75, Q76, Q77;
    int Q72, Q74, Q78, Q79;
    int Q85;
    int Q86;
    int Q87;
    double Q88;
    double Q89;
    int Q90;
    double Q91;
    double Q85_xs, Q85_xe, Q85_ys, Q85_ye, Q85_zs, Q85_ze;
    double Q41;
    int Q61, *Q61_i;
    double *Q61_x, *Q61_y, *Q61_z;
    int Q73;
    double *Q73_val, *Q73_dist, *Q73_b, *Q73_x, *Q73_y;

    int Q110;
    double *Q110_xs, *Q110_xe, *Q110_ys, *Q110_ye, *Q110_zs, *Q110_ze;
    int Q111;
    double *Q111_xs, *Q111_xe, *Q111_ys, *Q111_ye, *Q111_zs, *Q111_ze;

    int Q180;
    int Q181;
    double Q182;

    // Sediment Transport
    int S10, S11, S12, S15, S16, S25, S27, S28, S29, S31, S32, S33, S34, S36, S37, S38, S41, S42, S43, S44, S50, S61, S62, S73, S74, S75, S76, S77, S78, S80, S84, S85, S86, S95, S90, S91, S94, S100, S101, S49, S51, S54, S56, S59, S110, S115, S116, S118, S119, S120, S125, S127, S129, S134, S145, S150;
    double S13, S14, S17, S18, S19, S20, S21, S22, S23, S24, S26_a, S26_b, S30, S35, S39, S40, S45, S46, S47, S48, S57, S71, S72, S81, S82, S87, S88, S89, S96, S97, S98, S64, S65, S67, S92, S93, S102, S103, S104, S52, S53, S55, S58, S59_phi, S63, S70, S111, S112, S113, S114, S117, S121, S122, S123, S124, S126, S128, S130, S131, S132, S133, S135, S136, S137, S138, S139, S142, S143, S144, S146, S140, S141, S151, S152, S153, S154, S155, S156, S157, S158, S159;
    double S29_ts, S29_te, S29_dts, S29_dte;
    double *S73_val, *S73_dist, *S73_b, *S73_x, *S73_y;
    double *S74_xs, *S74_xe, *S74_ys, *S74_ye;
    double *S76_xs, *S76_xe, *S76_ys, *S76_ye;  // S 76: boxes whose bed is held, their cells carry the bed load (sediment supply)
    double *S75_x, *S75_dist;
    double *S51_d, *S51_fa, *S51_fs;
    int S68, S69;
    double S77_xs, S77_xe;
    double S105;  // S 105: ramp time [s] of the morphological factor after the sediment start
    // soil stress model (CFD, S 200 - S 217)
    int S200, S211, S212, S214_n, S215, S216, S217;
    double S201, S202_hh, S202_vh, S203_O, S203_L, S204_x, S204_y, S204_z, S205, S206, S207, S208, S209, S210, S213, S214_tol;
    double S217_p0, S217_L, S217_T;
    double *S216_x, *S216_y, *S216_z;

    // Turbulence
    int T10, T12, T21, T33, T34, T36, T39, T41, T45;
    double T23, T31, T37, T38, T42, T44, T46_I, T46_L;

    // Waterflow
    double W1, W2, W3, W4, W5, W6, W7, W10, W_fb;
    int W11, W12, W13, W14, W15, W16;
    double W11_u, W11_v, W11_w, W12_u, W12_v, W12_w, W13_u, W13_v, W13_w, W14_u, W14_v, W14_w, W15_u, W15_v, W15_w, W16_u, W16_v, W16_w;
    double W20, W21, W22, W31, W33, W34, W35, W36, W29_x, W29_y, W29_z;
    int W30, W32;
    int W41;
    double *W41_xc, *W41_yc, *W41_zs, *W41_ze, *W41_vel, *W41_beta;
    double W50;
    int W50_air;
    int W90;
    double W95, W96, W97, W98;
    int W101;
    double W102_c, W102_phi;
    double W103, W104;
    double W105_tau_00;
    double W105_C_total;
    double W105_C_kaolinite_chlorite;
    double W105_C_illite;
    double W105_C_montmorillonite;
    double W106_b;
    double W106_m_y;
    double W107_mu_min;
    double W107_delta;
    double W107_mu_0;
    double W108_a_2;
    int W110, W111;
    double W112;
    // depth-integrated rheology (rheology core, SFLOW)
    int W120;
    double W121;
    double W122;
    double W123_z1, W123_z2, W123_z3, W123_beta, W123_L;
    double W124_ds, W124_d2, W124_I0, W124_d, W124_phis;
    double W125_tauy, W125_K, W125_n;
    int W126;
    double W127_lambda, W127_lambdah, W127_D;
    int W128;
    int W129;
    // local rheology (rheology core, CFD)
    int W130, W131;
    double W132;
    double W133_min, W133_max;
    double W134;
    double W135_dw, W135_b;
    double W136_S0, W136_v;
    // three-phase slide model (CFD): slide fraction alpha_s, water/air level set, pore pressure
    int W140;
    double W141, W142;
    int W143;
    double W144_lambda, W144_k, W144_beta;
    double W145_phi0, W145_K3, W145_phic;
    double W146_J0, W146_aK;
    int W147;
    double *W147_xs, *W147_xe, *W147_ys, *W147_ye, *W147_zs, *W147_ze;
    int W148;
    double *W148_x1, *W148_z1, *W148_x2, *W148_z2, *W148_x3, *W148_z3;
    int W149;
    // two-layer landslide: depth-averaged slide layer under the water (SFLOW, slide2D)
    int W150, W151, W152, W153, W159, W161, W163;
    double *W151_xs, *W151_xe, *W151_ys, *W151_ye, *W151_z;
    double *W152_xs, *W152_xe, *W152_ys, *W152_ye, *W152_d;
    double *W153_xc, *W153_yc, *W153_Lx, *W153_Ly, *W153_T;
    double W154, W155, W156, W157, W158, W160_u, W160_v, W162, W164;
    // atmospheric forcing (met_provider, met_forcing)
    int W200, W205, W207, W208, W210, W211, W215, W218, W219, W220_n, W220_v, W222, W223, W225, W226, W227, W229;
    double W201_u, W201_dir, W202, W203, W204, W205_lon, W205_lat, W205_rot, W206_x, W206_y, W209, W212, W213, W214, W216, W217, W228;
    double W221_w, W221_t, W222_r1, W222_r2, W224;

    // 6DOF
    int X10, X12, X13, X14, X15, X16, X19, X11_u, X11_v, X11_w, X11_p, X11_q, X11_r, X21, X22, X23, X24, X31, X32, X33, X34, X38;
    int X39, X40, X45, X46, X48, X49, X50, X60, X110, X120, X131, X132, X133;
    int X100, X101, X102, X103, X141, X142, X143, X153, X170, X171, X172;
    int X180, X181, X182, X183, X210, X211;
    int X111;
    int *X111_id, *X111_u, *X111_v, *X111_w, *X111_p, *X111_q, *X111_r;
    int X310, X311, X312, X313, X314, X315, X320, X321;
    int X20;
    double X21_d, X22_m;
    double X16_n, X16_d50, X16_alpha, X16_beta;
    double X23_x, X23_y, X23_z;
    double X24_Ix, X24_Iy, X24_Iz;
    double X25_Cp, X25_Cq, X25_Cr;
    double X26_Cu, X26_Cv, X26_Cw;
    double X17, X18;
    double X47;
    int X47_n;
    int X27, X28;
    double X29_d, X29_a;
    double X30;
    int X35, X36, X37;
    double X41, X42, X43, X44;
    double X100_x, X100_y, X100_z;
    double X101_phi, X101_theta, X101_psi;
    double *X102_u, *X102_v, *X102_w;
    double X103_p, X103_q, X103_r;
    double *X110_xs, *X110_xe, *X110_ys, *X110_ye, *X110_zs, *X110_ze;
    double X120_rad, X120_xc, X120_yc, X120_zc;
    double X131_rad, X131_h, X131_xc, X131_yc, X131_zc;
    double X132_rad, X132_h, X132_xc, X132_yc, X132_zc;
    double X133_rad, X133_h, X133_xc, X133_yc, X133_zc;
    double X153_xs, X153_xe, X153_ys, X153_ye, X153_zs, X153_ze;
    int X163;
    double *X163_x1, *X163_y1, *X163_z1;
    double *X163_x2, *X163_y2, *X163_z2;
    double *X163_x3, *X163_y3, *X163_z3;
    double *X163_x4, *X163_y4, *X163_z4;
    double *X163_x5, *X163_y5, *X163_z5;
    double *X163_x6, *X163_y6, *X163_z6;
    int X164;
    double *X164_x1, *X164_y1, *X164_z1;
    double *X164_x2, *X164_y2, *X164_z2;
    double *X164_x3, *X164_y3, *X164_z3;
    double *X164_x4, *X164_y4, *X164_z4;
    double *X164_x5, *X164_y5, *X164_z5;
    double *X164_x6, *X164_y6, *X164_z6;
    double *X164_x7, *X164_y7, *X164_z7;
    double *X164_x8, *X164_y8, *X164_z8;
    double X170_xs, X170_xe, X170_ys, X170_ye, X170_zs, X170_ze;
    double X171_xs, X171_xe, X171_ys, X171_ye, X171_zs, X171_z1, X171_ze;
    double X172_xs, X172_xe, X172_ys, X172_ye, X172_zs, X172_z1, X172_z2, X172_ze;
    double X181_x, X181_y, X181_z;
    double X182_dx, X182_dy, X182_dz;
    double X183_x, X183_y, X183_z, X183_phi, X183_theta, X183_psi;
    int X184, X185, X188, X189, X190;
    int X195, X196;
    int *X195_id, *X195_type;
    double *X195_a, *X195_lambda, *X195_f, *X195_tramp;
    int X191;
    int *X191_id, *X191_port;
    int X192, X193;
    int *X192_id, *X193_id;
    double *X192_t, *X192_x, *X192_y, *X192_z;
    double *X193_U, *X193_b, *X193_D, *X193_the;
    int X200, *X200_id;
    double *X200_s, *X200_k, *X200_w;
    int X201, *X201_id;
    double *X201_u, *X201_d;
    int X202, *X202_id;
    double *X202_u, *X202_d;
    int X203, *X203_id;
    double *X203_s;
    int X204, *X204_id;
    double *X204_t;
    int X208, *X208_id;
    double *X208_k;
    int X209, *X209_id;
    double *X209_c;
    int X194;
    int *X194_id, *X194_n;
    double *X194_d;
    int X199;
    int *X199_id;
    double *X199_t, *X199_f, *X199_a, *X199_b, *X199_ts;
    double X197;
    int X198;
    double X198_c;
    double X179, X186, X187;
    int X205;
    int X206, X207;
    double X206_ts, X206_te, X207_ts, X207_te;
    double X210_u, X210_v, X210_w;
    double X211_p, X211_q, X211_r;
    int X240;
    double X241, X242_x, X242_y, X242_z, X243;
    double *X311_xs, *X311_xe, *X311_ys, *X311_ye, *X311_zs, *X311_ze;
    double *X311_w, *X311_rho_c, *X311_EA, *X311_d, *X311_l, *X311_H, *X311_P, *X311_facT;
    double *X312_k, *X312_T0;
    double *X314_T, *X315_t;
    int *X320_type;
    double *X321_Sn, *X321_d, *X321_lambda, *X321_dk, *X321_rho, *X321_nd, *X321_nl;
    double *X322_D, *X322_L, *X322_x0, *X322_y0, *X322_z0, *X322_phi, *X322_theta, *X322_psi;
    int X324;
    int X326, X327, X328;
    int X330;
    int X340;
    int X350;
    double X323_m, X323_d, X323_l;
    double *X324_x, *X324_y, *X324_z;
    double X325_dt, X325_relX, X325_relY, X325_relZ;
    int X400;
    double X401_p0, X401_cl, X401_cb, X401_a;
    int X410;
    int X411;
    int X402;
    int X500, X501, X502, X503, X504;
    double X501_ax, X501_ay, X501_az, X501_xa, X501_ya, X501_za;
    double X502_B;
    double X503_K, X503_B;
    double X504_qmin, X504_qmax, X504_K, X504_C;
    int X505, X506, X507, X508;
    double X505_Fmax, X505_Pmax;
    double X506_T, X506_C;
    double X507_t, X507_K, X507_C;
    double X508_t;
    int X510;
    double X510_B, X510_Fc, X510_veps;

    // FSI
    int Z10, Z11, Z20, Z30, Z40;
    double Z21, Z31;
    double *Z11_x, *Z11_y, *Z11_z, *Z11_l, *Z11_w, *Z11_t, *Z11_rho, *Z11_e, *Z11_ix, *Z11_iy, *Z11_iz, *Z11_nu, *Z11_n;
    double Z12_ckx, Z12_cky, Z12_ckz, Z12_cdx, Z12_cdy, Z12_cdz;

    // Grid
    int Y40, Y60, Y71, Y72, Y73, Y74;

    // Test options
    int Y1, Y2, Y3, Y4;

    int *ictrl;
    double *dctrl;
    const int ctrlsize = 22500;

protected:
    int dd_send, dd_recv;
    int ii_send, ii_recv;
};
#endif
