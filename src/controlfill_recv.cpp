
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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"control.h"

void control::ctrlrecv()
{
    int n;

    int ii,dd;

    ii=dd=0;

    A10 = ictrl[ii];
    ii++;
    A209 = ictrl[ii];
    ii++;
    A210 = ictrl[ii];
    ii++;
    A211 = ictrl[ii];
    ii++;
    A212 = ictrl[ii];
    ii++;
    A213 = ictrl[ii];
    ii++;
    A214 = ictrl[ii];
    ii++;
    A225 = ictrl[ii];
    ii++;
    A217 = ictrl[ii];
    ii++;
    A218 = ictrl[ii];
    ii++;
    A219 = ictrl[ii];
    ii++;
    A220 = ictrl[ii];
    ii++;
    A221 = ictrl[ii];
    ii++;
    A222 = dctrl[dd];
    dd++;
    A224 = dctrl[dd];
    dd++;
    A240 = ictrl[ii];
    ii++;
    A242 = ictrl[ii];
    ii++;
    A243 = ictrl[ii];
    ii++;
    A244 = dctrl[dd];
    dd++;
    A246 = ictrl[ii];
    ii++;
    A247 = dctrl[dd];
    dd++;
    A248 = ictrl[ii];
    ii++;
    A249 = dctrl[dd];
    dd++;
    A250 = dctrl[dd];
    dd++;
    A226 = ictrl[ii];
    ii++;
    A227 = dctrl[dd];
    dd++;
    A228 = dctrl[dd];
    dd++;
    A229 = ictrl[ii];
    ii++;
    A233 = ictrl[ii];
    ii++;
    A234 = ictrl[ii];
    ii++;
    A231 = dctrl[dd];
    dd++;
    A232 = dctrl[dd];
    dd++;
    A235 = dctrl[dd];
    dd++;
    A236 = ictrl[ii];
    ii++;
    A237 = ictrl[ii];
    ii++;
    A238 = ictrl[ii];
    ii++;
    A239 = ictrl[ii];
    ii++;
    A245 = ictrl[ii];
    ii++;
    A251 = ictrl[ii];
    ii++;
    A251_val = dctrl[dd];
    dd++;
    A260 = ictrl[ii];
    ii++;
    A261 = dctrl[dd];
    dd++;
    A262 = dctrl[dd];
    dd++;
    A263 = dctrl[dd];
    dd++;
    A264 = dctrl[dd];
    dd++;
    G1 = ictrl[ii];
    ii++;
    G2 = ictrl[ii];
    ii++;
    G3 = ictrl[ii];
    ii++;
    G20 = dctrl[dd];
    dd++;
    G61 = dctrl[dd];
    dd++;
    G4 = ictrl[ii];
    ii++;
    G10 = ictrl[ii];
    ii++;
    G11 = ictrl[ii];
    ii++;
    G15 = ictrl[ii];
    ii++;
    G16 = ictrl[ii];
    ii++;
    G12 = ictrl[ii];
    ii++;
    G12_r = dctrl[dd];
    dd++;
    G13_L = dctrl[dd];
    dd++;
    G13_a = dctrl[dd];
    dd++;
    G5 = ictrl[ii];
    ii++;
    G6 = ictrl[ii];
    ii++;
    G21 = dctrl[dd];
    dd++;
    G30 = ictrl[ii];
    ii++;
    G22 = ictrl[ii];
    ii++;
    G23 = ictrl[ii];
    ii++;
    G24 = dctrl[dd];
    dd++;
    G25 = ictrl[ii];
    ii++;
    G29 = ictrl[ii];
    ii++;
    G26 = dctrl[dd];
    dd++;
    G27 = dctrl[dd];
    dd++;
    G41 = dctrl[dd];
    dd++;
    G42 = dctrl[dd];
    dd++;
    G44 = dctrl[dd];
    dd++;
    G46 = dctrl[dd];
    dd++;
    G47 = ictrl[ii];
    ii++;
    G48 = ictrl[ii];
    ii++;
    G40 = ictrl[ii];
    ii++;
    G43 = ictrl[ii];
    ii++;
    G45 = ictrl[ii];
    ii++;
    G50 = ictrl[ii];
    ii++;
    G31 = ictrl[ii];
    ii++;
    G51 = ictrl[ii];
    ii++;
    G52 = ictrl[ii];
    ii++;
    G55 = ictrl[ii];
    ii++;
    G57 = ictrl[ii];
    ii++;
    G58 = ictrl[ii];
    ii++;
    G56 = ictrl[ii];
    ii++;
    G56_a = dctrl[dd];
    dd++;
    G56_z = dctrl[dd];
    dd++;
    G53 = ictrl[ii];
    ii++;
    G54 = ictrl[ii];
    ii++;
    G7 = ictrl[ii];
    ii++;
    G8 = ictrl[ii];
    ii++;
    G9 = ictrl[ii];
    ii++;
    G17 = ictrl[ii];
    ii++;
    G18 = ictrl[ii];
    ii++;
    G19 = ictrl[ii];
    ii++;
    G14 = ictrl[ii];
    ii++;
    G60 = ictrl[ii];
    ii++;

    A305 = dctrl[dd];
    dd++;
    A301_1 = dctrl[dd];
    dd++;
    A301_2 = dctrl[dd];
    dd++;
    A302 = ictrl[ii];
    ii++;
    A303 = dctrl[dd];
    dd++;
    A333 = dctrl[dd];
    dd++;
    A379_1 = dctrl[dd];
    dd++;
    A379_2 = dctrl[dd];
    dd++;
    A405 = dctrl[dd];
    dd++;
    A404 = dctrl[dd];
    dd++;
    A407 = dctrl[dd];
    dd++;
    A408 = dctrl[dd];
    dd++;
    A409 = dctrl[dd];
    dd++;
    A411 = dctrl[dd];
    dd++;
    A304 = dctrl[dd];
    dd++;
    A306 = ictrl[ii];
    ii++;
    A307 = dctrl[dd];
    dd++;
    A308 = dctrl[dd];
    dd++;
    A309 = ictrl[ii];
    ii++;
    A310 = ictrl[ii];
    ii++;
    A311 = ictrl[ii];
    ii++;
    A312 = ictrl[ii];
    ii++;
    A313 = ictrl[ii];
    ii++;
    A314 = ictrl[ii];
    ii++;
    A316 = ictrl[ii];
    ii++;
    A318 = ictrl[ii];
    ii++;
    A319 = dctrl[dd];
    dd++;
    A320 = ictrl[ii];
    ii++;
    A324 = ictrl[ii];
    ii++;
    A325 = dctrl[dd];
    dd++;
    A430 = dctrl[dd];
    dd++;
    A321 = ictrl[ii];
    ii++;
    A328 = ictrl[ii];
    ii++;
    A329 = ictrl[ii];
    ii++;
    A330 = ictrl[ii];
    ii++;
    A331 = dctrl[dd];
    dd++;
    A332 = ictrl[ii];
    ii++;
    A334 = ictrl[ii];
    ii++;
    A335 = dctrl[dd];
    dd++;
    A336 = ictrl[ii];
    ii++;
    A326 = dctrl[dd];
    dd++;
    A337 = ictrl[ii];
    ii++;
    A338 = ictrl[ii];
    ii++;
    A339 = ictrl[ii];
    ii++;
    A358 = ictrl[ii];
    ii++;
    A341 = dctrl[dd];
    dd++;
    A342 = dctrl[dd];
    dd++;
    A343 = ictrl[ii];
    ii++;
    A344 = dctrl[dd];
    dd++;
    A346 = dctrl[dd];
    dd++;
    A347 = ictrl[ii];
    ii++;
    A348 = ictrl[ii];
    ii++;
    A349 = dctrl[dd];
    dd++;
    A350 = ictrl[ii];
    ii++;
    A351 = ictrl[ii];
    ii++;
    A352 = ictrl[ii];
    ii++;
    A354 = dctrl[dd];
    dd++;
    A355 = dctrl[dd];
    dd++;
    A356 = dctrl[dd];
    dd++;
    A357 = ictrl[ii];
    ii++;
    A361 = ictrl[ii];
    ii++;
    A362 = ictrl[ii];
    ii++;
    A365 = dctrl[dd];
    dd++;
    A366 = dctrl[dd];
    dd++;
    A359 = dctrl[dd];
    dd++;
    A360 = dctrl[dd];
    dd++;
    A364 = dctrl[dd];
    dd++;
    A369 = dctrl[dd];
    dd++;
    A367 = ictrl[ii];
    ii++;
    A370 = ictrl[ii];
    ii++;
    A371_u = dctrl[dd];
    dd++;
    A371_dir = dctrl[dd];
    dd++;
    A372 = ictrl[ii];
    ii++;
    A372_xs = dctrl[dd];
    dd++;
    A372_xe = dctrl[dd];
    dd++;
    A372_ys = dctrl[dd];
    dd++;
    A372_ye = dctrl[dd];
    dd++;
    A373 = ictrl[ii];
    ii++;
    A374 = ictrl[ii];
    ii++;
    A375 = dctrl[dd];
    dd++;
    A376_s = dctrl[dd];
    dd++;
    A376_sc = dctrl[dd];
    dd++;
    A376_c = dctrl[dd];
    dd++;
    A377 = dctrl[dd];
    dd++;
    A378 = ictrl[ii];
    ii++;
    A380 = ictrl[ii];
    ii++;
    A381 = dctrl[dd];
    dd++;
    A382 = dctrl[dd];
    dd++;
    A383 = dctrl[dd];
    dd++;
    A384_mu = dctrl[dd];
    dd++;
    A384_e = dctrl[dd];
    dd++;
    A385 = ictrl[ii];
    ii++;
    A386 = ictrl[ii];
    ii++;
    A387 = dctrl[dd];
    dd++;
    A388 = ictrl[ii];
    ii++;
    A389 = dctrl[dd];
    dd++;
    A390 = ictrl[ii];
    ii++;
    A391 = dctrl[dd];
    dd++;
    A392_K = dctrl[dd];
    dd++;
    A392_C = dctrl[dd];
    dd++;
    A393 = dctrl[dd];
    dd++;
    A394 = ictrl[ii];
    ii++;
    A395_dir = ictrl[ii];
    ii++;
    A395_off = ictrl[ii];
    ii++;
    A396 = dctrl[dd];
    dd++;
    A397_E = dctrl[dd];
    dd++;
    A397_nu = dctrl[dd];
    dd++;
    A398 = dctrl[dd];
    dd++;
    A399_m = dctrl[dd];
    dd++;
    A399_A = dctrl[dd];
    dd++;
    A399_seed = ictrl[ii];
    ii++;
    A406 = ictrl[ii];
    ii++;
    A412 = ictrl[ii];
    ii++;
    A414 = ictrl[ii];
    ii++;
    A400 = ictrl[ii];
    ii++;
    A401 = ictrl[ii];
    ii++;
    A402_L = dctrl[dd];
    dd++;
    A402_C = dctrl[dd];
    dd++;
    A402_T = dctrl[dd];
    dd++;
    A403 = dctrl[dd];
    dd++;
    A413 = dctrl[dd];
    dd++;
    A415 = dctrl[dd];
    dd++;
    A416 = dctrl[dd];
    dd++;
    A417 = dctrl[dd];
    dd++;
    A418_Hs = dctrl[dd];
    dd++;
    A418_Tp = dctrl[dd];
    dd++;

    A450 = ictrl[ii];
    ii++;
    A451 = dctrl[dd];
    dd++;
    A452 = dctrl[dd];
    dd++;
    A453 = ictrl[ii];
    ii++;
    A454 = ictrl[ii];
    ii++;
    A455 = ictrl[ii];
    ii++;
    A456 = ictrl[ii];
    ii++;
    A457 = dctrl[dd];
    dd++;
    A458 = dctrl[dd];
    dd++;
    A459 = dctrl[dd];
    dd++;
    A460 = ictrl[ii];
    ii++;
    A461 = ictrl[ii];
    ii++;
    A462 = dctrl[dd];
    dd++;
    A463 = ictrl[ii];
    ii++;
    A464 = dctrl[dd];
    dd++;
    A465 = ictrl[ii];
    ii++;
    A466 = ictrl[ii];
    ii++;
    A467 = dctrl[dd];
    dd++;
    A468 = dctrl[dd];
    dd++;
    A469 = dctrl[dd];
    dd++;
    A470 = ictrl[ii];
    ii++;

    A509 = ictrl[ii];
    ii++;
    A510 = ictrl[ii];
    ii++;
    A511 = ictrl[ii];
    ii++;
    A512 = ictrl[ii];
    ii++;
    A513 = ictrl[ii];
    ii++;
    A514 = ictrl[ii];
    ii++;
    A515 = ictrl[ii];
    ii++;
    A516 = ictrl[ii];
    ii++;
    A517 = ictrl[ii];
    ii++;
    A518 = ictrl[ii];
    ii++;
    A519 = ictrl[ii];
    ii++;
    A520 = ictrl[ii];
    ii++;
    A521 = ictrl[ii];
    ii++;
    A524 = ictrl[ii];
    ii++;
    A526 = dctrl[dd];
    dd++;
    A527 = ictrl[ii];
    ii++;
    A529 = ictrl[ii];
    ii++;
    A530 = ictrl[ii];
    ii++;
    A528 = dctrl[dd];
    dd++;
    A531 = dctrl[dd];
    dd++;
    A532 = ictrl[ii];
    ii++;
    A533 = ictrl[ii];
    ii++;
    A534 = ictrl[ii];
    ii++;
    A535 = dctrl[dd];
    dd++;
    A536 = dctrl[dd];
    dd++;
    A537 = ictrl[ii];
    ii++;
    A538 = dctrl[dd];
    dd++;
    A506 = dctrl[dd];
    dd++;
    A539 = ictrl[ii];
    ii++;
    A540 = ictrl[ii];
    ii++;
    A507 = ictrl[ii];
    ii++;
    A508 = ictrl[ii];
    ii++;
    A505 = ictrl[ii];
    ii++;
    A544 = dctrl[dd];
    dd++;
    A546 = dctrl[dd];
    dd++;
    A547_c = dctrl[dd];
    dd++;
    A547_nu0 = dctrl[dd];
    dd++;
    A548 = ictrl[ii];
    ii++;
    A600 = ictrl[ii];
    ii++;
    A602 = ictrl[ii];
    ii++;
    A603 = ictrl[ii];
    ii++;
    A609 = ictrl[ii];
    ii++;
    A610 = ictrl[ii];
    ii++;
    A630 = ictrl[ii];
    ii++;
    A611 = ictrl[ii];
    ii++;
    A612 = ictrl[ii];
    ii++;
    A620 = ictrl[ii];
    ii++;
    A622 = ictrl[ii];
    ii++;
    A613 = ictrl[ii];
    ii++;
    A614 = ictrl[ii];
    ii++;
    A623 = ictrl[ii];
    ii++;
    A549 = ictrl[ii];
    ii++;
    A624 = dctrl[dd];
    dd++;
    A625_am = dctrl[dd];
    dd++;
    A625_pm = dctrl[dd];
    dd++;
    A625_ah = dctrl[dd];
    dd++;
    A625_ph = dctrl[dd];
    dd++;
    A626_kmin = dctrl[dd];
    dd++;
    A626_clim = dctrl[dd];
    dd++;
    A627_c = dctrl[dd];
    dd++;
    A627_h = dctrl[dd];
    dd++;
    A549_c = dctrl[dd];
    dd++;
    A621_rho0 = dctrl[dd];
    dd++;
    A621_t0 = dctrl[dd];
    dd++;
    A621_s0 = dctrl[dd];
    dd++;
    A621_alpha = dctrl[dd];
    dd++;
    A621_beta = dctrl[dd];
    dd++;
    A614_a = dctrl[dd];
    dd++;
    A614_l = dctrl[dd];
    dd++;
    A614_x0 = dctrl[dd];
    dd++;
    A615 = dctrl[dd];
    dd++;
    A601_s = dctrl[dd];
    dd++;
    A601_t = dctrl[dd];
    dd++;
    A602_x1 = dctrl[dd];
    dd++;
    A602_y1 = dctrl[dd];
    dd++;
    A602_c1 = dctrl[dd];
    dd++;
    A602_x2 = dctrl[dd];
    dd++;
    A602_y2 = dctrl[dd];
    dd++;
    A602_c2 = dctrl[dd];
    dd++;
    A603_x1 = dctrl[dd];
    dd++;
    A603_y1 = dctrl[dd];
    dd++;
    A603_c1 = dctrl[dd];
    dd++;
    A603_x2 = dctrl[dd];
    dd++;
    A603_y2 = dctrl[dd];
    dd++;
    A603_c2 = dctrl[dd];
    dd++;
    A604 = dctrl[dd];
    dd++;
    A605_sig = dctrl[dd];
    dd++;
    A605_k0 = dctrl[dd];
    dd++;
    A606_s = dctrl[dd];
    dd++;
    A606_t = dctrl[dd];
    dd++;
    A607_s = dctrl[dd];
    dd++;
    A607_t = dctrl[dd];
    dd++;
    A608 = dctrl[dd];
    dd++;
    A545 = dctrl[dd];
    dd++;
    A541 = dctrl[dd];
    dd++;
    A542 = dctrl[dd];
    dd++;
    A543 = dctrl[dd];
    dd++;
    A550 = ictrl[ii];
    ii++;
    A551 = ictrl[ii];
    ii++;
    A552 = ictrl[ii];
    ii++;
    A553 = dctrl[dd];
    dd++;
    A554 = dctrl[dd];
    dd++;
    A555 = dctrl[dd];
    dd++;
    A556 = dctrl[dd];
    dd++;
    A557 = dctrl[dd];
    dd++;
    A558 = dctrl[dd];
    dd++;
    A501 = dctrl[dd];
    dd++;
    A502 = dctrl[dd];
    dd++;
    A503 = dctrl[dd];
    dd++;
    A504 = dctrl[dd];
    dd++;
    A560 = ictrl[ii];
    ii++;
    A564 = ictrl[ii];
    ii++;
    A565 = ictrl[ii];
    ii++;
    A566 = ictrl[ii];
    ii++;
    A567 = ictrl[ii];
    ii++;
    A568 = dctrl[dd];
    dd++;
    A561 = ictrl[ii];
    ii++;
    A562_cs = dctrl[dd];
    dd++;
    A562_nub = dctrl[dd];
    dd++;
    A563 = dctrl[dd];
    dd++;
    A559 = ictrl[ii];
    ii++;
    A570 = ictrl[ii];
    ii++;
    A571_u = dctrl[dd];
    dd++;
    A571_dir = dctrl[dd];
    dd++;
    A572 = ictrl[ii];
    ii++;
    A572_xs = dctrl[dd];
    dd++;
    A572_xe = dctrl[dd];
    dd++;
    A572_ys = dctrl[dd];
    dd++;
    A572_ye = dctrl[dd];
    dd++;
    A573 = ictrl[ii];
    ii++;
    A574 = ictrl[ii];
    ii++;
    A575 = dctrl[dd];
    dd++;
    A576_s = dctrl[dd];
    dd++;
    A576_sc = dctrl[dd];
    dd++;
    A576_c = dctrl[dd];
    dd++;
    A577 = dctrl[dd];
    dd++;
    A578 = ictrl[ii];
    ii++;
    A579 = dctrl[dd];
    dd++;
    A582 = ictrl[ii];
    ii++;
    A595 = dctrl[dd];
    dd++;
    A596 = dctrl[dd];
    dd++;
    A597 = dctrl[dd];
    dd++;
    A598 = dctrl[dd];
    dd++;
    A580 = ictrl[ii];
    ii++;
    A581 = ictrl[ii];
    ii++;
    A583 = ictrl[ii];
    ii++;
    A584 = ictrl[ii];
    ii++;
    A585 = ictrl[ii];
    ii++;
    A586 = ictrl[ii];
    ii++;
    A587 = ictrl[ii];
    ii++;
    A588 = ictrl[ii];
    ii++;
    A589 = ictrl[ii];
    ii++;
    A590 = ictrl[ii];
    ii++;
    A591 = ictrl[ii];
    ii++;
    A591_x = dctrl[dd];
    dd++;
    A591_y = dctrl[dd];
    dd++;
    A591_z = dctrl[dd];
    dd++;
    A592 = ictrl[ii];
    ii++;
    A592_dx = dctrl[dd];
    dd++;
    A592_dy = dctrl[dd];
    dd++;
    A592_dz = dctrl[dd];
    dd++;
    A593 = ictrl[ii];
    ii++;
    A593_x = dctrl[dd];
    dd++;
    A593_y = dctrl[dd];
    dd++;
    A593_z = dctrl[dd];
    dd++;
    A593_phi = dctrl[dd];
    dd++;
    A593_theta = dctrl[dd];
    dd++;
    A593_psi = dctrl[dd];
    dd++;
    A599 = ictrl[ii];
    ii++;
    A700 = ictrl[ii];
    ii++;
    A701 = ictrl[ii];
    ii++;
    A702_fmin = dctrl[dd];
    dd++;
    A702_fmax = dctrl[dd];
    dd++;
    A703 = ictrl[ii];
    ii++;
    A784 = ictrl[ii];
    ii++;
    A704 = ictrl[ii];
    ii++;
    A705 = dctrl[dd];
    dd++;
    A706 = dctrl[dd];
    dd++;
    A707 = ictrl[ii];
    ii++;
    A708 = dctrl[dd];
    dd++;
    A710 = ictrl[ii];
    ii++;
    A711 = ictrl[ii];
    ii++;
    A712_xm = ictrl[ii];
    ii++;
    A712_xp = ictrl[ii];
    ii++;
    A712_ym = ictrl[ii];
    ii++;
    A712_yp = ictrl[ii];
    ii++;
    A713 = ictrl[ii];
    ii++;
    A714 = ictrl[ii];
    ii++;
    A720 = ictrl[ii];
    ii++;
    A721_us = dctrl[dd];
    dd++;
    A721_ue = dctrl[dd];
    dd++;
    A721_xs = dctrl[dd];
    dd++;
    A721_xe = dctrl[dd];
    dd++;
    A727_x0 = dctrl[dd];
    dd++;
    A727_x1 = dctrl[dd];
    dd++;
    A727_y0 = dctrl[dd];
    dd++;
    A727_y1 = dctrl[dd];
    dd++;
    A777 = dctrl[dd];
    dd++;
    A779 = dctrl[dd];
    dd++;
    A782 = dctrl[dd];
    dd++;
    A730 = ictrl[ii];
    ii++;
    A729 = ictrl[ii];
    ii++;
    A728 = ictrl[ii];
    ii++;
    A785 = ictrl[ii];
    ii++;
    A786 = dctrl[dd];
    dd++;
    A731_u10 = dctrl[dd];
    dd++;
    A731_dir = dctrl[dd];
    dd++;
    A732 = ictrl[ii];
    ii++;
    A733 = ictrl[ii];
    ii++;
    A734 = dctrl[dd];
    dd++;
    A735 = dctrl[dd];
    dd++;
    A740 = ictrl[ii];
    ii++;
    A741_alpha = dctrl[dd];
    dd++;
    A741_gamma = dctrl[dd];
    dd++;
    A742 = ictrl[ii];
    ii++;
    A743 = dctrl[dd];
    dd++;
    A744 = ictrl[ii];
    ii++;
    A745 = dctrl[dd];
    dd++;
    A736_cutfr = dctrl[dd];
    dd++;
    A736_urcrit = dctrl[dd];
    dd++;
    A736_urslim = dctrl[dd];
    dd++;
    A737 = ictrl[ii];
    ii++;
    A750 = ictrl[ii];
    ii++;
    A751 = ictrl[ii];
    ii++;
    A752 = dctrl[dd];
    dd++;
    A753 = ictrl[ii];
    ii++;
    A760 = ictrl[ii];
    ii++;
    A761 = dctrl[dd];
    dd++;
    A746 = dctrl[dd];
    dd++;
    A747 = dctrl[dd];
    dd++;
    A748 = ictrl[ii];
    ii++;
    A749 = dctrl[dd];
    dd++;
    A770 = ictrl[ii];
    ii++;
    A771 = dctrl[dd];
    dd++;
    A772 = dctrl[dd];
    dd++;
    A773 = ictrl[ii];
    ii++;
    A774 = ictrl[ii];
    ii++;
    A775 = ictrl[ii];
    ii++;
    A780 = dctrl[dd];
    dd++;
    A790 = ictrl[ii];
    ii++;
    A709 = dctrl[dd];
    dd++;
    A791 = dctrl[dd];
    dd++;
    A792 = ictrl[ii];
    ii++;
    A793 = dctrl[dd];
    dd++;
    A794 = ictrl[ii];
    ii++;
    A795 = dctrl[dd];
    dd++;
    A796 = ictrl[ii];
    ii++;
    A797 = ictrl[ii];
    ii++;
    A738 = ictrl[ii];
    ii++;
    A718 = ictrl[ii];
    ii++;
    A719 = ictrl[ii];
    ii++;
    A722 = ictrl[ii];
    ii++;
    A723_kr = dctrl[dd];
    dd++;
    A723_pown = dctrl[dd];
    dd++;
    A724 = ictrl[ii];
    ii++;
    A725 = ictrl[ii];
    ii++;
    A726 = ictrl[ii];
    ii++;
    A754 = ictrl[ii];
    ii++;
    A755_h = dctrl[dd];
    dd++;
    A755_d = dctrl[dd];
    dd++;
    A755_n = dctrl[dd];
    dd++;
    A755_cd = dctrl[dd];
    dd++;
    A756 = ictrl[ii];
    ii++;
    A715_th1 = dctrl[dd];
    dd++;
    A715_th2 = dctrl[dd];
    dd++;
    A715_k = ictrl[ii];
    ii++;
    A739 = dctrl[dd];
    dd++;
    A798 = ictrl[ii];
    ii++;
    A799 = ictrl[ii];
    ii++;
    A781 = ictrl[ii];
    ii++;
    A783 = ictrl[ii];
    ii++;
    A767 = ictrl[ii];
    ii++;
    A769 = ictrl[ii];
    ii++;
    A776 = ictrl[ii];
    ii++;
    A778 = ictrl[ii];
    ii++;
    A758_m = ictrl[ii];
    ii++;
    A758_n = ictrl[ii];
    ii++;
    A762 = ictrl[ii];
    ii++;
    A757_br = dctrl[dd];
    dd++;
    A757_cds2 = dctrl[dd];
    dd++;
    A716_m = dctrl[dd];
    dd++;
    A716_w = dctrl[dd];
    dd++;
    A717 = ictrl[ii];
    ii++;
    A717_th1 = dctrl[dd];
    dd++;
    A717_th2 = dctrl[dd];
    dd++;
    A763 = dctrl[dd];
    dd++;
    A764 = dctrl[dd];
    dd++;
    A765 = ictrl[ii];
    ii++;
    A766 = ictrl[ii];
    ii++;
    A768 = ictrl[ii];
    ii++;
    A787 = ictrl[ii];
    ii++;
    A788 = dctrl[dd];
    dd++;
    A789 = dctrl[dd];
    dd++;

    B10 = ictrl[ii];
    ii++;
    B11 = ictrl[ii];
    ii++;
    B20 = ictrl[ii];
    ii++;
    B21 = ictrl[ii];
    ii++;
    B22 = ictrl[ii];
    ii++;
    B23 = ictrl[ii];
    ii++;
    B29 = dctrl[dd];
    dd++;
    B30 = ictrl[ii];
    ii++;
    B31 = dctrl[dd];
    dd++;
    B32 = ictrl[ii];
    ii++;
    B32_x = dctrl[dd];
    dd++;
    B32_y = dctrl[dd];
    dd++;
    B32_z = dctrl[dd];
    dd++;
    B33 = ictrl[ii];
    ii++;
    B50 = dctrl[dd];
    dd++;
    B51 = dctrl[dd];
    dd++;
    B52 = dctrl[dd];
    dd++;
    B53 = dctrl[dd];
    dd++;
    B54 = dctrl[dd];
    dd++;
    B55 = dctrl[dd];
    dd++;
    B56 = dctrl[dd];
    dd++;
    B57 = dctrl[dd];
    dd++;
    B58 = ictrl[ii];
    ii++;
    B60 = ictrl[ii];
    ii++;
    B61 = ictrl[ii];
    ii++;
    B62 = ictrl[ii];
    ii++;
    B71 = ictrl[ii];
    ii++;
    B75 = ictrl[ii];
    ii++;
    B76 = ictrl[ii];
    ii++;
    B77 = ictrl[ii];
    ii++;
    B81 = ictrl[ii];
    ii++;
    B81_1 = dctrl[dd];
    dd++;
    B81_2 = dctrl[dd];
    dd++;
    B81_3 = dctrl[dd];
    dd++;
    B82 = ictrl[ii];
    ii++;
    B83 = dctrl[dd];
    dd++;
    B84 = ictrl[ii];
    ii++;
    B85 = ictrl[ii];
    ii++;
    B86 = ictrl[ii];
    ii++;
    B87 = ictrl[ii];
    ii++;
    B87_1 = dctrl[dd];
    dd++;
    B87_2 = dctrl[dd];
    dd++;
    B88 = dctrl[dd];
    dd++;
    B89 = ictrl[ii];
    ii++;
    B90 = ictrl[ii];
    ii++;
    B91 = ictrl[ii];
    ii++;
    B91_1 = dctrl[dd];
    dd++;
    B91_2 = dctrl[dd];
    dd++;
    B92 = ictrl[ii];
    ii++;
    B93 = ictrl[ii];
    ii++;
    B93_1 = dctrl[dd];
    dd++;
    B93_2 = dctrl[dd];
    dd++;
    B94 = ictrl[ii];
    ii++;
    B94_wdt = dctrl[dd];
    dd++;
    B95 = dctrl[dd];
    dd++;
    B96_1 = dctrl[dd];
    dd++;
    B96_2 = dctrl[dd];
    dd++;
    B97 = ictrl[ii];
    ii++;
    B98 = ictrl[ii];
    ii++;
    B99 = ictrl[ii];
    ii++;
    B100 = ictrl[ii];
    ii++;
    B101 = ictrl[ii];
    ii++;
    B102 = dctrl[dd];
    dd++;
    B105 = ictrl[ii];
    ii++;
    B105_1 = dctrl[dd];
    dd++;
    B105_2 = dctrl[dd];
    dd++;
    B105_3 = dctrl[dd];
    dd++;
    B106 = ictrl[ii];
    ii++;
    B107 = ictrl[ii];
    ii++;
    B500 = ictrl[ii];
    ii++;
    B501 = ictrl[ii];
    ii++;
    B502 = ictrl[ii];
    ii++;
    B504 = ictrl[ii];
    ii++;
    B520 = ictrl[ii];
    ii++;
    B521 = ictrl[ii];
    ii++;
    B524 = ictrl[ii];
    ii++;
    B510 = ictrl[ii];
    ii++;
    B511 = ictrl[ii];
    ii++;
    B514 = ictrl[ii];
    ii++;
    B515 = ictrl[ii];
    ii++;
    B523 = ictrl[ii];
    ii++;
    B505 = ictrl[ii];
    ii++;
    B513 = ictrl[ii];
    ii++;
    B525 = ictrl[ii];
    ii++;
    B522 = ictrl[ii];
    ii++;
    B530 = ictrl[ii];
    ii++;
    B530_N = ictrl[ii];
    ii++;
    B529 = ictrl[ii];
    ii++;
    B526 = dctrl[dd];
    dd++;
    B527 = dctrl[dd];
    dd++;
    B528 = dctrl[dd];
    dd++;
    B534_d = dctrl[dd];
    dd++;
    B534_dx = dctrl[dd];
    dd++;
    B534_fl = dctrl[dd];
    dd++;
    B534_fh = dctrl[dd];
    dd++;
    B535_d = dctrl[dd];
    dd++;
    B535_dx = dctrl[dd];
    dd++;
    B535_fl = dctrl[dd];
    dd++;
    B535_fh = dctrl[dd];
    dd++;
    B536 = ictrl[ii];
    ii++;
    B538_fl = dctrl[dd];
    dd++;
    B538_fh = dctrl[dd];
    dd++;
    B538_tf = dctrl[dd];
    dd++;
    B538_a = dctrl[dd];
    dd++;
    B539_fl = dctrl[dd];
    dd++;
    B539_fh = dctrl[dd];
    dd++;
    B539_tf = dctrl[dd];
    dd++;
    B539_a = dctrl[dd];
    dd++;
    B531 = ictrl[ii];
    ii++;
    B537 = ictrl[ii];
    ii++;
    B532 = ictrl[ii];
    ii++;
    B533 = ictrl[ii];
    ii++;
    B110 = ictrl[ii];
    ii++;
    B110_zs = dctrl[dd];
    dd++;
    B110_ze = dctrl[dd];
    dd++;
    B108 = ictrl[ii];
    ii++;
    B111_zs = dctrl[dd];
    dd++;
    B111_ze = dctrl[dd];
    dd++;
    B112_zs = dctrl[dd];
    dd++;
    B112_z2 = dctrl[dd];
    dd++;
    B112_ze = dctrl[dd];
    dd++;
    B115 = ictrl[ii];
    ii++;
    B116 = ictrl[ii];
    ii++;
    B117 = dctrl[dd];
    dd++;
    B118 = dctrl[dd];
    dd++;
    B113 = ictrl[ii];
    ii++;
    B113_J = ictrl[ii];
    ii++;
    B114_fmin = dctrl[dd];
    dd++;
    B114_fmax = dctrl[dd];
    dd++;
    B114_f2min = dctrl[dd];
    dd++;
    B119 = ictrl[ii];
    ii++;
    B120 = dctrl[dd];
    dd++;
    B123 = dctrl[dd];
    dd++;
    B125 = ictrl[ii];
    ii++;
    B125_y = dctrl[dd];
    dd++;
    B124 = ictrl[ii];
    ii++;
    B127 = ictrl[ii];
    ii++;
    B130 = ictrl[ii];
    ii++;
    B131 = dctrl[dd];
    dd++;
    B132_s = dctrl[dd];
    dd++;
    B132_e = dctrl[dd];
    dd++;
    B133 = ictrl[ii];
    ii++;
    B134 = dctrl[dd];
    dd++;
    B135 = dctrl[dd];
    dd++;
    B136 = ictrl[ii];
    ii++;
    B137 = dctrl[dd];
    dd++;
    B138 = ictrl[ii];
    ii++;
    B138_1 = ictrl[ii];
    ii++;
    B138_2 = ictrl[ii];
    ii++;
    B139 = ictrl[ii];
    ii++;
    B140 = ictrl[ii];
    ii++;
    B141 = ictrl[ii];
    ii++;
    B141_x = dctrl[dd];
    dd++;
    B141_y = dctrl[dd];
    dd++;
    B142 = ictrl[ii];
    ii++;
    B143 = ictrl[ii];
    ii++;
    B144 = dctrl[dd];
    dd++;
    B145 = ictrl[ii];
    ii++;
    B146 = ictrl[ii];
    ii++;
    B160 = ictrl[ii];
    ii++;
    B170 = ictrl[ii];
    ii++;
    B180 = ictrl[ii];
    ii++;
    B181 = ictrl[ii];
    ii++;
    B181_1 = dctrl[dd];
    dd++;
    B181_2 = dctrl[dd];
    dd++;
    B181_3 = dctrl[dd];
    dd++;
    B182 = ictrl[ii];
    ii++;
    B182_1 = dctrl[dd];
    dd++;
    B182_2 = dctrl[dd];
    dd++;
    B182_3 = dctrl[dd];
    dd++;
    B183 = ictrl[ii];
    ii++;
    B183_1 = dctrl[dd];
    dd++;
    B183_2 = dctrl[dd];
    dd++;
    B183_3 = dctrl[dd];
    dd++;
    B191 = ictrl[ii];
    ii++;
    B191_1 = dctrl[dd];
    dd++;
    B191_2 = dctrl[dd];
    dd++;
    B191_3 = dctrl[dd];
    dd++;
    B191_4 = dctrl[dd];
    dd++;
    B192 = ictrl[ii];
    ii++;
    B192_1 = dctrl[dd];
    dd++;
    B192_2 = dctrl[dd];
    dd++;
    B192_3 = dctrl[dd];
    dd++;
    B192_4 = dctrl[dd];
    dd++;
    B194_s = dctrl[dd];
    dd++;
    B194_e = dctrl[dd];
    dd++;
    B200 = ictrl[ii];
    ii++;
    B201 = ictrl[ii];
    ii++;
    B201_n = dctrl[dd];
    dd++;
    B201_d50 = dctrl[dd];
    dd++;
    B201_alpha = dctrl[dd];
    dd++;
    B201_beta = dctrl[dd];
    dd++;
    B202 = ictrl[ii];
    ii++;
    B203 = ictrl[ii];
    ii++;
    B204 = ictrl[ii];
    ii++;
    B205 = ictrl[ii];
    ii++;
    B206 = ictrl[ii];
    ii++;
    B221 = ictrl[ii];
    ii++;
    B208 = ictrl[ii];
    ii++;
    B209 = dctrl[dd];
    dd++;
    B210 = ictrl[ii];
    ii++;
    B212 = ictrl[ii];
    ii++;
    B213 = ictrl[ii];
    ii++;
    B214 = ictrl[ii];
    ii++;
    B215 = ictrl[ii];
    ii++;
    B217 = ictrl[ii];
    ii++;
    B218 = ictrl[ii];
    ii++;
    B219 = ictrl[ii];
    ii++;
    B230 = ictrl[ii];
    ii++;
    B231 = ictrl[ii];
    ii++;
    B231_x = dctrl[dd];
    dd++;
    B231_y = dctrl[dd];
    dd++;
    B231_z = dctrl[dd];
    dd++;
    B232 = ictrl[ii];
    ii++;
    B232_dx = dctrl[dd];
    dd++;
    B232_dy = dctrl[dd];
    dd++;
    B232_dz = dctrl[dd];
    dd++;
    B233 = ictrl[ii];
    ii++;
    B233_x = dctrl[dd];
    dd++;
    B233_y = dctrl[dd];
    dd++;
    B233_z = dctrl[dd];
    dd++;
    B233_phi = dctrl[dd];
    dd++;
    B233_theta = dctrl[dd];
    dd++;
    B233_psi = dctrl[dd];
    dd++;
    B240 = ictrl[ii];
    ii++;
    B241 = ictrl[ii];
    ii++;
    B242 = ictrl[ii];
    ii++;
    B243 = ictrl[ii];
    ii++;
    B260 = dctrl[dd];
    dd++;
    B264 = dctrl[dd];
    dd++;
    B265 = ictrl[ii];
    ii++;
    B266 = ictrl[ii];
    ii++;
    B268 = ictrl[ii];
    ii++;
    B270 = ictrl[ii];
    ii++;
    B274 = ictrl[ii];
    ii++;
    B281 = ictrl[ii];
    ii++;
    B282 = ictrl[ii];
    ii++;
    B291 = ictrl[ii];
    ii++;
    B295 = ictrl[ii];
    ii++;
    B307 = ictrl[ii];
    ii++;
    B308 = ictrl[ii];
    ii++;
    B309 = dctrl[dd];
    dd++;
    B310 = ictrl[ii];
    ii++;
    B321 = ictrl[ii];
    ii++;
    B322 = ictrl[ii];
    ii++;
    B411 = ictrl[ii];
    ii++;
    B412 = ictrl[ii];
    ii++;
    B413 = ictrl[ii];
    ii++;
    B414 = ictrl[ii];
    ii++;
    B415 = ictrl[ii];
    ii++;
    B416 = ictrl[ii];
    ii++;
    B417 = ictrl[ii];
    ii++;
    B418 = ictrl[ii];
    ii++;
    B421 = ictrl[ii];
    ii++;
    B422 = ictrl[ii];
    ii++;
    B440 = ictrl[ii];
    ii++;
    B441 = ictrl[ii];
    ii++;
    B442 = ictrl[ii];
    ii++;

    C1 = dctrl[dd];
    dd++;
    C2 = dctrl[dd];
    dd++;
    C3 = dctrl[dd];
    dd++;
    C4 = dctrl[dd];
    dd++;
    C10 = ictrl[ii];
    ii++;
    C15 = ictrl[ii];
    ii++;
    C20 = ictrl[ii];
    ii++;
    C30 = dctrl[dd];
    dd++;
    C50_1=dctrl[dd];
    dd++;
    C50_2=dctrl[dd];
    dd++;
    C51 = dctrl[dd];
    dd++;
    C52 = dctrl[dd];
    dd++;
    C53 = dctrl[dd];
    dd++;
    C54 = dctrl[dd];
    dd++;
    C55 = dctrl[dd];
    dd++;
    C56 = dctrl[dd];
    dd++;
    C57_1 = dctrl[dd];
    dd++;
    C57_2 = dctrl[dd];
    dd++;
    C57_3 = dctrl[dd];
    dd++;
    C57_4 = dctrl[dd];
    dd++;
    C58_1 = dctrl[dd];
    dd++;
    C58_2 = dctrl[dd];
    dd++;
    C58_3 = dctrl[dd];
    dd++;
    C58_4 = dctrl[dd];
    dd++;
    C75 = ictrl[ii];
    ii++;

    D10 = ictrl[ii];
    ii++;
    D11 = ictrl[ii];
    ii++;
    D12 = ictrl[ii];
    ii++;
    D13 = dctrl[dd];
    dd++;
    D20 = ictrl[ii];
    ii++;
    D21 = ictrl[ii];
    ii++;
    D22 = ictrl[ii];
    ii++;
    D23 = ictrl[ii];
    ii++;
    D24 = ictrl[ii];
    ii++;
    D30 = ictrl[ii];
    ii++;
    D32 = ictrl[ii];
    ii++;
    D1 = ictrl[ii];
    ii++;

    F30 = ictrl[ii];
    ii++;
    F35 = ictrl[ii];
    ii++;
    F37 = ictrl[ii];
    ii++;
    F38 = dctrl[dd];
    dd++;
    F40 = ictrl[ii];
    ii++;
    F41 = ictrl[ii];
    ii++;
    F67 = ictrl[ii];
    ii++;
    F69 = ictrl[ii];
    ii++;
    F99 = ictrl[ii];
    ii++;
    F42 = dctrl[dd];
    dd++;
    F43 = dctrl[dd];
    dd++;
    F44 = ictrl[ii];
    ii++;
    F45 = dctrl[dd];
    dd++;
    F66 = dctrl[dd];
    dd++;
    F46 = ictrl[ii];
    ii++;
    F47 = ictrl[ii];
    ii++;
    F48 = dctrl[dd];
    dd++;
    F49 = ictrl[ii];
    ii++;
    F50 = ictrl[ii];
    ii++;
    F50_flag = ictrl[ii];
    ii++;
    F51 = dctrl[dd];
    dd++;
    F52 = dctrl[dd];
    dd++;
    F53 = dctrl[dd];
    dd++;
    F54 = dctrl[dd];
    dd++;
    F55 = dctrl[dd];
    dd++;
    F56 = dctrl[dd];
    dd++;
    F57_1 = dctrl[dd];
    dd++;
    F57_2 = dctrl[dd];
    dd++;
    F57_3 = dctrl[dd];
    dd++;
    F57_4 = dctrl[dd];
    dd++;
    F58_1 = dctrl[dd];
    dd++;
    F58_2 = dctrl[dd];
    dd++;
    F58_3 = dctrl[dd];
    dd++;
    F58_4 = dctrl[dd];
    dd++;
    F59_xm = dctrl[dd];
    dd++;
    F59_ym = dctrl[dd];
    dd++;
    F59_zs = dctrl[dd];
    dd++;
    F59_ze = dctrl[dd];
    dd++;
    F59_r = dctrl[dd];
    dd++;
    F60_flag = ictrl[ii];
    ii++;
    F60 = dctrl[dd];
    dd++;
    F61 = dctrl[dd];
    dd++;
    F62 = dctrl[dd];
    dd++;
    F63 = dctrl[dd];
    dd++;
    F64 = dctrl[dd];
    dd++;
    F65 = ictrl[ii];
    ii++;
    F68 = ictrl[ii];
    ii++;
    F68_x = dctrl[dd];
    dd++;
    F68_y = dctrl[dd];
    dd++;
    F68_z = dctrl[dd];
    dd++;
    F70 = ictrl[ii];
    ii++;
    F71 = ictrl[ii];
    ii++;
    F72 = ictrl[ii];
    ii++;
    F73 = ictrl[ii];
    ii++;
    F74 = ictrl[ii];
    ii++;
    F75 = ictrl[ii];
    ii++;
    F76 = ictrl[ii];
    ii++;
    F77 = ictrl[ii];
    ii++;
    F78 = ictrl[ii];
    ii++;
    F79 = dctrl[dd];
    dd++;
    F80 = ictrl[ii];
    ii++;
    F81 = ictrl[ii];
    ii++;
    F83 = ictrl[ii];
    ii++;
    F82 = dctrl[dd];
    dd++;
    F85 = ictrl[ii];
    ii++;
    F86 = ictrl[ii];
    ii++;
    F87 = dctrl[dd];
    dd++;
    F88 = ictrl[ii];
    ii++;
    F90 = ictrl[ii];
    ii++;
    F91 = dctrl[dd];
    dd++;
    F92 = ictrl[ii];
    ii++;
    F93 = dctrl[dd];
    dd++;
    F94 = dctrl[dd];
    dd++;
    F95 = dctrl[dd];
    dd++;
    F96 = ictrl[ii];
    ii++;
    F96_xs = dctrl[dd];
    dd++;
    F96_xe = dctrl[dd];
    dd++;
    F97 = ictrl[ii];
    ii++;
    F97_ys = dctrl[dd];
    dd++;
    F97_ye = dctrl[dd];
    dd++;
    F98 = ictrl[ii];
    ii++;
    F100 = ictrl[ii];
    ii++;
    F101_nx = dctrl[dd];
    dd++;
    F101_ny = dctrl[dd];
    dd++;
    F101_nz = dctrl[dd];
    dd++;
    F101_s = dctrl[dd];
    dd++;
    F101_e = dctrl[dd];
    dd++;
    F112 = ictrl[ii];
    ii++;
    F113 = ictrl[ii];
    ii++;
    F114 = ictrl[ii];
    ii++;
    F115 = ictrl[ii];
    ii++;
    F150 = ictrl[ii];
    ii++;
    F151 = ictrl[ii];
    ii++;
    F300 = ictrl[ii];
    ii++;
    F305 = ictrl[ii];
    ii++;
    F310 = ictrl[ii];
    ii++;
    F321 = dctrl[dd];
    dd++;
    F322 = dctrl[dd];
    dd++;
    F323 = dctrl[dd];
    dd++;
    F360 = dctrl[dd];
    dd++;
    F361 = dctrl[dd];
    dd++;
    F362 = dctrl[dd];
    dd++;
    F369 = ictrl[ii];
    ii++;
    F370 = ictrl[ii];
    ii++;
    F371 = ictrl[ii];
    ii++;
    F374 = ictrl[ii];
    ii++;
    F375 = ictrl[ii];
    ii++;
    F378 = ictrl[ii];
    ii++;
    F379 = ictrl[ii];
    ii++;
    F380 = dctrl[dd];
    dd++;
    F381 = dctrl[dd];
    dd++;
    F382 = dctrl[dd];
    dd++;
    F390 = ictrl[ii];
    ii++;
    F391 = ictrl[ii];
    ii++;
    F394 = ictrl[ii];
    ii++;
    F395 = ictrl[ii];
    ii++;
    F398 = ictrl[ii];
    ii++;
    F399 = ictrl[ii];
    ii++;

    G501  = ictrl[ii];
    ii++;
    G502  = ictrl[ii];
    ii++;
    G505  = ictrl[ii];
    ii++;
    G540 = ictrl[ii];
    ii++;
    G541 = ictrl[ii];
    ii++;

    H1 = dctrl[dd];
    dd++;
    H2 = dctrl[dd];
    dd++;
    H3 = ictrl[ii];
    ii++;
    H4 = ictrl[ii];
    ii++;
    H4_beta1 = dctrl[dd];
    dd++;
    H4_beta2 = dctrl[dd];
    dd++;
    H9 = ictrl[ii];
    ii++;
    H10 = ictrl[ii];
    ii++;
    H15 = ictrl[ii];
    ii++;
    H50_1=dctrl[dd];
    dd++;
    H50_2=dctrl[dd];
    dd++;
    H51 = dctrl[dd];
    dd++;
    H52 = dctrl[dd];
    dd++;
    H53 = dctrl[dd];
    dd++;
    H54 = dctrl[dd];
    dd++;
    H55 = dctrl[dd];
    dd++;
    H56 = dctrl[dd];
    dd++;
    H57_1 = dctrl[dd];
    dd++;
    H57_2 = dctrl[dd];
    dd++;
    H57_3 = dctrl[dd];
    dd++;
    H57_4 = dctrl[dd];
    dd++;
    H58_1 = dctrl[dd];
    dd++;
    H58_2 = dctrl[dd];
    dd++;
    H58_3 = dctrl[dd];
    dd++;
    H58_4 = dctrl[dd];
    dd++;
    H61 = ictrl[ii];
    ii++;
    H61_T = dctrl[dd];
    dd++;
    H62 = ictrl[ii];
    ii++;
    H62_T = dctrl[dd];
    dd++;
    H63 = ictrl[ii];
    ii++;
    H63_T = dctrl[dd];
    dd++;
    H64 = ictrl[ii];
    ii++;
    H64_T = dctrl[dd];
    dd++;
    H65 = ictrl[ii];
    ii++;
    H65_T = dctrl[dd];
    dd++;
    H66 = ictrl[ii];
    ii++;
    H66_T = dctrl[dd];
    dd++;

    I10 = ictrl[ii];
    ii++;
    I11 = ictrl[ii];
    ii++;
    I12 = ictrl[ii];
    ii++;
    I13 = ictrl[ii];
    ii++;
    I21 = ictrl[ii];
    ii++;
    I30 = ictrl[ii];
    ii++;
    I31 = dctrl[dd];
    dd++;
    I32 = ictrl[ii];
    ii++;
    I33 = dctrl[dd];
    dd++;
    I34 = dctrl[dd];
    dd++;
    I35 = dctrl[dd];
    dd++;
    I40 = ictrl[ii];
    ii++;
    I41 = ictrl[ii];
    ii++;
    I44 = ictrl[ii];
    ii++;
    I45 = ictrl[ii];
    ii++;
    I50 = dctrl[dd];
    dd++;
    I55 = dctrl[dd];
    dd++;
    I56 = ictrl[ii];
    ii++;
    I58_1 = dctrl[dd];
    dd++;
    I58_2 = dctrl[dd];
    dd++;
    I16_1 = dctrl[dd];
    dd++;
    I16_2 = dctrl[dd];
    dd++;
    I16_3 = dctrl[dd];
    dd++;
    I16_4 = dctrl[dd];
    dd++;
    P170_1 = dctrl[dd];
    dd++;
    P170_2 = dctrl[dd];
    dd++;
    P170_3 = dctrl[dd];
    dd++;
    P171_1 = dctrl[dd];
    dd++;
    P171_2 = dctrl[dd];
    dd++;
    P171_3 = dctrl[dd];
    dd++;
    P171_4 = dctrl[dd];
    dd++;
    I230 = ictrl[ii];
    ii++;
    I231 = dctrl[dd];
    dd++;
    I232 = dctrl[dd];
    dd++;
    I233 = dctrl[dd];
    dd++;
    I241 = dctrl[dd];
    dd++;
    I242 = ictrl[ii];
    ii++;
    I243 = ictrl[ii];
    ii++;
    I244 = ictrl[ii];
    ii++;
    I244_xs = dctrl[dd];
    dd++;
    I244_xe = dctrl[dd];
    dd++;
    I244_ys = dctrl[dd];
    dd++;
    I244_ye = dctrl[dd];
    dd++;
    I245 = dctrl[dd];
    dd++;
    I246 = ictrl[ii];
    ii++;

    M10 = ictrl[ii];
    ii++;
    M40 = ictrl[ii];
    ii++;
    M41 = ictrl[ii];
    ii++;

    N10 = ictrl[ii];
    ii++;
    N11 = ictrl[ii];
    ii++;
    N12 = ictrl[ii];
    ii++;
    N13 = ictrl[ii];
    ii++;
    N14 = ictrl[ii];
    ii++;
    N15 = ictrl[ii];
    ii++;
    N16 = ictrl[ii];
    ii++;
    N17 = ictrl[ii];
    ii++;
    N19 = ictrl[ii];
    ii++;
    N21 = ictrl[ii];
    ii++;
    N27 = ictrl[ii];
    ii++;
    N28 = ictrl[ii];
    ii++;
    N18 = ictrl[ii];
    ii++;
    N20 = ictrl[ii];
    ii++;
    N22 = ictrl[ii];
    ii++;
    N23 = ictrl[ii];
    ii++;
    N25 = ictrl[ii];
    ii++;
    N26 = ictrl[ii];
    ii++;
    N40 = ictrl[ii];
    ii++;
    N41 = dctrl[dd];
    dd++;
    N43 = dctrl[dd];
    dd++;
    N44 = dctrl[dd];
    dd++;
    N45 = ictrl[ii];
    ii++;
    N46 = ictrl[ii];
    ii++;
    N47 = dctrl[dd];
    dd++;
    N48 = ictrl[ii];
    ii++;
    N49 = dctrl[dd];
    dd++;
    N50 = ictrl[ii];
    ii++;
    N59 = ictrl[ii];
    ii++;
    N63 = ictrl[ii];
    ii++;
    N64 = ictrl[ii];
    ii++;
    N65 = ictrl[ii];
    ii++;
    N66 = dctrl[dd];
    dd++;
    N67 = ictrl[ii];
    ii++;
    N70 = ictrl[ii];
    ii++;
    N60 = ictrl[ii];
    ii++;
    N62 = ictrl[ii];
    ii++;
    N56 = dctrl[dd];
    dd++;
    N52 = dctrl[dd];
    dd++;
    N53 = dctrl[dd];
    dd++;
    N54 = dctrl[dd];
    dd++;
    N55 = dctrl[dd];
    dd++;
    N57 = dctrl[dd];
    dd++;
    N58 = dctrl[dd];
    dd++;
    N61 = dctrl[dd];
    dd++;

    P10 = ictrl[ii];
    ii++;
    P12 = ictrl[ii];
    ii++;
    P15 = ictrl[ii];
    ii++;
    P16 = ictrl[ii];
    ii++;
    P18 = ictrl[ii];
    ii++;
    P19 = ictrl[ii];
    ii++;
    P20 = ictrl[ii];
    ii++;
    P21 = ictrl[ii];
    ii++;
    P22 = dctrl[dd];
    dd++;
    P23 = ictrl[ii];
    ii++;
    P24 = ictrl[ii];
    ii++;
    P25 = ictrl[ii];
    ii++;
    P26 = ictrl[ii];
    ii++;
    P27 = ictrl[ii];
    ii++;
    P28 = ictrl[ii];
    ii++;
    P29 = ictrl[ii];
    ii++;
    P17 = dctrl[dd];
    dd++;
    P30 = dctrl[dd];
    dd++;
    P34 = dctrl[dd];
    dd++;
    P35 = ictrl[ii];
    ii++;
    P37 = ictrl[ii];
    ii++;
    P38 = ictrl[ii];
    ii++;
    P40 = ictrl[ii];
    ii++;
    P41 = ictrl[ii];
    ii++;
    P42 = dctrl[dd];
    dd++;
    P43 = ictrl[ii];
    ii++;
    P43_xs = dctrl[dd];
    dd++;
    P43_xe = dctrl[dd];
    dd++;
    P43_ys = dctrl[dd];
    dd++;
    P43_ye = dctrl[dd];
    dd++;
    P44 = ictrl[ii];
    ii++;
    P45 = ictrl[ii];
    ii++;
    P46 = ictrl[ii];
    ii++;
    P46_is = ictrl[ii];
    ii++;
    P46_ie = ictrl[ii];
    ii++;
    P47 = ictrl[ii];
    ii++;
    P48 = ictrl[ii];
    ii++;
    P49 = ictrl[ii];
    ii++;
    P48_dt = dctrl[dd];
    dd++;
    P47_ts = dctrl[dd];
    dd++;
    P47_te = dctrl[dd];
    dd++;
    P50 = ictrl[ii];
    ii++;
    P51 = ictrl[ii];
    ii++;
    P52 = ictrl[ii];
    ii++;
    P53 = ictrl[ii];
    ii++;
    P54 = ictrl[ii];
    ii++;
    P55 = dctrl[dd];
    dd++;
    P56 = ictrl[ii];
    ii++;
    P57 = ictrl[ii];
    ii++;
    P58 = ictrl[ii];
    ii++;
    P59 = ictrl[ii];
    ii++;
    P61 = ictrl[ii];
    ii++;
    P62 = ictrl[ii];
    ii++;
    P63 = ictrl[ii];
    ii++;
    P64 = ictrl[ii];
    ii++;
    P65 = ictrl[ii];
    ii++;
    P66 = ictrl[ii];
    ii++;
    P67 = ictrl[ii];
    ii++;
    P68 = ictrl[ii];
    ii++;
    P69 = ictrl[ii];
    ii++;
    P71 = ictrl[ii];
    ii++;
    P72 = ictrl[ii];
    ii++;
    P73 = ictrl[ii];
    ii++;
    P74 = ictrl[ii];
    ii++;
    P75 = ictrl[ii];
    ii++;
    P76 = ictrl[ii];
    ii++;
    P77 = ictrl[ii];
    ii++;
    P78 = ictrl[ii];
    ii++;
    P79 = ictrl[ii];
    ii++;
    P80 = ictrl[ii];
    ii++;
    P81 = ictrl[ii];
    ii++;
    P82 = ictrl[ii];
    ii++;
    P85 = ictrl[ii];
    ii++;
    P88 = ictrl[ii];
    ii++;
    P83 = ictrl[ii];
    ii++;
    P84 = ictrl[ii];
    ii++;
    P89 = ictrl[ii];
    ii++;
    P90_Sc = dctrl[dd];
    dd++;
    P90_u0 = dctrl[dd];
    dd++;
    P86_Tw = dctrl[dd];
    dd++;
    P86_Tp = dctrl[dd];
    dd++;
    P86_cb = dctrl[dd];
    dd++;
    P86_dt = dctrl[dd];
    dd++;
    P87_amax = dctrl[dd];
    dd++;
    P87_beta = dctrl[dd];
    dd++;
    P87_k = dctrl[dd];
    dd++;
    P91 = dctrl[dd];
    dd++;
    P92 = ictrl[ii];
    ii++;
    P101 = ictrl[ii];
    ii++;
    P101_xm = dctrl[dd];
    dd++;
    P101_ym = dctrl[dd];
    dd++;
    P101_zs = dctrl[dd];
    dd++;
    P101_ze = dctrl[dd];
    dd++;
    P101_r1 = dctrl[dd];
    dd++;
    P101_r2 = dctrl[dd];
    dd++;
    P110 = ictrl[ii];
    ii++;
    P111 = dctrl[dd];
    dd++;
    P112 = ictrl[ii];
    ii++;
    P113 = dctrl[dd];
    dd++;
    P114 = dctrl[dd];
    dd++;
    P115 = ictrl[ii];
    ii++;
    P121 = ictrl[ii];
    ii++;
    P122 = ictrl[ii];
    ii++;
    P123 = ictrl[ii];
    ii++;
    P124 = ictrl[ii];
    ii++;
    P125 = ictrl[ii];
    ii++;
    P126 = ictrl[ii];
    ii++;
    P131 = ictrl[ii];
    ii++;
    P133 = ictrl[ii];
    ii++;
    P134 = ictrl[ii];
    ii++;
    P140 = ictrl[ii];
    ii++;
    P141 = dctrl[dd];
    dd++;
    P144 = ictrl[ii];
    ii++;
    P145 = ictrl[ii];
    ii++;
    P146 = ictrl[ii];
    ii++;
    P147 = ictrl[ii];
    ii++;
    P148 = ictrl[ii];
    ii++;
    P151 = ictrl[ii];
    ii++;
    P152 = ictrl[ii];
    ii++;
    P160 = ictrl[ii];
    ii++;
    P160_ts = dctrl[dd];
    dd++;
    P160_dt = dctrl[dd];
    dd++;
    P161 = dctrl[dd];
    dd++;
    P162 = ictrl[ii];
    ii++;
    P162_y = ictrl[ii];
    ii++;
    P162_mo = ictrl[ii];
    ii++;
    P162_d = ictrl[ii];
    ii++;
    P162_h = ictrl[ii];
    ii++;
    P162_mi = ictrl[ii];
    ii++;
    P166 = ictrl[ii];
    ii++;
    P167 = ictrl[ii];
    ii++;
    P168 = ictrl[ii];
    ii++;
    P180 = ictrl[ii];
    ii++;
    P181 = ictrl[ii];
    ii++;
    P182 = dctrl[dd];
    dd++;
    P183 = dctrl[dd];
    dd++;
    P184 = ictrl[ii];
    ii++;
    P185 = ictrl[ii];
    ii++;
    P186 = ictrl[ii];
    ii++;
    P187 = ictrl[ii];
    ii++;
    P188_D = dctrl[dd];
    dd++;
    P188_ts = dctrl[dd];
    dd++;
    P188_T = dctrl[dd];
    dd++;
    P189_U = dctrl[dd];
    dd++;
    P189_dir = dctrl[dd];
    dd++;
    P196 = ictrl[ii];
    ii++;
    P197_d = dctrl[dd];
    dd++;
    P197_rho = dctrl[dd];
    dd++;
    P197_aamp = dctrl[dd];
    dd++;
    P197_kt = dctrl[dd];
    dd++;
    P197_gE = dctrl[dd];
    dd++;
    P197_nr = dctrl[dd];
    dd++;
    P193 = ictrl[ii];
    ii++;
    P198 = ictrl[ii];
    ii++;
    P199_dt = dctrl[dd];
    dd++;
    P199_Tw = dctrl[dd];
    dd++;
    P199_m = ictrl[ii];
    ii++;
    P190 = ictrl[ii];
    ii++;
    P191 = ictrl[ii];
    ii++;
    P192 = dctrl[dd];
    dd++;
    P194 = ictrl[ii];
    ii++;
    P195 = ictrl[ii];
    ii++;
    P230 = ictrl[ii];
    ii++;
    P240 = ictrl[ii];
    ii++;
    P250 = ictrl[ii];
    ii++;
    P310 = ictrl[ii];
    ii++;
    P311 = ictrl[ii];
    ii++;
    P351 = ictrl[ii];
    ii++;
    P352 = ictrl[ii];
    ii++;

    E10 = ictrl[ii];
    ii++;
    E11 = ictrl[ii];
    ii++;
    E12 = dctrl[dd];
    dd++;
    E13 = ictrl[ii];
    ii++;
    E14 = dctrl[dd];
    dd++;
    E15 = dctrl[dd];
    dd++;
    E16 = ictrl[ii];
    ii++;
    E17 = dctrl[dd];
    dd++;
    E18 = dctrl[dd];
    dd++;
    E19 = dctrl[dd];
    dd++;
    E20 = dctrl[dd];
    dd++;
    E21 = ictrl[ii];
    ii++;
    E22 = ictrl[ii];
    ii++;
    E26 = ictrl[ii];
    ii++;
    E27 = ictrl[ii];
    ii++;
    E28 = ictrl[ii];
    ii++;
    E29 = ictrl[ii];
    ii++;
    E32 = ictrl[ii];
    ii++;
    E33 = ictrl[ii];
    ii++;
    E35 = ictrl[ii];
    ii++;
    E36 = ictrl[ii];
    ii++;
    E23 = dctrl[dd];
    dd++;
    E24 = dctrl[dd];
    dd++;
    E25 = dctrl[dd];
    dd++;
    E37 = dctrl[dd];
    dd++;
    E30 = dctrl[dd];
    dd++;
    E34 = dctrl[dd];
    dd++;

    Q10 = ictrl[ii];
    ii++;
    Q11 = ictrl[ii];
    ii++;
    Q12 = ictrl[ii];
    ii++;
    Q13 = ictrl[ii];
    ii++;
    Q14 = dctrl[dd];
    dd++;
    Q15 = dctrl[dd];
    dd++;
    Q16 = dctrl[dd];
    dd++;
    Q17 = dctrl[dd];
    dd++;
    Q18 = dctrl[dd];
    dd++;
    Q19 = ictrl[ii];
    ii++;
    Q26 = dctrl[dd];
    dd++;
    Q27 = ictrl[ii];
    ii++;
    Q28 = ictrl[ii];
    ii++;
    Q32 = dctrl[dd];
    dd++;
    Q33 = dctrl[dd];
    dd++;
    Q34 = dctrl[dd];
    dd++;
    Q35 = dctrl[dd];
    dd++;
    Q36 = dctrl[dd];
    dd++;
    Q37 = dctrl[dd];
    dd++;
    Q38 = dctrl[dd];
    dd++;
    Q24 = ictrl[ii];
    ii++;
    Q25 = dctrl[dd];
    dd++;
    Q29 = ictrl[ii];
    ii++;
    Q30 = dctrl[dd];
    ++dd;
    Q45 = dctrl[dd];
    ++dd;
    Q53 = dctrl[dd];
    ++dd;
    Q54 = dctrl[dd];
    ++dd;
    Q55 = dctrl[dd];
    ++dd;
    Q56 = dctrl[dd];
    dd++;
    Q41 = dctrl[dd];
    dd++;
    Q44 = ictrl[ii];
    ++ii;
    Q52 = ictrl[ii];
    ++ii;
    Q57 = ictrl[ii];
    ii++;
    Q58 = ictrl[ii];
    ii++;
    Q59 = dctrl[dd];
    dd++;
    Q60 = dctrl[dd];
    dd++;
    Q62 = dctrl[dd];
    dd++;
    Q63 = dctrl[dd];
    dd++;
    Q64 = dctrl[dd];
    dd++;
    Q65 = dctrl[dd];
    dd++;
    Q66 = dctrl[dd];
    dd++;
    Q67 = ictrl[ii];
    ii++;
    Q68 = ictrl[ii];
    ii++;
    Q69 = ictrl[ii];
    ii++;
    Q70 = dctrl[dd];
    dd++;
    Q75 = dctrl[dd];
    dd++;
    Q76 = dctrl[dd];
    dd++;
    Q77 = dctrl[dd];
    dd++;
    Q85 = ictrl[ii];
    ii++;
    Q85_xs = dctrl[dd];
    dd++;
    Q85_xe = dctrl[dd];
    dd++;
    Q85_ys = dctrl[dd];
    dd++;
    Q85_ye = dctrl[dd];
    dd++;
    Q85_zs = dctrl[dd];
    dd++;
    Q85_ze = dctrl[dd];
    dd++;
    Q86 = ictrl[ii];
    ii++;
    Q87 = ictrl[ii];
    ii++;
    Q88 = dctrl[dd];
    dd++;
    Q89 = dctrl[dd];
    dd++;
    Q90 = ictrl[ii];
    ii++;
    Q93 = ictrl[ii];
    ii++;
    Q94 = ictrl[ii];
    ii++;
    Q95 = ictrl[ii];
    ii++;
    Q91 = dctrl[dd];
    dd++;
    Q92 = dctrl[dd];
    dd++;
    Q50 = ictrl[ii];
    ii++;
    Q72 = ictrl[ii];
    ii++;
    Q74 = ictrl[ii];
    ii++;
    Q78 = ictrl[ii];
    ii++;
    Q79 = ictrl[ii];
    ii++;
    Q51 = ictrl[ii];
    ii++;
    Q61 = ictrl[ii];
    ii++;
    Q73 = ictrl[ii];
    ii++;
    Q110 = ictrl[ii];
    ii++;
    Q111 = ictrl[ii];
    ii++;
    Q180 = ictrl[ii];
    ii++;
    Q181 = ictrl[ii];
    ii++;
    Q182 = dctrl[dd];
    dd++;

    S10 = ictrl[ii];
    ii++;
    S11 = ictrl[ii];
    ii++;
    S12 = ictrl[ii];
    ii++;
    S13 = dctrl[dd];
    dd++;
    S14 = dctrl[dd];
    dd++;
    S15 = ictrl[ii];
    ii++;
    S16 = ictrl[ii];
    ii++;
    S17 = dctrl[dd];
    dd++;
    S18 = dctrl[dd];
    dd++;
    S19 = dctrl[dd];
    dd++;
    S20 = dctrl[dd];
    dd++;
    S21 = dctrl[dd];
    dd++;
    S22 = dctrl[dd];
    dd++;
    S23 = dctrl[dd];
    dd++;
    S24 = dctrl[dd];
    dd++;
    S25 = ictrl[ii];
    ii++;
    S26_a = dctrl[dd];
    dd++;
    S26_b = dctrl[dd];
    dd++;
    S27 = ictrl[ii];
    ii++;
    S28 = ictrl[ii];
    ii++;
    S29 = ictrl[ii];
    ii++;
    S29_ts = dctrl[dd];
    dd++;
    S29_te = dctrl[dd];
    dd++;
    S29_dts = dctrl[dd];
    dd++;
    S29_dte = dctrl[dd];
    dd++;
    S30 = dctrl[dd];
    dd++;
    S31 = ictrl[ii];
    ii++;
    S32 = ictrl[ii];
    ii++;
    S33 = ictrl[ii];
    ii++;
    S34 = ictrl[ii];
    ii++;
    S35 = dctrl[dd];
    dd++;
    S36 = ictrl[ii];
    ii++;
    S37 = ictrl[ii];
    ii++;
    S38 = ictrl[ii];
    ii++;
    S39 = dctrl[dd];
    dd++;
    S40 = dctrl[dd];
    dd++;
    S41 = ictrl[ii];
    ii++;
    S42 = ictrl[ii];
    ii++;
    S43 = ictrl[ii];
    ii++;
    S44 = ictrl[ii];
    ii++;
    S45 = dctrl[dd];
    dd++;
    S46 = dctrl[dd];
    dd++;
    S47 = dctrl[dd];
    dd++;
    S48 = dctrl[dd];
    dd++;
    S49 = ictrl[ii];
    ii++;
    S50 = ictrl[ii];
    ii++;
    S57 = dctrl[dd];
    dd++;
    S58 = dctrl[dd];
    dd++;
    S59 = ictrl[ii];
    ii++;
    S59_phi = dctrl[dd];
    dd++;
    S61 = ictrl[ii];
    ii++;
    S62 = ictrl[ii];
    ii++;
    S63 = dctrl[dd];
    dd++;
    S70 = dctrl[dd];
    dd++;
    S71 = dctrl[dd];
    dd++;
    S72 = dctrl[dd];
    dd++;
    S73 = ictrl[ii];
    ii++;
    S74 = ictrl[ii];
    ii++;
    S76 = ictrl[ii];
    ii++;
    S75 = ictrl[ii];
    ii++;
    S77 = ictrl[ii];
    ii++;
    S77_xs = dctrl[dd];
    dd++;
    S77_xe = dctrl[dd];
    dd++;
    S78 = ictrl[ii];
    ii++;
    S80 = ictrl[ii];
    ii++;
    S81 = dctrl[dd];
    dd++;
    S82 = dctrl[dd];
    dd++;
    S84 = ictrl[ii];
    ii++;
    S85 = ictrl[ii];
    ii++;
    S86 = ictrl[ii];
    ii++;
    S87 = dctrl[dd];
    dd++;
    S88 = dctrl[dd];
    dd++;
    S89 = dctrl[dd];
    dd++;
    S95 = ictrl[ii];
    ii++;
    S96 = dctrl[dd];
    dd++;
    S97 = dctrl[dd];
    dd++;
    S98 = dctrl[dd];
    dd++;
    S64 = dctrl[dd];
    dd++;
    S65 = dctrl[dd];
    dd++;
    S67 = dctrl[dd];
    dd++;
    S90 = ictrl[ii];
    ii++;
    S91 = ictrl[ii];
    ii++;
    S92 = dctrl[dd];
    dd++;
    S93 = dctrl[dd];
    dd++;
    S94 = ictrl[ii];
    ii++;
    S100 = ictrl[ii];
    ii++;
    S101 = ictrl[ii];
    ii++;
    S102 = dctrl[dd];
    dd++;
    S103 = dctrl[dd];
    dd++;
    S104 = dctrl[dd];
    dd++;
    S105 = dctrl[dd];
    dd++;
    S110 = ictrl[ii];
    ii++;
    S111 = dctrl[dd];
    dd++;
    S112 = dctrl[dd];
    dd++;
    S113 = dctrl[dd];
    dd++;
    S114 = dctrl[dd];
    dd++;
    S115 = ictrl[ii];
    ii++;
    S116 = ictrl[ii];
    ii++;
    S117 = dctrl[dd];
    dd++;
    S118 = ictrl[ii];
    ii++;
    S119 = ictrl[ii];
    ii++;
    S120 = ictrl[ii];
    ii++;
    S121 = dctrl[dd];
    dd++;
    S122 = dctrl[dd];
    dd++;
    S123 = dctrl[dd];
    dd++;
    S124 = dctrl[dd];
    dd++;
    S125 = ictrl[ii];
    ii++;
    S126 = dctrl[dd];
    dd++;
    S127 = ictrl[ii];
    ii++;
    S128 = dctrl[dd];
    dd++;
    S129 = ictrl[ii];
    ii++;
    S134 = ictrl[ii];
    ii++;
    S145 = ictrl[ii];
    ii++;
    S130 = dctrl[dd];
    dd++;
    S131 = dctrl[dd];
    dd++;
    S132 = dctrl[dd];
    dd++;
    S133 = dctrl[dd];
    dd++;
    S135 = dctrl[dd];
    dd++;
    S136 = dctrl[dd];
    dd++;
    S137 = dctrl[dd];
    dd++;
    S138 = dctrl[dd];
    dd++;
    S139 = dctrl[dd];
    dd++;
    S142 = dctrl[dd];
    dd++;
    S143 = dctrl[dd];
    dd++;
    S144 = dctrl[dd];
    dd++;
    S146 = dctrl[dd];
    dd++;
    S147 = dctrl[dd];
    dd++;
    S148 = dctrl[dd];
    dd++;
    S140 = dctrl[dd];
    dd++;
    S141 = dctrl[dd];
    dd++;
    S150 = ictrl[ii];
    ii++;
    S151 = dctrl[dd];
    dd++;
    S152 = dctrl[dd];
    dd++;
    S153 = dctrl[dd];
    dd++;
    S154 = dctrl[dd];
    dd++;
    S155 = dctrl[dd];
    dd++;
    S156 = dctrl[dd];
    dd++;
    S157 = dctrl[dd];
    dd++;
    S158 = dctrl[dd];
    dd++;
    S159 = dctrl[dd];
    dd++;
    S200 = ictrl[ii];
    ii++;
    S201 = dctrl[dd];
    dd++;
    S202_hh = dctrl[dd];
    dd++;
    S202_vh = dctrl[dd];
    dd++;
    S203_O = dctrl[dd];
    dd++;
    S203_L = dctrl[dd];
    dd++;
    S204_x = dctrl[dd];
    dd++;
    S204_y = dctrl[dd];
    dd++;
    S204_z = dctrl[dd];
    dd++;
    S205 = dctrl[dd];
    dd++;
    S206 = dctrl[dd];
    dd++;
    S207 = dctrl[dd];
    dd++;
    S208 = dctrl[dd];
    dd++;
    S209 = dctrl[dd];
    dd++;
    S210 = dctrl[dd];
    dd++;
    S211 = ictrl[ii];
    ii++;
    S212 = ictrl[ii];
    ii++;
    S213 = dctrl[dd];
    dd++;
    S214_n = ictrl[ii];
    ii++;
    S214_tol = dctrl[dd];
    dd++;
    S215 = ictrl[ii];
    ii++;
    S216 = ictrl[ii];
    ii++;
    S217 = ictrl[ii];
    ii++;
    S217_p0 = dctrl[dd];
    dd++;
    S217_L = dctrl[dd];
    dd++;
    S217_T = dctrl[dd];
    dd++;
    S218 = ictrl[ii];
    ii++;
    S219 = ictrl[ii];
    ii++;
    S219_xs = dctrl[dd];
    dd++;
    S219_xe = dctrl[dd];
    dd++;
    S219_ys = dctrl[dd];
    dd++;
    S219_ye = dctrl[dd];
    dd++;
    S219_zs = dctrl[dd];
    dd++;
    S219_ze = dctrl[dd];
    dd++;
    S220 = ictrl[ii];
    ii++;
    S221 = ictrl[ii];
    ii++;
    S221_T = dctrl[dd];
    dd++;
    S221_Dr = dctrl[dd];
    dd++;
    S225 = ictrl[ii];
    ii++;
    S225_H = dctrl[dd];
    dd++;
    S226 = dctrl[dd];
    dd++;
    S51 = ictrl[ii];
    ii++;
    S52 = dctrl[dd];
    dd++;
    S53 = dctrl[dd];
    dd++;
    S54 = ictrl[ii];
    ii++;
    S55 = dctrl[dd];
    dd++;
    S56 = ictrl[ii];
    ii++;
    S68 = ictrl[ii];
    ii++;
    S69 = ictrl[ii];
    ii++;

    T10 = ictrl[ii];
    ii++;
    T12 = ictrl[ii];
    ii++;
    T21 = ictrl[ii];
    ii++;
    T23 = dctrl[dd];
    dd++;
    T31 = dctrl[dd];
    dd++;
    T33 = ictrl[ii];
    ii++;
    T34 = ictrl[ii];
    ii++;
    T36 = ictrl[ii];
    ii++;
    T37 = dctrl[dd];
    dd++;
    T38 = dctrl[dd];
    dd++;
    T39 = ictrl[ii];
    ii++;
    T41 = ictrl[ii];
    ii++;
    T42 = dctrl[dd];
    dd++;
    T44 = dctrl[dd];
    dd++;
    T45 = ictrl[ii];
    ii++;
    T46_I = dctrl[dd];
    dd++;
    T46_L = dctrl[dd];
    dd++;

    W1  = dctrl[dd];
    dd++;
    W2  = dctrl[dd];
    dd++;
    W3  = dctrl[dd];
    dd++;
    W4  = dctrl[dd];
    dd++;
    W5  = dctrl[dd];
    dd++;
    W6  = dctrl[dd];
    dd++;
    W7  = dctrl[dd];
    dd++;
    W10 = dctrl[dd];
    dd++;
    W11 = ictrl[ii];
    ii++;
    W11_u = dctrl[dd];
    dd++;
    W11_v = dctrl[dd];
    dd++;
    W11_w = dctrl[dd];
    dd++;
    W12 = ictrl[ii];
    ii++;
    W12_u = dctrl[dd];
    dd++;
    W12_v = dctrl[dd];
    dd++;
    W12_w = dctrl[dd];
    dd++;
    W13 = ictrl[ii];
    ii++;
    W13_u = dctrl[dd];
    dd++;
    W13_v = dctrl[dd];
    dd++;
    W13_w = dctrl[dd];
    dd++;
    W14 = ictrl[ii];
    ii++;
    W14_u = dctrl[dd];
    dd++;
    W14_v = dctrl[dd];
    dd++;
    W14_w = dctrl[dd];
    dd++;
    W15 = ictrl[ii];
    ii++;
    W15_u = dctrl[dd];
    dd++;
    W15_v = dctrl[dd];
    dd++;
    W15_w = dctrl[dd];
    dd++;
    W16 = ictrl[ii];
    ii++;
    W16_u = dctrl[dd];
    dd++;
    W16_v = dctrl[dd];
    dd++;
    W16_w = dctrl[dd];
    dd++;
    W20 = dctrl[dd];
    dd++;
    W21 = dctrl[dd];
    dd++;
    W22 = dctrl[dd];
    dd++;
    W29_x = dctrl[dd];
    dd++;
    W29_y = dctrl[dd];
    dd++;
    W29_z = dctrl[dd];
    dd++;
    W30 = ictrl[ii];
    ii++;
    W31 = dctrl[dd];
    dd++;
    W32 = ictrl[ii];
    ii++;
    W33 = dctrl[dd];
    dd++;
    W34 = dctrl[dd];
    dd++;
    W35 = dctrl[dd];
    dd++;
    W36 = dctrl[dd];
    dd++;
    W60 = ictrl[ii];
    ii++;
    W41 = ictrl[ii];
    ii++;
    W50 = dctrl[dd];
    dd++;
    W50_air = ictrl[ii];
    ii++;
    W90 = ictrl[ii];
    ii++;
    W95 = dctrl[dd];
    dd++;
    W96 = dctrl[dd];
    dd++;
    W97 = dctrl[dd];
    dd++;
    W98 = dctrl[dd];
    dd++;
    W101 = ictrl[ii];
    ii++;
    W102_phi = dctrl[dd];
    dd++;
    W102_c = dctrl[dd];
    dd++;
    W103 = dctrl[dd];
    dd++;
    W104 = dctrl[dd];
    dd++;
    W105_tau_00 = dctrl[dd];
    dd++;
    W105_C_total = dctrl[dd];
    dd++;
    W105_C_kaolinite_chlorite = dctrl[dd];
    dd++;
    W105_C_illite = dctrl[dd];
    dd++;
    W105_C_montmorillonite = dctrl[dd];
    dd++;
    W106_b = dctrl[dd];
    dd++;
    W106_m_y = dctrl[dd];
    dd++;
    W107_mu_min = dctrl[dd];
    dd++;
    W107_delta = dctrl[dd];
    dd++;
    W107_mu_0 = dctrl[dd];
    dd++;
    W108_a_2 = dctrl[dd];
    dd++;
    W110 = ictrl[ii];
    ii++;
    W111 = ictrl[ii];
    ii++;
    W112 = dctrl[dd];
    dd++;
    W120 = ictrl[ii];
    ii++;
    W121 = dctrl[dd];
    dd++;
    W122 = dctrl[dd];
    dd++;
    W123_z1 = dctrl[dd];
    dd++;
    W123_z2 = dctrl[dd];
    dd++;
    W123_z3 = dctrl[dd];
    dd++;
    W123_beta = dctrl[dd];
    dd++;
    W123_L = dctrl[dd];
    dd++;
    W124_ds = dctrl[dd];
    dd++;
    W124_d2 = dctrl[dd];
    dd++;
    W124_I0 = dctrl[dd];
    dd++;
    W124_d = dctrl[dd];
    dd++;
    W124_phis = dctrl[dd];
    dd++;
    W125_tauy = dctrl[dd];
    dd++;
    W125_K = dctrl[dd];
    dd++;
    W125_n = dctrl[dd];
    dd++;
    W126 = ictrl[ii];
    ii++;
    W127_lambda = dctrl[dd];
    dd++;
    W127_lambdah = dctrl[dd];
    dd++;
    W127_D = dctrl[dd];
    dd++;
    W128 = ictrl[ii];
    ii++;
    W129 = ictrl[ii];
    ii++;
    W130 = ictrl[ii];
    ii++;
    W131 = ictrl[ii];
    ii++;
    W132 = dctrl[dd];
    dd++;
    W133_min = dctrl[dd];
    dd++;
    W133_max = dctrl[dd];
    dd++;
    W134 = dctrl[dd];
    dd++;
    W135_dw = dctrl[dd];
    dd++;
    W135_b = dctrl[dd];
    dd++;
    W136_S0 = dctrl[dd];
    dd++;
    W136_v = dctrl[dd];
    dd++;
    W140 = ictrl[ii];
    ii++;
    W141 = dctrl[dd];
    dd++;
    W142 = dctrl[dd];
    dd++;
    W143 = ictrl[ii];
    ii++;
    W144_lambda = dctrl[dd];
    dd++;
    W144_k = dctrl[dd];
    dd++;
    W144_beta = dctrl[dd];
    dd++;
    W145_phi0 = dctrl[dd];
    dd++;
    W145_K3 = dctrl[dd];
    dd++;
    W145_phic = dctrl[dd];
    dd++;
    W146_J0 = dctrl[dd];
    dd++;
    W146_aK = dctrl[dd];
    dd++;
    W147 = ictrl[ii];
    ii++;
    W148 = ictrl[ii];
    ii++;
    W149 = ictrl[ii];
    ii++;
    W150 = ictrl[ii];
    ii++;
    W151 = ictrl[ii];
    ii++;
    W152 = ictrl[ii];
    ii++;
    W153 = ictrl[ii];
    ii++;
    W154 = dctrl[dd];
    dd++;
    W155 = dctrl[dd];
    dd++;
    W156 = dctrl[dd];
    dd++;
    W157 = dctrl[dd];
    dd++;
    W158 = dctrl[dd];
    dd++;
    W159 = ictrl[ii];
    ii++;
    W161 = ictrl[ii];
    ii++;
    W163 = ictrl[ii];
    ii++;
    W160_u = dctrl[dd];
    dd++;
    W160_v = dctrl[dd];
    dd++;
    W162 = dctrl[dd];
    dd++;
    W164 = dctrl[dd];
    dd++;
    W170 = ictrl[ii];
    ii++;
    W171_A = dctrl[dd];
    dd++;
    W171_L = dctrl[dd];
    dd++;
    W171_xi = dctrl[dd];
    dd++;
    W200 = ictrl[ii];
    ii++;
    W201_u = dctrl[dd];
    dd++;
    W201_dir = dctrl[dd];
    dd++;
    W202 = dctrl[dd];
    dd++;
    W203 = dctrl[dd];
    dd++;
    W204 = dctrl[dd];
    dd++;
    W205 = ictrl[ii];
    ii++;
    W205_lon = dctrl[dd];
    dd++;
    W205_lat = dctrl[dd];
    dd++;
    W205_rot = dctrl[dd];
    dd++;
    W206_x = dctrl[dd];
    dd++;
    W206_y = dctrl[dd];
    dd++;
    W207 = ictrl[ii];
    ii++;
    W208 = ictrl[ii];
    ii++;
    W209 = dctrl[dd];
    dd++;
    W210 = ictrl[ii];
    ii++;
    W211 = ictrl[ii];
    ii++;
    W212 = dctrl[dd];
    dd++;
    W213 = dctrl[dd];
    dd++;
    W214 = dctrl[dd];
    dd++;
    W215 = ictrl[ii];
    ii++;
    W216 = dctrl[dd];
    dd++;
    W217 = dctrl[dd];
    dd++;
    W218 = ictrl[ii];
    ii++;
    W219 = ictrl[ii];
    ii++;
    W220_n = ictrl[ii];
    ii++;
    W220_v = ictrl[ii];
    ii++;
    W221_w = dctrl[dd];
    dd++;
    W221_t = dctrl[dd];
    dd++;
    W222 = ictrl[ii];
    ii++;
    W222_r1 = dctrl[dd];
    dd++;
    W222_r2 = dctrl[dd];
    dd++;
    W223 = ictrl[ii];
    ii++;
    W224 = dctrl[dd];
    dd++;
    W225 = ictrl[ii];
    ii++;
    W226 = ictrl[ii];
    ii++;
    W227 = ictrl[ii];
    ii++;
    W228 = dctrl[dd];
    dd++;
    W229 = ictrl[ii];
    ii++;

    X10 = ictrl[ii];
    ii++;
    X11_u = ictrl[ii];
    ii++;
    X11_v = ictrl[ii];
    ii++;
    X11_w = ictrl[ii];
    ii++;
    X11_p = ictrl[ii];
    ii++;
    X11_q = ictrl[ii];
    ii++;
    X11_r = ictrl[ii];
    ii++;
    X12 = ictrl[ii];
    ii++;
    X13 = ictrl[ii];
    ii++;
    X14 = ictrl[ii];
    ii++;
    X15 = ictrl[ii];
    ii++;
    X16 = ictrl[ii];
    ii++;
    X16_n = dctrl[dd];
    dd++;
    X16_d50 = dctrl[dd];
    dd++;
    X16_alpha = dctrl[dd];
    dd++;
    X16_beta = dctrl[dd];
    dd++;
    X19 = ictrl[ii];
    ii++;
    X20 = ictrl[ii];
    ii++;
    X21 = ictrl[ii];
    ii++;
    X21_d = dctrl[dd];
    dd++;
    X22 = ictrl[ii];
    ii++;
    X22_m = dctrl[dd];
    dd++;
    X23 = ictrl[ii];
    ii++;
    X23_x = dctrl[dd];
    dd++;
    X23_y = dctrl[dd];
    dd++;
    X23_z = dctrl[dd];
    dd++;
    X24 = ictrl[ii];
    ii++;
    X24_Ix = dctrl[dd];
    dd++;
    X24_Iy = dctrl[dd];
    dd++;
    X24_Iz = dctrl[dd];
    dd++;
    X25_Cp = dctrl[dd];
    dd++;
    X25_Cq = dctrl[dd];
    dd++;
    X25_Cr = dctrl[dd];
    dd++;
    X26_Cu = dctrl[dd];
    dd++;
    X26_Cv = dctrl[dd];
    dd++;
    X26_Cw = dctrl[dd];
    dd++;
    X17 = dctrl[dd];
    dd++;
    X18 = dctrl[dd];
    dd++;
    X27 = ictrl[ii];
    ii++;
    X28 = ictrl[ii];
    ii++;
    X29_d = dctrl[dd];
    dd++;
    X29_a = dctrl[dd];
    dd++;
    X30 = dctrl[dd];
    dd++;
    X47 = dctrl[dd];
    dd++;
    X47_n = ictrl[ii];
    ii++;
    X35 = ictrl[ii];
    ii++;
    X36 = ictrl[ii];
    ii++;
    X37 = ictrl[ii];
    ii++;
    X31 = ictrl[ii];
    ii++;
    X32 = ictrl[ii];
    ii++;
    X33 = ictrl[ii];
    ii++;
    X34 = ictrl[ii];
    ii++;
    X38 = ictrl[ii];
    ii++;
    X39 = ictrl[ii];
    ii++;
    X40 = ictrl[ii];
    ii++;
    X41 = dctrl[dd];
    dd++;
    X42 = dctrl[dd];
    dd++;
    X43 = dctrl[dd];
    dd++;
    X44 = dctrl[dd];
    dd++;
    X51 = dctrl[dd];
    dd++;
    X45 = ictrl[ii];
    ii++;
    X46 = ictrl[ii];
    ii++;
    X48 = ictrl[ii];
    ii++;
    X49 = ictrl[ii];
    ii++;
    X50 = ictrl[ii];
    ii++;
    X60 = ictrl[ii];
    ii++;
    X100 = ictrl[ii];
    ii++;
    X100_x = dctrl[dd];
    dd++;
    X100_y = dctrl[dd];
    dd++;
    X100_z = dctrl[dd];
    dd++;
    X101 = ictrl[ii];
    ii++;
    X101_phi = dctrl[dd];
    dd++;
    X101_theta = dctrl[dd];
    dd++;
    X101_psi = dctrl[dd];
    dd++;
    X102 = ictrl[ii];
    ii++;
    X103 = ictrl[ii];
    ii++;
    X103_p = dctrl[dd];
    dd++;
    X103_q = dctrl[dd];
    dd++;
    X103_r = dctrl[dd];
    dd++;
    X110 = ictrl[ii];
    ii++;
    X111 = ictrl[ii];
    ii++;
    X120 = ictrl[ii];
    ii++;
    X120_rad = dctrl[dd];
    dd++;
    X120_xc = dctrl[dd];
    dd++;
    X120_yc = dctrl[dd];
    dd++;
    X120_zc = dctrl[dd];
    dd++;
    X131 = ictrl[ii];
    ii++;
    X131_rad = dctrl[dd];
    dd++;
    X131_h = dctrl[dd];
    dd++;
    X131_xc = dctrl[dd];
    dd++;
    X131_yc = dctrl[dd];
    dd++;
    X131_zc = dctrl[dd];
    dd++;
    X132 = ictrl[ii];
    ii++;
    X132_rad = dctrl[dd];
    dd++;
    X132_h = dctrl[dd];
    dd++;
    X132_xc = dctrl[dd];
    dd++;
    X132_yc = dctrl[dd];
    dd++;
    X132_zc = dctrl[dd];
    dd++;
    X133 = ictrl[ii];
    ii++;
    X133_rad = dctrl[dd];
    dd++;
    X133_h = dctrl[dd];
    dd++;
    X133_xc = dctrl[dd];
    dd++;
    X133_yc = dctrl[dd];
    dd++;
    X133_zc = dctrl[dd];
    dd++;
    X153 = ictrl[ii];
    ii++;
    X153_xs = dctrl[dd];
    dd++;
    X153_xe = dctrl[dd];
    dd++;
    X153_ys = dctrl[dd];
    dd++;
    X153_ye = dctrl[dd];
    dd++;
    X153_zs = dctrl[dd];
    dd++;
    X153_ze = dctrl[dd];
    dd++;
    X163 = ictrl[ii];
    ii++;
    X164 = ictrl[ii];
    ii++;
    X170 = ictrl[ii];
    ii++;
    X170_xs = dctrl[dd];
    dd++;
    X170_xe = dctrl[dd];
    dd++;
    X170_ys = dctrl[dd];
    dd++;
    X170_ye = dctrl[dd];
    dd++;
    X170_zs = dctrl[dd];
    dd++;
    X170_ze = dctrl[dd];
    dd++;
    X171 = ictrl[ii];
    ii++;
    X171_xs = dctrl[dd];
    dd++;
    X171_xe = dctrl[dd];
    dd++;
    X171_ys = dctrl[dd];
    dd++;
    X171_ye = dctrl[dd];
    dd++;
    X171_zs = dctrl[dd];
    dd++;
    X171_z1 = dctrl[dd];
    dd++;
    X171_ze = dctrl[dd];
    dd++;
    X172 = ictrl[ii];
    ii++;
    X172_xs = dctrl[dd];
    dd++;
    X172_xe = dctrl[dd];
    dd++;
    X172_ys = dctrl[dd];
    dd++;
    X172_ye = dctrl[dd];
    dd++;
    X172_zs = dctrl[dd];
    dd++;
    X172_z1 = dctrl[dd];
    dd++;
    X172_z2 = dctrl[dd];
    dd++;
    X172_ze = dctrl[dd];
    dd++;
    X180 = ictrl[ii];
    ii++;
    X181 = ictrl[ii];
    ii++;
    X181_x = dctrl[dd];
    dd++;
    X181_y = dctrl[dd];
    dd++;
    X181_z = dctrl[dd];
    dd++;
    X182 = ictrl[ii];
    ii++;
    X182_dx = dctrl[dd];
    dd++;
    X182_dy = dctrl[dd];
    dd++;
    X182_dz = dctrl[dd];
    dd++;
    X183 = ictrl[ii];
    ii++;
    X183_x = dctrl[dd];
    dd++;
    X183_y = dctrl[dd];
    dd++;
    X183_z = dctrl[dd];
    dd++;
    X183_phi = dctrl[dd];
    dd++;
    X183_theta = dctrl[dd];
    dd++;
    X183_psi = dctrl[dd];
    dd++;
    X184 = ictrl[ii];
    ii++;
    X185 = ictrl[ii];
    ii++;
    X179 = dctrl[dd];
    dd++;
    X186 = dctrl[dd];
    dd++;
    X187 = dctrl[dd];
    dd++;
    X188 = ictrl[ii];
    ii++;
    X189 = ictrl[ii];
    ii++;
    X190 = ictrl[ii];
    ii++;
    X195 = ictrl[ii];
    ii++;
    X196 = ictrl[ii];
    ii++;
    X191 = ictrl[ii];
    ii++;
    X192 = ictrl[ii];
    ii++;
    X193 = ictrl[ii];
    ii++;
    X200 = ictrl[ii];
    ii++;
    X201 = ictrl[ii];
    ii++;
    X202 = ictrl[ii];
    ii++;
    X203 = ictrl[ii];
    ii++;
    X204 = ictrl[ii];
    ii++;
    X208 = ictrl[ii];
    ii++;
    X209 = ictrl[ii];
    ii++;
    X212 = ictrl[ii];
    ii++;
    X213 = ictrl[ii];
    ii++;
    X194 = ictrl[ii];
    ii++;
    X199 = ictrl[ii];
    ii++;
    X197 = dctrl[dd];
    dd++;
    X198 = ictrl[ii];
    ii++;
    X198_c = dctrl[dd];
    dd++;
    X205 = ictrl[ii];
    ii++;
    X206 = ictrl[ii];
    ii++;
    X206_ts = dctrl[dd];
    dd++;
    X206_te = dctrl[dd];
    dd++;
    X207 = ictrl[ii];
    ii++;
    X207_ts = dctrl[dd];
    dd++;
    X207_te = dctrl[dd];
    dd++;
    X210 = ictrl[ii];
    ii++;
    X210_u = dctrl[dd];
    dd++;
    X210_v = dctrl[dd];
    dd++;
    X210_w = dctrl[dd];
    dd++;
    X211 = ictrl[ii];
    ii++;
    X211_p = dctrl[dd];
    dd++;
    X211_q = dctrl[dd];
    dd++;
    X211_r = dctrl[dd];
    dd++;
    X240 = ictrl[ii];
    ii++;
    X241 = dctrl[dd];
    dd++;
    X242_x = dctrl[dd];
    dd++;
    X242_y = dctrl[dd];
    dd++;
    X242_z = dctrl[dd];
    dd++;
    X243 = dctrl[dd];
    dd++;
    X310 = ictrl[ii];
    ii++;
    X311 = ictrl[ii];
    ii++;
    X312 = ictrl[ii];
    ii++;
    X313 = ictrl[ii];
    ii++;
    X314 = ictrl[ii];
    ii++;
    X315 = ictrl[ii];
    ii++;
    X320 = ictrl[ii];
    ii++;
    X321 = ictrl[ii];
    ii++;
    X323_m = dctrl[dd];
    dd++;
    X323_d = dctrl[dd];
    dd++;
    X323_l = dctrl[dd];
    dd++;
    X324 = ictrl[ii];
    ii++;
    X326 = ictrl[ii];
    ii++;
    X327 = ictrl[ii];
    ii++;
    X328 = ictrl[ii];
    ii++;
    X330 = ictrl[ii];
    ii++;
    X340 = ictrl[ii];
    ii++;
    X350 = ictrl[ii];
    ii++;
    X325_dt = dctrl[dd];
    dd++;
    X325_relX = dctrl[dd];
    dd++;
    X325_relY = dctrl[dd];
    dd++;
    X325_relZ = dctrl[dd];
    dd++;
    X400 = ictrl[ii];
    ii++;
    X401_p0 = dctrl[dd];
    dd++;
    X401_cl = dctrl[dd];
    dd++;
    X401_cb = dctrl[dd];
    dd++;
    X401_a = dctrl[dd];
    dd++;
    X410 = ictrl[ii];
    ii++;
    X402 = ictrl[ii];
    ii++;
    X411 = ictrl[ii];
    ii++;
    X500 = ictrl[ii];
    ii++;
    X501 = ictrl[ii];
    ii++;
    X502 = ictrl[ii];
    ii++;
    X503 = ictrl[ii];
    ii++;
    X504 = ictrl[ii];
    ii++;
    X501_ax = dctrl[dd];
    dd++;
    X501_ay = dctrl[dd];
    dd++;
    X501_az = dctrl[dd];
    dd++;
    X501_xa = dctrl[dd];
    dd++;
    X501_ya = dctrl[dd];
    dd++;
    X501_za = dctrl[dd];
    dd++;
    X502_B = dctrl[dd];
    dd++;
    X503_K = dctrl[dd];
    dd++;
    X503_B = dctrl[dd];
    dd++;
    X504_qmin = dctrl[dd];
    dd++;
    X504_qmax = dctrl[dd];
    dd++;
    X504_K = dctrl[dd];
    dd++;
    X504_C = dctrl[dd];
    dd++;
    X505 = ictrl[ii];
    ii++;
    X506 = ictrl[ii];
    ii++;
    X507 = ictrl[ii];
    ii++;
    X508 = ictrl[ii];
    ii++;
    X510 = ictrl[ii];
    ii++;
    X505_Fmax = dctrl[dd];
    dd++;
    X505_Pmax = dctrl[dd];
    dd++;
    X506_T = dctrl[dd];
    dd++;
    X506_C = dctrl[dd];
    dd++;
    X507_t = dctrl[dd];
    dd++;
    X507_K = dctrl[dd];
    dd++;
    X507_C = dctrl[dd];
    dd++;
    X508_t = dctrl[dd];
    dd++;
    X510_B = dctrl[dd];
    dd++;
    X510_Fc = dctrl[dd];
    dd++;
    X510_veps = dctrl[dd];
    dd++;

    Y1 = ictrl[ii];
    ii++;
    Y2 = ictrl[ii];
    ii++;
    Y3 = ictrl[ii];
    ii++;
    Y4 = ictrl[ii];
    ii++;
    Y40 = ictrl[ii];
    ii++;
    Y60 = ictrl[ii];
    ii++;
    Y71 = ictrl[ii];
    ii++;
    Y72 = ictrl[ii];
    ii++;
    Y73 = ictrl[ii];
    ii++;
    Y74 = ictrl[ii];
    ii++;

    Z10 = ictrl[ii];
    ii++;
    Z11 = ictrl[ii];
    ii++;
    Z12_cdx = dctrl[dd];
    dd++;
    Z12_cdy = dctrl[dd];
    dd++;
    Z12_cdz = dctrl[dd];
    dd++;
    Z12_ckx = dctrl[dd];
    dd++;
    Z12_cky = dctrl[dd];
    dd++;
    Z12_ckz = dctrl[dd];
    dd++;
    Z20 = ictrl[ii];
    ii++;
    Z21 = dctrl[dd];
    dd++;
    Z30 = ictrl[ii];
    ii++;
    Z60 = ictrl[ii];
    ii++;
    Z31 = dctrl[dd];
    dd++;
    Z40 = ictrl[ii];
    ii++;
    Z50 = ictrl[ii];
    ii++;

    // --------------------------

    if(A581>0)
    {
        Darray(A581_xs,A581);
        Darray(A581_xe,A581);
        Darray(A581_ys,A581);
        Darray(A581_ye,A581);
        Darray(A581_zs,A581);
        Darray(A581_ze,A581);
    }

    if(A583>0)
    {
        Darray(A583_xc,A583);
        Darray(A583_zc,A583);
        Darray(A583_ys,A583);
        Darray(A583_ye,A583);
        Darray(A583_r,A583);
    }

    if(A584>0)
    {
        Darray(A584_xc,A584);
        Darray(A584_yc,A584);
        Darray(A584_zs,A584);
        Darray(A584_ze,A584);
        Darray(A584_r,A584);
    }

    if(A585>0)
    {
        Darray(A585_xm1,A585);
        Darray(A585_ym1,A585);
        Darray(A585_zm1,A585);
        Darray(A585_r1,A585);
        Darray(A585_xm2,A585);
        Darray(A585_ym2,A585);
        Darray(A585_zm2,A585);
        Darray(A585_r2,A585);
    }

    if(A586>0)
    {
        Darray(A586_xm,A586);
        Darray(A586_ym,A586);
        Darray(A586_zm,A586);
        Darray(A586_r,A586);
    }

    if(A587>0)
    {
        Darray(A587_xs,A587);
        Darray(A587_xe,A587);
        Darray(A587_ys,A587);
        Darray(A587_ye,A587);
        Darray(A587_zs,A587);
        Darray(A587_ze,A587);
    }

    if(A588>0)
    {
        Darray(A588_xs,A588);
        Darray(A588_xe,A588);
        Darray(A588_ys,A588);
        Darray(A588_ye,A588);
        Darray(A588_zs,A588);
        Darray(A588_ze,A588);
    }

    if(A589>0)
    {
        Darray(A589_xs,A589);
        Darray(A589_xe,A589);
        Darray(A589_ys,A589);
        Darray(A589_ye,A589);
        Darray(A589_zs,A589);
        Darray(A589_ze,A589);
    }

    if(B71>0)
    {
        Darray(B71_val,B71);
        Darray(B71_dist,B71);
        Darray(B71_b,B71);
        Darray(B71_x,B71);
        Darray(B71_y,B71);
    }

    if(B106>0)
    {
        Darray(B106_b,B106);
        Darray(B106_x,B106);
        Darray(B106_y,B106);
    }

    if(B107>0)
    {
        Darray(B107_xs,B107);
        Darray(B107_xe,B107);
        Darray(B107_ys,B107);
        Darray(B107_ye,B107);
        Darray(B107_d,B107);
    }

    if(B108>0)
    {
        Darray(B108_xs,B108);
        Darray(B108_xe,B108);
        Darray(B108_ys,B108);
        Darray(B108_ye,B108);
        Darray(B108_d,B108);
    }

    if(B500>0)
    {
        Iarray(B500_id,B500);
        Iarray(B500_type,B500);
        Darray(B500_H,B500);
        Darray(B500_T,B500);
    }

    if(B501>0)
    {
        Iarray(B501_id,B501);
        Darray(B501_dir,B501);
        Darray(B501_phase,B501);
        Darray(B501_ts,B501);
        Darray(B501_te,B501);
        Darray(B501_tramp,B501);
    }

    if(B502>0)
    {
        Iarray(B502_id,B502);
        Darray(B502_x,B502);
        Darray(B502_y,B502);
    }

    if(B504>0)
    {
        Iarray(B504_id,B504);
        Iarray(B504_seed,B504);
    }

    if(B520>0)
    {
        Iarray(B520_id,B520);
        Iarray(B520_method,B520);
        Iarray(B520_prio,B520);
    }

    if(B521>0)
    {
        Iarray(B521_id,B521);
        Iarray(B521_edge,B521);
        Darray(B521_s0,B521);
        Darray(B521_s1,B521);
        Darray(B521_w,B521);
    }

    if(B524>0)
    {
        Iarray(B524_id,B524);
        Iarray(B524_src,B524);
    }

    if(B510>0)
    {
        Iarray(B510_id,B510);
        Iarray(B510_mode,B510);
        Darray(B510_dir,B510);
        Darray(B510_tramp,B510);
    }

    if(B511>0)
    {
        Iarray(B511_id,B511);
        Darray(B511_a,B511);
        Darray(B511_T,B511);
        Darray(B511_phase,B511);
    }

    if(B514>0)
    {
        Iarray(B514_id,B514);
        Darray(B514_eta0,B514);
        Darray(B514_U,B514);
        Darray(B514_V,B514);
    }

    if(B515>0)
    {
        Iarray(B515_id,B515);
        Darray(B515_x0,B515);
        Darray(B515_y0,B515);
        Darray(B515_href,B515);
    }

    if(B523>0)
    {
        Iarray(B523_id,B523);
        Iarray(B523_bg,B523);
    }

    if(B505>0)
    {
        Iarray(B505_id,B505);
        Iarray(B505_frame,B505);
    }

    if(B513>0)
    {
        Iarray(B513_id,B513);
        Iarray(B513_profile,B513);
        Darray(B513_par,B513);
    }

    if(B525>0)
    {
        Iarray(B525_id,B525);
        Darray(B525_Q,B525);
        Darray(B525_tramp,B525);
    }

    if(B522>0)
    {
        Iarray(B522_id,B522);
        Iarray(B522_b,B522);
    }
    
    if(B202>0)
    {
        Darray(B202_t,B202);
        Darray(B202_n,B202);
        Darray(B202_d50,B202);
        Darray(B202_alpha,B202);
        Darray(B202_beta,B202);
    }
    
    if(B210>0)
    {
        Darray(B210_xs,B210);
        Darray(B210_xe,B210);
        Darray(B210_ys,B210);
        Darray(B210_ye,B210);
        Darray(B210_zs,B210);
        Darray(B210_ze,B210);
    }
    
    if(B212>0)
    {
        Darray(B212_xc,B212);
        Darray(B212_zc,B212);
        Darray(B212_ys,B212);
        Darray(B212_ye,B212);
        Darray(B212_r,B212);
    }

    if(B213>0)
    {
        Darray(B213_xc,B213);
        Darray(B213_yc,B213);
        Darray(B213_zs,B213);
        Darray(B213_ze,B213);
        Darray(B213_r,B213);
    }
    
    if(B214>0)
    {
        Darray(B214_xm1,B214);
        Darray(B214_ym1,B214);
        Darray(B214_zm1,B214);
        Darray(B214_r1,B214);
        Darray(B214_xm2,B214);
        Darray(B214_ym2,B214);
        Darray(B214_zm2,B214);
        Darray(B214_r2,B214);
    }
    
    if(B215>0)
    {
        Darray(B215_xm,B215);
        Darray(B215_ym,B215);
        Darray(B215_zm,B215);
        Darray(B215_r,B215);
    }
    
    if(B217>0)
    {
        Darray(B217_xs,B217);
        Darray(B217_xe,B217);
        Darray(B217_ys,B217);
        Darray(B217_ye,B217);
        Darray(B217_zs,B217);
        Darray(B217_ze,B217);
    }
    
    if(B218>0)
    {
        Darray(B218_xs,B218);
        Darray(B218_xe,B218);
        Darray(B218_ys,B218);
        Darray(B218_ye,B218);
        Darray(B218_zs,B218);
        Darray(B218_ze,B218);
    }
    
    if(B219>0)
    {
        Darray(B219_xs,B219);
        Darray(B219_xe,B219);
        Darray(B219_ys,B219);
        Darray(B219_ye,B219);
        Darray(B219_zs,B219);
        Darray(B219_ze,B219);
    }
    
    if(B240>0)
    {    
        Darray(B240_C,B240);
        Darray(B240_D,B240);
        Darray(B240_xs,B240);
        Darray(B240_xe,B240);
        Darray(B240_ys,B240);
        Darray(B240_ye,B240);
        Darray(B240_zs,B240);
        Darray(B240_ze,B240);
    }
    
    if(B270>0)
    {    
        Darray(B270_xs,B270);
        Darray(B270_xe,B270);
        Darray(B270_ys,B270);
        Darray(B270_ye,B270);
        Darray(B270_zs,B270);
        Darray(B270_ze,B270);
        Darray(B270_n,B270);
        Darray(B270_d50,B270);
        Darray(B270_alpha,B270);
        Darray(B270_beta,B270);
    }
    
    if(B274>0)
    {
        Darray(B274_xc,B274);
        Darray(B274_yc,B274);
        Darray(B274_zs,B274);
        Darray(B274_ze,B274);
        Darray(B274_r,B274);
        Darray(B274_n,B274);
        Darray(B274_d50,B274);
        Darray(B274_alpha,B274);
        Darray(B274_beta,B274);
    }

    if(B281>0)
    {
        Darray(B281_xs,B281);
        Darray(B281_xe,B281);
        Darray(B281_ys,B281);
        Darray(B281_ye,B281);
        Darray(B281_zs,B281);
        Darray(B281_ze,B281);
        Darray(B281_n,B281);
        Darray(B281_d50,B281);
        Darray(B281_alpha,B281);
        Darray(B281_beta,B281);
    }

    if(B282>0)
    {
        Darray(B282_xs,B282);
        Darray(B282_xe,B282);
        Darray(B282_ys,B282);
        Darray(B282_ye,B282);
        Darray(B282_zs,B282);
        Darray(B282_ze,B282);
        Darray(B282_n,B282);
        Darray(B282_d50,B282);
        Darray(B282_alpha,B282);
        Darray(B282_beta,B282);
    }

    if(B291>0)
    {
        Darray(B291_xs,B291);
        Darray(B291_xe,B291);
        Darray(B291_ys,B291);
        Darray(B291_ye,B291);
        Darray(B291_zs,B291);
        Darray(B291_ze,B291);
        Darray(B291_d,B291);
        Darray(B291_n,B291);
        Darray(B291_d50,B291);
        Darray(B291_alpha,B291);
        Darray(B291_beta,B291);
    }

    if(B310>0)
    {
        Darray(B310_xs,B310);
        Darray(B310_xe,B310);
        Darray(B310_ys,B310);
        Darray(B310_ye,B310);
        Darray(B310_zs,B310);
        Darray(B310_ze,B310);
        Darray(B310_N,B310);
        Darray(B310_D,B310);
        Darray(B310_Cd,B310);
    }

    if(B321>0)
    {
        Darray(B321_xs,B321);
        Darray(B321_xe,B321);
        Darray(B321_ys,B321);
        Darray(B321_ye,B321);
        Darray(B321_zs,B321);
        Darray(B321_ze,B321);
        Darray(B321_N,B321);
        Darray(B321_D,B321);
        Darray(B321_Cd,B321);
    }

    if(B322>0)
    {
        Darray(B322_xs,B322);
        Darray(B322_xe,B322);
        Darray(B322_ys,B322);
        Darray(B322_ye,B322);
        Darray(B322_zs,B322);
        Darray(B322_ze,B322);
        Darray(B322_N,B322);
        Darray(B322_D,B322);
        Darray(B322_Cd,B322);
    }

    if(B411>0)
    {
        Iarray(B411_ID,B411);
        Darray(B411_Q,B411);
    }

    if(B412>0)
    {
        Iarray(B412_ID,B412);
        Darray(B412_pressBC,B412);
    }

    if(B413>0)
    {
        Iarray(B413_ID,B413);
        Darray(B413_h,B413);
    }

    if(B414>0)
    {
        Iarray(B414_ID,B414);
        Darray(B414_Uio,B414);
    }

    if(B415>0)
    {
        Iarray(B415_ID,B415);
        Darray(B415_U,B415);
        Darray(B415_V,B415);
        Darray(B415_W,B415);
    }

    if(B416>0)
    {
        Iarray(B416_ID,B416);
        Darray(B416_alpha,B416);
    }

    if(B417>0)
    {
        Iarray(B417_ID,B417);
        Darray(B417_Nx,B417);
        Darray(B417_Ny,B417);
        Darray(B417_Nz,B417);
    }

    if(B418>0)
    {
        Iarray(B418_ID,B418);
        Iarray(B418_pio,B418);
    }

    if(B421>0)
    {
        Iarray(B421_ID,B421);
        Iarray(B421_Q,B421);
    }

    if(B422>0)
    {
        Iarray(B422_ID,B422);
        Iarray(B422_FSF,B422);
    }

    if(B440>0)
    {
        Iarray(B440_ID,B440);
        Iarray(B440_face,B440);
        Darray(B440_xs,B440);
        Darray(B440_xe,B440);
        Darray(B440_ys,B440);
        Darray(B440_ye,B440);
    }

    if(B441>0)
    {
        Iarray(B441_ID,B441);
        Iarray(B441_face,B441);
        Darray(B441_xs,B441);
        Darray(B441_xe,B441);
        Darray(B441_ys,B441);
        Darray(B441_ye,B441);
        Darray(B441_zs,B441);
        Darray(B441_ze,B441);
    }

    if(B442>0)
    {
        Iarray(B442_ID,B442);
        Iarray(B442_face,B442);
        Darray(B442_xm,B442);
        Darray(B442_ym,B442);
        Darray(B442_zm,B442);
        Darray(B442_r,B442);
    }

    if(C75>0)
    {
        Darray(C75_x,C75);
        Darray(C75_z,C75);

        Darray(C75_a,C75);
        Darray(C75_s,C75);
        Darray(C75_l,C75);
        Darray(C75_v,C75);
    }

    if(F70>0)
    {
        Darray(F70_xs,F70);
        Darray(F70_xe,F70);

        Darray(F70_ys,F70);
        Darray(F70_ye,F70);

        Darray(F70_zs,F70);
        Darray(F70_ze,F70);
    }

    if(F71>0)
    {
        Darray(F71_xs,F71);
        Darray(F71_xe,F71);

        Darray(F71_ys,F71);
        Darray(F71_ye,F71);

        Darray(F71_zs,F71);
        Darray(F71_ze,F71);
    }

    if(F72>0)
    {
        Darray(F72_xs,F72);
        Darray(F72_xe,F72);

        Darray(F72_ys,F72);
        Darray(F72_ye,F72);

        Darray(F72_h,F72);
    }

    if(G54>0)
    {
        Iarray(G54_b,G54);
        Iarray(G54_t,G54);
        Darray(G54_v,G54);
    }

    if(G10>0)
    {
        Darray(G10_xs,G10);
        Darray(G10_xe,G10);
        Darray(G10_ys,G10);
        Darray(G10_ye,G10);
    }

    if(G11>0)
    {
        Darray(G11_xs,G11);
        Darray(G11_xe,G11);
        Darray(G11_ys,G11);
        Darray(G11_ye,G11);
    }

    if(G15>0)
    {
        Darray(G15_xs,G15);
        Darray(G15_xe,G15);
        Darray(G15_ys,G15);
        Darray(G15_ye,G15);
        Darray(G15_zs,G15);
        Darray(G15_ze,G15);
    }

    if(G16>0)
    {
        Darray(G16_l,G16);
        Darray(G16_xs,G16);
        Darray(G16_xe,G16);
        Darray(G16_ys,G16);
        Darray(G16_ye,G16);
        Darray(G16_zs,G16);
        Darray(G16_ze,G16);
    }

    if(A760>0)
    {
        Darray(A760_x,A760);
        Darray(A760_y,A760);
    }

    if(A611>0)
    {
        Darray(A611_z,A611);
        Darray(A611_c,A611);
    }

    if(A630>0)
    {
        Darray(A630_x1,A630);
        Darray(A630_x2,A630);
        Darray(A630_y1,A630);
        Darray(A630_y2,A630);
        Darray(A630_l,A630);
    }

    if(A612>0)
    {
        Darray(A612_z,A612);
        Darray(A612_c,A612);
    }

    if(A722>0)
    {
        Darray(A722_xs,A722);
        Darray(A722_ys,A722);
        Darray(A722_xe,A722);
        Darray(A722_ye,A722);
        Darray(A722_kt,A722);
        Darray(A722_kr,A722);
        Darray(A722_zc,A722);
    }

    if(A725>0)
    {
        Darray(A725_n,A725);
        Darray(A725_t,A725);
        Darray(A725_a,A725);
        Darray(A725_b,A725);
        Darray(A725_c,A725);
    }

    if(A726>0)
    {
        Darray(A726_n,A726);
        Darray(A726_p,A726);
    }

    if(F112>0)
    {
        Darray(F112_xs,F112);
        Darray(F112_xe,F112);

        Darray(F112_ys,F112);
        Darray(F112_ye,F112);

        Darray(F112_zs,F112);
        Darray(F112_ze,F112);
    }

    if(F113>0)
    {
        Darray(F113_xs,F113);
        Darray(F113_xe,F113);

        Darray(F113_ys,F113);
        Darray(F113_ye,F113);

        Darray(F113_zs,F113);
        Darray(F113_ze,F113);
    }

    if(F114>0)
    {
        Darray(F114_xs,F114);
        Darray(F114_xe,F114);

        Darray(F114_ys,F114);
        Darray(F114_ye,F114);

        Darray(F114_zs,F114);
        Darray(F114_ze,F114);
    }

    if(F115>0)
    {
        Darray(F115_xs,F115);
        Darray(F115_xe,F115);

        Darray(F115_ys,F115);
        Darray(F115_ye,F115);

        Darray(F115_zs,F115);
        Darray(F115_ze,F115);
    }

    if(F369>0)
    {
        Darray(F369_x,F369);
        Darray(F369_z,F369);

        Darray(F369_a,F369);
        Darray(F369_s,F369);
        Darray(F369_l,F369);
        Darray(F369_v,F369);
    }

    if(F370>0)
    {
        Darray(F370_xs,F370);
        Darray(F370_xe,F370);

        Darray(F370_ys,F370);
        Darray(F370_ye,F370);

        Darray(F370_zs,F370);
        Darray(F370_ze,F370);
    }

    if(F371>0)
    {
        Darray(F371_xs,F371);
        Darray(F371_xe,F371);

        Darray(F371_ys,F371);
        Darray(F371_ye,F371);

        Darray(F371_zs,F371);
        Darray(F371_ze,F371);
    }

    if(F374>0)
    {
        Darray(F374_xc,F374);
        Darray(F374_zc,F374);
        Darray(F374_r,F374);
    }

    if(F375>0)
    {
        Darray(F375_xc,F375);
        Darray(F375_zc,F375);
        Darray(F375_r,F375);
    }

    if(F378>0)
    {
        Darray(F378_xc,F378);
        Darray(F378_yc,F378);
        Darray(F378_zc,F378);
        Darray(F378_r,F378);
    }

    if(F379>0)
    {
        Darray(F379_xc,F379);
        Darray(F379_yc,F379);
        Darray(F379_zc,F379);
        Darray(F379_r,F379);
    }

    if(F390>0)
    {
        Darray(F390_xs,F390);
        Darray(F390_xe,F390);

        Darray(F390_ys,F390);
        Darray(F390_ye,F390);

        Darray(F390_zs,F390);
        Darray(F390_ze,F390);
    }

    if(F391>0)
    {
        Darray(F391_xs,F391);
        Darray(F391_xe,F391);

        Darray(F391_ys,F391);
        Darray(F391_ye,F391);

        Darray(F391_zs,F391);
        Darray(F391_ze,F391);
    }

    if(F394>0)
    {
        Darray(F394_xc,F394);
        Darray(F394_zc,F394);
        Darray(F394_r,F394);
    }

    if(F395>0)
    {
        Darray(F395_xc,F395);
        Darray(F395_zc,F395);
        Darray(F395_r,F395);
    }

    if(F398>0)
    {
        Darray(F398_xc,F398);
        Darray(F398_yc,F398);
        Darray(F398_zc,F398);
        Darray(F398_r,F398);
    }

    if(F399>0)
    {
        Darray(F399_xc,F399);
        Darray(F399_yc,F399);
        Darray(F399_zc,F399);
        Darray(F399_r,F399);
    }

    if(P35>0)
    {
        Darray(P35_ts,P35);
        Darray(P35_te,P35);
        Darray(P35_dt,P35);
    }

    if(P50>0)
    {
        Darray(P50_x,P50);
        Darray(P50_y,P50);
    }

    if(P198>0)
    {
        Darray(P198_x,P198);
        Darray(P198_y,P198);
    }

    if(P193>0)
    {
        Darray(P193_x,P193);
        Darray(P193_y,P193);
    }

    if(P51>0)
    {
        Darray(P51_x,P51);
        Darray(P51_y,P51);
    }

    if(P52>0)
        Darray(P52_y,P52);

    if(P56>0)
        Darray(P56_x,P56);

    if(P58>0)
    {
        Darray(P58_x,P58);
        Darray(P58_y,P58);
        Darray(P58_T,P58);
    }

    if(P61>0)
    {
        Darray(P61_x,P61);
        Darray(P61_y,P61);
        Darray(P61_z,P61);
    }

    if(P62>0)
    {
        Darray(P62_xs,P62);
        Darray(P62_xe,P62);

        Darray(P62_ys,P62);
        Darray(P62_ye,P62);

        Darray(P62_zs,P62);
        Darray(P62_ze,P62);
    }

    if(P63>0)
    {
        Darray(P63_x,P63);
        Darray(P63_y,P63);
    }

    if(P115>0)
    {
        Darray(P115_x,P115);
        Darray(P115_y,P115);
    }

    if(P64>0)
    {
        Darray(P64_x,P64);
        Darray(P64_y,P64);
        Darray(P64_z,P64);
    }

    if(P65>0)
    {
        Darray(P65_x,P65);
        Darray(P65_y,P65);
        Darray(P65_z,P65);
    }

    if(P66>0)
    {
        Darray(P66_x,P66);
        Darray(P66_y,P66);
        Darray(P66_z,P66);
    }

    if(P67>0)
    {
        Darray(P67_x,P67);
        Darray(P67_y,P67);
    }

    if(P68>0)
    {
        Darray(P68_x,P68);
        Darray(P68_y,P68);
    }

    if(P69>0)
    {
        Darray(P69_x,P69);
        Darray(P69_y,P69);
    }

    if(P81>0)
    {
        Darray(P81_xs,P81);
        Darray(P81_xe,P81);

        Darray(P81_ys,P81);
        Darray(P81_ye,P81);

        Darray(P81_zs,P81);
        Darray(P81_ze,P81);
    }

    if(P85>0)
    {
        Darray(P85_x,P85);
        Darray(P85_y,P85);
        Darray(P85_r,P85);
        Darray(P85_cd,P85);
        Darray(P85_cm,P85);
    }

    if(P88>0)
    {
        Darray(P88_x,P88);
        Darray(P88_y,P88);
    }

    if(P83>0)
    {
        Darray(P83_x,P83);
        Darray(P83_y,P83);
        Darray(P83_D,P83);
    }

    if(P84>0)
    {
        Darray(P84_x,P84);
        Darray(P84_y,P84);
        Darray(P84_D,P84);
    }

    if(P121>0)
    {
        Darray(P121_x,P121);
        Darray(P121_y,P121);
    }

    if(P123>0)
        Darray(P123_y,P123);

    if(P124>0)
        Darray(P124_x,P124);

    if(P125>0)
    {
        Darray(P125_x,P125);
        Darray(P125_y,P125);
    }

    if(P133>0)
        Darray(P133_y,P133);

    if(P134>0)
        Darray(P134_y,P134);

    if(P140>0)
    {
        Darray(P140_x,P140);
        Darray(P140_y,P140);
    }
    
    if(P144>0)
    {
        Darray(P144_xs,P144);
        Darray(P144_xe,P144);
        Darray(P144_ys,P144);
        Darray(P144_ye,P144);
        Iarray(P144_n,P144);
    }

    if(P145>0)
    {
        Darray(P145_xs,P145);
        Darray(P145_xe,P145);
        Darray(P145_ys,P145);
        Darray(P145_ye,P145);
        Iarray(P145_n,P145);
        Darray(P145_tbegin,P145);
        Darray(P145_tend,P145);
    }

    if(P146>0)
    {
        Darray(P146_y,P146);
        Darray(P146_tbegin,P146);
        Darray(P146_tend,P146);
    }

    if(P147>0)
    {
        Darray(P147_x,P147);
        Darray(P147_tbegin,P147);
        Darray(P147_tend,P147);
    }

    if(P148>0)
    {
        Darray(P148_x,P148);
        Darray(P148_y,P148);
        Darray(P148_tbegin,P148);
        Darray(P148_tend,P148);
    }

    if(P167>0)
        Darray(P167_x,P167);

    if(P168>0)
    {
        Darray(P168_x,P168);
        Darray(P168_zs,P168);
        Darray(P168_ze,P168);
    }

    if(P184>0)
    {
        Iarray(P184_its,P184);
        Iarray(P184_ite,P184);
        Iarray(P184_dit,P184);
    }

    if(P185>0)
    {
        Darray(P185_ts,P185);
        Darray(P185_te,P185);
        Darray(P185_dt,P185);
    }

    if(P186>0)
    {
        Darray(P186_tstart,P186);
        Darray(P186_tend,P186);
    }

    if(P194>0)
    {
        Iarray(P194_its,P194);
        Iarray(P194_ite,P194);
        Iarray(P194_dit,P194);
    }

    if(P195>0)
    {
        Darray(P195_ts,P195);
        Darray(P195_te,P195);
        Darray(P195_dt,P195);
    }

    if(P230>0)
    {
        Darray(P230_x,P230);
    }

    if(P240>0)
    {
        Darray(P240_x,P240);
    }

    if(P351>0)
    {
        Darray(P351_x,P351);
        Darray(P351_y,P351);
    }

    if(P352>0)
    {
        Darray(P352_x,P352);
        Darray(P352_y,P352);
    }

    if(Q61>0)
    {
        Darray(Q61_x,Q61);
        Darray(Q61_y,Q61);
        Darray(Q61_z,Q61);
        Iarray(Q61_i,Q61);
    }

    if(Q73>0)
    {
        Darray(Q73_val,Q73);
        Darray(Q73_dist,Q73);
        Darray(Q73_b,Q73);
        Darray(Q73_x,Q73);
        Darray(Q73_y,Q73);
    }

    if(Q110>0)
    {
        Darray(Q110_xs,Q110);
        Darray(Q110_xe,Q110);

        Darray(Q110_ys,Q110);
        Darray(Q110_ye,Q110);

        Darray(Q110_zs,Q110);
        Darray(Q110_ze,Q110);
    }
    if(Q111>0)
    {
        Darray(Q111_xs,Q111);
        Darray(Q111_xe,Q111);

        Darray(Q111_ys,Q111);
        Darray(Q111_ye,Q111);

        Darray(Q111_zs,Q111);
        Darray(Q111_ze,Q111);
    }

    if(S73>0)
    {
        Darray(S73_val,S73);
        Darray(S73_dist,S73);
        Darray(S73_b,S73);
        Darray(S73_x,S73);
        Darray(S73_y,S73);
    }

    if(S74>0)
    {
        Darray(S74_xs,S74);
        Darray(S74_xe,S74);
        Darray(S74_ys,S74);
        Darray(S74_ye,S74);
    }

    if(S76>0)
    {
        Darray(S76_xs,S76);
        Darray(S76_xe,S76);
        Darray(S76_ys,S76);
        Darray(S76_ye,S76);
    }

    if(S216>0)
    {
        Darray(S216_x,S216);
        Darray(S216_y,S216);
        Darray(S216_z,S216);
    }
    
    if(S75>0)
    {
        Darray(S75_x,S75);
        Darray(S75_dist,S75);
    }

    if(S51>0)
    {
        Darray(S51_d,S51);
        Darray(S51_fa,S51);
        Darray(S51_fs,S51);
    }

    if(W41>0)
    {
        Darray(W41_xc,W41);
        Darray(W41_yc,W41);
        Darray(W41_zs,W41);
        Darray(W41_ze,W41);
        Darray(W41_vel,W41);
        Darray(W41_beta,W41);
    }

    if(W147>0)
    {
        Darray(W147_xs,W147);
        Darray(W147_xe,W147);
        Darray(W147_ys,W147);
        Darray(W147_ye,W147);
        Darray(W147_zs,W147);
        Darray(W147_ze,W147);
    }

    if(W148>0)
    {
        Darray(W148_x1,W148);
        Darray(W148_z1,W148);
        Darray(W148_x2,W148);
        Darray(W148_z2,W148);
        Darray(W148_x3,W148);
        Darray(W148_z3,W148);
    }

    if(W151>0)
    {
        Darray(W151_xs,W151);
        Darray(W151_xe,W151);
        Darray(W151_ys,W151);
        Darray(W151_ye,W151);
        Darray(W151_z,W151);
    }

    if(W152>0)
    {
        Darray(W152_xs,W152);
        Darray(W152_xe,W152);
        Darray(W152_ys,W152);
        Darray(W152_ye,W152);
        Darray(W152_d,W152);
    }

    if(W153>0)
    {
        Darray(W153_xc,W153);
        Darray(W153_yc,W153);
        Darray(W153_Lx,W153);
        Darray(W153_Ly,W153);
        Darray(W153_T,W153);
    }

    if(X102>0)
    {
        Darray(X102_u,X102);
        Darray(X102_v,X102);
        Darray(X102_w,X102);
    }

    if(X195>0)
    {
        Iarray(X195_id,X195);
        Iarray(X195_type,X195);
        Darray(X195_a,X195);
        Darray(X195_lambda,X195);
        Darray(X195_f,X195);
        Darray(X195_tramp,X195);
    }
    
    if(X191>0)
    {
        Iarray(X191_id,X191);
        Iarray(X191_port,X191);
    }
    
    if(X192>0)
    {
        Iarray(X192_id,X192);
        Darray(X192_t,X192);
        Darray(X192_x,X192);
        Darray(X192_y,X192);
        Darray(X192_z,X192);
    }
    
    if(X193>0)
    {
        Iarray(X193_id,X193);
        Darray(X193_U,X193);
        Darray(X193_b,X193);
        Darray(X193_D,X193);
        Darray(X193_the,X193);
    }
    
    if(X200>0)
    {
        Iarray(X200_id,X200);
        Darray(X200_s,X200);
        Darray(X200_k,X200);
        Darray(X200_w,X200);
    }
    
    if(X201>0)
    {
        Iarray(X201_id,X201);
        Darray(X201_u,X201);
        Darray(X201_d,X201);
    }
    
    if(X202>0)
    {
        Iarray(X202_id,X202);
        Darray(X202_u,X202);
        Darray(X202_d,X202);
    }
    
    if(X203>0)
    {
        Iarray(X203_id,X203);
        Darray(X203_s,X203);
    }
    
    if(X204>0)
    {
        Iarray(X204_id,X204);
        Darray(X204_t,X204);
    }
    
    if(X208>0)
    {
        Iarray(X208_id,X208);
        Darray(X208_k,X208);
    }
    
    if(X209>0)
    {
        Iarray(X209_id,X209);
        Darray(X209_c,X209);
    }
    if(X212>0)
    {
        Iarray(X212_id,X212);
        Darray(X212_c,X212);
    }
    if(X213>0)
    {
        Iarray(X213_id,X213);
        Darray(X213_l,X213);
    }
    
    if(X194>0)
    {
        Iarray(X194_id,X194);
        Iarray(X194_n,X194);
        Darray(X194_d,X194);
    }
    
    if(X199>0)
    {
        Iarray(X199_id,X199);
        Darray(X199_t,X199);
        Darray(X199_f,X199);
        Darray(X199_a,X199);
        Darray(X199_b,X199);
        Darray(X199_ts,X199);
    }

    if(X111>0)
    {
        Iarray(X111_id,X111);
        Iarray(X111_u,X111);
        Iarray(X111_v,X111);
        Iarray(X111_w,X111);
        Iarray(X111_p,X111);
        Iarray(X111_q,X111);
        Iarray(X111_r,X111);
    }

    if(X110>0)
    {
        Darray(X110_xs,X110);
        Darray(X110_xe,X110);

        Darray(X110_ys,X110);
        Darray(X110_ye,X110);

        Darray(X110_zs,X110);
        Darray(X110_ze,X110);
    }

    if(X163>0)
    {
        Darray(X163_x1,X163);
        Darray(X163_y1,X163);
        Darray(X163_z1,X163);
        Darray(X163_x2,X163);
        Darray(X163_y2,X163);
        Darray(X163_z2,X163);
        Darray(X163_x3,X163);
        Darray(X163_y3,X163);
        Darray(X163_z3,X163);
        Darray(X163_x4,X163);
        Darray(X163_y4,X163);
        Darray(X163_z4,X163);
        Darray(X163_x5,X163);
        Darray(X163_y5,X163);
        Darray(X163_z5,X163);
        Darray(X163_x6,X163);
        Darray(X163_y6,X163);
        Darray(X163_z6,X163);
    }

    if(X164>0)
    {
        Darray(X164_x1,X164);
        Darray(X164_y1,X164);
        Darray(X164_z1,X164);
        Darray(X164_x2,X164);
        Darray(X164_y2,X164);
        Darray(X164_z2,X164);
        Darray(X164_x3,X164);
        Darray(X164_y3,X164);
        Darray(X164_z3,X164);
        Darray(X164_x4,X164);
        Darray(X164_y4,X164);
        Darray(X164_z4,X164);
        Darray(X164_x5,X164);
        Darray(X164_y5,X164);
        Darray(X164_z5,X164);
        Darray(X164_x6,X164);
        Darray(X164_y6,X164);
        Darray(X164_z6,X164);
        Darray(X164_x7,X164);
        Darray(X164_y7,X164);
        Darray(X164_z7,X164);
        Darray(X164_x8,X164);
        Darray(X164_y8,X164);
        Darray(X164_z8,X164);
    }

    if(X311>0)
    {
        Darray(X311_xs,X311);
        Darray(X311_xe,X311);
        Darray(X311_ys,X311);
        Darray(X311_ye,X311);
        Darray(X311_zs,X311);
        Darray(X311_ze,X311);

        Darray(X311_w,X311);
        Darray(X311_rho_c,X311);
        Darray(X311_EA,X311);
        Darray(X311_d,X311);
        Darray(X311_l,X311);
        Darray(X311_H,X311);
        Darray(X311_P,X311);
        Darray(X311_facT,X311);

        Darray(X314_T,X311);
        Darray(X315_t,X311);
    }

    if(X312>0)
    {
        Darray(X311_xs,X312);
        Darray(X311_xe,X312);
        Darray(X311_ys,X312);
        Darray(X311_ye,X312);
        Darray(X311_zs,X312);
        Darray(X311_ze,X312);
        Darray(X312_k,X312);
        Darray(X312_T0,X312);

        Darray(X314_T,X312);
        Darray(X315_t,X312);
    }

    if(X320>0)
    {
        Iarray(X320_type,X320);
    }

    if(X321>0)
    {
        Darray(X321_Sn,X321);
        Darray(X321_d,X321);
        Darray(X321_lambda,X321);
        Darray(X321_dk,X321);
        Darray(X321_rho,X321);
        Darray(X321_nd,X321);
        Darray(X321_nl,X321);

        Darray(X322_D,X321);
        Darray(X322_L,X321);
        Darray(X322_x0,X321);
        Darray(X322_y0,X321);
        Darray(X322_z0,X321);
        Darray(X322_phi,X321);
        Darray(X322_theta,X321);
        Darray(X322_psi,X321);
    }

    if(X324>0)
    {
        Darray(X324_x,X324);
        Darray(X324_y,X324);
        Darray(X324_z,X324);
    }

    if(Z11>0)
    {
        Darray(Z11_x,Z11);
        Darray(Z11_y,Z11);
        Darray(Z11_z,Z11);
        Darray(Z11_l,Z11);
        Darray(Z11_w,Z11);
        Darray(Z11_t,Z11);
        Darray(Z11_rho,Z11);
        Darray(Z11_e,Z11);
        Darray(Z11_ix,Z11);
        Darray(Z11_iy,Z11);
        Darray(Z11_iz,Z11);
        Darray(Z11_nu,Z11);
        Darray(Z11_n,Z11);
    }

    // --------------------------

    for(n=0;n<A581;++n)
    {
        A581_xs[n] = dctrl[dd];
        dd++;
        A581_xe[n] = dctrl[dd];
        dd++;
        A581_ys[n] = dctrl[dd];
        dd++;
        A581_ye[n] = dctrl[dd];
        dd++;
        A581_zs[n] = dctrl[dd];
        dd++;
        A581_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A583;++n)
    {
        A583_xc[n] = dctrl[dd];
        dd++;
        A583_zc[n] = dctrl[dd];
        dd++;
        A583_ys[n] = dctrl[dd];
        dd++;
        A583_ye[n] = dctrl[dd];
        dd++;
        A583_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A584;++n)
    {
        A584_xc[n] = dctrl[dd];
        dd++;
        A584_yc[n] = dctrl[dd];
        dd++;
        A584_zs[n] = dctrl[dd];
        dd++;
        A584_ze[n] = dctrl[dd];
        dd++;
        A584_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A585;++n)
    {
        A585_xm1[n] = dctrl[dd];
        dd++;
        A585_ym1[n] = dctrl[dd];
        dd++;
        A585_zm1[n] = dctrl[dd];
        dd++;
        A585_r1[n] = dctrl[dd];
        dd++;
        A585_xm2[n] = dctrl[dd];
        dd++;
        A585_ym2[n] = dctrl[dd];
        dd++;
        A585_zm2[n] = dctrl[dd];
        dd++;
        A585_r2[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A586;++n)
    {
        A586_xm[n] = dctrl[dd];
        dd++;
        A586_ym[n] = dctrl[dd];
        dd++;
        A586_zm[n] = dctrl[dd];
        dd++;
        A586_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A587;++n)
    {
        A587_xs[n] = dctrl[dd];
        dd++;
        A587_xe[n] = dctrl[dd];
        dd++;
        A587_ys[n] = dctrl[dd];
        dd++;
        A587_ye[n] = dctrl[dd];
        dd++;
        A587_zs[n] = dctrl[dd];
        dd++;
        A587_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A588;++n)
    {
        A588_xs[n] = dctrl[dd];
        dd++;
        A588_xe[n] = dctrl[dd];
        dd++;
        A588_ys[n] = dctrl[dd];
        dd++;
        A588_ye[n] = dctrl[dd];
        dd++;
        A588_zs[n] = dctrl[dd];
        dd++;
        A588_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A589;++n)
    {
        A589_xs[n] = dctrl[dd];
        dd++;
        A589_xe[n] = dctrl[dd];
        dd++;
        A589_ys[n] = dctrl[dd];
        dd++;
        A589_ye[n] = dctrl[dd];
        dd++;
        A589_zs[n] = dctrl[dd];
        dd++;
        A589_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B71;++n)
    {
        B71_val[n]= dctrl[dd];
        dd++;
        B71_dist[n]= dctrl[dd];
        dd++;
        B71_b[n]  = dctrl[dd];
        dd++;
        B71_x[n]  = dctrl[dd];
        dd++;
        B71_y[n]  = dctrl[dd];
        dd++;
    }

    for(n=0;n<B106;++n)
    {
        B106_b[n]  = dctrl[dd];
        dd++;
        B106_x[n]  = dctrl[dd];
        dd++;
        B106_y[n]  = dctrl[dd];
        dd++;
    }

    for(n=0;n<B107;++n)
    {
        B107_xs[n]  = dctrl[dd];
        dd++;
        B107_xe[n]  = dctrl[dd];
        dd++;
        B107_ys[n]  = dctrl[dd];
        dd++;
        B107_ye[n]  = dctrl[dd];
        dd++;
        B107_d[n]  = dctrl[dd];
        dd++;
    }

    for(n=0;n<B108;++n)
    {
        B108_xs[n]  = dctrl[dd];
        dd++;
        B108_xe[n]  = dctrl[dd];
        dd++;
        B108_ys[n]  = dctrl[dd];
        dd++;
        B108_ye[n]  = dctrl[dd];
        dd++;
        B108_d[n]  = dctrl[dd];
        dd++;
    }

    for(n=0;n<B500;++n)
    {
        B500_id[n] = ictrl[ii];
        ii++;
        B500_type[n] = ictrl[ii];
        ii++;
        B500_H[n] = dctrl[dd];
        dd++;
        B500_T[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B501;++n)
    {
        B501_id[n] = ictrl[ii];
        ii++;
        B501_dir[n] = dctrl[dd];
        dd++;
        B501_phase[n] = dctrl[dd];
        dd++;
        B501_ts[n] = dctrl[dd];
        dd++;
        B501_te[n] = dctrl[dd];
        dd++;
        B501_tramp[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B502;++n)
    {
        B502_id[n] = ictrl[ii];
        ii++;
        B502_x[n] = dctrl[dd];
        dd++;
        B502_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B504;++n)
    {
        B504_id[n] = ictrl[ii];
        ii++;
        B504_seed[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<B520;++n)
    {
        B520_id[n] = ictrl[ii];
        ii++;
        B520_method[n] = ictrl[ii];
        ii++;
        B520_prio[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<B521;++n)
    {
        B521_id[n] = ictrl[ii];
        ii++;
        B521_edge[n] = ictrl[ii];
        ii++;
        B521_s0[n] = dctrl[dd];
        dd++;
        B521_s1[n] = dctrl[dd];
        dd++;
        B521_w[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B524;++n)
    {
        B524_id[n] = ictrl[ii];
        ii++;
        B524_src[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<B510;++n)
    {
        B510_id[n] = ictrl[ii];
        ii++;
        B510_mode[n] = ictrl[ii];
        ii++;
        B510_dir[n] = dctrl[dd];
        dd++;
        B510_tramp[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B511;++n)
    {
        B511_id[n] = ictrl[ii];
        ii++;
        B511_a[n] = dctrl[dd];
        dd++;
        B511_T[n] = dctrl[dd];
        dd++;
        B511_phase[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B514;++n)
    {
        B514_id[n] = ictrl[ii];
        ii++;
        B514_eta0[n] = dctrl[dd];
        dd++;
        B514_U[n] = dctrl[dd];
        dd++;
        B514_V[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B515;++n)
    {
        B515_id[n] = ictrl[ii];
        ii++;
        B515_x0[n] = dctrl[dd];
        dd++;
        B515_y0[n] = dctrl[dd];
        dd++;
        B515_href[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B523;++n)
    {
        B523_id[n] = ictrl[ii];
        ii++;
        B523_bg[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<B505;++n)
    {
        B505_id[n] = ictrl[ii];
        ii++;
        B505_frame[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<B513;++n)
    {
        B513_id[n] = ictrl[ii];
        ii++;
        B513_profile[n] = ictrl[ii];
        ii++;
        B513_par[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B525;++n)
    {
        B525_id[n] = ictrl[ii];
        ii++;
        B525_Q[n] = dctrl[dd];
        dd++;
        B525_tramp[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B522;++n)
    {
        B522_id[n] = ictrl[ii];
        ii++;
        B522_b[n] = ictrl[ii];
        ii++;
    }
    
    for(n=0;n<B202;++n)
    {
        B202_t[n] = dctrl[dd];
        dd++;
        B202_n[n] = dctrl[dd];
        dd++;
        B202_d50[n] = dctrl[dd];
        dd++;
        B202_alpha[n] = dctrl[dd];
        dd++;
        B202_beta[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<B210;++n)
    {
        B210_xs[n] = dctrl[dd];
        dd++;
        B210_xe[n] = dctrl[dd];
        dd++;
        B210_ys[n] = dctrl[dd];
        dd++;
        B210_ye[n] = dctrl[dd];
        dd++;
        B210_zs[n] = dctrl[dd];
        dd++;
        B210_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B212;++n)
    {
        B212_xc[n] = dctrl[dd];
        dd++;
        B212_zc[n] = dctrl[dd];
        dd++;
        B212_ys[n] = dctrl[dd];
        dd++;
        B212_ye[n] = dctrl[dd];
        dd++;
        B212_r[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<B213;++n)
    {
        B213_xc[n] = dctrl[dd];
        dd++;
        B213_yc[n] = dctrl[dd];
        dd++;
        B213_zs[n] = dctrl[dd];
        dd++;
        B213_ze[n] = dctrl[dd];
        dd++;
        B213_r[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<B214;++n)
    {
        B214_xm1[n] = dctrl[dd];
        dd++;
        B214_ym1[n] = dctrl[dd];
        dd++;
        B214_zm1[n] = dctrl[dd];
        dd++;
        B214_r1[n] = dctrl[dd];
        dd++;
        B214_xm2[n] = dctrl[dd];
        dd++;
        B214_ym2[n] = dctrl[dd];
        dd++;
        B214_zm2[n] = dctrl[dd];
        dd++;
        B214_r2[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<B215;++n)
    {
        B215_xm[n] = dctrl[dd];
        dd++;
        B215_ym[n] = dctrl[dd];
        dd++;
        B215_zm[n] = dctrl[dd];
        dd++;
        B215_r[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<B217;++n)
    {
        B217_xs[n] = dctrl[dd];
        dd++;
        B217_xe[n] = dctrl[dd];
        dd++;
        B217_ys[n] = dctrl[dd];
        dd++;
        B217_ye[n] = dctrl[dd];
        dd++;
        B217_zs[n] = dctrl[dd];
        dd++;
        B217_ze[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<B218;++n)
    {
        B218_xs[n] = dctrl[dd];
        dd++;
        B218_xe[n] = dctrl[dd];
        dd++;
        B218_ys[n] = dctrl[dd];
        dd++;
        B218_ye[n] = dctrl[dd];
        dd++;
        B218_zs[n] = dctrl[dd];
        dd++;
        B218_ze[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<B219;++n)
    {
        B219_xs[n] = dctrl[dd];
        dd++;
        B219_xe[n] = dctrl[dd];
        dd++;
        B219_ys[n] = dctrl[dd];
        dd++;
        B219_ye[n] = dctrl[dd];
        dd++;
        B219_zs[n] = dctrl[dd];
        dd++;
        B219_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B240;++n)
    {
        B240_C[n]  = dctrl[dd];
        dd++;
        B240_D[n]  = dctrl[dd];
        dd++;
        B240_xs[n] = dctrl[dd];
        dd++;
        B240_xe[n] = dctrl[dd];
        dd++;
        B240_ys[n] = dctrl[dd];
        dd++;
        B240_ye[n] = dctrl[dd];
        dd++;
        B240_zs[n] = dctrl[dd];
        dd++;
        B240_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B270;++n)
    {
        B270_xs[n] = dctrl[dd];
        dd++;
        B270_xe[n] = dctrl[dd];
        dd++;
        B270_ys[n] = dctrl[dd];
        dd++;
        B270_ye[n] = dctrl[dd];
        dd++;
        B270_zs[n] = dctrl[dd];
        dd++;
        B270_ze[n] = dctrl[dd];
        dd++;
        B270_n[n]  = dctrl[dd];
        dd++;
        B270_d50[n]= dctrl[dd];
        dd++;
        B270_alpha[n]= dctrl[dd];
        dd++;
        B270_beta[n]= dctrl[dd];
        dd++;
    }

    for(n=0;n<B274;++n)
    {
        B274_xc[n] = dctrl[dd];
        dd++;
        B274_yc[n] = dctrl[dd];
        dd++;
        B274_zs[n] = dctrl[dd];
        dd++;
        B274_ze[n] = dctrl[dd];
        dd++;
        B274_r[n] = dctrl[dd];
        dd++;
        B274_n[n]  = dctrl[dd];
        dd++;
        B274_d50[n]= dctrl[dd];
        dd++;
        B274_alpha[n]= dctrl[dd];
        dd++;
        B274_beta[n]= dctrl[dd];
        dd++;
    }

    for(n=0;n<B281;++n)
    {
        B281_xs[n] = dctrl[dd];
        dd++;
        B281_xe[n] = dctrl[dd];
        dd++;
        B281_ys[n] = dctrl[dd];
        dd++;
        B281_ye[n] = dctrl[dd];
        dd++;
        B281_zs[n] = dctrl[dd];
        dd++;
        B281_ze[n] = dctrl[dd];
        dd++;
        B281_n[n]  = dctrl[dd];
        dd++;
        B281_d50[n]= dctrl[dd];
        dd++;
        B281_alpha[n]= dctrl[dd];
        dd++;
        B281_beta[n]= dctrl[dd];
        dd++;
    }

    for(n=0;n<B282;++n)
    {
        B282_xs[n] = dctrl[dd];
        dd++;
        B282_xe[n] = dctrl[dd];
        dd++;
        B282_ys[n] = dctrl[dd];
        dd++;
        B282_ye[n] = dctrl[dd];
        dd++;
        B282_zs[n] = dctrl[dd];
        dd++;
        B282_ze[n] = dctrl[dd];
        dd++;
        B282_n[n]  = dctrl[dd];
        dd++;
        B282_d50[n]= dctrl[dd];
        dd++;
        B282_alpha[n]= dctrl[dd];
        dd++;
        B282_beta[n]= dctrl[dd];
        dd++;
    }

    for(n=0;n<B291;++n)
    {
        B291_xs[n] = dctrl[dd];
        dd++;
        B291_xe[n] = dctrl[dd];
        dd++;
        B291_ys[n] = dctrl[dd];
        dd++;
        B291_ye[n] = dctrl[dd];
        dd++;
        B291_zs[n] = dctrl[dd];
        dd++;
        B291_ze[n] = dctrl[dd];
        dd++;
        B291_d[n] = dctrl[dd];
        dd++;
        B291_n[n]  = dctrl[dd];
        dd++;
        B291_d50[n]= dctrl[dd];
        dd++;
        B291_alpha[n]= dctrl[dd];
        dd++;
        B291_beta[n]= dctrl[dd];
        dd++;
    }

    for(n=0;n<B310;++n)
    {
        B310_xs[n] = dctrl[dd];
        dd++;
        B310_xe[n] = dctrl[dd];
        dd++;
        B310_ys[n] = dctrl[dd];
        dd++;
        B310_ye[n] = dctrl[dd];
        dd++;
        B310_zs[n] = dctrl[dd];
        dd++;
        B310_ze[n] = dctrl[dd];
        dd++;
        B310_N[n]  = dctrl[dd];
        dd++;
        B310_D[n]  = dctrl[dd];
        dd++;
        B310_Cd[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B321;++n)
    {
        B321_xs[n] = dctrl[dd];
        dd++;
        B321_xe[n] = dctrl[dd];
        dd++;
        B321_ys[n] = dctrl[dd];
        dd++;
        B321_ye[n] = dctrl[dd];
        dd++;
        B321_zs[n] = dctrl[dd];
        dd++;
        B321_ze[n] = dctrl[dd];
        dd++;
        B321_N[n]  = dctrl[dd];
        dd++;
        B321_D[n]  = dctrl[dd];
        dd++;
        B321_Cd[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B322;++n)
    {
        B322_xs[n] = dctrl[dd];
        dd++;
        B322_xe[n] = dctrl[dd];
        dd++;
        B322_ys[n] = dctrl[dd];
        dd++;
        B322_ye[n] = dctrl[dd];
        dd++;
        B322_zs[n] = dctrl[dd];
        dd++;
        B322_ze[n] = dctrl[dd];
        dd++;
        B322_N[n]  = dctrl[dd];
        dd++;
        B322_D[n]  = dctrl[dd];
        dd++;
        B322_Cd[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B411;++n)
    {
        B411_ID[n] = ictrl[ii];
        ii++;
        B411_Q[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B412;++n)
    {
        B412_ID[n] = ictrl[ii];
        ii++;
        B412_pressBC[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B413;++n)
    {
        B413_ID[n] = ictrl[ii];
        ii++;
        B413_h[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B414;++n)
    {
        B414_ID[n] = ictrl[ii];
        ii++;
        B414_Uio[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B415;++n)
    {
        B415_ID[n] = ictrl[ii];
        ii++;
        B415_U[n] = dctrl[dd];
        dd++;
        B415_V[n] = dctrl[dd];
        dd++;
        B415_W[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B416;++n)
    {
        B416_ID[n] = ictrl[ii];
        ii++;
        B416_alpha[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B417;++n)
    {
        B417_ID[n] = ictrl[ii];
        ii++;
        B417_Nx[n] = dctrl[dd];
        dd++;
        B417_Ny[n] = dctrl[dd];
        dd++;
        B417_Nz[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B418;++n)
    {
        B418_ID[n] = ictrl[ii];
        ii++;
        B418_pio[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<B421;++n)
    {
        B421_ID[n] = ictrl[ii];
        ii++;
        B421_Q[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<B422;++n)
    {
        B422_ID[n] = ictrl[ii];
        ii++;
        B422_FSF[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<B440;++n)
    {
        B440_ID[n]  = ictrl[ii];
        ii++;
        B440_face[n]  = ictrl[ii];
        ii++;
        B440_xs[n] = dctrl[dd];
        dd++;
        B440_xe[n] = dctrl[dd];
        dd++;
        B440_ys[n] = dctrl[dd];
        dd++;
        B440_ye[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B441;++n)
    {
        B441_ID[n]  = ictrl[ii];
        ii++;
        B441_face[n]  = ictrl[ii];
        ii++;
        B441_xs[n] = dctrl[dd];
        dd++;
        B441_xe[n] = dctrl[dd];
        dd++;
        B441_ys[n] = dctrl[dd];
        dd++;
        B441_ye[n] = dctrl[dd];
        dd++;
        B441_zs[n] = dctrl[dd];
        dd++;
        B441_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<B442;++n)
    {
        B442_ID[n]  = ictrl[ii];
        ii++;
        B442_face[n]  = ictrl[ii];
        ii++;
        B442_xm[n] = dctrl[dd];
        dd++;
        B442_ym[n] = dctrl[dd];
        dd++;
        B442_zm[n] = dctrl[dd];
        dd++;
        B442_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<C75;++n)
    {
        C75_x[n] = dctrl[dd];
        dd++;
        C75_z[n] = dctrl[dd];
        dd++;
        C75_a[n] = dctrl[dd];
        dd++;
        C75_s[n] = dctrl[dd];
        dd++;
        C75_l[n] = dctrl[dd];
        dd++;
        C75_v[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F70;++n)
    {
        F70_xs[n] = dctrl[dd];
        dd++;
        F70_xe[n] = dctrl[dd];
        dd++;
        F70_ys[n] = dctrl[dd];
        dd++;
        F70_ye[n] = dctrl[dd];
        dd++;
        F70_zs[n] = dctrl[dd];
        dd++;
        F70_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F71;++n)
    {
        F71_xs[n] = dctrl[dd];
        dd++;
        F71_xe[n] = dctrl[dd];
        dd++;
        F71_ys[n] = dctrl[dd];
        dd++;
        F71_ye[n] = dctrl[dd];
        dd++;
        F71_zs[n] = dctrl[dd];
        dd++;
        F71_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F72;++n)
    {
        F72_xs[n] = dctrl[dd];
        dd++;
        F72_xe[n] = dctrl[dd];
        dd++;
        F72_ys[n] = dctrl[dd];
        dd++;
        F72_ye[n] = dctrl[dd];
        dd++;
        F72_h[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<G54;++n)
    {
        G54_b[n] = ictrl[ii];
        ii++;
        G54_t[n] = ictrl[ii];
        ii++;
        G54_v[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<G10;++n)
    {
        G10_xs[n] = dctrl[dd];
        dd++;
        G10_xe[n] = dctrl[dd];
        dd++;
        G10_ys[n] = dctrl[dd];
        dd++;
        G10_ye[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<G11;++n)
    {
        G11_xs[n] = dctrl[dd];
        dd++;
        G11_xe[n] = dctrl[dd];
        dd++;
        G11_ys[n] = dctrl[dd];
        dd++;
        G11_ye[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<G15;++n)
    {
        G15_xs[n] = dctrl[dd];
        dd++;
        G15_xe[n] = dctrl[dd];
        dd++;
        G15_ys[n] = dctrl[dd];
        dd++;
        G15_ye[n] = dctrl[dd];
        dd++;
        G15_zs[n] = dctrl[dd];
        dd++;
        G15_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<G16;++n)
    {
        G16_l[n] = dctrl[dd];
        dd++;
        G16_xs[n] = dctrl[dd];
        dd++;
        G16_xe[n] = dctrl[dd];
        dd++;
        G16_ys[n] = dctrl[dd];
        dd++;
        G16_ye[n] = dctrl[dd];
        dd++;
        G16_zs[n] = dctrl[dd];
        dd++;
        G16_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A611;++n)
    {
        A611_z[n] = dctrl[dd];
        dd++;
        A611_c[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A630;++n)
    {
        A630_x1[n] = dctrl[dd];
        dd++;
        A630_x2[n] = dctrl[dd];
        dd++;
        A630_y1[n] = dctrl[dd];
        dd++;
        A630_y2[n] = dctrl[dd];
        dd++;
        A630_l[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A612;++n)
    {
        A612_z[n] = dctrl[dd];
        dd++;
        A612_c[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A760;++n)
    {
        A760_x[n] = dctrl[dd];
        dd++;
        A760_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A722;++n)
    {
        A722_xs[n] = dctrl[dd];
        dd++;
        A722_ys[n] = dctrl[dd];
        dd++;
        A722_xe[n] = dctrl[dd];
        dd++;
        A722_ye[n] = dctrl[dd];
        dd++;
        A722_kt[n] = dctrl[dd];
        dd++;
        A722_kr[n] = dctrl[dd];
        dd++;
        A722_zc[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A725;++n)
    {
        A725_n[n] = dctrl[dd];
        dd++;
        A725_t[n] = dctrl[dd];
        dd++;
        A725_a[n] = dctrl[dd];
        dd++;
        A725_b[n] = dctrl[dd];
        dd++;
        A725_c[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<A726;++n)
    {
        A726_n[n] = dctrl[dd];
        dd++;
        A726_p[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F112;++n)
    {
        F112_xs[n] = dctrl[dd];
        dd++;
        F112_xe[n] = dctrl[dd];
        dd++;
        F112_ys[n] = dctrl[dd];
        dd++;
        F112_ye[n] = dctrl[dd];
        dd++;
        F112_zs[n] = dctrl[dd];
        dd++;
        F112_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F113;++n)
    {
        F113_xs[n] = dctrl[dd];
        dd++;
        F113_xe[n] = dctrl[dd];
        dd++;
        F113_ys[n] = dctrl[dd];
        dd++;
        F113_ye[n] = dctrl[dd];
        dd++;
        F113_zs[n] = dctrl[dd];
        dd++;
        F113_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F114;++n)
    {
        F114_xs[n] = dctrl[dd];
        dd++;
        F114_xe[n] = dctrl[dd];
        dd++;
        F114_ys[n] = dctrl[dd];
        dd++;
        F114_ye[n] = dctrl[dd];
        dd++;
        F114_zs[n] = dctrl[dd];
        dd++;
        F114_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F115;++n)
    {
        F115_xs[n] = dctrl[dd];
        dd++;
        F115_xe[n] = dctrl[dd];
        dd++;
        F115_ys[n] = dctrl[dd];
        dd++;
        F115_ye[n] = dctrl[dd];
        dd++;
        F115_zs[n] = dctrl[dd];
        dd++;
        F115_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F369;++n)
    {
        F369_x[n] = dctrl[dd];
        dd++;
        F369_z[n] = dctrl[dd];
        dd++;
        F369_a[n] = dctrl[dd];
        dd++;
        F369_s[n] = dctrl[dd];
        dd++;
        F369_l[n] = dctrl[dd];
        dd++;
        F369_v[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F370;++n)
    {
        F370_xs[n] = dctrl[dd];
        dd++;
        F370_xe[n] = dctrl[dd];
        dd++;
        F370_ys[n] = dctrl[dd];
        dd++;
        F370_ye[n] = dctrl[dd];
        dd++;
        F370_zs[n] = dctrl[dd];
        dd++;
        F370_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F371;++n)
    {
        F371_xs[n] = dctrl[dd];
        dd++;
        F371_xe[n] = dctrl[dd];
        dd++;
        F371_ys[n] = dctrl[dd];
        dd++;
        F371_ye[n] = dctrl[dd];
        dd++;
        F371_zs[n] = dctrl[dd];
        dd++;
        F371_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F374;++n)
    {
        F374_xc[n] = dctrl[dd];
        dd++;
        F374_zc[n] = dctrl[dd];
        dd++;
        F374_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F375;++n)
    {
        F375_xc[n] = dctrl[dd];
        dd++;
        F375_zc[n] = dctrl[dd];
        dd++;
        F375_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F378;++n)
    {
        F378_xc[n] = dctrl[dd];
        dd++;
        F378_yc[n] = dctrl[dd];
        dd++;
        F378_zc[n] = dctrl[dd];
        dd++;
        F378_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F379;++n)
    {
        F379_xc[n] = dctrl[dd];
        dd++;
        F379_yc[n] = dctrl[dd];
        dd++;
        F379_zc[n] = dctrl[dd];
        dd++;
        F379_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F390;++n)
    {
        F390_xs[n] = dctrl[dd];
        dd++;
        F390_xe[n] = dctrl[dd];
        dd++;
        F390_ys[n] = dctrl[dd];
        dd++;
        F390_ye[n] = dctrl[dd];
        dd++;
        F390_zs[n] = dctrl[dd];
        dd++;
        F390_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F391;++n)
    {
        F391_xs[n] = dctrl[dd];
        dd++;
        F391_xe[n] = dctrl[dd];
        dd++;
        F391_ys[n] = dctrl[dd];
        dd++;
        F391_ye[n] = dctrl[dd];
        dd++;
        F391_zs[n] = dctrl[dd];
        dd++;
        F391_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F394;++n)
    {
        F394_xc[n] = dctrl[dd];
        dd++;
        F394_zc[n] = dctrl[dd];
        dd++;
        F394_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F395;++n)
    {
        F395_xc[n] = dctrl[dd];
        dd++;
        F395_zc[n] = dctrl[dd];
        dd++;
        F395_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F398;++n)
    {
        F398_xc[n] = dctrl[dd];
        dd++;
        F398_yc[n] = dctrl[dd];
        dd++;
        F398_zc[n] = dctrl[dd];
        dd++;
        F398_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<F399;++n)
    {
        F399_xc[n] = dctrl[dd];
        dd++;
        F399_yc[n] = dctrl[dd];
        dd++;
        F399_zc[n] = dctrl[dd];
        dd++;
        F399_r[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P35;++n)
    {
        P35_ts[n] = dctrl[dd];
        dd++;
        P35_te[n] = dctrl[dd];
        dd++;
        P35_dt[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P50;++n)
    {
        P50_x[n] = dctrl[dd];
        dd++;
        P50_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P51;++n)
    {
        P51_x[n] = dctrl[dd];
        dd++;
        P51_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P198;++n)
    {
        P198_x[n] = dctrl[dd];
        dd++;
        P198_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P193;++n)
    {
        P193_x[n] = dctrl[dd];
        dd++;
        P193_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P52;++n)
    {
        P52_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P56;++n)
    {
        P56_x[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P58;++n)
    {
        P58_x[n] = dctrl[dd];
        dd++;
        P58_y[n] = dctrl[dd];
        dd++;
        P58_T[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P61;++n)
    {
        P61_x[n] = dctrl[dd];
        dd++;
        P61_y[n] = dctrl[dd];
        dd++;
        P61_z[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P62;++n)
    {
        P62_xs[n] = dctrl[dd];
        dd++;
        P62_xe[n] = dctrl[dd];
        dd++;
        P62_ys[n] = dctrl[dd];
        dd++;
        P62_ye[n] = dctrl[dd];
        dd++;
        P62_zs[n] = dctrl[dd];
        dd++;
        P62_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P63;++n)
    {
        P63_x[n] = dctrl[dd];
        dd++;
        P63_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P115;++n)
    {
        P115_x[n] = dctrl[dd];
        dd++;
        P115_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P64;++n)
    {
        P64_x[n] = dctrl[dd];
        dd++;
        P64_y[n] = dctrl[dd];
        dd++;
        P64_z[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P65;++n)
    {
        P65_x[n] = dctrl[dd];
        dd++;
        P65_y[n] = dctrl[dd];
        dd++;
        P65_z[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P66;++n)
    {
        P66_x[n] = dctrl[dd];
        dd++;
        P66_y[n] = dctrl[dd];
        dd++;
        P66_z[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P67;++n)
    {
        P67_x[n] = dctrl[dd];
        dd++;
        P67_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P68;++n)
    {
        P68_x[n] = dctrl[dd];
        dd++;
        P68_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P69;++n)
    {
        P69_x[n] = dctrl[dd];
        dd++;
        P69_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P81;++n)
    {
        P81_xs[n] = dctrl[dd];
        dd++;
        P81_xe[n] = dctrl[dd];
        dd++;
        P81_ys[n] = dctrl[dd];
        dd++;
        P81_ye[n] = dctrl[dd];
        dd++;
        P81_zs[n] = dctrl[dd];
        dd++;
        P81_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P85;++n)
    {
        P85_x[n] = dctrl[dd];
        dd++;
        P85_y[n] = dctrl[dd];
        dd++;
        P85_r[n] = dctrl[dd];
        dd++;
        P85_cd[n] = dctrl[dd];
        dd++;
        P85_cm[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P88;++n)
    {
        P88_x[n] = dctrl[dd];
        dd++;
        P88_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P83;++n)
    {
        P83_x[n] = dctrl[dd];
        dd++;
        P83_y[n] = dctrl[dd];
        dd++;
        P83_D[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P84;++n)
    {
        P84_x[n] = dctrl[dd];
        dd++;
        P84_y[n] = dctrl[dd];
        dd++;
        P84_D[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P121;++n)
    {
        P121_x[n] = dctrl[dd];
        dd++;
        P121_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P123;++n)
    {
        P123_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P124;++n)
    {
        P124_x[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P125;++n)
    {
        P125_x[n] = dctrl[dd];
        dd++;
        P125_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P133;++n)
    {
        P133_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P134;++n)
    {
        P134_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P140;++n)
    {
        P140_x[n] = dctrl[dd];
        dd++;
        P140_y[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<P144;++n)
    {
        P144_xs[n] = dctrl[dd];
        dd++;
        P144_xe[n] = dctrl[dd];
        dd++;
        P144_ys[n] = dctrl[dd];
        dd++;
        P144_ye[n] = dctrl[dd];
        dd++;
        P144_n[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<P145;++n)
    {
        P145_xs[n] = dctrl[dd];
        dd++;
        P145_xe[n] = dctrl[dd];
        dd++;
        P145_ys[n] = dctrl[dd];
        dd++;
        P145_ye[n] = dctrl[dd];
        dd++;
        P145_n[n] = ictrl[ii];
        ii++;
        P145_tbegin[n] = dctrl[dd];
        dd++;
        P145_tend[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P146;++n)
    {
        P146_y[n] = dctrl[dd];
        dd++;
        P146_tbegin[n] = dctrl[dd];
        dd++;
        P146_tend[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P147;++n)
    {
        P147_x[n] = dctrl[dd];
        dd++;
        P147_tbegin[n] = dctrl[dd];
        dd++;
        P147_tend[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P148;++n)
    {
        P148_x[n] = dctrl[dd];
        dd++;
        P148_y[n] = dctrl[dd];
        dd++;
        P148_tbegin[n] = dctrl[dd];
        dd++;
        P148_tend[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P167;++n)
    {
        P167_x[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P168;++n)
    {
        P168_x[n] = dctrl[dd];
        dd++;
        P168_zs[n] = dctrl[dd];
        dd++;
        P168_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P184;++n)
    {
        P184_its[n] = ictrl[ii];
        ii++;
        P184_ite[n] = ictrl[ii];
        ii++;
        P184_dit[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<P185;++n)
    {
        P185_ts[n] = dctrl[dd];
        dd++;
        P185_te[n] = dctrl[dd];
        dd++;
        P185_dt[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P186;++n)
    {
        P186_tstart[n] = dctrl[dd];
        dd++;
        P186_tend[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P194;++n)
    {
        P194_its[n] = ictrl[ii];
        ii++;
        P194_ite[n] = ictrl[ii];
        ii++;
        P194_dit[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<P195;++n)
    {
        P195_ts[n] = dctrl[dd];
        dd++;
        P195_te[n] = dctrl[dd];
        dd++;
        P195_dt[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P230;++n)
    {
        P230_x[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P240;++n)
    {
        P240_x[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P351;++n)
    {
        P351_x[n] = dctrl[dd];
        dd++;
        P351_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<P352;++n)
    {
        P352_x[n] = dctrl[dd];
        dd++;
        P352_y[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<Q61;++n)
    {
        Q61_x[n] = dctrl[dd];
        dd++;
        Q61_y[n] = dctrl[dd];
        dd++;
        Q61_z[n] = dctrl[dd];
        dd++;
        Q61_i[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<Q110;++n)
    {
        Q110_xs[n] = dctrl[dd];
        dd++;
        Q110_xe[n] = dctrl[dd];
        dd++;
        Q110_ys[n] = dctrl[dd];
        dd++;
        Q110_ye[n] = dctrl[dd];
        dd++;
        Q110_zs[n] = dctrl[dd];
        dd++;
        Q110_ze[n] = dctrl[dd];
        dd++;
    }
    for(n=0;n<Q111;++n)
    {
        Q111_xs[n] = dctrl[dd];
        dd++;
        Q111_xe[n] = dctrl[dd];
        dd++;
        Q111_ys[n] = dctrl[dd];
        dd++;
        Q111_ye[n] = dctrl[dd];
        dd++;
        Q111_zs[n] = dctrl[dd];
        dd++;
        Q111_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<Q73;++n)
    {
        Q73_val[n]= dctrl[dd];
        dd++;
        Q73_dist[n]= dctrl[dd];
        dd++;
        Q73_b[n]  = dctrl[dd];
        dd++;
        Q73_x[n]  = dctrl[dd];
        dd++;
        Q73_y[n]  = dctrl[dd];
        dd++;
    }

    for(n=0;n<S73;++n)
    {
        S73_val[n]= dctrl[dd];
        dd++;
        S73_dist[n]= dctrl[dd];
        dd++;
        S73_b[n]  = dctrl[dd];
        dd++;
        S73_x[n]  = dctrl[dd];
        dd++;
        S73_y[n]  = dctrl[dd];
        dd++;
    }

    for(n=0;n<S74;++n)
    {
        S74_xs[n]  = dctrl[dd];
        dd++;
        S74_xe[n]  = dctrl[dd];
        dd++;
        S74_ys[n]  = dctrl[dd];
        dd++;
        S74_ye[n]  = dctrl[dd];
        dd++;
    }

    for(n=0;n<S76;++n)
    {
        S76_xs[n]  = dctrl[dd];
        dd++;
        S76_xe[n]  = dctrl[dd];
        dd++;
        S76_ys[n]  = dctrl[dd];
        dd++;
        S76_ye[n]  = dctrl[dd];
        dd++;
    }

    for(n=0;n<S216;++n)
    {
        S216_x[n]  = dctrl[dd];
        dd++;
        S216_y[n]  = dctrl[dd];
        dd++;
        S216_z[n]  = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<S75;++n)
    {
        S75_x[n]  = dctrl[dd];
        dd++;
        S75_dist[n]= dctrl[dd];
        dd++;
    }

    for(n=0;n<S51;++n)
    {
        S51_d[n]  = dctrl[dd];
        dd++;
        S51_fa[n] = dctrl[dd];
        dd++;
        S51_fs[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<W41;++n)
    {
        W41_xc[n] = dctrl[dd];
        dd++;
        W41_yc[n] = dctrl[dd];
        dd++;
        W41_zs[n] = dctrl[dd];
        dd++;
        W41_ze[n] = dctrl[dd];
        dd++;
        W41_vel[n] = dctrl[dd];
        dd++;
        W41_beta[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<W147;++n)
    {
        W147_xs[n] = dctrl[dd];
        dd++;
        W147_xe[n] = dctrl[dd];
        dd++;
        W147_ys[n] = dctrl[dd];
        dd++;
        W147_ye[n] = dctrl[dd];
        dd++;
        W147_zs[n] = dctrl[dd];
        dd++;
        W147_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<W148;++n)
    {
        W148_x1[n] = dctrl[dd];
        dd++;
        W148_z1[n] = dctrl[dd];
        dd++;
        W148_x2[n] = dctrl[dd];
        dd++;
        W148_z2[n] = dctrl[dd];
        dd++;
        W148_x3[n] = dctrl[dd];
        dd++;
        W148_z3[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<W151;++n)
    {
        W151_xs[n] = dctrl[dd];
        dd++;
        W151_xe[n] = dctrl[dd];
        dd++;
        W151_ys[n] = dctrl[dd];
        dd++;
        W151_ye[n] = dctrl[dd];
        dd++;
        W151_z[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<W152;++n)
    {
        W152_xs[n] = dctrl[dd];
        dd++;
        W152_xe[n] = dctrl[dd];
        dd++;
        W152_ys[n] = dctrl[dd];
        dd++;
        W152_ye[n] = dctrl[dd];
        dd++;
        W152_d[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<W153;++n)
    {
        W153_xc[n] = dctrl[dd];
        dd++;
        W153_yc[n] = dctrl[dd];
        dd++;
        W153_Lx[n] = dctrl[dd];
        dd++;
        W153_Ly[n] = dctrl[dd];
        dd++;
        W153_T[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<X102;++n)
    {
        X102_u[n] = dctrl[dd];
        dd++;
        X102_v[n] = dctrl[dd];
        dd++;
        X102_w[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<X195;++n)
    {
        X195_id[n] = ictrl[ii];
        ii++;
        X195_type[n] = ictrl[ii];
        ii++;
        X195_a[n] = dctrl[dd];
        dd++;
        X195_lambda[n] = dctrl[dd];
        dd++;
        X195_f[n] = dctrl[dd];
        dd++;
        X195_tramp[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<X191;++n)
    {
        X191_id[n] = ictrl[ii];
        ii++;
        X191_port[n] = ictrl[ii];
        ii++;
    }
    
    for(n=0;n<X192;++n)
    {
        X192_id[n] = ictrl[ii];
        ii++;
        for(double *x : {&X192_t[n], &X192_x[n], &X192_y[n], &X192_z[n]})
        {
        *x = dctrl[dd];
        dd++;
        }
    }
    
    for(n=0;n<X193;++n)
    {
        X193_id[n] = ictrl[ii];
        ii++;
        for(double *x : {&X193_U[n], &X193_b[n], &X193_D[n], &X193_the[n]})
        {
        *x = dctrl[dd];
        dd++;
        }
    }
    
    for(n=0;n<X200;++n)
    {
        X200_id[n] = ictrl[ii];
        ii++;
        for(double *x : {&X200_s[n], &X200_k[n], &X200_w[n]})
        {
        *x = dctrl[dd];
        dd++;
        }
    }
    
    for(n=0;n<X201;++n)
    {
        X201_id[n] = ictrl[ii];
        ii++;
        for(double *x : {&X201_u[n], &X201_d[n]})
        {
        *x = dctrl[dd];
        dd++;
        }
    }
    
    for(n=0;n<X202;++n)
    {
        X202_id[n] = ictrl[ii];
        ii++;
        for(double *x : {&X202_u[n], &X202_d[n]})
        {
        *x = dctrl[dd];
        dd++;
        }
    }
    
    for(n=0;n<X203;++n)
    {
        X203_id[n] = ictrl[ii];
        ii++;
        X203_s[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<X204;++n)
    {
        X204_id[n] = ictrl[ii];
        ii++;
        X204_t[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<X208;++n)
    {
        X208_id[n] = ictrl[ii];
        ii++;
        X208_k[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<X209;++n)
    {
        X209_id[n] = ictrl[ii];
        ii++;
        X209_c[n] = dctrl[dd];
        dd++;
    }
    for(n=0;n<X212;++n)
    {
        X212_id[n] = ictrl[ii];
        ii++;
        X212_c[n] = dctrl[dd];
        dd++;
    }
    for(n=0;n<X213;++n)
    {
        X213_id[n] = ictrl[ii];
        ii++;
        X213_l[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<X194;++n)
    {
        X194_id[n] = ictrl[ii];
        ii++;
        X194_n[n] = ictrl[ii];
        ii++;
        X194_d[n] = dctrl[dd];
        dd++;
    }
    
    for(n=0;n<X199;++n)
    {
        X199_id[n] = ictrl[ii];
        ii++;
        X199_t[n] = dctrl[dd];
        dd++;
        X199_f[n] = dctrl[dd];
        dd++;
        X199_a[n] = dctrl[dd];
        dd++;
        X199_b[n] = dctrl[dd];
        dd++;
        X199_ts[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<X111;++n)
    {
        X111_id[n] = ictrl[ii];
        ii++;
        X111_u[n] = ictrl[ii];
        ii++;
        X111_v[n] = ictrl[ii];
        ii++;
        X111_w[n] = ictrl[ii];
        ii++;
        X111_p[n] = ictrl[ii];
        ii++;
        X111_q[n] = ictrl[ii];
        ii++;
        X111_r[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<X110;++n)
    {
        X110_xs[n] = dctrl[dd];
        dd++;
        X110_xe[n] = dctrl[dd];
        dd++;
        X110_ys[n] = dctrl[dd];
        dd++;
        X110_ye[n] = dctrl[dd];
        dd++;
        X110_zs[n] = dctrl[dd];
        dd++;
        X110_ze[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<X163;++n)
    {
        X163_x1[n] = dctrl[dd];
        dd++;
        X163_y1[n] = dctrl[dd];
        dd++;
        X163_z1[n] = dctrl[dd];
        dd++;
        X163_x2[n] = dctrl[dd];
        dd++;
        X163_y2[n] = dctrl[dd];
        dd++;
        X163_z2[n] = dctrl[dd];
        dd++;
        X163_x3[n] = dctrl[dd];
        dd++;
        X163_y3[n] = dctrl[dd];
        dd++;
        X163_z3[n] = dctrl[dd];
        dd++;
        X163_x4[n] = dctrl[dd];
        dd++;
        X163_y4[n] = dctrl[dd];
        dd++;
        X163_z4[n] = dctrl[dd];
        dd++;
        X163_x5[n] = dctrl[dd];
        dd++;
        X163_y5[n] = dctrl[dd];
        dd++;
        X163_z5[n] = dctrl[dd];
        dd++;
        X163_x6[n] = dctrl[dd];
        dd++;
        X163_y6[n] = dctrl[dd];
        dd++;
        X163_z6[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<X164;++n)
    {
        X164_x1[n] = dctrl[dd];
        dd++;
        X164_y1[n] = dctrl[dd];
        dd++;
        X164_z1[n] = dctrl[dd];
        dd++;
        X164_x2[n] = dctrl[dd];
        dd++;
        X164_y2[n] = dctrl[dd];
        dd++;
        X164_z2[n] = dctrl[dd];
        dd++;
        X164_x3[n] = dctrl[dd];
        dd++;
        X164_y3[n] = dctrl[dd];
        dd++;
        X164_z3[n] = dctrl[dd];
        dd++;
        X164_x4[n] = dctrl[dd];
        dd++;
        X164_y4[n] = dctrl[dd];
        dd++;
        X164_z4[n] = dctrl[dd];
        dd++;
        X164_x5[n] = dctrl[dd];
        dd++;
        X164_y5[n] = dctrl[dd];
        dd++;
        X164_z5[n] = dctrl[dd];
        dd++;
        X164_x6[n] = dctrl[dd];
        dd++;
        X164_y6[n] = dctrl[dd];
        dd++;
        X164_z6[n] = dctrl[dd];
        dd++;
        X164_x7[n] = dctrl[dd];
        dd++;
        X164_y7[n] = dctrl[dd];
        dd++;
        X164_z7[n] = dctrl[dd];
        dd++;
        X164_x8[n] = dctrl[dd];
        dd++;
        X164_y8[n] = dctrl[dd];
        dd++;
        X164_z8[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<X311;++n)
    {
        X311_xs[n] = dctrl[dd];
        dd++;
        X311_xe[n] = dctrl[dd];
        dd++;
        X311_ys[n] = dctrl[dd];
        dd++;
        X311_ye[n] = dctrl[dd];
        dd++;
        X311_zs[n] = dctrl[dd];
        dd++;
        X311_ze[n] = dctrl[dd];
        dd++;
        X311_w[n] = dctrl[dd];
        dd++;
        X311_rho_c[n] = dctrl[dd];
        dd++;
        X311_EA[n] = dctrl[dd];
        dd++;
        X311_d[n] = dctrl[dd];
        dd++;
        X311_l[n] = dctrl[dd];
        dd++;
        X311_H[n] = dctrl[dd];
        dd++;
        X311_P[n] = dctrl[dd];
        dd++;
        X311_facT[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<X312;++n)
    {
        X311_xs[n] = dctrl[dd];
        dd++;
        X311_xe[n] = dctrl[dd];
        dd++;
        X311_ys[n] = dctrl[dd];
        dd++;
        X311_ye[n] = dctrl[dd];
        dd++;
        X311_zs[n] = dctrl[dd];
        dd++;
        X311_ze[n] = dctrl[dd];
        dd++;
        X312_k[n] = dctrl[dd];
        dd++;
        X312_T0[n] = dctrl[dd];
        dd++;
    }

    if (X314 > 0)
    {
        for(n=0;n<X311;++n)
        {
            X314_T[n] = dctrl[dd];
            dd++;
        }
        for(n=0;n<X312;++n)
        {
            X314_T[n] = dctrl[dd];
            dd++;
        }
    }
        if (X315 > 0)
    {
        for(n=0;n<X311;++n)
        {
            X315_t[n] = dctrl[dd];
            dd++;
        }
        for(n=0;n<X312;++n)
        {
            X315_t[n] = dctrl[dd];
            dd++;
        }
    }

    for(n=0;n<X320;++n)
    {
        X320_type[n] = ictrl[ii];
        ii++;
    }

    for(n=0;n<X321;++n)
    {
        X321_Sn[n] = dctrl[dd];
        dd++;
        X321_d[n] = dctrl[dd];
        dd++;
        X321_lambda[n] = dctrl[dd];
        dd++;
        X321_dk[n] = dctrl[dd];
        dd++;
        X321_rho[n] = dctrl[dd];
        dd++;
        X321_nd[n] = dctrl[dd];
        dd++;
        X321_nl[n] = dctrl[dd];
        dd++;

        X322_D[n] = dctrl[dd];
        dd++;
        X322_L[n] = dctrl[dd];
        dd++;
        X322_x0[n] = dctrl[dd];
        dd++;
        X322_y0[n] = dctrl[dd];
        dd++;
        X322_z0[n] = dctrl[dd];
        dd++;
        X322_phi[n] = dctrl[dd];
        dd++;
        X322_theta[n] = dctrl[dd];
        dd++;
        X322_psi[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<X324;++n)
    {
        X324_x[n] = dctrl[dd];
        dd++;
        X324_y[n] = dctrl[dd];
        dd++;
        X324_z[n] = dctrl[dd];
        dd++;
    }

    for(n=0;n<Z11;++n)
    {
        Z11_x[n] = dctrl[dd];
        dd++;
        Z11_y[n] = dctrl[dd];
        dd++;
        Z11_z[n] = dctrl[dd];
        dd++;
        Z11_l[n] = dctrl[dd];
        dd++;
        Z11_w[n] = dctrl[dd];
        dd++;
        Z11_t[n] = dctrl[dd];
        dd++;
        Z11_rho[n] = dctrl[dd];
        dd++;
        Z11_e[n] = dctrl[dd];
        dd++;
        Z11_ix[n] = dctrl[dd];
        dd++;
        Z11_iy[n] = dctrl[dd];
        dd++;
        Z11_iz[n] = dctrl[dd];
        dd++;
        Z11_nu[n] = dctrl[dd];
        dd++;
        Z11_n[n] = dctrl[dd];
        dd++;
    }

    // NHFLOW Lagrangian particles
    L10 = ictrl[ii];
    ii++;
    L11 = ictrl[ii];
    ii++;
    L21 = ictrl[ii];
    ii++;
    L22 = ictrl[ii];
    ii++;
    L23 = ictrl[ii];
    ii++;
    L31 = dctrl[dd];
    dd++;
    L32 = ictrl[ii];
    ii++;
    L33 = dctrl[dd];
    dd++;
    L34 = dctrl[dd];
    dd++;
    L41 = ictrl[ii];
    ii++;
    L41_u = dctrl[dd];
    dd++;
    L41_dir = dctrl[dd];
    dd++;
    L51 = ictrl[ii];
    ii++;
    L52 = ictrl[ii];
    ii++;
    L53 = ictrl[ii];
    ii++;
    L61 = dctrl[dd];
    dd++;
    L62 = ictrl[ii];
    ii++;

    Darray(L21_val,9*L21);
    Darray(L22_val,12*L22);
    Darray(L23_val,12*L23);

    for(n=0;n<9*L21;++n)
    {
        L21_val[n] = dctrl[dd];
        dd++;
    }
    for(n=0;n<12*L22;++n)
    {
        L22_val[n] = dctrl[dd];
        dd++;
    }
    for(n=0;n<12*L23;++n)
    {
        L23_val[n] = dctrl[dd];
        dd++;
    }


    // HYDRO (R)
    R10 = ictrl[ii];
    ii++;
    R12 = ictrl[ii];
    ii++;
    R30 = ictrl[ii];
    ii++;
    R40 = ictrl[ii];
    ii++;
    R41 = ictrl[ii];
    ii++;
    R50 = ictrl[ii];
    ii++;
    R11 = dctrl[dd];
    dd++;
    R20 = dctrl[dd];
    dd++;
    R31 = dctrl[dd];
    dd++;
    R32_Ks = dctrl[dd];
    dd++;
    R32_psi = dctrl[dd];
    dd++;
    R32_dth = dctrl[dd];
    dd++;
    R90 = dctrl[dd];
    dd++;
    Iarray(R40_ID,R40);
    Darray(R40_x,R40);
    Darray(R40_y,R40);
    Darray(R40_Q,R40);
    Iarray(R41_ID,R41);
    for(n=0;n<R40;++n)
    {
        R40_ID[n] = ictrl[ii];
        ii++;
        R40_x[n] = dctrl[dd];
        dd++;
        R40_y[n] = dctrl[dd];
        dd++;
        R40_Q[n] = dctrl[dd];
        dd++;
    }
    for(n=0;n<R41;++n)
    {
        R41_ID[n] = ictrl[ii];
        ii++;
    }

    // HYDRO (R), rasters of the soil
    R33 = ictrl[ii];
    ii++;
    R35 = ictrl[ii];
    ii++;
    R34 = dctrl[dd];
    dd++;

    // HYDRO (R), catchment model
    R100 = ictrl[ii];
    ii++;
    R106 = ictrl[ii];
    ii++;
    R101 = dctrl[dd];
    dd++;
    R102 = dctrl[dd];
    dd++;
    R103 = dctrl[dd];
    dd++;
    R104 = dctrl[dd];
    dd++;
    R105 = dctrl[dd];
    dd++;
    R107 = ictrl[ii];
    ii++;
    R108 = ictrl[ii];
    ii++;
    R109 = dctrl[dd];
    dd++;
    R110 = ictrl[ii];
    ii++;
    R120 = ictrl[ii];
    ii++;
    R130 = ictrl[ii];
    ii++;

    ii_recv=ii;
    dd_recv=dd;
}
