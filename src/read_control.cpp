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

#include "control.h"
#include "lexer.h"
#include <ctype.h>
#include <fstream>
#include <sstream>
#include <string>

// rest of the line after the values of a key: true if it starts with a number (a value too many)
static bool control_extra_number(std::ifstream &control)
{
    std::string rest;
    std::getline(control, rest);
    std::istringstream rs(rest);
    std::string test;
    return (rs >> test) && isdigit((unsigned char)test[0]);
}

void control::read_control(lexer *p)
{
    std::string line;
    char c;
    int numint;
    int count = 0;
    double xtemp;

    std::ifstream control("ctrl.txt", std::ios_base::in);
    if(!control)
    {
        cout << endl
             << ("no 'ctrl.txt' file found") << endl
             << endl;
        exit(1);
    }

    if(p->mpirank == 0)
        cout << "read ctrl" << endl;

    while(!control.eof())
    {
        control >> c;

        if(c == '/')
        {
            control.ignore(1000, '\n');
        }
        else
        {
            switch(c)
            {
            case 'A':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> A10;
                    clear(c, numint);
                    break;
                case 210:
                    control >> A210;
                    clear(c, numint);
                    break;
                case 209:
                    control >> A209;
                    clear(c, numint);
                    break;
                case 211:
                    control >> A211;
                    clear(c, numint);
                    break;
                case 212:
                    control >> A212;
                    clear(c, numint);
                    break;
                case 213:
                    control >> A213;
                    clear(c, numint);
                    break;
                case 214:
                    control >> A214;
                    clear(c, numint);
                    break;
                case 215:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 216:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 217:
                    control >> A217;
                    clear(c, numint);
                    break;
                case 218:
                    control >> A218;
                    clear(c, numint);
                    break;
                case 219:
                    control >> A219;
                    clear(c, numint);
                    break;
                case 220:
                    control >> A220;
                    clear(c, numint);
                    break;
                case 221:
                    control >> A221;
                    clear(c, numint);
                    break;
                case 222:
                    control >> A222;
                    clear(c, numint);
                    break;
                case 223:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 224:
                    control >> A224;
                    clear(c, numint);
                    break;
                case 225:
                    control >> A225;
                    clear(c, numint);
                    break;
                case 230:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 226:
                    control >> A226;
                    // retired: the semi-implicit SFLOW is A 210 11 / 12 / 13
                    if(A226 == 1)
                    {
                        cout << "!!! ctrl.txt: A 226 1 is no longer used: the semi-implicit SFLOW is A 210 11 (one-step predictor, "
                             << "recommended), A 210 12 (SSP-RK2 predictor) or A 210 13 (SSP-RK3 predictor) !!!" << endl;
                        exit(1);
                    }
                    cout << "ctrl.txt: A 226 0 is no longer used and is ignored (explicit SFLOW: A 210 2 / 3)" << endl;
                    A226 = 0;
                    clear(c, numint);
                    break;
                case 227:
                    control >> A227;
                    clear(c, numint);
                    break;
                case 228:
                    control >> A228;
                    clear(c, numint);
                    break;
                case 229:
                    control >> A229;
                    // retired: the wetting and drying of the semi-implicit SFLOW follows A 243
                    if(A229 == 0)
                    {
                        cout << "!!! ctrl.txt: A 229 0 is no longer used: the wetting and drying of the semi-implicit SFLOW follows "
                             << "A 243 (A 243 0: off) !!!" << endl;
                        exit(1);
                    }
                    cout << "ctrl.txt: A 229 1 is no longer used and is ignored (the semi-implicit SFLOW wets and dries with A 243 > 0)" << endl;
                    clear(c, numint);
                    break;
                case 233:
                    control >> A233;
                    clear(c, numint);
                    break;
                case 234:
                    control >> A234;
                    clear(c, numint);
                    break;
                case 232:
                    control >> A232;
                    clear(c, numint);
                    break;
                case 231:
                    control >> A231;
                    clear(c, numint);
                    break;
                case 235:
                    control >> A235;
                    clear(c, numint);
                    break;
                case 236:
                    control >> A236;
                    clear(c, numint);
                    break;
                case 270:
                    control >> A270;
                    clear(c, numint);
                    break;
                case 240:
                    control >> A240;
                    clear(c, numint);
                    break;
                case 241:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 242:
                    control >> A242;
                    clear(c, numint);
                    break;
                case 243:
                    control >> A243;
                    clear(c, numint);
                    break;
                case 244:
                    control >> A244;
                    clear(c, numint);
                    break;
                case 246:
                    control >> A246;
                    clear(c, numint);
                    break;
                case 247:
                    control >> A247;
                    clear(c, numint);
                    break;
                case 248:
                    control >> A248;
                    clear(c, numint);
                    break;
                case 249:
                    control >> A249;
                    clear(c, numint);
                    break;
                case 250:
                    control >> A250;
                    clear(c, numint);
                    break;
                case 251:
                    control >> A251_val;
                    A251 = 1;
                    clear(c, numint);
                    break;
                case 260:
                    control >> A260;
                    clear(c, numint);
                    break;
                case 261:
                    control >> A261;
                    clear(c, numint);
                    break;
                case 262:
                    control >> A262;
                    clear(c, numint);
                    break;
                case 263:
                    control >> A263;
                    clear(c, numint);
                    break;
                case 264:
                    control >> A264;
                    clear(c, numint);
                    break;
                case 305:
                    control >> A305;
                    clear(c, numint);
                    break;
                case 301:
                    control >> A301_1 >> A301_2;
                    clear(c, numint);
                    break;
                case 302:
                    control >> A302;
                    clear(c, numint);
                    break;
                case 333:
                    control >> A333;
                    clear(c, numint);
                    break;
                case 303:
                    control >> A303;
                    clear(c, numint);
                    break;
                case 304:
                    control >> A304;
                    clear(c, numint);
                    break;
                case 306:
                    control >> A306;
                    clear(c, numint);
                    break;
                case 307:
                    control >> A307;
                    clear(c, numint);
                    break;
                case 308:
                    control >> A308;
                    clear(c, numint);
                    break;
                case 309:
                    control >> A309;
                    clear(c, numint);
                    break;
                case 310:
                    control >> A310;
                    clear(c, numint);
                    break;
                case 311:
                    control >> A311;
                    clear(c, numint);
                    break;
                case 312:
                    control >> A312;
                    clear(c, numint);
                    break;
                case 313:
                    control >> A313;
                    clear(c, numint);
                    break;
                case 314:
                    control >> A314;
                    clear(c, numint);
                    break;
                case 315:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 316:
                    control >> A316;
                    clear(c, numint);
                    break;
                case 317:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 318:
                    control >> A318;
                    clear(c, numint);
                    break;
                case 319:
                    control >> A319;
                    clear(c, numint);
                    break;
                case 320:
                    control >> A320;
                    clear(c, numint);
                    break;
                case 321:
                    control >> A321;
                    clear(c, numint);
                    break;
                case 322:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 323:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 324:
                    control >> A324;
                    clear(c, numint);
                    break;
                case 325:
                    control >> A325;
                    clear(c, numint);
                    break;
                case 328:
                    control >> A328;
                    clear(c, numint);
                    break;
                case 430:
                    control >> A430;
                    clear(c, numint);
                    break;
                case 326:
                    control >> A326;
                    clear(c, numint);
                    break;
                case 327:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 329:
                    control >> A329;
                    clear(c, numint);
                    break;
                case 330:
                    control >> A330;
                    clear(c, numint);
                    break;
                case 331:
                    control >> A331;
                    clear(c, numint);
                    break;
                case 332:
                    control >> A332;
                    clear(c, numint);
                    break;
                case 334:
                    control >> A334;
                    clear(c, numint);
                    break;
                case 335:
                    control >> A335;
                    clear(c, numint);
                    break;
                case 336:
                    control >> A336;
                    clear(c, numint);
                    break;
                case 337:
                    control >> A337;
                    clear(c, numint);
                    break;
                case 338:
                    control >> A338;
                    clear(c, numint);
                    break;
                case 339:
                    control >> A339;
                    clear(c, numint);
                    break;
                case 340:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 341:
                    control >> A341;
                    clear(c, numint);
                    break;
                case 342:
                    control >> A342;
                    clear(c, numint);
                    break;
                case 343:
                    control >> A343;
                    clear(c, numint);
                    break;
                case 344:
                    control >> A344;
                    clear(c, numint);
                    break;
                case 345:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 346:
                    control >> A346;
                    clear(c, numint);
                    break;
                case 347:
                    control >> A347;
                    clear(c, numint);
                    break;
                case 348:
                    control >> A348;
                    clear(c, numint);
                    break;
                case 349:
                    control >> A349;
                    clear(c, numint);
                    break;
                case 350:
                    control >> A350;
                    clear(c, numint);
                    break;
                case 351:
                    control >> A351;
                    clear(c, numint);
                    break;
                case 352:
                    control >> A352;
                    clear(c, numint);
                    break;
                case 353:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 354:
                    control >> A354;
                    clear(c, numint);
                    break;
                case 355:
                    control >> A355;
                    clear(c, numint);
                    break;
                case 356:
                    control >> A356;
                    clear(c, numint);
                    break;
                case 357:
                    control >> A357;
                    clear(c, numint);
                    break;
                case 358:
                    control >> A358;
                    clear(c, numint);
                    break;
                case 359:
                    control >> A359;
                    clear(c, numint);
                    break;
                case 360:
                    control >> A360;
                    clear(c, numint);
                    break;
                case 361:
                    control >> A361;
                    clear(c, numint);
                    break;
                case 362:
                    control >> A362;
                    clear(c, numint);
                    break;
                case 363:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 364:
                    control >> A364;
                    clear(c, numint);
                    break;
                case 365:
                    control >> A365;
                    clear(c, numint);
                    break;
                case 366:
                    control >> A366;
                    clear(c, numint);
                    break;
                case 367:
                    control >> A367;
                    clear(c, numint);
                    break;
                case 368:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 369:
                    control >> A369;
                    clear(c, numint);
                    break;
                case 370:
                    control >> A370;
                    clear(c, numint);
                    break;
                case 371:
                    control >> A371_u >> A371_dir;
                    clear(c, numint);
                    break;
                case 372:
                    control >> A372_xs >> A372_xe >> A372_ys >> A372_ye;
                    p->XYin(A372_xs, A372_ys);
                    p->XYin(A372_xe, A372_ye);
                    A372 = 1;
                    clear(c, numint);
                    break;
                case 373:
                    control >> A373;
                    clear(c, numint);
                    break;
                case 374:
                    control >> A374;
                    clear(c, numint);
                    break;
                case 375:
                    control >> A375;
                    clear(c, numint);
                    break;
                case 376:
                    control >> A376_s >> A376_sc >> A376_c;
                    clear(c, numint);
                    break;
                case 377:
                    control >> A377;
                    clear(c, numint);
                    break;
                case 406:
                    control >> A406;
                    clear(c, numint);
                    break;
                case 405:
                    control >> A405;
                    clear(c, numint);
                    break;
                case 404:
                    control >> A404;
                    clear(c, numint);
                    break;
                case 407:
                    control >> A407;
                    clear(c, numint);
                    break;
                case 408:
                    control >> A408;
                    clear(c, numint);
                    break;
                case 409:
                    control >> A409;
                    clear(c, numint);
                    break;
                case 411:
                    control >> A411;
                    clear(c, numint);
                    break;
                case 412:
                    control >> A412;
                    clear(c, numint);
                    break;
                case 379:
                    control >> A379_1 >> A379_2;
                    clear(c, numint);
                    break;
                case 378:
                    control >> A378;
                    clear(c, numint);
                    break;
                case 380:
                    control >> A380;
                    clear(c, numint);
                    break;
                case 381:
                    control >> A381;
                    clear(c, numint);
                    break;
                case 382:
                    control >> A382;
                    clear(c, numint);
                    break;
                case 383:
                    control >> A383;
                    clear(c, numint);
                    break;
                case 384:
                    control >> A384_mu >> A384_e;
                    clear(c, numint);
                    break;
                case 385:
                    control >> A385;
                    clear(c, numint);
                    break;
                case 386:
                    control >> A386;
                    clear(c, numint);
                    break;
                case 387:
                    control >> A387;
                    clear(c, numint);
                    break;
                case 388:
                    control >> A388;
                    clear(c, numint);
                    break;
                case 389:
                    control >> A389;
                    clear(c, numint);
                    break;
                case 390:
                    control >> A390;
                    clear(c, numint);
                    break;
                case 391:
                    control >> A391;
                    clear(c, numint);
                    break;
                case 392:
                    control >> A392_K >> A392_C;
                    clear(c, numint);
                    break;
                case 393:
                    control >> A393;
                    clear(c, numint);
                    break;
                case 394:
                    control >> A394;
                    clear(c, numint);
                    break;
                case 395:
                    control >> A395_dir >> A395_off;
                    clear(c, numint);
                    break;
                case 396:
                    control >> A396;
                    clear(c, numint);
                    break;
                case 397:
                    control >> A397_E >> A397_nu;
                    clear(c, numint);
                    break;
                case 398:
                    control >> A398;
                    clear(c, numint);
                    break;
                case 399:
                    control >> A399_m >> A399_A >> A399_seed;
                    clear(c, numint);
                    break;
                case 400:
                    control >> A400;
                    clear(c, numint);
                    break;
                case 401:
                    control >> A401;
                    clear(c, numint);
                    break;
                case 402:
                    control >> A402_L >> A402_C >> A402_T;
                    clear(c, numint);
                    break;
                case 403:
                    control >> A403;
                    clear(c, numint);
                    break;
                case 413:
                    control >> A413;
                    clear(c, numint);
                    break;
                case 414:
                    control >> A414;
                    clear(c, numint);
                    break;
                case 415:
                    control >> A415;
                    clear(c, numint);
                    break;
                case 416:
                    control >> A416;
                    clear(c, numint);
                    break;
                case 417:
                    control >> A417;
                    clear(c, numint);
                    break;

                case 450:
                    control >> A450;
                    clear(c, numint);
                    break;
                case 451:
                    control >> A451;
                    clear(c, numint);
                    break;
                case 452:
                    control >> A452;
                    clear(c, numint);
                    break;
                case 453:
                    control >> A453;
                    clear(c, numint);
                    break;
                case 454:
                    control >> A454;
                    clear(c, numint);
                    break;
                case 455:
                    control >> A455;
                    clear(c, numint);
                    break;
                case 456:
                    control >> A456;
                    clear(c, numint);
                    break;
                case 457:
                    control >> A457;
                    clear(c, numint);
                    break;
                case 458:
                    control >> A458;
                    clear(c, numint);
                    break;
                case 459:
                    control >> A459;
                    clear(c, numint);
                    break;
                case 460:
                    control >> A460;
                    clear(c, numint);
                    break;
                case 461:
                    control >> A461;
                    clear(c, numint);
                    break;
                case 462:
                    control >> A462;
                    clear(c, numint);
                    break;
                case 463:
                    control >> A463;
                    clear(c, numint);
                    break;
                case 464:
                    control >> A464;
                    clear(c, numint);
                    break;
                case 465:
                    control >> A465;
                    clear(c, numint);
                    break;
                case 466:
                    control >> A466;
                    clear(c, numint);
                    break;
                case 467:
                    control >> A467;
                    clear(c, numint);
                    break;
                case 468:
                    control >> A468;
                    clear(c, numint);
                    break;
                case 469:
                    control >> A469;
                    clear(c, numint);
                    break;
                case 470:
                    control >> A470;
                    clear(c, numint);
                    break;
                case 410:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 440:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;

                case 509:
                    control >> A509;
                    clear(c, numint);
                    break;
                case 510:
                    control >> A510;
                    clear(c, numint);
                    break;
                case 511:
                    control >> A511;
                    clear(c, numint);
                    break;
                case 512:
                    control >> A512;
                    clear(c, numint);
                    break;
                case 513:
                    control >> A513;
                    clear(c, numint);
                    break;
                case 514:
                    control >> A514;
                    clear(c, numint);
                    break;
                case 515:
                    control >> A515;
                    clear(c, numint);
                    break;
                case 516:
                    control >> A516;
                    clear(c, numint);
                    break;
                case 517:
                    control >> A517;
                    clear(c, numint);
                    break;
                case 518:
                    control >> A518;
                    clear(c, numint);
                    break;
                case 519:
                    control >> A519;
                    clear(c, numint);
                    break;
                case 520:
                    control >> A520;
                    clear(c, numint);
                    break;
                case 521:
                    control >> A521;
                    clear(c, numint);
                    break;
                case 522:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 523:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 524:
                    control >> A524;
                    clear(c, numint);
                    break;
                case 525:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 526:
                    control >> A526;
                    clear(c, numint);
                    break;
                case 527:
                    control >> A527;
                    clear(c, numint);
                    break;
                case 528:
                    control >> A528;
                    clear(c, numint);
                    break;
                case 529:
                    control >> A529;
                    clear(c, numint);
                    break;
                case 530:
                    control >> A530;
                    clear(c, numint);
                    break;
                case 531:
                    control >> A531;
                    clear(c, numint);
                    break;
                case 532:
                    control >> A532;
                    clear(c, numint);
                    break;
                case 533:
                    control >> A533;
                    clear(c, numint);
                    break;
                case 534:
                    control >> A534;
                    // retired: the semi-implicit NHFLOW is A 510 11 / 12 / 13
                    if(A534 == 1)
                    {
                        cout << "!!! ctrl.txt: A 534 1 is no longer used: the semi-implicit NHFLOW is A 510 11 (one-step predictor), "
                             << "A 510 12 (SSP-RK2 predictor) or A 510 13 (SSP-RK3 predictor) !!!" << endl;
                        exit(1);
                    }
                    cout << "ctrl.txt: A 534 0 is no longer used and is ignored (explicit NHFLOW: A 510 2 / 3)" << endl;
                    A534 = 0;
                    clear(c, numint);
                    break;
                case 535:
                    control >> A535;
                    clear(c, numint);
                    break;
                case 505:
                    control >> A505;
                    clear(c, numint);
                    break;
                case 536:
                    control >> A536;
                    clear(c, numint);
                    break;
                case 537:
                    control >> A537;
                    clear(c, numint);
                    break;
                case 506:
                    control >> A506;
                    clear(c, numint);
                    break;
                case 538:
                    control >> A538;
                    clear(c, numint);
                    break;
                case 507:
                    control >> A507;
                    clear(c, numint);
                    break;
                case 508:
                    control >> A508;
                    clear(c, numint);
                    break;
                case 539:
                    control >> A539;
                    clear(c, numint);
                    break;
                case 540:
                    control >> A540;
                    clear(c, numint);
                    break;
                case 542:
                    control >> A542;
                    clear(c, numint);
                    break;
                case 543:
                    control >> A543;
                    clear(c, numint);
                    break;
                case 546:
                    control >> A546;
                    clear(c, numint);
                    break;
                case 547:
                    control >> A547_c >> A547_nu0;
                    clear(c, numint);
                    break;
                case 600:
                    control >> A600;
                    clear(c, numint);
                    break;
                case 601:
                    control >> A601_s >> A601_t;
                    clear(c, numint);
                    break;
                case 602:
                    control >> A602_x1 >> A602_y1 >> A602_c1 >> A602_x2 >> A602_y2 >> A602_c2;
                    A602 = 1;
                    clear(c, numint);
                    break;
                case 603:
                    control >> A603_x1 >> A603_y1 >> A603_c1 >> A603_x2 >> A603_y2 >> A603_c2;
                    A603 = 1;
                    clear(c, numint);
                    break;
                case 604:
                    control >> A604;
                    clear(c, numint);
                    break;
                case 605:
                    control >> A605_sig >> A605_k0;
                    clear(c, numint);
                    break;
                case 606:
                    control >> A606_s >> A606_t;
                    clear(c, numint);
                    break;
                case 607:
                    control >> A607_s >> A607_t;
                    clear(c, numint);
                    break;
                case 608:
                    control >> A608;
                    clear(c, numint);
                    break;
                case 609:
                    control >> A609;
                    clear(c, numint);
                    break;
                case 611:
                    ++A611;
                    clear(c, numint);
                    break;
                case 612:
                    ++A612;
                    clear(c, numint);
                    break;
                case 614:
                    control >> A614 >> A614_a >> A614_l >> A614_x0;
                    clear(c, numint);
                    break;
                case 613:
                    control >> A613;
                    clear(c, numint);
                    break;
                case 623:
                    control >> A623;
                    clear(c, numint);
                    break;
                case 624:
                    control >> A624;
                    clear(c, numint);
                    break;
                case 625:
                    control >> A625_am >> A625_pm >> A625_ah >> A625_ph;
                    clear(c, numint);
                    break;
                case 626:
                    control >> A626_kmin >> A626_clim;
                    clear(c, numint);
                    break;
                case 549:
                    control >> A549 >> A549_c;
                    clear(c, numint);
                    break;
                case 627:
                    control >> A627_c >> A627_h;
                    clear(c, numint);
                    break;
                case 620:
                    control >> A620;
                    clear(c, numint);
                    break;
                case 621:
                    control >> A621_rho0 >> A621_t0 >> A621_s0 >> A621_alpha >> A621_beta;
                    clear(c, numint);
                    break;
                case 622:
                    control >> A622;
                    clear(c, numint);
                    break;
                case 610:
                    control >> A610;
                    clear(c, numint);
                    break;
                case 548:
                    control >> A548;
                    clear(c, numint);
                    break;
                case 541:
                    control >> A541;
                    clear(c, numint);
                    break;
                case 544:
                    control >> A544;
                    clear(c, numint);
                    break;
                case 545:
                    control >> A545;
                    clear(c, numint);
                    break;
                case 500:
                    control >> A500;
                    clear(c, numint);
                    break;
                case 501:
                    control >> A501;
                    clear(c, numint);
                    break;
                case 502:
                    control >> A502;
                    clear(c, numint);
                    break;
                case 503:
                    control >> A503;
                    clear(c, numint);
                    break;
                case 504:
                    control >> A504;
                    clear(c, numint);
                    break;
                case 550:
                    control >> A550;
                    clear(c, numint);
                    break;
                case 551:
                    control >> A551;
                    clear(c, numint);
                    break;
                case 552:
                    control >> A552;
                    clear(c, numint);
                    break;
                case 553:
                    control >> A553;
                    clear(c, numint);
                    break;
                case 554:
                    control >> A554;
                    clear(c, numint);
                    break;
                case 555:
                    control >> A555;
                    clear(c, numint);
                    break;
                case 556:
                    control >> A556;
                    clear(c, numint);
                    break;
                case 557:
                    control >> A557;
                    clear(c, numint);
                    break;
                case 558:
                    control >> A558;
                    clear(c, numint);
                    break;
                case 559:
                    control >> A559;
                    clear(c, numint);
                    break;
                case 560:
                    control >> A560;
                    clear(c, numint);
                    break;
                case 561:
                    control >> A561;
                    clear(c, numint);
                    break;
                case 562:
                    control >> A562_cs >> A562_nub;
                    clear(c, numint);
                    break;
                case 563:
                    control >> A563;
                    clear(c, numint);
                    break;
                case 564:
                    control >> A564;
                    clear(c, numint);
                    break;
                case 565:
                    control >> A565;
                    clear(c, numint);
                    break;
                case 566:
                    control >> A566;
                    clear(c, numint);
                    break;
                case 567:
                    control >> A567;
                    clear(c, numint);
                    break;
                case 568:
                    control >> A568;
                    clear(c, numint);
                    break;
                case 569:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 570:
                    control >> A570;
                    clear(c, numint);
                    break;
                case 571:
                    control >> A571_u >> A571_dir;
                    clear(c, numint);
                    break;
                case 572:
                    control >> A572_xs >> A572_xe >> A572_ys >> A572_ye;
                    p->XYin(A572_xs, A572_ys);
                    p->XYin(A572_xe, A572_ye);
                    A572 = 1;
                    clear(c, numint);
                    break;
                case 573:
                    control >> A573;
                    clear(c, numint);
                    break;
                case 574:
                    control >> A574;
                    clear(c, numint);
                    break;
                case 575:
                    control >> A575;
                    clear(c, numint);
                    break;
                case 576:
                    control >> A576_s >> A576_sc >> A576_c;
                    clear(c, numint);
                    break;
                case 577:
                    control >> A577;
                    clear(c, numint);
                    break;
                case 578:
                    control >> A578;
                    clear(c, numint);
                    break;
                case 579:
                    control >> A579;
                    clear(c, numint);
                    break;
                case 580:
                    control >> A580;
                    clear(c, numint);
                    break;
                case 582:
                    control >> A582;
                    clear(c, numint);
                    break;
                case 595:
                    control >> A595;
                    clear(c, numint);
                    break;
                case 596:
                    control >> A596;
                    clear(c, numint);
                    break;
                case 597:
                    control >> A597;
                    clear(c, numint);
                    break;
                case 598:
                    control >> A598;
                    clear(c, numint);
                    break;
                case 581:
                    ++A581;
                    clear(c, numint);
                    break;
                case 583:
                    ++A583;
                    clear(c, numint);
                    break;
                case 584:
                    ++A584;
                    clear(c, numint);
                    break;
                case 585:
                    ++A585;
                    clear(c, numint);
                    break;
                case 586:
                    ++A586;
                    clear(c, numint);
                    break;
                case 587:
                    ++A587;
                    clear(c, numint);
                    break;
                case 588:
                    ++A588;
                    clear(c, numint);
                    break;
                case 589:
                    ++A589;
                    clear(c, numint);
                    break;
                case 590:
                    control >> A590;
                    clear(c, numint);
                    break;
                case 591:
                    control >> A591_x >> A591_y >> A591_z;
                    A591 = 1;
                    clear(c, numint);
                    break;
                case 592:
                    control >> A592_dx >> A592_dy >> A592_dz;
                    A592 = 1;
                    clear(c, numint);
                    break;
                case 593:
                    control >> A593_x >> A593_y >> A593_z >> A593_phi >> A593_theta >> A593_psi;
                    p->XYin(A593_x, A593_y);
                    A593 = 1;
                    clear(c, numint);
                    break;
                case 594:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 599:
                    control >> A599;
                    clear(c, numint);
                    break;
                case 700:
                    control >> A700;
                    clear(c, numint);
                    break;
                case 701:
                    control >> A701;
                    clear(c, numint);
                    break;
                case 702:
                    control >> A702_fmin >> A702_fmax;
                    clear(c, numint);
                    break;
                case 703:
                    control >> A703;
                    clear(c, numint);
                    break;
                case 784:
                    control >> A784;
                    clear(c, numint);
                    break;
                case 704:
                    control >> A704;
                    clear(c, numint);
                    break;
                case 705:
                    control >> A705;
                    clear(c, numint);
                    break;
                case 706:
                    control >> A706;
                    clear(c, numint);
                    break;
                case 707:
                    control >> A707;
                    clear(c, numint);
                    break;
                case 708:
                    control >> A708;
                    clear(c, numint);
                    break;
                case 710:
                    control >> A710;
                    clear(c, numint);
                    break;
                case 711:
                    control >> A711;
                    clear(c, numint);
                    break;
                case 712:
                    control >> A712_xm >> A712_xp >> A712_ym >> A712_yp;
                    clear(c, numint);
                    break;
                case 713:
                    control >> A713;
                    clear(c, numint);
                    break;
                case 714:
                    control >> A714;
                    clear(c, numint);
                    break;
                case 720:
                    control >> A720;
                    clear(c, numint);
                    break;
                case 721:
                    control >> A721_us >> A721_ue >> A721_xs >> A721_xe;
                    clear(c, numint);
                    break;
                case 727:
                    control >> A727_x0 >> A727_x1 >> A727_y0 >> A727_y1;
                    clear(c, numint);
                    break;
                case 728:
                    control >> A728;
                    clear(c, numint);
                    break;
                case 729:
                    control >> A729;
                    clear(c, numint);
                    break;
                case 785:
                    control >> A785;
                    clear(c, numint);
                    break;
                case 786:
                    control >> A786;
                    clear(c, numint);
                    break;
                case 787:
                    control >> A787;
                    clear(c, numint);
                    break;
                case 788:
                    control >> A788;
                    clear(c, numint);
                    break;
                case 789:
                    control >> A789;
                    clear(c, numint);
                    break;
                case 730:
                    control >> A730;
                    clear(c, numint);
                    break;
                case 731:
                    control >> A731_u10 >> A731_dir;
                    clear(c, numint);
                    break;
                case 732:
                    control >> A732;
                    clear(c, numint);
                    break;
                case 733:
                    control >> A733;
                    clear(c, numint);
                    break;
                case 734:
                    control >> A734;
                    clear(c, numint);
                    break;
                case 735:
                    control >> A735;
                    clear(c, numint);
                    break;
                case 740:
                    control >> A740;
                    clear(c, numint);
                    break;
                case 741:
                    control >> A741_alpha >> A741_gamma;
                    clear(c, numint);
                    break;
                case 742:
                    control >> A742;
                    clear(c, numint);
                    break;
                case 743:
                    control >> A743;
                    clear(c, numint);
                    break;
                case 744:
                    control >> A744;
                    clear(c, numint);
                    break;
                case 736:
                    control >> A736_cutfr >> A736_urcrit >> A736_urslim;
                    clear(c, numint);
                    break;
                case 737:
                    control >> A737;
                    clear(c, numint);
                    break;
                case 745:
                    control >> A745;
                    clear(c, numint);
                    break;
                case 746:
                    control >> A746;
                    clear(c, numint);
                    break;
                case 747:
                    control >> A747;
                    clear(c, numint);
                    break;
                case 748:
                    control >> A748;
                    clear(c, numint);
                    break;
                case 749:
                    control >> A749;
                    clear(c, numint);
                    break;
                case 750:
                    control >> A750;
                    clear(c, numint);
                    break;
                case 751:
                    control >> A751;
                    clear(c, numint);
                    break;
                case 752:
                    control >> A752;
                    clear(c, numint);
                    break;
                case 753:
                    control >> A753;
                    clear(c, numint);
                    break;
                case 760:
                    ++A760;
                    clear(c, numint);
                    break;
                case 722:
                    ++A722;
                    clear(c, numint);
                    break;
                case 723:
                    control >> A723_kr >> A723_pown;
                    clear(c, numint);
                    break;
                case 724:
                    control >> A724;
                    clear(c, numint);
                    break;
                case 725:
                    ++A725;
                    clear(c, numint);
                    break;
                case 726:
                    ++A726;
                    clear(c, numint);
                    break;
                case 754:
                    control >> A754;
                    clear(c, numint);
                    break;
                case 755:
                    control >> A755_h >> A755_d >> A755_n >> A755_cd;
                    clear(c, numint);
                    break;
                case 756:
                    control >> A756;
                    clear(c, numint);
                    break;
                case 718:
                    control >> A718;
                    clear(c, numint);
                    break;
                case 719:
                    control >> A719;
                    clear(c, numint);
                    break;
                case 761:
                    control >> A761;
                    clear(c, numint);
                    break;
                case 770:
                    control >> A770;
                    clear(c, numint);
                    break;
                case 771:
                    control >> A771;
                    clear(c, numint);
                    break;
                case 772:
                    control >> A772;
                    clear(c, numint);
                    break;
                case 773:
                    control >> A773;
                    clear(c, numint);
                    break;
                case 774:
                    control >> A774;
                    clear(c, numint);
                    break;
                case 775:
                    control >> A775;
                    clear(c, numint);
                    break;
                case 709:
                    control >> A709;
                    clear(c, numint);
                    break;
                case 790:
                    control >> A790;
                    clear(c, numint);
                    break;
                case 791:
                    control >> A791;
                    clear(c, numint);
                    break;
                case 792:
                    control >> A792;
                    clear(c, numint);
                    break;
                case 793:
                    control >> A793;
                    clear(c, numint);
                    break;
                case 794:
                    control >> A794;
                    clear(c, numint);
                    break;
                case 795:
                    control >> A795;
                    clear(c, numint);
                    break;
                case 796:
                    control >> A796;
                    clear(c, numint);
                    break;
                case 797:
                    control >> A797;
                    clear(c, numint);
                    break;
                case 715:
                    control >> A715_th1 >> A715_th2 >> A715_k;
                    clear(c, numint);
                    break;
                case 717:
                    control >> A717_th1 >> A717_th2;
                    A717 = 1;
                    clear(c, numint);
                    break;
                case 738:
                    control >> A738;
                    clear(c, numint);
                    break;
                case 739:
                    control >> A739;
                    clear(c, numint);
                    break;
                case 798:
                    control >> A798;
                    clear(c, numint);
                    break;
                case 781:
                    control >> A781;
                    clear(c, numint);
                    break;
                case 782:
                    control >> A782;
                    clear(c, numint);
                    break;
                case 783:
                    control >> A783;
                    clear(c, numint);
                    break;
                case 799:
                    control >> A799;
                    clear(c, numint);
                    break;
                case 767:
                    control >> A767;
                    clear(c, numint);
                    break;
                case 769:
                    control >> A769;
                    clear(c, numint);
                    break;
                case 776:
                    control >> A776;
                    clear(c, numint);
                    break;
                case 777:
                    control >> A777;
                    clear(c, numint);
                    break;
                case 778:
                    control >> A778;
                    clear(c, numint);
                    break;
                case 779:
                    control >> A779;
                    clear(c, numint);
                    break;
                case 759:
                    control >> A759;
                    clear(c, numint);
                    break;
                case 758:
                    control >> A758_n >> A758_m;
                    clear(c, numint);
                    break;
                case 762:
                    control >> A762;
                    clear(c, numint);
                    break;
                case 757:
                    control >> A757_cds2 >> A757_br;
                    clear(c, numint);
                    break;
                case 763:
                    control >> A763;
                    clear(c, numint);
                    break;
                case 764:
                    control >> A764;
                    clear(c, numint);
                    break;
                case 765:
                    control >> A765;
                    clear(c, numint);
                    break;
                case 766:
                    control >> A766;
                    clear(c, numint);
                    break;
                case 768:
                    control >> A768;
                    clear(c, numint);
                    break;
                case 716:
                    control >> A716_w >> A716_m;
                    clear(c, numint);
                    break;
                case 780:
                    control >> A780;
                    clear(c, numint);
                    break;
                }
                break;

            case 'B':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> B10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> B11;
                    clear(c, numint);
                    break;
                case 20:
                    control >> B20;
                    clear(c, numint);
                    break;
                case 21:
                    control >> B21;
                    clear(c, numint);
                    break;
                case 22:
                    control >> B22;
                    clear(c, numint);
                    break;
                case 23:
                    control >> B23;
                    clear(c, numint);
                    break;
                case 29:
                    control >> B29;
                    clear(c, numint);
                    break;
                case 30:
                    control >> B30;
                    clear(c, numint);
                    break;
                case 31:
                    control >> B31;
                    clear(c, numint);
                    break;
                case 32:
                    control >> B32_x >> B32_y >> B32_z;
                    p->XYin(B32_x, B32_y);
                    B32 = 1;
                    clear(c, numint);
                    break;
                case 33:
                    control >> B33;
                    clear(c, numint);
                    break;
                case 50:
                    control >> B50;
                    clear(c, numint);
                    break;
                case 51:
                    control >> B51;
                    clear(c, numint);
                    break;
                case 52:
                    control >> B52;
                    clear(c, numint);
                    break;
                case 53:
                    control >> B53;
                    clear(c, numint);
                    break;
                case 54:
                    control >> B54;
                    clear(c, numint);
                    break;
                case 55:
                    control >> B55;
                    clear(c, numint);
                    break;
                case 56:
                    control >> B56;
                    clear(c, numint);
                    break;
                case 57:
                    control >> B57;
                    clear(c, numint);
                    break;
                case 58:
                    control >> B58;
                    clear(c, numint);
                    break;
                case 60:
                    control >> B60;
                    clear(c, numint);
                    break;
                case 61:
                    control >> B61;
                    clear(c, numint);
                    break;
                case 62:
                    control >> B62;
                    clear(c, numint);
                    break;
                case 71:
                    ++B71;
                    clear(c, numint);
                    break;
                case 75:
                    control >> B75;
                    clear(c, numint);
                    break;
                case 76:
                    control >> B76;
                    clear(c, numint);
                    break;
                case 77:
                    control >> B77;
                    clear(c, numint);
                    break;
                case 81:
                    control >> B81_1 >> B81_3 >> B81_2;
                    B81 = 1;
                    clear(c, numint);
                    break;
                case 82:
                    control >> B82;
                    clear(c, numint);
                    break;
                case 83:
                    control >> B83;
                    clear(c, numint);
                    break;
                case 84:
                    control >> B84;
                    clear(c, numint);
                    break;
                case 85:
                    control >> B85;
                    clear(c, numint);
                    break;
                case 86:
                    control >> B86;
                    clear(c, numint);
                    break;
                case 87:
                    control >> B87_1 >> B87_2;
                    B87 = 1;
                    clear(c, numint);
                    break;
                case 88:
                    control >> B88;
                    clear(c, numint);
                    break;
                case 89:
                    control >> B89;
                    clear(c, numint);
                    break;
                case 90:
                    control >> B90;
                    clear(c, numint);
                    break;
                case 91: {
                    control >> B91_1 >> B91_2;

                    // a third number on the line is the old input form; the rest of the line is read so that the
                    // test also works when the key is the last line of the file (before, the stream stayed failed
                    // at the end of the file and the parser looped until "missing input parameter")
                    if(control_extra_number(control))
                    {
                        cout << endl;
                        cout << "!!! wrong input error for B 91 !!!" << endl
                             << endl;
                        cout << "!!! please check the REEF3D User Guide !!!" << endl
                             << endl
                             << endl
                             << endl;
                        exit(1);
                    }
                    B91 = 1;
                    clear(c, numint);
                    break;
                }
                case 92:
                    control >> B92;
                    clear(c, numint);
                    break;
                case 93: {
                    control >> B93_1 >> B93_2;

                    // a third number on the line is the old input form; the rest of the line is read so that the
                    // test also works when the key is the last line of the file (before, the stream stayed failed
                    // at the end of the file and the parser looped until "missing input parameter")
                    if(control_extra_number(control))
                    {
                        cout << endl;
                        cout << "!!! wrong input error for B 93 !!!" << endl
                             << endl;
                        cout << "!!! please check the REEF3D User Guide !!!" << endl
                             << endl
                             << endl
                             << endl;
                        exit(1);
                    }
                    B93 = 1;
                    clear(c, numint);
                    break;
                }
                case 94:
                    control >> B94_wdt;
                    B94 = 1;
                    clear(c, numint);
                    break;
                case 95:
                    control >> B95;
                    clear(c, numint);
                    break;
                case 96: {
                    control >> B96_1 >> B96_2;

                    // a third number on the line is the old input form; the rest of the line is read so that the
                    // test also works when the key is the last line of the file (before, the stream stayed failed
                    // at the end of the file and the parser looped until "missing input parameter")
                    if(control_extra_number(control))
                    {
                        cout << endl;
                        cout << "!!! wrong input error for B 96 !!!" << endl
                             << endl;
                        cout << "!!! please check the REEF3D User Guide !!!" << endl
                             << endl
                             << endl
                             << endl;
                        exit(1);
                    }
                    clear(c, numint);
                    break;
                }
                case 97:
                    control >> B97;
                    clear(c, numint);
                    break;
                case 98:
                    control >> B98;
                    clear(c, numint);
                    break;
                case 99:
                    control >> B99;
                    clear(c, numint);
                    break;
                case 100:
                    control >> B100;
                    clear(c, numint);
                    break;
                case 101:
                    control >> B101;
                    clear(c, numint);
                    break;
                case 102:
                    control >> B102;
                    clear(c, numint);
                    break;
                case 105:
                    control >> B105_1 >> B105_2 >> B105_3;
                    B105 = 1;
                    B105_1 = p->Alpha_deg_in(B105_1);
                    p->XYin(B105_2, B105_3);
                    clear(c, numint);
                    break;
                case 106:
                    ++B106;
                    clear(c, numint);
                    break;
                case 107:
                    ++B107;
                    clear(c, numint);
                    break;
                case 108:
                    ++B108;
                    clear(c, numint);
                    break;
                case 500:
                    ++B500;
                    clear(c, numint);
                    break;
                case 501:
                    ++B501;
                    clear(c, numint);
                    break;
                case 502:
                    ++B502;
                    clear(c, numint);
                    break;
                case 504:
                    ++B504;
                    clear(c, numint);
                    break;
                case 520:
                    ++B520;
                    clear(c, numint);
                    break;
                case 521:
                    ++B521;
                    clear(c, numint);
                    break;
                case 524:
                    ++B524;
                    clear(c, numint);
                    break;
                case 510:
                    ++B510;
                    clear(c, numint);
                    break;
                case 511:
                    ++B511;
                    clear(c, numint);
                    break;
                case 514:
                    ++B514;
                    clear(c, numint);
                    break;
                case 515:
                    ++B515;
                    clear(c, numint);
                    break;
                case 523:
                    ++B523;
                    clear(c, numint);
                    break;
                case 505:
                    ++B505;
                    clear(c, numint);
                    break;
                case 513:
                    ++B513;
                    clear(c, numint);
                    break;
                case 525:
                    ++B525;
                    clear(c, numint);
                    break;
                case 522:
                    ++B522;
                    clear(c, numint);
                    break;
                case 530:
                    control >> B530 >> B530_N;
                    clear(c, numint);
                    break;
                case 529:
                    control >> B529;
                    clear(c, numint);
                    break;
                case 526:
                    control >> B526;
                    clear(c, numint);
                    break;
                case 527:
                    control >> B527;
                    clear(c, numint);
                    break;
                case 534:
                    control >> B534_d >> B534_dx >> B534_fl >> B534_fh;
                    clear(c, numint);
                    break;
                case 535:
                    control >> B535_d >> B535_dx >> B535_fl >> B535_fh;
                    clear(c, numint);
                    break;
                case 536:
                    control >> B536;
                    clear(c, numint);
                    break;
                case 538:
                    control >> B538_fl >> B538_fh >> B538_tf >> B538_a;
                    clear(c, numint);
                    break;
                case 539:
                    control >> B539_fl >> B539_fh >> B539_tf >> B539_a;
                    clear(c, numint);
                    break;
                case 531:
                    control >> B531;
                    clear(c, numint);
                    break;
                case 532:
                    control >> B532;
                    clear(c, numint);
                    break;
                case 533:
                    control >> B533;
                    clear(c, numint);
                    break;
                case 537:
                    control >> B537;
                    clear(c, numint);
                    break;
                case 528:
                    control >> B528;
                    clear(c, numint);
                    break;
                case 110:
                    control >> B110_zs >> B110_ze;
                    B110 = 1;
                    clear(c, numint);
                    break;
                case 111:
                    control >> B111_zs >> B111_ze;
                    clear(c, numint);
                    break;
                case 112:
                    control >> B112_zs >> B112_z2 >> B112_ze;
                    clear(c, numint);
                    break;
                case 113:
                    control >> B113 >> B113_J;
                    clear(c, numint);
                    break;
                case 114:
                    control >> B114_fmin >> B114_fmax >> B114_f2min;
                    clear(c, numint);
                    break;
                case 115:
                    control >> B115;
                    clear(c, numint);
                    break;
                case 116:
                    control >> B116;
                    clear(c, numint);
                    break;
                case 117:
                    control >> B117;
                    clear(c, numint);
                    break;
                case 118:
                    control >> B118;
                    clear(c, numint);
                    break;
                case 119:
                    control >> B119;
                    clear(c, numint);
                    break;
                case 120:
                    control >> B120;
                    clear(c, numint);
                    break;
                case 122:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 123:
                    control >> B123;
                    clear(c, numint);
                    break;
                case 125:
                    control >> B125_y;
                    B125 = 1;
                    clear(c, numint);
                    break;
                case 127:
                    control >> B127;
                    clear(c, numint);
                    break;
                case 130:
                    control >> B130;
                    clear(c, numint);
                    break;
                case 131:
                    control >> B131;
                    clear(c, numint);
                    break;
                case 132:
                    control >> B132_s >> B132_e;
                    clear(c, numint);
                    break;
                case 133:
                    control >> B133;
                    clear(c, numint);
                    break;
                case 134:
                    control >> B134;
                    clear(c, numint);
                    break;
                case 135:
                    control >> B135;
                    clear(c, numint);
                    break;
                case 136:
                    control >> B136;
                    clear(c, numint);
                    break;
                case 137:
                    control >> B137;
                    clear(c, numint);
                    break;
                case 138:
                    control >> B138_1 >> B138_2;
                    B138 = 1;
                    clear(c, numint);
                    break;
                case 139:
                    control >> B139;
                    clear(c, numint);
                    break;
                case 140:
                    control >> B140;
                    clear(c, numint);
                    break;
                case 141:
                    control >> B141_x >> B141_y;
                    B141 = 1;
                    clear(c, numint);
                    break;
                case 142:
                    control >> B142;
                    clear(c, numint);
                    break;
                case 143:
                    control >> B143;
                    clear(c, numint);
                    break;
                case 144:
                    control >> B144;
                    clear(c, numint);
                    break;
                case 145:
                    control >> B145;
                    clear(c, numint);
                    break;
                case 146:
                    control >> B146;
                    clear(c, numint);
                    break;
                case 160:
                    control >> B160;
                    clear(c, numint);
                    break;
                case 170:
                    control >> B170;
                    clear(c, numint);
                    break;
                case 180:
                    control >> B180;
                    clear(c, numint);
                    break;
                case 181:
                    control >> B181_1 >> B181_2 >> B181_3;
                    clear(c, numint);
                    B181 = 1;
                    break;
                case 182:
                    control >> B182_1 >> B182_2 >> B182_3;
                    clear(c, numint);
                    B182 = 1;
                    break;
                case 183:
                    control >> B183_1 >> B183_2 >> B183_3;
                    clear(c, numint);
                    B183 = 1;
                    break;
                case 191:
                    control >> B191_1 >> B191_2 >> B191_3 >> B191_4;
                    clear(c, numint);
                    B191 = 1;
                    break;
                case 192:
                    control >> B192_1 >> B192_2 >> B192_3 >> B192_4;
                    clear(c, numint);
                    B192 = 1;
                    break;
                case 194:
                    control >> B194_s >> B194_e;
                    clear(c, numint);
                    break;
                case 201:
                    control >> B201_n >> B201_d50 >> B201_alpha >> B201_beta;
                    B201 = 1;
                    clear(c, numint);
                    break;
                case 202:
                    ++B202;
                    clear(c, numint);
                    break;
                case 203:
                    control >> B203;
                    clear(c, numint);
                    break;
                case 204:
                    control >> B204;
                    clear(c, numint);
                    break;
                case 205:
                    control >> B205;
                    clear(c, numint);
                    break;
                case 221:
                    control >> B221;
                    clear(c, numint);
                    break;
                case 206:
                    control >> B206;
                    clear(c, numint);
                    break;
                case 208:
                    control >> B208;
                    clear(c, numint);
                    break;
                case 209:
                    control >> B209;
                    clear(c, numint);
                    break;
                case 210:
                    ++B210;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 212:
                    ++B212;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 213:
                    ++B213;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 214:
                    ++B214;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 215:
                    ++B215;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 217:
                    ++B217;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 218:
                    ++B218;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 219:
                    ++B219;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 230:
                    control >> B230;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 231:
                    control >> B231_x >> B231_y >> B231_z;
                    B231 = 1;
                    clear(c, numint);
                    break;
                case 232:
                    control >> B232_dx >> B232_dy >> B232_dz;
                    B232 = 1;
                    clear(c, numint);
                    break;
                case 233:
                    control >> B233_x >> B233_y >> B233_z >> B233_phi >> B233_theta >> B233_psi;
                    B233 = 1;
                    clear(c, numint);
                    break;
                case 234:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 240:
                    ++B240;
                    clear(c, numint);
                    break;
                case 241:
                    control >> B241;
                    clear(c, numint);
                    break;
                case 242:
                    control >> B242;
                    clear(c, numint);
                    break;
                case 243:
                    control >> B243;
                    clear(c, numint);
                    break;
                case 260:
                    control >> B260;
                    clear(c, numint);
                    break;
                case 264:
                    control >> B264;
                    clear(c, numint);
                    break;
                case 265:
                    control >> B265;
                    clear(c, numint);
                    break;
                case 266:
                    control >> B266;
                    clear(c, numint);
                    break;
                case 267:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 268:
                    control >> B268;
                    clear(c, numint);
                    break;
                case 270:
                    ++B270;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 274:
                    ++B274;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 281:
                    ++B281;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 282:
                    ++B282;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 291:
                    ++B291;
                    B200 = 1;
                    clear(c, numint);
                    break;
                case 295:
                    control >> B295;
                    clear(c, numint);
                    break;
                case 307:
                    control >> B307;
                    B200 = 2;
                    clear(c, numint);
                    break;
                case 308:
                    control >> B308;
                    B200 = 2;
                    clear(c, numint);
                    break;
                case 309:
                    control >> B309;
                    clear(c, numint);
                    break;
                case 310:
                    ++B310;
                    clear(c, numint);
                    break;
                case 321:
                    ++B321;
                    clear(c, numint);
                    break;
                case 322:
                    ++B322;
                    clear(c, numint);
                    break;
                case 411:
                    ++B411;
                    clear(c, numint);
                    break;
                case 412:
                    ++B412;
                    clear(c, numint);
                    break;
                case 413:
                    ++B413;
                    clear(c, numint);
                    break;
                case 414:
                    ++B414;
                    clear(c, numint);
                    break;
                case 415:
                    ++B415;
                    clear(c, numint);
                    break;
                case 416:
                    ++B416;
                    clear(c, numint);
                    break;
                case 417:
                    ++B417;
                    clear(c, numint);
                    break;
                case 418:
                    ++B418;
                    clear(c, numint);
                    break;
                case 421:
                    ++B421;
                    clear(c, numint);
                    break;
                case 422:
                    ++B422;
                    clear(c, numint);
                    break;
                case 440:
                    ++B440;
                    clear(c, numint);
                    break;
                case 441:
                    ++B441;
                    clear(c, numint);
                    break;
                case 442:
                    ++B442;
                    clear(c, numint);
                    break;
                }
                break;

            case 'C':
                control >> numint;
                switch(numint)
                {
                case 1:
                    control >> C1;
                    clear(c, numint);
                    break;
                case 2:
                    control >> C2;
                    clear(c, numint);
                    break;
                case 3:
                    control >> C3;
                    clear(c, numint);
                    break;
                case 4:
                    control >> C4;
                    clear(c, numint);
                    break;
                case 5:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 9:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 10:
                    control >> C10;
                    clear(c, numint);
                    break;
                case 15:
                    control >> C15;
                    clear(c, numint);
                    break;
                case 20:
                    control >> C20;
                    clear(c, numint);
                    break;
                case 30:
                    control >> C30;
                    clear(c, numint);
                    break;
                case 50:
                    control >> C50_1 >> C50_2;
                    clear(c, numint);
                    break;
                case 51:
                    control >> C51;
                    clear(c, numint);
                    break;
                case 52:
                    control >> C52;
                    clear(c, numint);
                    break;
                case 53:
                    control >> C53;
                    clear(c, numint);
                    break;
                case 54:
                    control >> C54;
                    clear(c, numint);
                    break;
                case 55:
                    control >> C55;
                    clear(c, numint);
                    break;
                case 56:
                    control >> C56;
                    clear(c, numint);
                    break;
                case 57:
                    control >> C57_1 >> C57_2 >> C57_3 >> C57_4;
                    clear(c, numint);
                    break;
                case 58:
                    control >> C58_1 >> C58_2 >> C58_3 >> C58_4;
                    clear(c, numint);
                    break;
                case 75:
                    ++C75;
                    clear(c, numint);
                    break;
                }
                break;

            case 'D':
                control >> numint;
                switch(numint)
                {
                case 1:
                    control >> D1;
                    clear(c, numint);
                    break;
                case 10:
                    control >> D10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> D11;
                    clear(c, numint);
                    break;
                case 12:
                    control >> D12;
                    clear(c, numint);
                    break;
                case 13:
                    control >> D13;
                    clear(c, numint);
                    break;
                case 20:
                    control >> D20;
                    clear(c, numint);
                    break;
                case 21:
                    control >> D21;
                    clear(c, numint);
                    break;
                case 22:
                    control >> D22;
                    clear(c, numint);
                    break;
                case 23:
                    control >> D23;
                    clear(c, numint);
                    break;
                case 24:
                    control >> D24;
                    clear(c, numint);
                    break;
                case 30:
                    control >> D30;
                    clear(c, numint);
                    break;
                case 32:
                    control >> D32;
                    clear(c, numint);
                    break;
                case 31:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 37:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                }
                break;

            case 'E':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> E10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> E11;
                    clear(c, numint);
                    break;
                case 12:
                    control >> E12;
                    clear(c, numint);
                    break;
                case 13:
                    control >> E13;
                    clear(c, numint);
                    break;
                case 14:
                    control >> E14;
                    clear(c, numint);
                    break;
                case 15:
                    control >> E15;
                    clear(c, numint);
                    break;
                case 16:
                    control >> E16;
                    clear(c, numint);
                    break;
                case 17:
                    control >> E17;
                    clear(c, numint);
                    break;
                case 18:
                    control >> E18;
                    clear(c, numint);
                    break;
                case 19:
                    control >> E19;
                    clear(c, numint);
                    break;
                case 20:
                    control >> E20;
                    clear(c, numint);
                    break;
                case 21:
                    control >> E21;
                    clear(c, numint);
                    break;
                case 22:
                    control >> E22;
                    clear(c, numint);
                    break;
                case 23:
                    control >> E23;
                    clear(c, numint);
                    break;
                case 24:
                    control >> E24;
                    clear(c, numint);
                    break;
                case 25:
                    control >> E25;
                    clear(c, numint);
                    break;
                case 26:
                    control >> E26;
                    clear(c, numint);
                    break;
                case 27:
                    control >> E27;
                    clear(c, numint);
                    break;
                case 28:
                    control >> E28;
                    clear(c, numint);
                    break;
                case 29:
                    control >> E29;
                    clear(c, numint);
                    break;
                case 30:
                    control >> E30;
                    clear(c, numint);
                    break;
                case 32:
                    control >> E32;
                    clear(c, numint);
                    break;
                case 33:
                    control >> E33;
                    clear(c, numint);
                    break;
                case 34:
                    control >> E34;
                    clear(c, numint);
                    break;
                case 35:
                    control >> E35;
                    clear(c, numint);
                    break;
                case 36:
                    control >> E36;
                    clear(c, numint);
                    break;
                case 37:
                    control >> E37;
                    clear(c, numint);
                    break;
                }
                break;

            case 'F':
                control >> numint;
                switch(numint)
                {
                case 30:
                    control >> F30;
                    clear(c, numint);
                    break;
                case 31:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 32:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 33:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 34:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 35:
                    control >> F35;
                    clear(c, numint);
                    break;
                case 36:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 37:
                    control >> F37;
                    clear(c, numint);
                    break;
                case 38:
                    control >> F38;
                    clear(c, numint);
                    break;
                case 39:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 40:
                    control >> F40;
                    clear(c, numint);
                    break;
                case 41:
                    control >> F41;
                    clear(c, numint);
                    break;
                case 42:
                    control >> F42;
                    clear(c, numint);
                    break;
                case 43:
                    control >> F43;
                    clear(c, numint);
                    break;
                case 44:
                    control >> F44;
                    clear(c, numint);
                    break;
                case 45:
                    control >> F45;
                    clear(c, numint);
                    break;
                case 66:
                    control >> F66;
                    clear(c, numint);
                    break;
                case 67:
                    control >> F67;
                    clear(c, numint);
                    break;
                case 69:
                    control >> F69;
                    clear(c, numint);
                    break;
                case 46:
                    control >> F46;
                    clear(c, numint);
                    break;
                case 47:
                    control >> F47;
                    clear(c, numint);
                    break;
                case 48:
                    control >> F48;
                    clear(c, numint);
                    break;
                case 49:
                    control >> F49;
                    clear(c, numint);
                    break;
                case 50:
                    control >> F50;
                    clear(c, numint);
                    break;
                case 51:
                    control >> F51;
                    F50_flag = 1;
                    clear(c, numint);
                    break;
                case 52:
                    control >> F52;
                    F50_flag = 1;
                    clear(c, numint);
                    break;
                case 53:
                    control >> F53;
                    F50_flag = 1;
                    clear(c, numint);
                    break;
                case 54:
                    control >> F54;
                    F50_flag = 1;
                    clear(c, numint);
                    break;
                case 55:
                    control >> F55;
                    F50_flag = 1;
                    clear(c, numint);
                    break;
                case 56:
                    control >> F56;
                    F50_flag = 1;
                    clear(c, numint);
                    break;
                case 57:
                    control >> F57_1 >> F57_2 >> F57_3 >> F57_4;
                    clear(c, numint);
                    break;
                case 58:
                    control >> F58_1 >> F58_2 >> F58_3 >> F58_4;
                    clear(c, numint);
                    break;
                case 59:
                    control >> F59_xm >> F59_ym >> F59_zs >> F59_ze >> F59_r;
                    p->XYin(F59_xm, F59_ym);
                    clear(c, numint);
                    break;
                case 60:
                    control >> F60;
                    F60_flag = 1;
                    clear(c, numint);
                    break;
                case 61:
                    control >> F61;
                    clear(c, numint);
                    break;
                case 62:
                    control >> F62;
                    clear(c, numint);
                    break;
                case 63:
                    control >> F63;
                    clear(c, numint);
                    break;
                case 64:
                    control >> F64;
                    clear(c, numint);
                    break;
                case 65:
                    control >> F65;
                    clear(c, numint);
                    break;
                case 68:
                    control >> F68_x >> F68_y >> F68_z;
                    clear(c, numint);
                    F68 = 1;
                    break;
                case 70:
                    ++F70;
                    clear(c, numint);
                    break;
                case 71:
                    ++F71;
                    clear(c, numint);
                    break;
                case 72:
                    ++F72;
                    clear(c, numint);
                    break;
                case 73:
                    control >> F73;
                    clear(c, numint);
                    break;
                case 74:
                    control >> F74;
                    clear(c, numint);
                    break;
                case 75:
                    control >> F75;
                    clear(c, numint);
                    break;
                case 76:
                    control >> F76;
                    clear(c, numint);
                    break;
                case 77:
                    control >> F77;
                    clear(c, numint);
                    break;
                case 78:
                    control >> F78;
                    clear(c, numint);
                    break;
                case 79:
                    control >> F79;
                    clear(c, numint);
                    break;
                case 80:
                    control >> F80;
                    clear(c, numint);
                    break;
                case 81:
                    control >> F81;
                    clear(c, numint);
                    break;
                case 82:
                    control >> F82;
                    clear(c, numint);
                    break;
                case 83:
                    control >> F83;
                    clear(c, numint);
                    break;
                case 84:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 85:
                    control >> F85;
                    clear(c, numint);
                    break;
                case 86:
                    control >> F86;
                    clear(c, numint);
                    break;
                case 87:
                    control >> F87;
                    clear(c, numint);
                    break;
                case 88:
                    control >> F88;
                    clear(c, numint);
                    break;
                case 89:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 90:
                    control >> F90;
                    clear(c, numint);
                    break;
                case 91:
                    control >> F91;
                    clear(c, numint);
                    break;
                case 92:
                    control >> F92;
                    clear(c, numint);
                    break;
                case 93:
                    control >> F93;
                    clear(c, numint);
                    break;
                case 94:
                    control >> F94;
                    clear(c, numint);
                    break;
                case 95:
                    control >> F95;
                    clear(c, numint);
                    break;
                case 96:
                    control >> F96_xs >> F96_xe;
                    F96_xs = p->Xin(F96_xs, p->global_ymin);
                    F96_xe = p->Xin(F96_xe, p->global_ymax);
                    F96 = 1;
                    clear(c, numint);
                    break;
                case 97:
                    control >> F97_ys >> F97_ye;
                    F97 = 1;
                    clear(c, numint);
                    break;
                case 98:
                    control >> F98;
                    clear(c, numint);
                    break;
                case 100:
                    control >> F100;
                    clear(c, numint);
                    break;
                case 101:
                    control >> F101_nx >> F101_ny >> F101_nz >> F101_s >> F101_e;
                    clear(c, numint);
                    break;
                case 112:
                    ++F112;
                    clear(c, numint);
                    break;
                case 113:
                    ++F113;
                    clear(c, numint);
                    break;
                case 114:
                    ++F114;
                    clear(c, numint);
                    break;
                case 115:
                    ++F115;
                    clear(c, numint);
                    break;
                case 150:
                    control >> F150;
                    clear(c, numint);
                    break;
                case 151:
                    control >> F151;
                    clear(c, numint);
                    break;
                case 305:
                    control >> F300;
                    clear(c, numint);
                    break;
                case 306:
                    control >> F305;
                    clear(c, numint);
                    break;
                case 310:
                    control >> F310;
                    clear(c, numint);
                    break;
                case 321:
                    control >> F321;
                    clear(c, numint);
                    break;
                case 322:
                    control >> F322;
                    clear(c, numint);
                    break;
                case 323:
                    control >> F323;
                    clear(c, numint);
                    break;
                case 350:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 360:
                    control >> F360;
                    clear(c, numint);
                    break;
                case 361:
                    control >> F361;
                    clear(c, numint);
                    break;
                case 362:
                    control >> F362;
                    clear(c, numint);
                    break;
                case 369:
                    ++F369;
                    clear(c, numint);
                    break;
                case 370:
                    ++F370;
                    clear(c, numint);
                    break;
                case 371:
                    ++F371;
                    clear(c, numint);
                    break;
                case 374:
                    ++F374;
                    clear(c, numint);
                    break;
                case 375:
                    ++F375;
                    clear(c, numint);
                    break;
                case 378:
                    ++F378;
                    clear(c, numint);
                    break;
                case 379:
                    ++F379;
                    clear(c, numint);
                    break;
                case 380:
                    control >> F380;
                    clear(c, numint);
                    break;
                case 381:
                    control >> F381;
                    clear(c, numint);
                    break;
                case 382:
                    control >> F382;
                    clear(c, numint);
                    break;
                case 390:
                    ++F390;
                    clear(c, numint);
                    break;
                case 391:
                    ++F391;
                    clear(c, numint);
                    break;
                case 394:
                    ++F394;
                    clear(c, numint);
                    break;
                case 395:
                    ++F395;
                    clear(c, numint);
                    break;
                case 398:
                    ++F398;
                    clear(c, numint);
                    break;
                case 399:
                    ++F399;
                    clear(c, numint);
                    break;
                }
                break;

            case 'G':
                control >> numint;
                switch(numint)
                {
                case 1:
                    control >> G1;
                    clear(c, numint);
                    break;
                case 2:
                    control >> G2;
                    clear(c, numint);
                    break;
                case 3:
                    control >> G3;
                    clear(c, numint);
                    break;
                case 4:
                    control >> G4;
                    clear(c, numint);
                    break;
                case 5:
                    control >> G5;
                    clear(c, numint);
                    break;
                case 6:
                    control >> G6;
                    clear(c, numint);
                    break;
                case 7:
                    control >> G7;
                    clear(c, numint);
                    break;
                case 9:
                    control >> G9;
                    clear(c, numint);
                    break;
                case 17:
                    control >> G17;
                    clear(c, numint);
                    break;
                case 18:
                    control >> G18;
                    clear(c, numint);
                    break;
                case 19:
                    control >> G19;
                    clear(c, numint);
                    break;
                case 14:
                    control >> G14;
                    clear(c, numint);
                    break;
                case 8:
                    control >> G8;
                    clear(c, numint);
                    break;
                case 61:
                    control >> G61;
                    clear(c, numint);
                    break;
                case 60:
                    control >> G60;
                    clear(c, numint);
                    break;
                case 10:
                    ++G10;
                    clear(c, numint);
                    break;
                case 54:
                    ++G54;
                    clear(c, numint);
                    break;
                case 11:
                    ++G11;
                    clear(c, numint);
                    break;
                case 15:
                    ++G15;
                    clear(c, numint);
                    break;
                case 16:
                    ++G16;
                    clear(c, numint);
                    break;
                case 12:
                    control >> G12_r;
                    G12 = 1;
                    clear(c, numint);
                    break;
                case 13:
                    control >> G13_L >> G13_a;
                    clear(c, numint);
                    break;
                case 20:
                    control >> G20;
                    clear(c, numint);
                    break;
                case 21:
                    control >> G21;
                    clear(c, numint);
                    break;
                case 22:
                    control >> G22;
                    clear(c, numint);
                    break;
                case 23:
                    control >> G23;
                    clear(c, numint);
                    break;
                case 24:
                    control >> G24;
                    clear(c, numint);
                    break;
                case 25:
                    control >> G25;
                    clear(c, numint);
                    break;
                case 26:
                    control >> G26;
                    clear(c, numint);
                    break;
                case 29:
                    control >> G29;
                    clear(c, numint);
                    break;
                case 28:
                    control >> G28;
                    clear(c, numint);
                    break;
                case 27:
                    control >> G27;
                    clear(c, numint);
                    break;
                case 30:
                    control >> G30;
                    clear(c, numint);
                    break;
                case 31:
                    control >> G31;
                    clear(c, numint);
                    break;
                case 41:
                    control >> G41;
                    clear(c, numint);
                    break;
                case 42:
                    control >> G42;
                    clear(c, numint);
                    break;
                case 45:
                    control >> G45;
                    clear(c, numint);
                    break;
                case 46:
                    control >> G46;
                    clear(c, numint);
                    break;
                case 48:
                    control >> G48;
                    clear(c, numint);
                    break;
                case 47:
                    control >> G47;
                    clear(c, numint);
                    break;
                case 44:
                    control >> G44;
                    clear(c, numint);
                    break;
                case 43:
                    control >> G43;
                    clear(c, numint);
                    break;
                case 40:
                    control >> G40;
                    clear(c, numint);
                    break;
                case 50:
                    control >> G50;
                    clear(c, numint);
                    break;
                case 51:
                    control >> G51;
                    clear(c, numint);
                    break;
                case 52:
                    control >> G52;
                    clear(c, numint);
                    break;
                case 55:
                    control >> G55;
                    clear(c, numint);
                    break;
                case 57:
                    control >> G57;
                    clear(c, numint);
                    break;
                case 58:
                    control >> G58;
                    clear(c, numint);
                    break;
                case 56:
                    control >> G56_a >> G56_z;
                    G56 = 1;
                    clear(c, numint);
                    break;
                case 53:
                    control >> G53;
                    clear(c, numint);
                    break;
                case 505:
                    control >> G505;
                    clear(c, numint);
                    break;
                case 510:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 511:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 512:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 520:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 521:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 522:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 530:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 540:
                    control >> G540;
                    clear(c, numint);
                    break;
                case 541:
                    control >> G541;
                    clear(c, numint);
                    break;
                }
                break;

            case 'H':
                control >> numint;
                switch(numint)
                {
                case 1:
                    control >> H1;
                    clear(c, numint);
                    break;
                case 2:
                    control >> H2;
                    clear(c, numint);
                    break;
                case 3:
                    control >> H3;
                    clear(c, numint);
                    break;
                case 4:
                    control >> H4_beta1 >> H4_beta2;
                    H4 = 1;
                    clear(c, numint);
                    break;
                case 9:
                    control >> H9;
                    clear(c, numint);
                    break;
                case 10:
                    control >> H10;
                    clear(c, numint);
                    break;
                case 15:
                    control >> H15;
                    clear(c, numint);
                    break;
                case 50:
                    control >> H50_1 >> H50_2;
                    clear(c, numint);
                    break;
                case 51:
                    control >> H51;
                    clear(c, numint);
                    break;
                case 52:
                    control >> H52;
                    clear(c, numint);
                    break;
                case 53:
                    control >> H53;
                    clear(c, numint);
                    break;
                case 54:
                    control >> H54;
                    clear(c, numint);
                    break;
                case 55:
                    control >> H55;
                    clear(c, numint);
                    break;
                case 56:
                    control >> H56;
                    clear(c, numint);
                    break;
                case 57:
                    control >> H57_1 >> H57_2 >> H57_3 >> H57_4;
                    clear(c, numint);
                    break;
                case 58:
                    control >> H58_1 >> H58_2 >> H58_3 >> H58_4;
                    clear(c, numint);
                    break;
                case 61:
                    control >> H61_T;
                    H61 = 1;
                    clear(c, numint);
                    break;
                case 62:
                    control >> H62_T;
                    H62 = 1;
                    clear(c, numint);
                    break;
                case 63:
                    control >> H63_T;
                    H63 = 1;
                    clear(c, numint);
                    break;
                case 64:
                    control >> H64_T;
                    H64 = 1;
                    clear(c, numint);
                    break;
                case 65:
                    control >> H65_T;
                    H65 = 1;
                    clear(c, numint);
                    break;
                case 66:
                    control >> H66_T;
                    H66 = 1;
                    clear(c, numint);
                    break;
                }
                break;

            case 'I':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> I10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> I11;
                    clear(c, numint);
                    break;
                case 12:
                    control >> I12;
                    clear(c, numint);
                    break;
                case 13:
                    control >> I13;
                    clear(c, numint);
                    break;
                case 16:
                    control >> I16_1 >> I16_2 >> I16_3 >> I16_4;
                    clear(c, numint);
                    break;
                case 21:
                    control >> I21;
                    clear(c, numint);
                    break;
                case 30:
                    control >> I30;
                    clear(c, numint);
                    break;
                case 31:
                    control >> I31;
                    clear(c, numint);
                    break;
                case 32:
                    control >> I32;
                    clear(c, numint);
                    break;
                case 33:
                    control >> I33;
                    clear(c, numint);
                    break;
                case 34:
                    control >> I34;
                    clear(c, numint);
                    break;
                case 35:
                    control >> I35;
                    clear(c, numint);
                    break;
                case 40:
                    control >> I40;
                    clear(c, numint);
                    break;
                case 41:
                    control >> I41;
                    clear(c, numint);
                    break;
                case 45:
                    control >> I45;
                    clear(c, numint);
                    break;
                case 44:
                    control >> I44;
                    clear(c, numint);
                    break;
                case 50:
                    control >> I50;
                    clear(c, numint);
                    break;
                case 55:
                    control >> I55;
                    clear(c, numint);
                    break;
                case 56:
                    control >> I56;
                    clear(c, numint);
                    break;
                case 58:
                    control >> I58_1 >> I58_2;
                    clear(c, numint);
                    break;
                case 230:
                    control >> I230;
                    clear(c, numint);
                    break;
                case 231:
                    control >> I231;
                    clear(c, numint);
                    break;
                case 232:
                    control >> I232;
                    clear(c, numint);
                    break;
                case 233:
                    control >> I233;
                    clear(c, numint);
                    break;
                case 240:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 241:
                    control >> I241;
                    clear(c, numint);
                    break;
                case 242:
                    control >> I242;
                    clear(c, numint);
                    break;
                case 243:
                    control >> I243;
                    clear(c, numint);
                    break;
                case 244:
                    control >> I244_xs >> I244_xe >> I244_ys >> I244_ye;
                    I244 = 1;
                    clear(c, numint);
                    break;
                case 245:
                    control >> I245;
                    clear(c, numint);
                    break;
                case 246:
                    control >> I246;
                    clear(c, numint);
                    break;
                }
                break;

            case 'L':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> L10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> L11;
                    clear(c, numint);
                    break;
                case 21:
                    ++L21;
                    control.ignore(1000, '\n');
                    clear(c, numint);
                    break;
                case 22:
                    ++L22;
                    control.ignore(1000, '\n');
                    clear(c, numint);
                    break;
                case 23:
                    ++L23;
                    control.ignore(1000, '\n');
                    clear(c, numint);
                    break;
                case 31:
                    control >> L31;
                    clear(c, numint);
                    break;
                case 32:
                    control >> L32;
                    clear(c, numint);
                    break;
                case 33:
                    control >> L33;
                    clear(c, numint);
                    break;
                case 34:
                    control >> L34;
                    clear(c, numint);
                    break;
                case 41:
                    control >> L41_u >> L41_dir;
                    L41 = 1;
                    clear(c, numint);
                    break;
                case 51:
                    control >> L51;
                    clear(c, numint);
                    break;
                case 52:
                    control >> L52;
                    clear(c, numint);
                    break;
                case 53:
                    control >> L53;
                    clear(c, numint);
                    break;
                case 61:
                    control >> L61;
                    clear(c, numint);
                    break;
                case 62:
                    control >> L62;
                    clear(c, numint);
                    break;
                }
                break;

            case 'M':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> M10;
                    clear(c, numint);
                    break;
                case 40:
                    control >> M40;
                    clear(c, numint);
                    break;
                case 41:
                    control >> M41;
                    clear(c, numint);
                    break;
                }
                break;

            case 'N':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> N10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> N11;
                    clear(c, numint);
                    break;
                case 12:
                    control >> N12;
                    clear(c, numint);
                    break;
                case 13:
                    control >> N13;
                    clear(c, numint);
                    break;
                case 14:
                    control >> N14;
                    clear(c, numint);
                    break;
                case 15:
                    control >> N15;
                    clear(c, numint);
                    break;
                case 16:
                    control >> N16;
                    clear(c, numint);
                    break;
                case 17:
                    control >> N17;
                    clear(c, numint);
                    break;
                case 18:
                    control >> N18;
                    clear(c, numint);
                    break;
                case 19:
                    control >> N19;
                    clear(c, numint);
                    break;
                case 20:
                    control >> N20;
                    clear(c, numint);
                    break;
                case 21:
                    control >> N21;
                    clear(c, numint);
                    break;
                case 27:
                    control >> N27;
                    clear(c, numint);
                    break;
                case 28:
                    control >> N28;
                    clear(c, numint);
                    break;
                case 22:
                    control >> N22;
                    clear(c, numint);
                    break;
                case 23:
                    control >> N23;
                    clear(c, numint);
                    break;
                case 24:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 25:
                    control >> N25;
                    clear(c, numint);
                    break;
                case 26:
                    control >> N26;
                    clear(c, numint);
                    break;
                case 40:
                    control >> N40;
                    clear(c, numint);
                    break;
                case 41:
                    control >> N41;
                    clear(c, numint);
                    break;
                case 43:
                    control >> N43;
                    clear(c, numint);
                    break;
                case 44:
                    control >> N44;
                    clear(c, numint);
                    break;
                case 45:
                    control >> N45;
                    clear(c, numint);
                    break;
                case 46:
                    control >> N46;
                    clear(c, numint);
                    break;
                case 47:
                    control >> N47;
                    clear(c, numint);
                    break;
                case 48:
                    control >> N48;
                    clear(c, numint);
                    break;
                case 49:
                    control >> N49;
                    clear(c, numint);
                    break;
                case 50:
                    control >> N50;
                    clear(c, numint);
                    break;
                case 51:  // retired: the FNPF time step rule is N 48 (N 51 2 -> N 48 2; N 51 3: theta-Robin with N 48 1)
                    retired_key(control, p, c, numint);
                    if(p->mpirank == 0)
                        cout << "ctrl.txt: the FNPF time step rule N 51 is N 48 now: N 48 2 for N 51 2, N 48 1 (default) for N 51 0 and, with A 310 5, for N 51 3" << endl;
                    clear(c, numint);
                    break;
                case 59:
                    control >> N59;
                    clear(c, numint);
                    break;
                case 63:
                    control >> N63;
                    clear(c, numint);
                    break;
                case 64:
                    control >> N64;
                    clear(c, numint);
                    break;
                case 65:
                    control >> N65;
                    clear(c, numint);
                    break;
                case 66:
                    control >> N66;
                    clear(c, numint);
                    break;
                case 67:
                    control >> N67;
                    clear(c, numint);
                    break;
                case 56:
                    control >> N56;
                    clear(c, numint);
                    break;
                case 52:
                    control >> N52;
                    clear(c, numint);
                    break;
                case 53:
                    control >> N53;
                    clear(c, numint);
                    break;
                case 54:
                    control >> N54;
                    clear(c, numint);
                    break;
                case 55:
                    control >> N55;
                    clear(c, numint);
                    break;
                case 57:
                    control >> N57;
                    clear(c, numint);
                    break;
                case 58:
                    control >> N58;
                    clear(c, numint);
                    break;
                case 60:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 61:
                    control >> N61;
                    clear(c, numint);
                    break;
                }
                break;

            case 'P':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> P10;
                    clear(c, numint);
                    break;
                case 11:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 12:
                    control >> P12;
                    clear(c, numint);
                    break;
                case 15:
                    control >> P15;
                    clear(c, numint);
                    break;
                case 16:
                    control >> P16;
                    clear(c, numint);
                    break;
                case 18:
                    control >> P18;
                    clear(c, numint);
                    break;
                case 19:
                    control >> P19;
                    clear(c, numint);
                    break;
                case 20:
                    control >> P20;
                    clear(c, numint);
                    break;
                case 21:
                    control >> P21;
                    clear(c, numint);
                    break;
                case 22:
                    control >> P22;
                    clear(c, numint);
                    break;
                case 23:
                    control >> P23;
                    clear(c, numint);
                    break;
                case 24:
                    control >> P24;
                    clear(c, numint);
                    break;
                case 25:
                    control >> P25;
                    clear(c, numint);
                    break;
                case 26:
                    control >> P26;
                    clear(c, numint);
                    break;
                case 27:
                    control >> P27;
                    clear(c, numint);
                    break;
                case 28:
                    control >> P28;
                    clear(c, numint);
                    break;
                case 29:
                    control >> P29;
                    clear(c, numint);
                    break;
                case 30:
                    control >> P30;
                    clear(c, numint);
                    break;
                case 34:
                    control >> P34;
                    clear(c, numint);
                    break;
                case 35:
                    ++P35;
                    clear(c, numint);
                    break;
                case 37:
                    control >> P37;
                    clear(c, numint);
                    break;
                case 38:
                    control >> P38;
                    clear(c, numint);
                    break;
                case 39:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 40:
                    control >> P40;
                    clear(c, numint);
                    break;
                case 41:
                    control >> P41;
                    clear(c, numint);
                    break;
                case 42:
                    control >> P42;
                    clear(c, numint);
                    break;
                case 43:
                    control >> P43_xs >> P43_xe >> P43_ys >> P43_ye;
                    p->XYin(P43_xs, P43_ys);
                    p->XYin(P43_xe, P43_ye);
                    P43 = 1;
                    clear(c, numint);
                    break;
                case 44:
                    control >> P44;
                    clear(c, numint);
                    break;
                case 45:
                    control >> P45;
                    clear(c, numint);
                    break;
                case 46:
                    control >> P46_is >> P46_ie;
                    P46 = 1;
                    clear(c, numint);
                    break;
                case 47:
                    control >> P47_ts >> P47_te;
                    P47 = 1;
                    clear(c, numint);
                    break;
                case 48:
                    control >> P48;
                    {
                        // P 48 N dt: also every dt seconds of simulated time (optional, on the same line)
                        std::string rest;
                        std::getline(control, rest);
                        std::istringstream is(rest);
                        double dt = 0.0;
                        if(is >> dt)
                            P48_dt = dt;
                    }
                    clear(c, numint);
                    break;
                case 49:
                    control >> P49;
                    clear(c, numint);
                    break;
                case 50:
                    ++P50;
                    clear(c, numint);
                    break;
                case 51:
                    ++P51;
                    clear(c, numint);
                    break;
                case 52:
                    ++P52;
                    clear(c, numint);
                    break;
                case 53:
                    control >> P53;
                    clear(c, numint);
                    break;
                case 54:
                    control >> P54;
                    clear(c, numint);
                    break;
                case 55:
                    control >> P55;
                    clear(c, numint);
                    break;
                case 56:
                    ++P56;
                    clear(c, numint);
                    break;
                case 57:
                    ++P57;
                    clear(c, numint);
                    break;
                case 58:
                    ++P58;
                    clear(c, numint);
                    break;
                case 59:
                    control >> P59;
                    clear(c, numint);
                    break;
                case 170:
                    control >> P170_1 >> P170_2 >> P170_3;
                    clear(c, numint);
                    break;
                case 171:
                    control >> P171_1 >> P171_2 >> P171_3 >> P171_4;
                    clear(c, numint);
                    break;
                case 61:
                    ++P61;
                    clear(c, numint);
                    break;
                case 62:
                    ++P62;
                    clear(c, numint);
                    break;
                case 63:
                    ++P63;
                    clear(c, numint);
                    break;
                case 64:
                    ++P64;
                    clear(c, numint);
                    break;
                case 65:
                    ++P65;
                    clear(c, numint);
                    break;
                case 66:
                    ++P66;
                    clear(c, numint);
                    break;
                case 67:
                    ++P67;
                    clear(c, numint);
                    break;
                case 68:
                    ++P68;
                    clear(c, numint);
                    break;
                case 69:
                    ++P69;
                    clear(c, numint);
                    break;
                case 71:
                    control >> P71;
                    clear(c, numint);
                    break;
                case 72:
                    control >> P72;
                    clear(c, numint);
                    break;
                case 73:
                    control >> P73;
                    clear(c, numint);
                    break;
                case 74:
                    control >> P74;
                    clear(c, numint);
                    break;
                case 75:
                    control >> P75;
                    clear(c, numint);
                    break;
                case 76:
                    control >> P76;
                    clear(c, numint);
                    break;
                case 77:
                    control >> P77;
                    clear(c, numint);
                    break;
                case 78:
                    control >> P78;
                    clear(c, numint);
                    break;
                case 79:
                    control >> P79;
                    clear(c, numint);
                    break;
                case 80:
                    control >> P80;
                    clear(c, numint);
                    break;
                case 81:
                    ++P81;
                    clear(c, numint);
                    break;
                case 82:
                    control >> P82;
                    clear(c, numint);
                    break;
                case 83:
                    ++P83;
                    clear(c, numint);
                    break;
                case 84:
                    ++P84;
                    clear(c, numint);
                    break;
                case 85:
                    ++P85;
                    clear(c, numint);
                    break;
                case 86:
                    control >> P86_Tw >> P86_Tp >> P86_cb >> P86_dt;
                    clear(c, numint);
                    break;
                case 87:
                    control >> P87_amax >> P87_beta >> P87_k;
                    clear(c, numint);
                    break;
                case 89:
                    control >> P89;
                    clear(c, numint);
                    break;
                case 90:
                    control >> P90_Sc >> P90_u0;
                    clear(c, numint);
                    break;
                case 88:
                    ++P88;
                    clear(c, numint);
                    break;
                case 91:
                    control >> P91;
                    clear(c, numint);
                    break;
                case 92:
                    control >> P92;
                    clear(c, numint);
                    break;
                case 99:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 101:
                    control >> P101_xm >> P101_ym >> P101_zs >> P101_ze >> P101_r1 >> P101_r2;
                    p->XYin(P101_xm, P101_ym);
                    P101 = 1;
                    clear(c, numint);
                    break;
                case 120:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 110:
                    control >> P110;
                    clear(c, numint);
                    break;
                case 111:
                    control >> P111;
                    clear(c, numint);
                    break;
                case 112:
                    control >> P112;
                    clear(c, numint);
                    break;
                case 113:
                    control >> P113;
                    clear(c, numint);
                    break;
                case 114:
                    control >> P114;
                    clear(c, numint);
                    break;
                case 115:
                    ++P115;
                    clear(c, numint);
                    break;
                case 121:
                    ++P121;
                    clear(c, numint);
                    break;
                case 122:
                    control >> P122;
                    clear(c, numint);
                    break;
                case 123:
                    ++P123;
                    clear(c, numint);
                    break;
                case 124:
                    ++P124;
                    clear(c, numint);
                    break;
                case 125:
                    ++P125;
                    clear(c, numint);
                    break;
                case 126:
                    control >> P126;
                    clear(c, numint);
                    break;
                case 131:
                    control >> P131;
                    clear(c, numint);
                    break;
                case 132:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 133:
                    ++P133;
                    clear(c, numint);
                    break;
                case 134:
                    ++P134;
                    clear(c, numint);
                    break;
                case 140:
                    ++P140;
                    clear(c, numint);
                    break;
                case 141:
                    control >> P141;
                    clear(c, numint);
                    break;
                case 144:
                    ++P144;
                    clear(c, numint);
                    break;
                case 145:
                    ++P145;
                    clear(c, numint);
                    break;
                case 146:
                    ++P146;
                    clear(c, numint);
                    break;
                case 147:
                    ++P147;
                    clear(c, numint);
                    break;
                case 148:
                    ++P148;
                    clear(c, numint);
                    break;
                case 160:
                    control >> P160_ts >> P160_dt;
                    P160 = 1;
                    clear(c, numint);
                    break;
                case 161:
                    control >> P161;
                    clear(c, numint);
                    break;
                case 162:
                    control >> P162_y >> P162_mo >> P162_d >> P162_h >> P162_mi;
                    P162 = 1;
                    clear(c, numint);
                    break;
                case 166:
                    control >> P166;
                    clear(c, numint);
                    break;
                case 167:
                    ++P167;
                    clear(c, numint);
                    break;
                case 168:
                    ++P168;
                    clear(c, numint);
                    break;
                case 151:
                    control >> P151;
                    clear(c, numint);
                    break;
                case 152:
                    control >> P152;
                    clear(c, numint);
                    break;
                case 180:
                    control >> P180;
                    clear(c, numint);
                    break;
                case 181:
                    control >> P181;
                    clear(c, numint);
                    break;
                case 182:
                    control >> P182;
                    clear(c, numint);
                    break;
                case 183:
                    control >> P183;
                    clear(c, numint);
                    break;
                case 184:
                    ++P184;
                    clear(c, numint);
                    break;
                case 185:
                    ++P185;
                    clear(c, numint);
                    break;
                case 186:
                    ++P186;
                    clear(c, numint);
                    break;
                case 187:
                    control >> P187;
                    clear(c, numint);
                    break;
                case 188:
                    control >> P188_D >> P188_ts >> P188_T;
                    clear(c, numint);
                    break;
                case 189:
                    control >> P189_U >> P189_dir;
                    clear(c, numint);
                    break;
                case 190:
                    control >> P190;
                    clear(c, numint);
                    break;
                case 191:
                    control >> P191;
                    clear(c, numint);
                    break;
                case 192:
                    control >> P192;
                    clear(c, numint);
                    break;
                case 194:
                    ++P194;
                    clear(c, numint);
                    break;
                case 195:
                    ++P195;
                    clear(c, numint);
                    break;
                case 196:
                    control >> P196;
                    clear(c, numint);
                    break;
                case 197:
                    control >> P197_d >> P197_rho >> P197_aamp >> P197_kt >> P197_gE >> P197_nr;
                    clear(c, numint);
                    break;
                case 198:
                    ++P198;
                    clear(c, numint);
                    break;
                case 193:
                    ++P193;
                    clear(c, numint);
                    break;
                case 199:
                    control >> P199_dt >> P199_Tw >> P199_m;
                    clear(c, numint);
                    break;
                case 230:
                    ++P230;
                    clear(c, numint);
                    break;
                case 240:
                    ++P240;
                    clear(c, numint);
                    break;
                case 250:
                    control >> P250;
                    clear(c, numint);
                    break;
                case 310:
                    control >> P310;
                    clear(c, numint);
                    break;
                case 311:
                    control >> P311;
                    clear(c, numint);
                    break;
                case 312:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 351:
                    ++P351;
                    clear(c, numint);
                    break;
                case 352:
                    ++P352;
                    clear(c, numint);
                    break;
                }
                break;

            case 'Q':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> Q10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> Q11;
                    clear(c, numint);
                    break;
                case 12:
                    control >> Q12;
                    clear(c, numint);
                    break;
                case 13:
                    control >> Q13;
                    clear(c, numint);
                    break;
                case 14:
                    control >> Q14;
                    clear(c, numint);
                    break;
                case 15:
                    control >> Q15;
                    clear(c, numint);
                    break;
                case 16:
                    control >> Q16;
                    clear(c, numint);
                    break;
                case 17:
                    control >> Q17;
                    clear(c, numint);
                    break;
                case 18:
                    control >> Q18;
                    clear(c, numint);
                    break;
                case 19:
                    control >> Q19;
                    clear(c, numint);
                    break;
                case 20:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 22:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 23:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 24:
                    control >> Q24;
                    clear(c, numint);
                    break;
                case 25:
                    control >> Q25;
                    clear(c, numint);
                    break;
                case 26:
                    control >> Q26;
                    clear(c, numint);
                    break;
                case 27:
                    control >> Q27;
                    clear(c, numint);
                    break;
                case 28:
                    control >> Q28;
                    clear(c, numint);
                    break;
                case 29:
                    control >> Q29;
                    clear(c, numint);
                    break;
                case 30:
                    control >> Q30;
                    clear(c, numint);
                    break;
                case 32:
                    control >> Q32;
                    clear(c, numint);
                    break;
                case 33:
                    control >> Q33;
                    clear(c, numint);
                    break;
                case 34:
                    control >> Q34;
                    clear(c, numint);
                    break;
                case 35:
                    control >> Q35;
                    clear(c, numint);
                    break;
                case 36:
                    control >> Q36;
                    clear(c, numint);
                    break;
                case 37:
                    control >> Q37;
                    clear(c, numint);
                    break;
                case 38:
                    control >> Q38;
                    clear(c, numint);
                    break;
                case 41:
                    control >> Q41;
                    clear(c, numint);
                    break;
                case 43:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 44:
                    control >> Q44;
                    clear(c, numint);
                    break;
                case 45:
                    control >> Q45;
                    clear(c, numint);
                    break;
                case 52:
                    control >> Q52;
                    clear(c, numint);
                    break;
                case 57:
                    control >> Q57;
                    clear(c, numint);
                    break;
                case 58:
                    control >> Q58;
                    clear(c, numint);
                    break;
                case 59:
                    control >> Q59;
                    clear(c, numint);
                    break;
                case 60:
                    control >> Q60;
                    clear(c, numint);
                    break;
                case 62:
                    control >> Q62;
                    clear(c, numint);
                    break;
                case 63:
                    control >> Q63;
                    clear(c, numint);
                    break;
                case 64:
                    control >> Q64;
                    clear(c, numint);
                    break;
                case 65:
                    control >> Q65;
                    clear(c, numint);
                    break;
                case 66:
                    control >> Q66;
                    clear(c, numint);
                    break;
                case 67:
                    control >> Q67;
                    clear(c, numint);
                    break;
                case 68:
                    control >> Q68;
                    clear(c, numint);
                    break;
                case 69:
                    control >> Q69;
                    clear(c, numint);
                    break;
                case 76:
                    control >> Q76;
                    clear(c, numint);
                    break;
                case 77:
                    control >> Q77;
                    clear(c, numint);
                    break;
                case 78:
                    control >> Q78;
                    clear(c, numint);
                    break;
                case 79:
                    control >> Q79;
                    clear(c, numint);
                    break;
                case 85:
                    control >> Q85_xs >> Q85_xe >> Q85_ys >> Q85_ye >> Q85_zs >> Q85_ze;
                    Q85 = 1;
                    clear(c, numint);
                    break;
                case 86:
                    control >> Q86;
                    clear(c, numint);
                    break;
                case 87:
                    control >> Q87;
                    clear(c, numint);
                    break;
                case 88:
                    control >> Q88;
                    clear(c, numint);
                    break;
                case 89:
                    control >> Q89;
                    clear(c, numint);
                    break;
                case 90:
                    control >> Q90;
                    clear(c, numint);
                    break;
                case 91:
                    control >> Q91;
                    clear(c, numint);
                    break;
                case 75:
                    control >> Q75;
                    clear(c, numint);
                    break;
                case 74:
                    control >> Q74;
                    clear(c, numint);
                    break;
                case 72:
                    control >> Q72;
                    clear(c, numint);
                    break;
                case 70:
                    control >> Q70;
                    clear(c, numint);
                    break;
                case 56:
                    control >> Q56;
                    clear(c, numint);
                    break;
                case 55:
                    control >> Q55;
                    clear(c, numint);
                    break;
                case 54:
                    control >> Q54;
                    clear(c, numint);
                    break;
                case 53:
                    control >> Q53;
                    clear(c, numint);
                    break;
                case 50:
                    control >> Q50;
                    clear(c, numint);
                    break;
                case 51:
                    control >> Q51;
                    clear(c, numint);
                    break;
                case 61:
                    ++Q61;
                    clear(c, numint);
                    break;
                case 73:
                    ++Q73;
                    clear(c, numint);
                    break;
                case 101:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 102:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 110:
                    ++Q110;
                    clear(c, numint);
                    break;
                case 111:
                    ++Q111;
                    clear(c, numint);
                    break;
                case 120:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 121:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 122:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 180:
                    control >> Q180;
                    clear(c, numint);
                    break;
                case 181:
                    control >> Q181;
                    clear(c, numint);
                    break;
                case 182:
                    control >> Q182;
                    clear(c, numint);
                    break;
                case 183:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 200:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 201:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 202:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                }
                break;

            case 'R':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> R10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> R11;
                    clear(c, numint);
                    break;
                case 12:
                    control >> R12;
                    clear(c, numint);
                    break;
                case 20:
                    control >> R20;
                    clear(c, numint);
                    break;
                case 30:
                    control >> R30;
                    clear(c, numint);
                    break;
                case 31:
                    control >> R31;
                    clear(c, numint);
                    break;
                case 32:
                    control >> R32_Ks >> R32_psi >> R32_dth;
                    clear(c, numint);
                    break;
                case 33:
                    control >> R33;
                    clear(c, numint);
                    break;
                case 34:
                    control >> R34;
                    clear(c, numint);
                    break;
                case 35:
                    control >> R35;
                    clear(c, numint);
                    break;
                case 40:
                    ++R40;
                    clear(c, numint);
                    break;
                case 41:
                    ++R41;
                    clear(c, numint);
                    break;
                case 50:
                    control >> R50;
                    clear(c, numint);
                    break;
                case 90:
                    control >> R90;
                    clear(c, numint);
                    break;
                case 100:
                    control >> R100;
                    clear(c, numint);
                    break;
                case 101:
                    control >> R101;
                    clear(c, numint);
                    break;
                case 102:
                    control >> R102;
                    clear(c, numint);
                    break;
                case 103:
                    control >> R103;
                    clear(c, numint);
                    break;
                case 104:
                    control >> R104;
                    clear(c, numint);
                    break;
                case 105:
                    control >> R105;
                    clear(c, numint);
                    break;
                case 106:
                    control >> R106;
                    clear(c, numint);
                    break;
                case 107:
                    control >> R107;
                    clear(c, numint);
                    break;
                case 108:
                    control >> R108;
                    clear(c, numint);
                    break;
                case 109:
                    control >> R109;
                    clear(c, numint);
                    break;
                case 110:
                    control >> R110;
                    clear(c, numint);
                    break;
                }
                break;

            case 'S':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> S10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> S11;
                    clear(c, numint);
                    break;
                case 12:
                    control >> S12;
                    clear(c, numint);
                    break;
                case 13:
                    control >> S13;
                    clear(c, numint);
                    break;
                case 14:
                    control >> S14;
                    clear(c, numint);
                    break;
                case 15:
                    control >> S15;
                    clear(c, numint);
                    break;
                case 16:
                    control >> S16;
                    clear(c, numint);
                    break;
                case 17:
                    control >> S17;
                    clear(c, numint);
                    break;
                case 18:
                    control >> S18;
                    clear(c, numint);
                    break;
                case 19:
                    control >> S19;
                    clear(c, numint);
                    break;
                case 20:
                    control >> S20;
                    clear(c, numint);
                    break;
                case 21:
                    control >> S21;
                    clear(c, numint);
                    break;
                case 22:
                    control >> S22;
                    clear(c, numint);
                    break;
                case 23:
                    control >> S23;
                    clear(c, numint);
                    break;
                case 24:
                    control >> S24;
                    clear(c, numint);
                    break;
                case 25:
                    control >> S25;
                    clear(c, numint);
                    break;
                case 26:
                    control >> S26_a >> S26_b;
                    clear(c, numint);
                    break;
                case 27:
                    control >> S27;
                    clear(c, numint);
                    break;
                case 28:
                    control >> S28;
                    clear(c, numint);
                    break;
                case 29:
                    control >> S29_ts >> S29_te >> S29_dts >> S29_dte;
                    S29 = 1;
                    clear(c, numint);
                    break;
                case 30:
                    control >> S30;
                    clear(c, numint);
                    break;
                case 31:
                    control >> S31;
                    clear(c, numint);
                    break;
                case 32:
                    control >> S32;
                    clear(c, numint);
                    break;
                case 33:
                    control >> S33;
                    clear(c, numint);
                    break;
                case 34:
                    control >> S34;
                    clear(c, numint);
                    break;
                case 35:
                    control >> S35;
                    clear(c, numint);
                    break;
                case 36:
                    control >> S36;
                    clear(c, numint);
                    break;
                case 37:
                    control >> S37;
                    clear(c, numint);
                    break;
                case 38:
                    control >> S38;
                    clear(c, numint);
                    break;
                case 39:
                    control >> S39;
                    clear(c, numint);
                    break;
                case 40:
                    control >> S40;
                    clear(c, numint);
                    break;
                case 41:
                    control >> S41;
                    clear(c, numint);
                    break;
                case 42:
                    control >> S42;
                    clear(c, numint);
                    break;
                case 43:
                    control >> S43;
                    clear(c, numint);
                    break;
                case 44:
                    control >> S44;
                    clear(c, numint);
                    break;
                case 45:
                    control >> S45;
                    clear(c, numint);
                    break;
                case 46:
                    control >> S46;
                    clear(c, numint);
                    break;
                case 47:
                    control >> S47;
                    clear(c, numint);
                    break;
                case 48:
                    control >> S48;
                    clear(c, numint);
                    break;
                case 49:
                    control >> S49;
                    clear(c, numint);
                    break;
                case 50:
                    control >> S50;
                    clear(c, numint);
                    break;
                case 51:
                    ++S51;
                    clear(c, numint);
                    break;
                case 52:
                    control >> S52;
                    clear(c, numint);
                    break;
                case 53:
                    control >> S53;
                    clear(c, numint);
                    break;
                case 54:
                    control >> S54;
                    clear(c, numint);
                    break;
                case 55:
                    control >> S55;
                    clear(c, numint);
                    break;
                case 56:
                    control >> S56;
                    clear(c, numint);
                    break;
                case 57:
                    control >> S57;
                    clear(c, numint);
                    break;
                case 58:
                    control >> S58;
                    clear(c, numint);
                    break;
                case 59:
                    control >> S59 >> S59_phi;
                    clear(c, numint);
                    break;
                case 60:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 61:
                    control >> S61;
                    clear(c, numint);
                    break;
                case 62:
                    control >> S62;
                    clear(c, numint);
                    break;
                case 63:
                    control >> S63;
                    clear(c, numint);
                    break;
                case 70:
                    control >> S70;
                    clear(c, numint);
                    break;
                case 66:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 69:
                    control >> S69;
                    clear(c, numint);
                    break;
                case 68:
                    control >> S68;
                    clear(c, numint);
                    break;
                case 71:
                    control >> S71;
                    clear(c, numint);
                    break;
                case 72:
                    control >> S72;
                    clear(c, numint);
                    break;
                case 73:
                    ++S73;
                    clear(c, numint);
                    break;
                case 74:
                    ++S74;
                    clear(c, numint);
                    break;
                case 76:
                    ++S76;
                    clear(c, numint);
                    break;
                case 75:
                    ++S75;
                    clear(c, numint);
                    break;
                case 77:
                    control >> S77_xs >> S77_xe;
                    S77 = 1;
                    clear(c, numint);
                    break;
                case 78:
                    control >> S78;
                    clear(c, numint);
                    break;
                case 79:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 80:
                    control >> S80;
                    clear(c, numint);
                    break;
                case 81:
                    control >> S81;
                    clear(c, numint);
                    break;
                case 82:
                    control >> S82;
                    clear(c, numint);
                    break;
                case 83:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 84:
                    control >> S84;
                    clear(c, numint);
                    break;
                case 85:
                    control >> S85;
                    clear(c, numint);
                    break;
                case 86:
                    control >> S86;
                    clear(c, numint);
                    break;
                case 87:
                    control >> S87;
                    clear(c, numint);
                    break;
                case 88:
                    control >> S88;
                    clear(c, numint);
                    break;
                case 89:
                    control >> S89;
                    clear(c, numint);
                    break;
                case 95:
                    control >> S95;
                    clear(c, numint);
                    break;
                case 96:
                    control >> S96;
                    clear(c, numint);
                    break;
                case 97:
                    control >> S97;
                    clear(c, numint);
                    break;
                case 98:
                    control >> S98;
                    clear(c, numint);
                    break;
                case 64:
                    control >> S64;
                    clear(c, numint);
                    break;
                case 65:
                    control >> S65;
                    clear(c, numint);
                    break;
                case 67:
                    control >> S67;
                    clear(c, numint);
                    break;
                case 90:
                    control >> S90;
                    clear(c, numint);
                    break;
                case 91:
                    control >> S91;
                    clear(c, numint);
                    break;
                case 92:
                    control >> S92;
                    clear(c, numint);
                    break;
                case 93:
                    control >> S93;
                    clear(c, numint);
                    break;
                case 94:
                    control >> S94;
                    clear(c, numint);
                    break;
                case 100:
                    control >> S100;
                    clear(c, numint);
                    break;
                case 101:
                    control >> S101;
                    clear(c, numint);
                    break;
                case 102:
                    control >> S102;
                    clear(c, numint);
                    break;
                case 103:
                    control >> S103;
                    clear(c, numint);
                    break;
                case 104:
                    control >> S104;
                    clear(c, numint);
                    break;
                case 105:
                    control >> S105;
                    clear(c, numint);
                    break;
                case 110:
                    control >> S110;
                    clear(c, numint);
                    break;
                case 111:
                    control >> S111;
                    clear(c, numint);
                    break;
                case 112:
                    control >> S112;
                    clear(c, numint);
                    break;
                case 113:
                    control >> S113;
                    clear(c, numint);
                    break;
                case 114:
                    control >> S114;
                    clear(c, numint);
                    break;
                case 115:
                    control >> S115;
                    clear(c, numint);
                    break;
                case 116:
                    control >> S116;
                    clear(c, numint);
                    break;
                case 117:
                    control >> S117;
                    clear(c, numint);
                    break;
                case 118:
                    control >> S118;
                    clear(c, numint);
                    break;
                case 119:
                    control >> S119;
                    clear(c, numint);
                    break;
                case 120:
                    control >> S120;
                    clear(c, numint);
                    break;
                case 121:
                    control >> S121;
                    clear(c, numint);
                    break;
                case 122:
                    control >> S122;
                    clear(c, numint);
                    break;
                case 123:
                    control >> S123;
                    clear(c, numint);
                    break;
                case 124:
                    control >> S124;
                    clear(c, numint);
                    break;
                case 125:
                    control >> S125;
                    clear(c, numint);
                    break;
                case 126:
                    control >> S126;
                    clear(c, numint);
                    break;
                case 127:
                    control >> S127;
                    clear(c, numint);
                    break;
                case 128:
                    control >> S128;
                    clear(c, numint);
                    break;
                case 129:
                    control >> S129;
                    clear(c, numint);
                    break;
                case 130:
                    control >> S130;
                    clear(c, numint);
                    break;
                case 131:
                    control >> S131;
                    clear(c, numint);
                    break;
                case 132:
                    control >> S132;
                    clear(c, numint);
                    break;
                case 133:
                    control >> S133;
                    clear(c, numint);
                    break;
                case 134:
                    control >> S134;
                    clear(c, numint);
                    break;
                case 145:
                    control >> S145;
                    clear(c, numint);
                    break;
                case 146:
                    control >> S146;
                    clear(c, numint);
                    break;
                case 135:
                    control >> S135;
                    clear(c, numint);
                    break;
                case 136:
                    control >> S136;
                    clear(c, numint);
                    break;
                case 137:
                    control >> S137;
                    clear(c, numint);
                    break;
                case 138:
                    control >> S138;
                    clear(c, numint);
                    break;
                case 139:
                    control >> S139;
                    clear(c, numint);
                    break;
                case 142:
                    control >> S142;
                    clear(c, numint);
                    break;
                case 143:
                    control >> S143;
                    clear(c, numint);
                    break;
                case 144:
                    control >> S144;
                    clear(c, numint);
                    break;
                case 140:
                    control >> S140;
                    clear(c, numint);
                    break;
                case 141:
                    control >> S141;
                    clear(c, numint);
                    break;
                case 150:
                    control >> S150;
                    clear(c, numint);
                    break;
                case 151:
                    control >> S151;
                    clear(c, numint);
                    break;
                case 152:
                    control >> S152;
                    clear(c, numint);
                    break;
                case 153:
                    control >> S153;
                    clear(c, numint);
                    break;
                case 154:
                    control >> S154;
                    clear(c, numint);
                    break;
                case 155:
                    control >> S155;
                    clear(c, numint);
                    break;
                case 156:
                    control >> S156;
                    clear(c, numint);
                    break;
                case 157:
                    control >> S157;
                    clear(c, numint);
                    break;
                case 158:
                    control >> S158;
                    clear(c, numint);
                    break;
                case 159:
                    control >> S159;
                    clear(c, numint);
                    break;
                case 200:
                    control >> S200;
                    clear(c, numint);
                    break;
                case 201:
                    control >> S201;
                    clear(c, numint);
                    break;
                case 202:
                    control >> S202_hh >> S202_vh;
                    clear(c, numint);
                    break;
                case 203:
                    control >> S203_O >> S203_L;
                    clear(c, numint);
                    break;
                case 204:
                    control >> S204_x >> S204_y >> S204_z;
                    clear(c, numint);
                    break;
                case 205:
                    control >> S205;
                    clear(c, numint);
                    break;
                case 206:
                    control >> S206;
                    clear(c, numint);
                    break;
                case 207:
                    control >> S207;
                    clear(c, numint);
                    break;
                case 208:
                    control >> S208;
                    clear(c, numint);
                    break;
                case 209:
                    control >> S209;
                    clear(c, numint);
                    break;
                case 210:
                    control >> S210;
                    clear(c, numint);
                    break;
                case 211:
                    control >> S211;
                    clear(c, numint);
                    break;
                case 212:
                    control >> S212;
                    clear(c, numint);
                    break;
                case 213:
                    control >> S213;
                    clear(c, numint);
                    break;
                case 214:
                    control >> S214_n >> S214_tol;
                    clear(c, numint);
                    break;
                case 215:
                    control >> S215;
                    clear(c, numint);
                    break;
                case 216:
                    ++S216;
                    clear(c, numint);
                    break;
                case 217:
                    control >> S217_p0 >> S217_L >> S217_T;
                    S217 = 1;
                    clear(c, numint);
                    break;
                }
                break;

            case 'T':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> T10;
                    clear(c, numint);
                    break;
                case 12:
                    control >> T12;
                    clear(c, numint);
                    break;
                case 21:
                    control >> T21;
                    clear(c, numint);
                    break;
                case 23:
                    control >> T23;
                    clear(c, numint);
                    break;
                case 31:
                    control >> T31;
                    clear(c, numint);
                    break;
                case 33:
                    control >> T33;
                    clear(c, numint);
                    break;
                case 34:
                    control >> T34;
                    clear(c, numint);
                    break;
                case 36:
                    control >> T36;
                    clear(c, numint);
                    break;
                case 37:
                    control >> T37;
                    clear(c, numint);
                    break;
                case 38:
                    control >> T38;
                    clear(c, numint);
                    break;
                case 39:
                    control >> T39;
                    clear(c, numint);
                    break;
                case 41:
                    control >> T41;
                    clear(c, numint);
                    break;
                case 42:
                    control >> T42;
                    clear(c, numint);
                    break;
                case 43:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 44:
                    control >> T44;
                    clear(c, numint);
                    break;
                case 45:
                    control >> T45;
                    clear(c, numint);
                    break;
                case 46:
                    control >> T46_I >> T46_L;
                    clear(c, numint);
                    break;
                }
                break;

            case 'W':
                control >> numint;
                switch(numint)
                {
                case 1:
                    control >> W1;
                    clear(c, numint);
                    break;
                case 2:
                    control >> W2;
                    clear(c, numint);
                    break;
                case 3:
                    control >> W3;
                    clear(c, numint);
                    break;
                case 4:
                    control >> W4;
                    clear(c, numint);
                    break;
                case 5:
                    control >> W5;
                    clear(c, numint);
                    break;
                case 6:
                    control >> W6;
                    clear(c, numint);
                    break;
                case 7:
                    control >> W7;
                    clear(c, numint);
                    break;
                case 10:
                    control >> W10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> W11_u >> W11_v >> W11_w;
                    W11 = 1;
                    clear(c, numint);
                    break;
                case 12:
                    control >> W12_u >> W12_v >> W12_w;
                    W12 = 1;
                    clear(c, numint);
                    break;
                case 13:
                    control >> W13_u >> W13_v >> W13_w;
                    W13 = 1;
                    clear(c, numint);
                    break;
                case 14:
                    control >> W14_u >> W14_v >> W14_w;
                    W14 = 1;
                    clear(c, numint);
                    break;
                case 15:
                    control >> W15_u >> W15_v >> W15_w;
                    W15 = 1;
                    clear(c, numint);
                    break;
                case 16:
                    control >> W16_u >> W16_v >> W16_w;
                    W16 = 1;
                    clear(c, numint);
                    break;
                case 20:
                    control >> W20;
                    clear(c, numint);
                    break;
                case 21:
                    control >> W21;
                    clear(c, numint);
                    break;
                case 22:
                    control >> W22;
                    clear(c, numint);
                    break;
                case 29:
                    control >> W29_x >> W29_y >> W29_z;
                    clear(c, numint);
                    break;
                case 30:
                    control >> W30;
                    clear(c, numint);
                    break;
                case 31:
                    control >> W31;
                    clear(c, numint);
                    break;
                case 32:
                    control >> W32;
                    clear(c, numint);
                    break;
                case 33:
                    control >> W33;
                    clear(c, numint);
                    break;
                case 34:
                    control >> W34;
                    clear(c, numint);
                    break;
                case 35:
                    control >> W35;
                    clear(c, numint);
                    break;
                case 36:
                    control >> W36;
                    clear(c, numint);
                    break;
                case 41:
                    ++W41;
                    clear(c, numint);
                    break;
                case 50:
                    control >> W50;
                    W50_air = 1;
                    clear(c, numint);
                    break;
                case 90:
                    control >> W90;
                    clear(c, numint);
                    break;
                case 95:
                    control >> W95;
                    clear(c, numint);
                    break;
                case 96:
                    control >> W96;
                    clear(c, numint);
                    break;
                case 97:
                    control >> W97;
                    clear(c, numint);
                    break;
                case 98:
                    control >> W98;
                    clear(c, numint);
                    break;
                case 101:
                    control >> W101;
                    clear(c, numint);
                    break;
                case 102:
                    control >> W102_phi >> W102_c;
                    clear(c, numint);
                    break;
                case 103:
                    control >> W103;
                    clear(c, numint);
                    break;
                case 104:
                    control >> W104;
                    clear(c, numint);
                    break;
                case 105:
                    control >> W105_tau_00 >> W105_C_total >> W105_C_kaolinite_chlorite >> W105_C_illite >> W105_C_montmorillonite;
                    clear(c, numint);
                    break;
                case 106:
                    control >> W106_b >> W106_m_y;
                    clear(c, numint);
                    break;
                case 107:
                    control >> W107_mu_min >> W107_delta >> W107_mu_0;
                    clear(c, numint);
                    break;
                case 108:
                    control >> W108_a_2;
                    clear(c, numint);
                    break;
                case 110:
                    control >> W110;
                    clear(c, numint);
                    break;
                case 111:
                    control >> W111;
                    clear(c, numint);
                    break;
                case 112:
                    control >> W112;
                    clear(c, numint);
                    break;
                case 120:
                    control >> W120;
                    clear(c, numint);
                    break;
                case 121:
                    control >> W121;
                    clear(c, numint);
                    break;
                case 122:
                    control >> W122;
                    clear(c, numint);
                    break;
                case 123:
                    control >> W123_z1 >> W123_z2 >> W123_z3 >> W123_beta >> W123_L;
                    clear(c, numint);
                    break;
                case 124:
                    control >> W124_ds >> W124_d2 >> W124_I0 >> W124_d >> W124_phis;
                    clear(c, numint);
                    break;
                case 125:
                    control >> W125_tauy >> W125_K >> W125_n;
                    clear(c, numint);
                    break;
                case 126:
                    control >> W126;
                    clear(c, numint);
                    break;
                case 127:
                    control >> W127_lambda >> W127_lambdah >> W127_D;
                    clear(c, numint);
                    break;
                case 128:
                    control >> W128;
                    clear(c, numint);
                    break;
                case 129:
                    control >> W129;
                    clear(c, numint);
                    break;
                case 130:
                    control >> W130;
                    clear(c, numint);
                    break;
                case 131:
                    control >> W131;
                    clear(c, numint);
                    break;
                case 132:
                    control >> W132;
                    clear(c, numint);
                    break;
                case 133:
                    control >> W133_min >> W133_max;
                    clear(c, numint);
                    break;
                case 134:
                    control >> W134;
                    clear(c, numint);
                    break;
                case 135:
                    control >> W135_dw >> W135_b;
                    clear(c, numint);
                    break;
                case 136:
                    control >> W136_S0 >> W136_v;
                    clear(c, numint);
                    break;
                case 140:
                    control >> W140;
                    clear(c, numint);
                    break;
                case 141:
                    control >> W141;
                    clear(c, numint);
                    break;
                case 142:
                    control >> W142;
                    clear(c, numint);
                    break;
                case 143:
                    control >> W143;
                    clear(c, numint);
                    break;
                case 144:
                    control >> W144_lambda >> W144_k >> W144_beta;
                    clear(c, numint);
                    break;
                case 145:
                    control >> W145_phi0 >> W145_K3 >> W145_phic;
                    clear(c, numint);
                    break;
                case 146:
                    control >> W146_J0 >> W146_aK;
                    clear(c, numint);
                    break;
                case 147:
                    ++W147;
                    clear(c, numint);
                    break;
                case 148:
                    ++W148;
                    clear(c, numint);
                    break;
                case 149:
                    control >> W149;
                    clear(c, numint);
                    break;
                case 150:
                    control >> W150;
                    clear(c, numint);
                    break;
                case 151:
                    ++W151;
                    clear(c, numint);
                    break;
                case 152:
                    ++W152;
                    clear(c, numint);
                    break;
                case 153:
                    ++W153;
                    clear(c, numint);
                    break;
                case 154:
                    control >> W154;
                    clear(c, numint);
                    break;
                case 155:
                    control >> W155;
                    clear(c, numint);
                    break;
                case 156:
                    control >> W156;
                    clear(c, numint);
                    break;
                case 157:
                    control >> W157;
                    clear(c, numint);
                    break;
                case 158:
                    control >> W158;
                    clear(c, numint);
                    break;
                case 159:
                    control >> W159;
                    clear(c, numint);
                    break;
                case 161:
                    control >> W161;
                    clear(c, numint);
                    break;
                case 163:
                    control >> W163;
                    clear(c, numint);
                    break;
                case 162:
                    control >> W162;
                    clear(c, numint);
                    break;
                case 164:
                    control >> W164;
                    clear(c, numint);
                    break;
                case 160:
                    control >> W160_u >> W160_v;
                    clear(c, numint);
                    break;
                case 200:
                    control >> W200;
                    clear(c, numint);
                    break;
                case 201:
                    control >> W201_u >> W201_dir;
                    clear(c, numint);
                    break;
                case 202:
                    control >> W202;
                    clear(c, numint);
                    break;
                case 203:
                    control >> W203;
                    clear(c, numint);
                    break;
                case 204:
                    control >> W204;
                    clear(c, numint);
                    break;
                case 205:
                    control >> W205_lon >> W205_lat >> W205_rot;
                    W205 = 1;
                    clear(c, numint);
                    break;
                case 206:
                    control >> W206_x >> W206_y;
                    clear(c, numint);
                    break;
                case 207:
                    control >> W207;
                    clear(c, numint);
                    break;
                case 208:
                    control >> W208;
                    clear(c, numint);
                    break;
                case 209:
                    control >> W209;
                    clear(c, numint);
                    break;
                case 210:
                    control >> W210;
                    clear(c, numint);
                    break;
                case 211:
                    control >> W211;
                    clear(c, numint);
                    break;
                case 212:
                    control >> W212;
                    clear(c, numint);
                    break;
                case 213:
                    control >> W213;
                    clear(c, numint);
                    break;
                case 214:
                    control >> W214;
                    clear(c, numint);
                    break;
                case 215:
                    control >> W215;
                    clear(c, numint);
                    break;
                case 216:
                    control >> W216;
                    clear(c, numint);
                    break;
                case 217:
                    control >> W217;
                    clear(c, numint);
                    break;
                case 218:
                    control >> W218;
                    clear(c, numint);
                    break;
                case 219:
                    control >> W219;
                    clear(c, numint);
                    break;
                case 220:
                    control >> W220_n >> W220_v;
                    clear(c, numint);
                    break;
                case 221:
                    control >> W221_w >> W221_t;
                    clear(c, numint);
                    break;
                case 222:
                    control >> W222 >> W222_r1 >> W222_r2;
                    clear(c, numint);
                    break;
                case 223:
                    control >> W223;
                    clear(c, numint);
                    break;
                case 224:
                    control >> W224;
                    clear(c, numint);
                    break;
                case 225:
                    control >> W225;
                    clear(c, numint);
                    break;
                case 226:
                    control >> W226;
                    clear(c, numint);
                    break;
                case 227:
                    control >> W227;
                    clear(c, numint);
                    break;
                case 228:
                    control >> W228;
                    clear(c, numint);
                    break;
                case 229:
                    control >> W229;
                    clear(c, numint);
                    break;
                }
                break;

            case 'X':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> X10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> X11_u >> X11_v >> X11_w >> X11_p >> X11_q >> X11_r;
                    clear(c, numint);
                    break;
                case 12:
                    control >> X12;
                    clear(c, numint);
                    break;
                case 13:
                    control >> X13;
                    clear(c, numint);
                    break;
                case 14:
                    control >> X14;
                    clear(c, numint);
                    break;
                case 15:
                    control >> X15;
                    clear(c, numint);
                    break;
                case 16:
                    control >> X16_n >> X16_d50 >> X16_alpha >> X16_beta;
                    X16 = 1;
                    clear(c, numint);
                    break;
                case 17:
                    control >> X17;
                    clear(c, numint);
                    break;
                case 18:
                    control >> X18;
                    clear(c, numint);
                    break;
                case 19:
                    control >> X19;
                    clear(c, numint);
                    break;
                case 20:
                    control >> X20;
                    clear(c, numint);
                    break;
                case 21:
                    control >> X21_d;
                    X21 = 1;
                    clear(c, numint);
                    break;
                case 22:
                    control >> X22_m;
                    X22 = 1;
                    clear(c, numint);
                    break;
                case 23:
                    control >> X23_x >> X23_y >> X23_z;
                    p->XYin(X23_x, X23_y);
                    X23 = 1;
                    clear(c, numint);
                    break;
                case 24:
                    control >> X24_Ix >> X24_Iy >> X24_Iz;
                    X24 = 1;
                    clear(c, numint);
                    break;
                case 25:
                    control >> X25_Cp >> X25_Cq >> X25_Cr;
                    clear(c, numint);
                    break;
                case 26:
                    control >> X26_Cu >> X26_Cv >> X26_Cw;
                    clear(c, numint);
                    break;
                case 27:
                    control >> X27;
                    clear(c, numint);
                    break;
                case 28:
                    control >> X28;
                    clear(c, numint);
                    break;
                case 29:
                    control >> X29_d >> X29_a;
                    clear(c, numint);
                    break;
                case 30:
                    control >> X30;
                    clear(c, numint);
                    break;
                case 31:
                    control >> X31;
                    clear(c, numint);
                    break;
                case 32:
                    control >> X32;
                    clear(c, numint);
                    break;
                case 33:
                    control >> X33;
                    clear(c, numint);
                    break;
                case 34:
                    control >> X34;
                    clear(c, numint);
                    break;
                case 35:
                    control >> X35;
                    clear(c, numint);
                    break;
                case 36:
                    control >> X36;
                    clear(c, numint);
                    break;
                case 37:
                    control >> X37;
                    clear(c, numint);
                    break;
                case 38:
                    control >> X38;
                    clear(c, numint);
                    break;
                case 39:
                    control >> X39;
                    clear(c, numint);
                    break;
                case 40:
                    control >> X40;
                    clear(c, numint);
                    break;
                case 41:
                    control >> X41;
                    clear(c, numint);
                    break;
                case 42:
                    control >> X42;
                    clear(c, numint);
                    break;
                case 43:
                    control >> X43;
                    clear(c, numint);
                    break;
                case 44:
                    control >> X44;
                    clear(c, numint);
                    break;
                case 45:
                    control >> X45;
                    clear(c, numint);
                    break;
                case 46:
                    control >> X46;
                    clear(c, numint);
                    break;
                case 47:
                    control >> X47 >> X47_n;
                    clear(c, numint);
                    break;
                case 48:
                    control >> X48;
                    clear(c, numint);
                    break;
                case 49:
                    control >> X49;
                    clear(c, numint);
                    break;
                case 50:
                    control >> X50;
                    clear(c, numint);
                    break;
                case 60:
                    control >> X60;
                    clear(c, numint);
                    break;
                case 100:
                    control >> X100_x >> X100_y >> X100_z;
                    X100 = 1;
                    clear(c, numint);
                    break;
                case 101:
                    control >> X101_phi >> X101_theta >> X101_psi;
                    X101 = 1;
                    clear(c, numint);
                    break;
                case 102:
                    ++X102;
                    clear(c, numint);
                    break;
                case 103:
                    control >> X103_p >> X103_q >> X103_r;
                    X103 = 1;
                    clear(c, numint);
                    break;
                case 110:
                    ++X110;
                    clear(c, numint);
                    break;
                case 111:
                    ++X111;
                    clear(c, numint);
                    break;
                case 120:
                    control >> X120_rad >> X120_xc >> X120_yc >> X120_zc;
                    X120 = 1;
                    clear(c, numint);
                    break;
                case 131:
                    control >> X131_rad >> X131_h >> X131_xc >> X131_yc >> X131_zc;
                    p->XYin(X131_xc, X131_yc);
                    X131 = 1;
                    clear(c, numint);
                    break;
                case 132:
                    control >> X132_rad >> X132_h >> X132_xc >> X132_yc >> X132_zc;
                    p->XYin(X132_xc, X132_yc);
                    X132 = 1;
                    clear(c, numint);
                    break;
                case 133:
                    control >> X133_rad >> X133_h >> X133_xc >> X133_yc >> X133_zc;
                    p->XYin(X133_xc, X133_yc);
                    X133 = 1;
                    clear(c, numint);
                    break;
                case 153:
                    control >> X153_xs >> X153_xe >> X153_ys >> X153_ye >> X153_zs >> X153_ze;
                    p->XYin(X153_xs, X153_ys);
                    p->XYin(X153_xe, X153_ye);
                    X153 = 1;
                    clear(c, numint);
                    break;
                case 163:
                    ++X163;
                    clear(c, numint);
                    break;
                case 164:
                    ++X164;
                    clear(c, numint);
                    break;
                case 170:
                    control >> X170_xs >> X170_xe >> X170_ys >> X170_ye >> X170_zs >> X170_ze;
                    p->XYin(X170_xs, X170_ys);
                    p->XYin(X170_xe, X170_ye);
                    X170 = 1;
                    clear(c, numint);
                    break;
                case 171:
                    control >> X171_xs >> X171_xe >> X171_ys >> X171_ye >> X171_zs >> X171_z1 >> X171_ze;
                    p->XYin(X171_xs, X171_ys);
                    p->XYin(X171_xe, X171_ye);
                    X171 = 1;
                    clear(c, numint);
                    break;
                case 172:
                    control >> X172_xs >> X172_xe >> X172_ys >> X172_ye >> X172_zs >> X172_z1 >> X172_z2 >> X172_ze;
                    p->XYin(X172_xs, X172_ys);
                    p->XYin(X172_xe, X172_ye);
                    X172 = 1;
                    clear(c, numint);
                    break;
                case 180:
                    control >> X180;
                    clear(c, numint);
                    break;
                case 181:
                    control >> X181_x >> X181_y >> X181_z;
                    X181 = 1;
                    clear(c, numint);
                    break;
                case 182:
                    control >> X182_dx >> X182_dy >> X182_dz;
                    X182 = 1;
                    clear(c, numint);
                    break;
                case 183:
                    control >> X183_x >> X183_y >> X183_z >> X183_phi >> X183_theta >> X183_psi;
                    p->XYin(X183_x, X183_y);
                    X183 = 1;
                    clear(c, numint);
                    break;
                case 184:
                    control >> X184;
                    clear(c, numint);
                    break;
                case 179:
                    control >> X179;
                    clear(c, numint);
                    break;
                case 185:
                    control >> X185;
                    clear(c, numint);
                    break;
                case 186:
                    control >> X186;
                    clear(c, numint);
                    break;
                case 187:
                    control >> X187;
                    clear(c, numint);
                    break;
                case 188:
                    control >> X188;
                    clear(c, numint);
                    break;
                case 189:
                    control >> X189;
                    clear(c, numint);
                    break;
                case 190:
                    control >> X190;
                    clear(c, numint);
                    break;
                case 195:
                    ++X195;
                    clear(c, numint);
                    break;
                case 196:
                    control >> X196;
                    clear(c, numint);
                    break;
                case 191:
                    ++X191;
                    clear(c, numint);
                    break;
                case 192:
                    ++X192;
                    clear(c, numint);
                    break;
                case 193:
                    ++X193;
                    clear(c, numint);
                    break;
                case 200:
                    ++X200;
                    clear(c, numint);
                    break;
                case 201:
                    ++X201;
                    clear(c, numint);
                    break;
                case 202:
                    ++X202;
                    clear(c, numint);
                    break;
                case 203:
                    ++X203;
                    clear(c, numint);
                    break;
                case 204:
                    ++X204;
                    clear(c, numint);
                    break;
                case 208:
                    ++X208;
                    clear(c, numint);
                    break;
                case 209:
                    ++X209;
                    clear(c, numint);
                    break;
                case 194:
                    ++X194;
                    clear(c, numint);
                    break;
                case 199:
                    ++X199;
                    clear(c, numint);
                    break;
                case 197:
                    control >> X197;
                    clear(c, numint);
                    break;
                case 198:
                    control >> X198 >> X198_c;
                    clear(c, numint);
                    break;
                case 205:
                    control >> X205;
                    clear(c, numint);
                    break;
                case 206:
                    control >> X206_ts >> X206_te;
                    X206 = 1;
                    clear(c, numint);
                    break;
                case 207:
                    control >> X207_ts >> X207_te;
                    X207 = 1;
                    clear(c, numint);
                    break;
                case 210:
                    control >> X210_u >> X210_v >> X210_w;
                    X210 = 1;
                    clear(c, numint);
                    break;
                case 211:
                    control >> X211_p >> X211_q >> X211_r;
                    X211 = 1;
                    clear(c, numint);
                    break;
                case 240:
                    control >> X240;
                    clear(c, numint);
                    break;
                case 241:
                    control >> X241;
                    clear(c, numint);
                    break;
                case 242:
                    control >> X242_x >> X242_y >> X242_z;
                    clear(c, numint);
                    break;
                case 243:
                    control >> X243;
                    clear(c, numint);
                    break;
                case 310:
                    control >> X310;
                    clear(c, numint);
                    break;
                case 311:
                    ++X311;
                    clear(c, numint);
                    break;
                case 312:
                    ++X312;
                    clear(c, numint);
                    break;
                case 313:
                    control >> X313;
                    clear(c, numint);
                    break;
                case 314:
                    X314 = 1;
                    clear(c, numint);
                    break;
                case 315:
                    X315 = 1;
                    clear(c, numint);
                    break;
                case 320:
                    ++X320;
                    clear(c, numint);
                    break;
                case 321:
                    ++X321;
                    clear(c, numint);
                    break;
                case 323:
                    control >> X323_m >> X323_d >> X323_l;
                    clear(c, numint);
                    break;
                case 324:
                    ++X324;
                    clear(c, numint);
                    break;
                case 325:
                    control >> X325_dt >> X325_relX >> X325_relY >> X325_relZ;
                    clear(c, numint);
                    break;
                case 330:
                    control >> X330;
                    clear(c, numint);
                    break;
                case 326:
                    control >> X326;
                    clear(c, numint);
                    break;
                case 327:
                    control >> X327;
                    clear(c, numint);
                    break;
                case 328:
                    control >> X328;
                    clear(c, numint);
                    break;
                case 340:
                    control >> X340;
                    clear(c, numint);
                    break;
                case 350:
                    control >> X350;
                    clear(c, numint);
                    break;
                case 400:
                    control >> X400;
                    clear(c, numint);
                    break;
                case 401:
                    control >> X401_p0 >> X401_cl >> X401_cb >> X401_a;
                    clear(c, numint);
                    break;
                case 402:
                    control >> X402;
                    clear(c, numint);
                    break;
                case 410:
                    control >> X410;
                    clear(c, numint);
                    break;
                case 411:
                    control >> X411;
                    clear(c, numint);
                    break;
                case 500:
                    control >> X500;
                    clear(c, numint);
                    break;
                case 501:
                    control >> X501_ax >> X501_ay >> X501_az >> X501_xa >> X501_ya >> X501_za;
                    X501 = 1;
                    clear(c, numint);
                    break;
                case 502:
                    control >> X502_B;
                    X502 = 1;
                    clear(c, numint);
                    break;
                case 503:
                    control >> X503_K >> X503_B;
                    X503 = 1;
                    clear(c, numint);
                    break;
                case 504:
                    control >> X504_qmin >> X504_qmax >> X504_K >> X504_C;
                    X504 = 1;
                    clear(c, numint);
                    break;
                case 505:
                    control >> X505_Fmax >> X505_Pmax;
                    X505 = 1;
                    clear(c, numint);
                    break;
                case 506:
                    control >> X506_T >> X506_C;
                    X506 = 1;
                    clear(c, numint);
                    break;
                case 507:
                    control >> X507_t >> X507_K >> X507_C;
                    X507 = 1;
                    clear(c, numint);
                    break;
                case 508:
                    control >> X508_t;
                    X508 = 1;
                    clear(c, numint);
                    break;
                case 510:
                    control >> X510_B >> X510_Fc >> X510_veps;
                    X510 = 1;
                    clear(c, numint);
                    break;
                }
                break;

            case 'Y':
                control >> numint;
                switch(numint)
                {
                case 1:
                    control >> Y1;
                    clear(c, numint);
                    break;
                case 2:
                    control >> Y2;
                    clear(c, numint);
                    break;
                case 3:
                    control >> Y3;
                    clear(c, numint);
                    break;
                case 4:
                    control >> Y4;
                    clear(c, numint);
                    break;
                case 5:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 40:
                    control >> Y40;
                    clear(c, numint);
                    break;
                case 50:
                    retired_key(control, p, c, numint);
                    clear(c, numint);
                    break;
                case 60:
                    control >> Y60;
                    clear(c, numint);
                    break;
                case 71:
                    control >> Y71;
                    clear(c, numint);
                    break;
                case 72:
                    control >> Y72;
                    clear(c, numint);
                    break;
                case 73:
                    control >> Y73;
                    clear(c, numint);
                    break;
                case 74:
                    control >> Y74;
                    clear(c, numint);
                    break;
                }
                break;

            case 'Z':
                control >> numint;
                switch(numint)
                {
                case 10:
                    control >> Z10;
                    clear(c, numint);
                    break;
                case 11:
                    ++Z11;
                    clear(c, numint);
                    break;
                case 20:
                    control >> Z20;
                    clear(c, numint);
                    break;
                case 21:
                    control >> Z21;
                    clear(c, numint);
                    break;
                case 30:
                    control >> Z30;
                    clear(c, numint);
                    break;
                case 31:
                    control >> Z31;
                    clear(c, numint);
                    break;
                case 40:
                    control >> Z40;
                    clear(c, numint);
                    break;
                }
                break;
            }

            ++count;

            if(count > 1e7)
            {
                missing_parameter();
            }
        }
    }
    control.close();
    control.clear();

    // re-read

    // L
    Darray(L21_val, 9 * L21);
    Darray(L22_val, 12 * L22);
    Darray(L23_val, 12 * L23);

    // A
    Darray(A581_xs, A581);
    Darray(A581_xe, A581);
    Darray(A581_ys, A581);
    Darray(A581_ye, A581);
    Darray(A581_zs, A581);
    Darray(A581_ze, A581);

    Darray(A583_xc, A583);
    Darray(A583_zc, A583);
    Darray(A583_ys, A583);
    Darray(A583_ye, A583);
    Darray(A583_r, A583);

    Darray(A584_xc, A584);
    Darray(A584_yc, A584);
    Darray(A584_zs, A584);
    Darray(A584_ze, A584);
    Darray(A584_r, A584);

    Darray(A585_xm1, A585);
    Darray(A585_ym1, A585);
    Darray(A585_zm1, A585);
    Darray(A585_r1, A585);
    Darray(A585_xm2, A585);
    Darray(A585_ym2, A585);
    Darray(A585_zm2, A585);
    Darray(A585_r2, A585);

    Darray(A586_xm, A586);
    Darray(A586_ym, A586);
    Darray(A586_zm, A586);
    Darray(A586_r, A586);

    Darray(A587_xs, A587);
    Darray(A587_xe, A587);
    Darray(A587_ys, A587);
    Darray(A587_ye, A587);
    Darray(A587_zs, A587);
    Darray(A587_ze, A587);

    Darray(A588_xs, A588);
    Darray(A588_xe, A588);
    Darray(A588_ys, A588);
    Darray(A588_ye, A588);
    Darray(A588_zs, A588);
    Darray(A588_ze, A588);

    Darray(A589_xs, A589);
    Darray(A589_xe, A589);
    Darray(A589_ys, A589);
    Darray(A589_ye, A589);
    Darray(A589_zs, A589);
    Darray(A589_ze, A589);

    // B
    Darray(B71_val, B71);
    Darray(B71_dist, B71);
    Darray(B71_b, B71);
    Darray(B71_x, B71);
    Darray(B71_y, B71);

    Darray(B106_b, B106);
    Darray(B106_x, B106);
    Darray(B106_y, B106);

    Darray(B107_xs, B107);
    Darray(B107_xe, B107);
    Darray(B107_ys, B107);
    Darray(B107_ye, B107);
    Darray(B107_d, B107);

    Darray(B108_xs, B108);
    Darray(B108_xe, B108);
    Darray(B108_ys, B108);
    Darray(B108_ye, B108);
    Darray(B108_d, B108);

    Iarray(B500_id, B500);
    Iarray(B500_type, B500);
    Darray(B500_H, B500);
    Darray(B500_T, B500);
    Iarray(B501_id, B501);
    Darray(B501_dir, B501);
    Darray(B501_phase, B501);
    Darray(B501_ts, B501);
    Darray(B501_te, B501);
    Darray(B501_tramp, B501);
    Iarray(B502_id, B502);
    Darray(B502_x, B502);
    Darray(B502_y, B502);
    Iarray(B504_id, B504);
    Iarray(B504_seed, B504);
    Iarray(B520_id, B520);
    Iarray(B520_method, B520);
    Iarray(B520_prio, B520);
    Iarray(B521_id, B521);
    Iarray(B521_edge, B521);
    Darray(B521_s0, B521);
    Darray(B521_s1, B521);
    Darray(B521_w, B521);
    Iarray(B524_id, B524);
    Iarray(B524_src, B524);
    Iarray(B510_id, B510);
    Iarray(B510_mode, B510);
    Darray(B510_dir, B510);
    Darray(B510_tramp, B510);
    Iarray(B511_id, B511);
    Darray(B511_a, B511);
    Darray(B511_T, B511);
    Darray(B511_phase, B511);
    Iarray(B514_id, B514);
    Darray(B514_eta0, B514);
    Darray(B514_U, B514);
    Darray(B514_V, B514);
    Iarray(B515_id, B515);
    Darray(B515_x0, B515);
    Darray(B515_y0, B515);
    Darray(B515_href, B515);
    Iarray(B523_id, B523);
    Iarray(B523_bg, B523);
    Iarray(B505_id, B505);
    Iarray(B505_frame, B505);
    Iarray(B513_id, B513);
    Iarray(B513_profile, B513);
    Darray(B513_par, B513);
    Iarray(B525_id, B525);
    Iarray(B522_id, B522);
    Iarray(B522_b, B522);
    Darray(B525_Q, B525);
    Darray(B525_tramp, B525);

    Darray(B202_t, B202);
    Darray(B202_n, B202);
    Darray(B202_d50, B202);
    Darray(B202_alpha, B202);
    Darray(B202_beta, B202);

    Darray(B210_xs, B210);
    Darray(B210_xe, B210);
    Darray(B210_ys, B210);
    Darray(B210_ye, B210);
    Darray(B210_zs, B210);
    Darray(B210_ze, B210);

    Darray(B212_xc, B212);
    Darray(B212_zc, B212);
    Darray(B212_ys, B212);
    Darray(B212_ye, B212);
    Darray(B212_r, B212);

    Darray(B213_xc, B213);
    Darray(B213_yc, B213);
    Darray(B213_zs, B213);
    Darray(B213_ze, B213);
    Darray(B213_r, B213);

    Darray(B214_xm1, B214);
    Darray(B214_ym1, B214);
    Darray(B214_zm1, B214);
    Darray(B214_r1, B214);
    Darray(B214_xm2, B214);
    Darray(B214_ym2, B214);
    Darray(B214_zm2, B214);
    Darray(B214_r2, B214);

    Darray(B215_xm, B215);
    Darray(B215_ym, B215);
    Darray(B215_zm, B215);
    Darray(B215_r, B215);

    Darray(B217_xs, B217);
    Darray(B217_xe, B217);
    Darray(B217_ys, B217);
    Darray(B217_ye, B217);
    Darray(B217_zs, B217);
    Darray(B217_ze, B217);

    Darray(B218_xs, B218);
    Darray(B218_xe, B218);
    Darray(B218_ys, B218);
    Darray(B218_ye, B218);
    Darray(B218_zs, B218);
    Darray(B218_ze, B218);

    Darray(B219_xs, B219);
    Darray(B219_xe, B219);
    Darray(B219_ys, B219);
    Darray(B219_ye, B219);
    Darray(B219_zs, B219);
    Darray(B219_ze, B219);

    Darray(B240_C, B240);
    Darray(B240_D, B240);
    Darray(B240_xs, B240);
    Darray(B240_xe, B240);
    Darray(B240_ys, B240);
    Darray(B240_ye, B240);
    Darray(B240_zs, B240);
    Darray(B240_ze, B240);

    Darray(B270_xs, B270);
    Darray(B270_xe, B270);
    Darray(B270_ys, B270);
    Darray(B270_ye, B270);
    Darray(B270_zs, B270);
    Darray(B270_ze, B270);
    Darray(B270_n, B270);
    Darray(B270_d50, B270);
    Darray(B270_alpha, B270);
    Darray(B270_beta, B270);

    Darray(B274_xc, B274);
    Darray(B274_yc, B274);
    Darray(B274_zs, B274);
    Darray(B274_ze, B274);
    Darray(B274_r, B274);
    Darray(B274_n, B274);
    Darray(B274_d50, B274);
    Darray(B274_alpha, B274);
    Darray(B274_beta, B274);

    Darray(B281_xs, B281);
    Darray(B281_xe, B281);
    Darray(B281_ys, B281);
    Darray(B281_ye, B281);
    Darray(B281_zs, B281);
    Darray(B281_ze, B281);
    Darray(B281_n, B281);
    Darray(B281_d50, B281);
    Darray(B281_alpha, B281);
    Darray(B281_beta, B281);

    Darray(B282_xs, B282);
    Darray(B282_xe, B282);
    Darray(B282_ys, B282);
    Darray(B282_ye, B282);
    Darray(B282_zs, B282);
    Darray(B282_ze, B282);
    Darray(B282_n, B282);
    Darray(B282_d50, B282);
    Darray(B282_alpha, B282);
    Darray(B282_beta, B282);

    Darray(B291_xs, B291);
    Darray(B291_xe, B291);
    Darray(B291_ys, B291);
    Darray(B291_ye, B291);
    Darray(B291_zs, B291);
    Darray(B291_ze, B291);
    Darray(B291_d, B291);
    Darray(B291_n, B291);
    Darray(B291_d50, B291);
    Darray(B291_alpha, B291);
    Darray(B291_beta, B291);

    Darray(B310_xs, B310);
    Darray(B310_xe, B310);
    Darray(B310_ys, B310);
    Darray(B310_ye, B310);
    Darray(B310_zs, B310);
    Darray(B310_ze, B310);
    Darray(B310_N, B310);
    Darray(B310_D, B310);
    Darray(B310_Cd, B310);

    Darray(B321_xs, B321);
    Darray(B321_xe, B321);
    Darray(B321_ys, B321);
    Darray(B321_ye, B321);
    Darray(B321_zs, B321);
    Darray(B321_ze, B321);
    Darray(B321_N, B321);
    Darray(B321_D, B321);
    Darray(B321_Cd, B321);

    Darray(B322_xs, B322);
    Darray(B322_xe, B322);
    Darray(B322_ys, B322);
    Darray(B322_ye, B322);
    Darray(B322_zs, B322);
    Darray(B322_ze, B322);
    Darray(B322_N, B322);
    Darray(B322_D, B322);
    Darray(B322_Cd, B322);

    Iarray(B411_ID, B411);
    Darray(B411_Q, B411);

    Iarray(B412_ID, B412);
    Darray(B412_pressBC, B412);

    Iarray(B413_ID, B413);
    Darray(B413_h, B413);

    Iarray(B414_ID, B414);
    Darray(B414_Uio, B414);

    Iarray(B415_ID, B415);
    Darray(B415_U, B415);
    Darray(B415_V, B415);
    Darray(B415_W, B415);
    Iarray(B416_ID, B416);
    Darray(B416_alpha, B416);
    Iarray(B417_ID, B417);
    Darray(B417_Nx, B417);
    Darray(B417_Ny, B417);
    Darray(B417_Nz, B417);
    Iarray(B418_ID, B418);
    Iarray(B418_pio, B418);
    Iarray(B421_ID, B421);
    Iarray(B421_Q, B421);
    Iarray(B422_ID, B422);
    Iarray(B422_FSF, B422);

    Iarray(R40_ID, R40);
    Darray(R40_x, R40);
    Darray(R40_y, R40);
    Darray(R40_Q, R40);
    Iarray(R41_ID, R41);

    Iarray(B440_ID, B440);
    Iarray(B440_face, B440);
    Darray(B440_xs, B440);
    Darray(B440_xe, B440);
    Darray(B440_ys, B440);
    Darray(B440_ye, B440);

    Iarray(B441_ID, B441);
    Iarray(B441_face, B441);
    Darray(B441_xs, B441);
    Darray(B441_xe, B441);
    Darray(B441_ys, B441);
    Darray(B441_ye, B441);
    Darray(B441_zs, B441);
    Darray(B441_ze, B441);

    Iarray(B442_ID, B442);
    Iarray(B442_face, B442);
    Darray(B442_xm, B442);
    Darray(B442_ym, B442);
    Darray(B442_zm, B442);
    Darray(B442_r, B442);

    // C
    Darray(C75_x, C75);
    Darray(C75_z, C75);
    Darray(C75_a, C75);
    Darray(C75_s, C75);
    Darray(C75_l, C75);
    Darray(C75_v, C75);

    // F
    Darray(F70_xs, F70);
    Darray(F70_xe, F70);

    Darray(F70_ys, F70);
    Darray(F70_ye, F70);

    Darray(F70_zs, F70);
    Darray(F70_ze, F70);

    Darray(F71_xs, F71);
    Darray(F71_xe, F71);

    Darray(F71_ys, F71);
    Darray(F71_ye, F71);

    Darray(F71_zs, F71);
    Darray(F71_ze, F71);

    Darray(F72_xs, F72);
    Darray(F72_xe, F72);

    Darray(F72_ys, F72);
    Darray(F72_ye, F72);

    Darray(F72_h, F72);

    Darray(G10_xs, G10);
    Darray(G10_xe, G10);
    Darray(G10_ys, G10);
    Darray(G10_ye, G10);

    Iarray(G54_b, G54);
    Iarray(G54_t, G54);
    Darray(G54_v, G54);

    Darray(G11_xs, G11);
    Darray(G11_xe, G11);
    Darray(G11_ys, G11);
    Darray(G11_ye, G11);

    Darray(G15_xs, G15);
    Darray(G15_xe, G15);
    Darray(G15_ys, G15);
    Darray(G15_ye, G15);
    Darray(G15_zs, G15);
    Darray(G15_ze, G15);

    Darray(G16_l, G16);
    Darray(G16_xs, G16);
    Darray(G16_xe, G16);
    Darray(G16_ys, G16);
    Darray(G16_ye, G16);
    Darray(G16_zs, G16);
    Darray(G16_ze, G16);

    Darray(A760_x, A760);
    Darray(A760_y, A760);

    Darray(A611_z, A611);
    Darray(A611_c, A611);
    Darray(A612_z, A612);
    Darray(A612_c, A612);

    Darray(A722_xs, A722);
    Darray(A722_ys, A722);
    Darray(A722_xe, A722);
    Darray(A722_ye, A722);
    Darray(A722_kt, A722);
    Darray(A722_kr, A722);
    Darray(A722_zc, A722);

    Darray(A725_n, A725);
    Darray(A725_t, A725);
    Darray(A725_a, A725);
    Darray(A725_b, A725);
    Darray(A725_c, A725);
    Darray(A726_n, A726);
    Darray(A726_p, A726);

    Darray(F112_xs, F112);
    Darray(F112_xe, F112);

    Darray(F112_ys, F112);
    Darray(F112_ye, F112);

    Darray(F112_zs, F112);
    Darray(F112_ze, F112);

    Darray(F113_xs, F113);
    Darray(F113_xe, F113);

    Darray(F113_ys, F113);
    Darray(F113_ye, F113);

    Darray(F113_zs, F113);
    Darray(F113_ze, F113);

    Darray(F114_xs, F114);
    Darray(F114_xe, F114);

    Darray(F114_ys, F114);
    Darray(F114_ye, F114);

    Darray(F114_zs, F114);
    Darray(F114_ze, F114);

    Darray(F115_xs, F115);
    Darray(F115_xe, F115);

    Darray(F115_ys, F115);
    Darray(F115_ye, F115);

    Darray(F115_zs, F115);
    Darray(F115_ze, F115);

    if(F369 > 0)
    {
        Darray(F369_x, F369);
        Darray(F369_z, F369);

        Darray(F369_a, F369);
        Darray(F369_s, F369);
        Darray(F369_l, F369);
        Darray(F369_v, F369);
    }

    if(F370 > 0)
    {
        Darray(F370_xs, F370);
        Darray(F370_xe, F370);

        Darray(F370_ys, F370);
        Darray(F370_ye, F370);

        Darray(F370_zs, F370);
        Darray(F370_ze, F370);
    }

    if(F371 > 0)
    {
        Darray(F371_xs, F371);
        Darray(F371_xe, F371);

        Darray(F371_ys, F371);
        Darray(F371_ye, F371);

        Darray(F371_zs, F371);
        Darray(F371_ze, F371);
    }

    if(F374 > 0)
    {
        Darray(F374_xc, F374);
        Darray(F374_zc, F374);
        Darray(F374_r, F374);
    }

    if(F375 > 0)
    {
        Darray(F375_xc, F375);
        Darray(F375_zc, F375);
        Darray(F375_r, F375);
    }

    if(P146 > 0)
    {
        Darray(P146_y, P146);
        Darray(P146_tbegin, P146);
        Darray(P146_tend, P146);
    }

    if(P147 > 0)
    {
        Darray(P147_x, P147);
        Darray(P147_tbegin, P147);
        Darray(P147_tend, P147);
    }

    if(P148 > 0)
    {
        Darray(P148_x, P148);
        Darray(P148_y, P148);
        Darray(P148_tbegin, P148);
        Darray(P148_tend, P148);
    }

    if(F378 > 0)
    {
        Darray(F378_xc, F378);
        Darray(F378_yc, F378);
        Darray(F378_zc, F378);
        Darray(F378_r, F378);
    }

    if(F379 > 0)
    {
        Darray(F379_xc, F379);
        Darray(F379_yc, F379);
        Darray(F379_zc, F379);
        Darray(F379_r, F379);
    }

    if(F390 > 0)
    {
        Darray(F390_xs, F390);
        Darray(F390_xe, F390);

        Darray(F390_ys, F390);
        Darray(F390_ye, F390);

        Darray(F390_zs, F390);
        Darray(F390_ze, F390);
    }

    if(F391 > 0)
    {
        Darray(F391_xs, F391);
        Darray(F391_xe, F391);

        Darray(F391_ys, F391);
        Darray(F391_ye, F391);

        Darray(F391_zs, F391);
        Darray(F391_ze, F391);
    }

    if(F394 > 0)
    {
        Darray(F394_xc, F394);
        Darray(F394_zc, F394);
        Darray(F394_r, F394);
    }

    if(F395 > 0)
    {
        Darray(F395_xc, F395);
        Darray(F395_zc, F395);
        Darray(F395_r, F395);
    }

    if(F398 > 0)
    {
        Darray(F398_xc, F398);
        Darray(F398_yc, F398);
        Darray(F398_zc, F398);
        Darray(F398_r, F398);
    }

    if(F399 > 0)
    {
        Darray(F399_xc, F399);
        Darray(F399_yc, F399);
        Darray(F399_zc, F399);
        Darray(F399_r, F399);
    }

    // P
    Darray(P35_ts, P35);
    Darray(P35_te, P35);
    Darray(P35_dt, P35);

    Darray(P50_x, P50);
    Darray(P50_y, P50);

    Darray(P51_x, P51);
    Darray(P51_y, P51);
    Darray(P198_x, P198);
    Darray(P198_y, P198);
    Darray(P193_x, P193);
    Darray(P193_y, P193);

    Darray(P52_y, P52);
    Darray(P56_x, P56);

    Darray(P58_x, P58);
    Darray(P58_y, P58);
    Darray(P58_T, P58);

    Darray(P61_x, P61);
    Darray(P61_y, P61);
    Darray(P61_z, P61);

    Darray(P62_xs, P62);
    Darray(P62_ys, P62);
    Darray(P62_zs, P62);
    Darray(P62_xe, P62);
    Darray(P62_ye, P62);
    Darray(P62_ze, P62);

    Darray(P63_x, P63);
    Darray(P63_y, P63);

    Darray(P115_x, P115);
    Darray(P115_y, P115);

    Darray(P64_x, P64);
    Darray(P64_y, P64);
    Darray(P64_z, P64);

    Darray(P65_x, P65);
    Darray(P65_y, P65);
    Darray(P65_z, P65);

    Darray(P66_x, P66);
    Darray(P66_y, P66);
    Darray(P66_z, P66);

    Darray(P67_x, P67);
    Darray(P67_y, P67);

    Darray(P68_x, P68);
    Darray(P68_y, P68);

    Darray(P69_x, P69);
    Darray(P69_y, P69);

    Darray(P167_x, P167);

    Darray(P168_x, P168);
    Darray(P168_zs, P168);
    Darray(P168_ze, P168);

    Darray(P81_xs, P81);
    Darray(P81_ys, P81);
    Darray(P81_zs, P81);
    Darray(P81_xe, P81);
    Darray(P81_ye, P81);
    Darray(P81_ze, P81);

    Darray(P85_x, P85);
    Darray(P85_y, P85);
    Darray(P85_r, P85);
    Darray(P85_cd, P85);
    Darray(P85_cm, P85);

    Darray(P88_x, P88);
    Darray(P88_y, P88);

    Darray(P83_x, P83);
    Darray(P83_y, P83);
    Darray(P83_D, P83);
    Darray(P84_x, P84);
    Darray(P84_y, P84);
    Darray(P84_D, P84);

    Darray(P121_x, P121);
    Darray(P121_y, P121);

    Darray(P123_y, P123);

    Darray(P124_x, P124);

    Darray(P125_x, P125);
    Darray(P125_y, P125);

    Darray(P133_y, P133);
    Darray(P134_y, P134);

    Darray(P140_x, P140);
    Darray(P140_y, P140);

    Darray(P144_xs, P144);
    Darray(P144_xe, P144);
    Darray(P144_ys, P144);
    Darray(P144_ye, P144);
    Iarray(P144_n, P144);

    Darray(P145_xs, P145);
    Darray(P145_xe, P145);
    Darray(P145_ys, P145);
    Darray(P145_ye, P145);
    Iarray(P145_n, P145);
    Darray(P145_tbegin, P145);
    Darray(P145_tend, P145);

    Iarray(P184_its, P184);
    Iarray(P184_ite, P184);
    Iarray(P184_dit, P184);

    Darray(P185_ts, P185);
    Darray(P185_te, P185);
    Darray(P185_dt, P185);

    Darray(P186_tstart, P186);
    Darray(P186_tend, P186);

    Iarray(P194_its, P194);
    Iarray(P194_ite, P194);
    Iarray(P194_dit, P194);

    Darray(P195_ts, P195);
    Darray(P195_te, P195);
    Darray(P195_dt, P195);

    Darray(P230_x, P230);
    Darray(P240_x, P240);

    Darray(P351_x, P351);
    Darray(P351_y, P351);
    Darray(P352_x, P352);
    Darray(P352_y, P352);

    // Q
    Darray(Q61_x, Q61);
    Darray(Q61_y, Q61);
    Darray(Q61_z, Q61);
    Iarray(Q61_i, Q61);
    Darray(Q73_val, Q73);
    Darray(Q73_dist, Q73);
    Darray(Q73_b, Q73);
    Darray(Q73_x, Q73);
    Darray(Q73_y, Q73);
    Darray(Q110_xs, Q110);
    Darray(Q110_ys, Q110);
    Darray(Q110_zs, Q110);
    Darray(Q110_xe, Q110);
    Darray(Q110_ye, Q110);
    Darray(Q110_ze, Q110);
    Darray(Q111_xs, Q111);
    Darray(Q111_ys, Q111);
    Darray(Q111_zs, Q111);
    Darray(Q111_xe, Q111);
    Darray(Q111_ye, Q111);
    Darray(Q111_ze, Q111);

    // S
    // S 68: the fractions come from the grading curve (read_grading); room for them and for S 51 lines of the file
    const int nS51_lines = S51;
    if(S68 > 0)
        S51 = MAX(S51, grading_classes(p));

    Darray(S51_d, S51);
    Darray(S51_fa, S51);
    Darray(S51_fs, S51);

    Darray(S73_val, S73);
    Darray(S73_dist, S73);
    Darray(S73_b, S73);
    Darray(S73_x, S73);
    Darray(S73_y, S73);

    Darray(S74_xs, S74);
    Darray(S74_xe, S74);
    Darray(S74_ys, S74);
    Darray(S74_ye, S74);

    Darray(S76_xs, S76);
    Darray(S76_xe, S76);
    Darray(S76_ys, S76);
    Darray(S76_ye, S76);

    Darray(S216_x, S216);
    Darray(S216_y, S216);
    Darray(S216_z, S216);

    Darray(S75_x, S75);
    Darray(S75_dist, S75);

    // W
    Darray(W41_xc, W41);
    Darray(W41_yc, W41);
    Darray(W41_zs, W41);
    Darray(W41_ze, W41);
    Darray(W41_vel, W41);
    Darray(W41_beta, W41);

    Darray(W147_xs, W147);
    Darray(W147_xe, W147);
    Darray(W147_ys, W147);
    Darray(W147_ye, W147);
    Darray(W147_zs, W147);
    Darray(W147_ze, W147);

    Darray(W148_x1, W148);
    Darray(W148_z1, W148);
    Darray(W148_x2, W148);
    Darray(W148_z2, W148);
    Darray(W148_x3, W148);
    Darray(W148_z3, W148);

    Darray(W151_xs, W151);
    Darray(W151_xe, W151);
    Darray(W151_ys, W151);
    Darray(W151_ye, W151);
    Darray(W151_z, W151);

    Darray(W152_xs, W152);
    Darray(W152_xe, W152);
    Darray(W152_ys, W152);
    Darray(W152_ye, W152);
    Darray(W152_d, W152);

    Darray(W153_xc, W153);
    Darray(W153_yc, W153);
    Darray(W153_Lx, W153);
    Darray(W153_Ly, W153);
    Darray(W153_T, W153);

    // X
    Darray(X102_u, X102);
    Darray(X102_v, X102);
    Darray(X102_w, X102);

    Iarray(X111_id, X111);
    Iarray(X111_u, X111);
    Iarray(X111_v, X111);
    Iarray(X111_w, X111);
    Iarray(X111_p, X111);
    Iarray(X111_q, X111);
    Iarray(X111_r, X111);

    Iarray(X195_id, X195);
    Iarray(X195_type, X195);
    Darray(X195_a, X195);
    Darray(X195_lambda, X195);
    Darray(X195_f, X195);
    Darray(X195_tramp, X195);

    Iarray(X191_id, X191);
    Iarray(X191_port, X191);

    Iarray(X192_id, X192);
    Darray(X192_t, X192);
    Darray(X192_x, X192);
    Darray(X192_y, X192);
    Darray(X192_z, X192);

    Iarray(X193_id, X193);
    Darray(X193_U, X193);
    Darray(X193_b, X193);
    Darray(X193_D, X193);
    Darray(X193_the, X193);

    Iarray(X200_id, X200);
    Darray(X200_s, X200);
    Darray(X200_k, X200);
    Darray(X200_w, X200);

    Iarray(X201_id, X201);
    Darray(X201_u, X201);
    Darray(X201_d, X201);

    Iarray(X202_id, X202);
    Darray(X202_u, X202);
    Darray(X202_d, X202);

    Iarray(X203_id, X203);
    Darray(X203_s, X203);

    Iarray(X204_id, X204);
    Darray(X204_t, X204);

    Iarray(X208_id, X208);
    Darray(X208_k, X208);

    Iarray(X209_id, X209);
    Darray(X209_c, X209);

    Iarray(X194_id, X194);
    Iarray(X194_n, X194);
    Darray(X194_d, X194);

    Iarray(X199_id, X199);
    Darray(X199_t, X199);
    Darray(X199_f, X199);
    Darray(X199_a, X199);
    Darray(X199_b, X199);
    Darray(X199_ts, X199);

    Darray(X110_xs, X110);
    Darray(X110_ys, X110);
    Darray(X110_zs, X110);
    Darray(X110_xe, X110);
    Darray(X110_ye, X110);
    Darray(X110_ze, X110);

    Darray(X163_x1, X163);
    Darray(X163_y1, X163);
    Darray(X163_z1, X163);
    Darray(X163_x2, X163);
    Darray(X163_y2, X163);
    Darray(X163_z2, X163);
    Darray(X163_x3, X163);
    Darray(X163_y3, X163);
    Darray(X163_z3, X163);
    Darray(X163_x4, X163);
    Darray(X163_y4, X163);
    Darray(X163_z4, X163);
    Darray(X163_x5, X163);
    Darray(X163_y5, X163);
    Darray(X163_z5, X163);
    Darray(X163_x6, X163);
    Darray(X163_y6, X163);
    Darray(X163_z6, X163);

    Darray(X164_x1, X164);
    Darray(X164_y1, X164);
    Darray(X164_z1, X164);
    Darray(X164_x2, X164);
    Darray(X164_y2, X164);
    Darray(X164_z2, X164);
    Darray(X164_x3, X164);
    Darray(X164_y3, X164);
    Darray(X164_z3, X164);
    Darray(X164_x4, X164);
    Darray(X164_y4, X164);
    Darray(X164_z4, X164);
    Darray(X164_x5, X164);
    Darray(X164_y5, X164);
    Darray(X164_z5, X164);
    Darray(X164_x6, X164);
    Darray(X164_y6, X164);
    Darray(X164_z6, X164);
    Darray(X164_x7, X164);
    Darray(X164_y7, X164);
    Darray(X164_z7, X164);
    Darray(X164_x8, X164);
    Darray(X164_y8, X164);
    Darray(X164_z8, X164);

    if(X311 > 0)
    {
        Darray(X311_xs, X311);
        Darray(X311_ys, X311);
        Darray(X311_zs, X311);
        Darray(X311_xe, X311);
        Darray(X311_ye, X311);
        Darray(X311_ze, X311);

        Darray(X311_w, X311);
        Darray(X311_rho_c, X311);
        Darray(X311_EA, X311);
        Darray(X311_d, X311);
        Darray(X311_l, X311);
        Darray(X311_H, X311);
        Darray(X311_P, X311);
        Darray(X311_facT, X311);

        Darray(X314_T, X311);
        Darray(X315_t, X311);

        p->mooring_count = X311;
    }
    else
    {
        Darray(X311_xs, X312);
        Darray(X311_ys, X312);
        Darray(X311_zs, X312);
        Darray(X311_xe, X312);
        Darray(X311_ye, X312);
        Darray(X311_ze, X312);

        Darray(X312_k, X312);
        Darray(X312_T0, X312);

        Darray(X314_T, X312);
        Darray(X315_t, X312);

        p->mooring_count = X312;
    }

    if(X321 > 0)
    {
        Iarray(X320_type, X320);

        Darray(X321_Sn, X321);
        Darray(X321_d, X321);
        Darray(X321_lambda, X321);
        Darray(X321_dk, X321);
        Darray(X321_rho, X321);
        Darray(X321_nd, X321);
        Darray(X321_nl, X321);

        Darray(X322_D, X321);
        Darray(X322_L, X321);
        Darray(X322_x0, X321);
        Darray(X322_y0, X321);
        Darray(X322_z0, X321);
        Darray(X322_phi, X321);
        Darray(X322_theta, X321);
        Darray(X322_psi, X321);

        p->net_count = X321;
    }

    Darray(X324_x, X324);
    Darray(X324_y, X324);
    Darray(X324_z, X324);

    if(Z11 > 0)
    {
        Darray(Z11_x, Z11);
        Darray(Z11_y, Z11);
        Darray(Z11_z, Z11);
        Darray(Z11_l, Z11);
        Darray(Z11_w, Z11);
        Darray(Z11_t, Z11);
        Darray(Z11_rho, Z11);
        Darray(Z11_e, Z11);
        Darray(Z11_ix, Z11);
        Darray(Z11_iy, Z11);
        Darray(Z11_iz, Z11);
        Darray(Z11_nu, Z11);
        Darray(Z11_n, Z11);

        p->FSI_count = Z11;
    }

    int countA581 = 0;
    int countA583 = 0;
    int countA584 = 0;
    int countA585 = 0;
    int countA586 = 0;
    int countA587 = 0;
    int countA588 = 0;
    int countA589 = 0;
    int countB71 = 0;
    int countB106 = 0;
    int countB107 = 0;
    int countB108 = 0;
    int countB500 = 0;
    int countB501 = 0;
    int countB502 = 0;
    int countB504 = 0;
    int countB520 = 0;
    int countB521 = 0;
    int countB524 = 0;
    int countB510 = 0;
    int countB511 = 0;
    int countB514 = 0;
    int countB515 = 0;
    int countB523 = 0;
    int countB505 = 0;
    int countB513 = 0;
    int countB525 = 0;
    int countB522 = 0;
    int countB202 = 0;
    int countB210 = 0;
    int countB212 = 0;
    int countB213 = 0;
    int countB214 = 0;
    int countB215 = 0;
    int countB217 = 0;
    int countB218 = 0;
    int countB219 = 0;
    int countB240 = 0;
    int countB270 = 0;
    int countB274 = 0;
    int countB281 = 0;
    int countB282 = 0;
    int countB291 = 0;
    int countB310 = 0;
    int countB321 = 0;
    int countB322 = 0;
    int countB411 = 0;
    int countB412 = 0;
    int countB413 = 0;
    int countB414 = 0;
    int countB415 = 0;
    int countB416 = 0;
    int countB417 = 0;
    int countB418 = 0;
    int countB421 = 0;
    int countB422 = 0;
    int countB440 = 0;
    int countB441 = 0;
    int countB442 = 0;
    int countC75 = 0;
    int countF70 = 0;
    int countF71 = 0;
    int countF72 = 0;
    int countG10 = 0;
    int countG54 = 0;
    int countG11 = 0;
    int countG15 = 0;
    int countG16 = 0;
    int countA760 = 0;
    int countA611 = 0;
    int countA612 = 0;
    int countA722 = 0;
    int countA725 = 0;
    int countA726 = 0;
    int countF112 = 0;
    int countF113 = 0;
    int countF114 = 0;
    int countF115 = 0;
    int countF369 = 0;
    int countF370 = 0;
    int countF371 = 0;
    int countF374 = 0;
    int countF375 = 0;
    int countF378 = 0;
    int countF379 = 0;
    int countF390 = 0;
    int countF391 = 0;
    int countF394 = 0;
    int countF395 = 0;
    int countF398 = 0;
    int countF399 = 0;
    int countP35 = 0;
    int countP50 = 0;
    int countR40 = 0;
    int countR41 = 0;
    int countP51 = 0;
    int countP52 = 0;
    int countP56 = 0;
    int countP58 = 0;
    int countP61 = 0;
    int countP62 = 0;
    int countP63 = 0;
    int countP115 = 0;
    int countP64 = 0;
    int countP65 = 0;
    int countP66 = 0;
    int countP67 = 0;
    int countP68 = 0;
    int countP69 = 0;
    int countP167 = 0;
    int countP168 = 0;
    int countP198 = 0;
    int countP193 = 0;
    int countP81 = 0;
    int countP85 = 0;
    int countP88 = 0;
    int countP83 = 0;
    int countP84 = 0;
    int countP121 = 0;
    int countP123 = 0;
    int countP124 = 0;
    int countP125 = 0;
    int countP133 = 0;
    int countP134 = 0;
    int countP140 = 0;
    int countP144 = 0;
    int countP145 = 0;
    int countP146 = 0;
    int countP147 = 0;
    int countP148 = 0;
    int countP184 = 0;
    int countP185 = 0;
    int countP186 = 0;
    int countP194 = 0;
    int countP195 = 0;
    int countP230 = 0;
    int countP240 = 0;
    int countP351 = 0;
    int countP352 = 0;
    int countQ61 = 0;
    int countQ73 = 0;
    int countQ110 = 0;
    int countQ111 = 0;
    int countS51 = 0;
    int countS73 = 0;
    int countS74 = 0;
    int countS76 = 0;
    int countS216 = 0;
    int countS75 = 0;
    int countW41 = 0;
    int countW147 = 0;
    int countW148 = 0;
    int countW151 = 0;
    int countW152 = 0;
    int countW153 = 0;
    int countX102 = 0;
    int countX110 = 0;
    int countX111 = 0;
    int countX195 = 0;
    int countX191 = 0;
    int countX192 = 0;
    int countX193 = 0;
    int countX200 = 0;
    int countX201 = 0;
    int countX202 = 0;
    int countX203 = 0;
    int countX204 = 0;
    int countX208 = 0;
    int countX209 = 0;
    int countX194 = 0;
    int countX199 = 0;
    int countX163 = 0;
    int countX164 = 0;
    int countX311 = 0;
    int countX312 = 0;
    int countX320 = 0;
    int countX321 = 0;
    int countX322 = 0;
    int countX324 = 0;
    int countZ11 = 0;
    int countL21 = 0;
    int countL22 = 0;
    int countL23 = 0;

    count = 0;

    control.open("ctrl.txt", ios_base::in);
    while(!control.eof())
    {
        control >> c;
        if(c == '/')
            control.ignore(1000, '\n');
        else
        {
            switch(c)
            {
            case 'A':
                control >> numint;
                switch(numint)
                {
                case 611:
                    control >> A611_z[countA611] >> A611_c[countA611];
                    ++countA611;
                    clear(c, numint);
                    break;
                case 612:
                    control >> A612_z[countA612] >> A612_c[countA612];
                    ++countA612;
                    clear(c, numint);
                    break;
                case 760:
                    control >> A760_x[countA760] >> A760_y[countA760];
                    p->XYin(A760_x[countA760], A760_y[countA760]);
                    ++countA760;
                    clear(c, numint);
                    break;
                case 722:
                    control >> A722_xs[countA722] >> A722_ys[countA722] >> A722_xe[countA722] >> A722_ye[countA722] >> A722_kt[countA722] >> A722_kr[countA722] >> A722_zc[countA722];
                    p->XYin(A722_xs[countA722], A722_ys[countA722]);
                    p->XYin(A722_xe[countA722], A722_ye[countA722]);
                    ++countA722;
                    clear(c, numint);
                    break;
                case 725:
                    control >> A725_n[countA725] >> A725_t[countA725] >> A725_a[countA725] >> A725_b[countA725] >> A725_c[countA725];
                    ++countA725;
                    clear(c, numint);
                    break;
                case 726:
                    control >> A726_n[countA726] >> A726_p[countA726];
                    ++countA726;
                    clear(c, numint);
                    break;
                case 581:
                    control >> A581_xs[countA581] >> A581_xe[countA581] >> A581_ys[countA581] >> A581_ye[countA581] >> A581_zs[countA581] >> A581_ze[countA581];
                    p->XYin(A581_xs[countA581], A581_ys[countA581]);
                    p->XYin(A581_xe[countA581], A581_ye[countA581]);
                    ++countA581;
                    clear(c, numint);
                    break;
                case 583:
                    control >> A583_xc[countA583] >> A583_zc[countA583] >> A583_ys[countA583] >> A583_ye[countA583] >> A583_r[countA583];
                    xtemp = A583_xc[countA583];
                    p->XYin(xtemp, A583_ys[countA583]);
                    p->XYin(A583_xc[countA583], A583_ye[countA583]);
                    ++countA583;
                    clear(c, numint);
                    break;
                case 584:
                    control >> A584_xc[countA584] >> A584_yc[countA584] >> A584_zs[countA584] >> A584_ze[countA584] >> A584_r[countA584];
                    p->XYin(A584_xc[countA584], A584_yc[countA584]);
                    ++countA584;
                    clear(c, numint);
                    break;
                case 585:
                    control >> A585_xm1[countA585] >> A585_ym1[countA585] >> A585_zm1[countA585] >> A585_r1[countA585] >> A585_xm2[countA585] >> A585_ym2[countA585] >> A585_zm2[countA585] >> A585_r2[countA585];
                    p->XYin(A585_xm1[countA585], A585_ym1[countA585]);
                    p->XYin(A585_xm2[countA585], A585_ym2[countA585]);
                    ++countA585;
                    clear(c, numint);
                    break;
                case 586:
                    control >> A586_xm[countA586] >> A586_ym[countA586] >> A586_zm[countA586] >> A586_r[countA586];
                    p->XYin(A586_xm[countA586], A586_ym[countA586]);
                    ++countA586;
                    clear(c, numint);
                    break;
                case 587:
                    control >> A587_xs[countA587] >> A587_xe[countA587] >> A587_ys[countA587] >> A587_ye[countA587] >> A587_zs[countA587] >> A587_ze[countA587];
                    p->XYin(A587_xs[countA587], A587_ys[countA587]);
                    p->XYin(A587_xe[countA587], A587_xe[countA587]);
                    ++countA587;
                    clear(c, numint);
                    break;
                case 588:
                    control >> A588_xs[countA588] >> A588_xe[countA588] >> A588_ys[countA588] >> A588_ye[countA588] >> A588_zs[countA588] >> A588_ze[countA588];
                    p->XYin(A588_xs[countA588], A588_xe[countA588]);
                    p->XYin(A588_xe[countA588], A588_ye[countA588]);
                    ++countA588;
                    clear(c, numint);
                    break;
                case 589:
                    control >> A589_xs[countA589] >> A589_xe[countA589] >> A589_ys[countA589] >> A589_ye[countA589] >> A589_zs[countA589] >> A589_ze[countA589];
                    p->XYin(A589_xs[countA589], A589_ys[countA589]);
                    p->XYin(A589_xe[countA589], A589_ye[countA589]);
                    ++countA589;
                    clear(c, numint);
                    break;
                }
                break;

            case 'B':
                control >> numint;
                switch(numint)
                {
                case 71:
                    control >> B71_val[countB71] >> B71_dist[countB71] >> B71_b[countB71] >> B71_x[countB71] >> B71_y[countB71];
                    ++countB71;
                    clear(c, numint);
                    break;
                case 106:
                    control >> B106_b[countB106] >> B106_x[countB106] >> B106_y[countB106];
                    p->XYin(B106_x[countB106], B106_y[countB106]);
                    ++countB106;
                    clear(c, numint);
                    break;
                case 107:
                    control >> B107_xs[countB107] >> B107_xe[countB107] >> B107_ys[countB107] >> B107_ye[countB107] >> B107_d[countB107];
                    p->XYin(B107_xs[countB107], B107_ys[countB107]);
                    p->XYin(B107_xe[countB107], B107_ye[countB107]);
                    ++countB107;
                    clear(c, numint);
                    break;
                case 108:
                    control >> B108_xs[countB108] >> B108_xe[countB108] >> B108_ys[countB108] >> B108_ye[countB108] >> B108_d[countB108];
                    p->XYin(B108_xs[countB108], B108_ys[countB108]);
                    p->XYin(B108_xe[countB108], B108_ye[countB108]);
                    ++countB108;
                    clear(c, numint);
                    break;
                case 500:
                    control >> B500_id[countB500] >> B500_type[countB500] >> B500_H[countB500] >> B500_T[countB500];
                    ++countB500;
                    clear(c, numint);
                    break;
                case 501:
                    control >> B501_id[countB501] >> B501_dir[countB501] >> B501_phase[countB501] >> B501_ts[countB501] >> B501_te[countB501] >> B501_tramp[countB501];
                    ++countB501;
                    clear(c, numint);
                    break;
                case 502:
                    control >> B502_id[countB502] >> B502_x[countB502] >> B502_y[countB502];
                    ++countB502;
                    clear(c, numint);
                    break;
                case 504:
                    control >> B504_id[countB504] >> B504_seed[countB504];
                    ++countB504;
                    clear(c, numint);
                    break;
                case 520:
                    control >> B520_id[countB520] >> B520_method[countB520] >> B520_prio[countB520];
                    ++countB520;
                    clear(c, numint);
                    break;
                case 521:
                    control >> B521_id[countB521] >> B521_edge[countB521] >> B521_s0[countB521] >> B521_s1[countB521] >> B521_w[countB521];
                    ++countB521;
                    clear(c, numint);
                    break;
                case 524:
                    control >> B524_id[countB524] >> B524_src[countB524];
                    ++countB524;
                    clear(c, numint);
                    break;
                case 510:
                    control >> B510_id[countB510] >> B510_mode[countB510] >> B510_dir[countB510] >> B510_tramp[countB510];
                    ++countB510;
                    clear(c, numint);
                    break;
                case 511:
                    control >> B511_id[countB511] >> B511_a[countB511] >> B511_T[countB511] >> B511_phase[countB511];
                    ++countB511;
                    clear(c, numint);
                    break;
                case 514:
                    control >> B514_id[countB514] >> B514_eta0[countB514] >> B514_U[countB514] >> B514_V[countB514];
                    ++countB514;
                    clear(c, numint);
                    break;
                case 515:
                    control >> B515_id[countB515] >> B515_x0[countB515] >> B515_y0[countB515] >> B515_href[countB515];
                    p->XYin(B515_x0[countB515], B515_y0[countB515]);
                    ++countB515;
                    clear(c, numint);
                    break;
                case 523:
                    control >> B523_id[countB523] >> B523_bg[countB523];
                    ++countB523;
                    clear(c, numint);
                    break;
                case 505:
                    control >> B505_id[countB505] >> B505_frame[countB505];
                    ++countB505;
                    clear(c, numint);
                    break;
                case 513:
                    control >> B513_id[countB513] >> B513_profile[countB513] >> B513_par[countB513];
                    ++countB513;
                    clear(c, numint);
                    break;
                case 525:
                    control >> B525_id[countB525] >> B525_Q[countB525] >> B525_tramp[countB525];
                    ++countB525;
                    clear(c, numint);
                    break;
                case 522:
                    control >> B522_id[countB522] >> B522_b[countB522];
                    ++countB522;
                    clear(c, numint);
                    break;
                case 202:
                    control >> B202_t[countB202] >> B202_n[countB202] >> B202_d50[countB202] >> B202_alpha[countB202] >> B202_beta[countB202];
                    ++countB202;
                    clear(c, numint);
                    break;
                case 210:
                    control >> B210_xs[countB210] >> B210_xe[countB210] >> B210_ys[countB210] >> B210_ye[countB210] >> B210_zs[countB210] >> B210_ze[countB210];
                    p->XYin(B210_xs[countB210], B210_ys[countB210]);
                    p->XYin(B210_xe[countB210], B210_ye[countB210]);
                    ++countB210;
                    clear(c, numint);
                    break;
                case 212:
                    control >> B212_xc[countB212] >> B212_zc[countB212] >> B212_ys[countB212] >> B212_ye[countB212] >> B212_r[countB212];
                    xtemp = B212_xc[countB212];
                    p->XYin(xtemp, B212_ys[countB212]);
                    p->XYin(B212_xc[countB212], B212_ye[countB212]);
                    ++countB212;
                    clear(c, numint);
                    break;
                case 213:
                    control >> B213_xc[countB213] >> B213_yc[countB213] >> B213_zs[countB213] >> B213_ze[countB213] >> B213_r[countB213];
                    p->XYin(B213_xc[countB213], B213_yc[countB213]);
                    ++countB213;
                    clear(c, numint);
                    break;
                case 214:
                    control >> B214_xm1[countB214] >> B214_ym1[countB214] >> B214_zm1[countB214] >> B214_r1[countB214] >> B214_xm2[countB214] >> B214_ym2[countB214] >> B214_zm2[countB214] >> B214_r2[countB214];
                    p->XYin(B214_xm1[countB214], B214_ym1[countB214]);
                    p->XYin(B214_xm2[countB214], B214_ym2[countB214]);
                    ++countB214;
                    clear(c, numint);
                    break;
                case 215:
                    control >> B215_xm[countB215] >> B215_ym[countB215] >> B215_zm[countB215] >> B215_r[countB215];
                    p->XYin(B215_xm[countB215], B215_ym[countB215]);
                    ++countB215;
                    clear(c, numint);
                    break;
                case 217:
                    control >> B217_xs[countB217] >> B217_xe[countB217] >> B217_ys[countB217] >> B217_ye[countB217] >> B217_zs[countB217] >> B217_ze[countB217];
                    p->XYin(B217_xs[countB217], B217_ys[countB217]);
                    p->XYin(B217_xe[countB217], B217_ye[countB217]);
                    ++countB217;
                    clear(c, numint);
                    break;
                case 218:
                    control >> B218_xs[countB218] >> B218_xe[countB218] >> B218_ys[countB218] >> B218_ye[countB218] >> B218_zs[countB218] >> B218_ze[countB218];
                    p->XYin(B218_xs[countB218], B218_ys[countB218]);
                    p->XYin(B218_xe[countB218], B218_ye[countB218]);
                    ++countB218;
                    clear(c, numint);
                    break;
                case 219:
                    control >> B219_xs[countB219] >> B219_xe[countB219] >> B219_ys[countB219] >> B219_ye[countB219] >> B219_zs[countB219] >> B219_ze[countB219];
                    p->XYin(B219_xs[countB219], B219_ys[countB219]);
                    p->XYin(B219_xe[countB219], B219_ye[countB219]);
                    ++countB219;
                    clear(c, numint);
                    break;
                case 240:
                    control >> B240_C[countB240] >> B240_D[countB240] >> B240_xs[countB240] >> B240_xe[countB240] >> B240_ys[countB240] >> B240_ye[countB240] >> B240_zs[countB240] >> B240_ze[countB240];
                    p->XYin(B240_xs[countB240], B240_ys[countB240]);
                    p->XYin(B240_xe[countB240], B240_ye[countB240]);
                    ++countB240;
                    clear(c, numint);
                    break;
                case 270:
                    control >> B270_xs[countB270] >> B270_xe[countB270] >> B270_ys[countB270] >> B270_ye[countB270] >> B270_zs[countB270] >> B270_ze[countB270] >> B270_n[countB270] >> B270_d50[countB270] >> B270_alpha[countB270] >> B270_beta[countB270];
                    p->XYin(B270_xs[countB270], B270_ys[countB270]);
                    p->XYin(B270_xe[countB270], B270_ye[countB270]);
                    ++countB270;
                    clear(c, numint);
                    break;
                case 274:
                    control >> B274_xc[countB274] >> B274_yc[countB274] >> B274_zs[countB274] >> B274_ze[countB274] >> B274_r[countB274] >> B274_n[countB274] >> B274_d50[countB274] >> B274_alpha[countB274] >> B274_beta[countB274];
                    p->XYin(B274_xc[countB274], B274_yc[countB274]);
                    ++countB274;
                    clear(c, numint);
                    break;
                case 281:
                    control >> B281_xs[countB281] >> B281_xe[countB281] >> B281_ys[countB281] >> B281_ye[countB281] >> B281_zs[countB281] >> B281_ze[countB281] >> B281_n[countB281] >> B281_d50[countB281] >> B281_alpha[countB281] >> B281_beta[countB281];
                    p->XYin(B281_xs[countB281], B281_ys[countB281]);
                    p->XYin(B281_xe[countB281], B281_ye[countB281]);
                    ++countB281;
                    clear(c, numint);
                    break;
                case 282:
                    control >> B282_xs[countB282] >> B282_xe[countB282] >> B282_ys[countB282] >> B282_ye[countB282] >> B282_zs[countB282] >> B282_ze[countB282] >> B282_n[countB282] >> B282_d50[countB282] >> B282_alpha[countB282] >> B282_beta[countB282];
                    p->XYin(B282_xs[countB282], B282_ys[countB282]);
                    p->XYin(B282_xe[countB282], B282_ye[countB282]);
                    ++countB282;
                    clear(c, numint);
                    break;
                case 291:
                    control >> B291_xs[countB291] >> B291_xe[countB291] >> B291_ys[countB291] >> B291_ye[countB291] >> B291_zs[countB291] >> B291_ze[countB291] >> B291_d[countB291] >> B291_n[countB291] >> B291_d50[countB291] >> B291_alpha[countB291] >> B291_beta[countB291];
                    p->XYin(B291_xs[countB291], B291_ys[countB291]);
                    p->XYin(B291_xe[countB291], B291_ye[countB291]);
                    ++countB291;
                    clear(c, numint);
                    break;
                case 310:
                    control >> B310_xs[countB310] >> B310_xe[countB310] >> B310_ys[countB310] >> B310_ye[countB310] >> B310_zs[countB310] >> B310_ze[countB310] >> B310_N[countB310] >> B310_D[countB310] >> B310_Cd[countB310];
                    p->XYin(B310_xs[countB310], B310_ys[countB310]);
                    p->XYin(B310_xe[countB310], B310_ye[countB310]);
                    ++countB310;
                    clear(c, numint);
                    break;
                case 321:
                    control >> B321_xs[countB321] >> B321_xe[countB321] >> B321_ys[countB321] >> B321_ye[countB321] >> B321_zs[countB321] >> B321_ze[countB321] >> B321_N[countB321] >> B321_D[countB321] >> B321_Cd[countB321];
                    p->XYin(B321_xs[countB321], B310_ys[countB310]);
                    p->XYin(B321_xe[countB321], B310_ye[countB310]);
                    ++countB321;
                    clear(c, numint);
                    break;
                case 322:
                    control >> B322_xs[countB322] >> B322_xe[countB322] >> B322_ys[countB322] >> B322_ye[countB322] >> B322_zs[countB322] >> B322_ze[countB322] >> B322_N[countB322] >> B322_D[countB322] >> B322_Cd[countB322];
                    p->XYin(B322_xs[countB322], B322_ys[countB322]);
                    p->XYin(B322_xe[countB322], B322_ye[countB322]);
                    ++countB322;
                    clear(c, numint);
                    break;
                case 411:
                    control >> B411_ID[countB411] >> B411_Q[countB411];
                    ++countB411;
                    clear(c, numint);
                    break;
                case 412:
                    control >> B412_ID[countB412] >> B412_pressBC[countB412];
                    ++countB412;
                    clear(c, numint);
                    break;
                case 413:
                    control >> B413_ID[countB413] >> B413_h[countB413];
                    ++countB413;
                    clear(c, numint);
                    break;
                case 414:
                    control >> B414_ID[countB414] >> B414_Uio[countB414];
                    ++countB414;
                    clear(c, numint);
                    break;
                case 415:
                    control >> B415_ID[countB415] >> B415_U[countB415] >> B415_V[countB415] >> B415_W[countB415];
                    ++countB415;
                    clear(c, numint);
                    break;
                case 416:
                    control >> B416_ID[countB416] >> B416_alpha[countB416];
                    ++countB416;
                    clear(c, numint);
                    break;
                case 417:
                    control >> B417_ID[countB417] >> B417_Nx[countB417] >> B417_Ny[countB417] >> B417_Nz[countB417];
                    ++countB417;
                    clear(c, numint);
                    break;
                case 418:
                    control >> B418_ID[countB418] >> B418_pio[countB418];
                    ++countB418;
                    clear(c, numint);
                    break;
                case 421:
                    control >> B421_ID[countB421] >> B421_Q[countB421];
                    ++countB421;
                    clear(c, numint);
                    break;
                case 422:
                    control >> B422_ID[countB422] >> B422_FSF[countB422];
                    ++countB422;
                    clear(c, numint);
                    break;
                case 440:
                    control >> B440_ID[countB440] >> B440_face[countB440] >> B440_xs[countB440] >> B440_xe[countB440] >> B440_ys[countB440] >> B440_ye[countB440];
                    p->XYin(B440_xs[countB440], B440_ys[countB440]);
                    p->XYin(B440_xe[countB440], B440_ye[countB440]);
                    ++countB440;
                    clear(c, numint);
                    break;
                case 441:
                    control >> B441_ID[countB441] >> B441_face[countB441] >> B441_xs[countB441] >> B441_xe[countB441] >> B441_ys[countB441] >> B441_ye[countB441] >> B441_zs[countB441] >> B441_ze[countB441];
                    p->XYin(B441_xs[countB441], B441_ys[countB441]);
                    p->XYin(B441_xe[countB441], B441_ye[countB441]);
                    ++countB441;
                    clear(c, numint);
                    break;
                case 442:
                    control >> B442_ID[countB442] >> B442_face[countB442] >> B442_xm[countB442] >> B442_ym[countB442] >> B442_zm[countB442] >> B442_r[countB442];
                    p->XYin(B442_xm[countB442], B442_ym[countB442]);
                    ++countB442;
                    clear(c, numint);
                    break;
                }
                break;

            case 'C':
                control >> numint;
                switch(numint)
                {
                case 75:
                    control >> C75_x[countC75] >> C75_z[countC75] >> C75_a[countC75] >> C75_s[countC75] >> C75_l[countC75] >> C75_v[countC75];
                    C75_x[countC75] = p->Xin(C75_x[countC75], 0.0);
                    ++countC75;
                    clear(c, numint);
                    break;
                }
                break;

            case 'F':
                control >> numint;
                switch(numint)
                {
                case 70:
                    control >> F70_xs[countF70] >> F70_xe[countF70] >> F70_ys[countF70] >> F70_ye[countF70] >> F70_zs[countF70] >> F70_ze[countF70];
                    p->XYin(F70_xs[countF70], F70_ys[countF70]);
                    p->XYin(F70_xe[countF70], F70_ye[countF70]);
                    ++countF70;
                    clear(c, numint);
                    break;
                case 71:
                    control >> F71_xs[countF71] >> F71_xe[countF71] >> F71_ys[countF71] >> F71_ye[countF71] >> F71_zs[countF71] >> F71_ze[countF71];
                    p->XYin(F71_xs[countF71], F71_ys[countF71]);
                    p->XYin(F71_xe[countF71], F71_ye[countF71]);
                    ++countF71;
                    clear(c, numint);
                    break;
                case 72:
                    control >> F72_xs[countF72] >> F72_xe[countF72] >> F72_ys[countF72] >> F72_ye[countF72] >> F72_h[countF72];
                    p->XYin(F72_xs[countF72], F72_ys[countF72]);
                    p->XYin(F72_xe[countF72], F72_ye[countF72]);
                    ++countF72;
                    clear(c, numint);
                    break;
                case 112:
                    control >> F112_xs[countF112] >> F112_xe[countF112] >> F112_ys[countF112] >> F112_ye[countF112] >> F112_zs[countF112] >> F112_ze[countF112];
                    p->XYin(F112_xs[countF112], F112_ys[countF112]);
                    p->XYin(F112_xe[countF112], F112_ye[countF112]);
                    ++countF112;
                    clear(c, numint);
                    break;
                case 113:
                    control >> F113_xs[countF113] >> F113_xe[countF113] >> F113_ys[countF113] >> F113_ye[countF113] >> F113_zs[countF113] >> F113_ze[countF113];
                    p->XYin(F113_xs[countF113], F113_ys[countF113]);
                    p->XYin(F113_xe[countF113], F113_ye[countF113]);
                    ++countF113;
                    clear(c, numint);
                    break;
                case 114:
                    control >> F114_xs[countF114] >> F114_xe[countF114] >> F114_ys[countF114] >> F114_ye[countF114] >> F114_zs[countF114] >> F114_ze[countF114];
                    p->XYin(F114_xs[countF114], F114_ys[countF114]);
                    p->XYin(F114_xe[countF114], F114_ye[countF114]);
                    ++countF114;
                    clear(c, numint);
                    break;
                case 115:
                    control >> F115_xs[countF115] >> F115_xe[countF115] >> F115_ys[countF115] >> F115_ye[countF115] >> F115_zs[countF115] >> F115_ze[countF115];
                    p->XYin(F115_xs[countF115], F115_ys[countF115]);
                    p->XYin(F115_xe[countF115], F115_ye[countF115]);
                    ++countF115;
                    clear(c, numint);
                    break;
                case 369:
                    control >> F369_x[countF369] >> F369_z[countF369] >> F369_a[countF369] >> F369_s[countF369] >> F369_l[countF369] >> F369_v[countF369];
                    F369_x[countF369] = p->Xin(F369_x[countF369], 0.0);
                    ++countF369;
                    clear(c, numint);
                    break;
                case 370:
                    control >> F370_xs[countF370] >> F370_xe[countF370] >> F370_ys[countF370] >> F370_ye[countF370] >> F370_zs[countF370] >> F370_ze[countF370];
                    p->XYin(F370_xs[countF370], F370_ys[countF370]);
                    p->XYin(F370_xe[countF370], F370_ye[countF370]);
                    ++countF370;
                    clear(c, numint);
                    break;
                case 371:
                    control >> F371_xs[countF371] >> F371_xe[countF371] >> F371_ys[countF371] >> F371_ye[countF371] >> F371_zs[countF371] >> F371_ze[countF371];
                    p->XYin(F371_xs[countF371], F371_ys[countF371]);
                    p->XYin(F371_xe[countF371], F371_ye[countF371]);
                    ++countF371;
                    clear(c, numint);
                    break;
                case 374:
                    control >> F374_xc[countF374] >> F374_zc[countF374] >> F374_r[countF374];
                    F374_xc[countF374] = p->Xin(F374_xc[countF374], 0.0);
                    ++countF374;
                    clear(c, numint);
                    break;
                case 375:
                    control >> F375_xc[countF375] >> F375_zc[countF375] >> F375_r[countF375];
                    F375_xc[countF375] = p->Xin(F375_xc[countF375], 0.0);
                    ++countF375;
                    clear(c, numint);
                    break;
                case 378:
                    control >> F378_xc[countF378] >> F378_yc[countF378] >> F378_zc[countF378] >> F378_r[countF378];
                    p->XYin(F378_xc[countF378], F378_yc[countF378]);
                    ++countF378;
                    clear(c, numint);
                    break;
                case 379:
                    control >> F379_xc[countF379] >> F379_yc[countF379] >> F379_zc[countF379] >> F379_r[countF379];
                    p->XYin(F379_xc[countF379], F379_yc[countF379]);
                    ++countF379;
                    clear(c, numint);
                    break;
                case 390:
                    control >> F390_xs[countF390] >> F390_xe[countF390] >> F390_ys[countF390] >> F390_ye[countF390] >> F390_zs[countF390] >> F390_ze[countF390];
                    p->XYin(F390_xs[countF390], F390_ys[countF390]);
                    p->XYin(F390_xe[countF390], F390_ye[countF390]);
                    ++countF390;
                    clear(c, numint);
                    break;
                case 391:
                    control >> F391_xs[countF391] >> F391_xe[countF391] >> F391_ys[countF391] >> F391_ye[countF391] >> F391_zs[countF391] >> F391_ze[countF391];
                    p->XYin(F391_xs[countF391], F391_ys[countF391]);
                    p->XYin(F391_xe[countF391], F391_ye[countF391]);
                    ++countF391;
                    clear(c, numint);
                    break;
                case 394:
                    control >> F394_xc[countF394] >> F394_zc[countF394] >> F394_r[countF394];
                    F394_xc[countF394] = p->Xin(F394_xc[countF394], 0.0);
                    ++countF394;
                    clear(c, numint);
                    break;
                case 395:
                    control >> F395_xc[countF395] >> F395_zc[countF395] >> F395_r[countF395];
                    F395_xc[countF395] = p->Xin(F395_xc[countF395], 0.0);
                    ++countF395;
                    clear(c, numint);
                    break;
                case 398:
                    control >> F398_xc[countF398] >> F398_yc[countF398] >> F398_zc[countF398] >> F398_r[countF398];
                    p->XYin(F398_xc[countF398], F398_yc[countF398]);
                    ++countF398;
                    clear(c, numint);
                    break;
                case 399:
                    control >> F399_xc[countF399] >> F399_yc[countF399] >> F399_zc[countF399] >> F399_r[countF399];
                    p->XYin(F399_xc[countF399], F399_yc[countF399]);
                    ++countF399;
                    clear(c, numint);
                    break;
                }
                break;

            case 'G':
                control >> numint;
                switch(numint)
                {
                case 54:
                    control >> G54_b[countG54] >> G54_t[countG54] >> G54_v[countG54];
                    ++countG54;
                    clear(c, numint);
                    break;
                case 10:
                    control >> G10_xs[countG10] >> G10_xe[countG10] >> G10_ys[countG10] >> G10_ye[countG10];
                    p->XYin(G10_xs[countG10], G10_ys[countG10]);
                    p->XYin(G10_xe[countG10], G10_ye[countG10]);
                    ++countG10;
                    clear(c, numint);
                    break;
                case 11:
                    control >> G11_xs[countG11] >> G11_xe[countG11] >> G11_ys[countG11] >> G11_ye[countG11];
                    p->XYin(G11_xs[countG11], G11_ys[countG11]);
                    p->XYin(G11_xe[countG11], G11_ye[countG11]);
                    ++countG11;
                    clear(c, numint);
                    break;
                case 15:
                    control >> G15_xs[countG15] >> G15_xe[countG15] >> G15_ys[countG15] >> G15_ye[countG15] >> G15_zs[countG15] >> G15_ze[countG15];
                    p->XYin(G15_xs[countG15], G15_ys[countG15]);
                    p->XYin(G15_xe[countG15], G15_ye[countG15]);
                    ++countG15;
                    clear(c, numint);
                    break;
                case 16:
                    control >> G16_l[countG16] >> G16_xs[countG16] >> G16_xe[countG16] >> G16_ys[countG16] >> G16_ye[countG16] >> G16_zs[countG16] >> G16_ze[countG16];
                    p->XYin(G16_xs[countG16], G16_ys[countG16]);
                    p->XYin(G16_xe[countG16], G16_ye[countG16]);
                    ++countG16;
                    clear(c, numint);
                    break;
                }
                break;

            case 'L':
                control >> numint;
                switch(numint)
                {
                case 21:
                    for(int qn = 0; qn < 9; ++qn)
                        control >> L21_val[9 * countL21 + qn];
                    ++countL21;
                    clear(c, numint);
                    break;
                case 22:
                    for(int qn = 0; qn < 12; ++qn)
                        control >> L22_val[12 * countL22 + qn];
                    ++countL22;
                    clear(c, numint);
                    break;
                case 23:
                    for(int qn = 0; qn < 12; ++qn)
                        control >> L23_val[12 * countL23 + qn];
                    ++countL23;
                    clear(c, numint);
                    break;
                }
                break;

            case 'P':
                control >> numint;
                switch(numint)
                {
                case 35:
                    control >> P35_ts[countP35] >> P35_te[countP35] >> P35_dt[countP35];
                    ++countP35;
                    clear(c, numint);
                    break;
                case 50:
                    control >> P50_x[countP50] >> P50_y[countP50];
                    p->XYin(P50_x[countP50], P50_y[countP50]);
                    ++countP50;
                    clear(c, numint);
                    break;
                case 51:
                    control >> P51_x[countP51] >> P51_y[countP51];
                    p->XYin(P51_x[countP51], P51_y[countP51]);
                    ++countP51;
                    clear(c, numint);
                    break;
                case 52:
                    control >> P52_y[countP52];
                    P52_y[countP52] = p->Yin(0.0, P52_y[countP52]);
                    ++countP52;
                    clear(c, numint);
                    break;
                case 56:
                    control >> P56_x[countP56];
                    P56_x[countP56] = p->Xin(P56_x[countP56], 0.0);
                    ++countP56;
                    clear(c, numint);
                    break;
                case 58:
                    control >> P58_x[countP58] >> P58_y[countP58] >> P58_T[countP58];
                    p->XYin(P58_x[countP58], P58_y[countP58]);
                    ++countP58;
                    clear(c, numint);
                    break;
                case 61:
                    control >> P61_x[countP61] >> P61_y[countP61] >> P61_z[countP61];
                    p->XYin(P61_x[countP61], P61_y[countP61]);
                    ++countP61;
                    clear(c, numint);
                    break;
                case 62:
                    control >> P62_xs[countP62] >> P62_xe[countP62] >> P62_ys[countP62] >> P62_ye[countP62] >> P62_zs[countP62] >> P62_ze[countP62];
                    p->XYin(P62_xs[countP62], P62_ys[countP62]);
                    p->XYin(P62_xe[countP62], P62_ye[countP62]);
                    ++countP62;
                    clear(c, numint);
                    break;
                case 63:
                    control >> P63_x[countP63] >> P63_y[countP63];
                    p->XYin(P63_x[countP63], P63_y[countP63]);
                    ++countP63;
                    clear(c, numint);
                    break;
                case 115:
                    control >> P115_x[countP115] >> P115_y[countP115];
                    p->XYin(P115_x[countP115], P115_y[countP115]);
                    ++countP115;
                    clear(c, numint);
                    break;
                case 64:
                    control >> P64_x[countP64] >> P64_y[countP64] >> P64_z[countP64];
                    p->XYin(P64_x[countP64], P64_y[countP64]);
                    ++countP64;
                    clear(c, numint);
                    break;
                case 65:
                    control >> P65_x[countP65] >> P65_y[countP65] >> P65_z[countP65];
                    p->XYin(P65_x[countP65], P65_y[countP65]);
                    ++countP65;
                    clear(c, numint);
                    break;
                case 66:
                    control >> P66_x[countP66] >> P66_y[countP66] >> P66_z[countP66];
                    p->XYin(P66_x[countP66], P66_y[countP66]);
                    ++countP66;
                    clear(c, numint);
                    break;
                case 67:
                    control >> P67_x[countP67] >> P67_y[countP67];
                    p->XYin(P67_x[countP67], P67_y[countP67]);
                    ++countP67;
                    clear(c, numint);
                    break;
                case 68:
                    control >> P68_x[countP68] >> P68_y[countP68];
                    p->XYin(P68_x[countP68], P68_y[countP68]);
                    ++countP68;
                    clear(c, numint);
                    break;
                case 69:
                    control >> P69_x[countP69] >> P69_y[countP69];
                    p->XYin(P69_x[countP69], P69_y[countP69]);
                    ++countP69;
                    clear(c, numint);
                    break;
                case 83:
                    control >> P83_x[countP83] >> P83_y[countP83] >> P83_D[countP83];
                    p->XYin(P83_x[countP83], P83_y[countP83]);
                    ++countP83;
                    clear(c, numint);
                    break;
                case 84:
                    control >> P84_x[countP84] >> P84_y[countP84] >> P84_D[countP84];
                    p->XYin(P84_x[countP84], P84_y[countP84]);
                    ++countP84;
                    clear(c, numint);
                    break;
                case 81:
                    control >> P81_xs[countP81] >> P81_xe[countP81] >> P81_ys[countP81] >> P81_ye[countP81] >> P81_zs[countP81] >> P81_ze[countP81];
                    p->XYin(P81_xs[countP81], P81_ys[countP81]);
                    p->XYin(P81_xe[countP81], P81_ye[countP81]);
                    ++countP81;
                    clear(c, numint);
                    break;
                case 85:
                    control >> P85_x[countP85] >> P85_y[countP85] >> P85_r[countP85] >> P85_cd[countP85] >> P85_cm[countP85];
                    p->XYin(P85_x[countP85], P85_y[countP85]);
                    ++countP85;
                    clear(c, numint);
                    break;
                case 88:
                    control >> P88_x[countP88] >> P88_y[countP88];
                    p->XYin(P88_x[countP88], P88_y[countP88]);
                    ++countP88;
                    clear(c, numint);
                    break;
                case 121:
                    control >> P121_x[countP121] >> P121_y[countP121];
                    p->XYin(P121_x[countP121], P121_y[countP121]);
                    ++countP121;
                    clear(c, numint);
                    break;
                case 123:
                    control >> P123_y[countP123];
                    P123_y[countP123] = p->Yin(0.0, P123_y[countP123]);
                    ++countP123;
                    clear(c, numint);
                    break;
                case 124:
                    control >> P124_x[countP124];
                    P124_x[countP124] = p->Xin(P124_x[countP124], 0.0);
                    ++countP124;
                    clear(c, numint);
                    break;
                case 125:
                    control >> P125_x[countP125] >> P125_y[countP125];
                    p->XYin(P125_x[countP125], P125_y[countP125]);
                    ++countP125;
                    clear(c, numint);
                    break;
                case 133:
                    control >> P133_y[countP133];
                    P133_y[countP133] = p->Yin(0.0, P133_y[countP133]);
                    ++countP133;
                    clear(c, numint);
                    break;
                case 134:
                    control >> P134_y[countP134];
                    P134_y[countP134] = p->Yin(0.0, P134_y[countP134]);
                    ++countP134;
                    clear(c, numint);
                    break;
                case 140:
                    control >> P140_x[countP140] >> P140_y[countP140];
                    p->XYin(P140_x[countP140], P140_y[countP140]);
                    ++countP140;
                    clear(c, numint);
                    break;
                case 144:
                    control >> P144_xs[countP144] >> P144_xe[countP144] >> P144_ys[countP144] >> P144_ye[countP144] >> P144_n[countP144];
                    p->XYin(P144_xs[countP144], P144_ys[countP144]);
                    p->XYin(P144_xe[countP144], P144_ye[countP144]);
                    ++countP144;
                    clear(c, numint);
                    break;
                case 145:
                    control >> P145_xs[countP145] >> P145_xe[countP145] >> P145_ys[countP145] >> P145_ye[countP145] >> P145_n[countP145] >> P145_tbegin[countP145] >> P145_tend[countP145];
                    p->XYin(P145_xs[countP145], P145_ys[countP145]);
                    p->XYin(P145_xe[countP145], P145_ye[countP145]);
                    ++countP145;
                    clear(c, numint);
                    break;
                case 146:
                    control >> P146_y[countP146] >> P146_tbegin[countP146] >> P146_tend[countP146];
                    P146_y[countP146] = p->Yin(0.0, P146_y[countP146]);
                    ++countP146;
                    clear(c, numint);
                    break;
                case 147:
                    control >> P147_x[countP147] >> P147_tbegin[countP147] >> P147_tend[countP147];
                    P147_x[countP147] = p->Xin(P147_x[countP147], 0.0);
                    ++countP147;
                    clear(c, numint);
                    break;
                case 148:
                    control >> P148_x[countP148] >> P148_y[countP148] >> P148_tbegin[countP148] >> P148_tend[countP148];
                    p->XYin(P148_x[countP148], P148_y[countP148]);
                    ++countP148;
                    clear(c, numint);
                    break;
                case 167:
                    control >> P167_x[countP167];
                    P167_x[countP167] = p->Xin(P167_x[countP167], 0.0);
                    ++countP167;
                    clear(c, numint);
                    break;
                case 168:
                    control >> P168_x[countP168] >> P168_zs[countP168] >> P168_ze[countP168];
                    P168_x[countP168] = p->Xin(P168_x[countP168], 0.0);
                    ++countP168;
                    clear(c, numint);
                    break;
                case 184:
                    control >> P184_its[countP184] >> P184_ite[countP184] >> P184_dit[countP184];
                    ++countP184;
                    clear(c, numint);
                    break;
                case 185:
                    control >> P185_ts[countP185] >> P185_te[countP185] >> P185_dt[countP185];
                    ++countP185;
                    clear(c, numint);
                    break;
                case 186:
                    control >> P186_tstart[countP186] >> P186_tend[countP186];
                    ++countP186;
                    clear(c, numint);
                    break;
                case 198:
                    control >> P198_x[countP198] >> P198_y[countP198];
                    p->XYin(P198_x[countP198], P198_y[countP198]);
                    ++countP198;
                    clear(c, numint);
                    break;
                case 193:
                    control >> P193_x[countP193] >> P193_y[countP193];
                    p->XYin(P193_x[countP193], P193_y[countP193]);
                    ++countP193;
                    clear(c, numint);
                    break;
                case 194:
                    control >> P194_its[countP194] >> P194_ite[countP194] >> P194_dit[countP194];
                    ++countP194;
                    clear(c, numint);
                    break;
                case 195:
                    control >> P195_ts[countP195] >> P195_te[countP195] >> P195_dt[countP195];
                    ++countP195;
                    clear(c, numint);
                    break;
                case 230:
                    control >> P230_x[countP230];
                    P230_x[countP230] = p->Xin(P230_x[countP230], 0.0);
                    ++countP230;
                    clear(c, numint);
                    break;
                case 240:
                    control >> P240_x[countP240];
                    P240_x[countP240] = p->Xin(P240_x[countP240], 0.0);
                    ++countP240;
                    clear(c, numint);
                    break;
                case 351:
                    control >> P351_x[countP351] >> P351_y[countP351];
                    p->XYin(P351_x[countP351], P351_y[countP351]);
                    ++countP351;
                    clear(c, numint);
                    break;
                case 352:
                    control >> P352_x[countP352] >> P352_y[countP352];
                    p->XYin(P352_x[countP352], P352_y[countP352]);
                    ++countP352;
                    clear(c, numint);
                    break;
                }
                break;

            case 'Q':
                control >> numint;
                switch(numint)
                {
                case 61:
                    control >> Q61_x[countQ61] >> Q61_y[countQ61] >> Q61_z[countQ61] >> Q61_i[countQ61];
                    ++countQ61;
                    clear(c, numint);
                    break;
                case 73:
                    control >> Q73_val[countQ73] >> Q73_dist[countQ73] >> Q73_b[countQ73] >> Q73_x[countQ73] >> Q73_y[countQ73];
                    ++countQ73;
                    clear(c, numint);
                    break;
                case 110:
                    control >> Q110_xs[countQ110] >> Q110_xe[countQ110] >> Q110_ys[countQ110] >> Q110_ye[countQ110] >> Q110_zs[countQ110] >> Q110_ze[countQ110];
                    ++countQ110;
                    clear(c, numint);
                    break;
                case 111:
                    control >> Q111_xs[countQ111] >> Q111_xe[countQ111] >> Q111_ys[countQ111] >> Q111_ye[countQ111] >> Q111_zs[countQ111] >> Q111_ze[countQ111];
                    ++countQ111;
                    clear(c, numint);
                    break;
                }
                break;

            case 'R':
                control >> numint;
                switch(numint)
                {
                case 40:
                    control >> R40_ID[countR40] >> R40_x[countR40] >> R40_y[countR40] >> R40_Q[countR40];
                    p->XYin(R40_x[countR40], R40_y[countR40]);
                    ++countR40;
                    clear(c, numint);
                    break;
                case 41:
                    control >> R41_ID[countR41];
                    ++countR41;
                    clear(c, numint);
                    break;
                }
                break;

            case 'S':
                control >> numint;
                switch(numint)
                {
                case 51:
                    control >> S51_d[countS51] >> S51_fa[countS51] >> S51_fs[countS51];
                    ++countS51;
                    clear(c, numint);
                    break;
                case 73:
                    control >> S73_val[countS73] >> S73_dist[countS73] >> S73_b[countS73] >> S73_x[countS73] >> S73_y[countS73];
                    ++countS73;
                    clear(c, numint);
                    break;
                case 74:
                    control >> S74_xs[countS74] >> S74_xe[countS74] >> S74_ys[countS74] >> S74_ye[countS74];
                    ++countS74;
                    clear(c, numint);
                    break;
                case 76:
                    control >> S76_xs[countS76] >> S76_xe[countS76] >> S76_ys[countS76] >> S76_ye[countS76];
                    ++countS76;
                    clear(c, numint);
                    break;
                case 75:
                    control >> S75_x[countS75] >> S75_dist[countS75];
                    ++countS75;
                    clear(c, numint);
                    break;
                case 216:
                    control >> S216_x[countS216] >> S216_y[countS216] >> S216_z[countS216];
                    ++countS216;
                    clear(c, numint);
                    break;
                }
                break;

            case 'W':
                control >> numint;
                switch(numint)
                {
                case 41:
                    control >> W41_xc[countW41] >> W41_yc[countW41] >> W41_zs[countW41] >> W41_ze[countW41] >> W41_vel[countW41] >> W41_beta[countW41];
                    p->XYin(W41_xc[countW41], W41_yc[countW41]);
                    ++countW41;
                    clear(c, numint);
                    break;
                case 147:
                    control >> W147_xs[countW147] >> W147_xe[countW147] >> W147_ys[countW147] >> W147_ye[countW147] >> W147_zs[countW147] >> W147_ze[countW147];
                    p->XYin(W147_xs[countW147], W147_ys[countW147]);
                    p->XYin(W147_xe[countW147], W147_ye[countW147]);
                    ++countW147;
                    clear(c, numint);
                    break;
                case 148:
                    control >> W148_x1[countW148] >> W148_z1[countW148] >> W148_x2[countW148] >> W148_z2[countW148] >> W148_x3[countW148] >> W148_z3[countW148];
                    W148_x1[countW148] = p->Xin(W148_x1[countW148], 0.0);
                    W148_x2[countW148] = p->Xin(W148_x2[countW148], 0.0);
                    W148_x3[countW148] = p->Xin(W148_x3[countW148], 0.0);
                    ++countW148;
                    clear(c, numint);
                    break;
                case 151:
                    control >> W151_xs[countW151] >> W151_xe[countW151] >> W151_ys[countW151] >> W151_ye[countW151] >> W151_z[countW151];
                    p->XYin(W151_xs[countW151], W151_ys[countW151]);
                    p->XYin(W151_xe[countW151], W151_ye[countW151]);
                    ++countW151;
                    clear(c, numint);
                    break;
                case 152:
                    control >> W152_xs[countW152] >> W152_xe[countW152] >> W152_ys[countW152] >> W152_ye[countW152] >> W152_d[countW152];
                    p->XYin(W152_xs[countW152], W152_ys[countW152]);
                    p->XYin(W152_xe[countW152], W152_ye[countW152]);
                    ++countW152;
                    clear(c, numint);
                    break;
                case 153:
                    control >> W153_xc[countW153] >> W153_yc[countW153] >> W153_Lx[countW153] >> W153_Ly[countW153] >> W153_T[countW153];
                    p->XYin(W153_xc[countW153], W153_yc[countW153]);
                    ++countW153;
                    clear(c, numint);
                    break;
                }
                break;

            case 'X':
                control >> numint;
                switch(numint)
                {
                case 102:
                    control >> X102_u[countX102] >> X102_v[countX102] >> X102_w[countX102];
                    ++countX102;
                    clear(c, numint);
                    break;
                case 110:
                    control >> X110_xs[countX110] >> X110_xe[countX110] >> X110_ys[countX110] >> X110_ye[countX110] >> X110_zs[countX110] >> X110_ze[countX110];
                    p->XYin(X110_xs[countX110], X110_ys[countX110]);
                    p->XYin(X110_xe[countX110], X110_ye[countX110]);
                    ++countX110;
                    clear(c, numint);
                    break;
                case 111:
                    control >> X111_id[countX111] >> X111_u[countX111] >> X111_v[countX111] >> X111_w[countX111] >> X111_p[countX111] >> X111_q[countX111] >> X111_r[countX111];
                    ++countX111;
                    clear(c, numint);
                    break;
                case 195:
                    control >> X195_id[countX195] >> X195_type[countX195] >> X195_a[countX195] >> X195_lambda[countX195] >> X195_f[countX195] >> X195_tramp[countX195];
                    ++countX195;
                    clear(c, numint);
                    break;
                case 191:
                    control >> X191_id[countX191] >> X191_port[countX191];
                    ++countX191;
                    clear(c, numint);
                    break;
                case 192:
                    control >> X192_id[countX192] >> X192_t[countX192] >> X192_x[countX192] >> X192_y[countX192] >> X192_z[countX192];
                    p->XYin(X192_x[countX192], X192_y[countX192]);
                    ++countX192;
                    clear(c, numint);
                    break;
                case 193:
                    control >> X193_id[countX193] >> X193_U[countX193] >> X193_b[countX193] >> X193_D[countX193] >> X193_the[countX193];
                    ++countX193;
                    clear(c, numint);
                    break;
                case 200:
                    control >> X200_id[countX200] >> X200_s[countX200] >> X200_k[countX200] >> X200_w[countX200];
                    ++countX200;
                    clear(c, numint);
                    break;
                case 201:
                    control >> X201_id[countX201] >> X201_u[countX201] >> X201_d[countX201];
                    ++countX201;
                    clear(c, numint);
                    break;
                case 202:
                    control >> X202_id[countX202] >> X202_u[countX202] >> X202_d[countX202];
                    ++countX202;
                    clear(c, numint);
                    break;
                case 203:
                    control >> X203_id[countX203] >> X203_s[countX203];
                    ++countX203;
                    clear(c, numint);
                    break;
                case 204:
                    control >> X204_id[countX204] >> X204_t[countX204];
                    ++countX204;
                    clear(c, numint);
                    break;
                case 208:
                    control >> X208_id[countX208] >> X208_k[countX208];
                    ++countX208;
                    clear(c, numint);
                    break;
                case 209:
                    control >> X209_id[countX209] >> X209_c[countX209];
                    ++countX209;
                    clear(c, numint);
                    break;
                case 194:
                    control >> X194_id[countX194] >> X194_n[countX194] >> X194_d[countX194];
                    ++countX194;
                    clear(c, numint);
                    break;
                case 199:
                    control >> X199_id[countX199] >> X199_t[countX199] >> X199_f[countX199] >> X199_a[countX199] >> X199_b[countX199] >> X199_ts[countX199];
                    ++countX199;
                    clear(c, numint);
                    break;
                case 163:
                    control >> X163_x1[countX163] >> X163_y1[countX163] >> X163_z1[countX163] >> X163_x2[countX163] >> X163_y2[countX163] >> X163_z2[countX163] >> X163_x3[countX163] >> X163_y3[countX163] >> X163_z3[countX163] >> X163_x4[countX163] >> X163_y4[countX163] >> X163_z4[countX163] >> X163_x5[countX163] >> X163_y5[countX163] >> X163_z5[countX163] >> X163_x6[countX163] >> X163_y6[countX163] >> X163_z6[countX163];
                    p->XYin(X163_x1[countX163], X163_y1[countX163]);
                    p->XYin(X163_x2[countX163], X163_y2[countX163]);
                    p->XYin(X163_x3[countX163], X163_y3[countX163]);
                    p->XYin(X163_x4[countX163], X163_y4[countX163]);
                    p->XYin(X163_x5[countX163], X163_y5[countX163]);
                    p->XYin(X163_x6[countX163], X163_y6[countX163]);
                    ++countX163;
                    clear(c, numint);
                    break;
                case 164:
                    control >> X164_x1[countX164] >> X164_y1[countX164] >> X164_z1[countX164] >> X164_x2[countX164] >> X164_y2[countX164] >> X164_z2[countX164] >> X164_x3[countX164] >> X164_y3[countX164] >> X164_z3[countX164] >> X164_x4[countX164] >> X164_y4[countX164] >> X164_z4[countX164] >> X164_x5[countX164] >> X164_y5[countX164] >> X164_z5[countX164] >> X164_x6[countX164] >> X164_y6[countX164] >> X164_z6[countX164] >> X164_x7[countX164] >> X164_y7[countX164] >> X164_z7[countX164] >> X164_x8[countX164] >> X164_y8[countX164] >> X164_z8[countX164];
                    p->XYin(X164_x1[countX164], X164_y1[countX164]);
                    p->XYin(X164_x2[countX164], X164_y2[countX164]);
                    p->XYin(X164_x3[countX164], X164_y3[countX164]);
                    p->XYin(X164_x4[countX164], X164_y4[countX164]);
                    p->XYin(X164_x5[countX164], X164_y5[countX164]);
                    p->XYin(X164_x6[countX164], X164_y6[countX164]);
                    p->XYin(X164_x7[countX164], X164_y7[countX164]);
                    p->XYin(X164_x8[countX164], X164_y8[countX164]);
                    ++countX164;
                    clear(c, numint);
                    break;
                case 311:
                    control >> X311_xs[countX311] >> X311_xe[countX311] >> X311_ys[countX311] >> X311_ye[countX311] >> X311_zs[countX311] >> X311_ze[countX311] >> X311_w[countX311] >> X311_rho_c[countX311] >> X311_EA[countX311] >> X311_d[countX311] >> X311_l[countX311] >> X311_H[countX311] >> X311_P[countX311] >> X311_facT[countX311];
                    p->XYin(X311_xs[countX311], X311_ys[countX311]);
                    p->XYin(X311_xe[countX311], X311_ye[countX311]);
                    ++countX311;
                    clear(c, numint);
                    break;
                case 312:
                    control >> X311_xs[countX312] >> X311_xe[countX312] >> X311_ys[countX312] >> X311_ye[countX312] >> X311_zs[countX312] >> X311_ze[countX312] >> X312_k[countX312] >> X312_T0[countX312];
                    p->XYin(X311_xs[countX312], X311_ys[countX312]);
                    p->XYin(X311_xe[countX312], X311_ye[countX312]);
                    ++countX312;
                    clear(c, numint);
                    break;
                case 314:
                    for(int i = 0; i < p->mooring_count; i++)
                        control >> X314_T[i];

                    clear(c, numint);
                    break;
                case 315:
                    for(int i = 0; i < p->mooring_count; i++)
                        control >> X315_t[i];

                    clear(c, numint);
                    break;
                case 320:
                    control >> X320_type[countX320];
                    ++countX320;
                    clear(c, numint);
                    break;
                case 321:
                    control >> X321_Sn[countX321] >> X321_d[countX321] >> X321_lambda[countX321] >> X321_dk[countX321] >> X321_rho[countX321] >> X321_nd[countX321] >> X321_nl[countX321];
                    ++countX321;
                    clear(c, numint);
                    break;
                case 322:
                    control >> X322_D[countX322] >> X322_L[countX322] >> X322_x0[countX322] >> X322_y0[countX322] >> X322_z0[countX322] >> X322_phi[countX322] >> X322_theta[countX322] >> X322_psi[countX322];
                    p->XYin(X322_x0[countX322], X322_y0[countX322]);
                    ++countX322;
                    clear(c, numint);
                    break;
                case 324:
                    control >> X324_x[countX324] >> X324_y[countX324] >> X324_z[countX324];
                    p->XYin(X324_x[countX324], X324_y[countX324]);
                    ++countX324;
                    clear(c, numint);
                    break;
                }
                break;

            case 'Z':
                control >> numint;
                switch(numint)
                {
                case 11:
                    control >> Z11_x[countZ11] >> Z11_y[countZ11] >> Z11_z[countZ11] >> Z11_l[countZ11] >> Z11_w[countZ11] >> Z11_t[countZ11] >> Z11_rho[countZ11] >> Z11_e[countZ11] >> Z11_ix[countZ11] >> Z11_iy[countZ11] >> Z11_iz[countZ11] >> Z11_nu[countZ11] >> Z11_n[countZ11];
                    p->XYin(Z11_x[countZ11], Z11_y[countZ11]);
                    ++countZ11;
                    clear(c, numint);
                    break;
                case 12:
                    control >> Z12_cdx >> Z12_cdy >> Z12_cdz >> Z12_ckx >> Z12_cky >> Z12_ckz;
                    clear(c, numint);
                    break;
                }
                break;
            }

            ++count;

            if(count > 1e7)
            {
                missing_parameter();
            }
        }
    }

    control.close();

    // B 101 not given: FNPF wave generation from rest is switched on over B 102 wave periods (as B 101 1). The full sea at
    // t = 0 in the relaxation zones is a shock: a directional JONSWAP sea (Hs 10.4 m, Tp 17.7 s) next to a beach zone
    // stopped the run within 0.4-1.5 s (RK3 and theta-Robin, at any time step; validation FNPF Breaking/05). An explicit
    // B 101 0 keeps the impulsive start; an initialised field or a restart starts without a ramp.
    if(B101 == -1)
        B101 = (A10 == 3 && B90 > 0 && I12 == 0 && I30 == 0 && I40 == 0 && I45 == 0) ? 1 : 0;

    // G 7, G 14 not given: SFLOW with mesh refinement decides in sflow_amr (it knows the multi-block grid), all other
    // models and SFLOW without refinement keep one time step for all levels and the patches row by row
    if(!(A10 == 2 && G1 > 0))
    {
        if(G7 < 0)
            G7 = 0;
        if(G14 < 0)
            G14 = 0;
    }

    // S 68: sediment fractions from the grading curve
    if(S68 > 0)
    {
        if(nS51_lines > 0 && p->mpirank == 0)
            cout << "ctrl.txt: S 68 is set, the fractions come from grading.dat and the S 51 lines are ignored" << endl;

        read_grading(p);
    }
}

// keys that are read for old ctrl.txt files but no longer used: the values are skipped with a warning
void control::retired_key(std::ifstream &control, lexer *p, char c, int numint)
{
    std::string rest;
    std::getline(control, rest);

    if(p->mpirank == 0)
        cout << "ctrl.txt: " << c << " " << numint << " is no longer used and is ignored" << endl;
}

void control::clear(char &b, int &j)
{
    b = 'a';
    j = 0;
}

void control::missing_parameter()
{
    std::cout << "\n"
              << "!!! missing input parameter in ctrl.txt !!!\n\n"
              << "!!! please check the REEF3D User Guide !!!\n\n\n"
              << std::endl;

    exit(1);
}