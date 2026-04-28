(* ============================================================== *)
(* Plan 7 M4: Complex Contour Method and Excitation Factors      *)
(* Paper I Sections 5-6: Direct reproduction using proven hp200  *)
(* approach from diagnostic_hp200.wl                              *)
(* ============================================================== *)

$pkgDir = FileNameJoin[{DirectoryName[$InputFileName] // DirectoryName, "packages"}];
Get[FileNameJoin[{$pkgDir, "KerrGeometry.wl"}]];
Get[FileNameJoin[{$pkgDir, "NewmanPenrose.wl"}]];
Get[FileNameJoin[{$pkgDir, "SpinWeightedHarmonics.wl"}]];
Get[FileNameJoin[{$pkgDir, "TeukolskyEquation.wl"}]];
Get[FileNameJoin[{$pkgDir, "TeukolskyRadial.wl"}]];
Get[FileNameJoin[{$pkgDir, "KerrQNM.wl"}]];
Get[FileNameJoin[{$pkgDir, "ModeCoupling.wl"}]];
Get[FileNameJoin[{$pkgDir, "HertzPotential.wl"}]];
Get[FileNameJoin[{$pkgDir, "SourceTerm.wl"}]];

passed = 0; failed = 0;
check[label_, test_] := If[TrueQ[test],
  passed++; Print["  PASS: ", label],
  failed++; Print["  FAIL: ", label]
];

(* ================================================================ *)
(* T4.1: Boundary condition structure verification                  *)
(* ================================================================ *)
Print["=== T4.1: Boundary conditions for R^(2) ===\n"];

Module[{omegaL, mL = 2, a = 0, rp = 2, rm = 0, sigP, r1, qnmData},
  qnmData = KerrQNMData[2, 2, 2, 0, 0];
  omegaL = qnmData["omega"];
  sigP = 2 omegaL;
  r1 = 3.0 - 30.0 I;

  Module[{xL, xQ, xQexpected},
    xL = Exp[I omegaL r1] (r1 - rp)^(-I sigP) (r1 - rm)^(2 I omegaL + I sigP);
    xQexpected = xL^2;
    xQ = Exp[2 I omegaL r1] (r1 - rp)^(-2 I sigP) (r1)^(2(2 I omegaL + I sigP));
    Print["  |X_Q - X_L^2| / |X_Q| = ", N[Abs[xQ - xQexpected]/Abs[xQ], 6]];
    check["X_Q = X_L^2 (Schwarzschild)", Abs[xQ - xQexpected]/Abs[xQ] < 10^-10];
  ];
];

(* ================================================================ *)
(* T4.2: QNM frequency and Leaver sum cross-check                  *)
(* ================================================================ *)
Print["\n=== T4.2: QNM frequency and Leaver sum ===\n"];

Module[{qnm, omegaL, lambdaL, aCoeffs, sumAn},
  qnm = KerrQNMData[2, 2, 2, 0, 0];
  omegaL = qnm["omega"];
  lambdaL = qnm["Alm"];
  Print["  omega_L = ", omegaL];
  check["Re[omega_L] ~ 0.3737", Abs[Re[omegaL] - 0.3737] < 0.002];
  check["Im[omega_L] ~ -0.0890", Abs[Im[omegaL] + 0.0890] < 0.002];

  aCoeffs = LeaverCoefficients[2, omegaL, 2, 0, lambdaL, 200];
  sumAn = Total[aCoeffs];
  Print["  |sum(a_n)| = ", N[Abs[sumAn], 6]];
  check["|sum(a_n)| > 0.1 and finite", 0.1 < Abs[sumAn] < 100];
];

(* ================================================================ *)
(* T4.3: Full Schwarzschild solver — direct hp200 approach          *)
(* Reproduces Paper I: |xi_{44}| = 0.137                           *)
(* Uses the proven method from diagnostic_hp200.wl                  *)
(* ================================================================ *)
Print["\n=== T4.3: Schwarzschild (2,2)->(4,4) via hp200 method ===\n"];

Module[{wp = 200, lL = 2, mL = 2, lQ = 4, mQ = 4, sP = 2, sC = -2,
  xR = 3, xL = 1, yMax = -30, yBot = -5,
  nPtsV = 60, nPtsH = 20, nLvr = 300,
  omegaL, lambdaL, omegaQ, lambdaQ,
  lvrHP, sumAn, cg1, cg2, R1Right, R1Bot, R1Left,
  QR, QB, QL, Eval, MhSpEC, xi44},

  (* Load high-precision QNM frequency *)
  omegaL = SetPrecision[
    Get[FileNameJoin[{$pkgDir // DirectoryName, "tests", "qnm_hp_value.m"}]], wp];
  lambdaL = SetPrecision[lL(lL+1) - sP(sP+1), wp];
  omegaQ = 2 omegaL;
  lambdaQ = SetPrecision[lQ(lQ+1) - sC(sC+1), wp];
  Print["  omega_L = ", N[omegaL, 20]];
  Print["  Precision = ", Round[Precision[omegaL]]];

  (* Leaver coefficients at hp *)
  Module[{schwA, schwB, schwG, beta0 = sP^2 - 1},
    schwA[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
    schwB[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - lL(lL+1) + beta0;
    schwG[n_, w_] := n^2 - 8 I w n - 16 w^2 - beta0 - 1;
    lvrHP = Table[SetPrecision[0, wp], {nLvr+1}];
    lvrHP[[1]] = SetPrecision[1, wp];
    lvrHP[[2]] = -schwB[0, omegaL]/schwA[0, omegaL];
    Do[lvrHP[[n+1]] = -(schwB[n-1, omegaL] lvrHP[[n]] +
      schwG[n-1, omegaL] lvrHP[[n-1]])/schwA[n-1, omegaL], {n, 2, nLvr}];
  ];
  sumAn = Total[lvrHP];
  Print["  |sum(a_n)| = ", N[Abs[sumAn], 10], " Prec=", Round[Precision[sumAn]]];

  (* Angular coupling at lower precision *)
  Module[{wpAng = 80, dth, normSq},
    dth = SetPrecision[10^(-26), wpAng];
    Module[{ldS, ldldS},
      ldS[n_, s_, l_, m_, th_] := Module[{f, fp, fm},
        f = SWSHYlmTheta[s, l, m, th]; fp = SWSHYlmTheta[s, l, m, th+dth];
        fm = SWSHYlmTheta[s, l, m, th-dth];
        (fp-fm)/(2 dth) - m Csc[th] f + n Cot[th] f];
      ldldS[n1_, n2_, s_, l_, m_, th_] := Module[{f, fp, fm},
        f = ldS[n2, s, l, m, th]; fp = ldS[n2, s, l, m, th+dth];
        fm = ldS[n2, s, l, m, th-dth];
        (fp-fm)/(2 dth) - m Csc[th] f + n1 Cot[th] f];
      normSq = NIntegrate[SWSHYlmTheta[-2, lQ, mQ, theta]^2 Sin[theta],
        {theta, 0, Pi}, WorkingPrecision -> wpAng, Method -> "GaussKronrod", MaxRecursion -> 30];
      cg1 = SetPrecision[NIntegrate[ldS[2, -2, lL, mL, theta]^2 SWSHYlmTheta[-2, lQ, mQ, theta] Sin[theta],
        {theta, 0, Pi}, WorkingPrecision -> wpAng, Method -> "GaussKronrod", MaxRecursion -> 30]/normSq, wp];
      cg2 = SetPrecision[NIntegrate[SWSHYlmTheta[-2, lL, mL, theta] ldldS[1, 2, -2, lL, mL, theta] *
        SWSHYlmTheta[-2, lQ, mQ, theta] Sin[theta],
        {theta, 0, Pi}, WorkingPrecision -> wpAng, Method -> "GaussKronrod", MaxRecursion -> 30]/normSq, wp];
    ];
    Print["  cg1 = ", N[cg1, 12], "  cg2 = ", N[cg2, 12]];
  ];

  (* Leaver series evaluator *)
  Module[{lvrEval},
    lvrEval[rVal_] := Module[{rp = 2, rm = 0, u, sigP, pf, sm, dsm, dudr, dlnPf,
        rHP = SetPrecision[rVal, wp]},
      u = (rHP - rp)/(rHP - rm); sigP = 2 omegaL;
      pf = Exp[I omegaL rHP] (rHP - rp)^(-I sigP) (rHP - rm)^(2 I omegaL + I sigP);
      sm = lvrHP[[nLvr+1]]; Do[sm = sm u + lvrHP[[n+1]], {n, nLvr-1, 0, -1}];
      dsm = nLvr lvrHP[[nLvr+1]]; Do[dsm = dsm u + n lvrHP[[n+1]], {n, nLvr-1, 1, -1}];
      dudr = (rm - rp)/(rHP - rm)^2;
      dlnPf = I omegaL + (-I sigP)/(rHP - rp) + (2 I omegaL + I sigP)/(rHP - rm);
      {pf sm, pf dlnPf sm + pf dsm dudr}
    ];

    (* Step 1: First-order solution on contour *)
    Print["\n  Step 1: First-order ODE..."];
    Module[{s1c = -(sP+1), fdM = SetPrecision[1/10, wp],
      xRp, xLp, yBp, yMp, R1bc, R1pbc},
      xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
      yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];

      {R1bc, R1pbc} = lvrEval[50];
      Print["  IC at r=50: |R1| = ", N[Abs[R1bc], 10]];

      Module[{v1},
        v1[r_] := Module[{dd = r^2 - 2 r, kk = r^2 omegaL},
          (kk^2 + 2 I sP (r-1) kk)/dd + 4 I sP omegaL r + lambdaL];

        Print["  Real axis: r=50 -> r=3..."];
        Module[{sol},
          sol = NDSolve[{RR1''[r] == s1c (2 r-2)/(r^2-2 r) RR1'[r] - RR1[r] v1[r]/(r^2-2 r),
            RR1[50] == R1bc, RR1'[50] == R1pbc}, RR1,
            {r, SetPrecision[2, wp]+1/10, SetPrecision[50, wp]+1/10},
            MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
          Module[{R1real = RR1 /. sol[[1]]},
            Print["  |R1(3)| = ", N[Abs[R1real[xRp]], 10]];

            Print["  Right vertical: r=3 -> r=3-30i..."];
            Module[{R1at3 = R1real[xRp], R1pat3 = R1real'[xRp], sol2},
              sol2 = NDSolve[{RR1''[y] == I s1c 2(xRp+I y-1)/((xRp+I y)^2-2(xRp+I y)) RR1'[y] +
                RR1[y] v1[xRp+I y]/((xRp+I y)^2-2(xRp+I y)),
                RR1[0] == R1at3, RR1'[0] == I R1pat3}, RR1,
                {y, yMp-fdM, fdM}, MaxSteps -> Infinity, WorkingPrecision -> wp,
                Method -> "StiffnessSwitching"];
              R1Right = RR1 /. sol2[[1]];
            ];
            Print["  |R1(3-30i)| = ", N[Abs[R1Right[yMp]], 10]];

            Print["  Horizontal: r=3-5i -> r=1-5i..."];
            Module[{h0 = R1Right[yBp], hp0 = -I R1Right'[yBp], sol3},
              sol3 = NDSolve[{RR1''[x] == s1c 2(x+I yBp-1)/((x+I yBp)^2-2(x+I yBp)) RR1'[x] -
                RR1[x] v1[x+I yBp]/((x+I yBp)^2-2(x+I yBp)),
                RR1[xRp] == h0, RR1'[xRp] == hp0}, RR1,
                {x, xLp-fdM, xRp+fdM}, MaxSteps -> Infinity, WorkingPrecision -> wp,
                Method -> "StiffnessSwitching"];
              R1Bot = RR1 /. sol3[[1]];
            ];
            Print["  |R1(1-5i)| = ", N[Abs[R1Bot[xLp]], 10]];

            Print["  Left vertical: r=1-5i -> r=1-30i..."];
            Module[{v0 = R1Bot[xLp], vp0 = I R1Bot'[xLp], sol4},
              sol4 = NDSolve[{RR1''[y] == I s1c 2(xLp+I y-1)/((xLp+I y)^2-2(xLp+I y)) RR1'[y] +
                RR1[y] v1[xLp+I y]/((xLp+I y)^2-2(xLp+I y)),
                RR1[yBp] == v0, RR1'[yBp] == vp0}, RR1,
                {y, yMp-fdM, yBp+fdM}, MaxSteps -> Infinity, WorkingPrecision -> wp,
                Method -> "StiffnessSwitching"];
              R1Left = RR1 /. sol4[[1]];
            ];
            Print["  |R1(1-30i)| = ", N[Abs[R1Left[yMp]], 10]];
          ];
        ];
      ];
    ];

    (* Step 2: Q(r) source term *)
    Print["\n  Step 2: Q(r) source term..."];
    Module[{ddagHP, qHP, rYg, bXg, lYg, xRp, xLp, yBp, yMp},
      xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
      yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];

      ddagHP[nMax_, s_, om_, lam_, R1Sol_, t0_, x0_, isV_] := Module[
        {hc = SetPrecision[1/200, wp], hW, stT, rSt, nSt, cI, p2, aV, bV, cR, cRp, Rv, Rpv, res},
        hW = nMax+3; stT = Table[SetPrecision[t0, wp]+j hc, {j, -hW, hW}];
        nSt = 2 hW+1; cI = hW+1;
        rSt = If[TrueQ[isV], Table[SetPrecision[x0, wp]+I t, {t, stT}],
          Table[t+I SetPrecision[x0, wp], {t, stT}]];
        Rv = R1Sol[SetPrecision[t0, wp]];
        Rpv = If[TrueQ[isV], -I R1Sol'[SetPrecision[t0, wp]], R1Sol'[SetPrecision[t0, wp]]];
        p2 = aV = bV = Table[SetPrecision[0, wp], nSt];
        Do[Module[{ri = rSt[[i]], kk, dd},
          kk = om ri^2; dd = ri^2 - 2 ri;
          p2[[i]] = I kk/dd + 4(ri-1)/dd;
          aV[[i]] = -(s+1)(2 ri-2)/dd;
          bV[[i]] = -((kk^2+2 I s (ri-1) kk)/dd + 4 I s om ri + lam)/dd;
        ], {i, nSt}];
        cR = Table[SetPrecision[1, wp], nSt]; cRp = Table[SetPrecision[0, wp], nSt];
        res = {Rv};
        Do[Module[{cw = hW+1-step, nR, nRp},
          nR = nRp = Table[SetPrecision[0, wp], nSt];
          Do[Module[{idx = cI+j},
            nR[[idx]] = (cR[[idx+1]]-cR[[idx-1]])/(2 hc) + cRp[[idx]] bV[[idx]] + p2[[idx]] cR[[idx]];
            nRp[[idx]] = cR[[idx]] + (cRp[[idx+1]]-cRp[[idx-1]])/(2 hc) + cRp[[idx]] aV[[idx]] + p2[[idx]] cRp[[idx]];
          ], {j, -(cw-1), cw-1}]; cR = nR; cRp = nRp;
          AppendTo[res, cR[[cI]] Rv + cRp[[cI]] Rpv];
        ], {step, 1, nMax}]; res];

      qHP[R1Sol_, t0_, x0_, isV_] := Module[{dArr, rC, a1v, a2v},
        dArr = ddagHP[6, sP, omegaL, lambdaL, R1Sol, t0, x0, isV];
        rC = If[TrueQ[isV], SetPrecision[x0, wp]+I SetPrecision[t0, wp],
          SetPrecision[t0, wp]+I SetPrecision[x0, wp]];
        a1v = SourceTerm`SourceA1[dArr, rC, rC];
        a2v = SourceTerm`SourceA2[dArr, rC, rC];
        a1v cg1 + a2v cg2];

      rYg = Table[SetPrecision[yBot + (yMax-yBot) j/nPtsV, wp], {j, nPtsV, 0, -1}];
      bXg = Table[SetPrecision[xR + (xL-xR) j/nPtsH, wp], {j, 0, nPtsH}];
      lYg = Table[SetPrecision[yBot + (yMax-yBot) j/nPtsV, wp], {j, 0, nPtsV}];

      Print["  Right Q (", Length[rYg], " pts)..."];
      QR = Table[qHP[R1Right, rYg[[i]], xR, True], {i, Length[rYg]}];
      Print["  Bottom Q (", Length[bXg], " pts)..."];
      QB = Table[qHP[R1Bot, bXg[[i]], yBot, False], {i, Length[bXg]}];
      Print["  Left Q (", Length[lYg], " pts)..."];
      QL = Table[qHP[R1Left, lYg[[i]], xL, True], {i, Length[lYg]}];

      (* Step 3: Second-order ODE *)
      Print["\n  Step 3: Second-order ODE..."];
      Module[{QRI, QBI, QLI, rp = 2, aQval, rA, rB, bcR, bcdR, bcL, bcdL,
        mHR, mHRp, mPR, mPRp, mHL, mHLp, mPL, mPLp, E1, E2},
        QRI = Interpolation[Transpose[{rYg, QR}], InterpolationOrder -> 3];
        QBI = Interpolation[Transpose[{bXg, QB}], InterpolationOrder -> 3];
        QLI = Interpolation[Transpose[{lYg, QL}], InterpolationOrder -> 3];
        rA = xRp + I yMp; rB = xLp + I yMp;
        aQval = 2 + rp + I lambdaQ/(2 omegaQ) - 8 I rp omegaL;

        Module[{sigP2 = 2 omegaL},
          Module[{xQfn, dxQfn},
            xQfn[r_] := Exp[2 I omegaL r] (r-rp)^(-2 I sigP2) r^(2(2 I omegaL+I sigP2));
            dxQfn[r_] := xQfn[r] 2(I omegaL + (-I sigP2)/(r-rp) + (2 I omegaL+I sigP2)/r);
            Module[{xQ, dxQ, dlt, gR, dgR},
              xQ = xQfn[rA]; dxQ = dxQfn[rA]; dlt = rA^2-2 rA;
              gR = (rA-rp) dlt xQ; dgR = dlt xQ + (rA-rp)(2 rA-2) xQ + (rA-rp) dlt dxQ;
              bcR = (1+aQval/rA) gR; bcdR = I((1+aQval/rA) dgR - aQval/rA^2 gR)];
            Module[{xQ, dxQ, dlt, gR, dgR},
              xQ = xQfn[rB]; dxQ = dxQfn[rB]; dlt = rB^2-2 rB;
              gR = (rB-rp) dlt xQ; dgR = dlt xQ + (rB-rp)(2 rB-2) xQ + (rB-rp) dlt dxQ;
              bcL = (1+aQval/rB) gR; bcdL = I((1+aQval/rB) dgR - aQval/rB^2 gR)];
          ];
        ];
        Print["  |BC_a| = ", N[Abs[bcR], 10], " |BC_b| = ", N[Abs[bcL], 10]];

        Module[{v2},
          v2[r_] := Module[{dd = r^2-2 r, kq = r^2 omegaQ},
            (kq^2 - 4 I kq (r-1))/dd - 8 I omegaQ r + lambdaQ];

          Print["  Right vertical ODE..."];
          Module[{dV, VV, homR2, partR2},
            dV[y_?NumericQ] := (xRp + I y)^2 - 2(xRp + I y);
            VV[y_?NumericQ] := v2[xRp + I y];
            homR2 = RR /. NDSolve[{RR''[y] == 2 I(xRp+I y-1)/dV[y] RR'[y] + RR[y] VV[y]/dV[y],
              RR[yMax] == bcR, RR'[yMax] == bcdR}, RR, {y, yBp, yMp},
              MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
            partR2 = RR /. NDSolve[{RR''[y] == -QRI[y]/dV[y] + 2 I(xRp+I y-1)/dV[y] RR'[y] + RR[y] VV[y]/dV[y],
              RR[yMax] == 0, RR'[yMax] == 0}, RR, {y, yBp, yMp},
              MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];

            Print["  Horizontal ODE..."];
            Module[{dH, VH, hB2, pB2},
              dH[x_?NumericQ] := (x+I yBp)^2 - 2(x+I yBp);
              VH[x_?NumericQ] := v2[x+I yBp];
              hB2 = RR /. NDSolve[{RR''[x] == 2(x+I yBp-1)/dH[x] RR'[x] - RR[x] VH[x]/dH[x],
                RR[xRp] == homR2[yBp], RR'[xRp] == -I homR2'[yBp]}, RR, {x, xLp, xRp},
                MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
              pB2 = RR /. NDSolve[{RR''[x] == QBI[x]/dH[x] + 2(x+I yBp-1)/dH[x] RR'[x] - RR[x] VH[x]/dH[x],
                RR[xRp] == partR2[yBp], RR'[xRp] == -I partR2'[yBp]}, RR, {x, xLp, xRp},
                MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
              mHR = hB2[xLp]; mHRp = I hB2'[xLp]; mPR = pB2[xLp]; mPRp = I pB2'[xLp]];

            Print["  Left vertical ODE..."];
            Module[{dV2, VV2, homL2, partL2},
              dV2[y_?NumericQ] := (xLp + I y)^2 - 2(xLp + I y);
              VV2[y_?NumericQ] := v2[xLp + I y];
              homL2 = RR /. NDSolve[{RR''[y] == 2 I(xLp+I y-1)/dV2[y] RR'[y] + RR[y] VV2[y]/dV2[y],
                RR[yMax] == bcL, RR'[yMax] == bcdL}, RR, {y, yBp, yMp},
                MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
              partL2 = RR /. NDSolve[{RR''[y] == -QLI[y]/dV2[y] + 2 I(xLp+I y-1)/dV2[y] RR'[y] + RR[y] VV2[y]/dV2[y],
                RR[yMax] == 0, RR'[yMax] == 0}, RR, {y, yBp, yMp},
                MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
              mHL = homL2[yBp]; mHLp = homL2'[yBp]; mPL = partL2[yBp]; mPLp = partL2'[yBp]];
          ];
        ];

        (* Step 4: Extract E *)
        Print["\n  Step 4: Excitation factor..."];
        E1 = (mPL - mPR)/(mHR - mHL);
        E2 = (mPLp - mPRp)/(mHRp - mHLp);
        Print["  E1 = ", N[E1, 15]];
        Print["  E2 = ", N[E2, 15]];
        Print["  |E1| = ", N[Abs[E1], 10], " |E2| = ", N[Abs[E2], 10]];
        Eval = (E1 + E2)/2;

        MhSpEC = Eval/(2 omegaL^6 sumAn^2);
        xi44 = MhSpEC / Sqrt[2 Pi];
        Print["\n  *** |M_h^SpEC| = ", N[Abs[MhSpEC], 10], " ***"];
        Print["  *** |xi_{44}| = ", N[Abs[xi44], 10], " ***"];
        Print["  *** Paper I target: 0.137 ***"];
        Print["  Relative error = ", N[Abs[Abs[xi44] - 0.137]/0.137, 6]];

        check["Excitation factor computed", NumericQ[Eval]];
        check["|xi_{44}| within 20% of 0.137", Abs[Abs[xi44]-0.137]/0.137 < 0.20];
        check["|xi_{44}| within 10% of 0.137", Abs[Abs[xi44]-0.137]/0.137 < 0.10];
      ];
    ];
  ];
];

(* === Summary === *)
Print["\n============================================"];
Print["  M4 Results: ", passed, " passed, ", failed, " failed"];
Print["============================================"];
