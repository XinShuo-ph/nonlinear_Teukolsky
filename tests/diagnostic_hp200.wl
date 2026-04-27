(* Full high-precision contour solver: Schwarzschild (2,2)->(4,4) at wp=200 *)
SetDirectory["/Users/bytedance/nonlinear_Teukolsky"];
Get["packages/KerrGeometry.wl"];
Get["packages/NewmanPenrose.wl"];
Get["packages/TeukolskyEquation.wl"];
Get["packages/TeukolskyRadial.wl"];
Get["packages/SpinWeightedHarmonics.wl"];
Get["packages/ModeCoupling.wl"];
Get["packages/SourceTerm.wl"];

wp = 200;
lL = 2; mL = 2; lQ = 4; mQ = 4; sP = 2; sC = -2;
xR = 3; xL = 1; yMax = -30; yBot = -5;
nPtsV = 60; nPtsH = 20;
nLvr = 300;
beta0 = sP^2 - 1;

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - lL(lL + 1) + beta0;
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - beta0 - 1;

(* ======================================================== *)
(* Step 0a: Load high-precision QNM from Newton result      *)
(* ======================================================== *)
Print["=== Step 0a: QNM frequency ==="];
omRaw = Get["tests/qnm_hp_value.m"];
omegaL = SetPrecision[omRaw, wp];
Print["  omega_L = ", N[omegaL, 30]];
Print["  Precision = ", Precision[omegaL]];
lambdaL = SetPrecision[lL(lL + 1) - sP(sP + 1), wp];
omegaQ = 2 omegaL;
lambdaQ = SetPrecision[lQ(lQ + 1) - sC(sC + 1), wp];
Print["  omega_Q = ", N[omegaQ, 30]];

(* ======================================================== *)
(* Step 0b: Angular coupling (at lower wp for speed)        *)
(* ======================================================== *)
Print["\n=== Step 0b: Angular coupling ==="];
Module[{wpAng = 80, dth, normSq, c1, c2},
  dth = SetPrecision[10^(-26), wpAng];
  ldS[n_, s_, l_, m_, th_] := Module[{f, fp, fm},
    f = SWSHYlmTheta[s, l, m, th]; fp = SWSHYlmTheta[s, l, m, th + dth];
    fm = SWSHYlmTheta[s, l, m, th - dth];
    (fp - fm)/(2 dth) - m Csc[th] f + n Cot[th] f];
  ldldS[n1_, n2_, s_, l_, m_, th_] := Module[{f, fp, fm},
    f = ldS[n2, s, l, m, th]; fp = ldS[n2, s, l, m, th + dth];
    fm = ldS[n2, s, l, m, th - dth];
    (fp - fm)/(2 dth) - m Csc[th] f + n1 Cot[th] f];
  normSq = NIntegrate[SWSHYlmTheta[-2, lQ, mQ, theta]^2 Sin[theta],
    {theta, 0, Pi}, WorkingPrecision -> wpAng, Method -> "GaussKronrod", MaxRecursion -> 30];
  c1 = NIntegrate[ldS[2, -2, lL, mL, theta]^2 SWSHYlmTheta[-2, lQ, mQ, theta] Sin[theta],
    {theta, 0, Pi}, WorkingPrecision -> wpAng, Method -> "GaussKronrod", MaxRecursion -> 30] / normSq;
  c2 = NIntegrate[SWSHYlmTheta[-2, lL, mL, theta] ldldS[1, 2, -2, lL, mL, theta] *
    SWSHYlmTheta[-2, lQ, mQ, theta] Sin[theta],
    {theta, 0, Pi}, WorkingPrecision -> wpAng, Method -> "GaussKronrod", MaxRecursion -> 30] / normSq;
  cg1 = SetPrecision[c1, wp];
  cg2 = SetPrecision[c2, wp];
  Print["  cg1 = ", N[cg1, 20], "  cg2 = ", N[cg2, 20]];
];

(* ======================================================== *)
(* Step 1: Leaver coefficients at HP                        *)
(* ======================================================== *)
Print["\n=== Step 1: Leaver coefficients ==="];
Module[{aCoeffs},
  aCoeffs = Table[SetPrecision[0, wp], {nLvr + 1}];
  aCoeffs[[1]] = SetPrecision[1, wp];
  aCoeffs[[2]] = -schwBeta[0, omegaL]/schwAlpha[0, omegaL];
  Do[aCoeffs[[n + 1]] = -(schwBeta[n - 1, omegaL] aCoeffs[[n]] +
    schwGamma[n - 1, omegaL] aCoeffs[[n - 1]])/schwAlpha[n - 1, omegaL], {n, 2, nLvr}];
  lvrHP = aCoeffs;
];
Print["  |a_100| = ", N[Abs[lvrHP[[101]]], 5], " Prec=", Round[Precision[lvrHP[[101]]]]];
Print["  |a_200| = ", N[Abs[lvrHP[[201]]], 5], " Prec=", Round[Precision[lvrHP[[201]]]]];
Print["  |a_300| = ", N[Abs[lvrHP[[301]]], 5], " Prec=", Round[Precision[lvrHP[[301]]]]];
sumAn = Total[lvrHP];
Print["  Sum = ", N[sumAn, 20], " Prec=", Round[Precision[sumAn]]];

lvrEval[rVal_?NumericQ] := Module[{rp = 2, rm = 0, u, sigP, pf, sm, dsm, dudr, dlnPf,
    rHP = SetPrecision[rVal, wp]},
  u = (rHP - rp)/(rHP - rm); sigP = 2 omegaL;
  pf = Exp[I omegaL rHP] (rHP - rp)^(-I sigP) (rHP - rm)^(2 I omegaL + I sigP);
  sm = lvrHP[[nLvr + 1]]; Do[sm = sm u + lvrHP[[n + 1]], {n, nLvr - 1, 0, -1}];
  dsm = nLvr lvrHP[[nLvr + 1]]; Do[dsm = dsm u + n lvrHP[[n + 1]], {n, nLvr - 1, 1, -1}];
  dudr = (rm - rp)/(rHP - rm)^2;
  dlnPf = I omegaL + (-I sigP)/(rHP - rp) + (2 I omegaL + I sigP)/(rHP - rm);
  {pf sm, pf dlnPf sm + pf dsm dudr}
];

(* ======================================================== *)
(* Step 2: First-order solution on contour                  *)
(* ======================================================== *)
Print["\n=== Step 2: First-order ODE ==="];
Module[{R1bc, R1pbc, s1c = -(sP + 1), fdM = SetPrecision[1/10, wp],
  xRp, xLp, yBp, yMp},
  xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
  yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];

  {R1bc, R1pbc} = lvrEval[50];
  Print["  IC at r=50: |R1| = ", N[Abs[R1bc], 10], " Prec=", Round[Precision[R1bc]]];

  v1[r_] := Module[{dd = r^2 - 2 r, kk = r^2 omegaL},
    (kk^2 + 2 I sP (r - 1) kk)/dd + 4 I sP omegaL r + lambdaL];

  Print["  r=50 -> r=3 (real axis)..."];
  Module[{sol},
    sol = NDSolve[{RR1''[r] == s1c (2 r - 2)/(r^2 - 2 r) RR1'[r] -
      RR1[r] v1[r]/(r^2 - 2 r),
      RR1[50] == R1bc, RR1'[50] == R1pbc},
      RR1, {r, SetPrecision[2, wp] + 1/10, SetPrecision[50, wp] + 1/10},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
    R1real = RR1 /. sol[[1]];
  ];
  Print["  |R1(3)| = ", N[Abs[R1real[xRp]], 10], " Prec=", Round[Precision[R1real[xRp]]]];

  Print["  r=3 -> r=3-30i (downward)..."];
  Module[{R1at3 = R1real[xRp], R1pat3 = R1real'[xRp], sol},
    sol = NDSolve[{
      RR1''[y] == I s1c 2(xRp + I y - 1)/((xRp + I y)^2 - 2(xRp + I y)) RR1'[y] +
        RR1[y] v1[xRp + I y]/((xRp + I y)^2 - 2(xRp + I y)),
      RR1[0] == R1at3,
      RR1'[0] == I R1pat3},
      RR1, {y, yMp - fdM, fdM},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
    R1RightFull = RR1 /. sol[[1]];
  ];
  R1Right = R1RightFull;
  Print["  |R1(3-30i)| = ", N[Abs[R1Right[yMp]], 10], " Prec=", Round[Precision[R1Right[yMp]]]];
  Print["  |R1(3-5i)| = ", N[Abs[R1Right[yBp]], 10]];

  Print["  r=3-5i -> r=1-5i (horizontal)..."];
  Module[{h0 = R1Right[yBp], hp0 = -I R1Right'[yBp], sol},
    sol = NDSolve[{
      RR1''[x] == s1c 2(x + I yBp - 1)/((x + I yBp)^2 - 2(x + I yBp)) RR1'[x] -
        RR1[x] v1[x + I yBp]/((x + I yBp)^2 - 2(x + I yBp)),
      RR1[xR] == h0, RR1'[xR] == hp0},
      RR1, {x, xLp - fdM, xRp + fdM},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
    R1Bot = RR1 /. sol[[1]];
  ];
  Print["  |R1(1-5i)| = ", N[Abs[R1Bot[xLp]], 10]];

  Print["  r=1-5i -> r=1-30i (left vertical)..."];
  Module[{v0 = R1Bot[xLp], vp0 = I R1Bot'[xLp], sol},
    sol = NDSolve[{
      RR1''[y] == I s1c 2(xLp + I y - 1)/((xLp + I y)^2 - 2(xLp + I y)) RR1'[y] +
        RR1[y] v1[xLp + I y]/((xLp + I y)^2 - 2(xLp + I y)),
      RR1[yBot] == v0, RR1'[yBot] == vp0},
      RR1, {y, yMp - fdM, yBp + fdM},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
    R1Left = RR1 /. sol[[1]];
  ];
  Print["  |R1(1-30i)| = ", N[Abs[R1Left[yMp]], 10]];
];

(* ======================================================== *)
(* Step 3: Q(r) source term at HP                           *)
(* ======================================================== *)
Print["\n=== Step 3: Q(r) ==="];
ddagHP[nMax_, s_, om_, lam_, R1Sol_, t0_, x0_, isV_] := Module[
  {hc = SetPrecision[1/200, wp], hW, stT, rSt, nSt, cI, p2, aV, bV, cR, cRp, Rv, Rpv, res},
  hW = nMax + 3; stT = Table[SetPrecision[t0, wp] + j hc, {j, -hW, hW}];
  nSt = 2 hW + 1; cI = hW + 1;
  rSt = If[TrueQ[isV], Table[SetPrecision[x0, wp] + I t, {t, stT}],
    Table[t + I SetPrecision[x0, wp], {t, stT}]];
  Rv = R1Sol[SetPrecision[t0, wp]];
  Rpv = If[TrueQ[isV], -I R1Sol'[SetPrecision[t0, wp]], R1Sol'[SetPrecision[t0, wp]]];
  p2 = aV = bV = Table[SetPrecision[0, wp], nSt];
  Do[Module[{ri = rSt[[i]], kk, dd},
    kk = om ri^2; dd = ri^2 - 2 ri;
    p2[[i]] = I kk/dd + 4(ri - 1)/dd;
    aV[[i]] = -(s + 1)(2 ri - 2)/dd;
    bV[[i]] = -((kk^2 + 2 I s (ri - 1) kk)/dd + 4 I s om ri + lam)/dd;
  ], {i, nSt}];
  cR = Table[SetPrecision[1, wp], nSt]; cRp = Table[SetPrecision[0, wp], nSt];
  res = {Rv};
  Do[Module[{cw = hW + 1 - step, nR, nRp},
    nR = nRp = Table[SetPrecision[0, wp], nSt];
    Do[Module[{idx = cI + j},
      nR[[idx]] = (cR[[idx+1]] - cR[[idx-1]])/(2 hc) + cRp[[idx]] bV[[idx]] + p2[[idx]] cR[[idx]];
      nRp[[idx]] = cR[[idx]] + (cRp[[idx+1]] - cRp[[idx-1]])/(2 hc) + cRp[[idx]] aV[[idx]] + p2[[idx]] cRp[[idx]];
    ], {j, -(cw-1), cw-1}]; cR = nR; cRp = nRp;
    AppendTo[res, cR[[cI]] Rv + cRp[[cI]] Rpv];
  ], {step, 1, nMax}]; res];

qHP[R1Sol_, t0_, x0_, isV_] := Module[{dArr, rC, a1v, a2v},
  dArr = ddagHP[6, sP, omegaL, lambdaL, R1Sol, t0, x0, isV];
  rC = If[TrueQ[isV], SetPrecision[x0, wp] + I SetPrecision[t0, wp],
    SetPrecision[t0, wp] + I SetPrecision[x0, wp]];
  a1v = SourceTerm`SourceA1[dArr, rC, rC];
  a2v = SourceTerm`SourceA2[dArr, rC, rC];
  a1v cg1 + a2v cg2];

rYg = Table[SetPrecision[yBot + (yMax - yBot) j/nPtsV, wp], {j, nPtsV, 0, -1}];
bXg = Table[SetPrecision[xR + (xL - xR) j/nPtsH, wp], {j, 0, nPtsH}];
lYg = Table[SetPrecision[yBot + (yMax - yBot) j/nPtsV, wp], {j, 0, nPtsV}];

Print["  Right Q (", Length[rYg], " pts)..."];
t0Q = AbsoluteTime[];
QR = Table[qHP[R1Right, rYg[[i]], xR, True], {i, Length[rYg]}];
Print["  t=", Round[AbsoluteTime[] - t0Q, 0.1], "s"];
Print["  |Q|: ", N[Min[Abs /@ QR], 5], " to ", N[Max[Abs /@ QR], 5],
  "  Prec=", Round[Precision[QR[[Round[Length[QR]/2]]]]]];
Print["  Bottom Q (", Length[bXg], " pts)..."];
t0Q = AbsoluteTime[];
QB = Table[qHP[R1Bot, bXg[[i]], yBot, False], {i, Length[bXg]}];
Print["  t=", Round[AbsoluteTime[] - t0Q, 0.1], "s"];
Print["  |Q|: ", N[Min[Abs /@ QB], 5], " to ", N[Max[Abs /@ QB], 5]];
Print["  Left Q (", Length[lYg], " pts)..."];
t0Q = AbsoluteTime[];
QL = Table[qHP[R1Left, lYg[[i]], xL, True], {i, Length[lYg]}];
Print["  t=", Round[AbsoluteTime[] - t0Q, 0.1], "s"];
Print["  |Q|: ", N[Min[Abs /@ QL], 5], " to ", N[Max[Abs /@ QL], 5]];

(* ======================================================== *)
(* Step 4: Second-order ODE                                 *)
(* ======================================================== *)
Print["\n=== Step 4: Second-order ODE ==="];
Module[{QRI, QBI, QLI, rp = 2, aQval, rA, rB, bcR, bcdR, bcL, bcdL, xRp, xLp, yBp, yMp,
  mHR, mHRp, mPR, mPRp, mHL, mHLp, mPL, mPLp, E1, E2, Eval},
  QRI = Interpolation[Transpose[{rYg, QR}], InterpolationOrder -> 3];
  QBI = Interpolation[Transpose[{bXg, QB}], InterpolationOrder -> 3];
  QLI = Interpolation[Transpose[{lYg, QL}], InterpolationOrder -> 3];
  xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
  yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];
  rA = xRp + I yMp; rB = xLp + I yMp;
  aQval = 2 + rp + I lambdaQ/(2 omegaQ) - 8 I rp omegaL;
  Print["  a_Q = ", N[aQval, 20]];

  Module[{sigP = 2 omegaL},
    xQfn[r_] := Exp[2 I omegaL r] (r - rp)^(-2 I sigP) r^(2(2 I omegaL + I sigP));
    dxQfn[r_] := xQfn[r] 2(I omegaL + (-I sigP)/(r - rp) + (2 I omegaL + I sigP)/r)];
  Module[{xQ, dxQ, dlt, gR, dgR},
    xQ = xQfn[rA]; dxQ = dxQfn[rA]; dlt = rA^2 - 2 rA;
    gR = (rA - rp) dlt xQ; dgR = dlt xQ + (rA - rp)(2 rA - 2) xQ + (rA - rp) dlt dxQ;
    bcR = (1 + aQval/rA) gR; bcdR = I((1 + aQval/rA) dgR - aQval/rA^2 gR)];
  Module[{xQ, dxQ, dlt, gR, dgR},
    xQ = xQfn[rB]; dxQ = dxQfn[rB]; dlt = rB^2 - 2 rB;
    gR = (rB - rp) dlt xQ; dgR = dlt xQ + (rB - rp)(2 rB - 2) xQ + (rB - rp) dlt dxQ;
    bcL = (1 + aQval/rB) gR; bcdL = I((1 + aQval/rB) dgR - aQval/rB^2 gR)];
  Print["  |BC_a|=", N[Abs[bcR], 10], " |BC_b|=", N[Abs[bcL], 10]];

  v2[r_] := Module[{dd = r^2 - 2 r, kq = r^2 omegaQ},
    (kq^2 - 4 I kq (r - 1))/dd - 8 I omegaQ r + lambdaQ];

  Print["  Right vertical ODE..."];
  Module[{dV, VV},
    dV[y_?NumericQ] := (xRp + I y)^2 - 2(xRp + I y);
    VV[y_?NumericQ] := v2[xRp + I y];
    homR2 = RR /. NDSolve[{RR''[y] == 2 I(xRp+I y-1)/dV[y] RR'[y] + RR[y] VV[y]/dV[y],
      RR[yMax] == bcR, RR'[yMax] == bcdR}, RR, {y, yBp, yMp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
    partR2 = RR /. NDSolve[{RR''[y] == -QRI[y]/dV[y] + 2 I(xRp+I y-1)/dV[y] RR'[y] + RR[y] VV[y]/dV[y],
      RR[yMax] == 0, RR'[yMax] == 0}, RR, {y, yBp, yMp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]]];
  Print["  |hom|=", N[Abs[homR2[yBp]], 10], " |part|=", N[Abs[partR2[yBp]], 10]];

  Print["  Horizontal ODE..."];
  Module[{dH, VH, hB2, pB2},
    dH[x_?NumericQ] := (x + I yBp)^2 - 2(x + I yBp);
    VH[x_?NumericQ] := v2[x + I yBp];
    hB2 = RR /. NDSolve[{RR''[x] == 2(x+I yBp-1)/dH[x] RR'[x] - RR[x] VH[x]/dH[x],
      RR[xR] == homR2[yBp], RR'[xR] == -I homR2'[yBp]}, RR, {x, xLp, xRp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
    pB2 = RR /. NDSolve[{RR''[x] == QBI[x]/dH[x] + 2(x+I yBp-1)/dH[x] RR'[x] - RR[x] VH[x]/dH[x],
      RR[xR] == partR2[yBp], RR'[xR] == -I partR2'[yBp]}, RR, {x, xLp, xRp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
    mHR = hB2[xLp]; mHRp = I hB2'[xLp]; mPR = pB2[xLp]; mPRp = I pB2'[xLp]];
  Print["  PathA at junction: |hom|=", N[Abs[mHR], 10], " |part|=", N[Abs[mPR], 10]];

  Print["  Left vertical ODE..."];
  Module[{dV, VV},
    dV[y_?NumericQ] := (xLp + I y)^2 - 2(xLp + I y);
    VV[y_?NumericQ] := v2[xLp + I y];
    homL2 = RR /. NDSolve[{RR''[y] == 2 I(xLp+I y-1)/dV[y] RR'[y] + RR[y] VV[y]/dV[y],
      RR[yMax] == bcL, RR'[yMax] == bcdL}, RR, {y, yBp, yMp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
    partL2 = RR /. NDSolve[{RR''[y] == -QLI[y]/dV[y] + 2 I(xLp+I y-1)/dV[y] RR'[y] + RR[y] VV[y]/dV[y],
      RR[yMax] == 0, RR'[yMax] == 0}, RR, {y, yBp, yMp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
    mHL = homL2[yBp]; mHLp = homL2'[yBp]; mPL = partL2[yBp]; mPLp = partL2'[yBp]];
  Print["  PathB at junction: |hom|=", N[Abs[mHL], 10], " |part|=", N[Abs[mPL], 10]];

  Print["\n=== Step 5: Excitation factor ==="];
  E1 = (mPL - mPR)/(mHR - mHL); E2 = (mPLp - mPRp)/(mHRp - mHLp);
  Print["  E1=", N[E1, 15]];
  Print["  E2=", N[E2, 15]];
  Print["  |E1|=", N[Abs[E1], 10], " |E2|=", N[Abs[E2], 10]];
  Eval = (E1 + E2)/2;
  Print["  E_avg=", N[Eval, 15]];

  Module[{MhSpEC},
    Print["  Sum a_n = ", N[sumAn, 20], " Prec=", Round[Precision[sumAn]]];
    MhSpEC = Eval/(2 omegaL^6 sumAn^2);
    Print["\n  *** |M_h^SpEC| = ", N[Abs[MhSpEC], 10], " ***"];
    Print["  *** TARGET: ~0.137 ***"];
    Print["  M_h^SpEC = ", N[MhSpEC, 15]];
  ];
];
Print["\n=== Done ==="];
