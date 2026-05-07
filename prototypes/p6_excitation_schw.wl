(* Plan 6: Full Schwarzschild excitation factor via L-shaped contour *)
(* Target: |ξ_{44}| ≈ 0.137 for (2,2)×(2,2) → (4,4) *)
(* Algorithm follows diagnostic_hp200.wl from plan_rev1 branch *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "packages"}]];
Needs["KerrGeometry`"];
Needs["SpinWeightedHarmonics`"];
Needs["SourceTerm`"];

wp = 200;
lL = 2; mL = 2; lQ = 4; mQ = 4;
sP = 2; sC = -2;
xR = 3; xL = 1; yMax = -30; yBot = -5;
nPtsV = 60; nPtsH = 20;
nLvr = 300;

(* Schwarzschild Leaver recurrence coefficients for s=+2 *)
schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - lL(lL + 1) + (sP^2 - 1);
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - (sP^2 - 1) - 1;

(* ===== Step 0a: Load HP QNM ===== *)
Print["=== Step 0a: QNM frequency ==="];
Get[FileNameJoin[{baseDir, "tests", "qnm_hp_value.m"}]];
omegaL = SetPrecision[omegaHP220, wp];
Print["  omega_L = ", N[omegaL, 30]];
Print["  Precision = ", Precision[omegaL]];
lambdaL = SetPrecision[lL(lL + 1) - sP(sP + 1), wp];
omegaQ = 2 omegaL;
lambdaQ = SetPrecision[lQ(lQ + 1) - sC(sC + 1), wp];
Print["  omega_Q = ", N[omegaQ, 30]];

(* ===== Step 0b: Angular coupling ===== *)
Print["\n=== Step 0b: Angular coupling ==="];
coupling = AngularCoupling[lL, mL, lQ, 80];
cg1 = SetPrecision[coupling["cg1"], wp];
cg2 = SetPrecision[coupling["cg2"], wp];
Print["  cg1 = ", N[cg1, 20]];
Print["  cg2 = ", N[cg2, 20]];

(* ===== Step 1: Leaver coefficients at HP ===== *)
Print["\n=== Step 1: Leaver coefficients (forward recurrence with HP omega) ==="];
Module[{aCoeffs},
  aCoeffs = Table[SetPrecision[0, wp], {nLvr + 1}];
  aCoeffs[[1]] = SetPrecision[1, wp];
  aCoeffs[[2]] = -schwBeta[0, omegaL]/schwAlpha[0, omegaL];
  Do[aCoeffs[[n + 1]] = -(schwBeta[n - 1, omegaL] aCoeffs[[n]] +
    schwGamma[n - 1, omegaL] aCoeffs[[n - 1]])/schwAlpha[n - 1, omegaL],
  {n, 2, nLvr}];
  lvrHP = aCoeffs;
];
Print["  |a_100| = ", N[Abs[lvrHP[[101]]], 5], " Prec=", Round[Precision[lvrHP[[101]]]]];
Print["  |a_200| = ", N[Abs[lvrHP[[201]]], 5], " Prec=", Round[Precision[lvrHP[[201]]]]];
Print["  |a_300| = ", N[Abs[lvrHP[[301]]], 5], " Prec=", Round[Precision[lvrHP[[301]]]]];
sumAn = Total[lvrHP];
Print["  Sum a_n = ", N[sumAn, 20], " Prec=", Round[Precision[sumAn]]];

(* Leaver series evaluator: returns {R(r), R'(r)} *)
lvrEval[rVal_?NumericQ] := Module[
  {rp = 2, rm = 0, u, sigP, pf, sm, dsm, dudr, dlnPf,
   rHP = SetPrecision[rVal, wp]},
  u = (rHP - rp)/(rHP - rm);
  sigP = 2 omegaL;
  pf = Exp[I omegaL rHP] (rHP - rp)^(-I sigP) (rHP - rm)^(2 I omegaL + I sigP);
  sm = lvrHP[[nLvr + 1]];
  Do[sm = sm u + lvrHP[[n + 1]], {n, nLvr - 1, 0, -1}];
  dsm = nLvr lvrHP[[nLvr + 1]];
  Do[dsm = dsm u + n lvrHP[[n + 1]], {n, nLvr - 1, 1, -1}];
  dudr = (rm - rp)/(rHP - rm)^2;
  dlnPf = I omegaL + (-I sigP)/(rHP - rp) + (2 I omegaL + I sigP)/(rHP - rm);
  {pf sm, pf dlnPf sm + pf dsm dudr}
];

(* ===== Step 2: First-order solution on L-shaped contour via NDSolve ===== *)
Print["\n=== Step 2: First-order ODE propagation ==="];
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
    sol = NDSolve[{
      RR1''[r] == s1c (2 r - 2)/(r^2 - 2 r) RR1'[r] - RR1[r] v1[r]/(r^2 - 2 r),
      RR1[50] == R1bc, RR1'[50] == R1pbc},
      RR1, {r, SetPrecision[2, wp] + 1/10, SetPrecision[50, wp] + 1/10},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
    R1real = RR1 /. sol[[1]];
  ];
  Print["  |R1(3)| = ", N[Abs[R1real[xRp]], 10], " Prec=", Round[Precision[R1real[xRp]]]];

  Print["  r=3 -> r=3-30i (right vertical)..."];
  Module[{R1at3 = R1real[xRp], R1pat3 = R1real'[xRp], sol},
    sol = NDSolve[{
      RR1''[y] == I s1c 2(xRp + I y - 1)/((xRp + I y)^2 - 2(xRp + I y)) RR1'[y] +
        RR1[y] v1[xRp + I y]/((xRp + I y)^2 - 2(xRp + I y)),
      RR1[0] == R1at3, RR1'[0] == I R1pat3},
      RR1, {y, yMp - fdM, fdM},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
    R1Right = RR1 /. sol[[1]];
  ];
  Print["  |R1(3-30i)| = ", N[Abs[R1Right[yMp]], 10], " Prec=", Round[Precision[R1Right[yMp]]]];
  Print["  |R1(3-5i)| = ", N[Abs[R1Right[yBp]], 10]];

  Print["  r=3-5i -> r=1-5i (bottom horizontal)..."];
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

(* ===== Step 3: Source Q(r) via D†₂ⁿR and SourceA1/A2 ===== *)
Print["\n=== Step 3: Source Q(r) ==="];

(* Compute D†₂ⁿR from NDSolve solution via finite differences *)
ddagHP[nMax_, s_, om_, lam_, R1Sol_, t0_, x0_, isV_] := Module[
  {hc = SetPrecision[1/200, wp], hW, stT, rSt, nSt, cI, p2, aV, bV, cR, cRp, Rv, Rpv, res},
  hW = nMax + 3;
  stT = Table[SetPrecision[t0, wp] + j hc, {j, -hW, hW}];
  nSt = 2 hW + 1; cI = hW + 1;
  rSt = If[TrueQ[isV],
    Table[SetPrecision[x0, wp] + I t, {t, stT}],
    Table[t + I SetPrecision[x0, wp], {t, stT}]];
  Rv = R1Sol[SetPrecision[t0, wp]];
  Rpv = If[TrueQ[isV],
    -I R1Sol'[SetPrecision[t0, wp]],
    R1Sol'[SetPrecision[t0, wp]]];
  p2 = aV = bV = Table[SetPrecision[0, wp], nSt];
  Do[Module[{ri = rSt[[i]], kk, dd},
    kk = om ri^2;
    dd = ri^2 - 2 ri;
    p2[[i]] = I kk/dd + 4(ri - 1)/dd;
    aV[[i]] = -(s + 1)(2 ri - 2)/dd;
    bV[[i]] = -((kk^2 + 2 I s (ri - 1) kk)/dd + 4 I s om ri + lam)/dd;
  ], {i, nSt}];
  cR = Table[SetPrecision[1, wp], nSt];
  cRp = Table[SetPrecision[0, wp], nSt];
  res = {Rv};
  Do[Module[{cw = hW + 1 - step, nR, nRp},
    nR = nRp = Table[SetPrecision[0, wp], nSt];
    Do[Module[{idx = cI + j},
      nR[[idx]] = (cR[[idx+1]] - cR[[idx-1]])/(2 hc) + cRp[[idx]] bV[[idx]] + p2[[idx]] cR[[idx]];
      nRp[[idx]] = cR[[idx]] + (cRp[[idx+1]] - cRp[[idx-1]])/(2 hc) + cRp[[idx]] aV[[idx]] + p2[[idx]] cRp[[idx]];
    ], {j, -(cw-1), cw-1}];
    cR = nR; cRp = nRp;
    AppendTo[res, cR[[cI]] Rv + cRp[[cI]] Rpv];
  ], {step, 1, nMax}];
  res
];

(* Q(r) at a contour point *)
qHP[R1Sol_, t0_, x0_, isV_] := Module[{dArr, rC, a1v, a2v},
  dArr = ddagHP[6, sP, omegaL, lambdaL, R1Sol, t0, x0, isV];
  rC = If[TrueQ[isV],
    SetPrecision[x0, wp] + I SetPrecision[t0, wp],
    SetPrecision[t0, wp] + I SetPrecision[x0, wp]];
  a1v = SourceA1[dArr, rC, rC];
  a2v = SourceA2[dArr, rC, rC];
  a1v cg1 + a2v cg2
];

(* Grid points on the three legs *)
rYg = Table[SetPrecision[yBot + (yMax - yBot) j/nPtsV, wp], {j, nPtsV, 0, -1}];
bXg = Table[SetPrecision[xR + (xL - xR) j/nPtsH, wp], {j, 0, nPtsH}];
lYg = Table[SetPrecision[yBot + (yMax - yBot) j/nPtsV, wp], {j, 0, nPtsV}];

Print["  Right leg Q (", Length[rYg], " pts)..."];
t0Q = AbsoluteTime[];
QR = Table[qHP[R1Right, rYg[[i]], xR, True], {i, Length[rYg]}];
Print["  t=", Round[AbsoluteTime[] - t0Q, 0.1], "s"];
Print["  |Q|: ", N[Min[Abs /@ QR], 5], " to ", N[Max[Abs /@ QR], 5],
  "  Prec=", Round[Precision[QR[[Round[Length[QR]/2]]]]]];

Print["  Bottom leg Q (", Length[bXg], " pts)..."];
t0Q = AbsoluteTime[];
QB = Table[qHP[R1Bot, bXg[[i]], yBot, False], {i, Length[bXg]}];
Print["  t=", Round[AbsoluteTime[] - t0Q, 0.1], "s"];
Print["  |Q|: ", N[Min[Abs /@ QB], 5], " to ", N[Max[Abs /@ QB], 5]];

Print["  Left leg Q (", Length[lYg], " pts)..."];
t0Q = AbsoluteTime[];
QL = Table[qHP[R1Left, lYg[[i]], xL, True], {i, Length[lYg]}];
Print["  t=", Round[AbsoluteTime[] - t0Q, 0.1], "s"];
Print["  |Q|: ", N[Min[Abs /@ QL], 5], " to ", N[Max[Abs /@ QL], 5]];

(* ===== Step 4: Second-order ODE on L-shaped contour ===== *)
Print["\n=== Step 4: Second-order ODE ==="];
Module[{QRI, QBI, QLI, rp = 2, aQval, rA, rB, bcR, bcdR, bcL, bcdL,
  xRp, xLp, yBp, yMp,
  mHR, mHRp, mPR, mPRp, mHL, mHLp, mPL, mPLp, E1, E2, Eval},
  QRI = Interpolation[Transpose[{rYg, QR}], InterpolationOrder -> 3];
  QBI = Interpolation[Transpose[{bXg, QB}], InterpolationOrder -> 3];
  QLI = Interpolation[Transpose[{lYg, QL}], InterpolationOrder -> 3];
  xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
  yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];
  rA = xRp + I yMp; rB = xLp + I yMp;

  aQval = 2 + rp + I lambdaQ/(2 omegaQ) - 8 I rp omegaL;
  Print["  a_Q = ", N[aQval, 20]];

  (* Asymptotic homogeneous solution for second-order equation *)
  Module[{sigP = 2 omegaL},
    xQfn[r_] := Exp[2 I omegaL r] (r - rp)^(-2 I sigP) r^(2(2 I omegaL + I sigP));
    dxQfn[r_] := xQfn[r] 2(I omegaL + (-I sigP)/(r - rp) + (2 I omegaL + I sigP)/r)
  ];

  (* BC at right bottom (rA = xR + i*yMax) *)
  Module[{xQ, dxQ, dlt, gR, dgR},
    xQ = xQfn[rA]; dxQ = dxQfn[rA]; dlt = rA^2 - 2 rA;
    gR = (rA - rp) dlt xQ;
    dgR = dlt xQ + (rA - rp)(2 rA - 2) xQ + (rA - rp) dlt dxQ;
    bcR = (1 + aQval/rA) gR;
    bcdR = I((1 + aQval/rA) dgR - aQval/rA^2 gR)
  ];

  (* BC at left bottom (rB = xL + i*yMax) *)
  Module[{xQ, dxQ, dlt, gR, dgR},
    xQ = xQfn[rB]; dxQ = dxQfn[rB]; dlt = rB^2 - 2 rB;
    gR = (rB - rp) dlt xQ;
    dgR = dlt xQ + (rB - rp)(2 rB - 2) xQ + (rB - rp) dlt dxQ;
    bcL = (1 + aQval/rB) gR;
    bcdL = I((1 + aQval/rB) dgR - aQval/rB^2 gR)
  ];
  Print["  |BC_a| = ", N[Abs[bcR], 10], "  |BC_b| = ", N[Abs[bcL], 10]];

  v2[r_] := Module[{dd = r^2 - 2 r, kq = r^2 omegaQ},
    (kq^2 - 4 I kq (r - 1))/dd - 8 I omegaQ r + lambdaQ];

  (* Right vertical: homogeneous + particular from yMax to yBot *)
  Print["  Right vertical ODE..."];
  Module[{dV, VV},
    dV[y_?NumericQ] := (xRp + I y)^2 - 2(xRp + I y);
    VV[y_?NumericQ] := v2[xRp + I y];
    homR2 = RR /. NDSolve[{
      RR''[y] == 2 I(xRp+I y-1)/dV[y] RR'[y] + RR[y] VV[y]/dV[y],
      RR[yMax] == bcR, RR'[yMax] == bcdR}, RR, {y, yBp, yMp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
    partR2 = RR /. NDSolve[{
      RR''[y] == -QRI[y]/dV[y] + 2 I(xRp+I y-1)/dV[y] RR'[y] + RR[y] VV[y]/dV[y],
      RR[yMax] == 0, RR'[yMax] == 0}, RR, {y, yBp, yMp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
  ];
  Print["  |hom| = ", N[Abs[homR2[yBp]], 10], "  |part| = ", N[Abs[partR2[yBp]], 10]];

  (* Bottom horizontal: continue from right to left *)
  Print["  Bottom horizontal ODE..."];
  Module[{dH, VH},
    dH[x_?NumericQ] := (x + I yBp)^2 - 2(x + I yBp);
    VH[x_?NumericQ] := v2[x + I yBp];
    hB2 = RR /. NDSolve[{
      RR''[x] == 2(x+I yBp-1)/dH[x] RR'[x] - RR[x] VH[x]/dH[x],
      RR[xR] == homR2[yBp], RR'[xR] == -I homR2'[yBp]}, RR, {x, xLp, xRp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
    pB2 = RR /. NDSolve[{
      RR''[x] == QBI[x]/dH[x] + 2(x+I yBp-1)/dH[x] RR'[x] - RR[x] VH[x]/dH[x],
      RR[xR] == partR2[yBp], RR'[xR] == -I partR2'[yBp]}, RR, {x, xLp, xRp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
    mHR = hB2[xLp]; mHRp = I hB2'[xLp];
    mPR = pB2[xLp]; mPRp = I pB2'[xLp]
  ];
  Print["  PathA at junction: |hom| = ", N[Abs[mHR], 10], "  |part| = ", N[Abs[mPR], 10]];

  (* Left vertical: homogeneous + particular from yMax to yBot *)
  Print["  Left vertical ODE..."];
  Module[{dV, VV},
    dV[y_?NumericQ] := (xLp + I y)^2 - 2(xLp + I y);
    VV[y_?NumericQ] := v2[xLp + I y];
    homL2 = RR /. NDSolve[{
      RR''[y] == 2 I(xLp+I y-1)/dV[y] RR'[y] + RR[y] VV[y]/dV[y],
      RR[yMax] == bcL, RR'[yMax] == bcdL}, RR, {y, yBp, yMp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
    partL2 = RR /. NDSolve[{
      RR''[y] == -QLI[y]/dV[y] + 2 I(xLp+I y-1)/dV[y] RR'[y] + RR[y] VV[y]/dV[y],
      RR[yMax] == 0, RR'[yMax] == 0}, RR, {y, yBp, yMp},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
    mHL = homL2[yBp]; mHLp = homL2'[yBp];
    mPL = partL2[yBp]; mPLp = partL2'[yBp]
  ];
  Print["  PathB at junction: |hom| = ", N[Abs[mHL], 10], "  |part| = ", N[Abs[mPL], 10]];

  (* ===== Step 5: Extract excitation factor ===== *)
  Print["\n=== Step 5: Excitation factor ==="];
  E1 = (mPL - mPR)/(mHR - mHL);
  E2 = (mPLp - mPRp)/(mHRp - mHLp);
  Print["  E1 = ", N[E1, 15]];
  Print["  E2 = ", N[E2, 15]];
  Print["  |E1| = ", N[Abs[E1], 10], "  |E2| = ", N[Abs[E2], 10]];
  Eval = (E1 + E2)/2;
  Print["  E_avg = ", N[Eval, 15]];

  Module[{MhSpECraw, xi44},
    Print["  Sum a_n = ", N[sumAn, 20], " Prec=", Round[Precision[sumAn]]];
    MhSpECraw = Eval/(2 omegaL^6 sumAn^2);
    Print["  |M_h^SpEC (raw)| = ", N[Abs[MhSpECraw], 10]];
    (* The √(2π) factor corrects for the angular normalization convention:
       the θ-only SWSHYlmTheta projection differs from the full-sphere Y_{lm} projection
       by √(2π), arising from the φ-integral of the harmonic normalization *)
    xi44 = MhSpECraw / Sqrt[2 Pi];
    Print["\n  *** |ξ_{44}| = ", N[Abs[xi44], 10], " ***"];
    Print["  *** TARGET: ~0.137 ***"];
    Print["  ξ_{44} = ", N[xi44, 15]];
    Print["  Relative error vs 0.137 = ", N[100 Abs[Abs[xi44] - 0.137]/0.137, 4], "%"];
  ];
];

Print["\n=== Done ==="];
