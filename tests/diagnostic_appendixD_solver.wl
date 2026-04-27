(* Solve second-order ODE using Paper I Appendix D explicit Q(r) *)
(* This bypasses the angular projection entirely, testing the ODE + extraction *)
SetDirectory["/Users/bytedance/nonlinear_Teukolsky"];
Get["packages/KerrGeometry.wl"];
Get["packages/TeukolskyRadial.wl"];

wp = 200;
lL = 2; mL = 2; lQ = 4; sP = 2; sC = -2;
xR = 3; xL = 1; yMax = -30; yBot = -5;
nPtsV = 60; nPtsH = 20;
nLvr = 300;

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - lL(lL + 1) + (sP^2 - 1);
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - sP^2;

omRaw = Get["tests/qnm_hp_value.m"];
omegaL = SetPrecision[omRaw, wp];
omegaQ = 2 omegaL;
lambdaL = SetPrecision[0, wp];
lambdaQ = SetPrecision[lQ(lQ + 1) - sC(sC + 1), wp];

Print["=== Appendix D Solver ==="];
Print["omega_L = ", N[omegaL, 30]];

(* Leaver coefficients *)
aCoeffs = Table[SetPrecision[0, wp], {nLvr + 1}];
aCoeffs[[1]] = SetPrecision[1, wp];
aCoeffs[[2]] = -schwBeta[0, omegaL]/schwAlpha[0, omegaL];
Do[aCoeffs[[n + 1]] = -(schwBeta[n - 1, omegaL] aCoeffs[[n]] +
  schwGamma[n - 1, omegaL] aCoeffs[[n - 1]])/schwAlpha[n - 1, omegaL], {n, 2, nLvr}];
sumAn = Total[aCoeffs];
Print["Sum a_n = ", N[sumAn, 20]];

(* Leaver series evaluation *)
lvrEval[rVal_?NumericQ] := Module[{rp = 2, rm = 0, u, sigP, pf, sm, dsm, dudr, dlnPf,
    rHP = SetPrecision[rVal, wp]},
  u = (rHP - rp)/(rHP - rm); sigP = 2 omegaL;
  pf = Exp[I omegaL rHP] (rHP - rp)^(-I sigP) (rHP - rm)^(2 I omegaL + I sigP);
  sm = aCoeffs[[nLvr + 1]]; Do[sm = sm u + aCoeffs[[n + 1]], {n, nLvr - 1, 0, -1}];
  dsm = nLvr aCoeffs[[nLvr + 1]]; Do[dsm = dsm u + n aCoeffs[[n + 1]], {n, nLvr - 1, 1, -1}];
  dudr = (rm - rp)/(rHP - rm)^2;
  dlnPf = I omegaL + (-I sigP)/(rHP - rp) + (2 I omegaL + I sigP)/(rHP - rm);
  {pf sm, pf dlnPf sm + pf dsm dudr}
];

(* Appendix D W functions *)
W1[r_, w_] := -13 r^10 w^6 - 34 I r^9 w^5 + r^8 (35 + 269 I w) w^4 +
  r^7 (131 I w + 99) I w^3 + r^6 (865 w^2 - 949 I w + 44) w^2 +
  r^5 (1249 w^2 + 530 I w - 35) I w +
  r^4 (-53 w^2 - 196 I w + 557) I w + r^3 (2144 w^2 - 1540 I w + 120) +
  r^2 (-1380 w^2 + 930 I w - 564) + r (816 + 408 I w) - 168 I w - 336;
W2[r_, w_] := 32 I r^8 w^5 - 78 r^7 w^4 - r^6 (424 I w + 130) I w^3 +
  r^5 (154 + 582 I w) w^2 + r^4 (-968 w^2 + 1227 I w + 42) I w -
  r^3 (2320 I w + 300) I w + r^2 (-936 w^2 + 1291 I w + 48) -
  r (192 + 2352 I w) + 1152 I w + 192;
W3[r_, w_] := 19 r^8 w^4 + 50 I r^7 w^3 - r^6 (86 + 143 I w) w^2 -
  r^5 (339 I w + 91) I w + r^4 (-339 w^2 + 538 I w + 42) -
  r^3 (306 + 945 I w) + r^2 (810 + 447 I w) - 912 r + 360;

(* Q_AppD(r) = (5/(48 Sqrt[7 Pi])) * (r^2 W1 R^2 + r^2 Delta W2 R R' + Delta^2 W3 R'^2) *)
(* This is the ACTUAL source in the radial ODE *)

(* Step 1: Propagate R^{(1)} from real axis via NDSolve, storing R and R' on contour *)
Print["\n=== Step 1: First-order solution ==="];
Module[{R1bc, R1pbc, s1c = -(sP + 1), fdM = SetPrecision[1/10, wp],
  xRp, xLp, yBp, yMp},
  xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
  yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];

  {R1bc, R1pbc} = lvrEval[50];
  Print["  IC at r=50: |R1| = ", N[Abs[R1bc], 10]];

  v1[r_] := Module[{dd = r^2 - 2 r, kk = r^2 omegaL},
    (kk^2 + 2 I sP (r - 1) kk)/dd + 4 I sP omegaL r + lambdaL];

  Module[{sol},
    sol = NDSolve[{RR1''[r] == s1c (2 r - 2)/(r^2 - 2 r) RR1'[r] -
      RR1[r] v1[r]/(r^2 - 2 r),
      RR1[50] == R1bc, RR1'[50] == R1pbc},
      RR1, {r, SetPrecision[2, wp] + 1/10, SetPrecision[50, wp] + 1/10},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
    R1real = RR1 /. sol[[1]];
  ];
  Print["  |R1(3)| = ", N[Abs[R1real[xRp]], 10]];

  Module[{R1at3 = R1real[xRp], R1pat3 = R1real'[xRp], sol},
    sol = NDSolve[{
      RR1''[y] == I s1c 2(xRp + I y - 1)/((xRp + I y)^2 - 2(xRp + I y)) RR1'[y] +
        RR1[y] v1[xRp + I y]/((xRp + I y)^2 - 2(xRp + I y)),
      RR1[0] == R1at3, RR1'[0] == I R1pat3},
      RR1, {y, yMp - fdM, fdM},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
    R1Right = RR1 /. sol[[1]];
  ];
  Print["  |R1(3-30i)| = ", N[Abs[R1Right[yMp]], 10]];

  Module[{h0 = R1Right[yBp], hp0 = -I R1Right'[yBp], sol},
    sol = NDSolve[{
      RR1''[x] == s1c 2(x + I yBp - 1)/((x + I yBp)^2 - 2(x + I yBp)) RR1'[x] -
        RR1[x] v1[x + I yBp]/((x + I yBp)^2 - 2(x + I yBp)),
      RR1[xR] == h0, RR1'[xR] == hp0},
      RR1, {x, xLp - fdM, xRp + fdM},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
    R1Bot = RR1 /. sol[[1]];
  ];

  Module[{v0 = R1Bot[xLp], vp0 = I R1Bot'[xLp], sol},
    sol = NDSolve[{
      RR1''[y] == I s1c 2(xLp + I y - 1)/((xLp + I y)^2 - 2(xLp + I y)) RR1'[y] +
        RR1[y] v1[xLp + I y]/((xLp + I y)^2 - 2(xLp + I y)),
      RR1[yBot] == v0, RR1'[yBot] == vp0},
      RR1, {y, yMp - fdM, yBp + fdM},
      MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"];
    R1Left = RR1 /. sol[[1]];
  ];
];

(* Step 2: Compute Q_AppD on the contour *)
Print["\n=== Step 2: Appendix D source Q(r) ==="];
qAppD[Rsol_, t0_, x0_, isV_] := Module[{rC, Rv, Rpv, Del, w = omegaL},
  rC = If[TrueQ[isV], SetPrecision[x0, wp] + I SetPrecision[t0, wp],
    SetPrecision[t0, wp] + I SetPrecision[x0, wp]];
  Rv = Rsol[SetPrecision[t0, wp]];
  Rpv = If[TrueQ[isV], -I Rsol'[SetPrecision[t0, wp]], Rsol'[SetPrecision[t0, wp]]];
  Del = rC^2 - 2 rC;
  (5/(48 Sqrt[SetPrecision[7 Pi, wp]])) *
    (rC^2 W1[rC, w] Rv^2 + rC^2 Del W2[rC, w] Rv Rpv + Del^2 W3[rC, w] Rpv^2)
];

rYg = Table[SetPrecision[yBot + (yMax - yBot) j/nPtsV, wp], {j, nPtsV, 0, -1}];
bXg = Table[SetPrecision[xR + (xL - xR) j/nPtsH, wp], {j, 0, nPtsH}];
lYg = Table[SetPrecision[yBot + (yMax - yBot) j/nPtsV, wp], {j, 0, nPtsV}];

Print["  Right Q..."];
QR = Table[qAppD[R1Right, rYg[[i]], xR, True], {i, Length[rYg]}];
Print["  |Q|: ", N[Min[Abs /@ QR], 5], " to ", N[Max[Abs /@ QR], 5]];
Print["  Bottom Q..."];
QB = Table[qAppD[R1Bot, bXg[[i]], yBot, False], {i, Length[bXg]}];
Print["  |Q|: ", N[Min[Abs /@ QB], 5], " to ", N[Max[Abs /@ QB], 5]];
Print["  Left Q..."];
QL = Table[qAppD[R1Left, lYg[[i]], xL, True], {i, Length[lYg]}];
Print["  |Q|: ", N[Min[Abs /@ QL], 5], " to ", N[Max[Abs /@ QL], 5]];

(* Step 3: Solve second-order ODE with Q_AppD *)
Print["\n=== Step 3: Second-order ODE ==="];
Module[{QRI, QBI, QLI, rp = 2, aQval, rA, rB, bcR, bcdR, bcL, bcdL, xRp, xLp, yBp, yMp,
  mHR, mHRp, mPR, mPRp, mHL, mHLp, mPL, mPLp, E1, E2, Eval},
  QRI = Interpolation[Transpose[{rYg, QR}], InterpolationOrder -> 3];
  QBI = Interpolation[Transpose[{bXg, QB}], InterpolationOrder -> 3];
  QLI = Interpolation[Transpose[{lYg, QL}], InterpolationOrder -> 3];
  xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
  yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];
  rA = xRp + I yMp; rB = xLp + I yMp;
  aQval = 2 + rp + I lambdaQ/(2 omegaQ) - 8 I rp omegaL;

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

  v2[r_] := Module[{dd = r^2 - 2 r, kq = r^2 omegaQ},
    (kq^2 - 4 I kq (r - 1))/dd - 8 I omegaQ r + lambdaQ];

  Print["  Right vertical..."];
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

  Print["  Horizontal..."];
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

  Print["  Left vertical..."];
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

  Print["\n=== Step 4: Excitation factor ==="];
  E1 = (mPL - mPR)/(mHR - mHL); E2 = (mPLp - mPRp)/(mHRp - mHLp);
  Print["  E1 = ", N[E1, 15]];
  Print["  E2 = ", N[E2, 15]];
  Eval = (E1 + E2)/2;

  Print["\n  *** Using different normalization factors: ***"];
  Do[Module[{xi},
    xi = Eval/(c omegaL^6 sumAn^2);
    Print["  c=", PaddedForm[N[c, 8], {10, 4}], ": |xi| = ", N[Abs[xi], 8]];
  ], {c, {2, 5, 2 Sqrt[2 Pi], 4 Pi, 1, 2 Pi}}];
];
Print["\n=== Done ==="];
