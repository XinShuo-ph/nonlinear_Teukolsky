(* Plan 6 M3: Kerr excitation factor at a=0.3 *)
(* Controlled experiment: extend working Schwarzschild pipeline to Kerr *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "packages"}]];
Needs["KerrGeometry`"];
Needs["SpinWeightedHarmonics`"];
Needs["SourceTerm`"];
Needs["TeukolskyEquation`"];
Needs["HighPrecQNM`"];

wp = 50;
lL = 2; mL = 2; lQ = 4; mQ = 4;
sP = 2; sC = -2;
xR = 3; xL = 1; yMax = -30; yBot = -5;
nPtsV = 60; nPtsH = 20;
aSpin = SetPrecision[3/10, wp];

Print["=== Kerr Excitation Factor a=", N[aSpin], " wp=", wp, " ===\n"];

(* ===== Step 0a: HP Kerr QNM ===== *)
Print["=== Step 0a: Kerr QNM ==="];
{omK, AlmK} = KerrQNMHP[sP, lL, mL, aSpin, 0, wp];
omegaL = SetPrecision[omK, wp];
lambdaL = SetPrecision[AlmK - sP(sP + 1), wp];
Print["  omega_L = ", N[omegaL, 20]];
Print["  Alm = ", N[AlmK, 20]];
Print["  Precision = ", Round[Precision[omegaL]]];

omegaQ = 2 omegaL;
lambdaQ = SetPrecision[lQ(lQ + 1) - sC(sC + 1), wp];

(* Kerr geometry *)
rp = SetPrecision[KerrRplus[aSpin], wp];
rm = SetPrecision[KerrRminus[aSpin], wp];
sigmaK = SetPrecision[(2 omegaL rp - mL aSpin)/(rp - rm), wp];
Print["  rp=", N[rp, 10], " rm=", N[rm, 10], " sigma=", N[sigmaK, 15]];

(* ===== Step 0b: Angular coupling (Schwarzschild approximation for now) ===== *)
Print["\n=== Step 0b: Angular coupling (Schwarzschild approx) ==="];
coupling = AngularCoupling[lL, mL, lQ, 80];
cg1 = SetPrecision[coupling["cg1"], wp];
cg2 = SetPrecision[coupling["cg2"], wp];
Print["  cg1 = ", N[cg1, 15], "  cg2 = ", N[cg2, 15]];

(* ===== Step 1: Kerr Leaver coefficients (forward recurrence) ===== *)
Print["\n=== Step 1: Kerr Leaver coefficients ==="];
nLvr = Min[300, Max[50, Round[wp * 2/3]]];
lvrHP = LeaverCoefficients[omegaL, sP, lL, mL, aSpin, AlmK, nLvr,
  "Method" -> "Forward", "WorkingPrecision" -> wp];
sumAn = Total[lvrHP];
Print["  nLvr=", nLvr, " |a_last|=", N[Abs[lvrHP[[-1]]], 5], " sumAn prec=", Round[Precision[sumAn]]];

(* Kerr Leaver series evaluator *)
lvrEval[rVal_] := Module[
  {u, pf, sm, dsm, dudr, dlnPf, rHP = SetPrecision[rVal, wp]},
  u = (rHP - rp)/(rHP - rm);
  pf = Exp[I omegaL rHP] (rHP - rp)^(-1 - sP + I omegaL + I sigmaK) (rHP - rm)^(-sP - I omegaL + I sigmaK);
  sm = lvrHP[[nLvr]]; Do[sm = sm u + lvrHP[[n + 1]], {n, nLvr - 2, 0, -1}];
  dsm = (nLvr - 1) lvrHP[[nLvr]]; Do[dsm = dsm u + n lvrHP[[n + 1]], {n, nLvr - 2, 1, -1}];
  dudr = (rm - rp)/(rHP - rm)^2;
  dlnPf = I omegaL + (-1 - sP + I omegaL + I sigmaK)/(rHP - rp) + (-sP - I omegaL + I sigmaK)/(rHP - rm);
  {pf sm, pf dlnPf sm + pf dsm dudr}
];

(* ===== Step 2: First-order ODE on contour (Kerr potential) ===== *)
Print["\n=== Step 2: First-order ODE (Kerr potential) ==="];
Module[{R1bc, R1pbc, s1c = -(sP + 1), fdM = SetPrecision[1/10, wp],
  xRp, xLp, yBp, yMp},
  xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
  yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];

  {R1bc, R1pbc} = lvrEval[50];
  Print["  IC at r=50: |R1|=", N[Abs[R1bc], 6], " Prec=", Round[Precision[R1bc]]];

  (* Kerr Teukolsky potential *)
  v1K[r_] := Module[{dd, kk},
    dd = r^2 - 2 r + aSpin^2;
    kk = (r^2 + aSpin^2) omegaL - mL aSpin;
    (kk^2 + 2 I sP (r - 1) kk)/dd + 4 I sP omegaL r + lambdaL];

  Print["  r=50 -> r=3 (real axis)..."];
  R1real = RR1 /. NDSolve[{
    RR1''[r] == s1c (2 r - 2)/(r^2 - 2 r + aSpin^2) RR1'[r] - RR1[r] v1K[r]/(r^2 - 2 r + aSpin^2),
    RR1[50] == R1bc, RR1'[50] == R1pbc}, RR1,
    {r, rp + 1/10, SetPrecision[50, wp] + 1/10},
    MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
  Print["  |R1(3)|=", N[Abs[R1real[xRp]], 6], " Prec=", Round[Precision[R1real[xRp]]]];

  Print["  r=3 -> r=3-30i (right vertical)..."];
  R1Right = RR1 /. NDSolve[{
    RR1''[y] == I s1c 2(xRp+I y-1)/((xRp+I y)^2-2(xRp+I y)+aSpin^2) RR1'[y] +
      RR1[y] v1K[xRp+I y]/((xRp+I y)^2-2(xRp+I y)+aSpin^2),
    RR1[0] == R1real[xRp], RR1'[0] == I R1real'[xRp]},
    RR1, {y, yMp-fdM, fdM},
    MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
  Print["  |R1(3-30i)|=", N[Abs[R1Right[yMp]], 6]];

  Print["  r=3-5i -> r=1-5i (bottom horizontal)..."];
  R1Bot = RR1 /. NDSolve[{
    RR1''[x] == s1c 2(x+I yBp-1)/((x+I yBp)^2-2(x+I yBp)+aSpin^2) RR1'[x] -
      RR1[x] v1K[x+I yBp]/((x+I yBp)^2-2(x+I yBp)+aSpin^2),
    RR1[xR] == R1Right[yBp], RR1'[xR] == -I R1Right'[yBp]},
    RR1, {x, xLp-fdM, xRp+fdM},
    MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
  Print["  |R1(1-5i)|=", N[Abs[R1Bot[xLp]], 6]];

  Print["  r=1-5i -> r=1-30i (left vertical)..."];
  R1Left = RR1 /. NDSolve[{
    RR1''[y] == I s1c 2(xLp+I y-1)/((xLp+I y)^2-2(xLp+I y)+aSpin^2) RR1'[y] +
      RR1[y] v1K[xLp+I y]/((xLp+I y)^2-2(xLp+I y)+aSpin^2),
    RR1[yBot] == R1Bot[xLp], RR1'[yBot] == I R1Bot'[xLp]},
    RR1, {y, yMp-fdM, yBp+fdM},
    MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];
  Print["  |R1(1-30i)|=", N[Abs[R1Left[yMp]], 6]];
];

(* ===== Step 3: Source Q(r) (Kerr potential in D†₂) ===== *)
Print["\n=== Step 3: Source Q(r) ==="];

ddagHP[nMax_, s_, om_, lam_, R1Sol_, t0_, x0_, isV_] := Module[
  {hc = SetPrecision[1/200, wp], hW, stT, rSt, nSt, cI, p2, aV, bV, cR, cRp, Rv, Rpv, res},
  hW = nMax + 3; stT = Table[SetPrecision[t0, wp]+j hc, {j, -hW, hW}];
  nSt = 2 hW+1; cI = hW+1;
  rSt = If[TrueQ[isV], Table[SetPrecision[x0,wp]+I t, {t, stT}], Table[t+I SetPrecision[x0,wp], {t, stT}]];
  Rv = R1Sol[SetPrecision[t0,wp]];
  Rpv = If[TrueQ[isV], -I R1Sol'[SetPrecision[t0,wp]], R1Sol'[SetPrecision[t0,wp]]];
  p2 = aV = bV = Table[SetPrecision[0,wp], nSt];
  Do[Module[{ri=rSt[[i]], kk, dd},
    dd = ri^2-2 ri+aSpin^2;
    kk = (ri^2+aSpin^2) om - mL aSpin;
    p2[[i]] = I kk/dd + 4(ri-1)/dd;
    aV[[i]] = -(s+1)(2 ri-2)/dd;
    bV[[i]] = -((kk^2+2 I s(ri-1)kk)/dd+4 I s om ri+lam)/dd], {i, nSt}];
  cR = Table[SetPrecision[1,wp], nSt]; cRp = Table[SetPrecision[0,wp], nSt];
  res = {Rv};
  Do[Module[{cw=hW+1-step, nR, nRp},
    nR = nRp = Table[SetPrecision[0,wp], nSt];
    Do[Module[{idx=cI+j},
      nR[[idx]]=(cR[[idx+1]]-cR[[idx-1]])/(2 hc)+cRp[[idx]] bV[[idx]]+p2[[idx]] cR[[idx]];
      nRp[[idx]]=cR[[idx]]+(cRp[[idx+1]]-cRp[[idx-1]])/(2 hc)+cRp[[idx]] aV[[idx]]+p2[[idx]] cRp[[idx]]],
    {j, -(cw-1), cw-1}]; cR=nR; cRp=nRp;
    AppendTo[res, cR[[cI]] Rv+cRp[[cI]] Rpv]], {step, 1, nMax}]; res];

(* For Schwarzschild angular coupling: gam=gambar=r, A3/A4 not needed *)
qHP[R1Sol_, t0_, x0_, isV_] := Module[{dArr, rC, a1v, a2v},
  dArr = ddagHP[6, sP, omegaL, lambdaL, R1Sol, t0, x0, isV];
  rC = If[TrueQ[isV], SetPrecision[x0,wp]+I SetPrecision[t0,wp], SetPrecision[t0,wp]+I SetPrecision[x0,wp]];
  a1v = SourceA1[dArr, rC, rC]; a2v = SourceA2[dArr, rC, rC];
  a1v cg1+a2v cg2];

fdM = SetPrecision[1/10, wp];
xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];

rYg = Table[SetPrecision[yBot+(yMax-yBot)j/nPtsV, wp], {j, nPtsV, 0, -1}];
bXg = Table[SetPrecision[xR+(xL-xR)j/nPtsH, wp], {j, 0, nPtsH}];
lYg = Table[SetPrecision[yBot+(yMax-yBot)j/nPtsV, wp], {j, 0, nPtsV}];

Print["  Right leg Q (", Length[rYg], " pts)..."];
QR = Table[qHP[R1Right, rYg[[i]], xR, True], {i, Length[rYg]}];
Print["  Bottom leg Q (", Length[bXg], " pts)..."];
QB = Table[qHP[R1Bot, bXg[[i]], yBot, False], {i, Length[bXg]}];
Print["  Left leg Q (", Length[lYg], " pts)..."];
QL = Table[qHP[R1Left, lYg[[i]], xL, True], {i, Length[lYg]}];

(* ===== Step 4: Second-order ODE (Kerr potential at ω₂) ===== *)
Print["\n=== Step 4: Second-order ODE ==="];
Module[{QRI, QBI, QLI, aQval, rA, rB, bcR, bcdR, bcL, bcdL,
  mHR, mHRp, mPR, mPRp, mHL, mHLp, mPL, mPLp, E1, E2, Eval, xi44,
  sigP2, v2K},

  QRI = Interpolation[Transpose[{rYg, QR}], InterpolationOrder->3];
  QBI = Interpolation[Transpose[{bXg, QB}], InterpolationOrder->3];
  QLI = Interpolation[Transpose[{lYg, QL}], InterpolationOrder->3];
  rA = xRp+I yMp; rB = xLp+I yMp;

  sigP2 = 2 sigmaK;
  aQval = 2+rp+I lambdaQ/(2 omegaQ)-8 I rp omegaL;
  Print["  a_Q=", N[aQval, 15]];

  (* Asymptotic BC using the first-order Leaver-type asymptotic *)
  xQfn[r_] := Exp[2 I omegaL r] (r-rp)^(-2 I sigP2) r^(2(2 I omegaL+I sigP2));
  dxQfn[r_] := xQfn[r] 2(I omegaL+(-I sigP2)/(r-rp)+(2 I omegaL+I sigP2)/r);

  Module[{xQ, dxQ, dlt, gR, dgR},
    xQ=xQfn[rA]; dxQ=dxQfn[rA]; dlt=rA^2-2 rA+aSpin^2;
    gR=(rA-rp) dlt xQ; dgR=dlt xQ+(rA-rp)(2 rA-2) xQ+(rA-rp) dlt dxQ;
    bcR=(1+aQval/rA) gR; bcdR=I((1+aQval/rA) dgR-aQval/rA^2 gR)];
  Module[{xQ, dxQ, dlt, gR, dgR},
    xQ=xQfn[rB]; dxQ=dxQfn[rB]; dlt=rB^2-2 rB+aSpin^2;
    gR=(rB-rp) dlt xQ; dgR=dlt xQ+(rB-rp)(2 rB-2) xQ+(rB-rp) dlt dxQ;
    bcL=(1+aQval/rB) gR; bcdL=I((1+aQval/rB) dgR-aQval/rB^2 gR)];
  Print["  |BC_R|=", N[Abs[bcR], 6], " |BC_L|=", N[Abs[bcL], 6]];

  v2K[r_] := Module[{dd, kq},
    dd = r^2-2 r+aSpin^2;
    kq = (r^2+aSpin^2) omegaQ - mQ aSpin;
    (kq^2-4 I kq(r-1))/dd-8 I omegaQ r+lambdaQ];

  Print["  Right vertical ODE..."];
  Module[{dV, VV},
    dV[y_?NumericQ] := (xRp+I y)^2-2(xRp+I y)+aSpin^2; VV[y_?NumericQ] := v2K[xRp+I y];
    homR2 = RR /. NDSolve[{RR''[y]==2 I(xRp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
      RR[yMax]==bcR, RR'[yMax]==bcdR}, RR, {y, yBp, yMp},
      MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
    partR2 = RR /. NDSolve[{RR''[y]==-QRI[y]/dV[y]+2 I(xRp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
      RR[yMax]==0, RR'[yMax]==0}, RR, {y, yBp, yMp},
      MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]]];
  Print["  |hom|=", N[Abs[homR2[yBp]], 6], " |part|=", N[Abs[partR2[yBp]], 6]];

  Print["  Bottom horizontal ODE..."];
  Module[{dH, VH},
    dH[x_?NumericQ] := (x+I yBp)^2-2(x+I yBp)+aSpin^2; VH[x_?NumericQ] := v2K[x+I yBp];
    hB2 = RR /. NDSolve[{RR''[x]==2(x+I yBp-1)/dH[x] RR'[x]-RR[x] VH[x]/dH[x],
      RR[xR]==homR2[yBp], RR'[xR]==-I homR2'[yBp]}, RR, {x, xLp, xRp},
      MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
    pB2 = RR /. NDSolve[{RR''[x]==QBI[x]/dH[x]+2(x+I yBp-1)/dH[x] RR'[x]-RR[x] VH[x]/dH[x],
      RR[xR]==partR2[yBp], RR'[xR]==-I partR2'[yBp]}, RR, {x, xLp, xRp},
      MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
    mHR=hB2[xLp]; mHRp=I hB2'[xLp]; mPR=pB2[xLp]; mPRp=I pB2'[xLp]];
  Print["  PathA: |hom|=", N[Abs[mHR], 6], " |part|=", N[Abs[mPR], 6]];
  Print["  hom/part ratio = ", N[Abs[mHR]/Abs[mPR], 5]];

  Print["  Left vertical ODE..."];
  Module[{dV, VV},
    dV[y_?NumericQ] := (xLp+I y)^2-2(xLp+I y)+aSpin^2; VV[y_?NumericQ] := v2K[xLp+I y];
    homL2 = RR /. NDSolve[{RR''[y]==2 I(xLp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
      RR[yMax]==bcL, RR'[yMax]==bcdL}, RR, {y, yBp, yMp},
      MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
    partL2 = RR /. NDSolve[{RR''[y]==-QLI[y]/dV[y]+2 I(xLp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
      RR[yMax]==0, RR'[yMax]==0}, RR, {y, yBp, yMp},
      MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
    mHL=homL2[yBp]; mHLp=homL2'[yBp]; mPL=partL2[yBp]; mPLp=partL2'[yBp]];
  Print["  PathB: |hom|=", N[Abs[mHL], 6], " |part|=", N[Abs[mPL], 6]];

  (* ===== Step 5: Extract excitation factor ===== *)
  Print["\n=== Step 5: Excitation factor ==="];
  E1 = (mPL-mPR)/(mHR-mHL); E2 = (mPLp-mPRp)/(mHRp-mHLp);
  Eval = (E1+E2)/2;
  Print["  E1=", N[E1, 10], " E2=", N[E2, 10]];
  Print["  |E1|=", N[Abs[E1], 8], " |E2|=", N[Abs[E2], 8]];

  xi44 = Eval/(2 omegaL^6 sumAn^2 Sqrt[2 Pi]);
  Print["\n  *** |ξ_{44}| = ", N[Abs[xi44], 10], " ***"];

  (* Paper II fit values for comparison *)
  Print["  Paper II fit for a=0.3: ~0.133 (interpolated)"];
  Print["  Schwarzschild: 0.137"];
  Print["  ξ_{44} = ", N[xi44, 12]];
];

Print["\n=== Done ==="];
