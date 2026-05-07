(* Plan 6 M3: Kerr excitation factor — convention-consistent approach *)
(* KEY FIX: Extract sumAn for diagnostic convention NUMERICALLY from R1(r_large) *)
(* by dividing out the diagnostic prefactor. This avoids needing the diagnostic *)
(* recurrence (which doesn't exist as a 3-term recurrence for Kerr). *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "packages"}]];
Needs["KerrGeometry`"];
Needs["SpinWeightedHarmonics`"];
Needs["SourceTerm`"];
Needs["TeukolskyEquation`"];
Needs["HighPrecQNM`"];

wp = 80;
lL = 2; mL = 2; lQ = 4; mQ = 4;
sP = 2; sC = -2;
xR = 3; xL = 1; yMax = -30; yBot = -5;
nPtsV = 60; nPtsH = 20;
rLarge = SetPrecision[100, wp];

Print["=== Angular coupling ==="];
coupling = AngularCoupling[lL, mL, lQ, 80];
cg1Full = coupling["cg1"];
cg2Full = coupling["cg2"];
Print["  cg1=", N[cg1Full, 12], " cg2=", N[cg2Full, 12]];

computeXi[aSpin_, omegaLin_, AlmIn_] := Module[
  {omegaL, lambdaL, omegaQ, lambdaQ, rp, rm, sigmaK, dr,
   nLvr, lvrHP, sumAnLeav,
   s1c = -(sP + 1), fdM, xRp, xLp, yBp, yMp,
   pfDiag, sumAnDiag,
   R1bc, R1pbc, R1real, R1Right, R1Bot, R1Left, v1K,
   rYg, bXg, lYg, QR, QB, QL,
   ddagHP, qHP, cg1, cg2, Eval, xi44},

  omegaL = SetPrecision[omegaLin, wp];
  lambdaL = SetPrecision[AlmIn - sP(sP + 1), wp];
  omegaQ = 2 omegaL;
  lambdaQ = SetPrecision[lQ(lQ + 1) - sC(sC + 1), wp];
  rp = SetPrecision[1 + Sqrt[1 - aSpin^2], wp];
  rm = SetPrecision[1 - Sqrt[1 - aSpin^2], wp];
  dr = rp - rm;
  sigmaK = SetPrecision[(2 omegaL rp - mL aSpin)/dr, wp];
  cg1 = SetPrecision[cg1Full, wp];
  cg2 = SetPrecision[cg2Full, wp];

  (* === Step 1: Leaver series for initial conditions at rLarge === *)
  nLvr = Min[300, Max[80, Round[wp]]];
  lvrHP = LeaverCoefficients[omegaL, sP, lL, mL, aSpin, AlmIn, nLvr,
    "Method" -> "Forward", "WorkingPrecision" -> wp];
  sumAnLeav = Total[lvrHP];
  Print["  nLvr=", nLvr, " sumAnLeav prec=", Round[Precision[sumAnLeav]]];

  (* Evaluate Leaver series at rLarge for IC *)
  Module[{u, pfLeav, sm, dsm, dudr, dlnPf, rHP = rLarge},
    u = (rHP - rp)/(rHP - rm);
    pfLeav = Exp[I omegaL rHP] (rHP - rp)^(-1 - sP + I omegaL + I sigmaK) *
             (rHP - rm)^(-sP - I omegaL + I sigmaK);
    sm = lvrHP[[nLvr]]; Do[sm = sm u + lvrHP[[n + 1]], {n, nLvr - 2, 0, -1}];
    dsm = (nLvr - 1) lvrHP[[nLvr]]; Do[dsm = dsm u + n lvrHP[[n + 1]], {n, nLvr - 2, 1, -1}];
    dudr = (rm - rp)/(rHP - rm)^2;
    Module[{dlnP = I omegaL + (-1 - sP + I omegaL + I sigmaK)/(rHP - rp) +
                    (-sP - I omegaL + I sigmaK)/(rHP - rm)},
      R1bc = pfLeav sm;
      R1pbc = pfLeav dlnP sm + pfLeav dsm dudr;
    ];

    (* KEY: extract diagnostic convention's sumAn from R1(rLarge) *)
    pfDiag = Exp[I omegaL rHP] (rHP - rp)^(-I sigmaK) (rHP - rm)^(2 I omegaL + I sigmaK);
    sumAnDiag = R1bc / pfDiag;
    Print["  R1(", N[rHP], ") = ", N[R1bc, 10]];
    Print["  |sumAnDiag| = ", N[Abs[sumAnDiag], 10], " prec=", Round[Precision[sumAnDiag]]];
    Print["  |sumAnLeav| = ", N[Abs[sumAnLeav], 10]];
  ];

  (* === Step 2: First-order ODE propagation on L-shaped contour === *)
  fdM = SetPrecision[1/10, wp];
  xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
  yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];

  v1K[r_] := Module[{dd, kk},
    dd = r^2 - 2 r + aSpin^2;
    kk = (r^2 + aSpin^2) omegaL - mL aSpin;
    (kk^2 + 2 I sP (r - 1) kk)/dd + 4 I sP omegaL r + lambdaL];

  R1real = RR1 /. NDSolve[{
    RR1''[r] == s1c (2 r - 2)/(r^2 - 2 r + aSpin^2) RR1'[r] - RR1[r] v1K[r]/(r^2 - 2 r + aSpin^2),
    RR1[rLarge] == R1bc, RR1'[rLarge] == R1pbc}, RR1,
    {r, rp + 1/10, rLarge + 1/10},
    MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];

  R1Right = RR1 /. NDSolve[{
    RR1''[y] == I s1c 2(xRp+I y-1)/((xRp+I y)^2-2(xRp+I y)+aSpin^2) RR1'[y] +
      RR1[y] v1K[xRp+I y]/((xRp+I y)^2-2(xRp+I y)+aSpin^2),
    RR1[0] == R1real[xRp], RR1'[0] == I R1real'[xRp]},
    RR1, {y, yMp-fdM, fdM},
    MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];

  R1Bot = RR1 /. NDSolve[{
    RR1''[x] == s1c 2(x+I yBp-1)/((x+I yBp)^2-2(x+I yBp)+aSpin^2) RR1'[x] -
      RR1[x] v1K[x+I yBp]/((x+I yBp)^2-2(x+I yBp)+aSpin^2),
    RR1[xR] == R1Right[yBp], RR1'[xR] == -I R1Right'[yBp]},
    RR1, {x, xLp-fdM, xRp+fdM},
    MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];

  R1Left = RR1 /. NDSolve[{
    RR1''[y] == I s1c 2(xLp+I y-1)/((xLp+I y)^2-2(xLp+I y)+aSpin^2) RR1'[y] +
      RR1[y] v1K[xLp+I y]/((xLp+I y)^2-2(xLp+I y)+aSpin^2),
    RR1[yBot] == R1Bot[xLp], RR1'[yBot] == I R1Bot'[xLp]},
    RR1, {y, yMp-fdM, yBp+fdM},
    MaxSteps -> Infinity, WorkingPrecision -> wp, Method -> "StiffnessSwitching"][[1]];

  Print["  |R1(xR)| = ", N[Abs[R1real[xRp]], 8]];

  (* === Step 3: Source Q(r) === *)
  ddagHP[nMax_, s_, om_, lam_, R1Sol_, t0_, x0_, isV_] := Module[
    {hc=SetPrecision[1/200, wp], hW, stT, rSt, nSt, cI, p2, aV, bV, cR, cRp, Rv, Rpv, res},
    hW=nMax+3; stT=Table[SetPrecision[t0,wp]+j hc, {j, -hW, hW}];
    nSt=2 hW+1; cI=hW+1;
    rSt=If[TrueQ[isV], Table[SetPrecision[x0,wp]+I t, {t, stT}],
                        Table[t+I SetPrecision[x0,wp], {t, stT}]];
    Rv=R1Sol[SetPrecision[t0,wp]];
    Rpv=If[TrueQ[isV], -I R1Sol'[SetPrecision[t0,wp]], R1Sol'[SetPrecision[t0,wp]]];
    p2=aV=bV=Table[SetPrecision[0,wp], nSt];
    Do[Module[{ri=rSt[[i]], kk, dd},
      dd=ri^2-2 ri+aSpin^2; kk=(ri^2+aSpin^2) om-mL aSpin;
      p2[[i]]=I kk/dd+4(ri-1)/dd; aV[[i]]=-(s+1)(2 ri-2)/dd;
      bV[[i]]=-((kk^2+2 I s(ri-1)kk)/dd+4 I s om ri+lam)/dd], {i, nSt}];
    cR=Table[SetPrecision[1,wp], nSt]; cRp=Table[SetPrecision[0,wp], nSt];
    res={Rv};
    Do[Module[{cw=hW+1-step, nR, nRp},
      nR=nRp=Table[SetPrecision[0,wp], nSt];
      Do[Module[{idx=cI+j},
        nR[[idx]]=(cR[[idx+1]]-cR[[idx-1]])/(2 hc)+cRp[[idx]] bV[[idx]]+p2[[idx]] cR[[idx]];
        nRp[[idx]]=cR[[idx]]+(cRp[[idx+1]]-cRp[[idx-1]])/(2 hc)+cRp[[idx]] aV[[idx]]+p2[[idx]] cRp[[idx]]],
      {j,-(cw-1),cw-1}]; cR=nR; cRp=nRp;
      AppendTo[res, cR[[cI]] Rv+cRp[[cI]] Rpv]], {step, 1, nMax}]; res];

  qHP[R1Sol_, t0_, x0_, isV_] := Module[{dArr, rC, a1v, a2v},
    dArr=ddagHP[6, sP, omegaL, lambdaL, R1Sol, t0, x0, isV];
    rC=If[TrueQ[isV], SetPrecision[x0,wp]+I SetPrecision[t0,wp],
                       SetPrecision[t0,wp]+I SetPrecision[x0,wp]];
    a1v=SourceA1[dArr, rC, rC]; a2v=SourceA2[dArr, rC, rC];
    a1v cg1+a2v cg2];

  rYg=Table[SetPrecision[yBot+(yMax-yBot)j/nPtsV, wp], {j, nPtsV, 0, -1}];
  bXg=Table[SetPrecision[xR+(xL-xR)j/nPtsH, wp], {j, 0, nPtsH}];
  lYg=Table[SetPrecision[yBot+(yMax-yBot)j/nPtsV, wp], {j, 0, nPtsV}];

  QR=Table[qHP[R1Right, rYg[[i]], xR, True], {i, Length[rYg]}];
  QB=Table[qHP[R1Bot, bXg[[i]], yBot, False], {i, Length[bXg]}];
  QL=Table[qHP[R1Left, lYg[[i]], xL, True], {i, Length[lYg]}];

  (* === Step 4: Second-order ODE with DIAGNOSTIC convention BCs === *)
  Module[{QRI, QBI, QLI, aQval, rA, rB, bcR, bcdR, bcL, bcdL,
    mHR, mHRp, mPR, mPRp, mHL, mHLp, mPL, mPLp, E1, E2, v2K,
    sigP2, homR2, partR2, hB2, pB2, homL2, partL2},

    QRI=Interpolation[Transpose[{rYg, QR}], InterpolationOrder->3];
    QBI=Interpolation[Transpose[{bXg, QB}], InterpolationOrder->3];
    QLI=Interpolation[Transpose[{lYg, QL}], InterpolationOrder->3];
    rA=xRp+I yMp; rB=xLp+I yMp;
    sigP2 = 2 sigmaK;
    aQval = 2+rp+I lambdaQ/(2 omegaQ)-8 I rp omegaL;

    (* Diagnostic convention xQfn for second-order equation *)
    xQfn[r_] := Exp[2 I omegaL r] (r-rp)^(-2 I sigP2) (r-rm)^(2 I omegaQ + 2 I sigP2);
    dxQfn[r_] := xQfn[r] (2 I omegaL + (-2 I sigP2)/(r-rp) + (2 I omegaQ + 2 I sigP2)/(r-rm));

    Module[{xQ, dxQ, dlt, gR, dgR},
      xQ=xQfn[rA]; dxQ=dxQfn[rA]; dlt=rA^2-2 rA+aSpin^2;
      gR=(rA-rp) dlt xQ; dgR=dlt xQ+(rA-rp)(2 rA-2) xQ+(rA-rp) dlt dxQ;
      bcR=(1+aQval/rA) gR; bcdR=I((1+aQval/rA) dgR-aQval/rA^2 gR)];
    Module[{xQ, dxQ, dlt, gR, dgR},
      xQ=xQfn[rB]; dxQ=dxQfn[rB]; dlt=rB^2-2 rB+aSpin^2;
      gR=(rB-rp) dlt xQ; dgR=dlt xQ+(rB-rp)(2 rB-2) xQ+(rB-rp) dlt dxQ;
      bcL=(1+aQval/rB) gR; bcdL=I((1+aQval/rB) dgR-aQval/rB^2 gR)];

    v2K[r_] := Module[{dd, kq},
      dd=r^2-2 r+aSpin^2; kq=(r^2+aSpin^2) omegaQ-mQ aSpin;
      (kq^2-4 I kq(r-1))/dd-8 I omegaQ r+lambdaQ];

    Module[{dV, VV},
      dV[y_?NumericQ] := (xRp+I y)^2-2(xRp+I y)+aSpin^2; VV[y_?NumericQ] := v2K[xRp+I y];
      homR2=RR/. NDSolve[{RR''[y]==2 I(xRp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
        RR[yMax]==bcR, RR'[yMax]==bcdR}, RR, {y, yBp, yMp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
      partR2=RR/. NDSolve[{RR''[y]==-QRI[y]/dV[y]+2 I(xRp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
        RR[yMax]==0, RR'[yMax]==0}, RR, {y, yBp, yMp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]]];

    Module[{dH, VH},
      dH[x_?NumericQ] := (x+I yBp)^2-2(x+I yBp)+aSpin^2; VH[x_?NumericQ] := v2K[x+I yBp];
      hB2=RR/. NDSolve[{RR''[x]==2(x+I yBp-1)/dH[x] RR'[x]-RR[x] VH[x]/dH[x],
        RR[xR]==homR2[yBp], RR'[xR]==-I homR2'[yBp]}, RR, {x, xLp, xRp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
      pB2=RR/. NDSolve[{RR''[x]==QBI[x]/dH[x]+2(x+I yBp-1)/dH[x] RR'[x]-RR[x] VH[x]/dH[x],
        RR[xR]==partR2[yBp], RR'[xR]==-I partR2'[yBp]}, RR, {x, xLp, xRp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
      mHR=hB2[xLp]; mHRp=I hB2'[xLp]; mPR=pB2[xLp]; mPRp=I pB2'[xLp]];

    Module[{dV, VV},
      dV[y_?NumericQ] := (xLp+I y)^2-2(xLp+I y)+aSpin^2; VV[y_?NumericQ] := v2K[xLp+I y];
      homL2=RR/. NDSolve[{RR''[y]==2 I(xLp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
        RR[yMax]==bcL, RR'[yMax]==bcdL}, RR, {y, yBp, yMp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
      partL2=RR/. NDSolve[{RR''[y]==-QLI[y]/dV[y]+2 I(xLp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
        RR[yMax]==0, RR'[yMax]==0}, RR, {y, yBp, yMp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
      mHL=homL2[yBp]; mHLp=homL2'[yBp]; mPL=partL2[yBp]; mPLp=partL2'[yBp]];

    E1=(mPL-mPR)/(mHR-mHL); E2=(mPLp-mPRp)/(mHRp-mHLp);
    Eval=(E1+E2)/2;

    Print["  |E1|=", N[Abs[E1], 8], " |E2|=", N[Abs[E2], 8]];
    Print["  hom/part=", N[Abs[mHR]/Abs[mPR], 5]];

    xi44 = Eval/(2 omegaL^6 sumAnDiag^2 Sqrt[2 Pi]);
    Print["  |xi44| = ", N[Abs[xi44], 10]];
  ];

  N[Abs[xi44], 10]
];

(* ===== Run: Schwarzschild calibration ===== *)
Print["\n=== Schwarzschild a=0 ==="];
Get[FileNameJoin[{baseDir, "tests", "qnm_hp_value.m"}]];
omSchw = omegaHP220;
AlmSchw = SetPrecision[lL(lL+1) - sP(sP-1), wp];
Quiet[
  xiSchw = computeXi[0, omSchw, AlmSchw],
  {NDSolve::precw, NIntegrate::slwcon, NIntegrate::eincr, General::stop}
];
Print["  *** |xi(a=0)| = ", xiSchw, " (target: 0.137) ***"];
Print["  error = ", N[100 Abs[xiSchw - 0.137]/0.137, 4], "%"];

(* ===== Run: Kerr a=0.3 ===== *)
Print["\n=== Kerr a=0.3 ==="];
{omK03, AlmK03} = KerrQNMHP[sP, lL, mL, SetPrecision[3/10, wp], 0, wp];
Print["  omega=", N[omK03, 15], " Alm=", N[AlmK03, 15]];
Quiet[
  xiK03 = computeXi[SetPrecision[3/10, wp], omK03, AlmK03],
  {NDSolve::precw, NIntegrate::slwcon, NIntegrate::eincr, General::stop}
];
Print["  *** |xi(a=0.3)| = ", xiK03, " (target: ~0.133) ***"];
Print["  error = ", N[100 Abs[xiK03 - 0.133]/0.133, 4], "%"];

(* ===== Run: Kerr a=0.5 ===== *)
Print["\n=== Kerr a=0.5 ==="];
{omK05, AlmK05} = KerrQNMHP[sP, lL, mL, SetPrecision[1/2, wp], 0, wp];
Print["  omega=", N[omK05, 15], " Alm=", N[AlmK05, 15]];
Quiet[
  xiK05 = computeXi[SetPrecision[1/2, wp], omK05, AlmK05],
  {NDSolve::precw, NIntegrate::slwcon, NIntegrate::eincr, General::stop}
];
Print["  *** |xi(a=0.5)| = ", xiK05, " (target: ~0.130) ***"];
Print["  error = ", N[100 Abs[xiK05 - 0.130]/0.130, 4], "%"];

(* ===== Summary ===== *)
Print["\n=== SUMMARY ==="];
Print["a\t|xi|_computed\t|xi|_fit\terror"];
Print["0\t", xiSchw, "\t0.137\t", N[100 Abs[xiSchw - 0.137]/0.137, 3], "%"];
Print["0.3\t", xiK03, "\t0.133\t", N[100 Abs[xiK03 - 0.133]/0.133, 3], "%"];
Print["0.5\t", xiK05, "\t0.130\t", N[100 Abs[xiK05 - 0.130]/0.130, 3], "%"];

Print["\n=== Done ==="];
