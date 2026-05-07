(* Plan 6 M0: Precision control experiment *)
(* Sweep QNM precision to determine minimum required for accurate ξ_{44} *)
(* Uses the working L-shaped contour algorithm from p6_excitation_schw.wl *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "packages"}]];
Needs["KerrGeometry`"];
Needs["SpinWeightedHarmonics`"];
Needs["SourceTerm`"];

lL = 2; mL = 2; lQ = 4; mQ = 4;
sP = 2; sC = -2;
xR = 3; xL = 1; yMax = -30; yBot = -5;
nPtsV = 60; nPtsH = 20;
nLvr = 300;

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - lL(lL + 1) + (sP^2 - 1);
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - (sP^2 - 1) - 1;

(* Load full-precision QNM *)
Get[FileNameJoin[{baseDir, "tests", "qnm_hp_value.m"}]];

(* Compute angular coupling once at high precision *)
Print["=== Computing angular coupling (once) ==="];
coupling = AngularCoupling[lL, mL, lQ, 80];
cg1Full = coupling["cg1"];
cg2Full = coupling["cg2"];
Print["  cg1 = ", N[cg1Full, 15], "  cg2 = ", N[cg2Full, 15]];

(* Full excitation factor computation at a given wp *)
computeXi[wp_Integer] := Module[
  {omegaL, lambdaL, omegaQ, lambdaQ, aCoeffs, lvrHP, sumAn, nLvrLocal,
   s1c = -(sP + 1), fdM, xRp, xLp, yBp, yMp,
   R1bc, R1pbc, R1real, R1Right, R1Bot, R1Left,
   rYg, bXg, lYg, QR, QB, QL, cg1, cg2,
   v1, v2, ddagHP, qHP, result},

  omegaL = SetPrecision[omegaHP220, wp];
  lambdaL = SetPrecision[lL(lL + 1) - sP(sP + 1), wp];
  omegaQ = 2 omegaL;
  lambdaQ = SetPrecision[lQ(lQ + 1) - sC(sC + 1), wp];
  cg1 = SetPrecision[cg1Full, wp];
  cg2 = SetPrecision[cg2Full, wp];

  (* Scale Leaver terms with wp: precision drops ~0.45 digits/term *)
  nLvrLocal = Min[nLvr, Max[50, Round[wp * 2/3]]];

  (* Leaver coefficients *)
  aCoeffs = Table[SetPrecision[0, wp], {nLvrLocal + 1}];
  aCoeffs[[1]] = SetPrecision[1, wp];
  aCoeffs[[2]] = -schwBeta[0, omegaL]/schwAlpha[0, omegaL];
  Do[aCoeffs[[n + 1]] = -(schwBeta[n - 1, omegaL] aCoeffs[[n]] +
    schwGamma[n - 1, omegaL] aCoeffs[[n - 1]])/schwAlpha[n - 1, omegaL],
  {n, 2, nLvrLocal}];
  lvrHP = aCoeffs;
  sumAn = Total[lvrHP];

  (* Leaver evaluator *)
  lvrEval[rVal_] := Module[{rp=2, rm=0, u, sigP, pf, sm, dsm, dudr, dlnPf, rHP = SetPrecision[rVal, wp]},
    u = (rHP-rp)/(rHP-rm); sigP = 2 omegaL;
    pf = Exp[I omegaL rHP] (rHP-rp)^(-I sigP) (rHP-rm)^(2 I omegaL+I sigP);
    sm = lvrHP[[nLvrLocal+1]]; Do[sm = sm u + lvrHP[[n+1]], {n, nLvrLocal-1, 0, -1}];
    dsm = nLvrLocal lvrHP[[nLvrLocal+1]]; Do[dsm = dsm u + n lvrHP[[n+1]], {n, nLvrLocal-1, 1, -1}];
    dudr = (rm-rp)/(rHP-rm)^2;
    dlnPf = I omegaL + (-I sigP)/(rHP-rp) + (2 I omegaL+I sigP)/(rHP-rm);
    {pf sm, pf dlnPf sm + pf dsm dudr}
  ];

  v1[r_] := Module[{dd=r^2-2 r, kk=r^2 omegaL}, (kk^2+2 I sP (r-1) kk)/dd+4 I sP omegaL r+lambdaL];

  fdM = SetPrecision[1/10, wp];
  xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
  yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];

  (* Step 2: First-order ODE propagation *)
  {R1bc, R1pbc} = lvrEval[50];

  R1real = RR1 /. NDSolve[{RR1''[r] == s1c (2 r-2)/(r^2-2 r) RR1'[r] - RR1[r] v1[r]/(r^2-2 r),
    RR1[50] == R1bc, RR1'[50] == R1pbc}, RR1, {r, SetPrecision[2, wp]+1/10, SetPrecision[50, wp]+1/10},
    MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];

  R1Right = (RR1 /. NDSolve[{RR1''[y] == I s1c 2(xRp+I y-1)/((xRp+I y)^2-2(xRp+I y)) RR1'[y] +
    RR1[y] v1[xRp+I y]/((xRp+I y)^2-2(xRp+I y)), RR1[0] == R1real[xRp], RR1'[0] == I R1real'[xRp]},
    RR1, {y, yMp-fdM, fdM}, MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]]);

  R1Bot = (RR1 /. NDSolve[{RR1''[x] == s1c 2(x+I yBp-1)/((x+I yBp)^2-2(x+I yBp)) RR1'[x] -
    RR1[x] v1[x+I yBp]/((x+I yBp)^2-2(x+I yBp)), RR1[xR] == R1Right[yBp], RR1'[xR] == -I R1Right'[yBp]},
    RR1, {x, xLp-fdM, xRp+fdM}, MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]]);

  R1Left = (RR1 /. NDSolve[{RR1''[y] == I s1c 2(xLp+I y-1)/((xLp+I y)^2-2(xLp+I y)) RR1'[y] +
    RR1[y] v1[xLp+I y]/((xLp+I y)^2-2(xLp+I y)), RR1[yBot] == R1Bot[xLp], RR1'[yBot] == I R1Bot'[xLp]},
    RR1, {y, yMp-fdM, yBp+fdM}, MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]]);

  (* Step 3: Source Q(r) *)
  ddagHP[nMax_, s_, om_, lam_, R1Sol_, t0_, x0_, isV_] := Module[
    {hc = SetPrecision[1/200, wp], hW, stT, rSt, nSt, cI, p2, aV, bV, cR, cRp, Rv, Rpv, res},
    hW = nMax + 3; stT = Table[SetPrecision[t0, wp]+j hc, {j, -hW, hW}];
    nSt = 2 hW+1; cI = hW+1;
    rSt = If[TrueQ[isV], Table[SetPrecision[x0,wp]+I t, {t, stT}], Table[t+I SetPrecision[x0,wp], {t, stT}]];
    Rv = R1Sol[SetPrecision[t0,wp]];
    Rpv = If[TrueQ[isV], -I R1Sol'[SetPrecision[t0,wp]], R1Sol'[SetPrecision[t0,wp]]];
    p2 = aV = bV = Table[SetPrecision[0,wp], nSt];
    Do[Module[{ri=rSt[[i]], kk, dd}, kk=om ri^2; dd=ri^2-2 ri;
      p2[[i]]=I kk/dd+4(ri-1)/dd; aV[[i]]=-(s+1)(2 ri-2)/dd;
      bV[[i]]=-((kk^2+2 I s (ri-1) kk)/dd+4 I s om ri+lam)/dd], {i, nSt}];
    cR = Table[SetPrecision[1,wp], nSt]; cRp = Table[SetPrecision[0,wp], nSt];
    res = {Rv};
    Do[Module[{cw=hW+1-step, nR, nRp},
      nR = nRp = Table[SetPrecision[0,wp], nSt];
      Do[Module[{idx=cI+j},
        nR[[idx]] = (cR[[idx+1]]-cR[[idx-1]])/(2 hc)+cRp[[idx]] bV[[idx]]+p2[[idx]] cR[[idx]];
        nRp[[idx]] = cR[[idx]]+(cRp[[idx+1]]-cRp[[idx-1]])/(2 hc)+cRp[[idx]] aV[[idx]]+p2[[idx]] cRp[[idx]]],
      {j, -(cw-1), cw-1}]; cR=nR; cRp=nRp;
      AppendTo[res, cR[[cI]] Rv+cRp[[cI]] Rpv]], {step, 1, nMax}]; res];

  qHP[R1Sol_, t0_, x0_, isV_] := Module[{dArr, rC, a1v, a2v},
    dArr = ddagHP[6, sP, omegaL, lambdaL, R1Sol, t0, x0, isV];
    rC = If[TrueQ[isV], SetPrecision[x0,wp]+I SetPrecision[t0,wp], SetPrecision[t0,wp]+I SetPrecision[x0,wp]];
    a1v = SourceA1[dArr, rC, rC]; a2v = SourceA2[dArr, rC, rC];
    a1v cg1+a2v cg2];

  rYg = Table[SetPrecision[yBot+(yMax-yBot) j/nPtsV, wp], {j, nPtsV, 0, -1}];
  bXg = Table[SetPrecision[xR+(xL-xR) j/nPtsH, wp], {j, 0, nPtsH}];
  lYg = Table[SetPrecision[yBot+(yMax-yBot) j/nPtsV, wp], {j, 0, nPtsV}];

  QR = Table[qHP[R1Right, rYg[[i]], xR, True], {i, Length[rYg]}];
  QB = Table[qHP[R1Bot, bXg[[i]], yBot, False], {i, Length[bXg]}];
  QL = Table[qHP[R1Left, lYg[[i]], xL, True], {i, Length[lYg]}];

  (* Step 4: Second-order ODE *)
  Module[{QRI, QBI, QLI, rp=2, aQval, rA, rB, bcR, bcdR, bcL, bcdL,
    mHR, mHRp, mPR, mPRp, mHL, mHLp, mPL, mPLp, E1, E2, Eval, xi44},
    QRI = Interpolation[Transpose[{rYg, QR}], InterpolationOrder->3];
    QBI = Interpolation[Transpose[{bXg, QB}], InterpolationOrder->3];
    QLI = Interpolation[Transpose[{lYg, QL}], InterpolationOrder->3];
    rA = xRp+I yMp; rB = xLp+I yMp;
    aQval = 2+rp+I lambdaQ/(2 omegaQ)-8 I rp omegaL;

    Module[{sigP=2 omegaL},
      xQfn[r_] := Exp[2 I omegaL r] (r-rp)^(-2 I sigP) r^(2(2 I omegaL+I sigP));
      dxQfn[r_] := xQfn[r] 2(I omegaL+(-I sigP)/(r-rp)+(2 I omegaL+I sigP)/r)];

    Module[{xQ, dxQ, dlt, gR, dgR},
      xQ=xQfn[rA]; dxQ=dxQfn[rA]; dlt=rA^2-2 rA;
      gR=(rA-rp) dlt xQ; dgR=dlt xQ+(rA-rp)(2 rA-2) xQ+(rA-rp) dlt dxQ;
      bcR=(1+aQval/rA) gR; bcdR=I((1+aQval/rA) dgR-aQval/rA^2 gR)];

    Module[{xQ, dxQ, dlt, gR, dgR},
      xQ=xQfn[rB]; dxQ=dxQfn[rB]; dlt=rB^2-2 rB;
      gR=(rB-rp) dlt xQ; dgR=dlt xQ+(rB-rp)(2 rB-2) xQ+(rB-rp) dlt dxQ;
      bcL=(1+aQval/rB) gR; bcdL=I((1+aQval/rB) dgR-aQval/rB^2 gR)];

    v2[r_] := Module[{dd=r^2-2 r, kq=r^2 omegaQ}, (kq^2-4 I kq (r-1))/dd-8 I omegaQ r+lambdaQ];

    Module[{dV, VV},
      dV[y_?NumericQ] := (xRp+I y)^2-2(xRp+I y); VV[y_?NumericQ] := v2[xRp+I y];
      homR2 = RR /. NDSolve[{RR''[y]==2 I(xRp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
        RR[yMax]==bcR, RR'[yMax]==bcdR}, RR, {y, yBp, yMp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
      partR2 = RR /. NDSolve[{RR''[y]==-QRI[y]/dV[y]+2 I(xRp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
        RR[yMax]==0, RR'[yMax]==0}, RR, {y, yBp, yMp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]]];

    Module[{dH, VH},
      dH[x_?NumericQ] := (x+I yBp)^2-2(x+I yBp); VH[x_?NumericQ] := v2[x+I yBp];
      hB2 = RR /. NDSolve[{RR''[x]==2(x+I yBp-1)/dH[x] RR'[x]-RR[x] VH[x]/dH[x],
        RR[xR]==homR2[yBp], RR'[xR]==-I homR2'[yBp]}, RR, {x, xLp, xRp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
      pB2 = RR /. NDSolve[{RR''[x]==QBI[x]/dH[x]+2(x+I yBp-1)/dH[x] RR'[x]-RR[x] VH[x]/dH[x],
        RR[xR]==partR2[yBp], RR'[xR]==-I partR2'[yBp]}, RR, {x, xLp, xRp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
      mHR=hB2[xLp]; mHRp=I hB2'[xLp]; mPR=pB2[xLp]; mPRp=I pB2'[xLp]];

    Module[{dV, VV},
      dV[y_?NumericQ] := (xLp+I y)^2-2(xLp+I y); VV[y_?NumericQ] := v2[xLp+I y];
      homL2 = RR /. NDSolve[{RR''[y]==2 I(xLp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
        RR[yMax]==bcL, RR'[yMax]==bcdL}, RR, {y, yBp, yMp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
      partL2 = RR /. NDSolve[{RR''[y]==-QLI[y]/dV[y]+2 I(xLp+I y-1)/dV[y] RR'[y]+RR[y] VV[y]/dV[y],
        RR[yMax]==0, RR'[yMax]==0}, RR, {y, yBp, yMp},
        MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
      mHL=homL2[yBp]; mHLp=homL2'[yBp]; mPL=partL2[yBp]; mPLp=partL2'[yBp]];

    E1 = (mPL-mPR)/(mHR-mHL); E2 = (mPLp-mPRp)/(mHRp-mHLp);
    Eval = (E1+E2)/2;
    xi44 = Eval/(2 omegaL^6 sumAn^2 Sqrt[2 Pi]);
    result = <|"wp"->wp, "xi44"->N[xi44, 15], "absXi"->N[Abs[xi44], 10],
      "E1"->N[E1, 10], "E2"->N[E2, 10], "sumAnPrec"->Round[Precision[sumAn]]|>;
  ];
  result
];

(* === Main sweep === *)
Print["\n=== Precision Sweep: QNM truncated to various digit counts ==="];
Print["  (Working precision = digit count for each run)\n"];

wpList = {30, 40, 50, 75, 100, 150, 200};
results = {};

Do[
  Print["--- wp = ", wp, " ---"];
  t0 = AbsoluteTime[];
  Block[{$MessageList = {}},
    Quiet[
      res = computeXi[wp],
      {NDSolve::precw, NIntegrate::slwcon, NIntegrate::eincr, General::stop}
    ];
  ];
  dt = Round[AbsoluteTime[] - t0, 0.1];
  Print["  |xi_{44}| = ", res["absXi"], "  sumAn prec = ", res["sumAnPrec"], "  t = ", dt, "s"];
  AppendTo[results, res];
, {wp, wpList}];

(* === Summary table === *)
Print["\n\n=== PRECISION SWEEP RESULTS ==="];
Print["wp\t|xi_{44}|\terror_vs_0.137\tsumAn_prec"];
Print["--\t---------\t-----------\t----------"];
Do[
  err = N[100 Abs[r["absXi"] - 0.137]/0.137, 3];
  Print[r["wp"], "\t", r["absXi"], "\t", err, "%\t\t", r["sumAnPrec"]];
, {r, results}];

Print["\n=== Minimum precision analysis ==="];
Module[{good5, good1},
  good5 = Select[results, Abs[#["absXi"] - 0.137]/0.137 < 0.05 &];
  good1 = Select[results, Abs[#["absXi"] - 0.137]/0.137 < 0.01 &];
  If[Length[good5] > 0,
    Print["  5% accuracy: minimum wp = ", Min[#["wp"] & /@ good5]],
    Print["  5% accuracy: NOT achieved at any tested wp"]];
  If[Length[good1] > 0,
    Print["  1% accuracy: minimum wp = ", Min[#["wp"] & /@ good1]],
    Print["  1% accuracy: NOT achieved at any tested wp"]];
];

Print["\n=== Done ==="];
