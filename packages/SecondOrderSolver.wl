(* ::Package:: *)
(* Second-order Teukolsky solver via L-shaped contour integration *)
(* Computes excitation factors ξ for QNM mode coupling *)

BeginPackage["SecondOrderSolver`", {"KerrGeometry`", "SpinWeightedHarmonics`", "SourceTerm`"}];

ExcitationFactor::usage = "ExcitationFactor[omegaL, lL, mL, lQ, opts] computes the excitation factor ξ for second-order QNM coupling (lL,mL)×(lL,mL)->(lQ,2mL). Returns Association with keys: xi, absXi, E1, E2, sumAn, diagnostics.";
ContourSolveSchw::usage = "ContourSolveSchw[omegaL, lL, mL, lQ, wp, opts] computes the excitation factor using the L-shaped contour method for Schwarzschild.";

Options[ExcitationFactor] = {
  "WorkingPrecision" -> 200,
  "xR" -> 3, "xL" -> 1,
  "yMax" -> -30, "yBot" -> -5,
  "nPtsV" -> 60, "nPtsH" -> 20,
  "NLeaver" -> Automatic,
  "AngularCouplingPrecision" -> 80,
  "Verbose" -> True
};

Begin["`Private`"];

M = 1;

schwAlpha[n_, w_, lL_, sP_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_, lL_, sP_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - lL(lL + 1) + (sP^2 - 1);
schwGamma[n_, w_, lL_, sP_] := n^2 - 8 I w n - 16 w^2 - (sP^2 - 1) - 1;

ExcitationFactor[omegaLraw_, lL_Integer, mL_Integer, lQ_Integer, opts:OptionsPattern[]] :=
  ContourSolveSchw[omegaLraw, lL, mL, lQ, opts];

ContourSolveSchw[omegaLraw_, lL_Integer, mL_Integer, lQ_Integer, opts:OptionsPattern[ExcitationFactor]] :=
Module[{wp, xR, xL, yMax, yBot, nPtsV, nPtsH, nLvr, wpAng, verbose,
  sP = 2, sC = -2, mQ, s1c,
  omegaL, lambdaL, omegaQ, lambdaQ, cg1, cg2,
  lvrHP, sumAn, aCoeffs,
  fdM, xRp, xLp, yBp, yMp,
  R1real, R1Right, R1Bot, R1Left,
  rYg, bXg, lYg, QR, QB, QL,
  diag = <||>},

  wp = OptionValue["WorkingPrecision"];
  xR = OptionValue["xR"]; xL = OptionValue["xL"];
  yMax = OptionValue["yMax"]; yBot = OptionValue["yBot"];
  nPtsV = OptionValue["nPtsV"]; nPtsH = OptionValue["nPtsH"];
  wpAng = OptionValue["AngularCouplingPrecision"];
  verbose = OptionValue["Verbose"];
  nLvr = OptionValue["NLeaver"];
  If[nLvr === Automatic, nLvr = Min[300, Max[50, Round[wp * 2/3]]]];

  mQ = 2 mL; s1c = -(sP + 1);
  omegaL = SetPrecision[omegaLraw, wp];
  lambdaL = SetPrecision[lL(lL + 1) - sP(sP + 1), wp];
  omegaQ = 2 omegaL;
  lambdaQ = SetPrecision[lQ(lQ + 1) - sC(sC + 1), wp];

  If[verbose, Print["=== ExcitationFactor: (", lL, ",", mL, ") -> (", lQ, ",", mQ, ") wp=", wp, " ==="]];

  (* Angular coupling *)
  Module[{cpl = AngularCoupling[lL, mL, lQ, wpAng]},
    cg1 = SetPrecision[cpl["cg1"], wp];
    cg2 = SetPrecision[cpl["cg2"], wp];
  ];
  If[verbose, Print["  cg1=", N[cg1, 10], " cg2=", N[cg2, 10]]];

  (* Leaver coefficients via forward recurrence *)
  aCoeffs = Table[SetPrecision[0, wp], {nLvr + 1}];
  aCoeffs[[1]] = SetPrecision[1, wp];
  aCoeffs[[2]] = -schwBeta[0, omegaL, lL, sP]/schwAlpha[0, omegaL, lL, sP];
  Do[aCoeffs[[n + 1]] = -(schwBeta[n - 1, omegaL, lL, sP] aCoeffs[[n]] +
    schwGamma[n - 1, omegaL, lL, sP] aCoeffs[[n - 1]])/schwAlpha[n - 1, omegaL, lL, sP],
  {n, 2, nLvr}];
  lvrHP = aCoeffs;
  sumAn = Total[lvrHP];
  AssociateTo[diag, "sumAnPrec" -> Round[Precision[sumAn]]];
  If[verbose, Print["  Leaver: ", nLvr, " terms, sumAn prec=", Round[Precision[sumAn]]]];

  (* Leaver series evaluator *)
  lvrEval[rVal_] := Module[{rp=2, rm=0, u, sigP, pf, sm, dsm, dudr, dlnPf, rHP=SetPrecision[rVal, wp]},
    u = (rHP-rp)/(rHP-rm); sigP = 2 omegaL;
    pf = Exp[I omegaL rHP] (rHP-rp)^(-I sigP) (rHP-rm)^(2 I omegaL+I sigP);
    sm = lvrHP[[nLvr+1]]; Do[sm = sm u + lvrHP[[n+1]], {n, nLvr-1, 0, -1}];
    dsm = nLvr lvrHP[[nLvr+1]]; Do[dsm = dsm u + n lvrHP[[n+1]], {n, nLvr-1, 1, -1}];
    dudr = (rm-rp)/(rHP-rm)^2;
    dlnPf = I omegaL + (-I sigP)/(rHP-rp) + (2 I omegaL+I sigP)/(rHP-rm);
    {pf sm, pf dlnPf sm + pf dsm dudr}
  ];

  v1[r_] := Module[{dd=r^2-2 r, kk=r^2 omegaL}, (kk^2+2 I sP(r-1)kk)/dd+4 I sP omegaL r+lambdaL];

  fdM = SetPrecision[1/10, wp];
  xRp = SetPrecision[xR, wp]; xLp = SetPrecision[xL, wp];
  yBp = SetPrecision[yBot, wp]; yMp = SetPrecision[yMax, wp];

  (* First-order ODE propagation along L-shaped contour *)
  Module[{R1bc, R1pbc},
    {R1bc, R1pbc} = lvrEval[50];
    If[verbose, Print["  R1 IC at r=50: |R1|=", N[Abs[R1bc], 6], " Prec=", Round[Precision[R1bc]]]];

    R1real = RR1 /. NDSolve[{RR1''[r]==s1c(2 r-2)/(r^2-2 r) RR1'[r]-RR1[r] v1[r]/(r^2-2 r),
      RR1[50]==R1bc, RR1'[50]==R1pbc}, RR1, {r, SetPrecision[2,wp]+1/10, SetPrecision[50,wp]+1/10},
      MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];
  ];

  R1Right = RR1 /. NDSolve[{RR1''[y]==I s1c 2(xRp+I y-1)/((xRp+I y)^2-2(xRp+I y)) RR1'[y]+
    RR1[y] v1[xRp+I y]/((xRp+I y)^2-2(xRp+I y)), RR1[0]==R1real[xRp], RR1'[0]==I R1real'[xRp]},
    RR1, {y, yMp-fdM, fdM}, MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];

  R1Bot = RR1 /. NDSolve[{RR1''[x]==s1c 2(x+I yBp-1)/((x+I yBp)^2-2(x+I yBp)) RR1'[x]-
    RR1[x] v1[x+I yBp]/((x+I yBp)^2-2(x+I yBp)), RR1[xR]==R1Right[yBp], RR1'[xR]==-I R1Right'[yBp]},
    RR1, {x, xLp-fdM, xRp+fdM}, MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];

  R1Left = RR1 /. NDSolve[{RR1''[y]==I s1c 2(xLp+I y-1)/((xLp+I y)^2-2(xLp+I y)) RR1'[y]+
    RR1[y] v1[xLp+I y]/((xLp+I y)^2-2(xLp+I y)), RR1[yBot]==R1Bot[xLp], RR1'[yBot]==I R1Bot'[xLp]},
    RR1, {y, yMp-fdM, yBp+fdM}, MaxSteps->Infinity, WorkingPrecision->wp, Method->"StiffnessSwitching"][[1]];

  If[verbose, Print["  R1: |R1(xR)|=", N[Abs[R1real[xRp]], 6],
    " |R1(xR+yMax i)|=", N[Abs[R1Right[yMp]], 6],
    " |R1(xL+yMax i)|=", N[Abs[R1Left[yMp]], 6]]];

  (* Source Q(r) via D†₂ⁿR *)
  ddagHP[nMax_, s_, om_, lam_, R1Sol_, t0_, x0_, isV_] := Module[
    {hc=SetPrecision[1/200, wp], hW, stT, rSt, nSt, cI, p2, aV, bV, cR, cRp, Rv, Rpv, res},
    hW = nMax+3; stT = Table[SetPrecision[t0,wp]+j hc, {j, -hW, hW}];
    nSt = 2 hW+1; cI = hW+1;
    rSt = If[TrueQ[isV], Table[SetPrecision[x0,wp]+I t, {t, stT}], Table[t+I SetPrecision[x0,wp], {t, stT}]];
    Rv = R1Sol[SetPrecision[t0,wp]];
    Rpv = If[TrueQ[isV], -I R1Sol'[SetPrecision[t0,wp]], R1Sol'[SetPrecision[t0,wp]]];
    p2 = aV = bV = Table[SetPrecision[0,wp], nSt];
    Do[Module[{ri=rSt[[i]], kk, dd}, kk=om ri^2; dd=ri^2-2 ri;
      p2[[i]]=I kk/dd+4(ri-1)/dd; aV[[i]]=-(s+1)(2 ri-2)/dd;
      bV[[i]]=-((kk^2+2 I s(ri-1)kk)/dd+4 I s om ri+lam)/dd], {i, nSt}];
    cR = Table[SetPrecision[1,wp], nSt]; cRp = Table[SetPrecision[0,wp], nSt];
    res = {Rv};
    Do[Module[{cw=hW+1-step, nR, nRp},
      nR = nRp = Table[SetPrecision[0,wp], nSt];
      Do[Module[{idx=cI+j},
        nR[[idx]]=(cR[[idx+1]]-cR[[idx-1]])/(2 hc)+cRp[[idx]] bV[[idx]]+p2[[idx]] cR[[idx]];
        nRp[[idx]]=cR[[idx]]+(cRp[[idx+1]]-cRp[[idx-1]])/(2 hc)+cRp[[idx]] aV[[idx]]+p2[[idx]] cRp[[idx]]],
      {j, -(cw-1), cw-1}]; cR=nR; cRp=nRp;
      AppendTo[res, cR[[cI]] Rv+cRp[[cI]] Rpv]], {step, 1, nMax}]; res];

  qHP[R1Sol_, t0_, x0_, isV_] := Module[{dArr, rC, a1v, a2v},
    dArr = ddagHP[6, sP, omegaL, lambdaL, R1Sol, t0, x0, isV];
    rC = If[TrueQ[isV], SetPrecision[x0,wp]+I SetPrecision[t0,wp], SetPrecision[t0,wp]+I SetPrecision[x0,wp]];
    a1v = SourceA1[dArr, rC, rC]; a2v = SourceA2[dArr, rC, rC];
    a1v cg1+a2v cg2];

  rYg = Table[SetPrecision[yBot+(yMax-yBot)j/nPtsV, wp], {j, nPtsV, 0, -1}];
  bXg = Table[SetPrecision[xR+(xL-xR)j/nPtsH, wp], {j, 0, nPtsH}];
  lYg = Table[SetPrecision[yBot+(yMax-yBot)j/nPtsV, wp], {j, 0, nPtsV}];

  If[verbose, Print["  Computing Q(r) on right leg (", Length[rYg], " pts)..."]];
  QR = Table[qHP[R1Right, rYg[[i]], xR, True], {i, Length[rYg]}];
  If[verbose, Print["  Computing Q(r) on bottom leg (", Length[bXg], " pts)..."]];
  QB = Table[qHP[R1Bot, bXg[[i]], yBot, False], {i, Length[bXg]}];
  If[verbose, Print["  Computing Q(r) on left leg (", Length[lYg], " pts)..."]];
  QL = Table[qHP[R1Left, lYg[[i]], xL, True], {i, Length[lYg]}];

  (* Second-order ODE on L-shaped contour *)
  Module[{QRI, QBI, QLI, rp=2, aQval, rA, rB, bcR, bcdR, bcL, bcdL,
    mHR, mHRp, mPR, mPRp, mHL, mHLp, mPL, mPLp,
    E1, E2, Eval, xi44, v2,
    homR2, partR2, hB2, pB2, homL2, partL2},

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

    v2[r_] := Module[{dd=r^2-2 r, kq=r^2 omegaQ}, (kq^2-4 I kq(r-1))/dd-8 I omegaQ r+lambdaQ];

    If[verbose, Print["  Solving second-order ODE..."]];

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

    AssociateTo[diag, {
      "mHR" -> N[Abs[mHR], 10], "mHL" -> N[Abs[mHL], 10],
      "mPR" -> N[Abs[mPR], 10], "mPL" -> N[Abs[mPL], 10],
      "homPartRatio" -> N[Abs[mHR]/Abs[mPR], 5]
    }];

    E1 = (mPL-mPR)/(mHR-mHL); E2 = (mPLp-mPRp)/(mHRp-mHLp);
    Eval = (E1+E2)/2;
    xi44 = Eval/(2 omegaL^6 sumAn^2 Sqrt[2 Pi]);

    If[verbose,
      Print["  E1=", N[E1, 10], " E2=", N[E2, 10]];
      Print["  |ξ| = ", N[Abs[xi44], 10]];
    ];

    <|"xi" -> xi44, "absXi" -> N[Abs[xi44], 10],
      "E1" -> E1, "E2" -> E2, "Eavg" -> Eval,
      "sumAn" -> sumAn, "cg1" -> N[cg1, 10], "cg2" -> N[cg2, 10],
      "diagnostics" -> diag|>
  ]
];

End[];

EndPackage[];
