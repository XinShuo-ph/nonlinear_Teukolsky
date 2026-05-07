(* Plan 2 M1: HP Kerr QNM v3 — backward recursion CF, no Wallis *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];

Get["tests/qnm_hp_value.m"];
Print["HP Schw QNM loaded: ", N[omegaHP220, 20], " Prec=", Precision[omegaHP220]];

(* BHPT Kerr radial coefficients (M=1) *)
bKerr[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bKerr[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bKerr[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bKerr[a]) I w + 4 I (2 w - a m)/bKerr[a]) i + (16 + 4 bKerr[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bKerr[a]) I w + (8 w + 2 I)(2 w - a m)/bKerr[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bKerr[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bKerr[a];

(* BHPT Kerr angular coefficients *)
kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

(* Backward recursion CF: r = -alpha[N-1]*gamma[N]/(beta[N] + -alpha[N]*gamma[N+1]/(beta[N+1] + ...)) *)
(* Starting from r[nMax]=0 and computing down to startIdx *)
backwardCF[alphaF_, betaF_, gammaF_, startIdx_, nMax_] := Module[{r, k},
  r = 0;
  Do[
    r = -alphaF[k - 1] gammaF[k] / (betaF[k] + r);
  , {k, nMax, startIdx, -1}];
  r
];

(* Leaver condition: beta[nInv] + upCFK + downTail *)
leaverR[w_, Alm_, s_, m_, a_, nInv_, nMax_] := Module[{down, up, i},
  down = backwardCF[
    Function[k, aR[k, w, s, m, a]],
    Function[k, bR[k, w, Alm, s, m, a]],
    Function[k, gR[k, w, s, m, a]],
    nInv + 1, nMax];
  up = 0;
  If[nInv >= 1,
    Do[
      up = -aR[nInv - i, w, s, m, a] gR[nInv - i + 1, w, s, m, a] / 
           (bR[nInv - i, w, Alm, s, m, a] + up);
    , {i, 1, nInv}];
  ];
  bR[nInv, w, Alm, s, m, a] + up + down
];

leaverA[w_, Alm_, s_, m_, a_, nInv_, nMax_] := Module[{down, up, i},
  down = backwardCF[
    Function[k, aA[k, w, s, m, a]],
    Function[k, bA[k, w, Alm, s, m, a]],
    Function[k, gA[k, w, s, m, a]],
    nInv + 1, nMax];
  up = 0;
  If[nInv >= 1,
    Do[
      up = -aA[nInv - i, w, s, m, a] gA[nInv - i + 1, w, s, m, a] / 
           (bA[nInv - i, w, Alm, s, m, a] + up);
    , {i, 1, nInv}];
  ];
  bA[nInv, w, Alm, s, m, a] + up + down
];

(* Quick diagnostic: does the CF work at a=0.001? *)
Print["\n--- Diagnostic: CF at a=0.001 ---"];
wp = 100;
aSmall = SetPrecision[1/1000, wp];
omTest = SetPrecision[omegaHP220, wp];
AlmTest = SetPrecision[4, wp]; (* rough guess *)

fRtest = leaverR[omTest, AlmTest, -2, 2, aSmall, 0, 200];
Print["Radial CF at a=0.001, Alm=4: ", N[fRtest, 10], " |f|=", Abs[fRtest]];

fAtest = leaverA[omTest, AlmTest, -2, 2, aSmall, 0, 200];
Print["Angular CF at a=0.001, Alm=4: ", N[fAtest, 10], " |f|=", Abs[fAtest]];

(* Newton on angular only first *)
Print["\n--- Angular Newton at a=0.001 ---"];
AlmN = SetPrecision[4, wp];
Do[
  fA = leaverA[omTest, AlmN, -2, 2, aSmall, 0, 200];
  h = SetPrecision[10^(-wp/3), wp];
  dfA = (leaverA[omTest, AlmN + h, -2, 2, aSmall, 0, 200] - 
         leaverA[omTest, AlmN - h, -2, 2, aSmall, 0, 200])/(2 h);
  dAlm = -fA/dfA;
  AlmN = AlmN + dAlm;
  Print["  iter ", it, ": Alm=", N[AlmN, 10], " |dAlm|=", ScientificForm[Abs[dAlm], 3]];
  If[Abs[dAlm] < 10^(-80), Break[]];
, {it, 1, 15}];

(* Newton on radial *)
Print["\n--- Radial Newton at a=0.001 ---"];
omN = SetPrecision[omegaHP220, wp];
Do[
  fR = leaverR[omN, AlmN, -2, 2, aSmall, 0, 200];
  h = SetPrecision[10^(-wp/3), wp];
  dfR = (leaverR[omN + h, AlmN, -2, 2, aSmall, 0, 200] - 
         leaverR[omN - h, AlmN, -2, 2, aSmall, 0, 200])/(2 h);
  dom = -fR/dfR;
  omN = omN + dom;
  Print["  iter ", it, ": |dom|=", ScientificForm[Abs[dom], 3]];
  If[Abs[dom] < 10^(-80), Break[]];
, {it, 1, 15}];

Print["At a=0.001: omega=", N[omN, 15], " Alm=", N[AlmN, 10]];

(* Coupled Newton step *)
kerrNewtonStep[om_, Alm_, s_, m_, a_, nR_, nA_, nMax_] := Module[
  {h, fR, fA, JRo, JRa, JAo, JAa, det},
  h = 10^(-Precision[om]/3);
  fR = leaverR[om, Alm, s, m, a, nR, nMax];
  fA = leaverA[om, Alm, s, m, a, nA, nMax];
  JRo = (leaverR[om + h, Alm, s, m, a, nR, nMax] - leaverR[om - h, Alm, s, m, a, nR, nMax])/(2 h);
  JRa = (leaverR[om, Alm + h, s, m, a, nR, nMax] - leaverR[om, Alm - h, s, m, a, nR, nMax])/(2 h);
  JAo = (leaverA[om + h, Alm, s, m, a, nA, nMax] - leaverA[om - h, Alm, s, m, a, nA, nMax])/(2 h);
  JAa = (leaverA[om, Alm + h, s, m, a, nA, nMax] - leaverA[om, Alm - h, s, m, a, nA, nMax])/(2 h);
  det = JRo JAa - JRa JAo;
  {-(fR JAa - fA JRa)/det, -(fA JRo - fR JAo)/det, Abs[fR], Abs[fA]}
];

(* Adiabatic continuation *)
Print["\n=== Adiabatic Continuation ==="];
da = SetPrecision[1/100, wp];
aCurr = aSmall;
omCurr = omN;
AlmCurr = AlmN;
nMax = 200;

targetSpins = {1/10, 3/10, 1/2, 7/10};
kerrResults = {};

Do[
  aNext = aCurr + da;
  omStep = omCurr;
  AlmStep = AlmCurr;
  
  converged = False;
  Do[
    {dom, dAlm, absR, absA} = kerrNewtonStep[omStep, AlmStep, -2, 2, aNext, 0, 0, nMax];
    omStep = omStep + dom;
    AlmStep = AlmStep + dAlm;
    If[Max[Abs[dom], Abs[dAlm]] < 10^(-80),
      converged = True; Break[];
    ];
  , {nI, 1, 20}];
  
  aCurr = aNext;
  omCurr = omStep;
  AlmCurr = AlmStep;
  
  aRound = Round[N[aCurr], 1/100];
  If[MemberQ[targetSpins, aRound],
    omBHPT = Quiet[QuasiNormalMode[-2, 2, 2, 0, N[aRound]]];
    Print["a=", N[aCurr, 4], ":"];
    Print["  HP  = ", N[omCurr, 15]];
    Print["  BHPT= ", omBHPT];
    If[NumericQ[omBHPT] && omBHPT != 0,
      Print["  |diff|= ", ScientificForm[Abs[N[omCurr, 20] - omBHPT], 3]];
    ];
    Print["  Alm = ", N[AlmCurr, 10]];
    Print["  Prec= ", Precision[omCurr], " conv=", converged];
    AppendTo[kerrResults, {N[aRound], omCurr, AlmCurr}];
  ];
, {step, 1, Round[0.7/N[da]]}];

(* Save *)
Print["\n--- Saving ---"];
lines = {"(* HP Kerr QNMs: {a, omega, Alm} for s=-2, l=2, m=2, n=0 *)",
  "kerrHPQNMs = {"};
Do[
  comma = If[i < Length[kerrResults], ",", ""];
  AppendTo[lines, "  {" <> ToString[kerrResults[[i, 1]]] <> ", " <> 
    ToString[kerrResults[[i, 2]], InputForm] <> ", " <>
    ToString[kerrResults[[i, 3]], InputForm] <> "}" <> comma];
, {i, Length[kerrResults]}];
AppendTo[lines, "};"]; 
Export["tests/kerr_hp_qnms.m", StringRiffle[lines, "\n"], "Text"];
Print["Saved ", Length[kerrResults], " entries to tests/kerr_hp_qnms.m"];

Print["\n=== Done ==="];
