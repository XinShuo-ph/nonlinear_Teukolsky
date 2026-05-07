(* Plan 2 M1: HP Kerr QNM v4 — fixed convergence, coupled Newton *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];

Get["tests/qnm_hp_value.m"];
Print["HP Schw QNM: ", N[omegaHP220, 20], " Prec=", Precision[omegaHP220]];

(* BHPT coefficients (M=1) — same as v3 *)
bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];

kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

(* Backward recursion CF *)
backCF[alpF_, betF_, gamF_, start_, nMax_] := Module[{r = 0, k},
  Do[r = -alpF[k - 1] gamF[k] / (betF[k] + r), {k, nMax, start, -1}];
  r
];

leaverR[w_, Alm_, s_, m_, a_, nInv_, nMax_] := Module[{down, up = 0, i},
  down = backCF[Function[k, aR[k, w, s, m, a]], Function[k, bR[k, w, Alm, s, m, a]], Function[k, gR[k, w, s, m, a]], nInv + 1, nMax];
  Do[up = -aR[nInv - i, w, s, m, a] gR[nInv - i + 1, w, s, m, a] / (bR[nInv - i, w, Alm, s, m, a] + up), {i, 1, nInv}];
  bR[nInv, w, Alm, s, m, a] + up + down
];

leaverA[w_, Alm_, s_, m_, a_, nInv_, nMax_] := Module[{down, up = 0, i},
  down = backCF[Function[k, aA[k, w, s, m, a]], Function[k, bA[k, w, Alm, s, m, a]], Function[k, gA[k, w, s, m, a]], nInv + 1, nMax];
  Do[up = -aA[nInv - i, w, s, m, a] gA[nInv - i + 1, w, s, m, a] / (bA[nInv - i, w, Alm, s, m, a] + up), {i, 1, nInv}];
  bA[nInv, w, Alm, s, m, a] + up + down
];

(* Coupled Newton step *)
coupledNewton[om_, Alm_, s_, m_, a_, nMax_] := Module[
  {h, fR, fA, JRo, JRa, JAo, JAa, det, p},
  p = Min[Precision[om], Precision[Alm], Precision[a]];
  h = 10^(-Round[p/3]);
  fR = leaverR[om, Alm, s, m, a, 0, nMax];
  fA = leaverA[om, Alm, s, m, a, 0, nMax];
  JRo = (leaverR[om + h, Alm, s, m, a, 0, nMax] - leaverR[om - h, Alm, s, m, a, 0, nMax])/(2 h);
  JRa = (leaverR[om, Alm + h, s, m, a, 0, nMax] - leaverR[om, Alm - h, s, m, a, 0, nMax])/(2 h);
  JAo = (leaverA[om + h, Alm, s, m, a, 0, nMax] - leaverA[om - h, Alm, s, m, a, 0, nMax])/(2 h);
  JAa = (leaverA[om, Alm + h, s, m, a, 0, nMax] - leaverA[om, Alm - h, s, m, a, 0, nMax])/(2 h);
  det = JRo JAa - JRa JAo;
  {-(fR JAa - fA JRa)/det, -(fA JRo - fR JAo)/det, Abs[fR], Abs[fA]}
];

(* === Main: Adiabatic continuation === *)
wp = 100;
nMax = 200;
s = -2; m = 2;

(* Step 1: Find Alm at small a via alternating Newton (angular then radial) *)
Print["\n--- Step 1: Seed at a=0.001 ---"];
aSmall = SetPrecision[1/1000, wp];
omCur = SetPrecision[omegaHP220, wp];
AlmCur = SetPrecision[4, wp];

(* Alternating Newton: angular 5x, then radial 5x, then check *)
Do[
  (* Angular update *)
  fA = leaverA[omCur, AlmCur, s, m, aSmall, 0, nMax];
  h = SetPrecision[10^(-33), wp];
  dfA = (leaverA[omCur, AlmCur + h, s, m, aSmall, 0, nMax] - leaverA[omCur, AlmCur - h, s, m, aSmall, 0, nMax])/(2 h);
  AlmCur = SetPrecision[AlmCur - fA/dfA, wp];
  
  (* Radial update *)
  fR = leaverR[omCur, AlmCur, s, m, aSmall, 0, nMax];
  dfR = (leaverR[omCur + h, AlmCur, s, m, aSmall, 0, nMax] - leaverR[omCur - h, AlmCur, s, m, aSmall, 0, nMax])/(2 h);
  omCur = SetPrecision[omCur - fR/dfR, wp];
, {5}];

fRfinal = leaverR[omCur, AlmCur, s, m, aSmall, 0, nMax];
fAfinal = leaverA[omCur, AlmCur, s, m, aSmall, 0, nMax];
Print["After seeding at a=0.001:"];
Print["  omega = ", N[omCur, 15], " Prec=", Precision[omCur]];
Print["  Alm   = ", N[AlmCur, 10], " Prec=", Precision[AlmCur]];
Print["  |fR|  = ", ScientificForm[Abs[fRfinal], 3]];
Print["  |fA|  = ", ScientificForm[Abs[fAfinal], 3]];

(* Step 2: Adiabatic continuation *)
Print["\n--- Step 2: Adiabatic from a=0.001 to a=0.7 ---"];
da = SetPrecision[1/100, wp];
aCur = aSmall;

targetSpins = Table[i/10, {i, 1, 7}];
kerrResults = {};

Do[
  aNext = SetPrecision[aCur + da, wp];
  omStep = omCur; AlmStep = AlmCur;
  
  converged = False;
  maxDelta = Infinity;
  Do[
    result = Quiet[coupledNewton[omStep, AlmStep, s, m, aNext, nMax]];
    If[!FreeQ[result, Indeterminate] || !FreeQ[result, ComplexInfinity],
      Break[];
    ];
    {dom, dAlm, absR, absA} = result;
    omStep = SetPrecision[omStep + dom, wp];
    AlmStep = SetPrecision[AlmStep + dAlm, wp];
    maxDelta = Max[Abs[N[dom]], Abs[N[dAlm]]];
    If[maxDelta < 10^(-30), converged = True; Break[]];
  , {nI, 1, 10}];
  
  aCur = aNext;
  omCur = omStep;
  AlmCur = AlmStep;
  
  aRound = Round[N[aCur], 1/100];
  If[MemberQ[targetSpins, aRound],
    omBHPT = Quiet[QuasiNormalMode[s, 2, m, 0, N[aRound]]];
    Print["a=", N[aCur, 4], ":"];
    Print["  HP  omega = ", N[omCur, 15]];
    Print["  BHPT omega= ", omBHPT];
    If[NumericQ[omBHPT] && omBHPT != 0,
      Print["  |diff|    = ", ScientificForm[Abs[N[omCur, 20] - omBHPT], 3]];
    ];
    Print["  HP  Alm   = ", N[AlmCur, 10]];
    Print["  Prec      = ", Precision[omCur], " converged=", converged];
    AppendTo[kerrResults, {N[aRound], omCur, AlmCur}];
  ];
, {step, 1, Round[0.7/N[da]]}];

(* Save *)
Print["\n--- Saving ---"];
lines = {"(* HP Kerr QNMs: {a, omega, Alm} for s=-2, l=2, m=2, n=0 *)", "kerrHPQNMs = {"};
Do[
  comma = If[i < Length[kerrResults], ",", ""];
  AppendTo[lines, "  {" <> ToString[kerrResults[[i, 1]]] <> ", " <> ToString[kerrResults[[i, 2]], InputForm] <> ", " <> ToString[kerrResults[[i, 3]], InputForm] <> "}" <> comma];
, {i, Length[kerrResults]}];
AppendTo[lines, "};"];
Export["tests/kerr_hp_qnms.m", StringRiffle[lines, "\n"], "Text"];
Print["Saved ", Length[kerrResults], " entries"];

Print["\n=== Done ==="];
