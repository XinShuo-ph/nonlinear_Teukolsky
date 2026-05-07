(* Plan 2 M1: HP Kerr QNM v6 — use FindRoot at high WP, like BHPT but with WP *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];

(* Load HP Schwarzschild QNM *)
Get["tests/qnm_hp_value.m"];

(* BHPT Kerr coefficients (M=1) — identical to BHPT source *)
bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];

kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

(* CF tail — Wallis/Lentz method as in BHPT, but with nMax limit *)
cfTail[alpF_, betF_, gamF_, start_, nMax_] := Module[
  {Am2 = 1, Bm2 = 0, Am1 = 0, Bm1 = 1, res, resOld, Ak, Bk, ak, bk, k},
  res = 0; resOld = Indeterminate;
  Do[
    ak = -alpF[k - 1] gamF[k];
    bk = betF[k];
    Ak = bk Am1 + ak Am2;
    Bk = bk Bm1 + ak Bm2;
    Am2 = Am1; Am1 = Ak;
    Bm2 = Bm1; Bm1 = Bk;
    If[Bk =!= 0,
      res = Ak/Bk;
      If[res === resOld, Break[]];
      resOld = res;
    ];
  , {k, start, nMax}];
  res
];

leaverRad[w_?NumericQ, Alm_?NumericQ, s_, m_, a_, nInv_, nMax_] := Module[{down, up},
  down = cfTail[Function[k, aR[k, w, s, m, a]], Function[k, bR[k, w, Alm, s, m, a]], Function[k, gR[k, w, s, m, a]], nInv + 1, nMax];
  up = If[nInv >= 1,
    ContinuedFractionK[-aR[nInv - i, w, s, m, a] gR[nInv - i + 1, w, s, m, a], bR[nInv - i, w, Alm, s, m, a], {i, 1, nInv}],
    0];
  bR[nInv, w, Alm, s, m, a] + up + down
];

leaverAng[w_?NumericQ, Alm_?NumericQ, s_, m_, a_, nInv_, nMax_] := Module[{down, up},
  down = cfTail[Function[k, aA[k, w, s, m, a]], Function[k, bA[k, w, Alm, s, m, a]], Function[k, gA[k, w, s, m, a]], nInv + 1, nMax];
  up = If[nInv >= 1,
    ContinuedFractionK[-aA[nInv - i, w, s, m, a] gA[nInv - i + 1, w, s, m, a], bA[nInv - i, w, Alm, s, m, a], {i, 1, nInv}],
    0];
  bA[nInv, w, Alm, s, m, a] + up + down
];

(* Test at machine precision first *)
Print["=== Test: Kerr CFs at a=0.3, BHPT seed ==="];
s = -2; l = 2; m = 2;
nMax = 300;
aTest = 3/10; (* exact rational *)
omTest = Quiet[QuasiNormalMode[s, l, m, 0, 0.3]];
Print["BHPT seed: omega = ", omTest];

(* KerrAinit from code: Ainit = (l+1/2)^2 - (a*omega)^2/2 * (1 - (m/(l+1/2))^2) *)
AlmInit = (l + 1/2)^2 - (aTest omTest)^2/2 (1 - (m/(l + 1/2))^2);
Print["KerrAinit formula: Alm = ", AlmInit];

(* Now try FindRoot with these seeds *)
Print["\nFindRoot at machine precision:"];
sol = FindRoot[
  {Re[leaverRad[ox + I oy, ax + I ay, s, m, aTest, 0, nMax]] == 0,
   Im[leaverRad[ox + I oy, ax + I ay, s, m, aTest, 0, nMax]] == 0,
   Re[leaverAng[ox + I oy, ax + I ay, s, m, aTest, 0, nMax]] == 0,
   Im[leaverAng[ox + I oy, ax + I ay, s, m, aTest, 0, nMax]] == 0},
  {ox, Re[omTest]}, {oy, Im[omTest]}, {ax, Re[AlmInit]}, {ay, Im[AlmInit]}
];
omSol = ox + I oy /. sol;
AlmSol = ax + I ay /. sol;
Print["  omega = ", omSol];
Print["  Alm   = ", AlmSol];
Print["  BHPT  = ", omTest];
Print["  |diff|= ", Abs[omSol - omTest]];

(* Now at WP=100 *)
Print["\nFindRoot at WP=100:"];
wp = 100;
solHP = FindRoot[
  {Re[leaverRad[ox + I oy, ax + I ay, s, m, SetPrecision[aTest, wp], 0, nMax]] == 0,
   Im[leaverRad[ox + I oy, ax + I ay, s, m, SetPrecision[aTest, wp], 0, nMax]] == 0,
   Re[leaverAng[ox + I oy, ax + I ay, s, m, SetPrecision[aTest, wp], 0, nMax]] == 0,
   Im[leaverAng[ox + I oy, ax + I ay, s, m, SetPrecision[aTest, wp], 0, nMax]] == 0},
  {ox, SetPrecision[Re[omSol], wp]}, {oy, SetPrecision[Im[omSol], wp]},
  {ax, SetPrecision[Re[AlmSol], wp]}, {ay, SetPrecision[Im[AlmSol], wp]},
  WorkingPrecision -> wp
];
omHP = ox + I oy /. solHP;
AlmHP = ax + I ay /. solHP;
Print["  omega = ", N[omHP, 20]];
Print["  Alm   = ", N[AlmHP, 15]];
Print["  Prec  = ", Precision[omHP]];
Print["  |fR|  = ", ScientificForm[Abs[leaverRad[omHP, AlmHP, s, m, SetPrecision[aTest, wp], 0, nMax]], 3]];
Print["  |fA|  = ", ScientificForm[Abs[leaverAng[omHP, AlmHP, s, m, SetPrecision[aTest, wp], 0, nMax]], 3]];

(* Full survey *)
Print["\n=== HP Kerr QNM Survey ==="];
kerrResults = {};

Do[
  aVal = SetPrecision[aRat, wp];
  omSeedMP = Quiet[QuasiNormalMode[s, l, m, 0, N[aRat]]];
  If[!NumericQ[omSeedMP] || omSeedMP == 0, Print["a=", N[aRat], ": BHPT failed"]; Continue[]];
  
  AlmSeedMP = (l + 1/2)^2 - (N[aRat] omSeedMP)^2/2 (1 - (m/(l + 1/2))^2);
  
  (* Machine precision solve first *)
  solMP = Quiet[FindRoot[
    {Re[leaverRad[ox + I oy, ax + I ay, s, m, aRat, 0, nMax]] == 0,
     Im[leaverRad[ox + I oy, ax + I ay, s, m, aRat, 0, nMax]] == 0,
     Re[leaverAng[ox + I oy, ax + I ay, s, m, aRat, 0, nMax]] == 0,
     Im[leaverAng[ox + I oy, ax + I ay, s, m, aRat, 0, nMax]] == 0},
    {ox, Re[omSeedMP]}, {oy, Im[omSeedMP]}, {ax, Re[AlmSeedMP]}, {ay, Im[AlmSeedMP]}
  ]];
  omSolMP = ox + I oy /. solMP;
  AlmSolMP = ax + I ay /. solMP;
  
  (* HP refinement *)
  solHP = Quiet[FindRoot[
    {Re[leaverRad[ox + I oy, ax + I ay, s, m, aVal, 0, nMax]] == 0,
     Im[leaverRad[ox + I oy, ax + I ay, s, m, aVal, 0, nMax]] == 0,
     Re[leaverAng[ox + I oy, ax + I ay, s, m, aVal, 0, nMax]] == 0,
     Im[leaverAng[ox + I oy, ax + I ay, s, m, aVal, 0, nMax]] == 0},
    {ox, SetPrecision[Re[omSolMP], wp]}, {oy, SetPrecision[Im[omSolMP], wp]},
    {ax, SetPrecision[Re[AlmSolMP], wp]}, {ay, SetPrecision[Im[AlmSolMP], wp]},
    WorkingPrecision -> wp
  ]];
  omHP = ox + I oy /. solHP;
  AlmHP = ax + I ay /. solHP;
  
  Print["a=", N[aRat, 2], ": HP=", N[omHP, 15], " BHPT=", omSeedMP,
    " |diff|=", ScientificForm[Abs[N[omHP, 20] - omSeedMP], 3],
    " Prec=", Precision[omHP]];
  AppendTo[kerrResults, {N[aRat], omHP, AlmHP}];
, {aRat, {1/10, 2/10, 3/10, 4/10, 5/10, 6/10, 7/10}}];

(* Save *)
Print["\n--- Saving ---"];
lines = {"(* HP Kerr QNMs: {a, omega, Alm} for s=-2, l=2, m=2, n=0, WP=100 *)",
  "kerrHPQNMs = {"};
Do[
  comma = If[i < Length[kerrResults], ",", ""];
  AppendTo[lines, "  {" <> ToString[kerrResults[[i, 1]]] <> ", " <>
    ToString[kerrResults[[i, 2]], InputForm] <> ", " <>
    ToString[kerrResults[[i, 3]], InputForm] <> "}" <> comma];
, {i, Length[kerrResults]}];
AppendTo[lines, "};"];
Export["tests/kerr_hp_qnms.m", StringRiffle[lines, "\n"], "Text"];
Print["Saved ", Length[kerrResults], " entries"];

Print["\n=== Plan 2 M1 Complete: HP QNM Infrastructure ==="];
