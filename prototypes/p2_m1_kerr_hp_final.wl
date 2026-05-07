(* Plan 2 M1: FINAL HP Kerr QNM solver *)
(* Adiabatic continuation using ContinuedFractionK *)
(* Schwarzschild (a=0) from dedicated solver; Kerr via adiabatic sweep *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];
Get["tests/qnm_hp_value.m"];

bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];
kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

nCF = 300;

leaverR[w_, Alm_, s_, m_, a_] := bR[0, w, Alm, s, m, a] + ContinuedFractionK[-aR[i - 1, w, s, m, a] gR[i, w, s, m, a], bR[i, w, Alm, s, m, a], {i, 1, nCF}];
leaverAn[w_, Alm_, s_, m_, a_] := bA[0, w, Alm, s, m, a] + ContinuedFractionK[-aA[i - 1, w, s, m, a] gA[i, w, s, m, a], bA[i, w, Alm, s, m, a], {i, 1, nCF}];

hpNewton[omSeed_, AlmSeed_, s_, m_, a_, wp_] := Module[
  {omHP, AlmHP, aHP, h, fR, fA, JRo, JRa, JAo, JAa, det, dom, dAlm, maxD, converged = False},
  aHP = SetPrecision[a, wp];
  omHP = SetPrecision[omSeed, wp];
  AlmHP = SetPrecision[AlmSeed, wp];
  h = SetPrecision[10^(-17), wp];
  Do[
    fR = leaverR[omHP, AlmHP, s, m, aHP];
    fA = leaverAn[omHP, AlmHP, s, m, aHP];
    JRo = (leaverR[omHP + h, AlmHP, s, m, aHP] - leaverR[omHP - h, AlmHP, s, m, aHP])/(2 h);
    JRa = (leaverR[omHP, AlmHP + h, s, m, aHP] - leaverR[omHP, AlmHP - h, s, m, aHP])/(2 h);
    JAo = (leaverAn[omHP + h, AlmHP, s, m, aHP] - leaverAn[omHP - h, AlmHP, s, m, aHP])/(2 h);
    JAa = (leaverAn[omHP, AlmHP + h, s, m, aHP] - leaverAn[omHP, AlmHP - h, s, m, aHP])/(2 h);
    det = JRo JAa - JRa JAo;
    dom = -(fR JAa - fA JRa)/det;
    dAlm = -(fA JRo - fR JAo)/det;
    omHP = SetPrecision[omHP + dom, wp];
    AlmHP = SetPrecision[AlmHP + dAlm, wp];
    maxD = Max[Abs[N[dom]], Abs[N[dAlm]]];
    If[maxD < 10^(-30), converged = True; Break[]];
  , {it, 1, 15}];
  If[!converged, Print["  WARNING: did not converge, last |delta|=", ScientificForm[maxD, 3]]];
  {omHP, AlmHP, converged}
];

(* ========================= *)
Print["=== HP Kerr QNM Adiabatic Sweep ===\n"];
s = -2; l = 2; m = 2;
wp = 50;

omSchw = SetPrecision[omegaHP220, wp];
AlmSchw = SetPrecision[l (l + 1) - s (s - 1), wp];

kerrResults = {{0, omSchw, AlmSchw}};
prevOm = omSchw;
prevAlm = AlmSchw;

(* Fine steps: a = 0.01 to 0.10 *)
Print["--- Phase 1: a=0.01 to 0.10 (da=0.01) ---"];
Do[
  aFrac = SetPrecision[da/100, wp];
  {omNew, AlmNew, ok} = Quiet[hpNewton[prevOm, prevAlm, s, m, aFrac, wp]];
  If[!ok, Print["FAILED at a=", N[aFrac, 3]]; Abort[]];
  prevOm = omNew; prevAlm = AlmNew;
  If[Mod[da, 5] == 0,
    omConv = If[Re[N[omNew]] < 0, -Conjugate[omNew], omNew];
    Print["a=", PaddedForm[N[da/100], {3, 2}], ": om=", N[omConv, 15]];
    AppendTo[kerrResults, {da/100, omNew, AlmNew}];
  ];
, {da, 1, 10}];

(* Coarser steps: a = 0.15 to 0.70 *)
Print["\n--- Phase 2: a=0.15 to 0.70 (da=0.05) ---"];
Do[
  aFrac = SetPrecision[da/100, wp];
  {omNew, AlmNew, ok} = Quiet[hpNewton[prevOm, prevAlm, s, m, aFrac, wp]];
  If[!ok, Print["FAILED at a=", N[aFrac, 3]]; Abort[]];
  prevOm = omNew; prevAlm = AlmNew;
  omConv = If[Re[N[omNew]] < 0, -Conjugate[omNew], omNew];
  Print["a=", PaddedForm[N[da/100], {3, 2}], ": om=", N[omConv, 15]];
  AppendTo[kerrResults, {da/100, omNew, AlmNew}];
, {da, 15, 70, 5}];

(* Verification *)
Print["\n=== Verification vs BHPT ==="];
Do[
  {aVal, omHP, AlmHP} = entry;
  If[aVal == 0, Continue[]];
  omConv = If[Re[N[omHP]] < 0, -Conjugate[omHP], omHP];
  bhptVal = Quiet[QuasiNormalMode[s, l, m, 0, N[aVal]]];
  diff = Abs[N[omConv] - bhptVal];
  Print["a=", PaddedForm[N[aVal], {2, 1}], ": |diff(HP-BHPT)|=", ScientificForm[diff, 3]];
, {entry, kerrResults}];

(* nMax convergence *)
Print["\n--- nMax convergence at a=0.3 ---"];
{om03, Alm03, _} = Select[kerrResults, N[#[[1]]] == 0.3 &][[1]];
Block[{nCF = 600},
  {om03b, Alm03b, ok03b} = Quiet[hpNewton[om03, Alm03, s, m, SetPrecision[3/10, wp], wp]];
];
om03c = If[Re[N[om03]] < 0, -Conjugate[om03], om03];
om03bc = If[Re[N[om03b]] < 0, -Conjugate[om03b], om03b];
Print["nCF=300: ", N[om03c, 30]];
Print["nCF=600: ", N[om03bc, 30]];
Print["|diff|= ", Abs[N[om03c, 30] - N[om03bc, 30]]];

(* Save *)
Print["\n--- Saving ---"];
lines = {"(* HP Kerr QNMs: adiabatic ContinuedFractionK, s=-2, l=2, m=2, n=0 *)",
  "(* WP=" <> ToString[wp] <> ", nCF=" <> ToString[nCF] <> " *)",
  "(* Raw convention: Re[omega] may be negative *)",
  "(* 4th-quadrant: If[Re<0, -Conjugate, identity] *)",
  "kerrHPQNMs = {"};
Do[
  comma = If[i < Length[kerrResults], ",", ""];
  AppendTo[lines, "  {" <> ToString[kerrResults[[i, 1]], InputForm] <> ", " <>
    ToString[N[kerrResults[[i, 2]], 40], InputForm] <> ", " <>
    ToString[N[kerrResults[[i, 3]], 40], InputForm] <> "}" <> comma];
, {i, Length[kerrResults]}];
AppendTo[lines, "};"];
Export["tests/kerr_hp_qnms.m", StringRiffle[lines, "\n"], "Text"];
Print["Saved ", Length[kerrResults], " entries"];
Print["\n=== HP Kerr QNM COMPLETE ==="];
