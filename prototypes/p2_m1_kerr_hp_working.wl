(* Plan 2 M1: HP Kerr QNM — WORKING VERSION *)
(* Key finding: BHPT CF and backward CF agree on coefficients and values *)
(* Strategy: use BHPT's converged (omega, Alm) as seed, then HP-refine with backward CF *)
(* The BHPT solution has Re[ω]<0; apply conjugation symmetry afterwards *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];
Get["tests/qnm_hp_value.m"];

(* Coefficients — verified identical to BHPT *)
bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];
kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

backCF[alpF_, betF_, gamF_, start_, nMax_] := Module[{r = 0, k},
  Do[r = -alpF[k - 1] gamF[k] / (betF[k] + r), {k, nMax, start, -1}];
  r
];

leaverR[w_, Alm_, s_, m_, a_, nMax_] := bR[0, w, Alm, s, m, a] + backCF[
  Function[k, Evaluate[aR[k, w, s, m, a]]], Function[k, Evaluate[bR[k, w, Alm, s, m, a]]], Function[k, Evaluate[gR[k, w, s, m, a]]], 1, nMax];

leaverAn[w_, Alm_, s_, m_, a_, nMax_] := bA[0, w, Alm, s, m, a] + backCF[
  Function[k, Evaluate[aA[k, w, s, m, a]]], Function[k, Evaluate[bA[k, w, Alm, s, m, a]]], Function[k, Evaluate[gA[k, w, s, m, a]]], 1, nMax];

(* Get BHPT converged solution using their own private functions *)
leaver31 = Symbol["QuasiNormalModes`Private`Leaver31"];
leaver31ang = Symbol["QuasiNormalModes`Private`Leaver31ang"];
kerrFinit = Symbol["QuasiNormalModes`Private`Kerrfinit"];
kerrAinit = Symbol["QuasiNormalModes`Private`KerrAinit"];

getBHPTConverged[s_, l_, m_, n_, a_] := Module[{finit, Ainit, sol, om, Alm},
  finit = kerrFinit[s, l, m, n, a];
  Ainit = kerrAinit[s, l, m, n, a];
  sol = Quiet[FindRoot[
    {Re[leaver31[ox + I oy, ax + I ay, s, m, a, n]] == 0,
     Im[leaver31[ox + I oy, ax + I ay, s, m, a, n]] == 0,
     Re[leaver31ang[ox + I oy, ax + I ay, s, m, a, n]] == 0,
     Im[leaver31ang[ox + I oy, ax + I ay, s, m, a, n]] == 0},
    {ox, Re[finit]}, {oy, Im[finit]}, {ax, Re[Ainit]}, {ay, Im[Ainit]}
  ]];
  om = ox + I oy /. sol;
  Alm = ax + I ay /. sol;
  {om, Alm}
];

(* === HP refinement from BHPT seed === *)
Print["=== HP Kerr QNM Computation ===\n"];
s = -2; l = 2; m = 2;
wp = 100;
nMax = 500;
kerrResults = {};

Do[
  aNum = N[aRat];
  
  (* Get BHPT converged solution at machine precision *)
  {omMP, AlmMP} = getBHPTConverged[s, l, m, 0, aNum];
  bhptQNM = Quiet[QuasiNormalMode[s, l, m, 0, aNum]];
  Print["a=", aNum, ": BHPT seed om=", omMP, " Alm=", AlmMP];
  
  (* HP Newton refinement using backward CF *)
  aHP = SetPrecision[aRat, wp];
  omHP = SetPrecision[omMP, wp];
  AlmHP = SetPrecision[AlmMP, wp];
  
  Do[
    h = SetPrecision[10^(-33), wp];
    fR = leaverR[omHP, AlmHP, s, m, aHP, nMax];
    fA = leaverAn[omHP, AlmHP, s, m, aHP, nMax];
    JRo = (leaverR[omHP + h, AlmHP, s, m, aHP, nMax] - leaverR[omHP - h, AlmHP, s, m, aHP, nMax])/(2 h);
    JRa = (leaverR[omHP, AlmHP + h, s, m, aHP, nMax] - leaverR[omHP, AlmHP - h, s, m, aHP, nMax])/(2 h);
    JAo = (leaverAn[omHP + h, AlmHP, s, m, aHP, nMax] - leaverAn[omHP - h, AlmHP, s, m, aHP, nMax])/(2 h);
    JAa = (leaverAn[omHP, AlmHP + h, s, m, aHP, nMax] - leaverAn[omHP, AlmHP - h, s, m, aHP, nMax])/(2 h);
    det = JRo JAa - JRa JAo;
    dom = -(fR JAa - fA JRa)/det;
    dAlm = -(fA JRo - fR JAo)/det;
    omHP = SetPrecision[omHP + dom, wp];
    AlmHP = SetPrecision[AlmHP + dAlm, wp];
    maxD = Max[Abs[N[dom]], Abs[N[dAlm]]];
    If[it <= 2, Print["  iter ", it, ": |dom|=", ScientificForm[Abs[N[dom]], 3], " |fR|=", ScientificForm[Abs[N[fR]], 3]]];
    If[maxD < 10^(-50), Print["  CONVERGED at iter ", it]; Break[]];
  , {it, 1, 15}];
  
  (* Apply conjugation symmetry: ω → -Conjugate[ω] if Re[ω] < 0 *)
  omFinal = If[Re[N[omHP]] < 0, -Conjugate[omHP], omHP];
  
  fRfinal = leaverR[omHP, AlmHP, s, m, aHP, nMax];
  Print["  HP:   omega=", N[omFinal, 20], " Alm=", N[AlmHP, 12]];
  Print["  BHPT: omega=", bhptQNM, " |diff|=", ScientificForm[Abs[N[omFinal] - bhptQNM], 3]];
  Print["  |Leaver_R| = ", ScientificForm[Abs[N[fRfinal]], 3], " Prec=", Precision[omHP]];
  Print[""];
  
  AppendTo[kerrResults, {aNum, omFinal, AlmHP}];
, {aRat, {1/10, 2/10, 3/10, 4/10, 5/10, 6/10, 7/10}}];

(* Save all HP QNMs *)
Print["--- Saving ---"];
lines = {"(* HP Kerr QNMs: {a, omega, Alm} for s=-2, l=2, m=2, n=0, WP=" <> ToString[wp] <> " *)",
  "(* omega is in 4th quadrant convention: Re>0, Im<0 *)",
  "kerrHPQNMs = {"};
Do[
  comma = If[i < Length[kerrResults], ",", ""];
  AppendTo[lines, "  {" <> ToString[kerrResults[[i, 1]]] <> ", " <> ToString[kerrResults[[i, 2]], InputForm] <> ", " <> ToString[kerrResults[[i, 3]], InputForm] <> "}" <> comma];
, {i, Length[kerrResults]}];
AppendTo[lines, "};"];
Export["tests/kerr_hp_qnms.m", StringRiffle[lines, "\n"], "Text"];
Print["Saved ", Length[kerrResults], " entries"];

Print["\n=== Plan 2 M1 HP QNM Complete ==="];
