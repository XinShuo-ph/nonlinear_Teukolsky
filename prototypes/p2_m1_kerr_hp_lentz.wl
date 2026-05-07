(* Plan 2 M1: HP Kerr QNM using modified Lentz algorithm *)
(* Lentz/Thompson CF evaluation avoids the overflow issues of backward recursion *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];
Get["tests/qnm_hp_value.m"];

(* Verified-identical-to-BHPT Kerr Leaver coefficients *)
bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];
kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

(* Modified Lentz algorithm for three-term recurrence CF tail *)
(* Computes: -alpha[n0-1]*gamma[n0] / (beta[n0] + -alpha[n0]*gamma[n0+1] / (beta[n0+1] + ...)) *)
lentzCF[alpF_, betF_, gamF_, n0_, nMax_, wp_] := Module[
  {tiny, f, CC, DD, aa, bb, delta, j},
  tiny = SetPrecision[10^(-wp + 10), wp];
  bb = betF[n0];
  f = If[bb == 0, tiny, bb];
  CC = f;
  DD = SetPrecision[0, wp];
  Do[
    aa = -alpF[j - 1] gamF[j];
    bb = betF[j];
    DD = bb + aa DD;
    If[DD == 0, DD = tiny];
    CC = bb + aa/CC;
    If[CC == 0, CC = tiny];
    DD = 1/DD;
    delta = CC DD;
    f = f delta;
    If[Abs[delta - 1] < 10^(-(wp - 20)), Break[]];
  , {j, n0 + 1, nMax}];
  -alpF[n0 - 1] gamF[n0] / f
];

leaverR[w_, Alm_, s_, m_, a_, nMax_, wp_] := bR[0, w, Alm, s, m, a] + lentzCF[
  Function[k, aR[k, w, s, m, a]], Function[k, bR[k, w, Alm, s, m, a]], Function[k, gR[k, w, s, m, a]], 1, nMax, wp];

leaverAn[w_, Alm_, s_, m_, a_, nMax_, wp_] := bA[0, w, Alm, s, m, a] + lentzCF[
  Function[k, aA[k, w, s, m, a]], Function[k, bA[k, w, Alm, s, m, a]], Function[k, gA[k, w, s, m, a]], 1, nMax, wp];

hpNewton[omSeed_, AlmSeed_, s_, m_, a_, wp_, nMax_, tol_, verbose_:False] := Module[
  {omHP, AlmHP, aHP, h, fR, fA, JRo, JRa, JAo, JAa, det, dom, dAlm, maxD, converged = False},
  aHP = SetPrecision[a, wp];
  omHP = SetPrecision[omSeed, wp];
  AlmHP = SetPrecision[AlmSeed, wp];
  h = SetPrecision[10^(-Round[wp/3]), wp];
  Do[
    fR = leaverR[omHP, AlmHP, s, m, aHP, nMax, wp];
    fA = leaverAn[omHP, AlmHP, s, m, aHP, nMax, wp];
    JRo = (leaverR[omHP + h, AlmHP, s, m, aHP, nMax, wp] - leaverR[omHP - h, AlmHP, s, m, aHP, nMax, wp])/(2 h);
    JRa = (leaverR[omHP, AlmHP + h, s, m, aHP, nMax, wp] - leaverR[omHP, AlmHP - h, s, m, aHP, nMax, wp])/(2 h);
    JAo = (leaverAn[omHP + h, AlmHP, s, m, aHP, nMax, wp] - leaverAn[omHP - h, AlmHP, s, m, aHP, nMax, wp])/(2 h);
    JAa = (leaverAn[omHP, AlmHP + h, s, m, aHP, nMax, wp] - leaverAn[omHP, AlmHP - h, s, m, aHP, nMax, wp])/(2 h);
    det = JRo JAa - JRa JAo;
    dom = -(fR JAa - fA JRa)/det;
    dAlm = -(fA JRo - fR JAo)/det;
    omHP = SetPrecision[omHP + dom, wp];
    AlmHP = SetPrecision[AlmHP + dAlm, wp];
    maxD = Max[Abs[N[dom]], Abs[N[dAlm]]];
    If[verbose, Print["  iter ", it, ": |dom|=", ScientificForm[Abs[N[dom]], 3], " |dAlm|=", ScientificForm[Abs[N[dAlm]], 3]]];
    If[maxD < tol, converged = True; Break[]];
  , {it, 1, 25}];
  {omHP, AlmHP, converged}
];

(* === Validation: Schwarzschild first === *)
Print["=== Step 0: Schwarzschild validation ==="];
s = -2; l = 2; m = 2;
wp = 100; nMax = 500;

omSchw = SetPrecision[omegaHP220, wp];
AlmSchw = SetPrecision[l (l + 1) - s (s - 1), wp];

fRschw = leaverR[omSchw, AlmSchw, s, m, SetPrecision[0, wp], nMax, wp];
Print["Schwarzschild |Leaver_R| = ", ScientificForm[Abs[N[fRschw]], 3]];

(* === Step 1: Adiabatic continuation === *)
Print["\n=== Adiabatic HP Kerr QNM ===\n"];

kerrResults = {{0, omSchw, AlmSchw}};
prevOm = omSchw;
prevAlm = AlmSchw;

(* Fine steps for small a *)
Print["--- Phase 1: a = 0.01 to 0.10 ---"];
Do[
  aFrac = SetPrecision[da/100, wp];
  {omNew, AlmNew, ok} = Quiet[hpNewton[prevOm, prevAlm, s, m, aFrac, wp, nMax, 10^(-50)]];
  If[!ok, Print["FAILED at a=", N[aFrac, 3]]; Abort[]];
  prevOm = omNew; prevAlm = AlmNew;
  If[da == 10, 
    omConv = If[Re[N[omNew]] < 0, -Conjugate[omNew], omNew];
    Print["a=0.10: om=", N[omConv, 15], " Alm=", N[AlmNew, 10]];
    AppendTo[kerrResults, {1/10, omNew, AlmNew}];
  ];
, {da, 1, 10}];

(* Medium steps *)
Print["--- Phase 2: a = 0.15 to 0.70 ---"];
Do[
  aFrac = SetPrecision[da/100, wp];
  {omNew, AlmNew, ok} = Quiet[hpNewton[prevOm, prevAlm, s, m, aFrac, wp, nMax, 10^(-50)]];
  If[!ok, Print["FAILED at a=", N[aFrac, 3]]; Abort[]];
  prevOm = omNew; prevAlm = AlmNew;
  If[Mod[da, 10] == 0,
    omConv = If[Re[N[omNew]] < 0, -Conjugate[omNew], omNew];
    Print["a=", N[aFrac, 2], ": om=", N[omConv, 15], " Alm=", N[AlmNew, 10]];
    AppendTo[kerrResults, {da/100, omNew, AlmNew}];
  ];
, {da, 15, 70, 5}];

(* === Verification against BHPT === *)
Print["\n=== Verification vs BHPT ==="];
Do[
  {aVal, omHP, AlmHP} = entry;
  If[aVal == 0, Continue[]];
  omConv = If[Re[N[omHP]] < 0, -Conjugate[omHP], omHP];
  bhptVal = Quiet[QuasiNormalMode[s, l, m, 0, N[aVal]]];
  diff = Abs[N[omConv] - bhptVal];
  Print["a=", PaddedForm[N[aVal], {2, 1}], ": HP=", N[omConv, 15], " BHPT=", bhptVal, " |diff|=", ScientificForm[diff, 3]];
, {entry, kerrResults}];

(* nMax convergence *)
Print["\n--- nMax convergence test at a=0.3 ---"];
{om03, Alm03, _} = Select[kerrResults, N[#[[1]]] == 0.3 &][[1]];
{om03b, Alm03b, ok03b} = Quiet[hpNewton[om03, Alm03, s, m, SetPrecision[3/10, wp], wp, 1000, 10^(-80)]];
om03conv = If[Re[N[om03]] < 0, -Conjugate[om03], om03];
om03bconv = If[Re[N[om03b]] < 0, -Conjugate[om03b], om03b];
Print["nMax=500:  ", N[om03conv, 30]];
Print["nMax=1000: ", N[om03bconv, 30]];
Print["|diff|= ", Abs[N[om03conv, 30] - N[om03bconv, 30]]];

(* Save *)
Print["\n--- Saving ---"];
lines = {"(* HP Kerr QNMs via adiabatic Lentz method *)",
  "(* s=-2, l=2, m=2, n=0, WP=" <> ToString[wp] <> ", nMax=" <> ToString[nMax] <> " *)",
  "(* Convention: omega_raw (may have Re<0); 4th-quadrant = If[Re<0, -Conj, id] *)",
  "kerrHPQNMs = {"};
Do[
  comma = If[i < Length[kerrResults], ",", ""];
  AppendTo[lines, "  {" <> ToString[kerrResults[[i, 1]], InputForm] <> ", " <>
    ToString[kerrResults[[i, 2]], InputForm] <> ", " <>
    ToString[kerrResults[[i, 3]], InputForm] <> "}" <> comma];
, {i, Length[kerrResults]}];
AppendTo[lines, "};"];
Export["tests/kerr_hp_qnms.m", StringRiffle[lines, "\n"], "Text"];
Print["Saved ", Length[kerrResults], " entries"];
Print["\n=== DONE ==="];
