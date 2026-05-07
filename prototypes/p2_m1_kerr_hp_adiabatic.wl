(* Plan 2 M1: HP Kerr QNM with adiabatic continuation *)
(* Track fundamental (n=0) mode continuously from Schwarzschild *)
(* Key insight: BHPT FindRoot can jump modes; adiabatic continuation avoids this *)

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

hpNewton[omSeed_, AlmSeed_, s_, m_, a_, wp_, nMax_, tol_] := Module[
  {omHP, AlmHP, aHP, h, fR, fA, JRo, JRa, JAo, JAa, det, dom, dAlm, maxD, converged = False},
  aHP = SetPrecision[a, wp];
  omHP = SetPrecision[omSeed, wp];
  AlmHP = SetPrecision[AlmSeed, wp];
  h = SetPrecision[10^(-33), wp];
  Do[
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
    If[maxD < tol, converged = True; Break[]];
  , {it, 1, 20}];
  {omHP, AlmHP, converged}
];

(* === Main: adiabatic continuation from Schwarzschild === *)
Print["=== HP Kerr QNM: Adiabatic Continuation ===\n"];
s = -2; l = 2; m = 2;
wp = 100;
nMax = 500;

(* Schwarzschild seed from our validated HP solver *)
omSchw = omegaHP220;
AlmSchw = SetPrecision[l (l + 1) - s (s - 1), wp];
Print["Schwarzschild seed: om=", N[omSchw, 15], " Alm=", N[AlmSchw, 5]];

(* Step 1: fine grid from a=0 to a=0.01 *)
Print["\n--- Phase 1: small-a warmup (a=0 to 0.05) ---"];
prevOm = omSchw;
prevAlm = AlmSchw;

Do[
  aVal = SetPrecision[da/100, wp];
  {omNew, AlmNew, ok} = hpNewton[prevOm, prevAlm, s, m, aVal, wp, nMax, 10^(-50)];
  If[!ok, Print["FAILED at a=", N[aVal]]; Break[]];
  prevOm = omNew; prevAlm = AlmNew;
, {da, 1, 5}];
Print["a=0.05: om=", N[prevOm, 15], " Alm=", N[prevAlm, 10]];

(* Step 2: medium grid from a=0.05 to a=0.1 *)
Do[
  aVal = SetPrecision[da/100, wp];
  {omNew, AlmNew, ok} = hpNewton[prevOm, prevAlm, s, m, aVal, wp, nMax, 10^(-50)];
  If[!ok, Print["FAILED at a=", N[aVal]]; Break[]];
  prevOm = omNew; prevAlm = AlmNew;
, {da, 6, 10}];
Print["a=0.10: om=", N[prevOm, 15], " Alm=", N[prevAlm, 10]];

(* Step 3: coarser grid from a=0.1 to a=0.7 with da=0.05 *)
Print["\n--- Phase 2: main sweep (a=0.1 to 0.7) ---"];
kerrResults = {{0, omSchw, AlmSchw}};
AppendTo[kerrResults, {1/10, prevOm, prevAlm}];

Do[
  aVal = SetPrecision[da/100, wp];
  {omNew, AlmNew, ok} = hpNewton[prevOm, prevAlm, s, m, aVal, wp, nMax, 10^(-50)];
  If[!ok, Print["FAILED at a=", N[aVal]]; Break[]];
  
  omConv = If[Re[N[omNew]] < 0, -Conjugate[omNew], omNew];
  
  If[Mod[da, 10] == 0,
    Print["a=", N[aVal, 3], ": om=", N[omConv, 15], " Alm=", N[AlmNew, 10]];
    AppendTo[kerrResults, {da/100, omNew, AlmNew}];
  ];
  prevOm = omNew; prevAlm = AlmNew;
, {da, 15, 70, 5}];

(* Verification: compare with BHPT at a=0.3 *)
Print["\n--- Verification ---"];
bhpt03 = Quiet[QuasiNormalMode[s, l, m, 0, 0.3]];
{omHP03, AlmHP03, _} = Select[kerrResults, N[#[[1]]] == 0.3 &][[1]];
omHP03conv = If[Re[N[omHP03]] < 0, -Conjugate[omHP03], omHP03];
Print["a=0.3 HP:   ", N[omHP03conv, 15]];
Print["a=0.3 BHPT: ", bhpt03];
Print["|diff| = ", Abs[N[omHP03conv] - bhpt03]];

(* nMax convergence check: compare nMax=500 vs 1000 at a=0.3 *)
Print["\n--- nMax convergence at a=0.3 ---"];
{om1k, Alm1k, ok1k} = hpNewton[omHP03, AlmHP03, s, m, SetPrecision[3/10, wp], wp, 1000, 10^(-80)];
Print["nMax=500:  om = ", N[omHP03conv, 30]];
om1kconv = If[Re[N[om1k]] < 0, -Conjugate[om1k], om1k];
Print["nMax=1000: om = ", N[om1kconv, 30]];
Print["|diff| = ", Abs[N[omHP03conv, 30] - N[om1kconv, 30]]];

(* Save results *)
Print["\n--- Saving HP QNMs ---"];
lines = {"(* HP Kerr QNMs via adiabatic continuation: {a, omega_raw, Alm} *)",
  "(* s=-2, l=2, m=2, n=0, WP=" <> ToString[wp] <> ", nMax=" <> ToString[nMax] <> " *)",
  "(* omega_raw may have Re<0; apply -Conjugate to get 4th quadrant convention *)",
  "kerrHPQNMs = {"};
Do[
  comma = If[i < Length[kerrResults], ",", ""];
  AppendTo[lines, "  {" <> ToString[kerrResults[[i, 1]], InputForm] <> ", " <> 
    ToString[kerrResults[[i, 2]], InputForm] <> ", " <> 
    ToString[kerrResults[[i, 3]], InputForm] <> "}" <> comma];
, {i, Length[kerrResults]}];
AppendTo[lines, "};"];
Export["tests/kerr_hp_qnms.m", StringRiffle[lines, "\n"], "Text"];
Print["Saved ", Length[kerrResults], " entries to tests/kerr_hp_qnms.m"];

Print["\n=== HP Kerr QNM Adiabatic Complete ==="];
