(* Plan 2 M1: HP Kerr QNM — Final working version *)
(* Key insights from debugging: *)
(*  1. BHPT QNM gives Re[ω]<0, needs ω→-Conjugate[ω] flip *)
(*  2. BHPT ContFrac limited to ~15 digits even at high WP *)
(*  3. Backward recursion CF works at arbitrary precision *)
(*  4. Need correct Alm convention and mode tracking *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];
Get["tests/qnm_hp_value.m"];

(* BHPT Kerr coefficients (M=1) *)
bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];

kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

(* High-precision CF via backward recursion *)
backCF[alpF_, betF_, gamF_, start_, nMax_] := Module[{r = 0, k},
  Do[r = -alpF[k - 1] gamF[k] / (betF[k] + r), {k, nMax, start, -1}];
  r
];

leaverR[w_, Alm_, s_, m_, a_, nInv_, nMax_] := Module[{down, up = 0, i},
  down = backCF[
    Function[k, Evaluate[aR[k, w, s, m, a]]],
    Function[k, Evaluate[bR[k, w, Alm, s, m, a]]],
    Function[k, Evaluate[gR[k, w, s, m, a]]],
    nInv + 1, nMax];
  Do[up = -aR[nInv - i, w, s, m, a] gR[nInv - i + 1, w, s, m, a] / 
       (bR[nInv - i, w, Alm, s, m, a] + up), {i, 1, nInv}];
  bR[nInv, w, Alm, s, m, a] + up + down
];

leaverAn[w_, Alm_, s_, m_, a_, nInv_, nMax_] := Module[{down, up = 0, i},
  down = backCF[
    Function[k, Evaluate[aA[k, w, s, m, a]]],
    Function[k, Evaluate[bA[k, w, Alm, s, m, a]]],
    Function[k, Evaluate[gA[k, w, s, m, a]]],
    nInv + 1, nMax];
  Do[up = -aA[nInv - i, w, s, m, a] gA[nInv - i + 1, w, s, m, a] / 
       (bA[nInv - i, w, Alm, s, m, a] + up), {i, 1, nInv}];
  bA[nInv, w, Alm, s, m, a] + up + down
];

(* Get BHPT seeds with proper sign *)
getBHPTSeed[s_, l_, m_, n_, a_] := Module[{om, AlmGuess},
  om = Quiet[QuasiNormalMode[s, l, m, n, a]];
  AlmGuess = (l + 1/2)^2 - (a om)^2/2 (1 - (m/(l + 1/2))^2);
  {om, AlmGuess}
];

(* Test diagnostic: evaluate both CFs at the BHPT seed *)
Print["=== Diagnostic: backward CF at BHPT seeds ===\n"];
s = -2; l = 2; m = 2; nMax = 500;

Do[
  {omSeed, AlmGuess} = getBHPTSeed[s, l, m, 0, aVal];
  
  fR = leaverR[omSeed, AlmGuess, s, m, aVal, 0, nMax];
  fA = leaverAn[omSeed, AlmGuess, s, m, aVal, 0, nMax];
  Print["a=", aVal, ": omega=", omSeed, " Alm_guess=", N[AlmGuess, 6],
    " |fR|=", Abs[fR], " |fA|=", Abs[fA]];
, {aVal, {0.1, 0.3, 0.5}}];

(* Now Newton-refine at machine precision to get correct (omega, Alm) *)
Print["\n=== Machine-precision Newton on backward CF ===\n"];

mpNewton[omIn_, AlmIn_, s_, m_, a_, nMax_, nIters_] := Module[
  {om = omIn, Alm = AlmIn, h = 1*^-8, dom, dAlm, fR, fA, JRo, JRa, JAo, JAa, det},
  Do[
    fR = leaverR[om, Alm, s, m, a, 0, nMax];
    fA = leaverAn[om, Alm, s, m, a, 0, nMax];
    JRo = (leaverR[om + h, Alm, s, m, a, 0, nMax] - leaverR[om - h, Alm, s, m, a, 0, nMax])/(2 h);
    JRa = (leaverR[om, Alm + h, s, m, a, 0, nMax] - leaverR[om, Alm - h, s, m, a, 0, nMax])/(2 h);
    JAo = (leaverAn[om + h, Alm, s, m, a, 0, nMax] - leaverAn[om - h, Alm, s, m, a, 0, nMax])/(2 h);
    JAa = (leaverAn[om, Alm + h, s, m, a, 0, nMax] - leaverAn[om, Alm - h, s, m, a, 0, nMax])/(2 h);
    det = JRo JAa - JRa JAo;
    dom = -(fR JAa - fA JRa)/det;
    dAlm = -(fA JRo - fR JAo)/det;
    om = om + dom;
    Alm = Alm + dAlm;
    If[Max[Abs[dom], Abs[dAlm]] < 1*^-13, Break[]];
  , {nIters}];
  {om, Alm, Abs[leaverR[om, Alm, s, m, a, 0, nMax]], Abs[leaverAn[om, Alm, s, m, a, 0, nMax]]}
];

Do[
  {omSeed, AlmGuess} = getBHPTSeed[s, l, m, 0, aVal];
  {omConv, AlmConv, fRabs, fAabs} = mpNewton[omSeed, AlmGuess, s, m, aVal, nMax, 20];
  bhptRef = Quiet[QuasiNormalMode[s, l, m, 0, aVal]];
  Print["a=", aVal, ": omega=", omConv, " |fR|=", fRabs, " |fA|=", fAabs,
    "\n  BHPT=", bhptRef, " |diff|=", Abs[omConv - bhptRef]];
, {aVal, {0.1, 0.3, 0.5}}];

(* HP refinement *)
Print["\n=== HP Refinement (WP=100) ===\n"];
wp = 100;
kerrResults = {};

Do[
  aNum = N[aRat];
  {omSeed, AlmGuess} = getBHPTSeed[s, l, m, 0, aNum];
  {omMP, AlmMP, fRmp, fAmp} = mpNewton[omSeed, AlmGuess, s, m, aNum, nMax, 20];
  
  (* HP refinement *)
  aHP = SetPrecision[aRat, wp];
  omHP = SetPrecision[omMP, wp];
  AlmHP = SetPrecision[AlmMP, wp];
  
  Do[
    h = SetPrecision[10^(-33), wp];
    fR = leaverR[omHP, AlmHP, s, m, aHP, 0, nMax];
    fA = leaverAn[omHP, AlmHP, s, m, aHP, 0, nMax];
    JRo = (leaverR[omHP + h, AlmHP, s, m, aHP, 0, nMax] - leaverR[omHP - h, AlmHP, s, m, aHP, 0, nMax])/(2 h);
    JRa = (leaverR[omHP, AlmHP + h, s, m, aHP, 0, nMax] - leaverR[omHP, AlmHP - h, s, m, aHP, 0, nMax])/(2 h);
    JAo = (leaverAn[omHP + h, AlmHP, s, m, aHP, 0, nMax] - leaverAn[omHP - h, AlmHP, s, m, aHP, 0, nMax])/(2 h);
    JAa = (leaverAn[omHP, AlmHP + h, s, m, aHP, 0, nMax] - leaverAn[omHP, AlmHP - h, s, m, aHP, 0, nMax])/(2 h);
    det = JRo JAa - JRa JAo;
    dom = -(fR JAa - fA JRa)/det;
    dAlm = -(fA JRo - fR JAo)/det;
    omHP = SetPrecision[omHP + dom, wp];
    AlmHP = SetPrecision[AlmHP + dAlm, wp];
    maxD = Max[Abs[N[dom]], Abs[N[dAlm]]];
    If[it <= 3 || maxD < 1*^-30,
      Print["  a=", aNum, " iter ", it, ": |dom|=", ScientificForm[Abs[N[dom]], 3],
        " |fR|=", ScientificForm[Abs[N[fR]], 3]];
    ];
    If[maxD < 1*^-50, Break[]];
  , {it, 1, 15}];
  
  (* Apply sign convention *)
  omFinal = If[Re[N[omHP]] < 0, -Conjugate[omHP], omHP];
  
  bhptRef = Quiet[QuasiNormalMode[s, l, m, 0, aNum]];
  Print["a=", aNum, " FINAL: HP=", N[omFinal, 15], " BHPT=", bhptRef,
    " |diff|=", ScientificForm[Abs[N[omFinal, 20] - bhptRef], 3],
    " Prec=", Precision[omHP]];
  AppendTo[kerrResults, {aNum, omFinal, AlmHP}];
, {aRat, {1/10, 3/10, 1/2, 7/10}}];

(* Save *)
Print["\n--- Saving ---"];
lines = {"(* HP Kerr QNMs: {a, omega, Alm} for s=-2, l=2, m=2, n=0, WP=100 *)", "kerrHPQNMs = {"};
Do[
  comma = If[i < Length[kerrResults], ",", ""];
  AppendTo[lines, "  {" <> ToString[kerrResults[[i, 1]]] <> ", " <> ToString[kerrResults[[i, 2]], InputForm] <> ", " <> ToString[kerrResults[[i, 3]], InputForm] <> "}" <> comma];
, {i, Length[kerrResults]}];
AppendTo[lines, "};"];
Export["tests/kerr_hp_qnms.m", StringRiffle[lines, "\n"], "Text"];
Print["Saved ", Length[kerrResults], " entries"];

Print["\n=== Done ==="];
