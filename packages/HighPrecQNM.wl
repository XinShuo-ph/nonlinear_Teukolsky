(* ::Package:: *)

BeginPackage["HighPrecQNM`"];

SchwarzQNMHP::usage = "SchwarzQNMHP[s, l, n, wp] computes Schwarzschild QNM frequency to wp digits.";
KerrQNMHP::usage = "KerrQNMHP[s, l, m, a, n, wp] computes Kerr QNM {omega, Alm} to wp digits via adiabatic continuation.";

Begin["`Private`"];

(* Schwarzschild Leaver coefficients (M=1, BHPT convention) *)
alS[i_, w_] := i^2 + (2 - 4 I w) i + 1 - 4 I w;
dlS[i_, w_, s_, l_] := -2 i^2 + (-2 + 16 I w) i + 32 w^2 + 8 I w - l(l+1) + s^2 - 1;
gaS[i_, w_, s_] := i^2 - 8 I w i - 16 w^2 - s^2;

(* Schwarzschild: Wallis CF tail from startIdx to nMax *)
(* Exactly matches prototype p2_m1_hp_qnm_v2.wl which achieved 200 digits *)
schwCFTail[startIdx_, w_, s_, l_, nMax_, wp_] := Module[
  {Am2, Am1, Bm2, Bm1, Ak, Bk, ak, bk, res, resOld},
  Am2 = SetPrecision[1, wp]; Bm2 = SetPrecision[0, wp];
  Am1 = SetPrecision[0, wp]; Bm1 = SetPrecision[1, wp];
  res = SetPrecision[0, wp]; resOld = SetPrecision[Indeterminate, wp];
  Do[
    ak = SetPrecision[-alS[k - 1, w] gaS[k, w, s], wp];
    bk = SetPrecision[dlS[k, w, s, l], wp];
    Ak = SetPrecision[bk Am1 + ak Am2, wp];
    Bk = SetPrecision[bk Bm1 + ak Bm2, wp];
    res = SetPrecision[Ak / Bk, wp];
    If[res === resOld, Break[]];
    resOld = res;
    Am2 = Am1; Am1 = Ak;
    Bm2 = Bm1; Bm1 = Bk;
  , {k, startIdx, nMax}];
  res
];

schwLeaverCondition[w_, s_, l_, nInv_, nMax_, wp_] := Module[{upPart, downPart},
  downPart = schwCFTail[nInv + 1, w, s, l, nMax, wp];
  upPart = SetPrecision[0, wp];
  If[nInv >= 1,
    Do[upPart = SetPrecision[-alS[nInv - i, w] gaS[nInv - i + 1, w, s] /
                (dlS[nInv - i, w, s, l] + upPart), wp],
      {i, 1, nInv}];
  ];
  SetPrecision[dlS[nInv, w, s, l] + upPart + downPart, wp]
];

SchwarzQNMHP[s_Integer, l_Integer, n_Integer, wp_Integer] := Module[
  {omHP, h, f, df, dom, nInv = n, nMax = 500},
  omHP = SetPrecision[
    Switch[{Abs[s], l, n},
      {2, 2, 0}, 0.3736716844180418358 - 0.08896231568893569828 I,
      {2, 3, 0}, 0.5994110476 - 0.0927030182 I,
      {2, 4, 0}, 0.8091835608 - 0.0941641498 I,
      _, (l + 1/2)/Sqrt[27] - I (n + 1/2)/Sqrt[27]
    ], wp];
  h = SetPrecision[10^(-Round[wp/3]), wp];
  Do[
    f = schwLeaverCondition[omHP, s, l, nInv, nMax, wp];
    df = (schwLeaverCondition[omHP + h, s, l, nInv, nMax, wp] - 
          schwLeaverCondition[omHP - h, s, l, nInv, nMax, wp])/(2 h);
    dom = -f/df;
    omHP = SetPrecision[omHP + dom, wp];
    If[Abs[N[dom]] < 10^(-(wp - 10)), Break[]];
  , {iter, 1, 30}];
  If[Re[N[omHP]] < 0, -Conjugate[omHP], omHP]
];

(* Kerr Leaver coefficients (verified identical to BHPT) *)
bKf[a_] := Sqrt[4 - 4 a^2];

alR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bKf[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bKf[a];
btR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bKf[a]) I w + 4 I (2 w - a m)/bKf[a]) i + (16 + 4 bKf[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bKf[a]) I w + (8 w + 2 I)(2 w - a m)/bKf[a];
gaR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bKf[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bKf[a];

kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;

alA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
btA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gaA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

(* Kerr: Wallis CF tail for radial *)
kerrCFTailR[w_, Alm_, s_, m_, a_, nMax_, wp_] := Module[
  {Am2, Am1, Bm2, Bm1, Ak, Bk, ak, bk, res, resOld},
  Am2 = SetPrecision[1, wp]; Bm2 = SetPrecision[0, wp];
  Am1 = SetPrecision[0, wp]; Bm1 = SetPrecision[1, wp];
  res = SetPrecision[0, wp]; resOld = SetPrecision[Indeterminate, wp];
  Do[
    ak = SetPrecision[-alR[k - 1, w, s, m, a] gaR[k, w, s, m, a], wp];
    bk = SetPrecision[btR[k, w, Alm, s, m, a], wp];
    Ak = SetPrecision[bk Am1 + ak Am2, wp];
    Bk = SetPrecision[bk Bm1 + ak Bm2, wp];
    res = SetPrecision[Ak / Bk, wp];
    If[res === resOld, Break[]];
    resOld = res;
    Am2 = Am1; Am1 = Ak;
    Bm2 = Bm1; Bm1 = Bk;
  , {k, 1, nMax}];
  res
];

(* Kerr: Wallis CF tail for angular *)
kerrCFTailA[w_, Alm_, s_, m_, a_, nMax_, wp_] := Module[
  {Am2, Am1, Bm2, Bm1, Ak, Bk, ak, bk, res, resOld},
  Am2 = SetPrecision[1, wp]; Bm2 = SetPrecision[0, wp];
  Am1 = SetPrecision[0, wp]; Bm1 = SetPrecision[1, wp];
  res = SetPrecision[0, wp]; resOld = SetPrecision[Indeterminate, wp];
  Do[
    ak = SetPrecision[-alA[k - 1, w, s, m, a] gaA[k, w, s, m, a], wp];
    bk = SetPrecision[btA[k, w, Alm, s, m, a], wp];
    Ak = SetPrecision[bk Am1 + ak Am2, wp];
    Bk = SetPrecision[bk Bm1 + ak Bm2, wp];
    res = SetPrecision[Ak / Bk, wp];
    If[res === resOld, Break[]];
    resOld = res;
    Am2 = Am1; Am1 = Ak;
    Bm2 = Bm1; Bm1 = Bk;
  , {k, 1, nMax}];
  res
];

kerrLeaverR[w_, Alm_, s_, m_, a_, wp_] := btR[0, w, Alm, s, m, a] + kerrCFTailR[w, Alm, s, m, a, 300, wp];
kerrLeaverA[w_, Alm_, s_, m_, a_, wp_] := btA[0, w, Alm, s, m, a] + kerrCFTailA[w, Alm, s, m, a, 300, wp];

kerrNewton[omSeed_, AlmSeed_, s_, m_, a_, wp_] := Module[
  {omHP, AlmHP, aHP, h, fR, fA, JRo, JRa, JAo, JAa, det, dom, dAlm, maxD, converged = False},
  aHP = SetPrecision[a, wp];
  omHP = SetPrecision[omSeed, wp];
  AlmHP = SetPrecision[AlmSeed, wp];
  h = SetPrecision[10^(-Round[wp/3]), wp];
  Do[
    fR = kerrLeaverR[omHP, AlmHP, s, m, aHP, wp];
    fA = kerrLeaverA[omHP, AlmHP, s, m, aHP, wp];
    JRo = (kerrLeaverR[omHP + h, AlmHP, s, m, aHP, wp] - kerrLeaverR[omHP - h, AlmHP, s, m, aHP, wp])/(2 h);
    JRa = (kerrLeaverR[omHP, AlmHP + h, s, m, aHP, wp] - kerrLeaverR[omHP, AlmHP - h, s, m, aHP, wp])/(2 h);
    JAo = (kerrLeaverA[omHP + h, AlmHP, s, m, aHP, wp] - kerrLeaverA[omHP - h, AlmHP, s, m, aHP, wp])/(2 h);
    JAa = (kerrLeaverA[omHP, AlmHP + h, s, m, aHP, wp] - kerrLeaverA[omHP, AlmHP - h, s, m, aHP, wp])/(2 h);
    det = JRo JAa - JRa JAo;
    dom = -(fR JAa - fA JRa)/det;
    dAlm = -(fA JRo - fR JAo)/det;
    omHP = SetPrecision[omHP + dom, wp];
    AlmHP = SetPrecision[AlmHP + dAlm, wp];
    maxD = Max[Abs[N[dom]], Abs[N[dAlm]]];
    If[maxD < 10^(-(wp - 15)), converged = True; Break[]];
  , {iter, 1, 20}];
  {omHP, AlmHP, converged}
];

KerrQNMHP[s_Integer, l_Integer, m_Integer, a_, n_Integer, wp_Integer] := Module[
  {aTarget, prevOm, prevAlm, omHP, AlmHP, ok, daStep, aSteps, aVal},
  aTarget = N[a];
  If[aTarget == 0., Return[{SchwarzQNMHP[s, l, n, wp], SetPrecision[l(l + 1) - s(s - 1), wp]}]];
  
  prevOm = SchwarzQNMHP[s, l, n, wp];
  prevAlm = SetPrecision[l(l + 1) - s(s - 1), wp];
  
  daStep = Min[0.01, aTarget/5];
  aSteps = Table[SetPrecision[i daStep, wp], {i, 1, Floor[aTarget/daStep]}];
  If[Abs[N[Last[aSteps]] - aTarget] > 10^(-10), AppendTo[aSteps, SetPrecision[aTarget, wp]]];
  
  Do[
    {omHP, AlmHP, ok} = Quiet[kerrNewton[prevOm, prevAlm, s, m, aVal, wp]];
    If[!ok, Return[{$Failed, $Failed}]];
    prevOm = omHP; prevAlm = AlmHP;
  , {aVal, aSteps}];
  
  {If[Re[N[prevOm]] < 0, -Conjugate[prevOm], prevOm], prevAlm}
];

End[];

EndPackage[];
