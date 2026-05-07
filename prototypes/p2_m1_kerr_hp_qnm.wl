(* Plan 2 M1: HP Kerr QNM via adiabatic continuation *)
(* Schwarzschild HP QNM already verified - load it and continue to Kerr *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];

(* Load HP Schwarzschild QNM *)
Get["tests/qnm_hp_value.m"];
Print["HP Schwarzschild QNM loaded, Precision = ", Precision[omegaHP220]];
Print["  omega = ", N[omegaHP220, 25]];

(* Schwarzschild recurrence coefficients (M=1) *)
alS[i_, w_] := i^2 - 4 I w i + 2 i - 4 I w + 1;
dlS[i_, w_, s_, l_] := -2 i^2 - (2 - 16 I w) i + 32 w^2 + 8 I w - l(l + 1) + s^2 - 1;
gaS[i_, w_, s_] := i^2 - 8 I w i - 16 w^2 - s^2;

(* Kerr coefficients (M=1, from BHPT QNM) *)
bK[a_] := Sqrt[4 - 4 a^2];
alK[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
blK[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I) (2 w - a m)/bK[a];
gaK[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];

(* Angular coefficients *)
kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
alA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
blA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gaA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

(* Wallis CF computation *)
wallisCF[alphaF_, betaF_, gammaF_, startIdx_, nMax_, wp_] := Module[
  {Am2, Am1, Bm2, Bm1, Ak, Bk, ak, bk, res, resOld, k, scale},
  Am2 = SetPrecision[1, wp]; Bm2 = SetPrecision[0, wp];
  Am1 = SetPrecision[0, wp]; Bm1 = SetPrecision[1, wp];
  res = SetPrecision[0, wp]; resOld = SetPrecision[-1, wp];
  Do[
    ak = SetPrecision[-alphaF[k - 1] gammaF[k], wp];
    bk = SetPrecision[betaF[k], wp];
    Ak = bk Am1 + ak Am2;
    Bk = bk Bm1 + ak Bm2;
    (* Rescale to prevent overflow *)
    If[Abs[Bk] > 10^50,
      scale = Abs[Bk];
      Ak = Ak/scale; Bk = Bk/scale;
      Am1 = Am1/scale; Bm1 = Bm1/scale;
    ];
    If[Bk != 0,
      res = Ak/Bk;
      If[res === resOld, Break[]];
      resOld = res;
    ];
    Am2 = Am1; Am1 = Ak;
    Bm2 = Bm1; Bm1 = Bk;
  , {k, startIdx, nMax}];
  res
];

(* Leaver conditions using Wallis CF *)
leaverRad[w_, Alm_, s_, m_, a_, nInv_, nMax_, wp_] := Module[{down, up, i},
  down = wallisCF[
    Function[k, alK[k, w, s, m, a]],
    Function[k, blK[k, w, Alm, s, m, a]],
    Function[k, gaK[k, w, s, m, a]],
    nInv + 1, nMax, wp];
  up = SetPrecision[0, wp];
  If[nInv >= 1,
    Do[
      up = SetPrecision[-alK[nInv - i, w, s, m, a] gaK[nInv - i + 1, w, s, m, a] / 
           (blK[nInv - i, w, Alm, s, m, a] + up), wp];
    , {i, 1, nInv}];
  ];
  blK[nInv, w, Alm, s, m, a] + up + down
];

leaverAng[w_, Alm_, s_, m_, a_, nInv_, nMax_, wp_] := Module[{down, up, i},
  down = wallisCF[
    Function[k, alA[k, w, s, m, a]],
    Function[k, blA[k, w, Alm, s, m, a]],
    Function[k, gaA[k, w, s, m, a]],
    nInv + 1, nMax, wp];
  up = SetPrecision[0, wp];
  If[nInv >= 1,
    Do[
      up = SetPrecision[-alA[nInv - i, w, s, m, a] gaA[nInv - i + 1, w, s, m, a] / 
           (blA[nInv - i, w, Alm, s, m, a] + up), wp];
    , {i, 1, nInv}];
  ];
  blA[nInv, w, Alm, s, m, a] + up + down
];

(* Newton step for coupled (omega, Alm) *)
kerrNewton[om_, Alm_, s_, m_, a_, nR_, nA_, nMax_, wp_] := Module[
  {h, fR, fA, JRo, JRa, JAo, JAa, det},
  h = SetPrecision[10^(-wp/3), wp];
  fR = leaverRad[om, Alm, s, m, a, nR, nMax, wp];
  fA = leaverAng[om, Alm, s, m, a, nA, nMax, wp];
  JRo = (leaverRad[om + h, Alm, s, m, a, nR, nMax, wp] - leaverRad[om - h, Alm, s, m, a, nR, nMax, wp])/(2 h);
  JRa = (leaverRad[om, Alm + h, s, m, a, nR, nMax, wp] - leaverRad[om, Alm - h, s, m, a, nR, nMax, wp])/(2 h);
  JAo = (leaverAng[om + h, Alm, s, m, a, nA, nMax, wp] - leaverAng[om - h, Alm, s, m, a, nA, nMax, wp])/(2 h);
  JAa = (leaverAng[om, Alm + h, s, m, a, nA, nMax, wp] - leaverAng[om, Alm - h, s, m, a, nA, nMax, wp])/(2 h);
  det = JRo JAa - JRa JAo;
  {-(fR JAa - fA JRa)/det, -(fA JRo - fR JAo)/det, Abs[fR], Abs[fA]}
];

(* === Adiabatic continuation === *)
Print["\n=== Adiabatic Continuation from a=0 to a=0.7 ===\n"];
wp = 100; (* Start with lower WP for speed *)
nMax = 200;
s = -2; m = 2;
nInvR = 0; nInvA = 0;

(* At a=0, need starting Alm *)
(* For s=-2, l=2, m=2 at a=0: angular eigenvalue *)
(* Test: what is Alm at a=0? The BHPT convention for Alm is the SEPARATION CONSTANT *)
(* From blA[0, w, Alm, -2, 2, 0]: *)
(*   k1=|2-(-2)|/2=2, k2=|2+(-2)|/2=0 *)
(*   = 0 + 0 - (0 - 2*3) - (0 + 6 + Alm) = 6 - 6 - Alm = -Alm *)
(* At a=0, gaA[i]=0 so the CF degenerates. The eigenvalue is determined by blA[n]=0 for some n *)
(* blA[n,w,Alm,-2,2,0] = n(n-1) + 2n(2+0+1) - (0-2*3) - (0+6+Alm) = n²+5n+6-6-Alm = n²+5n-Alm *)
(* For l=2, the eigenvalue corresponds to the l=2 angular function *)
(* The l-th eigenvalue has the n-th coefficient non-zero for n=0..l-max(|m|,|s|) *)
(* For l=2, s=-2, m=2: l-k1 = 2-2 = 0, so only n=0 matters *)
(* At n=0: blA[0] = -Alm. For truncation: Alm=0 *)
(* But actually for a proper normalization... *)
(* Let me just use a tiny a and Newton on angular alone *)

Print["Step 1: Find Alm at small a..."];
aSmall = SetPrecision[1/1000, wp];
omInit = SetPrecision[omegaHP220, wp];

(* Angular Newton: find Alm that makes angular CF = 0 *)
AlmTry = SetPrecision[0, wp]; (* Start with a=0 value *)
Do[
  fA = leaverAng[omInit, AlmTry, s, m, aSmall, 0, nMax, wp];
  h = SetPrecision[10^(-wp/3), wp];
  dfA = (leaverAng[omInit, AlmTry + h, s, m, aSmall, 0, nMax, wp] - 
         leaverAng[omInit, AlmTry - h, s, m, aSmall, 0, nMax, wp])/(2 h);
  If[dfA == 0, Print["  dfA=0, breaking"]; Break[]];
  dAlm = -fA/dfA;
  AlmTry = SetPrecision[AlmTry + dAlm, wp];
  If[Abs[dAlm] < 10^(-80), 
    Print["  Angular converged in ", it, " iters, |dAlm|=", ScientificForm[Abs[dAlm], 3]];
    Break[];
  ];
  If[it <= 3 || Mod[it, 5] == 0,
    Print["  ang iter ", it, ": Alm=", N[AlmTry, 8], " |dAlm|=", ScientificForm[Abs[dAlm], 3]];
  ];
, {it, 1, 30}];
Print["Alm at a=0.001: ", N[AlmTry, 15]];

(* Also find omega at a_small via radial CF *)
Print["\nStep 2: Refine omega at small a..."];
omTry = omInit;
Do[
  fR = leaverRad[omTry, AlmTry, s, m, aSmall, 0, nMax, wp];
  h = SetPrecision[10^(-wp/3), wp];
  dfR = (leaverRad[omTry + h, AlmTry, s, m, aSmall, 0, nMax, wp] - 
         leaverRad[omTry - h, AlmTry, s, m, aSmall, 0, nMax, wp])/(2 h);
  dom = -fR/dfR;
  omTry = SetPrecision[omTry + dom, wp];
  If[Abs[dom] < 10^(-80), 
    Print["  Omega converged in ", it, " iters"];
    Break[];
  ];
, {it, 1, 20}];
Print["omega at a=0.001: ", N[omTry, 15]];

(* Now adiabate *)
Print["\nStep 3: Adiabatic steps..."];
da = SetPrecision[1/100, wp];
aCurr = aSmall;
omCurr = omTry;
AlmCurr = AlmTry;

targetSpinsN = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7};
kerrResults = {};

Do[
  aNext = SetPrecision[aCurr + da, wp];
  omStep = omCurr;
  AlmStep = AlmCurr;
  
  converged = False;
  Do[
    {dom, dAlm, absR, absA} = kerrNewton[omStep, AlmStep, s, m, aNext, nInvR, nInvA, nMax, wp];
    omStep = SetPrecision[omStep + dom, wp];
    AlmStep = SetPrecision[AlmStep + dAlm, wp];
    If[Max[Abs[dom], Abs[dAlm]] < 10^(-80),
      converged = True; Break[];
    ];
  , {nI, 1, 20}];
  
  If[!converged, Print["WARNING: not converged at a=", N[aNext, 3]]];
  
  aCurr = aNext;
  omCurr = omStep;
  AlmCurr = AlmStep;
  
  aNum = Round[N[aCurr], 0.01];
  If[MemberQ[targetSpinsN, aNum],
    omBHPT = Quiet[QuasiNormalMode[s, 2, m, 0, aNum]];
    diffOm = If[NumericQ[omBHPT] && omBHPT != 0, Abs[N[omCurr, 20] - omBHPT], -1];
    Print["a=", N[aCurr, 3], ": HP=", N[omCurr, 12], 
      "  BHPT=", omBHPT,
      "  |diff|=", If[diffOm > 0, ScientificForm[diffOm, 3], "N/A"],
      "  Prec=", Precision[omCurr]];
    AppendTo[kerrResults, {aNum, omCurr, AlmCurr}];
  ];
, {step, 1, Round[0.7/N[da]]}];

(* Save *)
Print["\n--- Saving HP Kerr QNMs ---"];
lines = {"(* HP Kerr QNMs: {a, omega, Alm} for s=-2, l=2, m=2, n=0, WP=100 *)"};
AppendTo[lines, "kerrHPQNMs = {"];
Do[
  comma = If[i < Length[kerrResults], ",", ""];
  AppendTo[lines, "  {" <> ToString[kerrResults[[i, 1]]] <> ", " <> 
    ToString[kerrResults[[i, 2]], InputForm] <> ", " <>
    ToString[kerrResults[[i, 3]], InputForm] <> "}" <> comma];
, {i, Length[kerrResults]}];
AppendTo[lines, "};"];
Export["tests/kerr_hp_qnms.m", StringRiffle[lines, "\n"], "Text"];
Print["Saved ", Length[kerrResults], " entries"];

Print["\n=== Kerr HP QNM Complete ==="];
