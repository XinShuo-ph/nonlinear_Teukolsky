(* Plan 2 M1: HP QNM Solver v2 — using exact BHPT coefficient formulas *)
(* Uses Wallis method for CF to avoid structural zero issues *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];

Print["========================================"];
Print["  HP QNM SOLVER v2"];
Print["========================================\n"];

(* Schwarzschild recurrence coefficients from BHPT (M=1) *)
alS[i_, w_] := i^2 - 4 I w i + 2 i - 4 I w + 1;
dlS[i_, w_, s_, l_] := -2 i^2 - (2 - 16 I w) i + 32 w^2 + 8 I w - l(l + 1) + s^2 - 1;
gaS[i_, w_, s_] := i^2 - 8 I w i - 16 w^2 - s^2;

(* Verify gamma[1] for s=-2, l=2 *)
Print["gamma[1] with BHPT coefficients: ", Simplify[gaS[1, w, -2]]];
Print["  At w=0.37-0.09i: ", gaS[1, 0.37 - 0.09 I, -2], " (should be nonzero)"];

(* CF tail via Wallis (modified Lentz) method at high precision *)
cfTailWallis[startIdx_, w_, s_, l_, nMax_, wp_] := Module[
  {Am2, Am1, Bm2, Bm1, Ak, Bk, ak, bk, res, resOld, k},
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

(* Leaver condition with n-th inversion *)
leaverSchw[w_, s_, l_, nInv_, nMax_, wp_] := Module[{upPart, downPart},
  (* Downward tail from nInv+1 *)
  downPart = cfTailWallis[nInv + 1, w, s, l, nMax, wp];
  
  (* Upward CFK from nInv-1 down to 0 (if nInv >= 1) *)
  upPart = SetPrecision[0, wp];
  If[nInv >= 1,
    Do[
      upPart = SetPrecision[-alS[nInv - i, w] gaS[nInv - i + 1, w, s] / 
               (dlS[nInv - i, w, s, l] + upPart), wp];
    , {i, 1, nInv}];
  ];
  
  SetPrecision[dlS[nInv, w, s, l] + upPart + downPart, wp]
];

(* Test: |Leaver| at BHPT seed *)
omSeed = Quiet[QuasiNormalMode[-2, 2, 2, 0, 0]];
Print["\nBHPT seed: ", omSeed];
Do[
  val = leaverSchw[omSeed, -2, 2, nInv, 300, MachinePrecision];
  Print["nInv=", nInv, ": |Leaver| = ", Abs[val], " val=", val];
, {nInv, 0, 3}];

(* Newton-Raphson at WP=200 with nInv=0 *)
Print["\n=== Newton-Raphson (nInv=0, WP=200) ==="];
wp = 200;
nCF = 500;
nInv = 0;
s = -2; l = 2;

omN = SetPrecision[omSeed, wp];
Print["Seed: ", N[omN, 20]];

Do[
  fVal = leaverSchw[omN, s, l, nInv, nCF, wp];
  h = SetPrecision[10^(-wp/3), wp];
  fDeriv = (leaverSchw[omN + h, s, l, nInv, nCF, wp] - 
            leaverSchw[omN - h, s, l, nInv, nCF, wp]) / (2 h);
  delta = -fVal / fDeriv;
  omN = SetPrecision[omN + delta, wp];
  absD = Abs[delta];
  Print["Iter ", iter, ": |f|=", ScientificForm[Abs[fVal], 3], 
    " |delta|=", ScientificForm[absD, 3],
    " Re=", N[Re[omN], 15], " Im=", N[Im[omN], 15]];
  If[absD < 10^(-180), Break[]];
, {iter, 1, 15}];

Print["\nFinal HP Schwarzschild QNM (n=0):"];
Print["  omega = ", N[omN, 40]];
Print["  Precision = ", Precision[omN]];

(* Verify: |Leaver| should be ~0 *)
fFinal = leaverSchw[omN, s, l, nInv, nCF, wp];
Print["  |Leaver| = ", ScientificForm[Abs[fFinal], 3]];

(* Cross-check Re and Im parts *)
Print["\nCross-check with BHPT:"];
Print["  BHPT Re = ", Re[omSeed]];
Print["  HP   Re = ", N[Re[omN], 16]];
Print["  BHPT Im = ", Im[omSeed]];
Print["  HP   Im = ", N[Im[omN], 16]];

(* Save HP Schwarzschild QNM *)
Export["tests/qnm_hp_value.m",
  "omegaHP220 = " <> ToString[omN, InputForm] <> ";\n",
  "Text"];
Print["\nSaved to tests/qnm_hp_value.m"];

(* ========================================= *)
(* Kerr HP QNM via adiabatic continuation *)
(* ========================================= *)
Print["\n========================================"];
Print["  KERR HP QNM (Adiabatic Continuation)"];
Print["========================================\n"];

(* Kerr radial coefficients from BHPT (M=1) *)
bKerr[a_] := Sqrt[4 - 4 a^2];

alK[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I/bKerr[a] (2 w - a m)) i + 
  1 - s - 2 I w - 2 I/bKerr[a] (2 w - a m);
blK[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bKerr[a]) I w + 
  4 I/bKerr[a] (2 w - a m)) i + (16 + 4 bKerr[a] - a^2) w^2 - s - 1 - 
  2 a m w - Alm + (4 + bKerr[a]) I w + (8 w + 2 I)/bKerr[a] (2 w - a m);
gaK[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I/bKerr[a] (2 w - a m)) i - 
  8 w^2 - 4 I w s - 8 w/bKerr[a] (2 w - a m);

(* Kerr angular coefficients from BHPT (M=1) *)
k1Kerr[m_, s_] := Abs[m - s]/2;
k2Kerr[m_, s_] := Abs[m + s]/2;

alA[i_, w_, s_, m_, a_] := -2 (i + 1) (i + 2 k1Kerr[m, s] + 1);
blA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i (k1Kerr[m, s] + k2Kerr[m, s] + 1 - 2 a w) - 
  (2 a w (2 k1Kerr[m, s] + s + 1) - (k1Kerr[m, s] + k2Kerr[m, s])(k1Kerr[m, s] + k2Kerr[m, s] + 1)) - 
  (a^2 w^2 + s(s + 1) + Alm);
gaA[i_, w_, s_, m_, a_] := 2 a w (i + k1Kerr[m, s] + k2Kerr[m, s] + s);

(* Wallis CF for Kerr radial *)
cfTailKerrRad[startIdx_, w_, Alm_, s_, m_, a_, nMax_, wp_] := Module[
  {Am2, Am1, Bm2, Bm1, Ak, Bk, ak, bk, res, resOld, k},
  Am2 = SetPrecision[1, wp]; Bm2 = SetPrecision[0, wp];
  Am1 = SetPrecision[0, wp]; Bm1 = SetPrecision[1, wp];
  res = SetPrecision[0, wp]; resOld = SetPrecision[Indeterminate, wp];
  Do[
    ak = SetPrecision[-alK[k - 1, w, s, m, a] gaK[k, w, s, m, a], wp];
    bk = SetPrecision[blK[k, w, Alm, s, m, a], wp];
    Ak = SetPrecision[bk Am1 + ak Am2, wp];
    Bk = SetPrecision[bk Bm1 + ak Bm2, wp];
    If[Bk == 0, k++; Continue[]];
    res = SetPrecision[Ak / Bk, wp];
    If[res === resOld, Break[]];
    resOld = res;
    Am2 = Am1; Am1 = Ak;
    Bm2 = Bm1; Bm1 = Bk;
  , {k, startIdx, nMax}];
  res
];

(* Wallis CF for Kerr angular *)
cfTailKerrAng[startIdx_, w_, Alm_, s_, m_, a_, nMax_, wp_] := Module[
  {Am2, Am1, Bm2, Bm1, Ak, Bk, ak, bk, res, resOld, k},
  Am2 = SetPrecision[1, wp]; Bm2 = SetPrecision[0, wp];
  Am1 = SetPrecision[0, wp]; Bm1 = SetPrecision[1, wp];
  res = SetPrecision[0, wp]; resOld = SetPrecision[Indeterminate, wp];
  Do[
    ak = SetPrecision[-alA[k - 1, w, s, m, a] gaA[k, w, s, m, a], wp];
    bk = SetPrecision[blA[k, w, Alm, s, m, a], wp];
    Ak = SetPrecision[bk Am1 + ak Am2, wp];
    Bk = SetPrecision[bk Bm1 + ak Bm2, wp];
    If[Bk == 0, k++; Continue[]];
    res = SetPrecision[Ak / Bk, wp];
    If[res === resOld, Break[]];
    resOld = res;
    Am2 = Am1; Am1 = Ak;
    Bm2 = Bm1; Bm1 = Bk;
  , {k, startIdx, nMax}];
  res
];

(* Kerr Leaver conditions *)
leaverKerrRad[w_, Alm_, s_, m_, a_, nInv_, nMax_, wp_] := Module[{down, up},
  down = cfTailKerrRad[nInv + 1, w, Alm, s, m, a, nMax, wp];
  up = SetPrecision[0, wp];
  If[nInv >= 1,
    Do[
      up = SetPrecision[-alK[nInv - i, w, s, m, a] gaK[nInv - i + 1, w, s, m, a] / 
           (blK[nInv - i, w, Alm, s, m, a] + up), wp];
    , {i, 1, nInv}];
  ];
  SetPrecision[blK[nInv, w, Alm, s, m, a] + up + down, wp]
];

leaverKerrAng[w_, Alm_, s_, m_, a_, nInv_, nMax_, wp_] := Module[{down, up},
  down = cfTailKerrAng[nInv + 1, w, Alm, s, m, a, nMax, wp];
  up = SetPrecision[0, wp];
  If[nInv >= 1,
    Do[
      up = SetPrecision[-alA[nInv - i, w, s, m, a] gaA[nInv - i + 1, w, s, m, a] / 
           (blA[nInv - i, w, Alm, s, m, a] + up), wp];
    , {i, 1, nInv}];
  ];
  SetPrecision[blA[nInv, w, Alm, s, m, a] + up + down, wp]
];

(* Test Kerr CF at known BHPT values *)
Print["--- Testing Kerr conditions at BHPT seeds ---"];
omKMP = Quiet[QuasiNormalMode[-2, 2, 2, 0, 0.5]];
AlmKMP = Quiet[KerrAinit[-2, 2, 2, 0, 0.5]]; (* initial guess for Alm *)
Print["BHPT Kerr a=0.5: omega=", omKMP];
Print["  Initial Alm guess: ", AlmKMP];

(* Actually, for a proper test we need the converged Alm. Use SpheroidalEigenvalue *)
AlmKerr = SpheroidalEigenvalue[-2, 2, 0.5 omKMP] - (-2)(-2 + 1) + (-2)^2;
Print["  Alm from SpheroidalEigenvalue: ", AlmKerr];

(* The BHPT convention for Alm *)
(* From the code: βang involves -(a²ω² + s(s+1) + Alm) *)
(* So Alm = A_slm - a²ω² - s(s+1) ? No, Alm IS the separation constant in their convention *)
(* Let me find the right Alm by testing the angular CF *)
Print["\nSearching for Alm via angular CF..."];
aVal = 0.5;
Do[
  val = leaverKerrAng[omKMP, testAlm, -2, 2, aVal, 0, 300, MachinePrecision];
  Print["  Alm=", testAlm, ": |angCF|=", Abs[val]];
, {testAlm, {-4, -2, 0, 2, 4, 5, 5.5, 6}}];

(* Use the BHPT's own initial guess and refine *)
Ainit = KerrAinit[-2, 2, 2, 0, 0.5];
Print["\nKerrAinit: ", Ainit];

(* Newton on angular CF alone to find Alm *)
AlmTry = SetPrecision[Ainit, MachinePrecision];
Do[
  fA = leaverKerrAng[omKMP, AlmTry, -2, 2, aVal, 0, 300, MachinePrecision];
  h = 1*^-8;
  dfA = (leaverKerrAng[omKMP, AlmTry + h, -2, 2, aVal, 0, 300, MachinePrecision] - 
         leaverKerrAng[omKMP, AlmTry - h, -2, 2, aVal, 0, 300, MachinePrecision]) / (2 h);
  AlmTry = AlmTry - fA/dfA;
  Print["  angIter ", it, ": Alm=", AlmTry, " |f|=", Abs[fA]];
, {it, 1, 10}];

Print["Converged Alm (a=0.5): ", AlmTry];
Print["Radial CF at converged: |f_rad| = ", 
  Abs[leaverKerrRad[omKMP, AlmTry, -2, 2, 0.5, 0, 300, MachinePrecision]]];

(* Coupled Newton for HP Kerr QNM *)
Print["\n=== Coupled Newton for HP Kerr QNM ==="];

kerrNewtonStep2[om_, Alm_, s_, m_, a_, nInvR_, nInvA_, nMax_, wp_] := Module[
  {h, fR, fA, JRo, JRa, JAo, JAa, det, dom, dAlm},
  h = SetPrecision[10^(-wp/3), wp];
  
  fR = leaverKerrRad[om, Alm, s, m, a, nInvR, nMax, wp];
  fA = leaverKerrAng[om, Alm, s, m, a, nInvA, nMax, wp];
  
  JRo = (leaverKerrRad[om + h, Alm, s, m, a, nInvR, nMax, wp] - 
         leaverKerrRad[om - h, Alm, s, m, a, nInvR, nMax, wp]) / (2 h);
  JRa = (leaverKerrRad[om, Alm + h, s, m, a, nInvR, nMax, wp] - 
         leaverKerrRad[om, Alm - h, s, m, a, nInvR, nMax, wp]) / (2 h);
  JAo = (leaverKerrAng[om + h, Alm, s, m, a, nInvA, nMax, wp] - 
         leaverKerrAng[om - h, Alm, s, m, a, nInvA, nMax, wp]) / (2 h);
  JAa = (leaverKerrAng[om, Alm + h, s, m, a, nInvA, nMax, wp] - 
         leaverKerrAng[om, Alm - h, s, m, a, nInvA, nMax, wp]) / (2 h);
  
  det = JRo JAa - JRa JAo;
  dom = -(fR JAa - fA JRa) / det;
  dAlm = -(fA JRo - fR JAo) / det;
  
  {dom, dAlm, Abs[fR], Abs[fA]}
];

(* Adiabatic continuation from HP Schwarzschild *)
wp = 200;
nMax = 300;
s = -2; m = 2;
nInvR = 0; nInvA = 0;

(* Find Schwarzschild Alm from angular CF *)
Print["Finding Schwarzschild Alm..."];
(* For a=0, gamma_ang = 0, so angular CF is trivial *)
(* beta_ang[0] at a=0: k1=|2-(-2)|/2=2, k2=|2+(-2)|/2=0 *)
(* beta_ang[0] = 0 + 0 - (0 - 2*3) - (0 + 6 + Alm) = 6 - 6 - Alm = -Alm *)
(* So the angular CF at a=0 gives Alm = 0 for the n=0 angular mode *)
(* But the actual eigenvalue for s=-2, l=2 is different... *)
(* For a->0, cg->0, alpha_ang -> 0 and gamma_ang -> 0 *)
(* So at a=0: beta_ang[n] = n(n-1) + 2n(k1+k2+1) - (0 - (k1+k2)(k1+k2+1)) - (0 + s(s+1) + Alm) *)
(* = n^2 + n(2k1+2k2+1) + (k1+k2)(k1+k2+1) - s(s+1) - Alm *)
(* For s=-2, m=2: k1=2, k2=0 *)
(* = n^2 + n(5) + 2*3 - 6 - Alm = n^2 + 5n - Alm *)
(* For the l=2 eigenvalue: at n=0: Alm=0 would give beta_ang[0]=-Alm=0, trivially *)
(* But the series: a_n = 0 for n > l-max(|m|,|s|) in the spherical limit *)
(* The eigenvalue in the angular equation is Alm such that truncation occurs *)
(* For l=2, s=-2, m=2: the angular function has k1=2, k2=0, and the series truncates *)
(* At a=0, the condition is simply Alm = l(l+1) - s(s+1) = 6-6 = 0? No... *)
(* Actually Alm here IS the separation constant including s terms *)
(* Let me just test numerically at very small a *)

AlmSchwTest = SetPrecision[0, wp];
aSmall = SetPrecision[1/10000, wp];
(* Newton on angular only for small a *)
Do[
  fA = leaverKerrAng[omN, AlmSchwTest, s, m, aSmall, 0, nMax, wp];
  h = SetPrecision[10^(-wp/3), wp];
  dfA = (leaverKerrAng[omN, AlmSchwTest + h, s, m, aSmall, 0, nMax, wp] - 
         leaverKerrAng[omN, AlmSchwTest - h, s, m, aSmall, 0, nMax, wp]) / (2 h);
  AlmSchwTest = SetPrecision[AlmSchwTest - fA/dfA, wp];
  Print["  angIter ", it, ": Alm=", N[AlmSchwTest, 10], " |f|=", ScientificForm[Abs[fA], 3]];
  If[Abs[fA] < 10^(-150), Break[]];
, {it, 1, 15}];

Print["Schwarzschild Alm = ", N[AlmSchwTest, 20]];

(* Radial CF check *)
fRcheck = leaverKerrRad[omN, AlmSchwTest, s, m, aSmall, 0, nMax, wp];
Print["Radial CF at (omN, AlmSchw, a~0): |f| = ", ScientificForm[Abs[fRcheck], 3]];

(* Now adiabatic continuation from a~0 to target *)
Print["\n--- Adiabatic from a=0.0001 to a=0.7 ---"];
da = SetPrecision[1/100, wp];
aCurr = aSmall;
omCurr = SetPrecision[omN, wp];
AlmCurr = AlmSchwTest;

targetSpins = Table[SetPrecision[i/10, wp], {i, 1, 7}];
kerrResults = {};

Do[
  aNext = SetPrecision[aCurr + da, wp];
  omTry = omCurr;
  AlmTry = AlmCurr;
  
  converged = False;
  Do[
    {dom, dAlm, absR, absA} = kerrNewtonStep2[omTry, AlmTry, s, m, aNext, nInvR, nInvA, nMax, wp];
    omTry = SetPrecision[omTry + dom, wp];
    AlmTry = SetPrecision[AlmTry + dAlm, wp];
    If[Max[Abs[dom], Abs[dAlm]] < 10^(-150),
      converged = True; Break[];
    ];
  , {nIter, 1, 20}];
  
  aCurr = aNext;
  omCurr = omTry;
  AlmCurr = AlmTry;
  
  aNum = N[aCurr, 5];
  If[MemberQ[N[targetSpins, 5], aNum],
    omBHPT = Quiet[QuasiNormalMode[s, 2, m, 0, N[aNum]]];
    Print["a=", N[aCurr, 3], ":"];
    Print["  HP  omega = ", N[omCurr, 15]];
    Print["  BHPT omega= ", omBHPT];
    diffOm = Abs[N[omCurr, 20] - omBHPT];
    Print["  |diff|    = ", ScientificForm[diffOm, 3]];
    Print["  HP Alm    = ", N[AlmCurr, 10]];
    Print["  Prec[om]  = ", Precision[omCurr]];
    Print["  converged = ", converged];
    AppendTo[kerrResults, {N[aCurr], omCurr, AlmCurr}];
  ];
, {step, 1, 70}];

(* Save all HP Kerr QNMs *)
Print["\n--- Saving Kerr HP QNMs ---"];
Export["tests/kerr_hp_qnms.m",
  StringJoin[
    "(* High-precision Kerr QNMs: {a, omega, Alm} for s=-2, l=2, m=2, n=0 *)\n",
    "kerrHPQNMs = {\n",
    StringRiffle[
      Table[
        "  {" <> ToString[kerrResults[[i, 1]]] <> ",\n   " <> 
        ToString[kerrResults[[i, 2]], InputForm] <> ",\n   " <>
        ToString[kerrResults[[i, 3]], InputForm] <> "}",
      {i, Length[kerrResults]}],
      ",\n"],
    "\n};\n"
  ], "Text"];
Print["Saved ", Length[kerrResults], " HP Kerr QNMs"];

Print["\n=== Plan 2 M1 HP QNM v2 Complete ==="];
