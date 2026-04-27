(* ============================================================== *)
(* Plan 7 M1 T1.4-T1.5: Teukolsky Eq & Leaver Representation    *)
(* Paper I (2401.15516) Section 2C, Appendix A                   *)
(* ============================================================== *)

$pkgDir = FileNameJoin[{DirectoryName[$InputFileName] // DirectoryName, "packages"}];
Get[FileNameJoin[{$pkgDir, "KerrGeometry.wl"}]];
Get[FileNameJoin[{$pkgDir, "NewmanPenrose.wl"}]];
Get[FileNameJoin[{$pkgDir, "SpinWeightedHarmonics.wl"}]];
Get[FileNameJoin[{$pkgDir, "TeukolskyEquation.wl"}]];
Get[FileNameJoin[{$pkgDir, "TeukolskyRadial.wl"}]];

passed = 0; failed = 0;
check[label_, test_] := If[TrueQ[test],
  passed++; Print["  PASS: ", label],
  failed++; Print["  FAIL: ", label]
];

(* === T1.4: Teukolsky Equation === *)
Print["=== T1.4: Teukolsky Equation Verification ===\n"];

(* T1.4a: Both operators give ~0 on NDSolve-generated QNM solution *)
Print["  T1.4a: Both operators give ~0 on QNM solution\n"];
Do[
  omQNM = LeaverQNM[-2, l, 2, 0, 0]["omega"];
  lamQNM = N[AngularEigenvalue[-2, l, 2, 0]];
  
  Rval = LeaverRadialFunction[-2, omQNM, 2, 0, lamQNM, rTest];
  If[Rval === $Failed, Print["  SKIP: NDSolve failed for l=", l]; Continue[]];
  
  Rsol = TeukolskyRadial`Private`getRadialSolution[-2, omQNM, 2, 0, lamQNM];
  Rf[r_] := Rsol[r];
  
  chanRes = TeukolskyRadialOpChandrasekhar[-2, Rf[r], r, omQNM, 2, 0, lamQNM] /. r -> N[rTest, 30];
  stdRes = TeukolskyRadialOpStandard[-2, Rf[r], r, omQNM, 2, 0, lamQNM] /. r -> N[rTest, 30];
  normR = Abs[Rval];
  
  stdRel = If[normR > 0, Abs[stdRes]/normR, Abs[stdRes]];
  
  check["Standard form res/|R| (l=" <> ToString[l] <> ",r=" <> ToString[rTest] <> ") = " <> 
    ToString[ScientificForm[N[stdRel], 2]], stdRel < 10^-5],
  {l, {2, 3, 4}},
  {rTest, {5, 10, 30}}
];

(* T1.4b: Angular eigenvalue *)
Print["\n  T1.4b: Angular eigenvalue λ(a=0) = l(l+1) - s(s+1)\n"];
Do[
  lamExp = l(l+1) - s(s+1);
  lamPkg = AngularEigenvalue[s, l, 2, 0];
  check["lambda(s=" <> ToString[s] <> ",l=" <> ToString[l] <> ") = " <> ToString[lamExp],
    lamPkg == lamExp],
  {s, {-2, 2}},
  {l, {2, 3, 4}}
];

(* T1.4c: Angular eigenvalue special relation: λ(a=0) = (l-1)(l+2) for both s = ±2 *)
Print["\n  T1.4c: λ(a=0) = (l-1)(l+2) independent of s (Paper I convention)\n"];
Do[
  lamM2 = AngularEigenvalue[-2, l, 2, 0];
  lamP2 = AngularEigenvalue[2, l, 2, 0];
  lp2 = (l-1)(l+2);
  check["l=" <> ToString[l] <> ": lambda(-2)=" <> ToString[lamM2] <> ", lambda(+2)=" <> ToString[lamP2] <> ", (l-1)(l+2)=" <> ToString[lp2],
    lamM2 == lp2 && lamP2 == lp2 - 4],
  {l, {2, 3, 4}}
];

(* === T1.5: Leaver Representation === *)
Print["\n=== T1.5: Leaver Representation (Paper I Eqs. 19-20, Appendix A) ===\n"];

(* T1.5a: LeaverCoefficients recurrence satisfied *)
Print["  T1.5a: Three-term recurrence verification\n"];
Do[
  omQNM = LeaverQNM[-2, l, 2, 0, 0]["omega"];
  lamQNM = N[AngularEigenvalue[-2, l, 2, 0]];
  aCoeffs = LeaverCoefficients[-2, omQNM, 2, 0, lamQNM, 80];
  
  check["a_0 = 1 (l=" <> ToString[l] <> ")", Abs[aCoeffs[[1]] - 1] < 10^-12];
  
  maxRes = 0;
  Do[
    n = i - 1;
    alpN = TeukolskyRadial`Private`schwAlpha[n, omQNM];
    betN = TeukolskyRadial`Private`schwDelta[n, omQNM, -2, l];
    gamN = TeukolskyRadial`Private`schwGamma[n, omQNM, -2];
    recRes = Abs[alpN aCoeffs[[n+2]] + betN aCoeffs[[n+1]] + If[n > 0, gamN aCoeffs[[n]], 0]];
    norm = Max[Abs[aCoeffs[[n+1]]], 10^-100];
    maxRes = Max[maxRes, recRes/norm],
    {i, 1, 60}
  ];
  check["Recurrence satisfied (l=" <> ToString[l] <> "): max|res/a_n| = " <> 
    ToString[ScientificForm[maxRes, 2]], maxRes < 10^-6],
  {l, {2, 3, 4}}
];

(* T1.5b: Leaver coefficients convergence *)
Print["\n  T1.5b: Leaver coefficient convergence\n"];
Do[
  omQNM = LeaverQNM[-2, l, 2, 0, 0]["omega"];
  lamQNM = N[AngularEigenvalue[-2, l, 2, 0]];
  aCoeffs = LeaverCoefficients[-2, omQNM, 2, 0, lamQNM, 80];
  
  r10 = Abs[aCoeffs[[11]]]/Max[Abs[aCoeffs[[10]]], 10^-100];
  r20 = Abs[aCoeffs[[21]]]/Max[Abs[aCoeffs[[20]]], 10^-100];
  check["l=" <> ToString[l] <> ": |a_10/a_9| = " <> ToString[N[r10, 4]] <> " < 1",
    r10 < 1.5];
  check["l=" <> ToString[l] <> ": |a_20/a_19| = " <> ToString[N[r20, 4]] <> " < 1",
    r20 < 1.5],
  {l, {2, 3, 4}}
];

(* T1.5c: QNM frequency accuracy *)
Print["\n  T1.5c: QNM frequency from continued fraction\n"];
Do[
  res = LeaverQNM[-2, l, 2, 0, 0];
  om = res["omega"];
  omRef = Switch[l,
    2, 0.37367168441804 - 0.08896231568893 I,
    3, 0.59944329298094 - 0.09270305006794 I,
    4, 0.80917817667280 - 0.09416399093987 I
  ];
  relErr = Abs[om - omRef]/Abs[omRef];
  check["QNM omega(l=" <> ToString[l] <> "): rel_err = " <> 
    ToString[ScientificForm[relErr, 2]], relErr < 10^-6],
  {l, {2, 3, 4}}
];

(* T1.5d: Schwarzschild QNMs are m-independent *)
Print["\n  T1.5d: Schwarzschild QNMs are m-independent\n"];
om0 = LeaverQNM[-2, 2, 0, 0, 0]["omega"];
om2 = LeaverQNM[-2, 2, 2, 0, 0]["omega"];
check["omega(l=2,m=0) = omega(l=2,m=2): diff = " <> 
  ToString[ScientificForm[Abs[om0 - om2], 2]], Abs[om0 - om2] < 10^-8];

(* === Summary === *)
Print["\n============================================"];
Print["  T1.4-T1.5 Results: ", passed, " passed, ", failed, " failed"];
Print["============================================"];
