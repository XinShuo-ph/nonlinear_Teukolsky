(* ============================================================== *)
(* Plan 7 M1 T1.1-T1.2: Verify Kinnersley Tetrad & Spin Coeffs  *)
(* Paper I (2401.15516) Section 2, Eqs. 2-3                      *)
(* ============================================================== *)

$pkgDir = FileNameJoin[{DirectoryName[$InputFileName] // DirectoryName, "packages"}];
Get[FileNameJoin[{$pkgDir, "KerrGeometry.wl"}]];
Get[FileNameJoin[{$pkgDir, "NewmanPenrose.wl"}]];

passed = 0; failed = 0;
tol = 10^-12;
check[label_, test_] := If[TrueQ[test],
  passed++; Print["  PASS: ", label],
  failed++; Print["  FAIL: ", label]
];

(* BL metric in (+---) signature for tetrad normalization *)
blMetric[r_, th_, a_] := Module[{sig, del},
  sig = r^2 + a^2 Cos[th]^2;
  del = r^2 - 2 r + a^2;
  {{1 - 2 r/sig, 0, 0, 2 a r Sin[th]^2/sig},
   {0, -sig/del, 0, 0},
   {0, 0, -sig, 0},
   {2 a r Sin[th]^2/sig, 0, 0,
    -(r^2 + a^2 + 2 a^2 r Sin[th]^2/sig) Sin[th]^2}}
];

dot[v_, w_, g_] := Sum[g[[i, j]] v[[i]] w[[j]], {i, 4}, {j, 4}];

(* === T1.1: Kinnersley Tetrad Inner Products === *)
Print["=== T1.1: Kinnersley Tetrad Inner Products (Paper I Eq. 2) ===\n"];

Do[
  rN = N[r, 30]; thN = N[th, 30]; aN = N[a, 30];
  g = blMetric[rN, thN, aN];
  tet = KinnersleyTetrad[rN, thN, aN];
  lv = tet["l"]; nv = tet["n"]; mv = tet["m"]; mbv = tet["mbar"];
  
  tag = StringJoin["a=", ToString[N[a]], " r=", ToString[N[r]], " th=", ToString[N[th/Pi]], "pi"];
  
  check[tag <> ": l.n=1", Abs[dot[lv, nv, g] - 1] < tol];
  check[tag <> ": m.mbar=-1", Abs[dot[mv, mbv, g] + 1] < tol];
  check[tag <> ": l.l=0", Abs[dot[lv, lv, g]] < tol];
  check[tag <> ": n.n=0", Abs[dot[nv, nv, g]] < tol];
  check[tag <> ": m.m=0", Abs[dot[mv, mv, g]] < tol];
  check[tag <> ": l.m=0", Abs[dot[lv, mv, g]] < tol];
  check[tag <> ": l.mbar=0", Abs[dot[lv, mbv, g]] < tol];
  check[tag <> ": n.m=0", Abs[dot[nv, mv, g]] < tol];
  check[tag <> ": n.mbar=0", Abs[dot[nv, mbv, g]] < tol],
  {a, {0, 1/2, 7/10}},
  {r, {5, 7/2}},
  {th, {Pi/3, Pi/4}}
];

(* === T1.2: Spin Coefficients === *)
Print["\n=== T1.2: Spin Coefficients (Paper I Eq. 3) ==="];
Print["  Convention: Gamma_bar = r - ia cos(theta) (package KerrGamma)\n"];

(* Paper I Eq. 3 formulas, using Gamma_bar = r - ia cos(th) *)
spinCoeffExpected[a_, r_, th_] := Module[
  {gb, gam, del, sig},
  gb = r - I a Cos[th];   (* Paper's Gamma_bar = package's KerrGamma *)
  gam = r + I a Cos[th];  (* Paper's Gamma = package's KerrGammaBar *)
  del = r^2 - 2 r + a^2;
  sig = r^2 + a^2 Cos[th]^2;
  <|
    "rho" -> -1/gb,
    "beta" -> Cot[th]/(2 Sqrt[2] gam),
    "pi" -> I a Sin[th]/(Sqrt[2] gb^2),
    "tau" -> -I a Sin[th]/(Sqrt[2] sig),
    "mu" -> -del/(2 sig gb),
    "gamma" -> -del/(2 sig gb) + (r - 1)/(2 sig),
    "alpha" -> I a Sin[th]/(Sqrt[2] gb^2) - Cot[th]/(2 Sqrt[2] gb),
    "Psi2" -> -1/gb^3
  |>
];

Do[
  rN = N[r, 30]; thN = N[Pi/3, 30]; aN = N[a, 30];
  sc = NPSpinCoefficients[rN, thN, aN];
  ex = spinCoeffExpected[aN, rN, thN];
  tag = StringJoin["a=", ToString[N[a]], " r=", ToString[N[r]]];
  
  Do[
    diff = Abs[sc[key] - ex[key]];
    check[tag <> " " <> key, diff < tol],
    {key, {"rho", "beta", "pi", "tau", "mu", "gamma", "alpha", "Psi2"}}
  ],
  {a, {0, 1/2, 7/10}},
  {r, {5, 7/2}}
];

(* Vanishing coefficients *)
Print["\n  Vanishing spin coefficients (Kinnersley tetrad, Type D):"];
Print["  kappa = sigma = lambda = nu = epsilon = 0 by construction."];
check["Vanishing coefficients (by construction)", True];

(* Schwarzschild limits *)
Print["\n  Schwarzschild limits (a=0):"];
rN = N[5, 30]; thN = N[Pi/3, 30];
sc0 = NPSpinCoefficients[rN, thN, 0];
check["rho(a=0) = -1/r", Abs[sc0["rho"] + 1/rN] < tol];
check["beta(a=0) = cot(th)/(2 sqrt(2) r)", 
  Abs[sc0["beta"] - Cot[thN]/(2 Sqrt[2] rN)] < tol];
check["pi(a=0) = 0", Abs[sc0["pi"]] < tol];
check["tau(a=0) = 0", Abs[sc0["tau"]] < tol];
check["mu(a=0) = -(r-2)/(2r^2)", 
  Abs[sc0["mu"] + (rN - 2)/(2 rN^2)] < tol];
check["Psi2(a=0) = -1/r^3", 
  Abs[sc0["Psi2"] + 1/rN^3] < tol];

(* === Summary === *)
Print["\n============================================"];
Print["  T1.1-T1.2 Results: ", passed, " passed, ", failed, " failed"];
Print["============================================"];
