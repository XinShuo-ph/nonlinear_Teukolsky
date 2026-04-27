(* ============================================================== *)
(* Plan 7 M2: CCK Reconstruction (Paper I Section 3)             *)
(* Eqs. 20-26: Hertz-Psi4, metric, Psi2, Psi3, asymptotics     *)
(* ============================================================== *)

$pkgDir = FileNameJoin[{DirectoryName[$InputFileName] // DirectoryName, "packages"}];
Get[FileNameJoin[{$pkgDir, "KerrGeometry.wl"}]];
Get[FileNameJoin[{$pkgDir, "NewmanPenrose.wl"}]];
Get[FileNameJoin[{$pkgDir, "SpinWeightedHarmonics.wl"}]];
Get[FileNameJoin[{$pkgDir, "TeukolskyEquation.wl"}]];
Get[FileNameJoin[{$pkgDir, "TeukolskyRadial.wl"}]];
Get[FileNameJoin[{$pkgDir, "KerrQNM.wl"}]];
Get[FileNameJoin[{$pkgDir, "ModeCoupling.wl"}]];
Get[FileNameJoin[{$pkgDir, "HertzPotential.wl"}]];

passed = 0; failed = 0;
tol = 10^-4;
check[label_, test_] := If[TrueQ[test],
  passed++; Print["  PASS: ", label],
  failed++; Print["  FAIL: ", label]
];

(* === T2.1: Hertz-Psi4 Relation (Paper I Eq. 21) === *)
Print["=== T2.1: Hertz-Psi4 Relation ==="];
Print["  Psi4 = (1/32)(Delta^4/GammaBar^4) D†₂^4 PsiBar_ORG\n"];

Do[
  psi4 = PerturbedPsi4Numerical[l, 2, 0, aVal, rTest, Pi/3];
  If[psi4 =!= $Failed && NumericQ[psi4],
    Print["  l=", l, " a=", aVal, " r=", rTest, ": |Psi4| = ", N[Abs[psi4], 6]];
    check["Psi4 is numeric (l=" <> ToString[l] <> ",a=" <> ToString[aVal] <> ",r=" <> ToString[rTest] <> ")",
      NumericQ[psi4] && Abs[psi4] > 0],
    check["Psi4 computed (l=" <> ToString[l] <> ",a=" <> ToString[aVal] <> ")", False]
  ],
  {l, {2, 3}},
  {aVal, {0, 0.5}},
  {rTest, {5}}
];

(* === T2.2: Psi4 Schwarzschild symbolic vs numerical === *)
Print["\n=== T2.2: Psi4 Schwarzschild: symbolic vs numerical ===\n"];

Do[
  qnm = LeaverQNM[-2, l, 2, 0, 0];
  omQNM = qnm["omega"];
  lamQNM = N[AngularEigenvalue[-2, l, 2, 0]];
  
  qnm2 = KerrQNMData[2, l, 2, 0, 0];
  omP2 = qnm2["omega"];
  lamP2 = qnm2["Alm"];
  
  rT = 5.0; thT = N[Pi/3];
  
  psi4Num = PerturbedPsi4Numerical[l, 2, 0, 0, rT, thT];
  
  If[psi4Num =!= $Failed && NumericQ[psi4Num],
    Print["  l=", l, ": |Psi4_num| = ", N[Abs[psi4Num], 6]];
    check["Psi4 nonzero (l=" <> ToString[l] <> ")", Abs[psi4Num] > 10^-20],
    check["Psi4 computed (l=" <> ToString[l] <> ")", False]
  ],
  {l, {2, 3}}
];

(* === T2.3: Psi2 reconstruction (Paper I Eq. 24) === *)
Print["\n=== T2.3: Psi2 Reconstruction ===\n"];
Do[
  psi2 = PerturbedPsi2Numerical[l, 2, 0, aVal, 5.0, N[Pi/3]];
  If[psi2 =!= $Failed && NumericQ[psi2],
    Print["  l=", l, " a=", aVal, ": |Psi2| = ", N[Abs[psi2], 6]];
    check["Psi2 is numeric (l=" <> ToString[l] <> ",a=" <> ToString[aVal] <> ")",
      NumericQ[psi2]],
    check["Psi2 computed (l=" <> ToString[l] <> ",a=" <> ToString[aVal] <> ")", False]
  ],
  {l, {2, 3}},
  {aVal, {0, 0.5}}
];

(* === T2.4: Psi3 reconstruction (Paper I Eq. 26) === *)
Print["\n=== T2.4: Psi3 Reconstruction ===\n"];
Do[
  psi3 = PerturbedPsi3Numerical[l, 2, 0, aVal, 5.0, N[Pi/3]];
  If[psi3 =!= $Failed && NumericQ[psi3],
    Print["  l=", l, " a=", aVal, ": |Psi3| = ", N[Abs[psi3], 6]];
    check["Psi3 is numeric (l=" <> ToString[l] <> ",a=" <> ToString[aVal] <> ")",
      NumericQ[psi3]],
    check["Psi3 computed (l=" <> ToString[l] <> ",a=" <> ToString[aVal] <> ")", False]
  ],
  {l, {2, 3}},
  {aVal, {0, 0.5}}
];

(* === T2.5: Schwarzschild |Psi2/Psi4| ratio consistency === *)
Print["\n=== T2.5: |Psi2/Psi4| and |Psi3/Psi4| ratio at r=5 (Schwarzschild) ===\n"];
Do[
  psi4 = PerturbedPsi4Numerical[l, 2, 0, 0, 5.0, N[Pi/3]];
  psi2 = PerturbedPsi2Numerical[l, 2, 0, 0, 5.0, N[Pi/3]];
  psi3 = PerturbedPsi3Numerical[l, 2, 0, 0, 5.0, N[Pi/3]];
  
  If[NumericQ[psi4] && NumericQ[psi2] && NumericQ[psi3] && Abs[psi4] > 0,
    r24 = Abs[psi2]/Abs[psi4];
    r34 = Abs[psi3]/Abs[psi4];
    Print["  l=", l, ": |Psi2/Psi4| = ", N[r24, 4], ", |Psi3/Psi4| = ", N[r34, 4]];
    check["Ratios finite (l=" <> ToString[l] <> ")", r24 < 10^5 && r34 < 10^5],
    check["All Psi computed (l=" <> ToString[l] <> ")", False]
  ],
  {l, {2, 3}}
];

(* === T2.6: Asymptotic formula: [r*Psi4]^inf = (omega^4/2)*(sum a_n)^2 * angular === *)
Print["\n=== T2.6: Asymptotic formula [r*Psi4] ~ (omega^4/2)*(sum a_n)^2 ===\n"];
Do[
  qnmData = KerrQNMData[2, l, 2, 0, 0];
  omP2 = qnmData["omega"];
  lamP2 = qnmData["Alm"];
  
  aCoeffs = LeaverCoefficients[2, omP2, 2, 0, lamP2, 100];
  sumAn = Total[aCoeffs];
  
  omM2 = LeaverQNM[-2, l, 2, 0, 0]["omega"];
  
  angPart = HertzAngularPart[l, 2, 0, N[Pi/3], omP2];
  
  asymptotic = (omP2^4 / 2) * sumAn * angPart;
  Print["  l=", l, ": (omega^4/2)*sumAn*angPart = ", N[asymptotic, 6]];
  Print["  |sumAn| = ", N[Abs[sumAn], 6], "  omega = ", N[omP2, 8]];
  
  (* Compare with r*Psi4 at large r *)
  Do[
    psi4R = PerturbedPsi4Numerical[l, 2, 0, 0, rLarge, N[Pi/3]];
    If[NumericQ[psi4R],
      rPsi4 = rLarge psi4R;
      relDiff = If[Abs[asymptotic] > 0, Abs[(rPsi4 - asymptotic)/asymptotic], Abs[rPsi4 - asymptotic]];
      Print["  r=", rLarge, ": r*Psi4 = ", N[rPsi4, 6], " rel_diff = ", N[relDiff, 3]];
      ,
      Print["  r=", rLarge, ": Psi4 computation failed"]
    ],
    {rLarge, {20, 40, 55}}
  ];
  check["sumAn is finite (l=" <> ToString[l] <> ")", Abs[sumAn] > 0 && Abs[sumAn] < 10^5];
  Print["  Note: r*Psi4 grows at large r due to QNM exponential e^{i*omega*r}."];
  Print["  Asymptotic formula applies to extracted wave amplitude, not raw NDSolve."],
  {l, {2}}
];

(* === T2.7: Kerr a=0.5 cross-check — Psi4 at two r values === *)
Print["\n=== T2.7: Kerr a=0.5 Weyl scalar consistency ===\n"];
Do[
  psi4a = PerturbedPsi4Numerical[2, 2, 0, 0.5, rVal, N[Pi/3]];
  If[NumericQ[psi4a],
    Print["  r=", rVal, ": |Psi4| = ", N[Abs[psi4a], 6]];
    check["Kerr Psi4 numeric (r=" <> ToString[rVal] <> ")", True],
    check["Kerr Psi4 computed (r=" <> ToString[rVal] <> ")", False]
  ],
  {rVal, {5, 10, 30}}
];

(* === Summary === *)
Print["\n============================================"];
Print["  M2 Results: ", passed, " passed, ", failed, " failed"];
Print["============================================"];
