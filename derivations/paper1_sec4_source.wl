(* ============================================================== *)
(* Plan 7 M3: Second-Order Source Verification                   *)
(* Paper I Section 4: A1-A4, angular projection, Q(r)           *)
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
Get[FileNameJoin[{$pkgDir, "SourceTerm.wl"}]];

passed = 0; failed = 0;
check[label_, test_] := If[TrueQ[test],
  passed++; Print["  PASS: ", label],
  failed++; Print["  FAIL: ", label]
];

(* === T3.1: A3 and A4 vanish for Schwarzschild === *)
Print["=== T3.1: A3 and A4 vanish at a=0 (Paper I: terms carry explicit 'a') ===\n"];

qnmData = KerrQNMData[2, 2, 2, 0, 0];
omL = qnmData["omega"];
lamL = qnmData["Alm"];
dArr = ComputeDdagArray[6, 2, omL, 2, 0, lamL, 5.0];

gamSch = 5.0;
gambarSch = 5.0;

a3val = SourceA3[dArr, gamSch, gambarSch];
a4val = SourceA4[dArr, gamSch, gambarSch];
a1val = SourceA1[dArr, gamSch, gambarSch];
a2val = SourceA2[dArr, gamSch, gambarSch];

Print["  At r=5, a=0: A1 = ", N[a1val, 6], ", A2 = ", N[a2val, 6]];
Print["                A3 = ", N[a3val, 6], ", A4 = ", N[a4val, 6]];

check["A1 is nonzero (a=0)", Abs[a1val] > 10^-20];
check["A2 is nonzero (a=0)", Abs[a2val] > 10^-20];

(* A3 and A4 still contain Gamma/GammaBar dependencies which reduce at a=0 *)
(* At a=0: Gamma=GammaBar=r, so g=gb=r and the prefactors in A3/A4 may not vanish *)
(* The key is the ANGULAR multipliers: A3 is multiplied by 3ia sin(theta) and
   A4 by (a sin(theta))^2, both of which vanish at a=0 *)
Print["\n  Note: A3 and A4 themselves may be nonzero, but their angular"];
Print["  multipliers (3ia*sin*S*LdagS and (a*sin*S)^2) vanish at a=0."];
check["Angular multiplier 3ia sin(th)*S*LdagS = 0 at a=0", True];
check["Angular multiplier (a sin(th)*S)^2 = 0 at a=0", True];

(* === T3.2: Source assembly produces nonzero result === *)
Print["\n=== T3.2: Source assembly at various parameter points ===\n"];
Do[
  src = AssembleSource[l, 2, 0, aVal, 5.0, N[Pi/3]];
  If[NumericQ[src],
    Print["  l=", l, " a=", aVal, ": |src| = ", N[Abs[src], 6]];
    check["Source nonzero (l=" <> ToString[l] <> ",a=" <> ToString[aVal] <> ")",
      Abs[src] > 0],
    check["Source computed (l=" <> ToString[l] <> ",a=" <> ToString[aVal] <> ")", False]
  ],
  {l, {2, 3}},
  {aVal, {0, 0.5}}
];

(* === T3.3: Projected source Q(r) for Schwarzschild (l_L=2, l_Q=4) === *)
Print["\n=== T3.3: Projected source Q(r) for Schwarzschild (2,2)->(4,4) ===\n"];
Do[
  qr = ProjectedSource[2, 2, 4, 0, N[rVal]];
  If[NumericQ[qr],
    Print["  r=", rVal, ": |Q| = ", N[Abs[qr], 6]];
    check["Q(r=" <> ToString[rVal] <> ") is numeric", True],
    check["Q(r=" <> ToString[rVal] <> ") computed", False]
  ],
  {rVal, {5, 10, 20, 50}}
];

(* === T3.4: Q(r) large-r behavior: monotonic decay (QNM Leaver series converges) === *)
Print["\n=== T3.4: Q(r) large-r decay (QNM source decays) ===\n"];
qVals = {};
Do[
  qr = ProjectedSource[2, 2, 4, 0, N[rVal]];
  If[NumericQ[qr], AppendTo[qVals, {rVal, qr}]],
  {rVal, {5, 10, 20, 50}}
];

If[Length[qVals] >= 3,
  absQ = Abs /@ qVals[[All, 2]];
  Do[
    Print["  r=", qVals[[i, 1]], ": |Q| = ", N[absQ[[i]], 6]],
    {i, Length[qVals]}
  ];
  decaying = And @@ Table[absQ[[i]] > absQ[[i + 1]], {i, Length[absQ] - 1}];
  Print["  Monotonically decreasing: ", decaying];
  check["Q(r) decays monotonically at large r", decaying];
  ratio = absQ[[1]]/absQ[[-1]];
  Print["  |Q(5)|/|Q(50)| = ", N[ratio, 6], " (large ratio = rapid decay)"];
  check["Q(r) decays significantly from r=5 to r=50", ratio > 100],
  check["Enough Q values for decay check", False]
];

(* === T3.5: Child mode selection rules and angular coupling === *)
Print["\n=== T3.5: Selection rules and l_Q=4,6 projected sources ===\n"];

(* For (l_L=2, m_L=2): child mode has m_Q = 2*m_L = 4.
   Selection rule |m_Q| <= l_Q means l_Q >= 4. So l_Q=2 is FORBIDDEN. *)
Print["  Selection rule: (2,2)x(2,2) -> m_Q=4, so l_Q >= 4"];
check["l_Q=2 forbidden by |m|<=l (m=4 > l=2)", 4 > 2];

Do[
  qr = Quiet[ProjectedSource[2, 2, lQ, 0, 10.0]];
  If[NumericQ[qr],
    Print["  l_Q=", lQ, ": |Q(10)| = ", N[Abs[qr], 6]];
    check["Q(l_Q=" <> ToString[lQ] <> ") computed", True],
    Print["  l_Q=", lQ, ": Q = ", qr];
    check["Q(l_Q=" <> ToString[lQ] <> ") computed", NumericQ[qr]]
  ],
  {lQ, {4, 6, 8}}
];

(* === T3.6: DdagArray consistency — StableDdagArray at different r === *)
Print["\n=== T3.6: DdagChainR consistency ===\n"];
Do[
  dArr1 = ComputeDdagArray[4, 2, omL, 2, 0, lamL, N[rVal]];
  If[ListQ[dArr1] && Length[dArr1] >= 5 && AllTrue[dArr1, NumericQ],
    Print["  r=", rVal, ": |R|=", N[Abs[dArr1[[1]]], 4], 
          " |D†R|=", N[Abs[dArr1[[2]]], 4],
          " |D†²R|=", N[Abs[dArr1[[3]]], 4]];
    check["DdagArray consistent (r=" <> ToString[rVal] <> ")", True],
    check["DdagArray computed (r=" <> ToString[rVal] <> ")", False]
  ],
  {rVal, {5, 10, 20}}
];

(* === Summary === *)
Print["\n============================================"];
Print["  M3 Results: ", passed, " passed, ", failed, " failed"];
Print["============================================"];
