(* Test: SourceTerm package — A1-A4 coefficients and angular coupling *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "packages"}]];
Needs["KerrGeometry`"];
Needs["SpinWeightedHarmonics`"];
Needs["SourceTerm`"];

passed = 0; failed = 0; total = 0;
testResult[name_, cond_] := (total++; If[cond, passed++; Print["  PASS: ", name], failed++; Print["  FAIL: ", name]]);

(* === T1: SourceA1 returns numeric for Schwarzschild input === *)
Print["=== Test 1: SourceA1 Schwarzschild ==="];
Module[{d, r = 5, a1},
  d = {1.0, 0.5, -0.3, 0.1, -0.05, 0.02};
  a1 = SourceA1[d, r, r];
  testResult["SourceA1 is numeric", NumericQ[a1]];
  testResult["SourceA1 is finite", Abs[a1] < 10^10];
  Print["  A1(r=5) = ", N[a1, 8]];
];

(* === T2: SourceA2 requires 7 derivatives === *)
Print["\n=== Test 2: SourceA2 Schwarzschild ==="];
Module[{d, r = 5, a2},
  d = {1.0, 0.5, -0.3, 0.1, -0.05, 0.02, -0.01};
  a2 = SourceA2[d, r, r];
  testResult["SourceA2 is numeric", NumericQ[a2]];
  testResult["SourceA2 is finite", Abs[a2] < 10^10];
  Print["  A2(r=5) = ", N[a2, 8]];
];

(* === T3: A3/A4 are nonzero for gam=gambar=r (they vanish via angular factors a*sinθ, not radially) === *)
Print["\n=== Test 3: A3/A4 are numeric for Schwarzschild ==="];
Module[{d7, d6, r = 5, a3, a4},
  d7 = Table[RandomReal[{-1, 1}], 7];
  d6 = d7[[1 ;; 6]];
  a3 = SourceA3[d7, r, r];
  a4 = SourceA4[d6, r, r];
  testResult["A3(gam=gambar) is numeric", NumericQ[a3]];
  testResult["A4(gam=gambar) is numeric", NumericQ[a4]];
  Print["  A3 = ", a3, "  A4 = ", a4];
  Print["  (A3/A4 vanish in full source via angular factors ∝ a·sinθ, not radially)"];
];

(* === T4: A3/A4 nonzero for Kerr (gam ≠ gambar) === *)
Print["\n=== Test 4: A3/A4 nonzero for Kerr ==="];
Module[{d7, d6, r = 5, theta = Pi/3, a = 0.5, gam, gambar, a3, a4},
  d7 = Table[RandomReal[{-1, 1}], 7];
  d6 = d7[[1 ;; 6]];
  gam = KerrGamma[r, theta, a];
  gambar = KerrGammaBar[r, theta, a];
  a3 = SourceA3[d7, gam, gambar];
  a4 = SourceA4[d6, gam, gambar];
  testResult["A3 nonzero for Kerr", Abs[a3] > 10^(-10)];
  testResult["A4 nonzero for Kerr", Abs[a4] > 10^(-10)];
  Print["  A3(Kerr) = ", N[a3, 6], "  A4(Kerr) = ", N[a4, 6]];
];

(* === T5: Angular coupling for (2,2)->(4,4) === *)
Print["\n=== Test 5: Angular coupling (2,2)->(4,4) ==="];
Module[{cpl},
  cpl = AngularCoupling[2, 2, 4, 40];
  testResult["cg1 is numeric", NumericQ[cpl["cg1"]]];
  testResult["cg2 is numeric", NumericQ[cpl["cg2"]]];
  testResult["cg1 ~ 1.42 (expected)", Abs[N[cpl["cg1"]] - 1.42] < 0.05];
  testResult["cg2 ~ 1.07 (expected)", Abs[N[cpl["cg2"]] - 1.07] < 0.05];
  Print["  cg1 = ", N[cpl["cg1"], 10]];
  Print["  cg2 = ", N[cpl["cg2"], 10]];
];

(* === T6: SourceA1 at complex r (contour point) === *)
Print["\n=== Test 6: SourceA1 at complex r ==="];
Module[{d, rC = 3 - 5 I, a1},
  d = {1.0 + 0.5 I, 0.5 - 0.3 I, -0.3 + 0.1 I, 0.1, -0.05, 0.02};
  a1 = SourceA1[d, rC, rC];
  testResult["A1(3-5i) is numeric", NumericQ[a1]];
  testResult["A1(3-5i) is finite", Abs[a1] < 10^10];
  Print["  A1(3-5i) = ", N[a1, 8]];
];

(* === Summary === *)
Print["\n============================="];
Print["Tests: ", total, " total, ", passed, " passed, ", failed, " failed"];
If[failed > 0, Print["*** SOME TESTS FAILED ***"], Print["All tests passed!"]];
