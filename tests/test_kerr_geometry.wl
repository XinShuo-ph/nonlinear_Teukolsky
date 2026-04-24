(* test_kerr_geometry.wl — Tests for KerrGeometry package *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];

Module[{passed = 0, failed = 0, total = 0, test},

  test[name_, condition_] := (
    total++;
    If[TrueQ[condition],
      passed++,
      failed++; Print["FAIL: ", name]
    ]
  );

  Print["=== KerrGeometry Tests ==="];

  (* T1: Delta vanishes at horizons *)
  test["Delta(r+) = 0",
    KerrDelta[KerrRplus[0.5], 0.5] // Chop // (# === 0 &)];
  test["Delta(r-) = 0",
    KerrDelta[KerrRminus[0.5], 0.5] // Chop // (# === 0 &)];

  (* T2: Sigma is always positive *)
  test["Sigma > 0",
    AllTrue[
      Flatten[Table[KerrSigma[r, th, 0.7], {r, {1.5, 3, 10}}, {th, {0.1, Pi/4, Pi/2}}]],
      (# > 0 &)
    ]];

  (* T3: Gamma * GammaBar = Sigma *)
  test["Gamma*GammaBar = Sigma",
    Module[{r0 = 3.5, th0 = Pi/3, a0 = 0.6},
      Abs[KerrGamma[r0, th0, a0] * KerrGammaBar[r0, th0, a0] - KerrSigma[r0, th0, a0]] < 10^-14
    ]];

  (* T4: Schwarzschild limit *)
  test["Schwarzschild: Delta = r(r-2)",
    Simplify[KerrDelta[r, 0] - r(r - 2)] === 0];
  test["Schwarzschild: Sigma = r^2",
    Simplify[KerrSigma[r, theta, 0] - r^2] === 0];
  test["Schwarzschild: Gamma = r",
    Simplify[KerrGamma[r, theta, 0] - r] === 0];
  test["Schwarzschild: r+ = 2",
    KerrRplus[0] === 2];
  test["Schwarzschild: r- = 0",
    KerrRminus[0] === 0];

  (* T5: Metric signature *)
  test["Metric signature (+,-,-,-)",
    Module[{g, eigenvals},
      g = BoyerLindquistMetric[5.0, Pi/4, 0.3];
      eigenvals = Sort[Eigenvalues[N[g]]];
      eigenvals[[1]] < 0 && eigenvals[[2]] < 0 && eigenvals[[3]] < 0 && eigenvals[[4]] > 0
    ]];

  (* T6: Metric determinant = -Sigma^2 sin^2 theta *)
  test["det(g) = -Sigma^2 sin^2 theta",
    Module[{r0 = 4.0, th0 = Pi/3, a0 = 0.5, g, detg, expected},
      g = BoyerLindquistMetric[r0, th0, a0];
      detg = Det[N[g]];
      expected = -KerrSigma[r0, th0, a0]^2 Sin[th0]^2;
      Abs[detg - expected]/Abs[expected] < 10^-12
    ]];

  (* T7: K and P definitions *)
  test["K(r,omega,m,a) basic",
    KerrK[3, 0.5, 2, 0.4] === (9 + 0.16)*0.5 - 0.4*2];

  (* T8: Horizons for extremal spin *)
  test["Extremal: r+ = r- = 1",
    KerrRplus[1] === 1 && KerrRminus[1] === 1];

  Print[passed, "/", total, " tests passed"];
  If[failed > 0, Exit[1]];
];
