(* test_newman_penrose.wl — Tests for NewmanPenrose package *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "NewmanPenrose.wl"}]];

Module[{passed = 0, failed = 0, total = 0, test, tol = 10^-12},

  test[name_, condition_] := (
    total++;
    If[TrueQ[condition],
      passed++,
      failed++; Print["FAIL: ", name]
    ]
  );

  Print["=== NewmanPenrose Tests ==="];

  (* === Tetrad Tests === *)
  Module[{r0 = 4.0, th0 = N[Pi/3], a0 = 0.5, l, n, m, mbar, g},
    l = KinnersleyL[r0, th0, a0];
    n = KinnersleyN[r0, th0, a0];
    m = KinnersleyM[r0, th0, a0];
    mbar = Conjugate[m] /. {Conjugate[Cos[x_]] :> Cos[x], Conjugate[Sin[x_]] :> Sin[x], 
      Conjugate[Csc[x_]] :> Csc[x]};
    g = BoyerLindquistMetric[r0, th0, a0] // N;

    (* l·n = g_μν l^μ n^ν = 1 *)
    test["l.n = 1", Abs[Sum[g[[i, j]] l[[i]] n[[j]], {i, 4}, {j, 4}] - 1] < tol];
    
    (* m·m̄ = -1 *)
    test["m.mbar = -1", Abs[Sum[g[[i, j]] m[[i]] mbar[[j]], {i, 4}, {j, 4}] + 1] < tol];
    
    (* l·l = 0 *)
    test["l.l = 0", Abs[Sum[g[[i, j]] l[[i]] l[[j]], {i, 4}, {j, 4}]] < tol];
    
    (* n·n = 0 *)
    test["n.n = 0", Abs[Sum[g[[i, j]] n[[i]] n[[j]], {i, 4}, {j, 4}]] < tol];
    
    (* l·m = 0 *)
    test["l.m = 0", Abs[Sum[g[[i, j]] l[[i]] m[[j]], {i, 4}, {j, 4}]] < tol];
    
    (* n·m = 0 *)
    test["n.m = 0", Abs[Sum[g[[i, j]] n[[i]] m[[j]], {i, 4}, {j, 4}]] < tol];
  ];

  (* === Spin Coefficient Tests === *)
  Module[{r0 = 5.0, th0 = N[Pi/4], a0 = 0.6},
    (* ρ = -1/Γ̄ *)
    test["rho = -1/GammaBar",
      Abs[NPRho[r0, th0, a0] + 1/KerrGammaBar[r0, th0, a0]] < tol];

    (* Schwarzschild limits *)
    test["Schw: rho -> -1/r",
      Abs[NPRho[r0, th0, 0] + 1/r0] < tol];
    test["Schw: pi -> 0",
      Abs[NPPi[r0, th0, 0]] < tol];
    test["Schw: tau -> 0",
      Abs[NPTau[r0, th0, 0]] < tol];
    test["Schw: Psi2 -> -1/r^3",
      Abs[NPPsi2[r0, th0, 0] + 1/r0^3] < tol];
  ];

  (* === Chandrasekhar Operator Commutation Tests === *)
  (* Test numerically at specific r values to avoid symbolic simplification issues *)
  Module[{omega0 = 1/2, m0 = 2, a0 = 2/5, testf, rTest = {3, 5, 7}},
    
    (* [C2]: Delta * D_{n+1}^dagger f = D_n^dagger (Delta * f) *)
    testf = r^3 + 2 r^2 - 5 r + 1;
    Do[
      Module[{delta, lhsExpr, rhsExpr, maxDiff},
        delta = KerrDelta[r, a0];
        lhsExpr = delta * ChanDnDagger[nn + 1, testf, r, omega0, m0, a0] // Expand;
        rhsExpr = ChanDnDagger[nn, delta * testf, r, omega0, m0, a0] // Expand;
        maxDiff = Max[Abs[(lhsExpr - rhsExpr) /. r -> # & /@ rTest]];
        test["Commutation [C2] n=" <> ToString[nn], maxDiff < tol];
      ],
      {nn, {0, 1, 2, 3}}
    ];

    (* [C5]: sinθ L_{n+1} f = L_n (sinθ f) *)
    Module[{testfTh, thTest = {Pi/6, Pi/3, Pi/4}},
      testfTh = Cos[theta]^2;
      Do[
        Module[{lhsExpr, rhsExpr, maxDiff},
          lhsExpr = Sin[theta] * ChanLn[nn + 1, testfTh, theta, omega0, m0, a0];
          rhsExpr = ChanLn[nn, Sin[theta] * testfTh, theta, omega0, m0, a0];
          maxDiff = Max[Abs[N[(lhsExpr - rhsExpr) /. theta -> #] & /@ thTest]];
          test["Commutation [C5] n=" <> ToString[nn], maxDiff < tol];
        ],
        {nn, {0, 1, 2}}
      ];
    ];

    (* [C6]: sinθ L_{n+1}^dagger f = L_n^dagger (sinθ f) *)
    Module[{testfTh, thTest = {Pi/6, Pi/3, Pi/4}},
      testfTh = Cos[theta]^2;
      Do[
        Module[{lhsExpr, rhsExpr, maxDiff},
          lhsExpr = Sin[theta] * ChanLnDagger[nn + 1, testfTh, theta, omega0, m0, a0];
          rhsExpr = ChanLnDagger[nn, Sin[theta] * testfTh, theta, omega0, m0, a0];
          maxDiff = Max[Abs[N[(lhsExpr - rhsExpr) /. theta -> #] & /@ thTest]];
          test["Commutation [C6] n=" <> ToString[nn], maxDiff < tol];
        ],
        {nn, {0, 1, 2}}
      ];
    ];
  ];

  (* === Eth Operator Tests === *)
  Module[{},
    (* Relation: -L_{-s}^dagger = eth for Schwarzschild (a=0) *)
    (* eth f = -L_{-s}^dagger f when a=0, i.e., ChanLnDagger[-s, f, theta, omega, m, 0] = -eth[s, f, theta, m] *)
    Module[{testfTh = Cos[theta]^2 Sin[theta], s0 = 1, m0 = 2, l, rr},
      l = ChanLnDagger[-s0, testfTh, theta, 0.5, m0, 0] // TrigExpand // Simplify;
      rr = -EthOp[s0, testfTh, theta, m0] // TrigExpand // Simplify;
      test["L^dagger_{-s} = -eth (Schwarzschild)",
        Simplify[l - rr] === 0];
    ];
  ];

  Print[passed, "/", total, " tests passed"];
  If[failed > 0, Exit[1]];
];
