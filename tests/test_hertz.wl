(* test_hertz.wl — Tests for HertzPotential package *)
(* Tests CCK metric reconstruction and Weyl scalar formulas *)
(* Uses Schwarzschild (a=0) limits with test functions for validation *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "NewmanPenrose.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "HertzPotential.wl"}]];

Module[{passed = 0, failed = 0, total = 0, test, tol = 10^-6},

  test[name_, condition_] := (
    total++;
    If[TrueQ[condition],
      passed++,
      failed++; Print["FAIL: ", name]
    ]
  );

  Print["=== HertzPotential Tests ==="];

  (* T1: Schwarzschild h_mm evaluates to a number *)
  Module[{psi, val, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    val = HertzMetricHMBarMBarSchw[psi, r, theta, omega0, m0] /. {r -> r0, theta -> th0} // N;
    test["Schw h_mm̄ evaluates", NumericQ[val]];
  ];

  (* T2: Schwarzschild h_ll evaluates *)
  Module[{psi, val, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    val = HertzMetricHLLSchw[psi, r, theta, omega0, m0] /. {r -> r0, theta -> th0} // N;
    test["Schw h_ll evaluates", NumericQ[val]];
  ];

  (* T3: Schwarzschild h_lm̄ evaluates *)
  Module[{psi, val, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    val = HertzMetricHLMBarSchw[psi, r, theta, omega0, m0] /. {r -> r0, theta -> th0} // N;
    test["Schw h_lm̄ evaluates", NumericQ[val]];
  ];

  (* T4: Schwarzschild Ψ₂⁽¹⁾ evaluates *)
  Module[{psi, val, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    val = HertzPsi2Schw[psi, r, theta, omega0, m0] /. {r -> r0, theta -> th0} // N;
    test["Schw Ψ₂⁽¹⁾ evaluates", NumericQ[val]];
  ];

  (* T5: Kerr h_ll evaluates *)
  Module[{psi, val, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2, a0 = 0.5},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    val = HertzMetricHLL[psi, r, theta, omega0, m0, a0] /. {r -> r0, theta -> th0} // N;
    test["Kerr h_ll evaluates (a=0.5)", NumericQ[val]];
  ];

  (* T6: Kerr h_mm evaluates *)
  Module[{psi, val, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2, a0 = 0.5},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    val = HertzMetricHMBarMBar[psi, r, theta, omega0, m0, a0] /. {r -> r0, theta -> th0} // N;
    test["Kerr h_m̄m̄ evaluates (a=0.5)", NumericQ[val]];
  ];

  (* T7: Kerr h_lm̄ evaluates *)
  Module[{psi, val, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2, a0 = 0.5},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    val = HertzMetricHLMBar[psi, r, theta, omega0, m0, a0] /. {r -> r0, theta -> th0} // N;
    test["Kerr h_lm̄ evaluates (a=0.5)", NumericQ[val]];
  ];

  (* T8: Kerr Ψ₄⁽¹⁾ evaluates *)
  Module[{psi, val, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2, a0 = 0.5},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    val = HertzPsi4[psi, r, theta, omega0, m0, a0] /. {r -> r0, theta -> th0} // N;
    test["Kerr Ψ₄⁽¹⁾ evaluates (a=0.5)", NumericQ[val]];
  ];

  (* T9: Kerr Ψ₂⁽¹⁾ evaluates *)
  Module[{psi, val, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2, a0 = 0.5},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    val = HertzPsi2[psi, r, theta, omega0, m0, a0] /. {r -> r0, theta -> th0} // N;
    test["Kerr Ψ₂⁽¹⁾ evaluates (a=0.5)", NumericQ[val]];
  ];

  (* T10: Kerr Ψ₃⁽¹⁾ evaluates *)
  Module[{psi, val, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2, a0 = 0.5},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    val = HertzPsi3[psi, r, theta, omega0, m0, a0] /. {r -> r0, theta -> th0} // N;
    test["Kerr Ψ₃⁽¹⁾ evaluates (a=0.5)", NumericQ[val]];
  ];

  (* T11: Schwarzschild limit consistency *)
  (* Kerr functions with a=0 should match Schwarzschild functions *)
  Module[{psi, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2,
          kerrVal, schwVal},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    kerrVal = HertzMetricHMBarMBar[psi, r, theta, omega0, m0, 0] /. {r -> r0, theta -> th0} // N;
    schwVal = HertzMetricHMBarMBarSchw[psi, r, theta, omega0, m0] /. {r -> r0, theta -> th0} // N;
    test["h_m̄m̄ Kerr(a=0) = Schw", Abs[kerrVal - schwVal] < tol Abs[schwVal]];
  ];

  (* T12: Ψ₂ Schwarzschild limit consistency *)
  Module[{psi, r0 = 5.0, th0 = Pi/4, omega0 = 0.4, m0 = 2,
          kerrVal, schwVal},
    psi = r^3 Exp[-r/10] Sin[theta]^2;
    kerrVal = HertzPsi2[psi, r, theta, omega0, m0, 0] /. {r -> r0, theta -> th0} // N;
    schwVal = HertzPsi2Schw[psi, r, theta, omega0, m0] /. {r -> r0, theta -> th0} // N;
    test["Ψ₂ Kerr(a=0) = Schw", Abs[kerrVal - schwVal] < tol Max[Abs[schwVal], 1]];
  ];

  Print[passed, "/", total, " tests passed"];
  If[failed > 0, Exit[1]];
];
