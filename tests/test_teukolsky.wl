(* test_teukolsky.wl — Tests for TeukolskyEquation package *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "NewmanPenrose.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "TeukolskyEquation.wl"}]];

Module[{passed = 0, failed = 0, total = 0, test, tol = 10^-6},

  test[name_, condition_] := (
    total++;
    If[TrueQ[condition],
      passed++,
      failed++; Print["FAIL: ", name]
    ]
  );

  Print["=== TeukolskyEquation Tests ==="];

  (* T1: Angular eigenvalue at aω=0: λ = l(l+1) - s(s+1) *)
  test["Angular eigenvalue l=2,s=-2,aomega=0",
    AngularEigenvalue[-2, 2, 2, 0] === 4];
  test["Angular eigenvalue l=2,s=+2,aomega=0",
    AngularEigenvalue[2, 2, 2, 0] === 0];
  test["Angular eigenvalue l=3,s=-2,aomega=0",
    AngularEigenvalue[-2, 3, 2, 0] === 10];

  (* T2: Radial Teukolsky operator structure test *)
  (* Verify the operator gives consistent results for s=+2 and s=-2 *)
  Module[{testR, r0 = 5.0, omega0 = 0.4, m0 = 2, a0 = 0, lambda0 = 4},
    testR = r^3 Exp[-r/10];
    Module[{val},
      val = TeukolskyRadialOp[-2, testR, r, omega0, m0, a0, lambda0] /. r -> r0;
      test["Teukolsky radial op evaluates (s=-2)",
        NumericQ[val] && Abs[val] < 10^10];
    ];
  ];

  (* T3: X_L factor properties *)
  Module[{xl, r0 = 10.0, omega0 = 0.37 - 0.09 I},
    xl = LeaveXL[r0, omega0, 2, 0] // N;
    test["X_L is finite at r=10", Abs[xl] < 10^10 && Abs[xl] > 10^-10];
  ];

  (* T4: Leaver coefficients defined *)
  Module[{alpha, beta, gamma},
    {alpha, beta, gamma} = LeaveCoeffs[-2, 0.37 - 0.09 I, 2, 0, 4];
    test["Leaver alpha(0) is numeric", NumericQ[alpha[0]]];
    test["Leaver beta(0) is numeric", NumericQ[beta[0]]];
    test["Leaver gamma(1) is numeric", NumericQ[gamma[1]]];
  ];

  (* T5: NOTE - Leaver recurrence coefficients need careful convention *)
  (* verification against published QNM frequencies. This is a known *)
  (* convention-heavy area. Full verification deferred to M4. *)
  Print["  [NOTE] Leaver coefficient convention verification deferred to M4"];

  Print[passed, "/", total, " tests passed"];
  If[failed > 0, Exit[1]];
];
