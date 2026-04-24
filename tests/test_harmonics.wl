(* test_harmonics.wl — Tests for SpinWeightedHarmonics package *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "SpinWeightedHarmonics.wl"}]];

Module[{passed = 0, failed = 0, total = 0, test, tol = 10^-8},

  test[name_, condition_] := (
    total++;
    If[TrueQ[condition],
      passed++,
      failed++; Print["FAIL: ", name]
    ]
  );

  Print["=== SpinWeightedHarmonics Tests ==="];

  (* T1: Eigenvalue formula *)
  test["Eigenvalue s=-2,l=2", SWSHEigenvalue[-2, 2] === 4];
  test["Eigenvalue s=+2,l=2", SWSHEigenvalue[2, 2] === 0];
  test["Eigenvalue s=0,l=2", SWSHEigenvalue[0, 2] === 6];
  test["Eigenvalue s=-2,l=3", SWSHEigenvalue[-2, 3] === 10];

  (* T2: Normalization via quadrature at specific points *)
  (* Use Gauss-Legendre-like sum over θ grid to approximate integral *)
  Module[{thpts, dth, norm, Y22, nPts = 200},
    thpts = Table[(k - 1/2) Pi/nPts, {k, 1, nPts}];
    dth = Pi/nPts;
    norm = dth * 2 Pi * Total[
      Table[
        Module[{yval = N[SWSH[-2, 2, 2, th, 0]]},
          yval * Conjugate[yval] * Sin[th]
        ],
        {th, thpts}
      ]
    ];
    test["Normalization _{-2}Y_{22} (quadrature)", Abs[norm - 1] < 0.01];
  ];

  (* T3: Orthogonality check via quadrature *)
  Module[{thpts, dth, overlap, nPts = 200},
    thpts = Table[(k - 1/2) Pi/nPts, {k, 1, nPts}];
    dth = Pi/nPts;
    overlap = dth * 2 Pi * Total[
      Table[
        Module[{y1 = N[SWSH[-2, 2, 2, th, 0]], y2 = N[SWSH[-2, 3, 2, th, 0]]},
          y1 * Conjugate[y2] * Sin[th]
        ],
        {th, thpts}
      ]
    ];
    test["Orthogonality _{-2}Y_{22} . _{-2}Y_{32} (quadrature)",
      Abs[overlap] < 0.01];
  ];

  (* T4: Eth eigenvalue relation *)
  (* ð ₛYₗₘ = √((l-s)(l+s+1)) ₛ₊₁Yₗₘ *)
  Module[{s0 = -2, l0 = 3, m0 = 1, thTest = {Pi/6, Pi/4, Pi/3}},
    Module[{fTh, ethResult, expectedCoeff, expectedFTh, maxDiff},
      fTh = SWSHTheta[s0, l0, m0, theta, 0, 0];
      ethResult = EthSWSH[s0, fTh, theta, m0];
      expectedCoeff = Sqrt[(l0 - s0)(l0 + s0 + 1)];
      expectedFTh = expectedCoeff * SWSHTheta[s0 + 1, l0, m0, theta, 0, 0];
      maxDiff = Max[Abs[N[(ethResult - expectedFTh) /. theta -> #] & /@ thTest]];
      test["Eth eigenvalue s=-2,l=3,m=1", maxDiff < tol];
    ];
  ];

  (* T5: Ethbar eigenvalue relation *)
  (* ð̄ ₛYₗₘ = -√((l+s)(l-s+1)) ₛ₋₁Yₗₘ *)
  Module[{s0 = 0, l0 = 2, m0 = 1, thTest = {Pi/6, Pi/4, Pi/3}},
    Module[{fTh, ethbarResult, expectedCoeff, expectedFTh, maxDiff},
      fTh = SWSHTheta[s0, l0, m0, theta, 0, 0];
      ethbarResult = EthBarSWSH[s0, fTh, theta, m0];
      expectedCoeff = -Sqrt[(l0 + s0)(l0 - s0 + 1)];
      expectedFTh = expectedCoeff * SWSHTheta[s0 - 1, l0, m0, theta, 0, 0];
      maxDiff = Max[Abs[N[(ethbarResult - expectedFTh) /. theta -> #] & /@ thTest]];
      test["Ethbar eigenvalue s=0,l=2,m=1", maxDiff < tol];
    ];
  ];

  (* T6: s=0 matches ordinary spherical harmonics *)
  Module[{th0 = Pi/4, ph0 = Pi/3},
    Module[{sw, std, ratio},
      sw = SWSH[0, 2, 1, th0, ph0] // N;
      std = SphericalHarmonicY[2, 1, th0, ph0] // N;
      ratio = sw/std;
      test["s=0 proportional to SphericalHarmonicY",
        Abs[Abs[ratio] - 1] < tol];
    ];
  ];

  (* T7: Parity relation ₛYₗₘ(π-θ,φ+π) = (-1)^{l+m} ₋ₛYₗₘ(θ,φ) *)
  Module[{th0 = Pi/4, ph0 = Pi/5, lhs, rhs},
    lhs = SWSH[-2, 3, 2, Pi - th0, ph0 + Pi] // N;
    rhs = (-1)^(3 + 2) * SWSH[2, 3, 2, th0, ph0] // N;
    test["Parity relation s=-2,l=3,m=2",
      Abs[lhs - rhs] < tol];
  ];

  Print[passed, "/", total, " tests passed"];
  If[failed > 0, Exit[1]];
];
