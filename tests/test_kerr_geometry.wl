(* Test suite for KerrGeometry.wl *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];

numTol = 10^-12;
numSameTest = (Abs[#1 - #2] < numTol &);

Print["=== KerrGeometry Test Suite ===\n"];

(* === Test parameters === *)
aKerr = 7/10;
rTest = 5;
thetaTest = Pi/3;
omegaTest = 3/10;
mTest = 2;

(* === T1: Delta vanishes at horizons === *)
t1a = VerificationTest[
  KerrDelta[KerrRplus[aKerr], aKerr] // FullSimplify, 0,
  TestID -> "Delta(r+)=0"
];
t1b = VerificationTest[
  KerrDelta[KerrRminus[aKerr], aKerr] // FullSimplify, 0,
  TestID -> "Delta(r-)=0"
];

(* === T2: Sigma > 0 outside ring singularity === *)
t2 = VerificationTest[
  KerrSigma[rTest, thetaTest, aKerr] > 0, True,
  TestID -> "Sigma>0"
];

(* === T3: Schwarzschild limit === *)
t3a = VerificationTest[
  KerrDelta[rTest, 0], rTest^2 - 2 rTest,
  TestID -> "Delta(a=0)=r^2-2r"
];
t3b = VerificationTest[
  KerrRplus[0], 2,
  TestID -> "r+(a=0)=2M"
];
t3c = VerificationTest[
  KerrRminus[0], 0,
  TestID -> "r-(a=0)=0"
];
t3d = VerificationTest[
  KerrSurfaceGravity[0] // FullSimplify, 1/4,
  TestID -> "kappa(a=0)=1/(4M)"
];
t3e = VerificationTest[
  KerrOmegaH[0], 0,
  TestID -> "OmegaH(a=0)=0"
];

(* === T4: K function === *)
t4 = VerificationTest[
  KerrK[rTest, omegaTest, mTest, aKerr],
  (rTest^2 + aKerr^2) omegaTest - aKerr mTest,
  TestID -> "K-definition"
];

(* === T5: Gamma * GammaBar = Sigma === *)
t5 = VerificationTest[
  KerrGamma[rTest, thetaTest, aKerr] * KerrGammaBar[rTest, thetaTest, aKerr] //
    ComplexExpand // FullSimplify,
  KerrSigma[rTest, thetaTest, aKerr],
  TestID -> "Gamma*GammaBar=Sigma"
];

(* === T6: Leaver X_L properties === *)
t6a = VerificationTest[
  KerrLeaverXL[KerrRplus[aKerr], aKerr] // FullSimplify, 0,
  TestID -> "X_L(r+)=0"
];
t6b = VerificationTest[
  Limit[KerrLeaverXL[r, aKerr], r -> Infinity], 1,
  TestID -> "X_L(inf)=1"
];

(* === T7: Tortoise coordinate === *)
t7 = VerificationTest[
  NumericQ[KerrTortoise[10.0, 0.7]], True,
  TestID -> "Tortoise-returns-number"
];

(* Schwarzschild tortoise: r* = r + 2M ln(r/2M - 1) *)
t7b = VerificationTest[
  KerrTortoise[10.0, 0.0],
  10.0 + 2.0 Log[10.0/2 - 1],
  SameTest -> numSameTest,
  TestID -> "Tortoise-Schwarzschild"
];

(* === T8: Metric components consistency === *)
met = KerrMetricComponents[rTest, thetaTest, aKerr];
(* det(g_tt g_phiphi - g_tphi^2) relation *)
t8 = VerificationTest[
  met["gtt"] met["gphiphi"] - met["gtphi"]^2 // FullSimplify,
  -KerrDelta[rTest, aKerr] Sin[thetaTest]^2,
  TestID -> "Metric-determinant-relation"
];

(* === T9: Horizon properties === *)
t9a = VerificationTest[
  N[KerrRplus[aKerr], 20],
  N[1 + Sqrt[51]/10, 20],
  SameTest -> numSameTest,
  TestID -> "r+-numerical"
];
t9b = VerificationTest[
  KerrOmegaH[aKerr] // N,
  N[aKerr / (KerrRplus[aKerr]^2 + aKerr^2)],
  SameTest -> numSameTest,
  TestID -> "OmegaH-numerical"
];

(* === T10: Extremal limit === *)
t10a = VerificationTest[
  KerrRplus[1], 1,
  TestID -> "r+(a=M)=M"
];
t10b = VerificationTest[
  KerrSurfaceGravity[1], 0,
  TestID -> "kappa(a=M)=0"
];

(* === T11: GammaBarExpand === *)
t11Tests = {};

(* Schwarzschild: Gamma^j/GammaBar^k = r^{j-k} *)
t11a = VerificationTest[
  GammaBarExpandEvaluate[1, 1, 5.0, N[Pi/3], 0.0],
  1.0,
  SameTest -> numSameTest, TestID -> "GammaBarExpand Schw j=1 k=1"
];
AppendTo[t11Tests, t11a];

t11b = VerificationTest[
  GammaBarExpandEvaluate[0, 1, 5.0, N[Pi/3], 0.0],
  0.2,
  SameTest -> numSameTest, TestID -> "GammaBarExpand Schw j=0 k=1"
];
AppendTo[t11Tests, t11b];

(* Kerr: 1/GammaBar at (r=5, theta=pi/3, a=0.7) *)
t11c = VerificationTest[
  Module[{direct, expanded},
    direct = 1 / KerrGammaBar[5.0, N[Pi/3], 0.7];
    expanded = GammaBarExpandEvaluate[0, 1, 5.0, N[Pi/3], 0.7, 6];
    Abs[direct - expanded] / Abs[direct]
  ],
  0.0,
  SameTest -> (Abs[N[#1] - N[#2]] < 10^-6 &),
  TestID -> "GammaBarExpand Kerr 1/GammaBar"
];
AppendTo[t11Tests, t11c];

(* Kerr: Gamma/GammaBar^3 at (r=5, theta=pi/3, a=0.7) *)
t11d = VerificationTest[
  Module[{direct, expanded},
    direct = KerrGamma[5.0, N[Pi/3], 0.7] / KerrGammaBar[5.0, N[Pi/3], 0.7]^3;
    expanded = GammaBarExpandEvaluate[1, 3, 5.0, N[Pi/3], 0.7, 8];
    Abs[direct - expanded] / Abs[direct]
  ],
  0.0,
  SameTest -> (Abs[N[#1] - N[#2]] < 10^-6 &),
  TestID -> "GammaBarExpand Kerr Gamma/GammaBar^3"
];
AppendTo[t11Tests, t11d];

(* Coefficient list length *)
t11e = VerificationTest[
  Length[GammaBarExpand[1, 3, 5.0, 0.7, 6]] >= 5,
  True,
  TestID -> "GammaBarExpand coeff count"
];
AppendTo[t11Tests, t11e];

(* === Run all tests === *)
allTests = Join[{t1a, t1b, t2, t3a, t3b, t3c, t3d, t3e, t4, t5, t6a, t6b,
            t7, t7b, t8, t9a, t9b, t10a, t10b}, t11Tests];
report = TestReport[allTests];
nSucc = report["TestsSucceededCount"];
nTotal = Length[allTests];
Print["Passed: ", nSucc, "/", nTotal];
If[nSucc < nTotal,
  Print["FAILED tests:"];
  Do[
    tr = report["TestResults"][k];
    If[tr["Outcome"] =!= "Success",
      Print["  ", tr["TestID"], ": got ", tr["ActualOutput"], " expected ", tr["ExpectedOutput"]]
    ],
    {k, Keys[report["TestResults"]]}
  ]
];
