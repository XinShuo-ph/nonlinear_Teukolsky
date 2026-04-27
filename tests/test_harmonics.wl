(* Test suite for SpinWeightedHarmonics.wl *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "SpinWeightedHarmonics.wl"}]];

numTol = 10^-10;
numSameTest = (Abs[N[#1] - N[#2]] < numTol &);

Print["=== SpinWeightedHarmonics Test Suite ===\n"];

(* === T1: Known values at specific angles === *)
t1a = VerificationTest[
  SWSHYlm[0, 0, 0, Pi/4, 0] // N,
  N[1/Sqrt[4 Pi]],
  SameTest -> numSameTest, TestID -> "Y00=1/sqrt(4pi)"
];
t1b = VerificationTest[
  SWSHYlm[0, 1, 0, Pi/2, 0] // N, 0.0,
  SameTest -> numSameTest, TestID -> "Y10(pi/2)=0"
];

(* === T2: Normalization via trapezoidal quadrature === *)
nPts = 500;
thetaGrid = Table[Pi (k - 1/2)/nPts, {k, 1, nPts}];
dTheta = Pi/nPts;

normIntegral[s_, l_, m_] := Module[{vals},
  vals = Table[Abs[SWSHYlmTheta[s, l, m, th]]^2 Sin[th], {th, thetaGrid}];
  2 Pi Total[vals] dTheta
];

t2a = VerificationTest[normIntegral[-2, 2, 2], 1.0,
  SameTest -> (Abs[#1 - #2] < 10^-4 &), TestID -> "norm(-2,2,2)=1"];
t2b = VerificationTest[normIntegral[-2, 3, 2], 1.0,
  SameTest -> (Abs[#1 - #2] < 10^-4 &), TestID -> "norm(-2,3,2)=1"];
t2c = VerificationTest[normIntegral[-2, 2, 1], 1.0,
  SameTest -> (Abs[#1 - #2] < 10^-4 &), TestID -> "norm(-2,2,1)=1"];

(* === T3: Orthogonality === *)
orthIntegral[s_, l1_, l2_, m_] := Module[{vals},
  vals = Table[
    Conjugate[SWSHYlmTheta[s, l1, m, th]] SWSHYlmTheta[s, l2, m, th] Sin[th],
    {th, thetaGrid}
  ];
  2 Pi Total[vals] dTheta
];

t3a = VerificationTest[orthIntegral[-2, 2, 3, 2] // Abs, 0.0,
  SameTest -> (Abs[#1 - #2] < 10^-3 &), TestID -> "orth(-2,l=2,l=3,m=2)"];
t3b = VerificationTest[orthIntegral[-2, 2, 4, 2] // Abs, 0.0,
  SameTest -> (Abs[#1 - #2] < 10^-3 &), TestID -> "orth(-2,l=2,l=4,m=2)"];

(* === T4: Eth eigenvalue relation: eth(sYlm) = sqrt((l-s)(l+s+1)) * (s+1)Ylm === *)
t4Tests = Table[
  Module[{sY, ethY, coeff, expected, thVal = Pi/3},
    sY = SWSHYlmTheta[s, l, m, theta];
    ethY = EthOp[s, m, sY, theta] /. theta -> thVal // N;
    coeff = EthEigenvalue[s, l];
    expected = N[coeff SWSHYlmTheta[s+1, l, m, thVal]];
    VerificationTest[ethY, expected,
      SameTest -> numSameTest,
      TestID -> "eth(s=" <> ToString[s] <> ",l=" <> ToString[l] <> ",m=" <> ToString[m] <> ")"]
  ],
  {s, {-2, -1, 0, 1}}, {l, {2, 3}}, {m, {0, 1, 2}}
] // Flatten;

(* === T5: Eth-bar eigenvalue: ethbar(sYlm) = -sqrt((l+s)(l-s+1)) * (s-1)Ylm === *)
t5Tests = Table[
  Module[{sY, ethbarY, coeff, expected, thVal = Pi/3},
    sY = SWSHYlmTheta[s, l, m, theta];
    ethbarY = EthBarOp[s, m, sY, theta] /. theta -> thVal // N;
    coeff = -Sqrt[(l + s)(l - s + 1)];
    expected = N[coeff SWSHYlmTheta[s-1, l, m, thVal]];
    VerificationTest[ethbarY, expected,
      SameTest -> numSameTest,
      TestID -> "ethbar(s=" <> ToString[s] <> ",l=" <> ToString[l] <> ",m=" <> ToString[m] <> ")"]
  ],
  {s, {-1, 0, 1, 2}}, {l, {2, 3}}, {m, {0, 1, 2}}
] // Flatten;

(* === T6: Reflection property: sYlm(pi-theta) = (-1)^{l+m} -sYlm(theta) === *)
t6Tests = Table[
  Module[{thVal = Pi/4, lhs, rhs},
    lhs = SWSHYlmTheta[s, l, m, Pi - thVal] // N;
    rhs = (-1)^(l + m) SWSHYlmTheta[-s, l, m, thVal] // N;
    VerificationTest[lhs, rhs,
      SameTest -> numSameTest,
      TestID -> "reflect(s=" <> ToString[s] <> ",l=" <> ToString[l] <> ",m=" <> ToString[m] <> ")"]
  ],
  {s, {-2, -1, 0, 1, 2}}, {l, {2, 3}}, {m, {0, 1, 2}}
] // Flatten;

(* === T7: Eigenvalue values === *)
t7a = VerificationTest[AngularEigenvalueSchwarzschild[-2, 2], 4,
  TestID -> "lambda(s=-2,l=2)=4"];
t7b = VerificationTest[AngularEigenvalueSchwarzschild[-2, 3], 10,
  TestID -> "lambda(s=-2,l=3)=10"];
t7c = VerificationTest[AngularEigenvalueSchwarzschild[0, 2], 6,
  TestID -> "lambda(s=0,l=2)=6"];

(* === T8: SWSHEigenvalue === *)
t8Tests = {};

t8a = VerificationTest[
  SWSHEigenvalue[-2, 2, 2, 0.0],
  4.0,
  SameTest -> numSameTest, TestID -> "SWSHEig a=0"
];
AppendTo[t8Tests, t8a];

t8b = VerificationTest[
  NumericQ[SWSHEigenvalue[-2, 2, 2, 0.5]],
  True,
  TestID -> "SWSHEig a!=0 numeric"
];
AppendTo[t8Tests, t8b];

t8c = VerificationTest[
  Abs[SWSHEigenvalue[-2, 2, 2, 0.001] - 4.0] < 0.01,
  True,
  TestID -> "SWSHEig continuity at aomega->0"
];
AppendTo[t8Tests, t8c];

(* === T9: SWSHSpheroidalS === *)
t9Tests = {};

t9a = VerificationTest[
  SWSHSpheroidalS[-2, 2, 2, 0.0, N[Pi/3]],
  SWSHYlmTheta[-2, 2, 2, N[Pi/3]],
  SameTest -> numSameTest, TestID -> "SWSHSpS aomega=0 matches SWSH"
];
AppendTo[t9Tests, t9a];

t9b = VerificationTest[
  NumericQ[SWSHSpheroidalS[-2, 2, 2, 0.5, N[Pi/3]]],
  True,
  TestID -> "SWSHSpS Kerr numeric"
];
AppendTo[t9Tests, t9b];

(* Orthogonality: ∫ S_{l=2} S_{l=3}^* sinθ dθ = 0 at same aomega *)
t9c = Module[{aom = 0.3, integral},
  integral = NIntegrate[
    SWSHSpheroidalS[-2, 2, 2, aom, th] *
    Conjugate[SWSHSpheroidalS[-2, 3, 2, aom, th]] Sin[th],
    {th, 0, Pi}, Method -> "GaussKronrod"];
  VerificationTest[Abs[integral] < 10^-6, True,
    TestID -> "SWSHSpS orthogonality l=2 vs l=3"]
];
AppendTo[t9Tests, t9c];

(* Normalization: ∫ |S_{lm}|² sinθ dθ should be consistent *)
t9d = VerificationTest[
  Module[{aom = 0.3, norm},
    norm = NIntegrate[
      Abs[SWSHSpheroidalS[-2, 2, 2, aom, theta]]^2 Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod"];
    norm > 0
  ],
  True,
  TestID -> "SWSHSpS normalization positive"
];
AppendTo[t9Tests, t9d];

(* Continuity: S at small aomega close to S at aomega=0 *)
t9e = VerificationTest[
  Module[{s0, s001},
    s0 = SWSHSpheroidalS[-2, 2, 2, 0.0, N[Pi/4]];
    s001 = SWSHSpheroidalS[-2, 2, 2, 0.001, N[Pi/4]];
    Abs[s0 - s001] < 0.01
  ],
  True,
  TestID -> "SWSHSpS continuity aomega->0"
];
AppendTo[t9Tests, t9e];

(* s=+2 evaluation *)
t9f = VerificationTest[
  NumericQ[SWSHSpheroidalS[2, 2, 2, 0.5, N[Pi/3]]],
  True,
  TestID -> "SWSHSpS s=+2 Kerr numeric"
];
AppendTo[t9Tests, t9f];

(* === Run all tests === *)
allTests = Join[{t1a, t1b, t2a, t2b, t2c, t3a, t3b},
                t4Tests, t5Tests, t6Tests,
                {t7a, t7b, t7c},
                t8Tests, t9Tests];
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
