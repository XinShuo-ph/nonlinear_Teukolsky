(* Test suite for NewmanPenrose.wl *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "NewmanPenrose.wl"}]];

numTol = 10^-10;
numSameTest = (Abs[N[#1] - N[#2]] < numTol &);

Print["=== NewmanPenrose Test Suite ===\n"];

aK = 7/10; rT = 5; thT = Pi/3;
omT = 3/10; mT = 2; aomT = aK omT;

(* Build BL metric in (+---) signature for tetrad normalization *)
sigma = KerrSigma[rT, thT, aK];
delta = KerrDelta[rT, aK];
gBL = {{1 - 2 rT/sigma, 0, 0, 2 aK rT Sin[thT]^2/sigma},
       {0, -sigma/delta, 0, 0},
       {0, 0, -sigma, 0},
       {2 aK rT Sin[thT]^2/sigma, 0, 0,
        -(rT^2 + aK^2 + 2 aK^2 rT Sin[thT]^2/sigma) Sin[thT]^2}};
dot[v_, w_] := Sum[gBL[[i, j]] v[[i]] w[[j]], {i, 4}, {j, 4}];

tetrad = KinnersleyTetrad[rT, thT, aK];

(* === T1: Tetrad normalization (with +--- metric) === *)
t1a = VerificationTest[dot[tetrad["l"], tetrad["n"]] // FullSimplify // N, 1.0,
  SameTest -> numSameTest, TestID -> "l.n=1"];
t1b = VerificationTest[dot[tetrad["m"], tetrad["mbar"]] // FullSimplify // N, -1.0,
  SameTest -> numSameTest, TestID -> "m.mbar=-1"];
t1c = VerificationTest[dot[tetrad["l"], tetrad["l"]] // FullSimplify // N, 0.0,
  SameTest -> numSameTest, TestID -> "l.l=0"];
t1d = VerificationTest[dot[tetrad["n"], tetrad["n"]] // FullSimplify // N, 0.0,
  SameTest -> numSameTest, TestID -> "n.n=0"];
t1e = VerificationTest[dot[tetrad["l"], tetrad["m"]] // FullSimplify // N, 0.0,
  SameTest -> numSameTest, TestID -> "l.m=0"];
t1f = VerificationTest[dot[tetrad["n"], tetrad["m"]] // FullSimplify // N, 0.0,
  SameTest -> numSameTest, TestID -> "n.m=0"];

(* === T2: Spin coefficient Schwarzschild limits === *)
t2a = VerificationTest[NPRho[rT, thT, 0], -1/rT,
  TestID -> "rho(a=0)=-1/r"];
t2b = VerificationTest[NPTau[rT, thT, 0], 0,
  TestID -> "tau(a=0)=0"];
t2c = VerificationTest[NPPi[rT, thT, 0], 0,
  TestID -> "pi(a=0)=0"];
t2d = VerificationTest[NPMu[rT, thT, 0] // FullSimplify, -(rT^2 - 2 rT)/(2 rT^3),
  TestID -> "mu(a=0)"];

(* === T3: Background Psi2 === *)
(* Psi2 = M rho^3 = -M/Gambar^3. For a=0: rho=-1/r, rho^3=-1/r^3, so Psi2 = -1/r^3 *)
t3a = VerificationTest[BackgroundPsi2[rT, thT, 0], -1/rT^3,
  TestID -> "Psi2(a=0)=-M/r^3"];
t3b = VerificationTest[
  BackgroundPsi2[rT, thT, aK] // N,
  N[NPRho[rT, thT, aK]^3],
  SameTest -> numSameTest, TestID -> "Psi2=M*rho^3"
];

(* === T4: Chandrasekhar radial commutation: Delta D_{n+1}[f] = D_n[Delta f] === *)
fTest[r_] := r^3 Exp[-r/10];

(* Test for multiple n values *)
cr1Tests = Table[
  Module[{lhs, rhs, res},
    lhs = KerrDelta[r, aK] * ChanDn[n+1, fTest[r], r, omT, mT, aK];
    rhs = ChanDn[n, KerrDelta[r, aK] fTest[r], r, omT, mT, aK];
    res = (lhs - rhs) /. r -> rT // N;
    VerificationTest[res, 0.0, SameTest -> numSameTest,
      TestID -> "CR-radial: Delta*D_" <> ToString[n+1] <> "=D_" <> ToString[n] <> "[Delta*f]"]
  ],
  {n, {-2, -1, 0, 1, 2, 3}}
];

(* === T5: Chandrasekhar radial commutation (dagger): Delta D†_{n+1}[f] = D†_n[Delta f] === *)
cr2Tests = Table[
  Module[{lhs, rhs, res},
    lhs = KerrDelta[r, aK] * ChanDnDag[n+1, fTest[r], r, omT, mT, aK];
    rhs = ChanDnDag[n, KerrDelta[r, aK] fTest[r], r, omT, mT, aK];
    res = (lhs - rhs) /. r -> rT // N;
    VerificationTest[res, 0.0, SameTest -> numSameTest,
      TestID -> "CR-radial-dag: Delta*D†_" <> ToString[n+1] <> "=D†_" <> ToString[n] <> "[Delta*f]"]
  ],
  {n, {-2, -1, 0, 1, 2, 3}}
];

(* === T6: Angular commutation: sin(theta) L_{n+1}[f] = L_n[sin(theta) f] === *)
gTest[theta_] := Sin[theta]^2 Cos[theta];
cr3Tests = Table[
  Module[{lhs, rhs, res},
    lhs = Sin[theta] * ChanLn[n+1, gTest[theta], theta, aomT, mT];
    rhs = ChanLn[n, Sin[theta] gTest[theta], theta, aomT, mT];
    res = (lhs - rhs) /. theta -> thT // N;
    VerificationTest[res, 0.0, SameTest -> numSameTest,
      TestID -> "CR-angular: sin*L_" <> ToString[n+1] <> "=L_" <> ToString[n] <> "[sin*f]"]
  ],
  {n, {-2, -1, 0, 1, 2, 3}}
];

(* === T7: Angular commutation (dagger): sin(theta) L†_{n+1}[f] = L†_n[sin(theta) f] === *)
cr4Tests = Table[
  Module[{lhs, rhs, res},
    lhs = Sin[theta] * ChanLnDag[n+1, gTest[theta], theta, aomT, mT];
    rhs = ChanLnDag[n, Sin[theta] gTest[theta], theta, aomT, mT];
    res = (lhs - rhs) /. theta -> thT // N;
    VerificationTest[res, 0.0, SameTest -> numSameTest,
      TestID -> "CR-angular-dag: sin*L†_" <> ToString[n+1] <> "=L†_" <> ToString[n] <> "[sin*f]"]
  ],
  {n, {-2, -1, 0, 1, 2, 3}}
];

(* === T8: D†₂[f/Γ̄ᵏ] commutation identity === *)
Gambar = KerrGammaBar[r, thT, aK];
fR[r_] := r^2 - 3 r + 1;
lhsComm = ChanDnDag[2, fR[r]/Gambar^2, r, omT, mT, aK];
rhsComm = (1/Gambar^2) (ChanDnDag[2, fR[r], r, omT, mT, aK] - 2/Gambar fR[r]);

t8 = VerificationTest[
  (lhsComm - rhsComm) /. r -> rT // N, 0.0,
  SameTest -> numSameTest, TestID -> "D†₂[f/Gambar^k]-identity"
];

(* === T9: Numerical spin coefficient values === *)
sc = NPSpinCoefficients[rT, thT, aK];
t9a = VerificationTest[
  sc["rho"] // N,
  N[-1/(rT - I aK Cos[thT])],
  SameTest -> numSameTest, TestID -> "rho-numerical"
];
t9b = VerificationTest[
  sc["Psi2"] // N,
  N[(-1/(rT - I aK Cos[thT]))^3],
  SameTest -> numSameTest, TestID -> "Psi2-numerical"
];

(* === Run all tests === *)
allTests = Join[
  {t1a, t1b, t1c, t1d, t1e, t1f},
  {t2a, t2b, t2c, t2d},
  {t3a, t3b},
  cr1Tests, cr2Tests, cr3Tests, cr4Tests,
  {t8, t9a, t9b}
];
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
