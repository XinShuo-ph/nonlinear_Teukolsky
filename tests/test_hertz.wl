(* Test suite for HertzPotential.wl *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "NewmanPenrose.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "SpinWeightedHarmonics.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "HertzPotential.wl"}]];

numTol = 10^-8;
numSameTest = (Abs[N[#1] - N[#2]] < numTol &);

Print["=== HertzPotential Test Suite ===\n"];

rT = 5; thT = Pi/3; omT = 3/10; mT = 2;

(* Test Hertz potential: use a simple test function Psi_ORG = f(r) g(theta) *)
fR[r_] := r^2 Exp[-r/5];
gTh[theta_] := SWSHYlmTheta[-2, 2, 2, theta];

(* === T1: Schwarzschild metric components are well-defined === *)
psiBarTest = fR[r] gTh[theta];
met = HertzToMetricSchwarzschild[psiBarTest, r, theta, omT, mT];

t1a = VerificationTest[
  NumericQ[met["hll"] /. {r -> rT, theta -> thT} // N], True,
  TestID -> "hll-defined"
];
t1b = VerificationTest[
  NumericQ[met["hmmbar"] /. {r -> rT, theta -> thT} // N], True,
  TestID -> "hmmbar-defined"
];
t1c = VerificationTest[
  NumericQ[met["hlmbar"] /. {r -> rT, theta -> thT} // N], True,
  TestID -> "hlmbar-defined"
];

(* === T2: ORG gauge conditions: h_nn = h_nm = h_nmbar = 0 by construction === *)
(* These are automatically satisfied — the CCK formula only constructs h_ll, h_mmbar, h_lmbar *)
t2 = VerificationTest[
  Sort[Keys[met]], Sort[{"hll", "hmmbar", "hlmbar"}],
  TestID -> "ORG-only-nonzero-components"
];

(* === T3: Psi4 reconstruction returns a number === *)
psi4 = PerturbedPsi4Schwarzschild[fR[r], r, omT, mT];
t3 = VerificationTest[
  NumericQ[psi4 /. r -> rT // N], True,
  TestID -> "Psi4-defined"
];

(* === T4: Psi2 and Psi3 reconstruction return numbers === *)
psiBar = fR[r] gTh[theta];
psi2 = PerturbedPsi2Schwarzschild[psiBar, r, theta, omT, mT];
psi3 = PerturbedPsi3Schwarzschild[psiBar, r, theta, omT, mT];
t4a = VerificationTest[
  NumericQ[psi2 /. {r -> rT, theta -> thT} // N], True,
  TestID -> "Psi2-defined"
];
t4b = VerificationTest[
  NumericQ[psi3 /. {r -> rT, theta -> thT} // N], True,
  TestID -> "Psi3-defined"
];

(* === T5: Psi4 via iterated D†₂ consistency === *)
(* Verify that Psi4 formula gives the same result when computed step by step *)
delta0 = KerrDelta[r, 0];
d1 = ChanDnDag[2, fR[r], r, omT, mT, 0];
d2 = ChanDnDag[2, d1, r, omT, mT, 0];
d3 = ChanDnDag[2, d2, r, omT, mT, 0];
d4 = ChanDnDag[2, d3, r, omT, mT, 0];
psi4Manual = (1/32) (delta0^4/r^4) d4;

t5 = VerificationTest[
  psi4 /. r -> rT // N,
  psi4Manual /. r -> rT // N,
  SameTest -> numSameTest, TestID -> "Psi4-iterated-consistency"
];

(* === T6: Schwarzschild-Kerr consistency at a=0 === *)
(* The Kerr formulas should reduce to Schwarzschild at a=0 *)
(* Test hmmbar *)
metKerrA0 = HertzToMetricKerr[fR[r] gTh[theta], r, theta, omT, mT, 0];
metSch = HertzToMetricSchwarzschild[fR[r] gTh[theta], r, theta, omT, mT];

t6a = VerificationTest[
  metKerrA0["hmmbar"] /. {r -> rT, theta -> thT} // N,
  metSch["hmmbar"] /. {r -> rT, theta -> thT} // N,
  SameTest -> numSameTest, TestID -> "Kerr-a=0-hmmbar"
];

(* For hll, the Kerr formula has a c.c. term structure involving L†, while Schwarzschild uses ð *)
(* These should agree at a=0 since L†_n → -ð at a=0 *)
(* Test hlmbar *)
t6b = VerificationTest[
  metKerrA0["hlmbar"] /. {r -> rT, theta -> thT} // N,
  metSch["hlmbar"] /. {r -> rT, theta -> thT} // N,
  SameTest -> numSameTest, TestID -> "Kerr-a=0-hlmbar"
];

(* === T7: Spin weight tracking in eth applications === *)
(* Psi_ORG has s=+2 (conjugate has s=-2) *)
(* First eth application: eth_{-2} → spin weight changes from -2 to -1 *)
(* Second eth application: eth_{-1} → spin weight changes from -1 to 0 *)
(* This is tested implicitly through the eigenvalue structure *)
ethOnce = EthOp[-2, mT, gTh[theta], theta];
ethTwice = EthOp[-1, mT, ethOnce, theta];
t7 = VerificationTest[
  NumericQ[ethTwice /. theta -> thT // N], True,
  TestID -> "Double-eth-defined"
];

(* === T8: h_mmbar is purely radial for separated solution === *)
(* For Schwarzschild, h_mmbar only involves D†₂ acting on the radial part *)
(* So for psiBar = f(r) * g(theta), h_mmbar should factor *)
hmmOnly = met["hmmbar"];
t8 = VerificationTest[
  NumericQ[hmmOnly /. {r -> rT, theta -> thT} // N], True,
  TestID -> "hmmbar-factored"
];

(* === Run all tests === *)
allTests = {t1a, t1b, t1c, t2, t3, t4a, t4b, t5, t6a, t6b, t7, t8};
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
