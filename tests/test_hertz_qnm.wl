(* Test suite for Plan 4: Hertz Potential with actual QNM solutions *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["HertzPotential`"];

Print["=== Hertz Potential QNM Test Suite ===\n"];

passed = 0;
total = 0;

myTest[label_, test_, expected_, tol_:10^-6] := Module[{result, pass},
  total++;
  result = test;
  pass = If[NumberQ[result] && NumberQ[expected],
    Abs[result - expected] < tol,
    result === expected
  ];
  If[pass, passed++, Print["FAIL: ", label, "\n  Got: ", result, "\n  Expected: ", expected]];
];

(* === T1: Hertz Potential from QNM (Schwarzschild) === *)
Print["--- T1: HertzPotentialQNM (Schwarzschild) ---"];

psiSchw = HertzPotentialQNM[2, 2, 0, 0.0, 5.0, N[Pi/3]];
myTest["Hertz QNM (Schw, r=5, pi/3) numeric", NumericQ[psiSchw], True];
myTest["Hertz QNM (Schw) finite", Abs[psiSchw] < 10^10, True];
Print["  Psi_ORG(5, pi/3) = ", psiSchw];

(* Different angles *)
psiSchwPi4 = HertzPotentialQNM[2, 2, 0, 0.0, 5.0, N[Pi/4]];
myTest["Hertz QNM (Schw, pi/4) numeric", NumericQ[psiSchwPi4], True];

(* === T2: Factored form === *)
Print["--- T2: Factored form ---"];

radPart = HertzRadialPart[2, 2, 0, 0.0, 5.0];
myTest["Radial part numeric", NumericQ[radPart], True];
Print["  R_{+2}(5) = ", radPart];

qnmData = KerrQNMData[2, 2, 2, 0.0, 0];
omega0 = qnmData["omega"];
angPart = HertzAngularPart[2, 2, 0.0, N[Pi/3], omega0];
myTest["Angular part numeric", NumericQ[angPart], True];
Print["  Angular(pi/3) = ", angPart];

product = radPart * angPart;
myTest["Product matches HertzPotentialQNM",
  Abs[product - psiSchw] / Abs[psiSchw], 0.0, 10^-10];

(* Angular part at a=0 should be (-1)^{l+m} * _{-2}Y_{lm} *)
schwAngExpected = (-1)^(2+2) * SWSHYlmTheta[-2, 2, 2, N[Pi/3]];
myTest["Angular part = (-1)^{l+m} Y (Schw)",
  Abs[angPart - schwAngExpected] / Abs[schwAngExpected], 0.0, 10^-10];

(* === T3: Kerr Hertz potential === *)
Print["--- T3: Kerr Hertz potential ---"];

psiKerr = HertzPotentialQNM[2, 2, 0, 0.5, 5.0, N[Pi/3]];
myTest["Hertz QNM (Kerr a=0.5) numeric", NumericQ[psiKerr], True];
myTest["Hertz QNM (Kerr) finite", Abs[psiKerr] < 10^10, True];
Print["  Kerr Psi_ORG(5, pi/3) = ", psiKerr];

radPartKerr = HertzRadialPart[2, 2, 0, 0.5, 5.0];
myTest["Kerr radial part numeric", NumericQ[radPartKerr], True];

(* === T4: Psi4 numerical === *)
Print["--- T4: PerturbedPsi4Numerical ---"];

psi4Schw = PerturbedPsi4Numerical[2, 2, 0, 0.0, 5.0, N[Pi/3]];
myTest["Psi4 (Schw) numeric", NumericQ[psi4Schw], True];
myTest["Psi4 (Schw) finite", Abs[psi4Schw] < 10^20, True];
Print["  Psi4(5, pi/3) = ", psi4Schw];

psi4Kerr = PerturbedPsi4Numerical[2, 2, 0, 0.5, 5.0, N[Pi/3]];
myTest["Psi4 (Kerr a=0.5) numeric", NumericQ[psi4Kerr], True];
myTest["Psi4 (Kerr) finite", Abs[psi4Kerr] < 10^20, True];
Print["  Kerr Psi4(5, pi/3) = ", psi4Kerr];

(* Asymptotic check: [r Psi4] at large r *)
Print["\n--- Asymptotic behavior of r*Psi4 ---"];
Do[
  psi4R = PerturbedPsi4Numerical[2, 2, 0, 0.0, r, N[Pi/3]];
  rPsi4 = r * psi4R;
  Print["  r=", r, ": r*Psi4 = ", rPsi4, ", |r*Psi4| = ", Abs[rPsi4]],
  {r, {10.0, 50.0, 100.0}}
];

(* l=3 mode *)
Print["\n--- l=3 mode ---"];
psi4L3 = PerturbedPsi4Numerical[3, 2, 0, 0.0, 5.0, N[Pi/3]];
myTest["Psi4 l=3 numeric", NumericQ[psi4L3], True];
Print["  Psi4 (l=3, m=2, Schw) = ", psi4L3];

(* === Summary === *)
Print["\nPassed: ", passed, "/", total, "\n"];
