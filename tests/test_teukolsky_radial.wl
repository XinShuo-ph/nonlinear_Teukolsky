(* Test suite for TeukolskyRadial package *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["TeukolskyRadial`"];

Print["=== TeukolskyRadial Test Suite ===\n"];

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

M = 1;

(* Physical parameters: Schwarzschild l=2, m=2, n=0 *)
omegaSchw = 0.37367168441804105 - 0.08896231568893471 I;
lambdaSchw = 4.0;
sM2 = -2;
sP2 = 2;
mAz = 2;

(* Kerr a=0.5 parameters (from KerrQNM adiabatic solver) *)
omegaKerr = 0.4641230259759386 - 0.085638834988063 I;
lambdaKerr = 3.34226027947869;
aKerr = 0.5;

(* === T1: LeaverCoefficients === *)
Print["--- T1: LeaverCoefficients ---"];

coeffsSchw = LeaverCoefficients[sM2, omegaSchw, mAz, 0, lambdaSchw, 100];

myTest["Schw s=-2 coeff a_0 = 1",
  coeffsSchw[[1]], 1.0 + 0. I, 10^-15];

myTest["Schw s=-2 coeff count",
  Length[coeffsSchw], 101];

myTest["Schw s=-2 coeff convergence (|a_50| < |a_0|)",
  Abs[coeffsSchw[[51]]] < Abs[coeffsSchw[[1]]], True];

(* Kerr coefficients *)
coeffsKerr = LeaverCoefficients[sM2, omegaKerr, mAz, aKerr, lambdaKerr, 100];

myTest["Kerr s=-2 coeff a_0 = 1",
  coeffsKerr[[1]], 1.0 + 0. I, 10^-15];

(* Check Kerr series convergence via radial function agreement *)
RKerr50 = LeaverRadialFunction[sM2, omegaKerr, mAz, aKerr, lambdaKerr, 5.0, 50];
RKerr100 = LeaverRadialFunction[sM2, omegaKerr, mAz, aKerr, lambdaKerr, 5.0, 100];
myTest["Kerr series convergence (nMax=50 vs 100 at r=5)",
  Abs[RKerr50 - RKerr100] / Abs[RKerr100] < 10^-8, True];

(* s=+2 coefficients *)
coeffsP2 = LeaverCoefficients[sP2, omegaSchw, mAz, 0, lambdaSchw, 100];

myTest["Schw s=+2 coeff a_0 = 1",
  coeffsP2[[1]], 1.0 + 0. I, 10^-15];

(* === T2: LeaverRadialFunction === *)
Print["--- T2: LeaverRadialFunction ---"];

(* Schwarzschild s=-2 at r=5 *)
RSchw5 = LeaverRadialFunction[sM2, omegaSchw, mAz, 0, lambdaSchw, 5.0];
myTest["Schw R(-2,r=5) is numeric", NumericQ[RSchw5], True];
myTest["Schw R(-2,r=5) finite", Abs[RSchw5] < 10^10, True];
Print["  R(-2, r=5) = ", RSchw5];

(* Convergence: nMax=50 vs nMax=100 *)
R50 = LeaverRadialFunction[sM2, omegaSchw, mAz, 0, lambdaSchw, 5.0, 50];
R100 = LeaverRadialFunction[sM2, omegaSchw, mAz, 0, lambdaSchw, 5.0, 100];
myTest["Convergence nMax=50 vs 100",
  Abs[R50 - R100] / Abs[R100], 0.0, 10^-10];
Print["  |R(50)-R(100)|/|R(100)| = ", Abs[R50 - R100] / Abs[R100]];

(* s=+2 at r=5 *)
RP2Schw5 = LeaverRadialFunction[sP2, omegaSchw, mAz, 0, lambdaSchw, 5.0];
myTest["Schw R(+2,r=5) is numeric", NumericQ[RP2Schw5], True];
Print["  R(+2, r=5) = ", RP2Schw5];

(* Kerr s=-2 at r=5 *)
RKerr5 = LeaverRadialFunction[sM2, omegaKerr, mAz, aKerr, lambdaKerr, 5.0];
myTest["Kerr R(-2,r=5) is numeric", NumericQ[RKerr5], True];
myTest["Kerr R(-2,r=5) finite", Abs[RKerr5] < 10^10, True];
Print["  R(-2, Kerr a=0.5, r=5) = ", RKerr5];

(* Multiple radii *)
Do[
  Rval = LeaverRadialFunction[sM2, omegaSchw, mAz, 0, lambdaSchw, r];
  myTest["Schw R(r=" <> ToString[r] <> ") numeric", NumericQ[Rval], True],
  {r, {3.0, 10.0, 50.0}}
];

(* Leaver series gives ingoing solution — it can grow at infinity.
   Check that evaluation is smooth and finite at moderate radii. *)
R10 = LeaverRadialFunction[sM2, omegaSchw, mAz, 0, lambdaSchw, 10.0];
R50 = LeaverRadialFunction[sM2, omegaSchw, mAz, 0, lambdaSchw, 50.0];
myTest["R(10) and R(50) both finite",
  NumericQ[R10] && NumericQ[R50] && Abs[R10] < 10^15 && Abs[R50] < 10^15, True];

(* === T3: LeaverRadialDerivative === *)
Print["--- T3: LeaverRadialDerivative ---"];

dR0 = LeaverRadialDerivative[sM2, omegaSchw, mAz, 0, lambdaSchw, 5.0, 0];
myTest["dR/dr^0 = R(r)",
  Abs[dR0 - RSchw5] / Abs[RSchw5], 0.0, 10^-10];

dR1 = LeaverRadialDerivative[sM2, omegaSchw, mAz, 0, lambdaSchw, 5.0, 1];
myTest["dR/dr numeric", NumericQ[dR1], True];
Print["  dR/dr at r=5: ", dR1];

dR2 = LeaverRadialDerivative[sM2, omegaSchw, mAz, 0, lambdaSchw, 5.0, 2];
myTest["d²R/dr² numeric", NumericQ[dR2], True];

(* === T4: DdagChainR === *)
Print["--- T4: DdagChainR ---"];

(* D†₂⁰ R = R *)
ddag0 = DdagChainR[0, sP2, omegaSchw, mAz, 0, lambdaSchw, 5.0];
myTest["D†₂⁰R = R",
  Abs[ddag0 - RP2Schw5] / Abs[RP2Schw5], 0.0, 10^-10];

(* D†₂¹ R *)
ddag1 = DdagChainR[1, sP2, omegaSchw, mAz, 0, lambdaSchw, 5.0];
myTest["D†₂¹R numeric", NumericQ[ddag1], True];
Print["  D†₂¹R(5) = ", ddag1];

(* D†₂⁴ R — Ψ₄ recovery check *)
ddag4 = DdagChainR[4, sP2, omegaSchw, mAz, 0, lambdaSchw, 5.0];
myTest["D†₂⁴R numeric", NumericQ[ddag4], True];
Print["  D†₂⁴R(5) = ", ddag4];

delta5 = KerrDelta[5.0, 0];
psi4Radial = (1/32) (delta5^4 / 5.0^4) ddag4;
Print["  Ψ₄ radial = (1/32)(Δ⁴/r⁴)D†₂⁴R = ", psi4Radial];
myTest["Ψ₄ radial is finite", Abs[psi4Radial] < 10^20, True];

(* D†₂⁶ R — needed for source term *)
ddag6 = DdagChainR[6, sP2, omegaSchw, mAz, 0, lambdaSchw, 5.0];
myTest["D†₂⁶R numeric", NumericQ[ddag6], True];
myTest["D†₂⁶R finite", Abs[ddag6] < 10^30, True];
Print["  D†₂⁶R(5) = ", ddag6, " |D†₂⁶R| = ", Abs[ddag6]];

(* Kerr D†₂ⁿR *)
Print["--- T4 Kerr: DdagChainR ---"];
ddagKerr0 = DdagChainR[0, sP2, omegaKerr, mAz, aKerr, lambdaKerr, 5.0];
myTest["Kerr D†₂⁰R numeric", NumericQ[ddagKerr0], True];

ddagKerr4 = DdagChainR[4, sP2, omegaKerr, mAz, aKerr, lambdaKerr, 5.0];
myTest["Kerr D†₂⁴R numeric", NumericQ[ddagKerr4], True];
Print["  Kerr D†₂⁴R(5) = ", ddagKerr4];

(* === Summary === *)
Print["\nPassed: ", passed, "/", total, "\n"];
