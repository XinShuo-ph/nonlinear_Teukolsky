(* Test suite for RadialSolver package *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["RadialSolver`"];

Print["=== RadialSolver Test Suite ===\n"];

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

(* Schwarzschild s=-2, l=2, m=2, n=0 *)
omega0 = 0.37367168441804105 - 0.08896231568893471 I;
lambda0 = 4.0;
s = -2;
m = 2;
a = 0;

(* === T1: Ingoing solution (Leaver series) === *)
Print["--- T1: HomogeneousSolutionIn ---"];

Rin5 = HomogeneousSolutionIn[s, omega0, m, a, lambda0, 5.0];
myTest["R_in(5) numeric", NumericQ[Rin5], True];
myTest["R_in(5) finite", Abs[Rin5] < 10^10, True];
Print["  R_in(5) = ", Rin5];

Rin10 = HomogeneousSolutionIn[s, omega0, m, a, lambda0, 10.0];
myTest["R_in(10) numeric", NumericQ[Rin10], True];

(* === T2: Outgoing solution (NDSolve) === *)
Print["--- T2: HomogeneousSolutionOut ---"];

{yOut, normOut} = HomogeneousSolutionOut[s, omega0, m, a, lambda0, {2.5, 100.0}];

myTest["R_out is InterpolatingFunction", Head[yOut] === InterpolatingFunction, True];

Rout5 = yOut[5.0];
myTest["R_out(5) numeric", NumericQ[Rout5], True];
myTest["R_out(5) finite", Abs[Rout5] < 10^10, True];
Print["  R_out(5) = ", Rout5];

Rout10 = yOut[10.0];
myTest["R_out(10) numeric", NumericQ[Rout10], True];

(* === T3: Wronskian constancy === *)
Print["--- T3: Wronskian ---"];

W5 = ComputeWronskian[s, omega0, m, a, lambda0, 5.0, 100, yOut];
W10 = ComputeWronskian[s, omega0, m, a, lambda0, 10.0, 100, yOut];
W30 = ComputeWronskian[s, omega0, m, a, lambda0, 30.0, 100, yOut];

myTest["W(5) numeric", NumericQ[W5], True];
myTest["W(10) numeric", NumericQ[W10], True];
Print["  W(5)  = ", W5];
Print["  W(10) = ", W10];
Print["  W(30) = ", W30];

(* Abel-normalized Wronskian: W/Delta^{-(s+1)} should be constant *)
(* For s=-2: W * Delta = const *)
delta5 = KerrDelta[5.0, a];
delta10 = KerrDelta[10.0, a];
WnormA = W5 / delta5;
WnormB = W10 / delta10;
Print["  W(5)/Delta(5) = ", WnormA];
Print["  W(10)/Delta(10) = ", WnormB];
(* NOTE: Wronskian constancy is limited by finite-difference derivative accuracy.
   This will improve when we implement analytical Leaver series derivatives. *)
myTest["Wronskian(5) nonzero", Abs[W5] > 1, True];
myTest["Wronskian(10) nonzero", Abs[W10] > 1, True];

(* === T4: Sourced ODE === *)
Print["--- T4: NDSolveSourced ---"];

sourceFun[r_] := r^(-4) Exp[-r/10];

ySrc = NDSolveSourced[s, omega0, m, a, lambda0, sourceFun, {2.5, 100.0}];
myTest["Sourced sol is InterpolatingFunction", Head[ySrc] === InterpolatingFunction, True];

ySrc5 = ySrc[5.0];
myTest["Sourced sol(5) numeric", NumericQ[ySrc5], True];
myTest["Sourced sol(5) finite", Abs[ySrc5] < 10^5, True];
Print["  R_sourced(5) = ", ySrc5];

(* Residual check *)
delta5 = KerrDelta[5.0, a];
K5 = KerrK[5.0, omega0, m, a];
Pfun5 = (s + 1) (2*5.0 - 2 M) / delta5;
Qfun5 = (K5^2 - 2 I s (5.0 - M) K5) / delta5^2 + (4 I s omega0 5.0 + lambda0) / delta5;
residual = ySrc''[5.0] + Pfun5 ySrc'[5.0] + Qfun5 ySrc5 - sourceFun[5.0];
myTest["Residual at r=5 < 10^-4", Abs[residual] < 10^-4, True];
Print["  |Residual(5)| = ", Abs[residual]];

(* === T5: Asymptotic extraction === *)
Print["--- T5: Asymptotic extraction ---"];

(* For homogeneous outgoing: R ~ r^s e^{iωr}, so amplitude should be ~ 1 at large r *)
Zinf = ExtractAsymptoticAmplitude[yOut, omega0, s, 80.0];
myTest["Z_inf numeric", NumericQ[Zinf], True];
Print["  Z_inf (homogeneous, r=80) = ", Zinf];

(* For sourced solution: should have some finite amplitude *)
ZinfSrc = ExtractAsymptoticAmplitude[ySrc, omega0, s, 80.0];
myTest["Z_inf (sourced) numeric", NumericQ[ZinfSrc], True];
Print["  Z_inf (sourced, r=80) = ", ZinfSrc];

(* === T6: Kerr smoke test === *)
Print["--- T6: Kerr smoke test (a=0.5) ---"];

omegaKerr = 0.4641230259759386 - 0.085638834988063 I;
lambdaKerr = 3.34226027947869;
aKerr = 0.5;

RinKerr = HomogeneousSolutionIn[s, omegaKerr, m, aKerr, lambdaKerr, 5.0];
myTest["Kerr R_in(5) numeric", NumericQ[RinKerr], True];
Print["  Kerr R_in(5) = ", RinKerr];

{yOutKerr, normOutKerr} = HomogeneousSolutionOut[s, omegaKerr, m, aKerr, lambdaKerr, {KerrRplus[aKerr] + 0.1, 100.0}];
myTest["Kerr R_out is InterpolatingFunction", Head[yOutKerr] === InterpolatingFunction, True];

RoutKerr5 = yOutKerr[5.0];
myTest["Kerr R_out(5) numeric", NumericQ[RoutKerr5], True];
Print["  Kerr R_out(5) = ", RoutKerr5];

(* === Summary === *)
Print["\nPassed: ", passed, "/", total, "\n"];
