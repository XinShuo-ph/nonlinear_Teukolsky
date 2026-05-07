(* Test: SecondOrderSolver package — Schwarzschild excitation factor *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "packages"}]];
Needs["SecondOrderSolver`"];

Get[FileNameJoin[{baseDir, "tests", "qnm_hp_value.m"}]];

passed = 0; failed = 0; total = 0;
testResult[name_, cond_] := (total++; If[cond, passed++; Print["  PASS: ", name], failed++; Print["  FAIL: ", name]]);

(* === T1: Schwarzschild (2,2)->(4,4) at wp=50 (fast) === *)
Print["=== Test 1: Schwarzschild (2,2)->(4,4) at wp=50 ==="];
t0 = AbsoluteTime[];
Quiet[
  res = ExcitationFactor[omegaHP220, 2, 2, 4, "WorkingPrecision" -> 50, "Verbose" -> True],
  {NDSolve::precw, NIntegrate::slwcon, NIntegrate::eincr, General::stop}
];
dt = Round[AbsoluteTime[] - t0, 0.1];
Print["  Time: ", dt, "s"];

testResult["Returns Association", AssociationQ[res]];
testResult["Has xi key", KeyExistsQ[res, "xi"]];
testResult["Has absXi key", KeyExistsQ[res, "absXi"]];
testResult["|xi| is numeric", NumericQ[res["absXi"]]];
testResult["|xi| ~ 0.137 (within 1%)", Abs[res["absXi"] - 0.137]/0.137 < 0.01];
testResult["|E1| ~ |E2| (matching consistency)", Abs[Abs[res["E1"]] - Abs[res["E2"]]]/Abs[res["E1"]] < 0.01];

Print["  |xi_{44}| = ", res["absXi"]];
Print["  Expected: 0.137"];
Print["  Relative error: ", N[100 Abs[res["absXi"] - 0.137]/0.137, 4], "%"];
Print["  Diagnostics: ", res["diagnostics"]];

(* === Summary === *)
Print["\n============================="];
Print["Tests: ", total, " total, ", passed, " passed, ", failed, " failed"];
If[failed > 0, Print["*** SOME TESTS FAILED ***"], Print["All tests passed!"]];
