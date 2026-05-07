(* Test: Leaver series and radial Teukolsky solutions *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "packages"}]];
Needs["KerrGeometry`"];
Needs["TeukolskyEquation`"];
Needs["HighPrecQNM`"];
Get[FileNameJoin[{baseDir, "tests", "qnm_hp_value.m"}]];

passed = 0; failed = 0; total = 0;
testResult[name_, cond_] := (total++; If[cond, passed++; Print["  PASS: ", name], failed++; Print["  FAIL: ", name]]);

s = -2; l = 2; m = 2;
wp = 60;

(* === T1: WorkingPrecision QNM === *)
Print["=== Test 1: LeaverQNM with WorkingPrecision ==="];

qnmSchwHP = LeaverQNM[-2, 2, 2, 0, 0, "WorkingPrecision" -> 60];
omHP = qnmSchwHP["omega"];
testResult["HP Schwarzschild QNM numeric", NumericQ[omHP]];
testResult["HP Schwarzschild Precision >= 50", Precision[omHP] >= 50];
diff = Abs[N[omHP, 50] - N[omegaHP220, 50]];
testResult["HP Schwarzschild agrees with reference", diff < 10^(-30)];
Print["  diff = ", ScientificForm[diff, 3]];

(* === T2: Forward Leaver coefficients with HP omega ===  *)
(* Key finding: forward recurrence is ALWAYS unstable for the minimal solution. *)
(* Even at 60-digit precision, it diverges for N>~100 terms. *)
(* Use backward recurrence for production use. *)
Print["\n=== Test 2: Forward Leaver (HP omega, 50 terms) ==="];

omHPSchw = SetPrecision[omegaHP220, wp];
AlmSchw = SetPrecision[l(l + 1) - s(s - 1), wp];

coeffsFwd50 = LeaverCoefficients[omHPSchw, s, l, m, 0, AlmSchw, 50, "Method" -> "Forward", "WorkingPrecision" -> wp];
testResult["Forward 50 terms computed", Length[coeffsFwd50] == 50];
lastFwd50 = Abs[N[coeffsFwd50[[-1]]]];
testResult["Forward 50 terms small-ish: |a_49| < 10", lastFwd50 < 10];
Print["  |a_49| = ", ScientificForm[lastFwd50, 3]];

(* Forward with 200 terms: expected to diverge even at HP *)
Print["\n--- Forward 200 terms: divergence expected ---"];
coeffsFwd200 = LeaverCoefficients[omHPSchw, s, l, m, 0, AlmSchw, 200, "Method" -> "Forward", "WorkingPrecision" -> wp];
lastFwd200 = Abs[N[coeffsFwd200[[-1]]]];
testResult["Forward 200 terms diverges: |a_199| > 1", lastFwd200 > 1];
Print["  |a_199| (HP, forward) = ", ScientificForm[lastFwd200, 3]];

(* === T3: Backward Leaver always converges === *)
Print["\n=== Test 3: Backward Leaver (MP omega) ==="];

omMP = N[omegaHP220];
AlmMP = N[l(l + 1) - s(s - 1)];
coeffsBwd = Quiet[LeaverCoefficients[omMP, s, l, m, 0, AlmMP, 200, "Method" -> "Backward"]];
lastBwd = Abs[N[coeffsBwd[[-1]]]];
testResult["Backward converges: |a_199| < 0.01", lastBwd < 0.01];
Print["  |a_199| (MP, backward) = ", ScientificForm[lastBwd, 3]];

(* Backward with HP omega *)
coeffsBwdHP = Quiet[LeaverCoefficients[omHPSchw, s, l, m, 0, AlmSchw, 200, "Method" -> "Backward", "WorkingPrecision" -> wp]];
lastBwdHP = Abs[N[coeffsBwdHP[[-1]]]];
testResult["Backward HP converges: |a_199| < 0.01", lastBwdHP < 0.01];
Print["  |a_199| (HP, backward) = ", ScientificForm[lastBwdHP, 3]];

(* === T4: Backward HP vs MP coefficient ratio consistency === *)
Print["\n=== Test 4: Backward HP vs MP ratio stability ==="];
maxRatioDev = 0;
Do[
  If[Abs[N[coeffsBwd[[i]]]] > 10^(-20) && Abs[N[coeffsBwdHP[[i]]]] > 10^(-20),
    ratio = Abs[N[coeffsBwdHP[[i]]/coeffsBwd[[i]]]];
    dev = Abs[ratio - 1];
    If[dev > maxRatioDev, maxRatioDev = dev];
  ];
, {i, 1, Min[50, Length[coeffsBwd], Length[coeffsBwdHP]]}];
testResult["HP and MP backward agree to 10+ digits", maxRatioDev < 10^(-10)];
Print["  Max |ratio - 1|: ", ScientificForm[maxRatioDev, 3]];

(* === T5: Leaver series evaluation (backward, HP omega) === *)
Print["\n=== Test 5: Leaver series R(r) at r=3 ==="];

Rval = LeaverSeriesComplex[omHPSchw, s, l, m, 0, AlmSchw, SetPrecision[3, wp], 200, "Method" -> "Backward", "WorkingPrecision" -> wp];
testResult["R(3) is numeric", NumericQ[Rval]];
testResult["R(3) is finite", Abs[N[Rval]] < 10^10];
Print["  R(3) = ", N[Rval, 10]];
Print["  Precision = ", Precision[Rval]];

(* === T6: Leaver series at complex r = 3-5i === *)
Print["\n=== Test 6: Leaver series R(3-5i) ==="];

rComplex = SetPrecision[3 - 5 I, wp];
RvalC = LeaverSeriesComplex[omHPSchw, s, l, m, 0, AlmSchw, rComplex, 200, "Method" -> "Backward", "WorkingPrecision" -> wp];
testResult["R(3-5i) is numeric", NumericQ[RvalC]];
Print["  R(3-5i) = ", N[RvalC, 10]];
Print["  Precision = ", Precision[RvalC]];

(* === Summary === *)
Print["\n============================="];
Print["Tests: ", total, " total, ", passed, " passed, ", failed, " failed"];
If[failed > 0, Print["*** SOME TESTS FAILED ***"], Print["All tests passed!"]];
