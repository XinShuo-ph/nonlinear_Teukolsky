(* Test: StableDdagArray and source term *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "packages"}]];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["HighPrecQNM`"];
Needs["SourceTerm`"];
Get[FileNameJoin[{baseDir, "tests", "qnm_hp_value.m"}]];

passed = 0; failed = 0; total = 0;
testResult[name_, cond_] := (total++; If[cond, passed++; Print["  PASS: ", name], failed++; Print["  FAIL: ", name]]);

s = -2; l = 2; m = 2;
wp = 50;
omHP = SetPrecision[omegaHP220, wp];
AlmHP = SetPrecision[l(l + 1) - s(s - 1), wp];

(* === T1: StableDdagArray at real r=5 === *)
Print["=== Test 1: StableDdagArray at r=5 (Schwarzschild) ==="];

ddagArr = StableDdagArray[omHP, s, l, m, 0, AlmHP, SetPrecision[5, wp], 3, 200, wp];
testResult["Returns 4 elements", Length[ddagArr] == 4];
testResult["R(5) is numeric", NumericQ[ddagArr[[1]]]];
testResult["D†₂R(5) is numeric", NumericQ[ddagArr[[2]]]];
testResult["D†₂²R(5) is numeric", NumericQ[ddagArr[[3]]]];
testResult["D†₂³R(5) is numeric", NumericQ[ddagArr[[4]]]];

Print["  R(5)     = ", N[ddagArr[[1]], 10]];
Print["  D†₂R(5)  = ", N[ddagArr[[2]], 10]];
Print["  D†₂²R(5) = ", N[ddagArr[[3]], 10]];
Print["  D†₂³R(5) = ", N[ddagArr[[4]], 10]];

(* === T2: StableDdagArray at complex r=3-5i === *)
Print["\n=== Test 2: StableDdagArray at r=3-5i ==="];

rC = SetPrecision[3 - 5 I, wp];
ddagArrC = StableDdagArray[omHP, s, l, m, 0, AlmHP, rC, 2, 200, wp];
testResult["R(3-5i) is numeric", NumericQ[ddagArrC[[1]]]];
testResult["D†₂R(3-5i) is numeric", NumericQ[ddagArrC[[2]]]];
testResult["D†₂²R(3-5i) is numeric", NumericQ[ddagArrC[[3]]]];
Print["  R(3-5i)     = ", N[ddagArrC[[1]], 8]];
Print["  D†₂R(3-5i)  = ", N[ddagArrC[[2]], 8]];
Print["  D†₂²R(3-5i) = ", N[ddagArrC[[3]], 8]];

(* === T3: Consistency check — compare R from StableDdagArray with LeaverSeriesComplex === *)
Print["\n=== Test 3: R(5) consistency check ==="];

R5direct = LeaverSeriesComplex[omHP, s, l, m, 0, AlmHP, SetPrecision[5, wp], 200, "Method" -> "Backward", "WorkingPrecision" -> wp];
R5ddag = ddagArr[[1]];
relDiff = Abs[N[R5direct - R5ddag]] / Abs[N[R5direct]];
testResult["StableDdagArray R = LeaverSeries R to 10+ digits", relDiff < 10^(-10)];
Print["  Relative diff: ", ScientificForm[relDiff, 3]];

(* === T4: Source Q(r) at r=5 === *)
Print["\n=== Test 4: Source Q(5) Schwarzschild ==="];

Q5 = SourceQSchwarzschild[omHP, l, m, AlmHP, SetPrecision[5, wp], wp];
testResult["Q(5) is numeric", NumericQ[Q5]];
testResult["Q(5) is finite", Abs[N[Q5]] < 10^20];
Print["  Q(5) = ", N[Q5, 8]];

(* === T5: Source Q(r) at complex r=3-5i === *)
Print["\n=== Test 5: Source Q(3-5i) Schwarzschild ==="];

QC = SourceQSchwarzschild[omHP, l, m, AlmHP, rC, wp];
testResult["Q(3-5i) is numeric", NumericQ[QC]];
testResult["Q(3-5i) is finite", Abs[N[QC]] < 10^20];
Print["  Q(3-5i) = ", N[QC, 8]];

(* === Summary === *)
Print["\n============================="];
Print["Tests: ", total, " total, ", passed, " passed, ", failed, " failed"];
If[failed > 0, Print["*** SOME TESTS FAILED ***"], Print["All tests passed!"]];
