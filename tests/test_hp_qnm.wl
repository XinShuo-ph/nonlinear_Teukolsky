(* Test suite for HighPrecQNM package *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "packages"}]];
Needs["HighPrecQNM`"];
Get[FileNameJoin[{baseDir, "tests", "qnm_hp_value.m"}]];

passed = 0; failed = 0; total = 0;

testResult[name_, cond_] := Module[{},
  total++;
  If[cond,
    passed++; Print["  PASS: ", name],
    failed++; Print["  FAIL: ", name]
  ];
];

(* === T1: Schwarzschild HP QNM === *)
Print["=== Test 1: Schwarzschild QNM ==="];

om220 = SchwarzQNMHP[-2, 2, 0, 100];
testResult["s=-2,l=2,n=0 returns numeric", NumericQ[om220]];
testResult["Precision >= 50", Precision[om220] >= 50];
testResult["Re[om] > 0", Re[N[om220]] > 0];
testResult["Im[om] < 0", Im[N[om220]] < 0];

diff220 = Abs[N[om220, 50] - N[omegaHP220, 50]];
testResult["Agrees with known value to 30+ digits", diff220 < 10^(-30)];
Print["  Reference diff: ", ScientificForm[diff220, 3]];

(* === T2: Kerr HP QNM at a=0.3 === *)
Print["\n=== Test 2: Kerr QNM a=0.3 ==="];

{omK03, AlmK03} = KerrQNMHP[-2, 2, 2, 3/10, 0, 50];
testResult["Kerr a=0.3 returns numeric omega", NumericQ[omK03]];
testResult["Kerr a=0.3 returns numeric Alm", NumericQ[AlmK03]];
testResult["Re[omega] > 0 (4th quadrant)", Re[N[omK03]] > 0];
testResult["Im[omega] < 0 (4th quadrant)", Im[N[omK03]] < 0];

(* Berti et al. reference: s=-2, l=2, m=2, n=0, a=0.3 *)
bertiRef03 = 0.4195 - 0.0877 I;
diffBerti03 = Abs[N[omK03] - bertiRef03];
testResult["Agrees with Berti tables to 4 digits", diffBerti03 < 0.001];
Print["  omega = ", N[omK03, 20]];
Print["  Alm   = ", N[AlmK03, 20]];
Print["  |diff from Berti| = ", ScientificForm[diffBerti03, 3]];

(* Check Leaver residual *)
Get[FileNameJoin[{baseDir, "tests", "kerr_hp_qnms.m"}]];
ref03entry = Select[kerrHPQNMs, N[#[[1]]] == 0.3 &][[1]];
omRef03 = ref03entry[[2]];
omRef03c = If[Re[N[omRef03]] < 0, -Conjugate[omRef03], omRef03];
diffAdiabatic03 = Abs[N[omK03, 30] - N[omRef03c, 30]];
testResult["Agrees with adiabatic reference to 10+ digits", diffAdiabatic03 < 10^(-10)];
Print["  |diff from adiabatic ref| = ", ScientificForm[diffAdiabatic03, 3]];

(* === T3: Kerr HP QNM at a=0.5 === *)
Print["\n=== Test 3: Kerr QNM a=0.5 ==="];

{omK05, AlmK05} = KerrQNMHP[-2, 2, 2, 1/2, 0, 50];
testResult["Kerr a=0.5 returns numeric", NumericQ[omK05]];

bertiRef05 = 0.4641 - 0.0856 I;
diffBerti05 = Abs[N[omK05] - bertiRef05];
testResult["Agrees with Berti tables to 4 digits", diffBerti05 < 0.001];
Print["  omega = ", N[omK05, 20]];
Print["  |diff from Berti| = ", ScientificForm[diffBerti05, 3]];

(* === T4: Kerr HP QNM at a=0.7 === *)
Print["\n=== Test 4: Kerr QNM a=0.7 ==="];

{omK07, AlmK07} = KerrQNMHP[-2, 2, 2, 7/10, 0, 50];
testResult["Kerr a=0.7 returns numeric", NumericQ[omK07]];

bertiRef07 = 0.5326 - 0.0808 I;
diffBerti07 = Abs[N[omK07] - bertiRef07];
testResult["Agrees with Berti tables to 4 digits", diffBerti07 < 0.001];
Print["  omega = ", N[omK07, 20]];
Print["  |diff from Berti| = ", ScientificForm[diffBerti07, 3]];

(* === Summary === *)
Print["\n============================="];
Print["Tests: ", total, " total, ", passed, " passed, ", failed, " failed"];
If[failed > 0, Print["*** SOME TESTS FAILED ***"], Print["All tests passed!"]];
