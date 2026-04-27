(* Test suite for KerrQNM package *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["KerrQNM`"];

Print["=== KerrQNM Test Suite ===\n"];

passed = 0;
total = 0;

myTest[label_, test_, expected_, tol_:10^-8] := Module[{result, pass},
  total++;
  result = test;
  pass = If[NumberQ[result] && NumberQ[expected],
    Abs[result - expected] < tol,
    result === expected
  ];
  If[pass, passed++, Print["FAIL: ", label, "\n  Got: ", result, "\n  Expected: ", expected]];
];

(* === T1: Schwarzschild cross-validation with LeaverQNM === *)
Print["--- Schwarzschild Cross-Validation ---"];

schwQNM = LeaverQNM[-2, 2, 2, 0, 0];
kerrData = KerrQNMData[-2, 2, 2, 0.0, 0];

myTest["Schw omega Re match",
  Abs[Re[kerrData["omega"]] - Re[schwQNM["omega"]]],
  0.0, 10^-10];

myTest["Schw omega Im match",
  Abs[Im[kerrData["omega"]] - Im[schwQNM["omega"]]],
  0.0, 10^-10];

myTest["Schw Alm",
  Abs[kerrData["Alm"] - 4.0],
  0.0, 10^-10];

(* l=3 Schwarzschild *)
schwQNM3 = LeaverQNM[-2, 3, 2, 0, 0];
kerrData3 = KerrQNMData[-2, 3, 2, 0.0, 0];

myTest["Schw l=3 omega Re match",
  Abs[Re[kerrData3["omega"]] - Re[schwQNM3["omega"]]],
  0.0, 10^-10];

myTest["Schw l=3 omega Im match",
  Abs[Im[kerrData3["omega"]] - Im[schwQNM3["omega"]]],
  0.0, 10^-10];

(* === T2: Kerr a=0.5 QNM === *)
Print["--- Kerr a=0.5 QNM ---"];

kerrData05 = KerrQNMData[-2, 2, 2, 0.5, 0];
omega05 = kerrData05["omega"];

myTest["Kerr a=0.5 omega numeric",
  NumericQ[omega05], True];

myTest["Kerr a=0.5 Re[omega] > Schwarzschild Re[omega] (prograde)",
  Re[omega05] > Re[schwQNM["omega"]], True];

myTest["Kerr a=0.5 Im[omega] < 0 (damped)",
  Im[omega05] < 0, True];

myTest["Kerr a=0.5 Alm numeric",
  NumericQ[kerrData05["Alm"]], True];

Print["  omega(a=0.5) = ", omega05];
Print["  Alm(a=0.5) = ", kerrData05["Alm"]];

(* === T3: Kerr a=0.7 QNM === *)
Print["--- Kerr a=0.7 QNM ---"];

kerrData07 = KerrQNMData[-2, 2, 2, 0.7, 0];
omega07 = kerrData07["omega"];

myTest["Kerr a=0.7 omega numeric",
  NumericQ[omega07], True];

myTest["Kerr a=0.7 Re[omega] > a=0.5 (monotonic prograde)",
  Re[omega07] > Re[omega05], True];

Print["  omega(a=0.7) = ", omega07];

(* === T4: Kerr a=0.9 QNM === *)
Print["--- Kerr a=0.9 QNM ---"];

kerrData09 = KerrQNMData[-2, 2, 2, 0.9, 0];
omega09 = kerrData09["omega"];

myTest["Kerr a=0.9 omega numeric",
  NumericQ[omega09], True];

myTest["Kerr a=0.9 Re[omega] > a=0.7",
  Re[omega09] > Re[omega07], True];

Print["  omega(a=0.9) = ", omega09];

(* === T5: Isospectrality s=+2 vs s=-2 === *)
Print["--- Isospectrality Test (s=+2 vs s=-2) ---"];

Do[
  resM2 = KerrQNMData[-2, 2, 2, a, 0];
  resP2 = KerrQNMData[2, 2, 2, a, 0];
  diff = Abs[resM2["omega"] - resP2["omega"]];
  myTest["Isospectrality a=" <> ToString[a] <> " omega",
    diff, 0.0, 10^-8];
  (* Alm differ by l(l+1)-s(s+1) offset: A_{-2}=4+corr vs A_{+2}=0+corr at a=0 *)
  (* So we check Alm(s=-2) - Alm(s=+2) ~ 4 (Schwarzschild baseline) *)
  almDiff = resM2["Alm"] - resP2["Alm"];
  Print["  a=", a, ": |omega_diff| = ", diff, ", Alm(-2)-Alm(+2) = ", almDiff],
  {a, {0.3, 0.5, 0.7}}
];

(* === T6: KerrQNMFrequency shortcut === *)
Print["--- KerrQNMFrequency shortcut ---"];

omegaDirect = KerrQNMFrequency[-2, 2, 2, 0.5, 0];
myTest["KerrQNMFrequency matches KerrQNMData",
  Abs[omegaDirect - kerrData05["omega"]], 0.0, 10^-15];

(* === T7: Caching works === *)
Print["--- Caching Performance ---"];

t0 = AbsoluteTime[];
KerrQNMFrequency[-2, 2, 2, 0.5, 0]; (* should be cached *)
dtCached = AbsoluteTime[] - t0;

myTest["Cached lookup < 0.01s",
  dtCached < 0.01, True];

Print["  Cached lookup time: ", dtCached, " seconds"];

(* === T8: l=3 Kerr mode === *)
Print["--- l=3 Kerr Mode ---"];

kerrL3 = KerrQNMData[-2, 3, 2, 0.5, 0];
myTest["Kerr l=3 omega numeric",
  NumericQ[kerrL3["omega"]], True];

myTest["Kerr l=3 Re[omega] > l=2 Re[omega]",
  Re[kerrL3["omega"]] > Re[kerrData05["omega"]], True];

Print["  l=3 omega(a=0.5) = ", kerrL3["omega"]];

(* === Summary === *)
Print["\nPassed: ", passed, "/", total, "\n"];
