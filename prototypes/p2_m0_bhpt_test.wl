(* Plan 2 M0: Test BHPT packages for precision capabilities *)
(* Rule 4: Kill zombies before running *)
(* Rule 9: Log expected vs actual for every result *)

Print["=== T0.2: BHPT Teukolsky MST Test ==="];
Print[""];

(* Load BHPT Teukolsky *)
AppendTo[$Path, FileNameJoin[{Directory[], "refs", "Teukolsky"}]];
Quiet[Needs["Teukolsky`"], {General::compat}];
Print["Teukolsky package loaded: ", Context["TeukolskyRadial"]];

(* Test 1: Schwarzschild R(r) at machine precision *)
Print["\n--- Test 1: Schwarzschild R(r) at MachinePrecision ---"];
omega0 = 0.3736716844180403 - 0.08896231568893573 I;
lambda0 = 4; (* s=-2, l=2 Schwarzschild eigenvalue: l(l+1)-s(s+1) = 6-6 = 0... no, it's (l-1)(l+2)-s(s-1) hmm *)
(* Actually for s=-2, l=2: lambda = l(l+1) - s(s+1) = 6 - 6 = 0... let's use SpheroidalEigenvalue *)
lambda0schw = SpheroidalEigenvalue[-2, 2, 0]; (* a*omega = 0 for Schwarzschild *)
Print["SpheroidalEigenvalue[-2, 2, 0] = ", lambda0schw];

Block[{$MessageList = {}},
  trfSchw = Quiet[TeukolskyRadial[-2, 2, 2, 0, omega0], {TeukolskyRadial::precw}];
];
Print["Schwarzschild TRF type: ", Head[trfSchw]];
If[Head[trfSchw] === Association,
  Print["Keys: ", Keys[trfSchw]];
  trfIn = trfSchw["In"];
  Print["|R_In(5)| = ", Abs[trfIn[5]]];
  Print["Precision[R_In(5)] = ", Precision[trfIn[5]]];
];

(* Test 2: Schwarzschild at WorkingPrecision -> 50 *)
Print["\n--- Test 2: Schwarzschild at WP=50 ---"];
omega0hp = SetPrecision[omega0, 50];
Print["Input omega precision: ", Precision[omega0hp]];
Block[{$MessageList = {}},
  trfSchw50 = Quiet[TeukolskyRadial[-2, 2, 2, 0, omega0hp, WorkingPrecision -> 50]];
];
If[Head[trfSchw50] === Association,
  trfIn50 = trfSchw50["In"];
  rval50 = trfIn50[5];
  Print["|R_In(5)| at WP=50 = ", Abs[rval50]];
  Print["Precision[R_In(5)] = ", Precision[rval50]];
,
  Print["Failed: ", trfSchw50];
];

(* Test 3: Kerr a=0.5 at machine precision *)
Print["\n--- Test 3: Kerr a=0.5 at MachinePrecision ---"];
(* Load BHPT QNM for seed *)
AppendTo[$Path, FileNameJoin[{Directory[], "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"], {General::compat}];

omegaKerr = Quiet[QuasiNormalMode[-2, 2, 2, 0, 0.5]];
Print["Kerr QNM (s=-2, l=2, m=2, n=0, a=0.5):"];
Print["  omega = ", omegaKerr];
Print["  Precision = ", Precision[omegaKerr]];

If[NumericQ[omegaKerr] && omegaKerr != 0,
  Block[{$MessageList = {}},
    trfKerr = Quiet[TeukolskyRadial[-2, 2, 2, 0.5, omegaKerr]];
  ];
  If[Head[trfKerr] === Association,
    trfKerrIn = trfKerr["In"];
    Print["|R_In(5)| Kerr = ", Abs[trfKerrIn[5]]];
    Print["Precision = ", Precision[trfKerrIn[5]]];
  ,
    Print["Kerr TRF failed: ", Head[trfKerr]];
  ];
,
  Print["QNM returned invalid: ", omegaKerr];
];

(* Test 4: Kerr a=0.5 at WorkingPrecision -> 50 *)
Print["\n--- Test 4: Kerr a=0.5 at WP=50 ---"];
If[NumericQ[omegaKerr] && omegaKerr != 0,
  omegaKerrHP = SetPrecision[omegaKerr, 50];
  aHP = SetPrecision[1/2, 50];
  Print["Input omega precision: ", Precision[omegaKerrHP]];
  Print["Input a precision: ", Precision[aHP]];
  Block[{$MessageList = {}},
    trfKerr50 = Quiet[TeukolskyRadial[-2, 2, 2, aHP, omegaKerrHP, WorkingPrecision -> 50]];
  ];
  If[Head[trfKerr50] === Association,
    trfKerrIn50 = trfKerr50["In"];
    rvalK50 = trfKerrIn50[5];
    Print["|R_In(5)| Kerr at WP=50 = ", Abs[rvalK50]];
    Print["Precision[R_In(5)] = ", Precision[rvalK50]];
  ,
    Print["Kerr WP=50 failed: ", Head[trfKerr50]];
  ];
,
  Print["Skipped: no valid Kerr QNM"];
];

(* Test 5: QNM precision survey *)
Print["\n--- Test 5: QNM Precision Survey ---"];
Do[
  omTest = Quiet[QuasiNormalMode[-2, 2, 2, 0, aval]];
  Print["a=", aval, ": omega=", omTest, " Precision=", Precision[omTest]];
, {aval, {0, 0.1, 0.3, 0.5, 0.7, 0.9}}];

(* Test 6: High-precision Schwarzschild QNM from file *)
Print["\n--- Test 6: Load HP Schwarzschild QNM ---"];
If[FileExistsQ["tests/qnm_hp_value.m"],
  Get["tests/qnm_hp_value.m"];
  If[ValueQ[omegaHP220],
    Print["HP QNM loaded, Precision = ", Precision[omegaHP220]];
    Print["First 20 digits: ", N[omegaHP220, 20]];
  ,
    Print["File loaded but omegaHP220 not defined"];
    Print["Names in context: ", Names["Global`omega*"]];
  ];
,
  Print["File not found: tests/qnm_hp_value.m"];
];

Print["\n=== M0 Tests Complete ==="];
