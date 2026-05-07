(* Plan 2 M0 T0.2: Load BHPT Teukolsky bypassing paclet checks *)

baseDir = Directory[];
teukDir = FileNameJoin[{baseDir, "refs", "Teukolsky"}];
swhDir = FileNameJoin[{baseDir, "refs", "SpinWeightedSpheroidalHarmonics"}];
qnmDir = FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}];

AppendTo[$Path, teukDir];
AppendTo[$Path, swhDir];
AppendTo[$Path, qnmDir];

(* Load SWSH first (dependency) *)
Print["Loading SpinWeightedSpheroidalHarmonics..."];
Quiet[Get[FileNameJoin[{swhDir, "Kernel", "SpinWeightedSpheroidalHarmonics.m"}]]];
Print["  Loaded. Testing: SpinWeightedSpheroidalEigenvalue[-2,2,2,0.5*0.5] = ",
  SpinWeightedSpheroidalEigenvalue[-2, 2, 2, 0.25]];

(* Load Teukolsky MST components directly *)
Print["\nLoading Teukolsky MST..."];
Block[{MST`$MasterFunction = "Teukolsky"},
  Quiet[Get[FileNameJoin[{teukDir, "Kernel", "MST", "RenormalizedAngularMomentum.m"}]]];
  Quiet[Get[FileNameJoin[{teukDir, "Kernel", "MST", "MST.m"}]]];
];
Print["  MST loaded"];

(* Load TeukolskyRadial *)
Print["Loading TeukolskyRadial..."];
Quiet[Get[FileNameJoin[{teukDir, "Kernel", "TeukolskyRadial.m"}]]];
Print["  TeukolskyRadial loaded"];

(* Test: Schwarzschild at WP=50 *)
Print["\n=== Test: Schwarzschild at WP=50 ==="];
omS = SetPrecision[3736716844180403/10000000000000000 - 8896231568893573/100000000000000000 I, 50];
Print["omega precision: ", Precision[omS]];

trfS = Quiet[TeukolskyRadial[-2, 2, 2, 0, omS, WorkingPrecision -> 50]];
Print["Result type: ", Head[trfS]];
If[Head[trfS] === Association,
  tIn = trfS["In"];
  rv = tIn[5];
  Print["|R_In(5)| = ", Abs[rv]];
  Print["Precision = ", Precision[rv]];
,
  Print["Failed. Trying direct MST..."];
];

(* Test: RenormalizedAngularMomentum *)
Print["\n=== Test: RenormalizedAngularMomentum ==="];
nuVal = Quiet[RenormalizedAngularMomentum[-2, 2, 2, 0, omS]];
Print["nu = ", nuVal];
Print["Precision[nu] = ", Precision[nuVal]];

(* Test: Kerr a=0.5 *)
Print["\n=== Test: Kerr a=0.5 at WP=50 ==="];
omK = SetPrecision[5466633315068522/10000000000000000 - 920366456127068/10000000000000000 I, 50];
aK = SetPrecision[1/2, 100];
Print["omega_Kerr precision: ", Precision[omK]];

nuKerr = Quiet[RenormalizedAngularMomentum[-2, 2, 2, aK, omK]];
Print["nu_Kerr = ", nuKerr];
Print["Precision[nu_Kerr] = ", Precision[nuKerr]];

If[NumericQ[nuKerr],
  trfK = Quiet[TeukolskyRadial[-2, 2, 2, aK, omK, WorkingPrecision -> 50]];
  Print["Kerr TRF type: ", Head[trfK]];
  If[Head[trfK] === Association,
    tKIn = trfK["In"];
    rvK = tKIn[5];
    Print["|R_In(5)| Kerr = ", Abs[rvK]];
    Print["Precision = ", Precision[rvK]];
  ];
,
  Print["nu computation failed"];
];

Print["\n=== Done ==="];
