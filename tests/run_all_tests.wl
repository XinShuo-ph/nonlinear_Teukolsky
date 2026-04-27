(* Master test runner: executes all package test suites *)

Print["============================================"];
Print["  Nonlinear Teukolsky Infrastructure Tests  "];
Print["============================================\n"];

$testDir = DirectoryName[$InputFileName];
testFiles = {
  "test_kerr_geometry.wl",
  "test_newman_penrose.wl",
  "test_harmonics.wl",
  "test_teukolsky.wl",
  "test_hertz.wl",
  "test_kerr_qnm.wl",
  "test_teukolsky_radial.wl",
  "test_mode_coupling.wl",
  "test_radial_solver.wl",
  "test_hertz_qnm.wl",
  "test_hertz_validation.wl",
  "test_integration.wl"
};

totalPassed = 0;
totalFailed = 0;

Do[
  Print["--- Running: ", tf, " ---"];
  fullPath = FileNameJoin[{$testDir, tf}];
  If[FileExistsQ[fullPath],
    Get[fullPath];
    Print[""],
    Print["  WARNING: File not found: ", fullPath, "\n"];
    totalFailed++;
  ],
  {tf, testFiles}
];

Print["============================================"];
Print["  All test suites executed.                 "];
Print["============================================"];
