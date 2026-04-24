(* run_all_tests.wl — Run all test files and report results *)

Module[{testDir, testFiles, allPassed = True, results = {}},
  testDir = DirectoryName[$InputFileName];
  testFiles = {
    "test_kerr_geometry.wl",
    "test_newman_penrose.wl",
    "test_teukolsky.wl",
    "test_harmonics.wl",
    "test_hertz.wl",
    "test_integration.wl"
  };
  
  Print["========================================"];
  Print["  Running Full Test Suite"];
  Print["========================================"];
  Print[];
  
  Do[
    Module[{path, proc, exitCode, output, timing},
      path = FileNameJoin[{testDir, file}];
      Print["--- ", file, " ---"];
      timing = AbsoluteTiming[
        proc = RunProcess[{"wolframscript", "-file", path}];
      ];
      exitCode = proc["ExitCode"];
      output = proc["StandardOutput"];
      Print[output];
      If[exitCode != 0,
        allPassed = False;
        Print["  ** FAILED (exit code ", exitCode, ") **"];
        If[proc["StandardError"] != "", Print["  stderr: ", proc["StandardError"]]];
      ];
      AppendTo[results, {file, exitCode, timing[[1]]}];
    ],
    {file, testFiles}
  ];
  
  Print["========================================"];
  Print["  Summary"];
  Print["========================================"];
  Do[
    Print[
      If[r[[2]] == 0, "  PASS", "  FAIL"],
      "  ", r[[1]],
      "  (", Round[r[[3]], 0.1], "s)"
    ],
    {r, results}
  ];
  Print[];
  
  Module[{nPass, nFail},
    nPass = Count[results, {_, 0, _}];
    nFail = Length[results] - nPass;
    Print["  ", nPass, "/", Length[results], " test files passed"];
    If[nFail > 0, Print["  ", nFail, " test files FAILED"]];
  ];
  Print["========================================"];
  
  If[!allPassed, Exit[1]];
];
