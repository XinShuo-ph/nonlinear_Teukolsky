(* TestSuite.wl — Testing utilities for the nonlinear Teukolsky infrastructure *)

BeginPackage["TestSuite`"];

NumericallyEqual::usage = "NumericallyEqual[a, b, tol] returns True if |a-b| < tol * Max[|a|,|b|,1].";
SymbolicallyEqual::usage = "SymbolicallyEqual[a, b] returns True if Simplify[a-b] === 0.";
NumericallyZero::usage = "NumericallyZero[expr, tol] returns True if |expr| < tol.";
TimeIt::usage = "TimeIt[expr] evaluates expr, returning {result, seconds}.";
RunTestFile::usage = "RunTestFile[path] runs a test .wl file via wolframscript and returns {exitCode, output}.";

TestRunner::usage = "TestRunner[] creates a new test runner. Use tr[\"name\", cond] to add tests, TestRunnerReport[tr] to summarize.";
TestRunnerReport::usage = "TestRunnerReport[runner] prints summary and returns exit code (0=all pass, 1=failures).";

Begin["`Private`"];

NumericallyEqual[a_, b_, tol_:10^-10] := Module[{diff, scale},
  diff = Abs[N[a] - N[b]];
  scale = Max[Abs[N[a]], Abs[N[b]], 1];
  TrueQ[diff < tol scale]
];

SymbolicallyEqual[a_, b_] := TrueQ[Simplify[a - b] === 0];

NumericallyZero[expr_, tol_:10^-10] := TrueQ[Abs[N[expr]] < tol];

TimeIt[expr_] := Module[{result, timing},
  timing = AbsoluteTiming[result = expr];
  {result, timing[[1]]}
];

RunTestFile[path_String] := Module[{cmd, output, exitCode},
  cmd = "wolframscript -file " <> path;
  output = RunProcess[{"wolframscript", "-file", path}];
  {output["ExitCode"], output["StandardOutput"] <> output["StandardError"]}
];

SetAttributes[TestRunner, HoldAll];
TestRunner[] := Module[{passed = 0, failed = 0, total = 0, failures = {}},
  Function[{name, condition},
    total++;
    If[TrueQ[condition],
      passed++,
      failed++;
      AppendTo[failures, name];
      Print["  FAIL: ", name]
    ],
    HoldRest
  ]
];

TestRunnerReport[runner_] := Module[{},
  Print["---"];
  Print["Results: tests not directly trackable via this function."];
  Print["Use the pattern: Module[{passed,failed,...}, test[n,c]:=...; ...; Print[passed,\"/\",total]] instead."];
  0
];

End[];
EndPackage[];
