# Wolfram Language: Testing Patterns

## VerificationTest

```mathematica
VerificationTest[
  actualExpression,
  expectedResult,
  TestID -> "descriptive_name"
]
```

## TestReport

```mathematica
(* Run a file of tests *)
report = TestReport["tests/test_kerr.wl"];
Print[report["TestsSucceededCount"], "/", report["TestsCount"], " passed"];
```

## Custom Test Utilities

### Numerical Equality with Tolerance
```mathematica
numericEqual[a_, b_, tol_:10^-10] := Abs[a - b] < tol

VerificationTest[
  numericEqual[computedValue, knownValue, 10^-8],
  True,
  TestID -> "numeric_check"
]
```

### Symbolic Equality
```mathematica
symbolicEqual[a_, b_] := Simplify[a - b] === 0

VerificationTest[
  symbolicEqual[lhs, rhs],
  True,
  TestID -> "symbolic_check"
]
```

### Test at Multiple Points
```mathematica
testAtPoints[f_, g_, points_, tol_:10^-10] := Module[{diffs},
  diffs = Map[Abs[f @@ # - g @@ #] &, points];
  Max[diffs] < tol
]
```

## Test File Structure

```mathematica
(* tests/test_example.wl *)
Get["packages/MyPackage.wl"];

Print["Running tests for MyPackage..."];

VerificationTest[myFunc[1, 2], expectedResult, TestID -> "test1"];
VerificationTest[myFunc[0, 0], 0, TestID -> "test2"];

(* Count results *)
(* When run via wolframscript, use explicit checks *)
Module[{passed = 0, failed = 0, total = 0},
  
  total++; If[myFunc[1, 2] === expectedResult, passed++, 
    failed++; Print["FAIL: test1"]];
  
  total++; If[Abs[myFunc[0.5] - 0.25] < 10^-10, passed++,
    failed++; Print["FAIL: test2"]];
  
  Print[passed, "/", total, " tests passed"];
  If[failed > 0, Exit[1]];  (* nonzero exit for CI *)
]
```

## Pattern for wolframscript Test Execution

```bash
# Run single test
wolframscript -file tests/test_kerr_geometry.wl

# Run all tests
wolframscript -file tests/run_all_tests.wl
```

## Timing Tests
```mathematica
{timing, result} = AbsoluteTiming[slowComputation[]];
Print["Took ", timing, " seconds"];
```

## Test Categories for This Project

1. **Identity tests**: algebraic identities (commutation relations, NP identities)
2. **Limit tests**: Schwarzschild limit (a→0) matches known results
3. **Numerical tests**: computed values match published QNM frequencies
4. **Consistency tests**: chain of operations (reconstruct → project → compare)
5. **Convergence tests**: results stable with increasing truncation order
