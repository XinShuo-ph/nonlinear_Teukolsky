# Development Workflow Guide

## Session Protocol

### Starting a Session
1. Read `STATE.md` to see current progress
2. Read the relevant milestone task file (e.g., `m3_tasks.md`)
3. Resume from the first incomplete task
4. Load packages as needed (see below)

### Ending a Session
1. Update `STATE.md` with current milestone, task, status, and any blockers
2. If nearing context limit, write a summary of what was accomplished and what remains

### Between Sessions
- Knowledge files in `knowledge/` serve as persistent memory
- Test files serve as regression guards — always run tests after changes

## Loading Packages

### In wolframscript (one-liner)
```bash
wolframscript -code 'Get["packages/KerrGeometry.wl"]; Get["packages/NewmanPenrose.wl"]; ...'
```

### In a .wl script
```mathematica
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "NewmanPenrose.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "TeukolskyEquation.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "SpinWeightedHarmonics.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "HertzPotential.wl"}]];
```

### Package Dependencies
```
KerrGeometry.wl          (no dependencies)
  └── NewmanPenrose.wl   (depends on KerrGeometry)
        └── TeukolskyEquation.wl (depends on KerrGeometry, NewmanPenrose)
        └── HertzPotential.wl    (depends on KerrGeometry, NewmanPenrose)
SpinWeightedHarmonics.wl (no dependencies)
TestSuite.wl             (no dependencies)
```

## Running Tests

### Full Suite
```bash
./scripts/run_test.sh
```

### Individual Test File
```bash
./scripts/run_test.sh test_kerr_geometry.wl
# or
wolframscript -file tests/test_kerr_geometry.wl
```

### Quick One-Off Test
```bash
wolframscript -code 'Get["packages/KerrGeometry.wl"]; Print[KerrDelta[3, 0.5]]'
```

## Extending the Infrastructure

### Adding a New Function to a Package
1. Add the function signature and usage to the package header (between `BeginPackage` and `Begin["`Private`"]`)
2. Implement in the `Private` section
3. Add tests in the corresponding test file
4. Run the test file to verify
5. Run `./scripts/run_test.sh` to check for regressions

### Adding a New Package
1. Create `packages/NewPackage.wl` with `BeginPackage`/`EndPackage` structure
2. Create `tests/test_new_package.wl`
3. Add to `tests/run_all_tests.wl` test file list
4. Run full suite

### Adding a New Test
Follow the pattern:
```mathematica
Module[{passed = 0, failed = 0, total = 0, test, tol = 10^-10},
  test[name_, condition_] := (
    total++;
    If[TrueQ[condition], passed++,
      failed++; Print["FAIL: ", name]]
  );
  (* ... tests ... *)
  Print[passed, "/", total, " tests passed"];
  If[failed > 0, Exit[1]];
];
```

## Debugging Symbolic Calculations

### Strategy
1. **Start numerical**: Evaluate at specific points first to check if expression is correct
2. **Isolate terms**: Break complex expressions into sub-expressions, check each
3. **Schwarzschild limit**: Set a=0 to get simpler expressions for initial debugging
4. **Known values**: Compare against published results (Berti's QNM tables, etc.)

### Common Pitfalls
- `Simplify` and `FullSimplify` can be very slow on large expressions — use `Collect` and `Factor` first
- `Conjugate` does not simplify well for complex expressions — use explicit real/imaginary decomposition
- Division by `Δ` can cause numerical issues near the horizon — test at r >> r₊
- `Cot[theta]` diverges at θ=0,π — test at θ=π/4, π/3, π/6

### Useful Debugging Commands
```mathematica
(* Check if expression evaluates to a number *)
NumericQ[expr /. {r -> 5.0, theta -> Pi/4}]

(* Check size of symbolic expression *)
LeafCount[expr]

(* Trace evaluation *)
Trace[expr, TraceDepth -> 2]

(* Print intermediate values *)
Module[{step1, step2},
  step1 = ChanDnDagger[2, psi, r, omega, m, a];
  Print["Step1: ", step1 /. {r -> 5.0, theta -> Pi/4}];
  step2 = ChanDnDagger[2, step1, r, omega, m, a];
  Print["Step2: ", step2 /. {r -> 5.0, theta -> Pi/4}];
]
```

## Key References for Derivation Work

| What | Where |
|------|-------|
| Kerr metric definitions | `knowledge/physics/kerr_metric.md` |
| NP formalism & operators | `knowledge/physics/newman_penrose.md` |
| Teukolsky equation & Leaver | `knowledge/physics/teukolsky_equation.md` |
| CCK reconstruction | `knowledge/physics/cck_reconstruction.md` |
| Source term structure | `knowledge/physics/second_order_source.md` |
| Mode coupling | `knowledge/physics/mode_coupling.md` |
| Quick equation reference | `knowledge/physics/key_equations.md` |
| Validation results | `knowledge/physics/validation_notes.md` |
| Wolfram patterns | `knowledge/wolfram/symbolic_patterns.md` |
| Operator implementation | `knowledge/wolfram/differential_ops.md` |
| Testing patterns | `knowledge/wolfram/testing_patterns.md` |

## API Quick Reference

### KerrGeometry
- `KerrDelta[r, a]` — Δ = r² - 2r + a²
- `KerrSigma[r, theta, a]` — Σ = r² + a² cos²θ
- `KerrGamma[r, theta, a]` — Γ = r + ia cosθ
- `KerrGammaBar[r, theta, a]` — Γ̄ = r - ia cosθ
- `KerrRplus[a]`, `KerrRminus[a]` — horizons r±
- `KerrK[r, omega, m, a]` — K = (r²+a²)ω - am
- `KerrP[theta, omega, m, a]` — P = aω sinθ + m cscθ
- `BoyerLindquistMetric[r, theta, a]` — 4×4 covariant metric

### NewmanPenrose
- `KinnersleyL[r, theta, a]`, `KinnersleyN`, `KinnersleyM` — tetrad vectors
- `NPRho`, `NPBeta`, `NPPi`, `NPTau`, `NPMu`, `NPGamma`, `NPAlpha` — spin coefficients
- `NPPsi2[r, theta, a]` — background Ψ₂⁰
- `ChanDn[n, f, r, omega, m, a]` — D_n operator
- `ChanDnDagger[n, f, r, omega, m, a]` — D_n† operator
- `ChanLnDagger[n, f, theta, omega, m, a]` — L_n† operator
- `ChanLn[n, f, theta, omega, m, a]` — L_n operator
- `EthOp[s, f, theta, m]` — ð_s (Schwarzschild eth)
- `EthBarOp[s, f, theta, m]` — ð̄_s

### TeukolskyEquation
- `TeukolskyRadialOp[s, R, r, omega, m, a, lambda]` — radial Teukolsky operator
- `AngularEigenvalue[s, l, m, aomega]` — perturbative angular eigenvalue
- `LeaveCoeffs[s, omega, m, a, lambda]` — Leaver recurrence {α, β, γ}
- `LeaveXL[r, omega, m, a]` — Leaver factor X_L(r)

### SpinWeightedHarmonics
- `SWSH[s, l, m, theta, phi]` — ₛYₗₘ(θ,φ)
- `SWSHTheta[s, l, m, theta, omega, a]` — θ-dependent part
- `EthSWSH[s, f, theta, m]`, `EthBarSWSH[s, f, theta, m]` — eth operators
- `SWSHEigenvalue[s, l]` — l(l+1) - s(s+1)

### HertzPotential
- `HertzMetricHLL[psi, r, theta, omega, m, a]` — h_ll from Ψ̄_ORG (Kerr)
- `HertzMetricHMBarMBar[...]` — h_m̄m̄ from Ψ̄_ORG (Kerr)
- `HertzMetricHLMBar[...]` — h_lm̄ from Ψ̄_ORG (Kerr)
- `HertzPsi4[psi, r, theta, omega, m, a]` — Ψ₄⁽¹⁾ from Ψ̄_ORG
- `HertzPsi2[psi, r, theta, omega, m, a]` — Ψ₂⁽¹⁾ from Ψ̄_ORG
- `HertzPsi3[psi, r, theta, omega, m, a]` — Ψ₃⁽¹⁾ from Ψ̄_ORG
- `HertzMetricHLLSchw`, `HertzMetricHMBarMBarSchw`, `HertzMetricHLMBarSchw` — Schwarzschild versions
- `HertzPsi2Schw` — Schwarzschild Ψ₂⁽¹⁾
