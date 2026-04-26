# Development Workflow

## Quick Start

### Run all tests
```bash
bash scripts/run_test.sh
```

### Run a specific test suite
```bash
bash scripts/run_test.sh kerr_geometry
bash scripts/run_test.sh newman_penrose
bash scripts/run_test.sh harmonics
bash scripts/run_test.sh teukolsky
bash scripts/run_test.sh hertz
bash scripts/run_test.sh integration
```

### Load packages in wolframscript
```mathematica
(* From project root *)
Get["packages/KerrGeometry.wl"];
Get["packages/NewmanPenrose.wl"];
Get["packages/SpinWeightedHarmonics.wl"];
Get["packages/TeukolskyEquation.wl"];
Get["packages/HertzPotential.wl"];
```

### Load from absolute path (in tests or notebooks)
```mathematica
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];
```

## Package Dependency Order

```
KerrGeometry  (standalone)
    ↓
NewmanPenrose  (depends on KerrGeometry)
    ↓
SpinWeightedHarmonics  (standalone, but used by HertzPotential)
    ↓
TeukolskyEquation  (depends on KerrGeometry, NewmanPenrose)
    ↓
HertzPotential  (depends on all above)
```

Load them in this order. Each package declares its dependencies via `BeginPackage[..., {deps}]`.

## Adding a New Package

1. Create `packages/NewPackage.wl` following the template:
```mathematica
BeginPackage["NewPackage`", {"KerrGeometry`", ...}];
MyFunction::usage = "...";
Begin["`Private`"];
M = 1;
(* Implementation *)
End[];
EndPackage[];
```

2. Create `tests/test_new_package.wl` with `VerificationTest` blocks.

3. Add the test file to `tests/run_all_tests.wl` in the `testFiles` list.

4. Run tests: `bash scripts/run_test.sh new_package`

## Adding a New Test

Use `VerificationTest` with `SameTest` for numerical comparisons:
```mathematica
VerificationTest[computed, expected,
  SameTest -> (Abs[N[#1] - N[#2]] < 10^-10 &),
  TestID -> "descriptive-name"
];
```

For exact comparisons:
```mathematica
VerificationTest[FullSimplify[expr], 0, TestID -> "exact-zero"];
```

## Extending Infrastructure for Derivations

### To add a new operator or identity:
1. Implement in the appropriate package (e.g., a new commutation in NewmanPenrose.wl)
2. Add a numerical verification test at specific parameter values
3. Test in Schwarzschild limit first, then Kerr

### To implement the second-order source S₄⁽²⁾:
1. Start from Paper I Section IV
2. Use iterDdag2 from HertzPotential for D†₂ⁿ R chains
3. Use SWSHYlm for angular projections
4. Create a new package `SourceTerm.wl` with `packages/` and `tests/`

### To debug convention mismatches:
1. Check the convention summary in STATE.md
2. Our EthOp = -Paper_I_ð (critical sign difference)
3. BHPT eigenvalue convention: λ = l(l+1) - s(s+1) at aω=0
4. Test at specific numerical values rather than relying on `Simplify`

## Sign Convention Cheat Sheet

| Quantity | Our Convention | Paper I Convention | Relation |
|----------|---------------|-------------------|----------|
| ð (eth) | f' - m/sinθ f - s cotθ f | -(f' - m/sinθ f - s cotθ f) | Ours = -Paper_I |
| ð̄ (ethbar) | f' + m/sinθ f + s cotθ f | -(f' + m/sinθ f + s cotθ f) | Ours = -Paper_I |
| L†_n | as Paper I | d/dθ - m/sinθ - aω sinθ + n cotθ | Same |
| D†_n | as Paper I | d/dr - iK/Δ + 2n(r-M)/Δ | Same |
| sYlm | (-1)^m √... WignerD[{l,-s,m},0,θ,0] | varies by source | Check eigenvalue |
| Ψ₂ background | -Mρ³ = M/r³ (Schwarzschild) | Same | — |

## Reference Data

### QNM Frequencies (s=-2, M=1, Schwarzschild)
| l | n | ω |
|---|---|---|
| 2 | 0 | 0.37367168441804105 − 0.08896231568893471i |
| 2 | 1 | 0.3467109968791626 − 0.27391487529123315i |
| 3 | 0 | 0.5994432884374901 − 0.09270304794494790i |

### Angular Eigenvalues (aω=0)
λ(s=-2, l=2) = 4, λ(s=-2, l=3) = 10, λ(s=-2, l=4) = 18
