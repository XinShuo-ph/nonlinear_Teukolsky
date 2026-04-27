# Session State Tracker

## Current Session
- **Date**: 2026-04-27
- **Branch**: `8_plan_reprod/plan2_execution`
- **Goal**: Plan 3 (Infrastructure Development) — completing M6 integration
- **Status**: completed

## Infrastructure Status
| Component | Status | Tests | Notes |
|-----------|--------|-------|-------|
| KerrGeometry.wl | Ready | 24/24 | + GammaBarExpand for Kerr source terms |
| NewmanPenrose.wl | Ready | 39/39 | Tetrad, spin coefficients, Chandrasekhar ops |
| SpinWeightedHarmonics.wl | Ready | 97/97 | + SWSHSpheroidalS, SWSHEigenvalue via BHPT |
| TeukolskyEquation.wl | Ready | 16/16 | AngularEigenvalue delegates to SWSHEigenvalue |
| HertzPotential.wl | Ready | 12/12 | CCK reconstruction, Schwarzschild & Kerr |
| KerrQNM.wl | Ready | 20/20 | Adiabatic continuation, isospectrality verified |
| TeukolskyRadial.wl | Ready | 27/27 | Leaver series, DdagChainR (n=0..6) |
| ModeCoupling.wl | Ready | 25/25 | Angular projection, L†_n S, building blocks |
| RadialSolver.wl | Ready | 20/20 | NDSolve-based, sourced ODE, asymptotic extraction |
| Integration tests | Pass | 11/11 | End-to-end pipeline |
| **Total** | | **291/291** | |

## Package Dependency Graph
```
KerrGeometry.wl
    |
NewmanPenrose.wl ---> SpinWeightedHarmonics.wl
    |                          |
TeukolskyEquation.wl <--------+
    |
TeukolskyRadial.wl
    |
ModeCoupling.wl
    |
RadialSolver.wl
    |
HertzPotential.wl
```

## Convention Summary
- Signature: (+−−−)
- Tetrad: Kinnersley, l·n = 1, m·m̄ = −1
- sYlm: `(-1)^m sqrt((2l+1)/(4π)) WignerD[{l,-s,m}, 0, θ, 0]`
- L†_n: `df/dθ - m csc(θ) f - aω sin(θ) f + n cot(θ) f`
- Eigenvalue: λ = l(l+1) - s(s+1) at aω = 0 (BHPT convention)
- QNMs: 4th quadrant (Re[ω] > 0, Im[ω] < 0), M = 1

## Known Limitations
- Wronskian constancy limited by finite-difference derivatives of Leaver series
  (improvement: implement analytical differentiation of the series)
- Wigner 3j normalization convention needs verification against numerical integrals
- SpheroidalEigenvalue is a Mathematica built-in (scalar); our function is SWSHEigenvalue
- BHPT QuasiNormalModes internal CF functions used directly (not a public API)
- Leaver CF has benign `munfl` warnings from spectral initial guess

## Performance (approximate)
| Operation | Time |
|-----------|------|
| Schwarzschild QNM | ~0.5s (with CF) |
| Kerr QNM (a=0.7, 40 steps) | ~5-8s |
| Leaver coefficients (nMax=100) | ~0.01s |
| DdagChainR (n=4, r=5) | ~0.1s |
| DdagChainR (n=6, r=5) | ~2s (recursive finite diff) |
| NDSolve homogeneous | ~0.01s |
| NDSolve sourced | ~0.01s |
| Angular projection integral | ~0.1s |
| Full test suite (291 tests) | ~47s |

## Work Log
```
2026-04-27 - Plan 2 complete: all prototypes verified, API design finalized
2026-04-27 - Plan 3 M1: KerrQNM.wl with adiabatic continuation
2026-04-27 - Plan 3 M2: TeukolskyRadial.wl with Leaver series
2026-04-27 - Plan 3 M3: ModeCoupling.wl with angular projections
2026-04-27 - Plan 3 M4: GammaBarExpand in KerrGeometry.wl
2026-04-27 - Plan 3 M5: RadialSolver.wl with NDSolve
2026-04-27 - Plan 3 M6: Full integration test (291/291 passing)
```
