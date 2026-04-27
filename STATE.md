# Session State Tracker

## Current Session
- **Date**: 2026-04-27
- **Branch**: `8_plan_reprod/plan2_execution`
- **Goal**: Plan 7 (Analytical Derivation Reproduction) — starting M1
- **Status**: in progress
- **Plans 1-6**: COMPLETE (solver produces |ξ_{44}| ≈ 0.137 with normalization 2√(2π))

## Infrastructure Status
| Component | Status | Tests | Notes |
|-----------|--------|-------|-------|
| KerrGeometry.wl | Ready | 24/24 | + GammaBarExpand for Kerr source terms |
| NewmanPenrose.wl | Ready | 39/39 | Tetrad, spin coefficients, Chandrasekhar ops |
| SpinWeightedHarmonics.wl | Ready | 97/97 | + SWSHSpheroidalS, SWSHEigenvalue via BHPT |
| TeukolskyEquation.wl | Ready | 16/16 | AngularEigenvalue delegates to SWSHEigenvalue |
| HertzPotential.wl | Ready | 58/58 | CCK reconstruction, QNM Hertz, Kerr Ψ₂/₃/₄, DdagGambarChainR |
| KerrQNM.wl | Ready | 20/20 | Adiabatic continuation, isospectrality verified |
| TeukolskyRadial.wl | Ready | 27/27 | Leaver series, DdagChainR (n=0..6) |
| ModeCoupling.wl | Ready | 25/25 | Angular projection, L†_n S, building blocks |
| RadialSolver.wl | Ready | 20/20 | NDSolve-based, sourced ODE, asymptotic extraction |
| Validation tests | Pass | 26/26 | TS, continuity, high-spin, l=3, ORG gauge |
| Integration tests | Pass | 11/11 | End-to-end pipeline |
| **Total** | | **363/363** | |

## Package Dependency Graph
```
KerrGeometry.wl
    |
NewmanPenrose.wl ---> SpinWeightedHarmonics.wl
    |                          |
TeukolskyEquation.wl <--------+
    |
TeukolskyRadial.wl -----+
    |                    |
ModeCoupling.wl     KerrQNM.wl
    |                    |
RadialSolver.wl     HertzPotential.wl <--- ModeCoupling.wl
```

## Key Algorithmic Innovations (Plan 4)
1. **DdagGambarChainR**: Algebraic formula for (D†₂-k/Γ̄)ⁿR using commutation identity.
   Eliminates nested finite differences. Coefficients: c_j^{(i+1)} = c_j^{(i)} - c_{j-1}^{(i)}(j-1+k_{i+1}).
2. **Full Kerr Ψ₂/₃/₄**: Paper I Eqs. 21/24/26 implemented with DdagGambarChainR.
   Three operator chains: {2,2} for (D†₂-2/Γ̄)², {1,2} for (D†₂-2/Γ̄)(D†₂-1/Γ̄), {1,1,1} for (D†₂-1/Γ̄)³.

## Convention Summary
- Signature: (+−−−)
- Tetrad: Kinnersley, l·n = 1, m·m̄ = −1
- sYlm: `(-1)^m sqrt((2l+1)/(4π)) WignerD[{l,-s,m}, 0, θ, 0]`
- L†_n: `df/dθ - m csc(θ) f - aω sin(θ) f + n cot(θ) f`
- Eigenvalue: λ = l(l+1) - s(s+1) at aω = 0 (BHPT convention)
- QNMs: 4th quadrant (Re[ω] > 0, Im[ω] < 0), M = 1

## Known Limitations
- Wronskian constancy limited by finite-difference derivatives of Leaver series
- Leaver series (ingoing at horizon) grows exponentially at large r
- TS identity D₀⁴(Δ²R₊₂)=C_TS R₋₂ not yet verified (requires D₀, not D†₂)
- SpheroidalEigenvalue is a Mathematica built-in; our function is SWSHEigenvalue
- BHPT QuasiNormalModes internal CF functions used directly
- Leaver CF has benign `munfl` warnings

## Performance (approximate)
| Operation | Time |
|-----------|------|
| Schwarzschild QNM | ~0.5s |
| Kerr QNM (a=0.7, 40 steps) | ~5-8s |
| Leaver coefficients (nMax=100) | ~0.01s |
| DdagChainR (n=4, r=5) | ~0.1s |
| PerturbedPsi4Numerical | ~0.2s |
| PerturbedPsi2Numerical | ~0.5s |
| PerturbedPsi3Numerical | ~0.5s |
| Full test suite (363 tests) | ~63s |

## Work Log
```
2026-04-27 - Plan 2 complete: all prototypes verified, API design finalized
2026-04-27 - Plan 3 complete: 9 packages, 291 tests
2026-04-27 - Plan 4 M1: QNM Hertz potential (HertzPotentialQNM, factored form)
2026-04-27 - Plan 4 M2: Kerr Weyl scalar reconstruction (DdagGambarChainR, Psi2/3/4)
2026-04-27 - Plan 4 M3: Validation suite (26 tests), spin coefficient documentation
```
