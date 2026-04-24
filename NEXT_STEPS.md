# Next Steps: Derivation Roadmap

This document outlines the path from infrastructure to actual second-order (and eventually third-order) Teukolsky equation derivations.

## Phase 1: Complete Infrastructure Gaps (~2-3 sessions)

### 1.1 Leaver's Method QNM Frequency Finder
- Verify Leaver recurrence coefficients (α_n, β_n, γ_n) against Appendix A of Paper I (arXiv:2401.15516)
- Debug continued fraction convergence for Schwarzschild l=2 QNM
- Expected frequency: ω ≈ 0.37367 − 0.08896i (Berti's tables)
- Cross-check with BHPT `QuasiNormalModes` package output
- Extend to Kerr: a=0.5, l=m=2

### 1.2 Spin-Weighted Spheroidal Harmonics
- Implement spectral method for ₛS_{lmω}(θ) at finite aω
- Use matrix eigenvalue method (expand in ₛY_{lm} basis)
- Validate against BHPT `SpinWeightedSpheroidalHarmonics` package
- Compute mixing coefficients for mode coupling

### 1.3 QNM Radial Functions
- Construct ₋₂R_{lmω}(r) and ₊₂R_{lmω}(r) using Leaver series
- Verify boundary conditions: ingoing at horizon, outgoing at infinity
- Test convergence of Leaver series at various r values
- Construct the Hertz potential radial function

## Phase 2: Second-Order Teukolsky Source Term (~4-6 sessions)

### 2.1 First-Order Metric Reconstruction
- For a specific QNM (l=m=2, n=0), construct Ψ̄_ORG from radial functions
- Apply CCK reconstruction formulas (already implemented) to get h_ll, h_mm̄, h_lm̄
- Verify ORG gauge conditions are satisfied
- Compute Ψ₂⁽¹⁾, Ψ₃⁽¹⁾, Ψ₄⁽¹⁾ from Hertz potential

### 2.2 Source Term Construction
- Implement the GHP-form source S₄⁽²⁾ from Eq. of 2410.14529 supplementary
- This requires products of first-order quantities (metric, spin coefficients, Weyl scalars)
- Key equation: S = ½(ð'−τ̄−4τ')[(þ'−2ρ̄')T_{nm̄} − (ð'−τ̄)T_{nn}] + ½(þ'−4ρ'−ρ̄')[(ð'−2τ̄)T_{nm̄} − (þ'−ρ̄')T_{m̄m̄}]
- Compute T_{nn}, T_{nm̄}, T_{m̄m̄} from first-order quantities

### 2.3 Mode Coupling Computation
- For parent modes (l₁,m₁,n₁) × (l₂,m₂,n₂):
  - Compute all four coupling channels: (++), (+−), (−+), (−−)
  - Verify (−−) channel vanishes
  - Extract angular coupling coefficients via projection onto ₋₂Y_{l'm'}
- Start with Schwarzschild (simpler angular structure)
- Expected difficulty: angular integrations with products of spin-weighted harmonics

## Phase 3: Second-Order Solution (~4-6 sessions)

### 3.1 Second-Order Teukolsky Equation
- Solve T[Ψ₄⁽²⁾] = S₄⁽²⁾ with appropriate boundary conditions
- Use Green's function method or variation of parameters
- The source S₄⁽²⁾ has specific frequency content from mode coupling

### 3.2 Excitation Factors and Amplitude Ratios
- Compute excitation factors Z^{(2)}_{lmn} (Eq. 50-55 of Paper I)
- Compute amplitude ratios R_{l'm'n'|lmn,l₁m₁n₁} (Eq. 61 of Paper I)
- Compare against numerical results in 2410.14529 and 2508.13294

### 3.3 Validation Against Literature
- Reproduce Table I of 2410.14529 (amplitude ratios for Schwarzschild)
- Reproduce QNM spectrum structure from 2508.13294
- Verify vanishing of (−−) channel numerically

## Phase 4: Third-Order Extension (~8-12 sessions)

### 4.1 Third-Order Source Structure
- Extend the formalism to cubic order: S₄⁽³⁾[h⁽¹⁾, h⁽¹⁾, h⁽¹⁾] + S₄⁽³⁾[h⁽¹⁾, h⁽²⁾]
- This requires second-order metric reconstruction (h⁽²⁾ from Ψ₄⁽²⁾)
- Significantly more complex mode coupling (three-mode interactions)

### 4.2 Novel Calculations
- Identify new phenomena at third order (nonlinear turbulence effects)
- Study energy transfer between modes
- Compare against results in 2508.13294

## Expected Difficulties

1. **Expression swell**: Products of first-order quantities create very large symbolic expressions. Strategy: work mode-by-mode, use numerical evaluation early.

2. **Convention mismatches**: Different references use different sign conventions for NP quantities. Strategy: always trace back to Paper I conventions, verify with Schwarzschild limits.

3. **Numerical precision**: QNM frequencies are complex, and near-horizon evaluations need high precision. Strategy: use `SetPrecision` and `$MinPrecision`, test convergence by varying precision.

4. **Angular coupling integrals**: Products of three spin-weighted harmonics require careful computation. Strategy: use Wigner 3j symbols or numerical quadrature.

5. **Gauge subtleties**: ORG gauge has known issues at the horizon for some quantities. Strategy: work with gauge-invariant combinations where possible.

## Key Equations to Implement (by priority)

1. Source term T_{ab} components (Eq. from 2410.14529 supplementary) — **HIGHEST**
2. Angular coupling coefficients — **HIGH**
3. Second-order Green's function — **HIGH**
4. Excitation factors Z^{(2)} (Eq. 50-55 of Paper I) — **MEDIUM**
5. Third-order source structure — **FUTURE**

## Session Management Tips

- Each session should focus on ONE specific calculation
- Always start by running the full test suite
- Write tests BEFORE implementing new functions
- Use Schwarzschild first, then generalize to Kerr
- Save intermediate results to files to avoid recomputation
- When stuck on convention issues, compare numerical values at r=5, θ=π/4 for a=0 and a=0.5
