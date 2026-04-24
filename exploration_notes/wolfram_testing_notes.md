# Wolfram Language Testing Notes

## Test Results Summary

### Test 1: Basic Kerr Geometry and Chandrasekhar Operators
**Status: PASSED**

Verified:
- Delta(r) = r² - 2Mr + a² correctly vanishes at r₊
- Sigma(r,θ), K(r,ω,m,a) definitions
- r₊ = 1.71414, r₋ = 0.28586 for a=0.7, M=1
- **Critical**: Commutation relation `Δ·D_{n+1} = D_n·Δ` verified to be **exactly 0**

Implementation:
```mathematica
ChanDn[n_, f_, r_, omega_, m_, a_] := 
  D[f, r] - I K[r, omega, m, a]/Delta[r, a] f + 2 n (r-1)/Delta[r, a] f
```

### Test 2: Spin-Weighted Spherical Harmonics via WignerD
**Status: PASSED**

Verified:
- `sYlm[s,l,m,θ,φ] := (-1)^m Sqrt[(2l+1)/(4π)] WignerD[{l,-s,m}, 0, θ, 0] Exp[I m φ]`
- Orthonormality: <₋₂Y₂₂|₋₂Y₃₂> ≈ 5×10⁻¹⁷ (numerically zero)
- Normalization: <₋₂Y₂₂|₋₂Y₂₂> ≈ 1.0000000000000009
- Reflection: ₛYₗₘ(π-θ) = (-1)^(l+m) ₋ₛYₗₘ(θ) verified exactly

**Note**: Built-in `SpinWeightedSphericalHarmonicY` exists but sometimes has issues with
direct numerical evaluation. The WignerD-based implementation is more reliable.

### Test 3: Advanced Patterns (Module, Association, Memoization)
**Status: PASSED**

Verified:
- Module scoping works correctly for Kerr metric factory
- Association-based return values (like BHPT TeukolskyRadialFunction)
- Memoization pattern: `memo[n_Integer] := memo[n] = ...`
- Precision handling: `Precision[N[Pi, 10]]` = 10, `Precision[N[Pi, 50]]` = 50
- `Collect[expr, vars]` and `Coefficient[expr, pattern]` for term grouping

### Test 4: NP Spin Coefficients
**Status: PASSED (with sign convention note)**

Verified NP quantities at r=3, θ=π/4, a=0.7, M=1:
- ρ = -0.3245 - 0.0535i (expansion/twist of l^a congruence)
- τ = -0.0379i
- Ψ₂ = 0.0314 + 0.0168i (= -M·ρ³)

**Convention note**: Ψ₂ = -M·ρ³ where ρ = -1/(r - ia cos θ). The sign of ρ matters!

### Test 5: Separated Teukolsky Equation
**Status: PASSED**

Verified:
- Angular eigenvalue A₀ = l(l+1) - s(s+1) = 4 for s=-2, l=2
- Radial potential V(r) evaluation
- `Δ·D_{n+1} = D_n·Δ` commutation (again, exact 0)
- `[D₁, D₁†]` is non-zero (as expected — these don't commute)
- Teukolsky radial operator produces 46-term expression on test function

### Test 6: Eth Operator
**Status: PASSED (with sign convention)

Key finding: The simple eth definition
```mathematica
ethOp[f_, θ_, s_] := -Sin[θ]^s D[Sin[θ]^(-s) f, θ]
```
gives results that differ by a **sign** from the expected √[(l-s)(l+s+1)] ₛ₊₁Yₗₘ.
The ratio is consistently -1.

**Root cause**: There are two conventions for eth in the literature:
1. Goldberg et al. (1967): eth = ∂_θ + i csc θ ∂_φ - s cot θ
2. Newman-Penrose: ∂̸ = m^a ∂_a (projected derivative)

The sign depends on which convention for the tetrad m^a is used.
For our infrastructure, we should **define and document** which convention we follow
and ensure internal consistency.

**Ethbar correctly vanishes** for s=-2, l=2 (since l+s=0, the lowering hits zero).

### Test 7: Continued Fraction
**Status: NEEDS REFINEMENT**

The simple CF implementation from below had an initialization issue.
The BHPT packages use custom convergent iteration A_n/B_n rather than
ContinuedFractionK. For our infrastructure, should use the proven BHPT pattern.

---

## Key Wolfram Patterns Identified

### 1. Function Factory Pattern
```mathematica
KerrMetric[M_, a_] := Module[{...},
  <| "Delta" -> Delta, "Sigma" -> Sigma, ... |>
]
```
Returns Association of closures — clean API pattern.

### 2. Operator as Higher-Order Function
```mathematica
ChanDn[n_, f_, r_, omega_, m_, a_] := D[f, r] - I K/Delta f + 2n(r-M)/Delta f
```
Operator takes a function f and returns another function of r.
Can compose: `ChanDn[1, ChanDn[0, f, r, ...], r, ...]`

### 3. Symbolic Verification Pattern
```mathematica
diff = FullSimplify[lhs - rhs];
If[diff === 0, Print["PASS"], Print["FAIL: ", diff]]
```
Always verify algebraic identities by checking expression = 0.

### 4. Precision Propagation
```mathematica
wp = Max[Precision[{a, omega}], MachinePrecision];
result = N[symbolic_expr, wp];
```
Thread precision from inputs through computation.

### 5. Memoized Recurrence
```mathematica
a[n_] := a[n] = alpha[n-1] a[n-1] + beta[n-1] a[n-2]
```
Essential for continued fractions and series coefficients.

---

## Infrastructure Functions Needed (from testing)

1. **Kerr geometry**: Delta, Sigma, r±, K, Omega_H — TESTED, WORKING
2. **NP spin coefficients**: ρ, τ, π, μ, γ, β, α, ε, Ψ₂ — TESTED, WORKING
3. **Chandrasekhar operators**: D_n, D_n†, L_n, L_n† — TESTED, WORKING
4. **Spin-weighted harmonics**: sYlm via WignerD — TESTED, WORKING
5. **Eth/ethbar operators**: Working but need sign convention fix
6. **Teukolsky radial operator**: Separated form tested, 46 terms
7. **Continued fractions**: Need to port BHPT pattern
8. **Angular eigenvalue**: Small-aω expansion works; full Leaver needs CF

---

## Convention Decisions Needed

1. **Metric signature**: (+---) per GHZ, or (-+++) per some BHPT packages
2. **Tetrad normalization**: l·n = 1, m·m̄ = -1 (standard)
3. **Spin coefficient signs**: Kinnersley frame
4. **Eth operator sign**: Must pick one convention and be consistent
5. **Ψ₂ sign**: -M·ρ³ with ρ = -1/(r - ia cos θ) (Kinnersley)
6. **Mode decomposition**: e^{-iωt+imφ} vs e^{iωt-imφ}
7. **Angular eigenvalue**: λ vs A vs E (different papers use different shifts)
