# Reference Code Analysis: Author Methods and BHPT Capabilities

## 1. Ripley et al. Notebook (`refs/2nd-order-teuk-derivations/formalism.nb`)

**Type**: Symbolic derivation notebook (752 code cells), NOT a numerical computation tool.

**Content**: Implements abstract NP formalism — derivative operators (D, Δ, δ, δ†),
Ricci rotation coefficients, Weyl tensor decomposition, vacuum conditions, gauge choices
(ingoing/outgoing radiation, Bondi). Uses symbolic pattern matching throughout.

**Relevance**: Useful for verifying NP identities and CCK reconstruction formulas.
Does NOT address QNM precision, contour integration, or numerical methods.

**Key insight**: This is Ripley's group's code, not Ma & Yang's. The Ma & Yang papers
(2401.15516, 2410.14529) do not appear to have published their numerical code.

## 2. BHPT Teukolsky Package (`refs/Teukolsky/`)

**THIS IS THE CRITICAL RESOURCE for arbitrary-precision Kerr computation.**

### MST Method (Mano-Suzuki-Takasugi)

The package computes homogeneous radial Teukolsky solutions R(r) via the MST method,
which expands in hypergeometric functions (not Leaver power series). Key properties:

- **Arbitrary precision**: When `WorkingPrecision -> wp` with wp > MachinePrecision,
  the package automatically selects the MST method (not numerical integration)
- **Kerr support**: Full Kerr (a ≠ 0) support via MST parameters ε = 2ω, κ = √(1-a²)
- **Series convergence**: Uses Hypergeometric2F1 recurrence (stable) instead of power series
- **Precision threading**: `{wp, prec, acc}` passed through all MST components

### Renormalized Angular Momentum ν

The MST method requires ν(ω, a, s, l, m), computed via:
- **Monodromy method** (default): confluent Heun monodromy → Cos(2πν)
- **FindRoot method**: small-ω series + root finding at WorkingPrecision
- Complex ω is explicitly supported (needed for QNMs)
- Warning: unreliable at machine precision (documented in code)

### API for Our Use

```mathematica
(* Load: *)
AppendTo[$Path, "refs/Teukolsky"];
Needs["Teukolsky`"]

(* Compute R(r) at high precision for Kerr: *)
TeukolskyRadial[s, l, m, a, ω, WorkingPrecision -> 100]
(* Returns TeukolskyRadialFunction for "In" and "Up" solutions *)

(* Evaluate: *)
trf[r]       (* R(r) *)
trf'[r]      (* dR/dr *)
```

### QNM Extraction Strategy

The package does NOT have a dedicated QNM finder, but provides all building blocks:
- `RenormalizedAngularMomentum[s, l, m, a, ω]` at arbitrary precision
- MST amplitudes (transmission, reflection, incidence) at arbitrary precision
- QNMs are zeros of specific amplitude/Wronskian conditions

**Strategy**: Use BHPT QNM package for machine-precision seed → Newton-Raphson
refinement using MST Wronskian/amplitude conditions at high WorkingPrecision.

## 3. BHPT QuasiNormalModes Package (`refs/QuasiNormalModes/`)

**Precision**: Machine precision ONLY. No WorkingPrecision option.
FindRoot called with no precision options → ~16 digits.

### Schwarzschild Algorithm
- Leaver continued fraction with n-th inversion
- Initial guess: spectral method (l ≤ max(n,2)) or asymptotic (l > n)
- Works well for fundamental modes

### Kerr Algorithm
- Coupled system: radial CF + angular CF → 4 real equations
- FindRoot at machine precision
- **Known issues**: mode tracking fails at moderate spin, `l ≥ 2` warning,
  `a > 0.9` untrusted, `a > 0.999` returns 0

### Verdict
- Good for machine-precision seeds
- Cannot provide the 50+ digit QNMs needed for contour integration

## 4. Precision Strategy Decision

**Available precision for Kerr QNMs**:
- BHPT QuasiNormalModes: ~15 digits (machine precision)
- Need: ≥50 digits (from precision budget analysis)

**Path to 50+ digit Kerr QNMs**:
1. Get machine-precision seed from BHPT QuasiNormalModes
2. Refine using BHPT Teukolsky MST: the Wronskian W(ω) can be evaluated
   at arbitrary precision via MST amplitudes
3. Newton-Raphson on W(ω) = 0 at WorkingPrecision -> 200
4. Adiabatic continuation from a=0 (where 254-digit QNM exists) as backup

**Alternative**: Use the Leaver CF directly at high precision:
1. Machine-precision seed from BHPT
2. Newton-Raphson on Leaver CF at WorkingPrecision -> 200
3. This worked for Schwarzschild in the previous execution (quadratic convergence)
4. For Kerr: need coupled radial+angular CFs, but coefficients are known analytically
