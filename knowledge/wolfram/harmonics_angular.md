# Wolfram Language: Harmonics and Angular Operations

Tested experimentally with `wolframscript`.

---

## Spin-Weighted Spherical Harmonics via WignerD

```mathematica
sYlm[s_, l_, m_, theta_, phi_] := 
  (-1)^m Sqrt[(2l+1)/(4 Pi)] WignerD[{l, -s, m}, 0, theta, 0] Exp[I m phi];
```

**Verified properties:**
- Normalization: ∫|₋₂Y₂₂|² sinθ dθ dφ = 1.000 (to 10⁻¹⁵)
- Normalization: ∫|₋₂Y₃₂|² sinθ dθ dφ = 1.000 (to 10⁻¹⁵)
- Orthogonality: ⟨₋₂Y₂₂|₋₂Y₃₂⟩ ≈ 2.8 × 10⁻¹⁷ (effectively 0)

---

## Eigenvalue Convention (BHPT)

The BHPT SpinWeightedSpheroidalEigenvalue returns:

```
λ_BHPT = l(l+1) - s(s+1)     for aω = 0
```

Explicit values for s = -2:
- l=2: λ = 6 - 2 = 4
- l=3: λ = 12 - 2 = 10
- l=4: λ = 20 - 2 = 18

**Gotcha:** This is NOT l(l+1) + s(s+1). The sign depends on whether you define A via `A = l(l+1) - s(s+1)` (BHPT, standard) or use a different convention (Chandrasekhar).

**Verified:** `SpinWeightedSpheroidalEigenvalue[-2, 2, 2, 0]` = 4 (exact).

For finite spin: `SpinWeightedSpheroidalEigenvalue[-2, 2, 2, 0.3]` = 2.022...

---

## Eth Operator (ð)

For Schwarzschild (aω = 0), acting on the θ-part of functions with e^{imφ} dependence:

```mathematica
EthOp[s_, m_, f_, theta_] := D[f, theta] - m Csc[theta] f - s Cot[theta] f;
```

**CRITICAL SIGN CONVENTION:** Our EthOp = −(Paper I's ð). This arises from the WignerD-based sYlm definition. The sign cancels in even applications (ð², ð⁴) but flips single applications. In the CCK formulas (hlmbar, Psi3), this sign must be tracked.

**Eigenvalue property verified:**
```
ð(ₛYₗₘ) = √((l-s)(l+s+1)) · ₛ₊₁Yₗₘ
```

For s=-2, l=2: coefficient = √(4·1) = 2.

**Verified:** |ð(₋₂Y₂₂) - 2·₋₁Y₂₂| = 0 at θ = π/3. (Exact zero.)

---

## Relation to Chandrasekhar Angular Operators

```
Paper I ð = −L†_{−s}
Our EthOp = −(Paper I ð) = L†_{−s}
Paper I ð̄ = −L_s
Our EthBarOp = −(Paper I ð̄) = L_s
```

where L†_n includes aω sinθ terms for Kerr:
```mathematica
LdagN[n_, f_, theta_, aomega_, m_] := 
  D[f, theta] + m Csc[theta] f + aomega Sin[theta] f + n Cot[theta] f;
```

---

## Angular Mode Coupling

For the second-order source, products of spin-weighted harmonics arise:
```
ₛ₁Y_{l₁m₁} · ₛ₂Y_{l₂m₂}
```

These can be expanded using Clebsch-Gordan coefficients:
```mathematica
ClebschGordan[{l1, m1}, {l2, m2}, {l3, m1+m2}]
```

For mode coupling with derivatives, integrals of the form ∫ ₛY* ₛ₁Y ₛ₂Y sinθ dθ arise. These are computed as angular projection integrals.

**Gotcha:** `NIntegrate` with `WignerD` inside is slow. For production, use:
1. Pre-tabulated WignerD values at Gauss-Legendre quadrature points
2. Or Clebsch-Gordan algebra to avoid numerical integration entirely

---

## Loading BHPT SWSH Package

```mathematica
Get["/path/to/refs/SpinWeightedSpheroidalHarmonics/Kernel/SpinWeightedSpheroidalHarmonics.m"];
```

Key functions:
- `SpinWeightedSpheroidalEigenvalue[s, l, m, gamma]` — angular eigenvalue
- `SpinWeightedSpheroidalHarmonicS[s, l, m, gamma, theta]` — the harmonic function S(θ)

**Gotcha:** The `Needs` approach fails for standalone BHPT packages. Must use `Get` with full path.
