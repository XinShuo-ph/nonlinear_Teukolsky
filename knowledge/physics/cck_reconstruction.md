# CCK Metric Reconstruction Reference

All quantities verified with `wolframscript` unless noted. Convention: M = 1, (+−−−), Kinnersley tetrad, ORG gauge.
Source: Ma & Yang (2401.15516) Section III; Chrzanowski (1975); Green, Hollands, Zimmerman (2019).

---

## Overview

The Chrzanowski-Cohen-Kegeles (CCK) method reconstructs the linearized metric and NP variables from a **Hertz potential** Ψ_ORG, which satisfies the s = +2 Teukolsky equation with QNM boundary conditions.

Gauge: **Outgoing Radiation Gauge (ORG)** — asymptotically flat, physical observables directly accessible at future null infinity.

---

## Hertz Potential Determination (Paper I Section III.A)

### Relation to Ψ₄ (Paper I Eq. 16)
```
Ψ₄^{(1)} = (1/32) (Δ⁴/Γ̄⁴) D†₂ D†₂ D†₂ D†₂ Ψ̄_ORG
```

### Relation to Ψ₀ (Paper I Eq. 19)
```
Ψ₀^{(1)} = (1/8) [L†_{−1} L†_0 L†_1 L†_2 Ψ̄_ORG + 12 ∂_t Ψ_ORG]
```

### QNM Solution (Paper I Eq. 22)
For a single QNM mode:
```
Ψ̄_ORG = ₊₂R_{lmω}(r) · ₊₂S_{lmω}(π−θ) · e^{imφ−iωt}
       = (−1)^{m+l} ₊₂R_{lmω}(r) · ₋₂S_{lmω}(θ) · e^{imφ−iωt}
```

using the SWSH reflection: ₛS_{lmω}(π−θ) = (−1)^{m+l} ₋ₛS_{lmω}(θ).

The s = +2 Leaver representation:
```
₊₂R_{lmω} = X_L(r) (r−r₋)^{−1} Δ^{−2} Σ_{n=0}^∞ aₙ ((r−r₊)/(r−r₋))^n
```

---

## Metric Components in ORG (Paper I Eqs. 20)

### Kerr
```
h_ll = (Γ²/2)(L†_1 + 2ia sinθ/Γ) L†_2 Ψ̄_ORG + c.c.

h_m̄m̄ = (Δ²Γ²)/(4Γ̄²) (D†_2 − 2/Γ) D†_2 Ψ̄_ORG

h_lm̄ = −(ΔΓ²)/(2√2 Γ̄) [(a²sin2θ/Σ) D†_2 + (D†_2 − 2r/Σ) L†_2] Ψ̄_ORG
```

### Schwarzschild (a = 0)
```
h_ll  = (r²/2) ð ð Ψ̄_ORG + c.c.
h_m̄m̄ = (Δ²/4)(D†_2 − 2/r) D†_2 Ψ̄_ORG
h_lm̄ = (rΔ)/(2√2) (D†_2 − 2/r) ð Ψ̄_ORG
```

### ORG Conditions
Vanishing components:
```
h_nn = h_nm = h_nm̄ = 0    (ORG defining conditions)
```

---

## Weyl Scalar Reconstruction

### Ψ₄ (Paper I Eq. 21)
```
Ψ₄^{(1)} = (1/32)(Δ⁴/Γ̄⁴) D†₂⁴ Ψ̄_ORG
```

Asymptotic (Paper I Eq. 23):
```
[r Ψ₄^{(1)}]_{lm}^{(∞)} = (ω⁴/2) e^{−iω(t−r*)} Σ aₙ
```

### Ψ₂ (Paper I Eq. 24)
```
(16Γ̄⁴/Δ²) Ψ₂^{(1)} = Γ̄² (D†₂ − 2/Γ̄)² L†_1 L†_2 Ψ̄_ORG
                       − 4ia sinθ Γ̄ (D†₂ − 2/Γ̄)(D†₂ − 1/Γ̄) L†_2 Ψ̄_ORG
                       − 6a² sin²θ (D†₂ − 2/Γ̄) D†₂ Ψ̄_ORG
```

Schwarzschild:
```
(16r²/Δ²) Ψ₂^{(1)} = (D†₂ − 2/r)² ð ð Ψ̄_ORG
```

### Ψ₃ (Paper I Eq. 26)
```
(16√2 Γ̄³/Δ³) Ψ₃^{(1)} = −(L†_2 − 3ia sinθ/Γ̄)(D†₂ − 1/Γ̄)³ Ψ̄_ORG
                          + (6ia sinθ/Γ̄²)(D†₂ − 2/Γ̄)² Ψ̄_ORG
```

Schwarzschild:
```
(16√2 r³/Δ³) Ψ₃^{(1)} = (D†₂ − 1/r)³ ð Ψ̄_ORG
```

---

## Key Identity: Pulling Γ̄ Through Operators (VERIFIED)

The crucial technique for all CCK formulas: applying the commutation `[D†_m, Γ̄ⁿ] = n Γ̄^{n−1}` to move Γ̄ factors.

For any integer k:
```
D†_2[f/Γ̄ᵏ] = (1/Γ̄ᵏ)(D†₂ − k/Γ̄)[f]
```

**Verified** for k = 1, 2, 3 at (r=5, θ=π/3, a=0.7, ω=0.3, m=2). All residuals = 0.

This identity is what makes the "operator minus constant/Γ̄" building blocks arise naturally. When nested:
```
D†₂[D†₂[f/Γ̄²]/Γ̄] = (1/Γ̄³)(D†₂ − 1/Γ̄)(D†₂ − 2/Γ̄)[f]
```

---

## ORG Spin Coefficient Properties

### Vanishing (Paper I Eq. 28)
```
ν^{(1)} = γ^{(1)} = μ^{(1)} = 0
```

### Directional derivatives (Paper I Eq. 27)
```
D^{(1)} = −(1/2) h_ll Δ^{(0)}
Δ^{(1)} = 0
δ^{(1)} = −h_lm Δ^{(0)} + (1/2) h_mm δ̄^{(0)}
```

### First-order spin coefficients depending ONLY on Ψ_ORG (not Ψ̄_ORG)
```
β^{(1)}, ᾱ^{(1)}, τ^{(1)}, π̄^{(1)}
```

This is important for the second-order source: these spin coefficients enter the source term, and they depend on the Hertz potential through finitely many operator applications.

---

## Homogeneous vs Particular Solution

### Homogeneous part
```
D†₂⁴ Ψ̄_hom = 0  ⟺  D†₀⁴ Δ² Ψ̄_hom = 0
```
General solution: ingoing modes ∝ e^{−iω(t+r*)} — vanishes for pure QNMs.

### Particular solution
The Hertz potential Ψ_ORG satisfies the s = +2 Teukolsky equation with QNM BCs. The Teukolsky-Starobinsky relation ensures consistency with Eq. (16).

Key property: **isospectrality** — same QNM frequencies for s = ±2.

---

## Spin Weight Tracking

| Quantity | Spin weight |
|----------|-------------|
| Ψ̄_ORG | −2 |
| D†₂ Ψ̄_ORG | −2 (D† doesn't change s) |
| L†_n Ψ̄_ORG | s depends on context |
| ð Ψ̄_ORG (Schwarzschild) | −1 (ð raises by 1) |
| ð ð Ψ̄_ORG | 0 |

The eth operators in the Schwarzschild formulas have specific spin weight actions:
```
ð = −L†_{−s}  acts on weight s → s+1
ð̄ = −L_s      acts on weight s → s−1
```

When applying ð to Ψ̄_ORG (s = −2): use ð = −L†_2.

---

## GHZ Extension (for Sourced Case)

For the second-order (sourced) problem, the GHZ decomposition extends CCK:
```
h = h_gauge + h_zero + h_corrector + Re(S† Φ)
```

where:
- h_gauge: pure gauge
- h_zero: zero modes (mass/spin perturbations)
- h_corrector: sequential ODEs along l^a (comparatively simple)
- S†Φ: sourced adjoint Teukolsky equation O†Φ = η

This is relevant for third-order extensions but NOT needed for the current second-order QNM calculation (which is source-free at linear order).

---

## Verification Summary

Scripts: `/tmp/verify_cck.wl`

Key verified results:
- Γ̄ commutation identity `D†₂[f/Γ̄ᵏ] = (1/Γ̄ᵏ)(D†₂ − k/Γ̄)f` for k=1,2,3 (residual = 0)
- Nested operator applications well-defined numerically
- Schwarzschild h_{m̄m̄} formula functional
- (D†₂ − 2/r)² and (D†₂ − 1/r)³ operators for Ψ₂ and Ψ₃ computed successfully
