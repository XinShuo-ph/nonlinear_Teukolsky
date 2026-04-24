# CCK Metric Reconstruction & Hertz Potential

All equations from Ma & Yang, arXiv:2401.15516 (Paper I), Section III.

## Overview

The Chrzanowski-Cohen-Kegeles (CCK) method reconstructs the linearized metric from the Hertz potential Ψ_ORG, which satisfies the s=+2 Teukolsky equation. We use the Outgoing Radiation Gauge (ORG) because it is asymptotically flat.

## Hertz Potential

### Relation to Ψ₄ (Eq. 23 of Paper I)
```
Ψ₄⁽¹⁾ = (1/32)(Δ⁴/Γ̄⁴) D₂† D₂† D₂† D₂† Ψ̄_ORG
```

### Hertz Potential for a Single QNM (Eq. 26 of Paper I)
```
Ψ̄_ORG = ₊₂R_lmω(r) · ₊₂S_lmω(π−θ) · e^{imφ} · e^{−iω_lmn t}
       = (−1)^{m+l} · ₊₂R_lmω(r) · ₋₂S_lmω(θ) · e^{imφ} · e^{−iω_lmn t}
```

using the property: ₛS_lmω(π−θ) = (−1)^{m+l} ₋ₛS_lmω(θ)

### Connection to Ψ₀ (Eq. 24 of Paper I)
```
Ψ₀⁽¹⁾ = (1/8)[L₋₁† L₀† L₁† L₂† Ψ̄_ORG + 12 ∂_t Ψ_ORG]
```

### General Form with Both Frequency Components (Eq. 25)
```
Ψ_ORG = Σ_{lmn} B^(a)_lmω ₊₂R_lmω(r) ₊₂S_lmω(θ) e^{imφ} e^{−iω_lmn t}
       + B^(b)_lmω ₊₂R̄_lmω(r) ₊₂S̄_lmω(π−θ) e^{−imφ} e^{iω̄_lmn t}
```

## Metric Reconstruction in ORG

### Non-vanishing Metric Components

In ORG, only h_ll, h_lm̄, h_m̄m̄ and their complex conjugates are nonzero.

### Original NP Form (Eq. 29 of Paper I)
```
h_ll   = ρ̄⁻⁴(δ−3ᾱ−β+5π̄)(δ−4ᾱ+π̄) Ψ̄_ORG + c.c.
h_m̄m̄   = ρ̄⁻⁴(Δ+5μ̄−3γ̄+γ)(Δ+μ̄−4γ̄) Ψ̄_ORG
h_lm̄   = ½ρ̄⁻⁴(δ−3ᾱ+β+5π̄+τ)(Δ+μ̄−4γ̄) Ψ̄_ORG
        + ½ρ̄⁻⁴(Δ+5μ̄−μ−3γ̄−γ)(δ−4ᾱ+π̄) Ψ̄_ORG
```

### Chandrasekhar Operator Form (Eq. 30 of Paper I) — PREFERRED

```
h_ll   = (Γ²/2)(L₁† + 2ia sinθ/Γ) L₂† Ψ̄_ORG + c.c.

h_m̄m̄   = (Δ² Γ²)/(4 Γ̄²) (D₂† − 2/Γ) D₂† Ψ̄_ORG

h_lm̄   = −(Δ Γ²)/(2√2 Γ̄) [(a²sin2θ/Σ) D₂† + (D₂† − 2r/Σ) L₂†] Ψ̄_ORG
```

### Schwarzschild Limit (a → 0)
```
h_ll   = (r²/2) ð ð Ψ̄_ORG + c.c.
h_m̄m̄   = (Δ²/4)(D₂† − 2/r) D₂† Ψ̄_ORG
h_lm̄   = (rΔ)/(2√2) (D₂† − 2/r) ð Ψ̄_ORG
```

## Reconstructed Directional Derivatives (ORG) (Eq. 31)
```
D⁽¹⁾  = −½ h_ll Δ⁽⁰⁾
Δ⁽¹⁾  = 0
δ⁽¹⁾  = −h_lm Δ⁽⁰⁾ + ½ h_mm δ̄⁽⁰⁾
```

## Reconstructed Spin Coefficients (ORG)

### From Hertz potential only (not its conjugate):
```
β⁽¹⁾, ᾱ⁽¹⁾, τ⁽¹⁾, π̄⁽¹⁾  — depend only on Ψ_ORG (not Ψ̄_ORG)
```

### Vanishing in ORG:
```
ν⁽¹⁾ = γ⁽¹⁾ = μ⁽¹⁾ = 0
```

See Appendix B of Paper I for remaining spin coefficients.

## Weyl Scalars from Hertz Potential

### Ψ₂⁽¹⁾ (Eq. 34 of Paper I) — KEY RESULT
```
(16 Γ̄⁴/Δ²) Ψ₂⁽¹⁾ = Γ̄²(D₂† − 2/Γ̄)² L₁† L₂† Ψ̄_ORG
                      − 4ia sinθ Γ̄ (D₂† − 2/Γ̄)(D₂† − 1/Γ̄) L₂† Ψ̄_ORG
                      − 6a² sin²θ (D₂† − 2/Γ̄) D₂† Ψ̄_ORG
```

### Schwarzschild limit:
```
(16r²/Δ²) Ψ₂⁽¹⁾ = (D₂† − 2/r)² ð ð Ψ̄_ORG
```

### Ψ₃⁽¹⁾ (Eq. 42 of Paper I)
```
(8√2 Γ̄³/Δ) Ψ₃⁽¹⁾ = Γ̄(D₂† − 2/Γ̄) L₁† L₂† Ψ̄_ORG
                      − 3ia sinθ (D₂† − 1/Γ̄) L₂† Ψ̄_ORG
                      + Γ̄(a²sin2θ/Σ)(D₂† − 2/Γ̄) L₂† Ψ̄_ORG
                      − (2a²sin²θ/Γ̄)(D₂† − 2/Γ̄) D₂† Ψ̄_ORG
```

### Ψ₄⁽¹⁾ (Eq. 38 of Paper I)
From the definition: Ψ₄⁽¹⁾ = (1/32)(Δ⁴/Γ̄⁴) D₂†⁴ Ψ̄_ORG

All three Weyl scalars are expressed purely in terms of Chandrasekhar operators D₂† and L_n† acting on Ψ̄_ORG, which is the key advantage of the CCK approach.

## GHP Form of Reconstruction (from 2410.14529 supplementary)
```
h_ab = −½[n_a n_b (ð'−τ')(ð'−τ')
        + m̄_a m̄_b (þ'−ρ')(þ'−ρ')
        − n_(a m̄_b) ((ð'−τ'+τ̄)(þ'−ρ') + (þ'−ρ'+ρ̄')(ð'−τ'))] Φ + c.c.
```

## Important Properties

1. **h = h_ab m̄^a m̄^b only depends on Φ̄** (conjugate Hertz potential), not Φ directly
2. **ORG conditions**: certain tetrad/metric components vanish by gauge choice
3. **For a QNM with frequency ω**: the metric h⁽¹⁾ has BOTH ω and −ω̄ (from complex conjugation to make h real)
4. **Ψ₂, Ψ₃, Ψ₄ at linear order contain only ω** (not −ω̄) — this is why (−−) channel vanishes at 2nd order
