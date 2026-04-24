# Teukolsky Equation Reference

All equations from Ma & Yang, arXiv:2401.15516 (Paper I), unless noted.

## Linear Teukolsky Equation

### Operator Form (Eq. 17 of Paper I)
```
T[ₛψ⁽¹⁾] = 0
```
where ₂ψ⁽¹⁾ = Ψ₀⁽¹⁾ and ₋₂ψ⁽¹⁾ = Γ̄⁴ Ψ₄⁽¹⁾ (no matter sources).

### Full Teukolsky Operator (Eq. 18 of Paper I)

In Boyer-Lindquist coordinates, the Teukolsky operator T with spin weight s:
```
T = [(r²+a²)²/Δ − a²sin²θ] ∂²/∂t²
    + (4ar/Δ) ∂²/∂t∂φ
    + [a²/Δ − 1/sin²θ] ∂²/∂φ²
    − Δ⁻ˢ ∂/∂r(Δˢ⁺¹ ∂/∂r)
    − (1/sinθ) ∂/∂θ(sinθ ∂/∂θ)
    − 2s [a(r−1)/Δ + i cosθ/sin²θ] ∂/∂φ
    − 2s [(r²−a²)/Δ − r − i a cosθ] ∂/∂t
    + (s² cot²θ − s)
```

### Separated Form

Decomposition: ₛψ⁽¹⁾ = ₛR_lmω(r) · ₛS_lmω(θ) · e^{i(mφ − ωt)}

#### Radial Equations (Eq. 19 of Paper I)

For s = +2 (Ψ₀):
```
(Δ D₁ D₂† + 6iωr) ₊₂R = ₊₂λ · ₊₂R
```

For s = −2 (Γ̄⁴Ψ₄):
```
(Δ D₋₁† D₀ − 6iωr) ₋₂R = ₋₂λ · ₋₂R
```

where ₛλ_lmω are angular eigenvalues (separation constants).

#### Angular Equation

The angular part ₛS_lmω(θ) satisfies the spin-weighted spheroidal harmonic equation with eigenvalue ₛλ_lmω.

## Leaver's Method (Eq. 20 of Paper I)

Analytic representation for the radial function with QNM boundary conditions (ingoing at horizon, outgoing at infinity):

```
ₛR_lmω = e^{iωr} (r−r₊)^{−s−iσ₊} (r−r₋)^{−1−s+2iω+iσ₊} Σₙ aₙ ((r−r₊)/(r−r₋))^n
```

where σ₊ = (ω r₊ − am/2)/√(1−a²).

### Three-Term Recurrence (Eq. 21)
```
α₀ a₁ + β₀ a₀ = 0
αₙ a_{n+1} + βₙ aₙ + γₙ a_{n-1} = 0
```
Coefficients α_n, β_n, γ_n given in Appendix A of Paper I.

### Leaver Factor X_L (Eq. 22 of Paper I)
```
X_L(r) = e^{iωr} (r−r₊)^{−iσ₊} (r−r₋)^{2iω+iσ₊}
       = e^{iω(r* − 4r₊ u/a) + imu}
```

Derivative:
```
X_L'(r) = (i X_L(r)/Δ)[am + ω(a²+r²−4r₊)]
```

## Hertz Potential and Leaver Representation (Eq. 27-28)

For the s = +2 radial function (Hertz potential):
```
₊₂R_lmω = X_L(r) (r−r₋)⁻¹ Δ⁻² Σₙ aₙ ((r−r₊)/(r−r₋))^n
```

Asymptotic behavior at infinity:
```
₊₂R_lmω → X_L(r) (r−r₋)⁻¹ Δ⁻² (Σₙ aₙ) [1 + a_Hertz/r + O(1/r²)]
```
where:
```
a_Hertz = (i/(2ω)) ₊₂λ − 4 + 2iam − r₋ − 4ir₊ω
```

## Second-Order Teukolsky Equation

### The Equation (from 2410.14529, Eq. 1)
```
T[Ψ₄⁽²⁾] = S₄⁽²⁾
```

### Metric Perturbation Expansion
```
g_ab = g°_ab + ε h_ab⁽¹⁾ + ε² h_ab⁽²⁾ + O(ε³)
```

### Einstein Tensor Expansion
```
G_ab[g] = ε G_ab⁽¹⁾[h⁽¹⁾] + ε² G_ab⁽¹⁾[h⁽²⁾] + ε² G_ab⁽²⁾[h⁽¹⁾, h⁽¹⁾] + O(ε³)
```

At second order: G_ab⁽¹⁾[h⁽²⁾] = −G_ab⁽²⁾[h⁽¹⁾, h⁽¹⁾]

The effective stress-energy tensor: T_ab = −G_ab⁽²⁾[h⁽¹⁾, h⁽¹⁾]/(8π)

### Source Term Formula (from 2410.14529 supplementary)
In GHP notation:
```
S = ½(ð'−τ̄−4τ')[(þ'−2ρ̄') T_{nm̄} − (ð'−τ̄) T_{nn}]
  + ½(þ'−4ρ'−ρ̄')[(ð'−2τ̄) T_{nm̄} − (þ'−ρ̄') T_{m̄m̄}]
```

### Source Structure in ORG (Eq. from 2410.14529 main text)
```
S₄⁽²⁾ = (...)⁽¹⁾ Ψ₄⁽¹⁾ + (...)⁽¹⁾ Ψ₃⁽¹⁾ + (...)⁽¹⁾ Ψ₂⁽¹⁾
```
The (...)⁽¹⁾ terms contain first-order quantities from the second parent mode.

**Key property**: For a QNM (l,m,n,p), the Weyl scalars Ψ₄⁽¹⁾, Ψ₃⁽¹⁾, Ψ₂⁽¹⁾ contain ONLY the frequency ω_{lmn}^p, NOT −ω̄_{lmn}^p. This is why the (−−) channel vanishes.

## Hyperboloidal Radial Teukolsky Equation (from 2410.14529 supplementary)

In compactified coordinates with R = 1/r and ψ_s = R^{1+2s} ψ°_s:
```
α ψ°_s + β ∂_R ψ°_s − (1 − 2MR² + a²R²)R² ∂²_R ψ°_s = −(Λ/2 + 1) ψ°_s
```

where Λ is the angular separation constant and α, β are given explicitly (see supplementary of 2410.14529 for full expressions).

## QNM Frequency Symmetry (Eq. 1 of 2410.14529)
```
ω^p_{ℓmn} = −ω̄^{-p}_{ℓ(-m)n}
```

Modes (m, p) and (−m, −p) are mirrors of each other.

## Key QNM Frequencies (Schwarzschild, l=2)

From Berti's tables:
- (l=2, m=2, n=0): ω ≈ 0.37367 − 0.08896i  (for M=1)
- (l=2, m=0, n=0): ω ≈ 0.37367 − 0.08896i  (same, m-independent for Schwarzschild)
