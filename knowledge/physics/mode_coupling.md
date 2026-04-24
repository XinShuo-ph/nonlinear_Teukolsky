# Quadratic Mode Coupling Classification

All equations from Khera, Ma, Yang, arXiv:2410.14529, unless noted.

## QQNM Notation

A quadratic quasinormal mode (QQNM) frequency component is denoted:
```
(ℓ₁, m₁, n₁, p₁)
(ℓ₂, m₂, n₂, p₂)
```

Its time-azimuthal dependence:
```
~ exp(−i(ω^{p₁}_{ℓ₁m₁n₁} + ω^{p₂}_{ℓ₂m₂n₂})t) exp(i(m₁+m₂)φ)
```

## Four Coupling Channels

Given parent modes (ℓ₁,m₁,n₁,p₁) and (ℓ₂,m₂,n₂,p₂), four linear QNMs participate:
```
(ℓ₁, m₁, n₁, p₁)    with amplitude A₁
(ℓ₁, −m₁, n₁, −p₁)  with amplitude A₋₁ (mirror of mode 1)
(ℓ₂, m₂, n₂, p₂)    with amplitude A₂
(ℓ₂, −m₂, n₂, −p₂)  with amplitude A₋₂ (mirror of mode 2)
```

The four channels producing the same QQNM frequency:
```
++: (ℓ₁,m₁,n₁,p₁) ⊗ (ℓ₂,m₂,n₂,p₂)         → A₁·A₂
+−: (ℓ₁,m₁,n₁,p₁) ⊗ (ℓ₂,−m₂,n₂,−p₂)       → A₁·Ā₋₂
−+: (ℓ₁,−m₁,n₁,−p₁) ⊗ (ℓ₂,m₂,n₂,p₂)       → Ā₋₁·A₂
−−: (ℓ₁,−m₁,n₁,−p₁) ⊗ (ℓ₂,−m₂,n₂,−p₂)     → Ā₋₁·Ā₋₂
```

## Amplitude Relation (Eq. 6 of 2410.14529)

```
A_Q = R_{++} A₁A₂ + R_{+−} A₁Ā₋₂ + R_{−+} Ā₋₁A₂ + R_{−−} Ā₋₁Ā₋₂
```

where the R coefficients are intrinsic to the Kerr BH (depend only on spin χ).

## Key Result: R_{−−} = 0

The (−−) channel vanishes identically for ALL parent modes and ALL BH spins.
Physical reason: Weyl scalars contain only the "direct" frequency, not the conjugated one.

## Nonprecessing Binary Simplification (Eq. 7 of 2410.14529)

For nonprecessing systems, reflection symmetry gives:
```
A₋₁ = (−1)^{ℓ₁} Ā₁
A₋₂ = (−1)^{ℓ₂} Ā₂
```

The total amplitude ratio becomes:
```
R^total = A_Q/(A₁A₂)
        = R_{++} + (−1)^{ℓ₂} R_{+−} + (−1)^{ℓ₁} R_{−+} + (−1)^{ℓ₁+ℓ₂} R_{−−}
```

Since R_{−−} = 0:
```
R^total = R_{++} + (−1)^{ℓ₂} R_{+−} + (−1)^{ℓ₁} R_{−+}
```

## Parity Symmetry for Amplitude Ratios (from 2410.14529 supplementary)

For conjugate quadratic mode Q̄:
```
R^{Q̄,ℓ'}_{c₁c₂} = (−1)^{ℓ'+ℓ₁+ℓ₂} R̄^{Q,ℓ'}_{c₁c₂}
```

This reduces 12 independent ratios to 6.

## Angular Selection Rule

A QQNM with parents (m₁, m₂) appears ONLY in the m = m₁ + m₂ harmonic.

## Polynomial Fit for R (Eq. from 2410.14529)

For each channel, R is fit as:
```
R = A exp(iφ)
A = Σᵢ₌₀⁷ Aᵢ χⁱ
φ = Σᵢ₌₀⁷ φᵢ χⁱ
```

Fit coefficients for various QQNMs are tabulated in 2410.14529 supplementary.

## Reference Values

### Schwarzschild (χ = 0), (220+) × (220+) → (4,4)
```
R^total = 0.1534 exp(−0.06787i)
```

This agrees with Bucciotti et al. and Bourg et al.

## Extension to Third Order

For third-order Teukolsky (future work):
- Need G_ab⁽³⁾[h⁽¹⁾, h⁽¹⁾, h⁽¹⁾] (trilinear)
- Also need G_ab⁽²⁾[h⁽¹⁾, h⁽²⁾] (coupling of 1st and 2nd order)
- Source frequencies: all sums/differences of three QNM frequencies
- 2508.13294 shows these third-order effects manifest as turbulence
