# Kerr Metric Reference

All equations referenced from Ma & Yang, arXiv:2401.15516 (Paper I), unless otherwise noted.
Convention: M = 1 (mass fixed), `a` denotes dimensionless spin. Metric signature (+, −, −, −).

## Boyer-Lindquist Coordinates (t, r, θ, φ)

### Metric (Eq. 1 of Paper I)
```
ds² = (Δ/Σ)(dt − a sin²θ dφ)² − (sin²θ/Σ)[(r²+a²)dφ − a dt]²
      − (Σ/Δ)dr² − Σ dθ²
```

### Auxiliary Functions
```
Σ = r² + a² cos²θ
Δ = r² − 2r + a²  (= (r − r₊)(r − r₋))
Γ = r + i a cosθ   (complex, fundamental in NP formalism)
Γ̄ = r − i a cosθ   (complex conjugate)
```

Note: Σ = Γ Γ̄

### Horizons
```
r₊ = 1 + √(1 − a²)    (event horizon, outer)
r₋ = 1 − √(1 − a²)    (Cauchy horizon, inner)
```

For Schwarzschild (a = 0): r₊ = 2, r₋ = 0.

### Tortoise Coordinate and Azimuthal Integral
Defined in Eq. (22) of Paper I:
```
dr*/dr = (r² + a²)/Δ
du/dr  = a/Δ
```

Explicit forms:
```
r* = r + (r₊/√(1−a²)) ln((r−r₊)/r₊) − (r₋/√(1−a²)) ln((r−r₋)/r₋)
u  = (a/(2√(1−a²))) ln((r−r₊)/(r−r₋))
```

### Metric Components (explicit)
In coordinates (t, r, θ, φ):
```
g_tt   =  (Δ − a²sin²θ)/Σ  =  1 − 2r/Σ
g_tφ   = −a sin²θ (r²+a² − Δ)/Σ  = −2ar sin²θ/Σ
g_rr   = −Σ/Δ
g_θθ   = −Σ
g_φφ   = −sin²θ [(r²+a²)² − Δ a²sin²θ]/Σ
```

Determinant: det(g) = −Σ² sin²θ

### Schwarzschild Limit (a → 0)
```
Σ → r²
Δ → r² − 2r = r(r − 2)
Γ → r
g_tφ → 0
ds² → (1 − 2/r)dt² − (1 − 2/r)⁻¹ dr² − r² dΩ²
```

## Hyperboloidal Coordinates (T, R, Θ, Φ)

From supplementary material of arXiv:2410.14529, Sec. 1:
```
dT = dt + (r²+a²)/Δ dr − 2(1 + 2M/r) dr
dΦ = dφ + a dr/Δ
R  = 1/r
Θ  = θ  (unchanged)
```

These coordinates:
- Are regular at the horizon and null infinity
- T = const slices are hyperboloidal (penetrate horizon, approach null infinity)
- R compactifies radially onto finite domain [0, 1/r₊]

## Key Properties for Computations

1. **Δ vanishes at horizons**: Δ(r₊) = 0, Δ(r₋) = 0
2. **Σ is always positive**: Σ > 0 for r > 0
3. **Γ is complex**: Only real when a = 0 (Schwarzschild)
4. **Factorization**: Σ = Γ Γ̄, useful for simplifying NP expressions
