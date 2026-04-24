# Kerr Metric Reference

## Boyer-Lindquist Coordinates (t, r, θ, φ)

### Metric
```
ds² = (1 - 2Mr/Σ)dt² + (4Mar sin²θ/Σ)dt dφ - (Σ/Δ)dr² - Σ dθ² 
      - (r² + a² + 2Ma²r sin²θ/Σ)sin²θ dφ²
```
Signature: (+−−−)

### Key Functions
- **Δ(r)** = r² − 2Mr + a²
- **Σ(r,θ)** = r² + a² cos²θ
- **K(r,ω,m,a)** = (r² + a²)ω − am
- **Γ(r,θ,a)** = r − ia cosθ (complex radial-angular variable; Γ̄ = r + ia cosθ)

### Horizons
- **Outer horizon**: r₊ = M + √(M² − a²)
- **Inner horizon**: r₋ = M − √(M² − a²)
- **Δ(r) = (r − r₊)(r − r₋)**
- **Extremal limit**: a → M, r₊ → M, Δ → (r − M)²

### Angular Velocity and Surface Gravity
- **Horizon angular velocity**: Ω_H = a/(r₊² + a²) = a/(2Mr₊)
- **Surface gravity**: κ = (r₊ − r₋)/(2(r₊² + a²)) = √(M² − a²)/(2Mr₊)

### Tortoise Coordinate
- dr*/dr = (r² + a²)/Δ
- r* = r + (r₊² + a²)/(r₊ − r₋) ln|r − r₊| − (r₋² + a²)/(r₊ − r₋) ln|r − r₋|

### Schwarzschild Limit (a = 0)
- Δ → r² − 2Mr = r(r − 2M)
- Σ → r²
- K → r²ω
- r₊ → 2M, r₋ → 0
- Ω_H → 0
- κ → 1/(4M)

## Eddington-Finkelstein Coordinates

### Ingoing (v, r, θ, φ̃)
- v = t + r* (advanced time)
- φ̃ = φ + ∫ a/Δ dr

### Outgoing (u, r, θ, φ*)
- u = t − r* (retarded time)  
- φ* = φ − ∫ a/Δ dr
- Used in GHZ paper for corrector tensor ODEs

## Useful Identities
- Σ Δ = (r² + a²)² − a²Δ sin²θ (for metric determinant)
- det(g) = −Σ² sin²θ
- 2Mr₊ = r₊² + a² (from Δ(r₊) = 0)

## Wolfram Implementation
```mathematica
KerrDelta[r_, M_, a_] := r^2 - 2 M r + a^2
KerrSigma[r_, theta_, a_] := r^2 + a^2 Cos[theta]^2
KerrK[r_, omega_, m_, a_] := (r^2 + a^2) omega - a m
KerrRplus[M_, a_] := M + Sqrt[M^2 - a^2]
KerrRminus[M_, a_] := M - Sqrt[M^2 - a^2]
KerrOmegaH[M_, a_] := a / (2 M KerrRplus[M, a])
KerrSurfaceGravity[M_, a_] := Sqrt[M^2 - a^2] / (2 M KerrRplus[M, a])
```
