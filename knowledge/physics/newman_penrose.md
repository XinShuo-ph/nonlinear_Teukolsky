# Newman-Penrose Formalism Reference

All equations from Ma & Yang, arXiv:2401.15516 (Paper I), unless noted.

## Kinnersley Tetrad (Eq. 2 of Paper I)

In Boyer-Lindquist coordinates (t, r, θ, φ), components given as (t, r, θ, φ):
```
l^μ = (1/Δ)(r²+a², Δ, 0, a)
n^μ = (1/(2Σ))(r²+a², −Δ, 0, a)
m^μ = (1/(√2 Γ))(i a sinθ, 0, 1, i cscθ)
m̄^μ = (1/(√2 Γ̄))(−i a sinθ, 0, 1, −i cscθ)
```

where Γ = r + i a cosθ.

### Tetrad Normalization
```
l·n = 1,   m·m̄ = −1
l·l = n·n = m·m = m̄·m̄ = 0
l·m = l·m̄ = n·m = n·m̄ = 0
```

Metric reconstruction: g^μν = l^μ n^ν + n^μ l^ν − m^μ m̄^ν − m̄^μ m^ν

## Background NP Spin Coefficients (Eq. 3 of Paper I)

### Vanishing coefficients (Kinnersley tetrad is special)
```
κ⁽⁰⁾ = σ⁽⁰⁾ = λ⁽⁰⁾ = ν⁽⁰⁾ = ε⁽⁰⁾ = 0
```

### Non-vanishing coefficients
```
ρ⁽⁰⁾  = −1/Γ̄
β⁽⁰⁾  = cotθ / (2^(3/2) Γ)
π⁽⁰⁾  = i a sinθ / (√2 Γ̄²)
τ⁽⁰⁾  = −i a sinθ / (√2 Σ)
μ⁽⁰⁾  = −Δ / (2Σ Γ̄)
γ⁽⁰⁾  = μ⁽⁰⁾ + (r−1)/(2Σ)
α⁽⁰⁾  = π⁽⁰⁾ − β̄⁽⁰⁾
```

where β̄⁽⁰⁾ = cotθ / (2^(3/2) Γ̄).

### Background Weyl Scalars
```
Ψ₀⁽⁰⁾ = Ψ₁⁽⁰⁾ = Ψ₃⁽⁰⁾ = Ψ₄⁽⁰⁾ = 0
Ψ₂⁽⁰⁾ = −1/Γ̄³
```

This is Petrov Type D: only Ψ₂ is nonzero.

### Schwarzschild Limits (a → 0)
```
ρ⁽⁰⁾ → −1/r,  β⁽⁰⁾ → cotθ/(2√2 r),  π⁽⁰⁾ → 0,  τ⁽⁰⁾ → 0
μ⁽⁰⁾ → −Δ/(2r²),  γ⁽⁰⁾ → μ⁽⁰⁾ + (r−1)/(2r²) = −1/(2r) + 1/r²
α⁽⁰⁾ → −β̄⁽⁰⁾ = −cotθ/(2√2 r)
Ψ₂⁽⁰⁾ → −1/r³
```

## NP Directional Derivative Operators (Eq. 4 of Paper I)

```
D⁽⁰⁾   = l^μ ∇_μ = ∂_r + (r²+a²)/Δ ∂_t + a/Δ ∂_φ
Δ⁽⁰⁾   = n^μ ∇_μ = −(Δ/(2Σ))(∂_r − (r²+a²)/Δ ∂_t − a/Δ ∂_φ)
δ⁽⁰⁾   = m^μ ∇_μ = (1/(√2 Γ))(∂_θ + i cscθ ∂_φ + i a sinθ ∂_t)
δ̄⁽⁰⁾   = m̄^μ ∇_μ = (1/(√2 Γ̄))(∂_θ − i cscθ ∂_φ − i a sinθ ∂_t)
```

**Warning**: The operator Δ⁽⁰⁾ must not be confused with the scalar Δ = r²−2r+a².

## Chandrasekhar Derivative Operators (Eq. 5 of Paper I)

These are the workhorses of all calculations. They factor out tetrad-dependent prefactors.

### Full (t, φ)-dependent form
```
D_n     = ∂_r + (r²+a²)/Δ ∂_t + a/Δ ∂_φ + 2n(r−1)/Δ
D_n†    = ∂_r − (r²+a²)/Δ ∂_t − a/Δ ∂_φ + 2n(r−1)/Δ
L_n†    = ∂_θ + i cscθ ∂_φ + i a sinθ ∂_t + n cotθ
L_n     = ∂_θ − i cscθ ∂_φ − i a sinθ ∂_t + n cotθ
```

### Frequency-domain form (acting on e^{imφ − iωt})
```
D_n     = ∂_r − iK/Δ + 2n(r−1)/Δ
D_n†    = ∂_r + iK/Δ + 2n(r−1)/Δ
L_n†    = ∂_θ − P + n cotθ
L_n     = ∂_θ + P + n cotθ
```
where:
```
K = (r²+a²)ω − am
P = −a ω sinθ + m cscθ
```

**Convention note**: K follows Teukolsky's convention, which differs from Chandrasekhar's by a sign.

### Connection to NP operators (Eq. 7 of Paper I)
```
δ⁽⁰⁾ + 2n β⁽⁰⁾          = (1/(√2 Γ)) L_n†
δ̄⁽⁰⁾ + 2n β̄⁽⁰⁾          = (1/(√2 Γ̄)) L_n
Δ⁽⁰⁾ − 2n(γ−μ)⁽⁰⁾       = −(Δ/(2Σ)) D_n†
D⁽⁰⁾                      = D_0
```

### Commutation Relations (Eq. 12 of Paper I) — CRITICAL

These are the backbone of all symbolic manipulations:

**Radial:**
```
Δ D_{n+1}   = D_n Δ           (pull Δ through D)
Δ D_{n+1}†  = D_n† Δ          (pull Δ through D†)
[D_m†, Γ^n]  = n Γ^{n-1}       (D† differentiates Γ)
[D_m†, Γ̄^n]  = n Γ̄^{n-1}       (D† differentiates Γ̄)
```

**Angular:**
```
sinθ L_{n+1}   = L_n sinθ       (pull sinθ through L)
sinθ L_{n+1}†  = L_n† sinθ      (pull sinθ through L†)
[L_m†, Γ^n]    = −in a Γ^{n-1} sinθ
[L_m†, Γ̄^n]    = in a Γ̄^{n-1} sinθ
```

**Key property**: These commutations preserve the structural forms:
```
[L...† − (.../ Γ + .../Γ̄) i a sinθ]    (angular building block)
[D...† + (.../ Γ + .../Γ̄)]              (radial building block)
```

## General Operator Combinations (Eq. 8-9 of Paper I)

Two fundamental building blocks encountered in calculations:
```
δ⁽⁰⁾ − p β⁽⁰⁾ − q ᾱ⁽⁰⁾ + m π̄⁽⁰⁾ + n τ⁽⁰⁾
  = (1/(√2 Γ))[L†_{(q-p)/2} − ((m-q)/Γ + n/Γ̄) i a sinθ]

Δ⁽⁰⁾ − p γ⁽⁰⁾ − q γ̄⁽⁰⁾ + m μ̄⁽⁰⁾ + n μ⁽⁰⁾
  = −(Δ/(2Σ))[D†_{(p+q)/2} + (m-q)/Γ + (n-p)/Γ̄]
```

The subscripts (q-p)/2 and (p+q)/2 are the spin and boost weights in the GHP formalism.

## GHP Operators (Eq. 14-15 of Paper I)

```
þ    = D_0
þ'   = −(Δ/(2Σ))(D†_{(p+q)/2} − q/Γ − p/Γ̄)
ð     = (1/(√2 Γ))[L†_{(q-p)/2} + iq a sinθ/Γ]
ð'    = (1/(√2 Γ̄))[L_{(p-q)/2} − ip a sinθ/Γ̄]
```

## Schwarzschild Limit: L† and eth operators (Eq. 16 of Paper I)
```
−L†_{-s} = ð  = −(∂_θ − m cscθ − s cotθ)
−L_s     = ð̄  = −(∂_θ + m cscθ + s cotθ)
```

These are the standard spin-raising/lowering operators for spin-weighted spherical harmonics.
