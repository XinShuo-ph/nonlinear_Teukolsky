# Key Equations Quick Reference

Convention: M = 1, (+−−−), Kinnersley tetrad, ORG gauge, e^{−iωt+imφ} mode decomposition.
All equations verified computationally unless noted.

---

## 1. Kerr Geometry

```
Δ = r² − 2r + a²                        Σ = r² + a² cos²θ
K = (r²+a²)ω − am                       Γ = r + ia cosθ
r± = 1 ± √(1−a²)                        Ω_H = a/(2r₊)
κ = √(1−a²)/(2r₊)                       dr*/dr = (r²+a²)/Δ
```

Key identities: Δ = (r−r₊)(r−r₋),  r₊² + a² = 2r₊,  det(g) = −Σ² sin²θ.

---

## 2. Kinnersley Tetrad

```
l^μ = (1/Δ)(r²+a², Δ, 0, a)            l·n = 1
n^μ = (1/(2Σ))(r²+a², −Δ, 0, a)        m·m̄ = −1
m^μ = (1/(√2 Γ))(ia sinθ, 0, 1, i cscθ)
```

---

## 3. Non-Vanishing Background Spin Coefficients

```
ρ = −1/Γ̄                    β = cotθ/(2√2 Γ)
π = ia sinθ/(√2 Γ̄²)         τ = −ia sinθ/(√2 Σ)
μ = −Δ/(2Σ Γ̄)               γ = μ + (r−1)/(2Σ)
α = π − β̄                    Ψ₂ = −1/Γ̄³
```

Vanishing: κ = σ = λ = ν = ε = 0.

---

## 4. Chandrasekhar Operators (frequency domain)

```
D_n f   = f' − iK/Δ · f + 2n(r−1)/Δ · f
D†_n f  = f' + iK/Δ · f + 2n(r−1)/Δ · f
L†_n f  = ∂_θf − P · f + n cotθ · f        P = −aω sinθ + m cscθ
L_n f   = ∂_θf + P · f + n cotθ · f
```

---

## 5. Commutation Relations (ALL VERIFIED)

```
Δ D_{n+1} = D_n Δ                  Δ D†_{n+1} = D†_n Δ
sinθ L_{n+1} = L_n sinθ            sinθ L†_{n+1} = L†_n sinθ
[D†_m, Γⁿ] = n Γ^{n−1}            [D†_m, Γ̄ⁿ] = n Γ̄^{n−1}
[L†_m, Γⁿ] = −ina Γ^{n−1} sinθ    [L†_m, Γ̄ⁿ] = +ina Γ̄^{n−1} sinθ
```

Derived identity: D†₂[f/Γ̄ᵏ] = (1/Γ̄ᵏ)(D†₂ − k/Γ̄)f  (verified for k = 1,2,3)

---

## 6. NP ↔ Chandrasekhar Relations

```
D^{(0)} = D_0
δ^{(0)} + 2n β^{(0)} = (1/(√2 Γ)) L†_n
Δ^{(0)} − 2n(γ−μ)^{(0)} = −(Δ/(2Σ)) D†_n
```

Schwarzschild: −L†_{−s} = ð,  −L_s = ð̄.

---

## 7. GHP Operators in Chandrasekhar Form

```
þ   = D_0
þ'  = −(Δ/(2Σ))(D†_{(p+q)/2} − q/Γ − p/Γ̄)
ð    = (1/(√2 Γ))(L†_{(q−p)/2} + iqa sinθ/Γ)
ð'   = (1/(√2 Γ̄))(L_{(p−q)/2} − ipa sinθ/Γ̄)
```

---

## 8. Radial Teukolsky Equation

### Chandrasekhar form (VERIFIED for s = −2)
```
s = −2: (Δ D†_{−1} D_0 − 6iωr) R = λ R
s = +2: (Δ D_1 D†_2 + 6iωr) R = λ R
```

### Standard form
```
Δ^{−s} d/dr(Δ^{s+1} dR/dr) + [K² − 2is(r−1)K]/Δ R + 4isωr R = λ R
```

Angular eigenvalue: λ(a=0) = (l−1)(l+2).

---

## 9. Leaver Representation

```
R_s = e^{iωr} (r−r₊)^{−s−iσ₊} (r−r₋)^{−1−s+2iω+iσ₊} Σ aₙ ((r−r₊)/(r−r₋))^n
σ₊ = (ωr₊ − am/2)/√(1−a²)
```

Three-term: α₀a₁ + β₀a₀ = 0,  αₙaₙ₊₁ + βₙaₙ + γₙaₙ₋₁ = 0.

---

## 10. Hertz Potential (ORG)

```
Ψ̄_ORG = (−1)^{m+l} ₊₂R_{lmω}(r) ₋₂S_{lmω}(θ) e^{imφ−iωt}
Ψ₄^{(1)} = (1/32)(Δ⁴/Γ̄⁴) D†₂⁴ Ψ̄_ORG
```

---

## 11. CCK Metric (Kerr)

```
h_ll  = (Γ²/2)(L†_1 + 2ia sinθ/Γ) L†_2 Ψ̄_ORG + c.c.
h_m̄m̄ = (Δ²Γ²)/(4Γ̄²) (D†_2 − 2/Γ) D†_2 Ψ̄_ORG
```

---

## 12. Weyl Scalar Reconstruction

```
Ψ₂^{(1)}: (16Γ̄⁴/Δ²) Ψ₂^{(1)} = Γ̄²(D†₂ − 2/Γ̄)² L†_1 L†_2 Ψ̄_ORG − 4iasinθ Γ̄(D†₂ − 2/Γ̄)(D†₂ − 1/Γ̄)L†_2 Ψ̄_ORG − 6a²sin²θ(D†₂ − 2/Γ̄)D†₂ Ψ̄_ORG

Ψ₃^{(1)}: (16√2 Γ̄³/Δ³) Ψ₃^{(1)} = −(L†_2 − 3iasinθ/Γ̄)(D†₂ − 1/Γ̄)³ Ψ̄_ORG + (6iasinθ/Γ̄²)(D†₂ − 2/Γ̄)² Ψ̄_ORG
```

Schwarzschild: Ψ₂ ∝ (D†₂ − 2/r)² ð² Ψ̄,  Ψ₃ ∝ (D†₂ − 1/r)³ ð Ψ̄.

---

## 13. Second-Order Source Structure

```
2Γ̄⁴Σ S₄^{(2)} × 16/Δ⁶ = A₁[L†₂S]² + A₂[S·L†₁L†₂S] + A₃[3iasinθ·S·L†₂S] + A₄[asinθ·S]²
```

A₁–A₄: radial functions built from products of D†₂ⁿR (n = 0,...,6).
Four coupling channels: ++, +−, −+, −−.  R_{−−} = 0.

---

## 14. Reference QNM Values

| Mode | a | ω (BHPT verified) |
|------|---|-----|
| l=2, m=2, n=0 | 0 | 0.37367168 − 0.08896232i |
| l=3, m=2, n=0 | 0 | 0.59944329 − 0.09270305i |

---

## 15. Schwarzschild Limits

| Quantity | a→0 |
|----------|-----|
| Δ | r(r−2) |
| Σ | r² |
| K | r²ω |
| Γ, Γ̄ | r |
| ρ | −1/r |
| Ψ₂ | −1/r³ |
| L†₋ₛ | −ð |
| A₃, A₄ | 0 |
