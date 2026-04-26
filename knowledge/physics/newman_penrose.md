# Newman-Penrose Formalism Reference

All quantities verified with `wolframscript`. Convention: M = 1, signature (+−−−), Kinnersley tetrad.
Source: Ma & Yang (2401.15516) Section II; Chandrasekhar Ch. 8.

---

## Kinnersley Tetrad (Paper I Eq. 2)

Contravariant components (t, r, θ, φ):
```
l^μ = (1/Δ)(r²+a², Δ, 0, a)
n^μ = (1/(2Σ))(r²+a², −Δ, 0, a)
m^μ = (1/(√2 Γ))(ia sinθ, 0, 1, i cscθ)
m̄^μ = (1/(√2 Γ̄))(−ia sinθ, 0, 1, −i cscθ)
```

where Γ = r + ia cosθ, Γ̄ = r − ia cosθ.

### Normalization (verified symbolically)
- l · n = 1
- m · m̄ = −1
- l · l = n · n = m · m = m̄ · m̄ = 0
- l · m = l · m̄ = n · m = n · m̄ = 0

### Wolfram Implementation
```mathematica
lt[r_, a_] := (r^2 + a^2)/Delta[r, a];
lr[r_, a_] := 1;
lth[] := 0;
lphi[r_, a_] := a/Delta[r, a];

nt[r_, theta_, a_] := (r^2 + a^2)/(2 Sigma[r, theta, a]);
nr[r_, theta_, a_] := -Delta[r, a]/(2 Sigma[r, theta, a]);
nth[] := 0;
nphi[r_, theta_, a_] := a/(2 Sigma[r, theta, a]);

mt[r_, theta_, a_] := I a Sin[theta]/(Sqrt[2] Gamma0[r, theta, a]);
mr[] := 0;
mth[r_, theta_, a_] := 1/(Sqrt[2] Gamma0[r, theta, a]);
mphi[r_, theta_, a_] := I Csc[theta]/(Sqrt[2] Gamma0[r, theta, a]);
```

---

## Background Spin Coefficients (Paper I Eq. 3)

### Vanishing coefficients (Kinnersley tetrad, Type D)
```
κ = σ = λ = ν = ε = 0
```

### Non-vanishing coefficients
| Coefficient | Expression | Schwarzschild (a→0) |
|-------------|-----------|-------------------|
| ρ | −1/Γ̄ | −1/r |
| β | cotθ / (2√2 Γ) | cotθ / (2√2 r) |
| π | ia sinθ / (√2 Γ̄²) | 0 |
| τ | −ia sinθ / (√2 Σ) | 0 |
| μ | −Δ / (2Σ Γ̄) | −(r−2)/(2r²) |
| γ | μ + (r−M)/(2Σ) | −(r−2)/(2r²) + (r−1)/(2r²) |
| α | π − β̄ | −cotθ / (2√2 r) |

**Verified numerically at (r=5, θ=π/3, a=0.7):**
- ρ = −0.19902 − 0.01393i
- β = 0.04063 − 0.00284i
- π = −0.00238 + 0.01690i
- τ = −0.01706i
- μ = −0.06136 − 0.00430i
- γ = 0.01825 − 0.00430i
- α = −0.04300 + 0.01405i

### Useful derived quantities
```
γ − μ = (r − M)/(2Σ)       [pure real, no Γ̄ dependence]
γ̄ − μ̄ = (r − M)/(2Σ)       [same, since (r−M)/(2Σ) is real]
```

### Wolfram Implementation
```mathematica
NPSpinCoefficients[r_, theta_, a_] := <|
  "rho" -> -1/Gamma0bar[r, theta, a],
  "beta" -> Cot[theta]/(2^(3/2) Gamma0[r, theta, a]),
  "pi" -> I a Sin[theta]/(Sqrt[2] Gamma0bar[r, theta, a]^2),
  "tau" -> -I a Sin[theta]/(Sqrt[2] Sigma[r, theta, a]),
  "mu" -> -Delta[r, a]/(2 Sigma[r, theta, a] Gamma0bar[r, theta, a]),
  "gamma" -> -Delta[r, a]/(2 Sigma[r, theta, a] Gamma0bar[r, theta, a]) + (r - 1)/(2 Sigma[r, theta, a]),
  "alpha" -> I a Sin[theta]/(Sqrt[2] Gamma0bar[r, theta, a]^2) - Cot[theta]/(2^(3/2) Gamma0bar[r, theta, a])
|>;
```

---

## Background Weyl Scalars

Type D spacetime: only Ψ₂ ≠ 0.
```
Ψ₀ = Ψ₁ = Ψ₃ = Ψ₄ = 0     (background)
Ψ₂ = −M/Γ̄³ = −M(r − ia cosθ)⁻³
```

Schwarzschild limit: Ψ₂ = −M/r³.

**Verified at (r=5, θ=π/3, a=0.7):** Ψ₂ = −0.00777 − 0.00165i.

---

## NP Derivative Operators (Paper I below Eq. 3)

Acting on functions multiplied by e^{−iωt+imφ}:
```
D^{(0)} f = l^μ ∂_μ f = ∂_r f + [(r²+a²)/Δ] ∂_t f + [a/Δ] ∂_φ f
           → ∂_r f − iK/Δ · f    [on e^{−iωt+imφ}]

Δ^{(0)} f = n^μ ∂_μ f = −Δ/(2Σ) [∂_r − (r²+a²)/Δ ∂_t − a/Δ ∂_φ] f
           → −Δ/(2Σ) [∂_r + iK/Δ] f    [on e^{−iωt+imφ}]

δ^{(0)} f = m^μ ∂_μ f = 1/(√2 Γ) [∂_θ + i cscθ ∂_φ + ia sinθ ∂_t] f
           → 1/(√2 Γ) [∂_θ − P] f    [on e^{−iωt+imφ}]
```

---

## Chandrasekhar Operators (Paper I Eqs. 8, 9)

### Full (t,φ)-dependent form
```
D_n     = ∂_r + [(r²+a²)/Δ] ∂_t + [a/Δ] ∂_φ + 2n(r−M)/Δ
D_n†    = ∂_r − [(r²+a²)/Δ] ∂_t − [a/Δ] ∂_φ + 2n(r−M)/Δ
L_n†    = ∂_θ + i cscθ ∂_φ + ia sinθ ∂_t + n cotθ
L_n     = ∂_θ − i cscθ ∂_φ − ia sinθ ∂_t + n cotθ
```

### Frequency-domain form (acting on e^{−iωt+imφ})
```
D_n f   = ∂_r f − iK/Δ · f + 2n(r−M)/Δ · f
D_n† f  = ∂_r f + iK/Δ · f + 2n(r−M)/Δ · f
L_n† f  = ∂_θ f − P · f + n cotθ · f
L_n f   = ∂_θ f + P · f + n cotθ · f
```

where K = (r²+a²)ω − am,  P = −aω sinθ + m cscθ.

**Note:** K uses Teukolsky convention (differs from Chandrasekhar by a minus sign).

### Wolfram Implementation
```mathematica
ChanDn[n_, f_, r_, omega_, m_, a_] := 
  D[f, r] - I Kfn[r, omega, m, a]/Delta[r, a] f + 2 n (r - 1)/Delta[r, a] f;
ChanDnDag[n_, f_, r_, omega_, m_, a_] := 
  D[f, r] + I Kfn[r, omega, m, a]/Delta[r, a] f + 2 n (r - 1)/Delta[r, a] f;
ChanLnDag[n_, f_, theta_, omega_, m_, a_] := 
  D[f, theta] - Pfn[theta, omega, m, a] f + n Cot[theta] f;
ChanLn[n_, f_, theta_, omega_, m_, a_] := 
  D[f, theta] + Pfn[theta, omega, m, a] f + n Cot[theta] f;
```

---

## Relations: NP ↔ Chandrasekhar (Paper I Eq. 7)

```
D^{(0)}                    = D_0
δ^{(0)} + 2n β^{(0)}      = 1/(√2 Γ) · L_n†
δ̄^{(0)} + 2n β̄^{(0)}     = 1/(√2 Γ̄) · L_n
Δ^{(0)} − 2n(γ−μ)^{(0)}  = −Δ/(2Σ) · D_n†
```

**Verified** for all three relations, n ∈ {−2,…,3}, at (r=5, θ=π/3, a=0.7, ω=0.3, m=2). All residuals = 0.

---

## Commutation Relations (Paper I Eq. 12) — ALL VERIFIED

All tested numerically at (r=5, θ=π/3, a=0.7, ω=0.3, m=2) for n ∈ {−2,…,3}. All residuals exactly 0.

### Radial commutations
```
Δ · D_{n+1}[f] = D_n[Δ · f]
Δ · D†_{n+1}[f] = D†_n[Δ · f]
```

**Why this matters:** Allows pulling Δ factors through nested operator applications. E.g., Δ² D₃ D₂ = D₁ Δ D₂ = D₁ D₀ Δ² (schematically, with care for indices).

### Angular commutations
```
sinθ · L_{n+1}[f] = L_n[sinθ · f]
sinθ · L†_{n+1}[f] = L†_n[sinθ · f]
```

### Mixed commutations (D† with Γ)
```
[D†_m, Γⁿ] = n Γⁿ⁻¹        (Γ treated as function of r only by D†)
[D†_m, Γ̄ⁿ] = n Γ̄ⁿ⁻¹
```

Note: these hold because D† acts only on r, and ∂_r Γ = 1, ∂_r Γ̄ = 1. The subscript m of D† is irrelevant.

### Mixed commutations (L† with Γ)
```
[L†_m, Γⁿ] = −ina Γⁿ⁻¹ sinθ
[L†_m, Γ̄ⁿ] = +ina Γ̄ⁿ⁻¹ sinθ
```

Note: L† acts only on θ, and ∂_θ Γ = −ia sinθ, ∂_θ Γ̄ = +ia sinθ. The subscript m of L† is irrelevant.

---

## Why Chandrasekhar Operators? (Paper I, paragraph after Eq. 12)

The commutation relations preserve the two-building-block structure:
```
[L†_{...} − (c₁/Γ + c₂/Γ̄) · ia sinθ]     for θ-derivatives
[D†_{...} + (c₃/Γ + c₄/Γ̄)]                for r-derivatives
```

When pulling Γ, Γ̄, Δ, sinθ factors through these operators, the result is always another operator of the same structural form (just with shifted subscripts and coefficients). This is the fundamental reason why the CCK metric reconstruction can be expressed as a finite sequence of operator applications — the algebra closes.

Raw NP operators (D, Δ, δ) don't have this property, making them unsuitable for systematic symbolic computation.

---

## GHP Operators (Paper I Eqs. 13, 14)

In terms of NP operators (p = spin weight, q = boost weight):
```
þ       = D^{(0)} − pε − qε̄ = D_0                    [ε=0 in Kinnersley]
þ'      = Δ^{(0)} − pγ − qγ̄
ð_GHP   = δ^{(0)} − pβ − qᾱ
ð'_GHP  = δ̄^{(0)} − pα − qβ̄
```

In terms of Chandrasekhar operators:
```
þ       = D_0
þ'      = −Δ/(2Σ) · [D†_{(p+q)/2} − q/Γ − p/Γ̄]
ð_GHP   = 1/(√2 Γ) · [L†_{(q−p)/2} + iqa sinθ/Γ]
ð'_GHP  = 1/(√2 Γ̄) · [L_{(p−q)/2} − ipa sinθ/Γ̄]
```

**Verified** for (p=2, q=0) at (r=5, θ=π/3, a=0.7). Residual = 0.

---

## Schwarzschild Limit: L† ↔ eth (Paper I Eq. 15)

When a = 0: P → m cscθ, and:
```
−L†_{−s} = ð = −(∂_θ − m cscθ − s cotθ)
−L_s     = ð̄ = −(∂_θ + m cscθ + s cotθ)
```

**Verified** for s = −2 at θ = π/4 with m = 2. Residual = 0.

These are the standard eth/ethbar operators for spin-weighted spherical harmonics ₛYₗₘ.

---

## General NP-Combination Conversion (Paper I Eq. 10)

For operator combinations frequently encountered:
```
δ^{(0)} − pβ − qᾱ + mπ̄ + nτ
  = 1/(√2 Γ) · [L†_{(q−p)/2} − ((m−q)/Γ + n/Γ̄) ia sinθ]

Δ^{(0)} − pγ − qγ̄ + mμ̄ + nμ
  = −Δ/(2Σ) · [D†_{(p+q)/2} + (m−q)/Γ + (n−p)/Γ̄]
```

The subscripts (p−q)/2 and (p+q)/2 are the spin weight and boost weight in GHP formalism.

---

## Verification Commands Summary

Scripts run:
- `/tmp/verify_np.wl`: Tetrad normalization (l·n=1, m·m̄=−1, l·l=0), all spin coefficients at specific values, Schwarzschild limits
- `/tmp/verify_chandrasekhar_ops.wl`: All 8 commutation relations, n ∈ {−2,…,3}, multiple m values
- `/tmp/verify_np_chan_relation.wl`: NP↔Chandrasekhar relations, GHP operator in Chandrasekhar form, Schwarzschild eth limit

All 60+ individual numerical checks produced residuals of exactly 0.
