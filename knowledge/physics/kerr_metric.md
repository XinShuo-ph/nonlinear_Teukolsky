# Kerr Metric Reference

All quantities verified with `wolframscript`. Convention: M = 1 throughout, signature (+−−−).
Source: Ma & Yang (2401.15516) Section II; Chandrasekhar Ch. 6.

---

## Boyer-Lindquist Coordinates (t, r, θ, φ)

### Line Element (Paper I Eq. 1)
```
ds² = Δ/Σ (dt − a sin²θ dφ)² − sin²θ/Σ [(r²+a²)dφ − a dt]²
      − Σ/Δ dr² − Σ dθ²
```

Equivalent standard form:
```
g_tt   =  1 − 2Mr/Σ
g_tφ   =  2Mar sin²θ / Σ
g_rr   = −Σ/Δ
g_θθ   = −Σ
g_φφ   = −(r² + a² + 2Ma²r sin²θ/Σ) sin²θ
```

**Verified:** Both forms agree symbolically (`FullSimplify[form1 - form2] === 0`).

**Metric determinant:** det(g) = −Σ² sin²θ (verified numerically at r=5, θ=π/3, a=0.7).

---

## Key Functions

| Symbol | Definition | Notes |
|--------|-----------|-------|
| Δ(r) | r² − 2Mr + a² | Vanishes at horizons; = (r−r₊)(r−r₋) |
| Σ(r,θ) | r² + a² cos²θ | Positive everywhere outside ring singularity |
| K(r,ω,m,a) | (r²+a²)ω − am | Teukolsky convention (opposite sign from Chandrasekhar) |
| Γ(r,θ,a) | r + ia cosθ | Complex; Γ̄ = r − ia cosθ |
| P(θ,ω,m,a) | −aω sinθ + m cscθ | Angular momentum function in L operators |

### Wolfram Implementation
```mathematica
Delta[r_, a_] := r^2 - 2 r + a^2;
Sigma[r_, theta_, a_] := r^2 + a^2 Cos[theta]^2;
Kfn[r_, omega_, m_, a_] := (r^2 + a^2) omega - a m;
Gamma0[r_, theta_, a_] := r + I a Cos[theta];
Gamma0bar[r_, theta_, a_] := r - I a Cos[theta];
Pfn[theta_, omega_, m_, a_] := -a omega Sin[theta] + m Csc[theta];
```

---

## Horizons

| Quantity | Expression | Schwarzschild (a=0) |
|----------|-----------|-------------------|
| r₊ (outer) | M + √(M²−a²) | 2M |
| r₋ (inner) | M − √(M²−a²) | 0 |
| Ω_H | a/(2Mr₊) | 0 |
| κ (surface gravity) | √(M²−a²)/(2Mr₊) | 1/(4M) |

**Verified:**
- Δ(r₊) = 0 and Δ(r₋) = 0 for a=0.7
- Δ = (r−r₊)(r−r₋) symbolically: `FullSimplify[Delta[r,a] - (r-rplus[a])(r-rminus[a])] === 0`
- κ(0) = 1/4, κ(1) = 0 [extremal]
- Ω_H(0) = 0, Ω_H(1) = 1/2 [extremal]

**Key identity at horizon:** r₊² + a² = 2Mr₊ (verified symbolically). This means K(r₊,ω,m,a) = 2Mr₊ω − am = a(2Mr₊Ω_H − m)... wait, more simply: K(r₊) = 2Mr₊(ω − mΩ_H).

---

## Tortoise Coordinate

### Definition (Paper I Eq. 35)
```
dr*/dr = (r² + a²)/Δ
```

### Explicit Form
```
r* = r + r₊/√(1−a²) ln((r−r₊)/r₊) − r₋/√(1−a²) ln((r−r₋)/r₋)
```

### Schwarzschild Limit
```
r* = r + 2M ln(r/(2M) − 1)    [a = 0, M = 1]
dr*/dr = r²/(r² − 2r)
```

**Verified:** dr*/dr matches (r²+a²)/Δ numerically at (r=5, a=0.5) and (r=3, a=0.7). Schwarzschild form verified symbolically.

### u coordinate (Paper I Eq. 35)
```
du/dr = a/Δ
u = a/(2√(1−a²)) ln((r−r₊)/(r−r₋))
```

---

## Leaver Function X_L (Paper I Eq. 33)

```
X_L(r) = e^{iωr} (r−r₊)^{−iσ₊} (r−r₋)^{2iω+iσ₊}
        = e^{iω(r* − 4r₊u/a) + imu}
```

where σ₊ = (ωr₊ − am/2)/√(1−a²)

Derivative:
```
X_L'(r) = iX_L(r)/Δ · [am + ω(a² + r² − 4r₊)]
```

---

## Schwarzschild Limit Checks

| Kerr quantity | a→0 limit | Notes |
|--------------|-----------|-------|
| Δ | r² − 2r = r(r−2) | |
| Σ | r² | |
| K | r²ω | m drops out of radial equation |
| Γ | r | Real |
| r₊ | 2 | |
| r₋ | 0 | |
| Ω_H | 0 | |
| κ | 1/4 | |
| r* | r + 2 ln(r/2 − 1) | Standard Regge-Wheeler form |
| σ₊ | 2ω | |

---

## Verification Script
The above results were verified by running `/tmp/verify_kerr_metric.wl` and `/tmp/verify_kerr_metric2.wl`. Key checks:
- Delta vanishes at both horizons (a=0.7)
- Delta factorization matches (r−r₊)(r−r₋) symbolically
- Metric determinant = −Σ² sin²θ (symbolic + numerical)
- Two forms of g_tt, g_tφ agree symbolically
- Tortoise dr*/dr matches (r²+a²)/Δ numerically
- Identity r₊² + a² = 2Mr₊ (symbolic)
- All Schwarzschild limits correct
- Extremal limits: κ→0, Ω_H→1/2
