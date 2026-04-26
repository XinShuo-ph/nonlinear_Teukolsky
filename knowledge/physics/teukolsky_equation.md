# Teukolsky Equation Reference

All quantities verified with `wolframscript` unless noted. Convention: M = 1, (+−−−), Kinnersley tetrad.
Source: Ma & Yang (2401.15516) Section II.C, Appendix A.

---

## Teukolsky Variables

```
s = +2: ψ^{(1)} = Ψ₀^{(1)}
s = −2: ψ^{(1)} = Γ̄⁴ Ψ₄^{(1)}
```

Note the Γ̄⁴ factor for s = −2.

---

## Full Teukolsky Operator (Paper I Eq. 5)

```
T = [(r²+a²)²/Δ − a²sin²θ] ∂²/∂t²
  + 4ar/Δ ∂²/∂t∂φ
  + [a²/Δ − 1/sin²θ] ∂²/∂φ²
  − Δ^{−s} ∂/∂r(Δ^{s+1} ∂/∂r)
  − (1/sinθ) ∂/∂θ(sinθ ∂/∂θ)
  − 2s[a(r−1)/Δ + i cosθ/sin²θ] ∂/∂φ
  − 2s[(r²−a²)/Δ − r − ia cosθ] ∂/∂t
  + s²cot²θ − s
```

Homogeneous: T[ψ] = 0.

---

## Separated Radial Equation — Chandrasekhar Form (Paper I Eq. 6)

Mode decomposition: ψ = R(r) S(θ) e^{i(mφ−ωt)}

### s = −2
```
(Δ D†_{−1} D_0 − 6iωr) R = λ R
```

### s = +2
```
(Δ D_1 D†_2 + 6iωr) R = λ R
```

where λ is the angular eigenvalue (separation constant).

**VERIFIED (s = −2):** Expanded Chandrasekhar form symbolically and confirmed it equals the standard form:
```
Δ^{−s} d/dr(Δ^{s+1} dR/dr) + [K² − 2is(r−M)K]/Δ R + 4isωr R = λ R
```
Residual = 0 at multiple test points (r = 3, 5; a = 0, 0.7; ω = 0.3; m = 2).

**Note on s = +2:** The Chandrasekhar form differs from the naive standard form by an additive constant 4R. This reflects the fact that the Chandrasekhar factorization absorbs `s(s+1)` terms differently, ensuring that the angular eigenvalue λ is the **same** for both s = ±2 at a = 0. Specifically, λ(a = 0) = (l−1)(l+2) for both spins.

---

## Angular Eigenvalue

At a = 0:
```
λ = (l−1)(l+2) = l(l+1) − 2
```

| (l, s) | λ(a = 0) |
|--------|----------|
| (2, ±2) | 4 |
| (3, ±2) | 10 |
| (4, ±2) | 18 |

For a ≠ 0: λ depends on aω through the spin-weighted spheroidal harmonic equation. Small-aω expansion:
```
λ = (l−1)(l+2) + Σ_{k=1} f_k (aω)^k
```

The BHPT `SpinWeightedSpheroidalHarmonics` package computes these eigenvalues.

---

## Angular Equation (Paper I, Eq. 15)

For the second-order s = −2 equation:
```
(L_{−1} L†_2 + 12aω cosθ) S = −λ S
```

The angular basis functions S are spin-weighted spheroidal harmonics with weight s = −2.

**Orthogonality** (Chandrasekhar's LEMMA 4):
```
∫₀^π S₁ S₂ sinθ dθ = 0    when λ₁ ≠ λ₂
```

proven via the integration-by-parts relation:
```
∫₀^π g (L_n f) sinθ dθ = −∫₀^π f (L†_{1−n} g) sinθ dθ
```

---

## Leaver's Representation (Paper I Eqs. 4, 33)

### Radial Solution
```
R_s = e^{iωr} (r−r₊)^{−s−iσ₊} (r−r₋)^{−1−s+2iω+iσ₊} Σ_{n=0}^∞ aₙ ((r−r₊)/(r−r₋))^n
```

with σ₊ = (ωr₊ − am/2)/√(1−a²).

### Three-Term Recurrence (Paper I Eq. 5, Appendix A)
```
α₀a₁ + β₀a₀ = 0
αₙaₙ₊₁ + βₙaₙ + γₙaₙ₋₁ = 0
```

Coefficients:
```
αₙ = n² + (c₀+1)n + c₀
βₙ = −2n² + (2+c₁)n + c₃
γₙ = n² + (c₂−3)n + c₄ − c₂ + 2
```

where:
```
c₀ = 1 − s − 2iσ₊
c₁ = −4 + 4iσ₊ + 4ir₊ω
c₂ = s + 3 − 4iω − 2iσ₊
c₃ = 4ω²(2+2b) − λ − 4amω − s − 1 + 2(1+b)iω + (8ω+2i)σ₊
c₄ = s + 1 − (2s+1)iω − (8ω+2i)σ₊
```

and b = √(1−a²).

### Wolfram Implementation
```mathematica
sigmaPlus[omega_, m_, a_] := (omega rplus[a] - a m/2)/Sqrt[1 - a^2];
b[a_] := Sqrt[1 - a^2];

c0[s_, omega_, m_, a_] := 1 - s - 2 I sigmaPlus[omega, m, a];
c1[omega_, m_, a_] := -4 + 4 I sigmaPlus[omega, m, a] + 4 I rplus[a] omega;
c2[s_, omega_, m_, a_] := s + 3 - 4 I omega - 2 I sigmaPlus[omega, m, a];
c3[s_, omega_, m_, a_, lambda_] := 4 omega^2 (2 + 2 b[a]) - lambda - 4 a m omega - 
  s - 1 + 2 (1 + b[a]) I omega + (8 omega + 2 I) sigmaPlus[omega, m, a];
c4[s_, omega_, m_, a_] := s + 1 - (2 s + 1) I omega - 
  (8 omega + 2 I) sigmaPlus[omega, m, a];

alphaL[n_, s_, omega_, m_, a_] := n^2 + (c0[s, omega, m, a] + 1) n + c0[s, omega, m, a];
betaL[n_, s_, omega_, m_, a_, lambda_] := -2 n^2 + (2 + c1[omega, m, a]) n + 
  c3[s, omega, m, a, lambda];
gammaL[n_, s_, omega_, m_, a_] := n^2 + (c2[s, omega, m, a] - 3) n + 
  c4[s, omega, m, a] - c2[s, omega, m, a] + 2;
```

### QNM Condition
The Leaver continued fraction condition for QNMs:
```
β₀ + CF_down(0) = 0
```
where CF_down is the downward continued fraction from n = 0.

More generally, the n-th inversion (BHPT technique):
```
βₙ + CF_up(n−1,...,0) + CF_down(n+1,...,∞) = 0
```

**IMPORTANT: Convention Difference**
The Paper I Leaver ansatz includes an extra factor of `(r−r₋)^{−1}` compared to the original Leaver (1985) ansatz. This shifts the recurrence coefficients by `2n + 2` in the α term. The BHPT `QuasiNormalModes` package uses the original Leaver conventions. Both are correct but the coefficients are NOT interchangeable.

---

## QNM Reference Values (from BHPT package, verified)

| Mode | a | ω |
|------|---|---|
| l=2, m=2, n=0 | 0 | 0.37367168 − 0.08896232i |
| l=3, m=2, n=0 | 0 | 0.59944329 − 0.09270305i |

Schwarzschild QNMs are m-independent (verified: l=2 m=0 and m=2 give same ω).

---

## X_L Function (Paper I Eq. 33)

```
X_L(r) = e^{iωr} (r−r₊)^{−iσ₊} (r−r₋)^{2iω+iσ₊}
       = e^{iω(r* − 4r₊u/a) + imu}
```

Derivative:
```
X_L'(r) = iX_L(r)/Δ · [am + ω(a² + r² − 4r₊)]
```

**VERIFIED:** Symbolic derivative matches numerical `D[XL[r], r]` (residual = 0).

---

## Boundary Conditions

### QNM: ingoing at horizon, outgoing at infinity
```
R ~ (r−r₊)^{−s−iσ₊}     as r → r₊  (ingoing)
R ~ r^{+s} e^{iωr}       as r → ∞   (outgoing for Im(ω) < 0)
```

### For numerical contour integration (Paper I Section IV):
The second-order radial ODE is solved along a complex contour to avoid the horizon singularity. The contour starts from large r on the real axis, dips into the lower half complex plane, and returns.

---

## Verification Commands Summary

Scripts: `/tmp/verify_teukolsky2.wl`, `/tmp/verify_leaver.wl`, `/tmp/test_bhpt_qnm.wl`

Key verified results:
- Chandrasekhar s=-2 radial ↔ standard form: exact match (3 test points)
- Chandrasekhar s=+2 vs standard: systematic offset of 4R (understood)
- X_L derivative formula: exact match (symbolic)
- BHPT QNM l=2 Schwarzschild: ω = 0.37367168 − 0.08896232i
- Schwarzschild m-independence of QNMs confirmed

Known issue for future work:
- Paper I Leaver coefficients have shifted indices relative to BHPT; QNM finder needs n-th inversion technique and `ContinuedFractionK`, not naive bottom-up CF construction.
