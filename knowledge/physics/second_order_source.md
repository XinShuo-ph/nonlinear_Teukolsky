# Second-Order Teukolsky Source Term Reference

Source: Ma & Yang (2401.15516) Section IV; Campanelli & Lousto (1998); Papers II, III.

---

## Second-Order Teukolsky Equation (Paper I Eq. 29)

```
T[Ψ₄^{(2)}] = S₄^{(2)}
```

The LHS is the same Teukolsky operator as at linear order; the RHS is a quadratic source built from first-order quantities.

---

## Source Structure (Paper I Eq. 30)

In ORG, using ν^{(1)} = μ^{(1)} = γ^{(1)} = Δ^{(1)} = 0:

```
S₄^{(2)} ≈ d₄^{(0)} [−(D + 4ε − ρ)^{(1)} Ψ₄^{(1)} + (δ̄ + 2α + 4π)^{(1)} Ψ₃^{(1)} − 3λ^{(1)} Ψ₂^{(1)}]
```

where:
```
d₃ = δ̄ + 3α + β̄ + 4π − τ̄
d₄ = Δ + 4μ + μ̄ + 3γ − γ̄
```

The ≈ indicates that terms proportional to Ψ_ORG (rather than Ψ̄_ORG) have been dropped, since they contribute to different frequency channels.

---

## Four Angular Building Blocks (Paper I Eq. 46)

The source factorizes as:

```
2Γ̄⁴Σ S₄^{(2)} × (16/Δ⁶) ≈ e^{−2iωt+2imφ} × {
  A₁ · [L†₂ S(θ)]²
+ A₂ · [S(θ) · L†₁ L†₂ S(θ)]
+ A₃ · [3ia sinθ · S · L†₂ S(θ)]
+ A₄ · [a sinθ · S(θ)]²
}
```

where R = ₊₂R_{lmω} (Hertz radial) and S(θ) = ₋₂S_{lmω}(θ).

### Properties of A₁–A₄
- Functions of r only (not θ), built from products of R and its D†₂ derivatives up to D†₂⁶R
- Angular dependence enters ONLY through Γ/Γ̄ factors: A ∼ Γʲ/Γ̄ᵏ with j = 0,1 and k = 1,...,7
- Since Γ = r + ia cosθ, the θ-dependence is polynomial in cosθ (after clearing Γ̄ denominators)

### Schwarzschild Simplification
At a = 0: Γ = Γ̄ = r, and A₃ = A₄ = 0 (they carry explicit a sinθ factors). Only A₁ and A₂ survive:
- A₁ involves products of D†₂ⁿ R with n up to 5
- A₂ involves products of D†₂ⁿ R with n up to 6

---

## Radial Coefficient Details

### A₁ (Paper I Eq. 37)
Involves: R², R·D†₂R, (D†₂R)², R·D†₂²R, ..., D†₂R·D†₂⁵R
- 18 terms total
- Highest derivative: D†₂⁵R
- Contains both Γ and Γ̄ factors

### A₂ (Paper I Eq. 38)
Involves: R·D†₂R, (D†₂R)², ..., R·D†₂⁶R
- 18 terms total
- Highest derivative: D†₂⁶R

### A₃ (Paper I Eq. 39)
Involves: R·D†₂R, ..., R·D†₂⁶R
- 20 terms total
- Highest derivative: D†₂⁶R
- Vanishes at a = 0

### A₄ (Paper I Eq. 40)
Involves: (D†₂R)², ..., D†₂R·D†₂⁵R
- 9 terms total
- Highest derivative: D†₂⁵R
- Vanishes at a = 0

---

## Non-Separability and Angular Projection

The source S₄^{(2)} is NOT separable into radial × angular. However, the Γ/Γ̄ dependence can be expanded:
```
Γʲ/Γ̄ᵏ = (r + ia cosθ)ʲ / (r − ia cosθ)ᵏ
```

After clearing denominators and expanding, each term becomes a polynomial in cosθ multiplied by radial functions. This can be projected onto the angular basis using inner products.

### Angular Projection (Paper I Section IV.B)

For channel (l_L, m_L) × (l_L, m_L) → (l_Q, m_Q = 2m_L):

```
(Δ D†_{−1}^{(2)} D₀^{(2)} − 12iω_L r − λ_{l_Q}^{(2)}) R_{l_Q}^{(2)} = Q(r)
```

where Q(r) is the angular-projected source:
```
Q(r) = ⟨2Γ̄⁴Σ S₄^{(2)} | S_{l_Q}⟩ / ⟨S_{l_Q} | S_{l_Q}⟩
```

with inner product: ⟨f | g⟩ = ∫₀^π f g sinθ dθ.

The D^{(2)} operators use frequency 2ω_L and azimuthal number 2m_L.

---

## Mode Coupling Channels (Paper II, 2410.14529)

For a QNM with frequency ω and its conjugate ω̄, four coupling channels exist:

| Channel | Frequency | Source ∝ |
|---------|-----------|---------|
| ++ | ω + ω = 2ω | Ψ̄_ORG² |
| +− | ω − ω̄ = ω − ω̄ | Ψ̄_ORG · Ψ_ORG |
| −+ | −ω̄ + ω = ω − ω̄ | Ψ_ORG · Ψ̄_ORG |
| −− | −ω̄ − ω̄ = −2ω̄ | Ψ_ORG² |

**Key result from Paper II:** R_{−−} = 0 analytically — the (−−) channel produces no excitation.

Paper I focuses on the (++) channel, which gives QNMs at frequency 2ω_L.

---

## Asymptotic Behavior (Paper I Eq. 42)

```
Q(r) = 4r² ω_L⁶ X_L²(r) (Σ aₙ)² [1 + O(1/r)] × ⟨angular overlap⟩
```

where the angular overlap is:
```
⟨S_{l_L} L†₁ L†₂ S_{l_L} − (L†₂ S_{l_L})² | S_{l_Q}⟩
```

This implies Q(r) ∼ O(r²), while the LHS of the radial equation is O(r³), ensuring a convergent particular solution.

---

## Excitation Factor (Paper I Eq. 50)

The ratio of quadratic to linear QNM amplitudes:

```
ξ = [r Ψ₄^{(2)}]^{(∞)} / ([r Ψ₄^{(1)}]^{(∞)})²
```

This is determined by solving the second-order ODE with source Q(r) and extracting the large-r behavior.

---

## Computational Strategy for Source Assembly

1. **Compute Hertz radial function** R = ₊₂R_{lmω} via Leaver representation
2. **Compute D†₂ⁿ R** iteratively for n = 1,...,6 using the Chandrasekhar operator
3. **Assemble A₁–A₄** from the products of R and its derivatives (the explicit formulas in Paper I)
4. **Expand Γʲ/Γ̄ᵏ** into polynomials in cosθ at each radial point
5. **Compute angular overlaps** for each term
6. **Sum** to get Q(r)
7. **Solve** the radial ODE for R_{l_Q}^{(2)}

**Performance note:** A₁–A₄ involve O(10²) terms when fully expanded. Intermediate expression swell is a significant concern. The `Collect` and `Coefficient` functions in Mathematica, together with modular computation of D†₂ⁿR, are essential.

---

## Schwarzschild l_L = 2, l_Q = 4 Explicit Source

Paper I Appendix E provides the complete explicit Q(r) for this case. It serves as the primary test case for validating the source assembly pipeline.
