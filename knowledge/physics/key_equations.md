# Key Equations Quick Reference

Numbered for cross-referencing within the project. Paper references in [brackets].

## Kerr Geometry

**[K1]** Δ = r² − 2r + a²  [Paper I, below Eq.1]
**[K2]** Σ = r² + a² cos²θ  [Paper I, below Eq.1]
**[K3]** Γ = r + ia cosθ,  Γ̄ = r − ia cosθ,  ΓΓ̄ = Σ  [Paper I, below Eq.2]
**[K4]** r₊ = 1 + √(1−a²),  r₋ = 1 − √(1−a²)  [Paper I, below Eq.1]
**[K5]** K = (r²+a²)ω − am  [Paper I, Eq.10]
**[K6]** P = −aω sinθ + m cscθ  [Paper I, Eq.10]

## Kinnersley Tetrad

**[T1]** l^μ = (1/Δ)(r²+a², Δ, 0, a)  [Paper I, Eq.2]
**[T2]** n^μ = (1/(2Σ))(r²+a², −Δ, 0, a)  [Paper I, Eq.2]
**[T3]** m^μ = (1/(√2 Γ))(ia sinθ, 0, 1, i cscθ)  [Paper I, Eq.2]

## NP Spin Coefficients (Background)

**[S1]** κ = σ = λ = ν = ε = 0  [Paper I, Eq.3]
**[S2]** ρ = −1/Γ̄  [Paper I, Eq.3]
**[S3]** β = cotθ/(2^(3/2) Γ)  [Paper I, Eq.3]
**[S4]** π = ia sinθ/(√2 Γ̄²)  [Paper I, Eq.3]
**[S5]** τ = −ia sinθ/(√2 Σ)  [Paper I, Eq.3]
**[S6]** μ = −Δ/(2Σ Γ̄)  [Paper I, Eq.3]
**[S7]** γ = μ + (r−1)/(2Σ)  [Paper I, Eq.3]
**[S8]** α = π − β̄  [Paper I, Eq.3]
**[S9]** Ψ₂⁰ = −1/Γ̄³  [Paper I, below Eq.3]

## Chandrasekhar Operators

**[O1]** D_n = ∂_r − iK/Δ + 2n(r−1)/Δ  (frequency domain)  [Paper I, Eq.9]
**[O2]** D_n† = ∂_r + iK/Δ + 2n(r−1)/Δ  (frequency domain)  [Paper I, Eq.9]
**[O3]** L_n† = ∂_θ − P + n cotθ  (frequency domain)  [Paper I, Eq.9]
**[O4]** L_n = ∂_θ + P + n cotθ  (frequency domain)  [Paper I, Eq.9]

## Commutation Relations

**[C1]** Δ D_{n+1} = D_n Δ  [Paper I, Eq.12]
**[C2]** Δ D_{n+1}† = D_n† Δ  [Paper I, Eq.12]
**[C3]** [D_m†, Γ^n] = n Γ^{n-1}  [Paper I, Eq.12]
**[C4]** [D_m†, Γ̄^n] = n Γ̄^{n-1}  [Paper I, Eq.12]
**[C5]** sinθ L_{n+1} = L_n sinθ  [Paper I, Eq.12]
**[C6]** sinθ L_{n+1}† = L_n† sinθ  [Paper I, Eq.12]
**[C7]** [L_m†, Γ^n] = −ina Γ^{n-1} sinθ  [Paper I, Eq.12]
**[C8]** [L_m†, Γ̄^n] = ina Γ̄^{n-1} sinθ  [Paper I, Eq.12]

## Teukolsky Equation (Separated, Radial)

**[TE1]** (Δ D₁ D₂† + 6iωr) ₊₂R = ₊₂λ · ₊₂R  (s=+2)  [Paper I, Eq.19a]
**[TE2]** (Δ D₋₁† D₀ − 6iωr) ₋₂R = ₋₂λ · ₋₂R  (s=−2)  [Paper I, Eq.19b]

## Hertz Potential & Metric Reconstruction (ORG)

**[H1]** Ψ₄⁽¹⁾ = (1/32)(Δ⁴/Γ̄⁴) D₂†⁴ Ψ̄_ORG  [Paper I, Eq.23]
**[H2]** h_ll = (Γ²/2)(L₁† + 2ia sinθ/Γ) L₂† Ψ̄_ORG + c.c.  [Paper I, Eq.30a]
**[H3]** h_m̄m̄ = (Δ²Γ²)/(4Γ̄²) (D₂† − 2/Γ) D₂† Ψ̄_ORG  [Paper I, Eq.30b]
**[H4]** h_lm̄ = −(ΔΓ²)/(2√2 Γ̄)[(a²sin2θ/Σ) D₂† + (D₂† − 2r/Σ) L₂†] Ψ̄_ORG  [Paper I, Eq.30c]

## Weyl Scalars from Hertz Potential

**[W1]** (16Γ̄⁴/Δ²) Ψ₂⁽¹⁾ = Γ̄²(D₂†−2/Γ̄)² L₁† L₂† Ψ̄_ORG − 4ia sinθ Γ̄(D₂†−2/Γ̄)(D₂†−1/Γ̄) L₂† Ψ̄_ORG − 6a²sin²θ (D₂†−2/Γ̄) D₂† Ψ̄_ORG  [Paper I, Eq.34]

## Second-Order Source

**[SO1]** T[Ψ₄⁽²⁾] = S₄⁽²⁾  [2410.14529, Eq.1]
**[SO2]** S₄⁽²⁾ = (...)⁽¹⁾Ψ₄⁽¹⁾ + (...)⁽¹⁾Ψ₃⁽¹⁾ + (...)⁽¹⁾Ψ₂⁽¹⁾  [2410.14529, main text]
**[SO3]** R_{−−} = 0 (always)  [2410.14529, main text]

## QNM Symmetry

**[QS1]** ω^p_{ℓmn} = −ω̄^{−p}_{ℓ(−m)n}  [2410.14529, Eq.1]

## Mode Coupling

**[MC1]** A_Q = R_{++}A₁A₂ + R_{+−}A₁Ā₋₂ + R_{−+}Ā₋₁A₂ + R_{−−}Ā₋₁Ā₋₂  [2410.14529, Eq.6]
**[MC2]** R^total = R_{++} + (−1)^{ℓ₂}R_{+−} + (−1)^{ℓ₁}R_{−+}  (nonprecessing)  [2410.14529, Eq.7]
