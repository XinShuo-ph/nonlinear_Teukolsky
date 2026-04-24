# Structured Understanding Summary

## 1. Project Goal

Re-derive the second-order Teukolsky equation for Kerr black holes following the formalism of Ma & Yang (2401.15516), and then extend the derivation to third order. This requires building a Wolfram Mathematica infrastructure ("infra of infra") that supports months of subsequent derivation work.

The current conversation scope is **establishing the framework** — utility packages, validated building blocks, and a development workflow — not the derivations themselves.

---

## 2. The Physics Pipeline

### 2.1 Background: Kerr Geometry
- Kerr metric in Boyer-Lindquist coordinates: Δ = r² - 2Mr + a², Σ = r² + a²cos²θ
- Kinnersley null tetrad (l^a, n^a, m^a, m̄^a) aligned with principal null directions
- Type D spacetime: Ψ₀ = Ψ₁ = Ψ₃ = Ψ₄ = 0 in background; only Ψ₂ ≠ 0
- Background spin coefficients: ρ, τ, π, μ, γ, β, α, ε (12 complex quantities)

### 2.2 Linear Perturbation Theory
- The Teukolsky equation governs spin-weight s perturbations:
  O[Ψ] = S (source)
- For s = -2: Ψ = Ψ₄ (outgoing radiation)
- For s = +2: Ψ = Ψ₀ (ingoing radiation)
- Separable: Ψ(t,r,θ,φ) = e^{-iωt+imφ} R(r) S(θ)
- Radial equation: Δ^{-s} d/dr[Δ^{s+1} dR/dr] + V(r) R = 0
- Angular equation: spin-weighted spheroidal harmonic equation

### 2.3 Chandrasekhar Operators (Ma & Yang Convention)
The key derivative operators for the separated equations:
- D_n f = df/dr - iK/Δ f + 2n(r-M)/Δ f
- D_n† f = df/dr + iK/Δ f + 2n(r-M)/Δ f
- L_n† f = df/dθ + Q f + n cot θ f
- L_n f = df/dθ - Q f + n cot θ f

where K = (r²+a²)ω - am, Q = aω sinθ - m/sinθ

**Critical commutation relations** (backbone of all symbolic work):
- Δ D_{n+1} = D_n Δ
- Δ D_{n+1}† = D_n† Δ
- [D_n, D_m†] related to K²/Δ² terms

### 2.4 Metric Reconstruction (CCK/Hertz Potential)
From Ψ₄^(1) solution → construct Hertz potential Ψ_ORG → reconstruct linearized metric h_ab.
In Ma & Yang (Paper I), the Hertz potential satisfies:
- O†[Ψ_ORG] = 0 (adjoint Teukolsky, homogeneous at linear order)
- Metric components: h_ll, h_lm̄, h_mm̄ from differential operators acting on Ψ_ORG (Eq. 20, 24, 26)
- Gauge: Outgoing Radiation Gauge (ORG)

In GHZ formalism, for sourced case:
- h = gauge + zero_mode + corrector x + Re(S† Φ)
- Corrector x determined by sequential ODEs along l^a
- S† Φ from adjoint Teukolsky O† Φ = η (with source)

### 2.5 Second-Order Source Term
The second-order Teukolsky equation: O[Ψ₄^(2)] = S₄^(2)
where S₄^(2) is built from:
- Products of first-order Weyl scalars (Ψ₂^(1), Ψ₃^(1), Ψ₄^(1))
- Products of first-order spin coefficients
- Terms involving the NP derivative operators acting on first-order quantities

Structure from Paper I, Eq. 46: S₄^(2) = Σ (operator combinations on Ψ₂^(1), Ψ₃^(1) products)

### 2.6 Mode Coupling
Four coupling channels for frequency-domain:
- (++) channel: ω₁ + ω₂ contributions
- (+−) channel: ω₁ − ω₂ contributions
- (−+) channel: −ω₁ + ω₂ contributions
- (−−) channel: −ω₁ − ω₂ contributions

Key result from Paper II: R_{−−} = 0 analytically (no negative-negative coupling)

Angular coupling: Wigner 3j symbols for (l₁,m₁) × (l₂,m₂) → (l₃,m₃)

---

## 3. The Computational Infrastructure Needed

### 3.1 Core Packages (ordered by dependency)

1. **KerrGeometry.wl**: Metric functions, coordinate transformations, horizons
   - Δ, Σ, K, r±, ΩH, tortoise coordinate r*
   - Boyer-Lindquist, Eddington-Finkelstein, Kerr-Schild coordinates
   
2. **NewmanPenrose.wl**: NP formalism infrastructure
   - Kinnersley tetrad components
   - All 12 background spin coefficients
   - Background Weyl scalar Ψ₂ = -M/(r - ia cosθ)³
   - Chandrasekhar operators D_n, D_n†, L_n†, L_n
   - Commutation relations as verifiable identities
   
3. **SpinWeightedHarmonics.wl**: Angular functions
   - ₛYₗₘ via WignerD (proven numerical implementation)
   - Eth and ethbar operators (with documented sign convention)
   - Interface to spheroidal harmonics (eigenvalues, functions)
   - Mode coupling integrals (Wigner 3j)
   
4. **TeukolskyEquation.wl**: The master equation
   - Teukolsky operator in full and separated forms
   - Radial equation construction
   - Angular eigenvalue computation (small-aω expansion + Leaver)
   - QNM frequency finder (continued fraction method)
   - MST method interface (for high-precision radial solutions)
   
5. **HertzPotential.wl**: Metric reconstruction
   - Hertz potential construction from QNM modes
   - CCK metric components (h_ll, h_lm̄, h_mm̄)
   - First-order Weyl scalar recovery (Ψ₂^(1), Ψ₃^(1))
   - GHZ corrector tensor ODEs (for sourced case)
   
6. **SecondOrderSource.wl**: (Future, not in current scope)
   - Quadratic source term assembly
   - Mode coupling computation
   - Channel classification (++, +−, −+, −−)

### 3.2 Testing Infrastructure
- Per-package test files using VerificationTest
- Numerical tolerance helpers (withinRoundoff)
- Cross-validation against BHPT packages
- End-to-end pipeline tests
- Known-result verification (QNM frequencies, Schwarzschild limits)

### 3.3 Knowledge Base Structure
For future agent conversations to quickly access relevant information:
```
knowledge/
├── physics/
│   ├── kerr_metric.md          # Coordinates, metric, horizons
│   ├── newman_penrose.md       # Tetrad, spin coefficients, operators
│   ├── teukolsky_equation.md   # Master equation, separation, BCs
│   ├── cck_reconstruction.md   # Hertz potential, CCK formulas
│   ├── second_order_source.md  # Source term structure
│   ├── mode_coupling.md        # Channels, 3j symbols
│   └── key_equations.md        # Quick reference (~30 key equations)
└── wolfram/
    ├── symbolic_patterns.md    # Pattern matching, rules
    ├── differential_ops.md     # Implementing D_n, L_n etc.
    ├── series_expansion.md     # CF, recurrence, asymptotic
    ├── testing_patterns.md     # VerificationTest, tolerance
    └── precision_handling.md   # WorkingPrecision, N[..., prec]
```

---

## 4. Lessons from Existing Code

### From Ripley's formalism.nb
- Uses NP operators directly (ScriptCapitalD, CapitalDelta, Delta)
- Campanelli-Lousto d3/d4 operators (not Chandrasekhar D_n/L_n)
- Second-order is "by hand" — our infrastructure should automate this
- Monolithic notebook — we should use modular .wl packages

### From BHPT Packages
- Clean package structure: BeginPackage/Private/End pattern
- Association-based return values for complex objects
- Method selection: Automatic → context-dependent choice
- Precision threading from input through computation
- Memoization for series coefficients
- VerificationTest + reference data for testing

### From SecondOrderSchwarzschild
- Pipeline structure: grid → 1st-order solve → 2nd-order Ricci source
- Mode coupling via Wigner 3j (GSL in C++, should be symbolic in Mathematica)
- For-each (l₃,m₃): sum over (l₁,m₁),(l₂,m₂) pattern
- BLS 10-component basis is Schwarzschild-specific; Kerr needs different basis

### From GHZ Paper
- The general decomposition h = gauge + zero_mode + corrector + Re(S†Φ)
- Sequential ODEs for corrector (comparatively easy)
- Adjoint Teukolsky for Hertz potential (the hard part, but separable!)
- Iterative application to any perturbation order n

---

## 5. Convention Choices (Must Be Consistent Throughout)

| Choice | Decision | Source |
|--------|----------|--------|
| Metric signature | (+−−−) | GHZ, Ma & Yang |
| Tetrad normalization | l·n = 1, m·m̄ = −1 | Standard NP |
| Tetrad frame | Kinnersley | Ma & Yang, Teukolsky |
| Ψ₂ definition | −M(r − ia cosθ)⁻³ | Kinnersley |
| Mode decomposition | e^{−iωt+imφ} | Standard physics |
| Angular eigenvalue | λ = A + s(s+1) − 2maω + a²ω² | BHPT convention |
| Chandrasekhar D_n | D[f,r] − iK/Δ f + 2n(r−M)/Δ f | Ma & Yang Eq. 8 |
| Eth convention | To be determined (document carefully) | — |

---

## 6. Risk Areas and Mitigations

1. **Sign conventions**: Multiple NP conventions exist. 
   → Mitigation: Fix Kinnersley frame, verify every identity symbolically, test Schwarzschild limits.

2. **Symbolic explosion**: Second-order expressions can have hundreds of terms.
   → Mitigation: Collect/Expand/Simplify strategy, intermediate result caching, modular decomposition.

3. **Numerical precision**: QNM frequencies, Leaver CF, near-extremal Kerr.
   → Mitigation: Arbitrary precision support from the start, precision threading.

4. **Mode coupling complexity**: Angular integrals involve triple products of harmonics.
   → Mitigation: Wigner 3j/6j symbolic infrastructure, precomputed tables.

5. **Third-order extension**: Unknown territory, much larger expression swell.
   → Mitigation: Design infrastructure to be order-agnostic where possible.

---

## 7. Immediate Next Steps

1. Write `instructions_wolframsetup.md` adapted from first_trial but informed by deep exploration
2. Execute Milestone 1: Physics knowledge extraction into `knowledge/physics/`
3. Execute Milestone 2: Wolfram technique documentation into `knowledge/wolfram/`
4. Execute Milestone 3: Core package implementation in `packages/`
5. Execute Milestone 4: Integration testing and validation
6. Execute Milestone 5: Workflow framework for future sessions
