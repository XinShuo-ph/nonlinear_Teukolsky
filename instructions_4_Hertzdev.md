# Plan 4: Hertz Potential Method Development

## Goal
Develop a complete, production-quality Hertz potential evaluation pipeline that works for both Schwarzschild and Kerr. This extends the basic HertzPotential.wl from Plan 1 into a full-featured package that computes all first-order quantities needed for the second-order source term. Keep the implementation general — avoid hard-coding anything specific to the second-order Teukolsky equation.

**Key difference from Plan 1:** Plan 1's HertzPotential.wl used simple test functions like `r^2 Exp[-r/5]`. This plan uses actual QNM Leaver solutions from the TeukolskyRadial package developed in Plan 3.

---

## Execution Mode

**CONTINUOUS EXECUTION:** Complete all tasks sequentially.

**PHYSICS-FIRST:** Every function must be verified against the physics it represents. If a Weyl scalar reconstruction disagrees with expectations, stop and debug — don't proceed with a known-wrong building block.

---

## Prerequisites

- Plans 1-3 completed: all packages pass tests, Kerr QNM and radial infrastructure in place
- `TeukolskyRadial.wl` provides `LeaverRadialFunction` and `DdagChainR`
- `KerrQNM.wl` provides `KerrQNMFrequency` and `KerrAngularEigenvalue`
- `ModeCoupling.wl` provides angular building blocks

### On Session Start
1. Read `STATE.md` and `design/api_design.md`
2. Run `bash scripts/run_test.sh`
3. Resume from first incomplete task

---

## Milestones

### M1: Hertz Potential Construction for Physical QNMs

**Goal:** Construct the Hertz potential Ψ̄_ORG from actual QNM parameters, not test functions.

#### T1.1: Implement QNM Hertz Potential
- Extend `HertzPotential.wl`:
  - `HertzPotentialQNM[l, m, n, a, r, theta]` → Ψ̄_ORG(r,θ)
  - Internally: call `KerrQNMFrequency[-2, l, m, a, n]` for ω, then construct `₊₂R_{lmω}(r) × ₋₂S_{lmω}(θ)`
  - Handle the (−1)^{l+m} phase factor from the reflection property
  - Separate radial and angular parts for efficiency
- **Test:**
  - Schwarzschild l=2, m=2: evaluate at (r=5, θ=π/3), confirm it's a finite complex number
  - Verify spin weight: Ψ̄_ORG has s = -2 (check angular part)
  - Kerr a=0.5: same basic sanity check

#### T1.2: Implement Hertz Potential Radial-Angular Factoring
- `HertzRadialPart[l, m, n, a, r]` → R_{+2}(r) (Leaver series)
- `HertzAngularPart[l, m, a, theta]` → (−1)^{l+m} _{-2}S_{lmω}(θ)
- `HertzPotentialQNM[...] = HertzRadialPart[...] × HertzAngularPart[...]`
- **Test:**
  - Product matches `HertzPotentialQNM` at (r=5, θ=π/3)
  - Angular part reduces to (−1)^{l+m} _{-2}Y_{lm}(θ) at a=0

#### T1.3: Verify Ψ₄⁽¹⁾ Recovery
- Compute Ψ₄⁽¹⁾ = (1/32)(Δ⁴/Γ̄⁴) D†₂⁴ Ψ̄_ORG using the actual QNM Hertz potential
- Check: [r Ψ₄⁽¹⁾]_{r→∞} → (ω⁴/2) × (Σ aₙ)² (Paper I Eq. 23)
- Evaluate at large r (r=100, 200) and verify the asymptotic coefficient
- **Test:**
  - Schwarzschild l=2: extract asymptotic amplitude, compare with ω⁴/2 × (Σaₙ)²
  - The ratio should be 1.0 to within 10^-4 (depends on r and nMax)

#### M1 Quality Gate
- [ ] Hertz potential constructed from actual QNM for Schwarzschild and Kerr
- [ ] Ψ₄⁽¹⁾ asymptotic amplitude matches Paper I formula
- [ ] Factored form matches product form

---

### M2: Full Kerr Metric Reconstruction

**Goal:** Extend metric reconstruction to handle full Kerr geometry with actual QNM solutions.

#### T2.1: Refactor Kerr Metric Reconstruction
- Improve `HertzToMetricKerr` using the operator identity `D†₂[f/Γ̄ᵏ] = (1/Γ̄ᵏ)(D†₂ − k/Γ̄)f`
- Implement Kerr-specific operator: `(D†₂ − 2/Γ̄)` using the identity directly
- Verify that Kerr formulas reduce to Schwarzschild at a=0
- **Test:**
  - Kerr a=0.5: compute h_{ll}, h_{m̄m̄}, h_{lm̄} at (r=5, θ=π/3)
  - At a=0: compare with HertzToMetricSchwarzschild output (< 10^-10)
  - ORG conditions: h_{nn} = h_{nm} = h_{nm̄} = 0 (verify symbolically/numerically)

#### T2.2: Implement Full Kerr Ψ₂⁽¹⁾
- Paper I Eq. 34: three-term formula involving D†₂ and L†₂ operators
- Extend `PerturbedPsi2` to Kerr:
  - `PerturbedPsi2Kerr[psiBarORG, r, theta, omega, m, a]`
  - Three terms: Γ̄²(D†₂−2/Γ̄)²L†₁L†₂Ψ̄, −4iasinθΓ̄(D†₂−2/Γ̄)(D†₂−1/Γ̄)L†₂Ψ̄, −6a²sin²θ(D†₂−2/Γ̄)D†₂Ψ̄
  - Multiply by Δ²/(16Γ̄⁴)
- **Test:**
  - At a=0: matches `PerturbedPsi2Schwarzschild` (< 10^-10)
  - Kerr a=0.5: finite, well-behaved numerical value at (r=5, θ=π/3)
  - Kerr a=0.7: same check at different θ = π/4

#### T2.3: Implement Full Kerr Ψ₃⁽¹⁾
- Paper I Eq. 36: two-term formula
- Extend to Kerr:
  - `PerturbedPsi3Kerr[psiBarORG, r, theta, omega, m, a]`
  - Two terms: −(L†₂−3iasinθ/Γ̄)(D†₂−1/Γ̄)³Ψ̄, +(6iasinθ/Γ̄²)(D†₂−2/Γ̄)²Ψ̄
  - Multiply by Δ³/(16√2 Γ̄³)
- **Test:**
  - At a=0: matches `PerturbedPsi3Schwarzschild`
  - Kerr a=0.5, 0.7: finite values at test points

#### T2.4: Implement Full Kerr Ψ₄⁽¹⁾
- Paper I Eq. 21: Ψ₄ = (1/32)(Δ⁴/Γ̄⁴) D†₂⁴ Ψ̄_ORG
- Extend to Kerr:
  - `PerturbedPsi4Kerr[psiBarORG, r, theta, omega, m, a]`
  - Uses D†₂⁴ which doesn't change with Kerr (already operator-level correct)
  - But Γ̄ = r + ia cosθ ≠ r in Kerr
- **Test:**
  - At a=0: matches `PerturbedPsi4Schwarzschild`
  - Kerr: verify asymptotic behavior at large r

#### M2 Quality Gate
- [ ] Kerr metric components computed at a=0.5 with actual QNM Hertz potential
- [ ] All Weyl scalars (Ψ₂, Ψ₃, Ψ₄) implemented for Kerr
- [ ] a→0 consistency verified for all quantities
- [ ] ORG gauge conditions verified

---

### M3: First-Order Spin Coefficients from Hertz Potential

**Goal:** Compute the first-order perturbations of NP spin coefficients needed for the source term S₄⁽²⁾.

#### T3.1: Study Paper I Appendix B
- Re-read Appendix B which gives all first-order spin coefficients
- Identify which spin coefficients enter S₄⁽²⁾:
  - From Paper I Eq. 39: the source involves D⁽¹⁾, δ⁽¹⁾, and spin coefficients β⁽¹⁾, τ⁽¹⁾, π⁽¹⁾, etc.
  - In the relevant frequency channel (∝ Ψ̄_ORG²): many spin coefficients simplify or vanish
- Take notes in knowledge file
- **Deliverable:** List of required first-order quantities for S₄⁽²⁾

#### T3.2: Implement First-Order Directional Derivatives
- `PerturbedD[psiBarORG, r, theta, omega, m, a]` → D⁽¹⁾ operator
- `PerturbedDelta1[psiBarORG, ...]` → Δ⁽¹⁾ = 0 (verify)
- `PerturbedDelta[psiBarORG, ...]` → δ⁽¹⁾ operator
- From Paper I Eq. 27: D⁽¹⁾ = −½ h_{ll} Δ⁰, δ⁽¹⁾ = −h_{lm̄}Δ⁰ + ½h_{mm̄}δ̄⁰
- **Test:**
  - Δ⁽¹⁾ = 0 confirmed numerically
  - D⁽¹⁾ and δ⁽¹⁾ are finite at test points

#### T3.3: Implement Required First-Order Spin Coefficients
- Based on T3.1's list, implement each needed spin coefficient perturbation
- From Paper I Appendix B: these involve operator chains acting on Ψ̄_ORG
- In the relevant channel: β⁽¹⁾ ≈ τ⁽¹⁾ ≈ 0 (Paper I Sec. 4 approximation)
- Implement the non-vanishing ones
- **Test:**
  - Schwarzschild limit: simplification checks
  - For the ≈0 coefficients: verify they involve only Ψ_ORG (not Ψ̄_ORG)

#### T3.4: Consistency Check: Bianchi Identity
- The first-order Bianchi identity relates the Weyl scalars and spin coefficients
- Verify at least one Bianchi identity numerically at a test point
- This is a strong consistency check on the entire Hertz potential pipeline
- **Test:**
  - Schwarzschild: pick one Bianchi identity and verify |residual| < 10^-6
  - Kerr a=0.5: same check

#### M3 Quality Gate
- [ ] All required first-order spin coefficients implemented
- [ ] Δ⁽¹⁾ = 0 confirmed
- [ ] Channel approximation (β⁽¹⁾ ≈ τ⁽¹⁾ ≈ 0) understood and documented
- [ ] At least one Bianchi identity verified numerically

---

### M4: Integration and Validation

**Goal:** Validate the complete Hertz potential pipeline with nontrivial checks.

#### T4.1: Schwarzschild Full Validation
- Complete pipeline: QNM → Hertz → metric → Ψ₂, Ψ₃, Ψ₄
- With actual l=2, m=2 QNM solution
- Verify:
  - Ψ₄ asymptotic matches Leaver coefficient sum
  - Ψ₂, Ψ₃ are finite and continuous across test radii
  - Metric components satisfy gauge conditions

#### T4.2: Kerr Validation at a=0.5
- Same pipeline at a=0.5
- Verify:
  - Continuous with Schwarzschild limit (evaluate also at a=0.01, a=0.1)
  - Physically reasonable magnitudes
  - No numerical singularities outside horizon

#### T4.3: Kerr Validation at a=0.9
- Push to near-extremal case
- Document any precision issues or failures
- If precision issues arise: document workaround or minimum required WorkingPrecision

#### T4.4: Update Knowledge and Documentation
- Update `knowledge/physics/cck_reconstruction.md` with Kerr results
- Update `WORKFLOW.md` with Hertz potential usage instructions
- Update `STATE.md`

#### M4 Quality Gate
- [ ] Schwarzschild pipeline fully validated with QNM solutions
- [ ] Kerr a=0.5 pipeline produces finite, consistent results
- [ ] Kerr a=0.9 attempted, issues documented
- [ ] All tests pass: `bash scripts/run_test.sh`

---

## Task Execution Rules

1. **One task at a time.** Complete fully before moving on.
2. **Use actual QNM solutions.** No more `r^2 Exp[-r/5]` test functions for Hertz potential.
3. **Verify physics.** Every Weyl scalar must be checked against Paper I formulas.
4. **Schwarzschild first.** Always validate in a=0 before attempting Kerr.
5. **Document precision.** Note required WorkingPrecision for each computation.
6. **Cross-validate.** Use BHPT packages as independent check wherever possible.
7. **Keep existing tests.** Never break previous test suites.
