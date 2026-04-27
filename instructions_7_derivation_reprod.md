# Plan 7: Analytical Derivation Reproduction

## Goal
Using the developed infrastructure (Plans 1-6), systematically reproduce every analytical derivation and identity in Papers I, II, and III. This is a verification plan — each derivation step should be checked symbolically or numerically using the infrastructure.

**This plan produces:** Verified derivation notebooks/scripts and a comprehensive validation report.

---

## Execution Mode

**CONTINUOUS EXECUTION:** Complete all tasks sequentially.

**SLOW AND METICULOUS:** This plan is about REPRODUCING derivations, not discovering new ones. Every step should be verified against the papers. If a step doesn't match, stop and understand why before proceeding.

**PAPER BY PAPER, SECTION BY SECTION:** Follow the paper structure exactly. Do not jump ahead.

---

## Prerequisites

- Plans 1-6 completed: full solver pipeline operational
- Papers in `papers/` directory
- Knowledge files in `knowledge/`

### On Session Start
1. Read `STATE.md`
2. Identify which paper section is next
3. Load relevant packages
4. Resume from first incomplete task

---

## Milestones

### M1: Paper I Section 2 — NP Formalism Identities

**Goal:** Reproduce all NP identities stated in Paper I Section 2.

#### T1.1: Verify Tetrad Properties (Eq. 2)
- Compute all tetrad inner products: l·n=1, m·m̄=−1, l·l=n·n=m·m=0
- At (r=5, θ=π/3) for a=0, 0.5, 0.7
- **Deliverable:** Script `derivations/paper1_sec2_tetrad.wl`

#### T1.2: Verify All Spin Coefficients (Eq. 3)
- Compute each spin coefficient from the tetrad using NP definitions
- Compare with `NPSpinCoefficients` package output
- Verify vanishing coefficients: κ=σ=λ=ν=ε=0
- At a=0, 0.5, 0.7

#### T1.3: Verify All Chandrasekhar Operator Properties (Eqs. 5-12)
- Verify each commutation relation from Eq. 12
- Verify the NP ↔ Chandrasekhar relations
- Verify the GHP operator expressions (Eqs. 13-14)
- Each verification at 2 different parameter sets

#### T1.4: Verify Teukolsky Equation Derivation (Eq. 17-18)
- From NP Bianchi identities, derive the Teukolsky equation
- Verify separated form: apply to R(r)S(θ)e^{imφ-iωt} and confirm separation
- Verify Chandrasekhar form (Eq. 18) matches standard form

#### T1.5: Verify Leaver Representation (Eq. 19-20, Appendix A)
- Substitute Leaver ansatz into Teukolsky equation
- Derive three-term recurrence
- Verify recurrence coefficients match Appendix A
- Check: a₀=1, α₀a₁+β₀a₀=0 determines a₁

#### M1 Quality Gate
- [ ] All tetrad inner products verified
- [ ] All spin coefficients verified
- [ ] All commutation relations verified
- [ ] Teukolsky equation separation verified
- [ ] Leaver recurrence derived

---

### M2: Paper I Section 3 — CCK Reconstruction

**Goal:** Reproduce the Hertz potential and metric reconstruction derivations.

#### T2.1: Verify Hertz-Ψ₄ Relation (Eq. 20)
- Apply D†₂⁴ to Ψ̄_ORG and verify Ψ₄ = (1/32)(Δ⁴/Γ̄⁴) D†₂⁴ Ψ̄_ORG
- Using actual QNM Hertz potential
- At a=0 and a=0.5

#### T2.2: Verify Metric Reconstruction Formulas (Eq. 24)
- Compute h_{ll}, h_{m̄m̄}, h_{lm̄} from Hertz potential
- Verify ORG conditions: h_{nn} = h_{nm} = h_{nm̄} = 0
- At a=0, 0.5

#### T2.3: Reproduce Ψ₂⁽¹⁾ Derivation (Appendix C)
- This is a new result in Paper I (Eq. 34)
- Follow Appendix C step by step:
  1. Start from NP equation for Ψ₂ perturbation
  2. Use ORG conditions: Δ⁽¹⁾=0, ν⁽¹⁾=μ⁽¹⁾=γ⁽¹⁾=0
  3. Express remaining quantities in terms of Hertz potential
  4. Simplify using Chandrasekhar commutation relations
  5. Arrive at Eq. 34
- **Verify:** Each step numerically at (r=5, θ=π/3, a=0.5)

#### T2.4: Verify Ψ₃⁽¹⁾ Expression (Eq. 36)
- Same approach as T2.3 but for Ψ₃
- Verify intermediate steps

#### T2.5: Verify Asymptotic Formulas (Eq. 23)
- [rΨ₄⁽¹⁾]^∞ = (ω⁴/2) × (Σaₙ)²
- Evaluate at r=100, 200, 500 and check convergence to asymptotic value
- At a=0 and a=0.5

#### M2 Quality Gate
- [ ] Hertz-Ψ₄ relation verified for Schwarzschild and Kerr
- [ ] Metric reconstruction verified with ORG conditions
- [ ] Ψ₂⁽¹⁾ derivation reproduced step by step
- [ ] Ψ₃⁽¹⁾ verified
- [ ] Asymptotic formula verified numerically

---

### M3: Paper I Section 4 — Second-Order Source

**Goal:** Reproduce the second-order source term derivation.

#### T3.1: Verify Source Structure (Eq. 39-40)
- Starting from the general second-order NP equations
- Apply ORG simplifications
- Verify that the surviving terms match Eq. 39
- Check the channel approximation: terms ∝ Ψ_ORG (not Ψ̄_ORG) dropped for (++) channel

#### T3.2: Reproduce A₁–A₄ Assembly (Eqs. 37-40)
- From the surviving source terms:
  1. Factor out angular building blocks [L†₂S]², [S·L†₁L†₂S], etc.
  2. Collect remaining radial factors → A₁–A₄
  3. Express in terms of R and D†₂ⁿR
- Verify: our `SourceA1`–`SourceA4` match this derivation term-by-term

#### T3.3: Verify Angular Projection (Eq. 48)
- Project onto child mode basis
- Verify orthogonality of spin-weighted spheroidal harmonics
- For Schwarzschild: verify angular integrals reduce to 3j symbols
- Verify Q(r) equation structure matches Eq. 48

#### T3.4: Verify Schwarzschild Appendix D
- Reproduce the explicit Q(r) formula for l_L=2, l_Q=4
- Compare term by term with Appendix D
- Every coefficient must match

#### T3.5: Verify Asymptotic Behavior (Eq. 50)
- Q(r) ~ O(r²) at large r
- Evaluate Q(r) at r = 50, 100, 200, 500
- Extract leading power: Q ~ c₂ r² + c₁ r + c₀ + ...
- Verify c₃ = 0 (next order vanishes)

#### M3 Quality Gate
- [ ] Source structure reproduced from NP equations
- [ ] A₁–A₄ verified term by term
- [ ] Angular projection verified
- [ ] Appendix D reproduced exactly
- [ ] Asymptotic behavior confirmed

---

### M4: Paper I Sections 5-6 — Complex Contour and Results

**Goal:** Reproduce the complex contour method and numerical results.

#### T4.1: Verify Boundary Conditions (Eqs. 56-60)
- Asymptotic expansion of R⁽²⁾ at infinity and horizon
- Check that boundary conditions are consistent with Paper I

#### T4.2: Reproduce Toy Model (Section 6.1)
- Paper I has a toy model with known answer E=2
- Set up and solve the toy model ODE
- **Test:** |E_computed − 2| < 0.01

#### T4.3: Reproduce Schwarzschild Excitation Factors
- Table I values: ξ for various (l_L, l_Q) combinations
- Compare with our solver output
- Document precision of agreement

#### T4.4: Reproduce Kerr Excitation Factor Trend
- Paper I Figure 3: ξ_{44} vs spin
- Compute at a = 0, 0.1, 0.3, 0.5, 0.7, 0.9
- Compare trend with Figure 3

#### M4 Quality Gate
- [ ] Toy model reproduced (E=2)
- [ ] Schwarzschild excitation factors match Table I
- [ ] Kerr trend qualitatively matches Figure 3
- [ ] Any quantitative discrepancies understood

---

### M5: Paper II Derivations

**Goal:** Reproduce key derivations and results from Paper II.

#### T5.1: Verify Channel Classification
- Reproduce the 4-channel classification from Paper II Section II
- Verify frequency and amplitude dependencies for each channel
- Verify R_{−−}=0 using our solver

#### T5.2: Reproduce Total Excitation Factor
- R^total formula with all channels
- Schwarzschild: R^total = 0.1534 (Paper II)
- Compare with our multi-channel solver

#### T5.3: Verify Hyperboloidal Method Connection (if feasible)
- Paper II uses a different numerical method
- Our results should agree with their values (to within method-dependent accuracy)
- Document any method-dependent differences

#### M5 Quality Gate
- [ ] Channel classification verified
- [ ] R^total matches Paper II for Schwarzschild
- [ ] Method comparison documented

---

### M6: Paper III Connections

**Goal:** Verify the connections between perturbative results (Papers I-II) and full NR (Paper III).

#### T6.1: Identify Paper III's Quadratic Coupling as Paper I's Source
- Paper III's "three-mode interaction" is the quadratic QNM from Paper I
- Verify that the coupling structure matches
- Document the correspondence between notation

#### T6.2: Check Quantitative Predictions
- If Paper III provides specific quadratic coupling values, compare with our computation
- Focus on the l=2 injection case where quadratic effects are computed

#### T6.3: Document Third-Order Extension Requirements
- Paper III's "four-mode interaction" requires third-order Teukolsky
- Identify what additional infrastructure would be needed
- **Deliverable:** Updated `NEXT_STEPS.md` with third-order requirements

#### M6 Quality Gate
- [ ] Paper III quadratic coupling identified as Paper I source
- [ ] Quantitative comparison attempted
- [ ] Third-order requirements documented

---

### M7: Comprehensive Validation Report

**Goal:** Write a summary of all derivation reproductions.

#### T7.1: Create Validation Report
- `derivations/validation_report.md`:
  - For each paper section: what was verified, what matched, what didn't
  - Summary of sign conventions that required careful tracking
  - List of all numerically verified identities
  - Known precision limits

#### T7.2: Final Test Suite Run
- Run all tests
- Ensure everything passes
- Commit clean state

#### M7 Quality Gate
- [ ] Validation report written
- [ ] All tests pass
- [ ] Ready for numerical reproduction (Plan 8)

---

## Task Execution Rules

1. **Follow paper order.** Don't jump ahead in the derivation.
2. **Verify each step.** Not just the final result — intermediate steps too.
3. **Document discrepancies.** Even small sign differences must be understood.
4. **Use the infrastructure.** Don't re-derive from scratch — use the packages.
5. **Cross-reference papers.** Papers I, II, III should be mutually consistent.
6. **Keep scripts.** Every verification should be a runnable script in `derivations/`.
