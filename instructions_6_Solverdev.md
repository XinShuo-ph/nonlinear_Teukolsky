# Plan 6: Second-Order Teukolsky Equation Solver Development

## Goal
Integrate all previously developed infrastructure (Plans 1-5) into an end-to-end solver that computes second-order Teukolsky solutions and extracts the excitation factor ξ. Test with actual Kerr cases (a≠0), not just Schwarzschild.

**This plan produces:** `packages/SecondOrderSolver.wl` — the top-level solver package.

---

## Execution Mode

**CONTINUOUS EXECUTION:** Complete all tasks sequentially.

**INTEGRATION-FOCUSED:** This plan is about making existing components work together reliably. The physics and algorithms are from Plans 1-5; this plan is about robust integration, error handling, and validation.

**KERR IS MANDATORY:** Unlike previous plans which focused on Schwarzschild, this plan must demonstrate working Kerr results. Schwarzschild-only is not sufficient.

---

## Prerequisites

- Plans 1-5 completed: source term S₄⁽²⁾ computable for Schwarzschild and Kerr
- RadialSolver.wl: provides Green's function and NDSolve methods
- SourceTerm.wl: provides `ProjectedSource` Q(r) computation
- All packages pass tests

### On Session Start
1. Read `STATE.md`
2. Run `bash scripts/run_test.sh`
3. Read `design/api_design.md` for solver architecture
4. Resume from first incomplete task

---

## Milestones

### M1: Solver Package Structure

**Goal:** Create the top-level solver package with a clean API.

#### T1.1: Define Solver API
- Create `packages/SecondOrderSolver.wl`:
  - `SecondOrderExcitationFactor[l_parent, m_parent, n_parent, l_child, a, opts]` → Association
    - Returns: `<|"xi" -> ξ, "omega_parent" -> ω, "omega_child" -> 2ω, "Q" -> Q(r), ...|>`
  - `SecondOrderRadialSolution[l_parent, m_parent, n_parent, l_child, a, rGrid, opts]` → R⁽²⁾(r)
  - Options: "Method" -> "GreenFunction" | "NDSolve", "WorkingPrecision", "NLeaver"
- **Test:** Package loads without errors, usage messages display correctly

#### T1.2: Implement Pipeline Orchestration
- Internal function that chains:
  1. QNM frequency via `KerrQNMFrequency`
  2. Radial function and D†₂ⁿR via `TeukolskyRadial`
  3. Angular building blocks via `ModeCoupling`
  4. Source assembly via `SourceTerm`
  5. Angular projection → Q(r)
  6. Radial ODE solve via `RadialSolver`
  7. Asymptotic extraction → ξ
- Include progress printing (Print["Step k/7: ..."])
- **Test:** Pipeline runs to completion for Schwarzschild l=2→4 (may not be accurate yet)

#### T1.3: Implement Error Handling
- Check that parent mode (l,m) satisfies selection rules for child l_Q
- Validate: a ∈ [0, 1), l ≥ |s|, |m| ≤ l
- Warn if WorkingPrecision may be insufficient (based on Plan 4 findings)
- **Test:** Invalid inputs produce meaningful error messages, not cryptic Mathematica errors

#### M1 Quality Gate
- [ ] Package loads and API is clean
- [ ] Pipeline runs end-to-end for Schwarzschild
- [ ] Error handling catches invalid inputs

---

### M2: Schwarzschild Validation

**Goal:** Reproduce Paper I's Schwarzschild results for the excitation factor.

#### T2.1: Compute ξ for (l_L=2, m=2) → (l_Q=4), Schwarzschild
- This is the primary test case
- Paper I Table I: ξ_{44} ≈ 0.137 (at a=0)
- Run the full pipeline
- Compare with Paper I value
- **Test:** |ξ_computed − 0.137| / 0.137 < 0.05 (5% accuracy)

#### T2.2: Debug and Iterate if Necessary
- If ξ disagrees with Paper I:
  - Check Q(r) against Appendix D
  - Check Green's function / ODE solution
  - Check asymptotic extraction
  - Isolate the discrepant step
- Document all debugging steps and findings

#### T2.3: Compute ξ for Additional Schwarzschild Channels
- (l_L=2, m=2) → l_Q=2
- (l_L=3, m=2) → l_Q=4, 6
- Compare with Paper I Table I or related published values
- **Test:** All values are physically reasonable (|ξ| < 1 for subdominant modes)

#### T2.4: Convergence Study
- Vary NLeaver (number of Leaver coefficients): 30, 50, 100, 150
- Vary radial grid resolution
- Verify ξ converges as resolution increases
- Document the required resolution for 1% accuracy
- **Test:** ξ changes by < 0.01 when doubling resolution

#### M2 Quality Gate
- [ ] Schwarzschild ξ_{44} matches Paper I to 5% or better
- [ ] At least 2 additional channels computed
- [ ] Convergence demonstrated
- [ ] Any discrepancies documented and understood

---

### M3: Kerr Validation

**Goal:** Compute excitation factors for Kerr black holes with a≠0.

#### T3.1: Kerr a=0.1 (Near-Schwarzschild)
- Compute ξ for (l=2, m=2) → l_Q=4 at a=0.1
- Should be close to Schwarzschild value (continuity check)
- **Test:** |ξ(a=0.1) − ξ(a=0)| / ξ(a=0) < 0.1 (smooth transition)

#### T3.2: Kerr a=0.5 (Moderate Spin)
- Compute ξ for (l=2, m=2) → l_Q=4 at a=0.5
- Paper I Figure 3: ξ_{44} ≈ 0.12 at a=0.5 (approximate from plot)
- **Test:** Finite, physically reasonable, consistent with Paper I trend

#### T3.3: Kerr a=0.7 (Higher Spin)
- Same mode, a=0.7
- Paper I shows monotonically decreasing ξ_{44} with spin
- **Test:** ξ(0.7) < ξ(0.5) < ξ(0)

#### T3.4: Kerr a=0.9 (Near-Extremal)
- Attempt near-extremal computation
- Paper I reaches a=0.99, but this may require high precision
- Document any numerical challenges
- If computation fails: document the failure mode and minimum required precision
- **Test:** Either matches Paper I trend, or failure mode clearly documented

#### T3.5: Multiple Channels at Fixed Kerr Spin
- At a=0.5, compute ξ for l_Q = 2, 4, 6 (all from l_L=2)
- For l_Q=5: this is zero at a=0 but nonzero for Kerr (Paper I Section 6)
- **Test:** l_Q=5 channel nonzero at a=0.5 (Kerr-only effect)

#### M3 Quality Gate
- [ ] ξ computed for at least 3 different spin values
- [ ] Spin dependence qualitatively matches Paper I (monotonically decreasing for l_Q=4)
- [ ] At least one Kerr-only channel (l_Q=5) computed
- [ ] Near-extremal case attempted, results or limitations documented

---

### M4: Multi-Channel Solver

**Goal:** Extend the solver to handle all four coupling channels (++, +−, −+, −−).

#### T4.1: Implement (++) Channel (Already Done)
- Verify that existing implementation is explicitly the (++) channel
- Frequency: 2ω_L, m_out = 2m_L
- **Test:** Already validated in M2-M3

#### T4.2: Implement (+−) Channel
- Frequency: ω_L − ω̄_L (pure imaginary for equal parent modes)
- Source construction: Ψ̄_ORG × Ψ_ORG products
- Requires the conjugate Hertz potential
- **Test:** Produces finite result, consistent with Paper II expectations

#### T4.3: Implement (−+) Channel
- Same frequency as (+−) for equal parent modes
- May differ for unequal parents
- **Test:** For equal parents: (−+) contribution related to (+−) by symmetry

#### T4.4: Verify R_{−−} = 0
- Implement (−−) channel source computation
- Paper II proves this vanishes analytically
- **Test:** |R_{−−}| / |R_{++}| < 10^-8 (numerical verification of analytical result)

#### T4.5: Total Excitation Factor
- Paper II Eq. (from resolution of discrepancy):
  R^total = R_{++} + (−1)^{l₂} R_{+−} + (−1)^{l₁} R_{−+} + (−1)^{l₁+l₂} R_{−−}
- Compute R^total for Schwarzschild l=2, m=2 → l_Q=4
- Paper II: R^total = 0.1534 (vs R_{++} = 0.137)
- **Test:** R^total matches Paper II value

#### M4 Quality Gate
- [ ] All four channels implemented
- [ ] R_{−−} = 0 verified numerically
- [ ] R^total matches Paper II for Schwarzschild
- [ ] At least one Kerr case computed with all channels

---

### M5: Robustness and Documentation

**Goal:** Ensure the solver is robust and well-documented for use in Plans 7-8.

#### T5.1: Performance Optimization
- Profile the pipeline: which step takes longest?
- Optimize bottleneck (likely angular NIntegrate or radial ODE)
- Target: full computation for one (l_L, l_Q, a) takes < 5 minutes
- **Deliverable:** Timing benchmarks in STATE.md

#### T5.2: Comprehensive Test Suite
- `tests/test_solver.wl`: complete solver test suite
  - Schwarzschild reference values
  - Kerr continuity checks
  - Channel completeness
  - Error handling
- All tests use actual QNM solutions, not toy functions

#### T5.3: User-Facing Documentation
- Update `WORKFLOW.md` with solver usage examples:
  ```
  Get["packages/SecondOrderSolver.wl"];
  result = SecondOrderExcitationFactor[2, 2, 0, 4, 0.5];
  Print["xi = ", result["xi"]];
  ```
- Update `STATE.md` with solver status
- Update `NEXT_STEPS.md` with derivation reproduction plan

#### T5.4: Full Test Suite Run
- Run `bash scripts/run_test.sh` — all tests must pass
- Commit clean state

#### M5 Quality Gate
- [ ] Full pipeline runs in < 5 minutes per case
- [ ] Comprehensive test suite passes
- [ ] Documentation updated
- [ ] Ready for derivation reproduction (Plan 7)

---

## Task Execution Rules

1. **One task at a time.** Complete fully before moving on.
2. **Kerr is required.** Schwarzschild-only results are incomplete.
3. **Compare with papers.** Every excitation factor must be compared with Paper I or II values.
4. **Document failures.** If a Kerr case fails, document why and at what precision.
5. **Performance matters.** Time your computations and optimize bottlenecks.
6. **All channels.** The solver must handle ++, +−, −+, −− channels.
7. **Keep existing tests.** Never break previous test suites.
