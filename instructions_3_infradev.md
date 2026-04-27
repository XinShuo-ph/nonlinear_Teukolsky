# Plan 3: Infrastructure Development

## Goal
Implement the full computational infrastructure identified in Plan 2's design phase. Each new package or package extension is developed test-first, with nontrivial test functions (not simple polynomials). By the end of this plan, the infrastructure supports computing all quantities needed for the second-order Teukolsky source term.

**This is an IMPLEMENTATION plan.** The output is production-quality packages with comprehensive tests, not prototypes.

---

## Execution Mode

**CONTINUOUS EXECUTION:** Complete all tasks sequentially. When a milestone completes, immediately proceed to the next.

**TEST-DRIVEN:** For every function:
1. Write the test first (what should the function return?)
2. Implement the function
3. Run the test
4. Fix until passing

**NONTRIVIAL TEST FUNCTIONS:** Tests must use physically meaningful functions, not simple proxies.
- **BAD:** `f(r) = r^2`, `g(θ) = Sin[θ]`
- **GOOD:** Actual Leaver series evaluation at physical parameters, BHPT-computed harmonics, known QNM solutions

---

## Prerequisites

- Plan 2 completed: `design/api_design.md` exists, prototypes verified
- All Plan 1 tests still pass: `bash scripts/run_test.sh`
- Prototype code in `prototypes/` is working

### On Session Start
1. Read `nonlinear_Teukolsky/STATE.md`
2. Read `design/api_design.md` for API specifications
3. Run `bash scripts/run_test.sh` to verify baseline
4. Resume from first incomplete task

### On Session End
1. Update `STATE.md`
2. Run full test suite; commit only if all tests pass

---

## Anti-Patterns

### AP1: Testing with Trivial Functions
**BAD:** `VerificationTest[MyFunc[r^2], expected]` where `r^2` has no physics content.
**GOOD:** `VerificationTest[MyFunc[leaverR[r, omega, ...]], reference]` using actual QNM solutions.

### AP2: Implementing Without Cross-Validation
**BAD:** Implementing a function and only testing it against itself.
**GOOD:** Cross-validating against BHPT packages, analytical limits, or Paper I/II numerical values.

### AP3: Monolithic Functions
**BAD:** One 100-line function that does everything.
**GOOD:** Composable functions with clear responsibilities, each independently testable.

---

## Milestones

### M1: Kerr QNM Solver Package

**Goal:** Implement or wrap a Kerr QNM frequency finder and angular eigenvalue solver.

#### T1.1: Implement KerrQNM Wrapper
- Based on Plan 2 design decision: wrap BHPT `QuasiNormalModes` package
- Create `packages/KerrQNM.wl` with:
  - `KerrQNMFrequency[s, l, m, a, n]` → Complex ω
  - `KerrAngularEigenvalue[s, l, m, aomega]` → Real λ
  - Internal: load BHPT packages from `refs/` directory
  - Fallback: for a=0, use our existing `LeaverQNM`
- **Test:** `tests/test_kerr_qnm.wl`
  - Schwarzschild: compare with existing `LeaverQNM` (< 10^-10)
  - Kerr a=0.5: compare with published tables (Berti et al.)
  - Kerr a=0.9: check precision, timing
  - s=+2 and s=-2 give same ω (isospectrality)

#### T1.2: Implement Kerr Angular Functions
- Extend `SpinWeightedHarmonics.wl` or create new package section:
  - `SpheroidalHarmonicS[s, l, m, aomega, theta]` → Complex S(θ)
  - `SpheroidalEigenvalue[s, l, m, aomega]` → Real λ
  - For aomega=0: reduce to existing `SWSHYlmTheta`
- **Test:**
  - aomega→0 limit matches `SWSHYlmTheta` (< 10^-10)
  - Orthogonality: ∫₀^π S_{l₁} S_{l₂} sinθ dθ = 0 for l₁≠l₂ (same s, m, aω)
  - Known eigenvalues from BHPT at specific aω values
  - Normalization at several spin values

#### T1.3: Extend AngularEigenvalue in TeukolskyEquation.wl
- Replace the fallback BHPT path hack with proper `KerrQNM` package call
- `AngularEigenvalue[s, l, m, aomega]` should work seamlessly for all aomega
- **Test:** Verify continuity: eigenvalue at aω=0.01 close to aω=0 value

#### M1 Quality Gate
- [ ] Kerr QNM frequencies correct for a=0, 0.5, 0.9 (cross-validated with BHPT)
- [ ] Spheroidal harmonics evaluate correctly for Kerr
- [ ] Isospectrality (s=±2 same ω) verified for Kerr

---

### M2: Radial Teukolsky Solution Evaluation

**Goal:** Implement numerical evaluation of the Teukolsky radial function R(r) for both Schwarzschild and Kerr.

#### T2.1: Implement Leaver Series Evaluator
- Create `packages/TeukolskyRadial.wl` with:
  - `LeaverCoefficients[s, l, m, omega, a, nMax]` → List of {a₀,...,a_{nMax}}
  - `LeaverRadialFunction[s, l, m, omega, a, r, nMax]` → Complex R(r)
  - `LeaverRadialDerivative[s, l, m, omega, a, r, nMax, k]` → d^k R/dr^k
- Use the full Kerr recurrence coefficients from Paper I Appendix A
- Normalize: a₀ = 1
- **Test:** `tests/test_teukolsky_radial.wl`
  - Schwarzschild l=2: R(r) at r=3,5,10 matches BHPT
  - Kerr a=0.5: R(r) at r=5 matches BHPT
  - Convergence: nMax=50 vs nMax=100 differ by < 10^-10 at r=5
  - Boundary behavior: R(r) ~ r^s e^{iωr} as r→∞ (check phase)

#### T2.2: Implement D†₂ⁿR Evaluator
- In `TeukolskyRadial.wl`:
  - `DdagChainR[n, s, l, m, omega, a, r, nMax]` → D†₂ⁿ R(r)
  - Iterative: apply ChanDnDag[2,...] n times
  - Uses automatic differentiation of the Leaver series
- **Test:**
  - n=0: equals R(r)
  - n=1: compare analytical D[R,r] + iK/Δ R + 2·2(r-M)/Δ R with package output
  - n=4: compute Ψ₄ = (1/32)(Δ⁴/Γ̄⁴) D†₂⁴R and verify consistency with PerturbedPsi4
  - n=6: verify it's finite and smooth at r=5 for Schwarzschild

#### T2.3: High-Precision Radial Evaluation
- Implement precision control:
  - `LeaverRadialFunction[..., WorkingPrecision -> 30]` for arbitrary precision
  - Default: machine precision
- **Test:**
  - Compare machine precision vs 30-digit precision at r=5
  - Near-horizon (r=r₊+0.01): check that arbitrary precision avoids catastrophic cancellation
  - Compare QNM frequency from `KerrQNMFrequency` with `LeaverCF` at high precision

#### M2 Quality Gate
- [ ] R(r) evaluated for Kerr at 3 different spin values
- [ ] D†₂⁶R computed without errors for Schwarzschild and Kerr
- [ ] High-precision mode tested near horizon
- [ ] Cross-validated with BHPT Teukolsky package

---

### M3: Angular Projection Infrastructure

**Goal:** Implement angular projection integrals and mode coupling coefficients.

#### T3.1: Implement Angular Projection
- Create `packages/ModeCoupling.wl` with:
  - `AngularProjection[integrand, s_out, l_out, m_out, aomega, method]` → Complex coefficient
  - Methods: "Numerical" (NIntegrate), "Analytical" (Wigner 3j, Schwarzschild only)
  - Integrand is a function of θ
- **Test:** `tests/test_mode_coupling.wl`
  - Schwarzschild: ∫ _{-2}Y_{22} × _{-2}Y_{22}* sinθ dθ = 1 (orthonormality)
  - Schwarzschild: ∫ [_{-2}Y_{22}]² × _{-2}Y_{44}* sinθ dθ against Wigner 3j
  - Kerr: same integral with spheroidal harmonics (numerical only)

#### T3.2: Implement L†_n S Products
- In `ModeCoupling.wl`:
  - `LdagProduct[n, s, l, m, aomega, theta]` → L†_n S_{slm}(θ)
  - `LdagLdagProduct[n1, n2, s, l, m, aomega, theta]` → L†_{n1} L†_{n2} S_{slm}(θ)
- Uses `ChanLnDag` from NewmanPenrose.wl
- **Test:**
  - Schwarzschild: L†₂ _{-2}Y_{22} = -ð _{-2}Y_{22} = -√4 _{-1}Y_{22} (eigenvalue relation)
  - L†₁ L†₂ _{-2}Y_{22} = ð ð _{-2}Y_{22} = √4·√6 _{0}Y_{22}
  - Kerr: numerical verification at specific θ values

#### T3.3: Implement Angular Building Blocks
- In `ModeCoupling.wl`:
  - `AngularBuildingBlock[k, s, l, m, aomega, theta]` for k = 1,2,3,4
    - k=1: [L†₂ S]²
    - k=2: S · L†₁ L†₂ S
    - k=3: 3ia sinθ · S · L†₂ S
    - k=4: [a sinθ · S]²
- **Test:**
  - Schwarzschild: blocks 3 and 4 vanish (a=0)
  - Numerical values at θ = π/4, π/3 for blocks 1 and 2

#### T3.4: Implement Wigner 3j Coupling (Schwarzschild Analytical)
- In `ModeCoupling.wl`:
  - `SchwarzschildCoupling[l1, m1, l2, m2, l_out, m_out, s_out]` → coupling coefficient
  - Uses Mathematica's `ThreeJSymbol` or `ClebschGordan`
- **Test:**
  - Selection rule: m_out = m1 + m2
  - Selection rule: |l1-l2| ≤ l_out ≤ l1+l2
  - Specific values for (2,2)×(2,2)→(4,4) against published tables

#### M3 Quality Gate
- [ ] Angular projection integrals correct for at least 3 (l_out, m_out) combinations
- [ ] L†_n S products verified against eigenvalue relations
- [ ] Building blocks 1-4 computed, 3-4 vanish for Schwarzschild
- [ ] Wigner 3j verified for at least 2 coupling channels

---

### M4: Γ/Γ̄ Expansion Utility

**Goal:** Implement the expansion of Γʲ/Γ̄ᵏ factors that appear in the Kerr source term.

#### T4.1: Implement Γ/Γ̄ Polynomial Expansion
- In `packages/KerrGeometry.wl` or new utility:
  - `GammaBarExpand[j, k, r, a]` → List of {coefficient_0(r), coefficient_1(r), ...}
  - Γʲ/Γ̄ᵏ = Σ_{n=0}^{j+k} c_n(r,a) (cosθ)^n
  - Clear denominators: multiply by (r + ia cosθ)^k
- **Test:**
  - j=0, k=1: 1/Γ̄ = 1/(r + ia cosθ), expand and verify at (r=5, θ=π/3, a=0.7)
  - j=1, k=3: Γ/Γ̄³, verify expansion matches direct evaluation
  - Schwarzschild: all coefficients reduce to powers of 1/r

#### T4.2: Implement Source-Angular Combiner
- Function that takes radial coefficients A₁–A₄ (functions of r) and angular building blocks, and combines them with Γ/Γ̄ expansion to produce a function of (r, θ)
- Project onto angular basis → Q(r)
- **Test:**
  - Schwarzschild: Q(r) from combined method matches direct Schwarzschild computation

#### M4 Quality Gate
- [ ] Γ/Γ̄ expansion verified for 3 different (j,k) combinations
- [ ] Source-angular combiner produces correct Q(r) for Schwarzschild

---

### M5: Numerical ODE Solver Infrastructure

**Goal:** Implement the radial ODE solver for the sourced second-order Teukolsky equation.

#### T5.1: Implement Homogeneous Solution Pair
- In `packages/RadialSolver.wl`:
  - `HomogeneousSolutionIn[s, l, m, omega, a, r]` → ingoing solution
  - `HomogeneousSolutionOut[s, l, m, omega, a, r]` → outgoing solution
  - `Wronskian[s, l, m, omega, a, r]` → W(r) = R_in R'_out - R'_in R_out
- Uses Leaver series for ingoing, and conjugate/asymptotic for outgoing
- **Test:**
  - Wronskian is constant (r-independent) to 10^-8
  - Ingoing solution ∝ (r-r₊)^{-s-iσ₊} near horizon
  - Outgoing solution ∝ r^s e^{iωr} at large r

#### T5.2: Implement Green's Function Method
- In `RadialSolver.wl`:
  - `GreenFunctionSolve[source, s, l, m, omega, a, rGrid]` → R⁽²⁾(r) at grid points
  - G(r,r') = R_in(r<) R_out(r>) / W
  - R⁽²⁾(r) = ∫ G(r,r') Q(r') dr'
- **Test:**
  - Source = 0 → solution = 0
  - Simple analytical source: compare with analytical particular solution
  - Schwarzschild l_L=2 test case

#### T5.3: Implement NDSolve-Based Solver (Alternative)
- In `RadialSolver.wl`:
  - `NDSolveSolver[source, s, l, m, omega, a, rRange, bc]` → InterpolatingFunction
  - Boundary conditions from asymptotic series
- **Test:**
  - Compare with Green's function method for same source
  - Check residual: substitute solution back into ODE, verify |residual| < 10^-6

#### T5.4: Implement Asymptotic Extraction
- In `RadialSolver.wl`:
  - `ExtractExcitationFactor[R2, s, l, m, omega, a]` → ξ
  - Extract [r Ψ₄⁽²⁾]^{∞} from large-r behavior of R⁽²⁾
  - ξ = [r Ψ₄⁽²⁾]^{∞} / ([r Ψ₄⁽¹⁾]^{∞})²
- **Test:**
  - For Schwarzschild l_L=2, l_Q=4: compare ξ with Paper I Table I

#### M5 Quality Gate
- [ ] Homogeneous solution pair computed with constant Wronskian
- [ ] Green's function method produces finite R⁽²⁾(r) for test source
- [ ] Asymptotic extraction gives physically reasonable excitation factor
- [ ] At least one method cross-validates against Paper I

---

### M6: Full Test Suite and Integration

**Goal:** Ensure all new packages work together and all tests pass.

#### T6.1: Update Test Runner
- Add all new test files to `tests/run_all_tests.wl`
- Ensure `scripts/run_test.sh` runs everything

#### T6.2: End-to-End Schwarzschild Test
- Complete pipeline: QNM → Hertz → D†₂ⁿR → source → project → solve → ξ
- Parameters: l_L=2, m_L=2, l_Q=4 (Schwarzschild)
- Compare ξ with Paper I Table I
- **Deliverable:** `tests/test_full_pipeline_schwarzschild.wl`

#### T6.3: End-to-End Kerr Smoke Test
- Same pipeline at a=0.5
- May not match Paper I precisely (numerical challenges), but should be:
  - Finite and physically reasonable
  - Continuous with Schwarzschild limit
- **Deliverable:** `tests/test_full_pipeline_kerr.wl`

#### T6.4: Performance Benchmarks
- Time each step of the pipeline
- Identify bottlenecks
- Document in `STATE.md`

#### M6 Quality Gate
- [ ] All tests pass (old + new)
- [ ] Schwarzschild end-to-end produces ξ matching Paper I
- [ ] Kerr smoke test runs without errors
- [ ] Bottlenecks identified and documented

---

## Task Execution Rules

1. **One task at a time.** Complete fully before moving on.
2. **Test before commit.** Run `bash scripts/run_test.sh` before any commit.
3. **Nontrivial test functions.** Use actual Leaver solutions, BHPT data, physical parameters.
4. **Cross-validate.** Every new function should be checked against at least one independent source.
5. **Schwarzschild first.** Test all new functionality in a=0 limit first.
6. **Keep existing tests passing.** Never break the Plan 1 baseline.
7. **Document API.** Every public function gets a `::usage` message.
