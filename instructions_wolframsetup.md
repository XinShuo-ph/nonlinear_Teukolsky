# Nonlinear Teukolsky Equation: Wolfram Infrastructure Setup

## Goal
Build a rigorously tested Wolfram Mathematica infrastructure for deriving second-order (and eventually third-order) Teukolsky equations for Kerr black holes, using the Newman-Penrose formalism and the CCK metric reconstruction framework described in Ma & Yang (arXiv:2401.15516).

This is the **infrastructure-of-infrastructure** layer: utility packages, validated building blocks, and a development workflow — NOT the derivations themselves.

---

## Execution Mode

**CONTINUOUS EXECUTION:** Do NOT pause between tasks or milestones to ask for confirmation. Complete all tasks sequentially. When a milestone completes, immediately proceed to the next.

**SLOW AND DEEP:** Each milestone is designed to consume significant context. If you finish a milestone in under ~20 tool calls, you are almost certainly being too shallow. Go back and deepen your understanding.

---

## Critical Anti-Patterns (READ FIRST)

These are specific failure modes observed in prior trials. Violating any of these means the work product is LOW QUALITY and must be redone.

### AP1: Transcription Without Verification
**BAD:** Reading an equation from a paper and writing it directly to a knowledge file.
**GOOD:** Reading the equation, re-deriving it yourself with `wolframscript`, checking it matches the paper, THEN writing it to the knowledge file with both the equation and your verification.

### AP2: Batch-Writing Knowledge Files
**BAD:** "Let me write all M2 knowledge files efficiently."
**GOOD:** One topic at a time. Study → experiment → test → document. Each knowledge file should take 10+ tool calls of genuine work.

### AP3: Rushing Past Understanding
**BAD:** Finishing M1 (6 physics knowledge files) in under 30 tool calls.
**GOOD:** M1 should be the LONGEST milestone. If you feel you're "done" with physics quickly, you haven't gone deep enough. Re-read the paper sections you're less sure about. Derive identities the paper states without proof.

### AP4: Writing Code Without Testing Technique First
**BAD:** Writing a package function and hoping it works.
**GOOD:** First test the technique in a standalone `wolframscript -code '...'` call. Understand how Mathematica handles the operation. Only then write the package function.

### AP5: Skipping Derivation Steps
**BAD:** "Paper I states commutation relation Eq. 12. I'll use it as given."
**GOOD:** "Paper I states Eq. 12. Let me verify it: expand D_n(Δ·f) and Δ·D_{n+1}(f) explicitly using the definition, check they match."

---

## State Tracking Protocol

### On Session Start
1. Read `nonlinear_Teukolsky/STATE.md` (create if missing)
2. Read the current milestone's task list below
3. Resume from first incomplete task
4. Keep working until blocked or context exhausted

### On Session End
1. Update `STATE.md` with current milestone, task, status, blockers

---

## File Structure

```
nonlinear_Teukolsky/
├── instructions_wolframsetup.md   # This file
├── STATE.md                       # Current execution state
├── exploration_notes/             # Exploration phase notes (completed)
├── papers/                        # Unzipped arXiv papers + references
│   ├── 2401.15516/                # Ma & Yang: core formalism (Paper I)
│   ├── 2410.14529/                # Khera, Ma, Yang: hyperboloidal method
│   ├── 2508.13294/                # Ma et al.: emergent turbulence
│   └── references/                # Downloaded reference papers (GHZ, Ori, etc.)
├── refs/                          # Cloned reference repositories
├── knowledge/                     # Organized knowledge base for LLM agents
│   ├── physics/                   # Physics reference notes
│   └── wolfram/                   # Wolfram Language technique notes
├── packages/                      # Mathematica packages (.wl files)
├── tests/                         # Test scripts (runnable via wolframscript)
├── scripts/                       # Utility scripts
└── notebooks/                     # Exploratory notebooks (future use)
```

---

## Conventions (Fixed Throughout)

| Choice | Decision | Source |
|--------|----------|--------|
| Metric signature | (+−−−) | GHZ, Ma & Yang |
| Tetrad | Kinnersley | Ma & Yang, Teukolsky (1973) |
| Tetrad normalization | l·n = 1, m·m̄ = −1 | Standard NP |
| Ψ₂ | −M·ρ³, ρ = −1/(r − ia cosθ) | Kinnersley |
| Mode decomposition | e^{−iωt+imφ} | Standard physics |
| Eigenvalue | λ from separated angular eq (BHPT convention) | BHPT packages |
| Mass | M = 1 in numerical tests | BHPT convention |
| Chandrasekhar D_n | D[f,r] − iK/Δ f + 2n(r−M)/Δ f | Ma & Yang Eq. 8 |

---

## Milestones

### M1: Physics Deep Dive — Read, Derive, Verify, Then Document

**Goal:** Build genuine understanding of the physics by reading papers, deriving key results yourself, verifying them computationally, and ONLY THEN writing knowledge files.

**This milestone should consume substantial context.** If it takes fewer than ~80 tool calls, you are too shallow.

**The pipeline for EVERY knowledge file is:**
1. **READ**: Read the relevant paper sections carefully. Read line by line, not skim.
2. **DERIVE**: Re-derive the key equations yourself. For algebraic identities, expand both sides. For differential operator relations, apply to test functions.
3. **VERIFY**: Use `wolframscript` to check your derivations numerically. Substitute specific values (e.g., r=5, θ=π/3, a=0.5, ω=0.3, m=2). Confirm both sides of each identity match to machine precision.
4. **WRITE**: Only after steps 1-3 succeed, write the knowledge file. Include both the equations AND your verification commands/results.

**Tasks:**

#### T1.1: Kerr Metric — Read & Verify
- **Read** Paper I Section 2 (Eq. 1-3). Also read the Kerr metric section of the Ori (2003) or GHZ paper for cross-reference.
- **Derive** the horizon radii r± from Δ(r)=0. Verify Σ>0 for r>r+. Compute the metric determinant.
- **Verify** with wolframscript: compute Δ, Σ, metric components at (r=5, θ=π/3, a=0.7). Verify g_{tt} g_{φφ} − g_{tφ}² gives expected sign. Verify det(g) = −Σ² sin²θ.
- **Write** `knowledge/physics/kerr_metric.md` with equations, conventions, and your verification results.

#### T1.2: Newman-Penrose Formalism — Read & Verify
- **Read** Paper I Eq. 2-6. Cross-reference with exploration_notes/repos_analysis_notes.md (Ripley's NP operator conventions).
- **Derive** the Kinnersley tetrad normalization conditions: compute l·n, l·l, m·m̄ explicitly using the BL metric and tetrad components. This requires multiplying vectors with the metric tensor.
- **Derive** at least 3 spin coefficients from their definitions (e.g., ρ = −m^a ∇_a l^b m̄_b). You don't need to do all 12, but must do enough to verify the pattern.
- **Verify** with wolframscript: evaluate all spin coefficients at (r=5, θ=π/3, a=0.5). Check ρ = −1/Γ̄, check β = cot(θ)/(2^{3/2} Γ). Check the Schwarzschild limit a→0 simplifies correctly.
- **Write** `knowledge/physics/newman_penrose.md` only after all verifications pass.

#### T1.3: Chandrasekhar Operators & Commutation Relations — Derive & Verify
This is the MOST IMPORTANT task in M1. These operators are the backbone of ALL future symbolic work.
- **Read** Paper I Eq. 7-12 with extreme care. Understand the frequency-domain reduction.
- **Derive** the commutation relations yourself:
  - Start from D_n f = ∂_r f − iK/Δ f + 2n(r−M)/Δ f
  - Compute D_n(Δ · f) explicitly: expand the derivative of the product, collect terms
  - Compute Δ · D_{n+1}(f) explicitly
  - Show they are equal (this proves Eq. 12a: Δ D_{n+1} = D_n Δ)
  - Repeat for D_n† and for the angular L operators with sinθ
- **Derive** the Γ commutators: compute D_m†(Γ^n · f) and compare to Γ^n · D_m†(f) + n·Γ^{n-1}·f
- **Verify ALL** with wolframscript: define D_n, apply to test functions f=r³+2r, g=sin²(θ)·r², check both sides of each commutation relation numerically at specific parameter values.
- **Write** knowledge file only after every single commutation relation is verified.

#### T1.4: Teukolsky Equation — Read & Verify
- **Read** Paper I Eq. 13-17 (the Teukolsky operator in Chandrasekhar form and its separation).
- **Derive** the relationship between the standard form (Δ^{-s} d/dr[Δ^{s+1} dR/dr] + V R = 0) and the Chandrasekhar factored form. Show explicitly how the radial operator for s=−2 becomes [D_0† Δ D_1† + ...] with the appropriate potential terms.
- **Verify** with wolframscript: apply both forms to a test function R(r) = r³·exp(−r/5) at specific (r, ω, m, a) and confirm they agree.
- **Read** Leaver (1985) via the BHPT/QuasiNormalModes code (refs/QuasiNormalModes/). Study how the three-term recurrence coefficients are defined. Cross-reference with Paper I's Appendix if present.
- **Verify** the angular eigenvalue formula at aω=0: for s=−2, l=2, confirm λ = l(l+1) − s(s+1) = 4 using wolframscript.
- **Write** `knowledge/physics/teukolsky_equation.md`.

#### T1.5: CCK Metric Reconstruction — Read & Verify
- **Read** Paper I Eq. 19-26 (Hertz potential definition, metric components from Hertz potential).
- **Read** the GHZ paper's Section 3-4 for the decomposition h = gauge + zero_mode + corrector + Re(S†Φ). Understand how the corrector is determined.
- **Derive** the Schwarzschild limit of the CCK formulas: when a→0, L_n† reduces to −ð_{−n}, and the formulas should simplify. Work through h_ll in the Schwarzschild limit explicitly.
- **Verify** with wolframscript: define a test Hertz potential Ψ_ORG = r^{-3} e^{imφ−iωt} ₋₂Y₂₂(θ,φ), apply the CCK operators, check that h_ll comes out finite and reasonable at (r=5, θ=π/3).
- **Write** `knowledge/physics/cck_reconstruction.md`.

#### T1.6: Second-Order Source & Mode Coupling — Read
- **Read** Paper I Eq. 46 and surrounding discussion. Understand the structure of S₄^(2).
- **Read** Paper I Section IV on mode coupling: the four channels (++, +−, −+, −−), the R_{−−}=0 result.
- **Derive** the angular coupling structure: Wigner 3j selection rules for (l₁,m₁)×(l₂,m₂)→(l₃,m₃). Verify m₁+m₂=m₃ and triangle inequality.
- **Verify** with wolframscript: compute a specific Wigner 3j symbol (e.g., ThreeJSymbol[{2,2},{2,-2},{2,0}]) and compare to known tabulated value.
- **Write** `knowledge/physics/second_order_source.md` and `knowledge/physics/key_equations.md` (a ~30-equation quick reference).

#### M1 Quality Gate
Before proceeding to M2, verify:
- [ ] Every knowledge file includes wolframscript verification commands that were actually run
- [ ] At least 4 of the 6 commutation relations from Eq. 12 were derived from scratch and verified
- [ ] The Schwarzschild limit (a→0) was checked for: metric, spin coefficients, Teukolsky operator, CCK formulas
- [ ] You can explain in your own words (not quoting the paper) why the Chandrasekhar operators are preferred over NP operators for symbolic calculation

If any of these fail, go back and deepen your work before proceeding.

---

### M2: Wolfram Technique Mastery — Study, Experiment, Test, Then Document

**Goal:** Learn Wolfram techniques by studying reference code AND actively experimenting. Each topic requires hands-on testing before documentation.

**The pipeline for EVERY technique file is:**
1. **STUDY**: Read relevant code from refs/ (cloned repos). Identify specific functions and patterns used.
2. **EXPERIMENT**: Write small test scripts and run them with `wolframscript`. Try variations. Break things intentionally to understand edge cases.
3. **TEST**: Create a non-trivial test case that exercises the technique on a physics-relevant problem (not just toy examples).
4. **DOCUMENT**: Write the knowledge file with: (a) the technique, (b) your tested code examples, (c) gotchas/edge cases you discovered.

**Tasks:**

#### T2.1: Symbolic Pattern Matching — Study refs/Teukolsky/ and refs/SpinWeightedSpheroidalHarmonics/
- **Study** how BHPT packages use `/. `, `/; `, `Condition`, `ReplaceAll`, `ReplaceRepeated` for simplifying tensor expressions. Find at least 3 concrete examples in the source code.
- **Experiment** with wolframscript: write replacement rules that simplify Kerr metric expressions (e.g., replace Δ with r²−2r+a², then reverse). Test `Collect`, `Coefficient`, `CoefficientList` on a polynomial in r with Δ factors.
- **Test**: Apply pattern matching to simplify the expression for NPmu in terms of Δ and Σ.
- **Document** in `knowledge/wolfram/symbolic_patterns.md`.

#### T2.2: Differential Operators as Higher-Order Functions
- **Study** how refs/2nd-order-teuk-derivations/ implements NP operators (look at formalism.nb patterns). Also study refs/PerturbationEquations/ for xAct-style.
- **Experiment**: Implement D_n as a Mathematica function. Test operator composition: D_1(D_0(f)). Verify the commutation relation Δ D_{n+1} = D_n Δ on 3 different test functions.
- **Test**: Implement the full Teukolsky radial operator as a composition of Chandrasekhar operators. Apply to r³ and verify against the explicit standard form.
- **Document** in `knowledge/wolfram/differential_ops.md`.

#### T2.3: Series Expansions & Continued Fractions (Leaver Method)
- **Study** refs/QuasiNormalModes/ source code: find the Leaver CF implementation. Read the convergent A_n/B_n iteration code.
- **Study** refs/SpinWeightedSpheroidalHarmonics/ for the eigenvalue Leaver method.
- **Experiment**: Implement a simple continued fraction evaluator. Test on golden ratio CF. Test on a 3-term recurrence with known solution.
- **Test**: Implement the Schwarzschild (a=0) Leaver recurrence coefficients for s=−2, l=2. Evaluate the CF equation at the known QNM frequency ω≈0.3737−0.0890i. Check it is near zero.
- **Document** in `knowledge/wolfram/series_cf.md`.

#### T2.4: Spin-Weighted Harmonics & Angular Functions
- **Study** refs/SpinWeightedSpheroidalHarmonics/ source: understand WignerD-based sYlm construction, normalization, eigenvalue methods.
- **Experiment**: Compute ₋₂Y₂₂(θ,φ) via WignerD at θ=π/4. Compare to the BHPT package value if available. Test eth operator eigenvalue relation.
- **Test**: Verify orthonormality integral ∫ ₛYₗₘ ₛȲₗ'ₘ' sinθ dθdφ = δ_{ll'} (for at least 2 pairs).
- **Document** in `knowledge/wolfram/harmonics_angular.md`.

#### T2.5: Precision, Testing & Verification Patterns
- **Study** BHPT test files: find `VerificationTest` examples, `withinRoundoff` helpers, reference data files.
- **Experiment**: Write a VerificationTest that checks a known identity. Test WorkingPrecision threading. Test machine vs arbitrary precision behavior.
- **Test**: Write a test that verifies a commutation relation both symbolically (Simplify→0) and numerically (N[...]<10^{-12}).
- **Document** in `knowledge/wolfram/precision_testing.md`.

#### M2 Quality Gate
Before proceeding to M3, verify:
- [ ] Every technique file contains code that was actually run (not hypothetical)
- [ ] You found and documented at least 2 gotchas/edge cases per technique
- [ ] The Leaver CF experiment (T2.3) produced a result within 10% of the known QNM frequency
- [ ] You tested at least one BHPT package function via wolframscript (e.g., loaded SpinWeightedSpheroidalHarmonics and evaluated an eigenvalue)

---

### M3: Core Infrastructure Packages

**Goal:** Implement foundational packages. Each package follows BHPT patterns: BeginPackage/Private/End, Options, Association returns.

**The pipeline for EVERY package is:**
1. **Design** the API: what functions, what arguments, what returns. Write the function signatures as comments first.
2. **Implement** each function one at a time. After each function, test it immediately with `wolframscript -file tests/test_<pkg>.wl`.
3. **Test** comprehensively: Schwarzschild limit, specific numerical values, edge cases.
4. **Fix** any failures before moving to the next function.

**Tasks:**

#### T3.1: KerrGeometry.wl + tests/test_kerr_geometry.wl
- Functions: KerrDelta, KerrSigma, KerrK, KerrRplus, KerrRminus, KerrOmegaH, KerrSurfaceGravity, TortoiseStar
- Tests: Δ(r±)=0, Σ>0, Schwarzschild limit, metric properties
- Write the package, then the tests, then run and fix until all pass.

#### T3.2: NewmanPenrose.wl + tests/test_newman_penrose.wl
- Functions: KinnersleyTetrad, NPSpinCoefficients (ρ,τ,π,μ,γ,β,α,ε), BackgroundPsi2
- Chandrasekhar operators: ChanDn, ChanDnDag, ChanLn, ChanLnDag
- Tests: Tetrad normalization (l·n=1, m·m̄=−1), commutation relations (Eq. 12), Schwarzschild limits, spin coefficient values at specific (r,θ,a)
- **Critical**: The commutation relation tests must use NUMERICAL verification (not Simplify===0). Evaluate both sides at specific (r,θ,a,ω,m) values and check |lhs−rhs| < 10^{-10}.

#### T3.3: SpinWeightedHarmonics.wl + tests/test_harmonics.wl
- Functions: sYlm (via WignerD), EthOp, EthBarOp
- Tests: Known values at specific angles, eth eigenvalue relation, reflection property ₛYₗₘ(π−θ)=(−1)^{l+m} ₋ₛYₗₘ(θ)
- **Note from prior trials**: NIntegrate with ComplexExpand on WignerD expressions is very slow. Use pointwise evaluation for normalization checks, not numerical integration.

#### T3.4: TeukolskyEquation.wl + tests/test_teukolsky.wl
- Functions: TeukolskyRadialOp (both standard and Chandrasekhar forms), AngularEigenvalue (small-aω expansion), LeaverCF (QNM finder)
- Tests: Operator equivalence (standard vs Chandrasekhar on test functions), known QNM frequencies (Schwarzschild l=2,m=2: ω≈0.3737−0.0890i), angular eigenvalue at aω=0
- **Note from prior trials**: The Leaver coefficient conventions are notoriously tricky. Study refs/QuasiNormalModes/ source code carefully before implementing. If your QNM finder doesn't converge, document the known issue and move on — do NOT spend excessive context debugging convention mismatches.

#### T3.5: HertzPotential.wl + tests/test_hertz.wl
- Functions: HertzToMetric (h_ll, h_lm̄, h_mm̄ from Ψ_ORG), PerturbedPsi2, PerturbedPsi3
- Tests: ORG gauge conditions, Schwarzschild↔Kerr consistency at a=0
- **Critical**: Pay attention to spin weights in the eth operator applications. The Hertz potential Ψ̄_ORG has spin weight −2, so the first eth application must use EthOp[−2,...], the second EthOp[−1,...].

#### T3.6: Test runner
- tests/run_all_tests.wl and scripts/run_test.sh
- One-command full test suite execution

---

### M4: Integration Testing

**Goal:** Validate complete pipeline against known results.

**Tasks:**
- T4.1: Full test suite pass (run_all_tests.wl)
- T4.2: Schwarzschild end-to-end: QNM → Hertz → metric → Weyl scalar consistency
- T4.3: Kerr (a=0.5) end-to-end test (may have known Leaver convergence issues — document)
- T4.4: Cross-validate QNM frequencies against published Berti tables or qnm Python package
- T4.5: Verify R_{−−}=0 channel vanishing (or document as future work if requires source term infrastructure)

---

### M5: Workflow Framework

**Goal:** Establish development workflow for future derivation sessions.

**Tasks:**
- T5.1: `STATE.md` template for session tracking
- T5.2: `WORKFLOW.md` — how to load packages, run tests, extend infrastructure, debug
- T5.3: `NEXT_STEPS.md` — roadmap for actual derivation work
- T5.4: Final review of all knowledge files — check that every equation has a verification
- T5.5: Full test suite final run

---

## Task Execution Rules

1. **One task at a time.** Complete fully before moving on.
2. **Test after every package change.** Run the relevant test file.
3. **Verify before documenting.** Never write a knowledge file equation you haven't checked computationally.
4. **Document conventions.** Every sign choice, every normalization.
5. **Schwarzschild first.** Test everything in the a=0 limit before Kerr.
6. **Read before writing.** Re-read the relevant paper section before writing each knowledge file, even if you read it during exploration.
7. **Derive, don't transcribe.** The purpose of knowledge files is to record VERIFIED understanding, not to copy equations from papers. Include your verification steps.
