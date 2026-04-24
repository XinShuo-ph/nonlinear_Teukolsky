# Nonlinear Teukolsky Equation: Wolfram Infrastructure Setup

## Goal
Build a rigorously tested Wolfram Mathematica infrastructure for deriving second-order (and eventually third-order) Teukolsky equations for Kerr black holes, using the Newman-Penrose formalism and the CCK metric reconstruction framework described in Ma & Yang (arXiv:2401.15516).

This is the **infrastructure-of-infrastructure** layer: utility packages, validated building blocks, and a development workflow — NOT the derivations themselves. The actual derivations will be carried out in ~3 months of subsequent development sessions that build on this infrastructure.

---

## Execution Mode

**CONTINUOUS EXECUTION:** Do NOT pause between tasks or milestones to ask for confirmation. Complete all tasks sequentially until:
- All milestones are done, OR
- A blocking error requires user input, OR
- Context limit (~10k tokens remaining)

When a milestone completes, immediately proceed to the next milestone's tasks.

---

## State Tracking Protocol

### On Session Start
1. Read `nonlinear_Teukolsky/STATE.md` (create if missing)
2. Read the current milestone's task file (e.g., `nonlinear_Teukolsky/m1_tasks.md`)
3. Resume from first incomplete task
4. **Keep working until blocked or context exhausted**

### On Session End (or ~10k tokens remain)
1. Update `STATE.md` with:
   - Current milestone number
   - Current task number
   - One-line status
   - Any blockers
2. Do NOT write summaries or reports unless specified by the milestone

---

## File Structure

```
nonlinear_Teukolsky/
├── instructions_wolframsetup.md   # This file (master plan, read-only reference)
├── STATE.md                       # Current execution state
├── m1_tasks.md ... m5_tasks.md    # Milestone task breakdowns
│
├── papers/                        # Unzipped arXiv papers (read-only reference)
│   ├── 2401.15516/                # Ma & Yang: core formalism (Paper I)
│   ├── 2410.14529/                # Khera, Ma, Yang: hyperboloidal method
│   └── 2508.13294/                # Ma et al.: emergent turbulence
│
├── knowledge/                     # Organized knowledge base for LLM agents
│   ├── physics/                   # Physics reference notes
│   │   ├── kerr_metric.md         # Kerr metric in various coordinates
│   │   ├── newman_penrose.md      # NP formalism: tetrad, spin coefficients, Weyl scalars
│   │   ├── teukolsky_equation.md  # Teukolsky equation: operator, separation, boundary conditions
│   │   ├── cck_reconstruction.md  # CCK metric reconstruction and Hertz potential
│   │   ├── second_order_source.md # Second-order Teukolsky source term structure
│   │   ├── mode_coupling.md       # QQNM classification, coupling channels
│   │   └── key_equations.md       # Quick-reference equation sheet
│   │
│   └── wolfram/                   # Wolfram Language technique notes
│       ├── symbolic_patterns.md   # Pattern matching, rule-based transformations
│       ├── tensor_calculus.md     # Tensor manipulation in Mathematica
│       ├── differential_ops.md    # Implementing differential operators
│       ├── series_expansion.md    # Series, asymptotic expansions, recurrence relations
│       ├── spectral_methods.md    # Chebyshev, spherical/spheroidal harmonics
│       ├── numerical_precision.md # Arbitrary precision, convergence testing
│       └── testing_patterns.md    # Verification and unit testing patterns
│
├── packages/                      # Mathematica packages (.wl files)
│   ├── KerrGeometry.wl            # Kerr metric, coordinates, basic functions
│   ├── NewmanPenrose.wl           # NP formalism: tetrad, spin coefficients, derivative ops
│   ├── TeukolskyEquation.wl       # Teukolsky operator, angular/radial separation
│   ├── SpinWeightedHarmonics.wl   # Spin-weighted spherical/spheroidal harmonics
│   ├── HertzPotential.wl          # Hertz potential and CCK reconstruction
│   └── TestSuite.wl               # Validation and testing utilities
│
├── tests/                         # Test scripts (runnable via wolframscript)
│   ├── test_kerr_geometry.wl      # Validate Kerr metric properties
│   ├── test_newman_penrose.wl     # Validate NP identities
│   ├── test_teukolsky.wl          # Validate Teukolsky operator
│   ├── test_harmonics.wl          # Validate spin-weighted harmonics
│   ├── test_hertz.wl              # Validate Hertz potential & reconstruction
│   └── run_all_tests.wl           # Run entire test suite
│
├── scripts/                       # Utility scripts
│   └── run_test.sh                # Shell wrapper for running tests
│
└── notebooks/                     # Exploratory notebooks (future use)
```

---

## Physics Background Summary

The project centers on **second-order perturbation theory of Kerr black holes** using the **Newman-Penrose (NP) formalism**. The key computational pipeline is:

1. **Kerr Background**: Boyer-Lindquist metric, Kinnersley tetrad, background NP quantities (spin coefficients Ψ₂⁰, ρ⁰, μ⁰, etc.)
2. **Linear Perturbation**: Teukolsky equation for Ψ₀⁽¹⁾ and Ψ₄⁽¹⁾, separation into radial/angular parts, QNM boundary conditions via Leaver's method
3. **Metric Reconstruction**: From Ψ₄⁽¹⁾ → Hertz potential Ψ_ORG → linearized metric h_ab via CCK (Chrzanowski-Cohen-Kegeles) in Outgoing Radiation Gauge (ORG)
4. **Second-Order Source**: Compute G_ab⁽²⁾[h⁽¹⁾, h⁽¹⁾] → convert to Teukolsky source S₄⁽²⁾
5. **Second-Order Solution**: Solve T[Ψ₄⁽²⁾] = S₄⁽²⁾ with appropriate boundary conditions

Key derivative operators (Chandrasekhar notation):
- D_n: radial, with index n controlling (r-1)/Δ coefficient
- D_n†: conjugate radial operator
- L_n†: angular, with index n controlling cot θ coefficient
- L_n: conjugate angular operator

These satisfy crucial commutation relations (Eq. 12 in Paper I) that are the backbone of all symbolic calculations.

---

## Milestones

### M1: Physics Knowledge Extraction
**Goal:** Extract and organize all essential equations and concepts from the papers into a structured knowledge base.
**Entry:** Papers unzipped and readable.
**Exit criteria:** All files in `knowledge/physics/` written with correct, cross-referenced equations.

Tasks (extract into `m1_tasks.md`):
- [ ] T1: Extract Kerr metric, Δ, Σ, r±, and coordinate definitions → `knowledge/physics/kerr_metric.md`
- [ ] T2: Extract Kinnersley tetrad, NP spin coefficients, background Weyl scalars → `knowledge/physics/newman_penrose.md`
- [ ] T3: Extract derivative operators (D_n, D_n†, L_n†, L_n), their commutation relations, connection to NP operators → append to `newman_penrose.md`
- [ ] T4: Extract Teukolsky equation (operator form, separated form, Leaver's method, boundary conditions) → `knowledge/physics/teukolsky_equation.md`
- [ ] T5: Extract CCK reconstruction: Hertz potential definition, metric components h_ll, h_mm̄, h_lm̄, spin coefficients, Weyl scalars Ψ₂⁽¹⁾, Ψ₃⁽¹⁾ from Hertz potential → `knowledge/physics/cck_reconstruction.md`
- [ ] T6: Extract second-order source term structure S₄⁽²⁾ and its dependence on Weyl scalars → `knowledge/physics/second_order_source.md`
- [ ] T7: Extract QQNM classification, four coupling channels (++, +−, −+, −−), amplitude ratio definitions → `knowledge/physics/mode_coupling.md`
- [ ] T8: Create quick-reference equation sheet with the ~30 most important equations numbered for cross-referencing → `knowledge/physics/key_equations.md`

### M2: Wolfram Language Technique Mastery
**Goal:** Learn and document all Wolfram Language techniques needed for symbolic GR calculations, by studying Mathematica documentation and analyzing reference code (Ripley's notebook, BlackHolePerturbationToolkit).
**Entry:** Completed M1.
**Exit criteria:** All files in `knowledge/wolfram/` written with working code examples tested via `wolframscript`.

Tasks (extract into `m2_tasks.md`):
- [ ] T1: Study and document pattern matching and rule-based simplification (`/. , /; , _., Condition, ReplaceAll, ReplaceRepeated`) for symbolic tensor expressions → `knowledge/wolfram/symbolic_patterns.md`
- [ ] T2: Study tensor manipulation: how Ripley's notebook and BHPT handle indexed quantities, symmetries, contraction → `knowledge/wolfram/tensor_calculus.md`
- [ ] T3: Study implementing differential operators as Mathematica functions (operator composition, handling of frequency-domain vs position-domain, partial derivatives) → `knowledge/wolfram/differential_ops.md`
- [ ] T4: Study Series, SeriesCoefficient, asymptotic expansion, recurrence relations (critical for Leaver's method) → `knowledge/wolfram/series_expansion.md`
- [ ] T5: Study Chebyshev expansion, spin-weighted spherical harmonics implementation, SphericalHarmonicY, custom angular functions → `knowledge/wolfram/spectral_methods.md`
- [ ] T6: Study arbitrary precision arithmetic ($MinPrecision, SetPrecision, N[..., prec]), convergence testing patterns → `knowledge/wolfram/numerical_precision.md`
- [ ] T7: Study testing patterns: VerificationTest, TestReport, numerical vs symbolic verification, tolerance-based comparison → `knowledge/wolfram/testing_patterns.md`

### M3: Core Infrastructure Packages
**Goal:** Implement the foundational Mathematica packages with all utility functions needed for the derivation pipeline.
**Entry:** Completed M1 + M2.
**Exit criteria:** All packages in `packages/` implemented and loadable. Each package has clear API documentation in its header.

Tasks (extract into `m3_tasks.md`):
- [ ] T1: Implement `KerrGeometry.wl` — Kerr metric functions: `KerrDelta[r,a]`, `KerrSigma[r,theta,a]`, `KerrRplus[a]`, `KerrRminus[a]`, `BoyerLindquistMetric[r,theta,a]`, `Gamma[r,theta,a]` (= r + i a cos θ)
- [ ] T2: Write `tests/test_kerr_geometry.wl` — verify: Δ(r±)=0, Σ>0, metric signature, determinant, Schwarzschild limit
- [ ] T3: Implement `NewmanPenrose.wl` — Kinnersley tetrad vectors, all 12 NP spin coefficients (background), background Weyl scalar Ψ₂⁰
- [ ] T4: Implement Chandrasekhar derivative operators in `NewmanPenrose.wl`: `ChanDn[n,expr,r,omega,m,a]`, `ChanDnDagger[n,...]`, `ChanLnDagger[n,...]`, `ChanLn[n,...]`
- [ ] T5: Implement commutation relations as transformation rules in `NewmanPenrose.wl`, verify they match Eq. (12) of Paper I
- [ ] T6: Write `tests/test_newman_penrose.wl` — verify: tetrad normalization, spin coefficient values at specific (r,θ,a), Schwarzschild limits, commutation relations on test functions
- [ ] T7: Implement `TeukolskyEquation.wl` — Teukolsky operator (both t-φ form and separated radial/angular form), angular eigenvalue interface
- [ ] T8: Implement Leaver's method in `TeukolskyEquation.wl`: three-term recurrence relation, QNM frequency finder (minimal solution condition)
- [ ] T9: Write `tests/test_teukolsky.wl` — verify: Teukolsky operator on known QNM solutions gives zero (to numerical precision), known QNM frequencies reproduced for Schwarzschild
- [ ] T10: Implement `SpinWeightedHarmonics.wl` — spin-weighted spherical harmonics ₛYₗₘ, basic spheroidal harmonic interface, eth/ethbar operators
- [ ] T11: Write `tests/test_harmonics.wl` — verify: orthonormality, eigenvalue equation, ₛYₗₘ(π−θ)=(−1)^{l+m} ₋ₛYₗₘ(θ), Schwarzschild limit of L†/L vs eth/ethbar
- [ ] T12: Implement `HertzPotential.wl` — Hertz potential construction from QNM radial function, CCK metric reconstruction formulas (h_ll, h_mm̄, h_lm̄), Weyl scalars Ψ₂⁽¹⁾, Ψ₃⁽¹⁾ from Hertz potential
- [ ] T13: Write `tests/test_hertz.wl` — verify: reconstructed metric satisfies linearized Einstein equations (or equivalently, Ψ₄ from reconstructed metric matches input), ORG gauge conditions, Schwarzschild limits
- [ ] T14: Implement `TestSuite.wl` — test runner utilities, numerical comparison with tolerance, symbolic equality checker, timing utilities
- [ ] T15: Write `tests/run_all_tests.wl` and `scripts/run_test.sh` — one-command full test suite execution

### M4: Integration Testing & Validation
**Goal:** Validate the complete pipeline end-to-end against known results from the literature.
**Entry:** Completed M3.
**Exit criteria:** End-to-end pipeline reproduces known results. Validation report confirms all checks pass.

Tasks (extract into `m4_tasks.md`):
- [ ] T1: Run full test suite via `scripts/run_test.sh`, fix any failures
- [ ] T2: End-to-end test: For Schwarzschild (a=0), l=m=2 QNM, verify the complete chain: QNM frequency → Hertz potential → metric reconstruction → Weyl scalars → consistency
- [ ] T3: End-to-end test: For Kerr (a=0.5), l=m=2 QNM, verify same chain
- [ ] T4: Verify Ψ₂⁽¹⁾ expression (Eq. 34 of Paper I) against direct computation from reconstructed metric for Schwarzschild
- [ ] T5: Verify that the (−−) coupling channel vanishes, as proven analytically in the papers
- [ ] T6: Cross-check Schwarzschild QNM frequencies against published values (Berti's tables or qnm package)
- [ ] T7: Document validation results and any numerical precision requirements in `knowledge/physics/validation_notes.md`

### M5: Workflow Framework & Development Guide
**Goal:** Establish the development workflow, session management protocol, and documentation for future derivation sessions.
**Entry:** Completed M4.
**Exit criteria:** A self-contained, documented infrastructure ready for ~3 months of derivation work.

Tasks (extract into `m5_tasks.md`):
- [ ] T1: Create `STATE.md` template with proper fields for tracking derivation progress
- [ ] T2: Create a `WORKFLOW.md` guide for future agent sessions: how to load packages, run tests, extend the infrastructure, debug symbolic calculations
- [ ] T3: Review all knowledge/ files for completeness and accuracy, fix any issues found
- [ ] T4: Final full test suite run, ensure all tests pass
- [ ] T5: Create `NEXT_STEPS.md` — detailed roadmap for the actual derivation work: which calculations to tackle first, expected difficulties, references to specific equations in the papers

---

## Task Execution Rules

1. **One task at a time.** Complete fully before moving on.

2. **Test after every package change.** Run the relevant test file after modifying any .wl package.

3. **Never pause for confirmation.** Complete task → next task. Keep going.

4. **Wolfram code must run.** Every .wl file must be executable via `wolframscript -file <path>` without errors.

5. **Knowledge files must be precise.** Equations must match the papers exactly. Include paper reference (e.g., "Eq. (7) of 2401.15516") for every equation.

6. **Cross milestones automatically.** When M1 completes, start M2 immediately.

7. **Budget awareness:**
   - First 10% of milestone: understand scope
   - Middle 80%: execute tasks
   - Last 10%: wrap up, verify, update STATE.md

---

## STATE.md Template

```markdown
# Current State

Milestone: M1
Task: 1 of 8
Status: Extracting Kerr metric definitions
Blockers: None

## Quick Resume Notes
- Wolfram Engine: v14.3.0, wolframscript available
- Working in: nonlinear_Teukolsky/
- Last test run: [status]
- Key papers: 2401.15516 (Paper I, core formalism), 2410.14529 (hyperboloidal), 2508.13294 (turbulence)
```

---

## Key References

| Paper | arXiv | Key Content |
|-------|-------|-------------|
| Ma & Yang (Paper I) | 2401.15516 | Core formalism: CCK, Hertz potential, 2nd-order Teukolsky, excitation factors |
| Khera, Ma, Yang | 2410.14529 | Hyperboloidal slicing, pseudospectral method, coupling channels |
| Ma et al. | 2508.13294 | Nonlinear turbulence, 3rd-order effects, mode interactions |
| Chandrasekhar | Book | NP formalism, derivative operators, Kerr geometry |
| Ripley | GitHub | Reference Mathematica notebook for 2nd-order Teukolsky |
| BHPT | GitHub org | Toolkit packages: Teukolsky, KerrGeodesics, QNMs, SpinWeightedHarmonics |

---

## Anti-Patterns (Avoid)

- ❌ **Implementing derivations prematurely** — This is infrastructure, not the derivation
- ❌ **Skipping tests** — Every function must be tested before moving on
- ❌ **Hardcoding values** — Use parameters (M, a, l, m, ω) throughout
- ❌ **Ignoring Schwarzschild limits** — Always verify a=0 case as sanity check
- ❌ **Large monolithic files** — Keep packages focused, one concern per file
- ❌ **Untested commutation relations** — These are the backbone; verify exhaustively
- ❌ **Pausing for confirmation** — Keep executing until blocked or context exhausted

---

## Context Efficiency Tips

- Knowledge files serve as persistent memory across sessions — invest in quality
- Run `wolframscript -code '...'` for quick one-off tests instead of loading full packages
- When debugging symbolic expressions, test with specific numerical values first
- Use `FullSimplify` sparingly (slow); prefer targeted simplification rules
- For Schwarzschild limits, set a→0 before evaluating (avoid 0/0 issues)
- Save working intermediate results to avoid recomputation across sessions
