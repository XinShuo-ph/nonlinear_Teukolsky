# Nonlinear Teukolsky Equation: Wolfram Infrastructure Setup

## Goal
Build a rigorously tested Wolfram Mathematica infrastructure for deriving second-order (and eventually third-order) Teukolsky equations for Kerr black holes, using the Newman-Penrose formalism and the CCK metric reconstruction framework described in Ma & Yang (arXiv:2401.15516).

This is the **infrastructure-of-infrastructure** layer: utility packages, validated building blocks, and a development workflow — NOT the derivations themselves.

---

## Execution Mode

**CONTINUOUS EXECUTION:** Do NOT pause between tasks or milestones to ask for confirmation. Complete all tasks sequentially. When a milestone completes, immediately proceed to the next.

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

### M1: Knowledge Base — Physics
Extract and organize essential equations from all three papers and reference works into structured knowledge files.

Tasks:
- T1.1: `knowledge/physics/kerr_metric.md` — Kerr metric (BL, EF), Δ, Σ, K, r±, ΩH, tortoise r*, surface gravity κ
- T1.2: `knowledge/physics/newman_penrose.md` — Kinnersley tetrad, all 12 spin coefficients (background), Ψ₂, Chandrasekhar operators D_n/D_n†/L_n†/L_n with explicit definitions, commutation relations (Eq. 12 of Paper I), GHP operators (thorn, edth) from GHZ
- T1.3: `knowledge/physics/teukolsky_equation.md` — Full Teukolsky operator, separated radial/angular equations, boundary conditions (In/Up), Leaver's method, MST method overview, angular eigenvalue expansion
- T1.4: `knowledge/physics/cck_reconstruction.md` — Hertz potential Ψ_ORG, CCK metric components (h_ll, h_lm̄, h_mm̄) from Paper I Eqs. 20/24/26, GHZ decomposition (gauge + zero_mode + corrector + S†Φ), corrector ODEs, adjoint Teukolsky
- T1.5: `knowledge/physics/second_order_source.md` — Source S₄^(2) structure from Paper I Eq. 46, dependence on Ψ₂^(1) and Ψ₃^(1), four coupling channels (++,+−,−+,−−), R_{−−}=0 result
- T1.6: `knowledge/physics/key_equations.md` — Quick-reference sheet: ~30 numbered equations most needed during derivation

### M2: Knowledge Base — Wolfram Techniques
Document Wolfram Language techniques by studying reference code and Mathematica documentation. Each file must include **tested** code examples run via wolframscript.

Tasks:
- T2.1: `knowledge/wolfram/symbolic_patterns.md` — Pattern matching (/., /;, Condition), ReplaceAll/Repeated, rule-based simplification for tensor expressions, Collect/Coefficient for term grouping
- T2.2: `knowledge/wolfram/differential_ops.md` — Implementing D_n as higher-order functions, operator composition, frequency-domain operators, D[] for symbolic derivatives, chain rule handling
- T2.3: `knowledge/wolfram/series_cf.md` — Series/SeriesCoefficient, continued fractions (Leaver-style A_n/B_n convergent iteration), memoized recurrence relations, asymptotic expansions
- T2.4: `knowledge/wolfram/harmonics_angular.md` — WignerD for sYlm, SpinWeightedSpheroidalHarmonics package API, eigenvalue computation (spectral vs Leaver), normalization, Wigner 3j for coupling
- T2.5: `knowledge/wolfram/precision_testing.md` — WorkingPrecision, Precision/Accuracy, N[...,prec], VerificationTest, TestReport, withinRoundoff patterns, machine vs arbitrary precision

### M3: Core Infrastructure Packages
Implement foundational packages. Each package follows BHPT patterns: BeginPackage/Private/End, Options, Association returns.

Tasks:
- T3.1: `packages/KerrGeometry.wl` + `tests/test_kerr_geometry.wl`
  - Functions: KerrDelta, KerrSigma, KerrK, KerrRplus, KerrRminus, KerrOmegaH, KerrSurfaceGravity, TortoiseStar
  - Tests: Δ(r±)=0, Σ>0, Schwarzschild limit, metric properties

- T3.2: `packages/NewmanPenrose.wl` + `tests/test_newman_penrose.wl`
  - Functions: KinnersleyTetrad, NPSpinCoefficients (ρ,τ,π,μ,γ,β,α,ε), BackgroundPsi2
  - Chandrasekhar operators: ChanDn, ChanDnDag, ChanLn, ChanLnDag
  - Tests: Tetrad normalization, commutation relations (Eq. 12), Schwarzschild limits, spin coefficient values

- T3.3: `packages/SpinWeightedHarmonics.wl` + `tests/test_harmonics.wl`
  - Functions: sYlm (via WignerD), EthOp, EthBarOp, Wigner3j coupling
  - Tests: Orthonormality, reflection property, eth eigenvalue relation, coupling integral values

- T3.4: `packages/TeukolskyEquation.wl` + `tests/test_teukolsky.wl`
  - Functions: TeukolskyRadialOp, TeukolskyAngularOp, AngularEigenvalue (small-aω), LeaverCF (QNM finder)
  - Tests: Operator on test functions, known QNM frequencies (Schwarzschild l=2,m=2), angular eigenvalue limits

- T3.5: `packages/HertzPotential.wl` + `tests/test_hertz.wl`
  - Functions: HertzToMetric (h_ll, h_lm̄, h_mm̄ from Ψ_ORG), PerturbedPsi2, PerturbedPsi3
  - Tests: ORG gauge conditions (h_nl=h_nn=h_nm=h_mm̄=0), Schwarzschild consistency

- T3.6: `packages/TestUtilities.wl` + `tests/run_all_tests.wl` + `scripts/run_test.sh`
  - Test runner, numerical tolerance helpers, timing, result formatting

### M4: Integration Testing
Validate complete pipeline against known results.

Tasks:
- T4.1: Full test suite pass (run_all_tests.wl)
- T4.2: Schwarzschild end-to-end: QNM → Hertz → metric → Weyl scalar consistency
- T4.3: Kerr (a=0.5) end-to-end test
- T4.4: Cross-validate QNM frequencies against published Berti tables
- T4.5: Verify R_{−−}=0 channel vanishing

### M5: Workflow Framework
Establish development workflow for future derivation sessions.

Tasks:
- T5.1: `STATE.md` template for session tracking
- T5.2: `WORKFLOW.md` — how to load packages, run tests, extend infrastructure, debug
- T5.3: `NEXT_STEPS.md` — roadmap for actual derivation work (which calculations first, expected difficulties)
- T5.4: Final review of all knowledge files and packages
- T5.5: Full test suite final run

---

## Task Execution Rules

1. **One task at a time.** Complete fully before moving on.
2. **Test after every package change.** Run the relevant test file.
3. **Verify symbolically.** Every identity should be checked (expression → 0).
4. **Document conventions.** Every sign choice, every normalization.
5. **Schwarzschild first.** Test everything in the a=0 limit before Kerr.
