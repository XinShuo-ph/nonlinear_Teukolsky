# 8-Plan Project: Second-Order Teukolsky Equation Reproduction

## Project Intent (Structured Re-expression)

This project reproduces the second-order Teukolsky equation computation for Kerr black holes, following the formalism of Ma & Yang (2401.15516) and validated against Khera, Ma, Yang (2410.14529) and Ma et al. (2508.13294). The work is organized into 8 sequential instruction plans, each producing a verifiable milestone.

### What This Project IS
- A systematic, reproducible computational physics project in Wolfram Mathematica
- A pipeline that starts from raw physics (NP formalism, Kerr geometry) and ends with quantitative excitation factors ξ that match published values
- An infrastructure designed to be extended to third-order Teukolsky in the future
- A project that learns from mistakes: each plan revision incorporates lessons from previous executions

### What This Project IS NOT
- Not a rush to produce numbers — quality and verification at every step
- Not Schwarzschild-only — Kerr (a≠0) is required for physical completeness
- Not a transcription of papers — every equation must be independently verified

### The 8 Plans

| Plan | File | Goal | Key Output |
|------|------|------|------------|
| 1 | `instructions_wolframsetup.md` | Infrastructure-of-infrastructure | 5 core packages, 185 tests ✅ |
| 2 | `instructions_2_infradesign.md` | Prototype & design full pipeline | `design/api_design.md`, prototypes |
| 3 | `instructions_3_infradev.md` | Implement full infrastructure | 6+ new packages, nontrivial tests |
| 4 | `instructions_4_Hertzdev.md` | Complete Hertz potential for Kerr | Full metric/Weyl reconstruction |
| 5 | `instructions_5_2ndTeukdev.md` | Source term S₄⁽²⁾ | A₁–A₄ coefficients, Q(r) |
| 6 | `instructions_6_Solverdev.md` | Integrated solver | Excitation factor ξ for Kerr |
| 7 | `instructions_7_derivation_reprod.md` | Analytical reproduction | Verified derivation scripts |
| 8 | `instructions_8_numerical_reprod.md` | Numerical reproduction | Tables, plots matching Papers I-III |

### Execution Principles

1. **Sequential with rollbacks:** Each plan depends on all previous. If Plan 5 reveals a missing feature from Plan 3, save progress, return to Plan 3, fix, then re-execute Plan 5.

2. **Git branch structure:** All work under `8_plan_reprod/` namespace:
   - `8_plan_reprod/plan_drafting` — plan creation
   - `8_plan_reprod/plan2_execution` — Plan 2 execution
   - `8_plan_reprod/plan2_v2` — if Plan 2 needs revision
   - `8_plan_reprod/plan3_execution` — Plan 3 execution
   - etc.

3. **Knowledge accumulation:** After each plan completes, knowledge files are updated. Later plans benefit from accumulated know-how.

4. **Plan revision:** Plans are living documents. If execution reveals the plan is incomplete, the plan is revised before continuing.

### Lessons from Plan 1 Iterations

The first plan was executed 3 times (branches: `first_trial`, `second_trial`, `third_trial`) with instruction revisions between each. Key lessons incorporated into Plans 2-8:

- **Anti-rush rules:** Every milestone requires substantial work; no shortcuts
- **Prototype before implement:** Design decisions must be backed by working code
- **Nontrivial test functions:** No more `r^2 Exp[-r/5]` — use actual QNM solutions
- **Kerr is mandatory:** Schwarzschild-only is a trap; physical results require a≠0
- **Sign conventions are critical:** Our EthOp = −Paper_I_ð; document every convention choice
- **Cross-validate with BHPT:** Independent reference values catch bugs that unit tests miss
