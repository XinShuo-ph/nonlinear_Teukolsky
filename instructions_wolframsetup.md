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

**Target knowledge files** (these are the DESTINATIONS, not the specification of what to write):
- `knowledge/physics/kerr_metric.md`
- `knowledge/physics/newman_penrose.md`
- `knowledge/physics/teukolsky_equation.md`
- `knowledge/physics/cck_reconstruction.md`
- `knowledge/physics/second_order_source.md`
- `knowledge/physics/key_equations.md` (a quick-reference equation sheet)

You may create additional files if your reading reveals topics that deserve their own document (e.g., mode coupling, GHP formalism, hyperboloidal slicing). The file list above is a minimum, not a ceiling.

**How to execute M1:**

Do NOT look at the file list above and start writing files top-to-bottom. Instead:

1. **Read Paper I (2401.15516) section by section.** Start from Section I. After each section, stop and reflect: what are the key equations? What is assumed vs derived? What references are cited for results stated without proof?

2. **Follow references.** When Paper I cites a result (e.g., Chandrasekhar's commutation relations, Teukolsky's original equation, Chrzanowski's reconstruction), go read the referenced source — either from `papers/references/` or from `exploration_notes/`. If the reference isn't downloaded yet, fetch it. Understand the result in its original context before returning to Paper I.

3. **Derive, don't transcribe.** When you encounter a key identity or equation, re-derive it yourself using `wolframscript`. For example:
   - If you read a commutation relation, implement the operators and verify numerically that both sides agree on test functions.
   - If you read that a metric has certain properties, compute those properties explicitly.
   - If you read that an operator factorizes, expand the factored form and show it matches the unfactored form.
   The choice of WHICH equations to derive is yours — focus on the ones that seem most important or least obvious.

4. **Read Papers II and III** (2410.14529 and 2508.13294) for additional context. These build on Paper I and may illuminate aspects of the formalism that Paper I treats briefly.

5. **Only write knowledge files after understanding is established.** A knowledge file should reflect YOUR verified understanding, not a copy of the paper. Include the equations, your derivation notes, and the wolframscript verification commands you ran. If you're unsure about a sign convention or normalization, say so explicitly and document what you checked.

6. **The key_equations.md file should be written LAST**, after all other physics knowledge files are complete. It is a curated quick-reference that you assemble from the understanding you've built.

#### M1 Quality Gate
Before proceeding to M2, verify:
- [ ] You have read all three papers (not just Paper I)
- [ ] You have followed at least 5 references from the papers to their original sources
- [ ] Every knowledge file includes wolframscript commands that were actually run, not hypothetical code
- [ ] You verified the Schwarzschild limit (a→0) for at least 3 different quantities
- [ ] You can explain in your own words (not quoting the paper) why the Chandrasekhar operators are preferred over raw NP operators for symbolic calculation

If any of these fail, go back and deepen your work before proceeding.

---

### M2: Wolfram Technique Mastery — Study, Experiment, Test, Then Document

**Goal:** Learn Wolfram techniques by studying reference code AND actively experimenting. Each topic requires hands-on testing before documentation.

**The pipeline for EVERY technique file is:**
1. **STUDY**: Read relevant code from refs/ (cloned repos). Identify specific functions and patterns used.
2. **EXPERIMENT**: Write small test scripts and run them with `wolframscript`. Try variations. Break things intentionally to understand edge cases.
3. **TEST**: Create a non-trivial test case that exercises the technique on a physics-relevant problem (not just toy examples).
4. **DOCUMENT**: Write the knowledge file with: (a) the technique, (b) your tested code examples, (c) gotchas/edge cases you discovered.

**Target knowledge files** (minimum set — add more if your exploration warrants it):
- `knowledge/wolfram/symbolic_patterns.md`
- `knowledge/wolfram/differential_ops.md`
- `knowledge/wolfram/series_cf.md`
- `knowledge/wolfram/harmonics_angular.md`
- `knowledge/wolfram/precision_testing.md`

**How to execute M2:**

Do NOT write these files from memory or general Mathematica knowledge. Instead:

1. **Read actual source code from refs/.** Open the cloned repos (refs/Teukolsky/, refs/QuasiNormalModes/, refs/SpinWeightedSpheroidalHarmonics/, refs/2nd-order-teuk-derivations/, etc.) and read the .wl/.m/.nb files function by function. Identify patterns, idioms, and techniques that are specific to symbolic GR calculations — not generic Mathematica tutorial content.

2. **Experiment hands-on.** For each technique you identify, write a small `wolframscript` test. Don't just read about it — run it. Try variations. Break things intentionally to find edge cases. For example:
   - If you find a pattern-matching trick in a BHPT package, reproduce it on a simpler expression, then try it on a Kerr metric expression.
   - If you find a continued fraction implementation, run it, modify parameters, observe convergence behavior.
   - If you see a precision-management pattern, test what happens with insufficient precision.

3. **Focus on what surprised you or what you got wrong at first.** The most valuable content for knowledge files is the non-obvious stuff: gotchas, edge cases, techniques that differ from textbook Mathematica usage, sign convention traps, performance pitfalls.

4. **Test each technique on a physics-relevant problem** (not just toy examples) before documenting it. A technique file is only useful if it demonstrates the technique working on the kind of expressions that will appear in the actual derivation work.

5. **Document what you LEARNED, not what you already knew.** If a technique is standard Mathematica (e.g., basic D[] usage), spend minimal space on it. If a technique is specific to symbolic GR (e.g., how to handle operator compositions that change index, or how to avoid symbolic explosion when expanding second-order source terms), give it detailed treatment.

#### M2 Quality Gate
Before proceeding to M3, verify:
- [ ] Every technique file contains code that was actually run (not hypothetical)
- [ ] You found and documented at least 2 gotchas/edge cases per technique (things that surprised you or tripped you up)
- [ ] You successfully loaded and called at least one function from a BHPT package via wolframscript
- [ ] You have a working continued fraction or Leaver-style recurrence implementation that produces a reasonable result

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
