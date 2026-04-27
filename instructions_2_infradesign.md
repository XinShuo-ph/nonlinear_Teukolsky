# Plan 2: Infrastructure Design for Second-Order Teukolsky Reproduction

## Goal
Investigate the computational requirements of the three papers in detail, prototype key algorithmic ingredients, and design the package architecture for the full second-order Teukolsky equation pipeline. This plan bridges the "infra of infra" (Plan 1) and the actual infrastructure development (Plan 3).

**This is a DESIGN plan.** The output is: (a) working prototypes of key computational ingredients, (b) a concrete API design document, and (c) updated knowledge files capturing design decisions. Real implementation happens in Plan 3.

---

## Execution Mode

**CONTINUOUS EXECUTION:** Do NOT pause between tasks or milestones to ask for confirmation. Complete all tasks sequentially. When a milestone completes, immediately proceed to the next.

**PROTOTYPE-DRIVEN DESIGN:** Every design decision must be backed by a working `wolframscript` prototype. "Design by writing code" — not by speculation.

---

## Prerequisites

- Plan 1 completed: all packages in `packages/` pass tests (`bash scripts/run_test.sh`)
- Papers unzipped in `papers/` directory
- Knowledge files in `knowledge/physics/` and `knowledge/wolfram/`

### On Session Start
1. Read `nonlinear_Teukolsky/STATE.md`
2. Run `bash scripts/run_test.sh` to verify baseline
3. Resume from first incomplete task

### On Session End
1. Update `STATE.md` with current milestone, task, status, blockers
2. Commit working code

---

## Anti-Patterns (from Plan 1 lessons)

### AP1: Designing Without Prototyping
**BAD:** "The Kerr QNM solver should use coupled angular-radial iteration."
**GOOD:** Write a 50-line `wolframscript` that attempts the coupled iteration on a simple case. See what breaks. Document the result. THEN design the API.

### AP2: Over-Designing
**BAD:** A 200-line API specification with every possible option and edge case.
**GOOD:** Minimal API that handles the concrete cases in Papers I-III. Extend later.

### AP3: Ignoring BHPT Reference
**BAD:** Implementing everything from scratch.
**GOOD:** Load BHPT packages, test their capabilities, decide what to wrap vs reimplement.

---

## File Structure Additions

```
nonlinear_Teukolsky/
├── prototypes/              # Working prototypes from this plan
│   ├── kerr_qnm_proto.wl
│   ├── angular_projection_proto.wl
│   ├── leaver_radial_proto.wl
│   ├── complex_contour_proto.wl
│   └── source_term_proto.wl
├── design/
│   └── api_design.md        # Concrete API specification
└── knowledge/
    └── physics/
        └── computational_strategy.md  # NEW: how to compute things, not just what they are
```

---

## Milestones

### M1: Kerr QNM and Radial Function Evaluation

**Goal:** Prototype the Kerr QNM frequency finding and radial Teukolsky solution evaluation that the current infrastructure lacks (it only handles Schwarzschild).

#### T1.1: Evaluate BHPT QuasiNormalModes for Kerr
- Load `refs/QuasiNormalModes/` package via `wolframscript`
- Compute QNM frequencies for s=-2, l=2, m=2 at a=0, 0.3, 0.5, 0.7, 0.9, 0.99
- Compute for s=+2 as well (needed for Hertz potential)
- Tabulate results, document precision and timing
- **Verify:** Compare a=0 result with our `LeaverQNM` — must match to 10^-10
- **Deliverable:** Working script `prototypes/kerr_qnm_proto.wl` with timing benchmarks

#### T1.2: Evaluate BHPT Teukolsky Package for Radial Functions
- Load `refs/Teukolsky/` package
- Compute TeukolskyRadial solutions for Schwarzschild and Kerr
- Understand the MST (Mano-Suzuki-Takasugi) method output: what does it return?
- Test: evaluate radial solution R(r) at multiple r values, check boundary behavior
- Compare with Leaver series sum at r=5, 10, 50 for Schwarzschild
- **Deliverable:** Understanding of BHPT radial function API; documented in `prototypes/kerr_qnm_proto.wl`

#### T1.3: Prototype Leaver Series Evaluation for Kerr
- Extend the Leaver series sum from Schwarzschild to Kerr (using Paper I's full coefficients from `knowledge/physics/teukolsky_equation.md`)
- For s=+2 (Hertz potential spin): compute R_{+2}(r) using a QNM ω from T1.1
- Evaluate at r = 3, 5, 10, 50 and check convergence of the series
- Compare with BHPT Teukolsky package output from T1.2
- **Deliverable:** Working Leaver series evaluator in `prototypes/leaver_radial_proto.wl`

#### T1.4: Design Decision — QNM and Radial Function Strategy
Based on T1.1-T1.3, decide:
- Do we wrap BHPT or reimplement? (Consider: precision control, speed, flexibility)
- For the Hertz potential R_{+2}(r): Leaver series or MST or BHPT?
- How many Leaver coefficients are needed for convergence at various r?
- **Deliverable:** Decision documented in `design/api_design.md` (QNM section)

#### M1 Quality Gate
- [ ] Kerr QNM frequencies computed for at least 5 spin values
- [ ] Radial function R(r) evaluated numerically at multiple r for Kerr
- [ ] Decision documented with supporting prototype code

---

### M2: Angular Function and Mode Coupling Prototyping

**Goal:** Prototype the angular ingredients: spin-weighted spheroidal harmonics, angular projections, and mode coupling integrals.

#### T2.1: Evaluate BHPT SpinWeightedSpheroidalHarmonics for Kerr
- Load `refs/SpinWeightedSpheroidalHarmonics/` package
- Compute _{-2}S_{lm}(θ) for l=2,3,4 at various θ values, with aω from T1.1
- Compute eigenvalues λ(s,l,m,aω) for several Kerr cases
- Compare aω→0 limit with our `SWSHYlmTheta`
- Time the evaluations
- **Deliverable:** Working script `prototypes/angular_projection_proto.wl`

#### T2.2: Prototype Angular Projection Integrals
- The key integral: ∫₀^π f(θ) × _{-2}S_{l_Q}(θ) sinθ dθ
- Where f(θ) involves products of angular harmonics and their L†_n derivatives
- Test with Schwarzschild case (spherical harmonics): compute ∫ [L†₂ _{-2}Y_{22}]² × _{-2}Y_{l_Q,4} sinθ dθ for l_Q = 2, 4, 6
- Compare numerical NIntegrate with analytical Wigner 3j for Schwarzschild
- For Kerr: replace Y with S, use NIntegrate (no analytical closed form)
- **Deliverable:** Working angular projection in `prototypes/angular_projection_proto.wl`

#### T2.3: Prototype Wigner 3j / Clebsch-Gordan Coupling
- In Schwarzschild, angular projections reduce to Wigner 3j symbols
- Implement or use Mathematica's `ClebschGordan` or `ThreeJSymbol`
- Compute coupling coefficients for (l₁=2, m₁=2) × (l₂=2, m₂=2) → l_Q = 2, 4
- Verify selection rules: m_Q = 2m_L, |l₁-l₂| ≤ l_Q ≤ l₁+l₂
- **Deliverable:** Verified coupling coefficients, added to prototype

#### T2.4: Prototype L†_n S Products (Angular Building Blocks)
- Compute L†₂ S and L†₁ L†₂ S numerically for S = _{-2}S_{22}(θ)
- In Schwarzschild: L†₂ S → -ð S = √((l-s)(l+s+1)) _{s+1}Y_{lm}
- Verify the eigenvalue relation: ð _{-2}Y_{22} = √(4·1) _{-1}Y_{22} = 2 _{-1}Y_{22}
- Compute [L†₂ S]² at specific θ values, compare with analytical prediction
- For Kerr: compute L†₂ S numerically using `ChanLnDag` and check at several θ
- **Deliverable:** Working angular building blocks in prototype

#### M2 Quality Gate
- [ ] Spheroidal harmonics evaluated for Kerr with at least 3 spin values
- [ ] At least one angular projection integral computed (Schwarzschild, analytical check)
- [ ] L†₂ S product computed and verified
- [ ] Wigner 3j coupling coefficients verified for at least one channel

---

### M3: D†₂ⁿR Computation and Source Term Prototyping

**Goal:** Prototype the radial ingredients of the source term S₄⁽²⁾: the iterated D†₂ operator applied to the Hertz potential radial function.

#### T3.1: Compute D†₂ⁿR for Schwarzschild (n = 0,...,6)
- Use a test radial function R(r) = Leaver series (or analytical proxy)
- Apply iterDdag2 from HertzPotential.wl iteratively: D†₂R, D†₂²R, ..., D†₂⁶R
- Evaluate at r = 3, 5, 10
- Check: these should be smooth, finite functions outside the horizon
- Verify: D†₂⁶R from package matches manual 6-fold application
- **Deliverable:** Working script `prototypes/source_term_proto.wl`

#### T3.2: Estimate Expression Swell for Source Term
- Paper I's source has ~65 terms across A₁–A₄
- For Schwarzschild (A₃=A₄=0): how many terms survive?
- Construct the Schwarzschild A₁ symbolically using the D†₂ⁿR chain
- Measure: how many terms after Collect? How large is the expression?
- **Deliverable:** Expression size estimates documented

#### T3.3: Prototype Schwarzschild Q(r) for l_L=2, l_Q=4
- This is the primary test case (Paper I Appendix D gives explicit formula)
- Combine A₁ × [L†₂S]² + A₂ × [S·L†₁L†₂S] (only A₁, A₂ survive for Schwarzschild)
- Project onto _{-2}Y_{44}(θ) angular basis
- Compare Q(r) at r = 3, 5, 10 with Paper I Appendix D (if explicit enough)
- **Deliverable:** Working Q(r) computation in prototype

#### T3.4: Prototype Kerr Γ/Γ̄ Expansion
- For Kerr: A₁–A₄ have Γʲ/Γ̄ᵏ prefactors with θ-dependence
- Expand Γʲ/Γ̄ᵏ = (r + ia cosθ)ʲ/(r - ia cosθ)ᵏ as polynomial in cosθ
- For each power of cosθ: separate radial coefficient
- Test: expand 1/Γ̄³ as sum of r-dependent × cosθ^n terms, verify at (r=5, θ=π/3, a=0.7)
- **Deliverable:** Working Γ/Γ̄ expansion utility

#### M3 Quality Gate
- [ ] D†₂⁶R computed successfully for Schwarzschild test case
- [ ] Expression size of A₁ estimated
- [ ] Schwarzschild Q(r) for l_L=2, l_Q=4 computed at multiple r values
- [ ] Γ/Γ̄ expansion verified for Kerr

---

### M4: Complex Contour Solver Prototyping

**Goal:** Prototype the ODE solver for the second-order radial equation on a complex contour, following Paper I Section 5.

#### T4.1: Study Paper I Section 5 (Complex Contour Method)
- Re-read Section 5 carefully, taking notes on:
  - Contour geometry: L (left vertical), B (bottom horizontal), R (right vertical)
  - Branch cut structure of the Leaver solution at r₊
  - Asymptotic boundary conditions on the vertical segments
  - Matching condition at the bottom corner
- **Deliverable:** Notes added to `knowledge/physics/computational_strategy.md`

#### T4.2: Prototype Homogeneous ODE Integration
- Solve the homogeneous s=-2 Teukolsky equation numerically using NDSolve
- Start with Schwarzschild: integrate from r=50 inward to r=3
- Use QNM frequency from our solver; boundary condition: R ~ r^s e^{iωr} as r→∞
- Compare numerical solution with Leaver series at r=5
- **Deliverable:** Working homogeneous radial solver in `prototypes/complex_contour_proto.wl`

#### T4.3: Prototype Simple Sourced ODE (Schwarzschild)
- Add a simple test source S(r) = r^(-4) e^{-r/5} (smooth, compact)
- Solve the inhomogeneous equation via variation of parameters or direct NDSolve
- Extract the particular solution behavior at large r
- **Deliverable:** Working sourced ODE solver prototype

#### T4.4: Design Decision — Solver Strategy
Based on T4.1-T4.3, decide:
- NDSolve on real axis vs complex contour shooting?
- For Schwarzschild: real-axis NDSolve may suffice (QNMs don't blow up as badly)
- For Kerr: complex contour likely necessary
- Precision requirements for NDSolve
- **Deliverable:** Decision documented in `design/api_design.md` (Solver section)

#### M4 Quality Gate
- [ ] Homogeneous Teukolsky equation integrated numerically
- [ ] Numerical solution compared with Leaver series (10^-6 agreement or better)
- [ ] Simple sourced ODE solved successfully
- [ ] Solver strategy documented

---

### M5: API Design Document

**Goal:** Synthesize all prototype findings into a concrete API design for Plans 3-6.

#### T5.1: Design Package Hierarchy
Based on prototypes, design the package dependency tree:
```
KerrGeometry (existing, minor extensions)
  ↓
NewmanPenrose (existing, minor extensions)
  ↓
SpinWeightedHarmonics (existing) → SpheroidalHarmonics (NEW)
  ↓
TeukolskyEquation (existing) → TeukolskyRadial (NEW: full radial solutions)
  ↓
HertzPotential (existing, major extensions)
  ↓
SourceTerm (NEW: S₄⁽²⁾ assembly)
  ↓
ModeCoupling (NEW: angular projections, channel classification)
  ↓
SecondOrderSolver (NEW: Green's function + contour integration)
```
- Decide which existing packages get extended vs new packages created
- Define public API (function names, arguments, return types) for each new/extended package
- **Deliverable:** `design/api_design.md` (Package Hierarchy section)

#### T5.2: Design Data Flow for Full Pipeline
Document the concrete data flow:
1. Input: (l, m, n, a) parent mode parameters
2. → QNM frequency ω, eigenvalue λ
3. → Radial Teukolsky solution R(r), Leaver coefficients {aₙ}
4. → D†₂ⁿR (n=0..6) at grid of r values
5. → First-order Weyl scalars Ψ₂, Ψ₃ from Hertz potential
6. → Source term S₄⁽²⁾ assembly (A₁–A₄)
7. → Angular projection → Q(r)
8. → Radial ODE solve for R⁽²⁾(r)
9. → Asymptotic extraction → excitation factor ξ
- At each step: what functions, what precision, what validation
- **Deliverable:** `design/api_design.md` (Data Flow section)

#### T5.3: Design Testing Strategy
- What cross-checks exist at each step?
- Schwarzschild analytical results (Paper I Appendix D)
- Kerr validation against Paper II numerical results
- BHPT package cross-validation
- **Deliverable:** `design/api_design.md` (Testing Strategy section)

#### T5.4: Update Knowledge Files
- Create `knowledge/physics/computational_strategy.md` summarizing all computational insights from prototyping
- Update `STATE.md` and `WORKFLOW.md` to reflect new design
- **Deliverable:** Updated knowledge files

#### M5 Quality Gate
- [ ] `design/api_design.md` written with Package Hierarchy, Data Flow, Testing Strategy
- [ ] All prototype scripts in `prototypes/` are runnable
- [ ] `knowledge/physics/computational_strategy.md` written
- [ ] At least 3 design decisions explicitly justified by prototype results

---

## Task Execution Rules

1. **One task at a time.** Complete fully before moving on.
2. **Prototype before designing.** Every API choice must be backed by tested code.
3. **Document surprises.** If a computation takes unexpectedly long or fails, document why.
4. **Use BHPT as reference.** Load and test BHPT packages before reimplementing.
5. **Schwarzschild first, then Kerr.** Always validate in the simpler limit before general case.
6. **Measure performance.** Time expensive operations (NIntegrate, NDSolve, series sums).
7. **Keep prototypes runnable.** Each `prototypes/*.wl` script should be executable standalone.
