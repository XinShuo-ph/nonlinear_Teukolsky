# Revised Instructions: Overview of Changes

## Summary of Why the Original Plans Failed

The original 8-plan execution failed to produce independent Kerr numerical results because:
1. No plan addressed the high-precision Kerr QNM bottleneck
2. Plan 8 declared success based on fitting formula re-evaluation
3. Reference implementations (BHPT Teukolsky MST, paper authors' notebook) were never leveraged
4. All testing was Schwarzschild-focused with no quantitative Kerr validation
5. No precision budget analysis was ever performed

## How the Revised Plans Fix This

### Structural Changes

| Plan | Original Focus | Revised Focus |
|------|---------------|---------------|
| 2 | Design with Schwarzschild prototypes | **Read reference code FIRST.** Precision budget analysis. Prototype HP Kerr QNM. |
| 3 | Infrastructure development | **HP QNM solver is M0** (first milestone, gates everything). Backward Leaver. Precision-aware APIs. |
| 4 | Hertz potential | Minor: add precision tracking for Kerr |
| 5 | Source term | **Test Q(r) at complex r.** Compute Kerr angular coupling (not hardcode). Precision study. |
| 6 | Solver integration | **Precision control experiment FIRST.** Quantitative Kerr validation (not "runs without errors"). |
| 7 | Derivation reproduction | Independent Kerr contour at one spin. Precision verification. |
| 8 | Numerical reproduction | **Independent Kerr computation** (not fitting formula). Honest reporting. |

### New Milestones Not in Original Plans

| New Milestone | Plan | Purpose |
|--------------|------|---------|
| M0: Read Reference Code | Plan 2 | Understand how the paper authors and BHPT actually do Kerr |
| M0: HP Kerr QNM Solver | Plan 3 | **THE critical building block** — without this, nothing works for Kerr |
| M0: Precision Control Experiment | Plan 6 | Prove the precision theory: truncated Schwarzschild QNM reproduces the Kerr failure mode |
| T3.5: Q(r) at Complex r | Plan 5 | Test the actual use case (contour points), not just real r |
| M5: Source Precision Study | Plan 5 | Quantify precision loss through the D†₂ⁿR chain |

### Removed/Changed Anti-Patterns

| Pattern | Original | Revised |
|---------|----------|---------|
| "Schwarzschild first, Kerr later" | Applied everywhere | **Hard problem first**: Plan 2 must confront Kerr precision |
| "Runs without errors" = success | Implicit Kerr pass criterion | **Quantitative match** to Paper II required (< 20% error) |
| SetPrecision cargo cult | Not addressed | **Explicitly banned**: track Precision[] throughout pipeline |
| Fitting formula = reproduction | Allowed in Plan 8 | **Explicitly distinguished**: independent computation vs formula evaluation |

### New Task Execution Rules

1. **Measure precision, don't assume it.** Every intermediate result should have Precision[] checked.
2. **Confront the hardest problem early.** HP Kerr QNM must be solved in Plan 3, not deferred.
3. **Test what fails, not just what works.** Explicitly test that MP ω fails (negative tests).
4. **Kerr tests must be quantitative.** "Runs without errors" is not a test.
5. **Never declare success without independent computation.** Fitting formula re-evaluation ≠ reproduction.
6. **Read reference code before building.** The paper authors' notebook and BHPT MST package should be studied first.

## Execution Order with the Critical Path Highlighted

```
Plan 1 (Wolfram Setup) — no change
    ↓
Plan 2 (REVISED: Design + Precision Analysis)
    ├── M0: READ REFERENCE CODE ← NEW, do this FIRST
    ├── M1: QNM + PRECISION GAP ANALYSIS ← critical
    ├── M3: D†₂ⁿR precision measurement
    ├── M4: PRECISION BUDGET ← critical
    └── M5: API Design with Precision Strategy
    ↓
Plan 3 (REVISED: Infrastructure + HP QNM)
    ├── M0: HP KERR QNM SOLVER ← THE critical milestone
    │   └── If this fails: STOP and redesign
    ├── M1-M4: Same packages, now precision-aware
    └── M6: Quantitative Kerr end-to-end test
    ↓
Plans 4-5 (Minor revisions: precision tracking, complex-r testing)
    ↓
Plan 6 (REVISED: Solver + Precision Control)
    ├── M0: PRECISION CONTROL EXPERIMENT ← prove the theory
    ├── M2: Schwarzschild validation (same)
    └── M3: QUANTITATIVE Kerr validation ← the real test
    ↓
Plan 7 (Minor revisions: independent Kerr at one spin)
    ↓
Plan 8 (MAJOR REVISION: Independent Kerr Computation)
    ├── M1: Schwarzschild Table I (same)
    ├── M2: INDEPENDENT Kerr at a=0.3, 0.5, 0.7 ← not fitting formulas
    ├── M3: Multi-channel for Kerr
    └── M6: Honest reporting
```

The critical path runs through Plan 2 M0 → Plan 3 M0 → Plan 6 M0 → Plan 6 M3 → Plan 8 M2. If any of these fail, everything downstream needs revision.

---

## Debugging Methodology (Added from Transcript Analysis)

Based on analysis of agent transcript `7f46b30e` (document `09_debugging_transcript_analysis.md`), the following debugging rules are now embedded in ALL plans:

### The Core Problem: 378 Turns on Debugging (50% of Conversation)

The original agent spent 378 of 757 turns debugging Plans 5-6. The root causes were:
1. **Shotgun debugging**: 48+ diagnostic scripts testing different hypotheses without isolation
2. **No component reference tests**: 386 tests passed but none checked numerical accuracy against BHPT
3. **No controlled experiments**: the single most powerful diagnostic (truncated-precision Schwarzschild) was never tried
4. **Standalone workarounds**: `diagnostic_hp200.wl` worked but the package remained broken
5. **No rollbacks**: infrastructure bugs discovered in Plan 6 were patched in Plan 6 instead of rolling back to Plan 3/5

### New Mandatory Rules (See `10_debugging_methodology_rules.md`)

| Rule | Summary | Impact |
|------|---------|--------|
| Rule 1 | Controlled experiment before shotgun debugging | Would have saved ~200 turns |
| Rule 2 | Component-level reference testing | Would have caught Leaver/StableDdagArray bugs immediately |
| Rule 3 | Measure Precision[], never assume it | Would have identified the QNM gap in Plan 3, not Plan 6 |
| Rule 4 | Kill zombie Wolfram processes | Would have saved ~30 turns |
| Rule 5 | Read reference code before building | Would have revealed authors' precision strategy |
| Rule 6 | No standalone workarounds — fix the package | Would have prevented broken `SecondOrderSolver.wl` |
| Rule 7 | Rollback on infrastructure bugs | Would have kept infrastructure clean |
| Rule 8 | Bound debugging time (10 turns max) | Would have forced efficient root-cause analysis |
| Rule 9 | Log expected vs actual at every level | Would have made deviations immediately visible |
| Rule 10 | Quantitative validation for every result | Would have prevented false "PASS" declarations |

### Specific Anti-Patterns from the Debugging Transcript

| Anti-Pattern | Where It Occurred | Prevention |
|-------------|-------------------|-----------|
| Sigma convention mix-up | Plan 8, Kerr prefactor | Document all conventions in one place |
| Forward Leaver for Kerr | Plan 8, Leaver divergence | Always use backward Leaver for Kerr |
| SetPrecision cargo cult | Plans 5-8, throughout | Track Precision[], never inflate |
| Hardcoded Schwarzschild angular coupling | Plan 8, Kerr runs | Compute coupling at each spin |
| Package not matching standalone | Plan 6, SecondOrderSolver.wl | Diff them; fix the package |
| 48 diagnostic scripts | Plans 5-6 | Max 3 hypotheses, then controlled experiment |
