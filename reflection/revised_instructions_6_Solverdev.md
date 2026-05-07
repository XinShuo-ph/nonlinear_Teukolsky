# Plan 6 REVISED: Second-Order Teukolsky Equation Solver Development

## Changes from Original

**Major revisions:**
- M0 (NEW): Schwarzschild precision control experiment — prove the precision theory before doing Kerr
- M2 now requires convergence in contour depth (not just grid resolution)
- M3 now requires QUANTITATIVE Kerr validation against Paper II, not just "finite and physically reasonable"
- M3 includes a mandatory precision diagnostic at each stage
- All Kerr results must use HP QNM frequencies
- Success criterion changed: Kerr |ξ| must agree with Paper II fit to <20%, not just "qualitatively match trend"

---

## Milestones

### M0 (NEW, CRITICAL): Schwarzschild Precision Control Experiment

**Goal:** Before attempting Kerr, prove that the contour method's sensitivity to QNM precision is exactly what the Plan 2 precision budget predicts. This is a controlled experiment.

#### T0.1: Truncated-Precision Schwarzschild Sweep
Take the 254-digit Schwarzschild QNM (from `qnm_hp_value.m`) and truncate to different precisions:
- wp_eff = 15, 20, 30, 40, 50, 75, 100, 150, 200
- At each precision: run the FULL contour method (yMax=-30, same parameters as the working script)
- Record |ξ_{44}| at each precision level
- **Expected result:**
  - 15 digits: |ξ| = noise (~10^{-4} or smaller)
  - 30 digits: |ξ| ≈ 0.1 (marginally resolved)
  - 50 digits: |ξ| ≈ 0.137 (converging)
  - 100+ digits: |ξ| = 0.1371 (converged)

#### T0.2: Extract Minimum Precision Requirement
From T0.1 data:
- At what ω precision does |ξ| converge to within 5% of the true value?
- At what ω precision does |ξ| converge to within 1%?
- **Deliverable:** "Minimum ω precision for X% accuracy: Y digits"

#### T0.3: Cross-Check with Shallow Contour
Repeat T0.1 with yMax = -8 (the shallow contour that kerr_compute.wl used):
- Does the minimum precision requirement decrease?
- At yMax=-8, does 15-digit ω suffice? (If yes: the Kerr problem is solvable without HP QNM)
- **Expected:** yMax=-8 reduces the minimum by ~4-5 digits but 15 is still insufficient

#### M0 Quality Gate
- [ ] Precision sweep completed: |ξ| vs ω_precision plot generated
- [ ] Minimum precision for 5% accuracy documented
- [ ] Shallow contour tested
- [ ] **If 15-digit ω suffices at shallow contour: HP Kerr QNM is optional (revise downstream)**
- [ ] **If 15-digit ω does NOT suffice: HP Kerr QNM is mandatory (confirm Plan 3 M0 is complete)**

---

### M1: Solver Package Structure (Same as original)

---

### M2: Schwarzschild Validation (REVISED)

#### T2.1-T2.2: Same as original

#### T2.3 (REVISED): Convergence Study — Including Contour Depth
- Vary NLeaver: 50, 100, 200, 300
- Vary nPtsV (vertical grid points): 20, 40, 60
- **NEW:** Vary yMax (contour depth): -10, -20, -30, -50
- At each yMax: verify |ξ| converges
- Document: optimal (yMax, wp) combination for 1% accuracy
- **Deliverable:** Convergence table and recommended parameters

---

### M3: Kerr Validation (MAJOR REVISION)

**Goal:** Compute excitation factors for Kerr black holes with a≠0, achieving QUANTITATIVE agreement with Paper II fitting formulas.

**Prerequisite check:** Before starting M3, verify:
- Plan 3 M0 (HP Kerr QNM) is complete
- HP ω available for a=0.1, 0.3, 0.5, 0.7
- Each HP ω has Precision[] ≥ (minimum from M0 T0.2)

#### T3.1 (REVISED): Kerr a=0.1 with HP QNM
- Load HP ω for a=0.1 (from Plan 3 M0's KerrQNMHP)
- Run full contour method at wp matching the HP precision
- Compare |ξ_{44}| with Paper II fit: evalPoly[pp44amp, 0.1]
- **Test:** Relative error < 20%
- **Print precision diagnostics at each stage**

#### T3.2 (REVISED): Kerr a=0.5 with HP QNM
- Same as T3.1 for a=0.5
- Paper II fit: ~0.130
- **Test:** Relative error < 20%
- If error > 20%: print full precision diagnostic, identify which stage loses precision

#### T3.3 (REVISED): Kerr a=0.7 with HP QNM
- Same as T3.1 for a=0.7
- Paper II fit: ~0.123
- **Test:** Relative error < 20%

#### T3.4 (REVISED): Kerr Angular Coupling Verification
- At a=0.5: compute angular coupling coefficients (cg1-cg4) from scratch using NIntegrate
- Compare with Schwarzschild values — document the difference
- Rerun T3.2 with Kerr-specific coupling (not hardcoded Schwarzschild values)
- **Test:** Kerr coupling produces different |ξ| than Schwarzschild coupling at a=0.5

#### T3.5 (NEW): Precision Diagnostic for All Kerr Runs
For each Kerr run (T3.1-T3.3), print:
```
  QNM ω precision: XX digits
  Leaver sum precision: XX digits
  |R1(xR)| = ... Precision = XX digits
  |Q(r_contour)| = ... Precision = XX digits
  |bcR| = ..., |bcL| = ...
  |mHR| = ..., |mHL| = ..., |mPR| = ..., |mPL| = ...
  |E1| = ..., |E2| = ...
  |ξ| = ...
```
**If |mHR|/|mPR| > 10^10: the precision is insufficient for this contour depth.**
Reduce yMax and retry.

#### M3 Quality Gate (REVISED)
- [ ] |ξ| computed for a=0.1, 0.5, 0.7 with HP QNMs
- [ ] **All three agree with Paper II fit to < 20% relative error**
- [ ] Precision diagnostic printed for all runs, no precision collapse observed
- [ ] Angular coupling computed for Kerr (not hardcoded from Schwarzschild)
- [ ] **If any run fails with >50% error: root-cause documented before proceeding**

---

### M4: Multi-Channel Solver (Same structure as original)

Add to M4 Quality Gate:
- [ ] At least one Kerr multi-channel result (a=0.5) compared with Paper II

---

### M5: Robustness and Documentation (REVISED)

#### T5.2 (REVISED): Comprehensive Test Suite
Add to test suite:
- **Precision regression test:** Run Schwarzschild at 15-digit ω, verify it FAILS (produces |ξ| < 0.01). This is a NEGATIVE test that ensures the precision requirement is real.
- **Kerr quantitative test:** Run a=0.5 with HP ω, verify |ξ - 0.130| / 0.130 < 0.20

---

## Task Execution Rules

1-7: Same as original.
8. (NEW) **Never declare Kerr success without a quantitative comparison.** "Runs without errors" and "finite result" are NOT success criteria for Kerr.
9. (NEW) **Always print precision diagnostics.** Every Kerr contour run must output the precision at each stage.
10. (NEW) **Run the control experiment first.** M0 must be completed and understood before any Kerr attempt.
11. (NEW) **Fix the package, not create standalone scripts.** If the solver works in `diagnostic_hp200.wl` but not in `SecondOrderSolver.wl`, the two files' differences ARE the bug. Diff them, fix the package, delete the standalone.
12. (NEW) **Do NOT revive killed hypotheses.** If you've already tested potential sign, contour direction, and boundary conditions — and none is the root cause — stop testing variations and do a controlled experiment (Rule 1).

## Debugging Rules (Mandatory)

See `reflection/10_debugging_methodology_rules.md`. Key rules for Plan 6:

- **Rule 1 (Controlled Experiment)**: This plan IS a controlled experiment (M0). The truncated-precision Schwarzschild sweep is the single most important diagnostic in the entire project. If it shows that 50-digit ω gives correct |ξ| and 15-digit ω gives noise, the entire Kerr strategy is clear. Do this FIRST, before any other debugging.
- **Rule 6 (No Standalone Workarounds)**: The original execution produced a working `diagnostic_hp200.wl` but a broken `SecondOrderSolver.wl`. This was declared "Plan 6 complete." This must not happen again. If the package doesn't produce |ξ| = 0.137, the package is broken and Plan 6 is not complete.
- **Rule 7 (Rollback)**: If M3 Kerr validation fails because the HP QNM solver (Plan 3 M0) is inadequate, STOP Plan 6 and fix Plan 3. Tag current state: `git tag plan6-paused-qnm-issue`.
- **Rule 8 (Bound Debugging Time)**: The contour solver has many parameters (yMax, xR, wp, NLeaver, nPts). When the result is wrong, do NOT vary all parameters simultaneously. Fix the Schwarzschild case first (M2), then change exactly one parameter to "Kerr" (a=0.1 is the minimal change).
- **Rule 4 (Kill Zombies)**: The contour solver at wp=200 takes minutes. If a computation appears stuck after 10 minutes, check with `ps aux | grep Wolfram` before starting another.
