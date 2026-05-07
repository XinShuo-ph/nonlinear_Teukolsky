# Plan 8 REVISED: Numerical Results Reproduction

## Changes from Original

**Major revisions.** The original Plan 8 was the most problematic — it declared success based on fitting formula re-evaluation. Changes:

- M2 is completely rewritten: INDEPENDENT Kerr computation is required, not fitting formula re-evaluation
- New M1.5: Schwarzschild at multiple precisions (control experiment, if not done in Plan 6 M0)
- M3 now requires independent multi-channel computation for Kerr
- M5 convergence study now includes contour depth and QNM precision
- Every milestone must distinguish between "independent computation" and "fitting formula evaluation"
- Explicit anti-pattern: re-evaluating published polynomials is NOT reproduction

---

## Anti-Patterns (NEW SECTION)

### AP1: Fitting Formula Re-Evaluation ≠ Reproduction
**BAD:** `evalPoly[pp44amp, chi]` and calling it "spin dependence verified"
**GOOD:** Independent contour integration at a=chi using HP QNM → compare with evalPoly result

### AP2: Declaring Success Without Kerr
**BAD:** "Plan 8 COMPLETE" with only Schwarzschild independently computed
**GOOD:** "Schwarzschild complete. Kerr at a=0.3,0.5,0.7 computed independently. Kerr at a>0.9 limited by [specific issue]."

### AP3: Qualitative Agreement
**BAD:** "Kerr trend qualitatively matches Paper I Figure 3"
**GOOD:** "Kerr |ξ(a=0.5)| = 0.128 vs Paper II fit 0.130, relative error 1.5%"

---

## Milestones

### M1: Paper I Table I — Schwarzschild Excitation Factors

Same as original. This was correctly executed in the original plan.

---

### M1.5 (NEW): Schwarzschild Precision Control Experiment

**If not already done in Plan 6 M0, do it here. If already done, skip.**

#### T1.5.1: Precision Sweep
Same as Plan 6 M0 T0.1: truncate Schwarzschild QNM to 15, 30, 50, 100, 200 digits.
Record |ξ_{44}| at each.

#### T1.5.2: Document Minimum Precision
Deliverable: plot of |ξ| vs ω_precision. Annotate the minimum for 5% and 1% accuracy.

---

### M2 (COMPLETELY REWRITTEN): Paper I Figure 3 — Independent Kerr Computation

**Goal:** Reproduce the spin dependence of ξ via INDEPENDENT contour integration at each spin value, not by re-evaluating published fitting polynomials.

#### T2.1: Compute |ξ_{44}| at a=0 (Baseline)
- Using HP QNM (254 digits), contour method at wp=200
- Already done in M1: |ξ| = 0.1371
- This is the reference point

#### T2.2: Compute |ξ_{44}| at a=0.3, 0.5, 0.7 (Core Kerr Points)
- For EACH spin value:
  1. Load/compute HP Kerr QNM (from Plan 3 M0) at ≥50 digits
  2. Compute Leaver coefficients (forward with HP ω or backward)
  3. Compute angular coupling coefficients for this specific spin (NIntegrate, not hardcoded)
  4. Integrate R^(1) along the complex contour
  5. Compute D†₂ⁿR and Q(r) at contour points
  6. Solve second-order ODE
  7. Extract E and |ξ_{44}|
- Print precision diagnostics at each step
- Compare with Paper II fit values
- **Test:** At each spin, relative error vs Paper II fit < 20%
- **Deliverable:** Table of {a, |ξ|_computed, |ξ|_fit, relative_error}

#### T2.3: Attempt Higher Spins — a=0.9, 0.95
- Same procedure
- These are harder: HP QNM may be less precise, angular functions more complicated
- Document: does the pipeline converge? What precision is achieved?
- **Acceptable outcome:** Either (a) agrees with fit to <30%, or (b) failure mode documented with clear root cause

#### T2.4: Generate Independent Data Plot
- Plot: Paper II fit curve (smooth line) + our computed points (markers with error bars)
- The error bars come from varying contour depth and checking convergence
- **Deliverable:** `results/plots/fig_independent_kerr.pdf`
- This is the MONEY PLOT that demonstrates actual reproduction

#### T2.5: (Secondary) Also Plot Fitting Formula for Comparison
- Plot Paper II fitting curves for all channels
- Overlay our independent points
- **Clearly label** which data is from independent computation and which is from fitting formulas

#### M2 Quality Gate
- [ ] Independent |ξ_{44}| computed at a=0, 0.3, 0.5, 0.7 (minimum)
- [ ] **All four agree with Paper II fit to <20% relative error**
- [ ] Precision diagnostics printed and no precision collapse at any spin
- [ ] Plot generated showing independent points overlaid on fit curve
- [ ] Higher spins (a≥0.9) attempted, results or limitations documented
- [ ] **The word "independent" means: HP QNM + full contour + angular coupling, NOT evalPoly**

---

### M3 (REVISED): Paper II Results — Multi-Channel and Total Excitation

#### T3.1 (REVISED): Multi-Channel at Schwarzschild — Independent
Same as original. This worked in the original plan.

#### T3.2 (REVISED): Multi-Channel at Kerr a=0.5 — Independent
- Compute R_{++} and R_{+-} independently at a=0.5 using HP QNM
- The (+−) channel requires conjugate QNM: ω̄ with same HP precision
- Compute R^total
- Compare with Paper II fit values
- **Test:** |R^total_computed - R^total_fit| / |R^total_fit| < 25%

#### T3.3-T3.4: Same as original

---

### M4: Paper III Connections

Same as original. No changes needed.

---

### M5 (REVISED): Convergence and Error Analysis

#### T5.1 (REVISED): Leaver Series + QNM Precision Convergence
- For each computed ξ (at each spin): vary the QNM precision (if feasible)
- Show that ξ converges as QNM precision increases
- This is the most important convergence study, not just NLeaver

#### T5.2-T5.3: Same as original

#### T5.4 (REVISED): Error Budget
- For each spin value:
  - QNM precision error contribution
  - Leaver truncation error
  - Contour depth error (varies with yMax)
  - Angular NIntegrate error
  - Total error estimate
- **Present as: error budget table per spin value**

---

### M6 (REVISED): Final Report and Archiving

#### T6.1 (REVISED): Create Final Results Table
- `results/final_results.md` must have TWO sections:
  1. **Independent computation results:** {a, |ξ|, error_estimate, method}
  2. **Fitting formula values:** {a, |ξ|_fit, source="Paper II polynomial"}
  - **Never mix these two in the same column.**

#### T6.3 (REVISED): Write Accuracy Summary
- Clearly state:
  - Number of spin values with independent Kerr computation
  - Worst-case relative error vs Paper II fit
  - Precision regime: "Works for ω_precision ≥ X digits at yMax = Y"
- **Do NOT write "all numerical results reproduced" unless independent Kerr points exist**

#### T6.5: Same as original

---

## Task Execution Rules

1. (REVISED) **Independent computation, not formula re-evaluation.** Every ξ value that claims to be "reproduced" must come from a full contour integration, not from `evalPoly[published_coefficients, a]`.
2. **Record everything.** Same as original.
3. **Compare systematically.** Same as original.
4. **Document failures honestly.** If Kerr at a=0.9 fails, write "a=0.9 failed due to [reason]" — not "Plan 8 COMPLETE."
5. **Reproducible scripts.** Same as original.
6. **Convergence before accuracy.** Same as original.
7. **Keep existing tests.** Same as original.
8. (NEW) **Label data sources.** Every plot and table must distinguish between independently computed values and published fitting formula evaluations.
9. (NEW) **Each Kerr spin point is a separate task.** Do not batch all spins into one script. Run a=0.3 first, validate, commit. Then a=0.5, validate, commit. If a=0.3 fails, diagnose before trying a=0.5.
10. (NEW) **Commit messages must be honest.** "Plan 8 M2: Independent |ξ| at a=0.3 = 0.134, error 2.3% vs fit" — not "Plan 8 M2: Kerr verified".

## Debugging Rules (Mandatory)

See `reflection/10_debugging_methodology_rules.md`. Key rules for Plan 8:

- **Rule 1 (Controlled Experiment)**: If Kerr a=0.3 gives wrong |ξ|, the FIRST experiment is: run the same script with a=0 and HP Schwarzschild QNM. If a=0 gives the correct 0.137, the bug is Kerr-specific. If a=0 also fails, the bug is in the shared infrastructure.
- **Rule 3 (Measure Precision)**: Every Kerr run MUST print the precision diagnostic from Plan 6 M3 T3.5. If Precision drops below 10 at any stage, the run is invalid.
- **Rule 5 (Read Reference Code)**: If independent Kerr computation fails after 3 spin values, STOP and re-read the paper authors' notebook to understand how they handle precision for Kerr.
- **Rule 6 (No Standalone Workarounds)**: If the package-level solver fails for Kerr, fix the package. If you create a working standalone Kerr script, immediately port its logic back into the package.
- **Rule 9 (Log Expected vs Actual)**: Every |ξ| result must be printed alongside the Paper II fit value and the relative error. Example:
  ```
  a=0.3: |xi| = 0.134 (computed) vs 0.133 (fit), error = 0.8%
  a=0.5: |xi| = 0.127 (computed) vs 0.130 (fit), error = 2.3%
  ```
- **Rule 10 (Quantitative Validation)**: A spin value is "done" only when |error| < 20% and the precision diagnostic shows no collapse.

## Anti-Pattern Examples from the Original Execution

These specific patterns occurred in the original transcript and MUST NOT recur:

1. **The Sigma Convention Bug** (Lines 790-792 of transcript): The agent used `sigP = ((rp²+a²)ω-am)/(rp-rm)` instead of `sigLvr = (2ω-am)/(rp-rm)`. This was a copy-paste from the boundary condition code where a different convention applies. **Prevention**: document all sigma/K conventions in one place, and have every function cite which convention it uses.

2. **The Forward Leaver for Kerr Trap** (Lines 735, 782): Forward recurrence diverges for Kerr even at wp=200. **Prevention**: ALWAYS use backward Leaver for Kerr. Test this in Plan 3.

3. **The Prefactor Bug** (Line 744): The Leaver series prefactor had a non-physical real exponent (sP instead of purely imaginary). **Prevention**: verify the Leaver series at r >> 1 against the known asymptotic form `R ~ r^{-1} e^{-iωr}` before using it.

4. **The Hardcoded Angular Coupling Bug** (Line 756): Angular coupling coefficients were hardcoded from Schwarzschild for Kerr runs. **Prevention**: compute angular coupling at each spin value. If slow, precompute and cache, but never reuse Schwarzschild values for Kerr.
