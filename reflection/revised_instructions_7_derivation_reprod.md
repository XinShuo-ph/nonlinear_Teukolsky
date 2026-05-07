# Plan 7 REVISED: Analytical Derivation Reproduction

## Changes from Original

**Minor revisions.** The original Plan 7 was well-executed. Changes:

- M4 T4.3 now requires INDEPENDENT Schwarzschild reproduction (not just comparison with solver output that was already validated in Plan 6)
- M4 T4.4 now requires Kerr contour with HP QNM at a single spin point — not just "qualitative trend"
- New M4 T4.5: Precision-dependent verification

---

## All milestones same as original, with these specific modifications:

### M4 T4.3 (REVISED): Reproduce Schwarzschild Excitation Factors
- **NEW requirement:** Write a STANDALONE script (not using SecondOrderSolver.wl) that:
  1. Loads the HP QNM frequency from `qnm_hp_value.m`
  2. Computes Leaver coefficients via forward recurrence at wp=200
  3. Evaluates R^(1) along the complex contour via NDSolve
  4. Computes D†₂ⁿR and Q(r) at contour points
  5. Solves the second-order ODE
  6. Extracts E and ξ
- This standalone script serves as the REFERENCE IMPLEMENTATION
- It must produce |ξ_{44}| = 0.137 ± 1%
- **Deliverable:** `derivations/paper1_sec5_contour.wl` (the gold standard script)

### M4 T4.4 (REVISED): Reproduce Kerr Excitation Factor at ONE Spin Value
- Using HP QNM from Plan 3 M0, compute |ξ_{44}| at a=0.5
- Use the same standalone approach as T4.3 (not SecondOrderSolver.wl)
- Compare with Paper II fit: evalPoly[pp44amp, 0.5] ≈ 0.130
- **Test:** Relative error < 20%
- **If this fails:** Document the failure mode. This is a definitive test of whether the full pipeline works for Kerr.

### M4 T4.5 (NEW): Verify Precision Theory
- Run the T4.3 standalone script with the Schwarzschild HP ω truncated to 30 digits
- Record |ξ_{44}|
- Compare with the full-precision result
- **Expected:** 30-digit ω gives |ξ| within ~30% of the true value (marginal but nonzero)
- This validates the precision budget from Plan 2

---

## M7 T7.1 (REVISED): Create Validation Report
Add to the validation report:
- **Precision requirements section:** minimum ω digits for X% accuracy, confirmed by experiment
- **Kerr status section:** explicitly state whether independent Kerr computation succeeded or not
- **Do not claim "all results reproduced" unless independent Kerr computation agrees with Paper II fits**

---

## Debugging Rules (Mandatory)

See `reflection/10_debugging_methodology_rules.md`. Key rules for Plan 7:

- **Rule 6 (No Standalone Workarounds)**: T4.3 explicitly asks for a standalone script, but this is the REFERENCE IMPLEMENTATION (gold standard), not a workaround. The standalone script must be well-documented and its results must match the package-level solver. If they don't match, the discrepancy is a bug that must be filed and fixed.
- **Rule 9 (Log Expected vs Actual)**: Every derivation verification must print the computed quantity, the expected (paper) value, and the relative error. Example: `|ξ| = 0.1371, paper = 0.137, error = 0.07%`.
- **Rule 10 (Quantitative Validation)**: "All 20 tests pass" means nothing if the tests check only `NumericQ`. State the quantitative accuracy of each reproduced result.
- **Rule 1 (Controlled Experiment)**: T4.5 IS a controlled experiment. Its outcome determines the entire Kerr strategy. Do not skip it or hand-wave the result.
