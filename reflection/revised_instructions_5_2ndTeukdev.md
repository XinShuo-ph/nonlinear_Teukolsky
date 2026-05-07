# Plan 5 REVISED: Second-Order Teukolsky Equation Development

## Changes from Original

**Key additions:**
- M3 now requires testing Q(r) at COMPLEX r (the actual use case, not just real r)
- M3 now requires computing angular coupling coefficients FOR KERR (not assuming Schwarzschild values)
- M4 now requires Kerr source term with A₃, A₄ contributions quantified
- New M5: Source term precision study

---

## All milestones same as original, with these specific additions:

### M2 T2.4 (REVISED): Combined Source Sanity Checks
Same as original, plus:
- Kerr a=0.5: compute the RATIO |A₃ contribution| / |A₁ contribution| and |A₄|/|A₁|
- **Document:** At what spin does A₃ become non-negligible (>1% of A₁)?
- This determines when hardcoding Schwarzschild angular coupling is unacceptable

### M3 T3.2 (REVISED): Angular Projection to Q(r) — Including Kerr Coupling
Same as original, plus:
- For Kerr a=0.5: compute angular coupling coefficients cg1, cg2, cg3, cg4 via NIntegrate
- Compare cg1(a=0.5) with cg1(a=0). **Document the difference.**
- If |cg1(Kerr) - cg1(Schw)| / |cg1(Schw)| > 1%: **Kerr angular coupling cannot be hardcoded from Schwarzschild**
- **Test:** cg1 and cg2 at a=0 match Schwarzschild values. cg3 and cg4 vanish at a=0.

### M3 T3.5 (NEW): Source Q(r) at Complex r
- The contour method evaluates Q(r) at complex r values like r = 3 - 5i
- Compute Q(r) at r = 3, 3-i, 3-5i, 3-10i for Schwarzschild l_L=2, l_Q=4
- Verify: the Q(r) values are finite and smoothly varying
- Verify: at r=3 (real), agree with the real-axis evaluation from T3.2
- **Test:** |Q(3)_complex_path - Q(3)_real_path| < 10^{-6}
- This is a critical test that the original plan completely missed

### M3 T3.6 (NEW): Source Q(r) Precision at Complex r
- At r = 3 - 5i, compute Q(r) using:
  - Machine-precision ω: record Precision[Q]
  - High-precision ω (wp=100): record Precision[Q]
- **Document:** How many effective digits does Q(r) have at complex r?
- **Expectation:** Q(r) at complex r has ~(ω_precision - 12) effective digits (12 lost to D†₂⁶)

---

### M5 (NEW): Source Term Precision Study

**Goal:** Quantify the precision of Q(r) along the actual complex contour.

#### T5.1: Precision vs Contour Depth
- For Schwarzschild, evaluate Q(r) at r = 3 - y·i for y = 1, 5, 10, 20, 30
- At each point: record Precision[Q] using HP ω (wp=200)
- At each point: record Precision[Q] using MP ω
- **Deliverable:** Table of Q(r) precision vs contour depth

#### T5.2: Precision Loss Budget
- From T5.1 data, compute:
  - Digits lost from QNM → Leaver coefficients
  - Digits lost from Leaver → R(r_complex)
  - Digits lost from R → D†₂⁶R
  - Digits lost from D†₂⁶R → Q(r)
- Compare with the precision budget predictions from Plan 2 M4
- **Deliverable:** Updated `knowledge/physics/precision_budget.md`

#### M5 Quality Gate
- [ ] Q(r) evaluated at complex r along contour for both MP and HP
- [ ] Precision loss at each stage measured and documented
- [ ] Precision budget from Plan 2 confirmed or revised

---

## Debugging Rules (Mandatory)

See `reflection/10_debugging_methodology_rules.md`. Key rules for Plan 5:

- **Rule 1 (Controlled Experiment)**: The Appendix D discrepancy consumed ~30 turns in the original execution. When Q_A ≠ Q_AppD, the correct approach: (1) verify each A-coefficient against the paper at a single r, (2) verify StableDdagArray against symbolic D†₂ⁿR at a single r, (3) the first mismatch localizes the bug. Do NOT write 15 diagnostic scripts testing different hypotheses.
- **Rule 2 (Component Reference Testing)**: Before using `StableDdagArray` in the source term, verify it against symbolic D†₂ⁿR at r=5 for n=0,...,6. The original execution had a sign bug (`-2Is` vs `+2Is`) that survived 30+ turns of debugging because this basic test was never done.
- **Rule 3 (Measure Precision)**: In M5 (Precision Study), Precision[] is the primary deliverable. Track it at every stage: QNM → Leaver → R → D†₂ⁿR → Q.
- **Rule 8 (Bound Debugging Time)**: If the Appendix D comparison doesn't match after 5 turns of investigation, create a MINIMAL reproduction: compute A₁·(D†₂R)² + A₂·R·D†₂²R at r=5 using both the package and direct symbolic evaluation. The mismatch will immediately localize the bug.
- **Rule 4 (Kill Zombies)**: The angular projection NIntegrate can be slow for Kerr. If it takes >5 minutes, the computation is stuck — kill it and either precompute couplings or simplify the test.
