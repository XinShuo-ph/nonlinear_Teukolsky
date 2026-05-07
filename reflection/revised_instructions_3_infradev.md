# Plan 3 REVISED: Infrastructure Development

## Changes from Original

**Added:**
- M0 (NEW): High-Precision QNM Solver — the FIRST milestone, not an afterthought
- M2 now requires backward Leaver + precision-aware Leaver evaluation
- M5 now requires a precision-propagation test
- All Kerr tests now require QUANTITATIVE accuracy checks (not just "runs without crashing")

**Changed:**
- KerrQNM.wl must support a WorkingPrecision option
- TeukolskyRadial.wl must support both forward and backward Leaver
- Every package function must document its precision behavior

---

## Goal
Implement the full computational infrastructure. **The first and most critical milestone is a high-precision Kerr QNM solver** — without this, the rest of the infrastructure cannot produce correct Kerr results.

---

## Milestones

### M0 (NEW): High-Precision Kerr QNM Solver

**Goal:** Implement a function that returns Kerr QNM frequencies to at least 50 digits of precision.

**Rationale:** The precision analysis from Plan 2 shows that the contour method needs ≥30-50 digit QNM frequencies. The existing BHPT wrapper provides only ~15 digits. This is the critical bottleneck.

#### T0.1: Implement High-Precision Schwarzschild QNM
- Extend `TeukolskyEquation.wl` or create `HighPrecQNM.wl`:
  - `SchwarzQNMHP[s, l, n, wp]` → ω at `wp` digits
  - Use Leaver continued fraction with `WorkingPrecision -> wp`
  - Seed: existing `LeaverQNM` machine-precision result
  - Newton-Raphson: solve CF(ω)=0 with n-th inversion at high precision
- **Test:**
  - Compare with `tests/qnm_hp_value.m` (254 digits) for s=2, l=2, n=0
  - Agreement to 50+ digits
  - Timing: should take < 30 seconds at wp=100

#### T0.2: Implement High-Precision Kerr QNM
- `KerrQNMHP[s, l, m, a, n, wp]` → {ω, A_lm} at `wp` digits
- Method: Adiabatic continuation from HP Schwarzschild
  - Step from a=0 to target a in small increments (Δa ≤ 0.02)
  - At each step: solve coupled {CF_radial, CF_angular} = {0, 0} via Newton at wp
  - Use modified Lentz algorithm for continued fraction evaluation
  - All arithmetic at WorkingPrecision -> wp
- Alternative: If BHPT Teukolsky MST can provide ω at high precision, wrap that instead
- **Test:**
  - a=0.5: ω should agree with BHPT machine-precision to 15 digits (the MP limit)
  - a=0.5: ω should have Precision[] ≥ 50
  - a=0.7, 0.9: same checks
  - Verify: Leaver forward recurrence with this HP ω converges at n=200

#### T0.3: Integration with KerrQNM.wl
- Add `WorkingPrecision` option to `KerrQNMData`:
  - Default (no option): return machine precision (backward compatible)
  - `WorkingPrecision -> 100`: use `KerrQNMHP` internally
- **Test:**
  - `KerrQNMData[2,2,2,0.5,0]` returns MP result (backward compatible)
  - `KerrQNMData[2,2,2,0.5,0, "WorkingPrecision"->100]` returns HP result
  - HP result agrees with MP result to 15 digits

#### M0 Quality Gate
- [ ] Schwarzschild QNM to 50+ digits matches known value
- [ ] Kerr QNM (a=0.5) to 50+ digits, verified forward Leaver converges
- [ ] Kerr QNM (a=0.7, 0.9) computed, precision documented
- [ ] Integrated with KerrQNM.wl via WorkingPrecision option
- [ ] **If this milestone fails: STOP. Redesign the entire solver strategy before proceeding.**

---

### M1: (Updated) Kerr QNM Solver Package

Now a lighter milestone since the HP solver is in M0. Focus: ensure the wrapper is clean and backward-compatible.

Same tasks as original T1.1-T1.3, but with WorkingPrecision support.

---

### M2: Radial Teukolsky Solution Evaluation (REVISED)

#### T2.1: Implement BOTH Forward and Backward Leaver
- `LeaverCoefficients[..., Method -> "Forward"]` (default for HP ω)
- `LeaverCoefficients[..., Method -> "Backward"]` (stable for MP ω)
- `LeaverCoefficients[..., WorkingPrecision -> wp]`
- **Test:**
  - Forward at wp=100 with HP ω: converges
  - Forward at wp=100 with MP ω: DIVERGES (explicitly test this!)
  - Backward at MP: converges, agrees with forward-HP to 15 digits
  - **This test is critical: it demonstrates the precision requirement**

#### T2.2: Implement Precision-Aware Leaver Series Evaluation
- `LeaverSeriesComplex[..., WorkingPrecision -> wp]`
- Before evaluation: check `Precision[omega] >= wp`; warn if not
- Log: `Print["Effective precision: ", Precision[sumResult], " digits"]`
- **Test:**
  - Evaluate at r=3 with HP ω: check `Precision[R] > 50`
  - Evaluate at r=3-5i (complex): check convergence and precision
  - Evaluate at r=3 with MP ω: check `Precision[R] ≈ 15` (expected)

#### T2.3-T2.4: Same as original (D†₂ⁿR, high-precision radial)

---

### M3-M5: Same structure as original

### M6: Full Test Suite and Integration (REVISED)

#### T6.2 (REVISED): End-to-End Schwarzschild Test
Same as original.

#### T6.3 (REVISED): End-to-End Kerr **Quantitative** Test
- Run full pipeline at a=0.5 with HP QNM (from M0)
- Compute |ξ_{44}|
- Compare with Paper II fit value (~0.130)
- **Test:** Relative error < 20% (not just "finite and physically reasonable")
- If error > 20%: diagnose which stage loses precision

#### T6.4 (NEW): Precision Propagation Test
- For the a=0.5 pipeline, print `Precision[]` at each stage:
  1. QNM ω: should be wp digits
  2. Leaver coefficients sum: should be ~wp digits
  3. R(r) at r=3-5i: measure
  4. D†₂⁶R at r=3-5i: measure
  5. Q(r) at r=3-5i: measure
  6. NDSolve solution at matching point: measure
  7. E (excitation amplitude): measure
- **Test:** Precision never drops below 10 digits at any stage (for wp=100 pipeline)

---

## Task Execution Rules

1-7: Same as original.
8. (NEW) **Test what fails, not just what works.** Explicitly test that MP ω + forward Leaver diverges. This proves the HP QNM is necessary, not optional.
9. (NEW) **Kerr tests must be quantitative.** "Runs without errors" is not a passing test. Compare against known values.
10. (NEW) **Every function must have a reference accuracy test.** Before a function enters a package, it must be tested against an independent reference (BHPT output, symbolic computation, or analytical limit) with explicit error tolerance. `NumericQ[result]` alone is never acceptable.
11. (NEW) **Kill zombies.** Run `pkill -f WolframKernel 2>/dev/null; sleep 2` before every computation. The license limit is real.

## Debugging Rules (Mandatory)

See `reflection/10_debugging_methodology_rules.md`. Key rules for Plan 3:

- **Rule 1 (Controlled Experiment)**: If a function gives wrong output, change ONE input at a time. Example: if `LeaverCoefficients` diverges for Kerr, first test it with Schwarzschild parameters to isolate whether the bug is in the Kerr-specific or general code.
- **Rule 2 (Component Reference Testing)**: Test `LeaverCoefficients` against BHPT's recurrence output. Test `StableDdagArray` against symbolic D†₂ⁿR. Test `KerrQNMHP` against the 254-digit known value. These three tests alone would have prevented ~150 turns of debugging in the original execution.
- **Rule 6 (No Standalone Workarounds)**: If the package function doesn't work, fix the package. Do NOT create a standalone script that happens to work and move on.
- **Rule 7 (Rollback)**: If testing in M6 reveals a bug in M0's QNM solver, STOP M6, fix M0, re-run M0's tests, then resume M6.
- **Rule 8 (Bound Debugging Time)**: If a bug takes >10 turns: stop, create minimal reproduction (<20 lines), test each sub-expression. The bug is in the first sub-expression that gives unexpected output.
