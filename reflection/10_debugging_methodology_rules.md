# Debugging Methodology Rules

Extracted from analyzing the failure patterns in agent transcript `7f46b30e`.
These rules must be embedded into every plan's execution guidelines.

---

## Rule 1: Controlled Experiment Before Shotgun Debugging

**When a computation produces wrong results:**
1. Identify what WORKS (e.g., Schwarzschild at wp=200 produces correct |ξ| = 0.137)
2. Identify what FAILS (e.g., Kerr at wp=50 produces |ξ| = 0.00004)
3. Design ONE experiment that changes exactly ONE variable:
   - "Run the working Schwarzschild pipeline but with ω truncated to 15 digits"
   - "Run the Kerr pipeline but at a=0 (should reduce to Schwarzschild)"
4. Only after the controlled experiment identifies the variable, proceed to fix

**Violation example from transcript**: The agent wrote 48 diagnostic scripts testing different hypotheses (contour geometry, potential signs, boundary conditions, Leaver prefactor, sigma convention) before realizing the root cause was QNM precision. A single controlled experiment would have identified this in 5 minutes.

---

## Rule 2: Component-Level Reference Testing Before Integration

**Before using any numerical function in a pipeline:**
1. Test it against an independent reference at a SINGLE point
2. The reference can be: BHPT package output, symbolic computation, paper tabulated value, or known analytical limit
3. If no reference exists, create one by implementing the same function via a completely different method
4. The test must check NUMERICAL ACCURACY, not just type correctness

**Format:**
```mathematica
(* GOOD: Tests numerical accuracy *)
VerificationTest[
  LeaverCoefficients[-2, omega, 2, 0, lambda, 50],
  bhptLeaverCoeffs,
  SameTest -> (Max[Abs[#1 - #2]] < 1e-12 &)
]

(* BAD: Only tests type *)
VerificationTest[NumericQ[LeaverCoefficients[-2, omega, 2, 0, lambda, 50]], True]
```

**Violation example**: The agent built 5 packages with 185 tests, all passing, but no test checked numerical accuracy against BHPT. When the pipeline produced wrong results, it was impossible to tell which component was broken.

---

## Rule 3: Measure Precision, Never Assume It

**At every intermediate stage, print `Precision[]`:**
```mathematica
Print["omega precision: ", Precision[omega]];
Print["Leaver a_50 precision: ", Precision[aCoeffs[[50]]]];
Print["R(r_complex) precision: ", Precision[R]];
Print["Q(r) precision: ", Precision[Q]];
```

**If Precision drops below the expected minimum, STOP and fix THAT stage before proceeding.**

**Cargo cult detection**: If you write `SetPrecision[x, 200]` where `x` is a machine-precision number, you have a bug. `SetPrecision` inflates digit count without creating actual precision. The correct approach:
- Start with exact or high-precision input: `Rationalize[x, 0]` or external high-precision value
- Propagate through all arithmetic at `WorkingPrecision -> wp`
- Never mix machine-precision and high-precision in the same pipeline

---

## Rule 4: Kill Zombie Processes Before Every Computation

**Before running any `wolframscript` command:**
```bash
pkill -f WolframKernel 2>/dev/null; sleep 2
```

The Wolfram Engine license allows one kernel at a time. Zombie kernels from crashed or abandoned computations will cause license errors or silent failures. The agent lost ~30 turns to zombie process management.

---

## Rule 5: Read Reference Code Before Building From Scratch

**Mandatory first step of any implementation plan:**
1. Load and run the paper authors' notebook/code
2. Load and test any available reference package (e.g., BHPT)
3. Extract: algorithm choice, precision parameters, expected output values
4. Document findings before writing any code

**Violation example**: The `refs/` directory contained:
- `formalism.nb` — paper authors' Mathematica notebook (never opened)
- `Teukolsky/Kernel/TeukolskyRadial.m` — BHPT MST method (never integrated)
These would have revealed the authors' precision strategy and likely prevented the entire precision crisis.

---

## Rule 6: Never Create Standalone Workaround Scripts

**When the package-level solver doesn't work:**
1. Fix the PACKAGE, not create a standalone diagnostic that happens to work
2. If a standalone diagnostic works but the package doesn't, the difference IS the bug — diff them

**Violation example**: `diagnostic_hp200.wl` successfully produced |ξ| = 0.1371, but the `SecondOrderSolver.wl` package never worked for Schwarzschild. The agent declared Plan 6 "complete" based on the standalone script, leaving a broken package. All downstream plans inherited the broken package.

---

## Rule 7: Rollback on Infrastructure Bugs

**If debugging reveals a bug in a component from an earlier plan:**
1. STOP current plan work
2. Commit and tag current progress: `git tag plan6-paused-infra-bug`
3. Go back to the plan that owns the buggy component
4. Fix and re-test the component in isolation
5. Run the full test suite
6. Resume the paused plan

**Violation example**: Plan 6 discovered that StableDdagArray had a sign bug (a Plan 5 component). Instead of rolling back, the agent created 30+ diagnostic scripts in Plan 6's context, interleaving infrastructure fixes with solver debugging.

---

## Rule 8: Bound Debugging Time

**If a single bug takes more than 10 turns to identify:**
1. STOP and re-read the error message/output from scratch
2. Write down exactly what the expected output should be vs what you got
3. Create a MINIMAL reproduction (< 20 lines)
4. Test each sub-expression in the minimal reproduction
5. The bug is in the first sub-expression that gives unexpected output

**Never**: create another diagnostic script that tests a slightly different hypothesis. After 3 hypotheses that don't pan out, the approach is wrong — fall back to the minimal reproduction strategy.

---

## Rule 9: Log Expected vs Actual at Every Level

**Every computation should print a comparison:**
```mathematica
Print["R(5): computed=", result, " expected~", 0.018, " ratio=", result/0.018];
Print["Q(5): computed=", Q, " expected~", 1.2e-4, " ratio=", Q/1.2e-4];
Print["|xi|: computed=", Abs[xi], " expected=", 0.137, " error=", Abs[Abs[xi]-0.137]/0.137*100, "%"];
```

If no expected value is known, state that explicitly:
```mathematica
Print["D†₂⁶R(5): computed=", result, " expected=UNKNOWN (first computation, no reference)"];
```

This makes it immediately obvious where the first deviation occurs.

---

## Rule 10: Never Declare Success Without Quantitative Validation

**A milestone is COMPLETE only when:**
1. Every numerical output has been compared against an independent reference
2. Relative error is < stated tolerance
3. Precision[output] ≥ stated minimum
4. The comparison is documented (not just "it works")

**A milestone is INCOMPLETE if:**
- "It runs without errors" — not a validation
- "The output looks reasonable" — not a validation
- "The trend matches the paper" — not a quantitative validation
- "10/10 tests pass" where tests only check `NumericQ` — not a validation
