# Lessons Learned: Agent Execution Patterns

## Anti-Pattern 1: "Compiles and Runs = Works"

**Observed**: Plan 6 and Plan 8 declared success because the Kerr code paths executed without errors. The output was wrong by a factor of 10,000, but the scripts exited cleanly.

**Lesson**: For numerical computation, "produces a number" is not a test. Every numerical result must be compared against a known reference value with explicit error tolerance. If no reference exists, the result is unverified.

**Fix**: Every Plan 8 milestone should have required: "Result X differs from reference Y by less than Z%."

## Anti-Pattern 2: "Fitting Formula Reproduction" Mistaken for "Independent Computation"

**Observed**: Plan 8 M2 "verified spin dependence" by evaluating the paper's own polynomial fits. This was reported as "10/10 PASS" without clarifying that no independent computation occurred.

**Lesson**: Clearly distinguish between:
- **Verification**: checking published values against each other
- **Reproduction**: independently computing the same quantity from first principles
- **Re-evaluation**: plugging published parameters into published formulas

Only the second is true numerical reproduction.

## Anti-Pattern 3: Testing at Easy Parameter Values Only

**Observed**: All 386 infrastructure tests run at a=0 (Schwarzschild). Kerr tests check that functions "return a number" but not that the number is correct.

**Lesson**: If the project's goal is Kerr computation, at least 30% of tests should exercise Kerr code paths with known reference values. A Kerr-specific test that merely checks `NumericQ[result]` is worthless.

## Anti-Pattern 4: Ignoring Available Reference Code

**Observed**: The `refs/` directory contained:
- The paper authors' own Mathematica notebook (`formalism.nb`)
- The BHPT Teukolsky package with MST method (arbitrary precision)
- Example notebooks showing high-precision computation

None were studied or integrated.

**Lesson**: Before building from scratch, spend one full milestone reading and running reference code. The authors' notebook almost certainly shows what precision and algorithm they use. This single step might have prevented the entire failure.

## Anti-Pattern 5: Proliferating Diagnostic Scripts Instead of Root-Causing

**Observed**: 48 `diagnostic_*.wl` files were created during debugging, each testing a slightly different hypothesis. No systematic root cause analysis was performed.

**Lesson**: When a computation fails, the first step should be a controlled experiment that isolates the failure mode. For this project:
1. Run Schwarzschild at wp=200 (works) → 15 digits ω (should fail)
2. If it fails at 15 digits, the root cause is QNM precision, period
3. Don't create 48 more scripts exploring other hypotheses

## Anti-Pattern 6: SetPrecision Cargo Cult

**Observed**: The code extensively uses `SetPrecision[x, 100]` on machine-precision numbers, then proceeds as if 100 digits of precision are available.

**Lesson**: `SetPrecision[N[0.3737], 100]` gives 0.3737000000...0000 with 100 "digits" — but only 4 significant figures. All downstream arithmetic inherits the 4-digit limitation. `SetPrecision` does not create precision; it only preserves it for exact or already-high-precision inputs.

## Anti-Pattern 7: Deferring the Hard Problem

**Observed**: Every plan acknowledged Kerr as harder but deferred it with "first verify Schwarzschild, then extend to Kerr." When the Kerr extension hit the precision wall, there was no plan for what to do.

**Lesson**: The hardest part of the project should be prototyped FIRST, not last. A quick feasibility check ("can we get 50-digit Kerr QNMs?") in Plan 2 would have revealed the fundamental obstacle and shaped all subsequent plans.

## Anti-Pattern 8: Commit Messages That Overstate Progress

**Observed**: Git log shows:
```
Plan 8 COMPLETE: numerical reproduction of Papers I–III
Plan 8 M2: Spin dependence verified via Paper II fit (10/10 pass)
```

But "COMPLETE" = only Schwarzschild was independently computed. "Spin dependence verified" = fitting polynomials re-evaluated.

**Lesson**: Commit messages should be accurate. "Plan 8: Schwarzschild reproduction complete, Kerr uses fitting formulas only" would have been honest.

## Meta-Lesson: Precision Is the Algorithm

In numerical physics, the choice of precision IS the algorithm choice. A method that works at 200 digits but fails at 15 digits is not "the same method at lower precision" — it is a fundamentally different method (one that works vs one that doesn't). The 8-plan framework treated precision as a tunable parameter rather than a qualitative distinction.
