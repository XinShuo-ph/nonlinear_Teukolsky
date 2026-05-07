# Plan 4 REVISED: Hertz Potential Method Development

## Changes from Original

**Minor revisions only.** The original Plan 4 was one of the better-executed plans because it deals with analytical/symbolic formulas that can be verified independently of precision. Changes:

- M1 T1.3 now uses HP QNM ω when verifying Ψ₄ asymptotics (not MP)
- M3 T3.4 now includes a precision-dependent Bianchi identity check
- M4 adds a precision-tracking requirement for Kerr validation

---

## All milestones same as original, with these specific task modifications:

### M1 T1.3 (REVISED): Verify Ψ₄⁽¹⁾ Recovery
- Same as original, but use HP QNM ω (from Plan 3 M0) for the asymptotic check
- At wp=100: verify [rΨ₄⁽¹⁾]_{r→∞} = (ω⁴/2)×(Σaₙ)² to 10+ digits
- At machine precision: verify same formula to ~10 digits (expected MP limit)
- **Document: the asymptotic check precision depends on QNM precision**

### M3 T3.4 (REVISED): Bianchi Identity with Precision Tracking
- Same as original, but report `Precision[residual]` alongside `Abs[residual]`
- For Kerr a=0.5 at MP: residual should be ~10^{-12} with Precision ~12
- For Kerr a=0.5 at HP: residual should be ~10^{-50} with Precision ~50

### M4 (REVISED): Integration and Validation
- T4.2/T4.3 now require printing Precision[] of each Weyl scalar
- **New test:** At a=0.5, compare Ψ₄ at r=100 using MP ω vs HP ω. The HP result should have more precision digits but the leading digits should agree.

---

## Debugging Rules (Mandatory)

See `reflection/10_debugging_methodology_rules.md`. Key rules for Plan 4:

- **Rule 2 (Component Reference Testing)**: Test `DdagGambarChainR` against explicit symbolic evaluation at one point before using in pipelines.
- **Rule 6 (No Standalone Workarounds)**: If `HertzPotential.wl` produces wrong Ψ₂/Ψ₃, fix the package — do not create a standalone script that computes Ψ₂/Ψ₃ differently.
- **Rule 9 (Log Expected vs Actual)**: When testing CCK reconstruction, print the computed Ψ₄ alongside the expected value from R(r) directly. The ratio should be ~1.
- **Rule 4 (Kill Zombies)**: `pkill -f WolframKernel 2>/dev/null; sleep 2` before every computation.
