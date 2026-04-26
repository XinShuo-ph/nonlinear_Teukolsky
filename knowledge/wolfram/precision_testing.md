# Wolfram Language: Precision Management and Testing

Tested experimentally with `wolframscript`.

---

## Precision Hierarchy

1. **Exact (Infinity):** Rationals, symbolic constants (Pi, Sqrt[2])
2. **Arbitrary precision:** `N[exact, 30]` — tracks precision through operations
3. **Machine precision (~16 digits):** `1.0`, `N[exact]` — fast, no precision tracking

**Rule of thumb for this project:**
- Symbolic derivation → exact
- Numerical checks → `N[..., 20]`
- QNM root finding → `WorkingPrecision -> 30`
- Grid evaluation for source terms → machine precision (unless cancellation)

---

## The SetPrecision Trap

**DANGEROUS:**
```mathematica
x = 0.37367;
xFake = SetPrecision[x, 30];   (* Pads with GARBAGE digits! *)
```

`SetPrecision` extends a machine-precision number by filling in zeros/noise beyond the known digits. The extra digits are meaningless.

**SAFE:**
```mathematica
xExact = 37367/100000;
xGood = N[xExact, 30];   (* All 30 digits are correct *)
```

**Verified:** `SetPrecision[0.37367168441804105, 30]` ends in `...050168568517619860358536243...` — those trailing digits are binary-to-decimal conversion artifacts, not real precision.

---

## Catastrophic Cancellation

When subtracting nearly equal numbers, precision drops:

```
(1 + 10⁻¹⁵) - 1 = 10⁻¹⁵   but only ~15 digits of precision remain
```

**Verified:** Starting with 30-digit precision, the result has precision 14.7 (lost ~15 digits in subtraction).

**Workaround:** Work with higher initial precision when cancellation is expected. For the Teukolsky source term (which involves differences of large quantities), this matters.

---

## FindRoot Precision Requirements

```mathematica
(* Machine precision: start from float *)
FindRoot[f[x], {x, 1.5}]

(* High precision: start from EXACT rational *)
FindRoot[f[x], {x, 3/2}, WorkingPrecision -> 30]
```

**Gotcha:** If you pass `{x, 1.5}` with `WorkingPrecision -> 30`, Mathematica may silently use machine precision for the initial evaluation and lose accuracy. Always use exact rationals as initial guesses for high-precision work.

**Verified:** `FindRoot[x^3-2, {x, 3/2}, WorkingPrecision -> 30]` gives 30 true digits. Same with `{x, 1.5}` gives only MachinePrecision.

---

## BHPT Package Precision

The BHPT `QuasiNormalMode` package returns **machine precision** results:
```
Precision[QuasiNormalMode[-2, 2, 2, 0, 0]] = MachinePrecision
```

This is sufficient for:
- Validation checks (agreement to ~14 digits)
- Initial guesses for higher-precision root finding
- Reference values in VerificationTest

For higher precision QNMs, one would need to modify the BHPT code to use `WorkingPrecision` throughout — or write a custom implementation.

---

## Exact Arithmetic for Kerr Quantities

Mathematica can verify exact identities without numerical evaluation:

```mathematica
DeltaExact[r_, a_] := r^2 - 2r + a^2;
rpExact[a_] := 1 + Sqrt[1 - a^2];
DeltaExact[rpExact[7/10], 7/10] // FullSimplify   (* → 0, exact *)
```

**Strategy:** Keep a, M as exact rationals (a = 7/10, M = 1) when verifying identities. Only convert to machine precision for numerical grid evaluations.

---

## VerificationTest Patterns

### Numerical tolerance
```mathematica
VerificationTest[computed, expected,
  SameTest -> (Abs[#1 - #2] < 10^-10 &),
  TestID -> "description"];
```

### Relative tolerance
```mathematica
VerificationTest[computed, expected,
  SameTest -> (Abs[#1 - #2]/Abs[#2] < 10^-10 &),
  TestID -> "relative-check"];
```

### Exact zero
```mathematica
VerificationTest[FullSimplify[expr], 0,
  TestID -> "exact-vanishing"];
```

### Batch testing
```mathematica
report = TestReport[{test1, test2, ...}];
Print["Passed: ", report["TestsPassedCount"], "/", report["TestsRunCount"]];
```

**Gotcha:** `VerificationTest` with complex numbers — use `Abs` for the distance, not component-wise comparison.

---

## When Precision Matters Most in This Project

1. **QNM frequency determination** — the continued fraction is sensitive to ω
2. **Asymptotic matching** — comparing r → ∞ behavior requires accurate cancellation
3. **Source term evaluation** — products of large/small quantities near the horizon
4. **Angular integrals** — numerical integration of oscillatory integrands

For items 1-3, use `WorkingPrecision -> 30` minimum.
For item 4, Gauss-Legendre quadrature with sufficient points is more efficient than brute-force `NIntegrate`.
