# Wolfram Language: Symbolic Patterns for GR

Tested experimentally with `wolframscript`. Focused on patterns specific to symbolic GR calculations.

---

## Package Structure (BHPT Pattern)

```mathematica
BeginPackage["MyPkg`"];
MyFunction::usage = "MyFunction[x] does something.";
Begin["`Private`"];
MyFunction[x_?NumericQ] := x^2 + 1;
End[];
EndPackage[];
```

**Gotcha:** `NumericQ` guard prevents symbolic evaluation — `MyFunction[x]` stays unevaluated. This is BHPT standard practice for functions that should only evaluate on numbers.

**Verified:** TestFunction[3] = 10, TestFunction[x] stays symbolic.

---

## Association-Based Returns

BHPT packages return complex objects as `Association`:

```mathematica
computeKerr[r_, a_] := <|
  "Delta" -> r^2 - 2 r + a^2,
  "Sigma" -> Function[theta, r^2 + a^2 Cos[theta]^2],
  "rplus" -> 1 + Sqrt[1 - a^2]
|>;
kerr = computeKerr[5, 7/10];
kerr["Delta"]       (* -> 1549/100 *)
kerr["Sigma"][Pi/3]  (* -> 25.1225 *)
```

**Key pattern:** Store functions as `Function[args, body]` values in the Association when the result depends on additional parameters.

---

## Operator Application to Mixed r,θ Expressions

When applying D†_n (which differentiates with respect to r) to f(r)·g(θ):

```mathematica
D[fr[r] * gTheta, r]   (* correctly treats gTheta as constant *)
```

**Verified:** `DdagN[2, fr[r] * gTheta, r] == gTheta * DdagN[2, fr[r], r]` — residual exactly 0.

This means we can safely apply Chandrasekhar D-operators to products of radial and angular functions without special handling.

---

## Collect/Coefficient for Γ̄ Powers

For CCK-style expressions with 1/Γ̄ᵏ terms:

```mathematica
(* Strategy: multiply by Gambar^maxPow, Collect, divide back *)
maxPow = 5;
numerator = Expand[expr * Gambar^maxPow];
collected = Collect[numerator, Gambar, Simplify];
```

**Verified:** Correctly extracts coefficients of 1/Γ̄³ from test expressions.

**Alternative for extraction:**
```mathematica
Coefficient[expr * Gambar^5, Gambar^2]  (* extracts 1/Gambar^3 coefficient *)
```

---

## Pattern Matching Gotcha: Negative Powers

Mathematica represents `(r + I a Cos[theta])^(-3)` internally as `Power[..., -3]`, NOT as `1/Power[..., 3]`. The rule:

```mathematica
expr //. {(r_ + I a_ Cos[theta_])^n_Integer /; n < 0 :> ...}
```

does NOT fire because `Power` with negative integer exponent is already in its canonical form.

**Workaround:** Use `PowerExpand` or explicit replacement:
```mathematica
expr /. Power[z_, n_Integer?Negative] :> 1/Power[z, -n]
```

---

## Loading BHPT Reference Packages

BHPT packages do NOT follow standard Paclet structure for standalone loading. Use direct `Get`:

```mathematica
Get["/path/to/refs/SpinWeightedSpheroidalHarmonics/Kernel/SpinWeightedSpheroidalHarmonics.m"];
```

**NOT this (fails):**
```mathematica
AppendTo[$Path, "/path/to/refs"];
Needs["SpinWeightedSpheroidalHarmonics`"];   (* Cannot open *)
```

The `Needs` approach fails because the directory structure doesn't match Mathematica's package search convention.

**Verified:** Direct `Get` successfully loads SWSH package, `SpinWeightedSpheroidalEigenvalue[-2, 2, 2, 0]` returns 4.

---

## Numerical vs Symbolic Strategy

For the second-order source with ~100 terms, pure symbolic manipulation causes expression swell. The practical approach:

```mathematica
(* Build D†_2^n R numerically at grid points *)
rGrid = Range[3, 20, 1/2];
DdagR[0] = Table[R[r], {r, rGrid}];
DdagR[n_] := DdagR[n] = Table[DdagPure[2, omega, m, a][DdagR[n-1][[k]], rGrid[[k]]], {k, Length[rGrid]}];
```

This avoids symbolic explosion while still computing the needed derivatives accurately.
