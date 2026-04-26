# Wolfram Language: Differential Operators for GR

Tested experimentally. Focused on implementing Chandrasekhar operators efficiently.

---

## Operator Definition Pattern

### Method 1: Direct function (used in our verification)
```mathematica
ChanDnDag[n_, f_, r_, omega_, m_, a_] := 
  D[f, r] + I Kfn[r, omega, m, a]/Delta[r, a] f + 2 n (r - 1)/Delta[r, a] f;
```

**Pros:** Simple, works for symbolic manipulation.
**Cons:** Requires f to be an explicit expression in r; can't easily compose.

### Method 2: Pure function operator (for composition)
```mathematica
DdagOp[n_, omega_, m_, a_] := Function[{f, r},
  D[f, r] + I ((r^2+a^2)omega - a m)/(r^2-2r+a^2) f + 
    2 n (r-1)/(r^2-2r+a^2) f
];
(* Usage: DdagOp[2, omega, m, a][r^3, r] *)
```

### Method 3: Numerical evaluation at specific r (for source computation)
```mathematica
DdagNumeric[n_, omega_, m_, a_][f_Function][r0_?NumericQ] := 
  (D[f[rr], rr] + I ((rr^2+a^2)omega - a m)/(rr^2-2rr+a^2) f[rr] + 
   2 n (rr-1)/(rr^2-2rr+a^2) f[rr]) /. rr -> r0;
```

**Verified:** All three methods give identical results at test points.

---

## Iterative D†₂ⁿ Computation

For the second-order source, we need D†₂ⁿ R for n = 0,...,6. Build iteratively:

```mathematica
(* Symbolic version *)
DdagChain[0, R_, r_, omega_, m_, a_] := R;
DdagChain[n_Integer?Positive, R_, r_, omega_, m_, a_] := 
  ChanDnDag[2, DdagChain[n-1, R, r, omega, m, a], r, omega, m, a];
```

**Gotcha:** For n ≥ 4, symbolic expressions become very large. Use memoization:
```mathematica
DdagChain[n_Integer?Positive, R_, r_, omega_, m_, a_] := 
  DdagChain[n, R, r, omega, m, a] = 
    ChanDnDag[2, DdagChain[n-1, R, r, omega, m, a], r, omega, m, a];
```

---

## Operator Composition Rules

Key identity verified: `D†₂[f/Γ̄ᵏ] = (1/Γ̄ᵏ)(D†₂ − k/Γ̄)f`

Implementation for general k:
```mathematica
pullGambar[k_, f_, r_, theta_, omega_, m_, a_] := 
  1/Gambar[r, theta, a]^k * 
    (ChanDnDag[2, f, r, omega, m, a] - k/Gambar[r, theta, a] * f);
```

**Verified** for k = 1, 2, 3. Residual = 0 at (r=5, θ=π/3, a=0.7).

---

## Angular Operators: eth via WignerD

The eth operator for Schwarzschild (a = 0, acting on e^{imφ} f(θ)):
```mathematica
ethOp[f_, theta_, s_, m_] := -(D[f, theta] - m Csc[theta] f - s Cot[theta] f);
ethbarOp[f_, theta_, s_, m_] := -(D[f, theta] + m Csc[theta] f + s Cot[theta] f);
```

**Convention check (verified):**
```
−L†_{−s}[f] = ð[f]    (Paper I Eq. 15)
−L_s[f] = ð̄[f]
```

For Kerr: L†_n and L_n are the full angular operators (include aω sinθ terms).

---

## Spin-Weighted Spherical Harmonics via WignerD

```mathematica
sYlm[s_, l_, m_, theta_, phi_] := 
  (-1)^m Sqrt[(2l+1)/(4 Pi)] WignerD[{l, -s, m}, 0, theta, 0] Exp[I m phi];
```

**Normalization verified** (trapez quadrature, 200 points): ⟨₋₂Y₂₂ | ₋₂Y₂₂⟩ ≈ 1.000 (error ~5×10⁻⁵).

**Performance note:** `NIntegrate` with `WignerD` inside the integrand is slow. Use pointwise evaluation + trapezoidal quadrature for normalization checks.

---

## ContinuedFractionK (Mathematica Builtin)

For Leaver's method, use the builtin:
```mathematica
ContinuedFractionK[-alpha[n+i]*gamma[n+i+1], beta[n+i+1], {i, 0, Nmax}]
```

This computes the standard continued fraction a₁/(b₁ + a₂/(b₂ + ...)).

**Verified:** `1 + ContinuedFractionK[1, 1, {i, 1, 50}]` = 1.618... (golden ratio).

The BHPT QuasiNormalModes package uses this + the n-th inversion technique for stable QNM computation.

---

## VerificationTest Best Practices

For numerical comparisons with tolerance:
```mathematica
(* GOOD: SameTest *)
VerificationTest[computedValue, expectedValue, 
  SameTest -> (Abs[#1 - #2] < 10^-10 &), 
  TestID -> "my-test"];

(* BAD: Pattern matching *)
VerificationTest[computedValue, _?(# < tol &), ...];  (* often fails *)
```

**Verified:** SameTest approach works; pattern approach fails.

For exact comparisons:
```mathematica
VerificationTest[FullSimplify[lhs - rhs], 0, TestID -> "exact"];
```
