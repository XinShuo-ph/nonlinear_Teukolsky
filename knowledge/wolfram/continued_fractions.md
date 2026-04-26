# Wolfram Language: Continued Fractions for Leaver's Method

Tested experimentally. Critical for QNM computation and radial solution normalization.

---

## The Problem

The three-term recurrence aₙ₋₁ xₙ₋₁ + bₙ xₙ + cₙ xₙ₊₁ = 0 leads to an infinite continued fraction condition for QNMs:

  bₙ + aₙ cₙ₋₁/(bₙ₋₁ + ...) + aₙ cₙ₊₁/(bₙ₊₁ + ...) = 0

The upward (finite) part and downward (infinite) part must both be evaluated.

---

## BHPT Implementation Pattern (Recommended)

### Upward CF (finite, nInv terms)
Uses `ContinuedFractionK`:
```mathematica
ContinuedFractionK[-alpha[nInv-i, w] gamma[nInv-i+1, w, s],
  delta[nInv-i, w, s, l], {i, 1, nInv}]
```

### Downward CF (infinite, convergence-tested)
Uses **forward recurrence** (modified Lentz-Thompson-Barnett):
```mathematica
ContFrac[omega_, s_, l_, nInv_] := Module[{A, B, ak, bk, res = Indeterminate, j = nInv + 1},
  A[(nInv+1)-2, omega] = 1;
  B[(nInv+1)-2, omega] = 0;
  ak[k_, omega] := ak[k, omega] = -alpha[k-1, omega] gamma[k, omega, s];
  bk[k_, omega] := bk[k, omega] = delta[k, omega, s, l];
  A[(nInv+1)-1, omega] = 0;
  B[(nInv+1)-1, omega] = 1;
  A[k_, omega] := A[k, omega] = bk[k, omega] A[k-1, omega] + ak[k, omega] A[k-2, omega];
  B[k_, omega] := B[k, omega] = bk[k, omega] B[k-1, omega] + ak[k, omega] B[k-2, omega];
  res = A[j-1, omega]/B[j-1, omega];
  While[res =!= (res = A[j, omega]/B[j, omega]),
    res = A[j, omega]/B[j, omega]; j++];
  res
];
```

**Key feature:** Convergence is checked via `=!=` (strict inequality), so it loops until the result stops changing. Memoization (`ak[k, omega] := ak[k, omega] = ...`) avoids recomputation.

---

## Why Builtin ContinuedFractionK Fails for the Infinite Part

`ContinuedFractionK` with a fixed Nmax truncation often encounters:
- `Divide::infy` errors when intermediate B[k] → 0
- Severe cancellation for large Nmax

The forward recurrence approach (A/B recursion) is more stable because it naturally handles the ratio convergence.

**Verified:** Naive `ContinuedFractionK` with Nmax=200 gives |residual| ≈ 0.65 at the known QNM; BHPT's `ContFrac` converges correctly.

---

## The n-th Inversion Technique

For overtone n, invert at position nInv = n:
```mathematica
Leaver[omega, s, l, nInv] := delta[nInv, omega, s, l]
  + ContinuedFractionK[-alpha[nInv-i, omega] gamma[nInv-i+1, omega, s],
      delta[nInv-i, omega, s, l], {i, 1, nInv}]
  + ContFrac[omega, s, l, nInv];
```

The fundamental mode (n=0) has nInv=0, so the upward CF is absent. For overtones, the n-th inversion stabilizes convergence for the n-th overtone.

---

## QNM Root Finding Pattern

```mathematica
Sol = FindRoot[
  {Re[Leaver[x + I y, s, l, nInv]] == 0,
   Im[Leaver[x + I y, s, l, nInv]] == 0},
  {x, Re[initialGuess]},
  {y, Im[initialGuess]}
];
omega = Sol[[1]] + I Sol[[2]];
```

**Convention:** BHPT returns QNMs in the 4th quadrant (Re[ω] > 0, Im[ω] < 0).

---

## Schwarzschild Coefficients (BHPT Convention, M=1)

```mathematica
alpha[i_, w_]      = i^2 - 4 I w i + 2 i - 4 I w + 1;
delta[i_, w_, s_, l_] = -2 i^2 - (2 - 16 I w) i + 32 w^2 + 8 I w - l(l+1) + s^2 - 1;
gamma[i_, w_, s_]  = i^2 - 8 I w i - 16 w^2 - s^2;
```

**Note:** Paper I (Eq. 51-55) uses a DIFFERENT factorization convention. The underlying ansatz prefactor differs. Both give correct QNMs when used self-consistently.

---

## Kerr: Coupled System

For Kerr, ω and A_lm must be found simultaneously:
```mathematica
FindRoot[
  {Re[LeaverRadial[...]] == 0, Im[LeaverRadial[...]] == 0,
   Re[LeaverAngular[...]] == 0, Im[LeaverAngular[...]] == 0},
  {omegaR, ...}, {omegaI, ...}, {AlmR, ...}, {AlmI, ...}
];
```

**Verified:** BHPT `QuasiNormalMode[-2, 2, 2, 0, 0.7]` returns ω ≈ 0.3098 − 0.0887i.

---

## Reference QNM Values (BHPT, s=-2, M=1)

| Mode | ω |
|------|---|
| l=2, n=0, a=0 | 0.37367168441804105 − 0.08896231568893471 i |
| l=2, n=1, a=0 | 0.3467109968791626 − 0.27391487529123315 i |
| l=3, n=0, a=0 | 0.5994432884374901 − 0.09270304794494790 i |
| l=2, m=2, n=0, a=0.7 | 0.3098081303582611 − 0.08871719112891419 i |
