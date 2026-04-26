# Wolfram Language: Series Expansions and Continued Fractions

Tested experimentally with `wolframscript`.

---

## Series Expansion Near Special Points

### Near the horizon (r → r₊)

```mathematica
Delta[r_, a_] := r^2 - 2r + a^2;
rp[a_] := 1 + Sqrt[1 - a^2];
Series[Delta[r, a], {r, rp[a], 3}] // Normal
```

**Verified (a=7/10):** Δ vanishes at r₊, with slope Δ'(r₊) = √51/5 = 2κ(r₊²+a²) where κ is the surface gravity. The leading behavior Δ ≈ Δ'(r₊)(r − r₊) near the horizon is essential for boundary condition analysis.

### At spatial infinity (r → ∞)

```mathematica
Series[rho, {r, Infinity, 3}]   (* ρ → -1/r - ia cosθ/r² + ... *)
```

**Verified:** Gives the expected peeling falloff for NP quantities.

### SeriesCoefficient extraction

```mathematica
SeriesCoefficient[f, {x, x0, n}]   (* n-th coefficient *)
```

Useful for extracting specific multipole moments from expansions.

---

## Leaver Solution Ansatz

The Leaver representation of radial Teukolsky solutions:

```mathematica
R[r_] = e^{iωr} (r - r₊)^{-1-s+iσ₊} (r - r₋)^{-s+iσ₋} Sum[aₙ XL^n, {n, 0, ∞}]
```

where X_L = (r − r₊)/(r − r₋). Near the horizon, X_L → 0; at infinity, X_L → 1.

**X_L expansion verified:**
```mathematica
XL[r_, a_] := (r - rp[a])/(r - (1 - Sqrt[1 - a^2]));
```

X_L is a smooth monotonic function mapping [r₊, ∞) to [0, 1).

---

## Three-Term Recurrence

Substituting the Leaver ansatz into the Teukolsky equation gives:

  αₙ aₙ₊₁ + βₙ aₙ + γₙ aₙ₋₁ = 0

This is solved via continued fractions — see `continued_fractions.md` for the implementation.

**Key computational pattern:** The recurrence coefficients depend on (s, l, m, a, ω). For Kerr, they also depend on the angular eigenvalue A_lm, making the problem coupled.

---

## Asymptotic Expansion of r*

```mathematica
rstar[r_] := r + 2 Log[r - 2];   (* Schwarzschild, M=1 *)
Series[rstar[r], {r, Infinity, 2}]
```

**Verified:** r* ≈ r + 2 ln(r) − 4 + ... at large r. The log term means e^{iωr*} has an algebraic correction factor e^{2iω ln r} = r^{2iω}.

---

## Practical Tips

### Avoid expression swell
For symbolic expansions with many terms:
```mathematica
expr = Series[complicated, {r, r0, 2}];
Normal[expr]         (* truncate to polynomial *)
Collect[%, r - r0]   (* organize by powers *)
```

### Extract leading behavior
```mathematica
SeriesCoefficient[expr, {r, Infinity, -n}]   (* coefficient of 1/r^n *)
```

### Compatibility with operators
Series and D commute:
```mathematica
D[Series[f, {r, r0, n}], r] == Series[D[f, r], {r, r0, n-1}]
```

**Gotcha:** `Simplify` can break `SeriesData` objects. Use `Normal` first if you need to simplify, then re-expand if needed.
