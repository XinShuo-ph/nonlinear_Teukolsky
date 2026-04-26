# Wolfram Techniques Summary

Quick reference of all tested Wolfram Language techniques needed for this project.

---

## 1. Package System
- `BeginPackage[...]` / `Begin["`Private`"]` / `End[]` / `EndPackage[]`
- `_?NumericQ` guards to prevent premature symbolic evaluation
- `Association` for structured returns: `<|"key" -> value, ...|>`
- Load BHPT packages via `Get["/absolute/path/to/Kernel/Package.m"]`

## 2. Operator Implementation
- **Method A:** Direct function `Op[n, f, r, params] := D[f,r] + ...` — best for symbolic work
- **Method B:** Pure function `Op[n, params] := Function[{f,r}, ...]` — best for composition
- **Method C:** Numerical `Op[n, params][f_Function][r0_NumericQ]` — best for grid evaluation
- Iterative D†₂ⁿ: recursive definition with memoization

## 3. Expression Manipulation
- `Collect[expr, var, Simplify]` — group by powers of a variable
- `Coefficient[expr, var, n]` — extract coefficient of var^n
- `FullSimplify[expr]` — heavy-duty simplification (can be slow)
- `TrigReduce[expr]` — convert products of trig functions to sums
- `ComplexExpand[expr]` — separate Re/Im parts

## 4. Precision Control
- Use **exact rationals** in intermediate calculations
- `N[expr, prec]` — convert to numerical with specified precision
- `SetPrecision[x, prec]` — set precision of a number
- `WorkingPrecision -> prec` in `FindRoot`, `NIntegrate`
- `Precision[x]` — query current precision
- Machine precision (~16 digits) vs arbitrary precision: prefer arbitrary for QNM work

## 5. Series & Asymptotics
- `Series[f, {x, x0, order}]` — Taylor expansion
- `Normal[series]` — convert series to polynomial
- `SeriesCoefficient[f, {x, x0, n}]` — extract n-th coefficient
- `Asymptotic[f, x -> Infinity]` — asymptotic expansion

## 6. Continued Fractions
- Finite CF: `ContinuedFractionK[a_i, b_i, {i, imin, imax}]`
- Infinite CF: Use forward recurrence (A/B recursion) with convergence test
- QNM root finding: `FindRoot` with split Re/Im equations
- n-th inversion for overtones
- See `continued_fractions.md` for full implementation details

## 7. Testing
- `VerificationTest[computed, expected, SameTest -> (Abs[#1-#2] < tol &)]`
- `VerificationTest[FullSimplify[expr], 0]` for exact vanishing
- `TestReport[{tests...}]` for batch testing
- Always compare against known values (e.g., Schwarzschild limit, BHPT reference)

## 8. Integration
- `NIntegrate[f, {x, a, b}, WorkingPrecision -> prec]`
- For spin-weighted harmonics: pointwise evaluation + trapezoidal quadrature is faster than `NIntegrate` with symbolic integrands
- `Method -> "GlobalAdaptive"` for oscillatory integrands

## 9. Pattern Matching for GR
- `Power[z, n_Integer?Negative]` matches 1/z^|n| terms
- `HoldPattern` needed for matching `D[...]` inside held expressions
- `ReplaceRepeated` (`//.`) for recursive simplification rules
- Custom simplification rules: `{rule1, rule2, ...}` applied via `//. rules`

## 10. BHPT Reference Packages
- **QuasiNormalModes**: `QuasiNormalMode[s, l, m, n, a]` — QNM frequencies
- **SpinWeightedSpheroidalHarmonics**: `SpinWeightedSpheroidalEigenvalue[s, l, m, aω]`
- Both loaded via `Get["/path/to/Kernel/Package.m"]`
- BHPT convention: M=1, 4th quadrant QNMs (Re[ω]>0, Im[ω]<0)
- SWSH eigenvalue λ(l=2, s=-2, aω=0) = 4 = l(l+1) + s(s+1)
