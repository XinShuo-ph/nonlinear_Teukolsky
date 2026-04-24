# Wolfram Language: Series Expansion & Recurrence Relations

## Series Expansion

```mathematica
(* Taylor series *)
Series[f[x], {x, x0, n}]

(* Extract coefficient *)
SeriesCoefficient[f[x], {x, x0, n}]

(* Normal form (convert from SeriesData to expression) *)
Normal[Series[...]]

(* Asymptotic expansion at infinity *)
Series[f[x], {x, Infinity, n}]
```

## Three-Term Recurrence Relations (Leaver's Method)

Critical for QNM computation. Pattern:
```mathematica
(* αₙ aₙ₊₁ + βₙ aₙ + γₙ aₙ₋₁ = 0 *)
leaver[omega_, l_, m_, a_, nMax_] := Module[
  {alpha, beta, gamma, coeffs},
  
  (* Define recurrence coefficients - see Paper I Appendix A *)
  alpha[n_] := ... ;  (* function of n, omega, l, m, a *)
  beta[n_] := ... ;
  gamma[n_] := ... ;
  
  (* Forward recursion *)
  coeffs = Table[0, nMax + 1];
  coeffs[[1]] = 1;  (* a_0 = 1, normalize later *)
  coeffs[[2]] = -beta[0]/alpha[0];  (* from α₀a₁ + β₀a₀ = 0 *)
  Do[
    coeffs[[n + 1]] = -(beta[n - 1]*coeffs[[n]] + gamma[n - 1]*coeffs[[n - 1]])/alpha[n - 1],
    {n, 2, nMax}
  ];
  coeffs
]
```

## QNM Frequency Finding via Continued Fractions

Leaver's method: the minimal solution condition is equivalent to:
```mathematica
(* Continued fraction equation *)
beta[0] + alpha[0]*gamma[1]/(beta[1] + alpha[1]*gamma[2]/(beta[2] + ...)) = 0
```

In Mathematica:
```mathematica
continuedFraction[omega_, l_, m_, a_, nMax_] := Module[
  {alpha, beta, gamma, cf},
  (* ... define coefficients ... *)
  cf = 0;
  Do[
    cf = gamma[n]/(beta[n] - alpha[n]*cf),
    {n, nMax, 1, -1}
  ];
  beta[0] + alpha[0]*cf
]

(* Find QNM frequency *)
FindRoot[continuedFraction[omega, 2, 2, 0.5, 100] == 0, 
  {omega, 0.37 - 0.09*I}, WorkingPrecision -> 30]
```

## Asymptotic Analysis

```mathematica
(* Leading behavior at infinity *)
Limit[r^2 * f[r], r -> Infinity]

(* Leading behavior at horizon *)
Series[f[r], {r, rPlus, 2}]

(* Check convergence of Leaver series *)
ListPlot[Abs[coeffs], ScalingFunctions -> "Log"]
```

## Summation of Leaver Series

```mathematica
(* Evaluate radial function at specific r *)
evaluateRadial[r0_, coeffs_, rPlus_, rMinus_] := Module[
  {ratio},
  ratio = (r0 - rPlus)/(r0 - rMinus);
  Total[coeffs * Table[ratio^n, {n, 0, Length[coeffs] - 1}]]
]
```

## Precision Management for Recurrence

```mathematica
(* Use high precision throughout *)
Block[{$MinPrecision = 30},
  (* ... Leaver computation ... *)
]

(* Or set precision of initial values *)
omega = SetPrecision[0.37 - 0.09*I, 50];
```

Leaver's recurrence can be numerically unstable. The minimal solution is obtained by:
1. Forward recursion (gives dominant + minimal)
2. Gaussian elimination or continued fractions (isolates minimal)
