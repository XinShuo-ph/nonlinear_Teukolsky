# Wolfram Language: Numerical Precision

## Setting Precision

```mathematica
(* Set precision of a number *)
SetPrecision[3.14, 30]  (* gives 30-digit precision *)
N[Pi, 50]               (* evaluate Pi to 50 digits *)

(* Machine precision *)
MachinePrecision         (* ~15.95 digits *)

(* Global minimum precision *)
$MinPrecision = 30;     (* forces at least 30 digits everywhere *)
```

## Arbitrary Precision Arithmetic

```mathematica
(* High-precision complex arithmetic *)
omega = 37367168917529367818/10^20 - 8896231568709965628/10^20*I;
(* Using exact rationals avoids precision tracking issues *)

(* Or use backtick notation *)
omega = 0.37367168917529367818`30 - 0.08896231568709965628`30*I;
```

## Precision Tracking

```mathematica
Precision[x]    (* current precision *)
Accuracy[x]     (* accuracy = -log10(absolute error) *)
```

Wolfram tracks precision through calculations. Operations that lose precision (e.g., catastrophic cancellation) are automatically reflected.

## Convergence Testing Patterns

```mathematica
(* Check Leaver series convergence *)
coeffRatios = Table[Abs[coeffs[[n+1]]/coeffs[[n]]], {n, 1, Length[coeffs]-1}];
(* Should converge to a limit < 1 for the minimal solution *)

(* Check spectral convergence *)
maxCoeff = Max[Abs[chebyCoeffs]];
relativeCoeffs = Abs[chebyCoeffs]/maxCoeff;
(* Should decay exponentially for smooth functions *)
```

## Numerical Verification Strategy

1. **Compare symbolic vs numerical**: compute both ways, check agreement
2. **Vary precision**: if result changes with precision, need higher precision
3. **Schwarzschild limit**: compare with known analytical results at a=0
4. **Convergence with truncation**: vary nMax and check result stability

```mathematica
(* Verification example *)
Module[{results},
  results = Table[
    computeQNMFreq[l, m, a, nMax],
    {nMax, {50, 100, 200}}
  ];
  Print["Convergence: ", Abs[Differences[results]]];
]
```

## Numerical Integration at High Precision

```mathematica
NIntegrate[f[x], {x, a, b}, 
  WorkingPrecision -> 30,
  PrecisionGoal -> 20,
  Method -> "GaussKronrod"
]
```

## Root Finding at High Precision

```mathematica
FindRoot[f[z] == 0, {z, z0}, 
  WorkingPrecision -> 30,
  AccuracyGoal -> 25
]
```
