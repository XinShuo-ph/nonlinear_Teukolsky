# Wolfram Language: Implementing Differential Operators

## Frequency-Domain Operator Pattern

For operators acting on functions of (r, θ) with implicit e^{imφ−iωt} dependence:

```mathematica
(* Chandrasekhar D_n† operator in frequency domain *)
ChanDnDagger[n_, f_, r_, omega_, m_, a_] := Module[
  {K, Delta},
  K = (r^2 + a^2)*omega - a*m;
  Delta = r^2 - 2*r + a^2;
  D[f, r] + I*K/Delta*f + 2*n*(r - 1)/Delta*f
]

(* Chandrasekhar L_n† operator in frequency domain *)
ChanLnDagger[n_, f_, theta_, omega_, m_, a_] := Module[
  {P},
  P = -a*omega*Sin[theta] + m*Csc[theta];
  D[f, theta] - P*f + n*Cot[theta]*f
]
```

## Operator Composition

Apply operators right-to-left (innermost first):
```mathematica
(* D_2† D_2† f  =  ChanDnDagger[2, ChanDnDagger[2, f, ...], ...] *)
result = ChanDnDagger[2, ChanDnDagger[2, f[r], r, omega, m, a], r, omega, m, a]
```

## Commutation Relation Verification

CRITICAL: verify [C1]-[C8] from key_equations.md numerically:
```mathematica
(* Test [C2]: Δ D_{n+1}† f = D_n† (Δ f) *)
Delta = r^2 - 2*r + a^2;
testf = r^3;
lhs = Delta * ChanDnDagger[n+1, testf, r, omega, m, a] // Expand;
rhs = ChanDnDagger[n, Delta * testf, r, omega, m, a] // Expand;
Simplify[lhs - rhs] (* should be 0 *)
```

## Building Block Pattern: Combined Operators

From Paper I Eq. 8-9, the two building blocks are:
```mathematica
(* Angular block *)
angularBlock[nL_, coeffGamma_, coeffGammaBar_, f_, theta_, omega_, m_, a_] :=
  ChanLnDagger[nL, f, theta, omega, m, a] - 
  (coeffGamma/Gamma + coeffGammaBar/GammaBar)*I*a*Sin[theta]*f

(* Radial block *)  
radialBlock[nD_, coeffGamma_, coeffGammaBar_, f_, r_, omega_, m_, a_] :=
  ChanDnDagger[nD, f, r, omega, m, a] + 
  (coeffGamma/Gamma + coeffGammaBar/GammaBar)*f
```

The commutation relations preserve these structural forms.

## Full (t, φ)-Dependent Operators

For time-domain work (future use):
```mathematica
ChanDnFull[n_, f_, r_, t_, phi_, a_] := Module[{Delta},
  Delta = r^2 - 2*r + a^2;
  D[f, r] + (r^2 + a^2)/Delta*D[f, t] + a/Delta*D[f, phi] + 2*n*(r-1)/Delta*f
]
```

## Operator as Matrix (for spectral methods)

For Chebyshev expansion f = Σ cₙ Tₙ(x):
- D[f,r] becomes differentiation matrix D_mat applied to coefficient vector
- Multiplication by 1/Δ becomes a matrix from Chebyshev multiplication
```mathematica
(* Chebyshev differentiation matrix *)
chebyshevD[n_] := Module[{x, D1},
  x = Table[Cos[Pi*j/n], {j, 0, n}];
  (* ... standard Chebyshev differentiation matrix construction ... *)
]
```

## Tips for Debugging Symbolic Operator Expressions

1. Test with f = rⁿ (polynomial) first — derivatives are exact
2. Verify at specific (r, θ, a, ω, m) numerical values
3. Check Schwarzschild limit (a→0) where expressions are simpler
4. Use `//Expand` between operator applications to prevent expression blowup
