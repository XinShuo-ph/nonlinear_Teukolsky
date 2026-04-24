# Wolfram Language: Spectral Methods

## Spin-Weighted Spherical Harmonics

The built-in `SpinWeightedSphericalHarmonicY` does NOT evaluate numerically in Wolfram Engine.
Use Wigner D-matrix construction:

```mathematica
swshY[s_, l_, m_, theta_, phi_] := 
  Sqrt[(2 l + 1)/(4 Pi)] WignerD[{l, m, -s}, 0, theta, 0] Exp[I m phi]
```

**Verified properties:**
- Orthonormality: ∫ swshY[s,l,m] Conj[swshY[s,l',m']] sinθ dθ dφ = δ_{ll'} δ_{mm'}
- Parity: swshY[s,l,m,π−θ,φ+π] = (−1)^l swshY[−s,l,m,θ,φ]

## Eth (Spin-Raising) and Ethbar (Spin-Lowering) Operators

```mathematica
(* Acting on f(θ) with implicit e^{imφ} dependence *)
ethOp[s_, f_, theta_, m_] := 
  -Sin[theta]^s * D[Sin[theta]^(-s) * f, theta] + m*Csc[theta]*f

ethbarOp[s_, f_, theta_, m_] := 
  -Sin[theta]^(-s) * D[Sin[theta]^s * f, theta] - m*Csc[theta]*f
```

**Eigenvalue relations (verified):**
```
eth ₛY_{lm} = √((l−s)(l+s+1)) _{s+1}Y_{lm}
ethbar ₛY_{lm} = −√((l+s)(l−s+1)) _{s−1}Y_{lm}
```

**Connection to Chandrasekhar operators (Schwarzschild only):**
```
−L†_{−s} = eth
−L_s = ethbar
```

## Chebyshev Polynomials

```mathematica
(* Chebyshev evaluation *)
ChebyshevT[n, x]

(* Chebyshev expansion coefficients *)
chebyCoeffs[f_, {x_, a_, b_}, nMax_] := Module[{xCheb, fVals},
  xCheb = Table[(a + b)/2 + (b - a)/2 * Cos[Pi*(2*k - 1)/(2*nMax)], {k, nMax}];
  fVals = f /@ xCheb;
  Table[
    (2/nMax) * Sum[fVals[[k]] * Cos[Pi*n*(2*k - 1)/(2*nMax)], {k, nMax}],
    {n, 0, nMax - 1}
  ]
]
```

## Spin-Weighted Spheroidal Harmonics

These are solutions to:
```
[1/sinθ d/dθ(sinθ d/dθ) - (m + s cosθ)²/sin²θ - a²ω²sin²θ + s 
 + 2aωs cosθ + A_{slm}] S(θ) = 0
```

where A_{slm} is the angular eigenvalue. For aω = 0, reduce to spherical harmonics.

For numerical computation, expand in spin-weighted spherical harmonics:
```mathematica
(* ₛS_{lm}(θ; aω) = Σ_l' c_{l'} ₛY_{l'm}(θ) *)
(* The mixing matrix is tridiagonal in l' *)
```

## Fast Transforms

For spectral multiplication (grid ↔ spectral):
```mathematica
(* Chebyshev to grid: use FourierDCT *)
FourierDCT[coeffs, 1]  (* Type I DCT *)

(* Grid to Chebyshev: inverse *)
FourierDCT[gridVals, 1] / normalization
```

## Spectral Differentiation

```mathematica
(* Chebyshev differentiation: d/dx Tₙ(x) = 2n Σ_{k=0,k+n odd}^{n-1} Tₖ(x) *)
(* More efficient via recurrence on coefficients *)
chebyDeriv[coeffs_] := Module[{n, dCoeffs},
  n = Length[coeffs];
  dCoeffs = Table[0, n];
  dCoeffs[[-1]] = 0;
  dCoeffs[[-2]] = 2*(n - 1)*coeffs[[-1]];
  Do[
    dCoeffs[[k]] = dCoeffs[[k + 2]] + 2*k*coeffs[[k + 1]],
    {k, n - 2, 1, -1}
  ];
  dCoeffs[[1]] /= 2;  (* halve the c_0 term *)
  dCoeffs
]
```
