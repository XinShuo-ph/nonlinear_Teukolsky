# Wolfram Language: Tensor Calculus for NP Formalism

## Approach: Named Components, Not Abstract Tensors

For NP formalism, we work with **named scalar components** rather than abstract tensor objects. The tetrad projects everything to scalars.

```mathematica
(* Metric components as functions *)
gtt[r_, theta_, a_] := 1 - 2*r/(r^2 + a^2*Cos[theta]^2)
(* etc. *)

(* NP scalar quantities *)
npRho[r_, theta_, a_] := -1/(r - I*a*Cos[theta])
npBeta[r_, theta_, a_] := Cot[theta]/(2^(3/2)*(r + I*a*Cos[theta]))
```

## Tetrad Projection Pattern

```mathematica
(* Project a tensor T_ab onto tetrad legs *)
Tnn = Sum[T[[mu,nu]] * n[[mu]] * n[[nu]], {mu, 4}, {nu, 4}]
Tnmbar = Sum[T[[mu,nu]] * n[[mu]] * mbar[[nu]], {mu, 4}, {nu, 4}]
Tmbarmbar = Sum[T[[mu,nu]] * mbar[[mu]] * mbar[[nu]], {mu, 4}, {nu, 4}]
```

## Working with NP Quantities

### Strategy: Symbolic → Frequency-Domain → Numerical

1. **Define background NP quantities as explicit functions**
2. **Apply perturbation theory symbolically** (operator algebra)
3. **Separate into (r, θ) for numerical evaluation**

### Handling Complex Conjugation

```mathematica
(* Explicit conjugation rules *)
conjRules = {
  Gamma -> GammaBar, GammaBar -> Gamma,
  I -> -I,
  omega -> Conjugate[omega]
};

(* Apply: *)
Conjugate[expr] /. conjRules
```

For real-valued expressions like the metric, ensure h = h̄ by construction.

## Metric Reconstruction from Hertz Potential

The CCK formulas involve chains of operators on Ψ̄_ORG. In code:

```mathematica
(* h_{m̄m̄} = (Δ²Γ²)/(4Γ̄²) (D₂†−2/Γ) D₂† Ψ̄_ORG *)
hMbarMbar[hertzBar_, r_, theta_, omega_, m_, a_] := Module[
  {Gamma, GammaBar, Delta, step1, step2},
  Gamma = r + I*a*Cos[theta];
  GammaBar = r - I*a*Cos[theta];
  Delta = r^2 - 2*r + a^2;
  step1 = ChanDnDagger[2, hertzBar, r, omega, m, a];
  step2 = ChanDnDagger[2, step1, r, omega, m, a] - (2/Gamma)*step1;
  (Delta^2 * Gamma^2)/(4*GammaBar^2) * step2
]
```

## Einstein Tensor Computation

For the second-order source, we need G_ab^(2)[h,h]. This is purely numerical:
1. Compute h_ab on a grid
2. Compute Christoffel symbols from h_ab
3. Compute Riemann → Ricci → Einstein tensor at quadratic order
4. Project onto tetrad

For symbolic computation, use the structure S₄⁽²⁾ = (...)Ψ₄ + (...)Ψ₃ + (...)Ψ₂ instead.

## Indexed Quantities Convention

Use subscripted symbols for display, plain functions for computation:
```mathematica
(* Display *)
Subscript[\[CapitalPsi], 4]

(* Computation *)
psi4[r_, theta_, omega_, m_, a_] := ...
```
