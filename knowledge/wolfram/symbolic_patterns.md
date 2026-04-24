# Wolfram Language: Symbolic Pattern Matching & Transformations

## Rule-Based Substitution

```mathematica
(* ReplaceAll: apply rules once *)
expr /. {x -> 3, y -> 5}

(* ReplaceRepeated: apply until no change *)
expr //. {f[f[x_]] -> f[x]}

(* Conditional rules *)
expr /. x_?NumericQ :> N[x]
expr /. x_ /; x > 0 :> Sqrt[x]
```

## Pattern Types

```mathematica
x_         (* named pattern, matches anything *)
x_Integer  (* matches only integers *)
x_?NumericQ (* matches numeric values *)
x___       (* sequence of zero or more *)
x__        (* sequence of one or more *)
_[___]     (* any function with any arguments *)
```

## Simplification Strategy (from Ripley notebook analysis)

For GR symbolic calculations, avoid `FullSimplify` (too slow). Instead:
```mathematica
(* 1. Collect by key variables *)
Collect[expr, {Gamma, GammaBar, Delta}]

(* 2. Factor specific terms *)
Factor[expr, Extension -> {I}]

(* 3. Targeted rules *)
expr /. {Gamma * GammaBar -> Sigma}

(* 4. Expand then recollect *)
expr // Expand // Collect[#, Delta] &

(* 5. Trig simplification *)
expr // TrigReduce   (* products to sums *)
expr // TrigExpand   (* sums to products *)
expr // TrigToExp    (* convert to exponentials, often cleaner *)
```

## Clean Display (from Ripley notebook)

```mathematica
Clean[expr_] := HoldForm[expr] /. (h:Except[HoldForm|Equal|Power|Times|Plus|
  Log|Subscript|Rational|Complex|List|Derivative|Rule|SeriesData])[args___] :> h
```
Strips function arguments for cleaner display of long expressions.

## Module vs Block

```mathematica
(* Module: creates local variables with unique names *)
Module[{x, y}, x = 1; y = 2; x + y]

(* Block: temporarily assigns values to global symbols *)
Block[{x = 1, y = 2}, x + y]
```

For package functions, use `Module` to avoid name clashes.

## Key Gotchas for GR Calculations

1. **Underscore in variable names**: `Ym2_22` creates a pattern! Use `ym2l22` instead.
2. **Complex conjugate**: `Conjugate[expr]` doesn't simplify automatically. Use `ComplexExpand` or explicit rules.
3. **Branch cuts**: `Sqrt`, `Log` have branch cuts. For Δ = (r-r₊)(r-r₋), keep factored.
4. **0/0 limits**: Set a→0 symbolically, then simplify, rather than numerical substitution.
