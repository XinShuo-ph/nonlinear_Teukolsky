# Second-Order Teukolsky Source Term

## The Second-Order Equation

From arXiv:2410.14529:
```
T[Ψ₄⁽²⁾] = S₄⁽²⁾
```

The source S₄⁽²⁾ is computed from the linearized metric h⁽¹⁾_ab.

## Source Construction Pipeline

### Step 1: Compute Effective Stress-Energy Tensor
```
T_ab = −G_ab⁽²⁾[h⁽¹⁾, h⁽¹⁾] / (8π)
```

where G_ab⁽²⁾ is the second functional derivative of the Einstein tensor, evaluated on two copies of the first-order metric perturbation.

### Step 2: Project to Teukolsky Source
Using the reduced Teukolsky equation source formula (GHP notation, from 2410.14529 supplementary):
```
S = ½(ð'−τ̄−4τ')[(þ'−2ρ̄') T_{nm̄} − (ð'−τ̄) T_{nn}]
  + ½(þ'−4ρ'−ρ̄')[(ð'−2τ̄) T_{nm̄} − (þ'−ρ̄') T_{m̄m̄}]
```

The T projections are:
```
T_{nn}  = T_ab n^a n^b
T_{nm̄}  = T_ab n^a m̄^b
T_{m̄m̄}  = T_ab m̄^a m̄^b
```

## Source Term Structure in ORG (from 2410.14529 main text)

```
S₄⁽²⁾ = (...)⁽¹⁾ Ψ₄⁽¹⁾ + (...)⁽¹⁾ Ψ₃⁽¹⁾ + (...)⁽¹⁾ Ψ₂⁽¹⁾
```

The structure shows two parent modes coupling: one provides the Weyl scalars, the other provides the terms in parentheses. The parenthetical terms come from first-order metric/NP quantities of the second parent.

## Frequency Content of the Source

Given two parent QNMs with frequencies ω₁, ω₂ and their conjugates −ω̄₁, −ω̄₂, the source contains frequencies:
```
ω₁ + ω₂         (++ channel, amplitude ∝ A₁A₂)
ω₁ − ω̄₂         (+− channel, amplitude ∝ A₁Ā₂)  [= ω₁ + ω̄₂ for mirror]
−ω̄₁ + ω₂         (−+ channel, amplitude ∝ Ā₁A₂)
−ω̄₁ − ω̄₂         (−− channel, amplitude ∝ Ā₁Ā₂) [VANISHES in ORG]
```

### Why (−−) Channel Vanishes

The Weyl scalars Ψ₂⁽¹⁾, Ψ₃⁽¹⁾, Ψ₄⁽¹⁾ for a QNM (l,m,n,p) contain ONLY the frequency ω_{lmn}^p. They have NO contribution from −ω̄_{lmn}^p, which comes from the metric conjugate.

Therefore, the source S₄⁽²⁾ cannot produce a term with two conjugated frequencies multiplied together. This is an exact result regardless of BH spin or parent mode types.

## Reduced vs Full Second-Order Teukolsky

- **Reduced**: T[Ψ₄⁽²⁾[h⁽²⁾]] = S (only the part of Ψ₄ linear in h⁽²⁾)
- **Full**: Would include quadratic contributions from h⁽¹⁾ to Ψ₄

In ORG, the quadratic-in-h⁽¹⁾ contribution to Ψ₄ vanishes, so reduced = full for Ψ₄.
For Ψ₀, the reduced equation misses the quadratic contribution from h⁽¹⁾.

## Azimuthal Selection Rule

The quadratic source for daughter azimuthal number m_daughter = m₁ + m₂.
This means a QQNM appears only in the (m₁+m₂) GW harmonics.

## Computational Approach (from 2410.14529 supplementary)

1. Compute h⁽¹⁾ from Hertz potential via CCK metric reconstruction
2. Compute G_ab⁽²⁾ from h⁽¹⁾ (pointwise multiplication on spectral grid)
3. Project to Teukolsky source S
4. Separate S into spheroidal harmonic components
5. Solve radial Teukolsky equation for each (ℓ, m_quad) component
6. Read off Ψ₄⁽²⁾ at infinity (or horizon for Ψ₀⁽²⁾)
