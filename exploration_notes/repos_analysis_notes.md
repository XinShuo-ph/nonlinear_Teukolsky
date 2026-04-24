# Repository Analysis Notes

## 1. JLRipley314/2nd-order-teuk-derivations

### Structure
- Single massive Mathematica notebook: `formalism.nb` (~6.5 MB)
- No separate .wl/.m files — all logic in one notebook
- Organized as Titles / Chapters / Subchapters / Sections

### Key Patterns
- **Naming**: `snake$case$with$dollar` (e.g., `metric$BL`, `teuk$m2$psi4`)
- **Perturbation order**: `$$0`, `$$1` suffixes (e.g., `lambda$$2`)
- **NP operators**: `\[ScriptCapitalD]`, `\[CapitalDelta]`, `\[Delta]`, `\[Delta]\[Dagger]`
- **Simplification**: Heavy use of `Expand`, `FullSimplify`, `Block` for gauge conditions
- **Verification**: Inline symbolic checks (expressions → 0), literature cross-references

### NP Quantities
- Full NP tetrad (l, n, m, m̄) in abstract form
- Ricci rotation coefficients: κ, σ, ν, λ, ε, ρ, τ, μ, π, α, β, γ
- Weyl scalars Ψ₀...Ψ₄
- Type D conditions: sets Ψ₀=Ψ₁=Ψ₃=Ψ₄=κ=σ=ν=λ=0

### Kerr Background
- Boyer-Lindquist coordinates, then EF/KS tetrads
- Kinnersley tetrad with spin coefficient verification
- Hyperboloidal compactification section

### Master Equation
- Uses Campanelli & Lousto d3, d4 operators (not Chandrasekhar D_n, L_n)
- d3[f] = δ†(f) + (3α + β† + 4π − τ†) f
- d4[f] = Δ(f) + (4μ + μ† + 3γ − γ†) f
- Teukolsky s=-2 as nested NP derivatives with Ψ₂ mass term

### Second-Order Status
- **NOT automated end-to-end**
- Provides algebraic identities for eliminating δ†Ψ₂, ΔΨ₂
- Explicit note: "do the second order perturbation by hand!"
- Metric reconstruction as coefficient matrix A_ul (CCK-style, not labeled as such)

### Lessons for Our Infrastructure
- Need separate .wl packages (not monolithic notebook)
- Should implement BOTH NP operator sets (Chandrasekhar D_n/L_n AND GHP thorn/edth)
- Verification should be automated (not just visual inspection)
- Second-order source should be fully symbolic and automated

---

## 2. BHPT/SpinWeightedSpheroidalHarmonics

### Two Methods for Eigenvalues
1. **Spectral (SphericalExpansion)**: Sparse tridiagonal matrix eigenvalue problem
   - Window of l indices, kHat/k2/kTilde2 functions
   - `nUp = Ceiling[Abs[3/2 γ]] + 5` for automatic truncation
   - Eigenvalue shift: λ = spectral_result - 2mγ + γ²

2. **Leaver**: Continued fraction + FindRoot
   - Initial seed from spectral method
   - Three-term recurrence α_n, β_n(A), γ_n
   - Custom CF convergent implementation (A_n/B_n iteration)
   - WorkingPrecision from Precision[γ]

### Harmonic Evaluation
- Spectral: eigenvector → sum of SpinWeightedSphericalHarmonicY
- Leaver: three-term recurrence for a_n, normalized series
- Exact (γ=0): uses built-in SpinWeightedSphericalHarmonicY

### Coding Patterns
- `BeginPackage` / `Private` / `EndPackage` standard
- Options with Method → Automatic | "Leaver" | "SphericalExpansion"
- Memoization: `fn[n_]:=fn[n]=...`
- Internal`InheritedBlock for Leaver series coefficients
- DownValues cleared after Leaver to limit memory leaks
- Series/N upvalues for lazy evaluation

### Tests
- `VerificationTest` in .wlt files
- Pre-computed reference data in .m files
- `withinRoundoff` helper for precision checks

---

## 3. BHPT/Teukolsky

### TeukolskyRadial.m — Radial Solutions
- **Method selection**: MachinePrecision → NumericalIntegration; else MST
- **Boundary conditions**: "In" (ingoing at horizon) or "Up" (outgoing at infinity)
- **Numerical integration**: NDSolve with StiffnessSwitching, MaxSteps→Infinity
- **MST**: Delegates to MST subpackage with 2ω as frequency parameter
- **Amplitude normalization**: All stored with Transmission = 1

### MST/MST.m — Mano-Suzuki-Takasugi Implementation
- Switched by `MST`$MasterFunction` ("Teukolsky" vs "ReggeWheeler")
- **In solution**: x = (r₊-r)/(2κ), series of ₂F₁ hypergeometric functions
- **Up solution**: ẑ = εr/2 - εr₋/2, series of confluent hypergeometric U
- **Coefficients f_n**: Sasaki-Tagoshi α,β,γ recurrence, memoized
- **Convergence**: |term| > 10^(-acc) + |res| 10^(-prec)
- **Amplitudes**: InTrans, UpTrans, InRef, InInc, UpRef, UpInc

### MST/RenormalizedAngularMomentum.m — ν Computation
- **Monodromy method** (default for inexact): confluent Heun monodromy
- **FindRoot**: cos(2πν) from series, then root finding
- **Series**: closed-form small-ω expansion
- Adaptive nmax via precision monitoring

### Key API
```mathematica
TeukolskyRadial[s, l, m, a, ω, Method→..., "BoundaryConditions"→"In"|"Up"]
```
Returns TeukolskyRadialFunction Association with:
- Radial solution evaluation
- Amplitudes (normalized with T=1)
- Eigenvalue λ, angular momentum ν

---

## 4. BHPT/QuasiNormalModes

### QNM Frequency Computation
- **Schwarzschild**: Leaver continued fraction + spectral initial guess (Chebyshev)
- **Kerr**: Coupled CF system for ω and A_lm
- **Convention**: lower-right quadrant (Re ω > 0, Im ω < 0)
- **Seeds**: Dolan-Ottewill (large l), Chebyshev spectral (general), eikonal (Kerr)

### API
```mathematica
QuasiNormalMode[s, l, m, n, a]  (* M=1 convention *)
```

---

## 5. BHPT/PerturbationEquations

### Structure
- xAct-based (xTensor 1.2.0)
- Symbolic expressions for Einstein tensor components
- Carter tetrad basis with BLS conversions

### Key Definitions
- `MasterTeukolskyplus2`, `MasterTeukolskyminus2`: scalar master fields
- `dGCarter`: 1st-order Einstein tensor (10+ components)
- `d2GCarter`, `d2RCarter`: 2nd-order (quadratic in h) with CInt coupling integrals
- `CInt[LI[l], LI[m], ...]`: angular coupling integral (→ 3j symbols)

### Lessons
- The symbolic 2nd-order expressions are MASSIVE (hundreds of KB per file)
- CInt coupling integrals map to numerical Wigner 3j symbols
- This is the bridge between symbolic derivation and numerical implementation

---

## 6. BHPT/SecondOrderSchwarzschild

### Pipeline Structure
1. Compute radial grid (Mathematica)
2. Solve 1st-order h1 in Lorenz gauge (C++, h1Lorenz)
3. Compute 2nd-order Ricci source (C++, SecondOrderRicci)
4. Orchestrate via generate_source.py

### Mode Coupling (C++)
```cpp
Coupling(lc, mc, sc, la, ma, sa, lb, mb, sb) = 
  sign * sqrt(...) * gsl_3j(...) * gsl_3j(...)
```
Product of two 3j symbols, spin-weight indices s ∈ {-2,-1,0,1,2}

### 10-Component BLS Basis
- Even parity: i ∈ {1,2,3,6,7} for even l+m
- Odd parity: i ∈ {4,5,8,9,10} for odd l+m

### Lessons for Kerr
- **Reusable**: file layout, OpenMP over (i,l,m), "pair of fields × mode sum"
- **Must replace**: Coupling function (spherical→spheroidal), f/f' potentials, R2_* algebra
- The BLS 10-component basis is Schwarzschild-specific

---

## 7. BHPT/MST (Standalone)

- Same code as Teukolsky/Kernel/MST/
- Shared upstream; MST`$MasterFunction switches Teukolsky vs ReggeWheeler
- One implementation, two physical masters

---

## 8. BHPT/MathematicaToolkitExamples

### Relevant Notebooks
- `Scalar_Self_Force.nb`: TeukolskyPointParticleMode usage pattern
- `SWSH_high_frequency.nb`: High-γ eigenvalue expansions
- `High_spin_fluxes.nb`: Near-extremal Kerr with SWSH

### Usage Patterns
- `<< Teukolsky\`` to load packages
- `TeukolskyPointParticleMode[s, l, m, orbit]["ExtendedHomogeneous"→"I"][r]`
- `SpinWeightedSpheroidalEigenvalue[s, l, m, γ]` with N[γ, 40] for precision
- Mode sum: Table over l, Sum over m with angular factors

### Precision in Practice
- 40-digit precision for near-extremal calculations
- N[value, 40] for spheroidal harmonic input
- Machine precision sufficient for basic self-force

---

## Cross-Cutting Patterns for Our Infrastructure

### Package Organization
- `BeginPackage["Name`"]` / `Begin["`Private`"]` / `End[]` / `EndPackage[]`
- Options pattern with Method → Automatic
- Association-based return values for complex objects
- Memoization with `f[n_]:=f[n]=...` and cleanup

### Precision Management
- `WorkingPrecision` option threading through
- Precision inference from input: `Precision[{a, ω}]`
- Machine precision → numerical methods; high precision → MST/series

### Testing
- `VerificationTest` in .wlt files
- Reference data in separate .m files
- `withinRoundoff` tolerance checks

### Simplification Strategy
- `Expand` for distribution
- `Collect[expr, vars]` for grouping
- `FullSimplify` with Assumptions for final results
- `Block` for temporary constraint application (vacuum, type D)
