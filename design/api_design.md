# API Design Document

## 1. QNM Frequency Strategy

### Decision: Hybrid — Adiabatic continuation using BHPT internals

**Problem:** The BHPT `QuasiNormalModes` package uses eikonal approximation for Kerr initial guesses. This fails at moderate spins (a > 0.35) due to poor initial guess quality — the solver converges to the wrong mode.

**Solution:** Use BHPT's internal continued fraction functions (`Leaver31`, `Leaver31ang`) with our own adiabatic continuation from a=0:
1. Schwarzschild QNM from BHPT (or our `LeaverQNM`): ω₀, A_{lm,0}
2. Step in a: Δa = a_target / N_steps
3. At each step: use previous (ω, A_{lm}) as `FindRoot` initial guess
4. Coupled system: 4 equations (Re/Im of radial CF + angular CF = 0), 4 unknowns (Re/Im ω + Re/Im A_{lm})

**Verified:** Isospectrality s=±2 confirmed to 10^-15 at a=0.3, 0.7. Correct monotonic Re[ω] increase with spin for prograde modes.

**API:**
```mathematica
KerrQNMFrequency[s, l, m, a, n] → Complex ω
KerrAngularEigenvalue[s, l, m, aomega] → Real λ  (via BHPT SWSH package)
```

**Dependencies:** BHPT `QuasiNormalModes` (for internal CF functions), BHPT `SpinWeightedSpheroidalHarmonics` (for eigenvalues)

**Performance:** ~3-5 seconds per call at a=0.7 with 30 adiabatic steps. Memoize results.

---

## 2. Radial Function Strategy

### Decision: Our own Leaver series evaluator

**Problem:** BHPT Teukolsky package has missing dependencies (`KerrGeodesics`) and complex loading requirements. The MST method is sophisticated but overkill for our needs.

**Solution:** Implement direct Leaver series evaluation:
1. Compute Leaver coefficients {aₙ} from Paper I's three-term recurrence
2. Evaluate R(r) = prefactor × Σ aₙ ((r-r₊)/(r-r₋))^n
3. Derivatives via automatic differentiation of the series

**Verified:** Converges in ~50 terms at r=5 for both Schwarzschild and Kerr (a=0.5). nMax=100 is safe; nMax=150 provides no improvement (machine precision reached).

**API:**
```mathematica
LeaverCoefficients[s, l, m, omega, a, lambda, nMax] → List
LeaverRadialFunction[s, l, m, omega, a, lambda, r, nMax] → Complex
DdagChainR[n, s, l, m, omega, a, lambda, r, nMax] → Complex  (* D†₂ⁿ R(r) *)
```

**Precision notes:**
- Machine precision sufficient for r ≥ 3 (outside horizon at r₊ ~ 1 + √(1-a²))
- Near-horizon (r < r₊ + 0.1): may need arbitrary precision (30 digits)
- The convergence radius is |x_L| < 1 where x_L = (r-r₊)/(r-r₋); always satisfied for r > r₊

---

## 3. Angular Function Strategy

### Decision: Wrap BHPT SpinWeightedSpheroidalHarmonics

**Problem:** Spheroidal harmonics for Kerr are needed for angular projections. Computing them from scratch is non-trivial.

**Solution:** BHPT `SpinWeightedSpheroidalHarmonics` package loads successfully and provides:
- `SpinWeightedSpheroidalEigenvalue[s, l, m, aω]` — works correctly
- `SpinWeightedSpheroidalHarmonicS[s, l, m, aω, θ]` — need to verify numerical evaluation

For Schwarzschild (aω=0): fall back to our `SWSHYlmTheta` via WignerD.

**API:**
```mathematica
SpheroidalHarmonicS[s, l, m, aomega, theta] → Complex
SpheroidalEigenvalue[s, l, m, aomega] → Real
```

---

## 4. Package Hierarchy (Revised from Plan 1)

```
KerrGeometry.wl          (standalone, existing — extend with GammaBarExpand)
    ↓
NewmanPenrose.wl         (depends on KerrGeometry, existing — no changes needed)
    ↓
SpinWeightedHarmonics.wl (standalone, existing)
    ↓
KerrQNM.wl               (NEW — wraps BHPT with adiabatic continuation)
    ↓
TeukolskyEquation.wl     (existing — extend AngularEigenvalue to use KerrQNM)
    ↓
TeukolskyRadial.wl       (NEW — Leaver series evaluator, DdagChainR)
    ↓
HertzPotential.wl        (existing — extend to full Kerr using TeukolskyRadial)
    ↓
ModeCoupling.wl           (NEW — angular projections, Wigner 3j, building blocks)
    ↓
SourceTerm.wl             (NEW — A₁–A₄, source assembly, Q(r))
    ↓
RadialSolver.wl           (NEW — Green's function, NDSolve, asymptotic extraction)
    ↓
SecondOrderSolver.wl      (NEW — top-level pipeline orchestration)
```

### New packages needed:
1. **KerrQNM.wl** — Kerr QNM frequencies via adiabatic continuation
2. **TeukolskyRadial.wl** — Leaver series evaluation, DdagChainR
3. **ModeCoupling.wl** — Angular projections, building blocks, coupling coefficients
4. **SourceTerm.wl** — A₁–A₄, source assembly, Q(r)
5. **RadialSolver.wl** — Sourced radial ODE solver
6. **SecondOrderSolver.wl** — Top-level pipeline

### Existing packages to extend:
- **KerrGeometry.wl** — add `GammaBarExpand` for Γ/Γ̄ polynomial expansion
- **TeukolskyEquation.wl** — improve `AngularEigenvalue` to use `KerrQNM`
- **HertzPotential.wl** — full Kerr Weyl scalar reconstruction with actual QNM solutions

---

## 5. Data Flow for Full Pipeline

```
Input: (l, m, n, a) parent mode
    │
    ├── KerrQNM → ω, A_{lm}
    │
    ├── TeukolskyRadial → R(r), D†₂ⁿR (n=0..6)
    │
    ├── SpinWeightedHarmonics → S(θ), L†_n S(θ)
    │
    ├── ModeCoupling → Angular building blocks [L†₂S]², etc.
    │
    ├── SourceTerm → A₁–A₄(r) + angular blocks → AssembleSource(r,θ)
    │
    ├── ModeCoupling → Angular projection: ∫ Source × S_{l_Q} sinθ dθ → Q(r)
    │
    ├── RadialSolver → Solve [Δ D†_{-1}D_0 - 12iωr - λ] R⁽²⁾ = Q(r)
    │
    └── RadialSolver → Extract [rΨ₄⁽²⁾]^∞ → ξ = [rΨ₄⁽²⁾]^∞ / ([rΨ₄⁽¹⁾]^∞)²
```

---

## 6. Testing Strategy

| Step | Cross-validation |
|------|-----------------|
| QNM ω | BHPT package (a=0), Berti tables (Kerr), isospectrality (s=±2) |
| R(r) | BHPT Teukolsky (if loadable), convergence (nMax), boundary behavior |
| D†₂ⁿR | Ψ₄ recovery check: (1/32)(Δ⁴/Γ̄⁴) D†₂⁴R = known Ψ₄ |
| Source S₄⁽²⁾ | Paper I Appendix D (Schwarzschild l_L=2, l_Q=4) |
| Q(r) | Asymptotic Q ~ O(r²), Appendix D polynomial |
| R⁽²⁾(r) | Residual: substitute back into ODE, check |R_esidue| < 10⁻⁶ |
| ξ | Paper I Table I (Schwarzschild), Paper I Figure 3 (Kerr spin dependence) |

---

*Document created: Plan 2, M1, T1.4*
*Last updated: [during Plan 2 execution]*
