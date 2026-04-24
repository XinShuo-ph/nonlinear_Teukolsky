# Key References for Nonlinear Teukolsky Project

## Tier 1: Foundational (must deeply understand)

### Teukolsky (1973) — Original Teukolsky Equation
- arXiv: N/A (predates arXiv)
- "Perturbations of a Rotating Black Hole. I. Fundamental Equations"
- Defines the master equation for perturbations of Kerr BH
- Separation of radial and angular equations
- The T operator in Eq. 17 of Paper I

### Chandrasekhar (1985) — The Mathematical Theory of Black Holes
- Book, Chapter 8 is most relevant
- Defines the D_n, D_n†, L_n†, L_n operators
- Commutation relations (Eq. 12 in Paper I)
- Comprehensive NP formalism reference

### Chrzanowski (1975) — Metric Reconstruction
- PRD 11, 2042
- "Vector potential and metric perturbations of a rotating black hole"
- Introduces metric reconstruction from Hertz potential in radiation gauges
- Formulas for h_ll, h_mm̄, h_lm̄ from Hertz potential (Eq. 23 in Paper I)

### Kegeles & Cohen (1979) — CCK Formalism
- PRD 19, 1641
- "Constructive procedure for perturbations of spacetimes"
- Completes the CCK approach with Cohen's earlier work

### Wald (1978) — Construction of Solutions
- PRL 41, 203
- Proves viability of the Hertz potential approach

### Campanelli & Lousto (1998) — Second-order Teukolsky
- arXiv: gr-qc/9811019
- "Second order gauge invariant gravitational perturbations of a Kerr black hole"
- Original derivation of the second-order Teukolsky equation
- ORG properties: ν¹=γ¹=μ¹=0, directional derivatives

### Green, Hollands, Zimmerman (2019) — Nonlinear Kerr Perturbations
- arXiv: 1908.09095
- "Teukolsky formalism for nonlinear Kerr perturbations"
- Extended CCK to presence of matter sources
- "Reduced second-order Teukolsky equation" used in Paper II

### Leaver (1985) — Analytic QNM Representation
- "An analytic representation for the quasi-normal modes of Kerr black holes"
- Three-term recurrence relation
- Leaver's method for computing QNM frequencies and wavefunctions
- Foundation for all numerical computation in this project

## Tier 2: Important Computational References

### Ori (2003) — Metric Reconstruction in Kerr
- arXiv: gr-qc/0207045
- PRD 67, 124010
- Homogeneous Hertz potential solution form
- Important for understanding the structure of CCK reconstruction

### Ripley & Loutrel et al. (2020) — Numerical 2nd Order Kerr
- arXiv: 2010.00162
- Alternative to CCK: solve differential equations directly for metric reconstruction
- Hyperboloidal approach
- Companion paper: Loutrel et al. (arXiv: 2008.11770)

### Nakano & Ioka (2007) — Schwarzschild QQNMs
- arXiv: 0708.0450
- Second-order Zerilli formalism for Schwarzschild
- Excitation factors for even-parity perturbations
- Comparison baseline for Paper I's results

### Whiting & Price (2005) — Metric Reconstruction from Weyl Scalars
- "Metric reconstruction from Weyl scalars"
- Class. Quant. Grav. 22, 15
- Relates Hertz potential to Ψ₀ and Ψ₄

### Keidl et al. (2006, 2010)
- Detailed CCK reconstruction formulas in both radiation gauges
- Eq. 97 in Keidl (2006) for Ψ₂ in IRG (Paper I simplifies the ORG version)

## Tier 3: Supporting References

### Leaver (1986) — Complex Contour Technique
- Proposed integration along contours in complex-r domain
- Used in Paper I for shooting method

### Teukolsky & Starobinsky (1974) — Teukolsky-Starobinsky Relation
- Connects s=+2 and s=-2 solutions
- Ensures consistency between Hertz potential and Ψ₄

### Yang et al. (2014) — Parametric Coupling
- arXiv: 1311.3380
- Parametric coupling between QNMs
- Transient instability of near-extremal Kerr
- Bi-linear form on complex contour

### Green & Hollands (2022) — QNM Orthogonality
- arXiv: 2210.15935
- "Conserved current" bi-linear form for Teukolsky
- QNM orthogonality proof

### Ripley (2022) — Hyperboloidal Separation
- Separation technique for Teukolsky on hyperboloidal slicing
- Used as basis for Paper II's numerical code

### Berti et al. (2009) — QNM Review
- arXiv: 0905.2975
- Comprehensive review of QNMs
- Reference tables for QNM frequencies

### Stein (2019) — qnm Python Package
- QNM frequency computation
- Used in Paper I for linear mode frequencies

## Code References

### Black Hole Perturbation Toolkit (bhptoolkit.org)
- SpinWeightedSpheroidalHarmonics: angular functions
- Teukolsky: radial solutions via MST method
- QuasiNormalModes: QNM frequency finder
- PerturbationEquations: Schwarzschild perturbation equations

### Ripley — 2nd-order-teuk-derivations
- Mathematica notebook with full CCK reconstruction in hyperboloidal coordinates
- Most directly relevant code reference

### SecondOrderSchwarzschild
- First-order Lorenz gauge metric for Schwarzschild
- Second-order Ricci tensor computation
- C++ + Mathematica workflow

## References to Trace Further (Tier 1 depth 2)

From Chandrasekhar:
- Penrose & Rindler (1984) — Spinors and Space-time (GHP formalism)
- Newman & Penrose (1962) — Original NP formalism paper

From Green et al. (2019):
- Pound (2012) — Second-order self-force
- Merlin et al. (2016) — Completion problem for metric reconstruction

From Campanelli & Lousto (1998):
- Gleiser et al. (1995) — Second-order RWZ formalism
