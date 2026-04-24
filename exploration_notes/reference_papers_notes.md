# Reference Papers Notes

## 1. Green, Hollands, Zimmerman (2019) — arXiv:1908.09095
**"Teukolsky formalism for nonlinear Kerr perturbations"**
CQG 37 (2020) 075001

### Core Contribution
Provides the most general and rigorous framework for treating nonlinear metric perturbations of Kerr in a Teukolsky setting.

### Key Decomposition (Theorem 4)
For the sourced linearized Einstein equation E h = T:
```
h_ab = (Lie_xi g)_ab + g_dot_ab + x_ab + Re(S† Φ)_ab
```
Where:
- `Lie_xi g`: pure gauge (irrelevant)
- `g_dot`: zero mode (infinitesimal change in M, a)
- `x_ab`: corrector tensor (determined by ODEs along outgoing null geodesics)
- `S† Φ`: Hertz potential piece, Φ satisfies adjoint Teukolsky O† Φ = η

### The 4-Step Algorithm (Section 6 Summary)
1. **Step 1**: Solve 3 sequential ODEs along l^a orbits for corrector x_{mm̄}, x_{nm}, x_{nn} from T_{ll}, T_{ml}, T_{nl}
2. **Step 2**: Solve ODE for source η from T_{mm}, x_{mm̄}, x_{nm}
3. **Step 3**: Solve adjoint Teukolsky O† Φ = η (separable!)
4. **Step 4**: Reconstruct h = x + Re(S† Φ)

### Operator Relations
- **Teukolsky-Wald identity**: O T = S E
- **Adjoint form**: T† O† = E S†
- O is the Teukolsky wave operator (Eq. 2.11)
- S extracts Ψ₀ from metric perturbation (Eq. 2.8)
- T extracts Ψ₀ more symmetrically (Eq. 2.9)
- S† reconstructs metric from Hertz potential (Eq. 2.16)

### Nonlinear Extension (Section 5)
At each order n > 1:
```
E h^(n) = T^(n)
```
where T^(n) is built from h^(1), ..., h^(n-1). Same decomposition applies iteratively!
The full metric becomes:
```
g = g^(0) + Σ_n {g^(n) + Re(S† Φ^(n))} + Σ_{n≥2} x^(n)
```
with O† Φ^(n) = η^(n).

### For Our Project
This provides the theoretical backbone but uses GHP formalism (thorn, edth operators).
Paper I (Ma & Yang 2401.15516) uses a different but equivalent NP approach with 
Chandrasekhar operators D_n, L_n. Both lead to the same physical content.

---

## 2. Campanelli & Lousto (1998) — gr-qc/9811019
**"Second order gauge invariant gravitational perturbations of a Kerr black hole"**
PRD 59, 124022 (1999)

### Key Result
- Proved that a gauge-invariant combination Ψ_I (2nd-order Ψ₄ + quadratic correction)
  obeys **T Ψ_I = S** with the SAME Teukolsky operator T as linear theory.
- Paradigm: 2nd order = homogeneous Teukolsky + known source from linear theory.
- Used NP formalism directly, with operators d3, d4 (in Ripley's notation).

---

## 3. Loutrel, Ripley, Giorgi, Pretorius (2020) — arXiv:2008.11770
**"Second Order Perturbations of Kerr Black Holes: Reconstruction of the Metric"**
PRD 103, 104017 (2021)

### Key Contribution
- Derives equations for 2nd-order perturbations on Kerr
- **Hertz-free metric reconstruction**: reconstructs 1st-order metric from Ψ₄ WITHOUT Hertz potentials
- Provides the analytic prerequisite for the numerical pipeline

---

## 4. Ripley, Loutrel, Giorgi, Pretorius (2020) — arXiv:2010.00162
**"Numerical computation of second order vacuum perturbations of Kerr black holes"**
PRD 103, 104018 (2021)

### Key Contribution
- Working numerical code for 2nd-order vacuum Kerr perturbations
- Pipeline: Ψ₄^(1) → metric → Ψ₄^(2)
- Examples at a=0.7 and a=0.998 (near-extremal)
- Companion to the formalism.nb in the Ripley repo we studied

---

## 5. Ori (2003) — gr-qc/0207045
**"Reconstruction of inhomogeneous metric perturbations and electromagnetic four-potential in Kerr"**
PRD 67, 124010 (2003)

### Key Result
- Extended Chrzanowski's reconstruction to the INHOMOGENEOUS case
- Stage 1: vacuum modes from Weyl Ψ₀ 
- Stage 2: sourced case: potential Ψ from modes of T_{αβ}
- Enables metric reconstruction with sources (particles, matter)

---

## 6. Sasaki & Tagoshi (2003) — gr-qc/0306120
**"Analytic Black Hole Perturbation Approach to Gravitational Radiation"**
Living Reviews in Relativity 6, 6 (2003)

### MST Method (Section 4)
The Mano-Suzuki-Takasugi method provides exact analytic solutions:

**Two series representations:**
1. **Hypergeometric series** (converges near horizon):
   R^in = e^{iεκx} (-x)^{-s-i(ε+τ)/2} (1-x)^{i(ε-τ)/2} Σ_n a_n F(n+ν+1-iτ, -n-ν-iτ; 1-s-iε-iτ; x)
   
2. **Coulomb wave function series** (converges at infinity):
   R^in = e^{iz} (-2iz)^{ν-s} Σ_n (-1)^n b_n F(-n-ν+iε-s, -n-ν-iε+s; -2n-2ν; z)

**Key parameter ν** (renormalized angular momentum):
- Determined by requiring convergence of both series
- Involves continued fraction equations
- Reduces to l in the Schwarzschild/low-frequency limit

**Eigenvalue expansion** for small aω:
λ = l(l+1) - s(s+1) + aω λ₁ + (aω)² λ₂ + ...

### For Our Infrastructure
The MST method is implemented in the BHPT Teukolsky package.
We should provide utility functions for:
- Computing ν (renormalized angular momentum)
- Computing angular eigenvalues
- Assembling series solutions
- Computing amplitudes (transmission, reflection)

---

## 7. Pound, Wardell, Warburton, Miller (2020) — arXiv:1908.07419
**"Second-order self-force calculation of gravitational binding energy"**
PRL 124, 021101 (2020)

### Relevance
- First complete implementation of 2nd-order self-force (Schwarzschild)
- Demonstrates the computational pipeline for O(μ²) corrections
- For Kerr, same physical order but uses Teukolsky + reconstruction
- Shows the end goal for self-force applications of our infrastructure

---

## 8. Teukolsky (1973) — Not on arXiv
**"Perturbations of a Rotating Black Hole. I. Fundamental Equations"**
ApJ 185, 635 (1973)

### Foundation
- Original derivation of decoupled, separable wave equations for Kerr perturbations
- NP formalism → master equation for Ψ₀, Ψ₄ with spin weight s
- The Teukolsky equation is the LINEAR operator; everything at 2nd order builds on this

---

## 9. Chrzanowski (1975)
**"Vector Potential and Metric Perturbations of a Rotating Black Hole"**
PRD 11, 2042 (1975)

### Key Result
- Metric reconstruction from Teukolsky scalars using Hertz potential
- Sets up the CCK (Chrzanowski-Cohen-Kegeles) pipeline
- HOMOGENEOUS only; inhomogeneous extension by Ori (2003)

---

## 10. Leaver (1985)
**"An Analytic Representation for the Quasi-Normal Modes of Kerr Black Holes"**
Proc. R. Soc. Lond. A 402 (1985)

### Key Method
- Continued fraction / Jaffé-type expansion for QNM frequencies
- Three-term recurrence for series coefficients
- QNM condition: simultaneous convergence of series at horizon and infinity
- Implemented in BHPT QuasiNormalModes package
