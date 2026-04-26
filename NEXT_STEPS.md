# Next Steps: Roadmap for Derivation Work

## Phase 1: Second-Order Source Term Infrastructure

### 1.1 Source Term Package
- Create `packages/SourceTerm.wl`
- Implement the four angular building blocks A₁–A₄ (Paper I Eq. 42)
- Implement radial coefficient functions for each building block
- Implement mode coupling channels (++, +−, −+)
- Note: R_{−−} = 0 in ORG (Paper II)

### 1.2 Angular Projection
- Implement angular projection integrals ∫ ₛY* × (angular building block) sinθ dθ
- Use Gauss-Legendre quadrature for efficiency
- Handle products of spin-weighted harmonics via Clebsch-Gordan coefficients where possible

### 1.3 Radial Source Assembly
- Combine radial coefficients with angular projections to form Q(r)
- Implement iterative D†₂ⁿ R evaluation at grid points
- Validate asymptotic behavior at r → ∞ and r → r₊

## Phase 2: Second-Order Teukolsky Equation

### 2.1 Radial Green's Function
- Implement the Green's function for the radial Teukolsky equation
- Use ingoing/outgoing homogeneous solutions as basis
- Handle the Wronskian normalization

### 2.2 Mode-by-Mode Solution
- For each output mode (l', m'), integrate the source against the Green's function
- Compute the excitation factor C_{l'm'ω'} = ∫ G(r,r') S(r') dr'
- Validate against known second-order results (Paper II)

### 2.3 Asymptotic Extraction
- Extract [r Ψ₄⁽²⁾]∞ from the asymptotic behavior of the solution
- Compute energy flux and angular momentum flux

## Phase 3: Validation Against Known Results

### 3.1 Schwarzschild l=2 Validation
- Compare with Paper II's explicit results for l=m=2 in Schwarzschild
- Check specific values of the excitation coefficient

### 3.2 Kerr Validation
- Extend to Kerr with a=0.5 and a=0.7
- Compare with Paper III (2508.13294) results where available

## Phase 4: Third-Order Extension

### 4.1 Third-Order Source Structure
- Analyze the structure of S₄⁽³⁾ — involves products of first and second-order quantities
- Identify which new building blocks are needed beyond the second-order ones
- Design the computational strategy (many more coupling channels)

### 4.2 Implementation
- Extend SourceTerm.wl or create SourceTerm3.wl
- Handle the much larger number of terms in the third-order source

## Infrastructure Improvements (Ongoing)

### High Priority
- [ ] Kerr QNM solver (or robust wrapper around BHPT package)
- [ ] Numerical integration infrastructure for source terms
- [ ] Memoization framework for expensive repeated computations
- [ ] Precision management for near-horizon evaluations

### Medium Priority
- [ ] Kerr angular eigenvalue solver (beyond BHPT wrapper)
- [ ] Notebook templates for derivation sessions
- [ ] Automated regression testing on git push

### Low Priority
- [ ] Parallelization of mode-sum computations
- [ ] HDF5 or similar output format for large datasets
- [ ] Visualization utilities for radial/angular functions
