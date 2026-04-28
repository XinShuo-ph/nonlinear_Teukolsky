# Next Steps: Roadmap

## Status: Plans 1-7 COMPLETE

All second-order Teukolsky derivations have been reproduced:
- |ξ₄₄| = 0.137 (Schwarzschild, complex contour method)
- R^total = 0.1534 (multi-channel, Paper II)
- 563+ total verification checks pass
- See `derivations/validation_report.md` for details

## Immediate: Plan 8 — Numerical Reproduction

### 8.1 Schwarzschild Excitation Factor Table
- Reproduce Paper I Table I: ξ for various (l_L, l_Q) combinations
- Currently verified: (220)×(220)→(4,4), |ξ|=0.137
- Need: (220)→(5,4), (220)→(6,4), etc.

### 8.2 Kerr Excitation Factor vs Spin
- Paper I Figure 3: ξ_{44} vs spin χ
- Compute at χ = 0, 0.1, 0.3, 0.5, 0.7, 0.9
- Compare trend with Paper I/II curves

### 8.3 Multi-Channel Kerr Results
- Compute R_{++} and compare with Paper II fitting formulas
- Verify spin dependence for (220+)×(220+)→(4,4)

### 8.4 Paper I Figures
- Reproduce contour convergence plot (Figure 2)
- Reproduce angular projection plots

## Future: Third-Order Extension (Paper III phenomena)

### Requirements (from Plan 7 M6 analysis)
1. **Third-order source S⁽³⁾**: Cubic products of h⁽¹⁾ plus h⁽¹⁾×h⁽²⁾ products
2. **Second-order metric reconstruction**: Extends CCK to second order (open research problem)
3. **Angular coupling**: Racah W-coefficients replace 3j symbols
4. **Numerical precision**: Likely requires even higher working precision
5. **Physical target**: Anti-damping instability (exponential growth rate ∝ A²)

### Specific Phenomena to Target
- Four-mode coupling: O(ψ) = S⁽³⁾(ψ₁,ψ₂,ψ₃) with ω₁+ω₂=0 → anti-damping
- Inverse energy cascade: 3ω → 2ω → ω
- Spatial cascade: energy flows to lower l (larger scales)
- Growth rate ∝ A_i², saturation amplitude ∝ A_i⁴

## Infrastructure Improvements (if needed for Plan 8)

### May be needed
- [ ] Kerr QNM at high spin (a > 0.7): precision management
- [ ] Parallelization: compute multiple (l_Q, m_Q) simultaneously
- [ ] Table/figure generation utilities

### Completed ✓
- [x] High-precision QNM frequency computation
- [x] Manual Leaver coefficient computation at arbitrary precision
- [x] Complex contour integration (NDSolve at wp=200)
- [x] Source term angular projection
- [x] Excitation factor normalization (2√(2π))
