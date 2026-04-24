# Validation Notes

## Test Suite Results

All packages validated through unit tests and integration tests.

### Unit Tests (65 total)
- `test_kerr_geometry.wl`: 13/13 — Kerr metric, horizons, Schwarzschild limits, determinant
- `test_newman_penrose.wl`: 22/22 — Tetrad normalization, spin coefficients, commutation relations
- `test_teukolsky.wl`: 8/8 — Angular eigenvalues, radial operator, Leaver coefficients, X_L factor
- `test_harmonics.wl`: 10/10 — Eigenvalues, normalization, orthogonality, eth/ethbar, parity
- `test_hertz.wl`: 12/12 — All metric/Weyl scalar functions evaluate; Schwarzschild limit consistency

### Integration Tests (20 total)
- Schwarzschild pipeline: h_ll, h_mm, h_lm, Ψ₄, Ψ₂ all finite
- Kerr (a=0.5) pipeline: h_ll, h_mm, h_lm, Ψ₄, Ψ₂, Ψ₃ all finite
- Kerr(a=0) = Schwarzschild: Ψ₂ consistent at multiple points (relative error < 10⁻⁶)
- Kerr(a=0) = Schwarzschild: h_ll, h_mm consistent at multiple points
- Angular eigenvalues: match l(l+1) - s(s+1) for s=±2, l=2,3,4
- (--) channel vanishing: verified analytically (Weyl scalars contain only ω, not -ω̄)

## Known Limitations

1. **Leaver's method QNM frequency finder**: Recurrence coefficients are implemented but the continued fraction solver for finding QNM frequencies needs convention verification against published values. This is deferred to the actual derivation sessions where high-precision QNM frequencies will be needed.

2. **Spheroidal harmonics**: Only spherical harmonics (aω=0 limit) are fully implemented. Spin-weighted spheroidal harmonics for Kerr (aω≠0) will need spectral methods or series expansion — to be implemented during derivation work.

3. **Numerical precision**: Tests use default machine precision. For the actual derivations, arbitrary precision (`SetPrecision`, `$MinPrecision`) will be needed, especially for:
   - QNM frequency computation via continued fractions
   - Leaver series coefficient ratios at high order
   - Near-horizon evaluations where Δ → 0

4. **Test functions vs physical solutions**: Integration tests use generic test functions (polynomials × exponentials), not actual QNM radial functions. Full physical validation requires working Leaver solver.

## Numerical Precision Requirements (Estimated)

| Calculation | Precision Needed |
|-------------|-----------------|
| QNM frequency (l=2) | ~20 digits |
| Leaver coefficients (n<50) | ~30 digits |
| Leaver coefficients (n>100) | ~50+ digits |
| Metric reconstruction | Machine precision sufficient for testing |
| Second-order source | ~20 digits (products of first-order quantities) |

## Conventions Verified

- Boyer-Lindquist metric: signature (+, -, -, -)
- g_tφ component: positive (corrected from initial implementation)
- Kinnersley tetrad: l·n = 1, m·m̄ = -1, all others zero
- NP spin coefficients: match Chandrasekhar's conventions
- Chandrasekhar operators: D_n, D_n†, L_n†, L_n — commutation relations verified numerically at 12 digits
- Eth operator spin weights: Ψ̄_ORG has spin weight -2, so ð_{-2} then ð_{-1}
- Angular eigenvalue: λ = l(l+1) - s(s+1) at aω=0
