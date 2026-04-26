# Session State Tracker

## Current Session
- **Date**: [FILL IN]
- **Branch**: `second_trial`
- **Goal**: [FILL IN]
- **Status**: [in_progress / blocked / completed]

## Infrastructure Status
| Component | Status | Tests | Notes |
|-----------|--------|-------|-------|
| KerrGeometry.wl | ✅ Ready | 19/19 | All Schwarzschild/Kerr limits verified |
| NewmanPenrose.wl | ✅ Ready | 39/39 | Tetrad, spin coefficients, Chandrasekhar ops, commutations |
| SpinWeightedHarmonics.wl | ✅ Ready | 88/88 | WignerD-based, eth/ethbar verified |
| TeukolskyEquation.wl | ✅ Ready | 16/16 | Radial ops, Leaver CF, QNM finder (Schwarzschild) |
| HertzPotential.wl | ✅ Ready | 12/12 | CCK reconstruction, Schwarzschild & Kerr formulas |
| Integration tests | ✅ Pass | 11/11 | End-to-end pipeline, BHPT cross-validation |

## Convention Summary
- Signature: (+−−−)
- Tetrad: Kinnersley, l·n = 1, m·m̄ = −1
- sYlm: `(-1)^m √((2l+1)/(4π)) WignerD[{l,-s,m}, 0, θ, 0]`
- EthOp: `ð f = f' - m cscθ f - s cotθ f` (sign differs from Paper I: our ð = −Paper_I_ð)
- Eigenvalue: λ = l(l+1) - s(s+1) at aω = 0 (BHPT convention)
- QNMs: 4th quadrant (Re[ω] > 0, Im[ω] < 0), M = 1

## Known Limitations
- Kerr QNM finder not implemented (use BHPT QuasiNormalModes package)
- AngularEigenvalue for finite aω falls back to BHPT SWSH package (load path hardcoded)
- Leaver CF has benign `munfl` warnings from spectral initial guess
- Source term infrastructure (S₄⁽²⁾) not yet implemented

## Work Log
<!-- Append entries as work progresses -->
```
[DATE] - [DESCRIPTION]
```
