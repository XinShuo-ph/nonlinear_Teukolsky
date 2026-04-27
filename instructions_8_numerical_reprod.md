# Plan 8: Numerical Results Reproduction

## Goal
Reproduce all numerical results and figures from Papers I, II, and III using the fully validated infrastructure from Plans 1-7. This is the final validation that the entire pipeline is correct.

**This plan produces:** Numerical tables, comparison plots, and a final accuracy report.

---

## Execution Mode

**CONTINUOUS EXECUTION:** Complete all tasks sequentially.

**QUANTITATIVE ACCURACY:** This plan demands quantitative agreement with published values. "Qualitatively similar" is not sufficient — numbers must match to documented precision.

**SYSTEMATIC:** Sweep parameter space methodically. Don't skip intermediate spin values.

---

## Prerequisites

- Plans 1-7 completed: all derivations verified, solver produces correct Schwarzschild results
- Papers available for reference values (Table I, Figures)
- Plotting infrastructure: Mathematica's `ListPlot`, `Export`

### On Session Start
1. Read `STATE.md`
2. Run `bash scripts/run_test.sh`
3. Check which numerical results are still pending
4. Resume from first incomplete task

---

## Milestones

### M1: Paper I Table I — Schwarzschild Excitation Factors

**Goal:** Reproduce Table I of Paper I completely.

#### T1.1: Compute All Schwarzschild Excitation Factors from Table I
- Paper I Table I lists ξ for various (l_L, m_L, n_L, l_Q) combinations
- Compute each entry using `SecondOrderExcitationFactor`
- Parameters: a=0, M=1
- Modes from Table I (at minimum):
  - (l=2, m=2, n=0) → l_Q = 2, 4
  - (l=3, m=2, n=0) → l_Q = 2, 4, 6
  - (l=2, m=2, n=1) → l_Q = 2, 4
- Record: our value, Paper I value, relative error
- **Deliverable:** `results/table1_reproduction.md`

#### T1.2: Analyze Discrepancies
- For any entry with relative error > 5%:
  - Diagnose: which step introduces the error?
  - Is it Q(r) computation, ODE solution, or asymptotic extraction?
  - Document root cause
- **Test:** All entries match to < 10% relative error (goal: < 5%)

#### T1.3: Create Comparison Table
- Format: | Mode | l_Q | Paper I | Our Value | Rel. Error |
- Export to `results/table1_comparison.md`

#### M1 Quality Gate
- [ ] All Table I entries computed
- [ ] Relative error < 10% for all entries (target: < 5%)
- [ ] Discrepancies diagnosed and documented
- [ ] Comparison table created

---

### M2: Paper I Figures — Spin Dependence

**Goal:** Reproduce the key figures showing excitation factor dependence on spin.

#### T2.1: Reproduce Figure 3 (ξ_{l_Q,m_Q} vs Spin)
- Compute ξ for (l=2, m=2, n=0) → l_Q=4 at:
  a = 0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99
- Plot ξ vs a and compare with Paper I Figure 3
- **Deliverable:** `results/fig3_xi_vs_spin.wl` (computation + plot)
- Export plot: `results/fig3_xi_vs_spin.pdf`

#### T2.2: Reproduce Figure 3 — Additional Channels
- Same computation for l_Q = 2, 5, 6
- l_Q=5: should be zero at a=0 and grow with spin
- l_Q=2: compare with Paper I

#### T2.3: Reproduce Figure 4 (Angular Overlap vs Spin)
- Paper I shows that angular projection integrals capture the spin dependence
- Compute the angular overlap integrals at each spin value
- Compare with ξ trend
- **Deliverable:** `results/fig4_angular_overlap.wl`

#### T2.4: Contour Parameters Study (Figure 2)
- Paper I Figure 2 shows contour geometry
- If using complex contour method: study dependence on contour parameters
- If using Green's function: study dependence on grid resolution
- **Deliverable:** `results/fig2_contour_study.wl`

#### M2 Quality Gate
- [ ] ξ vs spin computed for l_Q=4 at 12+ spin values
- [ ] Additional channels computed
- [ ] Plots generated and visually match Paper I figures
- [ ] Angular overlap trend matches ξ trend

---

### M3: Paper II Results — Multi-Channel and Total Excitation

**Goal:** Reproduce Paper II's numerical results for the total excitation factor.

#### T3.1: Compute All Four Channels for Schwarzschild
- For (l=2, m=2, n=0)² → (l_Q=4, m_Q=4):
  - R_{++}: already computed
  - R_{+−}: compute
  - R_{−+}: compute (should equal R_{+−} for equal parent modes)
  - R_{−−}: verify = 0
- Compute R^total = R_{++} + (−1)^{l₂}R_{+−} + (−1)^{l₁}R_{−+}
- Compare with Paper II: R^total ≈ 0.1534

#### T3.2: Compute Total Excitation Factor vs Spin
- R^total at a = 0, 0.3, 0.5, 0.7, 0.9
- Compare with Paper II Table/Figures
- **Deliverable:** `results/paper2_total_excitation.wl`

#### T3.3: Mixed Parent Modes (if Paper II provides data)
- Some Paper II results involve different parent modes: (l₁,m₁) ≠ (l₂,m₂)
- Compute if reference data available
- This tests the generality of our mode coupling infrastructure

#### T3.4: Detectability SNR Estimate
- Paper II Table II gives SNR estimates for various detectors
- Using our excitation factors, verify the order-of-magnitude SNR
- This doesn't require detector modeling — just ξ × amplitude scaling
- **Deliverable:** `results/paper2_snr_estimates.md`

#### M3 Quality Gate
- [ ] All four channels computed for Schwarzschild
- [ ] R^total matches Paper II to < 10%
- [ ] Spin dependence of R^total computed
- [ ] At least basic SNR comparison

---

### M4: Paper III Connections (Perturbative Regime)

**Goal:** Compare perturbative predictions with Paper III's NR results where applicable.

#### T4.1: Identify Comparable Quantities
- Paper III's "three-mode interaction" maps to our quadratic QNM computation
- Identify specific coupling values or growth rates that can be compared
- The l=6 injection → quadratic l=12 coupling should be computable

#### T4.2: Compute Relevant Excitation Factors
- If Paper III provides specific quadratic coupling amplitudes:
  - Set up the corresponding parent mode parameters
  - Compute ξ using our solver
  - Compare

#### T4.3: Document Limitations
- Paper III goes to third and fourth order — beyond our current scope
- Document what would be needed for full Paper III reproduction
- This feeds into third-order Teukolsky extension planning

#### M4 Quality Gate
- [ ] Comparable quantities identified
- [ ] At least one quantitative comparison attempted
- [ ] Limitations documented

---

### M5: Convergence and Error Analysis

**Goal:** Systematic study of numerical accuracy and error sources.

#### T5.1: Leaver Series Convergence
- For each computed ξ: how many Leaver coefficients are needed?
- Plot |aₙ| vs n for several spin values
- Identify if near-extremal (a→1) requires more terms
- **Deliverable:** `results/leaver_convergence.wl`

#### T5.2: Radial Grid Convergence
- For the ODE solver: how many grid points are needed?
- Richardson extrapolation: compute at N and 2N grid points, estimate error
- **Deliverable:** `results/grid_convergence.wl`

#### T5.3: Angular Projection Convergence
- How many angular grid points for NIntegrate?
- Is l_max truncation affecting results?
- **Deliverable:** `results/angular_convergence.wl`

#### T5.4: Error Budget
- For the primary result (Schwarzschild ξ_{44}):
  - Leaver truncation error
  - ODE solver error
  - Angular projection error
  - Total error estimate
- **Deliverable:** `results/error_budget.md`

#### M5 Quality Gate
- [ ] Convergence studied for all three sources of error
- [ ] Error budget established
- [ ] Near-extremal challenges documented

---

### M6: Final Report and Archiving

**Goal:** Create a comprehensive final report and ensure reproducibility.

#### T6.1: Create Final Results Table
- `results/final_results.md`: all computed excitation factors with error estimates
- Organized by: Paper I Table I, Paper I Figures, Paper II results

#### T6.2: Create Reproduction Scripts
- `scripts/reproduce_table1.wl`: one-command reproduction of Table I
- `scripts/reproduce_fig3.wl`: one-command reproduction of Figure 3
- Each script should be standalone (loads packages, runs computation, outputs results)

#### T6.3: Write Accuracy Summary
- Overall: what fraction of results match to < 5%?
- What are the largest discrepancies and why?
- What would improve accuracy? (higher precision, better contour, more Leaver terms)

#### T6.4: Update Project Documentation
- Update `STATE.md` with final status
- Update `NEXT_STEPS.md` with third-order extension specifics
- Update `WORKFLOW.md` with reproduction instructions
- Final `bash scripts/run_test.sh` — all tests must pass

#### T6.5: Final Git Commit
- Clean commit with all results, scripts, and documentation
- Tag: `v1.0-second-order-reproduction`

#### M6 Quality Gate
- [ ] Final results table complete
- [ ] Reproduction scripts are standalone and runnable
- [ ] Accuracy summary written
- [ ] All documentation updated
- [ ] Final commit tagged

---

## Task Execution Rules

1. **Quantitative, not qualitative.** Numbers must match, not just trends.
2. **Record everything.** Every computed value goes into `results/`.
3. **Compare systematically.** Don't cherry-pick agreements.
4. **Document failures.** If a value doesn't match, explain why.
5. **Reproducible scripts.** Every result must be reproducible from a standalone script.
6. **Convergence before accuracy.** Prove convergence before trusting a number.
7. **Keep existing tests.** Never break the test suite.
