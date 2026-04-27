# Plan 5: Second-Order Teukolsky Equation Development

## Goal
Implement the second-order Teukolsky equation source term S₄⁽²⁾ from Paper I. This is the core physics package that assembles the quadratic source from first-order quantities (Hertz potential, Weyl scalars, spin coefficients) developed in Plan 4.

**This plan produces:** `packages/SourceTerm.wl` — the package that constructs S₄⁽²⁾ and its angular projection Q(r).

---

## Execution Mode

**CONTINUOUS EXECUTION:** Complete all tasks sequentially.

**TERM-BY-TERM:** The source term has ~65 individual terms across A₁–A₄. Build it incrementally — verify each group of terms before moving to the next. Never try to write all terms at once.

**CHANNEL-AWARE:** The source involves multiple frequency channels. Focus on the (++) channel first (this is what Paper I primarily computes), then extend to other channels.

---

## Prerequisites

- Plans 1-4 completed: all packages pass tests
- HertzPotential.wl: provides physical QNM Hertz potential, Weyl scalars, spin coefficients
- TeukolskyRadial.wl: provides D†₂ⁿR evaluation
- ModeCoupling.wl: provides angular projections
- Knowledge files: `second_order_source.md`, `cck_reconstruction.md`

### On Session Start
1. Read `STATE.md`
2. Run `bash scripts/run_test.sh`
3. Re-read `knowledge/physics/second_order_source.md` and Paper I Section 4
4. Resume from first incomplete task

---

## Anti-Patterns

### AP1: Writing All A₁ Terms at Once
**BAD:** Transcribing all 18 terms of A₁ from Paper I in one block.
**GOOD:** Build A₁ in groups of 3-4 terms. After each group, evaluate numerically and check for infinities or unexpected behavior.

### AP2: Ignoring the Channel Approximation
**BAD:** Including all spin coefficient perturbations without checking which channel they belong to.
**GOOD:** Clearly separate terms by frequency channel. For (++) channel: β⁽¹⁾ ≈ τ⁽¹⁾ ≈ 0.

### AP3: Skipping Schwarzschild Intermediate Checks
**BAD:** Implementing the full Kerr source and testing only at the end.
**GOOD:** After implementing each A_k, test at a=0 where A₃=A₄=0 and the result is simpler.

---

## Milestones

### M1: Source Term Structure and A₁ Coefficient

**Goal:** Implement the A₁ radial coefficient (18 terms) from Paper I Eq. 37.

#### T1.1: Re-read Paper I Section 4 and Eq. 37-40
- Read Paper I Eqs. 37-40 (A₁–A₄ definitions) very carefully
- Note which terms involve which powers of D†₂ⁿR
- Note which terms have Γ or Γ̄ prefactors
- Take structured notes: for each term, record (coefficient, D†₂ⁿR factor, D†₂ᵐR factor, Γ power, Γ̄ power)
- **Deliverable:** Structured term list in `knowledge/physics/source_term_details.md`

#### T1.2: Implement A₁ (First Group: terms 1-6)
- In `packages/SourceTerm.wl`:
  - `SourceA1[R, DdagR, ..., r, theta, omega, m, a]` → A₁(r,θ)
  - Arguments: pre-computed R and its D†₂ⁿ derivatives (n=0..5)
  - First implement terms 1-6 of Paper I Eq. 37
- **Test:** Evaluate at (r=5, θ=π/3, a=0) with Leaver R; check finite and real (A₁ should have definite reality properties)

#### T1.3: Implement A₁ (Remaining terms 7-18)
- Add remaining terms of A₁
- **Test:**
  - Schwarzschild: evaluate at r=3, 5, 10
  - Check scaling: A₁ should behave as O(r^p) for some p at large r
  - Kerr a=0.5: evaluate, check finite

#### T1.4: Validate A₁ Against Schwarzschild Appendix D
- Paper I Appendix D gives explicit Q(r) for Schwarzschild l_L=2, l_Q=4
- The Schwarzschild Q(r) involves specific combinations of R and D†₂ⁿR
- Compute A₁ contribution to Q(r) and compare term structure with Appendix D
- **Test:** Numerical comparison at r=5

#### M1 Quality Gate
- [ ] All 18 terms of A₁ implemented
- [ ] Schwarzschild evaluation produces finite values at 3 test radii
- [ ] Kerr evaluation produces finite values at 1 test point
- [ ] Term structure consistent with Appendix D

---

### M2: A₂, A₃, A₄ Coefficients

**Goal:** Implement the remaining three radial coefficients.

#### T2.1: Implement A₂ (18 terms, Paper I Eq. 38)
- Same pattern as A₁ but involves D†₂⁶R (one higher derivative)
- `SourceA2[R, DdagR, ..., r, theta, omega, m, a]`
- **Test:**
  - Schwarzschild: evaluate at r=3, 5, 10
  - Compare contribution to Q(r) with Appendix D

#### T2.2: Implement A₃ (20 terms, Paper I Eq. 39)
- `SourceA3[R, DdagR, ..., r, theta, omega, m, a]`
- Contains explicit `a sinθ` factor
- **Test:**
  - Schwarzschild: must be identically 0 (contains a factor)
  - Kerr a=0.5: evaluate, check finite
  - Kerr a=0: verify numerically → 0

#### T2.3: Implement A₄ (9 terms, Paper I Eq. 40)
- `SourceA4[R, DdagR, ..., r, theta, omega, m, a]`
- Smallest coefficient (9 terms), vanishes at a=0
- **Test:**
  - Schwarzschild: identically 0
  - Kerr: finite at test point

#### T2.4: Combined Source Sanity Checks
- Evaluate full source prefactor 2Γ̄⁴Σ S₄⁽²⁾ × 16/Δ⁶ at test points
- Schwarzschild: only A₁ and A₂ contribute
- Kerr: all four contribute
- Check relative magnitudes of A₁–A₄ contributions
- **Test:**
  - Schwarzschild: |A₁ contribution| and |A₂ contribution| are same order of magnitude
  - Kerr a=0.5: |A₃|, |A₄| smaller than |A₁|, |A₂| (they are spin corrections)

#### M2 Quality Gate
- [ ] All four coefficients A₁–A₄ implemented
- [ ] A₃ = A₄ = 0 at a=0 verified
- [ ] Relative magnitudes physically reasonable
- [ ] Schwarzschild validation against Appendix D

---

### M3: Source Assembly and Angular Projection

**Goal:** Combine A₁–A₄ with angular building blocks and project onto angular basis to get Q(r).

#### T3.1: Implement Source Assembly
- In `SourceTerm.wl`:
  - `AssembleSource[l, m, n, a, r, theta]` → 2Γ̄⁴Σ S₄⁽²⁾ × 16/Δ⁶ at given (r,θ)
  - Internally: compute R and D†₂ⁿR, then A₁–A₄, then combine with angular building blocks
  - Formula: A₁[L†₂S]² + A₂[S·L†₁L†₂S] + A₃[3iasinθ·S·L†₂S] + A₄[asinθ·S]²
- **Test:**
  - Evaluate at (r=5, θ=π/3, a=0): finite, complex
  - Evaluate at (r=5, θ=π/3, a=0.5): finite, complex
  - Symmetry: source should have definite behavior under θ → π−θ for given (l,m)

#### T3.2: Implement Angular Projection to Q(r)
- In `SourceTerm.wl`:
  - `ProjectedSource[l_L, m_L, l_Q, a, r]` → Q(r) at given r
  - Q(r) = ∫₀^π [AssembleSource × _{-2}S_{l_Q,2m_L}(θ)] sinθ dθ / ⟨S_{l_Q}|S_{l_Q}⟩
  - Uses NIntegrate for the angular integral
  - For Schwarzschild: optionally use analytical coupling via Wigner 3j
- **Test:**
  - Schwarzschild l_L=2, l_Q=4: compute Q(r) at r=3, 5, 10
  - Compare with Paper I Appendix D explicit formula (or Table I related values)
  - Check: Q(r) ~ O(r²) at large r (Paper I prediction)

#### T3.3: Implement Channel Classification
- `SourceTermChannel[l1, m1, n1, l2, m2, n2, channel, a, r, theta]`
- channels: "++", "+-", "-+", "--"
- For "++": source ∝ Ψ̄_ORG², frequency = 2ω
- For "--": verify R_{--} = 0 (Paper II result)
- **Test:**
  - (++) channel: produces nonzero Q(r) for Schwarzschild
  - (--) channel: Q(r) = 0 (or numerically negligible)
  - (+−) channel: produces nonzero Q(r) with different frequency

#### T3.4: Validate Against Paper I Appendix D (Schwarzschild l_L=2, l_Q=4)
- This is the definitive validation
- Paper I Appendix D gives an explicit rational polynomial form for Q(r)
- Compare our computed Q(r) at r = 3, 4, 5, 6, 7, 8, 10, 15, 20
- Agreement should be to at least 10^-6
- If disagreement: debug term by term
- **Deliverable:** Validation script `tests/test_source_term.wl`

#### M3 Quality Gate
- [ ] Source assembled for Schwarzschild and Kerr
- [ ] Q(r) computed and matches Paper I Appendix D for Schwarzschild l_L=2, l_Q=4
- [ ] Channel classification implemented, R_{--}=0 verified
- [ ] Q(r) ~ O(r²) asymptotic behavior confirmed

---

### M4: Multiple Mode Channels

**Goal:** Extend the source computation to multiple parent-child mode combinations.

#### T4.1: Schwarzschild l_L=2 → l_Q=2
- Compute Q(r) for the l_Q=2 child mode (same parent l_L=2)
- This tests a different angular coupling channel
- Compare with Paper I if data available

#### T4.2: Schwarzschild l_L=2 → l_Q=6
- Compute Q(r) for l_Q=6 (next allowed channel)
- Should be smaller than l_Q=4 (higher multipole)

#### T4.3: Kerr l_L=2 → l_Q=4, a=0.5
- Full Kerr source computation including A₃, A₄
- Angular projection uses spheroidal harmonics
- Compare Q(r) magnitude with Schwarzschild case

#### T4.4: Summary and Documentation
- Document all computed Q(r) values in a reference table
- Update `knowledge/physics/second_order_source.md` with implementation results
- Note any discrepancies or open issues

#### M4 Quality Gate
- [ ] At least 3 different (l_L, l_Q) channels computed for Schwarzschild
- [ ] At least 1 Kerr channel computed
- [ ] Results documented with comparison to Paper I where possible
- [ ] All tests pass

---

## Task Execution Rules

1. **One task at a time.** Complete fully before moving on.
2. **Term-by-term validation.** Build A₁–A₄ incrementally, testing after each group.
3. **Paper I is the reference.** Every result must be compared with Paper I expectations.
4. **Schwarzschild first.** Complete full Schwarzschild pipeline before Kerr.
5. **Channel awareness.** Always know which frequency channel you're computing.
6. **Document surprises.** Sign errors, unexpected zeros, precision issues — all recorded.
7. **Keep existing tests.** Never break previous test suites.
