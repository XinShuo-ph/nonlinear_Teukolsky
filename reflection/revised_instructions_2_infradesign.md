# Plan 2 REVISED: Infrastructure Design for Second-Order Teukolsky Reproduction

## Changes from Original

**Added:**
- M0: Read reference code FIRST (paper authors' notebook, BHPT Teukolsky MST)
- M1 now requires precision measurement of BHPT QNMs and identification of the precision gap
- M4 now requires a full precision budget analysis before prototyping the contour
- M5 now requires high-precision QNM prototyping as a design deliverable

**Removed:**
- Over-reliance on "Schwarzschild first, Kerr later" — the hard problem (Kerr precision) must be confronted in the design phase

---

## Goal
Investigate the computational requirements of the three papers in detail, prototype key algorithmic ingredients, and design the package architecture. **Critically: identify and prototype solutions for the precision bottleneck that makes Kerr computation qualitatively harder than Schwarzschild.**

---

## Execution Mode

**CONTINUOUS EXECUTION:** Do NOT pause between tasks or milestones.

**PROTOTYPE-DRIVEN DESIGN:** Every design decision must be backed by a working `wolframscript` prototype.

**HARDEST PROBLEM FIRST:** The high-precision Kerr QNM problem must be confronted in this plan, not deferred.

---

## Anti-Patterns

### AP1: Designing Without Prototyping
Same as original.

### AP2: Over-Designing
Same as original.

### AP3: Ignoring BHPT Reference
Same as original.

### AP4 (NEW): Deferring the Hard Problem
**BAD:** "We'll figure out Kerr precision later in Plan 6."
**GOOD:** Measure the precision gap NOW. Prototype a solution NOW. If it can't be solved, the rest of the plans need redesigning.

### AP5 (NEW): SetPrecision Cargo Cult
**BAD:** `SetPrecision[machineNumber, 200]` and proceeding as if 200 digits are available.
**GOOD:** Track actual Precision[] of every intermediate result. Understand that SetPrecision inflates but does not create precision.

---

## Milestones

### M0 (NEW): Read Reference Implementations

**Goal:** Before writing any code, study how the paper authors and BHPT toolkit actually do these computations.

#### T0.1: Read the Paper Authors' Notebook
- Open and study `refs/2nd-order-teuk-derivations/formalism.nb`
- Document: What QNM precision do they use? What algorithm? What contour parameters?
- Document: Do they use MST, Leaver, or something else for R(r)?
- **Deliverable:** Notes in `knowledge/physics/author_methods.md`

#### T0.2: Study BHPT Teukolsky Package
- Read `refs/Teukolsky/Kernel/TeukolskyRadial.m` (especially the MST section)
- Read `refs/Teukolsky/Kernel/MST/MST.m` and `RenormalizedAngularMomentum.m`
- Understand: How does the MST method achieve arbitrary precision?
- Run a test: compute R(r) at r=5 for s=-2, l=2, m=2, a=0.5 at WorkingPrecision->100
- **Deliverable:** Notes in `knowledge/wolfram/bhpt_teukolsky_capabilities.md`

#### T0.3: Study BHPT QuasiNormalModes at High Precision
- Read `refs/QuasiNormalModes/QuasiNormalModes.m` fully
- Determine: Can it compute Kerr QNMs at arbitrary precision?
- If not: what is its precision ceiling?
- Run: `QuasiNormalMode[2, 2, 2, 0, 0.5]` and measure `Precision[result]`
- **Deliverable:** Documented precision limits of all available QNM methods

#### M0 Quality Gate
- [ ] Paper authors' algorithm understood and documented
- [ ] BHPT MST method understood (how it achieves arbitrary precision)
- [ ] Precision limits of BHPT QNM package documented
- [ ] Decision framework for "what precision is available for Kerr?"

---

### M1: Kerr QNM and Radial Function Evaluation (REVISED)

**Goal:** Same as original PLUS: measure the precision of available Kerr QNM frequencies and determine if they are sufficient.

#### T1.1-T1.3: Same as original

#### T1.4 (REVISED): Precision Gap Analysis
- Compute Schwarzschild QNM from `LeaverQNM` — measure Precision[]
- Compute Kerr QNM (a=0.5) from BHPT — measure Precision[]
- Load `tests/qnm_hp_value.m` — measure Precision[] (should be ~254)
- **KEY TEST:** Compute Leaver coefficients via FORWARD recurrence using:
  - Machine-precision ω (from BHPT): check |sum(a_n)| at n=100, 200
  - High-precision ω (from qnm_hp_value.m): check |sum(a_n)| at n=100, 200
  - Document: at what n does the forward recurrence diverge for each precision?
- **Deliverable:** Precision gap document: "Schwarzschild: X digits. Kerr: Y digits. Gap: X-Y digits."

#### T1.5 (NEW): Prototype Backward Leaver Recurrence
- Implement backward recurrence (Gautschi algorithm): start from a_N = 0, a_{N-1} = 1, recurse backwards
- Test with Schwarzschild: backward at machine precision vs forward at wp=200
- Test with Kerr a=0.5: verify backward gives convergent |sum(a_n)|
- Document: backward recurrence is stable but limited to input precision
- **Deliverable:** Working backward Leaver prototype

#### T1.6 (NEW): Prototype High-Precision Kerr QNM
- Based on M0 findings, attempt ONE of:
  a. Newton-Raphson on coupled Leaver CFs at WorkingPrecision->100
  b. BHPT Teukolsky MST pathway to extract ω at high precision
  c. Adiabatic continuation from HP Schwarzschild QNM with wp->100
- If it works: great, document the method
- If it fails: document WHY and what's needed
- **Deliverable:** Either working HP Kerr QNM prototype or documented failure analysis

#### M1 Quality Gate (REVISED)
- [ ] Kerr QNM frequencies computed for at least 5 spin values
- [ ] **Precision of each QNM frequency explicitly measured and documented**
- [ ] **Forward Leaver divergence demonstrated at machine precision**
- [ ] **Backward Leaver stability demonstrated**
- [ ] **High-precision Kerr QNM attempted, result documented (success or failure analysis)**

---

### M2: Angular Function and Mode Coupling Prototyping

Same as original. No major changes needed.

---

### M3: D†₂ⁿR Computation and Source Term Prototyping (REVISED)

#### T3.1-T3.3: Same as original

#### T3.5 (NEW): Precision Loss Through D†₂ⁿR Chain
- Compute D†₂ⁿR for n=0,1,...,6 at r=5 using:
  - Machine-precision ω: measure Precision[result] at each n
  - High-precision ω (Schwarzschild): measure Precision[result] at each n
- Document: how many digits does each D† application lose?
- **Deliverable:** Table "n vs effective precision of D†₂ⁿR"

#### T3.6 (NEW): Source Q(r) at Complex r
- Compute Q(r) at r = 3 - 5i (a point on the actual contour)
- This is the ACTUAL use case — not real r
- Verify: Leaver series converges at this complex r
- Verify: D†₂ⁿR is well-behaved at complex r
- **Deliverable:** Working complex-r source evaluation

---

### M4: Complex Contour Solver Prototyping (REVISED)

#### T4.1-T4.3: Same as original

#### T4.5 (NEW): Precision Budget for Contour Method
Before designing the solver, compute:
1. For contour depth yMax: growth factor = exp(2|ω|×|yMax|)
2. Digits consumed by growth: log₁₀(growth factor)
3. Digits consumed by D†₂⁶: ~12 (from M3 measurement)
4. Digits consumed by NDSolve: ~3-5
5. Total digits needed = digits_for_answer + sum_of_losses
6. **Therefore: minimum ω precision = total digits needed**

Present this as a table:
| yMax | Growth digits | D† digits | NDSolve digits | Min ω precision for 3-digit ξ |
|------|--------------|-----------|----------------|------------------------------|

**Deliverable:** `knowledge/physics/precision_budget.md`

#### T4.6 (NEW): Design Decision — How to Get High-Precision Kerr QNM
Based on ALL findings from M0-M4, decide:
- Can we get 50+ digit Kerr QNMs? How?
- If yes: what algorithm (MST extraction, Newton on CF, adiabatic continuation)?
- If no: can we redesign the solver to work with 15-digit QNMs? (e.g., shallow contours, regularization)
- **This is the critical design decision of the entire project.**
- **Deliverable:** Decision documented in `design/api_design.md` (Precision Strategy section)

---

### M5: API Design Document (REVISED)

Same as original, with one addition:

#### T5.5 (NEW): Precision Strategy Section
- Document the minimum precision requirements at each pipeline stage
- Document which functions accept WorkingPrecision options
- Document how high-precision QNMs will be obtained for Kerr
- This section must be reviewed against M4's precision budget

---

## Task Execution Rules

1-6: Same as original.

7. (NEW) **Measure precision, don't assume it.** Every intermediate result should have its `Precision[]` checked and documented.
8. (NEW) **Confront the hardest problem early.** If high-precision Kerr QNMs can't be obtained, the project architecture must change — find this out in Plan 2, not Plan 8.
9. (NEW) **Read reference code before building.** M0 is not optional. The paper authors' notebook likely reveals their precision strategy and algorithm. Load it, run it, learn from it. Do NOT skip this to "save time."
10. (NEW) **Test every prototype against an independent reference.** When prototyping Leaver coefficients, compare against BHPT's output (not just "it returns a number"). When prototyping D†₂ⁿR, compare against symbolic computation at one point.
11. (NEW) **Kill zombie Wolfram processes.** Before every `wolframscript` invocation, run `pkill -f WolframKernel 2>/dev/null; sleep 2`. The license allows one kernel; zombie processes cause silent failures.

## Debugging Rules (Mandatory for All Prototyping)

See `reflection/10_debugging_methodology_rules.md` for full details. Key rules for Plan 2:

- **Rule 2 (Component Reference Testing)**: Every prototype must be tested against an independent reference. For Leaver coefficients, the reference is BHPT. For QNM frequencies, the reference is the pre-computed 254-digit value.
- **Rule 3 (Measure Precision)**: Print `Precision[]` at every stage. This is HOW you perform the precision gap analysis.
- **Rule 5 (Read Reference Code)**: This IS M0. Do not skip.
- **Rule 9 (Log Expected vs Actual)**: Every prototype output must be printed alongside the expected value and the ratio/error.
