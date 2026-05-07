(* Derive three-term recurrence for the "diagnostic convention" Leaver series *)
(* Convention: R = exp(Iωr) (r-rp)^{-Iσ} (r-rm)^{2Iω+Iσ} Σ aₙ ξⁿ *)
(* where ξ = (r-rp)/(r-rm), σ = (2ωrp - ma)/(rp-rm) *)
(*
   METHOD: ALGEBRAIC
   1. Express B(r), C(r) as explicit rational functions of r
   2. Substitute r in terms of ξ (r = rm + dr/(1-ξ))
   3. Use Together/Simplify to get exact rational functions of ξ
   4. Read off the recurrence from the polynomial coefficients
*)

ClearAll["Global`*"];
M = 1;

(* Symbolic parameters *)
diagRecurrenceSymbolic[omegaIn_, sIn_, lIn_, mIn_, aIn_, AlmIn_] := Module[
  {w, s, mm, a, Al, rp, rm, dr, sig,
   aE, bE, FpOvF, BfnR, CfnR, DeltaR, KR, VR,
   xi, rXi, BfnXi, CfnXi, BpXi, CpXi,
   coefGpp, coefGp, coefG, numGpp, numGp, numG,
   p0, p1, q0, q1, q2, cc0, cc1,
   alphaFn, betaFn, gammaFn},

  w = omegaIn; s = sIn; mm = mIn; a = aIn; Al = AlmIn;
  rp = 1 + Sqrt[1 - a^2];
  rm = 1 - Sqrt[1 - a^2];
  dr = rp - rm;
  sig = (2 w rp - mm a)/dr;

  aE = -I sig;
  bE = 2 I w + I sig;

  (* B(r) = 2Δ(F'/F) + (s+1)(2r-2) expressed as polynomial/rational *)
  (* F'/F = Iω + aE/(r-rp) + bE/(r-rm) *)
  (* 2Δ(F'/F) = 2(r-rp)(r-rm)Iω + 2aE(r-rm) + 2bE(r-rp) *)
  BfnR[r_] := 2 I w (r - rp)(r - rm) + 2 aE (r - rm) + 2 bE (r - rp) + (s + 1)(2 r - 2);

  (* C(r) = Δ(F''/F) + (s+1)(2r-2)(F'/F) + V *)
  (* Need to express Δ C(r) to avoid 1/Δ singularity *)
  (* Δ C(r) = Δ²(F''/F)/Δ... this doesn't help *)
  (* Instead: multiply the ODE by Δ to get Δ² y'' + Δ B y' + Δ C y = 0 *)
  (* Then change variables — but this changes the recurrence structure *)

  (* Better: compute C(r) algebraically *)
  (* C = Δ(F'/F)² - aE(r-rm)/(r-rp) - bE(r-rp)/(r-rm) *)
  (*   + (s+1)(2r-2)[Iω + aE/(r-rp) + bE/(r-rm)] *)
  (*   + [K² - 2is(r-1)K]/Δ + 4isωr + Al *)
  (*
     Group: C × (r-rp)(r-rm) = [Δ(F'/F)² × Δ - aE(r-rm)²-bE(r-rp)²
                                 + (s+1)(2r-2)[Iω Δ+aE(r-rm)+bE(r-rp)]
                                 + K²-2is(r-1)K + (4isωr+Al)Δ]
     = numerator polynomial / nothing
  *)

  DeltaR[r_] := (r - rp)(r - rm);
  KR[r_] := (r^2 + a^2) w - mm a;

  (* Compute Δ × C(r) as a polynomial *)
  (* Δ × C = (r-rp)(r-rm) × [(F'/F)² Δ - aE/(r-rp)² Δ - bE/(r-rm)² Δ] *)
  (*        + (s+1)(2r-2) × [(F'/F) Δ] *)
  (*        + K² - 2is(r-1)K + (4isωr + Al)(r-rp)(r-rm) *)

  (* (F'/F)² × Δ² = [Iω(r-rp)(r-rm) + aE(r-rm) + bE(r-rp)]² *)
  (* Δ × [-aE/(r-rp)² - bE/(r-rm)²] = -aE(r-rm)/(r-rp) - bE(r-rp)/(r-rm) *)

  (* So: (r-rp)(r-rm) × C = *)
  (*   [Iω(r-rp)(r-rm)+aE(r-rm)+bE(r-rp)]^2 / [(r-rp)(r-rm)] *)
  (*   - aE(r-rm)/(r-rp) - bE(r-rp)/(r-rm) *)
  (*   + (s+1)(2r-2)[Iω(r-rp)(r-rm)+aE(r-rm)+bE(r-rp)] / [(r-rp)(r-rm)] × [(r-rp)(r-rm)] *)
  (* Hmm this is getting circular *)

  (* Let me take a step back. The ODE for y in terms of r is: *)
  (* Δ y'' + B y' + C y = 0 *)
  (* After changing to ξ, this becomes: *)
  (* ξ(1-ξ)²/dr² × Δ × y''(ξ) + ... *)
  (* Actually: ξ(1-ξ)² g'' + [2ξ(1-ξ) - B (1-ξ)²/dr] g' + C × dr²/(?(1-ξ)²?) × g = 0 *)
  (* No, let me redo the variable change properly. *)

  (* The ODE Δ y'' + B y' + C y = 0 with r → ξ = (r-rp)/(r-rm): *)
  (* y'(r) = -(1-ξ)²/dr × g'(ξ) *)
  (* y''(r) = (1-ξ)⁴/dr² × g''(ξ) + 2(1-ξ)³/dr² × g'(ξ) *)
  (* Substituting: *)
  (* Δ [(1-ξ)⁴/dr² g'' + 2(1-ξ)³/dr² g'] + B [-(1-ξ)²/dr g'] + C g = 0 *)

  (* With Δ = dr² ξ/(1-ξ)²: *)
  (* dr²ξ/(1-ξ)² × (1-ξ)⁴/dr² g'' = ξ(1-ξ)² g'' *)
  (* dr²ξ/(1-ξ)² × 2(1-ξ)³/dr² g' = 2ξ(1-ξ) g' *)
  (* -B (1-ξ)²/dr g' *)
  (* C g *)

  (* So: ξ(1-ξ)² g'' + [2ξ(1-ξ) - B(1-ξ)²/dr] g' + C g = 0 *)

  (* Now I need B and C as functions of ξ. *)
  (* B(r) is a polynomial in r of degree 2 *)
  (* C(r) has terms with 1/(r-rp) and 1/(r-rm) *)

  (* Let me express (r-rp)(r-rm) C = "polynomial in r" *)
  (* Then C = polynomial / [(r-rp)(r-rm)] = polynomial / [dr² ξ/(1-ξ)²] *)
  (* = polynomial × (1-ξ)²/(dr² ξ) *)

  (* Let me compute Δ C algebraically: *)
  (* Δ C = Δ × [Δ (F'/F)² - aE Δ/(r-rp)² - bE Δ/(r-rm)²] *)
  (*     + Δ × (s+1)(2r-2)(F'/F) *)
  (*     + Δ V *)
  (* = Δ² (F'/F)² - aE (r-rm)(r-rp)/(r-rp)² × Δ/Δ × (r-rp)(r-rm)... *)

  (* OK let me just use Mathematica to do this symbolically. *)

  Module[{r, DC, BCfull, BXiFull, DeltaCXi, multp, ode, gppCoef, gpCoef, gCoef,
          expanded, polyG, polyGp, numer},

    (* B(r) as explicit polynomial *)
    BCfull = Expand[2 I w (r - rp)(r - rm) + 2 aE (r - rm) + 2 bE (r - rp) + (s + 1)(2 r - 2)];

    (* Δ C(r) as polynomial: need to expand carefully *)
    (* C = Δ(F''/F) + (s+1)(2r-2)(F'/F) + V *)
    (* (F'/F) = [Iω(r-rp)(r-rm) + aE(r-rm) + bE(r-rp)] / [(r-rp)(r-rm)] *)
    (* Δ(F'/F)² = [Iω(r-rp)(r-rm) + aE(r-rm) + bE(r-rp)]² / [(r-rp)(r-rm)] *)
    (* Δ[-aE/(r-rp)² - bE/(r-rm)²] = -aE(r-rm)/(r-rp) - bE(r-rp)/(r-rm) *)

    (* So C = [Iω Δ + aE(r-rm) + bE(r-rp)]²/Δ - aE(r-rm)/(r-rp) - bE(r-rp)/(r-rm) *)
    (*      + (s+1)(2r-2)[Iω + aE/(r-rp) + bE/(r-rm)] + V *)

    (* Δ C = [Iω Δ + aE(r-rm) + bE(r-rp)]² / 1 - aE(r-rm)² - bE(r-rp)² *)
    (*     + (s+1)(2r-2)[Iω Δ + aE(r-rm) + bE(r-rp)] *)
    (*     + K² - 2 I s (r-1) K + (4 I s w r + Al) Δ *)

    Module[{fNum},
      fNum = I w (r - rp)(r - rm) + aE (r - rm) + bE (r - rp);
      DC = Expand[
        fNum^2 - aE (r - rm)^2 - bE (r - rp)^2
        + (s + 1)(2 r - 2) fNum
        + KR[r]^2 - 2 I s (r - 1) KR[r] + (4 I s w r + Al)(r - rp)(r - rm)
      ];
    ];

    (* DC should be a polynomial in r. Let me verify by checking it's free of 1/(r-rp) etc. *)
    (* Now substitute r = rm + dr/(1-ξ): *)
    (* r - rp = dr ξ/(1-ξ), r - rm = dr/(1-ξ) *)
    (* r = rm + dr/(1-ξ) *)

    (* The ODE after change of variable is: *)
    (* ξ(1-ξ)² g'' + [2ξ(1-ξ) - B(1-ξ)²/dr] g' + C g = 0 *)
    (* C = DC / Δ = DC / [dr² ξ/(1-ξ)²] = DC (1-ξ)² / (dr² ξ) *)

    (* So the ODE becomes: *)
    (* ξ(1-ξ)² g'' + [2ξ(1-ξ) - B(1-ξ)²/dr] g' + DC (1-ξ)²/(dr² ξ) g = 0 *)

    (* Multiply by ξ to clear the 1/ξ: *)
    (* ξ²(1-ξ)² g'' + ξ[2ξ(1-ξ) - B(1-ξ)²/dr] g' + DC (1-ξ)²/dr² g = 0 *)

    (* This gives a 4-or-more-term recurrence because of ξ² g''. *)
    (* Instead, let's see if DC is divisible by ξ (i.e., DC vanishes at r=rp). *)

    (* At r=rp (ξ=0): fNum|_{r=rp} = aE(rp-rm) = aE dr *)
    (* DC|_{r=rp} = (aE dr)² - aE dr² - bE×0 + (s+1)(2rp-2)(aE dr) + K(rp)² - 2is(rp-1)K(rp) + 0 *)
    (* = aE² dr² - aE dr² + (s+1)(2rp-2) aE dr + K(rp)² - 2is(rp-1)K(rp) *)
    (* = aE(aE-1) dr² + (s+1)(2rp-2) aE dr + K(rp)[K(rp) - 2is(rp-1)] *)

    (* For this to vanish (so DC is divisible by (r-rp) ∝ ξ), we need a specific *)
    (* choice of aE. For the Leaver convention, aE = -1-s+Iω+Iσ, and this *)
    (* vanishing is guaranteed. For the diagnostic convention, aE = -Iσ, it may not. *)

    (* Let me check numerically... Actually, let me just proceed. *)
    (* If DC is NOT divisible by ξ, the equation has a 1/ξ term in the coefficient *)
    (* of g, which means we need a FOUR-term recurrence or the series has *)
    (* a non-integer indicial exponent. *)

    (* THE KEY INSIGHT: *)
    (* The diagnostic convention's prefactor exponent -Iσ at (r-rp) is NOT *)
    (* the indicial exponent of the Teukolsky equation at r=rp. *)
    (* The Leaver convention's exponent -1-s+Iω+Iσ IS the indicial exponent. *)
    (* This is why the Leaver convention gives a 3-term recurrence starting *)
    (* at n=0, while the diagnostic convention may give a different structure. *)

    (* But the diagnostic convention DOES work for Schwarzschild with a 3-term *)
    (* recurrence (schwAlpha/schwBeta/schwGamma). Let me check if DC|_{r=rp}=0 *)
    (* for Schwarzschild with aE = -Iσ = -2Iω. *)

    Print["=== Checking DC divisibility by (r-rp) ==="];
    Module[{DCatRp},
      DCatRp = DC /. r -> rp;
      DCatRp = Simplify[DCatRp];
      Print["  DC|_{r=rp} = ", DCatRp];
      Print["  Magnitude = ", Abs[N[DCatRp]]];
    ];

    (* If DC|_{r=rp} ≠ 0, we need to handle the non-standard structure. *)
    (* The Frobenius method with indicial exponent: *)
    (* At ξ=0, the equation ξ²(1-ξ)² g'' + ξ[...] g' + [DC(1-ξ)²/dr²] g = 0 *)
    (* has the indicial equation: *)
    (* ρ(ρ-1)×1 + ρ×q₀ + DC₀/dr² = 0 *)
    (* where q₀ is the constant term of the coefficient of g'/ξ *)
    (* and DC₀ = DC|_{r=rp}/dr² *)

    (* For the Leaver convention, DC₀=0 giving ρ=0 (trivial indicial exponent). *)
    (* For the diagnostic convention, DC₀≠0 giving a non-trivial ρ. *)

    (* IMPORTANT: This means the diagnostic convention's "Leaver series" *)
    (* actually starts with ξ^ρ × Σ aₙ ξⁿ, where ρ is determined by the *)
    (* indicial equation. For Schwarzschild, this ρ must turn out to be a *)
    (* non-negative integer for the series to work as a power series. *)

    (* Actually wait — the schwAlpha/schwBeta/schwGamma recurrence IS a *)
    (* standard three-term recurrence starting at n=0. This works because *)
    (* for Schwarzschild with aE=-2Iω, the coefficient of g at ξ=0 might *)
    (* actually vanish. Let me check. *)

    Print["\n=== Computing ODE structure in ξ ==="];

    Module[{rExpr, DCSub, BSub, u = 1 - xi,
            polyDC, polyB, degDC, degB,
            coefGfull, coefGpfull},

      rExpr = rm + dr/u;

      DCSub = DC /. r -> rExpr;
      BSub = BCfull /. r -> rExpr;

      DCSub = Together[DCSub];
      BSub = Together[BSub];

      Print["  B(ξ) = ", InputForm[Simplify[BSub]]];
      Print["  DC(ξ) (ΔC) = ", InputForm[Simplify[DCSub]]];

      (* Express DC and B with common denominator (1-ξ)^k *)
      (* B is a quadratic in r = rm + dr/(1-ξ), so B ∝ 1/(1-ξ)² *)
      (* DC involves r up to degree ~6 from K², so DC ∝ 1/(1-ξ)^N for some N *)

      (* The ODE: *)
      (* ξ(1-ξ)² g'' + [2ξ(1-ξ) - B(1-ξ)²/dr] g' + DC(1-ξ)²/(dr²ξ) g = 0 *)

      (* Let me compute each coefficient multiplied by (1-ξ)^p × ξ^q to clear denom *)
      (* and check the polynomial degrees *)

      (* Coefficient of g'': ξ(1-ξ)² — polynomial of degree 3 in ξ *)

      (* Coefficient of g': 2ξ(1-ξ) - B(1-ξ)²/dr *)
      (* B = polynomial of degree 2 in r, and r ~ 1/(1-ξ), so B ~ 1/(1-ξ)² *)
      (* B(1-ξ)²/dr is then a polynomial in ξ (the (1-ξ)² cancels the 1/(1-ξ)²) *)
      Module[{BtimesU2, BtimesU2Simplified},
        BtimesU2 = Expand[BSub u^2];
        BtimesU2Simplified = Together[BtimesU2];
        Print["\n  B(1-ξ)² = ", InputForm[Simplify[BtimesU2Simplified]]];
      ];

      (* Coefficient of g: DC(1-ξ)²/(dr²ξ) *)
      (* DC ~ polynomial in r of degree 4-6, and r ~ 1/(1-ξ) *)
      (* So DC ~ 1/(1-ξ)^k for some k *)
      (* DC(1-ξ)² ~ 1/(1-ξ)^{k-2} *)
      (* For this to be ∝ ξ × polynomial (to cancel the 1/ξ), we need DC to *)
      (* have a factor of ξ, i.e., DC|_{ξ=0} = DC|_{r=rp} = 0 *)
      Module[{DCU2, DCU2Simplified},
        DCU2 = Expand[DCSub u^2];
        DCU2Simplified = Together[DCU2];
        Print["\n  DC(1-ξ)² = ", InputForm[Simplify[DCU2Simplified]]];
      ];
    ];
  ];

  <|"note" -> "See printed output"|>
];

(* ============================================================ *)
(* PART 2: Test with Schwarzschild *)
(* ============================================================ *)

Print["============================================"];
Print["Schwarzschild a=0, s=2, l=2"];
Print["============================================\n"];

Module[{w = 374/1000 - 89/1000 I, Alm = 0},
  diagRecurrenceSymbolic[w, 2, 2, 2, 0, Alm];
];

Print["\n=== Done ==="];
