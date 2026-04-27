(* Derive the Leaver recurrence from the standard Teukolsky equation symbolically.
   Determine which prefactor gives the BHPT α, δ, γ coefficients. *)

M = 1;

(* === The ansatz: R(r) = e^{iωr} (r-2M)^c r^d Σ a_n u^n with u = (r-2M)/r === *)
(* We substitute into the standard form Teukolsky equation and derive the recurrence. *)

(* Standard form for s=+2: *)
(* Δ^{-2} d/dr(Δ³ dR/dr) + [(K²-4i(r-1)K)/Δ + 8iωr + λ] R = 0 *)
(* where Δ = r(r-2), K = ωr² *)

Print["=== Deriving Leaver recurrence from Teukolsky equation ==="];
Print["Ansatz: R = exp(iωr) (r-2)^c r^d Σ a_n [(r-2)/r]^n"];
Print["Equation: Δ^{-2} d/dr(Δ³ R') + V R = 0"];
Print["Standard V = (K²-2is(r-M)K)/Δ + 4isωr + λ"];

(* Use symbolic variables *)
Module[{r, omega, s = 2, lambda, c, d,
        delta, K, V, u, R, dR, ddR, f, eq,
        coeff0, coeff1, coeff2, lhs},

  delta = r (r - 2);
  K = omega r^2;

  (* Step 1: Write R in terms of u = (r-2)/r *)
  (* R = Exp[I omega r] (r-2)^c r^d Sum[a[n] u^n, n->0..inf] *)
  (* For a single term: R_n = Exp[I omega r] (r-2)^c r^d ((r-2)/r)^n *)
  (* = Exp[I omega r] (r-2)^{c+n} r^{d-n} *)

  (* The operator Δ^{-2}d/dr(Δ³dR/dr) + V R applied to a single term: *)
  (* R_n = Exp[I omega r] (r-2)^{c+n} r^{d-n} *)

  f[n_] := Exp[I omega r] (r - 2)^(c + n) r^(d - n);

  (* Apply the standard form operator *)
  dR[n_] := D[f[n], r];
  ddR[n_] := D[delta^3 dR[n], r];

  V = (K^2 - 2 I s (r - 1) K)/delta + 4 I s omega r + lambda;

  (* Full operator applied to f[n] *)
  eq[n_] := delta^(-2) ddR[n] + V f[n] // ExpandAll;

  (* Near the horizon: factor out Exp[I omega r] (r-2)^{c+n-2} r^{d-n} *)
  (* The recurrence connects a_n with a_{n-1} and a_{n+1} *)
  (* So we need to express eq[n] in terms of f[n-1], f[n], f[n+1] *)

  (* Instead: express eq[n] = alpha_coeff * f[n+1] + beta_coeff * f[n] + gamma_coeff * f[n-1] *)
  (* Since f[n+1]/f[n] = (r-2)/r = u, and f[n-1]/f[n] = r/(r-2) = 1/u *)

  (* Let's compute eq[n] / f[n] and express in powers of u = (r-2)/r and 1/u *)
  Print["\nComputing operator applied to f[n] = e^{iωr}(r-2)^{c+n} r^{d-n}..."];

  Module[{ratio, simplified, collected},
    ratio = eq[n] / f[n] // FullSimplify;
    Print["eq[n]/f[n] = ", ratio // Short];

    (* Substitute specific s=2, lambda=0 for clarity *)
    ratio = ratio /. {lambda -> 0};

    (* Express r in terms of u: r = 2/(1-u), but this makes things complex. *)
    (* Instead: multiply/divide by (r-2) and r to extract u terms *)
    (* u = (r-2)/r, so (r-2) = u r, and r = 2/(1-u) *)

    (* Let's just evaluate numerically at a specific omega and check *)
    Print["\n=== Numerical check at ω = 0.374-0.089i, r=5 ==="];
    Module[{omv = 0.37367168441804166 - 0.08896231568893422 I, rv = 5.0,
            cVals = {{-2 - 2 I (0.37367168441804166 - 0.08896231568893422 I), 2 I (0.37367168441804166 - 0.08896231568893422 I)},
                     {-2 - 4 I (0.37367168441804166 - 0.08896231568893422 I), 4 I (0.37367168441804166 - 0.08896231568893422 I)},
                     {-2 - 2 I (0.37367168441804166 - 0.08896231568893422 I), 0},
                     {-3, 1 + 4 I (0.37367168441804166 - 0.08896231568893422 I)}}},
      Do[
        Module[{cv = cVals[[i, 1]], dv = cVals[[i, 2]], eqn, f0, fp, fm},
          (* Evaluate eq[n] for n=5 and extract coefficients of f[n-1], f[n], f[n+1] *)
          eqn = eq[5] /. {omega -> omv, c -> cv, d -> dv, lambda -> 0, r -> rv} // N;
          f0 = f[5] /. {omega -> omv, c -> cv, d -> dv, r -> rv} // N;
          fp = f[6] /. {omega -> omv, c -> cv, d -> dv, r -> rv} // N;
          fm = f[4] /. {omega -> omv, c -> cv, d -> dv, r -> rv} // N;

          Print["\n(c,d) = (", cv, ", ", dv, "):"];
          Print["  eq[5]/f[5] = ", eqn/f0];
          Print["  f[6]/f[5] = ", fp/f0, " (= u = ", (rv-2)/rv, ")"];
          Print["  f[4]/f[5] = ", fm/f0, " (= 1/u)"];
        ];
      , {i, Length[cVals]}];
    ];
  ];
];

(* === Alternative approach: Use the equation for the series function g(u) directly === *)
Print["\n=== Direct derivation: equation for g(u) = Σ a_n u^n ==="];
Print["Substituting R = e^{iωr} (r-2)^c r^d g(u) with u=(r-2)/r"];

Module[{r, omega, s = 2, lam = 0,
        delta, K, u, du, ddu,
        R, Rp, Rpp, ode, gEq},

  delta = r (r - 2);
  K = omega r^2;
  u = (r - 2)/r;

  (* R = P(r) g(u(r)) where P = e^{iωr} (r-2)^c r^d *)
  (* du/dr = 2/r² *)
  du = 2/r^2;

  (* We need the equation for g(u). *)
  (* R = P g, R' = P' g + P g' du, R'' = P'' g + 2P' g' du + P g'' du² + P g' ddu *)
  (* where ddu = d²u/dr² = -4/r³ *)
  ddu = -4/r^3;

  Print["\ndu/dr = 2/r², d²u/dr² = -4/r³"];

  (* Let p = P'/P = iω + c/(r-2) + d/r *)
  (* P'/P p; P''/P = p' + p² *)
  Module[{p, pp, c, d},
    p = I omega + c/(r - 2) + d/r;
    pp = -c/(r - 2)^2 - d/r^2;

    (* The equation Δ R'' + 6(r-1)R' + V R = 0 becomes: *)
    (* Δ [g''(du)² + g'(ddu + 2p du) + g(pp+p²)] + 6(r-1)[g'du + gp] + V g = 0 *)
    (* Dividing by Δ(du)²: *)
    (* g'' + g' [ddu/(du)² + 2p/du + 6(r-1)/(Δ du)] + g [(pp+p²)/(du)² + 6(r-1)p/(Δ du²) + V/(Δ du²)] = 0 *)

    (* This is of the form g'' + A(r) g' + B(r) g = 0 *)
    (* For a three-term recurrence in u^n, we need A and B to be rational in u *)

    (* Let's compute A and B and express in terms of u *)
    Module[{A, B, Asub, Bsub, omv = 0.37367168441804166 - 0.08896231568893422 I},
      A = Simplify[ddu/du^2 + 2 p/du + 6 (r - 1)/(delta du)];
      B = Simplify[(pp + p^2)/du^2 + 6 (r - 1) p/(delta du^2) +
        ((K^2 - 4 I (r - 1) K)/delta + 8 I omega r + lam)/(delta du^2)];

      (* Substitute u = (r-2)/r, so r = 2/(1-u), r-2 = 2u/(1-u) *)
      (* du = 2/r² = (1-u)²/2 *)
      (* Actually, let me just evaluate numerically for specific c, d, omega *)

      Print["\n--- Checking c=-2-2iω, d=2iω, ω=0.374-0.089i at r=5 ---"];
      Module[{cv = -2 - 2 I omv, dv = 2 I omv, rv = 5.0, Av, Bv, uv},
        uv = 0.6;
        Av = A /. {c -> cv, d -> dv, omega -> omv, r -> rv};
        Bv = B /. {c -> cv, d -> dv, omega -> omv, r -> rv};

        Print["A(r=5) = ", Av // N];
        Print["B(r=5) = ", Bv // N];

        (* For g'' + A g' + B g = 0, with g = Σ a_n u^n: *)
        (* n(n-1) a_n u^{n-2} + A Σ n a_n u^{n-1} + B Σ a_n u^n = 0 *)
        (* Need A and B in form: A = (A₀ + A₁ u + A₂ u²)/[u(1-u)] *)
        (* and B = (B₀ + B₁ u + ...)/[u²(1-u)²] etc. *)

        (* Let me just compute A × (du)² / u and see if it simplifies *)
        Print["\nA × r² / 2 = ", (A r^2 / 2 /. {c -> cv, d -> dv, omega -> omv}) // Simplify // Short];
      ];
    ];
  ];
];

(* === Most direct approach: substitute and collect symbolically === *)
Print["\n=== Symbolic derivation (clean) ==="];
Module[{r, omega, s = 2, lambda = 0, n, c, d,
        delta, K, V, fn, dfn, term1, coefPrev, coefCurr, coefNext},

  delta = r (r - 2);
  K = omega r^2;
  V = (K^2 - 2 I s (r - 1) K) / delta + 4 I s omega r + lambda;

  (* fn[j] = e^{iωr} (r-2)^{c+j} r^{d-j} represents the j-th term *)
  (* Apply Δ^{-2} d/dr(Δ³ R') to the n-th term *)
  fn[j_] := Exp[I omega r] (r - 2)^(c + j) r^(d - j);

  (* First compute df[n]/dr *)
  dfn = D[fn[n], r];

  (* Then Δ³ df[n]/dr *)
  term1 = D[delta^3 dfn, r];

  (* The full equation: Δ^{-2} term1 + V fn[n] = 0 *)
  (* We express this as a linear combination of fn[n-1], fn[n], fn[n+1] *)
  (* fn[n+1] = fn[n] * (r-2)/r, fn[n-1] = fn[n] * r/(r-2) *)

  (* Factor out fn[n] = e^{iωr} (r-2)^{c+n} r^{d-n} *)
  Print["Computing symbolically... (this may take a moment)"];

  Module[{fullOp, ratioFull, expanded},
    fullOp = delta^(-2) term1 + V fn[n];
    ratioFull = fullOp / fn[n] // Simplify;

    (* Now express in terms of (r-2)/r = u and r/(r-2) = 1/u *)
    (* Collect terms with (r-2)/r, 1, r/(r-2) *)
    (* ratioFull should be of the form: *)
    (* α_n (r-2)/r + β_n + γ_n r/(r-2) *)

    expanded = ratioFull * r * (r - 2) // Expand;
    (* Now this should be a polynomial in r *)

    (* Let's evaluate numerically *)
    Module[{omv = 0.37367168441804166 - 0.08896231568893422 I,
            cv = -2 - 2 I (0.37367168441804166 - 0.08896231568893422 I),
            dv = 2 I (0.37367168441804166 - 0.08896231568893422 I),
            nv = 5},
      Module[{val},
        val = ratioFull /. {omega -> omv, c -> cv, d -> dv, n -> nv, lambda -> 0};
        Print["\n(c=-2-2iω, d=2iω) at n=5:"];
        Print["  ratioFull(r=4) = ", val /. r -> 4.0];
        Print["  ratioFull(r=5) = ", val /. r -> 5.0];
        Print["  ratioFull(r=10) = ", val /. r -> 10.0];
        Print["  ratioFull should be α_5 u + δ_5 + γ_5/u"];
        Print["  BHPT α_5 = ", 5^2 - 4 I omv 5 + 2*5 - 4 I omv + 1 // N];
        Print["  BHPT δ_5 = ", -2*5^2 - (2 - 16 I omv)*5 + 32 omv^2 + 8 I omv - 6 + 3 // N];
        Print["  BHPT γ_5 = ", 5^2 - 8 I omv 5 - 16 omv^2 - 3 - 1 // N];

        (* Try to extract α, δ, γ from ratioFull *)
        (* At r=rv: u = (rv-2)/rv, 1/u = rv/(rv-2) *)
        (* ratioFull = α u + δ + γ/u *)
        (* At three r-values we get 3 equations for α, δ, γ *)
        Module[{r1 = 4.0, r2 = 5.0, r3 = 7.0, u1, u2, u3, v1, v2, v3, mat, rhs, sol},
          u1 = (r1 - 2)/r1; u2 = (r2 - 2)/r2; u3 = (r3 - 2)/r3;
          v1 = val /. r -> r1;
          v2 = val /. r -> r2;
          v3 = val /. r -> r3;
          mat = {{u1, 1, 1/u1}, {u2, 1, 1/u2}, {u3, 1, 1/u3}};
          rhs = {v1, v2, v3};
          sol = LinearSolve[mat, rhs];
          Print["\n  Extracted: α_5 = ", sol[[1]], ", δ_5 = ", sol[[2]], ", γ_5 = ", sol[[3]]];
          Print["  BHPT:      α_5 = ", 36 - 20 I omv + 1 // N, ", δ_5 = ",
            -50 - (2 - 80 I omv) + 32 omv^2 + 8 I omv - 3 // N, ", γ_5 = ",
            25 - 40 I omv - 16 omv^2 - 4 // N];
        ];
      ];
    ];
  ];
];
