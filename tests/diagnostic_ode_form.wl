(* Diagnostic: Determine which ODE form the Leaver series satisfies *)
(* This will resolve the 24% mismatch once and for all *)

$Path = Prepend[$Path, FileNameJoin[{DirectoryName[$InputFileName], "..", "packages"}]];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];

M = 1; s = 2; l = 2; m = 2; a = 0;
omega = LeaverQNM[s, l, m, a, 0]["omega"];
lambda = AngularEigenvalue[s, l, m, a omega];
Print["omega = ", omega];
Print["lambda = ", lambda];

(* === Part 1: Check symbolic equivalence of the two operator forms === *)
Print["\n=== Part 1: Symbolic operator check on test function f = r^3 ==="];
Module[{f, res1, res2},
  f[r_] := r^3;
  res1 = TeukolskyRadialOpChandrasekhar[2, f[r], r, omega, m, 0, lambda] // Simplify;
  res2 = TeukolskyRadialOpStandard[2, f[r], r, omega, m, 0, lambda] // Simplify;
  Print["Chandrasekhar[2] on r^3 at r=5: ", res1 /. r -> 5.0];
  Print["Standard[2] on r^3 at r=5: ", res2 /. r -> 5.0];
  Print["Difference: ", (res1 - res2) /. r -> 5.0 // Simplify];
  Print["Ratio: ", (res1 / res2) /. r -> 5.0];
];

(* === Part 2: Numerical residuals using Leaver series === *)
Print["\n=== Part 2: Leaver series ODE residuals ==="];
Module[{r0 = 5.0, h = 10^-5, R0, Rp, Rm, Rpp, dR, ddR,
        delta, K, Kp, Dp, V1, V2, V3, V4},

  R0 = LeaverRadialFunction[s, omega, m, a, lambda, r0, 200];
  Rp = LeaverRadialFunction[s, omega, m, a, lambda, r0 + h, 200];
  Rm = LeaverRadialFunction[s, omega, m, a, lambda, r0 - h, 200];

  dR = (Rp - Rm) / (2 h);
  ddR = (Rp - 2 R0 + Rm) / h^2;

  Print["R(5)  = ", R0];
  Print["R'(5) = ", dR];
  Print["R''(5) = ", ddR];

  delta = KerrDelta[r0, a];
  K = KerrK[r0, omega, m, a];
  Kp = 2 omega r0; (* dK/dr for a=0 *)
  Dp = 2 r0 - 2 M;  (* dDelta/dr *)

  Print["\ndelta=", delta, " K=", K, " K'=", Kp, " Delta'=", Dp];

  (* Candidate 1: Standard form Δ R'' + 2(s+1)(r-M) R' + V R = 0 *)
  (* V = (K^2 - 2is(r-M)K)/Δ + 4isωr + λ *)
  V1 = (K^2 - 2 I s (r0 - M) K) / delta + 4 I s omega r0 + lambda;
  Print["\n--- Candidate 1: Standard form ---"];
  Print["V = (K^2 - 2is(r-M)K)/Δ + 4isωr + λ = ", V1];
  Print["Residual = Δ R'' + 2(s+1)(r-M) R' + V R = ",
    delta ddR + 2 (s + 1) (r0 - M) dR + V1 R0];
  Print["|Residual| / |Δ R''| = ",
    Abs[delta ddR + 2 (s + 1) (r0 - M) dR + V1 R0] / Abs[delta ddR]];

  (* Candidate 2: V with OPPOSITE sign on the 2is(r-M)K term *)
  V2 = (K^2 + 2 I s (r0 - M) K) / delta + 4 I s omega r0 + lambda;
  Print["\n--- Candidate 2: Opposite sign ---"];
  Print["V = (K^2 + 2is(r-M)K)/Δ + 4isωr + λ = ", V2];
  Print["Residual = ", delta ddR + 2 (s + 1) (r0 - M) dR + V2 R0];
  Print["|Residual|/|ΔR''| = ",
    Abs[delta ddR + 2 (s + 1) (r0 - M) dR + V2 R0] / Abs[delta ddR]];

  (* Candidate 3: Chandrasekhar form coefficient *)
  (* From the expansion of the s=+2 Chandrasekhar form:
     Δ f'' + (2iK - Δ') f' + [iK' - 2iKΔ'/Δ - K²/Δ + (λ+4-4iωr+12iωM)Δ] f = 0 *)
  Print["\n--- Candidate 3: Chandrasekhar s=+2 expansion ---"];
  Module[{coefFp, coefF},
    coefFp = 2 I K - Dp;
    coefF = I Kp - 2 I K Dp / delta - K^2 / delta + (lambda + 4 - 4 I omega r0 + 12 I omega M) delta;
    Print["Coeff of f': ", coefFp];
    Print["Coeff of f: ", coefF];
    Print["Residual = Δ f'' + coefFp f' + coefF f = ",
      delta ddR + coefFp dR + coefF R0];
    Print["|Residual|/|ΔR''| = ",
      Abs[delta ddR + coefFp dR + coefF R0] / Abs[delta ddR]];
  ];

  (* Candidate 4: Leaver's original (1985) radial equation form *)
  (* Δ R'' + (s+1)(2r-2M) R' + [ω²r⁴/Δ + 2isω(r-M) + ... - λ_sl] R = 0 *)
  (* For Schwarzschild a=0: K=ωr², so K²=ω²r⁴ *)
  (* The form is Δ R'' + (s+1)Δ' R' + [K²/Δ + 2is ω r + λ_{sl}] R = 0 *)
  (* where λ_{sl} = λ already accounts for s(s+1) term *)
  V3 = K^2 / delta + 2 I s omega r0 + lambda;
  Print["\n--- Candidate 4: Only K²/Δ + 2isωr + λ ---"];
  Print["V = K²/Δ + 2isωr + λ = ", V3];
  Print["Residual = ", delta ddR + (s + 1) Dp dR + V3 R0];
  Print["|Residual|/|ΔR''| = ",
    Abs[delta ddR + (s + 1) Dp dR + V3 R0] / Abs[delta ddR]];

  (* Candidate 5: Try the s=-2 standard form (maybe Leaver is for s=-2?) *)
  V4 = (K^2 - 2 I (-2) (r0 - M) K) / delta + 4 I (-2) omega r0 + lambda;
  Print["\n--- Candidate 5: s=-2 potential with s=+2 kinetic ---"];
  Print["V = ", V4];
  Print["Residual = ", delta ddR + 2 (s + 1) (r0 - M) dR + V4 R0];
  Print["|Residual|/|ΔR''| = ",
    Abs[delta ddR + 2 (s + 1) (r0 - M) dR + V4 R0] / Abs[delta ddR]];

  (* Candidate 6: Empirical V from R'' = α R' + β R *)
  Print["\n--- Empirical V determination ---"];
  Module[{Vemp},
    Vemp = -(delta ddR + 2 (s + 1) (r0 - M) dR) / R0;
    Print["V_empirical = ", Vemp];
    Print["(K^2 - 4i(r-M)K)/Δ + 8iωr + λ = ", V1];
    Print["Difference V_emp - V_standard = ", Vemp - V1];
    Print["Ratio V_emp / V_standard = ", Vemp / V1];
  ];

  (* Candidate 7: Try with lambda = l(l+1) - s(s+1) + a²ω² - 2amω *)
  Print["\n--- Candidate 7: Check lambda definition ---"];
  Print["Our lambda = ", lambda];
  Print["l(l+1) = ", l (l + 1)];
  Print["s(s+1) = ", s (s + 1)];
  Print["l(l+1) - s(s+1) = ", l (l + 1) - s (s + 1)];
];

(* === Part 3: Richardson extrapolation for accurate R'' === *)
Print["\n=== Part 3: Richardson extrapolation ==="];
Module[{r0 = 5.0, R0, ddR1, ddR2, ddR4, dR1, dR2, dR4},
  R0 = LeaverRadialFunction[s, omega, m, a, lambda, r0, 200];

  Module[{h},
    h = 10^-4;
    dR1 = (LeaverRadialFunction[s, omega, m, a, lambda, r0+h, 200] -
           LeaverRadialFunction[s, omega, m, a, lambda, r0-h, 200]) / (2h);
    ddR1 = (LeaverRadialFunction[s, omega, m, a, lambda, r0+h, 200] -
            2 R0 + LeaverRadialFunction[s, omega, m, a, lambda, r0-h, 200]) / h^2;
  ];
  Module[{h},
    h = 5 * 10^-5;
    dR2 = (LeaverRadialFunction[s, omega, m, a, lambda, r0+h, 200] -
           LeaverRadialFunction[s, omega, m, a, lambda, r0-h, 200]) / (2h);
    ddR2 = (LeaverRadialFunction[s, omega, m, a, lambda, r0+h, 200] -
            2 R0 + LeaverRadialFunction[s, omega, m, a, lambda, r0-h, 200]) / h^2;
  ];
  Module[{h},
    h = 2.5 * 10^-5;
    dR4 = (LeaverRadialFunction[s, omega, m, a, lambda, r0+h, 200] -
           LeaverRadialFunction[s, omega, m, a, lambda, r0-h, 200]) / (2h);
    ddR4 = (LeaverRadialFunction[s, omega, m, a, lambda, r0+h, 200] -
            2 R0 + LeaverRadialFunction[s, omega, m, a, lambda, r0-h, 200]) / h^2;
  ];
  Print["R'(h=1e-4) = ", dR1];
  Print["R'(h=5e-5) = ", dR2];
  Print["R'(h=2.5e-5) = ", dR4];
  Print["R'' Richardson: (4*ddR2 - ddR1)/3 = ", (4 ddR2 - ddR1)/3];
  Print["R'' Richardson: (4*ddR4 - ddR2)/3 = ", (4 ddR4 - ddR2)/3];
  Print["R'' h=1e-4: ", ddR1];
  Print["R'' h=5e-5: ", ddR2];
  Print["R'' h=2.5e-5: ", ddR4];
  Print["Relative diff R'' (h and h/2): ", Abs[(ddR2 - ddR1)/ddR1]];
];
