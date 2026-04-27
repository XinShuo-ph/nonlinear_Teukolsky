(* Definitive test: Compare Leaver series with NDSolve *)

$Path = Prepend[$Path, FileNameJoin[{DirectoryName[$InputFileName], "..", "packages"}]];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];

M = 1; s = 2; l = 2; m = 2; a = 0;
omega = LeaverQNM[s, l, m, a, 0]["omega"];
lambda = AngularEigenvalue[s, l, m, a omega];
nL = 200;
Print["omega = ", omega, ", lambda = ", lambda];

(* === Step 1: Solve with NDSolve === *)
Print["\n=== NDSolve of s=+2 standard form Teukolsky equation ==="];
Module[{rMin = 2.5, rMax = 30.0, sol, Rnd},
  (* Standard form: Δ^{-s} d/dr(Δ^{s+1} R') + V R = 0 *)
  (* i.e.: Δ R'' + (s+1)Δ' R' + V R = 0 *)
  (* R'' = -(s+1)Δ'/Δ R' - V/Δ R *)
  sol = NDSolve[{
    R''[r] == -(2 (s + 1) (r - M)) / (r^2 - 2 M r) R'[r] -
      ((KerrK[r, omega, m, 0]^2 - 2 I s (r - M) KerrK[r, omega, m, 0]) / (r^2 - 2 M r)^2 +
       (4 I s omega r + lambda) / (r^2 - 2 M r)) R[r],
    R[rMin] == LeaverRadialFunction[s, omega, m, a, lambda, rMin, nL],
    R'[rMin] == (LeaverRadialFunction[s, omega, m, a, lambda, rMin + 10^-5, nL] -
                 LeaverRadialFunction[s, omega, m, a, lambda, rMin - 10^-5, nL]) / (2 10^-5)
  }, R, {r, rMin, rMax}, WorkingPrecision -> 30, MaxSteps -> 10^5];

  Rnd[r_] := R[r] /. sol[[1]];

  Print["NDSolve initial condition: R(", rMin, ") = ", Rnd[rMin]];
  Print["Leaver                   : R(", rMin, ") = ", LeaverRadialFunction[s, omega, m, a, lambda, rMin, nL]];

  Print["\nComparison at various radii:"];
  Do[
    Module[{rv = rval, Rl, Rn, ratio},
      Rl = LeaverRadialFunction[s, omega, m, a, lambda, rv, nL];
      Rn = Rnd[rv];
      ratio = Rn / Rl;
      Print["  r=", rv, ": R_Leaver=", Rl, ", R_NDSolve=", Rn,
        ", ratio=", ratio, ", |1-ratio|=", Abs[1 - ratio]];
    ];
  , {rval, {3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0}}];
];

(* === Step 2: Also solve with NDSolve using Chandrasekhar form === *)
Print["\n=== NDSolve with Chandrasekhar form for s=+2 ==="];
Module[{rMin = 2.5, rMax = 30.0, sol, Rnd, delta, K},
  (* For s=+2 Chandrasekhar: Δ² D₀(D₀ R / Δ) + (λ+4-4iωr+12iωM) Δ R = 0 *)
  (* Expanding: Δ R'' + (2iK-Δ') R' + [iK'-2iKΔ'/Δ-K²/Δ+(λ+4-4iωr+12iω)Δ] R = 0 *)
  (* R'' = -(2iK-Δ')/(Δ) R' - [iK'-2iKΔ'/Δ-K²/Δ+(λ+4-4iωr+12iω)Δ] / Δ R *)

  sol = NDSolve[{
    R''[r] == Module[{dd = r^2 - 2 M r, kk = omega r^2, ddp = 2 r - 2 M, kkp = 2 omega r},
      -(2 I kk - ddp) / dd R'[r] -
      (I kkp - 2 I kk ddp / dd - kk^2 / dd + (lambda + 4 - 4 I omega r + 12 I omega M) dd) / dd R[r]
    ],
    R[rMin] == LeaverRadialFunction[s, omega, m, a, lambda, rMin, nL],
    R'[rMin] == (LeaverRadialFunction[s, omega, m, a, lambda, rMin + 10^-5, nL] -
                 LeaverRadialFunction[s, omega, m, a, lambda, rMin - 10^-5, nL]) / (2 10^-5)
  }, R, {r, rMin, rMax}, WorkingPrecision -> 30, MaxSteps -> 10^5];

  Rnd[r_] := R[r] /. sol[[1]];

  Print["Comparison at various radii (Chandrasekhar s=+2):"];
  Do[
    Module[{rv = rval, Rl, Rn, ratio},
      Rl = LeaverRadialFunction[s, omega, m, a, lambda, rv, nL];
      Rn = Rnd[rv];
      ratio = Rn / Rl;
      Print["  r=", rv, ": ratio=", ratio, ", |1-ratio|=", Abs[1 - ratio]];
    ];
  , {rval, {3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0}}];
];

(* === Step 3: Check R itself by computing ODE residual with HIGH-ORDER FD === *)
Print["\n=== High-order FD residual check ==="];
Module[{r0 = 5.0, h, Rv, ddRrich},
  (* Richardson extrapolation for R'' *)
  h = 10^-4;
  Module[{ddR1, ddR2, ddR4},
    ddR1 = (LeaverRadialFunction[s, omega, m, a, lambda, r0 + h, nL] -
            2 LeaverRadialFunction[s, omega, m, a, lambda, r0, nL] +
            LeaverRadialFunction[s, omega, m, a, lambda, r0 - h, nL]) / h^2;
    h = h/2;
    ddR2 = (LeaverRadialFunction[s, omega, m, a, lambda, r0 + h, nL] -
            2 LeaverRadialFunction[s, omega, m, a, lambda, r0, nL] +
            LeaverRadialFunction[s, omega, m, a, lambda, r0 - h, nL]) / h^2;
    h = h/2;
    ddR4 = (LeaverRadialFunction[s, omega, m, a, lambda, r0 + h, nL] -
            2 LeaverRadialFunction[s, omega, m, a, lambda, r0, nL] +
            LeaverRadialFunction[s, omega, m, a, lambda, r0 - h, nL]) / h^2;
    ddRrich = (16 ddR4 - ddR2) / 15;  (* 4th order Richardson *)
    Print["R''(5) from h=1e-4: ", ddR1];
    Print["R''(5) from h=5e-5: ", ddR2];
    Print["R''(5) from h=2.5e-5: ", ddR4];
    Print["R''(5) Richardson 4th: ", ddRrich];
    Print["Relative diff (h,h/2): ", Abs[(ddR2 - ddR1)/ddR1]];
  ];
];
