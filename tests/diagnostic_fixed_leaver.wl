(* Diagnostic: Verify fixed Leaver series satisfies the Teukolsky ODE *)

$Path = Prepend[$Path, FileNameJoin[{DirectoryName[$InputFileName], "..", "packages"}]];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];

M = 1;

(* === Test 1: s=+2 Schwarzschild === *)
Print["=== Test 1: s=+2, l=2, m=2, a=0 ==="];
Module[{s = 2, l = 2, m = 2, a = 0, omega, lambda, r0, h, R0, Rp, Rm, dR, ddR,
        delta, K, V, residual},
  omega = LeaverQNM[s, l, m, a, 0]["omega"];
  lambda = AngularEigenvalue[s, l, m, a omega];
  Print["omega = ", omega, ", lambda = ", lambda];

  r0 = 5.0; h = 10^-5;
  R0 = LeaverRadialFunction[s, omega, m, a, lambda, r0, 150];
  Rp = LeaverRadialFunction[s, omega, m, a, lambda, r0 + h, 150];
  Rm = LeaverRadialFunction[s, omega, m, a, lambda, r0 - h, 150];
  dR = (Rp - Rm) / (2 h);
  ddR = (Rp - 2 R0 + Rm) / h^2;

  Print["R(5) = ", R0];
  Print["|R(5)| = ", Abs[R0]];

  delta = KerrDelta[r0, a];
  K = KerrK[r0, omega, m, a];
  V = (K^2 - 2 I s (r0 - M) K) / delta + 4 I s omega r0 + lambda;

  residual = delta ddR + 2 (s + 1) (r0 - M) dR + V R0;
  Print["ODE residual at r=5: ", residual];
  Print["|residual| / |Delta R''| = ", Abs[residual] / Abs[delta ddR]];
  Print["|residual| / |V R| = ", Abs[residual] / Abs[V R0]];

  (* Check convergence of series *)
  Print["\nSeries convergence check:"];
  Module[{coeffs = LeaverCoefficients[s, omega, m, a, lambda, 20]},
    Do[Print["  |a_", n, "| = ", Abs[coeffs[[n + 1]]]], {n, 0, 10}];
  ];

  (* Check at multiple radii *)
  Print["\nODE residual at multiple radii:"];
  Do[
    Module[{rr = rv, Rv, Rvp, Rvm, dRv, ddRv, deltav, Kv, Vv, resv},
      Rv = LeaverRadialFunction[s, omega, m, a, lambda, rr, 150];
      Rvp = LeaverRadialFunction[s, omega, m, a, lambda, rr + h, 150];
      Rvm = LeaverRadialFunction[s, omega, m, a, lambda, rr - h, 150];
      dRv = (Rvp - Rvm) / (2 h);
      ddRv = (Rvp - 2 Rv + Rvm) / h^2;
      deltav = KerrDelta[rr, a];
      Kv = KerrK[rr, omega, m, a];
      Vv = (Kv^2 - 2 I s (rr - M) Kv) / deltav + 4 I s omega rr + lambda;
      resv = deltav ddRv + 2 (s + 1) (rr - M) dRv + Vv Rv;
      Print["  r=", rr, ": |residual|/|DR''| = ", Abs[resv] / Abs[deltav ddRv],
        ", |R| = ", Abs[Rv]];
    ];
  , {rv, {3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0}}];
];

(* === Test 2: s=-2 Schwarzschild === *)
Print["\n=== Test 2: s=-2, l=2, m=2, a=0 ==="];
Module[{s = -2, l = 2, m = 2, a = 0, omega, lambda, r0, h, R0, Rp, Rm, dR, ddR,
        delta, K, V, residual},
  omega = LeaverQNM[Abs[s], l, m, a, 0]["omega"];
  lambda = AngularEigenvalue[s, l, m, a omega];
  Print["omega = ", omega, ", lambda = ", lambda];

  r0 = 5.0; h = 10^-5;
  R0 = LeaverRadialFunction[s, omega, m, a, lambda, r0, 150];
  Rp = LeaverRadialFunction[s, omega, m, a, lambda, r0 + h, 150];
  Rm = LeaverRadialFunction[s, omega, m, a, lambda, r0 - h, 150];
  dR = (Rp - Rm) / (2 h);
  ddR = (Rp - 2 R0 + Rm) / h^2;

  Print["R(5) = ", R0];

  delta = KerrDelta[r0, a];
  K = KerrK[r0, omega, m, a];
  V = (K^2 - 2 I s (r0 - M) K) / delta + 4 I s omega r0 + lambda;

  residual = delta ddR + 2 (s + 1) (r0 - M) dR + V R0;
  Print["ODE residual: ", residual];
  Print["|residual| / |Delta R''| = ", Abs[residual] / Abs[delta ddR]];

  Print["\nSeries convergence:"];
  Module[{coeffs = LeaverCoefficients[s, omega, m, a, lambda, 20]},
    Do[Print["  |a_", n, "| = ", Abs[coeffs[[n + 1]]]], {n, 0, 10}];
  ];
];

(* === Test 3: Compare s=+2 and Chandrasekhar form === *)
Print["\n=== Test 3: Symbolic check — Standard vs Chandrasekhar on r^3 ==="];
Module[{f, res1, res2, omega = 0.5, r},
  f[r_] := r^3;
  res1 = TeukolskyRadialOpChandrasekhar[2, f[r], r, omega, 0, 0, 0] // Simplify;
  res2 = TeukolskyRadialOpStandard[2, f[r], r, omega, 0, 0, 0] // Simplify;
  Print["Chan[2](r^3) at r=5: ", res1 /. r -> 5.0];
  Print["Std[2](r^3) at r=5: ", res2 /. r -> 5.0];
  Print["Ratio: ", (res1/res2) /. r -> 5.0];
];
