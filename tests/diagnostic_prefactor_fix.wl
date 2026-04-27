(* Test different prefactors with the BHPT Leaver series to find the one
   that satisfies the Teukolsky equation *)

$Path = Prepend[$Path, FileNameJoin[{DirectoryName[$InputFileName], "..", "packages"}]];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];

M = 1; s = 2; l = 2; m = 2; a = 0;
omega = LeaverQNM[s, l, m, a, 0]["omega"];
lambda = 0;
h = 10^-5;

(* BHPT recurrence *)
schwBeta = s^2 - 1;
schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwDelta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - l (l + 1) + schwBeta;
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - schwBeta - 1;

nMax = 200;
coeffs = ConstantArray[0. + 0. I, nMax + 1];
coeffs[[1]] = 1.0;
coeffs[[2]] = -schwDelta[0, omega] / schwAlpha[0, omega];
Do[coeffs[[n + 1]] = -(schwDelta[n - 1, omega] coeffs[[n]] +
    schwGamma[n - 1, omega] coeffs[[n - 1]]) / schwAlpha[n - 1, omega],
  {n, 2, nMax}];

Print["Series convergence: |a_10| = ", Abs[coeffs[[11]]], ", |a_50| = ", Abs[coeffs[[51]]]];

(* Evaluate series sum at a point *)
seriesSum[r_] := Module[{u = (r - 2)/r},
  Sum[coeffs[[n + 1]] u^n, {n, 0, nMax}]
];

Print["omega = ", omega];

(* Try different prefactors and check ODE residual *)
prefactors = {
  {"e^{iwr}(r-2)^{-s-2iw} r^{2iw}", Function[r, Exp[I omega r] (r - 2)^(-s - 2 I omega) r^(2 I omega)]},
  {"e^{iwr}(r-2)^{-s-2iw} r^{s+2iw}", Function[r, Exp[I omega r] (r - 2)^(-s - 2 I omega) r^(s + 2 I omega)]},
  {"e^{iwr} ((r-2)/r)^{-s-2iw}", Function[r, Exp[I omega r] ((r - 2)/r)^(-s - 2 I omega)]},
  {"e^{iwr}(r-2)^{-s-2iw} r^{1+s+2iw}", Function[r, Exp[I omega r] (r - 2)^(-s - 2 I omega) r^(1 + s + 2 I omega)]},
  {"e^{iwr}(r-2)^{-2iw} r^{2iw}", Function[r, Exp[I omega r] (r - 2)^(-2 I omega) r^(2 I omega)]},
  {"e^{iwr}(r-2)^{-s-2iw} r^{-1+2iw}", Function[r, Exp[I omega r] (r - 2)^(-s - 2 I omega) r^(-1 + 2 I omega)]}
};

Do[
  Module[{name = pf[[1]], P = pf[[2]], r0 = 5.0,
          R0, Rp, Rm, dR, ddR, delta, K, V, residual},
    R0 = P[r0] seriesSum[r0];
    Rp = P[r0 + h] seriesSum[r0 + h];
    Rm = P[r0 - h] seriesSum[r0 - h];
    dR = (Rp - Rm) / (2 h);
    ddR = (Rp - 2 R0 + Rm) / h^2;
    delta = KerrDelta[r0, a];
    K = KerrK[r0, omega, m, a];
    V = (K^2 - 2 I s (r0 - M) K) / delta + 4 I s omega r0 + lambda;
    residual = delta ddR + 2 (s + 1) (r0 - M) dR + V R0;
    Print["\n", name, ":"];
    Print["  R(5) = ", R0, ", |R| = ", Abs[R0]];
    Print["  |residual|/|DR''| = ", Abs[residual] / Abs[delta ddR]];

    (* Also check at r=3 *)
    Module[{r1 = 3.0, R1, R1p, R1m, dR1, ddR1, d1, K1, V1, res1},
      R1 = P[r1] seriesSum[r1];
      R1p = P[r1 + h] seriesSum[r1 + h];
      R1m = P[r1 - h] seriesSum[r1 - h];
      dR1 = (R1p - R1m) / (2 h);
      ddR1 = (R1p - 2 R1 + R1m) / h^2;
      d1 = KerrDelta[r1, a];
      K1 = KerrK[r1, omega, m, a];
      V1 = (K1^2 - 2 I s (r1 - M) K1) / d1 + 4 I s omega r1 + lambda;
      res1 = d1 ddR1 + 2 (s + 1) (r1 - M) dR1 + V1 R1;
      Print["  At r=3: |residual|/|DR''| = ", Abs[res1] / Abs[d1 ddR1]];
    ];
  ];
, {pf, prefactors}];

(* === Now try with OPPOSITE sign in the potential (Sasaki-Nakamura convention) === *)
Print["\n\n=== Testing with V = (K^2 + 2is(r-M)K)/Delta + 4iswr - lambda ==="];
Do[
  Module[{name = pf[[1]], P = pf[[2]], r0 = 5.0,
          R0, Rp, Rm, dR, ddR, delta, K, V, residual},
    R0 = P[r0] seriesSum[r0];
    Rp = P[r0 + h] seriesSum[r0 + h];
    Rm = P[r0 - h] seriesSum[r0 - h];
    dR = (Rp - Rm) / (2 h);
    ddR = (Rp - 2 R0 + Rm) / h^2;
    delta = KerrDelta[r0, a];
    K = KerrK[r0, omega, m, a];
    V = (K^2 + 2 I s (r0 - M) K) / delta + 4 I s omega r0 - lambda;
    residual = delta ddR + 2 (s + 1) (r0 - M) dR + V R0;
    Print["\n(+sign) ", name, ": |residual|/|DR''| = ", Abs[residual] / Abs[delta ddR]];
  ];
, {pf, prefactors[[1 ;; 3]]}];
