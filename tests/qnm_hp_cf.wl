(* High-precision QNM via ratio-based backward CF with modified Lentz fix *)
(* Convergence: |CF| ~ exp(-2.9 sqrt(N)), so N=5000 gives ~80 digits *)

wp = 120;
s = 2; l = 2;
beta0 = s^2 - 1;
lambda = l(l + 1) - s(s + 1);

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - l(l + 1) + beta0;
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - beta0 - 1;

TINY = SetPrecision[10^(-wp - 20), wp + 30];

(* Ratio-based backward CF with modified Lentz fix *)
(* Returns CF_0 = beta_0 + alpha_0 * r_0 where r_n = gamma_{n+1}/(beta_{n+1} - alpha_{n+1} r_{n+1}) *)
ratioCFSafe[w_, nMax_] := Module[{r, denom, ww = SetPrecision[w, wp + 10]},
  r = SetPrecision[0, wp + 10];
  Do[
    denom = schwBeta[n + 1, ww] - schwAlpha[n + 1, ww] r;
    If[Abs[denom] < Abs[TINY], denom = TINY];
    r = schwGamma[n + 1, ww] / denom,
  {n, nMax, 0, -1}];
  schwBeta[0, ww] + schwAlpha[0, ww] r
];

(* Nollert asymptotic starting value (optional, for faster convergence) *)
nollertStart[w_, N0_] := Module[{C1},
  C1 = -8 I w / (3 + 8 I w);
  1 + C1/Sqrt[SetPrecision[N0, wp + 10]]
];

ratioCFNollert[w_, nMax_] := Module[{r, denom, ww = SetPrecision[w, wp + 10]},
  r = nollertStart[ww, nMax];
  Do[
    denom = schwBeta[n + 1, ww] - schwAlpha[n + 1, ww] r;
    If[Abs[denom] < Abs[TINY], denom = TINY];
    r = schwGamma[n + 1, ww] / denom,
  {n, nMax - 1, 0, -1}];
  schwBeta[0, ww] + schwAlpha[0, ww] r
];

Print["=== High-precision QNM frequency ==="];
Print["Working precision: ", wp];

(* Initial guess from spectral method *)
omGuess = SetPrecision[37367168441804183579/10^20 - 8896231568893569828/10^20 I, wp];
Print["Spectral guess: ", N[omGuess, 20]];

(* Test convergence with different N *)
Print["\n--- Convergence test (ratio CF, no Nollert) ---"];
Do[
  Module[{val = ratioCFSafe[omGuess, nMax]},
    Print["N=", nMax, ": |CF| = ", N[Abs[val], 5], " Prec=", Precision[val]];
  ],
{nMax, {100, 200, 500, 1000, 2000, 3000, 5000}}];

Print["\n--- Convergence test (ratio CF, with Nollert C1) ---"];
Do[
  Module[{val = ratioCFNollert[omGuess, nMax]},
    Print["N=", nMax, ": |CF| = ", N[Abs[val], 5], " Prec=", Precision[val]];
  ],
{nMax, {100, 200, 500, 1000, 2000, 3000, 5000}}];

(* Now use FindRoot at high precision *)
Print["\n--- FindRoot ---"];
Print["Using N=5000 Nollert CF..."];

sol = Quiet[FindRoot[
  {Re[ratioCFNollert[x + I y, 5000]] == 0,
   Im[ratioCFNollert[x + I y, 5000]] == 0},
  {x, SetPrecision[Re[omGuess], wp + 10]},
  {y, SetPrecision[Im[omGuess], wp + 10]},
  WorkingPrecision -> wp + 10, MaxIterations -> 100, PrecisionGoal -> wp
], {FindRoot::lstol}];

omegaHP = SetPrecision[(x + I y) /. sol, wp];
Print["omega = ", N[omegaHP, 50]];
Print["Precision = ", Precision[omegaHP]];
Print["|CF residual| = ", N[Abs[ratioCFNollert[omegaHP, 5000]], 5]];

(* Verify with larger N *)
Print["|CF residual (N=8000)| = ", N[Abs[ratioCFNollert[omegaHP, 8000]], 5]];

(* Save *)
Put[omegaHP, "tests/qnm_hp_value.m"];
Print["Saved to tests/qnm_hp_value.m"];
