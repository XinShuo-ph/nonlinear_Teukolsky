(* High-precision QNM via n-th inversion + ratio backward CF *)
(* Strategy: *)
(*   1. Split CF at inversion level nInv *)
(*   2. Upward CF (0→nInv): exact via ContinuedFractionK *)
(*   3. Downward CF (nInv→∞): backward ratio from N to nInv *)
(*   4. Equation: beta_nInv + upCF + downCF = 0 *)

wp = 120;
s = 2; l = 2;
beta0 = s^2 - 1;

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - l(l + 1) + beta0;
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - beta0 - 1;

(* Upward CF: exact for finite CF *)
upwardCF[w_, nInv_] := If[nInv == 0, 0,
  ContinuedFractionK[-schwAlpha[nInv - i, w] schwGamma[nInv - i + 1, w],
    schwBeta[nInv - i, w], {i, 1, nInv}]
];

(* Downward CF via backward ratio *)
downwardCF[w_, nInv_, nMax_] := Module[{r, denom, ww = SetPrecision[w, wp + 20]},
  r = SetPrecision[0, wp + 20];
  Do[
    denom = schwBeta[n + 1, ww] - schwAlpha[n + 1, ww] r;
    If[denom == 0, denom = SetPrecision[10^(-(wp + 15)), wp + 20]];
    r = schwGamma[n + 1, ww] / denom,
  {n, nMax, nInv, -1}];
  -schwAlpha[nInv, ww] r
];

(* Full Leaver equation with n-th inversion *)
leaverEq[w_, nInv_, nMax_] := Module[{ww = SetPrecision[w, wp + 20]},
  schwBeta[nInv, ww] + upwardCF[ww, nInv] + downwardCF[ww, nInv, nMax]
];

Print["=== High-precision QNM: n-th inversion method ==="];
Print["wp = ", wp];

(* Machine-precision guess *)
omGuess = SetPrecision[37367168441804183579/10^20 - 8896231568893569828/10^20 I, wp];
Print["Guess: ", N[omGuess, 20]];

(* Test different inversion levels *)
Print["\n--- Testing inversion levels (N=3000) ---"];
Do[
  Module[{val = leaverEq[omGuess, nInv, 3000]},
    Print["nInv=", nInv, ": |L| = ", N[Abs[val], 8], " Prec=", Round[Precision[val]]];
  ],
{nInv, {0, 5, 10, 20, 50, 100}}];

(* Test N convergence at nInv=10 *)
Print["\n--- N convergence at nInv=10 ---"];
Do[
  Module[{val = leaverEq[omGuess, 10, nMax]},
    Print["N=", nMax, ": |L| = ", N[Abs[val], 8], " Prec=", Round[Precision[val]]];
  ],
{nMax, {100, 200, 500, 1000, 2000, 3000, 5000}}];

(* FindRoot at high precision *)
nInvUse = 10; nMaxUse = 3000;
Print["\n--- FindRoot (nInv=", nInvUse, ", N=", nMaxUse, ") ---"];

sol = Quiet[FindRoot[
  {Re[leaverEq[x + I y, nInvUse, nMaxUse]] == 0,
   Im[leaverEq[x + I y, nInvUse, nMaxUse]] == 0},
  {x, SetPrecision[Re[omGuess], wp + 10]},
  {y, SetPrecision[Im[omGuess], wp + 10]},
  WorkingPrecision -> wp, MaxIterations -> 100, PrecisionGoal -> wp - 5
], {FindRoot::lstol}];

omegaHP = SetPrecision[(x + I y) /. sol, wp];
Print["omega = ", N[omegaHP, 60]];
Print["Precision = ", Precision[omegaHP]];

(* Verify residual *)
res1 = leaverEq[omegaHP, nInvUse, 3000];
res2 = leaverEq[omegaHP, nInvUse, 5000];
Print["|residual (N=3000)| = ", N[Abs[res1], 5], " Prec=", Round[Precision[res1]]];
Print["|residual (N=5000)| = ", N[Abs[res2], 5], " Prec=", Round[Precision[res2]]];

(* Cross-check with different inversion *)
res3 = leaverEq[omegaHP, 0, 3000];
res4 = leaverEq[omegaHP, 50, 3000];
Print["|residual nInv=0, N=3000| = ", N[Abs[res3], 5]];
Print["|residual nInv=50, N=3000| = ", N[Abs[res4], 5]];

(* Save *)
Put[omegaHP, "tests/qnm_hp_value.m"];
Print["\nSaved to tests/qnm_hp_value.m"];
