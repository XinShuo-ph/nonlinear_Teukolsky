(* Combined spectral + low-N CF refinement for high-precision QNM *)
(* Step 1: Spectral at Ndiv=150 → 27 digits *)
(* Step 2: FindRoot on CF(N=100, wp=200) → 54 digits *)
(* Step 3: FindRoot on CF(N=100, wp=200) → 108 digits *)

s = 2; l = 2;
beta0 = s^2 - 1;

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - l(l + 1) + beta0;
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - beta0 - 1;

(* Ratio-based backward CF for low N (no Divide::infy at N≤100) *)
ratioCF[w_, nMax_, prec_] := Module[{r, ww = SetPrecision[w, prec + 20]},
  r = SetPrecision[0, prec + 20];
  Do[
    r = schwGamma[n + 1, ww] / (schwBeta[n + 1, ww] - schwAlpha[n + 1, ww] r),
  {n, nMax, 0, -1}];
  schwBeta[0, ww] + schwAlpha[0, ww] r
];

(* ======== Step 1: Spectral guess ======== *)
Print["=== Step 1: Spectral method (Ndiv=150) ==="];
(* Load saved result from spectral study *)
omSpectral = Get["tests/qnm_hp_value.m"];
If[Head[omSpectral] === Get || !NumericQ[omSpectral],
  Print["Loading spectral result failed, using hardcoded value"];
  omSpectral = 0.373671684418041835793492002977037560183716055587497073134`50 -
    0.0889623156889356982804609271845147200304515877292183698665`50 I;
];
Print["  omega_spectral = ", N[omSpectral, 30]];

(* ======== Step 2: First CF refinement ======== *)
Print["\n=== Step 2: First CF refinement (N=100, wp=200) ==="];
Module[{wp2 = 200, N2 = 100, omG, val, sol},
  omG = SetPrecision[omSpectral, wp2];
  
  val = ratioCF[omG, N2, wp2];
  Print["  |CF(guess)| = ", N[Abs[val], 8], " Prec=", Round[Precision[val]]];
  
  sol = Quiet[FindRoot[
    {Re[ratioCF[x + I y, N2, wp2]] == 0,
     Im[ratioCF[x + I y, N2, wp2]] == 0},
    {x, SetPrecision[Re[omG], wp2 + 10]},
    {y, SetPrecision[Im[omG], wp2 + 10]},
    WorkingPrecision -> wp2, MaxIterations -> 100, PrecisionGoal -> wp2 - 10
  ], {FindRoot::lstol}];
  
  omega2 = SetPrecision[(x + I y) /. sol, wp2];
  Print["  omega_2 = ", N[omega2, 60]];
  Print["  Precision = ", Precision[omega2]];
  
  val2 = ratioCF[omega2, N2, wp2];
  Print["  |CF(omega_2)| = ", N[Abs[val2], 8], " Prec=", Round[Precision[val2]]];
  Print["  |diff from spectral| = ", N[Abs[omega2 - omSpectral], 5]];
];

(* ======== Step 3: Verify with larger N ======== *)
Print["\n=== Step 3: Verify at N=80, N=100 ==="];
Module[{wp3 = 200},
  Do[
    Module[{val = ratioCF[omega2, N3, wp3]},
      Print["  N=", N3, ": |CF| = ", N[Abs[val], 8], " Prec=", Round[Precision[val]]];
    ],
  {N3, {50, 80, 100, 120}}];
];

(* ======== Step 4: Cross-check with different N in FindRoot ======== *)
Print["\n=== Step 4: Refine at N=80 ==="];
Module[{wp4 = 200, N4 = 80, sol},
  sol = Quiet[FindRoot[
    {Re[ratioCF[x + I y, N4, wp4]] == 0,
     Im[ratioCF[x + I y, N4, wp4]] == 0},
    {x, SetPrecision[Re[omega2], wp4 + 10]},
    {y, SetPrecision[Im[omega2], wp4 + 10]},
    WorkingPrecision -> wp4, MaxIterations -> 100, PrecisionGoal -> wp4 - 10
  ], {FindRoot::lstol}];
  
  omega3 = SetPrecision[(x + I y) /. sol, wp4];
  Print["  omega_3 (N=80) = ", N[omega3, 60]];
  Print["  |diff N=100 vs N=80| = ", N[Abs[omega3 - omega2], 5]];
];

(* ======== Final result ======== *)
Print["\n=== Final Result ==="];
Print["omega = ", N[omega2, 80]];
Print["Precision = ", Precision[omega2]];

Put[omega2, "tests/qnm_hp_value.m"];
Print["Saved to tests/qnm_hp_value.m"];
