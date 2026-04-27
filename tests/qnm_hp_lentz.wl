(* High-precision QNM via proper Modified Lentz algorithm *)
(* The Lentz method maintains O(1) intermediate values, avoiding overflow/precision loss *)

wp = 120;
s = 2; l = 2;
beta0 = s^2 - 1;

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - l(l + 1) + beta0;
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - beta0 - 1;

TINY = SetPrecision[10^(-(wp + 15)), wp + 30];

fixZero[x_] := If[x == 0 || Abs[x] < Abs[TINY], TINY, x];

(* Modified Lentz method for the downward CF: *)
(* CF = a1/(b1 + a2/(b2 + ...)) *)
(* where a_k = -alpha[nInv+k-1]*gamma[nInv+k], b_k = beta[nInv+k] *)
lentzCF[w_, nInv_, maxIter_] := Module[
  {ww = SetPrecision[w, wp + 20], f, C, D, delta, ak, bk, converged = False},

  bk = schwBeta[nInv + 1, ww];
  ak = -schwAlpha[nInv, ww] schwGamma[nInv + 1, ww];

  f = fixZero[bk];
  C = f;
  D = SetPrecision[0, wp + 20];

  delta = ak/fixZero[C];
  f = f + delta;
  C = fixZero[bk + ak/fixZero[C]];
  D = 1/fixZero[bk + ak D];

  Do[
    ak = -schwAlpha[nInv + k, ww] schwGamma[nInv + k + 1, ww];
    bk = schwBeta[nInv + k + 1, ww];

    C = fixZero[bk + ak/C];
    D = 1/fixZero[bk + ak D];
    delta = C D;
    f = f delta;

    If[Abs[delta - 1] < 10^(-(wp + 5)), converged = True; Break[]],
  {k, 1, maxIter}];

  (* Return the downward continued fraction value *)
  ak = -schwAlpha[nInv, ww] schwGamma[nInv + 1, ww];
  ak/f
];

(* Full Leaver equation *)
leaverEq[w_, nInv_, maxIter_] := Module[{ww = SetPrecision[w, wp + 20], upCF, downCF},
  upCF = If[nInv == 0, 0,
    ContinuedFractionK[-schwAlpha[nInv - i, ww] schwGamma[nInv - i + 1, ww],
      schwBeta[nInv - i, ww], {i, 1, nInv}]
  ];
  downCF = lentzCF[ww, nInv, maxIter];
  schwBeta[nInv, ww] + upCF + downCF
];

Print["=== High-precision QNM: Modified Lentz ==="];
Print["wp = ", wp];

omGuess = SetPrecision[37367168441804183579/10^20 - 8896231568893569828/10^20 I, wp];
Print["Guess: ", N[omGuess, 20]];

(* Test convergence at nInv=0 *)
Print["\n--- Convergence test at nInv=0 ---"];
Do[
  Module[{val = leaverEq[omGuess, 0, maxIter]},
    Print["maxIter=", maxIter, ": |L| = ", N[Abs[val], 8], " Prec=", Round[Precision[val]]];
  ],
{maxIter, {500, 1000, 2000, 5000, 10000, 20000}}];

(* Test with different nInv *)
Print["\n--- Different nInv (maxIter=10000) ---"];
Do[
  Module[{val = leaverEq[omGuess, nInv, 10000]},
    Print["nInv=", nInv, ": |L| = ", N[Abs[val], 8], " Prec=", Round[Precision[val]]];
  ],
{nInv, {0, 5, 10}}];

(* FindRoot *)
Print["\n--- FindRoot ---"];
sol = Quiet[FindRoot[
  {Re[leaverEq[x + I y, 0, 10000]] == 0,
   Im[leaverEq[x + I y, 0, 10000]] == 0},
  {x, SetPrecision[Re[omGuess], wp + 10]},
  {y, SetPrecision[Im[omGuess], wp + 10]},
  WorkingPrecision -> wp, MaxIterations -> 100, PrecisionGoal -> wp - 5
], {FindRoot::lstol, FindRoot::cvmit}];

omegaHP = SetPrecision[(x + I y) /. sol, wp];
Print["omega = ", N[omegaHP, 80]];
Print["Precision = ", Precision[omegaHP]];

res = leaverEq[omegaHP, 0, 10000];
Print["|residual| = ", N[Abs[res], 5], " Prec=", Round[Precision[res]]];

Put[omegaHP, "tests/qnm_hp_value.m"];
Print["\nSaved to tests/qnm_hp_value.m"];
