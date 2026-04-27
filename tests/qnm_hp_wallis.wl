(* High-precision QNM via forward Wallis/Lentz method *)
(* Forward CF is more stable than backward for avoiding Divide::infy *)

wp = 120;
s = 2; l = 2;
beta0 = s^2 - 1;

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - l(l + 1) + beta0;
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - beta0 - 1;

TINY = SetPrecision[10^(-(wp + 15)), wp + 30];

(* Forward Wallis/modified Lentz for downward CF starting at level nInv *)
(* CF = -alpha[nInv]*gamma[nInv+1] / (beta[nInv+1] - alpha[nInv+1]*gamma[nInv+2] / ...) *)
(* Using standard modified Lentz algorithm *)
wallisCF[w_, nInv_, maxTerms_] := Module[
  {ww = SetPrecision[w, wp + 20], ak, bk,
   Aj2, Bj2, Aj1, Bj1, Aj, Bj, res, oldres, j},
  
  j = nInv + 1;
  bk = schwBeta[j, ww];
  ak = -schwAlpha[nInv, ww] schwGamma[nInv + 1, ww];
  
  Aj2 = SetPrecision[1, wp + 20]; Bj2 = SetPrecision[0, wp + 20];
  Aj1 = SetPrecision[0, wp + 20]; Bj1 = SetPrecision[1, wp + 20];
  
  Aj = bk Aj1 + ak Aj2;
  Bj = bk Bj1 + ak Bj2;
  If[Bj == 0, Bj = TINY];
  res = Aj/Bj;
  
  Do[
    j = nInv + 1 + k;
    ak = -schwAlpha[j - 1, ww] schwGamma[j, ww];
    bk = schwBeta[j, ww];
    
    Aj2 = Aj1; Bj2 = Bj1;
    Aj1 = Aj; Bj1 = Bj;
    Aj = bk Aj1 + ak Aj2;
    Bj = bk Bj1 + ak Bj2;
    
    (* Rescale to prevent overflow *)
    If[Abs[Bj] > 10^50 || Abs[Aj] > 10^50,
      Module[{sc = Max[Abs[Aj], Abs[Bj]]},
        Aj = Aj/sc; Bj = Bj/sc;
        Aj1 = Aj1/sc; Bj1 = Bj1/sc;
      ];
    ];
    
    If[Bj == 0, Bj = TINY];
    oldres = res;
    res = Aj/Bj;
    
    If[k > 100 && res == oldres, Break[]],
  {k, 1, maxTerms}];
  res
];

(* Full Leaver equation with n-th inversion *)
leaverEq[w_, nInv_, maxTerms_] := Module[{ww = SetPrecision[w, wp + 20], upCF, downCF},
  upCF = If[nInv == 0, 0,
    ContinuedFractionK[-schwAlpha[nInv - i, ww] schwGamma[nInv - i + 1, ww],
      schwBeta[nInv - i, ww], {i, 1, nInv}]
  ];
  downCF = wallisCF[ww, nInv, maxTerms];
  schwBeta[nInv, ww] + upCF + downCF
];

Print["=== High-precision QNM: Wallis/Lentz method ==="];
Print["wp = ", wp];

omGuess = SetPrecision[37367168441804183579/10^20 - 8896231568893569828/10^20 I, wp];
Print["Guess: ", N[omGuess, 20]];

(* Test convergence *)
Print["\n--- Convergence at nInv=0 ---"];
Do[
  Module[{val = leaverEq[omGuess, 0, maxT]},
    Print["maxT=", maxT, ": |L| = ", N[Abs[val], 8], " Prec=", Round[Precision[val]]];
  ],
{maxT, {500, 1000, 2000, 5000, 10000}}];

Print["\n--- Testing inversion levels (maxT=5000) ---"];
Do[
  Module[{val = leaverEq[omGuess, nInv, 5000]},
    Print["nInv=", nInv, ": |L| = ", N[Abs[val], 8], " Prec=", Round[Precision[val]]];
  ],
{nInv, {0, 2, 5, 10}}];

(* FindRoot *)
Print["\n--- FindRoot (nInv=0, maxT=5000) ---"];
sol = Quiet[FindRoot[
  {Re[leaverEq[x + I y, 0, 5000]] == 0,
   Im[leaverEq[x + I y, 0, 5000]] == 0},
  {x, SetPrecision[Re[omGuess], wp + 10]},
  {y, SetPrecision[Im[omGuess], wp + 10]},
  WorkingPrecision -> wp, MaxIterations -> 100, PrecisionGoal -> wp - 5
], {FindRoot::lstol, FindRoot::cvmit}];

omegaHP = SetPrecision[(x + I y) /. sol, wp];
Print["omega = ", N[omegaHP, 60]];
Print["Precision = ", Precision[omegaHP]];

res = leaverEq[omegaHP, 0, 5000];
Print["|residual| = ", N[Abs[res], 5], " Prec=", Round[Precision[res]]];

Put[omegaHP, "tests/qnm_hp_value.m"];
Print["\nSaved to tests/qnm_hp_value.m"];
