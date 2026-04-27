(* Iterative high-precision QNM frequency computation *)
(* Strategy: Leaver IC at r=3 + asymptotic BC at r=50, match Wronskian at r=10 *)
(* Newton refinement doubles precision at each step *)

wp = 100;
s = 2; l = 2; MM = 1;
rp = 2; rm = 0;
beta0 = s^2 - 1;
lambda = l(l + 1) - s(s + 1);

(* Schwarzschild Leaver recurrence coefficients *)
schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - l(l + 1) + beta0;
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - beta0 - 1;

(* Compute Leaver coefficients at given precision *)
leaverCoeffs[omega_, nMax_, prec_] := Module[{a, w = SetPrecision[omega, prec]},
  a = Table[SetPrecision[0, prec], nMax + 1];
  a[[1]] = SetPrecision[1, prec];
  If[nMax >= 1, a[[2]] = -schwBeta[0, w]/schwAlpha[0, w]];
  Do[a[[n + 1]] = -(schwBeta[n - 1, w] a[[n]] + schwGamma[n - 1, w] a[[n - 1]])/schwAlpha[n - 1, w],
    {n, 2, nMax}];
  a
];

(* Evaluate Leaver series at real r for {R, R'} *)
leaverEval[omega_, coeffs_, rVal_, prec_] := Module[
  {w = SetPrecision[omega, prec], r = SetPrecision[rVal, prec],
   u, sigP, pf, sm, dsm, dudr, dlnPf, nMax},
  nMax = Length[coeffs] - 1;
  u = (r - rp)/(r - rm);
  sigP = 2 w;
  pf = Exp[I w r] (r - rp)^(-I sigP) (r - rm)^(2 I w + I sigP);
  sm = coeffs[[nMax + 1]];
  Do[sm = sm u + coeffs[[n + 1]], {n, nMax - 1, 0, -1}];
  dsm = nMax coeffs[[nMax + 1]];
  Do[dsm = dsm u + n coeffs[[n + 1]], {n, nMax - 1, 1, -1}];
  dudr = (rm - rp)/(r - rm)^2;
  dlnPf = I w + (-I sigP)/(r - rp) + (2 I w + I sigP)/(r - rm);
  {pf sm, pf dlnPf sm + pf dsm dudr}
];

(* Wronskian function *)
wronskian[omRe_?NumericQ, omIm_?NumericQ] := Module[
  {omega, rStart, rMatch, rFar, coeffs,
   R0in, R0pin, solIn, RinM, RpinM,
   R0out, R0pout, solOut, RoutM, RpoutM,
   vFn, W},

  omega = SetPrecision[omRe + I omIm, wp];
  rStart = SetPrecision[3, wp];
  rMatch = SetPrecision[10, wp];
  rFar = SetPrecision[50, wp];

  coeffs = leaverCoeffs[omega, 60, wp];
  {R0in, R0pin} = leaverEval[omega, coeffs, 3, wp];

  vFn[r_] := Module[{dd = r^2 - 2 r, kk = omega r^2},
    (kk^2 + 2 I s (r - 1) kk)/dd + 4 I s omega r + lambda];

  solIn = Quiet[NDSolve[{
    (r^2 - 2 r) Rin''[r] + (s + 1)(2 r - 2) Rin'[r] + vFn[r] Rin[r] == 0,
    Rin[rStart] == R0in,
    Rin'[rStart] == R0pin
  }, Rin, {r, rStart, rMatch},
    WorkingPrecision -> wp, MaxSteps -> Infinity,
    Method -> "StiffnessSwitching"
  ], {NDSolve::precw}];

  If[Head[solIn] === NDSolve || solIn === {}, Return[SetPrecision[10^10, wp]]];

  RinM = (Rin /. solIn[[1]])[rMatch];
  RpinM = (Rin /. solIn[[1]])'[rMatch];

  R0out = Exp[I omega rFar] rFar^(s + 2 I omega);
  R0pout = R0out (I omega + (s + 2 I omega)/rFar);

  solOut = Quiet[NDSolve[{
    (r^2 - 2 r) Rout''[r] + (s + 1)(2 r - 2) Rout'[r] + vFn[r] Rout[r] == 0,
    Rout[rFar] == R0out,
    Rout'[rFar] == R0pout
  }, Rout, {r, rMatch, rFar},
    WorkingPrecision -> wp, MaxSteps -> Infinity,
    Method -> "StiffnessSwitching"
  ], {NDSolve::precw}];

  If[Head[solOut] === NDSolve || solOut === {}, Return[SetPrecision[10^10, wp]]];

  RoutM = (Rout /. solOut[[1]])[rMatch];
  RpoutM = (Rout /. solOut[[1]])'[rMatch];

  W = RinM RpoutM - RpinM RoutM;
  W
];

(* Initial guess from spectral method — Ndiv=80 result *)
omGuessR = SetPrecision[37367168441804183579/10^20, wp];
omGuessI = SetPrecision[-8896231568893569828/10^20, wp];

Print["=== Iterative QNM Refinement ==="];
Print["Spectral guess: ", N[omGuessR + I omGuessI, 20]];

Print["\nTesting Wronskian..."];
W0 = wronskian[omGuessR, omGuessI];
Print["|W| = ", N[Abs[W0], 10]];
Print["Prec(W) = ", Precision[W0]];

If[Abs[N[W0]] < 10^10,
  Print["\nRunning FindRoot..."];
  sol = Quiet[FindRoot[
    {Re[wronskian[x, y]] == 0, Im[wronskian[x, y]] == 0},
    {x, omGuessR}, {y, omGuessI},
    WorkingPrecision -> wp, MaxIterations -> 50, PrecisionGoal -> wp - 10
  ], {FindRoot::lstol}];

  omegaHP = SetPrecision[(x + I y) /. sol, wp];
  Print["\nomega = ", N[omegaHP, 50]];
  Print["Precision = ", Precision[omegaHP]];

  Wfinal = wronskian[Re[omegaHP], Im[omegaHP]];
  Print["|W_final| = ", N[Abs[Wfinal], 10]];

  Put[omegaHP, "tests/qnm_hp_value.m"];
  Print["Saved to tests/qnm_hp_value.m"];
,
  Print["Wronskian test failed, trying simpler evaluation..."];
  (* Debug: show intermediate values *)
  Module[{omega = omGuessR + I omGuessI, coeffs, R0, R0p},
    coeffs = leaverCoeffs[omega, 60, wp];
    Print["  |a_0| = ", N[Abs[coeffs[[1]]], 5], " Prec=", Precision[coeffs[[1]]]];
    Print["  |a_10| = ", N[Abs[coeffs[[11]]], 5], " Prec=", Precision[coeffs[[11]]]];
    Print["  |a_30| = ", N[Abs[coeffs[[31]]], 5], " Prec=", Precision[coeffs[[31]]]];
    Print["  |a_60| = ", N[Abs[coeffs[[61]]], 5], " Prec=", Precision[coeffs[[61]]]];
    {R0, R0p} = leaverEval[omega, coeffs, 3, wp];
    Print["  R(3) = ", N[R0, 10]];
    Print["  R'(3) = ", N[R0p, 10]];
    Print["  |R(3)| = ", N[Abs[R0], 10], " Prec=", Precision[R0]];
  ];
];
