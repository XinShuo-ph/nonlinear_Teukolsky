(* High-precision QNM frequency via ODE shooting method *)
(* Integrate ingoing from horizon, outgoing from infinity, match Wronskian *)

wp = 100;
s = 2; l = 2; MM = 1;
rp = SetPrecision[2, wp];
lambda = SetPrecision[l(l + 1) - s(s + 1), wp];

deltaFn[r_] := r^2 - 2 r;
KFn[r_, omega_] := r^2 omega;
VFn[r_, omega_] := (KFn[r, omega]^2 + 2 I s (r - 1) KFn[r, omega])/deltaFn[r] + 4 I s omega r + lambda;

wronskian[omRe_?NumericQ, omIm_?NumericQ] := Module[
  {omega, rStart, rMatch, rFar,
   horizExp, R0in, R0pin, solIn, RinM, RpinM,
   R0out, R0pout, solOut, RoutM, RpoutM,
   eps, W},

  omega = SetPrecision[omRe + I omIm, wp];
  eps = SetPrecision[10^(-4), wp];
  rStart = rp + eps;
  rMatch = SetPrecision[10, wp];
  rFar = SetPrecision[50, wp];

  horizExp = -s - 2 I omega;
  R0in = eps^horizExp;
  R0pin = horizExp eps^(horizExp - 1);

  solIn = Quiet[NDSolve[{
    deltaFn[r] Rin''[r] + (s + 1)(2 r - 2) Rin'[r] + VFn[r, omega] Rin[r] == 0,
    Rin[rStart] == R0in,
    Rin'[rStart] == R0pin
  }, Rin, {r, rStart, rMatch},
    WorkingPrecision -> wp, MaxSteps -> 100000,
    Method -> "StiffnessSwitching"
  ], {NDSolve::precw}];

  If[Head[solIn[[1]]] =!= Rule, Return[SetPrecision[10^10, wp]]];

  RinM = (Rin /. solIn[[1]])[rMatch];
  RpinM = (Rin /. solIn[[1]])'[rMatch];

  R0out = Exp[I omega rFar] rFar^(s + 2 I omega);
  R0pout = R0out (I omega + (s + 2 I omega)/rFar);

  solOut = Quiet[NDSolve[{
    deltaFn[r] Rout''[r] + (s + 1)(2 r - 2) Rout'[r] + VFn[r, omega] Rout[r] == 0,
    Rout[rFar] == R0out,
    Rout'[rFar] == R0pout
  }, Rout, {r, rMatch, rFar},
    WorkingPrecision -> wp, MaxSteps -> 100000,
    Method -> "StiffnessSwitching"
  ], {NDSolve::precw}];

  If[Head[solOut[[1]]] =!= Rule, Return[SetPrecision[10^10, wp]]];

  RoutM = (Rout /. solOut[[1]])[rMatch];
  RpoutM = (Rout /. solOut[[1]])'[rMatch];

  W = RinM RpoutM - RpinM RoutM;
  W
];

omGuessR = SetPrecision[37367168441804183579428769974028571432535365438429072252845/10^49, wp];
omGuessI = SetPrecision[-8896231568893569827984414806828141853276984274855177997863/10^49, wp];

Print["=== QNM Shooting Method ==="];
Print["Testing Wronskian at spectral guess..."];
W0 = wronskian[omGuessR, omGuessI];
Print["|W| = ", N[Abs[W0], 10]];
Print["Prec(W) = ", Precision[W0]];

Print["\nRunning FindRoot..."];
sol = Quiet[FindRoot[
  {Re[wronskian[x, y]] == 0, Im[wronskian[x, y]] == 0},
  {x, omGuessR}, {y, omGuessI},
  WorkingPrecision -> wp, MaxIterations -> 50, PrecisionGoal -> wp - 10
], {FindRoot::lstol}];

omegaHP = SetPrecision[(x + I y) /. sol, wp];
Print["omega = ", N[omegaHP, 50]];
Print["Precision = ", Precision[omegaHP]];

Wfinal = wronskian[Re[omegaHP], Im[omegaHP]];
Print["|W_final| = ", N[Abs[Wfinal], 10]];

(* Save for use by other scripts *)
Put[omegaHP, "tests/qnm_hp_value.m"];
Print["Saved to tests/qnm_hp_value.m"];
