(* Debug the Wronskian computation *)
wp = 60;
s = 2; l = 2;
rp = 2; rm = 0;
beta0 = s^2 - 1;
lambda = l(l + 1) - s(s + 1);

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - l(l + 1) + beta0;
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - beta0 - 1;

leaverCoeffs[omega_, nMax_, prec_] := Module[{a, w = SetPrecision[omega, prec]},
  a = Table[SetPrecision[0, prec], nMax + 1];
  a[[1]] = SetPrecision[1, prec];
  If[nMax >= 1, a[[2]] = -schwBeta[0, w]/schwAlpha[0, w]];
  Do[a[[n + 1]] = -(schwBeta[n - 1, w] a[[n]] + schwGamma[n - 1, w] a[[n - 1]])/schwAlpha[n - 1, w],
    {n, 2, nMax}];
  a
];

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

omega = SetPrecision[37367168441804183579/10^20 - 8896231568893569828/10^20 I, wp];
Print["omega = ", N[omega, 20]];
Print["|omega| = ", N[Abs[omega], 10]];

(* Leaver IC at r=3 *)
coeffs = leaverCoeffs[omega, 60, wp];
{R0in, R0pin} = leaverEval[omega, coeffs, 3, wp];
Print["\n=== Ingoing solution (from Leaver) ==="];
Print["R_in(3) = ", N[R0in, 10]];
Print["R_in'(3) = ", N[R0pin, 10]];

(* Propagate ingoing to r=10 *)
vFn[r_, om_] := Module[{dd = r^2 - 2 r, kk = om r^2},
  (kk^2 + 2 I s (r - 1) kk)/dd + 4 I s om r + lambda];

rMatch = SetPrecision[10, wp];
rStart = SetPrecision[3, wp];

solIn = Quiet[NDSolve[{
  (r^2 - 2 r) Rin''[r] + (s + 1)(2 r - 2) Rin'[r] + vFn[r, omega] Rin[r] == 0,
  Rin[rStart] == R0in,
  Rin'[rStart] == R0pin
}, Rin, {r, rStart, rMatch},
  WorkingPrecision -> wp, MaxSteps -> Infinity,
  Method -> "StiffnessSwitching"
], {NDSolve::precw}];

RinM = (Rin /. solIn[[1]])[rMatch];
RpinM = (Rin /. solIn[[1]])'[rMatch];
Print["\nR_in(10) = ", N[RinM, 10]];
Print["R_in'(10) = ", N[RpinM, 10]];
Print["|R_in(10)| = ", N[Abs[RinM], 10]];

(* Outgoing solution from large r *)
(* Include first correction to asymptotic expansion *)
(* R_out = e^{i omega r} r^{s+2i omega} (1 + g1/r + ...) *)
(* g1 from substituting into Teukolsky eq at large r *)

Print["\n=== Outgoing BC ==="];
Module[{sigma, rFar, R0out, R0pout, solOut, RoutM, RpoutM, g1},
  sigma = s + 2 I omega;
  
  (* Compute g1 by requiring consistency of asymptotic expansion *)
  (* From Teukolsky eq in standard form: R'' + P R' + Q R = 0 *)
  (* P(r) = (s+1)(2r-2)/(r^2-2r) ≈ (2s+2)/r - (2s+2)/r^2 + ... *)
  (* Q(r) = V(r)/(r^2-2r) ≈ omega^2 + (2is*omega + 4is*omega)/r + ... *)
  (* For R = e^{i w r} r^sigma (1 + g1/r): *)
  (* g1 = -(sigma^2 + sigma(2i omega - 1) + lambda)/(2 i omega) *)
  (* Actually from Leaver/Sasaki: g1 = (lambda + s(s+1) + 2s(s+1)i omega ... ) *)
  (* Let me compute g1 numerically from ODE *)
  g1 = -(sigma(sigma - 1) + (s + 1)(2 I omega + sigma) + lambda)/(2 I omega);
  Print["g1 = ", N[g1, 10]];
  
  Do[
    rFar = SetPrecision[rr, wp];
    R0out = Exp[I omega rFar] rFar^sigma (1 + g1/rFar);
    R0pout = Exp[I omega rFar] rFar^sigma (I omega + sigma/rFar + 
      g1(I omega - 1)/rFar + g1 sigma/rFar^2 - g1/rFar^2);
    
    solOut = Quiet[NDSolve[{
      (r^2 - 2 r) Rout''[r] + (s + 1)(2 r - 2) Rout'[r] + vFn[r, omega] Rout[r] == 0,
      Rout[rFar] == R0out,
      Rout'[rFar] == R0pout
    }, Rout, {r, rMatch, rFar},
      WorkingPrecision -> wp, MaxSteps -> Infinity,
      Method -> "StiffnessSwitching"
    ], {NDSolve::precw}];
    
    RoutM = (Rout /. solOut[[1]])[rMatch];
    RpoutM = (Rout /. solOut[[1]])'[rMatch];
    
    W = RinM RpoutM - RpinM RoutM;
    Print["rFar=", rr, ": R_out(10) = ", N[RoutM, 8], " |W| = ", N[Abs[W], 8]];
  , {rr, {50, 100, 200, 500}}];
];
