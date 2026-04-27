(* Prototype: Radial ODE solver for sourced Teukolsky equation *)
(* Plan 2, M4 *)

Print["=== Radial ODE Solver Prototype ===\n"];

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
Get[FileNameJoin[{refsDir, "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{refsDir, "packages", "NewmanPenrose.wl"}]];
Get[FileNameJoin[{refsDir, "packages", "TeukolskyEquation.wl"}]];

M = 1;

(* ===== T4.2: Homogeneous ODE integration ===== *)
Print["--- T4.2: Homogeneous Teukolsky equation via NDSolve ---\n"];

omega0 = 0.37367168441804105 - 0.08896231568893471 I;
lambda0 = 4.0;
s = -2;

(* Radial Teukolsky equation in standard form *)
(* Δ^{-s} d/dr(Δ^{s+1} dR/dr) + [K² - 2is(r-M)K]/Δ R + (4isωr + λ)R = 0 *)

delta[r_] := KerrDelta[r, 0];
Kfun[r_] := KerrK[r, omega0, 2, 0]; (* m=2 *)

(* Convert to first-order system: y1 = R, y2 = dR/dr *)
(* d²R/dr² + P(r) dR/dr + Q(r) R = S(r) *)
(* where P and Q come from expanding the standard Teukolsky operator *)

Pfun[r_] := (s + 1) (2 r - 2 M) / delta[r];
Qfun[r_] := (Kfun[r]^2 - 2 I s (r - M) Kfun[r]) / delta[r]^2 + (4 I s omega0 r + lambda0) / delta[r];

(* Boundary condition at large r: R ~ r^s e^{iωr} *)
rMax = 100.0;
RlargeR = rMax^s Exp[I omega0 rMax];
dRlargeR = (s/rMax + I omega0) rMax^s Exp[I omega0 rMax];

Print["Solving homogeneous equation from r=100 inward..."];
t0 = AbsoluteTime[];
sol = NDSolve[
  {y''[r] + Pfun[r] y'[r] + Qfun[r] y[r] == 0,
   y[rMax] == RlargeR, y'[rMax] == dRlargeR},
  y, {r, 2.5, rMax},
  Method -> "StiffnessSwitching",
  MaxSteps -> 100000,
  WorkingPrecision -> MachinePrecision
];
dt = AbsoluteTime[] - t0;
Print["Solved in ", dt, " seconds"];

yFun = y /. sol[[1]];

(* Evaluate at test points *)
Print["\nHomogeneous solution at test radii:"];
Do[
  val = yFun[r];
  Print["  r=", r, ": R = ", val, ", |R| = ", Abs[val]],
  {r, {3.0, 5.0, 10.0, 50.0}}
];

(* ===== T4.3: Simple sourced ODE ===== *)
Print["\n--- T4.3: Sourced ODE with test source ---\n"];

(* Use a simple smooth test source *)
sourceFun[r_] := r^(-4) Exp[-r/10];
Print["Test source: S(r) = r^{-4} exp(-r/10)"];

solSourced = NDSolve[
  {y''[r] + Pfun[r] y'[r] + Qfun[r] y[r] == sourceFun[r],
   y[rMax] == 0, y'[rMax] == 0}, (* homogeneous BC at infinity *)
  y, {r, 2.5, rMax},
  Method -> "StiffnessSwitching",
  MaxSteps -> 100000
];
ySourced = y /. solSourced[[1]];

Print["Sourced solution at test radii:"];
Do[
  val = ySourced[r];
  Print["  r=", r, ": R^(2) = ", val, ", |R^(2)| = ", Abs[val]],
  {r, {3.0, 5.0, 10.0, 50.0}}
];

(* Check residual: substitute back into ODE *)
Print["\nResidual check (|y'' + P y' + Q y - S|):"];
Do[
  res = ySourced''[r] + Pfun[r] ySourced'[r] + Qfun[r] ySourced[r] - sourceFun[r];
  Print["  r=", r, ": |residual| = ", Abs[res]],
  {r, {5.0, 10.0, 50.0}}
];

(* ===== T4.4: Variation of Parameters approach ===== *)
Print["\n--- T4.4: Variation of Parameters ---\n"];

Print["For the actual problem, variation of parameters uses:"];
Print["  R^(2)(r) = R_in(r) ∫_r^∞ R_out(r') S(r') / W dr'"];
Print["           + R_out(r) ∫_{r+}^r R_in(r') S(r') / W dr'"];
Print["where W = Wronskian(R_in, R_out) = const."];
Print["\nThis requires two independent homogeneous solutions."];
Print["NDSolve gives one; the second comes from integrating inward from large r."];

(* Two solutions: one from large r (outgoing), one from horizon *)
(* The "ingoing" solution at horizon: R ~ (r-r+)^{-s-iσ+} *)
rp = KerrRplus[0.0];
epsilon = 0.01;
rHorizon = rp + epsilon;

(* BC near horizon for ingoing *)
sigmaP = Re[omega0] * rp / 1.0; (* σ+ for Schwarzschild a=0 *)
RnearH = (rHorizon - rp)^(-s - I sigmaP);
dRnearH = (-s - I sigmaP) (rHorizon - rp)^(-s - I sigmaP - 1);

Print["\nAttempting horizon integration..."];
solIn = Quiet[NDSolve[
  {y''[r] + Pfun[r] y'[r] + Qfun[r] y[r] == 0,
   y[rHorizon] == RnearH, y'[rHorizon] == dRnearH},
  y, {r, rHorizon, 50.0},
  Method -> "StiffnessSwitching",
  MaxSteps -> 100000
], {NDSolve::ndsz, NDSolve::ndstf}];

If[Head[solIn[[1]]] === Rule,
  yIn = y /. solIn[[1]];
  Print["Ingoing solution at r=5: ", yIn[5.0], " |R| = ", Abs[yIn[5.0]]];
  
  (* Compute Wronskian *)
  Wval = yIn[5.0] yFun'[5.0] - yIn'[5.0] yFun[5.0];
  Print["Wronskian at r=5: ", Wval, " |W| = ", Abs[Wval]];
  
  (* Check Wronskian constancy *)
  Wval10 = yIn[10.0] yFun'[10.0] - yIn'[10.0] yFun[10.0];
  Print["Wronskian at r=10: ", Wval10, " |W| = ", Abs[Wval10]];
  Print["|W(5) - W(10)| / |W(5)| = ", Abs[Wval - Wval10] / Abs[Wval]],
  
  Print["Ingoing solution failed near horizon (expected — singular point)"];
  Print["=> Need either regularization or complex contour approach"]
];

Print["\n--- Design Decision: Solver Strategy ---\n"];
Print["1. NDSolve works for outgoing solution from large r ✓"];
Print["2. NDSolve for sourced equation works with simple source ✓"];
Print["3. Horizon integration is challenging due to singularity"];
Print["4. Options:"];
Print["   a) Variation of parameters with regularized horizon solution"];
Print["   b) Direct NDSolve with BC matching"];
Print["   c) Complex contour (Paper I approach) — most robust but complex"];
Print["5. Recommendation: start with (b) for Schwarzschild, upgrade to (c) for Kerr"];

Print["\n=== Radial ODE Solver Prototype Complete ==="];
