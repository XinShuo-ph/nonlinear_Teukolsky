(* ::Package:: *)

BeginPackage["RadialSolver`", {"KerrGeometry`", "NewmanPenrose`", "TeukolskyEquation`", "TeukolskyRadial`"}];

HomogeneousSolutionIn::usage = "HomogeneousSolutionIn[s, omega, m, a, lambda, r, nMax] returns the ingoing homogeneous solution (Leaver series). Ingoing at horizon.";
HomogeneousSolutionOut::usage = "HomogeneousSolutionOut[s, omega, m, a, lambda, rRange] returns {InterpolatingFunction, normalization} for the outgoing solution. BC: r^s e^{i omega r} at large r.";
ComputeWronskian::usage = "ComputeWronskian[s, omega, m, a, lambda, r, nMax, outSol] returns the Wronskian W(r) = R_in R'_out - R'_in R_out.";
NDSolveSourced::usage = "NDSolveSourced[s, omega, m, a, lambda, sourceFun, rRange] solves the sourced Teukolsky equation via NDSolve. Returns InterpolatingFunction.";
ExtractAsymptoticAmplitude::usage = "ExtractAsymptoticAmplitude[sol, omega, s, rFit] extracts Z_inf from R(r) ~ Z_inf r^{s-3} e^{i omega r} at large r.";

Begin["`Private`"];

M = 1;

(* === Ingoing solution: Leaver series (natural at horizon) === *)
HomogeneousSolutionIn[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, nMax_Integer:100] :=
  LeaverRadialFunction[s, omega, m, a, lambda, r, nMax];

(* === Outgoing solution: NDSolve from large r inward === *)
HomogeneousSolutionOut[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, rRange_List] := Module[
  {rMin, rMax, delta, Kfun, Pfun, Qfun, RlargeR, dRlargeR, sol, yFun},
  
  {rMin, rMax} = rRange;
  
  delta[r_] := KerrDelta[r, a];
  Kfun[r_] := KerrK[r, omega, m, a];
  
  Pfun[r_] := (s + 1) (2 r - 2 M) / delta[r];
  Qfun[r_] := (Kfun[r]^2 - 2 I s (r - M) Kfun[r]) / delta[r]^2 +
               (4 I s omega r + lambda) / delta[r];
  
  RlargeR = rMax^s Exp[I omega rMax];
  dRlargeR = (s/rMax + I omega) rMax^s Exp[I omega rMax];
  
  sol = NDSolve[
    {y''[r] + Pfun[r] y'[r] + Qfun[r] y[r] == 0,
     y[rMax] == RlargeR, y'[rMax] == dRlargeR},
    y, {r, rMin, rMax},
    Method -> "StiffnessSwitching",
    MaxSteps -> 100000,
    WorkingPrecision -> MachinePrecision
  ];
  
  yFun = y /. sol[[1]];
  {yFun, RlargeR}
];

(* === Wronskian === *)
ComputeWronskian[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, nMax_Integer:100, outSol_:None] := Module[
  {rIn, drIn, dr = 10^-5, rOut, drOut, yOut},
  
  rIn = HomogeneousSolutionIn[s, omega, m, a, lambda, r, nMax];
  drIn = (HomogeneousSolutionIn[s, omega, m, a, lambda, r + dr, nMax] -
          HomogeneousSolutionIn[s, omega, m, a, lambda, r - dr, nMax]) / (2 dr);
  
  If[outSol === None,
    Return[$Failed]
  ];
  
  yOut = outSol;
  rOut = yOut[r];
  drOut = yOut'[r];
  
  rIn drOut - drIn rOut
];

(* === Sourced ODE via NDSolve === *)
NDSolveSourced[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, sourceFun_, rRange_List] := Module[
  {rMin, rMax, delta, Kfun, Pfun, Qfun, sol, yFun},
  
  {rMin, rMax} = rRange;
  
  delta[r_] := KerrDelta[r, a];
  Kfun[r_] := KerrK[r, omega, m, a];
  
  Pfun[r_] := (s + 1) (2 r - 2 M) / delta[r];
  Qfun[r_] := (Kfun[r]^2 - 2 I s (r - M) Kfun[r]) / delta[r]^2 +
               (4 I s omega r + lambda) / delta[r];
  
  sol = NDSolve[
    {y''[r] + Pfun[r] y'[r] + Qfun[r] y[r] == sourceFun[r],
     y[rMax] == 0, y'[rMax] == 0},
    y, {r, rMin, rMax},
    Method -> "StiffnessSwitching",
    MaxSteps -> 100000,
    WorkingPrecision -> MachinePrecision
  ];
  
  y /. sol[[1]]
];

(* === Asymptotic Amplitude Extraction === *)
ExtractAsymptoticAmplitude[sol_, omega_?NumericQ, s_Integer, rFit_?NumericQ] := Module[
  {Rval, phase},
  Rval = sol[rFit];
  phase = Exp[I omega rFit] rFit^(s);
  Rval / phase
];

End[];

EndPackage[];
