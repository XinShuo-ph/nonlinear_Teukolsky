(* ::Package:: *)

BeginPackage["TeukolskyRadial`", {"KerrGeometry`", "NewmanPenrose`", "TeukolskyEquation`"}];

LeaverCoefficients::usage = "LeaverCoefficients[s, omega, m, a, lambda, nMax] returns a list of Leaver series coefficients {a_0, ..., a_nMax}.";
LeaverRadialFunction::usage = "LeaverRadialFunction[s, omega, m, a, lambda, r, nMax] evaluates the Leaver series for the Teukolsky radial function R(r).";
LeaverRadialDerivative::usage = "LeaverRadialDerivative[s, omega, m, a, lambda, r, k, nMax] returns d^k R/dr^k via differentiation of the Leaver series.";
DdagChainR::usage = "DdagChainR[n, s, omega, m, a, lambda, r, nMax] computes D†₂ⁿ applied to R(r). D†₂ = d/dr + iK/Delta + 2*2*(r-M)/Delta.";

Begin["`Private`"];

M = 1;

(* Leaver series parameters *)
sigmaP[omega_, m_, a_] := Module[{rp = KerrRplus[a]},
  If[a == 0 || a == 0., 2 M omega, (omega rp - a m / 2) / Sqrt[1 - a^2]]
];

bSqrt[a_] := If[a == 0 || a == 0., 1.0, Sqrt[1 - a^2]];

(* Recurrence coefficients for the Leaver series *)
leaverAlphaL[n_, c0_] := n^2 + (c0 + 1) n + c0;

leaverBetaL[n_, c1_, c3_] := -2 n^2 + (2 + c1) n + c3;

leaverGammaL[n_, c2_, c4_] := n^2 + (c2 - 3) n + c4 - c2 + 2;

LeaverCoefficients[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, nMax_Integer] := Module[
  {coeffs, sp, b, rp, c0, c1, c2, c3, c4},
  
  sp = sigmaP[omega, m, a];
  b = bSqrt[a];
  rp = KerrRplus[a];
  
  c0 = 1 - s - 2 I sp;
  c1 = -4 + 4 I sp + 4 I rp omega;
  c2 = s + 3 - 4 I omega - 2 I sp;
  c3 = 4 omega^2 (2 + 2 b) - lambda - 4 a m omega - s - 1 + 2 (1 + b) I omega + (8 omega + 2 I) sp;
  c4 = s + 1 - (2 s + 1) I omega - (8 omega + 2 I) sp;
  
  coeffs = ConstantArray[0. + 0. I, nMax + 1];
  coeffs[[1]] = 1.0;
  If[nMax >= 1,
    coeffs[[2]] = -leaverBetaL[0, c1, c3] / leaverAlphaL[0, c0];
  ];
  Do[
    coeffs[[n + 1]] = -(leaverBetaL[n - 1, c1, c3] coeffs[[n]] +
      leaverGammaL[n - 1, c2, c4] coeffs[[n - 1]]) / leaverAlphaL[n - 1, c0],
    {n, 2, nMax}
  ];
  coeffs
];

LeaverRadialFunction[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, nMax_Integer:100] := Module[
  {rp, rm, coeffs, xL, prefactor, seriesSum, sp},
  
  rp = KerrRplus[a];
  rm = KerrRminus[a];
  sp = sigmaP[omega, m, a];
  coeffs = LeaverCoefficients[s, omega, m, a, lambda, nMax];
  xL = (r - rp) / (r - rm);
  
  prefactor = Exp[I omega r] (r - rp)^(-s - I sp) (r - rm)^(-1 - s + 2 I omega + I sp);
  seriesSum = Sum[coeffs[[n + 1]] xL^n, {n, 0, nMax}];
  
  prefactor * seriesSum
];

LeaverRadialDerivative[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, k_Integer, nMax_Integer:100] := Module[
  {dr = 10^-5, vals, dkR},
  If[k == 0, Return[LeaverRadialFunction[s, omega, m, a, lambda, r, nMax]]];
  If[k == 1,
    Return[(LeaverRadialFunction[s, omega, m, a, lambda, r + dr, nMax] -
            LeaverRadialFunction[s, omega, m, a, lambda, r - dr, nMax]) / (2 dr)]
  ];
  (* Higher derivatives via recursive central difference *)
  vals = Table[
    LeaverRadialDerivative[s, omega, m, a, lambda, r + j dr, k - 1, nMax],
    {j, -1, 1}
  ];
  (vals[[3]] - vals[[1]]) / (2 dr)
];

DdagChainR[0, s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, nMax_Integer:100] :=
  LeaverRadialFunction[s, omega, m, a, lambda, r, nMax];

DdagChainR[n_Integer, s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, nMax_Integer:100] := Module[
  {dr = 10^-6, fPrev, dfPrev, Kv, delta},
  fPrev = DdagChainR[n - 1, s, omega, m, a, lambda, r, nMax];
  dfPrev = (DdagChainR[n - 1, s, omega, m, a, lambda, r + dr, nMax] -
            DdagChainR[n - 1, s, omega, m, a, lambda, r - dr, nMax]) / (2 dr);
  Kv = KerrK[r, omega, m, a];
  delta = KerrDelta[r, a];
  dfPrev + I Kv / delta fPrev + 2 * 2 (r - M) / delta fPrev
] /; n > 0;

End[];

EndPackage[];
