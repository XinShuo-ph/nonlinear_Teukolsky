(* ::Package:: *)
(* Second-order Teukolsky source term Q(r) *)

BeginPackage["SourceTerm`", {"KerrGeometry`", "NewmanPenrose`", "TeukolskyEquation`"}];

StableDdagArray::usage = "StableDdagArray[omega, s, l, m, a, Alm, r, nDdagMax, nLeaver, wp] computes {R, D†₂R, ..., D†₂ⁿR} at complex r using numerical finite differences on Leaver series.";
RadialCoeffA1::usage = "RadialCoeffA1[r, omega, m, a] returns A₁(r) for second-order source.";
RadialCoeffA2::usage = "RadialCoeffA2[r, omega, m, a] returns A₂(r) for second-order source.";
SourceQSchwarzschild::usage = "SourceQSchwarzschild[omega, l, m, Alm, r, wp] computes second-order source Q(r) for Schwarzschild (l_Q=2l channel).";

Begin["`Private`"];

M = 1;

(* Evaluate R(r) from Leaver series at a set of points *)
evalR[omega_, s_, l_, m_, a_, Alm_, rPts_List, nLeaver_, wp_] := Module[
  {coeffs, rp, rm, sigma, results},
  coeffs = LeaverCoefficients[omega, s, l, m, a, Alm, nLeaver, "Method" -> "Backward", "WorkingPrecision" -> wp];
  rp = SetPrecision[1 + Sqrt[1 - a^2], wp];
  rm = SetPrecision[1 - Sqrt[1 - a^2], wp];
  sigma = SetPrecision[(2 omega rp - m a)/(rp - rm), wp];
  
  results = Table[
    Module[{xi, pref, sumVal},
      xi = SetPrecision[(r - rp)/(r - rm), wp];
      pref = SetPrecision[(r - rp)^(-1 - s + I omega + I sigma) (r - rm)^(-s - I omega + I sigma) Exp[I omega r], wp];
      sumVal = SetPrecision[0, wp];
      Do[sumVal += coeffs[[n + 1]] xi^n, {n, 0, nLeaver - 1}];
      SetPrecision[pref sumVal, wp]
    ],
  {r, rPts}];
  results
];

(* Numerical D†₂ using finite differences *)
(* D†_n f = df/dr - iK/Δ f + 2n(r-M)/Δ f *)
numericalDdag[n_, fVals_List, rPts_List, omega_, m_, a_, h_, wp_] := Module[
  {nPts, result, delta, K, dfdx, midIdx},
  nPts = Length[fVals];
  midIdx = (nPts + 1)/2;
  result = Table[
    delta = SetPrecision[KerrDelta[rPts[[i]], a], wp];
    K = SetPrecision[KerrK[rPts[[i]], omega, m, a], wp];
    dfdx = SetPrecision[(fVals[[i + 1]] - fVals[[i - 1]])/(2 h), wp];
    SetPrecision[dfdx - I K/delta fVals[[i]] + 2 n (rPts[[i]] - M)/delta fVals[[i]], wp]
  , {i, 2, nPts - 1}];
  result
];

StableDdagArray[omega_, s_, l_, m_, a_, Alm_, rVal_, nDdagMax_Integer, nLeaver_Integer, wp_Integer] := Module[
  {h, nStencil, rPts, fVals, ddagResults, currentVals, currentPts},
  
  h = SetPrecision[10^(-Round[wp/4]), wp];
  nStencil = 2 nDdagMax + 3;
  
  rPts = Table[SetPrecision[rVal + (i - (nStencil + 1)/2) h, wp], {i, 1, nStencil}];
  
  fVals = evalR[omega, s, l, m, a, Alm, rPts, nLeaver, wp];
  
  ddagResults = {};
  currentVals = fVals;
  currentPts = rPts;
  
  Do[
    midIdx = (Length[currentVals] + 1)/2;
    AppendTo[ddagResults, currentVals[[midIdx]]];
    
    If[k <= nDdagMax,
      currentVals = numericalDdag[2, currentVals, currentPts, omega, m, a, h, wp];
      currentPts = currentPts[[2 ;; -2]];
    ];
  , {k, 0, nDdagMax}];
  
  ddagResults
];

(* === Radial coefficients (Schwarzschild, Paper I eq. B4-B8) === *)
RadialCoeffA1[r_, omega_, m_, a_] := Module[{delta},
  delta = KerrDelta[r, a];
  3/(2 delta)
];

RadialCoeffA2[r_, omega_, m_, a_] := Module[{delta},
  delta = KerrDelta[r, a];
  -3/(2 delta)
];

(* === Angular coupling for (2,2)×(2,2)→(4,4) in Schwarzschild === *)
schwCoupling2244[] := Module[{cg},
  cg = 3 Sqrt[2/35] Sqrt[5/(4 Pi)];
  <|"cg1" -> cg, "cg2" -> cg|>
];

(* === Source Q(r) for Schwarzschild === *)
SourceQSchwarzschild[omega_, l_, m_, Alm_, rVal_, wp_Integer] := Module[
  {ddagArr, R0, dR, d2R, A1, A2, cg, Q},
  
  ddagArr = StableDdagArray[omega, -2, l, m, 0, Alm, rVal, 2, 200, wp];
  R0 = ddagArr[[1]];
  dR = ddagArr[[2]];
  d2R = ddagArr[[3]];
  
  A1 = SetPrecision[RadialCoeffA1[rVal, omega, m, 0], wp];
  A2 = SetPrecision[RadialCoeffA2[rVal, omega, m, 0], wp];
  
  cg = schwCoupling2244[];
  
  Q = cg["cg1"] A1 dR^2 + cg["cg2"] A2 R0 d2R;
  SetPrecision[Q, wp]
];

End[];

EndPackage[];
