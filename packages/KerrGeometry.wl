(* ::Package:: *)

BeginPackage["KerrGeometry`"];

KerrDelta::usage = "KerrDelta[r, a] returns Delta = r^2 - 2 M r + a^2 with M=1.";
KerrSigma::usage = "KerrSigma[r, theta, a] returns Sigma = r^2 + a^2 Cos[theta]^2.";
KerrK::usage = "KerrK[r, omega, m, a] returns K = (r^2+a^2)omega - a m.";
KerrGamma::usage = "KerrGamma[r, theta, a] returns Gamma = r - i a Cos[theta] (= -1/rho).";
KerrGammaBar::usage = "KerrGammaBar[r, theta, a] returns GammaBar = r + i a Cos[theta] (= -1/rhobar).";
KerrRplus::usage = "KerrRplus[a] returns outer horizon r+ = M + Sqrt[M^2 - a^2] with M=1.";
KerrRminus::usage = "KerrRminus[a] returns inner horizon r- = M - Sqrt[M^2 - a^2] with M=1.";
KerrOmegaH::usage = "KerrOmegaH[a] returns horizon angular velocity a/(r+^2 + a^2).";
KerrSurfaceGravity::usage = "KerrSurfaceGravity[a] returns surface gravity kappa = (r+ - r-)/(2(r+^2 + a^2)).";
KerrTortoise::usage = "KerrTortoise[r, a] returns r* = r + (r+^2+a^2)/(r+ - r-) Log[(r-r+)/2M] - (r-^2+a^2)/(r+-r-) Log[(r-r-)/(2M)] with M=1.";
KerrLeaverXL::usage = "KerrLeaverXL[r, a] returns X_L = (r - r+)/(r - r-), the Leaver coordinate.";
KerrMetricComponents::usage = "KerrMetricComponents[r, theta, a] returns Association of Boyer-Lindquist metric components.";
GammaBarExpand::usage = "GammaBarExpand[j, k, r, a, nTerms] expands Gamma^j / GammaBar^k as a polynomial in cos(theta). Returns list of coefficients {c_0(r), c_1(r), ..., c_{j+k}(r)}.";
GammaBarExpandEvaluate::usage = "GammaBarExpandEvaluate[j, k, r, theta, a, nTerms] evaluates Gamma^j / GammaBar^k expansion at given (r, theta, a).";

Begin["`Private`"];

M = 1;

KerrDelta[r_, a_] := r^2 - 2 M r + a^2;

KerrSigma[r_, theta_, a_] := r^2 + a^2 Cos[theta]^2;

KerrK[r_, omega_, m_, a_] := (r^2 + a^2) omega - a m;

KerrGamma[r_, theta_, a_] := r - I a Cos[theta];

KerrGammaBar[r_, theta_, a_] := r + I a Cos[theta];

KerrRplus[a_] := M + Sqrt[M^2 - a^2];

KerrRminus[a_] := M - Sqrt[M^2 - a^2];

KerrOmegaH[a_] := Module[{rp = KerrRplus[a]},
  a / (rp^2 + a^2)
];

KerrSurfaceGravity[a_] := Module[{rp = KerrRplus[a], rm = KerrRminus[a]},
  (rp - rm) / (2 (rp^2 + a^2))
];

KerrTortoise[r_?NumericQ, a_?NumericQ] := Module[{rp, rm, dr},
  rp = KerrRplus[a];
  rm = KerrRminus[a];
  dr = rp - rm;
  If[dr == 0, Return[$Failed]];
  r + (rp^2 + a^2)/dr Log[(r - rp)/(2 M)] - (rm^2 + a^2)/dr Log[(r - rm)/(2 M)]
];

KerrLeaverXL[r_, a_] := Module[{rp, rm},
  rp = KerrRplus[a];
  rm = KerrRminus[a];
  (r - rp) / (r - rm)
];

KerrMetricComponents[r_, theta_, a_] := Module[
  {delta, sigma},
  delta = KerrDelta[r, a];
  sigma = KerrSigma[r, theta, a];
  <|
    "gtt" -> -(1 - 2 M r / sigma),
    "gtphi" -> -2 M a r Sin[theta]^2 / sigma,
    "grr" -> sigma / delta,
    "gthetatheta" -> sigma,
    "gphiphi" -> (r^2 + a^2 + 2 M a^2 r Sin[theta]^2 / sigma) Sin[theta]^2
  |>
];

(* === Gamma/GammaBar Polynomial Expansion === *)
(* Gamma^j / GammaBar^k where Gamma = r - i a cos(theta), GammaBar = r + i a cos(theta) *)
(* Expand as sum_{n=0}^{j+k} c_n(r,a) cos(theta)^n *)

GammaBarExpand[j_Integer, k_Integer, r_, a_, nTerms_Integer:10] := Module[
  {expr, c = Symbol["costheta"], expanded, coeffs},
  expr = (r - I a c)^j / (r + I a c)^k;
  expanded = Normal[Series[expr, {c, 0, nTerms}]];
  expanded = Collect[expanded, c];
  coeffs = Table[Coefficient[expanded, c, n], {n, 0, nTerms}];
  coeffs
];

GammaBarExpandEvaluate[j_Integer, k_Integer, r_?NumericQ, theta_?NumericQ, a_?NumericQ, nTerms_Integer:10] := Module[
  {coeffs, cth},
  If[a == 0 || a == 0.,
    Return[r^(j - k)]
  ];
  coeffs = GammaBarExpand[j, k, r, a, nTerms];
  cth = Cos[theta];
  Total[MapIndexed[#1 cth^(#2[[1]] - 1) &, coeffs]]
];

End[];

EndPackage[];
