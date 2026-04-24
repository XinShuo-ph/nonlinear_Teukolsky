(* KerrGeometry.wl — Kerr metric fundamental quantities *)
(* Convention: M = 1 (mass fixed), a = dimensionless spin, signature (+,-,-,-) *)

BeginPackage["KerrGeometry`"];

KerrDelta::usage = "KerrDelta[r, a] returns Δ = r² - 2r + a² for the Kerr metric.";
KerrSigma::usage = "KerrSigma[r, theta, a] returns Σ = r² + a² cos²θ.";
KerrGamma::usage = "KerrGamma[r, theta, a] returns Γ = r + i a cosθ.";
KerrGammaBar::usage = "KerrGammaBar[r, theta, a] returns Γ̄ = r - i a cosθ.";
KerrRplus::usage = "KerrRplus[a] returns event horizon r₊ = 1 + √(1-a²).";
KerrRminus::usage = "KerrRminus[a] returns Cauchy horizon r₋ = 1 - √(1-a²).";
KerrK::usage = "KerrK[r, omega, m, a] returns K = (r²+a²)ω - am.";
KerrP::usage = "KerrP[theta, omega, m, a] returns P = -aω sinθ + m cscθ.";
BoyerLindquistMetric::usage = "BoyerLindquistMetric[r, theta, a] returns the 4x4 metric tensor in (t,r,θ,φ).";
KerrTortoise::usage = "KerrTortoise[r, a] returns the tortoise coordinate r*(r).";
KerrSigmaPlus::usage = "KerrSigmaPlus[omega, m, a] returns σ₊ = (ω r₊ - am/2)/√(1-a²).";

Begin["`Private`"];

KerrDelta[r_, a_] := r^2 - 2 r + a^2;

KerrSigma[r_, theta_, a_] := r^2 + a^2 Cos[theta]^2;

KerrGamma[r_, theta_, a_] := r + I a Cos[theta];

KerrGammaBar[r_, theta_, a_] := r - I a Cos[theta];

KerrRplus[a_] := 1 + Sqrt[1 - a^2];

KerrRminus[a_] := 1 - Sqrt[1 - a^2];

KerrK[r_, omega_, m_, a_] := (r^2 + a^2) omega - a m;

KerrP[theta_, omega_, m_, a_] := -a omega Sin[theta] + m Csc[theta];

BoyerLindquistMetric[r_, theta_, a_] := Module[
  {delta, sigma, gtt, gtp, grr, gthth, gpp},
  delta = KerrDelta[r, a];
  sigma = KerrSigma[r, theta, a];
  gtt = (delta - a^2 Sin[theta]^2)/sigma;
  gtp = a Sin[theta]^2 (r^2 + a^2 - delta)/sigma;
  grr = -sigma/delta;
  gthth = -sigma;
  gpp = -Sin[theta]^2 ((r^2 + a^2)^2 - delta a^2 Sin[theta]^2)/sigma;
  {{gtt, 0, 0, gtp}, {0, grr, 0, 0}, {0, 0, gthth, 0}, {gtp, 0, 0, gpp}}
];

KerrTortoise[r_, a_] := Module[{rp, rm},
  rp = KerrRplus[a];
  rm = KerrRminus[a];
  r + rp/Sqrt[1 - a^2] Log[(r - rp)/rp] - rm/Sqrt[1 - a^2] Log[(r - rm)/rm]
];

KerrSigmaPlus[omega_, m_, a_] := Module[{rp},
  rp = KerrRplus[a];
  (omega rp - a m/2)/Sqrt[1 - a^2]
];

End[];
EndPackage[];
