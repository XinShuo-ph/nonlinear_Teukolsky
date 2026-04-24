(* NewmanPenrose.wl — NP formalism: tetrad, spin coefficients, derivative operators *)
(* All quantities for background Kerr spacetime with M=1 *)

BeginPackage["NewmanPenrose`", {"KerrGeometry`"}];

(* Kinnersley tetrad *)
KinnersleyL::usage = "KinnersleyL[r, theta, a] returns l^μ as {t,r,θ,φ} components.";
KinnersleyN::usage = "KinnersleyN[r, theta, a] returns n^μ as {t,r,θ,φ} components.";
KinnersleyM::usage = "KinnersleyM[r, theta, a] returns m^μ as {t,r,θ,φ} components.";

(* Background NP spin coefficients *)
NPRho::usage = "NPRho[r, theta, a] returns ρ⁰ = -1/Γ̄.";
NPBeta::usage = "NPBeta[r, theta, a] returns β⁰.";
NPPi::usage = "NPPi[r, theta, a] returns π⁰.";
NPTau::usage = "NPTau[r, theta, a] returns τ⁰.";
NPMu::usage = "NPMu[r, theta, a] returns μ⁰.";
NPGamma::usage = "NPGamma[r, theta, a] returns γ⁰.";
NPAlpha::usage = "NPAlpha[r, theta, a] returns α⁰.";
NPPsi2::usage = "NPPsi2[r, theta, a] returns background Ψ₂⁰ = -1/Γ̄³.";

(* Chandrasekhar derivative operators — frequency domain *)
ChanDn::usage = "ChanDn[n, f, r, omega, m, a] applies D_n to f(r) in frequency domain.";
ChanDnDagger::usage = "ChanDnDagger[n, f, r, omega, m, a] applies D_n† to f(r).";
ChanLnDagger::usage = "ChanLnDagger[n, f, theta, omega, m, a] applies L_n† to f(θ).";
ChanLn::usage = "ChanLn[n, f, theta, omega, m, a] applies L_n to f(θ).";

(* Spin-raising/lowering for Schwarzschild *)
EthOp::usage = "EthOp[s, f, theta, m] applies ð to f(θ) with azimuthal number m.";
EthBarOp::usage = "EthBarOp[s, f, theta, m] applies ð̄ to f(θ) with azimuthal number m.";

Begin["`Private`"];

(* === Kinnersley Tetrad === *)
KinnersleyL[r_, theta_, a_] := Module[{delta},
  delta = KerrDelta[r, a];
  {(r^2 + a^2)/delta, 1, 0, a/delta}
];

KinnersleyN[r_, theta_, a_] := Module[{sigma},
  sigma = KerrSigma[r, theta, a];
  {(r^2 + a^2)/(2 sigma), -KerrDelta[r, a]/(2 sigma), 0, a/(2 sigma)}
];

KinnersleyM[r_, theta_, a_] := Module[{gamma},
  gamma = KerrGamma[r, theta, a];
  {I a Sin[theta]/(Sqrt[2] gamma), 0, 1/(Sqrt[2] gamma), I Csc[theta]/(Sqrt[2] gamma)}
];

(* === Background NP Spin Coefficients === *)
NPRho[r_, theta_, a_] := -1/KerrGammaBar[r, theta, a];

NPBeta[r_, theta_, a_] := Cot[theta]/(2^(3/2) KerrGamma[r, theta, a]);

NPPi[r_, theta_, a_] := I a Sin[theta]/(Sqrt[2] KerrGammaBar[r, theta, a]^2);

NPTau[r_, theta_, a_] := -I a Sin[theta]/(Sqrt[2] KerrSigma[r, theta, a]);

NPMu[r_, theta_, a_] := -KerrDelta[r, a]/(2 KerrSigma[r, theta, a] KerrGammaBar[r, theta, a]);

NPGamma[r_, theta_, a_] := NPMu[r, theta, a] + (r - 1)/(2 KerrSigma[r, theta, a]);

NPAlpha[r_, theta_, a_] := NPPi[r, theta, a] - Cot[theta]/(2^(3/2) KerrGammaBar[r, theta, a]);

NPPsi2[r_, theta_, a_] := -1/KerrGammaBar[r, theta, a]^3;

(* === Chandrasekhar Derivative Operators (frequency domain) === *)

ChanDn[n_, f_, r_, omega_, m_, a_] := Module[{K, delta},
  K = KerrK[r, omega, m, a];
  delta = KerrDelta[r, a];
  D[f, r] - I K/delta f + 2 n (r - 1)/delta f
];

ChanDnDagger[n_, f_, r_, omega_, m_, a_] := Module[{K, delta},
  K = KerrK[r, omega, m, a];
  delta = KerrDelta[r, a];
  D[f, r] + I K/delta f + 2 n (r - 1)/delta f
];

ChanLnDagger[n_, f_, theta_, omega_, m_, a_] := Module[{P},
  P = KerrP[theta, omega, m, a];
  D[f, theta] - P f + n Cot[theta] f
];

ChanLn[n_, f_, theta_, omega_, m_, a_] := Module[{P},
  P = KerrP[theta, omega, m, a];
  D[f, theta] + P f + n Cot[theta] f
];

(* === Eth Operators (Schwarzschild / spin-weighted spherical harmonics) === *)

EthOp[s_, f_, theta_, m_] := -Sin[theta]^s D[Sin[theta]^(-s) f, theta] + m Csc[theta] f;

EthBarOp[s_, f_, theta_, m_] := -Sin[theta]^(-s) D[Sin[theta]^s f, theta] - m Csc[theta] f;

End[];
EndPackage[];
