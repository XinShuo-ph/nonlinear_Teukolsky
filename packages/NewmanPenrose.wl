(* ::Package:: *)

BeginPackage["NewmanPenrose`", {"KerrGeometry`"}];

(* Tetrad *)
KinnersleyTetrad::usage = "KinnersleyTetrad[r, theta, a] returns Association of null tetrad vectors l, n, m, mbar in BL coordinates (t, r, theta, phi).";

(* Spin coefficients *)
NPRho::usage = "NPRho[r, theta, a] returns rho = -1/(r - i a cos theta).";
NPRhoBar::usage = "NPRhoBar[r, theta, a] returns rhobar = -1/(r + i a cos theta).";
NPBeta::usage = "NPBeta[r, theta, a] returns beta.";
NPPi::usage = "NPPi[r, theta, a] returns pi (NP spin coefficient).";
NPTau::usage = "NPTau[r, theta, a] returns tau.";
NPMu::usage = "NPMu[r, theta, a] returns mu.";
NPGamma::usage = "NPGamma[r, theta, a] returns gamma.";
NPAlpha::usage = "NPAlpha[r, theta, a] returns alpha.";
BackgroundPsi2::usage = "BackgroundPsi2[r, theta, a] returns background Weyl scalar Psi2 = M rho^3 = -M/GammaBar^3.";

NPSpinCoefficients::usage = "NPSpinCoefficients[r, theta, a] returns Association of all non-vanishing background spin coefficients.";

(* Chandrasekhar operators *)
ChanDn::usage = "ChanDn[n, f, r, omega, m, a] applies D_n operator to f(r).";
ChanDnDag::usage = "ChanDnDag[n, f, r, omega, m, a] applies D^dag_n operator to f(r).";
ChanLn::usage = "ChanLn[n, f, theta, aomega, m] applies L_n operator to f(theta).";
ChanLnDag::usage = "ChanLnDag[n, f, theta, aomega, m] applies L^dag_n operator to f(theta).";

Begin["`Private`"];

M = 1;

(* === Kinnersley Tetrad === *)
KinnersleyTetrad[r_, theta_, a_] := Module[
  {delta, sigma},
  delta = KerrDelta[r, a];
  sigma = KerrSigma[r, theta, a];
  <|
    "l" -> {(r^2 + a^2)/delta, 1, 0, a/delta},
    "n" -> {(r^2 + a^2), -delta, 0, a} / (2 sigma),
    "m" -> {I a Sin[theta], 0, 1, I/Sin[theta]} / (Sqrt[2] (r + I a Cos[theta])),
    "mbar" -> {-I a Sin[theta], 0, 1, -I/Sin[theta]} / (Sqrt[2] (r - I a Cos[theta]))
  |>
];

(* === Spin Coefficients === *)

NPRho[r_, theta_, a_] := -1 / (r - I a Cos[theta]);

NPRhoBar[r_, theta_, a_] := -1 / (r + I a Cos[theta]);

NPBeta[r_, theta_, a_] := -NPRhoBar[r, theta, a] Cot[theta] / (2 Sqrt[2]);

NPPi[r_, theta_, a_] := I a NPRho[r, theta, a]^2 Sin[theta] / Sqrt[2];

NPTau[r_, theta_, a_] := -I a NPRho[r, theta, a] NPRhoBar[r, theta, a] Sin[theta] / Sqrt[2];

NPMu[r_, theta_, a_] := NPRhoBar[r, theta, a] KerrDelta[r, a] NPRho[r, theta, a]^2 / 2;

NPGamma[r_, theta_, a_] := NPMu[r, theta, a] + NPRho[r, theta, a] NPRhoBar[r, theta, a] (r - M) / 2;

NPAlpha[r_, theta_, a_] := NPPi[r, theta, a] - Conjugate[NPBeta[r, theta, a]] /. 
  {Conjugate[Cos[x_]] :> Cos[x], Conjugate[Cot[x_]] :> Cot[x], Conjugate[Sin[x_]] :> Sin[x]};

BackgroundPsi2[r_, theta_, a_] := M NPRho[r, theta, a]^3;

NPSpinCoefficients[r_, theta_, a_] := <|
  "rho" -> NPRho[r, theta, a],
  "rhobar" -> NPRhoBar[r, theta, a],
  "beta" -> NPBeta[r, theta, a],
  "pi" -> NPPi[r, theta, a],
  "tau" -> NPTau[r, theta, a],
  "mu" -> NPMu[r, theta, a],
  "gamma" -> NPGamma[r, theta, a],
  "alpha" -> NPAlpha[r, theta, a],
  "Psi2" -> BackgroundPsi2[r, theta, a]
|>;

(* === Chandrasekhar Operators === *)

ChanDn[n_, f_, r_, omega_, m_, a_] := Module[{K},
  K = KerrK[r, omega, m, a];
  D[f, r] + I K / KerrDelta[r, a] f + 2 n (r - M) / KerrDelta[r, a] f
];

ChanDnDag[n_, f_, r_, omega_, m_, a_] := Module[{K},
  K = KerrK[r, omega, m, a];
  D[f, r] - I K / KerrDelta[r, a] f + 2 n (r - M) / KerrDelta[r, a] f
];

ChanLn[n_, f_, theta_, aomega_, m_] :=
  D[f, theta] + m Csc[theta] f + aomega Sin[theta] f + n Cot[theta] f;

ChanLnDag[n_, f_, theta_, aomega_, m_] :=
  D[f, theta] - m Csc[theta] f - aomega Sin[theta] f + n Cot[theta] f;

End[];

EndPackage[];
