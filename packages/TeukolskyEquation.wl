(* TeukolskyEquation.wl — Teukolsky operator, radial equation, Leaver's method *)

BeginPackage["TeukolskyEquation`", {"KerrGeometry`", "NewmanPenrose`"}];

TeukolskyRadialOp::usage = "TeukolskyRadialOp[s, R, r, omega, m, a, lambda] applies the radial Teukolsky operator to R(r). Returns the LHS of (radial op - lambda)R = 0.";
LeaveCoeffs::usage = "LeaveCoeffs[s, omega, m, a, lambda] returns {alpha, beta, gamma} functions of n for Leaver recurrence.";
LeaveRadialSeries::usage = "LeaveRadialSeries[s, omega, m, a, lambda, nMax] returns list of Leaver coefficients a_n.";
LeaveRadialFunction::usage = "LeaveRadialFunction[s, r, omega, m, a, lambda, nMax] evaluates the radial Teukolsky function at r using Leaver's method.";
LeaveXL::usage = "LeaveXL[r, omega, m, a] returns the X_L factor from Leaver's representation.";
ContinuedFractionQNM::usage = "ContinuedFractionQNM[s, omega, m, a, lambda, nMax] evaluates Leaver's continued fraction equation. Vanishes at QNM frequencies.";
AngularEigenvalue::usage = "AngularEigenvalue[s, l, m, aomega] returns the angular eigenvalue for spin-weighted spheroidal harmonics, perturbatively for small aω.";

Begin["`Private`"];

(* Radial Teukolsky operator in Chandrasekhar form *)
(* s=+2: (Δ D₁ D₂† + 6iωr) R = λ R *)
(* s=-2: (Δ D₋₁† D₀ - 6iωr) R = λ R *)
TeukolskyRadialOp[2, R_, r_, omega_, m_, a_, lambda_] := Module[
  {step1, step2, delta},
  delta = KerrDelta[r, a];
  step1 = ChanDnDagger[2, R, r, omega, m, a];
  step2 = ChanDn[1, step1, r, omega, m, a];
  delta step2 + 6 I omega r R - lambda R
];

TeukolskyRadialOp[-2, R_, r_, omega_, m_, a_, lambda_] := Module[
  {step1, step2, delta},
  delta = KerrDelta[r, a];
  step1 = ChanDn[0, R, r, omega, m, a];
  step2 = ChanDnDagger[-1, step1, r, omega, m, a];
  delta step2 - 6 I omega r R - lambda R
];

(* Leaver's three-term recurrence coefficients *)
(* Following conventions from Leaver (1985) and Paper I Appendix A *)
LeaveCoeffs[s_, omega_, m_, a_, lambda_] := Module[
  {rp, rm, sigmaP, c0, c1, c2, c3, c4,
   alphaF, betaF, gammaF},
  
  rp = KerrRplus[a];
  rm = KerrRminus[a];
  sigmaP = KerrSigmaPlus[omega, m, a];
  
  c0 = 1 - s - I omega - (2 I/Sqrt[1 - a^2])(omega - a m/2);
  c1 = -4 + 2 I omega (2 + rm) + (2 I/Sqrt[1 - a^2])(omega - a m/2);
  c2 = s + 3 - 3 I omega - (2 I/Sqrt[1 - a^2])(omega - a m/2);
  c3 = omega^2 (4 + 2 I (rm - rp)) - a m omega - lambda - s (s + 1)
       + (omega + I/2)(4 s + 2) + (2 + s - 2 I omega)(2 I/Sqrt[1 - a^2])(omega - a m/2);
  c4 = s + 1 - 2 omega^2 - (2 s + 3) I omega - (2 I/Sqrt[1 - a^2])(omega - a m/2);
  
  alphaF[n_] := n^2 + (c0 + 1) n + c0;
  betaF[n_] := -2 n^2 + (c1 + 2) n + c3;
  gammaF[n_] := n^2 + (c2 - 3) n + c4 - c2 + 2;
  
  {alphaF, betaF, gammaF}
];

(* Compute Leaver series coefficients *)
LeaveRadialSeries[s_, omega_, m_, a_, lambda_, nMax_] := Module[
  {alphaF, betaF, gammaF, coeffs},
  
  {alphaF, betaF, gammaF} = LeaveCoeffs[s, omega, m, a, lambda];
  
  coeffs = Table[0, nMax + 1];
  coeffs[[1]] = 1;
  If[alphaF[0] == 0, Return[coeffs]];
  coeffs[[2]] = -betaF[0]/alphaF[0];
  
  Do[
    If[alphaF[n - 1] == 0, Break[]];
    coeffs[[n + 1]] = -(betaF[n - 1] coeffs[[n]] + gammaF[n - 1] coeffs[[n - 1]])/alphaF[n - 1],
    {n, 2, nMax}
  ];
  coeffs
];

(* X_L factor *)
LeaveXL[r_, omega_, m_, a_] := Module[{rp, rm, sigmaP},
  rp = KerrRplus[a];
  rm = KerrRminus[a];
  sigmaP = KerrSigmaPlus[omega, m, a];
  Exp[I omega r] (r - rp)^(-I sigmaP) (r - rm)^(2 I omega + I sigmaP)
];

(* Full radial function evaluation *)
LeaveRadialFunction[s_, r_, omega_, m_, a_, lambda_, nMax_] := Module[
  {rp, rm, sigmaP, coeffs, xl, prefactor, sum, ratio},
  
  rp = KerrRplus[a];
  rm = KerrRminus[a];
  sigmaP = KerrSigmaPlus[omega, m, a];
  coeffs = LeaveRadialSeries[s, omega, m, a, lambda, nMax];
  xl = LeaveXL[r, omega, m, a];
  
  prefactor = xl (r - rm)^(-1 - s) KerrDelta[r, a]^(-s);
  ratio = (r - rp)/(r - rm);
  sum = Total[coeffs Table[ratio^n, {n, 0, nMax}]];
  
  prefactor sum
];

(* Continued fraction for QNM frequency finding *)
ContinuedFractionQNM[s_, omega_, m_, a_, lambda_, nMax_] := Module[
  {alphaF, betaF, gammaF, cf},
  
  {alphaF, betaF, gammaF} = LeaveCoeffs[s, omega, m, a, lambda];
  
  cf = 0;
  Do[
    cf = gammaF[n]/(betaF[n] - alphaF[n] cf),
    {n, nMax, 1, -1}
  ];
  betaF[0] + alphaF[0] cf
];

(* Angular eigenvalue (perturbative for small aω) *)
AngularEigenvalue[s_, l_, m_, aomega_] := Module[{A0, A1, A2},
  A0 = l (l + 1) - s (s + 1);
  If[aomega == 0, Return[A0]];
  A1 = -2 m s^2/(l (l + 1));
  A2 = (1/2) (s^2 (2 l (l + 1) - 2 m^2 - 1)/((2 l - 1) (l (l + 1))^2 (2 l + 3)) - 1);
  A0 + A1 aomega + A2 aomega^2
];

End[];
EndPackage[];
