(* ::Package:: *)

BeginPackage["HertzPotential`", {"KerrGeometry`", "NewmanPenrose`", "SpinWeightedHarmonics`", "TeukolskyRadial`", "KerrQNM`", "ModeCoupling`"}];

HertzPotentialQNM::usage = "HertzPotentialQNM[l, m, n, a, r, theta] evaluates the Hertz potential Psi_ORG from QNM parameters.";
HertzRadialPart::usage = "HertzRadialPart[l, m, n, a, r] returns the s=+2 radial part R_{+2}(r).";
HertzAngularPart::usage = "HertzAngularPart[l, m, a, theta, omega] returns (-1)^{l+m} S_{-2,lm}(theta).";
HertzToMetricSchwarzschild::usage = "HertzToMetricSchwarzschild[PsiBarORG, r, theta, omega, m] returns {hll, hmmbar, hlmbar} in Schwarzschild.";
HertzToMetricKerr::usage = "HertzToMetricKerr[PsiBarORG, r, theta, omega, m, a] returns metric components in Kerr.";
PerturbedPsi4Schwarzschild::usage = "PerturbedPsi4Schwarzschild[PsiBarORG, r, omega, m] — symbolic Psi4 for Schwarzschild.";
PerturbedPsi2Schwarzschild::usage = "PerturbedPsi2Schwarzschild[PsiBarORG, r, theta, omega, m] — symbolic Psi2 for Schwarzschild.";
PerturbedPsi3Schwarzschild::usage = "PerturbedPsi3Schwarzschild[PsiBarORG, r, theta, omega, m] — symbolic Psi3 for Schwarzschild.";
PerturbedPsi4Numerical::usage = "PerturbedPsi4Numerical[l, m, n, a, r, theta] — Psi4^(1) from QNM Hertz potential.";
PerturbedPsi2Numerical::usage = "PerturbedPsi2Numerical[l, m, n, a, r, theta] — Psi2^(1) from QNM Hertz potential.";
PerturbedPsi3Numerical::usage = "PerturbedPsi3Numerical[l, m, n, a, r, theta] — Psi3^(1) from QNM Hertz potential.";
DdagGambarChainR::usage = "DdagGambarChainR[kList, s, omega, m, a, lambda, r, theta, nMax] computes (Ddag2-k_n/Gbar)...(Ddag2-k_1/Gbar) R algebraically.";

Begin["`Private`"];

M = 1;

(* ================================================================== *)
(* Core utility: operator chain (D†₂ - k_n/Γ̄)...(D†₂ - k₁/Γ̄) R    *)
(*                                                                      *)
(* Uses commutation identity D†₂[f/Γ̄ᵏ] = (1/Γ̄ᵏ)(D†₂ - k/Γ̄)f      *)
(* to express result as Σ c_j D†₂^{n-j}R / Γ̄ʲ with algebraic c_j.   *)
(*                                                                      *)
(* Recursion: c_j^{(i+1)} = c_j^{(i)} - c_{j-1}^{(i)}·(j-1+k_{i+1}) *)
(* ================================================================== *)

dgbCoefficients[kList_List] := Module[{coeffs = {1}, n = Length[kList]},
  Do[
    coeffs = Join[
      {coeffs[[1]]},
      Table[coeffs[[j + 1]] - coeffs[[j]] * (j - 1 + kList[[i]]), {j, 1, i - 1}],
      {-coeffs[[i]] * (i - 1 + kList[[i]])}
    ];
  , {i, 1, n}];
  coeffs
];

DdagGambarChainR[kList_List, s_Integer, omega_, m_Integer, a_, lambda_, r_?NumericQ, theta_?NumericQ, nMax_Integer:100] := Module[
  {coeffs, n = Length[kList], gambarVal, ddagVals},
  
  If[n == 0, Return[DdagChainR[0, s, omega, m, a, lambda, r, nMax]]];
  
  coeffs = dgbCoefficients[kList];
  gambarVal = KerrGammaBar[r, theta, a];
  ddagVals = Table[DdagChainR[j, s, omega, m, a, lambda, r, nMax], {j, 0, n}];
  
  Sum[coeffs[[j + 1]] * ddagVals[[n - j + 1]] / gambarVal^j, {j, 0, n}]
];

(* ================================================================== *)
(* QNM Hertz Potential Construction                                     *)
(* Ψ̄_ORG = (-1)^{m+l} R_{+2}(r) · S_{-2}(θ) · e^{imφ-iωt}         *)
(* ================================================================== *)

HertzRadialPart[l_Integer, m_Integer, n_Integer:0, a_?NumericQ, r_?NumericQ] := Module[
  {qnmData, omega, lambda, nMax = 100},
  qnmData = KerrQNMData[2, l, m, a, n];
  omega = qnmData["omega"];
  lambda = qnmData["Alm"];
  LeaverRadialFunction[2, omega, m, a, lambda, r, nMax]
];

HertzAngularPart[l_Integer, m_Integer, a_?NumericQ, theta_?NumericQ, omega_?NumericQ] := Module[
  {aomega},
  aomega = a * omega;
  (-1)^(l + m) * SWSHSpheroidalS[-2, l, m, aomega, theta]
];

HertzPotentialQNM[l_Integer, m_Integer, n_Integer:0, a_?NumericQ, r_?NumericQ, theta_?NumericQ] := Module[
  {qnmData, omega},
  qnmData = KerrQNMData[2, l, m, a, n];
  omega = qnmData["omega"];
  HertzRadialPart[l, m, n, a, r] * HertzAngularPart[l, m, a, theta, omega]
];

(* ================================================================== *)
(* Numerical Weyl Scalar Reconstruction (Paper I Eqs. 21, 24, 26)      *)
(*                                                                      *)
(* Ψ₄ = (Δ⁴/(32Γ̄⁴)) D†₂⁴ Ψ̄_ORG                                    *)
(*                                                                      *)
(* 16Γ̄⁴Ψ₂/Δ² = Γ̄²(D†₂-2/Γ̄)²L†₁L†₂Ψ̄                             *)
(*     -4iasinθΓ̄(D†₂-2/Γ̄)(D†₂-1/Γ̄)L†₂Ψ̄ - 6a²sin²θ(D†₂-2/Γ̄)D†₂Ψ̄ *)
(*                                                                      *)
(* 16√2Γ̄³Ψ₃/Δ³ = -(L†₂-3iasinθ/Γ̄)(D†₂-1/Γ̄)³Ψ̄                    *)
(*     + (6iasinθ/Γ̄²)(D†₂-2/Γ̄)²Ψ̄                                    *)
(* ================================================================== *)

PerturbedPsi4Numerical[l_Integer, m_Integer, n_Integer:0, a_?NumericQ, r_?NumericQ, theta_?NumericQ] := Module[
  {qnmData, omega, lambda, ddag4R, delta, gambar, angPart},
  qnmData = KerrQNMData[2, l, m, a, n];
  omega = qnmData["omega"];
  lambda = qnmData["Alm"];
  ddag4R = DdagChainR[4, 2, omega, m, a, lambda, r];
  delta = KerrDelta[r, a];
  gambar = KerrGammaBar[r, theta, a];
  angPart = HertzAngularPart[l, m, a, theta, omega];
  (1/32) (delta^4 / gambar^4) * ddag4R * angPart
];

PerturbedPsi2Numerical[l_Integer, m_Integer, n_Integer:0, a_?NumericQ, r_?NumericQ, theta_?NumericQ] := Module[
  {qnmData, omega, lambda, delta, gambar, aomega, angPhase, nMax = 100,
   chain22, chain12, chain02,
   angS, ldagS2, ldagldagS12, term1, term2, term3},
  
  qnmData = KerrQNMData[2, l, m, a, n];
  omega = qnmData["omega"];
  lambda = qnmData["Alm"];
  delta = KerrDelta[r, a];
  gambar = KerrGammaBar[r, theta, a];
  aomega = a * omega;
  angPhase = (-1)^(l + m);
  
  chain22 = DdagGambarChainR[{2, 2}, 2, omega, m, a, lambda, r, theta, nMax];
  chain12 = DdagGambarChainR[{1, 2}, 2, omega, m, a, lambda, r, theta, nMax];
  chain02 = DdagGambarChainR[{0, 2}, 2, omega, m, a, lambda, r, theta, nMax];
  
  angS = SWSHSpheroidalS[-2, l, m, aomega, theta];
  ldagS2 = ModeCoupling`LdagS[2, -2, l, m, aomega, theta];
  ldagldagS12 = ModeCoupling`LdagLdagS[1, 2, -2, l, m, aomega, theta];
  
  term1 = gambar^2 * chain22 * ldagldagS12;
  term2 = -4 I a Sin[theta] * gambar * chain12 * ldagS2;
  term3 = -6 a^2 Sin[theta]^2 * chain02 * angS;
  
  angPhase * (delta^2 / (16 gambar^4)) * (term1 + term2 + term3)
];

PerturbedPsi3Numerical[l_Integer, m_Integer, n_Integer:0, a_?NumericQ, r_?NumericQ, theta_?NumericQ] := Module[
  {qnmData, omega, lambda, delta, gambar, aomega, angPhase, nMax = 100,
   chain111, chain22,
   angS, ldagS2, termA, termB},
  
  qnmData = KerrQNMData[2, l, m, a, n];
  omega = qnmData["omega"];
  lambda = qnmData["Alm"];
  delta = KerrDelta[r, a];
  gambar = KerrGammaBar[r, theta, a];
  aomega = a * omega;
  angPhase = (-1)^(l + m);
  
  chain111 = DdagGambarChainR[{1, 1, 1}, 2, omega, m, a, lambda, r, theta, nMax];
  chain22 = DdagGambarChainR[{2, 2}, 2, omega, m, a, lambda, r, theta, nMax];
  
  angS = SWSHSpheroidalS[-2, l, m, aomega, theta];
  ldagS2 = ModeCoupling`LdagS[2, -2, l, m, aomega, theta];
  
  (* Term A: -(L†₂ - 3iasinθ/Γ̄)(D†₂-1/Γ̄)³ Ψ̄ 
     = -chain111 · [L†₂S - (3iasinθ/Γ̄)S] *)
  termA = -chain111 * (ldagS2 - (3 I a Sin[theta] / gambar) * angS);
  
  (* Term B: (6iasinθ/Γ̄²)(D†₂-2/Γ̄)² Ψ̄ *)
  termB = (6 I a Sin[theta] / gambar^2) * chain22 * angS;
  
  angPhase * (delta^3 / (16 Sqrt[2] gambar^3)) * (termA + termB)
];

(* ================================================================== *)
(* Symbolic operators for Schwarzschild (used with analytic functions)   *)
(* ================================================================== *)

iterDdag2[0, f_, r_, omega_, m_, a_] := f;
iterDdag2[n_Integer?Positive, f_, r_, omega_, m_, a_] := 
  ChanDnDag[2, iterDdag2[n-1, f, r, omega, m, a], r, omega, m, a];

ddagMinusKOverR[k_, f_, r_, omega_, m_] := 
  ChanDnDag[2, f, r, omega, m, 0] - k/r f;

HertzToMetricSchwarzschild[psiBarORG_, r_, theta_, omega_, m_] := Module[
  {hll, hmmbar, hlmbar, delta, ethPsi, ethEthPsi, ddag2Psi},
  delta = KerrDelta[r, 0];
  
  ethPsi = EthOp[-2, m, psiBarORG, theta];
  ethEthPsi = EthOp[-1, m, ethPsi, theta];
  
  ddag2Psi = ChanDnDag[2, psiBarORG, r, omega, m, 0];
  
  hll = r^2/2 ethEthPsi + Conjugate[r^2/2 ethEthPsi];
  hmmbar = delta^2/4 ddagMinusKOverR[2, ddag2Psi, r, omega, m];
  hlmbar = -r delta/(2 Sqrt[2]) ddagMinusKOverR[2, ethPsi, r, omega, m];
  
  <|"hll" -> hll, "hmmbar" -> hmmbar, "hlmbar" -> hlmbar|>
];

PerturbedPsi4Schwarzschild[psiBarORG_, r_, omega_, m_] := Module[{delta},
  delta = KerrDelta[r, 0];
  (1/32) (delta^4/r^4) iterDdag2[4, psiBarORG, r, omega, m, 0]
];

PerturbedPsi2Schwarzschild[psiBarORG_, r_, theta_, omega_, m_] := Module[
  {delta, ethEthPsi},
  delta = KerrDelta[r, 0];
  ethEthPsi = EthOp[-1, m, EthOp[-2, m, psiBarORG, theta], theta];
  (delta^2/(16 r^2)) ddagMinusKOverR[2, ddagMinusKOverR[2, ethEthPsi, r, omega, m], r, omega, m]
];

PerturbedPsi3Schwarzschild[psiBarORG_, r_, theta_, omega_, m_] := Module[
  {delta, ethPsi},
  delta = KerrDelta[r, 0];
  ethPsi = EthOp[-2, m, psiBarORG, theta];
  -(delta^3/(16 Sqrt[2] r^3)) ddagMinusKOverR[1, ddagMinusKOverR[1, ddagMinusKOverR[1, ethPsi, r, omega, m], r, omega, m], r, omega, m]
];

(* === Kerr Metric Reconstruction (Paper I Eq. 20) === *)

HertzToMetricKerr[psiBarORG_, r_, theta_, omega_, m_, a_] := Module[
  {delta, gammaVal, gambarVal, hll, hmmbar, hlmbar, sigma,
   ldagPsi, ldagLdagPsi, ddagPsi},
  delta = KerrDelta[r, a];
  gammaVal = KerrGamma[r, theta, a];
  gambarVal = KerrGammaBar[r, theta, a];
  sigma = KerrSigma[r, theta, a];
  
  ddagPsi = ChanDnDag[2, psiBarORG, r, omega, m, a];
  ldagPsi = ChanLnDag[2, psiBarORG, theta, a omega, m];
  
  hll = gammaVal^2/2 (ChanLnDag[1, ldagPsi, theta, a omega, m] + 
    2 I a Sin[theta]/gammaVal ldagPsi) + 
    Conjugate[gammaVal^2/2 (ChanLnDag[1, ldagPsi, theta, a omega, m] + 
    2 I a Sin[theta]/gammaVal ldagPsi)];
  
  hmmbar = (delta^2 gammaVal^2)/(4 gambarVal^2) * 
    (ChanDnDag[2, ddagPsi, r, omega, m, a] - 2/gambarVal ddagPsi);
  
  hlmbar = -(delta gammaVal^2)/(2 Sqrt[2] gambarVal) *
    ((a^2 Sin[2 theta]/sigma) ddagPsi + 
     (ChanDnDag[2, ldagPsi, r, omega, m, a] - 2 r/sigma ldagPsi));
  
  <|"hll" -> hll, "hmmbar" -> hmmbar, "hlmbar" -> hlmbar|>
];

End[];

EndPackage[];
