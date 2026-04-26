(* ::Package:: *)

BeginPackage["HertzPotential`", {"KerrGeometry`", "NewmanPenrose`", "SpinWeightedHarmonics`"}];

HertzToMetricSchwarzschild::usage = "HertzToMetricSchwarzschild[PsiBarORG, r, theta, omega, m] returns Association of metric perturbation components {hll, hmmbar, hlmbar} in Schwarzschild (a=0).";
HertzToMetricKerr::usage = "HertzToMetricKerr[PsiBarORG, r, theta, omega, m, a] returns Association of metric perturbation components in Kerr.";
PerturbedPsi4Schwarzschild::usage = "PerturbedPsi4Schwarzschild[PsiBarORG, r, omega, m] returns (1/32) Delta^4/r^4 D†₂⁴ PsiBarORG for Schwarzschild.";
PerturbedPsi2Schwarzschild::usage = "PerturbedPsi2Schwarzschild[PsiBarORG, r, theta, omega, m] returns Psi2^(1) in Schwarzschild.";
PerturbedPsi3Schwarzschild::usage = "PerturbedPsi3Schwarzschild[PsiBarORG, r, theta, omega, m] returns Psi3^(1) in Schwarzschild.";

Begin["`Private`"];

M = 1;

(* Helper: iterated D†₂ *)
iterDdag2[0, f_, r_, omega_, m_, a_] := f;
iterDdag2[n_Integer?Positive, f_, r_, omega_, m_, a_] := 
  ChanDnDag[2, iterDdag2[n-1, f, r, omega, m, a], r, omega, m, a];

(* Helper: D†₂ - k/r for Schwarzschild (where Gambar = r) *)
ddagMinusKOverR[k_, f_, r_, omega_, m_] := 
  ChanDnDag[2, f, r, omega, m, 0] - k/r f;

(* === Schwarzschild Metric Reconstruction === *)

HertzToMetricSchwarzschild[psiBarORG_, r_, theta_, omega_, m_] := Module[
  {hll, hmmbar, hlmbar, delta, ethPsi, ethEthPsi, ddag2Psi, ddag2Minus2Psi},
  delta = KerrDelta[r, 0];
  
  ethPsi = EthOp[-2, m, psiBarORG, theta];
  ethEthPsi = EthOp[-1, m, ethPsi, theta];
  
  ddag2Psi = ChanDnDag[2, psiBarORG, r, omega, m, 0];
  ddag2Minus2Psi = ddagMinusKOverR[2, psiBarORG, r, omega, m];
  
  hll = r^2/2 ethEthPsi + Conjugate[r^2/2 ethEthPsi];
  hmmbar = delta^2/4 ddagMinusKOverR[2, ddag2Psi, r, omega, m];
  hlmbar = -r delta/(2 Sqrt[2]) ddagMinusKOverR[2, ethPsi, r, omega, m];
  
  <|"hll" -> hll, "hmmbar" -> hmmbar, "hlmbar" -> hlmbar|>
];

(* === Schwarzschild Weyl Scalar Reconstruction === *)

PerturbedPsi4Schwarzschild[psiBarORG_, r_, omega_, m_] := Module[{delta, ddag4},
  delta = KerrDelta[r, 0];
  ddag4 = iterDdag2[4, psiBarORG, r, omega, m, 0];
  (1/32) (delta^4/r^4) ddag4
];

PerturbedPsi2Schwarzschild[psiBarORG_, r_, theta_, omega_, m_] := Module[
  {delta, ethPsi, ethEthPsi, d2m2, d2m2Sq},
  delta = KerrDelta[r, 0];
  
  ethPsi = EthOp[-2, m, psiBarORG, theta];
  ethEthPsi = EthOp[-1, m, ethPsi, theta];
  
  d2m2Sq = ddagMinusKOverR[2, ddagMinusKOverR[2, ethEthPsi, r, omega, m], r, omega, m];
  
  (delta^2/(16 r^2)) d2m2Sq
];

PerturbedPsi3Schwarzschild[psiBarORG_, r_, theta_, omega_, m_] := Module[
  {delta, ethPsi, d2m1Cubed},
  delta = KerrDelta[r, 0];
  
  ethPsi = EthOp[-2, m, psiBarORG, theta];
  
  d2m1Cubed = ddagMinusKOverR[1, 
    ddagMinusKOverR[1, 
      ddagMinusKOverR[1, ethPsi, r, omega, m], 
    r, omega, m],
  r, omega, m];
  
  -(delta^3/(16 Sqrt[2] r^3)) d2m1Cubed
];

(* === Kerr Metric Reconstruction (full formulas from Paper I Eq. 20) === *)

HertzToMetricKerr[psiBarORG_, r_, theta_, omega_, m_, a_] := Module[
  {delta, gammaVal, gambarVal, hll, hmmbar, hlmbar, sigma,
   ldagPsi, ldagLdagPsi, ddagPsi, ddagMinusGambar},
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
