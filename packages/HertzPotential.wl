(* HertzPotential.wl — Hertz potential and CCK metric reconstruction *)
(* Based on Ma & Yang, arXiv:2401.15516, Section III (Eqs. 23, 26, 29-42) *)
(* All operators act in frequency domain: e^{-iωt + imφ} dependence assumed *)

BeginPackage["HertzPotential`", {"KerrGeometry`", "NewmanPenrose`"}];

HertzMetricHLL::usage = "HertzMetricHLL[psi, r, theta, omega, m, a] computes h_ll from Ψ̄_ORG (Eq. 30).";
HertzMetricHMBarMBar::usage = "HertzMetricHMBarMBar[psi, r, theta, omega, m, a] computes h_m̄m̄ from Ψ̄_ORG (Eq. 30).";
HertzMetricHLMBar::usage = "HertzMetricHLMBar[psi, r, theta, omega, m, a] computes h_lm̄ from Ψ̄_ORG (Eq. 30).";

HertzPsi4::usage = "HertzPsi4[psi, r, theta, omega, m, a] computes Ψ₄⁽¹⁾ from Ψ̄_ORG (Eq. 23).";
HertzPsi2::usage = "HertzPsi2[psi, r, theta, omega, m, a] computes Ψ₂⁽¹⁾ from Ψ̄_ORG (Eq. 34).";
HertzPsi3::usage = "HertzPsi3[psi, r, theta, omega, m, a] computes Ψ₃⁽¹⁾ from Ψ̄_ORG (Eq. 42).";

HertzMetricHLLSchw::usage = "HertzMetricHLLSchw[psi, r, theta, omega, m] Schwarzschild limit of h_ll.";
HertzMetricHMBarMBarSchw::usage = "HertzMetricHMBarMBarSchw[psi, r, theta, omega, m] Schwarzschild limit of h_m̄m̄.";
HertzMetricHLMBarSchw::usage = "HertzMetricHLMBarSchw[psi, r, theta, omega, m] Schwarzschild limit of h_lm̄.";
HertzPsi2Schw::usage = "HertzPsi2Schw[psi, r, theta, omega, m] Schwarzschild limit of Ψ₂⁽¹⁾ (Eq. 34).";

Begin["`Private`"];

(* === Metric Reconstruction: Kerr (Eq. 30 of Paper I) === *)

(* h_ll = (Γ²/2)(L₁† + 2ia sinθ/Γ) L₂† Ψ̄_ORG + c.c. *)
(* Note: We compute only the "Ψ̄_ORG part" — the user adds c.c. as needed *)
HertzMetricHLL[psi_, r_, theta_, omega_, m_, a_] := Module[
  {gamma, L2psi, result},
  gamma = KerrGamma[r, theta, a];
  L2psi = ChanLnDagger[2, psi, theta, omega, m, a];
  result = (gamma^2/2) (ChanLnDagger[1, L2psi, theta, omega, m, a] + 2 I a Sin[theta]/gamma L2psi);
  result
];

(* h_m̄m̄ = (Δ² Γ²)/(4 Γ̄²) (D₂† − 2/Γ) D₂† Ψ̄_ORG *)
HertzMetricHMBarMBar[psi_, r_, theta_, omega_, m_, a_] := Module[
  {gamma, gammaBar, delta, D2psi, result},
  gamma = KerrGamma[r, theta, a];
  gammaBar = KerrGammaBar[r, theta, a];
  delta = KerrDelta[r, a];
  D2psi = ChanDnDagger[2, psi, r, omega, m, a];
  result = (delta^2 gamma^2)/(4 gammaBar^2) (ChanDnDagger[2, D2psi, r, omega, m, a] - 2/gamma D2psi);
  result
];

(* h_lm̄ = −(Δ Γ²)/(2√2 Γ̄) [(a²sin2θ/Σ) D₂† + (D₂† − 2r/Σ) L₂†] Ψ̄_ORG *)
HertzMetricHLMBar[psi_, r_, theta_, omega_, m_, a_] := Module[
  {gamma, gammaBar, delta, sigma, D2psi, L2psi, D2L2psi, result},
  gamma = KerrGamma[r, theta, a];
  gammaBar = KerrGammaBar[r, theta, a];
  delta = KerrDelta[r, a];
  sigma = KerrSigma[r, theta, a];
  D2psi = ChanDnDagger[2, psi, r, omega, m, a];
  L2psi = ChanLnDagger[2, psi, theta, omega, m, a];
  D2L2psi = ChanDnDagger[2, L2psi, r, omega, m, a];
  result = -(delta gamma^2)/(2 Sqrt[2] gammaBar) (
    a^2 Sin[2 theta]/sigma D2psi + D2L2psi - 2 r/sigma L2psi
  );
  result
];

(* === Weyl Scalars from Hertz Potential === *)

(* Ψ₄⁽¹⁾ = (1/32)(Δ⁴/Γ̄⁴) D₂†⁴ Ψ̄_ORG  (Eq. 23/38) *)
HertzPsi4[psi_, r_, theta_, omega_, m_, a_] := Module[
  {gammaBar, delta, d1, d2, d3, d4},
  gammaBar = KerrGammaBar[r, theta, a];
  delta = KerrDelta[r, a];
  d1 = ChanDnDagger[2, psi, r, omega, m, a];
  d2 = ChanDnDagger[2, d1, r, omega, m, a];
  d3 = ChanDnDagger[2, d2, r, omega, m, a];
  d4 = ChanDnDagger[2, d3, r, omega, m, a];
  (1/32) (delta^4/gammaBar^4) d4
];

(* Ψ₂⁽¹⁾ from Eq. 34 of Paper I:
   (16 Γ̄⁴/Δ²) Ψ₂⁽¹⁾ = Γ̄²(D₂† − 2/Γ̄)² L₁† L₂† Ψ̄_ORG
                        − 4ia sinθ Γ̄ (D₂† − 2/Γ̄)(D₂† − 1/Γ̄) L₂† Ψ̄_ORG
                        − 6a² sin²θ (D₂† − 2/Γ̄) D₂† Ψ̄_ORG *)
HertzPsi2[psi_, r_, theta_, omega_, m_, a_] := Module[
  {gb, delta, L2psi, L1L2psi, D2psi,
   term1, term2, term3,
   opD2Shift1, opD2Shift2},
  gb = KerrGammaBar[r, theta, a];
  delta = KerrDelta[r, a];
  
  L2psi = ChanLnDagger[2, psi, theta, omega, m, a];
  L1L2psi = ChanLnDagger[1, L2psi, theta, omega, m, a];
  D2psi = ChanDnDagger[2, psi, r, omega, m, a];
  
  (* (D₂† − c/Γ̄) applied to expression f means: ChanDnDagger[2,f,...] - c/Γ̄ f *)
  opD2Shift1[f_, c_] := ChanDnDagger[2, f, r, omega, m, a] - c/gb f;
  opD2Shift2[f_, c1_, c2_] := opD2Shift1[opD2Shift1[f, c2], c1];
  
  (* Term 1: Γ̄²(D₂† − 2/Γ̄)² L₁† L₂† Ψ̄_ORG *)
  term1 = gb^2 opD2Shift2[L1L2psi, 2, 2];
  
  (* Term 2: −4ia sinθ Γ̄ (D₂† − 2/Γ̄)(D₂† − 1/Γ̄) L₂† Ψ̄_ORG *)
  term2 = -4 I a Sin[theta] gb opD2Shift2[L2psi, 2, 1];
  
  (* Term 3: −6a² sin²θ (D₂† − 2/Γ̄) D₂† Ψ̄_ORG *)
  term3 = -6 a^2 Sin[theta]^2 opD2Shift1[D2psi, 2];
  
  (delta^2/(16 gb^4)) (term1 + term2 + term3)
];

(* Ψ₃⁽¹⁾ from Eq. 42 of Paper I:
   (8√2 Γ̄³/Δ) Ψ₃⁽¹⁾ = Γ̄(D₂† − 2/Γ̄) L₁† L₂† Ψ̄_ORG
                        − 3ia sinθ (D₂† − 1/Γ̄) L₂† Ψ̄_ORG
                        + Γ̄(a²sin2θ/Σ)(D₂† − 2/Γ̄) L₂† Ψ̄_ORG
                        − (2a²sin²θ/Γ̄)(D₂† − 2/Γ̄) D₂† Ψ̄_ORG *)
HertzPsi3[psi_, r_, theta_, omega_, m_, a_] := Module[
  {gb, delta, sigma, L2psi, L1L2psi, D2psi,
   opD2Shift1, t1, t2, t3, t4},
  gb = KerrGammaBar[r, theta, a];
  delta = KerrDelta[r, a];
  sigma = KerrSigma[r, theta, a];
  
  L2psi = ChanLnDagger[2, psi, theta, omega, m, a];
  L1L2psi = ChanLnDagger[1, L2psi, theta, omega, m, a];
  D2psi = ChanDnDagger[2, psi, r, omega, m, a];
  
  opD2Shift1[f_, c_] := ChanDnDagger[2, f, r, omega, m, a] - c/gb f;
  
  t1 = gb opD2Shift1[L1L2psi, 2];
  t2 = -3 I a Sin[theta] opD2Shift1[L2psi, 1];
  t3 = gb (a^2 Sin[2 theta]/sigma) opD2Shift1[L2psi, 2];
  t4 = -(2 a^2 Sin[theta]^2/gb) opD2Shift1[D2psi, 2];
  
  (delta/(8 Sqrt[2] gb^3)) (t1 + t2 + t3 + t4)
];

(* === Schwarzschild Limits (a=0) === *)

(* h_ll = (r²/2) ð ð Ψ̄_ORG + c.c. *)
(* Ψ̄_ORG has spin weight -2, so ð_{-2} then ð_{-1} *)
HertzMetricHLLSchw[psi_, r_, theta_, omega_, m_] := Module[{eth1, eth2},
  eth1 = EthOp[-2, psi, theta, m];
  eth2 = EthOp[-1, eth1, theta, m];
  (r^2/2) eth2
];

(* h_m̄m̄ = (Δ²/4)(D₂† − 2/r) D₂† Ψ̄_ORG *)
HertzMetricHMBarMBarSchw[psi_, r_, theta_, omega_, m_] := Module[{delta, D2psi},
  delta = KerrDelta[r, 0];
  D2psi = ChanDnDagger[2, psi, r, omega, m, 0];
  (delta^2/4) (ChanDnDagger[2, D2psi, r, omega, m, 0] - 2/r D2psi)
];

(* h_lm̄ = (rΔ)/(2√2) (D₂† − 2/r) ð Ψ̄_ORG *)
HertzMetricHLMBarSchw[psi_, r_, theta_, omega_, m_] := Module[{delta, ethPsi, D2eth},
  delta = KerrDelta[r, 0];
  ethPsi = EthOp[-2, psi, theta, m];
  D2eth = ChanDnDagger[2, ethPsi, r, omega, m, 0];
  (r delta)/(2 Sqrt[2]) (D2eth - 2/r ethPsi)
];

(* (16r²/Δ²) Ψ₂⁽¹⁾ = (D₂† − 2/r)² ð ð Ψ̄_ORG *)
HertzPsi2Schw[psi_, r_, theta_, omega_, m_] := Module[{delta, eth1, eth2, shifted},
  delta = KerrDelta[r, 0];
  eth1 = EthOp[-2, psi, theta, m];
  eth2 = EthOp[-1, eth1, theta, m];
  shifted = ChanDnDagger[2, eth2, r, omega, m, 0] - 2/r eth2;
  shifted = ChanDnDagger[2, shifted, r, omega, m, 0] - 2/r shifted;
  (delta^2/(16 r^2)) shifted
];

End[];
EndPackage[];
