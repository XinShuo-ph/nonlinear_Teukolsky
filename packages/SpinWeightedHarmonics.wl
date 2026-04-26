(* ::Package:: *)

BeginPackage["SpinWeightedHarmonics`"];

SWSHYlm::usage = "SWSHYlm[s, l, m, theta, phi] returns the spin-weighted spherical harmonic via WignerD.";
SWSHYlmTheta::usage = "SWSHYlmTheta[s, l, m, theta] returns the theta-dependent part (no phi factor).";
EthOp::usage = "EthOp[s, m, f, theta] applies the eth operator to f(theta) with spin weight s, azimuthal number m. Schwarzschild only (aomega=0).";
EthBarOp::usage = "EthBarOp[s, m, f, theta] applies the eth-bar operator to f(theta). Schwarzschild only.";
EthEigenvalue::usage = "EthEigenvalue[s, l] returns the eigenvalue coefficient: eth(sYlm) = sqrt((l-s)(l+s+1)) * (s+1)Ylm.";
AngularEigenvalueSchwarzschild::usage = "AngularEigenvalueSchwarzschild[s, l] returns lambda = l(l+1) - s(s+1) for aomega=0.";

Begin["`Private`"];

SWSHYlm[s_Integer, l_Integer, m_Integer, theta_, phi_] :=
  (-1)^m Sqrt[(2 l + 1)/(4 Pi)] WignerD[{l, -s, m}, 0, theta, 0] Exp[I m phi];

SWSHYlmTheta[s_Integer, l_Integer, m_Integer, theta_] :=
  (-1)^m Sqrt[(2 l + 1)/(4 Pi)] WignerD[{l, -s, m}, 0, theta, 0];

EthOp[s_, m_, f_, theta_] := D[f, theta] - m Csc[theta] f - s Cot[theta] f;

EthBarOp[s_, m_, f_, theta_] := D[f, theta] + m Csc[theta] f + s Cot[theta] f;

EthEigenvalue[s_, l_] := Sqrt[(l - s)(l + s + 1)];

AngularEigenvalueSchwarzschild[s_, l_] := l (l + 1) - s (s + 1);

End[];

EndPackage[];
