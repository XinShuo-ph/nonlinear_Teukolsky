(* SpinWeightedHarmonics.wl — Spin-weighted spherical/spheroidal harmonics *)

BeginPackage["SpinWeightedHarmonics`"];

SWSH::usage = "SWSH[s, l, m, theta, phi] computes spin-weighted spherical harmonic ₛYₗₘ(θ,φ) via Wigner D-matrices.";
SWSHTheta::usage = "SWSHTheta[s, l, m, theta, omega, a] computes the θ-dependent part of ₛYₗₘ for given ω,a (spherical limit, no φ dependence).";
EthSWSH::usage = "EthSWSH[s, f, theta, m] applies the spin-raising operator ð to f(θ) with azimuthal number m.";
EthBarSWSH::usage = "EthBarSWSH[s, f, theta, m] applies the spin-lowering operator ð̄ to f(θ) with azimuthal number m.";
SWSHEigenvalue::usage = "SWSHEigenvalue[s, l] returns the eigenvalue of the spin-weighted Laplacian: l(l+1) - s(s+1).";

Begin["`Private`"];

SWSH[s_, l_, m_, theta_, phi_] := 
  Sqrt[(2 l + 1)/(4 Pi)] WignerD[{l, m, -s}, 0, theta, 0] Exp[I m phi];

SWSHTheta[s_, l_, m_, theta_, omega_, a_] := 
  Sqrt[(2 l + 1)/(4 Pi)] WignerD[{l, m, -s}, 0, theta, 0];

EthSWSH[s_, f_, theta_, m_] := 
  -Sin[theta]^s D[Sin[theta]^(-s) f, theta] + m Csc[theta] f;

EthBarSWSH[s_, f_, theta_, m_] := 
  -Sin[theta]^(-s) D[Sin[theta]^s f, theta] - m Csc[theta] f;

SWSHEigenvalue[s_, l_] := l (l + 1) - s (s + 1);

End[];
EndPackage[];
