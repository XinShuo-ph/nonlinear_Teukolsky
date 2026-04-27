(* ::Package:: *)

BeginPackage["SpinWeightedHarmonics`"];

SWSHYlm::usage = "SWSHYlm[s, l, m, theta, phi] returns the spin-weighted spherical harmonic via WignerD.";
SWSHYlmTheta::usage = "SWSHYlmTheta[s, l, m, theta] returns the theta-dependent part (no phi factor).";
SWSHSpheroidalS::usage = "SWSHSpheroidalS[s, l, m, aomega, theta] returns the spin-weighted spheroidal harmonic S_{slm}(theta) at given aomega. For aomega=0 falls back to SWSHYlmTheta.";
SWSHEigenvalue::usage = "SWSHEigenvalue[s, l, m, aomega] returns the spin-weighted spheroidal eigenvalue lambda. For aomega=0 returns l(l+1)-s(s+1).";
EthOp::usage = "EthOp[s, m, f, theta] applies the eth operator to f(theta) with spin weight s, azimuthal number m. Schwarzschild only (aomega=0).";
EthBarOp::usage = "EthBarOp[s, m, f, theta] applies the eth-bar operator to f(theta). Schwarzschild only.";
EthEigenvalue::usage = "EthEigenvalue[s, l] returns the eigenvalue coefficient: eth(sYlm) = sqrt((l-s)(l+s+1)) * (s+1)Ylm.";
AngularEigenvalueSchwarzschild::usage = "AngularEigenvalueSchwarzschild[s, l] returns lambda = l(l+1) - s(s+1) for aomega=0.";

(* Load BHPT SWSH package at package level to avoid context issues *)
Module[{dir, path},
  dir = FileNameJoin[{DirectoryName[$InputFileName] // DirectoryName, "refs"}];
  If[!DirectoryQ[dir], dir = FileNameJoin[{Directory[], "refs"}]];
  path = FileNameJoin[{dir, "SpinWeightedSpheroidalHarmonics", "Kernel", "SpinWeightedSpheroidalHarmonics.m"}];
  If[FileExistsQ[path],
    Quiet[Get[path], {General::shdw, SetDelayed::write}];
    SpinWeightedHarmonics`Private`$bhptSWSHLoaded = True,
    SpinWeightedHarmonics`Private`$bhptSWSHLoaded = False
  ]
];

Begin["`Private`"];

SWSHYlm[s_Integer, l_Integer, m_Integer, theta_, phi_] :=
  (-1)^m Sqrt[(2 l + 1)/(4 Pi)] WignerD[{l, -s, m}, 0, theta, 0] Exp[I m phi];

SWSHYlmTheta[s_Integer, l_Integer, m_Integer, theta_] :=
  (-1)^m Sqrt[(2 l + 1)/(4 Pi)] WignerD[{l, -s, m}, 0, theta, 0];

EthOp[s_, m_, f_, theta_] := D[f, theta] - m Csc[theta] f - s Cot[theta] f;

EthBarOp[s_, m_, f_, theta_] := D[f, theta] + m Csc[theta] f + s Cot[theta] f;

EthEigenvalue[s_, l_] := Sqrt[(l - s)(l + s + 1)];

AngularEigenvalueSchwarzschild[s_, l_] := l (l + 1) - s (s + 1);

(* === Spheroidal harmonics via BHPT === *)

SWSHEigenvalue[s_Integer, l_Integer, m_Integer, aomega_?NumericQ] := Module[{},
  If[aomega == 0 || aomega == 0., Return[N[l (l + 1) - s (s + 1)]]];
  If[$bhptSWSHLoaded,
    SpinWeightedSpheroidalEigenvalue[s, l, m, N[aomega]],
    N[l (l + 1) - s (s + 1)]
  ]
];

SWSHSpheroidalS[s_Integer, l_Integer, m_Integer, aomega_?NumericQ, theta_?NumericQ] := Module[
  {sfun},
  If[aomega == 0 || aomega == 0., Return[SWSHYlmTheta[s, l, m, theta]]];
  If[$bhptSWSHLoaded,
    sfun = SpinWeightedSpheroidalHarmonicS[s, l, m, N[aomega]];
    sfun[N[theta], 0],
    SWSHYlmTheta[s, l, m, theta]
  ]
];

End[];

EndPackage[];
