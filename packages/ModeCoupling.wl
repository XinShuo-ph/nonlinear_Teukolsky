(* ::Package:: *)

BeginPackage["ModeCoupling`", {"KerrGeometry`", "NewmanPenrose`", "SpinWeightedHarmonics`"}];

AngularProjection::usage = "AngularProjection[integrand, sOut, lOut, mOut, aomega] computes the angular projection integral int_0^pi integrand(theta) * Conjugate[S_{sOut,lOut,mOut}(theta)] sinTheta dTheta.";
LdagS::usage = "LdagS[n, s, l, m, aomega, theta] numerically evaluates L†_n S_{slm}(theta) where n is the operator subscript.";
LdagLdagS::usage = "LdagLdagS[n1, n2, s, l, m, aomega, theta] evaluates L†_{n1} L†_{n2} S_{slm}(theta).";
AngularBuildingBlock::usage = "AngularBuildingBlock[k, s, l, m, aomega, theta, a] returns angular building block k (1-4) for the source term.";
SchwarzschildCoupling::usage = "SchwarzschildCoupling[s1, l1, m1, s2, l2, m2, sOut, lOut, mOut] computes the Gaunt-like coupling integral for Schwarzschild via Wigner 3j.";

Begin["`Private`"];

M = 1;

(* === Angular Projection === *)
AngularProjection[integrand_, sOut_Integer, lOut_Integer, mOut_Integer, aomega_?NumericQ] := Module[
  {conjS},
  NIntegrate[
    integrand[theta] * Conjugate[SWSHSpheroidalS[sOut, lOut, mOut, aomega, theta]] Sin[theta],
    {theta, 0, Pi},
    Method -> "GaussKronrod",
    MaxRecursion -> 20
  ]
];

(* === L†_n operator applied numerically === *)
(* ChanLnDag[n, f, theta, aomega, m] = df/dθ - m csc(θ) f - aω sin(θ) f + n cot(θ) f *)

numChanLnDag[n_Integer, fFun_, theta_?NumericQ, aomega_?NumericQ, m_Integer] := Module[
  {dth = 10^-6, f, df},
  f = fFun[theta];
  df = (fFun[theta + dth] - fFun[theta - dth]) / (2 dth);
  df - m Csc[theta] f - aomega Sin[theta] f + n Cot[theta] f
];

LdagS[n_Integer, s_Integer, l_Integer, m_Integer, aomega_?NumericQ, theta_?NumericQ] :=
  numChanLnDag[n,
    Function[th, SWSHSpheroidalS[s, l, m, aomega, th]],
    theta, aomega, m];

LdagLdagS[n1_Integer, n2_Integer, s_Integer, l_Integer, m_Integer, aomega_?NumericQ, theta_?NumericQ] :=
  numChanLnDag[n1,
    Function[th, LdagS[n2, s, l, m, aomega, th]],
    theta, aomega, m];

(* === Angular Building Blocks (Paper I eq. 4.45-4.48) === *)
(*
  k=1: [L†₂ S]²
  k=2: S · L†₁ L†₂ S
  k=3: 3ia sinθ · S · L†₂ S
  k=4: [a sinθ · S]²
*)
AngularBuildingBlock[1, s_Integer, l_Integer, m_Integer, aomega_?NumericQ, theta_?NumericQ, a_?NumericQ] :=
  LdagS[2, s, l, m, aomega, theta]^2;

AngularBuildingBlock[2, s_Integer, l_Integer, m_Integer, aomega_?NumericQ, theta_?NumericQ, a_?NumericQ] :=
  SWSHSpheroidalS[s, l, m, aomega, theta] * LdagLdagS[1, 2, s, l, m, aomega, theta];

AngularBuildingBlock[3, s_Integer, l_Integer, m_Integer, aomega_?NumericQ, theta_?NumericQ, a_?NumericQ] :=
  3 I a Sin[theta] * SWSHSpheroidalS[s, l, m, aomega, theta] * LdagS[2, s, l, m, aomega, theta];

AngularBuildingBlock[4, s_Integer, l_Integer, m_Integer, aomega_?NumericQ, theta_?NumericQ, a_?NumericQ] :=
  (a Sin[theta] * SWSHSpheroidalS[s, l, m, aomega, theta])^2;

(* === Wigner 3j coupling for Schwarzschild === *)
SchwarzschildCoupling[s1_Integer, l1_Integer, m1_Integer, s2_Integer, l2_Integer, m2_Integer,
                      sOut_Integer, lOut_Integer, mOut_Integer] := Module[
  {factor},
  If[mOut != m1 + m2, Return[0]];
  If[lOut < Abs[l1 - l2] || lOut > l1 + l2, Return[0]];
  factor = Sqrt[(2 l1 + 1)(2 l2 + 1)(2 lOut + 1) / (4 Pi)];
  factor * ThreeJSymbol[{l1, 0}, {l2, 0}, {lOut, 0}] *
           ThreeJSymbol[{l1, m1}, {l2, m2}, {lOut, -mOut}] * (-1)^mOut
];

End[];

EndPackage[];
