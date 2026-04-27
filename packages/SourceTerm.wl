(* ::Package:: *)
(* Second-order Teukolsky source term S₄⁽²⁾ from Paper I (2401.15516) *)
(* Implements A₁-A₄ radial coefficients and angular projection Q(r)    *)

BeginPackage["SourceTerm`", {"KerrGeometry`", "SpinWeightedHarmonics`", "TeukolskyRadial`", "KerrQNM`", "ModeCoupling`"}];

SourceA1::usage = "SourceA1[d, gam, gambar] returns A₁ (Paper I Eq. 37). d = {R, D†R, ..., D†⁵R}.";
SourceA2::usage = "SourceA2[d, gam, gambar] returns A₂ (Paper I Eq. 38). d = {R, ..., D†⁶R}.";
SourceA3::usage = "SourceA3[d, gam, gambar] returns A₃ (Paper I Eq. 39). d = {R, ..., D†⁶R}.";
SourceA4::usage = "SourceA4[d, gam, gambar] returns A₄ (Paper I Eq. 40). d = {R, ..., D†⁵R}.";
AssembleSource::usage = "AssembleSource[l, m, n, a, r, theta] returns 2Γ̄⁴Σ S₄⁽²⁾ × 16/Δ⁶ at (r,θ).";
ProjectedSource::usage = "ProjectedSource[lL, mL, lQ, a, r] returns Q(r) for channel (lL,mL)→(lQ,2mL).";
ComputeDdagArray::usage = "ComputeDdagArray[nMax, s, omega, m, a, lambda, r, leaverNMax] returns {R, D†R, ..., D†^nMax R}.";

Begin["`Private`"];

M = 1;

(* ================================================================== *)
(* Helper: compute array of D†₂ⁿR for n=0..nMax                      *)
(* ================================================================== *)
ComputeDdagArray[nMaxDeriv_Integer, s_Integer, omega_, m_Integer, a_, lambda_, r_?NumericQ, leaverNMax_Integer:100] :=
  StableDdagArray[nMaxDeriv, s, omega, m, a, lambda, r, leaverNMax];

(* ================================================================== *)
(* A₁: Paper I Eq. 37 (15 terms)                                      *)
(* d = {R, D†R, D†²R, D†³R, D†⁴R, D†⁵R} (indices 1-6)              *)
(* gam = Γ = r + ia cosθ, gambar = Γ̄ = r - ia cosθ                   *)
(* r = Re[Γ̄] = Re[Γ]                                                  *)
(* ================================================================== *)
SourceA1[d_List, gam_, gambar_] := Module[{R, d1, d2, d3, d4, d5, gb, g, r},
  {R, d1, d2, d3, d4, d5} = d[[1;;6]];
  g = gam; gb = gambar;
  r = Re[gb];
  
  -45 R^2 g / (2 gb^7)
  + 3 (15 g - gb) R d1 / gb^6
  + 3 (gb - 15 g) d1^2 / (2 gb^5)
  + (3 gb - 42 g) R d2 / (2 gb^5)
  + 6 R g d3 / gb^4
  + 3 (7 g - gb) d1 d2 / gb^4
  + 3 (2 gb - 13 g) d2^2 / (8 gb^3)
  + (gb - 12 g) d1 d3 / (2 gb^3)
  - (7 g + 4 r) R d4 / (8 gb^3)
  + (11 g - gb) d2 d3 / (4 gb^2)
  + (4 g + r) d1 d4 / (4 gb^2)
  + r R d5 / (4 gb^2)
  - 3 g d3^2 / (8 gb)
  - g d2 d4 / (2 gb)
  - g d1 d5 / (8 gb)
];

(* ================================================================== *)
(* A₂: Paper I Eq. 38 (15 terms)                                      *)
(* d = {R, D†R, ..., D†⁶R} (indices 1-7)                             *)
(* ================================================================== *)
SourceA2[d_List, gam_, gambar_] := Module[{R, d1, d2, d3, d4, d5, d6, gb, g, r},
  {R, d1, d2, d3, d4, d5, d6} = d[[1;;7]];
  g = gam; gb = gambar;
  r = Re[gb];
  
  -3 R d1 / gb^5
  + 3 r R d2 / gb^5
  + 3 d1^2 / gb^4
  + 3 r d2^2 / (2 gb^3)
  - 3 (2 r + gb) d1 d2 / (2 gb^4)
  - 3 R g d3 / (2 gb^4)
  + (r + g) d1 d3 / gb^3
  + (3 g - gb) R d4 / (4 gb^3)
  - (2 r + 3 g) d2 d3 / (4 gb^2)
  + (gb - 6 g) d1 d4 / (8 gb^2)
  + (gb - 2 g) R d5 / (8 gb^2)
  + g d3^2 / (4 gb)
  + 7 g d2 d4 / (16 gb)
  + g d1 d5 / (4 gb)
  + R g d6 / (16 gb)
];

(* ================================================================== *)
(* A₃: Paper I Eq. 39 (15 terms, vanishes at a=0)                     *)
(* ================================================================== *)
SourceA3[d_List, gam_, gambar_] := Module[{R, d1, d2, d3, d4, d5, d6, gb, g, r},
  {R, d1, d2, d3, d4, d5, d6} = d[[1;;7]];
  g = gam; gb = gambar;
  r = Re[gb];
  
  5 (2 gb - 3 g) R d1 / gb^7
  + (15 g - 11 gb) d1^2 / gb^6
  + 5 (2 g - gb) R d2 / gb^6
  + (23 gb - 34 g) d1 d2 / (2 gb^5)
  + (gb - 6 g) R d3 / (2 gb^5)
  + 3 (3 g - 2 gb) d2^2 / (2 gb^4)
  + (15 g - 8 gb) d1 d3 / (3 gb^4)
  + (2 r + g) R d4 / (6 gb^4)
  + (16 gb - 29 g) d2 d3 / (12 gb^3)
  + (4 gb - 21 g) d1 d4 / (24 gb^3)
  - (3 gb + 2 r) R d5 / (24 gb^3)
  + (3 g - 4 gb) d3^2 / (12 gb^2)
  + (8 g - gb) d2 d4 / (24 gb^2)
  + r d1 d5 / (6 gb^2)
  + R d6 / (24 gb)
];

(* ================================================================== *)
(* A₄: Paper I Eq. 40 (9 terms, vanishes at a=0)                      *)
(* d = {R, D†R, ..., D†⁵R} (indices 1-6)                             *)
(* ================================================================== *)
SourceA4[d_List, gam_, gambar_] := Module[{R, d1, d2, d3, d4, d5, gb, g, r},
  {R, d1, d2, d3, d4, d5} = d[[1;;6]];
  g = gam; gb = gambar;
  r = Re[gb];
  
  (45 g - 60 gb) d1^2 / (2 gb^7)
  + (42 gb - 30 g) d1 d2 / gb^6
  + 9 (2 g - 3 gb) d2^2 / (2 gb^5)
  + 9 (2 g - 3 gb) d1 d3 / (2 gb^5)
  + 3 (5 gb - 3 g) d2 d3 / (2 gb^4)
  + (5 gb - 3 g) d1 d4 / (2 gb^4)
  + 3 (g - 2 gb) d3^2 / (8 gb^3)
  + (g - 2 gb) d2 d4 / (2 gb^3)
  + (g - 2 gb) d1 d5 / (8 gb^3)
];

(* ================================================================== *)
(* Source Assembly: 2Γ̄⁴Σ S₄⁽²⁾ × 16/Δ⁶ at (r, θ)                   *)
(* = A₁[L†₂S]² + A₂[S·L†₁L†₂S] + A₃[3iasinθ·S·L†₂S] + A₄[asinθ·S]² *)
(* ================================================================== *)
AssembleSource[l_Integer, m_Integer, n_Integer:0, a_?NumericQ, r_?NumericQ, theta_?NumericQ] := Module[
  {qnmData, omega, lambda, nMax = 100,
   dArr, gam, gambar, aomega,
   a1, a2, a3, a4,
   angS, ldagS2, ldagldagS12,
   ang1, ang2, ang3, ang4},
  
  qnmData = KerrQNMData[2, l, m, a, n];
  omega = qnmData["omega"];
  lambda = qnmData["Alm"];
  
  dArr = ComputeDdagArray[6, 2, omega, m, a, lambda, r, nMax];
  gam = KerrGamma[r, theta, a];
  gambar = KerrGammaBar[r, theta, a];
  aomega = a * omega;
  
  a1 = SourceA1[dArr, gam, gambar];
  a2 = SourceA2[dArr, gam, gambar];
  a3 = SourceA3[dArr, gam, gambar];
  a4 = SourceA4[dArr, gam, gambar];
  
  angS = SWSHSpheroidalS[-2, l, m, aomega, theta];
  ldagS2 = LdagS[2, -2, l, m, aomega, theta];
  ldagldagS12 = LdagLdagS[1, 2, -2, l, m, aomega, theta];
  
  ang1 = ldagS2^2;
  ang2 = angS * ldagldagS12;
  ang3 = 3 I a Sin[theta] * angS * ldagS2;
  ang4 = (a Sin[theta] * angS)^2;
  
  a1 * ang1 + a2 * ang2 + a3 * ang3 + a4 * ang4
];

(* ================================================================== *)
(* Angular Projection Q(r) = <source | S_{lQ}> / <S_{lQ} | S_{lQ}>    *)
(* For channel (lL, mL) → (lQ, 2mL) at frequency 2ωL                  *)
(* ================================================================== *)
ProjectedSource[lL_Integer, mL_Integer, lQ_Integer, a_?NumericQ, r_?NumericQ, nOvertone_Integer:0] := Module[
  {qnmData, omegaL, aomegaL, aomega2, omega2,
   lambdaL, dArr, gam, gambar, nMax = 100,
   a1, a2, a3, a4,
   integrand, normSq, result},
  
  qnmData = KerrQNMData[2, lL, mL, a, nOvertone];
  omegaL = qnmData["omega"];
  lambdaL = qnmData["Alm"];
  omega2 = 2 omegaL;
  aomegaL = a * omegaL;
  aomega2 = a * omega2;
  
  dArr = ComputeDdagArray[6, 2, omegaL, mL, a, lambdaL, r, nMax];
  
  integrand[theta_?NumericQ] := Module[{g, gb, a1v, a2v, a3v, a4v,
    angS, ldagS2, ldagldagS12, sourceVal, slQ},
    g = KerrGamma[r, theta, a];
    gb = KerrGammaBar[r, theta, a];
    
    a1v = SourceA1[dArr, g, gb];
    a2v = SourceA2[dArr, g, gb];
    a3v = SourceA3[dArr, g, gb];
    a4v = SourceA4[dArr, g, gb];
    
    angS = SWSHSpheroidalS[-2, lL, mL, aomegaL, theta];
    ldagS2 = LdagS[2, -2, lL, mL, aomegaL, theta];
    ldagldagS12 = LdagLdagS[1, 2, -2, lL, mL, aomegaL, theta];
    
    sourceVal = a1v * ldagS2^2 + a2v * angS * ldagldagS12 
              + a3v * 3 I a Sin[theta] * angS * ldagS2 
              + a4v * (a Sin[theta] * angS)^2;
    
    slQ = SWSHSpheroidalS[-2, lQ, 2 mL, aomega2, theta];
    
    sourceVal * slQ * Sin[theta]
  ];
  
  normSq = NIntegrate[
    SWSHSpheroidalS[-2, lQ, 2 mL, aomega2, theta]^2 Sin[theta],
    {theta, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 20
  ];
  
  result = NIntegrate[integrand[theta], {theta, 0, Pi},
    Method -> "GaussKronrod", MaxRecursion -> 20, PrecisionGoal -> 8];
  
  result / normSq
];

End[];

EndPackage[];
