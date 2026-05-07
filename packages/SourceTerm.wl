(* ::Package:: *)
(* Second-order Teukolsky source term S₄⁽²⁾ from Paper I (2401.15516) *)
(* Implements A₁-A₄ radial coefficients and angular projection Q(r)    *)

BeginPackage["SourceTerm`", {"KerrGeometry`", "SpinWeightedHarmonics`"}];

SourceA1::usage = "SourceA1[d, gam, gambar] returns A₁ (Paper I Eq. 37). d = {R, D†R, ..., D†⁵R}.";
SourceA2::usage = "SourceA2[d, gam, gambar] returns A₂ (Paper I Eq. 38). d = {R, ..., D†⁶R}.";
SourceA3::usage = "SourceA3[d, gam, gambar] returns A₃ (Paper I Eq. 39). d = {R, ..., D†⁶R}.";
SourceA4::usage = "SourceA4[d, gam, gambar] returns A₄ (Paper I Eq. 40). d = {R, ..., D†⁵R}.";
AngularCoupling::usage = "AngularCoupling[lL, mL, lQ, wpAng] computes angular coupling coefficients {cg1, cg2, cg3, cg4} for Schwarzschild.";

Begin["`Private`"];

M = 1;

(* A₁: Paper I Eq. 37 (15 terms)
   d = {R, D†R, D†²R, D†³R, D†⁴R, D†⁵R}
   gam = Γ, gambar = Γ̄. For Schwarzschild: gam = gambar = r *)
SourceA1[d_List, gam_, gambar_] := Module[{R, d1, d2, d3, d4, d5, gb, g, r},
  {R, d1, d2, d3, d4, d5} = d[[1 ;; 6]];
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

(* A₂: Paper I Eq. 38 (15 terms)
   d = {R, D†R, ..., D†⁶R} *)
SourceA2[d_List, gam_, gambar_] := Module[{R, d1, d2, d3, d4, d5, d6, gb, g, r},
  {R, d1, d2, d3, d4, d5, d6} = d[[1 ;; 7]];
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

(* A₃: Paper I Eq. 39 (vanishes at a=0)
   d = {R, D†R, ..., D†⁶R} *)
SourceA3[d_List, gam_, gambar_] := Module[{R, d1, d2, d3, d4, d5, d6, gb, g, r},
  {R, d1, d2, d3, d4, d5, d6} = d[[1 ;; 7]];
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

(* A₄: Paper I Eq. 40 (vanishes at a=0)
   d = {R, D†R, ..., D†⁵R} *)
SourceA4[d_List, gam_, gambar_] := Module[{R, d1, d2, d3, d4, d5, gb, g, r},
  {R, d1, d2, d3, d4, d5} = d[[1 ;; 6]];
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

(* Angular coupling for Schwarzschild: (lL,mL)×(lL,mL) → (lQ,2mL)
   cg1 = <(L†₂S)² | S_Q> / <S_Q|S_Q>
   cg2 = <S·L†₁L†₂S | S_Q> / <S_Q|S_Q>
   A3/A4 vanish for a=0, so cg3/cg4 are not needed *)
AngularCoupling[lL_Integer, mL_Integer, lQ_Integer, wpAng_Integer:80] := Module[
  {dth, normSq, cg1, cg2, mQ = 2 mL},

  dth = SetPrecision[10^(-Round[wpAng/3]), wpAng];

  ldS[n_, s_, l_, m_, th_] := Module[{f, fp, fm},
    f = SWSHYlmTheta[s, l, m, th];
    fp = SWSHYlmTheta[s, l, m, th + dth];
    fm = SWSHYlmTheta[s, l, m, th - dth];
    (fp - fm)/(2 dth) - m Csc[th] f + n Cot[th] f
  ];

  ldldS[n1_, n2_, s_, l_, m_, th_] := Module[{f, fp, fm},
    f = ldS[n2, s, l, m, th];
    fp = ldS[n2, s, l, m, th + dth];
    fm = ldS[n2, s, l, m, th - dth];
    (fp - fm)/(2 dth) - m Csc[th] f + n1 Cot[th] f
  ];

  normSq = NIntegrate[
    SWSHYlmTheta[-2, lQ, mQ, theta]^2 Sin[theta],
    {theta, 0, Pi}, WorkingPrecision -> wpAng,
    Method -> "GaussKronrod", MaxRecursion -> 30];

  cg1 = NIntegrate[
    ldS[2, -2, lL, mL, theta]^2 SWSHYlmTheta[-2, lQ, mQ, theta] Sin[theta],
    {theta, 0, Pi}, WorkingPrecision -> wpAng,
    Method -> "GaussKronrod", MaxRecursion -> 30] / normSq;

  cg2 = NIntegrate[
    SWSHYlmTheta[-2, lL, mL, theta] ldldS[1, 2, -2, lL, mL, theta] *
    SWSHYlmTheta[-2, lQ, mQ, theta] Sin[theta],
    {theta, 0, Pi}, WorkingPrecision -> wpAng,
    Method -> "GaussKronrod", MaxRecursion -> 30] / normSq;

  <|"cg1" -> cg1, "cg2" -> cg2|>
];

End[];

EndPackage[];
