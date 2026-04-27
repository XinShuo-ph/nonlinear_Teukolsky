(* Direct comparison: A-coefficient path vs Appendix D formula *)

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];
Needs["SpinWeightedHarmonics`"];

Print["=== Direct Source Comparison: A-path vs Appendix D ==="];

s = 2; l = 2; m = 2; a = 0.0;
omega = 0.37367168441804166 - 0.08896231568893422 I;
lambda = 0.;
rv = 5.0;

(* ================================================================ *)
(* Step 1: R and R' for s=+2 *)
(* ================================================================ *)
Print["\n--- Step 1: R_{s=+2}(5) ---"];
R5 = LeaverRadialFunction[2, omega, 2, 0.0, lambda, rv];
Rp5 = LeaverRadialDerivative[2, omega, 2, 0.0, lambda, rv, 1];
Print["R(5) = ", R5, ", |R| = ", Abs[R5]];
Print["R'(5) = ", Rp5, ", |R'| = ", Abs[Rp5]];

(* ================================================================ *)
(* Step 2: Appendix D formula directly *)
(* ================================================================ *)
Print["\n--- Step 2: Appendix D formula Q(r) ---"];

W1[r_, w_] := -13 r^10 w^6 - 34 I r^9 w^5 + r^8 (35 + 269 I w) w^4 + 
  r^7 (131 I w + 99) I w^3 + r^6 (865 w^2 - 949 I w + 44) w^2 + 
  r^5 (1249 w^2 + 530 I w - 35) I w + 
  r^4 (-53 w^2 - 196 I w + 557) I w + r^3 (2144 w^2 - 1540 I w + 120) + 
  r^2 (-1380 w^2 + 930 I w - 564) + r (816 + 408 I w) - 168 I w - 336;

W2[r_, w_] := 32 I r^8 w^5 - 78 r^7 w^4 - r^6 (424 I w + 130) I w^3 + 
  r^5 (154 + 582 I w) w^2 + r^4 (-968 w^2 + 1227 I w + 42) I w - 
  r^3 (2320 I w + 300) I w + r^2 (-936 w^2 + 1291 I w + 48) - 
  r (192 + 2352 I w) + 1152 I w + 192;

W3[r_, w_] := 19 r^8 w^4 + 50 I r^7 w^3 - r^6 (86 + 143 I w) w^2 - 
  r^5 (339 I w + 91) I w + r^4 (-339 w^2 + 538 I w + 42) - 
  r^3 (306 + 945 I w) + r^2 (810 + 447 I w) - 912 r + 360;

Del[r_] := r^2 - 2 r;

w1val = W1[rv, omega];
w2val = W2[rv, omega];
w3val = W3[rv, omega];
delval = Del[rv];

Qappd = (5/(48 Sqrt[7 Pi])) (
  rv^2 w1val R5^2 + 
  rv^2 delval w2val R5 Rp5 + 
  delval^2 w3val Rp5^2
);

Print["W1(5,w) = ", w1val];
Print["W2(5,w) = ", w2val];
Print["W3(5,w) = ", w3val];
Print["Q_AppD(5) = ", Qappd];
Print["|Q_AppD| = ", Abs[Qappd]];

(* ================================================================ *)
(* Step 3: D†₂ chain for s=+2 *)
(* ================================================================ *)
Print["\n--- Step 3: D†₂ chain for s=+2 ---"];
dArr = StableDdagArray[6, 2, omega, 2, 0.0, lambda, rv];
Print["D†₂⁰R = R(5) = ", dArr[[1]], " (should match Step 1)"];
Print["D†₂¹R = ", dArr[[2]]];
Print["D†₂²R = ", dArr[[3]]];
Print["D†₂³R = ", dArr[[4]]];
Print["D†₂⁴R = ", dArr[[5]]];
Print["D†₂⁵R = ", dArr[[6]]];
Print["D†₂⁶R = ", dArr[[7]]];

(* Verify D†₂⁰R = R *)
Print["\n|D†₂⁰R - R|/|R| = ", Abs[dArr[[1]] - R5]/Abs[R5]];

(* Verify D†₂¹R = R' + P₂ R *)
Module[{KK, Delta, P2, expected},
  KK = omega (rv^2 + a^2) - a m;
  Delta = rv^2 - 2 rv + a^2;
  P2 = I KK/Delta + 4 (rv - 1)/Delta;
  expected = Rp5 + P2 R5;
  Print["|D†₂¹R - (R'+P₂R)|/|D†₂¹R| = ", Abs[dArr[[2]] - expected]/Abs[dArr[[2]]]];
];

(* ================================================================ *)
(* Step 4: A1, A2 at r=5, Schwarzschild *)
(* ================================================================ *)
Print["\n--- Step 4: A1, A2 for Schwarzschild (g = gb = r = 5) ---"];

Module[{RR, d1, d2, d3, d4, d5, d6, g, gb, rr, a1, a2},
  {RR, d1, d2, d3, d4, d5, d6} = dArr[[1;;7]];
  g = rv;  (* For a=0: Gamma = r *)
  gb = rv; (* For a=0: Gammabar = r *)
  rr = rv;
  
  (* A1 from Paper I Eq. 37 *)
  a1 = -45 RR^2 g / (2 gb^7)
    + 3 (15 g - gb) RR d1 / gb^6
    + 3 (gb - 15 g) d1^2 / (2 gb^5)
    + (3 gb - 42 g) RR d2 / (2 gb^5)
    + 6 RR g d3 / gb^4
    + 3 (7 g - gb) d1 d2 / gb^4
    + 3 (2 gb - 13 g) d2^2 / (8 gb^3)
    + (gb - 12 g) d1 d3 / (2 gb^3)
    - (7 g + 4 rr) RR d4 / (8 gb^3)
    + (11 g - gb) d2 d3 / (4 gb^2)
    + (4 g + rr) d1 d4 / (4 gb^2)
    + rr RR d5 / (4 gb^2)
    - 3 g d3^2 / (8 gb)
    - g d2 d4 / (2 gb)
    - g d1 d5 / (8 gb);
  
  (* A2 from Paper I Eq. 38 *)
  a2 = -3 RR d1 / gb^5
    + 3 rr RR d2 / gb^5
    + 3 d1^2 / gb^4
    + 3 rr d2^2 / (2 gb^3)
    - 3 (2 rr + gb) d1 d2 / (2 gb^4)
    - 3 RR g d3 / (2 gb^4)
    + (rr + g) d1 d3 / gb^3
    + (3 g - gb) RR d4 / (4 gb^3)
    - (2 rr + 3 g) d2 d3 / (4 gb^2)
    + (gb - 6 g) d1 d4 / (8 gb^2)
    + (gb - 2 g) RR d5 / (8 gb^2)
    + g d3^2 / (4 gb)
    + 7 g d2 d4 / (16 gb)
    + g d1 d5 / (4 gb)
    + RR g d6 / (16 gb);
  
  Print["A1(5) = ", a1, ", |A1| = ", Abs[a1]];
  Print["A2(5) = ", a2, ", |A2| = ", Abs[a2]];
  
  (* For Schwarzschild (a=0), g=gb=r, so many terms simplify *)
  (* E.g., in A1: (15g-gb) = 14r, (gb-15g) = -14r, etc. *)
  
  (* ================================================================ *)
  (* Step 5: Angular coupling constants (Schwarzschild) *)
  (* ================================================================ *)
  Print["\n--- Step 5: Angular coupling (Schwarzschild, a=0) ---"];
  Module[{aomega = 0.0, aomega2 = 0.0, lQ = 4, m2 = 2 m,
          slQ, ang1Integrand, ang2Integrand, C1, C2, normSq, QProjPath},
    
    normSq = NIntegrate[
      SWSHSpheroidalS[-2, lQ, m2, aomega2, theta]^2 Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod"
    ];
    Print["normSq(S_{lQ}) = ", normSq];
    
    (* C1 = integral of [L†₂ S_{lL}]² × S_{lQ} sinθ / normSq *)
    C1 = NIntegrate[
      LdagS[2, -2, l, m, aomega, theta]^2 * 
      SWSHSpheroidalS[-2, lQ, m2, aomega2, theta] * Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod"
    ] / normSq;
    
    (* C2 = integral of S_{lL} × L†₁L†₂S_{lL} × S_{lQ} sinθ / normSq *)
    C2 = NIntegrate[
      SWSHSpheroidalS[-2, l, m, aomega, theta] * 
      LdagLdagS[1, 2, -2, l, m, aomega, theta] * 
      SWSHSpheroidalS[-2, lQ, m2, aomega2, theta] * Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod"
    ] / normSq;
    
    Print["C1 (L†₂S coupling) = ", C1];
    Print["C2 (S L†₁L†₂S coupling) = ", C2];
    
    (* Q_proj(r) = A1 × C1 + A2 × C2 *)
    QProjPath = a1 * C1 + a2 * C2;
    Print["\nQ_proj = A1*C1 + A2*C2 = ", QProjPath];
    Print["|Q_proj| = ", Abs[QProjPath]];
    
    Print["\nQ_AppD = ", Qappd];
    Print["|Q_AppD| = ", Abs[Qappd]];
    
    Print["\nRatio Q_proj / Q_AppD = ", QProjPath / Qappd];
    Print["Relative error = ", Abs[(QProjPath - Qappd) / Qappd]];
    
    (* Also show individual contributions *)
    Print["\nA1*C1 = ", a1 * C1, ", |A1*C1| = ", Abs[a1 * C1]];
    Print["A2*C2 = ", a2 * C2, ", |A2*C2| = ", Abs[a2 * C2]];
  ];
];

(* ================================================================ *)
(* Step 6: Cross-check using ProjectedSource directly *)
(* ================================================================ *)
Print["\n--- Step 6: ProjectedSource function ---"];
Needs["SourceTerm`"];
Needs["KerrQNM`"];
Module[{ps},
  ps = ProjectedSource[2, 2, 4, 0.0, rv];
  Print["ProjectedSource = ", ps];
  Print["Q = -(Del^6/16) * PS = ", -(Del[rv]^6/16) ps];
];
