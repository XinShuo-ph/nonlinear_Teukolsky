(* Verify angular coupling integrals for Schwarzschild l_L=2 → l_Q=4 *)
(* Compare numerical LdagS integrals with analytical 3j symbol values *)

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["SpinWeightedHarmonics`"];
Needs["ModeCoupling`"];

Print["=== Angular Coupling Verification ==="];

(* Parameters *)
s = -2; l = 2; m = 2; aomega = 0.0;
lQ = 4; mQ = 4; aomega2 = 0.0;

(* Step 1: Verify SWSHSpheroidalS values at specific theta *)
Print["\n--- Step 1: SWSH values at theta=Pi/4 ---"];
Module[{th = N[Pi/4]},
  Print["_{-2}S_{22}(Pi/4, aomega=0) = ", SWSHSpheroidalS[-2, 2, 2, 0., th]];
  Print["_{-2}S_{44}(Pi/4, aomega=0) = ", SWSHSpheroidalS[-2, 4, 4, 0., th]];
  Print["_{-1}S_{22}(Pi/4, aomega=0) = ", SWSHSpheroidalS[-1, 2, 2, 0., th]];
  Print["_{0}S_{22}(Pi/4, aomega=0)  = ", SWSHSpheroidalS[0, 2, 2, 0., th]];
];

(* Step 2: Verify LdagS at specific theta *)
Print["\n--- Step 2: L†₂ S_{-2,22} at theta=Pi/4 ---"];
Module[{th = N[Pi/4]},
  Module[{ldagVal, Sval, Sm1val, ratio},
    ldagVal = LdagS[2, -2, 2, 2, 0., th];
    Sval = SWSHSpheroidalS[-2, 2, 2, 0., th];
    Sm1val = SWSHSpheroidalS[-1, 2, 2, 0., th];
    Print["L†₂ _{-2}S_{22} = ", ldagVal];
    Print["_{-2}S_{22} = ", Sval];
    Print["_{-1}S_{22} = ", Sm1val];
    
    If[Abs[Sm1val] > 10^-10,
      ratio = ldagVal / Sm1val;
      Print["Ratio L†₂S / _{-1}S = ", ratio, " (should be ~±2 for l=2)"];
    ];
  ];
];

(* Step 3: Check normalization of SWSH *)
Print["\n--- Step 3: SWSH normalization ---"];
Module[{norm22, norm44},
  norm22 = NIntegrate[SWSHSpheroidalS[-2, 2, 2, 0., th]^2 Sin[th], {th, 0, Pi}];
  norm44 = NIntegrate[SWSHSpheroidalS[-2, 4, 4, 0., th]^2 Sin[th], {th, 0, Pi}];
  Print["<_{-2}S_{22}|_{-2}S_{22}> = ", norm22, " (should be 1/(4pi) = ", 1/(4Pi), ")"];
  Print["<_{-2}S_{44}|_{-2}S_{44}> = ", norm44, " (should be 1/(4pi) = ", 1/(4Pi), ")"];
];

(* Step 4: Angular coupling integrals *)
Print["\n--- Step 4: Angular coupling integrals ---"];

(* C1 = <[L†₂ S_{-2,22}]^2 | S_{-2,44}> *)
Module[{C1, C2, C3, C4, normSq},
  normSq = NIntegrate[
    SWSHSpheroidalS[-2, lQ, mQ, aomega2, th]^2 Sin[th],
    {th, 0, Pi}, Method -> "GaussKronrod"
  ];
  
  C1 = NIntegrate[
    LdagS[2, -2, 2, 2, 0., th]^2 * SWSHSpheroidalS[-2, 4, 4, 0., th] * Sin[th],
    {th, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 30
  ] / normSq;
  
  C2 = NIntegrate[
    SWSHSpheroidalS[-2, 2, 2, 0., th] * LdagLdagS[1, 2, -2, 2, 2, 0., th] *
    SWSHSpheroidalS[-2, 4, 4, 0., th] * Sin[th],
    {th, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 30
  ] / normSq;
  
  Print["normSq(_{-2}S_{44}) = ", normSq];
  Print["C1 = <[L†₂S]²|S_{44}>/norm = ", C1];
  Print["C2 = <S L†₁L†₂S|S_{44}>/norm = ", C2];
  
  (* Compare with analytical values *)
  (* From 3j symbols: *)
  (* <_{-1}Y_{22}^2 | _{-2}Y_{44}> = integral over sphere *)
  (* = (-1)^{m3+s3} sqrt((2l1+1)(2l2+1)(2l3+1)/(4pi)) *)
  (*   x (l1 l2 l3 ; m1 m2 -m3) x (l1 l2 l3 ; -s1 -s2 s3)  *)
  
  (* For [L†₂ S]² = 4 [_{-1}Y_{22}]² (see l=2 case) *)
  (* So C1 includes the factor 4 from the L†₂ eigenvalue squared *)
  
  (* Analytical: <_{-1}Y_{22}^2 | _{-2}Y_{44}> / <_{-2}Y_{44}|_{-2}Y_{44}> *)
  Module[{tj1, tj2, analIntegral, analC1},
    tj1 = ThreeJSymbol[{2, 2}, {2, 2}, {4, -4}];
    tj2 = ThreeJSymbol[{2, 1}, {2, 1}, {4, 2}];
    Print["\n3j symbols:"];
    Print["(2 2 4; 2 2 -4) = ", tj1, " = ", N[tj1]];
    Print["(2 2 4; 1 1 -2) = ", tj2, " = ", N[tj2]];
    
    analIntegral = (-1)^(4+(-2)) * Sqrt[5 * 5 * 9/(4 Pi)] * tj1 * tj2;
    Print["Analytical: <_{-1}Y_{22}^2 | _{-2}Y_{44}> = ", analIntegral, " = ", N[analIntegral]];
    
    analC1 = 4 * analIntegral / normSq;
    Print["Analytical C1 = 4 × analIntegral / norm = ", N[analC1]];
    Print["Numerical  C1 = ", C1];
    Print["Ratio num/anal = ", C1 / N[analC1]];
  ];
  
  (* For C2: <_{-2}Y_{22} × _{0}Y_{22} | _{-2}Y_{44}> *)
  (* L†₁L†₂ _{-2}Y_{22} = 2√6 × _{0}Y_{22} *)
  Module[{tj1b, tj2b, analIntegralB, analC2},
    tj1b = ThreeJSymbol[{2, 2}, {2, 2}, {4, -4}];
    tj2b = ThreeJSymbol[{2, 2}, {2, 0}, {4, 2}];
    Print["\n3j symbols for C2:"];
    Print["(2 2 4; 2 2 -4) = ", tj1b, " = ", N[tj1b]];
    Print["(2 2 4; 2 0 -2) = ", tj2b, " = ", N[tj2b]];
    
    analIntegralB = (-1)^(4+(-2)) * Sqrt[5 * 5 * 9/(4 Pi)] * tj1b * tj2b;
    Print["Analytical: <_{-2}Y_{22} × _{0}Y_{22} | _{-2}Y_{44}> = ", analIntegralB, " = ", N[analIntegralB]];
    
    analC2 = 2 Sqrt[6] * analIntegralB / normSq;
    Print["Analytical C2 = 2√6 × analIntegral / norm = ", N[analC2]];
    Print["Numerical  C2 = ", C2];
    Print["Ratio num/anal = ", C2 / N[analC2]];
  ];
  
  (* Step 5: Compare Q(r) via both methods *)
  Print["\n--- Step 5: Q(r) at r=5 ---"];
  Needs["TeukolskyRadial`"];
  Module[{omega, lambda, R5, Rp5, dArr, A1v, A2v, g, gb},
    omega = 0.37367168441804166 - 0.08896231568893422 I;
    lambda = 0.;
    
    R5 = LeaverRadialFunction[2, omega, 2, 0.0, lambda, 5.0];
    Rp5 = LeaverRadialDerivative[2, omega, 2, 0.0, lambda, 5.0, 1];
    
    dArr = StableDdagArray[6, 2, omega, 2, 0.0, lambda, 5.0];
    g = 5.0; gb = 5.0;
    
    A1v = -45 dArr[[1]]^2 g / (2 gb^7) + 3 (15 g - gb) dArr[[1]] dArr[[2]] / gb^6
      + 3 (gb - 15 g) dArr[[2]]^2 / (2 gb^5) + (3 gb - 42 g) dArr[[1]] dArr[[3]] / (2 gb^5)
      + 6 dArr[[1]] g dArr[[4]] / gb^4 + 3 (7 g - gb) dArr[[2]] dArr[[3]] / gb^4
      + 3 (2 gb - 13 g) dArr[[3]]^2 / (8 gb^3) + (gb - 12 g) dArr[[2]] dArr[[4]] / (2 gb^3)
      - (7 g + 4 * 5.0) dArr[[1]] dArr[[5]] / (8 gb^3) + (11 g - gb) dArr[[3]] dArr[[4]] / (4 gb^2)
      + (4 g + 5.0) dArr[[2]] dArr[[5]] / (4 gb^2) + 5.0 dArr[[1]] dArr[[6]] / (4 gb^2)
      - 3 g dArr[[4]]^2 / (8 gb) - g dArr[[3]] dArr[[5]] / (2 gb) - g dArr[[2]] dArr[[6]] / (8 gb);
    
    A2v = -3 dArr[[1]] dArr[[2]] / gb^5 + 3 * 5.0 * dArr[[1]] dArr[[3]] / gb^5
      + 3 dArr[[2]]^2 / gb^4 + 3 * 5.0 * dArr[[3]]^2 / (2 gb^3)
      - 3 (2*5.0 + gb) dArr[[2]] dArr[[3]] / (2 gb^4) - 3 dArr[[1]] g dArr[[4]] / (2 gb^4)
      + (5.0 + g) dArr[[2]] dArr[[4]] / gb^3 + (3 g - gb) dArr[[1]] dArr[[5]] / (4 gb^3)
      - (2*5.0 + 3 g) dArr[[3]] dArr[[4]] / (4 gb^2) + (gb - 6 g) dArr[[2]] dArr[[5]] / (8 gb^2)
      + (gb - 2 g) dArr[[1]] dArr[[6]] / (8 gb^2) + g dArr[[4]]^2 / (4 gb)
      + 7 g dArr[[3]] dArr[[5]] / (16 gb) + g dArr[[2]] dArr[[6]] / (4 gb)
      + dArr[[1]] g dArr[[7]] / (16 gb);
    
    Print["A1(5) = ", A1v, ", |A1| = ", Abs[A1v]];
    Print["A2(5) = ", A2v, ", |A2| = ", Abs[A2v]];
    
    (* Q from A-path *)
    Module[{QfromA},
      QfromA = A1v * C1 + A2v * C2;
      Print["\nQ_A = A1*C1 + A2*C2 = ", QfromA];
      Print["|Q_A| = ", Abs[QfromA]];
      
      (* Q from Appendix D *)
      Module[{W1v, W2v, W3v, Del5, QappD},
        W1v = -13*5.0^10*omega^6 - 34 I*5.0^9*omega^5 + 5.0^8*(35+269 I omega)*omega^4 +
          5.0^7*(131 I omega+99)*I*omega^3 + 5.0^6*(865*omega^2-949 I omega+44)*omega^2 +
          5.0^5*(1249*omega^2+530 I omega-35)*I*omega +
          5.0^4*(-53*omega^2-196 I omega+557)*I*omega + 5.0^3*(2144*omega^2-1540 I omega+120) +
          5.0^2*(-1380*omega^2+930 I omega-564) + 5.0*(816+408 I omega) - 168 I omega - 336;
        
        W2v = 32 I*5.0^8*omega^5 - 78*5.0^7*omega^4 - 5.0^6*(424 I omega+130)*I*omega^3 +
          5.0^5*(154+582 I omega)*omega^2 + 5.0^4*(-968*omega^2+1227 I omega+42)*I*omega -
          5.0^3*(2320 I omega+300)*I*omega + 5.0^2*(-936*omega^2+1291 I omega+48) -
          5.0*(192+2352 I omega) + 1152 I omega + 192;
        
        W3v = 19*5.0^8*omega^4 + 50 I*5.0^7*omega^3 - 5.0^6*(86+143 I omega)*omega^2 -
          5.0^5*(339 I omega+91)*I*omega + 5.0^4*(-339*omega^2+538 I omega+42) -
          5.0^3*(306+945 I omega) + 5.0^2*(810+447 I omega) - 912*5.0 + 360;
        
        Del5 = 5.0^2 - 2*5.0;
        
        QappD = (5/(48 Sqrt[7 Pi])) (
          5.0^2 W1v R5^2 + 5.0^2 Del5 W2v R5 Rp5 + Del5^2 W3v Rp5^2
        );
        
        Print["\nQ_AppD = ", QappD];
        Print["|Q_AppD| = ", Abs[QappD]];
        
        (* The relationship: Q_AppD should equal -(Del^6/16) * ProjectedSource *)
        (* And ProjectedSource ≈ Q_A (from A-path) *)
        (* So: Q_AppD = -(Del^6/16) * Q_A *)
        
        Module[{del6 = Del5^6},
          Print["\n--- Factor check ---"];
          Print["Del^6 = ", del6];
          Print["Del^6/16 = ", del6/16.];
          Print["-(Del^6/16) * Q_A = ", -(del6/16.) * QfromA];
          Print["Ratio Q_AppD / [-(Del^6/16)*Q_A] = ", QappD / (-(del6/16.) * QfromA)];
        ];
      ];
    ];
  ];
];
