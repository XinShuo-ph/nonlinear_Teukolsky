(* Angular coupling and source comparison - fixed loading order *)

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];

(* Load TeukolskyRadial FIRST to avoid shadowing *)
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];
Needs["SpinWeightedHarmonics`"];
Needs["ModeCoupling`"];

Print["=== Angular Coupling + Source Comparison (v2) ==="];

omega = 0.37367168441804166 - 0.08896231568893422 I;
lambda = 0.;

(* Step 1: Verify L†₂ eigenvalue *)
Print["\n--- Step 1: L†₂ eigenvalue check ---"];
Module[{th = N[Pi/4], ldagVal, sm1Val},
  ldagVal = ModeCoupling`LdagS[2, -2, 2, 2, 0., th];
  sm1Val = SWSHSpheroidalS[-1, 2, 2, 0., th];
  Print["L†₂ S / S_{-1} = ", ldagVal / sm1Val, " (expect 2)"];
];

(* Step 2: Angular coupling constants *)
Print["\n--- Step 2: Angular coupling C1, C2 ---"];
Module[{normSq, C1, C2},
  normSq = NIntegrate[SWSHSpheroidalS[-2, 4, 4, 0., th]^2 Sin[th], {th, 0, Pi}];
  
  C1 = NIntegrate[
    ModeCoupling`LdagS[2, -2, 2, 2, 0., th]^2 * SWSHSpheroidalS[-2, 4, 4, 0., th] * Sin[th],
    {th, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 30
  ] / normSq;
  
  C2 = NIntegrate[
    SWSHSpheroidalS[-2, 2, 2, 0., th] * ModeCoupling`LdagLdagS[1, 2, -2, 2, 2, 0., th] *
    SWSHSpheroidalS[-2, 4, 4, 0., th] * Sin[th],
    {th, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 30
  ] / normSq;
  
  Print["C1 = ", C1];
  Print["C2 = ", C2];
  
  (* Step 3: R, R', D†-chain for s=+2 *)
  Print["\n--- Step 3: R_{s=+2} and D†-chain at r=5 ---"];
  Module[{R5, Rp5, dArr, A1v, A2v, rv = 5.0, g, gb},
    R5 = LeaverRadialFunction[2, omega, 2, 0.0, lambda, rv];
    Rp5 = LeaverRadialDerivative[2, omega, 2, 0.0, lambda, rv, 1];
    Print["R(5) = ", R5, ", |R| = ", Abs[R5]];
    Print["R'(5) = ", Rp5, ", |R'| = ", Abs[Rp5]];
    
    dArr = StableDdagArray[6, 2, omega, 2, 0.0, lambda, rv];
    Print["\nD† chain:"];
    Do[Print["  d", n, " = ", dArr[[n + 1]]], {n, 0, 6}];
    
    (* Verify d0 = R *)
    Print["  |d0 - R|/|R| = ", Abs[dArr[[1]] - R5]/Abs[R5]];
    
    (* Step 4: A1, A2 *)
    Print["\n--- Step 4: A1, A2 ---"];
    g = rv; gb = rv;
    Module[{RR = dArr[[1]], d1 = dArr[[2]], d2 = dArr[[3]], d3 = dArr[[4]],
            d4 = dArr[[5]], d5 = dArr[[6]], d6 = dArr[[7]], rr = rv},
      
      A1v = -45 RR^2 g / (2 gb^7) + 3 (15 g - gb) RR d1 / gb^6
        + 3 (gb - 15 g) d1^2 / (2 gb^5) + (3 gb - 42 g) RR d2 / (2 gb^5)
        + 6 RR g d3 / gb^4 + 3 (7 g - gb) d1 d2 / gb^4
        + 3 (2 gb - 13 g) d2^2 / (8 gb^3) + (gb - 12 g) d1 d3 / (2 gb^3)
        - (7 g + 4 rr) RR d4 / (8 gb^3) + (11 g - gb) d2 d3 / (4 gb^2)
        + (4 g + rr) d1 d4 / (4 gb^2) + rr RR d5 / (4 gb^2)
        - 3 g d3^2 / (8 gb) - g d2 d4 / (2 gb) - g d1 d5 / (8 gb);
      
      A2v = -3 RR d1 / gb^5 + 3 rr RR d2 / gb^5
        + 3 d1^2 / gb^4 + 3 rr d2^2 / (2 gb^3)
        - 3 (2 rr + gb) d1 d2 / (2 gb^4) - 3 RR g d3 / (2 gb^4)
        + (rr + g) d1 d3 / gb^3 + (3 g - gb) RR d4 / (4 gb^3)
        - (2 rr + 3 g) d2 d3 / (4 gb^2) + (gb - 6 g) d1 d4 / (8 gb^2)
        + (gb - 2 g) RR d5 / (8 gb^2) + g d3^2 / (4 gb)
        + 7 g d2 d4 / (16 gb) + g d1 d5 / (4 gb) + RR g d6 / (16 gb);
      
      Print["A1 = ", A1v, ", |A1| = ", Abs[A1v]];
      Print["A2 = ", A2v, ", |A2| = ", Abs[A2v]];
    ];
    
    (* Step 5: Q from A-path *)
    Print["\n--- Step 5: Comparison ---"];
    Module[{QfromA, QappD, Del, W1v, W2v, W3v, del6},
      QfromA = A1v * C1 + A2v * C2;
      
      Del = rv^2 - 2 rv;
      W1v = -13*rv^10*omega^6 - 34 I*rv^9*omega^5 + rv^8*(35+269 I omega)*omega^4 +
        rv^7*(131 I omega+99)*I*omega^3 + rv^6*(865*omega^2-949 I omega+44)*omega^2 +
        rv^5*(1249*omega^2+530 I omega-35)*I*omega +
        rv^4*(-53*omega^2-196 I omega+557)*I*omega + rv^3*(2144*omega^2-1540 I omega+120) +
        rv^2*(-1380*omega^2+930 I omega-564) + rv*(816+408 I omega) - 168 I omega - 336;
      
      W2v = 32 I*rv^8*omega^5 - 78*rv^7*omega^4 - rv^6*(424 I omega+130)*I*omega^3 +
        rv^5*(154+582 I omega)*omega^2 + rv^4*(-968*omega^2+1227 I omega+42)*I*omega -
        rv^3*(2320 I omega+300)*I*omega + rv^2*(-936*omega^2+1291 I omega+48) -
        rv*(192+2352 I omega) + 1152 I omega + 192;
      
      W3v = 19*rv^8*omega^4 + 50 I*rv^7*omega^3 - rv^6*(86+143 I omega)*omega^2 -
        rv^5*(339 I omega+91)*I*omega + rv^4*(-339*omega^2+538 I omega+42) -
        rv^3*(306+945 I omega) + rv^2*(810+447 I omega) - 912*rv + 360;
      
      QappD = (5/(48 Sqrt[7 Pi])) (rv^2 W1v R5^2 + rv^2 Del W2v R5 Rp5 + Del^2 W3v Rp5^2);
      
      del6 = Del^6;
      
      Print["Q_A = A1*C1 + A2*C2 = ", QfromA];
      Print["|Q_A| = ", Abs[QfromA]];
      Print["Q_AppD = ", QappD];
      Print["|Q_AppD| = ", Abs[QappD]];
      Print["-(Del^6/16)*Q_A = ", -(del6/16) QfromA];
      Print["Ratio Q_AppD / [-(Del^6/16)*Q_A] = ", QappD / (-(del6/16) QfromA)];
      
      (* Also try WITHOUT the Del^6/16 factor *)
      Print["\nRatio Q_AppD / Q_A = ", QappD / QfromA];
    ];
  ];
];
