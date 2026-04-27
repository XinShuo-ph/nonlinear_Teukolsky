(* Coefficient decomposition: express Q(r) as F1 R² + F2 RR' + F3 R'² *)
(* Compare Appendix D coefficients vs A-path coefficients *)

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];

Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];
Needs["SpinWeightedHarmonics`"];
Needs["ModeCoupling`"];

Print["=== Q(r) Coefficient Decomposition ==="];

omega = 0.37367168441804166 - 0.08896231568893422 I;
rv = 5.0;
Del = rv^2 - 2 rv;
lambda = 0.;

(* Step 1: Appendix D coefficients *)
Print["\n--- Step 1: Appendix D W-polynomial coefficients at r=5 ---"];

W1v = -13*rv^10*omega^6 - 34 I*rv^9*omega^5 + rv^8*(35+269 I*omega)*omega^4 +
  rv^7*(131 I*omega+99)*I*omega^3 + rv^6*(865*omega^2-949 I*omega+44)*omega^2 +
  rv^5*(1249*omega^2+530 I*omega-35)*I*omega +
  rv^4*(-53*omega^2-196 I*omega+557)*I*omega + rv^3*(2144*omega^2-1540 I*omega+120) +
  rv^2*(-1380*omega^2+930 I*omega-564) + rv*(816+408 I*omega) - 168 I*omega - 336;

W2v = 32 I*rv^8*omega^5 - 78*rv^7*omega^4 - rv^6*(424 I*omega+130)*I*omega^3 +
  rv^5*(154+582 I*omega)*omega^2 + rv^4*(-968*omega^2+1227 I*omega+42)*I*omega -
  rv^3*(2320 I*omega+300)*I*omega + rv^2*(-936*omega^2+1291 I*omega+48) -
  rv*(192+2352 I*omega) + 1152 I*omega + 192;

W3v = 19*rv^8*omega^4 + 50 I*rv^7*omega^3 - rv^6*(86+143 I*omega)*omega^2 -
  rv^5*(339 I*omega+91)*I*omega + rv^4*(-339*omega^2+538 I*omega+42) -
  rv^3*(306+945 I*omega) + rv^2*(810+447 I*omega) - 912*rv + 360;

prefactor = 5/(48 Sqrt[7 Pi]);
F1AppD = prefactor * rv^2 * W1v;
F2AppD = prefactor * rv^2 * Del * W2v;
F3AppD = prefactor * Del^2 * W3v;

Print["F1_AppD (coeff of R^2) = ", F1AppD];
Print["F2_AppD (coeff of RR') = ", F2AppD];
Print["F3_AppD (coeff of R'^2) = ", F3AppD];

(* Step 2: D†₂ chain decomposition into R, R' *)
Print["\n--- Step 2: D†₂ chain as linear combination of R, R' ---"];

(* P(r) = iK/Δ + 4(r-M)/Δ *)
KK = rv^2 * omega;
P = I KK/Del + 4 (rv - 1)/Del;
Print["P = iK/Del + 4(r-M)/Del = ", P];

(* From Teukolsky ODE: R'' = alphaODE R' + betaODE R *)
VV = (KK^2 - 2 I * 2 * (rv - 1) * KK)/Del + 4 I * 2 * omega * rv + lambda;
alphaODE = -(2+1)*(2 rv - 2)/Del;
betaODE = -VV/Del;
Print["alphaODE = ", alphaODE];
Print["betaODE = ", betaODE];

(* d₀ = R: coeffs (1, 0) *)
(* d₁ = D†₂R = R' + P R: coeffs (P, 1) *)
(* d₂ = D†₂²R = D†₂(R' + PR) = (R' + PR)' + P(R' + PR) *)
(*     = R'' + P'R + PR' + PR' + P²R *)
(*     = (alphaODE R' + betaODE R) + P'R + 2PR' + P²R *)
(*     = (betaODE + P' + P²)R + (alphaODE + 2P)R' *)

(* Need P'(r) *)
dP = (I*(2 rv)*omega*(rv^2-2 rv) - I*rv^2*omega*(2 rv-2))/Del^2 +
     (4*Del - 4*(rv-1)*(2 rv-2))/Del^2;
Print["P' = dP = ", dP];

(* Build coefficient table: d_n = cR[n] R + cRp[n] R' *)
maxN = 6;
cR = Table[0. + 0. I, maxN + 1];
cRp = Table[0. + 0. I, maxN + 1];
cR[[1]] = 1; cRp[[1]] = 0;  (* d0 = R *)
cR[[2]] = P; cRp[[2]] = 1;   (* d1 = PR + R' *)

(* d2 = (betaODE + dP + P²) R + (alphaODE + 2P) R' *)
cR[[3]] = betaODE + dP + P^2;
cRp[[3]] = alphaODE + 2 P;

(* For higher n, use the recurrence:
   d_{n+1} = D†₂ d_n = d(d_n)/dr + P d_n
   d(d_n)/dr = cR_n' R + cR_n R' + cRp_n' R' + cRp_n R''
             = cR_n' R + (cR_n + cRp_n') R' + cRp_n (alphaODE R' + betaODE R)
             = (cR_n' + cRp_n betaODE) R + (cR_n + cRp_n' + cRp_n alphaODE) R'
   So: d_{n+1} = (cR_n' + cRp_n betaODE + P cR_n) R + (cR_n + cRp_n' + cRp_n alphaODE + P cRp_n) R'
   
   But computing cR_n' requires knowing the r-derivative of these coefficients.
   Since we're evaluating at a fixed r, use finite differences on P, alphaODE, betaODE. *)

(* Use finite differences for all coefficient derivatives *)
Module[{h = 0.001},
  Do[
    Module[{cR0, cRp0, cRp, cRm, cRpP, cRpM, dcR, dcRp,
            rm = rv - h, rp = rv + h,
            DelP, DelM, KKP, KKM, PP, PM, VVP, VVM, aP, aM, bP, bM},
      
      DelP = rp^2 - 2 rp; DelM = rm^2 - 2 rm;
      KKP = rp^2 omega; KKM = rm^2 omega;
      PP = I KKP/DelP + 4(rp-1)/DelP;
      PM = I KKM/DelM + 4(rm-1)/DelM;
      VVP = (KKP^2 - 4 I(rp-1)KKP)/DelP + 8 I omega rp + lambda;
      VVM = (KKM^2 - 4 I(rm-1)KKM)/DelM + 8 I omega rm + lambda;
      aP = -3(2 rp-2)/DelP; aM = -3(2 rm-2)/DelM;
      bP = -VVP/DelP; bM = -VVM/DelM;
      
      dcR = (cR[[n]] /. rv -> rp) - (cR[[n]] /. rv -> rm);
      (* This symbolic approach won't work. Use numerical differentiation of the recurrence. *)
    ],
    {n, 3, maxN}
  ];
];

(* Better approach: evaluate StableDdagArray with basis solutions *)
Print["\n--- Step 2b: Numerical coefficient extraction ---"];
(* Use two independent solutions of the ODE to extract cR, cRp *)
(* Solution 1: actual R(r), R'(r) *)
Rsol = getRadialSolution[2, omega, 2, 0., lambda];
R1 = N[Rsol[SetPrecision[rv, 30]]];
R1p = N[Rsol'[SetPrecision[rv, 30]]];

(* Get d_n values for the actual solution *)
dArr1 = StableDdagArray[6, 2, omega, 2, 0., lambda, rv];

Print["Solution at r=5: R = ", R1, ", R' = ", R1p];
Print["d_n for this solution:"];
Do[Print["  d", n, " = ", dArr1[[n+1]]], {n, 0, 6}];

(* Now extract coefficients: d_n = cR_n R + cRp_n R' *)
(* We need a second independent solution or a different approach *)
(* Alternative: compute d_n for r+epsilon and use the derivative information *)

(* Actually, simplest: directly compute the A coefficients from d_n *)
(* and compare the TOTAL Q (not individual coefficients) *)

(* Step 3: Direct A-coefficient evaluation *)
Print["\n--- Step 3: Direct A-coefficient values ---"];
g = rv; gb = rv;
Module[{RR = dArr1[[1]], d1 = dArr1[[2]], d2 = dArr1[[3]], d3 = dArr1[[4]],
        d4 = dArr1[[5]], d5 = dArr1[[6]], d6 = dArr1[[7]]},
  
  A1v = -45 RR^2 g/(2 gb^7) + 3(15 g-gb) RR d1/gb^6 + 3(gb-15 g) d1^2/(2 gb^5)
    + (3 gb-42 g) RR d2/(2 gb^5) + 6 RR g d3/gb^4 + 3(7 g-gb) d1 d2/gb^4
    + 3(2 gb-13 g) d2^2/(8 gb^3) + (gb-12 g) d1 d3/(2 gb^3)
    - (7 g+4 rv) RR d4/(8 gb^3) + (11 g-gb) d2 d3/(4 gb^2)
    + (4 g+rv) d1 d4/(4 gb^2) + rv RR d5/(4 gb^2)
    - 3 g d3^2/(8 gb) - g d2 d4/(2 gb) - g d1 d5/(8 gb);
  
  A2v = -3 RR d1/gb^5 + 3 rv RR d2/gb^5 + 3 d1^2/gb^4 + 3 rv d2^2/(2 gb^3)
    - 3(2 rv+gb) d1 d2/(2 gb^4) - 3 RR g d3/(2 gb^4) + (rv+g) d1 d3/gb^3
    + (3 g-gb) RR d4/(4 gb^3) - (2 rv+3 g) d2 d3/(4 gb^2)
    + (gb-6 g) d1 d4/(8 gb^2) + (gb-2 g) RR d5/(8 gb^2)
    + g d3^2/(4 gb) + 7 g d2 d4/(16 gb) + g d1 d5/(4 gb) + RR g d6/(16 gb);
  
  Print["A1 = ", A1v, ", |A1| = ", Abs[A1v]];
  Print["A2 = ", A2v, ", |A2| = ", Abs[A2v]];
  
  (* Now express A1, A2 in terms of R and R' *)
  (* d_n = c_n R + e_n R' *)
  (* From d0=R, d1=R'+PR, where P = iK/Del + 4(r-1)/Del *)
  (* We already know P at r=5 *)
  Print["\nP at r=5: ", P];
  Print["d1 - (R'+ P R) = ", d1 - (R1p + P R1), " (should be ~0)"];
];

(* Step 4: Verify d1 = R' + PR *)
Print["\n--- Step 4: Verify D†₂ formula ---"];
d1expected = R1p + P * R1;
Print["d1 from StableDdagArray: ", dArr1[[2]]];
Print["d1 from R' + PR: ", d1expected];
Print["Relative error: ", Abs[dArr1[[2]] - d1expected]/Abs[dArr1[[2]]]];

(* Step 5: Compare total Q values at r=5 *)
Print["\n--- Step 5: Total Q comparison ---"];
(* Q_AppD was computed above *)
QappD = F1AppD * R1^2 + F2AppD * R1 * R1p + F3AppD * R1p^2;
Print["Q_AppD = ", QappD];

(* Q from A-path: need angular coupling C1, C2 *)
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

QfromA = -(Del^6/16) * (A1v * C1 + A2v * C2);
Print["Q_fromA = -(Del^6/16)(A1*C1+A2*C2) = ", QfromA];
Print["|Q_AppD| = ", Abs[QappD]];
Print["|Q_fromA| = ", Abs[QfromA]];
Print["Ratio Q_AppD / Q_fromA = ", QappD / QfromA];

(* Step 6: What does Eq 757 predict for the coefficients? *)
Print["\n--- Step 6: Paper Eq. 757 angular factors ---"];
(* (l+2)(l-1) = 4, sqrt[(l+2)(l+1)l(l-1)] = sqrt[24] = 2*sqrt(6) *)
Print["(l+2)(l-1) = ", 4];
Print["sqrt[(l+2)(l+1)l(l-1)] = ", Sqrt[24.]];

(* In Eq. 757, the source = 4 _{-1}Y²_{22} A1 + 2sqrt(6) _{-2}Y_{22} _{0}Y_{22} A2 *)
(* The projection integral from Eq. 780-793: *)
(* ∫ _{-1}Y² _{-2}Ybar_{44} dΩ = (-1)^{4+2} sqrt(5*5*9/(4pi)) (2 2 4;2 2 -4)(2 2 4;1 1 -2) *)

(* Using Mathematica ThreeJSymbol *)
tj1 = ThreeJSymbol[{2, 2}, {2, 2}, {4, -4}];
tj2 = ThreeJSymbol[{2, 1}, {2, 1}, {4, -2}];
Print["(2 2 4; 2 2 -4) = ", tj1, " = ", N[tj1]];
Print["(2 2 4; 1 1 -2) = ", tj2, " = ", N[tj2]];

analytical1 = (-1)^(4+2) Sqrt[5*5*9/(4 Pi)] * tj1 * tj2;
Print["∫ _{-1}Y²_{22} _{-2}Ybar_{44} dΩ = ", analytical1, " = ", N[analytical1]];

(* For the _{-2}Y _{0}Y term: *)
tj3 = ThreeJSymbol[{2, 2}, {2, 2}, {4, -4}];
tj4 = ThreeJSymbol[{2, 2}, {2, 0}, {4, -2}];
Print["(2 2 4; 2 2 -4) = ", tj3, " = ", N[tj3]];
Print["(2 2 4; 2 0 -2) = ", tj4, " = ", N[tj4]];

analytical2 = (-1)^(4+2) Sqrt[5*5*9/(4 Pi)] * tj3 * tj4;
Print["∫ _{-2}Y_{22} _{0}Y_{22} _{-2}Ybar_{44} dΩ = ", analytical2, " = ", N[analytical2]];

(* From Eq 757 + projection: *)
(* Q = -(Del^6/16) [4 analytical1 A1 + 2sqrt(6) analytical2 A2] *)
QfromPaper = -(Del^6/16) * (4 * N[analytical1] * A1v + 2*Sqrt[6.] * N[analytical2] * A2v);
Print["\nQ from Paper Eq. 757 = -(Del^6/16)[4*I1*A1 + 2sqrt6*I2*A2] = ", QfromPaper];
Print["|Q_paper| = ", Abs[QfromPaper]];
Print["Ratio Q_paper / Q_AppD = ", QfromPaper / QappD];

(* Also compare numerical integrals to analytical ones *)
Print["\n--- Step 7: Numerical vs Analytical angular integrals ---"];
J1num = NIntegrate[
  SWSHSpheroidalS[-1, 2, 2, 0., th]^2 * SWSHSpheroidalS[-2, 4, 4, 0., th] * Sin[th],
  {th, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 30
];
Print["Num: ∫ S_{-1,22}² S_{-2,44} sinθ dθ = ", J1num];
Print["Anal/2π: ", N[analytical1]/(2 Pi)];
Print["Ratio num/(anal/2π) = ", J1num / (N[analytical1]/(2 Pi))];

J2num = NIntegrate[
  SWSHSpheroidalS[-2, 2, 2, 0., th] * SWSHSpheroidalS[0, 2, 2, 0., th] *
  SWSHSpheroidalS[-2, 4, 4, 0., th] * Sin[th],
  {th, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 30
];
Print["Num: ∫ S_{-2,22} S_{0,22} S_{-2,44} sinθ dθ = ", J2num];
Print["Anal/2π: ", N[analytical2]/(2 Pi)];
Print["Ratio num/(anal/2π) = ", J2num / (N[analytical2]/(2 Pi))];
