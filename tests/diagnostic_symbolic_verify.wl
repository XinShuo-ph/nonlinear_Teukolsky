(* Symbolic verification: convert A1/A2 from D†-form to {R,R'}-form *)
(* Compare with Appendix D W-polynomials *)

Print["=== Symbolic Verification of Q(r) ==="];

(* Work purely symbolically to avoid numerical issues *)
(* Schwarzschild: a=0, M=1, Gamma=Gammabar=r *)

(* D†₂ R = R' + P R where P = i*omega*r²/Delta + 4(r-1)/Delta *)
(* Delta = r²-2r, K = r²*omega *)

(* The ODE: Delta R'' + 3*Delta' R' + V R = 0 *)
(* V = (K² - 4i(r-1)K)/Delta + 8i*omega*r + lambda *)
(* R'' = -(3*Delta'/Delta) R' - (V/Delta) R = alpha R' + beta R *)

(* Build d_n = c_n R + e_n R' symbolically *)
(* Use explicit polynomial algebra *)

Delta[r_] := r^2 - 2 r;
Kfn[r_, w_] := r^2 w;
Pot[r_, w_, lam_] := (Kfn[r,w]^2 - 4 I (r-1) Kfn[r,w])/Delta[r] + 8 I w r + lam;
P2[r_, w_] := I Kfn[r,w]/Delta[r] + 4(r-1)/Delta[r];

alphaFn[r_, w_] := -3 (2 r - 2)/Delta[r];
betaFn[r_, w_, lam_] := -Pot[r, w, lam]/Delta[r];

Print["Testing with symbolic omega and lambda..."];
Print["alpha = ", Simplify[alphaFn[r, w]]];
Print["beta = ", Simplify[betaFn[r, w, lam]]];

(* Build coefficient arrays: d_n = cR_n * R + cRp_n * R' *)
(* Use recurrence: d_{n+1} = d_n' + P2 d_n *)
(* d_n' = cR_n' R + cR_n R' + cRp_n' R' + cRp_n R'' *)
(*       = (cR_n' + cRp_n beta) R + (cR_n + cRp_n' + cRp_n alpha) R' *)

(* Initialize *)
cR[0] = 1;
cRp[0] = 0;
cR[1] = P2[r, w];
cRp[1] = 1;

(* Recurrence *)
Do[
  cR[n] = Simplify[D[cR[n-1], r] + cRp[n-1] betaFn[r, w, lam] + P2[r, w] cR[n-1]];
  cRp[n] = Simplify[cR[n-1] + D[cRp[n-1], r] + cRp[n-1] alphaFn[r, w] + P2[r, w] cRp[n-1]];
  Print["d", n, ": cR degree = ", Exponent[Numerator[Together[cR[n]]], r], 
    ", cRp degree = ", Exponent[Numerator[Together[cRp[n]]], r]];
, {n, 2, 6}];

(* Build A1 symbolically using d_n = cR_n R + cRp_n R' *)
(* For Schwarzschild: g = gb = r *)
Print["\n--- Building A1 symbolically ---"];
Module[{RR, d1, d2, d3, d4, d5, g = r, gb = r, A1sym},
  RR = 1; (* placeholder - A1 is quadratic in (R, R') *)
  d1 = cR[1]; d2 = cR[2]; d3 = cR[3]; d4 = cR[4]; d5 = cR[5];
  
  (* A1 has terms like R^2 / r^k, R * d_n / r^k, d_i * d_j / r^k *)
  (* Each d_n = (cR_n R + cRp_n R') *)
  (* So A1 = sum of f_ij(r) (cR_i R + cRp_i R')(cR_j R + cRp_j R') *)
  
  (* Let's compute A1 with d_n as formal expressions *)
  (* Use symbols dR and dRp for R and R' *)
  Module[{dR, dRp, dn, A1full, coeff},
    dn[0] = dR;
    dn[1] = cR[1] dR + cRp[1] dRp;
    dn[2] = cR[2] dR + cRp[2] dRp;
    dn[3] = cR[3] dR + cRp[3] dRp;
    dn[4] = cR[4] dR + cRp[4] dRp;
    dn[5] = cR[5] dR + cRp[5] dRp;
    
    A1full = -45 dn[0]^2 g/(2 gb^7)
      + 3(15 g-gb) dn[0] dn[1]/gb^6
      + 3(gb-15 g) dn[1]^2/(2 gb^5)
      + (3 gb-42 g) dn[0] dn[2]/(2 gb^5)
      + 6 dn[0] g dn[3]/gb^4
      + 3(7 g-gb) dn[1] dn[2]/gb^4
      + 3(2 gb-13 g) dn[2]^2/(8 gb^3)
      + (gb-12 g) dn[1] dn[3]/(2 gb^3)
      - (7 g+4 r) dn[0] dn[4]/(8 gb^3)
      + (11 g-gb) dn[2] dn[3]/(4 gb^2)
      + (4 g+r) dn[1] dn[4]/(4 gb^2)
      + r dn[0] dn[5]/(4 gb^2)
      - 3 g dn[3]^2/(8 gb)
      - g dn[2] dn[4]/(2 gb)
      - g dn[1] dn[5]/(8 gb);
    
    (* Extract R², RR', R'² coefficients *)
    A1full = Expand[A1full];
    a1RR = Coefficient[A1full, dR^2];
    a1RRp = Coefficient[A1full, dR dRp];
    a1RpRp = Coefficient[A1full, dRp^2];
    
    Print["A1 R² coeff (simplified): evaluating at r=5..."];
    Module[{wv = 0.37367168441804166 - 0.08896231568893422 I, lv = 0.},
      a1RR5 = a1RR /. {w -> wv, lam -> lv, r -> 5.};
      a1RRp5 = a1RRp /. {w -> wv, lam -> lv, r -> 5.};
      a1RpRp5 = a1RpRp /. {w -> wv, lam -> lv, r -> 5.};
      Print["A1_RR(5) = ", a1RR5];
      Print["A1_RRp(5) = ", a1RRp5];
      Print["A1_RpRp(5) = ", a1RpRp5];
    ];
    
    (* Do the same for A2 *)
    Module[{d6},
      d6 = cR[6] dR + cRp[6] dRp;
      
      A2full = -3 dn[0] dn[1]/gb^5
        + 3 r dn[0] dn[2]/gb^5
        + 3 dn[1]^2/gb^4
        + 3 r dn[2]^2/(2 gb^3)
        - 3(2 r+gb) dn[1] dn[2]/(2 gb^4)
        - 3 dn[0] g dn[3]/(2 gb^4)
        + (r+g) dn[1] dn[3]/gb^3
        + (3 g-gb) dn[0] dn[4]/(4 gb^3)
        - (2 r+3 g) dn[2] dn[3]/(4 gb^2)
        + (gb-6 g) dn[1] dn[4]/(8 gb^2)
        + (gb-2 g) dn[0] dn[5]/(8 gb^2)
        + g dn[3]^2/(4 gb)
        + 7 g dn[2] dn[4]/(16 gb)
        + g dn[1] dn[5]/(4 gb)
        + dn[0] g d6/(16 gb);
      
      A2full = Expand[A2full];
      a2RR = Coefficient[A2full, dR^2];
      a2RRp = Coefficient[A2full, dR dRp];
      a2RpRp = Coefficient[A2full, dRp^2];
      
      Module[{wv = 0.37367168441804166 - 0.08896231568893422 I, lv = 0.},
        a2RR5 = a2RR /. {w -> wv, lam -> lv, r -> 5.};
        a2RRp5 = a2RRp /. {w -> wv, lam -> lv, r -> 5.};
        a2RpRp5 = a2RpRp /. {w -> wv, lam -> lv, r -> 5.};
        Print["\nA2_RR(5) = ", a2RR5];
        Print["A2_RRp(5) = ", a2RRp5];
        Print["A2_RpRp(5) = ", a2RpRp5];
      ];
      
      (* Now compute Q from A-path *)
      Print["\n--- Q from A-path in R, R' form ---"];
      I1 = N[5/(3 Sqrt[7 Pi])];
      I2 = N[5/(2 Sqrt[42 Pi])];
      del6 = 15.^6;
      
      F1A = -(del6/16) * (4 I1 * a1RR5 + 2 Sqrt[6.] * I2 * a2RR5);
      F2A = -(del6/16) * (4 I1 * a1RRp5 + 2 Sqrt[6.] * I2 * a2RRp5);
      F3A = -(del6/16) * (4 I1 * a1RpRp5 + 2 Sqrt[6.] * I2 * a2RpRp5);
      
      Print["F1_A (R² coeff from A-path) = ", F1A];
      Print["F2_A (RR' coeff from A-path) = ", F2A];
      Print["F3_A (R'² coeff from A-path) = ", F3A];
      
      (* Compare with Appendix D *)
      Print["\n--- Appendix D coefficients ---"];
      Module[{rv = 5., Delv = 15., wv = 0.37367168441804166 - 0.08896231568893422 I,
              pref = 5/(48 Sqrt[7 Pi]), W1, W2, W3},
        W1 = -13*rv^10*wv^6 - 34 I*rv^9*wv^5 + rv^8*(35+269 I*wv)*wv^4 +
          rv^7*(131 I*wv+99)*I*wv^3 + rv^6*(865*wv^2-949 I*wv+44)*wv^2 +
          rv^5*(1249*wv^2+530 I*wv-35)*I*wv +
          rv^4*(-53*wv^2-196 I*wv+557)*I*wv + rv^3*(2144*wv^2-1540 I*wv+120) +
          rv^2*(-1380*wv^2+930 I*wv-564) + rv*(816+408 I*wv) - 168 I*wv - 336;
        W2 = 32 I*rv^8*wv^5 - 78*rv^7*wv^4 - rv^6*(424 I*wv+130)*I*wv^3 +
          rv^5*(154+582 I*wv)*wv^2 + rv^4*(-968*wv^2+1227 I*wv+42)*I*wv -
          rv^3*(2320 I*wv+300)*I*wv + rv^2*(-936*wv^2+1291 I*wv+48) -
          rv*(192+2352 I*wv) + 1152 I*wv + 192;
        W3 = 19*rv^8*wv^4 + 50 I*rv^7*wv^3 - rv^6*(86+143 I*wv)*wv^2 -
          rv^5*(339 I*wv+91)*I*wv + rv^4*(-339*wv^2+538 I*wv+42) -
          rv^3*(306+945 I*wv) + rv^2*(810+447 I*wv) - 912*rv + 360;
        
        F1D = pref * rv^2 * W1;
        F2D = pref * rv^2 * Delv * W2;
        F3D = pref * Delv^2 * W3;
        
        Print["F1_AppD = ", F1D];
        Print["F2_AppD = ", F2D];
        Print["F3_AppD = ", F3D];
        
        Print["\n=== COEFFICIENT RATIOS ==="];
        Print["F1_A / F1_AppD = ", F1A / F1D];
        Print["F2_A / F2_AppD = ", F2A / F2D];
        Print["F3_A / F3_AppD = ", F3A / F3D];
      ];
    ];
  ];
];
