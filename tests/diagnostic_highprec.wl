(* High-precision verification of Q(r) coefficient decomposition *)

Print["=== High-Precision Q(r) Verification ==="];

wp = 50;

Delta[r_] := r^2 - 2 r;
Kfn[r_, w_] := r^2 w;
Pot[r_, w_, lam_] := (Kfn[r,w]^2 - 4 I (r-1) Kfn[r,w])/Delta[r] + 8 I w r + lam;
P2[r_, w_] := I Kfn[r,w]/Delta[r] + 4(r-1)/Delta[r];

alphaFn[r_, w_] := -3 (2 r - 2)/Delta[r];
betaFn[r_, w_, lam_] := -Pot[r, w, lam]/Delta[r];

(* Build symbolic coefficients *)
cR[0] = 1; cRp[0] = 0;
cR[1] = P2[r, w]; cRp[1] = 1;

Do[
  cR[n] = Simplify[D[cR[n-1], r] + cRp[n-1] betaFn[r, w, lam] + P2[r, w] cR[n-1]];
  cRp[n] = Simplify[cR[n-1] + D[cRp[n-1], r] + cRp[n-1] alphaFn[r, w] + P2[r, w] cRp[n-1]];
, {n, 2, 6}];

(* Build A1, A2 symbolically *)
Module[{dR, dRp, dn, g = r, gb = r, A1full, A2full, d6},
  dn[0] = dR;
  Do[dn[j] = cR[j] dR + cRp[j] dRp, {j, 1, 5}];
  d6 = cR[6] dR + cRp[6] dRp;
  
  A1full = Expand[
    -45 dn[0]^2 g/(2 gb^7) + 3(15 g-gb) dn[0] dn[1]/gb^6
    + 3(gb-15 g) dn[1]^2/(2 gb^5) + (3 gb-42 g) dn[0] dn[2]/(2 gb^5)
    + 6 dn[0] g dn[3]/gb^4 + 3(7 g-gb) dn[1] dn[2]/gb^4
    + 3(2 gb-13 g) dn[2]^2/(8 gb^3) + (gb-12 g) dn[1] dn[3]/(2 gb^3)
    - (7 g+4 r) dn[0] dn[4]/(8 gb^3) + (11 g-gb) dn[2] dn[3]/(4 gb^2)
    + (4 g+r) dn[1] dn[4]/(4 gb^2) + r dn[0] dn[5]/(4 gb^2)
    - 3 g dn[3]^2/(8 gb) - g dn[2] dn[4]/(2 gb) - g dn[1] dn[5]/(8 gb)];
  
  A2full = Expand[
    -3 dn[0] dn[1]/gb^5 + 3 r dn[0] dn[2]/gb^5 + 3 dn[1]^2/gb^4
    + 3 r dn[2]^2/(2 gb^3) - 3(2 r+gb) dn[1] dn[2]/(2 gb^4)
    - 3 dn[0] g dn[3]/(2 gb^4) + (r+g) dn[1] dn[3]/gb^3
    + (3 g-gb) dn[0] dn[4]/(4 gb^3) - (2 r+3 g) dn[2] dn[3]/(4 gb^2)
    + (gb-6 g) dn[1] dn[4]/(8 gb^2) + (gb-2 g) dn[0] dn[5]/(8 gb^2)
    + g dn[3]^2/(4 gb) + 7 g dn[2] dn[4]/(16 gb)
    + g dn[1] dn[5]/(4 gb) + dn[0] g d6/(16 gb)];
  
  a1RR = Coefficient[A1full, dR^2];
  a1RRp = Coefficient[A1full, dR dRp];
  a1RpRp = Coefficient[A1full, dRp^2];
  a2RR = Coefficient[A2full, dR^2];
  a2RRp = Coefficient[A2full, dR dRp];
  a2RpRp = Coefficient[A2full, dRp^2];
  
  Print["Evaluating with ", wp, "-digit precision..."];
  Module[{wv = SetPrecision[37367168441804166/100000000000000000 - 8896231568893422/100000000000000000 I, wp],
          lv = 0, rv = 5},
    
    a1RR5 = a1RR /. {w -> wv, lam -> lv, r -> rv};
    a1RRp5 = a1RRp /. {w -> wv, lam -> lv, r -> rv};
    a1RpRp5 = a1RpRp /. {w -> wv, lam -> lv, r -> rv};
    a2RR5 = a2RR /. {w -> wv, lam -> lv, r -> rv};
    a2RRp5 = a2RRp /. {w -> wv, lam -> lv, r -> rv};
    a2RpRp5 = a2RpRp /. {w -> wv, lam -> lv, r -> rv};
    
    I1 = SetPrecision[5/(3 Sqrt[7 Pi]), wp];
    I2 = SetPrecision[5/(2 Sqrt[42 Pi]), wp];
    del6 = SetPrecision[15^6, wp];
    
    F1A = -(del6/16) (4 I1 a1RR5 + 2 Sqrt[SetPrecision[6, wp]] I2 a2RR5);
    F2A = -(del6/16) (4 I1 a1RRp5 + 2 Sqrt[SetPrecision[6, wp]] I2 a2RRp5);
    F3A = -(del6/16) (4 I1 a1RpRp5 + 2 Sqrt[SetPrecision[6, wp]] I2 a2RpRp5);
    
    (* Appendix D *)
    Module[{pref, W1, W2, W3, Del = 15},
      pref = SetPrecision[5/(48 Sqrt[7 Pi]), wp];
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
      
      F1D = pref rv^2 W1;
      F2D = pref rv^2 Del W2;
      F3D = pref Del^2 W3;
      
      Print["\n=== HIGH-PRECISION COEFFICIENT RATIOS ==="];
      Print["F1_A / F1_AppD = ", N[F1A / F1D, 30]];
      Print["F2_A / F2_AppD = ", N[F2A / F2D, 30]];
      Print["F3_A / F3_AppD = ", N[F3A / F3D, 30]];
      
      Print["\n|F1_A / F1_AppD - 1| = ", N[Abs[F1A/F1D - 1], 20]];
      Print["|F2_A / F2_AppD - 1| = ", N[Abs[F2A/F2D - 1], 20]];
      Print["|F3_A / F3_AppD - 1| = ", N[Abs[F3A/F3D - 1], 20]];
    ];
  ];
];
