(* Check coefficient ratios at multiple r values *)
(* Tests whether discrepancy is r-dependent or a constant factor *)

Print["=== Multi-r Coefficient Ratio Test ==="];

wp = 30;

Delta[r_] := r^2 - 2 r;
Kfn[r_, w_] := r^2 w;
Pot[r_, w_, lam_] := (Kfn[r,w]^2 - 4 I (r-1) Kfn[r,w])/Delta[r] + 8 I w r + lam;
P2[r_, w_] := I Kfn[r,w]/Delta[r] + 4(r-1)/Delta[r];
alphaFn[r_, w_] := -3 (2 r - 2)/Delta[r];
betaFn[r_, w_, lam_] := -Pot[r, w, lam]/Delta[r];

cR[0] = 1; cRp[0] = 0;
cR[1] = P2[r, w]; cRp[1] = 1;

Do[
  cR[n] = D[cR[n-1], r] + cRp[n-1] betaFn[r, w, lam] + P2[r, w] cR[n-1];
  cRp[n] = cR[n-1] + D[cRp[n-1], r] + cRp[n-1] alphaFn[r, w] + P2[r, w] cRp[n-1];
, {n, 2, 6}];

(* Build A1 and A2 in terms of dR, dRp *)
Module[{dR, dRp, dn, gb, g, A1full, A2full, d6},
  dn[0] = dR; 
  Do[dn[j] = cR[j] dR + cRp[j] dRp, {j, 1, 5}];
  d6 = cR[6] dR + cRp[6] dRp;
  g = r; gb = r;
  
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
  
  a1RR[rv_, wv_, lv_] := (Coefficient[A1full, dR^2] /. {w -> wv, lam -> lv, r -> rv});
  a1RRp[rv_, wv_, lv_] := (Coefficient[A1full, dR dRp] /. {w -> wv, lam -> lv, r -> rv});
  a1RpRp[rv_, wv_, lv_] := (Coefficient[A1full, dRp^2] /. {w -> wv, lam -> lv, r -> rv});
  a2RR[rv_, wv_, lv_] := (Coefficient[A2full, dR^2] /. {w -> wv, lam -> lv, r -> rv});
  a2RRp[rv_, wv_, lv_] := (Coefficient[A2full, dR dRp] /. {w -> wv, lam -> lv, r -> rv});
  a2RpRp[rv_, wv_, lv_] := (Coefficient[A2full, dRp^2] /. {w -> wv, lam -> lv, r -> rv});
  
  (* Evaluate at several r values *)
  wv = SetPrecision[37367168441804166/100000000000000000 - 8896231568893422/100000000000000000 I, wp];
  lv = 0;
  I1 = SetPrecision[5/(3 Sqrt[7 Pi]), wp];
  I2 = SetPrecision[5/(2 Sqrt[42 Pi]), wp];
  pref = SetPrecision[5/(48 Sqrt[7 Pi]), wp];
  
  Print["\nr    | F3_A/F3_AppD           | F2_A/F2_AppD           | F1_A/F1_AppD"];
  Print["-----+------------------------+------------------------+------------------------"];
  
  Do[
    rv0 = SetPrecision[rval, wp];
    del = rv0^2 - 2 rv0;
    del6 = del^6;
    
    F1A = -(del6/16) (4 I1 a1RR[rv0, wv, lv] + 2 Sqrt[SetPrecision[6, wp]] I2 a2RR[rv0, wv, lv]);
    F2A = -(del6/16) (4 I1 a1RRp[rv0, wv, lv] + 2 Sqrt[SetPrecision[6, wp]] I2 a2RRp[rv0, wv, lv]);
    F3A = -(del6/16) (4 I1 a1RpRp[rv0, wv, lv] + 2 Sqrt[SetPrecision[6, wp]] I2 a2RpRp[rv0, wv, lv]);
    
    W1 = -13*rv0^10*wv^6 - 34 I*rv0^9*wv^5 + rv0^8*(35+269 I*wv)*wv^4 +
      rv0^7*(131 I*wv+99)*I*wv^3 + rv0^6*(865*wv^2-949 I*wv+44)*wv^2 +
      rv0^5*(1249*wv^2+530 I*wv-35)*I*wv +
      rv0^4*(-53*wv^2-196 I*wv+557)*I*wv + rv0^3*(2144*wv^2-1540 I*wv+120) +
      rv0^2*(-1380*wv^2+930 I*wv-564) + rv0*(816+408 I*wv) - 168 I*wv - 336;
    W2 = 32 I*rv0^8*wv^5 - 78*rv0^7*wv^4 - rv0^6*(424 I*wv+130)*I*wv^3 +
      rv0^5*(154+582 I*wv)*wv^2 + rv0^4*(-968*wv^2+1227 I*wv+42)*I*wv -
      rv0^3*(2320 I*wv+300)*I*wv + rv0^2*(-936*wv^2+1291 I*wv+48) -
      rv0*(192+2352 I*wv) + 1152 I*wv + 192;
    W3 = 19*rv0^8*wv^4 + 50 I*rv0^7*wv^3 - rv0^6*(86+143 I*wv)*wv^2 -
      rv0^5*(339 I*wv+91)*I*wv + rv0^4*(-339*wv^2+538 I*wv+42) -
      rv0^3*(306+945 I*wv) + rv0^2*(810+447 I*wv) - 912*rv0 + 360;
    
    F1D = pref rv0^2 W1;
    F2D = pref rv0^2 del W2;
    F3D = pref del^2 W3;
    
    Print[rval, "  | ", N[F3A/F3D, 6], " | ", N[F2A/F2D, 6], " | ", N[F1A/F1D, 6]];
  , {rval, {3, 4, 5, 7, 10, 15, 20, 50}}];
];
