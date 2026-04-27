(* DEFINITIVE TEST: Symbolic F1_A - F1_D = 0? *)
(* Compute both sides as rational functions of r,w and take the difference *)

Print["=== Symbolic Polynomial Comparison ==="];
Print["Computing cR/cRp recurrence WITHOUT Simplify..."];

Delta[r_] := r^2 - 2 r;
Kfn[r_, w_] := r^2 w;
Pot[r_, w_, lam_] := (Kfn[r,w]^2 - 4 I (r-1) Kfn[r,w])/Delta[r] + 8 I w r + lam;
P2[r_, w_] := I Kfn[r,w]/Delta[r] + 4(r-1)/Delta[r];
alphaFn[r_, w_] := -3 (2 r - 2)/Delta[r];
betaFn[r_, w_, lam_] := -Pot[r, w, lam]/Delta[r];

(* Build cR, cRp WITHOUT Simplify - use Together instead *)
cR[0] = 1; cRp[0] = 0;
cR[1] = P2[r, w]; cRp[1] = 1;

Do[
  Print["Computing cR/cRp for n=", n, "..."];
  cR[n] = Together[D[cR[n-1], r] + cRp[n-1] betaFn[r, w, lam] + P2[r, w] cR[n-1]];
  cRp[n] = Together[cR[n-1] + D[cRp[n-1], r] + cRp[n-1] alphaFn[r, w] + P2[r, w] cRp[n-1]];
, {n, 2, 6}];

Print["Building A1 and A2 symbolically..."];

Module[{dR, dRp, dn, g, gb, A1full, A2full, d6t,
        a1RR, a1RRp, a1RpRp, a2RR, a2RRp, a2RpRp},
  dn[0] = dR;
  Do[dn[j] = cR[j] dR + cRp[j] dRp, {j, 1, 5}];
  d6t = cR[6] dR + cRp[6] dRp;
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
    + g dn[1] dn[5]/(4 gb) + dn[0] g d6t/(16 gb)];
  
  Print["Extracting R^2, RR', R'^2 coefficients..."];
  a1RR = Coefficient[A1full, dR^2];
  a1RRp = Coefficient[A1full, dR dRp];
  a1RpRp = Coefficient[A1full, dRp^2];
  a2RR = Coefficient[A2full, dR^2];
  a2RRp = Coefficient[A2full, dR dRp];
  a2RpRp = Coefficient[A2full, dRp^2];
  
  (* Build F_A coefficients *)
  I1 = 5/(3 Sqrt[7 Pi]);
  I2 = 5/(2 Sqrt[42 Pi]);
  pref = 5/(48 Sqrt[7 Pi]);
  
  F1A = Together[-(Delta[r]^6/16) (4 I1 a1RR + 2 Sqrt[6] I2 a2RR)];
  F3A = Together[-(Delta[r]^6/16) (4 I1 a1RpRp + 2 Sqrt[6] I2 a2RpRp)];
  
  (* Build F_D coefficients from Appendix D *)
  (* Only test F3 first (R'^2 coefficient) - simplest since F3 = pref * Delta^2 * W3 *)
  W3 = 19*r^8*w^4 + 50 I*r^7*w^3 - r^6*(86+143 I*w)*w^2 -
    r^5*(339 I*w+91)*I*w + r^4*(-339*w^2+538 I*w+42) -
    r^3*(306+945 I*w) + r^2*(810+447 I*w) - 912*r + 360;
  F3D = pref * Delta[r]^2 * W3;
  
  Print["\nComputing difference F3A - F3D..."];
  diff3 = Together[F3A - F3D];
  
  (* For lam=0 (Schwarzschild l=2) *)
  diff3eval = diff3 /. lam -> 0;
  diff3eval = Together[diff3eval];
  
  Print["F3A - F3D (lam=0) simplified = "];
  Print[diff3eval];
  
  (* Check if it's zero *)
  If[diff3eval === 0,
    Print["\n*** F3A = F3D EXACTLY! ***"],
    (* Try numerical evaluation at specific w *)
    Print["\nNumerical check at w = 1/3 - I/10, r = 5:"];
    numval = diff3eval /. {w -> 1/3 - I/10, r -> 5};
    Print["  F3A - F3D = ", N[numval, 20]];
    
    f3aval = F3A /. {lam -> 0, w -> 1/3 - I/10, r -> 5};
    f3dval = F3D /. {w -> 1/3 - I/10, r -> 5};
    Print["  F3A = ", N[f3aval, 20]];
    Print["  F3D = ", N[f3dval, 20]];
    Print["  Ratio = ", N[f3aval/f3dval, 20]];
  ];
];
