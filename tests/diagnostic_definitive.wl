(* DEFINITIVE TEST: Check F1A-F1D, F2A-F2D, F3A-F3D all at once *)
(* AND verify whether the total Q difference vanishes on the ODE solution *)

Print["=== Definitive Multi-Coefficient Comparison ==="];

Delta[r_] := r^2 - 2 r;
Kfn[r_, w_] := r^2 w;
Pot[r_, w_, lam_] := (Kfn[r,w]^2 - 4 I (r-1) Kfn[r,w])/Delta[r] + 8 I w r + lam;
P2[r_, w_] := I Kfn[r,w]/Delta[r] + 4(r-1)/Delta[r];
alphaFn[r_, w_] := -3 (2 r - 2)/Delta[r];
betaFn[r_, w_, lam_] := -Pot[r, w, lam]/Delta[r];

cR[0] = 1; cRp[0] = 0;
cR[1] = P2[r, w]; cRp[1] = 1;

Do[
  cR[n] = Together[D[cR[n-1], r] + cRp[n-1] betaFn[r, w, lam] + P2[r, w] cR[n-1]];
  cRp[n] = Together[cR[n-1] + D[cRp[n-1], r] + cRp[n-1] alphaFn[r, w] + P2[r, w] cRp[n-1]];
, {n, 2, 6}];

Print["cR/cRp computed."];

Module[{dR, dRp, dn, d6t, g, gb, A1full, A2full,
        a1RR, a1RRp, a1RpRp, a2RR, a2RRp, a2RpRp,
        I1, I2, pref,
        F1A, F2A, F3A, F1D, F2D, F3D,
        W1, W2, W3, diff1, diff2, diff3},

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

  a1RR = Coefficient[A1full, dR^2];
  a1RRp = Coefficient[A1full, dR dRp];
  a1RpRp = Coefficient[A1full, dRp^2];
  a2RR = Coefficient[A2full, dR^2];
  a2RRp = Coefficient[A2full, dR dRp];
  a2RpRp = Coefficient[A2full, dRp^2];

  I1 = 5/(3 Sqrt[7 Pi]);
  I2 = 5/(2 Sqrt[42 Pi]);
  pref = 5/(48 Sqrt[7 Pi]);

  F1A = Together[-(Delta[r]^6/16) (4 I1 a1RR + 2 Sqrt[6] I2 a2RR)];
  F2A = Together[-(Delta[r]^6/16) (4 I1 a1RRp + 2 Sqrt[6] I2 a2RRp)];
  F3A = Together[-(Delta[r]^6/16) (4 I1 a1RpRp + 2 Sqrt[6] I2 a2RpRp)];

  (* Appendix D W-polynomials from Eq. 1427-1443 *)
  W1 = -13 r^10 w^6 - 34 I r^9 w^5 + r^8 (35 + 269 I w) w^4 +
    r^7 (131 I w + 99) I w^3 + r^6 (865 w^2 - 949 I w + 44) w^2 +
    r^5 (1249 w^2 + 530 I w - 35) I w +
    r^4 (-53 w^2 - 196 I w + 557) I w +
    r^3 (2144 w^2 - 1540 I w + 120) +
    r^2 (-1380 w^2 + 930 I w - 564) +
    r (816 + 408 I w) - 168 I w - 336;

  W2 = 32 I r^8 w^5 - 78 r^7 w^4 - r^6 (424 I w + 130) I w^3 +
    r^5 (154 + 582 I w) w^2 +
    r^4 (-968 w^2 + 1227 I w + 42) I w -
    r^3 (2320 I w + 300) I w +
    r^2 (-936 w^2 + 1291 I w + 48) -
    r (192 + 2352 I w) + 1152 I w + 192;

  W3 = 19 r^8 w^4 + 50 I r^7 w^3 - r^6 (86 + 143 I w) w^2 -
    r^5 (339 I w + 91) I w + r^4 (-339 w^2 + 538 I w + 42) -
    r^3 (306 + 945 I w) + r^2 (810 + 447 I w) - 912 r + 360;

  F1D = pref r^2 W1;
  F2D = pref r^2 Delta[r] W2;
  F3D = pref Delta[r]^2 W3;

  Print["Computing differences at lam=0..."];
  diff1 = Together[(F1A - F1D) /. lam -> 0];
  diff2 = Together[(F2A - F2D) /. lam -> 0];
  diff3 = Together[(F3A - F3D) /. lam -> 0];

  Print["\nF1A - F1D (lam=0):"];
  Print[diff1];
  Print["\nF2A - F2D (lam=0):"];
  Print[diff2];
  Print["\nF3A - F3D (lam=0):"];
  Print[diff3];

  (* Numerical evaluation at specific w, r *)
  Module[{wv = 1/3 - I/10, rv = 5, d1n, d2n, d3n, Qtot},
    d1n = diff1 /. {w -> wv, r -> rv};
    d2n = diff2 /. {w -> wv, r -> rv};
    d3n = diff3 /. {w -> wv, r -> rv};
    Print["\nNumerical at w=1/3-I/10, r=5:"];
    Print["  F1 diff = ", N[d1n, 15]];
    Print["  F2 diff = ", N[d2n, 15]];
    Print["  F3 diff = ", N[d3n, 15]];

    (* Check if total Q difference is zero for R satisfying ODE *)
    (* R''/R = alpha*R'/R + beta *)
    Module[{f, beta, alpha, QtotDiff},
      beta = (betaFn[rv, wv, 0]);
      alpha = (alphaFn[rv, wv]);
      f = (alpha + Sqrt[alpha^2 + 4 beta])/2;
      Print["\n  alpha = ", N[alpha, 15]];
      Print["  beta = ", N[beta, 15]];
      Print["  Using R'/R = f, Q_diff = d1 + d2*f + d3*f^2"];
      QtotDiff = d1n + d2n f + d3n f^2;
      Print["  Q_diff(f) = ", N[QtotDiff, 15]];
    ];
  ];

  (* Also check: does the ODE relation give dF3 in terms of dF1, dF2? *)
  (* If Q_diff = 0 on-shell: dF1 + dF2 (R'/R) + dF3 (R'/R)^2 = 0 *)
  (* This means dF1*dF3 - (dF2/2)^2 = 0 as a discriminant condition *)
  Print["\nChecking discriminant of Q_diff quadratic:"];
  Module[{discr},
    discr = Together[diff2^2 - 4 diff1 diff3 /. lam -> 0];
    Print["  disc = diff2^2 - 4*diff1*diff3 = 0? "];
    If[discr === 0,
      Print["  YES - discriminant is zero"],
      Print["  Evaluating numerically..."];
      Module[{dnum = discr /. {w -> 1/3 - I/10, r -> 5}},
        Print["  disc(w=1/3-I/10, r=5) = ", N[dnum, 15]];
      ];
    ];
  ];
];
