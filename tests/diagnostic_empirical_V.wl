(* Determine empirically which potential V the BHPT Leaver series satisfies *)

$Path = Prepend[$Path, FileNameJoin[{DirectoryName[$InputFileName], "..", "packages"}]];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];

M = 1; s = 2; l = 2; m = 2; a = 0;
omega = LeaverQNM[s, l, m, a, 0]["omega"];
lambda = AngularEigenvalue[s, l, m, a omega];
nL = 200;
h = 10^-5;

Print["omega = ", omega];
Print["lambda = ", lambda, " (= l(l+1)-s(s+1) = ", l (l + 1) - s (s + 1), ")"];

(* Compute V_empirical at several radii and compare with candidates *)
Print["\n=== Empirical V(r) vs analytical candidates ==="];
Print["V_standard = (K^2-2is(r-M)K)/Delta + 4isωr + lambda"];
Print["V_alt = (K^2+2is(r-M)K)/Delta + 4isωr + lambda"];

Do[
  Module[{r0 = rv, R0, Rp, Rm, dR, ddR, delta, K, Vemp, Vstd, Valt, V3},
    R0 = LeaverRadialFunction[s, omega, m, a, lambda, r0, nL];
    Rp = LeaverRadialFunction[s, omega, m, a, lambda, r0 + h, nL];
    Rm = LeaverRadialFunction[s, omega, m, a, lambda, r0 - h, nL];
    dR = (Rp - Rm) / (2 h);
    ddR = (Rp - 2 R0 + Rm) / h^2;
    delta = KerrDelta[r0, a];
    K = KerrK[r0, omega, m, a];

    Vemp = -(delta ddR + 2 (s + 1) (r0 - M) dR) / R0;
    Vstd = (K^2 - 2 I s (r0 - M) K) / delta + 4 I s omega r0 + lambda;
    Valt = (K^2 + 2 I s (r0 - M) K) / delta + 4 I s omega r0 + lambda;
    V3 = (K^2 - 2 I s (r0 - M) K) / delta + 4 I s omega r0 + l (l + 1);
    
    Print["\nr=", r0, ":"];
    Print["  V_emp     = ", Vemp];
    Print["  V_std     = ", Vstd, "  (diff=", Vemp - Vstd, ", rel=", Abs[Vemp - Vstd]/Abs[Vemp], ")"];
    Print["  V_alt(+)  = ", Valt, "  (diff=", Vemp - Valt, ", rel=", Abs[Vemp - Valt]/Abs[Vemp], ")"];
    Print["  V3 (l(l+1)) = ", V3, "  (diff=", Vemp - V3, ", rel=", Abs[Vemp - V3]/Abs[Vemp], ")"];
  ];
, {rv, {3.0, 4.0, 5.0, 7.0, 10.0}}];

(* Also try: what if the equation form is different? *)
(* Maybe the kinetic term is NOT 2(s+1)(r-M) but something else? *)
Print["\n=== Check if kinetic term coefficient is correct ==="];
Print["If R'' + p1 R' + p2 R = 0, then p1 = -2(s+1)(r-M)/Delta"];
Do[
  Module[{r0 = rv, R0, Rp, Rm, dR, ddR, delta, K,
          R0p, Rpp, Rmp, dRp, ddRp, Vemp1, Vemp2, p1emp},
    R0 = LeaverRadialFunction[s, omega, m, a, lambda, r0, nL];
    Rp = LeaverRadialFunction[s, omega, m, a, lambda, r0 + h, nL];
    Rm = LeaverRadialFunction[s, omega, m, a, lambda, r0 - h, nL];
    dR = (Rp - Rm) / (2 h);
    ddR = (Rp - 2 R0 + Rm) / h^2;
    delta = KerrDelta[r0, a];

    (* Try to determine p1 independently *)
    (* Use two evaluation points r0 and r0+dr to get two equations *)
    Module[{r1 = r0 + 0.3, R1, R1p, R1m, dR1, ddR1, delta1, p1a, p1b,
            mat, rhs, sol},
      R1 = LeaverRadialFunction[s, omega, m, a, lambda, r1, nL];
      R1p = LeaverRadialFunction[s, omega, m, a, lambda, r1 + h, nL];
      R1m = LeaverRadialFunction[s, omega, m, a, lambda, r1 - h, nL];
      dR1 = (R1p - R1m) / (2 h);
      ddR1 = (R1p - 2 R1 + R1m) / h^2;
      delta1 = KerrDelta[r1, a];

      p1a = -2 (s + 1) (r0 - M) / delta;
      Print["\nr=", r0, ": p1_expected = ", p1a, ", p1_from_ODE = ",
        "need single eqn so use V_emp approach"];
    ];
  ];
, {rv, {5.0}}];

(* === Direct test: apply the Chandrasekhar operator numerically === *)
Print["\n=== Chandrasekhar form check (numerical) ==="];
Module[{r0 = 5.0, R0, dR, ddR, delta, K, Kp, D0R, D0R_Ddelta, d_D0R_Ddelta, DD0R},
  R0 = LeaverRadialFunction[s, omega, m, a, lambda, r0, nL];
  dR = (LeaverRadialFunction[s, omega, m, a, lambda, r0 + h, nL] -
        LeaverRadialFunction[s, omega, m, a, lambda, r0 - h, nL]) / (2 h);
  delta = KerrDelta[r0, a];
  K = KerrK[r0, omega, m, a];

  (* ChanDn[0] R = dR/dr + iK/Delta R *)
  D0R = dR + I K/delta R0;
  Print["D_0 R (= R' + iK/Delta R) at r=5: ", D0R];

  (* R1/Delta = D0R / Delta *)
  (* d/dr(R1/Delta) at r0 via FD *)
  Module[{D0Rp, D0Rm, hd = 10^-4, Rp2, Rm2, dRp, dRm, deltap, deltam, Kp2, Km2},
    Rp2 = LeaverRadialFunction[s, omega, m, a, lambda, r0 + hd, nL];
    Rm2 = LeaverRadialFunction[s, omega, m, a, lambda, r0 - hd, nL];
    dRp = (LeaverRadialFunction[s, omega, m, a, lambda, r0 + hd + h, nL] -
           LeaverRadialFunction[s, omega, m, a, lambda, r0 + hd - h, nL]) / (2 h);
    dRm = (LeaverRadialFunction[s, omega, m, a, lambda, r0 - hd + h, nL] -
           LeaverRadialFunction[s, omega, m, a, lambda, r0 - hd - h, nL]) / (2 h);
    deltap = KerrDelta[r0 + hd, a];
    deltam = KerrDelta[r0 - hd, a];
    Kp2 = KerrK[r0 + hd, omega, m, a];
    Km2 = KerrK[r0 - hd, omega, m, a];

    D0Rp = dRp + I Kp2/deltap Rp2;
    D0Rm = dRm + I Km2/deltam Rm2;

    (* ChanDn[0](D0R/Delta) = d/dr(D0R/Delta) + iK/Delta (D0R/Delta) *)
    Module[{D0RDp = D0Rp/deltap, D0RDm = D0Rm/deltam, D0RD = D0R/delta, dD0RD},
      dD0RD = (D0RDp - D0RDm) / (2 hd);
      DD0R = delta^2 (dD0RD + I K/delta D0RD);
      Print["Delta^2 D_0(D_0 R / Delta) = ", DD0R];
      Print["(lambda+4-4iomega r+12iomega M) Delta R = ",
        (lambda + 4 - 4 I omega r0 + 12 I omega M) delta R0];
      Print["Sum (should be 0 for s=+2 Chan form): ",
        DD0R + (lambda + 4 - 4 I omega r0 + 12 I omega M) delta R0];
      Print["|Sum|/|DD0R| = ",
        Abs[DD0R + (lambda + 4 - 4 I omega r0 + 12 I omega M) delta R0] / Abs[DD0R]];
    ];
  ];
];
