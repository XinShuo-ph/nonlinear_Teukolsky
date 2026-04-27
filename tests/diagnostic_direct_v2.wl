(* Direct comparison at r=5: A-path (numerical D†) vs Appendix D *)

Print["=== Direct Comparison at r=5 ==="];

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];

(* QNM parameters for s=+2, l=2, m=2, a=0 *)
s = 2; l = 2; m = 2; a = 0; M = 1;
omega = N[37367168441804166/100000000000000000 - 8896231568893422/100000000000000000 I, 30];
lambda = 0;

rv = 5;
Delta = rv^2 - 2 M rv;

Print["omega = ", omega];
Print["Delta(5) = ", Delta];

(* Get R and R' from NDSolve-based solver *)
R0 = LeaverRadialFunction[s, omega, m, a, lambda, rv, 100];
R0p = LeaverRadialDerivative[s, omega, m, a, lambda, rv, 100];

Print["R(5) = ", R0];
Print["R'(5) = ", R0p];

(* Get D†₂ⁿR values *)
dArr = StableDdagArray[6, s, omega, m, a, lambda, rv, 100];
Print["\nD† chain values:"];
Do[Print["  d", n, " = ", dArr[[n+1]]], {n, 0, 6}];

(* Compute A₁ and A₂ from numerical d_n *)
(* For Schwarzschild: gam = gambar = r *)
gam = rv; gambar = rv;

{d0, d1, d2, d3, d4, d5} = dArr[[1;;6]];
d6 = dArr[[7]];
g = gam; gb = gambar;
r = rv;

a1val = -45 d0^2 g / (2 gb^7)
  + 3 (15 g - gb) d0 d1 / gb^6
  + 3 (gb - 15 g) d1^2 / (2 gb^5)
  + (3 gb - 42 g) d0 d2 / (2 gb^5)
  + 6 d0 g d3 / gb^4
  + 3 (7 g - gb) d1 d2 / gb^4
  + 3 (2 gb - 13 g) d2^2 / (8 gb^3)
  + (gb - 12 g) d1 d3 / (2 gb^3)
  - (7 g + 4 r) d0 d4 / (8 gb^3)
  + (11 g - gb) d2 d3 / (4 gb^2)
  + (4 g + r) d1 d4 / (4 gb^2)
  + r d0 d5 / (4 gb^2)
  - 3 g d3^2 / (8 gb)
  - g d2 d4 / (2 gb)
  - g d1 d5 / (8 gb);

a2val = -3 d0 d1 / gb^5
  + 3 r d0 d2 / gb^5
  + 3 d1^2 / gb^4
  + 3 r d2^2 / (2 gb^3)
  - 3 (2 r + gb) d1 d2 / (2 gb^4)
  - 3 d0 g d3 / (2 gb^4)
  + (r + g) d1 d3 / gb^3
  + (3 g - gb) d0 d4 / (4 gb^3)
  - (2 r + 3 g) d2 d3 / (4 gb^2)
  + (gb - 6 g) d1 d4 / (8 gb^2)
  + (gb - 2 g) d0 d5 / (8 gb^2)
  + g d3^2 / (4 gb)
  + 7 g d2 d4 / (16 gb)
  + g d1 d5 / (4 gb)
  + d0 g d6 / (16 gb);

Print["\nA1 = ", a1val];
Print["A2 = ", a2val];

(* Angular integrals from 3j symbols *)
I1 = 5/(3 Sqrt[7 Pi]);
I2 = 5/(2 Sqrt[42 Pi]);
pref = 5/(48 Sqrt[7 Pi]);

(* Q from A-path *)
Qa = -(Delta^6/16) * (4 I1 * a1val + 2 Sqrt[6] I2 * a2val);

(* Q from Appendix D *)
Module[{w = omega, W1, W2, W3},
  W1 = -13*rv^10*w^6 - 34 I*rv^9*w^5 + rv^8*(35+269 I*w)*w^4 +
    rv^7*(131 I*w+99)*I*w^3 + rv^6*(865*w^2-949 I*w+44)*w^2 +
    rv^5*(1249*w^2+530 I*w-35)*I*w +
    rv^4*(-53*w^2-196 I*w+557)*I*w + rv^3*(2144*w^2-1540 I*w+120) +
    rv^2*(-1380*w^2+930 I*w-564) + rv*(816+408 I*w) - 168 I*w - 336;
  W2 = 32 I*rv^8*w^5 - 78*rv^7*w^4 - rv^6*(424 I*w+130)*I*w^3 +
    rv^5*(154+582 I*w)*w^2 + rv^4*(-968*w^2+1227 I*w+42)*I*w -
    rv^3*(2320 I*w+300)*I*w + rv^2*(-936*w^2+1291 I*w+48) -
    rv*(192+2352 I*w) + 1152 I*w + 192;
  W3 = 19*rv^8*w^4 + 50 I*rv^7*w^3 - rv^6*(86+143 I*w)*w^2 -
    rv^5*(339 I*w+91)*I*w + rv^4*(-339*w^2+538 I*w+42) -
    rv^3*(306+945 I*w) + rv^2*(810+447 I*w) - 912*rv + 360;
  
  QAppD = pref * (rv^2 * W1 * R0^2 + rv^2 * Delta * W2 * R0 * R0p + Delta^2 * W3 * R0p^2);
  
  Print["\nQ_A   = ", Qa];
  Print["Q_AppD = ", QAppD];
  Print["Ratio Q_A/Q_AppD = ", Qa/QAppD];
  Print["|Ratio - 1| = ", Abs[Qa/QAppD - 1]];
];

(* Also check: does StableDdagArray d0 = R? *)
Print["\n--- Consistency checks ---"];
Print["d0/R = ", dArr[[1]]/R0];

(* Check D†₂ = R' + P₂ R *)
K0 = rv^2 * omega;
P2 = I K0 / Delta + 4 (rv - M) / Delta;
d1check = R0p + P2 * R0;
Print["d1 numerical = ", dArr[[2]]];
Print["d1 from R'+P2*R = ", N[d1check]];
Print["d1 ratio = ", dArr[[2]] / d1check];
