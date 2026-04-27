(* Direct comparison: A-path (numerical D†) vs Appendix D formula *)
(* Uses StableDdagArray numerical values, NOT symbolic cR/cRp *)

Print["=== Direct Numerical Comparison ==="];
Print["Loading packages..."];

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];
Needs["SpinWeightedHarmonics`"];
Needs["ModeCoupling`"];
Needs["KerrQNM`"];
Needs["SourceTerm`"];

(* QNM parameters *)
a = 0;
l = 2; m = 2; n = 0;
qnmData = KerrQNMData[2, l, m, a, n];
omega = qnmData["omega"];
lambda = qnmData["Alm"];

Print["omega = ", omega];
Print["lambda = ", lambda];

(* Angular integrals (analytical from 3j symbols) *)
I1 = 5/(3 Sqrt[7 Pi]);
I2 = 5/(2 Sqrt[42 Pi]);
pref = 5/(48 Sqrt[7 Pi]);

(* Test at multiple r values *)
Do[
  rv = r0;
  Delta = rv^2 - 2 rv;
  
  (* Get D†₂ⁿR array from StableDdagArray *)
  dArr = StableDdagArray[6, 2, omega, m, a, lambda, rv, 100];
  
  (* Get R and R' *)
  R0 = LeaverRadialFunction[2, omega, m, a, lambda, rv, 100];
  R0p = LeaverRadialDerivative[2, omega, m, a, lambda, rv, 100];
  
  Print["\n=== r = ", rv, " ==="];
  Print["R = ", R0];
  Print["R' = ", R0p];
  Print["d0 = ", dArr[[1]], "  (should = R)"];
  
  (* Compute A₁ and A₂ from numerical d_n *)
  gam = rv;  gambar = rv;
  a1val = SourceA1[dArr, gam, gambar];
  a2val = SourceA2[dArr, gam, gambar];
  
  Print["A1 = ", a1val];
  Print["A2 = ", a2val];
  
  (* Q from A-path *)
  Qa = -(Delta^6/16) * (4 I1 * a1val + 2 Sqrt[6] I2 * a2val);
  
  (* Q from Appendix D *)
  Module[{w = omega, W1, W2, W3, QAppD},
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
    
    Print["Q_A   = ", Qa];
    Print["Q_AppD = ", QAppD];
    Print["Ratio Q_A/Q_AppD = ", Qa/QAppD];
    Print["|Ratio - 1| = ", Abs[Qa/QAppD - 1]];
  ];
, {r0, {4, 5, 6, 8, 10, 15, 20}}];
