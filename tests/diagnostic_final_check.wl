(* Final verification: Q_AppD vs Q_paper using properly evaluated R, R' *)

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];

Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];
Needs["SpinWeightedHarmonics`"];
Needs["ModeCoupling`"];

Print["=== FINAL Q(r) Verification ==="];

omega = 0.37367168441804166 - 0.08896231568893422 I;
rv = 5.0;
Del = rv^2 - 2 rv;
lambda = 0.;

(* Get R and R' using public interface *)
R5 = LeaverRadialFunction[2, omega, 2, 0., lambda, rv];
Rp5 = LeaverRadialDerivative[2, omega, 2, 0., lambda, rv, 1];
Print["R(5) = ", R5, ", |R| = ", Abs[R5]];
Print["R'(5) = ", Rp5, ", |R'| = ", Abs[Rp5]];
Print["R^2 = ", R5^2];
Print["R*R' = ", R5*Rp5];
Print["R'^2 = ", Rp5^2];

(* Appendix D formula *)
prefactor = 5/(48 Sqrt[7 Pi]);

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

F1 = prefactor * rv^2 * W1v;
F2 = prefactor * rv^2 * Del * W2v;
F3 = prefactor * Del^2 * W3v;

Print["\nF1 (R^2 coeff) = ", F1];
Print["F2 (RR' coeff) = ", F2];
Print["F3 (R'^2 coeff) = ", F3];

QappD = F1 * R5^2 + F2 * R5 * Rp5 + F3 * Rp5^2;
Print["\nQ_AppD = F1 R^2 + F2 RR' + F3 R'^2 = ", QappD];
Print["|Q_AppD| = ", Abs[QappD]];

(* Each term separately *)
term1 = F1 * R5^2;
term2 = F2 * R5 * Rp5;
term3 = F3 * Rp5^2;
Print["\nTerm1 (F1*R^2) = ", term1, ", |term1| = ", Abs[term1]];
Print["Term2 (F2*RR') = ", term2, ", |term2| = ", Abs[term2]];
Print["Term3 (F3*R'^2) = ", term3, ", |term3| = ", Abs[term3]];

(* Q from A-path using analytical 3j integrals *)
Print["\n--- Q from A-path ---"];
dArr = StableDdagArray[6, 2, omega, 2, 0., lambda, rv];
g = rv; gb = rv;
Module[{RR = dArr[[1]], d1 = dArr[[2]], d2 = dArr[[3]], d3 = dArr[[4]],
        d4 = dArr[[5]], d5 = dArr[[6]], d6 = dArr[[7]]},
  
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
];

I1 = N[5/(3 Sqrt[7 Pi])];
I2 = N[5/(2 Sqrt[42 Pi])];
Print["I1 = <_{-1}Y^2 | _{-2}Ybar_{44}> = ", I1];
Print["I2 = <_{-2}Y _{0}Y | _{-2}Ybar_{44}> = ", I2];

Qpaper = -(Del^6/16) * (4 * I1 * A1v + 2*Sqrt[6.] * I2 * A2v);
Print["Q_paper = -(Del^6/16)[4*I1*A1 + 2sqrt6*I2*A2] = ", Qpaper];
Print["|Q_paper| = ", Abs[Qpaper]];

Print["\n=== KEY COMPARISON ==="];
Print["Q_AppD  = ", QappD];
Print["Q_paper = ", Qpaper];
Print["Ratio Q_AppD / Q_paper = ", QappD / Qpaper];
Print["|Ratio| = ", Abs[QappD / Qpaper]];
Print["Relative diff = ", Abs[QappD - Qpaper]/Max[Abs[QappD], Abs[Qpaper]]];

(* Also check at r=10 *)
Print["\n=== r=10 check ==="];
Module[{rr = 10., Delr, Rr, Rpr, W1r, W2r, W3r, QADr, dArrR, A1r, A2r, Qpr},
  Delr = rr^2 - 2 rr;
  Rr = LeaverRadialFunction[2, omega, 2, 0., lambda, rr];
  Rpr = LeaverRadialDerivative[2, omega, 2, 0., lambda, rr, 1];
  
  W1r = -13*rr^10*omega^6 - 34 I*rr^9*omega^5 + rr^8*(35+269 I*omega)*omega^4 +
    rr^7*(131 I*omega+99)*I*omega^3 + rr^6*(865*omega^2-949 I*omega+44)*omega^2 +
    rr^5*(1249*omega^2+530 I*omega-35)*I*omega +
    rr^4*(-53*omega^2-196 I*omega+557)*I*omega + rr^3*(2144*omega^2-1540 I*omega+120) +
    rr^2*(-1380*omega^2+930 I*omega-564) + rr*(816+408 I*omega) - 168 I*omega - 336;
  W2r = 32 I*rr^8*omega^5 - 78*rr^7*omega^4 - rr^6*(424 I*omega+130)*I*omega^3 +
    rr^5*(154+582 I*omega)*omega^2 + rr^4*(-968*omega^2+1227 I*omega+42)*I*omega -
    rr^3*(2320 I*omega+300)*I*omega + rr^2*(-936*omega^2+1291 I*omega+48) -
    rr*(192+2352 I*omega) + 1152 I*omega + 192;
  W3r = 19*rr^8*omega^4 + 50 I*rr^7*omega^3 - rr^6*(86+143 I*omega)*omega^2 -
    rr^5*(339 I*omega+91)*I*omega + rr^4*(-339*omega^2+538 I*omega+42) -
    rr^3*(306+945 I*omega) + rr^2*(810+447 I*omega) - 912*rr + 360;
  
  QADr = prefactor*(rr^2*W1r*Rr^2 + rr^2*Delr*W2r*Rr*Rpr + Delr^2*W3r*Rpr^2);
  
  dArrR = StableDdagArray[6, 2, omega, 2, 0., lambda, rr];
  Module[{RR = dArrR[[1]], d1 = dArrR[[2]], d2 = dArrR[[3]], d3 = dArrR[[4]],
          d4 = dArrR[[5]], d5 = dArrR[[6]], d6 = dArrR[[7]], grr = rr, gbrr = rr},
    A1r = -45 RR^2 grr/(2 gbrr^7) + 3(15 grr-gbrr) RR d1/gbrr^6 + 3(gbrr-15 grr) d1^2/(2 gbrr^5)
      + (3 gbrr-42 grr) RR d2/(2 gbrr^5) + 6 RR grr d3/gbrr^4 + 3(7 grr-gbrr) d1 d2/gbrr^4
      + 3(2 gbrr-13 grr) d2^2/(8 gbrr^3) + (gbrr-12 grr) d1 d3/(2 gbrr^3)
      - (7 grr+4 rr) RR d4/(8 gbrr^3) + (11 grr-gbrr) d2 d3/(4 gbrr^2)
      + (4 grr+rr) d1 d4/(4 gbrr^2) + rr RR d5/(4 gbrr^2)
      - 3 grr d3^2/(8 gbrr) - grr d2 d4/(2 gbrr) - grr d1 d5/(8 gbrr);
    A2r = -3 RR d1/gbrr^5 + 3 rr RR d2/gbrr^5 + 3 d1^2/gbrr^4 + 3 rr d2^2/(2 gbrr^3)
      - 3(2 rr+gbrr) d1 d2/(2 gbrr^4) - 3 RR grr d3/(2 gbrr^4) + (rr+grr) d1 d3/gbrr^3
      + (3 grr-gbrr) RR d4/(4 gbrr^3) - (2 rr+3 grr) d2 d3/(4 gbrr^2)
      + (gbrr-6 grr) d1 d4/(8 gbrr^2) + (gbrr-2 grr) RR d5/(8 gbrr^2)
      + grr d3^2/(4 gbrr) + 7 grr d2 d4/(16 gbrr) + grr d1 d5/(4 gbrr) + RR grr d6/(16 gbrr);
  ];
  Qpr = -(Delr^6/16) * (4*I1*A1r + 2*Sqrt[6.]*I2*A2r);
  Print["Q_AppD(10) = ", QADr, ", |Q_AppD| = ", Abs[QADr]];
  Print["Q_paper(10) = ", Qpr, ", |Q_paper| = ", Abs[Qpr]];
  Print["Ratio = ", QADr / Qpr];
];
