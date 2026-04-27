(* Full comparison: ProjectedSource vs Appendix D - identify the discrepancy *)

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];

Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];
Needs["SpinWeightedHarmonics`"];
Needs["ModeCoupling`"];
Needs["KerrQNM`"];
Needs["SourceTerm`"];

Print["=== Full Comparison: ProjectedSource vs Appendix D ==="];

omega = 0.37367168441804166 - 0.08896231568893422 I;
lambda = 0.;
rv = 5.0;
Del = rv^2 - 2 rv;

(* Step 1: Compute ProjectedSource directly *)
Print["\n--- Step 1: ProjectedSource[2,2,4,0.,5.] ---"];
ps = ProjectedSource[2, 2, 4, 0., rv];
Print["ProjectedSource = ", ps];
Print["|ProjectedSource| = ", Abs[ps]];

(* Step 2: Compute Q_AppD from Appendix D *)
Print["\n--- Step 2: Q_AppD from Appendix D ---"];
R5 = LeaverRadialFunction[2, omega, 2, 0., lambda, rv];
Rp5 = LeaverRadialDerivative[2, omega, 2, 0., lambda, rv, 1];
Print["R(5) = ", R5];
Print["R'(5) = ", Rp5];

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

QappD = (5/(48 Sqrt[7 Pi])) * (rv^2*W1v*R5^2 + rv^2*Del*W2v*R5*Rp5 + Del^2*W3v*Rp5^2);
Print["Q_AppD = ", QappD];
Print["|Q_AppD| = ", Abs[QappD]];

(* Step 3: Compare *)
Print["\n--- Step 3: Comparison ---"];
Print["Ratio Q_AppD / ProjectedSource = ", QappD / ps];
Print["|ratio| = ", Abs[QappD / ps]];
del6 = Del^6;
factor = -(del6/16);
Print["-(Del^6/16) = ", factor];
Print["-(Del^6/16) * ProjectedSource = ", factor * ps];
Print["Ratio Q_AppD / [-(Del^6/16) * PS] = ", QappD / (factor * ps)];

(* Step 4: Also try with the NEGATIVE sign from definition *)
Print["\n--- Step 4: Check if Q_AppD == -(Del^6/16) * ProjectedSource ---"];
expected = factor * ps;
discrepancy = Abs[QappD - expected] / Abs[QappD];
Print["Expected Q_AppD = ", expected];
Print["Actual Q_AppD = ", QappD];
Print["Relative discrepancy = ", discrepancy];

(* Step 5: Check at multiple r values *)
Print["\n--- Step 5: Multiple r values ---"];
Do[
  Module[{rr = rv2, Rrr, Rprr, QAD, PSrc, Deltarr, W1, W2, W3},
    Rrr = LeaverRadialFunction[2, omega, 2, 0., lambda, rr];
    Rprr = LeaverRadialDerivative[2, omega, 2, 0., lambda, rr, 1];
    Deltarr = rr^2 - 2 rr;
    
    W1 = -13*rr^10*omega^6 - 34 I*rr^9*omega^5 + rr^8*(35+269 I*omega)*omega^4 +
      rr^7*(131 I*omega+99)*I*omega^3 + rr^6*(865*omega^2-949 I*omega+44)*omega^2 +
      rr^5*(1249*omega^2+530 I*omega-35)*I*omega +
      rr^4*(-53*omega^2-196 I*omega+557)*I*omega + rr^3*(2144*omega^2-1540 I*omega+120) +
      rr^2*(-1380*omega^2+930 I*omega-564) + rr*(816+408 I*omega) - 168 I*omega - 336;
    
    W2 = 32 I*rr^8*omega^5 - 78*rr^7*omega^4 - rr^6*(424 I*omega+130)*I*omega^3 +
      rr^5*(154+582 I*omega)*omega^2 + rr^4*(-968*omega^2+1227 I*omega+42)*I*omega -
      rr^3*(2320 I*omega+300)*I*omega + rr^2*(-936*omega^2+1291 I*omega+48) -
      rr*(192+2352 I*omega) + 1152 I*omega + 192;
    
    W3 = 19*rr^8*omega^4 + 50 I*rr^7*omega^3 - rr^6*(86+143 I*omega)*omega^2 -
      rr^5*(339 I*omega+91)*I*omega + rr^4*(-339*omega^2+538 I*omega+42) -
      rr^3*(306+945 I*omega) + rr^2*(810+447 I*omega) - 912*rr + 360;
    
    QAD = (5/(48 Sqrt[7 Pi])) * (rr^2*W1*Rrr^2 + rr^2*Deltarr*W2*Rrr*Rprr + Deltarr^2*W3*Rprr^2);
    PSrc = ProjectedSource[2, 2, 4, 0., rr];
    Print["r=", rr, ": Q_AppD/PS = ", QAD/PSrc, ", |ratio| = ", Abs[QAD/PSrc],
      ", Q_AppD/(-(Del^6/16)*PS) = ", QAD/(-(Deltarr^6/16)*PSrc)];
  ],
  {rv2, {4., 6., 8., 10.}}
];
