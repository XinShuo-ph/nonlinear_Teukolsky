(* Verify StableDdagArray for Kerr case (a != 0) *)

Print["=== Kerr StableDdagArray Verification ==="];

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];

(* Parameters: s=+2, Kerr a=0.7, l=2, m=2 *)
sv = 2; mv = 2; av = 0.7;
lamv = -3.2;
wv = 0.5 - 0.08 I;
rv = 4;

Print["Parameters: s=", sv, " m=", mv, " a=", av, " lam=", lamv];
Print["omega = ", wv, "  r = ", rv];

ClearRadialCache[];

Print["\nComputing StableDdagArray[5, ...] for Kerr..."];
ddagVals = StableDdagArray[5, sv, wv, mv, av, lamv, rv];
Do[Print["  d", n, " = ", ddagVals[[n+1]]], {n, 0, 5}];

(* Verify d0 = R, d1 = R' + P₂ R *)
Rval = LeaverRadialFunction[sv, wv, mv, av, lamv, rv];
Rpval = LeaverRadialDerivative[sv, wv, mv, av, lamv, rv, 1];
Print["\nDirect check:"];
Print["  R = ", Rval];
Print["  d0 check: d0 = R? ratio = ", ddagVals[[1]] / Rval];

Module[{kk, dd, P2v},
  kk = wv (rv^2 + av^2) - av mv;
  dd = rv^2 - 2 rv + av^2;
  P2v = I kk / dd + 4 (rv - 1) / dd;
  Print["  P2 = ", P2v];
  Print["  d1 expected = R' + P2*R = ", Rpval + P2v Rval];
  Print["  d1 actual = ", ddagVals[[2]]];
  Print["  d1 ratio = ", ddagVals[[2]] / (Rpval + P2v Rval)];
];

(* Verify d2 = d1' + P₂ d1 by finite difference *)
Print["\nFinite-difference verification of d2:"];
Module[{h = 0.001, d1plus, d1minus, d1prime, P2v, kk, dd, d2fd},
  d1plus = StableDdagArray[1, sv, wv, mv, av, lamv, rv + h][[2]];
  d1minus = StableDdagArray[1, sv, wv, mv, av, lamv, rv - h][[2]];
  d1prime = (d1plus - d1minus) / (2 h);
  kk = wv (rv^2 + av^2) - av mv;
  dd = rv^2 - 2 rv + av^2;
  P2v = I kk / dd + 4 (rv - 1) / dd;
  d2fd = d1prime + P2v ddagVals[[2]];
  Print["  d2 from finite diff of d1: ", d2fd];
  Print["  d2 from StableDdagArray:   ", ddagVals[[3]]];
  Print["  ratio = ", d2fd / ddagVals[[3]]];
];

Print["\nDone."];
