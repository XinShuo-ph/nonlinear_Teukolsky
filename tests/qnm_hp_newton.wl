(* High-precision QNM via manual Newton iteration on the CF *)
(* Uses low-N backward CF at high wp, with explicit Newton steps *)

s = 2; l = 2;
beta0 = s^2 - 1;

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n + 32 w^2 + 8 I w - l(l + 1) + beta0;
schwGamma[n_, w_] := n^2 - 8 I w n - 16 w^2 - beta0 - 1;

(* Backward ratio CF *)
ratioCF[w_, nMax_, prec_] := Module[{r, ww = SetPrecision[w, prec + 20]},
  r = SetPrecision[0, prec + 20];
  Do[
    r = schwGamma[n + 1, ww] / (schwBeta[n + 1, ww] - schwAlpha[n + 1, ww] r),
  {n, nMax, 0, -1}];
  schwBeta[0, ww] - schwAlpha[0, ww] r
];

(* Manual Newton step: omega_new = omega - CF(omega) / CF'(omega) *)
newtonStep[omega_, nMax_, prec_] := Module[
  {delta, fVal, fPlus, fMinus, df, correction, ww = SetPrecision[omega, prec]},
  delta = 10^(-Round[prec/3]);
  delta = SetPrecision[delta, prec];
  
  fVal = ratioCF[ww, nMax, prec];
  fPlus = ratioCF[ww + delta, nMax, prec];
  fMinus = ratioCF[ww - delta, nMax, prec];
  df = (fPlus - fMinus) / (2 delta);
  
  correction = fVal / df;
  Print["    |f| = ", N[Abs[fVal], 5], " |df| = ", N[Abs[df], 5], 
    " |correction| = ", N[Abs[correction], 5]];
  
  ww - correction
];

(* Load spectral result *)
Print["=== High-precision QNM: Manual Newton on CF ==="];
omSpectral = 373671684418041835793492002977037560183716055587497073134/10^57 -
  889623156889356982804609271845147200304515877292183698665/10^58 I;
Print["Spectral: ", N[omSpectral, 30]];

(* Newton iteration with N=80 at wp=200 *)
wp = 200;
N0 = 80;
omega = SetPrecision[omSpectral, wp];

Print["\n--- Newton iterations (N=", N0, ", wp=", wp, ") ---"];
Do[
  Print["  Iteration ", iter, ":"];
  omega = newtonStep[omega, N0, wp];
  Print["    omega = ", N[omega, 40]];
  Print["    Prec = ", Round[Precision[omega]]];
  Print["    |CF| = ", N[Abs[ratioCF[omega, N0, wp]], 5]];
, {iter, 1, 8}];

(* Verify with different N *)
Print["\n--- Verification with different N ---"];
Do[
  Module[{val = ratioCF[omega, nn, wp]},
    Print["  N=", nn, ": |CF| = ", N[Abs[val], 5], " Prec=", Round[Precision[val]]];
  ],
{nn, {50, 60, 70, 80, 90, 100}}];

(* The digits that agree between N=70 and N=80 are the reliable ones *)
Module[{om70, om80},
  om70 = omega;
  om80 = omega;
  (* Refine at N=70 *)
  Module[{w = SetPrecision[omSpectral, wp]},
    Do[w = newtonStep[w, 70, wp], {6}];
    om70 = w;
  ];
  Print["\n  |omega(N=80) - omega(N=70)| = ", N[Abs[om80 - om70], 5]];
  Print["  Digits of agreement: ", -Log10[N[Abs[om80 - om70]]] // Floor];
];

Print["\n=== Final omega ==="];
Print[N[omega, 80]];
Print["Precision: ", Precision[omega]];

Put[omega, "tests/qnm_hp_value.m"];
Print["Saved to tests/qnm_hp_value.m"];
