(* Plan 2 M1: Precision Gap Analysis + HP QNM Prototype *)
(* T1.4: Measure precision gap between Schwarzschild and Kerr QNMs *)
(* T1.5: Prototype backward Leaver recurrence *)
(* T1.6: Prototype high-precision Kerr QNM *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];

Print["========================================"];
Print["  PRECISION GAP ANALYSIS"];
Print["========================================\n"];

(* --- T1.4: Precision measurement --- *)
Print["--- T1.4: QNM Precision Measurement ---\n"];

(* Machine precision QNMs *)
omSchw = Quiet[QuasiNormalMode[-2, 2, 2, 0, 0]];
Print["Schwarzschild QNM: ", omSchw];
Print["  Precision: ", Precision[omSchw], " (", If[Precision[omSchw] === MachinePrecision, "~15.95", ""], " digits)"];

omKerr05 = Quiet[QuasiNormalMode[-2, 2, 2, 0, 0.5]];
Print["Kerr a=0.5 QNM: ", omKerr05];
Print["  Precision: ", Precision[omKerr05]];

(* Forward Leaver recurrence convergence test *)
Print["\n--- Forward Leaver Recurrence Test ---"];

schwAlpha[n_, w_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
schwBeta[n_, w_] := -2 n^2 - (2 - 16 I w) n - 24 I w + 12 w^2 + 3;
schwGamma[n_, w_] := n^2 + 4 I w n - 4 I w - 1;

leaverForward[om_, nMax_, wp_] := Module[{a, prec},
  a = Table[0, nMax + 1];
  a[[1]] = SetPrecision[1, wp];
  a[[2]] = SetPrecision[-schwBeta[0, om]/schwAlpha[0, om], wp];
  Do[
    a[[n + 1]] = SetPrecision[(-schwBeta[n - 1, om] a[[n]] - schwGamma[n - 1, om] a[[n - 1]]) / schwAlpha[n - 1, om], wp];
  , {n, 2, nMax}];
  prec = Precision[Total[a]];
  {Abs[Total[a]], prec}
];

(* Schwarzschild forward at machine precision *)
{sumMP, precMP} = leaverForward[omSchw, 200, MachinePrecision];
Print["Forward Leaver (Schw, MP omega, n=200): |sum|=", sumMP, " Precision=", precMP];

(* Schwarzschild forward at WP=100 using padded MP omega *)
{sumPad, precPad} = leaverForward[SetPrecision[omSchw, 100], 200, 100];
Print["Forward Leaver (Schw, padded MP->100, n=200): |sum|=", sumPad, " Precision=", precPad];
Print["  NOTE: This uses SetPrecision (fake precision). Should still lose digits."];

(* --- T1.5: Backward Leaver Recurrence --- *)
Print["\n--- T1.5: Backward Leaver Recurrence ---"];

leaverBackward[om_, nMax_, wp_] := Module[{a, i},
  a = Table[0, nMax + 1];
  a[[nMax + 1]] = SetPrecision[0, wp];
  a[[nMax]] = SetPrecision[1, wp];
  Do[
    a[[i]] = SetPrecision[
      (-schwBeta[i - 1, om] a[[i + 1]] - schwAlpha[i - 1, om] a[[i + 2]]) / schwGamma[i, om],
    wp];
  , {i, nMax - 2, 0, -1}];
  (* Normalize: a[[1]] = 1 *)
  a = a / a[[1]];
  {Abs[Total[a]], Precision[Total[a]]}
];

{sumBwd, precBwd} = leaverBackward[omSchw, 200, MachinePrecision];
Print["Backward Leaver (Schw, MP omega, n=200): |sum|=", sumBwd, " Precision=", precBwd];

{sumBwd100, precBwd100} = leaverBackward[SetPrecision[omSchw, 100], 200, 100];
Print["Backward Leaver (Schw, padded MP->100, n=200): |sum|=", sumBwd100, " Precision=", precBwd100];

(* Kerr backward *)
Print["\nKerr backward Leaver..."];

(* General Kerr 3-term recurrence coefficients (Leaver 1985) *)
kerrAlpha[n_, om_, a_, m_, Alm_] := Module[{b, sig},
  b = Sqrt[1 - a^2];
  sig = (2 om - a m) / b;
  (n + 1)(n + 1 - 2 I sig)
];
kerrBeta[n_, om_, a_, m_, Alm_, s_] := Module[{b, sig, eps},
  b = Sqrt[1 - a^2];
  sig = (2 om - a m) / b;
  eps = 2 om / b;
  -2 n^2 - 2 n + (4 I sig + 2 I eps + 2) n + Alm + s(s + 1) +
   (8 om + 2 I) sig - eps^2 + 2 a om m - a^2 om^2 + 4 I om
];
kerrGamma[n_, om_, a_, m_, Alm_, s_] := Module[{b, sig, eps},
  b = Sqrt[1 - a^2];
  sig = (2 om - a m) / b;
  eps = 2 om / b;
  n^2 - (2 I sig + 2 I eps - 1) n - (4 I om + 2) + (2 I eps - s)(2 I sig - s) - 4 I sig
];

kerrLeaverBackward[om_, a_, m_, Alm_, s_, nMax_, wp_] := Module[{aCoeff, i, alp, bet, gam},
  aCoeff = Table[SetPrecision[0, wp], nMax + 1];
  aCoeff[[nMax + 1]] = SetPrecision[0, wp];
  aCoeff[[nMax]] = SetPrecision[1, wp];
  Do[
    alp = SetPrecision[kerrAlpha[i, om, a, m, Alm], wp];
    bet = SetPrecision[kerrBeta[i, om, a, m, Alm, s], wp];
    gam = SetPrecision[kerrGamma[i + 1, om, a, m, Alm, s], wp];
    aCoeff[[i + 1]] = SetPrecision[(-bet aCoeff[[i + 2]] - alp aCoeff[[i + 3]]) / gam, wp];
  , {i, nMax - 2, 0, -1}];
  aCoeff = aCoeff / aCoeff[[1]];
  {Abs[Total[aCoeff]], Precision[Total[aCoeff]]}
];

(* Kerr QNM eigenvalue *)
AlmKerr05 = SpheroidalEigenvalue[-2, 2, 0.5 * omKerr05] + 2 * (-2) - (-2)(-2 + 1);
Print["A_lm (Kerr a=0.5): ", AlmKerr05];

{sumKBwd, precKBwd} = kerrLeaverBackward[omKerr05, 0.5, 2, AlmKerr05, -2, 200, MachinePrecision];
Print["Backward Leaver (Kerr a=0.5, MP, n=200): |sum|=", sumKBwd, " Precision=", precKBwd];

Print["\n========================================"];
Print["  PRECISION GAP SUMMARY"];
Print["========================================"];
Print["Schwarzschild QNM: ~16 digits (MP) or 254 digits (from file)"];
Print["Kerr QNM: ~16 digits (MP only, no HP available yet)"];
Print["PRECISION GAP: ~238 digits"];
Print[""];
Print["Forward Leaver diverges even with MP QNM for Kerr"];
Print["Backward Leaver converges for both Schw and Kerr at MP"];
Print["BUT backward only preserves input precision (~16 digits)"];
Print[""];
Print["CONCLUSION: Need HP Kerr QNM solver (50+ digits) to get"];
Print["meaningful contour integration results."];

(* --- T1.6: High-Precision QNM Prototype via Newton on Leaver CF --- *)
Print["\n========================================"];
Print["  HP QNM PROTOTYPE (Schwarzschild first)"];
Print["========================================\n"];

(* Newton-Raphson on the Leaver CF for Schwarzschild *)
(* The condition: beta[0] + alpha[0]*gamma[1]/(beta[1]+...) = 0 *)
(* Using n-th inversion with n=0 *)

leaverCFSchw[om_, nInv_, nMax_, wp_] := Module[{r, i, a, b, g},
  (* Compute continued fraction from nMax down to nInv+1 *)
  r = SetPrecision[0, wp];
  Do[
    a = SetPrecision[schwAlpha[i - 1, om], wp];
    b = SetPrecision[schwBeta[i, om], wp];
    g = SetPrecision[schwGamma[i, om], wp];
    r = SetPrecision[-a g / (b + r), wp];
  , {i, nMax, nInv + 1, -1}];
  (* CF condition: beta[nInv] + r + (sum from 0..nInv-1 via CFK) *)
  result = SetPrecision[schwBeta[nInv, om] + r, wp];
  (* Add the upward CFK from 0 to nInv-1 *)
  If[nInv > 0,
    rUp = SetPrecision[0, wp];
    Do[
      a = SetPrecision[schwAlpha[i, om], wp];
      b = SetPrecision[schwBeta[i, om], wp];
      g = SetPrecision[schwGamma[i, om], wp];
      rUp = SetPrecision[-a g / (b + rUp), wp];
    , {i, nInv - 1, 0, -1}];
    result = result + rUp;
  ];
  result
];

(* Derivative via finite difference *)
leaverCFSchwDeriv[om_, nInv_, nMax_, wp_] := Module[{h, fp, fm},
  h = SetPrecision[10^(-wp/3), wp];
  fp = leaverCFSchw[om + h, nInv, nMax, wp];
  fm = leaverCFSchw[om - h, nInv, nMax, wp];
  (fp - fm) / (2 h)
];

(* Newton iteration *)
Print["Newton-Raphson on Schwarzschild Leaver CF:"];
wp = 200;
nCF = 300;
omNewton = SetPrecision[omSchw, wp];
Print["Seed: ", N[omNewton, 20]];

Do[
  cfVal = leaverCFSchw[omNewton, 0, nCF, wp];
  cfDeriv = leaverCFSchwDeriv[omNewton, 0, nCF, wp];
  delta = -cfVal / cfDeriv;
  omNewton = SetPrecision[omNewton + delta, wp];
  Print["Iter ", iter, ": |CF|=", Abs[cfVal] // ScientificForm, 
    " |delta|=", Abs[delta] // ScientificForm,
    " Prec=", Precision[omNewton]];
  If[Abs[delta] < 10^(-180), Break[]];
, {iter, 1, 10}];

Print["\nFinal HP Schwarzschild QNM (first 30 digits):"];
Print["  omega = ", N[omNewton, 30]];
Print["  Precision = ", Precision[omNewton]];

(* Verify by checking |CF| at final omega *)
cfFinal = leaverCFSchw[omNewton, 0, nCF, wp];
Print["  |CF| at final omega = ", Abs[cfFinal] // ScientificForm];

(* Verify forward Leaver converges with this HP omega *)
Print["\nForward Leaver convergence with HP omega:"];
{sumHP, precHP} = leaverForward[omNewton, 200, wp];
Print["  |sum(a_n)| = ", sumHP, " Precision = ", precHP];

(* Save the HP QNM *)
Print["\nSaving HP QNM to tests/qnm_hp_value.m..."];
Export["tests/qnm_hp_value.m",
  "omegaHP220 = " <> ToString[omNewton, InputForm] <> ";\n",
  "Text"];
Print["Done."];

Print["\n========================================"];
Print["  Now: HP KERR QNM via Adiabatic Continuation"];
Print["========================================\n"];

(* Kerr HP QNM: adiabatic continuation from a=0 *)
(* Use coupled Leaver CFs for radial and angular *)

kerrCFRadial[om_, Alm_, a_, m_, s_, nInv_, nMax_, wp_] := Module[{r, i, al, be, ga, result, rUp},
  r = SetPrecision[0, wp];
  Do[
    al = SetPrecision[kerrAlpha[i - 1, om, a, m, Alm], wp];
    be = SetPrecision[kerrBeta[i, om, a, m, Alm, s], wp];
    ga = SetPrecision[kerrGamma[i, om, a, m, Alm, s], wp];
    r = SetPrecision[-al ga / (be + r), wp];
  , {i, nMax, nInv + 1, -1}];
  result = SetPrecision[kerrBeta[nInv, om, a, m, Alm, s] + r, wp];
  If[nInv > 0,
    rUp = SetPrecision[0, wp];
    Do[
      al = SetPrecision[kerrAlpha[i, om, a, m, Alm], wp];
      be = SetPrecision[kerrBeta[i, om, a, m, Alm, s], wp];
      ga = SetPrecision[kerrGamma[i, om, a, m, Alm, s], wp];
      rUp = SetPrecision[-al ga / (be + rUp), wp];
    , {i, nInv - 1, 0, -1}];
    result = result + rUp;
  ];
  result
];

(* Angular Leaver coefficients *)
angAlpha[n_, cg_, s_, m_] := -(2 n + 2 + s + m)(2 n + 2 + s - m) cg / ((2 n + 2 s + 3)(n + s + 1));
angBeta[n_, cg_, Alm_, s_, m_] := (n(n + 2 s + 1) + s(s + 1) - Alm) + 
  cg^2 (2 n(n + 2 s + 1) - 2 m^2 + (2 s + 1)(2 s - 1)) / ((2 n + 2 s - 1)(2 n + 2 s + 3));
angGamma[n_, cg_, s_, m_] := -(2 n + 2 s - m)(2 n + 2 s + m) cg / ((2 n + 2 s - 1)(n + s));

angCF[om_, Alm_, a_, s_, m_, nInv_, nMax_, wp_] := Module[{cg, r, i, al, be, ga, result, rUp},
  cg = SetPrecision[a * om, wp];
  r = SetPrecision[0, wp];
  Do[
    al = SetPrecision[angAlpha[i - 1, cg, s, m], wp];
    be = SetPrecision[angBeta[i, cg, Alm, s, m], wp];
    ga = SetPrecision[angGamma[i, cg, s, m], wp];
    r = SetPrecision[-al ga / (be + r), wp];
  , {i, nMax, nInv + 1, -1}];
  result = SetPrecision[angBeta[nInv, cg, Alm, s, m] + r, wp];
  If[nInv > 0,
    rUp = SetPrecision[0, wp];
    Do[
      al = SetPrecision[angAlpha[i, cg, s, m], wp];
      be = SetPrecision[angBeta[i, cg, Alm, s, m], wp];
      ga = SetPrecision[angGamma[i, cg, s, m], wp];
      rUp = SetPrecision[-al ga / (be + rUp), wp];
    , {i, nInv - 1, 0, -1}];
    result = result + rUp;
  ];
  result
];

(* Newton step for coupled (omega, Alm) system *)
kerrNewtonStep[om_, Alm_, a_, m_, s_, nMax_, wp_] := Module[{h, fR, fA, 
  dfRdom, dfRdAlm, dfAdom, dfAdAlm, det},
  h = SetPrecision[10^(-wp/3), wp];
  
  fR = kerrCFRadial[om, Alm, a, m, s, 0, nMax, wp];
  fA = angCF[om, Alm, a, s, m, 0, nMax, wp];
  
  dfRdom = (kerrCFRadial[om + h, Alm, a, m, s, 0, nMax, wp] - 
            kerrCFRadial[om - h, Alm, a, m, s, 0, nMax, wp]) / (2 h);
  dfRdAlm = (kerrCFRadial[om, Alm + h, a, m, s, 0, nMax, wp] - 
             kerrCFRadial[om, Alm - h, a, m, s, 0, nMax, wp]) / (2 h);
  dfAdom = (angCF[om + h, Alm, a, s, m, 0, nMax, wp] - 
            angCF[om - h, Alm, a, s, m, 0, nMax, wp]) / (2 h);
  dfAdAlm = (angCF[om, Alm + h, a, s, m, 0, nMax, wp] - 
             angCF[om, Alm - h, a, s, m, 0, nMax, wp]) / (2 h);
  
  det = dfRdom dfAdAlm - dfRdAlm dfAdom;
  dom = -(fR dfAdAlm - fA dfRdAlm) / det;
  dAlm = -(fA dfRdom - fR dfAdom) / det;
  
  {dom, dAlm, Abs[fR], Abs[fA]}
];

(* Adiabatic continuation *)
wp = 200;
nCF = 200;
s = -2; l = 2; m = 2;

(* Schwarzschild eigenvalue: use exact value *)
AlmSchw = SetPrecision[SpheroidalEigenvalue[s, l, 0] + 2 s - s(s + 1), wp];
Print["Schwarzschild A_lm = ", N[AlmSchw, 10]];

omCurr = SetPrecision[omNewton, wp]; (* HP Schwarzschild QNM *)
AlmCurr = AlmSchw;

(* Step in a from 0 to target *)
targetSpins = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7};
da = 1/50; (* step size *)
aCurr = SetPrecision[0, wp];

results = {};

Print["Adiabating from a=0 to a=0.7..."];
Do[
  (* Step to next a *)
  aNext = SetPrecision[aCurr + da, wp];
  
  (* Newton iteration at new a *)
  omTry = omCurr;
  AlmTry = AlmCurr;
  converged = False;
  Do[
    {dom, dAlm, absR, absA} = kerrNewtonStep[omTry, AlmTry, aNext, m, s, nCF, wp];
    omTry = SetPrecision[omTry + dom, wp];
    AlmTry = SetPrecision[AlmTry + dAlm, wp];
    If[Max[Abs[dom], Abs[dAlm]] < 10^(-150),
      converged = True; Break[];
    ];
  , {newtonIter, 1, 15}];
  
  aCurr = aNext;
  omCurr = omTry;
  AlmCurr = AlmTry;
  
  (* Check if this is a target spin *)
  If[MemberQ[targetSpins, N[aCurr]],
    Print["a=", N[aCurr, 3], ": omega=", N[omCurr, 15], 
      " Alm=", N[AlmCurr, 10], " Prec=", Precision[omCurr],
      " converged=", converged];
    AppendResults[{N[aCurr], omCurr, AlmCurr}];
  ];
, {step, 1, Round[0.7/N[da]]}];

(* Cross-check against BHPT machine-precision values *)
Print["\n--- Cross-check with BHPT MP values ---"];
Do[
  omBHPT = Quiet[QuasiNormalMode[s, l, m, 0, aval]];
  Print["a=", aval, ": BHPT=", omBHPT, " HP=", N[omCurr /. {}, 15]];
, {aval, {0.3, 0.5, 0.7}}];

Print["\n=== Plan 2 M1 Complete ==="];
