(* Verify fixed StableDdagArray against symbolic cR/cRp *)

Print["=== StableDdagArray Verification ==="];

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];

(* Parameters: s=+2 Schwarzschild l=2 m=2 *)
sv = 2; mv = 2; av = 0; lamv = 0;
wv = 0.37367168441804 - 0.08896232037555 I;

Print["Computing R(r) and R'(r) via LeaverRadialFunction..."];
rv = 5;
Rval = LeaverRadialFunction[sv, wv, mv, av, lamv, rv];
Rpval = LeaverRadialDerivative[sv, wv, mv, av, lamv, rv, 1];
Print["  R(5) = ", Rval];
Print["  R'(5) = ", Rpval];

Print["\nComputing StableDdagArray[6, ...] at r=5..."];
ddagVals = StableDdagArray[6, sv, wv, mv, av, lamv, rv];
Print["  d0 = ", ddagVals[[1]]];
Print["  d1 = ", ddagVals[[2]]];
Print["  d2 = ", ddagVals[[3]]];
Print["  d3 = ", ddagVals[[4]]];
Print["  d4 = ", ddagVals[[5]]];
Print["  d5 = ", ddagVals[[6]]];
Print["  d6 = ", ddagVals[[7]]];

(* Compute symbolic cR/cRp and evaluate at r=5, omega=wv *)
Print["\nComputing symbolic cR/cRp..."];
Module[{Delta, Kfn, P2fn, alphaSym, betaSym, w, r, lam,
        cRs, cRps},
  Delta[rr_] := rr^2 - 2 rr;
  Kfn[rr_, ww_] := rr^2 ww;
  P2fn[rr_, ww_] := I Kfn[rr, ww]/Delta[rr] + 4 (rr - 1)/Delta[rr];
  alphaSym[rr_, ww_] := -3 (2 rr - 2)/Delta[rr];
  betaSym[rr_, ww_, ll_] := -((Kfn[rr, ww]^2 - 4 I (rr - 1) Kfn[rr, ww])/Delta[rr] + 8 I ww rr + ll)/Delta[rr];

  cRs[0] = 1; cRps[0] = 0;
  cRs[1] = P2fn[r, w]; cRps[1] = 1;

  Do[
    cRs[n] = Together[D[cRs[n-1], r] + cRps[n-1] betaSym[r, w, lam] + P2fn[r, w] cRs[n-1]];
    cRps[n] = Together[cRs[n-1] + D[cRps[n-1], r] + cRps[n-1] alphaSym[r, w] + P2fn[r, w] cRps[n-1]];
  , {n, 2, 6}];

  Print["Evaluating at r=5, w=wv, lam=0:"];
  Do[
    Module[{crVal, crpVal, dnSym},
      crVal = N[cRs[n] /. {r -> rv, w -> wv, lam -> 0}, 15];
      crpVal = N[cRps[n] /. {r -> rv, w -> wv, lam -> 0}, 15];
      dnSym = crVal Rval + crpVal Rpval;
      Print["  d", n, "_sym = ", dnSym, "  |  d", n, "_num = ", ddagVals[[n+1]]];
      Print["    ratio = ", dnSym / ddagVals[[n+1]]];
    ];
  , {n, 0, 6}];
];
