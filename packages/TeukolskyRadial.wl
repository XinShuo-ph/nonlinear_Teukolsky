(* ::Package:: *)

BeginPackage["TeukolskyRadial`", {"KerrGeometry`", "NewmanPenrose`", "TeukolskyEquation`"}];

LeaverCoefficients::usage = "LeaverCoefficients[s, omega, m, a, lambda, nMax] returns Leaver recurrence coefficients (used for QNM frequency finding only).";
LeaverRadialFunction::usage = "LeaverRadialFunction[s, omega, m, a, lambda, r, nMax] evaluates the ingoing Teukolsky radial solution R(r) via NDSolve.";
LeaverRadialDerivative::usage = "LeaverRadialDerivative[s, omega, m, a, lambda, r, k, nMax] returns d^k R/dr^k.";
DdagChainR::usage = "DdagChainR[n, s, omega, m, a, lambda, r, nMax] computes D\[Dagger]_2^n applied to R(r).";
StableDdagArray::usage = "StableDdagArray[nMax, s, omega, m, a, lambda, r, leaverNMax] returns {R, D\[Dagger]R, ..., D\[Dagger]^nMax R} using ODE-based stable computation.";
ClearRadialCache::usage = "ClearRadialCache[] clears the cached NDSolve solutions.";

Begin["`Private`"];

M = 1;

(* ============================================================ *)
(* Leaver three-term recurrence coefficients (for QNM finding)  *)
(* ============================================================ *)

schwBeta[s_] := s^2 - 1;
schwAlpha[n_, omega_] := n^2 - 4 M I omega n + 2 n - 4 M I omega + 1;
schwDelta[n_, omega_, s_, l_] := -2 n^2 - (2 - 16 M I omega) n +
  32 M^2 omega^2 + 8 M I omega - l (l + 1) + schwBeta[s];
schwGamma[n_, omega_, s_] := n^2 - 8 M I omega n - 16 M^2 omega^2 - schwBeta[s] - 1;

kerrB[a_] := Sqrt[4 M^2 - 4 a^2];
kerrSigma[omega_, m_, a_] := (2 M^2 omega - a m) / kerrB[a];

kerrAlpha[n_, omega_, s_, m_, a_] := Module[{sig = kerrSigma[omega, m, a]},
  n^2 + (2 - s - 2 M I omega - 2 I sig) n + (1 - s - 2 M I omega - 2 I sig)
];

kerrBetaCF[n_, omega_, alm_, s_, m_, a_] := Module[{sig = kerrSigma[omega, m, a], bb = kerrB[a]},
  -2 n^2 + (-2 + 2 (4 M + bb) I omega + 4 I sig) n +
  (16 M^2 + 4 M bb - a^2) omega^2 - s - 1 - 2 a m omega - alm +
  (4 M + bb) I omega + (8 M omega + 2 I) sig
];

kerrGamma[n_, omega_, s_, m_, a_] := Module[{sig = kerrSigma[omega, m, a]},
  n^2 + (s - 6 M I omega - 2 I sig) n - 8 M^2 omega^2 - 4 M I s omega - 8 M omega sig
];

LeaverCoefficients[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, nMax_Integer] := Module[
  {coeffs, l},
  l = lFromLambda[s, lambda];
  coeffs = ConstantArray[0. + 0. I, nMax + 1];
  coeffs[[1]] = 1.0;
  If[a == 0 || a == 0.,
    If[nMax >= 1, coeffs[[2]] = -schwDelta[0, omega, s, l] / schwAlpha[0, omega]];
    Do[coeffs[[n + 1]] = -(schwDelta[n - 1, omega, s, l] coeffs[[n]] +
        schwGamma[n - 1, omega, s] coeffs[[n - 1]]) / schwAlpha[n - 1, omega],
      {n, 2, nMax}];
  ,
    If[nMax >= 1, coeffs[[2]] = -kerrBetaCF[0, omega, lambda, s, m, a] / kerrAlpha[0, omega, s, m, a]];
    Do[coeffs[[n + 1]] = -(kerrBetaCF[n - 1, omega, lambda, s, m, a] coeffs[[n]] +
        kerrGamma[n - 1, omega, s, m, a] coeffs[[n - 1]]) / kerrAlpha[n - 1, omega, s, m, a],
      {n, 2, nMax}];
  ];
  coeffs
];

lFromLambda[s_, lambda_] := Module[{disc, lval},
  disc = 1 + 4 (lambda + s (s + 1));
  lval = (-1 + Sqrt[disc]) / 2;
  Round[Re[lval]]
];

(* ============================================================ *)
(* NDSolve-based radial function (replaces Leaver series)       *)
(* ============================================================ *)

$RadialCache = <||>;

ClearRadialCache[] := ($RadialCache = <||>);

cacheKey[s_, omega_, m_, a_, lambda_] := {s, N[omega], m, N[a], N[lambda]};

getRadialSolution[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ] := Module[
  {key, rp, rm, kappa, sigP, horizExp, eps, rStart, rEnd, R0, R0p,
   deltaFn, KFn, VFn, sol, wp = 30},

  key = cacheKey[s, omega, m, a, lambda];
  If[KeyExistsQ[$RadialCache, key], Return[$RadialCache[key]]];

  rp = M + Sqrt[M^2 - a^2];
  rm = M - Sqrt[M^2 - a^2];

  (* Ingoing horizon exponent *)
  If[a == 0 || a == 0.,
    horizExp = -s - 2 I M omega,
    sigP = ((rp^2 + a^2) omega - a m) / (rp - rm);
    horizExp = -s - I sigP
  ];

  eps = 10^-4;
  rStart = rp + eps;
  rEnd = Max[60, 30 / Max[Abs[Im[omega]], 0.01]];

  (* Leading-order Frobenius initial conditions *)
  R0 = SetPrecision[(rStart - rp)^horizExp, wp];
  R0p = SetPrecision[horizExp (rStart - rp)^(horizExp - 1), wp];

  (* Teukolsky ODE: Delta R'' + (s+1) Delta' R' + V R = 0 *)
  deltaFn[r_] := r^2 - 2 M r + a^2;
  KFn[r_] := (r^2 + a^2) omega - a m;
  VFn[r_] := (KFn[r]^2 - 2 I s (r - M) KFn[r]) / deltaFn[r] + 4 I s omega r + lambda;

  sol = Quiet[NDSolve[{
    deltaFn[r] Rfunc''[r] + (s + 1) (2 r - 2 M) Rfunc'[r] + VFn[r] Rfunc[r] == 0,
    Rfunc[SetPrecision[rStart, wp]] == R0,
    Rfunc'[SetPrecision[rStart, wp]] == R0p
  }, Rfunc, {r, SetPrecision[rStart, wp], SetPrecision[rEnd, wp]},
    WorkingPrecision -> wp,
    MaxSteps -> 200000,
    AccuracyGoal -> 15,
    PrecisionGoal -> 15
  ], NDSolve::precw];

  If[Head[sol] === NDSolve || sol === $Failed,
    Print["TeukolskyRadial: NDSolve FAILED for s=", s, " omega=", omega, " m=", m, " a=", a];
    Return[$Failed]
  ];

  $RadialCache[key] = Rfunc /. sol[[1]];
  $RadialCache[key]
];

(* ============================================================ *)
(* Public interface                                              *)
(* ============================================================ *)

LeaverRadialFunction[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, nMax_Integer:100] := Module[
  {Rsol},
  Rsol = getRadialSolution[s, omega, m, a, lambda];
  If[Rsol === $Failed, Return[$Failed]];
  N[Rsol[SetPrecision[r, 30]]]
];

LeaverRadialDerivative[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, k_Integer, nMax_Integer:100] := Module[
  {Rsol},
  Rsol = getRadialSolution[s, omega, m, a, lambda];
  If[Rsol === $Failed, Return[$Failed]];
  If[k == 0, Return[N[Rsol[SetPrecision[r, 30]]]]];
  If[k == 1, Return[N[Rsol'[SetPrecision[r, 30]]]]];

  (* For k >= 2, use the ODE recursively *)
  Module[{rr = SetPrecision[r, 30], Rval, Rpval, deltaV, ddp, KK, VV, Rpp,
          dRk, prevDR},
    Rval = Rsol[rr];
    Rpval = Rsol'[rr];
    deltaV = rr^2 - 2 M rr + a^2;
    ddp = 2 rr - 2 M;
    KK = (rr^2 + a^2) omega - a m;
    VV = (KK^2 - 2 I s (rr - M) KK) / deltaV + 4 I s omega rr + lambda;
    Rpp = -((s + 1) ddp Rpval + VV Rval) / deltaV;

    If[k == 2, Return[N[Rpp]]];

    (* Higher derivatives via successive differentiation of R'' = f(r, R, R') *)
    dRk = Table[0. + 0. I, k + 1];
    dRk[[1]] = Rval;
    dRk[[2]] = Rpval;
    dRk[[3]] = Rpp;
    Do[
      Module[{h = 10^-5, rpk, rmk},
        rpk = LeaverRadialDerivative[s, omega, m, a, lambda, r + h, j - 1, nMax];
        rmk = LeaverRadialDerivative[s, omega, m, a, lambda, r - h, j - 1, nMax];
        dRk[[j + 1]] = (rpk - rmk) / (2 h);
      ],
      {j, 3, k}
    ];
    N[dRk[[k + 1]]]
  ]
];

(* ============================================================ *)
(* DdagChainR: D†₂ⁿ applied to R(r)                            *)
(* ============================================================ *)

DdagChainR[0, s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, nMax_Integer:100] :=
  LeaverRadialFunction[s, omega, m, a, lambda, r, nMax];

DdagChainR[n_Integer, s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, nMax_Integer:100] :=
  StableDdagArray[n, s, omega, m, a, lambda, r, nMax][[n + 1]] /; n > 0;

(* ============================================================ *)
(* StableDdagArray: ODE-based stable D†₂ⁿR computation          *)
(* D†₂ = d/dr + iK/Δ + 4(r-M)/Δ                                *)
(* ============================================================ *)

StableDdagArray[nMaxDeriv_Integer, s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, r_?NumericQ, leaverNMax_Integer:100] := Module[
  {halfW, hc = 0.005, stencilPts, nStencil, centerIdx,
   p2Vals, alphaVals, betaVals,
   cRtab, cRptab, newCR, newCRp, Rsol, Rval, Rpval, results},

  Rsol = getRadialSolution[s, omega, m, a, lambda];
  If[Rsol === $Failed, Return[Table[$Failed, nMaxDeriv + 1]]];

  halfW = nMaxDeriv + 3;
  stencilPts = Table[r + j hc, {j, -halfW, halfW}];
  nStencil = 2 halfW + 1;
  centerIdx = halfW + 1;

  (* Precompute P₂, alpha, beta on each stencil point *)
  p2Vals = Table[0. + 0. I, nStencil];
  alphaVals = Table[0. + 0. I, nStencil];
  betaVals = Table[0. + 0. I, nStencil];
  Do[
    Module[{ri = stencilPts[[i]], kk, dd, ddp, vv},
      kk = omega (ri^2 + a^2) - a m;
      dd = ri^2 - 2 M ri + a^2;
      ddp = 2 ri - 2 M;
      p2Vals[[i]] = I kk/dd + 4 (ri - M)/dd;
      alphaVals[[i]] = -(s + 1) ddp / dd;
      vv = (kk^2 + 2 I s (ri - M) kk) / dd + 4 I s omega ri + lambda;
      betaVals[[i]] = -vv / dd;
    ], {i, nStencil}];

  (* R and R' at the center point *)
  Module[{rr = SetPrecision[r, 30]},
    Rval = N[Rsol[rr]];
    Rpval = N[Rsol'[rr]];
  ];

  (* Initialize: cR_0 = 1, cRp_0 = 0 at all stencil points *)
  cRtab = Table[1.0 + 0.0 I, nStencil];
  cRptab = Table[0.0 + 0.0 I, nStencil];

  results = {Rval};

  Do[
    currentHalfW = halfW + 1 - step;
    newCR = Table[0.0 + 0.0 I, nStencil];
    newCRp = Table[0.0 + 0.0 I, nStencil];

    Do[
      idx = centerIdx + j;
      Module[{dcR, dcRp},
        dcR = (cRtab[[idx + 1]] - cRtab[[idx - 1]]) / (2 hc);
        dcRp = (cRptab[[idx + 1]] - cRptab[[idx - 1]]) / (2 hc);
        newCR[[idx]] = dcR + cRptab[[idx]] betaVals[[idx]] + p2Vals[[idx]] cRtab[[idx]];
        newCRp[[idx]] = cRtab[[idx]] + dcRp + cRptab[[idx]] alphaVals[[idx]] + p2Vals[[idx]] cRptab[[idx]];
      ];
    , {j, -(currentHalfW - 1), currentHalfW - 1}];

    cRtab = newCR;
    cRptab = newCRp;
    AppendTo[results, cRtab[[centerIdx]] Rval + cRptab[[centerIdx]] Rpval];
  , {step, 1, nMaxDeriv}];

  results
];

End[];

EndPackage[];
