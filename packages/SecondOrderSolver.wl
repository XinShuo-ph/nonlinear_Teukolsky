(* ::Package:: *)
(* Second-Order Teukolsky Equation Solver                           *)
(* Implements the complex contour method from Paper I Section 5     *)
(* to compute excitation factors for quadratic QNMs                 *)

BeginPackage["SecondOrderSolver`",
  {"KerrGeometry`", "NewmanPenrose`", "TeukolskyEquation`",
   "TeukolskyRadial`", "SourceTerm`", "KerrQNM`", "ModeCoupling`",
   "SpinWeightedHarmonics`"}];

SecondOrderExcitationFactor::usage = "SecondOrderExcitationFactor[lL, mL, nL, lQ, a, opts] computes the excitation factor M_h^SpEC for channel (lL,mL,nL)^2 -> (lQ,2mL). Returns Association with keys \"MhSpEC\", \"E\", \"omegaL\", \"omegaQ\", etc.";
ContourSolve::usage = "ContourSolve[lL, mL, lQ, a, opts] solves the second-order Teukolsky equation along the complex contour. Returns the amplitude E.";
LeaverSeriesComplex::usage = "LeaverSeriesComplex[s, omega, m, a, lambda, rComplex, nMax] evaluates {R(r), R'(r)} at complex r using the Leaver series.";
DdagArrayComplex::usage = "DdagArrayComplex[nMaxDeriv, s, omega, m, a, lambda, rComplex, leaverNMax] returns {R, D†R, ..., D†^nMax R} at complex r.";
SourceQComplex::usage = "SourceQComplex[lL, mL, lQ, a, rComplex, nOvertone] evaluates the projected source Q(r) at complex r.";

Begin["`Private`"];

M = 1;

(* ================================================================ *)
(* Leaver series evaluation at complex r                            *)
(* R(r) = P(r) * Sum[a_n u^n]                                      *)
(* P(r) = e^{i w r} (r-r+)^{-s-i sig+} (r-r-)^{-1-s+2iw+i sig+}  *)
(* ================================================================ *)

schwBetaSO[s_] := s^2 - 1;
schwAlphaSO[n_, omega_] := n^2 - 4 M I omega n + 2 n - 4 M I omega + 1;
schwDeltaSO[n_, omega_, s_, l_] := -2 n^2 - (2 - 16 M I omega) n +
  32 M^2 omega^2 + 8 M I omega - l (l + 1) + schwBetaSO[s];
schwGammaSO[n_, omega_, s_] := n^2 - 8 M I omega n - 16 M^2 omega^2 - schwBetaSO[s] - 1;

lFromLambdaSO[s_, lambda_] := Module[{disc},
  disc = 1 + 4 (lambda + s (s + 1));
  (-1 + Sqrt[disc]) / 2 // Round
];

highPrecLeaverCoeffs[s_, omega_, m_, a_, lambda_, nMax_, wp_] := Module[
  {aCoeffs, l, omHP = SetPrecision[omega, wp], lamHP = SetPrecision[lambda, wp]},
  l = lFromLambdaSO[s, lambda];
  aCoeffs = Table[SetPrecision[0, wp], {nMax + 1}];
  aCoeffs[[1]] = SetPrecision[1, wp];
  If[a == 0 || a == 0.,
    If[nMax >= 1,
      aCoeffs[[2]] = -schwDeltaSO[0, omHP, s, l] / schwAlphaSO[0, omHP]];
    Do[aCoeffs[[n + 1]] = -(schwDeltaSO[n - 1, omHP, s, l] aCoeffs[[n]] +
        schwGammaSO[n - 1, omHP, s] aCoeffs[[n - 1]]) / schwAlphaSO[n - 1, omHP],
      {n, 2, nMax}];
  ,
    aCoeffs = SetPrecision[#, wp] & /@ LeaverCoefficients[s, omega, m, a, lambda, nMax];
  ];
  aCoeffs
];

LeaverSeriesComplex[s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, rC_, nMax_Integer:150, wpIn_:100] := Module[
  {rp, rm, sigP, horizExpP, infExpP,
   aCoeffs, Rval, Rpval, wp = wpIn},

  rp = M + Sqrt[M^2 - a^2];
  rm = M - Sqrt[M^2 - a^2];

  If[a == 0 || a == 0.,
    sigP = 2 M omega,
    sigP = ((rp^2 + a^2) omega - a m) / (rp - rm)
  ];

  horizExpP = -s - I sigP;
  infExpP = -1 - s + 2 I omega + I sigP;

  aCoeffs = highPrecLeaverCoeffs[s, omega, m, a, lambda, nMax, wp];

  Module[{r = SetPrecision[rC, wp], uVal, sum, dsum, pref, dlnP,
          rMinRp, rMinRm, n},
    rMinRp = r - SetPrecision[rp, wp];
    rMinRm = r - SetPrecision[rm, wp];
    uVal = rMinRp / rMinRm;

    sum = aCoeffs[[nMax + 1]];
    Do[sum = sum * uVal + aCoeffs[[n + 1]], {n, nMax - 1, 0, -1}];

    dsum = SetPrecision[nMax, wp] * aCoeffs[[nMax + 1]];
    Do[dsum = dsum * uVal + SetPrecision[n, wp] * aCoeffs[[n + 1]], {n, nMax - 1, 1, -1}];

    Module[{dudr, omHP = SetPrecision[omega, wp]},
      dudr = -(SetPrecision[rp, wp] - SetPrecision[rm, wp]) / rMinRm^2;
      pref = Exp[I omHP r] * rMinRp^SetPrecision[horizExpP, wp] *
             rMinRm^SetPrecision[infExpP, wp];

      Rval = pref * sum;
      Rpval = pref * ((I omHP + SetPrecision[horizExpP, wp] / rMinRp +
              SetPrecision[infExpP, wp] / rMinRm) * sum + dsum * dudr);
    ];

    {Rval, Rpval}
  ]
];

(* ================================================================ *)
(* D†₂ⁿR at complex r via coefficient propagation + finite diff    *)
(* Uses small stencil along REAL direction from complex r₀          *)
(* ================================================================ *)

DdagArrayComplex[nMaxDeriv_Integer, s_Integer, omega_?NumericQ, m_Integer, a_?NumericQ, lambda_?NumericQ, rC_, leaverNMax_Integer:150] := Module[
  {halfW, hc = 0.005, stencilPts, nStencil, centerIdx,
   p2Vals, alphaVals, betaVals,
   cRtab, cRptab, newCR, newCRp, Rval, Rpval, results,
   RRp, currentHalfW, idx},

  halfW = nMaxDeriv + 3;
  stencilPts = Table[N[rC + j hc], {j, -halfW, halfW}];
  nStencil = 2 halfW + 1;
  centerIdx = halfW + 1;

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
      vv = (kk^2 - 2 I s (ri - M) kk) / dd + 4 I s omega ri + lambda;
      betaVals[[i]] = -vv / dd;
    ], {i, nStencil}];

  RRp = LeaverSeriesComplex[s, omega, m, a, lambda, rC, leaverNMax];
  Rval = RRp[[1]];
  Rpval = RRp[[2]];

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

(* ================================================================ *)
(* Source Q(r) at complex r                                         *)
(* For Schwarzschild (a=0): uses 3j-symbol angular projection       *)
(* For Kerr (a!=0): uses NIntegrate with precomputed angular fns    *)
(* ================================================================ *)

schwarzAngularProjection[lL_Integer, mL_Integer, lQ_Integer] := Module[
  {mQ = 2 mL, s = -2, factor, cg1, cg2},
  If[Abs[mQ] > lQ || lQ < Abs[s], Return[0.]];
  If[OddQ[lL + lQ], Return[0.]];

  cg1 = clebschGordan3j[lL, lL, lQ, mL, mL, s, 2];
  cg2 = clebschGordan3j[lL, lL, lQ, mL, mL, s, 12];

  <|"cg1" -> cg1, "cg2" -> cg2|>
];

clebschGordan3j[lL_Integer, lL2_Integer, lQ_Integer, mL_Integer, mL2_Integer, s_Integer, angType_Integer] := Module[
  {sL = s, mQ = mL + mL2, result},
  Switch[angType,
    2, (* (L†₂S)² angular factor *)
    result = NIntegrate[
      LdagS[2, sL, lL, mL, 0., theta]^2 *
      SWSHYlmTheta[sL, lQ, mQ, theta] * Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 20] /
    NIntegrate[SWSHYlmTheta[sL, lQ, mQ, theta]^2 * Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 20],
    12, (* S * L†₁L†₂S angular factor *)
    result = NIntegrate[
      SWSHYlmTheta[sL, lL, mL, theta] *
      LdagLdagS[1, 2, sL, lL, mL, 0., theta] *
      SWSHYlmTheta[sL, lQ, mQ, theta] * Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 20] /
    NIntegrate[SWSHYlmTheta[sL, lQ, mQ, theta]^2 * Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 20],
    _, 0.
  ];
  result
];

$angularCache = <||>;

getAngularProjections[lL_Integer, mL_Integer, lQ_Integer, a_?NumericQ] := Module[
  {key, result},
  key = {lL, mL, lQ, Round[N[a], 10.^-12]};
  If[KeyExistsQ[$angularCache, key], Return[$angularCache[key]]];

  If[a == 0 || a == 0.,
    result = schwarzAngularProjection[lL, mL, lQ];
    $angularCache[key] = result;
    Return[result]
  ];

  (* Kerr: compute angular projections numerically *)
  Module[{omegaL, aomegaL, aomega2, omega2, qnmData, cg1, cg2, cg3, cg4, normSq},
    qnmData = KerrQNMData[2, lL, mL, a, 0];
    omegaL = qnmData["omega"];
    aomegaL = a * omegaL;
    omega2 = 2 omegaL;
    aomega2 = a * omega2;

    normSq = NIntegrate[
      SWSHSpheroidalS[-2, lQ, 2 mL, aomega2, theta]^2 Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 20];

    cg1 = NIntegrate[
      LdagS[2, -2, lL, mL, aomegaL, theta]^2 *
      SWSHSpheroidalS[-2, lQ, 2 mL, aomega2, theta] Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 20] / normSq;

    cg2 = NIntegrate[
      SWSHSpheroidalS[-2, lL, mL, aomegaL, theta] *
      LdagLdagS[1, 2, -2, lL, mL, aomegaL, theta] *
      SWSHSpheroidalS[-2, lQ, 2 mL, aomega2, theta] Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 20] / normSq;

    cg3 = NIntegrate[
      3 I a Sin[theta] * SWSHSpheroidalS[-2, lL, mL, aomegaL, theta] *
      LdagS[2, -2, lL, mL, aomegaL, theta] *
      SWSHSpheroidalS[-2, lQ, 2 mL, aomega2, theta] Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 20] / normSq;

    cg4 = NIntegrate[
      (a Sin[theta] * SWSHSpheroidalS[-2, lL, mL, aomegaL, theta])^2 *
      SWSHSpheroidalS[-2, lQ, 2 mL, aomega2, theta] Sin[theta],
      {theta, 0, Pi}, Method -> "GaussKronrod", MaxRecursion -> 20] / normSq;

    result = <|"cg1" -> cg1, "cg2" -> cg2, "cg3" -> cg3, "cg4" -> cg4|>;
    $angularCache[key] = result;
    result
  ]
];

(* SourceQComplex using Leaver series (works for |u| < 1 region) *)
SourceQComplex[lL_Integer, mL_Integer, lQ_Integer, a_?NumericQ, rC_, nOvertone_Integer:0] := Module[
  {qnmData, omegaL, lambdaL, dArr, gam, gambar,
   a1, a2, a3, a4, angProj, Qval},

  qnmData = KerrQNMData[2, lL, mL, a, nOvertone];
  omegaL = qnmData["omega"];
  lambdaL = qnmData["Alm"];

  dArr = DdagArrayComplex[6, 2, omegaL, mL, a, lambdaL, rC, 150];

  gam = rC;
  gambar = rC;

  a1 = SourceA1[dArr, gam, gambar];
  a2 = SourceA2[dArr, gam, gambar];

  angProj = getAngularProjections[lL, mL, lQ, a];

  If[a == 0 || a == 0.,
    Qval = a1 * angProj["cg1"] + a2 * angProj["cg2"],
    a3 = SourceA3[dArr, gam, gambar];
    a4 = SourceA4[dArr, gam, gambar];
    Qval = a1 * angProj["cg1"] + a2 * angProj["cg2"] +
           a3 * angProj["cg3"] + a4 * angProj["cg4"]
  ];

  Qval
];

(* ================================================================ *)
(* D†₂ⁿR computation along complex contour via finite differences  *)
(* Adapts StableDdagArray for complex contour segments              *)
(* ================================================================ *)

computeDdagAlongContour[nMaxDeriv_Integer, s_Integer, omega_, m_Integer,
  a_?NumericQ, lambda_, R1Sol_, t0_, x0_, isVertical_, wpIn_:100] := Module[
  {hc, halfW, stencilT, rStencil, nStencil, centerIdx,
   p2Vals, alphaVals, betaVals, cRtab, cRptab,
   currentHalfW, newCR, newCRp, Rval, Rpval, results,
   dtdrFactor, t0p, x0p},

  hc = SetPrecision[1/200, wpIn];
  t0p = SetPrecision[t0, wpIn];
  x0p = SetPrecision[x0, wpIn];
  halfW = nMaxDeriv + 3;
  stencilT = Table[t0p + j hc, {j, -halfW, halfW}];
  nStencil = 2 halfW + 1;
  centerIdx = halfW + 1;

  If[TrueQ[isVertical],
    rStencil = Table[x0p + I t, {t, stencilT}];
    dtdrFactor = -I;
  ,
    rStencil = Table[t + I x0p, {t, stencilT}];
    dtdrFactor = 1;
  ];

  Rval = R1Sol[t0p];
  If[TrueQ[isVertical],
    Rpval = -I R1Sol'[t0p],
    Rpval = R1Sol'[t0p]
  ];

  p2Vals = Table[SetPrecision[0, wpIn], nStencil];
  alphaVals = Table[SetPrecision[0, wpIn], nStencil];
  betaVals = Table[SetPrecision[0, wpIn], nStencil];
  Do[
    Module[{ri = rStencil[[i]], kk, dd, ddp, vv},
      kk = omega (ri^2 + a^2) - a m;
      dd = ri^2 - 2 M ri + a^2;
      ddp = 2 ri - 2 M;
      p2Vals[[i]] = I kk/dd + 4(ri - M)/dd;
      alphaVals[[i]] = -(s + 1) ddp/dd;
      vv = (kk^2 + 2 I s (ri - M) kk)/dd + 4 I s omega ri + lambda;
      betaVals[[i]] = -vv/dd;
    ];
  , {i, nStencil}];

  cRtab = Table[SetPrecision[1, wpIn], nStencil];
  cRptab = Table[SetPrecision[0, wpIn], nStencil];

  results = {Rval};

  Do[
    currentHalfW = halfW + 1 - step;
    newCR = Table[SetPrecision[0, wpIn], nStencil];
    newCRp = Table[SetPrecision[0, wpIn], nStencil];

    Do[
      idx = centerIdx + j;
      Module[{dcRt, dcRpt, dcRr, dcRpr},
        dcRt = (cRtab[[idx + 1]] - cRtab[[idx - 1]]) / (2 hc);
        dcRpt = (cRptab[[idx + 1]] - cRptab[[idx - 1]]) / (2 hc);
        dcRr = dtdrFactor dcRt;
        dcRpr = dtdrFactor dcRpt;

        newCR[[idx]] = dcRr + cRptab[[idx]] betaVals[[idx]] +
          p2Vals[[idx]] cRtab[[idx]];
        newCRp[[idx]] = cRtab[[idx]] + dcRpr +
          cRptab[[idx]] alphaVals[[idx]] + p2Vals[[idx]] cRptab[[idx]];
      ];
    , {j, -(currentHalfW - 1), currentHalfW - 1}];

    cRtab = newCR;
    cRptab = newCRp;
    AppendTo[results, cRtab[[centerIdx]] Rval + cRptab[[centerIdx]] Rpval];
  , {step, 1, nMaxDeriv}];

  results
];

(* Compute Q(r) at a contour point using NDSolve-based R^(1) *)
SourceQAtContourPoint[lL_Integer, mL_Integer, lQ_Integer, a_?NumericQ,
  nOvertone_Integer, R1Sol_, t0_, x0_, isVertical_, wpIn_:100] := Module[
  {qnmData, omegaL, lambdaL, dArr, rC, gam, gambar,
   a1, a2, a3, a4, angProj, Qval},

  qnmData = KerrQNMData[2, lL, mL, a, nOvertone];
  omegaL = qnmData["omega"];
  lambdaL = qnmData["Alm"];

  dArr = computeDdagAlongContour[6, 2, omegaL, mL, a, lambdaL,
    R1Sol, t0, x0, isVertical, wpIn];

  rC = If[TrueQ[isVertical], x0 + I t0, t0 + I x0];
  gam = rC;
  gambar = rC;

  a1 = SourceA1[dArr, gam, gambar];
  a2 = SourceA2[dArr, gam, gambar];

  angProj = getAngularProjections[lL, mL, lQ, a];

  If[a == 0 || a == 0.,
    Qval = a1 * angProj["cg1"] + a2 * angProj["cg2"],
    a3 = SourceA3[dArr, gam, gambar];
    a4 = SourceA4[dArr, gam, gambar];
    Qval = a1 * angProj["cg1"] + a2 * angProj["cg2"] +
           a3 * angProj["cg3"] + a4 * angProj["cg4"]
  ];

  Qval
];

(* ================================================================ *)
(* Complex contour solver                                           *)
(* Contour: L-shaped in lower half complex r-plane                  *)
(* Left vertical:  Re(r) = x_b, Im going from y_max to y_bottom    *)
(* Bottom horiz:   Im(r) = y_bottom, Re going from x_b to x_a      *)
(* Right vertical: Re(r) = x_a, Im going from y_bottom to y_max    *)
(* ================================================================ *)

(* X_Q(r) = X_L(r)^2 where X_L = e^{iw r} (r-r+)^{-i sig+} (r-r-)^{2iw + i sig+} *)
computeXQ[r_, omega_, m_, a_] := Module[
  {rp, rm, sigP, xL},
  rp = M + Sqrt[M^2 - a^2];
  rm = M - Sqrt[M^2 - a^2];
  If[a == 0 || a == 0.,
    sigP = 2 M omega,
    sigP = ((rp^2 + a^2) omega - a m) / (rp - rm)
  ];
  xL = Exp[I omega r] (r - rp)^(-I sigP) (r - rm)^(2 I omega + I sigP);
  xL^2
];

computeXQDeriv[r_, omega_, m_, a_] := Module[
  {rp, rm, sigP, xL, xQ, dlnXL, dlnXQ, dXQ},
  rp = M + Sqrt[M^2 - a^2];
  rm = M - Sqrt[M^2 - a^2];
  If[a == 0 || a == 0.,
    sigP = 2 M omega,
    sigP = ((rp^2 + a^2) omega - a m) / (rp - rm)
  ];
  xL = Exp[I omega r] (r - rp)^(-I sigP) (r - rm)^(2 I omega + I sigP);
  xQ = xL^2;
  dlnXL = I omega + (-I sigP) / (r - rp) + (2 I omega + I sigP) / (r - rm);
  dlnXQ = 2 dlnXL;
  dXQ = xQ * dlnXQ;
  dXQ
];

computeBCAmplitude[r_, omega_, m_, a_, lambdaQ_] := Module[
  {rp, rm, omegaQ = 2 omega, mQ = 2 m, delta, xQ,
   aQ, gR, dGR},
  rp = M + Sqrt[M^2 - a^2];
  rm = M - Sqrt[M^2 - a^2];
  delta = r^2 - 2 M r + a^2;

  aQ = 2 + 4 I a mQ/2 + rp + I lambdaQ / (2 omegaQ) - 8 I rp omega;

  xQ = computeXQ[r, omega, m, a];
  gR = (r - rp) delta xQ;
  dGR = delta xQ + (r - rp) (2 r - 2 M) xQ + (r - rp) delta computeXQDeriv[r, omega, m, a] / xQ * xQ;

  Module[{dGRexact},
    dGRexact = (2 r - 2 M) (r - rp) xQ + delta xQ + (r - rp) delta * computeXQDeriv[r, omega, m, a];
    {(1 + aQ/r) gR, (1 + aQ/r) dGRexact + (-aQ/r^2) gR}
  ]
];

(* Teukolsky potential for the CHILD mode (s=-2) at frequency 2*omegaL *)
(* V_T = (K^2 + 2is(r-M)K)/Δ + 4isωr + λ = (K^2 - 4i(r-M)K)/Δ - 8iωr + λ *)
childPotential[r_, omegaQ_, mQ_, a_, lambdaQ_] := Module[
  {delta, KQ, s = -2},
  delta = r^2 - 2 M r + a^2;
  KQ = (r^2 + a^2) omegaQ - a mQ;
  (KQ^2 + 2 I s (r - M) KQ) / delta + 4 I s omegaQ r + lambdaQ
];

ContourSolve[lL_Integer, mL_Integer, lQ_Integer, a_?NumericQ,
  opts:OptionsPattern[{
    "YMax" -> -50, "YBottom" -> -5, "XLeft" -> Automatic, "XRight" -> 3,
    "NLeaver" -> 300, "NOvertone" -> 0, "WorkingPrecision" -> 100,
    "RealStart" -> 50, "NPtsV" -> 60, "NPtsH" -> 20,
    "OmegaHP" -> Automatic, "LambdaHP" -> Automatic,
    "Verbose" -> True}]] := Module[

  {yMax, yBot, xL, xR, nLvr, nOvt, wp, verbose, rStart,
   nPtsV, nPtsH,
   qnmDataL, omegaL, lambdaL, omegaQ, mQ, lambdaQ, qnmChild,
   rp, rm, sigP,
   sourceRight, sourceBottom, sourceLeft,
   homRA, partRA, homRB, partRB,
   matchRA, matchRAprime, matchRB, matchRBprime,
   Eval, aQval},

  yMax = OptionValue["YMax"];
  yBot = OptionValue["YBottom"];
  xR = OptionValue["XRight"];
  nLvr = OptionValue["NLeaver"];
  nOvt = OptionValue["NOvertone"];
  wp = OptionValue["WorkingPrecision"];
  verbose = OptionValue["Verbose"];
  rStart = OptionValue["RealStart"];
  nPtsV = OptionValue["NPtsV"];
  nPtsH = OptionValue["NPtsH"];

  rp = M + Sqrt[M^2 - a^2];
  rm = M - Sqrt[M^2 - a^2];
  xL = If[OptionValue["XLeft"] === Automatic, (rp + rm) / 2, OptionValue["XLeft"]];

  (* Step 1: Get parent QNM data *)
  If[verbose, Print["Step 1/7: Computing parent QNM frequency..."]];
  If[OptionValue["OmegaHP"] =!= Automatic,
    omegaL = SetPrecision[OptionValue["OmegaHP"], wp];
    lambdaL = If[OptionValue["LambdaHP"] =!= Automatic,
      SetPrecision[OptionValue["LambdaHP"], wp],
      SetPrecision[lL(lL + 1) - 2(2 + 1), wp]];
    If[verbose, Print["  Using provided high-precision omega"]];
  ,
    qnmDataL = KerrQNMData[2, lL, mL, a, nOvt];
    omegaL = SetPrecision[qnmDataL["omega"], wp];
    lambdaL = SetPrecision[qnmDataL["Alm"], wp];
  ];
  omegaQ = 2 omegaL;
  mQ = 2 mL;

  (* Step 2: Get child mode angular eigenvalue at frequency 2*omegaL *)
  If[verbose, Print["Step 2/7: Computing child mode eigenvalue..."]];
  If[a == 0 || a == 0.,
    lambdaQ = N[lQ(lQ + 1) - (-2)(-2 + 1)],
    (* For Kerr: need lambda at aω = a × 2ω_L, NOT at QNM frequency *)
    lambdaQ = Module[{almChild},
      almChild = Quiet[TeukolskyEquation`TeukolskyAngularEigenvalue[-2, lQ, mQ, a * omegaQ]];
      If[NumericQ[almChild], almChild, N[lQ(lQ + 1) - (-2)(-2 + 1)]]
    ]
  ];

  If[verbose, Print["  omega_L = ", omegaL, ", omega_Q = ", omegaQ,
    ", lambda_Q = ", lambdaQ]];

  (* Step 3: Precompute angular projections *)
  If[verbose, Print["Step 3/7: Computing angular projections..."]];
  getAngularProjections[lL, mL, lQ, a];

  (* Step 4: Solve first-order ODE along contour to get R^(1) *)
  (* Strategy: Start from real axis (where Leaver series converges well), *)
  (* integrate along real axis to xR, then vertically into lower half plane *)
  If[verbose, Print["Step 4/7: Solving first-order ODE along contour..."]];

  Module[{rightYgrid, bottomXgrid, leftYgrid,
          QRight, QBottom, QLeft,
          sParent = 2, V1Fn,
          R1RightSol, R1BottomSol, R1LeftSol,
          R1bc, R1pbc},

    rightYgrid = Table[SetPrecision[yBot + (yMax - yBot) j / nPtsV, wp], {j, nPtsV, 0, -1}];
    bottomXgrid = Table[SetPrecision[xR + (xL - xR) j / nPtsH, wp], {j, 0, nPtsH}];
    leftYgrid = Table[SetPrecision[yBot + (yMax - yBot) j / nPtsV, wp], {j, 0, nPtsV}];

    (* Get R^(1) from Leaver series at rStart on the real axis *)
    Module[{RRp1},
      RRp1 = LeaverSeriesComplex[sParent, omegaL, mL, a, lambdaL, 
        SetPrecision[rStart, wp], nLvr, wp];
      R1bc = RRp1[[1]];
      R1pbc = RRp1[[2]];
      If[verbose, Print["  R^(1) at r=", rStart, " (real): |R| = ", N[Abs[R1bc], 10]]];
    ];

    Module[{s1coeff = -(sParent + 1), fdMargin = SetPrecision[1/10, wp],
            xRp = SetPrecision[xR, wp], xLp = SetPrecision[xL, wp],
            yBp = SetPrecision[yBot, wp], yMp = SetPrecision[yMax, wp],
            rSp = SetPrecision[rStart, wp]},

    (* Phase 1: Integrate R^(1) along REAL axis from rStart to xR *)
    Module[{R1RealSol, deltaFn1, VFn1, sol1},
      VFn1[r_?NumericQ] := Module[{dd, kk},
        dd = r^2 - 2 M r + a^2;
        kk = (r^2 + a^2) omegaL - a mL;
        (kk^2 + 2 I sParent (r - M) kk)/dd + 4 I sParent omegaL r + lambdaL
      ];

      sol1 = NDSolve[{
        RR1''[r] == s1coeff (2 r - 2 M)/(r^2 - 2 M r + a^2) RR1'[r] -
          RR1[r] VFn1[r]/(r^2 - 2 M r + a^2),
        RR1[rSp] == R1bc,
        RR1'[rSp] == R1pbc
      }, RR1, {r, xRp - fdMargin, rSp + fdMargin},
        MaxSteps -> Infinity, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];

      R1RealSol = RR1 /. sol1[[1]];
      If[verbose, Print["  R^(1) along real axis to xR=", xR, ": |R| = ",
        N[Abs[R1RealSol[xRp]], 10]]];

      R1bc = R1RealSol[xRp];
      R1pbc = R1RealSol'[xRp];
    ];

    (* Phase 2: Integrate R^(1) vertically from y=0 to y=yMax (lower half plane) *)
    Module[{VFn1, sol1},
      VFn1[y_?NumericQ] := Module[{r = xRp + I y, dd, kk},
        dd = r^2 - 2 M r + a^2;
        kk = (r^2 + a^2) omegaL - a mL;
        (kk^2 + 2 I sParent (r - M) kk)/dd + 4 I sParent omegaL r + lambdaL
      ];

      sol1 = NDSolve[{
        RR1''[y] == I s1coeff (2(xRp + I y) - 2 M)/((xRp + I y)^2 - 2 M (xRp + I y) + a^2) * RR1'[y] +
          RR1[y] VFn1[y]/((xRp + I y)^2 - 2 M (xRp + I y) + a^2),
        RR1[0] == R1bc,
        RR1'[0] == I R1pbc
      }, RR1, {y, yMp - fdMargin, fdMargin},
        MaxSteps -> Infinity, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];

      R1RightSol = RR1 /. sol1[[1]];
      If[verbose, Print["  R^(1) at (", xR, ",", yMax, "): |R| = ",
        N[Abs[R1RightSol[yMp]], 10]]];
    ];
    If[verbose, Print["  First-order ODE on right vertical: done"]];

    (* Transition to horizontal: dR/dx = -i dR/dy *)
    Module[{R1hR0, R1hRp0, VFn1, sol1},
      R1hR0 = R1RightSol[yBp];
      R1hRp0 = -I R1RightSol'[yBp];

      VFn1[x_?NumericQ] := Module[{r = x + I yBp, dd, kk},
        dd = r^2 - 2 M r + a^2;
        kk = (r^2 + a^2) omegaL - a mL;
        (kk^2 + 2 I sParent (r - M) kk)/dd + 4 I sParent omegaL r + lambdaL
      ];

      sol1 = NDSolve[{
        RR1''[x] == s1coeff (2(x + I yBp) - 2 M)/((x + I yBp)^2 - 2 M (x + I yBp) + a^2) * RR1'[x] -
          RR1[x] VFn1[x]/((x + I yBp)^2 - 2 M (x + I yBp) + a^2),
        RR1[xRp] == R1hR0,
        RR1'[xRp] == R1hRp0
      }, RR1, {x, xLp - fdMargin, xRp + fdMargin},
        MaxSteps -> Infinity, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];

      R1BottomSol = RR1 /. sol1[[1]];
    ];
    If[verbose, Print["  First-order ODE on bottom horizontal: done"]];

    (* Transition to left vertical: dR/dy = i dR/dx *)
    Module[{R1vR0, R1vRp0, VFn1, sol1},
      R1vR0 = R1BottomSol[xLp];
      R1vRp0 = I R1BottomSol'[xLp];

      VFn1[y_?NumericQ] := Module[{r = xLp + I y, dd, kk},
        dd = r^2 - 2 M r + a^2;
        kk = (r^2 + a^2) omegaL - a mL;
        (kk^2 + 2 I sParent (r - M) kk)/dd + 4 I sParent omegaL r + lambdaL
      ];

      sol1 = NDSolve[{
        RR1''[y] == I s1coeff (2(xLp + I y) - 2 M)/((xLp + I y)^2 - 2 M (xLp + I y) + a^2) * RR1'[y] +
          RR1[y] VFn1[y]/((xLp + I y)^2 - 2 M (xLp + I y) + a^2),
        RR1[yBp] == R1vR0,
        RR1'[yBp] == R1vRp0
      }, RR1, {y, yMp - fdMargin, yBp + fdMargin},
        MaxSteps -> Infinity, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];

      R1LeftSol = RR1 /. sol1[[1]];
    ];
    If[verbose, Print["  First-order ODE on left vertical: done"]];
    ]; (* end Module s1coeff *)

    (* Precompute Q(r) at grid points using the first-order solution *)
    If[verbose, Print["  Precomputing Q(r) along contour from R^(1) solution..."]];

    QRight = Table[
      SourceQAtContourPoint[lL, mL, lQ, a, nOvt,
        R1RightSol, rightYgrid[[i]], xR, True, wp],
      {i, Length[rightYgrid]}];
    If[verbose, Print["  Right vertical Q: done (", Length[QRight], " pts)"]];

    QBottom = Table[
      SourceQAtContourPoint[lL, mL, lQ, a, nOvt,
        R1BottomSol, bottomXgrid[[i]], yBot, False, wp],
      {i, Length[bottomXgrid]}];
    If[verbose, Print["  Bottom horizontal Q: done (", Length[QBottom], " pts)"]];

    QLeft = Table[
      SourceQAtContourPoint[lL, mL, lQ, a, nOvt,
        R1LeftSol, leftYgrid[[i]], xL, True, wp],
      {i, Length[leftYgrid]}];
    If[verbose, Print["  Left vertical Q: done (", Length[QLeft], " pts)"]];

    (* Step 5: Build interpolated source function *)
    If[verbose, Print["Step 5/7: Building interpolated source..."]];

    Module[{QRightInterp, QBottomInterp, QLeftInterp,
            rightYvals, bottomXvals, leftYvals},

      rightYvals = rightYgrid;
      bottomXvals = bottomXgrid;
      leftYvals = leftYgrid;

      QRightInterp = Interpolation[
        Transpose[{rightYvals, QRight}], InterpolationOrder -> 3];
      QBottomInterp = Interpolation[
        Transpose[{bottomXvals, QBottom}], InterpolationOrder -> 3];
      QLeftInterp = Interpolation[
        Transpose[{leftYvals, QLeft}], InterpolationOrder -> 3];

      (* Step 6: Solve ODEs along contour *)
      If[verbose, Print["Step 6/7: Solving ODEs along contour..."]];

      aQval = 2 + 4 I a mL + rp + I lambdaQ / (2 omegaQ) - 8 I rp omegaL;

      Module[{
        solveVertical, solveHorizontal,
        bcR, bcdR, bcL, bcdL,
        rA, rB,
        homSolRight, partSolRight,
        homSolBottom, partSolBottom,
        homSolLeft, partSolLeft,
        homEndR, partEndR, homEndB, partEndB,
        homEndMatchA, partEndMatchA,
        homEndMatchB, partEndMatchB,
        matchHomR, matchHomRp, matchPartR, matchPartRp,
        matchHomRb, matchHomRpb, matchPartRb, matchPartRpb},

        (* Vertical ODE: d²R/dy² = -Q/Δ + 2i(r-1)/Δ dR/dy + R/Δ × V *)
        (* where V = (K²+4iK(r-1))/Δ - 16iω_L r - λ_Q             *)
        (* Note: V above uses -16iω_L for s=-2 at ω_Q = 2ω_L       *)
        solveVertical[x0_, yRange_, QInterp_, bcR0_, bcdR0_, direction_:1] := Module[
          {y1, y2, deltaFn, VFn, sol, x0p = SetPrecision[x0, wp]},
          {y1, y2} = {SetPrecision[yRange[[1]], wp], SetPrecision[yRange[[2]], wp]};

          deltaFn[y_?NumericQ] := Module[{r = x0p + I y}, r^2 - 2 M r + a^2];
          VFn[y_?NumericQ] := Module[{r = x0p + I y, dd, kq},
            dd = r^2 - 2 M r + a^2;
            kq = (r^2 + a^2) omegaQ - a mQ;
            (kq^2 - 4 I kq (r - M)) / dd - 8 I omegaQ r + lambdaQ
          ];

          sol = NDSolve[{
            RR''[y] == -QInterp[y] / deltaFn[y] +
              2 I (x0p + I y - M) / deltaFn[y] * RR'[y] +
              RR[y] / deltaFn[y] * VFn[y],
            RR[y1] == bcR0,
            RR'[y1] == bcdR0
          }, RR, {y, Min[y1, y2], Max[y1, y2]},
            MaxSteps -> Infinity, WorkingPrecision -> wp,
            Method -> "StiffnessSwitching"];

          If[Head[sol] === NDSolve, $Failed, RR /. sol[[1]]]
        ];

        (* Horizontal ODE: d²R/dx² = Q/Δ + 2(r-M)/Δ dR/dx - R/Δ × V *)
        solveHorizontal[y0_, xRange_, QInterp_, bcR0_, bcdR0_] := Module[
          {x1, x2, sol, y0p = SetPrecision[y0, wp]},
          {x1, x2} = {SetPrecision[xRange[[1]], wp], SetPrecision[xRange[[2]], wp]};

          Module[{deltaFn, VFn},
            deltaFn[x_?NumericQ] := Module[{r = x + I y0p}, r^2 - 2 M r + a^2];
            VFn[x_?NumericQ] := Module[{r = x + I y0p, dd, kq},
              dd = r^2 - 2 M r + a^2;
              kq = (r^2 + a^2) omegaQ - a mQ;
              (kq^2 - 4 I kq (r - M)) / dd - 8 I omegaQ r + lambdaQ
            ];

            sol = NDSolve[{
              RR''[x] == QInterp[x] / deltaFn[x] +
                2 (x + I y0p - M) / deltaFn[x] * RR'[x] -
                RR[x] / deltaFn[x] * VFn[x],
              RR[x1] == bcR0,
              RR'[x1] == bcdR0
            }, RR, {x, Min[x1, x2], Max[x1, x2]},
              MaxSteps -> Infinity, WorkingPrecision -> wp,
              Method -> "StiffnessSwitching"];

            If[Head[sol] === NDSolve, $Failed, RR /. sol[[1]]]
          ]
        ];

        rA = SetPrecision[xR, wp] + I SetPrecision[yMax, wp];
        rB = SetPrecision[xL, wp] + I SetPrecision[yMax, wp];

        (* Boundary conditions at "a" (right, y=yMax): R = E * g(r) *)
        Module[{xQa, dxQa, gRa, dgRa, deltaA, ddeltaA},
          xQa = computeXQ[rA, omegaL, mL, a];
          dxQa = computeXQDeriv[rA, omegaL, mL, a];
          deltaA = rA^2 - 2 M rA + a^2;
          gRa = (rA - rp) deltaA xQa;
          dgRa = deltaA xQa + (rA - rp) (2 rA - 2 M) xQa +
                 (rA - rp) deltaA dxQa;

          bcR = (1 + aQval/rA) gRa;
          bcdR = I ((1 + aQval/rA) dgRa + (-aQval/rA^2) gRa);
        ];

        Module[{xQb, dxQb, gRb, dgRb, deltaB},
          xQb = computeXQ[rB, omegaL, mL, a];
          dxQb = computeXQDeriv[rB, omegaL, mL, a];
          deltaB = rB^2 - 2 M rB + a^2;
          gRb = (rB - rp) deltaB xQb;
          dgRb = deltaB xQb + (rB - rp) (2 rB - 2 M) xQb +
                 (rB - rp) deltaB dxQb;

          bcL = (1 + aQval/rB) gRb;
          bcdL = I ((1 + aQval/rB) dgRb + (-aQval/rB^2) gRb);
        ];

        If[verbose, Print["  BC at a: R = ", bcR, ", dR/dy = ", bcdR]];
        If[verbose, Print["  BC at b: R = ", bcL, ", dR/dy = ", bcdL]];

        (* === Path A: from "a" downward === *)
        (* A1: Right vertical from y=yMax to y=yBot *)
        homSolRight = solveVertical[xR, {yMax, yBot},
          Function[y, 0], bcR, bcdR];
        partSolRight = solveVertical[xR, {yMax, yBot},
          QRightInterp, 0, 0];

        If[homSolRight === $Failed || partSolRight === $Failed,
          Print["ERROR: Right vertical NDSolve failed"];
          Return[$Failed]];

        homEndR = {homSolRight[yBot], homSolRight'[yBot]};
        partEndR = {partSolRight[yBot], partSolRight'[yBot]};

        (* Convert dR/dy to dR/dx at the corner *)
        (* dR/dx = -i dR/dy (since dr = dx on horiz, dr = i dy on vert) *)
        Module[{hR0, hRp0, pR0, pRp0},
          hR0 = homEndR[[1]];
          hRp0 = -I homEndR[[2]];
          pR0 = partEndR[[1]];
          pRp0 = -I partEndR[[2]];

          (* A2: Bottom horizontal from x=xR to x=xL *)
          homSolBottom = solveHorizontal[yBot, {xR, xL},
            Function[x, 0], hR0, hRp0];
          partSolBottom = solveHorizontal[yBot, {xR, xL},
            QBottomInterp, pR0, pRp0];

          If[homSolBottom === $Failed || partSolBottom === $Failed,
            Print["ERROR: Bottom horizontal NDSolve failed"];
            Return[$Failed]];

          homEndB = {homSolBottom[xL], homSolBottom'[xL]};
          partEndB = {partSolBottom[xL], partSolBottom'[xL]};
        ];

        (* Convert dR/dx to dR/dy at the corner *)
        matchHomR = homEndB[[1]];
        matchHomRp = I homEndB[[2]];
        matchPartR = partEndB[[1]];
        matchPartRp = I partEndB[[2]];

        If[verbose, Print["  Path A at matching: R_hom = ", matchHomR,
          ", R_part = ", matchPartR]];

        (* === Path B: from "b" downward === *)
        homSolLeft = solveVertical[xL, {yMax, yBot},
          Function[y, 0], bcL, bcdL];
        partSolLeft = solveVertical[xL, {yMax, yBot},
          QLeftInterp, 0, 0];

        If[homSolLeft === $Failed || partSolLeft === $Failed,
          Print["ERROR: Left vertical NDSolve failed"];
          Return[$Failed]];

        matchHomRb = homSolLeft[yBot];
        matchHomRpb = homSolLeft'[yBot];
        matchPartRb = partSolLeft[yBot];
        matchPartRpb = partSolLeft'[yBot];

        If[verbose, Print["  Path B at matching: R_hom = ", matchHomRb,
          ", R_part = ", matchPartRb]];

        (* Step 7: Extract E from matching *)
        If[verbose, Print["Step 7/7: Extracting excitation amplitude E..."]];

        Module[{denomR, denomRp, E1, E2},
          denomR = matchHomR - matchHomRb;
          denomRp = matchHomRp - matchHomRpb;

          E1 = If[Abs[denomR] > 10^-20,
            (matchPartRb - matchPartR) / denomR,
            Indeterminate];
          E2 = If[Abs[denomRp] > 10^-20,
            (matchPartRpb - matchPartRp) / denomRp,
            Indeterminate];

          If[verbose,
            Print["  E from R matching:  ", E1];
            Print["  E from R' matching: ", E2];
            If[NumericQ[E1] && NumericQ[E2],
              Print["  Relative difference: ", Abs[(E1 - E2)/(E1 + E2) * 2]]
            ];
          ];

          Eval = If[NumericQ[E1] && NumericQ[E2],
            (E1 + E2) / 2,
            If[NumericQ[E1], E1, E2]
          ];
        ];

        If[verbose, Print["  Final E = ", Eval]];
        Eval
      ]
    ]
  ]
];

(* ================================================================ *)
(* Main API: Excitation factor M_h^SpEC                             *)
(* M_h^SpEC = E / (2 omega_L^6 (Sum a_n)^2)                       *)
(* ================================================================ *)

SecondOrderExcitationFactor[lL_Integer, mL_Integer, nL_Integer:0, lQ_Integer, a_?NumericQ,
  opts:OptionsPattern[ContourSolve]] := Module[
  {Eval, omegaL, qnmDataL, aCoeffs, sumAn, MhSpEC, lambdaL},

  (* Input validation *)
  If[a < 0 || a >= 1,
    Print["ERROR: Spin parameter a must be in [0,1). Got a=", a];
    Return[$Failed]];
  If[lL < 2 || Abs[mL] > lL,
    Print["ERROR: Invalid parent mode (l=", lL, ", m=", mL, ")"];
    Return[$Failed]];
  If[lQ < 2,
    Print["ERROR: Child mode l_Q must be >= 2. Got l_Q=", lQ];
    Return[$Failed]];

  If[OptionValue["OmegaHP"] =!= Automatic,
    omegaL = OptionValue["OmegaHP"];
    lambdaL = If[OptionValue["LambdaHP"] =!= Automatic,
      OptionValue["LambdaHP"],
      N[lL(lL + 1) - 2(2 + 1)]];
  ,
    qnmDataL = KerrQNMData[2, lL, mL, a, nL];
    omegaL = qnmDataL["omega"];
    lambdaL = qnmDataL["Alm"];
  ];

  If[!NumericQ[omegaL],
    Print["ERROR: QNM frequency computation failed"];
    Return[$Failed]];

  Eval = ContourSolve[lL, mL, lQ, a, opts];

  If[Eval === $Failed || !NumericQ[Eval],
    Print["ERROR: Contour solve failed"];
    Return[$Failed]];

  Module[{wpNorm = OptionValue["WorkingPrecision"], lvrCoeffs},
    lvrCoeffs = highPrecLeaverCoeffs[2, omegaL, mL, a, lambdaL, 300, wpNorm];
    sumAn = Total[lvrCoeffs];
  ];

  MhSpEC = Eval / (2 omegaL^6 sumAn^2);

  <|
    "MhSpEC" -> MhSpEC,
    "Amplitude" -> Abs[MhSpEC],
    "Phase" -> Arg[MhSpEC],
    "E" -> Eval,
    "omegaL" -> omegaL,
    "omegaQ" -> 2 omegaL,
    "lambdaL" -> lambdaL,
    "sumAn" -> sumAn,
    "lL" -> lL, "mL" -> mL, "nL" -> nL, "lQ" -> lQ, "a" -> a
  |>
];

End[];

EndPackage[];
