(* Debug: compare coefficient propagation step by step *)
SetDirectory["/Users/bytedance/nonlinear_Teukolsky"];
Get["packages/KerrGeometry.wl"];
Get["packages/NewmanPenrose.wl"];
Get["packages/TeukolskyEquation.wl"];
Get["packages/TeukolskyRadial.wl"];
Get["packages/SpinWeightedHarmonics.wl"];
Get["packages/ModeCoupling.wl"];
Get["packages/SourceTerm.wl"];
Get["packages/KerrQNM.wl"];
Get["packages/SecondOrderSolver.wl"];

Module[{s = 2, l = 2, m = 2, a = 0, nOvt = 0,
        qnmData, omega, lambda, rTest = 5.0,
        nMaxDeriv = 3, hc = 0.005, halfW, nStencil, centerIdx,
        stencilPts, rStencil, Rsol, Rval, Rpval,
        p2A, alphaA, betaA, p2B, alphaB, betaB,
        cRA, cRpA, cRB, cRpB},

  qnmData = KerrQNM`KerrQNMData[s, l, m, a, nOvt];
  omega = qnmData["omega"];
  lambda = qnmData["Alm"];
  Print["omega = ", omega, ", lambda = ", lambda, ", s = ", s];

  halfW = nMaxDeriv + 3;
  nStencil = 2 halfW + 1;
  centerIdx = halfW + 1;

  stencilPts = Table[rTest + j hc, {j, -halfW, halfW}];
  rStencil = Table[t + I 0.0, {t, stencilPts}];

  Print["Stencil: ", nStencil, " pts, hc=", hc, ", halfW=", halfW];
  Print["Center at idx ", centerIdx, " = r=", stencilPts[[centerIdx]]];

  Rsol = TeukolskyRadial`Private`getRadialSolution[s, omega, m, a, lambda];
  Rval = N[Rsol[SetPrecision[rTest, 30]]];
  Rpval = N[Rsol'[SetPrecision[rTest, 30]]];
  Print["R = ", Rval, ", R' = ", Rpval];

  (* Compute P2, alpha, beta at stencil points using BOTH methods *)
  p2A = alphaA = betaA = Table[0. + 0. I, nStencil];
  p2B = alphaB = betaB = Table[0. + 0. I, nStencil];

  Do[
    Module[{ri, kk, dd, ddp, vv},
      ri = stencilPts[[i]];
      kk = omega (ri^2 + a^2) - a m;
      dd = ri^2 - 2 ri + a^2;
      ddp = 2 ri - 2;
      p2A[[i]] = I kk/dd + 4 (ri - 1)/dd;
      alphaA[[i]] = -(s + 1) ddp / dd;
      vv = (kk^2 + 2 I s (ri - 1) kk)/dd + 4 I s omega ri + lambda;
      betaA[[i]] = -vv/dd;
    ];
  , {i, nStencil}];

  Do[
    Module[{ri, kk, dd, ddp, vv},
      ri = rStencil[[i]];
      kk = omega (ri^2 + a^2) - a m;
      dd = ri^2 - 2 ri + a^2;
      ddp = 2 ri - 2;
      p2B[[i]] = I kk/dd + 4(ri - 1)/dd;
      alphaB[[i]] = -(s + 1) ddp/dd;
      vv = (kk^2 + 2 I s (ri - 1) kk)/dd + 4 I s omega ri + lambda;
      betaB[[i]] = -vv/dd;
    ];
  , {i, nStencil}];

  Print["\nCenter values comparison (real vs complex stencil):"];
  Print["p2  real: ", p2A[[centerIdx]], " complex: ", p2B[[centerIdx]]];
  Print["alpha real: ", alphaA[[centerIdx]], " complex: ", alphaB[[centerIdx]]];
  Print["beta real: ", betaA[[centerIdx]], " complex: ", betaB[[centerIdx]]];
  Print["p2 diff: ", Abs[p2A[[centerIdx]] - p2B[[centerIdx]]]];

  (* Now propagate step by step for BOTH *)
  cRA = Table[1.0 + 0.0 I, nStencil];
  cRpA = Table[0.0 + 0.0 I, nStencil];
  cRB = Table[1.0 + 0.0 I, nStencil];
  cRpB = Table[0.0 + 0.0 I, nStencil];

  Print["\n--- Step 0 ---"];
  Print["D†^0 R (A) = ", cRA[[centerIdx]] Rval + cRpA[[centerIdx]] Rpval];
  Print["D†^0 R (B) = ", cRB[[centerIdx]] Rval + cRpB[[centerIdx]] Rpval];

  Do[
    currentHalfW = halfW + 1 - step;
    Module[{newCRA, newCRpA, newCRB, newCRpB},
      newCRA = Table[0.0 + 0.0 I, nStencil];
      newCRpA = Table[0.0 + 0.0 I, nStencil];
      newCRB = Table[0.0 + 0.0 I, nStencil];
      newCRpB = Table[0.0 + 0.0 I, nStencil];

      Do[
        idx = centerIdx + j;
        Module[{dcR, dcRp},
          dcR = (cRA[[idx + 1]] - cRA[[idx - 1]]) / (2 hc);
          dcRp = (cRpA[[idx + 1]] - cRpA[[idx - 1]]) / (2 hc);
          newCRA[[idx]] = dcR + cRpA[[idx]] betaA[[idx]] + p2A[[idx]] cRA[[idx]];
          newCRpA[[idx]] = cRA[[idx]] + dcRp + cRpA[[idx]] alphaA[[idx]] + p2A[[idx]] cRpA[[idx]];
        ];
      , {j, -(currentHalfW - 1), currentHalfW - 1}];

      Do[
        idx = centerIdx + j;
        Module[{dcRt, dcRpt},
          dcRt = (cRB[[idx + 1]] - cRB[[idx - 1]]) / (2 hc);
          dcRpt = (cRpB[[idx + 1]] - cRpB[[idx - 1]]) / (2 hc);
          newCRB[[idx]] = dcRt + cRpB[[idx]] betaB[[idx]] + p2B[[idx]] cRB[[idx]];
          newCRpB[[idx]] = cRB[[idx]] + dcRpt + cRpB[[idx]] alphaB[[idx]] + p2B[[idx]] cRpB[[idx]];
        ];
      , {j, -(currentHalfW - 1), currentHalfW - 1}];

      cRA = newCRA; cRpA = newCRpA;
      cRB = newCRB; cRpB = newCRpB;

      Print["\n--- Step ", step, " ---"];
      Print["cR_A[center] = ", cRA[[centerIdx]]];
      Print["cR_B[center] = ", cRB[[centerIdx]]];
      Print["cRp_A[center] = ", cRpA[[centerIdx]]];
      Print["cRp_B[center] = ", cRpB[[centerIdx]]];
      Print["D†^", step, " R (A) = ", cRA[[centerIdx]] Rval + cRpA[[centerIdx]] Rpval];
      Print["D†^", step, " R (B) = ", cRB[[centerIdx]] Rval + cRpB[[centerIdx]] Rpval];

      If[step <= 2,
        Print["cRA at center±1: ", cRA[[centerIdx - 1]], ", ", cRA[[centerIdx + 1]]];
        Print["cRB at center±1: ", cRB[[centerIdx - 1]], ", ", cRB[[centerIdx + 1]]];
      ];
    ];
  , {step, 1, nMaxDeriv}];
];
