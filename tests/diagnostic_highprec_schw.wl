(* High-precision contour solver test for Schwarzschild *)
(* Uses WorkingPrecision = 100 to handle exponential growth *)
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

Module[{lL = 2, mL = 2, lQ = 4, a = 0, nOvt = 0,
        sP = 2, sC = -2,
        qnmData, omegaL, lambdaL, omegaQ, mQ = 4, lambdaQ,
        xR = 3, xL = 1, yMax = -100, yBot = -5,
        wp = 100, rp = 2, rm = 0, sigP,
        nPtsV = 200, nPtsH = 80,
        R1RightSol, R1BottomSol, R1LeftSol,
        rightYgrid, bottomXgrid, leftYgrid,
        QRight, QBottom, QLeft},

  qnmData = KerrQNM`KerrQNMData[sP, lL, mL, a, nOvt];
  omegaL = SetPrecision[qnmData["omega"], wp];
  lambdaL = SetPrecision[qnmData["Alm"], wp];
  omegaQ = 2 omegaL;
  lambdaQ = SetPrecision[lQ(lQ + 1) - sC(sC + 1), wp];
  sigP = 2 omegaL;

  Print["omega_L = ", N[omegaL, 20]];
  Print["lambda_Q = ", N[lambdaQ, 20]];
  Print["Working precision = ", wp];

  (* Step 1: Solve first-order ODE along contour at high precision *)
  Print["\n=== Step 1: First-order ODE ==="];
  Module[{R1bc, R1pbc, RRp1, s1c = -(sP + 1)},

    RRp1 = SecondOrderSolver`Private`LeaverSeriesComplex[
      sP, omegaL, mL, a, lambdaL, SetPrecision[xR + I yMax, wp], 200];
    R1bc = SetPrecision[RRp1[[1]], wp];
    R1pbc = SetPrecision[RRp1[[2]], wp];
    Print["IC: |R1| = ", Abs[N[R1bc]]];

    (* Right vertical *)
    Module[{deltaFn, VFn, sol},
      deltaFn[y_?NumericQ] := Module[{r = xR + I y}, r^2 - 2 r];
      VFn[y_?NumericQ] := Module[{r = xR + I y, dd, kk},
        dd = r^2 - 2 r;
        kk = r^2 omegaL;
        (kk^2 + 2 I sP (r - 1) kk)/dd + 4 I sP omegaL r + lambdaL
      ];
      sol = NDSolve[{
        RR1''[y] == I s1c (2(xR + I y) - 2)/deltaFn[y] * RR1'[y] +
          RR1[y]/deltaFn[y] * VFn[y],
        RR1[yMax] == R1bc,
        RR1'[yMax] == I R1pbc
      }, RR1, {y, yBot - 1, yMax + 1},
        MaxSteps -> 500000, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];
      R1RightSol = RR1 /. sol[[1]];
    ];
    Print["  Right vertical done. |R1(yBot)| = ", Abs[N[R1RightSol[yBot]]]];

    (* Horizontal *)
    Module[{R1h0, R1hp0, deltaFn, VFn, sol},
      R1h0 = R1RightSol[yBot];
      R1hp0 = -I R1RightSol'[yBot];
      deltaFn[x_?NumericQ] := Module[{r = x + I yBot}, r^2 - 2 r];
      VFn[x_?NumericQ] := Module[{r = x + I yBot, dd, kk},
        dd = r^2 - 2 r;
        kk = r^2 omegaL;
        (kk^2 + 2 I sP (r - 1) kk)/dd + 4 I sP omegaL r + lambdaL
      ];
      sol = NDSolve[{
        RR1''[x] == s1c (2(x + I yBot) - 2)/deltaFn[x] * RR1'[x] -
          RR1[x]/deltaFn[x] * VFn[x],
        RR1[xR] == R1h0,
        RR1'[xR] == R1hp0
      }, RR1, {x, xL - 1, xR + 1},
        MaxSteps -> 500000, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];
      R1BottomSol = RR1 /. sol[[1]];
    ];
    Print["  Horizontal done. |R1(xL)| = ", Abs[N[R1BottomSol[xL]]]];

    (* Left vertical *)
    Module[{R1v0, R1vp0, deltaFn, VFn, sol},
      R1v0 = R1BottomSol[xL];
      R1vp0 = I R1BottomSol'[xL];
      deltaFn[y_?NumericQ] := Module[{r = xL + I y}, r^2 - 2 r];
      VFn[y_?NumericQ] := Module[{r = xL + I y, dd, kk},
        dd = r^2 - 2 r;
        kk = r^2 omegaL;
        (kk^2 + 2 I sP (r - 1) kk)/dd + 4 I sP omegaL r + lambdaL
      ];
      sol = NDSolve[{
        RR1''[y] == I s1c (2(xL + I y) - 2)/deltaFn[y] * RR1'[y] +
          RR1[y]/deltaFn[y] * VFn[y],
        RR1[yBot] == R1v0,
        RR1'[yBot] == R1vp0
      }, RR1, {y, yBot - 1, yMax + 1},
        MaxSteps -> 500000, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];
      R1LeftSol = RR1 /. sol[[1]];
    ];
    Print["  Left vertical done. |R1(yMax)| = ", Abs[N[R1LeftSol[yMax]]]];
  ];

  (* Step 2: Compute Q along contour *)
  Print["\n=== Step 2: Computing Q(r) ==="];
  rightYgrid = Table[SetPrecision[yBot + (yMax - yBot) j / nPtsV, wp],
    {j, nPtsV, 0, -1}];
  bottomXgrid = Table[SetPrecision[xR + (xL - xR) j / nPtsH, wp],
    {j, 0, nPtsH}];
  leftYgrid = Table[SetPrecision[yBot + (yMax - yBot) j / nPtsV, wp],
    {j, 0, nPtsV}];

  QRight = Table[
    SecondOrderSolver`Private`SourceQAtContourPoint[
      lL, mL, lQ, a, nOvt, R1RightSol, rightYgrid[[i]], xR, True],
    {i, Length[rightYgrid]}];
  Print["  Right Q done. |Q| range: ", Min[Abs /@ QRight], " to ",
    Max[Abs /@ QRight]];

  QBottom = Table[
    SecondOrderSolver`Private`SourceQAtContourPoint[
      lL, mL, lQ, a, nOvt, R1BottomSol, bottomXgrid[[i]], yBot, False],
    {i, Length[bottomXgrid]}];
  Print["  Bottom Q done. |Q| range: ", Min[Abs /@ QBottom], " to ",
    Max[Abs /@ QBottom]];

  QLeft = Table[
    SecondOrderSolver`Private`SourceQAtContourPoint[
      lL, mL, lQ, a, nOvt, R1LeftSol, leftYgrid[[i]], xL, True],
    {i, Length[leftYgrid]}];
  Print["  Left Q done. |Q| range: ", Min[Abs /@ QLeft], " to ",
    Max[Abs /@ QLeft]];

  (* Step 3: Solve second-order ODE *)
  Print["\n=== Step 3: Solving second-order ODE ==="];
  Module[{QRInterp, QBInterp, QLInterp,
          bcR, bcdR, bcL, bcdL, aQval,
          rA, rB, xQa, dxQa, xQb, dxQb,
          homR, partR, homL, partL,
          matchHR, matchHRp, matchPR, matchPRp,
          matchHL, matchHLp, matchPL, matchPLp,
          E1, E2, Eval},

    QRInterp = Interpolation[Transpose[{rightYgrid, QRight}],
      InterpolationOrder -> 3];
    QBInterp = Interpolation[Transpose[{N[bottomXgrid, wp], QBottom}],
      InterpolationOrder -> 3];
    QLInterp = Interpolation[Transpose[{leftYgrid, QLeft}],
      InterpolationOrder -> 3];

    rA = SetPrecision[xR + I yMax, wp];
    rB = SetPrecision[xL + I yMax, wp];
    aQval = 2 + rp + I lambdaQ / (2 omegaQ) - 8 I rp omegaL;
    Print["  a_Q = ", N[aQval, 15]];

    (* BC at a *)
    Module[{xQ, dxQ, gR, dgR, deltaA},
      xQ = SecondOrderSolver`Private`computeXQ[rA, omegaL, mL, a];
      dxQ = SecondOrderSolver`Private`computeXQDeriv[rA, omegaL, mL, a];
      deltaA = rA^2 - 2 rA;
      gR = (rA - rp) deltaA xQ;
      dgR = deltaA xQ + (rA - rp)(2 rA - 2) xQ + (rA - rp) deltaA dxQ;
      bcR = SetPrecision[(1 + aQval/rA) gR, wp];
      bcdR = SetPrecision[I ((1 + aQval/rA) dgR + (-aQval/rA^2) gR), wp];
    ];
    Print["  BC at a: |R| = ", Abs[N[bcR]]];

    Module[{xQ, dxQ, gR, dgR, deltaB},
      xQ = SecondOrderSolver`Private`computeXQ[rB, omegaL, mL, a];
      dxQ = SecondOrderSolver`Private`computeXQDeriv[rB, omegaL, mL, a];
      deltaB = rB^2 - 2 rB;
      gR = (rB - rp) deltaB xQ;
      dgR = deltaB xQ + (rB - rp)(2 rB - 2) xQ + (rB - rp) deltaB dxQ;
      bcL = SetPrecision[(1 + aQval/rB) gR, wp];
      bcdL = SetPrecision[I ((1 + aQval/rB) dgR + (-aQval/rB^2) gR), wp];
    ];
    Print["  BC at b: |R| = ", Abs[N[bcL]]];

    (* Solve on right vertical *)
    Module[{deltaFn, VFn, solH, solP},
      deltaFn[y_?NumericQ] := Module[{r = xR + I y}, r^2 - 2 r];
      VFn[y_?NumericQ] := Module[{r = xR + I y, dd, kq},
        dd = r^2 - 2 r;
        kq = (r^2) omegaQ;
        (kq^2 - 4 I kq (r - 1))/dd - 8 I omegaQ r + lambdaQ
      ];

      solH = NDSolve[{
        RR''[y] == -0/deltaFn[y] + 2 I (xR + I y - 1)/deltaFn[y] RR'[y] +
          RR[y]/deltaFn[y] VFn[y],
        RR[yMax] == bcR, RR'[yMax] == bcdR
      }, RR, {y, yBot, yMax},
        MaxSteps -> 500000, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];
      homR = RR /. solH[[1]];

      solP = NDSolve[{
        RR''[y] == -QRInterp[y]/deltaFn[y] + 2 I (xR + I y - 1)/deltaFn[y] RR'[y] +
          RR[y]/deltaFn[y] VFn[y],
        RR[yMax] == 0, RR'[yMax] == 0
      }, RR, {y, yBot, yMax},
        MaxSteps -> 500000, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];
      partR = RR /. solP[[1]];
    ];
    Print["  Right: |hom(yBot)|=", Abs[N[homR[yBot]]],
      " |part(yBot)|=", Abs[N[partR[yBot]]]];

    (* Transition right->horizontal *)
    Module[{hR0, hRp0, pR0, pRp0, deltaFn, VFn, solH, solP,
            homB, partB},
      hR0 = homR[yBot]; hRp0 = -I homR'[yBot];
      pR0 = partR[yBot]; pRp0 = -I partR'[yBot];

      deltaFn[x_?NumericQ] := Module[{r = x + I yBot}, r^2 - 2 r];
      VFn[x_?NumericQ] := Module[{r = x + I yBot, dd, kq},
        dd = r^2 - 2 r;
        kq = r^2 omegaQ;
        (kq^2 - 4 I kq (r - 1))/dd - 8 I omegaQ r + lambdaQ
      ];

      solH = NDSolve[{
        RR''[x] == 0/deltaFn[x] + 2(x + I yBot - 1)/deltaFn[x] RR'[x] -
          RR[x]/deltaFn[x] VFn[x],
        RR[xR] == hR0, RR'[xR] == hRp0
      }, RR, {x, xL, xR},
        MaxSteps -> 500000, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];
      homB = RR /. solH[[1]];

      solP = NDSolve[{
        RR''[x] == QBInterp[x]/deltaFn[x] + 2(x + I yBot - 1)/deltaFn[x] RR'[x] -
          RR[x]/deltaFn[x] VFn[x],
        RR[xR] == pR0, RR'[xR] == pRp0
      }, RR, {x, xL, xR},
        MaxSteps -> 500000, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];
      partB = RR /. solP[[1]];

      matchHR = homB[xL]; matchHRp = I homB'[xL];
      matchPR = partB[xL]; matchPRp = I partB'[xL];
    ];
    Print["  Path A at match: |hom|=", Abs[N[matchHR]],
      " |part|=", Abs[N[matchPR]]];

    (* Solve on left vertical *)
    Module[{deltaFn, VFn, solH, solP},
      deltaFn[y_?NumericQ] := Module[{r = xL + I y}, r^2 - 2 r];
      VFn[y_?NumericQ] := Module[{r = xL + I y, dd, kq},
        dd = r^2 - 2 r;
        kq = r^2 omegaQ;
        (kq^2 - 4 I kq (r - 1))/dd - 8 I omegaQ r + lambdaQ
      ];

      solH = NDSolve[{
        RR''[y] == 2 I (xL + I y - 1)/deltaFn[y] RR'[y] +
          RR[y]/deltaFn[y] VFn[y],
        RR[yMax] == bcL, RR'[yMax] == bcdL
      }, RR, {y, yBot, yMax},
        MaxSteps -> 500000, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];
      homL = RR /. solH[[1]];

      solP = NDSolve[{
        RR''[y] == -QLInterp[y]/deltaFn[y] + 2 I (xL + I y - 1)/deltaFn[y] RR'[y] +
          RR[y]/deltaFn[y] VFn[y],
        RR[yMax] == 0, RR'[yMax] == 0
      }, RR, {y, yBot, yMax},
        MaxSteps -> 500000, WorkingPrecision -> wp,
        Method -> "StiffnessSwitching"];
      partL = RR /. solP[[1]];
    ];
    matchHL = homL[yBot]; matchHLp = homL'[yBot];
    matchPL = partL[yBot]; matchPLp = partL'[yBot];
    Print["  Path B at match: |hom|=", Abs[N[matchHL]],
      " |part|=", Abs[N[matchPL]]];

    (* Extract E *)
    Print["\n=== Step 4: Extract E ==="];
    E1 = (matchPL - matchPR) / (matchHR - matchHL);
    E2 = (matchPLp - matchPRp) / (matchHRp - matchHLp);
    Print["  E from R:  ", N[E1, 15]];
    Print["  E from R': ", N[E2, 15]];
    Print["  |E1| = ", Abs[N[E1]]];
    Print["  |E2| = ", Abs[N[E2]]];
    Print["  Rel diff: ", Abs[N[(E1 - E2)/(E1 + E2) 2]]];
    Eval = (E1 + E2)/2;

    Module[{aCoeffs, sumAn, MhSpEC},
      aCoeffs = LeaverCoefficients[sP, omegaL, mL, a, lambdaL, 200];
      sumAn = Total[aCoeffs];
      MhSpEC = Eval / (2 omegaL^6 sumAn^2);
      Print["\n  Sum a_n = ", N[sumAn, 15]];
      Print["  E = ", N[Eval, 15]];
      Print["  M_h^SpEC = ", N[MhSpEC, 15]];
      Print["  |M_h^SpEC| = ", Abs[N[MhSpEC]]];
      Print["  Arg(M_h^SpEC) = ", Arg[N[MhSpEC]]];
      Print["  TARGET: |M_h^SpEC| ≈ 0.137"];
    ];
  ];
];

Print["=== Done ==="];
