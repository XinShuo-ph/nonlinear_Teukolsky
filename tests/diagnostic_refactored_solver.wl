(* Diagnostic test for refactored ContourSolve *)
(* Tests: 1) computeDdagAlongContour vs StableDdagArray *)
(*        2) Full ContourSolve for Schwarzschild *)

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

Print["=== TEST 1: computeDdagAlongContour vs StableDdagArray ==="];
Module[{s = 2, l = 2, m = 2, a = 0, nOvt = 0,
        qnmData, omega, lambda, rTest = 5.0,
        dArrReal, R1Sol, dArrContour},

  qnmData = KerrQNM`KerrQNMData[s, l, m, a, nOvt];
  omega = qnmData["omega"];
  lambda = qnmData["Alm"];
  Print["omega = ", omega, ", lambda = ", lambda];

  dArrReal = StableDdagArray[6, s, omega, m, a, lambda, rTest, 100];
  Print["StableDdagArray at r=5 (real axis):"];
  Do[Print["  D†^", n, " R = ", dArrReal[[n + 1]]], {n, 0, 6}];

  R1Sol = TeukolskyRadial`Private`getRadialSolution[s, omega, m, a, lambda];

  dArrContour = SecondOrderSolver`Private`computeDdagAlongContour[
    6, s, omega, m, a, lambda, R1Sol, rTest, 0.0, False];
  Print["\ncomputeDdagAlongContour at r=5 (horizontal, y=0):"];
  Do[Print["  D†^", n, " R = ", dArrContour[[n + 1]]], {n, 0, 6}];

  Print["\nRatios (contour/real):"];
  Do[
    If[Abs[dArrReal[[n + 1]]] > 10^-20,
      Print["  n=", n, ": ", dArrContour[[n + 1]] / dArrReal[[n + 1]]],
      Print["  n=", n, ": real value too small"]
    ],
  {n, 0, 6}];
];

Print["\n=== TEST 2: Q(r) comparison at real r=5 ==="];
Module[{lL = 2, mL = 2, lQ = 4, a = 0, nOvt = 0,
        QReal, R1Sol, QContour, qnmData, omega, lambda},

  qnmData = KerrQNM`KerrQNMData[2, lL, mL, a, nOvt];
  omega = qnmData["omega"];
  lambda = qnmData["Alm"];

  R1Sol = TeukolskyRadial`Private`getRadialSolution[2, omega, mL, a, lambda];

  QReal = SourceTerm`ProjectedSource[lL, mL, lQ, a, 5.0, nOvt];
  QContour = SecondOrderSolver`Private`SourceQAtContourPoint[
    lL, mL, lQ, a, nOvt, R1Sol, 5.0, 0.0, False];

  Print["ProjectedSource at r=5: ", QReal];
  Print["SourceQAtContourPoint at r=5: ", QContour];
  If[Abs[QReal] > 10^-20,
    Print["Ratio: ", QContour / QReal],
    Print["QReal too small for ratio"]
  ];
];

Print["\n=== TEST 3: Full Schwarzschild ContourSolve ==="];
Module[{result},
  result = ContourSolve[2, 2, 4, 0,
    "NOvertone" -> 0,
    "YMax" -> 100,
    "YBottom" -> -5,
    "XRight" -> 3,
    "XLeft" -> 1,
    "Verbose" -> True];

  Print["\nContourSolve result:"];
  Print["  E = ", result];
  Print["  |E| = ", Abs[result]];

  Module[{omegaL, qnmDataL, lambdaL, aCoeffs, sumAn, MhSpEC,
          rp = 2, lambdaQ = 18, omegaQ},
    qnmDataL = KerrQNM`KerrQNMData[2, 2, 2, 0, 0];
    omegaL = qnmDataL["omega"];
    omegaQ = 2 omegaL;
    aCoeffs = LeaverCoefficients[2, omegaL, 2, 0, qnmDataL["Alm"], 200];
    sumAn = Total[aCoeffs];

    MhSpEC = result / (2 omegaL^6 sumAn^2);

    Print["  omega_L = ", omegaL];
    Print["  Sum a_n = ", sumAn];
    Print["  M_h^SpEC = ", MhSpEC];
    Print["  |M_h^SpEC| = ", Abs[MhSpEC]];
    Print["  Arg(M_h^SpEC) = ", Arg[MhSpEC]];
    Print["  Target: |M_h^SpEC| ≈ 0.137"];
  ];
];

Print["=== All diagnostics complete ==="];
