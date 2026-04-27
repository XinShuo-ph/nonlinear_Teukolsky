(* Symbolic verification of D†₂ⁿR *)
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
        Rsol, Rval, Rpval, Rppval,
        dArrStable, dArrContour},

  qnmData = KerrQNM`KerrQNMData[s, l, m, a, nOvt];
  omega = qnmData["omega"];
  lambda = qnmData["Alm"];
  Print["omega=", omega, " lambda=", lambda];

  Rsol = TeukolskyRadial`Private`getRadialSolution[s, omega, m, a, lambda];
  Rval = N[Rsol[5.0]];
  Rpval = N[Rsol'[5.0]];

  (* Direct symbolic D†₂R = R' + P₂R *)
  Module[{K, delta, P2, ddR},
    delta = rTest^2 - 2 rTest;
    K = omega rTest^2;
    P2 = I K/delta + 4 (rTest - 1)/delta;

    Print["\nP₂ at r=5: ", P2];

    Print["\nD†₂⁰R = R = ", Rval];
    Print["D†₂¹R = R' + P₂R = ", Rpval + P2 Rval];

    ddR = -(s + 1) (2 rTest - 2)/delta Rpval -
      ((K^2 + 2 I s (rTest - 1) K)/delta + 4 I s omega rTest + lambda)/delta Rval;
    Print["R'' (from ODE) = ", ddR];

    Module[{dP2, ddagR, dddagR},
      dP2 = I omega (-2 rTest^2)/delta^2 + (-4 (rTest^2 - 2 rTest + 2))/delta^2;
      Print["P₂' = ", dP2];

      ddagR = Rpval + P2 Rval;
      Print["\nD†₂¹R = ", ddagR];

      dddagR = ddR + dP2 Rval + P2 Rpval;
      Print["d/dr[D†₂R] = R'' + P₂'R + P₂R' = ", dddagR];

      Print["D†₂²R = d/dr[D†₂R] + P₂(D†₂R) = ",
        dddagR + P2 ddagR];
    ];
  ];

  Print["\n--- Now from StableDdagArray[6,...] ---"];
  dArrStable = StableDdagArray[6, s, omega, m, a, lambda, rTest, 100];
  Print["D†₂⁰R = ", dArrStable[[1]]];
  Print["D†₂¹R = ", dArrStable[[2]]];
  Print["D†₂²R = ", dArrStable[[3]]];

  Print["\n--- Now from StableDdagArray[2,...] ---"];
  dArrStable = StableDdagArray[2, s, omega, m, a, lambda, rTest, 100];
  Print["D†₂⁰R = ", dArrStable[[1]]];
  Print["D†₂¹R = ", dArrStable[[2]]];
  Print["D†₂²R = ", dArrStable[[3]]];

  Print["\n--- Now from computeDdagAlongContour ---"];
  dArrContour = SecondOrderSolver`Private`computeDdagAlongContour[
    6, s, omega, m, a, lambda, Rsol, rTest, 0.0, False];
  Print["D†₂⁰R = ", dArrContour[[1]]];
  Print["D†₂¹R = ", dArrContour[[2]]];
  Print["D†₂²R = ", dArrContour[[3]]];

  Print["\n--- Also test DdagChainR ---"];
  Do[
    Print["DdagChainR[", n, "] = ",
      DdagChainR[n, s, omega, m, a, lambda, rTest, 100]],
  {n, 0, 2}];
];
