(* Diagnostic: check Q(r) magnitudes and R^(1) magnitudes along contour *)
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
        qnmData, omega, lambda, sP = 2,
        xR = 3, xL = 1, yMax = -100.0, yBot = -5.0,
        R1bc, R1pbc, R1RightSol, R1BottomSol, R1LeftSol},

  qnmData = KerrQNM`KerrQNMData[sP, lL, mL, a, nOvt];
  omega = qnmData["omega"];
  lambda = qnmData["Alm"];
  Print["omega = ", omega, " lambda = ", lambda];

  (* Get IC from Leaver series *)
  Module[{RRp},
    RRp = SecondOrderSolver`Private`LeaverSeriesComplex[
      sP, omega, mL, a, lambda, xR + I yMax, 200];
    R1bc = RRp[[1]]; R1pbc = RRp[[2]];
    Print["R^(1) IC at (", xR, ", ", yMax, "): |R|=", Abs[R1bc]];
  ];

  (* Solve first-order along right vertical *)
  Module[{s1c = -(sP + 1), sol,
          deltaFn, VFn},
    deltaFn[y_?NumericQ] := Module[{r = xR + I y}, r^2 - 2 r];
    VFn[y_?NumericQ] := Module[{r = xR + I y, dd, kk},
      dd = r^2 - 2 r;
      kk = r^2 omega;
      (kk^2 + 2 I sP (r - 1) kk)/dd + 4 I sP omega r + lambda
    ];
    sol = NDSolve[{
      RR1''[y] == I s1c (2(xR + I y) - 2)/deltaFn[y] * RR1'[y] +
        RR1[y]/deltaFn[y] * VFn[y],
      RR1[yMax] == R1bc,
      RR1'[yMax] == I R1pbc
    }, RR1, {y, yBot - 0.2, yMax + 0.2},
      MaxSteps -> 200000, Method -> "StiffnessSwitching"];
    R1RightSol = RR1 /. sol[[1]];
  ];

  Print["\n=== R^(1) along RIGHT vertical (x=", xR, ") ==="];
  Do[
    Print["y=", y, " |R|=", Abs[R1RightSol[y]],
      " |R'|=", Abs[-I R1RightSol'[y]]],
  {y, {-100, -80, -60, -40, -20, -10, -5}}];

  (* Transition to horizontal *)
  Module[{s1c = -(sP + 1), R1h0, R1hp0, sol, deltaFn, VFn},
    R1h0 = R1RightSol[yBot];
    R1hp0 = -I R1RightSol'[yBot];

    deltaFn[x_?NumericQ] := Module[{r = x + I yBot}, r^2 - 2 r];
    VFn[x_?NumericQ] := Module[{r = x + I yBot, dd, kk},
      dd = r^2 - 2 r;
      kk = r^2 omega;
      (kk^2 + 2 I sP (r - 1) kk)/dd + 4 I sP omega r + lambda
    ];
    sol = NDSolve[{
      RR1''[x] == -(sP + 1) (2(x + I yBot) - 2)/deltaFn[x] * RR1'[x] -
        RR1[x]/deltaFn[x] * VFn[x],
      RR1[xR] == R1h0,
      RR1'[xR] == R1hp0
    }, RR1, {x, xL - 0.2, xR + 0.2},
      MaxSteps -> 200000, Method -> "StiffnessSwitching"];
    R1BottomSol = RR1 /. sol[[1]];
  ];

  Print["\n=== R^(1) along BOTTOM horizontal (y=", yBot, ") ==="];
  Do[Print["x=", x, " |R|=", Abs[R1BottomSol[x]]],
  {x, {3.0, 2.5, 2.0, 1.5, 1.0}}];

  (* Transition to left vertical *)
  Module[{s1c = -(sP + 1), R1v0, R1vp0, sol, deltaFn, VFn},
    R1v0 = R1BottomSol[xL];
    R1vp0 = I R1BottomSol'[xL];

    deltaFn[y_?NumericQ] := Module[{r = xL + I y}, r^2 - 2 r];
    VFn[y_?NumericQ] := Module[{r = xL + I y, dd, kk},
      dd = r^2 - 2 r;
      kk = r^2 omega;
      (kk^2 + 2 I sP (r - 1) kk)/dd + 4 I sP omega r + lambda
    ];
    sol = NDSolve[{
      RR1''[y] == I s1c (2(xL + I y) - 2)/deltaFn[y] * RR1'[y] +
        RR1[y]/deltaFn[y] * VFn[y],
      RR1[yBot] == R1v0,
      RR1'[yBot] == R1vp0
    }, RR1, {y, yBot - 0.2, yMax + 0.2},
      MaxSteps -> 200000, Method -> "StiffnessSwitching"];
    R1LeftSol = RR1 /. sol[[1]];
  ];

  Print["\n=== R^(1) along LEFT vertical (x=", xL, ") ==="];
  Do[
    Print["y=", y, " |R|=", Abs[R1LeftSol[y]]],
  {y, {-5, -10, -20, -40, -60, -80, -100}}];

  (* Compute Q at key points *)
  Print["\n=== Q(r) at key points ==="];
  Print["Right vertical:"];
  Do[
    Module[{Q},
      Q = SecondOrderSolver`Private`SourceQAtContourPoint[
        lL, mL, lQ, a, nOvt, R1RightSol, y, xR, True];
      Print["  y=", y, " |Q|=", Abs[Q]];
    ],
  {y, {-100, -60, -20, -10, -5}}];

  Print["Bottom horizontal:"];
  Do[
    Module[{Q},
      Q = SecondOrderSolver`Private`SourceQAtContourPoint[
        lL, mL, lQ, a, nOvt, R1BottomSol, x, yBot, False];
      Print["  x=", x, " |Q|=", Abs[Q]];
    ],
  {x, {3, 2, 1}}];

  Print["Left vertical:"];
  Do[
    Module[{Q},
      Q = SecondOrderSolver`Private`SourceQAtContourPoint[
        lL, mL, lQ, a, nOvt, R1LeftSol, y, xL, True];
      Print["  y=", y, " |Q|=", Abs[Q]];
    ],
  {y, {-5, -10, -20, -40, -60, -80, -100}}];
];
