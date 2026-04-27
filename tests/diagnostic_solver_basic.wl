(* Diagnostic: Test SecondOrderSolver.wl building blocks *)

$projectRoot = DirectoryName[DirectoryName[FindFile["KerrGeometry`"]]];
If[!DirectoryQ[$projectRoot],
  $projectRoot = "/Users/bytedance/nonlinear_Teukolsky"];
SetDirectory[$projectRoot];

Get["packages/KerrGeometry.wl"];
Get["packages/NewmanPenrose.wl"];
Get["packages/TeukolskyEquation.wl"];
Get["packages/SpinWeightedHarmonics.wl"];
Get["packages/TeukolskyRadial.wl"];
Get["packages/KerrQNM.wl"];
Get["packages/ModeCoupling.wl"];
Get["packages/SourceTerm.wl"];
Get["packages/SecondOrderSolver.wl"];

Print["=== Test 1: LeaverSeriesComplex at REAL r ==="];
Print["Compare with NDSolve-based LeaverRadialFunction"];

Module[{s = 2, omega, lambda, m = 2, a = 0, l = 2, r = 5.0,
        qnm, Rndsolve, RRpleaver},
  qnm = KerrQNMData[s, l, m, a, 0];
  omega = qnm["omega"];
  lambda = qnm["Alm"];
  
  Rndsolve = LeaverRadialFunction[s, omega, m, a, lambda, r];
  RRpleaver = LeaverSeriesComplex[s, omega, m, a, lambda, r, 150];
  
  Print["  omega = ", omega];
  Print["  R_NDSolve(5) = ", Rndsolve];
  Print["  R_Leaver(5)  = ", RRpleaver[[1]]];
  Print["  R'_Leaver(5) = ", RRpleaver[[2]]];
  Print["  Ratio R_NDSolve/R_Leaver = ", Rndsolve / RRpleaver[[1]]];
];

Print["\n=== Test 2: LeaverSeriesComplex at COMPLEX r ==="];
Print["Verify the series evaluates without errors"];

Module[{s = 2, omega, lambda, m = 2, a = 0, l = 2,
        qnm, rComplex, RRp},
  qnm = KerrQNMData[s, l, m, a, 0];
  omega = qnm["omega"];
  lambda = qnm["Alm"];
  
  Do[
    rComplex = xval + I yval;
    RRp = LeaverSeriesComplex[s, omega, m, a, lambda, rComplex, 150];
    Print["  r = ", rComplex, "  ->  R = ", RRp[[1]], "  R' = ", RRp[[2]]];
  , {xval, {3, 1}}, {yval, {-5, -50, -100}}];
];

Print["\n=== Test 3: DdagArrayComplex at REAL r ==="];
Print["Compare with StableDdagArray"];

Module[{s = 2, omega, lambda, m = 2, a = 0, l = 2, r = 5.0,
        qnm, ddagNDSolve, ddagLeaver},
  qnm = KerrQNMData[s, l, m, a, 0];
  omega = qnm["omega"];
  lambda = qnm["Alm"];
  
  ddagNDSolve = StableDdagArray[4, s, omega, m, a, lambda, r, 100];
  ddagLeaver = DdagArrayComplex[4, s, omega, m, a, lambda, r, 150];
  
  Do[
    Module[{rel = If[Abs[ddagNDSolve[[i]]] > 0,
      Abs[(ddagLeaver[[i]] - ddagNDSolve[[i]]) / ddagNDSolve[[i]]], 0]},
      Print["  D†^", i-1, ": NDSolve = ", ddagNDSolve[[i]],
            ", Leaver = ", ddagLeaver[[i]], ", RelErr = ", rel]
    ];
  , {i, 1, 5}];
];

Print["\n=== Test 4: SourceQComplex at REAL r ==="];
Print["Compare with ProjectedSource"];

Module[{lL = 2, mL = 2, lQ = 4, a = 0, r = 5.0,
        Qproj, Qcomplex},
  Qproj = Quiet[ProjectedSource[lL, mL, lQ, a, r]];
  Qcomplex = Quiet[SourceQComplex[lL, mL, lQ, a, r]];
  
  Print["  Q_ProjectedSource = ", Qproj];
  Print["  Q_SourceQComplex  = ", Qcomplex];
  If[NumericQ[Qproj] && NumericQ[Qcomplex],
    Print["  Ratio = ", Qcomplex / Qproj]
  ];
];

Print["\n=== Test 5: SourceQComplex at COMPLEX r ==="];
Module[{lL = 2, mL = 2, lQ = 4, a = 0,
        rComplex, Qval},
  Do[
    rComplex = xval + I yval;
    Qval = Quiet[SourceQComplex[lL, mL, lQ, a, rComplex]];
    Print["  Q(", rComplex, ") = ", Qval];
  , {xval, {3, 1}}, {yval, {-5, -50}}];
];

Print["\n=== Test 6: Boundary condition function X_Q ==="];
Module[{omega, m = 2, a = 0, l = 2, qnm,
        rRight, rLeft, xQ, dxQ},
  qnm = KerrQNMData[2, l, m, a, 0];
  omega = qnm["omega"];
  
  rRight = 3 + 100 I;
  xQ = SecondOrderSolver`Private`computeXQ[rRight, omega, m, a];
  dxQ = SecondOrderSolver`Private`computeXQDeriv[rRight, omega, m, a];
  Print["  X_Q at r=3+100i: ", xQ];
  Print["  |X_Q|:           ", Abs[xQ]];
  Print["  dX_Q/dr:         ", dxQ];
  
  rLeft = 1 + 100 I;
  xQ = SecondOrderSolver`Private`computeXQ[rLeft, omega, m, a];
  Print["  X_Q at r=1+100i: ", xQ];
  Print["  |X_Q|:           ", Abs[xQ]];
];

Print["\nDone."];
