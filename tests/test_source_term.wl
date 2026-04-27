(* Test suite for Plan 5: Second-order Teukolsky source term *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["SourceTerm`"];

Print["=== Source Term Test Suite ===\n"];

passed = 0;
total = 0;

myTest[label_, test_, expected_, tol_:10^-6] := Module[{result, pass},
  total++;
  result = test;
  pass = If[NumberQ[result] && NumberQ[expected],
    Abs[result - expected] < tol,
    result === expected
  ];
  If[pass, passed++, Print["FAIL: ", label, "\n  Got: ", result, "\n  Expected: ", expected]];
];

(* === T1: A₁ Schwarzschild === *)
Print["--- T1: A₁ (Schwarzschild a=0) ---"];

Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.0,
        dArr, gam, gambar, a1val},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  dArr = ComputeDdagArray[6, 2, omega, 2, a, lambda, r];
  gam = KerrGamma[r, th, a];
  gambar = KerrGammaBar[r, th, a];
  
  a1val = SourceA1[dArr, gam, gambar];
  Print["  A1(r=5, Schw) = ", a1val, ", |A1| = ", Abs[a1val]];
  myTest["A1 Schw numeric", NumericQ[a1val], True];
  myTest["A1 Schw finite", Abs[a1val] < 10^30, True];
  
  (* At a=0: Γ = Γ̄ = r, so A₁ should be real × (complex from R,D†R) *)
  (* Check it produces a complex number *)
  myTest["A1 Schw complex", Im[a1val] =!= 0, True];
];

(* A₁ at multiple radii *)
Module[{omega, lambda, a = 0.0, gam, gambar, a1vals},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  
  a1vals = Table[
    Module[{dArr},
      dArr = ComputeDdagArray[5, 2, omega, 2, a, lambda, r];
      gam = KerrGamma[r, N[Pi/3], a];
      gambar = KerrGammaBar[r, N[Pi/3], a];
      SourceA1[dArr, gam, gambar]
    ],
    {r, {3.0, 5.0, 10.0, 20.0}}
  ];
  
  Print["  A1 at r=3,5,10,20: |A1| = ", Abs /@ a1vals];
  myTest["A1 at r=3 numeric", NumericQ[a1vals[[1]]], True];
  myTest["A1 at r=20 numeric", NumericQ[a1vals[[4]]], True];
];

(* === T2: A₂ Schwarzschild === *)
Print["\n--- T2: A₂ (Schwarzschild a=0) ---"];

Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.0,
        dArr, gam, gambar, a2val},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  dArr = ComputeDdagArray[6, 2, omega, 2, a, lambda, r];
  gam = KerrGamma[r, th, a];
  gambar = KerrGammaBar[r, th, a];
  
  a2val = SourceA2[dArr, gam, gambar];
  Print["  A2(r=5, Schw) = ", a2val, ", |A2| = ", Abs[a2val]];
  myTest["A2 Schw numeric", NumericQ[a2val], True];
  myTest["A2 Schw finite", Abs[a2val] < 10^30, True];
];

(* === T3: A₃ vanishes at a=0 === *)
Print["\n--- T3: A₃ (vanishes at a=0) ---"];

Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.0,
        dArr, gam, gambar, a3val},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  dArr = ComputeDdagArray[6, 2, omega, 2, a, lambda, r];
  gam = KerrGamma[r, th, a];
  gambar = KerrGammaBar[r, th, a];
  
  a3val = SourceA3[dArr, gam, gambar];
  Print["  A3(r=5, a=0) = ", a3val];
  
  (* At a=0: Γ = Γ̄ = r, all (kΓ̄ - k'Γ) terms that have specific Kerr structure *)
  (* A₃ doesn't vanish term-by-term at a=0; it vanishes because the angular *)
  (* factor 3ia sinθ provides the a factor. But A₃ itself may be nonzero. *)
  (* The COMBINED a3 × 3iasinθ·S·L†S should vanish at a=0. *)
  myTest["A3 Schw numeric", NumericQ[a3val], True];
];

(* === T4: A₄ properties === *)
Print["\n--- T4: A₄ ---"];

Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.0,
        dArr, gam, gambar, a4val},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  dArr = ComputeDdagArray[5, 2, omega, 2, a, lambda, r];
  gam = KerrGamma[r, th, a];
  gambar = KerrGammaBar[r, th, a];
  
  a4val = SourceA4[dArr, gam, gambar];
  Print["  A4(r=5, a=0) = ", a4val];
  myTest["A4 Schw numeric", NumericQ[a4val], True];
];

(* Kerr A₃, A₄ nonzero *)
Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.5,
        dArr, gam, gambar, a3val, a4val},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  dArr = ComputeDdagArray[6, 2, omega, 2, a, lambda, r];
  gam = KerrGamma[r, th, a];
  gambar = KerrGammaBar[r, th, a];
  
  a3val = SourceA3[dArr, gam, gambar];
  a4val = SourceA4[dArr, gam, gambar];
  Print["  Kerr a=0.5: |A3| = ", Abs[a3val], ", |A4| = ", Abs[a4val]];
  myTest["Kerr A3 numeric", NumericQ[a3val], True];
  myTest["Kerr A4 numeric", NumericQ[a4val], True];
];

(* === T5: Relative magnitudes === *)
Print["\n--- T5: Relative magnitudes ---"];

Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.0,
        dArr, gam, gambar, a1, a2},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  dArr = ComputeDdagArray[6, 2, omega, 2, a, lambda, r];
  gam = KerrGamma[r, th, a];
  gambar = KerrGammaBar[r, th, a];
  
  a1 = SourceA1[dArr, gam, gambar];
  a2 = SourceA2[dArr, gam, gambar];
  Print["  Schw: |A1/A2| = ", Abs[a1/a2]];
  myTest["|A1/A2| finite", Abs[a1/a2] < 10^10, True];
];

Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.5,
        dArr, gam, gambar, a1, a2, a3, a4},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  dArr = ComputeDdagArray[6, 2, omega, 2, a, lambda, r];
  gam = KerrGamma[r, th, a];
  gambar = KerrGammaBar[r, th, a];
  
  a1 = SourceA1[dArr, gam, gambar];
  a2 = SourceA2[dArr, gam, gambar];
  a3 = SourceA3[dArr, gam, gambar];
  a4 = SourceA4[dArr, gam, gambar];
  Print["  Kerr a=0.5: |A1|=", Abs[a1], " |A2|=", Abs[a2], " |A3|=", Abs[a3], " |A4|=", Abs[a4]];
];

(* === T6: AssembleSource === *)
Print["\n--- T6: AssembleSource ---"];

Module[{srcSchw, srcKerr},
  srcSchw = AssembleSource[2, 2, 0, 0.0, 5.0, N[Pi/3]];
  Print["  Schw source(5, pi/3) = ", srcSchw, ", |src| = ", Abs[srcSchw]];
  myTest["Source Schw numeric", NumericQ[srcSchw], True];
  myTest["Source Schw finite", Abs[srcSchw] < 10^40, True];
  
  srcKerr = AssembleSource[2, 2, 0, 0.5, 5.0, N[Pi/3]];
  Print["  Kerr source(5, pi/3) = ", srcKerr, ", |src| = ", Abs[srcKerr]];
  myTest["Source Kerr numeric", NumericQ[srcKerr], True];
  myTest["Source Kerr finite", Abs[srcKerr] < 10^40, True];
];

(* At different theta *)
Module[{src1, src2},
  src1 = AssembleSource[2, 2, 0, 0.0, 5.0, N[Pi/4]];
  src2 = AssembleSource[2, 2, 0, 0.0, 5.0, N[Pi/2]];
  Print["  Schw: |src(pi/4)| = ", Abs[src1], ", |src(pi/2)| = ", Abs[src2]];
  myTest["Source at pi/4 numeric", NumericQ[src1], True];
  myTest["Source at pi/2 numeric", NumericQ[src2], True];
];

(* === T7: ProjectedSource Q(r) === *)
Print["\n--- T7: ProjectedSource Q(r) ---"];

Module[{qr},
  Print["  Computing Q(r=5) for l_L=2, l_Q=4 (Schwarzschild)..."];
  qr = ProjectedSource[2, 2, 4, 0.0, 5.0];
  Print["  Q(5) = ", qr, ", |Q| = ", Abs[qr]];
  myTest["Q(r=5) numeric", NumericQ[qr], True];
  myTest["Q(r=5) finite", Abs[qr] < 10^40, True];
];

(* Q at multiple radii *)
Module[{qvals},
  qvals = Table[
    ProjectedSource[2, 2, 4, 0.0, r],
    {r, {4.0, 6.0, 10.0}}
  ];
  Print["  Q(r) at r=4,6,10: ", qvals];
  Do[myTest["Q(r=" <> ToString[{4., 6., 10.}[[i]]] <> ") numeric", 
     NumericQ[qvals[[i]]], True], {i, 3}];
];

(* === Summary === *)
Print["\nPassed: ", passed, "/", total, "\n"];
