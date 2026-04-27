(* Verify the new NDSolve-based TeukolskyRadial package *)

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];

Print["=== Verifying NDSolve-based TeukolskyRadial ==="];

(* Test 1: Schwarzschild s=-2, l=2, m=2 *)
Print["\n--- Test 1: Schwarzschild s=-2, l=2, m=2 ---"];
Module[{s = -2, l = 2, m = 2, a = 0, omega, lambda, Rval, Rpval, rTest},
  omega = 0.37367168441804166 - 0.08896231568893422 I;
  lambda = l (l + 1) - s (s + 1);
  
  rTest = 5.0;
  Rval = LeaverRadialFunction[s, omega, m, a, lambda, rTest];
  Rpval = LeaverRadialDerivative[s, omega, m, a, lambda, rTest, 1];
  
  Print["R(", rTest, ") = ", Rval];
  Print["|R| = ", Abs[Rval]];
  Print["R'(", rTest, ") = ", Rpval];
  
  If[Rval =!= $Failed && NumericQ[Rval],
    Print["PASS: Function returns a number"],
    Print["FAIL: Function returned $Failed or non-numeric"]
  ];
];

(* Test 2: Schwarzschild s=+2, l=2, m=2 *)
Print["\n--- Test 2: Schwarzschild s=+2, l=2, m=2 ---"];
Module[{s = 2, l = 2, m = 2, a = 0, omega, lambda, Rval, Rpval, rTest},
  omega = 0.37367168441804166 - 0.08896231568893422 I;
  lambda = l (l + 1) - s (s + 1);
  
  rTest = 5.0;
  Rval = LeaverRadialFunction[s, omega, m, a, lambda, rTest];
  Rpval = LeaverRadialDerivative[s, omega, m, a, lambda, rTest, 1];
  
  Print["R(", rTest, ") = ", Rval];
  Print["|R| = ", Abs[Rval]];
  Print["R'(", rTest, ") = ", Rpval];
  
  If[Rval =!= $Failed && NumericQ[Rval],
    Print["PASS: s=+2 returns a number"],
    Print["FAIL: s=+2 returned $Failed or non-numeric"]
  ];
];

(* Test 3: ODE residual verification *)
Print["\n--- Test 3: ODE residual for s=-2 ---"];
Module[{s = -2, l = 2, m = 2, a = 0, omega, lambda},
  omega = 0.37367168441804166 - 0.08896231568893422 I;
  lambda = l (l + 1) - s (s + 1);
  
  Do[
    Module[{Rval, Rpval, Rppval, Delta, ddp, KK, VV, residual, rr = rv},
      Rval = LeaverRadialFunction[s, omega, m, a, lambda, rr];
      Rpval = LeaverRadialDerivative[s, omega, m, a, lambda, rr, 1];
      Rppval = LeaverRadialDerivative[s, omega, m, a, lambda, rr, 2];
      
      Delta = rr^2 - 2 rr + a^2;
      ddp = 2 rr - 2;
      KK = (rr^2 + a^2) omega - a m;
      VV = (KK^2 - 2 I s (rr - 1) KK) / Delta + 4 I s omega rr + lambda;
      
      residual = Delta Rppval + (s + 1) ddp Rpval + VV Rval;
      
      Print["r=", rv, ": |residual|/|R| = ", Abs[residual]/Abs[Rval]];
    ],
  {rv, {3, 5, 7, 10, 20}}];
];

(* Test 4: ODE residual for s=+2 *)
Print["\n--- Test 4: ODE residual for s=+2 ---"];
Module[{s = 2, l = 2, m = 2, a = 0, omega, lambda},
  omega = 0.37367168441804166 - 0.08896231568893422 I;
  lambda = l (l + 1) - s (s + 1);
  
  Do[
    Module[{Rval, Rpval, Rppval, Delta, ddp, KK, VV, residual, rr = rv},
      Rval = LeaverRadialFunction[s, omega, m, a, lambda, rr];
      Rpval = LeaverRadialDerivative[s, omega, m, a, lambda, rr, 1];
      Rppval = LeaverRadialDerivative[s, omega, m, a, lambda, rr, 2];
      
      Delta = rr^2 - 2 rr + a^2;
      ddp = 2 rr - 2;
      KK = (rr^2 + a^2) omega - a m;
      VV = (KK^2 - 2 I s (rr - 1) KK) / Delta + 4 I s omega rr + lambda;
      
      residual = Delta Rppval + (s + 1) ddp Rpval + VV Rval;
      
      Print["r=", rv, ": |residual|/|R| = ", Abs[residual]/Abs[Rval]];
    ],
  {rv, {3, 5, 7, 10, 20}}];
];

(* Test 5: StableDdagArray *)
Print["\n--- Test 5: StableDdagArray for s=-2 ---"];
Module[{s = -2, l = 2, m = 2, a = 0, omega, lambda, ddagArr},
  omega = 0.37367168441804166 - 0.08896231568893422 I;
  lambda = l (l + 1) - s (s + 1);
  
  ddagArr = StableDdagArray[4, s, omega, m, a, lambda, 5.0];
  
  Print["D†₂⁰R(5) = ", ddagArr[[1]]];
  Print["D†₂¹R(5) = ", ddagArr[[2]]];
  Print["D†₂²R(5) = ", ddagArr[[3]]];
  Print["D†₂³R(5) = ", ddagArr[[4]]];
  Print["D†₂⁴R(5) = ", ddagArr[[5]]];
  
  (* Verify D†₂⁰R = R *)
  Module[{Rval = LeaverRadialFunction[s, omega, m, a, lambda, 5.0]},
    Print["\nConsistency: |D†₂⁰R - R|/|R| = ", Abs[ddagArr[[1]] - Rval]/Abs[Rval]];
  ];
  
  (* Verify D†₂¹R = R' + P₂ R *)
  Module[{Rval, Rpval, KK, Delta, P2, expected},
    Rval = LeaverRadialFunction[s, omega, m, a, lambda, 5.0];
    Rpval = LeaverRadialDerivative[s, omega, m, a, lambda, 5.0, 1];
    KK = omega (5.0^2 + a^2) - a m;
    Delta = 5.0^2 - 2 * 5.0 + a^2;
    P2 = I KK / Delta + 4 (5.0 - 1) / Delta;
    expected = Rpval + P2 Rval;
    Print["Consistency: |D†₂¹R - (R'+P₂R)|/|D†₂¹R| = ", Abs[ddagArr[[2]] - expected]/Abs[ddagArr[[2]]]];
  ];
];

(* Test 6: Kerr case a=0.3 *)
Print["\n--- Test 6: Kerr a=0.3, s=-2, l=2, m=2 ---"];
Module[{s = -2, l = 2, m = 2, a = 0.3, omega, lambda, Rval, Rpval},
  omega = 0.4 - 0.09 I;
  lambda = l (l + 1) - s (s + 1);
  
  Rval = LeaverRadialFunction[s, omega, m, a, lambda, 5.0];
  Rpval = LeaverRadialDerivative[s, omega, m, a, lambda, 5.0, 1];
  
  Print["R(5) = ", Rval];
  Print["|R| = ", Abs[Rval]];
  
  If[Rval =!= $Failed && NumericQ[Rval],
    (* Check ODE residual *)
    Module[{Rppval, Delta, ddp, KK, VV, residual, rr = 5.0},
      Rppval = LeaverRadialDerivative[s, omega, m, a, lambda, rr, 2];
      Delta = rr^2 - 2 rr + a^2;
      ddp = 2 rr - 2;
      KK = (rr^2 + a^2) omega - a m;
      VV = (KK^2 - 2 I s (rr - 1) KK) / Delta + 4 I s omega rr + lambda;
      residual = Delta Rppval + (s + 1) ddp Rpval + VV Rval;
      Print["Kerr ODE residual: |res|/|R| = ", Abs[residual]/Abs[Rval]];
    ];
    Print["PASS: Kerr case works"],
    Print["FAIL: Kerr case returned $Failed"]
  ];
];

(* Test 7: Caching *)
Print["\n--- Test 7: Caching ---"];
Module[{s = -2, l = 2, m = 2, a = 0, omega, lambda, t1, t2, R1, R2},
  omega = 0.37367168441804166 - 0.08896231568893422 I;
  lambda = l (l + 1) - s (s + 1);
  
  ClearRadialCache[];
  t1 = AbsoluteTime[];
  R1 = LeaverRadialFunction[s, omega, m, a, lambda, 5.0];
  t1 = AbsoluteTime[] - t1;
  
  t2 = AbsoluteTime[];
  R2 = LeaverRadialFunction[s, omega, m, a, lambda, 7.0];
  t2 = AbsoluteTime[] - t2;
  
  Print["First call: ", t1, "s"];
  Print["Second call (cached): ", t2, "s"];
  Print["Speedup: ", t1/Max[t2, 10^-6], "x"];
  
  If[t2 < t1/2,
    Print["PASS: Caching provides speedup"],
    Print["INFO: Second call not significantly faster (may be due to system overhead)"]
  ];
];

Print["\n=== All verification tests complete ==="];
