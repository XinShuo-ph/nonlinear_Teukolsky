(* Test source term for Kerr spacetime *)

Print["=== Kerr Source Term Test ==="];

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];
Needs["SpinWeightedHarmonics`"];
Needs["ModeCoupling`"];
Needs["KerrQNM`"];
Needs["SourceTerm`"];

ClearRadialCache[];

(* Test 1: Schwarzschild analytical Q(r) vs ProjectedSource *)
Print["--- Test 1: Schwarzschild Q(r) at r=5 ---"];
Module[{wv, lamv, I1, I2, dArr, a1, a2, delta, QA, QP},
  wv = 0.37367168441804 - 0.08896232037555 I;
  lamv = 0;
  I1 = 5 / (3 Sqrt[7 Pi]);
  I2 = 5 / (2 Sqrt[42 Pi]);
  dArr = StableDdagArray[6, 2, wv, 2, 0, lamv, 5.0, 100];
  a1 = SourceA1[dArr, 5, 5];
  a2 = SourceA2[dArr, 5, 5];
  delta = 25 - 10;
  QA = -(delta^6 / 16) (4 I1 a1 + 2 Sqrt[6] I2 a2);
  Print["  Q_analytical(5) = ", QA];
  Print["  |Q_analytical| = ", Abs[QA]];

  Print["  Computing ProjectedSource (NIntegrate)..."];
  QP = ProjectedSource[2, 2, 4, 0, 5.0, 0];
  Print["  Q_projected(5) = ", QP];
  Print["  Ratio Q_proj/Q_anal = ", QP / QA];
];

(* Test 2: Kerr a=0.5, l_Q=4 *)
Print["\n--- Test 2: Kerr a=0.5, l_Q=4 ---"];
Module[{QK},
  Print["  Computing ProjectedSource for Kerr a=0.5, l_Q=4..."];
  QK = Quiet[ProjectedSource[2, 2, 4, 0.5, 5.0, 0], {NIntegrate::slwcon, NIntegrate::eincr}];
  Print["  Q_Kerr(5, l_Q=4) = ", QK];
  Print["  |Q_Kerr| = ", Abs[QK]];
];

(* Test 3: Kerr a=0.5, l_Q=5 (should be nonzero for Kerr) *)
Print["\n--- Test 3: Kerr a=0.5, l_Q=5 ---"];
Module[{QK5},
  Print["  Computing ProjectedSource for Kerr a=0.5, l_Q=5..."];
  QK5 = Quiet[ProjectedSource[2, 2, 5, 0.5, 5.0, 0], {NIntegrate::slwcon, NIntegrate::eincr}];
  Print["  Q_Kerr(5, l_Q=5) = ", QK5];
  Print["  |Q_Kerr(l_Q=5)| = ", Abs[QK5]];
];

(* Test 4: Schwarzschild l_Q=5 (should be ~0) *)
Print["\n--- Test 4: Schwarzschild l_Q=5 (selection rule: should be ~0) ---"];
Module[{QS5},
  QS5 = Quiet[ProjectedSource[2, 2, 5, 0, 5.0, 0], {NIntegrate::slwcon, NIntegrate::eincr}];
  Print["  Q_Schw(5, l_Q=5) = ", QS5];
  Print["  |Q_Schw(l_Q=5)| = ", Abs[QS5]];
];

Print["\nDone."];
