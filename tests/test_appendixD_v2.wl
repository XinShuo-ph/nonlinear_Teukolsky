(* Validation v2: compare corrected ProjectedSource with Paper I Appendix D *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["SourceTerm`"];

Print["=== Appendix D Validation v2 (with StableDdagArray) ===\n"];

omega = KerrQNMData[2, 2, 2, 0.0, 0]["omega"];
lambda = KerrQNMData[2, 2, 2, 0.0, 0]["Alm"];
Print["omega = ", omega, ", lambda = ", lambda];

W1[rv_, w_] := -13 rv^10 w^6 - 34 I rv^9 w^5 + rv^8 (35 + 269 I w) w^4 + 
  rv^7 (131 I w + 99) I w^3 + rv^6 (865 w^2 - 949 I w + 44) w^2 + 
  rv^5 (1249 w^2 + 530 I w - 35) I w + 
  rv^4 (-53 w^2 - 196 I w + 557) I w + rv^3 (2144 w^2 - 1540 I w + 120) + 
  rv^2 (-1380 w^2 + 930 I w - 564) + rv (816 + 408 I w) - 168 I w - 336;

W2[rv_, w_] := 32 I rv^8 w^5 - 78 rv^7 w^4 - rv^6 (424 I w + 130) I w^3 + 
  rv^5 (154 + 582 I w) w^2 + rv^4 (-968 w^2 + 1227 I w + 42) I w - 
  rv^3 (2320 I w + 300) I w + rv^2 (-936 w^2 + 1291 I w + 48) - 
  rv (192 + 2352 I w) + 1152 I w + 192;

W3[rv_, w_] := 19 rv^8 w^4 + 50 I rv^7 w^3 - rv^6 (86 + 143 I w) w^2 - 
  rv^5 (339 I w + 91) I w + rv^4 (-339 w^2 + 538 I w + 42) - 
  rv^3 (306 + 945 I w) + rv^2 (810 + 447 I w) - 912 rv + 360;

Del[rv_] := rv^2 - 2 rv;

AppDQ[rv_?NumericQ] := Module[{Rv, dRv, w = omega, hh = 10^-4},
  Rv = LeaverRadialFunction[2, omega, 2, 0.0, lambda, rv, 150];
  dRv = (LeaverRadialFunction[2, omega, 2, 0.0, lambda, rv + hh, 150] - 
         LeaverRadialFunction[2, omega, 2, 0.0, lambda, rv - hh, 150]) / (2 hh);
  (5/(48 Sqrt[7 Pi])) (
    rv^2 W1[rv, w] Rv^2 + 
    rv^2 Del[rv] W2[rv, w] Rv dRv + 
    Del[rv]^2 W3[rv, w] dRv^2
  )
];

(* Our ProjectedSource: recall Q(r) = -(Delta^6/16) * ProjectedSource *)
Print["\n--- Comparison at test radii ---\n"];

passed = 0; total = 0;

Do[
  Module[{ps, qFromPS, qAppD, delta6, relErr},
    Print["r = ", rv, ":"];
    
    ps = ProjectedSource[2, 2, 4, 0.0, rv];
    delta6 = Del[rv]^6;
    qFromPS = -(delta6/16) ps;
    qAppD = AppDQ[rv];
    
    Print["  ProjectedSource   = ", ps];
    Print["  Q(r) from PS      = ", qFromPS];
    Print["  Q(r) from AppD    = ", qAppD];
    Print["  |Q_PS|            = ", Abs[qFromPS]];
    Print["  |Q_AppD|          = ", Abs[qAppD]];
    
    If[Abs[qAppD] > 10^-20,
      relErr = Abs[(qFromPS - qAppD)/qAppD];
      Print["  Relative error     = ", relErr];
      total++;
      If[relErr < 0.1,
        passed++;
        Print["  PASS (< 10%)"],
        Print["  FAIL (> 10%) -- checking if constant factor off"];
        Print["  Ratio Q_PS/Q_AppD = ", qFromPS/qAppD];
      ],
      Print["  Q_AppD too small"]
    ];
    Print[];
  ],
  {rv, {3.0, 4.0, 5.0, 6.0, 8.0, 10.0}}
];

(* Also check A coefficients directly *)
Print["\n--- A coefficient magnitudes (stable) ---"];
Module[{dArr, gam, gambar, a1, a2, a3, a4, rv = 5.0, th = N[Pi/3]},
  dArr = ComputeDdagArray[6, 2, omega, 2, 0.0, lambda, rv];
  gam = KerrGamma[rv, th, 0.0];
  gambar = KerrGammaBar[rv, th, 0.0];
  a1 = SourceA1[dArr, gam, gambar];
  a2 = SourceA2[dArr, gam, gambar];
  a3 = SourceA3[dArr, gam, gambar];
  a4 = SourceA4[dArr, gam, gambar];
  Print["  |A1(5)| = ", Abs[a1], " (was 5.5e9, expect ~10^-8 to 10^-5)"];
  Print["  |A2(5)| = ", Abs[a2]];
  Print["  |A3(5)| = ", Abs[a3]];
  Print["  |A4(5)| = ", Abs[a4]];
];

Print["\nPassed: ", passed, "/", total];
