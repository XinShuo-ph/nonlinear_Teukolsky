(* Diagnose D†₂ⁿR accuracy: compare StableDdagArray with manual computation *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["TeukolskyRadial`"];
Needs["KerrQNM`"];

Print["=== D†₂ⁿR Accuracy Diagnostic ===\n"];

omega = KerrQNMData[2, 2, 2, 0.0, 0]["omega"];
lambda = KerrQNMData[2, 2, 2, 0.0, 0]["Alm"];

P2func[rv_] := Module[{K, Delta},
  K = omega rv^2;
  Delta = rv^2 - 2 rv;
  I K/Delta + 4 (rv - 1)/Delta
];

(* Manual D†₂R = dR/dr + P₂ R *)
ManualD1[rv_, h_:10^-4] := Module[{Rv, dRv, p2v},
  Rv = LeaverRadialFunction[2, omega, 2, 0.0, lambda, rv, 150];
  dRv = (LeaverRadialFunction[2, omega, 2, 0.0, lambda, rv + h, 150] - 
         LeaverRadialFunction[2, omega, 2, 0.0, lambda, rv - h, 150]) / (2 h);
  p2v = P2func[rv];
  dRv + p2v Rv
];

(* Manual D†₂²R = d(D†₂R)/dr + P₂ D†₂R *)
ManualD2[rv_, h_:10^-3] := Module[{D1v, dD1v, p2v},
  D1v = ManualD1[rv];
  dD1v = (ManualD1[rv + h] - ManualD1[rv - h]) / (2 h);
  p2v = P2func[rv];
  dD1v + p2v D1v
];

(* Manual D†₂³R = d(D†₂²R)/dr + P₂ D†₂²R *)
ManualD3[rv_, h_:10^-2] := Module[{D2v, dD2v, p2v},
  D2v = ManualD2[rv];
  dD2v = (ManualD2[rv + h] - ManualD2[rv - h]) / (2 h);
  p2v = P2func[rv];
  dD2v + p2v D2v
];

r = 5.0;

Print["--- Comparing at r = ", r, " ---\n"];

(* Get stable array *)
stableArr = StableDdagArray[6, 2, omega, 2, 0.0, lambda, r, 150];

(* D†₂⁰R = R *)
Print["n=0: stable=", stableArr[[1]], ", direct=", LeaverRadialFunction[2, omega, 2, 0.0, lambda, r, 150]];

(* D†₂¹R *)
md1 = ManualD1[r];
Print["n=1: stable=", stableArr[[2]], ", manual=", md1, ", diff=", Abs[stableArr[[2]] - md1]];

(* D†₂²R *)
md2 = ManualD2[r];
Print["n=2: stable=", stableArr[[3]], ", manual=", md2, ", diff=", Abs[stableArr[[3]] - md2]];

(* D†₂³R *)
md3 = ManualD3[r];
Print["n=3: stable=", stableArr[[4]], ", manual=", md3, ", diff=", Abs[stableArr[[4]] - md3]];

(* Try with smaller h for stencil *)
Print["\n--- Testing StableDdagArray with smaller h ---"];
Module[{stableH001, stableH002, stableH01},
  Print["\nh=0.005 (default):"];
  Do[Print["  n=", n, ": ", stableArr[[n+1]], ", |.| = ", Abs[stableArr[[n+1]]]], {n, 0, 6}];
];

(* Also check: is the Teukolsky ODE satisfied? *)
Print["\n--- ODE check: R'' = alpha R' + beta R ---"];
Module[{Rv, dRv, d2Rv, h = 10^-4, alpha, beta, Delta, K, V, odemismatch},
  Rv = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r, 150];
  dRv = (LeaverRadialFunction[2, omega, 2, 0.0, lambda, r + h, 150] - 
         LeaverRadialFunction[2, omega, 2, 0.0, lambda, r - h, 150]) / (2 h);
  d2Rv = (LeaverRadialFunction[2, omega, 2, 0.0, lambda, r + h, 150] - 
          2 Rv + 
          LeaverRadialFunction[2, omega, 2, 0.0, lambda, r - h, 150]) / h^2;
  
  Delta = r^2 - 2 r;
  K = omega r^2;
  V = (K^2 - 2 I 2 (r - 1) K)/Delta + 4 I 2 omega r + lambda;
  alpha = -2 (2 + 1)(r - 1)/Delta;
  beta = -V/Delta;
  
  odemismatch = d2Rv - alpha dRv - beta Rv;
  Print["  R'' = ", d2Rv];
  Print["  alpha R' + beta R = ", alpha dRv + beta Rv];
  Print["  ODE mismatch = ", Abs[odemismatch]];
  Print["  Relative = ", Abs[odemismatch / d2Rv]];
];

Print["\nDone."];
