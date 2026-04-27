(* Test: StableDdagArray vs old DdagChainR *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["TeukolskyRadial`"];
Needs["KerrQNM`"];

Print["=== Test: Stable D†₂ⁿR Computation ===\n"];

omega = KerrQNMData[2, 2, 2, 0.0, 0]["omega"];
lambda = KerrQNMData[2, 2, 2, 0.0, 0]["Alm"];
r = 5.0;
Print["omega = ", omega, ", r = ", r];

(* Stable computation *)
stableArr = StableDdagArray[6, 2, omega, 2, 0.0, lambda, r, 100];
Print["\n--- Stable D†₂ⁿR values ---"];
Do[
  Print["D†₂^", n, " R = ", stableArr[[n+1]], ", |.| = ", Abs[stableArr[[n+1]]]],
  {n, 0, 6}
];

(* Cross-check n=0,1 with direct computation *)
Print["\n--- Cross-checks ---"];
R0 = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r, 100];
Print["Direct R(5) = ", R0, ", Stable D†₂⁰R = ", stableArr[[1]]];
Print["Match: ", Abs[R0 - stableArr[[1]]] < 10^-12];

(* D†₂R from formula *)
h = 10^-4;
dRdr = (LeaverRadialFunction[2, omega, 2, 0.0, lambda, r + h, 100] - 
        LeaverRadialFunction[2, omega, 2, 0.0, lambda, r - h, 100]) / (2 h);
K = omega r^2;
Delta = r^2 - 2 r;
D1formula = dRdr + I K/Delta R0 + 4 (r - 1)/Delta R0;
Print["D†₂R from formula = ", D1formula, ", Stable = ", stableArr[[2]]];
Print["Relative diff: ", Abs[(D1formula - stableArr[[2]])/D1formula]];

(* Now test Appendix D comparison *)
Print["\n--- Appendix D Validation (Schwarzschild l=2, l_Q=4) ---"];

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

Do[
  Module[{qAppD},
    qAppD = AppDQ[rv];
    Print["r=", rv, ": |Q_AppD| = ", Abs[qAppD], ", Q = ", qAppD];
  ],
  {rv, {3.0, 5.0, 10.0, 20.0}}
];

(* Check Q ~ r^2 scaling *)
Print["\n--- Q(r) scaling ---"];
Module[{q5, q10, q20, slope},
  q5 = Abs[AppDQ[5.0]];
  q10 = Abs[AppDQ[10.0]];
  q20 = Abs[AppDQ[20.0]];
  slope = Log[q20/q10] / Log[20.0/10.0];
  Print["|Q(5)| = ", q5, ", |Q(10)| = ", q10, ", |Q(20)| = ", q20];
  Print["Power law Q(10)->Q(20): ", slope, " (expect ~2)"];
];

Print["\nDone."];
