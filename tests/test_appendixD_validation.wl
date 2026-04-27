(* Validation: compare our ProjectedSource with Paper I Appendix D explicit formula *)
(* For Schwarzschild l_L=2, l_Q=4: the paper gives an explicit polynomial Q(r) *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["SourceTerm`"];

Print["=== Appendix D Validation ===\n"];

(* Paper I Appendix D: The source Q(r) for Schwarzschild l_L=2, l_Q=4 *)
(* (48 Sqrt[7 Pi]/5) Q(r) = W1 * R^2 + W2 * R * R' + W3 * (R')^2 *)
(* where R = _{+2}R_{22omega}, R' = d/dr R *)

(* Get QNM parameters *)
omega = KerrQNMData[2, 2, 2, 0.0, 0]["omega"];
lambda = KerrQNMData[2, 2, 2, 0.0, 0]["Alm"];
Print["omega(l=2,m=2,a=0) = ", omega];
Print["lambda = ", lambda];

(* W1(r, omega): coefficient of r^2 * R^2 *)
W1[r_, w_] := -13 r^10 w^6 - 34 I r^9 w^5 + r^8 (35 + 269 I w) w^4 + 
  r^7 (131 I w + 99) I w^3 + r^6 (865 w^2 - 949 I w + 44) w^2 + 
  r^5 (1249 w^2 + 530 I w - 35) I w + 
  r^4 (-53 w^2 - 196 I w + 557) I w + 
  r^3 (2144 w^2 - 1540 I w + 120) + 
  r^2 (-1380 w^2 + 930 I w - 564) + r (816 + 408 I w) - 168 I w - 336;

(* W2(r, omega): coefficient of r^2 * Delta * R * R' *)
W2[r_, w_] := 32 I r^8 w^5 - 78 r^7 w^4 - r^6 (424 I w + 130) I w^3 + 
  r^5 (154 + 582 I w) w^2 + r^4 (-968 w^2 + 1227 I w + 42) I w - 
  r^3 (2320 I w + 300) I w + r^2 (-936 w^2 + 1291 I w + 48) - 
  r (192 + 2352 I w) + 1152 I w + 192;

(* W3(r, omega): coefficient of Delta^2 * (R')^2 *)
W3[r_, w_] := 19 r^8 w^4 + 50 I r^7 w^3 - r^6 (86 + 143 I w) w^2 - 
  r^5 (339 I w + 91) I w + r^4 (-339 w^2 + 538 I w + 42) - 
  r^3 (306 + 945 I w) + r^2 (810 + 447 I w) - 912 r + 360;

Delta[r_] := r^2 - 2 r;  (* Schwarzschild: a=0, M=1 *)

(* Appendix D Q(r) *)
AppendixDQ[r_?NumericQ] := Module[{Rv, dRv, h = 10^-6, w = omega},
  Rv = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r, 150];
  dRv = (LeaverRadialFunction[2, omega, 2, 0.0, lambda, r + h, 150] - 
         LeaverRadialFunction[2, omega, 2, 0.0, lambda, r - h, 150]) / (2 h);
  
  (1/(48 Sqrt[7 Pi]/5)) * (
    r^2 * W1[r, w] * Rv^2 + 
    r^2 * Delta[r] * W2[r, w] * Rv * dRv + 
    Delta[r]^2 * W3[r, w] * dRv^2
  )
];

(* Our ProjectedSource gives result related to Q(r) by:                     *)
(* ProjectedSource = -(16/Delta^6) * Q(r)                                   *)
(* => Q(r) = -(Delta^6/16) * ProjectedSource                                *)
(* So: AppendixDQ(r) should equal -(Delta^6/16) * ProjectedSource           *)

Print["\n--- Comparing at test radii ---\n"];

passed = 0;
total = 0;

Do[
  Module[{ps, qAppD, qFromPS, relErr},
    Print["r = ", rv, ":"];
    
    (* Our computed source *)
    ps = ProjectedSource[2, 2, 4, 0.0, rv];
    
    (* Convert to Q(r) *)
    qFromPS = -(Delta[rv]^6/16) * ps;
    
    (* Appendix D formula *)
    qAppD = AppendixDQ[rv];
    
    Print["  ProjectedSource   = ", ps];
    Print["  Q(r) from PS      = ", qFromPS];
    Print["  Q(r) from AppD    = ", qAppD];
    Print["  |Q_PS|            = ", Abs[qFromPS]];
    Print["  |Q_AppD|          = ", Abs[qAppD]];
    
    If[Abs[qAppD] > 10^-30,
      relErr = Abs[(qFromPS - qAppD)/qAppD];
      Print["  Relative error     = ", relErr];
      total++;
      If[relErr < 0.01,  (* 1% tolerance initially *)
        passed++;
        Print["  PASS (< 1%)"],
        Print["  FAIL (> 1%)"]
      ],
      Print["  Q_AppD too small to compare"]
    ];
    Print[];
  ],
  {rv, {3.0, 4.0, 5.0, 6.0, 8.0, 10.0}}
];

(* Also check Q(r) ~ O(r^2) at large r *)
Print["--- Large-r asymptotic check ---"];
Module[{q10, q15, q20, ratio},
  q10 = Abs[AppendixDQ[10.0]];
  q15 = Abs[AppendixDQ[15.0]];
  q20 = Abs[AppendixDQ[20.0]];
  
  Print["  |Q(10)| = ", q10];
  Print["  |Q(15)| = ", q15];
  Print["  |Q(20)| = ", q20];
  
  ratio = Log[q20/q10] / Log[20.0/10.0];
  Print["  Power-law exponent from Q(10)→Q(20): ", ratio];
  Print["  Expected: ~2 (Q ~ r²)"];
  
  total++;
  If[Abs[ratio - 2] < 1.5,
    passed++;
    Print["  PASS"],
    Print["  FAIL"]
  ];
];

Print["\nPassed: ", passed, "/", total];
