(* Diagnostic: Check Leaver R values and D†R vs dR/dr *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["TeukolskyRadial`"];
Needs["KerrQNM`"];

Print["=== Diagnostic: Radial Function Values ===\n"];

omega = KerrQNMData[2, 2, 2, 0.0, 0]["omega"];
lambda = KerrQNMData[2, 2, 2, 0.0, 0]["Alm"];
Print["omega = ", omega];
Print["lambda = ", lambda];

(* R at several points *)
Do[
  Module[{Rv, d0, d1},
    Rv = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r, 100];
    d0 = DdagChainR[0, 2, omega, 2, 0.0, lambda, r, 100];
    d1 = DdagChainR[1, 2, omega, 2, 0.0, lambda, r, 100];
    Print["r=", r, ": R=", Rv, ", |R|=", Abs[Rv], ", D0=", d0, ", D1=", d1];
  ],
  {r, {3.0, 5.0, 10.0}}
];

(* dR/dr via finite difference *)
Print["\n--- dR/dr comparison ---"];
Module[{r = 5.0, h = 10.0^-6, Rv, Rp, Rm, dRdr, d1, KK, Delta, DdagFromDeriv},
  Rv = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r, 100];
  Rp = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r + h, 100];
  Rm = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r - h, 100];
  dRdr = (Rp - Rm)/(2 h);
  Print["R(5) = ", Rv];
  Print["dR/dr(5) = ", dRdr];
  
  d1 = DdagChainR[1, 2, omega, 2, 0.0, lambda, r, 100];
  Print["DdagChainR[1] = ", d1];
  
  (* D†₂ = d/dr + iK/Δ + 2(r-M)/Δ for the Chandrasekhar convention *)
  KK = omega r^2;
  Delta = r^2 - 2 r;
  DdagFromDeriv = dRdr + I KK/Delta Rv + 2(r - 1)/Delta Rv;
  Print["D†R from formula = ", DdagFromDeriv];
  Print["Ratio DdagChainR/DdagFormula = ", d1/DdagFromDeriv];
];

Print["\nDone."];
