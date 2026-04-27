(* Diagnostic: Check D†₂ⁿR values for magnitudes *)
(* Nested finite differences in DdagChainR may cause catastrophic noise amplification *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["TeukolskyRadial`"];
Needs["KerrQNM`"];

Print["=== Diagnostic: D†₂ⁿR Values ===\n"];

omega = KerrQNMData[2, 2, 2, 0.0, 0]["omega"];
lambda = KerrQNMData[2, 2, 2, 0.0, 0]["Alm"];
r = 5.0;

Print["omega = ", omega];
Print["r = ", r, "\n"];

Do[
  Module[{val},
    val = DdagChainR[n, 2, omega, 2, 0.0, lambda, r, 100];
    Print["D†₂^", n, " R(5) = ", val, ", |.| = ", Abs[val]];
  ],
  {n, 0, 6}
];

(* Also check with dR/dr via Leaver *)
Print["\n--- dR/dr via finite difference ---"];
Module[{h = 10.0^-6, Rp, Rm, Rv},
  Rv = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r, 100];
  Rp = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r + h, 100];
  Rm = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r - h, 100];
  Print["R(5) = ", Rv, ", |R| = ", Abs[Rv]];
  Print["dR/dr = ", (Rp - Rm)/(2 h), ", |dR/dr| = ", Abs[(Rp - Rm)/(2 h)]];
];

(* Check if using the Teukolsky ODE gives stable d²R/dr² *)
Print["\n--- d²R/dr² via Teukolsky ODE ---"];
Module[{h = 10.0^-6, Rv, dRv, d2Rv, K, Delta},
  Rv = LeaverRadialFunction[2, omega, 2, 0.0, lambda, r, 100];
  dRv = (LeaverRadialFunction[2, omega, 2, 0.0, lambda, r + h, 100] - 
         LeaverRadialFunction[2, omega, 2, 0.0, lambda, r - h, 100]) / (2 h);
  
  K = omega r^2;
  Delta = r^2 - 2 r;
  
  (* Teukolsky eqn for s=+2: Δ d²R/dr² + 2(r-1) dR/dr *)
  (* + (-K²/Δ + 4iK(r-1)/Δ - 4i ω r - λ + 8iωr + 12Mω) R = 0 *)
  (* Standard form: Δ R'' + (some terms) = 0 *)
  (* Let me use the standard operator form instead *)
  
  (* The radial Teukolsky equation for s=+2: *)
  (* Δ D†₁ D₀ R + (terms) = 0 *)
  (* In terms of d/dr: *)
  (* Δ R'' + 2(r-M) R' + [-K²/Δ - 2iK(r-M)/Δ + 4i K (r-M)/Δ + ... = 0 *)
  
  (* Simpler: use the standard Teukolsky equation *)
  (* [Δ^{-s} d/dr (Δ^{s+1} dR/dr) + (K² + 2is(r-M)K)/Δ + 4isωr + lambda] R = 0 *)
  (* For s=+2: *)
  (* Δ^{-2} d/dr (Δ³ dR/dr) + (K² + 4i(r-1)K)/Δ + 8iωr + λ = 0 ... acted on R *)
  
  (* Actually, the standard form is: *)
  (* Δ R'' + (2s+2)(r-M) R' + [K² + 2is(r-M)K/Δ - Δ(2isω + λ) + s(s+1)(2r-2)]/Δ R = 0 *)
  (* Hmm, this is getting complicated. Let me just use d²R/dr² from finite difference *)
  
  d2Rv = (LeaverRadialFunction[2, omega, 2, 0.0, lambda, r + h, 100]
         - 2 Rv
         + LeaverRadialFunction[2, omega, 2, 0.0, lambda, r - h, 100]) / h^2;
  Print["d2R/dr2 (FD) = ", d2Rv, ", |.| = ", Abs[d2Rv]];
  
  (* D†₂R = dR/dr + iK/Δ R + 4(r-1)/Δ R *)
  Print["D†₂R = dR/dr + (iK/Δ + 4(r-1)/Δ) R = ", 
    dRv + I K/Delta Rv + 4(r - 1)/Delta Rv];
];

Print["\nDone."];
