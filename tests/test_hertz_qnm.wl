(* Test suite for Plan 4: Hertz Potential with actual QNM solutions *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["HertzPotential`"];

Print["=== Hertz Potential QNM Test Suite ===\n"];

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

(* === T1: Hertz Potential from QNM (Schwarzschild) === *)
Print["--- T1: HertzPotentialQNM (Schwarzschild) ---"];

psiSchw = HertzPotentialQNM[2, 2, 0, 0.0, 5.0, N[Pi/3]];
myTest["Hertz QNM (Schw, r=5, pi/3) numeric", NumericQ[psiSchw], True];
myTest["Hertz QNM (Schw) finite", Abs[psiSchw] < 10^10, True];
Print["  Psi_ORG(5, pi/3) = ", psiSchw];

psiSchwPi4 = HertzPotentialQNM[2, 2, 0, 0.0, 5.0, N[Pi/4]];
myTest["Hertz QNM (Schw, pi/4) numeric", NumericQ[psiSchwPi4], True];

(* === T2: Factored form === *)
Print["--- T2: Factored form ---"];

radPart = HertzRadialPart[2, 2, 0, 0.0, 5.0];
myTest["Radial part numeric", NumericQ[radPart], True];
Print["  R_{+2}(5) = ", radPart];

qnmData = KerrQNMData[2, 2, 2, 0.0, 0];
omega0 = qnmData["omega"];
angPart = HertzAngularPart[2, 2, 0.0, N[Pi/3], omega0];
myTest["Angular part numeric", NumericQ[angPart], True];

product = radPart * angPart;
myTest["Product matches HertzPotentialQNM",
  Abs[product - psiSchw] / Abs[psiSchw], 0.0, 10^-10];

schwAngExpected = (-1)^(2+2) * SWSHYlmTheta[-2, 2, 2, N[Pi/3]];
myTest["Angular part = (-1)^{l+m} Y (Schw)",
  Abs[angPart - schwAngExpected] / Abs[schwAngExpected], 0.0, 10^-10];

(* === T3: Kerr Hertz potential === *)
Print["--- T3: Kerr Hertz potential ---"];

psiKerr = HertzPotentialQNM[2, 2, 0, 0.5, 5.0, N[Pi/3]];
myTest["Hertz QNM (Kerr a=0.5) numeric", NumericQ[psiKerr], True];
myTest["Hertz QNM (Kerr) finite", Abs[psiKerr] < 10^10, True];
Print["  Kerr Psi_ORG(5, pi/3) = ", psiKerr];

radPartKerr = HertzRadialPart[2, 2, 0, 0.5, 5.0];
myTest["Kerr radial part numeric", NumericQ[radPartKerr], True];

(* === T4: DdagGambarChainR — Algebraic operator chain === *)
Print["--- T4: DdagGambarChainR ---"];

Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.0, nMax = 100, gambar,
        d0, d1, d2, d3, d4, chain, direct},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  gambar = KerrGammaBar[r, th, a];

  d0 = DdagChainR[0, 2, omega, 2, a, lambda, r, nMax];
  d1 = DdagChainR[1, 2, omega, 2, a, lambda, r, nMax];
  d2 = DdagChainR[2, 2, omega, 2, a, lambda, r, nMax];
  d3 = DdagChainR[3, 2, omega, 2, a, lambda, r, nMax];
  d4 = DdagChainR[4, 2, omega, 2, a, lambda, r, nMax];

  (* Empty chain = R *)
  chain = DdagGambarChainR[{}, 2, omega, 2, a, lambda, r, th, nMax];
  myTest["Chain {} = DdagChainR[0]", Abs[chain - d0] / Abs[d0], 0.0, 10^-12];

  (* Single {0} = D†₂R *)
  chain = DdagGambarChainR[{0}, 2, omega, 2, a, lambda, r, th, nMax];
  myTest["Chain {0} = D†₂R", Abs[chain - d1] / Abs[d1], 0.0, 10^-12];

  (* {2} = D†₂R - 2R/Γ̄ *)
  chain = DdagGambarChainR[{2}, 2, omega, 2, a, lambda, r, th, nMax];
  direct = d1 - 2 d0 / gambar;
  myTest["Chain {2} = D†₂R - 2R/r (Schw)", Abs[chain - direct] / Abs[direct], 0.0, 10^-12];

  (* {2,2} = D†₂²R - 4D†₂R/Γ̄ + 6R/Γ̄² *)
  chain = DdagGambarChainR[{2, 2}, 2, omega, 2, a, lambda, r, th, nMax];
  direct = d2 - 4 d1/gambar + 6 d0/gambar^2;
  myTest["Chain {2,2} = (D†₂-2/Γ̄)²R", Abs[chain - direct] / Abs[direct], 0.0, 10^-12];

  (* {1,2} = D†₂²R - 3D†₂R/Γ̄ + 3R/Γ̄² *)
  chain = DdagGambarChainR[{1, 2}, 2, omega, 2, a, lambda, r, th, nMax];
  direct = d2 - 3 d1/gambar + 3 d0/gambar^2;
  myTest["Chain {1,2} = (D†₂-2/Γ̄)(D†₂-1/Γ̄)R", Abs[chain - direct] / Abs[direct], 0.0, 10^-12];

  (* {0,2} = D†₂²R - 2D†₂R/Γ̄ *)
  chain = DdagGambarChainR[{0, 2}, 2, omega, 2, a, lambda, r, th, nMax];
  direct = d2 - 2 d1/gambar;
  myTest["Chain {0,2} = (D†₂-2/Γ̄)D†₂R", Abs[chain - direct] / Abs[direct], 0.0, 10^-12];

  (* {1,1,1} = D†₂³R - 3D†₂²R/Γ̄ + 6D†₂R/Γ̄² - 6R/Γ̄³ *)
  chain = DdagGambarChainR[{1, 1, 1}, 2, omega, 2, a, lambda, r, th, nMax];
  direct = d3 - 3 d2/gambar + 3*2 d1/gambar^2 - 1*2*3 d0/gambar^3;
  myTest["Chain {1,1,1} = (D†₂-1/Γ̄)³R", Abs[chain - direct] / Abs[direct], 0.0, 10^-12];
];

(* Kerr: verify coefficient structure *)
Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.5, nMax = 100, gambar, chain},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  gambar = KerrGammaBar[r, th, a];
  
  chain = DdagGambarChainR[{2, 2}, 2, omega, 2, a, lambda, r, th, nMax];
  myTest["Kerr chain {2,2} numeric", NumericQ[chain], True];
  myTest["Kerr chain {2,2} finite", Abs[chain] < 10^20, True];
  
  chain = DdagGambarChainR[{1, 1, 1}, 2, omega, 2, a, lambda, r, th, nMax];
  myTest["Kerr chain {1,1,1} numeric", NumericQ[chain], True];
  Print["  Kerr (D†₂-1/Γ̄)³R = ", chain];
];

(* === T5: PerturbedPsi4Numerical === *)
Print["--- T5: PerturbedPsi4Numerical ---"];

psi4Schw = PerturbedPsi4Numerical[2, 2, 0, 0.0, 5.0, N[Pi/3]];
myTest["Psi4 (Schw) numeric", NumericQ[psi4Schw], True];
myTest["Psi4 (Schw) finite", Abs[psi4Schw] < 10^20, True];
Print["  Psi4(5, pi/3) = ", psi4Schw];

psi4Kerr = PerturbedPsi4Numerical[2, 2, 0, 0.5, 5.0, N[Pi/3]];
myTest["Psi4 (Kerr a=0.5) numeric", NumericQ[psi4Kerr], True];
myTest["Psi4 (Kerr) finite", Abs[psi4Kerr] < 10^20, True];
Print["  Kerr Psi4(5, pi/3) = ", psi4Kerr];

(* === T6: PerturbedPsi2Numerical === *)
Print["--- T6: PerturbedPsi2Numerical ---"];

psi2Schw = PerturbedPsi2Numerical[2, 2, 0, 0.0, 5.0, N[Pi/3]];
myTest["Psi2 (Schw) numeric", NumericQ[psi2Schw], True];
myTest["Psi2 (Schw) finite", Abs[psi2Schw] < 10^20, True];
Print["  Schw Psi2(5, pi/3) = ", psi2Schw];

psi2Kerr = PerturbedPsi2Numerical[2, 2, 0, 0.5, 5.0, N[Pi/3]];
myTest["Psi2 (Kerr a=0.5) numeric", NumericQ[psi2Kerr], True];
myTest["Psi2 (Kerr) finite", Abs[psi2Kerr] < 10^20, True];
Print["  Kerr Psi2(5, pi/3) = ", psi2Kerr];

(* Schwarzschild Psi2: only term1 should survive (a=0 ⟹ term2=term3=0) *)
Print["\n--- Schwarzschild Psi2 structure check ---"];
Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.0, nMax = 100,
        chain22, chain12, chain02, angS, ldagS2, ldagldagS12, aomega,
        term1, term2, term3, gambar, delta},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  gambar = KerrGammaBar[r, th, a];
  delta = KerrDelta[r, a];
  aomega = a * omega;
  
  chain22 = DdagGambarChainR[{2, 2}, 2, omega, 2, a, lambda, r, th, nMax];
  chain12 = DdagGambarChainR[{1, 2}, 2, omega, 2, a, lambda, r, th, nMax];
  chain02 = DdagGambarChainR[{0, 2}, 2, omega, 2, a, lambda, r, th, nMax];
  
  angS = SWSHSpheroidalS[-2, 2, 2, aomega, th];
  ldagS2 = ModeCoupling`LdagS[2, -2, 2, 2, aomega, th];
  ldagldagS12 = ModeCoupling`LdagLdagS[1, 2, -2, 2, 2, aomega, th];
  
  term1 = gambar^2 * chain22 * ldagldagS12;
  term2 = -4 I a Sin[th] * gambar * chain12 * ldagS2;
  term3 = -6 a^2 Sin[th]^2 * chain02 * angS;
  
  myTest["Schw Psi2 term2 = 0 (a=0)", Abs[term2], 0.0, 10^-15];
  myTest["Schw Psi2 term3 = 0 (a=0)", Abs[term3], 0.0, 10^-15];
  myTest["Schw Psi2 term1 nonzero", Abs[term1] > 10^-20, True];
  Print["  term1 = ", term1, ", term2 = ", term2, ", term3 = ", term3];
];

(* Different l mode *)
psi2L3 = PerturbedPsi2Numerical[3, 2, 0, 0.0, 5.0, N[Pi/3]];
myTest["Psi2 l=3 numeric", NumericQ[psi2L3], True];

(* === T7: PerturbedPsi3Numerical === *)
Print["--- T7: PerturbedPsi3Numerical ---"];

psi3Schw = PerturbedPsi3Numerical[2, 2, 0, 0.0, 5.0, N[Pi/3]];
myTest["Psi3 (Schw) numeric", NumericQ[psi3Schw], True];
myTest["Psi3 (Schw) finite", Abs[psi3Schw] < 10^20, True];
Print["  Schw Psi3(5, pi/3) = ", psi3Schw];

psi3Kerr = PerturbedPsi3Numerical[2, 2, 0, 0.5, 5.0, N[Pi/3]];
myTest["Psi3 (Kerr a=0.5) numeric", NumericQ[psi3Kerr], True];
myTest["Psi3 (Kerr) finite", Abs[psi3Kerr] < 10^20, True];
Print["  Kerr Psi3(5, pi/3) = ", psi3Kerr];

(* Schwarzschild: termB should vanish (a=0) *)
Module[{omega, lambda, r = 5.0, th = N[Pi/3], a = 0.0, nMax = 100,
        chain111, chain22, angS, ldagS2, aomega, gambar, termA, termB},
  omega = KerrQNMData[2, 2, 2, a, 0]["omega"];
  lambda = KerrQNMData[2, 2, 2, a, 0]["Alm"];
  gambar = KerrGammaBar[r, th, a];
  aomega = a * omega;
  
  chain111 = DdagGambarChainR[{1, 1, 1}, 2, omega, 2, a, lambda, r, th, nMax];
  chain22 = DdagGambarChainR[{2, 2}, 2, omega, 2, a, lambda, r, th, nMax];
  angS = SWSHSpheroidalS[-2, 2, 2, aomega, th];
  ldagS2 = ModeCoupling`LdagS[2, -2, 2, 2, aomega, th];
  
  termA = -chain111 * (ldagS2 - (3 I a Sin[th] / gambar) * angS);
  termB = (6 I a Sin[th] / gambar^2) * chain22 * angS;
  
  myTest["Schw Psi3 termB = 0", Abs[termB], 0.0, 10^-15];
  Print["  Schw termA = ", termA, ", termB = ", termB];
];

(* === T8: Schwarzschild limit — numerical Psi2 vs analytic formula === *)
Print["--- T8: Schwarzschild consistency checks ---"];

(* In Schwarzschild (a=0), Psi2/Psi4 ratio should be well-behaved *)
Module[{r = 5.0, th = N[Pi/3], psi2, psi4, ratio},
  psi2 = PerturbedPsi2Numerical[2, 2, 0, 0.0, r, th];
  psi4 = PerturbedPsi4Numerical[2, 2, 0, 0.0, r, th];
  myTest["Schw Psi2 is numeric (after ModeCoupling fix)", NumericQ[psi2], True];
  myTest["Schw Psi4 is numeric", NumericQ[psi4], True];
  If[NumericQ[psi2] && NumericQ[psi4],
    ratio = Abs[psi2 / psi4];
    Print["  |Psi2/Psi4| = ", ratio];
    myTest["Psi2/Psi4 ratio finite", ratio < 10^10, True];
  ];
];

(* === T9: Different r and theta values === *)
Print["--- T9: Multiple evaluation points ---"];

Do[
  Module[{p2, p3, p4},
    p4 = PerturbedPsi4Numerical[2, 2, 0, 0.3, r, N[Pi/4]];
    p2 = PerturbedPsi2Numerical[2, 2, 0, 0.3, r, N[Pi/4]];
    p3 = PerturbedPsi3Numerical[2, 2, 0, 0.3, r, N[Pi/4]];
    Print["  r=", r, " (a=0.3): |Psi2|=", Abs[p2], " |Psi3|=", Abs[p3], " |Psi4|=", Abs[p4]];
    myTest["Psi2 numeric at r=" <> ToString[r], NumericQ[p2], True];
    myTest["Psi3 numeric at r=" <> ToString[r], NumericQ[p3], True];
  ],
  {r, {4.0, 6.0, 10.0}}
];

(* === Summary === *)
Print["\nPassed: ", passed, "/", total, "\n"];
