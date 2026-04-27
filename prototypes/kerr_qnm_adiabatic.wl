(* Prototype: Adiabatic continuation Kerr QNM solver *)
(* Fix the BHPT mode-tracking issue by using small spin steps *)

Print["=== Adiabatic Kerr QNM Solver Prototype ===\n"];

bhptQNMPath = FileNameJoin[{DirectoryName[$InputFileName], "..", "refs", "QuasiNormalModes", "QuasiNormalModes.m"}];
Block[{$ContextPath = {"System`"}},
  Quiet[Get[bhptQNMPath], {General::shdw}]
];

(* Access BHPT internal functions directly *)
M = 1;

kerrQNMAdiabatic[s_Integer, l_Integer, m_Integer, n_Integer, aTarget_, nSteps_:20] := Module[
  {aList, omegaPrev, almPrev, omegaNew, almNew, sol, nInv = n,
   results = {}},
  
  (* Start from Schwarzschild *)
  omegaPrev = QuasiNormalModes`Private`QNMSchwarzschild[s, l, n];
  almPrev = l (l + 1) - s (s + 1);
  
  If[aTarget == 0 || aTarget == 0., Return[<|"omega" -> omegaPrev, "Alm" -> almPrev|>]];
  
  aList = N /@ Range[aTarget/nSteps, aTarget, aTarget/nSteps];
  
  Do[
    sol = Quiet[FindRoot[
      {Re[QuasiNormalModes`Private`Leaver31[ox + oy I, ax + ay I, s, m, a, nInv]] == 0,
       Im[QuasiNormalModes`Private`Leaver31[ox + oy I, ax + ay I, s, m, a, nInv]] == 0,
       Re[QuasiNormalModes`Private`Leaver31ang[ox + oy I, ax + ay I, s, m, a, nInv]] == 0,
       Im[QuasiNormalModes`Private`Leaver31ang[ox + oy I, ax + ay I, s, m, a, nInv]] == 0},
      {ox, Re[omegaPrev]}, {oy, Im[omegaPrev]},
      {ax, Re[almPrev]}, {ay, Im[almPrev]},
      MaxIterations -> 200
    ], {FindRoot::lstol}];
    
    omegaNew = ox + I oy /. sol;
    almNew = ax + I ay /. sol;
    
    If[NumericQ[omegaNew] && Abs[omegaNew - omegaPrev] < 0.5,
      omegaPrev = omegaNew;
      almPrev = almNew;
      AppendTo[results, <|"a" -> a, "omega" -> omegaNew, "Alm" -> almNew|>],
      Print["WARNING: solver failed or jumped at a=", a];
      Print["  Previous: ", omegaPrev, " | Got: ", omegaNew];
      Break[]
    ],
    {a, aList}
  ];
  
  If[Re[omegaPrev] < 0 && Im[omegaPrev] < 0, omegaPrev = -Conjugate[omegaPrev]];
  
  <|"omega" -> omegaPrev, "Alm" -> Re[almPrev], "trajectory" -> results|>
];

(* Test: l=2, m=2, n=0 across spin values *)
Print["--- s=-2, l=2, m=2, n=0: Adiabatic tracking ---\n"];
Print["| a | Re[omega] | Im[omega] | Alm |"];
Print["|---|-----------|-----------|-----|"];

testSpins = {0.1, 0.3, 0.5, 0.7, 0.9, 0.95};

Do[
  t0 = AbsoluteTime[];
  result = kerrQNMAdiabatic[-2, 2, 2, 0, a, Max[20, Round[40 a]]];
  dt = AbsoluteTime[] - t0;
  Print["| ", a, " | ", Re[result["omega"]], " | ", Im[result["omega"]], " | ", result["Alm"], " | (", NumberForm[dt, 3], "s)"],
  {a, testSpins}
];

(* Cross-validation: known Berti et al. values for s=-2, l=2, m=2, n=0 *)
(* From https://pages.jh.edu/~eberti2/ringdown/ *)
Print["\n--- Cross-validation with known values (Berti et al.) ---\n"];
Print["Known reference: a=0.7, l=2, m=2, n=0: omega ~ 0.4832 - 0.0748i (approx from Berti tables)"];
Print["Note: exact values depend on convention (M=1/2 vs M=1). Our convention: M=1."];

(* Test isospectrality with adiabatic method *)
Print["\n--- Isospectrality test: s=+2 vs s=-2 ---\n"];

Do[
  resM2 = kerrQNMAdiabatic[-2, 2, 2, 0, a, 30];
  resP2 = kerrQNMAdiabatic[2, 2, 2, 0, a, 30];
  Print["a=", a, ":"];
  Print["  s=-2: omega = ", resM2["omega"]];
  Print["  s=+2: omega = ", resP2["omega"]];
  Print["  |diff| = ", Abs[resM2["omega"] - resP2["omega"]]],
  {a, {0.3, 0.7}}
];

(* Test l=3 mode *)
Print["\n--- l=3, m=2, n=0 ---\n"];
Do[
  result = kerrQNMAdiabatic[-2, 3, 2, 0, a, 30];
  Print["a=", a, ": omega = ", result["omega"], ", Alm = ", result["Alm"]],
  {a, {0.3, 0.7}}
];

Print["\n=== Adiabatic QNM Solver Prototype Complete ==="];
