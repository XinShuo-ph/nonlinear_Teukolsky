(* ::Package:: *)

BeginPackage["KerrQNM`", {"TeukolskyEquation`"}];

KerrQNMFrequency::usage = "KerrQNMFrequency[s, l, m, a, n] returns the QNM frequency omega for spin s, mode (l,m,n) at Kerr spin parameter a. Uses adiabatic continuation from Schwarzschild for a != 0.";
KerrQNMData::usage = "KerrQNMData[s, l, m, a, n] returns Association with \"omega\", \"Alm\", \"trajectory\".";

Begin["`Private`"];

M = 1;

(* Determine the refs directory relative to package location *)
$refsDir := $refsDir = Module[{dir},
  dir = FileNameJoin[{DirectoryName[FindFile["KerrQNM`"]] // DirectoryName, "refs"}];
  If[!DirectoryQ[dir], dir = FileNameJoin[{Directory[], "refs"}]];
  dir
];

(* Load BHPT QuasiNormalModes for internal CF functions *)
$bhptLoaded = False;
loadBHPT[] := If[!$bhptLoaded,
  Module[{path = FileNameJoin[{$refsDir, "QuasiNormalModes", "QuasiNormalModes.m"}]},
    If[FileExistsQ[path],
      Block[{$ContextPath = {"System`"}}, Quiet[Get[path], {General::shdw}]];
      $bhptLoaded = True,
      Print["KerrQNM: BHPT QuasiNormalModes not found at ", path];
      $bhptLoaded = False
    ]
  ]
];

(* Memoization cache *)
$qnmCache = <||>;

cacheKey[s_, l_, m_, a_, n_] := {s, l, m, Round[N[a], 10.^-12], n};

(* Adiabatic continuation from Schwarzschild *)
adiabaticSolve[s_Integer, l_Integer, m_Integer, aTarget_?NumericQ, n_Integer, nSteps_Integer] := Module[
  {aList, omegaPrev, almPrev, omegaNew, almNew, sol, nInv = n,
   results = {}, ox, oy, ax, ay},
  
  loadBHPT[];
  
  omegaPrev = QuasiNormalModes`Private`QNMSchwarzschild[s, l, n];
  almPrev = N[l (l + 1) - s (s + 1)];
  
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
      (* Failed — retry with more steps *)
      Return[$Failed]
    ],
    {a, aList}
  ];
  
  <|"omega" -> omegaPrev, "Alm" -> Re[almPrev], "trajectory" -> results|>
];

(* Main API *)
KerrQNMData[s_Integer, l_Integer, m_Integer, a_?NumericQ, n_Integer:0] := Module[
  {key, result, nSteps},
  
  key = cacheKey[s, l, m, a, n];
  If[KeyExistsQ[$qnmCache, key], Return[$qnmCache[key]]];
  
  If[a == 0 || a == 0.,
    result = Module[{qnm = LeaverQNM[s, l, m, 0, n]},
      <|"omega" -> qnm["omega"], "Alm" -> N[l(l+1) - s(s+1)], "trajectory" -> {}|>
    ];
    $qnmCache[key] = result;
    Return[result]
  ];
  
  nSteps = Max[20, Round[40 Abs[a]]];
  result = adiabaticSolve[s, l, m, a, n, nSteps];
  
  If[result === $Failed,
    nSteps = Max[60, Round[100 Abs[a]]];
    result = adiabaticSolve[s, l, m, a, n, nSteps];
  ];
  
  If[result =!= $Failed,
    If[Re[result["omega"]] < 0 && m > 0,
      result["omega"] = -Conjugate[result["omega"]]
    ];
    $qnmCache[key] = result;
    result,
    <|"omega" -> $Failed, "Alm" -> $Failed, "trajectory" -> {}|>
  ]
];

KerrQNMFrequency[s_Integer, l_Integer, m_Integer, a_?NumericQ, n_Integer:0] :=
  KerrQNMData[s, l, m, a, n]["omega"];

ClearQNMCache[] := ($qnmCache = <||>);

End[];

EndPackage[];
