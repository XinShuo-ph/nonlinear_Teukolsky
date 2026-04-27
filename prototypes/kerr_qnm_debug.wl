(* Debug: Kerr QNM tracking issue in BHPT package *)
(* The a=0.7 result ω=0.310 is wrong — should be ~0.55 for prograde l=2,m=2 *)
(* Hypothesis: FindRoot converges to wrong mode due to bad initial guess *)

Print["=== Kerr QNM Debug: Adiabatic Continuation ===\n"];

bhptQNMPath = FileNameJoin[{DirectoryName[$InputFileName], "..", "refs", "QuasiNormalModes", "QuasiNormalModes.m"}];
Block[{$ContextPath = {"System`"}},
  Quiet[Get[bhptQNMPath], {General::shdw}]
];

(* Strategy: start from a=0 and step slowly in a, using previous result as guess *)
Print["--- Adiabatic tracking of l=2, m=2, n=0 from a=0 to a=0.99 ---\n"];

(* Use the BHPT package's internal structure to understand *)
(* First, just call at small steps and see where tracking breaks *)

Print["Dense spin grid to detect mode tracking failure:"];
Print["| a | Re[omega] | Im[omega] |"];
Print["|---|-----------|-----------|"];

denseSpins = Join[Range[0, 0.5, 0.05], Range[0.5, 0.99, 0.02]];

qnmTrack = {};
Do[
  omega = Quiet[QuasiNormalModes`QuasiNormalMode[-2, 2, 2, 0, a]];
  AppendTo[qnmTrack, {a, omega}];
  Print["| ", a, " | ", Re[omega], " | ", Im[omega], " |"],
  {a, denseSpins}
];

(* Check for non-monotonicity which signals mode jumping *)
Print["\n--- Monotonicity check (prograde m=2: Re[omega] should increase with a) ---\n"];

reOmegaList = Re[#[[2]]] & /@ qnmTrack;
Do[
  If[reOmegaList[[i+1]] < reOmegaList[[i]] - 0.01,
    Print["WARNING: Re[omega] decreased at a = ", qnmTrack[[i+1, 1]], 
      " (", reOmegaList[[i]], " -> ", reOmegaList[[i+1]], ") — mode tracking failure!"]
  ],
  {i, Length[reOmegaList] - 1}
];

(* Now try our own FindRoot with adiabatic continuation *)
Print["\n--- Manual adiabatic QNM tracking ---\n"];

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "NewmanPenrose.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "TeukolskyEquation.wl"}]];

(* Implement our own Kerr CF using BHPT's coefficient structure *)
M = 1;
bKerr[a_] := Sqrt[4 M^2 - 4 a^2];

alphaFreq[i_, omega_, s_, m_, a_] := i^2 + (2 - s - 2 M I omega - 2 I/bKerr[a] (2 M^2 omega - a m)) i + 1 - s - 2 M I omega - 2 I/bKerr[a] (2 M^2 omega - a m);

betaFreq[i_, omega_, alm_, s_, m_, a_] := -2 i^2 + (-2 + 2 (4 M + bKerr[a]) I omega + 4 I/bKerr[a] (2 M^2 omega - a m)) i + (16 M^2 + 4 M bKerr[a] - a^2) omega^2 - s - 1 - 2 a m omega - alm + (4 M + bKerr[a]) I omega + (8 M omega + 2 I)/bKerr[a] (2 M^2 omega - a m);

gammaFreq[i_, omega_, s_, m_, a_] := i^2 + (s - 6 M I omega - 2 I/bKerr[a] (2 M^2 omega - a m)) i - 8 M^2 omega^2 - 4 M I omega s - 8 M omega/bKerr[a] (2 M^2 omega - a m);

alphaAng[i_, omega_, s_, m_, a_] := -2 (i + 1) (i + 2 (1/2) Abs[m - s] + 1);

betaAng[i_, omega_, alm_, s_, m_, a_] := i (i - 1) + 2 i ((1/2) Abs[m - s] + (1/2) Abs[m + s] + 1 - 2 a omega) - (2 a omega (2 (1/2) Abs[m - s] + s + 1) - ((1/2) Abs[m - s] + (1/2) Abs[m + s]) ((1/2) Abs[m - s] + (1/2) Abs[m + s] + 1)) - (a^2 omega^2 + s (s + 1) + alm);

gammaAng[i_, omega_, s_, m_, a_] := 2 a omega (i + (1/2) Abs[m - s] + (1/2) Abs[m + s] + s);

(* Forward recurrence for infinite continued fraction *)
contFracForward[alpha_, beta_, gamma_, nStart_, nMax_] := Module[
  {fj, Cj, Dj, j, tiny = 10.^-30},
  fj = beta[nStart];
  If[fj == 0, fj = tiny];
  Cj = fj;
  Dj = 0;
  Do[
    Dj = beta[j] + alpha[j-1] gamma[j] Dj;
    If[Dj == 0, Dj = tiny];
    Dj = 1/Dj;
    Cj = beta[j] + alpha[j-1] gamma[j] / Cj;
    If[Cj == 0, Cj = tiny];
    fj = fj * Cj * Dj,
    {j, nStart + 1, nMax}
  ];
  fj
];

(* Coupled radial-angular CF for Kerr *)
kerrCFSystem[omegaRe_, omegaIm_, alm_, s_, l_, m_, a_, nInv_:0, nMax_:300] := Module[
  {omega = omegaRe + I omegaIm,
   radCF, angCF},
  
  radCF = betaFreq[nInv, omega, alm, s, m, a] + 
    If[nInv > 0,
      ContinuedFractionK[-alphaFreq[nInv - i, omega, s, m, a] gammaFreq[nInv - i + 1, omega, s, m, a],
        betaFreq[nInv - i, omega, alm, s, m, a], {i, 1, nInv}],
      0
    ] + contFracForward[
      Function[j, alphaFreq[j, omega, s, m, a]], 
      Function[j, betaFreq[j, omega, alm, s, m, a]], 
      Function[j, gammaFreq[j, omega, s, m, a]], 
      nInv, nMax
    ];
    
  angCF = betaAng[nInv, omega, alm, s, m, a] + 
    If[nInv > 0,
      ContinuedFractionK[-alphaAng[nInv - i, omega, s, m, a] gammaAng[nInv - i + 1, omega, s, m, a],
        betaAng[nInv - i, omega, alm, s, m, a], {i, 1, nInv}],
      0
    ] + contFracForward[
      Function[j, alphaAng[j, omega, s, m, a]], 
      Function[j, betaAng[j, omega, alm, s, m, a]], 
      Function[j, gammaAng[j, omega, s, m, a]], 
      nInv, nMax
    ];
  
  {Re[radCF], Im[radCF], Re[angCF], Im[angCF]}
];

Print["Testing adiabatic continuation from a=0:"];
Print["| a | Re[omega] | Im[omega] | Alm |"];
Print["|---|-----------|-----------|-----|"];

omegaPrev = 0.37367168441804105 - 0.08896231568893471 I;
almPrev = 4.0 + 0.0 I;

stepSpins = Range[0.05, 0.95, 0.05];

Do[
  sol = Quiet[FindRoot[
    kerrCFSystem[x, y, alm, -2, 2, 2, a, 0, 200],
    {x, Re[omegaPrev]}, {y, Im[omegaPrev]}, {alm, Re[almPrev]},
    MaxIterations -> 100
  ]];
  omegaNew = x + I y /. sol;
  almNew = alm /. sol;
  Print["| ", a, " | ", Re[omegaNew], " | ", Im[omegaNew], " | ", almNew, " |"];
  omegaPrev = omegaNew;
  almPrev = almNew,
  {a, stepSpins}
];

Print["\n=== Debug Complete ==="];
