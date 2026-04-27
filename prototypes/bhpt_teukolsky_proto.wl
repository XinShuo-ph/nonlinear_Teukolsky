(* Prototype: Evaluate BHPT Teukolsky package for radial functions *)
(* Plan 2, M1, T1.2 *)

Print["=== BHPT Teukolsky Package Evaluation ===\n"];

(* The BHPT Teukolsky package has complex dependencies - try to load *)
refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
bhptTeukDir = FileNameJoin[{refsDir, "refs", "Teukolsky"}];
bhptSWSHDir = FileNameJoin[{refsDir, "refs", "SpinWeightedSpheroidalHarmonics"}];

Print["Teukolsky package dir: ", bhptTeukDir];
Print["SWSH package dir: ", bhptSWSHDir];

(* Add to $Path so subpackages can find each other *)
PrependTo[$Path, bhptTeukDir];
PrependTo[$Path, bhptSWSHDir];

Print["Attempting to load SWSH package..."];
Quiet[Get[FileNameJoin[{bhptSWSHDir, "Kernel", "SpinWeightedSpheroidalHarmonics.m"}]], {General::shdw}];
Print["SpinWeightedSpheroidalHarmonics loaded: ", MemberQ[$Packages, "SpinWeightedSpheroidalHarmonics`"]];

(* Test SWSH *)
Print["\n--- SWSH package test ---"];
alm0 = SpinWeightedSpheroidalEigenvalue[-2, 2, 2, 0];
Print["Lambda(s=-2, l=2, m=2, aomega=0) = ", alm0, " (expect 4)"];
alm05 = SpinWeightedSpheroidalEigenvalue[-2, 2, 2, 0.5 * 0.464]; 
Print["Lambda(s=-2, l=2, m=2, aomega=0.232) = ", alm05];

sval = SpinWeightedSpheroidalHarmonicS[-2, 2, 2, 0.5 * 0.464, Pi/3];
Print["S(-2,2,2)(pi/3) at aomega=0.232: ", sval];

(* Now try the Teukolsky package *)
Print["\n--- Attempting Teukolsky package load ---"];
Print["This package uses PacletManager infrastructure which may not work standalone."];
Print["Let's try a direct Get approach...\n"];

(* Check what files are available *)
Print["Available kernels:"];
Do[Print["  ", f], {f, FileNames["*.m", FileNameJoin[{bhptTeukDir, "Kernel"}]]}];
Print["Available MST:"];
Do[Print["  ", f], {f, FileNames["*.m", FileNameJoin[{bhptTeukDir, "Kernel", "MST"}]]}];

(* The Teukolsky package needs MST`$MasterFunction set *)
Print["\nAttempting manual load of MST components..."];

MST`$MasterFunction = "Teukolsky";

Quiet[
  Get[FileNameJoin[{bhptTeukDir, "Kernel", "MST", "RenormalizedAngularMomentum.m"}]];
  Get[FileNameJoin[{bhptTeukDir, "Kernel", "MST", "MST.m"}]];
, {General::shdw, Get::noopen}];

Print["MST loaded. Checking for TeukolskyRadial..."];

Quiet[
  Get[FileNameJoin[{bhptTeukDir, "Kernel", "NumericalIntegration.m"}]];
  Get[FileNameJoin[{bhptTeukDir, "Kernel", "SasakiNakamura.m"}]];
  Get[FileNameJoin[{bhptTeukDir, "Kernel", "TeukolskyRadial.m"}]];
  Get[FileNameJoin[{bhptTeukDir, "Kernel", "TeukolskyMode.m"}]];
  Get[FileNameJoin[{bhptTeukDir, "Kernel", "Teukolsky.m"}]];
, {General::shdw, Get::noopen, Syntax::sntxi, Syntax::tsntxi}];

Print["Packages loaded: ", $Packages];

(* Test if TeukolskyRadial is available *)
Print["\nTesting TeukolskyRadial availability..."];
Print["Names matching 'Teukolsky*Radial*': ", Names["*TeukolskyRadial*"]];

(* Alternative approach: use our own Leaver series directly *)
Print["\n=== Alternative: Direct Leaver Series for Radial Functions ===\n"];

(* Load our packages *)
Get[FileNameJoin[{refsDir, "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{refsDir, "packages", "NewmanPenrose.wl"}]];
Get[FileNameJoin[{refsDir, "packages", "TeukolskyEquation.wl"}]];

(* Implement Leaver series directly *)
M = 1;

sigmaPlus[omega_, m_, a_] := Module[{rp = KerrRplus[a]},
  (omega rp - a m / 2) / Sqrt[1 - a^2]
];

bSqrt[a_] := Sqrt[1 - a^2];

c0[s_, omega_, m_, a_] := 1 - s - 2 I sigmaPlus[omega, m, a];
c1[omega_, m_, a_] := -4 + 4 I sigmaPlus[omega, m, a] + 4 I KerrRplus[a] omega;
c2[s_, omega_, m_, a_] := s + 3 - 4 I omega - 2 I sigmaPlus[omega, m, a];
c3[s_, omega_, m_, a_, lambda_] := 4 omega^2 (2 + 2 bSqrt[a]) - lambda - 4 a m omega - 
  s - 1 + 2 (1 + bSqrt[a]) I omega + (8 omega + 2 I) sigmaPlus[omega, m, a];
c4[s_, omega_, m_, a_] := s + 1 - (2 s + 1) I omega - 
  (8 omega + 2 I) sigmaPlus[omega, m, a];

alphaL[n_, s_, omega_, m_, a_] := n^2 + (c0[s, omega, m, a] + 1) n + c0[s, omega, m, a];
betaL[n_, s_, omega_, m_, a_, lambda_] := -2 n^2 + (2 + c1[omega, m, a]) n + 
  c3[s, omega, m, a, lambda];
gammaL[n_, s_, omega_, m_, a_] := n^2 + (c2[s, omega, m, a] - 3) n + 
  c4[s, omega, m, a] - c2[s, omega, m, a] + 2;

computeLeaverCoeffs[s_, omega_, m_, a_, lambda_, nMax_] := Module[
  {coeffs = ConstantArray[0. + 0. I, nMax + 1]},
  coeffs[[1]] = 1.0;
  If[nMax >= 1,
    coeffs[[2]] = -betaL[0, s, omega, m, a, lambda] / alphaL[0, s, omega, m, a];
  ];
  Do[
    coeffs[[n + 1]] = -(betaL[n - 1, s, omega, m, a, lambda] coeffs[[n]] + 
      gammaL[n - 1, s, omega, m, a] coeffs[[n - 1]]) / alphaL[n - 1, s, omega, m, a],
    {n, 2, nMax}
  ];
  coeffs
];

evaluateLeaverRadial[s_, omega_, m_, a_, lambda_, r_, nMax_:100] := Module[
  {rp = KerrRplus[a], rm = KerrRminus[a], coeffs, xL, prefactor, seriesSum, sp},
  
  sp = sigmaPlus[omega, m, a];
  coeffs = computeLeaverCoeffs[s, omega, m, a, lambda, nMax];
  xL = (r - rp) / (r - rm);
  
  prefactor = Exp[I omega r] (r - rp)^(-s - I sp) (r - rm)^(-1 - s + 2 I omega + I sp);
  seriesSum = Sum[coeffs[[n + 1]] xL^n, {n, 0, nMax}];
  
  prefactor * seriesSum
];

(* Test: Schwarzschild l=2, m=2, n=0 *)
Print["--- Leaver series evaluation: Schwarzschild l=2, m=2, n=0 ---\n"];

omega0 = 0.37367168441804105 - 0.08896231568893471 I;
lambda0 = 4.0;
s = -2;

Print["omega = ", omega0];
Print["lambda = ", lambda0];

testR = {3.0, 5.0, 10.0, 50.0, 100.0};

Print["\n| r | Re[R(r)] | Im[R(r)] | |R(r)| |"];
Print["|---|----------|----------|--------|"];

Do[
  Rval = evaluateLeaverRadial[s, omega0, 2, 0, lambda0, r];
  Print["| ", r, " | ", Re[Rval], " | ", Im[Rval], " | ", Abs[Rval], " |"],
  {r, testR}
];

(* Convergence check *)
Print["\n--- Convergence test at r=5 ---"];
Do[
  Rval = evaluateLeaverRadial[s, omega0, 2, 0, lambda0, 5.0, nMax];
  Print["nMax=", nMax, ": R(5) = ", Rval],
  {nMax, {20, 50, 100, 150, 200}}
];

(* Test: Kerr a=0.5 (using adiabatic QNM result) *)
Print["\n--- Leaver series evaluation: Kerr a=0.5, l=2, m=2, n=0 ---\n"];

omegaKerr = 0.4641230259759386 - 0.085638834988063 I;
lambdaKerr = 3.34226027947869;

Print["omega = ", omegaKerr];
Print["lambda (Alm) = ", lambdaKerr];

Do[
  Rval = evaluateLeaverRadial[s, omegaKerr, 2, 0.5, lambdaKerr, r];
  Print["r=", r, ": R(r) = ", Rval, ", |R| = ", Abs[Rval]],
  {r, {3.0, 5.0, 10.0}}
];

(* Convergence for Kerr *)
Print["\n--- Convergence test at r=5 for Kerr a=0.5 ---"];
Do[
  Rval = evaluateLeaverRadial[s, omegaKerr, 2, 0.5, lambdaKerr, 5.0, nMax];
  Print["nMax=", nMax, ": R(5) = ", Rval, ", |R| = ", Abs[Rval]],
  {nMax, {20, 50, 100, 200}}
];

(* s=+2 radial function (Hertz potential) *)
Print["\n--- s=+2 Leaver series (Hertz potential radial part) ---\n"];

Do[
  Rval = evaluateLeaverRadial[2, omega0, 2, 0, lambda0, r, 100];
  Print["r=", r, ": R_{+2}(r) = ", Rval, ", |R| = ", Abs[Rval]],
  {r, {3.0, 5.0, 10.0}}
];

Print["\n=== BHPT Teukolsky Prototype Complete ==="];
