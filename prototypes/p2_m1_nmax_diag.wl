(* Diagnostic: how does nMax affect the CF root? *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];

(* Coefficients *)
bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];
kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

(* Backward CF *)
backCF[alpF_, betF_, gamF_, start_, nMax_] := Module[{r = 0, k},
  Do[r = -alpF[k - 1] gamF[k] / (betF[k] + r), {k, nMax, start, -1}];
  r
];

leaverR[w_, Alm_, s_, m_, a_, nMax_] := Module[{down},
  down = backCF[Function[k, Evaluate[aR[k, w, s, m, a]]], Function[k, Evaluate[bR[k, w, Alm, s, m, a]]], Function[k, Evaluate[gR[k, w, s, m, a]]], 1, nMax];
  bR[0, w, Alm, s, m, a] + down
];

leaverAn[w_, Alm_, s_, m_, a_, nMax_] := Module[{down},
  down = backCF[Function[k, Evaluate[aA[k, w, s, m, a]]], Function[k, Evaluate[bA[k, w, Alm, s, m, a]]], Function[k, Evaluate[gA[k, w, s, m, a]]], 1, nMax];
  bA[0, w, Alm, s, m, a] + down
];

s = -2; m = 2;
a = 0.3;
omBHPT = Quiet[QuasiNormalMode[s, 2, m, 0, a]];
AlmGuess = (2 + 1/2)^2 - (a omBHPT)^2/2 (1 - (m/(2 + 1/2))^2);

Print["BHPT omega: ", omBHPT];
Print["AlmGuess: ", AlmGuess];

(* Evaluate CF at BHPT seed for different nMax *)
Print["\n--- CF values at BHPT seed vs nMax ---"];
Do[
  fR = leaverR[omBHPT, AlmGuess, s, m, a, nm];
  fA = leaverAn[omBHPT, AlmGuess, s, m, a, nm];
  Print["nMax=", nm, ": |fR|=", Abs[fR], " |fA|=", Abs[fA]];
, {nm, {20, 50, 100, 200, 300, 500}}];

(* The KerrAinit guess might be wrong. Let me search for the right Alm *)
Print["\n--- Scanning Alm for minimum |fA| at BHPT omega ---"];
Do[
  fA = leaverAn[omBHPT, testAlm, s, m, a, 100];
  Print["  Alm=", testAlm, ": |fA|=", Abs[fA]];
, {testAlm, Range[0, 8, 0.5]}];

(* Newton on angular only, trying different seeds *)
Print["\n--- Angular Newton from different seeds ---"];
Do[
  AlmTry = seedAlm;
  Do[
    fA = leaverAn[omBHPT, AlmTry, s, m, a, 100];
    h = 1*^-8;
    dfA = (leaverAn[omBHPT, AlmTry + h, s, m, a, 100] - leaverAn[omBHPT, AlmTry - h, s, m, a, 100])/(2 h);
    AlmTry = AlmTry - fA/dfA;
    If[Abs[fA] < 1*^-12, Break[]];
  , {10}];
  fRcheck = leaverR[omBHPT, AlmTry, s, m, a, 100];
  Print["  seed=", seedAlm, " → Alm=", AlmTry, " |fA|=", Abs[leaverAn[omBHPT, AlmTry, s, m, a, 100]],
    " |fR|=", Abs[fRcheck]];
, {seedAlm, {0, 2, 4, 5, 6, 8}}];

(* Try the angular eigenvalue from Mathematica built-in *)
Print["\n--- Using SpinWeightedSpheroidalEigenvalue ---"];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "SpinWeightedSpheroidalHarmonics"}]];
Quiet[Get[FileNameJoin[{baseDir, "refs", "SpinWeightedSpheroidalHarmonics", "Kernel", "SpinWeightedSpheroidalHarmonics.m"}]]];

swEV = SpinWeightedSpheroidalEigenvalue[s, 2, m, a omBHPT];
Print["SWSH eigenvalue: ", swEV];
Print["SWSH + s(s+1): ", swEV + s(s + 1)];

(* Test angular CF at SWSH eigenvalue *)
fA1 = leaverAn[omBHPT, swEV, s, m, a, 100];
fA2 = leaverAn[omBHPT, swEV + s(s + 1), s, m, a, 100];
fA3 = leaverAn[omBHPT, swEV - s(s + 1), s, m, a, 100];
Print["|fA(SWSH)|  = ", Abs[fA1]];
Print["|fA(SWSH+6)|= ", Abs[fA2]];
Print["|fA(SWSH-6)|= ", Abs[fA3]];

(* The correct mapping might be different *)
(* Let me check: what Alm gives |fA|=0 AND |fR|=0 simultaneously? *)
Print["\n--- Coupled search with FindRoot at MP, nMax=100 ---"];
sol = FindRoot[
  {Re[leaverR[ox + I oy, ax + I ay, s, m, a, 100]] == 0,
   Im[leaverR[ox + I oy, ax + I ay, s, m, a, 100]] == 0,
   Re[leaverAn[ox + I oy, ax + I ay, s, m, a, 100]] == 0,
   Im[leaverAn[ox + I oy, ax + I ay, s, m, a, 100]] == 0},
  {ox, Re[omBHPT]}, {oy, Im[omBHPT]},
  {ax, Re[AlmGuess]}, {ay, Im[AlmGuess]}
];
omSol = ox + I oy /. sol;
AlmSol = ax + I ay /. sol;
Print["omega_sol = ", omSol, " |diff from BHPT| = ", Abs[omSol - omBHPT]];
Print["Alm_sol   = ", AlmSol];

(* Try with SWSH seed *)
Print["\nWith SWSH seed:"];
sol2 = FindRoot[
  {Re[leaverR[ox + I oy, ax + I ay, s, m, a, 100]] == 0,
   Im[leaverR[ox + I oy, ax + I ay, s, m, a, 100]] == 0,
   Re[leaverAn[ox + I oy, ax + I ay, s, m, a, 100]] == 0,
   Im[leaverAn[ox + I oy, ax + I ay, s, m, a, 100]] == 0},
  {ox, Re[omBHPT]}, {oy, Im[omBHPT]},
  {ax, Re[swEV + s(s+1)]}, {ay, Im[swEV + s(s+1)]}
];
omSol2 = ox + I oy /. sol2;
AlmSol2 = ax + I ay /. sol2;
Print["omega_sol = ", omSol2, " |diff from BHPT| = ", Abs[omSol2 - omBHPT]];
Print["Alm_sol   = ", AlmSol2];

Print["\nDone"];
