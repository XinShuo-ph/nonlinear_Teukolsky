(* Diagnostic: Compare our Leaver recurrence coefficients with BHPT's *)

$Path = Prepend[$Path, FileNameJoin[{DirectoryName[$InputFileName], "..", "packages"}]];
Needs["KerrGeometry`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];

M = 1; s = 2; l = 2; m = 2;
omega = LeaverQNM[s, l, m, 0, 0]["omega"];
Print["omega = ", omega];

(* BHPT Schwarzschild recurrence coefficients (directly from QuasiNormalModes.m) *)
betaBHPT = s^2 - 1;
alphaBHPT[i_, w_] := i^2 - 4 M I w i + 2 i - 4 M I w + 1;
deltaBHPT[i_, w_] := -2 i^2 - (2 - 16 M I w) i + 32 M^2 w^2 + 8 M I w - l (l + 1) + betaBHPT;
gammaBHPT[i_, w_] := i^2 - 8 M I w i - 16 M^2 w^2 - betaBHPT - 1;

(* Our Kerr-parametrized recurrence (from TeukolskyRadial.wl) *)
a = 0;
rp = KerrRplus[a]; (* = 2 *)
rm = KerrRminus[a]; (* = 0 *)
sp = If[a == 0, 2 M omega, (omega rp - a m/2)/Sqrt[1 - a^2]];
b = If[a == 0, 1.0, Sqrt[1 - a^2]];

c0 = 1 - s - 2 I sp;
c1 = -4 + 4 I sp + 4 I rp omega;
c2 = s + 3 - 4 I omega - 2 I sp;
c3 = 4 omega^2 (2 + 2 b) - 0 - 4 a m omega - s - 1 + 2 (1 + b) I omega + (8 omega + 2 I) sp;
c4 = s + 1 - (2 s + 1) I omega - (8 omega + 2 I) sp;

alphaOurs[n_] := n^2 + (c0 + 1) n + c0;
betaOurs[n_] := -2 n^2 + (2 + c1) n + c3;
gammaOurs[n_] := n^2 + (c2 - 3) n + c4 - c2 + 2;

Print["\n=== Coefficient comparison at omega for s=", s, ", l=", l, " ==="];
Print["sp = ", sp, ", b = ", b];
Print["c0 = ", c0, ", c1 = ", c1, ", c2 = ", c2];
Print["c3 = ", c3, ", c4 = ", c4];

Do[
  Print["\nn = ", n, ":"];
  Print["  alpha BHPT = ", alphaBHPT[n, omega] // N];
  Print["  alpha Ours = ", alphaOurs[n] // N];
  Print["  alpha diff = ", (alphaBHPT[n, omega] - alphaOurs[n]) // N];
  Print["  delta BHPT = ", deltaBHPT[n, omega] // N];
  Print["  beta  Ours = ", betaOurs[n] // N];
  Print["  delta diff = ", (deltaBHPT[n, omega] - betaOurs[n]) // N];
  Print["  gamma BHPT = ", gammaBHPT[n, omega] // N];
  Print["  gamma Ours = ", gammaOurs[n] // N];
  Print["  gamma diff = ", (gammaBHPT[n, omega] - gammaOurs[n]) // N];
, {n, 0, 3}];

(* Now generate coefficients using both methods and compare *)
Print["\n=== Coefficient comparison for the Leaver series ==="];
nMax = 10;

(* BHPT coefficients *)
bhptCoeffs = ConstantArray[0. + 0. I, nMax + 1];
bhptCoeffs[[1]] = 1.0;
bhptCoeffs[[2]] = -deltaBHPT[0, omega]/alphaBHPT[0, omega] // N;
Do[
  bhptCoeffs[[n + 1]] = -(deltaBHPT[n - 1, omega] bhptCoeffs[[n]] + 
    gammaBHPT[n - 1, omega] bhptCoeffs[[n - 1]]) / alphaBHPT[n - 1, omega] // N;
, {n, 2, nMax}];

(* Our coefficients *)
ourCoeffs = LeaverCoefficients[s, omega, m, a, 0, nMax]; (* lambda=0 *)

Print["Coefficients (first 6):"];
Do[
  Print["  n=", n, ": BHPT=", bhptCoeffs[[n+1]], "  Ours=", ourCoeffs[[n+1]], 
    "  Ratio=", bhptCoeffs[[n+1]]/ourCoeffs[[n+1]]];
, {n, 0, 5}];

(* === NOW: Evaluate R using BHPT coefficients and compare === *)
Print["\n=== R(r) evaluation comparison at r=5 ==="];
r0 = 5.0;

(* Our R evaluation *)
Rours = LeaverRadialFunction[s, omega, m, a, 0, r0, 100];

(* BHPT R evaluation with standard Schwarzschild Leaver ansatz *)
(* Leaver (1986) for Schwarzschild uses: *)
(* R(r) = e^{i omega r} (1-2M/r)^{-s-2iMomega} sum a_n (1-2M/r)^n *)
(* Actually, the standard form uses u = 1-2M/r *)
Module[{u, prefactorBHPT, seriesBHPT},
  u = 1 - 2 M / r0;
  prefactorBHPT = Exp[I omega r0] (r0 - 2 M)^(-s - 2 I M omega) (r0)^(2 I M omega);
  seriesBHPT = Sum[bhptCoeffs[[n + 1]] u^n, {n, 0, nMax}];
  Print["Prefactor BHPT = ", prefactorBHPT];
  Print["Series BHPT (10 terms) = ", seriesBHPT];
  Print["R_BHPT = ", prefactorBHPT seriesBHPT];
];

(* Try different prefactors with BHPT coefficients *)
Module[{xL, pf1, pf2, pf3, ser},
  xL = (r0 - 2) / r0;  (* u = (r-r+)/r for Schw, same as 1-2M/r *)
  ser = Sum[bhptCoeffs[[n + 1]] xL^n, {n, 0, nMax}];
  
  pf1 = Exp[I omega r0] (r0 - 2)^(-s - 2 I omega) r0^(2 I omega);
  pf2 = Exp[I omega r0] (r0 - 2)^(-s - 2 I omega) r0^(-1 - s + 4 I omega);
  pf3 = Exp[I omega r0] (r0 - 2)^(-1 - s + I omega + I omega) r0^(-s - I omega + I omega);
  
  Print["\nWith BHPT coeffs, u = (r-2)/r, and various prefactors:"];
  Print["  pf1 = e^{iωr} (r-2)^{-s-2iω} r^{2iω}: R = ", pf1 ser];
  Print["  pf2 = e^{iωr} (r-2)^{-s-2iω} r^{-1-s+4iω}: R = ", pf2 ser];
];

Print["\nR_ours = ", Rours];

(* Our prefactor for comparison *)
Module[{xL, pfOurs, serOurs},
  xL = (r0 - 2) / (r0 - 0);  (* = (r-r+)/(r-r-) for Schw *)
  pfOurs = Exp[I omega r0] (r0 - 2)^(-s - I sp) r0^(-1 - s + 2 I omega + I sp);
  serOurs = Sum[ourCoeffs[[n + 1]] xL^n, {n, 0, nMax}];
  Print["Our prefactor: e^{iωr}(r-2)^{-s-isp} r^{-1-s+2iω+isp}"];
  Print["  sp = ", sp, ", so exponents: ", {-s - I sp, -1 - s + 2 I omega + I sp}];
  Print["  Prefactor = ", pfOurs];
  Print["  Series = ", serOurs];
  Print["  R_check = ", pfOurs serOurs];
];
