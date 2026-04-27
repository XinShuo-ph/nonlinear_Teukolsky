(* High-precision QNM via spectral method with large Ndiv *)

s = 2; l = 2;
omRef = 0.37367168441804105 - 0.08896231568893471 I;

spectralQNM[Ndiv_, Prec_] := Module[
  {ndiv, sigma, Id, Z, x, DSig, D2Sig, L1, L2, M, eigens, filtered, qnmFreqs, dists, bestIdx,
   cFn, dSig, L1a, L1b, L2a, L2b, L2c, t0 = AbsoluteTime[]},
  ndiv = Ndiv + 1;
  x[i_] := Cos[(i Pi)/Ndiv];
  sigma = N[Table[(1 + x[i])/2, {i, 0, Ndiv}], Prec];
  Id = IdentityMatrix[ndiv];
  Z = ConstantArray[0, {ndiv, ndiv}];
  cFn[i_] := If[i(i - Ndiv) == 0, 2, 1];
  dSig[i_, j_] := 2 Which[i == j && i == 0, (2 Ndiv^2 + 1)/6,
    i == j && i == Ndiv, -((2 Ndiv^2 + 1)/6),
    i == j, -x[i]/(2(1 - x[i]^2)),
    i != j, cFn[i]/cFn[j] (-1)^(i + j)/(x[i] - x[j])];
  DSig = N[Table[dSig[i, j], {i, 0, Ndiv}, {j, 0, Ndiv}], Prec];
  D2Sig = DSig.DSig;
  L1a = -((2 sigma)/(sigma + 1));
  L1b = (1 - 2 sigma^2)/(sigma + 1);
  L2a = (-l(l + 1) - sigma(1 - s^2))/(sigma + 1);
  L2b = (sigma(2 - 3 sigma))/(sigma + 1);
  L2c = (sigma^2 (1 - sigma))/(sigma + 1);
  L1 = DiagonalMatrix[L1b] . DSig + DiagonalMatrix[L1a];
  L2 = DiagonalMatrix[L2c] . D2Sig + DiagonalMatrix[L2b] . DSig + DiagonalMatrix[L2a];
  M = ArrayFlatten[{{Z, Id}, {L2, L1}}];
  eigens = Eigenvalues[M];
  filtered = Select[eigens, Im[#] < -10^(-10) && Abs[Re[#]] > 10^(-10) &];
  qnmFreqs = I/4 filtered;
  dists = Abs[# - omRef] & /@ qnmFreqs;
  bestIdx = First[Ordering[dists, 1]];
  Print["  Ndiv=", Ndiv, " Prec=", Prec, " matrix=", 2 ndiv, "x", 2 ndiv,
    " time=", Round[AbsoluteTime[] - t0, 0.1], "s"];
  qnmFreqs[[bestIdx]]
];

Print["=== Spectral convergence study ==="];
omegas = {};
Do[
  Module[{om, prec = Max[200, 2 Ndiv + 50]},
    om = spectralQNM[Ndiv, prec];
    AppendTo[omegas, {Ndiv, om}];
    Print["  omega = ", N[om, 30]];
    Print["  Precision = ", Precision[om]];
  ],
{Ndiv, {40, 60, 80, 100, 120, 150}}];

Print["\n=== Convergence analysis ==="];
Do[
  Module[{om1 = omegas[[i, 2]], om2 = omegas[[i + 1, 2]], diff, digits},
    diff = Abs[om2 - om1];
    digits = -Log10[N[diff]];
    Print["Ndiv ", omegas[[i, 1]], " -> ", omegas[[i + 1, 1]], 
      ": |diff| = ", N[diff, 5], " (", Round[digits, 0.1], " digits)"];
  ],
{i, Length[omegas] - 1}];

(* Save best result *)
bestOmega = Last[omegas][[2]];
Put[bestOmega, "tests/qnm_hp_value.m"];
Print["\nBest omega (Ndiv=", Last[omegas][[1]], "): ", N[bestOmega, 50]];
Print["Precision: ", Precision[bestOmega]];
Print["Saved to tests/qnm_hp_value.m"];
