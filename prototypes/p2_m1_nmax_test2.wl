(* Simplified nMax convergence: evaluate CF residual at known solution *)

bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];

s = -2; m = 2;
wp = 50;
om = SetPrecision[41952668177653178779677629904221625552/100000000000000000000000000000000000000 - 8772927185223104988983426780397529365/100000000000000000000000000000000000000 I, wp];
Alm = SetPrecision[41359/10 + 655/10000 I, wp];
aHP = SetPrecision[3/10, wp];

Print["=== CF tail convergence at a=0.3, WP=50 ==="];
Print["Testing omega = ", N[om, 15], "\n"];

Do[
  cf = Quiet[ContinuedFractionK[-aR[i - 1, om, s, m, aHP] gR[i, om, s, m, aHP], bR[i, om, Alm, s, m, aHP], {i, 1, nc}]];
  residual = bR[0, om, Alm, s, m, aHP] + cf;
  Print["nCF=", PaddedForm[nc, 5], ": CF tail=", N[cf, 15], " |residual|=", ScientificForm[Abs[N[residual]], 5]];
, {nc, {50, 100, 200, 300, 500}}];

Print["\nDone"];
