(* nMax convergence test: confirm HP QNMs are converged in CF truncation *)

baseDir = Directory[];
Get["tests/qnm_hp_value.m"];

bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];
kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

hpSolve[omSeed_, AlmSeed_, s_, m_, a_, wp_, nc_] := Module[
  {omHP, AlmHP, aHP, h, fR, fA, JRo, JRa, JAo, JAa, det, dom, dAlm, maxD},
  aHP = SetPrecision[a, wp];
  omHP = SetPrecision[omSeed, wp];
  AlmHP = SetPrecision[AlmSeed, wp];
  h = SetPrecision[10^(-17), wp];
  Do[
    fR = bR[0, omHP, AlmHP, s, m, aHP] + ContinuedFractionK[-aR[i - 1, omHP, s, m, aHP] gR[i, omHP, s, m, aHP], bR[i, omHP, AlmHP, s, m, aHP], {i, 1, nc}];
    fA = bA[0, omHP, AlmHP, s, m, aHP] + ContinuedFractionK[-aA[i - 1, omHP, s, m, aHP] gA[i, omHP, s, m, aHP], bA[i, omHP, AlmHP, s, m, aHP], {i, 1, nc}];
    JRo = (bR[0, omHP + h, AlmHP, s, m, aHP] + ContinuedFractionK[-aR[i - 1, omHP + h, s, m, aHP] gR[i, omHP + h, s, m, aHP], bR[i, omHP + h, AlmHP, s, m, aHP], {i, 1, nc}] -
           bR[0, omHP - h, AlmHP, s, m, aHP] - ContinuedFractionK[-aR[i - 1, omHP - h, s, m, aHP] gR[i, omHP - h, s, m, aHP], bR[i, omHP - h, AlmHP, s, m, aHP], {i, 1, nc}])/(2 h);
    JRa = (bR[0, omHP, AlmHP + h, s, m, aHP] + ContinuedFractionK[-aR[i - 1, omHP, s, m, aHP] gR[i, omHP, s, m, aHP], bR[i, omHP, AlmHP + h, s, m, aHP], {i, 1, nc}] -
           bR[0, omHP, AlmHP - h, s, m, aHP] - ContinuedFractionK[-aR[i - 1, omHP, s, m, aHP] gR[i, omHP, s, m, aHP], bR[i, omHP, AlmHP - h, s, m, aHP], {i, 1, nc}])/(2 h);
    JAo = (bA[0, omHP + h, AlmHP, s, m, aHP] + ContinuedFractionK[-aA[i - 1, omHP + h, s, m, aHP] gA[i, omHP + h, s, m, aHP], bA[i, omHP + h, AlmHP, s, m, aHP], {i, 1, nc}] -
           bA[0, omHP - h, AlmHP, s, m, aHP] - ContinuedFractionK[-aA[i - 1, omHP - h, s, m, aHP] gA[i, omHP - h, s, m, aHP], bA[i, omHP - h, AlmHP, s, m, aHP], {i, 1, nc}])/(2 h);
    JAa = (bA[0, omHP, AlmHP + h, s, m, aHP] + ContinuedFractionK[-aA[i - 1, omHP, s, m, aHP] gA[i, omHP, s, m, aHP], bA[i, omHP, AlmHP + h, s, m, aHP], {i, 1, nc}] -
           bA[0, omHP, AlmHP - h, s, m, aHP] - ContinuedFractionK[-aA[i - 1, omHP, s, m, aHP] gA[i, omHP, s, m, aHP], bA[i, omHP, AlmHP - h, s, m, aHP], {i, 1, nc}])/(2 h);
    det = JRo JAa - JRa JAo;
    dom = -(fR JAa - fA JRa)/det;
    dAlm = -(fA JRo - fR JAo)/det;
    omHP += dom; AlmHP += dAlm;
    maxD = Max[Abs[N[dom]], Abs[N[dAlm]]];
    If[maxD < 10^(-30), Break[]];
  , {it, 1, 15}];
  {omHP, AlmHP}
];

Print["=== nMax convergence test at a=0.3, WP=50 ===\n"];
s = -2; l = 2; m = 2;
wp = 50;
omSeed = SetPrecision[0.41953 - 0.0877 I, wp];
AlmSeed = SetPrecision[4.13 + 0.065 I, wp];

Do[
  {omN, AlmN} = Quiet[hpSolve[omSeed, AlmSeed, s, m, SetPrecision[3/10, wp], wp, nc]];
  omC = If[Re[N[omN]] < 0, -Conjugate[omN], omN];
  Print["nCF=", PaddedForm[nc, 4], ": Re[om]=", N[Re[omC], 25], " Im[om]=", N[Im[omC], 25]];
, {nc, {100, 200, 300, 500, 800}}];

Print["\nDone"];
