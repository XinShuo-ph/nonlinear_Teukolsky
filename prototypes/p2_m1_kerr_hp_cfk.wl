(* Plan 2 M1: HP Kerr QNM using Mathematica's ContinuedFractionK *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];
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

nMax = 300;

leaverR[w_, Alm_, s_, m_, a_] := bR[0, w, Alm, s, m, a] + ContinuedFractionK[-aR[i - 1, w, s, m, a] gR[i, w, s, m, a], bR[i, w, Alm, s, m, a], {i, 1, nMax}];
leaverAn[w_, Alm_, s_, m_, a_] := bA[0, w, Alm, s, m, a] + ContinuedFractionK[-aA[i - 1, w, s, m, a] gA[i, w, s, m, a], bA[i, w, Alm, s, m, a], {i, 1, nMax}];

(* Quick test: Schwarzschild with known HP omega *)
Print["=== Quick test: ContinuedFractionK at Schwarzschild ==="];
s = -2; l = 2; m = 2;
wp = 50;
omS = SetPrecision[omegaHP220, wp];
AlmS = SetPrecision[l(l + 1) - s(s - 1), wp];
fRS = leaverR[omS, AlmS, s, m, SetPrecision[0, wp]];
Print["Schwarzschild |Leaver_R| = ", ScientificForm[Abs[N[fRS]], 3]];

(* Test at a=0.3 using BHPT seed *)
Print["\n=== Test: CFK at Kerr a=0.3 ==="];
omBHPT = SetPrecision[-0.34133292557061784 - 0.0891845500063452 I, wp];
AlmBHPT = SetPrecision[4.265931474603221 + 0.06736641477969281 I, wp];
fR03 = leaverR[omBHPT, AlmBHPT, s, m, SetPrecision[3/10, wp]];
fA03 = leaverAn[omBHPT, AlmBHPT, s, m, SetPrecision[3/10, wp]];
Print["a=0.3 BHPT seed: |Leaver_R| = ", ScientificForm[Abs[N[fR03]], 3], " |Leaver_A| = ", ScientificForm[Abs[N[fA03]], 3]];

(* HP Newton *)
Print["\n=== HP Newton refinement at a=0.3 (WP=", wp, ") ==="];
omHP = omBHPT; AlmHP = AlmBHPT;
aHP = SetPrecision[3/10, wp];
h = SetPrecision[10^(-17), wp];
Do[
  fR = leaverR[omHP, AlmHP, s, m, aHP];
  fA = leaverAn[omHP, AlmHP, s, m, aHP];
  JRo = (leaverR[omHP + h, AlmHP, s, m, aHP] - leaverR[omHP - h, AlmHP, s, m, aHP])/(2 h);
  JRa = (leaverR[omHP, AlmHP + h, s, m, aHP] - leaverR[omHP, AlmHP - h, s, m, aHP])/(2 h);
  JAo = (leaverAn[omHP + h, AlmHP, s, m, aHP] - leaverAn[omHP - h, AlmHP, s, m, aHP])/(2 h);
  JAa = (leaverAn[omHP, AlmHP + h, s, m, aHP] - leaverAn[omHP, AlmHP - h, s, m, aHP])/(2 h);
  det = JRo JAa - JRa JAo;
  dom = -(fR JAa - fA JRa)/det;
  dAlm = -(fA JRo - fR JAo)/det;
  omHP = SetPrecision[omHP + dom, wp];
  AlmHP = SetPrecision[AlmHP + dAlm, wp];
  Print["iter ", it, ": |dom|=", ScientificForm[Abs[N[dom]], 3], " |dAlm|=", ScientificForm[Abs[N[dAlm]], 3], " |fR|=", ScientificForm[Abs[N[fR]], 3]];
  If[Max[Abs[N[dom]], Abs[N[dAlm]]] < 10^(-30), Print["CONVERGED"]; Break[]];
, {it, 1, 10}];

omConv = If[Re[N[omHP]] < 0, -Conjugate[omHP], omHP];
Print["\nHP omega = ", N[omConv, 25]];
Print["HP Alm   = ", N[AlmHP, 25]];
Print["BHPT     = ", Quiet[QuasiNormalMode[s, l, m, 0, 0.3]]];
Print["\nDone"];
