(* Diagnostic: compare backward CF vs BHPT CF at known solutions *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];

(* My coefficients *)
bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];
kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

(* BHPT private functions *)
leaver31 = Symbol["QuasiNormalModes`Private`Leaver31"];
leaver31ang = Symbol["QuasiNormalModes`Private`Leaver31ang"];
contFracfreq = Symbol["QuasiNormalModes`Private`ContFracfreq"];
contFracang = Symbol["QuasiNormalModes`Private`ContFracang"];

s = -2; m = 2; a = 0.3;

(* BHPT solution (from v6 output, sign-flipped back) *)
omBHPT = -0.34133292557061784 - 0.0891845500063452 I; (* negative Re *)
AlmBHPT = 4.265931474603221 + 0.06736641477969281 I;

(* My solution *)
omMine = 0.41952668176385155 - 0.08772927189431197 I;
AlmMine = 3.6531371723398878 + 0.0751274411660995 I;

Print["=== Comparing CF implementations ===\n"];

(* BHPT ContFrac at their solution *)
bhptTailR = contFracfreq[omBHPT, AlmBHPT, s, m, a, 0];
bhptTailA = contFracang[omBHPT, AlmBHPT, s, m, a, 0];
Print["BHPT ContFrac at BHPT solution:"];
Print["  tail_R = ", bhptTailR];
Print["  tail_A = ", bhptTailA];

(* My backward CF at their solution *)
backCF[alpF_, betF_, gamF_, start_, nMax_] := Module[{r = 0, k},
  Do[r = -alpF[k - 1] gamF[k] / (betF[k] + r), {k, nMax, start, -1}];
  r
];

myTailR = backCF[
  Function[k, aR[k, omBHPT, s, m, a]],
  Function[k, bR[k, omBHPT, AlmBHPT, s, m, a]],
  Function[k, gR[k, omBHPT, s, m, a]],
  1, 100];
Print["\nMy backward CF (nMax=100) at BHPT solution:"];
Print["  tail_R = ", myTailR];

myTailR500 = backCF[
  Function[k, aR[k, omBHPT, s, m, a]],
  Function[k, bR[k, omBHPT, AlmBHPT, s, m, a]],
  Function[k, gR[k, omBHPT, s, m, a]],
  1, 500];
Print["  tail_R (nMax=500) = ", myTailR500];

Print["\nDifference: |BHPT - mine(100)| = ", Abs[bhptTailR - myTailR]];
Print["Difference: |BHPT - mine(500)| = ", Abs[bhptTailR - myTailR500]];

(* Now check the full Leaver condition *)
Print["\n--- Full Leaver condition at BHPT solution ---"];
bhptFullR = leaver31[Re[omBHPT] + I Im[omBHPT], Re[AlmBHPT] + I Im[AlmBHPT], s, m, a, 0];
bhptFullA = leaver31ang[Re[omBHPT] + I Im[omBHPT], Re[AlmBHPT] + I Im[AlmBHPT], s, m, a, 0];
Print["BHPT Leaver31: |fR|=", Abs[bhptFullR], " |fA|=", Abs[bhptFullA]];

myFullR = bR[0, omBHPT, AlmBHPT, s, m, a] + myTailR;
myFullR500 = bR[0, omBHPT, AlmBHPT, s, m, a] + myTailR500;
Print["My full (100): |fR|=", Abs[myFullR]];
Print["My full (500): |fR|=", Abs[myFullR500]];

(* Also test at my solution *)
Print["\n--- Full Leaver condition at MY solution ---"];
bhptAtMine = leaver31[Re[omMine] + I Im[omMine], Re[AlmMine] + I Im[AlmMine], s, m, a, 0];
Print["BHPT Leaver31 at my sol: |fR|=", Abs[bhptAtMine]];

myAtMine = bR[0, omMine, AlmMine, s, m, a] + backCF[
  Function[k, aR[k, omMine, s, m, a]],
  Function[k, bR[k, omMine, AlmMine, s, m, a]],
  Function[k, gR[k, omMine, s, m, a]], 1, 500];
Print["My full at my sol: |fR|=", Abs[myAtMine]];

Print["\n=== Conclusion: do BHPT and my CF agree? ==="];
Print["If they disagree, the coefficient formulas are different.\n"];

(* Direct comparison of beta coefficients *)
Print["--- Coefficient comparison ---"];
(* BHPT uses betafreq which is defined with betafreq[i, omega, Alm, s, m, a] *)
bhptBeta = Symbol["QuasiNormalModes`Private`\[Beta]freq"];
bhptAlpha = Symbol["QuasiNormalModes`Private`\[Alpha]freq"];
bhptGamma = Symbol["QuasiNormalModes`Private`\[Gamma]freq"];

Do[
  myA = aR[i, omBHPT, s, m, a];
  myB = bR[i, omBHPT, AlmBHPT, s, m, a];
  myG = gR[i, omBHPT, s, m, a];
  bA = bhptAlpha[i, omBHPT, s, m, a];
  bB = bhptBeta[i, omBHPT, AlmBHPT, s, m, a];
  bG = bhptGamma[i, omBHPT, s, m, a];
  Print["i=", i, ": alpha: mine=", myA, " BHPT=", bA, " |diff|=", Abs[myA - bA]];
  Print["        beta:  mine=", myB, " BHPT=", bB, " |diff|=", Abs[myB - bB]];
  Print["        gamma: mine=", myG, " BHPT=", bG, " |diff|=", Abs[myG - bG]];
, {i, 0, 2}];

Print["\nDone"];
