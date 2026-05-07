(* Plan 2 M1: HP Kerr QNM v5 — direct HP refinement from BHPT seeds *)
(* Strategy: get machine-precision Kerr QNM from BHPT, then Newton-refine *)
(* at WorkingPrecision using coupled Leaver CFs *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];

(* BHPT Kerr coefficients (M=1) *)
bK[a_] := Sqrt[4 - 4 a^2];
aR[i_, w_, s_, m_, a_] := i^2 + (2 - s - 2 I w - 2 I (2 w - a m)/bK[a]) i + 1 - s - 2 I w - 2 I (2 w - a m)/bK[a];
bR[i_, w_, Alm_, s_, m_, a_] := -2 i^2 + (-2 + 2(4 + bK[a]) I w + 4 I (2 w - a m)/bK[a]) i + (16 + 4 bK[a] - a^2) w^2 - s - 1 - 2 a m w - Alm + (4 + bK[a]) I w + (8 w + 2 I)(2 w - a m)/bK[a];
gR[i_, w_, s_, m_, a_] := i^2 + (s - 6 I w - 2 I (2 w - a m)/bK[a]) i - 8 w^2 - 4 I w s - 8 w (2 w - a m)/bK[a];

kk1[m_, s_] := Abs[m - s]/2;
kk2[m_, s_] := Abs[m + s]/2;
aA[i_, w_, s_, m_, a_] := -2(i + 1)(i + 2 kk1[m, s] + 1);
bA[i_, w_, Alm_, s_, m_, a_] := i(i - 1) + 2 i(kk1[m, s] + kk2[m, s] + 1 - 2 a w) - (2 a w(2 kk1[m, s] + s + 1) - (kk1[m, s] + kk2[m, s])(kk1[m, s] + kk2[m, s] + 1)) - (a^2 w^2 + s(s + 1) + Alm);
gA[i_, w_, s_, m_, a_] := 2 a w(i + kk1[m, s] + kk2[m, s] + s);

(* CF tail via backward recursion *)
backCF[alpF_, betF_, gamF_, start_, nMax_] := Module[{r = 0, k},
  Do[r = -alpF[k - 1] gamF[k] / (betF[k] + r), {k, nMax, start, -1}];
  r
];

leaverR[w_, Alm_, s_, m_, a_, nInv_, nMax_] := Module[{down, up = 0, i},
  down = backCF[Function[k, aR[k, w, s, m, a]], Function[k, bR[k, w, Alm, s, m, a]], Function[k, gR[k, w, s, m, a]], nInv + 1, nMax];
  Do[up = -aR[nInv - i, w, s, m, a] gR[nInv - i + 1, w, s, m, a] / (bR[nInv - i, w, Alm, s, m, a] + up), {i, 1, nInv}];
  bR[nInv, w, Alm, s, m, a] + up + down
];

leaverA[w_, Alm_, s_, m_, a_, nInv_, nMax_] := Module[{down, up = 0, i},
  down = backCF[Function[k, aA[k, w, s, m, a]], Function[k, bA[k, w, Alm, s, m, a]], Function[k, gA[k, w, s, m, a]], nInv + 1, nMax];
  Do[up = -aA[nInv - i, w, s, m, a] gA[nInv - i + 1, w, s, m, a] / (bA[nInv - i, w, Alm, s, m, a] + up), {i, 1, nInv}];
  bA[nInv, w, Alm, s, m, a] + up + down
];

(* === Test: do the CFs give ~0 at BHPT machine-precision seeds? === *)
Print["=== Testing Kerr CFs at BHPT Seeds ===\n"];
s = -2; l = 2; m = 2;
nMax = 300;

Do[
  omMP = Quiet[QuasiNormalMode[s, l, m, 0, aVal]];
  (* Get angular eigenvalue via Mathematica's built-in *)
  swEV = SpheroidalEigenvalue[s, l, aVal omMP];
  (* BHPT's Alm = swEV + s(s+1) from the definition in the angular coefficients *)
  (* Actually: bA involves -(a²ω² + s(s+1) + Alm), and the standard eigenvalue is *)
  (* swEV = SpheroidalEigenvalue[s,l,gamma] where gamma = a*omega *)
  (* The angular equation: Alm is defined such that the CF = 0 *)
  (* Need to find what maps swEV to Alm *)
  (* From BHPT code: bA[0,w,Alm,s,m,a] at n=0 with k1=|m-s|/2, k2=|m+s|/2: *)
  (*   0 + 0 - (2aw(2k1+s+1) - (k1+k2)(k1+k2+1)) - (a²w² + s(s+1) + Alm) *)
  (* For s=-2,m=2: k1=2,k2=0 *)
  (*   -(2aw(4-2+1) - 2*3) - (a²w² + 6 + Alm) = -(6aw-6) - a²w² - 6 - Alm *)
  (*   = -6aw + 6 - a²w² - 6 - Alm = -6aw - a²w² - Alm *)
  (* So Alm = -(bA[0] + 6aw + a²w²) when bA[0]=0 *)
  (* Hmm, this is getting circular. Let me just find Alm numerically *)

  (* Use Newton on angular CF to find Alm from swEV as initial guess *)
  almGuess = swEV + s(s + 1);
  
  (* Evaluate CFs *)
  fRtest = leaverR[omMP, almGuess, s, m, aVal, 0, nMax];
  fAtest = leaverA[omMP, almGuess, s, m, aVal, 0, nMax];
  Print["a=", aVal, ": |fR|=", Abs[fRtest], " |fA|=", Abs[fAtest], " Alm_guess=", almGuess];
, {aVal, {0.1, 0.3, 0.5, 0.7}}];

(* Try Alm = swEV without the s(s+1) offset *)
Print["\nWith Alm = SpheroidalEigenvalue (no offset):"];
Do[
  omMP = Quiet[QuasiNormalMode[s, l, m, 0, aVal]];
  swEV = SpheroidalEigenvalue[s, l, aVal omMP];
  fRtest = leaverR[omMP, swEV, s, m, aVal, 0, nMax];
  fAtest = leaverA[omMP, swEV, s, m, aVal, 0, nMax];
  Print["a=", aVal, ": |fR|=", Abs[fRtest], " |fA|=", Abs[fAtest], " Alm=", swEV];
, {aVal, {0.1, 0.3, 0.5, 0.7}}];

(* Try various offsets *)
Print["\nSearching for correct Alm mapping at a=0.3:"];
omMP = Quiet[QuasiNormalMode[s, l, m, 0, 0.3]];
swEV = SpheroidalEigenvalue[s, l, 0.3 omMP];
Print["SpheroidalEigenvalue = ", swEV];
Do[
  testAlm = swEV + offset;
  fA = leaverA[omMP, testAlm, s, m, 0.3, 0, nMax];
  Print["  offset=", offset, ": Alm=", testAlm, " |fA|=", Abs[fA]];
, {offset, {-6, -4, -2, 0, 2, 4, 6}}];

(* Direct Newton search for Alm at a=0.3 *)
Print["\nNewton search for Alm at a=0.3:"];
AlmSearch = swEV;
Do[
  fA = leaverA[omMP, AlmSearch, s, m, 0.3, 0, nMax];
  h = 1*^-8;
  dfA = (leaverA[omMP, AlmSearch + h, s, m, 0.3, 0, nMax] - leaverA[omMP, AlmSearch - h, s, m, 0.3, 0, nMax])/(2 h);
  AlmSearch = AlmSearch - fA/dfA;
  Print["  iter ", it, ": Alm=", AlmSearch, " |fA|=", Abs[fA]];
  If[Abs[fA] < 1*^-10, Break[]];
, {it, 1, 10}];

(* Check radial CF at converged Alm *)
fRconv = leaverR[omMP, AlmSearch, s, m, 0.3, 0, nMax];
Print["Radial CF at converged: |fR| = ", Abs[fRconv]];

(* Now do coupled Newton refinement at WP=100 *)
Print["\n=== HP Newton Refinement at a=0.3 ==="];
wp = 100;
omHP = SetPrecision[omMP, wp];
AlmHP = SetPrecision[AlmSearch, wp];
aHP = SetPrecision[3/10, wp];

Do[
  h = SetPrecision[10^(-33), wp];
  fR = leaverR[omHP, AlmHP, s, m, aHP, 0, nMax];
  fA = leaverA[omHP, AlmHP, s, m, aHP, 0, nMax];
  
  JRo = (leaverR[omHP + h, AlmHP, s, m, aHP, 0, nMax] - leaverR[omHP - h, AlmHP, s, m, aHP, 0, nMax])/(2 h);
  JRa = (leaverR[omHP, AlmHP + h, s, m, aHP, 0, nMax] - leaverR[omHP, AlmHP - h, s, m, aHP, 0, nMax])/(2 h);
  JAo = (leaverA[omHP + h, AlmHP, s, m, aHP, 0, nMax] - leaverA[omHP - h, AlmHP, s, m, aHP, 0, nMax])/(2 h);
  JAa = (leaverA[omHP, AlmHP + h, s, m, aHP, 0, nMax] - leaverA[omHP, AlmHP - h, s, m, aHP, 0, nMax])/(2 h);
  
  det = JRo JAa - JRa JAo;
  dom = -(fR JAa - fA JRa)/det;
  dAlm = -(fA JRo - fR JAo)/det;
  
  omHP = SetPrecision[omHP + dom, wp];
  AlmHP = SetPrecision[AlmHP + dAlm, wp];
  
  maxD = Max[Abs[N[dom]], Abs[N[dAlm]]];
  Print["Iter ", it, ": |fR|=", ScientificForm[Abs[N[fR]], 3],
    " |fA|=", ScientificForm[Abs[N[fA]], 3],
    " |dom|=", ScientificForm[Abs[N[dom]], 3],
    " |dAlm|=", ScientificForm[Abs[N[dAlm]], 3]];
  If[maxD < 10^(-50), Print["  CONVERGED"]; Break[]];
, {it, 1, 15}];

Print["\nFinal HP Kerr QNM (a=0.3):"];
Print["  omega = ", N[omHP, 20]];
Print["  Alm   = ", N[AlmHP, 15]];
Print["  Prec  = ", Precision[omHP]];
Print["  BHPT  = ", omMP];

Print["\n=== Done ==="];
