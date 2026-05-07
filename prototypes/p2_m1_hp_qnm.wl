(* Plan 2 M1 T1.6: High-Precision QNM via Newton on Leaver CF *)
(* Fixed: use nInv=1 to avoid gamma[1]=0 singularity *)
(* Fixed: backward Leaver skips the gamma[1]=0 division *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "refs", "QuasiNormalModes"}]];
Quiet[Needs["QuasiNormalModes`"]];

(* Schwarzschild s=-2 recurrence coefficients (Leaver 1985, M=1/2 convention) *)
sa[n_, w_] := n^2 + 2 n (1 - 2 I w) + 1 - 4 I w;
sb[n_, w_] := -2 n^2 + (16 I w - 2) n + 12 w^2 - 24 I w + 3;
sg[n_, w_] := n^2 + 4 I n w - 4 I w - 1;

(* Verify: gamma[1] *)
Print["gamma[1] for general omega: ", Simplify[sg[1, w]]];
Print["  = ", sg[1, 0.37 - 0.09 I], " (should be ~0)"];

(* CF tail via backward recursion from nMax down to start *)
cfTail[om_, startIdx_, nMax_, wp_] := Module[{r = SetPrecision[0, wp], i},
  Do[
    r = SetPrecision[-sa[i - 1, om] sg[i, om] / (sb[i, om] + r), wp];
  , {i, nMax, startIdx, -1}];
  r
];

(* Leaver CF condition with n-th inversion *)
(* For nInv=1: condition = beta[1] + tail(from 2) + alpha[0]*gamma[1]/(beta[0]) *)
(* But gamma[1]=0, so the upward part vanishes: condition = beta[1] + tail(from 2) *)
(* Actually, for general nInv, the condition involves both upward and downward CFs *)
(* Standard form: beta[nInv] + R_up + R_down = 0 *)
(* R_down = -alpha[nInv]*gamma[nInv+1]/(beta[nInv+1] + ...) = tail from nInv+1 *)
(* R_up = -alpha[nInv-1]*gamma[nInv]/(beta[nInv-1] - alpha[nInv-2]*gamma[nInv-1]/(beta[nInv-2] - ...)) *)

leaverCondition[om_, nInv_, nMax_, wp_] := Module[{rDown, rUp, i},
  (* Downward CF: from nMax to nInv+1 *)
  rDown = cfTail[om, nInv + 1, nMax, wp];
  
  (* Upward CF: from 0 to nInv-1 (in the inverted direction) *)
  rUp = SetPrecision[0, wp];
  If[nInv >= 1,
    Do[
      rUp = SetPrecision[-sa[i, om] sg[i + 1, om] / (sb[i, om] + rUp), wp];
    , {i, 0, nInv - 1}];
    (* The upward contribution is: -alpha[nInv-1]*gamma[nInv]/(beta[nInv-1] + ...) *)
    (* This is already computed as rUp after the loop with i going from 0 to nInv-1 *)
    (* But we need to invert: the upward CF from the nInv position looking up *)
    (* Actually, we need: sum from j=nInv-1 down to 0 of the ratio chain *)
    (* Redo: *)
    rUp = SetPrecision[0, wp];
    Do[
      rUp = SetPrecision[-sa[i - 1, om] sg[i, om] / (sb[i - 1, om] + rUp), wp];
    , {i, nInv, 1, -1}];
  ];
  
  SetPrecision[sb[nInv, om] + rDown + rUp, wp]
];

(* Quick test: evaluate condition at known Schwarzschild QNM *)
Print["\n=== Testing Leaver CF condition ==="];
omSeed = Quiet[QuasiNormalMode[-2, 2, 2, 0, 0]];
Print["BHPT seed: ", omSeed];

(* Test with different inversions *)
Do[
  val = leaverCondition[omSeed, nInv, 100, MachinePrecision];
  Print["nInv=", nInv, ": |condition| = ", Abs[val]];
, {nInv, 0, 4}];

(* Newton-Raphson with nInv=2 (safe, avoids gamma[1]=0 region) *)
Print["\n=== Newton-Raphson HP QNM (nInv=2) ==="];
wp = 200;
nCF = 300;
nInv = 2;

omN = SetPrecision[omSeed, wp];
Print["Seed: ", N[omN, 20]];

Do[
  fVal = leaverCondition[omN, nInv, nCF, wp];
  h = SetPrecision[10^(-wp/3), wp];
  fDeriv = (leaverCondition[omN + h, nInv, nCF, wp] - 
            leaverCondition[omN - h, nInv, nCF, wp]) / (2 h);
  delta = -fVal / fDeriv;
  omN = SetPrecision[omN + delta, wp];
  Print["Iter ", iter, ": |f|=", ScientificForm[Abs[fVal], 3], 
    " |delta|=", ScientificForm[Abs[delta], 3],
    " Re[om]=", N[Re[omN], 15]];
  If[Abs[delta] < 10^(-180), Break[]];
, {iter, 1, 15}];

Print["\nFinal HP Schwarzschild QNM:"];
Print["  omega = ", N[omN, 40]];
Print["  Precision = ", Precision[omN]];

(* Verify: forward Leaver should converge *)
Print["\nForward Leaver verification:"];
aCoeff = Table[SetPrecision[0, wp], 301];
aCoeff[[1]] = SetPrecision[1, wp];
aCoeff[[2]] = SetPrecision[-sb[0, omN] / sa[0, omN], wp];
Do[
  aCoeff[[n + 1]] = SetPrecision[
    (-sb[n - 1, omN] aCoeff[[n]] - sg[n - 1, omN] aCoeff[[n - 1]]) / sa[n - 1, omN], wp];
, {n, 2, 300}];
sumAn = Total[aCoeff];
Print["  |sum(a_n)| = ", Abs[sumAn]];
Print["  Precision[sum] = ", Precision[sumAn]];

(* Save *)
Print["\nSaving HP QNM..."];
Export["tests/qnm_hp_value.m",
  "omegaHP220 = " <> ToString[omN, InputForm] <> ";\n",
  "Text"];
Print["Saved to tests/qnm_hp_value.m"];

(* ====================================== *)
Print["\n=== HP KERR QNM via Adiabatic Continuation ===\n"];

(* Kerr 3-term recurrence (Leaver 1985) for general s *)
ka[n_, om_, a_, m_] := Module[{b = Sqrt[1 - a^2], sig},
  sig = (2 om - a m) / b;
  (n + 1)(n + 1 - 2 I sig)
];
kb[n_, om_, a_, m_, Alm_, s_] := Module[{b = Sqrt[1 - a^2], sig, eps},
  sig = (2 om - a m) / b;
  eps = 2 om / b;
  -2 n^2 - 2 n + (2 + 4 I sig + 2 I eps) n + 
   Alm + s(s + 1) + (8 om + 2 I) sig - eps^2 + 2 a om m - a^2 om^2 + 4 I om
];
kg[n_, om_, a_, m_, Alm_, s_] := Module[{b = Sqrt[1 - a^2], sig, eps},
  sig = (2 om - a m) / b;
  eps = 2 om / b;
  n^2 - (2 I sig + 2 I eps - 1) n - (4 I om + 2) + (2 I eps - s)(2 I sig - s) - 4 I sig
];

(* Angular recurrence *)
aa[n_, cg_, s_, m_] := -(2 n + 2 + s + m)(2 n + 2 + s - m) cg / ((2 n + 2 s + 3)(n + s + 1));
ab[n_, cg_, Alm_, s_, m_] := (n(n + 2 s + 1) + s(s + 1) - Alm) + 
  cg^2 (2 n(n + 2 s + 1) - 2 m^2 + (2 s + 1)(2 s - 1)) / ((2 n + 2 s - 1)(2 n + 2 s + 3));
ag[n_, cg_, s_, m_] := -(2 n + 2 s - m)(2 n + 2 s + m) cg / ((2 n + 2 s - 1)(n + s));

kerrRadialCF[om_, a_, m_, Alm_, s_, nInv_, nMax_, wp_] := Module[{rDown, rUp, i},
  rDown = SetPrecision[0, wp];
  Do[
    rDown = SetPrecision[-ka[i - 1, om, a, m] kg[i, om, a, m, Alm, s] / 
                          (kb[i, om, a, m, Alm, s] + rDown), wp];
  , {i, nMax, nInv + 1, -1}];
  
  rUp = SetPrecision[0, wp];
  If[nInv >= 1,
    Do[
      rUp = SetPrecision[-ka[i - 1, om, a, m] kg[i, om, a, m, Alm, s] / 
                          (kb[i - 1, om, a, m, Alm, s] + rUp), wp];
    , {i, nInv, 1, -1}];
  ];
  
  SetPrecision[kb[nInv, om, a, m, Alm, s] + rDown + rUp, wp]
];

kerrAngularCF[om_, a_, Alm_, s_, m_, nInv_, nMax_, wp_] := Module[{cg, rDown, rUp, i},
  cg = SetPrecision[a om, wp];
  
  rDown = SetPrecision[0, wp];
  Do[
    rDown = SetPrecision[-aa[i - 1, cg, s, m] ag[i, cg, s, m] / 
                          (ab[i, cg, Alm, s, m] + rDown), wp];
  , {i, nMax, nInv + 1, -1}];
  
  rUp = SetPrecision[0, wp];
  If[nInv >= 1,
    Do[
      rUp = SetPrecision[-aa[i - 1, cg, s, m] ag[i, cg, s, m] / 
                          (ab[i - 1, cg, Alm, s, m] + rUp), wp];
    , {i, nInv, 1, -1}];
  ];
  
  SetPrecision[ab[nInv, cg, Alm, s, m] + rDown + rUp, wp]
];

(* Kerr Newton step: solve (radialCF, angularCF) = (0, 0) for (omega, Alm) *)
kerrNewton[om_, Alm_, a_, s_, m_, nInvR_, nInvA_, nMax_, wp_] := Module[
  {h, fR, fA, JRo, JRa, JAo, JAa, det, dom, dAlm},
  h = SetPrecision[10^(-wp/3), wp];
  
  fR = kerrRadialCF[om, a, m, Alm, s, nInvR, nMax, wp];
  fA = kerrAngularCF[om, a, Alm, s, m, nInvA, nMax, wp];
  
  JRo = (kerrRadialCF[om + h, a, m, Alm, s, nInvR, nMax, wp] - 
         kerrRadialCF[om - h, a, m, Alm, s, nInvR, nMax, wp]) / (2 h);
  JRa = (kerrRadialCF[om, a, m, Alm + h, s, nInvR, nMax, wp] - 
         kerrRadialCF[om, a, m, Alm - h, s, nInvR, nMax, wp]) / (2 h);
  JAo = (kerrAngularCF[om + h, a, Alm, s, m, nInvA, nMax, wp] - 
         kerrAngularCF[om - h, a, Alm, s, m, nInvA, nMax, wp]) / (2 h);
  JAa = (kerrAngularCF[om, a, Alm + h, s, m, nInvA, nMax, wp] - 
         kerrAngularCF[om, a, Alm - h, s, m, nInvA, nMax, wp]) / (2 h);
  
  det = JRo JAa - JRa JAo;
  dom = -(fR JAa - fA JRa) / det;
  dAlm = -(fA JRo - fR JAo) / det;
  
  {dom, dAlm, Abs[fR], Abs[fA]}
];

(* Adiabatic continuation from HP Schwarzschild *)
wp = 200;
nMax = 200;
s = -2; l = 2; m = 2;
nInvR = 2; nInvA = 0;

(* Schwarzschild seed *)
omCurr = SetPrecision[omN, wp];
(* For Schwarzschild: Alm = l(l+1) - s(s+1) = 6 - 6 = 0, 
   or equivalently SpheroidalEigenvalue[-2,2,0] = 2 and Alm = eigenvalue - 2*a*omega*m + a^2*omega^2 *)
(* Actually the Leaver convention: Alm = lambda_paper = A_slm = SpheroidalEigenvalue + s(s+1) *)
(* For a=0: SpheroidalEigenvalue[-2,2,0] = 2 in Mathematica, so A_lm = 2 + (-2)(-2+1) = 2 + 2 = 4 *)
(* Actually I need to check what convention my Kerr coefficients use *)
(* The BHPT convention: Alm is the angular eigenvalue such that the angular equation is satisfied *)
(* For s=-2, l=2, a=0: A_{-2,2} = (l-s)(l+s+1) - s(s+1) = 4*1 - 6 = -2... no *)
(* Let me just compute it from the CF condition at a=0 *)

(* Test: at a=0, the radial CF condition should be same as Schwarzschild *)
(* The angular CF at a=0 (cg=0): ab[n, 0, Alm, -2, 2] = n(n-3) + (-2)(-1) - Alm = n²-3n+2-Alm *)
(* For the angular equation to be satisfied: Alm such that angularCF=0 *)
(* For a=0, the angular eigenvalue for s=-2, l=2 is: A_{slm} = l(l+1)-s(s+1) = 6-6 = 0... *)
(* Let me just test numerically *)

Print["Testing angular CF at a=0:"];
Do[
  val = kerrAngularCF[omSeed, 0.0001, testAlm, -2, 2, 0, 100, MachinePrecision];
  Print["  Alm=", testAlm, ": |angCF|=", Abs[val]];
, {testAlm, {-4, -2, 0, 2, 4, 6}}];

(* Find the right Alm *)
(* For a→0: the angular eigenvalue should be l(l+1)-s(s+1) = 6-6 = 0 in the Teukolsky convention *)
(* Or it could be l(l+1) = 6 or (l-s)(l+s+1) = 4 depending on convention *)
(* The Leaver paper convention: Alm = A_lm where the eigenvalue equation is *)
(*   sum_n [alpha_n a_{n-1} + beta_n a_n + gamma_n a_{n+1}] = 0 *)
(* with the angular coefficients depending on Alm *)
(* My ab[n,0,Alm,-2,2] = n(n-3)+2-Alm (for n>=2, s=-2) *)
(* This should vanish for the eigenvalue. For n=2: 4-6+2-Alm = -Alm *)
(* So at the trivial level, Alm=0 is not necessarily the eigenvalue *)
(* Let me find it via the CF *)

Print["\nFinding Schwarzschild eigenvalue via angular CF:"];
AlmTest = 4.0; (* initial guess *)
Do[
  fA = kerrAngularCF[omSeed, 0.0000001, AlmTest, -2, 2, 0, 100, MachinePrecision];
  h = 0.0001;
  dfA = (kerrAngularCF[omSeed, 0.0000001, AlmTest + h, -2, 2, 0, 100, MachinePrecision] - 
         kerrAngularCF[omSeed, 0.0000001, AlmTest - h, -2, 2, 0, 100, MachinePrecision]) / (2 h);
  AlmTest = AlmTest - fA/dfA;
  Print["  iter ", it, ": Alm=", AlmTest, " |f|=", Abs[fA]];
, {it, 1, 10}];

AlmSchw = SetPrecision[AlmTest, wp];
Print["Schwarzschild A_lm = ", N[AlmSchw, 15]];

(* Verify radial CF is zero at (omN, AlmSchw) for a=0 *)
fRcheck = kerrRadialCF[omN, SetPrecision[0, wp], m, AlmSchw, s, nInvR, nMax, wp];
Print["Radial CF at a=0: |f| = ", ScientificForm[Abs[fRcheck], 3]];

(* Now adiabatic continuation *)
Print["\n--- Adiabatic Continuation ---"];
da = SetPrecision[1/100, wp]; (* small step *)
aCurr = SetPrecision[0, wp];
omCurr = SetPrecision[omN, wp];
AlmCurr = AlmSchw;

targetSpins = {1/10, 3/10, 1/2, 7/10};
kerrResults = {};

Do[
  aNext = SetPrecision[aCurr + da, wp];
  omTry = omCurr;
  AlmTry = AlmCurr;
  
  converged = False;
  Do[
    {dom, dAlm, absR, absA} = kerrNewton[omTry, AlmTry, aNext, s, m, nInvR, nInvA, nMax, wp];
    omTry = SetPrecision[omTry + dom, wp];
    AlmTry = SetPrecision[AlmTry + dAlm, wp];
    If[Max[Abs[dom], Abs[dAlm]] < 10^(-150),
      converged = True; Break[];
    ];
  , {nIter, 1, 20}];
  
  aCurr = aNext;
  omCurr = omTry;
  AlmCurr = AlmTry;
  
  aNum = N[aCurr];
  If[MemberQ[N[targetSpins], aNum],
    omBHPT = Quiet[QuasiNormalMode[s, l, m, 0, aNum]];
    Print["a=", N[aCurr, 3], ":"];
    Print["  HP omega  = ", N[omCurr, 15]];
    Print["  BHPT omega= ", omBHPT];
    Print["  |diff|    = ", Abs[N[omCurr, 20] - omBHPT]];
    Print["  HP Alm    = ", N[AlmCurr, 10]];
    Print["  Precision = ", Precision[omCurr]];
    Print["  converged = ", converged];
    AppendTo[kerrResults, {aNum, omCurr, AlmCurr}];
  ];
, {step, 1, 70}];

(* Save Kerr HP QNMs *)
Print["\nSaving Kerr HP QNMs..."];
Export["tests/kerr_hp_qnms.m",
  StringJoin[
    "kerrHPQNMs = {\n",
    StringRiffle[
      Table[
        "  {" <> ToString[kerrResults[[i, 1]]] <> ", " <> 
        ToString[kerrResults[[i, 2]], InputForm] <> ", " <>
        ToString[kerrResults[[i, 3]], InputForm] <> "}",
      {i, Length[kerrResults]}],
      ",\n"],
    "\n};\n"
  ], "Text"];
Print["Saved to tests/kerr_hp_qnms.m"];

Print["\n=== Plan 2 M1 HP QNM Prototype Complete ==="];
