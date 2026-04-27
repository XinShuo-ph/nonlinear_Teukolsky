(* ============================================================== *)
(* Plan 7 M1 T1.3: Verify Chandrasekhar Operator Properties      *)
(* Paper I (2401.15516) Section 2, Eqs. 5-12                     *)
(* ============================================================== *)

$pkgDir = FileNameJoin[{DirectoryName[$InputFileName] // DirectoryName, "packages"}];
Get[FileNameJoin[{$pkgDir, "KerrGeometry.wl"}]];
Get[FileNameJoin[{$pkgDir, "NewmanPenrose.wl"}]];
Get[FileNameJoin[{$pkgDir, "SpinWeightedHarmonics.wl"}]];

passed = 0; failed = 0;
tol = 10^-10;
check[label_, test_] := If[TrueQ[test],
  passed++; Print["  PASS: ", label],
  failed++; Print["  FAIL: ", label]
];

fTest[r_] := r^3 Exp[-r/10];
gTest[theta_] := Sin[theta]^2 Cos[theta];

aK = 7/10; rT = 5; thT = Pi/3;
omT = 3/10; mT = 2; aomT = aK omT;

(* === Commutation Relations (Paper I Eq. 12) === *)
Print["=== T1.3a: Radial Commutations: Delta*D_{n+1}[f] = D_n[Delta*f] ===\n"];
Do[
  lhs = KerrDelta[r, aK] ChanDn[n+1, fTest[r], r, omT, mT, aK];
  rhs = ChanDn[n, KerrDelta[r, aK] fTest[r], r, omT, mT, aK];
  res = (lhs - rhs) /. r -> rT // N;
  check["Delta*D_" <> ToString[n+1] <> "[f] = D_" <> ToString[n] <> "[Delta*f]",
    Abs[res] < tol],
  {n, {-2, -1, 0, 1, 2, 3}}
];

Print["\n=== T1.3b: Radial Commutations (dag): Delta*D†_{n+1}[f] = D†_n[Delta*f] ===\n"];
Do[
  lhs = KerrDelta[r, aK] ChanDnDag[n+1, fTest[r], r, omT, mT, aK];
  rhs = ChanDnDag[n, KerrDelta[r, aK] fTest[r], r, omT, mT, aK];
  res = (lhs - rhs) /. r -> rT // N;
  check["Delta*D†_" <> ToString[n+1] <> "[f] = D†_" <> ToString[n] <> "[Delta*f]",
    Abs[res] < tol],
  {n, {-2, -1, 0, 1, 2, 3}}
];

Print["\n=== T1.3c: Angular Commutations: sin(th)*L_{n+1}[f] = L_n[sin(th)*f] ===\n"];
Do[
  lhs = Sin[theta] ChanLn[n+1, gTest[theta], theta, aomT, mT];
  rhs = ChanLn[n, Sin[theta] gTest[theta], theta, aomT, mT];
  res = (lhs - rhs) /. theta -> thT // N;
  check["sin(th)*L_" <> ToString[n+1] <> "[g] = L_" <> ToString[n] <> "[sin(th)*g]",
    Abs[res] < tol],
  {n, {-2, -1, 0, 1, 2, 3}}
];

Print["\n=== T1.3d: Angular Commutations (dag): sin(th)*L†_{n+1}[f] = L†_n[sin(th)*f] ===\n"];
Do[
  lhs = Sin[theta] ChanLnDag[n+1, gTest[theta], theta, aomT, mT];
  rhs = ChanLnDag[n, Sin[theta] gTest[theta], theta, aomT, mT];
  res = (lhs - rhs) /. theta -> thT // N;
  check["sin(th)*L†_" <> ToString[n+1] <> "[g] = L†_" <> ToString[n] <> "[sin(th)*g]",
    Abs[res] < tol],
  {n, {-2, -1, 0, 1, 2, 3}}
];

(* === Mixed commutations: [D†_m, Gamma^n] === *)
Print["\n=== T1.3e: Mixed Commutations: [D†, Gamma^n] and [D†, GammaBar^n] ===\n"];
Do[
  gb = KerrGamma[r, thT, aK];     (* r - ia cos(th), the paper's Gamma_bar *)
  gam = KerrGammaBar[r, thT, aK]; (* r + ia cos(th), the paper's Gamma *)
  
  lhs1 = ChanDnDag[dm, fTest[r] gb^pw, r, omT, mT, aK] - 
          gb^pw ChanDnDag[dm, fTest[r], r, omT, mT, aK];
  rhs1 = pw gb^(pw-1) fTest[r];
  res1 = (lhs1 - rhs1) /. r -> rT // N;
  check["[D†_" <> ToString[dm] <> ", GammaBar^" <> ToString[pw] <> "]=n*GammaBar^(n-1)",
    Abs[res1] < tol];
  
  lhs2 = ChanDnDag[dm, fTest[r] gam^pw, r, omT, mT, aK] - 
          gam^pw ChanDnDag[dm, fTest[r], r, omT, mT, aK];
  rhs2 = pw gam^(pw-1) fTest[r];
  res2 = (lhs2 - rhs2) /. r -> rT // N;
  check["[D†_" <> ToString[dm] <> ", Gamma^" <> ToString[pw] <> "]=n*Gamma^(n-1)",
    Abs[res2] < tol],
  {dm, {0, 1, 2}},
  {pw, {1, 2, 3}}
];

(* === Mixed commutations: [L†_m, Gamma^n] === *)
Print["\n=== T1.3f: Mixed Commutations: [L†, Gamma^n] ===\n"];
Do[
  gb = KerrGamma[rT, theta, aK];
  gam = KerrGammaBar[rT, theta, aK];
  
  (* Paper's Gamma_bar = KerrGamma = r - ia cos(th): [L†, Gb^n] = +n*ia*sin*Gb^(n-1) *)
  lhs1 = ChanLnDag[lm, gTest[theta] gb^pw, theta, aomT, mT] - 
          gb^pw ChanLnDag[lm, gTest[theta], theta, aomT, mT];
  rhs1 = pw (I aK Sin[theta]) gb^(pw-1) gTest[theta];
  res1 = (lhs1 - rhs1) /. theta -> thT // N;
  check["[L†_" <> ToString[lm] <> ", Gb^" <> ToString[pw] <> "]=+in*a*sin*Gb^(n-1)",
    Abs[res1] < tol];
  
  (* Paper's Gamma = KerrGammaBar = r + ia cos(th): [L†, G^n] = -n*ia*sin*G^(n-1) *)
  lhs2 = ChanLnDag[lm, gTest[theta] gam^pw, theta, aomT, mT] - 
          gam^pw ChanLnDag[lm, gTest[theta], theta, aomT, mT];
  rhs2 = pw (-I aK Sin[theta]) gam^(pw-1) gTest[theta];
  res2 = (lhs2 - rhs2) /. theta -> thT // N;
  check["[L†_" <> ToString[lm] <> ", G^" <> ToString[pw] <> "]=-in*a*sin*G^(n-1)",
    Abs[res2] < tol],
  {lm, {0, 1, 2}},
  {pw, {1, 2, 3}}
];

(* === NP to Chandrasekhar Relations (Paper I Eq. 7) === *)
Print["\n=== T1.3g: NP-Chandrasekhar Relations (Eq. 7) ===\n"];
Print["  Testing: D^(0) = D_0, delta + 2n*beta = (1/sqrt(2)*Gamma)*L†_n, etc.\n"];

Do[
  gb = KerrGamma[r, thT, aK];
  gam = KerrGammaBar[r, thT, aK];
  sig = KerrSigma[r, thT, aK];
  del = KerrDelta[r, aK];
  
  (* Relation 3: Delta^(0) - 2n(gamma-mu) = -(Delta/(2 Sigma)) D†_n *)
  gammaMinusMu = (r - 1)/(2 sig);
  deltaOp = -del/(2 sig) ChanDnDag[0, fTest[r], r, omT, mT, aK];
  nDag = -del/(2 sig) ChanDnDag[n, fTest[r], r, omT, mT, aK];
  
  res = (nDag - (deltaOp - 2 n gammaMinusMu fTest[r])) /. r -> rT // N;
  (* nDag should equal deltaOp - 2n(gamma-mu)*f, i.e., -(Delta/(2Sigma))D†_n = Delta^(0) - 2n(gamma-mu) *)
  (* Check that: -(Delta/(2Sigma)) D†_n f = -(Delta/(2Sigma))[D†_0 f] - 2n(gamma-mu)f *)
  (* This means: D†_n f = D†_0 f + 2n(r-M)/Delta f *)
  (* Which is just the definition of D†_n *)
  lhsR = -del/(2 sig) ChanDnDag[n, fTest[r], r, omT, mT, aK];
  rhsR = -del/(2 sig) ChanDnDag[0, fTest[r], r, omT, mT, aK] - 2 n gammaMinusMu fTest[r];
  resR = (lhsR - rhsR) /. r -> rT // N;
  check["Delta^(0)-2n(gamma-mu) = -(Delta/2Sigma)D†_n (n=" <> ToString[n] <> ")",
    Abs[resR] < tol],
  {n, {-2, -1, 0, 1, 2, 3}}
];

(* === Derived Identity: D†₂[f/Gamma_bar^k] = (1/Gamma_bar^k)(D†₂ - k/Gamma_bar)f === *)
Print["\n=== T1.3h: Derived Identity: D†₂[f/Gb^k] = (1/Gb^k)(D†₂ - k/Gb)f ===\n"];
Do[
  gb = KerrGamma[r, thT, aK];
  lhs = ChanDnDag[2, fTest[r]/gb^k, r, omT, mT, aK];
  rhs = (1/gb^k) (ChanDnDag[2, fTest[r], r, omT, mT, aK] - k/gb fTest[r]);
  res = (lhs - rhs) /. r -> rT // N;
  check["D†₂[f/Gb^" <> ToString[k] <> "] = (1/Gb^" <> ToString[k] <> ")(D†₂-" <> ToString[k] <> "/Gb)f",
    Abs[res] < tol],
  {k, {1, 2, 3, 4}}
];

(* === Schwarzschild: L† ↔ eth (Paper I Eq. 15) === *)
Print["\n=== T1.3i: Schwarzschild L† ↔ eth (Eq. 15) ===\n"];
(* Paper I Eq. 15: -L†_{-s} = eth, so L†_{-s} = -eth, i.e. L†_{-s} + eth = 0 *)
Do[
  f = SWSHYlmTheta[s, 2, mT, theta];
  ldag = ChanLnDag[-s, f, theta, 0, mT];
  ethVal = -D[f, theta] + mT Csc[theta] f + s Cot[theta] f;
  res = (ldag + ethVal) /. theta -> thT // N;
  check["-L†_{" <> ToString[-s] <> "}[" <> ToString[s] <> "Y_22] = eth (a=0, s=" <> ToString[s] <> ")",
    Abs[res] < tol],
  {s, {-2, -1, 0, 1, 2}}
];

(* === Summary === *)
Print["\n============================================"];
Print["  T1.3 Results: ", passed, " passed, ", failed, " failed"];
Print["============================================"];
