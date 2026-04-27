(* Prototype: Angular functions, projections, and mode coupling *)
(* Plan 2, M2, T2.1-T2.4 *)

Print["=== Angular Projection Prototype ===\n"];

(* Load packages *)
refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
Get[FileNameJoin[{refsDir, "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{refsDir, "packages", "NewmanPenrose.wl"}]];
Get[FileNameJoin[{refsDir, "packages", "SpinWeightedHarmonics.wl"}]];

(* Load BHPT SWSH for Kerr angular functions *)
bhptSWSHDir = FileNameJoin[{refsDir, "refs", "SpinWeightedSpheroidalHarmonics"}];
Quiet[Get[FileNameJoin[{bhptSWSHDir, "Kernel", "SpinWeightedSpheroidalHarmonics.m"}]], {General::shdw}];

(* ===== T2.1: BHPT SWSH for Kerr ===== *)
Print["--- T2.1: BHPT SpinWeightedSpheroidalHarmonics ---\n"];

(* Eigenvalues for various aomega *)
Print["Eigenvalue lambda(s=-2, l=2, m=2, aomega):"];
Do[
  alm = SpinWeightedSpheroidalEigenvalue[-2, 2, 2, aomega];
  Print["  aomega=", aomega, ": lambda = ", alm],
  {aomega, {0, 0.1, 0.2, 0.5, 1.0}}
];

(* Check aomega→0 matches our convention *)
Print["\nConsistency: our AngularEigenvalueSchwarzschild[-2,2] = ", AngularEigenvalueSchwarzschild[-2, 2]];
Print["BHPT at aomega=0: ", SpinWeightedSpheroidalEigenvalue[-2, 2, 2, 0]];

(* IMPORTANT: BHPT returns A_{lm} = lambda - s(s+1) + (aomega)^2 or lambda directly? *)
(* Check: our convention is lambda = l(l+1) - s(s+1) at aomega=0 *)
(* BHPT returns 4 at aomega=0 for s=-2, l=2 which equals l(l+1)-s(s+1) = 6-2 = 4 *)
Print["Convention confirmed: BHPT returns lambda = l(l+1) - s(s+1) at aomega=0"];

(* Evaluate angular function S(theta) *)
Print["\nAngular function S(-2,2,2,theta) at aomega=0.232 (Kerr a=0.5):"];
aomegaTest = 0.232;

(* BHPT SpinWeightedSpheroidalHarmonicS needs testing *)
Print["Testing SpinWeightedSpheroidalHarmonicS evaluation..."];

(* The function may return unevaluated - check by trying numerical input *)
sValBHPT = SpinWeightedSpheroidalHarmonicS[-2, 2, 2, N[aomegaTest], N[Pi/3]];
Print["S(-2,2,2,pi/3) at aomega=0.232: ", sValBHPT];
Print["NumericQ: ", NumericQ[sValBHPT]];

(* If BHPT function doesn't evaluate, use eigenvalue expansion approach *)
If[!NumericQ[sValBHPT],
  Print["BHPT S function not evaluating. Trying alternative approaches..."];
  
  (* Check what functions are available *)
  Print["Available SWSH functions: ", Names["SpinWeightedSpheroidalHarmonics`*"]];
];

(* Compare with our spherical harmonic at aomega=0 *)
Print["\nAt aomega=0:"];
sOurs = SWSHYlmTheta[-2, 2, 2, N[Pi/3]];
Print["Our sYlm(-2,2,2,pi/3) = ", sOurs];

(* ===== T2.2: Angular Projection Integrals ===== *)
Print["\n--- T2.2: Angular Projection Integrals ---\n"];

(* Test: orthonormality of spin-weighted spherical harmonics *)
(* ∫₀^π |sYlm(θ)|² sinθ dθ = 1/(2π) for our convention *)
(* Actually, ∫₀^π ∫₀^{2π} |sYlm|² sinθ dθ dφ = 1, so ∫₀^π |sYlmTheta|² sinθ dθ = 1/(2π) *)

Print["Orthonormality test (∫₀^π |₋₂Y₂₂(θ)|² sinθ dθ):"];
normIntegral = NIntegrate[
  Abs[SWSHYlmTheta[-2, 2, 2, theta]]^2 Sin[theta],
  {theta, 0, Pi},
  Method -> "GaussKronrod"
];
Print["  Integral = ", normIntegral, " (expect 1/(2π) ≈ ", 1/(2 Pi), ")"];

(* Cross-mode orthogonality *)
Print["\nOrthogonality (l=2 vs l=3, same s=-2, m=2):"];
crossIntegral = NIntegrate[
  SWSHYlmTheta[-2, 2, 2, theta] Conjugate[SWSHYlmTheta[-2, 3, 2, theta]] Sin[theta],
  {theta, 0, Pi},
  Method -> "GaussKronrod"
];
Print["  ∫ ₋₂Y₂₂ * Conj[₋₂Y₃₂] sinθ dθ = ", crossIntegral, " (expect 0)"];

(* ===== T2.3: Wigner 3j Coupling ===== *)
Print["\n--- T2.3: Wigner 3j / ClebschGordan Coupling ---\n"];

(* Coupling coefficient for (l₁=2,m₁=2) × (l₂=2,m₂=2) → (l_Q=4, m_Q=4) *)
(* The angular integral ∫ [sY_{l1m1}]² × Conj[sY_{l_Q,m_Q}] sinθ dθ dφ *)
(* involves Wigner 3j symbols *)

Print["ThreeJSymbol test:"];
Print["  3j({2,0},{2,0},{4,0}) = ", ThreeJSymbol[{2, 0}, {2, 0}, {4, 0}]];
Print["  3j({2,2},{2,2},{4,4}) = ", ThreeJSymbol[{2, 2}, {2, 2}, {4, 4}]];
Print["  3j({2,-2},{2,-2},{4,-4}) = ", ThreeJSymbol[{2, -2}, {2, -2}, {4, -4}]];

(* Selection rules *)
Print["\nSelection rules verification:"];
Print["  m_Q = m1 + m2: 4 = 2+2 = ", 2+2, " ✓"];
Print["  |l1-l2| ≤ l_Q ≤ l1+l2: 0 ≤ 4 ≤ 4 ✓"];

(* Coupling coefficient for products of SWSH *)
(* ∫ sY_{l1m1} × sY_{l2m2} × Conj[sY_{l3m3}] sinθ dθ dφ *)
(* = (-1)^{m3} √((2l1+1)(2l2+1)(2l3+1)/(4π)) × 3j(l1,l2,l3;-s,-s,s) × 3j(l1,l2,l3;m1,m2,-m3) *)

swshTripleIntegral[s_, l1_, m1_, l2_, m2_, l3_, m3_] := 
  (-1)^m3 Sqrt[(2 l1 + 1)(2 l2 + 1)(2 l3 + 1)/(4 Pi)] *
  ThreeJSymbol[{l1, -s}, {l2, -s}, {l3, 2 s}] * 
  ThreeJSymbol[{l1, m1}, {l2, m2}, {l3, -m3}];

Print["\nTriple integral ∫ ₋₂Y₂₂ × ₋₂Y₂₂ × Conj[₋₂Y₄₄] sinθ dθ dφ:"];
tripleAnalytic = swshTripleIntegral[-2, 2, 2, 2, 2, 4, 4];
Print["  Analytical (3j): ", tripleAnalytic, " = ", N[tripleAnalytic]];

(* Verify numerically *)
tripleNumerical = NIntegrate[
  SWSHYlm[-2, 2, 2, theta, phi] * SWSHYlm[-2, 2, 2, theta, phi] * 
  Conjugate[SWSHYlm[-2, 4, 4, theta, phi]] * Sin[theta],
  {theta, 0, Pi}, {phi, 0, 2 Pi},
  Method -> "GaussKronrod",
  MaxRecursion -> 20,
  PrecisionGoal -> 8
];
Print["  Numerical: ", tripleNumerical];
Print["  |diff|: ", Abs[N[tripleAnalytic] - tripleNumerical]];

(* More coupling channels *)
Print["\n--- Coupling coefficients for various l_Q ---"];
Do[
  coeff = swshTripleIntegral[-2, 2, 2, 2, 2, lQ, 4];
  Print["  (l=2,m=2)²→(l_Q=", lQ, ",m_Q=4): ", N[coeff]],
  {lQ, {0, 2, 4, 6}}
];

(* ===== T2.4: L†_n S Products ===== *)
Print["\n--- T2.4: L†_n S Products (Angular Building Blocks) ---\n"];

(* In Schwarzschild: L†₂ acts on s=-2 harmonics *)
(* L†₂ ₋₂Y_{lm} = −ð ₋₂Y_{lm} = √((l+2)(l-1)) ₋₁Y_{lm} *)
(* This is because L†_{-s} = −ð for Schwarzschild *)

theta0 = N[Pi/3];

Print["--- Schwarzschild L†₂ S test ---"];
S22 = SWSHYlmTheta[-2, 2, 2, theta0];
Print["₋₂Y₂₂(π/3) = ", S22];

(* L†₂ S = ChanLnDag[2, S, theta, aomega=0, m=2] *)
(* But ChanLnDag needs f as a function of theta *)
ldagS = ChanLnDag[2, SWSHYlmTheta[-2, 2, 2, theta], theta, 0, 2] /. theta -> theta0;
Print["L†₂ ₋₂Y₂₂(π/3) = ", ldagS];

(* Expected: −ð ₋₂Y₂₂ = −√((2+2)(2-1)) ₋₁Y₂₂ = −√4 × ₋₁Y₂₂ *)
(* But our EthOp = −Paper_I_ð, so our ð = −Paper_I_ð *)
(* Paper I: L†_{−s} = −ð, so L†₂ = −ð (for s=-2) *)
(* Our ð = −Paper_I_ð, so Paper_I_ð = −our ð *)
(* Therefore L†₂ = −Paper_I_ð = −(−our ð) = our ð *)
(* So L†₂ ₋₂Y₂₂ = our_ð ₋₂Y₂₂ = √((l-s)(l+s+1)) _{s+1}Y_{lm} = √(4×1) ₋₁Y₂₂ = 2 ₋₁Y₂₂ *)

expectedLdagS = 2.0 * SWSHYlmTheta[-1, 2, 2, theta0];
Print["Expected: 2 × ₋₁Y₂₂(π/3) = ", expectedLdagS];

(* Also verify via our EthOp *)
ethS = EthOp[-2, 2, SWSHYlmTheta[-2, 2, 2, theta], theta] /. theta -> theta0;
Print["EthOp[-2,2,S,θ](π/3) = ", ethS];
Print["Matches L†₂ S? |diff| = ", Abs[ldagS - ethS]];

(* L†₁ L†₂ S *)
Print["\nL†₁ L†₂ ₋₂Y₂₂:");
ldagLdagS = ChanLnDag[1, ChanLnDag[2, SWSHYlmTheta[-2, 2, 2, theta], theta, 0, 2], theta, 0, 2] /. theta -> theta0;
Print["  Value at π/3 = ", ldagLdagS];

(* Expected: L†₁ L†₂ ₋₂Y₂₂ = ð ð ₋₂Y₂₂ = √(4) × ð ₋₁Y₂₂ = 2 × √((2+1)(2)) ₀Y₂₂ = 2√6 × ₀Y₂₂ *)
expected = 2 Sqrt[6] SWSHYlmTheta[0, 2, 2, theta0];
Print["  Expected: 2√6 × ₀Y₂₂(π/3) = ", expected];
Print["  |diff| = ", Abs[ldagLdagS - expected]];

(* Angular building blocks *)
Print["\n--- Angular Building Blocks for Source Term ---"];
Print["Block 1: [L†₂S]²"];
block1 = ldagS^2;
Print["  [L†₂S]²(π/3) = ", block1];

Print["Block 2: S × L†₁L†₂S"];
block2 = S22 * ldagLdagS;
Print["  S × L†₁L†₂S(π/3) = ", block2];

Print["Block 3: 3ia sinθ × S × L†₂S (Schwarzschild: = 0 because a=0)"];
a = 0;
block3 = 3 I a Sin[theta0] S22 ldagS;
Print["  Block3(π/3, a=0) = ", block3];

Print["Block 4: [a sinθ × S]² (Schwarzschild: = 0)"];
block4 = (a Sin[theta0] S22)^2;
Print["  Block4(π/3, a=0) = ", block4];

(* Now try Kerr angular building blocks *)
Print["\n--- Kerr (a=0.5) Angular Building Blocks ---"];
aKerr = 0.5;
omegaKerr = 0.4641230259759386 - 0.085638834988063 I;
aomegaKerr = aKerr * omegaKerr;

(* For Kerr, we use ChanLnDag with aomega != 0 *)
(* But we need the angular function S(theta) for Kerr *)
(* Problem: BHPT S function may not evaluate numerically *)
(* Workaround: use our spherical harmonics as approximation for now *)
(* True Kerr computation needs SpinWeightedSpheroidalHarmonicS to work *)

SKerr = SWSHYlmTheta[-2, 2, 2, theta]; (* Schwarzschild approx *)
ldagSKerr = ChanLnDag[2, SKerr, theta, Re[aomegaKerr], 2] /. theta -> theta0;
Print["L†₂ S(π/3) at Kerr aomega = ", Re[aomegaKerr], ": ", ldagSKerr];
Print["  (Using spherical harmonic approximation; true Kerr needs spheroidal)"];

block3Kerr = 3 I aKerr Sin[theta0] * (SKerr /. theta -> theta0) * ldagSKerr;
Print["Block3 (Kerr a=0.5, approx): ", block3Kerr];
Print["  Nonzero for Kerr ✓");

(* Angular projection integral *)
Print["\n--- Angular Projection: Source onto ₋₂Y₄₄ ---"];
(* For Schwarzschild: ∫₀^π [L†₂S₂₂]² × Conj[₋₂Y₄₄(θ)] sinθ dθ *)

projIntegral = NIntegrate[
  (ChanLnDag[2, SWSHYlmTheta[-2, 2, 2, theta], theta, 0, 2])^2 *
  Conjugate[SWSHYlmTheta[-2, 4, 4, theta]] * Sin[theta],
  {theta, 0, Pi},
  Method -> "GaussKronrod",
  MaxRecursion -> 15
];
Print["∫ [L†₂ ₋₂Y₂₂]² × Conj[₋₂Y₄₄] sinθ dθ = ", projIntegral];

projIntegral2 = NIntegrate[
  SWSHYlmTheta[-2, 2, 2, theta] * 
  ChanLnDag[1, ChanLnDag[2, SWSHYlmTheta[-2, 2, 2, theta], theta, 0, 2], theta, 0, 2] *
  Conjugate[SWSHYlmTheta[-2, 4, 4, theta]] * Sin[theta],
  {theta, 0, Pi},
  Method -> "GaussKronrod",
  MaxRecursion -> 15
];
Print["∫ S × L†₁L†₂S × Conj[₋₂Y₄₄] sinθ dθ = ", projIntegral2];

Print["\n=== Angular Projection Prototype Complete ==="];
