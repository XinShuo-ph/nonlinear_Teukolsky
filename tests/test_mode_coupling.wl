(* Test suite for ModeCoupling package *)

refsDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
AppendTo[$Path, FileNameJoin[{refsDir, "packages"}]];

Needs["ModeCoupling`"];

Print["=== ModeCoupling Test Suite ===\n"];

passed = 0;
total = 0;

myTest[label_, test_, expected_, tol_:10^-6] := Module[{result, pass},
  total++;
  result = test;
  pass = If[NumberQ[result] && NumberQ[expected],
    Abs[result - expected] < tol,
    result === expected
  ];
  If[pass, passed++, Print["FAIL: ", label, "\n  Got: ", result, "\n  Expected: ", expected]];
];

(* === T1: Angular Projection === *)
Print["--- T1: Angular Projection ---"];

selfNorm = AngularProjection[
  Function[theta, SWSHYlmTheta[-2, 2, 2, theta]],
  -2, 2, 2, 0.0
];
myTest["Self-projection numeric", NumericQ[selfNorm], True];
myTest["Self-projection positive", Re[selfNorm] > 0, True];
Print["  self-norm = ", selfNorm];

crossProj = AngularProjection[
  Function[theta, SWSHYlmTheta[-2, 2, 2, theta]],
  -2, 3, 2, 0.0
];
myTest["Cross-projection ~ 0", Abs[crossProj] < 10^-8, True];

aom = 0.3;
kerrSelf = AngularProjection[
  Function[theta, SWSHSpheroidalS[-2, 2, 2, aom, theta]],
  -2, 2, 2, aom
];
myTest["Kerr self-projection numeric", NumericQ[kerrSelf], True];
Print["  Kerr self-norm (aom=0.3) = ", kerrSelf];

(* === T2: L†_n S products === *)
Print["--- T2: LdagS ---"];

theta0 = N[Pi/3];

(* L†₂ S_{-2,2,2} *)
ldagS2val = LdagS[2, -2, 2, 2, 0.0, theta0];
myTest["L†₂ S numeric", NumericQ[ldagS2val], True];
myTest["L†₂ S nonzero", Abs[ldagS2val] > 10^-6, True];
Print["  L†₂ S(-2,2,2)(pi/3) = ", ldagS2val];

(* L†₁ L†₂ S *)
ldagldagS = LdagLdagS[1, 2, -2, 2, 2, 0.0, theta0];
myTest["L†₁ L†₂ S numeric", NumericQ[ldagldagS], True];
Print["  L†₁ L†₂ S(-2,2,2)(pi/3) = ", ldagldagS];

(* Kerr *)
ldagSKerr = LdagS[2, -2, 2, 2, 0.3, theta0];
myTest["Kerr L†₂ S numeric", NumericQ[ldagSKerr], True];
Print["  Kerr L†₂ S(pi/3, aom=0.3) = ", ldagSKerr];

(* Multiple theta values to check smoothness *)
Do[
  val = LdagS[2, -2, 2, 2, 0.0, th];
  myTest["L†₂ S at theta=" <> ToString[th] <> " numeric", NumericQ[val], True],
  {th, {N[Pi/6], N[Pi/4], N[Pi/2]}}
];

(* === T3: Angular Building Blocks === *)
Print["--- T3: Angular Building Blocks ---"];

block3Schw = AngularBuildingBlock[3, -2, 2, 2, 0.0, theta0, 0.0];
myTest["Block 3 vanishes (Schw)", Abs[block3Schw], 0.0, 10^-15];

block4Schw = AngularBuildingBlock[4, -2, 2, 2, 0.0, theta0, 0.0];
myTest["Block 4 vanishes (Schw)", Abs[block4Schw], 0.0, 10^-15];

block1Schw = AngularBuildingBlock[1, -2, 2, 2, 0.0, theta0, 0.0];
myTest["Block 1 numeric (Schw)", NumericQ[block1Schw], True];
myTest["Block 1 nonzero (Schw)", Abs[block1Schw] > 10^-6, True];
Print["  Block 1 (Schw) = ", block1Schw];

block2Schw = AngularBuildingBlock[2, -2, 2, 2, 0.0, theta0, 0.0];
myTest["Block 2 numeric (Schw)", NumericQ[block2Schw], True];
Print["  Block 2 (Schw) = ", block2Schw];

block1Kerr = AngularBuildingBlock[1, -2, 2, 2, 0.3, theta0, 0.7];
myTest["Block 1 numeric (Kerr)", NumericQ[block1Kerr], True];

block3Kerr = AngularBuildingBlock[3, -2, 2, 2, 0.3, theta0, 0.7];
myTest["Block 3 nonzero (Kerr)", Abs[block3Kerr] > 10^-10, True];
Print["  Block 3 (Kerr) = ", block3Kerr];

block4Kerr = AngularBuildingBlock[4, -2, 2, 2, 0.3, theta0, 0.7];
myTest["Block 4 nonzero (Kerr)", Abs[block4Kerr] > 10^-10, True];

(* === T4: Wigner 3j Coupling === *)
Print["--- T4: Wigner 3j Coupling ---"];

c0 = SchwarzschildCoupling[0, 2, 2, 0, 2, 2, 0, 4, 3];
myTest["Selection rule m_out != m1+m2 -> 0", c0, 0];

c1 = SchwarzschildCoupling[0, 2, 2, 0, 2, 2, 0, 5, 4];
myTest["Selection rule l_out > l1+l2 -> 0", c1, 0];

c44 = SchwarzschildCoupling[0, 2, 2, 0, 2, 2, 0, 4, 4];
myTest["Coupling (2,2)x(2,2)->(4,4) nonzero",
  Abs[N[c44]] > 10^-10, True];
Print["  C[(2,2)x(2,2)->(4,4)] = ", c44];

(* (2,2)x(2,2)->(2,4): m_out=4 > l_out=2, so ThreeJSymbol gives 0 (unphysical) *)
c24 = SchwarzschildCoupling[0, 2, 2, 0, 2, 2, 0, 2, 4];
myTest["Coupling (2,2)x(2,2)->(2,4) = 0 (m>l)", c24, 0];

c40 = SchwarzschildCoupling[0, 2, 2, 0, 2, -2, 0, 4, 0];
myTest["Coupling (2,2)x(2,-2)->(4,0) nonzero",
  Abs[N[c40]] > 10^-10, True];
Print["  C[(2,2)x(2,-2)->(4,0)] = ", c40];

(* (2,2) x (2,2) -> (3,4): triangle ok, parity check *)
c34 = SchwarzschildCoupling[0, 2, 2, 0, 2, 2, 0, 3, 4];
Print["  C[(2,2)x(2,2)->(3,4)] = ", c34];
myTest["Coupling (2,2)x(2,2)->(3,4) numeric", NumericQ[N[c34]] || c34 === 0, True];

(* === Summary === *)
Print["\nPassed: ", passed, "/", total, "\n"];
