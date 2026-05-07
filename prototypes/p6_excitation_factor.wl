(* Plan 6: Schwarzschild excitation factor prototype *)
(* Compute ξ_{44} ≈ 0.137 using contour integration *)

baseDir = Directory[];
AppendTo[$Path, FileNameJoin[{baseDir, "packages"}]];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["HighPrecQNM`"];
Needs["SourceTerm`"];
Get[FileNameJoin[{baseDir, "tests", "qnm_hp_value.m"}]];

Print["=== Schwarzschild Excitation Factor ===\n"];

(* Parameters *)
s = -2; l1 = 2; m1 = 2;
l2 = 4; m2 = 4;
wp = 50;

(* First-order QNM *)
om1 = SetPrecision[omegaHP220, wp];
Alm1 = SetPrecision[l1(l1 + 1) - s(s + 1), wp];
Print["First-order: omega1 = ", N[om1, 15], " Alm1 = ", N[Alm1, 5]];

(* Second-order frequency: omega2 = 2*omega1 for ++ channel *)
om2 = SetPrecision[2 om1, wp];
Alm2 = SetPrecision[l2(l2 + 1) - s(s + 1), wp];
Print["Second-order: omega2 = ", N[om2, 15], " Alm2 = ", N[Alm2, 5]];

(* === Step 1: Homogeneous "in" solution at omega2, l=4 === *)
(* R_in at omega2 satisfies ingoing BC at horizon *)
(* For the integral, we need R_in(r, omega2) along the contour *)

Print["\n--- Computing homogeneous solution at omega2 ---"];
nLeaver = 200;
coeffsIn = LeaverCoefficients[om2, s, l2, m2, 0, Alm2, nLeaver, "Method" -> "Backward", "WorkingPrecision" -> wp];
Print["Leaver coefficients computed: ", nLeaver, " terms"];
Print["|a_last| = ", ScientificForm[Abs[N[coeffsIn[[-1]]]], 3]];

(* === Step 2: Set up contour === *)
(* Vertical contour at xR = 5, from y=0 to y=-yMax *)
xR = SetPrecision[5, wp];
yMax = SetPrecision[30, wp];
nPts = 60;

yPts = Table[SetPrecision[-yMax i/nPts, wp], {i, 0, nPts}];
rPts = Table[xR + I y, {y, yPts}];

Print["\nContour: xR=", N[xR], " yMax=", N[yMax], " nPts=", nPts];

(* === Step 3: Evaluate source Q(r) and R_in(r) along contour === *)
Print["\n--- Evaluating source and homogeneous solution along contour ---"];

(* Leaver series evaluation helper *)
evalLeaverAt[omega_, ss_, ll_, mm_, aa_, Alm_, coeffs_, r_] := Module[
  {rp, rm, sigma, xi, pref, sumVal},
  rp = SetPrecision[1 + Sqrt[1 - aa^2], wp];
  rm = SetPrecision[1 - Sqrt[1 - aa^2], wp];
  sigma = SetPrecision[(2 omega rp - mm aa)/(rp - rm), wp];
  xi = SetPrecision[(r - rp)/(r - rm), wp];
  pref = SetPrecision[(r - rp)^(-1 - ss + I omega + I sigma) (r - rm)^(-ss - I omega + I sigma) Exp[I omega r], wp];
  sumVal = SetPrecision[0, wp];
  Do[sumVal += coeffs[[n + 1]] xi^n, {n, 0, Length[coeffs] - 1}];
  SetPrecision[pref sumVal, wp]
];

(* Evaluate R_in at omega2 along contour *)
RinVals = Table[
  evalLeaverAt[om2, s, l2, m2, 0, Alm2, coeffsIn, r],
{r, rPts}];
Print["R_in evaluated at ", Length[RinVals], " points"];
Print["  |R_in(xR)| = ", ScientificForm[Abs[N[RinVals[[1]]]], 5]];
Print["  |R_in(xR-30i)| = ", ScientificForm[Abs[N[RinVals[[-1]]]], 5]];

(* Evaluate source Q(r) along contour *)
QVals = Table[
  SourceQSchwarzschild[om1, l1, m1, Alm1, r, wp],
{r, rPts}];
Print["\nQ(r) evaluated at ", Length[QVals], " points"];
Print["  |Q(xR)| = ", ScientificForm[Abs[N[QVals[[1]]]], 5]];
Print["  |Q(xR-30i)| = ", ScientificForm[Abs[N[QVals[[-1]]]], 5]];

(* === Step 4: Compute the Green's function integral === *)
(* I = ∫ R_in(r) Q(r) / Delta(r)^{s+1} dr along contour *)
(* For s=-2: Delta^{s+1} = Delta^{-1} = 1/Delta *)
(* So integrand = R_in(r) Q(r) Delta(r) *)
(* The contour is vertical: dr = i dy *)

Print["\n--- Computing Green's function integral ---"];

integrand = Table[
  Module[{delta},
    delta = KerrDelta[rPts[[i]], 0];
    SetPrecision[RinVals[[i]] QVals[[i]] delta, wp]
  ],
{i, Length[rPts]}];

(* Trapezoidal integration along vertical contour *)
dy = SetPrecision[yMax/nPts, wp];
integral = SetPrecision[0, wp];
Do[
  integral += (integrand[[i]] + integrand[[i + 1]])/2 (I dy);
, {i, 1, nPts}];

Print["Raw integral I = ", N[integral, 10]];
Print["|I| = ", ScientificForm[Abs[N[integral]], 5]];

(* === Step 5: Compute excitation factor === *)
(* ξ = I / (normalization) *)
(* The normalization involves the Wronskian and first-order amplitude *)
(* For now, compute |I| and see if we can calibrate *)

(* The excitation factor also needs the Wronskian of the two homogeneous solutions *)
(* Wronskian: W = Delta^{s+1} (R_in R_up' - R_up R_in') = const *)
(* For large r: R_in ~ A_in r^{-1} e^{iωr} + A_out r^{-1-2s} e^{-iωr} *)
(* We can extract A_in from the Leaver series asymptotic *)

(* Simpler approach: use the fact that for QNM frequency ω₂, *)
(* the excitation factor involves residue of the Green's function *)
(* B_{lmn} = ∫ R_in Q / (2 i ω₂ A_in A_out^{(up)}) dr *)

Print["\n--- Normalization factors ---"];
(* First-order amplitude: C_1 ∝ integral of initial data *)
(* For QNM excitation: *)
(* ξ = B₂ / B₁² where B = excitation coefficient *)
(* The ratio depends on the normalization of R_in *)

(* Let me try to compute R_in at large r to extract the asymptotic amplitude *)
rFar = SetPrecision[100, wp];
RinFar = evalLeaverAt[om2, s, l2, m2, 0, Alm2, coeffsIn, rFar];
Print["R_in(100) = ", N[RinFar, 8]];
Print["|R_in(100) * r * exp(-i*omega2*r)| = ", Abs[N[RinFar 100 Exp[-I om2 100]]]];

(* Actually, let me just compute the ratio directly *)
(* ξ_{44} = Z_{44} / (Z_{22})² *)
(* where Z_{lm} = ∫ R^{in}_{lm}(r; 2ω) Q_{lm}(r) Delta^{s-1} dr *)
(* For now, output the raw integral and compare with expected *)

Print["\n=== Results ==="];
Print["Raw integral magnitude: ", Abs[N[integral]]];
Print["Expected |ξ_{44}| ≈ 0.137 (Paper I Table I)"];
Print["\nThis prototype gives the raw integral only."];
Print["Full normalization requires Wronskian and first-order amplitude."];
Print["\nDone"];
