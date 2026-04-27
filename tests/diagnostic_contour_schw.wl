(* Diagnostic: Full contour solver test for Schwarzschild *)
(* Target: (l=2,m=2,n=0)^2 -> (l_Q=4,m_Q=4) at a=0 *)
(* Expected: |M_h^SpEC| ≈ 0.137, Arg ≈ -0.083 *)

$projectRoot = "/Users/bytedance/nonlinear_Teukolsky";
SetDirectory[$projectRoot];
AppendTo[$Path, FileNameJoin[{$projectRoot, "packages"}]];

Get["packages/KerrGeometry.wl"];
Get["packages/NewmanPenrose.wl"];
Get["packages/TeukolskyEquation.wl"];
Get["packages/SpinWeightedHarmonics.wl"];
Get["packages/TeukolskyRadial.wl"];
Get["packages/KerrQNM.wl"];
Get["packages/ModeCoupling.wl"];
Get["packages/SourceTerm.wl"];
Get["packages/SecondOrderSolver.wl"];

Print["=== Full contour solver: Schwarzschild (2,2,0)^2 -> (4,4) ==="];
Print["Paper I: |M_h^SpEC| = 0.137, Arg = -0.083"];
Print[""];

(* First verify the key inputs *)
Module[{qnm, omega, lambda, aCoeffs, sumAn},
  qnm = KerrQNMData[2, 2, 2, 0, 0];
  omega = qnm["omega"];
  lambda = qnm["Alm"];
  Print["omega_L = ", omega];
  Print["lambda_L = ", lambda];
  Print["omega_Q = ", 2 omega];
  Print["lambda_Q = ", N[4*5 - (-2)(-1)]];
  
  aCoeffs = LeaverCoefficients[2, omega, 2, 0, lambda, 200];
  sumAn = Total[aCoeffs];
  Print["Sum(a_n) = ", sumAn];
  Print["|Sum(a_n)| = ", Abs[sumAn]];
  Print[""];
];

(* Run contour solver with reduced resolution for speed *)
Print["Starting contour solver..."];
Print["(Using nPts=100 for speed; paper uses ~500)"];
Print[""];

Timing[
  result = Quiet[SecondOrderExcitationFactor[2, 2, 0, 4, 0,
    "YMax" -> 100, "YBottom" -> -5, "XRight" -> 3,
    "NLeaver" -> 150, "Verbose" -> True]];
]

Print["\n=== RESULTS ==="];
If[AssociationQ[result],
  Print["E = ", result["E"]];
  Print["|E| = ", Abs[result["E"]]];
  Print["M_h^SpEC = ", result["MhSpEC"]];
  Print["|M_h^SpEC| = ", result["Amplitude"]];
  Print["Arg(M_h^SpEC) = ", result["Phase"]];
  Print[""];
  Print["Paper I: |M_h^SpEC| = 0.137"];
  Print["Our:     |M_h^SpEC| = ", result["Amplitude"]];
  Print["Relative error = ", Abs[result["Amplitude"] - 0.137] / 0.137];
,
  Print["FAILED: ", result];
];

Print["\nDone."];
