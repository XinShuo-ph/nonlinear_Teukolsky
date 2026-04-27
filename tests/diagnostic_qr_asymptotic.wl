(* Verify Q(r) ~ O(r^2) asymptotic behavior using A-coefficient path *)

Print["=== Q(r) Asymptotic Behavior ==="];

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];
Needs["SourceTerm`"];

ClearRadialCache[];

Print["Computing Q(r) at multiple radii for Schwarzschild l_L=2, l_Q=4..."];
Print["Using analytical 3j angular integrals (bypassing NIntegrate)..."];

(* QNM data *)
wv = 0.37367168441804 - 0.08896232037555 I;
lamv = 0;  (* s=+2, l=2 *)
sv = 2; mv = 2; av = 0;
nMax = 100;

I1 = 5 / (3 Sqrt[7 Pi]);
I2 = 5 / (2 Sqrt[42 Pi]);

rVals = {3, 4, 5, 6, 8, 10, 15, 20, 30, 40, 50};

Print["\n  r        |Q(r)|        |Q(r)|/r^2     |Q(r)/r^2 normalized|"];
Print["  -------  -----------  -----------     -------------------"];

Module[{qList = {}, normFactor},
  Do[
    Module[{dArr, g, gb, a1, a2, delta, Qr},
      dArr = StableDdagArray[6, sv, wv, mv, av, lamv, N[rv], nMax];
      g = rv; gb = rv;
      a1 = SourceA1[dArr, g, gb];
      a2 = SourceA2[dArr, g, gb];
      delta = rv^2 - 2 rv;
      Qr = -(delta^6 / 16) (4 I1 a1 + 2 Sqrt[6] I2 a2);
      AppendTo[qList, {rv, Qr}];
      Print["  ", PaddedForm[rv, {4, 0}], "  ", 
            ScientificForm[Abs[Qr], 5], "  ",
            ScientificForm[Abs[Qr] / rv^2, 5], "  ",
            N[Qr / rv^2]];
    ];
  , {rv, rVals}];

  Print["\nAsymptotic ratio Q(r)/r^2 at large r:"];
  Module[{q30 = qList[[9, 2]], q40 = qList[[10, 2]], q50 = qList[[11, 2]]},
    Print["  Q(30)/30^2 = ", q30 / 900];
    Print["  Q(40)/40^2 = ", q40 / 1600];
    Print["  Q(50)/50^2 = ", q50 / 2500];
    Print["  Ratio (Q50/50^2) / (Q30/30^2) = ", (q50/2500) / (q30/900)];
  ];
];

Print["\nDone."];
