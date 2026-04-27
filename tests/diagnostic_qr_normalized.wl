(* Verify Q(r)/R^2 behavior - should be a polynomial × r^2 *)

Print["=== Normalized Q(r)/R^2 Behavior ==="];

$Path = Prepend[$Path, "/Users/bytedance/nonlinear_Teukolsky/packages"];
Needs["KerrGeometry`"];
Needs["NewmanPenrose`"];
Needs["TeukolskyEquation`"];
Needs["TeukolskyRadial`"];
Needs["SourceTerm`"];

ClearRadialCache[];

wv = 0.37367168441804 - 0.08896232037555 I;
lamv = 0;
sv = 2; mv = 2; av = 0;
nMax = 100;

I1 = 5 / (3 Sqrt[7 Pi]);
I2 = 5 / (2 Sqrt[42 Pi]);

rVals = {4, 5, 6, 8, 10, 15, 20, 30};

Print["  r     |Q/R^2| / r^2     Q/R^2 / r^2"];
Print["  ----  ---------------  ---------------"];

Do[
  Module[{dArr, g, gb, a1, a2, delta, Qr, Rval, ratio},
    dArr = StableDdagArray[6, sv, wv, mv, av, lamv, N[rv], nMax];
    Rval = dArr[[1]];
    g = rv; gb = rv;
    a1 = SourceA1[dArr, g, gb];
    a2 = SourceA2[dArr, g, gb];
    delta = rv^2 - 2 rv;
    Qr = -(delta^6 / 16) (4 I1 a1 + 2 Sqrt[6] I2 a2);
    ratio = Qr / Rval^2 / rv^2;
    Print["  ", rv, "   ", ScientificForm[Abs[ratio], 5], "   ", N[ratio, 6]];
  ];
, {rv, rVals}];

(* Expected: at large r, Q/R^2 ~ 4 omega^6 r^2 * <angular> *)
(* = 4 omega^6 * <angular> * r^2 *)
(* where <angular> = I₁*(lL+2)(lL-1) - sqrt(6)*I₂*sqrt((lL+2)(lL+1)lL(lL-1)) *)
Print["\nExpected asymptotic coefficient:"];
angFactor = I1 * 4 - Sqrt[6] * I2 * 2 * Sqrt[6];
Print["  Angular factor for Q/R^2: ", N[angFactor]];
Print["  4 omega^6 * angFactor = ", N[4 wv^6 * angFactor]];

Print["\nDone."];
