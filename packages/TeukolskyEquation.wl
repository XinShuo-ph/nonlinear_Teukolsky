(* ::Package:: *)

BeginPackage["TeukolskyEquation`", {"KerrGeometry`", "NewmanPenrose`"}];

TeukolskyRadialOpChandrasekhar::usage = "TeukolskyRadialOpChandrasekhar[s, f, r, omega, m, a, lambda] applies the Chandrasekhar-form radial Teukolsky operator to f(r). Returns 0 when f is a solution.";
TeukolskyRadialOpStandard::usage = "TeukolskyRadialOpStandard[s, f, r, omega, m, a, lambda] applies the standard-form radial Teukolsky operator.";
AngularEigenvalue::usage = "AngularEigenvalue[s, l, m, aomega] returns the angular eigenvalue lambda. For aomega=0, returns l(l+1)-s(s+1).";
LeaverQNM::usage = "LeaverQNM[s, l, m, a, n, opts] finds the QNM frequency using Leaver's continued fraction method. Returns Association with omega and eigenvalue.";
LeaverCFSchwarzschild::usage = "LeaverCFSchwarzschild[omega, s, l, nInv] evaluates the Leaver continued fraction for Schwarzschild.";
LeaverCoefficients::usage = "LeaverCoefficients[omega, s, l, m, a, Alm, nTerms, opts] computes Leaver series expansion coefficients. Options: Method (\"Forward\"/\"Backward\"), WorkingPrecision.";
LeaverSeriesComplex::usage = "LeaverSeriesComplex[omega, s, l, m, a, Alm, r, nTerms, opts] evaluates the Leaver series R(r) at complex r.";

Begin["`Private`"];

M = 1;

(* === Teukolsky Radial Operator: Chandrasekhar form === *)
(* For s=-2: D†₀(Delta² D†₀ R) + (lambda + 4iωr - 12iωM) Delta R = 0 *)
(* For s=+2: Delta^2 D₀(Delta^{-1} D₀ R) + (lambda + 4 + 4iωr + 4iω/r + ...) = 0 *)
(* We implement the s=-2 form which is most used *)
TeukolskyRadialOpChandrasekhar[-2, f_, r_, omega_, m_, a_, lambda_] := Module[
  {delta, K, R1, R2},
  delta = KerrDelta[r, a];
  K = KerrK[r, omega, m, a];
  R1 = ChanDnDag[0, f, r, omega, m, a];
  R2 = ChanDnDag[0, delta^2 R1, r, omega, m, a];
  R2 + (lambda + 4 I omega r - 12 I omega M) delta f
];

TeukolskyRadialOpChandrasekhar[2, f_, r_, omega_, m_, a_, lambda_] := Module[
  {delta, K, R1, R2},
  delta = KerrDelta[r, a];
  K = KerrK[r, omega, m, a];
  R1 = ChanDn[0, f, r, omega, m, a];
  R2 = delta^2 ChanDn[0, R1/delta, r, omega, m, a];
  R2 + (lambda + 4 - 4 I omega r + 12 I omega M) delta f
];

(* === Teukolsky Radial Operator: Standard form === *)
(* Delta^{-s} d/dr(Delta^{s+1} dR/dr) + (K^2 - 2is(r-M)K)/Delta + 4is omega r + lambda) R = 0 *)
TeukolskyRadialOpStandard[s_, f_, r_, omega_, m_, a_, lambda_] := Module[
  {delta, K, term1, term2, term3},
  delta = KerrDelta[r, a];
  K = KerrK[r, omega, m, a];
  term1 = delta^(-s) D[delta^(s+1) D[f, r], r];
  term2 = (K^2 - 2 I s (r - M) K)/delta f;
  term3 = (4 I s omega r + lambda) f;
  term1 + term2 + term3
];

(* === Angular Eigenvalue === *)
AngularEigenvalue[s_, l_, m_, 0] := l (l + 1) - s (s + 1);
AngularEigenvalue[s_, l_, m_, 0.] := N[l (l + 1) - s (s + 1)];

AngularEigenvalue[s_Integer, l_Integer, m_Integer, aomega_?NumericQ] := Module[{},
  If[aomega == 0, Return[l (l + 1) - s (s + 1)]];
  Block[{swshPath = FileNameJoin[{
    DirectoryName[FindFile["TeukolskyEquation`"]] // DirectoryName,
    "refs", "SpinWeightedSpheroidalHarmonics", "Kernel", "SpinWeightedSpheroidalHarmonics.m"
  }]},
    If[FileExistsQ[swshPath],
      Quiet[Get[swshPath]];
      SpinWeightedSpheroidalEigenvalue[s, l, m, aomega],
      l (l + 1) - s (s + 1) - 2 aomega m s^2/(l(l+1))
    ]
  ]
];

(* === Leaver Method: Three-term recurrence coefficients (Schwarzschild, BHPT convention) === *)
leaverBeta[s_] := s^2 - 1;

leaverAlpha[i_, omega_] := i^2 - 4 M I omega i + 2 i - 4 M I omega + 1;

leaverDelta[i_, omega_, s_, l_] := -2 i^2 - (2 - 16 M I omega) i + 
  32 M^2 omega^2 + 8 M I omega - l(l+1) + leaverBeta[s];

leaverGamma[i_, omega_, s_] := i^2 - 8 M I omega i - 16 M^2 omega^2 - leaverBeta[s] - 1;

(* Downward continued fraction via forward recurrence (Lentz method) *)
contFracDown[omega_, s_, l_, nInv_] := Module[
  {A, B, ak, bk, res = Indeterminate, j = nInv + 1},
  A[(nInv+1) - 2, omega] = 1;
  B[(nInv+1) - 2, omega] = 0;
  ak[k_, w_] := ak[k, w] = -leaverAlpha[k-1, w] leaverGamma[k, w, s];
  bk[k_, w_] := bk[k, w] = leaverDelta[k, w, s, l];
  A[(nInv+1) - 1, omega] = 0;
  B[(nInv+1) - 1, omega] = 1;
  A[k_, w_] := A[k, w] = bk[k, w] A[k-1, w] + ak[k, w] A[k-2, w];
  B[k_, w_] := B[k, w] = bk[k, w] B[k-1, w] + ak[k, w] B[k-2, w];
  res = A[j-1, omega] / B[j-1, omega];
  While[res =!= (res = A[j, omega] / B[j, omega]),
    res = A[j, omega] / B[j, omega]; j++
  ];
  res
];

LeaverCFSchwarzschild[omega_?NumericQ, s_Integer, l_Integer, nInv_Integer] := 
  leaverDelta[nInv, omega, s, l] + 
  If[nInv > 0,
    ContinuedFractionK[-leaverAlpha[nInv-i, omega] leaverGamma[nInv-i+1, omega, s],
      leaverDelta[nInv-i, omega, s, l], {i, 1, nInv}],
    0
  ] + contFracDown[omega, s, l, nInv];

(* === QNM Finder (Schwarzschild) === *)
LeaverQNM[s_Integer, l_Integer, m_Integer, 0, n_Integer, opts___Rule] := Module[
  {nInv = n, guess, sol, omega, wp},
  wp = "WorkingPrecision" /. {opts} /. {"WorkingPrecision" -> MachinePrecision};
  If[wp =!= MachinePrecision,
    Needs["HighPrecQNM`"];
    Return[<|"omega" -> HighPrecQNM`SchwarzQNMHP[s, l, n, wp], "lambda" -> SetPrecision[l(l+1) - s(s-1), wp]|>];
  ];
  guess = Switch[{Abs[s], l, n},
    {2, 2, 0}, 0.374 - 0.089 I,
    {2, 2, 1}, 0.347 - 0.274 I,
    {2, 3, 0}, 0.599 - 0.093 I,
    {2, 3, 1}, 0.583 - 0.281 I,
    {2, 4, 0}, 0.809 - 0.094 I,
    _, (l + 1/2)/Sqrt[27] - I (n + 1/2)/Sqrt[27]
  ];
  sol = FindRoot[
    {Re[LeaverCFSchwarzschild[x + I y, s, l, nInv]] == 0,
     Im[LeaverCFSchwarzschild[x + I y, s, l, nInv]] == 0},
    {x, Re[guess]}, {y, Im[guess]}
  ];
  omega = x + I y /. sol;
  If[Re[omega] < 0 && Im[omega] < 0, omega = -Conjugate[omega]];
  <|"omega" -> omega, "lambda" -> AngularEigenvalue[s, l, m, 0]|>
];

LeaverQNM[s_Integer, l_Integer, m_Integer, a_?NumericQ, n_Integer, opts___Rule] := Module[
  {wp, om, Alm},
  If[a == 0 || a == 0., Return[LeaverQNM[s, l, m, 0, n, opts]]];
  wp = "WorkingPrecision" /. {opts} /. {"WorkingPrecision" -> MachinePrecision};
  If[wp =!= MachinePrecision,
    Needs["HighPrecQNM`"];
    {om, Alm} = HighPrecQNM`KerrQNMHP[s, l, m, a, n, wp];
    <|"omega" -> om, "lambda" -> Alm|>,
    <|"omega" -> $Failed, "lambda" -> $Failed, "message" -> "Kerr MP QNM: use BHPT or specify WorkingPrecision"|>
  ]
];

LeaverCoefficients[omega_, s_, l_, m_, a_, Alm_, nTerms_Integer, opts___Rule] := Module[
  {method, wp, alpha, beta, gamma, coeffs, bk, rp, rm, sigma},
  method = "Method" /. {opts} /. {"Method" -> "Forward"};
  wp = "WorkingPrecision" /. {opts} /. {"WorkingPrecision" -> Precision[omega]};

  rp = 1 + Sqrt[1 - a^2];
  rm = 1 - Sqrt[1 - a^2];
  sigma = (2 omega rp - m a)/(rp - rm);

  alpha[n_] := n^2 + (2 - s - 2 I omega - 2 I sigma) n + 1 - s - 2 I omega - 2 I sigma;
  beta[n_] := -2 n^2 + (-2 + 2(4 + 2 Sqrt[1 - a^2]) I omega + 4 I sigma) n +
    (16 + 4 Sqrt[1 - a^2] - a^2) omega^2 - s - 1 - 2 a m omega - Alm +
    (4 + 2 Sqrt[1 - a^2]) I omega + (8 omega + 2 I) sigma;
  gamma[n_] := n^2 + (s - 6 I omega - 2 I sigma) n - 8 omega^2 - 4 I omega s - 8 omega sigma;

  coeffs = ConstantArray[SetPrecision[0, wp], nTerms];
  coeffs[[1]] = SetPrecision[1, wp];

  If[method === "Forward",
    If[nTerms >= 2,
      coeffs[[2]] = SetPrecision[-beta[0]/alpha[0], wp]];
    Do[
      coeffs[[n + 1]] = SetPrecision[(-beta[n - 1] coeffs[[n]] - gamma[n - 1] coeffs[[n - 1]]) / alpha[n - 1], wp];
    , {n, 2, nTerms - 1}];
  ];

  If[method === "Backward",
    coeffs[[-1]] = SetPrecision[1, wp];
    If[nTerms >= 2, coeffs[[-2]] = SetPrecision[-beta[nTerms - 1]/gamma[nTerms - 1], wp]];
    Do[
      coeffs[[n]] = SetPrecision[(-beta[n] coeffs[[n + 1]] - alpha[n] coeffs[[n + 2]]) / gamma[n], wp];
    , {n, nTerms - 2, 1, -1}];
    coeffs = coeffs / coeffs[[1]];
  ];

  coeffs
];

LeaverSeriesComplex[omega_, s_, l_, m_, a_, Alm_, r_, nTerms_Integer, opts___Rule] := Module[
  {wp, coeffs, rp, rm, xi, prefactor, sum, sigma},
  wp = "WorkingPrecision" /. {opts} /. {"WorkingPrecision" -> Precision[omega]};

  rp = SetPrecision[1 + Sqrt[1 - a^2], wp];
  rm = SetPrecision[1 - Sqrt[1 - a^2], wp];
  sigma = SetPrecision[(2 omega rp - m a)/(rp - rm), wp];

  xi = SetPrecision[(r - rp)/(r - rm), wp];
  prefactor = SetPrecision[(r - rp)^(-1 - s + I omega + I sigma) (r - rm)^(-s - I omega + I sigma) Exp[I omega r], wp];

  coeffs = LeaverCoefficients[omega, s, l, m, a, Alm, nTerms, opts];
  sum = SetPrecision[0, wp];
  Do[
    sum += coeffs[[n + 1]] xi^n;
  , {n, 0, nTerms - 1}];

  SetPrecision[prefactor sum, wp]
];

End[];

EndPackage[];
