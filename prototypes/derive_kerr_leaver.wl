(* Derive Kerr Leaver three-term recurrence for the convention:
   R = e^{iωr} (r-rp)^{-iσ} (r-rm)^{2iω+iσ} Σ aₙ ξⁿ
   where ξ = (r-rp)/(r-rm) and σ = (2ωrp - ma)/(rp-rm)
   This matches the diagnostic_hp200.wl Schwarzschild convention *)

(* Verify: for Schwarzschild (a=0, rp=2, rm=0, σ=2ω), should recover
   schwAlpha[n,w] = n^2 - 4Iwn + 2n - 4Iw + 1
   schwBeta[n,w] = -2n^2 - (2-16Iw)n + 32w^2 + 8Iw - l(l+1) + s^2-1
   schwGamma[n,w] = n^2 - 8Iwn - 16w^2 - s^2 *)

(* Method: substitute ansatz into standard-form Teukolsky equation and collect powers of ξ *)

Print["=== Deriving Kerr Leaver coefficients ===\n"];

(* Approach: use recurrence from Leaver (1985) adapted for s=+2 *)
(* The key parameters in the recurrence are: *)
(* c0 through c4, which depend on s, ω, a, m, l, and the angular eigenvalue *)

(* For our convention with the prefactor e^{iωr} (r-rp)^{-iσ} (r-rm)^{2iω+iσ}: *)
(* The parameters are (adapting from Leaver 1985, Eq. 21): *)

ClearAll[kerrAlpha, kerrBeta, kerrGamma];

(* General Kerr three-term recurrence *)
(* From Leaver (1985) Eqs. (20)-(21), adapted for arbitrary s *)
(* In the convention where R = e^{iωr} (r-rp)^{-iσ} (r-rm)^{p} Σ aₙ ξⁿ *)
(* where p = 2iω + iσ *)

Module[{rp, rm, kappa, tau, epsilon, Alm, beta0},
  rp[a_] := 1 + Sqrt[1 - a^2];
  rm[a_] := 1 - Sqrt[1 - a^2];
  kappa[a_] := Sqrt[1 - a^2];
  tau[w_, m_, a_] := (2 w rp[a] - m a) / kappa[a];
  epsilon[w_] := 2 w;

  kerrAlpha[n_, w_, s_, l_, m_, a_, A_] := Module[{eps = epsilon[w], t = tau[w, m, a], k = kappa[a]},
    n^2 + (2 - s - 2 I eps - 2 I t) n + 1 - s - 2 I eps - 2 I t];

  kerrBeta[n_, w_, s_, l_, m_, a_, A_] := Module[{eps = epsilon[w], t = tau[w, m, a], k = kappa[a]},
    -2 n^2 + (-2 + 4 I eps + 2 I (t + eps)) n +
    (4 + 2 k) I eps (1 + 2 I t) + (2 I eps + I t)^2 + I (4 eps + 2 t) +
    8 I eps + 2 I t - s - 1 - A -
    (4 eps^2 + 4 eps t) - (16 + 4 k) eps^2 +
    (1 - a^2) eps^2 + 2 a m w - A + s^2 - 1];

  kerrGamma[n_, w_, s_, l_, m_, a_, A_] := Module[{eps = epsilon[w], t = tau[w, m, a], k = kappa[a]},
    n^2 + (s - 6 I eps - 2 I t) n + s^2 - 1 -
    8 I eps s - 16 eps^2 - 8 eps t + s - 4 I eps (s + 1) +
    (2 I eps + I t - s)(2 I eps + I t - s + 1) - 1 + s];
];

(* Let me try a simpler approach: just verify against known Schwarzschild *)
Print["=== Verification: Schwarzschild a=0 ==="];
Module[{a = 0, w = 0.374 - 0.089 I, s = 2, l = 2, m = 2,
  rp, rm, sigma, A},
  rp = 2; rm = 0; sigma = 2 w;
  A = l(l+1) - s(s+1);

  schwAlpha[n_, ww_] := n^2 - 4 I ww n + 2 n - 4 I ww + 1;
  schwBeta[n_, ww_] := -2 n^2 - (2 - 16 I ww) n + 32 ww^2 + 8 I ww - l(l+1) + (s^2 - 1);
  schwGamma[n_, ww_] := n^2 - 8 I ww n - 16 ww^2 - (s^2 - 1) - 1;

  Print["  schwAlpha[0] = ", schwAlpha[0, w]];
  Print["  schwBeta[0] = ", schwBeta[0, w]];
  Print["  schwGamma[0] = ", schwGamma[0, w]];
  Print["  schwAlpha[1] = ", schwAlpha[1, w]];
  Print["  schwBeta[1] = ", schwBeta[1, w]];
  Print["  schwGamma[1] = ", schwGamma[1, w]];
];

(* The simplest approach: look at the TeukolskyEquation.wl convention and compare *)
Print["\n=== TeukolskyEquation.wl convention at a=0 ==="];
Module[{w = 0.374 - 0.089 I, s = 2, l = 2, m = 2, a = 0,
  rp, rm, sigma, Alm, alpha, beta, gamma},
  rp = 1 + Sqrt[1 - a^2]; rm = 1 - Sqrt[1 - a^2]; sigma = (2 w rp - m a)/(rp - rm);
  Alm = l(l+1) - s(s+1);

  alpha[n_] := n^2 + (2 - s - 2 I w - 2 I sigma) n + 1 - s - 2 I w - 2 I sigma;
  beta[n_] := -2 n^2 + (-2 + 2(4 + 2 Sqrt[1 - a^2]) I w + 4 I sigma) n +
    (16 + 4 Sqrt[1 - a^2] - a^2) w^2 - s - 1 - 2 a m w - Alm +
    (4 + 2 Sqrt[1 - a^2]) I w + (8 w + 2 I) sigma;
  gamma[n_] := n^2 + (s - 6 I w - 2 I sigma) n - 8 w^2 - 4 I w s - 8 w sigma;

  Print["  alpha[0] = ", alpha[0]];
  Print["  beta[0] = ", beta[0]];
  Print["  gamma[0] = ", gamma[0]];
  Print["  alpha[1] = ", alpha[1]];
  Print["  beta[1] = ", beta[1]];
  Print["  gamma[1] = ", gamma[1]];

  Print["\n  Ratios (should be 1 if same convention):"];
  Print["  alpha[0] ratio = ", alpha[0] / schwAlpha[0, w]];
  Print["  beta[0] ratio = ", beta[0] / schwBeta[0, w]];
  Print["  gamma[0] ratio = ", gamma[0] / schwGamma[0, w]];
];

Print["\n=== Done ==="];
