(* Symbolically derive the Kerr three-term recurrence coefficients
   for the diagnostic convention:
   R = e^{iωr} (r-rp)^{-iσ} (r-rm)^{2iω+iσ} Σ aₙ ξⁿ
   where ξ = (r-rp)/(r-rm), σ = (2ωrp-ma)/(rp-rm) *)

Print["=== Deriving Kerr Leaver recurrence (diagnostic convention) ===\n"];

(* Strategy: substitute R = P(r) ξ^n into the Teukolsky equation,
   where P(r) = e^{iωr} (r-rp)^{-iσ} (r-rm)^{2iω+iσ}
   Then the equation becomes α_n a_{n+1} + β_n a_n + γ_n a_{n-1} = 0 *)

Module[{rp, rm, kappa, sigma, Delta, K, s = 2, 
  omega, m, a, lambda,
  P, dP, d2P, xiExpr, dxi,
  Rfull, dR, d2R, eq, collected,
  coeffN, coeffNp1, coeffNm1},

  rp = 1 + Sqrt[1 - a^2];
  rm = 1 - Sqrt[1 - a^2];
  kappa = Sqrt[1 - a^2];
  sigma = (2 omega rp - m a) / kappa;

  Delta = r^2 - 2 r + a^2;
  K = (r^2 + a^2) omega - m a;

  (* Express everything in terms of ξ = (r-rp)/(r-rm) *)
  (* Key identities: 
     r - rp = kappa ξ/(ξ-1)·(rm-rp)... no, let me use r directly.
     Actually, it's easier to compute the recurrence by looking at
     the behavior of each term in the Teukolsky equation *)

  (* For P(r) = e^{iωr} (r-rp)^{-iσ} (r-rm)^{2iω+iσ}: *)
  (* d(log P)/dr = iω - iσ/(r-rp) + (2iω+iσ)/(r-rm) *)
  
  (* The Teukolsky equation in standard form:
     Delta R'' + (s+1)(2r-2) R' + ((K^2+2is(r-1)K)/Delta + 4isωr + λ)R = 0 *)

  (* Substituting R = P(r) f(r) where f = Σ aₙ ξⁿ: *)
  (* Delta (P f)'' + (s+1)(2r-2)(P f)' + V(r) P f = 0 *)
  (* where V = (K^2+2is(r-1)K)/Delta + 4isωr + λ *)

  (* Expanding: Delta(P''f + 2P'f' + Pf'') + (s+1)(2r-2)(P'f + Pf') + V P f = 0 *)
  (* Dividing by P: Delta(P''/P f + 2P'/P f' + f'') + (s+1)(2r-2)(P'/P f + f') + V f = 0 *)

  (* Let p = P'/P = iω - iσ/(r-rp) + (2iω+iσ)/(r-rm) *)
  (* Then P''/P = p^2 + p' *)
  (* p' = iσ/(r-rp)^2 - (2iω+iσ)/(r-rm)^2 *)

  pp = I omega - I sigma/(r - rp) + (2 I omega + I sigma)/(r - rm);
  dp = I sigma/(r - rp)^2 - (2 I omega + I sigma)/(r - rm)^2;

  (* f = ξ^n, f' = n ξ^(n-1) dξ/dr, f'' = n(n-1) ξ^(n-2) (dξ/dr)^2 + n ξ^(n-1) d²ξ/dr² *)
  (* ξ = (r-rp)/(r-rm), dξ/dr = (rm-rp)/(r-rm)^2 = -kappa/(r-rm)^2 *)
  (* But ξ/(r-rm) = (r-rp)/(r-rm)^2 *)
  (* d²ξ/dr² = 2 kappa/(r-rm)^3 *)

  dxi = -kappa / (r - rm)^2;
  d2xi = 2 kappa / (r - rm)^3;

  (* The equation divided by P × ξ^n is: *)
  (* Delta [p² + dp + 2p n ξ^(-1) dξ + n(n-1) ξ^(-2) (dξ)² + n ξ^(-1) d²ξ] *)
  (* + (s+1)(2r-2) [p + n ξ^(-1) dξ] *)
  (* + V = 0 *)

  (* Express ξ^(-1) = (r-rm)/(r-rp), (dξ)² = kappa²/(r-rm)^4, ξ^(-2)(dξ)² = kappa²/((r-rp)²(r-rm)²) *)
  
  (* To get the three-term recurrence, we need terms proportional to ξ^1, ξ^0, ξ^(-1) *)
  (* ξ^1 coefficient → α_n (multiplies a_{n+1}) *)
  (* ξ^0 coefficient → β_n (multiplies a_n) *)
  (* ξ^(-1) coefficient → γ_n (multiplies a_{n-1}) *)

  (* Multiply everything by (r-rp)(r-rm)/Delta to clear denominators *)
  (* Since Delta = (r-rp)(r-rm) + ... wait, Delta = r²-2r+a² = (r-rp)(r-rm) *)
  (* So Delta/(r-rp)(r-rm) = 1. But we need to handle the V/Delta term. *)

  (* Actually, the equation becomes, after division by P×ξⁿ and multiplication by (r-rm)²/kappa²: *)
  (* ... this is getting very messy. Let me just compute numerically. *)

  Print["Using numerical verification approach instead."];
];

(* Practical approach: numerically compute the recurrence at specific (ω, a) *)
(* Compare forward recurrence using schwAlpha/schwBeta/schwGamma vs a general method *)

Print["\n=== Numerical derivation of Kerr recurrence ==="];

Module[{omega, s = 2, l = 2, m = 2, a, Alm, rp, rm, sigma, kappa,
  P, dP, d2P, V, teukolskyEq, coeffs},

  omega = SetPrecision[0.4 - 0.09 I, 30];
  a = SetPrecision[3/10, 30];
  Alm = SetPrecision[4, 30];
  rp = SetPrecision[1 + Sqrt[1 - a^2], 30];
  rm = SetPrecision[1 - Sqrt[1 - a^2], 30];
  kappa = SetPrecision[Sqrt[1 - a^2], 30];
  sigma = SetPrecision[(2 omega rp - m a)/(rp - rm), 30];

  Print["  omega=", N[omega, 10], " a=", N[a], " Alm=", N[Alm]];
  Print["  rp=", N[rp, 10], " rm=", N[rm, 10], " sigma=", N[sigma, 10]];

  (* The prefactor P and its derivatives *)
  pFn[r_] := Exp[I omega r] (r - rp)^(-I sigma) (r - rm)^(2 I omega + I sigma);
  logP[r_] := I omega r - I sigma Log[r - rp] + (2 I omega + I sigma) Log[r - rm];
  dLogP[r_] := I omega - I sigma/(r - rp) + (2 I omega + I sigma)/(r - rm);
  d2LogP[r_] := I sigma/(r - rp)^2 - (2 I omega + I sigma)/(r - rm)^2;

  (* For the Teukolsky equation: *)
  (* Delta R'' + (s+1) Delta' R' + V R = 0 *)
  (* where V = (K^2+2is(r-M)K)/Delta + 4isωr + λ *)
  (* and Delta' = 2r-2, Delta = r^2-2r+a^2 *)
  
  (* With R = P(r) f(r) and f = Σ aₙ ξⁿ: *)
  (* Replace f' = f × n/ξ × dξ/dr for the ξⁿ piece *)
  (* The three-term recurrence comes from the equation: *)
  (* C(r) ξ × a_{n+1} + D(r) × a_n + E(r) / ξ × a_{n-1} = 0 *)
  (* where C, D, E are independent of n in a suitable basis *)
  
  (* Actually the standard derivation uses the fact that *)
  (* Delta/(r-rp)/(r-rm) = 1, K is a polynomial in r, etc. *)
  (* The key is to express everything as a Laurent series in ξ *)
  
  (* Let me use a different approach: just solve for 3 consecutive coefficients *)
  (* numerically, which gives us the recurrence coefficients *)
  
  (* Compute aₙ via forward recurrence with trial alpha/beta/gamma *)
  (* and verify against direct ODE solution *)
  
  (* METHOD: Compute aₙ by plugging R = P(r) Σ aₙ ξⁿ into Teukolsky eq *)
  (* at r = rp + ε (near horizon), collect powers of ξ ≈ ε/(ε+kappa) → 0 *)
  
  Print["\n  Computing coefficients by indicial equation method..."];
  
  (* Near r = rp + ε:
     ξ ≈ ε/(ε+kappa) → small
     r - rm = kappa + ε
     Delta = (r-rp)(r-rm) = ε(kappa+ε)
     P ≈ e^{iω(rp+ε)} ε^{-iσ} (kappa+ε)^{2iω+iσ}
  *)
  
  (* The Teukolsky equation becomes, after dividing by P×ε^n: *)
  (* terms proportional to ε^{-1}, ε^0, ε^1 give the three-term recurrence *)
  
  (* Alternative: compute with Taylor expansion *)
  
  Print["  Using matrix element extraction..."];
  
  (* Compute the n-th recurrence equation by evaluating the Teukolsky equation
     with R = P(r) × ξ^k for k = n-1, n, n+1, and taking ratios *)
  
  (* For a clean derivation, let me compute the "operator" *)
  (* L[f] = Δf'' + (s+1)(2r-2)f' + Vf where V includes the potential *)
  (* Then L[P ξⁿ] should be a linear combination of P ξⁿ⁻¹, P ξⁿ, P ξⁿ⁺¹ *)
  
  (* Let me compute L[P ξⁿ] / P at a test point r₀ and extract the ξ-coefficients *)
  
  r0 = SetPrecision[5, 30];
  xi0 = (r0 - rp)/(r0 - rm);
  
  DeltaFn[r_] := r^2 - 2 r + a^2;
  KFn[r_] := (r^2 + a^2) omega - m a;
  VFn[r_] := (KFn[r]^2 + 2 I s (r - 1) KFn[r])/DeltaFn[r] + 4 I s omega r + Alm - s(s+1);
  
  (* Compute L[P ξⁿ] / P for three values of n *)
  LoverP[n_, r_] := Module[{pp, dp2, dxi1, d2xi1, dlt, fpp, fp1, vv},
    pp = dLogP[r];
    dp2 = d2LogP[r];
    dxi1 = -kappa/(r - rm)^2;
    d2xi1 = 2 kappa/(r - rm)^3;
    xi = (r - rp)/(r - rm);
    dlt = DeltaFn[r];
    vv = VFn[r];
    
    dlt (pp^2 + dp2 + 2 pp n xi^(-1) dxi1 + n(n-1) xi^(-2) dxi1^2 + n xi^(-1) d2xi1) xi^n +
    (s + 1)(2 r - 2)(pp + n xi^(-1) dxi1) xi^n +
    vv xi^n
  ];
  
  (* Evaluate at 3 different test points to get the coefficients *)
  (* L[P ξⁿ]/P should = αₙ ξ^{n+1} + βₙ ξⁿ + γₙ ξ^{n-1} *)
  (* That means L[P ξⁿ]/P / ξⁿ = αₙ ξ + βₙ + γₙ ξ^{-1} *)
  
  Do[
    f0 = LoverP[n, r0];
    (* Evaluate at 3 nearby r values to extract the 3 ξ-coefficients *)
    r1 = SetPrecision[4, 30]; r2 = SetPrecision[6, 30]; r3 = SetPrecision[8, 30];
    xi1 = (r1 - rp)/(r1 - rm); xi2 = (r2 - rp)/(r2 - rm); xi3 = (r3 - rp)/(r3 - rm);
    
    f1 = LoverP[n, r1] / xi1^n;
    f2 = LoverP[n, r2] / xi2^n;
    f3 = LoverP[n, r3] / xi3^n;
    
    (* Solve: f_k = alpha ξ_k + beta + gamma/ξ_k *)
    mat = {{xi1, 1, 1/xi1}, {xi2, 1, 1/xi2}, {xi3, 1, 1/xi3}};
    vec = {f1, f2, f3};
    sol = LinearSolve[mat, vec];
    
    Print["  n=", n, ": alpha=", N[sol[[1]], 10], " beta=", N[sol[[2]], 10], " gamma=", N[sol[[3]], 10]];
    
    (* Compare with Schwarzschild (if a were 0) *)
    If[n <= 2,
      schwA = n^2 - 4 I omega n + 2 n - 4 I omega + 1;
      Print["      schwAlpha[", n, "]=", N[schwA, 10], " (for comparison)"];
    ];
  , {n, 0, 5}];
];

Print["\n=== Done ==="];
