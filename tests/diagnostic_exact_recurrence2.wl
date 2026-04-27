(* Derive the three-term recurrence from the Schwarzschild Teukolsky equation
   using the Leaver ansatz: R = e^{iwr} (r-2)^beta Sum[a_n z^n, {n,0,Inf}]
   where z = (r-2)/r and beta = -s - 2iw *)

ClearAll["Global`*"];

s = 2; MM = 1;
lambda = -s (s + 1);  (* Schwarzschild l=2, s=2: lambda = Alm - s(s+1) = 4 - 6 = -2 *)
(* Actually Alm for s=2, l=2 = 4, and lambda in the equation is usually Alm + s(s+1) *)
(* Let's keep it symbolic for now *)

Print["=== Deriving three-term recurrence from Teukolsky equation ==="];
Print["Schwarzschild: s=", s, ", M=", MM];

(* Standard Teukolsky radial equation:
   Delta R'' + (s+1)(2r-2M) R' + [K^2 - 2is(r-M)K)/Delta + 4iswr + lam] R = 0
   where Delta = r(r-2M), K = wr^2, lam = Alm - s(s+1) + s *)
(* Actually from Teukolsky (1973), the equation is:
   Delta^{-s} d/dr[Delta^{s+1} dR/dr] + [K^2 - 2is(r-M)K]/Delta + 4iswr + lambda] R = 0
   where lambda = Alm - s(s+1) + s^2 + s *)
(* Expanding the derivative:
   Delta R'' + (s+1)(2r-2M)R' + V R = 0
   V = [K^2 - 2is(r-M)K]/Delta + 4iswr + lam *)

(* Let's use the standard notation from the literature *)
(* For Schwarzschild s=2, l=2: Alm = 4, so lam = Alm + s(s+1) = 4+6 = 10? *)
(* No: different papers use different lambda. Let's be explicit. *)
(* Paper Leaver 1985: uses Al + s(s+1) *)
(* BHPT: uses Alm directly *)

(* Let's derive everything from the ODE and match coefficients *)

Print["\n--- Using Leaver ansatz directly ---"];
Print["R(r) = e^{iwr} (r-2)^beta Sum[a_n ((r-2)/r)^n]"];
Print["beta = -s - 2iw"];

(* Substitute r = 2/(1-z), so z = (r-2)/r *)
(* r = 2/(1-z), r-2 = 2z/(1-z), dr = 2/(1-z)^2 dz *)
(* Delta = r(r-2) = 4z/(1-z)^2 *)
(* K = w r^2 = 4w/(1-z)^2 *)

(* Ansatz: R = e^{iw * 2/(1-z)} * (2z/(1-z))^beta * Sum[a_n z^n] *)
(* Let P(z) = e^{2iw/(1-z)} * (2z/(1-z))^beta *)
(* R = P(z) * g(z), g(z) = Sum[a_n z^n] *)

(* Instead of transforming the equation, let me directly substitute and collect *)
(* Use the direct substitution approach: plug the series into the ODE at specific
   order and match coefficients *)

(* Work with general w and Alm *)
Print["\n--- Direct coefficient extraction ---"];

(* The Teukolsky equation with Delta R'' + (s+1)Delta' R' + V R = 0 *)
(* In z-variable with R = P g: *)
(* After transformation, we get a three-term recurrence if P is chosen correctly *)

(* Leaver's approach: substitute R = e^{iwr} (r-r_+)^c Sigma a_n ((r-r_+)/(r-r_-))^n *)
(* into Delta R'' + (s+1)Delta' R' + V R = 0 *)
(* and collect terms at each power of u *)

(* Let me do this PURELY NUMERICALLY at a specific omega *)
(* Use the BHPT QNM for s=2, l=2, n=0 *)
w = 0.37367168441804166 - 0.08896231568893422 I;
Alm = 4;  (* s-2, l=2 *)

Print["omega = ", w];
Print["Alm = ", Alm];

(* BHPT recurrence coefficients for Schwarzschild *)
bhptAlpha[n_] := n^2 - 4 I w n + 2 n - 4 I w + 1;
bhptDelta[n_] := -2 n^2 + (16 I w - 2) n + 32 w^2 + 8 I w - Alm - s^2 + 1;
bhptGamma[n_] := n^2 - 8 I w n - 16 w^2 - s^2 + 1;

Print["\nBHPT coefficients:"];
Print["alpha(0) = ", bhptAlpha[0] // N];
Print["delta(0) = ", bhptDelta[0] // N];
Print["gamma(1) = ", bhptGamma[1] // N];

(* Now compute the NUMERICAL equation coefficients by substituting
   R(r) = e^{iwr}(r-2)^beta Sum[a_n z^n] into the equation *)

(* Method: at each order in z, the equation becomes alpha_n a_{n+1} + beta_n a_n + gamma_n a_{n-1} = 0 *)
(* I'll compute this by brute force: evaluate R with a_n as unknowns, substitute into the ODE *)

beta = -s - 2 I w;

Print["\nbeta = -s - 2iw = ", beta // N];

(* Direct computation: plug a finite series into the radial equation numerically *)
nmax = 8;
a = Table[Symbol["a" <> ToString[i]], {i, 0, nmax}];

(* Build R(r) numerically *)
Rnum[r_] := Exp[I w r] (r - 2)^beta Sum[a[[n + 1]] ((r - 2)/r)^n, {n, 0, nmax}];
DeltaF[r_] := r (r - 2);
KK[r_] := w r^2;

(* Teukolsky equation: Delta R'' + (s+1)(2r-2M) R' + V R = 0 *)
(* V = (K^2 - 2is(r-M)K)/Delta + 4iswr + Alm *)
VV[r_] := (KK[r]^2 - 2 I s (r - MM) KK[r])/DeltaF[r] + 4 I s w r + Alm;

(* Form the equation *)
eqn[r_] := DeltaF[r] D[Rnum[r], {r, 2}] + (s + 1) (2 r - 2 MM) D[Rnum[r], r] + VV[r] Rnum[r];

(* Evaluate at r=3 (z=1/3) and extract coefficients of a_n *)
Print["\n--- Extracting recurrence from numerical evaluation ---"];
Module[{rval = 3, eqVal, coeffs},
  eqVal = eqn[rval] // Expand;
  
  (* Extract coefficient of each a_n *)
  coeffs = Table[Coefficient[eqVal, a[[n + 1]]], {n, 0, nmax}];
  Print["Equation coefficients at r=3:"];
  Do[Print["  coeff(a", n, ") = ", coeffs[[n + 1]] // N], {n, 0, nmax}];
];

(* Better approach: evaluate the equation at z-order *)
(* The equation is Sum[...] = 0 where each term couples a_{n-1}, a_n, a_{n+1} *)
(* If we evaluate at a specific r, we get a LINEAR equation in the a_n *)
(* But the coefficients of a_n depend on r, so this doesn't directly give the recurrence *)

(* CORRECT approach: transform to z coordinates and collect by z-power *)
Print["\n--- Series expansion approach ---"];

(* Write R = e^{iwr} (r-2)^beta g(z) where z = (r-2)/r *)
(* In terms of r: z = 1 - 2/r *)
(* We need to express the ODE in terms of z and collect coefficient of z^n *)

(* Let me compute the ODE residual as a power series in z *)
(* R = P(z) g(z), g = Sum a_n z^n *)
(* The ODE becomes 0 = Sum (alpha_n a_{n+1} + delta_n a_n + gamma_n a_{n-1}) * z^n * P * ... *)

(* Simplest approach: use r = 2/(1-z) and compute everything as a series in z *)

ClearAll[Rnum, eqn];

Print["\nUsing series expansion in z..."];

(* Define everything in terms of z *)
rOfz[z_] := 2/(1 - z);
DeltaOfz[z_] := rOfz[z] (rOfz[z] - 2) // Simplify;
KOfz[z_] := w rOfz[z]^2;
VOfz[z_] := (KOfz[z]^2 - 2 I s (rOfz[z] - 1) KOfz[z])/DeltaOfz[z] + 4 I s w rOfz[z] + Alm;

(* The Teukolsky equation in z: *)
(* d/dr = (1-z)^2/2 d/dz *)
(* d^2/dr^2 = (1-z)^4/4 d^2/dz^2 - (1-z)^3/2 d/dz *)

(* Equation: Delta[(1-z)^4/4 R'' - (1-z)^3/2 R'] + (s+1)*2*(r-1)*[(1-z)^2/2 R'] + V R = 0 *)
(* where R' = dR/dz etc. *)

(* R = e^{2iw/(1-z)} (2z/(1-z))^beta g(z) *)
(* R = 2^beta e^{2iw/(1-z)} z^beta (1-z)^{-beta} g(z) *)
(* Let h(z) = z^beta (1-z)^{-beta} g(z) *)
(* R = 2^beta e^{2iw/(1-z)} h(z) *)

(* Factor out the exponential and 2^beta *)
(* Need equation for h(z) = z^beta (1-z)^{-beta} g(z) *)

(* Actually, let me just do this numerically with a finite series and pattern match *)
(* Use a large working precision *)

SetOptions[{N, SetPrecision}, WorkingPrecision -> 50];

Print["\nDirect recurrence extraction via residual series:"];

Module[{wp = 50, ww, betav, Almv, nser = 12},
  ww = SetPrecision[w, wp];
  betav = -s - 2 I ww;
  Almv = 4;
  
  (* Build R as a series in z up to order nser *)
  (* R(z) = e^{2iw/(1-z)} (2z/(1-z))^beta * Sum[a_n z^n, {n,0,nser}] *)
  (* Factor out the 2^beta constant *)
  (* R(z) = 2^beta * e^{2iw/(1-z)} * z^beta * (1-z)^{-beta} * Sum[a_n z^n] *)
  
  (* In terms of r: R(r) = e^{iwr} (r-2)^beta Sum[a_n ((r-2)/r)^n] *)
  (* The equation is: Delta d^2R/dr^2 + (s+1)*2*(r-M)*dR/dr + V*R = 0 *)
  
  (* Direct approach: compute f(z) = e^{-2iw/(1-z)} R(r(z)) = 2^beta z^beta (1-z)^{-beta} g(z) *)
  (* and derive the equation for f, then extract the equation for g *)
  
  (* Even simpler: just compute the residual of the series to each order *)
  (* The three-term recurrence alpha_n a_{n+1} + delta_n a_n + gamma_n a_{n-1} = 0 *)
  (* means: if we set a_{-1} = 0, a_0 = 1, then: *)
  (*   n=0: alpha_0 a_1 + delta_0 = 0 => a_1 = -delta_0/alpha_0 *)
  (*   n=1: alpha_1 a_2 + delta_1 a_1 + gamma_1 = 0 => a_2 = -(delta_1 a_1 + gamma_1)/alpha_1 *)
  
  (* Use BHPT coefficients to generate the series *)
  Module[{aCoeffs, alphaB, deltaB, gammaB},
    alphaB[n_] := n^2 - 4 I ww n + 2 n - 4 I ww + 1;
    deltaB[n_] := -2 n^2 + (16 I ww - 2) n + 32 ww^2 + 8 I ww - Almv - s^2 + 1;
    gammaB[n_] := n^2 - 8 I ww n - 16 ww^2 - s^2 + 1;
    
    aCoeffs = Table[0, nser + 1];
    aCoeffs[[1]] = SetPrecision[1, wp];
    aCoeffs[[2]] = -deltaB[0]/alphaB[0] // SetPrecision[#, wp] &;
    Do[
      aCoeffs[[n + 1]] = -(deltaB[n - 1] aCoeffs[[n]] + gammaB[n - 1] aCoeffs[[n - 1]])/alphaB[n - 1];
    , {n, 2, nser}];
    
    Print["First few series coefficients:"];
    Do[Print["  a_", n, " = ", aCoeffs[[n + 1]]], {n, 0, Min[5, nser]}];
    
    (* Now evaluate R(r) = e^{iwr} (r-2)^beta Sum a_n z^n at several r values *)
    (* and also compute R from NDSolve *)
    
    Module[{rr, Rleaver, residuals},
      Do[
        rr = SetPrecision[rv, wp];
        Module[{zz, Rlv, gval, dgval, ddgval, prefact, dprefact, ddprefact, RR, dRR, ddRR,
                deltaV, KV, VV, eqRes},
          zz = (rr - 2)/rr;
          gval = Sum[aCoeffs[[n + 1]] zz^n, {n, 0, nser}];
          dgval = Sum[n aCoeffs[[n + 1]] zz^(n - 1), {n, 1, nser}];
          ddgval = Sum[n (n - 1) aCoeffs[[n + 1]] zz^(n - 2), {n, 2, nser}];
          
          (* R = e^{iwr} (r-2)^beta g(z) *)
          prefact = Exp[I ww rr] (rr - 2)^betav;
          dprefact = D[Exp[I ww r] (r - 2)^betav, r] /. r -> rr;
          ddprefact = D[Exp[I ww r] (r - 2)^betav, {r, 2}] /. r -> rr;
          
          (* dz/dr = 2/r^2 *)
          Module[{dzdR = 2/rr^2, d2zdR2 = -4/rr^3},
            RR = prefact gval;
            dRR = dprefact gval + prefact (dgval dzdR);
            ddRR = ddprefact gval + 2 dprefact (dgval dzdR) + 
                   prefact (ddgval dzdR^2 + dgval d2zdR2);
            
            deltaV = rr (rr - 2);
            KV = ww rr^2;
            VV = (KV^2 - 2 I s (rr - 1) KV)/deltaV + 4 I s ww rr + Almv;
            
            eqRes = deltaV ddRR + (s + 1) 2 (rr - 1) dRR + VV RR;
            
            Print["r=", rv, ": |R| = ", Abs[RR], ", |residual| = ", Abs[eqRes], 
                  ", ratio = ", Abs[eqRes]/Abs[RR]];
          ];
        ];
      , {rv, {3, 4, 5, 7, 10}}];
    ];
    
    (* Now try with the factor (r-2)^beta * r^power *)
    Print["\n--- Testing with extra r^d factor ---"];
    (* What if R = e^{iwr} (r-2)^beta r^d g(z)? *)
    (* The BHPT Schwarzschild doesn't have r^d, but maybe it's needed *)
    
    (* From the symbolic analysis, the c+d = -5+2iw constraint *)
    (* beta = c = -2-2iw *)
    (* d = -5+2iw - c = -5+2iw+2+2iw = -3+4iw *)
    Module[{dd = -3 + 4 I ww},
      Print["Testing d = -3+4iw = ", dd];
      Do[
        Module[{rr = SetPrecision[rv, wp], zz, gval, prefact, dprefact, ddprefact,
                RR, dRR, ddRR, deltaV, KV, VV, eqRes},
          zz = (rr - 2)/rr;
          gval = Sum[aCoeffs[[n + 1]] zz^n, {n, 0, nser}];
          
          prefact = Exp[I ww rr] (rr - 2)^betav rr^dd;
          dprefact = D[Exp[I ww r] (r - 2)^betav r^dd, r] /. r -> rr;
          ddprefact = D[Exp[I ww r] (r - 2)^betav r^dd, {r, 2}] /. r -> rr;
          
          Module[{dzdR = 2/rr^2, d2zdR2 = -4/rr^3, dgval, ddgval},
            dgval = Sum[n aCoeffs[[n + 1]] zz^(n - 1), {n, 1, nser}];
            ddgval = Sum[n (n - 1) aCoeffs[[n + 1]] zz^(n - 2), {n, 2, nser}];
            
            RR = prefact gval;
            dRR = dprefact gval + prefact (dgval dzdR);
            ddRR = ddprefact gval + 2 dprefact (dgval dzdR) + 
                   prefact (ddgval dzdR^2 + dgval d2zdR2);
            
            deltaV = rr (rr - 2);
            KV = ww rr^2;
            VV = (KV^2 - 2 I s (rr - 1) KV)/deltaV + 4 I s ww rr + Almv;
            
            eqRes = deltaV ddRR + (s + 1) 2 (rr - 1) dRR + VV RR;
            
            Print["r=", rv, ": |R| = ", Abs[RR], ", |residual| = ", Abs[eqRes], 
                  ", ratio = ", Abs[eqRes]/Abs[RR]];
          ];
        ];
      , {rv, {3, 5, 10}}];
    ];
    
    (* Finally: determine the ACTUAL equation the series satisfies *)
    Print["\n=== Determining what equation the BHPT series satisfies ==="];
    Print["Method: compute R, R', R'' and then solve for V_eff"];
    Print["from Delta R'' + (s+1)Delta' R' + V_eff R = 0"];
    
    Do[
      Module[{rr = SetPrecision[rv, wp], zz, gval, dgval, ddgval,
              prefact, dprefact, ddprefact, dzdR, d2zdR2,
              RR, dRR, ddRR, deltaV, Veff},
        zz = (rr - 2)/rr;
        gval = Sum[aCoeffs[[n + 1]] zz^n, {n, 0, nser}];
        dgval = Sum[n aCoeffs[[n + 1]] zz^(n - 1), {n, 1, nser}];
        ddgval = Sum[n (n - 1) aCoeffs[[n + 1]] zz^(n - 2), {n, 2, nser}];
        
        prefact = Exp[I ww rr] (rr - 2)^betav;
        dprefact = D[Exp[I ww r] (r - 2)^betav, r] /. r -> rr;
        ddprefact = D[Exp[I ww r] (r - 2)^betav, {r, 2}] /. r -> rr;
        dzdR = 2/rr^2;
        d2zdR2 = -4/rr^3;
        
        RR = prefact gval;
        dRR = dprefact gval + prefact (dgval dzdR);
        ddRR = ddprefact gval + 2 dprefact (dgval dzdR) + 
               prefact (ddgval dzdR^2 + dgval d2zdR2);
        
        deltaV = rr (rr - 2);
        
        (* V_eff = -(Delta R'' + (s+1)Delta' R') / R *)
        Veff = -(deltaV ddRR + (s + 1) 2 (rr - 1) dRR)/RR;
        
        (* Compare with standard V *)
        Module[{KV = ww rr^2, Vstandard},
          Vstandard = (KV^2 - 2 I s (rr - 1) KV)/deltaV + 4 I s ww rr + Almv;
          Print["r=", rv, ": V_eff = ", Veff, ", V_std = ", Vstandard];
          Print["  V_eff - V_std = ", Veff - Vstandard];
        ];
      ];
    , {rv, {3, 4, 5, 7, 10}}];
  ];
];
