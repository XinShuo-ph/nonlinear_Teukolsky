(* Test NDSolve-based Teukolsky radial function evaluation *)
(* This uses ingoing boundary conditions at the horizon *)

ClearAll["Global`*"];

s = 2; M = 1; a = 0;  (* Schwarzschild *)
l = 2; m = 2;
omega = 0.37367168441804166 - 0.08896231568893422 I;
Alm = 4;  (* spin-weighted spheroidal eigenvalue for a=0 *)

rp = M + Sqrt[M^2 - a^2];  (* = 2M for Schwarzschild *)
rm = M - Sqrt[M^2 - a^2];  (* = 0 for Schwarzschild *)

Print["=== NDSolve Teukolsky Radial Function ==="];
Print["s=", s, ", l=", l, ", m=", m, ", a=", a];
Print["omega = ", omega];
Print["r+ = ", rp, ", r- = ", rm];

(* Standard Teukolsky equation: *)
(* Delta R'' + (s+1)(2r-2M) R' + V(r) R = 0 *)
(* Delta = r^2 - 2Mr + a^2 *)
(* K = (r^2 + a^2) omega - a m *)
(* V = (K^2 - 2is(r-M)K)/Delta + 4is omega r + lambda *)
(* lambda = Alm + a^2 omega^2 - 2am omega  [= Alm for a=0] *)

Delta[r_] := r^2 - 2 M r + a^2;
KK[r_] := (r^2 + a^2) omega - a m;
lambda = Alm + a^2 omega^2 - 2 a m omega;
V[r_] := (KK[r]^2 - 2 I s (r - M) KK[r])/Delta[r] + 4 I s omega r + lambda;

(* Ingoing boundary condition at horizon: *)
(* R ~ (r - r+)^{-s - i(r+ omega - am/2)/(r+ - r-)} *)
(* For Schwarzschild: R ~ (r - 2)^{-s - 2i omega} = (r-2)^{-2-2i omega} *)

sigmaPlus = (rp^2 + a^2) omega - a m;
kappa = Sqrt[M^2 - a^2];  (* 0 for Schwarzschild limit, use 1 for a=0 *)
If[a == 0,
  horizonExponent = -s - 2 I M omega,
  horizonExponent = -s - I sigmaPlus/(rp - rm)
];

Print["Horizon exponent: ", horizonExponent // N];

(* Set up NDSolve *)
(* Use tortoise coordinate near horizon for stability *)
(* Or: start at r = rp + epsilon with Frobenius initial data *)

epsilon = 10^-4;
rStart = rp + epsilon;
rEnd = 50;

(* Near horizon: R(r) ≈ (r - rp)^horizonExponent *)
(* R'(r) ≈ horizonExponent (r - rp)^(horizonExponent - 1) *)

R0 = (rStart - rp)^horizonExponent;
R0p = horizonExponent (rStart - rp)^(horizonExponent - 1);

Print["Initial conditions at r=", rStart, ":"];
Print["  R  = ", R0];
Print["  R' = ", R0p];

(* Solve using NDSolve *)
sol = NDSolve[{
  Delta[r] R''[r] + (s + 1) (2 r - 2 M) R'[r] + V[r] R[r] == 0,
  R[rStart] == R0,
  R'[rStart] == R0p
}, R, {r, rStart, rEnd}, 
  WorkingPrecision -> 30,
  MaxSteps -> 100000,
  AccuracyGoal -> 15,
  PrecisionGoal -> 15
];

If[Head[sol] === NDSolve || sol === $Failed,
  Print["NDSolve FAILED"];
  Exit[];
];

Rsol = R /. sol[[1]];

Print["\n=== Verification: ODE residual ==="];
Do[
  Module[{rr = SetPrecision[rv, 30], Rval, Rpval, Rppval, deltaV, VV, residual},
    Rval = Rsol[rr];
    Rpval = Rsol'[rr];
    Rppval = Rsol''[rr];
    deltaV = Delta[rr];
    VV = V[rr];
    
    residual = deltaV Rppval + (s + 1) (2 rr - 2 M) Rpval + VV Rval;
    
    Print["r=", rv, ": |R| = ", Abs[Rval], ", |residual| = ", Abs[residual], 
          ", |res|/|R| = ", Abs[residual]/Abs[Rval]];
  ],
{rv, {2.5, 3, 4, 5, 7, 10, 15, 20, 30, 50}}];

(* Now use higher-order Frobenius for better initial data *)
Print["\n=== Higher-order Frobenius initial data ==="];

(* Near r = rp: R(r) = (r-rp)^beta [1 + c1 (r-rp) + c2 (r-rp)^2 + ...] *)
(* Substitute into the ODE and match powers *)
(* For Schwarzschild: rp = 2, Delta = r(r-2) = (x+2)x where x = r-2 *)
(* Delta = x^2 + 2x *)
(* R = x^beta (1 + c1 x + c2 x^2 + ...) *)

Module[{nFrob = 6, x, beta = horizonExponent, cCoeffs, Rfrob, eqn, residual},
  Print["beta = ", beta // N];
  
  cCoeffs = Table[c[i], {i, 1, nFrob}];
  Rfrob[x_] := x^beta (1 + Sum[c[i] x^i, {i, 1, nFrob}]);
  
  (* ODE in x = r - 2: Delta = x(x+2), r = x+2 *)
  (* Delta R'' + (s+1)(2r-2) R' + V R = 0 *)
  (* x(x+2) R'' + (s+1)(2x+2) R' + V(x+2) R = 0 *)
  
  Module[{DeltaX, VX, KX, eqnX, series},
    DeltaX[x_] := x (x + 2);
    KX[x_] := omega (x + 2)^2;
    VX[x_] := (KX[x]^2 - 2 I s (x + 1) KX[x])/DeltaX[x] + 4 I s omega (x + 2) + lambda;
    
    eqnX[x_] := DeltaX[x] D[Rfrob[x], {x, 2}] + (s + 1) (2 x + 2) D[Rfrob[x], x] + VX[x] Rfrob[x];
    
    (* Expand as series around x = 0 *)
    series = Normal[Series[x^(-beta) eqnX[x], {x, 0, nFrob}]];
    
    (* Collect coefficients of x^0, x^1, ..., x^nFrob *)
    (* x^0 gives the indicial equation (should be 0 for correct beta) *)
    Module[{indicialCheck = Coefficient[series, x, 0] // Simplify // N},
      Print["Indicial equation check (should be ~0): ", indicialCheck];
    ];
    
    (* Solve for c1, c2, ... from higher orders *)
    Module[{eqs, sol2},
      eqs = Table[Coefficient[series, x, k] == 0, {k, 1, nFrob}];
      sol2 = Solve[eqs, cCoeffs];
      
      If[Length[sol2] > 0,
        Module[{cvals = cCoeffs /. sol2[[1]]},
          Print["Frobenius coefficients:"];
          Do[Print["  c_", i, " = ", cvals[[i]] // N], {i, 1, Min[4, nFrob]}];
          
          (* Now use this to set initial conditions *)
          Module[{xStart = epsilon, R0new, R0pnew},
            R0new = xStart^beta (1 + Sum[(cCoeffs /. sol2[[1]])[[i]] xStart^i, {i, 1, nFrob}]);
            R0pnew = (beta xStart^(beta - 1) (1 + Sum[(cCoeffs /. sol2[[1]])[[i]] xStart^i, {i, 1, nFrob}]) + 
                      xStart^beta Sum[i (cCoeffs /. sol2[[1]])[[i]] xStart^(i - 1), {i, 1, nFrob}]);
            
            Print["\nImproved initial conditions at r=", rStart, ":"];
            Print["  R  = ", R0new // N];
            Print["  R' = ", R0pnew // N];
            
            (* Re-solve with improved ICs *)
            Module[{sol3, Rsol3},
              sol3 = NDSolve[{
                Delta[r] R3''[r] + (s + 1) (2 r - 2 M) R3'[r] + V[r] R3[r] == 0,
                R3[rStart] == SetPrecision[R0new, 30],
                R3'[rStart] == SetPrecision[R0pnew, 30]
              }, R3, {r, rStart, rEnd}, 
                WorkingPrecision -> 30,
                MaxSteps -> 100000,
                AccuracyGoal -> 15,
                PrecisionGoal -> 15
              ];
              
              If[Head[sol3] =!= NDSolve && sol3 =!= $Failed,
                Rsol3 = R3 /. sol3[[1]];
                
                Print["\n=== ODE residual with improved Frobenius ICs ==="];
                Do[
                  Module[{rr = SetPrecision[rv, 30], Rval, Rpval, Rppval, deltaV, VV, residual},
                    Rval = Rsol3[rr];
                    Rpval = Rsol3'[rr];
                    Rppval = Rsol3''[rr];
                    deltaV = Delta[rr];
                    VV = V[rr];
                    
                    residual = deltaV Rppval + (s + 1) (2 rr - 2 M) Rpval + VV Rval;
                    
                    Print["r=", rv, ": |R| = ", Abs[Rval], ", |residual| = ", Abs[residual], 
                          ", |res|/|R| = ", Abs[residual]/Abs[Rval]];
                  ],
                {rv, {2.5, 3, 4, 5, 7, 10, 15, 20}}];
                
                (* Also test derivatives consistency *)
                Print["\n=== Derivative consistency ==="];
                Do[
                  Module[{rr = SetPrecision[rv, 30], R1, R1p, R2fromODE, diff},
                    R1 = Rsol3[rr];
                    R1p = Rsol3'[rr];
                    R2fromODE = -(((s + 1) (2 rr - 2 M) R1p + V[rr] R1)/Delta[rr]);
                    
                    Print["r=", rv, ": R''(NDSolve) = ", Rsol3''[rr], 
                          ", R''(ODE) = ", R2fromODE,
                          ", |diff|/|R''| = ", Abs[Rsol3''[rr] - R2fromODE]/Abs[Rsol3''[rr]]];
                  ],
                {rv, {3, 5, 10}}];
              ,
                Print["NDSolve with improved ICs FAILED"];
              ];
            ];
          ];
        ];
      ,
        Print["Could not solve Frobenius coefficients"];
      ];
    ];
  ];
];
