(* Exact symbolic derivation of Leaver three-term recurrence from the
   Teukolsky equation using Mathematica's symbolic engine *)

ClearAll["Global`*"];
M = 1; s = 2;

(* Standard form Teukolsky equation for Schwarzschild:
   Delta^{-s} d/dr[Delta^{s+1} R'(r)] + V(r) R(r) = 0
   Delta = r(r-2M), K = omega r^2 *)

(* Transform to z = (r-2M)/r, i.e. r = 2M/(1-z) *)
(* R(r) = e^{sigma/(1-z)} z^alpha Sum[a_n z^n] *)
(* sigma is chosen to remove the irregular singularity at z=1 *)

(* Step 1: Derive the equation in z-coordinates *)
Print["=== Step 1: Transform Teukolsky equation to z-coordinates ==="];
Module[{r, z, omega, lambda, delta, K, V, Rexpr, eqR, eqZ, pp, qq},
  
  (* Teukolsky radial equation in r *)
  delta[r_] := r (r - 2 M);
  K[r_] := omega r^2;
  V[r_] := (K[r]^2 - 2 I s (r - M) K[r])/delta[r] + 4 I s omega r + lambda;
  
  (* The equation: delta R'' + (s+1) delta' R' + V delta R = 0 *)
  (* i.e., R'' + (s+1)(2r-2M)/(r(r-2M)) R' + V/(r(r-2M)) R = 0 *)
  
  pp[r_] := 2 (s + 1) (r - M)/delta[r];
  qq[r_] := V[r]/delta[r];
  
  (* Substitute r = 2M/(1-z), dr = 2M/(1-z)^2 dz *)
  (* d/dr = (1-z)^2/(2M) d/dz *)
  (* d^2/dr^2 = (1-z)^4/(4M^2) d^2/dz^2 - (1-z)^3/(2M^2) d/dz *)
  
  (* The equation becomes: *)
  (* [(1-z)^4/(4M^2)] y'' + [-(1-z)^3/(2M^2) + pp(r(z)) (1-z)^2/(2M)] y' + qq(r(z)) y = 0 *)
  
  Module[{rOfZ, ppZ, qqZ, coefYpp, coefYp, coefY, eqSimp},
    rOfZ = 2 M/(1 - z);
    
    ppZ = pp[rOfZ] // Simplify;
    qqZ = qq[rOfZ] // Simplify;
    
    coefYpp = (1 - z)^4/(4 M^2);
    coefYp = -(1 - z)^3/(2 M^2) + ppZ (1 - z)^2/(2 M);
    coefY = qqZ;
    
    Print["Equation in z: coefYpp y'' + coefYp y' + coefY y = 0"];
    Print["coefYpp = ", coefYpp // Simplify];
    Print["coefYp  = ", coefYp // Simplify];
    Print["coefY   = ", coefY // Simplify];
    
    (* Multiply through by 4M^2/(1-z)^4 to normalize y'' coefficient to 1 *)
    Module[{P, Q},
      P = (coefYp / coefYpp) // Simplify;
      Q = (coefY / coefYpp) // Simplify;
      Print["\nNormalized: y'' + P y' + Q y = 0"];
      Print["P = ", P // Simplify];
      Print["Q = ", Q // Simplify];
    ];
    
    (* Step 2: Substitute y = e^{sigma/(1-z)} f(z) *)
    Print["\n=== Step 2: Remove irregular singularity ==="];
    Print["Substitute y = e^{sigma/(1-z)} f(z)"];
    
    Module[{sigma, fEq, PZ, QZ, Pf, Qf, PfSimp, QfSimp},
      sigma = 2 I M omega;  (* Standard choice *)
      Print["sigma = 2iMomega = ", sigma /. {M -> 1}];
      
      (* After substitution y = e^{sigma/(1-z)} f: *)
      (* f'' + [P + 2sigma/(1-z)^2] f' + [Q + P sigma/(1-z)^2 + sigma^2/(1-z)^4 + 2sigma/(1-z)^3] f = 0 *)
      PZ = coefYp/coefYpp // Simplify;
      QZ = coefY/coefYpp // Simplify;
      
      Pf = PZ + 2 sigma/(1 - z)^2;
      Qf = QZ + PZ sigma/(1 - z)^2 + sigma^2/(1 - z)^4 + 2 sigma/(1 - z)^3;
      
      PfSimp = Pf // Simplify;
      QfSimp = Qf // Simplify;
      
      Print["f'' + Pf f' + Qf f = 0"];
      Print["Pf = ", PfSimp];
      Print["Qf = ", QfSimp];
      
      (* Step 3: Substitute f = z^alpha g(z) *)
      Print["\n=== Step 3: Frobenius substitution f = z^alpha g ==="];
      
      Module[{alpha, Pg, Qg, PgSimp, QgSimp},
        alpha = -s - 2 I M omega;  (* Ingoing exponent *)
        Print["alpha = -s - 2iMomega = ", alpha /. {M -> 1}];
        
        (* f = z^alpha g → f' = alpha z^{alpha-1} g + z^alpha g' *)
        (* f'' = alpha(alpha-1)z^{alpha-2} g + 2alpha z^{alpha-1} g' + z^alpha g'' *)
        (* Dividing by z^alpha: *)
        (* g'' + [2alpha/z + Pf] g' + [alpha(alpha-1)/z^2 + alpha Pf/z + Qf] g = 0 *)
        
        Pg = 2 alpha/z + PfSimp;
        Qg = alpha (alpha - 1)/z^2 + alpha PfSimp/z + QfSimp;
        
        PgSimp = Pg // Simplify;
        QgSimp = Qg // Simplify;
        
        Print["g'' + Pg g' + Qg g = 0"];
        Print["Pg = ", PgSimp];
        Print["Qg = ", QgSimp];
        
        (* For a three-term recurrence from g = Sum[a_n z^n], we need: *)
        (* Pg = (p0 + p1 z)/(z(1-z)) and Qg = (q0 + q1 z + q2 z^2)/(z^2(1-z)^2) *)
        (* or equivalently: z(1-z) Pg and z^2(1-z)^2 Qg should be polynomials *)
        
        Print["\n=== Step 4: Check three-term structure ==="];
        Module[{zPg, z2Qg},
          zPg = z (1 - z) PgSimp // Simplify;
          z2Qg = z^2 (1 - z)^2 QgSimp // Together // Simplify;
          
          Print["z(1-z) Pg = ", zPg];
          Print["z^2(1-z)^2 Qg = ", z2Qg];
          
          (* Expand as polynomial in z *)
          Print["\nz(1-z)Pg expanded: ", Collect[Expand[zPg], z]];
          Print["z^2(1-z)^2 Qg expanded: ", Collect[Expand[z2Qg], z]];
        ];
        
        (* Step 5: Extract three-term recurrence coefficients *)
        Print["\n=== Step 5: Extract recurrence coefficients ==="];
        (* The equation z(1-z) g'' + [z(1-z)Pg] g' + [z(1-z) × z^{-1}(1-z)^{-1} × z^2(1-z)^2 Qg] g = 0 *)
        (* Multiply the equation by z(1-z): *)
        (* z(1-z) g'' + A(z) g' + B(z)/[z(1-z)] g = 0 *)
        (* where A = z(1-z)Pg and B = z^2(1-z)^2 Qg *)
        
        (* For g = Σ a_n z^n: *)
        (* z(1-z) n(n-1) a_n z^{n-2} + A(z) n a_n z^{n-1} + B(z)/(z(1-z)) a_n z^n = 0 *)
        
        (* More precisely: write A(z) = A0 + A1 z + A2 z^2 + ... *)
        (* and B(z)/(z(1-z)) = B'(z) for appropriate B' *)
        
        (* The standard Frobenius method gives: *)
        (* For n-th term, collect coefficient of z^n in the equation z(1-z)g'' + A g' + C g = 0 *)
        (* where C = Qg × z(1-z) *)
        
        Module[{A, C, Aexp, Cexp, alphaRec, deltaRec, gammaRec},
          A = z (1 - z) PgSimp // Expand;
          C = z (1 - z) QgSimp // Together // Simplify // Expand;
          
          Print["A(z) = z(1-z)Pg = ", Collect[A, z]];
          Print["C(z) = z(1-z)Qg = ", Collect[C, z]];
          
          (* From z(1-z)g'' + Ag' + Cg = 0 with g = Σ a_n z^n: *)
          (* Coefficient of z^n: *)
          (* from z(1-z)g'': n(n-1)a_n - (n+1)n a_{n+1} [from z×n(n-1)z^{n-2} and -z×...] *)
          (* Actually: z(1-z) Σ n(n-1) a_n z^{n-2} = Σ n(n-1) a_n (z^{n-1} - z^n) *)
          (* = Σ [(n+1)n a_{n+1} z^n - n(n-1) a_n z^n] *)
          
          (* Let A = a0 + a1 z + a2 z^2 *)
          (* A g' = (a0+a1 z+a2 z^2) Σ n a_n z^{n-1} *)
          (* = Σ [a0(n+1)a_{n+1} + a1 n a_n + a2(n-1)a_{n-1}] z^n *)
          
          (* Let C = c_{-1}/z + c0 + c1 z + c2 z^2 ... hmm this doesn't work if C has 1/z *)
          
          (* Actually, Cg = C Σ a_n z^n. For the coefficient of z^n in Cg: *)
          (* If C = Σ c_k z^k, then coeff of z^n = Σ c_k a_{n-k} *)
          
          (* Let me just compute A and C explicitly and extract *)
          Aexp = CoefficientList[A, z];
          Print["\nA coefficients: ", Aexp];
          
          (* For C, it might have negative powers of z *)
          Module[{Cnum},
            Cnum = Numerator[Together[C]];
            Print["C numerator: ", Collect[Cnum, z]];
            Print["C denominator: ", Denominator[Together[C]]];
          ];
          
          (* Alternative: use SeriesCoefficient *)
          Print["\nC as Laurent series around z=0:"];
          Module[{Cseries = Series[C, {z, 0, 3}]},
            Print[Cseries];
          ];
          
          Print["\nA as polynomial:"];
          Module[{Aseries = Series[A, {z, 0, 3}]},
            Print[Aseries];
          ];
        ];
      ];
    ];
  ];
];
