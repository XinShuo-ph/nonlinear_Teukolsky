(* Self-contained comparison: A-path vs Appendix D *)
(* No package loading - direct NDSolve *)

Print["=== Standalone Direct Comparison ==="];

M = 1;
s = 2;
omega = 0.37367168441804166 - 0.08896231568893422 I;
lam = 0.0;
aVal = 0; mVal = 2;

rp = 2.0; (* Schwarzschild horizon *)
eps = 10^-4;
rStart = rp + eps;
rEnd = 60.0;

(* Ingoing horizon exponent *)
horizExp = -s - 2 I M omega;

R0init = (rStart - rp)^horizExp;
R0pinit = horizExp (rStart - rp)^(horizExp - 1);

deltaFn[r_] := r^2 - 2 r;
KFn[r_] := r^2 omega;
VFn[r_] := (KFn[r]^2 - 2 I s (r - M) KFn[r]) / deltaFn[r] + 4 I s omega r + lam;

Print["Solving ODE..."];
sol = NDSolve[{
    deltaFn[r] Rfunc''[r] + (s + 1) (2 r - 2) Rfunc'[r] + VFn[r] Rfunc[r] == 0,
    Rfunc[rStart] == R0init,
    Rfunc'[rStart] == R0pinit
  }, Rfunc, {r, rStart, rEnd},
  MaxSteps -> 200000, AccuracyGoal -> 12, PrecisionGoal -> 12
];

Rsol = Rfunc /. sol[[1]];
Print["ODE solved."];

rv = 5.0;
Delta = rv^2 - 2 rv;
R0 = Rsol[rv];
R0p = Rsol'[rv];

Print["R(5) = ", R0];
Print["R'(5) = ", R0p];

(* Compute D†₂ⁿR using coefficient propagation *)
(* D†₂ f = f' + P₂ f, with P₂ = iK/Δ + 4(r-1)/Δ *)
(* d_n = cR_n R + cRp_n R' *)
(* cR_0 = 1, cRp_0 = 0 *)
(* R'' = alpha R' + beta R *)
P2fn[r_] := I KFn[r] / deltaFn[r] + 4 (r - M) / deltaFn[r];
alphaFn[r_] := -(s + 1) (2 r - 2) / deltaFn[r];
betaFn[r_] := -VFn[r] / deltaFn[r];

(* Numerical coefficient propagation at r = rv *)
P2v = P2fn[rv];
alphav = alphaFn[rv];
betav = betaFn[rv];

(* Also need derivatives of P2, alpha for higher orders *)
(* Use numerical differentiation with Rsol *)
(* d_n = cR_n R + cRp_n R' where cR, cRp are evaluated at rv *)

(* Direct approach: compute d_n values from the InterpolatingFunction *)
d = Table[0., {7}];
d[[1]] = Rsol[rv];  (* d0 = R *)
d[[2]] = Rsol'[rv] + P2fn[rv] Rsol[rv];  (* d1 = R' + P2 R *)

(* For higher orders, use: d_{n+1} = d_n' + P2 d_n *)
(* But d_n' requires knowing the derivative of d_n as a function of r *)
(* Since d_n = cR_n(r) R(r) + cRp_n(r) R'(r), we need cR_n'(r) and cRp_n'(r) *)

(* Better: propagate cR and cRp numerically *)
(* cR[n+1] = D[cR[n], r] + cRp[n] beta + P2 cR[n] *)
(* cRp[n+1] = cR[n] + D[cRp[n], r] + cRp[n] alpha + P2 cRp[n] *)
(* Need symbolic derivatives of cR, cRp w.r.t r *)

(* Alternative: define d_n(r) as functions and use NDSolve for the coupled system *)
(* d_0 = R, d_1 = R' + P2 R *)
(* d_{n+1} = (d_n)' + P2(r) d_n *)
(* This means d_{n+1}(r) = d/dr[d_n(r)] + P2(r) d_n(r) *)

Print["\nComputing D-dagger chain via NDSolve..."];

(* Solve the coupled system: d_n''s depend on d_n, d_{n-1} etc. *)
(* Actually, each d_n is just D†₂ applied to d_{n-1} *)
(* d_0 = R satisfies: Δ R'' + 3Δ'R' + V R = 0 *)
(* d_1 = R' + P₂R *)
(* d_2 = d_1' + P₂ d_1 *)
(* etc. *)

(* We can solve for all d_n simultaneously as a coupled ODE system *)
nMax = 6;
vars = Table[Symbol["dd" <> ToString[k]], {k, 0, nMax}];
eqs = {};

(* Initial equations: dd0 = R *)
AppendTo[eqs, deltaFn[r] dd0''[r] + (s+1)(2r-2) dd0'[r] + VFn[r] dd0[r] == 0];

(* dd1 = D†₂ dd0 = dd0' + P2 dd0 *)
(* dd1' = dd0'' + P2' dd0 + P2 dd0' *)
(* So dd1 satisfies a coupled equation with dd0 *)
(* Actually, it's simpler to define dd1[r] = dd0'[r] + P2fn[r] dd0[r] *)
(* and solve for dd1 by differentiating: dd1'[r] = dd0''[r] + P2fn'[r] dd0[r] + P2fn[r] dd0'[r] *)

(* Since we need dd_n as separate functions, let's use the fact that *)
(* dd_{n+1}[r] = dd_n'[r] + P2fn[r] dd_n[r] *)
(* This is NOT an ODE for dd_{n+1}, it's a definition *)
(* We only need the ODE for dd_0, and then compute dd_n values at r=rv *)

(* Method: solve R via NDSolve, then compute d_n at rv using *)
(* the InterpolatingFunction's derivatives *)

(* R'(rv), R''(rv) via the ODE: R'' = alpha R' + beta R *)
Print["Computing derivatives..."];
dRvals = Table[0., {nMax + 1}];
dRvals[[1]] = Rsol[rv];       (* R *)
dRvals[[2]] = Rsol'[rv];      (* R' *)
dRvals[[3]] = alphaFn[rv] Rsol'[rv] + betaFn[rv] Rsol[rv]; (* R'' *)

(* Higher ordinary derivatives: R^(n) can be computed from R'' = alpha R' + beta R *)
(* R''' = alpha' R' + alpha R'' + beta' R + beta R' = (alpha' + beta) R' + alpha R'' + beta' R *)
(* But this requires alpha'(rv), beta'(rv) etc. - let's use numerical diff *)

(* Simpler approach: use the InterpolatingFunction for all needed derivatives *)
Do[
  dRvals[[k+1]] = D[Rsol[r], {r, k}] /. r -> rv;
, {k, 3, 2*nMax}];

Print["Ordinary derivatives computed."];

(* Now compute d_n using the chain rule *)
(* D†₂ = d/dr + P₂(r) *)
(* d_0 = R *)
(* d_1 = R' + P₂ R *)
(* d_2 = d_1' + P₂ d_1 = R'' + P₂'R + P₂R' + P₂(R' + P₂R) = R'' + P₂'R + 2P₂R' + P₂²R *)
(* This gets complicated - easier to just compute numerically *)

(* Let's compute P₂ and its derivatives numerically *)
P2derivs = Table[0., {nMax + 1}];
P2derivs[[1]] = P2fn[rv]; (* P₂(rv) *)
Do[
  P2derivs[[k+1]] = D[P2fn[r], {r, k}] /. r -> rv;
, {k, 1, nMax}];

Print["P2 derivatives computed."];

(* Compute d_n values using the formula d_{n+1} = (d/dr + P₂) d_n *)
(* To compute (d/dr)(d_n) at rv, we need d_n as a function of r *)
(* But d_n depends on R(r) and its derivatives through a complicated formula *)

(* EASIEST APPROACH: just evaluate d_n numerically using finite differences *)
(* Or: use the InterpolatingFunction Rsol to compute d_n at nearby points *)

h = 10^-6;
dchain = Table[0., {nMax + 1}];
dchain[[1]] = Rsol[rv]; (* d_0 *)

(* d_1(r) = R'(r) + P₂(r) R(r) *)
d1fn[r_?NumericQ] := Rsol'[r] + P2fn[r] Rsol[r];
dchain[[2]] = d1fn[rv];

(* d_2(r) = d_1'(r) + P₂(r) d_1(r), compute d_1' via finite diff *)
d1prime = (d1fn[rv + h] - d1fn[rv - h]) / (2 h);
dchain[[3]] = d1prime + P2fn[rv] d1fn[rv];

(* For higher d_n, cascade: *)
(* Define d_n as a function of r for numerical differentiation *)
d2fn[r_?NumericQ] := Module[{d1p},
  d1p = (d1fn[r + h] - d1fn[r - h]) / (2 h);
  d1p + P2fn[r] d1fn[r]
];
dchain[[4]] = (d2fn[rv + h] - d2fn[rv - h]) / (2 h) + P2fn[rv] d2fn[rv];

d3fn[r_?NumericQ] := Module[{d2p},
  d2p = (d2fn[r + h] - d2fn[r - h]) / (2 h);
  d2p + P2fn[r] d2fn[r]
];
dchain[[5]] = (d3fn[rv + h] - d3fn[rv - h]) / (2 h) + P2fn[rv] d3fn[rv];

d4fn[r_?NumericQ] := Module[{d3p},
  d3p = (d3fn[r + h] - d3fn[r - h]) / (2 h);
  d3p + P2fn[r] d3fn[r]
];
dchain[[6]] = (d4fn[rv + h] - d4fn[rv - h]) / (2 h) + P2fn[rv] d4fn[rv];

d5fn[r_?NumericQ] := Module[{d4p},
  d4p = (d4fn[r + h] - d4fn[r - h]) / (2 h);
  d4p + P2fn[r] d4fn[r]
];
dchain[[7]] = (d5fn[rv + h] - d5fn[rv - h]) / (2 h) + P2fn[rv] d5fn[rv];

Print["\nD-dagger chain (finite diff):"];
Do[Print["  d", n, " = ", dchain[[n+1]]], {n, 0, 6}];

(* Compute A₁ and A₂ *)
g = rv; gb = rv; r = rv;
{dd0, dd1, dd2, dd3, dd4, dd5} = dchain[[1;;6]];
dd6 = dchain[[7]];

a1val = -45 dd0^2 g / (2 gb^7)
  + 3 (15 g - gb) dd0 dd1 / gb^6
  + 3 (gb - 15 g) dd1^2 / (2 gb^5)
  + (3 gb - 42 g) dd0 dd2 / (2 gb^5)
  + 6 dd0 g dd3 / gb^4
  + 3 (7 g - gb) dd1 dd2 / gb^4
  + 3 (2 gb - 13 g) dd2^2 / (8 gb^3)
  + (gb - 12 g) dd1 dd3 / (2 gb^3)
  - (7 g + 4 r) dd0 dd4 / (8 gb^3)
  + (11 g - gb) dd2 dd3 / (4 gb^2)
  + (4 g + r) dd1 dd4 / (4 gb^2)
  + r dd0 dd5 / (4 gb^2)
  - 3 g dd3^2 / (8 gb)
  - g dd2 dd4 / (2 gb)
  - g dd1 dd5 / (8 gb);

a2val = -3 dd0 dd1 / gb^5
  + 3 r dd0 dd2 / gb^5
  + 3 dd1^2 / gb^4
  + 3 r dd2^2 / (2 gb^3)
  - 3 (2 r + gb) dd1 dd2 / (2 gb^4)
  - 3 dd0 g dd3 / (2 gb^4)
  + (r + g) dd1 dd3 / gb^3
  + (3 g - gb) dd0 dd4 / (4 gb^3)
  - (2 r + 3 g) dd2 dd3 / (4 gb^2)
  + (gb - 6 g) dd1 dd4 / (8 gb^2)
  + (gb - 2 g) dd0 dd5 / (8 gb^2)
  + g dd3^2 / (4 gb)
  + 7 g dd2 dd4 / (16 gb)
  + g dd1 dd5 / (4 gb)
  + dd0 g dd6 / (16 gb);

Print["\nA1 = ", a1val];
Print["A2 = ", a2val];

(* Angular integrals *)
I1 = N[5/(3 Sqrt[7 Pi])];
I2 = N[5/(2 Sqrt[42 Pi])];
pref = N[5/(48 Sqrt[7 Pi])];

(* Q from A-path *)
Qa = -(Delta^6/16) * (4 I1 * a1val + 2 Sqrt[6.] I2 * a2val);

(* Q from Appendix D *)
Module[{w = omega, W1, W2, W3},
  W1 = -13*rv^10*w^6 - 34 I*rv^9*w^5 + rv^8*(35+269 I*w)*w^4 +
    rv^7*(131 I*w+99)*I*w^3 + rv^6*(865*w^2-949 I*w+44)*w^2 +
    rv^5*(1249*w^2+530 I*w-35)*I*w +
    rv^4*(-53*w^2-196 I*w+557)*I*w + rv^3*(2144*w^2-1540 I*w+120) +
    rv^2*(-1380*w^2+930 I*w-564) + rv*(816+408 I*w) - 168 I*w - 336;
  W2 = 32 I*rv^8*w^5 - 78*rv^7*w^4 - rv^6*(424 I*w+130)*I*w^3 +
    rv^5*(154+582 I*w)*w^2 + rv^4*(-968*w^2+1227 I*w+42)*I*w -
    rv^3*(2320 I*w+300)*I*w + rv^2*(-936*w^2+1291 I*w+48) -
    rv*(192+2352 I*w) + 1152 I*w + 192;
  W3 = 19*rv^8*w^4 + 50 I*rv^7*w^3 - rv^6*(86+143 I*w)*w^2 -
    rv^5*(339 I*w+91)*I*w + rv^4*(-339*w^2+538 I*w+42) -
    rv^3*(306+945 I*w) + rv^2*(810+447 I*w) - 912*rv + 360;
  
  QAppD = pref * (rv^2 * W1 * R0^2 + rv^2 * Delta * W2 * R0 * R0p + Delta^2 * W3 * R0p^2);
  
  Print["\n=== COMPARISON ==="];
  Print["Q_A    = ", Qa];
  Print["Q_AppD = ", QAppD];
  Print["Ratio Q_A/Q_AppD = ", Qa/QAppD];
  Print["|Ratio - 1| = ", Abs[Qa/QAppD - 1]];
];
