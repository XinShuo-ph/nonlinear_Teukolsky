(* Verify at omega=0 where D†₂ simplifies *)
(* At omega=0: P₂ = 4(r-1)/Delta, beta = -lam/Delta = 0 for lam=0 *)

Print["=== omega=0 Verification ==="];

Delta[r_] := r^2 - 2 r;

(* At omega=0, lam=0: P2 = 4(r-1)/Delta, alpha = -6(r-1)/Delta, beta = 0 *)
P2[r_] := 4(r-1)/Delta[r];
alphaFn[r_] := -6 (r-1)/Delta[r];

(* Build cR, cRp for omega=0, beta=0 *)
cR[0] = 1; cRp[0] = 0;
cR[1] = P2[r]; cRp[1] = 1;

Do[
  cR[n] = Together[D[cR[n-1], r] + 0 + P2[r] cR[n-1]];
  cRp[n] = Together[cR[n-1] + D[cRp[n-1], r] + cRp[n-1] alphaFn[r] + P2[r] cRp[n-1]];
, {n, 2, 5}];

Print["cRp values (symbolic):"];
Do[Print["  cRp[", n, "] = ", cRp[n]], {n, 0, 5}];

(* Build A₁ R'² coefficient at omega=0 *)
Module[{a1RpRp, a2RpRp, gb = r, g = r},
  (* A₁ R'² terms: only from pairs where both have cRp *)
  a1RpRp = 
    3(gb-15 g)/(2 gb^5) * cRp[1]^2
    + 3(2 gb-13 g)/(8 gb^3) * cRp[2]^2
    + (gb-12 g)/(2 gb^3) * cRp[1]*cRp[3]
    + (11 g-gb)/(4 gb^2) * cRp[2]*cRp[3]
    + (4 g+r)/(4 gb^2) * cRp[1]*cRp[4]
    - 3 g/(8 gb) * cRp[3]^2
    - g/(2 gb) * cRp[2]*cRp[4]
    - g/(8 gb) * cRp[1]*cRp[5];
  
  a1RpRp = Together[a1RpRp];
  
  (* A₂ R'² terms *)
  a2RpRp =
    3/gb^4 * cRp[1]^2
    + 3 r/(2 gb^3) * cRp[2]^2
    - 3(2 r+gb)/(2 gb^4) * cRp[1]*cRp[2]
    + (r+g)/gb^3 * cRp[1]*cRp[3]
    - (2 r+3 g)/(4 gb^2) * cRp[2]*cRp[3]
    + (gb-6 g)/(8 gb^2) * cRp[1]*cRp[4]
    + g/(4 gb) * cRp[3]^2
    + 7 g/(16 gb) * cRp[2]*cRp[4]
    + g/(4 gb) * cRp[1]*cRp[5];
  
  a2RpRp = Together[a2RpRp];
  
  I1 = 5/(3 Sqrt[7 Pi]);
  I2 = 5/(2 Sqrt[42 Pi]);
  pref = 5/(48 Sqrt[7 Pi]);
  
  F3A = Together[-(Delta[r]^6/16) (4 I1 a1RpRp + 2 Sqrt[6] I2 a2RpRp)];
  
  (* Appendix D at omega=0 *)
  W3omega0 = 42 r^4 - 306 r^3 + 810 r^2 - 912 r + 360;
  F3D = pref * Delta[r]^2 * W3omega0;
  
  diff = Together[F3A - F3D];
  
  Print["\nF3A (omega=0) = ", F3A];
  Print["\nF3D (omega=0) = ", F3D];
  Print["\nF3A - F3D = ", diff];
  
  (* Check if diff = (5/(8 sqrt(7 Pi))) r^2 (r-2)^6 *)
  expected = 5/(8 Sqrt[7 Pi]) * r^2 * (r-2)^6;
  check = Together[diff - expected];
  Print["\n(F3A - F3D) - expected = ", check];
  
  (* Numerical check at r=5 *)
  Print["\nNumerical at r=5:"];
  Print["F3A(5) = ", F3A /. r -> 5];
  Print["F3D(5) = ", F3D /. r -> 5];
  Print["diff(5) = ", diff /. r -> 5];
  Print["expected(5) = ", expected /. r -> 5];
];
