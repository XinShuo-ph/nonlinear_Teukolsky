(* Prototype: Kerr QNM frequency evaluation using BHPT QuasiNormalModes package *)
(* Plan 2, M1, T1.1 *)

Print["=== Kerr QNM Prototype ===\n"];

(* Load BHPT QuasiNormalModes package *)
bhptQNMPath = FileNameJoin[{DirectoryName[$InputFileName], "..", "refs", "QuasiNormalModes", "QuasiNormalModes.m"}];
Print["Loading BHPT QNM package from: ", bhptQNMPath];
Print["Exists: ", FileExistsQ[bhptQNMPath]];

Block[{$ContextPath = {"System`"}},
  Quiet[Get[bhptQNMPath], {General::shdw}]
];

(* Load our packages for cross-validation *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "KerrGeometry.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "NewmanPenrose.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "packages", "TeukolskyEquation.wl"}]];

Print["\n--- Section 1: s=-2, l=2, m=2 QNMs across spin values ---\n"];

spinValues = {0, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.99};

Print["| a | Re[omega] | Im[omega] | Time (s) |"];
Print["|---|-----------|-----------|----------|"];

kerrQNMData = {};
Do[
  t0 = AbsoluteTime[];
  omega = QuasiNormalModes`QuasiNormalMode[-2, 2, 2, 0, a];
  dt = AbsoluteTime[] - t0;
  AppendTo[kerrQNMData, <|"a" -> a, "omega" -> omega, "time" -> dt|>];
  Print["| ", a, " | ", Re[omega], " | ", Im[omega], " | ", NumberForm[dt, 3], " |"],
  {a, spinValues}
];

Print["\n--- Section 2: Cross-validation at a=0 with our LeaverQNM ---\n"];

ourQNM = LeaverQNM[-2, 2, 2, 0, 0];
bhptQNM = kerrQNMData[[1]]["omega"];
Print["Our LeaverQNM:  ", ourQNM["omega"]];
Print["BHPT QNM:       ", bhptQNM];
Print["|difference|:   ", Abs[ourQNM["omega"] - bhptQNM]];

Print["\n--- Section 3: s=+2 (Hertz potential spin) QNMs ---\n"];

Print["Isospectrality test: s=-2 and s=+2 should give same omega"];
Print["| a | omega(s=-2) | omega(s=+2) | |diff| |"];
Print["|---|-------------|-------------|--------|"];

Do[
  omegaM2 = QuasiNormalModes`QuasiNormalMode[-2, 2, 2, 0, a];
  omegaP2 = QuasiNormalModes`QuasiNormalMode[2, 2, 2, 0, a];
  Print["| ", a, " | ", omegaM2, " | ", omegaP2, " | ", Abs[omegaM2 - omegaP2], " |"],
  {a, {0, 0.5, 0.9}}
];

Print["\n--- Section 4: l=3, m=2 QNMs (secondary test) ---\n"];

Do[
  omega = QuasiNormalModes`QuasiNormalMode[-2, 3, 2, 0, a];
  Print["a=", a, ": omega(l=3,m=2) = ", omega],
  {a, {0, 0.5, 0.9}}
];

Print["\n--- Section 5: l=2, m=2 overtone n=1 ---\n"];

Do[
  omega = QuasiNormalModes`QuasiNormalMode[-2, 2, 2, 1, a];
  Print["a=", a, ": omega(l=2,m=2,n=1) = ", omega],
  {a, {0, 0.5}}
];

Print["\n--- Section 6: Timing benchmark ---\n"];

t0 = AbsoluteTime[];
Do[QuasiNormalModes`QuasiNormalMode[-2, 2, 2, 0, 0.7], {10}];
dt = (AbsoluteTime[] - t0)/10;
Print["Average time per QNM call (a=0.7): ", NumberForm[dt, 3], " seconds"];

Print["\n=== Kerr QNM Prototype Complete ==="];
