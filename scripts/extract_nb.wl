nb = Import["refs/2nd-order-teuk-derivations/formalism.nb", "Notebook"];
cells = Cases[nb, Cell[content_, "Input", ___] :> content, Infinity];
Print["Number of Input cells: ", Length[cells]];
Print["---"];
Do[
  str = If[StringQ[cells[[i]]], cells[[i]],
    If[Head[cells[[i]]] === BoxData, 
      ToString[ToExpression[cells[[i]], StandardForm, HoldForm], InputForm],
      ToString[cells[[i]], InputForm]
    ]
  ];
  If[StringLength[str] < 2000,
    Print["=== Cell ", i, " ==="];
    Print[str];
    Print[""]
  ,
    Print["=== Cell ", i, " (", StringLength[str], " chars, truncated) ==="];
    Print[StringTake[str, 500]];
    Print["..."];
    Print[""]
  ];
, {i, Min[Length[cells], 80]}];
