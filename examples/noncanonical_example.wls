(* B0, B1 and B3 are nonzero; the exact solution is given below. *)
ClearAll["Global`*"];
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[DirectoryName[$InputFileName]], "ChessNonCanonical.wl"}]];
identity = SparseArray[IdentityMatrix[2]];
zero = SparseArray[{}, {2, 2}];
b0 = SparseArray[{{1, 2} -> 1}, {2, 2}];
matrices[v_, p_] := N[{b0, identity/(v + 1/4), zero, 2 identity}, p];
boundary = {{1, 0, 0, 0, 0}, {1, 0, 0, 0, 0}};
result = SpectralPropagatePolynomialEpsilon[matrices, boundary, {0, 1},
  "Nodes" -> 48, "Precision" -> 80, "WorkingPrecisionA" -> 100,
  "ConformalMap" -> Automatic, "SingularityExpressions" -> {1/(t + 1/4)},
  "ParallelKernels" -> 1];
(* Commuting matrices give J(1)={2,1} Exp[epsilon Log[5]+2 epsilon^3]. *)
reference = Outer[Times, {2, 1},
  Table[SeriesCoefficient[Exp[eps Log[5] + 2 eps^3], {eps, 0, j}], {j, 0, 4}]];
error = If[result === $Failed, Infinity,
  Max[Abs[Flatten[CHESSFinalState[result] - reference]]]];
Print["maximum absolute error = ", N[error, 8]];
Print["mapping {r,candidates,rhoBefore,rhoAfter} = ", N[CHESSMapInfo[result], 8]];
Quit[If[TrueQ[error < 10^-20], 0, 1]];
