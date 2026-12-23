(* Table 7. Wolfram only, config/controlled.json.
   wolframscript -file experiments/scaling.wls
   out/scaling.json: seven settings with five warm times each. Compare
   medians and exact endpoint discrepancies with audit_revision.py. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
loadChess[];
settings = config["controlled"]["scaling"];
scaling[{m_, n_, k_}] := Module[{lambda, diagonal, matrix, boundary, exact, solve},
  lambda = 1 + Range[n]/n;
  diagonal = SparseArray[Band[{1, 1}] -> lambda, {n, n}];
  matrix[x_, "Precision" -> p_] := N[diagonal/(2 - x), p];
  boundary = N[ConstantArray[PadRight[{1}, k], n], settings["matrix_precision"]];
  (* The integral of 1/(2-t) on [0,1] is log 2. No endpoint row needs
     regularization, so only the ordinary sequential solve is timed. *)
  exact = N[Table[(v Log[2])^r/r!, {v, lambda}, {r, 0, k - 1}], 130];
  solve[] := SpectralPropagate[matrix, boundary, {0, 1},
    "Nodes" -> m, "Precision" -> settings["precision"],
    "WorkingPrecisionA" -> settings["matrix_precision"],
    "ParallelEvaluation" -> False, "ParallelKernels" -> 1,
    "RegularizedEndpoints" -> {}, "ConformalMap" -> False];
  Join[<|"N" -> n, "K" -> k|>, warmRuns[solve, m, boundary, exact]]
];
save["scaling", scaling /@ settings["cases"]];
