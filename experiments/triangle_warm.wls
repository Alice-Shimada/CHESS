(* Table 9. Wolfram and data/NPTriangleB, no external AMFlow installation.
   CHESS_KERNELS=24 wolframscript -file experiments/triangle_warm.wls
   out/triangle.json: check both AMFlow discrepancies and the five-run
   medians with audit_revision.py. Omit CHESS_KERNELS for a serial check. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
Get[FileNameJoin[{here, "triangle.wl"}]];
kernels = kernelCount[];
(* The paper used 24 subkernels. Exclude their startup and evaluator
   distribution. A serial run has neither cost and reports zero subkernels. *)
If[kernels > 1,
  LaunchKernels[kernels];
  require[Length[Kernels[]] == kernels, "insufficient licensed subkernels"];
  DistributeDefinitions[NPTriangleBPeriodData, NPTriangleBMatrix]];
rows = Table[
  solve[] := triangle[m, boundary, kernels];
  stats = warmRuns[solve, m, boundary, reference];
  Join[stats, <|"requested" -> kernels, "subkernels_after_call" -> Length[Kernels[]],
    "range" -> MinMax[stats["seconds"]]|>],
  {m, degrees}];
save["triangle", rows];
If[kernels > 1, CloseKernels[]];
