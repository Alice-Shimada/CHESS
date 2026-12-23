(* Shared Table 9 / Appendix D input. Get after common.wl. Requires Wolfram
   and the NPTriangleB evaluator and AMFlow data. The two drivers write their
   own summaries. Check the basis size and order window at both endpoints. *)
loadChess[];
triangleDir = FileNameJoin[{root, "data", "NPTriangleB"}];
Get[FileNameJoin[{triangleDir, "family_b_matrix.wl"}]];
coefficients[file_] := Module[{data, a},
  data = Get[FileNameJoin[{triangleDir, "reference", file}]];
  a = "Coefficients" /. data;
  require[("Status" /. data) === "ok" && Dimensions[a] === {18, 5} && finite[a], file];
  a
];
boundary = coefficients["boundary_y0p01.wl"];
reference = coefficients["reference_y0p05.wl"];
degrees = {96, 144};
triangle[m_, bc_, kernels_] := SpectralPropagate[NPTriangleBMatrix, bc, {1/100, 1/20},
  "Nodes" -> m, "Precision" -> 260, "WorkingPrecisionA" -> 360,
  "RegularizedEndpoints" -> {}, "ParallelKernels" -> kernels,
  "ParallelEvaluation" -> (kernels > 1), "ConformalMap" -> False];
