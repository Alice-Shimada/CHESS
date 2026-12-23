(* Shared Table 8 input and reference checks. Loaded by pbb_*.wls.
   Inputs: config/pbb.json and data/3L5P/PBB. The scan writes out/F120.wxf.
   Its fingerprint must agree with the archived 100-digit matrix. *)
pbb = config["pbb"];
pbbDir = FileNameJoin[{root, "data", "3L5P", "PBB"}];
readPBB[name_] := Get[FileNameJoin[{pbbDir, name}]];
manifest = readPBB["manifest.m"];
(* BCnum is coefficient-major. Both codes take one row per master. *)
rawBoundary = Transpose[readPBB["BCnum.m"]];
checkShape[a_] := require[Dimensions[a] === pbb["shape"] && finite[a], "expected a finite 316 by 7 matrix"];
checkShape[rawBoundary];
referenceHash[a_] := Hash[Round[10^55 a], "SHA256", "HexString"];
checkReference[a_] := (
  checkShape[a];
  require[referenceHash[a] === pbb["reference_hash"], "F120 fingerprint mismatch"]
);
kernels = kernelCount[];
chess = pbb["CHESS"];
prepareChess[] := (
  loadChess[];
  CHESSClearCaches[];
  Atilde = SparseArray[readPBB["Atilde.m"] /. Log[W[i_Integer]] :> logW[i]];
  dLettersLine = readPBB["dLettersLine.wl"];
  CHESSAtildeLinearData[];
);
chessSolve[m_] := SpectralPropagate[nAt, boundary, {0, 1}, "Nodes" -> m,
  "Precision" -> chess["precision"], "WorkingPrecisionA" -> chess["matrix_precision"],
  "RegularizedEndpoints" -> "Left", "ParallelKernels" -> kernels,
  "ParallelEvaluation" -> (kernels > 1), "ConformalMap" -> False];
measurement[final_, seconds_] := Module[{error},
  checkShape[final];
  error = maxAbs[final - reference];
  require[error > 0, "unexpected zero discrepancy"];
  <|"seconds" -> seconds, "error" -> N[error, MachinePrecision],
    "digits" -> N[-Log[10, error], MachinePrecision], "requested" -> kernels,
    "reference_file_sha256" -> sha[output["F120.wxf"]],
    "subkernels_after_call" -> Length[Kernels[]], "state_hash" -> Hash[final, "SHA256", "HexString"]|>
];
