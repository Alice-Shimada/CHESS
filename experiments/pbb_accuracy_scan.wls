(* Table 8: generate the common numerical reference, then scan grid degrees.
   Wolfram only, data/3L5P/PBB and config/pbb.json.
   wolframscript -file experiments/pbb_accuracy_scan.wls
   out/F120.wxf, scan-*.wxf and scan.json. The reference must pass the
   archived fingerprint and the scan discrepancies must pass audit_revision.py. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
Get[FileNameJoin[{here, "pbb.wl"}]];
prepareChess[];
boundary = SetPrecision[rawBoundary, chess["precision"]];
degree = pbb["reference_m"];
reference = checkedFinal[chessSolve[degree], degree, boundary, 10^-65];
checkReference[reference];
saveMatrix["F120", reference];
Print["F120 fingerprint ", referenceHash[reference]];

(* The archived scan used successive calls, separately from the matched
   first call. The reference solve is excluded from all reported times. *)
CHESSClearCaches[];
CHESSAtildeLinearData[];
rows = Table[
  elapsed = First[AbsoluteTiming[sol = chessSolve[m]]];
  final = checkedFinal[sol, m, boundary, 10^-65];
  saveMatrix["scan-" <> ToString[m], final];
  Join[<|"m" -> m, "reference_hash" -> referenceHash[reference],
    "file_sha256" -> sha[output["scan-" <> ToString[m] <> ".wxf"]]|>, measurement[final, elapsed]],
  {m, pbb["scan"]}];
save["scan", rows];
If[kernels > 1, CloseKernels[]];
