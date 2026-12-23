(* Table 8. After pbb_accuracy_scan.wls, run in separate fresh processes:
     wolframscript -file experiments/pbb_matched.wls CHESS 3
     wolframscript -file experiments/pbb_matched.wls DiffExp 0
   The second also needs pbb_matrix.wls and DIFFEXP_FILE pointing at 1.1.
   Inputs: config/pbb.json, PBB data, out/F120.wxf. Writes out/METHOD.json
   and full METHOD-*.wxf states. Every call must reach the 45-digit target. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
Get[FileNameJoin[{here, "pbb.wl"}]];
args = Rest[$ScriptCommandLine];
require[Length[args] == 2 && MemberQ[{"CHESS", "DiffExp"}, First[args]],
  "expected METHOD (CHESS or DiffExp) and number of warm repetitions"];
{method, repeats} = {First[args], parseCount[Last[args]]};
reference = Import[output["F120.wxf"], "WXF"];
checkReference[reference];

(* Load before Wolfram parses the configuration below, so public DiffExp
   names resolve in their package context. Never load CHESS in its process. *)
If[method === "DiffExp",
  diff = pbb["DiffExp"];
  packageFile = Environment["DIFFEXP_FILE"];
  require[StringQ[packageFile] && FileExistsQ[packageFile], "set DIFFEXP_FILE to DiffExp.m"];
  require[sha[packageFile] === diff["sha256"], "expected the pinned DiffExp 1.1 file"];
  require[FileExistsQ[output["PBB/d_1.m"]], "run pbb_matrix.wls first"];
  Get[packageFile],
  prepareChess[]
];

If[method === "CHESS",
  (* This is N, as in the matched run, while the archived scan used
     SetPrecision. Input conversion and slot caching precede the timer. *)
  boundary = N[rawBoundary, chess["precision"]];
  run[] := (sol = chessSolve[chess["m"]]; If[ListQ[sol], CHESSFinalState[sol], $Failed]),
  vars = {s12, s23, s34, s45, s15};
  base = "BasePoint" /. manifest;
  target = "TargetPoint" /. manifest;
  startPoint = AssociationThread[vars -> base];
  line = AssociationThread[vars -> (base + x (target - base))];
  boundary = SetPrecision[rawBoundary, diff["precision"]];
  LoadConfiguration[{
    MatrixDirectory -> output["PBB"], Variables -> vars, LineParameter -> x,
    EpsilonOrder -> 6, WorkingPrecision -> diff["precision"],
    ChopPrecision -> diff["chop_precision"], "LinearSolveChopPrecision" -> diff["chop_precision"],
    ExpansionOrder -> diff["expansion_order"], AccuracyGoal -> diff["accuracy_goal"],
    DivisionOrder -> diff["division_order"], RadiusOfConvergence -> diff["radius"],
    SegmentationStrategy -> diff["segmentation"], IntegrationStrategy -> "Default",
    UsePade -> diff["pade"], "Parallel" -> If[kernels == 1, False, kernels],
    Verbosity -> 0, LogFile -> output["diffexp.log"]}];
  (* PrepareBoundaryConditions runs inside the timed call. This asymmetry
     favors CHESS. The first-call ratio cannot isolate transport costs. *)
  run[] := Module[{bc, result},
    bc = PrepareBoundaryConditions[boundary, startPoint];
    result = TransportTo[bc, line, 1, False];
    If[ListQ[result] && Length[result] >= 2, result[[2]], $Failed]]
];

(* The first call counts separately, even with zero warm repetitions.
   Include any subkernel setup inside run[]. Validation and I/O are untimed. *)
rows = TimeConstrained[Table[
  Clear[sol, final];
  Share[];
  phase = If[i == 0, "first", "warm" <> ToString[i]];
  Print["PHASE_START|", phase];
  elapsed = First[AbsoluteTiming[final = run[]]];
  Print["PHASE_END|", phase];
  If[method === "CHESS", checkedFinal[sol, chess["m"], boundary, 10^-60]];
  stats = measurement[final, elapsed];
  Print[phase, " digits ", stats["digits"], " seconds ", elapsed];
  require[stats["error"] < 10^-pbb["target_digits"], "discrepancy above target"];
  saveMatrix[method <> "-" <> phase, final];
  Join[<|"phase" -> phase, "reference_hash" -> referenceHash[reference],
    "file_sha256" -> sha[output[method <> "-" <> phase <> ".wxf"]]|>, stats],
  {i, 0, repeats}], 260, $Aborted];
If[rows === $Aborted, Print["Time limit. Incomplete series excluded."]; Quit[3]];
save[method, rows];
If[repeats > 0, Print["Warm median (s) ", Median[Lookup[Rest[rows], "seconds"]]]];
If[kernels > 1, CloseKernels[]];
