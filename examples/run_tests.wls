ClearAll["Global`*"];
$HistoryLength = 0;

scriptFile = If[StringQ[$InputFileName] && $InputFileName =!= "",
  $InputFileName,
  First[$ScriptCommandLine]
];
scriptDir = DirectoryName[ExpandFileName[scriptFile]];
runExample = FileNameJoin[{scriptDir, "run_example.wls"}];

tests = {
  {"DP", 8, 1, 60, 80, 10^-8},
  {"PBB", 8, 1, 60, 80, Missing["NoIndependentReference"]},
  {"BPB", 8, 1, 60, 80, Missing["NoIndependentReference"]},
  {"BHB", 8, 1, 60, 80, Missing["NoIndependentReference"]},
  {"PBP", 8, 1, 60, 80, Missing["NoIndependentReference"]},
  {"NPTB", 48, 1, 100, 140, 10^-15}
};

ClearAll[extractError, formatValue, runOne];

extractError[text_] := Module[{hit},
  hit = StringCases[
    text,
    RegularExpression["maxReferenceError=([^\\s]+)"] -> "$1"
  ];
  If[hit === {} || First[hit] === "not_available",
    Missing["NotAvailable"],
    Quiet @ Check[
      ToExpression[StringReplace[First[hit], RegularExpression["[eE]"] -> "*^"]],
      Missing["ParseFailed"]
    ]
  ]
];

formatValue[x_] := If[NumberQ[x], ToString[FortranForm[N[x, 12]]], ToString[x]];

runOne[{case_, nodes_, kernels_, precision_, precisionA_, threshold_}] := Module[
  {cmd, proc, out, err, exit, referenceError, pass},
  cmd = {
    "wolframscript",
    "-file", runExample,
    case,
    ToString[nodes],
    ToString[kernels],
    ToString[precision],
    ToString[precisionA]
  };
  proc = RunProcess[cmd];
  out = proc["StandardOutput"];
  err = proc["StandardError"];
  exit = proc["ExitCode"];
  referenceError = extractError[out];
  pass = exit === 0 &&
    !StringContainsQ[out <> err, "CHESS_RELEASE_EXAMPLE_FAILED"] &&
    If[NumberQ[threshold],
      NumberQ[referenceError] && referenceError < threshold,
      True
    ];
  Print[
    "CHESS_RELEASE_TEST case=", case,
    " exitCode=", exit,
    " maxReferenceError=", formatValue[referenceError],
    " threshold=", formatValue[threshold],
    " status=", If[pass, "PASS", "FAIL"]
  ];
  If[!pass,
    Print["--- stdout ---"];
    Print[out];
    Print["--- stderr ---"];
    Print[err];
  ];
  pass
];

passes = runOne /@ tests;
extensionRun = RunProcess[{"wolframscript", "-file",
  FileNameJoin[{scriptDir, "noncanonical_example.wls"}]}];
extensionPass = extensionRun["ExitCode"] === 0;
Print["CHESS_RELEASE_TEST case=NonCanonical status=", If[extensionPass, "PASS", "FAIL"]];
If[!extensionPass, Print[extensionRun["StandardOutput"]]; Print[extensionRun["StandardError"]]];
passes = Append[passes, extensionPass];

(* A singular right node used to yield a normal-looking result with zero
   higher orders. Require the actual failure value, without Check replacing it. *)
Get[FileNameJoin[{scriptDir, "..", "ChessNonCanonical.wl"}]];
record[name_, ok_] := (
  Print["CHESS_RELEASE_TEST case=", name, " status=", If[TrueQ[ok], "PASS", "FAIL"]];
  AppendTo[passes, TrueQ[ok]]
);
poleSolve[g_, mode_] := Module[{boundary},
  CHESSClearCaches[];
  Atilde = SparseArray[{{2, 1} -> logW[1], {2, 2} -> logW[2]}, {2, 2}];
  dLettersLine = Together /@ {D[g, t], D[g, t]/g};
  boundary = {PadRight[{1}, 7], Prepend[ConstantArray[g /. t -> 0, 6], 0]};
  SpectralPropagate[nAt, boundary, {0, 1}, "Nodes" -> 24,
    "Precision" -> 110, "WorkingPrecisionA" -> 140,
    "RegularizedEndpoints" -> mode, "ConformalMap" -> False]
];
record["RightPoleOff", Quiet[poleSolve[(t - 1)/(2 - t), {}]] === $Failed];
record["BothPolesOff", Quiet[poleSolve[t (1 - t)/(2 - t), {}]] === $Failed];

(* Exercise the loops after successful assembly, independently of whether
   the bad node is rejected before the first solve. *)
Block[{CHESSScalarCollocationSolve},
  CHESSScalarCollocationSolve[___] := $Failed;
  record["OrdinarySolveFailure", Quiet[poleSolve[t/(2 - t), {}]] === $Failed];
  record["LiftedSolveFailure", Quiet[poleSolve[t/(2 - t), "Left"]] === $Failed]
];
polynomial[v_, p_] := {{{1}}, {{0}}};
Block[{CHESSNonCanonicalCoupledSolve},
  CHESSNonCanonicalCoupledSolve[___] := $Failed;
  record["CoupledSolveFailure", Quiet[SpectralPropagatePolynomialEpsilon[
    polynomial, {{1, 0}}, {0, 1}, "Nodes" -> 4]] === $Failed]
];
badLastSegment[v_, p_] := If[v > 1/2, {{{Indeterminate}}}, {{{0}}}];
record["SegmentFailure", Quiet[SpectralPropagatePolynomialEpsilon[
  badLastSegment, {{1}}, {0, 1}, "Nodes" -> 4, "Segments" -> 2,
  "EpsilonDegree" -> 0]] === $Failed];
badBatch[points_, p_, threads_] := ConstantArray[{{Infinity}}, Length[points]];
record["NonfiniteBatch", Quiet[SpectralPropagate[CHESSNodeEvaluator[nAt, badBatch],
  {{1}}, {0, 1}, "Nodes" -> 4]] === $Failed];
record["BadEndpointData", Quiet[SpectralPropagatePolynomialEpsilon[
  polynomial, {{1, 0}}, {0, 1}, "Nodes" -> 4, "RegularizedEndpoints" -> "Left",
  "EndpointData" -> {0 -> {{{{0}}, {{1}}}, {{{0}}, {{Indeterminate}}}}}]] === $Failed];
If[And @@ passes,
  Print["CHESS_RELEASE_TESTS_PASSED"];
  Quit[0],
  Print["CHESS_RELEASE_TESTS_FAILED"];
  Quit[1]
];
