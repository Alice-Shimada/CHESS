ClearAll["Global`*"];
$HistoryLength = 0;

commandLineArgs[] := Module[{scriptArgs, cmd, pos},
  scriptArgs = If[ListQ[$ScriptCommandLine] && Length[$ScriptCommandLine] > 0,
    Rest[$ScriptCommandLine],
    {}
  ];
  If[scriptArgs =!= {}, Return[scriptArgs]];
  cmd = If[ListQ[$CommandLine], $CommandLine, {}];
  pos = FirstPosition[cmd, $InputFileName, Missing["NotFound"], {1}];
  If[MatchQ[pos, {_Integer}], Drop[cmd, First[pos]], {}]
];

scriptFile = If[StringQ[$InputFileName] && $InputFileName =!= "",
  $InputFileName,
  First[$ScriptCommandLine]
];
scriptDir = DirectoryName[ExpandFileName[scriptFile]];
rootDir = DirectoryName[scriptDir];
dataDir = FileNameJoin[{rootDir, "data"}];
packageFile = FileNameJoin[{rootDir, "Chess.wl"}];

args = commandLineArgs[];
caseName = If[Length[args] >= 1, ToUpperCase[args[[1]]], "DP"];
nodes = If[Length[args] >= 2, ToExpression[args[[2]]], 24];
kernels = If[Length[args] >= 3, ToExpression[args[[3]]], 1];
precision = If[Length[args] >= 4, ToExpression[args[[4]]], 80];
precisionA = If[Length[args] >= 5, ToExpression[args[[5]]], 100];
conformalMap = If[Length[args] >= 6, ToExpression[args[[6]]], False];

ClearAll[
  requireFile,
  dpCoefficientMatrix,
  maxAbs,
  formatNumber,
  formatValue,
  valueOf,
  unifiedAtilde,
  setupDP,
  setup3L5P,
  setupTriangleB,
  setupCase
];

requireFile[file_] := If[
  !FileExistsQ[file],
  Print["MISSING_FILE: ", file];
  Quit[2],
  file
];

dpCoefficientMatrix[file_, prec_Integer] := Module[{raw},
  raw = Get[requireFile[file]] /. InputForm[a__] :> a;
  SetPrecision[
    Table[SeriesCoefficient[expr, {ep, 0, j}], {expr, raw[[2]]}, {j, -4, 2}],
    prec
  ]
];

maxAbs[x_] := Max[Abs[Flatten[N[x, Min[60, precision]]]]];
formatNumber[x_] := ToString[FortranForm[N[x, 16]]];
formatValue[x_] := ToString[InputForm[N[x, 20]]];
valueOf[rules_, key_] := key /. rules;

unifiedAtilde[raw_] := SparseArray[
  raw /. {
    Log[W[i_Integer]] :> logW[i],
    Log[Wtilde[i_Integer]] :> logW[100 + i],
    Log[What[i_Integer]] :> logW[200 + i]
  }
];

Get[requireFile[packageFile]];

setupDP[] := Module[{dir = FileNameJoin[{dataDir, "DP"}]},
  CHESSClearCaches[];
  dLettersLine = Get[requireFile[FileNameJoin[{dir, "dLettersLine.txt"}]]];
  Atilde = SparseArray[Get[requireFile[FileNameJoin[{dir, "Atilde.txt"}]]]];
  CHESSAtildeLinearData[];
  boundaryValues = dpCoefficientMatrix[FileNameJoin[{dir, "boundary_pr1_weight6.txt"}], precision];
  referenceValues = dpCoefficientMatrix[FileNameJoin[{dir, "reference_pr2_weight6.txt"}], precision];
  regularizedEndpoints = {};
  referenceLabel = "AMFlow physical-region point";
  atFunction = nAt;
  setupLabel = "DP physical-region transport";
  transportInterval = {0, 1};
  systemDimensions = Dimensions[Atilde];
];

setup3L5P[family_] := Module[{dir = FileNameJoin[{dataDir, "3L5P", family}], manifest},
  CHESSClearCaches[];
  dLettersLine = Get[requireFile[FileNameJoin[{dir, "dLettersLine.wl"}]]];
  Atilde = unifiedAtilde[Get[requireFile[FileNameJoin[{dir, "Atilde.m"}]]]];
  CHESSAtildeLinearData[];
  boundaryValues = SetPrecision[
    Transpose[Get[requireFile[FileNameJoin[{dir, "BCnum.m"}]]]],
    precision
  ];
  manifest = Get[requireFile[FileNameJoin[{dir, "manifest.m"}]]];
  referenceValues = Missing["NoIndependentReferenceInRelease"];
  regularizedEndpoints = {"Left"};
  referenceLabel = "node-convergence benchmark";
  atFunction = nAt;
  setupLabel = "3L5P " <> family <> " left-regularized transport";
  targetPoint = "TargetPoint" /. manifest;
  transportInterval = {0, 1};
  systemDimensions = Dimensions[Atilde];
];

setupTriangleB[] := Module[
  {
    dir = FileNameJoin[{dataDir, "NPTriangleB"}],
    refDir,
    leftRules,
    rightRules,
    sampleMatrix,
    yStart,
    yEnd
  },
  CHESSClearCaches[];
  refDir = FileNameJoin[{dir, "reference"}];
  Get[requireFile[FileNameJoin[{dir, "family_b_matrix.wl"}]]];
  leftRules = Get[requireFile[FileNameJoin[{refDir, "boundary_y0p01.wl"}]]];
  rightRules = Get[requireFile[FileNameJoin[{refDir, "reference_y0p05.wl"}]]];
  If[valueOf[leftRules, "Status"] =!= "ok" || valueOf[rightRules, "Status"] =!= "ok",
    Print["BAD_NPTRIANGLEB_REFERENCE_STATUS"];
    Quit[2];
  ];
  yStart = SetPrecision[valueOf[leftRules, "y"], precisionA];
  yEnd = SetPrecision[valueOf[rightRules, "y"], precisionA];
  ClearAll[nPTriangleBAt];
  Options[nPTriangleBAt] = {"Precision" -> precisionA};
  nPTriangleBAt[yvalue_, OptionsPattern[]] := Module[{p},
    p = OptionValue["Precision"];
    NPTriangleBMatrix[yvalue, "Precision" -> p]
  ];
  boundaryValues = N[valueOf[leftRules, "Coefficients"], precision];
  referenceValues = N[valueOf[rightRules, "Coefficients"], precision];
  regularizedEndpoints = {};
  referenceLabel = "AMFlow endpoint at y=1/20";
  atFunction = nPTriangleBAt;
  setupLabel = "non-planar triangle family b direct-matrix transport";
  transportInterval = {yStart, yEnd};
  sampleMatrix = atFunction[(yStart + yEnd)/2, "Precision" -> precisionA];
  systemDimensions = Dimensions[sampleMatrix];
  If[systemDimensions =!= {18, 18} ||
      !FreeQ[sampleMatrix, Indeterminate | ComplexInfinity],
    Print["BAD_NPTRIANGLEB_SAMPLE_MATRIX dimensions=", systemDimensions];
    Quit[2];
  ];
  Quiet @ Check[
    DistributeDefinitions[
      NPTriangleBPeriodData,
      NPTriangleBMatrix,
      nPTriangleBAt
    ],
    Null
  ];
];

setupCase[name_] := Which[
  MemberQ[{"DP", "DPPHYSICAL", "DP_PHYSICAL"}, name],
    setupDP[],
  MemberQ[{"PBB", "BPB", "BHB", "PBP"}, name],
    setup3L5P[name],
  MemberQ[{"NPTB", "TRIANGLEB", "NPTRIANGLEB", "NP_TRIANGLE_B"}, name],
    setupTriangleB[],
  True,
    Print["UNKNOWN_CASE: ", name, ". Use DP, PBB, BPB, BHB, PBP, or NPTB."];
    Quit[2]
];

Print[
  "CHESS_RELEASE_EXAMPLE case=", caseName,
  " nodes=", nodes,
  " kernels=", kernels,
  " precision=", precision,
  " precisionA=", precisionA
];

setupCase[caseName];

Print[
  "setupLabel=", setupLabel,
  " matrixDimensions=", systemDimensions,
  " boundaryDimensions=", Dimensions[boundaryValues],
  " regularizedEndpoints=", regularizedEndpoints,
  " interval=", transportInterval
];

{wallTime, result} = AbsoluteTiming[
  SpectralPropagate[
    atFunction,
    boundaryValues,
    transportInterval,
    "Nodes" -> nodes,
    "Precision" -> precision,
    "WorkingPrecisionA" -> precisionA,
    "EndpointRegularizationPrecision" -> precisionA,
    "ParallelEvaluation" -> If[kernels > 1, True, False],
    "ParallelKernels" -> kernels,
    "RegularizedEndpoints" -> regularizedEndpoints,
    "ConformalMap" -> conformalMap,
    "SolveStrategy" -> "SequentialEpsilon"
  ]
];

If[result === $Failed,
  Print["CHESS_RELEASE_EXAMPLE_FAILED"];
  Quit[2];
];

final = CHESSFinalState[result];
referenceError = If[ListQ[referenceValues], maxAbs[final - referenceValues], Missing["NotAvailable"]];

Print[
  "resultDimensions=", Dimensions[final],
  " wallTimeSeconds=", formatNumber[wallTime],
  " referenceLabel=", referenceLabel,
  " maxReferenceError=", If[NumberQ[referenceError], formatNumber[referenceError], "not_available"]
];

Print[
  "endpointInfo=", CHESSEndpointInfo[result],
  " mapInfo=", N[CHESSMapInfo[result], 12],
  " finalChecksum=", formatValue[Total[Flatten[final]]]
];

Quiet[CloseKernels[]];
Quit[0];
