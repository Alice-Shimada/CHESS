(* Figure 5 and Table 6. Wolfram only, config/controlled.json.
   wolframscript -file experiments/stability_endpoint.wls
   out/endpoint.json: 18 exact-solution checks plus three ordinary controls.
   out/stability.json: six pairs of scalar operators. Run audit_revision.py
   to check the errors, norms, residuals and failure classifications. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
loadChess[];
settings = config["controlled"];
ep = settings["endpoint"];
scalar = settings["scalar"];
functions = <|"Left" -> t/(2 - t), "Right" -> (t - 1)/(2 - t),
  "Both" -> t (1 - t)/(2 - t)|>;

endpoint[name_, m_, regularize_] := Module[
  {g = functions[name], k = ep["orders"], exact, bc, mode, sol, error, row, grid, messages},
  CHESSClearCaches[];
  Atilde = SparseArray[{{2, 1} -> logW[1], {2, 2} -> logW[2]}, {2, 2}];
  dLettersLine = Together /@ {D[g, t], D[g, t]/g};
  (* J=(1,epsilon g/(1-epsilon)). Each order after the first has the
     same second component. Take the boundary from this same branch. *)
  exact[x_] := {PadRight[{1}, k], Prepend[ConstantArray[g /. t -> x, k - 1], 0]};
  bc = N[exact[0], ep["matrix_precision"]];
  mode = If[regularize, If[name == "Both", All, name], {}];
  row = <|"case" -> name, "m" -> m, "regularized" -> regularize|>;
  (* Capture the solver's own return value, never turn a message into
     a synthetic $Failed. Only a left pole is skipped by the boundary row. *)
  Block[{$MessageList = {}},
    sol = SpectralPropagate[nAt, bc, {0, 1}, "Nodes" -> m,
      "Precision" -> ep["precision"], "WorkingPrecisionA" -> ep["matrix_precision"],
      "EndpointRegularizationPrecision" -> ep["endpoint_precision"],
      "RegularizedEndpoints" -> mode, "ParallelEvaluation" -> False,
      "ParallelKernels" -> 1, "ConformalMap" -> False];
    messages = ToString[$MessageList, InputForm]];
  If[!regularize && name =!= "Left",
    require[sol === $Failed, "unregularized right pole returned a result"];
    Return[Join[row, <|"status" -> "failed", "diagnostics" -> messages|>]]];
  checkedFinal[sol, m, bc, 10^-95];
  grid = CHESSStateVectors[sol];
  (* Transpose before flattening: the component index runs fastest.
     Compare every retained coefficient at every physical node. *)
  error = maxAbs[grid - (Flatten[Transpose[exact[#]]] & /@ CHESSNodes[sol])];
  Join[row, <|"status" -> "complete", "error" -> N[error, MachinePrecision],
    "grid_hash" -> Hash[grid, "SHA256", "HexString"]|>]
];

(* Norm[matrix, Infinity] is the maximum absolute row sum. Form the inverse
   by solving against I and check Q Q^-1 - I with the same induced norm. *)
operatorStats[q_, identity_] := Module[{inv, norm, residual},
  inv = LinearSolve[q, identity];
  norm = Norm[inv, Infinity];
  (* Guard digits in this diagnostic product prevent cancellation from
     printing an indeterminate-precision zero. The solve itself stays at 100. *)
  residual = Norm[SetPrecision[q, 140] . SetPrecision[inv, 140] -
    IdentityMatrix[Length[q]], Infinity];
  require[residual < 10^-80, "inverse product residual"];
  N[{norm, Norm[q, Infinity] norm, residual}, MachinePrecision]
];
stability[m_] := Module[{nodes, derivative, identity, ordinary, lifted},
  {nodes, derivative} = ChebyshevLobattoData[m, {0, 1}, scalar["precision"]];
  identity = N[IdentityMatrix[m + 1], scalar["precision"]];
  ordinary = Normal[BaseScalarCollocationMatrix[derivative]];
  lifted = Normal[LiftedScalarCollocationMatrix[derivative, nodes, 0]];
  <|"m" -> m, "K" -> operatorStats[ordinary, identity], "L" -> operatorStats[lifted, identity]|>
];
positive = Flatten[Table[endpoint[name, m, True],
  {name, Keys[functions]}, {m, ep["degrees"]}], 1];
controls = Table[endpoint[name, ep["ordinary_degree"], False], {name, Keys[functions]}];
save["endpoint", Join[positive, controls]];
save["stability", stability /@ scalar["degrees"]];
