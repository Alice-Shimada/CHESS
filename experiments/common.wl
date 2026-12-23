(* Shared by the Section 4.4 and Appendix D drivers, loaded via Get.
   Wolfram Language only. Inputs live under data/ and config/. Results go
   to out/. A failed solve or malformed grid must stop the calling script. *)
$HistoryLength = 0;
here = DirectoryName[ExpandFileName[$InputFileName]];
root = DirectoryName[here];
out = FileNameJoin[{here, "out"}];
If[!DirectoryQ[out], CreateDirectory[out]];
config[name_] := Import[FileNameJoin[{here, "config", name <> ".json"}], "RawJSON"];
output[name_] := FileNameJoin[{out, name}];
require[ok_, reason_] := If[!TrueQ[ok], Print["FAILED: ", reason]; Quit[2]];
sha[file_] := FileHash[file, "SHA256", "HexString"];
maxAbs[a_] := Max[Abs[Flatten[a]]];
finite[a_] := MatrixQ[a, NumericQ] && FreeQ[a, _Overflow | _Underflow];
parseCount[s_String] := (require[StringMatchQ[s, DigitCharacter ..], "expected an integer"]; FromDigits[s]);
kernelCount[] := Module[{s = Environment["CHESS_KERNELS"], k},
  k = If[StringQ[s], parseCount[s], 1];
  require[k > 0, "CHESS_KERNELS must be positive"];
  k
];

(* Only summary values are rounded for JSON. WXF preserves the actual
   precisions of the full PBB endpoint matrices. *)
save[name_, rows_] := Module[{file = output[name <> ".json"], record},
  record = <|"wolfram" -> $Version, "package_sha256" -> sha[packageFile], "rows" -> rows|>;
  require[Export[file, record, "RawJSON"] === file, "writing " <> file];
  Print["Wrote ", file]
];
saveMatrix[name_, a_] := Module[{file = output[name <> ".wxf"]},
  require[Export[file, a, "WXF"] === file, "writing " <> file]
];
loadChess[] := (
  packageFile = FileNameJoin[{root, "Chess.wl"}];
  Get[packageFile];
  require[ValueQ[$CHESSVersion], "loading Chess.wl"]
);

(* A node vector runs through all components of one order before the next.
   Check the layout, both ends and the full grid before extracting the state. *)
checkedFinal[sol_, m_, bc_, tolerance_] := Module[{grid, final},
  require[ListQ[sol] && Length[sol] >= 3, "propagation failed"];
  grid = CHESSStateVectors[sol];
  final = CHESSFinalState[sol];
  require[Length[CHESSNodes[sol]] == m + 1 && finite[grid] &&
    Dimensions[grid] == {m + 1, Times @@ Dimensions[bc]} &&
    finite[final] && Dimensions[final] == Dimensions[bc], "invalid grid or state"];
  require[Last[grid] === Flatten[Transpose[final]] &&
    maxAbs[First[grid] - Flatten[Transpose[bc]]] < tolerance, "endpoint layout or boundary"];
  final
];

(* Exclude exactly one complete warmup. Time the solver alone, then validate
   every result including the warmup, so a fast failure cannot bias the median. *)
warmRuns[solve_, m_, bc_, reference_] := Module[{sol, final, times, seconds, error},
  sol = solve[];
  final = checkedFinal[sol, m, bc, 10^-80];
  times = Table[
    seconds = First[AbsoluteTiming[sol = solve[]]];
    require[checkedFinal[sol, m, bc, 10^-80] === final, "warm endpoint changed"];
    seconds, {5}];
  error = maxAbs[final - reference];
  <|"m" -> m, "seconds" -> times, "median" -> Median[times],
    "error" -> N[error, MachinePrecision], "state_hash" -> Hash[final, "SHA256", "HexString"]|>
];
