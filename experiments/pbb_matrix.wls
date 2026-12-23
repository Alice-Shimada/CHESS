(* Table 8, DiffExp input. Run wolframscript -file experiments/pbb_matrix.wls
   with the bundled PBB manifest, Atilde and one-line dLettersLine. Wolfram
   only. Write out/PBB/d_1.m after checking all 24 logarithmic derivatives.
   The large dense matrix is a local intermediate, never a repository input. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
Get[FileNameJoin[{here, "pbb.wl"}]];

(* Five adjacent invariants in the order used by the PBB manifest. The
   positive square root fixes the parity-odd letters on this Euclidean line. *)
vars = {s12, s23, s34, s45, s15};
base = "BasePoint" /. manifest;
target = "TargetPoint" /. manifest;
path = Thread[vars -> (base + t (target - base))];
require[("Eps5Sign" /. manifest) === 1, "unexpected parity branch"];
gramRoot = Sqrt[s12^2*s15^2 - 2*s12^2*s15*s23 + s12^2*s23^2 + 2*s12*s15*s23*s34 - 2*s12*s23^2*s34 + s23^2*s34^2 - 2*s12*s15^2*s45 +
   2*s12*s15*s23*s45 + 2*s12*s15*s34*s45 + 2*s12*s23*s34*s45 + 2*s15*s23*s34*s45 - 2*s23*s34^2*s45 + s15^2*s45^2 - 2*s15*s34*s45^2 +
   s34^2*s45^2];
letters = {W[1] -> s12, W[2] -> s23, W[3] -> s34, W[4] -> s45, W[5] -> s15,
 W[6] -> s34 + s45, W[7] -> s15 + s45, W[8] -> s12 + s15, W[9] -> s12 + s23,
 W[10] -> s23 + s34, W[11] -> s12 - s45, W[12] -> -s15 + s23,
 W[13] -> -s12 + s34, W[14] -> -s23 + s45, W[15] -> s15 - s34,
 W[16] -> s12 + s23 - s45, W[17] -> -s15 + s23 + s34,
 W[18] -> -s12 + s34 + s45, W[19] -> s15 - s23 + s45,
 W[20] -> s12 + s15 - s34,
 W[26] -> (-gramRoot - s12*s15 + s12*s23 - s23*s34 - s15*s45 + s34*s45)/
   (gramRoot - s12*s15 + s12*s23 - s23*s34 - s15*s45 + s34*s45),
 W[27] -> (-gramRoot - s12*s15 - s12*s23 + s23*s34 + s15*s45 - s34*s45)/
   (gramRoot - s12*s15 - s12*s23 + s23*s34 + s15*s45 - s34*s45),
 W[28] -> (-gramRoot + s12*s15 - s12*s23 - s23*s34 - s15*s45 + s34*s45)/
   (gramRoot + s12*s15 - s12*s23 - s23*s34 - s15*s45 + s34*s45),
 W[29] -> (-gramRoot - s12*s15 + s12*s23 - s23*s34 + s15*s45 - s34*s45)/
   (gramRoot - s12*s15 + s12*s23 - s23*s34 + s15*s45 - s34*s45),
 W[30] -> (-gramRoot + s12*s15 - s12*s23 + s23*s34 - s15*s45 - s34*s45)/
   (gramRoot + s12*s15 - s12*s23 + s23*s34 - s15*s45 - s34*s45), W[31] -> gramRoot};

(* Keep the full logarithms for DiffExp. Differentiation after pullback
   must reproduce the prepared scalar factors in CHESS slot by slot. *)
slots = "LetterSlots" /. manifest;
pulled = readPBB["dLettersLine.wl"];
Do[
  letter = W[i] /. letters /. path;
  require[Together[D[letter, t]/letter - pulled[[i]]] === 0,
    "logarithmic derivative in slot " <> ToString[i]],
  {i, slots}];
matrix = readPBB["Atilde.m"];
require[Sort[DeleteDuplicates[Cases[matrix, W[i_] :> i, Infinity]]] === slots,
  "PBB slot order"];
matrix = matrix /. Table[Log[W[i]] -> Log[Together[W[i] /. letters]], {i, slots}];
require[FreeQ[matrix, _W | _What | _Wtilde] && Dimensions[matrix] === {316, 316},
  "matrix conversion"];
If[!DirectoryQ[output["PBB"]], CreateDirectory[output["PBB"]]];
file = FileNameJoin[{out, "PBB", "d_1.m"}];
require[Check[Put[matrix, file]; Get[file] === matrix, False], "matrix round trip"];
Print[Length[slots], " derivatives checked, d_1.m SHA-256 ", sha[file]];
