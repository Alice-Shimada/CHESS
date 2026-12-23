(* Appendix D. Wolfram and data/NPTriangleB.
   wolframscript -file experiments/triangle_sensitivity.wls
   out/sensitivity.json: five induced norms for each of two grids and two
   steps. Check T_0 = I here and all reported digits in audit_revision.py. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
Get[FileNameJoin[{here, "triangle.wl"}]];
transport[m_, bc_] := checkedFinal[triangle[m, bc, 1], m, bc, 10^-150];
sensitivity[m_, exponent_] := Module[{base, delta, columns, matrices},
  base = transport[m, boundary];
  delta = 10^-exponent;
  (* Only column 1 of the boundary (order zero) changes. Each difference
     quotient is one input direction, with all 18 outputs at all orders. *)
  columns = Table[
    (transport[m, boundary + SparseArray[{{j, 1} -> delta}, {18, 5}]] - base)/delta,
    {j, 18}];
  (* T_r has output components in rows and input directions in columns.
     Its infinity norm is the largest absolute row sum, including all
     intermediate transport and coupling along this path. *)
  matrices = Table[Transpose[columns[[All, All, r + 1]]], {r, 0, 4}];
  require[maxAbs[First[matrices] - IdentityMatrix[18]] < 10^-120, "T0 differs from I"];
  <|"m" -> m, "step_exponent" -> exponent,
    "norms" -> N[Norm[#, Infinity] & /@ matrices, MachinePrecision]|>
];
save["sensitivity", Flatten[Table[sensitivity[m, e], {m, degrees}, {e, {25, 30}}], 1]];
