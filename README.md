# CHESS

CHESS solves linear differential equations along a one-dimensional path by
Chebyshev-Lobatto collocation. The distribution contains two package files:

- `Chess.wl`: canonical systems, `J' = epsilon B(t) J`.
- `ChessNonCanonical.wl`: the extension for
  `J' = (B0(t) + epsilon B1(t) + ... + epsilon^d Bd(t)) J`.
  It loads the adjacent main package automatically.

Both solvers advance one epsilon coefficient at a time and reuse their linear
solver. The extension accepts any finite number of nonnegative epsilon powers.
Only indices touched by B0 require a coupled solve; when B0 is zero, all
components use the scalar CHESS operator. Both package files use positional
lists. Case-specific preparation belongs in the examples.

## Requirements and examples

Wolfram Mathematica or WolframScript 13.0 or newer. The original release was
checked on 13.0.1; the current regression tests use 14.3.

```bash
wolframscript -file examples/run_example.wls PBB 24 1 100 120
wolframscript -file examples/run_example.wls PBB 24 1 100 120 Automatic
wolframscript -file examples/noncanonical_example.wls
wolframscript -file examples/run_tests.wls
```

The runner takes `CASE NODES KERNELS PRECISION PRECISION_A CONFORMAL_MAP`.
Cases are `DP`, `PBB`, `BPB`, `BHB`, `PBP`, and `NPTB`: physical-region
two-loop six-point transport, four left-regularized three-loop five-point
families, and the full 18-dimensional elliptic non-planar triangle system.
The notebooks use paths relative to their saved location; keep them in the
`examples/` directory and evaluate their cells in order. They contain no saved
outputs or machine-specific paths. Command-line scripts also locate their data
relative to the script file, so they can run from any working directory.

| Example | Purpose | Check |
|---|---|---|
| `BHB_family_example.nb` | BHB preparation, left regularization and automatic mapping; change `family` for PBB, BPB or PBP | Orders 24 and 48, mapped and ordinary grids |
| `noncanonical_example.nb` / `.wls` | Coupled B0 and nonzero B1, B3; automatic mapping | Analytic endpoint coefficients |
| `run_example.wls DP` | Physical two-loop six-point transport | Bundled AMFlow endpoint |
| `run_example.wls NPTB` | Full 18-dimensional elliptic triangle | Bundled AMFlow endpoint |
| `run_tests.wls` | Small checks covering all runnable cases | Exit code 0 on success |

`data/` contains only the matrices, one-forms, boundaries and references needed
by these examples. The 3L5P node differences estimate convergence; they are not
independent reference values. Test logs and development files are not part of
this distribution.

## Reproducing Paper Results

Version **0.3.1** keeps the successful result format and returns `$Failed`
with a diagnostic on invalid node data or a failed solve. See the
[change log](CHANGELOG.md). Check the result before calling an accessor.

Use `examples/` for short demonstrations and smoke tests. Use
[experiments/](experiments/README.md) for the controlled measurements,
their exact commands, input provenance, numerical tolerances and timing
conventions. The [verification record](experiments/VERIFICATION.md)
lists the checks run on a clean checkout.

| Paper result | Entry points in `experiments/` |
|---|---|
| Figure 5 and Table 6 | `stability_endpoint.wls` |
| Table 7 | `scaling.wls` |
| Table 8 | `pbb_accuracy_scan.wls`, `pbb_matrix.wls`, `measure_rss.py` and `pbb_matched.wls` |
| Table 9 | `triangle_warm.wls` |
| Appendix D | `triangle_sensitivity.wls` |

The exact-solution, scalar stability and scaling checks need only
Wolfram and Python 3.9+.

```bash
wolframscript -file experiments/stability_endpoint.wls
wolframscript -file experiments/scaling.wls
python3 experiments/audit_revision.py --controlled-only
```

## Canonical interface

```wl
Get["Chess.wl"];
result = SpectralPropagate[nAt, boundaryValues, {0, 1},
  "Nodes" -> 48, "Precision" -> 100, "WorkingPrecisionA" -> 120,
  "RegularizedEndpoints" -> {"Left"},
  "ParallelKernels" -> 12, "ConformalMap" -> Automatic];
If[result =!= $Failed, final = CHESSFinalState[result]];
```

Boundary values have one row per integral and consecutive epsilon coefficients
as columns. `Nodes -> m` means **m+1** collocation points. Omitted lower epsilon
coefficients are assumed zero.

The helper `nAt[t, "Precision" -> p]` uses global `Atilde` and `dLettersLine`.
Atilde is linear in `Log[W[i]]` or `logW[i]`; `dLettersLine[[i]]` holds the
corresponding pulled-back one-form coefficient. Constants in Atilde differentiate
to zero. Convert legacy letter names in the example. `CHESSClearCaches[]`
resets prepared data when changing problems.

Alternatively, `f[t, "Precision" -> p]` may return B(t) directly, including
special functions. A batch backend uses `CHESSNodeEvaluator[scalar, batch]`,
where `batch[nodes, precision, threads]` returns one matrix per node. The
triangle example evaluates elliptic periods through `EllipticK[m]`, with
parameter `m=k^2`.

## Non-canonical interface

```wl
Get["ChessNonCanonical.wl"];
(* matrices[t,p] returns {B0(t), B1(t), ..., Bd(t)}. *)
result = SpectralPropagatePolynomialEpsilon[matrices, boundaryValues, {0, 1},
  "Nodes" -> 48, "Precision" -> 100, "WorkingPrecisionA" -> 120,
  "ParallelKernels" -> 12];
If[result =!= $Failed, final = CHESSFinalState[result]];
```

The evaluator accepts `(t, precision)` or just `t`; a list of individual matrix
evaluators also works. Include zero matrices for missing powers.
`EpsilonDegree -> Automatic` infers the degree; an integer selects a prefix.
Negative powers of epsilon are outside this interface. `Segments -> s`
divides the interval into consecutive solves. The batch wrapper returns one
list `{B0,...,Bd}` per node.

## Endpoints and parallelism

`RegularizedEndpoints` accepts `{}`, `"Left"`, `"Right"`, or `All`. These modes
handle removable Fuchsian poles with regular solutions. The canonical solver
obtains Laurent data from prepared one-forms. The extension takes it explicitly:

```wl
"EndpointData" -> {
  a -> {{R0a, M0a}, {R1a, M1a}, ...},
  b -> {{R0b, M0b}, {R1b, M1b}, ...}
}
```

Here `Bp(t)=Rp/(t-a)+Mp+...` at a, and likewise at b. Include all requested
epsilon powers. `CHESSEndpointInfo` and `CHESSEndpointSubBlocks` describe
canonical endpoint data; the extension currently leaves these result fields empty.

`ParallelEvaluation -> Automatic` parallelizes matrix preparation.
`ParallelKernels` defaults to 1; `All` or `Infinity` requests the configured
local cap. `LinearSolverMethod` applies to scalar and coupled factorizations.
The canonical `SolveStrategy -> "SequentialEpsilon"` option remains accepted
for existing notebooks and does not select another solver.

## Automatic fractional mapping

`ConformalMap -> False` preserves the ordinary grid and is the default.
`Automatic` scans prepared nAt one-forms, using only slots present in Atilde.
`CHESSDetectSingularities[expressions,t,p]` finds complex zeros of denominator
factors and algebraic radicands. They are conservative singularity candidates:
cancellations may remove some. This does not detect zeros of the solution or
claim completeness for transcendental functions.

For a direct evaluator, supply `SingularityExpressions -> {expressions...}`
and `SingularityVariable -> t`, or an explicit `Singularities -> {poles...}`.
These options also work in the extension. Unsupported expressions produce a
message requesting explicit singularities.

On [a,b], with c=(a+b)/2 and h=(b-a)/2, the map is

```text
t = c + h (x+r)/(1+r x),    -1 <= x <= 1,    |r| < 1.
```

A bounded search maximizes the smallest mapped Bernstein rho. Physical infinity
and the identity map r=0 are included. A numeric `ConformalMap -> r` fixes r.
This geometric criterion is a heuristic, not an error bound or a guarantee of
improved accuracy.

B is evaluated at physical nodes and `D_t = diag(dx/dt) D_x`. Original
residues and finite parts therefore remain valid. Mapped nodes stay on the same
real interval; this cannot bypass an interior pole. Such candidates are rejected;
declared regularized endpoints are omitted from the search.

`CHESSMapInfo[result]` returns `{r, candidates, rhoBefore, rhoAfter}`.
`CHESSNodes`, `CHESSStateVectors`, and `CHESSFinalState` refer to physical
coordinates. Segmented non-canonical results currently omit per-segment map
diagnostics.
