# Reproducing the controlled experiments

Run the commands below from the repository root. Each driver resolves its
inputs relative to its own file. Results go in `experiments/out/`, which Git
ignores. Start with a clean checkout and run each group in order. A second
run replaces that group's outputs.

| Paper | Driver | What to check | Approximate serial time on an ARM Mac |
|---|---|---|---|
| Figure 5, Table 6 | `stability_endpoint.wls` | 18 regularized grids, three controls, six pairs of scalar matrices | 4 s |
| Table 7 | `scaling.wls` | Seven diagonal models, five measured calls each | 11 s |
| Table 8 | `pbb_accuracy_scan.wls` | Generate F120 and five refined-grid comparisons | 17 s |
| Table 8 | `pbb_matched.wls` via `measure_rss.py` | CHESS first call and three warm repetitions | 11 s |
| Table 8, optional | `pbb_matrix.wls`, then the same wrapper | Generate the one-line input, run DiffExp 1.1 once | About 3 min |
| Table 9 | `triangle_warm.wls` | Two grids against AMFlow | 5 s |
| Appendix D | `triangle_sensitivity.wls` | 76 solves, two grids and two step sizes | 24 s |

## Environment

The package requires Wolfram Language 13 or later. Use **14.3** to match
the reference runs and Wolfram expression hashes. The audit uses Python
3.9+ and its standard library. Only the RSS wrapper requires `psutil`
(tested with 7.2.2 on macOS and designed for Unix process groups).
The bundled boundary and reference files suffice for the triangle.
DiffExp is a separate optional installation.

The paper timings are from Mathematica 14.3 on Linux x86-64, i9-13950HX,
128 GB RAM. The commands default to one kernel. On a suitably licensed
workstation set `export CHESS_KERNELS=24` before the PBB and triangle
timing runs to request the paper's parallel settings. CHESS can cap this
request. The output distinguishes requested parallelism from live
subkernels **after** each call. A zero after DiffExp says nothing about
its peak parallelism. The endpoint, scaling and sensitivity drivers
always run serially. All CHESS runs disable the conformal map.

## Figure 5 and Tables 6–7

```bash
wolframscript -file experiments/stability_endpoint.wls
wolframscript -file experiments/scaling.wls
python3 experiments/audit_revision.py --controlled-only
```

These need no integral data. See `config/controlled.json` for the degrees,
precisions and scaling triples. The audit writes `figure5.tex` (PGFPlots
coordinates), `table6.tex` and `table7.tex` (body rows using **your**
measured medians). The JSON summaries retain the individual observations.

- `endpoint.json` compares both components at every node and all seven
  orders. With regularization off at m = 24, the left boundary row skips
  the pole. Its error is about 9.26e-16. Expect two diagnostic messages
  for node 25. Both right-pole controls must return `$Failed`. A zero
  final value alone cannot establish success.
- `stability.json` gives [inverse norm, condition number, inverse product
  residual] for K (boundary row) and L (lifted left endpoint). The matrix
  norm is the maximum absolute row sum. The inverse is computed at
  precision 100, with guard digits only in the residual product.
- `scaling.json` uses one untimed warmup and five complete calls per
  setting. Each timer includes grid construction, matrix evaluation,
  factorization and all coefficient solves. Boundary and analytic
  reference construction are outside the timer.

## Tables 8–9 and Appendix D

After the preceding commands, install the sampler dependency in your
Python environment and run the remaining serial checks.

```bash
python3 -m pip install psutil
wolframscript -file experiments/triangle_warm.wls
wolframscript -file experiments/triangle_sensitivity.wls
wolframscript -file experiments/pbb_accuracy_scan.wls
wolframscript -file experiments/pbb_matrix.wls
python3 experiments/measure_rss.py CHESS 3
python3 experiments/audit_revision.py
```

`triangle.json` includes five warm timings, their median, range and
endpoint discrepancy at each grid. Input loading, explicit distribution
and kernel launch precede the warmup. `sensitivity.json` measures the
map from the 18 lowest-order boundary values to each endpoint order.
One column is a forward difference in one input, holding the other
orders fixed. The induced norms include physical amplification along
this path. They depend on the chosen basis and do not quantify roundoff
in a general coupled or singular problem.

The PBB scan reconstructs the 316 by 7 reference from
`data/3L5P/PBB/`. Rows follow the master order in Atilde, columns run
from epsilon order 0 through 6. The scan uses the historical
`SetPrecision` boundary conversion. The matched CHESS driver uses
`N` as in the original timed call. Neither creates more accurate boundary
data. The m = 120 state is a numerical convergence reference.
The 55-decimal-place fingerprint in `config/pbb.json` comes from the
archived June run. It equals Wolfram's `Hash[Round[10^55 F120], "SHA256",
"HexString"]`. The scan checks it before saving `F120.wxf`, then records
successive calls at 40, 48, 56, 64 and 72 in `scan.json`.
The separate matched run uses m = 54. Full states are preserved in WXF
and checked against the recorded file digests.

### Optional DiffExp row

`pbb_matrix.wls` uses the five-invariant alphabet and branch in the PBB
manifest. It verifies the logarithmic derivatives of all 24 used slots
symbolically on the prescribed straight line before writing the dense
`out/PBB/d_1.m`. Keep this generated directory free of other matrix files.

Use the [DiffExp distribution](https://gitlab.com/hiddingm/diffexp).
Set `DIFFEXP_FILE` to the local file, replacing the example value below.
The driver checks its SHA-256 against the 1.1 build in `config/pbb.json`
before loading it. The accuracy goal of 15 is an internal setting.
The observed discrepancy from F120 must be below 1e-45 for either method.

```bash
export DIFFEXP_FILE="$HOME/DiffExp/DiffExp.m"
python3 experiments/measure_rss.py DiffExp 0
python3 experiments/audit_revision.py --diffexp
```

The boundary warning from DiffExp is expected on this path. It requires
the selected finite limit. The checks use all 2,212 endpoint entries.
The two processes independently load their inputs and packages before
timing. CHESS receives the assembled boundary and cached slots.
DiffExp times `PrepareBoundaryConditions` and `TransportTo` together.
Any subkernel preparation inside the call counts. This asymmetry favors
CHESS in the first-call ratio. The two times cannot isolate transport costs.

The integer argument counts measured calls **after** the first. The first
call is retained separately in `CHESS.json` or `DiffExp.json`. Only
subsequent calls enter a warm median. The original DiffExp repeat timed
out, so the paper has no DiffExp warm median. The guards are 260 s for
the Wolfram loop and 285 s for the process. Discard incomplete runs.
`*-rss.json` reports sampled sums of process-tree resident bytes in MiB,
nominally every 0.05 s during each phase. Shared pages can count multiple
times and short-lived peaks can be missed.

## Acceptance and provenance

`expected/experiment_results.json` identifies the September 2026 terminal
transcription, the earlier F120 file and solver, the 0.3.0 source commit,
the corrected control classifications and the 0.3.1 inputs. The original
regularized errors and timings are retained. Appendix D is a new measurement.
See [the verification record](VERIFICATION.md) for the clean run.

The audit requires complete rows, input hashes and positive timings.
It compares discrepancies with relative tolerance 1e-8 and scalar norms,
condition numbers and sensitivity values with 1e-10. Inverse residuals
must be below 1e-80. The triangle driver checks T0 against the identity
to 1e-120. Published and newly measured medians are recomputed separately.
There is no cross-machine bound on seconds or RSS. An audit error gives
a nonzero exit code. Treat any failed driver as a failed run even if
older output files are present.
