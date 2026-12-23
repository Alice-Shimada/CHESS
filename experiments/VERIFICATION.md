# Verification of CHESS 0.3.1

The following commands ran from a clean clone of
`e32fc5d600b06680956105326c6c2103ae4f0531` on 2026-12-23.
The subsequent documentation commit adds this record and README files.
Wolfram 14.3.0 on macOS ARM64, Python 3.9.6, psutil 7.2.2,
`CHESS_KERNELS=1`. The DiffExp command used the pinned 1.1 file through
`DIFFEXP_FILE`. Wall times below include process startup and are rounded
to whole seconds. Git reported no changes before or after the run.

| Command | Exit | Elapsed |
|---|---:|---:|
| `wolframscript -file examples/run_tests.wls` | 0 | 21 s |
| `wolframscript -file experiments/stability_endpoint.wls` | 0 | 4 s |
| `wolframscript -file experiments/scaling.wls` | 0 | 11 s |
| `wolframscript -file experiments/triangle_warm.wls` | 0 | 5 s |
| `wolframscript -file experiments/triangle_sensitivity.wls` | 0 | 24 s |
| `wolframscript -file experiments/pbb_accuracy_scan.wls` | 0 | 17 s |
| `wolframscript -file experiments/pbb_matrix.wls` | 0 | 3 s |
| `python3 experiments/measure_rss.py CHESS 3` | 0 | 11 s |
| `python3 experiments/audit_revision.py --controlled-only` | 0 | <1 s |
| `python3 experiments/audit_revision.py` | 0 | <1 s |
| `python3 experiments/measure_rss.py DiffExp 0` | 0 | 162 s |
| `python3 experiments/audit_revision.py --diffexp` | 0 | <1 s |

## Numerical checks

- All seven existing smoke tests and eight failure tests passed.
  The smoke-test max errors were 3.57e-10 for DP and 5.89e-19 for the
  triangle. The four large 3L5P smoke tests check completion.
- Figure 5 matched all 18 full-grid errors. At m = 24 the ordinary left
  case gave 9.262238960e-16. Both ordinary right-pole cases returned
  `$Failed` with a diagnostic at node 25. All six Table 6 rows matched.
  The largest inverse-product residual was 1.329e-110.
- Table 7 matched all seven analytic discrepancies. For (48,128,8)
  the discrepancy was 1.289345126e-35. All five-run medians were recomputed.
- Table 8 matched all five scan points and both first calls. The CHESS
  discrepancy was 2.4899274294e-47 (46.60 digits), the DiffExp discrepancy
  1.1971019490e-46 (45.92 digits). DiffExp issued its finite-limit warning
  at the singular starting point. The converter verified all 24 slot
  derivatives against the bundled pullbacks. The maximum absolute difference
  between the reconstructed F120 and the archived file was below 2e-110
  when comparing stored numbers with guard digits.
- The serial first times and sampled RSS were 2.002869 s and 365.19 MiB
  for CHESS, 158.315237 s and 1604.17 MiB for DiffExp. The CHESS warm
  median was 2.010748 s. These are separate from the published parallel
  observations. No new 24-kernel timing was attempted.
- Table 9 gave 3.5018778897e-39 and 2.3972377464e-59 against AMFlow.
  Serial medians were 0.161826 and 0.388885 s. All four Appendix D
  settings yielded 1, 653.84, 583.23, 1073.01 and 686.89.
- Additional negative tests rejected a malformed repeat count and an
  incorrect DiffExp digest (exit 2). In isolated copies, corruptions to
  the endpoint status, inverse residual, timing median, sensitivity norms,
  scan error or achieved digits each caused audit exit 1.

## Comparison with 0.3.0

We ran the same numerical drivers with the original solver at
`d641f7f85dea4c3fe54bed32bf1e62277c273776`. Only the negative-control
assertion was replaced by logging of the old partial grids. The old solver
reported failure at layer 2 and still returned arrays with apparent errors
0.5 and 0.1712792970. These are excluded from the successful cases.

The full-grid expression hashes for the 18 regularized cases and the valid
left control agreed exactly between solver versions. The 24 scalar norms
and condition numbers agreed, as did endpoint hashes for all seven scaling
cases and both triangle grids. The ten PBB WXF matrices (F120, five scan
states, first call and three warm calls) were byte-identical. DiffExp is
independent of the CHESS package and used the same reference.

## Source records

The recovered September 2026 revision directory held nine scripts and
the terminal transcription. Its endpoint driver printed results without
saving a log. No original raw endpoint log was found. The negative
classification above comes from a replay. The June PBB state, its run
summary and the 24-kernel log were available. The old DiffExp PBB matrix
and stored endpoint were absent at their recorded locations. The converter
uses the shared five-point alphabet and matrix convention from the PBP
reproduction bundle. We generated a new PBB matrix and reran DiffExp.
Neither the external package nor generated matrices are distributed here.

Earlier DP, four-family and triangle production drivers depend on external
reduction data, prepared caches or AMFlow. They are outside this controlled
suite. The smoke tests are deliberately smaller than Tables 2–5.
