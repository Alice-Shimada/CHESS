# Changes

## 0.3.1

- Propagation returns `$Failed` with a diagnostic when node data or a solve
  is invalid. Previously a loop-local return could expose a partially filled
  grid, including zero higher orders, or a successful prefix of a segmented
  solve. The correction covers ordinary and lifted canonical solves and the
  scalar, coupled and segmented polynomial extension.
- Failed Laurent coefficient extraction no longer supplies a zero by default.
  Valid regularized poles still use the one-sided Laurent expansion.
- The successful positional result and option conventions are unchanged.
  In each flattened node vector the component index runs fastest.
- Added failure regressions and the Section 4.4 and Appendix D experiments.
  The two unregularized right-pole controls at m = 24 are failed solves.
  The 18 regularized Figure 5 measurements are unchanged.
