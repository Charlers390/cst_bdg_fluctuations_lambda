# Independent Verification Record for Exploratory Large-Sample Archive

This audit recomputes summary statistics directly from the per-realization CSV without importing the project's MYZ estimator module. It independently recalculates sample means, unbiased sample variances, $\hat{J}^1$, and variance ratios $1 + \hat{r}$, and replays $1,000$ NumPy bootstrap resamples using the exact bootstrap seed recorded in the manifest.

- Aggregated grid points: `12`; per-realization records: `570`.
- SHA-256 consistency across generator script, aggregated CSV, per-realization CSV, and manifest: `True`.
- Grid, sample-count, seed-derivation, and finite-value checks: `True`.
- Independent recomputation matches archived aggregated fields: `True`; mismatch count $= 0$.
- Exact six-class MYZ variance decomposition identity holds at every grid cell: `True`.
- Overall data-provenance and arithmetic chain audit: **PASS**.

This record verifies only the archived realizations, estimator aggregation, and data-provenance chain (`[diagnostic]`); it does not prove asymptotic theorems or population positivity, nor does it promote exploratory batches to confirmatory evidence.

## Independent Sample Replay and Pre-Expansion Gating

- Independent replay of four representative realizations (2D lowest/highest $\bar{N}$ and 4D lowest/highest $\bar{N}$): seeds and `(N, F, S, S1, S2, S3, S4, S6)` are reproduced bit-for-bit.
- Algorithm verification for the confirmatory runner passed all 36 matched-realization dense/bitset/proper-time cross-checks with maximum relative discrepancy $7.37 \times 10^{-14}$ (threshold $10^{-7}$); all 3,600 confirmatory realization seeds were pre-enumerated and verified distinct.
- The 10,000-resample bootstrap smoke test and syntax checks passed; the legacy 570 exploratory realizations remain strictly labeled exploratory and are not merged into confirmatory evidence.
- Note: the confirmatory full-grid run referenced in the original log (`cmd_1525e751d55e1953ef868b3e0bd4cbb9d1cf7e2fdc749288`) subsequently completed and was independently audited in `docs/step2_confirmatory_independent_audit.md`.
